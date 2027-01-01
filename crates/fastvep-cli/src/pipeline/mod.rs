//! The work behind each `fastvep` subcommand.
//!
//! One module per command, so a change to `sa-build` does not mean scrolling
//! past the annotate loop. Everything here was one 5,154-line file; this module
//! keeps only what more than one command needs.

use anyhow::{Context, Result};
use std::fs::File;
use std::io::{self, Seek};
use std::path::Path;

pub mod annotate;
pub mod cache_build;
pub mod custom;
pub mod filter;
pub mod sa_build;

pub use annotate::{run_annotate, AnnotateConfig, CompatFlags, TranscriptExclusions};
pub use cache_build::{parse_gff3_arg, run_cache_build, CacheBuildOptions, Gff3Spec};
pub use custom::run_oga_build;
pub use fastvep_io::output::ColumnFlags;
pub use filter::run_filter;
// `pick` moved into `fastvep-annotate` so the CLI and the web server
// share one implementation; re-exported here so callers of
// `pipeline::` keep the path they had.
pub use fastvep_annotate::pick::{
    parse_pick_order, PickCriterion, PickFlags, PickMode, PickScope, DEFAULT_PICK_ORDER,
};
pub use sa_build::{
    run_sa_build, run_sa_build_format, run_sa_build_v2, run_sa_convert, source_from_json_key,
    source_has_decomposed_osa2, source_supports_osa2, with_allow_empty, with_chunk_bits,
    with_extra_info, OSA2_DECOMPOSED_SOURCES, OSA2_SUPPORTED_SOURCES,
};

pub(crate) fn open_vcf_input_reader(input: &str) -> Result<Box<dyn io::Read>> {
    let reader: Box<dyn io::Read> = if input == "-" {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(input).with_context(|| format!("Opening input file: {}", input))?)
    };

    wrap_maybe_gzip_reader(reader, input)
}

/// The VCF of a run that reads it from its top more than once.
pub(crate) enum VcfInput {
    Path(String),
    /// A copy of what came through a pipe, in a file without a name: it is gone with the process,
    /// however that ends.
    Copy(File),
}

impl VcfInput {
    /// The VCF at `path`, copied if it can only be read once.
    pub(crate) fn that_can_be_read_again(path: &str) -> Result<Self> {
        if can_be_read_again(path) {
            return Ok(Self::Path(path.to_string()));
        }
        let kept = || {
            format!(
                "Keeping a copy of the VCF in {}",
                std::env::temp_dir().display()
            )
        };
        eprintln!("{}, because a trio reads it twice", kept());
        let mut copy = tempfile::tempfile().with_context(kept)?;
        let mut pipe: Box<dyn io::Read> = if path == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(File::open(path).with_context(|| format!("Opening input file: {path}"))?)
        };
        io::copy(&mut pipe, &mut copy).with_context(kept)?;
        Ok(Self::Copy(copy))
    }

    /// A reader from the top. The readers of a copy share its position, so one is done with before the
    /// next is opened.
    pub(crate) fn open(&self) -> Result<Box<dyn io::Read>> {
        match self {
            Self::Path(path) => open_vcf_input_reader(path),
            Self::Copy(file) => {
                let mut file = file.try_clone()?;
                file.rewind()?;
                wrap_maybe_gzip_reader(Box::new(file), "-")
            }
        }
    }
}

/// Whether opening `input` again starts it again. A pipe can be read once, by whatever name it has:
/// `-`, `<(bcftools view ...)`, a named pipe. Neither does a path under `/dev` start again, on macOS:
/// opening `/dev/stdin` gives the stream that is open already, at the place it was read to.
///
/// A file that is not there counts as one that can, so that whoever opens it says so.
pub(crate) fn can_be_read_again(input: &str) -> bool {
    input != "-"
        && !Path::new(input).starts_with("/dev")
        && std::fs::metadata(input).map_or(true, |file| file.is_file())
}

pub(crate) fn wrap_maybe_gzip_reader(
    reader: Box<dyn io::Read>,
    source: &str,
) -> Result<Box<dyn io::Read>> {
    fastvep_cache::gzip::wrap_maybe_gzip(reader, source)
}
