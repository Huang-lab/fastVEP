//! The work behind each `fastvep` subcommand.
//!
//! One module per command, so a change to `sa-build` does not mean scrolling
//! past the annotate loop. Everything here was one 5,154-line file; this module
//! keeps only what more than one command needs.

use anyhow::{Context, Result};
use std::fs::File;
use std::io;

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

pub(crate) fn wrap_maybe_gzip_reader(
    reader: Box<dyn io::Read>,
    source: &str,
) -> Result<Box<dyn io::Read>> {
    fastvep_cache::gzip::wrap_maybe_gzip(reader, source)
}
