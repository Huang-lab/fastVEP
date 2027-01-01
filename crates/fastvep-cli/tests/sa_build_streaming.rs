//! Regression tests for the streaming `.osa` builder (issue #55 / PR #54).
//!
//! These guard behaviors that the streaming path changed relative to the old
//! buffer-then-sort builder:
//!   * gzip/bgzip inputs are detected by magic bytes, not just by extension;
//!   * a build that fails mid-stream (unsorted input) errors clearly and leaves
//!     no corrupt partial `.osa`/`.osa.idx` behind.

use fastvep_cache::annotation::{AnnotationProvider, AnnotationValue};
use fastvep_cli::pipeline::run_sa_build;
use fastvep_sa::reader::SaReader;
use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output, Stdio};

const GNOMAD_SORTED: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=\"af\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"an\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t100\t.\tA\tG\t.\tPASS\tAF=0.01;AN=1000
chr1\t200\t.\tC\tT\t.\tPASS\tAF=0.02;AN=1000
chr2\t150\t.\tG\tA\t.\tPASS\tAF=0.3;AN=1000
";

const GNOMAD_UNSORTED: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=\"af\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"an\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t500\t.\tA\tG\t.\tPASS\tAF=0.01;AN=1000
chr1\t100\t.\tC\tT\t.\tPASS\tAF=0.02;AN=1000
";

fn gzip(data: &str) -> Vec<u8> {
    use flate2::{write::GzEncoder, Compression};
    let mut enc = GzEncoder::new(Vec::new(), Compression::default());
    enc.write_all(data.as_bytes()).unwrap();
    enc.finish().unwrap()
}

#[test]
fn streaming_build_rejects_unsorted_input_and_leaves_no_partial_files() {
    let tmp = tempfile::tempdir().unwrap();
    let src = tmp.path().join("gnomad.vcf");
    let out = tmp.path().join("db");
    fs::write(&src, GNOMAD_UNSORTED).unwrap();

    let err = run_sa_build(
        "gnomad",
        src.to_str().unwrap(),
        out.to_str().unwrap(),
        "GRCh38",
        None,
        &[],
        false,
    )
    .expect_err("unsorted input must fail the streaming build");

    let msg = err.to_string();
    assert!(msg.contains("not sorted"), "unexpected error: {msg}");
    assert!(
        msg.contains("bcftools sort") || msg.contains("chr1..chr22"),
        "sort error should tell the user how to fix it: {msg}"
    );

    // The streaming writer fills the .osa incrementally, so a mid-stream failure
    // must not leave a truncated database (or a stale index) on disk.
    assert!(
        !out.with_extension("osa").exists(),
        "partial .osa must be removed when the build fails"
    );
    assert!(
        !out.with_extension("osa.idx").exists(),
        "no .osa.idx should be left behind when the build fails"
    );
}

const REGIONS: &str = "chr1\t99\t200\tregion\t0.5\n";
const GENES: &str = "1\tp36.33\t1:10001-20000\tGene1\t\t113705\tprotein\t\tBRCA1\t\t\t\t\
                     Breast cancer, 114480 (3), Autosomal dominant\n";

/// A source of each kind, with a file of it and the extension of its database.
const OF_EACH_KIND: [(&str, &str, &str); 4] = [
    ("gnomad", GNOMAD_SORTED, "osa"),
    ("custom_vcf", GNOMAD_SORTED, "osa"),
    ("custom_bed", REGIONS, "osi"),
    ("omim", GENES, "oga"),
];

/// A release that was renamed on the way is still gzip. Read as it is, it has no record, which an
/// early build wrote as an empty database; the custom and the gene-level sources refused it, by a
/// message about UTF-8.
#[test]
fn a_build_detects_gzip_by_magic_bytes_not_extension() {
    for (source, text, extension) in OF_EACH_KIND {
        let tmp = tempfile::tempdir().unwrap();
        let [plain, zipped] = [text.as_bytes().to_vec(), gzip(text)].map(|content| {
            let (input, output) = (tmp.path().join("in.txt"), tmp.path().join("db"));
            fs::write(&input, content).unwrap();
            run_sa_build(
                source,
                input.to_str().unwrap(),
                output.to_str().unwrap(),
                "GRCh38",
                Some("own"),
                &[],
                false,
            )
            .unwrap_or_else(|e| panic!("{source}: {e:#}"));
            fs::read(output.with_extension(extension)).unwrap()
        });
        assert!(plain.len() > 10, "{source}: more than the 10-byte header");
        assert!(plain == zipped, "{source}: the two builds are one");
    }
}

/// `fastvep sa-build` of what comes through a pipe.
fn build_from_pipe(source: &str, content: &[u8], output: &Path, options: &[&str]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_fastvep"))
        .args(["sa-build", "--source", source, "-i", "/dev/stdin", "-o"])
        .arg(output)
        .args(["--assembly", "GRCh38", "--name", "own"])
        .args(options)
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    // A build that refuses its options leaves the pipe unread.
    let _ = child.stdin.take().unwrap().write_all(content);
    child.wait_with_output().unwrap()
}

/// A pipe can be read once and has no way back. A build that looks at the start of its input before it
/// reads it has to keep what it saw: without it the first records are missing, and nothing says so.
#[test]
fn a_build_from_a_pipe_is_the_build_from_the_file() {
    let clinvar = "##fileformat=VCFv4.1\n##fileDate=2026-10-04\n\
                   #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   1\t100\t7\tA\tG\t.\t.\tCLNSIG=Pathogenic\n";
    let phylop = "fixedStep chrom=chr1 start=100 step=1\n0.5\n0.75\n";
    let others = [("clinvar", clinvar, "osa"), ("phylop", phylop, "osa")];
    let sources = OF_EACH_KIND.into_iter().chain(others);
    for (source, text, extension) in sources {
        let tmp = tempfile::tempdir().unwrap();
        let [file, from_file] = ["in.txt", "from_file"].map(|name| tmp.path().join(name));
        fs::write(&file, text).unwrap();
        run_sa_build(
            source,
            file.to_str().unwrap(),
            from_file.to_str().unwrap(),
            "GRCh38",
            Some("own"),
            &[],
            false,
        )
        .unwrap();
        let expected = fs::read(from_file.with_extension(extension)).unwrap();
        for (content, name) in [(text.as_bytes().to_vec(), "plain"), (gzip(text), "gzip")] {
            let from_pipe = tmp.path().join(name);
            let run = build_from_pipe(source, &content, &from_pipe, &["--format", "osa"]);
            let message = String::from_utf8_lossy(&run.stderr);
            assert!(run.status.success(), "{source} {name}: {message}");
            let found = fs::read(from_pipe.with_extension(extension)).unwrap();
            assert!(found == expected, "{source} {name}: another database");
        }
    }
}

/// The types of the columns are in the header, which is read before the build starts.
#[test]
fn columns_that_the_header_describes_take_a_file() {
    let tmp = tempfile::tempdir().unwrap();
    let output = tmp.path().join("db");
    let options = ["--format", "osa2", "--extra-info", "AN"];
    let run = build_from_pipe("gnomad", GNOMAD_SORTED.as_bytes(), &output, &options);
    let message = String::from_utf8_lossy(&run.stderr);
    assert!(!run.status.success());
    assert!(
        message.contains("Give it a file and not a pipe"),
        "{message}"
    );
    assert!(!output.with_extension("osa2").exists());
}

/// PhyloP/GERP are per-base genome-wide sources and must build via the
/// streaming path (not buffer every position as a `Vec`) — see
/// `iter_phylop_auto`/`iter_score_tsv`/`iter_wigfix` in fastvep-sa. This
/// exercises both on-disk formats (wigFix and plain TSV) end to end
/// through `run_sa_build` and confirms the resulting `.osa` answers
/// positional queries correctly.
#[test]
fn streaming_build_handles_phylop_wigfix_and_gerp_tsv() {
    let tmp = tempfile::tempdir().unwrap();

    let wigfix = "\
fixedStep chrom=chr1 start=100 step=1
0.5
0.75
-1.25
fixedStep chrom=chr2 start=50 step=1
2.0
";
    let phylop_src = tmp.path().join("hg38.phyloP100way.wigFix");
    fs::write(&phylop_src, wigfix).unwrap();
    let phylop_out = tmp.path().join("phylop");
    run_sa_build(
        "phylop",
        phylop_src.to_str().unwrap(),
        phylop_out.to_str().unwrap(),
        "GRCh38",
        None,
        &[],
        false,
    )
    .unwrap();

    let phylop_reader = SaReader::open(&phylop_out.with_extension("osa")).unwrap();
    let hit = phylop_reader
        .annotate_position("chr1", 101, "", "")
        .unwrap()
        .expect("position 101 on chr1 should have a phyloP score");
    match hit {
        AnnotationValue::Positional(v) => {
            assert!(v.contains("0.75"), "unexpected phyloP value: {v}")
        }
        other => panic!("expected a positional phyloP value, got {other:?}"),
    }
    assert!(
        phylop_reader
            .annotate_position("chr2", 50, "", "")
            .unwrap()
            .is_some(),
        "second fixedStep block (chr2) should also be present"
    );

    let gerp_tsv = "\
chr1\t100\t1.234
chr1\t200\t-0.5
";
    let gerp_src = tmp.path().join("gerp_scores.tsv");
    fs::write(&gerp_src, gerp_tsv).unwrap();
    let gerp_out = tmp.path().join("gerp");
    run_sa_build(
        "gerp",
        gerp_src.to_str().unwrap(),
        gerp_out.to_str().unwrap(),
        "GRCh38",
        None,
        &[],
        false,
    )
    .unwrap();

    let gerp_reader = SaReader::open(&gerp_out.with_extension("osa")).unwrap();
    let hit = gerp_reader
        .annotate_position("chr1", 100, "", "")
        .unwrap()
        .expect("position 100 on chr1 should have a GERP score");
    match hit {
        AnnotationValue::Positional(v) => {
            assert!(v.contains("1.234"), "unexpected GERP value: {v}")
        }
        other => panic!("expected a positional GERP value, got {other:?}"),
    }
}
