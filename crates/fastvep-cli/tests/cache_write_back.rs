//! A run writes a transcript cache back only if what it holds in memory differs from what is on
//! disk (#200).
//!
//! It used to write it whenever some transcript it needed the sequence of had none, which is also
//! true of a transcript that never gets one: one on a contig the FASTA does not have, or any of a
//! run with no `--fasta`. A cache with one in it was rewritten, with nothing new in it, by every run
//! that read it. For a cache that the tasks of a pipeline share that is the whole file written to a
//! reference directory by each of them, atomic but pointless, and a warning from each that cannot
//! write there.
//!
//! The world is one gene with a coding transcript, a lncRNA (a non-coding transcript, whose
//! sequence only `--hgvs` reads) and a coding transcript on a contig that the FASTA does not have.

use fastvep_cli::pipeline::{
    run_annotate, run_cache_build, AnnotateConfig, CacheBuildOptions, PickFlags,
};
use std::fs;
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime};

const GFF3: &str = "##gff-version 3\n\
1\ttest\tgene\t1\t380\t.\t+\t.\tID=gene:G1;Name=GENE1;biotype=protein_coding\n\
1\ttest\tmRNA\t1\t380\t.\t+\t.\tID=transcript:T1;Parent=gene:G1;biotype=protein_coding\n\
1\ttest\texon\t1\t60\t.\t+\t.\tID=exon:E1;Parent=transcript:T1;rank=1\n\
1\ttest\texon\t161\t220\t.\t+\t.\tID=exon:E2;Parent=transcript:T1;rank=2\n\
1\ttest\texon\t321\t380\t.\t+\t.\tID=exon:E3;Parent=transcript:T1;rank=3\n\
1\ttest\tCDS\t1\t60\t.\t+\t0\tID=CDS:P1;Parent=transcript:T1\n\
1\ttest\tCDS\t161\t220\t.\t+\t0\tID=CDS:P1;Parent=transcript:T1\n\
1\ttest\tCDS\t321\t380\t.\t+\t0\tID=CDS:P1;Parent=transcript:T1\n\
1\ttest\tgene\t100\t300\t.\t-\t.\tID=gene:G2;Name=LNC1;biotype=lncRNA\n\
1\ttest\tlnc_RNA\t100\t300\t.\t-\t.\tID=transcript:T2;Parent=gene:G2;biotype=lncRNA\n\
1\ttest\texon\t100\t300\t.\t-\t.\tID=exon:E4;Parent=transcript:T2;rank=1\n\
KI270727.1\ttest\tgene\t1\t60\t.\t+\t.\tID=gene:G3;Name=GENE3;biotype=protein_coding\n\
KI270727.1\ttest\tmRNA\t1\t60\t.\t+\t.\tID=transcript:T3;Parent=gene:G3;biotype=protein_coding\n\
KI270727.1\ttest\texon\t1\t60\t.\t+\t.\tID=exon:E5;Parent=transcript:T3;rank=1\n\
KI270727.1\ttest\tCDS\t1\t60\t.\t+\t0\tID=CDS:P3;Parent=transcript:T3\n";

fn reference() -> String {
    let exon1 = format!("ATG{}GCGTAT", "GCC".repeat(17));
    let intron1 = format!("GTATGTATCC{}CTAG", "C".repeat(86));
    let exon2 = format!("GAGGCC{}", "GCC".repeat(18));
    let intron2 = format!("GT{}AG", "C".repeat(96));
    let exon3 = format!("CTG{}TAA", "GCC".repeat(18));
    format!("{exon1}{intron1}{exon2}{intron2}{exon3}")
}

struct World {
    dir: tempfile::TempDir,
}

impl World {
    fn new() -> Self {
        let dir = tempfile::tempdir().unwrap();
        fs::write(dir.path().join("genes.gff3"), GFF3).unwrap();
        fs::write(
            dir.path().join("genome.fa"),
            format!(">1\n{}\n", reference()),
        )
        .unwrap();
        fs::write(
            dir.path().join("in.vcf"),
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t165\t.\tC\tA\t.\tPASS\t.\n",
        )
        .unwrap();
        Self { dir }
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    fn s(&self, name: &str) -> String {
        self.path(name).to_string_lossy().into()
    }

    /// The cache `fastvep cache` makes, with the FASTA or without, and the non-coding sequences
    /// with `hgvs`.
    fn build_cache(&self, fasta: bool, hgvs: bool) -> PathBuf {
        let cache = self.path("shared.cache");
        run_cache_build(
            &[self.s("genes.gff3")],
            fasta.then(|| self.s("genome.fa")).as_deref(),
            None,
            cache.to_str().unwrap(),
            CacheBuildOptions {
                hgvs,
                show_progress: false,
            },
        )
        .expect("the cache should build");
        cache
    }

    /// One `annotate` run. `cache` names the transcript cache, or is the sidecar of the GFF3.
    fn annotate(&self, cache: Option<&Path>, fasta: bool, hgvs: bool) {
        run_annotate(AnnotateConfig {
            input: self.s("in.vcf"),
            output: self.s("out.vcf"),
            // a cache read as it is, and the GFF3 only for a run that has none
            gff3: if cache.is_some() {
                vec![]
            } else {
                vec![self.s("genes.gff3")]
            },
            fasta: fasta.then(|| self.s("genome.fa")),
            output_format: "vcf".into(),
            pick: PickFlags::default(),
            hgvs,
            distance: 5000,
            cache_dir: None,
            transcript_cache: cache.map(|p| p.to_string_lossy().into()),
            sa_dir: None,
            sa_only: false,
            acmg: false,
            acmg_config: None,
            pick_order: None,
            functional_evidence: None,
            proband: None,
            mother: None,
            father: None,
            gene_list: None,
            explicit_alleles: false,
            qc_rules: None,
            show_progress: false,
            compat: Default::default(),
            columns: Default::default(),
            exclude: Default::default(),
        })
        .expect("annotation should succeed");
    }
}

/// What a file is, to the byte and to the moment it was last written.
#[derive(Debug, PartialEq, Eq)]
struct Stamp {
    bytes: Vec<u8>,
    modified: SystemTime,
}

fn stamp(path: &Path) -> Stamp {
    Stamp {
        bytes: fs::read(path).unwrap(),
        modified: fs::metadata(path).unwrap().modified().unwrap(),
    }
}

/// Run `again` and say whether it wrote `path`: a rewrite with the same bytes is still a rewrite,
/// and is the thing the report is about, so the time it was last written counts and not only
/// what is in it. The file is first given a modification time in the past, so that a write of
/// any kind, however soon, leaves a different one.
fn writes(path: &Path, again: impl FnOnce()) -> bool {
    let long_ago = backdate(path, 3600);
    let before = stamp(path);
    assert_eq!(
        before.modified, long_ago,
        "the file system keeps the time it is given"
    );
    again();
    stamp(path) != before
}

/// Give `path` the modification time it would have had `seconds` ago, and say which.
fn backdate(path: &Path, seconds: u64) -> SystemTime {
    let then = SystemTime::now() - Duration::from_secs(seconds);
    fs::OpenOptions::new()
        .write(true)
        .open(path)
        .unwrap()
        .set_modified(then)
        .unwrap();
    then
}

fn sequence_of(cache: &Path, transcript: &str) -> bool {
    fastvep_cache::transcript_cache::load_cache(cache)
        .unwrap()
        .iter()
        .find(|t| &*t.stable_id == transcript)
        .unwrap_or_else(|| panic!("no {transcript}"))
        .spliced_seq
        .is_some()
}

/// The report: a cache from `fastvep cache --fasta` is written by the first `annotate --hgvs` (it
/// builds the non-coding sequences, which the cache lacks, and that is a change), and by no run
/// after it, though the transcript on a contig the FASTA lacks never gets a sequence.
#[test]
fn a_cache_is_written_by_the_run_that_adds_to_it_and_by_no_run_after() {
    let world = World::new();
    let cache = world.build_cache(true, false);
    assert!(sequence_of(&cache, "T1"));
    assert!(
        !sequence_of(&cache, "T2"),
        "a non-coding sequence is for --hgvs"
    );
    assert!(!sequence_of(&cache, "T3"), "its contig is not in the FASTA");

    assert!(
        writes(&cache, || world.annotate(Some(&cache), true, true)),
        "the first run with --hgvs builds the lncRNA's sequence, which is new"
    );
    assert!(sequence_of(&cache, "T2"));
    assert!(!sequence_of(&cache, "T3"));

    for run in 2..=3 {
        assert!(
            !writes(&cache, || world.annotate(Some(&cache), true, true)),
            "run {run} built nothing, and wrote the cache"
        );
    }
}

/// `fastvep cache --hgvs` builds what `annotate --hgvs` would, so that run finds the cache whole
/// and never writes it: it can be a file in a directory that the run cannot write to.
#[test]
fn a_cache_built_with_hgvs_is_not_written_by_the_first_run_with_hgvs() {
    let world = World::new();
    let cache = world.build_cache(true, true);
    assert!(sequence_of(&cache, "T1") && sequence_of(&cache, "T2"));
    assert!(!sequence_of(&cache, "T3"));

    assert!(
        !writes(&cache, || world.annotate(Some(&cache), true, true)),
        "nothing was left to build but a contig the FASTA lacks"
    );
}

/// A run that needs no non-coding sequence leaves a cache without them as it is, and so does a run
/// with no FASTA at all, which has nothing to build with.
#[test]
fn a_run_that_builds_nothing_leaves_the_cache_alone() {
    let world = World::new();
    let cache = world.build_cache(true, false);
    assert!(
        !writes(&cache, || world.annotate(Some(&cache), true, false)),
        "without --hgvs the lncRNA's sequence is not wanted"
    );

    let without_sequences = world.build_cache(false, false);
    assert!(!sequence_of(&without_sequences, "T1"));
    assert!(
        !writes(&without_sequences, || world.annotate(
            Some(&without_sequences),
            false,
            false
        )),
        "no FASTA, so nothing to build with, and the cache is as it was"
    );
}

/// What the write-back is for stays: a run that has the FASTA and finds the cache without the
/// sequences builds them, and saves them, once.
#[test]
fn a_run_with_the_fasta_adds_the_sequences_a_cache_lacks_once() {
    let world = World::new();
    let cache = world.build_cache(false, false);
    assert!(!sequence_of(&cache, "T1"));

    assert!(writes(&cache, || world.annotate(Some(&cache), true, false)));
    assert!(sequence_of(&cache, "T1"), "the sequence is in the file");
    assert!(!writes(&cache, || world.annotate(
        Some(&cache),
        true,
        false
    )));
}

/// A cache named on the command line that is not there yet is made by the run, and left alone by
/// the next.
#[test]
fn a_named_cache_that_does_not_exist_is_made_by_the_first_run_and_not_by_the_next() {
    let world = World::new();
    let cache = world.path("new.cache");
    assert!(!cache.exists());
    run_annotate(AnnotateConfig {
        input: world.s("in.vcf"),
        output: world.s("out.vcf"),
        gff3: vec![world.s("genes.gff3")],
        fasta: Some(world.s("genome.fa")),
        output_format: "vcf".into(),
        pick: PickFlags::default(),
        hgvs: true,
        distance: 5000,
        cache_dir: None,
        transcript_cache: Some(cache.to_string_lossy().into()),
        sa_dir: None,
        sa_only: false,
        acmg: false,
        acmg_config: None,
        pick_order: None,
        functional_evidence: None,
        proband: None,
        mother: None,
        father: None,
        gene_list: None,
        explicit_alleles: false,
        qc_rules: None,
        show_progress: false,
        compat: Default::default(),
        columns: Default::default(),
        exclude: Default::default(),
    })
    .expect("annotation should succeed");
    assert!(
        cache.exists(),
        "the first run makes the cache it was told to use"
    );
    assert!(sequence_of(&cache, "T1") && sequence_of(&cache, "T2"));

    assert!(!writes(&cache, || world.annotate(Some(&cache), true, true)));
}

/// The same for the sidecar next to the GFF3: made by the first run, written again only by a run
/// that adds to it.
#[test]
fn the_sidecar_is_written_by_the_run_that_makes_it_and_by_no_run_after() {
    let world = World::new();
    let sidecar = world.path("genes.gff3.fastvep.cache");
    assert!(!sidecar.exists());
    // A sidecar is read only if it is newer than its GFF3, and `writes` gives it a time an hour ago.
    backdate(&world.path("genes.gff3"), 7200);

    world.annotate(None, true, true);
    assert!(sidecar.exists());
    assert!(sequence_of(&sidecar, "T1") && sequence_of(&sidecar, "T2"));

    for run in 2..=3 {
        assert!(
            !writes(&sidecar, || world.annotate(None, true, true)),
            "run {run} read the sidecar, built nothing and wrote it"
        );
    }
}
