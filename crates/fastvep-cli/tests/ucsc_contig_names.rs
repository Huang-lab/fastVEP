//! UCSC names the unplaced, unlocalised and alternate contigs of GRCh38 by the chromosome they are
//! on and their accession (`chr16_KI270728v1_random`), where Ensembl's GFF3 and FASTA name them by
//! the accession alone (`KI270728.1`) (#198).
//!
//! `chr1` and `1`, and the mitochondrion's four names, were matched; these were not, and two things
//! followed. A transcript on such a contig got no sequence (`Chromosome 'KI270728.1' not found in
//! FASTA index`), and a variant on it, in a VCF named like the FASTA, never reached the transcript:
//! it was an `intergenic_variant` with no warning, because the contig is in the reference.
//!
//! The gene is one transcript with three exons on the contig `KI270728.1`, and a missense change
//! at 165 (`GCC` to `GAC`, Ala to Asp). The reference is the same sequence under the name of the
//! gene model and under the other one, and the VCF is in each, so every pairing of the three
//! names is run: through the CLI's loop, through the library's (which the web server runs), and
//! through a cache built by `fastvep cache`.

use fastvep_cli::pipeline::{run_annotate, AnnotateConfig, PickFlags};
use serde_json::Value;
use std::fs;
use std::path::Path;

const ENSEMBL: &str = "KI270728.1";
const UCSC: &str = "chr16_KI270728v1_random";

fn gff3(contig: &str) -> String {
    format!(
        "##gff-version 3\n\
{contig}\ttest\tgene\t1\t380\t.\t+\t.\tID=gene:ENSG_ALT;Name=ALTTEST;gene_name=ALTTEST;biotype=protein_coding\n\
{contig}\ttest\tmRNA\t1\t380\t.\t+\t.\tID=transcript:ENST_ALT;Parent=gene:ENSG_ALT;biotype=protein_coding\n\
{contig}\ttest\texon\t1\t60\t.\t+\t.\tID=exon:E1;Parent=transcript:ENST_ALT;rank=1\n\
{contig}\ttest\texon\t161\t220\t.\t+\t.\tID=exon:E2;Parent=transcript:ENST_ALT;rank=2\n\
{contig}\ttest\texon\t321\t380\t.\t+\t.\tID=exon:E3;Parent=transcript:ENST_ALT;rank=3\n\
{contig}\ttest\tCDS\t1\t60\t.\t+\t0\tID=CDS:ENSP_ALT;Parent=transcript:ENST_ALT\n\
{contig}\ttest\tCDS\t161\t220\t.\t+\t0\tID=CDS:ENSP_ALT;Parent=transcript:ENST_ALT\n\
{contig}\ttest\tCDS\t321\t380\t.\t+\t0\tID=CDS:ENSP_ALT;Parent=transcript:ENST_ALT\n"
    )
}

fn reference() -> String {
    let exon1 = format!("ATG{}GCGTAT", "GCC".repeat(17));
    let intron1 = format!("GTATGTATCC{}CTAG", "C".repeat(86));
    let exon2 = format!("GAGGCC{}", "GCC".repeat(18));
    let intron2 = format!("GT{}AG", "C".repeat(96));
    let exon3 = format!("CTG{}TAA", "GCC".repeat(18));
    let seq = format!("{exon1}{intron1}{exon2}{intron2}{exon3}");
    assert_eq!(seq.len(), 380);
    seq
}

fn vcf(contig: &str) -> String {
    format!("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{contig}\t165\t.\tC\tA\t.\tPASS\t.\n")
}

struct World {
    dir: tempfile::TempDir,
}

impl World {
    /// The gene model on `gff3_contig`, the reference on `fasta_contig`.
    fn new(gff3_contig: &str, fasta_contig: &str) -> Self {
        let dir = tempfile::tempdir().unwrap();
        fs::write(dir.path().join("genes.gff3"), gff3(gff3_contig)).unwrap();
        fs::write(
            dir.path().join("genome.fa"),
            format!(">{fasta_contig}\n{}\n", reference()),
        )
        .unwrap();
        Self { dir }
    }

    fn path(&self, name: &str) -> String {
        self.dir.path().join(name).to_string_lossy().into()
    }

    fn config(&self, vcf_contig: &str, output: &str) -> AnnotateConfig {
        let input = self.path("in.vcf");
        fs::write(&input, vcf(vcf_contig)).unwrap();
        AnnotateConfig {
            input,
            output: self.path(output),
            gff3: vec![self.path("genes.gff3")],
            fasta: Some(self.path("genome.fa")),
            output_format: "json".into(),
            pick: PickFlags::default(),
            hgvs: true,
            distance: 5000,
            cache_dir: None,
            transcript_cache: None,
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
        }
    }
}

/// The one transcript row of the one variant: its terms, protein change and HGVSc.
fn row(output: &Path) -> (Vec<String>, Option<String>, Option<String>, Option<String>) {
    let variants: Vec<Value> = serde_json::from_str(&fs::read_to_string(output).unwrap()).unwrap();
    assert_eq!(variants.len(), 1);
    let rows = variants[0]["transcript_consequences"]
        .as_array()
        .unwrap_or_else(|| panic!("no transcript row: {}", variants[0]));
    assert_eq!(rows.len(), 1, "{}", variants[0]);
    let text = |key: &str| rows[0][key].as_str().map(str::to_string);
    (
        rows[0]["consequence_terms"]
            .as_array()
            .unwrap()
            .iter()
            .map(|t| t.as_str().unwrap().to_string())
            .collect(),
        text("transcript_id"),
        text("amino_acids"),
        text("hgvsc"),
    )
}

fn missense() -> (Vec<String>, Option<String>, Option<String>, Option<String>) {
    (
        vec!["missense_variant".to_string()],
        Some("ENST_ALT".to_string()),
        Some("A/D".to_string()),
        Some("ENST_ALT:c.65C>A".to_string()),
    )
}

/// The issue's reproduction: the gene model in Ensembl's name and the reference and the VCF in
/// UCSC's. Before, no transcript had a sequence and the record was `intergenic_variant`.
#[test]
fn a_ucsc_named_reference_and_vcf_reach_an_ensembl_named_gene_model() {
    let world = World::new(ENSEMBL, UCSC);
    run_annotate(world.config(UCSC, "out.json")).expect("annotation should succeed");
    assert_eq!(row(Path::new(&world.path("out.json"))), missense());
}

/// Every pairing of the names of the three inputs gives the same row.
#[test]
fn every_pairing_of_the_two_spellings_gives_the_same_row() {
    for (gff3_contig, fasta_contig, vcf_contig) in [
        (ENSEMBL, ENSEMBL, ENSEMBL),
        (ENSEMBL, ENSEMBL, UCSC),
        (ENSEMBL, UCSC, ENSEMBL),
        (ENSEMBL, UCSC, UCSC),
        (UCSC, ENSEMBL, ENSEMBL),
        (UCSC, ENSEMBL, UCSC),
        (UCSC, UCSC, ENSEMBL),
        (UCSC, UCSC, UCSC),
    ] {
        let world = World::new(gff3_contig, fasta_contig);
        run_annotate(world.config(vcf_contig, "out.json")).unwrap_or_else(|e| {
            panic!("gff3 {gff3_contig}, fasta {fasta_contig}, vcf {vcf_contig}: {e:#}")
        });
        assert_eq!(
            row(Path::new(&world.path("out.json"))),
            missense(),
            "gff3 {gff3_contig}, fasta {fasta_contig}, vcf {vcf_contig}"
        );
    }
}

/// A cache built with a FASTA names its contigs as the FASTA does, so that the run that reads it
/// matches a VCF of either spelling.
#[test]
fn a_cache_built_over_a_ucsc_named_fasta_is_in_its_names_and_answers_both() {
    let world = World::new(ENSEMBL, UCSC);
    let cache = world.path("alt.cache");
    // The command a user runs, as the binary: the build of a cache is not an API of the crate.
    let built = std::process::Command::new(env!("CARGO_BIN_EXE_fastvep"))
        .args(["cache", "--gff3", &world.path("genes.gff3")])
        .args([
            "--fasta",
            &world.path("genome.fa"),
            "-o",
            &cache,
            "--no-progress",
        ])
        .output()
        .expect("fastvep cache runs");
    assert!(
        built.status.success(),
        "{}",
        String::from_utf8_lossy(&built.stderr)
    );
    assert!(
        !String::from_utf8_lossy(&built.stderr).contains("could not build sequences"),
        "{}",
        String::from_utf8_lossy(&built.stderr)
    );

    let transcripts = fastvep_cache::transcript_cache::load_cache(Path::new(&cache)).unwrap();
    assert_eq!(transcripts.len(), 1);
    assert_eq!(
        &*transcripts[0].chromosome, UCSC,
        "named as the FASTA names it"
    );
    assert!(
        transcripts[0].spliced_seq.is_some(),
        "its sequence is built, which is what the report says did not happen"
    );

    for vcf_contig in [UCSC, ENSEMBL] {
        let mut config = world.config(vcf_contig, "from_cache.json");
        config.gff3 = vec![];
        config.transcript_cache = Some(cache.clone());
        run_annotate(config).unwrap_or_else(|e| panic!("vcf {vcf_contig}: {e:#}"));
        assert_eq!(
            row(Path::new(&world.path("from_cache.json"))),
            missense(),
            "a cache of a UCSC-named reference and a VCF named {vcf_contig}"
        );
    }
}

/// The library's loop, the one the web server runs.
#[test]
fn the_library_matches_the_two_spellings_too() {
    for (gff3_contig, fasta_contig, vcf_contig) in [
        (ENSEMBL, UCSC, UCSC),
        (ENSEMBL, UCSC, ENSEMBL),
        (UCSC, ENSEMBL, ENSEMBL),
        (UCSC, ENSEMBL, UCSC),
    ] {
        let world = World::new(gff3_contig, fasta_contig);
        let mut ctx = fastvep_annotate::AnnotationContext::new(
            Some(&world.path("genes.gff3")),
            Some(&world.path("genome.fa")),
            None,
            5000,
        )
        .unwrap_or_else(|e| panic!("{gff3_contig}/{fasta_contig}: {e:#}"));
        ctx.hgvs = true;
        let variants = ctx.annotate_vcf_text(&vcf(vcf_contig), None).unwrap();
        let rows = variants[0]["transcript_consequences"].as_array().unwrap();
        assert_eq!(
            rows.len(),
            1,
            "gff3 {gff3_contig}, fasta {fasta_contig}, vcf {vcf_contig}: {}",
            variants[0]
        );
        assert_eq!(
            rows[0]["consequence_terms"],
            serde_json::json!(["missense_variant"]),
            "gff3 {gff3_contig}, fasta {fasta_contig}, vcf {vcf_contig}"
        );
        assert_eq!(rows[0]["amino_acids"], "A/D");
    }
}

/// A contig that is no spelling of anything the run has is still unknown, and the pairing is not
/// made by accident: another accession, another version of it, and the same accession under
/// another chromosome's name are other contigs to a run whose only record is on one of them.
#[test]
fn another_accession_is_another_contig() {
    let world = World::new(ENSEMBL, UCSC);
    for other in [
        "chr16_KI270729v1_random",
        "KI270729.1",
        "chr16_KI270728v2_random",
        "KI270728.2",
    ] {
        let error = run_annotate(world.config(other, "other.json"))
            .expect_err("a run with no record on a contig of its inputs is an error");
        let said = format!("{error:#}");
        assert!(
            said.contains("none of the 1 records") && said.contains(other),
            "{other}: {said}"
        );
    }
}

/// A GFF3 read through its tabix index (only the features near the input's variants) names its
/// contigs in the index, and the region of a record is asked for by the VCF's name for the contig:
/// `chr16_KI270728v1_random` is `KI270728.1` there too, in either direction.
#[test]
fn a_tabix_indexed_gff3_is_asked_for_the_other_spelling_of_a_contig() {
    use noodles_bgzf as bgzf;
    use noodles_core::Position;
    use noodles_csi::binning_index::index::header::format::CoordinateSystem;
    use noodles_csi::binning_index::index::header::Format;
    use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
    use noodles_csi::binning_index::index::Header;
    use noodles_csi::binning_index::Indexer;
    use noodles_tabix as tabix;
    use std::io::Write;

    // the last: an index of UCSC's names with the `chr` left off, which `chr` and the accession were
    // both matched to before, and is the one spelling of the three that no table lists
    for (indexed_as, vcf_contig) in [
        (ENSEMBL, UCSC),
        (UCSC, ENSEMBL),
        (ENSEMBL, ENSEMBL),
        ("16_KI270728v1_random", UCSC),
    ] {
        let world = World::new(indexed_as, UCSC);
        // the GFF3 as a bgzipped, indexed file, its records in coordinate order
        let gz = world.dir.path().join("genes.gff3.gz");
        let mut writer = bgzf::io::Writer::new(fs::File::create(&gz).unwrap());
        let mut indexer = Indexer::default();
        let mut lines: Vec<String> = gff3(indexed_as)
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(str::to_string)
            .collect();
        lines.sort_by_key(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[3].parse::<u64>().unwrap(), f[4].parse::<u64>().unwrap())
        });
        for line in &lines {
            let start_vp = writer.virtual_position();
            writer.write_all(line.as_bytes()).unwrap();
            writer.write_all(b"\n").unwrap();
            let end_vp = writer.virtual_position();
            let f: Vec<&str> = line.split('\t').collect();
            let start = Position::try_from(f[3].parse::<usize>().unwrap()).unwrap();
            let end = Position::try_from(f[4].parse::<usize>().unwrap()).unwrap();
            indexer
                .add_record(Some((0, start, end, true)), Chunk::new(start_vp, end_vp))
                .unwrap();
        }
        writer.finish().unwrap();
        let header = Header::builder()
            .set_format(Format::Generic(CoordinateSystem::Gff))
            .set_reference_sequence_name_index(0)
            .set_start_position_index(3)
            .set_end_position_index(Some(4))
            .set_line_comment_prefix(b'#')
            .set_line_skip_count(0)
            .set_reference_sequence_names(std::iter::once(indexed_as).map(Into::into).collect())
            .build();
        tabix::fs::write(
            world.dir.path().join("genes.gff3.gz.tbi"),
            &indexer.set_header(header).build(1),
        )
        .unwrap();

        let mut config = world.config(vcf_contig, "tabix.json");
        config.gff3 = vec![gz.to_string_lossy().into()];
        run_annotate(config)
            .unwrap_or_else(|e| panic!("indexed as {indexed_as}, vcf {vcf_contig}: {e:#}"));
        assert_eq!(
            row(Path::new(&world.path("tabix.json"))),
            missense(),
            "a tabix index of {indexed_as} and a VCF named {vcf_contig}"
        );
    }
}
