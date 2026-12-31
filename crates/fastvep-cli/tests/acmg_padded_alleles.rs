//! A variant is classified alike whatever else its VCF record holds.
//!
//! A record has one REF for all of its ALTs, so an allele beside a longer one is written with bases
//! that it does not change: C>A at 165 and a deletion of the C before it are `164 GC GA,G`. A caller
//! that genotypes samples together writes many records like that. What the classifier reads by allele
//! has the change alone, `165 C A`, and it was asked for the allele as the record has it. So a variant
//! that a third of the population carries was not in gnomAD, which is PM2 in the place of BA1; the
//! curated results of its assays and its place on the list of BA1's exceptions were not found; a
//! conservation score was the score of another base; and ClinVar's own record of a splice variant was
//! taken for another variant at its splice site, which is PS1.
//!
//! These build the databases from their sources' own formats, and run the whole of `run_annotate`.

use fastvep_cli::pipeline::{run_annotate, run_sa_build, AnnotateConfig, PickFlags};
use serde_json::Value;
use std::fs;
use std::path::Path;

/// Exons at 1-60, 161-220 and 321-380.
const GFF3: &str = "##gff-version 3\n\
1\ttest\tgene\t1\t380\t.\t+\t.\tID=gene:ENSG_PAD;Name=PADTEST;gene_name=PADTEST;biotype=protein_coding\n\
1\ttest\tmRNA\t1\t380\t.\t+\t.\tID=transcript:ENST_PAD;Parent=gene:ENSG_PAD;biotype=protein_coding\n\
1\ttest\texon\t1\t60\t.\t+\t.\tID=exon:E1;Parent=transcript:ENST_PAD;rank=1\n\
1\ttest\texon\t161\t220\t.\t+\t.\tID=exon:E2;Parent=transcript:ENST_PAD;rank=2\n\
1\ttest\texon\t321\t380\t.\t+\t.\tID=exon:E3;Parent=transcript:ENST_PAD;rank=3\n\
1\ttest\tCDS\t1\t60\t.\t+\t0\tID=CDS:ENSP_PAD;Parent=transcript:ENST_PAD\n\
1\ttest\tCDS\t161\t220\t.\t+\t0\tID=CDS:ENSP_PAD;Parent=transcript:ENST_PAD\n\
1\ttest\tCDS\t321\t380\t.\t+\t0\tID=CDS:ENSP_PAD;Parent=transcript:ENST_PAD\n";

/// `GAGGCC` from 161, so that 165 is the middle base of an alanine codon, and an intron from 61 that
/// opens `GTATG` after an exon that ends in `T`.
fn reference() -> String {
    let exon1 = format!("ATG{}GCGTAT", "GCC".repeat(17));
    let intron1 = format!("GTATGTATCC{}CTAG", "C".repeat(86));
    let exon2 = format!("GAGGCC{}", "GCC".repeat(18));
    let intron2 = format!("GT{}AG", "C".repeat(96));
    let exon3 = format!("CTG{}TAA", "GCC".repeat(18));
    [exon1, intron1, exon2, intron2, exon3].concat()
}

/// C>A at 165, alone and beside a deletion: `(POS, REF, ALT)`, with the number of the allele.
const MISSENSE: [(u64, &str, &str, usize); 4] = [
    (165, "C", "A", 0),
    (165, "CC", "AC,C", 0),
    (164, "GC", "G,GA", 1),
    (163, "GGC", "GGA,G", 0),
];

/// G>A at 61, the first base of the intron, alone and beside a deletion.
const DONOR: [(u64, &str, &str, usize); 3] = [
    (61, "G", "A", 0),
    (61, "GT", "AT,G", 0),
    (60, "TG", "T,TA", 1),
];

struct World(tempfile::TempDir);

impl World {
    fn new() -> Self {
        let world = Self(tempfile::tempdir().unwrap());
        fs::create_dir(world.0.path().join("sa")).unwrap();
        world.write("genes.gff3", GFF3);
        world.write("genome.fa", &format!(">1\n{}\n", reference()));
        world
    }

    fn write(&self, name: &str, text: &str) -> String {
        let path = self.path(name);
        fs::write(&path, text).unwrap();
        path
    }

    fn path(&self, name: &str) -> String {
        self.0.path().join(name).to_string_lossy().into()
    }

    /// Build the database of `source` from a file in its own format.
    fn with(self, source: &str, text: &str) -> Self {
        let input = self.write(&format!("{source}.in"), text);
        let output = self.path(&format!("sa/{source}"));
        run_sa_build(source, &input, &output, "GRCh38", None, &[], false).unwrap();
        self
    }

    /// The row of one allele of a record, as `fastvep annotate --acmg --hgvs` writes it.
    fn row(&self, (pos, reference, alts, allele): (u64, &str, &str, usize)) -> Value {
        let text = |name: &str| {
            let path = self.path(name);
            Path::new(&path).exists().then_some(path)
        };
        let input = self.write(
            "in.vcf",
            &format!(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 1\t{pos}\t.\t{reference}\t{alts}\t.\tPASS\t.\n"
            ),
        );
        let output = self.path("out.json");
        run_annotate(AnnotateConfig {
            input,
            output: output.clone(),
            gff3: vec![self.path("genes.gff3")],
            fasta: Some(self.path("genome.fa")),
            output_format: "json".into(),
            pick: PickFlags::default(),
            hgvs: true,
            distance: 5000,
            cache_dir: None,
            transcript_cache: None,
            sa_dir: Some(self.path("sa")),
            sa_only: false,
            acmg: true,
            acmg_config: text("acmg.toml"),
            pick_order: None,
            functional_evidence: text("functional.tsv"),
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
        let records: Value = serde_json::from_str(&fs::read_to_string(output).unwrap()).unwrap();
        let rows = records[0]["transcript_consequences"].as_array().unwrap();
        assert_eq!(rows.len(), alts.split(',').count(), "{records}");
        rows[allele].clone()
    }
}

fn criterion<'r>(row: &'r Value, code: &str) -> &'r Value {
    let criteria = row["acmg"]["criteria"].as_array().unwrap();
    let is_it = |c: &&Value| {
        let written = c["code"].as_str().unwrap();
        written.split('_').next() == Some(code)
    };
    criteria.iter().find(is_it).unwrap()
}

fn met(row: &Value, code: &str) -> bool {
    criterion(row, code)["met"] == true
}

const VCF: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

fn with_a_common_variant() -> World {
    let gnomad = "1\t165\t.\tC\tA\t.\tPASS\tAF=0.3;AC=30000;AN=100000;nhomalt=4500\n";
    World::new().with("gnomad", &format!("{VCF}{gnomad}"))
}

#[test]
fn a_common_variant_is_common_beside_another_allele() {
    let clinvar =
        "1\t165\t7\tC\tA\t.\t.\tCLNSIG=Benign;CLNREVSTAT=reviewed_by_expert_panel;CLNDN=x\n";
    let world = with_a_common_variant().with("clinvar", &format!("{VCF}{clinvar}"));
    for record in MISSENSE {
        let row = world.row(record);
        assert_eq!(row["hgvsc"], "ENST_PAD:c.65C>A", "{record:?}: {row}");
        assert_eq!(row["gnomad"]["allAf"], 0.3, "{record:?}: {row}");
        assert_eq!(row["clinvar"]["significance"][0], "Benign", "{record:?}");
        assert_eq!(
            (met(&row, "BA1"), met(&row, "PM2")),
            (true, false),
            "{record:?}: {row}"
        );
    }
}

/// The deletion beside it is not in gnomAD, and does not become common for the company it keeps.
#[test]
fn an_allele_does_not_have_the_frequency_of_the_one_beside_it() {
    let world = with_a_common_variant();
    for record in [(164, "GC", "G", 0), (164, "GC", "G,GA", 0)] {
        let row = world.row(record);
        assert_eq!(row["gnomad"], Value::Null, "{record:?}: {row}");
        assert!(met(&row, "PM2") && !met(&row, "BA1"), "{record:?}: {row}");
    }
}

#[test]
fn a_curated_assay_and_a_curated_exception_are_those_of_the_change() {
    let world = with_a_common_variant();
    world.write("functional.tsv", "1\t165\tC\tA\tPS3\tstrong\t1\tassay\n");
    // the description is another variant's, so that only the coordinate can match
    world.write(
        "acmg.toml",
        "[[ba1_exceptions]]\ngene = \"PADTEST\"\nhgvs_c = \"c.1A>C\"\n\
         chrom = \"1\"\npos = 165\nref = \"C\"\nalt = \"A\"\n",
    );
    for record in MISSENSE {
        let row = world.row(record);
        assert!(met(&row, "PS3"), "{record:?}: {}", criterion(&row, "PS3"));
        assert!(!met(&row, "BA1"), "{record:?}: {}", criterion(&row, "BA1"));
    }
    // and not those of the allele beside it
    let deletion = world.row((164, "GC", "G,GA", 0));
    assert!(!met(&deletion, "PS3"), "{deletion}");
}

/// The file is written by someone who reads the VCF, so an allele is also found as the VCF has it.
#[test]
fn a_curated_assay_is_found_as_the_vcf_writes_the_allele() {
    let world = with_a_common_variant();
    world.write("functional.tsv", "1\t164\tGC\tGA\tPS3\tstrong\t1\tassay\n");
    assert!(met(&world.row((164, "GC", "G,GA", 1)), "PS3"));
}

/// PhyloP has a score for each base.
#[test]
fn the_conservation_is_that_of_the_base_that_changes() {
    let scores: String = (160..=170).map(|base| format!("0.{base}\n")).collect();
    let phylop = format!("fixedStep chrom=chr1 start=160 step=1\n{scores}");
    let world = World::new().with("phylop", &phylop);
    for record in MISSENSE {
        let row = world.row(record);
        assert_eq!(row["phylop"], 0.165, "{record:?}: {row}");
    }
}

/// PS1 for a variant of a canonical splice site is about *another* variant of that site.
#[test]
fn ps1_does_not_take_the_variants_own_record_for_another_variant() {
    let index = |changes: &[(&str, u64, &str, &str)]| {
        let rows: String = changes
            .iter()
            .map(|(hgvs, pos, reference, alternate)| {
                format!(
                    "1\tNM_1.1(PADTEST):{hgvs}\tPADTEST\tPathogenic\tGRCh38\t{pos}\t{reference}\t{alternate}\n"
                )
            })
            .collect();
        format!(
            "#AlleleID\tName\tGeneSymbol\tClinicalSignificance\tAssembly\tPositionVCF\tReferenceAlleleVCF\tAlternateAlleleVCF\n{rows}"
        )
    };
    let own = ("c.60+1G>A", 61, "G", "A");
    let another = ("c.60+2T>C", 62, "T", "C");
    for (in_clinvar, expected) in [(vec![own], false), (vec![own, another], true)] {
        let world = World::new().with("clinvar_protein", &index(&in_clinvar));
        for record in DONOR {
            let row = world.row(record);
            let ps1 = criterion(&row, "PS1");
            assert_eq!(ps1["evaluated"], true, "{record:?}: {ps1}");
            assert_eq!(ps1["met"], expected, "{in_clinvar:?}, {record:?}: {ps1}");
        }
    }
}

/// Bases put into a splice site can leave it a splice site (`c.802-2dupA` of PTEN has the intron still
/// end in `AG`), so PVS1 asks for a prediction of its loss before it applies to an insertion.
#[test]
fn an_insertion_is_an_insertion_beside_another_allele() {
    let world = with_a_common_variant();
    world.write(
        "acmg.toml",
        "[gene_overrides.PADTEST]\nmechanism = \"LOF\"\n",
    );
    let alone = world.row((61, "G", "GA", 0));
    let beside_a_substitution = world.row((61, "G", "A,GA", 1));
    for row in [&alone, &beside_a_substitution] {
        let pvs1 = criterion(row, "PVS1");
        assert_eq!(row["consequence_terms"][0], "splice_donor_variant", "{row}");
        assert_eq!(pvs1["met"], false, "{pvs1}");
        assert!(
            pvs1["summary"].as_str().unwrap().contains("pure insertion"),
            "{pvs1}"
        );
    }
    // the substitution beside it is the loss of the site
    assert!(met(&world.row((61, "G", "A,GA", 0)), "PVS1"));
}
