//! PM3 from a trio, end to end: what it is contingent on, and how its points are scored.
//!
//! PM3 is contingent on the allele frequency of the variant it assesses and of the variant on the
//! other allele (ClinGen SVI PM3 recommendation v1.0, "Allele Frequency"; #195).
//! A common allele is homozygous in a recessive gene because it is common, and a common
//! pathogenic allele is in trans with something in many carriers by chance, so PM3 counts neither.
//! Before, `evaluate_pm3` added 0.5 points for any homozygous proband in a recessive gene without
//! looking at the frequency, and a trio with a child homozygous for a variant of allele frequency
//! 0.3 was called `BA1` and `PM3_Supporting` at once.
//!
//! Its points follow SVI's Table 1, and a partner is scored by the class ClinVar gives it.
//! The class is read from the database's own spelling, `Likely_pathogenic`, which neither loop did.
//!
//! These run the whole chain, from a gnomAD database and a ClinVar database built by
//! `run_sa_build` and a trio VCF, through the two per-variant loops (the CLI's and the library's,
//! which is the one the web server runs; each has its own compound-het pass), to the written
//! classification.

use fastvep_cli::pipeline::{run_annotate, run_sa_build, AnnotateConfig, PickFlags};
use serde_json::Value;
use std::fs;
use std::path::Path;

/// One forward-strand gene with a three-exon transcript. Positions 165, 168 and 171 are the middle
/// base of `GCC` codons, so `C` to `A` is Ala to Asp at each.
const GFF3: &str = "##gff-version 3\n\
1\ttest\tgene\t1\t380\t.\t+\t.\tID=gene:ENSG_PM3;Name=PM3TEST;gene_name=PM3TEST;biotype=protein_coding\n\
1\ttest\tmRNA\t1\t380\t.\t+\t.\tID=transcript:ENST_PM3;Parent=gene:ENSG_PM3;biotype=protein_coding\n\
1\ttest\texon\t1\t60\t.\t+\t.\tID=exon:E1;Parent=transcript:ENST_PM3;rank=1\n\
1\ttest\texon\t161\t220\t.\t+\t.\tID=exon:E2;Parent=transcript:ENST_PM3;rank=2\n\
1\ttest\texon\t321\t380\t.\t+\t.\tID=exon:E3;Parent=transcript:ENST_PM3;rank=3\n\
1\ttest\tCDS\t1\t60\t.\t+\t0\tID=CDS:ENSP_PM3;Parent=transcript:ENST_PM3\n\
1\ttest\tCDS\t161\t220\t.\t+\t0\tID=CDS:ENSP_PM3;Parent=transcript:ENST_PM3\n\
1\ttest\tCDS\t321\t380\t.\t+\t0\tID=CDS:ENSP_PM3;Parent=transcript:ENST_PM3\n";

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

/// The gene's one disease, autosomal recessive, in the layout `clingen_gdv_to_oga.py` writes.
const GENEMAP: &str = "# Synthetic genemap2 from ClinGen Gene-Disease Validity\n\
# col5=mim_proxy (always 0), col8=gene_symbol, col12=phenotypes\n\
\t\t\t\t\t0\t\t\tPM3TEST\t\t\t\ta recessive syndrome (ClinGen Definitive/AR, MONDO:0000001)\n";

const RARE: f64 = 1e-5;
const COMMON: f64 = 0.3;

/// A gnomAD record of `C>A` at each `(position, af)`, out of 100,000 alleles.
fn gnomad_vcf(records: &[(u64, f64)]) -> String {
    let mut vcf =
        String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    for (pos, af) in records {
        let ac = ((af * 100_000.0).round() as u64).max(1);
        vcf.push_str(&format!(
            "1\t{pos}\t.\tC\tA\t.\tPASS\tAF={af};AC={ac};AN=100000;nhomalt=0\n"
        ));
    }
    vcf
}

/// ClinVar's verdict at each `(position, CLNSIG)`, from an expert panel.
fn clinvar_vcf(records: &[(u64, &str)]) -> String {
    let mut vcf =
        String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    for (i, (pos, significance)) in records.iter().enumerate() {
        vcf.push_str(&format!(
            "1\t{pos}\t{}\tC\tA\t.\t.\tCLNSIG={significance};CLNREVSTAT=reviewed_by_expert_panel;\
             CLNDN=synthetic;CLNVC=single_nucleotide_variant\n",
            1000 + i
        ));
    }
    vcf
}

/// A trio VCF: each row is `(position, child, mother, father)` genotypes.
fn trio_vcf(rows: &[(u64, &str, &str, &str)]) -> String {
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tmother\tfather\n",
    );
    for (pos, child, mother, father) in rows {
        vcf.push_str(&format!(
            "1\t{pos}\t.\tC\tA\t.\tPASS\t.\tGT\t{child}\t{mother}\t{father}\n"
        ));
    }
    vcf
}

fn build(dir: &Path, source: &str, input: &str, text: &str) {
    let path = dir.join(format!("{source}.in"));
    fs::write(&path, text).unwrap();
    run_sa_build(
        source,
        path.to_str().unwrap(),
        dir.join("sa").join(source).to_str().unwrap(),
        "GRCh38",
        None,
        &[],
        false,
    )
    .unwrap_or_else(|e| panic!("building {input}: {e}"));
}

/// Everything a run reads, on disk.
fn world(gnomad: &[(u64, f64)], clinvar: &[(u64, &str)], trio: &str) -> tempfile::TempDir {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::create_dir(dir.join("sa")).unwrap();
    build(dir, "omim", "the disease", GENEMAP);
    build(dir, "gnomad", "gnomAD", &gnomad_vcf(gnomad));
    if !clinvar.is_empty() {
        build(dir, "clinvar", "ClinVar", &clinvar_vcf(clinvar));
    }
    fs::write(dir.join("genes.gff3"), GFF3).unwrap();
    fs::write(dir.join("genome.fa"), format!(">1\n{}\n", reference())).unwrap();
    fs::write(dir.join("trio.vcf"), trio).unwrap();
    tmp
}

/// The classifications of every variant of the trio through the CLI's loop, by position, with the
/// classifier's settings from `config` (`None` is the defaults).
fn through_the_cli(dir: &Path, config: Option<&Path>) -> Vec<(u64, Value)> {
    let out = dir.join("out.json");
    run_annotate(AnnotateConfig {
        input: dir.join("trio.vcf").to_string_lossy().into(),
        output: out.to_string_lossy().into(),
        gff3: vec![dir.join("genes.gff3").to_string_lossy().into()],
        fasta: Some(dir.join("genome.fa").to_string_lossy().into()),
        output_format: "json".into(),
        pick: PickFlags::default(),
        hgvs: true,
        distance: 5000,
        cache_dir: None,
        transcript_cache: None,
        sa_dir: Some(dir.join("sa").to_string_lossy().into()),
        sa_only: false,
        acmg: true,
        acmg_config: config.map(|p| p.to_string_lossy().into()),
        pick_order: None,
        functional_evidence: None,
        proband: Some("child".into()),
        mother: Some("mother".into()),
        father: Some("father".into()),
        gene_list: None,
        explicit_alleles: false,
        qc_rules: None,
        show_progress: false,
        compat: Default::default(),
        columns: Default::default(),
        exclude: Default::default(),
    })
    .expect("annotation should succeed");
    let variants: Vec<Value> = serde_json::from_str(&fs::read_to_string(&out).unwrap()).unwrap();
    classifications(&variants)
}

/// The same world through the library's loop, which the web server runs, with the same settings.
fn through_the_library(dir: &Path, config: Option<&Path>) -> Vec<(u64, Value)> {
    let ctx = fastvep_annotate::AnnotationContext::new(
        Some(dir.join("genes.gff3").to_str().unwrap()),
        Some(dir.join("genome.fa").to_str().unwrap()),
        Some(dir.join("sa").to_str().unwrap()),
        5000,
    )
    .expect("the world should load");
    let mut acmg = match config {
        Some(path) => {
            fastvep_classification::AcmgConfig::from_toml_file(path.to_str().unwrap()).unwrap()
        }
        None => Default::default(),
    };
    acmg.trio = Some(fastvep_classification::TrioConfig {
        proband: "child".into(),
        mother: Some("mother".into()),
        father: Some("father".into()),
        min_depth: 10,
        min_gq: 20,
    });
    let vcf = fs::read_to_string(dir.join("trio.vcf")).unwrap();
    let variants = ctx
        .annotate_vcf_text_with_acmg(&vcf, PickFlags::default().resolve(), Some(&acmg))
        .expect("annotation should succeed");
    classifications(&variants)
}

fn classifications(variants: &[Value]) -> Vec<(u64, Value)> {
    variants
        .iter()
        .map(|v| {
            let rows = v["transcript_consequences"].as_array().unwrap();
            assert_eq!(rows.len(), 1, "one transcript expected: {v}");
            (v["start"].as_u64().unwrap(), rows[0]["acmg"].clone())
        })
        .collect()
}

fn at(all: &[(u64, Value)], position: u64) -> &Value {
    &all.iter()
        .find(|(p, _)| *p == position)
        .unwrap_or_else(|| panic!("no variant at {position}"))
        .1
}

fn met_codes(result: &Value) -> Vec<String> {
    result["criteria"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|c| c["met"] == true)
        .map(|c| c["code"].as_str().unwrap().to_string())
        .collect()
}

fn pm3(result: &Value) -> &Value {
    result["criteria"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["code"].as_str().unwrap().starts_with("PM3"))
        .unwrap_or_else(|| panic!("no PM3 in {result}"))
}

/// Run `check` against each loop's output.
fn each_loop(dir: &Path, check: impl Fn(&str, &[(u64, Value)])) {
    check("the CLI's loop", &through_the_cli(dir, None));
    check("the library's loop", &through_the_library(dir, None));
}

/// The same, with the classifier's settings read from a TOML file by both loops.
fn each_loop_configured(dir: &Path, settings: &str, check: impl Fn(&str, &[(u64, Value)])) {
    let config = dir.join("acmg.toml");
    fs::write(&config, settings).unwrap();
    check("the CLI's loop", &through_the_cli(dir, Some(&config)));
    check(
        "the library's loop",
        &through_the_library(dir, Some(&config)),
    );
}

/// What PM3 scored the variant at `position` for, from the criterion's own record.
fn pm3_points(all: &[(u64, Value)], position: u64) -> f64 {
    pm3(at(all, position))["details"]["total_points"]
        .as_f64()
        .unwrap_or(0.0)
}

/// #195: the child is homozygous at a common allele (0.3) and at a rare one, both with
/// heterozygous parents. The common one is a benign standalone variant and has no PM3; the rare
/// one keeps the PM3_Supporting a homozygous proband earns.
#[test]
fn a_common_homozygous_allele_earns_no_pm3_and_a_rare_one_keeps_it() {
    let tmp = world(
        &[(165, RARE), (171, COMMON)],
        &[],
        &trio_vcf(&[(165, "1/1", "0/1", "0/1"), (171, "1/1", "0/1", "0/1")]),
    );
    each_loop(tmp.path(), |which, all| {
        let rare = at(all, 165);
        assert_eq!(
            met_codes(rare),
            ["PM2_Supporting", "PM3_Supporting"],
            "{which}: {rare}"
        );
        assert_eq!(pm3(rare)["details"]["pm2_rarity"]["met"], true, "{which}");

        let common = at(all, 171);
        assert_eq!(met_codes(common), ["BA1"], "{which}: {common}");
        let criterion = pm3(common);
        assert_eq!(criterion["met"], false, "{which}: {criterion}");
        assert_eq!(
            criterion["evaluated"], true,
            "{which}: the frequency was read, so this is a refusal and not a gap"
        );
        assert_eq!(
            criterion["details"]["pm2_rarity"]["met"], false,
            "{which}: {criterion}"
        );
        assert_eq!(common["classification"], "Benign", "{which}: {common}");
    });
}

/// The same genotype with no gnomAD record at all: the variant is absent, which PM2 reads as rare,
/// so PM3 keeps its points.
#[test]
fn a_homozygous_allele_absent_from_gnomad_keeps_pm3() {
    // gnomAD holds a different variant, so the database is open and has no record of 165.
    let tmp = world(
        &[(171, COMMON)],
        &[],
        &trio_vcf(&[(165, "1/1", "0/1", "0/1")]),
    );
    each_loop(tmp.path(), |which, all| {
        assert_eq!(
            met_codes(at(all, 165)),
            ["PM2_Supporting", "PM3_Supporting"],
            "{which}"
        );
    });
}

/// A variant in trans with a ClinVar Pathogenic one that is rare: PM3 at Moderate, as before.
/// The same partner at allele frequency 0.05 is too frequent for PM3 to count, however
/// pathogenic ClinVar calls it, and the assessed variant loses the PM3.
#[test]
fn a_companion_counts_for_pm3_only_if_it_is_rare() {
    let phased_in_trans = trio_vcf(&[(165, "0|1", "0/1", "0/0"), (168, "1|0", "0/0", "0/1")]);

    let rare = world(
        &[(165, RARE), (168, RARE)],
        &[(168, "Pathogenic")],
        &phased_in_trans,
    );
    each_loop(rare.path(), |which, all| {
        let assessed = at(all, 165);
        assert!(
            met_codes(assessed).contains(&"PM3".to_string()),
            "{which}: a rare pathogenic partner in trans is PM3 (Moderate): {assessed}"
        );
        assert_eq!(pm3(assessed)["details"]["total_points"], 1.0, "{which}");
    });

    let frequent = world(
        &[(165, RARE), (168, 0.05)],
        &[(168, "Pathogenic")],
        &phased_in_trans,
    );
    each_loop(frequent.path(), |which, all| {
        let assessed = at(all, 165);
        let criterion = pm3(assessed);
        assert_eq!(
            criterion["met"], false,
            "{which}: a partner at 0.05 is not rare: {criterion}"
        );
        let breakdown = criterion["details"]["breakdown"].to_string();
        assert!(
            breakdown.contains("too frequent"),
            "{which}: the skipped partner is named: {breakdown}"
        );
    });
}

/// Phase unknown (0.5 points) is the same: a frequent partner scores nothing.
#[test]
fn an_unphased_frequent_companion_scores_nothing_either() {
    let unphased = trio_vcf(&[(165, "0/1", "0/1", "0/0"), (168, "0/1", "0/0", "0/1")]);

    let rare = world(
        &[(165, RARE), (168, RARE)],
        &[(168, "Pathogenic")],
        &unphased,
    );
    each_loop(rare.path(), |which, all| {
        assert!(
            met_codes(at(all, 165)).contains(&"PM3_Supporting".to_string()),
            "{which}: {}",
            at(all, 165)
        );
    });

    let frequent = world(
        &[(165, RARE), (168, 0.05)],
        &[(168, "Pathogenic")],
        &unphased,
    );
    each_loop(frequent.path(), |which, all| {
        assert!(
            !met_codes(at(all, 165))
                .iter()
                .any(|code| code.starts_with("PM3")),
            "{which}: {}",
            at(all, 165)
        );
    });
}

/// A rare partner ClinVar calls Likely pathogenic, in an unphased pair: 0.25 points, below the 0.5
/// that PM3_Supporting needs. ClinVar's VCF writes `Likely_pathogenic` and the database keeps it, and
/// both loops once looked for `Likely pathogenic` with a space, so they scored it as Pathogenic
/// (0.5 points and a PM3_Supporting) and nothing failed.
#[test]
fn an_unphased_likely_pathogenic_partner_scores_a_quarter_point() {
    let unphased = trio_vcf(&[(165, "0/1", "0/1", "0/0"), (168, "0/1", "0/0", "0/1")]);
    let frequencies = [(165, RARE), (168, RARE)];

    let likely = world(&frequencies, &[(168, "Likely_pathogenic")], &unphased);
    each_loop(likely.path(), |which, all| {
        let criterion = pm3(at(all, 165));
        assert_eq!(pm3_points(all, 165), 0.25, "{which}: {criterion}");
        assert_eq!(
            criterion["met"], false,
            "{which}: a quarter point is not PM3: {criterion}"
        );
        assert!(
            criterion["details"]["breakdown"]
                .to_string()
                .contains("unphased+LP"),
            "{which}: {criterion}"
        );
    });

    // the same pair with a Pathogenic partner is the half point it always was
    let pathogenic = world(&frequencies, &[(168, "Pathogenic")], &unphased);
    each_loop(pathogenic.path(), |which, all| {
        assert_eq!(pm3_points(all, 165), 0.5, "{which}: {}", at(all, 165));
    });
}

/// The CLI's loop never read PP5, and the library's counted a met PP5 as Pathogenic, so a run with
/// `use_pp5_bp6` scored a Likely pathogenic partner as Pathogenic in the web server and as Likely
/// pathogenic in the CLI. PP5 is off by default, which is why the loops agreed until a user turned it
/// on.
#[test]
fn the_two_loops_score_a_partner_alike_when_pp5_is_on() {
    let unphased = trio_vcf(&[(165, "0/1", "0/1", "0/0"), (168, "0/1", "0/0", "0/1")]);
    let tmp = world(
        &[(165, RARE), (168, RARE)],
        &[(168, "Likely_pathogenic")],
        &unphased,
    );
    each_loop_configured(tmp.path(), "use_pp5_bp6 = true\n", |which, all| {
        let partner = met_codes(at(all, 168));
        assert!(
            partner.contains(&"PP5".to_string()),
            "{which}: PP5 is on and met: {partner:?}"
        );
        assert_eq!(pm3_points(all, 165), 0.25, "{which}: {}", at(all, 165));
    });
}

/// BP2 is not PM3: a Likely pathogenic partner in cis still counts against the variant, as it did
/// while it was misread as Pathogenic.
#[test]
fn a_likely_pathogenic_partner_in_cis_still_meets_bp2() {
    let in_cis = trio_vcf(&[(165, "0|1", "0/1", "0/0"), (168, "0|1", "0/1", "0/0")]);
    let tmp = world(
        &[(165, RARE), (168, RARE)],
        &[(168, "Likely_pathogenic")],
        &in_cis,
    );
    each_loop(tmp.path(), |which, all| {
        assert!(
            met_codes(at(all, 165)).contains(&"BP2".to_string()),
            "{which}: {}",
            at(all, 165)
        );
    });
}

/// SVI's Table 1 scores a Likely pathogenic partner confirmed in trans at 1.0, as it does a
/// Pathogenic one ("P/LP being weighted equally if confirmed in trans"). The code gave it 0.5, a
/// PM3_Supporting where the recommendation's own worked example reaches Moderate.
#[test]
fn a_likely_pathogenic_partner_confirmed_in_trans_scores_a_full_point() {
    let in_trans = trio_vcf(&[(165, "0|1", "0/1", "0/0"), (168, "1|0", "0/0", "0/1")]);
    let tmp = world(
        &[(165, RARE), (168, RARE)],
        &[(168, "Likely_pathogenic")],
        &in_trans,
    );
    each_loop(tmp.path(), |which, all| {
        let assessed = at(all, 165);
        assert_eq!(pm3_points(all, 165), 1.0, "{which}: {assessed}");
        assert!(
            met_codes(assessed).contains(&"PM3".to_string()),
            "{which}: PM3 at Moderate: {assessed}"
        );
        assert!(
            pm3(assessed)["details"]["breakdown"]
                .to_string()
                .contains("trans+LP"),
            "{which}: {assessed}"
        );
    });
}

/// A homozygote scores 0.5 unless the setting says the parents are not consanguineous, which a VCF
/// cannot say. The setting is read by both loops.
#[test]
fn a_homozygote_scores_a_point_only_where_the_parents_are_said_not_to_be_related() {
    let tmp = world(
        &[(165, RARE)],
        &[],
        &trio_vcf(&[(165, "1/1", "0/1", "0/1")]),
    );
    each_loop(tmp.path(), |which, all| {
        assert_eq!(pm3_points(all, 165), 0.5, "{which}: {}", at(all, 165));
        assert!(
            met_codes(at(all, 165)).contains(&"PM3_Supporting".to_string()),
            "{which}"
        );
    });
    each_loop_configured(
        tmp.path(),
        "pm3_non_consanguineous = true\n",
        |which, all| {
            assert_eq!(pm3_points(all, 165), 1.0, "{which}: {}", at(all, 165));
            assert!(
                met_codes(at(all, 165)).contains(&"PM3".to_string()),
                "{which}"
            );
        },
    );
}
