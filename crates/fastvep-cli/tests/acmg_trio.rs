//! The criteria that read the genotypes of a trio, end to end: PS2 and PM6 (de novo), PM3 and BP2
//! (another variant of the gene, in trans or in cis).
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
//! The class is read from the database's own spelling, `Likely_pathogenic`.
//!
//! These run the whole chain, from a gnomAD database and a ClinVar database built by
//! `run_sa_build` and a trio VCF, through the CLI and through the library, which the web server runs,
//! to the written classification. The gene has several transcripts and the records several
//! alternate alleles where that matters: with one of each, a variant that was its own partner once
//! per transcript, and an allele that was read as another's, looked right.

use fastvep_cli::pipeline::{run_annotate, run_sa_build, AnnotateConfig, PickFlags};
use serde_json::Value;
use std::fs;
use std::path::Path;

/// One forward-strand gene, `PM3TEST`, with `transcripts` transcripts of the same three exons.
/// Positions 165, 168 and 171 are the middle base of `GCC` codons, so `C` to `A` is Ala to Asp at each.
fn gff3(transcripts: usize) -> String {
    let mut gff = String::from(
        "##gff-version 3\n\
         1\ttest\tgene\t1\t380\t.\t+\t.\tID=gene:ENSG_PM3;Name=PM3TEST;gene_name=PM3TEST;biotype=protein_coding\n",
    );
    for t in 1..=transcripts {
        gff.push_str(&format!(
            "1\ttest\tmRNA\t1\t380\t.\t+\t.\tID=transcript:ENST_{t};Parent=gene:ENSG_PM3;biotype=protein_coding\n"
        ));
        for (n, (start, end)) in [(1, 60), (161, 220), (321, 380)].iter().enumerate() {
            let rank = n + 1;
            gff.push_str(&format!(
                "1\ttest\texon\t{start}\t{end}\t.\t+\t.\tID=exon:E{t}_{rank};Parent=transcript:ENST_{t};rank={rank}\n\
                 1\ttest\tCDS\t{start}\t{end}\t.\t+\t0\tID=CDS:ENSP_{t};Parent=transcript:ENST_{t}\n"
            ));
        }
    }
    gff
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

/// A trio VCF: each row is `(position, child, mother, father)`, for `C` to `A`.
fn trio_vcf(rows: &[(u64, &str, &str, &str)]) -> String {
    let rows: Vec<_> = rows
        .iter()
        .map(|&(pos, child, mother, father)| (pos, "A", child, mother, father))
        .collect();
    records(&rows)
}

/// A trio VCF: each row is `(position, alternate alleles, child, mother, father)`. A sample is
/// written as far as it goes of `GT:DP:GQ:PS`: `0/1`, `0/1:30:99`, `0|1:30:99:165`.
fn records(rows: &[(u64, &str, &str, &str, &str)]) -> String {
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
         ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tmother\tfather\n",
    );
    for (pos, alts, child, mother, father) in rows {
        vcf.push_str(&format!(
            "1\t{pos}\t.\tC\t{alts}\t.\tPASS\t.\tGT:DP:GQ:PS\t{child}\t{mother}\t{father}\n"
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

/// Everything a run reads, on disk, for a gene of one transcript.
fn world(gnomad: &[(u64, f64)], clinvar: &[(u64, &str)], trio: &str) -> tempfile::TempDir {
    world_of(&gff3(1), gnomad, clinvar, trio)
}

fn world_of(
    genes: &str,
    gnomad: &[(u64, f64)],
    clinvar: &[(u64, &str)],
    trio: &str,
) -> tempfile::TempDir {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::create_dir(dir.join("sa")).unwrap();
    build(dir, "omim", "the disease", GENEMAP);
    build(dir, "gnomad", "gnomAD", &gnomad_vcf(gnomad));
    if !clinvar.is_empty() {
        build(dir, "clinvar", "ClinVar", &clinvar_vcf(clinvar));
    }
    fs::write(dir.join("genes.gff3"), genes).unwrap();
    fs::write(dir.join("genome.fa"), format!(">1\n{}\n", reference())).unwrap();
    fs::write(dir.join("trio.vcf"), trio).unwrap();
    tmp
}

/// What a run is asked besides the files of the world.
#[derive(Clone, Copy)]
struct Asked<'a> {
    proband: &'a str,
    mother: Option<&'a str>,
    father: Option<&'a str>,
    /// The classifier's settings, as a TOML file has them.
    settings: &'a str,
    pick: bool,
    distance: u64,
}

/// The whole trio, with the default settings.
const TRIO: Asked<'_> = Asked {
    proband: "child",
    mother: Some("mother"),
    father: Some("father"),
    settings: "",
    pick: false,
    distance: 5000,
};

impl Asked<'_> {
    fn pick(&self) -> PickFlags {
        PickFlags {
            pick: self.pick,
            ..Default::default()
        }
    }
}

/// The classification of one allele on one transcript.
#[derive(Debug)]
struct Row {
    position: u64,
    allele: String,
    gene: String,
    acmg: Value,
}

/// The classified rows of a run of the CLI on the world in `dir`.
fn through_the_cli(dir: &Path, asked: &Asked<'_>) -> anyhow::Result<Vec<Row>> {
    let out = dir.join("out.json");
    let settings = dir.join("acmg.toml");
    fs::write(&settings, asked.settings).unwrap();
    run_annotate(AnnotateConfig {
        input: dir.join("trio.vcf").to_string_lossy().into(),
        output: out.to_string_lossy().into(),
        gff3: vec![dir.join("genes.gff3").to_string_lossy().into()],
        fasta: Some(dir.join("genome.fa").to_string_lossy().into()),
        output_format: "json".into(),
        pick: asked.pick(),
        hgvs: true,
        distance: asked.distance,
        cache_dir: None,
        transcript_cache: None,
        sa_dir: Some(dir.join("sa").to_string_lossy().into()),
        sa_only: false,
        acmg: true,
        acmg_config: Some(settings.to_string_lossy().into()),
        pick_order: None,
        functional_evidence: None,
        proband: Some(asked.proband.into()),
        mother: asked.mother.map(Into::into),
        father: asked.father.map(Into::into),
        gene_list: None,
        explicit_alleles: false,
        qc_rules: None,
        show_progress: false,
        compat: Default::default(),
        columns: Default::default(),
        exclude: Default::default(),
    })?;
    let variants: Vec<Value> = serde_json::from_str(&fs::read_to_string(&out).unwrap()).unwrap();
    Ok(rows(&variants))
}

/// The same world through the library, which the web server runs, with the same settings.
fn through_the_library(dir: &Path, asked: &Asked<'_>) -> anyhow::Result<Vec<Row>> {
    let ctx = fastvep_annotate::AnnotationContext::new(
        Some(dir.join("genes.gff3").to_str().unwrap()),
        Some(dir.join("genome.fa").to_str().unwrap()),
        Some(dir.join("sa").to_str().unwrap()),
        asked.distance,
    )
    .expect("the world should load");
    let settings = dir.join("acmg.toml");
    fs::write(&settings, asked.settings).unwrap();
    let mut acmg =
        fastvep_classification::AcmgConfig::from_toml_file(settings.to_str().unwrap()).unwrap();
    acmg.name_trio(
        asked.proband.into(),
        asked.mother.map(Into::into),
        asked.father.map(Into::into),
    );
    let vcf = fs::read_to_string(dir.join("trio.vcf")).unwrap();
    let variants = ctx.annotate_vcf_text_with_acmg(&vcf, asked.pick().resolve(), Some(&acmg))?;
    Ok(rows(&variants))
}

fn rows(variants: &[Value]) -> Vec<Row> {
    let text = |value: &Value| value.as_str().unwrap_or("").to_string();
    variants
        .iter()
        .flat_map(|v| {
            let position = v["start"].as_u64().unwrap();
            v["transcript_consequences"]
                .as_array()
                .unwrap()
                .iter()
                .map(move |row| Row {
                    position,
                    allele: text(&row["variant_allele"]),
                    gene: text(&row["gene_symbol"]),
                    acmg: row["acmg"].clone(),
                })
        })
        .collect()
}

/// The call of the `C` to `A` change at `position` in `PM3TEST`.
fn at(all: &[Row], position: u64) -> &Value {
    in_gene(all, position, "A", "PM3TEST")
}

/// The call of one allele in one gene, which is the same on each of its transcripts: the criteria
/// of a trio are about the gene.
fn in_gene<'r>(all: &'r [Row], position: u64, allele: &str, gene: &str) -> &'r Value {
    let says = |call: &Value| {
        let points = pm3(call)["details"]["total_points"].clone();
        (met_codes(call), call["classification"].clone(), points)
    };
    let mut calls = all
        .iter()
        .filter(|r| r.position == position && r.allele == allele && r.gene == gene)
        .map(|r| &r.acmg);
    let first = calls
        .next()
        .unwrap_or_else(|| panic!("no row of {allele} at {position} in {gene}: {all:?}"));
    for other in calls {
        assert_eq!(says(other), says(first), "one gene, two answers");
    }
    first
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

/// Whether the criterion is met, at any strength.
fn met(result: &Value, code: &str) -> bool {
    criterion(result, code)["met"] == true
}

/// A criterion by its code, at any strength.
fn criterion<'r>(result: &'r Value, code: &str) -> &'r Value {
    result["criteria"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["code"].as_str().unwrap().starts_with(code))
        .unwrap_or_else(|| panic!("no {code} in {result}"))
}

fn pm3(result: &Value) -> &Value {
    criterion(result, "PM3")
}

/// Run `check` against what the CLI and the library each say.
fn each_way(dir: &Path, check: impl Fn(&str, &[Row])) {
    each_way_asked(dir, &TRIO, check);
}

/// The same, with the classifier's settings as a TOML file has them.
fn each_way_configured(dir: &Path, settings: &str, check: impl Fn(&str, &[Row])) {
    each_way_asked(dir, &Asked { settings, ..TRIO }, check);
}

fn each_way_asked(dir: &Path, asked: &Asked<'_>, check: impl Fn(&str, &[Row])) {
    check("the CLI", &through_the_cli(dir, asked).unwrap());
    check("the library", &through_the_library(dir, asked).unwrap());
}

/// What PM3 scored the variant at `position` for, from the criterion's own record.
fn pm3_points(all: &[Row], position: u64) -> f64 {
    points(at(all, position))
}

fn points(result: &Value) -> f64 {
    pm3(result)["details"]["total_points"]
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
    each_way(tmp.path(), |which, all| {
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
    each_way(tmp.path(), |which, all| {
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
    each_way(rare.path(), |which, all| {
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
    each_way(frequent.path(), |which, all| {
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
    each_way(rare.path(), |which, all| {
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
    each_way(frequent.path(), |which, all| {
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
/// that PM3_Supporting needs. ClinVar's VCF writes `Likely_pathogenic` and the database keeps it. It
/// was once looked for as `Likely pathogenic`, with a space, which scored it as Pathogenic (0.5
/// points and a PM3_Supporting), and nothing failed.
#[test]
fn an_unphased_likely_pathogenic_partner_scores_a_quarter_point() {
    let unphased = trio_vcf(&[(165, "0/1", "0/1", "0/0"), (168, "0/1", "0/0", "0/1")]);
    let frequencies = [(165, RARE), (168, RARE)];

    let likely = world(&frequencies, &[(168, "Likely_pathogenic")], &unphased);
    each_way(likely.path(), |which, all| {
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
    each_way(pathogenic.path(), |which, all| {
        assert_eq!(pm3_points(all, 165), 0.5, "{which}: {}", at(all, 165));
    });
}

/// A partner's class is not read from a met PP5, which does not say Pathogenic from Likely pathogenic.
/// It once was in the library and not in the CLI, so a run with `use_pp5_bp6` scored a Likely
/// pathogenic partner as Pathogenic in the web server and as Likely pathogenic on the command line.
#[test]
fn a_partner_is_scored_alike_when_pp5_is_on() {
    let unphased = trio_vcf(&[(165, "0/1", "0/1", "0/0"), (168, "0/1", "0/0", "0/1")]);
    let tmp = world(
        &[(165, RARE), (168, RARE)],
        &[(168, "Likely_pathogenic")],
        &unphased,
    );
    each_way_configured(tmp.path(), "use_pp5_bp6 = true\n", |which, all| {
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
    each_way(tmp.path(), |which, all| {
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
    each_way(tmp.path(), |which, all| {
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
/// cannot say.
#[test]
fn a_homozygote_scores_a_point_only_where_the_parents_are_said_not_to_be_related() {
    let tmp = world(
        &[(165, RARE)],
        &[],
        &trio_vcf(&[(165, "1/1", "0/1", "0/1")]),
    );
    each_way(tmp.path(), |which, all| {
        assert_eq!(pm3_points(all, 165), 0.5, "{which}: {}", at(all, 165));
        assert!(
            met_codes(at(all, 165)).contains(&"PM3_Supporting".to_string()),
            "{which}"
        );
    });
    each_way_configured(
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

// ── What a genotype says of one allele ─────────────────────────────────────────────────────────

/// A record of a cohort has the alternate alleles of everybody in it. The child has `A` and nobody
/// in the trio has `G`, which was called de novo with it, on a genotype that does not have it.
#[test]
fn an_allele_that_nobody_in_the_trio_has_is_not_de_novo() {
    let tmp = world(
        &[(171, COMMON)],
        &[],
        &records(&[(165, "A,G", "0/1:30:99", "0/0:30:99", "0/0:30:99")]),
    );
    each_way(tmp.path(), |which, all| {
        let carried = in_gene(all, 165, "A", "PM3TEST");
        assert!(met(carried, "PS2"), "{which}: {carried}");
        let not_carried = in_gene(all, 165, "G", "PM3TEST");
        assert!(!met(not_carried, "PS2"), "{which}: {not_carried}");
        assert!(!met(not_carried, "PM6"), "{which}: {not_carried}");
    });
}

/// The mother has the other alternate allele. She is not homozygous for the reference, and she
/// does not have the allele that the child has: it is de novo in the child.
#[test]
fn a_parent_with_another_alternate_allele_does_not_have_this_one() {
    let tmp = world(
        &[(171, COMMON)],
        &[],
        &records(&[(165, "A,G", "0/1:30:99", "0/2:30:99", "0/0:30:99")]),
    );
    each_way(tmp.path(), |which, all| {
        let carried = in_gene(all, 165, "A", "PM3TEST");
        assert!(met(carried, "PS2"), "{which}: {carried}");
    });
}

/// One copy and nothing else on record is not two: a male's one X, or a call with half of it missing.
#[test]
fn one_copy_of_an_allele_is_not_a_homozygote() {
    for child in ["1", "./1", "1/."] {
        let tmp = world(
            &[(165, RARE)],
            &[],
            &trio_vcf(&[(165, child, "0/1", "0/1")]),
        );
        each_way(tmp.path(), |which, all| {
            let assessed = at(all, 165);
            assert_eq!(
                met_codes(assessed),
                ["PM2_Supporting"],
                "{which}, {child}: {assessed}"
            );
        });
    }
}

// ── De novo ────────────────────────────────────────────────────────────────────────────────────

/// A child and one parent. The father was not tested, so what the mother lacks can have come from
/// him: SVI awards no points "if the parents have not been tested for parentage or for the variant",
/// and PM6 at Moderate was given to everything that the child had from him.
#[test]
fn a_variant_is_not_de_novo_because_one_parent_lacks_it() {
    let tmp = world(
        &[(171, COMMON)],
        &[],
        &trio_vcf(&[(165, "0/1:30:99", "0/0:30:99", "0/1:30:99")]),
    );
    let mother_only = Asked {
        father: None,
        ..TRIO
    };
    each_way_asked(tmp.path(), &mother_only, |which, all| {
        let assessed = at(all, 165);
        for code in ["PS2", "PM6"] {
            assert!(!met(assessed, code), "{which}: {assessed}");
        }
        assert_eq!(
            criterion(assessed, "PS2")["evaluated"],
            false,
            "{which}: the question is open: {assessed}"
        );
    });
}

/// The father has the variant, by a genotype of depth 9. It was passed over for its depth, and
/// what was left was a mother who lacks it: PM6, "assumed de novo".
#[test]
fn a_poor_genotype_of_a_parent_is_not_passed_over() {
    for father in ["0/1:9:99", "0/1:30:19", "0/0:9:99", "./.", "0/1"] {
        let tmp = world(
            &[(171, COMMON)],
            &[],
            &trio_vcf(&[(165, "0/1:30:99", "0/0:30:99", father)]),
        );
        each_way(tmp.path(), |which, all| {
            let assessed = at(all, 165);
            assert_eq!(
                met_codes(assessed),
                ["PM2_Supporting"],
                "{which}, {father}: {assessed}"
            );
            assert_eq!(
                criterion(assessed, "PS2")["evaluated"],
                false,
                "{which}, {father}: {assessed}"
            );
        });
    }
}

/// PS2 is for parents who are confirmed to be the parents and PM6 for parents who are assumed to
/// be. The file of settings says which, and the samples are still the ones the run was asked for.
#[test]
fn a_de_novo_variant_is_pm6_where_the_parentage_is_assumed() {
    let tmp = world(
        &[(171, COMMON)],
        &[],
        &trio_vcf(&[(165, "0/1:30:99", "0/0:30:99", "0/0:30:99")]),
    );
    each_way(tmp.path(), |which, all| {
        let assessed = at(all, 165);
        assert_eq!(
            met_codes(assessed),
            ["PS2", "PM2_Supporting"],
            "{which}: {assessed}"
        );
    });
    each_way_configured(
        tmp.path(),
        "[trio]\nproband = \"another\"\nparentage_confirmed = false\n",
        |which, all| {
            let assessed = at(all, 165);
            assert_eq!(
                met_codes(assessed),
                ["PM2_Supporting", "PM6"],
                "{which}: {assessed}"
            );
        },
    );
}

/// A misspelt sample was a genotype "not available" at every variant, and the run a success with
/// nothing de novo in it.
#[test]
fn a_sample_that_the_vcf_does_not_have_is_an_error() {
    let tmp = world(
        &[(165, RARE)],
        &[],
        &trio_vcf(&[(165, "0/1", "0/0", "0/0")]),
    );
    for asked in [
        Asked {
            proband: "Child",
            ..TRIO
        },
        Asked {
            mother: Some("mum"),
            ..TRIO
        },
        Asked {
            father: Some("mother"),
            ..TRIO
        },
    ] {
        for error in [
            through_the_cli(tmp.path(), &asked).unwrap_err(),
            through_the_library(tmp.path(), &asked).unwrap_err(),
        ] {
            let error = format!("{error:#}");
            assert!(
                error.contains("child, mother, father") || error.contains("given twice"),
                "{error}"
            );
        }
    }
}
