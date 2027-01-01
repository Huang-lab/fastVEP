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

use fastvep_cli::pipeline::{
    run_annotate, run_sa_build, run_sa_build_v2, AnnotateConfig, PickFlags,
};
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

/// Another annotation of the gene, by its diseases as ClinGen has curated each: `Definitive/AD`.
fn with_diseases(dir: &Path, curations: &[&str]) {
    let diseases: Vec<_> = curations
        .iter()
        .enumerate()
        .map(|(i, curation)| format!("disease {i} (ClinGen {curation}, MONDO:000000{i})"))
        .collect();
    let gene = format!("\t\t\t\t\t0\t\t\tPM3TEST\t\t\t\t{}\n", diseases.join("; "));
    build(dir, "omim", "the diseases", &gene);
}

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

/// Damage a database where its records are, as a bad disk or a bad copy does: it still opens, and every
/// lookup in it fails.
fn damage(database: &Path) {
    let mut bytes = fs::read(database).unwrap();
    let middle = bytes.len() / 2;
    bytes[middle] ^= 0xff;
    fs::write(database, bytes).unwrap();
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

/// What a run of the `fastvep` binary did.
struct Ran {
    ran: bool,
    stdout: String,
    stderr: String,
}

impl Ran {
    fn variants(&self) -> Vec<Value> {
        serde_json::from_str(&self.stdout).unwrap_or_else(|e| panic!("{e}: {}", self.stderr))
    }
}

/// Run the binary on `input` in the world in `dir`, with its VCF on the standard input as well.
fn binary(dir: &Path, input: &str, options: &[&str]) -> Ran {
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_fastvep"))
        .current_dir(dir)
        .args(["annotate", "-i", input, "-o", "-", "--gff3", "genes.gff3"])
        .args(["--fasta", "genome.fa", "--sa-dir", "sa"])
        .args(["--output-format", "json", "--no-progress"])
        .args(options)
        .stdin(fs::File::open(dir.join("trio.vcf")).unwrap())
        .output()
        .unwrap();
    Ran {
        ran: run.status.success(),
        stdout: String::from_utf8(run.stdout).unwrap(),
        stderr: String::from_utf8(run.stderr).unwrap(),
    }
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

// ── Which variants are partners ────────────────────────────────────────────────────────────────

/// A child with one heterozygous pathogenic variant has no compound heterozygote, however many
/// transcripts the gene has and however often the VCF has the variant. The rows of the variant on
/// the other transcripts were taken for other variants of the gene: with three transcripts it was
/// PM3 at Moderate, with nine at Very Strong and Likely pathogenic, and phased it was BP2, in cis
/// with itself.
#[test]
fn a_variant_is_not_its_own_partner() {
    for child in ["0/1", "0|1"] {
        for transcripts in [1, 3, 9] {
            let once = trio_vcf(&[(165, child, "0/1", "0/0")]);
            let twice = records(&[
                (165, "A", child, "0/1", "0/0"),
                (165, "A,G", child, "0/1", "0/0"),
            ]);
            for vcf in [once, twice] {
                let tmp = world_of(
                    &gff3(transcripts),
                    &[(165, RARE)],
                    &[(165, "Pathogenic")],
                    &vcf,
                );
                each_way(tmp.path(), |which, all| {
                    let alone = at(all, 165);
                    assert_eq!(
                        met_codes(alone),
                        ["PM2_Supporting"],
                        "{which}, {child}, {transcripts} transcripts: {alone}"
                    );
                });
            }
        }
    }
}

/// The partner is one variant on each of the gene's transcripts, and scores once.
#[test]
fn a_partner_counts_once_however_many_transcripts_the_gene_has() {
    for transcripts in [1, 3, 9] {
        let tmp = world_of(
            &gff3(transcripts),
            &[(165, RARE), (168, RARE)],
            &[(168, "Pathogenic")],
            &trio_vcf(&[(165, "0|1", "0/1", "0/0"), (168, "1|0", "0/0", "0/1")]),
        );
        each_way(tmp.path(), |which, all| {
            let assessed = at(all, 165);
            assert_eq!(
                (met_codes(assessed), pm3_points(all, 165)),
                (vec!["PM2_Supporting".into(), "PM3".into()], 1.0),
                "{which}, {transcripts} transcripts: {assessed}"
            );
            let partner = at(all, 168);
            assert_eq!(
                met_codes(partner),
                ["PM2_Supporting"],
                "{which}, {transcripts} transcripts: ClinVar has nothing on the other: {partner}"
            );
        });
    }
}

/// SVI awards points to a proband and adds them up over probands ("each proband is awarded a point
/// value", "the combined point value of all proband occurrences is then summed"). A child in whom
/// the variant is in trans with two pathogenic ones is one proband, and one point.
#[test]
fn one_proband_is_one_observation_however_many_partners_it_has() {
    let tmp = world(
        &[(165, RARE), (168, RARE), (171, RARE)],
        &[(168, "Pathogenic"), (171, "Pathogenic")],
        &trio_vcf(&[
            (165, "0|1", "0/1", "0/0"),
            (168, "1|0", "0/0", "0/1"),
            (171, "1|0", "0/0", "0/1"),
        ]),
    );
    each_way(tmp.path(), |which, all| {
        let assessed = at(all, 165);
        assert_eq!(pm3_points(all, 165), 1.0, "{which}: {assessed}");
        assert_eq!(
            met_codes(assessed),
            ["PM2_Supporting", "PM3"],
            "{which}: {assessed}"
        );
    });
}

/// A gene can be hundreds of thousands of bases long, and what lies between two of its variants in
/// the VCF of a genome is more than a batch of the CLI, which looked for partners in one batch: with
/// 1,022 records between them the pair was found and with 1,023 it was not.
#[test]
fn a_pair_is_found_however_many_records_lie_between() {
    for between in [0, 1_022, 1_023, 3_000] {
        let mut vcf = trio_vcf(&[(165, "0|1", "0/1", "0/0")]);
        for _ in 0..between {
            vcf.push_str("1\t166\t.\tC\tG\t.\tPASS\t.\tGT\t0/0\t0/0\t0/0\n");
        }
        vcf.push_str("1\t168\t.\tC\tA\t.\tPASS\t.\tGT\t1|0\t0/0\t0/1\n");
        let tmp = world(&[(165, RARE), (168, RARE)], &[(168, "Pathogenic")], &vcf);
        each_way(tmp.path(), |which, all| {
            assert_eq!(
                pm3_points(all, 165),
                1.0,
                "{which}, {between} records between: {}",
                at(all, 165)
            );
        });
    }
}

/// A gene of another name inside an intron of `PM3TEST`, and one that begins within its second exon.
fn with_neighbours() -> String {
    let mut gff = gff3(1);
    for (name, start, end) in [("NESTED", 240, 299), ("TWIN", 167, 220)] {
        gff.push_str(&format!(
            "1\ttest\tgene\t{start}\t{end}\t.\t+\t.\tID=gene:ENSG_{name};Name={name};gene_name={name};biotype=protein_coding\n\
             1\ttest\tmRNA\t{start}\t{end}\t.\t+\t.\tID=transcript:ENST_{name};Parent=gene:ENSG_{name};biotype=protein_coding;tag=Ensembl_canonical\n\
             1\ttest\texon\t{start}\t{end}\t.\t+\t.\tID=exon:E_{name};Parent=transcript:ENST_{name};rank=1\n\
             1\ttest\tCDS\t{start}\t{end}\t.\t+\t0\tID=CDS:ENSP_{name};Parent=transcript:ENST_{name}\n"
        ));
    }
    gff
}

/// A variant is pathogenic for the gene it does something to. One that is missense in a gene inside
/// an intron of another is an `intron_variant` of the other, and no partner of the other's variants.
#[test]
fn a_partner_is_a_partner_in_the_gene_that_it_does_something_to() {
    let tmp = world_of(
        &with_neighbours(),
        &[(165, RARE), (250, RARE)],
        &[(250, "Pathogenic")],
        &trio_vcf(&[(165, "0|1", "0/1", "0/0"), (250, "1|0", "0/0", "0/1")]),
    );
    each_way(tmp.path(), |which, all| {
        let assessed = at(all, 165);
        assert_eq!(
            met_codes(assessed),
            ["PM2_Supporting"],
            "{which}: {assessed}"
        );
    });
}

/// A pick leaves a variant one row, and the partner's can be the row of another gene: `TWIN`, which
/// has the canonical transcript, for a variant that is missense in both.
#[test]
fn a_partner_is_found_whichever_gene_the_pick_gives_it() {
    let tmp = world_of(
        &with_neighbours(),
        &[(165, RARE), (168, RARE)],
        &[(168, "Pathogenic")],
        &trio_vcf(&[(165, "0|1", "0/1", "0/0"), (168, "1|0", "0/0", "0/1")]),
    );
    let asked = Asked {
        pick: true,
        distance: 0,
        ..TRIO
    };
    each_way_asked(tmp.path(), &asked, |which, all| {
        assert!(
            all.iter().any(|r| r.position == 168 && r.gene == "TWIN"),
            "{which}: the pick keeps the row of the other gene: {all:?}"
        );
        assert_eq!(pm3_points(all, 165), 1.0, "{which}: {}", at(all, 165));
    });
}

/// That nothing was found is an answer only where ClinVar was asked. Without a ClinVar, and for a gene
/// with a variant that it could not be read for, PM3 and BP2 are not evaluated.
#[test]
fn a_partner_that_could_not_be_looked_up_is_not_one_that_is_not_there() {
    let trio = trio_vcf(&[(165, "0|1", "0/1", "0/0"), (168, "1|0", "0/0", "0/1")]);
    let rare = [(165, RARE), (168, RARE)];
    let evaluated =
        |all: &[Row]| ["PM3", "BP2"].map(|code| criterion(at(all, 165), code)["evaluated"] == true);

    // a ClinVar that has nothing of the pair, and the same run without one
    let nothing_there = world(&rare, &[(171, "Pathogenic")], &trio);
    each_way(nothing_there.path(), |which, all| {
        assert_eq!(evaluated(all), [true, true], "{which}: {}", at(all, 165));
    });
    let no_clinvar = world(&rare, &[], &trio);
    each_way(no_clinvar.path(), |which, all| {
        assert_eq!(evaluated(all), [false, false], "{which}: {}", at(all, 165));
    });

    // one that opens, and fails at every lookup
    let damaged = world(&rare, &[(168, "Pathogenic")], &trio);
    each_way(damaged.path(), |which, all| {
        assert_eq!(pm3_points(all, 165), 1.0, "{which}: {}", at(all, 165));
    });
    damage(&damaged.path().join("sa/clinvar.osa"));
    each_way(damaged.path(), |which, all| {
        assert_eq!(evaluated(all), [false, false], "{which}: {}", at(all, 165));
    });
}

/// Put a gnomAD as `sa-build` writes it by default in the place of the world's: a record of `C>T` at
/// each base of the second exon and on to `end`, and as many elsewhere as show where gnomAD looked.
fn with_gnomad_as_far_as(dir: &Path, end: u64) {
    let sa = dir.join("sa");
    for file in ["gnomad.osa", "gnomad.osa.idx"] {
        fs::remove_file(sa.join(file)).unwrap();
    }
    let elsewhere = (0..20).flat_map(|n| 10_000 + n * 1_000..10_100 + n * 1_000);
    let mut vcf =
        String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    for place in (161..=end).chain(elsewhere) {
        vcf.push_str(&format!(
            "1\t{place}\t.\tC\tT\t.\tPASS\tAF=1e-6;AC=1;AN=1400000;nhomalt=0\n"
        ));
    }
    let input = dir.join("gnomad.vcf");
    fs::write(&input, vcf).unwrap();
    run_sa_build_v2(
        "gnomad",
        input.to_str().unwrap(),
        sa.join("gnomad").to_str().unwrap(),
        "GRCh38",
        None,
        &[],
        false,
    )
    .unwrap();
}

/// The frequency of a partner is not known where gnomAD could not be read for it or did not look at its
/// place, and a partner that may be frequent earns nothing. The one at 331 is in the third exon.
#[test]
fn a_partner_of_unknown_frequency_does_not_count() {
    let trio = trio_vcf(&[(165, "0|1", "0/1", "0/0"), (331, "1|0", "0/0", "0/1")]);
    let of_gnomad = |gnomad| world(&[(331, gnomad)], &[(331, "Pathogenic")], &trio);
    let is_unknown = |which: &str, all: &[Row]| {
        let pm3 = criterion(at(all, 165), "PM3");
        assert_eq!(pm3["met"], false, "{which}: {pm3}");
        assert_eq!(pm3["evaluated"], false, "{which}: {pm3}");
    };

    // gnomAD has the partner in 30% of its chromosomes, and cannot be read there
    let damaged = of_gnomad(COMMON);
    each_way(damaged.path(), |which, all| {
        assert_eq!(pm3_points(all, 165), 0.0, "{which}: {}", at(all, 165));
    });
    damage(&damaged.path().join("sa/gnomad.osa"));
    each_way(damaged.path(), is_unknown);

    // It has nothing of the partner, and looked at the second exon only, or at the third too. The
    // partner is written alone, and as the second allele of a record whose first is a deletion that
    // reaches from the one exon into the other.
    let (from, to) = (215, 335);
    let bases = &reference()[from - 1..to];
    let (before, after) = (&bases[..331 - from], &bases[331 - from + 1..]);
    let beside_a_deletion = format!(
        "{}1\t{from}\t.\t{bases}\t{},{before}A{after}\t.\tPASS\t.\tGT:DP:GQ:PS\t2|0\t0/0\t0/2\n",
        trio_vcf(&[(165, "0|1", "0/1", "0/0")]),
        &bases[..1],
    );
    for vcf in [&trio, &beside_a_deletion] {
        let of_gnomad_as_far_as = |end| {
            let tmp = of_gnomad(RARE);
            with_gnomad_as_far_as(tmp.path(), end);
            fs::write(tmp.path().join("trio.vcf"), vcf).unwrap();
            tmp
        };
        each_way(of_gnomad_as_far_as(220).path(), is_unknown);
        each_way(of_gnomad_as_far_as(380).path(), |which, all| {
            assert_eq!(pm3_points(all, 165), 1.0, "{which}: {}", at(all, 165));
        });
    }
}

/// The VCF is read once for the partners and once for the variants, and one that comes through a pipe
/// can be read once. The two runs write the same, and only the piped one says that it keeps a copy.
#[test]
fn a_trio_through_a_pipe_is_annotated_as_from_its_file() {
    let vcf = trio_vcf(&[(165, "0|1", "0/1", "0/0"), (168, "1|0", "0/0", "0/1")]);
    let tmp = world(&[(165, RARE), (168, RARE)], &[(168, "Pathogenic")], &vcf);
    let run = |input: &str| {
        let run = binary(tmp.path(), input, &["--acmg", "--proband", "child"]);
        assert!(run.ran, "{input}: {}", run.stderr);
        assert!(run.stderr.contains("The proband has 1 variant(s)"));
        run
    };
    let from_the_file = run("trio.vcf");
    assert!(!from_the_file.stderr.contains("Keeping a copy"));
    let all = rows(&from_the_file.variants());
    assert_eq!(pm3_points(&all, 165), 1.0, "{}", at(&all, 165));
    // `/dev/stdin` is the same stream by a name that looks like a file's
    for input in ["-", "/dev/stdin"] {
        let piped = run(input);
        assert!(piped.stderr.contains("Keeping a copy"), "{}", piped.stderr);
        assert_eq!(piped.stdout, from_the_file.stdout, "{input}");
    }
}

/// A partner that the VCF has in two records is one partner, and a record that cannot be read is told of
/// once, though the VCF is read twice.
#[test]
fn what_the_vcf_has_twice_is_counted_once_and_what_is_read_twice_is_told_once() {
    let mut vcf = trio_vcf(&[(165, "0|1", "0/0", "0/0"), (168, "0|1", "0/0", "0/0")]);
    vcf.push_str("1\t168\t.\tC\tA,G\t.\tPASS\t.\tGT\t0|1\t0/0\t0/0\n");
    vcf.push_str("1\tnowhere\t.\tC\tA\t.\tPASS\t.\tGT\t0|1\t0/0\t0/0\n");
    let tmp = world(&[(165, RARE)], &[(168, "Pathogenic")], &vcf);
    let run = binary(tmp.path(), "trio.vcf", &["--acmg", "--proband", "child"]);
    assert!(run.ran, "{}", run.stderr);
    assert_eq!(
        run.stderr.matches("skipped line").count(),
        1,
        "{}",
        run.stderr
    );
    let all = rows(&run.variants());
    let bp2 = criterion(at(&all, 165), "BP2");
    assert_eq!(bp2["details"]["in_cis_pathogenic_count"], 1, "{bp2}");
}

/// The variants that a run with a proband writes are those of a run without one, each once and in the
/// order of the VCF, with the same rows apart from the classification. 2,100 records are two batches
/// and a part of one, and one in fifty is a partner of the others.
#[test]
fn a_run_with_a_proband_writes_every_variant_once() {
    let genome = reference();
    let mut vcf = trio_vcf(&[]);
    let mut pathogenic = Vec::new();
    for i in 0..2_100_u64 {
        let position = 161 + i / 35;
        let carried = i % 50 == 0 && genome[position as usize - 1..].starts_with('C');
        if carried {
            pathogenic.push((position, "Pathogenic"));
        }
        vcf.push_str(&format!(
            "1\t{position}\tv{i}\t{}\t{}\t.\tPASS\t.\tGT\t{}\t0/0\t0/0\n",
            &genome[position as usize - 1..position as usize],
            if genome[position as usize - 1..].starts_with('A') {
                "G"
            } else {
                "A"
            },
            if carried { "0/1" } else { "0/0" },
        ));
    }
    assert!(pathogenic.len() > 5, "{pathogenic:?}");
    let tmp = world(&[(165, RARE)], &pathogenic, &vcf);
    let variants = |options: &[&str]| {
        let run = binary(tmp.path(), "trio.vcf", options);
        assert!(run.ran, "{}", run.stderr);
        let mut variants = run.variants();
        let rows = variants
            .iter_mut()
            .flat_map(|v| v["transcript_consequences"].as_array_mut().unwrap());
        rows.for_each(|row| drop(row.as_object_mut().unwrap().remove("acmg")));
        variants
    };
    let without = variants(&["--acmg"]);
    assert_eq!(without.len(), 2_100);
    assert_eq!(variants(&["--acmg", "--proband", "child"]), without);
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

/// A child who is homozygous for what neither parent has is a wrong genotype. It was de novo, and in
/// trans with itself: with the rarity that was Likely pathogenic, three times over in the trio of
/// GIAB. One copy beside the reference is de novo, and nothing in trans.
#[test]
fn a_child_homozygous_for_what_neither_parent_has_has_neither_ps2_nor_pm3() {
    for (child, ps2, pm3_is) in [
        ("1/1:30:99", None, None),
        ("0/1:30:99", Some(true), Some(false)),
    ] {
        let tmp = world(
            &[(165, RARE)],
            &[(171, "Benign")],
            &trio_vcf(&[(165, child, "0/0:30:99", "0/0:30:99")]),
        );
        each_way(tmp.path(), |which, all| {
            let result = at(all, 165);
            let verdict = |it: &Value| {
                let evaluated = it["evaluated"].as_bool().unwrap();
                evaluated.then(|| it["met"].as_bool().unwrap())
            };
            assert_eq!(
                (verdict(criterion(result, "PS2")), verdict(pm3(result))),
                (ps2, pm3_is),
                "{which} {child}: {result}"
            );
            assert_eq!(
                result["classification"], "UncertainSignificance",
                "{which} {child}: {result}"
            );
        });
    }
}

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

/// What the trio's criterion and PM2 are for a de novo variant at 165, by the settings and the diseases
/// of the gene, when the child has nothing else.
fn de_novo_at_165(curations: &[&str], settings: &str, expected: &[&str]) {
    let tmp = world(
        &[(171, COMMON)],
        &[],
        &trio_vcf(&[(165, "0/1:30:99", "0/0:30:99", "0/0:30:99")]),
    );
    with_diseases(tmp.path(), curations);
    each_way_configured(tmp.path(), settings, |which, all| {
        let assessed = at(all, 165);
        assert_eq!(
            met_codes(assessed),
            expected,
            "{which}, {curations:?}, {settings}: {assessed}"
        );
    });
}

/// PS2 is for parents who are confirmed to be the parents and PM6 for parents who are assumed to
/// be. The file of settings says which, and the samples are still the ones the run was asked for.
#[test]
fn a_de_novo_variant_is_pm6_where_the_parentage_is_assumed() {
    let dominant = &["Definitive/AD"];
    de_novo_at_165(dominant, "", &["PS2_Moderate", "PM2_Supporting"]);
    for settings in [
        "[trio]\nproband = \"another\"\nparentage_confirmed = false\n",
        // and the file need not name a sample to say it
        "[trio]\nparentage_confirmed = false\n",
    ] {
        de_novo_at_165(dominant, settings, &["PM2_Supporting", "PM6_Supporting"]);
    }
}

/// ClinGen's points for a de novo variant are for how well the phenotype fits the gene. A VCF has none,
/// so the settings say it, for every gene or for one, and the variant was Strong whatever they said.
#[test]
fn what_a_de_novo_variant_is_worth_follows_the_phenotype() {
    let dominant = &["Definitive/AD"];
    for (phenotype, confirmed, assumed) in [
        ("highly_specific", Some("PS2"), Some("PM6")),
        ("consistent", Some("PS2_Moderate"), Some("PM6_Supporting")),
        ("high_heterogeneity", Some("PS2_Supporting"), None),
        ("not_consistent", None, None),
    ] {
        let of_every_gene = format!("[trio]\nphenotype = \"{phenotype}\"\n");
        let of_the_gene = format!(
            "[trio]\nphenotype = \"not_consistent\"\n\
             [gene_overrides.PM3TEST]\nphenotype = \"{phenotype}\"\n"
        );
        for settings in [&of_every_gene, &of_the_gene] {
            let mut codes: Vec<_> = confirmed.into_iter().collect();
            codes.push("PM2_Supporting");
            de_novo_at_165(dominant, settings, &codes);

            let of_assumed_parents =
                settings.replacen("[trio]\n", "[trio]\nparentage_confirmed = false\n", 1);
            let mut codes = vec!["PM2_Supporting"];
            codes.extend(assumed);
            de_novo_at_165(dominant, &of_assumed_parents, &codes);
        }
    }
}

/// Of a recessive disease one new variant is half, and the criterion one level lower. Where the gene has a
/// dominant one as well, the new variant may be the whole of it.
#[test]
fn one_new_variant_is_one_level_lower_in_a_recessive_gene() {
    let recessive = &["Definitive/AR"];
    de_novo_at_165(recessive, "", &["PS2_Supporting", "PM2_Supporting"]);
    let specific = "[trio]\nphenotype = \"highly_specific\"\n";
    de_novo_at_165(recessive, specific, &["PS2_Moderate", "PM2_Supporting"]);
    let assumed = "[trio]\nparentage_confirmed = false\n";
    de_novo_at_165(recessive, assumed, &["PM2_Supporting"]);
    for not_only_recessive in [
        &["Definitive/AR", "Definitive/AD"][..],
        &["Definitive/SD"],
        &["Definitive/XL"],
    ] {
        let expected = &["PS2_Moderate", "PM2_Supporting"];
        de_novo_at_165(not_only_recessive, "", expected);
    }
}

/// The second variant that a recessive disease takes is one that ClinVar calls pathogenic, anywhere in
/// the VCF, and not on the chromosome that the new one is on.
#[test]
fn a_second_pathogenic_variant_of_a_recessive_gene_keeps_the_level_of_a_new_one() {
    let none = "0/0:30:99";
    for (new, second, class, expected) in [
        ("0/1:30:99", "0/1:30:99", "Pathogenic", "PS2_Moderate"),
        (
            "0/1:30:99",
            "0/1:30:99",
            "Likely_pathogenic",
            "PS2_Moderate",
        ),
        (
            "0/1:30:99",
            "0/1:30:99",
            "Uncertain_significance",
            "PS2_Supporting",
        ),
        ("0/1:30:99", none, "Pathogenic", "PS2_Supporting"),
        // phased by the reads: on the other chromosome, and on the same one
        (
            "0|1:30:99:165",
            "1|0:30:99:165",
            "Pathogenic",
            "PS2_Moderate",
        ),
        (
            "0|1:30:99:165",
            "0|1:30:99:165",
            "Pathogenic",
            "PS2_Supporting",
        ),
    ] {
        let tmp = world(
            &[(165, RARE), (171, RARE)],
            &[(171, class)],
            &trio_vcf(&[(165, new, none, none), (171, second, "0/1:30:99", none)]),
        );
        each_way(tmp.path(), |which, all| {
            let it = criterion(at(all, 165), "PS2");
            assert_eq!(it["code"], expected, "{which}, {second}, {class}: {it}");
            assert_eq!(it["met"], true, "{which}, {second}, {class}: {it}");
        });
    }
}

/// ClinGen has looked for a disease of the gene and has not found one, so there is none for the child to
/// have from a new variant in it.
#[test]
fn a_new_variant_is_no_evidence_in_a_gene_without_an_established_disease() {
    for curation in ["Disputed/AD", "Limited/AD", "Refuted/AR"] {
        let specific = "[trio]\nphenotype = \"highly_specific\"\n";
        de_novo_at_165(&[curation], specific, &["PM2_Supporting"]);
        let ungated = format!("require_gene_disease_validity = false\n{specific}");
        de_novo_at_165(&[curation], &ungated, &["PS2", "PM2_Supporting"]);
    }
}

/// `disabled_criteria` was compared with the code that the output has, and a criterion can have its
/// strength in it: PM2, which by default is `PM2_Supporting`, could not be disabled by its name.
#[test]
fn a_criterion_is_disabled_by_its_name() {
    let dominant = &["Definitive/AD"];
    for (disabled, left) in [
        (r#"["PM2"]"#, &["PS2_Moderate"][..]),
        (r#"["PM2_Supporting"]"#, &["PS2_Moderate"]),
        (r#"["PS2"]"#, &["PM2_Supporting"]),
        (r#"["PS2", "PM2"]"#, &[]),
        // at one strength, which is not the one it has here
        (r#"["PS2_Strong"]"#, &["PS2_Moderate", "PM2_Supporting"]),
    ] {
        let settings = format!("[gene_overrides.PM3TEST]\ndisabled_criteria = {disabled}\n");
        de_novo_at_165(dominant, &settings, left);
    }
    // and here it is the one: `PS2` is how the output spells PS2 at Strong
    for (disabled, left) in [
        ("PS2_Strong", &["PM2_Supporting"][..]),
        ("PS2_Moderate", &["PS2", "PM2_Supporting"]),
    ] {
        let settings = format!(
            "[gene_overrides.PM3TEST]\nphenotype = \"highly_specific\"\ndisabled_criteria = [\"{disabled}\"]\n"
        );
        de_novo_at_165(dominant, &settings, left);
    }
}

/// A file that says how a trio is read makes none, and a run without `--proband` has none.
#[test]
fn a_file_that_names_no_sample_makes_no_trio() {
    let vcf = trio_vcf(&[(165, "0/1:30:99", "0/0:30:99", "0/0:30:99")]);
    let tmp = world(&[(171, COMMON)], &[(171, "Benign")], &vcf);
    let run = |settings: &str, options: &[&str]| {
        fs::write(tmp.path().join("acmg.toml"), settings).unwrap();
        let mut all = vec!["--acmg", "--acmg-config", "acmg.toml"];
        all.extend(options);
        binary(tmp.path(), "trio.vcf", &all)
    };
    let named = [
        "--proband",
        "child",
        "--mother",
        "mother",
        "--father",
        "father",
    ];
    let specific = "[trio]\nphenotype = \"highly_specific\"\n";

    let without = run(specific, &[]);
    assert!(without.ran, "{}", without.stderr);
    let it = rows(&without.variants());
    assert_eq!(criterion(at(&it, 165), "PS2")["evaluated"], false);

    // the phenotype is assumed, and the run says so, only where nobody says it
    let said = "no `phenotype` is set under [trio]";
    assert!(!without.stderr.contains(said), "{}", without.stderr);
    assert!(!run(specific, &named).stderr.contains(said));
    for (settings, worth) in [
        ("", "(PS2_Moderate at most)"),
        (
            "[trio]\nparentage_confirmed = false\n",
            "(PM6_Supporting at most)",
        ),
    ] {
        let assumed = run(settings, &named);
        assert!(assumed.stderr.contains(said), "{}", assumed.stderr);
        assert!(assumed.stderr.contains(worth), "{}", assumed.stderr);
        assert!(assumed.stderr.contains("PS2 and PM6 a de novo one"));
    }
    // nothing is de novo by the genotypes of one parent
    let of_one_parent = run("", &named[..4]);
    assert!(of_one_parent.ran, "{}", of_one_parent.stderr);
    assert!(!of_one_parent.stderr.contains(said));
    assert!(!of_one_parent.stderr.contains("PS2 and PM6"));

    let parents_alone = run("[trio]\nmother = \"mother\"\n", &[]);
    assert!(!parents_alone.ran);
    assert!(parents_alone.stderr.contains("no proband"));
}

/// What is set for a gene is found by its symbol, and a misspelt one was a setting that did nothing in a
/// run that said nothing.
#[test]
fn a_setting_for_a_gene_that_the_model_does_not_have_says_so() {
    let vcf = trio_vcf(&[(165, "0/1", "0/0", "0/0")]);
    let tmp = world(&[(165, RARE)], &[], &vcf);
    let said = |settings: &str| {
        fs::write(tmp.path().join("acmg.toml"), settings).unwrap();
        let options = ["--acmg", "--acmg-config", "acmg.toml"];
        let run = binary(tmp.path(), "trio.vcf", &options);
        assert!(run.ran, "{}", run.stderr);
        let lines = run.stderr.lines();
        let mut about_it =
            lines.filter(|line| line.contains("no gene of the gene model is called"));
        let line = about_it.next().map(str::to_string);
        assert!(about_it.next().is_none());
        line
    };
    let of = |gene: &str| format!("[gene_overrides.{gene}]\nphenotype = \"highly_specific\"\n");
    assert_eq!(said(""), None);
    assert_eq!(said(&of("PM3TEST")), None);
    let both = said(&(of("Pm3test") + &of("PM3TEST"))).unwrap();
    assert!(both.contains("is called Pm3test, so what"), "{both}");
    let many: String = (10..22).map(|n| of(&format!("G{n}"))).collect();
    let many = said(&many).unwrap();
    assert!(
        many.contains("G10, G11, G12, G13, G14, G15, G16, G17, G18, G19 and 2 more, so"),
        "{many}"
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
        // what an empty variable of a script makes of `--proband "$CHILD"`
        Asked {
            proband: "",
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

/// The options that name the samples say when they do nothing: a run with `--mother` alone was a run
/// with no trio, and so was one without `--acmg`.
#[test]
fn an_option_of_the_trio_that_does_nothing_says_so() {
    let vcf = trio_vcf(&[(165, "0/1", "0/0", "0/0")]);
    let tmp = world(&[(165, RARE)], &[], &vcf);
    let run = |options| binary(tmp.path(), "trio.vcf", options);
    let mother_alone = run(&["--acmg", "--mother", "mother"]);
    assert!(!mother_alone.ran);
    assert!(mother_alone.stderr.contains("there is no --proband"));
    let without_acmg = run(&["--proband", "child"]);
    assert!(without_acmg.ran);
    let said = "--proband is read by --acmg, which is not set";
    assert!(
        without_acmg.stderr.contains(said),
        "{}",
        without_acmg.stderr
    );
}

// ── Which chromosome of the child a variant is on ──────────────────────────────────────────────

/// What the change at `position` has from its partner: PM3's points, and whether BP2 is met.
fn of_the_pair(all: &[Row], position: u64) -> (f64, bool) {
    let assessed = at(all, position);
    (points(assessed), met(assessed, "BP2"))
}

const IN_TRANS: (f64, bool) = (1.0, false);
const IN_CIS: (f64, bool) = (0.0, true);
const PHASE_UNKNOWN: (f64, bool) = (0.5, false);

/// The change at 165 assessed against a pathogenic one at 168, for the child, the mother and the
/// father at each.
fn check_pair(
    how: &str,
    asked: &Asked<'_>,
    at_165: [&str; 3],
    at_168: [&str; 3],
    expected: (f64, bool),
) {
    let ([a, b, c], [d, e, f]) = (at_165, at_168);
    let tmp = world(
        &[(165, RARE), (168, RARE)],
        &[(168, "Pathogenic")],
        &trio_vcf(&[(165, a, b, c), (168, d, e, f)]),
    );
    each_way_asked(tmp.path(), asked, |which, all| {
        assert_eq!(
            of_the_pair(all, 165),
            expected,
            "{which}, {how}: {}",
            at(all, 165)
        );
    });
}

/// Phased genotypes say on which chromosome each allele is, among the genotypes of one phase set
/// (VCF 4.3, `PS`). Read-backed phasing gives each stretch of the genome a set of its own, and two
/// genotypes of different sets were compared as if one set had both.
#[test]
fn phased_genotypes_are_compared_within_a_phase_set() {
    let none = "./.";
    for (how, at_165, at_168, expected) in [
        ("one set", "0|1:30:99:165", "1|0:30:99:165", IN_TRANS),
        ("one set", "0|1:30:99:165", "0|1:30:99:165", IN_CIS),
        ("two sets", "0|1:30:99:165", "1|0:30:99:168", PHASE_UNKNOWN),
        ("two sets", "0|1:30:99:165", "0|1:30:99:168", PHASE_UNKNOWN),
        ("no set is one set", "0|1:30:99", "1|0:30:99:.", IN_TRANS),
        ("no set is one set", "0|1", "0|1", IN_CIS),
        (
            "one has a set",
            "0|1:30:99:165",
            "0|1:30:99:.",
            PHASE_UNKNOWN,
        ),
        (
            "one is not phased",
            "0|1:30:99:165",
            "0/1:30:99:165",
            PHASE_UNKNOWN,
        ),
    ] {
        check_pair(
            how,
            &TRIO,
            [at_165, none, none],
            [at_168, none, none],
            expected,
        );
    }
}

/// The parents say which chromosome of the child an allele is on, where its genotype does not: each
/// parent gave the child one.
#[test]
fn the_parents_say_which_chromosome_an_allele_came_on() {
    let (het, hom, reference) = ("0/1:30:99", "1/1:30:99", "0/0:30:99");
    for (how, at_165, at_168, expected) in [
        (
            "one from each",
            [het, reference],
            [reference, het],
            IN_TRANS,
        ),
        (
            "both from the mother",
            [het, reference],
            [het, reference],
            IN_CIS,
        ),
        (
            "both from the father",
            [reference, het],
            [reference, het],
            IN_CIS,
        ),
        // a homozygous mother gave the child her allele, so the reference came from the father
        (
            "a homozygous parent",
            [hom, het],
            [reference, het],
            IN_TRANS,
        ),
        // either parent can have given it
        (
            "both parents have one",
            [het, het],
            [reference, het],
            PHASE_UNKNOWN,
        ),
        // it arose in the child, on either chromosome
        (
            "one is de novo",
            [reference, reference],
            [reference, het],
            PHASE_UNKNOWN,
        ),
        // the mother lacks the partner, and so it is not from her
        (
            "the call of one parent is poor",
            [het, reference],
            [reference, "0/1:3:5"],
            IN_TRANS,
        ),
        (
            "the calls of both parents are poor",
            [het, reference],
            ["0/0:3:5", "0/1:3:5"],
            PHASE_UNKNOWN,
        ),
        (
            "no depth or quality",
            ["0/1", "0/0"],
            ["0/0", "0/1"],
            PHASE_UNKNOWN,
        ),
    ] {
        let ([m, f], [n, g]) = (at_165, at_168);
        check_pair(how, &TRIO, [het, m, f], [het, n, g], expected);
    }
}

/// One parent is enough for SVI where that parent has one of the two: "if only one parent is tested
/// and found to carry one allele, variants can be counted as in trans". A parent who has neither
/// gave the child the chromosome without them.
#[test]
fn one_parent_who_has_one_of_the_two_puts_them_in_trans() {
    let (het, reference) = ("0/1:30:99", "0/0:30:99");
    let mother_only = Asked {
        father: None,
        ..TRIO
    };
    for (how, at_165, at_168, expected) in [
        ("she has the partner", reference, het, IN_TRANS),
        ("she has the variant", het, reference, IN_TRANS),
        ("she has neither", reference, reference, IN_CIS),
        ("she has both", het, het, PHASE_UNKNOWN),
        ("her call is poor", reference, "0/1:3:5", PHASE_UNKNOWN),
    ] {
        check_pair(
            how,
            &mother_only,
            [het, at_165, "./."],
            [het, at_168, "./."],
            expected,
        );
    }
}

/// A child who has both alternate alleles of a record has one on each chromosome, whether the
/// genotype is phased or not, and whether the VCF has them in one record or in two. Unphased they
/// were a pair of unknown phase, and phased (`1|2`) they were read as in cis.
#[test]
fn two_alleles_at_one_position_are_in_trans() {
    let one_record = |child: &str| records(&[(168, "A,G", child, "0/1:30:99", "0/2:30:99")]);
    let two_records = records(&[
        (168, "A", "1/0", "0/1", "0/0"),
        (168, "G", "0/1", "0/0", "0/1"),
    ]);
    for vcf in [
        one_record("1/2:30:99"),
        one_record("1|2:30:99"),
        one_record("2|1:30:99:168"),
        two_records,
    ] {
        let tmp = world(&[(168, RARE)], &[(168, "Pathogenic")], &vcf);
        each_way(tmp.path(), |which, all| {
            let assessed = in_gene(all, 168, "G", "PM3TEST");
            assert_eq!(
                (points(assessed), met(assessed, "BP2")),
                IN_TRANS,
                "{which}: {assessed}"
            );
        });
    }
}
