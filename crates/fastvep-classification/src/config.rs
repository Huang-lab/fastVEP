use serde::{Deserialize, Serialize};
use std::collections::HashMap;

use crate::types::EvidenceStrength;

/// How well the patient's phenotype fits the disease of a gene, which decides what a de novo variant
/// there is worth: the rows of Table 1 of ClinGen's recommendation (SVI, "Recommendation for De Novo
/// Criteria (PS2 & PM6)", version 1.1, 2021).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PhenotypeFit {
    /// "Phenotype highly specific for gene".
    HighlySpecific,
    /// "Phenotype consistent with gene but not highly specific".
    ///
    /// This is what a run is classified with where nobody says, because a VCF has no phenotype. The
    /// row above is a statement about one patient and one gene that no file makes, and the row below
    /// one about the disease.
    #[default]
    Consistent,
    /// "Phenotype consistent with gene but not highly specific and high genetic heterogeneity": a
    /// disease of many genes, as intellectual disability is.
    HighHeterogeneity,
    /// "Phenotype not consistent with gene".
    NotConsistent,
}

impl PhenotypeFit {
    /// The points of Table 1 for one patient. Parents who are assumed to be the parents, and not
    /// confirmed, give half of them in every row.
    pub fn de_novo_points(self, parentage_confirmed: bool) -> f64 {
        let confirmed = match self {
            Self::HighlySpecific => 2.0,
            Self::Consistent => 1.0,
            Self::HighHeterogeneity => 0.5,
            Self::NotConsistent => 0.0,
        };
        if parentage_confirmed {
            confirmed
        } else {
            confirmed / 2.0
        }
    }

    /// The row in the words of the table, for the summary of a criterion.
    pub fn describe(self) -> &'static str {
        match self {
            Self::HighlySpecific => "highly specific for the gene",
            Self::Consistent => "consistent with the gene and not highly specific",
            Self::HighHeterogeneity => {
                "consistent with the gene, not highly specific, and of a disease of many genes"
            }
            Self::NotConsistent => "not consistent with the gene",
        }
    }
}

/// Trio configuration for de novo and compound heterozygote analysis.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TrioConfig {
    /// Sample name of the proband. A file can leave it out, and the parents with it, when all it says
    /// is how a trio is read: `--proband` names the samples of a run, and a run that names none has no
    /// trio ([`AcmgConfig::named_trio`]). A name that is empty is a name, which no VCF has: a script
    /// that passes `--proband ""` has lost the child, and its run is an error and not one without a trio.
    pub proband: Option<String>,
    /// Sample name of the mother (optional)
    pub mother: Option<String>,
    /// Sample name of the father (optional)
    pub father: Option<String>,
    /// Whether the mother and the father are confirmed to be the parents (default: true). A variant
    /// that is de novo is PS2 where they are, and PM6 where they are assumed to be. A VCF does not
    /// say, and naming two samples as the parents is taken for the user's word.
    #[serde(default = "default_parentage_confirmed")]
    pub parentage_confirmed: bool,
    /// How well the child's phenotype fits the disease of a gene, for every gene that
    /// [`GeneOverride::phenotype`] says nothing of. Left out, it is taken as
    /// [`PhenotypeFit::Consistent`], and PS2 and PM6 say that it was assumed.
    pub phenotype: Option<PhenotypeFit>,
    /// Minimum read depth for reliable genotype call (default: 10)
    #[serde(default = "default_min_depth")]
    pub min_depth: u32,
    /// Minimum genotype quality for reliable genotype call (default: 20)
    #[serde(default = "default_min_gq")]
    pub min_gq: u32,
}

fn default_parentage_confirmed() -> bool {
    true
}
fn default_min_depth() -> u32 {
    10
}
fn default_min_gq() -> u32 {
    20
}

impl TrioConfig {
    /// The trio of these samples, read as the defaults have it.
    pub fn new(proband: String, mother: Option<String>, father: Option<String>) -> Self {
        Self {
            proband: Some(proband),
            mother,
            father,
            parentage_confirmed: default_parentage_confirmed(),
            phenotype: None,
            min_depth: default_min_depth(),
            min_gq: default_min_gq(),
        }
    }
}

/// Configuration for ACMG-AMP classification thresholds and behavior.
// Reject unknown keys rather than ignoring them. A misspelled threshold in a
// lab's TOML is otherwise silent, and the file is read precisely by people who
// need to depart from the defaults and have no other signal that they did not.
// This classifier has included three separate criteria that never fired; every
// one was invisible because nothing objected.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AcmgConfig {
    // ── Frequency thresholds ──
    /// BA1: allele frequency threshold for standalone benign (default: 0.05)
    #[serde(default = "default_ba1")]
    pub ba1_af_threshold: f64,
    /// BS1: allele frequency above which a variant is more common than the
    /// disorder allows. Default 0.005.
    ///
    /// Richards 2015 words BS1 as "allele frequency is greater than expected
    /// for disorder", which is a per-disease quantity; 1 % was a placeholder
    /// for it, not a derivation. Whiffin 2017's maximum credible population
    /// allele frequency lands well below 1 % for essentially every Mendelian
    /// disorder, and published VCEP specifications cluster between 0.1 % and
    /// 0.5 %.
    ///
    /// Swept alone over a 1-in-10 sample of the benchmark, which is what picked
    /// the value:
    ///
    /// | threshold | benign recall | reference-discordant pathogenic | reference-discordant benign |
    /// |---|---:|---:|---:|
    /// | 0.01 | 56.3 % | 4 | 1 |
    /// | **0.005** | **58.5 %** | **4** | **1** |
    /// | 0.001 | 61.9 % | 3 | 2 |
    /// | 0.0005 | 63.1 % | 3 | 7 |
    /// | 0.0001 | 65.9 % | 3 | 18 |
    ///
    /// On the sample 0.005 looked free. **It is not.** Confirming it on the
    /// full 673,660-variant set (v11 to v12) put benign recall at 65.3 % to
    /// 68.4 % and reference-discordant benign calls at 10 to 14: roughly 4,850 additional correct
    /// benign calls for 4 additional reference-discordant benign calls, about 1,200 to 1. That
    /// is a good trade by the same exchange-rate reasoning used for the BS2
    /// prevalence threshold, but it is a trade, and a sample of this size cannot
    /// resolve a four-count difference.
    ///
    /// Below 0.005 the cost climbs steeply - past 0.0005 reference-discordant benign calls roughly
    /// triple - so the remainder is left to a per-gene-disease threshold,
    /// which is what Richards' "expected for disorder" actually asks for.
    #[serde(default = "default_bs1")]
    pub bs1_af_threshold: f64,
    /// PM2: legacy single allele frequency threshold (default: 0.0001).
    ///
    /// Retained for backward compatibility with configs predating PR4. The
    /// classifier prefers the inheritance-aware fields below
    /// (`pm2_ad_af_threshold` / `pm2_ar_af_threshold`); this field is no
    /// longer consulted by the default code path but remains so that existing
    /// TOML configs continue to deserialize.
    #[serde(default = "default_pm2")]
    pub pm2_af_threshold: f64,
    /// PM2: AF threshold for autosomal-dominant or unknown-inheritance genes.
    /// Default 4e-5, i.e. "extremely rare" rather than strictly absent.
    ///
    /// Richards 2015 words PM2 as "absent from controls (or at extremely low
    /// frequency if recessive)", and fastVEP read that literally: `0.0`, so a
    /// dominant variant seen even once anywhere in gnomAD failed PM2. That
    /// reading does not survive the change in denominator. The 2015 text was
    /// written against ExAC's 60,706 exomes; gnomAD v4 carries 730,947 exomes
    /// plus 76,215 genomes. "Absent" from a cohort twelve times larger is a
    /// far stricter test than the authors were specifying, and it is the wrong
    /// test: a singleton among 800,000 people *is* the "not seen in the general
    /// population" that PM2 was asking about.
    ///
    /// ClinGen SVI moved the same way, downgrading PM2 to Supporting in 2020
    /// because it had been over-weighted, and the VCEP specifications written
    /// since then give dominant genes explicit non-zero thresholds, clustered between
    /// 1e-5 and 1e-4 (the Cardiomyopathy VCEP's MYH7 specification uses 4e-5;
    /// the PTEN VCEP uses 1e-5). 4e-5 sits inside that published range rather
    /// than being a number of our own.
    ///
    /// Measured over the ClinVar 2-star+ benchmark, sweeping this key alone:
    ///
    /// | threshold | pathogenic recall | reference-discordant pathogenic | benign recall |
    /// |---|---:|---:|---:|
    /// | 0 (strict absence) | 37.8 % | 1 | 56.3 % |
    /// | 1e-6 | 46.2 % | 1 | 56.3 % |
    /// | 1e-5 | 54.0 % | 2 | 56.3 % |
    /// | **4e-5** | **56.8 %** | **2** | **56.3 %** |
    /// | 1e-4 | 57.5 % | 2 | 56.3 % |
    /// | 2e-4 | 57.6 % | 3 | 56.3 % |
    ///
    /// The curve flattens after 4e-5 - the last 0.8 pp costs a 2.5× loosening -
    /// and benign recall never moves, PM2 being pathogenic-direction only.
    /// Going further than 4e-5 would also take us past what any VCEP has
    /// published for a dominant gene, to buy a fraction of a point.
    #[serde(default = "default_pm2_ad")]
    pub pm2_ad_af_threshold: f64,
    /// PM2: AF threshold for autosomal-recessive genes. Default 0.00007
    /// (0.007%). It was documented as "per ClinGen SVI v1.0 (Sept 2020)", but
    /// that recommendation lowers PM2 to Supporting and gives no frequency for any
    /// inheritance. The number equals the autosomal-recessive PM2 threshold of the
    /// Hearing Loss VCEP (specifications GN005 and GN023), and the project's
    /// record does not say where it came from. Swept for the ACMG
    /// manuscript (`manuscript/acmg`, Section 3.3) from strict absence to 5e-4
    /// under the default scheme: flat, with recall within 0.02 points and no change
    /// in reference-discordant benign calls or reference-discordant pathogenic calls.
    #[serde(default = "default_pm2_ar")]
    pub pm2_ar_af_threshold: f64,

    // ── REVEL thresholds (ClinGen SVI calibrated) ──
    /// PP3 supporting threshold (default: 0.644)
    #[serde(default = "default_pp3_supporting")]
    pub pp3_revel_supporting: f64,
    /// PP3 moderate threshold (default: 0.773)
    #[serde(default = "default_pp3_moderate")]
    pub pp3_revel_moderate: f64,
    /// PP3 strong threshold (default: 0.932)
    #[serde(default = "default_pp3_strong")]
    pub pp3_revel_strong: f64,
    /// BP4 supporting threshold (default: 0.290)
    #[serde(default = "default_bp4_supporting")]
    pub bp4_revel_supporting: f64,
    /// BP4 moderate threshold (default: 0.183)
    #[serde(default = "default_bp4_moderate")]
    pub bp4_revel_moderate: f64,
    /// BP4 strong threshold (default: 0.016)
    #[serde(default = "default_bp4_strong")]
    pub bp4_revel_strong: f64,
    /// BP4 very strong threshold (default: 0.003) — Pejaver 2022 endorses
    /// REVEL ≤ 0.003 as Very Strong benign evidence; only REVEL reaches this band.
    #[serde(default = "default_bp4_very_strong")]
    pub bp4_revel_very_strong: f64,

    // ── SpliceAI thresholds ──
    /// SpliceAI delta score threshold for PP3 pathogenic splice impact (default: 0.2).
    /// Per Walker 2023 SVI Splicing Subgroup, ≥ 0.2 yields PP3 at *Supporting* strength only.
    /// SpliceAI alone does not reach Strong — that requires experimental RNA assay (PVS1_RNA).
    #[serde(default = "default_spliceai_pathogenic")]
    pub spliceai_pathogenic: f64,
    /// SpliceAI delta score upper bound for BP4 benign splice impact (default: 0.1).
    /// Per Walker 2023 SVI Splicing Subgroup, ≤ 0.1 yields BP4 at Supporting strength.
    /// Scores between 0.1 and 0.2 are uninformative.
    #[serde(default = "default_spliceai_benign")]
    pub spliceai_benign: f64,

    // ── Conservation thresholds ──
    /// PhyloP threshold for conserved position (default: 2.0). BP7 asks for a
    /// score below it. The number is from the first commit and no source is
    /// recorded; Richards 2015 gives none. Walker 2023 cautions against a
    /// conservation test for BP7. Swept for the ACMG manuscript
    /// (`manuscript/acmg`, Section 3.3): no step of the sweep has a knee, and
    /// switching the test off (a very large value) adds 16,482 correct
    /// benign-side calls and 2 reference-discordant benign calls on the ClinVar 2-star+ benchmark.
    #[serde(default = "default_phylop")]
    pub phylop_conserved: f64,

    // ── Gene constraint thresholds ──
    /// pLI threshold for LOF-intolerant gene (default: 0.9)
    #[serde(default = "default_pli")]
    pub pli_lof_intolerant: f64,
    /// LOEUF threshold for LOF-intolerant gene (default: 0.35)
    #[serde(default = "default_loeuf")]
    pub loeuf_lof_intolerant: f64,
    /// Missense Z-score threshold for PP2 (default: 3.09)
    #[serde(default = "default_misz")]
    pub pp2_misz_threshold: f64,

    // ── PM1 hotspot detection thresholds ──
    /// Window size (in amino acid positions) for hotspot detection (default: 5)
    #[serde(default = "default_pm1_window")]
    pub pm1_hotspot_window: u64,
    /// Minimum pathogenic variants in window to call hotspot (default: 3)
    #[serde(default = "default_pm1_threshold")]
    pub pm1_hotspot_min_pathogenic: u32,

    // ── ClinGen SVI behavior modifications ──
    /// Downgrade PM2 from Moderate to Supporting (ClinGen SVI recommendation)
    #[serde(default = "default_true")]
    pub pm2_downgrade_to_supporting: bool,
    /// When `input.gnomad` is `None` (no gnomAD record at all for the
    /// variant), treat the variant as absent from gnomAD and fire PM2.
    /// Per ClinGen SVI v1.0, "absent or extremely rare in population
    /// databases" is the PM2 trigger; if a variant is not in the loaded
    /// gnomAD `.osa`, the natural interpretation is that gnomAD never
    /// observed it (i.e. it IS absent). Default `true`.
    ///
    /// Set `false` to keep the strict-coverage stance (PM2 NotEvaluated
    /// when no record present) — useful when gnomAD data was loaded for
    /// only a subset of input regions and you want PM2 silenced outside
    /// that coverage.
    #[serde(default = "default_true")]
    pub pm2_absent_when_no_record: bool,
    /// How far from a variant gnomAD's records can be, in bases, for its missing record to mean
    /// that nobody in gnomAD carries it. Default `50`.
    ///
    /// gnomAD has no record either of a variant in a place that it did not look at, which for the
    /// exomes is most of the genome. So PM2 reads a missing record as absence if the variant has a
    /// record on each side within this distance that was called in
    /// [`Self::min_an_for_frequency_criteria`] chromosomes, or one within ten bases that was called in
    /// most of them (`fastvep-sa`'s `survey` has the measurements). A database whose records do not
    /// show where gnomAD looked, because it was cut to the places of some variants, is taken at its
    /// word. `0` takes every database at its word.
    #[serde(default = "default_pm2_absence_flank")]
    pub pm2_absence_flank: u64,
    /// Minimum allele count (AC) required to fire BS2 on a dominant gene from
    /// gnomAD observations alone. Singleton / doubleton observations of a
    /// novel allele in a 100K-cohort are not sufficient evidence that the
    /// variant is tolerated in healthy adults - Richards 2015 BS2 requires
    /// "observed in unaffected adult". Default `5` mirrors common ClinGen VCEP
    /// practice (e.g. Hereditary Cancer / Lynch).
    ///
    /// This is a floor and not the test: it cannot tell nine carriers among
    /// 1.4 M alleles from nine hundred, which is what
    /// [`Self::bs2_ad_prevalence_threshold`] is for, and the two apply together.
    /// Recessive and X-linked genes take the separate null-individual test
    /// instead, governed by [`Self::bs2_ar_min_hom`] and
    /// [`Self::bs2_hom_prevalence_threshold`].
    #[serde(default = "default_bs2_ad_min_ac")]
    pub bs2_ad_min_ac: u64,
    /// Maximum disease prevalence, as a fraction of individuals, that BS2's
    /// carrier test is asked to rule out for a dominant gene: the dominant
    /// counterpart of [`Self::bs2_hom_prevalence_threshold`]. BS2 fires only when
    /// the 95 % lower confidence bound on the *carrier* frequency in gnomAD -
    /// `AC - nhomalt` individuals, so a homozygote counts once - exceeds this
    /// value and [`Self::bs2_ad_min_ac`] is also met. `0` switches the threshold off and
    /// leaves the floor as the whole test. It must be finite and not negative;
    /// [`Self::validate`], which `from_toml_file` calls, rejects anything else.
    ///
    /// **Default 3e-4, chosen from measurement.** AC ≥ 5 alone fired BS2 on
    /// SNRNP200 p.Ser1087Leu with nine carriers among 1.4 M alleles, a
    /// ClinVar-Pathogenic variant, because the floor ignores how many
    /// individuals were looked at. The sweep is in `docs/ACMG.md`; its shape is
    /// that every ClinVar Pathogenic and Likely pathogenic call the threshold can
    /// recover is recovered by 3e-4, and each step above it only gives up
    /// correct benign calls. That is the rule used to pick it - the smallest threshold
    /// on the swept grid that recovers all of them - and not a claim about a
    /// disease prevalence, nor that nothing between two grid points would do.
    ///
    /// Raise or lower it freely: a lab that reads the asymmetry the other way
    /// sets a lower value, and a gene-specific prevalence from a VCEP
    /// specification should override it per gene once that table lands.
    #[serde(default = "default_bs2_ad_prevalence")]
    pub bs2_ad_prevalence_threshold: f64,
    /// Absolute floor on homozygous observations before BS2 can fire on a
    /// recessive (or unknown-inheritance) gene. A single homozygote is not
    /// evidence of tolerance: 20 of the 52 BS2 misfires in the round-2
    /// medical-genetics review had exactly one, and 6 had two. Default 2.
    #[serde(default = "default_bs2_ar_min_hom")]
    pub bs2_ar_min_hom: u64,
    /// Maximum disease prevalence, as a fraction of individuals, that BS2's
    /// homozygote test is asked to rule out. BS2 fires only when the 95 %
    /// lower confidence bound on the homozygote frequency in gnomAD exceeds
    /// this value, i.e. when there are demonstrably more homozygotes than the
    /// disorder itself could account for.
    ///
    /// This is what makes the criterion scale with cohort size rather than
    /// with a bare count: one homozygote among 730 K individuals and one among
    /// 5 K are very different observations, and Richards 2015 BS2 asks for an
    /// observation "in a healthy adult", not for any observation at all.
    ///
    /// **Default 1e-3, chosen from measurement rather than convention.** A
    /// sweep of the full 673,660-variant ClinVar 2-star+ benchmark
    /// (`analysis/acmg_benchmark/scripts/sweep_acmg_thresholds.py`) gives:
    ///
    /// | threshold | reference-discordant benign calls | correct benign calls |
    /// |---|---|---|
    /// | 1e-6 | 54 | 139,270 |
    /// | 1e-5 | 45 | 136,014 |
    /// | 1e-4 | 40 | 133,407 |
    /// | 1e-3 | 38 | 132,815 |
    ///
    /// The curve has no knee, so the data alone does not pick a value; the
    /// choice rests on what the parameter means and on which error is worse.
    /// It is a *maximum credible disease prevalence*, so it has to cover the
    /// most prevalent Mendelian conditions BS2 is applied to, not the typical
    /// one. Hearing loss, alpha-1 antitrypsin deficiency and familial
    /// Mediterranean fever in high-prevalence populations all sit near
    /// 1 in 1,000, and a 1e-5 threshold is two orders of magnitude too tight for
    /// them - which is exactly the failure a medical geneticist raised in the
    /// round-2 review. If ClinVar is right, a benign call on a pathogenic variant is the costlier error, whereas a
    /// lost benign call becomes a VUS and costs triage effort, so the
    /// asymmetry favours the safer threshold. The step from 1e-4 to 1e-3 is also the
    /// cheapest on the curve, at 296 correct benign calls per reference-discordant benign
    /// call avoided against 542 for the step before it.
    ///
    /// Raise or lower it freely: a lab willing to trade the other way sets a
    /// smaller value, and a gene-specific prevalence from a VCEP
    /// specification should override it per gene once that table lands.
    #[serde(default = "default_bs2_prevalence")]
    pub bs2_hom_prevalence_threshold: f64,
    /// Genes where population allele frequencies cannot be trusted because
    /// paralogues, pseudogenes or segmental duplications cause systematic
    /// mismapping (Mandelker et al. 2016, PMID 27228465). BA1, BS1, BS2 and
    /// PM2 are all reported NotEvaluated for these genes rather than fired on
    /// unreliable counts.
    #[serde(default = "default_homology_unreliable_genes")]
    pub homology_unreliable_genes: Vec<String>,
    /// Suppress BS1/BS2 when ClinVar (2 stars or better) labels the variant
    /// with a low-penetrance or risk-allele term. Such a variant is outside
    /// BS2's "full penetrance expected at an early age" precondition by
    /// definition, and its population frequency is expected to be high.
    ///
    /// This gate reads ClinVar, so it must be disabled when measuring
    /// concordance against ClinVar itself. Default `true`.
    #[serde(default = "default_true")]
    pub clinvar_low_penetrance_blocks_benign_frequency: bool,
    /// Treat gnomAD's `segdup` and `lcr` region flags as making a site's
    /// allele frequency unusable, in either direction.
    ///
    /// This is the per-site form of [`Self::homology_unreliable_genes`]: a
    /// segmental duplication is exactly the context in which reads from a
    /// paralogue mismap onto the gene of interest and inflate its apparent
    /// frequency. It is the more aggressive of the two, since it fires on
    /// individual sites inside otherwise well-behaved genes, so it is
    /// switchable. gnomAD's own FILTER verdict is not covered by this flag and
    /// is never ignored. Default `true`; a no-op against annotation databases
    /// built before the flags were extracted.
    #[serde(default = "default_true")]
    pub gnomad_region_flags_block_frequency: bool,
    /// Test BA1 and BS1 against gnomAD's filtering allele frequency (the 95 %
    /// CI lower bound, maximised over genetic-ancestry groups) rather than the
    /// population-maximum point estimate.
    ///
    /// This is the ClinGen/Whiffin 2017 recommendation: a point estimate makes
    /// a frequency measured from a few hundred alleles look as solid as one
    /// measured from hundreds of thousands. Default `true`; a no-op against
    /// annotation databases built before the FAF columns were extracted.
    #[serde(default = "default_true")]
    pub use_filtering_af: bool,
    /// Score the PATHOGENIC side with the ClinGen SVI point scale (Tavtigian
    /// 2020) instead of the Richards 2015 combining table.
    ///
    /// The benign side keeps the 2015 table whichever way this is set: `true`
    /// (the default) is points on the pathogenic side and the table on the
    /// benign side, and `false` is the table on both sides. Points on both
    /// sides is not a setting; it exists only as the offline replay of the ACMG
    /// manuscript (`manuscript/acmg`, Section 3.3).
    ///
    /// The two are encodings of the same Bayesian model, and the disagreement
    /// that matters most is a lone PVS1: 8 points, inside the Likely Pathogenic
    /// band, but no row of the 2015 table matches it, so the table returns
    /// Uncertain Significance.
    ///
    /// Measured on the ClinVar 2-star+ benchmark, run v10 put **2,319
    /// ClinVar-Pathogenic variants in VUS on `PVS1` and nothing else** - nonsense
    /// and frameshift variants in haploinsufficient disease genes. Why the
    /// benign side stays on the table, and what each scheme gives on v37, is in
    /// `combiner.rs` and in docs/ACMG.md ("Which combining rules apply").
    #[serde(default = "default_true")]
    pub use_point_system: bool,
    /// Withhold the criteria that presuppose a gene-disease relationship -
    /// PVS1, PP2, PM1, PS2 and PM6 - from a gene that ClinGen has curated and
    /// found none for.
    ///
    /// Every pathogenic criterion is an argument that a variant disrupts a gene
    /// *in a way that causes a known disease*. PVS1 makes that explicit: Abou
    /// Tayoun 2018 opens by requiring that loss of function be an established
    /// mechanism for the gene, which presupposes the gene causes disease at
    /// all. PP2 and PM1 are the same argument at lower strength - "missense is
    /// how this gene causes disease", "this residue matters for the disease" -
    /// and PS2 and PM6 are about a child who has the disease of the gene.
    ///
    /// The gate reads the loaded gene-disease source (ClinGen Gene-Disease
    /// Validity; OMIM `genemap2`, the legacy source, has no weak tier and never
    /// blocks). A gene whose every curation is Limited, Disputed, Refuted or No
    /// Known Disease Relationship takes the five criteria to NotEvaluated with
    /// `no_valid_gene_disease_relationship`, unless the configuration says that
    /// the patient has a disease of it ([`Self::has_a_disease_of`]).
    ///
    /// **A gene that is not in the source is not blocked**: most genes are not
    /// curated yet, and that is not evidence against them
    /// (`criteria::gene_disease`). Default `true`.
    #[serde(default = "default_true")]
    pub require_gene_disease_validity: bool,
    /// Let a curated disease mechanism decide whether PVS1 applies, instead of
    /// only letting it enable PVS1.
    ///
    /// Abou Tayoun 2018 opens the PVS1 decision tree by asking whether loss of
    /// function is a known mechanism for the gene. fastVEP used to read
    /// [`GeneOverride::mechanism`] in one direction only - a `"LOF"` statement
    /// could switch PVS1 on for a gene that gnomAD constraint had not flagged,
    /// but a gain-of-function statement could not switch it off. With this
    /// enabled a mechanism that excludes loss of function (`"GOF"`,
    /// `"DOMINANT_NEGATIVE"`) takes PVS1 to NotApplicable.
    ///
    /// Constraint scores cannot substitute for this. A gain-of-function gene
    /// under strong purifying selection has a high pLI for the same reason a
    /// haploinsufficient one does, so pLI alone will happily carry PVS1 into a
    /// gene where a null allele is the harmless outcome - PCSK9 being the
    /// clearest case, where loss of function lowers LDL and is the mechanism
    /// of an approved drug class.
    ///
    /// Only genes carrying an explicit mechanism statement are affected;
    /// unknown mechanism is never read as gain of function. Default `true`.
    #[serde(default = "default_true")]
    pub mechanism_gates_pvs1: bool,
    /// Use the measured 50-nucleotide rule for PVS1's NMD prediction instead of
    /// the last-exon proxy. Default `false`, and the reason is a measurement
    /// rather than a preference.
    ///
    /// Abou Tayoun 2018 predicts nonsense-mediated decay by asking whether the
    /// premature termination codon sits more than 50 nt upstream of the final
    /// exon-exon junction. fastVEP can now answer that exactly
    /// ([`Transcript::escapes_nmd`]); before, it approximated it with "is the
    /// variant in the last exon?", which misses the escape window at the 3' end
    /// of the penultimate exon and so keeps those PTCs at full Very Strong.
    ///
    /// Turning the exact rule on is the guideline-faithful setting, and it is
    /// off by default because of what it costs against ClinVar. On a
    /// 4,000-variant sample of PVS1-carrying 2-star records it moved 58 calls
    /// from Likely Pathogenic to Uncertain: **54 of them ClinVar calls
    /// Pathogenic**, 4 Uncertain, and none Benign. Extrapolated to the full
    /// PVS1 population that is roughly 825 correct pathogenic calls given up to
    /// remove a single reference-discordant pathogenic call.
    ///
    /// The trade is not a defect in either the rule or the tree - both give the
    /// right answer. A PTC 20 nt before the last junction really does escape
    /// decay, and Abou Tayoun really does grade an NMD-escaping truncation in a
    /// critical region at PVS1_Strong, which is 4 points and Uncertain on its
    /// own. ClinVar's curators call those variants Pathogenic because they also
    /// had segregation, case and functional evidence that no annotator can
    /// compute. Enabling this makes fastVEP more faithful to the guideline and
    /// less concordant with ClinVar at the same time, so the choice is the
    /// user's rather than a default.
    #[serde(default)]
    pub pvs1_nmd_50nt_rule: bool,
    /// Optional ceiling on the strength PP3 may reach from computational
    /// evidence alone. `None` (the default) means uncapped.
    ///
    /// Pejaver 2022 is a ClinGen SVI product and explicitly calibrates
    /// REVEL >= 0.932 to Strong, so capping by default would put fastVEP
    /// outside the guideline. The round-2 medical-genetics review holds the
    /// stricter view that a predictor should not reach Strong on its own, and
    /// several VCEP specifications agree. This knob lets a lab following that
    /// convention configure it (`pp3_max_strength = "Moderate"`) instead of
    /// patching the classifier.
    #[serde(default)]
    pub pp3_max_strength: Option<EvidenceStrength>,
    /// Exclude the variant being classified from the ClinVar-derived evidence
    /// that PS1 and PM1 read. PS1 means "same amino acid change as a
    /// *previously established* pathogenic variant, regardless of the
    /// nucleotide change"; matching a variant against its own ClinVar record
    /// is circular and inflates any ClinVar-based benchmark. When the variant
    /// itself is ClinVar pathogenic/likely-pathogenic, its own entry is
    /// discounted from the protein-index match count. Default `true`.
    ///
    /// BP1's veto (`bp1_max_pathogenic_missense`) counts the same index without
    /// discounting the variant's own record. Measured for the ACMG manuscript
    /// (`manuscript/acmg`, Section 3.4): leaving it out would add 3 reference-discordant benign
    /// calls on the ClinVar 2-star+ benchmark (FBXO28, PCGF2 and SBF1).
    #[serde(default = "default_true")]
    pub exclude_self_from_clinvar_evidence: bool,
    /// Number of pathogenic/likely-pathogenic missense variants in the ClinVar
    /// protein index at which BP1 is ruled out for a gene: at or above this
    /// count, missense is an established disease mechanism for the gene and BP1
    /// cannot apply. Default 3. The count was set with the veto and not swept
    /// until the ACMG manuscript (`manuscript/acmg`, Section 3.3): a count of 1
    /// gains 1,716 calls in direction and gives up 149 correct benign-side calls
    /// on the ClinVar 2-star+ benchmark, and removes 2 reference-discordant benign calls (IQSEC1
    /// and PRR12), of which PRR12's rests on the variant's own record (the
    /// gene's only pathogenic missense record), so that 1 is removed when the
    /// veto leaves the own record out. It has not been changed.
    #[serde(default = "default_bp1_max_pathogenic_missense")]
    pub bp1_max_pathogenic_missense: u32,
    /// Intronic distance, in nucleotides from the nearest exon edge, of BP7's
    /// intronic extension. Default 300.
    ///
    /// Both ends of the range are meaningful, so no sentinel is needed: a value
    /// below Walker's near boundary of 7 turns the intronic extension off
    /// entirely, and one larger than any human intron restores it unbounded.
    ///
    /// Walker 2023 gives BP7's intronic extension a *near* boundary (donor
    /// `+7`, acceptor `-21`) and states no intronic distance. That is consistent for the
    /// SVI, whose recommendations are written for a curator applying BP7 to a
    /// single variant in a gene they know. An automated pipeline applies it to
    /// every intronic position in the genome, and out in the deep intron the
    /// only evidence BP7 has left is a SpliceAI score in the regime where
    /// SpliceAI is weakest: pseudoexon activation, which is also the dominant
    /// mechanism by which a deep-intronic variant is pathogenic at all.
    ///
    /// So the intronic distance is set by measurement. Over the full ClinVar
    /// 2-star-or-better set, the extension's exchange rate - correct benign
    /// firings per reference-discordant benign call - collapses with intron depth:
    ///
    /// | bound | correct benign calls | reference-discordant benign calls | marginal cost |
    /// |---|---:|---:|---|
    /// | 50 | 176,132 | 25 | 248 correct benign per reference-discordant benign call avoided |
    /// | 100 | 177,122 | 29 | 204 |
    /// | 200 | 177,735 | 32 | 155 |
    /// | **300** | **177,890** | **33** | **40** |
    /// | 500 | 177,930 | 34 | 26 |
    /// | 1000 | 177,981 | 36 | 31 |
    /// | unbounded | 178,420 | 50 | - |
    ///
    /// 300 is the knee. Bounding an unbounded extension at 300 avoids 17 of
    /// its 50 reference-discordant benign calls for 530 correct benign calls, about 31 each;
    /// tightening further costs 155 and then 204 and then 248 per reference-discordant benign call avoided.
    /// For scale, the BS2 prevalence threshold this classifier already ships trades
    /// ~296 correct benign calls per reference-discordant benign call avoided, so everything
    /// down to 300 is cheap by the project's own standard and everything below
    /// it is not. The sweep is reproducible with `sweep_acmg_thresholds.py
    /// --sweep "bp7_max_intron_offset=..."` and is recorded in `docs/ACMG.md`.
    ///
    /// This bounds only the Walker 2023 intronic extension. A synonymous
    /// variant is exonic and is unaffected.
    #[serde(default = "default_bp7_max_intron_offset")]
    pub bp7_max_intron_offset: u64,
    /// How many benign or likely-benign ClinVar missense variants may sit in
    /// PM1's window before the window stops counting as a hotspot. Default 0,
    /// which is Richards 2015 read literally: PM1 wants a mutational hot spot
    /// or critical domain "without benign variation".
    ///
    /// The knob exists because "without benign variation" is a judgement in
    /// practice - a single benign submission at the edge of a well-established
    /// active site does not dissolve the domain - and a lab following a VCEP
    /// specification that tolerates one or two can say so here. The default
    /// stays at the literal reading.
    ///
    /// Has no effect against a `clinvar_protein.oga` built before benign
    /// assertions were indexed; see [`ClinvarProteinData::benign_indexed`].
    #[serde(default)]
    pub pm1_max_benign_in_window: u32,
    /// Enable PP5/BP6 criteria (disabled by default per ClinGen SVI)
    #[serde(default)]
    pub use_pp5_bp6: bool,
    /// Opt back into the legacy PS4 proxy: ClinVar pathogenic with ≥3 review
    /// stars → PS4. ClinGen SVI considers this proxy invalid (true PS4
    /// requires case-control statistics), so it is disabled by default. Set
    /// `true` only for backward-comparable benchmarks.
    #[serde(default)]
    pub use_clinvar_stars_as_ps4_proxy: bool,
    /// Score a homozygous proband at 1.0 point for PM3 instead of 0.5: set it when the proband's
    /// parents are known not to be consanguineous. ClinGen SVI's PM3 Table 1 (updated April 21, 2025)
    /// gives a non-consanguineous homozygote 1.0 and a consanguineous one 0.5, and the
    /// recommendation's text drops the default to 0.5 "as a rare homozygous occurrence may be due to
    /// consanguinity". A VCF carries no pedigree, so the default is the lower value; it never makes
    /// PM3 fire where the higher one would not.
    #[serde(default)]
    pub pm3_non_consanguineous: bool,

    /// Variants exempted from BA1 per the ClinGen SVI updated recommendation
    /// (Ghosh et al. 2018, Hum Mutat). These are well-known high-AF variants
    /// whose pathogenicity is established despite exceeding the 5% AF threshold.
    /// Defaults to the original 9-variant list; users may add VCEP-specific
    /// entries via TOML.
    #[serde(default = "default_ba1_exceptions")]
    pub ba1_exceptions: Vec<Ba1Exception>,

    /// Minimum allele number (AN) at the site required for BA1 / BS1 to fire.
    /// When the AN drops below it, BA1/BS1 are marked NotEvaluated rather than
    /// firing on a noisy frequency estimate. Default 2000.
    ///
    /// Where the number comes from, which this comment used to get wrong: the
    /// BA1 recommendation (Ghosh et al. 2018) asks for an allele frequency
    /// above 5 % "in any general continental population dataset of at least
    /// 2,000 observed alleles", a condition on the size of the dataset. The
    /// ClinGen VCEP Review Committee's communication on gnomAD v4 (March 2024,
    /// and its two later versions) states no allele-number floor; it tells
    /// VCEPs to use the grpmax filtering allele frequency. Applying 2,000 to the
    /// allele number at the variant's own site, and to BS1 as well, is this
    /// project's decision and neither source states it. On the ClinVar 2-star+
    /// benchmark the floor bought nothing: switching it off adds 774
    /// same-direction calls and no opposite-direction call (manuscript/acmg,
    /// Section 3.4).
    #[serde(default = "default_min_an")]
    pub min_an_for_frequency_criteria: u64,

    /// Curated disease mechanism per gene, consulted by PVS1 when the gene has
    /// no entry in [`Self::gene_overrides`].
    ///
    /// Values are `"LOF"`, `"GOF"`, `"DOMINANT_NEGATIVE"` or `"LOF_and_GOF"`,
    /// matched case-insensitively. This is default data rather than user
    /// policy, which is why it is a separate map: a TOML that sets one
    /// `[gene_overrides.X]` block would otherwise silently replace the whole
    /// curated table. `gene_overrides` still wins per gene where both name the
    /// same one.
    #[serde(default = "default_gene_mechanisms")]
    pub gene_mechanisms: HashMap<String, String>,

    // ── Gene-specific overrides ──
    #[serde(default)]
    pub gene_overrides: HashMap<String, GeneOverride>,

    // ── Trio configuration ──
    /// Trio configuration for de novo and compound heterozygote analysis.
    #[serde(default)]
    pub trio: Option<TrioConfig>,
}

/// One entry on the BA1 exception list. A variant is exempt from BA1 when it
/// matches an entry, regardless of allele frequency.
///
/// Matching is by genomic coordinate first and HGVS second, and the order
/// matters. An HGVS `c.` token is only meaningful against the transcript it was
/// written for: Ghosh 2018 lists BTD `c.1330G>C` on NM_000060.4, and fastVEP
/// reports the same variant as `c.1270G>C` on ENST00000643237.3. The same
/// variant can also be spelled two valid ways - ACAD9's `c.-44_-41dupTAAG` is
/// fastVEP's `c.-45_-44insTAAG`. A coordinate has neither problem.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Ba1Exception {
    pub gene: String,
    /// HGVS c. notation, e.g. "c.845G>A".
    ///
    /// Compared case-insensitively, and against the part of the call's HGVS
    /// after the last `:` - the pipeline emits `ENST00000357618.10:c.845G>A`,
    /// so a whole-string comparison against a bare `c.` token never matches.
    pub hgvs_c: String,
    /// Optional human-readable reason - surfaced in the criterion `summary`.
    #[serde(default)]
    pub reason: Option<String>,
    /// Chromosome, without a `chr` prefix. Set together with the other three
    /// coordinate fields or not at all.
    #[serde(default)]
    pub chrom: Option<String>,
    /// 1-based VCF position on [`Self::assembly`].
    #[serde(default)]
    pub pos: Option<u64>,
    /// VCF-form reference allele.
    #[serde(default, rename = "ref")]
    pub ref_allele: Option<String>,
    /// VCF-form alternate allele.
    #[serde(default)]
    pub alt: Option<String>,
    /// Assembly the coordinate is on. Defaults to GRCh38; an entry on another
    /// build is matched by HGVS only, because comparing its position against a
    /// GRCh38 call would silently exempt the wrong variant.
    #[serde(default = "default_exception_assembly")]
    pub assembly: String,
    /// ClinVar variation ID, for provenance. Not used for matching - fastVEP's
    /// `clinvar.osa` does not carry the ID - but it is what makes an entry
    /// checkable against the source table.
    #[serde(default)]
    pub clinvar_id: Option<String>,
    /// Which frequency criteria this entry blocks. Defaults to `["BA1"]`,
    /// which is the scope Ghosh 2018 wrote for.
    ///
    /// BS1 and BS2 need the same treatment for a different class of allele, and
    /// the round-5 medical-genetics review is what named it: a hypomorphic
    /// variant whose mechanism *requires* a second, rarer allele in trans. GAA
    /// `c.-32-13T>G`, CFTR `c.1210-11T>G` and SPTA1 `c.4339-99C>T` are all
    /// common, all seen homozygous in unaffected people, and all pathogenic in
    /// trans with a null allele. Their frequency is not evidence against
    /// pathogenicity - it is what the disease model predicts - so BS1 must not
    /// read it, and homozygotes must not be read as tolerance by BS2. None of
    /// the three reaches 5 %, so a BA1-only list never touches them.
    #[serde(default = "default_exception_blocks")]
    pub blocks: Vec<String>,
}

fn default_exception_blocks() -> Vec<String> {
    vec!["BA1".to_string()]
}

fn default_exception_assembly() -> String {
    "GRCh38".to_string()
}

/// The part of an HGVS expression after the last `:`, which is the `c.` token
/// itself. Returns the whole string when there is no prefix.
fn hgvs_suffix(hgvs: &str) -> &str {
    hgvs.rsplit(':').next().unwrap_or(hgvs)
}

impl Ba1Exception {
    /// Whether this entry exempts the variant described by the arguments.
    ///
    /// `coordinates` is `(chrom, pos, ref, alt)` in VCF form on GRCh38, or
    /// `None` when the caller could not supply one.
    pub fn matches(
        &self,
        gene: Option<&str>,
        hgvs_c: Option<&str>,
        coordinates: Option<(&str, u64, &str, &str)>,
    ) -> bool {
        if let (
            Some((chrom, pos, ref_allele, alt)),
            Some(e_chrom),
            Some(e_pos),
            Some(e_ref),
            Some(e_alt),
        ) = (
            coordinates,
            self.chrom.as_deref(),
            self.pos,
            self.ref_allele.as_deref(),
            self.alt.as_deref(),
        ) {
            // The list has the chromosome, and a VCF can have its RefSeq accession, which says what
            // assembly the position is of. Asked last: the position rules out nearly every variant,
            // and this runs for each entry of the list and each transcript.
            let same_chromosome = || {
                let (chrom, assembly) =
                    fastvep_core::chromosome_of_accession(chrom).unwrap_or((chrom, "GRCh38"));
                assembly == "GRCh38"
                    && e_chrom
                        .trim_start_matches("chr")
                        .eq_ignore_ascii_case(chrom.trim_start_matches("chr"))
            };
            if e_pos == pos
                && self.assembly.eq_ignore_ascii_case("GRCh38")
                && e_ref.eq_ignore_ascii_case(ref_allele)
                && e_alt.eq_ignore_ascii_case(alt)
                && same_chromosome()
            {
                return true;
            }
        }
        match (gene, hgvs_c) {
            (Some(g), Some(h)) => {
                self.gene.eq_ignore_ascii_case(g)
                    && hgvs_suffix(&self.hgvs_c).eq_ignore_ascii_case(hgvs_suffix(h))
            }
            _ => false,
        }
    }

    /// Whether this entry covers the named criterion, e.g. `"BS1"`.
    pub fn blocks_criterion(&self, code: &str) -> bool {
        self.blocks.iter().any(|c| c.eq_ignore_ascii_case(code))
    }
}

/// Gene-specific overrides for ACMG-AMP criteria.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GeneOverride {
    /// Disease mechanism: `"LOF"`, `"GOF"`, `"DOMINANT_NEGATIVE"` or
    /// `"LOF_and_GOF"`, matched case-insensitively. Overrides the curated
    /// [`AcmgConfig::gene_mechanisms`] entry for this gene. A mechanism that
    /// excludes loss of function takes PVS1 to NotApplicable; see
    /// [`AcmgConfig::mechanism_gates_pvs1`].
    pub mechanism: Option<String>,
    /// Override the BA1 standalone-benign allele frequency threshold.
    ///
    /// Where a ClinGen VCEP has published a threshold for this gene it outranks the
    /// global default, which is measured across all genes and cannot know the
    /// disorder's prevalence, penetrance or allelic heterogeneity. Published
    /// thresholds run in both directions: ABCA4's is 0.163, three times looser than
    /// the 0.05 default, and CDKL5's is 8.3e-5, six hundred times tighter.
    pub ba1_af_threshold: Option<f64>,
    /// Override BS1 allele frequency threshold
    pub bs1_af_threshold: Option<f64>,
    /// Override PM2 allele frequency threshold
    pub pm2_af_threshold: Option<f64>,
    /// How well the phenotype of the trio's child fits the disease of this gene, before what
    /// [`TrioConfig::phenotype`] says of every gene. This is where "highly specific" belongs: a
    /// phenotype is that for one gene and not for all of them. One that fits also says to PS2 and PM6
    /// that the child has a disease of the gene, whatever ClinGen made of another
    /// ([`AcmgConfig::has_a_disease_of`]).
    pub phenotype: Option<PhenotypeFit>,
    /// Criteria to disable for this gene. `PM2` is PM2 at whatever strength it was given, and
    /// `PP3_Strong` or `PS2_Strong` the criterion at that one only, as in `strength_overrides`.
    #[serde(default)]
    pub disabled_criteria: Vec<String>,
    /// Criteria strength overrides (code -> new strength)
    #[serde(default)]
    pub strength_overrides: HashMap<String, EvidenceStrength>,
    /// Per-disorder thresholds for genes associated with multiple disorders
    /// (ClinGen guidance, January 2024), keyed by MONDO identifier.
    ///
    /// **Informational: the classifier does not read these blocks.** A gene
    /// whose established diseases have more than one mode of inheritance is
    /// classified against each (`AcmgResult::per_disorder`), and in each the
    /// criteria that branch on inheritance or on gene-disease validity read
    /// only that mode's diseases; but the thresholds are the gene-level ones
    /// above. The generated VCEP table writes the same thresholds under every
    /// disorder of a gene, so nothing in it tells one disorder's threshold from
    /// another's, and picking a disorder's block over the gene's would be a
    /// guess about which of them the panel meant for which mode.
    #[serde(default)]
    pub disorders: HashMap<String, DisorderOverride>,
}

/// Per-disorder override values within a multi-disorder gene.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DisorderOverride {
    /// Inheritance for this disorder ("AD", "AR", or "AD_AR").
    pub inheritance: Option<String>,
    /// Override BA1 AF threshold for this disorder.
    #[serde(default)]
    pub ba1_af_threshold: Option<f64>,
    /// Override BS1 AF threshold for this disorder.
    pub bs1_af_threshold: Option<f64>,
    /// Override PM2 AF threshold for this disorder.
    pub pm2_af_threshold: Option<f64>,
}

impl Default for AcmgConfig {
    fn default() -> Self {
        Self {
            ba1_af_threshold: 0.05,
            bs1_af_threshold: default_bs1(),
            pm2_af_threshold: 0.0001,
            pm2_ad_af_threshold: default_pm2_ad(),
            pm2_ar_af_threshold: 0.00007,
            pp3_revel_supporting: 0.644,
            pp3_revel_moderate: 0.773,
            pp3_revel_strong: 0.932,
            bp4_revel_supporting: 0.290,
            bp4_revel_moderate: 0.183,
            bp4_revel_strong: 0.016,
            bp4_revel_very_strong: 0.003,
            spliceai_pathogenic: 0.2,
            spliceai_benign: 0.1,
            phylop_conserved: 2.0,
            pli_lof_intolerant: 0.9,
            loeuf_lof_intolerant: 0.35,
            pp2_misz_threshold: 3.09,
            pm1_hotspot_window: 5,
            pm1_hotspot_min_pathogenic: 3,
            pm2_downgrade_to_supporting: true,
            pm2_absent_when_no_record: true,
            pm2_absence_flank: default_pm2_absence_flank(),
            bs2_ad_min_ac: 5,
            bs2_ad_prevalence_threshold: 3e-4,
            bs2_ar_min_hom: 2,
            bs2_hom_prevalence_threshold: 1e-3,
            homology_unreliable_genes: default_homology_unreliable_genes(),
            clinvar_low_penetrance_blocks_benign_frequency: true,
            gnomad_region_flags_block_frequency: true,
            use_filtering_af: true,
            use_point_system: true,
            require_gene_disease_validity: true,
            mechanism_gates_pvs1: true,
            pvs1_nmd_50nt_rule: false,
            gene_mechanisms: default_gene_mechanisms(),
            pp3_max_strength: None,
            exclude_self_from_clinvar_evidence: true,
            bp1_max_pathogenic_missense: 3,
            bp7_max_intron_offset: default_bp7_max_intron_offset(),
            pm1_max_benign_in_window: 0,
            use_pp5_bp6: false,
            ba1_exceptions: default_ba1_exceptions(),
            use_clinvar_stars_as_ps4_proxy: false,
            pm3_non_consanguineous: false,
            min_an_for_frequency_criteria: 2000,
            gene_overrides: HashMap::new(),
            trio: None,
        }
    }
}

impl AcmgConfig {
    /// Make these samples the trio. What the configuration says of how a trio is read stays; the
    /// samples it names do not, because a mother that only it names is not known to be the mother of
    /// this proband.
    pub fn name_trio(&mut self, proband: String, mother: Option<String>, father: Option<String>) {
        let trio = self
            .trio
            .get_or_insert_with(|| TrioConfig::new(proband.clone(), None, None));
        trio.proband = Some(proband);
        trio.mother = mother;
        trio.father = father;
    }

    /// The trio, if its proband is named. A file that only says how one is read makes none.
    pub fn named_trio(&self) -> Option<&TrioConfig> {
        self.trio.as_ref().filter(|trio| trio.proband.is_some())
    }

    /// Load configuration from a TOML file.
    pub fn from_toml_file(path: &str) -> anyhow::Result<Self> {
        let content = std::fs::read_to_string(path)?;
        let config: Self = toml::from_str(&content)?;
        config.validate()?;
        Ok(config)
    }

    /// Reject a value that would change what a criterion means without anyone
    /// being told.
    ///
    /// BS2's two prevalence thresholds read `0` as "off". A negative threshold is not a
    /// smaller one: the test `bar <= 0` reads it as off as well, so a typo
    /// (`-3e-4`) fires BS2 on the carrier floor alone, the less cautious
    /// direction, and a NaN fails every comparison and silently never fires.
    pub fn validate(&self) -> anyhow::Result<()> {
        for (name, value) in [
            (
                "bs2_ad_prevalence_threshold",
                self.bs2_ad_prevalence_threshold,
            ),
            (
                "bs2_hom_prevalence_threshold",
                self.bs2_hom_prevalence_threshold,
            ),
        ] {
            anyhow::ensure!(
                value.is_finite() && value >= 0.0,
                "{name} must be a finite number that is not negative (0 switches the bar off), got {value}"
            );
        }
        // Parents of nobody would be a run without a trio, and nothing de novo in it.
        if let Some(trio) = self.trio.as_ref().filter(|trio| trio.proband.is_none()) {
            anyhow::ensure!(
                trio.mother.is_none() && trio.father.is_none(),
                "[trio] names a mother or a father and no proband"
            );
        }
        Ok(())
    }

    /// Check if a criterion is disabled for a given gene.
    ///
    /// By its full code or by its base code, as [`Self::criterion_strength_override`] matches. A
    /// criterion carries its strength in its code whenever that is not the one Richards 2015 gave it,
    /// which for PM2 is so by default: `disabled_criteria = ["PM2"]` was compared with `PM2_Supporting`
    /// and disabled nothing.
    pub fn is_criterion_disabled(&self, gene: &str, criterion_code: &str) -> bool {
        let base = crate::criteria::base_code(criterion_code);
        self.gene_overrides.get(gene).is_some_and(|o| {
            let mut disabled = o.disabled_criteria.iter();
            disabled.any(|c| c == criterion_code || c == base)
        })
    }

    /// How well the phenotype of the trio's child fits the disease of `gene`: what the
    /// configuration says for the gene, or else for every gene, or `None` where it says neither.
    pub fn phenotype_fit(&self, gene: Option<&str>) -> Option<PhenotypeFit> {
        let of_the_gene = gene.and_then(|gene| self.gene_overrides.get(gene)?.phenotype);
        of_the_gene.or_else(|| self.trio.as_ref()?.phenotype)
    }

    /// Whether the configuration says that the patient has a disease of `gene`, which is what a
    /// phenotype that fits it, given for this gene and not for all of them, says.
    pub fn has_a_disease_of(&self, gene: &str) -> bool {
        let stated = self
            .gene_overrides
            .get(gene)
            .and_then(|over| over.phenotype);
        stated.is_some_and(|fit| fit != PhenotypeFit::NotConsistent)
    }

    /// The strength this gene's override assigns to a criterion, if any.
    ///
    /// Matched against the full code first and the base code second, so a
    /// specification that caps every PP3 for its gene writes `PP3` and one
    /// that means only the elevated form writes `PP3_Strong`. The base code is
    /// everything before the first `_`, which is how graded codes are built
    /// (`PP3_Moderate`, `PVS1_Strong`, `PS1_Supporting`).
    pub fn criterion_strength_override(
        &self,
        gene: Option<&str>,
        criterion_code: &str,
    ) -> Option<EvidenceStrength> {
        let overrides = &self.gene_overrides.get(gene?)?.strength_overrides;
        let base = crate::criteria::base_code(criterion_code);
        overrides
            .get(criterion_code)
            .or_else(|| overrides.get(base))
            .copied()
    }

    /// The disease mechanism to use for a gene: an explicit
    /// [`GeneOverride::mechanism`] if the user set one, otherwise the curated
    /// [`Self::gene_mechanisms`] entry, otherwise `None` for "not curated".
    pub fn effective_mechanism(&self, gene: Option<&str>) -> Option<&str> {
        let gene = gene?;
        self.gene_overrides
            .get(gene)
            .and_then(|o| o.mechanism.as_deref())
            .or_else(|| self.gene_mechanisms.get(gene).map(String::as_str))
    }

    /// True when the gene's population frequencies are unreliable because of
    /// paralogue / pseudogene / segmental-duplication mismapping.
    pub fn is_homology_unreliable(&self, gene: Option<&str>) -> bool {
        match gene {
            Some(g) => self
                .homology_unreliable_genes
                .iter()
                .any(|h| h.eq_ignore_ascii_case(g)),
            None => false,
        }
    }

    /// The curated exception, if any, that forbids the named frequency
    /// criterion from firing on this variant.
    ///
    /// `coordinates` is `(chrom, pos, ref, alt)` in VCF form on GRCh38.
    pub fn frequency_exception(
        &self,
        code: &str,
        gene: Option<&str>,
        hgvs_c: Option<&str>,
        coordinates: Option<(&str, u64, &str, &str)>,
    ) -> Option<&Ba1Exception> {
        self.ba1_exceptions
            .iter()
            .find(|e| e.blocks_criterion(code) && e.matches(gene, hgvs_c, coordinates))
    }

    /// Get effective BA1 threshold for a gene (gene-specific or default).
    pub fn effective_ba1_threshold(&self, gene: Option<&str>) -> f64 {
        gene.and_then(|g| self.gene_overrides.get(g).and_then(|o| o.ba1_af_threshold))
            .unwrap_or(self.ba1_af_threshold)
    }

    /// Get effective BS1 threshold for a gene (gene-specific or default).
    pub fn effective_bs1_threshold(&self, gene: Option<&str>) -> f64 {
        gene.and_then(|g| self.gene_overrides.get(g).and_then(|o| o.bs1_af_threshold))
            .unwrap_or(self.bs1_af_threshold)
    }
}

// Default value functions for serde
fn default_ba1() -> f64 {
    0.05
}
fn default_bs1() -> f64 {
    0.005
}
fn default_pm2() -> f64 {
    0.0001
}
fn default_pm2_ad() -> f64 {
    0.00004
}
fn default_pm2_ar() -> f64 {
    0.00007
}
fn default_bs2_ad_min_ac() -> u64 {
    5
}
fn default_bs2_ar_min_hom() -> u64 {
    2
}
fn default_bs2_prevalence() -> f64 {
    1e-3
}
fn default_bs2_ad_prevalence() -> f64 {
    3e-4
}
fn default_bp1_max_pathogenic_missense() -> u32 {
    3
}
fn default_bp7_max_intron_offset() -> u64 {
    300
}

/// Genes whose gnomAD frequencies are unreliable because of paralogue,
/// pseudogene or segmental-duplication mismapping (Mandelker et al. 2016,
/// PMID 27228465, "Navigating highly homologous genes in a molecular
/// diagnostic setting"). The reviewer flagged CYP21A2 and STRC directly in
/// the round-2 review and cited this reference; HBA1/HBA2 rows in the same
/// file have the same problem. Users may replace the list via TOML.
fn default_homology_unreliable_genes() -> Vec<String> {
    [
        // Reviewer-flagged in the round-2 discordance review.
        "CYP21A2", "STRC", "HBA1", "HBA2",
        // Canonical members of the Mandelker 2016 set that also appear in
        // clinical panels and carry a pseudogene or near-identical paralogue.
        "SMN1", "SMN2", "PMS2", "NEB", "OTOA", "GBA", "IKBKG", "CFC1", "NCF1", "TTN", "CYP11B1",
        "CYP11B2", "HBB", "HBD", "SBDS", "FCGR3A", "FCGR3B", "CR1", "C4A", "C4B", "TUBB8", "MOCS1",
        "OPN1LW", "OPN1MW", "GTF2I",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect()
}
/// Curated disease mechanisms, for the PVS1 question "is loss of function a
/// known mechanism for this gene?" (Abou Tayoun 2018).
///
/// Deliberately small. Every entry is a gene where the mechanism is settled
/// enough that a ClinGen VCEP specification, or an approved therapy built on
/// it, depends on the distinction. Genes whose mechanism is merely unstudied
/// are absent, and absence never blocks PVS1.
///
/// The `LOF_and_GOF` entries do not block PVS1, which is what a GOF entry
/// does, and they are listed because each is a gene someone will reasonably
/// propose adding as GOF. Recording why they are not is cheaper than
/// re-litigating them. They are not inert, though: the string contains "LOF",
/// so `is_lof_intolerant_gene` takes it as a curated loss-of-function mechanism
/// and licenses PVS1 for the gene even where constraint and ClinGen do not. In
/// the ClinVar 2-star+ benchmark each of the five is already licensed by gnomAD
/// constraint or a ClinGen curation, so the entry changes no call there.
fn default_gene_mechanisms() -> HashMap<String, String> {
    [
        // ── Gain of function: a null allele is not the disease mechanism ──
        // LoF lowers LDL and is protective; it is the mechanism of the
        // PCSK9-inhibitor drug class. Flagged in the round-2 review.
        ("PCSK9", "GOF"),
        // Constitutive MDA5 signalling → Aicardi-Goutières 7 / Singleton-Merten.
        ("IFIH1", "GOF"),
        // Recurrent de novo missense (p.Arg87) → DEE65 by altered function.
        ("CYFIP2", "GOF"),
        // Cardiac conduction disease with dilated cardiomyopathy.
        ("TNNI3K", "GOF"),
        // Inflammasome activation → cryopyrin-associated periodic syndromes.
        ("NLRP3", "GOF"),
        // ALS by toxic gain of function; heterozygous null carriers are healthy.
        ("SOD1", "GOF"),
        // Prion disease by misfolding; heterozygous nulls are healthy.
        ("PRNP", "GOF"),
        // RASopathies: activating missense in the RAS-MAPK cascade. The ClinGen
        // RASopathy VCEP does not apply PVS1 to these genes.
        ("HRAS", "GOF"),
        ("KRAS", "GOF"),
        ("NRAS", "GOF"),
        ("BRAF", "GOF"),
        ("RAF1", "GOF"),
        ("MAP2K1", "GOF"),
        ("MAP2K2", "GOF"),
        ("SOS1", "GOF"),
        ("RIT1", "GOF"),
        ("SHOC2", "GOF"),
        ("PTPN11", "GOF"),
        // Primary open-angle glaucoma is caused by mutant myocilin misfolding
        // and accumulating; whole-gene deletions and null alleles do not cause
        // it. Surfaced by run v11 as a truncating variant ClinVar calls benign
        // that had collected full PVS1.
        ("MYOC", "GOF"),
        // SCA17 is a CAG/polyglutamine expansion - a gain of function in the
        // repeat, not loss of the protein. Same run, same shape.
        ("TBP", "GOF"),
        // ── Dominant negative: also not loss of function ──
        // ClinGen MYH7 specification (Kelly 2018): PVS1 is not applicable,
        // truncating variants are not established as causing HCM.
        ("MYH7", "DOMINANT_NEGATIVE"),
        // ── Both mechanisms: PVS1 still applies, listed for the record ──
        // Malignant hyperthermia is GoF; the congenital myopathies include
        // recessive LoF.
        ("RYR1", "LOF_and_GOF"),
        // Brugada is LoF, LQT3 is GoF.
        ("SCN5A", "LOF_and_GOF"),
        // LQT1 is LoF, short-QT/atrial fibrillation is GoF.
        ("KCNQ1", "LOF_and_GOF"),
        // McCune-Albright is GoF, pseudohypoparathyroidism is LoF.
        ("GNAS", "LOF_and_GOF"),
        // The achondroplasia group is GoF, CATSHL syndrome is LoF.
        ("FGFR3", "LOF_and_GOF"),
    ]
    .iter()
    .map(|(g, m)| (g.to_string(), m.to_string()))
    .collect()
}

fn default_pp3_supporting() -> f64 {
    0.644
}
fn default_pp3_moderate() -> f64 {
    0.773
}
fn default_pp3_strong() -> f64 {
    0.932
}
fn default_bp4_supporting() -> f64 {
    0.290
}
fn default_bp4_moderate() -> f64 {
    0.183
}
fn default_bp4_strong() -> f64 {
    0.016
}
fn default_bp4_very_strong() -> f64 {
    0.003
}
fn default_spliceai_pathogenic() -> f64 {
    0.2
}
fn default_spliceai_benign() -> f64 {
    0.1
}
fn default_phylop() -> f64 {
    2.0
}
fn default_pli() -> f64 {
    0.9
}
fn default_loeuf() -> f64 {
    0.35
}
fn default_misz() -> f64 {
    3.09
}
fn default_pm1_window() -> u64 {
    5
}
fn default_pm1_threshold() -> u32 {
    3
}
fn default_pm2_absence_flank() -> u64 {
    50
}
fn default_true() -> bool {
    true
}
fn default_min_an() -> u64 {
    2000
}

/// Default BA1 exception list (Ghosh et al. 2018, Hum Mutat — 9 variants).
/// The ClinGen SVI BA1 exception list (Ghosh 2018, PMID 30311383, Table 1).
///
/// Nine variants that sit above 5 % in at least one population and must not be
/// called standalone-benign on that basis. Some are outright pathogenic (HFE
/// C282Y, GJB2 p.Val37Ile, BTD p.Asp444His); the rest are common in one
/// ancestry group for reasons that have nothing to do with being harmless.
///
/// Coordinates are GRCh38, lifted from the GRCh37 positions in the paper's
/// Table 1 via the ClinVar variation IDs it also lists, which are carried here
/// so any entry can be checked against the source. Matching prefers the
/// coordinate precisely because two of these nine cannot be matched on their
/// published HGVS: BTD's `c.1330G>C` is NM_000060.4 numbering and fastVEP
/// reports `c.1270G>C` on the Ensembl canonical transcript, and ACAD9's
/// `c.-44_-41dupTAAG` is the same variant fastVEP spells `c.-45_-44insTAAG`.
fn default_ba1_exceptions() -> Vec<Ba1Exception> {
    let mk = |gene: &str,
              hgvs: &str,
              clinvar_id: &str,
              chrom: &str,
              pos: u64,
              r: &str,
              a: &str,
              reason: &str| {
        Ba1Exception {
            gene: gene.to_string(),
            hgvs_c: hgvs.to_string(),
            reason: Some(reason.to_string()),
            chrom: Some(chrom.to_string()),
            pos: Some(pos),
            ref_allele: Some(r.to_string()),
            alt: Some(a.to_string()),
            assembly: default_exception_assembly(),
            clinvar_id: Some(clinvar_id.to_string()),
            blocks: default_exception_blocks(),
        }
    };
    let hypomorph =
        |gene: &str, hgvs: &str, chrom: &str, pos: u64, r: &str, a: &str, reason: &str| {
            Ba1Exception {
                blocks: vec!["BA1".into(), "BS1".into(), "BS2".into()],
                // No ClinVar variation ID: these entries are curated from the
                // mechanism, not lifted from a published table, so there is no
                // source row to point at.
                clinvar_id: None,
                ..mk(gene, hgvs, "", chrom, pos, r, a, reason)
            }
        };
    let mut entries = vec![
        mk("ACAD9", "c.-44_-41dupTAAG", "1018", "3", 128_879_647, "C", "CTAAG",
           "Ghosh 2018 BA1 exception (VUS); 12.6 % in African/African American"),
        mk("GJB2", "c.109G>A", "17023", "13", 20_189_473, "C", "T",
           "Ghosh 2018 BA1 exception (Pathogenic, p.Val37Ile); 7.2 % in East Asian, autosomal recessive deafness"),
        mk("HFE", "c.187C>G", "10", "6", 26_090_951, "C", "G",
           "Ghosh 2018 BA1 exception (Pathogenic, p.His63Asp); 13.7 % in non-Finnish European, hereditary hemochromatosis"),
        mk("HFE", "c.845G>A", "9", "6", 26_092_913, "G", "A",
           "Ghosh 2018 BA1 exception (Pathogenic, p.Cys282Tyr); 5.1 % in non-Finnish European, hereditary hemochromatosis"),
        mk("MEFV", "c.1105C>T", "2551", "16", 3_249_586, "G", "A",
           "Ghosh 2018 BA1 exception (VUS, p.Pro369Ser); 7.2 % in East Asian, familial Mediterranean fever"),
        mk("MEFV", "c.1223G>A", "2552", "16", 3_249_468, "C", "T",
           "Ghosh 2018 BA1 exception (VUS, p.Arg408Gln); 5.4 % in East Asian, familial Mediterranean fever"),
        mk("PIBF1", "c.1214G>A", "217689", "13", 72_835_359, "G", "A",
           "Ghosh 2018 BA1 exception (VUS, p.Arg405Gln); 9.9 % in Latino, Joubert syndrome"),
        mk("ACADS", "c.511C>T", "3830", "12", 120_737_875, "C", "T",
           "Ghosh 2018 BA1 exception (VUS, p.Arg171Trp); 6.6 % in Finnish only, SCAD deficiency"),
        mk("BTD", "c.1330G>C", "1900", "3", 15_645_186, "G", "C",
           "Ghosh 2018 BA1 exception (Pathogenic, p.Asp444His); 5.4 % in Finnish only, biotinidase deficiency"),
    ];

    // Hypomorphic alleles, raised by the round-5 medical-genetics review. Each
    // is common, each is seen homozygous in unaffected people, and each causes
    // disease only in trans with a null allele on the other chromosome - so
    // neither its frequency (BS1) nor its homozygotes (BS2) are evidence
    // against pathogenicity. All three sit well under 5 %, which is why the
    // BA1-only Ghosh list does not reach them.
    entries.extend([
        hypomorph("GAA", "c.-32-13T>G", "17", 80_104_542, "T", "G",
            "leaky splice allele of late-onset Pompe disease, pathogenic in trans with a null GAA allele; ClinVar expert-panel Pathogenic at gnomAD AF 5.4e-3 with 23 homozygotes"),
        hypomorph("CFTR", "c.1210-11T>G", "7", 117_548_630, "T", "G",
            "the 5T poly-pyrimidine tract allele; reduced exon 10 inclusion causes CBAVD or CF in trans with a CF-causing variant, and is tolerated homozygous; gnomAD AF 9.8e-3 with 27 homozygotes"),
        hypomorph("SPTA1", "c.4339-99C>T", "1", 158_643_524, "G", "A",
            "the alpha-LELY allele; reduces alpha-spectrin output and causes elliptocytosis only in trans with an SPTA1 mutation, benign homozygous; gnomAD AF 6.6e-3 with 40 homozygotes"),
    ]);

    // Common alleles raised by the round-6 medical-genetics review. Each is on
    // the list because the reviewer named it, and its reason says so: the
    // clinical statement is the reviewer's, quoted, and the frequencies are the
    // values in the gnomAD v4 annotation database the benchmark runs against.
    // No PMID came with any of them, so none is cited, and no mechanism is
    // asserted here that the review did not state. Two G6PD alleles are not a
    // ruling on the gene: the reviewer's "G6PD variants are common" suggests
    // that every G6PD variant is exempt, but only these two were put forward.
    // The same shape as a hypomorphic allele - no ClinVar id, BA1, BS1 and BS2
    // blocked - named for where the entry came from and not for a mechanism.
    let reviewer_named = hypomorph;
    entries.extend([
        reviewer_named("G6PD", "c.563C>T", "X", 154_534_419, "G", "A",
            "p.Ser188Phe. Round-6 reviewer: 'Mediterranean deficiency variant; G6PD variants are common;exceptions to Benign population criteria'. ClinVar Pathogenic/Likely pathogenic (2 stars); gnomAD v4 AF 1.5e-3, population-maximum AF 4.4e-2, 21 homozygotes"),
        reviewer_named("G6PD", "c.202G>A", "X", 154_536_002, "C", "T",
            "p.Val68Met. Round-6 reviewer: 'G6PD variants are common;exceptions to Benign population criteria'. ClinVar Pathogenic/Likely pathogenic (2 stars); gnomAD v4 AF 3.7e-3, population-maximum AF 0.131, 173 homozygotes"),
        reviewer_named("SERPINC1", "c.439A>G", "1", 173_911_984, "T", "C",
            "p.Thr147Ala. Round-6 reviewer: 'founder variant in the African population; exceptions to Benign population criteria'. ClinVar Likely pathogenic (3 stars, expert panel); gnomAD v4 population-maximum AF 7.0e-3"),
    ]);
    entries
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_default_config() {
        let cfg = AcmgConfig::default();
        assert!((cfg.ba1_af_threshold - 0.05).abs() < 1e-10);
        assert!(cfg.pm2_downgrade_to_supporting);
        assert!(!cfg.use_pp5_bp6);
    }

    /// The command line names the samples, and the file can say how they are read.
    #[test]
    fn naming_the_trio_keeps_the_settings_of_the_file_and_not_its_samples() {
        let file = "[trio]\nproband = \"A\"\nmother = \"B\"\nfather = \"C\"\nmin_depth = 5\n\
                    parentage_confirmed = false\n";
        let mut cfg: AcmgConfig = toml::from_str(file).unwrap();
        cfg.name_trio("X".into(), Some("Y".into()), None);
        let trio = cfg.trio.unwrap();
        assert_eq!(
            (trio.proband.as_deref(), trio.mother.as_deref(), trio.father),
            (Some("X"), Some("Y"), None)
        );
        assert_eq!(
            (trio.min_depth, trio.min_gq, trio.parentage_confirmed),
            (5, 20, false)
        );

        let mut cfg = AcmgConfig::default();
        cfg.name_trio("X".into(), None, None);
        let trio = cfg.trio.unwrap();
        assert_eq!(
            (trio.min_depth, trio.min_gq, trio.parentage_confirmed),
            (10, 20, true)
        );
    }

    /// How a trio is read can be said without naming one: the command line names the samples. It used
    /// to be a file that could not be read, "missing field `proband`", beside a `--proband`.
    #[test]
    fn a_file_can_say_how_a_trio_is_read_and_name_none() {
        let file = "[trio]\nparentage_confirmed = false\nphenotype = \"high_heterogeneity\"\n";
        let mut cfg: AcmgConfig = toml::from_str(file).unwrap();
        cfg.validate().unwrap();
        assert!(cfg.named_trio().is_none());
        cfg.name_trio("X".into(), Some("Y".into()), Some("Z".into()));
        let trio = cfg.named_trio().unwrap();
        assert_eq!(
            (trio.parentage_confirmed, trio.phenotype),
            (false, Some(PhenotypeFit::HighHeterogeneity))
        );

        let parents_alone: AcmgConfig = toml::from_str("[trio]\nmother = \"Y\"\n").unwrap();
        let error = parents_alone.validate().unwrap_err().to_string();
        assert!(error.contains("no proband"), "{error}");

        // An empty name is one that no VCF has, and the command line can still give another.
        let empty = "[trio]\nproband = \"\"\nmother = \"Y\"\n";
        let mut cfg: AcmgConfig = toml::from_str(empty).unwrap();
        cfg.validate().unwrap();
        assert!(cfg.named_trio().is_some());
        cfg.name_trio("X".into(), None, None);
        assert_eq!(cfg.named_trio().unwrap().proband.as_deref(), Some("X"));
    }

    /// Every spelling of a phenotype, and that another one is refused and not taken for the default.
    #[test]
    fn a_phenotype_is_one_of_four_words() {
        let parsed = |word: &str| {
            let toml = format!("[gene_overrides.SCN1A]\nphenotype = \"{word}\"\n");
            let config = toml::from_str::<AcmgConfig>(&toml).ok()?;
            config.phenotype_fit(Some("SCN1A"))
        };
        for (word, fit) in [
            ("highly_specific", PhenotypeFit::HighlySpecific),
            ("consistent", PhenotypeFit::Consistent),
            ("high_heterogeneity", PhenotypeFit::HighHeterogeneity),
            ("not_consistent", PhenotypeFit::NotConsistent),
        ] {
            assert_eq!(parsed(word), Some(fit));
        }
        for word in ["specific", "HighlySpecific", "highly specific", ""] {
            assert_eq!(parsed(word), None, "{word}");
        }
    }

    /// A criterion is disabled by its name, whatever the strength in its code. By default PM2 is
    /// `PM2_Supporting` in the output, and the documented `disabled_criteria = ["PM2"]` left it there.
    #[test]
    fn a_criterion_is_disabled_at_every_strength_by_its_name_and_at_one_by_its_code() {
        let mut config = AcmgConfig::default();
        let disabled = ["PM2", "PP3_Strong", "PVS1"].map(str::to_string);
        config.gene_overrides.insert(
            "MYH7".into(),
            GeneOverride {
                disabled_criteria: disabled.into(),
                ..Default::default()
            },
        );
        for (code, is_disabled) in [
            ("PM2_Supporting", true),
            ("PM2", true),
            ("PVS1_Strong", true),
            ("PP3_Strong", true),
            ("PP3_Moderate", false),
            ("PP3", false),
            ("PM5", false),
        ] {
            assert_eq!(
                config.is_criterion_disabled("MYH7", code),
                is_disabled,
                "{code}"
            );
            assert!(!config.is_criterion_disabled("ANOTHER", code), "{code}");
        }
    }

    /// C282Y of HFE by its position alone, as a gene symbol and an HGVS expression that do not match
    /// the list leave it.
    #[test]
    fn test_an_exempt_position_is_of_one_chromosome_of_grch38() {
        let config = AcmgConfig::default();
        let exempt = |chrom: &str| {
            let variant = (chrom, 26_092_913, "G", "A");
            let found = config.frequency_exception("BA1", None, None, Some(variant));
            found.is_some()
        };
        for name in ["6", "chr6", "NC_000006.12"] {
            assert!(exempt(name), "{name}");
        }
        for other in ["7", "chr16", "NC_000007.14", "NC_000006.11"] {
            assert!(!exempt(other), "{other}");
        }
    }

    /// Every knob has two defaults: the `Default` impl, and the serde function a
    /// key missing from a TOML file falls back on. Nothing else makes them agree,
    /// and a lab that omits `bs2_ad_prevalence_threshold` would otherwise get a
    /// different threshold from the one the docs and the benchmark quote.
    #[test]
    fn test_an_empty_toml_is_the_default_config() {
        let from_empty: AcmgConfig = toml::from_str("").unwrap();
        assert_eq!(
            serde_json::to_value(&from_empty).unwrap(),
            serde_json::to_value(AcmgConfig::default()).unwrap()
        );
    }

    #[test]
    fn test_a_bs2_bar_that_is_negative_or_not_a_number_is_rejected() {
        assert!(AcmgConfig::default().validate().is_ok());
        for bar in [0.0, 1e-3, 3e-4] {
            let cfg = AcmgConfig {
                bs2_ad_prevalence_threshold: bar,
                bs2_hom_prevalence_threshold: bar,
                ..Default::default()
            };
            assert!(cfg.validate().is_ok(), "{bar}");
        }
        for bad in [-3e-4, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let ad = AcmgConfig {
                bs2_ad_prevalence_threshold: bad,
                ..Default::default()
            };
            let err = ad.validate().unwrap_err().to_string();
            assert!(err.contains("bs2_ad_prevalence_threshold"), "{err}");
            let hom = AcmgConfig {
                bs2_hom_prevalence_threshold: bad,
                ..Default::default()
            };
            let err = hom.validate().unwrap_err().to_string();
            assert!(err.contains("bs2_hom_prevalence_threshold"), "{err}");
        }
    }

    /// The path a user takes: a typo in the file is an error at load, naming the
    /// key, and not a BS2 that fires on the floor alone.
    #[test]
    fn test_a_negative_bs2_bar_in_a_toml_file_fails_to_load() {
        let dir = std::env::temp_dir().join(format!("fastvep-acmg-config-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("negative_bar.toml");
        std::fs::write(&path, "bs2_ad_prevalence_threshold = -3e-4\n").unwrap();
        let err = AcmgConfig::from_toml_file(path.to_str().unwrap())
            .unwrap_err()
            .to_string();
        assert!(err.contains("bs2_ad_prevalence_threshold"), "{err}");
        std::fs::write(&path, "bs2_ad_prevalence_threshold = 0\n").unwrap();
        let cfg = AcmgConfig::from_toml_file(path.to_str().unwrap()).unwrap();
        assert_eq!(cfg.bs2_ad_prevalence_threshold, 0.0);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn test_gene_override() {
        let mut cfg = AcmgConfig::default();
        cfg.gene_overrides.insert(
            "BRCA1".to_string(),
            GeneOverride {
                mechanism: Some("LOF".to_string()),
                bs1_af_threshold: Some(0.001),
                ..Default::default()
            },
        );
        assert_eq!(cfg.effective_bs1_threshold(Some("BRCA1")), 0.001);
        // Genes without an override fall back to the measured default.
        assert_eq!(cfg.effective_bs1_threshold(Some("TP53")), 0.005);
        assert_eq!(cfg.effective_bs1_threshold(None), 0.005);
    }

    #[test]
    fn test_vcep_frequency_bars_load_from_toml_in_both_directions() {
        // Both real, both from the ClinGen CSpec Registry: ABCA4's published
        // BA1 is three times *looser* than fastVEP's global default and CDKL5's
        // is six hundred times tighter. A per-gene BA1 has to express both, and
        // an unknown key here would be silently dropped by serde - which is why
        // this asserts the values took effect rather than that the file parsed.
        let toml = r#"
[gene_overrides.ABCA4]
ba1_af_threshold = 0.163
bs1_af_threshold = 0.0163
pm2_af_threshold = 0.0001

[gene_overrides.CDKL5]
ba1_af_threshold = 8.3e-5
"#;
        let cfg: AcmgConfig = toml::from_str(toml).expect("VCEP threshold TOML must parse");
        assert_eq!(cfg.effective_ba1_threshold(Some("ABCA4")), 0.163);
        assert_eq!(cfg.effective_bs1_threshold(Some("ABCA4")), 0.0163);
        assert_eq!(cfg.effective_ba1_threshold(Some("CDKL5")), 8.3e-5);
        // CDKL5 sets no BS1, so it keeps the global threshold rather than inheriting
        // its own BA1.
        assert_eq!(cfg.effective_bs1_threshold(Some("CDKL5")), 0.005);
        assert_eq!(cfg.effective_ba1_threshold(Some("TP53")), 0.05);
    }

    #[test]
    fn test_a_misspelled_key_is_an_error_not_a_shrug() {
        // The whole point of a config file is departing from the defaults. A
        // user who misspells a key and gets the defaults back has been told
        // nothing, and this classifier has already included three criteria that
        // never fired for want of exactly that signal.
        for toml in [
            "bs1_af_thresold = 0.001",                      // transposed letters
            "[gene_overrides.BRCA1]\nba1_threshold = 0.01", // wrong field name
            "[[ba1_exceptions]]\ngene = \"HFE\"\nhgvs_c = \"c.845G>A\"\nblock = [\"BS1\"]",
            "[trio]\nproband = \"P\"\nmin_dpeth = 20",
        ] {
            let parsed = toml::from_str::<AcmgConfig>(toml);
            assert!(
                parsed.is_err(),
                "expected a rejection, got a silent default: {}",
                toml
            );
        }
    }

    #[test]
    fn test_the_shipped_vcep_threshold_table_parses() {
        // The generated table is the artefact this whole path exists for, and
        // a TOML that no longer deserializes would otherwise only be noticed at
        // a user's command line.
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../analysis/acmg_benchmark/data/vcep_thresholds.toml"
        );
        let Ok(text) = std::fs::read_to_string(path) else {
            // Not present in a packaged crate; nothing to check.
            return;
        };
        let cfg: AcmgConfig =
            toml::from_str(&text).expect("generated VCEP threshold table must parse");
        assert!(
            cfg.gene_overrides.len() > 50,
            "expected the full table, got {} genes",
            cfg.gene_overrides.len()
        );
        for (gene, over) in &cfg.gene_overrides {
            for (label, value) in [
                ("BA1", over.ba1_af_threshold),
                ("BS1", over.bs1_af_threshold),
                ("PM2", over.pm2_af_threshold),
            ] {
                if let Some(v) = value {
                    assert!(
                        (0.0..=0.5).contains(&v),
                        "{gene} {label} = {v} is not an allele frequency"
                    );
                }
            }
            if let (Some(ba1), Some(bs1)) = (over.ba1_af_threshold, over.bs1_af_threshold) {
                assert!(ba1 >= bs1, "{gene}: BA1 {ba1} below BS1 {bs1}");
            }
            if let (Some(bs1), Some(pm2)) = (over.bs1_af_threshold, over.pm2_af_threshold) {
                assert!(bs1 >= pm2, "{gene}: BS1 {bs1} below PM2 {pm2}");
            }
        }
    }

    #[test]
    fn test_curated_mechanisms_ship_by_default() {
        let cfg = AcmgConfig::default();
        assert_eq!(cfg.effective_mechanism(Some("PCSK9")), Some("GOF"));
        assert_eq!(
            cfg.effective_mechanism(Some("MYH7")),
            Some("DOMINANT_NEGATIVE")
        );
        assert_eq!(cfg.effective_mechanism(Some("RYR1")), Some("LOF_and_GOF"));
        assert_eq!(cfg.effective_mechanism(Some("BRCA1")), None);
        assert_eq!(cfg.effective_mechanism(None), None);
        assert!(cfg.require_gene_disease_validity);
        assert!(cfg.mechanism_gates_pvs1);
    }

    #[test]
    fn test_gene_overrides_mechanism_wins_over_the_curated_table() {
        let cfg: AcmgConfig =
            toml::from_str("[gene_overrides.PCSK9]\nmechanism = \"LOF\"\n").unwrap();
        assert_eq!(cfg.effective_mechanism(Some("PCSK9")), Some("LOF"));
        // ... and the rest of the default table survives that override.
        assert_eq!(
            cfg.effective_mechanism(Some("MYH7")),
            Some("DOMINANT_NEGATIVE")
        );
    }

    #[test]
    fn test_gene_mechanisms_table_can_be_replaced_wholesale() {
        // Documented behaviour in ACMG.md: naming the table in TOML replaces
        // it, exactly as `homology_unreliable_genes` and `ba1_exceptions` do.
        let cfg: AcmgConfig = toml::from_str("[gene_mechanisms]\nMYGENE = \"GOF\"\n").unwrap();
        assert_eq!(cfg.effective_mechanism(Some("MYGENE")), Some("GOF"));
        assert_eq!(cfg.effective_mechanism(Some("PCSK9")), None);
    }

    #[test]
    fn test_toml_deserialization() {
        let toml_str = r#"
ba1_af_threshold = 0.05
bs1_af_threshold = 0.005
pm2_af_threshold = 0.00005

[gene_overrides.BRCA1]
mechanism = "LOF"
bs1_af_threshold = 0.001
disabled_criteria = ["BP1"]
"#;
        let cfg: AcmgConfig = toml::from_str(toml_str).unwrap();
        assert!((cfg.bs1_af_threshold - 0.005).abs() < 1e-10);
        assert!(cfg.is_criterion_disabled("BRCA1", "BP1"));
        assert!(!cfg.is_criterion_disabled("BRCA1", "PM2"));
    }
}
