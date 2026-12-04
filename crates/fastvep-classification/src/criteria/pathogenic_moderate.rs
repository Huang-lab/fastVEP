use fastvep_core::Consequence;

use crate::config::AcmgConfig;
use crate::sa_extract::ClassificationInput;
use crate::types::{EvidenceCriterion, EvidenceDirection, EvidenceStrength};

/// Evaluate all pathogenic moderate criteria: PM1, PM2, PM3, PM4, PM5, PM6.
pub fn evaluate_all(input: &ClassificationInput, config: &AcmgConfig) -> Vec<EvidenceCriterion> {
    let pm2 = evaluate_pm2(input, config);
    let pm3 = evaluate_pm3(input, config, &pm2);
    vec![
        evaluate_pm1(input, config),
        pm2,
        pm3,
        evaluate_pm4(input, config),
        evaluate_pm5(input, config),
        evaluate_pm6(input, config),
    ]
}

/// PM1: Located in a mutational hot spot and/or critical functional domain.
///
/// Approximated using ClinVar pathogenic variant density as a hotspot proxy:
/// if >=N pathogenic variants exist within ±W amino acid positions, the region
/// is considered a hotspot.
fn evaluate_pm1(input: &ClassificationInput, config: &AcmgConfig) -> EvidenceCriterion {
    let mut details = serde_json::Map::new();
    let window = config.pm1_hotspot_window;
    let threshold = config.pm1_hotspot_min_pathogenic;
    details.insert("hotspot_window".into(), serde_json::json!(window));
    details.insert("hotspot_threshold".into(), serde_json::json!(threshold));

    // PM1 is residue-level evidence: a hotspot or critical domain argues that
    // *this* amino-acid substitution matters. It is defined for missense and
    // in-frame changes. Applied to a frameshift or nonsense variant it adds
    // nothing PVS1 does not already carry, and the round-2 review flagged
    // exactly that stacking on CBS, MSH6 and RYR1 ("PM1 is called with PVS1?
    // Where is the evidence for PM1 coming?"). The PVS1 co-occurrence case is
    // additionally suppressed in the reconciliation pass.
    let has_eligible_term = input.consequences.iter().any(|c| {
        matches!(
            c,
            Consequence::MissenseVariant
                | Consequence::InframeInsertion
                | Consequence::InframeDeletion
                | Consequence::ProteinAlteringVariant
                | Consequence::StopLost
                | Consequence::StartLost
        )
    });
    // A change HGVS places wholly inside an intron beyond ±2 edits no exon base,
    // so there is no residue for a hotspot to say anything about, whatever term
    // its record's anchor produced. PM4 and BP3 stand down for the same reason.
    // See `ClassificationInput::placed_beyond_canonical_splice`.
    if has_eligible_term && input.placed_beyond_canonical_splice() {
        if let Some(placement) = input.hgvs_placement {
            details.insert("hgvs_placement".into(), super::placement_detail(placement));
        }
        return EvidenceCriterion {
            code: "PM1".to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: EvidenceStrength::Moderate,
            default_strength: EvidenceStrength::Moderate,
            met: false,
            evaluated: true,
            summary: "HGVS places the change wholly inside an intron beyond the canonical ±1/±2 dinucleotides: it alters no exon base, so the protein-altering term describes how the record is anchored and there is no residue for PM1's hotspot to describe".to_string(),
            details: serde_json::Value::Object(details),
        };
    }
    let pm1_eligible_consequence = has_eligible_term;
    if !pm1_eligible_consequence {
        return EvidenceCriterion {
            code: "PM1".to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: EvidenceStrength::Moderate,
            default_strength: EvidenceStrength::Moderate,
            met: false,
            evaluated: true,
            summary: "PM1 applies to missense and in-frame changes; residue-level hotspot evidence does not apply to this consequence".to_string(),
            details: serde_json::Value::Object(details),
        };
    }

    // PM1 reads a cluster of pathogenic variants as marking a critical region.
    // Where the gene has no established disease relationship there is no
    // disease for that cluster to be critical to, and the ClinVar entries
    // behind it are exactly the assertions the validity curation declined to
    // accept. Checked after the consequence test so that a frameshift still
    // gets the more specific "wrong consequence for PM1" answer.
    if let Some(reason) = super::gene_disease::validity_blocker(input, config) {
        return EvidenceCriterion {
            code: "PM1".to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: EvidenceStrength::Moderate,
            default_strength: EvidenceStrength::Moderate,
            met: false,
            evaluated: false,
            summary: reason,
            details: serde_json::Value::Object(details),
        };
    }

    let prot_pos = match input.protein_position {
        Some(pos) => pos,
        None => {
            return EvidenceCriterion {
                code: "PM1".to_string(),
                direction: EvidenceDirection::Pathogenic,
                strength: EvidenceStrength::Moderate,
                default_strength: EvidenceStrength::Moderate,
                met: false,
                evaluated: false,
                summary: "Protein position not available".to_string(),
                details: serde_json::Value::Object(details),
            };
        }
    };

    details.insert("protein_position".into(), serde_json::json!(prot_pos));

    if let Some(ref cpd) = input.clinvar_protein {
        let low = prot_pos.saturating_sub(window);
        let high = prot_pos + window;
        // Substring match `"pathogenic"` is intentional: it counts both
        // ClinVar `Pathogenic` and `Likely_pathogenic` records as
        // hotspot evidence. Most VCEPs (and ClinGen PM1 calibration)
        // include LP variants in residue-density counts because LP
        // variants are still ≥90 % posterior probability of
        // pathogenicity per the Tavtigian Bayesian framework — the
        // hotspot signal is robust to LP/P aggregation.
        let raw_nearby: usize = cpd
            .protein_variants
            .iter()
            .filter(|v| {
                v.pos >= low && v.pos <= high && v.sig.to_lowercase().contains("pathogenic")
            })
            .count();

        // The index is built from ClinVar, so when the variant being
        // classified is itself ClinVar pathogenic its own record is one of the
        // neighbours counted here. Counting it makes PM1 partly self-derived
        // (and inflates any ClinVar-based benchmark), so discount it.
        let self_contribution = if config.exclude_self_from_clinvar_evidence
            && input.clinvar.as_ref().is_some_and(|c| c.has_pathogenic())
        {
            1
        } else {
            0
        };
        let nearby_pathogenic = raw_nearby.saturating_sub(self_contribution);

        details.insert(
            "nearby_pathogenic_count".into(),
            serde_json::json!(nearby_pathogenic),
        );
        if self_contribution > 0 {
            details.insert("self_excluded_from_count".into(), serde_json::json!(true));
            details.insert(
                "nearby_pathogenic_raw".into(),
                serde_json::json!(raw_nearby),
            );
        }

        // The other half of PM1's definition. Richards 2015 asks for a hotspot
        // or critical domain "**without benign variation**", and fastVEP counted
        // only the pathogenic half for as long as the index carried only that
        // half. A window that also holds benign missense is not a region where
        // any substitution is damaging - it is a region ClinVar has looked at
        // from both sides.
        //
        // Measured on the reviewer's rows: this resolves MSH2 p.Gly315Val (3
        // pathogenic and 5 benign neighbours; the MSH2 VCEP specification
        // cspec GN137 excludes PM1 for the gene outright) and leaves TP53
        // p.Arg248 alone (23 pathogenic, 0 benign). It does *not* resolve her
        // CHD7 and PTCH1 rows, where the objection was that the gene has no
        // hotspots at all rather than that this window has benign variation;
        // both still show 3 pathogenic and 0 benign neighbours here.
        //
        // Only applied when the index actually carries benign assertions.
        // Against an older `.oga` the count is structurally zero and testing it
        // would silently pass every window.
        //
        // Leave-one-out applies here for the same reason it applies to the
        // pathogenic count: the index is ClinVar, so a variant ClinVar calls
        // benign is one of its own benign neighbours, and letting it veto PM1
        // is that variant's ClinVar label deciding its own classification.
        let benign_tested = cpd.benign_indexed;
        let nearby_benign: usize = if benign_tested {
            let raw = cpd
                .protein_variants
                .iter()
                .filter(|v| {
                    v.pos >= low && v.pos <= high && v.sig.to_lowercase().contains("benign")
                })
                .count();
            let self_benign = if config.exclude_self_from_clinvar_evidence
                && input.clinvar.as_ref().is_some_and(|c| c.has_benign())
            {
                1
            } else {
                0
            };
            raw.saturating_sub(self_benign)
        } else {
            0
        };
        if benign_tested {
            details.insert(
                "nearby_benign_count".into(),
                serde_json::json!(nearby_benign),
            );
            details.insert(
                "max_benign_in_window".into(),
                serde_json::json!(config.pm1_max_benign_in_window),
            );
        }
        let benign_variation =
            benign_tested && nearby_benign > config.pm1_max_benign_in_window as usize;

        let met = nearby_pathogenic >= threshold as usize && !benign_variation;
        let summary = if benign_variation {
            format!(
                "Not a hotspot: {} pathogenic variants within ±{} AA of position {}, but the same window carries {} benign/likely-benign missense variants in ClinVar; PM1 requires a region without benign variation (Richards 2015)",
                nearby_pathogenic, window, prot_pos, nearby_benign
            )
        } else if met {
            format!(
                "Mutational hotspot: {} pathogenic variants within ±{} AA of position {} (threshold: {})",
                nearby_pathogenic, window, prot_pos, threshold
            )
        } else {
            format!(
                "Not a hotspot: {} pathogenic variants within ±{} AA of position {} (threshold: {})",
                nearby_pathogenic, window, prot_pos, threshold
            )
        };

        EvidenceCriterion {
            code: "PM1".to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: EvidenceStrength::Moderate,
            default_strength: EvidenceStrength::Moderate,
            met,
            evaluated: true,
            summary,
            details: serde_json::Value::Object(details),
        }
    } else {
        EvidenceCriterion {
            code: "PM1".to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: EvidenceStrength::Moderate,
            default_strength: EvidenceStrength::Moderate,
            met: false,
            evaluated: false,
            summary: "ClinVar protein-position index not available for hotspot analysis"
                .to_string(),
            details: serde_json::Value::Object(details),
        }
    }
}

/// PM2: Absent from controls, or at extremely low frequency.
///
/// ClinGen SVI PM2 v1.0 (Sept 2020) downgrades the strength to Supporting (the default
/// here) and gives no frequency for any inheritance. The thresholds are this project's
/// choice, and the recessive-only one equals the Hearing Loss VCEP's (GN005):
/// - Use raw gnomAD allele frequency (NOT filtering allele frequency / FAF).
/// - The threshold depends on inheritance:
///     * every gene not read as recessive-only (dominant, both, unknown):
///       `pm2_ad_af_threshold`, 4e-5 by default;
///     * a gene read as recessive-only: `pm2_ar_af_threshold`, 7e-5 by default.
///
/// Both thresholds were swept for the ACMG manuscript (`manuscript/acmg`, Section 3.3).
///
/// Inheritance is read from the gene's disease annotation (`OmimData::inheritance`):
/// ClinGen's curated mode of inheritance for a ClinGen curation, and the words of
/// the phenotype for a legacy OMIM one. When a per-gene `pm2_af_threshold`
/// override is configured, that value wins regardless of inheritance.
fn evaluate_pm2(input: &ClassificationInput, config: &AcmgConfig) -> EvidenceCriterion {
    // "Absent from population databases" is only evidence when the database
    // could have seen the variant. Where reads pile up on a paralogue, or
    // gnomAD itself rejected the site, both a frequency and the absence of a
    // frequency are artefacts. This is the same gate BA1/BS1/BS2 apply, so a
    // site is never trusted for one frequency criterion and distrusted for
    // another - only the benign-direction preconditions differ.
    if let Some(blocker) = super::frequency_gate::data_blocker(input, config) {
        let mut details = serde_json::Map::new();
        blocker.record(&mut details);
        return EvidenceCriterion {
            code: if config.pm2_downgrade_to_supporting {
                "PM2_Supporting".to_string()
            } else {
                "PM2".to_string()
            },
            direction: EvidenceDirection::Pathogenic,
            strength: if config.pm2_downgrade_to_supporting {
                EvidenceStrength::Supporting
            } else {
                EvidenceStrength::Moderate
            },
            default_strength: EvidenceStrength::Moderate,
            met: false,
            evaluated: false,
            summary: format!("PM2 not evaluated: {}", blocker.reason),
            details: serde_json::Value::Object(details),
        };
    }

    let strength = if config.pm2_downgrade_to_supporting {
        EvidenceStrength::Supporting
    } else {
        EvidenceStrength::Moderate
    };
    let code = if config.pm2_downgrade_to_supporting {
        "PM2_Supporting".to_string()
    } else {
        "PM2".to_string()
    };

    // Determine the effective threshold and which inheritance rule applied.
    // Order of precedence:
    //   1. Per-gene override (config.gene_overrides[GENE].pm2_af_threshold)
    //   2. AR inheritance (curated by ClinGen, or from an OMIM phenotype) → config.pm2_ar_af_threshold
    //   3. AD or unknown → config.pm2_ad_af_threshold (default 4e-5; 0.0 is strict absence)
    //
    // The legacy single-threshold field `config.pm2_af_threshold` is kept as a
    // fallback when neither AD nor AR-specific knobs are configured (back-compat).
    let gene = input.gene_symbol.as_deref();
    let gene_specific_threshold = gene.and_then(|g| {
        config
            .gene_overrides
            .get(g)
            .and_then(|o| o.pm2_af_threshold)
    });

    // One read of the gene's diseases for both flags.
    let inheritance = input
        .omim
        .as_ref()
        .map(|o| o.inheritance())
        .unwrap_or_default();
    let (is_recessive, is_dominant) = (inheritance.recessive, inheritance.dominant);

    let (threshold, inheritance_basis): (f64, &'static str) =
        if let Some(t) = gene_specific_threshold {
            (t, "gene_override")
        } else if is_recessive && !is_dominant {
            (config.pm2_ar_af_threshold, "AR")
        } else {
            (config.pm2_ad_af_threshold, "AD_or_unknown")
        };

    let mut details = serde_json::Map::new();
    details.insert("af_threshold".into(), serde_json::json!(threshold));
    details.insert(
        "inheritance_basis".into(),
        serde_json::json!(inheritance_basis),
    );
    details.insert("is_recessive".into(), serde_json::json!(is_recessive));
    details.insert("is_dominant".into(), serde_json::json!(is_dominant));

    let (met, evaluated, summary) = if let Some(ref gnomad) = input.gnomad {
        details.insert("gnomad_allAf".into(), serde_json::json!(gnomad.all_af));
        details.insert("gnomad_allAc".into(), serde_json::json!(gnomad.all_ac));

        // For strict absence (threshold = 0.0), require AC and AF to both be
        // PRESENT and equal to zero — treating missing fields as zero would
        // call PM2 on incomplete gnomAD records. For non-zero thresholds
        // (e.g. AR 0.00007), require AF present and ≤ threshold.
        if threshold == 0.0 {
            match (gnomad.all_ac, gnomad.all_af) {
                (Some(0), Some(0.0)) => (
                    true,
                    true,
                    format!(
                        "Absent in gnomAD (AC=0, AF=0, inheritance={})",
                        inheritance_basis
                    ),
                ),
                (Some(ac), Some(af)) => (
                    false,
                    true,
                    format!(
                        "Not absent in gnomAD (AF={:.6}, AC={}, inheritance={})",
                        af, ac, inheritance_basis
                    ),
                ),
                _ => (
                    false,
                    false,
                    format!(
                        "PM2 not evaluated: gnomAD record present but AC/AF missing (inheritance={})",
                        inheritance_basis
                    ),
                ),
            }
        } else {
            match gnomad.all_af {
                Some(af) if af <= threshold => (
                    true,
                    true,
                    format!(
                        "Rare in gnomAD (AF={:.6}, threshold={:.6}, inheritance={})",
                        af, threshold, inheritance_basis
                    ),
                ),
                Some(af) => (
                    false,
                    true,
                    format!(
                        "Not rare enough in gnomAD (AF={:.6}, threshold={:.6}, inheritance={})",
                        af, threshold, inheritance_basis
                    ),
                ),
                None => (
                    false,
                    false,
                    format!(
                        "PM2 not evaluated: gnomAD record present but AF missing (inheritance={})",
                        inheritance_basis
                    ),
                ),
            }
        }
    } else if config.pm2_absent_when_no_record {
        // No gnomAD record at the variant. ClinGen SVI v1.0: "absent or
        // extremely rare in population databases". The natural reading of
        // a missing record is that gnomAD has never observed the variant,
        // i.e. it IS absent. Fire PM2 (downgraded to Supporting per SVI).
        //
        // Configurable via `pm2_absent_when_no_record` (default true).
        // Set false for partial-coverage runs where gnomAD .osa covers
        // only some input regions and you want PM2 silenced outside that
        // coverage. A run that has no gnomAD database at all never reaches
        // this branch: `data_blocker` declines first (`sources.gnomad`), so
        // the flag no longer has to be turned off to keep PM2 from firing
        // for every variant of such a run.
        details.insert("gnomad_allAf".into(), serde_json::Value::Null);
        details.insert("pm2_absent_when_no_record".into(), serde_json::json!(true));

        // Frequency backstop: even without a gnomAD record, ClinVar ships
        // ExAC / 1000G / ESP allele frequencies. When those show the variant
        // is not extremely rare, the "absent" assumption is wrong — do not
        // fire PM2. This catches common variants that silently fail to match
        // gnomAD (e.g. indels: GIGYF2, NOTCH2; or coverage gaps: ASPM,
        // TOR1AIP1) in the ClinVar 2★+ benchmark. The threshold is the PM2 rarity
        // threshold, floored at the AR "extremely rare" cutoff so the AD
        // strict-absence case (threshold 0.0) doesn't reject on noise.
        let crosscheck_cutoff = threshold.max(config.pm2_ar_af_threshold);
        let clinvar_pop_af = input.clinvar.as_ref().and_then(|c| c.max_pop_af());
        if let Some(af) = clinvar_pop_af {
            details.insert("clinvar_max_pop_af".into(), serde_json::json!(af));
        }
        match clinvar_pop_af {
            Some(af) if af > crosscheck_cutoff => (
                false,
                true,
                format!(
                    "No gnomAD record, but ClinVar population AF={:.6} exceeds the PM2 rarity bar ({:.6}); not treated as absent (inheritance={})",
                    af, crosscheck_cutoff, inheritance_basis
                ),
            ),
            _ => (
                true,
                true,
                format!(
                    "Absent in gnomAD: no record at this position/allele (inheritance={}, treating as absent per pm2_absent_when_no_record)",
                    inheritance_basis
                ),
            ),
        }
    } else {
        // Strict-coverage stance: cannot distinguish "absent from gnomAD"
        // from "gnomAD .osa not loaded for this region". Mark NotEvaluated.
        details.insert("gnomad_allAf".into(), serde_json::Value::Null);
        (
            false,
            false,
            "PM2 not evaluated: no gnomAD annotation present (pm2_absent_when_no_record disabled)."
                .to_string(),
        )
    };

    EvidenceCriterion {
        code,
        direction: EvidenceDirection::Pathogenic,
        strength,
        default_strength: EvidenceStrength::Moderate,
        met,
        evaluated,
        summary,
        details: serde_json::Value::Object(details),
    }
}

/// Where PM3's `details` record the verdict of the frequency test it asked of the variant
/// (PM2's verdict on it, which `evaluate_all` passes in): an object with `met`, `evaluated`, `summary` and the test's own details.
const PM3_RARITY_KEY: &str = "pm2_rarity";

/// Whether a stored classification (`AcmgResult` as JSON, as the annotation carries it) found the
/// variant rare enough to meet PM2's threshold, as PM3 asked: `Some(true)` or `Some(false)` when
/// the test was made, `None` when it was not (no classification, no PM3 in it because the gene is
/// not recessive or the proband does not carry the variant, or a frequency that could not be read).
/// It is the value of `CompanionVariant::meets_pm2`.
///
/// Read from PM3 and not from PM2 because PM3 holds the verdict of the same test whatever becomes
/// of PM2: a gene override that disables PM2 drops it from the result, and one that restrengthens
/// it renames it (`PM2_Strong`), and the variant that PM3 is assessing is held to the test either
/// way. PM3 is found by its base code, because it is graded too.
pub fn companion_rarity_in_result(result: Option<&serde_json::Value>) -> Option<bool> {
    let rarity = result?
        .get("criteria")?
        .as_array()?
        .iter()
        .find(|c| {
            c.get("code")
                .and_then(|v| v.as_str())
                .is_some_and(|code| super::base_code(code) == "PM3")
        })?
        .get("details")?
        .get(PM3_RARITY_KEY)?;
    if rarity.get("evaluated").and_then(|v| v.as_bool()) != Some(true) {
        return None;
    }
    rarity.get("met").and_then(|v| v.as_bool())
}

/// PM3: For recessive disorders, detected in trans with a pathogenic variant.
///
/// Implements the **ClinGen SVI PM3 v1.0** points-based scoring framework, with the points of its
/// Table 1 (updated April 21, 2025). Each qualifying companion / homozygous occurrence contributes a
/// point value depending on phasing × variant classification:
///
/// | Scenario | Points |
/// |----------|--------|
/// | Confirmed in-trans + co-occurring **Pathogenic** or **Likely Pathogenic** companion | 1.0 |
/// | Phase unknown + co-occurring Pathogenic | 0.5 |
/// | Phase unknown + co-occurring Likely Pathogenic | 0.25 |
/// | Homozygous occurrence (proband hom-alt), consanguinity unknown or present | 0.5 |
/// | Homozygous occurrence, parents not consanguineous ([`AcmgConfig::pm3_non_consanguineous`]) | 1.0 |
///
/// Two rows of Table 1 are not scored. A VUS companion in trans (0.25 points, at most 0.5) would need
/// a classification of the companion that a ClinVar label of uncertain significance is too weak to
/// give. And the table's "max point 0.5 per family" for a consanguineous homozygote never binds,
/// because one proband is one occurrence.
///
/// The total point value maps to PM3 strength:
///
/// | Total | Strength |
/// |-------|----------|
/// | < 0.5 | not met |
/// | ≥ 0.5 | PM3_Supporting |
/// | ≥ 1.0 | PM3 (Moderate) |
/// | ≥ 2.0 | PM3_Strong |
/// | ≥ 4.0 | PM3_VeryStrong |
///
/// Companions in cis with a pathogenic variant are excluded (those count
/// toward BP2 instead). Requires recessive inheritance in the gene's disease
/// annotation (ClinGen's curated `AR` or `SD`, or the words of an OMIM phenotype).
///
/// The assessed allele must also meet PM2's rarity threshold (ClinGen SVI PM3 v1.0,
/// "Allele Frequency"). Without it a homozygous proband earned 0.5 points on a common
/// allele that BA1 was calling benign (#195). The raw PM2 result is used, so turning PM2
/// off as evidence does not turn the rarity test off.
///
/// The recommendation asks the same of "the variant presumably on the other allele" ("contingent
/// on the allele frequency of the variant being assessed and the variant presumably on the other
/// allele both being sufficiently rare (meets PM2 threshold)", and Table 1: "All variants should be
/// sufficiently rare (meet PM2 specification)"), so a companion scores only if its own PM2 was met
/// (`CompanionVariant::meets_pm2`): a common pathogenic allele is in trans with something in many
/// carriers by chance, which is what the contingency guards. A companion whose frequency could not
/// be read is withheld too, because neither its rarity nor the lack of it is evidence. The verdict on
/// the assessed allele is recorded in `details` ([`PM3_RARITY_KEY`]) for the companions of the other
/// variants of the gene to be judged by.
fn evaluate_pm3(
    input: &ClassificationInput,
    config: &AcmgConfig,
    pm2: &EvidenceCriterion,
) -> EvidenceCriterion {
    let mut details = serde_json::Map::new();

    // Recessive inheritance gate.
    let is_recessive = input
        .omim
        .as_ref()
        .is_some_and(|o| o.has_recessive_inheritance());
    details.insert("is_recessive_gene".into(), serde_json::json!(is_recessive));

    if !is_recessive {
        return mk_pm3(
            "PM3".to_string(),
            EvidenceStrength::Moderate,
            false,
            true,
            "Gene does not have autosomal recessive inheritance (PM3 requires recessive disorder)"
                .to_string(),
            details,
        );
    }

    let proband = input.proband_genotype.as_ref();
    let proband_het = proband.is_some_and(|g| g.is_het);
    let proband_hom_alt = proband.is_some_and(|g| g.is_hom_alt);
    details.insert("proband_het".into(), serde_json::json!(proband_het));
    details.insert("proband_hom_alt".into(), serde_json::json!(proband_hom_alt));

    if !proband_het && !proband_hom_alt {
        return mk_pm3(
            "PM3".to_string(),
            EvidenceStrength::Moderate,
            false,
            proband.is_some(),
            if proband.is_some() {
                "Proband is neither het nor hom-alt for this variant (PM3 requires presence)"
                    .to_string()
            } else {
                "Proband genotype not available; PM3 requires trio VCF for compound-het analysis"
                    .to_string()
            },
            details,
        );
    }

    // SVI's rarity requirement also applies to homozygotes. Use the raw PM2
    // result so disabling PM2 as evidence does not disable the rarity test.
    details.insert(
        PM3_RARITY_KEY.into(),
        serde_json::json!({
            "met": pm2.met,
            "evaluated": pm2.evaluated,
            "summary": pm2.summary,
        }),
    );
    if !pm2.met {
        return mk_pm3(
            "PM3".to_string(),
            EvidenceStrength::Moderate,
            false,
            pm2.evaluated,
            format!(
                "PM3 requires the assessed allele to meet the PM2 rarity threshold: {}",
                pm2.summary
            ),
            details,
        );
    }

    // Score each contributing observation.
    let mut total: f64 = 0.0;
    let mut breakdown: Vec<String> = Vec::new();

    // A homozygous proband scores 1.0 where the parents are known not to be consanguineous and 0.5
    // otherwise (Table 1; the recommendation's text drops the default to 0.5 "as a rare homozygous
    // occurrence may be due to consanguinity"). A VCF cannot say, so the setting carries it and the
    // default is the lower value. One proband is one occurrence, so the table's per-family maximum
    // (0.5 for a consanguineous family) and the text's 1.0 total do not bind.
    if proband_hom_alt {
        let pts: f64 = if config.pm3_non_consanguineous {
            1.0
        } else {
            0.5
        };
        total += pts;
        breakdown.push(format!("homozygous_proband:+{:.2}", pts));
    }

    // Compound-het companions in trans / phase-unknown.
    for cv in &input.companion_variants {
        if !cv.proband_het {
            continue;
        }
        // In-cis companions go to BP2, not PM3.
        if cv.is_in_trans == Some(false) {
            continue;
        }
        let Some((label, pts)) = companion_points(
            cv.is_in_trans == Some(true),
            cv.is_clinvar_pathogenic,
            cv.is_clinvar_likely_pathogenic,
        ) else {
            continue;
        };
        // The variant on the other allele has to be sufficiently rare too. A companion whose
        // frequency is not known to meet PM2 does not score: a common pathogenic allele is in
        // trans with something in many carriers by chance, which is what the contingency guards.
        if cv.meets_pm2 != Some(true) {
            let why = match cv.meets_pm2 {
                Some(false) => "too frequent (does not meet PM2)",
                _ => "frequency not assessable",
            };
            breakdown.push(match cv.hgvsc {
                Some(ref hgvs) => format!("skipped({hgvs}): {why}"),
                None => format!("skipped: {why}"),
            });
            continue;
        }
        let label = if let Some(ref hgvs) = cv.hgvsc {
            format!("{}({}):+{:.2}", label, hgvs, pts)
        } else {
            format!("{}:+{:.2}", label, pts)
        };
        breakdown.push(label);
        total += pts;
    }

    details.insert("total_points".into(), serde_json::json!(total));
    details.insert("breakdown".into(), serde_json::json!(breakdown));

    let (strength, code) = if total >= 4.0 {
        (EvidenceStrength::VeryStrong, "PM3_Very_Strong".to_string())
    } else if total >= 2.0 {
        (EvidenceStrength::Strong, "PM3_Strong".to_string())
    } else if total >= 1.0 {
        (EvidenceStrength::Moderate, "PM3".to_string())
    } else if total >= 0.5 {
        (EvidenceStrength::Supporting, "PM3_Supporting".to_string())
    } else {
        return mk_pm3(
            "PM3".to_string(),
            EvidenceStrength::Moderate,
            false,
            true,
            "PM3 points = 0; no qualifying compound-het / homozygous observation".to_string(),
            details,
        );
    };

    let summary = format!(
        "PM3 v1.0 points = {:.2} → {} ({})",
        total,
        strength.as_str(),
        breakdown.join(", ")
    );
    mk_pm3(code, strength, true, true, summary, details)
}

/// What one companion adds to PM3, from SVI's Table 1: its label for the breakdown and its points,
/// or `None` when ClinVar calls it neither Pathogenic nor Likely pathogenic.
///
/// Confirmed in trans, Pathogenic and Likely pathogenic score alike (1.0): the recommendation says
/// "P/LP being weighted equally if confirmed in trans". With the phase unknown they differ (0.5 and
/// 0.25), because the pair may not be in trans.
fn companion_points(
    confirmed_in_trans: bool,
    pathogenic: bool,
    likely_pathogenic: bool,
) -> Option<(&'static str, f64)> {
    match (confirmed_in_trans, pathogenic, likely_pathogenic) {
        (true, true, _) => Some(("trans+P", 1.0)),
        (true, _, true) => Some(("trans+LP", 1.0)),
        (false, true, _) => Some(("unphased+P", 0.5)),
        (false, _, true) => Some(("unphased+LP", 0.25)),
        _ => None,
    }
}

fn mk_pm3(
    code: String,
    strength: EvidenceStrength,
    met: bool,
    evaluated: bool,
    summary: String,
    details: serde_json::Map<String, serde_json::Value>,
) -> EvidenceCriterion {
    EvidenceCriterion {
        code,
        direction: EvidenceDirection::Pathogenic,
        strength,
        default_strength: EvidenceStrength::Moderate,
        met,
        evaluated,
        summary,
        details: serde_json::Value::Object(details),
    }
}

/// PM4: Protein length changes due to in-frame deletions/insertions in non-repeat region,
/// or stop-loss variants.
fn evaluate_pm4(input: &ClassificationInput, _config: &AcmgConfig) -> EvidenceCriterion {
    let has_length_term = input.consequences.iter().any(|c| {
        matches!(
            c,
            Consequence::InframeInsertion | Consequence::InframeDeletion | Consequence::StopLost
        )
    });
    // A change HGVS places wholly inside an intron beyond ±2 edits no exon base,
    // so the protein is unchanged whatever length term its record's anchor
    // produced. See `ClassificationInput::placed_beyond_canonical_splice`.
    let placed_in_intron = input.placed_beyond_canonical_splice();
    let is_length_change = has_length_term && !placed_in_intron;

    let mut details = serde_json::Map::new();
    if has_length_term && placed_in_intron {
        if let Some(placement) = input.hgvs_placement {
            details.insert("hgvs_placement".into(), super::placement_detail(placement));
        }
    }
    if is_length_change {
        let types: Vec<&str> = input
            .consequences
            .iter()
            .filter(|c| {
                matches!(
                    c,
                    Consequence::InframeInsertion
                        | Consequence::InframeDeletion
                        | Consequence::StopLost
                )
            })
            .map(|c| c.so_term())
            .collect();
        details.insert("consequence_types".into(), serde_json::json!(types));
    }

    let summary = if is_length_change {
        "Protein length-changing variant (in-frame indel or stop-loss)".to_string()
    } else if has_length_term {
        "HGVS places the change wholly inside an intron beyond the canonical ±1/±2 dinucleotides: it alters no exon base, so the in-frame or stop-loss term describes how the record is anchored and the protein length is unchanged".to_string()
    } else {
        "Not a protein length-changing variant".to_string()
    };

    EvidenceCriterion {
        code: "PM4".to_string(),
        direction: EvidenceDirection::Pathogenic,
        strength: EvidenceStrength::Moderate,
        default_strength: EvidenceStrength::Moderate,
        met: is_length_change,
        evaluated: true,
        summary,
        details: serde_json::Value::Object(details),
    }
}

/// PM5: Novel missense change at an amino acid residue where a different pathogenic
/// missense change has been seen before.
///
/// Uses the ClinVar protein-position index to check if pathogenic variants
/// with a DIFFERENT amino acid change exist at the same protein position.
fn evaluate_pm5(input: &ClassificationInput, _config: &AcmgConfig) -> EvidenceCriterion {
    let is_missense = input
        .consequences
        .iter()
        .any(|c| matches!(c, Consequence::MissenseVariant));

    let mut details = serde_json::Map::new();

    if !is_missense {
        return EvidenceCriterion {
            code: "PM5".to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: EvidenceStrength::Moderate,
            default_strength: EvidenceStrength::Moderate,
            met: false,
            evaluated: true,
            summary: "Not a missense variant".to_string(),
            details: serde_json::Value::Object(details),
        };
    }

    let (prot_pos, _ref_aa, alt_aa) = match (&input.protein_position, &input.amino_acids) {
        (Some(pos), Some((r, a))) => (*pos, r.as_str(), a.as_str()),
        _ => {
            return EvidenceCriterion {
                code: "PM5".to_string(),
                direction: EvidenceDirection::Pathogenic,
                strength: EvidenceStrength::Moderate,
                default_strength: EvidenceStrength::Moderate,
                met: false,
                evaluated: false,
                summary: "Protein position or amino acid change not available".to_string(),
                details: serde_json::Value::Object(details),
            };
        }
    };

    details.insert("protein_position".into(), serde_json::json!(prot_pos));
    details.insert("alt_aa".into(), serde_json::json!(alt_aa));

    if let Some(ref cpd) = input.clinvar_protein {
        // Find pathogenic variants at same position with DIFFERENT amino acid change.
        // Substring match `"pathogenic"` includes both `Pathogenic` and
        // `Likely_pathogenic` ClinVar significance values; PM5 fires when ANY
        // P/LP variant exists at the same residue with a different alt AA
        // (LP at the residue is sufficient evidence of a same-codon hotspot).
        let different_aa_matches: Vec<&crate::sa_extract::ClinvarProteinVariant> = cpd
            .protein_variants
            .iter()
            .filter(|v| {
                v.pos == prot_pos
                    && v.alt_aa != alt_aa
                    && v.sig.to_lowercase().contains("pathogenic")
            })
            .collect();

        details.insert(
            "different_aa_pathogenic_count".into(),
            serde_json::json!(different_aa_matches.len()),
        );

        if !different_aa_matches.is_empty() {
            let other_aas: Vec<&str> = different_aa_matches
                .iter()
                .map(|v| v.alt_aa.as_str())
                .collect();
            details.insert("other_pathogenic_aas".into(), serde_json::json!(other_aas));

            return EvidenceCriterion {
                code: "PM5".to_string(),
                direction: EvidenceDirection::Pathogenic,
                strength: EvidenceStrength::Moderate,
                default_strength: EvidenceStrength::Moderate,
                met: true,
                evaluated: true,
                summary: format!(
                    "Different pathogenic missense at same residue {} (other AA changes: {})",
                    prot_pos,
                    other_aas.join(", ")
                ),
                details: serde_json::Value::Object(details),
            };
        }

        EvidenceCriterion {
            code: "PM5".to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: EvidenceStrength::Moderate,
            default_strength: EvidenceStrength::Moderate,
            met: false,
            evaluated: true,
            summary: format!("No different pathogenic missense at position {}", prot_pos),
            details: serde_json::Value::Object(details),
        }
    } else {
        EvidenceCriterion {
            code: "PM5".to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: EvidenceStrength::Moderate,
            default_strength: EvidenceStrength::Moderate,
            met: false,
            evaluated: false,
            summary: "ClinVar protein-position index not available".to_string(),
            details: serde_json::Value::Object(details),
        }
    }
}

/// PM6: Assumed de novo, but without confirmation of paternity and maternity.
///
/// Fires when the proband carries the variant and only partial parental data is available
/// (one parent specified or one parent fails quality), and the available parent(s) are hom_ref.
/// PS2 and PM6 are mutually exclusive: if full trio data passes quality, PS2 takes priority.
fn evaluate_pm6(input: &ClassificationInput, config: &AcmgConfig) -> EvidenceCriterion {
    let mut details = serde_json::Map::new();

    let trio = match &config.trio {
        Some(t) => t,
        None => {
            return EvidenceCriterion {
                code: "PM6".to_string(),
                direction: EvidenceDirection::Pathogenic,
                strength: EvidenceStrength::Moderate,
                default_strength: EvidenceStrength::Moderate,
                met: false,
                evaluated: false,
                summary:
                    "Requires trio VCF with at least one parent to assess assumed de novo status"
                        .to_string(),
                details: serde_json::Value::Null,
            };
        }
    };

    // If both parents are configured, both genotypes are present, and all pass quality,
    // then PS2 should fire instead. PM6 should NOT fire.
    let both_parents_configured = trio.mother.is_some() && trio.father.is_some();
    let both_parents_present = input.mother_genotype.is_some() && input.father_genotype.is_some();
    let min_dp = trio.min_depth;
    let min_gq = trio.min_gq;

    if both_parents_configured && both_parents_present {
        let mother_qc = input
            .mother_genotype
            .as_ref()
            .unwrap()
            .passes_quality(min_dp, min_gq);
        let father_qc = input
            .father_genotype
            .as_ref()
            .unwrap()
            .passes_quality(min_dp, min_gq);
        let proband_qc = input
            .proband_genotype
            .as_ref()
            .is_some_and(|g| g.passes_quality(min_dp, min_gq));
        if mother_qc && father_qc && proband_qc {
            // Full trio with good quality: PS2 applies instead
            return EvidenceCriterion {
                code: "PM6".to_string(),
                direction: EvidenceDirection::Pathogenic,
                strength: EvidenceStrength::Moderate,
                default_strength: EvidenceStrength::Moderate,
                met: false,
                evaluated: true,
                summary:
                    "Both parents available with sufficient quality; PS2 applies instead of PM6"
                        .to_string(),
                details: serde_json::Value::Null,
            };
        }
    }

    let proband_gt = match &input.proband_genotype {
        Some(gt) => gt,
        None => {
            return EvidenceCriterion {
                code: "PM6".to_string(),
                direction: EvidenceDirection::Pathogenic,
                strength: EvidenceStrength::Moderate,
                default_strength: EvidenceStrength::Moderate,
                met: false,
                evaluated: false,
                summary: "Proband genotype not available for this variant".to_string(),
                details: serde_json::Value::Null,
            };
        }
    };

    if !proband_gt.carries_variant() {
        return EvidenceCriterion {
            code: "PM6".to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: EvidenceStrength::Moderate,
            default_strength: EvidenceStrength::Moderate,
            met: false,
            evaluated: true,
            summary: "Proband does not carry the variant allele".to_string(),
            details: serde_json::Value::Null,
        };
    }

    details.insert("proband_carries_variant".into(), serde_json::json!(true));

    // Check available parent(s) -- at least one must be hom_ref and pass quality
    let mut available_parents_ref = 0u32;
    let mut available_parents_count = 0u32;

    if let Some(ref mother_gt) = input.mother_genotype {
        if mother_gt.passes_quality(min_dp, min_gq) {
            available_parents_count += 1;
            details.insert(
                "mother_hom_ref".into(),
                serde_json::json!(mother_gt.is_hom_ref),
            );
            if mother_gt.is_hom_ref {
                available_parents_ref += 1;
            }
        } else {
            details.insert("mother_quality_fail".into(), serde_json::json!(true));
        }
    }

    if let Some(ref father_gt) = input.father_genotype {
        if father_gt.passes_quality(min_dp, min_gq) {
            available_parents_count += 1;
            details.insert(
                "father_hom_ref".into(),
                serde_json::json!(father_gt.is_hom_ref),
            );
            if father_gt.is_hom_ref {
                available_parents_ref += 1;
            }
        } else {
            details.insert("father_quality_fail".into(), serde_json::json!(true));
        }
    }

    details.insert(
        "available_parents_passing_qc".into(),
        serde_json::json!(available_parents_count),
    );
    details.insert(
        "available_parents_hom_ref".into(),
        serde_json::json!(available_parents_ref),
    );

    if available_parents_count == 0 {
        return EvidenceCriterion {
            code: "PM6".to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: EvidenceStrength::Moderate,
            default_strength: EvidenceStrength::Moderate,
            met: false,
            evaluated: false,
            summary: "No parent genotype data passing quality thresholds available".to_string(),
            details: serde_json::Value::Object(details),
        };
    }

    let met = available_parents_ref > 0 && available_parents_ref == available_parents_count;
    let summary = if met {
        format!(
            "Assumed de novo: proband carries variant, {} of {} available parent(s) are hom_ref (partial trio confirmation)",
            available_parents_ref, available_parents_count
        )
    } else {
        format!(
            "Not assumed de novo: {} of {} available parent(s) carry the variant",
            available_parents_count - available_parents_ref,
            available_parents_count
        )
    };

    EvidenceCriterion {
        code: "PM6".to_string(),
        direction: EvidenceDirection::Pathogenic,
        strength: EvidenceStrength::Moderate,
        default_strength: EvidenceStrength::Moderate,
        met,
        evaluated: true,
        summary,
        details: serde_json::Value::Object(details),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sa_extract::{ClinvarData, GnomadData, OmimData};
    use crate::test_support::minimal_input;
    use fastvep_core::Impact;

    fn make_input(
        consequences: Vec<Consequence>,
        gnomad: Option<GnomadData>,
    ) -> ClassificationInput {
        ClassificationInput {
            consequences,
            impact: Impact::Moderate,
            gnomad,
            ..minimal_input()
        }
    }

    /// PM4 asks whether the protein changes length. A change HGVS places wholly
    /// inside an intron past ±2 edits no exon base, so whatever length term its
    /// record's anchor produced, it does not.
    #[test]
    fn test_pm4_does_not_apply_to_a_length_term_placed_wholly_in_the_intron() {
        use fastvep_core::HgvsPlacement;
        let config = AcmgConfig::default();
        for term in [
            Consequence::InframeInsertion,
            Consequence::InframeDeletion,
            Consequence::StopLost,
        ] {
            let mut input = make_input(vec![term], None);
            assert!(evaluate_pm4(&input, &config).met, "{term:?} as anchored");

            input.hgvs_placement = Some(HgvsPlacement::Intronic { offset: 8 });
            let placed = evaluate_pm4(&input, &config);
            assert!(!placed.met, "{term:?} placed in the intron");
            assert!(placed.evaluated);
            assert!(placed.summary.contains("intron"), "{}", placed.summary);
            assert_eq!(
                placed.details["hgvs_placement"],
                serde_json::json!({"kind": "intronic", "offset": 8})
            );

            // Inconclusive, or on the dinucleotide: the term decides.
            for placement in [
                HgvsPlacement::Spans,
                HgvsPlacement::Exonic { in_frame: true },
                HgvsPlacement::Intronic { offset: 2 },
            ] {
                input.hgvs_placement = Some(placement);
                assert!(evaluate_pm4(&input, &config).met, "{term:?} {placement:?}");
            }
        }
    }

    /// PM1 is residue-level evidence, and a change HGVS places wholly inside an
    /// intron past ±2 edits no residue, whatever protein-altering term its
    /// record's anchor produced. PM4 and BP3 stand down for the same placement.
    #[test]
    fn test_pm1_does_not_apply_to_a_protein_term_placed_wholly_in_the_intron() {
        use fastvep_core::HgvsPlacement;
        let config = AcmgConfig::default();
        let hotspot = |term| {
            let mut input = hotspot_missense("ARMC9");
            input.consequences = vec![term];
            input
        };
        for term in [
            Consequence::InframeInsertion,
            Consequence::InframeDeletion,
            Consequence::ProteinAlteringVariant,
            Consequence::StopLost,
            Consequence::StartLost,
        ] {
            let mut input = hotspot(term);
            assert!(evaluate_pm1(&input, &config).met, "{term:?} as anchored");

            input.hgvs_placement = Some(HgvsPlacement::Intronic { offset: 8 });
            let placed = evaluate_pm1(&input, &config);
            assert!(!placed.met, "{term:?} placed in the intron");
            assert!(placed.evaluated);
            assert!(placed.summary.contains("intron"), "{}", placed.summary);
            assert_eq!(
                placed.details["hgvs_placement"],
                serde_json::json!({"kind": "intronic", "offset": 8})
            );

            // Inconclusive, wholly in an exon, or on the dinucleotide: the term decides.
            for placement in [
                HgvsPlacement::Spans,
                HgvsPlacement::Exonic { in_frame: true },
                HgvsPlacement::Intronic { offset: 2 },
            ] {
                input.hgvs_placement = Some(placement);
                assert!(evaluate_pm1(&input, &config).met, "{term:?} {placement:?}");
            }
        }
        // A term PM1 never reads has nothing to explain.
        let mut frameshift = hotspot(Consequence::FrameshiftVariant);
        frameshift.hgvs_placement = Some(HgvsPlacement::Intronic { offset: 8 });
        let result = evaluate_pm1(&frameshift, &config);
        assert!(!result.met);
        assert!(result.summary.contains("missense and in-frame"));
        assert!(result.details.get("hgvs_placement").is_none());
    }

    #[test]
    fn test_pm2_no_gnomad_record_treated_as_absent_by_default() {
        // Default config has `pm2_absent_when_no_record = true`: a missing
        // gnomAD record is interpreted as "variant is absent from gnomAD"
        // per ClinGen SVI v1.0 (PM2 = absent or extremely rare). PM2 fires.
        let input = make_input(vec![Consequence::MissenseVariant], None);
        let result = evaluate_pm2(&input, &AcmgConfig::default());
        assert!(result.met);
        assert!(result.evaluated);
        assert!(result.summary.contains("Absent in gnomAD"));
    }

    #[test]
    fn test_pm2_no_gnomad_record_suppressed_by_common_clinvar_af() {
        // Backstop: no gnomAD record, but ClinVar ships a population AF showing
        // the variant is common (e.g. an indel that failed to match gnomAD, or
        // a coverage gap like ASPM/TOR1AIP1). PM2 must NOT fire.
        let mut input = make_input(vec![Consequence::MissenseVariant], None);
        input.clinvar = Some(ClinvarData {
            af_tgp: Some(0.0113),
            ..Default::default()
        });
        let result = evaluate_pm2(&input, &AcmgConfig::default());
        assert!(!result.met);
        assert!(result.summary.contains("ClinVar population AF"));
    }

    #[test]
    fn test_pm2_no_gnomad_record_still_fires_when_clinvar_af_rare() {
        // A ClinVar AF below the rarity threshold does not block PM2.
        let mut input = make_input(vec![Consequence::MissenseVariant], None);
        input.clinvar = Some(ClinvarData {
            af_tgp: Some(0.00001),
            ..Default::default()
        });
        let result = evaluate_pm2(&input, &AcmgConfig::default());
        assert!(result.met);
    }

    #[test]
    fn test_pm2_is_not_evaluated_when_no_gnomad_database_is_loaded_whatever_the_setting() {
        // A variant has no gnomAD record because nothing was asked, which is not the same as gnomAD
        // having seen no carrier, and `pm2_absent_when_no_record` is about the second. Reading the
        // first as absence met PM2 for every variant of a run that never opened gnomAD.
        for absent_when_no_record in [true, false] {
            let cfg = AcmgConfig {
                pm2_absent_when_no_record: absent_when_no_record,
                ..Default::default()
            };
            let mut input = make_input(vec![Consequence::MissenseVariant], None);
            input.sources = crate::sources::LoadedSources::from_json_keys(["clinvar", "revel"]);
            let result = evaluate_pm2(&input, &cfg);
            assert!(!result.met, "{result:?}");
            assert!(!result.evaluated, "{result:?}");
            assert!(
                result.summary.contains("no gnomAD database is loaded"),
                "{}",
                result.summary
            );
        }
    }

    #[test]
    fn test_pm2_is_not_evaluated_on_a_chromosome_the_loaded_gnomad_holds_nothing_of() {
        // A gnomAD of chromosome X alone, which is what deploy-full.sh once built, is open and says
        // "no record" for every variant of chromosomes 1 to 22. That is not absence from the
        // population, and the stack as a whole is complete, so only the variant knows.
        let cfg = AcmgConfig::default();
        let mut covered = make_input(vec![Consequence::MissenseVariant], None);
        covered.variant_coordinates = Some(("X".into(), 1_000, "A".into(), "G".into()));
        let met = evaluate_pm2(&covered, &cfg);
        assert!(met.met && met.evaluated, "{met:?}");

        let mut uncovered = make_input(vec![Consequence::MissenseVariant], None);
        uncovered.variant_coordinates = Some(("1".into(), 1_000, "A".into(), "G".into()));
        uncovered.sources =
            crate::sources::LoadedSources::all().without_coverage(crate::sources::Source::Gnomad);
        let result = evaluate_pm2(&uncovered, &cfg);
        assert!(!result.met, "{result:?}");
        assert!(!result.evaluated, "{result:?}");
        assert!(
            result.summary.contains("holds no record of chromosome 1"),
            "{}",
            result.summary
        );
    }

    #[test]
    fn test_pm2_no_gnomad_record_not_evaluated_when_strict() {
        // Setting `pm2_absent_when_no_record = false` reverts to the
        // strict-coverage stance: PM2 NotEvaluated when no record present.
        // Use this when the loaded gnomAD .osa covers only some input
        // regions and you want PM2 silenced outside that coverage.
        let cfg = AcmgConfig {
            pm2_absent_when_no_record: false,
            ..Default::default()
        };
        let input = make_input(vec![Consequence::MissenseVariant], None);
        let result = evaluate_pm2(&input, &cfg);
        assert!(!result.met);
        assert!(!result.evaluated);
        assert!(result.summary.contains("not evaluated"));
    }

    #[test]
    fn test_pm2_truly_absent_with_gnomad_record_fires() {
        // Real "absent from gnomAD" means a gnomAD record exists with AC=0
        // and AF=0 (the variant was tested for and found absent). PM2 fires.
        let input = make_input(
            vec![Consequence::MissenseVariant],
            Some(GnomadData {
                all_ac: Some(0),
                all_af: Some(0.0),
                ..Default::default()
            }),
        );
        let result = evaluate_pm2(&input, &AcmgConfig::default());
        assert!(result.met);
        assert_eq!(result.strength, EvidenceStrength::Supporting);
        assert_eq!(result.code, "PM2_Supporting");
    }

    #[test]
    fn test_pm2_unknown_inheritance_requires_strict_absence() {
        // Per ClinGen SVI v1.0: AD/unknown-inheritance defaults to strict
        // absence (AC=0). A variant with AF=0.00005 but a record in gnomAD is
        // NOT absent and must NOT fire PM2 in this configuration.
        let input = make_input(
            vec![Consequence::MissenseVariant],
            Some(GnomadData {
                all_af: Some(0.00005),
                all_ac: Some(1),
                ..Default::default()
            }),
        );
        let result = evaluate_pm2(&input, &AcmgConfig::default());
        assert!(!result.met);
    }

    #[test]
    fn test_pm2_ar_gene_under_threshold_fires() {
        // AR gene (OMIM phenotype contains "autosomal recessive") + AF below
        // 0.00007 → PM2_Supporting fires per ClinGen SVI v1.0.
        let mut input = make_input(
            vec![Consequence::MissenseVariant],
            Some(GnomadData {
                all_af: Some(0.00006),
                all_ac: Some(2),
                ..Default::default()
            }),
        );
        input.omim = Some(OmimData {
            mim_number: None,
            phenotypes: Some(vec!["Cystic fibrosis, autosomal recessive".to_string()]),
        });
        let result = evaluate_pm2(&input, &AcmgConfig::default());
        assert!(result.met);
        assert!(result.summary.contains("AR"));
    }

    #[test]
    fn test_pm2_ar_gene_above_threshold_does_not_fire() {
        // AR gene with AF > 0.00007 → PM2 must not fire.
        let mut input = make_input(
            vec![Consequence::MissenseVariant],
            Some(GnomadData {
                all_af: Some(0.0001),
                all_ac: Some(5),
                ..Default::default()
            }),
        );
        input.omim = Some(OmimData {
            mim_number: None,
            phenotypes: Some(vec!["Some disease, autosomal recessive".to_string()]),
        });
        let result = evaluate_pm2(&input, &AcmgConfig::default());
        assert!(!result.met);
    }

    /// A dominant-inheritance variant at the given gnomAD allele frequency.
    fn dominant_at(af: f64, ac: u64) -> ClassificationInput {
        let mut input = make_input(
            vec![Consequence::MissenseVariant],
            Some(GnomadData {
                all_af: Some(af),
                all_ac: Some(ac),
                ..Default::default()
            }),
        );
        input.omim = Some(OmimData {
            mim_number: None,
            phenotypes: Some(vec!["Some disease, autosomal dominant".to_string()]),
        });
        input
    }

    #[test]
    fn test_pm2_ad_gene_singleton_is_extremely_rare_not_present() {
        // A single allele among gnomAD v4's ~800,000 individuals is what PM2
        // was asking about when it said "absent from controls" of a cohort an
        // order of magnitude smaller. Strict absence used to reject this.
        let result = evaluate_pm2(&dominant_at(0.000005, 1), &AcmgConfig::default());
        assert!(result.met, "got: {}", result.summary);
    }

    #[test]
    fn test_pm2_ad_gene_above_the_bar_still_does_not_fire() {
        // The threshold has to keep rejecting something, or it is not a threshold.
        let result = evaluate_pm2(&dominant_at(0.0005, 400), &AcmgConfig::default());
        assert!(!result.met, "got: {}", result.summary);
    }

    #[test]
    fn test_pm2_ad_default_bar_is_the_measured_one() {
        // Pinned so the default cannot drift away from the figure the config
        // doc comment and docs/ACMG.md both quote.
        assert!((AcmgConfig::default().pm2_ad_af_threshold - 0.00004).abs() < 1e-12);
    }

    #[test]
    fn test_pm2_strict_absence_remains_available() {
        // The literal Richards 2015 reading stays one config line away, for a
        // lab that wants it.
        let strict = AcmgConfig {
            pm2_ad_af_threshold: 0.0,
            ..Default::default()
        };
        assert!(!evaluate_pm2(&dominant_at(0.000005, 1), &strict).met);
        assert!(evaluate_pm2(&dominant_at(0.0, 0), &strict).met);
    }

    #[test]
    fn test_pm2_common_in_gnomad() {
        let input = make_input(
            vec![Consequence::MissenseVariant],
            Some(GnomadData {
                all_af: Some(0.01),
                ..Default::default()
            }),
        );
        let result = evaluate_pm2(&input, &AcmgConfig::default());
        assert!(!result.met);
    }

    #[test]
    fn test_pm2_gene_override_takes_precedence_over_inheritance() {
        // A per-gene pm2_af_threshold override should win even when OMIM says AR.
        let mut config = AcmgConfig::default();
        config.gene_overrides.insert(
            "TEST".to_string(),
            crate::config::GeneOverride {
                mechanism: None,
                ba1_af_threshold: None,
                bs1_af_threshold: None,
                pm2_af_threshold: Some(0.001),
                disabled_criteria: vec![],
                strength_overrides: Default::default(),
                disorders: Default::default(),
            },
        );
        let mut input = make_input(
            vec![Consequence::MissenseVariant],
            Some(GnomadData {
                all_af: Some(0.0005),
                all_ac: Some(20),
                ..Default::default()
            }),
        );
        input.omim = Some(OmimData {
            mim_number: None,
            phenotypes: Some(vec!["Test, autosomal recessive".to_string()]),
        });
        // Override threshold = 0.001; AF = 0.0005 → PM2 fires under override.
        let result = evaluate_pm2(&input, &config);
        assert!(result.met);
        assert!(result.summary.contains("gene_override"));
    }

    #[test]
    fn test_pm2_not_downgraded() {
        // When the SVI downgrade is disabled, PM2 fires at Moderate strength
        // — but still requires real gnomAD data confirming absence (AC=0).
        let config = AcmgConfig {
            pm2_downgrade_to_supporting: false,
            ..Default::default()
        };
        let input = make_input(
            vec![Consequence::MissenseVariant],
            Some(GnomadData {
                all_ac: Some(0),
                all_af: Some(0.0),
                ..Default::default()
            }),
        );
        let result = evaluate_pm2(&input, &config);
        assert!(result.met);
        assert_eq!(result.strength, EvidenceStrength::Moderate);
        assert_eq!(result.code, "PM2");
    }

    #[test]
    fn test_pm4_inframe_deletion() {
        let input = make_input(vec![Consequence::InframeDeletion], None);
        let result = evaluate_pm4(&input, &AcmgConfig::default());
        assert!(result.met);
    }

    #[test]
    fn test_pm4_stop_lost() {
        let input = make_input(vec![Consequence::StopLost], None);
        let result = evaluate_pm4(&input, &AcmgConfig::default());
        assert!(result.met);
    }

    #[test]
    fn test_pm4_missense_not_met() {
        let input = make_input(vec![Consequence::MissenseVariant], None);
        let result = evaluate_pm4(&input, &AcmgConfig::default());
        assert!(!result.met);
    }

    // ── PM3 v1.0 points scoring ────────────────────────────────────────

    use crate::sa_extract::{CompanionVariant, GenotypeInfo};

    fn ar_input_with_proband(het: bool, hom_alt: bool) -> ClassificationInput {
        let mut input = make_input(vec![Consequence::MissenseVariant], None);
        input.omim = Some(OmimData {
            mim_number: None,
            phenotypes: Some(vec!["Cystic fibrosis, autosomal recessive".to_string()]),
        });
        input.proband_genotype = Some(GenotypeInfo {
            is_het: het,
            is_hom_alt: hom_alt,
            is_hom_ref: !het && !hom_alt,
            is_missing: false,
            is_phased: false,
            depth: Some(30),
            quality: Some(50),
            alt_allele_index: if het || hom_alt { Some(1) } else { None },
        });
        input
    }

    fn cv(p: bool, lp: bool, in_trans: Option<bool>, het: bool) -> CompanionVariant {
        CompanionVariant {
            is_clinvar_pathogenic: p,
            is_clinvar_likely_pathogenic: lp,
            is_in_trans: in_trans,
            proband_het: het,
            hgvsc: None,
            meets_pm2: Some(true),
        }
    }

    fn pm3(input: &ClassificationInput) -> EvidenceCriterion {
        pm3_with(input, &AcmgConfig::default())
    }

    fn pm3_with(input: &ClassificationInput, config: &AcmgConfig) -> EvidenceCriterion {
        evaluate_all(input, config)
            .into_iter()
            .find(|c| c.code.starts_with("PM3"))
            .unwrap()
    }

    #[test]
    fn test_pm3_not_recessive_gene_does_not_fire() {
        let input = make_input(vec![Consequence::MissenseVariant], None);
        let r = pm3(&input);
        assert!(!r.met);
    }

    #[test]
    fn test_pm3_in_trans_pathogenic_moderate() {
        // 1 confirmed in-trans + Pathogenic = 1.0 pt → PM3 (Moderate)
        let mut input = ar_input_with_proband(true, false);
        input.companion_variants = vec![cv(true, false, Some(true), true)];
        let r = pm3(&input);
        assert!(r.met);
        assert_eq!(r.strength, EvidenceStrength::Moderate);
        assert_eq!(r.code, "PM3");
    }

    /// SVI Table 1: "P/LP being weighted equally if confirmed in trans", and its worked example
    /// scores a Likely pathogenic partner in trans at 1.0. The code gave it 0.5.
    #[test]
    fn test_pm3_in_trans_lp_scores_as_pathogenic() {
        let mut input = ar_input_with_proband(true, false);
        input.companion_variants = vec![cv(false, true, Some(true), true)];
        let r = pm3(&input);
        assert_eq!(r.details["total_points"], serde_json::json!(1.0));
        assert_eq!(r.strength, EvidenceStrength::Moderate);
        assert_eq!(r.code, "PM3");
    }

    #[test]
    fn test_pm3_unphased_lp_is_a_quarter_point_and_not_met_alone() {
        let mut input = ar_input_with_proband(true, false);
        input.companion_variants = vec![cv(false, true, None, true)];
        let r = pm3(&input);
        assert_eq!(r.details["total_points"], serde_json::json!(0.25));
        assert!(!r.met, "0.25 is below PM3_Supporting's 0.5: {}", r.summary);
        // two of them are 0.5
        input.companion_variants = vec![cv(false, true, None, true), cv(false, true, None, true)];
        let r = pm3(&input);
        assert_eq!(r.code, "PM3_Supporting");
    }

    #[test]
    fn test_pm3_companion_that_is_neither_class_adds_nothing() {
        let mut input = ar_input_with_proband(true, false);
        input.companion_variants = vec![cv(false, false, Some(true), true)];
        assert!(!pm3(&input).met);
    }

    #[test]
    fn test_pm3_unphased_pathogenic_supporting() {
        // 1 phase-unknown + Pathogenic = 0.5 pt → PM3_Supporting
        let mut input = ar_input_with_proband(true, false);
        input.companion_variants = vec![cv(true, false, None, true)];
        let r = pm3(&input);
        assert_eq!(r.strength, EvidenceStrength::Supporting);
    }

    #[test]
    fn test_pm3_two_in_trans_pathogenic_strong() {
        // 2 confirmed in-trans + P = 2.0 pt → PM3_Strong
        let mut input = ar_input_with_proband(true, false);
        input.companion_variants = vec![
            cv(true, false, Some(true), true),
            cv(true, false, Some(true), true),
        ];
        let r = pm3(&input);
        assert_eq!(r.strength, EvidenceStrength::Strong);
        assert_eq!(r.code, "PM3_Strong");
    }

    #[test]
    fn test_pm3_in_cis_does_not_score() {
        // In-cis companion is excluded from PM3 (it's a BP2 case).
        let mut input = ar_input_with_proband(true, false);
        input.companion_variants = vec![cv(true, false, Some(false), true)];
        let r = pm3(&input);
        assert!(!r.met);
    }

    #[test]
    fn test_pm3_common_homozygote_does_not_count() {
        let mut input = ar_input_with_proband(false, true);
        input.gnomad = Some(GnomadData {
            all_af: Some(0.3),
            ..Default::default()
        });
        let result = pm3(&input);
        assert!(result.evaluated);
        assert!(!result.met);
    }

    #[test]
    fn test_pm3_common_variant_in_trans_does_not_count() {
        let mut input = ar_input_with_proband(true, false);
        input.gnomad = Some(GnomadData {
            all_af: Some(0.01),
            ..Default::default()
        });
        input.companion_variants = vec![cv(true, false, Some(true), true)];
        assert!(!pm3(&input).met);
    }

    #[test]
    fn test_pm3_homozygote_without_usable_frequency_is_not_evaluated() {
        let mut input = ar_input_with_proband(false, true);
        input.gnomad = Some(GnomadData::default());
        let result = pm3(&input);
        assert!(!result.met);
        assert!(!result.evaluated);
    }

    #[test]
    fn test_pm3_homozygous_proband_scores_half_a_point_by_default() {
        // A VCF does not say whether the parents are consanguineous, so the default is the lower
        // of Table 1's two values: 0.5 → PM3_Supporting.
        let input = ar_input_with_proband(false, true);
        let r = pm3(&input);
        assert_eq!(r.details["total_points"], serde_json::json!(0.5));
        assert_eq!(r.strength, EvidenceStrength::Supporting);
    }

    #[test]
    fn test_pm3_homozygous_proband_of_unrelated_parents_scores_a_point() {
        let input = ar_input_with_proband(false, true);
        let config = AcmgConfig {
            pm3_non_consanguineous: true,
            ..Default::default()
        };
        let r = pm3_with(&input, &config);
        assert_eq!(r.details["total_points"], serde_json::json!(1.0));
        assert_eq!(r.strength, EvidenceStrength::Moderate);
        assert_eq!(r.code, "PM3");
    }

    /// The setting is about consanguinity, not about the frequency gate: a common allele earns
    /// nothing whichever way it is set.
    #[test]
    fn test_pm3_non_consanguineous_does_not_lift_the_rarity_gate() {
        let input = hom_alt_at(0.3);
        let config = AcmgConfig {
            pm3_non_consanguineous: true,
            ..Default::default()
        };
        assert!(!pm3_with(&input, &config).met);
    }

    #[test]
    fn test_pm3_homozygous_plus_in_trans_p_combines() {
        // Hom-alt (0.5) + in-trans P (1.0) = 1.5 pt → PM3 (Moderate)
        let mut input = ar_input_with_proband(false, true);
        input.companion_variants = vec![cv(true, false, Some(true), true)];
        let r = pm3(&input);
        assert_eq!(r.strength, EvidenceStrength::Moderate);
    }

    #[test]
    fn test_pm3_four_in_trans_p_very_strong() {
        let mut input = ar_input_with_proband(true, false);
        input.companion_variants = vec![
            cv(true, false, Some(true), true),
            cv(true, false, Some(true), true),
            cv(true, false, Some(true), true),
            cv(true, false, Some(true), true),
        ];
        let r = pm3(&input);
        assert_eq!(r.strength, EvidenceStrength::VeryStrong);
        assert_eq!(r.code, "PM3_Very_Strong");
    }

    // ── PM3's frequency contingency (ClinGen SVI PM3 v1.0, "Allele Frequency"; #195) ──────────

    /// A homozygous proband in a gene of recessive disease, with gnomAD saying `af`.
    fn hom_alt_at(af: f64) -> ClassificationInput {
        let mut input = ar_input_with_proband(false, true);
        input.gnomad = Some(GnomadData {
            all_af: Some(af),
            all_ac: Some(((af * 100_000.0).round() as u64).max(1)),
            all_an: Some(100_000),
            ..Default::default()
        });
        input
    }

    /// The same genotype at a rare allele is PM3's case and keeps its points.
    #[test]
    fn test_pm3_is_met_for_a_rare_homozygous_allele() {
        let r = pm3(&hom_alt_at(1e-5));
        assert!(r.met, "{}", r.summary);
        assert_eq!(r.code, "PM3_Supporting");
        assert_eq!(r.details["pm2_rarity"]["met"], serde_json::json!(true));
    }

    /// PM3 asks what PM2 asks, to the digit: 7e-5 is the recessive bar and is inclusive.
    #[test]
    fn test_pm3_follows_the_pm2_bar_exactly() {
        let config = AcmgConfig::default();
        assert_eq!(config.pm2_ar_af_threshold, 7e-5);
        for (af, rare) in [(7e-5, true), (7.1e-5, false), (6.9e-5, true), (1e-3, false)] {
            let input = hom_alt_at(af);
            let pm2 = evaluate_pm2(&input, &config);
            let pm3 = pm3_with(&input, &config);
            assert_eq!(pm2.met, rare, "PM2 at {af}: {}", pm2.summary);
            assert_eq!(pm3.met, rare, "PM3 at {af}: {}", pm3.summary);
        }
    }

    /// A per-gene PM2 threshold is PM2's threshold, so it is PM3's.
    #[test]
    fn test_pm3_follows_a_per_gene_pm2_threshold() {
        let mut config = AcmgConfig::default();
        config.gene_overrides.insert(
            "TEST".to_string(),
            crate::config::GeneOverride {
                mechanism: None,
                ba1_af_threshold: None,
                bs1_af_threshold: None,
                pm2_af_threshold: Some(0.01),
                disabled_criteria: vec![],
                strength_overrides: Default::default(),
                disorders: Default::default(),
            },
        );
        assert!(!pm3(&hom_alt_at(0.005)).met);
        assert!(pm3_with(&hom_alt_at(0.005), &config).met);
    }

    /// No record in gnomAD is "absent", which PM2 reads as rare, so PM3 does too.
    #[test]
    fn test_pm3_treats_a_variant_absent_from_gnomad_as_rare() {
        let mut input = ar_input_with_proband(false, true);
        input.gnomad = None;
        let r = pm3(&input);
        assert!(r.met, "{}", r.summary);
    }

    /// Where PM2 cannot read the frequency, PM3 cannot either, and says so instead of failing
    /// a variant it has not looked at.
    #[test]
    fn test_pm3_is_not_evaluated_where_the_frequency_cannot_be_read() {
        let config = AcmgConfig::default();

        // A gnomAD record with no AF.
        let mut input = ar_input_with_proband(false, true);
        input.gnomad = Some(GnomadData::default());
        let r = pm3_with(&input, &config);
        assert!(!r.met && !r.evaluated, "{}", r.summary);

        // gnomAD rejected the site.
        let mut input = hom_alt_at(1e-5);
        input.gnomad.as_mut().unwrap().filter_ac0 = true;
        let r = pm3_with(&input, &config);
        assert!(!r.met && !r.evaluated, "{}", r.summary);
        assert!(r.summary.contains("AC0"), "{}", r.summary);

        // No gnomAD database is open at all.
        let mut input = hom_alt_at(1e-5);
        input.sources = crate::sources::LoadedSources::default();
        let r = pm3_with(&input, &config);
        assert!(!r.met && !r.evaluated, "{}", r.summary);
    }

    /// A proband who does not carry the variant is reported as that, not as a frequency failure.
    #[test]
    fn test_pm3_reports_a_non_carrier_before_the_frequency() {
        let mut input = ar_input_with_proband(false, false);
        input.gnomad = Some(GnomadData {
            all_af: Some(0.3),
            all_ac: Some(30_000),
            ..Default::default()
        });
        let r = pm3(&input);
        assert!(!r.met);
        assert!(
            r.summary.contains("neither het nor hom-alt"),
            "{}",
            r.summary
        );
        assert!(r.details.get("pm2_rarity").is_none());
    }

    /// The contingency is on the variant on the other allele as well, and a companion that is
    /// too frequent adds nothing, however pathogenic ClinVar calls it.
    #[test]
    fn test_pm3_counts_a_companion_only_if_it_is_rare() {
        let config = AcmgConfig::default();
        let with = |meets_pm2: Option<bool>| {
            let mut input = ar_input_with_proband(true, false);
            input.companion_variants = vec![CompanionVariant {
                meets_pm2,
                hgvsc: Some("c.1521_1523del".into()),
                ..cv(true, false, Some(true), true)
            }];
            pm3_with(&input, &config)
        };

        let rare = with(Some(true));
        assert!(rare.met && rare.code == "PM3", "{}", rare.summary);

        for (state, why) in [(Some(false), "too frequent"), (None, "not assessable")] {
            let r = with(state);
            assert!(!r.met, "{state:?}: {}", r.summary);
            let breakdown = r.details["breakdown"].to_string();
            assert!(
                breakdown.contains(why) && breakdown.contains("c.1521_1523del"),
                "{state:?}: {breakdown}"
            );
        }
    }

    /// Only the companions that are rare are summed.
    #[test]
    fn test_pm3_sums_the_rare_companions_and_leaves_the_frequent_ones_out() {
        let mut input = ar_input_with_proband(true, false);
        let frequent = CompanionVariant {
            meets_pm2: Some(false),
            ..cv(true, false, Some(true), true)
        };
        input.companion_variants = vec![
            cv(true, false, Some(true), true),
            frequent.clone(),
            frequent,
            cv(true, false, Some(true), true),
        ];
        let r = pm3(&input);
        assert_eq!(r.details["total_points"], serde_json::json!(2.0));
        assert_eq!(r.code, "PM3_Strong", "{}", r.summary);
    }

    /// A companion that would score nothing is not reported as skipped for its frequency.
    #[test]
    fn test_pm3_does_not_mention_the_frequency_of_a_companion_that_scores_nothing() {
        let mut input = ar_input_with_proband(true, false);
        input.companion_variants = vec![CompanionVariant {
            meets_pm2: Some(false),
            ..cv(false, false, Some(true), true)
        }];
        let r = pm3(&input);
        assert_eq!(r.details["breakdown"], serde_json::json!([]));
    }

    /// What a companion's stored classification says of its frequency is what its PM3 recorded.
    #[test]
    fn test_companion_rarity_in_result_reads_what_pm3_recorded() {
        let rarity = |met: bool, evaluated: bool| {
            serde_json::json!({"criteria": [
                {"code": "PVS1", "met": true, "evaluated": true},
                {"code": "PM3", "met": false, "evaluated": true,
                 "details": {"pm2_rarity": {"met": met, "evaluated": evaluated}}},
            ]})
        };
        assert_eq!(
            companion_rarity_in_result(Some(&rarity(true, true))),
            Some(true)
        );
        assert_eq!(
            companion_rarity_in_result(Some(&rarity(false, true))),
            Some(false)
        );
        // not evaluated: no verdict, whatever `met` says
        assert_eq!(
            companion_rarity_in_result(Some(&rarity(false, false))),
            None
        );
        // and a PM3 that never asked (not recessive, or the proband does not carry it)
        let asked_nothing = serde_json::json!({"criteria": [
            {"code": "PM3", "met": false, "evaluated": true, "details": {}},
        ]});
        assert_eq!(companion_rarity_in_result(Some(&asked_nothing)), None);
        assert_eq!(
            companion_rarity_in_result(Some(&serde_json::json!({"criteria": []}))),
            None
        );
        assert_eq!(
            companion_rarity_in_result(Some(&serde_json::json!({}))),
            None
        );
        assert_eq!(companion_rarity_in_result(None), None);
        // PM3 is graded: every form of its code is found
        for code in ["PM3_Supporting", "PM3", "PM3_Strong", "PM3_Very_Strong"] {
            let graded = serde_json::json!({"criteria": [
                {"code": code, "met": true, "evaluated": true,
                 "details": {"pm2_rarity": {"met": true, "evaluated": true}}},
            ]});
            assert_eq!(
                companion_rarity_in_result(Some(&graded)),
                Some(true),
                "{code}"
            );
        }
    }

    /// A gene override can disable PM2 or restrengthen it, and PM3 holds the variant to the same
    /// test either way, so the companion's verdict has to survive both: it is read from PM3's
    /// record and not from a criterion that is renamed or gone.
    #[test]
    fn test_companion_rarity_survives_a_gene_override_of_pm2() {
        let companion = |af: f64| {
            let mut input = hom_alt_at(af);
            input.proband_genotype = ar_input_with_proband(true, false).proband_genotype;
            input
        };
        let overridden =
            |disabled: &[&str], strength: Option<(&str, crate::types::EvidenceStrength)>| {
                let mut config = AcmgConfig::default();
                config.gene_overrides.insert(
                    "TEST".to_string(),
                    crate::config::GeneOverride {
                        mechanism: None,
                        ba1_af_threshold: None,
                        bs1_af_threshold: None,
                        pm2_af_threshold: None,
                        disabled_criteria: disabled.iter().map(|c| c.to_string()).collect(),
                        strength_overrides: strength
                            .into_iter()
                            .map(|(code, s)| (code.to_string(), s))
                            .collect(),
                        disorders: Default::default(),
                    },
                );
                config
            };
        for (what, config) in [
            ("no override", AcmgConfig::default()),
            ("PM2 disabled", overridden(&["PM2"], None)),
            (
                "PM2 restrengthened",
                overridden(&[], Some(("PM2", crate::types::EvidenceStrength::Strong))),
            ),
        ] {
            for (af, want) in [(1e-5, Some(true)), (0.05, Some(false))] {
                let result = crate::classify(&companion(af), &config);
                let json = serde_json::to_value(&result).unwrap();
                assert_eq!(
                    companion_rarity_in_result(Some(&json)),
                    want,
                    "{what}, AF {af}: {:?}",
                    result
                        .criteria
                        .iter()
                        .map(|c| c.code.as_str())
                        .collect::<Vec<_>>()
                );
            }
        }
    }

    // ── B7: gene-disease validity gates PM1 ──────────────────────────────

    /// A missense variant sitting in a dense cluster of ClinVar pathogenic
    /// variants: PM1's hotspot condition is satisfied outright.
    fn hotspot_missense(gene: &str) -> ClassificationInput {
        use crate::sa_extract::{ClinvarProteinData, ClinvarProteinVariant};
        let neighbours = (1..=4)
            .map(|i| ClinvarProteinVariant {
                pos: 100 + i,
                ref_aa: "A".into(),
                alt_aa: "V".into(),
                sig: "Pathogenic".into(),
                n: 2,
            })
            .collect();
        ClassificationInput {
            consequences: vec![Consequence::MissenseVariant],
            impact: Impact::Moderate,
            gene_symbol: Some(gene.to_string()),
            protein_position: Some(100),
            amino_acids: Some(("A".into(), "T".into())),
            clinvar_protein: Some(std::sync::Arc::new(ClinvarProteinData {
                protein_variants: neighbours,
                benign_indexed: true,
                ..Default::default()
            })),
            ..minimal_input()
        }
    }

    #[test]
    fn test_pm1_fires_on_a_hotspot_without_a_gene_disease_source() {
        assert!(evaluate_pm1(&hotspot_missense("ARMC9"), &AcmgConfig::default()).met);
    }

    #[test]
    fn test_pm1_blocked_when_clingen_curated_the_gene_as_invalid() {
        // The cluster PM1 reads is made of ClinVar assertions in a gene whose
        // disease relationship curation declined to accept. Counting them as
        // evidence of a critical region assumes the conclusion.
        let mut input = hotspot_missense("ARMC9");
        input.omim = Some(OmimData {
            mim_number: Some(0),
            phenotypes: Some(vec![
                "some proposed disease (ClinGen Disputed/AD, MONDO:0000001)".into(),
            ]),
        });
        let r = evaluate_pm1(&input, &AcmgConfig::default());
        assert!(!r.met);
        assert!(!r.evaluated);
        assert!(
            r.summary.contains("no_valid_gene_disease_relationship"),
            "got: {}",
            r.summary
        );
    }

    #[test]
    fn test_pm1_fires_for_a_gene_the_source_lists() {
        let mut input = hotspot_missense("BRCA1");
        input.omim = Some(OmimData {
            mim_number: Some(0),
            phenotypes: Some(vec![
                "hereditary breast cancer (ClinGen Definitive/AD)".into()
            ]),
        });
        assert!(evaluate_pm1(&input, &AcmgConfig::default()).met);
    }

    #[test]
    fn test_pm1_survives_for_a_gene_clingen_has_not_curated() {
        let mut input = hotspot_missense("SPAST");
        input.omim = None;
        assert!(evaluate_pm1(&input, &AcmgConfig::default()).met);
    }

    // ── PM1's "without benign variation" half ────────────────────────────

    /// Add `n` benign missense entries inside PM1's window.
    fn with_benign_neighbours(mut input: ClassificationInput, n: u64) -> ClassificationInput {
        use crate::sa_extract::ClinvarProteinVariant;
        let cpd =
            std::sync::Arc::make_mut(input.clinvar_protein.as_mut().expect("helper builds one"));
        for i in 0..n {
            cpd.protein_variants.push(ClinvarProteinVariant {
                pos: 100 + i,
                ref_aa: "A".into(),
                alt_aa: "G".into(),
                sig: if i % 2 == 0 {
                    "Benign".into()
                } else {
                    "Likely_benign".into()
                },
                n: 1,
            });
        }
        input
    }

    #[test]
    fn test_pm1_does_not_fire_where_clinvar_has_benign_variation() {
        // Richards 2015 asks for a hot spot "without benign variation". The
        // pathogenic cluster is untouched; what changes is that the same window
        // has been looked at from the other side too.
        let input = with_benign_neighbours(hotspot_missense("CHD7"), 1);
        let r = evaluate_pm1(&input, &AcmgConfig::default());
        assert!(!r.met);
        assert!(r.evaluated, "declined on the evidence, not for lack of it");
        assert!(
            r.summary.contains("without benign variation"),
            "got: {}",
            r.summary
        );
    }

    #[test]
    fn test_pm1_benign_tolerance_is_configurable() {
        let input = with_benign_neighbours(hotspot_missense("CHD7"), 2);
        let tolerant = AcmgConfig {
            pm1_max_benign_in_window: 2,
            ..AcmgConfig::default()
        };
        assert!(evaluate_pm1(&input, &tolerant).met);
        let strict = AcmgConfig {
            pm1_max_benign_in_window: 1,
            ..AcmgConfig::default()
        };
        assert!(!evaluate_pm1(&input, &strict).met);
    }

    #[test]
    fn test_pm1_benign_test_is_skipped_for_an_index_without_benign_entries() {
        // An older `.oga` has no benign entries because the builder never wrote
        // them, not because the gene has none. Testing anyway would pass every
        // window and read as evidence that was never gathered.
        let mut input = hotspot_missense("CHD7");
        std::sync::Arc::make_mut(input.clinvar_protein.as_mut().unwrap()).benign_indexed = false;
        let r = evaluate_pm1(&input, &AcmgConfig::default());
        assert!(r.met);
        assert!(
            r.details.get("nearby_benign_count").is_none(),
            "must not report a count it could not measure"
        );
    }

    #[test]
    fn test_pm1_benign_test_excludes_the_variants_own_clinvar_record() {
        // The index is ClinVar. A variant ClinVar calls benign is one of its
        // own benign neighbours, and letting that veto PM1 would be the
        // variant's ClinVar label deciding its own classification - the same
        // circularity the self-match exclusion removed from PS1.
        use crate::sa_extract::ClinvarData;
        let mut input = with_benign_neighbours(hotspot_missense("CHD7"), 1);
        input.clinvar = Some(ClinvarData {
            significance: Some(vec!["Benign".into()]),
            ..Default::default()
        });
        assert!(evaluate_pm1(&input, &AcmgConfig::default()).met);

        let circular = AcmgConfig {
            exclude_self_from_clinvar_evidence: false,
            ..AcmgConfig::default()
        };
        assert!(!evaluate_pm1(&input, &circular).met);
    }

    #[test]
    fn test_pm1_ignores_benign_variation_outside_the_window() {
        use crate::sa_extract::ClinvarProteinVariant;
        let mut input = hotspot_missense("CHD7");
        let window = AcmgConfig::default().pm1_hotspot_window;
        std::sync::Arc::make_mut(input.clinvar_protein.as_mut().unwrap())
            .protein_variants
            .push(ClinvarProteinVariant {
                pos: 100 + window + 1,
                ref_aa: "A".into(),
                alt_aa: "G".into(),
                sig: "Benign".into(),
                n: 1,
            });
        assert!(evaluate_pm1(&input, &AcmgConfig::default()).met);
    }

    // ── Inheritance is read from ClinGen's curated field ──

    /// A variant at `af` in a gene with these phenotypes, the labels of which say
    /// nothing about inheritance.
    fn at_in_gene(af: f64, phenotypes: &[&str]) -> ClassificationInput {
        let mut input = make_input(
            vec![Consequence::MissenseVariant],
            Some(GnomadData {
                all_af: Some(af),
                all_ac: Some(2),
                ..Default::default()
            }),
        );
        input.omim = Some(OmimData {
            mim_number: None,
            phenotypes: Some(phenotypes.iter().map(|s| s.to_string()).collect()),
        });
        input
    }

    /// PAH's ClinGen curation is "phenylketonuria", tagged AR. The label does not
    /// say recessive, and before the tag was read PM2 applied the dominant threshold to
    /// it and withheld PM2 from every variant between 4e-5 and 7e-5.
    #[test]
    fn test_pm2_takes_the_recessive_bar_from_the_curated_tag() {
        let config = AcmgConfig::default();
        let ar = evaluate_pm2(
            &at_in_gene(
                6e-5,
                &["phenylketonuria (ClinGen Definitive/AR, MONDO:0009861)"],
            ),
            &config,
        );
        assert!(ar.met, "{}", ar.summary);
        assert_eq!(ar.details["inheritance_basis"], serde_json::json!("AR"));

        // The same frequency in an AD gene is above its threshold.
        let ad = evaluate_pm2(
            &at_in_gene(
                6e-5,
                &["Kabuki syndrome 1 (ClinGen Definitive/AD, MONDO:0008624)"],
            ),
            &config,
        );
        assert!(!ad.met, "{}", ad.summary);
        assert_eq!(
            ad.details["inheritance_basis"],
            serde_json::json!("AD_or_unknown")
        );
    }

    #[test]
    fn test_pm2_a_gene_that_is_both_takes_the_strict_bar() {
        // A gene with an AD disease and an AR one is not "recessive only". The
        // per-disorder results answer each; the headline stays cautious.
        let result = evaluate_pm2(
            &at_in_gene(
                6e-5,
                &[
                    "breast cancer (ClinGen Definitive/AD, MONDO:1)",
                    "Fanconi anemia (ClinGen Definitive/AR, MONDO:2)",
                ],
            ),
            &AcmgConfig::default(),
        );
        assert!(!result.met, "{}", result.summary);
        assert_eq!(
            result.details["inheritance_basis"],
            serde_json::json!("AD_or_unknown")
        );
    }

    #[test]
    fn test_pm2_x_linked_and_semidominant_genes_take_the_strict_bar() {
        // `XL` does not say dominant or recessive, and `SD` is dominant as well
        // as recessive: neither is "recessive only".
        for code in ["XL", "SD", "MT", "UD"] {
            let phenotype = format!("a disease (ClinGen Definitive/{code}, MONDO:1)");
            let result = evaluate_pm2(
                &at_in_gene(6e-5, &[phenotype.as_str()]),
                &AcmgConfig::default(),
            );
            assert!(!result.met, "{code}: {}", result.summary);
        }
    }

    #[test]
    fn test_pm3_recognises_a_recessive_gene_by_its_curated_inheritance() {
        let mut input = make_input(vec![Consequence::MissenseVariant], None);
        input.omim = Some(OmimData {
            mim_number: None,
            phenotypes: Some(vec![
                "phenylketonuria (ClinGen Definitive/AR, MONDO:0009861)".into(),
            ]),
        });
        let result = pm3(&input);
        assert_eq!(result.details["is_recessive_gene"], serde_json::json!(true));

        input.omim = Some(OmimData {
            mim_number: None,
            phenotypes: Some(vec![
                "Kabuki syndrome 1 (ClinGen Definitive/AD, MONDO:0008624)".into(),
            ]),
        });
        let result = pm3(&input);
        assert_eq!(
            result.details["is_recessive_gene"],
            serde_json::json!(false)
        );
    }
}
