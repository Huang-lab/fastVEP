use fastvep_core::Consequence;

use crate::config::AcmgConfig;
use crate::sa_extract::{ClassificationInput, CompanionClass, CompanionVariant};
use crate::sources::Survey;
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
        super::de_novo::evaluate_pm6(input, config),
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
        let survey = input.sources.gnomad_survey();
        if let Some(survey) = survey {
            details.insert("gnomad_survey".into(), serde_json::json!(survey));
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
            // gnomAD's exomes reach the exons and a little beyond, and a variant in the rest of the
            // genome has no record there, rare or not. Neither has one outside what somebody cut the
            // database to, where gnomAD may have looked: the reason says what the database shows.
            _ if survey == Some(Survey::NotShown) => (
                false,
                false,
                format!(
                    "PM2 not evaluated: no gnomAD record, and the database has none nearby that shows that gnomAD looked at this place in {} chromosomes or more, so the absence says nothing about the frequency (inheritance={})",
                    config.min_an_for_frequency_criteria, inheritance_basis
                ),
            ),
            _ if survey == Some(Survey::CannotSay) => (
                true,
                true,
                format!(
                    "Absent in gnomAD: no record at this position/allele, in a database that cannot show whether gnomAD looked there (inheritance={}, treating as absent per pm2_absent_when_no_record)",
                    inheritance_basis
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

/// PM3: For recessive disorders, detected in trans with a pathogenic variant.
///
/// Scored by the points of ClinGen's recommendation (**SVI PM3 v1.0**, Table 1, updated April 21,
/// 2025), which are given to a *proband*: "each proband is awarded a point value based upon phasing of
/// the two variants in question (confirmed in trans versus unknown) and classification of the variant
/// on the other allele", and "the combined point value of all proband occurrences is then summed". A
/// run has one proband, so it has one observation, and the points are those of the one that says most.
/// They were summed over the variants of the proband, and a child with the assessed variant and two
/// others in trans with it was PM3 at Strong, which the recommendation gives to two families.
///
/// | The proband | Points |
/// |----------|--------|
/// | Confirmed in trans with a **Pathogenic** or **Likely Pathogenic** variant | 1.0 |
/// | Phase unknown, with a Pathogenic one | 0.5 |
/// | Phase unknown, with a Likely Pathogenic one | 0.25 |
/// | Homozygous, consanguinity unknown or present | 0.5 |
/// | Homozygous, parents not consanguineous ([`AcmgConfig::pm3_non_consanguineous`]) | 1.0 |
///
/// At 1.0 PM3 is Moderate and at 0.5 it is Supporting. Strong (2.0) and Very Strong (4.0) take more
/// probands, which are for whoever has them to add up.
///
/// Two rows of Table 1 are not scored. A VUS companion in trans (0.25 points, at most 0.5) would need
/// a classification of the companion that a ClinVar label of uncertain significance is too weak to
/// give. And the table's "max point 0.5 per family" for a consanguineous homozygote never binds,
/// because one proband is one occurrence.
///
/// A companion in cis is BP2's and not PM3's. PM3 needs an autosomal recessive disease in the gene's
/// annotation (ClinGen's curated `AR` or `SD`, or the words of an OMIM phenotype). OMIM's "X-linked
/// recessive" is not one: a boy's one X is written `1/1` as well as `1`, and he was scored as homozygous.
///
/// The assessed allele must also meet PM2's rarity threshold (ClinGen SVI PM3 v1.0,
/// "Allele Frequency"). Without it a homozygous proband earned 0.5 points on a common
/// allele that BA1 was calling benign (#195). The raw PM2 result is used, so turning PM2
/// off as evidence does not turn the rarity test off.
///
/// The recommendation asks the same of "the variant presumably on the other allele" ("contingent
/// on the allele frequency of the variant being assessed and the variant presumably on the other
/// allele both being sufficiently rare (meets PM2 threshold)", and Table 1: "All variants should be
/// sufficiently rare (meet PM2 specification)"), so a companion scores only if it meets PM2 too
/// ([`companion_meets_pm2`]): a common pathogenic allele is in trans with something in many
/// carriers by chance, which is what the contingency guards. A companion whose frequency could not
/// be read is withheld as well, because neither its rarity nor the lack of it is evidence.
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
        .is_some_and(|o| o.has_autosomal_recessive_disease());
    details.insert("is_recessive_gene".into(), serde_json::json!(is_recessive));

    if !is_recessive {
        return pm3_not_met(
            true,
            "Gene does not have autosomal recessive inheritance (PM3 requires recessive disorder)"
                .to_string(),
            details,
        );
    }

    let proband = input.proband_genotype.as_ref();
    let proband_het = proband.is_some_and(|g| g.is_het());
    let proband_hom_alt = proband.is_some_and(|g| g.is_hom_alt());
    details.insert("proband_het".into(), serde_json::json!(proband_het));
    details.insert("proband_hom_alt".into(), serde_json::json!(proband_hom_alt));

    if !proband_het && !proband_hom_alt {
        let (evaluated, summary) = match proband {
            None => (
                false,
                "Proband genotype not available; PM3 reads the genotypes of the sample that --proband names",
            ),
            Some(genotype) if genotype.uncalled > 0 => {
                (false, "Proband's genotype was not called in full")
            }
            Some(_) => (
                true,
                "Proband is neither het nor hom-alt for this variant (PM3 requires presence)",
            ),
        };
        return pm3_not_met(evaluated, summary.to_string(), details);
    }

    // SVI's rarity requirement also applies to homozygotes. Use the raw PM2
    // result so disabling PM2 as evidence does not disable the rarity test.
    details.insert(
        "pm2_rarity".into(),
        serde_json::json!({
            "met": pm2.met,
            "evaluated": pm2.evaluated,
            "summary": pm2.summary,
        }),
    );
    if !pm2.met {
        return pm3_not_met(
            pm2.evaluated,
            format!(
                "PM3 requires the assessed allele to meet the PM2 rarity threshold: {}",
                pm2.summary
            ),
            details,
        );
    }

    if config
        .named_trio()
        .is_some_and(|trio| super::de_novo::homozygous_for_what_neither_parent_has(input, trio))
    {
        return pm3_not_met(
            false,
            "Proband is homozygous for a variant that neither parent has: one of the genotypes is wrong"
                .to_string(),
            details,
        );
    }

    let mut points: f64 = 0.0;
    let mut breakdown: Vec<String> = Vec::new();

    // A homozygous proband scores 1.0 where the parents are known not to be consanguineous and 0.5
    // otherwise (Table 1; the recommendation's text drops the default to 0.5 "as a rare homozygous
    // occurrence may be due to consanguinity"). A VCF cannot say, so the setting carries it and the
    // default is the lower value.
    if proband_hom_alt {
        points = if config.pm3_non_consanguineous {
            1.0
        } else {
            0.5
        };
        breakdown.push(format!("homozygous_proband: {points:.2}"));
    }

    // Whether a companion whose frequency cannot be read would have added to them.
    let mut undecided = false;
    for companion in &input.companion_variants.found {
        let Some((label, worth)) = companion_points(companion) else {
            continue;
        };
        let name = &companion.name;
        match companion_meets_pm2(companion, input, config) {
            Some(true) => {
                let evidence = match companion.phase {
                    Some(phase) => format!(", in trans by {}", phase.evidence.describe()),
                    None => String::new(),
                };
                breakdown.push(format!("{label}({name}): {worth:.2}{evidence}"));
                points = points.max(worth);
            }
            Some(false) => {
                breakdown.push(format!("skipped({name}): too frequent (does not meet PM2)"))
            }
            None => {
                undecided |= worth >= 0.5;
                breakdown.push(format!("skipped({name}): frequency not assessable"));
            }
        }
    }

    details.insert("total_points".into(), serde_json::json!(points));
    details.insert("breakdown".into(), serde_json::json!(breakdown));
    let breakdown = breakdown.join("; ");

    let (code, strength) = if points >= 1.0 {
        ("PM3", EvidenceStrength::Moderate)
    } else if points >= 0.5 {
        ("PM3_Supporting", EvidenceStrength::Supporting)
    } else {
        let (evaluated, summary) = if !input.companion_variants.complete {
            (
                false,
                "The proband's other variants of the gene were not all looked up in ClinVar"
                    .to_string(),
            )
        } else if undecided {
            (
                false,
                format!("PM3 rests on a companion variant of unknown frequency ({breakdown})"),
            )
        } else if points > 0.0 {
            (
                true,
                format!("PM3 points = {points:.2}, below the 0.5 of PM3_Supporting ({breakdown})"),
            )
        } else {
            (
                true,
                "PM3 points = 0; no qualifying compound-het / homozygous observation".to_string(),
            )
        };
        return pm3_not_met(evaluated, summary, details);
    };

    EvidenceCriterion {
        code: code.to_string(),
        direction: EvidenceDirection::Pathogenic,
        strength,
        default_strength: EvidenceStrength::Moderate,
        met: true,
        evaluated: true,
        summary: format!(
            "PM3 v1.0 points = {points:.2} → {} ({breakdown})",
            strength.as_str()
        ),
        details: serde_json::Value::Object(details),
    }
}

/// What one companion is worth to PM3, from SVI's Table 1: its label for the breakdown and its points,
/// or `None` for one in cis, or that ClinVar calls neither Pathogenic nor Likely pathogenic.
///
/// Confirmed in trans, Pathogenic and Likely pathogenic score alike (1.0): the recommendation says
/// "P/LP being weighted equally if confirmed in trans". With the phase unknown they differ (0.5 and
/// 0.25), because the pair may not be in trans.
fn companion_points(companion: &CompanionVariant) -> Option<(&'static str, f64)> {
    let in_trans = companion.phase.map(|phase| phase.in_trans);
    match (in_trans, companion.clinvar.companion_class()?) {
        (Some(true), CompanionClass::Pathogenic) => Some(("trans+P", 1.0)),
        (Some(true), CompanionClass::LikelyPathogenic) => Some(("trans+LP", 1.0)),
        (None, CompanionClass::Pathogenic) => Some(("unphased+P", 0.5)),
        (None, CompanionClass::LikelyPathogenic) => Some(("unphased+LP", 0.25)),
        (Some(false), _) => None,
    }
}

/// Whether the variant on the other allele is as rare as PM2 wants the assessed one to be, by the
/// threshold of the gene and of the disease that the assessed one is held to. `None` when its
/// frequency cannot be read.
fn companion_meets_pm2(
    companion: &CompanionVariant,
    input: &ClassificationInput,
    config: &AcmgConfig,
) -> Option<bool> {
    let pm2 = evaluate_pm2(
        &ClassificationInput {
            gnomad: companion.gnomad.clone(),
            clinvar: Some(companion.clinvar.clone()),
            sources: companion.sources,
            ..input.clone()
        },
        config,
    );
    pm2.evaluated.then_some(pm2.met)
}

fn pm3_not_met(
    evaluated: bool,
    summary: String,
    details: serde_json::Map<String, serde_json::Value>,
) -> EvidenceCriterion {
    EvidenceCriterion {
        code: "PM3".to_string(),
        direction: EvidenceDirection::Pathogenic,
        strength: EvidenceStrength::Moderate,
        default_strength: EvidenceStrength::Moderate,
        met: false,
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

    /// A missing record says nothing where gnomAD did not look. ClinVar's own frequency still does,
    /// and so does a record that is there, whatever is around it.
    #[test]
    fn test_pm2_reads_no_absence_where_gnomad_did_not_look() {
        let config = AcmgConfig::default();
        let pm2 = |gnomad: Option<f64>, clinvar: Option<f64>| {
            let record = |af| GnomadData {
                all_af: Some(af),
                ..Default::default()
            };
            let mut input = make_input(vec![Consequence::IntronVariant], gnomad.map(record));
            input.clinvar = Some(ClinvarData {
                af_tgp: clinvar,
                ..Default::default()
            });
            let all = crate::sources::LoadedSources::all();
            input.sources = all.with_gnomad_survey(Survey::NotShown);
            let result = evaluate_pm2(&input, &config);
            (result.evaluated, result.met, result.summary)
        };
        let not_shown = "none nearby that shows that gnomAD looked at this place in 2000";
        for (gnomad, clinvar, (evaluated, met, says)) in [
            (None, None, (false, false, not_shown)),
            (None, Some(0.00001), (false, false, not_shown)),
            (
                None,
                Some(0.0113),
                (true, false, "ClinVar population AF=0.0113"),
            ),
            (Some(0.00001), None, (true, true, "Rare in gnomAD")),
            (Some(0.01), None, (true, false, "Not rare enough in gnomAD")),
        ] {
            let (was_evaluated, was_met, summary) = pm2(gnomad, clinvar);
            assert_eq!((was_evaluated, was_met), (evaluated, met), "{summary}");
            assert!(summary.contains(says), "{summary}");
        }
    }

    /// What a missing record rests on is in the evidence, for a reader and for a program: the same
    /// words were written of a place that gnomAD had looked at and of one in a database that cannot say.
    #[test]
    fn test_pm2_says_what_the_absence_rests_on() {
        let pm2 = |survey: Option<Survey>| {
            let mut input = make_input(vec![Consequence::MissenseVariant], None);
            if let Some(survey) = survey {
                input.sources = input.sources.with_gnomad_survey(survey);
            }
            evaluate_pm2(&input, &AcmgConfig::default())
        };
        let on_its_word = "cannot show whether gnomAD looked";
        for (survey, met, word, warned) in [
            (None, true, serde_json::Value::Null, false),
            (Some(Survey::Looked), true, "looked".into(), false),
            (Some(Survey::CannotSay), true, "cannot_say".into(), true),
            (Some(Survey::NotShown), false, "not_shown".into(), false),
        ] {
            let result = pm2(survey);
            assert_eq!((result.met, result.evaluated), (met, met), "{survey:?}");
            assert_eq!(result.details["gnomad_survey"], word, "{survey:?}");
            let says = result.summary.contains(on_its_word);
            assert_eq!(says, warned, "{survey:?}: {}", result.summary);
        }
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
                pm2_af_threshold: Some(0.001),
                ..Default::default()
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

    use crate::test_support::{companion, companions, genotype};

    fn ar_input_with_proband(het: bool, hom_alt: bool) -> ClassificationInput {
        let mut input = make_input(vec![Consequence::MissenseVariant], None);
        input.omim = Some(OmimData {
            mim_number: None,
            phenotypes: Some(vec!["Cystic fibrosis, autosomal recessive".to_string()]),
        });
        let copies = u32::from(het) + 2 * u32::from(hom_alt);
        input.proband_genotype = Some(genotype(copies, 2 - copies));
        input
    }

    /// A proband with one copy of the assessed variant and these others beside it.
    fn het_with(found: Vec<CompanionVariant>) -> ClassificationInput {
        let mut input = ar_input_with_proband(true, false);
        input.companion_variants = companions(found);
        input
    }

    /// `companion` at another allele frequency.
    fn at_frequency(companion: CompanionVariant, af: Option<f64>) -> CompanionVariant {
        CompanionVariant {
            gnomad: Some(GnomadData {
                all_af: af,
                ..Default::default()
            }),
            ..companion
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
        let r = pm3(&het_with(vec![companion("Pathogenic", Some(true))]));
        assert!(r.met);
        assert_eq!(r.strength, EvidenceStrength::Moderate);
        assert_eq!(r.code, "PM3");
        assert!(
            r.summary.contains("in trans by phased genotypes"),
            "{}",
            r.summary
        );
    }

    /// SVI Table 1: "P/LP being weighted equally if confirmed in trans", and its worked example
    /// scores a Likely pathogenic partner in trans at 1.0. The code gave it 0.5.
    #[test]
    fn test_pm3_in_trans_lp_scores_as_pathogenic() {
        let r = pm3(&het_with(vec![companion("Likely_pathogenic", Some(true))]));
        assert_eq!(r.details["total_points"], serde_json::json!(1.0));
        assert_eq!(r.strength, EvidenceStrength::Moderate);
        assert_eq!(r.code, "PM3");
    }

    #[test]
    fn test_pm3_unphased_lp_is_a_quarter_point_and_not_met_alone() {
        let r = pm3(&het_with(vec![companion("Likely_pathogenic", None)]));
        assert_eq!(r.details["total_points"], serde_json::json!(0.25));
        assert!(!r.met, "0.25 is below PM3_Supporting's 0.5: {}", r.summary);
        assert!(r.evaluated, "{}", r.summary);
        assert!(r.summary.contains("0.25"), "{}", r.summary);
    }

    #[test]
    fn test_pm3_companion_that_is_neither_class_adds_nothing() {
        let r = pm3(&het_with(vec![companion(
            "Uncertain_significance",
            Some(true),
        )]));
        assert!(!r.met);
        assert_eq!(r.details["breakdown"], serde_json::json!([]));
    }

    #[test]
    fn test_pm3_unphased_pathogenic_supporting() {
        // 1 phase-unknown + Pathogenic = 0.5 pt → PM3_Supporting
        let r = pm3(&het_with(vec![companion("Pathogenic", None)]));
        assert_eq!(r.strength, EvidenceStrength::Supporting);
        assert_eq!(r.code, "PM3_Supporting");
    }

    /// "Each proband is awarded a point value", and the values are summed over probands. The variants
    /// of one proband were summed, so four of them in trans were PM3 at Very Strong, which the
    /// recommendation gives to four families.
    #[test]
    fn test_pm3_scores_a_proband_and_not_each_of_its_variants() {
        let in_trans = || companion("Pathogenic", Some(true));
        let unphased = || companion("Likely_pathogenic", None);
        for (found, points) in [
            (vec![in_trans(), in_trans()], 1.0),
            (vec![in_trans(), in_trans(), in_trans(), in_trans()], 1.0),
            // the one that says most counts, wherever it is among them
            (vec![unphased(), in_trans(), unphased()], 1.0),
            (vec![unphased(), companion("Pathogenic", None)], 0.5),
            (vec![unphased(), unphased()], 0.25),
        ] {
            let r = pm3(&het_with(found));
            assert_eq!(r.details["total_points"], serde_json::json!(points));
            assert!(r.strength != EvidenceStrength::Strong, "{}", r.summary);
        }
    }

    #[test]
    fn test_pm3_in_cis_does_not_score() {
        // In-cis companion is excluded from PM3 (it's a BP2 case).
        let r = pm3(&het_with(vec![companion("Pathogenic", Some(false))]));
        assert!(!r.met && r.evaluated, "{}", r.summary);
    }

    /// A proband with one copy of the variant has no other of the gene only if all of them were
    /// looked up. PM3 was evaluated, and not met, for every heterozygote of a run without ClinVar.
    #[test]
    fn test_pm3_is_not_evaluated_where_the_companions_were_not_all_looked_up() {
        let mut input = het_with(vec![]);
        assert!(pm3(&input).evaluated, "ClinVar has nothing on the others");
        input.companion_variants.complete = false;
        let r = pm3(&input);
        assert!(!r.met && !r.evaluated, "{}", r.summary);

        // what was found is still found
        input.companion_variants.found = vec![companion("Pathogenic", Some(true))];
        assert!(pm3(&input).met);
        // and a homozygote needs no companion
        let homozygote = ar_input_with_proband(false, true);
        assert!(!homozygote.companion_variants.complete);
        assert!(pm3(&homozygote).met);
    }

    #[test]
    fn test_pm3_is_not_evaluated_for_a_genotype_that_was_not_called_in_full() {
        for (copies, uncalled) in [(0, 2), (1, 1)] {
            let mut input = ar_input_with_proband(true, false);
            input.proband_genotype = Some(crate::sa_extract::GenotypeInfo {
                uncalled,
                ..genotype(copies, 0)
            });
            let r = pm3(&input);
            assert!(!r.met && !r.evaluated, "{copies}: {}", r.summary);
        }
        // a male's one X was, and is neither
        let mut input = ar_input_with_proband(true, false);
        input.proband_genotype = Some(genotype(1, 0));
        let r = pm3(&input);
        assert!(!r.met && r.evaluated, "{}", r.summary);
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
        input.companion_variants = companions(vec![companion("Pathogenic", Some(true))]);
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
                pm2_af_threshold: Some(0.01),
                ..Default::default()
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
        let with = |af| {
            pm3(&het_with(vec![at_frequency(
                companion("Pathogenic", Some(true)),
                af,
            )]))
        };

        let rare = with(Some(1e-5));
        assert!(rare.met && rare.code == "PM3", "{}", rare.summary);

        // One whose frequency is not known may be the rare one that PM3 is about.
        for (af, why, evaluated) in [
            (Some(0.05), "too frequent", true),
            (None, "not assessable", false),
        ] {
            let r = with(af);
            assert!(!r.met, "{af:?}: {}", r.summary);
            assert_eq!(r.evaluated, evaluated, "{af:?}: {}", r.summary);
            let breakdown = r.details["breakdown"].to_string();
            assert!(
                breakdown.contains(why) && breakdown.contains("c.1521_1523del"),
                "{af:?}: {breakdown}"
            );
        }
    }

    /// One that gnomAD has no record of is absent and rare, unless gnomAD could not be read for it or
    /// did not look at its place.
    #[test]
    fn test_pm3_reads_a_companion_that_gnomad_lacks_as_pm2_does() {
        let lacking = |sources| CompanionVariant {
            gnomad: None,
            sources,
            ..companion("Pathogenic", Some(true))
        };
        let all = crate::sources::LoadedSources::all();
        assert!(pm3(&het_with(vec![lacking(all)])).met);
        let gnomad = crate::sources::Source::Gnomad;
        for unknown in [
            all.without_answer(gnomad),
            all.with_gnomad_survey(Survey::NotShown),
        ] {
            let r = pm3(&het_with(vec![lacking(unknown)]));
            assert!(!r.met && !r.evaluated, "{}", r.summary);
        }
    }

    /// The frequent ones are left out, and the rare one beside them counts.
    #[test]
    fn test_pm3_counts_the_rare_companion_beside_the_frequent_ones() {
        let frequent = || at_frequency(companion("Pathogenic", Some(true)), Some(0.05));
        let r = pm3(&het_with(vec![
            frequent(),
            companion("Pathogenic", None),
            frequent(),
        ]));
        assert_eq!(r.details["total_points"], serde_json::json!(0.5));
        assert_eq!(r.code, "PM3_Supporting", "{}", r.summary);
    }

    /// A companion that would score nothing is not reported as skipped for its frequency.
    #[test]
    fn test_pm3_does_not_mention_the_frequency_of_a_companion_that_scores_nothing() {
        let r = pm3(&het_with(vec![at_frequency(
            companion("Benign", Some(true)),
            Some(0.05),
        )]));
        assert_eq!(r.details["breakdown"], serde_json::json!([]));
    }

    /// The companion is held to the threshold that the assessed variant is held to: the gene's own,
    /// whether or not PM2 is a criterion there, and the disease's in a gene that has several.
    #[test]
    fn test_pm3_holds_a_companion_to_the_threshold_of_the_assessed_variant() {
        let overridden = |disabled: &[&str], threshold| {
            let mut config = AcmgConfig::default();
            config.gene_overrides.insert(
                "TEST".to_string(),
                crate::config::GeneOverride {
                    pm2_af_threshold: threshold,
                    disabled_criteria: disabled.iter().map(|c| c.to_string()).collect(),
                    ..Default::default()
                },
            );
            config
        };
        let met = |af, config: &AcmgConfig| {
            let found = vec![at_frequency(companion("Pathogenic", Some(true)), Some(af))];
            pm3_with(&het_with(found), config).met
        };
        // the recessive bar, 7e-5
        assert!(met(6e-5, &AcmgConfig::default()));
        assert!(!met(8e-5, &AcmgConfig::default()));
        assert!(met(0.005, &overridden(&[], Some(0.01))));
        assert!(met(6e-5, &overridden(&["PM2"], None)));
        assert!(!met(0.05, &overridden(&["PM2"], None)));

        // a gene with a dominant and a recessive disease: 6e-5 is rare for the recessive one only
        let mut input = het_with(vec![at_frequency(
            companion("Pathogenic", Some(true)),
            Some(6e-5),
        )]);
        input.omim = Some(OmimData {
            mim_number: None,
            phenotypes: Some(vec![
                "one disease (ClinGen Definitive/AD, MONDO:0000001)".into(),
                "another disease (ClinGen Definitive/AR, MONDO:0000002)".into(),
            ]),
        });
        let result = crate::classify(&input, &AcmgConfig::default());
        let pm3_met = |criteria: &[EvidenceCriterion]| {
            criteria.iter().any(|c| c.met && c.code.starts_with("PM3"))
        };
        assert!(!pm3_met(&result.criteria), "the gene as a whole");
        let recessive = result.per_disorder.iter().find(|d| d.inheritance == "AR");
        assert!(pm3_met(&recessive.unwrap().result.criteria));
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

    /// A boy's one X is written `1/1` as well as `1`. He has no second copy of the gene and is not
    /// homozygous for the variant, and OMIM calls the disease recessive.
    #[test]
    fn test_pm3_is_for_autosomal_recessive_diseases() {
        let homozygote_in = |phenotype: &str| {
            let mut input = ar_input_with_proband(false, true);
            input.omim = Some(OmimData {
                mim_number: None,
                phenotypes: Some(vec![phenotype.into()]),
            });
            pm3(&input)
        };
        let x_linked = homozygote_in("Hemophilia A, 306700 (3), X-linked recessive");
        assert!(x_linked.evaluated && !x_linked.met, "{x_linked:?}");
        let autosomal = homozygote_in("Cystic fibrosis, 219700 (3), Autosomal recessive");
        assert_eq!(autosomal.code, "PM3_Supporting");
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
