pub(crate) mod frequency_gate;
pub(crate) use frequency_gate::{FREQUENCY_BLOCKED_SITE_LEVEL, FREQUENCY_BLOCKED_WOULD_BE_BENIGN};
pub mod benign_standalone;
pub mod benign_strong;
pub mod benign_supporting;
mod de_novo;
pub(crate) mod gene_disease;
pub mod pathogenic_moderate;
pub mod pathogenic_strong;
pub mod pathogenic_supporting;
pub mod pvs1;

/// A criterion's code without its graded suffix: `PM3` for `PM3_Supporting` and `PS4` for
/// `PS4_Moderate`. Graded codes are built by joining the base to the strength with `_`, which is
/// also what a gene override does when it restrengthens a criterion (`push_with_overrides`).
pub(crate) fn base_code(code: &str) -> &str {
    code.split('_').next().unwrap_or(code)
}

use crate::config::AcmgConfig;
use crate::sa_extract::ClassificationInput;
use crate::types::{EvidenceCriterion, EvidenceStrength};
use fastvep_core::HgvsPlacement;

/// How a criterion reports where HGVS placed the change, in its `details`.
pub(crate) fn placement_detail(placement: HgvsPlacement) -> serde_json::Value {
    match placement {
        HgvsPlacement::Intronic { offset } => {
            serde_json::json!({ "kind": "intronic", "offset": offset })
        }
        HgvsPlacement::Exonic { in_frame } => {
            serde_json::json!({ "kind": "exonic", "in_frame": in_frame })
        }
        HgvsPlacement::Spans => serde_json::json!({ "kind": "spans" }),
    }
}

/// Evaluate every ACMG-AMP criterion and return the full list: 28, or 26 when
/// `use_pp5_bp6` is off, which is the default, because PP5 and BP6 are then not
/// evaluated at all.
///
/// After per-criterion evaluation, a reconciliation pass suppresses
/// computational evidence (PP3/BP4) that would double-count with criteria
/// covering the same molecular signal — see `reconcile_evidence`.
pub fn evaluate_all_criteria(
    input: &ClassificationInput,
    config: &AcmgConfig,
) -> Vec<EvidenceCriterion> {
    let gene = input.gene_symbol.as_deref();

    let mut criteria = Vec::with_capacity(28);

    // Pathogenic Very Strong
    push_with_overrides(
        &mut criteria,
        pvs1::evaluate_pvs1(input, config),
        gene,
        config,
    );

    // Pathogenic Strong
    for c in pathogenic_strong::evaluate_all(input, config) {
        push_with_overrides(&mut criteria, c, gene, config);
    }

    // Pathogenic Moderate
    for c in pathogenic_moderate::evaluate_all(input, config) {
        push_with_overrides(&mut criteria, c, gene, config);
    }

    // Pathogenic Supporting
    for c in pathogenic_supporting::evaluate_all(input, config) {
        push_with_overrides(&mut criteria, c, gene, config);
    }

    // Benign Standalone
    push_with_overrides(
        &mut criteria,
        benign_standalone::evaluate_ba1(input, config),
        gene,
        config,
    );

    // Benign Strong
    for c in benign_strong::evaluate_all(input, config) {
        push_with_overrides(&mut criteria, c, gene, config);
    }

    // Benign Supporting
    for c in benign_supporting::evaluate_all(input, config) {
        push_with_overrides(&mut criteria, c, gene, config);
    }

    reconcile_evidence(&mut criteria);

    criteria
}

/// Apply this gene's configured overrides to one criterion, then keep it.
///
/// Two overrides, both per gene, both from `[gene_overrides.GENE]`:
/// `disabled_criteria` drops the criterion entirely, and `strength_overrides`
/// restrengths it. Both exist because a VCEP specification routinely departs
/// from the global default for one gene - the Hearing Loss panel caps PP3, the
/// PTEN panel does not use BP1 - and patching the classifier for each is not a
/// workable way to follow published guidance.
///
/// A restrengthed criterion is renamed to match, because a code carrying one
/// strength and a `strength` field carrying another is the kind of
/// contradiction downstream consumers cannot resolve. The base code is
/// everything before the first `_`, and the graded suffix is dropped entirely
/// when the new strength is the criterion's own default: `PP3_Strong` capped to
/// Supporting becomes `PP3`, not `PP3_Supporting`.
fn push_with_overrides(
    criteria: &mut Vec<EvidenceCriterion>,
    mut c: EvidenceCriterion,
    gene: Option<&str>,
    config: &AcmgConfig,
) {
    let Some(name) = gene.filter(|name| config.gene_overrides.contains_key(*name)) else {
        criteria.push(c);
        return;
    };
    // The code leaves out a strength that is the criterion's own, and a configuration can spell it:
    // PS2 at Strong is `PS2` in the output and `PS2_Strong` to a reader of ClinGen's tables.
    let graded = if c.met {
        format!("{}_{}", base_code(&c.code), c.strength.as_str())
    } else {
        c.code.clone()
    };
    if config.is_criterion_disabled(name, &graded) {
        return;
    }
    // Only a criterion that fired carries a strength worth changing. Applying
    // the override to the rest would stamp the note onto every criterion this
    // gene declined, which is noise rather than information.
    if let Some(strength) = config.criterion_strength_override(gene, &graded) {
        if c.met && strength != c.strength {
            let base = base_code(&c.code).to_string();
            c.summary = format!(
                "{} [strength set to {} by the {} gene override, was {}]",
                c.summary,
                strength.as_str(),
                gene.unwrap_or("?"),
                c.strength.as_str(),
            );
            c.code = if strength == c.default_strength {
                base
            } else {
                format!("{}_{}", base, strength.as_str())
            };
            c.strength = strength;
        }
    }
    criteria.push(c);
}

/// Suppress double-counted evidence.
///
/// Why this exists: PP3/BP4 are *computational* surrogates for molecular
/// effects that other criteria capture more directly, and BS2 counts, in a
/// dominant gene, the same gnomAD alleles that BS1 and BA1 test. Letting both
/// fire inflates the evidence weight for the same biological signal. Pejaver
/// 2022 (PP3/BP4 calibration) and Walker 2023 (splicing) explicitly call out the
/// first kind.
///
/// The rules, numbered in the order they were added. Each is a function of the
/// criteria that fired, and none reads what another set aside, except that PM1
/// set aside by rule 0 is not set aside again by rule 4; rules 6 and 7 run first
/// because they touch no criterion the others read. Each suppression leaves a
/// trail in the affected criterion's `summary` and in
/// `details.suppressed_by_reconcile`, so that downstream consumers see why a code
/// that could have fired didn't:
///
/// 0.  **PVS1 + PM1** - a null variant already carries the strongest possible
///     statement about the region it destroys, so residue-level hotspot
///     evidence on top of it double-counts. PM1 is suppressed (Abou Tayoun
///     2018; raised by the round-2 review on CBS, MSH6 and RYR1).
///
/// 0b. **PS3 or BS3 + any computational criterion** - curated functional
///     evidence outranks every prediction, so PP3, BP4 and BP7 are suppressed
///     whichever direction the assay points (ClinGen SVI; Brnich 2020).
///
/// 1.  **PVS1 + PP3 (splice)** - if PVS1 fires for a canonical splice variant
///     and PP3 was met from SpliceAI, the splicing signal is already counted.
///     PP3 is suppressed (Walker 2023).
///
/// 2.  **PS1 + PP3 (REVEL)** - PS1 means a known pathogenic missense exists at
///     the same residue + same alt AA; that's stronger residue-level evidence
///     than REVEL. PP3 is suppressed when both fire on missense (Pejaver 2022).
///
/// 3.  **PM5 + PP3 (REVEL)** - same logic as PS1: PM5 covers a different alt
///     AA at a known pathogenic residue. PP3 is suppressed (Pejaver 2022).
///
/// 4.  **PP3 + PM1 strength cap** - Pejaver 2022 recommends capping the
///     combined evidence weight at Strong (4 Tavtigian points). When PP3 is
///     elevated to Strong (the only case where the combined points exceed 4),
///     PM1 is suppressed. PP3 at Moderate or Supporting + PM1 stays within the
///     cap and both fire.
///
/// 5.  **PP3 (REVEL) + BP4 (SpliceAI)** - a missense variant is judged twice,
///     once for the amino-acid change and once for splicing. Walker 2023's
///     section "Combined application of ACMG/AMP codes" recommends that "the
///     effects on the protein with and without splicing impact be evaluated
///     independently as separate variant classifications based on these
///     different mechanisms, with the most deleterious classification resulting
///     in the final classification" (quoted from the medRxiv version,
///     PMC9980257; the published article's text could not be checked here).
///     BP4 from SpliceAI says only that splicing is unaffected, which is true
///     and says nothing about the protein, so it is not a vote against a
///     damaging missense prediction. It is suppressed when PP3 was met from
///     REVEL. The mirror - BP4 from a benign REVEL score beside PP3 from
///     SpliceAI - is left alone. Applying the principle symmetrically would
///     withhold benign calls, and on the ClinVar 2-star+ benchmark it recovers
///     no Pathogenic or Likely pathogenic call, because the BP4 is not what
///     holds those variants at VUS (`analysis/acmg_benchmark/RUN_VERSIONS.md`,
///     "v36 to v37"). The repo's stance on that trade is that, if ClinVar is right, a benign
///     call on a pathogenic variant costs more than a variant left at VUS, which is a reason to act only where a
///     Pathogenic or Likely pathogenic call is recovered.
///
/// 7.  **BS2 (carriers) + BS1 or BA1** - in a dominant gene BS2 counts the
///     individuals who carry the allele, which is the allele count that BS1 and
///     BA1 read their frequency from. Once either has fired, BS2 is the same
///     gnomAD observation counted a second time, and two strong benign criteria
///     are what reads as Benign under the Richards rules. See
///     `suppress_bs2_carriers_beside_frequency` for what that did.
///
/// It also applies one *upgrade*, which is not suppression but needs the same
/// cross-criterion view:
///
/// 6.  **PS1 (splice) graded against PVS1** - Walker 2023 Table 3 sets PS1's
///     strength for a canonical-dinucleotide variant from the PVS1 code the
///     variant already carries: `PS1_Supporting` under a full-strength PVS1, and
///     full `PS1` under a downgraded one, so that a variant whose null evidence
///     was reduced is not also denied the borrowed clinical evidence.
///
/// **What this pass does not do** is as much a part of its behaviour. PP2, PM1
/// and PP3 on one missense variant are counted as three independent criteria, as
/// the point system counts them and although they can be correlated, except
/// where rule 4 removes PM1 beside a Strong PP3. A combined cap at Strong (4
/// points) was measured on the ClinVar 2-star+ benchmark and not adopted: it
/// gives up 320 correct pathogenic-side calls for 3 reference-discordant pathogenic calls
/// avoided and 587 ClinVar-VUS variants kept at VUS, and it changes the
/// combining rule without correcting a defect (`docs/ACMG.md`, limitation 27).
fn reconcile_evidence(criteria: &mut [EvidenceCriterion]) {
    grade_ps1_splice_against_pvs1(criteria);
    suppress_bs2_carriers_beside_frequency(criteria);

    // Collect the firing state of each criterion of interest before we mutate
    // anything. Using indices avoids borrow issues with mutable iteration.
    let mut pvs1_met = false;
    let mut ps1_met = false;
    let mut pm5_met = false;
    let mut pm1_met = false;
    let mut pp3_idx: Option<usize> = None;
    let mut pm1_idx: Option<usize> = None;

    for (i, c) in criteria.iter().enumerate() {
        if !c.met {
            continue;
        }
        // Match by code prefix so any graded variants (e.g. PVS1_Strong from
        // the Abou Tayoun decision tree) participate in reconciliation. An
        // exact match would silently miss graded codes once the pipeline
        // populates the PVS1 grading signals.
        let code = c.code.as_str();
        if code == "PVS1" || code.starts_with("PVS1_") {
            pvs1_met = true;
        } else if code == "PS1" || code.starts_with("PS1_") {
            ps1_met = true;
        } else if code == "PM5" || code.starts_with("PM5_") {
            pm5_met = true;
        } else if code == "PM1" || code.starts_with("PM1_") {
            pm1_met = true;
            pm1_idx = Some(i);
        } else if code.starts_with("PP3") {
            pp3_idx = Some(i);
        }
    }

    // Rule 0: PVS1 + PM1 - a null variant already carries the strongest
    // possible statement about the region it destroys, so adding residue-level
    // hotspot evidence on top double-counts. The round-2 medical-genetics
    // review raised this directly on CBS, MSH6 and RYR1: "PM1 is called with
    // PVS1? Where is the evidence for PM1 coming?". Applied before the PP3
    // rules because it does not depend on PP3 firing.
    if pvs1_met && pm1_met {
        if let Some(pm1_i) = pm1_idx {
            suppress(
                &mut criteria[pm1_i],
                "Suppressed: PVS1 already counts the loss of this region; PM1 residue-level hotspot evidence would double-count (Abou Tayoun 2018).",
            );
            pm1_met = false;
        }
    }

    // Rule 0b: curated functional evidence outranks every computational
    // prediction. The ClinGen SVI ordering is explicit - a well-established
    // assay is stronger evidence than a predictor, and PP3/BP4/BP7 must not be
    // used to argue against sound experimental data. The round-2 review's OCA2
    // c.1503A>G is the case: a synonymous variant with published splice-defect
    // data, where fastVEP fired BP7 and BP4 and called it benign.
    //
    // Both directions of prediction are suppressed by evidence in either
    // direction. That is deliberate. Where an assay says "damaging" and REVEL
    // says "benign", the predictor is not a dissenting vote to be counted, it
    // is superseded; and the reverse holds just as strongly.
    if criteria
        .iter()
        .any(|c| c.met && (c.code == "PS3" || c.code == "BS3"))
    {
        let evidence = criteria
            .iter()
            .find(|c| c.met && (c.code == "PS3" || c.code == "BS3"))
            .map(|c| c.code.clone())
            .unwrap_or_default();
        let reason = format!(
            "Superseded by functional evidence: {} rests on a curated assay, and ClinGen SVI ranks experimental evidence above computational prediction.",
            evidence
        );
        let mut suppressed_pp3 = false;
        for c in criteria.iter_mut() {
            if !c.met {
                continue;
            }
            if c.code.starts_with("PP3") || c.code.starts_with("BP4") || c.code.starts_with("BP7") {
                suppress(c, &reason);
                suppressed_pp3 |= c.code.starts_with("PP3");
            }
        }
        // PP3 is gone, so every rule below it has nothing left to reconcile.
        if suppressed_pp3 {
            return;
        }
    }

    let Some(pp3_i) = pp3_idx else {
        // No PP3 firing — nothing to reconcile on the pathogenic computational side.
        return;
    };

    // Inspect what evidence actually drove PP3 firing. The PP3 evaluator
    // stamps `details.pp3_source` with one of "revel_missense" / "spliceai" /
    // "none" so we don't need to second-guess from raw scores.
    let pp3_source = criteria[pp3_i]
        .details
        .get("pp3_source")
        .and_then(|v| v.as_str())
        .unwrap_or("");
    let pp3_from_revel = pp3_source == "revel_missense";
    let pp3_from_splice = pp3_source == "spliceai";
    let pp3_strength = criteria[pp3_i].strength;

    // Rule 5: PP3 (REVEL) + BP4 (SpliceAI) - drop the BP4. Independent of the
    // rules below, so it does not return: PS1 or PM5 may go on to suppress the
    // PP3, and the protein-level evidence they stand for is no more of a
    // dissent from a splice prediction than the PP3 was.
    if pp3_from_revel {
        for c in criteria.iter_mut() {
            let splice_bp4 = c.met
                && c.code.starts_with("BP4")
                && c.details.get("bp4_source").and_then(|v| v.as_str()) == Some("spliceai");
            if splice_bp4 {
                suppress(
                    c,
                    "Suppressed: REVEL supports a damaging missense effect (PP3), and SpliceAI saying splicing is unaffected is not evidence against it; the protein and splicing effects are assessed separately and the more deleterious stands (Walker 2023).",
                );
            }
        }
    }

    // Rule 1: PVS1 + PP3(splice) — drop PP3.
    if pvs1_met && pp3_from_splice {
        suppress(
            &mut criteria[pp3_i],
            "Suppressed: PVS1 already counts the splicing signal that drove PP3 (Walker 2023).",
        );
        return;
    }

    // Rules 2 & 3: PS1 / PM5 + PP3(REVEL) — drop PP3.
    if pp3_from_revel && (ps1_met || pm5_met) {
        let reason = if ps1_met && pm5_met {
            "Suppressed: PS1 and PM5 already count the residue-level pathogenicity that REVEL captures (Pejaver 2022)."
        } else if ps1_met {
            "Suppressed: PS1 already counts the residue-level pathogenicity that REVEL captures (Pejaver 2022)."
        } else {
            "Suppressed: PM5 already counts the residue-level pathogenicity that REVEL captures (Pejaver 2022)."
        };
        suppress(&mut criteria[pp3_i], reason);
        return;
    }

    // Rule 4: PP3 + PM1 cap — when PP3 is elevated to Strong, drop PM1 to keep
    // the combined evidence ≤ Strong (4 Tavtigian points). Lower PP3 strengths
    // already sit within the cap and both can stand.
    if pm1_met && pp3_strength == EvidenceStrength::Strong {
        if let Some(pm1_i) = pm1_idx {
            suppress(
                &mut criteria[pm1_i],
                "Suppressed: PP3_Strong + PM1 would exceed the Strong combined cap (Pejaver 2022); keeping the stronger code.",
            );
        }
    }
}

/// Build PS3 or BS3 from the run's curated functional evidence, if it names
/// this variant.
///
/// Shared by both because they are the same lookup in opposite directions, and
/// because the strength has to come from the file in both cases: Brnich 2020
/// treats assay strength as a judgement about the assay, not a constant.
fn functional_criterion(
    input: &ClassificationInput,
    want: crate::functional::FunctionalCriterion,
    direction: crate::types::EvidenceDirection,
    absent_summary: &str,
) -> EvidenceCriterion {
    let code = want.code().to_string();
    let entry = input
        .functional_evidence
        .as_ref()
        .filter(|e| e.criterion == want);

    let Some(entry) = entry else {
        return EvidenceCriterion {
            code,
            direction,
            strength: EvidenceStrength::Strong,
            default_strength: EvidenceStrength::Strong,
            met: false,
            evaluated: false,
            summary: absent_summary.to_string(),
            details: serde_json::Value::Null,
        };
    };

    let mut details = serde_json::Map::new();
    details.insert(
        "source".into(),
        serde_json::json!("curated functional evidence"),
    );
    details.insert(
        "strength".into(),
        serde_json::json!(entry.strength.as_str()),
    );
    if let Some(ref pmid) = entry.pmid {
        details.insert("pmid".into(), serde_json::json!(pmid));
    }
    if let Some(ref note) = entry.note {
        details.insert("note".into(), serde_json::json!(note));
    }

    // Cite the source in the summary itself. A curator reading a report should
    // not have to open the details blob to find out which paper this rests on.
    let mut summary = format!(
        "Curated functional evidence: {} at {} strength",
        if want == crate::functional::FunctionalCriterion::Ps3 {
            "assay shows a damaging effect"
        } else {
            "assay shows no damaging effect"
        },
        entry.strength.as_str(),
    );
    if let Some(ref pmid) = entry.pmid {
        summary.push_str(&format!(" (PMID {})", pmid));
    }
    if let Some(ref note) = entry.note {
        summary.push_str(&format!(": {}", note));
    }

    EvidenceCriterion {
        code,
        direction,
        strength: entry.strength,
        default_strength: EvidenceStrength::Strong,
        met: true,
        evaluated: true,
        summary,
        details: serde_json::Value::Object(details),
    }
}

/// Apply Walker 2023 Table 3's PVS1-dependent grading of PS1's splice path.
///
/// The splice evaluator emits the conservative `PS1_Supporting` row, which is
/// correct whenever PVS1 stands at full Very Strong. Table 3's fifth row raises
/// it to full `PS1` when the variant's PVS1 was itself downgraded - the
/// reduction exists only to stop the variant under assessment out-scoring the
/// pathogenic variant it borrows evidence from, and a downgraded PVS1 leaves
/// room for it.
///
/// A variant with no PVS1 at all (a gene with no established LOF mechanism, say)
/// falls under no row of Table 3, and keeps the Supporting default.
fn grade_ps1_splice_against_pvs1(criteria: &mut [EvidenceCriterion]) {
    let pvs1_strength = criteria
        .iter()
        .find(|c| c.met && (c.code == "PVS1" || c.code.starts_with("PVS1_")))
        .map(|c| c.strength);
    let Some(pvs1_strength) = pvs1_strength else {
        return;
    };
    if pvs1_strength >= EvidenceStrength::VeryStrong {
        return;
    }
    for c in criteria.iter_mut() {
        let is_splice_ps1 = c.met
            && c.code.starts_with("PS1")
            && c.details.get("ps1_path").and_then(|v| v.as_str()) == Some("splice_rna_match");
        if !is_splice_ps1 {
            continue;
        }
        c.code = "PS1".to_string();
        c.strength = EvidenceStrength::Strong;
        c.summary = format!(
            "{}; raised to Strong because PVS1 is downgraded to {} on this variant (Walker 2023 Table 3)",
            c.summary,
            pvs1_strength.as_str()
        );
    }
}

/// Whether `code` is `base` or a graded form of it (`BS1`, `BS1_Supporting`).
///
/// Compared in place, because this runs for every criterion of every allele and
/// transcript, and building the `base_` prefix with `format!` allocated a
/// `String` for each comparison.
fn is_criterion(code: &str, base: &str) -> bool {
    code.strip_prefix(base)
        .is_some_and(|rest| rest.is_empty() || rest.starts_with('_'))
}

/// Rule 7: drop BS2's carrier count when BS1 or BA1 has already counted the
/// frequency it is made of.
///
/// BS2 has two arms. For a gene that is not dominant only it counts individuals
/// with no working copy (homozygotes, hemizygotes). For a dominant gene it counts
/// carriers - `AC - nhomalt` - and a carrier count is the allele count under
/// another name: BS1 and BA1 turn the allele count into a frequency and test it
/// against a threshold. They test the filtering allele frequency of the population
/// with the highest one and the arm tests the global carrier count, so clearing
/// their threshold does not make the arm fire (it fired on 7,234 of the 7,328 variants
/// that meet BS1 in the genes curated as dominant only), but where both fire they
/// summarise one gnomAD record twice and add a second Strong criterion for it.
/// Under the Richards rules two Strong benign criteria are Benign.
///
/// The arm for homozygotes and hemizygotes is not reconciled. A homozygote is a
/// genotype that an allele frequency does not give; the hemizygotes of the
/// non-pseudoautosomal X are part of the allele count, so there the same doubling
/// remains. On the benchmark it changes a call for 1,301 variants (BS1 and BS2
/// without BA1), none of them a ClinVar pathogenic-side variant, and it was left
/// as it was for that reason (`docs/ACMG.md`, limitation 29).
///
/// That is how a variant came to be called Benign on one frequency. TTR
/// p.Val142Ile (722 gnomAD alleles) and VWF p.Arg854Gln (7,432), both ClinVar
/// Pathogenic, went from VUS to Benign on BS1 and BS2 together the first time
/// the classifier read ClinGen's curated inheritance and so reached the carrier
/// arm for them (`docs/ACMG.md`, limitation 20). With the arm withheld beside
/// BS1 they stay at VUS. A call made on a single observation counted twice reads
/// as more certain than the evidence is, and that is the error this repository
/// treats as the costlier one.
///
/// The carrier arm still acts below BS1's threshold, which is the only place it adds
/// anything: a dominant gene's carriers can exceed what a rare dominant disorder
/// could account for at a frequency far under BS1's.
fn suppress_bs2_carriers_beside_frequency(criteria: &mut [EvidenceCriterion]) {
    let frequency_counted = criteria
        .iter()
        .any(|c| c.met && (is_criterion(&c.code, "BS1") || is_criterion(&c.code, "BA1")));
    if !frequency_counted {
        return;
    }
    for c in criteria.iter_mut() {
        let carriers = c.met
            && is_criterion(&c.code, "BS2")
            && c.details.get("bs2_basis").and_then(|v| v.as_str()) == Some("carriers");
        if carriers {
            suppress(
                c,
                "Suppressed: BS1 or BA1 already counts the allele frequency this carrier count is made of; the same gnomAD observation is not a second criterion.",
            );
        }
    }
}

fn suppress(c: &mut EvidenceCriterion, reason: &str) {
    c.met = false;
    c.summary = format!("{} (was {})", reason, c.summary);
    if let serde_json::Value::Object(ref mut map) = c.details {
        map.insert("suppressed_by_reconcile".into(), serde_json::json!(reason));
    } else {
        let mut map = serde_json::Map::new();
        map.insert("suppressed_by_reconcile".into(), serde_json::json!(reason));
        c.details = serde_json::Value::Object(map);
    }
}

#[cfg(test)]
mod reconcile_tests {
    use super::*;
    use crate::test_support::minimal_input;
    use crate::types::{EvidenceDirection, EvidenceStrength};
    use fastvep_core::Consequence;

    // ── Per-gene overrides ──

    /// A gene override that caps PP3, which is what several VCEP
    /// specifications do and what the round-2 review asked for.
    fn config_capping_pp3(gene: &str, strength: EvidenceStrength) -> AcmgConfig {
        let mut config = AcmgConfig::default();
        let mut strength_overrides = std::collections::HashMap::new();
        strength_overrides.insert("PP3".to_string(), strength);
        config.gene_overrides.insert(
            gene.to_string(),
            crate::config::GeneOverride {
                mechanism: None,
                ba1_af_threshold: None,
                bs1_af_threshold: None,
                pm2_af_threshold: None,
                disabled_criteria: vec![],
                strength_overrides,
                disorders: std::collections::HashMap::new(),
            },
        );
        config
    }

    fn pp3_at(strength: EvidenceStrength) -> EvidenceCriterion {
        let mut c = met("PP3_Strong", EvidenceDirection::Pathogenic, strength);
        c.default_strength = EvidenceStrength::Supporting;
        c.summary = "REVEL 0.98".to_string();
        c
    }

    #[test]
    fn test_a_gene_strength_override_restrengths_and_renames() {
        let config = config_capping_pp3("MYH7", EvidenceStrength::Moderate);
        let mut out = Vec::new();
        push_with_overrides(
            &mut out,
            pp3_at(EvidenceStrength::Strong),
            Some("MYH7"),
            &config,
        );
        assert_eq!(out[0].strength, EvidenceStrength::Moderate);
        assert_eq!(
            out[0].code, "PP3_Moderate",
            "the code must not contradict the strength"
        );
        assert!(out[0].summary.contains("was Strong"), "{}", out[0].summary);
    }

    #[test]
    fn test_capping_to_the_default_strength_drops_the_graded_suffix() {
        // PP3's default is Supporting, and bare `PP3` is how that is spelled.
        let config = config_capping_pp3("MYH7", EvidenceStrength::Supporting);
        let mut out = Vec::new();
        push_with_overrides(
            &mut out,
            pp3_at(EvidenceStrength::Strong),
            Some("MYH7"),
            &config,
        );
        assert_eq!(out[0].code, "PP3");
        assert_eq!(out[0].strength, EvidenceStrength::Supporting);
    }

    #[test]
    fn test_a_gene_override_does_not_reach_other_genes() {
        let config = config_capping_pp3("MYH7", EvidenceStrength::Moderate);
        let mut out = Vec::new();
        push_with_overrides(
            &mut out,
            pp3_at(EvidenceStrength::Strong),
            Some("BRCA1"),
            &config,
        );
        assert_eq!(out[0].code, "PP3_Strong");
        assert_eq!(out[0].strength, EvidenceStrength::Strong);
    }

    #[test]
    fn test_a_criterion_that_did_not_fire_is_left_alone() {
        // Restrengthing a declined criterion changes nothing and would stamp a
        // note onto every code this gene did not meet.
        let config = config_capping_pp3("MYH7", EvidenceStrength::Moderate);
        let mut declined = pp3_at(EvidenceStrength::Strong);
        declined.met = false;
        let mut out = Vec::new();
        push_with_overrides(&mut out, declined, Some("MYH7"), &config);
        assert_eq!(out[0].code, "PP3_Strong");
        assert_eq!(out[0].summary, "REVEL 0.98");
    }

    #[test]
    fn test_an_exact_graded_code_beats_the_base_code() {
        let mut config = config_capping_pp3("MYH7", EvidenceStrength::Moderate);
        config
            .gene_overrides
            .get_mut("MYH7")
            .unwrap()
            .strength_overrides
            .insert("PP3_Strong".to_string(), EvidenceStrength::Supporting);
        let mut out = Vec::new();
        push_with_overrides(
            &mut out,
            pp3_at(EvidenceStrength::Strong),
            Some("MYH7"),
            &config,
        );
        assert_eq!(out[0].code, "PP3");
    }

    #[test]
    fn test_disabled_criteria_still_drop_the_criterion() {
        let mut config = AcmgConfig::default();
        config.gene_overrides.insert(
            "PTEN".to_string(),
            crate::config::GeneOverride {
                mechanism: None,
                ba1_af_threshold: None,
                bs1_af_threshold: None,
                pm2_af_threshold: None,
                disabled_criteria: vec!["BP1".to_string()],
                strength_overrides: std::collections::HashMap::new(),
                disorders: std::collections::HashMap::new(),
            },
        );
        let mut out = Vec::new();
        push_with_overrides(
            &mut out,
            met(
                "BP1",
                EvidenceDirection::Benign,
                EvidenceStrength::Supporting,
            ),
            Some("PTEN"),
            &config,
        );
        assert!(out.is_empty());
    }

    /// A code leaves out the strength that is the criterion's own, and a configuration can have it: PS2
    /// at Strong is `PS2` in the output, and `PS2_Strong` names it.
    #[test]
    fn a_strength_that_the_code_leaves_out_can_be_named() {
        let code_with = |disabled: &str, (graded, strength): (&str, EvidenceStrength)| {
            let gene = crate::config::GeneOverride {
                disabled_criteria: vec![disabled.to_string()],
                strength_overrides: [(graded.to_string(), strength)].into(),
                ..Default::default()
            };
            let mut config = AcmgConfig::default();
            config.gene_overrides.insert("SCN1A".to_string(), gene);
            let strong = EvidenceStrength::Strong;
            let ps2 = met("PS2", EvidenceDirection::Pathogenic, strong);
            let mut out = Vec::new();
            push_with_overrides(&mut out, ps2, Some("SCN1A"), &config);
            out.pop().map(|c| c.code)
        };
        let (moderate, supporting) = (EvidenceStrength::Moderate, EvidenceStrength::Supporting);
        let of_another = ("PS2_Moderate", supporting);
        assert_eq!(code_with("PS2_Strong", of_another), None);
        assert_eq!(
            code_with("PS2_Moderate", of_another).as_deref(),
            Some("PS2")
        );
        assert_eq!(
            code_with("PS2_Moderate", ("PS2_Strong", moderate)).as_deref(),
            Some("PS2_Moderate")
        );
    }

    fn met(code: &str, dir: EvidenceDirection, strength: EvidenceStrength) -> EvidenceCriterion {
        EvidenceCriterion {
            code: code.to_string(),
            direction: dir,
            strength,
            default_strength: strength,
            met: true,
            evaluated: true,
            summary: String::new(),
            details: serde_json::Value::Object(serde_json::Map::new()),
        }
    }

    fn not_met(
        code: &str,
        dir: EvidenceDirection,
        strength: EvidenceStrength,
    ) -> EvidenceCriterion {
        EvidenceCriterion {
            met: false,
            ..met(code, dir, strength)
        }
    }

    fn pp3_with_source(strength: EvidenceStrength, source: &str) -> EvidenceCriterion {
        let code = if strength == EvidenceStrength::Supporting {
            "PP3".to_string()
        } else {
            format!("PP3_{}", strength.as_str())
        };
        let mut details = serde_json::Map::new();
        details.insert("pp3_source".into(), serde_json::json!(source));
        EvidenceCriterion {
            code,
            direction: EvidenceDirection::Pathogenic,
            strength,
            default_strength: EvidenceStrength::Supporting,
            met: true,
            evaluated: true,
            summary: "test".to_string(),
            details: serde_json::Value::Object(details),
        }
    }

    fn bp4_with_source(source: &str) -> EvidenceCriterion {
        let mut c = met(
            "BP4",
            EvidenceDirection::Benign,
            EvidenceStrength::Supporting,
        );
        c.details = serde_json::json!({ "bp4_source": source });
        c
    }

    #[test]
    fn test_splice_bp4_does_not_count_against_a_damaging_missense_prediction() {
        let mut criteria = vec![
            pp3_with_source(EvidenceStrength::Supporting, "revel_missense"),
            bp4_with_source("spliceai"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "PP3").met, "the missense evidence stands");
        let bp4 = find(&criteria, "BP4");
        assert!(!bp4.met);
        assert!(
            bp4.details["suppressed_by_reconcile"]
                .as_str()
                .is_some_and(|r| r.contains("Walker 2023")),
            "{}",
            bp4.details
        );
    }

    /// PS1 or PM5 may take the PP3 away. The protein-level evidence they stand
    /// for is no more answered by a splice prediction than the PP3 was.
    #[test]
    fn test_splice_bp4_is_still_dropped_when_ps1_takes_the_pp3_away() {
        let mut criteria = vec![
            met(
                "PS1",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Strong,
            ),
            pp3_with_source(EvidenceStrength::Supporting, "revel_missense"),
            bp4_with_source("spliceai"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(!find(&criteria, "PP3").met);
        assert!(!find(&criteria, "BP4").met);
    }

    /// The mirror stays: a benign REVEL score is protein-level evidence, and a
    /// SpliceAI-driven PP3 beside it is a genuine disagreement between the two
    /// effects, which this pass does not adjudicate.
    #[test]
    fn test_revel_bp4_beside_a_splice_pp3_is_left_alone() {
        let mut criteria = vec![
            pp3_with_source(EvidenceStrength::Supporting, "spliceai"),
            bp4_with_source("revel_missense"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "PP3").met);
        assert!(find(&criteria, "BP4").met);
    }

    #[test]
    fn test_splice_bp4_without_a_revel_pp3_is_left_alone() {
        // No PP3 at all: a splice-assessable variant whose only computational
        // evidence is SpliceAI saying nothing happens.
        let mut criteria = vec![bp4_with_source("spliceai")];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "BP4").met);
    }

    fn find<'a>(criteria: &'a [EvidenceCriterion], code_prefix: &str) -> &'a EvidenceCriterion {
        criteria
            .iter()
            .find(|c| c.code.starts_with(code_prefix))
            .expect("criterion missing")
    }

    #[test]
    fn pvs1_plus_pp3_splice_suppresses_pp3() {
        // Walker 2023: PVS1 already counts the splicing signal; PP3 from
        // SpliceAI must not double-count.
        let mut criteria = vec![
            met(
                "PVS1",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::VeryStrong,
            ),
            pp3_with_source(EvidenceStrength::Supporting, "spliceai"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "PVS1").met, "PVS1 should remain met");
        assert!(
            !find(&criteria, "PP3").met,
            "PP3(splice) should be suppressed"
        );
    }

    #[test]
    fn pvs1_does_not_suppress_pp3_revel() {
        // PP3 driven by REVEL (missense) is unrelated to splicing — PVS1 firing
        // for some other null variant in the same call must not suppress it.
        let mut criteria = vec![
            met(
                "PVS1",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::VeryStrong,
            ),
            pp3_with_source(EvidenceStrength::Strong, "revel_missense"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(
            find(&criteria, "PP3").met,
            "PP3(REVEL) should not be suppressed by PVS1"
        );
    }

    #[test]
    fn ps1_plus_pp3_revel_suppresses_pp3() {
        // Pejaver 2022: PS1 already covers the residue-level pathogenicity
        // that REVEL captures.
        let mut criteria = vec![
            met(
                "PS1",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Strong,
            ),
            pp3_with_source(EvidenceStrength::Strong, "revel_missense"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "PS1").met);
        assert!(
            !find(&criteria, "PP3").met,
            "PP3(REVEL) should be suppressed by PS1"
        );
    }

    #[test]
    fn pm5_plus_pp3_revel_suppresses_pp3() {
        let mut criteria = vec![
            met(
                "PM5",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Moderate,
            ),
            pp3_with_source(EvidenceStrength::Moderate, "revel_missense"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "PM5").met);
        assert!(
            !find(&criteria, "PP3").met,
            "PP3(REVEL) should be suppressed by PM5"
        );
    }

    #[test]
    fn ps1_does_not_suppress_pp3_splice() {
        // PS1 is missense; if PP3 came from SpliceAI it's a different signal.
        let mut criteria = vec![
            met(
                "PS1",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Strong,
            ),
            pp3_with_source(EvidenceStrength::Supporting, "spliceai"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(
            find(&criteria, "PP3").met,
            "PP3(splice) should not be suppressed by PS1"
        );
    }

    #[test]
    fn pp3_strong_plus_pm1_caps_pm1() {
        // Pejaver 2022: limit PP3+PM1 combined to Strong (4 points).
        // PP3_Strong (4) + PM1 (2) = 6 > 4 → drop PM1.
        let mut criteria = vec![
            pp3_with_source(EvidenceStrength::Strong, "revel_missense"),
            met(
                "PM1",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Moderate,
            ),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "PP3").met, "PP3_Strong should remain met");
        assert!(
            !find(&criteria, "PM1").met,
            "PM1 should be suppressed under PP3_Strong cap"
        );
    }

    #[test]
    fn pp3_moderate_plus_pm1_keeps_both() {
        // PP3_Moderate (2) + PM1 (2) = 4 → at the Strong cap, both can stand.
        let mut criteria = vec![
            pp3_with_source(EvidenceStrength::Moderate, "revel_missense"),
            met(
                "PM1",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Moderate,
            ),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "PP3").met);
        assert!(find(&criteria, "PM1").met);
    }

    #[test]
    fn pp3_supporting_plus_pm1_keeps_both() {
        // PP3 (1) + PM1 (2) = 3 < 4 → both stand.
        let mut criteria = vec![
            pp3_with_source(EvidenceStrength::Supporting, "revel_missense"),
            met(
                "PM1",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Moderate,
            ),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "PP3").met);
        assert!(find(&criteria, "PM1").met);
    }

    #[test]
    fn graded_pvs1_codes_still_suppress_pp3_splice() {
        // Regression guard: an exact-match `"PVS1"` check would silently miss
        // graded codes from the Abou Tayoun decision tree (PVS1_Strong /
        // PVS1_Moderate / PVS1_Supporting). The reconcile pass uses prefix
        // matching so PVS1_* + PP3(splice) still drops PP3 (Walker 2023).
        for graded_code in ["PVS1_Strong", "PVS1_Moderate", "PVS1_Supporting"] {
            let mut criteria = vec![
                met(
                    graded_code,
                    EvidenceDirection::Pathogenic,
                    EvidenceStrength::Strong,
                ),
                pp3_with_source(EvidenceStrength::Supporting, "spliceai"),
            ];
            reconcile_evidence(&mut criteria);
            assert!(
                !find(&criteria, "PP3").met,
                "PP3(splice) should be suppressed when {} fires",
                graded_code
            );
        }
    }

    #[test]
    fn graded_pm1_code_still_capped_by_pp3_strong() {
        // Same regression guard for PM1 graded codes (if ever introduced).
        let mut criteria = vec![
            pp3_with_source(EvidenceStrength::Strong, "revel_missense"),
            met(
                "PM1_Strong",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Strong,
            ),
        ];
        reconcile_evidence(&mut criteria);
        assert!(
            !find(&criteria, "PM1").met,
            "graded PM1 should be capped under PP3_Strong"
        );
    }

    // ── B8: curated functional evidence ──────────────────────────────────

    #[test]
    fn functional_evidence_supersedes_every_predictor() {
        // The SVI ordering: PP3/BP4/BP7 must not be used to argue against
        // sound experimental data. OCA2 c.1503A>G is the case - a synonymous
        // variant with published splice-defect data, where fastVEP was firing
        // BP7 and BP4 and calling it benign.
        let mut criteria = vec![
            met(
                "PS3",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Strong,
            ),
            pp3_with_source(EvidenceStrength::Strong, "revel_missense"),
            met(
                "BP4",
                EvidenceDirection::Benign,
                EvidenceStrength::Supporting,
            ),
            met(
                "BP7",
                EvidenceDirection::Benign,
                EvidenceStrength::Supporting,
            ),
            met(
                "PM2_Supporting",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Supporting,
            ),
        ];
        reconcile_evidence(&mut criteria);

        assert!(
            find(&criteria, "PS3").met,
            "the evidence itself must survive"
        );
        for code in ["PP3", "BP4", "BP7"] {
            let c = find(&criteria, code);
            assert!(!c.met, "{code} should be superseded");
            assert!(
                c.summary.contains("Superseded by functional evidence"),
                "got: {}",
                c.summary
            );
        }
        assert!(
            find(&criteria, "PM2_Supporting").met,
            "only the computational predictors are superseded, not the frequency evidence",
        );
    }

    #[test]
    fn benign_functional_evidence_also_supersedes_pathogenic_prediction() {
        // Symmetry matters: an assay showing no damaging effect outranks a
        // high REVEL exactly as a damaging assay outranks a low one.
        let mut criteria = vec![
            met("BS3", EvidenceDirection::Benign, EvidenceStrength::Strong),
            pp3_with_source(EvidenceStrength::Strong, "revel_missense"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "BS3").met);
        assert!(!find(&criteria, "PP3").met);
    }

    #[test]
    fn predictors_stand_when_there_is_no_functional_evidence() {
        // A PS3 that was evaluated but not met must not suppress anything.
        let mut criteria = vec![
            not_met(
                "PS3",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Strong,
            ),
            met(
                "BP4",
                EvidenceDirection::Benign,
                EvidenceStrength::Supporting,
            ),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "BP4").met);
    }

    /// The shared implementation behind PS3 and BS3. `pathogenic_strong` and
    /// `benign_strong` each wrap it in a one-liner, so exercising it here
    /// covers both.
    fn ps3(input: &ClassificationInput) -> EvidenceCriterion {
        functional_criterion(
            input,
            crate::functional::FunctionalCriterion::Ps3,
            EvidenceDirection::Pathogenic,
            "Requires curated functional study evidence (in vitro/in vivo assays) — supply one with --functional-evidence",
        )
    }

    fn bs3(input: &ClassificationInput) -> EvidenceCriterion {
        functional_criterion(
            input,
            crate::functional::FunctionalCriterion::Bs3,
            EvidenceDirection::Benign,
            "Requires curated functional study evidence showing no damaging effect — supply one with --functional-evidence",
        )
    }

    fn with_functional(
        criterion: crate::functional::FunctionalCriterion,
        strength: EvidenceStrength,
    ) -> ClassificationInput {
        let mut input = minimal_input();
        input.consequences = vec![Consequence::MissenseVariant];
        input.functional_evidence = Some(crate::functional::FunctionalEvidence {
            criterion,
            strength,
            pmid: Some("29625052".to_string()),
            note: Some("minigene shows exon skipping".to_string()),
        });
        input
    }

    #[test]
    fn test_functional_criteria_are_not_evaluated_without_a_file() {
        // The honest default: no curated evidence means no assertion either
        // way, not an absence of effect.
        let input = minimal_input();
        for c in [ps3(&input), bs3(&input)] {
            assert!(!c.met);
            assert!(!c.evaluated);
            assert!(
                c.summary.contains("--functional-evidence"),
                "got: {}",
                c.summary
            );
        }
    }

    #[test]
    fn test_ps3_fires_from_curated_evidence_and_cites_it() {
        let input = with_functional(
            crate::functional::FunctionalCriterion::Ps3,
            EvidenceStrength::Strong,
        );
        let c = ps3(&input);
        assert!(c.met && c.evaluated);
        assert_eq!(c.strength, EvidenceStrength::Strong);
        assert!(c.summary.contains("PMID 29625052"), "got: {}", c.summary);
        assert!(c.summary.contains("exon skipping"), "got: {}", c.summary);
    }

    #[test]
    fn test_curator_assigned_strength_is_honoured() {
        // Brnich 2020: a weak assay supports weak evidence. The file says so
        // and the criterion has to carry it, or the strength column is a lie.
        let input = with_functional(
            crate::functional::FunctionalCriterion::Ps3,
            EvidenceStrength::Supporting,
        );
        let c = ps3(&input);
        assert!(c.met);
        assert_eq!(c.strength, EvidenceStrength::Supporting);
        assert_eq!(c.default_strength, EvidenceStrength::Strong);
    }

    #[test]
    fn test_bs3_evidence_does_not_fire_ps3() {
        // The two criteria read the same field and must not be confused.
        let input = with_functional(
            crate::functional::FunctionalCriterion::Bs3,
            EvidenceStrength::Strong,
        );
        assert!(!ps3(&input).met);
        assert!(bs3(&input).met);
    }

    // ── Walker 2023 Table 3: PS1's splice path graded against PVS1 ───────

    fn splice_ps1_supporting() -> EvidenceCriterion {
        let mut c = met(
            "PS1_Supporting",
            EvidenceDirection::Pathogenic,
            EvidenceStrength::Supporting,
        );
        c.details = serde_json::json!({"ps1_path": "splice_rna_match"});
        c
    }

    #[test]
    fn test_splice_ps1_stays_supporting_under_a_full_strength_pvs1() {
        let mut criteria = vec![
            met(
                "PVS1",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::VeryStrong,
            ),
            splice_ps1_supporting(),
        ];
        grade_ps1_splice_against_pvs1(&mut criteria);
        assert_eq!(criteria[1].code, "PS1_Supporting");
        assert_eq!(criteria[1].strength, EvidenceStrength::Supporting);
    }

    #[test]
    fn test_splice_ps1_rises_to_strong_under_a_downgraded_pvs1() {
        for downgraded in [
            EvidenceStrength::Strong,
            EvidenceStrength::Moderate,
            EvidenceStrength::Supporting,
        ] {
            let mut criteria = vec![
                met(
                    &format!("PVS1_{}", downgraded.as_str()),
                    EvidenceDirection::Pathogenic,
                    downgraded,
                ),
                splice_ps1_supporting(),
            ];
            grade_ps1_splice_against_pvs1(&mut criteria);
            assert_eq!(criteria[1].code, "PS1", "PVS1_{:?}", downgraded);
            assert_eq!(
                criteria[1].strength,
                EvidenceStrength::Strong,
                "PVS1_{:?}",
                downgraded
            );
        }
    }

    #[test]
    fn test_splice_ps1_stays_supporting_with_no_pvs1_at_all() {
        // No row of Table 3 covers a canonical splice variant carrying no PVS1
        // (a gene with no established LOF mechanism, say), so the conservative
        // strength stands.
        let mut criteria = vec![
            not_met(
                "PVS1",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::VeryStrong,
            ),
            splice_ps1_supporting(),
        ];
        grade_ps1_splice_against_pvs1(&mut criteria);
        assert_eq!(criteria[1].code, "PS1_Supporting");
    }

    #[test]
    fn test_missense_ps1_is_untouched_by_the_splice_grading() {
        // The missense path is Richards 2015 PS1 at full Strong and has
        // nothing to do with Table 3.
        let mut ps1 = met(
            "PS1",
            EvidenceDirection::Pathogenic,
            EvidenceStrength::Strong,
        );
        ps1.details = serde_json::json!({"ps1_path": "missense_aa_match"});
        let mut criteria = vec![
            met(
                "PVS1_Moderate",
                EvidenceDirection::Pathogenic,
                EvidenceStrength::Moderate,
            ),
            ps1,
        ];
        grade_ps1_splice_against_pvs1(&mut criteria);
        assert_eq!(criteria[1].strength, EvidenceStrength::Strong);
        assert!(criteria[1].summary.is_empty(), "{}", criteria[1].summary);
    }

    // ── Rule 7: BS2's carrier count beside BS1 or BA1 ──

    fn bs2_with_basis(basis: &str) -> EvidenceCriterion {
        let mut c = met("BS2", EvidenceDirection::Benign, EvidenceStrength::Strong);
        c.details = serde_json::json!({ "bs2_basis": basis });
        c
    }

    #[test]
    fn test_bs2_carriers_are_not_counted_beside_bs1() {
        let mut criteria = vec![
            met("BS1", EvidenceDirection::Benign, EvidenceStrength::Strong),
            bs2_with_basis("carriers"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "BS1").met, "the frequency criterion stands");
        let bs2 = find(&criteria, "BS2");
        assert!(!bs2.met);
        assert!(
            bs2.details["suppressed_by_reconcile"]
                .as_str()
                .is_some_and(|r| r.contains("BS1 or BA1")),
            "{}",
            bs2.details
        );
        assert!(bs2.summary.contains("Suppressed"), "{}", bs2.summary);
    }

    #[test]
    fn test_bs2_carriers_are_not_counted_beside_ba1() {
        let mut criteria = vec![
            met(
                "BA1",
                EvidenceDirection::Benign,
                EvidenceStrength::Standalone,
            ),
            bs2_with_basis("carriers"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "BA1").met);
        assert!(!find(&criteria, "BS2").met);
    }

    #[test]
    fn test_a_graded_bs1_still_counts_as_the_frequency() {
        // A gene override can restrength BS1, which renames it.
        let mut criteria = vec![
            met(
                "BS1_Supporting",
                EvidenceDirection::Benign,
                EvidenceStrength::Supporting,
            ),
            bs2_with_basis("carriers"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(!find(&criteria, "BS2").met);
    }

    #[test]
    fn test_bs2_carriers_stand_where_bs1_did_not_fire() {
        // The arm exists for the frequencies below BS1's threshold, and there it is the
        // only criterion saying so.
        let mut criteria = vec![
            not_met("BS1", EvidenceDirection::Benign, EvidenceStrength::Strong),
            bs2_with_basis("carriers"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "BS2").met);

        let mut alone = vec![bs2_with_basis("carriers")];
        reconcile_evidence(&mut alone);
        assert!(find(&alone, "BS2").met);
    }

    #[test]
    fn test_bs2_homozygote_arm_is_a_different_observation_from_bs1() {
        // Individuals with no working copy are not what allele frequency counts,
        // so BS2's recessive arm is independent of BS1 and keeps firing beside it.
        let mut criteria = vec![
            met("BS1", EvidenceDirection::Benign, EvidenceStrength::Strong),
            bs2_with_basis("null_individuals"),
        ];
        reconcile_evidence(&mut criteria);
        assert!(find(&criteria, "BS1").met);
        assert!(find(&criteria, "BS2").met);
    }

    #[test]
    fn test_a_bs2_that_did_not_fire_is_left_alone() {
        let mut declined = bs2_with_basis("carriers");
        declined.met = false;
        let mut criteria = vec![
            met("BS1", EvidenceDirection::Benign, EvidenceStrength::Strong),
            declined,
        ];
        reconcile_evidence(&mut criteria);
        let bs2 = find(&criteria, "BS2");
        assert!(bs2.details.get("suppressed_by_reconcile").is_none());
    }
}
