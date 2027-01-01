//! PS2 and PM6: the variant arose in the patient.
//!
//! They are one observation, a child who has what neither parent has, and what tells them apart is
//! whether the parents are confirmed to be the parents. ClinGen revised its recommendation to say so
//! (SVI, "Recommendation for De Novo Criteria (PS2 & PM6)", version 1.1, 2021: "Clarified that
//! confirmed/assumed is with regards to parental relationships and not de novo status").
//!
//! So PM6 is not the criterion for a trio with a parent missing. "If the parents have not been tested
//! for parentage or for the variant, no points should be awarded": a parent whose genotype nobody
//! knows can have given the child the variant, and in a child with one parent tested, that is so for
//! half of what the child inherited. PM6 was once met for all of it.
//!
//! Two things that the recommendation asks for are not in a VCF, and are left to whoever reads the
//! result: whether the patient's phenotype is the gene's, and how specific it is, which the points of
//! its Table 1 depend on. The strengths are those of Richards 2015.

use crate::config::{AcmgConfig, TrioConfig};
use crate::sa_extract::{ClassificationInput, GenotypeInfo};
use crate::types::{EvidenceCriterion, EvidenceDirection, EvidenceStrength};
use fastvep_core::same_contig;

/// PS2: De novo (both maternity and paternity confirmed) in a patient with the disease.
pub(super) fn evaluate_ps2(input: &ClassificationInput, config: &AcmgConfig) -> EvidenceCriterion {
    let (code, strength) = ("PS2", EvidenceStrength::Strong);
    let Some(trio) = &config.trio else {
        return without_a_trio(code, strength, "de novo");
    };
    if !trio.parentage_confirmed {
        return evidence(
            code,
            strength,
            Some(false),
            "The parents are assumed and not confirmed to be the parents: a de novo variant is PM6"
                .to_string(),
            serde_json::Value::Null,
        );
    }
    assess(code, strength, input, trio)
}

/// PM6: Assumed de novo, but without confirmation of paternity and maternity.
pub(super) fn evaluate_pm6(input: &ClassificationInput, config: &AcmgConfig) -> EvidenceCriterion {
    let (code, strength) = ("PM6", EvidenceStrength::Moderate);
    let Some(trio) = &config.trio else {
        return without_a_trio(code, strength, "assumed de novo");
    };
    if trio.parentage_confirmed {
        return evidence(
            code,
            strength,
            Some(false),
            "The parents are taken as confirmed: a de novo variant is PS2".to_string(),
            serde_json::Value::Null,
        );
    }
    assess(code, strength, input, trio)
}

/// Whether the variant is de novo by the genotypes of the trio, and why.
struct DeNovo {
    /// `None` when they leave it open.
    verdict: Option<bool>,
    reason: String,
}

fn de_novo(input: &ClassificationInput, trio: &TrioConfig) -> DeNovo {
    let answer = |verdict, reason| DeNovo { verdict, reason };
    let good = |genotype: &GenotypeInfo| genotype.passes_quality(trio.min_depth, trio.min_gq);

    let proband = input.proband_genotype.as_ref();
    if proband.is_some_and(GenotypeInfo::lacks_variant) {
        return answer(Some(false), "Proband does not carry the variant".into());
    }

    let parents = [
        ("mother", &trio.mother, &input.mother_genotype),
        ("father", &trio.father, &input.father_genotype),
    ];
    // A parent who has the variant settles it, whatever is known of the other.
    for (who, _, genotype) in parents {
        if genotype
            .as_ref()
            .is_some_and(|genotype| genotype.carries_variant() && good(genotype))
        {
            return answer(
                Some(false),
                format!("Not de novo: {who} carries the variant"),
            );
        }
    }
    for (who, name, _) in parents {
        if name.is_none() {
            return answer(
                None,
                format!("No {who} in the trio: a variant that an untested parent may carry is not de novo"),
            );
        }
    }

    let mut unknown = Vec::new();
    if !proband.is_some_and(|genotype| genotype.carries_variant() && good(genotype)) {
        unknown.push("proband");
    }
    for (who, _, genotype) in parents {
        if !genotype
            .as_ref()
            .is_some_and(|genotype| genotype.lacks_variant() && good(genotype))
        {
            unknown.push(who);
        }
    }
    if homozygous_for_what_neither_parent_has(input, trio) {
        answer(
            None,
            "Proband is homozygous for a variant that neither parent has: two new mutations of one base are a wrong genotype and not a de novo variant".into(),
        )
    } else if unknown.is_empty() {
        answer(
            Some(true),
            "De novo: proband carries the variant and neither parent does, each by a genotype that passes the quality thresholds".into(),
        )
    } else {
        answer(
            None,
            format!(
                "No reliable genotype of the {}: requires a complete call with DP>={} and GQ>={}",
                unknown.join(", "),
                trio.min_depth,
                trio.min_gq
            ),
        )
    }
}

/// Whether the proband has on both chromosomes what neither parent has on any.
///
/// It takes two new mutations of a base into the same one, so what it says is that a genotype is
/// wrong, and it is evidence of nothing: neither of a de novo variant, which a child is heterozygous
/// for, nor of a recessive one (PM3). 33 of the 1,655 variants that GIAB's trio has in HG002 alone
/// are of this kind, and three of them, within four bases of each other, were Likely pathogenic.
///
/// It is not so where a person can have one chromosome, whose genotype is written `1/1` as well as
/// `1`: the X and the Y of a male, and the mitochondrial genome.
pub(super) fn homozygous_for_what_neither_parent_has(
    input: &ClassificationInput,
    trio: &TrioConfig,
) -> bool {
    let lacks = |parent: &Option<GenotypeInfo>| {
        parent.as_ref().is_some_and(|genotype| {
            genotype.lacks_variant() && genotype.passes_quality(trio.min_depth, trio.min_gq)
        })
    };
    let proband = input.proband_genotype.as_ref();
    let chromosome = input.variant_coordinates.as_ref().map(|(name, ..)| name);
    proband.is_some_and(GenotypeInfo::is_hom_alt)
        && lacks(&input.mother_genotype)
        && lacks(&input.father_genotype)
        && !chromosome.is_some_and(|name| can_be_the_only_one(name))
}

/// Whether a person can have one copy of a chromosome, by its name or its RefSeq accession.
fn can_be_the_only_one(chromosome: &str) -> bool {
    let accession = chromosome.split('.').next().unwrap_or_default();
    ["X", "Y", "MT"]
        .iter()
        .any(|name| same_contig(chromosome, name))
        || matches!(accession, "NC_000023" | "NC_000024" | "NC_012920")
}

fn assess(
    code: &str,
    strength: EvidenceStrength,
    input: &ClassificationInput,
    trio: &TrioConfig,
) -> EvidenceCriterion {
    let mut details = serde_json::Map::new();
    details.insert("min_depth".into(), serde_json::json!(trio.min_depth));
    details.insert("min_gq".into(), serde_json::json!(trio.min_gq));
    for (who, genotype) in [
        ("proband", &input.proband_genotype),
        ("mother", &input.mother_genotype),
        ("father", &input.father_genotype),
    ] {
        // `null` where the genotype does not say
        let carries = genotype.as_ref().and_then(|genotype| {
            (genotype.carries_variant() || genotype.lacks_variant())
                .then(|| genotype.carries_variant())
        });
        let depth = genotype.as_ref().and_then(|genotype| genotype.depth);
        let quality = genotype.as_ref().and_then(|genotype| genotype.quality);
        details.insert(format!("{who}_carries_variant"), serde_json::json!(carries));
        details.insert(format!("{who}_depth"), serde_json::json!(depth));
        details.insert(format!("{who}_gq"), serde_json::json!(quality));
    }

    let DeNovo { verdict, reason } = de_novo(input, trio);
    details.insert("is_de_novo".into(), serde_json::json!(verdict));
    evidence(
        code,
        strength,
        verdict,
        reason,
        serde_json::Value::Object(details),
    )
}

fn without_a_trio(code: &str, strength: EvidenceStrength, status: &str) -> EvidenceCriterion {
    evidence(
        code,
        strength,
        None,
        format!(
            "Requires trio VCF with --proband/--mother/--father sample names to assess {status} status"
        ),
        serde_json::Value::Null,
    )
}

/// The criterion as `verdict` leaves it: `None` is not evaluated.
fn evidence(
    code: &str,
    strength: EvidenceStrength,
    verdict: Option<bool>,
    summary: String,
    details: serde_json::Value,
) -> EvidenceCriterion {
    EvidenceCriterion {
        code: code.to_string(),
        direction: EvidenceDirection::Pathogenic,
        strength,
        default_strength: strength,
        met: verdict == Some(true),
        evaluated: verdict.is_some(),
        summary,
        details,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{genotype, minimal_input};

    fn trio() -> TrioConfig {
        TrioConfig::new("child".into(), Some("mother".into()), Some("father".into()))
    }

    /// `(PS2, PM6)` as each was left: met, not met, or not evaluated (`None`).
    fn verdicts(
        trio: TrioConfig,
        proband: Option<GenotypeInfo>,
        mother: Option<GenotypeInfo>,
        father: Option<GenotypeInfo>,
    ) -> (Option<bool>, Option<bool>) {
        let mut input = minimal_input();
        input.proband_genotype = proband;
        input.mother_genotype = mother;
        input.father_genotype = father;
        let config = AcmgConfig {
            trio: Some(trio),
            ..Default::default()
        };
        let verdict = |c: EvidenceCriterion| {
            assert!(c.evaluated || !c.met, "{c:?}");
            c.evaluated.then_some(c.met)
        };
        (
            verdict(evaluate_ps2(&input, &config)),
            verdict(evaluate_pm6(&input, &config)),
        )
    }

    fn het() -> Option<GenotypeInfo> {
        Some(genotype(1, 1))
    }

    /// Homozygous for the reference, or for anything that is not the assessed allele.
    fn without() -> Option<GenotypeInfo> {
        Some(genotype(0, 2))
    }

    fn poor(genotype: Option<GenotypeInfo>) -> Option<GenotypeInfo> {
        genotype.map(|g| GenotypeInfo {
            depth: Some(9),
            ..g
        })
    }

    #[test]
    fn a_variant_that_neither_parent_has_is_ps2() {
        assert_eq!(
            verdicts(trio(), het(), without(), without()),
            (Some(true), Some(false))
        );
    }

    /// What separates the two criteria is the parentage and nothing else.
    #[test]
    fn it_is_pm6_where_the_parentage_is_assumed() {
        let assumed = || TrioConfig {
            parentage_confirmed: false,
            ..trio()
        };
        assert_eq!(
            verdicts(assumed(), het(), without(), without()),
            (Some(false), Some(true))
        );
        assert_eq!(
            verdicts(assumed(), het(), without(), poor(without())),
            (Some(false), None)
        );
    }

    #[test]
    fn a_variant_that_a_parent_has_is_not_de_novo() {
        for (mother, father) in [
            (het(), without()),
            (without(), het()),
            (Some(genotype(2, 0)), without()),
            // whatever is known of the other
            (het(), None),
            (het(), poor(without())),
        ] {
            assert_eq!(
                verdicts(trio(), het(), mother.clone(), father.clone()),
                (Some(false), Some(false)),
                "{mother:?} {father:?}"
            );
        }
    }

    /// SVI: "If the parents have not been tested [...] for the variant, no points should be awarded."
    /// PM6 was met here: for a child and one parent, on everything that came from the other.
    #[test]
    fn one_parent_who_lacks_it_leaves_it_open() {
        let one_parent = || TrioConfig {
            father: None,
            ..trio()
        };
        for parentage_confirmed in [true, false] {
            let trio = TrioConfig {
                parentage_confirmed,
                ..one_parent()
            };
            let (ps2, pm6) = verdicts(trio, het(), without(), None);
            assert_ne!(ps2, Some(true));
            assert_ne!(pm6, Some(true));
        }
        assert_eq!(verdicts(one_parent(), het(), without(), None).0, None);
        // and if the one who was tested has it, it is settled
        assert_eq!(verdicts(one_parent(), het(), het(), None).0, Some(false));
    }

    /// A genotype below the thresholds says nothing either way. PM6 looked at the parent with the
    /// good one and passed over the other, even where that one had the variant.
    #[test]
    fn a_genotype_that_cannot_be_relied_on_leaves_it_open() {
        let uncalled = Some(GenotypeInfo {
            uncalled: 2,
            depth: Some(30),
            quality: Some(50),
            ..Default::default()
        });
        for (proband, mother, father) in [
            (het(), without(), poor(het())),
            (het(), without(), poor(without())),
            (het(), poor(without()), without()),
            (poor(het()), without(), without()),
            (het(), without(), uncalled.clone()),
            (het(), without(), None),
            (uncalled, without(), without()),
            (None, without(), without()),
        ] {
            assert_eq!(
                verdicts(trio(), proband.clone(), mother.clone(), father.clone()),
                (None, Some(false)),
                "{proband:?} {mother:?} {father:?}"
            );
        }
    }

    /// Two new mutations of one base, or a genotype that is wrong.
    #[test]
    fn a_child_homozygous_for_what_neither_parent_has_is_not_de_novo() {
        let verdict = |chromosome: &str, proband: GenotypeInfo| {
            let mut input = minimal_input();
            input.variant_coordinates = Some((chromosome.into(), 100, "C".into(), "T".into()));
            input.proband_genotype = Some(proband);
            (input.mother_genotype, input.father_genotype) = (without(), without());
            let config = AcmgConfig {
                trio: Some(trio()),
                ..Default::default()
            };
            let ps2 = evaluate_ps2(&input, &config);
            ps2.evaluated.then_some(ps2.met)
        };
        for autosome in ["1", "chr17", "NC_000017.11", "chr16_KI270728v1_random"] {
            assert_eq!(verdict(autosome, genotype(2, 0)), None, "{autosome}");
            assert_eq!(verdict(autosome, genotype(1, 1)), Some(true), "{autosome}");
        }
        // a male's X is written both ways
        for one in [
            "X",
            "chrX",
            "NC_000023.11",
            "chrY",
            "NC_000024.10",
            "MT",
            "chrM",
        ] {
            for copies in [1, 2] {
                assert_eq!(verdict(one, genotype(copies, 0)), Some(true), "{one}");
            }
        }
    }

    #[test]
    fn a_child_without_the_variant_has_nothing_de_novo() {
        assert_eq!(
            verdicts(trio(), without(), without(), without()),
            (Some(false), Some(false))
        );
    }

    #[test]
    fn neither_is_evaluated_without_a_trio() {
        let input = minimal_input();
        for criterion in [
            evaluate_ps2(&input, &AcmgConfig::default()),
            evaluate_pm6(&input, &AcmgConfig::default()),
        ] {
            assert!(!criterion.met && !criterion.evaluated, "{criterion:?}");
            assert!(criterion.summary.contains("--proband"), "{criterion:?}");
        }
    }
}
