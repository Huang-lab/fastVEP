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
//! # What a de novo variant is worth
//!
//! Every child has variants that neither parent has, and one of them is evidence only if the gene it
//! is in has the disease that the child has. So the recommendation replaces the one strength of
//! Richards 2015 (Strong for PS2, Moderate for PM6) with points for how well the phenotype fits the
//! gene (Table 1, [`PhenotypeFit`]), and the points with a strength (Table 2). A VCF has no phenotype:
//! the configuration says how well it fits, for one gene or for all, and where it does not, "consistent
//! with gene but not highly specific" is assumed, which is Moderate for PS2 and Supporting for PM6, and
//! the criterion says that it was assumed. Strong used to be given to every de novo variant of a
//! child, and with a missense variant in a constrained gene that is absent from gnomAD, that alone was
//! Likely pathogenic.
//!
//! Two things need no phenotype. "For all uses of de novo criteria, the phenotype in the patient must
//! be consistent with the gene/disease association", and a gene that ClinGen has curated and found no
//! disease for has none. And one new variant does not explain a recessive disease: see
//! [`lacks_the_second_variant`].

use super::gene_disease::validity_blocker;
use crate::config::{AcmgConfig, PhenotypeFit, TrioConfig};
use crate::sa_extract::{ClassificationInput, CompanionVariant, GenotypeInfo};
use crate::types::{EvidenceCriterion, EvidenceDirection, EvidenceStrength};
use fastvep_core::same_contig;
use serde_json::{json, Map, Value};

/// One of the two criteria.
struct Criterion {
    code: &'static str,
    /// What Richards 2015 gives it, which its code does not mention.
    strength: EvidenceStrength,
    /// Whether it is the one for parents who are confirmed to be the parents.
    parentage_confirmed: bool,
}

const PS2: Criterion = Criterion {
    code: "PS2",
    strength: EvidenceStrength::Strong,
    parentage_confirmed: true,
};

const PM6: Criterion = Criterion {
    code: "PM6",
    strength: EvidenceStrength::Moderate,
    parentage_confirmed: false,
};

/// PS2: De novo (both maternity and paternity confirmed) in a patient with the disease.
pub(super) fn evaluate_ps2(input: &ClassificationInput, config: &AcmgConfig) -> EvidenceCriterion {
    PS2.evaluate(input, config)
}

/// PM6: Assumed de novo, but without confirmation of paternity and maternity.
pub(super) fn evaluate_pm6(input: &ClassificationInput, config: &AcmgConfig) -> EvidenceCriterion {
    PM6.evaluate(input, config)
}

impl Criterion {
    fn evaluate(&self, input: &ClassificationInput, config: &AcmgConfig) -> EvidenceCriterion {
        let Some(trio) = config.named_trio() else {
            let status = if self.parentage_confirmed {
                "de novo"
            } else {
                "assumed de novo"
            };
            return self.without_strength(
                None,
                format!(
                    "Requires trio VCF with --proband/--mother/--father sample names to assess {status} status"
                ),
                Map::new(),
            );
        };
        if trio.parentage_confirmed != self.parentage_confirmed {
            let reason = if trio.parentage_confirmed {
                "The parents are taken as confirmed: a de novo variant is PS2"
            } else {
                "The parents are assumed and not confirmed to be the parents: a de novo variant is PM6"
            };
            return self.without_strength(Some(false), reason.to_string(), Map::new());
        }

        let mut details = genotypes(input, trio);
        let DeNovo { verdict, reason } = de_novo(input, trio);
        details.insert("is_de_novo".into(), json!(verdict));
        if verdict != Some(true) {
            return self.without_strength(verdict, reason, details);
        }
        let gene = input.gene_symbol.as_deref().unwrap_or_default();
        let blocker = validity_blocker(input, config);
        // ClinGen has judged the diseases that it was asked about, and the patient can have another.
        let of_another_disease = config.has_a_disease_of(gene);
        if let Some(blocker) = blocker.as_ref().filter(|_| !of_another_disease) {
            let summary = format!(
                "{reason}. {blocker}. If the patient has another disease of the gene, `phenotype` under [gene_overrides.{gene}] says so"
            );
            return self.without_strength(None, summary, details);
        }

        let (strength, mut worth) = weigh(input, config, trio, &mut details);
        if let Some(blocker) = blocker {
            worth += &format!(
                ". The phenotype is taken for that of another disease than those ClinGen has judged, since [gene_overrides.{gene}] gives one ({blocker})"
            );
        }
        let Some(strength) = strength else {
            return self.without_strength(Some(false), format!("{reason}. {worth}"), details);
        };
        EvidenceCriterion {
            code: if strength == self.strength {
                self.code.to_string()
            } else {
                format!("{}_{}", self.code, strength.as_str())
            },
            direction: EvidenceDirection::Pathogenic,
            strength,
            default_strength: self.strength,
            met: true,
            evaluated: true,
            summary: format!("{reason}. {worth}"),
            details: details.into(),
        }
    }

    /// The criterion where it is not met (`Some(false)`) or not evaluated (`None`).
    fn without_strength(
        &self,
        verdict: Option<bool>,
        summary: String,
        details: Map<String, Value>,
    ) -> EvidenceCriterion {
        EvidenceCriterion {
            code: self.code.to_string(),
            direction: EvidenceDirection::Pathogenic,
            strength: self.strength,
            default_strength: self.strength,
            met: false,
            evaluated: verdict.is_some(),
            summary,
            details: if details.is_empty() {
                Value::Null
            } else {
                details.into()
            },
        }
    }
}

/// How strong the evidence of a de novo variant is for this gene and this child, `None` if it is
/// less than Supporting, and how that came about.
fn weigh(
    input: &ClassificationInput,
    config: &AcmgConfig,
    trio: &TrioConfig,
    details: &mut Map<String, Value>,
) -> (Option<EvidenceStrength>, String) {
    let stated = config.phenotype_fit(input.gene_symbol.as_deref());
    let fit: PhenotypeFit = stated.unwrap_or_default();
    let points = fit.de_novo_points(trio.parentage_confirmed);
    details.insert("phenotype".into(), json!(fit));
    details.insert("phenotype_is_assumed".into(), json!(stated.is_none()));
    details.insert("total_points".into(), json!(points));

    let in_words = |strength: Option<EvidenceStrength>| {
        strength.map_or("less than Supporting", |strength| strength.as_str())
    };
    let assumed = if stated.is_some() {
        ""
    } else {
        "assumed, since none is configured, to be "
    };
    let by_points = strength_of(points);
    let worth = format!(
        "SVI v1.1 points = {points:.2} for a phenotype {assumed}{} → {}",
        fit.describe(),
        in_words(by_points)
    );

    let unexplained = lacks_the_second_variant(input);
    details.insert(
        "recessive_without_second_variant".into(),
        json!(unexplained.is_some()),
    );
    let (Some(unexplained), Some(_)) = (unexplained, by_points) else {
        return (by_points, worth);
    };
    // Each level of Table 2 takes twice the points of the one below it.
    let lowered = strength_of(points / 2.0);
    (
        lowered,
        format!(
            "{worth}, and one level lower → {}: the gene's disease is autosomal recessive, and {unexplained}",
            in_words(lowered)
        ),
    )
}

/// Table 2: the strength of a number of points. `None` is not enough for any.
///
/// One child cannot reach the 4 points of Very Strong, which are for several with the same variant.
fn strength_of(points: f64) -> Option<EvidenceStrength> {
    if points >= 2.0 {
        Some(EvidenceStrength::Strong)
    } else if points >= 1.0 {
        Some(EvidenceStrength::Moderate)
    } else if points >= 0.5 {
        Some(EvidenceStrength::Supporting)
    } else {
        None
    }
}

/// Whether the gene's disease is recessive and the proband has no second variant that would explain
/// it with this one, in words that say which. `None` where the new variant can be the whole of it, or
/// there is a second.
///
/// "For a de novo occurrence in a gene associated with a condition inherited in an autosomal recessive
/// pattern without an additional pathogenic/likely pathogenic variant identified, the strength of
/// evidence should be decreased by one level."
///
/// A gene with a dominant disease as well is not one of these: the new variant may be the whole of that
/// one. Its recessive disease is, in the classification made for that disease alone
/// (`AcmgResult::per_disorder`), where the gene has no other. Nor is a gene of an X-linked disease,
/// which OMIM's words call recessive.
///
/// The second variant is looked for among those that the proband is heterozygous for. One on the
/// chromosome of the new one leaves the other copy of the gene as it was, so it does not count; one
/// whose chromosome is not known does. How frequent it is does not matter here: PM3's recommendation
/// asks for a rare one, and this one does not. So PM3 does not count p.Arg408Trp of PAH, which has a
/// frequency of 0.0014 in gnomAD's exomes where PM2 allows a recessive gene 0.00007, and this does.
fn lacks_the_second_variant(input: &ClassificationInput) -> Option<&'static str> {
    let is_recessive = input.omim.as_ref().is_some_and(|omim| {
        let mut established = omim.entries().filter(|disease| disease.is_established());
        omim.has_autosomal_recessive_disease()
            && !omim.has_dominant_inheritance()
            && !established.any(|disease| disease.is_x_linked())
    });
    if !is_recessive {
        return None;
    }
    let companions = &input.companion_variants;
    let pathogenic = |companion: &&CompanionVariant| companion.clinvar.companion_class().is_some();
    let mut second = companions.found.iter().filter(pathogenic);
    let in_cis =
        |companion: &CompanionVariant| companion.phase.is_some_and(|phase| !phase.in_trans);
    if second.clone().any(|companion| !in_cis(companion)) {
        return None;
    }
    Some(if !companions.complete {
        "whether the proband has a second pathogenic or likely pathogenic variant is not known"
    } else if second.next().is_some() {
        "the second pathogenic or likely pathogenic variant of the proband is on the same chromosome"
    } else {
        "the proband is heterozygous for no second variant that ClinVar calls pathogenic or likely pathogenic"
    })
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
                "No reliable genotype of the {}: requires DP>={} and GQ>={}, and that a parent's is called in full",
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

/// What the genotypes of the trio are, for the record of the criterion.
fn genotypes(input: &ClassificationInput, trio: &TrioConfig) -> Map<String, Value> {
    let mut details = Map::new();
    details.insert("min_depth".into(), json!(trio.min_depth));
    details.insert("min_gq".into(), json!(trio.min_gq));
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
        details.insert(format!("{who}_carries_variant"), json!(carries));
        details.insert(format!("{who}_depth"), json!(depth));
        details.insert(format!("{who}_gq"), json!(quality));
    }
    details
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::GeneOverride;
    use crate::sa_extract::{CompanionVariant, GnomadData, GnomadGeneData, OmimData};
    use crate::test_support::{companion, companions, genotype, minimal_input};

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

    // ── What it is worth ──

    /// A child with a variant of the gene `TEST` that neither parent has.
    fn new_in_the_child() -> ClassificationInput {
        ClassificationInput {
            proband_genotype: het(),
            mother_genotype: without(),
            father_genotype: without(),
            ..minimal_input()
        }
    }

    fn of_disease(phenotypes: &[&str]) -> Option<OmimData> {
        Some(OmimData {
            mim_number: None,
            phenotypes: Some(phenotypes.iter().map(|p| p.to_string()).collect()),
        })
    }

    const DOMINANT: &str = "one disease (ClinGen Definitive/AD, MONDO:0000001)";
    const RECESSIVE: &str = "another disease (ClinGen Definitive/AR, MONDO:0000002)";

    fn configured(phenotype: Option<PhenotypeFit>, parentage_confirmed: bool) -> AcmgConfig {
        AcmgConfig {
            trio: Some(TrioConfig {
                phenotype,
                parentage_confirmed,
                ..trio()
            }),
            ..Default::default()
        }
    }

    /// The criterion that the parentage makes of it.
    fn de_novo_criterion(input: &ClassificationInput, config: &AcmgConfig) -> EvidenceCriterion {
        let (ps2, pm6) = (evaluate_ps2(input, config), evaluate_pm6(input, config));
        if config.trio.as_ref().unwrap().parentage_confirmed {
            assert!(!pm6.met, "{pm6:?}");
            ps2
        } else {
            assert!(!ps2.met, "{ps2:?}");
            pm6
        }
    }

    /// Its code where it is met, whose strength is the one that it is counted with.
    fn code(input: &ClassificationInput, config: &AcmgConfig) -> Option<String> {
        let c = de_novo_criterion(input, config);
        assert!(c.evaluated, "{c:?}");
        let strength = match c.code.split_once('_') {
            Some((_, level)) => level,
            None => c.default_strength.as_str(),
        };
        assert_eq!(c.strength.as_str(), strength, "{c:?}");
        c.met.then_some(c.code)
    }

    const FITS: [PhenotypeFit; 4] = [
        PhenotypeFit::HighlySpecific,
        PhenotypeFit::Consistent,
        PhenotypeFit::HighHeterogeneity,
        PhenotypeFit::NotConsistent,
    ];

    /// Tables 1 and 2 of the recommendation, for one patient.
    #[test]
    fn the_phenotype_and_the_parentage_set_the_strength() {
        let strengths = |parentage_confirmed| {
            FITS.map(|fit| {
                code(
                    &new_in_the_child(),
                    &configured(Some(fit), parentage_confirmed),
                )
            })
        };
        let codes = |codes: [Option<&str>; 4]| codes.map(|code| code.map(str::to_string));
        assert_eq!(
            strengths(true),
            codes([
                Some("PS2"),
                Some("PS2_Moderate"),
                Some("PS2_Supporting"),
                None
            ])
        );
        assert_eq!(
            strengths(false),
            codes([Some("PM6"), Some("PM6_Supporting"), None, None])
        );
    }

    /// Nobody said how well the phenotype fits: it counts as consistent and no more, and says so.
    #[test]
    fn a_phenotype_that_nobody_states_is_assumed_to_be_consistent_and_no_more() {
        for (parentage_confirmed, expected) in [(true, "PS2_Moderate"), (false, "PM6_Supporting")] {
            let unstated = configured(None, parentage_confirmed);
            let stated = configured(Some(PhenotypeFit::Consistent), parentage_confirmed);
            for (config, assumed) in [(unstated, true), (stated, false)] {
                let c = de_novo_criterion(&new_in_the_child(), &config);
                assert_eq!(c.code, expected);
                assert_eq!(c.summary.contains("assumed"), assumed, "{}", c.summary);
                assert_eq!(c.details["phenotype"], "consistent");
                assert_eq!(c.details["phenotype_is_assumed"], assumed);
            }
        }
    }

    /// A phenotype is highly specific for one gene, and not for every gene that has a new variant.
    #[test]
    fn what_is_said_of_a_gene_goes_before_what_is_said_of_all() {
        let mut config = configured(Some(PhenotypeFit::HighHeterogeneity), true);
        config.gene_overrides.insert(
            "TEST".to_string(),
            GeneOverride {
                phenotype: Some(PhenotypeFit::HighlySpecific),
                ..Default::default()
            },
        );
        let in_gene = |gene: &str| ClassificationInput {
            gene_symbol: Some(gene.to_string()),
            ..new_in_the_child()
        };
        assert_eq!(code(&in_gene("TEST"), &config).as_deref(), Some("PS2"));
        assert_eq!(
            code(&in_gene("ANOTHER"), &config).as_deref(),
            Some("PS2_Supporting")
        );
        // and without a word on the run, the other genes are as by default
        config.trio = Some(trio());
        assert_eq!(code(&in_gene("TEST"), &config).as_deref(), Some("PS2"));
        assert_eq!(
            code(&in_gene("ANOTHER"), &config).as_deref(),
            Some("PS2_Moderate")
        );
    }

    /// One new variant does not explain a recessive disease, so it is one level lower without a second.
    #[test]
    fn in_a_recessive_gene_it_is_one_level_lower_without_a_second_variant() {
        let recessive = |found: Vec<CompanionVariant>| ClassificationInput {
            omim: of_disease(&[RECESSIVE]),
            companion_variants: companions(found),
            ..new_in_the_child()
        };
        let each = |input: &ClassificationInput, parentage_confirmed| {
            FITS.map(|fit| code(input, &configured(Some(fit), parentage_confirmed)))
        };
        let codes = |codes: [Option<&str>; 4]| codes.map(|code| code.map(str::to_string));
        let (full, lower) = (
            codes([
                Some("PS2"),
                Some("PS2_Moderate"),
                Some("PS2_Supporting"),
                None,
            ]),
            codes([Some("PS2_Moderate"), Some("PS2_Supporting"), None, None]),
        );
        assert_eq!(each(&recessive(vec![]), true), lower);
        assert_eq!(
            each(&recessive(vec![]), false),
            codes([Some("PM6_Supporting"), None, None, None])
        );
        for (second, expected) in [
            (companion("Pathogenic", Some(true)), &full),
            (companion("Likely_pathogenic", Some(true)), &full),
            // nobody knows which chromosome it is on
            (companion("Pathogenic", None), &full),
            // it is on the chromosome of the new one, so the other copy of the gene is as it was
            (companion("Pathogenic", Some(false)), &lower),
            (companion("Uncertain_significance", Some(true)), &lower),
        ] {
            let input = recessive(vec![second.clone()]);
            assert_eq!(&each(&input, true), expected, "{second:?}");
        }
        // one in cis does not hide another that counts
        let both = vec![
            companion("Pathogenic", Some(false)),
            companion("Pathogenic", Some(true)),
        ];
        assert_eq!(each(&recessive(both), true), full);
    }

    /// The rule is about autosomal recessive conditions, and about nothing else that a gene may have.
    #[test]
    fn a_gene_that_is_not_recessive_alone_is_not_lowered() {
        let config = configured(Some(PhenotypeFit::HighlySpecific), true);
        for omim in [
            None,
            of_disease(&[DOMINANT]),
            of_disease(&[DOMINANT, RECESSIVE]),
            of_disease(&["a disease (ClinGen Definitive/XL, MONDO:0000003)"]),
            // a boy has no second copy to have a second variant on
            of_disease(&["Hemophilia A, 306700 (3), X-linked recessive"]),
            of_disease(&[
                RECESSIVE,
                "a disease (ClinGen Definitive/XL, MONDO:0000003)",
            ]),
            of_disease(&["a disease (ClinGen Definitive/SD, MONDO:0000004)"]),
        ] {
            let input = ClassificationInput {
                omim,
                companion_variants: companions(vec![]),
                ..new_in_the_child()
            };
            let c = de_novo_criterion(&input, &config);
            assert_eq!(c.code, "PS2", "{:?}", input.omim);
            assert_eq!(c.details["recessive_without_second_variant"], false);
        }
    }

    /// The legacy source says it in words.
    #[test]
    fn omim_says_autosomal_recessive_in_words() {
        let input = ClassificationInput {
            omim: of_disease(&["Cystic fibrosis, 219700 (3), Autosomal recessive"]),
            companion_variants: companions(vec![]),
            ..new_in_the_child()
        };
        let config = configured(Some(PhenotypeFit::HighlySpecific), true);
        assert_eq!(code(&input, &config).as_deref(), Some("PS2_Moderate"));
    }

    /// A gene with a dominant and a recessive disease is asked about each: the new variant may be the
    /// whole of the first, and is one of two for the second.
    #[test]
    fn a_gene_with_both_is_lowered_for_its_recessive_disease() {
        let input = ClassificationInput {
            omim: of_disease(&[DOMINANT, RECESSIVE]),
            companion_variants: companions(vec![]),
            ..new_in_the_child()
        };
        let config = configured(Some(PhenotypeFit::HighlySpecific), true);
        let ps2 = |criteria: &[EvidenceCriterion]| {
            let it = criteria.iter().find(|c| c.code.starts_with("PS2")).unwrap();
            it.code.clone()
        };
        let result = crate::classify(&input, &config);
        assert_eq!(ps2(&result.criteria), "PS2");
        let by_mode: Vec<_> = result
            .per_disorder
            .iter()
            .map(|d| (d.inheritance.as_str(), ps2(&d.result.criteria)))
            .collect();
        assert_eq!(
            by_mode,
            [
                ("AD", "PS2".to_string()),
                ("AR", "PS2_Moderate".to_string())
            ]
        );
    }

    /// PM3 counts a second variant that is as rare as PM2 asks, and this recommendation asks nothing of
    /// its frequency. p.Arg408Trp of PAH is in gnomAD's exomes at this one.
    #[test]
    fn a_second_variant_counts_whatever_its_frequency() {
        let frequent = CompanionVariant {
            gnomad: Some(GnomadData {
                all_af: Some(0.0013715),
                ..Default::default()
            }),
            ..companion("Pathogenic", Some(true))
        };
        let input = ClassificationInput {
            omim: of_disease(&[RECESSIVE]),
            companion_variants: companions(vec![frequent]),
            ..new_in_the_child()
        };
        let result = crate::classify(&input, &configured(None, true));
        let met = result.criteria.iter().filter(|c| c.met);
        let met: Vec<_> = met.map(|c| c.code.as_str()).collect();
        assert_eq!(met, ["PS2_Moderate", "PM2_Supporting"]);
    }

    /// What is not known does not make the evidence stronger, and the criterion says which of the three
    /// it is that there is no second variant to count.
    #[test]
    fn the_criterion_says_why_there_is_no_second_variant() {
        let in_cis = || vec![companion("Pathogenic", Some(false))];
        let config = configured(None, true);
        for (found, complete, reason) in [
            (vec![], true, "is heterozygous for no second variant that"),
            (in_cis(), true, "of the proband is on the same chromosome"),
            (vec![], false, "variant is not known"),
            (in_cis(), false, "variant is not known"),
        ] {
            let mut input = ClassificationInput {
                omim: of_disease(&[RECESSIVE]),
                companion_variants: companions(found),
                ..new_in_the_child()
            };
            input.companion_variants.complete = complete;
            let c = de_novo_criterion(&input, &config);
            assert_eq!(c.code, "PS2_Supporting");
            assert!(c.summary.contains("one level lower"), "{}", c.summary);
            assert!(c.summary.contains(reason), "{}", c.summary);
        }
    }

    /// "The phenotype in the patient must be consistent with the gene/disease association", and here
    /// ClinGen has looked for one and has not found it.
    #[test]
    fn there_are_no_points_where_the_gene_has_no_established_disease() {
        let input = ClassificationInput {
            omim: of_disease(&["a proposed disease (ClinGen Disputed/AD, MONDO:0000005)"]),
            ..new_in_the_child()
        };
        for parentage_confirmed in [true, false] {
            let mut config = configured(Some(PhenotypeFit::HighlySpecific), parentage_confirmed);
            let c = de_novo_criterion(&input, &config);
            assert!(!c.met && !c.evaluated, "{c:?}");
            assert!(
                c.summary.contains("no_valid_gene_disease_relationship"),
                "{c:?}"
            );
            // that it is de novo stays on record
            assert_eq!(c.details["is_de_novo"], true);
            config.require_gene_disease_validity = false;
            assert!(de_novo_criterion(&input, &config).met);
        }
        // the child's phenotype fits this very gene, so its disease is another one
        let gene = "SCN9A".to_string();
        let input = ClassificationInput {
            gene_symbol: Some(gene.clone()),
            ..input
        };
        let mut config = configured(None, true);
        let c = de_novo_criterion(&input, &config);
        assert!(!c.evaluated, "{c:?}");
        let advice = "`phenotype` under [gene_overrides.SCN9A] says so";
        assert!(c.summary.ends_with(advice), "{}", c.summary);
        let mut of_the_gene = |phenotype| {
            let over = GeneOverride {
                phenotype: Some(phenotype),
                ..Default::default()
            };
            config.gene_overrides.insert(gene.clone(), over);
            de_novo_criterion(&input, &config)
        };
        for (phenotype, code) in [
            (PhenotypeFit::HighlySpecific, "PS2"),
            (PhenotypeFit::Consistent, "PS2_Moderate"),
            (PhenotypeFit::HighHeterogeneity, "PS2_Supporting"),
        ] {
            let c = of_the_gene(phenotype);
            assert!(c.met && c.code == code, "{c:?}");
            // ClinGen's judgement is set aside by the configuration, and the record says both
            assert!(c.summary.contains("(a proposed disease: Disputed)"));
            assert!(c.summary.contains("another disease than those ClinGen has"));
        }
        // that the patient has none of the gene's diseases is no reason to set it aside
        assert!(!of_the_gene(PhenotypeFit::NotConsistent).evaluated);
        // a variant that is not de novo is not, whatever is known of the gene
        let inherited = ClassificationInput {
            mother_genotype: het(),
            ..input
        };
        let c = de_novo_criterion(&inherited, &configured(None, true));
        assert!(c.evaluated && !c.met, "{c:?}");
    }

    /// The configuration says that the patient has a disease of the gene, and PVS1 rests on another claim:
    /// that the loss of the gene causes one.
    #[test]
    fn a_disease_of_the_patient_does_not_make_the_loss_of_the_gene_its_cause() {
        let gene = || "SCN9A".to_string();
        let stop = |omim| ClassificationInput {
            consequences: vec![fastvep_core::Consequence::StopGained],
            impact: fastvep_core::Impact::High,
            gene_symbol: Some(gene()),
            gene_constraints: Some(GnomadGeneData {
                pli: Some(1.0),
                loeuf: Some(0.1),
                ..Default::default()
            }),
            omim,
            ..new_in_the_child()
        };
        let mut config = configured(None, true);
        let over = GeneOverride {
            phenotype: Some(PhenotypeFit::HighlySpecific),
            ..Default::default()
        };
        config.gene_overrides.insert(gene(), over);
        let met = |omim| {
            let result = crate::classify(&stop(omim), &config);
            let met = result.criteria.iter().filter(|c| c.met);
            met.map(|c| c.code.clone()).collect::<Vec<_>>()
        };
        let refuted = of_disease(&["epilepsy (ClinGen Refuted/AD, MONDO:0000005)"]);
        assert_eq!(met(refuted), ["PS2", "PM2_Supporting"]);
        let accepted = of_disease(&[DOMINANT]);
        assert_eq!(met(accepted), ["PVS1", "PS2", "PM2_Supporting"]);
    }

    /// What it was about: a missense variant in a constrained gene, absent from gnomAD, in a child.
    /// Every child has new variants, and this was Likely pathogenic by being one of them.
    #[test]
    fn a_new_missense_variant_is_not_likely_pathogenic_for_being_new() {
        let input = ClassificationInput {
            consequences: vec![fastvep_core::Consequence::MissenseVariant],
            impact: fastvep_core::Impact::Moderate,
            gene_constraints: Some(GnomadGeneData {
                mis_z: Some(5.0),
                ..Default::default()
            }),
            omim: of_disease(&[DOMINANT]),
            ..new_in_the_child()
        };
        let call = |phenotype| {
            let result = crate::classify(&input, &configured(phenotype, true));
            let met = result.criteria.iter().filter(|c| c.met);
            let met: Vec<_> = met.map(|c| c.code.clone()).collect();
            (result.shorthand, met)
        };
        let (shorthand, met) = call(None);
        assert_eq!(met, ["PS2_Moderate", "PM2_Supporting", "PP2"]);
        assert_eq!(shorthand, "VUS");
        // and for the disease of the gene, as its specialist knows it
        let (shorthand, met) = call(Some(PhenotypeFit::HighlySpecific));
        assert_eq!(met, ["PS2", "PM2_Supporting", "PP2"]);
        assert_eq!(shorthand, "LP");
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
