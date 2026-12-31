//! Shared constructors for classification unit tests.
//!
//! [`ClassificationInput`] has grown to well over thirty fields, and every test
//! module used to build it with a full struct literal. Adding one field to the
//! struct then broke every one of those literals at compile time, which made
//! the cost of extending the input proportional to the number of tests instead
//! of to the change itself.
//!
//! Tests now start from [`minimal_input`] and override only the fields they are
//! actually exercising, so a new field is added in exactly one place. The
//! defaults here are deliberately inert: no annotations, no consequences, no
//! genotypes, so nothing fires unless a test asks for it.
//!
//! Every source of the reference stack is open and none has a record for the
//! variant: a complete database directory and a variant it does not know, which is
//! the situation the criteria were written for. A test of what a missing source does
//! overrides `sources`.

use crate::sa_extract::{
    ClassificationInput, ClinvarData, CompanionVariant, CompanionVariants, GenotypeInfo,
    GnomadData, Phase, PhaseEvidence,
};
use crate::sources::LoadedSources;
use fastvep_core::Impact;

/// A `ClassificationInput` with every annotation absent.
///
/// `gene_symbol` is `Some("TEST")` and `is_canonical` is true because criteria
/// that key off a named canonical transcript would otherwise take their
/// "nothing to evaluate" path in every test.
pub(crate) fn minimal_input() -> ClassificationInput {
    ClassificationInput {
        consequences: vec![],
        impact: Impact::Modifier,
        gene_symbol: Some("TEST".to_string()),
        is_canonical: true,
        amino_acids: None,
        protein_position: None,
        gnomad: None,
        clinvar: None,
        revel: None,
        splice_ai: None,
        dbnsfp: None,
        phylop: None,
        gerp: None,
        gene_constraints: None,
        omim: None,
        clinvar_protein: None,
        hgvs_c: None,
        predicted_nmd: None,
        nmd_escape_50nt: None,
        protein_truncation_pct: None,
        is_last_exon: None,
        in_critical_region: None,
        alt_start_codon_distance: None,
        same_splice_position_pathogenic: None,
        variant_coordinates: None,
        in_repeat_region: None,
        sources: LoadedSources::all(),
        is_pure_insertion: None,
        at_exon_edge: None,
        intronic_offset: None,
        hgvs_placement: None,
        proband_genotype: None,
        mother_genotype: None,
        father_genotype: None,
        companion_variants: CompanionVariants::default(),
        functional_evidence: None,
    }
}

/// A genotype with `copies` of the assessed allele and `others` of another, called well.
pub(crate) fn genotype(copies: u32, others: u32) -> GenotypeInfo {
    GenotypeInfo {
        copies,
        others,
        uncalled: 0,
        depth: Some(30),
        quality: Some(50),
    }
}

/// A companion that ClinVar calls `significance` and gnomAD has at a frequency of 1e-5, which meets
/// PM2: in trans, in cis (`Some(false)`), or of unknown phase.
pub(crate) fn companion(significance: &str, in_trans: Option<bool>) -> CompanionVariant {
    CompanionVariant {
        name: "c.1521_1523del".to_string(),
        phase: in_trans.map(|in_trans| Phase {
            in_trans,
            evidence: PhaseEvidence::PhasedGenotypes,
        }),
        clinvar: ClinvarData {
            significance: Some(vec![significance.to_string()]),
            ..Default::default()
        },
        gnomad: Some(GnomadData {
            all_af: Some(1e-5),
            ..Default::default()
        }),
        sources: LoadedSources::all(),
    }
}

/// All the companions there are.
pub(crate) fn companions(found: Vec<CompanionVariant>) -> CompanionVariants {
    CompanionVariants {
        found,
        complete: true,
    }
}
