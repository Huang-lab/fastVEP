use crate::known::{AlleleKnown, KnownCells};
use fastvep_core::{
    Allele, Consequence, GeneAnnotation, GenomicPosition, Impact, SpliceContext, Strand,
    StructuralVariant, SupplementaryAnnotation, TranscriptLocation, VariantType,
};
use std::sync::Arc;

/// A variant feature ready for annotation.
#[derive(Debug, Clone)]
pub struct VariationFeature {
    pub position: GenomicPosition,
    /// Allele string in Ensembl format: "REF/ALT1/ALT2"
    pub allele_string: String,
    /// The reference allele after normalization.
    pub ref_allele: Allele,
    /// Alternative alleles after normalization.
    pub alt_alleles: Vec<Allele>,
    /// Variant ID (e.g., rs number) from VCF ID column.
    pub variation_name: Option<String>,
    /// Original VCF fields for reconstruction.
    pub vcf_fields: Option<VcfFields>,
    /// Transcript-level annotations (populated during annotation).
    pub transcript_variations: Vec<TranscriptVariation>,
    /// VEP's known-variant columns (`AF`, `MAX_AF`, `CLIN_SIG`, ...) for each alt
    /// allele that has any, worked out once per allele because every transcript
    /// row of the allele reads the same cells. Empty unless a run asks for those
    /// columns and a known variant matched.
    pub known: Vec<AlleleKnown>,
    /// Whether the alleles were minimised.
    pub minimised: bool,
    /// Most severe consequence across all transcripts/alleles.
    pub most_severe_consequence: Option<Consequence>,
    /// Classified variant type (SNV, insertion, deletion, SV, etc.).
    pub variant_type: VariantType,
    /// What the record is when Ensembl VEP reads it as a structural variant: its class and the
    /// alleles it writes a row for. `position` is then VEP's interval for it (`POS + 1` to the end),
    /// and an insertion has `start = end + 1`. `None` for every other variant.
    pub sv: Option<Box<StructuralVariant>>,
    /// Supplementary annotations from external data sources (ClinVar, gnomAD, etc.).
    pub supplementary_annotations: Vec<SupplementaryAnnotation>,
    /// Gene-level annotations (OMIM, pLI, etc.).
    pub gene_annotations: Vec<GeneAnnotation>,
    /// The JSON keys of the databases that could not be read for this variant, because the file is damaged.
    /// Such a database adds no annotation, as one that has no record of the variant adds none, and the
    /// classifier has to know which of the two it was: no gnomAD record is evidence that a variant is rare.
    pub unread_sources: Vec<String>,
}

impl VariationFeature {
    /// The known-variant cells of an alt allele, if it has any.
    pub fn known_for(&self, allele: &Allele) -> Option<&KnownCells> {
        self.known
            .iter()
            .find(|k| k.allele == *allele)
            .map(|k| &k.cells)
    }
}

/// Parsed VCF fields for output reconstruction.
#[derive(Debug, Clone)]
pub struct VcfFields {
    pub chrom: String,
    pub pos: u64,
    pub id: String,
    pub ref_allele: String,
    pub alt: String,
    pub qual: String,
    pub filter: String,
    pub info: String,
    pub rest: Vec<String>,
}

/// Annotation of a variant allele against a specific transcript.
#[derive(Debug, Clone)]
pub struct TranscriptVariation {
    pub transcript_id: Arc<str>,
    pub gene_id: Arc<str>,
    pub gene_symbol: Option<Arc<str>>,
    pub biotype: Arc<str>,
    pub allele_annotations: Vec<AlleleAnnotation>,
    pub canonical: bool,
    pub strand: Strand,
    pub source: Option<String>,
    pub protein_id: Option<String>,
    pub mane_select: Option<String>,
    pub mane_plus_clinical: Option<String>,
    pub tsl: Option<u8>,
    pub appris: Option<String>,
    pub ccds: Option<String>,
    pub gencode_primary: bool,
    pub symbol_source: Option<String>,
    pub hgnc_id: Option<String>,
    /// Flags like "cds_end_NF", "cds_start_NF"
    pub flags: Vec<String>,
}

impl TranscriptVariation {
    /// The id the placeholder rows carry (`annotate_intergenic`,
    /// `annotate_sa_only_scaffold`), which no real transcript has.
    pub const NO_FEATURE: &'static str = "-";

    /// A placeholder row, pushed so that a variant with no overlapping
    /// transcript still has something to write. It stands for no feature at all.
    ///
    /// VEP leaves every feature cell of such a row empty: its intergenic output
    /// never reaches the code that sets `Feature_type`, `Gene`, `Feature`,
    /// `BIOTYPE`, `STRAND`, `FLAGS` or `DISTANCE`
    /// (`OutputFactory::IntergenicVariationAllele_to_output_hash`). The writers
    /// have to ask, because the row's own fields hold `-` and a strand.
    pub fn is_featureless(&self) -> bool {
        &*self.transcript_id == Self::NO_FEATURE
    }
}

/// Annotation for a specific allele against a specific transcript.
#[derive(Debug, Clone)]
pub struct AlleleAnnotation {
    pub allele: Allele,
    /// For a structural variant, the allele of `vf.sv` the row answers for, whose label is what the
    /// `Allele` column says (the class, `deletion`, or a breakend's own text, `A[chr1:2500[`). Then
    /// `allele` is the ALT of the record the row answers for, which is what the annotations of a
    /// variant are keyed by. `None` for a small variant.
    pub sv_allele: Option<fastvep_core::AlleleNo>,
    pub consequences: Vec<Consequence>,
    pub impact: Impact,
    /// The `cDNA_position`, `CDS_position`, `Protein_position`, `EXON` and `INTRON`
    /// cells as Ensembl VEP writes them: `?-7` for a change that begins outside an
    /// exon, `601-602` for an insertion, `2-3/10` for a change over two exons.
    pub location: TranscriptLocation,
    /// The residue span, as the ACMG criteria read it. It is not what the writers
    /// print; that is `location.protein`.
    pub protein_position: Option<(u64, u64)>,
    pub amino_acids: Option<(String, String)>,
    pub codons: Option<(String, String)>,
    /// The exon the change starts in, as `(rank, total)`, for the ACMG last-exon
    /// test. The `EXON` cell is `location.exon`.
    pub exon: Option<(u32, u32)>,
    /// Where this allele sits against the transcript's exons and introns, for
    /// the ACMG criteria and for nothing else.
    ///
    /// Filled in by the classification pass, for the rows `--pick` kept, the way
    /// `hgvsc` is filled in only under `--hgvs`: finding it walks the
    /// transcript's exons and, for an indel, the reference. It is stored here and
    /// not recomputed because the compound-heterozygote pass classifies a row a
    /// second time, long after the transcript models are out of reach.
    pub splice: SpliceContext,
    pub distance: Option<i64>,
    /// Full-length peptide of the transcript, in residues. `None` for
    /// non-coding transcripts.
    pub protein_length: Option<u64>,
    /// Whether a premature termination codon here is predicted to escape
    /// nonsense-mediated decay (the 50-nt rule). `None` when unknown.
    pub escapes_nmd: Option<bool>,
    pub hgvsc: Option<String>,
    pub hgvsp: Option<String>,
    pub hgvsg: Option<String>,
    /// HGVS offset: number of bases shifted during 3' normalization.
    pub hgvs_offset: Option<i64>,
    pub existing_variation: Vec<String>,
    pub sift: Option<String>,
    pub polyphen: Option<String>,
    /// Per-allele supplementary annotations as (json_key, json_value) pairs.
    pub supplementary: Vec<(String, String)>,
    /// ACMG-AMP classification result (serialized as serde_json::Value).
    ///
    /// Boxed because only a run with `--acmg` has one, and an `Option<serde_json::Value>` is 32
    /// bytes in every row of every run; the box is 8. That is what pays for the 4 bytes of
    /// `sv_allele`, so that a row is 616 bytes, within the 632 that the loop was measured with.
    pub acmg_classification: Option<Box<serde_json::Value>>,
    /// Whether `--flag-pick*` chose this (transcript, allele) pair.
    ///
    /// The flag sits on the allele rather than on the `TranscriptVariation`
    /// because that is the granularity the output has: every format emits one
    /// entry per (transcript x allele), so a transcript picked for one alt of
    /// a multi-allelic site and not for another has to say so per alt or say
    /// something false about one of them.
    ///
    /// Always `false` under `--pick*`, which deletes the losers instead of
    /// marking the winner, and under a plain run, which picks nothing.
    pub pick: bool,
}

impl VariationFeature {
    /// Compute the most severe consequence across all transcript annotations.
    pub fn compute_most_severe(&mut self) {
        let all_consequences: Vec<Consequence> = self
            .transcript_variations
            .iter()
            .flat_map(|tv| {
                tv.allele_annotations
                    .iter()
                    .flat_map(|aa| aa.consequences.iter().copied())
            })
            .collect();
        self.most_severe_consequence = Consequence::most_severe(&all_consequences);
    }

    /// Check if this is an insertion.
    pub fn is_insertion(&self) -> bool {
        self.ref_allele == Allele::Deletion
    }

    /// Check if this is a deletion.
    pub fn is_deletion(&self) -> bool {
        self.alt_alleles.contains(&Allele::Deletion)
    }

    /// Check if this is an indel.
    pub fn is_indel(&self) -> bool {
        self.ref_allele == Allele::Deletion
            || self.alt_alleles.contains(&Allele::Deletion)
            || self
                .alt_alleles
                .iter()
                .any(|a| a.len() != self.ref_allele.len())
    }

    /// One `(allele_key, pos, ref, alt)` tuple per alternate allele, in
    /// `alt_alleles` order, for looking the variant up in coordinate-keyed
    /// databases.
    ///
    /// The last three are as they appeared in the uploaded VCF, not as
    /// normalised: `.osa`, `.osa2` and the ClinVar indices are all built from
    /// VCF-form REF/ALT, so a query has to be in the same form to match. When
    /// the variant did not come from a VCF, the normalised alleles and the
    /// feature's own start position stand in.
    pub fn query_alleles(&self) -> Vec<(String, u64, String, String)> {
        if let Some(vcf) = &self.vcf_fields {
            let uploaded_alts: Vec<&str> = vcf.alt.split(',').collect();
            return self
                .alt_alleles
                .iter()
                .enumerate()
                .map(|(idx, allele)| {
                    let allele_string = allele.to_string();
                    (
                        allele_string.clone(),
                        vcf.pos,
                        vcf.ref_allele.clone(),
                        uploaded_alts
                            .get(idx)
                            .copied()
                            .unwrap_or(&allele_string)
                            .to_string(),
                    )
                })
                .collect();
        }

        self.alt_alleles
            .iter()
            .map(|allele| {
                (
                    allele.to_string(),
                    self.position.start,
                    self.ref_allele.to_string(),
                    allele.to_string(),
                )
            })
            .collect()
    }
}

impl VariationFeature {
    /// What the `Allele` column says for `row` when it is not the allele itself: the label of the
    /// structural variant's allele the row answers for. `None` for a small variant's row.
    pub fn allele_label(&self, row: &AlleleAnnotation) -> Option<&str> {
        self.sv.as_deref()?.label(row.sv_allele?)
    }

    /// The text of the `Allele` column: the label of a structural variant's allele, else the allele.
    pub fn allele_text<'a>(&'a self, row: &'a AlleleAnnotation) -> std::borrow::Cow<'a, str> {
        match self.allele_label(row) {
            Some(label) => std::borrow::Cow::Borrowed(label),
            None => std::borrow::Cow::Borrowed(row.allele.as_str()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A row is built for every variant, transcript and allele, and what a small variant's run pays
    /// for it is in its size. A 16-byte label for structural variants made it 648 bytes and cost a
    /// one-thread VCF run 2.3% against the 632 the loop was measured with (see
    /// `fastvep_core::AlleleNo`). A field that has to be added raises this number, with a
    /// measurement of the run beside the change.
    #[cfg(target_pointer_width = "64")]
    #[test]
    fn a_row_stays_within_the_size_the_loop_was_measured_with() {
        assert!(
            std::mem::size_of::<AlleleAnnotation>() <= 632,
            "AlleleAnnotation is {} bytes",
            std::mem::size_of::<AlleleAnnotation>()
        );
    }
}
