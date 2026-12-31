//! The ACMG-AMP classification of an annotated variant: what its rows, the databases and the
//! genotypes of a trio say, handed to [`fastvep_classification`].

use crate::coverage::SourceCoverage;
use crate::{clipped_span, hgvs_placement};
use fastvep_cache::providers::SequenceProvider;
use fastvep_classification::{
    classify, clinvar_partner_class, companion_rarity_in_result, extract_classification_input,
    is_pure_insertion, reads_exon_edge, reads_hgvs_placement, same_splice_position_pathogenic,
    AcmgConfig, AnnotatedAllele, CompanionVariant, FunctionalEvidence, FunctionalEvidenceIndex,
    GenotypeInfo, LoadedSources,
};
use fastvep_core::{Allele, Consequence, GeneAnnotation, SpliceContext};
use fastvep_genome::Transcript;
use fastvep_io::variant::{AlleleAnnotation, TranscriptVariation, VariationFeature};
use std::borrow::BorrowMut;
use std::collections::HashMap;
use std::sync::Arc;

/// What a run classifies its variants with.
#[derive(Clone, Copy)]
pub struct Classifier<'a> {
    pub config: &'a AcmgConfig,
    /// Curated results of functional assays, for PS3 and BS3.
    pub functional_evidence: Option<&'a FunctionalEvidenceIndex>,
    /// Which sources of the classifier's reference stack are open. An annotation adds nothing in
    /// either case, so PM2 needs this to tell a variant with no gnomAD record from a run with no
    /// gnomAD database, and BP3 a variant outside every repeat from a run with no repeat track.
    pub sources: LoadedSources,
    /// Which chromosomes the gnomAD databases hold, so that a variant on another is not called
    /// absent from the population: a database of some chromosomes says "no record" for the rest.
    pub coverage: &'a SourceCoverage,
    /// The samples of the VCF, in the order of its columns: the trio is found in them by name.
    pub sample_names: &'a [String],
}

/// What the classification reads of a record, whichever allele and transcript it is about.
struct Record<'v> {
    vf: &'v VariationFeature,
    /// The alleles as the VCF wrote them: the ClinVar splice index is keyed by genomic coordinate.
    query_alleles: Vec<(String, u64, String, String)>,
    /// One for each alternate allele.
    functional: Vec<Option<FunctionalEvidence>>,
    sources: LoadedSources,
    proband: Option<GenotypeInfo>,
    mother: Option<GenotypeInfo>,
    father: Option<GenotypeInfo>,
}

impl<'v> Record<'v> {
    /// What the gene-level databases hold for the gene of `row`.
    fn gene_annotations(&self, row: &TranscriptVariation) -> Vec<&'v GeneAnnotation> {
        let symbol = row.gene_symbol.as_deref().unwrap_or("");
        self.vf
            .gene_annotations
            .iter()
            .filter(|annotation| annotation.gene_symbol == symbol)
            .collect()
    }
}

impl Classifier<'_> {
    /// Classify every row of `vf`, which has what the databases hold for it already. `transcripts`
    /// are the ones that its rows were made from, and may be more: a pick leaves rows out.
    pub fn classify(
        &self,
        vf: &mut VariationFeature,
        transcripts: &[&Transcript],
        sequence: Option<&dyn SequenceProvider>,
    ) {
        // ACMG-AMP (Richards 2015) is a classification of a sequence change. A structural variant has
        // the terms of a sequence change in a row (`frameshift_variant` for a deletion inside an exon,
        // `start_lost` for an inversion over a start codon), and PVS1 would read them as what they
        // are for a base, so it is not given a classification: the criteria for copy number variants
        // are another document's (Riggs 2020).
        if vf.sv.is_some() {
            return;
        }
        // Taken out of the record, so that the rest of it can be read beside them.
        let mut rows = std::mem::take(&mut vf.transcript_variations);
        let record = self.record(vf);
        let mut row_transcripts = RowTranscripts::new(transcripts);
        for row in &mut rows {
            let gene_annotations = record.gene_annotations(row);
            let transcript = row_transcripts.of(&row.transcript_id);
            for aa in &mut row.allele_annotations {
                if let Some(transcript) = transcript {
                    aa.splice = splice_context(
                        sequence,
                        &record.vf.position.chromosome,
                        transcript,
                        record.vf.position.start,
                        record.vf.position.end,
                        &record.vf.ref_allele,
                        &aa.allele,
                        &aa.consequences,
                    );
                }
                aa.acmg_classification = self.classification(
                    &record,
                    row.gene_symbol.as_deref(),
                    row.canonical,
                    &gene_annotations,
                    aa,
                    // found in a second pass, once every record is annotated
                    Vec::new(),
                );
            }
        }
        vf.transcript_variations = rows;
    }

    fn record<'v>(&self, vf: &'v VariationFeature) -> Record<'v> {
        let (proband, mother, father) = trio_genotypes(vf, self.config, self.sample_names);
        Record {
            vf,
            query_alleles: vf.query_alleles(),
            functional: functional_by_alt(self.functional_evidence, vf),
            sources: self.coverage.sources_for(self.sources, vf),
            proband,
            mother,
            father,
        }
    }

    /// The classification of one allele on one transcript, as the row carries it.
    fn classification(
        &self,
        record: &Record<'_>,
        gene_symbol: Option<&str>,
        is_canonical: bool,
        gene_annotations: &[&GeneAnnotation],
        aa: &AlleleAnnotation,
        companion_variants: Vec<CompanionVariant>,
    ) -> Option<Box<serde_json::Value>> {
        let vf = record.vf;
        let alt = vf.alt_alleles.iter().position(|alt| *alt == aa.allele);
        let written = alt.and_then(|i| record.query_alleles.get(i));
        let input = extract_classification_input(AnnotatedAllele {
            consequences: &aa.consequences,
            impact: aa.impact,
            gene_symbol,
            is_canonical,
            amino_acids: aa.amino_acids.as_ref(),
            protein_position: aa.protein_position.map(|(first, _)| first),
            hgvs_c: aa.hgvsc.as_deref(),
            splice: aa.splice,
            exon: aa.exon,
            protein_length: aa.protein_length,
            escapes_nmd: aa.escapes_nmd,
            sources: record.sources,
            // `None` for an allele with no coordinate to look up, which is the "cannot tell" that
            // the classifier returns for an index that is not loaded
            same_splice_position_pathogenic: written.and_then(
                |(_, pos, ref_allele, alt_allele)| {
                    same_splice_position_pathogenic(
                        &aa.consequences,
                        gene_annotations,
                        aa.splice.intron_offset,
                        *pos,
                        ref_allele,
                        alt_allele,
                    )
                },
            ),
            variant_coordinates: written.map(|(_, pos, ref_allele, alt_allele)| {
                (
                    vf.position.chromosome.to_string(),
                    *pos,
                    ref_allele.clone(),
                    alt_allele.clone(),
                )
            }),
            is_pure_insertion: is_pure_insertion(&vf.ref_allele),
            functional_evidence: alt.and_then(|i| record.functional[i].clone()),
            allele_supplementary: &aa.supplementary,
            gene_annotations,
            variant_supplementary: &vf.supplementary_annotations,
            proband_genotype: record.proband.clone(),
            mother_genotype: record.mother.clone(),
            father_genotype: record.father.clone(),
            companion_variants,
        });
        serde_json::to_value(classify(&input, self.config))
            .ok()
            .map(Box::new)
    }

    /// Compound-het enrichment pass: after all variants are annotated,
    /// group by gene and identify companion variant relationships,
    /// then re-evaluate PM3/BP2 with companion data.
    ///
    /// Takes a slice of records, or a slice of borrows into a batch that holds more than them.
    pub fn enrich_compound_het<V: BorrowMut<VariationFeature>>(&self, variants: &mut [V]) {
        let Self {
            config: acmg_cfg,
            sample_names,
            ..
        } = *self;
        // Collect per-gene variant info: (variant_index, gene_symbol, ClinVar P/LP flags, proband_het, is_phased, hgvsc, allele_indices for phase)
        struct VariantGeneInfo {
            vf_idx: usize,
            tv_idx: usize,
            aa_idx: usize,
            is_clinvar_pathogenic: bool,
            is_clinvar_likely_pathogenic: bool,
            /// Whether the variant meets PM2's frequency threshold (`CompanionVariant::meets_pm2`)
            meets_pm2: Option<bool>,
            proband_het: bool,
            is_phased: bool,
            /// Proband's allele indices for phase comparison
            proband_alleles: Vec<Option<u32>>,
            hgvsc: Option<String>,
        }

        let mut gene_variants: HashMap<String, Vec<VariantGeneInfo>> = HashMap::new();

        for (vf_idx, record) in variants.iter().enumerate() {
            let vf: &VariationFeature = record.borrow();
            // a structural variant has no classification to enrich (see the pass above)
            if vf.sv.is_some() {
                continue;
            }
            let (proband_gt, _, _) = trio_genotypes(vf, acmg_cfg, sample_names);

            for (tv_idx, tv) in vf.transcript_variations.iter().enumerate() {
                let gene_sym = match tv.gene_symbol.as_deref() {
                    Some(g) if !g.is_empty() && g != "-" => g.to_string(),
                    _ => continue,
                };

                for (aa_idx, aa) in tv.allele_annotations.iter().enumerate() {
                    // The class PM3 scores the partner by. It is read from the ClinVar record and not
                    // from a met PP5 or PS4: those are off by default, and a met PP5 does not say
                    // Pathogenic from Likely pathogenic.
                    let (clinvar_p_from_sa, clinvar_lp_from_sa) =
                        clinvar_partner_class(&aa.supplementary);

                    // Whether it is rare enough to count as another variant's companion for PM3: the
                    // verdict its own classification recorded (see `CompanionVariant::meets_pm2`).
                    let meets_pm2 = companion_rarity_in_result(aa.acmg_classification.as_deref());

                    let proband_het = proband_gt.as_ref().is_some_and(|g| g.is_het);
                    let is_phased = proband_gt.as_ref().is_some_and(|g| g.is_phased);
                    let proband_alleles = if let Some(ref vcf_fields) = vf.vcf_fields {
                        if !vcf_fields.rest.is_empty() && !sample_names.is_empty() {
                            let format_str = &vcf_fields.rest[0];
                            let sample_strs: Vec<&str> =
                                vcf_fields.rest[1..].iter().map(|s| s.as_str()).collect();
                            let samples = fastvep_io::sample::parse_samples(
                                format_str,
                                &sample_strs,
                                sample_names,
                            );
                            if let Some(trio) = &acmg_cfg.trio {
                                samples
                                    .iter()
                                    .find(|s| s.name == trio.proband)
                                    .and_then(|s| s.genotype.as_ref())
                                    .map(|g| g.alleles.clone())
                                    .unwrap_or_default()
                            } else {
                                vec![]
                            }
                        } else {
                            vec![]
                        }
                    } else {
                        vec![]
                    };

                    gene_variants
                        .entry(gene_sym.clone())
                        .or_default()
                        .push(VariantGeneInfo {
                            vf_idx,
                            tv_idx,
                            aa_idx,
                            is_clinvar_pathogenic: clinvar_p_from_sa,
                            is_clinvar_likely_pathogenic: clinvar_lp_from_sa,
                            meets_pm2,
                            proband_het,
                            is_phased,
                            proband_alleles,
                            hgvsc: aa.hgvsc.clone(),
                        });
                }
            }
        }

        // For each gene with multiple het variants, build companion relationships and re-classify
        for gene_infos in gene_variants.values() {
            let het_variants: Vec<&VariantGeneInfo> =
                gene_infos.iter().filter(|v| v.proband_het).collect();
            if het_variants.len() < 2 {
                continue;
            }

            // For each het variant, build companion list from other het variants in the gene
            for info in &het_variants {
                let companions: Vec<CompanionVariant> = het_variants
                    .iter()
                    .filter(|other| {
                        other.vf_idx != info.vf_idx
                            || other.tv_idx != info.tv_idx
                            || other.aa_idx != info.aa_idx
                    })
                    .map(|other| {
                        // Determine trans/cis from phase information
                        let is_in_trans = if info.is_phased && other.is_phased {
                            // Both phased: check if they're on different haplotypes
                            // In a phased genotype like 0|1 vs 1|0, alleles at same index
                            // come from the same parent. So het 0|1 and 1|0 means they're
                            // on different haplotypes (trans).
                            if info.proband_alleles.len() >= 2 && other.proband_alleles.len() >= 2 {
                                let info_alt_on_first = info
                                    .proband_alleles
                                    .first()
                                    .is_some_and(|a| a.is_some_and(|v| v > 0));
                                let other_alt_on_first = other
                                    .proband_alleles
                                    .first()
                                    .is_some_and(|a| a.is_some_and(|v| v > 0));
                                // If alt alleles are on different haplotypes, they're in trans
                                Some(info_alt_on_first != other_alt_on_first)
                            } else {
                                None
                            }
                        } else {
                            None
                        };

                        CompanionVariant {
                            is_clinvar_pathogenic: other.is_clinvar_pathogenic,
                            is_clinvar_likely_pathogenic: other.is_clinvar_likely_pathogenic,
                            is_in_trans,
                            proband_het: other.proband_het,
                            hgvsc: other.hgvsc.clone(),
                            meets_pm2: other.meets_pm2,
                        }
                    })
                    .collect();

                if companions.is_empty() {
                    continue;
                }

                // Classify the allele again, with its companions
                let vf: &VariationFeature = variants[info.vf_idx].borrow();
                let row = &vf.transcript_variations[info.tv_idx];
                let record = self.record(vf);
                let classification = self.classification(
                    &record,
                    row.gene_symbol.as_deref(),
                    row.canonical,
                    &record.gene_annotations(row),
                    &row.allele_annotations[info.aa_idx],
                    companions,
                );
                variants[info.vf_idx].borrow_mut().transcript_variations[info.tv_idx]
                    .allele_annotations[info.aa_idx]
                    .acmg_classification = classification;
            }
        }
    }
}

/// Extract trio genotype information from a VariationFeature's VCF sample columns.
///
/// Returns (proband, mother, father) GenotypeInfo tuples.
fn trio_genotypes(
    vf: &VariationFeature,
    acmg_cfg: &AcmgConfig,
    sample_names: &[String],
) -> (
    Option<GenotypeInfo>,
    Option<GenotypeInfo>,
    Option<GenotypeInfo>,
) {
    let trio = match &acmg_cfg.trio {
        Some(t) => t,
        None => return (None, None, None),
    };

    let vcf_fields = match &vf.vcf_fields {
        Some(f) => f,
        None => return (None, None, None),
    };

    // rest[0] is FORMAT, rest[1..] are sample columns
    if vcf_fields.rest.is_empty() {
        return (None, None, None);
    }

    let format_str = &vcf_fields.rest[0];
    let sample_strs: Vec<&str> = vcf_fields.rest[1..].iter().map(|s| s.as_str()).collect();

    let samples = fastvep_io::sample::parse_samples(format_str, &sample_strs, sample_names);

    let proband_gt = samples
        .iter()
        .find(|s| s.name == trio.proband)
        .map(sample_data_to_genotype_info);

    let mother_gt = trio.mother.as_ref().and_then(|name| {
        samples
            .iter()
            .find(|s| &s.name == name)
            .map(sample_data_to_genotype_info)
    });

    let father_gt = trio.father.as_ref().and_then(|name| {
        samples
            .iter()
            .find(|s| &s.name == name)
            .map(sample_data_to_genotype_info)
    });

    (proband_gt, mother_gt, father_gt)
}

/// Convert a SampleData to GenotypeInfo.
fn sample_data_to_genotype_info(sample: &fastvep_io::sample::SampleData) -> GenotypeInfo {
    let gt = sample.genotype.as_ref();
    let is_het = gt.is_some_and(|g| g.is_het());
    let is_hom_ref = gt.is_some_and(|g| g.is_hom_ref());
    let is_hom_alt = gt.is_some_and(|g| g.is_hom_alt());
    let is_missing = gt.is_none_or(|g| g.is_missing());
    let is_phased = gt.is_some_and(|g| g.phased);

    // Determine which alt allele index is carried
    let alt_allele_index = gt.and_then(|g| g.alleles.iter().filter_map(|a| *a).find(|&a| a > 0));

    GenotypeInfo {
        is_het,
        is_hom_ref,
        is_hom_alt,
        is_missing,
        is_phased,
        depth: sample.depth,
        quality: sample.quality,
        alt_allele_index,
    }
}

/// The transcript behind each row of one variant's `transcript_variations`,
/// found in one pass over the transcripts that overlapped it.
///
/// The classification pass runs after `--pick`, when what is left is the rows
/// the pick kept and nothing pairs them with their transcripts by position any
/// more. Rows are made one per overlapping transcript, in order, and a pick only
/// ever deletes some, so each survivor lies at or after the one before it:
/// looking forward from the last hit finds every row without rescanning the set,
/// which is the lookup that once cost the square of the overlap.
///
/// A row is matched to its transcript by the identity of the id they share, not
/// by its text. Both predictors hand a row the transcript's own `Arc<str>`, so
/// two transcripts that carry one id - a GFF3 loaded twice under different
/// labels - are still told apart, where a text match takes the first. A
/// predictor that minted its own id would fall back to the text.
pub struct RowTranscripts<'o, 't> {
    overlapping: &'o [&'t Transcript],
    next: usize,
}

impl<'o, 't> RowTranscripts<'o, 't> {
    pub fn new(overlapping: &'o [&'t Transcript]) -> Self {
        Self {
            overlapping,
            next: 0,
        }
    }

    /// The transcript the row carrying `id` was predicted against, or `None`
    /// for a row that has none, such as a `--sa-only` scaffold.
    pub fn of(&mut self, id: &Arc<str>) -> Option<&'t Transcript> {
        let ahead = &self.overlapping[self.next..];
        if let Some(k) = ahead.iter().position(|t| Arc::ptr_eq(&t.stable_id, id)) {
            self.next += k + 1;
            return Some(ahead[k]);
        }
        // Out of order, or not the same `Arc`: everything, by identity and then
        // by text.
        self.overlapping
            .iter()
            .copied()
            .find(|t| Arc::ptr_eq(&t.stable_id, id))
            .or_else(|| {
                self.overlapping
                    .iter()
                    .copied()
                    .find(|t| t.stable_id == *id)
            })
    }
}

/// Where one allele sits against one transcript's exons and introns, worked out
/// for the ACMG criteria. See [`SpliceContext`] for what each part means.
///
/// Each part is found only where a criterion reads it. The offset is cheap and
/// several read it. The placement walks the reference, so it is taken only for an
/// allele whose consequence terms a criterion reads it for, and never for a
/// substitution: a substitution has one way of being written, so its placement
/// is where it sits and the offset already says that. The exon edge is read by
/// BP7 for a synonymous change and by nothing else.
// Each argument is an independent coordinate, allele or term set of one variant
// against one transcript; bundling them into a struct would only move the
// argument list to the call sites.
#[allow(clippy::too_many_arguments)]
pub fn splice_context(
    seq_provider: Option<&dyn SequenceProvider>,
    chrom: &str,
    transcript: &Transcript,
    var_start: u64,
    var_end: u64,
    ref_allele: &Allele,
    alt_allele: &Allele,
    consequences: &[Consequence],
) -> SpliceContext {
    let (start, end) = clipped_span(
        transcript.strand,
        var_start,
        var_end,
        ref_allele,
        alt_allele,
    );
    let is_substitution = matches!(
        (ref_allele, alt_allele),
        (Allele::Sequence(r), Allele::Sequence(a)) if r.len() == a.len()
    );
    SpliceContext {
        intron_offset: transcript.intronic_offset_covered(start, end),
        hgvs_placement: (!is_substitution && reads_hgvs_placement(consequences)).then(|| {
            hgvs_placement(
                seq_provider,
                chrom,
                transcript,
                var_start,
                var_end,
                ref_allele,
                alt_allele,
            )
        }),
        at_exon_edge: reads_exon_edge(consequences)
            .then(|| transcript.touches_splice_exon_edge(start, end)),
    }
}

/// Curated functional evidence for each ALT allele of a record, if the run was
/// given a `--functional-evidence` file that names them.
///
/// Resolved for the whole record at once, before the mutable walk over
/// `transcript_variations` begins, because that walk borrows the record and a
/// per-allele lookup inside it would need the record again.
///
/// Keyed on the record's original VCF coordinates rather than fastVEP's
/// normalised alleles: the curated file is written by a human reading a VCF, so
/// that is the form the entry will be in. The result is positional, one slot
/// per ALT, so one allele's curated result is never applied to its neighbours.
fn functional_by_alt(
    index: Option<&FunctionalEvidenceIndex>,
    vf: &VariationFeature,
) -> Vec<Option<FunctionalEvidence>> {
    let empty = || vec![None; vf.alt_alleles.len()];
    let (Some(index), Some(vcf)) = (index, vf.vcf_fields.as_ref()) else {
        return empty();
    };
    (0..vf.alt_alleles.len())
        .map(|i| {
            index
                .for_vcf_allele(&vcf.chrom, vcf.pos, &vcf.ref_allele, &vcf.alt, i)
                .cloned()
        })
        .collect()
}
