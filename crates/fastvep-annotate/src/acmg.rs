//! The ACMG-AMP classification of an annotated variant: what its rows, the databases and the
//! genotypes of a trio say, handed to [`fastvep_classification`].

use crate::coverage::SourceCoverage;
use crate::lookup::AlleleQuery;
use crate::phase::CarriedAllele;
use crate::trio::{genotype_of, Trio, TrioCalls};
use crate::{clipped_span, hgvs_placement};
use fastvep_cache::providers::SequenceProvider;
use fastvep_classification::{
    classify, extract_classification_input, reads_exon_edge, reads_hgvs_placement,
    same_splice_position_pathogenic, AcmgConfig, AnnotatedAllele, FunctionalEvidenceIndex,
    LoadedSources,
};
use fastvep_core::{Allele, Consequence, GeneAnnotation, SpliceContext};
use fastvep_genome::Transcript;
use fastvep_io::sample::GenotypeCall;
use fastvep_io::variant::{AlleleAnnotation, TranscriptVariation, VariationFeature};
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
    pub coverage: &'a SourceCoverage<'a>,
    /// The samples whose genotypes PS2, PM3, PM6 and BP2 read, for a run that names them.
    pub trio: Option<&'a Trio>,
}

/// Whether `rows` are about `allele` and gnomAD has no record of it. A database answers for an allele
/// whatever the transcript, so the first row of it says it for all.
fn lacks_a_gnomad_record(rows: &[TranscriptVariation], allele: &Allele) -> bool {
    let mut alleles = rows.iter().flat_map(|row| &row.allele_annotations);
    let row = alleles.find(|aa| aa.allele == *allele);
    row.is_some_and(|aa| !aa.supplementary.iter().any(|(key, _)| key == "gnomad"))
}

/// What the classification reads of a record, whichever allele and transcript it is about.
struct Record<'v> {
    vf: &'v VariationFeature,
    /// Each alternate allele, and what the sources can say of it.
    alleles: Vec<(AlleleQuery<'v>, LoadedSources)>,
    /// The sources for an allele that is none of them.
    sources: LoadedSources,
    calls: TrioCalls,
    /// One for each alternate allele, `None` for one that the proband does not have beside another.
    /// There are none in a run without a trio.
    carried: Vec<Option<CarriedAllele>>,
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
        // Taken out of the record, and the alleles out of their row, so that the rest of each can be
        // read beside them.
        let mut rows = std::mem::take(&mut vf.transcript_variations);
        let record = self.record(vf, &rows, sequence);
        let mut row_transcripts = RowTranscripts::new(transcripts);
        for row in &mut rows {
            let mut alleles = std::mem::take(&mut row.allele_annotations);
            let gene_annotations = record.gene_annotations(row);
            let transcript = row_transcripts.of(&row.transcript_id);
            for aa in &mut alleles {
                let splice = transcript.map(|transcript| {
                    splice_context(
                        sequence,
                        &record.vf.position.chromosome,
                        transcript,
                        record.vf.position.start,
                        record.vf.position.end,
                        &record.vf.ref_allele,
                        &aa.allele,
                        &aa.consequences,
                    )
                });
                aa.acmg_classification = self.classification(
                    &record,
                    row,
                    aa,
                    splice.unwrap_or_default(),
                    &gene_annotations,
                );
            }
            row.allele_annotations = alleles;
        }
        vf.transcript_variations = rows;
    }

    fn record<'v>(
        &self,
        vf: &'v VariationFeature,
        rows: &[TranscriptVariation],
        sequence: Option<&'v dyn SequenceProvider>,
    ) -> Record<'v> {
        let sources = self.coverage.sources_for(self.sources, vf);
        let allele = |alt: usize| {
            let query = AlleleQuery::new(vf, alt, sequence);
            if !lacks_a_gnomad_record(rows, &vf.alt_alleles[alt]) {
                return (query, sources);
            }
            let coverage = self.coverage;
            let sources = coverage.sources_without_a_record(sources, &query, self.config);
            coverage.count(sources.gnomad_survey());
            (query, sources)
        };
        let alleles: Vec<_> = (0..vf.alt_alleles.len()).map(allele).collect();
        let calls = self.trio.map(|trio| trio.calls(vf)).unwrap_or_default();
        let carried = |trio| {
            let changes = alleles.iter().map(|(allele, _)| allele.change());
            changes
                .zip(1..)
                .map(|(change, number)| CarriedAllele::new(trio, vf, number, change, &calls))
                .collect()
        };
        Record {
            vf,
            carried: self.trio.map(carried).unwrap_or_default(),
            alleles,
            sources,
            calls,
        }
    }

    /// The classification of `aa`, an allele of `row`, as the row carries it.
    fn classification(
        &self,
        record: &Record<'_>,
        row: &TranscriptVariation,
        aa: &AlleleAnnotation,
        splice: SpliceContext,
        gene_annotations: &[&GeneAnnotation],
    ) -> Option<Box<serde_json::Value>> {
        let vf = record.vf;
        let chromosome = &vf.position.chromosome;
        let alt = vf.alt_alleles.iter().position(|alt| *alt == aa.allele);
        let (allele, sources) = match alt.map(|alt| &record.alleles[alt]) {
            Some((allele, sources)) => (Some(allele), *sources),
            None => (None, record.sources),
        };
        // A genotype numbers the alternate alleles from 1, in the order of the record.
        let genotype =
            |call: &Option<GenotypeCall>| Some(genotype_of(call.as_ref()?, alt? as u32 + 1));
        let companions = |trio: &Trio| {
            let carried = record.carried[alt?].as_ref()?;
            let gene = row.gene_symbol.as_deref()?;
            Some(trio.companions(carried, chromosome, gene, &row.transcript_id))
        };
        let input = extract_classification_input(AnnotatedAllele {
            consequences: &aa.consequences,
            impact: aa.impact,
            gene_symbol: row.gene_symbol.as_deref(),
            is_canonical: row.canonical,
            amino_acids: aa.amino_acids.as_ref(),
            protein_position: aa.protein_position.map(|(first, _)| first),
            hgvs_c: aa.hgvsc.as_deref(),
            splice,
            exon: aa.exon,
            protein_length: aa.protein_length,
            escapes_nmd: aa.escapes_nmd,
            sources,
            // `None` for an allele with no coordinate to look up, which is the "cannot tell" that
            // the classifier returns for an index that is not loaded
            same_splice_position_pathogenic: allele.and_then(|allele| {
                let (pos, reference, alternate) = allele.change();
                same_splice_position_pathogenic(
                    &aa.consequences,
                    gene_annotations,
                    splice.intron_offset,
                    pos,
                    reference,
                    alternate,
                )
            }),
            variant_coordinates: allele.map(|allele| {
                let (pos, reference, alternate) = allele.change();
                (
                    chromosome.to_string(),
                    pos,
                    reference.to_string(),
                    alternate.to_string(),
                )
            }),
            is_pure_insertion: allele.map(AlleleQuery::is_pure_insertion),
            functional_evidence: allele.and_then(|allele| {
                let curated = self.functional_evidence?;
                allele.find(|pos, reference, alternate| {
                    curated.get(chromosome, pos, reference, alternate).cloned()
                })
            }),
            allele_supplementary: &aa.supplementary,
            gene_annotations,
            proband_genotype: genotype(&record.calls.proband),
            mother_genotype: genotype(&record.calls.mother),
            father_genotype: genotype(&record.calls.father),
            companion_variants: self.trio.and_then(companions).unwrap_or_default(),
        });
        serde_json::to_value(classify(&input, self.config))
            .ok()
            .map(Box::new)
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
