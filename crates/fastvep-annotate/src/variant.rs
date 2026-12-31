//! The annotation of one variant: the transcripts it overlaps, the consequence on each, the HGVS
//! descriptions, the pick, the supplementary databases and the ACMG classification.
//!
//! There is one of it. `fastvep annotate` runs it on its threads, and
//! [`AnnotationContext`](crate::AnnotationContext), which the web servers use, runs it on each
//! variant of a request. The two had a loop each, meant to be the same, and a fix made to one was a
//! wrong answer in the other until somebody noticed. What the callers want done differently is a
//! field of [`VariantAnnotator`].

use crate::acmg::Classifier;
use crate::pick::{
    flag_winners, makes_row, pick_winners, row_alleles, PickMode, PickPlan, PredictedRow,
};
use crate::{
    annotate_intergenic, attach_supplementary, hgvs_allele_on_transcript, hgvsc_shifted_outcome,
    hgvsc_shifted_with_shift, hgvsg_per_alt, hgvsp_for_allele, is_shiftable_indel, known_cells,
    reference_for_hgvs, sv, HgvspRequest, ShiftedHgvsc,
};
use fastvep_cache::annotation::{AnnotationProvider, GeneAnnotationProvider};
use fastvep_cache::providers::{
    IndexedTranscriptProvider, KnownSite, MatchedVariant, SequenceProvider,
};
use fastvep_consequence::sv_predictor::SvPrediction;
use fastvep_consequence::{
    AlleleConsequenceResult, ConsequencePredictor, Flank, TranscriptConsequence,
};
use fastvep_core::{Allele, GeneAnnotation};
use fastvep_genome::Transcript;
use fastvep_io::known::KnownFlags;
use fastvep_io::variant::{AlleleAnnotation, TranscriptVariation, VariationFeature};
use fastvep_sa::gene::GeneIndex;
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};

/// What a run annotates each of its variants with. It is the same for all of them, and borrowed
/// from what was loaded when the run began, so that one of it serves every thread.
pub struct VariantAnnotator<'a> {
    pub transcripts: &'a IndexedTranscriptProvider,
    /// The reference genome, for the HGVS descriptions and the form gnomAD writes an indel in.
    pub sequence: Option<&'a dyn SequenceProvider>,
    pub predictor: &'a ConsequencePredictor,
    /// How far beside a transcript a variant still has a row of it.
    pub distance: u64,
    /// See [`sv::expand_tandem_repeat`]. `None` for no limit.
    pub max_sv_size: Option<u64>,
    pub sa_providers: &'a [Box<dyn AnnotationProvider>],
    pub gene_providers: &'a [GeneIndex],
    /// `None` for a run that does not classify.
    pub classifier: Option<Classifier<'a>>,
    /// `None` for a run that writes every transcript.
    pub pick: Option<PickPlan<'a>>,
    /// Write HGVSc and HGVSp.
    pub hgvs: bool,
    /// Write HGVSg on the rows of transcripts. It is the variant's, so it does not need `hgvs`.
    pub hgvsg: bool,
    /// Write HGVSg on the rows of a variant that no transcript is near, as VEP does (its
    /// intergenic output ends in the function that writes HGVSg). Apart from `hgvsg` because the
    /// JSON of `fastvep annotate --hgvs` has it on the rows of transcripts only.
    pub intergenic_hgvsg: bool,
    /// The known-variant columns of the run.
    pub known: KnownFlags,
    /// `--total_length`: write the positions with the length they are counted in, `14/203`.
    pub total_length: bool,
    /// The name of the gene model, for every row. `None` when the transcripts carry the name of the
    /// file that each came from.
    pub source: Option<&'a str>,
}

/// What the variation cache holds at one input record.
#[derive(Default)]
pub struct KnownVariants {
    /// The alt alleles the lookup was made with, symbolic ones and `*` left out:
    /// `AlleleMatch::alt_index` of the site counts into this list.
    pub alleles: Vec<Allele>,
    /// The known variants of each alt allele as the rows write it, in the order VEP prints
    /// `Existing_variation`.
    pub by_allele: HashMap<String, Vec<MatchedVariant>>,
    /// Every known variant attached to the record, in cache order, with the alleles each matched:
    /// what VEP's frequency columns are computed from.
    pub site: KnownSite,
}

impl KnownVariants {
    fn names(&self, allele: &Allele) -> Vec<String> {
        // No `String` is made to look an allele up with in a run that has no known variants.
        if self.by_allele.is_empty() {
            return Vec::new();
        }
        self.by_allele
            .get(allele.as_str())
            .map(|matches| matches.iter().map(|m| m.name.clone()).collect())
            .unwrap_or_default()
    }
}

/// What the predictor said of one transcript of a variant, or, for a transcript that a reducing
/// pick may leave out and that the variant is merely beside, only what it would say.
enum Prediction<'a> {
    Built(TranscriptConsequence, &'a Transcript),
    Flank(&'a Transcript, Flank),
}

impl<'a> Prediction<'a> {
    /// Whether it makes a row: a transcript with no allele to make a row of makes none.
    /// `flank_alleles` are the alleles of the variant that make a row of a transcript it is beside,
    /// which are the same for every one of them.
    ///
    /// The one place that asks, for the rows a pick chooses among and for the rows then built, so
    /// that the number a row has in the pick is the number it is given when the rows are made.
    fn makes_a_row(&self, flank_alleles: &[&Allele]) -> bool {
        match self {
            Self::Built(tc, _) => row_alleles(tc).next().is_some(),
            Self::Flank(..) => !flank_alleles.is_empty(),
        }
    }

    /// The row a pick can choose, before it is built.
    fn as_pickable<'p>(&'p self, flank_alleles: &'p [&'p Allele]) -> PredictedRow<'p> {
        match self {
            Self::Built(prediction, transcript) => PredictedRow::Built {
                prediction,
                transcript,
            },
            Self::Flank(transcript, flank) => PredictedRow::Flank {
                transcript,
                flank: *flank,
                alleles: flank_alleles,
            },
        }
    }
}

/// The pairs of `winners`, which are sorted, that belong to the row numbered `row`.
fn winners_of_row(winners: &[(usize, usize)], row: usize) -> &[(usize, usize)] {
    let start = winners.partition_point(|&(r, _)| r < row);
    let len = winners[start..].partition_point(|&(r, _)| r == row);
    &winners[start..start + len]
}

/// What is the same for the HGVS descriptions of a variant on every transcript.
struct VariantHgvs<'v> {
    /// The reference allele they are written against ([`reference_for_hgvs`]).
    reference: Cow<'v, Allele>,
    /// HGVSg of each alternate allele, or empty.
    hgvsg: Vec<Option<String>>,
}

/// The entry of `allele` in `per_alt`, which has one for each of `alts`, or none at all.
fn of_allele(per_alt: &[Option<String>], alts: &[Allele], allele: &Allele) -> Option<String> {
    let entry = per_alt.get(alts.iter().position(|alt| alt == allele)?)?;
    entry.clone()
}

impl<'a> VariantAnnotator<'a> {
    /// Annotate `vf`. `known` is what the variation cache holds at it, the default for a caller that
    /// has none.
    pub fn annotate(&self, vf: &mut VariationFeature, known: &KnownVariants) {
        // VEP's known-variant columns, worked out once per alt allele: every transcript row of an
        // allele writes the same cells, so the rows borrow them.
        if self.known.checks_existing() {
            vf.known = known_cells(
                &known.site,
                &vf.ref_allele.to_string(),
                &known.alleles,
                self.known,
            );
        }
        // Kept for the classification, which runs after the pick has left rows out, and needs the
        // transcript that each of the others was made from.
        let transcripts = self.add_rows(vf, known);
        // These come after the pick, so that they are not done for rows that it deletes: a
        // classification is the most expensive part of a row. A pick that flags keeps every row,
        // and pays for all of them.
        attach_supplementary(vf, self.sa_providers, self.sequence);
        attach_gene_annotations(vf, self.gene_providers);
        if let Some(classifier) = &self.classifier {
            classifier.classify(vf, &transcripts, self.sequence);
        }
        vf.compute_most_severe();
    }

    /// Give `vf` its rows, those that the pick leaves it, and return the transcripts it overlaps.
    fn add_rows(&self, vf: &mut VariationFeature, known: &KnownVariants) -> Vec<&'a Transcript> {
        // A tandem repeat whose INFO is to be read as bases is the small variant VEP makes of it, so
        // that comes before anything is asked of the variant's position.
        if let Some(sequence) = self.sequence {
            sv::expand_tandem_repeat(vf, sequence, self.max_sv_size);
        }
        // The transcripts of a small variant are those within `distance`. A structural variant is
        // paired with its transcripts, and predicted, as Ensembl VEP does it: by the window of each
        // of its positions and by the class it was given.
        let sv::Overlap {
            transcripts,
            predictions,
        } = sv::overlap(self.transcripts, vf, self.distance);
        if !transcripts.is_empty() {
            vf.transcript_variations = self.transcript_rows(vf, &transcripts, predictions, known);
        } else if vf.sv.is_some() {
            sv::annotate_sv_intergenic(vf);
        } else {
            self.add_intergenic_rows(vf, known);
        }
        // A pick that deletes the rows it does not choose was settled before they were built.
        if let Some(plan) = self.pick.filter(|plan| plan.mode == PickMode::Flag) {
            flag_winners(&mut vf.transcript_variations, &plan);
        }
        transcripts
    }

    fn add_intergenic_rows(&self, vf: &mut VariationFeature, known: &KnownVariants) {
        annotate_intergenic(vf);
        let hgvsg = if self.intergenic_hgvsg {
            hgvsg_per_alt(
                self.sequence,
                &vf.position.chromosome,
                vf.position.start,
                vf.position.end,
                &vf.ref_allele,
                &vf.alt_alleles,
            )
        } else {
            Vec::new()
        };
        for tv in &mut vf.transcript_variations {
            for aa in &mut tv.allele_annotations {
                aa.hgvsg = of_allele(&hgvsg, &vf.alt_alleles, &aa.allele);
                aa.existing_variation = known.names(&aa.allele);
            }
        }
    }

    /// The rows of a variant on `transcripts`: all of them, or those that a reducing pick chooses.
    ///
    /// A pick that deletes the rows it does not choose is settled on what the predictor said, and
    /// only the rows it chooses are built. A variant of a run with `--distance 500000` has hundreds
    /// of transcripts around it and the pick keeps a few tens. Building the others, with every
    /// string cloned and every HGVS description written, was most of what such a run did.
    fn transcript_rows(
        &self,
        vf: &VariationFeature,
        transcripts: &[&'a Transcript],
        sv_predictions: Option<Vec<SvPrediction<'a>>>,
        known: &KnownVariants,
    ) -> Vec<TranscriptVariation> {
        let reducing = self.pick.filter(|plan| plan.mode == PickMode::Reduce);

        let predictions: Vec<Prediction<'_>> = match sv_predictions {
            // Every transcript of a structural variant is predicted in full, and a reducing pick
            // only leaves rows out: `sv_predictor` has an answer of its own for a transcript the
            // change is beside, which `ConsequencePredictor::flank` does not give.
            Some(predictions) => predictions
                .into_iter()
                .map(|p| Prediction::Built(p.consequence, p.transcript))
                .collect(),
            // A transcript the variant is merely beside has the same answer for every allele, and
            // when a reducing pick is going to choose among the transcripts it is not predicted in
            // full unless it is chosen. Around a variant that is most of them.
            None => transcripts
                .iter()
                .map(|&transcript| {
                    match reducing.and_then(|_| self.predictor.flank(&vf.position, transcript)) {
                        Some(flank) => Prediction::Flank(transcript, flank),
                        None => Prediction::Built(self.predict(vf, transcript), transcript),
                    }
                })
                .collect(),
        };

        // The alleles that a transcript the change is beside gets a row for, which are the same for
        // every one of them. Only a reducing pick leaves a transcript unbuilt.
        let flank_alleles: Vec<&Allele> = if reducing.is_some() {
            vf.alt_alleles.iter().filter(|a| makes_row(a)).collect()
        } else {
            Vec::new()
        };

        // What a reducing pick chooses, as (row, allele). The number of a row is its position among
        // the predictions that make one.
        let winners: Option<Vec<(usize, usize)>> = reducing.map(|plan| {
            let rows: Vec<PredictedRow<'_>> = predictions
                .iter()
                .filter(|prediction| prediction.makes_a_row(&flank_alleles))
                .map(|prediction| prediction.as_pickable(&flank_alleles))
                .collect();
            let mut winners = pick_winners(&rows, &plan);
            // sorted, so that `winners_of_row` finds a row's winners by search
            winners.sort_unstable();
            winners
        });

        let hgvs = self.variant_hgvs(vf);
        let mut rows = Vec::with_capacity(match &winners {
            Some(winners) => winners.len(),
            None => predictions.len(),
        });
        let mut number = 0;
        for prediction in predictions {
            if !prediction.makes_a_row(&flank_alleles) {
                continue;
            }
            let chosen = winners.as_deref().map(|w| winners_of_row(w, number));
            number += 1;
            let (prediction, transcript) = match prediction {
                // A row without a feature is no candidate of a pick, which neither chooses it nor
                // deletes it.
                Prediction::Built(tc, transcript)
                    if &*tc.transcript_id == TranscriptVariation::NO_FEATURE =>
                {
                    rows.push(self.row(vf, tc, transcript, None, &hgvs, known));
                    continue;
                }
                _ if chosen.is_some_and(<[_]>::is_empty) => continue,
                Prediction::Built(tc, transcript) => (tc, transcript),
                Prediction::Flank(transcript, _) => {
                    let tc = self.predict(vf, transcript);
                    // The pick numbered the alleles of this row from `flank_alleles`, so the
                    // prediction has to have the same alleles in the same order.
                    debug_assert!(
                        row_alleles(&tc)
                            .map(|ac| &ac.allele)
                            .eq(flank_alleles.iter().copied()),
                        "{}: the alleles of a transcript the change is beside",
                        transcript.stable_id
                    );
                    (tc, transcript)
                }
            };
            rows.push(self.row(vf, prediction, transcript, chosen, &hgvs, known));
        }
        rows
    }

    /// The consequence of a small variant on one transcript.
    ///
    /// The predictor is given no reference sequence, because it does not use one (the transcripts
    /// carry their own): reading the variant's window of `distance` bases on either side was a few
    /// kilobytes copied out of the FASTA for every record.
    fn predict(&self, vf: &VariationFeature, transcript: &Transcript) -> TranscriptConsequence {
        self.predictor.predict_transcript(
            &vf.position,
            &vf.ref_allele,
            &vf.alt_alleles,
            transcript,
            None,
        )
    }

    /// Made once for each record, and only for a run that writes a description: it reads the FASTA,
    /// a page of a three-gigabyte file that a run without HGVS does not touch.
    fn variant_hgvs<'v>(&self, vf: &'v VariationFeature) -> VariantHgvs<'v> {
        // The alleles of a structural variant are not bases, and it has no HGVS.
        if vf.sv.is_some() || !(self.hgvs || self.hgvsg) {
            return VariantHgvs {
                reference: Cow::Borrowed(&vf.ref_allele),
                hgvsg: Vec::new(),
            };
        }
        let reference = reference_for_hgvs(
            self.sequence,
            &vf.position.chromosome,
            vf.position.start,
            vf.position.end,
            &vf.ref_allele,
        );
        let hgvsg = if self.hgvsg {
            hgvsg_per_alt(
                self.sequence,
                &vf.position.chromosome,
                vf.position.start,
                vf.position.end,
                &reference,
                &vf.alt_alleles,
            )
        } else {
            Vec::new()
        };
        VariantHgvs { reference, hgvsg }
    }

    /// The row of one transcript, with the alleles of it that `chosen` names, or with all of them.
    fn row(
        &self,
        vf: &VariationFeature,
        prediction: TranscriptConsequence,
        transcript: &Transcript,
        chosen: Option<&[(usize, usize)]>,
        hgvs: &VariantHgvs<'_>,
        known: &KnownVariants,
    ) -> TranscriptVariation {
        // Sized for the alleles there are: collecting a filtered iterator starts a `Vec` at four
        // elements, and an `AlleleAnnotation` is over 600 bytes, so every row of a record with one
        // ALT asked for 2.5 KB and used 0.6 KB of it.
        let mut allele_annotations =
            Vec::with_capacity(chosen.map_or(prediction.allele_consequences.len(), <[_]>::len));
        allele_annotations.extend(
            prediction
                .allele_consequences
                .into_iter()
                .filter(|ac| makes_row(&ac.allele))
                .enumerate()
                .filter(|(i, _)| chosen.is_none_or(|chosen| chosen.iter().any(|(_, a)| a == i)))
                .map(|(_, ac)| self.allele_of_row(vf, ac, transcript, hgvs, known)),
        );
        TranscriptVariation {
            transcript_id: prediction.transcript_id,
            gene_id: prediction.gene_id,
            gene_symbol: prediction.gene_symbol,
            biotype: prediction.biotype,
            allele_annotations,
            canonical: prediction.canonical,
            strand: prediction.strand,
            source: self
                .source
                .map(str::to_string)
                .or_else(|| transcript.source.clone()),
            protein_id: transcript.protein_id.clone(),
            mane_select: transcript.mane_select.clone(),
            mane_plus_clinical: transcript.mane_plus_clinical.clone(),
            tsl: transcript.tsl,
            appris: transcript.appris.clone(),
            ccds: transcript.ccds.clone(),
            gencode_primary: transcript.gencode_primary,
            symbol_source: transcript.gene.symbol_source.clone(),
            hgnc_id: transcript.gene.hgnc_id.clone(),
            flags: transcript.flags.clone(),
        }
    }

    fn allele_of_row(
        &self,
        vf: &VariationFeature,
        ac: AlleleConsequenceResult,
        transcript: &Transcript,
        hgvs: &VariantHgvs<'_>,
        known: &KnownVariants,
    ) -> AlleleAnnotation {
        let is_sv = vf.sv.is_some();
        let (mut hgvsc, mut hgvsp, mut hgvs_offset) = (None, None, None);
        if self.hgvs && !is_sv {
            if let Some((description, moved)) = self.hgvsc(vf, &hgvs.reference, transcript, &ac) {
                hgvsc = Some(description);
                // VEP's HGVS_OFFSET: how far the description moved 3' from the position the VCF
                // gave, signed by the strand (`offset * strand`).
                hgvs_offset =
                    (moved > 0).then(|| moved as i64 * i64::from(transcript.strand.as_int()));
            }
            hgvsp = hgvsp_for_allele(&HgvspRequest {
                predictor: self.predictor,
                transcript,
                provider: self.sequence,
                chrom: &vf.position.chromosome,
                start: vf.position.start,
                end: vf.position.end,
                ref_allele: &vf.ref_allele,
                alt_allele: &ac.allele,
                location: &ac.location,
                consequences: &ac.consequences,
                amino_acids: ac
                    .amino_acids
                    .as_ref()
                    .map(|(r, a)| (r.as_str(), a.as_str())),
                coding_sequence_kept: ac.coding_sequence_kept,
            });
        }

        // The totals of `--total_length` are a matter of the cells and of nothing that is worked
        // out from them, so they are added once the HGVS code has read the location. A structural
        // variant's cells have them for the variants that reach an exon, and for none that covers
        // the transcript.
        let mut location = ac.location;
        if self.total_length {
            let (start, end) = (vf.position.start, vf.position.end);
            if is_sv {
                transcript.apply_total_length_of_sv(&mut location, start, end);
            } else {
                transcript.apply_total_length(&mut location, start, end);
            }
        }

        AlleleAnnotation {
            protein_position: ac.protein_range(),
            hgvsg: of_allele(&hgvs.hgvsg, &vf.alt_alleles, &ac.allele),
            existing_variation: known.names(&ac.allele),
            allele: ac.allele,
            sv_allele: ac.sv_allele,
            consequences: ac.consequences,
            impact: ac.impact,
            location,
            amino_acids: ac.amino_acids,
            codons: ac.codons,
            exon: ac.exon,
            splice: Default::default(),
            distance: ac.distance,
            protein_length: ac.protein_length,
            escapes_nmd: ac.escapes_nmd,
            hgvsc,
            hgvsp,
            hgvs_offset,
            sift: None,
            polyphen: None,
            supplementary: Vec::new(),
            acmg_classification: None,
            pick: false,
        }
    }

    /// The HGVSc of one allele on one transcript, and how far 3' it moved from the position the VCF
    /// gave.
    fn hgvsc(
        &self,
        vf: &VariationFeature,
        reference: &Allele,
        transcript: &Transcript,
        ac: &AlleleConsequenceResult,
    ) -> Option<(String, u64)> {
        // An ALT that is not plain bases (`N`) has none, as in Ensembl
        // (`return undef if variation_feature_seq =~ m/[^ACGT\-]/`).
        if !ac.allele.is_plain_bases() {
            return None;
        }
        let chrom = &vf.position.chromosome;
        let id = match transcript.version {
            Some(version) => format!("{}.{version}", transcript.stable_id),
            None => transcript.stable_id.to_string(),
        };
        // Read the way HGVS reads it: clipped of the bases the pair repeats at either end, and
        // facing the transcript. A multi-allelic record is trimmed once for the whole site, so an
        // allele that reaches here as a replacement may still be a plain deletion.
        let hv = hgvs_allele_on_transcript(
            self.sequence,
            chrom,
            transcript,
            vf.position.start,
            vf.position.end,
            reference,
            &ac.allele,
            // `zip`: a pair with one end mapped is a variant with one end in an exon and the other
            // in an intron, which has no cDNA span at all. Collapsing it to a point names one base
            // of a change that covers seventeen. (The `cDNA_position` cell says `601-?` for it.)
            ac.cdna_start
                .zip(ac.cdna_end)
                .map(|(a, b)| (a.min(b), a.max(b))),
        )?;

        // Every indel is 3'-shifted over the genome, whether or not both its ends are exonic: the
        // shift crosses splice sites, and the description has to follow it there. Without a
        // reference there is no walk to make, and with one there are variants it cannot place.
        // Those fall to the cDNA renderers below, which shift on the spliced sequence: not the same
        // answer across a splice site, but the only one available.
        if self.sequence.is_some() && is_shiftable_indel(&hv.hgvs_ref, &hv.hgvs_alt) {
            match hgvsc_shifted_outcome(
                self.sequence,
                chrom,
                transcript,
                &id,
                hv.start,
                hv.end,
                hv.anchor_start,
                &hv.genomic_ref,
                &hv.genomic_alt,
                &hv.hgvs_ref,
                &hv.hgvs_alt,
                transcript.cdna_coding_start,
                transcript.cdna_coding_end,
                hv.shift,
            ) {
                ShiftedHgvsc::Written(description, moved) => return Some((description, moved)),
                // A description that the 3'-rule carries off the end of the transcript, or one for a
                // change that is not a plain overlap of it: Ensembl writes nothing, and the cDNA
                // renderers must not write what Ensembl would not.
                ShiftedHgvsc::NoDescription => return None,
                ShiftedHgvsc::CannotRender => {}
            }
        }

        let coding_start = transcript.cdna_coding_start;
        match (hv.cdna, coding_start) {
            (Some((start, end)), Some(coding_start)) => fastvep_hgvs::hgvsc_with_seq(
                &id,
                start,
                end,
                &hv.hgvs_ref,
                &hv.hgvs_alt,
                coding_start,
                transcript.cdna_coding_end,
                transcript.spliced_seq.as_deref(),
                transcript.codon_table_start_phase,
            )
            .map(|description| (description, 0)),
            // A non-coding transcript: `n.`
            (Some((start, end)), None) => fastvep_hgvs::hgvsc_noncoding(
                &id,
                start,
                end,
                &hv.hgvs_ref,
                &hv.hgvs_alt,
                transcript.spliced_seq.as_deref(),
            )
            .map(|description| (description, 0)),
            // Not "is this intronic": a variant with one end in an exon and the other in an intron
            // has no pair of exonic cDNA positions, and `intron_at` reads its first base only.
            (None, _) => hgvsc_shifted_with_shift(
                self.sequence,
                chrom,
                transcript,
                &id,
                hv.start,
                hv.end,
                hv.anchor_start,
                &hv.genomic_ref,
                &hv.genomic_alt,
                &hv.hgvs_ref,
                &hv.hgvs_alt,
                coding_start,
                coding_start.and(transcript.cdna_coding_end),
                hv.shift,
            ),
        }
    }
}

/// Give `vf` what the gene-level databases (OMIM, gnomAD constraint, the ClinVar protein index) hold
/// for each gene that it has a row of.
fn attach_gene_annotations(vf: &mut VariationFeature, providers: &[GeneIndex]) {
    if providers.is_empty() {
        return;
    }
    // Borrowed from the rows: a `String` per row, to find out that its gene was met, is a `String`
    // per transcript of the window.
    let mut met: HashSet<&str> = HashSet::new();
    for gene in vf
        .transcript_variations
        .iter()
        .filter_map(|tv| tv.gene_symbol.as_deref())
    {
        if !met.insert(gene) {
            continue;
        }
        for provider in providers {
            if let Ok(Some(json)) = provider.annotate_gene(gene) {
                vf.gene_annotations.push(GeneAnnotation {
                    gene_symbol: gene.to_string(),
                    json_key: provider.json_key().to_string(),
                    json_string: json,
                });
            }
        }
    }
}
