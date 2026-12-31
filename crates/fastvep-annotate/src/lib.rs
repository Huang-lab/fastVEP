//! Shared annotation engine for fastVEP.
//!
//! Provides [`AnnotationContext`] which loads transcript models, reference sequences,
//! and supplementary annotation sources, then annotates VCF variants against them.
//!
//! Used by both `fastvep-web` (production HTTP server) and `fastvep-cli` (embedded web server).
//! The CLI batch pipeline (`run_annotate`) has its own streaming implementation but shares
//! the same underlying crates.

mod colocated;
pub mod coverage;
mod hgvs_normalize;
mod hgvsp;
pub mod pick;
pub mod sv;

pub use colocated::known_cells;
pub use coverage::{
    describe_chromosomes, expected_chromosomes, normalize_chromosome, SourceCoverage,
};
pub use hgvs_normalize::{
    clipped_span, convert_ins_to_dup_range, convert_ins_to_dup_range_noncoding, hgvs_allele,
    hgvs_allele_on_transcript, hgvs_placement, hgvsc_shifted, hgvsc_shifted_outcome,
    hgvsc_shifted_with_shift, hgvsg_clipped, hgvsg_per_alt, hgvsg_vep, intronic_dup_span,
    intronic_ins_as_dup, is_shiftable_indel, reference_for_hgvs, three_prime_shift_genomic,
    HgvsAllele, ShiftedHgvsc,
};
pub use hgvsp::{hgvsp_for_allele, HgvspRequest};

use anyhow::{Context, Result};
use fastvep_cache::annotation::{AnnotationProvider, AnnotationValue};
use fastvep_cache::fasta::ReferenceFasta;
use fastvep_cache::gff::parse_gff3;
use fastvep_cache::gzip::open_maybe_gzip;
use fastvep_cache::providers::{
    FastaSequenceProvider, IndexedTranscriptProvider, SequenceProvider, TranscriptProvider,
};
use fastvep_consequence::ConsequencePredictor;
use fastvep_core::{Allele, Consequence, SpliceContext, TranscriptLocation};
use fastvep_genome::Transcript;
use fastvep_io::output;
use fastvep_io::variant::{AlleleAnnotation, TranscriptVariation, VariationFeature};
use fastvep_io::vcf::VcfParser;
use pick::{apply_pick, PickRequest, DEFAULT_PICK_ORDER};
use rayon::prelude::*;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

/// Pre-loaded annotation context shared by web and CLI.
///
/// Holds transcript models, a reference sequence provider, a consequence predictor,
/// and supplementary annotation providers (ClinVar, gnomAD, etc.).
pub struct AnnotationContext {
    pub transcript_provider: IndexedTranscriptProvider,
    pub seq_provider: Option<Box<dyn SequenceProvider + Send + Sync>>,
    pub predictor: ConsequencePredictor,
    pub gff3_source: Option<String>,
    pub distance: u64,
    pub hgvs: bool,
    /// Supplementary annotation providers (ClinVar, gnomAD, etc.).
    ///
    /// Held unwrapped: every `AnnotationProvider` method takes `&self` and the
    /// trait requires `Send + Sync`, so concurrent lookups need no external
    /// lock — the readers own the synchronization for their internal caches.
    /// These used to be `Mutex<Box<dyn AnnotationProvider>>`, which serialized
    /// every lookup of every provider across concurrent `/annotate` requests
    /// (and which the CLI pipeline worked around by immediately unwrapping).
    pub sa_providers: Vec<Box<dyn AnnotationProvider>>,
    /// Database files of the SA directory that were found and not loaded, with why. A source that
    /// is in this list is a source that is missing from every annotation and classification the
    /// context makes, so whoever serves the context reports it.
    pub sa_skipped: Vec<SkippedSource>,
    /// Gene-level annotation providers (OMIM, gnomAD gene constraints, ClinVar protein index).
    pub gene_providers: Vec<fastvep_sa::gene::GeneIndex>,
    /// ACMG-AMP classification configuration (None = disabled).
    pub acmg_config: Option<fastvep_classification::AcmgConfig>,
    /// Read an insertion as the point between `POS` and `POS + 1`, as the VCF specification
    /// describes it, and not as the interval of its `SVLEN` bases that Ensembl VEP reads (the
    /// default). See [`fastvep_io::vcf::ParseOptions::insertion_as_point`].
    pub sv_insertion_as_point: bool,
    /// Curated functional-assay evidence supplying PS3/BS3 (None = not provided).
    ///
    /// PS3 and BS3 are the two criteria that cannot be computed from variant
    /// data. Without this the classifier reports them NotEvaluated, which is
    /// the honest answer rather than a silent absence of evidence.
    pub functional_evidence: Option<fastvep_classification::FunctionalEvidenceIndex>,
}

impl AnnotationContext {
    /// Build a context from GFF3, optional FASTA, and optional SA directory.
    pub fn new(
        gff3: Option<&str>,
        fasta: Option<&str>,
        sa_dir: Option<&str>,
        distance: u64,
    ) -> Result<Self> {
        let gff3_source: Option<String> = gff3.map(|p| {
            Path::new(p)
                .file_name()
                .map(|n| n.to_string_lossy().to_string())
                .unwrap_or_else(|| p.to_string())
        });

        let mut transcripts = if let Some(gff3_path) = gff3 {
            let cache_path =
                fastvep_cache::transcript_cache::default_cache_path(Path::new(gff3_path));
            let from_cache = if cache_path.exists() {
                let is_fresh = fastvep_cache::transcript_cache::cache_is_fresh(
                    &cache_path,
                    Path::new(gff3_path),
                );
                if is_fresh {
                    match fastvep_cache::transcript_cache::load_cache(&cache_path) {
                        Ok(transcripts) => Some(transcripts),
                        // Said the way the CLI says it (`load_transcript_models`): a cache of a
                        // stale format is what an upgrade leaves, and takes a line, with the
                        // evidence for it at debug level; any other reason, a failed checksum or
                        // a cut file, is a warning with the whole chain. Either way the cache is
                        // rebuilt from the GFF3 below, and written again.
                        Err(e) => {
                            match e.downcast_ref::<fastvep_cache::transcript_cache::StaleCacheFormat>() {
                                Some(stale) => {
                                    tracing::info!(
                                        "The transcript cache {} {}; reading {gff3_path} instead",
                                        cache_path.display(),
                                        stale.summary()
                                    );
                                    tracing::debug!("{}", stale.detail);
                                }
                                None => tracing::warn!(
                                    "Ignoring the transcript cache {}: {e:#}; reading {gff3_path} instead",
                                    cache_path.display()
                                ),
                            }
                            None
                        }
                    }
                } else {
                    None
                }
            } else {
                None
            };
            if let Some(trs) = from_cache {
                tracing::info!("Loaded {} transcripts from cache", trs.len());
                trs
            } else {
                // Magic bytes, not the suffix: a gzipped GFF3 renamed to
                // `.gff3` used to parse as text and yield zero transcripts.
                let gff_file = open_maybe_gzip(Path::new(gff3_path))?;
                let trs = parse_gff3(gff_file)?;
                if trs.is_empty() {
                    return Err(anyhow::anyhow!(
                        "GFF3 file {} produced 0 transcripts — likely malformed, truncated, or unrecognized format. Refusing to continue with empty transcript set.",
                        gff3_path
                    ));
                }
                tracing::info!("Loaded {} transcripts from {}", trs.len(), gff3_path);
                if let Err(e) = fastvep_cache::transcript_cache::save_cache(&trs, &cache_path) {
                    tracing::warn!("Could not save cache: {}", e);
                }
                trs
            }
        } else {
            Vec::new()
        };

        let seq_provider: Option<Box<dyn SequenceProvider + Send + Sync>> = if let Some(
            fasta_path,
        ) = fasta
        {
            match ReferenceFasta::open(Path::new(fasta_path))? {
                ReferenceFasta::Mapped(reader) => {
                    tracing::info!("Memory-mapped FASTA from {}", fasta_path);
                    Some(Box::new(
                        fastvep_cache::providers::MmapFastaSequenceProvider::new(reader),
                    ))
                }
                ReferenceFasta::Loaded {
                    reader,
                    ignored_fai,
                } => {
                    if ignored_fai {
                        tracing::warn!(
                                "Ignoring {fasta_path}.fai: the FASTA is gzip-compressed, and a .fai addresses the uncompressed file"
                            );
                    }
                    tracing::info!("Loaded FASTA from {}", fasta_path);
                    Some(Box::new(FastaSequenceProvider::new(reader)))
                }
            }
        } else {
            None
        };

        // A non-coding transcript needs its spliced sequence only for HGVS - the
        // 3'-rule and `dup` collapsing are read off it - and building it for
        // every lncRNA and retained-intron transcript roughly doubles this step,
        // so it is built here where HGVS is always on and gated in the CLI.
        if let Some(ref sp) = seq_provider {
            let built = AtomicUsize::new(0);
            transcripts.par_iter_mut().for_each(|tr| {
                if tr.spliced_seq.is_none()
                    && tr
                        .build_sequences(|chrom, start, end| {
                            sp.fetch_sequence(chrom, start, end)
                                .map_err(|e| e.to_string())
                        })
                        .is_ok()
                {
                    built.fetch_add(1, Ordering::Relaxed);
                }
            });
            let built = built.load(Ordering::Relaxed);
            tracing::info!("Built sequences for {} transcripts", built);

            // Re-save cache with pre-built sequences so future startups skip this step
            if built > 0 {
                if let Some(gff3_path) = gff3 {
                    let cache_path =
                        fastvep_cache::transcript_cache::default_cache_path(Path::new(gff3_path));
                    match fastvep_cache::transcript_cache::save_cache(&transcripts, &cache_path) {
                        Ok(()) => tracing::info!("Updated cache with pre-built sequences"),
                        Err(e) => tracing::warn!("Could not update cache with sequences: {}", e),
                    }
                }
            }
        }

        let transcript_provider = IndexedTranscriptProvider::new(transcripts);
        let predictor = ConsequencePredictor::new(distance, distance);

        // Load supplementary annotation providers (.osa, .osa2 files)
        let (sa_providers, mut sa_skipped) = if let Some(dir) = sa_dir {
            load_sa_providers_reporting(Path::new(dir))?
        } else {
            (Vec::new(), Vec::new())
        };

        let (gene_providers, skipped_genes) = if let Some(dir) = sa_dir {
            load_gene_providers_reporting(Path::new(dir))?
        } else {
            (Vec::new(), Vec::new())
        };
        sa_skipped.extend(skipped_genes);
        for source in &sa_skipped {
            tracing::warn!("{source}");
        }
        if let Some(conflict) = check_sa_assemblies(&sa_providers, &gene_providers) {
            tracing::warn!("{conflict}");
        }

        Ok(Self {
            functional_evidence: None,
            transcript_provider,
            seq_provider,
            predictor,
            gff3_source,
            distance,
            hgvs: true,
            sa_providers,
            sa_skipped,
            gene_providers,
            acmg_config: None,
            sv_insertion_as_point: false,
        })
    }

    /// How many transcripts a variant at these coordinates overlaps, with the context's distance
    /// on each side: the rows its answer has before its alternate alleles multiply them. Counting
    /// them costs one query of the transcript index and no annotation, which is what lets a
    /// server size a batch, or refuse a variant, before any work is spent on it.
    pub fn overlapping_transcripts(&self, chrom: &str, start: u64, end: u64) -> usize {
        let query_start = start.saturating_sub(self.distance).max(1);
        let query_end = end.saturating_add(self.distance);
        self.transcript_provider
            .get_transcripts(chrom, query_start, query_end)
            .map_or(0, |transcripts| transcripts.len())
    }

    pub fn transcript_count(&self) -> usize {
        self.transcript_provider.transcript_count()
    }

    /// Which chromosomes the loaded gnomAD databases hold.
    pub fn coverage(&self) -> SourceCoverage {
        SourceCoverage::of(&self.sa_providers)
    }

    /// The autosomes and X that the gene model has transcripts on and the loaded gnomAD databases
    /// hold nothing of, in natural order. Empty when there is nothing to say: no gnomAD database
    /// is loaded (the sources report that), or the databases hold every chromosome the gene model
    /// has, or they cannot say which they hold.
    ///
    /// A gnomAD of some chromosomes only is loaded and answers "no record" for the rest, which
    /// PM2 reads as absence from the population; see [`coverage`].
    pub fn gnomad_lacks(&self) -> Vec<String> {
        let wanted = expected_chromosomes(self.transcript_provider.chromosomes());
        self.coverage().gnomad_lacks(&wanted)
    }

    /// Which sources of the classifier's reference stack are loaded.
    ///
    /// The classifier needs this because an annotation says nothing about a source that was
    /// not opened: a variant with no gnomAD record and a run with no gnomAD database look the
    /// same, and PM2 reads the first as absence from controls. BP3 is the other reader. An
    /// interval source only produces an annotation on a hit, so "not in a repeat" and "no
    /// repeat database was loaded" are indistinguishable from the annotation list alone, and
    /// reading a miss as the latter makes BP3 report a setup error on every in-frame indel
    /// outside a repeat.
    ///
    /// Matched on the same keys the classifier reads them by (`Source::from_json_key`), so a
    /// source named such that this says it is loaded is exactly a source the criteria will
    /// actually read.
    pub fn loaded_sources(&self) -> fastvep_classification::LoadedSources {
        fastvep_classification::LoadedSources::from_json_keys(
            self.sa_providers.iter().map(|p| p.json_key()).chain(
                self.gene_providers
                    .iter()
                    .map(|g| g.header.json_key.as_str()),
            ),
        )
    }

    /// Names of loaded supplementary annotation sources, each once: a source held in a shard
    /// for every chromosome is one source.
    pub fn sa_source_names(&self) -> Vec<String> {
        let mut names: Vec<String> = Vec::new();
        for provider in &self.sa_providers {
            if !names.iter().any(|n| n == provider.name()) {
                names.push(provider.name().to_string());
            }
        }
        names
    }

    /// What each loaded source is, once: its key, name, version (the date of the release when it
    /// dated itself), assembly, and how many files hold it.
    pub fn sa_source_details(&self) -> Vec<SourceDetail> {
        let mut details: Vec<SourceDetail> = Vec::new();
        for provider in &self.sa_providers {
            let meta = provider.metadata();
            match details.iter_mut().find(|d| d.key == meta.json_key) {
                Some(existing) => existing.files += 1,
                None => details.push(SourceDetail {
                    key: meta.json_key.clone(),
                    name: meta.name.clone(),
                    version: meta.version.clone(),
                    assembly: meta.assembly.clone(),
                    files: 1,
                }),
            }
        }
        details
    }

    /// Load a genome from GFF3 path (+ optional FASTA + optional SA directory).
    /// Replaces transcripts, sequence provider, and SA providers.
    pub fn load_genome(
        &mut self,
        gff3_path: &str,
        fasta_path: Option<&str>,
        sa_dir: Option<&str>,
    ) -> Result<usize> {
        let new_ctx = Self::new(Some(gff3_path), fasta_path, sa_dir, self.distance)?;
        let tr_count = new_ctx.transcript_provider.transcript_count();
        self.transcript_provider = new_ctx.transcript_provider;
        self.seq_provider = new_ctx.seq_provider;
        self.predictor = new_ctx.predictor;
        self.gff3_source = new_ctx.gff3_source;
        self.sa_providers = new_ctx.sa_providers;
        self.sa_skipped = new_ctx.sa_skipped;
        self.gene_providers = new_ctx.gene_providers;
        Ok(tr_count)
    }

    /// Replace the transcript models by parsing GFF3 text uploaded from the browser.
    pub fn update_gff3_text(&mut self, gff3_text: &str) -> Result<(usize, usize)> {
        let mut transcripts = parse_gff3(gff3_text.as_bytes())?;
        let gene_count = {
            let mut genes = std::collections::HashSet::new();
            for t in &transcripts {
                genes.insert(t.gene.stable_id.clone());
            }
            genes.len()
        };

        if let Some(ref sp) = self.seq_provider {
            let mut built = 0usize;
            for tr in &mut transcripts {
                if tr.spliced_seq.is_none()
                    && tr
                        .build_sequences(|chrom, start, end| {
                            sp.fetch_sequence(chrom, start, end)
                                .map_err(|e| e.to_string())
                        })
                        .is_ok()
                {
                    built += 1;
                }
            }
            if built > 0 {
                tracing::info!("Built sequences for {} transcripts", built);
            }
        }

        let tr_count = transcripts.len();
        self.transcript_provider = IndexedTranscriptProvider::new(transcripts);
        self.gff3_source = Some("user-upload".to_string());
        tracing::info!(
            "Updated GFF3: {} genes, {} transcripts",
            gene_count,
            tr_count
        );
        Ok((gene_count, tr_count))
    }

    /// Annotate VCF text and return JSON results, using `self.acmg_config`.
    ///
    /// `pick` is `None` for a run that reports every transcript.
    pub fn annotate_vcf_text(
        &self,
        vcf_text: &str,
        pick: Option<PickRequest>,
    ) -> Result<Vec<serde_json::Value>> {
        self.annotate_vcf_text_with_acmg(vcf_text, pick, self.acmg_config.as_ref())
    }

    /// Annotate VCF text and return JSON results, using an explicit ACMG
    /// config for this call instead of `self.acmg_config`.
    ///
    /// This only needs `&self` (no mutation of shared context state), so
    /// callers serving concurrent requests over a shared `AnnotationContext`
    /// can take a read lock instead of a write lock — see fastvep-web's
    /// `annotate` handler, which used to mutate `self.acmg_config` per
    /// request under a write lock, serializing all concurrent traffic
    /// (including unrelated reads) behind whichever annotation was running.
    pub fn annotate_vcf_text_with_acmg(
        &self,
        vcf_text: &str,
        pick: Option<PickRequest>,
        acmg_config: Option<&fastvep_classification::AcmgConfig>,
    ) -> Result<Vec<serde_json::Value>> {
        // Computed once: PM2 and BP3 must tell "no record" from "no database", and only the
        // context knows which sources are open.
        let sources = self.loaded_sources();
        // And which chromosomes the gnomAD databases hold: a variant on another has no record
        // because there is nothing to hold one, which PM2 must not read as absence.
        let coverage = self.coverage();
        let mut vcf_parser =
            VcfParser::new(vcf_text.as_bytes())?.with_options(fastvep_io::vcf::ParseOptions {
                insertion_as_point: self.sv_insertion_as_point,
                ..Default::default()
            });

        // Extract sample names from VCF #CHROM header
        let sample_names: Vec<String> = vcf_parser
            .header_lines()
            .last()
            .filter(|l| l.starts_with("#CHROM"))
            .map(|l| l.split('\t').skip(9).map(|s| s.to_string()).collect())
            .unwrap_or_default();

        let mut variants = vcf_parser.read_all()?;

        // gnomAD stores left-aligned, parsimonious alleles, so its queries are
        // normalized against the reference (see the SA block below). Whether that
        // applies depends only on the loaded context, not on the variant, so it
        // is resolved once here instead of re-scanning every provider for every
        // variant.
        let has_gnomad = self.seq_provider.is_some()
            && self.sa_providers.iter().any(|sa| sa.json_key() == "gnomad");

        let functional_evidence = self.functional_evidence.as_ref();

        for vf in &mut variants {
            // A structural variant is paired with its transcripts, and predicted, as Ensembl VEP
            // does it (`sv`): by the window of each of its positions and by the class it was given.
            // `fastvep annotate` asks the same function.
            if let Some(sequence) = self.seq_provider.as_deref() {
                sv::expand_tandem_repeat(
                    vf,
                    sequence as &dyn SequenceProvider,
                    Some(fastvep_io::vcf::DEFAULT_MAX_SV_SIZE),
                );
            }
            let sv::Overlap {
                transcripts: overlapping,
                predictions: sv_run,
            } = sv::overlap(&self.transcript_provider, vf, self.distance);
            let is_sv = vf.sv.is_some();
            let chrom = &vf.position.chromosome;

            if is_sv && sv_run.is_none() {
                // no transcript is paired with it: one `intergenic_variant` for each of its alleles
                sv::annotate_sv_intergenic(vf);
            } else if !is_sv && overlapping.is_empty() {
                // The variant's own HGVSg is there whether or not a transcript is (VEP's
                // intergenic output ends in the function that writes it), and the transcript
                // rows of this loop have it under `hgvs`, so these do.
                let hgvsg = if self.hgvs {
                    hgvsg_per_alt(
                        self.seq_provider
                            .as_deref()
                            .map(|sp| sp as &dyn SequenceProvider),
                        chrom,
                        vf.position.start,
                        vf.position.end,
                        &vf.ref_allele,
                        &vf.alt_alleles,
                    )
                } else {
                    Vec::new()
                };
                annotate_intergenic(vf);
                if self.hgvs {
                    for tv in &mut vf.transcript_variations {
                        for aa in &mut tv.allele_annotations {
                            aa.hgvsg = vf
                                .alt_alleles
                                .iter()
                                .position(|alt| *alt == aa.allele)
                                .and_then(|i| hgvsg[i].clone());
                        }
                    }
                }
            } else {
                let consequences: Vec<fastvep_consequence::TranscriptConsequence> = match sv_run {
                    // one for each transcript, in the order they were found in, which is the
                    // order of `overlapping`
                    Some(predictions) => predictions.into_iter().map(|p| p.consequence).collect(),
                    None => {
                        self.predictor
                            .predict(
                                &vf.position,
                                &vf.ref_allele,
                                &vf.alt_alleles,
                                &overlapping,
                                None,
                            )
                            .transcript_consequences
                    }
                };

                // The reference an HGVS description is written against: the genome's, where the
                // VCF has `N` and where its REF is not the reference's (`reference_for_hgvs`).
                // Read only for a run that writes a description, as `fastvep annotate` does: it is
                // a read of the FASTA for every record.
                let hgvs_ref = if self.hgvs && !is_sv {
                    reference_for_hgvs(
                        self.seq_provider
                            .as_deref()
                            .map(|sp| sp as &dyn SequenceProvider),
                        chrom,
                        vf.position.start,
                        vf.position.end,
                        &vf.ref_allele,
                    )
                } else {
                    std::borrow::Cow::Borrowed(&vf.ref_allele)
                };

                // HGVSg is the variant's, the same on every transcript row, and
                // reading the reference to place it is not free: made once per
                // record, as `fastvep annotate` does.
                let hgvsg_by_alt = if self.hgvs && !is_sv {
                    hgvsg_per_alt(
                        self.seq_provider
                            .as_deref()
                            .map(|sp| sp as &dyn SequenceProvider),
                        chrom,
                        vf.position.start,
                        vf.position.end,
                        &hgvs_ref,
                        &vf.alt_alleles,
                    )
                } else {
                    Vec::new()
                };

                for (i, tc) in consequences.iter().enumerate() {
                    // `predict` returns one consequence per transcript it was
                    // handed, in that order, so index `i` is the match. The
                    // scan is the fallback for a predictor that ever stops
                    // promising that; without it the lookup cost grew with the
                    // square of the transcripts overlapping the variant.
                    let transcript: Option<&Transcript> = overlapping
                        .get(i)
                        .copied()
                        .filter(|t| t.stable_id == tc.transcript_id)
                        .or_else(|| {
                            overlapping
                                .iter()
                                .copied()
                                .find(|t| t.stable_id == tc.transcript_id)
                        });

                    // No row for `*` or a placeholder, as in VEP (see the same filter in
                    // `fastvep annotate`).
                    // Sized for the alleles there are: collecting a filtered iterator starts a `Vec` at four
                    // elements, and an `AlleleAnnotation` is over 600 bytes, so every transcript row of a one-ALT
                    // record asked for 2.5 KB and used 0.6 KB of it.
                    let mut allele_annotations: Vec<AlleleAnnotation> =
                        Vec::with_capacity(tc.allele_consequences.len());
                    allele_annotations.extend(
                        tc.allele_consequences
                            .iter()
                            .filter(|ac| ac.allele != Allele::Missing)
                            .map(|ac| {
                                let mut ann = AlleleAnnotation {
                                    allele: ac.allele.clone(),
                                    sv_allele: ac.sv_allele,
                                    consequences: ac.consequences.clone(),
                                    impact: ac.impact,
                                    location: ac.location,
                                    protein_position: ac.protein_range(),
                                    amino_acids: ac.amino_acids.clone(),
                                    codons: ac.codons.clone(),
                                    exon: ac.exon,
                                    splice: Default::default(),
                                    distance: ac.distance,
                                    protein_length: ac.protein_length,
                                    escapes_nmd: ac.escapes_nmd,
                                    hgvsc: None,
                                    hgvsp: None,
                                    hgvsg: None,
                                    hgvs_offset: None,
                                    existing_variation: vec![],
                                    sift: None,
                                    polyphen: None,
                                    supplementary: Vec::new(),
                                    acmg_classification: None,
                                    pick: false,
                                };

                                // How far the HGVS description moved 3' from the VCF's
                                // own position
                                let mut shift = 0u64;

                                // none of a structural variant's rows has an HGVS description
                                if self.hgvs && !is_sv {
                                    ann.hgvsg = vf
                                        .alt_alleles
                                        .iter()
                                        .position(|alt| *alt == ac.allele)
                                        .and_then(|i| hgvsg_by_alt[i].clone());
                                    // An ALT that is not plain bases (`N`) has no HGVSc, as
                                    // in Ensembl (`return undef if variation_feature_seq =~
                                    // m/[^ACGT\-]/`).
                                    if let Some(tr) =
                                        transcript.filter(|_| ac.allele.is_plain_bases())
                                    {
                                        let versioned_tid = match tr.version {
                                            Some(v) => format!("{}.{}", tc.transcript_id, v),
                                            None => tc.transcript_id.to_string(),
                                        };
                                        // Read the way HGVS reads it: clipped of
                                        // the bases the pair repeats at either end,
                                        // and facing the transcript. A multi-allelic
                                        // record is trimmed once for the whole site,
                                        // so an allele that reaches here as a
                                        // replacement may still be a plain deletion.
                                        let provider = self
                                            .seq_provider
                                            .as_deref()
                                            .map(|sp| sp as &dyn SequenceProvider);
                                        let hv = hgvs_allele_on_transcript(
                                            provider,
                                            chrom,
                                            tr,
                                            vf.position.start,
                                            vf.position.end,
                                            &hgvs_ref,
                                            &ac.allele,
                                            // `zip`: a pair with one end mapped is a variant with
                                            // one end in an exon and the other in an intron, which
                                            // has no cDNA span at all. Collapsing it to a point
                                            // names one base of a change that covers seventeen.
                                            // (The `cDNA_position` cell says `601-?` for it.)
                                            ac.cdna_start
                                                .zip(ac.cdna_end)
                                                .map(|(a, b)| (a.min(b), a.max(b))),
                                        );
                                        if let Some(hv) = hv {
                                            // Every indel is 3'-shifted over the genome,
                                            // so it routes through `hgvsc_shifted`
                                            // whether or not both its ends are exonic:
                                            // the shift crosses splice sites, and the
                                            // description has to follow it there.
                                            // Without a reference there is no walk to
                                            // make, so those fall to the cDNA renderer
                                            // below, which shifts on the spliced sequence
                                            // instead - not the same answer across a
                                            // splice site, but the only one available.
                                            // `hgvsc_shifted` also returns `None` for a
                                            // variant it cannot place at all, and that
                                            // falls the same way.
                                            let shifted =
                                                (is_shiftable_indel(&hv.hgvs_ref, &hv.hgvs_alt)
                                                    && provider.is_some())
                                                .then(|| {
                                                    hgvsc_shifted_outcome(
                                                        provider,
                                                        chrom,
                                                        tr,
                                                        &versioned_tid,
                                                        hv.start,
                                                        hv.end,
                                                        hv.anchor_start,
                                                        &hv.genomic_ref,
                                                        &hv.genomic_alt,
                                                        &hv.hgvs_ref,
                                                        &hv.hgvs_alt,
                                                        tr.cdna_coding_start,
                                                        tr.cdna_coding_end,
                                                        hv.shift,
                                                    )
                                                });
                                            ann.hgvsc = match (shifted, tr.cdna_coding_start) {
                                                (Some(ShiftedHgvsc::Written(h, moved)), _) => {
                                                    shift = moved;
                                                    Some(h)
                                                }
                                                // A description the 3'-rule carries off the end of the transcript, or one for a
                                                // change that is not a plain overlap of it: Ensembl writes nothing, and the cDNA
                                                // renderer below must not write what Ensembl would not.
                                                (Some(ShiftedHgvsc::NoDescription), _) => None,
                                                (
                                                    Some(ShiftedHgvsc::CannotRender) | None,
                                                    Some(coding_start),
                                                ) => match hv.cdna {
                                                    Some((cs, ce)) => fastvep_hgvs::hgvsc_with_seq(
                                                        &versioned_tid,
                                                        cs,
                                                        ce,
                                                        &hv.hgvs_ref,
                                                        &hv.hgvs_alt,
                                                        coding_start,
                                                        tr.cdna_coding_end,
                                                        tr.spliced_seq.as_deref(),
                                                        tr.codon_table_start_phase,
                                                    ),
                                                    // Not "is this intronic": a variant
                                                    // with one end in an exon and the
                                                    // other in an intron has no exonic
                                                    // cDNA pair, and `intron_at` reads
                                                    // its first base only.
                                                    None => hgvsc_shifted_with_shift(
                                                        provider,
                                                        chrom,
                                                        tr,
                                                        &versioned_tid,
                                                        hv.start,
                                                        hv.end,
                                                        hv.anchor_start,
                                                        &hv.genomic_ref,
                                                        &hv.genomic_alt,
                                                        &hv.hgvs_ref,
                                                        &hv.hgvs_alt,
                                                        Some(coding_start),
                                                        tr.cdna_coding_end,
                                                        hv.shift,
                                                    )
                                                    .map(|(h, moved)| {
                                                        shift = moved;
                                                        h
                                                    }),
                                                },
                                                (Some(ShiftedHgvsc::CannotRender) | None, None) => {
                                                    match hv.cdna {
                                                        Some((cs, ce)) => {
                                                            fastvep_hgvs::hgvsc_noncoding(
                                                                &versioned_tid,
                                                                cs,
                                                                ce,
                                                                &hv.hgvs_ref,
                                                                &hv.hgvs_alt,
                                                                tr.spliced_seq.as_deref(),
                                                            )
                                                        }
                                                        None => hgvsc_shifted_with_shift(
                                                            provider,
                                                            chrom,
                                                            tr,
                                                            &versioned_tid,
                                                            hv.start,
                                                            hv.end,
                                                            hv.anchor_start,
                                                            &hv.genomic_ref,
                                                            &hv.genomic_alt,
                                                            &hv.hgvs_ref,
                                                            &hv.hgvs_alt,
                                                            None,
                                                            None,
                                                            hv.shift,
                                                        )
                                                        .map(|(h, moved)| {
                                                            shift = moved;
                                                            h
                                                        }),
                                                    }
                                                }
                                            };
                                        }

                                        // HGVSp
                                        ann.hgvsp = hgvsp_for_allele(&HgvspRequest {
                                            predictor: &self.predictor,
                                            transcript: tr,
                                            provider,
                                            chrom,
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
                                }

                                // VEP's HGVS_OFFSET: the distance the description moved,
                                // signed by the strand, and only when there is one.
                                if shift > 0 && (ann.hgvsc.is_some() || ann.hgvsp.is_some()) {
                                    let strand = transcript.map_or(1, |t| t.strand.as_int());
                                    ann.hgvs_offset = Some(shift as i64 * i64::from(strand));
                                }

                                ann
                            }),
                    );

                    if allele_annotations.is_empty() {
                        continue;
                    }

                    // Collect every transcript here; `pick` runs as a single
                    // post-pass below so it can compare all candidates, the
                    // same way `fastvep annotate --pick` does.
                    vf.transcript_variations.push(TranscriptVariation {
                        transcript_id: tc.transcript_id.clone(),
                        gene_id: tc.gene_id.clone(),
                        gene_symbol: tc.gene_symbol.clone(),
                        biotype: tc.biotype.clone(),
                        allele_annotations,
                        canonical: tc.canonical,
                        strand: tc.strand,
                        source: self.gff3_source.clone(),
                        protein_id: transcript.and_then(|t| t.protein_id.clone()),
                        mane_select: transcript.and_then(|t| t.mane_select.clone()),
                        mane_plus_clinical: transcript.and_then(|t| t.mane_plus_clinical.clone()),
                        tsl: transcript.and_then(|t| t.tsl),
                        appris: transcript.and_then(|t| t.appris.clone()),
                        ccds: transcript.and_then(|t| t.ccds.clone()),
                        gencode_primary: transcript.map(|t| t.gencode_primary).unwrap_or(false),
                        symbol_source: transcript.and_then(|t| t.gene.symbol_source.clone()),
                        hgnc_id: transcript.and_then(|t| t.gene.hgnc_id.clone()),
                        flags: transcript.map(|t| t.flags.clone()).unwrap_or_default(),
                    });
                }
            }

            // Apply the pick before SA/ACMG so those passes only run on the
            // surviving transcripts, and before `compute_most_severe` so the
            // summary term describes the transcripts actually reported.
            // Shares `pick::` with `fastvep annotate --pick`: this path used to
            // keep "canonical, or the first transcript seen", which returned a
            // non-canonical first row next to the canonical one for a
            // single-gene variant.
            if let Some(request) = pick {
                apply_pick(
                    &mut vf.transcript_variations,
                    &request.plan(DEFAULT_PICK_ORDER),
                );
            }

            // Supplementary annotation: query SA providers once per unique
            // allele, then attach the result to each (transcript, allele)
            // slot. SA results don't depend on the transcript, so this avoids
            // the T× amplification across overlapping transcripts.
            if !self.sa_providers.is_empty() {
                attach_supplementary(
                    vf,
                    &self.sa_providers,
                    self.seq_provider
                        .as_ref()
                        .map(|sp| &**sp as &dyn SequenceProvider),
                    has_gnomad,
                );
            }

            // Gene-level annotation pass (OMIM, gnomAD gene constraints, etc.)
            if !self.gene_providers.is_empty() {
                use fastvep_cache::annotation::GeneAnnotationProvider;
                // Borrowed from the rows: a `String` per row, to find out that its gene was met, is a
                // `String` per transcript of the window.
                let mut seen_genes: std::collections::HashSet<&str> =
                    std::collections::HashSet::new();
                for tv in &vf.transcript_variations {
                    if let Some(gene_sym) = tv.gene_symbol.as_deref() {
                        if seen_genes.insert(gene_sym) {
                            for gp in &self.gene_providers {
                                if let Ok(Some(json)) = gp.annotate_gene(gene_sym) {
                                    vf.gene_annotations.push(fastvep_core::GeneAnnotation {
                                        gene_symbol: gene_sym.to_string(),
                                        json_key: gp.json_key().to_string(),
                                        json_string: json,
                                    });
                                }
                            }
                        }
                    }
                }
            }

            // ACMG-AMP classification pass (after all SA annotations are attached)
            //
            // ACMG-AMP (Richards 2015) is a classification of a sequence change. A structural
            // variant has the terms of a sequence change in a row (`frameshift_variant` for a
            // deletion inside an exon, `start_lost` for an inversion over a start codon), and PVS1
            // would read them as what they are for a base, so it is not given a classification: the
            // criteria for copy number variants are another document's (Riggs 2020).
            if let Some(acmg_cfg) = acmg_config.filter(|_| vf.sv.is_none()) {
                // Parse sample genotypes if trio config is present
                let trio_genotypes = extract_trio_genotypes(vf, acmg_cfg, &sample_names);

                let functional_by_alt = resolve_functional_by_alt(functional_evidence, vf);
                // Resolved here rather than inside the classifier: the ClinVar
                // splice index is keyed by genomic coordinate, and
                // `extract_classification_input` is handed a transcript-level
                // view that carries none.
                let query_alleles = vf.query_alleles();
                let mut row_transcripts = RowTranscripts::new(&overlapping);
                let sources = coverage.sources_for(sources, vf);

                for tv in &mut vf.transcript_variations {
                    let gene_sym = tv.gene_symbol.as_deref().unwrap_or("");
                    let gene_anns: Vec<&fastvep_core::GeneAnnotation> = vf
                        .gene_annotations
                        .iter()
                        .filter(|ga| ga.gene_symbol == gene_sym)
                        .collect();
                    let transcript = row_transcripts.of(&tv.transcript_id);
                    for aa in &mut tv.allele_annotations {
                        let alt_idx = vf.alt_alleles.iter().position(|a| *a == aa.allele);
                        if let Some(tr) = transcript {
                            aa.splice = splice_context(
                                self.seq_provider
                                    .as_deref()
                                    .map(|sp| sp as &dyn SequenceProvider),
                                &vf.position.chromosome,
                                tr,
                                vf.position.start,
                                vf.position.end,
                                &vf.ref_allele,
                                &aa.allele,
                                &aa.consequences,
                            );
                        }
                        let input = fastvep_classification::extract_classification_input(
                            &aa.consequences,
                            aa.impact,
                            tv.gene_symbol.as_deref(),
                            tv.canonical,
                            aa.amino_acids.as_ref(),
                            aa.protein_position.map(|(s, _)| s),
                            aa.hgvsc.as_deref(),
                            aa.splice,
                            aa.exon,
                            aa.protein_length,
                            aa.escapes_nmd,
                            sources,
                            splice_ps1_evidence(aa, &gene_anns, &query_alleles, alt_idx),
                            alt_idx
                                .and_then(|i| query_alleles.get(i))
                                .map(|(_, pos, r, a)| {
                                    (
                                        vf.position.chromosome.to_string(),
                                        *pos,
                                        r.clone(),
                                        a.clone(),
                                    )
                                }),
                            fastvep_classification::is_pure_insertion(&vf.ref_allele),
                            alt_idx.and_then(|i| functional_by_alt[i].clone()),
                            &aa.supplementary,
                            &gene_anns,
                            &vf.supplementary_annotations,
                            trio_genotypes.0.clone(),
                            trio_genotypes.1.clone(),
                            trio_genotypes.2.clone(),
                            vec![], // companion_variants populated in second pass
                        );
                        let result = fastvep_classification::classify(&input, acmg_cfg);
                        aa.acmg_classification = serde_json::to_value(&result).ok().map(Box::new);
                    }
                }
            }

            vf.compute_most_severe();
        }

        // Compound-het enrichment pass: re-evaluate PM3/BP2 with companion variant data
        if let Some(acmg_cfg) = acmg_config {
            if acmg_cfg.trio.is_some() {
                enrich_compound_het(
                    &mut variants,
                    acmg_cfg,
                    &sample_names,
                    functional_evidence,
                    sources,
                    &coverage,
                );
            }
        }

        Ok(variants
            .iter()
            .map(|vf| output::format_json(vf, false))
            .collect())
    }
}

/// Per-allele scaffold for `--sa-only` mode: creates a TranscriptVariation
/// per alt allele with empty consequences so the SA attachment loop has a
/// slot to populate while emitting no default-CSQ annotation.
pub fn annotate_sa_only_scaffold(vf: &mut VariationFeature) {
    for alt in vf.alt_alleles.iter().filter(|a| **a != Allele::Missing) {
        vf.transcript_variations.push(TranscriptVariation {
            transcript_id: "-".into(),
            gene_id: "-".into(),
            gene_symbol: None,
            biotype: "-".into(),
            allele_annotations: vec![AlleleAnnotation {
                allele: alt.clone(),
                sv_allele: None,
                consequences: vec![],
                impact: fastvep_core::Impact::Modifier,
                splice: Default::default(),
                location: TranscriptLocation::default(),
                protein_position: None,
                amino_acids: None,
                codons: None,
                exon: None,
                distance: None,
                protein_length: None,
                escapes_nmd: None,
                hgvsc: None,
                hgvsp: None,
                hgvsg: None,
                hgvs_offset: None,
                existing_variation: vec![],
                sift: None,
                polyphen: None,
                supplementary: Vec::new(),
                acmg_classification: None,
                pick: false,
            }],
            canonical: false,
            strand: fastvep_core::Strand::Forward,
            source: None,
            protein_id: None,
            mane_select: None,
            mane_plus_clinical: None,
            tsl: None,
            appris: None,
            ccds: None,
            gencode_primary: false,
            symbol_source: None,
            hgnc_id: None,
            flags: Vec::new(),
        });
    }
}

pub fn annotate_intergenic(vf: &mut VariationFeature) {
    // No row for `*` or a placeholder: a record with none but those is not annotated
    for alt in vf.alt_alleles.iter().filter(|a| **a != Allele::Missing) {
        vf.transcript_variations.push(TranscriptVariation {
            transcript_id: "-".into(),
            gene_id: "-".into(),
            gene_symbol: None,
            biotype: "-".into(),
            allele_annotations: vec![AlleleAnnotation {
                allele: alt.clone(),
                sv_allele: None,
                consequences: vec![Consequence::IntergenicVariant],
                impact: fastvep_core::Impact::Modifier,
                splice: Default::default(),
                location: TranscriptLocation::default(),
                protein_position: None,
                amino_acids: None,
                codons: None,
                exon: None,
                distance: None,
                protein_length: None,
                escapes_nmd: None,
                hgvsc: None,
                hgvsp: None,
                hgvsg: None,
                hgvs_offset: None,
                existing_variation: vec![],
                sift: None,
                polyphen: None,
                supplementary: Vec::new(),
                acmg_classification: None,
                pick: false,
            }],
            canonical: false,
            strand: fastvep_core::Strand::Forward,
            source: None,
            protein_id: None,
            mane_select: None,
            mane_plus_clinical: None,
            tsl: None,
            appris: None,
            ccds: None,
            gencode_primary: false,
            symbol_source: None,
            hgnc_id: None,
            flags: Vec::new(),
        });
    }
    if !vf.transcript_variations.is_empty() {
        vf.most_severe_consequence = Some(Consequence::IntergenicVariant);
    }
}

/// The `(cDNA anchor, offset)` pair one genomic position maps to on a
/// transcript, with an offset of 0 for an exonic base.
///
/// An indel that reaches from an exon into an intron has one end of each kind,
/// and a span written from its intronic end alone claims the change happens
/// where its far end does. That is not a cosmetic difference: PVS1 reads the
/// offset off HGVSc to decide whether a splice consequence reached the
/// canonical dinucleotide.
pub fn intronic_or_exonic_cdna(
    transcript: &fastvep_genome::Transcript,
    genomic: u64,
) -> Option<(u64, i64)> {
    transcript
        .genomic_to_intronic_cdna(genomic)
        .or_else(|| transcript.genomic_to_cdna(genomic).map(|c| (c, 0)))
}

/// Supplementary-annotation lookups that failed, counted per source.
///
/// A provider error and a provider miss used to be the same thing at the call
/// site - both per-variant loops wrote `if let Ok(Some(ann))`, so a source that
/// *could not answer* produced a record indistinguishable from one it simply had
/// nothing for. That is the silent wrong answer this codebase is most exposed
/// to. A `.osa2` chunk whose JSON blob exceeds the decompression limit fails
/// every lookup in its megabase of the genome, and the only visible effect was a
/// missing column: on a dense converted SpliceAI database, 295 of 300 variants
/// came back with no score and the run reported success (#101).
///
/// Reporting per variant is not an option - the loop runs millions of times - so
/// the first message from each source is kept and the rest counted, for one
/// summary at the end of the run.
#[derive(Default)]
pub struct SaLookupErrors {
    /// `json_key -> (failures, first message)`.
    inner: std::sync::Mutex<std::collections::HashMap<String, (u64, String)>>,
}

impl SaLookupErrors {
    /// Record one failed lookup. Only ever called off the happy path, so the
    /// mutex is never contended by a successful annotation.
    pub fn record(&self, source: &str, err: &anyhow::Error) {
        let Ok(mut map) = self.inner.lock() else {
            return; // a poisoned counter must not take the run down with it
        };
        // Look the source up borrowed, and build the strings only when it is
        // new. A source that is unreadable rather than merely missing a record
        // fails on *every* variant, so this runs once per variant per broken
        // source across every worker; `entry()` would allocate the key and
        // format the error again each time.
        if let Some(seen) = map.get_mut(source) {
            seen.0 += 1;
            return;
        }
        map.insert(source.to_string(), (1, format!("{err:#}")));
    }

    /// `(source, failures, first message)` for every source that has failed a lookup, sorted by
    /// source: what a server that does not end, and so never prints the summary of the run, reads
    /// to tell its clients that a database could not answer.
    pub fn snapshot(&self) -> Vec<(String, u64, String)> {
        let Ok(map) = self.inner.lock() else {
            return Vec::new();
        };
        let mut rows: Vec<(String, u64, String)> = map
            .iter()
            .map(|(source, (count, first))| (source.clone(), *count, first.clone()))
            .collect();
        rows.sort_by(|a, b| a.0.cmp(&b.0));
        rows
    }

    /// One line per source that failed, sorted so the output is reproducible.
    pub fn report_lines(&self) -> Vec<String> {
        let Ok(map) = self.inner.lock() else {
            return Vec::new();
        };
        let mut rows: Vec<_> = map.iter().collect();
        rows.sort_by(|a, b| a.0.cmp(b.0));
        rows.iter()
            .map(|(source, (count, first))| {
                format!(
                    "warning: {source} could not be read for {count} variant lookup(s); \
                     those variants carry no {source} annotation, which is not the same as \
                     having none. First error: {first}"
                )
            })
            .collect()
    }
}

/// The process-wide collector, shared by both annotation pipelines for the same
/// reason the SA caches are shared: the providers are reached from deep inside
/// two independent per-variant loops.
pub fn sa_lookup_errors() -> &'static SaLookupErrors {
    static ERRORS: std::sync::OnceLock<SaLookupErrors> = std::sync::OnceLock::new();
    ERRORS.get_or_init(SaLookupErrors::default)
}

/// The allele lookups that more than one database answered under one JSON key.
///
/// An allele's annotation holds one value per key, so when two databases that
/// share a key both have a record for it the pipeline keeps one and the other is
/// gone from the output without a word. Which one is not something the user
/// chose: the databases are read in path order, so `gnomad_exomes_chr1.osa2` and
/// `gnomad_genomes_chr1.osa2` in one `--sa-dir` leave the genomes frequency, from
/// a tenth of the individuals, behind every coding variant of the chromosome.
/// For `gnomad` that is not cosmetic, because BA1, BS1, BS2 and PM2 all read it.
///
/// Counted per source and reported once at the end of the run, as
/// [`SaLookupErrors`] does, because the loop runs millions of times.
#[derive(Default)]
pub struct SaDuplicateAnswers {
    /// `json_key -> (lookups answered twice, chromosome and position of the one among them that sorts first)`.
    inner: std::sync::Mutex<std::collections::HashMap<String, (u64, String, u64)>>,
}

impl SaDuplicateAnswers {
    /// Record one allele at `chrom:pos` that a second database of `source` answered.
    pub fn record(&self, source: &str, chrom: &str, pos: u64) {
        let Ok(mut map) = self.inner.lock() else {
            return; // a poisoned counter must not take the run down with it
        };
        match map.get_mut(source) {
            Some(seen) => {
                seen.0 += 1;
                // The site that sorts first and not the first to arrive: the lookups run on
                // several threads, and the line a run ends with should not depend on which got there first.
                if (chrom, pos) < (seen.1.as_str(), seen.2) {
                    seen.1 = chrom.to_string();
                    seen.2 = pos;
                }
            }
            None => {
                map.insert(source.to_string(), (1, chrom.to_string(), pos));
            }
        }
    }

    /// One line per source that was answered twice, sorted so the output is
    /// reproducible.
    pub fn report_lines(&self) -> Vec<String> {
        let Ok(map) = self.inner.lock() else {
            return Vec::new();
        };
        let mut rows: Vec<_> = map.iter().collect();
        rows.sort_by(|a, b| a.0.cmp(b.0));
        rows.iter()
            .map(|(source, (count, chrom, pos))| {
                let consequence = if source.as_str() == "gnomad" {
                    "the ACMG criteria BA1, BS1, BS2 and PM2 read that one record. gnomAD's \
                     v4.1 joint release already combines the exomes and the genomes: build one \
                     database from it instead of loading two"
                } else {
                    "keep one database for each source and chromosome"
                };
                format!(
                    "warning: {count} allele lookup(s) were answered by more than one database \
                     under the key `{source}` (the first, by position, at {chrom}:{pos}). An allele has one \
                     `{source}` annotation, so the answer from the database that sorts last by \
                     path was kept and the others were dropped; {consequence}."
                )
            })
            .collect()
    }
}

/// The process-wide collector, for the same reason as [`sa_lookup_errors`].
pub fn sa_duplicate_answers() -> &'static SaDuplicateAnswers {
    static DUPLICATES: std::sync::OnceLock<SaDuplicateAnswers> = std::sync::OnceLock::new();
    DUPLICATES.get_or_init(SaDuplicateAnswers::default)
}

/// What the supplementary-annotation databases said about the alleles of one variant.
#[derive(Debug, Default)]
pub struct SupplementaryAnswers {
    /// `(JSON key, JSON)` pairs under the allele as `AlleleAnnotation::allele` prints it.
    pub by_allele: std::collections::HashMap<String, Vec<(String, String)>>,
    /// The JSON keys of the databases whose lookup failed.
    pub unread: Vec<String>,
}

/// Give each row of `vf` what the databases hold for its allele, and note in `vf.unread_sources` the
/// databases that could not say.
pub fn attach_supplementary(
    vf: &mut VariationFeature,
    sa_providers: &[Box<dyn AnnotationProvider>],
    seq_provider: Option<&dyn SequenceProvider>,
    normalize_gnomad_queries: bool,
) {
    let answers =
        supplementary_for_alleles(vf, sa_providers, seq_provider, normalize_gnomad_queries);
    for tv in &mut vf.transcript_variations {
        for aa in &mut tv.allele_annotations {
            if let Some(results) = answers.by_allele.get(aa.allele.as_str()) {
                aa.supplementary.extend(results.iter().cloned());
            }
        }
    }
    vf.unread_sources = answers.unread;
}

/// What the supplementary-annotation databases hold for each allele of `vf`.
///
/// Asked once per unique allele and not once per (transcript, allele) slot: the
/// answer does not depend on the transcript, which would otherwise multiply the
/// lookups by the number of transcripts that overlap the variant.
///
/// One function for the annotation loop of the library and the one of the command
/// line. Each had a copy of this block, and the copies did not ask the same question.
/// The library's asked with the alleles as the parser trims them for the consequence
/// step (`-` for an empty allele, the position moved past the anchor), while every
/// database of alleles is keyed on the form the VCF wrote: so an insertion or a
/// deletion was found by the command line and missed by both web servers, which
/// read a miss as "absent from gnomAD" and let PM2 fire on a common variant.
/// [`VariationFeature::query_alleles`] is the form the databases hold.
pub fn supplementary_for_alleles(
    vf: &VariationFeature,
    sa_providers: &[Box<dyn AnnotationProvider>],
    seq_provider: Option<&dyn SequenceProvider>,
    normalize_gnomad_queries: bool,
) -> SupplementaryAnswers {
    let chrom = &vf.position.chromosome;
    let sa_queries = vf.query_alleles();
    let mut answers = SupplementaryAnswers::default();
    // The alleles already asked about, compared as alleles: a record has one to a few, and a window
    // of `--distance 500000` puts hundreds of transcript rows under them, so printing each row's
    // allele to find out that it is one of those few built a `String` per row to throw it away.
    let mut asked: Vec<&Allele> = Vec::new();
    for tv in &vf.transcript_variations {
        for aa in &tv.allele_annotations {
            if asked.contains(&&aa.allele) {
                continue;
            }
            asked.push(&aa.allele);
            let allele_key = aa.allele.to_string();
            // Two alleles can print alike without comparing equal (any base string that is not
            // UTF-8 prints as `?`), and the answers are keyed by what they print.
            if answers.by_allele.contains_key(&allele_key) {
                continue;
            }
            let (query_pos, ref_str, alt_str) = sa_queries
                .iter()
                .find(|(allele, _, _, _)| allele == &allele_key)
                .map(|(_, pos, ref_allele, alt_allele)| {
                    (*pos, ref_allele.clone(), alt_allele.clone())
                })
                .unwrap_or_else(|| {
                    (
                        vf.position.start,
                        vf.ref_allele.to_string(),
                        allele_key.clone(),
                    )
                });
            // gnomAD stores left-aligned, parsimonious alleles; the representation in
            // the input can differ for an indel, especially in a repeat, and the lookup
            // would silently miss, which makes PM2 fire on a common variant. The query is
            // normalized to gnomAD's minimal representation, only when a gnomAD source
            // and a reference are present, and only for the gnomAD lookup: every other
            // source keeps the form the VCF wrote.
            let gnomad_norm = if normalize_gnomad_queries {
                seq_provider.map(|sp| {
                    fastvep_cache::normalize::normalize_variant(
                        sp, chrom, query_pos, &ref_str, &alt_str,
                    )
                })
            } else {
                None
            };
            let mut results: Vec<(String, String)> = Vec::new();
            for sa in sa_providers {
                let (sa_pos, sa_ref, sa_alt) = if !sa.metadata().match_by_allele {
                    // A source that is not keyed by allele is asked by position alone.
                    (vf.position.start, "", "")
                } else if sa.json_key() == "gnomad" {
                    match &gnomad_norm {
                        Some(n) => (n.pos, n.ref_allele.as_str(), n.alt_allele.as_str()),
                        None => (query_pos, ref_str.as_str(), alt_str.as_str()),
                    }
                } else {
                    (query_pos, ref_str.as_str(), alt_str.as_str())
                };
                // A failed lookup is not a miss: see `SaLookupErrors`.
                match sa.annotate_position(chrom, sa_pos, sa_ref, sa_alt) {
                    Ok(Some(ann)) => {
                        let json_str = match ann {
                            AnnotationValue::Json(j) => j,
                            AnnotationValue::Positional(j) => j,
                            AnnotationValue::Interval(v) => {
                                format!("[{}]", v.join(","))
                            }
                        };
                        if results.iter().any(|(key, _)| key == sa.json_key()) {
                            sa_duplicate_answers().record(sa.json_key(), chrom, query_pos);
                        }
                        results.push((sa.json_key().to_string(), json_str));
                    }
                    Ok(None) => {}
                    Err(e) => {
                        sa_lookup_errors().record(sa.json_key(), &e);
                        if !answers.unread.iter().any(|key| key == sa.json_key()) {
                            answers.unread.push(sa.json_key().to_string());
                        }
                    }
                }
            }
            answers.by_allele.insert(allele_key, results);
        }
    }
    answers
}

/// The records whose REF allele is not what the reference has at their position.
///
/// A VCF made against another build, or with a wrong REF for any other reason, annotates without
/// an error: the consequence and the codons come from the transcript's own sequence, and the
/// description of the change is written against the reference as Ensembl does, which is not
/// the REF it was given. Nothing says that the file and the reference disagree, so the run says it,
/// once, with how many and the first.
#[derive(Default)]
pub struct RefMismatches {
    count: std::sync::atomic::AtomicU64,
    /// The example the summary names: the one that sorts first by contig and position among the
    /// first thousand seen, so that the message does not depend on which thread got there first.
    example: std::sync::Mutex<Option<(String, u64, String, String)>>,
}

impl RefMismatches {
    pub fn record(&self, chrom: &str, start: u64, given: &str, reference: &str) {
        let n = self
            .count
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        if n >= 1_000 {
            return;
        }
        if let Ok(mut example) = self.example.lock() {
            let earlier = example
                .as_ref()
                .is_some_and(|(c, p, _, _)| (c.as_str(), *p) <= (chrom, start));
            if !earlier {
                *example = Some((
                    chrom.to_string(),
                    start,
                    given.to_string(),
                    reference.to_string(),
                ));
            }
        }
    }

    pub fn count(&self) -> u64 {
        self.count.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// The summary line, if there is anything to say.
    pub fn report_line(&self) -> Option<String> {
        let count = self.count();
        if count == 0 {
            return None;
        }
        let (chrom, start, given, reference) = self.example.lock().ok()?.clone()?;
        Some(format!(
            "warning: {count} record(s) have a REF allele that is not the reference's \
             (for example {chrom}:{start}, where the VCF has REF `{given}` and the reference has `{reference}`); \
             the HGVS descriptions are written against the reference, as Ensembl VEP writes them. \
             Check that the VCF and the --fasta are the same assembly."
        ))
    }
}

/// The process-wide collector, for the same reason as [`sa_lookup_errors`].
pub fn ref_mismatches() -> &'static RefMismatches {
    static MISMATCHES: std::sync::OnceLock<RefMismatches> = std::sync::OnceLock::new();
    MISMATCHES.get_or_init(RefMismatches::default)
}

/// Print the REF mismatch summary, if there is one.
pub fn report_ref_mismatches() {
    if let Some(line) = ref_mismatches().report_line() {
        eprintln!("{line}");
    }
}

/// Print the supplementary-annotation failure summary, if there is one: the
/// lookups that failed, and the ones that more than one database answered.
pub fn report_sa_lookup_errors() {
    for line in sa_lookup_errors()
        .report_lines()
        .into_iter()
        .chain(sa_duplicate_answers().report_lines())
    {
        eprintln!("{line}");
    }
}

/// Put an allele into transcript orientation for a reverse-strand transcript.
///
/// VCF alleles are given in genomic order, so reading them on the minus strand
/// means reversing them as well as complementing each base. Complementing in
/// place is indistinguishable for a single base, which is why it survived: it
/// showed up only once a multi-base alternate reached HGVS, where a
/// reverse-strand `ACG` was written `delinsTGC` instead of `delinsCGT`.
pub fn reverse_complement_allele(allele: &Allele) -> Allele {
    match allele {
        Allele::Sequence(bases) => {
            Allele::Sequence(fastvep_genome::codon::reverse_complement(bases))
        }
        other => other.clone(),
    }
}

/// Extract trio genotype information from a VariationFeature's VCF sample columns.
///
/// Returns (proband, mother, father) GenotypeInfo tuples.
pub fn extract_trio_genotypes(
    vf: &VariationFeature,
    acmg_cfg: &fastvep_classification::AcmgConfig,
    sample_names: &[String],
) -> (
    Option<fastvep_classification::GenotypeInfo>,
    Option<fastvep_classification::GenotypeInfo>,
    Option<fastvep_classification::GenotypeInfo>,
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
fn sample_data_to_genotype_info(
    sample: &fastvep_io::sample::SampleData,
) -> fastvep_classification::GenotypeInfo {
    let gt = sample.genotype.as_ref();
    let is_het = gt.is_some_and(|g| g.is_het());
    let is_hom_ref = gt.is_some_and(|g| g.is_hom_ref());
    let is_hom_alt = gt.is_some_and(|g| g.is_hom_alt());
    let is_missing = gt.is_none_or(|g| g.is_missing());
    let is_phased = gt.is_some_and(|g| g.phased);

    // Determine which alt allele index is carried
    let alt_allele_index = gt.and_then(|g| g.alleles.iter().filter_map(|a| *a).find(|&a| a > 0));

    fastvep_classification::GenotypeInfo {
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

/// Compound-het enrichment pass: after all variants are annotated,
/// group by gene and identify companion variant relationships,
/// then re-evaluate PM3/BP2 with companion data.
///
/// One function for the library's loop (a slice of records) and the command line's (a slice of
/// borrows into its batch), so that the two cannot read a companion differently.
pub fn enrich_compound_het<V: std::borrow::BorrowMut<VariationFeature>>(
    variants: &mut [V],
    acmg_cfg: &fastvep_classification::AcmgConfig,
    sample_names: &[String],
    functional_evidence: Option<&fastvep_classification::FunctionalEvidenceIndex>,
    sources: fastvep_classification::LoadedSources,
    coverage: &SourceCoverage,
) {
    use std::collections::HashMap;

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
        let trio_genotypes = extract_trio_genotypes(vf, acmg_cfg, sample_names);
        let proband_gt = &trio_genotypes.0;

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
                    fastvep_classification::clinvar_partner_class(&aa.supplementary);

                // Whether it is rare enough to count as another variant's companion for PM3: the
                // verdict its own classification recorded (see `CompanionVariant::meets_pm2`).
                let meets_pm2 = fastvep_classification::companion_rarity_in_result(
                    aa.acmg_classification.as_deref(),
                );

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
            let companions: Vec<fastvep_classification::CompanionVariant> = het_variants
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

                    fastvep_classification::CompanionVariant {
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

            // Re-extract classification input with companion data and re-classify
            let vf: &VariationFeature = variants[info.vf_idx].borrow();
            let tv = &vf.transcript_variations[info.tv_idx];
            let aa = &tv.allele_annotations[info.aa_idx];
            let gene_sym = tv.gene_symbol.as_deref().unwrap_or("");
            let gene_anns: Vec<&fastvep_core::GeneAnnotation> = vf
                .gene_annotations
                .iter()
                .filter(|ga| ga.gene_symbol == gene_sym)
                .collect();
            let functional_by_alt = resolve_functional_by_alt(functional_evidence, vf);
            let query_alleles = vf.query_alleles();
            let alt_idx = vf.alt_alleles.iter().position(|a| *a == aa.allele);

            let trio_genotypes = extract_trio_genotypes(vf, acmg_cfg, sample_names);

            let input = fastvep_classification::extract_classification_input(
                &aa.consequences,
                aa.impact,
                tv.gene_symbol.as_deref(),
                tv.canonical,
                aa.amino_acids.as_ref(),
                aa.protein_position.map(|(s, _)| s),
                aa.hgvsc.as_deref(),
                aa.splice,
                aa.exon,
                aa.protein_length,
                aa.escapes_nmd,
                coverage.sources_for(sources, vf),
                splice_ps1_evidence(aa, &gene_anns, &query_alleles, alt_idx),
                alt_idx
                    .and_then(|i| query_alleles.get(i))
                    .map(|(_, pos, r, a)| {
                        (
                            vf.position.chromosome.to_string(),
                            *pos,
                            r.clone(),
                            a.clone(),
                        )
                    }),
                fastvep_classification::is_pure_insertion(&vf.ref_allele),
                alt_idx.and_then(|i| functional_by_alt[i].clone()),
                &aa.supplementary,
                &gene_anns,
                &vf.supplementary_annotations,
                trio_genotypes.0,
                trio_genotypes.1,
                trio_genotypes.2,
                companions,
            );
            let result = fastvep_classification::classify(&input, acmg_cfg);
            variants[info.vf_idx].borrow_mut().transcript_variations[info.tv_idx]
                .allele_annotations[info.aa_idx]
                .acmg_classification = serde_json::to_value(&result).ok().map(Box::new);
        }
    }
}

/// Describe a `--sa-dir` whose databases were built for different assemblies,
/// or `None` when they agree.
///
/// Each database is stamped with the `--assembly` it was built with, but
/// nothing compared them: a GRCh37 database in a GRCh38 run loads, queries and
/// answers with the data of a different base, or with nothing, and no message
/// says so (#137). The run's own assembly is not compared here (an Ensembl GFF3
/// names its build in a `#!genome-version` line, which is not read), so this
/// catches the mixed directory, which is how the mistake is made when both builds
/// come from the same script.
pub fn sa_assembly_conflict<'a>(
    databases: impl IntoIterator<Item = (&'a str, &'a str)>,
) -> Option<String> {
    // GRCh37/hg19 and GRCh38/hg38 are the same builds under two names.
    let canonical = |assembly: &str| match assembly.to_ascii_lowercase().as_str() {
        "grch37" | "hg19" | "b37" => "GRCh37".to_string(),
        "grch38" | "hg38" => "GRCh38".to_string(),
        _ => assembly.to_string(),
    };
    let mut by_assembly: std::collections::BTreeMap<String, Vec<&str>> = Default::default();
    for (json_key, assembly) in databases {
        let keys = by_assembly.entry(canonical(assembly)).or_default();
        if !keys.contains(&json_key) {
            keys.push(json_key);
        }
    }
    if by_assembly.len() < 2 {
        return None;
    }
    let groups: Vec<String> = by_assembly
        .iter()
        .map(|(assembly, keys)| format!("{assembly} ({})", keys.join(", ")))
        .collect();
    Some(format!(
        "--sa-dir holds databases built for different assemblies: {}. Variants are looked up by coordinate, so a database for the other assembly answers with a different base's data or nothing. Keep one assembly per directory.",
        groups.join("; ")
    ))
}

/// Run [`sa_assembly_conflict`] over loaded allele-level and gene-level providers.
pub fn check_sa_assemblies(
    sa_providers: &[Box<dyn AnnotationProvider>],
    gene_providers: &[fastvep_sa::gene::GeneIndex],
) -> Option<String> {
    sa_assembly_conflict(
        sa_providers
            .iter()
            .map(|p| (p.json_key(), p.metadata().assembly.as_str()))
            .chain(
                gene_providers
                    .iter()
                    .map(|g| (g.header.json_key.as_str(), g.header.assembly.as_str())),
            ),
    )
}

/// A database file that was found in a `--sa-dir` and not loaded, and why.
///
/// Loading does not fail on one: the directory may hold a source that is not needed, and a run is
/// better served by the others than by none. But a file that is skipped is a source that is
/// missing, and a run that does not say so classifies and annotates without it as if it had never
/// been asked for, so every caller of a loader that matters hears about each of these.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SkippedSource {
    pub path: std::path::PathBuf,
    /// Why, in words, for a log or a command line: it can carry paths.
    pub reason: String,
    /// Why, as a class, for a response that must not carry them.
    pub kind: SkippedKind,
}

/// The two ways a database file is found and not loaded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SkippedKind {
    /// It opens and holds no record.
    Empty,
    /// It could not be opened or read: a truncated copy, a file of another format.
    Unopenable,
}

impl SkippedKind {
    pub fn as_str(self) -> &'static str {
        match self {
            SkippedKind::Empty => "empty",
            SkippedKind::Unopenable => "unopenable",
        }
    }
}

impl std::fmt::Display for SkippedSource {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} was not loaded: {}", self.path.display(), self.reason)
    }
}

/// What a loaded source is, as `GET /api/status` reports it.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct SourceDetail {
    pub key: String,
    pub name: String,
    pub version: String,
    pub assembly: String,
    /// How many files hold it: a source kept in a shard for each chromosome is one source.
    pub files: usize,
}

/// What loading a directory of databases produced: the ones that loaded, in path order, and the
/// ones that were found and skipped, with why.
pub type LoadedAndSkipped<T> = (Vec<T>, Vec<SkippedSource>);

const EMPTY_DATABASE_REASON: &str = "it holds no records, which is a build that found nothing to \
     write (every contig name of its input unmatched, or a truncated download) and not a source of \
     annotations; rebuild it";

/// Load supplementary annotation providers (.osa, .osa2, .osi files) from a
/// directory.
///
/// Opening is done in parallel and the results are ordered by path (issue
/// #78). A per-chromosome deployment puts 200+ shards in one `--sa-dir`, and
/// opening a shard is latency-bound rather than CPU-bound, so serial opens made
/// startup scale linearly with shard count for no reason. Sorting by path also
/// makes the provider order - and therefore the output column order - depend on
/// the file names rather than on directory iteration order.
///
/// A file that cannot be opened, or that holds no record, is skipped and returned beside the
/// providers, in path order, with the reason.
pub fn load_sa_providers_reporting(
    sa_dir: &Path,
) -> Result<LoadedAndSkipped<Box<dyn AnnotationProvider>>> {
    use fastvep_sa::interval::OsiReader;
    use fastvep_sa::reader::SaReader;
    use fastvep_sa::reader_v2::Osa2Reader;
    use rayon::prelude::*;

    if !sa_dir.is_dir() {
        tracing::warn!(
            "SA directory does not exist: {} (skipping)",
            sa_dir.display()
        );
        return Ok((Vec::new(), Vec::new()));
    }

    let paths = sorted_paths_with_extensions(sa_dir, &["osa2", "osa", "osi"])?;

    // A source that fails to open is skipped, as before; only the directory walk itself is fatal.
    let opened: Vec<std::result::Result<Box<dyn AnnotationProvider>, SkippedSource>> = paths
        .par_iter()
        .map(|path| {
            let ext = path.extension().and_then(|e| e.to_str());
            let opened: Result<(&str, Box<dyn AnnotationProvider>)> = match ext {
                Some("osa2") => Osa2Reader::open(path).map(|r| ("SA v2", boxed(r))),
                Some("osa") => SaReader::open(path).map(|r| ("SA", boxed(r))),
                // Interval-level (.osi) - typically BED-derived custom sources.
                // Wired up alongside .osa so a directory with mixed file types
                // "just works" via --sa-dir; the OsiReader exposes the same
                // AnnotationProvider trait, returning AnnotationValue::Interval.
                Some("osi") => OsiReader::open(path).map(|r| ("SA interval", boxed(r))),
                _ => unreachable!("only the extensions asked for are listed"),
            };
            match opened {
                Ok((_, provider)) if provider.is_empty() => Err(SkippedSource {
                    path: path.clone(),
                    reason: EMPTY_DATABASE_REASON.to_string(),
                    kind: SkippedKind::Empty,
                }),
                Ok((kind, provider)) => {
                    tracing::info!("Loaded {}: {} ({})", kind, provider.name(), path.display());
                    Ok(provider)
                }
                Err(e) => Err(SkippedSource {
                    path: path.clone(),
                    reason: format!("{e:#}"),
                    kind: SkippedKind::Unopenable,
                }),
            }
        })
        .collect();

    let mut providers = Vec::with_capacity(opened.len());
    let mut skipped = Vec::new();
    for result in opened {
        match result {
            Ok(provider) => providers.push(provider),
            Err(source) => skipped.push(source),
        }
    }
    Ok((providers, skipped))
}

/// [`load_sa_providers_reporting`] for a caller that has no use for the list of what was skipped:
/// each is logged at warning level, which is seen only where a `tracing` subscriber is installed.
pub fn load_sa_providers(sa_dir: &Path) -> Result<Vec<Box<dyn AnnotationProvider>>> {
    let (providers, skipped) = load_sa_providers_reporting(sa_dir)?;
    for source in &skipped {
        tracing::warn!("{source}");
    }
    Ok(providers)
}

fn boxed<P: AnnotationProvider + 'static>(provider: P) -> Box<dyn AnnotationProvider> {
    Box::new(provider)
}

/// Every file in `dir` whose extension is one of `exts`, sorted by path so the
/// caller's provider order is reproducible across machines and filesystems.
///
/// A failed directory entry is propagated rather than skipped: on a network
/// `--sa-dir` a transient error would otherwise drop a shard, and the run would
/// finish successfully with that source's annotations simply missing.
fn sorted_paths_with_extensions(dir: &Path, exts: &[&str]) -> Result<Vec<std::path::PathBuf>> {
    let mut paths: Vec<std::path::PathBuf> = Vec::new();
    for entry in std::fs::read_dir(dir)
        .with_context(|| format!("Listing annotation directory {}", dir.display()))?
    {
        let path = entry
            .with_context(|| format!("Reading an entry of {}", dir.display()))?
            .path();
        if path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| exts.contains(&e))
        {
            paths.push(path);
        }
    }
    paths.sort();
    Ok(paths)
}

/// Load gene-level annotation providers (.oga files) from a directory.
///
/// Same ordering and parallelism contract as [`load_sa_providers_reporting`], and the same
/// accounting for a file that was skipped.
pub fn load_gene_providers_reporting(
    sa_dir: &Path,
) -> Result<LoadedAndSkipped<fastvep_sa::gene::GeneIndex>> {
    use rayon::prelude::*;

    if !sa_dir.is_dir() {
        return Ok((Vec::new(), Vec::new()));
    }

    let paths = sorted_paths_with_extensions(sa_dir, &["oga"])?;

    let opened: Vec<std::result::Result<fastvep_sa::gene::GeneIndex, SkippedSource>> = paths
        .par_iter()
        .map(|path| {
            match std::fs::File::open(path)
                .map_err(anyhow::Error::from)
                .and_then(|mut f| fastvep_sa::gene::GeneIndex::read_from(&mut f))
            {
                Ok(index) if index.is_empty() => Err(SkippedSource {
                    path: path.clone(),
                    reason: EMPTY_DATABASE_REASON.to_string(),
                    kind: SkippedKind::Empty,
                }),
                Ok(index) => {
                    tracing::info!(
                        "Loaded gene annotations: {} ({}, {} genes)",
                        index.header.name,
                        path.display(),
                        index.gene_count()
                    );
                    Ok(index)
                }
                Err(e) => Err(SkippedSource {
                    path: path.clone(),
                    reason: format!("{e:#}"),
                    kind: SkippedKind::Unopenable,
                }),
            }
        })
        .collect();

    let mut providers = Vec::with_capacity(opened.len());
    let mut skipped = Vec::new();
    for result in opened {
        match result {
            Ok(index) => providers.push(index),
            Err(source) => skipped.push(source),
        }
    }
    Ok((providers, skipped))
}

/// [`load_gene_providers_reporting`] for a caller that has no use for the list of what was skipped.
pub fn load_gene_providers(sa_dir: &Path) -> Result<Vec<fastvep_sa::gene::GeneIndex>> {
    let (providers, skipped) = load_gene_providers_reporting(sa_dir)?;
    for source in &skipped {
        tracing::warn!("{source}");
    }
    Ok(providers)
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
/// Public, and shared, for the reason [`splice_ps1_evidence`] is: `fastvep-cli`
/// classifies the same annotations by a different path, and this is the kind of
/// input one of the two ends up quietly not supplying.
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
        hgvs_placement: (!is_substitution
            && fastvep_classification::reads_hgvs_placement(consequences))
        .then(|| {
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
        at_exon_edge: fastvep_classification::reads_exon_edge(consequences)
            .then(|| transcript.touches_splice_exon_edge(start, end)),
    }
}

/// Whether PS1's splice path has a comparison variant for this allele.
///
/// A thin adapter: it pairs the allele with its VCF-form coordinates from
/// [`VariationFeature::query_alleles`] and hands them to the classifier, which
/// owns the rule. `None` whenever the allele has no coordinate to look up, which
/// is the same "cannot tell" the classifier returns for an unloaded index.
///
/// Public, and deliberately: `fastvep-cli` runs the same classification over
/// the same annotations by a different path, and a second copy of this adapter
/// there is how one of the two paths ends up quietly not applying a criterion.
pub fn splice_ps1_evidence(
    aa: &AlleleAnnotation,
    gene_anns: &[&fastvep_core::GeneAnnotation],
    query_alleles: &[(String, u64, String, String)],
    alt_idx: Option<usize>,
) -> Option<bool> {
    let (_, pos, ref_allele, alt) = query_alleles.get(alt_idx?)?;
    fastvep_classification::same_splice_position_pathogenic(
        &aa.consequences,
        gene_anns,
        aa.splice.intron_offset,
        *pos,
        ref_allele,
        alt,
    )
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
pub fn resolve_functional_by_alt(
    index: Option<&fastvep_classification::FunctionalEvidenceIndex>,
    vf: &VariationFeature,
) -> Vec<Option<fastvep_classification::FunctionalEvidence>> {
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

#[cfg(test)]
mod tests {
    #[test]
    fn mixed_assemblies_in_one_sa_dir_are_reported() {
        let msg = sa_assembly_conflict([
            ("clinvar", "GRCh38"),
            ("revel", "GRCh37"),
            ("gnomad", "GRCh38"),
        ])
        .expect("two assemblies must be reported");
        assert!(msg.contains("GRCh37 (revel)"), "{msg}");
        assert!(msg.contains("GRCh38 (clinvar, gnomad)"), "{msg}");
    }

    /// The database a PS1 reads is a gene-level one (`clinvar_protein.oga`), and its genomic splice
    /// positions are only right for the build it was made for. Nothing reads the build that its
    /// records name, because the header's is the same and is compared here with the others': a
    /// gene-level database of another assembly has to be reported like any other.
    #[test]
    fn a_gene_level_database_of_another_assembly_is_reported_too() {
        use fastvep_sa::gene::{GeneHeader, GeneIndex};
        let gene_level = |json_key: &str, assembly: &str| {
            GeneIndex::new(GeneHeader {
                schema_version: fastvep_sa::common::SCHEMA_VERSION,
                json_key: json_key.into(),
                name: json_key.into(),
                version: "test".into(),
                assembly: assembly.into(),
            })
        };
        let msg = check_sa_assemblies(
            &[],
            &[
                gene_level("omim", "GRCh38"),
                gene_level("clinvar_protein", "GRCh37"),
            ],
        )
        .expect("a GRCh37 index beside a GRCh38 one must be reported");
        assert!(msg.contains("GRCh37 (clinvar_protein)"), "{msg}");
        assert!(msg.contains("GRCh38 (omim)"), "{msg}");
        assert!(
            check_sa_assemblies(
                &[],
                &[
                    gene_level("omim", "GRCh38"),
                    gene_level("clinvar_protein", "hg38")
                ]
            )
            .is_none(),
            "one build under two names is not a conflict"
        );
    }

    #[test]
    fn one_assembly_under_two_names_is_not_a_conflict() {
        assert!(sa_assembly_conflict([("a", "GRCh38"), ("b", "hg38")]).is_none());
        assert!(sa_assembly_conflict([("a", "GRCh37"), ("b", "hg19")]).is_none());
        assert!(sa_assembly_conflict([]).is_none());
    }

    use super::*;

    /// fastvep-annotate is the shared engine both fastvep-cli and
    /// fastvep-web sit on top of, and had zero unit tests before this. This
    /// exercises the full annotate_vcf_text path without needing a real
    /// genome: an empty transcript set (gff3 = None) makes every variant
    /// intergenic, which is enough to verify the pipeline runs end-to-end
    /// and produces well-formed output.
    fn empty_context() -> AnnotationContext {
        AnnotationContext::new(None, None, None, 0).expect("empty context should build")
    }

    /// A context built from a sidecar that fails its checksum is built from the GFF3 instead, and
    /// the sidecar is written again. The library has no run to stop, and what it was given to read
    /// is the GFF3.
    #[test]
    fn a_sidecar_that_fails_its_checksum_is_rebuilt_from_the_gff3() {
        let dir = tempfile::tempdir().unwrap();
        let gff3 = dir.path().join("ann.gff3");
        std::fs::write(
            &gff3,
            "1\ttest\tgene\t1001\t1012\t.\t+\t.\tID=gene:ENSG_A;biotype=protein_coding\n\
             1\ttest\tmRNA\t1001\t1012\t.\t+\t.\tID=transcript:ENST_A;Parent=gene:ENSG_A;biotype=protein_coding\n\
             1\ttest\texon\t1001\t1012\t.\t+\t.\tID=exon:ENSE_A;Parent=transcript:ENST_A;rank=1\n",
        )
        .unwrap();
        let sidecar = fastvep_cache::transcript_cache::default_cache_path(&gff3);
        let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   1\t1005\t.\tA\tG\t.\tPASS\t.\n";
        let annotate = || {
            AnnotationContext::new(Some(gff3.to_str().unwrap()), None, None, 0)
                .expect("the context should build")
                .annotate_vcf_text(vcf, None)
                .unwrap()
        };

        let first = annotate();
        let mut damaged = std::fs::read(&sidecar).expect("the first context writes the sidecar");
        // The last byte of the frame, which is the last of its checksum. The file ends with the
        // table of frames, which is not what the cache holds: a header of 8 bytes, an entry of 8 for
        // the one frame, and a footer of 9.
        let checksum = damaged.len() - (8 + 8 + 9) - 1;
        damaged[checksum] ^= 0xFF;
        std::fs::write(&sidecar, &damaged).unwrap();
        // newer than the GFF3, so that it is the cache that is tried
        std::fs::File::options()
            .write(true)
            .open(&sidecar)
            .unwrap()
            .set_times(
                std::fs::FileTimes::new().set_modified(
                    std::time::SystemTime::now() + std::time::Duration::from_secs(3600),
                ),
            )
            .unwrap();

        assert_eq!(annotate(), first, "the answer is the one the GFF3 gives");
        assert_ne!(
            std::fs::read(&sidecar).unwrap(),
            damaged,
            "the sidecar was written again"
        );
        assert!(fastvep_cache::transcript_cache::load_cache(&sidecar).is_ok());
    }

    #[test]
    fn annotate_vcf_text_returns_one_result_per_variant() {
        let ctx = empty_context();
        let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   1\t100\t.\tA\tG\t.\tPASS\t.\n\
                   1\t200\t.\tC\tT\t.\tPASS\t.\n";
        let results = ctx.annotate_vcf_text(vcf, None).unwrap();
        assert_eq!(results.len(), 2);
        assert_eq!(
            results[0]["most_severe_consequence"],
            serde_json::json!("intergenic_variant")
        );
    }

    #[test]
    fn annotate_vcf_text_with_acmg_none_disables_classification_regardless_of_self_config() {
        let mut ctx = empty_context();
        // self.acmg_config is enabled...
        ctx.acmg_config = Some(fastvep_classification::AcmgConfig::default());
        let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   1\t100\t.\tA\tG\t.\tPASS\t.\n";

        // ...but an explicit None override (as fastvep-web now passes for
        // acmg_requested=false) must take precedence over self.acmg_config,
        // since concurrent requests share one AnnotationContext and must not
        // leak each other's ACMG preference.
        let results = ctx.annotate_vcf_text_with_acmg(vcf, None, None).unwrap();
        assert_eq!(results.len(), 1);
    }

    #[test]
    fn hgvsp_frameshift_skips_gracefully_on_inconsistent_spliced_seq_len() {
        // Regression: the HGVSp-frameshift branch slices
        // `spliced.as_bytes()[coding_start_idx..]` where `coding_start_idx`
        // comes from `tr.cdna_coding_start`. If `spliced_seq` is ever shorter
        // than `coding_start_idx` implies -- e.g. malformed/truncated GFF3-
        // or cache-derived transcript data -- this must not panic ("range
        // start index out of range"); it should just skip HGVSp generation.
        //
        // `cdna_coding_start`/`cdna_coding_end` (used by the predictor, via
        // `cdna_to_cds`, to classify the variant and via `translateable_seq`
        // to compute amino acids) are left internally consistent, so the
        // variant is still correctly classified as a frameshift with real
        // amino acids computed -- only `spliced_seq` itself (used solely by
        // fastvep-annotate's separate HGVSp-slicing code, not by the
        // predictor) is corrupted, isolating the guard under test.
        use fastvep_genome::{Exon, Gene, Transcript, Translation};

        // Two-exon transcript on chr1: exon1 is a 50bp 5' UTR (genomic
        // 1-50), exon2 is the fully-coding CDS (genomic 51-62): ATG AAA CCC
        // TAA (Met Lys Pro Stop).
        let mut transcript = Transcript {
            stable_id: "ENST_FS_TEST".into(),
            version: None,
            gene: Gene {
                stable_id: "ENSG_FS_TEST".into(),
                symbol: Some("FS-TEST".into()),
                symbol_source: None,
                hgnc_id: None,
                biotype: "protein_coding".into(),
                chromosome: "1".into(),
                start: 1,
                end: 62,
                strand: fastvep_core::Strand::Forward,
            },
            biotype: "protein_coding".into(),
            chromosome: "1".into(),
            start: 1,
            end: 62,
            strand: fastvep_core::Strand::Forward,
            exons: vec![
                Exon {
                    stable_id: "ENSE_FS_TEST_1".into(),
                    start: 1,
                    end: 50,
                    strand: fastvep_core::Strand::Forward,
                    phase: -1,
                    end_phase: 0,
                    rank: 1,
                },
                Exon {
                    stable_id: "ENSE_FS_TEST_2".into(),
                    start: 51,
                    end: 62,
                    strand: fastvep_core::Strand::Forward,
                    phase: 0,
                    end_phase: -1,
                    rank: 2,
                },
            ],
            translation: Some(Translation {
                stable_id: "ENSP_FS_TEST".into(),
                genomic_start: 51,
                genomic_end: 62,
                start_exon_rank: 2,
                start_exon_offset: 0,
                end_exon_rank: 2,
                end_exon_offset: 11,
            }),
            cdna_coding_start: Some(51),
            cdna_coding_end: Some(62),
            coding_region_start: Some(51),
            coding_region_end: Some(62),
            spliced_seq: None,
            translateable_seq: None,
            peptide: None,
            canonical: true,
            mane_select: None,
            mane_plus_clinical: None,
            tsl: None,
            appris: None,
            ccds: None,
            protein_id: Some("ENSP_FS_TEST".into()),
            protein_version: None,
            swissprot: vec![],
            trembl: vec![],
            uniparc: vec![],
            refseq_id: None,
            source: None,
            gencode_primary: false,
            flags: vec![],
            codon_table_start_phase: 0,
            initiator_met: false,
            cds_flags_from_sequence: false,
            readthrough: false,
        };

        transcript
            .build_sequences(|_chrom, start, _end| {
                if start == 1 {
                    Ok(b"N".repeat(50))
                } else {
                    Ok(b"ATGAAACCCTAA".to_vec())
                }
            })
            .expect("build_sequences should succeed for a well-formed test transcript");
        assert_eq!(
            transcript.translateable_seq.as_deref(),
            Some("ATGAAACCCTAA")
        );
        assert_eq!(transcript.spliced_seq.as_deref().map(|s| s.len()), Some(62));

        // Simulate `spliced_seq` becoming shorter than `cdna_coding_start`
        // implies (e.g. a corrupted/truncated cache reload of just this
        // field) -- `cdna_coding_start` (51) is left untouched, so
        // coding_start_idx (50) now exceeds the truncated spliced_seq's
        // length (20).
        transcript.spliced_seq = transcript.spliced_seq.map(|s| s[..20].to_string());

        let mut ctx = empty_context();
        ctx.transcript_provider = IndexedTranscriptProvider::new(vec![transcript]);

        // 1bp deletion of the "G" at genomic position 53 (VCF-anchored at
        // 52): ATG -> AT_ + AAA... = frameshift.
        let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   1\t52\t.\tTG\tT\t.\tPASS\t.\n";

        // Must not panic despite the truncated spliced_seq.
        let results = ctx
            .annotate_vcf_text_with_acmg(vcf, None, None)
            .expect("annotation should succeed even with a truncated spliced_seq");
        assert_eq!(results.len(), 1);

        // Confirm this actually exercised the guarded path: the variant must
        // still be classified as a frameshift with real amino acids (proving
        // the truncated spliced_seq didn't derail classification, since that
        // uses translateable_seq/coding_region_start/coding_region_end
        // instead), but with no hgvsp emitted (proving the slicing guard
        // skipped it rather than panicking).
        let tc = &results[0]["transcript_consequences"][0];
        let terms = tc["consequence_terms"]
            .as_array()
            .expect("consequence_terms should be present");
        assert!(
            terms
                .iter()
                .any(|t| t.as_str() == Some("frameshift_variant")),
            "expected frameshift_variant, got: {:?}",
            terms
        );
        assert!(
            tc.get("amino_acids").is_some(),
            "amino acids should still be computed from the intact translateable_seq: {:?}",
            tc
        );
        assert!(
            tc.get("hgvsp").is_none(),
            "hgvsp should be omitted (skipped), not present, when spliced_seq is \
             shorter than coding_start_idx implies: {:?}",
            tc
        );
    }

    /// Single-CDS-exon transcript behind a 50 bp 5' UTR, built from a CDS given
    /// in transcript orientation. On the reverse strand the genomic sequence is
    /// its reverse complement and CDS base i sits at genomic
    /// `cds_end + 1 - i`, so the same peptide can be exercised from both
    /// directions with one description.
    fn cds_transcript(strand: fastvep_core::Strand, cds: &str) -> fastvep_genome::Transcript {
        use fastvep_genome::{Exon, Gene, Transcript, Translation};
        let cds_len = cds.len() as u64;
        let cds_start = 51;
        let cds_end = cds_start + cds_len - 1;
        let genomic: String = if strand == fastvep_core::Strand::Forward {
            cds.to_string()
        } else {
            cds.chars()
                .rev()
                .map(|c| match c {
                    'A' => 'T',
                    'T' => 'A',
                    'C' => 'G',
                    'G' => 'C',
                    other => other,
                })
                .collect()
        };

        let mut transcript = Transcript {
            stable_id: "ENST_ANCHOR".into(),
            version: None,
            gene: Gene {
                stable_id: "ENSG_ANCHOR".into(),
                symbol: Some("ANCHOR-TEST".into()),
                symbol_source: None,
                hgnc_id: None,
                biotype: "protein_coding".into(),
                chromosome: "1".into(),
                start: 1,
                end: cds_end,
                strand,
            },
            biotype: "protein_coding".into(),
            chromosome: "1".into(),
            start: 1,
            end: cds_end,
            strand,
            exons: vec![
                Exon {
                    stable_id: "ENSE_ANCHOR_1".into(),
                    start: 1,
                    end: 50,
                    strand,
                    phase: -1,
                    end_phase: 0,
                    rank: if strand == fastvep_core::Strand::Forward {
                        1
                    } else {
                        2
                    },
                },
                Exon {
                    stable_id: "ENSE_ANCHOR_2".into(),
                    start: cds_start,
                    end: cds_end,
                    strand,
                    phase: 0,
                    end_phase: -1,
                    rank: if strand == fastvep_core::Strand::Forward {
                        2
                    } else {
                        1
                    },
                },
            ],
            translation: Some(Translation {
                stable_id: "ENSP_ANCHOR".into(),
                genomic_start: cds_start,
                genomic_end: cds_end,
                start_exon_rank: if strand == fastvep_core::Strand::Forward {
                    2
                } else {
                    1
                },
                start_exon_offset: 0,
                end_exon_rank: if strand == fastvep_core::Strand::Forward {
                    2
                } else {
                    1
                },
                end_exon_offset: cds_len - 1,
            }),
            // cDNA runs 5'->3' along the transcript, so the CDS follows the
            // 50 bp UTR only on the forward strand. On the reverse strand the
            // genomically-rightmost exon comes first, putting the CDS at the
            // very start of the cDNA.
            cdna_coding_start: Some(if strand == fastvep_core::Strand::Forward {
                cds_start
            } else {
                1
            }),
            cdna_coding_end: Some(if strand == fastvep_core::Strand::Forward {
                cds_end
            } else {
                cds_len
            }),
            coding_region_start: Some(cds_start),
            coding_region_end: Some(cds_end),
            spliced_seq: None,
            translateable_seq: None,
            peptide: None,
            canonical: true,
            mane_select: None,
            mane_plus_clinical: None,
            tsl: None,
            appris: None,
            ccds: None,
            protein_id: Some("ENSP_ANCHOR".into()),
            protein_version: None,
            swissprot: vec![],
            trembl: vec![],
            uniparc: vec![],
            refseq_id: None,
            source: None,
            gencode_primary: false,
            flags: vec![],
            codon_table_start_phase: 0,
            initiator_met: false,
            cds_flags_from_sequence: false,
            readthrough: false,
        };

        let genomic_bytes = genomic.into_bytes();
        transcript
            .build_sequences(move |_chrom, start, _end| {
                if start == 1 {
                    Ok(b"N".repeat(50))
                } else {
                    Ok(genomic_bytes.clone())
                }
            })
            .expect("build_sequences should succeed for a well-formed test transcript");
        transcript
    }

    /// Annotate one VCF record against one transcript and return its first
    /// transcript consequence.
    fn annotate_one(
        transcript: fastvep_genome::Transcript,
        pos: u64,
        r: &str,
        a: &str,
    ) -> serde_json::Value {
        let mut ctx = empty_context();
        ctx.transcript_provider = IndexedTranscriptProvider::new(vec![transcript]);
        let vcf = format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             1\t{pos}\t.\t{r}\t{a}\t.\tPASS\t.\n"
        );
        let results = ctx.annotate_vcf_text_with_acmg(&vcf, None, None).unwrap();
        assert_eq!(results.len(), 1, "expected one annotated record");
        results[0]["transcript_consequences"][0].clone()
    }

    /// Every residue an HGVSp names must actually be that residue in the
    /// peptide. This is the property that a wrong anchor breaks: the letters come
    /// from `Amino_acids` and the numbers from the anchor, so a mismatched pair
    /// yields `p.Ser1092_Phe1094delinsPhe` on a protein whose 1092-1094 is FQP.
    fn assert_hgvsp_agrees_with_peptide(hgvsp: &str, peptide: &str) {
        let three_to_one = |aa3: &str| -> Option<char> {
            const TABLE: &[(&str, char)] = &[
                ("Ala", 'A'),
                ("Arg", 'R'),
                ("Asn", 'N'),
                ("Asp", 'D'),
                ("Cys", 'C'),
                ("Gln", 'Q'),
                ("Glu", 'E'),
                ("Gly", 'G'),
                ("His", 'H'),
                ("Ile", 'I'),
                ("Leu", 'L'),
                ("Lys", 'K'),
                ("Met", 'M'),
                ("Phe", 'F'),
                ("Pro", 'P'),
                ("Ser", 'S'),
                ("Thr", 'T'),
                ("Trp", 'W'),
                ("Tyr", 'Y'),
                ("Val", 'V'),
                ("Sec", 'U'),
                ("Ter", '*'),
            ];
            TABLE.iter().find(|(k, _)| *k == aa3).map(|(_, v)| *v)
        };
        let body = hgvsp.split(":p.").nth(1).unwrap_or(hgvsp);
        // Only the positions left of `delins`/`ins` name reference residues; the
        // replacement residues after it are not in the reference peptide.
        let named = body.split("ins").next().unwrap_or(body);
        let mut checked = 0;
        let bytes = named.as_bytes();
        let mut i = 0;
        while i + 3 <= bytes.len() {
            let Some(one) = three_to_one(&named[i..i + 3]) else {
                i += 1;
                continue;
            };
            let digits: String = named[i + 3..]
                .chars()
                .take_while(|c| c.is_ascii_digit())
                .collect();
            if digits.is_empty() {
                i += 1;
                continue;
            }
            let pos: usize = digits.parse().unwrap();
            let actual = peptide.chars().nth(pos - 1);
            assert_eq!(
                actual,
                Some(one),
                "{hgvsp} names {} at residue {pos}, but the peptide has {:?} there ({peptide})",
                &named[i..i + 3],
                actual
            );
            checked += 1;
            i += 3 + digits.len();
        }
        assert!(checked > 0, "no residue positions found in {hgvsp}");
    }

    #[test]
    fn a_substitution_at_a_selenocysteine_codon_is_a_missense_not_a_stop_change() {
        // Ensembl annotates selenoprotein CDSs straight through their in-frame
        // UGA, which encodes selenocysteine. Translating that codon as a
        // terminator made the protein look like it ended there - SELENOW is 87
        // residues with its UGA at 13 - and made a substitution at the codon
        // look like a change to a stop rather than the missense it is.
        //
        // CDS ATG TGG TGA CGG TAA on the forward strand: M W U R *, with the
        // UGA at residue 3 and the real terminator at 5.
        use fastvep_core::Strand;
        let tr = cds_transcript(Strand::Forward, "ATGTGGTGACGGTAA");
        assert_eq!(
            tr.peptide.as_deref(),
            Some("MWUR*"),
            "the annotated CDS runs past the UGA, so residue 3 is selenocysteine"
        );

        // TGA -> TGC at the third base: Sec becomes Cys.
        let tc = annotate_one(tr, 59, "A", "C");
        let terms: Vec<&str> = tc["consequence_terms"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|t| t.as_str())
            .collect();
        assert!(
            terms.contains(&"missense_variant"),
            "changing selenocysteine to cysteine is a missense, got {terms:?}"
        );
        assert!(
            !terms.iter().any(|t| t.contains("stop")),
            "must not be reported as any kind of stop change, got {terms:?}"
        );
        assert_eq!(tc["amino_acids"], serde_json::json!("U/C"));
        assert_eq!(
            tc["hgvsp"],
            serde_json::json!("ENSP_ANCHOR:p.Sec3Cys"),
            "selenocysteine renders as Sec, not as the \"???\" an unknown letter would give: {tc:?}"
        );
    }

    #[test]
    fn a_transcript_whose_cds_does_not_end_in_a_terminator_keeps_its_internal_stop() {
        // The guard that keeps readthrough from rewriting genuinely broken
        // annotations: without a terminator at the annotated end there is no
        // corroboration that the frame is right, so an internal UGA could as
        // easily be a CDS annotated in the wrong frame.
        use fastvep_core::Strand;
        let tr = cds_transcript(Strand::Forward, "ATGTGGTGACGGCGG");
        assert_eq!(
            tr.peptide.as_deref(),
            Some("MW*RR"),
            "no terminator at the end means the internal stop is left alone"
        );
    }

    #[test]
    fn hgvsp_inframe_insertion_is_normalised_on_the_reverse_strand_too() {
        // Asked for in the #86 review and not in the merged branch. The forward
        // case is covered below; a reverse-strand transcript exercises the
        // coordinate flip, where `protein_start` is derived from the genomic left
        // edge and so runs against the direction the transcript reads.
        //
        // CDS ATG TGG CGG TAA sits at genomic 51-62, so CDS base i is at genomic
        // 63 - i. Duplicating Arg3 means inserting after CDS 9 (genomic 54),
        // i.e. between genomic 53 and 54, with the bases complemented.
        use fastvep_core::Strand;
        let tr = cds_transcript(Strand::Reverse, "ATGTGGCGGTAA");
        assert_eq!(
            tr.peptide.as_deref(),
            Some("MWR*"),
            "test transcript premise"
        );

        let tc = annotate_one(tr, 53, "A", "ACCG");
        assert!(
            tc["consequence_terms"]
                .as_array()
                .unwrap()
                .iter()
                .any(|t| t.as_str() == Some("inframe_insertion")),
            "premise: should be an in-frame insertion, got {:?}",
            tc["consequence_terms"]
        );
        // See the note in the two-codon test: a codon-aligned insertion has no
        // reference codon, so the reference side is `-`.
        assert_eq!(tc["amino_acids"], serde_json::json!("-/R"));
        assert_eq!(
            tc["hgvsp"],
            serde_json::json!("ENSP_ANCHOR:p.Arg3dup"),
            "reverse-strand insertion repeating the residue it follows is a dup: {tc:?}"
        );
        assert_hgvsp_agrees_with_peptide(tc["hgvsp"].as_str().unwrap(), "MWR*");
    }

    #[test]
    fn hgvsp_inframe_insertion_of_two_codons_is_a_two_residue_dup() {
        // The second case asked for in the #86 review. A duplication spanning
        // more than one residue has to render as a range, `p.Arg3_Lys4dup`, not
        // as two separate events and not as an unshifted delins.
        //
        // CDS ATG TGG CGG AAG GAA TAA; inserting CGGAAG after CDS 12 repeats
        // Arg3-Lys4. The trailing Glu keeps the insertion off the terminator,
        // which is a separate unnormalised case (see the test below).
        use fastvep_core::Strand;
        let tr = cds_transcript(Strand::Forward, "ATGTGGCGGAAGGAATAA");
        assert_eq!(
            tr.peptide.as_deref(),
            Some("MWRKE*"),
            "test transcript premise"
        );

        let tc = annotate_one(tr, 62, "G", "GCGGAAG");
        // `-/RK`, not `E/RKE`: an insertion that falls exactly on a codon
        // boundary replaces no codon, so Ensembl's window is empty on the
        // reference side and holds only the inserted codons on the alternate.
        // This used to read `E/RKE`, which repeats the flanking residue on both
        // sides of a change that does not touch it.
        assert_eq!(tc["amino_acids"], serde_json::json!("-/RK"));
        assert_eq!(
            tc["hgvsp"],
            serde_json::json!("ENSP_ANCHOR:p.Arg3_Lys4dup"),
            "two-codon duplication should render as a residue range: {tc:?}"
        );
        assert_hgvsp_agrees_with_peptide(tc["hgvsp"].as_str().unwrap(), "MWRKE*");
    }

    #[test]
    fn hgvsp_names_real_residues_for_a_reverse_strand_shrinking_change() {
        // The bug behind #91. For a shrinking in-frame change the predictor's
        // `protein_start` is the genomic left edge, which on the reverse strand
        // is the *end* of the affected residue range. HGVSp took its residue
        // letters from `Amino_acids` and its numbers from that anchor, so it
        // emitted positions the protein does not have: on real ClinVar data,
        // `p.Ser1092_Phe1094delinsPhe` for a protein whose 1092-1094 is FQP,
        // with the SSF at 1090-1092. 17,654 of 80,679 in-frame indel
        // descriptions were affected.
        //
        // CDS ATG TGG TTT TTC AAG TAA = M W F F K * at genomic 51-68. Deleting
        // genomic 58-60 removes CDS 9-11, taking the FF pair to a single F, and
        // the anchor arrives as residue 4 - the end of the 3-4 range.
        use fastvep_core::Strand;
        let tr = cds_transcript(Strand::Reverse, "ATGTGGTTTTTCAAGTAA");
        assert_eq!(
            tr.peptide.as_deref(),
            Some("MWFFK*"),
            "test transcript premise"
        );

        let tc = annotate_one(tr, 57, "GAAA", "G");
        assert!(
            tc["consequence_terms"]
                .as_array()
                .unwrap()
                .iter()
                .any(|t| t.as_str() == Some("inframe_deletion")),
            "premise: should be an in-frame deletion, got {:?}",
            tc["consequence_terms"]
        );
        assert_eq!(tc["amino_acids"], serde_json::json!("FF/F"));

        // Before the fix: `p.Phe4_Phe5delinsPhe`, which calls residue 5 Phe when
        // the peptide has Lys there. The 3'-rule puts the deletion at the
        // C-terminal F of the pair, so residue 4.
        assert_eq!(
            tc["hgvsp"],
            serde_json::json!("ENSP_ANCHOR:p.Phe4del"),
            "shrinking reverse-strand change should name the residues it deletes: {tc:?}"
        );
        assert_hgvsp_agrees_with_peptide(tc["hgvsp"].as_str().unwrap(), "MWFFK*");
    }

    #[test]
    fn hgvsp_reads_a_periodic_reference_from_the_end_the_strand_determines() {
        // The residue #93 left behind, filed as #96. Trying the other end of the
        // span rescued the cases where the first end is not a match at all; where
        // the reference is periodic *both* ends match, and taking whichever came
        // first took the wrong one. The strand says which end applies, so it now
        // decides instead of the iteration order.
        //
        // CDS ATG GAA GGT GAA GGT GAA GCT TAA = M E G E G E A * at genomic 51-74,
        // so CDS base i sits at genomic 75 - i. `EGE` therefore sits at residues
        // 2-4 and again at 4-6. Deleting CDS 4-12 (genomic 63-71) removes
        // residues 2-4 and the anchor arrives as residue 4, the end of the range.
        use fastvep_core::Strand;
        let tr = cds_transcript(Strand::Reverse, "ATGGAAGGTGAAGGTGAAGCTTAA");
        assert_eq!(
            tr.peptide.as_deref(),
            Some("MEGEGEA*"),
            "test transcript premise"
        );

        let tc = annotate_one(tr, 62, "CTTCACCTTC", "C");
        assert!(
            tc["consequence_terms"]
                .as_array()
                .unwrap()
                .iter()
                .any(|t| t.as_str() == Some("inframe_deletion")),
            "premise: should be an in-frame deletion, got {:?}",
            tc["consequence_terms"]
        );
        assert_eq!(tc["amino_acids"], serde_json::json!("EGE/-"));
        assert_eq!(tc["protein_start"], serde_json::json!(2));
        assert_eq!(tc["protein_end"], serde_json::json!(4));

        // Before the fix: `p.Glu4_Glu6del`. Both descriptions are well-formed and
        // name real Glu residues, which is what makes this one dangerous - only
        // one of them describes this variant. Deleting 2-4 leaves MGEA; deleting
        // 4-6 leaves MEGA, so no later 3'-shift can reconcile them.
        assert_eq!(
            tc["hgvsp"],
            serde_json::json!("ENSP_ANCHOR:p.Glu2_Glu4del"),
            "periodic reference resolved to the wrong end of the span: {tc:?}"
        );
        assert_hgvsp_agrees_with_peptide(tc["hgvsp"].as_str().unwrap(), "MEGEGEA*");
    }

    #[test]
    fn hgvsp_reads_the_same_periodic_reference_from_the_start_on_the_forward_strand() {
        // The mirror: same peptide, same deleted residues, transcript running the
        // other way. Here `protein_start` already *is* the first affected residue,
        // so ordering the candidates by strand has to leave this untouched -
        // otherwise the fix for #96 would trade one wrong end for the other.
        //
        // Genomic 54-62 is CDS 4-12 on this strand, anchored at 53.
        use fastvep_core::Strand;
        let tr = cds_transcript(Strand::Forward, "ATGGAAGGTGAAGGTGAAGCTTAA");
        assert_eq!(
            tr.peptide.as_deref(),
            Some("MEGEGEA*"),
            "test transcript premise"
        );

        let tc = annotate_one(tr, 53, "GGAAGGTGAA", "G");
        assert_eq!(tc["amino_acids"], serde_json::json!("EGE/-"));
        assert_eq!(
            tc["hgvsp"],
            serde_json::json!("ENSP_ANCHOR:p.Glu2_Glu4del"),
            "forward-strand reading changed: {tc:?}"
        );
        assert_hgvsp_agrees_with_peptide(tc["hgvsp"].as_str().unwrap(), "MEGEGEA*");
    }

    #[test]
    fn hgvsp_inframe_insertion_is_normalised_not_a_substitution() {
        // Regression for issue #81: the HGVSp routing tested only
        // `aa.1 == "-" || InframeDeletion`, which no in-frame *insertion*
        // satisfies, so insertions fell through to `hgvsp()`. That compares
        // one byte per side, so `R/RR` looked unchanged and produced
        // `p.Arg3=` -- a synonymous call for a variant that lengthens the
        // protein by a residue. Unlike the malformed `p.Xaa123???` that #58
        // fixed, a well-formed `=` or missense is indistinguishable from a
        // genuine call downstream, which is what makes it dangerous.
        //
        // `CGG` inserted after the Trp codon repeats the Arg that follows it,
        // so the HGVS 3'-rule shifts the insertion one residue right and
        // writes the repeat as a duplication. This is the value Ensembl VEP
        // reports, and it exercises both halves of the guard: an insertion
        // never renders as a substitution, and the description it does render
        // is normalised rather than a literal `delinsArgArg`.
        use fastvep_genome::{Exon, Gene, Transcript, Translation};

        // Single-CDS-exon transcript on chr1 behind a 50 bp 5' UTR.
        // CDS (genomic 51-62) is ATG TGG CGG TAA = Met Trp Arg Ter.
        let mut transcript = Transcript {
            stable_id: "ENST_INS_TEST".into(),
            version: None,
            gene: Gene {
                stable_id: "ENSG_INS_TEST".into(),
                symbol: Some("INS-TEST".into()),
                symbol_source: None,
                hgnc_id: None,
                biotype: "protein_coding".into(),
                chromosome: "1".into(),
                start: 1,
                end: 62,
                strand: fastvep_core::Strand::Forward,
            },
            biotype: "protein_coding".into(),
            chromosome: "1".into(),
            start: 1,
            end: 62,
            strand: fastvep_core::Strand::Forward,
            exons: vec![
                Exon {
                    stable_id: "ENSE_INS_TEST_1".into(),
                    start: 1,
                    end: 50,
                    strand: fastvep_core::Strand::Forward,
                    phase: -1,
                    end_phase: 0,
                    rank: 1,
                },
                Exon {
                    stable_id: "ENSE_INS_TEST_2".into(),
                    start: 51,
                    end: 62,
                    strand: fastvep_core::Strand::Forward,
                    phase: 0,
                    end_phase: -1,
                    rank: 2,
                },
            ],
            translation: Some(Translation {
                stable_id: "ENSP_INS_TEST".into(),
                genomic_start: 51,
                genomic_end: 62,
                start_exon_rank: 2,
                start_exon_offset: 0,
                end_exon_rank: 2,
                end_exon_offset: 11,
            }),
            cdna_coding_start: Some(51),
            cdna_coding_end: Some(62),
            coding_region_start: Some(51),
            coding_region_end: Some(62),
            spliced_seq: None,
            translateable_seq: None,
            peptide: None,
            canonical: true,
            mane_select: None,
            mane_plus_clinical: None,
            tsl: None,
            appris: None,
            ccds: None,
            protein_id: Some("ENSP_INS_TEST".into()),
            protein_version: None,
            swissprot: vec![],
            trembl: vec![],
            uniparc: vec![],
            refseq_id: None,
            source: None,
            gencode_primary: false,
            flags: vec![],
            codon_table_start_phase: 0,
            initiator_met: false,
            cds_flags_from_sequence: false,
            readthrough: false,
        };

        transcript
            .build_sequences(|_chrom, start, _end| {
                if start == 1 {
                    Ok(b"N".repeat(50))
                } else {
                    Ok(b"ATGTGGCGGTAA".to_vec())
                }
            })
            .expect("build_sequences should succeed for a well-formed test transcript");

        let mut ctx = empty_context();
        ctx.transcript_provider = IndexedTranscriptProvider::new(vec![transcript]);
        // The 3'-rule needs the reference: Ensembl moves the insertion over the genome before it
        // describes the protein, and it is that move, three bases on to the stop codon, that
        // makes this a duplication of the last residue and not an insertion before it.
        let genome = format!(">1\n{}ATGTGGCGGTAA\n", "N".repeat(50));
        ctx.seq_provider = Some(Box::new(FastaSequenceProvider::new(
            fastvep_cache::fasta::FastaReader::from_reader(genome.as_bytes()).unwrap(),
        )));

        // Insert CGG after the Trp codon (genomic 54-56), anchored at 56:
        // Met Trp Arg Ter -> Met Trp Arg Arg Ter, an in-frame duplication
        // of Arg3.
        let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   1\t56\t.\tG\tGCGG\t.\tPASS\t.\n";

        let results = ctx.annotate_vcf_text_with_acmg(vcf, None, None).unwrap();
        assert_eq!(results.len(), 1);
        let tc = &results[0]["transcript_consequences"][0];

        // Guard the premise: if this stops being classified as an in-frame
        // insertion the assertion below would pass for the wrong reason.
        let terms = tc["consequence_terms"]
            .as_array()
            .expect("consequence_terms should be present");
        assert!(
            terms
                .iter()
                .any(|t| t.as_str() == Some("inframe_insertion")),
            "expected inframe_insertion, got: {:?}",
            terms
        );
        // See the note in `hgvsp_inframe_insertion_of_two_codons_is_a_two_residue_dup`.
        assert_eq!(tc["amino_acids"], serde_json::json!("-/R"));

        assert_eq!(
            tc["hgvsp"],
            serde_json::json!("ENSP_INS_TEST:p.Arg3dup"),
            "in-frame insertion must render as a normalised duplication, not a \
             substitution and not an unshifted delins: {:?}",
            tc
        );
    }

    /// A minus-strand transcript reads a VCF allele reverse-complemented, not
    /// complemented base-by-base. The two agree for a single base, which is why
    /// complementing in place survived until a multi-base alternate reached
    /// HGVS: `ACG` was written `TGC` instead of `CGT`.
    #[test]
    fn an_allele_in_transcript_orientation_is_reversed_as_well_as_complemented() {
        assert_eq!(
            reverse_complement_allele(&Allele::Sequence(b"ACG".to_vec())),
            Allele::Sequence(b"CGT".to_vec())
        );
        // A palindrome would not have caught the bug, and neither would an SNV.
        assert_eq!(
            reverse_complement_allele(&Allele::Sequence(b"A".to_vec())),
            Allele::Sequence(b"T".to_vec())
        );
        // Applying it twice is the identity, on any sequence.
        let original = Allele::Sequence(b"ACGGTTA".to_vec());
        assert_eq!(
            reverse_complement_allele(&reverse_complement_allele(&original)),
            original
        );
        // The placeholder alleles carry no sequence to orient.
        assert_eq!(
            reverse_complement_allele(&Allele::Deletion),
            Allele::Deletion
        );
        assert_eq!(reverse_complement_allele(&Allele::Missing), Allele::Missing);
    }

    #[test]
    fn test_a_source_answered_twice_is_reported_once_with_the_site_that_sorts_first() {
        let duplicates = SaDuplicateAnswers::default();
        assert!(
            duplicates.report_lines().is_empty(),
            "nothing recorded, nothing said"
        );
        duplicates.record("gnomad", "1", 12_345);
        duplicates.record("gnomad", "2", 99);
        duplicates.record("clinvar", "3", 7);
        let lines = duplicates.report_lines();
        assert_eq!(lines.len(), 2, "one line per source: {lines:?}");
        // Sorted by source, so the output does not depend on which thread got there first.
        assert!(lines[0].contains("`clinvar`"), "{}", lines[0]);
        assert!(lines[1].contains("`gnomad`"), "{}", lines[1]);
        assert!(
            lines[1].starts_with("warning: 2 allele lookup(s)"),
            "{}",
            lines[1]
        );
        assert!(lines[1].contains("by position, at 1:12345"), "{}", lines[1]);
        // The site named is the one that sorts first and not the first to arrive, so that
        // the line does not depend on which thread got there first.
        let reversed = SaDuplicateAnswers::default();
        reversed.record("gnomad", "2", 99);
        reversed.record("gnomad", "1", 12_345);
        assert_eq!(reversed.report_lines(), vec![lines[1].clone()]);
        // gnomAD's line says what reads it and what to do instead.
        assert!(lines[1].contains("BA1, BS1, BS2 and PM2"), "{}", lines[1]);
        assert!(lines[1].contains("joint release"), "{}", lines[1]);
        assert!(!lines[0].contains("joint release"), "{}", lines[0]);
    }
}
