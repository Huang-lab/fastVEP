//! Supplementary annotation provider traits and types.
//!
//! These traits define the interface for plugging external annotation sources
//! (ClinVar, gnomAD, dbSNP, conservation scores, etc.) into the fastVEP pipeline.
//!
//! What a gene-level source says of a gene is a [`fastvep_core::GeneAnnotation`].

use anyhow::Result;

/// The value returned by an annotation provider for a single query.
#[derive(Debug, Clone)]
pub enum AnnotationValue {
    /// A JSON string representing one or more allele-specific annotations.
    Json(String),
    /// A positional annotation (same value regardless of allele, e.g., PhyloP score).
    Positional(String),
    /// Interval-based annotations (e.g., overlapping SV regions).
    Interval(Vec<String>),
}

/// Metadata about a supplementary annotation data source.
#[derive(Debug, Clone)]
pub struct SaMetadata {
    /// Human-readable name of the data source (e.g., "ClinVar").
    pub name: String,
    /// Version string (e.g., "2024-12-01").
    pub version: String,
    /// Release date or description.
    pub description: String,
    /// Genome assembly this data source is built for (e.g., "GRCh38").
    pub assembly: String,
    /// The JSON key used in output (e.g., "clinvar", "gnomad").
    pub json_key: String,
    /// Whether annotations are matched by allele (true) or positional (false).
    pub match_by_allele: bool,
    /// Whether the output is an array of annotations (true) or a single object (false).
    pub is_array: bool,
    /// Whether this is a positional annotation (same for all alleles at a position).
    pub is_positional: bool,
}

/// Which records show that a source looked at a place ([`AnnotationProvider::surveyed`]).
#[derive(Debug, Clone, Copy)]
pub struct Reach {
    /// In how many chromosomes a record has to be called.
    pub called: u64,
    /// How many bases from the place the records on its two sides can be.
    pub flank: u64,
}

/// Trait for providing supplementary annotations at the variant level.
///
/// Implementations must be `Send + Sync` to support parallel annotation via rayon.
/// Each provider handles one data source (e.g., ClinVar, gnomAD, PhyloP).
pub trait AnnotationProvider: Send + Sync {
    /// Short name of this provider (e.g., "ClinVar").
    fn name(&self) -> &str;

    /// The JSON key used in structured output (e.g., "clinvar").
    fn json_key(&self) -> &str;

    /// Metadata about this annotation source.
    fn metadata(&self) -> &SaMetadata;

    /// Whether the database holds no record at all.
    ///
    /// An empty database is a build that found nothing to write (every contig name of the input
    /// unmatched, a truncated download), not a source of annotations. It opens without an error
    /// and answers every query with "no record", which for a frequency source reads as "absent
    /// from the population", so a loader declines to serve one and says so.
    fn is_empty(&self) -> bool {
        false
    }

    /// The chromosomes this database holds a record of, as the database names them, when it can
    /// say; `None` when it cannot, which a caller reads as "may hold any".
    ///
    /// A database built for some chromosomes only (one shard of a per-chromosome build, a
    /// region-restricted build, a chromosome whose download failed and was not noticed) answers
    /// "no record" for every variant of the others, and for a frequency source that reads as
    /// "absent from the population". The classifier asks which chromosomes a source covers so that
    /// it can tell the two apart.
    fn chromosomes(&self) -> Option<Vec<String>> {
        None
    }

    /// Whether this source looked at `start..=end` of `chrom`, as far as its records around it show;
    /// `None` when it cannot say, which a caller reads as "it did".
    ///
    /// A source that holds what was seen says "no record" of a variant that nobody in its cohort
    /// carries, and of every variant in a place that it never sequenced. A caller that reads the
    /// first as evidence asks this before it does.
    fn surveyed(
        &self,
        _chrom: &str,
        _start: u64,
        _end: u64,
        _reach: Reach,
    ) -> Result<Option<bool>> {
        Ok(None)
    }

    /// Look up annotations for a specific variant position and alleles.
    ///
    /// Returns `None` if no annotation exists for this position/allele combination.
    /// For allele-specific sources (`match_by_allele = true`), `ref_allele` and
    /// `alt_allele` are used to match. For positional sources, only `chrom` and `pos`
    /// are used.
    fn annotate_position(
        &self,
        chrom: &str,
        pos: u64,
        ref_allele: &str,
        alt_allele: &str,
    ) -> Result<Option<AnnotationValue>>;

    /// Pre-load data for a batch of positions on a chromosome.
    ///
    /// Called once per (provider, chromosome) before the parallel annotation
    /// phase so the blocks/chunks the batch will touch are decompressed into the
    /// shared cache up front, on one thread, instead of being raced for by the
    /// workers. The default implementation is a no-op; the `.osa` and `.osa2`
    /// readers both override it.
    ///
    /// This is the only bulk entry point. There is deliberately no
    /// `annotate_batch`: the annotate pipeline cannot form a per-chromosome
    /// batch of *lookups* because the allele set for a variant is only known
    /// after consequence prediction, and gnomAD's queries are normalized
    /// per variant against the reference. A batch method existed here for a
    /// while as an unused default-implemented stub whose doc claimed the v2
    /// reader overrode it to "load chunks once and serve multiple queries" -
    /// nothing called it and nothing overrode it. `preload` is what actually
    /// delivers the load-once behaviour.
    fn preload(&self, _chrom: &str, _positions: &[u64]) -> Result<()> {
        Ok(())
    }
}

/// Trait for providing gene-level annotations (OMIM, pLI scores, etc.).
///
/// Gene annotations are keyed by gene symbol rather than genomic position.
pub trait GeneAnnotationProvider: Send + Sync {
    /// Short name of this provider (e.g., "OMIM").
    fn name(&self) -> &str;

    /// The JSON key used in structured output (e.g., "omim").
    fn json_key(&self) -> &str;

    /// Look up annotations for a gene by its symbol (e.g., "BRCA1").
    ///
    /// Returns a JSON string if annotations exist, or `None`.
    fn annotate_gene(&self, gene_symbol: &str) -> Result<Option<String>>;
}
