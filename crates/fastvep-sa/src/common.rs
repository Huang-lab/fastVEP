//! Constants and common types for the fastSA binary annotation format.

use std::path::{Path, PathBuf};

/// Magic bytes for position/allele-level annotation files (.osa).
pub const OSA_MAGIC: &[u8; 8] = b"FSTSA_01";

/// Magic bytes for interval-level annotation files (.osi).
pub const OSI_MAGIC: &[u8; 8] = b"FSTSI_01";

/// Magic bytes for gene-level annotation files (.oga).
pub const OGA_MAGIC: &[u8; 8] = b"FSTGA_01";

/// Current schema version. Bump when the binary format changes.
pub const SCHEMA_VERSION: u16 = 1;

/// Default block size for compression (8 MiB).
pub const DEFAULT_BLOCK_SIZE: usize = 8 * 1024 * 1024;

/// Per-cache byte budget for the shared, process-wide decompressed-data caches
/// used by the `.osa` (block) and `.osa2` (chunk) readers.
///
/// **Why it scales with threads (issue #75):** the annotate pipeline decodes
/// each batch of variants with `par_iter`, so up to `num_threads` distinct
/// decompressed units (blocks / chunks) of a single dense, whole-genome source
/// are in flight at once — one per worker walking its own coordinate-sorted
/// sub-range. A cache smaller than that working set makes the workers evict one
/// another's in-flight unit and re-decompress the same 8 MiB payloads over and
/// over (measured at ~10× the distinct units actually touched; single-threaded
/// runs never thrash). Sizing to ~3 units per worker keeps every worker's unit
/// resident, collapsing re-decompression back to ~1 per unit.
///
/// Each reader family keeps ONE shared, globally-LRU cache of this size (not a
/// cache per reader), so a stack of per-chromosome shards can't multiply memory
/// by shard count: whichever shards are hot for the current chromosome share
/// the budget and finished shards' units are the first evicted. Total resident
/// SA cache memory is therefore ≈ `2 × SA_CACHE_BUDGET_BYTES` worst case (block
/// + chunk cache), independent of how many `.osa`/`.osa2` files are open.
///
/// Overridable with `FASTVEP_SA_CACHE_BYTES` (bytes); the legacy
/// `FASTVEP_SA_CACHE_BYTES_PER_READER` name is still honored as an alias so
/// existing deployment scripts keep working. The override is taken **verbatim**;
/// only the thread-scaled default is clamped to
/// `[SA_CACHE_MIN_BYTES, SA_CACHE_MAX_BYTES]`.
///
/// That asymmetry is deliberate. The bounds exist to keep the *default* sane on
/// machines this code knows nothing about; an operator who names a number knows
/// their machine better than the bounds do, and both directions are real: a
/// large-memory host wanting more than the 384 MiB ceiling so a genome-wide
/// dense source stops re-decompressing, and a small container wanting less than
/// the 32 MiB floor. Clamping either would turn the override into a silent
/// no-op, which is the one behaviour an operator cannot debug from the outside -
/// the cache reports no size anywhere. A zero or unparseable value is the one
/// case that falls back to the default, since it names no budget at all.
pub const SA_CACHE_MIN_BYTES: usize = 32 * 1024 * 1024; // 4 × 8 MiB — historical floor
pub const SA_CACHE_MAX_BYTES: usize = 384 * 1024 * 1024; // 48 × 8 MiB — per-cache ceiling
const SA_CACHE_BYTES_PER_THREAD: usize = 3 * DEFAULT_BLOCK_SIZE; // ~3 blocks/worker

/// Compute the shared SA cache byte budget for this process. See
/// [`SA_CACHE_MIN_BYTES`] for the rationale.
pub fn sa_cache_budget_bytes() -> usize {
    if let Some(v) = std::env::var("FASTVEP_SA_CACHE_BYTES")
        .or_else(|_| std::env::var("FASTVEP_SA_CACHE_BYTES_PER_READER"))
        .ok()
        .and_then(|s| s.parse::<usize>().ok())
        .filter(|&v| v > 0)
    {
        return v;
    }
    let threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    (threads * SA_CACHE_BYTES_PER_THREAD).clamp(SA_CACHE_MIN_BYTES, SA_CACHE_MAX_BYTES)
}

/// Default zstd compression level (3 is a good speed/ratio tradeoff).
pub const ZSTD_LEVEL: i32 = 3;

/// Hard cap on a single bincode-serialized index payload (4 GiB). Used by
/// `.osa.idx`, `.osi`, and `.oga` readers to refuse malformed/malicious files
/// that claim absurd payload sizes, before allocating a buffer.
///
/// Stored as `u64` so the literal compiles on 32-bit targets (where
/// `usize` is 32 bits and cannot hold `2^32`). Readers must additionally
/// verify the value fits in `usize` before allocating.
pub const MAX_INDEX_PAYLOAD: u64 = 4 * 1024 * 1024 * 1024;

/// A single annotation record ready for writing.
#[derive(Debug, Clone)]
pub struct AnnotationRecord {
    /// Chromosome index (numeric, mapped externally).
    pub chrom_idx: u16,
    /// 1-based genomic position.
    pub position: u32,
    /// Reference allele (empty string for positional annotations).
    pub ref_allele: String,
    /// Alternate allele (empty string for positional annotations).
    pub alt_allele: String,
    /// Pre-serialized JSON annotation string.
    pub json: String,
}

/// Put records in the order that a writer takes them in: by contig and position, and those of one
/// place as they were.
pub(crate) fn sort_by_place(records: &mut [AnnotationRecord]) {
    records.sort_by_key(|record| (record.chrom_idx, record.position));
}

/// A single interval annotation record.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct IntervalRecord {
    /// Chromosome name.
    pub chrom: String,
    /// 1-based start position (inclusive).
    pub start: u32,
    /// 1-based end position (inclusive).
    pub end: u32,
    /// Pre-serialized JSON annotation string.
    pub json: String,
}

/// Equivalent on-disk names for a chromosome (chr↔bare, mitochondrial forms).
///
/// Re-exported from `fastvep-core` so SA readers and the cache builder share a
/// single implementation. See [`fastvep_core::chrom::chrom_aliases`].
pub use fastvep_core::chrom_aliases;

/// The file of the database that is called `base`, which can end in the extension of one already.
///
/// This is not `Path::with_extension`, for which an extension is what comes after the last dot. A
/// release has files like `gnomad.genomes.v4.1.sites.chr1`, and without that part the database of one
/// chromosome was written over the one of another.
pub fn database_path(base: &Path, extension: &str) -> PathBuf {
    let of_a_database = ["osa", "osa2", "osi", "oga"].map(std::ffi::OsStr::new);
    let name = match base.extension() {
        Some(extension) if of_a_database.contains(&extension) => base.file_stem(),
        _ => base.file_name(),
    };
    let Some(name) = name else {
        return base.to_path_buf(); // a directory (`..`), which cannot be written to
    };
    let mut name = name.to_os_string();
    name.push(".");
    name.push(extension);
    base.with_file_name(name)
}

/// A contig name as a source's builder keys it: with the `chr` prefix, whatever the source wrote.
///
/// dbSNP's builder has a rule of its own (it leaves RefSeq accessions alone, issue #51), so its
/// parser keeps its own function.
pub fn normalize_chrom(chrom: &str) -> String {
    if chrom.starts_with("chr") {
        chrom.to_string()
    } else {
        format!("chr{}", chrom)
    }
}

/// A single gene annotation record.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct GeneRecord {
    /// Gene symbol (e.g., "BRCA1").
    pub gene_symbol: String,
    /// Pre-serialized JSON annotation string.
    pub json: String,
}

/// Escape a string for embedding in a hand-built JSON string value.
///
/// Source parsers build their `.osa`/`.oga` JSON payloads by hand (not via
/// `serde_json`) for speed, so any field taken from an upstream file
/// (gene names, disease descriptions, COSMIC/ClinVar free-text fields,
/// etc.) must run through this before being interpolated into a `"..."`
/// value — otherwise a raw `"`, `\`, or control character in the source
/// data produces invalid JSON that silently corrupts that record for
/// every downstream `serde_json::from_str` consumer.
pub fn escape_json(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            // JSON requires every C0 control character (U+0000..=U+001F) to
            // be escaped; the common ones have short forms above, the rest
            // (backspace, form feed, vertical tab, NUL, etc.) must go out as
            // \u00XX or the record is invalid JSON.
            c if (c as u32) < 0x20 => {
                out.push_str(&format!("\\u{:04x}", c as u32));
            }
            c => out.push(c),
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_database_has_the_whole_name_it_was_given() {
        for (base, path) in [
            ("sa/gnomad.v4.1.chr1", "sa/gnomad.v4.1.chr1.osa2"),
            ("clinvar", "clinvar.osa2"),
            // the name of a database already, of this kind or of another
            ("sa/gnomad.v4.1.osa2", "sa/gnomad.v4.1.osa2"),
            ("sa/gnomad.v4.1.osa", "sa/gnomad.v4.1.osa2"),
            // a directory: a file without a name of its own would be a hidden one
            ("sa/", "sa.osa2"),
            ("..", ".."),
        ] {
            assert_eq!(database_path(Path::new(base), "osa2"), Path::new(path));
        }
        let index = database_path(Path::new("gnomad.v4.1"), "osa.idx");
        assert_eq!(index, Path::new("gnomad.v4.1.osa.idx"));
    }

    // Single test for the (process-global) env-driven cache sizing so the
    // env-var mutations can't race one another; it only calls the pure sizing
    // function and never touches a cache, so it can't perturb other tests.
    #[test]
    fn sa_cache_budget_sizing() {
        for k in [
            "FASTVEP_SA_CACHE_BYTES",
            "FASTVEP_SA_CACHE_BYTES_PER_READER",
        ] {
            std::env::remove_var(k);
        }

        let budget = sa_cache_budget_bytes();
        let threads = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1);
        let expected =
            (threads * SA_CACHE_BYTES_PER_THREAD).clamp(SA_CACHE_MIN_BYTES, SA_CACHE_MAX_BYTES);
        assert_eq!(budget, expected, "default must scale with threads, clamped");
        assert!((SA_CACHE_MIN_BYTES..=SA_CACHE_MAX_BYTES).contains(&budget));

        std::env::set_var("FASTVEP_SA_CACHE_BYTES", "99000000");
        assert_eq!(sa_cache_budget_bytes(), 99000000);
        std::env::remove_var("FASTVEP_SA_CACHE_BYTES");

        std::env::set_var("FASTVEP_SA_CACHE_BYTES_PER_READER", "12345678");
        assert_eq!(sa_cache_budget_bytes(), 12345678);

        std::env::set_var("FASTVEP_SA_CACHE_BYTES_PER_READER", "0");
        assert_eq!(sa_cache_budget_bytes(), expected);
        std::env::remove_var("FASTVEP_SA_CACHE_BYTES_PER_READER");

        // An override is honored verbatim on BOTH sides of the bounds that the
        // default is clamped to. Only asserting a value inside them - which is
        // what "99000000" and "12345678" happen to be on one side each - cannot
        // tell "the override wins" from "the override is clamped", and the two
        // differ exactly where an operator reaches for the variable: a host with
        // memory to spare, or a container with none.
        std::env::set_var(
            "FASTVEP_SA_CACHE_BYTES",
            (SA_CACHE_MAX_BYTES * 4).to_string(),
        );
        assert_eq!(
            sa_cache_budget_bytes(),
            SA_CACHE_MAX_BYTES * 4,
            "an override above the ceiling must not be clamped down to it"
        );

        std::env::set_var("FASTVEP_SA_CACHE_BYTES", "1048576");
        assert_eq!(
            sa_cache_budget_bytes(),
            1_048_576,
            "an override below the floor must not be clamped up to it"
        );
        std::env::remove_var("FASTVEP_SA_CACHE_BYTES");
    }

    #[test]
    fn escape_json_produces_valid_json_for_quotes_backslashes_and_controls() {
        // A field carrying a quote, a backslash, and assorted control
        // characters (including ones without a short escape form: backspace,
        // form feed, vertical tab, NUL) must still round-trip as valid JSON.
        let raw = "a\"b\\c\n\r\t\x08\x0c\x0b\x00d";
        let json = format!(r#"{{"v":"{}"}}"#, escape_json(raw));
        let parsed: serde_json::Value =
            serde_json::from_str(&json).expect("escaped string must produce valid JSON");
        assert_eq!(
            parsed["v"], raw,
            "value must survive an escape/parse round-trip unchanged"
        );
    }
}
