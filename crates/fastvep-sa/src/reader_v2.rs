//! Reader for .osa2 format (ZIP-based chunked annotation files).
//!
//! Implements the `AnnotationProvider` trait with O(log n) lookups via
//! Var32 binary search on sorted genomic chunks.
//!
//! **I/O model (issue #75):** the ZIP central directory is parsed once at
//! `open` and every entry's compressed byte range is recorded up front, so a
//! chunk read is a lock-free `mmap` slice plus an in-thread inflate — no shared
//! `ZipArchive` mutex on the query path. Decompressed chunks live in one cache
//! that every open `.osa2` shares ([`crate::block_cache`]), so a dense
//! whole-genome source queried in parallel neither serializes on a lock nor
//! thrashes a too-small per-reader cache.
//!
//! **Startup cost (issue #78):** `open` reads only the central directory (see
//! [`crate::zipdir`]) - one contiguous region at the end of the file. Each
//! entry's *data* offset lives in its local file header, next to the data
//! itself, so resolving those eagerly meant one random read per entry across
//! the whole file: a 24-shard gnomAD `--sa-dir` spent 25+ minutes on that
//! before the first variant was annotated. They are now resolved lazily, on the
//! first read of each entry, when the page is about to be touched anyway.
//!
//! **Damage (issue #207):** "no record" is an answer, and ACMG's PM2 reads it as
//! evidence that a variant is rare. So a lookup that cannot be answered is an
//! error, never a miss: `open` refuses an archive whose directory lacks an entry
//! that every chunk has ([`check_directory`]), and each entry is checked against
//! the size and the CRC-32 in the directory when it is read ([`decode_entry`]).

use crate::block_cache::{next_reader_id, BlockCache, BlockKey};
use crate::chunk::{delta_decode, Chunk, JsonBlobs};
use crate::common::sa_cache_budget_bytes;
use crate::fields::{Field, FieldType};
use crate::kmer16::{LongVariant, OtherVariant};
use crate::survey::{Nearest, Sample};
use crate::var32;
use crate::writer_v2::{read_u32_array, Osa2Metadata};
use anyhow::{Context, Result};
use fastvep_cache::annotation::{AnnotationProvider, AnnotationValue, Reach, SaMetadata};
use fastvep_core::{chrom_alias_map_of, resolve_contig};
use flate2::{Crc, Decompress, FlushDecompress, Status};
use memmap2::Mmap;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, LazyLock, Mutex, OnceLock};

/// Hard cap on a per-chunk zstd-decompressed JSON blob (256 MiB). Defends
/// against zstd bombs in maliciously crafted .osa2 files.
///
/// A legitimate file can reach it too, which is the more likely reason to see
/// it: a chunk holds every record in its genomic width, and a blob-encoded
/// source that scores nearly every base puts hundreds of megabytes of JSON in
/// one megabase. That is a chunk-width problem rather than a bomb, so the error
/// says which of the two it is looking at and what to do about it.
const MAX_JSON_BLOB_DECOMPRESSED: usize = 256 * 1024 * 1024;

/// `JsonBlobs` delimits its rows with `u32` offsets into the decompressed
/// buffer, and this cap is what keeps that in range. Tie the two together here
/// so raising the cap past 4 GiB cannot silently truncate them.
const _: () = assert!(MAX_JSON_BLOB_DECOMPRESSED <= u32::MAX as usize);

/// How many distinct failing chunks a reader remembers. One entry is a key and
/// a shared message, so this is kilobytes; the point of the cap is only that a
/// wholly unreadable archive cannot grow the map without bound.
const MAX_REMEMBERED_CHUNK_FAILURES: usize = 1 << 16;

/// The chunks of every `.osa2` that is open.
static CHUNKS: LazyLock<BlockCache<Chunk>> =
    LazyLock::new(|| BlockCache::new(sa_cache_budget_bytes()));

/// Approximate resident footprint of a decompressed chunk: the parallel u32
/// arrays plus the heap behind any JSON-blob strings.
fn chunk_bytes(c: &Chunk) -> usize {
    let v32 = c.var32s.len() * std::mem::size_of::<u32>();
    let longs = c.longs.len() * std::mem::size_of::<LongVariant>();
    // The non-ACGT bucket carries its allele bytes on the heap, so account for
    // those too rather than just the struct slots.
    let others: usize = c
        .others
        .iter()
        .map(|o| std::mem::size_of::<OtherVariant>() + o.ref_allele.len() + o.alt_allele.len())
        .sum();
    let vals: usize = c
        .values
        .iter()
        .map(|col| col.len() * std::mem::size_of::<u32>())
        .sum();
    let blobs: usize = c.json_blobs.as_ref().map_or(0, JsonBlobs::heap_bytes);
    v32.saturating_add(longs)
        .saturating_add(others)
        .saturating_add(vals)
        .saturating_add(blobs)
}

/// ZIP compression method for a single entry (only the two the writer emits).
#[derive(Clone, Copy, PartialEq, Eq)]
enum EntryMethod {
    Stored,
    Deflated,
}

impl EntryMethod {
    /// Map a raw ZIP method id. Anything else means the `.osa2` was not written
    /// by this crate's writer and we would silently mis-read it.
    fn from_id(id: u16, name: &str) -> Result<Self> {
        match id {
            0 => Ok(EntryMethod::Stored),
            8 => Ok(EntryMethod::Deflated),
            other => anyhow::bail!(
                "Unsupported ZIP compression method {} for entry '{}' in .osa2",
                other,
                name
            ),
        }
    }
}

/// Location of one ZIP entry's compressed data within the mmap, and what it has
/// to be once it is decompressed.
///
/// All but `data_start` come from the central directory at `open`. `data_start`
/// needs the entry's *local* header, which sits next to the data and would be a
/// random read per entry at startup (issue #78), so it is filled in on first
/// read and memoized here.
struct EntryLoc {
    header_start: u64,
    comp_size: u64,
    size: u64,
    crc32: u32,
    method: EntryMethod,
    data_start: OnceLock<u64>,
}

impl EntryLoc {
    /// Where the data of this entry starts. The first call is the one that
    /// touches its local file header, and checks that it is the header of `name`.
    /// Two threads that race on it parse the same header twice and store the same
    /// value.
    fn data_start(&self, mmap: &[u8], header_read_count: &AtomicU64, name: &str) -> Result<u64> {
        if let Some(&start) = self.data_start.get() {
            return Ok(start);
        }
        let start = crate::zipdir::local_data_start(mmap, self.header_start, name)?;
        header_read_count.fetch_add(1, Ordering::Relaxed);
        Ok(*self.data_start.get_or_init(|| start))
    }
}

/// Reader for .osa2 annotation files.
pub struct Osa2Reader {
    /// For the messages of a lookup that fails: a source is a file for each
    /// chromosome, and the one that is damaged is the one to copy again.
    path: PathBuf,
    /// The whole file, memory-mapped. Chunk reads slice directly into this.
    mmap: Mmap,
    /// Entry name → compressed byte range + method, from the central directory.
    entries: HashMap<String, EntryLoc>,
    /// Namespaces this reader's chunks in the shared cache.
    reader_id: u64,
    /// Optional private chunk cache with an explicit budget. `None` in
    /// production (all readers share [`CHUNKS`]); `Some` only via
    /// `open_with_cache_budget`, for benchmarks/tests that pin a budget.
    local_cache: Option<BlockCache<Chunk>>,
    /// Count of chunks built (cache misses) — a thrash diagnostic, exposed via
    /// `chunk_load_count()`.
    chunk_load_count: AtomicU64,
    /// Count of ZIP local file headers parsed - each one is a random read into
    /// a potentially multi-GB file. Startup diagnostic for issue #78.
    header_read_count: AtomicU64,
    metadata: Osa2Metadata,
    sa_metadata: SaMetadata,
    fields: Vec<Field>,
    /// Categorical string lookup tables per field.
    string_tables: Vec<Vec<String>>,
    /// On-disk chromosome name → small dense index, folded into the chunk cache
    /// key so that `chr1`'s chunk 0 and `chr2`'s chunk 0 (same numeric
    /// `chunk_id`) never collide in the shared cache.
    chrom_index: HashMap<String, u32>,
    /// Every accepted spelling of every chromosome in the archive → the
    /// canonical on-disk name (issue #37). Built once at open so `resolve_chrom`
    /// is one hash lookup with no allocation; it previously called
    /// `chrom_aliases`, which allocates a `Vec<String>`, on every query of every
    /// variant.
    chrom_lookup: HashMap<String, String>,
    /// Chunks whose build failed, and why.
    ///
    /// A chunk that cannot be decompressed now cannot be decompressed later
    /// either, but every variant in its genomic width asked again - and each
    /// attempt paid the full decompression before failing. One unreadable
    /// megabase was enough to make a run look hung rather than slow: 200,000
    /// variants over three such chunks did not finish in ten minutes (#101).
    ///
    /// Bounded by `MAX_REMEMBERED_CHUNK_FAILURES`; past that the verdict simply
    /// is not remembered, which is slow but still correct.
    failed_chunks: Mutex<HashMap<BlockKey, Arc<str>>>,
    /// Which of a chunk's `values` is the allele number, in a database that has it as a column.
    allele_number: Option<usize>,
    /// For each chromosome, by its number in `chrom_index`: in how many chromosomes of the cohort a well
    /// covered place is called, or none if the records do not show where the source looked
    /// ([`Sample::well_covered`]), once that was asked.
    well_covered: Vec<OnceLock<Option<u64>>>,
}

/// The column of a gnomAD database that says in how many chromosomes a record was called.
const ALLELE_NUMBER: &str = "allAn";

impl Osa2Reader {
    /// Open an .osa2 file. Chunks are cached in the shared, byte-budgeted cache.
    pub fn open(path: &Path) -> Result<Self> {
        Self::open_inner(path, None)
    }

    /// Open with a private chunk cache of exactly `budget_bytes`, bypassing the
    /// shared cache. For benchmarks/tests that need to pin a budget in
    /// isolation; production uses [`open`](Self::open).
    pub fn open_with_cache_budget(path: &Path, budget_bytes: usize) -> Result<Self> {
        Self::open_inner(path, Some(budget_bytes))
    }

    fn open_inner(path: &Path, local_budget: Option<usize>) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("Opening {}", path.display()))?;
        // SAFETY: the file is opened read-only and the mmap is only read from.
        let mmap = unsafe { Mmap::map(&file)? };
        drop(file);

        // One sequential pass over the central directory (issue #78): record
        // each entry's compressed byte range for the lock-free read path and
        // assign each chromosome directory a dense index. No entry's local
        // header is touched here - see the module docs.
        let central = crate::zipdir::parse_central_directory(&mmap)
            .with_context(|| format!("Reading .osa2 archive index of {}", path.display()))?;

        let mut entries: HashMap<String, EntryLoc> = HashMap::with_capacity(central.len());
        let mut chrom_index: HashMap<String, u32> = HashMap::new();
        for entry in central {
            let method = EntryMethod::from_id(entry.method, &entry.name)?;

            if let Some(rest) = entry.name.strip_prefix("fastsa/") {
                if let Some((chrom, _)) = rest.split_once('/') {
                    if !matches!(chrom, "metadata.json" | "config.json" | "strings") {
                        let next = chrom_index.len() as u32;
                        chrom_index.entry(chrom.to_string()).or_insert(next);
                    }
                }
            }

            let loc = EntryLoc {
                header_start: entry.header_start,
                comp_size: entry.comp_size,
                size: entry.size,
                crc32: entry.crc32,
                method,
                data_start: OnceLock::new(),
            };
            if let Some(other) = entries.insert(entry.name, loc) {
                anyhow::bail!(
                    "the archive's directory is damaged: it gives the entry at {} the name of another",
                    other.header_start
                );
            }
        }

        // The prelude entries are the only ones read at open; each costs the
        // one local-header read that the chunk entries now defer.
        let header_read_count = AtomicU64::new(0);
        let read_prelude = |name: &str| -> Result<Option<Vec<u8>>> {
            read_entry_from(&mmap, &entries, &header_read_count, name)
        };

        let metadata: Osa2Metadata = {
            let buf =
                read_prelude("fastsa/metadata.json")?.context("Missing fastsa/metadata.json")?;
            serde_json::from_slice(&buf)?
        };

        let fields: Vec<Field> = {
            let buf = read_prelude("fastsa/config.json")?.context("Missing fastsa/config.json")?;
            serde_json::from_slice(&buf)?
        };

        check_directory(&mmap, &entries, &fields, &header_read_count)?;

        let mut string_tables: Vec<Vec<String>> = fields.iter().map(|_| Vec::new()).collect();
        for (i, field) in fields.iter().enumerate() {
            if field.ftype == FieldType::Categorical {
                let name = format!("fastsa/strings/{}.txt", field.alias);
                if let Some(buf) = read_prelude(&name)? {
                    let text = String::from_utf8(buf)?;
                    string_tables[i] = text.lines().map(|l| l.to_string()).collect();
                }
            }
        }

        // chunk_bits is used as a shift amount and as the within-chunk position
        // width in Var32 keys: 0 collapses every variant into chunk 0, and
        // values above var32::CHUNK_BITS would be truncated.
        if metadata.chunk_bits == 0 || metadata.chunk_bits > var32::CHUNK_BITS {
            anyhow::bail!(
                "Invalid chunk_bits {} (must be 1..={})",
                metadata.chunk_bits,
                var32::CHUNK_BITS
            );
        }

        let sa_metadata = SaMetadata {
            name: metadata.name.clone(),
            version: metadata.version.clone(),
            description: metadata.description.clone(),
            assembly: metadata.assembly.clone(),
            json_key: metadata.json_key.clone(),
            match_by_allele: metadata.match_by_allele,
            is_array: metadata.is_array,
            is_positional: metadata.is_positional,
        };

        // Invert the alias rules over the archive's contig set once, so the
        // per-query path is a single allocation-free hash lookup.
        let chrom_lookup = chrom_alias_map_of(chrom_index.keys(), &metadata.assembly);

        let allele_number = fields
            .iter()
            .filter(|field| field.ftype != FieldType::JsonBlob)
            .position(|field| field.alias == ALLELE_NUMBER);

        Ok(Self {
            well_covered: chrom_index.iter().map(|_| OnceLock::new()).collect(),
            path: path.to_path_buf(),
            mmap,
            entries,
            reader_id: next_reader_id(),
            local_cache: local_budget.map(BlockCache::new),
            failed_chunks: Mutex::new(HashMap::new()),
            chunk_load_count: AtomicU64::new(0),
            header_read_count,
            metadata,
            sa_metadata,
            fields,
            string_tables,
            chrom_index,
            chrom_lookup,
            allele_number,
        })
    }

    /// Number of chunks built (cache misses) since the reader was opened. Used
    /// by benchmarks/tests to detect chunk-cache thrashing.
    pub fn chunk_load_count(&self) -> u64 {
        self.chunk_load_count.load(Ordering::Relaxed)
    }

    /// Number of distinct chunks this reader has found unreadable. Each is
    /// attempted once and the verdict remembered, so this is also the number of
    /// failed build attempts - a run whose supplementary annotations came back
    /// thin can tell a database problem from a genuine absence of records.
    pub fn chunk_failure_count(&self) -> u64 {
        self.failed_chunks
            .lock()
            .map(|f| f.len() as u64)
            .unwrap_or(0)
    }

    /// Number of ZIP entries in the archive. Startup-cost diagnostic (issue
    /// #78): the open path must stay O(1) random reads in this number.
    pub fn entry_count(&self) -> usize {
        self.entries.len()
    }

    /// Number of ZIP local file headers parsed so far. Each is a random read
    /// into the file, so a large count at open time is the startup stall of
    /// issue #78.
    pub fn header_read_count(&self) -> u64 {
        self.header_read_count.load(Ordering::Relaxed)
    }

    /// The chunk cache this reader writes to: its private one if configured,
    /// otherwise the process-wide shared cache.
    fn cache(&self) -> &BlockCache<Chunk> {
        self.local_cache.as_ref().unwrap_or(&CHUNKS)
    }

    /// Resolve a query chromosome name (`chr1`, `1`, `NC_000001.11`, `chrM`, …) to the
    /// canonical on-disk name present in the archive, or `None` when the archive
    /// has no contig by any accepted spelling of that name.
    ///
    /// Borrows the canonical name out of `chrom_lookup`, so a query costs one
    /// hash lookup and no allocation. Callers must treat `None` as a miss rather
    /// than probing with the raw input: a name the archive does not contain can
    /// only ever produce an empty chunk, and looking it up anyway would pollute
    /// the shared chunk cache with a key that never hits.
    fn resolve_chrom(&self, chrom: &str) -> Option<&str> {
        resolve_contig(&self.chrom_lookup, chrom)
    }

    /// Read and decompress one ZIP entry straight from the mmap, with no lock.
    /// `Ok(None)` means the archive has no such entry; `Err` means that it is
    /// damaged.
    fn read_entry(&self, name: &str) -> Result<Option<Vec<u8>>> {
        read_entry_from(&self.mmap, &self.entries, &self.header_read_count, name)
    }

    /// Build a chunk by reading its files from the mmap. Pure (no cache access)
    /// and lock-free, so many workers can build different chunks concurrently.
    ///
    /// An entry that a chunk may lack is empty when it is absent. One that every
    /// chunk has is an error when it is, as is any entry that cannot be read:
    /// neither is ever turned into a lookup that found nothing.
    fn build_chunk(&self, chrom: &str, chunk_id: u32) -> Result<Chunk> {
        // `chrom` is expected canonical (resolved at the public entry points).
        let prefix = format!("fastsa/{}/{}/", chrom, chunk_id);

        // Var32 keys, which every chunk has, if only an empty array. Absent ⇒ the
        // source has no record in this stretch of the genome (`check_directory`
        // saw to it that a chunk with other entries has them).
        let var32s = match self.read_entry(&format!("{}var32.bin", prefix))? {
            Some(buf) => {
                let mut keys = read_u32_array(&buf)?;
                delta_decode(&mut keys);
                keys
            }
            None => return Ok(Chunk::empty()),
        };

        let longs: Vec<LongVariant> = match self.read_entry(&format!("{}too-long.enc", prefix))? {
            Some(buf) => bincode::deserialize(&buf).map_err(|e| {
                anyhow::anyhow!(
                    "failed to deserialize long-variant block for chunk {}/{}: {}",
                    chrom,
                    chunk_id,
                    e
                )
            })?,
            None => Vec::new(),
        };

        // Variants whose alleles are not 2-bit packable (`N`/IUPAC). Absent from
        // archives written before this bucket existed, and from every chunk that
        // has none — so the common case is a missing-entry check.
        let others: Vec<OtherVariant> = match self.read_entry(&format!("{}other.enc", prefix))? {
            Some(buf) => bincode::deserialize(&buf).map_err(|e| {
                anyhow::anyhow!(
                    "failed to deserialize non-ACGT variant block for chunk {}/{}: {}",
                    chrom,
                    chunk_id,
                    e
                )
            })?,
            None => Vec::new(),
        };

        // Every value array has a slot for each variant of the chunk: the short
        // ones, then the long ones, then the non-ACGT ones, which carry their own
        // slot in `idx`.
        let row_count = var32s.len() + longs.len() + others.len();
        let slots = longs
            .iter()
            .map(|l| l.idx)
            .chain(others.iter().map(|o| o.idx));
        for idx in slots {
            anyhow::ensure!(
                (idx as usize) < row_count,
                "chunk {chrom}/{chunk_id} has {row_count} variants and one that says it is number {idx}"
            );
        }

        // One array per non-JsonBlob field, in field order.
        let mut values = Vec::new();
        for field in &self.fields {
            if field.ftype == FieldType::JsonBlob {
                continue;
            }
            let buf = self
                .read_entry(&format!("{}{}.bin", prefix, field.alias))?
                .with_context(|| format!("chunk {chrom}/{chunk_id} has no '{}'", field.alias))?;
            let column = read_u32_array(&buf)?;
            anyhow::ensure!(
                column.len() == row_count,
                "chunk {chrom}/{chunk_id} has {row_count} variants and {} values of '{}'",
                column.len(),
                field.alias
            );
            values.push(column);
        }

        // JSON blobs, if any (content is zstd-compressed inside the ZIP entry).
        let json_blobs = match self.read_entry(&format!("{}json_blobs.zst", prefix))? {
            Some(buf) => {
                let mut decoder = zstd::stream::Decoder::new(buf.as_slice())?;
                let mut decompressed = Vec::new();
                (&mut decoder)
                    .take(MAX_JSON_BLOB_DECOMPRESSED as u64 + 1)
                    .read_to_end(&mut decompressed)?;
                if decompressed.len() > MAX_JSON_BLOB_DECOMPRESSED {
                    // Name the chunk and the remedy. Every lookup in this
                    // megabase fails while this holds, so a user who only sees
                    // the limit has no way to tell a too-wide chunk from a
                    // corrupt file (#101).
                    let width = 1u64 << self.metadata.chunk_bits;
                    anyhow::bail!(
                        "{}: the JSON blobs for chunk {}/{} decompress past the {} MiB limit. \
                         This chunk spans {} bases, and one record cannot be read without \
                         decompressing all of them, so every lookup in it fails. Rebuild the \
                         database with narrower chunks - `fastvep sa-convert --chunk-bits 16` \
                         for a source this dense, or `fastvep sa-build --format osa2` if the \
                         source has a column-oriented encoder.",
                        self.sa_metadata.name,
                        chrom,
                        chunk_id,
                        MAX_JSON_BLOB_DECOMPRESSED / (1024 * 1024),
                        width,
                    );
                }
                Some(JsonBlobs::from_text(String::from_utf8(decompressed)?))
            }
            None => None,
        };

        Ok(Chunk {
            var32s,
            longs,
            others,
            values,
            json_blobs,
        })
    }

    /// Return the chunk, hitting or populating the (shared) cache. Two workers
    /// racing on the same missing chunk each build once; the second `put`
    /// replaces an identical entry — acceptable for an LRU.
    fn get_chunk(&self, chrom: &str, chunk_id: u32) -> Result<Arc<Chunk>> {
        // Namespace the key by chromosome: `chr1`'s chunk 0 and `chr2`'s chunk
        // 0 share a numeric `chunk_id` but are different chunks. An unknown
        // chromosome (not on disk) maps to a shared sentinel — its chunks are
        // always empty, so collisions there are harmless.
        let chrom_idx = self.chrom_index.get(chrom).copied().unwrap_or(u32::MAX);
        let namespaced = ((chrom_idx as u64) << 32) | (chunk_id as u64);
        let key = (self.reader_id, namespaced);
        if let Some(chunk) = self.cache().get(key)? {
            return Ok(chunk);
        }

        // A chunk already known to be unreadable is not retried. Without this
        // the failure costs a full decompression per variant rather than once.
        if let Ok(failed) = self.failed_chunks.lock() {
            if let Some(why) = failed.get(&key) {
                return Err(anyhow::anyhow!("{}", why));
            }
        }

        // Build without holding the lock (lock-free mmap reads + inflate).
        let chunk = match self.build_chunk(chrom, chunk_id) {
            Ok(chunk) => Arc::new(chunk),
            Err(e) => {
                let why = format!("{}: {e:#}", self.path.display());
                if let Ok(mut failed) = self.failed_chunks.lock() {
                    if failed.len() < MAX_REMEMBERED_CHUNK_FAILURES {
                        failed.insert(key, Arc::from(why.as_str()));
                    }
                }
                return Err(anyhow::anyhow!(why));
            }
        };
        self.chunk_load_count.fetch_add(1, Ordering::Relaxed);
        self.cache()
            .insert(key, Arc::clone(&chunk), chunk_bytes(&chunk))?;
        Ok(chunk)
    }

    /// What the records of `chrom` show of where the source looked, of those called in `least`
    /// chromosomes or more. The first question about a chromosome reads the positions and the allele
    /// numbers of some of its chunks, and its `least` holds for the others, as a run has one.
    fn well_covered(&self, chrom: &str, least: u64) -> Option<u64> {
        let number = *self.chrom_index.get(chrom)? as usize;
        *self.well_covered[number].get_or_init(|| {
            let of_the_chromosome = format!("fastsa/{chrom}/");
            let of = |(name, entry): (&'_ String, &EntryLoc)| {
                let chunk = name.strip_suffix("var32.bin")?;
                let is_it = chunk.starts_with(&of_the_chromosome);
                is_it.then(|| (entry.crc32, chunk.to_string()))
            };
            let mut chunks: Vec<(u32, String)> = self.entries.iter().filter_map(of).collect();
            // By their checksums, which is an order that has nothing to do with the genome and is
            // the same in every run. That of the entries is another one each time.
            chunks.sort_unstable();
            let column = |chunk: &str, name: &str| -> Option<Vec<u32>> {
                let entry = self.read_entry(&format!("{chunk}{name}.bin")).ok()??;
                read_u32_array(&entry).ok()
            };
            let mut sample = Sample::of_records_called_in(least);
            for (_, chunk) in &chunks {
                // One that cannot be read is reported by the lookup that meets it.
                let Some((mut keys, called)) =
                    column(chunk, "var32").zip(column(chunk, ALLELE_NUMBER))
                else {
                    continue;
                };
                delta_decode(&mut keys);
                let places = keys.iter().map(|key| var32::position(*key));
                sample.add(places.zip(called));
                if sample.is_enough() {
                    break;
                }
            }
            sample.well_covered()
        })
    }

    /// Query a variant in the chunk that would contain it.
    fn query(
        &self,
        chrom: &str,
        pos: u32,
        ref_allele: &[u8],
        alt_allele: &[u8],
    ) -> Result<Option<String>> {
        let Some(chrom) = self.resolve_chrom(chrom) else {
            return Ok(None);
        };
        let chunk_id = pos >> self.metadata.chunk_bits;
        let chunk = self.get_chunk(chrom, chunk_id)?;

        if chunk.is_empty() {
            return Ok(None);
        }

        // chunk_bits validated in `open()` so the shift below is well-defined.
        let chunk_mask = (1u32 << self.metadata.chunk_bits) - 1;
        let within_pos = pos & chunk_mask;

        let idx = if self.metadata.is_positional {
            // Positional sources match by coordinate alone.
            chunk.find_short(var32::positional_key(within_pos))
        } else if !crate::kmer16::is_acgt_only(ref_allele, alt_allele) {
            // Mirrors the writer's bucketing decision, via the same predicate.
            chunk.find_other(pos, ref_allele, alt_allele)
        } else if var32::is_long(ref_allele.len(), alt_allele.len()) {
            chunk.find_long(pos, ref_allele, alt_allele)
        } else {
            var32::encode(within_pos, ref_allele, alt_allele).and_then(|key| chunk.find_short(key))
        };

        // `build_chunk` has checked that every column has a slot for this index.
        Ok(idx.map(|i| chunk.reconstruct_json(i, &self.fields, &self.string_tables)))
    }
}

/// Refuse an archive whose directory has lost an entry.
///
/// A chunk that is not in the directory is a stretch of the genome that the
/// source says nothing about, and a lookup in it answers "no record". A chunk
/// whose name was changed by a damaged byte looks the same, and the directory of
/// a ZIP has no checksum. But every version of the writer has given each chunk
/// its keys and one array per column, so a chunk without one of them is damage.
/// Any other name is asked of the entry itself: that is the prelude, or a kind
/// of entry that a later version writes, or damage to a name.
fn check_directory(
    mmap: &Mmap,
    entries: &HashMap<String, EntryLoc>,
    fields: &[Field],
    header_read_count: &AtomicU64,
) -> Result<()> {
    let columns: HashSet<&str> = fields
        .iter()
        .filter(|f| f.ftype != FieldType::JsonBlob)
        .map(|f| f.alias.as_str())
        .collect();
    // The directory of each chunk, and how many of the entries that every chunk has are in it.
    let mut chunks: HashMap<&str, usize> = HashMap::new();
    for (name, loc) in entries {
        let (chunk, file) = name.rsplit_once('/').unwrap_or(("", name));
        let every_chunk_has_it = file == "var32.bin"
            || file
                .strip_suffix(".bin")
                .is_some_and(|alias| columns.contains(alias));
        if every_chunk_has_it || matches!(file, "too-long.enc" | "other.enc" | "json_blobs.zst") {
            *chunks.entry(chunk).or_default() += usize::from(every_chunk_has_it);
        } else {
            loc.data_start(mmap, header_read_count, name)?;
        }
    }
    let expected = 1 + columns.len();
    if let Some((chunk, found)) = chunks.iter().find(|(_, found)| **found != expected) {
        anyhow::bail!(
            "the archive's directory is damaged: '{chunk}' has {found} of the {expected} entries that every chunk has"
        );
    }
    Ok(())
}

/// Read and decompress one ZIP entry out of `mmap`.
///
/// Free function rather than a method so `open_inner` can use it for the
/// prelude entries before the reader exists.
fn read_entry_from(
    mmap: &Mmap,
    entries: &HashMap<String, EntryLoc>,
    header_read_count: &AtomicU64,
    name: &str,
) -> Result<Option<Vec<u8>>> {
    let Some(loc) = entries.get(name) else {
        return Ok(None);
    };
    let data_start = loc.data_start(mmap, header_read_count, name)?;
    let raw = usize::try_from(data_start)
        .ok()
        .zip(usize::try_from(loc.comp_size).ok())
        .and_then(|(start, len)| mmap.get(start..start.checked_add(len)?))
        .with_context(|| format!("entry '{name}' extends beyond the end of the file"))?;
    let data = decode_entry(raw, loc).with_context(|| format!("entry '{name}' is damaged"))?;
    Ok(Some(data))
}

/// The most bytes that one byte of a DEFLATE stream can stand for: a match of
/// 258 bytes in two bits.
const DEFLATE_MAX_RATIO: u64 = 1032;

/// Decompress an entry, and check it against the size and the CRC-32 that the
/// directory has for it.
fn decode_entry(raw: &[u8], loc: &EntryLoc) -> Result<Vec<u8>> {
    let data = match loc.method {
        EntryMethod::Stored => raw.to_vec(),
        EntryMethod::Deflated => {
            // The size comes from the directory, which no checksum covers. One
            // that the stream cannot hold is refused before memory is set aside
            // for it.
            anyhow::ensure!(
                loc.size <= raw.len() as u64 * DEFLATE_MAX_RATIO,
                "it cannot hold {} bytes in {}",
                loc.size,
                raw.len()
            );
            // One byte more than it should need, for a stream that goes on.
            let mut out = Vec::with_capacity(loc.size as usize + 1);
            let status =
                Decompress::new(false).decompress_vec(raw, &mut out, FlushDecompress::Finish)?;
            anyhow::ensure!(
                status == Status::StreamEnd,
                "it does not end where it should"
            );
            out
        }
    };
    anyhow::ensure!(
        data.len() as u64 == loc.size,
        "it holds {} bytes and should hold {}",
        data.len(),
        loc.size
    );
    let mut crc = Crc::new();
    crc.update(&data);
    anyhow::ensure!(
        crc.sum() == loc.crc32,
        "its CRC-32 is {:08x} and should be {:08x}",
        crc.sum(),
        loc.crc32
    );
    Ok(data)
}

impl AnnotationProvider for Osa2Reader {
    fn name(&self) -> &str {
        &self.sa_metadata.name
    }

    fn json_key(&self) -> &str {
        &self.sa_metadata.json_key
    }

    fn metadata(&self) -> &SaMetadata {
        &self.sa_metadata
    }

    fn is_empty(&self) -> bool {
        // A chromosome is known from the entries of its chunks, so a database whose build wrote
        // no record has the metadata and the field schema and no chromosome at all.
        self.chrom_index.is_empty()
    }

    fn chromosomes(&self) -> Option<Vec<String>> {
        let mut names: Vec<String> = self.chrom_index.keys().cloned().collect();
        names.sort();
        Some(names)
    }

    /// From the records with short alleles: where there are others there are many of these.
    fn surveyed(&self, chrom: &str, start: u64, end: u64, reach: Reach) -> Result<Option<bool>> {
        let (Some(column), Some(chrom)) = (self.allele_number, self.resolve_chrom(chrom)) else {
            return Ok(None);
        };
        let Some(well_covered) = self.well_covered(chrom, reach.called) else {
            return Ok(None);
        };
        let first = start.min(end).saturating_sub(reach.flank);
        let last = start.max(end).saturating_add(reach.flank);
        let last = last.min(u32::MAX.into());
        let mut nearest = Nearest::to(start, end);
        let mut unread = None;
        for chunk_id in (first >> self.metadata.chunk_bits)..=(last >> self.metadata.chunk_bits) {
            let chunk = match self.get_chunk(chrom, chunk_id as u32) {
                Ok(chunk) => chunk,
                // The place can be at the border of two, and the records of the other be enough.
                Err(err) => {
                    unread = Some(err);
                    continue;
                }
            };
            // None for a stretch that has no record.
            let Some(called) = chunk.values.get(column) else {
                continue;
            };
            let place =
                |key: u32| (chunk_id << self.metadata.chunk_bits) + u64::from(var32::position(key));
            let from = chunk.var32s.partition_point(|key| place(*key) < first);
            let records = chunk.var32s[from..].iter().zip(&called[from..]);
            for (key, called) in records.take_while(|(key, _)| place(**key) <= last) {
                // A missing one is `u32::MAX`, and a record without it is one that was called.
                let called = u64::from(*called);
                if called >= reach.called {
                    nearest.add(place(*key), called >= well_covered);
                }
            }
        }
        match (nearest.show_a_look(reach.flank), unread) {
            (false, Some(err)) => Err(err),
            (looked, _) => Ok(Some(looked)),
        }
    }

    fn annotate_position(
        &self,
        chrom: &str,
        pos: u64,
        ref_allele: &str,
        alt_allele: &str,
    ) -> Result<Option<AnnotationValue>> {
        let pos_u32: u32 = pos
            .try_into()
            .map_err(|_| anyhow::anyhow!("Position {} exceeds u32::MAX", pos))?;
        match self.query(chrom, pos_u32, ref_allele.as_bytes(), alt_allele.as_bytes())? {
            Some(json) => {
                if self.sa_metadata.is_positional {
                    Ok(Some(AnnotationValue::Positional(json)))
                } else {
                    Ok(Some(AnnotationValue::Json(json)))
                }
            }
            None => Ok(None),
        }
    }

    fn preload(&self, chrom: &str, positions: &[u64]) -> Result<()> {
        if positions.is_empty() {
            return Ok(());
        }
        // Canonicalize once so preloaded chunks share cache keys with the
        // `annotate_position` calls that follow. A chromosome the archive does
        // not carry has nothing to warm.
        let Some(chrom) = self.resolve_chrom(chrom) else {
            return Ok(());
        };

        let mut chunk_ids: Vec<u32> = Vec::with_capacity(positions.len());
        for &p in positions {
            let p32: u32 = p
                .try_into()
                .map_err(|_| anyhow::anyhow!("Position {} exceeds u32::MAX", p))?;
            chunk_ids.push(p32 >> self.metadata.chunk_bits);
        }
        chunk_ids.sort_unstable();
        chunk_ids.dedup();

        for cid in chunk_ids {
            self.get_chunk(chrom, cid)?;
        }
        Ok(())
    }
}
