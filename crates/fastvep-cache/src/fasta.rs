use anyhow::{Context, Result};
use fastvep_core::{looks_like_refseq_accession, same_contig, LazyContigMap};
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};

/// Build the "not found" error for a missing contig, adding an actionable
/// hint when the name looks like an NCBI RefSeq accession (the common cause:
/// a RefSeq GFF3/VCF queried against an Ensembl/UCSC-named FASTA).
fn not_found_error(chrom: &str, location: &str) -> anyhow::Error {
    if looks_like_refseq_accession(chrom) {
        anyhow::anyhow!(
            "Chromosome '{chrom}' not found in {location} — it looks like an NCBI RefSeq \
             accession. Build the cache with a VEP-style synonyms file \
             (`fastvep cache --synonyms chr_synonyms.txt ...`) to map RefSeq accessions to \
             your FASTA's contig names."
        )
    } else {
        anyhow::anyhow!("Chromosome '{chrom}' not found in {location}")
    }
}

/// Indexed FASTA reader for reference sequence access.
///
/// Supports .fai index for random access to specific regions.
pub struct FastaReader {
    sequences: HashMap<String, Vec<u8>>,
    /// Every spelling of every contig of the FASTA, and the name the FASTA has it by: `chr1` and
    /// `1`, the mitochondrion's four, and an unplaced or alternate contig under UCSC's name and
    /// under the accession Ensembl names it by. Made on the first query that is not in the
    /// FASTA's own names, so a query in the other spelling is one probe.
    contigs: LazyContigMap,
}

impl FastaReader {
    /// Load a FASTA file entirely into memory.
    /// For large genomes, use `from_indexed` instead.
    pub fn from_reader<R: Read>(reader: R) -> Result<Self> {
        let buf = BufReader::new(reader);
        let mut sequences = HashMap::new();
        let mut current_name: Option<String> = None;
        let mut current_seq = Vec::new();

        for line in buf.lines() {
            let line = line?;
            let line = line.trim();
            if line.starts_with('>') {
                if let Some(name) = current_name.take() {
                    sequences.insert(name, std::mem::take(&mut current_seq));
                }
                // The FASTA spec requires a non-empty identifier after `>`.
                // An empty header would silently produce an unnamed sequence
                // that downstream lookups can never match; surface it
                // explicitly so the caller knows the file is malformed.
                let name = line
                    .strip_prefix('>')
                    .unwrap_or(line)
                    .split_whitespace()
                    .next()
                    .filter(|s| !s.is_empty())
                    .map(|s| s.to_string())
                    .ok_or_else(|| {
                        anyhow::anyhow!("FASTA contains a `>` line with no sequence identifier")
                    })?;
                current_name = Some(name);
                current_seq.clear();
            } else if !line.is_empty() {
                // Store uppercase at load time to avoid repeated to_ascii_uppercase() on fetch
                for &b in line.as_bytes() {
                    current_seq.push(b.to_ascii_uppercase());
                }
            }
        }
        if let Some(name) = current_name {
            sequences.insert(name, current_seq);
        }

        Ok(Self {
            sequences,
            contigs: LazyContigMap::new(),
        })
    }

    /// The sequence of a contig by any spelling of its name: the exact name is the fast path, and
    /// the aliases of the FASTA's own names are the other.
    fn sequence(&self, chrom: &str) -> Option<&Vec<u8>> {
        self.sequences.get(chrom).or_else(|| {
            self.contigs
                .resolve(|| self.sequences.keys().collect(), chrom)
                .and_then(|name| self.sequences.get(name))
        })
    }

    /// Get the list of sequence names.
    pub fn sequence_names(&self) -> Vec<&str> {
        self.sequences.keys().map(|s| s.as_str()).collect()
    }

    /// Fetch a region as a borrowed slice (1-based, inclusive coordinates).
    /// Zero-allocation since data is already stored uppercase in memory.
    pub fn fetch_slice(&self, chrom: &str, start: u64, end: u64) -> Result<&[u8]> {
        // Exact match is the fast path; fall back to chr↔bare / mitochondrial
        // aliases so a `chr1` query hits a FASTA built with `1` (and vice
        // versa) without a synonyms file, and to the other spelling of an
        // unplaced or alternate contig (`KI270728.1` against a FASTA that has
        // `chr16_KI270728v1_random`, and the other way round; #198). RefSeq
        // accessions are reconciled upstream at cache-build time, so they reach
        // here already canonical.
        let seq = self
            .sequence(chrom)
            .ok_or_else(|| not_found_error(chrom, "FASTA"))?;

        // An insertion's span is `start..start - 1`: no bases, which is not an error and not a
        // slice that runs backwards.
        if end < start {
            return Ok(&[]);
        }
        let start_idx = (start.saturating_sub(1)) as usize;
        let end_idx = (end as usize).min(seq.len());

        if start_idx >= seq.len() {
            anyhow::bail!(
                "Start position {} exceeds sequence length {} for {}",
                start,
                seq.len(),
                chrom
            );
        }

        Ok(&seq[start_idx..end_idx])
    }

    /// Fetch a region of a sequence (1-based, inclusive coordinates).
    /// Returns uppercase nucleotides as a new Vec. Prefer `fetch_slice` to avoid allocation.
    pub fn fetch(&self, chrom: &str, start: u64, end: u64) -> Result<Vec<u8>> {
        self.fetch_slice(chrom, start, end).map(|s| s.to_vec())
    }

    /// Get the length of a chromosome (with chr↔bare / mito alias fallback).
    pub fn sequence_length(&self, chrom: &str) -> Option<u64> {
        self.sequence(chrom).map(|seq| seq.len() as u64)
    }
}

/// A reference FASTA opened the way its compression allows.
///
/// A `.fai` addresses bytes in the uncompressed file. A gzipped FASTA is
/// loaded whole instead, and `ignored_fai` says a neighbouring index was
/// left unused for that reason.
pub enum ReferenceFasta {
    Mapped(MmapFastaReader),
    Loaded {
        reader: FastaReader,
        ignored_fai: bool,
    },
}

impl ReferenceFasta {
    pub fn open(path: &std::path::Path) -> Result<Self> {
        let fai_path = format!("{}.fai", path.display());
        let fai_exists = std::path::Path::new(&fai_path).exists();
        let gzip = crate::gzip::is_gzip_compressed(path)?;
        if fai_exists && !gzip {
            return Ok(Self::Mapped(MmapFastaReader::open(path)?));
        }
        let reader = crate::gzip::open_maybe_gzip(path)
            .with_context(|| format!("Opening FASTA: {}", path.display()))?;
        Ok(Self::Loaded {
            reader: FastaReader::from_reader(reader)?,
            ignored_fai: fai_exists && gzip,
        })
    }
}

/// Memory-mapped FASTA reader using .fai index.
/// Avoids loading the entire FASTA into RAM by memory-mapping the file.
pub struct MmapFastaReader {
    mmap: memmap2::Mmap,
    index: Vec<FaiEntry>,
    /// O(1) chromosome name → index position lookup.
    name_to_idx: HashMap<String, usize>,
    /// Every spelling of every contig of the FASTA → the name it has it by, made on the first
    /// query that is not in the FASTA's own names.
    contigs: LazyContigMap,
}

impl MmapFastaReader {
    /// Create a memory-mapped FASTA reader from a file with a .fai index.
    pub fn open(fasta_path: &std::path::Path) -> Result<Self> {
        let fai_path = format!("{}.fai", fasta_path.display());
        let fai_contents = std::fs::read_to_string(&fai_path)
            .with_context(|| format!("Reading FASTA index: {}", fai_path))?;
        let index = parse_fai(&fai_contents)?;
        let name_to_idx: HashMap<String, usize> = index
            .iter()
            .enumerate()
            .map(|(i, e)| (e.name.clone(), i))
            .collect();

        let file = std::fs::File::open(fasta_path)
            .with_context(|| format!("Opening FASTA: {}", fasta_path.display()))?;
        let mmap =
            unsafe { memmap2::Mmap::map(&file) }.with_context(|| "Memory-mapping FASTA file")?;

        Ok(Self {
            mmap,
            index,
            name_to_idx,
            contigs: LazyContigMap::new(),
        })
    }

    #[inline]
    fn get_entry(&self, chrom: &str) -> Result<&FaiEntry> {
        // Exact match first; fall back to chr↔bare / mitochondrial aliases and the other spelling
        // of an unplaced or alternate contig (#198).
        let idx = match self.name_to_idx.get(chrom) {
            Some(idx) => *idx,
            None => self
                .contigs
                .resolve(
                    || self.index.iter().map(|e| e.name.as_str()).collect(),
                    chrom,
                )
                .and_then(|name| self.name_to_idx.get(name))
                .copied()
                .ok_or_else(|| not_found_error(chrom, "FASTA index"))?,
        };
        Ok(&self.index[idx])
    }

    /// Fetch a region as a new Vec (1-based, inclusive coordinates).
    /// Uses line-aware bulk copy instead of byte-by-byte scanning.
    pub fn fetch(&self, chrom: &str, start: u64, end: u64) -> Result<Vec<u8>> {
        let entry = self.get_entry(chrom)?;

        // An insertion's span is `start..start - 1`: no bases. Without this the length below was
        // `end - start + 1` with an `end` before the `start`, which is a subtraction that
        // overflows (a panic with `--distance 0` for an insertion, in a build that checks, and
        // a length of nothing by luck in one that wraps).
        if end < start {
            return Ok(Vec::new());
        }
        let start_0 = start.saturating_sub(1);
        let end_0 = end.min(entry.length).saturating_sub(1);

        if start_0 >= entry.length {
            anyhow::bail!(
                "Start {} exceeds length {} for {}",
                start,
                entry.length,
                chrom
            );
        }

        let bases_needed = (end_0 - start_0 + 1) as usize;
        let mut result = Vec::with_capacity(bases_needed);

        // Copy line-by-line using computed offsets (avoids per-byte newline checks)
        let mut pos = start_0;
        while result.len() < bases_needed {
            let line_num = pos / entry.line_bases;
            let col = pos % entry.line_bases;
            let byte_offset = (entry.offset + line_num * entry.line_bytes + col) as usize;

            // How many bases remain on this line?
            let bases_on_line = (entry.line_bases - col) as usize;
            let to_copy = bases_on_line.min(bases_needed - result.len());

            let end_byte = (byte_offset + to_copy).min(self.mmap.len());
            for &b in &self.mmap[byte_offset..end_byte] {
                result.push(b.to_ascii_uppercase());
            }
            pos += to_copy as u64;
        }

        Ok(result)
    }

    /// Get the length of a chromosome.
    pub fn sequence_length(&self, chrom: &str) -> Option<u64> {
        self.get_entry(chrom).ok().map(|e| e.length)
    }

    /// Get the list of sequence names.
    pub fn sequence_names(&self) -> Vec<&str> {
        self.index.iter().map(|e| e.name.as_str()).collect()
    }
}

/// Parsed FASTA index (.fai) entry.
#[derive(Debug, Clone)]
pub struct FaiEntry {
    pub name: String,
    pub length: u64,
    pub offset: u64,
    pub line_bases: u64,
    pub line_bytes: u64,
}

/// Parse a .fai index file.
pub fn parse_fai(contents: &str) -> Result<Vec<FaiEntry>> {
    let mut entries = Vec::new();
    for line in contents.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 5 {
            continue;
        }
        let line_bases: u64 = fields[3].parse()?;
        // `line_bases` is used as a divisor wherever this entry is looked up
        // (e.g. `pos / entry.line_bases`). A corrupted .fai with
        // `line_bases=0` would cause an integer-division panic there; skip
        // the entry here instead, same as any other malformed line above.
        if line_bases == 0 {
            continue;
        }
        entries.push(FaiEntry {
            name: fields[0].to_string(),
            length: fields[1].parse()?,
            offset: fields[2].parse()?,
            line_bases,
            line_bytes: fields[4].parse()?,
        });
    }
    Ok(entries)
}

/// Read a region from a FASTA file using a .fai index without loading the whole file.
/// This is the preferred method for large genomes.
pub fn fetch_with_index<RS: Read + Seek>(
    reader: &mut RS,
    fai_entries: &[FaiEntry],
    chrom: &str,
    start: u64,
    end: u64,
) -> Result<Vec<u8>> {
    let entry = fai_entries
        .iter()
        .find(|e| e.name == chrom)
        .or_else(|| fai_entries.iter().find(|e| same_contig(&e.name, chrom)))
        .ok_or_else(|| not_found_error(chrom, "FASTA index"))?;

    let start_0 = start.saturating_sub(1);
    let end_0 = (end.min(entry.length)).saturating_sub(1);

    if start_0 >= entry.length {
        anyhow::bail!(
            "Start position {} exceeds sequence length {} for {}",
            start,
            entry.length,
            chrom
        );
    }

    // Calculate byte offset for start position
    let start_line = start_0 / entry.line_bases;
    let start_col = start_0 % entry.line_bases;
    let start_byte = entry.offset + start_line * entry.line_bytes + start_col;

    let bases_needed = (end_0 - start_0 + 1) as usize;

    reader.seek(SeekFrom::Start(start_byte))?;
    let mut buf_reader = BufReader::new(reader);
    let mut result = Vec::with_capacity(bases_needed);

    while result.len() < bases_needed {
        let mut line = String::new();
        let bytes = buf_reader.read_line(&mut line)?;
        if bytes == 0 {
            break;
        }
        for &b in line.trim_end().as_bytes() {
            if result.len() >= bases_needed {
                break;
            }
            result.push(b.to_ascii_uppercase());
        }
    }

    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fasta_reader() {
        let fasta = ">chr1\nACGTACGT\nAAAACCCC\n>chr2\nTTTTGGGG\n";
        let reader = FastaReader::from_reader(fasta.as_bytes()).unwrap();
        assert_eq!(reader.fetch("chr1", 1, 4).unwrap(), b"ACGT");
        assert_eq!(reader.fetch("chr1", 5, 8).unwrap(), b"ACGT");
        assert_eq!(reader.fetch("chr1", 9, 16).unwrap(), b"AAAACCCC");
        assert_eq!(reader.fetch("chr2", 1, 4).unwrap(), b"TTTT");
        assert_eq!(reader.sequence_length("chr1"), Some(16));
    }

    /// An insertion's span is `start..start - 1`, and has no bases. Both readers say so, and neither
    /// panics or reads a base that is not there (`--distance 0` asked for it with every insertion).
    #[test]
    fn a_span_that_ends_before_it_starts_has_no_bases() {
        let fasta = ">chr1\nACGTACGT\nAAAACCCC\n";
        let reader = FastaReader::from_reader(fasta.as_bytes()).unwrap();
        for (start, end) in [(5, 4), (1, 0), (16, 15), (9, 8)] {
            assert_eq!(
                reader.fetch("chr1", start, end).unwrap(),
                b"",
                "{start}..{end}"
            );
        }
        assert!(
            reader.fetch("chr99", 5, 4).is_err(),
            "a missing contig is still an error"
        );

        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("g.fa");
        std::fs::write(&path, fasta).unwrap();
        std::fs::write(dir.path().join("g.fa.fai"), "chr1\t16\t6\t8\t9\n").unwrap();
        let mapped = MmapFastaReader::open(&path).unwrap();
        for (start, end) in [(5, 4), (1, 0), (16, 15), (9, 8)] {
            assert_eq!(
                mapped.fetch("chr1", start, end).unwrap(),
                b"",
                "{start}..{end}"
            );
        }
        assert_eq!(mapped.fetch("chr1", 5, 8).unwrap(), b"ACGT");
        assert!(mapped.fetch("chr99", 5, 4).is_err());
    }

    #[test]
    fn test_fasta_reader_missing_chrom() {
        let fasta = ">chr1\nACGT\n";
        let reader = FastaReader::from_reader(fasta.as_bytes()).unwrap();
        assert!(reader.fetch("chr99", 1, 4).is_err());
    }

    #[test]
    fn test_fasta_reader_chr_bare_alias_fallback() {
        // FASTA uses bare `1`; a `chr1` query should still resolve.
        let fasta = ">1\nACGTACGT\n";
        let reader = FastaReader::from_reader(fasta.as_bytes()).unwrap();
        assert_eq!(reader.fetch("chr1", 1, 4).unwrap(), b"ACGT");
        assert_eq!(reader.sequence_length("chr1"), Some(8));
    }

    #[test]
    fn test_refseq_accession_miss_has_actionable_hint() {
        let fasta = ">17\nACGT\n";
        let reader = FastaReader::from_reader(fasta.as_bytes()).unwrap();
        let err = reader.fetch("NC_000017.11", 1, 4).unwrap_err().to_string();
        assert!(err.contains("RefSeq"), "missing RefSeq hint: {err}");
        assert!(err.contains("--synonyms"), "missing --synonyms hint: {err}");
    }

    #[test]
    fn test_parse_fai() {
        let fai = "chr1\t248956422\t6\t70\t71\nchr2\t242193529\t252513167\t70\t71\n";
        let entries = parse_fai(fai).unwrap();
        assert_eq!(entries.len(), 2);
        assert_eq!(entries[0].name, "chr1");
        assert_eq!(entries[0].length, 248956422);
        assert_eq!(entries[1].name, "chr2");
    }

    #[test]
    fn test_parse_fai_skips_zero_line_bases() {
        // Regression: `line_bases` is used as a divisor everywhere a FaiEntry
        // is looked up (`pos / entry.line_bases`). A corrupted .fai with
        // line_bases=0 must not be turned into a usable entry -- it must be
        // skipped, same as any other malformed line -- otherwise a later
        // fetch against it divides by zero and panics.
        let fai = "chr1\t248956422\t6\t0\t71\nchr2\t242193529\t252513167\t70\t71\n";
        let entries = parse_fai(fai).unwrap();
        assert_eq!(entries.len(), 1, "the line_bases=0 entry must be skipped");
        assert_eq!(entries[0].name, "chr2");
    }

    #[test]
    fn test_fetch_with_index() {
        use std::io::Cursor;
        // Simulate a FASTA file: header + sequence with 10 bases per line
        let fasta = ">chr1\nACGTACGTAC\nGGGGAAAACC\nTTTT\n";
        let fai_entries = vec![FaiEntry {
            name: "chr1".into(),
            length: 24,
            offset: 6, // byte offset after ">chr1\n"
            line_bases: 10,
            line_bytes: 11, // 10 bases + newline
        }];

        let mut cursor = Cursor::new(fasta.as_bytes().to_vec());
        let seq = fetch_with_index(&mut cursor, &fai_entries, "chr1", 1, 4).unwrap();
        assert_eq!(seq, b"ACGT");
    }

    #[test]
    fn gzipped_fasta_loads_even_when_the_name_hides_it_and_a_fai_is_ignored() {
        use flate2::write::GzEncoder;
        use flate2::Compression;
        use std::io::Write;

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("ref.fa");
        let mut enc = GzEncoder::new(Vec::new(), Compression::default());
        enc.write_all(b">chr1\nACGTACGT\n").unwrap();
        std::fs::write(&path, enc.finish().unwrap()).unwrap();
        // Offsets in this index do not address the gzip member. Using it
        // would return compressed bytes.
        std::fs::write(dir.path().join("ref.fa.fai"), "chr1\t8\t6\t8\t9\n").unwrap();

        match ReferenceFasta::open(&path).unwrap() {
            ReferenceFasta::Loaded {
                reader,
                ignored_fai,
            } => {
                assert!(ignored_fai);
                assert_eq!(reader.fetch("chr1", 1, 4).unwrap(), b"ACGT");
            }
            ReferenceFasta::Mapped(_) => panic!("a gzipped FASTA must not be memory-mapped"),
        }
    }
}
