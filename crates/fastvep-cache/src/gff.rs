use anyhow::Result;
use fastvep_core::Strand;
use fastvep_genome::{Exon, Gene, Transcript, Translation};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::sync::Arc;

/// Parse a GFF3 file into Transcript models.
///
/// Builds gene -> transcript -> exon/CDS hierarchy from GFF3 features.
///
/// Streams lines from `reader` straight into the parser so a multi-GB
/// Ensembl/GENCODE GFF3 doesn't have to be materialised as `Vec<String>`
/// before parsing begins. Per-line IO errors are surfaced via the
/// `Result<String>` iterator with a 1-based line number for diagnostics
/// (earlier code folded IO errors into empty lines via `unwrap_or_default`,
/// which silently produced an empty transcript set on truncated files).
pub fn parse_gff3<R: Read>(reader: R) -> Result<Vec<Transcript>> {
    parse_gff3_with_source(reader, "GFF3")
}

/// Like `parse_gff3`, but stamps every returned transcript with `source`.
///
/// Used by the merged-cache path so transcripts from different GFF3s
/// (e.g. Ensembl + RefSeq) carry their origin through to the SOURCE
/// column of the output. Without per-file tagging the whole call would
/// collapse to a single "GFF3" label and a merged run would be
/// indistinguishable from a single-source one.
pub fn parse_gff3_with_source<R: Read>(reader: R, source: &str) -> Result<Vec<Transcript>> {
    let buf = BufReader::new(reader);
    let lines = buf
        .lines()
        .enumerate()
        .map(|(i, line)| line.map_err(|e| anyhow::anyhow!("Reading GFF3 line {}: {}", i + 1, e)));
    let mut trs = parse_gff3_lines(lines, Scope::WholeFile)?.transcripts;
    for tr in &mut trs {
        tr.source = Some(source.to_string());
    }
    Ok(trs)
}

/// Parse a tabix-indexed GFF3 file, loading only transcripts overlapping given regions.
///
/// Regions are specified as (chrom, start, end) tuples. This loads gene/transcript/exon/CDS
/// features from the indexed file for each region, then assembles transcripts.
///
/// The transcripts returned are the ones that were read for the regions, and each has the
/// `canonical` flag a read of the whole file would give it: the canonical transcript of a RefSeq
/// gene is a property of all of its transcripts, so a gene across the edge of a region is read
/// again whole for that ([`settle_partial_genes`]).
pub fn parse_gff3_indexed(
    gff3_gz_path: &Path,
    regions: &[(String, u64, u64)],
) -> Result<Vec<Transcript>> {
    parse_gff3_indexed_with_source(gff3_gz_path, regions, "GFF3")
}

/// The contig names a tabix-indexed GFF3 has features on, from its `.tbi`.
///
/// A region read loads only the transcripts that overlap the input, so the transcripts it returns
/// say nothing about which contigs the file is about: a contig of the input that has genes in the
/// file but none within reach of a variant is a contig the file knows, and one that is not in the
/// index is not.
pub fn tabix_sequence_names(gff3_gz_path: &Path) -> Result<Vec<String>> {
    use noodles_csi::binning_index::BinningIndex;
    use noodles_tabix as tabix;

    let tbi_path = format!("{}.tbi", gff3_gz_path.display());
    let index = tabix::fs::read(&tbi_path)
        .map_err(|e| anyhow::anyhow!("Reading tabix index {}: {}", tbi_path, e))?;
    let header = index
        .header()
        .ok_or_else(|| anyhow::anyhow!("Missing tabix header"))?;
    Ok(header
        .reference_sequence_names()
        .iter()
        .map(|n| n.to_string())
        .collect())
}

/// Like `parse_gff3_indexed`, but stamps every transcript with `source`.
pub fn parse_gff3_indexed_with_source(
    gff3_gz_path: &Path,
    regions: &[(String, u64, u64)],
    source: &str,
) -> Result<Vec<Transcript>> {
    let mut trs = parse_gff3_indexed_inner(gff3_gz_path, regions)?;
    for tr in &mut trs {
        tr.source = Some(source.to_string());
    }
    Ok(trs)
}

fn parse_gff3_indexed_inner(
    gff3_gz_path: &Path,
    regions: &[(String, u64, u64)],
) -> Result<Vec<Transcript>> {
    use noodles_csi::binning_index::BinningIndex;
    use noodles_tabix as tabix;

    let tbi_path = format!("{}.tbi", gff3_gz_path.display());
    let index = tabix::fs::read(&tbi_path)
        .map_err(|e| anyhow::anyhow!("Reading tabix index {}: {}", tbi_path, e))?;

    let header = index
        .header()
        .ok_or_else(|| anyhow::anyhow!("Missing tabix header"))?;
    let ref_names: Vec<String> = header
        .reference_sequence_names()
        .iter()
        .map(|n| n.to_string())
        .collect();

    let mut all_lines: Vec<String> = Vec::new();
    let mut seen_lines: HashSet<u64> = HashSet::new();
    // What was read, as the file names its contigs: which genes this read holds whole.
    let mut read: Vec<(String, u64, u64)> = Vec::new();

    for region in regions {
        read.extend(read_region_lines(
            gff3_gz_path,
            &index,
            &ref_names,
            region,
            &mut seen_lines,
            &mut all_lines,
        )?);
    }

    // Lines were already collected into memory by the tabix-chunk loop above,
    // so wrap them in `Ok` to satisfy the streaming-aware parser signature.
    //
    // The canonical transcript of a RefSeq gene is a property of all of a gene's transcripts. The
    // genes a region holds whole have them all; the others (a gene across the edge of a region)
    // are read again for it below.
    let mut parsed = parse_gff3_lines(all_lines.into_iter().map(Ok), Scope::Regions(&read))?;
    if !parsed.partial_genes.is_empty() {
        settle_partial_genes(gff3_gz_path, &index, &ref_names, &mut parsed)?;
    }
    Ok(parsed.transcripts)
}

/// Read into `lines` the lines the index puts in reach of `chrom:start-end` (`seen` is the hash of
/// each line already read, because the chunks of two regions overlap), and return the interval
/// that was read with the contig named as the file names it, or `None` when the file has no such
/// contig or the index will not answer for the interval.
///
/// Every line of every chunk is taken, whether or not it overlaps the interval: a chunk is a
/// stretch of the file, not a list of features.
fn read_region_lines(
    gff3_gz_path: &Path,
    index: &impl noodles_csi::binning_index::BinningIndex,
    ref_names: &[String],
    (chrom, start, end): &(String, u64, u64),
    seen_lines: &mut HashSet<u64>,
    lines: &mut Vec<String>,
) -> Result<Option<(String, u64, u64)>> {
    use noodles_bgzf as bgzf;
    use noodles_core::region::Interval;
    use noodles_core::Position;

    // The reference ID by the name as it was asked for, and then by any other spelling of the
    // contig (with or without `chr`, the mitochondrial spellings, and an unplaced or alternate contig
    // by its UCSC name or its accession), as the plain path matches them: a mate of a
    // structural variant is looked up here by the name its ALT gives it, and `MT` is not `chrM` to a
    // toggle of the prefix.
    let ref_id = ref_names.iter().position(|n| n == chrom).or_else(|| {
        ref_names
            .iter()
            .position(|n| fastvep_core::same_contig(n, chrom))
    });
    let Some(ref_id) = ref_id else {
        return Ok(None);
    };

    // An index addresses positions up to `(1 << (min_shift + 3 * depth)) - 1` (536,870,911 for a
    // `.tbi`) and refuses an interval that reaches past it, as a whole. A structural variant whose
    // end is far beyond the contig (a deletion of `END=1000000000`) widens the region past it, and
    // the refusal left the contig with no transcript at all, every variant on it intergenic, without
    // a word. The interval is cut to what the index covers instead: nothing it holds is beyond.
    let max_position =
        (1usize << (usize::from(index.min_shift()) + 3 * usize::from(index.depth()))) - 1;
    if *start as usize > max_position {
        return Ok(None);
    }
    let pos_start = Position::try_from((*start).max(1) as usize).unwrap_or(Position::MIN);
    let pos_end = Position::try_from((*end as usize).min(max_position)).unwrap_or(Position::MIN);
    let query_interval: Interval = (pos_start..=pos_end).into();

    let chunks = match index.query(ref_id, query_interval) {
        Ok(chunks) => chunks,
        Err(e) => {
            eprintln!(
                "warning: the index of {} cannot answer for {chrom}:{start}-{end} ({e}); no transcript of that region was read",
                gff3_gz_path.display()
            );
            return Ok(None);
        }
    };

    let file = std::fs::File::open(gff3_gz_path)?;
    let mut reader = bgzf::io::Reader::new(file);

    for chunk in &chunks {
        reader.seek(chunk.start())?;
        let mut line = String::new();

        loop {
            line.clear();
            let bytes = reader.read_line(&mut line)?;
            if bytes == 0 {
                break;
            }

            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                if reader.virtual_position() >= chunk.end() {
                    break;
                }
                continue;
            }

            // Deduplicate lines by hashing (regions may overlap in tabix chunks)
            let hash = {
                use std::hash::{Hash, Hasher};
                let mut h = std::collections::hash_map::DefaultHasher::new();
                trimmed.hash(&mut h);
                h.finish()
            };
            if seen_lines.insert(hash) {
                lines.push(trimmed.to_string());
            }

            if reader.virtual_position() >= chunk.end() {
                break;
            }
        }
    }
    Ok(Some((
        ref_names[ref_id].clone(),
        pos_start.get() as u64,
        pos_end.get() as u64,
    )))
}

/// What a parse of GFF3 lines may conclude about a gene as a whole, which is what the lines it was
/// given say about it.
#[derive(Clone, Copy)]
enum Scope<'a> {
    /// Every line of the file: every gene is whole.
    WholeFile,
    /// The lines a tabix read found for these intervals (contig as the file names it, start, end;
    /// 1-based, inclusive). A gene is whole when one interval holds its span, because every
    /// transcript of it then overlaps that interval and was read.
    Regions(&'a [(String, u64, u64)]),
    /// Every line in reach of the spans of some genes, read by [`settle_partial_genes`] to decide
    /// which of their transcripts is canonical and for nothing else: the genes it was asked about
    /// are whole, it says nothing about the file, and it does not stop on a record it has no use
    /// for (a CDS phase that is not one). The first read of the same lines has done all of that.
    GeneSpans,
}

impl Scope<'_> {
    fn holds_all_of(&self, chromosome: &str, start: u64, end: u64) -> bool {
        match self {
            Scope::WholeFile | Scope::GeneSpans => true,
            Scope::Regions(regions) => regions
                .iter()
                .any(|(c, s, e)| c == chromosome && *s <= start && end <= *e),
        }
    }

    fn reports(&self) -> bool {
        !matches!(self, Scope::GeneSpans)
    }
}

/// What [`parse_gff3_lines`] made of its lines.
struct Parsed {
    transcripts: Vec<Transcript>,
    /// The RefSeq genes the lines have some of the transcripts of, no MANE Select transcript among
    /// them, which no interval of the read holds whole: which of their transcripts is canonical
    /// depends on the ones that were not read ([`derive_refseq_canonical`]).
    partial_genes: Vec<PartialGene>,
}

struct PartialGene {
    chromosome: String,
    /// The span of the gene, and of its transcripts where they go beyond it.
    start: u64,
    end: u64,
    /// The transcripts that were read, which is the ones whose flag is to be decided.
    members: Vec<TranscriptKey>,
}

/// A transcript as the sort of a transcript list tells it from another: the accession alone is not
/// enough, because the pseudoautosomal genes are on X and on Y under one accession.
#[derive(PartialEq, Eq, Hash)]
struct TranscriptKey {
    stable_id: String,
    chromosome: String,
    start: u64,
    end: u64,
}

impl TranscriptKey {
    fn of(t: &Transcript) -> Self {
        Self {
            stable_id: t.stable_id.to_string(),
            chromosome: t.chromosome.to_string(),
            start: t.start,
            end: t.end,
        }
    }

    fn names(&self, t: &Transcript) -> bool {
        *t.stable_id == *self.stable_id
            && *t.chromosome == *self.chromosome
            && t.start == self.start
            && t.end == self.end
    }
}

/// Decide which transcript is canonical for the RefSeq genes a region read holds only part of.
///
/// The rule needs every transcript of a gene ([`derive_refseq_canonical`]), and a gene across the
/// edge of a region has only the ones that overlap it. Its span is read again, for the one thing:
/// which of the transcripts that were read is the gene's canonical one, which may be one that was
/// not read at all (then none of them is). What comes back of it is not added to the transcripts of
/// the run: a transcript the input has nothing to do with is not one of its rows.
fn settle_partial_genes(
    gff3_gz_path: &Path,
    index: &impl noodles_csi::binning_index::BinningIndex,
    ref_names: &[String],
    parsed: &mut Parsed,
) -> Result<()> {
    // Where the spans of two genes meet they are read once.
    let mut spans: Vec<(String, u64, u64)> = parsed
        .partial_genes
        .iter()
        .map(|g| (g.chromosome.clone(), g.start, g.end))
        .collect();
    spans.sort();
    let mut merged: Vec<(String, u64, u64)> = Vec::new();
    for (chromosome, start, end) in spans {
        match merged.last_mut() {
            Some((c, _, e)) if *c == chromosome && start <= *e => *e = (*e).max(end),
            _ => merged.push((chromosome, start, end)),
        }
    }

    let mut seen: HashSet<u64> = HashSet::new();
    let mut lines: Vec<String> = Vec::new();
    for span in &merged {
        read_region_lines(gff3_gz_path, index, ref_names, span, &mut seen, &mut lines)?;
    }
    let whole = parse_gff3_lines(lines.into_iter().map(Ok), Scope::GeneSpans)?;
    let canonical: HashSet<TranscriptKey> = whole
        .transcripts
        .iter()
        .filter(|t| t.canonical)
        .map(TranscriptKey::of)
        .collect();

    for gene in &parsed.partial_genes {
        for member in &gene.members {
            if let Some(t) = parsed.transcripts.iter_mut().find(|t| member.names(t)) {
                t.canonical = canonical.contains(member);
            }
        }
    }
    Ok(())
}

/// Core GFF3 parsing logic: takes an iterator of `Result<String>` lines and
/// builds Transcript models. Each item is either a raw line or a typed IO
/// error from the underlying reader; the latter aborts parsing immediately
/// rather than being silently treated as an empty line.
///
/// `scope` says what the lines are of the file, which is what a gene-wide judgement needs to know.
fn parse_gff3_lines(
    lines: impl Iterator<Item = Result<String>>,
    scope: Scope<'_>,
) -> Result<Parsed> {
    let mut genes: HashMap<String, GffGene> = HashMap::new();
    let mut transcripts: HashMap<String, GffTranscript> = HashMap::new();
    let mut exons: Vec<GffExon> = Vec::new();
    let mut cds_features: Vec<GffCds> = Vec::new();
    // The position of a transcript record in the file, which settles which of two equally long
    // transcripts of a RefSeq gene is canonical ([`derive_refseq_canonical`]).
    let mut transcript_order = 0usize;
    // CDS records with no phase (`.`), which are read as phase 0 and said so once.
    let mut cds_without_phase = 0usize;

    for line in lines {
        let line = line?;
        let line = line.trim().to_string();
        let line = line.as_str();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }

        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 {
            continue;
        }

        let seqid = fields[0];
        let feature_type = fields[2];
        // Coordinates are required and integral. Earlier these defaulted to 0
        // on parse failure, silently emitting features at position 0 — which
        // then collided with everything during overlap queries. Skip the
        // line with a warning instead so the rest of the file still parses.
        let Ok(start) = fields[3].parse::<u64>() else {
            log::warn!("GFF3: skipping line with non-numeric start: {}", fields[3]);
            continue;
        };
        let Ok(end) = fields[4].parse::<u64>() else {
            log::warn!("GFF3: skipping line with non-numeric end: {}", fields[4]);
            continue;
        };
        // GFF3 coordinates are 1-based and inclusive, so start must be >= 1
        // and <= end. A `start` of 0 (or start > end) parses fine as a u64
        // but is invalid; feeding it through would underflow the `- 1`
        // conversions to 0-based offsets done downstream (e.g. transcript
        // exon/CDS math), the same class of bug the non-numeric check above
        // guards against.
        if start == 0 || start > end {
            log::warn!(
                "GFF3: skipping line with invalid coordinates (start={}, end={})",
                start,
                end
            );
            continue;
        }
        let strand = match fields[6] {
            "-" => Strand::Reverse,
            _ => Strand::Forward,
        };
        // Phase is allowed to be "." in GFF3 (no phase); use -1 sentinel. What is not a phase at all
        // is only an error for a CDS record, the only one whose phase is read (below).
        let parsed_phase = parse_phase(fields[7]);
        let phase: i8 = parsed_phase.unwrap_or(-1);
        let attrs = parse_attributes(fields[8]);

        match feature_type {
            t if is_gene_feature(t) => {
                let gene_id = attrs
                    .get("ID")
                    .or_else(|| attrs.get("gene_id"))
                    .cloned()
                    .unwrap_or_default();
                // Strip "gene:" prefix if present (Ensembl GFF3)
                let gene_id = gene_id
                    .strip_prefix("gene:")
                    .unwrap_or(&gene_id)
                    .to_string();
                let symbol = gene_symbol(&attrs);
                let stated_biotype = attrs
                    .get("biotype")
                    .or_else(|| attrs.get("gene_biotype"))
                    .cloned();
                let biotype_stated = stated_biotype.is_some();
                let biotype = stated_biotype.unwrap_or_else(|| default_gene_biotype(feature_type));

                genes.insert(
                    gene_id.clone(),
                    GffGene {
                        id: gene_id,
                        symbol,
                        biotype,
                        biotype_stated,
                        description: attrs.get("description").cloned(),
                        gene_id_attr: attrs.get("gene_id").cloned(),
                        entrez_gene_id: sole_gene_id_from_dbxref(&attrs),
                        hgnc_id: attrs.get("hgnc_id").cloned(),
                        chromosome: seqid.to_string(),
                        start,
                        end,
                        strand,
                    },
                );
            }
            t if is_known_transcript_term(t) || is_provisional_transcript(t, &attrs) => {
                let transcript_id = attrs
                    .get("ID")
                    .or_else(|| attrs.get("transcript_id"))
                    .cloned()
                    .unwrap_or_default();
                let transcript_id = transcript_id
                    .strip_prefix("transcript:")
                    .unwrap_or(&transcript_id)
                    .to_string();
                let parent = attrs.get("Parent").cloned().unwrap_or_default();
                let parent = parent.strip_prefix("gene:").unwrap_or(&parent).to_string();
                let biotype = attrs
                    .get("biotype")
                    .or_else(|| attrs.get("transcript_type"))
                    .or_else(|| attrs.get("transcript_biotype"))
                    .cloned();
                let public_id = public_transcript_id(&attrs, &transcript_id);
                let gene_id_attr = attrs
                    .get("gene_id")
                    .cloned()
                    .or_else(|| gene_id_from_dbxref(&attrs));
                let gene_name = attrs
                    .get("gene_name")
                    .filter(|n| !is_ensembl_gene_accession(n))
                    .cloned();
                let tag_str = attrs.get("tag").cloned().unwrap_or_default();
                let canonical = tag_str.contains("Ensembl_canonical");
                // RefSeq writes the tag with a space (`tag=MANE Select`), Ensembl with an
                // underscore (`tag=...,MANE_Select`): VEP's RefSeq cache has the one as it has
                // the other, so both are read.
                let mane_select = has_tag(&tag_str, "MANE_Select");
                let mane_plus_clinical = has_tag(&tag_str, "MANE_Plus_Clinical");
                let gencode_primary = tag_str.contains("gencode_primary");
                let readthrough = has_tag(&tag_str, "readthrough_transcript");

                // Parse CDS completeness flags from tags, in the order VEP writes them
                // (`cds_start_NF,cds_end_NF`).
                let mut flags = Vec::new();
                if tag_str.contains("cds_start_NF") {
                    flags.push("cds_start_NF".to_string());
                }
                if tag_str.contains("cds_end_NF") {
                    flags.push("cds_end_NF".to_string());
                }
                // Ensembl's GFF3 export names a transcript `transcript:ENST...` and carries no
                // such tag, where GENCODE's names it `ENST...` and does.
                let ensembl_export = attrs
                    .get("ID")
                    .is_some_and(|id| id.starts_with("transcript:"))
                    && flags.is_empty();
                let counterpart = ensembl_dbxref(&attrs);

                let version: Option<u32> = attrs.get("version").and_then(|v| v.parse().ok());
                let ccds = attrs.get("ccdsid").cloned();

                // Parse TSL: "1 (assigned to previous version 2)" → 1
                let tsl: Option<u8> = attrs
                    .get("transcript_support_level")
                    .and_then(|v| v.split_whitespace().next().and_then(|n| n.parse().ok()));

                // APPRIS rides in the same `tag=` list as MANE and canonical,
                // spelled `appris_principal_1` / `appris_alternative_2`. VEP
                // reports the suffix, so that is what is stored.
                let appris = appris_from_tags(&tag_str);

                transcripts.insert(
                    transcript_id.clone(),
                    GffTranscript {
                        id: transcript_id,
                        public_id,
                        parent_gene: parent,
                        gene_id_attr,
                        gene_name,
                        hgnc_id: attrs.get("hgnc_id").cloned(),
                        biotype,
                        feature_type: feature_type.to_string(),
                        source: fields[1].to_string(),
                        gbkey: attrs.get("gbkey").cloned(),
                        ncrna_class: attrs.get("ncrna_class").cloned(),
                        chromosome: seqid.to_string(),
                        start,
                        end,
                        strand,
                        canonical,
                        mane_select,
                        mane_plus_clinical,
                        gencode_primary,
                        ccds,
                        tsl,
                        appris,
                        flags,
                        version,
                        provisional: !is_known_transcript_term(feature_type),
                        readthrough,
                        ensembl_export,
                        counterpart,
                        order: {
                            transcript_order += 1;
                            transcript_order
                        },
                    },
                );
            }
            "exon" => {
                let parent = attrs.get("Parent").cloned().unwrap_or_default();
                let parent = parent
                    .strip_prefix("transcript:")
                    .unwrap_or(&parent)
                    .to_string();
                let exon_id = attrs
                    .get("ID")
                    .or_else(|| attrs.get("exon_id"))
                    .cloned()
                    .unwrap_or_default();
                let exon_id = exon_id
                    .strip_prefix("exon:")
                    .unwrap_or(&exon_id)
                    .to_string();
                let rank: u32 = attrs
                    .get("rank")
                    .or_else(|| attrs.get("exon_number"))
                    .and_then(|r| r.parse().ok())
                    .unwrap_or(0);

                exons.push(GffExon {
                    id: exon_id,
                    parent_transcript: parent,
                    start,
                    end,
                    strand,
                    phase,
                    rank,
                });
            }
            "CDS" => {
                let parent = attrs.get("Parent").cloned().unwrap_or_default();
                let parent = parent
                    .strip_prefix("transcript:")
                    .unwrap_or(&parent)
                    .to_string();
                // Ensembl VEP stops on a CDS phase that is not -1, 0, 1 or 2 (`Bad value (x) for exon
                // phase`), and reads `.` as no phase. A CDS record with a phase that is not one of
                // those is not read as phase 0 and given a reading frame it may not have.
                match parsed_phase {
                    None if !scope.reports() => {}
                    None => {
                        return Err(anyhow::anyhow!(
                            "GFF3: the CDS record {seqid}:{start}-{end} of `{parent}` has the phase \
                             `{}`, which is not 0, 1, 2 or `.`. Ensembl VEP stops on it too \
                             (`Bad value for exon phase. Should only be -1,0,1,2`). Correct the \
                             file: the phase is what says where the first codon of an incomplete \
                             CDS begins.",
                            fields[7]
                        ));
                    }
                    Some(-1) if scope.reports() => cds_without_phase += 1,
                    Some(_) => {}
                }
                // Protein ID: prefer explicit protein_id attribute (NCBI format),
                // then fall back to ID with prefix stripping (Ensembl format)
                let protein_id = attrs
                    .get("protein_id")
                    .cloned()
                    .or_else(|| {
                        attrs.get("ID").map(|id| {
                            id.strip_prefix("CDS:")
                                .or_else(|| id.strip_prefix("cds-"))
                                .unwrap_or(id)
                                .to_string()
                        })
                    })
                    .unwrap_or_default();

                let protein_version: Option<u32> =
                    attrs.get("version").and_then(|v| v.parse().ok());

                cds_features.push(GffCds {
                    parent_transcript: parent,
                    protein_id,
                    protein_version,
                    start,
                    end,
                    strand,
                    phase,
                    met_recodings: met_recodings(&attrs),
                });
            }
            _ => {}
        }
    }

    // For NCBI GFF3 format: create implicit transcripts for genes that have
    // CDS children but no transcript/mRNA children (common in bacterial genomes).
    let _genes_with_transcripts: std::collections::HashSet<String> = transcripts
        .values()
        .map(|t| t.parent_gene.clone())
        .collect();

    for cds in &cds_features {
        let parent = &cds.parent_transcript;
        // If the CDS parent is a gene (not a transcript), create an implicit transcript
        if !transcripts.contains_key(parent) && genes.contains_key(parent) {
            // Strip "gene-" prefix if present (NCBI format)
            let gene_id = parent.strip_prefix("gene-").unwrap_or(parent);
            let gene = &genes[parent];
            let implicit_tid = format!("{}_t1", gene_id);
            if !transcripts.contains_key(&implicit_tid) {
                transcripts.insert(
                    implicit_tid.clone(),
                    GffTranscript {
                        public_id: implicit_tid.clone(),
                        id: implicit_tid,
                        parent_gene: parent.clone(),
                        gene_id_attr: None,
                        gene_name: None,
                        hgnc_id: None,
                        biotype: Some(gene.biotype.clone()),
                        feature_type: "gene".to_string(),
                        source: String::new(),
                        gbkey: None,
                        ncrna_class: None,
                        chromosome: gene.chromosome.clone(),
                        start: gene.start,
                        end: gene.end,
                        strand: gene.strand,
                        canonical: true,
                        mane_select: false,
                        mane_plus_clinical: false,
                        gencode_primary: false,
                        ccds: None,
                        tsl: None,
                        appris: None,
                        flags: vec![],
                        version: None,
                        // Synthesised from a real CDS, so it is confirmed by
                        // construction; the implicit-exon step below gives it
                        // exons too.
                        provisional: false,
                        readthrough: false,
                        ensembl_export: false,
                        counterpart: None,
                        order: {
                            transcript_order += 1;
                            transcript_order
                        },
                    },
                );
            }
        }
    }

    // Remap CDS features whose parent is a gene to the implicit transcript
    for cds in &mut cds_features {
        let parent = &cds.parent_transcript;
        if !transcripts.contains_key(parent) {
            // Try with gene- prefix stripped
            let gene_id = parent.strip_prefix("gene-").unwrap_or(parent);
            let implicit_tid = format!("{}_t1", gene_id);
            if transcripts.contains_key(&implicit_tid) {
                cds.parent_transcript = implicit_tid;
            }
        }
    }

    // Create implicit exons for CDS features under implicit transcripts
    // that have no corresponding exon (bacterial genomes where CDS = exon)
    {
        let exon_parents: std::collections::HashSet<&str> =
            exons.iter().map(|e| e.parent_transcript.as_str()).collect();
        let implicit_exons: Vec<GffExon> = cds_features
            .iter()
            .filter(|cds| {
                cds.parent_transcript.ends_with("_t1")
                    && !exon_parents.contains(cds.parent_transcript.as_str())
            })
            .map(|cds| GffExon {
                id: format!("exon_{}_{}_{}", cds.parent_transcript, cds.start, cds.end),
                parent_transcript: cds.parent_transcript.clone(),
                start: cds.start,
                end: cds.end,
                strand: cds.strand,
                phase: cds.phase,
                rank: 0,
            })
            .collect();
        exons.extend(implicit_exons);
    }

    // Pre-index exons and CDS by parent transcript for O(1) lookup per transcript.
    // This replaces the O(T*E) nested scan in the assembly loop.
    let mut exons_by_tx: HashMap<String, Vec<GffExon>> = HashMap::new();
    for exon in exons {
        exons_by_tx
            .entry(exon.parent_transcript.clone())
            .or_default()
            .push(exon);
    }
    let mut cds_by_tx: HashMap<String, Vec<GffCds>> = HashMap::new();
    for cds in cds_features {
        cds_by_tx
            .entry(cds.parent_transcript.clone())
            .or_default()
            .push(cds);
    }

    // Confirm or discard the records admitted on structure alone. What makes a
    // record a transcript is that a spliced feature hangs off it, and that is
    // not known until the whole file has been read - hence the two passes.
    //
    // Both exons and CDS count. Requiring exons alone would re-close the
    // allowlist for the case this rule exists to open: a file that names its
    // transcripts with an SO term not in `is_known_transcript_term` *and*
    // describes them with CDS records only. The implicit-exon step above cannot
    // rescue those, because it fires only for the `_t1` transcripts it
    // synthesised itself, so such a transcript would be admitted here and then
    // dropped - taking every consequence call at that locus with it, which is
    // exactly the failure the provisional rule was added to prevent.
    //
    // A record that carries neither is annotation, not a transcript: reading one
    // as a transcript invents a zero-exon phantom that VEP has no counterpart
    // for, which then reaches the output as its own CSQ entry, inflates the
    // "Loaded N transcripts" count, is written to the cache, and competes in
    // `--pick`. Records matched by a known SO term are untouched here, so
    // nothing that parsed before this rule existed can be dropped by it.
    transcripts.retain(|tid, tr| {
        !tr.provisional
            || exons_by_tx.contains_key(tid.as_str())
            || cds_by_tx.contains_key(tid.as_str())
    });

    // A record that hangs off a transcript is a part of it, not another one: the mature `miRNA`
    // of a RefSeq precursor (`ID=rna-MIR155`, `Parent=rna-NR_030784.1`) is where in the precursor
    // the miRNA is, and neither Ensembl VEP's `--gff` reader nor its RefSeq cache has a transcript
    // of it. The parent is looked up after the whole file is read, because nothing promises it
    // comes first.
    let transcript_ids: std::collections::HashSet<String> = transcripts.keys().cloned().collect();
    transcripts.retain(|_, tr| !transcript_ids.contains(&tr.parent_gene));

    // Build transcripts
    let mut result = Vec::with_capacity(transcripts.len());
    // The transcripts of each RefSeq gene, for [`derive_refseq_canonical`]: the gene, and where
    // each of its transcripts is in `result` and what it was read from.
    let mut refseq_genes: HashMap<&str, RefseqGene<'_>> = HashMap::new();
    let empty_exons: Vec<GffExon> = Vec::new();
    let empty_cds: Vec<GffCds> = Vec::new();
    // The transcripts left out because two of their exons overlap, with the two.
    let mut overlapping: Vec<OverlappingExons> = Vec::new();

    for (tid, gff_tr) in &transcripts {
        let gene = genes.get(&gff_tr.parent_gene);
        let gene_model = gene
            .map(|g| {
                let (symbol_source, hgnc_id) = g.symbol_origin();
                Gene {
                    stable_id: Arc::from(gene_public_id(gff_tr, g).as_str()),
                    symbol: g.symbol.as_deref().map(Arc::from),
                    symbol_source,
                    hgnc_id,
                    biotype: Arc::from(g.biotype.as_str()),
                    chromosome: Arc::from(g.chromosome.as_str()),
                    start: g.start,
                    end: g.end,
                    strand: g.strand,
                }
            })
            .unwrap_or_else(|| {
                // No gene record, so the transcript's own `gene_name` and `hgnc_id` are all
                // there is, which is where Ensembl VEP's `--gff` reader looks first.
                let (symbol_source, hgnc_id) =
                    hgnc_origin(gff_tr.gene_name.as_deref(), gff_tr.hgnc_id.as_deref());
                Gene {
                    stable_id: Arc::from(
                        gff_tr
                            .gene_id_attr
                            .as_deref()
                            .unwrap_or(gff_tr.parent_gene.as_str()),
                    ),
                    symbol: gff_tr.gene_name.as_deref().map(Arc::from),
                    symbol_source,
                    hgnc_id,
                    biotype: Arc::from("unknown"),
                    chromosome: Arc::from(gff_tr.chromosome.as_str()),
                    start: gff_tr.start,
                    end: gff_tr.end,
                    strand: gff_tr.strand,
                }
            });

        // Collect exons for this transcript (O(1) lookup via pre-indexed map)
        let mut tr_exons: Vec<Exon> = exons_by_tx
            .get(tid.as_str())
            .unwrap_or(&empty_exons)
            .iter()
            .map(|e| Exon {
                stable_id: e.id.clone(),
                start: e.start,
                end: e.end,
                strand: e.strand,
                phase: e.phase,
                end_phase: -1,
                rank: e.rank,
            })
            .collect();

        // Sort exons by position
        match gff_tr.strand {
            Strand::Forward => tr_exons.sort_by_key(|e| e.start),
            Strand::Reverse => tr_exons.sort_by_key(|e| std::cmp::Reverse(e.start)),
        }

        // Exons that overlap have no cDNA position to be mapped to: a base would be in two of
        // them. Checked on Ensembl VEP 116.3: where the exons carry no `rank`, as RefSeq's do, it
        // leaves the transcript out with a warning (`Failed to add exon to transcript`); where they
        // do, as Ensembl's do, it keeps the transcript, calls a coding base `5_prime_UTR_variant,
        // 3_prime_UTR_variant` and stops with an exception (`First part of exon maps into gap`)
        // under `--hgvs`. 0 of the 509,650 transcripts of Ensembl 115's GFF3 have any, so this is
        // a damaged file, and the transcript is left out with a warning, never given a spliced
        // sequence built over two copies of the bases its exons share.
        if let Some((a, b)) = first_overlap(&tr_exons) {
            overlapping.push((gff_tr.public_id.clone(), a, b));
            continue;
        }

        // Assign ranks if not set
        for (i, exon) in tr_exons.iter_mut().enumerate() {
            if exon.rank == 0 {
                exon.rank = (i + 1) as u32;
            }
        }

        // Collect CDS features for this transcript (O(1) lookup via pre-indexed map)
        let tr_cds_owned = cds_by_tx.get(tid.as_str()).unwrap_or(&empty_cds);
        let tr_cds: Vec<&GffCds> = tr_cds_owned.iter().collect();

        // Find the phase of the first CDS in transcript order and convert to Ensembl phase.
        // GFF3 phase → Ensembl phase: 0→0, 1→2, 2→1
        // Ensembl phase on the starting exon indicates how many bases from the
        // previous exon are needed to complete the first codon. For incomplete CDS
        // (cds_start_NF), this means the CDS numbering should account for those
        // "missing" bases, effectively shifting cdna_coding_start earlier.
        let first_cds_ensembl_phase: u64 = if !tr_cds.is_empty() {
            let gff_phase = match gff_tr.strand {
                Strand::Forward => tr_cds
                    .iter()
                    .min_by_key(|c| c.start)
                    .map(|c| c.phase)
                    .unwrap_or(0),
                Strand::Reverse => tr_cds
                    .iter()
                    .max_by_key(|c| c.end)
                    .map(|c| c.phase)
                    .unwrap_or(0),
            };
            // `-1`, which is no phase (`.`), is a CDS that starts whole, as Ensembl VEP reads it; a
            // sentinel taken for a count of bases to pad with was `u64::MAX` of them
            match gff_phase {
                1 => 2,
                2 => 1,
                _ => 0,
            }
        } else {
            0
        };

        let translation = if !tr_cds.is_empty() {
            let protein_id = tr_cds[0].protein_id.clone();
            let cds_start = tr_cds.iter().map(|c| c.start).min().unwrap();
            let cds_end = tr_cds.iter().map(|c| c.end).max().unwrap();

            // genomic_start/end always refer to the min/max genomic coords
            let genomic_start = cds_start;
            let genomic_end = cds_end;

            // For translation: "start" means start of translation in transcript order
            // Forward: translation starts at cds_start, ends at cds_end
            // Reverse: translation starts at cds_end, ends at cds_start
            let (tl_start_pos, tl_end_pos) = match gff_tr.strand {
                Strand::Forward => (cds_start, cds_end),
                Strand::Reverse => (cds_end, cds_start),
            };

            let start_exon_rank = tr_exons
                .iter()
                .find(|e| tl_start_pos >= e.start && tl_start_pos <= e.end)
                .map(|e| e.rank)
                .unwrap_or(1);
            let end_exon_rank = tr_exons
                .iter()
                .find(|e| tl_end_pos >= e.start && tl_end_pos <= e.end)
                .map(|e| e.rank)
                .unwrap_or(1);

            let start_exon = tr_exons.iter().find(|e| e.rank == start_exon_rank);
            let end_exon = tr_exons.iter().find(|e| e.rank == end_exon_rank);

            let start_offset = start_exon
                .map(|e| match gff_tr.strand {
                    Strand::Forward => tl_start_pos.saturating_sub(e.start),
                    Strand::Reverse => e.end.saturating_sub(tl_start_pos),
                })
                .unwrap_or(0);
            let end_offset = end_exon
                .map(|e| match gff_tr.strand {
                    Strand::Forward => tl_end_pos.saturating_sub(e.start),
                    Strand::Reverse => e.end.saturating_sub(tl_end_pos),
                })
                .unwrap_or(0);

            Some(Translation {
                stable_id: protein_id,
                genomic_start,
                genomic_end,
                start_exon_rank,
                start_exon_offset: start_offset,
                end_exon_rank,
                end_exon_offset: end_offset,
            })
        } else {
            None
        };

        // Compute cDNA coding positions
        let (cdna_coding_start, cdna_coding_end) = if let Some(ref tl) = translation {
            let mut cdna_pos = 0u64;
            let mut cs = None;
            let mut ce = None;

            // tr_exons already sorted by position at line 325-328 above
            for exon in &tr_exons {
                let exon_len = exon.end - exon.start + 1;
                match gff_tr.strand {
                    Strand::Forward => {
                        if cs.is_none()
                            && tl.genomic_start >= exon.start
                            && tl.genomic_start <= exon.end
                        {
                            cs = Some(cdna_pos + (tl.genomic_start - exon.start) + 1);
                        }
                        if ce.is_none()
                            && tl.genomic_end >= exon.start
                            && tl.genomic_end <= exon.end
                        {
                            ce = Some(cdna_pos + (tl.genomic_end - exon.start) + 1);
                        }
                    }
                    Strand::Reverse => {
                        if cs.is_none()
                            && tl.genomic_end >= exon.start
                            && tl.genomic_end <= exon.end
                        {
                            cs = Some(cdna_pos + (exon.end - tl.genomic_end) + 1);
                        }
                        if ce.is_none()
                            && tl.genomic_start >= exon.start
                            && tl.genomic_start <= exon.end
                        {
                            ce = Some(cdna_pos + (exon.end - tl.genomic_start) + 1);
                        }
                    }
                }
                cdna_pos += exon_len;
            }
            // Note: first_cds_ensembl_phase is stored on the Transcript and
            // applied in cdna_to_cds() to account for incomplete CDS starts.

            (cs, ce)
        } else {
            (None, None)
        };

        // `transl_except=(pos:...,aa:Met)` on the first codon: the annotation reads a start that is
        // not `ATG` as Met, which is the one recoding that changes what VEP calls the reference.
        let initiator_met = first_cds_ensembl_phase == 0 && {
            let first_codon = match gff_tr.strand {
                Strand::Forward => tr_cds.iter().map(|c| c.start).min().map(|s| (s, s + 2)),
                // a CDS that ends in base 1 or 2 has no codon that fits in front of it
                Strand::Reverse => tr_cds
                    .iter()
                    .map(|c| c.end)
                    .max()
                    .and_then(|e| e.checked_sub(2).map(|s| (s, e))),
            };
            first_codon.is_some_and(|span| tr_cds.iter().any(|c| c.met_recodings.contains(&span)))
        };

        if let Some(g) = gene.filter(|g| g.entrez_gene_id.is_some()) {
            refseq_genes
                .entry(g.id.as_str())
                .or_insert_with(|| RefseqGene {
                    gene: g,
                    transcripts: Vec::new(),
                })
                .transcripts
                .push((result.len(), gff_tr));
        }

        result.push(Transcript {
            stable_id: Arc::from(gff_tr.public_id.as_str()),
            version: gff_tr.version,
            gene: gene_model,
            biotype: Arc::from(transcript_biotype(gff_tr, gene).as_str()),
            chromosome: Arc::from(gff_tr.chromosome.as_str()),
            start: gff_tr.start,
            end: gff_tr.end,
            strand: gff_tr.strand,
            exons: tr_exons,
            translation,
            cdna_coding_start,
            cdna_coding_end,
            coding_region_start: tr_cds.iter().map(|c| c.start).min(),
            coding_region_end: tr_cds.iter().map(|c| c.end).max(),
            spliced_seq: None,
            translateable_seq: None,
            peptide: None,
            canonical: gff_tr.canonical,
            mane_select: gff_tr.mane_select.then(|| mane_accession(gff_tr)),
            mane_plus_clinical: gff_tr.mane_plus_clinical.then(|| mane_accession(gff_tr)),
            tsl: gff_tr.tsl,
            appris: gff_tr.appris.clone(),
            ccds: gff_tr.ccds.clone(),
            protein_id: tr_cds.first().map(|c| c.protein_id.clone()),
            // The version of the first CDS record, which is where Ensembl's GFF3 puts a protein's
            // (`protein_id=ENSP00000363557;version=3`), and 1 where it has none or says 0: Ensembl
            // VEP 116 reads it so (`$ordered_cdss->[0]->{attributes}->{version} || 1`). VEP 115
            // gave every translation version 1, and so did this, which put `ENSP….1` in front of
            // the `HGVSp` of one protein in six of Ensembl 115's: 184 of the 844 `HGVSp` rows of
            // GIAB HG002 differed from VEP 116.3 in that suffix and nothing else.
            protein_version: tr_cds
                .first()
                .map(|c| c.protein_version.filter(|&v| v != 0).unwrap_or(1)),
            swissprot: vec![],
            trembl: vec![],
            uniparc: vec![],
            refseq_id: None,
            source: Some("GFF3".into()),
            gencode_primary: gff_tr.gencode_primary,
            flags: gff_tr.flags.clone(),
            codon_table_start_phase: first_cds_ensembl_phase,
            initiator_met,
            cds_flags_from_sequence: gff_tr.ensembl_export,
            readthrough: gff_tr.readthrough,
        });
    }

    let Derived {
        partial_genes,
        decided_by_file_order,
    } = derive_refseq_canonical(&mut result, &refseq_genes, scope);
    if scope.reports() && decided_by_file_order > 0 {
        warn_if_equal_transcripts_were_sorted_by_text(&refseq_genes, decided_by_file_order);
    }

    if cds_without_phase > 0 {
        eprintln!(
            "warning: {cds_without_phase} CDS record(s) of the GFF3 have no phase (`.` or `-1`) and are read \
             as phase 0, a coding sequence that starts with a whole codon, as Ensembl VEP reads them"
        );
    }
    if scope.reports() && !overlapping.is_empty() {
        // the map the transcripts come out of has no order
        overlapping.sort();
        let shown: Vec<String> = overlapping
            .iter()
            .take(5)
            .map(|(id, a, b)| format!("{id} (exons {}-{} and {}-{})", a.0, a.1, b.0, b.1))
            .collect();
        eprintln!(
            "warning: {} transcript(s) of the GFF3 have exons that overlap and are left out, as Ensembl \
             VEP leaves them out: {}{}",
            overlapping.len(),
            shown.join(", "),
            if overlapping.len() > shown.len() {
                format!(" and {} more", overlapping.len() - shown.len())
            } else {
                String::new()
            }
        );
    }

    // HashMap iteration order is randomized per process, so sort by stable_id
    // to make cache serialization bit-for-bit reproducible across builds.
    result.sort_by(|a, b| {
        a.stable_id
            .cmp(&b.stable_id)
            .then_with(|| a.chromosome.cmp(&b.chromosome))
            .then_with(|| a.start.cmp(&b.start))
            .then_with(|| a.end.cmp(&b.end))
    });

    Ok(Parsed {
        transcripts: result,
        partial_genes,
    })
}

/// Whether a `tag=` list names `wanted`, spelling aside: RefSeq writes `MANE Select` and Ensembl
/// `MANE_Select`.
fn has_tag(tag_str: &str, wanted: &str) -> bool {
    tag_str
        .split(',')
        .any(|tag| tag.trim().replace(' ', "_") == wanted)
}

/// The NCBI Gene id a record's `Dbxref` gives when it gives exactly one
/// (`Dbxref=GeneID:7157,HGNC:HGNC:11998`), which is when Ensembl VEP's RefSeq cache names the
/// gene's symbol source `EntrezGene` (`prefetch_gene_ids`: `scalar(@entries) eq 1`).
fn sole_gene_id_from_dbxref(attrs: &HashMap<String, String>) -> Option<String> {
    let dbxref = attrs.get("dbxref").or_else(|| attrs.get("Dbxref"))?;
    let mut ids = dbxref
        .split(',')
        .filter_map(|pair| pair.strip_prefix("GeneID:"));
    let first = ids.next()?;
    ids.next().is_none().then(|| first.to_string())
}

/// The Ensembl transcript a RefSeq MANE record pairs with: `Dbxref=Ensembl:ENST00000618007.5,...`.
/// VEP's RefSeq cache writes it as the transcript's `MANE_SELECT`.
fn ensembl_dbxref(attrs: &HashMap<String, String>) -> Option<String> {
    let dbxref = attrs.get("dbxref").or_else(|| attrs.get("Dbxref"))?;
    dbxref
        .split(',')
        .find_map(|pair| pair.strip_prefix("Ensembl:"))
        .map(str::to_string)
}

/// What a MANE transcript is called in the `MANE_SELECT` and `MANE_PLUS_CLINICAL` columns: the
/// Ensembl transcript a RefSeq record pairs with, which is what VEP's RefSeq cache holds, and for
/// a record that says nothing of one the transcript's own accession.
///
/// Ensembl VEP's Ensembl cache holds the RefSeq accession instead (`NM_001754.5` on an `ENST`
/// row), which an Ensembl GFF3 does not carry; there this is the transcript's own, as it has
/// always been (`docs/VEP_DIVERGENCE.md`).
fn mane_accession(transcript: &GffTranscript) -> String {
    if let Some(counterpart) = &transcript.counterpart {
        return counterpart.clone();
    }
    match transcript.version {
        Some(v) => format!("{}.{}", transcript.public_id, v),
        None => transcript.public_id.clone(),
    }
}

/// Where Ensembl says a gene's symbol is from, in the `description` it ends with:
/// `... [Source:HGNC Symbol;Acc:HGNC:11998]` is the label of the database (as Ensembl's
/// `external_db` table displays it) and the accession in it.
fn described_source(description: &str) -> Option<(&str, &str)> {
    let rest = description.rsplit_once("[Source:")?.1;
    let (label, rest) = rest.split_once(";Acc:")?;
    Some((label, rest.strip_suffix(']')?))
}

/// The `transl_except` recodings to Met of a CDS record, as genomic spans:
/// `transl_except=(pos:complement(40552344..40552346),aa:Met)`.
///
/// Only Met is kept: it is the one that changes what VEP calls the reference (a start that is not
/// `ATG` read as Met), and a `Sec` is read through by `resolve_readthrough_selenocysteine` from the
/// CDS alone. A position that is not one plain `start..end` (a `join`) is skipped.
fn met_recodings(attrs: &HashMap<String, String>) -> Vec<(u64, u64)> {
    let Some(value) = attrs.get("transl_except") else {
        return Vec::new();
    };
    value
        .split("),(")
        .filter_map(|item| {
            let item = item.trim_start_matches('(').trim_end_matches(')');
            let (pos, aa) = item.split_once(",aa:")?;
            let pos = pos.strip_prefix("pos:")?;
            let pos = pos
                .strip_prefix("complement(")
                .map_or(pos, |p| p.trim_end_matches(')'));
            let (start, end) = pos.split_once("..")?;
            (aa == "Met").then_some((start.parse().ok()?, end.parse().ok()?))
        })
        .collect()
}

/// Mark the canonical transcript of each RefSeq gene, which a RefSeq GFF3 never does: Ensembl's
/// `Ensembl_canonical` tag has no RefSeq counterpart, and Ensembl VEP's RefSeq cache takes the flag
/// from its database (`gene.canonical_transcript_id`), whose rules are not in VEP.
///
/// What the cache holds, read for chr21 and chr22 (3,038 NM_ and NR_ transcripts of 1,099 genes),
/// is:
///
/// - the MANE Select transcript, where the gene has one: 640 genes of 640;
/// - otherwise the transcript that spans the most of the genome, and of equally long ones the
///   first in the file (the one the database loaded first): 451 genes of 455. 366 of those genes
///   have one transcript; of the 89 with more, the cache's is the longest-spanning in 85 and the
///   first of those in the file in all 85. The other four genes, and four that have no canonical
///   transcript in the cache at all (coding genes whose transcripts are all `RefSeq Select`), are
///   not explained by anything in the file. Neither length of the transcript's exons nor of its
///   CDS does better than the span (63 and 52 of 89), and neither does the `RefSeq Select` tag.
///
/// The span rule is a judgement over *all* of a gene's transcripts, so it is made for a gene the
/// lines hold whole: every gene of a whole file, and of a tabix read the ones one of its intervals
/// holds. For a gene across the edge of an interval the transcripts that were read are not the
/// gene's, and the longest of them is not the longest of the gene: marking it would put `CANONICAL`
/// on a transcript the cache does not, which is a plausible wrong answer, where leaving it empty is
/// a missing one, and which of two equally long ones comes first in the file is not known from the
/// ones that were read. Such a gene is handed back ([`Parsed::partial_genes`]) for the caller to read
/// whole, which is how a tabix read comes to give the flag a read of the whole file gives. The MANE
/// Select tag is the transcript's own, so a gene with one among the transcripts that were read is
/// settled by it, wherever the gene's span is.
///
/// Of equally long transcripts the first in the file is marked, and which that is depends on how
/// the file was sorted: NCBI's order is the cache's for 48 of the 49 genes of chromosomes 21 and 22
/// that have a tie for the longest, a stable sort (`sort -s`) by position keeps it, and a plain
/// `sort -k1,1 -k4,4n -k5,5n` puts them in the order of their text and changes the pick of 25 of the
/// 49. The genes it was decided for are counted for [`warn_if_equal_transcripts_were_sorted_by_text`].
///
/// A gene one of whose transcripts is tagged `Ensembl_canonical` is left as it is.
fn derive_refseq_canonical(
    result: &mut [Transcript],
    genes: &HashMap<&str, RefseqGene<'_>>,
    scope: Scope<'_>,
) -> Derived {
    let mut derived = Derived {
        partial_genes: Vec::new(),
        decided_by_file_order: 0,
    };
    for RefseqGene { gene, transcripts } in genes.values() {
        if transcripts.iter().any(|(_, t)| t.canonical) {
            continue;
        }
        let span = |t: &GffTranscript| t.end - t.start + 1;
        let mane = transcripts
            .iter()
            .filter(|(_, t)| t.mane_select)
            .min_by_key(|(_, t)| t.order);
        let (start, end) = transcripts
            .iter()
            .fold((gene.start, gene.end), |(s, e), (_, t)| {
                (s.min(t.start), e.max(t.end))
            });
        let pick = if mane.is_some() {
            mane
        } else if scope.holds_all_of(&gene.chromosome, start, end) {
            let longest = transcripts.iter().map(|(_, t)| span(t)).max();
            let tied = transcripts
                .iter()
                .filter(|(_, t)| Some(span(t)) == longest)
                .count();
            derived.decided_by_file_order += usize::from(tied > 1);
            transcripts
                .iter()
                .max_by(|(_, a), (_, b)| span(a).cmp(&span(b)).then_with(|| b.order.cmp(&a.order)))
        } else {
            derived.partial_genes.push(PartialGene {
                chromosome: gene.chromosome.clone(),
                start,
                end,
                members: transcripts
                    .iter()
                    .map(|(i, _)| TranscriptKey::of(&result[*i]))
                    .collect(),
            });
            None
        };
        if let Some(&(index, _)) = pick {
            result[index].canonical = true;
        }
    }
    derived
}

/// What [`derive_refseq_canonical`] left to the caller.
struct Derived {
    partial_genes: Vec<PartialGene>,
    /// Genes with no MANE Select transcript whose longest transcript is one of several of that
    /// span, which the order of the file decides.
    decided_by_file_order: usize,
}

/// What `sort` compares two records of the same start and end by, which comes after them in the line.
fn text_key(t: &GffTranscript) -> (&str, &str, &str) {
    (t.source.as_str(), t.feature_type.as_str(), t.id.as_str())
}

/// How many groups of transcripts of one gene that have the same start and end there are, and in
/// how many of them the transcripts are in the order of their text (source, type, ID), which is
/// the order a `sort` that is not stable leaves records of one start and end in. In NCBI's own file
/// that is 122 of the 505 groups of chromosomes 21 and 22, and after a stable sort by position the
/// same 122; after `sort -k1,1 -k4,4n -k5,5n` it is 505 of 505, in the C locale and in en_US.
fn equal_transcripts_in_text_order(genes: &HashMap<&str, RefseqGene<'_>>) -> (usize, usize) {
    let (mut groups, mut in_text_order) = (0, 0);
    for RefseqGene { transcripts, .. } in genes.values() {
        let mut ordered: Vec<&GffTranscript> = transcripts.iter().map(|(_, t)| *t).collect();
        ordered.sort_by_key(|t| (t.start, t.end, t.order));
        for group in ordered.chunk_by(|a, b| (a.start, a.end) == (b.start, b.end)) {
            if group.len() < 2 {
                continue;
            }
            groups += 1;
            in_text_order += usize::from(group.windows(2).all(|w| text_key(w[0]) < text_key(w[1])));
        }
    }
    (groups, in_text_order)
}

/// Say so when the order of the file does not look like the order NCBI wrote, and the order is what
/// decided a gene's canonical transcript.
///
/// Of the transcripts of one gene that have the same start and end, a sort that is not stable
/// leaves the order of their text, and nothing in the file says that it was done. A few groups in
/// that order may be luck (half of the pairs are), so this needs 20 of them and nine in ten.
fn warn_if_equal_transcripts_were_sorted_by_text(
    genes: &HashMap<&str, RefseqGene<'_>>,
    decided_by_file_order: usize,
) {
    let (groups, in_text_order) = equal_transcripts_in_text_order(genes);
    if let Some(warning) = text_order_warning(groups, in_text_order, decided_by_file_order) {
        eprintln!("{warning}");
    }
}

fn text_order_warning(
    groups: usize,
    in_text_order: usize,
    decided_by_file_order: usize,
) -> Option<String> {
    (groups >= 20 && in_text_order * 10 >= groups * 9).then(|| {
        format!(
            "warning: in this GFF3 the transcripts of a gene that have the same start and end are in the \
             order of their text ({in_text_order} of {groups} such groups), which is how `sort` leaves them \
             without `-s` and not how NCBI wrote them. For {decided_by_file_order} genes the longest \
             transcript is one of several of one span, and the first of them in the file is marked as \
             canonical, which in NCBI's order is the one Ensembl VEP's RefSeq cache marks (48 of 49 genes of \
             chromosomes 21 and 22): the flag may differ from the cache's for some of these. Sort a copy of \
             NCBI's file with `sort -s -k1,1 -k4,4n`, which keeps their order, to avoid that"
        )
    })
}

/// A RefSeq gene and the transcripts of it that were read.
struct RefseqGene<'a> {
    gene: &'a GffGene,
    /// Where each is in the transcripts that are returned, and what it was read from.
    transcripts: Vec<(usize, &'a GffTranscript)>,
}

/// What the output calls a transcript: its `transcript_id` attribute, and its ID where it has none,
/// with a leading `gene:` or `transcript:` taken off. That is how Ensembl VEP names it
/// (`_create_transcript`, `BaseGXF.pm`), and it is what makes a RefSeq record `NM_000001.3` and
/// not `rna-NM_000001.3`. A record with no `transcript_id` keeps its ID as it is: NCBI's tRNA
/// records have none, and VEP calls one `rna-TRG-GCC1-5`.
fn public_transcript_id(attrs: &HashMap<String, String>, id: &str) -> String {
    let named = attrs.get("transcript_id").map_or(id, String::as_str);
    ["gene:", "transcript:"]
        .iter()
        .find_map(|prefix| named.strip_prefix(prefix))
        .unwrap_or(named)
        .to_string()
}

/// The `GeneID` of a record's `Dbxref` (`Dbxref=GeneID:100189284,HGNC:HGNC:34850`), which is how
/// NCBI says what gene a transcript is of, and so what Ensembl VEP calls the gene (`_add_identifiers`).
fn gene_id_from_dbxref(attrs: &HashMap<String, String>) -> Option<String> {
    let dbxref = attrs.get("dbxref").or_else(|| attrs.get("Dbxref"))?;
    dbxref.split(',').find_map(|pair| {
        let (key, value) = pair.split_once(':')?;
        (key == "GeneID").then(|| value.split(':').next().unwrap_or(value).to_string())
    })
}

/// What the output calls a gene, in the order Ensembl VEP looks (`_add_identifiers`): the `gene_id`
/// or the Dbxref `GeneID` of its transcript, then its own record's `gene_id`, then its ID. An NCBI
/// gene is `100189284` and not `gene-TRG-GCC1-5`; an Ensembl one is the same by any of them.
fn gene_public_id(transcript: &GffTranscript, gene: &GffGene) -> String {
    transcript
        .gene_id_attr
        .clone()
        .or_else(|| gene.gene_id_attr.clone())
        .unwrap_or_else(|| gene.id.clone())
}

/// A transcript's biotype as Ensembl VEP gets it (`_record_get_biotype`, `GFF.pm`): the one the
/// record states, and for a record that does not (RefSeq's) a guess from its SO term and what
/// else it says: an mRNA is `protein_coding`, an ncRNA is its `ncrna_class`, a `V_gene_segment`
/// is `IG_V_gene`, a transcript of a gene described as a microRNA is a `miRNA`, and any other
/// is its `gbkey` (`ncRNA` for an lnc_RNA, `misc_RNA`, `rRNA`, `tRNA`).
///
/// Where none of that says anything VEP drops the transcript with a warning. This keeps it, named
/// by its SO term as it always was: a transcript fastVEP annotates and VEP does not is a row
/// more, and a transcript it drops is a consequence lost.
fn transcript_biotype(transcript: &GffTranscript, gene: Option<&GffGene>) -> String {
    if let Some(stated) = &transcript.biotype {
        return stated.clone();
    }
    let kind = transcript.feature_type.to_ascii_lowercase();
    // Ensembl's RefSeq cache names some RefSeq transcripts differently from VEP's `--gff` reader
    // (`lncRNA` for what it guesses `ncRNA`); see `refseq_biotype` for which.
    if let Some(biotype) = gene.and_then(|g| refseq_biotype(&kind, g)) {
        return biotype;
    }
    let guessed = if kind == "mrna" {
        Some("protein_coding".to_string())
    } else if kind == "ncrna" {
        transcript.ncrna_class.clone()
    } else if let Some(segment) = kind
        .strip_suffix("_gene_segment")
        .filter(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_lowercase()))
    {
        Some(format!("IG_{}_gene", segment.to_ascii_uppercase()))
    } else if gene
        .and_then(|g| g.description.as_deref())
        .is_some_and(|d| d.starts_with("microRNA"))
    {
        Some("miRNA".to_string())
    } else {
        transcript.gbkey.clone()
    };
    guessed.unwrap_or_else(|| transcript.feature_type.clone())
}

/// The biotype Ensembl VEP's RefSeq cache gives a RefSeq transcript, where it differs from what
/// VEP's `--gff` reader guesses (`transcript_biotype`): the `gene_biotype` of its gene, except
/// that a non-coding transcript of a protein-coding gene is `misc_RNA`.
///
/// Read for chr21 and chr22, where the cache holds 3,038 NM_ and NR_ transcripts, by the SO term
/// of the record and the `gene_biotype` of its gene:
///
/// | record | `gene_biotype` | cache | `--gff` guesses |
/// |---|---|---|---|
/// | `mRNA` (2,199) | `protein_coding` | `protein_coding` | the same |
/// | `lnc_RNA` (503) | `lncRNA` | `lncRNA` | `ncRNA` |
/// | `primary_transcript` (75) | `miRNA` | `miRNA` | the same |
/// | `transcript` (168) | `protein_coding` | `misc_RNA` | the same |
/// | `transcript` (67) | `transcribed_pseudogene` | `transcribed_pseudogene` | `misc_RNA` |
/// | `rRNA` (12) | `rRNA` | `rRNA` | the same |
/// | `snRNA` (1) | `snRNA` | `snRNA` | `ncRNA` |
/// | `snoRNA` (13) | `snoRNA` | `snoRNA` | `ncRNA` |
///
/// Those are the pairs read here, and nothing else is: the other `gene_biotype` values RefSeq
/// has (`other`, `tRNA`, `scRNA`, `antisense_RNA`, `vault_RNA`, ...) are not on those chromosomes,
/// so what the cache calls their transcripts has not been measured, and they keep the name
/// `--gff` gives them. Only a gene that states `gene_biotype` and has an NCBI gene id is read
/// this way.
fn refseq_biotype(kind: &str, gene: &GffGene) -> Option<String> {
    if !gene.biotype_stated || gene.entrez_gene_id.is_none() {
        return None;
    }
    match (kind, gene.biotype.as_str()) {
        ("lnc_rna", "lncRNA")
        | ("primary_transcript", "miRNA")
        | ("transcript", "transcribed_pseudogene")
        | ("rrna", "rRNA")
        | ("snrna", "snRNA")
        | ("snorna", "snoRNA") => Some(gene.biotype.clone()),
        ("transcript", "protein_coding") => Some("misc_RNA".to_string()),
        _ => None,
    }
}

/// True when a GFF3 record carries a gene, whichever SO term the file uses.
///
/// Ensembl types non-coding loci `ncRNA_gene` and pseudogene loci
/// `pseudogene`, keeping plain `gene` for protein-coding ones, and adds
/// subtypes as new biotypes appear. Matching only `gene`/`pseudogene` dropped
/// every `ncRNA_gene` record, so lncRNA/miRNA/snRNA transcripts fell back to a
/// gene synthesised from the transcript's `Parent`: right stable ID, no symbol
/// and biotype "unknown". That is why SYMBOL came out empty where VEP printed
/// WASH7P (#98). Match the whole `*_gene` family instead; the V/D/J/C
/// `*_gene_segment` transcript types end in `_segment` and are not caught.
fn is_gene_feature(feature_type: &str) -> bool {
    matches!(feature_type, "gene" | "pseudogene") || feature_type.ends_with("_gene")
}

/// Biotype to assume for a gene record with no `biotype`/`gene_biotype`.
///
/// Only reached when the file omits the attribute; every gene record in
/// Ensembl GRCh38.115 and RefSeq GRCh38.p14 carries one, so this is the path
/// for sparser sources rather than the common case.
///
/// A bare `gene` in a file that omits the attribute (NCBI) is almost always
/// protein-coding. Every other SO term in the `*_gene` family already names its
/// own biotype, so dropping the suffix is both the answer and the reason:
/// `ncRNA_gene` -> `ncRNA`, `miRNA_gene` -> `miRNA`,
/// `transposable_element_gene` -> `transposable_element`. Defaulting those to
/// protein_coding - which is what a fixed fallback did before they were read at
/// all - would mislabel every non-coding locus. `pseudogene` has no `_gene`
/// suffix and stays as it is.
fn default_gene_biotype(feature_type: &str) -> String {
    match feature_type {
        "gene" => "protein_coding".to_string(),
        t => t.strip_suffix("_gene").unwrap_or(t).to_string(),
    }
}

/// SO terms known to name a transcript.
///
/// What Ensembl and RefSeq emit today. A record matching one of these is taken
/// at its word; anything else needs [`is_provisional_transcript`] to earn it.
fn is_known_transcript_term(feature_type: &str) -> bool {
    matches!(
        feature_type,
        "mRNA"
            | "transcript"
            | "lnc_RNA"
            | "miRNA"
            | "snRNA"
            | "snoRNA"
            | "rRNA"
            | "ncRNA"
            | "tRNA"
            | "scRNA"
            | "V_gene_segment"
            | "D_gene_segment"
            | "J_gene_segment"
            | "C_gene_segment"
            | "NMD_transcript_variant"
            | "pseudogenic_transcript"
    )
}

/// True when an unrecognised record is worth *provisionally* reading as a
/// transcript, to be confirmed or discarded once its children are known.
///
/// Both vocabularies grow, and an unlisted term costs more than the
/// `ncRNA_gene` gap in [`is_gene_feature`] did: the transcript is dropped
/// outright, taking every consequence call at that locus with it rather than
/// just its name. Measured against the releases current when this was written,
/// the terms this admits that the explicit list does not carry are:
///
/// - RefSeq GRCh38.p14 (whole genome): `primary_transcript` (2,139),
///   `scaRNA` (54), `antisense_RNA` (42), `vault_RNA` (4), `Y_RNA` (4),
///   `RNase_P_RNA` (2), `telomerase_RNA` (1), `RNase_MRP_RNA` (1)
/// - Ensembl GRCh38.115: `unconfirmed_transcript` (40 on chr1 alone)
/// - FlyBase BDGP6: `transposable_element` (5,896), `pre_miRNA` (262)
///
/// Hanging off a gene is necessary but *not* sufficient, which is why the answer
/// here is only provisional: a GFF3 may hang plain annotation records off a gene
/// as well as transcripts, and reading one as a transcript invents a zero-exon
/// feature that VEP has no counterpart for, which then shows up as an extra CSQ
/// entry and as a candidate for `--pick`. What actually distinguishes a
/// transcript is that a spliced feature hangs off *it*, and that is not known
/// until the file has been read; see the `retain` in [`parse_gff3_lines`].
///
/// That is not hypothetical. RefSeq GRCh38.p14 has six `enhancer` records at
/// the immunoglobulin heavy chain locus - `ID=id-IGH`, `Parent=gene-IGH`,
/// `gbkey=regulatory` - with no exon and no CDS. They are the only six of its
/// 199,249 gene-parented records that carry neither, and without the `retain`
/// each becomes a transcript with biotype `enhancer` that reports
/// `non_coding_transcript_variant` at a locus VEP calls intergenic.
///
/// It is *not* `sequence_feature` that does this, contrary to what an earlier
/// version of this comment said: RefSeq has 1,964 of those and not one carries
/// a `Parent`.
///
/// `exon` and `CDS` are excluded up front because RefSeq attaches those straight
/// to a gene for loci with no RNA record, and the arms below turn them into an
/// implicit transcript instead.
fn is_provisional_transcript(feature_type: &str, attrs: &HashMap<String, String>) -> bool {
    !matches!(feature_type, "exon" | "CDS")
        && parent_is_gene(attrs)
        && (attrs.contains_key("ID") || attrs.contains_key("transcript_id"))
}

/// True when `Parent` names a gene record: `gene:ENSG...` in Ensembl GFF3,
/// `gene-XXXX` in RefSeq. A transcript's own children name it instead
/// (`transcript:`/`rna-`), so this tells the two levels apart without relying on
/// the SO term.
fn parent_is_gene(attrs: &HashMap<String, String>) -> bool {
    attrs
        .get("Parent")
        .is_some_and(|p| p.starts_with("gene:") || p.starts_with("gene-"))
}

/// The APPRIS annotation carried in a GENCODE GFF3 `tag=` list, in the short
/// form VEP reports.
///
/// GENCODE spells it `appris_principal_1` .. `appris_principal_5` and
/// `appris_alternative_1` / `appris_alternative_2`, in the same comma-separated
/// `tag=` attribute that carries `MANE_Select` and `Ensembl_canonical`. VEP
/// reports the short form, `P1`..`P5` and `ALT1`/`ALT2`, and that is what goes
/// in the APPRIS column and into `--pick-order`'s APPRIS tier.
///
/// Older GENCODE releases write the un-numbered `appris_principal` /
/// `appris_alternative`; those become `P` / `ALT`, which `pick`'s APPRIS rank
/// orders after every numbered principal and alternative respectively.
///
/// Ensembl's own GFF3 carries no APPRIS tag at all, so this returns `None`
/// there and the tier stays inert for that source - which is what it was for
/// every source before this function existed.
fn appris_from_tags(tag_str: &str) -> Option<String> {
    for tag in tag_str.split(',') {
        let tag = tag.trim().to_ascii_lowercase();
        let Some(rest) = tag.strip_prefix("appris_") else {
            continue;
        };
        // `principal_1` / `principal1` / `principal`, and the same for
        // `alternative`. The separator has moved between GENCODE releases.
        let (short, digits) = if let Some(d) = rest.strip_prefix("principal") {
            ("P", d)
        } else if let Some(d) = rest.strip_prefix("alternative") {
            ("ALT", d)
        } else {
            continue;
        };
        let digits = digits.trim_start_matches(['_', '-']);
        return Some(if digits.is_empty() {
            short.to_string()
        } else {
            format!("{}{}", short, digits)
        });
    }
    None
}

/// A transcript left out because two of its exons overlap: its name and the two exons.
type OverlappingExons = (String, (u64, u64), (u64, u64));

/// The phase column of a GFF3 record: `0`, `1` or `2`, and `.` for none, which is `-1` here as it
/// is in Ensembl, whose `Exon::phase` takes `-1` too. `None` for anything else.
fn parse_phase(field: &str) -> Option<i8> {
    match field {
        "." | "-1" => Some(-1),
        "0" => Some(0),
        "1" => Some(1),
        "2" => Some(2),
        _ => None,
    }
}

/// The first two of the exons, ordered by start, that share a base.
fn first_overlap(exons: &[Exon]) -> Option<((u64, u64), (u64, u64))> {
    let mut spans: Vec<(u64, u64)> = exons.iter().map(|e| (e.start, e.end)).collect();
    spans.sort_unstable();
    spans
        .windows(2)
        .find(|w| w[1].0 <= w[0].1)
        .map(|w| (w[0], w[1]))
}

/// The symbol a gene record gives: `Name` (Ensembl's and NCBI's), then `gene_name` (GENCODE's),
/// then `gene`.
///
/// GENCODE writes `gene_name=ENSG00000290826` for a gene that has no symbol, the accession in the
/// place of one, where Ensembl's own GFF3 leaves `Name` out. Read on all of GENCODE 49 against
/// Ensembl 115, its release, that is 35,661 of the 78,691 genes in both, and Ensembl has a `Name`
/// for none of them, while the other 43,030 have the same `gene_name` as `Name`
/// (`validation/gencode_names.py census`). Taken as it stands the accession would be the gene's
/// `SYMBOL`, so an accession is not read as a symbol and the gene has none, as in Ensembl's.
/// Ensembl VEP 116.3's `--gff` reader takes `gene_name` as it stands, and writes the accession as
/// the `SYMBOL` of those genes: on 26,181 of the 434,069 rows of HG002's chromosome 22 over GENCODE
/// 49, and on no row is any other `SYMBOL` different from fastVEP's (`validation/gencode_names.py
/// columns`).
fn gene_symbol(attrs: &HashMap<String, String>) -> Option<String> {
    attrs
        .get("Name")
        .or_else(|| {
            attrs
                .get("gene_name")
                .filter(|name| !is_ensembl_gene_accession(name))
        })
        .or_else(|| attrs.get("gene"))
        .cloned()
}

/// Whether `name` is the stable id of an Ensembl gene, which is what GENCODE writes as the
/// `gene_name` of a gene without a symbol: `ENSG` and eleven digits (`ENSMUSG`, `ENSDARG`
/// and so on for the other species), with the `.version` a GENCODE `gene_id` carries and the
/// `_PAR_Y` it gives the Y copy of a pseudoautosomal gene. No gene symbol has that shape.
fn is_ensembl_gene_accession(name: &str) -> bool {
    let Some(rest) = name.strip_prefix("ENS") else {
        return false;
    };
    // Capital letters, the last of them the `G` of "gene": `G` for human, `MUSG` for mouse.
    let digits = rest.trim_start_matches(|c: char| c.is_ascii_uppercase());
    if !rest[..rest.len() - digits.len()].ends_with('G') {
        return false;
    }
    let number = digits
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(digits.len());
    if number != 11 {
        return false;
    }
    let mut tail = &digits[number..];
    if let Some(version) = tail.strip_prefix('.') {
        let length = version
            .find(|c: char| !c.is_ascii_digit())
            .unwrap_or(version.len());
        if length == 0 {
            return false;
        }
        tail = &version[length..];
    }
    tail.is_empty() || tail == "_PAR_Y"
}

/// The symbol source and HGNC id of a gene whose GFF3 gives an `hgnc_id` (GENCODE): `HGNC` and the
/// accession, as Ensembl's own GFF3 gives them in a description (`[Source:HGNC Symbol;Acc:HGNC:12023]`).
///
/// Read on all of GENCODE 49 against Ensembl 115, 41,577 of 41,577 genes with an `hgnc_id` are
/// `Source:HGNC Symbol` there with the same accession, and no gene without one is. A gene with a
/// symbol and no `hgnc_id` (1,453: `RFAM` for 1,184, `NCBI gene (formerly Entrezgene)` for 266 and
/// `miRBase` for 3 in Ensembl's) gets neither, because GENCODE does not say where its symbol is from.
/// Ensembl VEP 116.3's `--gff` reader sets neither for any gene (none of the 434,069 rows of HG002's
/// chromosome 22 over GENCODE 49 has a `SYMBOL_SOURCE` or an `HGNC_ID` in its output); this is what
/// its cache holds (`symbol_origin`).
fn hgnc_origin(symbol: Option<&str>, hgnc_id: Option<&str>) -> (Option<String>, Option<String>) {
    match (symbol, hgnc_id) {
        (Some(_), Some(id)) if id.starts_with("HGNC:") => {
            (Some("HGNC".to_string()), Some(id.to_string()))
        }
        _ => (None, None),
    }
}

fn parse_attributes(attr_str: &str) -> HashMap<String, String> {
    let mut attrs = HashMap::new();
    for part in attr_str.split(';') {
        let part = part.trim();
        if let Some((key, value)) = part.split_once('=') {
            let value = url_decode(value);
            attrs.insert(key.to_string(), value);
        }
    }
    attrs
}

fn url_decode(s: &str) -> String {
    let mut result = String::with_capacity(s.len());
    let mut chars = s.chars();
    while let Some(c) = chars.next() {
        if c == '%' {
            let hex: String = chars.by_ref().take(2).collect();
            if let Ok(byte) = u8::from_str_radix(&hex, 16) {
                result.push(byte as char);
            } else {
                result.push('%');
                result.push_str(&hex);
            }
        } else {
            result.push(c);
        }
    }
    result
}

#[derive(Debug)]
struct GffGene {
    id: String,
    symbol: Option<String>,
    biotype: String,
    /// Whether the record says what its biotype is (`gene_biotype` in RefSeq's, `biotype` in
    /// Ensembl's), as opposed to `biotype` being what [`default_gene_biotype`] makes of its SO term.
    /// A record that states the biotype it would have been given anyway is stated.
    biotype_stated: bool,
    /// The record's `description`: Ensembl VEP calls a transcript of a gene described as a
    /// microRNA a `miRNA` when the transcript says nothing of its own ([`transcript_biotype`]).
    description: Option<String>,
    /// The record's `gene_id` attribute, which names the gene in the output when its transcripts
    /// do not ([`gene_public_id`]).
    gene_id_attr: Option<String>,
    /// The NCBI Gene id of its `Dbxref`, when there is exactly one ([`sole_gene_id_from_dbxref`]).
    entrez_gene_id: Option<String>,
    /// The `hgnc_id` attribute, which GENCODE writes on a gene that has an HGNC entry
    /// (`hgnc_id=HGNC:37102`).
    hgnc_id: Option<String>,
    chromosome: String,
    start: u64,
    end: u64,
    strand: Strand,
}

impl GffGene {
    /// The symbol source and HGNC id Ensembl VEP's cache holds for the gene.
    ///
    /// A gene NCBI gives a gene id is `EntrezGene` with no HGNC id, which is what the RefSeq cache
    /// writes on every row it has a symbol for (`prefetch_gene_ids`). An Ensembl gene says where
    /// its symbol is from in its description (`[Source:HGNC Symbol;Acc:HGNC:12023]`), and the
    /// cache writes the database's name for it and, for HGNC, the accession as `HGNC_ID`.
    ///
    /// Checked against 2,031 genes of the Ensembl cache run (chr21 and chr22, three inputs): all
    /// 1,153 that say `HGNC Symbol` are `HGNC` with their accession, the 27 that say `RFAM` are
    /// `RFAM` and the 13 that say `NCBI gene (formerly Entrezgene)` are `EntrezGene`, and the 838
    /// whose description does not say have neither. Ten of the 13 `EntrezGene` genes have an
    /// `HGNC_ID` in the cache: VEP copies one gene's HGNC id to every other of the same symbol it
    /// has loaded (`merge_features`), which depends on what else the input holds and is not
    /// reproduced. A label this does not know gives neither, as one that is not there does.
    fn symbol_origin(&self) -> (Option<String>, Option<String>) {
        if self.entrez_gene_id.is_some() {
            return (Some("EntrezGene".to_string()), None);
        }
        let Some((label, accession)) = self.description.as_deref().and_then(described_source)
        else {
            // GENCODE says it in an attribute and not in a description.
            return hgnc_origin(self.symbol.as_deref(), self.hgnc_id.as_deref());
        };
        match label {
            "HGNC Symbol" => (
                Some("HGNC".to_string()),
                accession
                    .starts_with("HGNC:")
                    .then(|| accession.to_string()),
            ),
            "RFAM" => (Some("RFAM".to_string()), None),
            "NCBI gene (formerly Entrezgene)" => (Some("EntrezGene".to_string()), None),
            _ => (None, None),
        }
    }
}

#[derive(Debug)]
#[allow(dead_code)]
struct GffTranscript {
    /// What exons and CDS records name as their parent: the record's ID, prefix and all.
    id: String,
    /// What the output calls it ([`public_transcript_id`]).
    public_id: String,
    parent_gene: String,
    /// The `GeneID` of the record's Dbxref, or its `gene_id`: what the output calls its gene.
    gene_id_attr: Option<String>,
    /// The `gene_name` the record carries (GENCODE writes it on every transcript as well as on the
    /// gene), unless it is the gene's accession ([`is_ensembl_gene_accession`]). It names the gene
    /// of a transcript whose gene record is not in the file.
    gene_name: Option<String>,
    /// The `hgnc_id` the record carries, which does the same for the HGNC id.
    hgnc_id: Option<String>,
    /// The biotype the record states (`biotype`, `transcript_type`, `transcript_biotype`), and
    /// the three things Ensembl VEP guesses one from when it does not ([`transcript_biotype`]).
    biotype: Option<String>,
    feature_type: String,
    /// The source column (`BestRefSeq`, `Gnomon`): with the type and the ID, what `sort` compares two
    /// records of the same start and end by ([`equal_transcripts_in_text_order`]).
    source: String,
    gbkey: Option<String>,
    ncrna_class: Option<String>,
    chromosome: String,
    start: u64,
    end: u64,
    strand: Strand,
    canonical: bool,
    mane_select: bool,
    mane_plus_clinical: bool,
    gencode_primary: bool,
    ccds: Option<String>,
    tsl: Option<u8>,
    appris: Option<String>,
    flags: Vec<String>,
    version: Option<u32>,
    /// Admitted only because it hangs off a gene, its SO term being unknown.
    /// Kept only if exons turn out to claim it — see the `retain` in
    /// [`parse_gff3_lines`] and [`is_provisional_transcript`].
    provisional: bool,
    /// `tag=readthrough_transcript`.
    readthrough: bool,
    /// Named `transcript:ENST...`, and without `cds_start_NF` / `cds_end_NF` tags: an Ensembl
    /// GFF3 export, which leaves out what its database holds ([`Transcript::cds_flags_from_sequence`]).
    ensembl_export: bool,
    /// The Ensembl transcript a RefSeq record pairs with ([`ensembl_dbxref`]).
    counterpart: Option<String>,
    /// Where the record is in the file, counting transcripts from 1.
    order: usize,
}

#[derive(Debug)]
struct GffExon {
    id: String,
    parent_transcript: String,
    start: u64,
    end: u64,
    strand: Strand,
    phase: i8,
    rank: u32,
}

#[derive(Debug)]
#[allow(dead_code)]
struct GffCds {
    parent_transcript: String,
    protein_id: String,
    protein_version: Option<u32>,
    start: u64,
    end: u64,
    strand: Strand,
    phase: i8,
    /// The genomic spans its `transl_except` recodes to Met ([`met_recodings`]).
    met_recodings: Vec<(u64, u64)>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_gff3() -> &'static str {
        "##gff-version 3
chr1\tensembl\tgene\t1000\t5000\t.\t+\t.\tID=gene:ENSG00000001;Name=TESTGENE;biotype=protein_coding
chr1\tensembl\tmRNA\t1000\t5000\t.\t+\t.\tID=transcript:ENST00000001;Parent=gene:ENSG00000001;biotype=protein_coding;tag=Ensembl_canonical
chr1\tensembl\texon\t1000\t1200\t.\t+\t.\tID=exon:ENSE00000001;Parent=transcript:ENST00000001;rank=1
chr1\tensembl\texon\t2000\t2300\t.\t+\t.\tID=exon:ENSE00000002;Parent=transcript:ENST00000001;rank=2
chr1\tensembl\texon\t4000\t5000\t.\t+\t.\tID=exon:ENSE00000003;Parent=transcript:ENST00000001;rank=3
chr1\tensembl\tCDS\t1050\t1200\t.\t+\t0\tID=CDS:ENSP00000001;Parent=transcript:ENST00000001
chr1\tensembl\tCDS\t2000\t2300\t.\t+\t0\tID=CDS:ENSP00000001;Parent=transcript:ENST00000001
chr1\tensembl\tCDS\t4000\t4500\t.\t+\t1\tID=CDS:ENSP00000001;Parent=transcript:ENST00000001"
    }

    #[test]
    fn test_parse_gff3_basic() {
        let transcripts = parse_gff3(sample_gff3().as_bytes()).unwrap();
        assert_eq!(transcripts.len(), 1);

        let tr = &transcripts[0];
        assert_eq!(&*tr.stable_id, "ENST00000001");
        assert_eq!(&*tr.gene.stable_id, "ENSG00000001");
        assert_eq!(tr.gene.symbol.as_deref(), Some("TESTGENE"));
        assert_eq!(&*tr.biotype, "protein_coding");
        assert_eq!(&*tr.chromosome, "chr1");
        assert_eq!(tr.start, 1000);
        assert_eq!(tr.end, 5000);
        assert_eq!(tr.strand, Strand::Forward);
        assert!(tr.canonical);
    }

    /// Ensembl GFF3 types non-coding gene records with SO term `ncRNA_gene`,
    /// not `gene` (issue #98). Dropping those records left every lncRNA /
    /// miRNA / snRNA transcript with a synthesised gene carrying no symbol
    /// and biotype "unknown", so SYMBOL came out empty in the CSQ column
    /// while VEP filled it in.
    /// GENCODE carries APPRIS in the same comma-separated `tag=` list as
    /// `MANE_Select` and `Ensembl_canonical`, and the parser read every other
    /// tag in that list and dropped this one. `Transcript::appris` was
    /// therefore `None` for every transcript from every source, so the APPRIS
    /// column of the CSQ line was always empty and `--pick`'s APPRIS tier
    /// scored every candidate identically.
    #[test]
    fn test_parse_gff3_reads_the_gencode_appris_tag() {
        let gff = "##gff-version 3
1\ttest\tgene\t1000\t2000\t.\t+\t.\tID=gene:ENSG_A;Name=GA;biotype=protein_coding
1\ttest\tmRNA\t1000\t2000\t.\t+\t.\tID=transcript:ENST_P;Parent=gene:ENSG_A;biotype=protein_coding;tag=gencode_basic,Ensembl_canonical,appris_principal_1
1\ttest\texon\t1000\t2000\t.\t+\t.\tID=exon:E_P;Parent=transcript:ENST_P;rank=1
1\ttest\tmRNA\t1000\t2000\t.\t+\t.\tID=transcript:ENST_A;Parent=gene:ENSG_A;biotype=protein_coding;tag=gencode_basic,appris_alternative_2
1\ttest\texon\t1000\t2000\t.\t+\t.\tID=exon:E_A;Parent=transcript:ENST_A;rank=1
1\ttest\tmRNA\t1000\t2000\t.\t+\t.\tID=transcript:ENST_N;Parent=gene:ENSG_A;biotype=protein_coding;tag=gencode_basic
1\ttest\texon\t1000\t2000\t.\t+\t.\tID=exon:E_N;Parent=transcript:ENST_N;rank=1";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        let appris_of = |id: &str| {
            transcripts
                .iter()
                .find(|t| &*t.stable_id == id)
                .unwrap_or_else(|| panic!("{id} missing"))
                .appris
                .clone()
        };
        assert_eq!(appris_of("ENST_P").as_deref(), Some("P1"));
        assert_eq!(appris_of("ENST_A").as_deref(), Some("ALT2"));
        // No APPRIS tag is not "unannotated principal": it stays absent, which
        // is what Ensembl's own GFF3 gives for every transcript.
        assert_eq!(appris_of("ENST_N"), None);
    }

    /// Every spelling the tag has had, and the two ways it can be absent.
    #[test]
    fn test_appris_from_tags_spellings() {
        let cases = [
            ("appris_principal_1", Some("P1")),
            ("appris_principal1", Some("P1")),
            ("appris_principal", Some("P")),
            ("appris_alternative_2", Some("ALT2")),
            ("appris_alternative2", Some("ALT2")),
            ("appris_alternative", Some("ALT")),
            ("gencode_basic,MANE_Select,appris_principal_4", Some("P4")),
            ("APPRIS_PRINCIPAL_3", Some("P3")),
            ("gencode_basic,Ensembl_canonical", None),
            ("", None),
            // Not APPRIS, and close enough to catch a prefix match that is too
            // eager: `appris_` is required, and so is a class after it.
            ("apprisal", None),
            ("appris_something_else", None),
        ];
        for (tags, want) in cases {
            assert_eq!(appris_from_tags(tags).as_deref(), want, "tag list {tags:?}");
        }
    }

    #[test]
    fn test_parse_gff3_ncrna_gene_keeps_symbol() {
        let gff = "##gff-version 3
1\thavana\tncRNA_gene\t14696\t24886\t.\t-\t.\tID=gene:ENSG00000310526;Name=WASH7P;biotype=lncRNA;gene_id=ENSG00000310526
1\thavana\tlnc_RNA\t14696\t24886\t.\t-\t.\tID=transcript:ENST00000488147;Parent=gene:ENSG00000310526;biotype=lncRNA;tag=Ensembl_canonical
1\thavana\texon\t24738\t24886\t.\t-\t.\tID=exon:ENSE00000001;Parent=transcript:ENST00000488147;rank=1
1\thavana\texon\t14696\t14829\t.\t-\t.\tID=exon:ENSE00000002;Parent=transcript:ENST00000488147;rank=2";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        assert_eq!(transcripts.len(), 1);
        let tr = &transcripts[0];
        assert_eq!(&*tr.gene.stable_id, "ENSG00000310526");
        assert_eq!(tr.gene.symbol.as_deref(), Some("WASH7P"));
        assert_eq!(&*tr.gene.biotype, "lncRNA");
        assert_eq!(tr.gene.start, 14696);
        assert_eq!(tr.gene.end, 24886);
        assert_eq!(tr.gene.strand, Strand::Reverse);
    }

    /// `ends_with("_gene")` must not claim the V/D/J/C segment types: those are
    /// transcripts (`*_gene_segment`), and treating one as a gene would drop
    /// every IG/TR transcript.
    #[test]
    fn test_parse_gff3_gene_segment_is_a_transcript() {
        let gff = "##gff-version 3
14\tensembl_havana\tgene\t22438547\t22438554\t.\t+\t.\tID=gene:ENSG00000211821;Name=TRDV2;biotype=IG_V_gene
14\tensembl_havana\tV_gene_segment\t22438547\t22438554\t.\t+\t.\tID=transcript:ENST00000390469;Parent=gene:ENSG00000211821;biotype=IG_V_gene
14\tensembl_havana\texon\t22438547\t22438554\t.\t+\t.\tID=exon:ENSE00001;Parent=transcript:ENST00000390469;rank=1";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        assert_eq!(transcripts.len(), 1);
        let tr = &transcripts[0];
        assert_eq!(&*tr.stable_id, "ENST00000390469");
        assert_eq!(tr.gene.symbol.as_deref(), Some("TRDV2"));
        assert_eq!(tr.exons.len(), 1);
    }

    /// RefSeq names transcripts with SO terms the explicit list does not carry
    /// (`antisense_RNA`, `primary_transcript`, ...). Such a record hangs off a
    /// gene and has its own ID, so keep it rather than dropping the locus.
    #[test]
    fn test_parse_gff3_keeps_unlisted_transcript_term() {
        let gff = "##gff-version 3
NC_000001.11\tBestRefSeq\tgene\t1000\t2000\t.\t+\t.\tID=gene-TESTAS;Name=TESTAS;gene_biotype=lncRNA
NC_000001.11\tBestRefSeq\tantisense_RNA\t1000\t2000\t.\t+\t.\tID=rna-NR_000001.1;Parent=gene-TESTAS
NC_000001.11\tBestRefSeq\texon\t1000\t2000\t.\t+\t.\tID=exon-1;Parent=rna-NR_000001.1";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        assert_eq!(transcripts.len(), 1);
        let tr = &transcripts[0];
        assert_eq!(&*tr.stable_id, "rna-NR_000001.1");
        assert_eq!(tr.gene.symbol.as_deref(), Some("TESTAS"));
        // No biotype/transcript_biotype attribute: fall back to the SO term.
        assert_eq!(&*tr.biotype, "antisense_RNA");
        assert_eq!(tr.exons.len(), 1);
    }

    /// A CDS parented straight to a gene (RefSeq) still becomes an implicit
    /// transcript — the structural transcript test must not claim `exon`/`CDS`
    /// records just because their parent is a gene.
    #[test]
    fn test_parse_gff3_gene_parented_cds_still_implicit() {
        let gff = "##gff-version 3
NC_000001.11\tRefSeq\tgene\t1000\t1300\t.\t+\t.\tID=gene-TESTG;Name=TESTG;gene_biotype=protein_coding
NC_000001.11\tRefSeq\tCDS\t1000\t1300\t.\t+\t0\tID=cds-NP_000001.1;Parent=gene-TESTG;protein_id=NP_000001.1";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        assert_eq!(transcripts.len(), 1);
        let tr = &transcripts[0];
        assert_eq!(&*tr.stable_id, "TESTG_t1");
        assert_eq!(&*tr.gene.stable_id, "gene-TESTG");
        assert_eq!(tr.gene.symbol.as_deref(), Some("TESTG"));
        assert!(tr.is_coding());
        assert_eq!(
            tr.exons.len(),
            1,
            "CDS should have produced an implicit exon"
        );
    }

    /// With no `biotype`/`gene_biotype` attribute the gene biotype comes from
    /// the SO term. `ncRNA_gene` must not inherit the protein_coding default
    /// that bare `gene` gets.
    #[test]
    fn test_gene_biotype_defaults_follow_the_so_term() {
        assert_eq!(default_gene_biotype("gene"), "protein_coding");
        assert_eq!(default_gene_biotype("pseudogene"), "pseudogene");
        assert_eq!(default_gene_biotype("ncRNA_gene"), "ncRNA");
        assert_eq!(default_gene_biotype("miRNA_gene"), "miRNA");
        // FlyBase and SGD, where this family is not hypothetical.
        assert_eq!(
            default_gene_biotype("transposable_element_gene"),
            "transposable_element"
        );

        let gff = "##gff-version 3
1\thavana\tncRNA_gene\t1000\t2000\t.\t+\t.\tID=gene:ENSG00000000001;Name=NCG
1\thavana\tlnc_RNA\t1000\t2000\t.\t+\t.\tID=transcript:ENST00000000001;Parent=gene:ENSG00000000001
1\thavana\texon\t1000\t2000\t.\t+\t.\tID=exon:ENSE00000001;Parent=transcript:ENST00000000001;rank=1";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        assert_eq!(transcripts.len(), 1);
        assert_eq!(&*transcripts[0].gene.biotype, "ncRNA");
    }

    /// A gene-parented record with an ID but no exons and no CDS is annotation,
    /// not a transcript. Admitting one invents a zero-exon feature that VEP has
    /// no counterpart for, and it then shows up as an extra CSQ entry, in the
    /// "Loaded N transcripts" count, in the cache, and among the candidates
    /// `--pick` chooses from.
    ///
    /// The `enhancer` record below is copied from RefSeq GRCh38.p14, where six
    /// of them sit at the immunoglobulin heavy chain locus and are the only six
    /// of its 199,249 gene-parented records with no child of any kind. Without
    /// the confirmation pass this record parses as a transcript of biotype
    /// `enhancer` and reports `non_coding_transcript_variant` where VEP says
    /// intergenic. It is the reason the `provisional` flag exists; see
    /// [`is_provisional_transcript`].
    #[test]
    fn test_parse_gff3_ignores_gene_parented_annotation_records() {
        let gff = "##gff-version 3
NC_000014.9\tBestRefSeq\tgene\t105550000\t105900000\t.\t-\t.\tID=gene-IGH;Name=IGH;gene_biotype=C_region
NC_000014.9\tBestRefSeq\tmRNA\t105860000\t105870000\t.\t-\t.\tID=rna-NM_IGHM;Parent=gene-IGH;transcript_id=NM_IGHM
NC_000014.9\tBestRefSeq\texon\t105860000\t105870000\t.\t-\t.\tID=exon-NM_IGHM-1;Parent=rna-NM_IGHM
NC_000014.9\tCurated Genomic\tenhancer\t105686122\t105686482\t.\t-\t.\tID=id-IGH;Parent=gene-IGH;Note=HS4 enhancer;gbkey=regulatory;regulatory_class=enhancer";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        let ids: Vec<&str> = transcripts.iter().map(|t| &*t.stable_id).collect();
        assert_eq!(
            ids,
            vec!["NM_IGHM"],
            "a gene-parented regulatory record became a phantom transcript"
        );
    }

    /// A transcript may be described by CDS records alone, with no `exon` line.
    /// When its SO term is also one the explicit list does not carry, both new
    /// rules apply at once: it is admitted provisionally, and it must survive
    /// confirmation on its CDS.
    ///
    /// Requiring exons there would have re-closed the allowlist for exactly the
    /// case the provisional rule exists to open - the implicit-exon step cannot
    /// rescue it, because that fires only for the `_t1` transcripts it
    /// synthesised itself - and the locus would lose every consequence call,
    /// not just its name.
    #[test]
    fn test_parse_gff3_keeps_cds_only_transcript_with_unlisted_term() {
        let gff = "##gff-version 3
NC_000001.11\tRefSeq\tgene\t1000\t1300\t.\t+\t.\tID=gene-SRP;Name=SRPGENE;gene_biotype=protein_coding
NC_000001.11\tRefSeq\tSRP_RNA\t1000\t1300\t.\t+\t.\tID=rna-SRP1;Parent=gene-SRP
NC_000001.11\tRefSeq\tCDS\t1000\t1300\t.\t+\t0\tID=cds-SRP1;Parent=rna-SRP1;protein_id=NP_SRP1";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        let ids: Vec<&str> = transcripts.iter().map(|t| &*t.stable_id).collect();
        assert_eq!(
            ids,
            vec!["rna-SRP1"],
            "a CDS-only transcript with an unlisted SO term was dropped"
        );
        assert_eq!(transcripts[0].gene.symbol.as_deref(), Some("SRPGENE"));
        assert!(
            transcripts[0].is_coding(),
            "its CDS should have survived the confirmation pass"
        );
    }

    #[test]
    fn test_parse_gff3_exons() {
        let transcripts = parse_gff3(sample_gff3().as_bytes()).unwrap();
        let tr = &transcripts[0];
        assert_eq!(tr.exons.len(), 3);
        assert_eq!(tr.exons[0].start, 1000);
        assert_eq!(tr.exons[0].rank, 1);
        assert_eq!(tr.exons[1].start, 2000);
        assert_eq!(tr.exons[2].start, 4000);
    }

    #[test]
    fn test_parse_gff3_translation() {
        let transcripts = parse_gff3(sample_gff3().as_bytes()).unwrap();
        let tr = &transcripts[0];
        assert!(tr.is_coding());

        let tl = tr.translation.as_ref().unwrap();
        assert_eq!(tl.stable_id, "ENSP00000001");
        assert_eq!(tl.genomic_start, 1050);
        assert_eq!(tl.genomic_end, 4500);

        assert_eq!(tr.coding_region_start, Some(1050));
        assert_eq!(tr.coding_region_end, Some(4500));
        // cDNA coding start: exon1 starts at 1000, CDS starts at 1050 → offset 50 → cDNA pos 51
        assert_eq!(tr.cdna_coding_start, Some(51));
    }

    /// A RefSeq GFF3 is named by Ensembl VEP's rules and not by its IDs (`BaseGXF.pm` and `GFF.pm`,
    /// release/116, and a run of VEP 116.3 over `fixtures/vep_refseq_gff`): a transcript is its
    /// `transcript_id` (`NM_090001.3`, where its ID is `rna-NM_090001.3`), or its ID as it is where
    /// it has none (an NCBI tRNA record has none); a gene is the `GeneID` of its transcript's Dbxref
    /// (`90001`, where its ID is `gene-NB1`); and a biotype the record does not state is guessed.
    #[test]
    fn refseq_records_are_named_as_ensembl_vep_names_them() {
        let gff = "##gff-version 3
chr1\tBestRefSeq\tgene\t1000\t1239\t.\t+\t.\tID=gene-NB1;Dbxref=GeneID:90001,HGNC:HGNC:90001;Name=NB1;description=test gene;gbkey=Gene;gene=NB1;gene_biotype=protein_coding
chr1\tBestRefSeq\tmRNA\t1000\t1239\t.\t+\t.\tID=rna-NM_090001.3;Parent=gene-NB1;Dbxref=GeneID:90001,GenBank:NM_090001.3;Name=NM_090001.3;gbkey=mRNA;gene=NB1;transcript_id=NM_090001.3
chr1\tBestRefSeq\texon\t1000\t1239\t.\t+\t.\tID=exon-NM_090001.3-1;Parent=rna-NM_090001.3;gbkey=mRNA;gene=NB1;transcript_id=NM_090001.3
chr1\tBestRefSeq\tCDS\t1000\t1239\t.\t+\t0\tID=cds-NP_090001.2;Parent=rna-NM_090001.3;gbkey=CDS;gene=NB1;protein_id=NP_090001.2
chr1\tBestRefSeq\tgene\t2000\t2239\t.\t+\t.\tID=gene-NB3;Dbxref=GeneID:90003;Name=NB3;gbkey=Gene;gene=NB3;gene_biotype=lncRNA
chr1\tBestRefSeq\tlnc_RNA\t2000\t2239\t.\t+\t.\tID=rna-NR_090003.1;Parent=gene-NB3;Dbxref=GeneID:90003,GenBank:NR_090003.1;gbkey=ncRNA;gene=NB3;transcript_id=NR_090003.1
chr1\tBestRefSeq\texon\t2000\t2239\t.\t+\t.\tID=exon-NR_090003.1-1;Parent=rna-NR_090003.1;transcript_id=NR_090003.1
chr1\tBestRefSeq\tgene\t3000\t3239\t.\t+\t.\tID=gene-MIR5;Dbxref=GeneID:90005;Name=MIR5;description=microRNA 5;gbkey=Gene;gene=MIR5;gene_biotype=miRNA
chr1\tBestRefSeq\tprimary_transcript\t3000\t3239\t.\t+\t.\tID=rna-NR_090005.1;Parent=gene-MIR5;Dbxref=GeneID:90005,GenBank:NR_090005.1;gbkey=precursor_RNA;gene=MIR5;transcript_id=NR_090005.1
chr1\tBestRefSeq\texon\t3000\t3239\t.\t+\t.\tID=exon-NR_090005.1-1;Parent=rna-NR_090005.1;transcript_id=NR_090005.1
chr1\tBestRefSeq\tgene\t4000\t4239\t.\t+\t.\tID=gene-NB8;Dbxref=GeneID:90008;Name=NB8;gbkey=Gene;gene=NB8;gene_biotype=other
chr1\tBestRefSeq\tncRNA\t4000\t4239\t.\t+\t.\tID=rna-NR_090008.1;Parent=gene-NB8;Dbxref=GeneID:90008;gbkey=ncRNA;gene=NB8;ncrna_class=scaRNA;transcript_id=NR_090008.1
chr1\tBestRefSeq\texon\t4000\t4239\t.\t+\t.\tID=exon-NR_090008.1-1;Parent=rna-NR_090008.1;transcript_id=NR_090008.1
chr1\ttRNAscan-SE\tgene\t5000\t5071\t.\t+\t.\tID=gene-TRN9;Dbxref=GeneID:90009;Name=TRN9;gbkey=Gene;gene=TRN9;gene_biotype=tRNA
chr1\ttRNAscan-SE\ttRNA\t5000\t5071\t.\t+\t.\tID=rna-TRN9;Parent=gene-TRN9;Dbxref=GeneID:90009;gbkey=tRNA;gene=TRN9
chr1\ttRNAscan-SE\texon\t5000\t5071\t.\t+\t.\tID=exon-TRN9-1;Parent=rna-TRN9;gbkey=tRNA;gene=TRN9
chr1\tGnomon\tgene\t6000\t6239\t.\t+\t.\tID=gene-LOC90010;Dbxref=GeneID:90010;Name=LOC90010;gbkey=Gene;gene=LOC90010;gene_biotype=C_region
chr1\tGnomon\tV_gene_segment\t6000\t6239\t.\t+\t.\tID=id-LOC90010;Parent=gene-LOC90010;Dbxref=GeneID:90010;gbkey=V_segment;gene=LOC90010
chr1\tGnomon\texon\t6000\t6239\t.\t+\t.\tID=exon-id-LOC90010-1;Parent=id-LOC90010;gbkey=V_segment;gene=LOC90010";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        let named = |id: &str| {
            let t = transcripts
                .iter()
                .find(|t| &*t.stable_id == id)
                .unwrap_or_else(|| {
                    panic!(
                        "no transcript {id}: {:?}",
                        transcripts
                            .iter()
                            .map(|t| &*t.stable_id)
                            .collect::<Vec<_>>()
                    )
                });
            (
                t.gene.stable_id.to_string(),
                t.gene.symbol.as_deref().map(str::to_string),
                t.biotype.to_string(),
            )
        };
        let want = |gene: &str, symbol: &str, biotype: &str| {
            (
                gene.to_string(),
                Some(symbol.to_string()),
                biotype.to_string(),
            )
        };
        assert_eq!(
            named("NM_090001.3"),
            want("90001", "NB1", "protein_coding"),
            "an mRNA"
        );
        assert_eq!(
            named("NR_090003.1"),
            want("90003", "NB3", "lncRNA"),
            "an lnc_RNA of an lncRNA gene is `lncRNA` in Ensembl's RefSeq cache, `ncRNA` (its \
             gbkey) to VEP's `--gff`"
        );
        assert_eq!(
            named("NR_090005.1"),
            want("90005", "MIR5", "miRNA"),
            "a microRNA's gene says so"
        );
        assert_eq!(
            named("NR_090008.1"),
            want("90008", "NB8", "scaRNA"),
            "an ncRNA is its ncrna_class"
        );
        assert_eq!(
            named("rna-TRN9"),
            want("90009", "TRN9", "tRNA"),
            "no transcript_id: the ID as it is"
        );
        assert_eq!(
            named("id-LOC90010"),
            want("90010", "LOC90010", "IG_V_gene"),
            "a gene segment"
        );
        assert_eq!(transcripts.len(), 6);

        // A biotype the record states wins over every guess, and `transcript_type` (GENCODE's
        // spelling) counts as stating one.
        let stated = "##gff-version 3
chr1\tensembl\tgene\t1000\t1239\t.\t+\t.\tID=gene:ENSG00000001;Name=G;biotype=protein_coding
chr1\tensembl\tmRNA\t1000\t1239\t.\t+\t.\tID=transcript:ENST00000001;Parent=gene:ENSG00000001;transcript_id=ENST00000001;transcript_type=nonsense_mediated_decay
chr1\tensembl\texon\t1000\t1239\t.\t+\t.\tID=exon:E1;Parent=transcript:ENST00000001;rank=1";
        let transcripts = parse_gff3(stated.as_bytes()).unwrap();
        assert_eq!(&*transcripts[0].stable_id, "ENST00000001");
        assert_eq!(&*transcripts[0].gene.stable_id, "ENSG00000001");
        assert_eq!(&*transcripts[0].biotype, "nonsense_mediated_decay");
    }

    /// RefSeq writes a transcript that aligns in two places twice, `rna-NM_x.1` and `rna-NM_x.1-2`,
    /// and both are `transcript_id=NM_x.1`. Ensembl VEP names both so, and the cache has to be
    /// written in one order whichever the hash map yields them in.
    #[test]
    fn two_records_with_one_transcript_id_are_two_transcripts_in_a_fixed_order() {
        let gff = "##gff-version 3
chr1\tBestRefSeq\tgene\t1000\t1239\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;Name=A;gene_biotype=lncRNA
chr1\tBestRefSeq\tlnc_RNA\t1000\t1239\t.\t+\t.\tID=rna-NR_1.1;Parent=gene-A;Dbxref=GeneID:1;gbkey=ncRNA;transcript_id=NR_1.1
chr1\tBestRefSeq\texon\t1000\t1239\t.\t+\t.\tID=exon-NR_1.1-1;Parent=rna-NR_1.1;transcript_id=NR_1.1
chr1\tBestRefSeq\tgene\t5000\t5239\t.\t+\t.\tID=gene-A-2;Dbxref=GeneID:1;Name=A;gene_biotype=lncRNA
chr1\tBestRefSeq\tlnc_RNA\t5000\t5239\t.\t+\t.\tID=rna-NR_1.1-2;Parent=gene-A-2;Dbxref=GeneID:1;gbkey=ncRNA;transcript_id=NR_1.1
chr1\tBestRefSeq\texon\t5000\t5239\t.\t+\t.\tID=exon-NR_1.1-2-1;Parent=rna-NR_1.1-2;transcript_id=NR_1.1";
        let first: Vec<(String, u64)> = parse_gff3(gff.as_bytes())
            .unwrap()
            .iter()
            .map(|t| (t.stable_id.to_string(), t.start))
            .collect();
        assert_eq!(
            first,
            vec![("NR_1.1".to_string(), 1000), ("NR_1.1".to_string(), 5000)]
        );
        for _ in 0..20 {
            let again: Vec<(String, u64)> = parse_gff3(gff.as_bytes())
                .unwrap()
                .iter()
                .map(|t| (t.stable_id.to_string(), t.start))
                .collect();
            assert_eq!(
                again, first,
                "the order of equal names changed between parses"
            );
        }
    }

    /// The protein version is the CDS records' `version`, as Ensembl VEP 116 reads it, and 1
    /// where they have none or say 0. It was 1 for every protein whatever they said.
    #[test]
    fn the_protein_version_is_the_cds_records_version() {
        let version = |cds_attributes: &str| {
            let gff = format!(
                "##gff-version 3\n\
chr1\tensembl\tgene\t1000\t2000\t.\t+\t.\tID=gene:ENSG00000001;Name=G;biotype=protein_coding\n\
chr1\tensembl\tmRNA\t1000\t2000\t.\t+\t.\tID=transcript:ENST00000001;Parent=gene:ENSG00000001;biotype=protein_coding;version=2\n\
chr1\tensembl\texon\t1000\t2000\t.\t+\t.\tID=exon:E1;Parent=transcript:ENST00000001;rank=1\n\
chr1\tensembl\tCDS\t1000\t1998\t.\t+\t0\tID=CDS:ENSP00000001;Parent=transcript:ENST00000001;protein_id=ENSP00000001{cds_attributes}"
            );
            parse_gff3(gff.as_bytes()).unwrap()[0].protein_version
        };
        assert_eq!(version(";version=3"), Some(3));
        assert_eq!(version(";version=12"), Some(12));
        assert_eq!(version(";version=1"), Some(1));
        assert_eq!(version(""), Some(1), "a record with no version is 1");
        assert_eq!(version(";version=0"), Some(1), "VEP's `|| 1` reads 0 as 1");

        // and a transcript with no CDS has no protein, so no version
        let non_coding = "##gff-version 3
chr1\tensembl\tgene\t1000\t2000\t.\t+\t.\tID=gene:ENSG00000002;Name=N;biotype=lncRNA
chr1\tensembl\tlnc_RNA\t1000\t2000\t.\t+\t.\tID=transcript:ENST00000002;Parent=gene:ENSG00000002;biotype=lncRNA
chr1\tensembl\texon\t1000\t2000\t.\t+\t.\tID=exon:E2;Parent=transcript:ENST00000002;rank=1";
        assert_eq!(
            parse_gff3(non_coding.as_bytes()).unwrap()[0].protein_version,
            None
        );
    }

    #[test]
    fn test_parse_gff3_reverse_strand() {
        let gff = "##gff-version 3
chr2\tensembl\tgene\t1000\t3000\t.\t-\t.\tID=gene:ENSG00000002;Name=REVGENE;biotype=protein_coding
chr2\tensembl\tmRNA\t1000\t3000\t.\t-\t.\tID=transcript:ENST00000002;Parent=gene:ENSG00000002;biotype=protein_coding
chr2\tensembl\texon\t2500\t3000\t.\t-\t.\tID=exon:ENSE00000010;Parent=transcript:ENST00000002
chr2\tensembl\texon\t1000\t1500\t.\t-\t.\tID=exon:ENSE00000011;Parent=transcript:ENST00000002
chr2\tensembl\tCDS\t2500\t2900\t.\t-\t0\tID=CDS:ENSP00000002;Parent=transcript:ENST00000002
chr2\tensembl\tCDS\t1100\t1500\t.\t-\t1\tID=CDS:ENSP00000002;Parent=transcript:ENST00000002";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        assert_eq!(transcripts.len(), 1);
        let tr = &transcripts[0];
        assert_eq!(tr.strand, Strand::Reverse);
        assert!(tr.is_coding());
        // For reverse strand: first exon in transcript order is 2500-3000
        assert_eq!(tr.exons[0].start, 2500);
        assert_eq!(tr.exons[1].start, 1000);
    }

    #[test]
    fn test_parse_gff3_mane_and_metadata() {
        let gff = "##gff-version 3
chr1\tensembl\tgene\t1000\t5000\t.\t+\t.\tID=gene:ENSG00000001;Name=TESTGENE;biotype=protein_coding
chr1\tensembl\tmRNA\t1000\t5000\t.\t+\t.\tID=transcript:ENST00000001;Parent=gene:ENSG00000001;biotype=protein_coding;tag=gencode_basic,gencode_primary,Ensembl_canonical,MANE_Select;ccdsid=CCDS30547.2;transcript_support_level=1 (assigned to previous version 2);version=7
chr1\tensembl\texon\t1000\t5000\t.\t+\t.\tID=exon:ENSE00000001;Parent=transcript:ENST00000001;rank=1
chr1\tensembl\tgene\t6000\t9000\t.\t-\t.\tID=gene:ENSG00000002;Name=TESTGENE2;biotype=protein_coding
chr1\tensembl\tmRNA\t6000\t9000\t.\t-\t.\tID=transcript:ENST00000002;Parent=gene:ENSG00000002;biotype=protein_coding;tag=gencode_basic,MANE_Plus_Clinical;transcript_support_level=2;version=3
chr1\tensembl\texon\t6000\t9000\t.\t-\t.\tID=exon:ENSE00000002;Parent=transcript:ENST00000002;rank=1";

        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        assert_eq!(transcripts.len(), 2);

        // MANE Select transcript
        let ms = transcripts
            .iter()
            .find(|t| &*t.stable_id == "ENST00000001")
            .unwrap();
        assert!(ms.canonical);
        assert_eq!(ms.mane_select.as_deref(), Some("ENST00000001.7"));
        assert!(ms.mane_plus_clinical.is_none());
        assert!(ms.gencode_primary);
        assert_eq!(ms.ccds.as_deref(), Some("CCDS30547.2"));
        assert_eq!(ms.tsl, Some(1));

        // MANE Plus Clinical transcript
        let mpc = transcripts
            .iter()
            .find(|t| &*t.stable_id == "ENST00000002")
            .unwrap();
        assert!(!mpc.canonical);
        assert!(mpc.mane_select.is_none());
        assert_eq!(mpc.mane_plus_clinical.as_deref(), Some("ENST00000002.3"));
        assert!(!mpc.gencode_primary);
        assert_eq!(mpc.tsl, Some(2));
        assert!(mpc.ccds.is_none());
    }

    #[test]
    fn test_url_decode() {
        assert_eq!(url_decode("hello%20world"), "hello world");
        assert_eq!(url_decode("100%25"), "100%");
        assert_eq!(url_decode("normal"), "normal");
    }

    #[test]
    fn feature_order_does_not_change_the_transcript_set() {
        // Issue #87 supposed that `sort -k1,1 -k4,4n -k5,5n` broke the parser by
        // placing children before their parents, dropping ~2% of transcripts.
        // It does not: parsing is two-pass, collecting all features before
        // resolving any parent, so the file may arrive in any order. Pinning
        // that here, because the ordering hypothesis is the natural one to reach
        // for again and the real cause was elsewhere (a region-restricted tabix
        // load being persisted as a whole-file cache).
        let lines: Vec<&str> = sample_gff3().lines().filter(|l| !l.is_empty()).collect();

        let parent_first = lines.join("\n");
        let child_first = {
            let mut v = lines.clone();
            v.reverse();
            v.join("\n")
        };
        // And the coordinate sort a user would actually apply.
        let coordinate_sorted = {
            let mut v: Vec<&str> = lines
                .iter()
                .filter(|l| !l.starts_with('#'))
                .copied()
                .collect();
            v.sort_by_key(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (
                    f[0].to_string(),
                    f[3].parse::<u64>().unwrap_or(0),
                    f[4].parse::<u64>().unwrap_or(0),
                )
            });
            v.join("\n")
        };

        let fingerprint = |text: &str| {
            let mut trs = parse_gff3(text.as_bytes()).unwrap();
            trs.sort_by(|a, b| a.stable_id.cmp(&b.stable_id));
            trs.iter()
                .map(|t| {
                    let mut exons: Vec<(u64, u64)> =
                        t.exons.iter().map(|e| (e.start, e.end)).collect();
                    exons.sort_unstable();
                    format!(
                        "{}|{}|{}|{:?}|{:?}|{:?}|{exons:?}",
                        t.stable_id,
                        t.start,
                        t.end,
                        t.strand,
                        t.cdna_coding_start,
                        t.cdna_coding_end
                    )
                })
                .collect::<Vec<_>>()
        };

        let expected = fingerprint(&parent_first);
        assert!(!expected.is_empty(), "fixture parsed to nothing");
        assert_eq!(
            fingerprint(&child_first),
            expected,
            "reversing the file changed the transcript set"
        );
        assert_eq!(
            fingerprint(&coordinate_sorted),
            expected,
            "coordinate-sorting the file changed the transcript set"
        );
    }

    #[test]
    fn test_gff3_skips_malformed_coordinate_lines() {
        // Two lines: one valid mRNA, one with a non-numeric start. The malformed
        // line used to silently parse as start=0, end=0 — colliding with every
        // overlap query. It should now be skipped (with a logged warning),
        // leaving the valid line intact.
        let gff = "##gff-version 3
chr1\tensembl\tgene\t1000\t5000\t.\t+\t.\tID=gene:G1;Name=T;biotype=protein_coding
chr1\tensembl\tmRNA\tNOT_A_NUMBER\t5000\t.\t+\t.\tID=transcript:TX1;Parent=gene:G1;biotype=protein_coding
chr1\tensembl\tmRNA\t1000\t5000\t.\t+\t.\tID=transcript:TX2;Parent=gene:G1;biotype=protein_coding;tag=Ensembl_canonical
chr1\tensembl\texon\t1000\t1200\t.\t+\t.\tID=exon:E1;Parent=transcript:TX2;rank=1
chr1\tensembl\tCDS\t1050\t1200\t.\t+\t0\tID=CDS:P1;Parent=transcript:TX2";
        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        // Only TX2 should appear; TX1 had a bogus start and was skipped.
        assert_eq!(transcripts.len(), 1);
        assert_eq!(&*transcripts[0].stable_id, "TX2");
        assert_eq!(transcripts[0].start, 1000);
    }

    #[test]
    fn test_gff3_skips_zero_and_inverted_coordinate_lines() {
        // Both lines parse fine as u64 (unlike the non-numeric case above)
        // but are invalid GFF3: start=0 is out of the 1-based coordinate
        // system, and start > end is inverted. Left unchecked, either would
        // underflow the `- 1` conversions to 0-based offsets done downstream
        // (e.g. transcript exon/CDS math in fastvep-genome).
        let gff = "##gff-version 3
chr1\tensembl\tgene\t1000\t5000\t.\t+\t.\tID=gene:G1;Name=T;biotype=protein_coding
chr1\tensembl\tmRNA\t0\t5000\t.\t+\t.\tID=transcript:TX1;Parent=gene:G1;biotype=protein_coding
chr1\tensembl\tmRNA\t5000\t1000\t.\t+\t.\tID=transcript:TX2;Parent=gene:G1;biotype=protein_coding
chr1\tensembl\tmRNA\t1000\t5000\t.\t+\t.\tID=transcript:TX3;Parent=gene:G1;biotype=protein_coding;tag=Ensembl_canonical
chr1\tensembl\texon\t1000\t1200\t.\t+\t.\tID=exon:E1;Parent=transcript:TX3;rank=1
chr1\tensembl\tCDS\t1050\t1200\t.\t+\t0\tID=CDS:P1;Parent=transcript:TX3";
        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        // Only TX3 should appear; TX1 (start=0) and TX2 (start>end) were skipped.
        assert_eq!(transcripts.len(), 1);
        assert_eq!(&*transcripts[0].stable_id, "TX3");
        assert_eq!(transcripts[0].start, 1000);
    }

    #[test]
    fn test_parse_gff3_with_source_tags_every_transcript() {
        // The merged-cache path relies on per-file source tagging — without
        // it, transcripts from Ensembl and RefSeq runs are indistinguishable
        // in the SOURCE column.
        let transcripts = parse_gff3_with_source(sample_gff3().as_bytes(), "RefSeq").unwrap();
        assert!(!transcripts.is_empty());
        for tr in &transcripts {
            assert_eq!(tr.source.as_deref(), Some("RefSeq"));
        }
    }

    #[test]
    fn test_parse_gff3_default_source_is_gff3() {
        // Bare `parse_gff3()` must keep its historical "GFF3" label for
        // backwards compat with any caller (tests, web upload, etc.) that
        // doesn't thread a source through.
        let transcripts = parse_gff3(sample_gff3().as_bytes()).unwrap();
        assert!(!transcripts.is_empty());
        assert_eq!(transcripts[0].source.as_deref(), Some("GFF3"));
    }

    #[test]
    fn test_fasta_rejects_empty_header() {
        // An empty `>` line would silently make every following base part of an
        // unnamed sequence that no downstream query can fetch.
        let bad = ">\nACGT\n";
        let res = crate::fasta::FastaReader::from_reader(bad.as_bytes());
        assert!(res.is_err(), "FASTA with empty header should fail to parse");
    }

    // The records below are copied, verbatim, from the annotations Ensembl VEP 116.3's caches
    // were measured against: NCBI's RefSeq GFF3 (GCF_000001405.40, GRCh38.p14, with the contigs
    // named as Ensembl's FASTA names them) and Ensembl 116's. What each test asserts is what the
    // cache holds for that record: `docs/VEP_DIVERGENCE.md` Part 3 has the measurements.

    /// TPTE: a MANE Select transcript (`tag=MANE Select`, paired with `ENST00000618007.5`) and a second transcript of the same span.
    const REFSEQ_TPTE: &str = "21\tBestRefSeq\tgene\t10521583\t10605716\t.\t+\t.\tID=gene-TPTE;Dbxref=GeneID:7179,HGNC:HGNC:12023,MIM:604336;Name=TPTE;description=transmembrane phosphatase with tensin homology;gbkey=Gene;gene=TPTE;gene_biotype=protein_coding;gene_synonym=CT44,PTEN2,TPTE1\n\
21\tBestRefSeq\tmRNA\t10521583\t10605716\t.\t+\t.\tID=rna-NM_199261.4;Parent=gene-TPTE;Dbxref=Ensembl:ENST00000618007.5,GeneID:7179,GenBank:NM_199261.4,HGNC:HGNC:12023,MIM:604336;Name=NM_199261.4;gbkey=mRNA;gene=TPTE;product=transmembrane phosphatase with tensin homology%2C transcript variant 1;tag=MANE Select;transcript_id=NM_199261.4\n\
21\tBestRefSeq\texon\t10521583\t10521694\t.\t+\t.\tID=exon-NM_199261.4-1;Parent=rna-NM_199261.4;Dbxref=Ensembl:ENST00000618007.5,GeneID:7179,GenBank:NM_199261.4,HGNC:HGNC:12023,MIM:604336;gbkey=mRNA;gene=TPTE;product=transmembrane phosphatase with tensin homology%2C transcript variant 1;tag=MANE Select;transcript_id=NM_199261.4\n\
21\tBestRefSeq\tmRNA\t10521583\t10605716\t.\t+\t.\tID=rna-NM_199259.4;Parent=gene-TPTE;Dbxref=GeneID:7179,GenBank:NM_199259.4,HGNC:HGNC:12023,MIM:604336;Name=NM_199259.4;gbkey=mRNA;gene=TPTE;product=transmembrane phosphatase with tensin homology%2C transcript variant 2;transcript_id=NM_199259.4\n\
21\tBestRefSeq\texon\t10521583\t10521694\t.\t+\t.\tID=exon-NM_199259.4-1;Parent=rna-NM_199259.4;Dbxref=GeneID:7179,GenBank:NM_199259.4,HGNC:HGNC:12023,MIM:604336;gbkey=mRNA;gene=TPTE;product=transmembrane phosphatase with tensin homology%2C transcript variant 2;transcript_id=NM_199259.4\n\
";

    /// LOC102723475: two transcripts of one span and no MANE Select, `RefSeq Select` first in the file.
    const REFSEQ_KCNE1B: &str = "21\tBestRefSeq%2CGnomon\tgene\t7816677\t7829632\t.\t-\t.\tID=gene-LOC102723475;Dbxref=GeneID:102723475;Name=LOC102723475;description=potassium voltage-gated channel subfamily E regulatory subunit 1B;gbkey=Gene;gene=LOC102723475;gene_biotype=protein_coding;gene_synonym=KCNE1B\n\
21\tBestRefSeq\tmRNA\t7816677\t7829632\t.\t-\t.\tID=rna-NM_001369869.1;Parent=gene-LOC102723475;Dbxref=GeneID:102723475,GenBank:NM_001369869.1;Name=NM_001369869.1;gbkey=mRNA;gene=LOC102723475;product=potassium voltage-gated channel subfamily E regulatory subunit 1B%2C transcript variant 2;tag=RefSeq Select;transcript_id=NM_001369869.1\n\
21\tBestRefSeq\texon\t7829517\t7829632\t.\t-\t.\tID=exon-NM_001369869.1-1;Parent=rna-NM_001369869.1;Dbxref=GeneID:102723475,GenBank:NM_001369869.1;gbkey=mRNA;gene=LOC102723475;product=potassium voltage-gated channel subfamily E regulatory subunit 1B%2C transcript variant 2;tag=RefSeq Select;transcript_id=NM_001369869.1\n\
21\tBestRefSeq\tmRNA\t7816677\t7829632\t.\t-\t.\tID=rna-NM_001330065.1;Parent=gene-LOC102723475;Dbxref=GeneID:102723475,GenBank:NM_001330065.1;Name=NM_001330065.1;gbkey=mRNA;gene=LOC102723475;product=potassium voltage-gated channel subfamily E regulatory subunit 1B%2C transcript variant 1;transcript_id=NM_001330065.1\n\
21\tBestRefSeq\texon\t7829517\t7829632\t.\t-\t.\tID=exon-NM_001330065.1-1;Parent=rna-NM_001330065.1;Dbxref=GeneID:102723475,GenBank:NM_001330065.1;gbkey=mRNA;gene=LOC102723475;product=potassium voltage-gated channel subfamily E regulatory subunit 1B%2C transcript variant 1;transcript_id=NM_001330065.1\n\
";

    /// LINC00310: two lncRNA transcripts, the second (variant 2) shorter than the first.
    const REFSEQ_LINC00310: &str = "21\tBestRefSeq\tgene\t34180677\t34189919\t.\t+\t.\tID=gene-LINC00310;Dbxref=GeneID:114036,HGNC:HGNC:16414;Name=LINC00310;description=long intergenic non-protein coding RNA 310;gbkey=Gene;gene=LINC00310;gene_biotype=lncRNA;gene_synonym=C21orf82,NCRNA00310\n\
21\tBestRefSeq\tlnc_RNA\t34180677\t34189919\t.\t+\t.\tID=rna-NR_027266.1;Parent=gene-LINC00310;Dbxref=GeneID:114036,GenBank:NR_027266.1,HGNC:HGNC:16414;Name=NR_027266.1;gbkey=ncRNA;gene=LINC00310;product=long intergenic non-protein coding RNA 310%2C transcript variant 1;transcript_id=NR_027266.1\n\
21\tBestRefSeq\texon\t34180677\t34180793\t.\t+\t.\tID=exon-NR_027266.1-1;Parent=rna-NR_027266.1;Dbxref=GeneID:114036,GenBank:NR_027266.1,HGNC:HGNC:16414;gbkey=ncRNA;gene=LINC00310;product=long intergenic non-protein coding RNA 310%2C transcript variant 1;transcript_id=NR_027266.1\n\
21\tBestRefSeq\tlnc_RNA\t34180677\t34183245\t.\t+\t.\tID=rna-NR_027267.1;Parent=gene-LINC00310;Dbxref=GeneID:114036,GenBank:NR_027267.1,HGNC:HGNC:16414;Name=NR_027267.1;gbkey=ncRNA;gene=LINC00310;product=long intergenic non-protein coding RNA 310%2C transcript variant 2;transcript_id=NR_027267.1\n\
21\tBestRefSeq\texon\t34180677\t34180793\t.\t+\t.\tID=exon-NR_027267.1-1;Parent=rna-NR_027267.1;Dbxref=GeneID:114036,GenBank:NR_027267.1,HGNC:HGNC:16414;gbkey=ncRNA;gene=LINC00310;product=long intergenic non-protein coding RNA 310%2C transcript variant 2;transcript_id=NR_027267.1\n\
";

    /// A non-coding transcript of a protein-coding gene, of a transcribed pseudogene, and a microRNA precursor with its mature miRNA.
    const REFSEQ_NONCODING: &str = "21\tBestRefSeq\tgene\t5130871\t5154658\t.\t-\t.\tID=gene-LOC102724159;Dbxref=GeneID:102724159;Name=LOC102724159;description=periodic tryptophan protein 2 homolog;gbkey=Gene;gene=LOC102724159;gene_biotype=protein_coding\n\
21\tBestRefSeq\ttranscript\t5130871\t5154658\t.\t-\t.\tID=rna-NR_160695.1;Parent=gene-LOC102724159;Dbxref=GeneID:102724159,GenBank:NR_160695.1;Name=NR_160695.1;gbkey=misc_RNA;gene=LOC102724159;product=periodic tryptophan protein 2 homolog%2C transcript variant 2;transcript_id=NR_160695.1\n\
21\tBestRefSeq\texon\t5154623\t5154658\t.\t-\t.\tID=exon-NR_160695.1-1;Parent=rna-NR_160695.1;Dbxref=GeneID:102724159,GenBank:NR_160695.1;gbkey=misc_RNA;gene=LOC102724159;product=periodic tryptophan protein 2 homolog%2C transcript variant 2;transcript_id=NR_160695.1\n\
22\tBestRefSeq\tpseudogene\t50757086\t50799637\t.\t+\t.\tID=gene-RPL23AP82;Dbxref=GeneID:284942,HGNC:HGNC:33730;Name=RPL23AP82;description=ribosomal protein L23a pseudogene 82;gbkey=Gene;gene=RPL23AP82;gene_biotype=transcribed_pseudogene;gene_synonym=RPL23A_43_1761;pseudo=true\n\
22\tBestRefSeq\ttranscript\t50783729\t50799637\t.\t+\t.\tID=rna-NR_026982.1;Parent=gene-RPL23AP82;Dbxref=GeneID:284942,GenBank:NR_026982.1,HGNC:HGNC:33730;Name=NR_026982.1;gbkey=misc_RNA;gene=RPL23AP82;product=ribosomal protein L23a pseudogene 82%2C transcript variant 2;pseudo=true;transcript_id=NR_026982.1\n\
22\tBestRefSeq\texon\t50783729\t50784072\t.\t+\t.\tID=exon-NR_026982.1-1;Parent=rna-NR_026982.1;Dbxref=GeneID:284942,GenBank:NR_026982.1,HGNC:HGNC:33730;gbkey=misc_RNA;gene=RPL23AP82;product=ribosomal protein L23a pseudogene 82%2C transcript variant 2;pseudo=true;transcript_id=NR_026982.1\n\
22\tBestRefSeq\tgene\t20033139\t20033220\t.\t+\t.\tID=gene-MIR185;Dbxref=GeneID:406961,HGNC:HGNC:31556,MIM:615576,miRBase:MI0000482;Name=MIR185;description=microRNA 185;gbkey=Gene;gene=MIR185;gene_biotype=miRNA;gene_synonym=miR-185,MIRN185\n\
22\tBestRefSeq\tprimary_transcript\t20033139\t20033220\t.\t+\t.\tID=rna-NR_029706.1;Parent=gene-MIR185;Dbxref=GeneID:406961,GenBank:NR_029706.1,HGNC:HGNC:31556,MIM:615576,miRBase:MI0000482;Name=NR_029706.1;gbkey=precursor_RNA;gene=MIR185;product=microRNA 185;transcript_id=NR_029706.1\n\
22\tBestRefSeq\texon\t20033139\t20033220\t.\t+\t.\tID=exon-NR_029706.1-1;Parent=rna-NR_029706.1;Dbxref=GeneID:406961,GenBank:NR_029706.1,HGNC:HGNC:31556,MIM:615576,miRBase:MI0000482;gbkey=precursor_RNA;gene=MIR185;product=microRNA 185;transcript_id=NR_029706.1\n\
22\tBestRefSeq\tmiRNA\t20033153\t20033174\t.\t+\t.\tID=rna-MIR185;Parent=rna-NR_029706.1;Dbxref=GeneID:406961,miRBase:MIMAT0000455,HGNC:HGNC:31556,MIM:615576,miRBase:MI0000482;gbkey=ncRNA;gene=MIR185;product=hsa-miR-185-5p\n\
";

    /// MRTFA transcript variant 3: translation starts at a GUG, which `transl_except` reads as Met.
    const REFSEQ_MRTFA: &str = "22\tBestRefSeq\tgene\t40410289\t40636719\t.\t-\t.\tID=gene-MRTFA;Dbxref=GeneID:57591,HGNC:HGNC:14334,MIM:606078;Name=MRTFA;description=myocardin related transcription factor A;gbkey=Gene;gene=MRTFA;gene_biotype=protein_coding;gene_synonym=BSAC,MAL,MKL,MKL1,MRTF-A\n\
22\tBestRefSeq\tmRNA\t40410289\t40636719\t.\t-\t.\tID=rna-NM_001282661.3;Parent=gene-MRTFA;Dbxref=GeneID:57591,GenBank:NM_001282661.3,HGNC:HGNC:14334,MIM:606078;Name=NM_001282661.3;gbkey=mRNA;gene=MRTFA;product=myocardin related transcription factor A%2C transcript variant 3;transcript_id=NM_001282661.3\n\
22\tBestRefSeq\texon\t40552106\t40552367\t.\t-\t.\tID=exon-NM_001282661.3-3;Parent=rna-NM_001282661.3;Dbxref=GeneID:57591,GenBank:NM_001282661.3,HGNC:HGNC:14334,MIM:606078;gbkey=mRNA;gene=MRTFA;product=myocardin related transcription factor A%2C transcript variant 3;transcript_id=NM_001282661.3\n\
22\tBestRefSeq\tCDS\t40552106\t40552346\t.\t-\t0\tID=cds-NP_001269590.2;Parent=rna-NM_001282661.3;Dbxref=CCDS:CCDS74865.2,GeneID:57591,GenBank:NP_001269590.2,HGNC:HGNC:14334,MIM:606078;Name=NP_001269590.2;Note=isoform 2 is encoded by transcript variant 3%3B non-AUG (GUG) translation initiation codon;gbkey=CDS;gene=MRTFA;product=myocardin-related transcription factor A isoform 2;protein_id=NP_001269590.2;transl_except=(pos:complement(40552344..40552346)%2Caa:Met)\n\
";

    /// TXNRD2 transcript variant 2: a UGA recoded as selenocysteine, which is not an initiator.
    const REFSEQ_TXNRD2: &str = "22\tBestRefSeq\tgene\t19875522\t19941818\t.\t-\t.\tID=gene-TXNRD2;Dbxref=GeneID:10587,HGNC:HGNC:18155,MIM:606448;Name=TXNRD2;description=thioredoxin reductase 2;gbkey=Gene;gene=TXNRD2;gene_biotype=protein_coding;gene_synonym=GCCD5,SELZ,TR,TR-BETA,TR3,TRXR2,TXNR2\n\
22\tBestRefSeq\tmRNA\t19875522\t19941818\t.\t-\t.\tID=rna-NM_001352300.2;Parent=gene-TXNRD2;Dbxref=GeneID:10587,GenBank:NM_001352300.2,HGNC:HGNC:18155,MIM:606448;Name=NM_001352300.2;gbkey=mRNA;gene=TXNRD2;product=thioredoxin reductase 2%2C transcript variant 2;transcript_id=NM_001352300.2\n\
22\tBestRefSeq\texon\t19941701\t19941818\t.\t-\t.\tID=exon-NM_001352300.2-1;Parent=rna-NM_001352300.2;Dbxref=GeneID:10587,GenBank:NM_001352300.2,HGNC:HGNC:18155,MIM:606448;gbkey=mRNA;gene=TXNRD2;product=thioredoxin reductase 2%2C transcript variant 2;transcript_id=NM_001352300.2\n\
22\tBestRefSeq\tCDS\t19941701\t19941803\t.\t-\t0\tID=cds-NP_001339229.1;Parent=rna-NM_001352300.2;Dbxref=CCDS:CCDS87001.1,GeneID:10587,GenBank:NP_001339229.1,HGNC:HGNC:18155,MIM:606448;Name=NP_001339229.1;Note=UGA stop codon recoded as selenocysteine%3B isoform 2 precursor is encoded by transcript variant 2;gbkey=CDS;gene=TXNRD2;product=thioredoxin reductase 2%2C mitochondrial isoform 2 precursor;protein_id=NP_001339229.1;transl_except=(pos:complement(19877111..19877113)%2Caa:Sec)\n\
22\tBestRefSeq\tCDS\t19931030\t19931095\t.\t-\t2\tID=cds-NP_001339229.1;Parent=rna-NM_001352300.2;Dbxref=CCDS:CCDS87001.1,GeneID:10587,GenBank:NP_001339229.1,HGNC:HGNC:18155,MIM:606448;Name=NP_001339229.1;Note=UGA stop codon recoded as selenocysteine%3B isoform 2 precursor is encoded by transcript variant 2;gbkey=CDS;gene=TXNRD2;product=thioredoxin reductase 2%2C mitochondrial isoform 2 precursor;protein_id=NP_001339229.1;transl_except=(pos:complement(19877111..19877113)%2Caa:Sec)\n\
";

    /// Ensembl genes by where their symbol is from: HGNC Symbol, RFAM, NCBI gene (formerly Entrezgene), and none.
    const ENSEMBL_GENES: &str = "21\tensembl_havana\tgene\t10521553\t10606140\t.\t+\t.\tID=gene:ENSG00000274391;Name=TPTE;biotype=protein_coding;description=transmembrane phosphatase with tensin homology [Source:HGNC Symbol%3BAcc:HGNC:12023];gene_id=ENSG00000274391;logic_name=ensembl_havana_gene_homo_sapiens;version=6\n\
22\tensembl\tncRNA_gene\t23132730\t23133005\t.\t-\t.\tID=gene:ENSG00000283438;Name=Metazoa_SRP;biotype=misc_RNA;description=Metazoan signal recognition particle RNA [Source:RFAM%3BAcc:RF00017];gene_id=ENSG00000283438;logic_name=ncrna_homo_sapiens;version=1\n\
22\thavana\tncRNA_gene\t22559343\t22566602\t.\t+\t.\tID=gene:ENSG00000220891;Name=LL22NC03-63E9.3;biotype=lncRNA;description=uncharacterized LOC648691 [Source:NCBI gene (formerly Entrezgene)%3BAcc:648691];gene_id=ENSG00000220891;logic_name=havana_homo_sapiens;version=1\n\
21\thavana\tncRNA_gene\t25928754\t25952614\t.\t+\t.\tID=gene:ENSG00000233783;biotype=lncRNA;description=novel transcript;gene_id=ENSG00000233783;logic_name=havana_homo_sapiens;version=9\n\
";

    /// A readthrough transcript (`tag=...,readthrough_transcript`) of SPECC1L-ADORA2A.
    const ENSEMBL_READTHROUGH: &str = "22\thavana\tgene\t24270898\t24442356\t.\t+\t.\tID=gene:ENSG00000258555;Name=SPECC1L-ADORA2A;biotype=protein_coding;description=SPECC1L-ADORA2A readthrough (NMD candidate) [Source:HGNC Symbol%3BAcc:HGNC:49185];gene_id=ENSG00000258555;logic_name=havana_homo_sapiens;version=6\n\
22\thavana\tmRNA\t24270898\t24442356\t.\t+\t.\tID=transcript:ENST00000358654;Parent=gene:ENSG00000258555;Name=SPECC1L-ADORA2A-201;biotype=nonsense_mediated_decay;tag=gencode_basic,gencode_primary,Ensembl_canonical,readthrough_transcript;transcript_id=ENST00000358654;transcript_support_level=2;version=2\n\
22\thavana\texon\t24270898\t24270983\t.\t+\t.\tParent=transcript:ENST00000358654;Name=ENSE00001745229;constitutive=1;ensembl_end_phase=-1;ensembl_phase=-1;exon_id=ENSE00001745229;rank=1;version=1\n\
";

    fn named<'a>(transcripts: &'a [Transcript], id: &str) -> &'a Transcript {
        transcripts
            .iter()
            .find(|t| &*t.stable_id == id)
            .unwrap_or_else(|| {
                panic!(
                    "no transcript {id}: {:?}",
                    transcripts
                        .iter()
                        .map(|t| &*t.stable_id)
                        .collect::<Vec<_>>()
                )
            })
    }

    /// The lines of a block with two transcripts and a gene (gene, transcript, exon, transcript,
    /// exon) with the transcripts in the other order.
    fn swapped(block: &str) -> String {
        let l: Vec<&str> = block.lines().collect();
        [l[0], l[3], l[4], l[1], l[2]].join("\n")
    }

    /// Three genes of GENCODE 46 as the file has them (`fastvep-cli/fixtures/gencode/genes.gff3`):
    /// OR4F5 with an `hgnc_id`, DDX11L2 with a `gene_name` and none, and a lncRNA whose
    /// `gene_name` is its own accession.
    const GENCODE: &str = include_str!("../../fastvep-cli/fixtures/gencode/genes.gff3");

    /// #199: GENCODE names a gene in `gene_name` and gives its HGNC id in `hgnc_id`, where Ensembl
    /// writes `Name` and describes the source. The symbol was read from `Name` and `gene` only, so
    /// every GENCODE gene had none: `SYMBOL`, `SYMBOL_SOURCE` and `HGNC_ID` were empty on 1,136,291
    /// of the 1,168,692 rows of a run over chr21 and chr22 that Ensembl 112's GFF3 names.
    #[test]
    fn a_gencode_gene_is_named_by_its_gene_name_and_has_its_hgnc_id() {
        let transcripts = parse_gff3(GENCODE.as_bytes()).unwrap();
        let or4f5 = named(&transcripts, "ENST00000641515.2");
        assert_eq!(or4f5.gene.symbol.as_deref(), Some("OR4F5"));
        assert_eq!(or4f5.gene.symbol_source.as_deref(), Some("HGNC"));
        assert_eq!(or4f5.gene.hgnc_id.as_deref(), Some("HGNC:14825"));
    }

    /// 49 of the 1,616 genes with a symbol on chr1 have no `hgnc_id`, and Ensembl's GFF3 says their
    /// symbol is from `RFAM` or `NCBI gene` where GENCODE says nothing. The symbol is read and no
    /// source is made up for it.
    #[test]
    fn a_gencode_gene_with_a_name_and_no_hgnc_id_has_a_symbol_and_no_source() {
        let transcripts = parse_gff3(GENCODE.as_bytes()).unwrap();
        let ddx11l2 = named(&transcripts, "ENST00000456328.2");
        assert_eq!(ddx11l2.gene.symbol.as_deref(), Some("DDX11L2"));
        assert_eq!(ddx11l2.gene.symbol_source, None);
        assert_eq!(ddx11l2.gene.hgnc_id, None);
    }

    /// GENCODE writes the accession as `gene_name` of a gene without a symbol: 673 of the 2,289
    /// genes of chr1, and Ensembl's GFF3 has no `Name` for any of them. It is not a symbol, so the
    /// gene has none, as it has none in Ensembl's.
    #[test]
    fn a_gencode_gene_whose_gene_name_is_its_accession_has_no_symbol() {
        let transcripts = parse_gff3(GENCODE.as_bytes()).unwrap();
        let unnamed = named(&transcripts, "ENST00000642116.1");
        assert_eq!(unnamed.gene.symbol, None);
        assert_eq!(unnamed.gene.symbol_source, None);
        assert_eq!(unnamed.gene.hgnc_id, None);
    }

    /// A file that leaves the gene lines out (a GFF3 cut down to its transcripts) is named by the
    /// `gene_name` and `hgnc_id` of its transcripts, as Ensembl VEP's `--gff` reader does.
    #[test]
    fn a_gencode_transcript_with_no_gene_record_names_its_gene_itself() {
        let transcripts_only: String = GENCODE
            .lines()
            .filter(|l| l.split('\t').nth(2) != Some("gene"))
            .collect::<Vec<_>>()
            .join("\n");
        let transcripts = parse_gff3(transcripts_only.as_bytes()).unwrap();

        let or4f5 = named(&transcripts, "ENST00000641515.2");
        assert_eq!(or4f5.gene.symbol.as_deref(), Some("OR4F5"));
        assert_eq!(or4f5.gene.symbol_source.as_deref(), Some("HGNC"));
        assert_eq!(or4f5.gene.hgnc_id.as_deref(), Some("HGNC:14825"));
        assert_eq!(
            named(&transcripts, "ENST00000456328.2")
                .gene
                .symbol
                .as_deref(),
            Some("DDX11L2")
        );
        assert_eq!(named(&transcripts, "ENST00000642116.1").gene.symbol, None);
    }

    /// `Name` is read before `gene_name`, and `gene_name` before `gene`.
    #[test]
    fn the_symbol_is_read_from_name_then_gene_name_then_gene() {
        let attrs = |text: &str| parse_attributes(text);
        assert_eq!(
            gene_symbol(&attrs("Name=A;gene_name=B;gene=C")).as_deref(),
            Some("A")
        );
        assert_eq!(
            gene_symbol(&attrs("gene_name=B;gene=C")).as_deref(),
            Some("B")
        );
        assert_eq!(gene_symbol(&attrs("gene=C")).as_deref(), Some("C"));
        // The accession is no symbol, so the next attribute is read.
        assert_eq!(
            gene_symbol(&attrs("gene_name=ENSG00000290826;gene=C")).as_deref(),
            Some("C")
        );
        assert_eq!(gene_symbol(&attrs("gene_name=ENSG00000290826")), None);
        assert_eq!(gene_symbol(&attrs("ID=x")), None);
    }

    #[test]
    fn an_ensembl_gene_accession_is_told_from_a_symbol() {
        for accession in [
            "ENSG00000290826",
            "ENSG00000290826.1",
            "ENSG00000182378.14_PAR_Y",
            "ENSMUSG00000064370",
            "ENSDARG00000099999.2",
        ] {
            assert!(is_ensembl_gene_accession(accession), "{accession}");
        }
        for symbol in [
            "",
            "ENS",
            "ENSA",             // endosulfine alpha, an HGNC symbol
            "ENSG",             // no digits
            "ENSG0000029082",   // ten digits
            "ENSG000002908261", // twelve
            "ENSG00000290826.",
            "ENSG00000290826.1x",
            "ENSG00000290826_PAR_X",
            "ENST00000456328.2", // a transcript
            "ENSE00002234944",   // an exon
            "ensg00000290826",
            "DDX11L2",
            "MIR1302-2HG",
            "Y_RNA",
            "U6",
            "AL627309.1",
        ] {
            assert!(!is_ensembl_gene_accession(symbol), "{symbol}");
        }
    }

    /// Ensembl VEP's RefSeq cache writes `EntrezGene` as the symbol source of every gene it has a
    /// symbol for, and no HGNC ID on any row, though the GFF3's `Dbxref` has one (`prefetch_gene_ids`
    /// takes the gene's EntrezGene cross-reference and nothing else). 16,271 rows of a run over
    /// chr21 and chr22 have the one and none the other.
    #[test]
    fn a_refseq_gene_with_a_gene_id_has_entrezgene_for_its_symbol_source_and_no_hgnc_id() {
        let transcripts = parse_gff3(REFSEQ_TPTE.as_bytes()).unwrap();
        let tpte = named(&transcripts, "NM_199261.4");
        assert_eq!(tpte.gene.symbol.as_deref(), Some("TPTE"));
        assert_eq!(tpte.gene.symbol_source.as_deref(), Some("EntrezGene"));
        assert_eq!(tpte.gene.hgnc_id, None);
    }

    /// An Ensembl gene says where its symbol is from at the end of its description. Of the 2,031
    /// genes of the Ensembl cache run: 1,153 say `HGNC Symbol` and have symbol source `HGNC` and
    /// the accession as `HGNC_ID`, 27 say `RFAM`, 13 say `NCBI gene (formerly Entrezgene)` and 838
    /// say nothing and have neither. The ten `EntrezGene` genes that have an HGNC ID too have it
    /// from another gene of the same symbol (`merge_features`), which is not in the GFF3.
    #[test]
    fn an_ensembl_genes_symbol_source_and_hgnc_id_are_read_from_its_description() {
        let mut gff = ENSEMBL_GENES.to_string();
        let mut genes: Vec<(String, String, u64)> = gff
            .lines()
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let id = f[8]
                    .split(';')
                    .find_map(|a| a.strip_prefix("ID=gene:"))
                    .unwrap();
                (id.to_string(), f[0].to_string(), f[3].parse().unwrap())
            })
            .collect();
        // a label Ensembl has and the cache run did not show: not guessed at
        gff.push_str(
            "\n21\tensembl\tgene\t100\t900\t.\t+\t.\tID=gene:ENSG_VEGA;Name=X;biotype=lncRNA;description=x [Source:Clone-based (Vega) gene%3BAcc:OTTHUMG00000001]",
        );
        genes.push(("ENSG_VEGA".to_string(), "21".to_string(), 100));
        for (gene, chrom, start) in &genes {
            gff.push_str(&format!(
                "\n{chrom}\tensembl\tmRNA\t{start}\t{end}\t.\t+\t.\tID=transcript:T_{gene};Parent=gene:{gene};biotype=lncRNA;transcript_id=T_{gene}\n{chrom}\tensembl\texon\t{start}\t{end}\t.\t+\t.\tParent=transcript:T_{gene};rank=1",
                end = start + 50
            ));
        }
        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        let origin = |gene: &str| {
            let t = named(&transcripts, &format!("T_{gene}"));
            (t.gene.symbol_source.clone(), t.gene.hgnc_id.clone())
        };
        let some = |a: &str, b: Option<&str>| (Some(a.to_string()), b.map(str::to_string));
        assert_eq!(
            origin("ENSG00000274391"),
            some("HGNC", Some("HGNC:12023")),
            "HGNC Symbol"
        );
        assert_eq!(origin("ENSG00000283438"), some("RFAM", None), "RFAM");
        assert_eq!(
            origin("ENSG00000220891"),
            some("EntrezGene", None),
            "NCBI gene (formerly Entrezgene)"
        );
        assert_eq!(origin("ENSG00000233783"), (None, None), "no source named");
        assert_eq!(origin("ENSG_VEGA"), (None, None), "a label not measured");
    }

    /// A RefSeq gene with a MANE Select transcript has it for its canonical one (640 genes of 640
    /// on chr21 and chr22); RefSeq writes the tag `MANE Select`, with a space, and pairs the
    /// transcript with Ensembl's in its Dbxref, which VEP's cache writes as `MANE_SELECT`. Without
    /// one it is the transcript that spans the most of the genome, and of equal ones the first in
    /// the file (451 genes of 455), which is not the longest in exons or in CDS.
    #[test]
    fn the_canonical_transcript_of_a_refseq_gene_is_its_mane_select_else_its_longest_span_else_its_first(
    ) {
        let transcripts = parse_gff3(REFSEQ_TPTE.as_bytes()).unwrap();
        let mane = named(&transcripts, "NM_199261.4");
        assert!(mane.canonical);
        assert_eq!(mane.mane_select.as_deref(), Some("ENST00000618007.5"));
        let other = named(&transcripts, "NM_199259.4");
        assert!(!other.canonical, "the same span as the MANE transcript");
        assert_eq!(other.mane_select, None);

        // equal spans: the first in the file, whichever that is
        let canonical = |gff: &str| -> Vec<String> {
            let mut c: Vec<String> = parse_gff3(gff.as_bytes())
                .unwrap()
                .iter()
                .filter(|t| t.canonical)
                .map(|t| t.stable_id.to_string())
                .collect();
            c.sort();
            c
        };
        assert_eq!(canonical(REFSEQ_KCNE1B), ["NM_001369869.1"]);
        assert_eq!(
            canonical(&swapped(REFSEQ_KCNE1B)),
            ["NM_001330065.1"],
            "the other one once it comes first"
        );

        // unequal spans: the longest, whichever comes first
        assert_eq!(canonical(REFSEQ_LINC00310), ["NR_027266.1"]);
        assert_eq!(
            canonical(&swapped(REFSEQ_LINC00310)),
            ["NR_027266.1"],
            "the longer of the two, though it is second in the file"
        );
    }

    /// What a parse of the lines of a tabix read decides about a gene depends on whether the read
    /// has the whole gene (see `a_tabix_read_gives_each_transcript_the_canonical_flag...` in
    /// `tests/gff_tabix_canonical.rs` for the read itself).
    fn parse_in_scope(gff: &str, scope: Scope<'_>) -> Parsed {
        parse_gff3_lines(gff.lines().map(|l| Ok(l.to_string())), scope).unwrap()
    }

    /// 505 groups of transcripts of one gene with the same start and end on chromosomes 21 and 22
    /// of NCBI's GFF3: 122 are in the order of their text in the file as NCBI writes it and after a
    /// stable sort by position, and all 505 after `sort -k1,1 -k4,4n -k5,5n` (measured). Half of any
    /// pairs are in that order whatever was done to the file, so a few groups say nothing.
    #[test]
    fn the_text_order_warning_needs_twenty_groups_and_nine_in_ten_of_them_in_text_order() {
        assert!(text_order_warning(505, 505, 49).is_some(), "a plain sort");
        assert!(text_order_warning(20, 18, 3).is_some());
        assert!(text_order_warning(20, 17, 3).is_none(), "85 %");
        assert!(
            text_order_warning(19, 19, 3).is_none(),
            "too few to tell from luck"
        );
        assert!(
            text_order_warning(505, 122, 49).is_none(),
            "NCBI's own order"
        );
        let text = text_order_warning(505, 505, 49).unwrap();
        assert!(text.contains("505 of 505 such groups") && text.contains("For 49 genes"));
        assert!(text.contains("sort -s -k1,1 -k4,4n"), "{text}");
    }

    #[test]
    fn a_gene_that_an_interval_of_the_read_holds_whole_is_judged_as_in_a_whole_file() {
        // LINC00310 is 34,180,677-34,189,919
        let whole = [("21".to_string(), 34_000_000, 34_300_000)];
        let parsed = parse_in_scope(REFSEQ_LINC00310, Scope::Regions(&whole));
        assert!(named(&parsed.transcripts, "NR_027266.1").canonical);
        assert!(!named(&parsed.transcripts, "NR_027267.1").canonical);
        assert!(parsed.partial_genes.is_empty());
        // the interval has to be on the gene's contig
        let elsewhere = [("22".to_string(), 1, 100_000_000)];
        let parsed = parse_in_scope(REFSEQ_LINC00310, Scope::Regions(&elsewhere));
        assert!(parsed.transcripts.iter().all(|t| !t.canonical));
        assert_eq!(parsed.partial_genes.len(), 1);
    }

    #[test]
    fn a_gene_across_the_edge_of_an_interval_is_not_judged_and_is_handed_back() {
        // the interval ends in the gene: the transcripts that were read are not all of them
        let edge = [("21".to_string(), 34_000_000, 34_185_000)];
        let parsed = parse_in_scope(REFSEQ_LINC00310, Scope::Regions(&edge));
        assert!(
            parsed.transcripts.iter().all(|t| !t.canonical),
            "the longest of what was read is not the longest of the gene"
        );
        let [gene] = &parsed.partial_genes[..] else {
            panic!(
                "one gene is handed back, not {}",
                parsed.partial_genes.len()
            );
        };
        assert_eq!(
            (gene.chromosome.as_str(), gene.start, gene.end),
            ("21", 34_180_677, 34_189_919)
        );
        assert_eq!(gene.members.len(), 2);
        // two intervals that together cover the gene hold it whole in neither
        let halves = [
            ("21".to_string(), 34_000_000, 34_185_000),
            ("21".to_string(), 34_185_001, 34_300_000),
        ];
        let parsed = parse_in_scope(REFSEQ_LINC00310, Scope::Regions(&halves));
        assert_eq!(parsed.partial_genes.len(), 1);
    }

    /// The MANE Select tag is the transcript's own: where one was read the gene is settled by it,
    /// whether or not the gene was read whole, and nothing is handed back. Where none was read the
    /// gene is not settled by what was, because the MANE transcript may be one that was not read.
    #[test]
    fn a_mane_select_transcript_that_was_read_settles_its_gene_wherever_the_interval_ends() {
        let edge = [("21".to_string(), 10_500_000, 10_550_000)];
        let parsed = parse_in_scope(REFSEQ_TPTE, Scope::Regions(&edge));
        assert!(named(&parsed.transcripts, "NM_199261.4").canonical);
        assert!(!named(&parsed.transcripts, "NM_199259.4").canonical);
        assert!(parsed.partial_genes.is_empty());

        // the same gene with the MANE transcript not among the lines
        let without: String = REFSEQ_TPTE
            .lines()
            .filter(|l| !l.contains("NM_199261.4"))
            .collect::<Vec<_>>()
            .join("\n");
        let parsed = parse_in_scope(&without, Scope::Regions(&edge));
        assert!(parsed.transcripts.iter().all(|t| !t.canonical));
        assert_eq!(parsed.partial_genes.len(), 1);
    }

    /// What Ensembl VEP's RefSeq cache calls the biotype of a RefSeq transcript, and that the
    /// mature miRNA of a precursor is not a transcript of its own: neither the cache nor VEP's
    /// `--gff` reader has one, and fastVEP wrote 115 rows' worth of them on chr21 and chr22.
    #[test]
    fn refseq_biotypes_are_the_ones_ensembls_refseq_cache_holds() {
        let gff = format!("{REFSEQ_LINC00310}\n{REFSEQ_NONCODING}");
        let transcripts = parse_gff3(gff.as_bytes()).unwrap();
        let biotype = |id: &str| named(&transcripts, id).biotype.to_string();
        assert_eq!(
            biotype("NR_027266.1"),
            "lncRNA",
            "an lnc_RNA (`--gff`: ncRNA)"
        );
        assert_eq!(
            biotype("NR_160695.1"),
            "misc_RNA",
            "a non-coding transcript of a protein-coding gene"
        );
        assert_eq!(
            biotype("NR_026982.1"),
            "transcribed_pseudogene",
            "a transcript of a transcribed pseudogene (`--gff`: misc_RNA)"
        );
        assert_eq!(biotype("NR_029706.1"), "miRNA", "a precursor");
        assert!(
            transcripts.iter().all(|t| &*t.stable_id != "rna-MIR185"),
            "the mature miRNA is not a transcript: {:?}",
            transcripts
                .iter()
                .map(|t| &*t.stable_id)
                .collect::<Vec<_>>()
        );
        // the parent can come after the child
        let reversed: String = gff.lines().rev().collect::<Vec<_>>().join("\n");
        let transcripts = parse_gff3(reversed.as_bytes()).unwrap();
        assert!(transcripts.iter().all(|t| &*t.stable_id != "rna-MIR185"));
    }

    /// A `transl_except` that reads the first codon as Met is the one recoding that changes what
    /// VEP calls the reference residue (MRTFA's `GUG` start: `M` in the cache, `V` from the code
    /// table); a selenocysteine is read through from the CDS alone and is not an initiator.
    #[test]
    fn a_transl_except_met_on_the_first_codon_is_an_initiator_met() {
        let mrtfa = parse_gff3(REFSEQ_MRTFA.as_bytes()).unwrap();
        assert!(named(&mrtfa, "NM_001282661.3").initiator_met);
        let txnrd2 = parse_gff3(REFSEQ_TXNRD2.as_bytes()).unwrap();
        assert!(!named(&txnrd2, "NM_001352300.2").initiator_met);
        // the same recoding anywhere else in the CDS is not the initiator
        let moved = REFSEQ_MRTFA.replace(
            "complement(40552344..40552346)",
            "complement(40552200..40552202)",
        );
        let moved = parse_gff3(moved.as_bytes()).unwrap();
        assert!(!named(&moved, "NM_001282661.3").initiator_met);
    }

    /// Ensembl VEP's cache has no readthrough transcript (`AnnotationSource::Database::Transcript`
    /// skips them), and Ensembl's GFF3 export carries neither `cds_start_NF` nor `cds_end_NF`
    /// where GENCODE's does, so only the first leaves the flags to be read from the sequence. A
    /// GENCODE record names the flags in VEP's order, start first.
    #[test]
    fn readthrough_and_the_origin_of_the_cds_flags_are_read_from_the_record() {
        let transcripts = parse_gff3(ENSEMBL_READTHROUGH.as_bytes()).unwrap();
        let t = named(&transcripts, "ENST00000358654");
        assert!(t.readthrough);
        assert!(
            t.canonical,
            "tagged Ensembl_canonical, which the cache never sees"
        );
        assert!(t.cds_flags_from_sequence);

        let gencode = "chr1\thavana\tgene\t100\t900\t.\t+\t.\tID=ENSG1.1;gene_id=ENSG1.1;gene_name=G;gene_type=protein_coding
chr1\thavana\ttranscript\t100\t900\t.\t+\t.\tID=ENST1.1;Parent=ENSG1.1;gene_id=ENSG1.1;transcript_id=ENST1.1;transcript_type=protein_coding;tag=cds_end_NF,cds_start_NF,basic
chr1\thavana\texon\t100\t900\t.\t+\t.\tID=exon:ENST1.1:1;Parent=ENST1.1;exon_number=1";
        let transcripts = parse_gff3(gencode.as_bytes()).unwrap();
        let t = named(&transcripts, "ENST1.1");
        assert_eq!(t.flags, ["cds_start_NF", "cds_end_NF"]);
        assert!(!t.cds_flags_from_sequence && !t.readthrough);
    }

    /// A gene with one transcript of the given exons, whose CDS is `cds` on `strand`, each CDS
    /// record carrying `phase`.
    fn gff_with(strand: &str, exons: &[(u64, u64)], cds: &[(u64, u64)], phase: &str) -> String {
        let (lo, hi) = (
            exons.iter().map(|e| e.0).min().unwrap(),
            exons.iter().map(|e| e.1).max().unwrap(),
        );
        let mut gff = format!(
            "chr1\tx\tgene\t{lo}\t{hi}\t.\t{strand}\t.\tID=gene-A;Name=A;gene_biotype=protein_coding\n\
             chr1\tx\tmRNA\t{lo}\t{hi}\t.\t{strand}\t.\tID=rna-NM_1.1;Parent=gene-A;transcript_id=NM_1.1\n"
        );
        for (i, (s, e)) in exons.iter().enumerate() {
            gff.push_str(&format!(
                "chr1\tx\texon\t{s}\t{e}\t.\t{strand}\t.\tID=exon-{i};Parent=rna-NM_1.1\n"
            ));
        }
        for (s, e) in cds {
            gff.push_str(&format!(
                "chr1\tx\tCDS\t{s}\t{e}\t.\t{strand}\t{phase}\tID=cds-1;Parent=rna-NM_1.1;protein_id=NP_1.1\n"
            ));
        }
        gff
    }

    /// A CDS whose phase is `.` has no phase, which Ensembl VEP reads as a coding sequence that
    /// starts whole. It was read as -1 and then as `u64::MAX` bases to pad the first codon with:
    /// a run with a FASTA stopped in `capacity overflow`, one without in an overflow, and a
    /// release build wrapped.
    #[test]
    fn a_cds_with_no_phase_starts_whole_and_the_others_are_moved_as_before() {
        let start_phase = |phase: &str, strand: &str| {
            let gff = gff_with(strand, &[(100, 400)], &[(120, 380)], phase);
            let transcripts = parse_gff3(gff.as_bytes()).unwrap();
            assert_eq!(transcripts.len(), 1, "{phase}");
            transcripts[0].codon_table_start_phase
        };
        for strand in ["+", "-"] {
            // no phase: `.`, and `-1`, which VEP accepts as the same
            assert_eq!(start_phase(".", strand), 0, "`.` on {strand}");
            assert_eq!(start_phase("-1", strand), 0, "`-1` on {strand}");
            // GFF3's phase is the bases to skip, Ensembl's the bases the previous exon supplies
            assert_eq!(start_phase("0", strand), 0);
            assert_eq!(start_phase("1", strand), 2);
            assert_eq!(start_phase("2", strand), 1);
        }
    }

    /// Ensembl VEP stops on a CDS phase that is not one (`Bad value (x) for exon phase. Should only
    /// be -1,0,1,2`, checked on 116.3 for `x` and `3`), and so does this, naming the record, because
    /// a frame it guessed would be a plausible protein for a transcript it is not the frame of. A
    /// phase that nothing reads, on any other kind of record, is left alone as before.
    #[test]
    fn a_cds_phase_that_is_not_a_phase_stops_the_parse_and_names_the_record() {
        for bad in ["x", "3", "1.5", "", "-2"] {
            let gff = gff_with("+", &[(100, 400)], &[(120, 380)], bad);
            let err = parse_gff3(gff.as_bytes()).expect_err(bad);
            let msg = format!("{err:#}");
            assert!(
                msg.contains("chr1:120-380") && msg.contains("NM_1.1") && msg.contains("phase"),
                "`{bad}`: {msg}"
            );
        }
        // an exon whose phase column is nonsense is not a CDS: nothing reads it
        let gff = gff_with("+", &[(100, 400)], &[(120, 380)], "0")
            .replace("exon\t100\t400\t.\t+\t.", "exon\t100\t400\t.\t+\tx");
        assert_eq!(parse_gff3(gff.as_bytes()).unwrap().len(), 1);
    }

    /// Exons that share a base give it two places in the cDNA. Ensembl VEP 116.3 leaves such a
    /// transcript out where the exons have no `rank` (RefSeq's) and keeps it, reads nonsense off it
    /// and stops under `--hgvs` where they do. Here the transcript is left out and its neighbours
    /// are not, in either order and whatever the strand: it used to stop the run in a slice of
    /// the spliced sequence that started after it ended.
    #[test]
    fn a_transcript_whose_exons_overlap_is_left_out_and_the_others_are_kept() {
        let ok = gff_with("+", &[(100, 400), (600, 900)], &[(120, 380)], "0")
            .replace("NM_1.1", "NM_2.1")
            .replace("gene-A", "gene-B")
            .replace("NP_1.1", "NP_2.1")
            .replace("cds-1", "cds-2")
            .replace("exon-", "exonb-");
        for (strand, exons) in [
            ("+", [(1000, 1299), (1200, 1500)]),
            ("-", [(1200, 1500), (1000, 1299)]),
            // the same exon twice
            ("+", [(1000, 1299), (1000, 1299)]),
            // one inside the other
            ("+", [(1000, 1500), (1100, 1200)]),
        ] {
            let bad = gff_with(strand, &exons, &[(1050, 1250)], "0");
            for gff in [format!("{bad}{ok}"), format!("{ok}{bad}")] {
                let transcripts = parse_gff3(gff.as_bytes()).unwrap();
                let ids: Vec<&str> = transcripts.iter().map(|t| &*t.stable_id).collect();
                assert_eq!(ids, ["NM_2.1"], "{strand} {exons:?}");
            }
        }
        // exons that touch, one base after the other, are not overlapping
        let adjacent = gff_with("+", &[(1000, 1299), (1300, 1500)], &[(1050, 1450)], "0");
        assert_eq!(parse_gff3(adjacent.as_bytes()).unwrap().len(), 1);
    }

    /// The first codon of a reverse-strand CDS is looked up in `transl_except` from the base two
    /// before its end; a CDS that ends in base 1 or 2 has none, and the subtraction that found it
    /// stopped a build with overflow checks (the test profile) and wrapped in the release one.
    #[test]
    fn a_reverse_strand_cds_that_ends_in_the_first_bases_of_the_contig_is_read() {
        for end in [1, 2] {
            let gff = gff_with("-", &[(1, 50)], &[(1, end)], "0");
            let transcripts = parse_gff3(gff.as_bytes()).unwrap();
            assert_eq!(transcripts.len(), 1, "CDS 1-{end}");
            assert!(!transcripts[0].initiator_met);
        }
    }
}
