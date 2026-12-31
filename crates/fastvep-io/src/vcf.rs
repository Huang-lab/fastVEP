use anyhow::{Context, Result};
use fastvep_core::{Allele, GenomicPosition, Strand, VariantType};
use std::io::{BufRead, BufReader, Read};

use crate::sv_record::{self, Skipped};
use crate::variant::{VariationFeature, VcfFields};

/// What a reader may be told to do with the records it reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ParseOptions {
    /// `--max_sv_size`: a variant whose end is more than this far from its start is not annotated
    /// (VEP: "variant size (N) is bigger than --max_sv_size"). `None` is VEP's `-1`.
    pub max_sv_size: Option<u64>,
    /// Read an insertion (`<INS>`, a mobile element insertion) as the point between `POS` and
    /// `POS + 1`, as the VCF specification describes it. Ensembl VEP reads one that has an `SVLEN`
    /// as the interval of that many bases after `POS`, which is the default here as well: the
    /// interval can reach an exon that the point does not, so a long insertion has terms that its
    /// insertion point has not.
    pub insertion_as_point: bool,
}

/// VEP's default of `--max_sv_size`.
pub const DEFAULT_MAX_SV_SIZE: u64 = 10_000_000;

impl Default for ParseOptions {
    fn default() -> Self {
        Self {
            max_sv_size: Some(DEFAULT_MAX_SV_SIZE),
            insertion_as_point: false,
        }
    }
}

/// Parse a VCF file and yield VariationFeatures.
pub struct VcfParser<R: Read> {
    reader: BufReader<R>,
    header_lines: Vec<String>,
    line_buf: String,
    /// Lines read so far, for a message that says where.
    line_no: u64,
    lenient: bool,
    quiet: bool,
    skipped: u64,
    /// Records Ensembl VEP skips too (a structural variant of a type it has no class for, a
    /// deletion with no extent, a variant beyond `--max_sv_size`), which are told of and counted
    /// apart from the ones that could not be read.
    declined: u64,
    options: ParseOptions,
}

/// How many skipped records a lenient parser says so for, one by one; the rest are counted.
const SKIPPED_REPORTED: u64 = 10;

impl<R: Read> VcfParser<R> {
    pub fn new(reader: R) -> Result<Self> {
        let mut buf_reader = BufReader::new(reader);
        let mut header_lines = Vec::new();
        let mut line_buf = String::new();
        let mut line_no = 0u64;

        // Read header lines
        loop {
            line_buf.clear();
            let bytes = buf_reader.read_line(&mut line_buf)?;
            if bytes == 0 {
                break;
            }
            line_no += 1;
            // A byte order mark in front of the first line is not part of it (Windows editors
            // write one), and left in place it made `##fileformat` a data line.
            if header_lines.is_empty() {
                if let Some(rest) = line_buf.strip_prefix('\u{feff}') {
                    line_buf = rest.to_string();
                }
            }
            let trimmed = line_buf.trim_end();
            if trimmed.starts_with('#') {
                header_lines.push(trimmed.to_string());
            } else {
                // This is the first data line; keep it in line_buf
                break;
            }
        }

        Ok(Self {
            reader: buf_reader,
            header_lines,
            line_buf,
            line_no,
            lenient: false,
            quiet: false,
            skipped: 0,
            declined: 0,
            options: ParseOptions::default(),
        })
    }

    /// Read with these options.
    pub fn with_options(mut self, options: ParseOptions) -> Self {
        self.options = options;
        self
    }

    /// Skip a record that cannot be read, with a message on stderr for the first few and a count
    /// for the rest ([`Self::skipped`]), instead of stopping at it.
    ///
    /// Ensembl VEP does this (a warning, and the next line), and a whole-genome run that is lost
    /// at its millionth record for a malformed line it could have told the user about is the
    /// worse of the two. What stops the run is still a file that cannot be read at all.
    pub fn lenient(mut self) -> Self {
        self.lenient = true;
        self
    }

    /// Do not tell of the records that are skipped: for a reading of a file that is read again.
    pub fn quiet(mut self) -> Self {
        self.quiet = true;
        self
    }

    /// How many records a lenient parser has skipped.
    pub fn skipped(&self) -> u64 {
        self.skipped
    }

    /// How many records were skipped as Ensembl VEP skips them ([`Skipped`]), whether the parser is
    /// lenient or not: they are a reading of the record and not a failure to read it.
    pub fn declined(&self) -> u64 {
        self.declined
    }

    /// Get all VCF header lines (including #CHROM line).
    pub fn header_lines(&self) -> &[String] {
        &self.header_lines
    }

    /// The names of the samples, in the order of their columns.
    pub fn sample_names(&self) -> Vec<String> {
        // `#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT` and then a column for each
        self.header_lines
            .last()
            .filter(|line| line.starts_with("#CHROM"))
            .map(|line| line.split('\t').skip(9).map(str::to_string).collect())
            .unwrap_or_default()
    }

    /// Parse the next variant(s) from the VCF.
    /// Returns None when EOF is reached.
    /// A multi-allelic line may return multiple VariationFeatures if
    /// minimal mode is used in the future.
    pub fn next_variant(&mut self) -> Result<Option<VariationFeature>> {
        // A blank line or a comment among the records is skipped, however many there are in a
        // row: this used to call itself for each, and a file with a long run of them was a stack
        // overflow.
        loop {
            if self.line_buf.is_empty() {
                let bytes = self.reader.read_line(&mut self.line_buf)?;
                if bytes == 0 {
                    return Ok(None);
                }
                self.line_no += 1;
            }

            // Trim in-place to avoid allocating a new String
            let trimmed_len = self.line_buf.trim_end().len();
            self.line_buf.truncate(trimmed_len);

            if self.line_buf.is_empty() || self.line_buf.starts_with('#') {
                self.line_buf.clear();
                continue;
            }

            let result = parse_vcf_line_with(&self.line_buf, &self.options);
            self.line_buf.clear(); // consumed
            match result {
                Ok(vf) => return Ok(Some(vf)),
                Err(e) if e.downcast_ref::<Skipped>().is_some() => {
                    self.declined += 1;
                    if self.declined <= SKIPPED_REPORTED && !self.quiet {
                        eprintln!("warning: skipped line {} of the VCF: {e}", self.line_no);
                    }
                }
                Err(e) if self.lenient => {
                    self.skipped += 1;
                    if self.skipped <= SKIPPED_REPORTED && !self.quiet {
                        let message = format!("{e:#}");
                        let shown: String = message.chars().take(240).collect();
                        eprintln!(
                            "warning: skipped line {} of the VCF, which could not be read: {}{}",
                            self.line_no,
                            shown,
                            if shown.len() < message.len() {
                                " ..."
                            } else {
                                ""
                            }
                        );
                    }
                }
                Err(e) => return Err(e),
            }
        }
    }

    /// Read all variants into a Vec.
    pub fn read_all(&mut self) -> Result<Vec<VariationFeature>> {
        let mut variants = Vec::new();
        while let Some(vf) = self.next_variant()? {
            variants.push(vf);
        }
        Ok(variants)
    }
}

/// Parse a single VCF data line into a VariationFeature.
pub fn parse_vcf_line(line: &str) -> Result<VariationFeature> {
    parse_vcf_line_with(line, &ParseOptions::default())
}

/// [`parse_vcf_line`] with options. An `Err` that is a [`Skipped`] is a record Ensembl VEP skips with
/// a warning, and not one that could not be read.
pub fn parse_vcf_line_with(line: &str, options: &ParseOptions) -> Result<VariationFeature> {
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 8 {
        anyhow::bail!("VCF line has fewer than 8 fields: {}", line);
    }

    let chrom = fields[0];
    let pos: u64 = fields[1]
        .parse()
        .with_context(|| format!("Invalid POS: {}", fields[1]))?;
    if pos == 0 {
        anyhow::bail!("VCF POS field is 0 (must be 1-based): {}", line);
    }
    let id = fields[2];
    // What the record says, as it was written: it goes back out in a VCF and names the variant in
    // `Uploaded_variation`. The alleles that are annotated are upper-cased below.
    let ref_given = fields[3];
    if ref_given.is_empty() {
        anyhow::bail!("VCF REF field is empty: {}", line);
    }
    let alt_str = fields[4];
    if alt_str.is_empty() {
        anyhow::bail!("VCF ALT field is empty: {}", line);
    }
    let ref_str = upper_bases(ref_given);
    let ref_str = ref_str.as_ref();
    let qual = fields[5];
    let filter = fields[6];
    let info = fields[7];

    let rest: Vec<String> = fields[8..].iter().map(|s| s.to_string()).collect();

    // What Ensembl VEP reads as a structural variant is read as one, whatever its alleles are: the
    // interval, the class and the alleles are its (see `sv_record`).
    if !sv_record::is_bases_only(ref_given, alt_str)
        && sv_record::is_structural(
            ref_given,
            sv_record::real_alts(alt_str).map(|alt| alt.1),
            info,
        )
    {
        let alts: Vec<(usize, &str)> = sv_record::real_alts(alt_str).collect();
        let record = sv_record::read(pos, ref_given, &alts, info, options.insertion_as_point)?;
        check_size(record.start, record.end, options)?;
        let vcf_fields = VcfFields {
            chrom: chrom.to_string(),
            pos,
            id: id.to_string(),
            ref_allele: ref_given.to_string(),
            alt: alt_str.to_string(),
            qual: qual.to_string(),
            filter: filter.to_string(),
            info: info.to_string(),
            rest,
        };
        return Ok(VariationFeature {
            position: GenomicPosition::new(chrom, record.start, record.end, Strand::Forward),
            allele_string: record.allele_string,
            ref_allele: Allele::from_str(&upper_bases(ref_given)),
            alt_alleles: alt_str
                .split(',')
                .map(|alt| {
                    if sv_record::is_placeholder(alt) {
                        Allele::Missing
                    } else {
                        Allele::Symbolic(alt.to_string())
                    }
                })
                .collect(),
            variation_name: (id != ".").then(|| id.to_string()),
            vcf_fields: Some(vcf_fields),
            transcript_variations: Vec::new(),
            known: Vec::new(),
            minimised: false,
            most_severe_consequence: None,
            variant_type: VariantType::Structural,
            sv: Some(Box::new(record.sv)),
            gene_annotations: Vec::new(),
            unread_sources: Vec::new(),
        });
    }

    // Parse alt alleles (split on comma). Ensembl upper-cases the alleles it reads, and so does
    // this: a lower-case `c` was not the `C` of the genome, so a lone SNV was a
    // `sequence_alteration`, an indel with a lower-case base was not minimised, and the HGVS
    // description carried the lower-case letters (`c.-393g>c`).
    //
    // An ALT that is empty is not an allele (`A,`), and one that repeats the reference or an
    // earlier ALT is not another: Ensembl writes no row for the first and one row for the second,
    // and a placeholder (`.`) here is exactly that, in its place, so that the numbers of the ALTs
    // that follow it (a genotype's) are the VCF's.
    let mut raw_alts: Vec<String> = Vec::new();
    // The placeholders that stand for a repeat, each with its place in the list and what it
    // repeats, for the allele string below. Only a repeat is put here, so the record that has none,
    // which is nearly every one, allocates nothing for it: this runs once per record, and a list
    // that held a slot for every ALT cost two allocations a record.
    let mut repeats: Vec<(usize, Repeat)> = Vec::new();
    for alt in alt_str.split(',') {
        if alt.is_empty() {
            anyhow::bail!("VCF ALT field has an empty allele: {}", line);
        }
        let alt = upper_bases(alt);
        let of = if alt == "." {
            None
        } else if alt == ref_str {
            Some(Repeat::Reference)
        } else {
            raw_alts
                .iter()
                .position(|earlier| *earlier == alt)
                .map(Repeat::Alt)
        };
        match of {
            Some(of) => {
                repeats.push((raw_alts.len(), of));
                raw_alts.push(".".to_string());
            }
            None => raw_alts.push(alt.into_owned()),
        }
    }

    // Determine start/end and normalize alleles
    let mut start = pos;
    let mut ref_allele_str = ref_str.to_string();
    let mut alt_allele_strs: Vec<String> = raw_alts.clone();

    // An ALT that asserts no alternate sequence: `.`, and GATK's `<NON_REF>` and `<*>`, which
    // stand for "any other allele" in a gVCF. Each is its own allele, alone in a record or
    // beside a real ALT (`C,<NON_REF>`).
    let non_variant = |alt: &str| matches!(alt, "." | "<NON_REF>" | "<*>");

    // Check if any alt makes this an indel
    let is_indel = alt_allele_strs.iter().any(|alt| {
        !non_variant(alt)
            && (alt.starts_with('D') || alt.starts_with('I') || alt.len() != ref_allele_str.len())
    });

    let is_non_variant = raw_alts.iter().all(|alt| non_variant(alt));

    // Check for symbolic/structural variant alleles
    let has_symbolic = raw_alts
        .iter()
        .any(|a| a.starts_with('<') && a.ends_with('>') && !non_variant(a));

    if !is_non_variant && !has_symbolic && is_indel {
        if alt_allele_strs.len() > 1 {
            // Multi-allelic indel: strip shared first base only if ALL non-star alleles share it
            let non_star: Vec<&str> = std::iter::once(ref_allele_str.as_str())
                .chain(
                    alt_allele_strs
                        .iter()
                        .filter(|a| !a.contains('*') && !non_variant(a))
                        .map(|s| s.as_str()),
                )
                .collect();

            let all_share_first = non_star.len() > 1
                && non_star
                    .iter()
                    .all(|s| !s.is_empty() && s.as_bytes()[0] == non_star[0].as_bytes()[0]);

            if all_share_first {
                ref_allele_str = if ref_allele_str.len() > 1 {
                    ref_allele_str[1..].to_string()
                } else {
                    "-".to_string()
                };
                start = start.saturating_add(1);

                alt_allele_strs = alt_allele_strs
                    .iter()
                    .map(|alt| {
                        if alt.contains('*') || non_variant(alt) {
                            alt.clone()
                        } else if alt.len() > 1 {
                            alt[1..].to_string()
                        } else {
                            "-".to_string()
                        }
                    })
                    .collect();
            }
        } else {
            // Single alt indel: strip shared first base
            let alt = &alt_allele_strs[0];
            if !ref_allele_str.is_empty()
                && !alt.is_empty()
                && ref_allele_str.as_bytes()[0] == alt.as_bytes()[0]
            {
                ref_allele_str = if ref_allele_str.len() > 1 {
                    ref_allele_str[1..].to_string()
                } else {
                    "-".to_string()
                };
                alt_allele_strs[0] = if alt.len() > 1 {
                    alt[1..].to_string()
                } else {
                    "-".to_string()
                };
                start = start.saturating_add(1);
            }

            // A record with one ALT whose length differs from the REF's is what Ensembl calls a
            // non-minimised indel, and it replaces the record with the pair trimmed of every base
            // the two still share, from the left and then from the right (`post_process_vfs`,
            // `minimise_alleles`, `trim_sequences`). The anchor above is only the first of those
            // bases: `CAGT>CT` is the deletion of `AG`, and `CCAT>CCT` the deletion of `A`, not a
            // deletion of `AGT` and of `CAT`. What the two tools then call the allele, the
            // location, the reference allele and the variant class, and what the consequence step
            // sees, all follow from it. A record with several ALTs is not minimised in release
            // 116 and is not here.
            let (r, a) = trim_shared_ends(&ref_allele_str, &alt_allele_strs[0]);
            start = start.saturating_add(r.0 as u64);
            ref_allele_str = r.1;
            alt_allele_strs[0] = a;
        }
    }

    // Calculate end position
    // Saturating: a POS near the top of the range of a `u64` is a record that is refused by whoever
    // bounds coordinates, and not one that panics here in a debug build and wraps in a release one.
    let end = if ref_allele_str == "-" {
        // Insertion: end = start - 1 (zero-length interval in Ensembl convention)
        start - 1
    } else {
        start
            .saturating_add(ref_allele_str.len() as u64)
            .saturating_sub(1)
    };

    // Build allele string: "REF/ALT1/ALT2". Ensembl's holds an ALT that repeats the reference or
    // an earlier ALT as it is, and the class of the variant (`SO_variation_class`) is worked out
    // from that string, so `T>C,C` is `T/C/C`, an `SNV`, and `AGT>AGT,GA,ACT` is `AGT/AGT/GA/ACT`,
    // an `indel`. The placeholder, which is for the rows, stood in it, and no class has a `.`: all
    // ten such records of a differential fuzz of the stack were a `sequence_alteration` here.
    let allele_string = if is_non_variant {
        ref_allele_str.clone()
    } else {
        // Written into one string of the length it will have: building the alleles as a list to
        // join, and the joined string into another by `format!`, was two allocations more for each
        // record than this is, and a repeat is shown as the allele it repeats.
        let mut shown = String::with_capacity(
            ref_allele_str.len()
                + alt_allele_strs
                    .iter()
                    .map(|alt| 1 + alt.len())
                    .sum::<usize>(),
        );
        shown.push_str(&ref_allele_str);
        for (at, alt) in alt_allele_strs.iter().enumerate() {
            shown.push('/');
            shown.push_str(match repeats.iter().find(|(place, _)| *place == at) {
                Some((_, Repeat::Reference)) => ref_allele_str.as_str(),
                Some((_, Repeat::Alt(earlier))) => alt_allele_strs[*earlier].as_str(),
                None => alt.as_str(),
            });
        }
        shown
    };

    // Convert to Allele enums.
    //
    // A non-variant ALT (`.`, `<NON_REF>`, `<*>`) asserts that no alternate
    // allele was called at this site. ClinVar's VCF uses `ALT=.` for
    // reference-agreement records. Left as `Allele::Sequence(b".")` these
    // flow into the consequence caller as a one-base substitution and
    // produce nonsense (`T/.` amino acids, `cgA/cg.` codons) plus a full
    // ACMG call. Map them to `Allele::Missing`, which the predictor skips and
    // the writers give no row, each one by itself: beside a real ALT,
    // `<NON_REF>` was read as a symbolic deletion and written as a
    // `frameshift_variant`.
    let ref_allele = Allele::from_str(&ref_allele_str);
    let alt_alleles: Vec<Allele> = alt_allele_strs
        .iter()
        .map(|s| {
            if non_variant(s) {
                Allele::Missing
            } else {
                Allele::from_str(s)
            }
        })
        .collect();

    let variation_name = if id == "." {
        None
    } else {
        Some(id.to_string())
    };

    let vcf_fields = VcfFields {
        chrom: chrom.to_string(),
        pos,
        id: id.to_string(),
        ref_allele: ref_given.to_string(),
        alt: alt_str.to_string(),
        qual: qual.to_string(),
        filter: filter.to_string(),
        info: info.to_string(),
        rest,
    };

    // A symbolic allele that did not make the record a structural variant (`<>`) has no type
    let variant_type = if has_symbolic {
        VariantType::Unknown
    } else {
        classify_small_variant(&ref_allele, &alt_alleles)
    };

    check_size(start, end, options)?;

    Ok(VariationFeature {
        position: GenomicPosition::new(chrom, start, end, Strand::Forward),
        allele_string,
        ref_allele,
        alt_alleles,
        variation_name,
        vcf_fields: Some(vcf_fields),
        transcript_variations: Vec::new(),
        known: Vec::new(),
        minimised: false,
        most_severe_consequence: None,
        variant_type,
        sv: None,
        gene_annotations: Vec::new(),
        unread_sources: Vec::new(),
    })
}

/// A small variant read from a reference and alleles that have no anchor base before them, the way
/// Ensembl VEP's parser leaves one it makes out of a tandem repeat: the interval of the reference,
/// and a single allele of another length trimmed of the bases it shares with it at either end
/// (`minimise_alleles`). A record with several alleles is not trimmed, and neither is one whose
/// alleles are as long as the reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SmallVariant {
    pub start: u64,
    pub end: u64,
    /// `-` for none
    pub reference: String,
    pub alts: Vec<String>,
    pub allele_string: String,
    pub variant_type: VariantType,
}

impl SmallVariant {
    /// The ALTs as the rows are written for them. An ALT that repeats the reference or an earlier
    /// ALT is no allele of its own (`_raw_allele_hashes` skips it), so it is the placeholder that
    /// `parse_vcf_line_with` leaves in its place, and a record whose ALTs are all such, or that has
    /// none, has no row at all.
    pub fn alt_alleles(&self) -> Vec<Allele> {
        self.alts
            .iter()
            .enumerate()
            .map(|(at, alt)| {
                if *alt == self.reference || self.alts[..at].contains(alt) {
                    Allele::Missing
                } else {
                    Allele::from_str(alt)
                }
            })
            .collect()
    }
}

/// See [`SmallVariant`]. `start` is where `reference` begins.
pub fn small_variant(start: u64, reference: &str, alts: &[String]) -> SmallVariant {
    let (start, reference, alts) = match alts {
        [alt] if alt.len() != reference.len() => {
            let ((front, reference), alt) = trim_shared_ends(reference, alt);
            (start.saturating_add(front as u64), reference, vec![alt])
        }
        _ => (start, reference.to_string(), alts.to_vec()),
    };
    let end = if reference == "-" {
        start.saturating_sub(1)
    } else {
        (start + reference.len() as u64).saturating_sub(1)
    };
    let mut allele_string = reference.clone();
    for alt in &alts {
        allele_string.push('/');
        allele_string.push_str(alt);
    }
    let variant_type = classify_small_variant(
        &Allele::from_str(&reference),
        &alts.iter().map(|a| Allele::from_str(a)).collect::<Vec<_>>(),
    );
    SmallVariant {
        start,
        end,
        reference,
        alts,
        allele_string,
        variant_type,
    }
}

/// `validate_vf`'s test of the size of a variant against `--max_sv_size`: its end less its start.
fn check_size(start: u64, end: u64, options: &ParseOptions) -> Result<(), Skipped> {
    match options.max_sv_size {
        Some(max) if end > start && end - start > max => Err(Skipped(format!(
            "variant size ({}) is bigger than --max_sv_size ({max})",
            end - start
        ))),
        _ => Ok(()),
    }
}

/// What an ALT that is no allele of its own repeats.
enum Repeat {
    /// The reference allele.
    Reference,
    /// The ALT at this place in the list, which is the first of its spelling.
    Alt(usize),
}

/// An allele written in bases, upper-cased; anything else (`*`, `.`, a symbolic allele, a
/// breakend) as it is.
fn upper_bases(allele: &str) -> std::borrow::Cow<'_, str> {
    if allele.bytes().any(|b| b.is_ascii_lowercase())
        && allele.bytes().all(|b| b.is_ascii_alphabetic())
    {
        std::borrow::Cow::Owned(allele.to_ascii_uppercase())
    } else {
        std::borrow::Cow::Borrowed(allele)
    }
}

/// Ensembl's `trim_sequences` (`Utils::Sequence`) with its default order: the bases the two
/// alleles share at the front are taken off, then those they share at the back, until one of them
/// is empty, which is written `-`. Returns how many bases left the front and the trimmed alleles,
/// `-` standing for none on either side.
fn trim_shared_ends(reference: &str, alt: &str) -> ((usize, String), String) {
    let bases = |s: &str| -> Vec<u8> {
        if s == "-" {
            Vec::new()
        } else {
            s.as_bytes().to_vec()
        }
    };
    let (r, a) = (bases(reference), bases(alt));
    let mut front = 0;
    while front < r.len() && front < a.len() && r[front] == a[front] {
        front += 1;
    }
    let (r, a) = (&r[front..], &a[front..]);
    let mut back = 0;
    while back < r.len() && back < a.len() && r[r.len() - 1 - back] == a[a.len() - 1 - back] {
        back += 1;
    }
    let text = |s: &[u8]| {
        if s.is_empty() {
            "-".to_string()
        } else {
            String::from_utf8_lossy(s).into_owned()
        }
    };
    (
        (front, text(&r[..r.len() - back])),
        text(&a[..a.len() - back]),
    )
}

/// Classify small variant type from alleles.
fn classify_small_variant(ref_allele: &Allele, alt_alleles: &[Allele]) -> VariantType {
    if alt_alleles.is_empty() {
        return VariantType::Unknown;
    }
    let first_alt = &alt_alleles[0];

    match (ref_allele, first_alt) {
        (Allele::Deletion, Allele::Sequence(_)) => VariantType::Insertion,
        (Allele::Sequence(_), Allele::Deletion) => VariantType::Deletion,
        (Allele::Sequence(r), Allele::Sequence(a)) => {
            if r.len() == 1 && a.len() == 1 {
                VariantType::Snv
            } else if r.len() == a.len() {
                VariantType::Mnv
            } else {
                VariantType::Indel
            }
        }
        (_, Allele::Symbolic(_)) => VariantType::Unknown, // Handled by classify_sv_type
        _ => VariantType::Unknown,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_snv() {
        let line = "1\t100\trs1\tA\tG\t.\tPASS\t.\t";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.position.chromosome, "1");
        assert_eq!(vf.position.start, 100);
        assert_eq!(vf.position.end, 100);
        assert_eq!(vf.allele_string, "A/G");
        assert_eq!(vf.ref_allele, Allele::Sequence(b"A".to_vec()));
        assert_eq!(vf.alt_alleles, vec![Allele::Sequence(b"G".to_vec())]);
        assert_eq!(vf.variation_name, Some("rs1".to_string()));
    }

    /// Ensembl upper-cases what it reads; the record keeps its own spelling for the file it
    /// goes back out in and for `Uploaded_variation`.
    #[test]
    fn lower_case_alleles_are_annotated_as_upper_case_and_the_record_keeps_its_spelling() {
        let vf = parse_vcf_line("1\t100\t.\tg\tc\t.\tPASS\t.").unwrap();
        assert_eq!(vf.allele_string, "G/C");
        assert_eq!(vf.ref_allele, Allele::Sequence(b"G".to_vec()));
        assert_eq!(vf.alt_alleles, vec![Allele::Sequence(b"C".to_vec())]);
        assert_eq!(vf.variant_type, VariantType::Snv);
        let fields = vf.vcf_fields.unwrap();
        assert_eq!(
            (fields.ref_allele.as_str(), fields.alt.as_str()),
            ("g", "c")
        );

        // mixed case, a multi-allelic record, and the symbols that are not bases (a symbolic allele
        // among them would make the record a structural variant, which is another reading)
        let vf = parse_vcf_line("1\t100\t.\tAc\tat,N,*,.\t.\tPASS\t.").unwrap();
        assert_eq!(vf.ref_allele, Allele::Sequence(b"AC".to_vec()));
        assert_eq!(vf.alt_alleles[0], Allele::Sequence(b"AT".to_vec()));
        assert_eq!(vf.allele_string, "AC/AT/N/*/.");
    }

    /// An indel with a lower-case base is the indel its upper-case twin is, minimised and all:
    /// it used to keep its anchor and stay a `sequence_alteration`.
    #[test]
    fn a_lower_case_indel_is_the_indel_its_upper_case_twin_is() {
        let site = |reference: &str, alt: &str| {
            let vf = parse_vcf_line(&format!("1\t100\t.\t{reference}\t{alt}\t.\tPASS\t.")).unwrap();
            (
                vf.position.start,
                vf.position.end,
                vf.ref_allele.to_string(),
                vf.alt_alleles[0].to_string(),
                vf.variant_type,
            )
        };
        for (r, a) in [("C", "cac"), ("cag", "c"), ("CAGT", "cT"), ("ca", "CTA")] {
            assert_eq!(
                site(r, a),
                site(&r.to_ascii_uppercase(), &a.to_ascii_uppercase()),
                "{r} {a}"
            );
        }
        assert_eq!(
            site("C", "cac"),
            (101, 100, "-".into(), "AC".into(), VariantType::Insertion)
        );
    }

    /// An ALT that repeats the reference makes no allele (Ensembl writes no row for it) and one that
    /// repeats an earlier ALT is no other: each is the placeholder, in its place, so the ALTs that
    /// follow it keep the numbers the VCF gives them.
    #[test]
    fn an_alt_that_repeats_the_reference_or_an_earlier_alt_is_a_placeholder() {
        let vf = parse_vcf_line("1\t100\t.\tT\tT\t.\tPASS\t.").unwrap();
        assert_eq!(vf.alt_alleles, vec![Allele::Missing]);

        let vf = parse_vcf_line("1\t100\t.\tT\tC,C\t.\tPASS\t.").unwrap();
        assert_eq!(
            vf.alt_alleles,
            vec![Allele::Sequence(b"C".to_vec()), Allele::Missing]
        );

        // the second ALT is the first in another case, and the third is a real one
        let vf = parse_vcf_line("1\t100\t.\tT\tc,C,G\t.\tPASS\t.").unwrap();
        assert_eq!(
            vf.alt_alleles,
            vec![
                Allele::Sequence(b"C".to_vec()),
                Allele::Missing,
                Allele::Sequence(b"G".to_vec())
            ]
        );
        // a repeat of the reference beside a real ALT, in an indel record, leaves the real one
        let vf = parse_vcf_line("1\t100\t.\tCA\tCA,C\t.\tPASS\t.").unwrap();
        assert_eq!(vf.alt_alleles[0], Allele::Missing);
        assert_eq!(vf.alt_alleles[1], Allele::Deletion);
    }

    /// The class of a variant comes from Ensembl's allele string, in which an ALT that repeats the
    /// reference or an earlier ALT is as it was written. Each pair is what Ensembl VEP 116.3 wrote
    /// for `VARIANT_CLASS` of the record (run on all of them, with the repeated allele in every
    /// place it can be); the placeholder in the string, which is for the rows, made all but three
    /// of them a `sequence_alteration`.
    #[test]
    fn a_repeated_alt_is_in_the_allele_string_as_it_is_for_the_class() {
        let cases = [
            ("T", "C,C", "T/C/C", "SNV"),
            ("T", "T,C", "T/T/C", "SNV"),
            ("T", "C,T,C", "T/C/T/C", "SNV"),
            ("T", "C,C,G", "T/C/C/G", "SNV"),
            ("TA", "T,T", "A/-/-", "deletion"),
            ("T", "TA,TA", "-/A/A", "insertion"),
            ("AGT", "AGT,GA,ACT", "AGT/AGT/GA/ACT", "indel"),
            ("GGC", "CGAGG,GGCGC,CGAGG", "GGC/CGAGG/GGCGC/CGAGG", "indel"),
            ("TA", "T,CA,T", "TA/T/CA/T", "indel"),
            ("AC", "AC,GT", "AC/AC/GT", "substitution"),
            ("AC", "GT,GT", "AC/GT/GT", "substitution"),
            // a mix of a deletion and an insertion: Ensembl's is no more specific either
            ("TA", "TA,T", "A/A/-", "sequence_alteration"),
            ("A", "A,AT,AT", "-/-/T/T", "sequence_alteration"),
            // and the records with no repeat, which were right
            ("T", "C", "T/C", "SNV"),
            ("T", "C,G", "T/C/G", "SNV"),
        ];
        for (reference, alts, allele_string, class) in cases {
            let vf =
                parse_vcf_line(&format!("1\t100\t.\t{reference}\t{alts}\t.\tPASS\t.")).unwrap();
            assert_eq!(vf.allele_string, allele_string, "{reference}>{alts}");
            assert_eq!(
                fastvep_core::so_variation_class(&vf.allele_string),
                class,
                "{reference}>{alts}"
            );
        }
        // what the rows are made from is as it was: the placeholder is no allele
        let vf = parse_vcf_line("1\t100\t.\tT\tC,C\t.\tPASS\t.").unwrap();
        assert_eq!(
            vf.alt_alleles,
            vec![Allele::Sequence(b"C".to_vec()), Allele::Missing]
        );
        // a lone ALT that repeats the reference is the reference, and has no class to speak of
        let vf = parse_vcf_line("1\t100\t.\tT\tT\t.\tPASS\t.").unwrap();
        assert_eq!(vf.allele_string, "T");
    }

    #[test]
    fn an_empty_member_of_the_alt_list_is_not_an_allele() {
        for alt in ["A,", ",A", "A,,C", ","] {
            let err = parse_vcf_line(&format!("1\t100\t.\tT\t{alt}\t.\tPASS\t.")).unwrap_err();
            assert!(format!("{err}").contains("empty allele"), "{alt}: {err}");
        }
    }

    #[test]
    fn a_byte_order_mark_is_not_part_of_the_first_line() {
        let text = "\u{feff}##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t100\t.\tT\tC\t.\t.\t.\n";
        let mut parser = VcfParser::new(text.as_bytes()).unwrap();
        assert_eq!(parser.header_lines()[0], "##fileformat=VCFv4.2");
        assert_eq!(parser.next_variant().unwrap().unwrap().position.start, 100);
    }

    /// A long run of blank lines and comments among the records is skipped with no depth to it.
    #[test]
    fn the_samples_are_the_columns_after_format() {
        let samples = |header: &str| VcfParser::new(header.as_bytes()).unwrap().sample_names();
        assert_eq!(
            samples("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tmother\n"),
            ["child", "mother"]
        );
        // no genotypes, and no header at all
        assert!(samples("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n").is_empty());
        assert!(samples("1\t100\t.\tA\tG\t.\t.\t.\n").is_empty());
    }

    #[test]
    fn a_long_run_of_blank_lines_and_comments_is_skipped() {
        let mut text =
            String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        text.push_str(&"\n#a comment\n".repeat(400_000));
        text.push_str("1\t100\t.\tT\tC\t.\t.\t.\n");
        let mut parser = VcfParser::new(text.as_bytes()).unwrap();
        assert_eq!(parser.next_variant().unwrap().unwrap().position.start, 100);
        assert!(parser.next_variant().unwrap().is_none());
    }

    /// A record that cannot be read stops a strict parser, and is skipped, counted and said so
    /// by a lenient one, which goes on with the next line.
    #[test]
    fn a_lenient_parser_skips_a_record_it_cannot_read() {
        let text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                    1\t100\t.\tT\tC\t.\t.\t.\n\
                    1\t0\t.\tT\tC\t.\t.\t.\n\
                    1\tx\t.\tT\tC\t.\t.\t.\n\
                    1\t110\t.\tT\t\t.\t.\t.\n\
                    too few fields\n\
                    1\t120\t.\tT\tA,\t.\t.\t.\n\
                    1\t130\t.\tT\tG\t.\t.\t.\n";
        let mut strict = VcfParser::new(text.as_bytes()).unwrap();
        assert_eq!(strict.next_variant().unwrap().unwrap().position.start, 100);
        assert!(strict.next_variant().is_err());

        let mut lenient = VcfParser::new(text.as_bytes()).unwrap().lenient();
        let mut starts = Vec::new();
        while let Some(vf) = lenient.next_variant().unwrap() {
            starts.push(vf.position.start);
        }
        assert_eq!(starts, [100, 130]);
        assert_eq!(lenient.skipped(), 5);
    }

    #[test]
    fn test_empty_ref_field_is_rejected() {
        // A malformed/malicious empty REF must be rejected outright rather
        // than reaching `ref_allele_str.len() as u64 - 1`, which underflows
        // (panics in debug, wraps to a bogus huge `end` in release).
        let line = "1\t100\t.\t\tG\t.\tPASS\t.";
        let err = parse_vcf_line(line).unwrap_err();
        assert!(err.to_string().contains("REF field is empty"));
    }

    #[test]
    fn test_empty_alt_field_is_rejected() {
        // A malformed/malicious empty ALT must be rejected outright rather
        // than silently flowing through as a zero-length allele.
        let line = "1\t100\t.\tA\t\t.\tPASS\t.";
        let err = parse_vcf_line(line).unwrap_err();
        assert!(err.to_string().contains("ALT field is empty"));
    }

    #[test]
    fn test_pos_zero_is_rejected() {
        // VCF POS is 1-based; a POS of 0 is malformed and must be rejected
        // outright rather than flowing through as a bogus coordinate.
        let line = "1\t0\t.\tA\tG\t.\tPASS\t.";
        let err = parse_vcf_line(line).unwrap_err();
        assert!(err.to_string().contains("POS field is 0"));
    }

    #[test]
    fn test_parse_insertion() {
        // VCF: ref=A, alt=ATCG at pos 100 → Ensembl: ref=-, alt=TCG at pos 101, end=100
        let line = "1\t100\t.\tA\tATCG\t.\tPASS\t.";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.position.start, 101);
        assert_eq!(vf.position.end, 100); // insertion
        assert_eq!(vf.allele_string, "-/TCG");
        assert_eq!(vf.ref_allele, Allele::Deletion);
        assert_eq!(vf.alt_alleles, vec![Allele::Sequence(b"TCG".to_vec())]);
        assert!(vf.is_insertion());
    }

    #[test]
    fn test_parse_deletion() {
        // VCF: ref=ATCG, alt=A at pos 100 → Ensembl: ref=TCG, alt=- at pos 101
        let line = "1\t100\t.\tATCG\tA\t.\tPASS\t.";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.position.start, 101);
        assert_eq!(vf.position.end, 103);
        assert_eq!(vf.allele_string, "TCG/-");
        assert_eq!(vf.ref_allele, Allele::Sequence(b"TCG".to_vec()));
        assert_eq!(vf.alt_alleles, vec![Allele::Deletion]);
        assert!(vf.is_deletion());
    }

    #[test]
    fn test_parse_multi_allelic_indel() {
        // Multi-allelic: ref=ACG, alt=A,ACGT → strip shared A
        let line = "1\t100\t.\tACG\tA,ACGT\t.\tPASS\t.";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.position.start, 101);
        assert_eq!(vf.allele_string, "CG/-/CGT");
    }

    #[test]
    fn test_parse_multi_allelic_snv() {
        let line = "1\t100\t.\tA\tG,T\t.\tPASS\t.";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.position.start, 100);
        assert_eq!(vf.position.end, 100);
        assert_eq!(vf.allele_string, "A/G/T");
    }

    #[test]
    fn test_parse_mnv() {
        let line = "1\t100\t.\tAC\tGT\t.\tPASS\t.";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.position.start, 100);
        assert_eq!(vf.position.end, 101);
        assert_eq!(vf.allele_string, "AC/GT");
    }

    #[test]
    fn test_parse_non_variant() {
        // `ALT=.` asserts no alternate allele was called. It must land as
        // `Allele::Missing` rather than the literal one-base sequence ".",
        // which the consequence caller would otherwise translate as a real
        // substitution (ClinVar reference-agreement records were coming out
        // as splice_acceptor_variant with `cgA/cg.` codons).
        let line = "1\t100\t.\tA\t.\t.\tPASS\t.";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.allele_string, "A");
        assert!(vf.alt_alleles.iter().all(|a| *a == Allele::Missing));
    }

    #[test]
    fn test_parse_non_ref_symbolic_is_missing() {
        for alt in ["<NON_REF>", "<*>"] {
            let line = format!("1\t100\t.\tA\t{}\t.\tPASS\t.", alt);
            let vf = parse_vcf_line(&line).unwrap();
            assert!(
                vf.alt_alleles.iter().all(|a| *a == Allele::Missing),
                "ALT={} should parse to Allele::Missing",
                alt
            );
        }
    }

    /// `<NON_REF>` and `<*>` stand for "any other allele" and say nothing about a sequence. Beside a
    /// real ALT they were read as a symbolic allele of length 0, which is a deletion, and the
    /// consequence step wrote a `frameshift_variant` for them.
    #[test]
    fn a_placeholder_beside_a_real_alt_is_missing_and_the_real_alt_is_not() {
        for placeholder in ["<NON_REF>", "<*>", "."] {
            let line = format!("1\t100\t.\tC\tG,{placeholder}\t.\tPASS\t.");
            let vf = parse_vcf_line(&line).unwrap();
            assert_eq!(
                vf.alt_alleles,
                vec![Allele::Sequence(b"G".to_vec()), Allele::Missing],
                "ALT=G,{placeholder}"
            );
            assert_eq!(vf.variant_type, VariantType::Snv, "ALT=G,{placeholder}");
        }
        // an indel beside one is still trimmed of its anchor, as it would be alone
        let vf = parse_vcf_line("1\t100\t.\tCT\tC,<NON_REF>\t.\tPASS\t.").unwrap();
        assert_eq!(
            (vf.position.start, vf.ref_allele.to_string()),
            (101, "T".into())
        );
        assert_eq!(vf.alt_alleles[0], Allele::Deletion);
        assert_eq!(vf.alt_alleles[1], Allele::Missing);
    }

    /// Ensembl takes every shared base off both ends of a lone indel (`trim_sequences`), not only the
    /// anchor: `CAGT>CT` is the deletion of `AG`, and `CCAT>CCT` the deletion of `A`.
    #[test]
    fn a_lone_indel_is_trimmed_from_both_ends_as_ensembl_does() {
        let site = |reference: &str, alt: &str| {
            let line = format!("1\t100\t.\t{reference}\t{alt}\t.\tPASS\t.");
            let vf = parse_vcf_line(&line).unwrap();
            (
                vf.position.start,
                vf.position.end,
                vf.ref_allele.to_string(),
                vf.alt_alleles[0].to_string(),
            )
        };
        let want = |start, end, reference: &str, alt: &str| {
            (start, end, reference.to_string(), alt.to_string())
        };

        // a base shared at the back as well as the anchor
        assert_eq!(site("CAGT", "CT"), want(101, 102, "AG", "-"));
        // two bases shared at the front
        assert_eq!(site("CCAT", "CCT"), want(102, 102, "A", "-"));
        // an insertion with a base shared on each side of what is added
        assert_eq!(site("CA", "CTA"), want(101, 100, "-", "T"));
        assert_eq!(site("CAA", "CATA"), want(102, 101, "-", "T"));
        // a replacement of one length by another, trimmed at both ends
        assert_eq!(site("CAGTC", "CACC"), want(102, 103, "GT", "C"));
        // no anchor shared, a base shared at the back
        assert_eq!(site("AG", "CAG"), want(100, 99, "-", "C"));

        // what is already minimal and anchored is as it was
        assert_eq!(site("CAG", "C"), want(101, 102, "AG", "-"));
        assert_eq!(site("C", "CTG"), want(101, 100, "-", "TG"));
        // an MNV is not an indel and is not trimmed
        assert_eq!(site("CAGT", "CTGT"), want(100, 103, "CAGT", "CTGT"));
    }

    /// A record with several ALTs is not minimised in Ensembl 116, only stripped of a first base
    /// every allele shares.
    #[test]
    fn a_record_with_several_alts_keeps_the_bases_its_alleles_share_at_the_back() {
        let vf = parse_vcf_line("1\t100\t.\tCAGT\tCT,CAGTT\t.\tPASS\t.").unwrap();
        assert_eq!(
            (vf.position.start, vf.ref_allele.to_string()),
            (101, "AGT".into())
        );
        assert_eq!(vf.alt_alleles[0].to_string(), "T");
        assert_eq!(vf.alt_alleles[1].to_string(), "AGTT");
    }

    #[test]
    fn test_vcf_parser_multiple_lines() {
        let vcf = "##fileformat=VCFv4.2\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                    1\t100\trs1\tA\tG\t.\tPASS\t.\n\
                    1\t200\trs2\tC\tT\t.\tPASS\t.\n";
        let mut parser = VcfParser::new(vcf.as_bytes()).unwrap();
        assert_eq!(parser.header_lines().len(), 2);
        let variants = parser.read_all().unwrap();
        assert_eq!(variants.len(), 2);
        assert_eq!(variants[0].position.start, 100);
        assert_eq!(variants[1].position.start, 200);
    }

    #[test]
    fn test_star_allele_preserved() {
        // Star allele in multi-allelic: ref=ACG, alt=A,* → strip A from non-star
        let line = "1\t100\t.\tACG\tA,*\t.\tPASS\t.";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.position.start, 101);
        assert_eq!(vf.allele_string, "CG/-/*");
    }

    #[test]
    fn a_symbolic_deletion_starts_after_pos_and_takes_the_length_over_the_end() {
        use fastvep_core::SvClass;
        let line = "chr1\t10000\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=20000;SVLEN=-10000";
        let vf = parse_vcf_line(line).unwrap();
        // POS + 1, and the end from SVLEN (which wins over END): 10001 + 10000 - 1
        assert_eq!((vf.position.start, vf.position.end), (10001, 20000));
        assert_eq!(vf.variant_type, VariantType::Structural);
        let sv = vf.sv.as_ref().unwrap();
        assert_eq!(sv.class, SvClass::Deletion);
        assert_eq!(vf.allele_string, "<DEL>");
        assert!(vf.alt_alleles[0].is_symbolic());
    }

    #[test]
    fn the_class_is_the_alt_and_svtype_stands_for_an_alt_with_no_type() {
        use fastvep_core::SvClass;
        let class = |line: &str| parse_vcf_line(line).unwrap().sv.unwrap().class;
        assert_eq!(
            class("chr2\t5000\t.\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=15000"),
            SvClass::Duplication
        );
        assert_eq!(
            class("chr3\t1000\t.\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=5000"),
            SvClass::Inversion
        );
        assert_eq!(
            class("chr1\t100\t.\tN\t<CNV>\t.\tPASS\tSVTYPE=CNV;END=500"),
            SvClass::CopyNumberVariation
        );
        assert_eq!(
            class("chr1\t100\t.\tN\t<CN0>\t.\tPASS\tEND=500"),
            SvClass::Deletion
        );
        assert_eq!(
            class("chr1\t12345\t.\tN\t<BND>\t.\tPASS\tSVTYPE=BND"),
            SvClass::ChromosomeBreakpoint
        );
        assert_eq!(
            class("chr1\t100\t.\tN\t<X>\t.\tPASS\tSVTYPE=DEL;END=500"),
            SvClass::Deletion
        );
    }

    #[test]
    fn a_breakend_in_the_alt_column_is_read_as_a_structural_variant() {
        let vf = parse_vcf_line("chr1\t2020\t.\tA\tA[chr1:2500[\t.\tPASS\tSVTYPE=BND").unwrap();
        assert_eq!(vf.variant_type, VariantType::Structural);
        assert_eq!((vf.position.start, vf.position.end), (2021, 2021));
        assert_eq!(vf.allele_string, "A/A[chr1:2500[");
        assert_eq!(vf.sv.unwrap().alleles.len(), 2);
    }

    #[test]
    fn what_vep_skips_is_a_skipped_record_and_not_an_unreadable_one() {
        let skipped = |line: &str| -> String {
            let e = parse_vcf_line(line).unwrap_err();
            e.downcast_ref::<Skipped>().expect("a Skipped").0.clone()
        };
        assert_eq!(
            skipped("1\t100\t.\tA\t<CPX>\t.\tPASS\tEND=200"),
            "CPX is not a supported structural variant type"
        );
        assert_eq!(
            skipped("1\t100\t.\tA\t<DEL>\t.\tPASS\t."),
            "deletion looks incomplete"
        );
        assert_eq!(
            skipped("1\t100\t.\tA\t<DEL>\t.\tPASS\tEND=20000000"),
            "variant size (19999899) is bigger than --max_sv_size (10000000)"
        );
        // a size limit of -1 is no limit
        let none = ParseOptions {
            max_sv_size: None,
            ..Default::default()
        };
        assert!(parse_vcf_line_with("1\t100\t.\tA\t<DEL>\t.\tPASS\tEND=20000000", &none).is_ok());
        // the limit is for every variant: a deletion written in bases is one too
        let long_ref = "A".repeat(50);
        let tight = ParseOptions {
            max_sv_size: Some(10),
            ..Default::default()
        };
        let line = format!("1\t100\t.\t{long_ref}\tA\t.\tPASS\t.");
        assert!(parse_vcf_line_with(&line, &tight)
            .unwrap_err()
            .downcast_ref::<Skipped>()
            .is_some());
    }

    #[test]
    fn a_placeholder_beside_a_base_allele_does_not_make_a_record_structural() {
        let vf = parse_vcf_line("1\t100\t.\tC\tG,<NON_REF>\t.\tPASS\t.").unwrap();
        assert_eq!(vf.variant_type, VariantType::Snv);
        assert!(vf.sv.is_none());
        assert_eq!(vf.alt_alleles[1], Allele::Missing);
        // and one that stands alone has no row
        let vf = parse_vcf_line("1\t100\t.\tC\t<*>\t.\tPASS\tEND=200").unwrap();
        assert!(vf.sv.is_none());
        assert_eq!(vf.alt_alleles, [Allele::Missing]);
    }

    #[test]
    fn test_small_variant_type_classification() {
        // SNV
        let line = "chr1\t100\t.\tA\tG\t.\tPASS\t.";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.variant_type, VariantType::Snv);

        // Deletion
        let line = "chr1\t100\t.\tAC\tA\t.\tPASS\t.";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.variant_type, VariantType::Deletion);

        // Insertion
        let line = "chr1\t100\t.\tA\tACG\t.\tPASS\t.";
        let vf = parse_vcf_line(line).unwrap();
        assert_eq!(vf.variant_type, VariantType::Insertion);
    }
}
