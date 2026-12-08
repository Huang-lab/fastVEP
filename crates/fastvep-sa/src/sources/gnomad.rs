//! gnomAD VCF parser for building .osa annotation files.
//!
//! Parses gnomAD's sites-only VCF to extract allele frequencies
//! per population, allele counts, and homozygote counts.
//!
//! Auto-detects the INFO field-naming convention used by the input:
//!
//! | Release | Top-level | Per-population |
//! |---------|-----------|----------------|
//! | v2.x (exomes/genomes) | `AF` / `AC` / `AN` / `nhomalt` | `AF_afr` (underscore) |
//! | v3.x (genomes)        | `AF` / `AC` / `AN` / `nhomalt` | none at top level (only subset-qualified, e.g. `AF-non_neuro-afr`) |
//! | v4.0/v4.1 (exomes/genomes) | `AF` / `AC` / `AN` / `nhomalt` | `AF_afr` (underscore) |
//! | v4.1 joint            | `AF_joint` / `AC_joint` / `AN_joint` / `nhomalt_joint` | `AF_joint_afr` |
//!
//! Some locally-processed files expose simple per-population fields with a
//! hyphen separator (`AF-afr`). The parser detects and handles this case.
//!
//! We pick the scheme by scanning `##INFO=<ID=...>` header lines.

use crate::common::AnnotationRecord;
use crate::extra_info::ExtraInfo;
use crate::fields::{Field, FieldType};
use crate::writer_v2::{Osa2Metadata, Osa2Record};
use anyhow::{Context, Result};
use std::borrow::Cow;
use std::collections::{HashMap, HashSet, VecDeque};
use std::io::BufRead;
use std::rc::Rc;

/// Population keys to extract from gnomAD VCF INFO field. Covers both
/// gnomAD v2.1 codes (`oth`) and the v4.1 codes (`mid`, `remaining`); a
/// missing key is silently skipped per VCF, so listing all is harmless.
const POPULATIONS: &[&str] = &[
    "afr",
    "amr",
    "asj",
    "eas",
    "fin",
    "mid",
    "nfe",
    "oth",
    "remaining",
    "sas",
];

// =============================================================================
// Extended quality-control and stratified columns
// =============================================================================
//
// Everything below is additive: a database built before these columns existed
// simply does not carry the keys, and every consumer treats an absent key the
// same way it behaved before the columns were introduced. Both the v1 JSON
// builder and the v2 u32 encoder walk the same descriptor tables, in the same
// order, so the two output formats cannot drift apart.

/// gnomAD FILTER-column entries, as (VCF filter name, output alias, description).
///
/// A record carrying any of these is not a trustworthy basis for benign
/// frequency evidence: `AC0` means every genotype backing the call was filtered
/// out, `AS_VQSR` that the site failed the variant-quality model, and
/// `InbreedingCoeff` that the genotypes are distributed in a way real
/// population data is not. Stored as one flag per filter rather than a single
/// "not PASS" bit so a reviewer reading the annotation can see *which* filter
/// fired.
const FILTER_FLAGS: &[(&str, &str, &str)] = &[
    (
        "AC0",
        "filterAc0",
        "FILTER=AC0: allele count is zero after filtering out low-confidence genotypes",
    ),
    (
        "AS_VQSR",
        "filterVqsr",
        "FILTER=AS_VQSR: site failed allele-specific VQSR thresholds",
    ),
    (
        "InbreedingCoeff",
        "filterInbreeding",
        "FILTER=InbreedingCoeff: inbreeding coefficient < -0.3",
    ),
];

/// Region-quality INFO flags, as (INFO key, output alias, description).
///
/// `lcr` and `segdup` mark the low-complexity and segmentally-duplicated
/// regions where short-read allele frequencies are systematically unreliable.
/// This is the same concern as the hand-curated homologous-gene list
/// (Mandelker 2016, PMID 27228465), but resolved per site rather than per gene.
/// `non_par` is required to interpret the XY-stratified counts: only outside a
/// pseudoautosomal region is an XY sample hemizygous.
const INFO_FLAGS: &[(&str, &str, &str)] = &[
    ("lcr", "lcr", "Variant falls within a low-complexity region"),
    (
        "segdup",
        "segdup",
        "Variant falls within a segmental duplication",
    ),
    (
        "non_par",
        "nonPar",
        "Sex-chromosome variant falls outside a pseudoautosomal region",
    ),
];

/// Per-allele (`Number=A`) XY-stratified counts.
///
/// On the non-PAR regions of chrX and chrY, gnomAD calls XY samples haploid, so
/// `AC_XY` is the count of hemizygous individuals. That is the observation ACMG
/// BS2 asks for on an X-linked gene, and it is invisible in `nhomalt`.
///
/// `nhomalt_XY` is deliberately *not* extracted. Because those calls are
/// haploid, gnomAD never records an XY sample as homozygous: across all 6,955
/// non-PAR chrX records in the IDS region it is zero, including at a site with
/// 109,916 XY carriers. Inside the PAR, XY samples are diploid and the global
/// `nhomalt` already counts them. The field therefore has no reading under
/// which it adds information.
const XY_ALLELE_INTS: &[(&str, &str, &str)] = &[(
    "AC_XY",
    "allAcXY",
    "Alternate allele count in XY samples (hemizygous individuals outside the PAR)",
)];

/// Per-site (`Number=1`) XY-stratified counts.
const XY_SITE_INTS: &[(&str, &str, &str)] =
    &[("AN_XY", "allAnXY", "Total allele number in XY samples")];

/// Filtering allele frequencies (Whiffin 2017, PMID 28518168).
///
/// The FAF is the lower bound of the 95 % confidence interval on the allele
/// frequency, computed per genetic-ancestry group. `fafmax_faf95_max` is the
/// maximum across groups, which is the statistic ACMG BA1/BS1 actually want:
/// it is robust to a founder variant that is common in one population and
/// absent elsewhere, and to a frequency estimated from very few alleles. Both
/// failure modes were raised in the round-2 medical-genetics review.
const FAF_FLOATS: &[(&str, &str, &str)] = &[
    (
        "faf95",
        "faf95",
        "Filtering allele frequency (95% CI lower bound), all samples",
    ),
    (
        "fafmax_faf95_max",
        "faf95Max",
        "Maximum filtering allele frequency (95% CI lower bound) across genetic-ancestry groups",
    ),
];

/// A decoded value for one extended column, before it is rendered into either
/// output format.
#[derive(Debug, Clone, Copy, PartialEq)]
enum ExtValue {
    Int(Option<i64>),
    Float(Option<f64>),
    Flag(bool),
}

/// Extract every extended column for one alternate allele, in schema order.
///
/// Shared by both encoders so the v1 `.osa` JSON and the v2 `.osa2` columns are
/// populated from exactly the same logic. Must stay in the same order as
/// [`extended_fields`]; `test_extended_fields_match_extended_values` enforces it.
fn extended_values(
    info_map: &HashMap<String, String>,
    filter_column: &str,
    allele_idx: usize,
    field_names: &FieldNames,
    site: (&str, u32),
) -> Vec<(&'static str, ExtValue)> {
    let mut out = Vec::with_capacity(
        XY_ALLELE_INTS.len()
            + XY_SITE_INTS.len()
            + FAF_FLOATS.len()
            + INFO_FLAGS.len()
            + FILTER_FLAGS.len(),
    );

    // Every extended key is looked up under the name *this* release spells it
    // with; `ext_key` is identity on the standard release.
    let values_for = |key: &str| {
        split_info_values(
            info_map
                .get(field_names.ext_key(key).as_ref())
                .map(String::as_str),
        )
    };

    for (key, alias, _) in XY_ALLELE_INTS {
        let vals = values_for(key);
        out.push((
            *alias,
            ExtValue::Int(vals.get(allele_idx).and_then(|s| s.parse::<i64>().ok())),
        ));
    }
    for (key, alias, _) in XY_SITE_INTS {
        let vals = values_for(key);
        out.push((
            *alias,
            ExtValue::Int(vals.first().and_then(|s| s.parse::<i64>().ok())),
        ));
    }
    for (key, alias, _) in FAF_FLOATS {
        let vals = values_for(key);
        out.push((
            *alias,
            ExtValue::Float(vals.get(allele_idx).and_then(|s| s.parse::<f64>().ok())),
        ));
    }
    for (key, alias, _) in INFO_FLAGS {
        let set = if *alias == "nonPar" && field_names.derive_non_par {
            is_non_par_grch38(site.0, site.1)
        } else {
            info_map.contains_key(*key)
        };
        out.push((*alias, ExtValue::Flag(set)));
    }
    for (name, alias, _) in FILTER_FLAGS {
        out.push((
            *alias,
            ExtValue::Flag(filter_fired(info_map, filter_column, name)),
        ));
    }

    out
}

/// The pseudoautosomal regions of GRCh38, as `(chromosome, first, last)`, 1-based
/// and inclusive: the GRC definition.
///
/// gnomAD's own `non_par` flag, read from the v4.1 *genomes* release at both
/// edges of each region (the exomes release has no record near any of them),
/// agrees with these: on chrX the flag is off at 2,781,479 and on at
/// 2,781,480, on from the start of the data to 155,701,228 and off from
/// 155,701,918, and off through 156,030,805; on chrY it is on from 2,781,489 and
/// through 56,887,900, and the PARs of chrY hold no records at all. Only the
/// first of those edges is exact to the base, the rest falling in gaps without
/// records.
const PAR_GRCH38: [(&str, u32, u32); 4] = [
    ("chrX", 10_001, 2_781_479),
    ("chrX", 155_701_383, 156_030_895),
    ("chrY", 10_001, 2_781_479),
    ("chrY", 56_887_903, 57_217_415),
];

/// Whether a GRCh38 sex-chromosome position lies outside the pseudoautosomal
/// regions, which is where XY samples are hemizygous.
///
/// Used where the release does not say: the v4.1 joint release declares no
/// `non_par` flag, and without one `AC_XY` could not be read as a count of
/// hemizygous individuals, which is the observation BS2 asks for on an X-linked
/// gene. Every other chromosome is not a sex chromosome, so `false`.
fn is_non_par_grch38(chrom: &str, pos: u32) -> bool {
    matches!(chrom, "chrX" | "chrY")
        && !PAR_GRCH38
            .iter()
            .any(|(c, first, last)| *c == chrom && (*first..=*last).contains(&pos))
}

/// What to say about the region flags the VCF's header does not declare, or `None` when it declares both.
///
/// A database built from a VCF with no `lcr` and no `segdup` flag cannot mark a
/// site as low-complexity or as segmentally duplicated, and the classifier reads
/// an absent flag as "not flagged" (see `GnomadData`), so
/// `gnomad_region_flags_block_frequency` would never act on it. That is the case
/// for the v4.1 joint release and is not a reason to avoid it, but it is a
/// difference from the exomes and genomes releases that the build should not
/// leave to be rediscovered.
fn region_flags_warning(info_ids: &HashSet<String>) -> Option<String> {
    let missing: Vec<&str> = ["lcr", "segdup"]
        .into_iter()
        .filter(|flag| !info_ids.contains(*flag))
        .collect();
    if missing.is_empty() {
        return None;
    }
    Some(format!(
        "the gnomAD VCF declares no `{}` INFO flag, so this database cannot mark a site as \
         low-complexity or segmentally duplicated and the region veto of the ACMG frequency \
         criteria (`gnomad_region_flags_block_frequency`) will not act on the sites it covers \
         (in the headers read on 4 November 2026 the v4.1 joint release declares neither, and the \
         exomes and genomes releases declare both)",
        missing.join("` or `")
    ))
}

/// Say, once per build, which region flags the VCF's header does not declare.
///
/// Printed and not logged: the command line installs a logger that shows errors
/// only, so a `log::warn!` here was a warning nobody saw, and `writer_v2.rs`
/// records the same trap from an earlier time.
fn warn_if_region_flags_missing(info_ids: &HashSet<String>) {
    if let Some(warning) = region_flags_warning(info_ids) {
        eprintln!("warning: {warning}");
    }
}

/// Whether the VCF FILTER column lists `name`.
///
/// FILTER is a semicolon-separated list, or `PASS` / `.` when nothing fired.
fn filter_has(filter_column: &str, name: &str) -> bool {
    filter_column.split(';').any(|f| f == name)
}

/// INFO keys carrying the per-callset filter names in the joint release, as
/// comma-separated lists (`exomes_filters=AC0,AS_VQSR`).
const JOINT_FILTER_KEYS: &[&str] = &["exomes_filters", "genomes_filters"];

/// Whether `name` fired for this record in any callset it was called in.
///
/// The separate exomes and genomes VCFs put the filter names in the FILTER
/// column. The joint release cannot: it merges two callsets that were filtered
/// independently, so its column records *which side* failed
/// (`EXOMES_FILTERED` / `GENOMES_FILTERED` / `BOTH_FILTERED` / `PASS`) and the
/// names themselves move into [`JOINT_FILTER_KEYS`].
///
/// Reading only the column there left all three flags unset, so a site that
/// failed both callsets annotated exactly like a clean `PASS` - which is the
/// reading that matters, because these flags exist to stop a filtered site
/// being used as benign frequency evidence. Measured over the first 2,571
/// records of the v4.1 joint chr21 release, 2,252 carry a per-callset filter
/// name (87.6 %) and none of them reported one; every non-`PASS` record in
/// that sample carries a name in [`JOINT_FILTER_KEYS`] and every `PASS` record
/// carries none, so the column and the lists agree on *whether* a filter fired
/// and disagree only on *what* did. The whole chromosome was not counted -
/// the joint chr21 VCF is 11 GiB - so the rate is a sample, not a census.
///
/// A name is reported if it fired in *either* callset. That is the conservative
/// direction for a guard against trusting a frequency: a variant filtered in
/// the exomes and clean in the genomes still has one untrustworthy component,
/// and the flag says which filter fired, not how much of the merge it covers.
/// Which side failed remains readable from the FILTER column itself.
fn filter_fired(info_map: &HashMap<String, String>, filter_column: &str, name: &str) -> bool {
    if filter_has(filter_column, name) {
        return true;
    }
    JOINT_FILTER_KEYS.iter().any(|key| {
        info_map
            .get(*key)
            .is_some_and(|v| v.split(',').any(|f| f == name))
    })
}

/// INFO field names for a particular gnomAD release flavor.
///
/// Built from the VCF header so we use whatever names the upstream file
/// actually exposes. See module docs for the v4.1-joint vs. v4.0 split.
#[derive(Debug, Clone)]
struct FieldNames {
    af: String,
    an: String,
    ac: String,
    nhomalt: String,
    /// Format string for per-population AF, with `{}` substituted for the
    /// population code (e.g., `"AF_{}"` or `"AF_joint_{}"`).
    af_pop_template: String,
    /// Suffix marking this release on the extended INFO keys: empty for the
    /// separate exomes/genomes VCFs, `_joint` for the joint release.
    flavor: String,
    /// The release declares no `non_par` flag, so a sex-chromosome site's status
    /// is worked out from the pseudoautosomal coordinates instead. True for the
    /// v4.1 joint release only: its header has none of `lcr`, `segdup` and
    /// `non_par`, which the separate exomes and genomes releases all declare.
    derive_non_par: bool,
}

impl FieldNames {
    fn standard() -> Self {
        Self {
            af: "AF".into(),
            an: "AN".into(),
            ac: "AC".into(),
            nhomalt: "nhomalt".into(),
            af_pop_template: "AF_{}".into(),
            flavor: String::new(),
            derive_non_par: false,
        }
    }

    fn joint() -> Self {
        Self {
            af: "AF_joint".into(),
            an: "AN_joint".into(),
            ac: "AC_joint".into(),
            nhomalt: "nhomalt_joint".into(),
            af_pop_template: "AF_joint_{}".into(),
            flavor: "_joint".into(),
            derive_non_par: false,
        }
    }

    /// The INFO key this release uses for an extended column declared under its
    /// standard-release name.
    ///
    /// gnomAD appends the release flavor at the end of the key, except where the
    /// key ends in a *sample stratifier* - a population code, or `XY` - which
    /// qualifies the statistic and so stays outermost. From the v4.1 joint
    /// header: `faf95` -> `faf95_joint` and
    /// `fafmax_faf95_max_gen_anc` -> `fafmax_faf95_max_gen_anc_joint`, because
    /// `_gen_anc` names part of the statistic rather than a subset of samples;
    /// but `AC_XY` -> `AC_joint_XY`, the same shape as `AF_nfe` ->
    /// `AF_joint_nfe`.
    ///
    /// Identity on the standard release, where `flavor` is empty. Per-population
    /// keys do not come through here - [`FieldNames::pop_key`] already builds
    /// them from a template that carries the flavor.
    ///
    /// Borrows rather than allocates when the flavor is empty. The caller has
    /// the key as a `&'static str` from a descriptor table and wants it only to
    /// index `info_map`, and this runs once per extended column per allele of
    /// every record in the build - so on the standard release, which is what
    /// the genome-scale exomes and genomes databases are built from, returning
    /// `String` would heap-copy four static keys per allele to look each one up
    /// and drop it.
    fn ext_key<'a>(&self, base: &'a str) -> Cow<'a, str> {
        if self.flavor.is_empty() {
            return Cow::Borrowed(base);
        }
        match base.strip_suffix("_XY") {
            Some(statistic) => Cow::Owned(format!("{statistic}{}_XY", self.flavor)),
            None => Cow::Owned(format!("{base}{}", self.flavor)),
        }
    }

    fn pop_key(&self, pop: &str) -> String {
        self.af_pop_template.replace("{}", pop)
    }
}

/// Pick a field-naming scheme based on which INFO IDs the VCF header
/// declares. Prefer standard names when present; fall back to the joint
/// names if the standard `AF` is absent but `AF_joint` is declared.
///
/// Some locally-processed files may use a hyphen separator for per-population
/// fields (`AF-afr`) rather than the standard underscore (`AF_afr`). We
/// detect this by checking whether any `AF-<pop>` field appears in the header.
fn detect_field_names(info_ids: &HashSet<String>) -> FieldNames {
    if info_ids.contains("AF") {
        let mut names = FieldNames::standard();
        if POPULATIONS
            .iter()
            .any(|p| info_ids.contains(&format!("AF-{p}")))
        {
            names.af_pop_template = "AF-{}".into();
        }
        names
    } else if info_ids.contains("AF_joint") {
        let mut names = FieldNames::joint();
        names.derive_non_par = !info_ids.contains("non_par");
        names
    } else {
        FieldNames::standard()
    }
}

/// Extract the `ID=` value from a `##INFO=<ID=...,Number=...,...>` header
/// line. Returns `None` for non-INFO lines or malformed entries.
///
/// Handles the two real-world quirks of VCF headers:
/// - The trailing `>` when `ID` is the last attribute
///   (`##INFO=<...,ID=AF>` must yield `"AF"`, not `"AF>"`).
/// - Commas inside quoted `Description="foo, bar"` values, which a naive
///   `split(',')` would split on. We walk the body tracking quote state
///   so attributes can appear in any order.
fn parse_info_id(line: &str) -> Option<&str> {
    let body = line.strip_prefix("##INFO=<")?.strip_suffix('>')?;
    let bytes = body.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        // Skip leading whitespace between attributes.
        while i < bytes.len() && bytes[i] == b' ' {
            i += 1;
        }
        let key_start = i;
        while i < bytes.len() && bytes[i] != b'=' && bytes[i] != b',' {
            i += 1;
        }
        let key = &body[key_start..i];
        // Bare attribute with no value: skip the separator and continue.
        if i >= bytes.len() || bytes[i] == b',' {
            if i < bytes.len() {
                i += 1;
            }
            continue;
        }
        // Consume '=' and read the value, respecting double-quoted strings.
        i += 1;
        let value_start = i;
        let mut in_quotes = false;
        while i < bytes.len() {
            match bytes[i] {
                b'"' => in_quotes = !in_quotes,
                b',' if !in_quotes => break,
                _ => {}
            }
            i += 1;
        }
        if key == "ID" {
            let mut value = &body[value_start..i];
            if value.len() >= 2 && value.starts_with('"') && value.ends_with('"') {
                value = &value[1..value.len() - 1];
            }
            return Some(value);
        }
        if i < bytes.len() {
            i += 1; // skip the ',' separator
        }
    }
    None
}

/// Parse a gnomAD sites-only VCF and produce sorted `AnnotationRecord`s.
///
/// Collects all records into memory and sorts. For genome-scale VCFs use
/// `iter_gnomad_vcf` instead, which streams one block at a time.
#[cfg(test)]
pub fn parse_gnomad_vcf<R: BufRead>(
    reader: R,
    chrom_to_idx: &HashMap<String, u16>,
) -> Result<Vec<AnnotationRecord>> {
    let mut records: Vec<_> = iter_gnomad_vcf(reader, chrom_to_idx).collect::<Result<_>>()?;
    records.sort_by(|a, b| {
        a.chrom_idx
            .cmp(&b.chrom_idx)
            .then(a.position.cmp(&b.position))
    });
    Ok(records)
}

/// Stream a coordinate-sorted gnomAD VCF as `AnnotationRecord`s without
/// buffering the whole file in memory.
///
/// The input must already be sorted by chromosome and position (all standard
/// gnomAD releases are). The writer will detect and error on out-of-order
/// records.
pub fn iter_gnomad_vcf<'a, R: BufRead>(
    reader: R,
    chrom_to_idx: &'a HashMap<String, u16>,
) -> GnomadRecordIter<'a, R> {
    GnomadRecordIter {
        lines: reader.lines(),
        chrom_to_idx,
        pending: VecDeque::new(),
        info_ids: HashSet::new(),
        field_names: None,
        extra: None,
    }
}

pub struct GnomadRecordIter<'a, R: BufRead> {
    lines: std::io::Lines<R>,
    chrom_to_idx: &'a HashMap<String, u16>,
    pending: VecDeque<AnnotationRecord>,
    info_ids: HashSet<String>,
    field_names: Option<FieldNames>,
    extra: Option<Rc<ExtraInfo>>,
}

impl<R: BufRead> GnomadRecordIter<'_, R> {
    /// Write the `--extra-info` columns into every record, after the built-in ones.
    pub fn with_extra_info(mut self, extra: Rc<ExtraInfo>) -> Self {
        self.extra = Some(extra);
        self
    }
}

impl<R: BufRead> Iterator for GnomadRecordIter<'_, R> {
    type Item = Result<AnnotationRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(record) = self.pending.pop_front() {
                return Some(Ok(record));
            }

            let line = match self.lines.next()? {
                Ok(l) => l,
                Err(e) => return Some(Err(e).context("Reading gnomAD VCF line")),
            };

            if line.starts_with('#') {
                if let Some(id) = parse_info_id(&line) {
                    self.info_ids.insert(id.to_string());
                }
                continue;
            }

            let field_names = self.field_names.get_or_insert_with(|| {
                warn_if_region_flags_missing(&self.info_ids);
                detect_field_names(&self.info_ids)
            });

            let fields: Vec<&str> = line.splitn(9, '\t').collect();
            if fields.len() < 8 {
                continue;
            }

            let chrom = normalize_chrom(fields[0]);
            let chrom_idx = match self.chrom_to_idx.get(&chrom) {
                Some(&idx) => idx,
                None => continue,
            };

            let pos: u32 = match fields[1].parse() {
                Ok(p) => p,
                Err(_) => continue,
            };

            let ref_allele = fields[3].to_string();
            let alt_field = fields[4];
            let filter_column = fields[6];
            let info = fields[7];

            let info_map = parse_info(info);
            let alts: Vec<&str> = alt_field.split(',').collect();
            let all_afs = split_info_values(info_map.get(&field_names.af).map(|s| s.as_str()));
            let all_ans = split_info_values(info_map.get(&field_names.an).map(|s| s.as_str()));
            let all_acs = split_info_values(info_map.get(&field_names.ac).map(|s| s.as_str()));
            let all_nhomalt =
                split_info_values(info_map.get(&field_names.nhomalt).map(|s| s.as_str()));

            for (i, alt) in alts.iter().enumerate() {
                if *alt == "." || *alt == "*" {
                    continue;
                }
                let json = build_gnomad_json(
                    GlobalCounts {
                        af: all_afs.get(i).map(|s| s.as_str()),
                        an: all_ans.first().map(|s| s.as_str()),
                        ac: all_acs.get(i).map(|s| s.as_str()),
                        nhomalt: all_nhomalt.get(i).map(|s| s.as_str()),
                    },
                    &info_map,
                    filter_column,
                    i,
                    field_names,
                    (&chrom, pos),
                    self.extra.as_deref(),
                );
                self.pending.push_back(AnnotationRecord {
                    chrom_idx,
                    position: pos,
                    ref_allele: ref_allele.clone(),
                    alt_allele: alt.to_string(),
                    json,
                });
            }
        }
    }
}

/// The global AF/AN/AC/nhomalt for one alternate allele, already sliced out of
/// the INFO column by the caller. Bundled so they are split once per VCF line
/// rather than once per alternate allele.
struct GlobalCounts<'a> {
    af: Option<&'a str>,
    an: Option<&'a str>,
    ac: Option<&'a str>,
    nhomalt: Option<&'a str>,
}

fn build_gnomad_json(
    counts: GlobalCounts<'_>,
    info_map: &HashMap<String, String>,
    filter_column: &str,
    allele_idx: usize,
    field_names: &FieldNames,
    site: (&str, u32),
    extra: Option<&ExtraInfo>,
) -> String {
    let GlobalCounts {
        af,
        an,
        ac,
        nhomalt,
    } = counts;
    let mut parts = Vec::new();

    if let Some(af_str) = af {
        if let Ok(f) = af_str.parse::<f64>() {
            parts.push(format!("\"allAf\":{:.6e}", f));
        }
    }

    // AN/AC/nhomalt are written unquoted, so each must be a validated
    // non-negative integer — raw INFO-field text (e.g. the "." missing-value
    // sentinel or other garbage) would otherwise land in the JSON as a bare,
    // unquoted token and break every downstream serde_json::from_str on this
    // record. Mirrors the CNT validation in sources/cosmic.rs.
    if let Some(an_str) = an {
        if let Ok(n) = an_str.parse::<u64>() {
            parts.push(format!("\"allAn\":{}", n));
        }
    }

    if let Some(ac_str) = ac {
        if let Ok(n) = ac_str.parse::<u64>() {
            parts.push(format!("\"allAc\":{}", n));
        }
    }

    if let Some(nh) = nhomalt {
        if let Ok(n) = nh.parse::<u64>() {
            parts.push(format!("\"allHc\":{}", n));
        }
    }

    // Per-population AFs
    for pop in POPULATIONS {
        let key = field_names.pop_key(pop);
        if let Some(val) = info_map.get(&key) {
            let vals = split_info_values(Some(val.as_str()));
            if let Some(af_str) = vals.get(allele_idx) {
                if let Ok(f) = af_str.parse::<f64>() {
                    parts.push(format!("\"{}Af\":{:.6e}", pop, f));
                }
            }
        }
    }

    // Extended QC / stratified columns. Absent values and unset flags are
    // omitted entirely, so a site with nothing to report costs no bytes and an
    // older consumer that does not know these keys is unaffected.
    for (alias, value) in extended_values(info_map, filter_column, allele_idx, field_names, site) {
        match value {
            ExtValue::Int(Some(n)) => parts.push(format!("\"{}\":{}", alias, n)),
            ExtValue::Float(Some(f)) if f.is_finite() => {
                parts.push(format!("\"{}\":{:.6e}", alias, f))
            }
            ExtValue::Flag(true) => parts.push(format!("\"{}\":true", alias)),
            _ => {}
        }
    }

    if let Some(extra) = extra {
        extra.json_members(info_map, allele_idx, &mut parts);
    }

    format!("{{{}}}", parts.join(","))
}

/// Parse a VCF INFO column into a key -> value map.
///
/// Bare flags (`Number=0` entries such as `segdup`, which appear with no `=`)
/// are stored with an empty value, so `contains_key` answers "is this flag
/// set?" while `get` on a valued key is unaffected.
fn parse_info(info: &str) -> HashMap<String, String> {
    let mut map = HashMap::new();
    for pair in info.split(';') {
        match pair.split_once('=') {
            Some((key, value)) => {
                map.insert(key.to_string(), value.to_string());
            }
            None if !pair.is_empty() && pair != "." => {
                map.insert(pair.to_string(), String::new());
            }
            None => {}
        }
    }
    map
}

fn split_info_values(value: Option<&str>) -> Vec<String> {
    match value {
        Some(v) => v.split(',').map(|s| s.to_string()).collect(),
        None => Vec::new(),
    }
}

fn normalize_chrom(chrom: &str) -> String {
    if chrom.starts_with("chr") {
        chrom.to_string()
    } else {
        format!("chr{}", chrom)
    }
}

// =============================================================================
// v2 (.osa2) encoding
// =============================================================================

/// Multiplier for allele-frequency floats stored as u32 (`stored = (af * M) as u32`).
/// This gives a fixed *absolute* resolution of `1 / M` = 5e-7 (not a fixed
/// number of significant digits — precision in relative terms degrades as AF
/// shrinks), while staying well under `u32::MAX` for any AF in 0..1. The v1
/// builder formats the raw VCF float, so a v1 and a v2 database agree for every
/// AF coarser than 5e-7 — which is all of gnomAD except the very rarest v4
/// singletons (AF ~6e-7 at ~1.6M alleles), where v2 truncates down to the
/// nearest 5e-7 step and v1 does not. AC/AN/nhomalt are integers and always exact.
const AF_MULTIPLIER: u32 = 2_000_000;

fn af_field(field: &str, alias: &str, description: &str) -> Field {
    Field {
        field: field.into(),
        alias: alias.into(),
        ftype: FieldType::Float,
        multiplier: AF_MULTIPLIER,
        zigzag: false,
        missing_value: u32::MAX,
        missing_string: ".".into(),
        description: description.into(),
    }
}

fn count_field(field: &str, alias: &str, description: &str) -> Field {
    Field {
        field: field.into(),
        alias: alias.into(),
        ftype: FieldType::Integer,
        multiplier: 1,
        zigzag: false,
        missing_value: u32::MAX,
        missing_string: ".".into(),
        description: description.into(),
    }
}

/// A boolean column. `missing_value` is deliberately *not* `u32::MAX`: a flag
/// has no missing state, only set (1) or unset (0), and leaving the sentinel at
/// `u32::MAX` would make every unset flag decode as `null` rather than `false`.
fn flag_field(field: &str, alias: &str, description: &str) -> Field {
    Field {
        field: field.into(),
        alias: alias.into(),
        ftype: FieldType::Flag,
        multiplier: 1,
        zigzag: false,
        missing_value: u32::MAX,
        missing_string: ".".into(),
        description: description.into(),
    }
}

/// The extended QC / stratified columns, in the order [`extended_values`]
/// produces them.
fn extended_fields() -> Vec<Field> {
    let mut fields = Vec::new();
    for (key, alias, desc) in XY_ALLELE_INTS {
        fields.push(count_field(key, alias, desc));
    }
    for (key, alias, desc) in XY_SITE_INTS {
        fields.push(count_field(key, alias, desc));
    }
    for (key, alias, desc) in FAF_FLOATS {
        fields.push(af_field(key, alias, desc));
    }
    for (key, alias, desc) in INFO_FLAGS {
        fields.push(flag_field(key, alias, desc));
    }
    for (key, alias, desc) in FILTER_FLAGS {
        fields.push(flag_field(key, alias, desc));
    }
    fields
}

/// Encode one extended column's value into its u32 slot.
fn encode_ext(field: &Field, value: ExtValue) -> u32 {
    match value {
        ExtValue::Int(Some(n)) => field.encode_int(n),
        ExtValue::Float(Some(f)) => field.encode_float(f),
        ExtValue::Int(None) | ExtValue::Float(None) => field.missing_value,
        ExtValue::Flag(b) => u32::from(b),
    }
}

/// Canonical gnomAD v2 (`.osa2`) field schema. The value vector produced by
/// [`iter_gnomad_osa2`] is parallel to this list, in this exact order: global
/// AF / AN / AC / nhomalt followed by per-population AF for each entry in
/// [`POPULATIONS`]. The aliases match the JSON keys the v1 builder emits
/// (`allAf`, `allAn`, `allAc`, `allHc`, `<pop>Af`). Counts (AN/AC/nhomalt) are
/// byte-identical to v1; AFs are quantized to a fixed 5e-7 resolution (see
/// [`AF_MULTIPLIER`]), so they match v1 for every AF except the rarest v4
/// singletons below that floor.
pub fn gnomad_osa2_fields() -> Vec<Field> {
    let mut fields = vec![
        af_field("AF", "allAf", "Global allele frequency"),
        count_field("AN", "allAn", "Total allele number"),
        count_field("AC", "allAc", "Allele count"),
        count_field("nhomalt", "allHc", "Homozygote count"),
    ];
    for pop in POPULATIONS {
        fields.push(af_field(
            &format!("AF_{pop}"),
            &format!("{pop}Af"),
            &format!("{} allele frequency", pop.to_uppercase()),
        ));
    }
    fields.extend(extended_fields());
    fields
}

/// The JSON keys a gnomAD database writes itself, in v1 and v2 alike, which an
/// `--extra-info` alias may not take.
pub fn gnomad_json_keys() -> Vec<String> {
    gnomad_osa2_fields().into_iter().map(|f| f.alias).collect()
}

/// Index of the first extended column in [`gnomad_osa2_fields`].
fn extended_offset() -> usize {
    4 + POPULATIONS.len()
}

/// Standard gnomAD `.osa2` metadata. Mirrors the v1 header (`json_key =
/// "gnomad"`, allele-matched, non-positional) so the annotation pipeline
/// treats a v1 and v2 gnomAD database identically.
pub fn gnomad_osa2_metadata(assembly: &str) -> Osa2Metadata {
    Osa2Metadata {
        format_version: 2,
        name: "gnomAD".into(),
        version: "latest".into(),
        assembly: assembly.into(),
        json_key: "gnomad".into(),
        match_by_allele: true,
        is_array: false,
        is_positional: false,
        chunk_bits: 20,
        description: format!("gnomAD population frequencies for {assembly}"),
    }
}

/// Stream a coordinate-sorted gnomAD VCF as `.osa2` records with parallel u32
/// value arrays (parallel to [`gnomad_osa2_fields`]), without buffering the
/// whole file. Reuses the same INFO field-name detection as the v1 path, so
/// v2/v3/v4/joint releases and hyphen-separated local files are all handled.
pub fn iter_gnomad_osa2<'a, R: BufRead>(
    reader: R,
    chrom_to_idx: &'a HashMap<String, u16>,
) -> GnomadOsa2Iter<'a, R> {
    GnomadOsa2Iter {
        lines: reader.lines(),
        chrom_to_idx,
        fields: gnomad_osa2_fields(),
        pending: VecDeque::new(),
        info_ids: HashSet::new(),
        field_names: None,
        extra: None,
    }
}

pub struct GnomadOsa2Iter<'a, R: BufRead> {
    lines: std::io::Lines<R>,
    chrom_to_idx: &'a HashMap<String, u16>,
    fields: Vec<Field>,
    pending: VecDeque<Osa2Record>,
    info_ids: HashSet<String>,
    field_names: Option<FieldNames>,
    extra: Option<Rc<ExtraInfo>>,
}

impl<R: BufRead> GnomadOsa2Iter<'_, R> {
    /// Append the `--extra-info` columns to every record, after the columns of
    /// [`gnomad_osa2_fields`]; the writer takes `ExtraInfo::fields` in the same order.
    pub fn with_extra_info(mut self, extra: Rc<ExtraInfo>) -> Self {
        self.extra = Some(extra);
        self
    }
}

impl<R: BufRead> Iterator for GnomadOsa2Iter<'_, R> {
    type Item = Result<Osa2Record>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(record) = self.pending.pop_front() {
                return Some(Ok(record));
            }

            let line = match self.lines.next()? {
                Ok(l) => l,
                Err(e) => return Some(Err(e).context("Reading gnomAD VCF line")),
            };

            if line.starts_with('#') {
                if let Some(id) = parse_info_id(&line) {
                    self.info_ids.insert(id.to_string());
                }
                continue;
            }

            let field_names = self.field_names.get_or_insert_with(|| {
                warn_if_region_flags_missing(&self.info_ids);
                detect_field_names(&self.info_ids)
            });

            let cols: Vec<&str> = line.splitn(9, '\t').collect();
            if cols.len() < 8 {
                continue;
            }

            let chrom = normalize_chrom(cols[0]);
            if !self.chrom_to_idx.contains_key(&chrom) {
                continue;
            }
            let pos: u32 = match cols[1].parse() {
                Ok(p) => p,
                Err(_) => continue,
            };
            let ref_allele = cols[3].as_bytes().to_vec();
            let alt_field = cols[4];
            let filter_column = cols[6];
            let info_map = parse_info(cols[7]);

            let all_afs = split_info_values(info_map.get(&field_names.af).map(|s| s.as_str()));
            // AN is a per-site (Number=1) value; AF/AC/nhomalt are per-allele.
            let an = all_from(&info_map, &field_names.an);
            let all_acs = split_info_values(info_map.get(&field_names.ac).map(|s| s.as_str()));
            let all_nh = split_info_values(info_map.get(&field_names.nhomalt).map(|s| s.as_str()));

            for (ai, alt) in alt_field.split(',').enumerate() {
                if alt == "." || alt == "*" {
                    continue;
                }
                // Value order MUST match `gnomad_osa2_fields()`.
                let mut values = Vec::with_capacity(self.fields.len());
                values.push(enc_float(
                    &self.fields[0],
                    all_afs.get(ai).map(|s| s.as_str()),
                ));
                values.push(enc_int(&self.fields[1], an.first().map(|s| s.as_str())));
                values.push(enc_int(
                    &self.fields[2],
                    all_acs.get(ai).map(|s| s.as_str()),
                ));
                values.push(enc_int(&self.fields[3], all_nh.get(ai).map(|s| s.as_str())));
                for (pi, pop) in POPULATIONS.iter().enumerate() {
                    let key = field_names.pop_key(pop);
                    let vals = split_info_values(info_map.get(&key).map(|s| s.as_str()));
                    values.push(enc_float(
                        &self.fields[4 + pi],
                        vals.get(ai).map(|s| s.as_str()),
                    ));
                }
                let ext_off = extended_offset();
                for (ei, (_, value)) in
                    extended_values(&info_map, filter_column, ai, field_names, (&chrom, pos))
                        .into_iter()
                        .enumerate()
                {
                    values.push(encode_ext(&self.fields[ext_off + ei], value));
                }
                if let Some(extra) = &self.extra {
                    match extra.encode(&info_map, ai) {
                        Ok(extra_values) => values.extend(extra_values),
                        Err(e) => {
                            return Some(Err(e.context(format!(
                                "gnomAD record {chrom}:{pos} {}>{alt}",
                                String::from_utf8_lossy(&ref_allele)
                            ))))
                        }
                    }
                }

                self.pending.push_back(Osa2Record {
                    chrom: chrom.clone(),
                    position: pos,
                    ref_allele: ref_allele.clone(),
                    alt_allele: alt.as_bytes().to_vec(),
                    values,
                    json_blob: None,
                });
            }
        }
    }
}

fn all_from(info: &HashMap<String, String>, key: &str) -> Vec<String> {
    split_info_values(info.get(key).map(|s| s.as_str()))
}

fn enc_float(field: &Field, raw: Option<&str>) -> u32 {
    match raw.and_then(|s| s.parse::<f64>().ok()) {
        Some(f) => field.encode_float(f),
        None => field.missing_value,
    }
}

fn enc_int(field: &Field, raw: Option<&str>) -> u32 {
    match raw.and_then(|s| s.parse::<i64>().ok()) {
        Some(i) => field.encode_int(i),
        None => field.missing_value,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_gnomad_vcf() {
        let vcf = "\
##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total allele number\">
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10001\t.\tA\tG\t.\tPASS\tAF=0.001;AN=150000;AC=150;nhomalt=2;AF_afr=0.002;AF_nfe=0.0005
chr1\t20000\t.\tC\tT,A\t.\tPASS\tAF=0.01,0.005;AN=140000;AC=1400,700;nhomalt=10,3;AF_eas=0.02,0.01
";

        let mut chrom_map = HashMap::new();
        chrom_map.insert("chr1".to_string(), 0u16);

        let records = parse_gnomad_vcf(vcf.as_bytes(), &chrom_map).unwrap();
        assert_eq!(records.len(), 3); // 1 SNV + 2 from multi-allelic

        // First record
        assert_eq!(records[0].position, 10001);
        assert!(records[0].json.contains("\"allAf\":"));
        assert!(records[0].json.contains("\"afrAf\":"));
        assert!(records[0].json.contains("\"nfeAf\":"));

        // Multi-allelic: second alt
        assert_eq!(records[2].position, 20000);
        assert_eq!(records[2].alt_allele, "A");
    }

    #[test]
    fn test_parse_gnomad_v41_joint_vcf() {
        // Regression for issue #39: v4.1 joint release uses *_joint suffixes
        // and FV_GNOMAD came out empty because the parser only looked for
        // the bare AF/AC/AN names.
        let vcf = "\
##fileformat=VCFv4.2
##INFO=<ID=AF_joint,Number=A,Type=Float,Description=\"Joint allele frequency\">
##INFO=<ID=AN_joint,Number=1,Type=Integer,Description=\"Joint total allele number\">
##INFO=<ID=AC_joint,Number=A,Type=Integer,Description=\"Joint allele count\">
##INFO=<ID=nhomalt_joint,Number=A,Type=Integer,Description=\"Joint homozygote count\">
##INFO=<ID=AF_joint_afr,Number=A,Type=Float,Description=\"Joint AF AFR\">
##INFO=<ID=AF_joint_nfe,Number=A,Type=Float,Description=\"Joint AF NFE\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10001\t.\tA\tG\t.\tPASS\tAF_joint=0.001;AN_joint=150000;AC_joint=150;nhomalt_joint=2;AF_joint_afr=0.002;AF_joint_nfe=0.0005
chr1\t20000\t.\tC\tT,A\t.\tPASS\tAF_joint=0.01,0.005;AN_joint=140000;AC_joint=1400,700;nhomalt_joint=10,3;AF_joint_eas=0.02,0.01
";

        let mut chrom_map = HashMap::new();
        chrom_map.insert("chr1".to_string(), 0u16);

        let records = parse_gnomad_vcf(vcf.as_bytes(), &chrom_map).unwrap();
        assert_eq!(records.len(), 3);

        // First record: all frequency fields populated, not empty.
        assert_eq!(records[0].position, 10001);
        assert!(
            records[0].json.contains("\"allAf\":"),
            "missing allAf in: {}",
            records[0].json
        );
        assert!(
            records[0].json.contains("\"allAn\":150000"),
            "missing allAn in: {}",
            records[0].json
        );
        assert!(
            records[0].json.contains("\"allAc\":150"),
            "missing allAc in: {}",
            records[0].json
        );
        assert!(
            records[0].json.contains("\"allHc\":2"),
            "missing allHc in: {}",
            records[0].json
        );
        assert!(
            records[0].json.contains("\"afrAf\":"),
            "missing afrAf in: {}",
            records[0].json
        );
        assert!(
            records[0].json.contains("\"nfeAf\":"),
            "missing nfeAf in: {}",
            records[0].json
        );

        // Multi-allelic: second alt also gets per-allele values.
        assert_eq!(records[2].position, 20000);
        assert_eq!(records[2].alt_allele, "A");
        assert!(
            records[2].json.contains("\"allAc\":700"),
            "second alt should pick second AC value: {}",
            records[2].json
        );
    }

    #[test]
    fn test_garbage_an_ac_nhomalt_omitted_not_emitted_unescaped() {
        // AN/AC/nhomalt are spliced into the JSON unquoted, so malformed
        // upstream text (e.g. the "." missing-value sentinel or other
        // garbage) must be dropped rather than emitted as a bare token that
        // would break serde_json::from_str on the whole record.
        let vcf = "\
##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total allele number\">
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10001\t.\tA\tG\t.\tPASS\tAF=0.001;AN=not_a_number;AC=garbage;nhomalt=.
";
        let mut chrom_map = HashMap::new();
        chrom_map.insert("chr1".to_string(), 0u16);

        let records = parse_gnomad_vcf(vcf.as_bytes(), &chrom_map).unwrap();
        assert_eq!(records.len(), 1);
        // Malformed fields must be entirely absent, not emitted as garbage.
        assert!(!records[0].json.contains("allAn"));
        assert!(!records[0].json.contains("allAc"));
        assert!(!records[0].json.contains("allHc"));
        // The emitted JSON must still be valid.
        let v: serde_json::Value = serde_json::from_str(&records[0].json).unwrap();
        assert!(v.get("allAf").is_some());
    }

    #[test]
    fn test_detect_field_names_prefers_standard() {
        let mut ids = HashSet::new();
        ids.insert("AF".into());
        ids.insert("AF_joint".into());
        let names = detect_field_names(&ids);
        assert_eq!(names.af, "AF");
    }

    #[test]
    fn test_detect_field_names_hyphen_separator() {
        // Some locally-processed files use AF-afr (hyphen) instead of the standard AF_afr.
        let mut ids = HashSet::new();
        ids.insert("AF".into());
        ids.insert("AN".into());
        ids.insert("AF-afr".into());
        ids.insert("AF-nfe".into());
        let names = detect_field_names(&ids);
        assert_eq!(names.af, "AF");
        assert_eq!(names.pop_key("afr"), "AF-afr");
        assert_eq!(names.pop_key("nfe"), "AF-nfe");
    }

    #[test]
    fn test_detect_field_names_falls_back_to_joint() {
        let mut ids = HashSet::new();
        ids.insert("AF_joint".into());
        ids.insert("AC_joint".into());
        let names = detect_field_names(&ids);
        assert_eq!(names.af, "AF_joint");
        assert_eq!(names.pop_key("nfe"), "AF_joint_nfe");
    }

    #[test]
    fn test_parse_info_id_standard() {
        let line = "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">";
        assert_eq!(parse_info_id(line), Some("AF"));
    }

    #[test]
    fn test_parse_info_id_trailing_angle_bracket() {
        // ID is the last attribute — the closing '>' must not be captured.
        let line = "##INFO=<Number=A,Type=Float,ID=AF>";
        assert_eq!(parse_info_id(line), Some("AF"));
    }

    #[test]
    fn test_parse_info_id_reordered_with_quoted_comma() {
        // Description quoted string contains commas — must not split inside it.
        let line = "##INFO=<Number=A,Type=Float,Description=\"AF, joint, multi-pop\",ID=AF_joint>";
        assert_eq!(parse_info_id(line), Some("AF_joint"));
    }

    #[test]
    fn test_parse_info_id_quoted_id_value() {
        let line = "##INFO=<ID=\"weird_id\",Number=A,Type=Float,Description=\"x\">";
        assert_eq!(parse_info_id(line), Some("weird_id"));
    }

    #[test]
    fn test_parse_info_id_non_info_line() {
        assert_eq!(parse_info_id("##fileformat=VCFv4.2"), None);
        assert_eq!(parse_info_id("#CHROM\tPOS\tID"), None);
    }

    #[test]
    fn test_parse_info_id_malformed_no_closing_bracket() {
        // Missing trailing '>' — refuse to parse rather than guess.
        let line = "##INFO=<ID=AF,Number=A";
        assert_eq!(parse_info_id(line), None);
    }

    // ---- v2 (.osa2) encoder ----

    fn chr1_map() -> HashMap<String, u16> {
        let mut m = HashMap::new();
        m.insert("chr1".to_string(), 0u16);
        m
    }

    #[test]
    fn test_osa2_fields_order_matches_value_layout() {
        // The iterator indexes `fields[0..4]` for the global stats and
        // `fields[4 + pi]` per population, so this ordering is load-bearing.
        let fields = gnomad_osa2_fields();
        assert_eq!(
            fields.len(),
            4 + POPULATIONS.len() + extended_fields().len()
        );
        assert_eq!(fields[0].alias, "allAf");
        assert_eq!(fields[1].alias, "allAn");
        assert_eq!(fields[2].alias, "allAc");
        assert_eq!(fields[3].alias, "allHc");
        for (pi, pop) in POPULATIONS.iter().enumerate() {
            assert_eq!(fields[4 + pi].alias, format!("{pop}Af"));
        }
    }

    #[test]
    fn test_iter_gnomad_osa2_encodes_values() {
        let vcf = "\
##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total allele number\">
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10001\t.\tA\tG\t.\tPASS\tAF=0.001;AN=150000;AC=150;nhomalt=2;AF_afr=0.002;AF_nfe=0.0005
chr1\t20000\t.\tC\tT,A\t.\tPASS\tAF=0.01,0.005;AN=140000;AC=1400,700;nhomalt=10,3;AF_eas=0.02,0.01
";
        let map = chr1_map();
        let recs: Vec<Osa2Record> = iter_gnomad_osa2(vcf.as_bytes(), &map)
            .collect::<Result<_>>()
            .unwrap();
        assert_eq!(recs.len(), 3); // 1 SNV + 2 from the multi-allelic site

        let fields = gnomad_osa2_fields();
        // First record: AF=0.001 -> 0.001 * 2_000_000 = 2000.
        assert_eq!(recs[0].position, 10001);
        assert_eq!(recs[0].values[0], 2000);
        assert_eq!(recs[0].values[1], 150000); // AN
        assert_eq!(recs[0].values[2], 150); // AC
        assert_eq!(recs[0].values[3], 2); // nhomalt
                                          // afr AF present, sas AF missing.
        let afr_idx = 4 + POPULATIONS.iter().position(|p| *p == "afr").unwrap();
        let sas_idx = 4 + POPULATIONS.iter().position(|p| *p == "sas").unwrap();
        assert_eq!(recs[0].values[afr_idx], fields[afr_idx].encode_float(0.002));
        assert_eq!(recs[0].values[sas_idx], u32::MAX); // missing sentinel

        // Multi-allelic second alt picks the second per-allele values.
        assert_eq!(recs[2].position, 20000);
        assert_eq!(recs[2].alt_allele, b"A");
        assert_eq!(recs[2].values[2], 700); // AC second alt
    }

    #[test]
    fn test_iter_gnomad_osa2_handles_joint_release() {
        // v4.1 joint naming must be detected here too (regression parity with
        // the v1 parser).
        let vcf = "\
##fileformat=VCFv4.2
##INFO=<ID=AF_joint,Number=A,Type=Float,Description=\"Joint AF\">
##INFO=<ID=AN_joint,Number=1,Type=Integer,Description=\"Joint AN\">
##INFO=<ID=AC_joint,Number=A,Type=Integer,Description=\"Joint AC\">
##INFO=<ID=AF_joint_nfe,Number=A,Type=Float,Description=\"Joint AF NFE\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10001\t.\tA\tG\t.\tPASS\tAF_joint=0.001;AN_joint=150000;AC_joint=150;AF_joint_nfe=0.0005
";
        let map = chr1_map();
        let recs: Vec<Osa2Record> = iter_gnomad_osa2(vcf.as_bytes(), &map)
            .collect::<Result<_>>()
            .unwrap();
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].values[0], 2000); // AF_joint 0.001 encoded
        assert_eq!(recs[0].values[1], 150000); // AN_joint
        let nfe_idx = 4 + POPULATIONS.iter().position(|p| *p == "nfe").unwrap();
        assert_ne!(recs[0].values[nfe_idx], u32::MAX); // nfe populated from joint
    }

    // ---- extended QC / stratified columns ----

    /// A chrX non-PAR record with the full set of extended fields populated:
    /// failed VQSR, inside a segdup, hemizygous counts, and both FAFs.
    const CHRX_VCF: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"AN\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t500\t.\tA\tG\t.\tAS_VQSR;InbreedingCoeff\tAF=0.2;AN=1000;AC=200;nhomalt=20;segdup;lcr
chr1\t600\t.\tA\tG\t.\tPASS\tAF=0.2;AN=1000;AC=200;nhomalt=20;non_par;AC_XY=37;AN_XY=400;nhomalt_XY=5;faf95=1.7e-01;fafmax_faf95_max=2.4e-01
";

    #[test]
    fn test_extended_fields_match_extended_values() {
        // The v1 JSON builder and the v2 u32 encoder both walk these two lists
        // positionally. If they ever fall out of order, every extended column
        // in a v2 database silently holds another column's value.
        let fields = extended_fields();
        let values = extended_values(
            &HashMap::new(),
            "PASS",
            0,
            &FieldNames::standard(),
            ("chr1", 1),
        );
        assert_eq!(fields.len(), values.len());
        for (f, (alias, _)) in fields.iter().zip(values.iter()) {
            assert_eq!(&f.alias, alias, "extended schema and extraction diverged");
        }
        // And the offset the v2 encoder uses must land on the first of them.
        let all = gnomad_osa2_fields();
        assert_eq!(all[extended_offset()].alias, fields[0].alias);
        assert_eq!(all.len(), extended_offset() + fields.len());
    }

    #[test]
    fn test_v1_json_carries_filter_and_region_flags() {
        let map = chr1_map();
        let records = parse_gnomad_vcf(CHRX_VCF.as_bytes(), &map).unwrap();
        let v: serde_json::Value = serde_json::from_str(&records[0].json).unwrap();
        assert_eq!(v.get("filterVqsr").and_then(|x| x.as_bool()), Some(true));
        assert_eq!(
            v.get("filterInbreeding").and_then(|x| x.as_bool()),
            Some(true)
        );
        assert_eq!(v.get("segdup").and_then(|x| x.as_bool()), Some(true));
        assert_eq!(v.get("lcr").and_then(|x| x.as_bool()), Some(true));
        // Unset flags are omitted rather than written as false.
        assert!(v.get("filterAc0").is_none());
        assert!(v.get("nonPar").is_none());
    }

    #[test]
    fn test_v1_json_carries_xy_counts_and_faf() {
        let map = chr1_map();
        let records = parse_gnomad_vcf(CHRX_VCF.as_bytes(), &map).unwrap();
        let v: serde_json::Value = serde_json::from_str(&records[1].json).unwrap();
        assert_eq!(v.get("allAcXY").and_then(|x| x.as_i64()), Some(37));
        assert_eq!(v.get("allAnXY").and_then(|x| x.as_i64()), Some(400));
        assert_eq!(v.get("nonPar").and_then(|x| x.as_bool()), Some(true));
        let faf_max = v.get("faf95Max").and_then(|x| x.as_f64()).unwrap();
        assert!((faf_max - 0.24).abs() < 1e-6, "faf95Max was {faf_max}");
    }

    #[test]
    fn test_osa2_encodes_extended_columns() {
        let map = chr1_map();
        let recs: Vec<Osa2Record> = iter_gnomad_osa2(CHRX_VCF.as_bytes(), &map)
            .collect::<Result<_>>()
            .unwrap();
        let fields = gnomad_osa2_fields();
        let idx = |alias: &str| fields.iter().position(|f| f.alias == alias).unwrap();

        // Flags are 0/1, never the u32::MAX missing sentinel, so an unset flag
        // decodes as `false` rather than `null`.
        assert_eq!(recs[0].values[idx("filterVqsr")], 1);
        assert_eq!(recs[0].values[idx("filterAc0")], 0);
        assert_eq!(recs[0].values[idx("segdup")], 1);

        // Absent integers keep the missing sentinel so they decode as null.
        assert_eq!(recs[0].values[idx("allAcXY")], u32::MAX);

        assert_eq!(recs[1].values[idx("allAcXY")], 37);
        assert_eq!(recs[1].values[idx("allAnXY")], 400);
        assert_eq!(recs[1].values[idx("nonPar")], 1);
        assert_eq!(
            recs[1].values[idx("faf95Max")],
            fields[idx("faf95Max")].encode_float(0.24)
        );
    }

    // ---- the joint release ----
    //
    // Every INFO key below is copied from the real v4.1 joint header
    // (`gnomad.joint.v4.1.sites.chr21.vcf.bgz`), which is the only thing that
    // settles these names: a fixture written to match the parser would pass
    // whatever the parser did.

    /// A joint-release record, with the extended keys spelled as that release
    /// spells them. Note `AC_joint_XY` (not `AC_XY`), `faf95_joint` (not
    /// `faf95`), and `fafmax_faf95_max_gen_anc_joint` - the flavor goes after
    /// the `_gen_anc` tail, but before the `XY` stratifier.
    const JOINT_EXT_VCF: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=AF_joint,Number=A,Type=Float,Description=\"Joint AF\">
##INFO=<ID=AN_joint,Number=1,Type=Integer,Description=\"Joint AN\">
##INFO=<ID=AC_joint,Number=A,Type=Integer,Description=\"Joint AC\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10001\t.\tA\tG\t.\tEXOMES_FILTERED\tAF_joint=0.2;AN_joint=1000;AC_joint=200;nhomalt_joint=20;AC_joint_XY=37;AN_joint_XY=400;faf95_joint=0.18;fafmax_faf95_max_joint=0.24;exomes_filters=AC0,AS_VQSR
";

    #[test]
    fn test_joint_release_resolves_the_extended_columns() {
        // Every one of these read as absent before the release flavor was
        // applied to the extended keys, because the joint release qualifies
        // them and the lookup used the standard-release spelling.
        let records = parse_gnomad_vcf(JOINT_EXT_VCF.as_bytes(), &chr1_map()).unwrap();
        let v: serde_json::Value = serde_json::from_str(&records[0].json).unwrap();

        assert_eq!(v.get("allAcXY").and_then(|x| x.as_i64()), Some(37));
        assert_eq!(v.get("allAnXY").and_then(|x| x.as_i64()), Some(400));
        let faf95 = v.get("faf95").and_then(|x| x.as_f64()).unwrap();
        assert!((faf95 - 0.18).abs() < 1e-6, "faf95 was {faf95}");
        let faf_max = v.get("faf95Max").and_then(|x| x.as_f64()).unwrap();
        assert!((faf_max - 0.24).abs() < 1e-6, "faf95Max was {faf_max}");
    }

    #[test]
    fn test_ext_key_qualifies_the_statistic_not_the_stratifier() {
        let joint = FieldNames::joint();
        // The flavor lands at the end of the key ...
        assert_eq!(joint.ext_key("faf95"), "faf95_joint");
        assert_eq!(joint.ext_key("fafmax_faf95_max"), "fafmax_faf95_max_joint");
        // ... including after `_gen_anc`, which names part of the statistic
        // rather than a subset of samples.
        assert_eq!(
            joint.ext_key("fafmax_faf95_max_gen_anc"),
            "fafmax_faf95_max_gen_anc_joint"
        );
        // ... but inside a sample stratifier, which stays outermost.
        assert_eq!(joint.ext_key("AC_XY"), "AC_joint_XY");
        assert_eq!(joint.ext_key("AN_XY"), "AN_joint_XY");

        // Identity on the standard release.
        let standard = FieldNames::standard();
        for key in ["faf95", "fafmax_faf95_max", "AC_XY", "AN_XY"] {
            assert_eq!(standard.ext_key(key), key);
        }
    }

    #[test]
    fn test_ext_key_does_not_allocate_on_the_standard_release() {
        // Structural rather than a timing or allocation-count assertion,
        // because the property is structural: the caller already holds the key
        // as a `&'static str` from a descriptor table and wants it only to
        // index `info_map`. `extended_values` resolves four of them
        // (`XY_ALLELE_INTS` + `XY_SITE_INTS` + `FAF_FLOATS`) for every allele
        // of every record, so on the standard release - the one the
        // genome-scale exomes and genomes databases are built from - an owned
        // return heap-copies four static strings per allele to look each one up
        // and drop it.
        let standard = FieldNames::standard();
        for (key, _, _) in XY_ALLELE_INTS.iter().chain(XY_SITE_INTS).chain(FAF_FLOATS) {
            assert!(
                matches!(standard.ext_key(key), Cow::Borrowed(_)),
                "{key} was resolved into an owned String on the standard release"
            );
        }

        // The joint release has to allocate: no static string spells its keys.
        assert!(matches!(
            FieldNames::joint().ext_key("AC_XY"),
            Cow::Owned(_)
        ));
    }

    #[test]
    fn test_joint_filter_names_are_read_from_info_not_the_column() {
        // The joint FILTER column says which side of the merge failed, never
        // which filter fired. Reading it alone reported no filter at all for
        // 2,956 of the 3,339 chr21 records in the v4.1 joint release - every
        // one of them indistinguishable from a clean PASS.
        let records = parse_gnomad_vcf(JOINT_EXT_VCF.as_bytes(), &chr1_map()).unwrap();
        let v: serde_json::Value = serde_json::from_str(&records[0].json).unwrap();
        assert_eq!(v.get("filterAc0").and_then(|x| x.as_bool()), Some(true));
        assert_eq!(v.get("filterVqsr").and_then(|x| x.as_bool()), Some(true));
        // Unset flags are omitted from the v1 JSON entirely.
        assert!(v.get("filterInbreeding").is_none());
    }

    #[test]
    fn test_filter_fired_reads_either_callset_and_splits_on_commas() {
        let mut info = HashMap::new();
        info.insert("exomes_filters".to_string(), "AC0,AS_VQSR".to_string());
        info.insert("genomes_filters".to_string(), "InbreedingCoeff".to_string());

        // A name from either callset counts, and the lists are comma-separated
        // (`Number=.`), not semicolon-separated like the FILTER column.
        for name in ["AC0", "AS_VQSR", "InbreedingCoeff"] {
            assert!(
                filter_fired(&info, "EXOMES_FILTERED", name),
                "{name} not reported"
            );
        }
        // A partial entry must not match: `AC0` is present, `AC` is not.
        assert!(!filter_fired(&info, "PASS", "AC"));

        // A merge verdict on its own reports no filter. The verdict says which
        // side failed, not what failed, so with the per-callset lists absent
        // there is nothing to report - and nothing may be invented.
        let verdict_only = HashMap::new();
        for verdict in ["EXOMES_FILTERED", "GENOMES_FILTERED", "BOTH_FILTERED"] {
            for (name, _, _) in FILTER_FLAGS {
                assert!(
                    !filter_fired(&verdict_only, verdict, name),
                    "{name} invented from {verdict}"
                );
            }
        }

        // With no joint keys present, only the column decides - the standard
        // release is untouched.
        let empty = HashMap::new();
        assert!(filter_fired(&empty, "AC0;AS_VQSR", "AC0"));
        assert!(!filter_fired(&empty, "PASS", "AC0"));
    }

    #[test]
    fn test_osa2_joint_extended_columns_match_the_v1_json() {
        // Both encoders walk the same extraction, so a fix that reached only
        // one of them would disappear when the build format changed.
        let recs: Vec<Osa2Record> = iter_gnomad_osa2(JOINT_EXT_VCF.as_bytes(), &chr1_map())
            .collect::<Result<_>>()
            .unwrap();
        let fields = gnomad_osa2_fields();
        let idx = |alias: &str| fields.iter().position(|f| f.alias == alias).unwrap();

        assert_eq!(recs[0].values[idx("allAcXY")], 37);
        assert_eq!(recs[0].values[idx("allAnXY")], 400);
        assert_eq!(
            recs[0].values[idx("faf95Max")],
            fields[idx("faf95Max")].encode_float(0.24)
        );
        assert_eq!(recs[0].values[idx("filterAc0")], 1);
        assert_eq!(recs[0].values[idx("filterVqsr")], 1);
        assert_eq!(recs[0].values[idx("filterInbreeding")], 0);
    }

    #[test]
    fn test_extended_field_descriptors_keep_the_standard_release_names() {
        // The release flavor is resolved at read time only. If it leaked into
        // the descriptor, the `.osa2` schema would depend on which release
        // built it, and two databases of the same source would not be
        // comparable.
        let fields = extended_fields();
        let by_alias = |alias: &str| fields.iter().find(|f| f.alias == alias).unwrap();
        assert_eq!(by_alias("allAcXY").field, "AC_XY");
        assert_eq!(by_alias("allAnXY").field, "AN_XY");
        assert_eq!(by_alias("faf95Max").field, "fafmax_faf95_max");
    }

    #[test]
    fn test_filter_has_matches_whole_entries_only() {
        // A substring match would make "AS_VQSR" also match a hypothetical
        // "AS_VQSR_2", and "PASS" must never look like a failed filter.
        assert!(filter_has("AC0;AS_VQSR", "AC0"));
        assert!(filter_has("AC0;AS_VQSR", "AS_VQSR"));
        assert!(!filter_has("AC0;AS_VQSR", "InbreedingCoeff"));
        assert!(!filter_has("PASS", "AC0"));
        assert!(!filter_has(".", "AC0"));
        assert!(!filter_has("AS_VQSR_2", "AS_VQSR"));
    }

    #[test]
    fn test_parse_info_records_bare_flags_without_disturbing_valued_keys() {
        let info = parse_info("AF=0.1;segdup;AN=100;.;lcr");
        assert_eq!(info.get("AF").map(|s| s.as_str()), Some("0.1"));
        assert_eq!(info.get("AN").map(|s| s.as_str()), Some("100"));
        assert!(info.contains_key("segdup"));
        assert!(info.contains_key("lcr"));
        assert!(!info.contains_key("non_par"));
        // The "." placeholder is not a flag.
        assert!(!info.contains_key("."));
    }

    #[test]
    fn test_iter_gnomad_osa2_skips_unknown_contigs() {
        let vcf = "\
##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr2\t100\t.\tA\tG\t.\tPASS\tAF=0.5
chr1\t200\t.\tA\tG\t.\tPASS\tAF=0.5
";
        let map = chr1_map(); // only chr1 is valid
        let recs: Vec<Osa2Record> = iter_gnomad_osa2(vcf.as_bytes(), &map)
            .collect::<Result<_>>()
            .unwrap();
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].chrom, "chr1");
        assert_eq!(recs[0].position, 200);
    }

    // ── The region flags a release does not declare ──

    #[test]
    fn test_a_vcf_without_region_flags_is_warned_about() {
        let ids = |names: &[&str]| {
            names
                .iter()
                .map(|s| s.to_string())
                .collect::<HashSet<String>>()
        };
        let both = region_flags_warning(&ids(&["AF_joint", "AN_joint"])).unwrap();
        assert!(both.contains("`lcr` or `segdup`"), "{both}");
        assert!(
            both.contains("gnomad_region_flags_block_frequency"),
            "{both}"
        );
        let one = region_flags_warning(&ids(&["AF", "lcr"])).unwrap();
        assert!(one.contains("`segdup`") && !one.contains("`lcr`"), "{one}");
        assert!(region_flags_warning(&ids(&["AF", "lcr", "segdup"])).is_none());
    }

    // ── Non-PAR status of a release that does not declare it ──

    /// The positions the GRCh38 PAR definition is checked at, each read from
    /// gnomAD's own `non_par` flag in the v4.1 genomes release.
    #[test]
    fn test_non_par_follows_the_grch38_pseudoautosomal_regions() {
        for (chrom, pos, expected) in [
            // chrX PAR1 is 10,001-2,781,479: off at its last base, on at the next.
            ("chrX", 10_003, false),
            ("chrX", 2_781_479, false),
            ("chrX", 2_781_480, true),
            // chrX PAR2 is 155,701,383-156,030,895: flagged up to 155,701,228 and
            // not from 155,701,918, and not at the end of the chromosome.
            ("chrX", 155_701_228, true),
            ("chrX", 155_701_918, false),
            ("chrX", 156_030_805, false),
            // chrY: flagged from 2,781,489 and through 56,887,900.
            ("chrY", 2_781_489, true),
            ("chrY", 56_887_900, true),
            ("chrY", 57_000_000, false),
            // Not a sex chromosome.
            ("chr1", 5_000_000, false),
            ("chr22", 20_000_000, false),
        ] {
            assert_eq!(is_non_par_grch38(chrom, pos), expected, "{chrom}:{pos}");
        }
    }

    const JOINT_CHRX_VCF: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=AF_joint,Number=A,Type=Float,Description=\"Joint AF\">
##INFO=<ID=AN_joint,Number=1,Type=Integer,Description=\"Joint AN\">
##INFO=<ID=AC_joint,Number=A,Type=Integer,Description=\"Joint AC\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chrX\t2781479\t.\tA\tG\t.\tPASS\tAF_joint=0.001;AN_joint=1000;AC_joint=1;nhomalt_joint=0;AC_joint_XY=1;AN_joint_XY=400
chrX\t2781480\t.\tA\tG\t.\tPASS\tAF_joint=0.001;AN_joint=1000;AC_joint=1;nhomalt_joint=0;AC_joint_XY=1;AN_joint_XY=400
chr1\t10001\t.\tA\tG\t.\tPASS\tAF_joint=0.001;AN_joint=1000;AC_joint=1;nhomalt_joint=0;AC_joint_XY=1;AN_joint_XY=400
";

    fn chrx_and_chr1_map() -> HashMap<String, u16> {
        HashMap::from([("chrX".to_string(), 0u16), ("chr1".to_string(), 1u16)])
    }

    /// The joint release has no `non_par` flag, so before the status was derived
    /// every sex-chromosome record of a database built from it read as inside a
    /// PAR, `AC_XY` was never taken as a count of hemizygotes, and BS2 on an
    /// X-linked gene saw none.
    #[test]
    fn test_joint_release_derives_non_par_in_the_json_builder() {
        let records = parse_gnomad_vcf(JOINT_CHRX_VCF.as_bytes(), &chrx_and_chr1_map()).unwrap();
        let flag = |i: usize| {
            serde_json::from_str::<serde_json::Value>(&records[i].json)
                .unwrap()
                .get("nonPar")
                .and_then(|v| v.as_bool())
        };
        assert_eq!(flag(0), None, "the last base of PAR1");
        assert_eq!(flag(1), Some(true), "the first base after PAR1");
        assert_eq!(flag(2), None, "an autosome");
    }

    #[test]
    fn test_joint_release_derives_non_par_in_the_v2_encoder() {
        let map = chrx_and_chr1_map();
        let recs: Vec<Osa2Record> = iter_gnomad_osa2(JOINT_CHRX_VCF.as_bytes(), &map)
            .collect::<Result<_>>()
            .unwrap();
        let fields = gnomad_osa2_fields();
        let col = fields.iter().position(|f| f.alias == "nonPar").unwrap();
        let set = |i: usize| recs[i].values[col] != 0;
        assert!(!set(0));
        assert!(set(1));
        assert!(!set(2));
    }

    /// A release that declares `non_par` is read from the flag, not derived: the
    /// flag is gnomAD's own, and the derivation is only for the release without.
    #[test]
    fn test_a_release_that_declares_non_par_is_read_from_its_flag() {
        let vcf = "\
##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"AN\">
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"AC\">
##INFO=<ID=non_par,Number=0,Type=Flag,Description=\"outside PAR\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chrX\t2781480\t.\tA\tG\t.\tPASS\tAF=0.001;AN=1000;AC=1;nhomalt=0
chrX\t3000000\t.\tA\tG\t.\tPASS\tAF=0.001;AN=1000;AC=1;nhomalt=0;non_par
";
        let records = parse_gnomad_vcf(vcf.as_bytes(), &chrx_and_chr1_map()).unwrap();
        let flag = |i: usize| {
            serde_json::from_str::<serde_json::Value>(&records[i].json)
                .unwrap()
                .get("nonPar")
                .and_then(|v| v.as_bool())
        };
        // Position 2,781,480 is non-PAR by coordinates; this release did not say
        // so, and its record is taken at its word.
        assert_eq!(flag(0), None);
        assert_eq!(flag(1), Some(true));
    }

    // ---- --extra-info ----

    const EXTRA_INFO_VCF: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">
##INFO=<ID=AC_nfe,Number=A,Type=Integer,Description=\"Alternate allele count, nfe\">
##INFO=<ID=nhomalt_nfe,Number=A,Type=Integer,Description=\"Homozygote count, nfe\">
##INFO=<ID=fafmax_faf99_max,Number=A,Type=Float,Description=\"Max FAF, 99% CI\">
##INFO=<ID=fafmax_faf95_max_gen_anc,Number=A,Type=String,Description=\"Group of the max FAF\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10001\t.\tA\tG\t.\tPASS\tAF=0.001;AN=150000;AC=150;AC_nfe=30;nhomalt_nfe=1;fafmax_faf99_max=0.0003;fafmax_faf95_max_gen_anc=nfe
chr1\t10002\t.\tC\tT\t.\tPASS\tAF=0.002;AN=150000;AC=300;AC_nfe=2;fafmax_faf95_max_gen_anc=afr
";

    fn extra_info_for(vcf: &str, entries: &[&str]) -> Rc<ExtraInfo> {
        let header = crate::extra_info::read_header_lines(vcf.as_bytes()).unwrap();
        let entries: Vec<String> = entries.iter().map(|s| s.to_string()).collect();
        Rc::new(ExtraInfo::resolve(&entries, &header, &gnomad_json_keys()).unwrap())
    }

    const EXTRA_ENTRIES: &[&str] = &[
        "AC_nfe=nfeAc",
        "nhomalt_nfe=nfeHc",
        "fafmax_faf99_max:af=faf99Max",
        "fafmax_faf95_max_gen_anc=faf95MaxGenAnc",
    ];

    #[test]
    fn test_v1_json_carries_the_extra_info_columns() {
        let extra = extra_info_for(EXTRA_INFO_VCF, EXTRA_ENTRIES);
        let records: Vec<AnnotationRecord> =
            iter_gnomad_vcf(EXTRA_INFO_VCF.as_bytes(), &chr1_map())
                .with_extra_info(extra)
                .collect::<Result<_>>()
                .unwrap();
        let v: serde_json::Value = serde_json::from_str(&records[0].json).unwrap();
        assert_eq!(v["nfeAc"], 30);
        assert_eq!(v["nfeHc"], 1);
        assert!((v["faf99Max"].as_f64().unwrap() - 0.0003).abs() < 1e-12);
        assert_eq!(v["faf95MaxGenAnc"], "nfe");
        // The built-in columns are untouched.
        assert!((v["allAf"].as_f64().unwrap() - 0.001).abs() < 1e-12);

        let second: serde_json::Value = serde_json::from_str(&records[1].json).unwrap();
        assert!(second.get("nfeHc").is_none());
        assert!(second.get("faf99Max").is_none());
        assert_eq!(second["faf95MaxGenAnc"], "afr");
    }

    #[test]
    fn test_osa2_appends_the_extra_info_columns_after_the_built_in_ones() {
        let extra = extra_info_for(EXTRA_INFO_VCF, EXTRA_ENTRIES);
        let builtin = gnomad_osa2_fields();
        let extra_fields = extra.fields();
        let recs: Vec<Osa2Record> = iter_gnomad_osa2(EXTRA_INFO_VCF.as_bytes(), &chr1_map())
            .with_extra_info(Rc::clone(&extra))
            .collect::<Result<_>>()
            .unwrap();
        assert_eq!(recs[0].values.len(), builtin.len() + extra_fields.len());

        let at = builtin.len();
        assert_eq!(recs[0].values[at], 30);
        assert_eq!(recs[0].values[at + 1], 1);
        assert!((extra_fields[2].decode_float(recs[0].values[at + 2]) - 0.0003).abs() < 1e-6);
        assert_eq!(recs[0].values[at + 3], 0);
        assert_eq!(recs[1].values[at + 1], u32::MAX);
        assert_eq!(recs[1].values[at + 3], 1);
        assert_eq!(
            extra.string_tables(at),
            vec![(at + 3, vec!["nfe".to_string(), "afr".to_string()])]
        );
    }

    #[test]
    fn test_without_extra_info_the_records_are_unchanged() {
        let plain: Vec<Osa2Record> = iter_gnomad_osa2(EXTRA_INFO_VCF.as_bytes(), &chr1_map())
            .collect::<Result<_>>()
            .unwrap();
        assert_eq!(plain[0].values.len(), gnomad_osa2_fields().len());
        let v1: Vec<AnnotationRecord> = iter_gnomad_vcf(EXTRA_INFO_VCF.as_bytes(), &chr1_map())
            .collect::<Result<_>>()
            .unwrap();
        assert!(!v1[0].json.contains("AC_nfe"));
        assert!(!v1[0].json.contains("nfeAc"));
    }
}
