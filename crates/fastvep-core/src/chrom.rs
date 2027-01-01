//! Chromosome name aliasing and synonym resolution.
//!
//! Genome resources disagree about how to name contigs: Ensembl uses bare
//! names (`1`, `X`, `MT`), UCSC prefixes `chr` (`chr1`, `chrX`, `chrM`), and
//! NCBI RefSeq uses accessions (`NC_000001.11`). The first two differ by a
//! mechanical rule and are handled by [`chrom_aliases`], and so are the
//! unplaced, unlocalised and alternate contigs, which UCSC names by their
//! accession and the chromosome they are on (`chr16_KI270728v1_random`) and Ensembl by
//! the accession alone (`KI270728.1`): [`ucsc_contig_accession`]. The RefSeq accessions
//! have no algorithmic relationship to the others and can only be reconciled
//! with a mapping table — a VEP-style `chr_synonyms.txt`, parsed by
//! [`ChromSynonyms`].
//!
//! Which spelling a source uses is the source's, so every lookup has to work in both
//! directions: a query in UCSC names against Ensembl's, and the other way. A list of
//! the aliases of a query ([`chrom_aliases`]) answers the first; the second needs the names the
//! source holds, which is what [`chrom_alias_map`] and [`resolve_contig`] are for.

use std::collections::HashMap;
use std::sync::OnceLock;

/// Equivalent on-disk names for a chromosome, derived by mechanical rules.
///
/// Different upstream sources (and different user VCFs) mix `chr*` and bare
/// styles, and historically the SA writer canonicalized to the bare form
/// (`"1"`, `"X"`, `"MT"`) while modern inputs use `chr*`. This returns the
/// query name first, then all known aliases — so the reader can satisfy a
/// `chr1` query against an index built with `1`, or vice versa, without
/// requiring users to rebuild databases. See issue #37.
///
/// The returned `Vec` is small (at most five entries: the mitochondrion's four names and the
/// query) so caller-side iteration is
/// cheap. The first element is always the input name unchanged.
pub fn chrom_aliases(chrom: &str) -> Vec<String> {
    let mut out = Vec::with_capacity(3);
    out.push(chrom.to_string());

    // An empty input is most likely a programming error upstream — return
    // it unchanged so the caller still sees a single (empty) "alias" and
    // can surface a meaningful miss, rather than synthesizing a bogus
    // `"chr"` lookup.
    if chrom.is_empty() {
        return out;
    }

    // chr1 <-> 1
    if let Some(stripped) = chrom.strip_prefix("chr") {
        if !stripped.is_empty() && stripped != chrom {
            out.push(stripped.to_string());
        }
    } else {
        out.push(format!("chr{}", chrom));
    }

    // chr16_KI270728v1_random <-> KI270728.1 (issue #198)
    if let Some(accession) = ucsc_contig_accession(chrom) {
        out.push(accession);
    }

    // Mitochondrial special case: chrM / M / MT / chrMT all refer to the
    // same contig but UCSC uses chrM, NCBI uses MT.
    let mito_set = ["chrM", "M", "MT", "chrMT"];
    if mito_set.contains(&chrom) {
        for alt in mito_set {
            if alt != chrom && !out.iter().any(|n| n == alt) {
                out.push(alt.to_string());
            }
        }
    }

    out
}

/// The accession a UCSC name of an unplaced, unlocalised or alternate contig spells, in the form
/// Ensembl names the contig by: the accession and its version, and nothing of the chromosome the
/// contig is placed on or of what kind of contig it is.
///
/// UCSC writes `chr<parent>_<accession>v<version>` and one of `_random` (unlocalised), `_alt`,
/// `_decoy` or `_fix`, or nothing for an unplaced contig, whose parent is `Un`; Ensembl's GFF3 and
/// FASTA call the same contig `<accession>.<version>`:
///
/// | UCSC | Ensembl |
/// |---|---|
/// | `chr16_KI270728v1_random` | `KI270728.1` |
/// | `chrUn_KI270742v1` | `KI270742.1` |
/// | `chr1_KI270762v1_alt` | `KI270762.1` |
/// | `chrUn_JTFH01000001v1_decoy` | `JTFH01000001.1` |
///
/// The rule goes one way: the accession does not say which chromosome a contig is on, so it cannot
/// be turned back into a UCSC name. [`resolve_contig`] finds the pair from the names a source holds.
///
/// Checked against UCSC's own tables of names (`<assembly>.chromAlias.txt`, whose columns after the
/// name are its aliases, among them the INSDC accession; `tests/ucsc_contigs.rs` holds them and the
/// counts). For GRCh38 (454 contigs) the 429 that carry an accession (261 `_alt`, 42 `_random` and 126
/// unplaced) all have what this returns among their aliases, and the 25 that do not (`chr1` to
/// `chrM`) have no accession in the name and return `None`; the patch release hg38.p14 adds `_fix`
/// contigs, and all 686 of its contigs that carry an accession agree. The same holds for mouse
/// GRCm39 (39 of 39), zebrafish danRer11 (1,897 of 1,897), fly dm6 (1,862 of 1,862) and rat rn6
/// (929 of 930: for `chrUn_AABR07022993v1` UCSC's table lists `AABR07023006.1`). `_decoy` is in
/// none of them: it is the shape of the names the issue reports for the analysis set
/// (`chrUn_JTFH01000001v1_decoy`), whose accession is the one in the name.
///
/// It is silent for an assembly whose scaffolds UCSC names by a RefSeq accession
/// (`chrUn_NW_020190115v1` of cow, chimp, rhesus, pig, chicken: the accession has an underscore in
/// it), and for the spellings that carry no version (mm10's `chr1_GL456210_random`, hg19's
/// `chrUn_gl000211`), where it would have to guess. The 8 haplotype contigs of hg19
/// (`chr6_cox_hap2`) have no accession in the name either, and a name that is not of this shape
/// returns `None`.
pub fn ucsc_contig_accession(name: &str) -> Option<String> {
    let rest = name.strip_prefix("chr")?;
    let (parent, tail) = rest.split_once('_')?;
    if parent.is_empty() {
        return None;
    }
    let tail = ["_random", "_alt", "_decoy", "_fix"]
        .iter()
        .find_map(|kind| tail.strip_suffix(kind))
        .unwrap_or(tail);
    let (accession, version) = tail.rsplit_once('v')?;
    // Capital letters and then digits (`KI270728`, `GL000195`, `JTFH01000001`), and a version.
    let letters = accession
        .bytes()
        .take_while(|b| b.is_ascii_uppercase())
        .count();
    let digits_only = accession[letters..].bytes().all(|b| b.is_ascii_digit());
    if letters == 0
        || letters == accession.len()
        || !digits_only
        || version.is_empty()
        || !version.bytes().all(|b| b.is_ascii_digit())
    {
        return None;
    }
    Some(format!("{accession}.{version}"))
}

/// Whether two names spell one contig under the mechanical rules of [`chrom_aliases`]: the same name,
/// the same with or without `chr`, two of the mitochondrial spellings, or a UCSC name of an unplaced
/// or alternate contig and the accession it is the other spelling of ([`ucsc_contig_accession`]).
///
/// For names that both come from the user's own files (the contig of a record and the one of its
/// mate), where nothing has to be allocated to ask. A name in an annotation source is not compared
/// this way: whether it is the contig of a record is what its provider answers
/// (`TranscriptProvider::get_transcripts`), which also reads a synonyms file.
pub fn same_contig(a: &str, b: &str) -> bool {
    fn bare(name: &str) -> &str {
        name.strip_prefix("chr")
            .filter(|s| !s.is_empty())
            .unwrap_or(name)
    }
    fn is_mito(name: &str) -> bool {
        matches!(name, "M" | "MT")
    }
    let (bare_a, bare_b) = (bare(a), bare(b));
    if bare_a == bare_b || (is_mito(bare_a) && is_mito(bare_b)) {
        return true;
    }
    // A UCSC name against the accession, or against another UCSC name that has the same one.
    let (accession_a, accession_b) = (ucsc_contig_accession(a), ucsc_contig_accession(b));
    accession_a
        .as_deref()
        .is_some_and(|x| x == bare_b || Some(x) == accession_b.as_deref())
        || accession_b.as_deref().is_some_and(|x| x == bare_a)
}

/// The name a source holds for the contig that `query` spells, from the map that
/// [`chrom_alias_map`] (or [`ChromSynonyms::alias_map`]) made of the names the source holds.
pub fn resolve_contig<'a>(map: &'a HashMap<String, String>, query: &str) -> Option<&'a str> {
    by_contig(map, query).map(String::as_str)
}

/// What is kept for the contig that `query` spells, in a map whose keys are those of
/// [`chrom_alias_map`].
///
/// The map is made of the aliases of every name in the source, so a query in the source's own
/// spelling or in any alias of it is one probe. A query that is the other spelling of an
/// accession-named contig (`chr16_KI270728v1_random` against a source that holds `KI270728.1`) is
/// not an alias of anything the source holds, because the accession cannot be turned back into a
/// UCSC name, so a miss is probed once more by the accession the query spells. That costs an
/// allocation only for a name of an unplaced or alternate contig.
pub fn by_contig<'a, V>(map: &'a HashMap<String, V>, query: &str) -> Option<&'a V> {
    map.get(query)
        .or_else(|| map.get(&ucsc_contig_accession(query)?))
}

/// [`resolve_contig`] over the names a source holds, with the map of their spellings made when the
/// first name that is not exactly one of them is asked for, and not when the source is opened.
///
/// A source is almost always asked in its own names, so most runs would never use the map, and a
/// draft assembly of a hundred thousand scaffolds would still pay for building it. The names are
/// sorted before the map is made, so that a spelling two of them share (which a well-formed source
/// does not have) resolves to the same one on every run.
#[derive(Debug, Default)]
pub struct LazyContigMap(OnceLock<HashMap<String, String>>);

impl LazyContigMap {
    pub fn new() -> Self {
        Self::default()
    }

    /// The name the source holds for the contig that `query` spells. `names` lists the contigs of
    /// the source, and is called once, by the first query that needs it.
    pub fn resolve<'a, N: AsRef<str>>(
        &'a self,
        names: impl FnOnce() -> Vec<N>,
        query: &str,
    ) -> Option<&'a str> {
        let map = self.0.get_or_init(|| {
            let mut names = names();
            names.sort_unstable_by(|a, b| a.as_ref().cmp(b.as_ref()));
            chrom_alias_map(names)
        });
        resolve_contig(map, query)
    }
}

/// Invert [`chrom_aliases`] over a known set of contig names: every accepted
/// spelling mapped to the canonical name actually present in `canonical`.
///
/// [`chrom_aliases`] is the right shape for a one-off resolution but the wrong
/// shape for a hot loop - it allocates a `Vec` of two or three `String`s per
/// call, and every SA reader used to call it once per queried variant per
/// source. Building this map once, when a database is opened, turns the
/// per-query cost into a single hash lookup that borrows the canonical name and
/// allocates nothing.
///
/// Identity wins on collision: if `canonical` contains both `chr1` and `1`
/// (which no well-formed database does, but a hand-assembled one might), each
/// maps to itself rather than aliasing onto the other. Beyond that, the first
/// canonical name to claim an alias keeps it, so the result is deterministic
/// only if `canonical` is iterated deterministically - pass a sorted or
/// insertion-ordered sequence when that matters.
pub fn chrom_alias_map<I, S>(canonical: I) -> HashMap<String, String>
where
    I: IntoIterator<Item = S>,
    S: AsRef<str>,
{
    let names: Vec<String> = canonical
        .into_iter()
        .map(|s| s.as_ref().to_string())
        .collect();
    let mut map: HashMap<String, String> = HashMap::with_capacity(names.len() * 3);
    // Identities first so a real contig name can never be shadowed by another
    // contig's alias.
    for name in &names {
        map.insert(name.clone(), name.clone());
    }
    for name in &names {
        for alias in chrom_aliases(name) {
            map.entry(alias).or_insert_with(|| name.clone());
        }
    }
    map
}

/// [`chrom_alias_map`] for a source that knows its assembly: if that is a human one, each chromosome
/// answers to its RefSeq accession as well.
///
/// An accession is of one assembly (`NC_000001.11` is chromosome 1 of GRCh38, and `NC_000001.10` of
/// GRCh37), so a query in the names of the other assembly finds nothing, and not what the source has
/// at a position that means another place there.
pub fn chrom_alias_map_of<I, S>(canonical: I, assembly: &str) -> HashMap<String, String>
where
    I: IntoIterator<Item = S>,
    S: AsRef<str>,
{
    let mut map = chrom_alias_map(canonical);
    for (accession, chromosome) in refseq_primary_accessions(assembly).unwrap_or_default() {
        if let Some(name) = map.get(*chromosome).cloned() {
            map.entry(accession.to_string()).or_insert(name);
        }
    }
    map
}

/// Heuristic: does this name look like an NCBI RefSeq molecule accession
/// (`NC_000017.11`, `NW_…`, `NT_…`, `NG_…`)?
///
/// Used only to enrich error messages — when a contig like `NC_000017.11`
/// can't be found in a FASTA built with Ensembl bare names, the failure is
/// almost certainly a naming mismatch that `--synonyms` would fix, so we say
/// so. The pattern is `^N[CWTG]_\d+\.\d+$`; implemented by hand to avoid
/// pulling a regex dependency into the foundational crate.
pub fn looks_like_refseq_accession(name: &str) -> bool {
    let bytes = name.as_bytes();
    if bytes.len() < 6 {
        return false;
    }
    if bytes[0] != b'N' || !matches!(bytes[1], b'C' | b'W' | b'T' | b'G') || bytes[2] != b'_' {
        return false;
    }
    let rest = &name[3..];
    let Some((digits, version)) = rest.split_once('.') else {
        return false;
    };
    !digits.is_empty()
        && digits.bytes().all(|b| b.is_ascii_digit())
        && !version.is_empty()
        && version.bytes().all(|b| b.is_ascii_digit())
}

/// Canonical RefSeq molecule accessions for the primary chromosomes of a human
/// reference assembly, as `(accession, canonical_chr_name)` pairs.
///
/// NCBI resources — most notably the dbSNP VCF release (`GCF_000001405.*`) —
/// name contigs by these accessions (`NC_000001.11`) instead of `1`/`chr1`.
/// Unlike chr↔bare, the accession has no algorithmic relationship to the
/// chromosome number, so the mapping is an explicit table. The first 24 entries
/// are the autosomes + X/Y; the last is the mitochondrion (rCRS, shared by both
/// assemblies). Returns `None` for an assembly we don't have a table for.
///
/// Accepts the common spellings of each assembly (`GRCh38`, `hg38`, `38`,
/// `b38`, case-insensitively) and tolerates a patch-level suffix
/// (`GRCh38.p14`), so new NCBI patches keep resolving without a code change.
pub fn refseq_primary_accessions(
    assembly: &str,
) -> Option<&'static [(&'static str, &'static str)]> {
    let mut a = assembly.trim().to_ascii_lowercase();
    // Drop a patch-level suffix (`grch38.p14`, `grch38.p15`, …). The primary
    // chromosome accessions are stable across patches of a given major build,
    // so matching on the base name avoids enumerating every patch release.
    if let Some(idx) = a.find(".p") {
        a.truncate(idx);
    }
    match a.as_str() {
        "grch38" | "hg38" | "38" | "b38" => Some(GRCH38_REFSEQ),
        "grch37" | "hg19" | "37" | "b37" => Some(GRCH37_REFSEQ),
        _ => None,
    }
}

/// The human chromosome whose RefSeq accession this is, and the assembly that it is of: `chr1` and
/// `GRCh38` for `NC_000001.11`. (The mitochondrion has one accession, and is of GRCh38 here.)
pub fn chromosome_of_accession(name: &str) -> Option<(&'static str, &'static str)> {
    if !name.starts_with("NC_") {
        return None; // most names, for each variant
    }
    [("GRCh38", GRCH38_REFSEQ), ("GRCh37", GRCH37_REFSEQ)]
        .into_iter()
        .find_map(|(assembly, table)| {
            let (_, chromosome) = table.iter().find(|(accession, _)| *accession == name)?;
            Some((*chromosome, assembly))
        })
}

/// GRCh38 primary-assembly RefSeq accessions (`GCF_000001405.26`–`.40`).
const GRCH38_REFSEQ: &[(&str, &str)] = &[
    ("NC_000001.11", "chr1"),
    ("NC_000002.12", "chr2"),
    ("NC_000003.12", "chr3"),
    ("NC_000004.12", "chr4"),
    ("NC_000005.10", "chr5"),
    ("NC_000006.12", "chr6"),
    ("NC_000007.14", "chr7"),
    ("NC_000008.11", "chr8"),
    ("NC_000009.12", "chr9"),
    ("NC_000010.11", "chr10"),
    ("NC_000011.10", "chr11"),
    ("NC_000012.12", "chr12"),
    ("NC_000013.11", "chr13"),
    ("NC_000014.9", "chr14"),
    ("NC_000015.10", "chr15"),
    ("NC_000016.10", "chr16"),
    ("NC_000017.11", "chr17"),
    ("NC_000018.10", "chr18"),
    ("NC_000019.10", "chr19"),
    ("NC_000020.11", "chr20"),
    ("NC_000021.9", "chr21"),
    ("NC_000022.11", "chr22"),
    ("NC_000023.11", "chrX"),
    ("NC_000024.10", "chrY"),
    ("NC_012920.1", "chrM"),
];

/// GRCh37 primary-assembly RefSeq accessions (`GCF_000001405.13`–`.25`).
const GRCH37_REFSEQ: &[(&str, &str)] = &[
    ("NC_000001.10", "chr1"),
    ("NC_000002.11", "chr2"),
    ("NC_000003.11", "chr3"),
    ("NC_000004.11", "chr4"),
    ("NC_000005.9", "chr5"),
    ("NC_000006.11", "chr6"),
    ("NC_000007.13", "chr7"),
    ("NC_000008.10", "chr8"),
    ("NC_000009.11", "chr9"),
    ("NC_000010.10", "chr10"),
    ("NC_000011.9", "chr11"),
    ("NC_000012.11", "chr12"),
    ("NC_000013.10", "chr13"),
    ("NC_000014.8", "chr14"),
    ("NC_000015.9", "chr15"),
    ("NC_000016.9", "chr16"),
    ("NC_000017.10", "chr17"),
    ("NC_000018.9", "chr18"),
    ("NC_000019.9", "chr19"),
    ("NC_000020.10", "chr20"),
    ("NC_000021.8", "chr21"),
    ("NC_000022.10", "chr22"),
    ("NC_000023.10", "chrX"),
    ("NC_000024.9", "chrY"),
    ("NC_012920.1", "chrM"),
];

/// Bidirectional chromosome synonym table, loaded from a VEP-style
/// `chr_synonyms.txt`.
///
/// Each non-empty line of the file lists names that all refer to the same
/// contig, separated by whitespace/tabs (e.g. `1\tchr1\tNC_000001.11`). Every
/// name on a line maps to the full set of its line-mates, so a lookup from any
/// synonym yields all the others regardless of column order.
#[derive(Debug, Clone, Default)]
pub struct ChromSynonyms {
    /// name -> the other names sharing its line (the name itself excluded).
    map: HashMap<String, Vec<String>>,
}

impl ChromSynonyms {
    /// An empty table. Lookups still return the mechanical [`chrom_aliases`]
    /// fallbacks, so chr↔bare and mitochondrial forms resolve with zero
    /// configuration.
    pub fn new() -> Self {
        Self::default()
    }

    /// Parse a VEP `chr_synonyms.txt`. Lines are split on any whitespace;
    /// blank lines and single-token lines are ignored (nothing to map).
    pub fn parse(contents: &str) -> Self {
        let mut map: HashMap<String, Vec<String>> = HashMap::new();
        for line in contents.lines() {
            let names: Vec<&str> = line.split_whitespace().collect();
            if names.len() < 2 {
                continue;
            }
            for &name in &names {
                let entry = map.entry(name.to_string()).or_default();
                for &other in &names {
                    if other != name && !entry.iter().any(|n| n == other) {
                        entry.push(other.to_string());
                    }
                }
            }
        }
        Self { map }
    }

    /// True when no synonym lines were loaded.
    pub fn is_empty(&self) -> bool {
        self.map.is_empty()
    }

    /// All names equivalent to `query`, most-specific first: the query itself,
    /// then its file synonyms, then the mechanical [`chrom_aliases`]
    /// (chr↔bare, mito) of all of those. De-duplicated, query first.
    pub fn aliases(&self, query: &str) -> Vec<String> {
        let mut out: Vec<String> = Vec::new();
        let push = |name: String, out: &mut Vec<String>| {
            if !out.iter().any(|n| n == &name) {
                out.push(name);
            }
        };

        push(query.to_string(), &mut out);
        if let Some(syns) = self.map.get(query) {
            for s in syns {
                push(s.clone(), &mut out);
            }
        }
        // Fold in mechanical aliases for the query and each synonym so a
        // synonyms file that only lists `NC_000001.11 1` still satisfies a
        // `chr1` FASTA.
        for base in out.clone() {
            for alias in chrom_aliases(&base) {
                push(alias, &mut out);
            }
        }
        out
    }

    /// Invert [`ChromSynonyms::aliases`] over a known set of contig names, the
    /// way [`chrom_alias_map`] inverts [`chrom_aliases`]: every accepted
    /// spelling mapped to the canonical name actually present in `canonical`.
    ///
    /// Built once when a source is opened, so a lookup in a loop is one hash
    /// probe rather than a `Vec` of aliases per query.
    ///
    /// A spelling that is itself a canonical name always maps to itself, so a
    /// synonyms file cannot redirect a contig the caller really has onto
    /// another one. Beyond that the first canonical name to claim a spelling
    /// keeps it, so pass a sorted sequence when the result has to be
    /// reproducible.
    pub fn alias_map<I, S>(&self, canonical: I) -> HashMap<String, String>
    where
        I: IntoIterator<Item = S>,
        S: AsRef<str>,
    {
        let names: Vec<String> = canonical
            .into_iter()
            .map(|s| s.as_ref().to_string())
            .collect();
        let mut map: HashMap<String, String> = HashMap::with_capacity(names.len() * 4);
        for name in &names {
            map.insert(name.clone(), name.clone());
        }
        for name in &names {
            for alias in self.aliases(name) {
                map.entry(alias).or_insert_with(|| name.clone());
            }
        }
        map
    }
}

#[cfg(test)]
mod chrom_alias_tests {
    use super::{chrom_aliases, same_contig};

    #[test]
    fn chr_prefix_round_trips() {
        let aliases = chrom_aliases("chr1");
        assert!(aliases.iter().any(|n| n == "chr1"));
        assert!(aliases.iter().any(|n| n == "1"));
    }

    #[test]
    fn bare_form_round_trips() {
        let aliases = chrom_aliases("1");
        assert!(aliases.iter().any(|n| n == "1"));
        assert!(aliases.iter().any(|n| n == "chr1"));
    }

    #[test]
    fn mitochondrial_aliases_cover_all_four_forms() {
        for name in ["chrM", "M", "MT", "chrMT"] {
            let aliases = chrom_aliases(name);
            for form in ["chrM", "M", "MT", "chrMT"] {
                assert!(
                    aliases.iter().any(|n| n == form),
                    "{} should resolve {}",
                    name,
                    form
                );
            }
        }
    }

    #[test]
    fn unknown_contig_returns_just_self_and_chr_variant() {
        let aliases = chrom_aliases("HLA-A*01:01");
        // Exactly two: the input plus its `chr`-prefixed form. Pinning the
        // length here keeps a future over-eager alias expansion from
        // silently broadening the lookup set.
        assert_eq!(aliases.len(), 2, "unexpected aliases: {:?}", aliases);
        assert_eq!(aliases[0], "HLA-A*01:01");
        assert_eq!(aliases[1], "chrHLA-A*01:01");
    }

    /// #198: the four spellings the report gives, and the other shapes of UCSC's names.
    #[test]
    fn a_ucsc_contig_is_the_accession_ensembl_names_it_by() {
        use super::ucsc_contig_accession;
        for (ucsc, ensembl) in [
            ("chr16_KI270728v1_random", "KI270728.1"),
            ("chrUn_KI270742v1", "KI270742.1"),
            ("chr1_KI270762v1_alt", "KI270762.1"),
            ("chrUn_JTFH01000001v1_decoy", "JTFH01000001.1"),
            ("chr22_KI270738v1_alt", "KI270738.1"),
            ("chrX_KI270880v1_alt", "KI270880.1"),
            ("chr1_GL383518v1_alt", "GL383518.1"),
            ("chrUn_GL000195v1", "GL000195.1"),
            ("chr14_GL000009v2_random", "GL000009.2"),
            ("chr3_KN196475v1_fix", "KN196475.1"),
            // a version with two digits
            ("chrUn_KI270302v12", "KI270302.12"),
        ] {
            assert_eq!(
                ucsc_contig_accession(ucsc).as_deref(),
                Some(ensembl),
                "{ucsc}"
            );
            assert!(
                chrom_aliases(ucsc).iter().any(|n| n == ensembl),
                "{ucsc} should list {ensembl}"
            );
        }
    }

    /// What is not a contig named by its accession is left alone.
    #[test]
    fn a_name_that_is_not_an_accession_contig_has_no_accession() {
        use super::ucsc_contig_accession;
        for name in [
            "",
            "chr",
            "chr1",
            "chrX",
            "chrM",
            "chrUn",
            "chrEBV",
            "1",
            "KI270728.1",
            "HLA-A*01:01:01:01",
            "chr6_cox_hap2",           // hg19 haplotype: no accession in the name
            "chr1_gl000191_random",    // hg19 spelling: no version, lower case
            "chr16_KI270728_random",   // no version
            "chr16_KI270728v_random",  // a `v` and no digits
            "chr16_ki270728v1_random", // lower case
            "chr16_270728v1_random",   // no letters
            "chr16_KIv1_random",       // no digits
            "chr16_KI270728v1_other",  // not a kind UCSC has
            "chr_KI270728v1",          // no parent
            "chr16_KI27a0728v1",       // a letter among the digits
            "KI270728v1_random",       // no `chr`
        ] {
            assert_eq!(ucsc_contig_accession(name), None, "{name:?}");
        }
    }

    /// `same_contig` was once `chr`-blind only, and a rewrite of it dropped that for an alternate
    /// contig: `chr16_KI270728v1_random` is `16_KI270728v1_random` to `chrom_aliases`, which lists it, and
    /// has to be to `same_contig`, which a tabix index of the stripped names is asked through.
    #[test]
    fn same_contig_agrees_with_chrom_aliases_on_every_alias_it_lists() {
        for name in [
            "chr1",
            "1",
            "chrM",
            "MT",
            "M",
            "chrMT",
            "chr16_KI270728v1_random",
            "chrUn_KI270742v1",
            "chr1_KI270762v1_alt",
            "KI270728.1",
            "16_KI270728v1_random",
            "HLA-A*01:01",
            "chrX",
        ] {
            for alias in chrom_aliases(name) {
                assert!(same_contig(name, &alias), "{name} and its alias {alias}");
                assert!(same_contig(&alias, name), "{alias} and {name}");
            }
        }
        assert!(same_contig(
            "chr16_KI270728v1_random",
            "16_KI270728v1_random"
        ));
        assert!(!same_contig(
            "chr16_KI270728v1_random",
            "16_KI270729v1_random"
        ));
    }

    #[test]
    fn same_contig_knows_the_two_spellings_of_an_accession_contig() {
        assert!(same_contig("chr16_KI270728v1_random", "KI270728.1"));
        assert!(same_contig("KI270728.1", "chr16_KI270728v1_random"));
        assert!(same_contig("chrUn_KI270742v1", "KI270742.1"));
        // two UCSC spellings that carry one accession are one contig
        assert!(same_contig("chr1_KI270762v1_alt", "chrUn_KI270762v1"));
        assert!(!same_contig("chr16_KI270728v1_random", "KI270729.1"));
        assert!(!same_contig("chr16_KI270728v1_random", "KI270728.2"));
        // and what it knew before
        assert!(same_contig("chr1", "1"));
        assert!(same_contig("chrM", "MT"));
        assert!(!same_contig("chr1", "2"));
    }

    /// The query is in one spelling and the source holds the other, either way round.
    #[test]
    fn a_contig_is_resolved_against_the_other_spelling_of_it_in_both_directions() {
        use super::{chrom_alias_map, resolve_contig};

        // A source named by Ensembl's accessions, asked in UCSC's
        let ensembl = chrom_alias_map(["1", "KI270728.1", "KI270742.1", "MT"]);
        assert_eq!(
            resolve_contig(&ensembl, "chr16_KI270728v1_random"),
            Some("KI270728.1")
        );
        assert_eq!(
            resolve_contig(&ensembl, "chrUn_KI270742v1"),
            Some("KI270742.1")
        );
        assert_eq!(resolve_contig(&ensembl, "KI270728.1"), Some("KI270728.1"));
        assert_eq!(resolve_contig(&ensembl, "chr1"), Some("1"));
        assert_eq!(resolve_contig(&ensembl, "chrM"), Some("MT"));
        assert_eq!(resolve_contig(&ensembl, "chrUn_KI270729v1"), None);
        assert_eq!(resolve_contig(&ensembl, "chr2"), None);

        // A source named by UCSC's, asked in Ensembl's
        let ucsc = chrom_alias_map([
            "chr1",
            "chr16_KI270728v1_random",
            "chrUn_KI270742v1",
            "chrM",
        ]);
        assert_eq!(
            resolve_contig(&ucsc, "KI270728.1"),
            Some("chr16_KI270728v1_random")
        );
        assert_eq!(
            resolve_contig(&ucsc, "KI270742.1"),
            Some("chrUn_KI270742v1")
        );
        assert_eq!(resolve_contig(&ucsc, "1"), Some("chr1"));
        assert_eq!(resolve_contig(&ucsc, "MT"), Some("chrM"));
        assert_eq!(resolve_contig(&ucsc, "KI270729.1"), None);

        // and the one a source holds under a different UCSC kind than the query has
        assert_eq!(
            resolve_contig(&ucsc, "chrUn_KI270728v1"),
            Some("chr16_KI270728v1_random")
        );
    }

    #[test]
    fn alias_map_resolves_every_alias_to_the_canonical_name() {
        use super::chrom_alias_map;

        let map = chrom_alias_map(["chr1", "chr2", "chrM"]);
        for (query, want) in [
            ("chr1", "chr1"),
            ("1", "chr1"),
            ("chr2", "chr2"),
            ("2", "chr2"),
            ("chrM", "chrM"),
            ("M", "chrM"),
            ("MT", "chrM"),
            ("chrMT", "chrM"),
        ] {
            assert_eq!(
                map.get(query).map(String::as_str),
                Some(want),
                "query {query}"
            );
        }
        // An absent contig resolves to nothing, so callers miss cleanly rather
        // than probing the database with a name it does not contain.
        assert!(!map.contains_key("chr3"));
        assert!(!map.contains_key("3"));
    }

    #[test]
    fn alias_map_agrees_with_chrom_aliases_for_bare_keyed_databases() {
        use super::chrom_alias_map;

        // The historical SA writer canonicalized to the bare form; a `chr1`
        // query must still resolve (issue #37).
        let map = chrom_alias_map(["1", "X", "MT"]);
        assert_eq!(map.get("chr1").map(String::as_str), Some("1"));
        assert_eq!(map.get("chrX").map(String::as_str), Some("X"));
        assert_eq!(map.get("chrM").map(String::as_str), Some("MT"));
        assert_eq!(map.get("M").map(String::as_str), Some("MT"));
    }

    #[test]
    fn alias_map_identity_wins_when_both_spellings_are_present() {
        use super::chrom_alias_map;

        let map = chrom_alias_map(["chr1", "1"]);
        assert_eq!(map.get("chr1").map(String::as_str), Some("chr1"));
        assert_eq!(map.get("1").map(String::as_str), Some("1"));
    }

    #[test]
    fn empty_input_does_not_synthesize_bogus_chr_alias() {
        // Regression: an earlier version pushed `format!("chr{}", "")` =
        // `"chr"` for empty input, which then collided with the synthetic
        // chr-strip case and could match unrelated index keys.
        let aliases = chrom_aliases("");
        assert_eq!(aliases, vec![String::new()]);
    }

    #[test]
    fn contigs_that_differ_by_chr_or_in_the_mitochondrial_spelling_are_one() {
        assert!(same_contig("chr1", "1"));
        assert!(same_contig("1", "chr1"));
        assert!(same_contig("chrX", "X"));
        assert!(same_contig("chrM", "MT"));
        assert!(same_contig("M", "chrMT"));
        assert!(!same_contig("chr1", "2"));
        assert!(!same_contig("chr1", "chr11"));
        // a bare `chr` is a name
        assert!(same_contig("chr", "chr"));
        assert!(!same_contig("chr", ""));
    }
}

#[cfg(test)]
mod synonym_tests {
    use super::{looks_like_refseq_accession, ChromSynonyms};

    #[test]
    fn refseq_accession_detected() {
        assert!(looks_like_refseq_accession("NC_000017.11"));
        assert!(looks_like_refseq_accession("NW_009646201.1"));
        assert!(looks_like_refseq_accession("NT_187361.1"));
        assert!(looks_like_refseq_accession("NG_012232.1"));
    }

    #[test]
    fn non_refseq_names_rejected() {
        for n in [
            "17",
            "chr17",
            "NC_00017",
            "NC_000017",
            "X",
            "",
            "NX_000017.11",
        ] {
            assert!(!looks_like_refseq_accession(n), "{} misclassified", n);
        }
    }

    #[test]
    fn synonyms_map_bidirectionally() {
        let syn = ChromSynonyms::parse("17\tchr17\tNC_000017.11\n1 chr1\n");
        // From the RefSeq accession we reach the Ensembl bare name.
        assert!(syn.aliases("NC_000017.11").iter().any(|n| n == "17"));
        // From the bare name we reach the accession.
        assert!(syn.aliases("17").iter().any(|n| n == "NC_000017.11"));
        // Query itself comes first.
        assert_eq!(syn.aliases("NC_000017.11")[0], "NC_000017.11");
    }

    #[test]
    fn empty_table_still_yields_mechanical_aliases() {
        let syn = ChromSynonyms::new();
        assert!(syn.is_empty());
        assert!(syn.aliases("chr1").iter().any(|n| n == "1"));
    }

    #[test]
    fn single_token_lines_ignored() {
        let syn = ChromSynonyms::parse("17\n\nchr17\n");
        assert!(syn.is_empty());
    }

    #[test]
    fn alias_map_reaches_canonical_names_through_the_file_and_the_mechanical_rules() {
        // A cache directory is named `MT` and `10`; the VCF says `chrM`, `chr10`
        // or the RefSeq accession. The file supplies the accession, the rules
        // supply the rest.
        let syn = ChromSynonyms::parse("10\tchr10\tNC_000010.11\nMT\tchrM\tNC_012920.1\n");
        let map = syn.alias_map(["10", "MT"]);
        for (query, want) in [
            ("10", "10"),
            ("chr10", "10"),
            ("NC_000010.11", "10"),
            ("MT", "MT"),
            ("chrM", "MT"),
            ("M", "MT"),
            ("NC_012920.1", "MT"),
        ] {
            assert_eq!(
                map.get(query).map(String::as_str),
                Some(want),
                "query {query}"
            );
        }
        assert!(!map.contains_key("11"));
        assert!(!map.contains_key("NC_000011.10"));
    }

    #[test]
    fn alias_map_without_a_file_is_the_mechanical_map() {
        let from_table = ChromSynonyms::new().alias_map(["1", "MT"]);
        let mechanical = super::chrom_alias_map(["1", "MT"]);
        assert_eq!(from_table, mechanical);
    }

    #[test]
    fn alias_map_never_redirects_a_contig_the_caller_has() {
        // A file that equates `1` with `chr2` must not make a cache that holds
        // both directories answer `chr2` queries from directory `1`.
        let syn = ChromSynonyms::parse("1\tchr2\n");
        let map = syn.alias_map(["1", "chr2"]);
        assert_eq!(map.get("1").map(String::as_str), Some("1"));
        assert_eq!(map.get("chr2").map(String::as_str), Some("chr2"));
    }

    #[test]
    fn a_source_answers_to_the_accessions_of_its_own_assembly() {
        use super::{chrom_alias_map_of, resolve_contig};
        for (assembly, own, other) in [
            ("GRCh38", "NC_000001.11", "NC_000001.10"),
            ("hg19", "NC_000001.10", "NC_000001.11"),
        ] {
            for names in [["chr1", "chrM"], ["1", "MT"]] {
                let map = chrom_alias_map_of(names, assembly);
                assert_eq!(resolve_contig(&map, own), Some(names[0]));
                assert_eq!(resolve_contig(&map, "NC_012920.1"), Some(names[1]));
                assert_eq!(resolve_contig(&map, "chr1"), Some(names[0]));
                // of the other assembly, and of a chromosome that the source does not have
                assert_eq!(resolve_contig(&map, other), None);
                assert_eq!(resolve_contig(&map, "NC_000023.11"), None);
                assert_eq!(resolve_contig(&map, "NC_000023.10"), None);
            }
        }
        // a source that is in accessions itself, and one that is not human
        let map = chrom_alias_map_of(["NC_000001.11"], "GRCh38");
        assert_eq!(resolve_contig(&map, "NC_000001.11"), Some("NC_000001.11"));
        let map = chrom_alias_map_of(["1"], "GRCm39");
        assert_eq!(resolve_contig(&map, "NC_000001.11"), None);
    }

    #[test]
    fn an_accession_has_the_chromosome_and_the_assembly() {
        use super::chromosome_of_accession;
        for (name, known) in [
            ("NC_000001.11", Some(("chr1", "GRCh38"))),
            ("NC_000001.10", Some(("chr1", "GRCh37"))),
            ("NC_000024.9", Some(("chrY", "GRCh37"))),
            ("NC_012920.1", Some(("chrM", "GRCh38"))),
            ("chr1", None),
            ("NC_000001", None),
            ("NC_000067.7", None), // mouse
            ("", None),
        ] {
            assert_eq!(chromosome_of_accession(name), known, "{name}");
        }
    }

    #[test]
    fn refseq_primary_accessions_cover_both_assemblies() {
        use super::refseq_primary_accessions;

        for spelling in [
            "GRCh38",
            "grch38",
            "hg38",
            "38",
            "b38",
            "GRCh38.p14",
            "GRCh38.p15",
        ] {
            let table = refseq_primary_accessions(spelling).expect("GRCh38 table");
            assert_eq!(table.len(), 25, "24 chromosomes + MT");
            assert!(table.contains(&("NC_000001.11", "chr1")));
            assert!(table.contains(&("NC_000023.11", "chrX")));
            assert!(table.contains(&("NC_000024.10", "chrY")));
            assert!(table.contains(&("NC_012920.1", "chrM")));
        }

        for spelling in ["GRCh37", "hg19", "37", "b37"] {
            let table = refseq_primary_accessions(spelling).expect("GRCh37 table");
            assert_eq!(table.len(), 25);
            // GRCh37 carries the older accession versions.
            assert!(table.contains(&("NC_000001.10", "chr1")));
            assert!(table.contains(&("NC_000023.10", "chrX")));
            // rCRS mitochondrion is shared across both builds.
            assert!(table.contains(&("NC_012920.1", "chrM")));
        }

        assert!(refseq_primary_accessions("GRCm39").is_none());
        assert!(refseq_primary_accessions("").is_none());
    }

    #[test]
    fn partial_synonyms_fold_in_chr_prefix() {
        // File maps accession <-> bare only; chr-prefixed FASTA should still
        // resolve via the mechanical fallback.
        let syn = ChromSynonyms::parse("NC_000001.11\t1\n");
        assert!(syn.aliases("NC_000001.11").iter().any(|n| n == "chr1"));
    }
}
