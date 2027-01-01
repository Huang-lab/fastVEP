//! Which chromosomes the loaded databases hold, so that "no record" is not read as "absent".
//!
//! A database of some chromosomes only (one shard of a per-chromosome build, a region-restricted
//! build, a chromosome whose download failed and was not noticed) opens without complaint and answers
//! "no record" for every variant of the others. For gnomAD that is read as "absent from the
//! population", and PM2 fires: the `deploy-full.sh` of this project once built a gnomAD of chromosome
//! X alone, and a variant of chromosome 1 was called absent from a database that had never held
//! chromosome 1. The stack counted as complete, because a gnomAD database was loaded.
//!
//! The classifier is told, for each variant, whether the gnomAD databases that are loaded hold its
//! chromosome (`LoadedSources::covers_variant`), and the server decides whether a genome can be
//! classified from whether they hold the chromosomes that the genome's gene model has transcripts on.
//! It is told as well which lookups failed for the variant (`LoadedSources::answered`), and for an
//! allele without a record whether gnomAD's records around it show that gnomAD looked there
//! (`LoadedSources::gnomad_survey`).

use crate::lookup::AlleleQuery;
use fastvep_cache::annotation::{AnnotationProvider, Reach};
use fastvep_classification::{AcmgConfig, LoadedSources, Source, Survey};
use fastvep_io::variant::VariationFeature;
use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering};

/// A chromosome name as a sentence has it: without a `chr` prefix, upper-case, and the mitochondrial
/// genome as `MT`, so that `chr1`, `Chr1` and `1` are one chromosome and `M` and `MT` are one, and an
/// unplaced or alternate contig by its accession, so that UCSC's `chr16_KI270728v1_random` and
/// Ensembl's `KI270728.1` are one.
///
/// A database is not asked by this name: it finds `chr1` and `1`, and not `Chr1`.
fn normalize_chromosome(name: &str) -> String {
    if let Some(accession) = fastvep_core::ucsc_contig_accession(name) {
        return accession.to_ascii_uppercase();
    }
    let bare = name
        .strip_prefix("chr")
        .or_else(|| name.strip_prefix("Chr"))
        .or_else(|| name.strip_prefix("CHR"))
        .unwrap_or(name);
    let upper = bare.to_ascii_uppercase();
    if upper == "M" {
        "MT".to_string()
    } else {
        upper
    }
}

/// Whether a chromosome is one of those a population database is expected to hold: an autosome
/// (a number) or X, by its normalized name. Y and the mitochondrial genome are left out of what a
/// genome must be covered for (the gnomAD of GRCh37 has no Y), and the variants on them are
/// declined one by one, as any variant on a chromosome that the database lacks is.
fn is_expected_chromosome(normalized: &str) -> bool {
    normalized == "X"
        || (!normalized.is_empty()
            && normalized.len() <= 3
            && normalized.bytes().all(|b| b.is_ascii_digit()))
}

/// What the loaded gnomAD databases can answer for, and how many variants of a run they could not.
#[derive(Default)]
pub struct SourceCoverage<'a> {
    /// The gnomAD databases that hold each chromosome, in every spelling that they find it by. One
    /// that they do not find is a chromosome they do not hold: in a VCF that says `Chr1`, a variant
    /// that a third of people carry had no record, and was absent from gnomAD.
    /// `None` when no gnomAD database is loaded (which is not a coverage question) or when one of
    /// them cannot say what it holds, which is read as holding anything.
    gnomad: Option<HashMap<String, Vec<&'a dyn AnnotationProvider>>>,
    /// The variants without a record in places that the records nearby do not show a look at.
    not_shown: AtomicU64,
    /// The variants without a record in a database that cannot say where gnomAD looked.
    taken_at_its_word: AtomicU64,
}

impl<'a> SourceCoverage<'a> {
    /// What the loaded databases cover. The shards of a per-chromosome build are many databases of
    /// one source, and what they cover is the union.
    pub fn of(providers: &'a [Box<dyn AnnotationProvider>]) -> Self {
        let mut covered: HashMap<String, Vec<&dyn AnnotationProvider>> = HashMap::new();
        let mut any = false;
        let mut unknown = false;
        for provider in providers {
            let key = [provider.json_key()];
            if !LoadedSources::from_json_keys(key).has(Source::Gnomad) {
                continue;
            }
            any = true;
            match provider.chromosomes() {
                Some(names) => {
                    let assembly = &provider.metadata().assembly;
                    let spellings = fastvep_core::chrom_alias_map_of(names, assembly);
                    for name in spellings.into_keys() {
                        covered.entry(name).or_default().push(provider.as_ref());
                    }
                }
                None => unknown = true,
            }
        }
        Self {
            gnomad: (any && !unknown).then_some(covered),
            ..Self::default()
        }
    }

    /// `loaded` for the variant `vf`: the same sources, with gnomAD marked as holding nothing of it
    /// when the databases that are loaded do not hold its chromosome, and with every source marked
    /// whose lookup failed.
    pub fn sources_for(&self, loaded: LoadedSources, vf: &VariationFeature) -> LoadedSources {
        let sources = match &self.gnomad {
            Some(_) if self.holding(&vf.position.chromosome).is_empty() => {
                loaded.without_coverage(Source::Gnomad)
            }
            _ => loaded,
        };
        vf.unread_sources
            .iter()
            .filter_map(|key| Source::from_json_key(key))
            .fold(sources, LoadedSources::without_answer)
    }

    /// The gnomAD databases that hold a chromosome.
    fn holding(&self, chromosome: &str) -> &[&'a dyn AnnotationProvider] {
        let databases = self.gnomad.as_ref();
        databases
            .and_then(|by_name| fastvep_core::by_contig(by_name, chromosome))
            .map_or(&[], Vec::as_slice)
    }

    /// `sources`, those [for its variant](Self::sources_for), for an `allele` that gnomAD has no record
    /// of: with what the records around it show. One database that looked is enough, and if none did,
    /// one that cannot say leaves the question open.
    ///
    /// They are asked about the bases that the allele changes by itself. A record of several alleles
    /// spans what any of them changes, and with a long deletion beside it a variant in the depth of an
    /// intron was looked at, because the deletion reaches an exon.
    pub(crate) fn sources_without_a_record(
        &self,
        sources: LoadedSources,
        allele: &AlleleQuery<'_>,
        config: &AcmgConfig,
    ) -> LoadedSources {
        let reads_absence = config.pm2_absent_when_no_record && config.pm2_absence_flank > 0;
        let databases = self.holding(allele.chromosome());
        if !reads_absence || databases.is_empty() || !sources.answered(Source::Gnomad) {
            return sources;
        }
        let reach = Reach {
            called: config.min_an_for_frequency_criteria,
            flank: config.pm2_absence_flank,
        };
        let (start, end) = allele.span();
        let mut survey = Survey::NotShown;
        let mut unread = false;
        for database in databases {
            match database.surveyed(allele.chromosome(), start, end, reach) {
                Ok(Some(true)) => return sources.with_gnomad_survey(Survey::Looked),
                Ok(Some(false)) => {}
                Ok(None) => survey = Survey::CannotSay,
                // The records beside the allele are in a part of the file that is damaged, and the ones
                // that could be read do not show a look.
                Err(err) => {
                    crate::sa_lookup_errors().record(database.json_key(), &err);
                    unread = true;
                }
            }
        }
        if unread {
            sources.without_answer(Source::Gnomad)
        } else {
            sources.with_gnomad_survey(survey)
        }
    }

    /// Count a variant without a record, by what gnomAD's records around it show.
    pub(crate) fn count(&self, survey: Option<Survey>) {
        match survey {
            None | Some(Survey::Looked) => return,
            Some(Survey::NotShown) => &self.not_shown,
            Some(Survey::CannotSay) => &self.taken_at_its_word,
        }
        .fetch_add(1, Ordering::Relaxed);
    }

    /// What a run says at its end about the variants without a record: those where that is no sign of
    /// absence, and those where it is one on a database's word.
    pub fn report_lines(&self) -> Vec<String> {
        let mut lines = Vec::new();
        let not_shown = self.not_shown.load(Ordering::Relaxed);
        if not_shown > 0 {
            lines.push(format!(
                "note: {not_shown} variant(s) have no gnomAD record and none nearby that shows that gnomAD \
                 looked there, so PM2 does not read them as absent from gnomAD. A database holds what it was \
                 built from: gnomAD's exomes have the exons and what is beside them, its joint release the \
                 genome, and a database that was cut to regions has those (docs/ACMG_SETUP.md)."
            ));
        }
        let taken = self.taken_at_its_word.load(Ordering::Relaxed);
        if taken > 0 {
            lines.push(format!(
                "note: {taken} variant(s) have no record in a gnomAD database that cannot show where gnomAD \
                 looked, and PM2 reads that as absence: the database has few records, or single places only, \
                 or no allele numbers as a column. docs/ACMG_SETUP.md says how to build one that can."
            ));
        }
        lines
    }

    /// The chromosomes of a gene model, by the names it has them by, that the loaded gnomAD databases
    /// do not hold, of those that [a genome has to be covered for](expected_chromosomes). Empty when
    /// they hold them all, when none is loaded, and when they cannot say.
    pub fn gnomad_lacks<'n>(&self, model: impl IntoIterator<Item = &'n str>) -> Vec<String> {
        let Some(covered) = &self.gnomad else {
            return Vec::new();
        };
        let lacks = |name: &&str| fastvep_core::by_contig(covered, name).is_none();
        expected_chromosomes(model.into_iter().filter(lacks))
    }
}

/// The chromosomes of a gene model that a population database has to cover for the genome to be
/// classified: the autosomes and X it has transcripts on, normalized, in natural order (1, 2, ...
/// 22, X). A human chromosome that the gene model has by its RefSeq accession is one of them.
fn expected_chromosomes<'a>(names: impl IntoIterator<Item = &'a str>) -> Vec<String> {
    let mut expected: Vec<String> = names
        .into_iter()
        .map(|name| {
            let known = fastvep_core::chromosome_of_accession(name);
            normalize_chromosome(known.map_or(name, |(chromosome, _)| chromosome))
        })
        .filter(|n| is_expected_chromosome(n))
        .collect();
    expected.sort_by_key(|n| match n.parse::<u32>() {
        Ok(number) => (0, number, String::new()),
        Err(_) => (1, 0, n.clone()),
    });
    expected.dedup();
    expected
}

/// A list of chromosomes for a sentence: `1, 2, 3, ... 22 and X`, with a run of numbers written as
/// a range once it is longer than three.
pub fn describe_chromosomes(chromosomes: &[String]) -> String {
    let numbers: Vec<u32> = chromosomes.iter().filter_map(|c| c.parse().ok()).collect();
    let others: Vec<&String> = chromosomes
        .iter()
        .filter(|c| c.parse::<u32>().is_err())
        .collect();
    let mut parts: Vec<String> = Vec::new();
    let mut i = 0;
    while i < numbers.len() {
        let mut j = i;
        while j + 1 < numbers.len() && numbers[j + 1] == numbers[j] + 1 {
            j += 1;
        }
        if j - i >= 3 {
            parts.push(format!("{}-{}", numbers[i], numbers[j]));
        } else {
            parts.extend(numbers[i..=j].iter().map(|n| n.to_string()));
        }
        i = j + 1;
    }
    parts.extend(others.iter().map(|c| c.to_string()));
    match parts.len() {
        0 => String::new(),
        1 => parts.remove(0),
        _ => {
            let last = parts.pop().unwrap_or_default();
            format!("{} and {}", parts.join(", "), last)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fastvep_cache::annotation::{AnnotationValue, SaMetadata};
    use std::sync::{Arc, Mutex};

    type Answer = Result<Option<bool>, &'static str>;

    /// A gnomAD database of one chromosome that gives one answer about every place, and keeps what it
    /// was asked about.
    struct Shard {
        metadata: SaMetadata,
        chromosome: &'static str,
        answer: Answer,
        asked: Arc<Mutex<Vec<(u64, u64)>>>,
    }

    impl AnnotationProvider for Shard {
        fn name(&self) -> &str {
            "gnomAD"
        }
        fn json_key(&self) -> &str {
            &self.metadata.json_key
        }
        fn metadata(&self) -> &SaMetadata {
            &self.metadata
        }
        fn chromosomes(&self) -> Option<Vec<String>> {
            Some(vec![self.chromosome.into()])
        }
        fn surveyed(
            &self,
            chrom: &str,
            start: u64,
            end: u64,
            reach: Reach,
        ) -> anyhow::Result<Option<bool>> {
            assert!(fastvep_core::same_contig(chrom, self.chromosome), "{chrom}");
            assert_eq!((reach.called, reach.flank), (2_000, 50));
            self.asked.lock().unwrap().push((start, end));
            self.answer.map_err(anyhow::Error::msg)
        }
        fn annotate_position(
            &self,
            _: &str,
            _: u64,
            _: &str,
            _: &str,
        ) -> anyhow::Result<Option<AnnotationValue>> {
            Ok(None)
        }
    }

    fn shard(chromosome: &'static str, answer: Answer) -> Shard {
        let metadata = SaMetadata {
            name: "gnomAD".into(),
            version: String::new(),
            description: String::new(),
            assembly: "GRCh38".into(),
            json_key: "gnomad".into(),
            match_by_allele: true,
            is_array: false,
            is_positional: false,
        };
        Shard {
            metadata,
            chromosome,
            answer,
            asked: Arc::default(),
        }
    }

    /// Databases of chromosome 1 with these answers, and one of chromosome 2 that looked everywhere.
    fn shards(answers: &[Answer]) -> Vec<Box<dyn AnnotationProvider>> {
        let of_1 = answers.iter().map(|answer| shard("1", *answer));
        of_1.chain([shard("2", Ok(Some(true)))])
            .map(|shard| Box::new(shard) as Box<dyn AnnotationProvider>)
            .collect()
    }

    /// A record of `position`, `REF` and `ALT` on `chromosome`.
    fn record(chromosome: &str, fields: &str) -> VariationFeature {
        let fields: Vec<_> = fields.split(' ').collect();
        let [position, reference, alternate] = fields[..] else {
            panic!("{fields:?}");
        };
        let vcf = format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             {chromosome}\t{position}\t.\t{reference}\t{alternate}\t.\tPASS\t.\n"
        );
        let mut parser = fastvep_io::vcf::VcfParser::new(vcf.as_bytes()).unwrap();
        parser.read_all().unwrap().remove(0)
    }

    fn variant(chromosome: &str) -> VariationFeature {
        record(chromosome, "1000 A G")
    }

    /// What the databases can say of the first allele of `vf`, which gnomAD has no record of.
    fn without_a_record(
        coverage: &SourceCoverage<'_>,
        vf: &VariationFeature,
        config: &AcmgConfig,
    ) -> LoadedSources {
        let sources = coverage.sources_for(LoadedSources::all(), vf);
        coverage.sources_without_a_record(sources, &AlleleQuery::new(vf, 0, None), config)
    }

    /// One database that looked is enough, and one that cannot say leaves the question open. Records
    /// that cannot be read show nothing, and a place beside them is not one that gnomAD did not look at.
    #[test]
    fn gnomad_looked_at_a_place_if_one_of_its_databases_did() {
        let (yes, no, unknown, damaged) =
            (Ok(Some(true)), Ok(Some(false)), Ok(None), Err("damaged"));
        let (looked, not_shown, cannot_say) = (Survey::Looked, Survey::NotShown, Survey::CannotSay);
        for (answers, expected) in [
            (vec![yes], Some(looked)),
            (vec![no], Some(not_shown)),
            (vec![unknown], Some(cannot_say)),
            (vec![no, yes], Some(looked)),
            (vec![unknown, yes], Some(looked)),
            (vec![yes, unknown], Some(looked)),
            (vec![yes, no], Some(looked)),
            (vec![no, unknown], Some(cannot_say)),
            (vec![unknown, no], Some(cannot_say)),
            (vec![no, no], Some(not_shown)),
            (vec![damaged, yes], Some(looked)),
            (vec![damaged], None),
            (vec![damaged, no], None),
            (vec![unknown, damaged], None),
        ] {
            let providers = shards(&answers);
            let coverage = SourceCoverage::of(&providers);
            let sources = without_a_record(&coverage, &variant("chr1"), &AcmgConfig::default());
            assert_eq!(sources.gnomad_survey(), expected, "{answers:?}");
            let answered = sources.answered(Source::Gnomad);
            assert_eq!(answered, expected.is_some(), "{answers:?}");
        }
    }

    /// Another allele of the record, and the bases that an allele is written with and does not change,
    /// are not where its own change is.
    #[test]
    fn the_records_around_what_the_allele_itself_changes_are_asked_for() {
        for (fields, spans) in [
            ("1000 A G", &[(1_000, 1_000)][..]),
            ("1000 ACG A", &[(1_001, 1_002)]),
            // between the base before it and the one after
            ("1000 A ACG", &[(1_001, 1_000)]),
            ("1000 AC GT", &[(1_000, 1_001)]),
            // an SNV that is written with the base before it and the one after
            ("1000 ACG ATG", &[(1_001, 1_001)]),
            // one beside a deletion and beside an insertion
            ("1000 ACGT A,GCGT", &[(1_001, 1_003), (1_000, 1_000)]),
            ("1000 A ACC,G", &[(1_001, 1_000), (1_000, 1_000)]),
            // a deletion that is written with the base after it, as at the start of a chromosome
            ("1000 CA A", &[(1_000, 1_000)]),
            // what is not bases changes what its record does
            ("1000 ACG A,*", &[(1_001, 1_002), (1_001, 1_002)]),
        ] {
            let it = shard("1", Ok(Some(true)));
            let asked = it.asked.clone();
            let providers: [Box<dyn AnnotationProvider>; 1] = [Box::new(it)];
            let coverage = SourceCoverage::of(&providers);
            let vf = record("1", fields);
            for alt in 0..vf.alt_alleles.len() {
                let allele = AlleleQuery::new(&vf, alt, None);
                let (sources, config) = (LoadedSources::all(), AcmgConfig::default());
                coverage.sources_without_a_record(sources, &allele, &config);
            }
            assert_eq!(*asked.lock().unwrap(), spans, "{fields}");
        }
    }

    /// There is nothing to ask for a variant that PM2 cannot be evaluated for anyway, and none of these
    /// is one of those that the run counts.
    #[test]
    fn a_variant_that_gnomad_cannot_answer_for_is_not_asked_about() {
        let providers = shards(&[Ok(Some(false))]);
        let coverage = SourceCoverage::of(&providers);
        let survey = |coverage: &SourceCoverage<'_>, vf: &VariationFeature, config: &AcmgConfig| {
            without_a_record(coverage, vf, config).gnomad_survey()
        };
        let config = AcmgConfig::default();
        assert_eq!(survey(&coverage, &variant("3"), &config), None);
        let mut unread = variant("1");
        unread.unread_sources = vec!["gnomad".into()];
        assert_eq!(survey(&coverage, &unread, &config), None);
        unread.unread_sources = vec!["clinvar".into()];
        let asked = survey(&coverage, &unread, &config);
        assert_eq!(asked, Some(Survey::NotShown));
        let none = SourceCoverage::of(&[]);
        assert_eq!(survey(&none, &variant("1"), &config), None);
        // every missing record is absence, and none is
        for (pm2_absence_flank, pm2_absent_when_no_record) in [(0, true), (50, false)] {
            let config = AcmgConfig {
                pm2_absence_flank,
                pm2_absent_when_no_record,
                ..Default::default()
            };
            assert_eq!(survey(&coverage, &variant("1"), &config), None);
        }
    }

    /// A database finds a chromosome by the names it knows, and a variant on one that it does not find
    /// has no record whoever carries it. `Chr1` was taken for covered, since it is `1` to this module.
    #[test]
    fn a_chromosome_by_a_name_that_the_database_does_not_find_is_not_covered() {
        let providers = shards(&[Ok(Some(true))]);
        let coverage = SourceCoverage::of(&providers);
        for (name, covered) in [
            ("1", true),
            ("chr1", true),
            ("NC_000001.11", true),
            ("NC_000001.10", false),
            ("Chr1", false),
            ("CHR1", false),
            ("3", false),
        ] {
            let sources = coverage.sources_for(LoadedSources::all(), &variant(name));
            assert_eq!(sources.covers_variant(Source::Gnomad), covered, "{name}");
        }
        assert_eq!(coverage.gnomad_lacks(["1", "chr2", "3", "Y"]), ["3"]);
        // the variants that a model of `Chr1` annotates are on `Chr1`
        assert_eq!(coverage.gnomad_lacks(["Chr1", "NC_000002.12"]), ["1"]);
    }

    #[test]
    fn a_run_counts_the_variants_by_what_gnomad_could_say() {
        let coverage = SourceCoverage::default();
        coverage.count(None);
        coverage.count(Some(Survey::Looked));
        assert!(coverage.report_lines().is_empty());
        for survey in [Survey::NotShown, Survey::NotShown, Survey::CannotSay] {
            coverage.count(Some(survey));
        }
        let lines = coverage.report_lines();
        assert_eq!(lines.len(), 2);
        assert!(lines[0].contains("2 variant(s) have no gnomAD record and none nearby"));
        assert!(lines[1].contains("1 variant(s) have no record in a gnomAD database that cannot"));
    }

    #[test]
    fn names_are_compared_without_the_prefix_the_database_happens_to_use() {
        for (a, b) in [
            ("chr1", "1"),
            ("Chr1", "1"),
            ("chrX", "x"),
            ("M", "MT"),
            ("chrM", "MT"),
        ] {
            assert_eq!(normalize_chromosome(a), normalize_chromosome(b), "{a} {b}");
        }
        assert_ne!(normalize_chromosome("chr1"), normalize_chromosome("chr11"));
    }

    /// A database that holds an unplaced contig under one spelling covers a variant on it in the
    /// other, as the source's own lookup finds it.
    #[test]
    fn an_unplaced_contig_is_one_chromosome_under_either_spelling() {
        assert_eq!(
            normalize_chromosome("chr16_KI270728v1_random"),
            normalize_chromosome("KI270728.1")
        );
        assert_eq!(
            normalize_chromosome("chrUn_KI270742v1"),
            normalize_chromosome("ki270742.1")
        );
        assert_ne!(
            normalize_chromosome("chr16_KI270728v1_random"),
            normalize_chromosome("KI270729.1")
        );
        // and it is not a chromosome a genome has to be covered for
        assert!(!is_expected_chromosome(&normalize_chromosome(
            "chr16_KI270728v1_random"
        )));
    }

    #[test]
    fn the_autosomes_and_x_are_what_a_genome_is_covered_for() {
        let expected = expected_chromosomes([
            "chr1",
            "2",
            "chr10",
            "X",
            "Y",
            "MT",
            "KI270728.1",
            "GL000194.1",
            "2L",
            "chr1",
            "NC_000006.12",
            "NC_000067.7", // of the mouse
        ]);
        assert_eq!(expected, ["1", "2", "6", "10", "X"]);
    }

    #[test]
    fn chromosomes_are_listed_as_a_sentence() {
        let all: Vec<String> = (1..=22)
            .map(|n| n.to_string())
            .chain(["X".to_string()])
            .collect();
        assert_eq!(describe_chromosomes(&all), "1-22 and X");
        assert_eq!(
            describe_chromosomes(&["1".into(), "2".into(), "X".into()]),
            "1, 2 and X"
        );
        assert_eq!(describe_chromosomes(&["7".into()]), "7");
        assert_eq!(describe_chromosomes(&[]), "");
    }
}
