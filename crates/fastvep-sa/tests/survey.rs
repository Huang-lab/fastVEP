//! A gnomAD database can say whether gnomAD looked at a place that it has no record of.
//!
//! "No record" is what the database says of a variant that nobody in gnomAD carries and of one where
//! gnomAD was never called. The reader tells them apart by the records nearby, and these tests hold
//! that over databases with the schema that `sa-build` gives gnomAD.

use fastvep_cache::annotation::{AnnotationProvider, Reach};
use fastvep_sa::fields::Field;
use fastvep_sa::reader_v2::Osa2Reader;
use fastvep_sa::sources::gnomad::gnomad_osa2_fields;
use fastvep_sa::writer_v2::{raw_json_blob_fields, Osa2Metadata, Osa2Record, Osa2Writer};

const REACH: Reach = Reach {
    called: 2_000,
    flank: 50,
};

/// In how many chromosomes the exomes of gnomAD v4.1 are called at a well covered place.
const WELL: u32 = 1_400_000;

/// A record of `A>G` at each `(position, allele number)` of chromosome 1.
fn records(places: impl IntoIterator<Item = (u32, u32)>) -> Vec<Osa2Record> {
    records_on("1", places)
}

fn records_on(chrom: &str, places: impl IntoIterator<Item = (u32, u32)>) -> Vec<Osa2Record> {
    let fields = gnomad_osa2_fields();
    let record = |(position, called)| Osa2Record {
        chrom: chrom.into(),
        position,
        ref_allele: b"A".to_vec(),
        alt_allele: b"G".to_vec(),
        values: fields
            .iter()
            .map(|field| if field.alias == "allAn" { called } else { 0 })
            .collect(),
        json_blob: None,
    };
    places.into_iter().map(record).collect()
}

/// Forty exons, `1,001-1,150`, `3,001-3,150` and so on, with a record at every third base.
fn exons() -> impl Iterator<Item = (u32, u32)> {
    let exon = |n: u32| {
        (0..150)
            .step_by(3)
            .map(move |at: u32| (1_001 + n * 2_000 + at, WELL))
    };
    (0..40).flat_map(exon)
}

fn database_of(fields: Vec<Field>, records: &[Osa2Record], chunk_bits: u32) -> Database {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("gnomad.osa2");
    let metadata = Osa2Metadata {
        format_version: 2,
        name: "gnomAD".into(),
        version: "test".into(),
        assembly: "GRCh38".into(),
        json_key: "gnomad".into(),
        match_by_allele: true,
        is_array: false,
        is_positional: false,
        chunk_bits,
        description: String::new(),
    };
    Osa2Writer::new(metadata, fields)
        .write_all(std::fs::File::create(&path).unwrap(), records)
        .unwrap();
    Database {
        reader: Osa2Reader::open(&path).unwrap(),
        _dir: dir,
    }
}

fn database(places: impl IntoIterator<Item = (u32, u32)>) -> Database {
    database_of(gnomad_osa2_fields(), &records(places), 20)
}

struct Database {
    reader: Osa2Reader,
    _dir: tempfile::TempDir,
}

impl Database {
    fn surveyed(&self, start: u64, end: u64) -> Option<bool> {
        self.reader.surveyed("1", start, end, REACH).unwrap()
    }

    fn path(&self) -> std::path::PathBuf {
        self._dir.path().join("gnomad.osa2")
    }

    /// The same database with a byte changed in the keys of a chunk of chromosome 1.
    fn damaged_in(&self, chunk: u32) -> Osa2Reader {
        let mut bytes = std::fs::read(self.path()).unwrap();
        // the entry of the chunk, before the directory at the end that names it again
        let name = format!("fastsa/1/{chunk}/var32.bin");
        let mut windows = bytes.windows(name.len());
        let at = windows.position(|w| w == name.as_bytes()).unwrap();
        bytes[at + name.len() + 40] ^= 0xff;
        let path = self._dir.path().join("damaged.osa2");
        std::fs::write(&path, bytes).unwrap();
        Osa2Reader::open(&path).unwrap()
    }
}

#[test]
fn a_place_among_records_was_looked_at_and_one_in_an_intron_was_not() {
    let exons = database(exons());
    // the last record of the first exon is at 1,148
    for (place, expected) in [
        (1_001, true),
        (1_075, true),
        (1_148, true),
        (1_158, true),
        (1_159, false),
        (1_200, false),
        (2_000, false),
        (2_990, false),
        (2_991, true),
        (500_000, false),
        (5_000_000, false),
    ] {
        assert_eq!(exons.surveyed(place, place), Some(expected), "{place}");
    }
    // a deletion that begins in the intron and reaches the exon, and one that stops before it
    assert_eq!(exons.surveyed(2_900, 3_001), Some(true));
    assert_eq!(exons.surveyed(2_900, 2_950), Some(false));
}

#[test]
fn a_chromosome_has_one_answer_by_all_its_names() {
    let exons = database(exons());
    for name in ["1", "chr1", "NC_000001.11"] {
        let of = |place| exons.reader.surveyed(name, place, place, REACH).unwrap();
        assert_eq!(of(1_075), Some(true), "{name}");
        assert_eq!(of(2_000), Some(false), "{name}");
    }
    // It holds nothing of this one, which `chromosomes` says.
    assert_eq!(
        exons.reader.surveyed("2", 1_075, 1_075, REACH).unwrap(),
        None
    );
}

#[test]
fn a_record_called_in_a_few_chromosomes_shows_no_look() {
    // beside the exons, two places called in 1,999 chromosomes and two in 2,000
    let places = [
        (200_000, 1_999),
        (200_010, 1_999),
        (210_000, 2_000),
        (210_010, 2_000),
    ];
    let database = database(exons().chain(places));
    assert_eq!(database.surveyed(200_005, 200_005), Some(false));
    assert_eq!(database.surveyed(210_005, 210_005), Some(true));
    let fewer = Reach {
        called: 1_999,
        ..REACH
    };
    let asked = database.reader.surveyed("1", 200_005, 200_005, fewer);
    assert_eq!(asked.unwrap(), Some(true));
}

/// How many chromosomes are most of them is not the same on every chromosome: a cohort has a quarter
/// as many Y as it has of chromosome 1, and no place of Y would be one that it covered well.
#[test]
fn a_well_covered_place_is_one_by_the_records_of_its_own_chromosome() {
    let called = |on: u32| exons().map(move |(place, _)| (place, on));
    let mut both = records_on("1", called(WELL));
    both.extend(records_on("Y", called(350_000)));
    let held = database_of(gnomad_osa2_fields(), &both, 20);
    for (name, place, expected) in [
        ("1", 1_158, true),
        ("1", 1_159, false),
        ("Y", 1_158, true),
        ("Y", 1_159, false),
    ] {
        let surveyed = held.reader.surveyed(name, place, place, REACH).unwrap();
        assert_eq!(surveyed, Some(expected), "{name}:{place}");
    }
}

/// What is asked for of a record of the database is asked of those that say where its source looked. A
/// cohort of 250 people is called in 500 chromosomes, and a run that reads its frequencies says so.
#[test]
fn a_small_cohort_shows_where_it_looked_to_a_run_that_reads_its_frequencies() {
    let small = database(exons().map(|(place, _)| (place, 500)));
    assert_eq!(small.surveyed(1_075, 1_075), None);
    let small = database(exons().map(|(place, _)| (place, 500)));
    let reach = Reach {
        called: 100,
        ..REACH
    };
    let asked = |place| small.reader.surveyed("1", place, place, reach).unwrap();
    assert_eq!(asked(1_075), Some(true));
    assert_eq!(asked(2_000), Some(false));
}

/// A large database is judged by some of its chunks, and by the same ones every time it is opened.
#[test]
fn a_database_gives_the_same_answers_in_every_run() {
    // Six chunks of a thousand stretches, which are as many as a sample takes, and each called in twice
    // as many chromosomes as the one before it.
    let chunk = |number: u32| {
        let stretch = move |n: u32| [n * 500, n * 500 + 12];
        let places = (0..1_000).flat_map(stretch);
        places.map(move |at| ((number << 20) + at, 50_000 << number))
    };
    let held = database((0..6).flat_map(chunk));
    let edges = (0..6u64).map(|number| (number << 20) + 999 * 500 + 12 + 5);
    let edges: Vec<u64> = edges.collect();
    let answers = || {
        let reader = Osa2Reader::open(&held.path()).unwrap();
        let of = |at: &u64| reader.surveyed("1", *at, *at, REACH).unwrap().unwrap();
        edges.iter().map(of).collect::<Vec<_>>()
    };
    let first = answers();
    // which of them are edges of a well covered stretch depends on the chunk that was sampled
    assert!(first.contains(&true), "{first:?}");
    for _ in 0..20 {
        assert_eq!(answers(), first);
    }
}

/// Where gnomAD's own coverage ends, its last places are called in a part of its chromosomes, and it
/// did not look behind them. Where a database was cut to the exons, the last place is called like any
/// other, and it did.
#[test]
fn the_edge_of_the_coverage_is_not_the_edge_of_a_cut_database() {
    // a stretch of records whose last four, over ten bases, are called in `last` chromosomes
    let stretch = |end: u32, last: u32| {
        let record = move |n: u32| (end - 3 * n, if n < 4 { last } else { WELL });
        (0..50).rev().map(record)
    };
    // just under seven tenths of the most, just as much, and one that does not say
    let edges = [(200_000, 979_999), (210_000, 980_000), (220_000, u32::MAX)];
    let edges = edges.into_iter().flat_map(|(end, last)| stretch(end, last));
    let database = database(exons().chain(edges));
    for (place, expected) in [
        (200_000, true),
        (200_001, false),
        (200_010, false),
        (210_010, true),
        (210_011, false),
        (220_010, true),
    ] {
        assert_eq!(database.surveyed(place, place), Some(expected), "{place}");
    }
}

#[test]
fn the_records_on_the_two_sides_can_be_a_flank_away_and_no_farther() {
    let pair = database(exons().chain([(300_000, WELL), (300_100, WELL)]));
    for (place, expected) in [(300_049, false), (300_050, true), (300_051, false)] {
        assert_eq!(pair.surveyed(place, place), Some(expected), "{place}");
    }
}

/// Records on both sides of a place can be in two chunks, and the nearest one in the chunk beside it.
#[test]
fn records_are_found_across_the_border_of_a_chunk() {
    let border = 1 << 16;
    for (places, expected) in [
        (vec![border - 5], true),
        (vec![border + 5], true),
        (vec![border - 40, border + 40], true),
        (vec![border - 40], false),
        (vec![border + 40], false),
    ] {
        let around = places.iter().map(|place| (*place, WELL));
        let mut all: Vec<_> = exons().map(|(place, an)| (place + 200_000, an)).collect();
        all.extend(around);
        all.sort_unstable();
        let database = database_of(gnomad_osa2_fields(), &records(all), 16);
        for at in [border - 1, border] {
            let at = u64::from(at);
            assert_eq!(database.surveyed(at, at), Some(expected), "{places:?} {at}");
        }
    }
}

/// The nearest records of a database that was cut to the places of some variants are as far away as
/// the next variant, whether gnomAD looked there or not.
#[test]
fn a_database_of_single_places_cannot_say() {
    let places = database((1..=1_500).map(|n| (n * 1_000, WELL)));
    assert_eq!(places.surveyed(1_000, 1_000), None);
    assert_eq!(places.surveyed(1_500, 1_500), None);
}

#[test]
fn a_database_of_a_few_records_cannot_say() {
    // 19 exons of 50 records, and 20
    for (exons_held, expected) in [(19, None), (20, Some(true))] {
        let database = database(exons().take(exons_held * 50));
        assert_eq!(database.surveyed(1_075, 1_075), expected);
    }
}

/// What `sa-convert` makes of a database of the older format has the whole record as text.
#[test]
fn a_database_without_a_column_of_allele_numbers_cannot_say() {
    let mut records = records(exons());
    for record in &mut records {
        record.values.clear();
        record.json_blob = Some(format!("{{\"allAn\":{WELL}}}"));
    }
    let converted = database_of(raw_json_blob_fields(), &records, 20);
    assert_eq!(converted.surveyed(1_075, 1_075), None);
}

/// A part that is damaged is an error to whoever asks about a place in it, and not "no record".
#[test]
fn a_damaged_part_is_an_error() {
    let damaged = database(exons()).damaged_in(0);
    // It is the whole sample too, so that nothing shows where gnomAD looked.
    assert_eq!(damaged.surveyed("1", 1_075, 1_075, REACH).unwrap(), None);
    assert!(damaged.annotate_position("1", 1_001, "A", "G").is_err());
}

/// Beside a damaged part, the records of the next one can show a look by themselves. Where they do not,
/// the place is one that nothing is known of, and not one that gnomAD did not look at.
#[test]
fn a_place_beside_a_damaged_part_is_answered_by_the_other_or_by_an_error() {
    let border = 1 << 16;
    let mut places: Vec<_> = exons().chain([(border - 20, WELL)]).collect();
    places.sort_unstable();
    let held = database_of(gnomad_osa2_fields(), &records(places), 16);
    let damaged = held.damaged_in(1);
    let surveyed = |at: u32| damaged.surveyed("1", at.into(), at.into(), REACH);
    assert_eq!(surveyed(border - 12).unwrap(), Some(true));
    assert!(surveyed(border - 5).is_err());
    assert!(surveyed(border + 5).is_err());
    // the intact one is far from it
    assert_eq!(surveyed(1_075).unwrap(), Some(true));
    assert_eq!(surveyed(2_000).unwrap(), Some(false));
}
