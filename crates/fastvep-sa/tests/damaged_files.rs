//! A damaged database says so. It does not answer.
//!
//! A database is a file that is copied between disks, downloaded and kept for years. One flipped bit in
//! `gnomad_chr22.osa2` turned an allele frequency of 0.000026 into 0.032768, or made the record not be
//! there at all, and nothing said so: "no record" in gnomAD is evidence that a variant is rare (PM2), and
//! 0.03 is evidence that it is benign (BA1). So each test here flips every bit of a small file, one at a
//! time, and asks for everything it holds. Each answer is the one that the undamaged file gives, or an
//! error.

use fastvep_cache::annotation::{AnnotationProvider, AnnotationValue, GeneAnnotationProvider};
use fastvep_sa::common::{AnnotationRecord, GeneRecord, IntervalRecord, SCHEMA_VERSION};
use fastvep_sa::fields::{Field, FieldType};
use fastvep_sa::gene::{GeneHeader, GeneIndex};
use fastvep_sa::index::IndexHeader;
use fastvep_sa::interval::{IntervalHeader, IntervalIndex, OsiReader};
use fastvep_sa::reader::SaReader;
use fastvep_sa::reader_v2::Osa2Reader;
use fastvep_sa::writer::SaWriter;
use fastvep_sa::writer_v2::{Osa2Metadata, Osa2Record, Osa2Writer};
use std::path::Path;

type Answers = Vec<Option<String>>;

fn text(value: AnnotationValue) -> String {
    match value {
        AnnotationValue::Json(s) | AnnotationValue::Positional(s) => s,
        AnnotationValue::Interval(v) => v.join("|"),
    }
}

/// Flip each bit of the file at `path` in turn, and ask. `ask` opens the file and answers every question,
/// or says why it cannot. Returns how many flips were reported and how many changed no answer; panics if
/// one changed an answer without a word. Leaves the file as it was.
fn flip_every_bit(path: &Path, ask: impl Fn(&Path) -> anyhow::Result<Answers>) -> (usize, usize) {
    let mut bytes = std::fs::read(path).unwrap();
    let truth = ask(path).expect("the undamaged file answers");
    assert!(truth.iter().any(Option::is_some) && truth.iter().any(Option::is_none));
    let (mut reported, mut harmless) = (0, 0);
    let mut wrong = Vec::new();
    for at in 0..bytes.len() {
        for bit in 0..8 {
            bytes[at] ^= 1 << bit;
            std::fs::write(path, &bytes).unwrap();
            bytes[at] ^= 1 << bit;
            match ask(path) {
                Err(_) => reported += 1,
                Ok(answers) if answers == truth => harmless += 1,
                Ok(_) => wrong.push(format!("byte {at} bit {bit}")),
            }
        }
    }
    std::fs::write(path, &bytes).unwrap();
    assert!(
        wrong.is_empty(),
        "{} of {} flipped bits changed an answer without an error ({reported} were reported): {}",
        wrong.len(),
        bytes.len() * 8,
        wrong[..wrong.len().min(12)].join(", ")
    );
    (reported, harmless)
}

fn field(alias: &str, ftype: FieldType) -> Field {
    Field {
        field: alias.into(),
        alias: alias.into(),
        ftype,
        multiplier: 1_000_000,
        zigzag: false,
        missing_value: u32::MAX,
        missing_string: ".".into(),
        description: String::new(),
    }
}

/// Every kind of entry an archive can hold: two chunks, two columns and a blob, a long allele and an `N`.
fn write_osa2(path: &Path) -> Vec<(u32, &'static str, &'static str)> {
    let fields = vec![
        field("af", FieldType::Float),
        field("ac", FieldType::Integer),
        field("more", FieldType::JsonBlob),
    ];
    let alleles: [(u32, &str, &str); 6] = [
        (1_000, "A", "G"),
        (1_001, "C", "T"),
        (1_002, "ACGTACGTAC", "A"),
        (1_003, "N", "T"),
        (70_000, "G", "GA"),
        (70_001, "T", "C"),
    ];
    let records: Vec<Osa2Record> = alleles
        .iter()
        .enumerate()
        .map(|(i, (position, r, a))| Osa2Record {
            chrom: "chr1".into(),
            position: *position,
            ref_allele: r.as_bytes().to_vec(),
            alt_allele: a.as_bytes().to_vec(),
            values: vec![26 + i as u32, 3 + i as u32],
            json_blob: Some(format!("{{\"n\":{i}}}")),
        })
        .collect();
    let metadata = Osa2Metadata {
        format_version: 2,
        name: "t".into(),
        version: "1".into(),
        assembly: "GRCh38".into(),
        json_key: "gnomad".into(),
        match_by_allele: true,
        is_array: false,
        is_positional: false,
        chunk_bits: 16,
        description: String::new(),
    };
    Osa2Writer::new(metadata, fields)
        .write_all(std::fs::File::create(path).unwrap(), &records)
        .unwrap();
    alleles.to_vec()
}

fn ask_provider(
    provider: &dyn AnnotationProvider,
    held: &[(u32, &str, &str)],
) -> anyhow::Result<Answers> {
    anyhow::ensure!(!provider.is_empty(), "it holds no records");
    // what it holds, what it does not, and a chunk and a chromosome that are not there
    let absent = [
        ("chr1", 1_000, "A", "C"),
        ("chr1", 9_000_000, "A", "G"),
        ("chr2", 1_000, "A", "G"),
    ];
    held.iter()
        .map(|&(p, r, a)| ("chr1", p, r, a))
        .chain(absent)
        .map(|(chrom, p, r, a)| Ok(provider.annotate_position(chrom, p as u64, r, a)?.map(text)))
        .collect()
}

#[test]
fn every_flipped_bit_of_an_osa2_is_reported_or_changes_no_answer() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("t.osa2");
    let held = write_osa2(&path);
    let (reported, harmless) =
        flip_every_bit(&path, |p| ask_provider(&Osa2Reader::open(p)?, &held));
    // times, versions and attributes are not read
    assert!(
        reported > harmless,
        "{reported} reported, {harmless} harmless"
    );
}

/// An `.osa` with two chromosomes, and its index, each damaged in turn while the other is intact.
#[test]
fn every_flipped_bit_of_an_osa_and_of_its_index_is_reported_or_changes_no_answer() {
    let dir = tempfile::tempdir().unwrap();
    let base = dir.path().join("t");
    let alleles: [(u32, &str, &str); 3] = [(100, "A", "G"), (101, "C", "T"), (102, "ACG", "A")];
    let records = (0..2u16).flat_map(|chrom_idx| {
        alleles
            .iter()
            .map(move |(position, r, a)| AnnotationRecord {
                chrom_idx,
                position: *position,
                ref_allele: r.to_string(),
                alt_allele: a.to_string(),
                json: format!("{{\"score\":0.{position}{chrom_idx}}}"),
            })
    });
    let header = IndexHeader {
        schema_version: SCHEMA_VERSION,
        json_key: "revel".into(),
        name: "t".into(),
        version: "1".into(),
        description: String::new(),
        assembly: "GRCh38".into(),
        match_by_allele: true,
        is_array: false,
        is_positional: false,
    };
    SaWriter::new(header)
        .write_to_files(&base, records, &["chr1".into(), "chr2".into()])
        .unwrap();
    let data = base.with_extension("osa");
    let index = base.with_extension("osa.idx");
    let ask = |_: &Path| ask_provider(&SaReader::open(&data)?, &alleles);
    let (reported, harmless) = flip_every_bit(&data, ask);
    assert!(
        reported > harmless,
        "{reported} reported, {harmless} harmless"
    );
    // nothing in the index is padding
    let (_, harmless) = flip_every_bit(&index, ask);
    assert_eq!(harmless, 0);

    // a copy that stopped is refused when it is opened
    let whole = std::fs::read(&data).unwrap();
    std::fs::write(&data, &whole[..whole.len() - 1]).unwrap();
    let err = SaReader::open(&data).err().expect("refused").to_string();
    assert!(err.contains("ends early"), "{err}");
}

#[test]
fn every_flipped_bit_of_an_osi_is_reported() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("t.osi");
    let mut index = IntervalIndex::new(IntervalHeader {
        schema_version: SCHEMA_VERSION,
        json_key: "repeatmasker".into(),
        name: "t".into(),
        version: "1".into(),
        assembly: "GRCh38".into(),
    });
    for (chrom, start) in [("chr1", 100), ("chr1", 400), ("chr2", 100)] {
        index.add(IntervalRecord {
            chrom: chrom.into(),
            start,
            end: start + 50,
            json: format!("{{\"name\":\"Alu{start}\"}}"),
        });
    }
    index.sort();
    index
        .write_to(&mut std::fs::File::create(&path).unwrap())
        .unwrap();
    let ask = |p: &Path| {
        ask_provider(
            &OsiReader::open(p)?,
            &[(120, "", ""), (420, "", ""), (300, "", "")],
        )
    };
    assert_eq!(flip_every_bit(&path, ask).1, 0);
}

#[test]
fn every_flipped_bit_of_an_oga_is_reported() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("t.oga");
    let mut index = GeneIndex::new(GeneHeader {
        schema_version: SCHEMA_VERSION,
        json_key: "omim".into(),
        name: "t".into(),
        version: "1".into(),
        assembly: "GRCh38".into(),
    });
    for (gene_symbol, inheritance) in [("BRCA1", "AD"), ("CFTR", "AR")] {
        index.add(GeneRecord {
            gene_symbol: gene_symbol.into(),
            json: format!("{{\"inheritance\":\"{inheritance}\"}}"),
        });
    }
    index
        .write_to(&mut std::fs::File::create(&path).unwrap())
        .unwrap();
    let ask = |p: &Path| {
        let index = GeneIndex::read_from(&mut std::fs::File::open(p)?)?;
        ["BRCA1", "CFTR", "TTN"]
            .iter()
            .map(|gene| index.annotate_gene(gene))
            .collect()
    };
    assert_eq!(flip_every_bit(&path, ask).1, 0);
}
