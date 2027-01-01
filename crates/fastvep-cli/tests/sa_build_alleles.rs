//! What `sa-build` keeps of the alleles of a VCF, for every source that is one and in both formats.
//!
//! A record has one `REF` for all of its `ALT`s, so it writes the shorter of two changes with
//! bases that the change does not have. An allele is looked up by the change alone, and has to be
//! kept so.

use fastvep_cache::annotation::{AnnotationProvider, AnnotationValue};
use fastvep_cli::pipeline::run_sa_build_format;
use fastvep_sa::reader::SaReader;
use fastvep_sa::reader_v2::Osa2Reader;
use serde_json::Value;
use std::fs;
use std::process::Command;

/// A source, what its records have in the ID column, what INFO says of two alleles, and the key
/// under which the database has it: 0.25 of the first and 0.125 of the second.
struct Source {
    name: &'static str,
    id: &'static str,
    info: fn(&str, &str) -> String,
    key: &'static str,
}

const SOURCES: [Source; 6] = [
    Source {
        name: "gnomad",
        id: ".",
        info: |_, _| "AF=0.25,0.125;AN=1000;AC=250,125;nhomalt=0,0".into(),
        key: "allAf",
    },
    Source {
        name: "onekg",
        id: ".",
        info: |_, _| "AF=0.25,0.125".into(),
        key: "allAf",
    },
    Source {
        name: "topmed",
        id: ".",
        info: |_, _| "AF=0.25,0.125;AN=1000;AC=250,125".into(),
        key: "allAf",
    },
    Source {
        name: "dbsnp",
        id: "rs1",
        info: |_, _| "RS=1;CAF=0.625,0.25,0.125".into(),
        key: "globalMaf",
    },
    Source {
        name: "spliceai",
        id: ".",
        info: |first, second| {
            format!("SpliceAI={first}|G|0.25|0|0|0|1|2|3|4,{second}|G|0.125|0|0|0|1|2|3|4")
        },
        key: "dsAg",
    },
    Source {
        name: "custom_vcf",
        id: ".",
        info: |_, _| "SCORE=0.25,0.125".into(),
        key: "SCORE",
    },
];

/// The databases, one in each format, that `sa-build` makes of records `(position, ref, alts, id,
/// info)`.
fn databases(
    source: &str,
    records: &[(u64, &str, &str, &str, String)],
) -> [Box<dyn AnnotationProvider>; 2] {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.vcf");
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"af\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    for (position, reference, alternates, id, info) in records {
        vcf += &format!("1\t{position}\t{id}\t{reference}\t{alternates}\t.\t.\t{info}\n");
    }
    fs::write(&input, vcf).unwrap();
    for format in ["osa", "osa2"] {
        run_sa_build_format(
            format,
            source,
            input.to_str().unwrap(),
            dir.path().join("out").to_str().unwrap(),
            "GRCh38",
            Some("own"),
            &[],
            false,
        )
        .unwrap();
    }
    [
        Box::new(SaReader::open(&dir.path().join("out.osa")).unwrap()),
        Box::new(Osa2Reader::open(&dir.path().join("out.osa2")).unwrap()),
    ]
}

/// What a database has for an allele.
fn answer(
    database: &dyn AnnotationProvider,
    (position, reference, alternate): (u64, &str, &str),
) -> Option<Value> {
    match database
        .annotate_position("1", position, reference, alternate)
        .unwrap()?
    {
        AnnotationValue::Json(json) => Some(serde_json::from_str(&json).unwrap()),
        other => panic!("not of an allele: {other:?}"),
    }
}

/// The number under a key, which a custom VCF has as text.
fn number(answer: &Value, key: &str) -> Option<f64> {
    let value = answer.get(key)?;
    value.as_f64().or_else(|| value.as_str()?.parse().ok())
}

fn assert_number(
    source: &Source,
    database: &dyn AnnotationProvider,
    allele: (u64, &str, &str),
    wanted: f64,
) {
    let found = answer(database, allele);
    let value = found.as_ref().and_then(|found| number(found, source.key));
    assert!(
        value.is_some_and(|value| (value - wanted).abs() < 1e-6),
        "{}: {allele:?} is {wanted}, and not {found:?}",
        source.name
    );
}

/// A record of two deletions has bases of the longer one in both alleles, and the shorter one was
/// not found.
#[test]
fn each_allele_of_a_record_has_its_own_answer() {
    for source in &SOURCES {
        let records = [(100, "CTT", "C,CT", source.id, (source.info)("C", "CT"))];
        for database in databases(source.name, &records) {
            assert_number(source, &*database, (100, "CTT", "C"), 0.25);
            assert_number(source, &*database, (100, "CT", "C"), 0.125);
        }
    }
}

/// An allele that is written with bases in front of it is further right than its record, and can be
/// past the next ones. The writers refuse what is out of order.
#[test]
fn an_allele_further_right_than_its_record_is_kept_in_its_place() {
    for source in &SOURCES {
        let both = |first, second| (source.info)(first, second);
        let records = [
            (100, "CTTG", "C,CTTA", source.id, both("C", "CTTA")), // 103 G>A
            (101, "T", "G,A", source.id, both("G", "A")),
            (105, "C", "G,A", source.id, both("G", "A")),
        ];
        for database in databases(source.name, &records) {
            assert_number(source, &*database, (100, "CTTG", "C"), 0.25);
            assert_number(source, &*database, (101, "T", "G"), 0.25);
            assert_number(source, &*database, (103, "G", "A"), 0.125);
            assert_number(source, &*database, (105, "C", "A"), 0.125);
        }
    }
}

/// Of two records for one allele the one that is written for it alone is the answer, as it was when
/// the other could not be found.
#[test]
fn a_record_of_its_own_comes_before_one_that_pads_the_allele() {
    for source in &SOURCES {
        let records = [
            (100, "CTT", "C,CT", source.id, (source.info)("C", "CT")),
            (100, "CT", "C,G", source.id, (source.info)("C", "G")),
        ];
        for database in databases(source.name, &records) {
            assert_number(source, &*database, (100, "CT", "C"), 0.25);
        }
    }
}

/// A file that is made of two others is in no order. The sources that are read as a whole take it, and
/// the order of its lines does not decide which of two records is the answer.
#[test]
fn a_record_of_its_own_comes_first_wherever_it_is_in_the_file() {
    let read_as_a_whole = |source: &&Source| matches!(source.name, "onekg" | "custom_vcf");
    for source in SOURCES.iter().filter(read_as_a_whole) {
        let of = |first, second| (source.info)(first, second);
        let records = [
            (100, "CTTGA", "C,CTTGT", source.id, of("C", "CTTGT")), // 104 A>T
            (200, "A", "G,C", source.id, of("G", "C")),
            (104, "A", "T,C", source.id, of("T", "C")),
        ];
        for database in databases(source.name, &records) {
            assert_number(source, &*database, (104, "A", "T"), 0.25);
        }
    }
}

/// `sa-build` has no reference sequence and leaves an indel of a repeat where its record has it, and a
/// run with one moves the indel that it looks up. The record that a database was built from is found in
/// it all the same.
#[test]
fn an_indel_of_a_repeat_is_found_by_the_record_it_was_built_from() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
    for (name, content) in [
        ("genome.fa", ">1\nGATTTTTACACACAGCAGCAGCTTAGGGGCATCATCATCG\n"),
        (
            "genes.gff3",
            "##gff-version 3\n\
             1\tt\tgene\t2\t39\t.\t+\t.\tID=gene:G;gene_id=G;biotype=lncRNA\n\
             1\tt\tlnc_RNA\t2\t39\t.\t+\t.\tID=transcript:T;Parent=gene:G;transcript_id=T;biotype=lncRNA\n\
             1\tt\texon\t2\t39\t.\t+\t.\tParent=transcript:T\n",
        ),
        // the run of T at 3 to 7: the second allele takes one of them out, written at 5
        (
            "in.vcf",
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             1\t5\t.\tTTTA\tT,TTA\t.\t.\tAF=0.25,0.125\n",
        ),
    ] {
        fs::write(path(name), content).unwrap();
    }
    for format in ["osa", "osa2"] {
        fs::create_dir(path(format)).unwrap();
        let output = path(&format!("{format}/onekg"));
        let input = path("in.vcf");
        run_sa_build_format(format, "onekg", &input, &output, "GRCh37", None, &[], false).unwrap();
        for fasta in [vec![], vec!["--fasta".to_string(), path("genome.fa")]] {
            let run = Command::new(env!("CARGO_BIN_EXE_fastvep"))
                .args([
                    "annotate",
                    "--output-format",
                    "json",
                    "-o",
                    "-",
                    "-i",
                    &input,
                ])
                .args(["--gff3", &path("genes.gff3"), "--sa-dir", &path(format)])
                .args(&fasta)
                .output()
                .unwrap();
            let message = String::from_utf8_lossy(&run.stderr);
            assert!(run.status.success(), "{message}");
            let variants: Value = serde_json::from_slice(&run.stdout).unwrap();
            let rows = variants[0]["transcript_consequences"].as_array().unwrap();
            let frequencies: Vec<_> = rows
                .iter()
                .map(|row| row["oneKg"]["allAf"].as_f64())
                .collect();
            assert_eq!(
                frequencies,
                [Some(0.25), Some(0.125)],
                "{format} {fasta:?}: {rows:?}"
            );
        }
    }
}

/// ClinVar and COSMIC have one thing to say for all the alleles of a record.
#[test]
fn clinvar_and_cosmic_say_it_of_each_allele() {
    for (source, id, info, key, wanted) in [
        (
            "clinvar",
            "1",
            "CLNSIG=Benign",
            "significance",
            r#"["Benign"]"#,
        ),
        ("cosmic", "COSV1", "GENE=TP53;CNT=3", "count", "3"),
    ] {
        let records = [(100, "CTT", "C,CT", id, info.to_string())];
        for database in databases(source, &records) {
            for allele in [(100, "CTT", "C"), (100, "CT", "C")] {
                let found = answer(&*database, allele).unwrap_or_else(|| {
                    panic!("{source} has nothing for {allele:?}");
                });
                assert_eq!(found[key].to_string(), wanted, "{source} {allele:?}");
            }
        }
    }
}
