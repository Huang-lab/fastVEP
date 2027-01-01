//! The file that `sa-build` and `sa-convert` write for a name with dots in it.
//!
//! A release has a file for each chromosome, like `gnomad.genomes.v4.1.sites.chr1.vcf.bgz`, and a
//! database is called what its source is. The name was cut at its last dot, so the database of each
//! chromosome was written over the one before it, and what was left read as a variant that is absent
//! from gnomAD.

use std::collections::BTreeSet;
use std::fs;
use std::path::Path;
use std::process::Command;

fn fastvep(args: &[&str]) -> String {
    let run = Command::new(env!("CARGO_BIN_EXE_fastvep"))
        .args(args)
        .output()
        .unwrap();
    let message = String::from_utf8_lossy(&run.stderr).into_owned();
    assert!(run.status.success(), "{args:?}: {message}");
    message
}

fn files(dir: &Path) -> BTreeSet<String> {
    let entries = fs::read_dir(dir).unwrap();
    entries
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect()
}

const HEADER: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

#[test]
fn a_build_for_each_chromosome_is_a_database_for_each() {
    let vcf = |chromosome| format!("{HEADER}{chromosome}\t100\trs7\tA\tG\t.\t.\tAF=0.25;RS=7\n");
    let bed = |chromosome| format!("{chromosome}\t99\t200\tregion\n");
    let genes = |_| {
        "1\tp36.33\t1:1-2\tG\t\t113705\tprotein\t\tBRCA1\t\t\t\tBreast cancer, 114480 (3)\n"
            .to_string()
    };
    // one that is streamed, one that is read as a whole, and each kind that has a writer of its own
    type Input<'i> = &'i dyn Fn(u8) -> String;
    let builds: [(&str, &str, Input<'_>, &[&str]); 8] = [
        ("dbsnp", "osa2", &vcf, &["osa2"]),
        ("dbsnp", "osa", &vcf, &["osa", "osa.idx"]),
        ("onekg", "osa2", &vcf, &["osa2"]),
        ("onekg", "osa", &vcf, &["osa", "osa.idx"]),
        ("custom_vcf", "osa2", &vcf, &["osa2"]),
        ("custom_vcf", "osa", &vcf, &["osa", "osa.idx"]),
        ("custom_bed", "auto", &bed, &["osi"]),
        ("omim", "auto", &genes, &["oga"]),
    ];
    for (source, format, input, extensions) in builds {
        let dir = tempfile::tempdir().unwrap();
        let sa = dir.path().join("sa");
        fs::create_dir(&sa).unwrap();
        let mut expected = BTreeSet::new();
        for chromosome in [1, 2] {
            let name = format!("release.v4.1.chr{chromosome}");
            let from = dir.path().join("source").to_str().unwrap().to_string();
            fs::write(&from, input(chromosome)).unwrap();
            let to = sa.join(&name);
            let message = fastvep(&[
                "sa-build",
                "--source",
                source,
                "--format",
                format,
                "-i",
                &from,
                "-o",
                to.to_str().unwrap(),
            ]);
            for extension in extensions {
                let file = format!("{name}.{extension}");
                // the name that it gives is the one of the file
                assert!(message.contains(&file), "{source} {format}: {message}");
                expected.insert(file);
            }
        }
        assert_eq!(files(&sa), expected, "{source} {format}");
    }
}

/// A build of nothing takes away what it began to write, and that is not the database whose name is
/// the same up to the last dot.
#[test]
fn a_build_that_fails_leaves_the_other_databases() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
    fs::write(path("in.vcf"), HEADER).unwrap();
    for format in ["osa", "osa2"] {
        for other in ["osa", "osa.idx", "osa2"] {
            fs::write(path(&format!("release.{other}")), "another database").unwrap();
        }
        let before = files(dir.path());
        let run = Command::new(env!("CARGO_BIN_EXE_fastvep"))
            .args(["sa-build", "--source", "dbsnp", "--format", format])
            .args(["-i", &path("in.vcf"), "-o", &path("release.chr2")])
            .output()
            .unwrap();
        assert!(!run.status.success());
        assert_eq!(files(dir.path()), before, "{format}");
        for other in ["osa", "osa.idx", "osa2"] {
            let content = fs::read_to_string(path(&format!("release.{other}"))).unwrap();
            assert_eq!(content, "another database", "{format}: release.{other}");
        }
    }
}

#[test]
fn a_conversion_keeps_the_name_of_the_database() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
    fs::write(
        path("in.vcf"),
        format!("{HEADER}1\t100\trs7\tA\tG\t.\t.\tRS=7\n"),
    )
    .unwrap();
    let (input, database) = (path("in.vcf"), path("release.chr1"));
    let build = ["sa-build", "--source", "dbsnp", "--format", "osa"];
    fastvep(&[&build[..], &["-i", &input, "-o", &database]].concat());
    let before = files(dir.path());

    let osa = path("release.chr1.osa");
    fastvep(&["sa-convert", "-i", &osa]);
    fastvep(&["sa-convert", "-i", &osa, "-o", &path("another.chr1")]);
    let after = files(dir.path());
    let new: Vec<_> = after.difference(&before).collect();
    assert_eq!(new, ["another.chr1.osa2", "release.chr1.osa2"]);
}
