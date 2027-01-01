//! A VCF that names its chromosomes as NCBI does (`NC_000006.12`), against the databases of `--sa-dir`.
//!
//! With RefSeq's GFF3 such a VCF needs no renaming, and its variants have their genes. The databases
//! have `chr6`, and every one of them answered "no record", with no word on why: a variant that one
//! person in five carries had no frequency, and was of uncertain significance instead of benign.
//!
//! An accession is of one assembly, so that of GRCh37 is not answered from a database of GRCh38, where
//! the position is another place. The run says so.

use serde_json::Value;
use std::fs;
use std::process::Command;

const HEADER: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

struct World(tempfile::TempDir);

impl World {
    fn path(&self, name: &str) -> String {
        self.0.path().join(name).to_str().unwrap().to_string()
    }

    fn fastvep(&self, args: &[&str]) -> String {
        let run = Command::new(env!("CARGO_BIN_EXE_fastvep"))
            .args(args)
            .output()
            .unwrap();
        let message = String::from_utf8_lossy(&run.stderr).into_owned();
        assert!(run.status.success(), "{args:?}: {message}");
        message
    }

    /// Two common variants in a gnomAD and a region in a BED, all of GRCh38. ClinGen has the first one,
    /// C282Y of HFE, on its list of variants that are common and pathogenic all the same.
    fn new(format: &str) -> Self {
        let world = Self(tempfile::tempdir().unwrap());
        let frequency = "AF=0.2;AN=100000;AC=20000;nhomalt=2000";
        let gnomad = format!(
            "{HEADER}chr6\t26092913\t.\tG\tA\t.\tPASS\t{frequency}\n\
             chr6\t26092950\t.\tC\tT\t.\tPASS\t{frequency}\n"
        );
        fs::write(world.path("gnomad.vcf"), gnomad).unwrap();
        fs::write(
            world.path("regions.bed"),
            "chr6\t26092900\t26092999\tpeak\n",
        )
        .unwrap();
        fs::create_dir(world.path("sa")).unwrap();
        for (source, format, input) in [
            ("gnomad", format, "gnomad.vcf"),
            ("custom_bed", "auto", "regions.bed"),
        ] {
            let build = ["sa-build", "--source", source, "--format", format];
            let (input, output) = (world.path(input), world.path(&format!("sa/{source}")));
            world.fastvep(&[&build[..], &["-i", &input, "-o", &output]].concat());
        }
        world
    }

    /// The two variants on a contig of that name, which the gene model has as well: the output, and
    /// what the run said.
    fn annotate(&self, contig: &str) -> (String, String) {
        let gene = format!(
            "##gff-version 3\n\
             {contig}\tt\tgene\t26092000\t26094000\t.\t+\t.\tID=gene:G;gene_id=G;biotype=lncRNA\n\
             {contig}\tt\tlnc_RNA\t26092000\t26094000\t.\t+\t.\tID=transcript:T;Parent=gene:G;transcript_id=T;biotype=lncRNA\n\
             {contig}\tt\texon\t26092000\t26094000\t.\t+\t.\tParent=transcript:T\n"
        );
        let records = format!(
            "{HEADER}{contig}\t26092913\t.\tG\tA\t.\t.\t.\n{contig}\t26092950\t.\tC\tT\t.\t.\t.\n"
        );
        let (genes, query) = (
            format!("{contig}.genes.gff3"),
            format!("{contig}.query.vcf"),
        );
        fs::write(self.path(&genes), gene).unwrap();
        fs::write(self.path(&query), records).unwrap();
        let (input, gff3) = (self.path(&query), self.path(&genes));
        let (databases, output) = (self.path("sa"), self.path("out.json"));
        let message = self.fastvep(&[
            "annotate",
            "--acmg",
            "--no-progress",
            "--output-format",
            "json",
            "-i",
            &input,
            "--gff3",
            &gff3,
            "--sa-dir",
            &databases,
            "-o",
            &output,
        ]);
        (fs::read_to_string(output).unwrap(), message)
    }
}

/// For each variant: its frequency, the regions it is in, and what BA1 says of it.
fn answers(output: &str) -> Vec<(Option<f64>, usize, bool, bool, String)> {
    let variants: Vec<Value> = serde_json::from_str(output).unwrap();
    variants
        .iter()
        .map(|variant| {
            let row = &variant["transcript_consequences"][0];
            let criteria = row["acmg"]["criteria"].as_array().unwrap();
            let ba1 = criteria.iter().find(|c| c["code"] == "BA1").unwrap();
            (
                row["gnomad"]["allAf"].as_f64(),
                row["regions"].as_array().map_or(0, Vec::len),
                ba1["evaluated"] == true,
                ba1["met"] == true,
                ba1["summary"].as_str().unwrap().to_string(),
            )
        })
        .collect()
}

#[test]
fn a_chromosome_has_one_answer_under_each_of_its_names() {
    for format in ["osa", "osa2"] {
        let world = World::new(format);
        let (plain, message) = world.annotate("6");
        assert!(!message.contains("no database of --sa-dir"), "{message}");
        let found = answers(&plain);
        let [c282y, common] = &found[..] else {
            panic!("{found:?}")
        };
        assert_eq!((c282y.0, c282y.1, c282y.3), (Some(0.2), 1, false));
        assert!(c282y.4.contains("exception list"), "{}", c282y.4);
        assert_eq!((common.0, common.1, common.3), (Some(0.2), 1, true));

        for name in ["chr6", "NC_000006.12"] {
            let (output, message) = world.annotate(name);
            assert!(!message.contains("no database of --sa-dir"), "{message}");
            // and all else is the same as well
            assert_eq!(output.replace(name, "6"), plain, "{format} {name}");
        }
    }
}

#[test]
fn a_chromosome_of_another_assembly_has_no_answer_and_the_run_says_so() {
    for format in ["osa", "osa2"] {
        let world = World::new(format);
        let (output, message) = world.annotate("NC_000006.11");
        for (frequency, regions, evaluated, _, summary) in answers(&output) {
            assert_eq!((frequency, regions, evaluated), (None, 0, false));
            assert!(
                summary.contains("no record of chromosome NC_000006.11"),
                "{summary}"
            );
        }
        let said = "2 record(s) are on contigs that no database of --sa-dir has, and have no \
                    annotation from them: NC_000006.11 (2)";
        assert!(message.contains(said), "{message}");
    }
}
