//! A GENCODE GFF3 names its genes in `gene_name` and gives their HGNC accessions in `hgnc_id`
//! (#199).
//!
//! The reader took a gene's symbol from `Name` and `gene` only, which are Ensembl's and NCBI's
//! attributes, so every gene of a GENCODE file had no `SYMBOL`, no `SYMBOL_SOURCE` and no
//! `HGNC_ID`, and the annotations keyed on the symbol (OMIM, gnomAD constraint, the ACMG gene
//! lookups) found nothing for it. Ensembl's own GFF3 of the same release named them all.
//!
//! The fixture is three genes of GENCODE 46 verbatim (`fixtures/gencode/genes.gff3`): OR4F5, which
//! has an `hgnc_id`; DDX11L2, which has a `gene_name` and no `hgnc_id`; and ENSG00000290826, whose
//! `gene_name` is its own accession, which is what GENCODE writes for a gene with no symbol (673 of
//! the 2,289 genes of chr1, none of which Ensembl's GFF3 gives a `Name`).

use fastvep_cli::pipeline::{run_annotate, AnnotateConfig, PickFlags};
use std::path::{Path, PathBuf};

/// The fixture, copied into `dir`: a run writes a sidecar cache next to its GFF3, and a cache left
/// in the source tree would be trusted by the next run whatever the parser then said.
fn fixture_in(dir: &Path) -> PathBuf {
    let copy = dir.join("genes.gff3");
    std::fs::copy(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("fixtures/gencode/genes.gff3"),
        &copy,
    )
    .unwrap();
    copy
}

/// A variant inside each gene: the 3' UTR of OR4F5, an intron of DDX11L2 and an intron of the gene
/// with no symbol.
const VCF: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
chr1\t71000\t.\tA\tG\t.\t.\t.\n\
chr1\t12400\t.\tA\tG\t.\t.\t.\n\
chr1\t60000\t.\tA\tG\t.\t.\t.\n";

/// What a gene's row says of itself: `(SYMBOL, SYMBOL_SOURCE, HGNC_ID)`, empty as `-`.
type Names = (String, String, String);

fn names_from_the_cli(dir: &Path) -> Vec<(u64, Names)> {
    let input = dir.join("in.vcf");
    let output = dir.join("out.vcf");
    std::fs::write(&input, VCF).unwrap();
    run_annotate(AnnotateConfig {
        input: input.to_string_lossy().into(),
        output: output.to_string_lossy().into(),
        gff3: vec![fixture_in(dir).to_string_lossy().into()],
        fasta: None,
        output_format: "vcf".into(),
        pick: PickFlags::default(),
        hgvs: false,
        distance: 5000,
        cache_dir: None,
        transcript_cache: None,
        sa_dir: None,
        sa_only: false,
        acmg: false,
        acmg_config: None,
        pick_order: None,
        functional_evidence: None,
        proband: None,
        mother: None,
        father: None,
        gene_list: None,
        explicit_alleles: false,
        qc_rules: None,
        show_progress: false,
        compat: Default::default(),
        columns: Default::default(),
        exclude: Default::default(),
    })
    .expect("annotation should succeed");

    let text = std::fs::read_to_string(&output).unwrap();
    let format: Vec<&str> = text
        .lines()
        .find(|l| l.starts_with("##INFO=<ID=CSQ"))
        .and_then(|l| l.split("Format: ").nth(1))
        .map(|f| f.trim_end_matches("\">").split('|').collect())
        .expect("the CSQ header");
    let column = |name: &str| {
        format
            .iter()
            .position(|c| *c == name)
            .unwrap_or_else(|| panic!("no {name} column in {format:?}"))
    };
    let (symbol, source, hgnc) = (column("SYMBOL"), column("SYMBOL_SOURCE"), column("HGNC_ID"));
    let cell = |fields: &[&str], i: usize| match fields[i] {
        "" => "-".to_string(),
        value => value.to_string(),
    };
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            let csq = columns[7].split("CSQ=").nth(1).expect("a CSQ");
            let rows: Vec<&str> = csq.split(',').collect();
            assert_eq!(rows.len(), 1, "one transcript expected: {line}");
            let fields: Vec<&str> = rows[0].split('|').collect();
            (
                columns[1].parse().unwrap(),
                (
                    cell(&fields, symbol),
                    cell(&fields, source),
                    cell(&fields, hgnc),
                ),
            )
        })
        .collect()
}

fn names(symbol: &str, source: &str, hgnc: &str) -> Names {
    (symbol.into(), source.into(), hgnc.into())
}

#[test]
fn a_gencode_gene_has_its_symbol_symbol_source_and_hgnc_id() {
    let tmp = tempfile::tempdir().unwrap();
    let got = names_from_the_cli(tmp.path());
    assert_eq!(
        got,
        [
            // an hgnc_id: HGNC, and the accession
            (71000, names("OR4F5", "HGNC", "HGNC:14825")),
            // a gene_name and no hgnc_id: the symbol, and no source made up for it
            (12400, names("DDX11L2", "-", "-")),
            // a gene_name that is its own accession is no symbol
            (60000, names("-", "-", "-")),
        ]
    );
}

/// The library's loop, which the web server runs, reads the same gene models.
#[test]
fn the_library_names_a_gencode_gene_too() {
    let dir = tempfile::tempdir().unwrap();
    let ctx = fastvep_annotate::AnnotationContext::new(
        Some(fixture_in(dir.path()).to_str().unwrap()),
        None,
        None,
        5000,
    )
    .expect("the fixture should load");
    let variants = ctx.annotate_vcf_text(VCF, None).expect("annotation");
    let symbols: Vec<(u64, Option<String>)> = variants
        .iter()
        .map(|v| {
            let rows = v["transcript_consequences"].as_array().unwrap();
            assert_eq!(rows.len(), 1, "{v}");
            (
                v["start"].as_u64().unwrap(),
                rows[0]["gene_symbol"].as_str().map(str::to_string),
            )
        })
        .collect();
    assert_eq!(
        symbols,
        [
            (71000, Some("OR4F5".to_string())),
            (12400, Some("DDX11L2".to_string())),
            (60000, None),
        ]
    );
}
