//! dbSNP VCF parser for building .osa annotation files.
//!
//! Parses dbSNP's VCF release to extract RS IDs and global MAF.
//!
//! The full NCBI dbSNP VCF contains ~800 million records. Use
//! `iter_dbsnp_vcf` for streaming builds; `parse_dbsnp_vcf` is retained for
//! tests and small inputs.

use crate::common::{escape_json, normalize_chrom, AnnotationRecord};
use crate::vcf::{Info, Records, VcfLine, VcfRecords, VcfSource};
use crate::writer_v2::Osa2Metadata;
use anyhow::Result;
use std::collections::HashMap;
use std::io::BufRead;

/// Standard dbSNP `.osa2` metadata. dbSNP's payload (`id` RS string +
/// optional `globalMaf`) is stored as a whole-record JSON blob per variant
/// (see [`crate::writer_v2::raw_json_blob_fields`]) — the RS ID is near-unique
/// per variant, so a numeric/categorical column split can't help, but v2's
/// chunk-level zstd of the blob column still shrinks the database sharply.
pub fn dbsnp_osa2_metadata(assembly: &str) -> Osa2Metadata {
    Osa2Metadata {
        format_version: 2,
        name: "dbSNP".into(),
        version: "latest".into(),
        assembly: assembly.into(),
        json_key: "dbsnp".into(),
        match_by_allele: true,
        is_array: false,
        is_positional: false,
        chunk_bits: 20,
        description: format!("dbSNP RS IDs for {assembly}"),
    }
}

/// Stream a coordinate-sorted dbSNP VCF as `AnnotationRecord`s without
/// buffering the whole file in memory.
///
/// The input must already be sorted by chromosome and position (all standard
/// NCBI dbSNP releases are).
pub fn iter_dbsnp_vcf<'a, R: BufRead + 'a>(
    reader: R,
    chrom_to_idx: &'a HashMap<String, u16>,
) -> impl Iterator<Item = Result<AnnotationRecord>> + 'a {
    VcfRecords::new(reader, chrom_to_idx, Dbsnp)
}

struct Dbsnp;

impl VcfSource for Dbsnp {
    type Record = AnnotationRecord;
    const NAME: &'static str = "dbSNP";

    /// NCBI's dbSNP VCF names contigs by RefSeq accession (`NC_000001.11`).
    /// Leave those untouched so the lookup hits the accession keys the builder
    /// seeds into the chromosome map; mangling them to `chrNC_000001.11` is what
    /// produced "0 records parsed" (issue #51).
    fn contig(&self, name: &str) -> String {
        if fastvep_core::looks_like_refseq_accession(name) {
            name.to_string()
        } else {
            normalize_chrom(name)
        }
    }

    fn read(&mut self, line: &VcfLine<'_>, out: &mut Records<AnnotationRecord>) -> Result<()> {
        let info = Info::of(line.info);
        let rs_id = match info.get("RS") {
            _ if line.id.starts_with("rs") => escape_json(line.id),
            Some(rs) => escape_json(&format!("rs{rs}")),
            None => return Ok(()),
        };
        // dbSNP's CAF is `ref_freq,alt1_freq,alt2_freq,...` in ALT order
        // (i.e. index i+1 is the frequency for the i-th ALT); index it
        // per-alt below rather than once, or every ALT past the first in
        // a multi-allelic record gets the first ALT's frequency.
        let caf = info.values("CAF");
        for (i, allele) in line.alleles() {
            let json = match caf.get(i + 1).and_then(|s| s.parse::<f64>().ok()) {
                Some(maf) => format!("{{\"id\":\"{rs_id}\",\"globalMaf\":{maf:.6e}}}"),
                None => format!("{{\"id\":\"{rs_id}\"}}"),
            };
            out.push_json(line, allele, json);
        }
        Ok(())
    }
}

/// Parse a dbSNP VCF and produce sorted `AnnotationRecord`s.
///
/// Loads all records into memory — suitable for tests and small inputs.
/// For the full NCBI release use `iter_dbsnp_vcf` via the pipeline instead.
#[cfg(test)]
pub fn parse_dbsnp_vcf<R: BufRead>(
    reader: R,
    chrom_to_idx: &HashMap<String, u16>,
) -> Result<Vec<AnnotationRecord>> {
    crate::vcf::collect(reader, chrom_to_idx, Dbsnp)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_dbsnp_vcf() {
        let vcf = "\
##fileformat=VCFv4.0
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
1\t10019\trs775809821\tTA\tT\t.\t.\tRS=775809821;CAF=0.9998,0.0002
1\t10039\trs978760828\tA\tC\t.\t.\tRS=978760828
";

        let mut chrom_map = HashMap::new();
        chrom_map.insert("chr1".to_string(), 0u16);

        let records = parse_dbsnp_vcf(vcf.as_bytes(), &chrom_map).unwrap();
        assert_eq!(records.len(), 2);

        assert_eq!(records[0].position, 10019);
        assert!(records[0].json.contains("rs775809821"));
        assert!(records[0].json.contains("globalMaf"));

        assert_eq!(records[1].position, 10039);
        assert!(records[1].json.contains("rs978760828"));
        assert!(!records[1].json.contains("globalMaf")); // No CAF
    }

    #[test]
    fn test_parse_dbsnp_multiallelic_caf_indexed_per_alt() {
        // CAF=ref_freq,alt1_freq,alt2_freq — each ALT must get its own
        // frequency, not the first ALT's frequency repeated for every ALT.
        let vcf = "\
##fileformat=VCFv4.0
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
1\t10019\trs1\tA\tC,T\t.\t.\tRS=1;CAF=0.90,0.08,0.02
";
        let mut chrom_map = HashMap::new();
        chrom_map.insert("chr1".to_string(), 0u16);

        let records = parse_dbsnp_vcf(vcf.as_bytes(), &chrom_map).unwrap();
        assert_eq!(records.len(), 2);

        let c = records.iter().find(|r| r.alt_allele == "C").unwrap();
        assert!(
            c.json.contains("8.000000e-2"),
            "C should get CAF index 1 (0.08): {}",
            c.json
        );

        let t = records.iter().find(|r| r.alt_allele == "T").unwrap();
        assert!(
            t.json.contains("2.000000e-2"),
            "T should get CAF index 2 (0.02), not C's frequency: {}",
            t.json
        );
    }

    #[test]
    fn test_parse_dbsnp_rs_id_is_json_escaped() {
        // The ID column is attacker-influenced free text in a corrupted/hostile
        // build input; if it (or the RS= fallback) ever contains a quote or
        // backslash, the emitted record must still be valid JSON rather than
        // having the id value break out of its string.
        let vcf = "\
##fileformat=VCFv4.0
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
1\t10019\trs1\"evil\\n\tA\tG\t.\t.\tRS=1;CAF=0.9,0.1
";
        let mut chrom_map = HashMap::new();
        chrom_map.insert("chr1".to_string(), 0u16);

        let records = parse_dbsnp_vcf(vcf.as_bytes(), &chrom_map).unwrap();
        assert_eq!(records.len(), 1);
        let v: serde_json::Value = serde_json::from_str(&records[0].json)
            .expect("rs_id must be escaped so the record is valid JSON");
        assert_eq!(v.get("id").and_then(|x| x.as_str()), Some("rs1\"evil\\n"));
    }

    #[test]
    fn test_parse_dbsnp_refseq_accessions() {
        // The real NCBI dbSNP release (GCF_000001405.40) names contigs by
        // RefSeq accession, not `1`/`chr1`. Regression for issue #51: these
        // must resolve when the chromosome map carries the accession key.
        let vcf = "\
##fileformat=VCFv4.0
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
NC_000001.11\t10019\trs775809821\tTA\tT\t.\t.\tRS=775809821;CAF=0.9998,0.0002
NC_000023.11\t100\trs1\tA\tG\t.\t.\tRS=1
";
        let mut chrom_map = HashMap::new();
        chrom_map.insert("NC_000001.11".to_string(), 0u16);
        chrom_map.insert("NC_000023.11".to_string(), 22u16);

        let records = parse_dbsnp_vcf(vcf.as_bytes(), &chrom_map).unwrap();
        assert_eq!(records.len(), 2, "RefSeq-accession contigs were skipped");
        assert_eq!(records[0].chrom_idx, 0);
        assert!(records[0].json.contains("rs775809821"));
        assert_eq!(records[1].chrom_idx, 22);
        assert!(records[1].json.contains("rs1"));
    }
}
