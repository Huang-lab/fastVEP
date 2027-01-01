//! COSMIC VCF/TSV parser for building .osa annotation files.
//!
//! Extracts somatic mutation data from COSMIC's coding mutations file.

use crate::common::{escape_json, AnnotationRecord};
use crate::vcf::{self, Info, Records, VcfLine, VcfSource};
use crate::writer_v2::Osa2Metadata;
use anyhow::Result;
use std::collections::HashMap;
use std::io::BufRead;

/// Standard COSMIC `.osa2` metadata. COSMIC's payload (`id` COSV string +
/// `gene` + `count`) is stored as a whole-record JSON blob per variant (see
/// [`crate::writer_v2::raw_json_blob_fields`]): the COSV ID is unique per
/// variant, so v2's chunk-level zstd of the blob column is the win rather than
/// a numeric column split.
pub fn cosmic_osa2_metadata(assembly: &str) -> Osa2Metadata {
    Osa2Metadata {
        format_version: 2,
        name: "COSMIC".into(),
        version: "latest".into(),
        assembly: assembly.into(),
        json_key: "cosmic".into(),
        match_by_allele: true,
        is_array: false,
        is_positional: false,
        chunk_bits: 20,
        description: format!("COSMIC somatic mutations for {assembly}"),
    }
}

/// Parse a COSMIC VCF (CosmicCodingMuts.vcf) into sorted AnnotationRecords.
pub fn parse_cosmic_vcf<R: BufRead>(
    reader: R,
    chrom_to_idx: &HashMap<String, u16>,
) -> Result<Vec<AnnotationRecord>> {
    vcf::collect(reader, chrom_to_idx, Cosmic)
}

struct Cosmic;

impl VcfSource for Cosmic {
    type Record = AnnotationRecord;
    const NAME: &'static str = "COSMIC";

    fn read(&mut self, line: &VcfLine<'_>, out: &mut Records<AnnotationRecord>) -> Result<()> {
        let info = Info::of(line.info);
        let mut parts = Vec::new();
        for (key, value) in [("id", Some(line.id)), ("gene", info.get("GENE"))] {
            if let Some(value) = value.filter(|value| !matches!(*value, "" | ".")) {
                parts.push(format!("\"{key}\":\"{}\"", escape_json(value)));
            }
        }
        // CNT is written unquoted, so it must be a validated integer —
        // the VCF missing-value sentinel "." (or any other garbage)
        // would otherwise land in the JSON as a bare, unquoted token
        // and break every downstream serde_json::from_str on this record.
        if let Some(count) = info.get("CNT").and_then(|n| n.parse::<u64>().ok()) {
            parts.push(format!("\"count\":{count}"));
        }
        let json = format!("{{{}}}", parts.join(","));
        for (_, allele) in line.alleles() {
            out.push_json(line, allele, json.clone());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_cosmic() {
        let vcf = "#header\n1\t10001\tCOSV123\tA\tG\t.\t.\tGENE=TP53;CNT=15\n";
        let mut m = HashMap::new();
        m.insert("chr1".into(), 0u16);
        let records = parse_cosmic_vcf(vcf.as_bytes(), &m).unwrap();
        assert_eq!(records.len(), 1);
        assert!(records[0].json.contains("COSV123"));
        assert!(records[0].json.contains("TP53"));
    }

    #[test]
    fn test_parse_cosmic_escapes_gene_field_for_valid_json() {
        // A GENE value containing a double quote or backslash must not
        // produce invalid JSON in the .osa record.
        let vcf = "#header\n1\t10001\tCOSV123\tA\tG\t.\t.\tGENE=WEIRD\"GENE\\NAME;CNT=1\n";
        let mut m = HashMap::new();
        m.insert("chr1".into(), 0u16);
        let records = parse_cosmic_vcf(vcf.as_bytes(), &m).unwrap();
        assert_eq!(records.len(), 1);
        let parsed: serde_json::Value = serde_json::from_str(&records[0].json)
            .expect("COSMIC record must be valid JSON even with quotes/backslashes in GENE");
        assert_eq!(parsed["gene"], "WEIRD\"GENE\\NAME");
    }

    #[test]
    fn test_parse_cosmic_missing_value_sentinel_is_omitted_not_emitted_raw() {
        // GENE="." (unmapped/intergenic) and CNT="." (missing count) are
        // VCF's missing-value sentinel, not real values. GENE="." must not
        // be stored as a literal gene symbol, and CNT="." must not be
        // written unquoted into JSON (which would make it invalid).
        let vcf = "#header\n1\t10001\tCOSV123\tA\tG\t.\t.\tGENE=.;CNT=.\n";
        let mut m = HashMap::new();
        m.insert("chr1".into(), 0u16);
        let records = parse_cosmic_vcf(vcf.as_bytes(), &m).unwrap();
        assert_eq!(records.len(), 1);
        let json = &records[0].json;
        let _parsed: serde_json::Value =
            serde_json::from_str(json).expect("record must still be valid JSON: {json}");
        assert!(!json.contains("gene"), "GENE=. must be omitted: {json}");
        assert!(!json.contains("count"), "CNT=. must be omitted: {json}");
    }
}
