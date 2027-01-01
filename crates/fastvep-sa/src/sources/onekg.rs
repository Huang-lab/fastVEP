//! 1000 Genomes population frequency parser.

use crate::common::AnnotationRecord;
use crate::fields::{Field, FieldType};
use crate::vcf::{self, Info, Records, VcfLine, VcfSource};
use crate::writer_v2::Osa2Metadata;
use anyhow::Result;
use std::collections::HashMap;
use std::io::BufRead;

const POPS: &[&str] = &["AFR", "AMR", "EAS", "EUR", "SAS"];

fn af_field(alias: &str, description: &str) -> Field {
    Field {
        field: alias.into(),
        alias: alias.into(),
        ftype: FieldType::Float,
        multiplier: 2_000_000,
        zigzag: false,
        missing_value: u32::MAX,
        missing_string: ".".into(),
        description: description.into(),
    }
}

/// Canonical 1000 Genomes `.osa2` field schema. Aliases match the JSON keys
/// the v1 builder emits (`allAf`, `<pop>Af`) and frequencies render in the same
/// scientific notation. Note that v2 quantizes each AF into a u32 column at a
/// fixed absolute resolution (`1 / AF_MULTIPLIER`), whereas v1 formats the raw
/// VCF float — so the two databases agree for every 1000G frequency (all well
/// above that resolution floor) but are not guaranteed byte-identical for
/// arbitrarily fine AFs. See gnomAD's `AF_MULTIPLIER` for the precision detail.
pub fn onekg_osa2_fields() -> Vec<Field> {
    let mut fields = vec![af_field("allAf", "Global allele frequency")];
    for pop in POPS {
        let lower = pop.to_lowercase();
        fields.push(af_field(
            &format!("{lower}Af"),
            &format!("{pop} allele frequency"),
        ));
    }
    fields
}

/// Standard 1000 Genomes `.osa2` metadata (mirrors the v1 header:
/// `json_key = "oneKg"`, allele-matched, non-positional).
pub fn onekg_osa2_metadata(assembly: &str) -> Osa2Metadata {
    Osa2Metadata {
        format_version: 2,
        name: "1000 Genomes".into(),
        version: "latest".into(),
        assembly: assembly.into(),
        json_key: "oneKg".into(),
        match_by_allele: true,
        is_array: false,
        is_positional: false,
        chunk_bits: 20,
        description: format!("1000 Genomes population frequencies for {assembly}"),
    }
}

/// Parse a 1000 Genomes sites-only VCF into sorted AnnotationRecords.
pub fn parse_onekg_vcf<R: BufRead>(
    reader: R,
    chrom_to_idx: &HashMap<String, u16>,
) -> Result<Vec<AnnotationRecord>> {
    // Phase 3 (GRCh37) names its per-population frequencies `EAS_AF`; the NYGC
    // high-coverage GRCh38 release names them `AF_EAS`. Reading only the first
    // spelling built a GRCh38 database whose population columns were all empty
    // (#133), which looks exactly like a population with no data.
    let keys = POPS
        .iter()
        .map(|pop| Population {
            phase3_key: format!("{pop}_AF"),
            nygc_key: format!("AF_{pop}"),
            alias: format!("{}Af", pop.to_lowercase()),
        })
        .collect();
    vcf::collect(reader, chrom_to_idx, OneKg(keys))
}

struct Population {
    phase3_key: String,
    nygc_key: String,
    alias: String,
}

struct OneKg(Vec<Population>);

impl VcfSource for OneKg {
    type Record = AnnotationRecord;
    const NAME: &'static str = "1000 Genomes";

    fn read(&mut self, line: &VcfLine<'_>, out: &mut Records<AnnotationRecord>) -> Result<()> {
        let info = Info::of(line.info);
        let mut frequencies = vec![("allAf", info.values("AF"))];
        for population in &self.0 {
            let key = if info.get(&population.phase3_key).is_some() {
                &population.phase3_key
            } else {
                &population.nygc_key
            };
            frequencies.push((&population.alias, info.values(key)));
        }
        for (i, allele) in line.alleles() {
            let parts: Vec<String> = frequencies
                .iter()
                .filter_map(|(alias, values)| {
                    let af = values.get(i)?.parse::<f64>().ok()?;
                    Some(format!("\"{alias}\":{af:.6e}"))
                })
                .collect();
            if !parts.is_empty() {
                out.push_json(line, allele, format!("{{{}}}", parts.join(",")));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn nygc_grch38_population_frequencies_are_read() {
        let vcf =
            "#h\nchr1\t10001\t.\tA\tG\t.\t.\tAF=0.15;AF_AFR=0.20;AF_EUR=0.10;AF_EUR_unrel=0.5;EAS_AF;AF_EAS=0.3\n";
        let mut m = HashMap::new();
        m.insert("chr1".to_string(), 0u16);
        let recs = parse_onekg_vcf(vcf.as_bytes(), &m).unwrap();
        assert!(recs[0].json.contains("\"afrAf\":2.0"), "{}", recs[0].json);
        assert!(recs[0].json.contains("\"eurAf\":1.0"), "{}", recs[0].json);
        // The other spelling without a value has nothing to read.
        assert!(recs[0].json.contains("\"easAf\":3.0"), "{}", recs[0].json);
    }

    #[test]
    fn test_parse_onekg() {
        let vcf = "#h\nchr1\t10001\t.\tA\tG\t.\t.\tAF=0.15;AFR_AF=0.20;EUR_AF=0.10\n";
        let mut m = HashMap::new();
        m.insert("chr1".into(), 0u16);
        let recs = parse_onekg_vcf(vcf.as_bytes(), &m).unwrap();
        assert_eq!(recs.len(), 1);
        assert!(recs[0].json.contains("\"allAf\":"));
        assert!(recs[0].json.contains("\"afrAf\":"));
    }

    #[test]
    fn test_onekg_osa2_bridge_encodes_values() {
        let vcf = "#h\nchr1\t10001\t.\tA\tG\t.\t.\tAF=0.15;AFR_AF=0.20;EUR_AF=0.10\n";
        let mut m = HashMap::new();
        m.insert("chr1".into(), 0u16);
        let recs = parse_onekg_vcf(vcf.as_bytes(), &m).unwrap();
        let fields = onekg_osa2_fields();
        let o = crate::writer_v2::osa2_record_from_v1(&recs[0], "chr1".into(), &fields).unwrap();

        let idx = |alias: &str| fields.iter().position(|f| f.alias == alias).unwrap();
        assert_eq!(
            o.values[idx("allAf")],
            fields[idx("allAf")].encode_float(0.15)
        );
        assert_eq!(
            o.values[idx("afrAf")],
            fields[idx("afrAf")].encode_float(0.20)
        );
        assert_eq!(
            o.values[idx("eurAf")],
            fields[idx("eurAf")].encode_float(0.10)
        );
        // Populations absent from the record encode as the missing sentinel.
        assert_eq!(o.values[idx("amrAf")], u32::MAX);
        assert_eq!(o.values[idx("sasAf")], u32::MAX);
    }
}
