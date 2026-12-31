//! Gene-level annotation reader/writer (.oga files).
//!
//! Used for gene-keyed databases (OMIM, gnomAD gene scores, ClinGen).
//! Annotations are looked up by gene symbol.

use crate::common::{GeneRecord, OGA_MAGIC};
use crate::payload;
use anyhow::Result;
use fastvep_cache::annotation::GeneAnnotationProvider;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::io::{Read, Write};

/// Header for .oga files.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeneHeader {
    pub schema_version: u16,
    pub json_key: String,
    pub name: String,
    pub version: String,
    pub assembly: String,
}

/// In-memory gene annotation database loaded from an .oga file.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeneIndex {
    pub header: GeneHeader,
    /// Gene symbol -> list of JSON annotations.
    #[serde(serialize_with = "payload::in_key_order")]
    pub genes: HashMap<String, Vec<String>>,
}

impl GeneIndex {
    /// Create a new empty gene index.
    pub fn new(header: GeneHeader) -> Self {
        Self {
            header,
            genes: HashMap::new(),
        }
    }

    /// Add a gene record.
    pub fn add(&mut self, record: GeneRecord) {
        self.genes
            .entry(record.gene_symbol)
            .or_default()
            .push(record.json);
    }

    /// Look up annotations for a gene symbol.
    pub fn get(&self, gene_symbol: &str) -> Option<&Vec<String>> {
        self.genes.get(gene_symbol)
    }

    /// Number of genes in the index.
    pub fn gene_count(&self) -> usize {
        self.genes.len()
    }

    /// Whether the index holds no gene: a build that found nothing to write.
    pub fn is_empty(&self) -> bool {
        self.genes.is_empty()
    }

    /// Serialize to a writer.
    pub fn write_to<W: Write>(&self, writer: &mut W) -> Result<()> {
        payload::write(writer, OGA_MAGIC, self)
    }

    /// Deserialize from a reader.
    pub fn read_from<R: Read>(reader: &mut R) -> Result<Self> {
        payload::read(reader, OGA_MAGIC, ".oga")
    }
}

impl GeneAnnotationProvider for GeneIndex {
    fn name(&self) -> &str {
        &self.header.name
    }

    fn json_key(&self) -> &str {
        &self.header.json_key
    }

    fn annotate_gene(&self, gene_symbol: &str) -> Result<Option<String>> {
        match self.genes.get(gene_symbol) {
            Some(jsons) if jsons.len() == 1 => Ok(Some(jsons[0].clone())),
            Some(jsons) => {
                // Multiple annotations: return as JSON array
                let array = format!("[{}]", jsons.join(","));
                Ok(Some(array))
            }
            None => Ok(None),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::SCHEMA_VERSION;

    #[test]
    fn test_gene_round_trip() {
        let header = GeneHeader {
            schema_version: SCHEMA_VERSION,
            json_key: "omim".into(),
            name: "OMIM".into(),
            version: "2024-01".into(),
            assembly: "GRCh38".into(),
        };

        let mut index = GeneIndex::new(header);
        index.add(GeneRecord {
            gene_symbol: "BRCA1".into(),
            json: r#"{"mim":113705}"#.into(),
        });
        index.add(GeneRecord {
            gene_symbol: "TP53".into(),
            json: r#"{"mim":191170}"#.into(),
        });

        assert_eq!(index.gene_count(), 2);

        // Serialize and deserialize
        let mut buf = Vec::new();
        index.write_to(&mut buf).unwrap();
        let loaded = GeneIndex::read_from(&mut std::io::Cursor::new(buf)).unwrap();

        assert_eq!(loaded.header.json_key, "omim");
        assert_eq!(loaded.gene_count(), 2);
        assert_eq!(loaded.get("BRCA1").unwrap().len(), 1);
    }

    /// The same genes, added in a different order to an index of their own, are the same file. Every `HashMap`
    /// starts from its own random state, so two maps of 200 genes iterate them in the same order with a
    /// negligible probability, and a writer that iterates one fails this.
    #[test]
    fn test_gene_file_is_the_same_bytes_whatever_the_order_the_genes_were_added_in() {
        let header = || GeneHeader {
            schema_version: SCHEMA_VERSION,
            json_key: "omim".into(),
            name: "OMIM".into(),
            version: "1.0".into(),
            assembly: "GRCh38".into(),
        };
        let record = |i: usize, part: usize| GeneRecord {
            gene_symbol: format!("GENE{i}"),
            json: format!(r#"{{"part":{part}}}"#),
        };
        let mut forward = GeneIndex::new(header());
        let mut backward = GeneIndex::new(header());
        for i in 0..200 {
            forward.add(record(i, 1));
            forward.add(record(i, 2));
        }
        for i in (0..200).rev() {
            backward.add(record(i, 1));
            backward.add(record(i, 2));
        }
        let (mut a, mut b) = (Vec::new(), Vec::new());
        forward.write_to(&mut a).unwrap();
        backward.write_to(&mut b).unwrap();
        assert_eq!(a, b);

        // The order of the annotations of one gene is the order they were added in, and is kept.
        let loaded = GeneIndex::read_from(&mut std::io::Cursor::new(a)).unwrap();
        assert_eq!(loaded.gene_count(), 200);
        assert_eq!(
            loaded.get("GENE7").unwrap(),
            &vec![r#"{"part":1}"#.to_string(), r#"{"part":2}"#.to_string()]
        );
    }

    #[test]
    fn test_gene_provider() {
        let header = GeneHeader {
            schema_version: SCHEMA_VERSION,
            json_key: "omim".into(),
            name: "OMIM".into(),
            version: "1.0".into(),
            assembly: "GRCh38".into(),
        };

        let mut index = GeneIndex::new(header);
        index.add(GeneRecord {
            gene_symbol: "BRCA1".into(),
            json: r#"{"mim":113705}"#.into(),
        });

        let result = index.annotate_gene("BRCA1").unwrap();
        assert!(result.is_some());
        assert!(result.unwrap().contains("113705"));

        let result = index.annotate_gene("NONEXISTENT").unwrap();
        assert!(result.is_none());
    }
}
