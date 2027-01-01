//! The data type of a gene-level annotation.
//!
//! It lives in fastvep-core so that fastvep-io can carry it and
//! fastvep-classification can read it without either knowing of the other.

/// A collected gene-level annotation ready for output.
#[derive(Debug, Clone)]
pub struct GeneAnnotation {
    /// The gene symbol this annotation applies to.
    pub gene_symbol: String,
    /// The JSON key (e.g., "omim").
    pub json_key: String,
    /// The pre-serialized JSON string.
    pub json_string: String,
}
