//! fastSA: Supplementary annotation format for fastVEP.
//!
//! Two format generations:
//! - **v1 (.osa)**: Zstd block-compressed with per-entry JSON strings (see [`reader`])
//! - **v2 (.osa2)**: ZIP-based chunked format with Var32 encoding, parallel
//!   u32 value arrays and delta encoding (echtvar-inspired; see [`reader_v2`])
//!
//! The decompressed blocks of either are kept in a cache with a budget in bytes, one for all the
//! files of the format that are open (`block_cache`).
//!
//! Additional formats:
//! - **`.osi`** — Interval-level annotations (SV databases, regulatory regions)
//! - **`.oga`** — Gene-level annotations (OMIM, pLI scores, ClinGen)

pub mod block;
mod block_cache;
pub mod chunk;
pub mod common;
pub mod custom;
pub mod extra_info;
pub mod fields;
pub mod gene;
pub mod index;
pub mod interval;
pub mod kmer16;
mod payload;
pub mod reader;
pub mod reader_v2;
pub mod sources;
mod survey;
pub mod var32;
mod vcf;
pub mod writer;
pub mod writer_v2;
pub mod zigzag;
mod zipdir;
