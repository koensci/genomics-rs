//! `genomics-qc`: assay-agnostic pure-Rust (`#![forbid(unsafe_code)]`) sample authentication,
//! contamination screening, and genetic sex QC shared across `Spurfowl`, `Loris`, and `Drongo`.
//!
//! Depends **only** on `genomics-core` (strictly acyclic DAG; zero dependency on `genomics-anno`).

#![forbid(unsafe_code)]

pub mod cohort;
pub mod error;
pub mod fastq_qc;
pub mod fingerprint;
pub mod microbial;
pub mod passthrough;
pub mod sex;
pub mod vector_cassettes;

pub use error::{QcError, Result};
