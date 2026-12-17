//! Error types for `genomics-anno`.

use std::path::PathBuf;
use thiserror::Error;

/// Result alias for `genomics-anno`.
pub type Result<T> = std::result::Result<T, AnnoError>;

/// Errors produced by companion annotation DB I/O and GTF/ORF annotation.
#[derive(Debug, Error)]
pub enum AnnoError {
    /// Wrapper around a [`genomics_core::CoreError`].
    #[error(transparent)]
    Core(#[from] genomics_core::CoreError),

    /// Unscoped I/O error.
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    /// Path-scoped I/O error.
    #[error("I/O error for {path}: {source}")]
    IoPath {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    /// Corrupted, truncated, or incompatible `.gann` / `.lann` / `.sann` companion DB.
    #[error("invalid annotation DB: {0}")]
    InvalidAnn(String),

    /// Malformed or unreadable GTF2.2 annotation file.
    #[error("invalid GTF annotation: {0}")]
    InvalidGtf(String),
}

impl AnnoError {
    /// Construct a path-scoped I/O error.
    pub fn io_path(path: impl Into<PathBuf>, source: std::io::Error) -> Self {
        Self::IoPath {
            path: path.into(),
            source,
        }
    }
}
