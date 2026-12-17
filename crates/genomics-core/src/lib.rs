//! `genomics-core`: pure-Rust low-level genomics primitives shared across `Spurfowl`, `Loris`,
//! `Drongo`, and `Langur`.
//!
//! Safety guarantee: `#![deny(unsafe_code)]` crate-wide, with `#[allow(unsafe_code)]` scoped
//! **exclusively** to the single read-only `memmap2::Mmap::map` inside [`container::ReadOnlyMmap`],
//! allowing every downstream crate and binary to enforce `#![forbid(unsafe_code)]`.

#![deny(unsafe_code)]

pub mod adapter;
pub mod bloom;
pub mod container;
pub mod error;
pub mod gotoh;
pub mod io;
pub mod seq;
pub mod stats;
pub mod types;
pub mod umi;

pub use error::{CoreError, Result};
pub use types::{CellLineGenotype, MicrobialCategory};
