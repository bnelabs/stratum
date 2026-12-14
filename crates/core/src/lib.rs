//! stratum-core: study-graph contracts, provenance receipts, and numerics.
//!
//! Design rules (inherited from the palikoi review, improved):
//! - every computation emits a receipt whose SHA-256 pins its inputs and outputs;
//! - every figure and every paper number is traceable to a receipt;
//! - no global state, deterministic outputs for deterministic inputs.

pub mod receipt;
pub mod solver;
pub mod thermo;
pub mod types;

pub use types::*;