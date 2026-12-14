//! stratum-viz: figures are plain SVG strings, produced deterministically.
//!
//! No canvas, no GPU required for publication output: the same SVG feeds
//! the interactive viewer, the paper (typst embeds SVG natively) and the
//! receipt chain (the figure digest pins the exact bytes).

pub mod charts;
pub mod svg;

/// Okabe–Ito colorblind-safe qualitative palette.
pub const PALETTE: [&str; 8] = [
    "#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#333333",
];

pub fn color(i: usize) -> &'static str {
    PALETTE[i % PALETTE.len()]
}

/// Deterministic float format used everywhere in figures.
pub fn fmt(value: f64) -> String {
    if value == value.trunc() && value.abs() < 1e15 {
        format!("{}", value as i64)
    } else {
        format!("{value:.4}")
    }
}