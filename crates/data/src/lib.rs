//! stratum-data: the layer registry.
//!
//! Two source kinds, one typed result:
//! - `Bundled` datasets ship inside the binary (no install ritual, the
//!   complaint that killed palikoi's first impression);
//! - `Live` sources are fetched over HTTPS and cached under a SHA-256 pin,
//!   so a study replays offline and every layer carries provenance.

pub mod live;

use serde::{Deserialize, Serialize};

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct Point {
    pub lat: f64,
    pub lon: f64,
    pub label: String,
    pub magnitude: Option<f64>,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct Polyline {
    pub label: String,
    pub points: Vec<(f64, f64)>,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct LayerData {
    pub layer_id: String,
    pub title: String,
    pub citation: String,
    pub sha256: String,
    pub points: Vec<Point>,
    pub polylines: Vec<Polyline>,
}

/// Bundled datasets compiled into the binary.
pub const VOLCANOES_TSV: &str = include_str!("../../../assets/volcanoes.tsv");
pub const PLATE_BOUNDARIES: &str = include_str!("../../../assets/plate-boundaries.txt");
pub const TOLUCA_TAB: &str = include_str!("../../../assets/857521.tab");

pub fn bundled_layer(name: &str) -> Result<LayerData, String> {
    match name {
        "volcanoes" => {
            let mut points = Vec::new();
            for (i, line) in VOLCANOES_TSV.lines().enumerate() {
                let mut cols = line.split('\t');
                let (Some(label), Some(lat), Some(lon)) = (cols.next(), cols.next(), cols.next())
                else {
                    continue;
                };
                let lat = lat.trim().parse::<f64>().map_err(|e| format!("line {i}: {e}"))?;
                let lon = lon.trim().parse::<f64>().map_err(|e| format!("line {i}: {e}"))?;
                points.push(Point {
                    lat,
                    lon,
                    label: label.to_string(),
                    magnitude: None,
                });
            }
            Ok(LayerData {
                layer_id: "volcanoes".into(),
                title: "Holocene volcanoes".into(),
                citation: "Smithsonian Institution Global Volcanism Program (bundled edition)".into(),
                sha256: stratum_core::receipt::sha256_hex(VOLCANOES_TSV.as_bytes()),
                points,
                polylines: Vec::new(),
            })
        }
        "plate-boundaries" => {
            let mut polylines = Vec::new();
            let mut current: Vec<(f64, f64)> = Vec::new();
            let mut index = 0;
            for line in PLATE_BOUNDARIES.lines() {
                let line = line.trim();
                if line == ">" {
                    if current.len() > 1 {
                        polylines.push(Polyline {
                            label: format!("boundary-{}", index),
                            points: std::mem::take(&mut current),
                        });
                        index += 1;
                    }
                    continue;
                }
                let mut it = line.split(',');
                if let (Some(a), Some(b)) = (it.next(), it.next()) {
                    if let (Ok(lat), Ok(lon)) = (a.trim().parse::<f64>(), b.trim().parse::<f64>())
                    {
                        current.push((lat, lon));
                    }
                }
            }
            if current.len() > 1 {
                polylines.push(Polyline {
                    label: format!("boundary-{}", index),
                    points: current,
                });
            }
            Ok(LayerData {
                layer_id: "plate-boundaries".into(),
                title: "Plate boundaries (Bird 2003)".into(),
                citation: "Bird, P. (2003), Geochemistry, Geophysics, Geosystems (bundled edition)".into(),
                sha256: stratum_core::receipt::sha256_hex(PLATE_BOUNDARIES.as_bytes()),
                points: Vec::new(),
                polylines,
            })
        }
        other => Err(format!("unknown bundled dataset {other}")),
    }
}

/// Resolve a study layer spec into typed data.
pub fn load_layer(spec: &stratum_core::types::LayerSpec) -> Result<LayerData, String> {
    use stratum_core::types::LayerSource;
    match &spec.source {
        LayerSource::Bundled { name } => {
            let mut data = bundled_layer(name)?;
            data.layer_id = spec.id.clone();
            Ok(data)
        }
        LayerSource::Live { url, .. } => {
            let bytes = live::fetch_cached(url)?;
            let mut data = live::parse_geojson(&bytes)?;
            data.layer_id = spec.id.clone();
            data.title = spec.title.clone();
            data.citation = spec.citation.clone();
            Ok(data)
        }
    }
}