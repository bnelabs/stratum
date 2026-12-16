//! stratum-data: the layer registry.
//!
//! Two source kinds, one typed result:
//! - `Bundled` datasets ship inside the binary (no install ritual, the
//!   complaint that killed palikoi's first impression);
//! - `Live` sources are fetched over HTTPS and cached under a SHA-256 pin,
//!   so a study replays offline and every layer carries provenance.

pub mod cog;
pub mod deflate;
pub mod eonet;
pub mod gibs;
pub mod live;
pub mod stac;
pub mod terrain;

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
    /// hillshaded raster PNG for Terrarium sources; written to the bundle as
    /// a side file, so it is skipped in the layer JSON
    #[serde(default, skip)]
    pub raster_png: Vec<u8>,
}

/// Extract the host from a URL, for display.
fn url_host(url: &str) -> String {
    let rest = url.split_once("//").map(|(_, r)| r).unwrap_or(url);
    rest.split(['/', ':']).next().unwrap_or(rest).to_string()
}

/// The (source, endpoint, license) provenance metadata for a layer source.
///
/// This travels with the layer into the pinned bundle JSON, the packed viewer
/// bundle and the viewers, so a reader can see where a dataset came from and
/// on what terms — the "all meta details" half of keeping every public data
/// source inside the app instead of sending the reader to its website.
pub fn source_meta(source: &stratum_core::types::LayerSource) -> (String, String, String) {
    use stratum_core::types::LayerSource as S;
    match source {
        S::Bundled { name } => (
            format!("bundled catalogue ({name})"),
            format!("asset {name} compiled into the binary"),
            "bundled for offline use; see the catalogue's own terms".to_string(),
        ),
        S::Live { url, format } => (
            format!("live API {}", url_host(url)),
            url.clone(),
            format!("public {format} API; see provider terms"),
        ),
        S::CogDem { url, .. } => (
            "Copernicus DEM GLO-30 (AWS Open Data)".to_string(),
            url.clone(),
            "Copernicus DEM / ESA — open access".to_string(),
        ),
        S::Terrarium { .. } => (
            "AWS Terrain Tiles (Terrarium), SRTM30 hillshade".to_string(),
            "https://s3.amazonaws.com/elevation-tiles-prod/terrarium".to_string(),
            "public domain (SRTM elevation)".to_string(),
        ),
        S::GibsImagery { .. } => (
            "NASA GIBS (EOSDIS) truecolor imagery".to_string(),
            "https://gibs.earthdata.nasa.gov".to_string(),
            "NASA imagery — public domain".to_string(),
        ),
    }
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
                raster_png: Vec::new(),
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
                raster_png: Vec::new(),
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
        LayerSource::Live { url, format } => {
            let mut data = if format.starts_with("macrostrat") {
                live::parse_macrostrat(url)?
            } else if format.starts_with("eonet") {
                let events = eonet::fetch_volcano_events(url)?;
                let points = events
                    .into_iter()
                    .map(|e| crate::Point {
                        lat: e.lat,
                        lon: e.lon,
                        label: format!("{} ({})", e.title, e.date),
                        magnitude: None,
                    })
                    .collect();
                crate::LayerData {
                    layer_id: spec.id.clone(),
                    title: spec.title.clone(),
                    citation: spec.citation.clone(),
                    sha256: stratum_core::receipt::sha256_hex(url.as_bytes()),
                    points,
                    polylines: Vec::new(),
                    raster_png: Vec::new(),
                }
            } else {
                let bytes = live::fetch_cached(url)?;
                live::parse_geojson(&bytes)?
            };
            data.layer_id = spec.id.clone();
            data.title = spec.title.clone();
            data.citation = spec.citation.clone();
            Ok(data)
        }
        LayerSource::GibsImagery { west, south, east, north, zoom, date } => {
            let png = gibs::build(&gibs::GibsRequest {
                west: *west,
                south: *south,
                east: *east,
                north: *north,
                zoom: *zoom,
                date: date.clone(),
            })?;
            let sha256 = stratum_core::receipt::sha256_hex(&png);
            Ok(LayerData {
                layer_id: spec.id.clone(),
                title: spec.title.clone(),
                citation: spec.citation.clone(),
                sha256,
                points: Vec::new(),
                polylines: Vec::new(),
                raster_png: png,
            })
        }
        LayerSource::CogDem {
            west,
            south,
            east,
            north,
            url,
        } => {
            let (png, min, max) =
                cog::build_png(url, *west, *south, *east, *north, 96)?;
            let sha256 = stratum_core::receipt::sha256_hex(&png);
            Ok(LayerData {
                layer_id: spec.id.clone(),
                title: spec.title.clone(),
                citation: format!(
                    "{} (elevation {:.0}..{:.0} m, Copernicus DEM GLO-30 COG)",
                    spec.citation, min, max
                ),
                sha256,
                points: Vec::new(),
                polylines: Vec::new(),
                raster_png: png,
            })
        }
        LayerSource::Terrarium { west, south, east, north, .. } => {
            // 96 columns across the bbox: ~15 km spacing at European
            // latitudes, i.e. 81 batched SRTM queries, cached thereafter.
            let png = terrain::build(&terrain::TerrainRequest {
                west: *west,
                south: *south,
                east: *east,
                north: *north,
                grid: 96,
            })?;
            let sha256 = stratum_core::receipt::sha256_hex(&png);
            Ok(LayerData {
                layer_id: spec.id.clone(),
                title: spec.title.clone(),
                citation: spec.citation.clone(),
                sha256,
                points: Vec::new(),
                polylines: Vec::new(),
                raster_png: png,
            })
        }
    }
}