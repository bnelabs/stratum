//! The study graph: a versioned, replayable document that ties layers,
//! calculations, figures and paper prose together. Any AI harness can read
//! and write this file; the engine only ever executes what it contains.

use serde::{Deserialize, Serialize};

pub const STUDY_FORMAT: &str = "stratum-study/1";

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct StudyDoc {
    pub format: String,
    pub title: String,
    pub abstract_text: String,
    pub authors: Vec<String>,
    pub layers: Vec<LayerSpec>,
    pub analyses: Vec<Analysis>,
    pub figures: Vec<FigureSpec>,
    pub paper: PaperSpec,
}

/// A data layer the study may query. `Bundled` ships with the binary;
/// `Live` is fetched on demand and cached with a SHA-256 pin.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub enum LayerSource {
    Bundled { name: String },
    Live { url: String, format: String },
    /// Cloud-Optimized GeoTIFF read by range requests and stretched to a
    /// greyscale backdrop (Copernicus DEM and friends).
    CogDem {
        west: f64,
        south: f64,
        east: f64,
        north: f64,
        url: String,
    },
    /// Terrarium elevation tiles resampled to a hillshaded raster backdrop.
    Terrarium {
        west: f64,
        south: f64,
        east: f64,
        north: f64,
        zoom: u8,
    },
    /// NASA GIBS truecolor satellite imagery tiles (public, no API key).
    GibsImagery {
        west: f64,
        south: f64,
        east: f64,
        north: f64,
        zoom: u8,
        date: String,
    },
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct LayerSpec {
    pub id: String,
    pub title: String,
    pub source: LayerSource,
    /// Free-form provenance note carried into the paper.
    pub citation: String,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct PtPath {
    pub p_min_kbar: f64,
    pub p_max_kbar: f64,
    pub t_min_c: f64,
    pub t_max_c: f64,
    pub steps: usize,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WholeRockAssay {
    pub name: String,
    /// Oxide wt%, keys must be a subset of stratum_core::thermo::OXIDES.
    pub oxides_wt_pct: Vec<(String, f64)>,
    pub citation: String,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
#[serde(tag = "kind", rename_all = "kebab-case")]
pub enum Analysis {
    /// Whole-rock Gibbs equilibrium sampled along a P-T path.
    WholeRockPt {
        id: String,
        label: String,
        assay: WholeRockAssay,
        path: PtPath,
    },
}

#[derive(Serialize, Deserialize, Clone, Debug)]
#[serde(tag = "kind", rename_all = "kebab-case")]
pub enum FigureSpec {
    /// Multi-series line chart with optional error bars.
    LineChart {
        id: String,
        title: String,
        x_label: String,
        y_label: String,
        /// analysis id whose result feeds the chart
        from: String,
        /// series selectors, e.g. "phase:pl" or "oxide:SiO2"
        series: Vec<String>,
    },
    /// Equirectangular map panel with points/lines from layers.
    MapPanel {
        id: String,
        title: String,
        west: f64,
        south: f64,
        east: f64,
        north: f64,
        layers: Vec<String>,
        /// optional layer id whose raster is drawn as the backdrop
        #[serde(default)]
        backdrop: Option<String>,
    },
}

impl FigureSpec {
    pub fn id(&self) -> &str {
        match self {
            FigureSpec::LineChart { id, .. } => id,
            FigureSpec::MapPanel { id, .. } => id,
        }
    }
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct PaperSpec {
    pub template: String,
    pub references: Vec<RefEntry>,
    pub out_name: String,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct RefEntry {
    pub key: String,
    pub citation: String,
    pub doi: Option<String>,
}

impl StudyDoc {
    pub fn load(path: &std::path::Path) -> Result<Self, String> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| format!("read {}: {e}", path.display()))?;
        let doc: StudyDoc = serde_json::from_str(&text)
            .map_err(|e| format!("parse {}: {e}", path.display()))?;
        if doc.format != STUDY_FORMAT {
            return Err(format!(
                "unsupported study format {}",
                doc.format
            ));
        }
        Ok(doc)
    }

    pub fn save(&self, path: &std::path::Path) -> Result<(), String> {
        let text = serde_json::to_string_pretty(self).map_err(|e| e.to_string())?;
        std::fs::write(path, text).map_err(|e| format!("write {}: {e}", path.display()))
    }
}