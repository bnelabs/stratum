//! The bundled vertical slice: Etna region map with live seismicity and
//! bundled catalogues, coupled to a whole-rock equilibrium simulation of the
//! published Nevado de Toluca assay, ending in a typst paper.

use stratum_core::types::*;

/// Resolve the newest Sentinel-2 L2A red-band (B04) cloud-optimized GeoTIFF
/// over the Etna bbox through the Element 84 Earth Search STAC API, falling
/// back to a pinned URL if the search is unreachable.
fn sentinel_b04_href() -> String {
    const FALLBACK: &str = "https://sentinel-cogs.s3.us-west-2.amazonaws.com/sentinel-s2-l2a-cogs/33/S/VB/2026/12/S2C_33SVB_20261214_0_L2A/B04.tif";
    match stratum_data::stac::search(
        stratum_data::stac::DEFAULT_ENDPOINT,
        14.5,
        37.5,
        15.2,
        38.0,
        Some("sentinel-2-c1-l2a"),
        3,
    ) {
        Ok(items) => items
            .iter()
            .find_map(|it| {
                it.assets
                    .iter()
                    .find(|(k, _)| k == "B04" || k == "red")
                    .map(|(_, href)| href.clone())
            })
            .unwrap_or_else(|| FALLBACK.to_string()),
        Err(_) => FALLBACK.to_string(),
    }
}

pub fn study() -> StudyDoc {
    StudyDoc {
        format: STUDY_FORMAT.into(),
        title: "From map to mineral: a coupled seismicity–equilibrium study of Etna and Nevado de Toluca".into(),
        abstract_text: "This study combines live USGS seismicity, a bundled Holocene volcano catalogue and plate-boundary geometry on a single map panel, and couples them to two whole-rock Gibbs equilibrium paths: the published Nevado de Toluca XRF assay (Cai et al., 2016) and a hydrous basaltic bulk melted from 800 to 1300 C at 5 kbar with asymmetric van-Laar solution models and a real silicate-liquid activity model (plagioclase, clinopyroxene, olivine, garnet, biotite, melt). Every number below is traceable to a pinned computation receipt in the study bundle.".into(),
        authors: vec!["stratum demonstration harness".into()],
        layers: vec![
            LayerSpec {
                id: "volcanoes".into(),
                title: "Holocene volcanoes".into(),
                source: LayerSource::Bundled { name: "volcanoes".into() },
                citation: "Smithsonian Institution Global Volcanism Program (bundled edition)".into(),
            },
            LayerSpec {
                id: "plate-boundaries".into(),
                title: "Plate boundaries".into(),
                source: LayerSource::Bundled { name: "plate-boundaries".into() },
                citation: "Bird, P. (2003), G3 (bundled edition)".into(),
            },
            LayerSpec {
                id: "gibs-truecolor".into(),
                title: "MODIS Terra truecolor (NASA GIBS)".into(),
                source: LayerSource::GibsImagery {
                    west: 8.0,
                    south: 30.0,
                    east: 24.0,
                    north: 44.0,
                    zoom: 6,
                    date: "2024-06-01".into(),
                },
                citation: "NASA GIBS, MODIS Terra Corrected Reflectance True Color, public WMTS (no API key)".into(),
            },
            LayerSpec {
                id: "terrain-etna".into(),
                title: "terrain hillshade (Terrarium DEM)".into(),
                source: LayerSource::Terrarium {
                    west: 8.0,
                    south: 30.0,
                    east: 24.0,
                    north: 44.0,
                    zoom: 6,
                },
                citation: "Mapzen/AWS elevation-tiles-prod Terrarium DEM (public S3, zoom 6)".into(),
            },
            LayerSpec {
                id: "cog-s2-etna".into(),
                title: "Sentinel-2 red band via COG range reads".into(),
                source: LayerSource::CogDem {
                    west: 14.5,
                    south: 37.5,
                    east: 15.2,
                    north: 38.0,
                    url: sentinel_b04_href(),
                },
                citation: "Copernicus Sentinel-2 L2A (EU/ESA) cloud-optimized GeoTIFF: the STAC item for the study bbox is resolved live through Element 84 Earth Search, then the B04 band is read over HTTPS range requests (no full download)".into(),
            },
            LayerSpec {
                id: "cog-dem-glo30".into(),
                title: "Copernicus GLO-30 DEM via COG range reads".into(),
                source: LayerSource::CogDem {
                    west: 14.5,
                    south: 37.5,
                    east: 15.0,
                    north: 38.0,
                    url: "https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N37_00_E014_00_DEM/Copernicus_DSM_COG_10_N37_00_E014_00_DEM.tif".into(),
                },
                citation: "Copernicus DEM GLO-30 (EU/ESA) cloud-optimized GeoTIFF, AWS Open Data tile Copernicus_DSM_COG_10_N37_00_E014_00_DEM: float32 tiled COG whose libtiff floating-point predictor (tag 317=3) is undone in-process, read over HTTPS range requests (no full download)".into(),
            },
            LayerSpec {
                id: "eonet-volcanoes".into(),
                title: "open volcano events (NASA EONET)".into(),
                source: LayerSource::Live {
                    url: "https://eonet.gsfc.nasa.gov/api/v3/events?category=volcanoes&status=open&limit=250".into(),
                    format: "eonet".into(),
                },
                citation: "NASA EONET v3 open-event feed (volcano category), fetched live and cached".into(),
            },
            LayerSpec {
                id: "etna-seismicity".into(),
                title: "USGS earthquakes M2+ near Etna since 2020".into(),
                source: LayerSource::Live {
                    url: stratum_data::live::usgs_eq_query(37.748, 14.999, 200.0, "2020-01-01"),
                    format: "geojson".into(),
                },
                citation: "USGS National Earthquake Information Center, FDSN web service".into(),
            },
        ],
        analyses: vec![Analysis::WholeRockPt {
            id: "toluca-pt".into(),
            label: "Toluca whole-rock equilibrium".into(),
            assay: WholeRockAssay {
                name: "Nevado de Toluca EA1".into(),
                oxides_wt_pct: vec![
                    ("SiO2".to_string(), 64.8),
                    ("Al2O3".to_string(), 15.8),
                    ("CaO".to_string(), 4.6),
                    ("MgO".to_string(), 3.0),
                    ("FeO".to_string(), 4.66),
                    ("K2O".to_string(), 2.0),
                    ("Na2O".to_string(), 4.1),
                    ("H2O".to_string(), 3.0),
                ],
                citation: "Cai et al. (2016), PANGAEA doi:10.58052/CAI000001, total-iron basis, Fe3+/FeT=0.10; TiO2 and Cr2O3 omitted outside the stratum oxide basis".into(),
            },
            path: PtPath {
                p_min_kbar: 4.0,
                p_max_kbar: 8.0,
                t_min_c: 500.0,
                t_max_c: 1000.0,
                steps: 24,
            },
        },
        Analysis::WholeRockPt {
            id: "basalt-melt".into(),
            label: "hydrous basalt melting path".into(),
            assay: WholeRockAssay {
                name: "hydrous basalt (MORB-like, 2.2 wt% H2O)".into(),
                oxides_wt_pct: vec![
                    ("SiO2".to_string(), 50.5),
                    ("Al2O3".to_string(), 14.5),
                    ("CaO".to_string(), 11.0),
                    ("MgO".to_string(), 9.0),
                    ("FeO".to_string(), 10.0),
                    ("Na2O".to_string(), 2.6),
                    ("K2O".to_string(), 0.2),
                    ("H2O".to_string(), 2.2),
                ],
                citation: "synthetic MORB-like bulk with 2.2 wt% H2O; stratum internal calibration".into(),
            },
            path: PtPath {
                p_min_kbar: 5.0,
                p_max_kbar: 5.0,
                t_min_c: 800.0,
                t_max_c: 1300.0,
                steps: 24,
            },
        }],
        figures: vec![
            FigureSpec::MapPanel {
                id: "fig-map".into(),
                title: "Etna region: seismicity, volcanoes and plate boundaries".into(),
                west: 8.0,
                south: 30.0,
                east: 24.0,
                north: 44.0,
                layers: vec![
                    "etna-seismicity".into(),
                    "volcanoes".into(),
                    "plate-boundaries".into(),
                ],
                backdrop: Some("terrain-etna".into()),
            },
            FigureSpec::MapPanel {
                id: "fig-sat".into(),
                title: "MODIS truecolor backdrop with live Etna seismicity".into(),
                west: 8.0,
                south: 30.0,
                east: 24.0,
                north: 44.0,
                layers: vec!["etna-seismicity".into()],
                backdrop: Some("gibs-truecolor".into()),
            },
            FigureSpec::MapPanel {
                id: "fig-cog".into(),
                title: "Sentinel-2 COG backdrop with live seismicity and open EONET volcano events".into(),
                west: 14.2,
                south: 37.3,
                east: 15.4,
                north: 38.2,
                layers: vec!["etna-seismicity".into(), "eonet-volcanoes".into()],
                backdrop: Some("cog-s2-etna".into()),
            },
            FigureSpec::MapPanel {
                id: "fig-dem".into(),
                title: "Copernicus GLO-30 DEM backdrop (COG range reads, FP predictor)".into(),
                west: 14.4,
                south: 37.4,
                east: 15.1,
                north: 38.1,
                layers: vec!["etna-seismicity".into()],
                backdrop: Some("cog-dem-glo30".into()),
            },
            FigureSpec::LineChart {
                id: "fig-phases".into(),
                title: "Toluca whole-rock: stable phase amounts along the path".into(),
                x_label: "temperature (°C)".into(),
                y_label: "moles per 100 g rock".into(),
                from: "toluca-pt".into(),
                series: vec![
                    "phase:feldspar".into(),
                    "phase:clinopyroxene".into(),
                    "phase:quartz".into(),
                    "phase:sillimanite".into(),
                    "phase:garnet".into(),
                    "phase:biotite".into(),
                ],
            },
            FigureSpec::LineChart {
                id: "fig-melt".into(),
                title: "hydrous basalt at 5 kbar: melt fraction along the path".into(),
                x_label: "temperature (°C)".into(),
                y_label: "melt wt% per 100 g".into(),
                from: "basalt-melt".into(),
                series: vec!["derived:melt_wt_pct".into()],
            },
            FigureSpec::LineChart {
                id: "fig-an".into(),
                title: "plagioclase composition (anorthite mol%) along the path".into(),
                x_label: "temperature (°C)".into(),
                y_label: "anorthite (mol%)".into(),
                from: "basalt-melt".into(),
                series: vec!["derived:an_pct".into()],
            },
        ],
        paper: PaperSpec {
            template: "journal-a4".into(),
            out_name: "paper.pdf".into(),
            references: vec![
                RefEntry {
                    key: "cai2016".into(),
                    citation: "Cai, Y., LaGatta, A., Goldstein, S. L., Langmuir, C. H., Gómez-Tuena, A., Martín-del Pozzo, A. L., Carrasco-Núñez, G. (2016): Elements, Neodymium and Hafnium analysis on lavas from Nevado de Toluca. PANGAEA. doi:10.58052/CAI000001".into(),
                    doi: Some("10.58052/CAI000001".into()),
                },
                RefEntry {
                    key: "bird2003".into(),
                    citation: "Bird, P. (2003): An updated digital model of plate boundaries. Geochemistry, Geophysics, Geosystems 4(3). doi:10.1029/2001GC000252".into(),
                    doi: Some("10.1029/2001GC000252".into()),
                },
                RefEntry {
                    key: "usgs2024".into(),
                    citation: "USGS National Earthquake Information Center (2024): FDSN web service earthquake catalog. https://earthquake.usgs.gov/fdsnws".into(),
                    doi: None,
                },
                RefEntry {
                    key: "gibs".into(),
                    citation: "NASA GIBS (2024): MODIS Terra Corrected Reflectance True Color imagery via public WMTS. https://gibs.earthdata.nasa.gov".into(),
                    doi: None,
                },
                RefEntry {
                    key: "putirka2008".into(),
                    citation: "Putirka, K. D. (2008): Thermobarometry and geospeedometry in igneous systems. Reviews in Mineralogy & Geochemistry 69(1). doi:10.2138/rmg.2008.69.6".into(),
                    doi: Some("10.2138/rmg.2008.69.6".into()),
                },
                RefEntry {
                    key: "holland2018".into(),
                    citation: "Holland, T. J. B., Powell, R. (2018): An internally consistent thermodynamic dataset for phases of petrological interest, updated to ds6. Journal of Metamorphic Geology 36(3). doi:10.1111/jmg.12303".into(),
                    doi: Some("10.1111/jmg.12303".into()),
                },
            ],
        },
    }
}