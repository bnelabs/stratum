//! The bundled vertical slice: Etna region map with live seismicity and
//! bundled catalogues, coupled to a whole-rock equilibrium simulation of the
//! published Nevado de Toluca assay, ending in a typst paper.

use stratum_core::types::*;

pub fn study() -> StudyDoc {
    StudyDoc {
        format: STUDY_FORMAT.into(),
        title: "From map to mineral: a coupled seismicity–equilibrium study of Etna and Nevado de Toluca".into(),
        abstract_text: "This study combines live USGS seismicity, a bundled Holocene volcano catalogue and plate-boundary geometry on a single map panel, and couples them to a whole-rock Gibbs equilibrium path computed from the published Nevado de Toluca XRF assay (Cai et al., 2016). Every number below is traceable to a pinned computation receipt in the study bundle.".into(),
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
        }],
        figures: vec![
            FigureSpec::MapPanel {
                id: "fig-map".into(),
                title: "Etna region: seismicity, volcanoes and plate boundaries".into(),
                west: 8.0,
                south: 30.0,
                east: 24.0,
                north: 44.0,
                layers: vec!["etna-seismicity".into(), "volcanoes".into(), "plate-boundaries".into()],
            },
            FigureSpec::LineChart {
                id: "fig-phases".into(),
                title: "Toluca whole-rock: stable phase amounts along the path".into(),
                x_label: "temperature (°C)".into(),
                y_label: "moles per 100 g rock".into(),
                from: "toluca-pt".into(),
                series: vec![
                    "phase:anorthite".into(),
                    "phase:albite".into(),
                    "phase:diopside".into(),
                    "phase:quartz".into(),
                    "phase:muscovite".into(),
                    "phase:kyanite".into(),
                    "phase:sanidine".into(),
                ],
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
                    key: "holland2018".into(),
                    citation: "Holland, T. J. B., Powell, R. (2018): An internally consistent thermodynamic dataset for phases of petrological interest, updated to ds6. Journal of Metamorphic Geology 36(3). doi:10.1111/jmg.12303".into(),
                    doi: Some("10.1111/jmg.12303".into()),
                },
            ],
        },
    }
}