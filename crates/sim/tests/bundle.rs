//! End-to-end regression tests for study execution (`stratum-sim`).
//!
//! The bundled catalogue makes a fully offline study possible: two bundled
//! layers, one equilibrium path and one map panel. The tests re-derive the
//! receipt chain exactly the way `stratum verify` does (inputs from the
//! pinned study document, outputs from the pinned files), so a bundle that
//! passes here passes the CLI gate too.

use std::path::PathBuf;

use stratum_core::types::{
    Analysis, FigureSpec, LayerSpec, LayerSource, PaperSpec, PtPath, RefEntry, StudyDoc,
    WholeRockAssay,
};

fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("stratum-sim-test-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn andesite() -> WholeRockAssay {
    WholeRockAssay {
        name: "andesite".into(),
        oxides_wt_pct: vec![
            ("SiO2".to_string(), 60.0),
            ("Al2O3".to_string(), 17.0),
            ("CaO".to_string(), 6.0),
            ("MgO".to_string(), 4.0),
            ("FeO".to_string(), 5.0),
            ("Na2O".to_string(), 3.5),
            ("K2O".to_string(), 1.5),
            ("H2O".to_string(), 1.5),
        ],
        citation: "synthetic andesite".into(),
    }
}

fn study() -> StudyDoc {
    StudyDoc {
        format: "stratum-study/1".into(),
        title: "offline slice".into(),
        abstract_text: "bundled layers only; runs without a network.".into(),
        authors: vec!["QA".into()],
        layers: vec![
            LayerSpec {
                id: "volc".into(),
                title: "Holocene volcanoes".into(),
                source: LayerSource::Bundled {
                    name: "volcanoes".into(),
                },
                citation: "GVP".into(),
            },
            LayerSpec {
                id: "bounds".into(),
                title: "Plate boundaries".into(),
                source: LayerSource::Bundled {
                    name: "plate-boundaries".into(),
                },
                citation: "Bird 2003".into(),
            },
        ],
        analyses: vec![Analysis::WholeRockPt {
            id: "path".into(),
            label: "isobaric heating".into(),
            assay: andesite(),
            path: PtPath {
                p_min_kbar: 3.0,
                p_max_kbar: 3.0,
                t_min_c: 850.0,
                t_max_c: 870.0,
                steps: 2,
            },
        }],
        figures: vec![FigureSpec::MapPanel {
            id: "map".into(),
            title: "layers".into(),
            west: -20.0,
            south: -10.0,
            east: 40.0,
            north: 50.0,
            layers: vec!["volc".into(), "bounds".into()],
            backdrop: None,
        }],
        paper: PaperSpec {
            template: "journal-a4".into(),
            references: vec![RefEntry {
                key: "x".into(),
                citation: "x".into(),
                doi: None,
            }],
            out_name: "paper.pdf".into(),
        },
    }
}

#[test]
fn offline_bundle_executes_and_reverifies() {
    let dir = temp_dir("run");
    let bundle = stratum_sim::run_study(&study(), &dir).expect("offline study must run");
    assert_eq!(
        bundle.receipts.len(),
        4,
        "2 layers + 1 analysis + 1 figure: {:?}",
        bundle
            .receipts
            .iter()
            .map(|r| (&r.id, &r.kind))
            .collect::<Vec<_>>()
    );

    // the bundle layout `stratum verify` expects
    for name in ["study.json", "receipts.json", "results.json"] {
        assert!(dir.join(name).is_file(), "{name} missing");
    }
    assert!(dir.join("figures").join("map.svg").is_file());
    assert!(dir.join("layers").join("volc.json").is_file());

    // re-derive every receipt exactly the way the CLI verify does
    let receipts: Vec<stratum_core::receipt::Receipt> =
        serde_json::from_str(&std::fs::read_to_string(dir.join("receipts.json")).unwrap())
            .unwrap();
    let study_doc: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("study.json")).unwrap())
            .unwrap();
    let results: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("results.json")).unwrap())
            .unwrap();
    let find = |section: &str, id: &str| -> serde_json::Value {
        study_doc
            .get(section)
            .and_then(|v| v.as_array())
            .unwrap()
            .iter()
            .find(|e| e.get("id").and_then(|v| v.as_str()) == Some(id))
            .cloned()
            .unwrap()
    };
    for receipt in &receipts {
        let (inputs, outputs) = match receipt.kind.as_str() {
            "analysis" => {
                let entry = find("analyses", &receipt.id);
                (
                    serde_json::json!({
                        "assay": entry.get("assay"),
                        "path": entry.get("path"),
                    }),
                    results.get(&receipt.id).cloned().unwrap(),
                )
            }
            "figure" => {
                let name = receipt.id.strip_prefix("figure:").unwrap();
                let svg = std::fs::read(dir.join("figures").join(format!("{name}.svg"))).unwrap();
                (
                    serde_json::json!({ "spec": find("figures", name) }),
                    serde_json::json!({
                        "sha256": stratum_core::receipt::sha256_hex(&svg)
                    }),
                )
            }
            _ => {
                let name = receipt.id.strip_prefix("layer:").unwrap();
                let layer =
                    std::fs::read_to_string(dir.join("layers").join(format!("{name}.json")))
                        .unwrap();
                (
                    serde_json::json!({ "spec": find("layers", name) }),
                    serde_json::from_str::<serde_json::Value>(&layer).unwrap(),
                )
            }
        };
        stratum_core::receipt::verify_receipt(receipt, &inputs, &outputs)
            .unwrap_or_else(|e| panic!("receipt {}: {e}", receipt.id));
    }

    // the production an_pct path and mass balance are sane
    let rows = results["path"]["rows"].as_array().unwrap();
    assert_eq!(rows.len(), 2);
    for row in rows {
        assert!(row["derived"]["an_pct"].is_number(), "an_pct missing: {row}");
        assert!(row["mass_balance_residual_mol"].as_f64().unwrap() < 1e-6);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn figure_dispatch_errors_name_the_missing_part() {
    let dir = temp_dir("errs");
    let mut doc = study();
    doc.figures = vec![FigureSpec::LineChart {
        id: "f".into(),
        title: "t".into(),
        x_label: "x".into(),
        y_label: "y".into(),
        from: "no-such-analysis".into(),
        series: vec!["derived:melt_wt_pct".into()],
    }];
    let err = stratum_sim::run_study(&doc, &dir).unwrap_err();
    assert!(
        err.contains("no-such-analysis"),
        "error must name the unknown analysis: {err}"
    );

    let mut doc = study();
    doc.figures = vec![FigureSpec::LineChart {
        id: "f".into(),
        title: "t".into(),
        x_label: "x".into(),
        y_label: "y".into(),
        from: "path".into(),
        series: vec!["bogus:selector".into()],
    }];
    let dir2 = temp_dir("errs2");
    let err = stratum_sim::run_study(&doc, &dir2).unwrap_err();
    assert!(
        err.contains("bogus:selector"),
        "error must name the unknown selector: {err}"
    );
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&dir2);
}
