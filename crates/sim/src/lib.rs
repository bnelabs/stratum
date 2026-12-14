//! stratum-sim: execute a study graph.
//!
//! Layers are resolved and pinned; analyses run and emit result tables;
//! figures render to SVG; every step writes a receipt. The output directory
//! is a self-contained, replayable artifact bundle.

use serde_json::{json, Value};
use std::path::Path;
use stratum_core::{
    receipt::{make_receipt, sha256_hex, Receipt},
    thermo,
    types::{Analysis, FigureSpec, PtPath, StudyDoc, WholeRockAssay},
};

pub struct Bundle {
    pub out_dir: std::path::PathBuf,
    pub receipts: Vec<Receipt>,
    pub figure_paths: Vec<(String, String)>,
    pub summary: Value,
}

fn lerp(start: f64, end: f64, t: f64) -> f64 {
    start + (end - start) * t
}

fn run_whole_rock_pt(assay: &WholeRockAssay, path: &PtPath) -> Result<Value, String> {
    if path.steps == 0 || path.steps > 4096 {
        return Err("path steps must be in 1..=4096".into());
    }
    let bulk = thermo::bulk_from_wt_pct(&assay.oxides_wt_pct)?;
    let matrix = thermo::composition_matrix();
    let mut rows = Vec::new();
    let mut worst_residual = 0.0f64;
    for i in 0..path.steps {
        let t = if path.steps == 1 {
            path.t_min_c
        } else {
            lerp(path.t_min_c, path.t_max_c, i as f64 / (path.steps - 1) as f64)
        };
        let p = if path.steps == 1 {
            path.p_min_kbar
        } else {
            lerp(path.p_min_kbar, path.p_max_kbar, i as f64 / (path.steps - 1) as f64)
        };
        let t_kelvin = t + 273.15;
        let c = thermo::gibbs_at(t_kelvin, p * 1e8);
        let sol = stratum_core::solver::minimize(&matrix, &bulk, &c)?;
        let residual = stratum_core::solver::balance_residual(&matrix, &bulk, &sol);
        worst_residual = worst_residual.max(residual);
        let phases: Vec<Value> = stratum_core::thermo::endmembers()
            .iter()
            .enumerate()
            .filter(|(j, _)| sol.amounts[*j] > 1e-12)
            .map(|(j, em)| json!({ "phase": em.name, "moles": sol.amounts[j] }))
            .collect();
        rows.push(json!({
            "index": i,
            "p_kbar": p,
            "t_c": t,
            "phases": phases,
            "mass_balance_residual_mol": residual,
        }));
    }
    Ok(json!({
        "kind": "whole-rock-pt/1",
        "assay": assay.name,
        "citation": assay.citation,
        "bulk_moles": bulk,
        "rows": rows,
        "worst_residual_mol": worst_residual,
        "note": "v1 thermodynamics is T-only at a reference pressure; pressure dependence enters via slope terms in a later edition. Simplified internal calibration, see docs/CALIBRATION.md",
    }))
}

pub fn run_study(doc: &StudyDoc, out_dir: &Path) -> Result<Bundle, String> {
    std::fs::create_dir_all(out_dir).map_err(|e| e.to_string())?;
    let layers_dir = out_dir.join("layers");
    let figures_dir = out_dir.join("figures");
    std::fs::create_dir_all(&layers_dir).map_err(|e| e.to_string())?;
    std::fs::create_dir_all(&figures_dir).map_err(|e| e.to_string())?;

    let mut receipts: Vec<Receipt> = Vec::new();
    let mut layer_store: serde_json::Map<String, Value> = serde_json::Map::new();

    // 1. resolve and pin every layer
    for spec in &doc.layers {
        let data = stratum_data::load_layer(spec)?;
        let value = json!({
            "layer_id": data.layer_id,
            "title": data.title,
            "citation": data.citation,
            "sha256": data.sha256,
            "points": data.points,
            "polylines": data.polylines,
        });
        let file = layers_dir.join(format!("{}.json", spec.id));
        std::fs::write(&file, serde_json::to_string_pretty(&value).unwrap())
            .map_err(|e| e.to_string())?;
        receipts.push(make_receipt(
            &format!("layer:{}", spec.id),
            "stratum-data/1",
            "layer",
            &json!({ "spec": spec, }),
            &value,
            "layer resolved and pinned",
        ));
        layer_store.insert(spec.id.clone(), value);
    }

    // 2. run analyses
    let mut results: serde_json::Map<String, Value> = serde_json::Map::new();
    for analysis in &doc.analyses {
        match analysis {
            Analysis::WholeRockPt {
                id,
                label: _,
                assay,
                path,
            } => {
                let result = run_whole_rock_pt(assay, path)?;
                receipts.push(make_receipt(
                    id,
                    "stratum-gibbs/1",
                    "analysis",
                    &json!({ "assay": assay, "path": path }),
                    &result,
                    "whole-rock equilibrium path",
                ));
                results.insert(id.clone(), result);
            }
        }
    }

    // 3. render figures
    let mut figure_paths: Vec<(String, String)> = Vec::new();
    for spec in &doc.figures {
        let svg = match spec {
            FigureSpec::LineChart {
                id,
                title,
                x_label,
                y_label,
                from,
                series,
            } => {
                let result = results
                    .get(from)
                    .ok_or_else(|| format!("figure {id}: unknown analysis {from}"))?;
                let rows = result
                    .get("rows")
                    .and_then(Value::as_array)
                    .ok_or_else(|| format!("figure {id}: no rows"))?;
                let mut built = Vec::new();
                for (si, selector) in series.iter().enumerate() {
                    let built_series = match selector.strip_prefix("phase:") {
                        Some(phase) => {
                            let mut points = Vec::new();
                            for row in rows {
                                let t = row.get("t_c").and_then(Value::as_f64).unwrap_or(0.0);
                                let moles = row
                                    .get("phases")
                                    .and_then(Value::as_array)
                                    .map(|phases| {
                                        phases
                                            .iter()
                                            .filter(|p| {
                                                p.get("phase").and_then(Value::as_str)
                                                    == Some(phase)
                                            })
                                            .map(|p| p.get("moles").and_then(Value::as_f64).unwrap_or(0.0))
                                            .sum::<f64>()
                                    })
                                    .unwrap_or(0.0);
                                points.push((t, moles));
                            }
                            stratum_viz::charts::Series::new(phase, si, points)
                        }
                        None => {
                            return Err(format!("figure {id}: unknown selector {selector}"));
                        }
                    };
                    built.push(built_series);
                }
                stratum_viz::charts::line_chart(title, x_label, y_label, &built)?
            }
            FigureSpec::MapPanel {
                id,
                title,
                west,
                south,
                east,
                north,
                layers,
            } => {
                let mut points = Vec::new();
                let mut lines = Vec::new();
                for (li, layer_id) in layers.iter().enumerate() {
                    let value = layer_store
                        .get(layer_id)
                        .ok_or_else(|| format!("figure {id}: unknown layer {layer_id}"))?;
                    let mut pts = Vec::new();
                    if let Some(arr) = value.get("points").and_then(Value::as_array) {
                        for p in arr {
                            let la = p.get("lat").and_then(Value::as_f64).unwrap_or(0.0);
                            let lo = p.get("lon").and_then(Value::as_f64).unwrap_or(0.0);
                            let label = p
                                .get("label")
                                .and_then(Value::as_str)
                                .unwrap_or("")
                                .to_string();
                            pts.push((la, lo, label));
                        }
                    }
                    points.push(stratum_viz::charts::MapPoints {
                        color_index: li,
                        points: pts,
                    });
                    if let Some(arr) = value.get("polylines").and_then(Value::as_array) {
                        let mut traces = Vec::new();
                        for trace in arr {
                            if let Some(coords) = trace.get("points").and_then(Value::as_array) {
                                let mut line = Vec::new();
                                for c in coords {
                                    if let (Some(a), Some(b)) = (
                                        c.get(0).and_then(Value::as_f64),
                                        c.get(1).and_then(Value::as_f64),
                                    ) {
                                        line.push((a, b));
                                    }
                                }
                                traces.push(line);
                            }
                        }
                        lines.push(stratum_viz::charts::MapLines {
                            color: stratum_viz::color(li + 3),
                            polylines: traces,
                        });
                    }
                }
                stratum_viz::charts::map_panel(title, *west, *south, *east, *north, &points, &lines)?
            }
        };
        let path = figures_dir.join(format!("{}.svg", spec.id()));
        std::fs::write(&path, &svg).map_err(|e| e.to_string())?;
        receipts.push(make_receipt(
            &format!("figure:{}", spec.id()),
            "stratum-viz/1",
            "figure",
            &json!({ "spec": spec }),
            &json!({ "sha256": sha256_hex(svg.as_bytes()) }),
            "figure rendered",
        ));
        figure_paths.push((spec.id().to_string(), path.to_string_lossy().into_owned()));
    }

    // 4. persist the study document, results and receipts
    std::fs::write(
        out_dir.join("study.json"),
        serde_json::to_string_pretty(doc).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    let results_value = Value::Object(results);
    std::fs::write(
        out_dir.join("results.json"),
        serde_json::to_string_pretty(&results_value).unwrap(),
    )
    .map_err(|e| e.to_string())?;
    std::fs::write(
        out_dir.join("receipts.json"),
        serde_json::to_string_pretty(&receipts).unwrap(),
    )
    .map_err(|e| e.to_string())?;

    let summary = json!({
        "study": doc.title,
        "layers": doc.layers.len(),
        "analyses": doc.analyses.len(),
        "figures": figure_paths.len(),
        "receipts": receipts.len(),
        "out_dir": out_dir.to_string_lossy(),
    });
    Ok(Bundle {
        out_dir: out_dir.to_path_buf(),
        receipts,
        figure_paths,
        summary,
    })
}

