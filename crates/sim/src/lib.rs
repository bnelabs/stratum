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

#[derive(Debug)]
pub struct Bundle {
    pub out_dir: std::path::PathBuf,
    pub receipts: Vec<Receipt>,
    pub figure_paths: Vec<(String, String)>,
    pub summary: Value,
}

fn lerp(start: f64, end: f64, t: f64) -> f64 {
    start + (end - start) * t
}

/// Derived quantities for one equilibrium: melt wt% (column composition
/// x molar mass x amount) and plagioclase An% from the actual column
/// compositions (column generation appends extra group-0 columns that
/// `sol.x` does not track). Shared by the tracked row and by every
/// recorded basin candidate.
fn derived(sys: &thermo::ActiveSystem, sol: &stratum_core::solver::SolvSolution) -> (f64, Value, f64) {
    let melt_idx = (sys.groups.len() - 1) as i64;
    let mut melt_wt = 0.0f64;
    for (ci, &g) in sol.col_group.iter().enumerate() {
        if g == melt_idx && sol.amounts[ci] > 0.0 {
            let mm: f64 = sol.col_comp[ci]
                .iter()
                .enumerate()
                .map(|(i, &v)| v * stratum_core::thermo::MOLAR_MASS[sys.active_comp[i]])
                .sum();
            melt_wt += sol.amounts[ci] * mm;
        }
    }
    let an_pct = match sys.plagioclase_an_frac(sol) {
        Some(f) => json!(100.0 * f),
        None => Value::Null,
    };
    let objective: f64 = sol.col_g.iter().zip(sol.amounts.iter()).map(|(g, n)| g * n).sum();
    (melt_wt, an_pct, objective)
}

pub fn run_whole_rock_pt(assay: &WholeRockAssay, path: &PtPath) -> Result<Value, String> {
    if path.steps == 0 || path.steps > 4096 {
        return Err("path steps must be in 1..=4096".into());
    }
    let bulk = thermo::bulk_from_wt_pct(&assay.oxides_wt_pct)?;
    // Active system: CO2-free bulks run on the 9-component basis (the CO2
    // dimension and the carbonate/CO2-fluid endmembers are dropped), so the
    // demo paths are not penalised by the T4 CO2 component.
    let sys = thermo::active_system(&bulk);
    let mut rows = Vec::new();
    let mut worst_residual = 0.0f64;
    // Continuation: seed each P-T point from the previous point's converged
    // internal fractions so the plotted path tracks a single basin (gradual
    // zoning) instead of hopping between the multi-stable fixed points of an
    // independently solved point. The first point is solved globally.
    let mut prev_x: Option<Vec<Vec<f64>>> = None;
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
        let c = sys.gibbs_at(t_kelvin, p * 1e8);
        // Multi-stable: enumerate distinct basins, then track the one
        // nearest the previous point (a rock remembers its state; the
        // global minimum hops). The first point takes the lowest
        // objective. All basins are recorded in the row so an AI
        // harness can pick by context (water, deformation, cooling
        // rate, locality) instead of trusting one approach everywhere.
        let candidates = stratum_core::solver::minimize_solutions_candidates(
            &sys.matrix,
            &sys.bulk,
            &c,
            &sys.groups,
            &sys.models,
            t_kelvin,
            p * 1e8,
            prev_x.as_deref(),
        )?;
        let pick = match &prev_x {
            Some(prev) => candidates
                .iter()
                .enumerate()
                .min_by(|(_, u), (_, v)| {
                    let dist = |sol: &&stratum_core::solver::SolvSolution| -> f64 {
                        sol.x
                            .iter()
                            .zip(prev.iter())
                            .flat_map(|(u, v)| u.iter().zip(v.iter()))
                            .map(|(a, b)| (a - b).abs())
                            .sum()
                    };
                    dist(u).partial_cmp(&dist(v)).unwrap_or(std::cmp::Ordering::Equal)
                })
                .map(|(i, _)| i)
                .unwrap_or(0),
            None => 0,
        };
        let sol = &candidates[pick];
        prev_x = Some(sol.x.clone());
        let residual = stratum_core::solver::balance_residual_solv(sol, &sys.bulk);
        worst_residual = worst_residual.max(residual);
        let phases: Vec<Value> = sys
            .phase_report(sol)
            .iter()
            .map(|(name, moles)| json!({ "phase": name, "moles": moles }))
            .collect();
        let (melt_wt, an_pct, _) = derived(&sys, sol);
        let basins: Vec<Value> = candidates
            .iter()
            .enumerate()
            .map(|(ci, cand)| {
                let (m, a, o) = derived(&sys, cand);
                json!({ "objective_j": o, "melt_wt_pct": m, "an_pct": a, "tracked": ci == pick })
            })
            .collect();
        rows.push(json!({
            "index": i,
            "p_kbar": p,
            "t_c": t,
            "phases": phases,
            "derived": { "melt_wt_pct": melt_wt, "an_pct": an_pct },
            "basins": basins,
            "mass_balance_residual_mol": residual,
        }));
    }
    // T4 fluid validity: the PS1994 pure-water equation of state is reliable
    // over roughly 500-1700 K and <= ~5 GPa. Its Gibbs energy is evaluated at
    // every path point regardless of whether water is in the assemblage, so
    // stamp any point that falls outside the validity window into the receipt
    // (the result is digested into outputs_sha256) an out-of-range fluid
    // computation is traceable.
    let mut fluid_warnings: Vec<String> = Vec::new();
    for row in &rows {
        let t_k = row["t_c"].as_f64().unwrap_or(0.0) + 273.15;
        let p_pa = row["p_kbar"].as_f64().unwrap_or(0.0) * 1e8;
        if t_k < 500.0 || t_k > 1700.0 || p_pa > 5e9 {
            fluid_warnings.push(format!(
                "path point T={t_k:.0} K P={:.2} GPa outside PS1994 water validity (500-1700 K, <=5 GPa)",
                p_pa / 1e9
            ));
        }
    }
    let fluid_validity = if fluid_warnings.is_empty() {
        json!("ok: path within PS1994 water validity (500-1700 K, <=5 GPa)")
    } else {
        json!(fluid_warnings)
    };
    Ok(json!({
        "kind": "whole-rock-pt/1",
        "assay": assay.name,
        "citation": assay.citation,
        "bulk_moles": bulk,
        "rows": rows,
        "worst_residual_mol": worst_residual,
        "fluid_validity": fluid_validity,
        "note": "simplified embedded thermodynamic calibration with T- and P-dependence; asymmetric (van-Laar) solution models with site-based ideal mixing; CoRK CO2 fluid; see docs/CALIBRATION.md",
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
    let mut raster_store:
        std::collections::HashMap<String, (Vec<u8>, f64, f64, f64, f64)> =
            std::collections::HashMap::new();

    // 1. resolve and pin every layer
    for spec in &doc.layers {
        let data = stratum_data::load_layer(spec)?;
        let (source, endpoint, license) = stratum_data::source_meta(&spec.source);
        let mut value = json!({
            "layer_id": data.layer_id,
            "title": data.title,
            "citation": data.citation,
            "source": source,
            "endpoint": endpoint,
            "license": license,
            "sha256": data.sha256,
            "points": data.points,
            "polylines": data.polylines,
        });
        // Pin the raster extent in the layer JSON: `stratum pack` reads this
        // key (tools.rs) and fell back to whole-globe for every raster
        // because run_study never wrote it.
        let raster_bbox: Option<(f64, f64, f64, f64)> = match &spec.source {
            stratum_core::types::LayerSource::Terrarium { west, south, east, north, .. }
            | stratum_core::types::LayerSource::GibsImagery { west, south, east, north, .. }
            | stratum_core::types::LayerSource::CogDem { west, south, east, north, .. } => {
                Some((*west, *south, *east, *north))
            }
            _ => None,
        };
        if let Some((west, south, east, north)) = raster_bbox {
            value["bbox"] = json!([west, south, east, north]);
        }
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
        if !data.raster_png.is_empty() {
            let raster_path = layers_dir.join(format!("{}.raster.png", spec.id));
            std::fs::write(&raster_path, &data.raster_png).map_err(|e| e.to_string())?;
            if let Some((west, south, east, north)) = raster_bbox {
                raster_store.insert(
                    spec.id.clone(),
                    (data.raster_png.clone(), west, south, east, north),
                );
            }
        }
        layer_store.insert(spec.id.clone(), value);
    }

    // 2. run analyses. The whole-rock paths are independent equilibrium
    //    calculations with no shared state, so run them concurrently on
    //    separate threads (each path's LP is itself multi-threaded; the OS
    //    timeslices the oversubscription). Results and receipts stay in
    //    document order.
    let analysis_outcomes: Vec<Result<Value, String>> = std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(doc.analyses.len());
        for analysis in doc.analyses.iter() {
            handles.push(scope.spawn(move || match analysis {
                Analysis::WholeRockPt { assay, path, .. } => run_whole_rock_pt(assay, path),
            }));
        }
        handles
            .into_iter()
            .map(|h| h.join().expect("analysis thread panicked"))
            .collect()
    });
    let mut results: serde_json::Map<String, Value> = serde_json::Map::new();
    for (idx, outcome) in analysis_outcomes.into_iter().enumerate() {
        let result = outcome?;
        let (id, assay, path) = match &doc.analyses[idx] {
            Analysis::WholeRockPt {
                id,
                assay,
                path,
                ..
            } => (id, assay, path),
        };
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
                    if let Some(field) = selector.strip_prefix("derived:") {
                        let mut points = Vec::new();
                        for row in rows {
                            let t = row.get("t_c").and_then(Value::as_f64).unwrap_or(0.0);
                            // null (e.g. no plagioclase) leaves a gap instead
                            // of being silently plotted as zero
                            if let Some(v) = row
                                .get("derived")
                                .and_then(|d| d.get(field))
                                .and_then(Value::as_f64)
                            {
                                points.push((t, v));
                            }
                        }
                        built.push(stratum_viz::charts::Series::new(field, si, points));
                        continue;
                    }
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
                backdrop,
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
                let raster = match backdrop {
                    Some(bid) => raster_store
                        .get(bid)
                        .map(|(png, w, s, e, n)| stratum_viz::charts::MapRaster {
                            png: png.clone(),
                            west: *w,
                            south: *s,
                            east: *e,
                            north: *n,
                        }),
                    None => None,
                };
                stratum_viz::charts::map_panel(
                    title,
                    *west,
                    *south,
                    *east,
                    *north,
                    &points,
                    &lines,
                    raster.as_ref(),
                )?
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

pub fn verify_bundle(dir: &std::path::Path) -> Result<String, String> {
    let receipts_text = std::fs::read_to_string(dir.join("receipts.json"))
        .map_err(|e| format!("receipts.json: {e}"))?;
    let receipts: Vec<stratum_core::receipt::Receipt> =
        serde_json::from_str(&receipts_text).map_err(|e| e.to_string())?;
    let results_text = std::fs::read_to_string(dir.join("results.json"))
        .map_err(|e| format!("results.json: {e}"))?;
    let results: serde_json::Value =
        serde_json::from_str(&results_text).map_err(|e| e.to_string())?;
    // Every receipt's inputs are re-derivable offline: the pinned study
    // document carries the layer specs, the analysis assays/paths and the
    // figure specs in exactly the shapes that were digested at run time
    // (canonical JSON quantises floats, so the round trip is exact).
    let study_text = std::fs::read_to_string(dir.join("study.json"))
        .map_err(|e| format!("study.json: {e}"))?;
    let study: serde_json::Value =
        serde_json::from_str(&study_text).map_err(|e| e.to_string())?;
    let find = |section: &str, id: &str| -> Result<serde_json::Value, String> {
        study
            .get(section)
            .and_then(|v| v.as_array())
            .into_iter()
            .flatten()
            .find(|e| e.get("id").and_then(|v| v.as_str()) == Some(id))
            .cloned()
            .ok_or_else(|| format!("receipt input: study.{section} has no entry {id:?}"))
    };

    let mut checked = 0usize;
    for receipt in &receipts {
        let (inputs, outputs) = if receipt.kind == "analysis" {
            let entry = find("analyses", &receipt.id)?;
            (
                serde_json::json!({
                    "assay": entry.get("assay").cloned().unwrap_or(serde_json::Value::Null),
                    "path": entry.get("path").cloned().unwrap_or(serde_json::Value::Null),
                }),
                results
                    .get(&receipt.id)
                    .cloned()
                    .ok_or_else(|| format!("receipt {}: no result entry", receipt.id))?,
            )
        } else if receipt.kind == "figure" {
            let name = receipt.id.strip_prefix("figure:").unwrap_or(&receipt.id);
            let entry = find("figures", name)?;
            let svg = std::fs::read(dir.join("figures").join(format!("{name}.svg")))
                .map_err(|e| e.to_string())?;
            (
                serde_json::json!({ "spec": entry }),
                serde_json::json!({ "sha256": stratum_core::receipt::sha256_hex(&svg) }),
            )
        } else {
            let name = receipt.id.strip_prefix("layer:").unwrap_or(&receipt.id);
            let entry = find("layers", name)?;
            let layer = std::fs::read(dir.join("layers").join(format!("{name}.json")))
                .map_err(|e| e.to_string())?;
            (
                serde_json::json!({ "spec": entry }),
                serde_json::from_slice::<serde_json::Value>(&layer)
                    .unwrap_or(serde_json::Value::Null),
            )
        };
        stratum_core::receipt::verify_receipt(receipt, &inputs, &outputs)?;
        checked += 1;
    }
    Ok(format!(
        "verified {checked} of {} receipts (outputs and inputs)",
        receipts.len()
    ))
}
