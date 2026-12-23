//! stratum: the command line and the local MCP harness attachment point.
//!
//! Every capability the GUI or an AI agent uses is reachable here, so a
//! study is always reproducible without the desktop app.

mod demo;
mod mcp;
mod tools;

use std::path::PathBuf;

fn usage() -> ! {
    eprintln!(
        "stratum — multi-layer geoscience workbench

usage:
  stratum demo [--out DIR]            run the bundled vertical-slice study
  stratum run STUDY.json --out DIR    execute a study graph
  stratum verify DIR                  re-verify receipts and figure digests
  stratum mcp                         start the local MCP stdio server
  stratum paper DIR --out PAPER.pdf   compile the study bundle to a paper
  stratum pack DIR --out bundle.json  pack layers+rasters into one json
  stratum globe DIR --out GLOBE.png [--lon L --lat P --size N --raster ID]
                                     software-render an orthographic globe
  stratum serve DIR [--web DIR] [--port P]  serve the wasm viewer
  stratum stac W S E N [--collection C] [--limit N] [--endpoint URL]
                                     search a public STAC API for items
  stratum cog --url URL --west W --south S --east E --north N
                [--grid N] [--out DIR]   read a COG/GeoTIFF window to DIR/cog.png
"
    );
    std::process::exit(2);
}

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut out = PathBuf::from("out/demo");
    let mut positional: Vec<String> = Vec::new();
    let mut no_paper = false;
    let mut lon = 15.0f64;
    let mut lat = 37.0f64;
    let mut size = 720usize;
    let mut raster_id: Option<String> = None;
    let mut port = 8622u16;
    let mut web_dir: Option<PathBuf> = None;
    let mut west = 0.0f64;
    let mut south = 0.0f64;
    let mut east = 0.0f64;
    let mut north = 0.0f64;
    let mut url: Option<String> = None;
    let mut grid = 96usize;
    let mut collection: Option<String> = None;
    let mut endpoint: Option<String> = None;
    let mut limit = 10u32;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                if i >= args.len() {
                    usage();
                }
                out = PathBuf::from(&args[i]);
            }
            "--no-paper" => no_paper = true,
            "--lon" => {
                i += 1;
                lon = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(15.0);
            }
            "--lat" => {
                i += 1;
                lat = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(37.0);
            }
            "--size" => {
                i += 1;
                size = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(720);
            }
            "--raster" => {
                i += 1;
                raster_id = args.get(i).cloned();
            }
            "--port" => {
                i += 1;
                port = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(8622);
            }
            "--web" => {
                i += 1;
                web_dir = args.get(i).map(PathBuf::from);
            }
            "--west" => {
                i += 1;
                west = args.get(i).and_then(|v| v.parse().ok()).unwrap_or(0.0);
            }
            "--south" => {
                i += 1;
                south = args.get(i).and_then(|v| v.parse().ok()).unwrap_or(0.0);
            }
            "--east" => {
                i += 1;
                east = args.get(i).and_then(|v| v.parse().ok()).unwrap_or(0.0);
            }
            "--north" => {
                i += 1;
                north = args.get(i).and_then(|v| v.parse().ok()).unwrap_or(0.0);
            }
            "--url" => {
                i += 1;
                url = args.get(i).cloned();
            }
            "--grid" => {
                i += 1;
                grid = args.get(i).and_then(|v| v.parse().ok()).unwrap_or(96);
            }
            "--collection" => {
                i += 1;
                collection = args.get(i).cloned();
            }
            "--endpoint" => {
                i += 1;
                endpoint = args.get(i).cloned();
            }
            "--limit" => {
                i += 1;
                limit = args.get(i).and_then(|v| v.parse().ok()).unwrap_or(10);
            }
            other => positional.push(other.to_string()),
        }
        i += 1;
    }
    let command = positional.first().cloned().unwrap_or_else(|| usage());

    let result = match command.as_str() {
        "demo" => {
            let doc = demo::study();
            run_and_maybe_paper(&doc, &out, no_paper)
        }
        "run" => {
            let path = positional
                .get(1)
                .ok_or_else(|| "run needs a study file".to_string())?;
            let doc = stratum_core::types::StudyDoc::load(std::path::Path::new(path))?;
            run_and_maybe_paper(&doc, &out, no_paper)
        }
        "verify" => {
            let dir = positional
                .get(1)
                .ok_or_else(|| "verify needs a bundle directory".to_string())?;
            verify_bundle(std::path::Path::new(dir))
        }
        "paper" => {
            let dir = positional
                .get(1)
                .ok_or_else(|| "paper needs a bundle directory".to_string())?;
            stratum_paper::compile_from_bundle(std::path::Path::new(dir), &out)
                .map(|p| format!("wrote {}", p.display()))
        }
        "stac" => {
            let w: f64 = positional
                .get(1)
                .and_then(|v| v.parse().ok())
                .ok_or_else(|| "stac needs <west> <south> <east> <north>".to_string())?;
            let s: f64 = positional
                .get(2)
                .and_then(|v| v.parse().ok())
                .ok_or_else(|| "stac needs <west> <south> <east> <north>".to_string())?;
            let e: f64 = positional
                .get(3)
                .and_then(|v| v.parse().ok())
                .ok_or_else(|| "stac needs <west> <south> <east> <north>".to_string())?;
            let n: f64 = positional
                .get(4)
                .and_then(|v| v.parse().ok())
                .ok_or_else(|| "stac needs <west> <south> <east> <north>".to_string())?;
            let ep = endpoint
                .clone()
                .unwrap_or_else(|| stratum_data::stac::DEFAULT_ENDPOINT.to_string());
            let items = stratum_data::stac::search(
                &ep,
                w,
                s,
                e,
                n,
                collection.as_deref(),
                limit,
            )?;
            let mut lines = vec![format!("{} STAC items", items.len())];
            for it in &items {
                lines.push(format!(
                    "{}  {}  {:?}  {}",
                    it.datetime
                        .as_deref()
                        .unwrap_or("?"),
                    it.collection,
                    it.bbox,
                    it.href
                ));
            }
            Ok(lines.join("\n"))
        }
        "cog" => {
            let url = url.clone().ok_or_else(|| "cog needs --url".to_string())?;
            let (png, min, max) =
                stratum_data::cog::build_png(&url, west, south, east, north, grid)?;
            let path = out.join("cog.png");
            if let Some(parent) = path.parent() {
                std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
            }
            std::fs::write(&path, &png).map_err(|e| e.to_string())?;
            Ok(format!(
                "wrote {} ({}x{}, display stretch {:.0}..{:.0}, p2-p98 of the valid samples)",
                path.display(),
                grid,
                grid,
                min,
                max
            ))
        }
        "digest" => {
            let path = positional
                .get(1)
                .ok_or_else(|| "digest needs a json file".to_string())?;
            let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
            let value: serde_json::Value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
            Ok(stratum_core::receipt::canonical(&value))
        }
        "mcp" => mcp::serve().map(|()| "mcp server exited".to_string()),
        "pack" => {
            let dir = positional
                .get(1)
                .ok_or_else(|| "pack needs a bundle directory".to_string())?;
            tools::pack(std::path::Path::new(dir), &out)
        }
        "globe" => {
            let dir = positional
                .get(1)
                .ok_or_else(|| "globe needs a bundle directory".to_string())?;
            tools::globe(
                std::path::Path::new(dir),
                &out,
                lon,
                lat,
                size,
                raster_id.as_deref(),
            )
        }
        "serve" => {
            let dir = positional
                .get(1)
                .ok_or_else(|| "serve needs a bundle directory".to_string())?;
            let web = web_dir.unwrap_or_else(|| {
                let mut p = std::env::current_dir().unwrap_or_default();
                p.push("web");
                p
            });
            tools::serve(std::path::Path::new(dir), &web, port)
        }
        _ => usage(),
    };

    let message = result?;
    println!("{message}");
    Ok(())
}

fn run_and_maybe_paper(
    doc: &stratum_core::types::StudyDoc,
    out: &std::path::Path,
    no_paper: bool,
) -> Result<String, String> {
    let bundle = stratum_sim::run_study(doc, out)?;
    let mut message = format!(
        "study '{}' complete: {} layers, {} analyses, {} figures, {} receipts in {}",
        doc.title,
        doc.layers.len(),
        doc.analyses.len(),
        bundle.figure_paths.len(),
        bundle.receipts.len(),
        bundle.out_dir.display()
    );
    if !no_paper {
        match stratum_paper::compile_from_bundle(out, &out.join("paper.pdf")) {
            Ok(path) => message.push_str(&format!("\npaper: {}", path.display())),
            Err(error) => message.push_str(&format!("\npaper skipped: {error}")),
        }
    }
    Ok(message)
}

fn verify_bundle(dir: &std::path::Path) -> Result<String, String> {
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
#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use std::path::Path;

    fn temp(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("stratum-cli-test-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("layers")).unwrap();
        dir
    }

    /// A minimal one-layer bundle with a matching layer receipt, optional
    /// raster bbox and a raster PNG so `pack_bundle` has a backdrop to carry.
    fn write_min_bundle(dir: &Path, with_bbox: Option<[f64; 4]>) {
        let mut lv = json!({ "layer_id": "x", "points": [] });
        if let Some(b) = with_bbox {
            lv["bbox"] = json!([b[0], b[1], b[2], b[3]]);
        }
        std::fs::write(
            dir.join("layers").join("x.json"),
            serde_json::to_string_pretty(&lv).unwrap(),
        )
        .unwrap();
        std::fs::write(dir.join("layers").join("x.raster.png"), [0x89, b'P', b'N', b'G']).unwrap();
        std::fs::write(
            dir.join("study.json"),
            json!({ "layers": [ { "id": "x" } ] }).to_string(),
        )
        .unwrap();
        std::fs::write(dir.join("results.json"), "{}").unwrap();
        let receipt = stratum_core::receipt::make_receipt(
            "layer:x",
            "stratum-data/1",
            "layer",
            &json!({ "spec": { "id": "x" } }),
            &lv,
            "test receipt",
        );
        std::fs::write(
            dir.join("receipts.json"),
            serde_json::to_string(&vec![receipt]).unwrap(),
        )
        .unwrap();
    }

    #[test]
    fn verify_passes_and_catches_tampering_and_missing_inputs() {
        let dir = temp("verify");
        write_min_bundle(&dir, Some([1.0, 2.0, 3.0, 4.0]));
        let msg = verify_bundle(&dir).unwrap();
        assert!(msg.contains("1 of 1"), "{msg}");
        assert!(msg.contains("inputs"), "message must say inputs are checked");

        // tamper with the pinned payload: the outputs digest must notice
        let mut v: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(dir.join("layers").join("x.json")).unwrap())
                .unwrap();
        v["points"] = json!([{"lat": 1.0, "lon": 2.0}]);
        std::fs::write(dir.join("layers").join("x.json"), v.to_string()).unwrap();
        let err = verify_bundle(&dir).unwrap_err();
        assert!(err.contains("outputs digest"), "{err}");
        assert!(err.contains("!= recomputed"), "{err}");

        // without study.json the inputs cannot be re-derived: say so
        std::fs::write(
            dir.join("layers").join("x.json"),
            serde_json::to_string_pretty(&json!({ "layer_id": "x", "points": [] })).unwrap(),
        )
        .unwrap();
        std::fs::remove_file(dir.join("study.json")).unwrap();
        let err = verify_bundle(&dir).unwrap_err();
        assert!(err.contains("study.json"), "{err}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn pack_carries_the_pinned_bbox_or_admits_the_fallback() {
        let dir = temp("pack-bbox");
        write_min_bundle(&dir, Some([1.0, 2.0, 3.0, 4.0]));
        let bundle = tools::pack_bundle(&dir).unwrap();
        assert_eq!(bundle["layers"][0]["raster_bbox"], json!([1.0, 2.0, 3.0, 4.0]));
        let _ = std::fs::remove_dir_all(&dir);

        let dir = temp("pack-fallback");
        write_min_bundle(&dir, None);
        let bundle = tools::pack_bundle(&dir).unwrap();
        assert_eq!(
            bundle["layers"][0]["raster_bbox"],
            json!([-180.0, -90.0, 180.0, 90.0]),
            "a bundle without a pinned bbox must fall back visibly, not silently"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}
