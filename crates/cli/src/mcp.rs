//! Local MCP stdio server: her AI harness attaches here and drives the same
//! engine as the CLI. Tools are thin wrappers over stratum-sim and stratum-paper.

use serde_json::{json, Value};
use std::io::{BufRead, Write};

fn tools() -> Vec<(&'static str, &'static str, Value)> {
    vec![
    (
        "list_layers",
        "List bundled and live layer sources known to stratum",
        json!({ "type": "object", "properties": {} }),
    ),
    (
        "fetch_layer",
        "Fetch and pin a live layer (URL must be http/https)",
        json!({
            "type": "object",
            "properties": { "url": { "type": "string" } },
            "required": ["url"],
        }),
    ),
    (
        "run_study",
        "Execute a study graph JSON (inline string) and return the bundle summary",
        json!({
            "type": "object",
            "properties": {
                "study_json": { "type": "string" },
                "out_dir": { "type": "string" },
            },
            "required": ["study_json"],
        }),
    ),
    (
        "equilibrium_path",
        "Equilibrium phases along a P-T path for a whole-rock assay (oxides wt%, T/P range, steps). Returns every row with all distinct basins (coexisting equilibria) - pick by geological context, not by lowest objective alone",
        json!({
            "type": "object",
            "properties": {
                "oxides": { "type": "object", "description": "oxide name -> wt%, e.g. {\"SiO2\": 50.5}" },
                "t_min_c": { "type": "number" }, "t_max_c": { "type": "number" },
                "p_min_kbar": { "type": "number" }, "p_max_kbar": { "type": "number" },
                "steps": { "type": "integer" },
                "name": { "type": "string" }, "citation": { "type": "string" },
            },
            "required": ["oxides", "t_min_c", "t_max_c", "p_min_kbar", "p_max_kbar", "steps"],
        }),
    ),
    (
        "verify_bundle",
        "Re-verify every receipt (inputs and outputs) of a study bundle directory",
        json!({
            "type": "object",
            "properties": { "bundle_dir": { "type": "string" } },
            "required": ["bundle_dir"],
        }),
    ),
    (
        "build_paper",
        "Compile an existing study bundle directory to a typst PDF",
        json!({
            "type": "object",
            "properties": {
                "bundle_dir": { "type": "string" },
                "out_pdf": { "type": "string" },
            },
            "required": ["bundle_dir"],
        }),
    ),
    ]
}

pub fn serve() -> Result<(), String> {
    let stdin = std::io::stdin();
    let mut stdout = std::io::stdout();
    for line in stdin.lock().lines() {
        let line = line.map_err(|e| e.to_string())?;
        if line.trim().is_empty() {
            continue;
        }
        let request: Value = match serde_json::from_str(&line) {
            Ok(v) => v,
            Err(e) => {
                let _ = writeln!(stdout, "{}", error_response(Value::Null, -32700, &e.to_string()));
                let _ = stdout.flush();
                continue;
            }
        };
        let id = request.get("id").cloned().unwrap_or(Value::Null);
        let method = request.get("method").and_then(Value::as_str).unwrap_or("");
        let response = match method {
            "initialize" => json!({
                "jsonrpc": "2.0", "id": id,
                "result": {
                    "protocolVersion": "2024-11-05",
                    "serverInfo": { "name": "stratum", "version": env!("CARGO_PKG_VERSION") },
                    "capabilities": { "tools": {} },
                }
            }),
            "tools/list" => json!({
                "jsonrpc": "2.0", "id": id,
                "result": {
                    "tools": tools().iter().map(|(name, desc, schema)| json!({
                        "name": name, "description": desc, "inputSchema": schema,
                    })).collect::<Vec<_>>()
                }
            }),
            "tools/call" => {
                let params = request.get("params").cloned().unwrap_or(json!({}));
                let name = params.get("name").and_then(Value::as_str).unwrap_or("");
                let args = params.get("arguments").cloned().unwrap_or(json!({}));
                match call_tool(name, &args) {
                    Ok(value) => json!({
                        "jsonrpc": "2.0", "id": id,
                        "result": { "content": [{ "type": "text", "text": value.to_string() }], "isError": false }
                    }),
                    Err(e) => json!({
                        "jsonrpc": "2.0", "id": id,
                        "result": { "content": [{ "type": "text", "text": e }], "isError": true }
                    }),
                }
            }
            "notifications/cancelled" | "initialized" => continue,
            other => error_response(id, -32601, &format!("unknown method {other}")),
        };
        let _ = writeln!(stdout, "{}", serde_json::to_string(&response).unwrap());
        let _ = stdout.flush();
    }
    Ok(())
}

fn error_response(id: Value, code: i64, message: &str) -> Value {
    json!({ "jsonrpc": "2.0", "id": id, "error": { "code": code, "message": message } })
}

fn call_tool(name: &str, args: &Value) -> Result<Value, String> {
    match name {
        "list_layers" => {
            let mut layers = vec![
                json!({ "id": "volcanoes", "kind": "bundled", "citation": "Smithsonian GVP (bundled edition)" }),
                json!({ "id": "plate-boundaries", "kind": "bundled", "citation": "Bird (2003)" }),
                json!({ "id": "usgs-fdsn", "kind": "live", "note": "seismicity via usgs_eq_query(lat, lon, radius_km, starttime)" }),
                json!({ "id": "copernicus-glo30", "kind": "live", "note": "COG DEM by tile name Nxx_00_Eyyy_00" }),
            ];
            if let Some(url) = args.get("url").and_then(Value::as_str) {
                layers.push(json!({ "id": "custom", "kind": "live", "url": url }));
            }
            Ok(json!({ "layers": layers }))
        }
        "fetch_layer" => {
            let url = args
                .get("url")
                .and_then(Value::as_str)
                .ok_or("fetch_layer needs url")?;
            let bytes = stratum_data::live::fetch_cached(url)?;
            let data = stratum_data::live::parse_geojson(&bytes)?;
            Ok(json!({
                "sha256": data.sha256,
                "points": data.points.len(),
                "polylines": data.polylines.len(),
            }))
        }
        "run_study" => {
            let text = args
                .get("study_json")
                .and_then(Value::as_str)
                .ok_or("run_study needs study_json")?;
            let doc: stratum_core::types::StudyDoc =
                serde_json::from_str(text).map_err(|e| e.to_string())?;
            let out = std::path::PathBuf::from(
                args.get("out_dir")
                    .and_then(Value::as_str)
                    .unwrap_or("out/mcp-study"),
            );
            let bundle = stratum_sim::run_study(&doc, &out)?;
            Ok(bundle.summary)
        }
        "equilibrium_path" => {
            let oxides_obj = args.get("oxides").and_then(Value::as_object).ok_or("equilibrium_path needs oxides object")?;
            let num = |k: &str| args.get(k).and_then(Value::as_f64).ok_or_else(|| format!("equilibrium_path needs {k}"));
            let steps = args.get("steps").and_then(Value::as_u64).ok_or("equilibrium_path needs steps")? as usize;
            let assay = stratum_core::types::WholeRockAssay {
                name: args.get("name").and_then(Value::as_str).unwrap_or("mcp-assay").to_string(),
                oxides_wt_pct: oxides_obj.iter().map(|(k, v)| v.as_f64().map(|w| (k.clone(), w)).ok_or_else(|| format!("oxide {k} not a number"))).collect::<Result<Vec<_>, _>>()?,
                citation: args.get("citation").and_then(Value::as_str).unwrap_or("via stratum MCP").to_string(),
            };
            let path = stratum_core::types::PtPath {
                p_min_kbar: num("p_min_kbar")?, p_max_kbar: num("p_max_kbar")?,
                t_min_c: num("t_min_c")?, t_max_c: num("t_max_c")?, steps,
            };
            stratum_sim::run_whole_rock_pt(&assay, &path)
        }
        "verify_bundle" => {
            let dir = args.get("bundle_dir").and_then(Value::as_str).ok_or("verify_bundle needs bundle_dir")?;
            Ok(json!({ "result": stratum_sim::verify_bundle(std::path::Path::new(dir))? }))
        }
        "build_paper" => {
            let dir = args
                .get("bundle_dir")
                .and_then(Value::as_str)
                .ok_or("build_paper needs bundle_dir")?;
            let out = std::path::PathBuf::from(
                args.get("out_pdf")
                    .and_then(Value::as_str)
                    .unwrap_or("out/mcp-study/paper.pdf"),
            );
            let path = stratum_paper::compile_from_bundle(std::path::Path::new(dir), &out)?;
            Ok(json!({ "paper": path.to_string_lossy() }))
        }
        other => Err(format!("unknown tool {other}")),
    }
}