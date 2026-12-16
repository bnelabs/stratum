//! bundle packing, software globe rendering and the static study server.

use std::io::Write;
use std::path::Path;

/// Okabe-Ito palette for layers, matching stratum-viz.
const PALETTE: [[u8; 3]; 8] = [
    [0, 114, 178],
    [230, 159, 0],
    [0, 158, 115],
    [213, 94, 0],
    [204, 121, 167],
    [86, 180, 233],
    [0, 114, 178],
    [200, 200, 200],
];

#[allow(dead_code)]
pub struct PackedLayer {
    pub id: String,
    pub title: String,
    pub citation: String,
    pub color: [u8; 3],
    pub points: Vec<(f64, f64)>,
    pub polylines: Vec<Vec<(f64, f64)>>,
    pub raster_b64: Option<String>,
    pub raster_bbox: Option<(f64, f64, f64, f64)>,
}

pub fn pack_bundle(dir: &Path) -> Result<serde_json::Value, String> {
    let layers_dir = dir.join("layers");
    let entries = std::fs::read_dir(&layers_dir).map_err(|e| e.to_string())?;
    let mut ids: Vec<String> = Vec::new();
    for entry in entries.flatten() {
        let name = entry.file_name().to_string_lossy().to_string();
        if name.ends_with(".json") {
            ids.push(name.trim_end_matches(".json").to_string());
        }
    }
    ids.sort();
    let mut layers = Vec::new();
    for (i, id) in ids.iter().enumerate() {
        let text = std::fs::read_to_string(layers_dir.join(format!("{id}.json"))).map_err(|e| e.to_string())?;
        let value: serde_json::Value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
        let points: Vec<(f64, f64)> = value
            .get("points")
            .and_then(|v| v.as_array())
            .map(|arr| {
                arr.iter()
                    .filter_map(|p| {
                        Some((
                            p.get("lat")?.as_f64()?,
                            p.get("lon")?.as_f64()?,
                        ))
                    })
                    .collect()
            })
            .unwrap_or_default();
        let polylines: Vec<Vec<(f64, f64)>> = value
            .get("polylines")
            .and_then(|v| v.as_array())
            .map(|arr| {
                arr.iter()
                    .filter_map(|t| {
                        t.get("points")?.as_array().map(|coords| {
                            coords
                                .iter()
                                .filter_map(|c| Some((c.get(0)?.as_f64()?, c.get(1)?.as_f64()?)))
                                .collect()
                        })
                    })
                    .collect()
            })
            .unwrap_or_default();
        let raster_path = layers_dir.join(format!("{id}.raster.png"));
        let (raster_b64, raster_bbox) = if raster_path.is_file() {
            let bytes = std::fs::read(&raster_path).map_err(|e| e.to_string())?;
            let bbox = value
                .get("bbox")
                .and_then(|v| v.as_array())
                .and_then(|a| {
                    if a.len() == 4 {
                        Some((
                            a[0].as_f64()?,
                            a[1].as_f64()?,
                            a[2].as_f64()?,
                            a[3].as_f64()?,
                        ))
                    } else {
                        None
                    }
                })
                .unwrap_or((-180.0, -90.0, 180.0, 90.0));
            (Some(stratum_view::b64_encode(&bytes)), Some(bbox))
        } else {
            (None, None)
        };
        layers.push(serde_json::json!({
            "id": id,
            "title": value.get("title").cloned().unwrap_or(serde_json::Value::Null),
            "citation": value.get("citation").cloned().unwrap_or(serde_json::Value::Null),
            "source": value.get("source").cloned().unwrap_or(serde_json::Value::Null),
            "endpoint": value.get("endpoint").cloned().unwrap_or(serde_json::Value::Null),
            "license": value.get("license").cloned().unwrap_or(serde_json::Value::Null),
            "sha256": value.get("sha256").cloned().unwrap_or(serde_json::Value::Null),
            "color": PALETTE[i % PALETTE.len()],
            "points": points,
            "polylines": polylines,
            "raster_b64": raster_b64,
            "raster_bbox": raster_bbox,
        }));
    }
    let study_text = std::fs::read_to_string(dir.join("study.json")).map_err(|e| e.to_string())?;
    let study = serde_json::from_str::<serde_json::Value>(&study_text)
        .map_err(|e| e.to_string())?;
    Ok(serde_json::json!({ "study": study, "layers": layers }))
}

pub fn pack(dir: &Path, out: &Path) -> Result<String, String> {
    let bundle = pack_bundle(dir)?;
    let json = serde_json::to_string(&bundle).map_err(|e| e.to_string())?;
    std::fs::write(out, &json).map_err(|e| e.to_string())?;
    Ok(format!("wrote {}", out.display()))
}

pub fn geo_layers(bundle: &serde_json::Value) -> Vec<stratum_view::GeoLayer> {
    bundle
        .get("layers")
        .and_then(|v| v.as_array())
        .map(|arr| {
            arr.iter()
                .map(|l| stratum_view::GeoLayer {
                    id: l.get("id").and_then(|v| v.as_str()).unwrap_or("?").to_string(),
                    color: l
                        .get("color")
                        .and_then(|v| v.as_array())
                        .map(|c| {
                            [
                                c.get(0).and_then(|v| v.as_u64()).unwrap_or(200) as u8,
                                c.get(1).and_then(|v| v.as_u64()).unwrap_or(200) as u8,
                                c.get(2).and_then(|v| v.as_u64()).unwrap_or(200) as u8,
                            ]
                        })
                        .unwrap_or([200, 200, 200]),
                    points: l
                        .get("points")
                        .and_then(|v| v.as_array())
                        .map(|a| {
                            a.iter()
                                .filter_map(|p| {
                                    Some((p.get(0)?.as_f64()?, p.get(1)?.as_f64()?))
                                })
                                .collect()
                        })
                        .unwrap_or_default(),
                    polylines: l
                        .get("polylines")
                        .and_then(|v| v.as_array())
                        .map(|a| {
                            a.iter()
                                .filter_map(|t| {
                                    t.as_array().map(|coords| {
                                        coords
                                            .iter()
                                            .filter_map(|c| {
                                                Some((
                                                    c.get(0)?.as_f64()?,
                                                    c.get(1)?.as_f64()?,
                                                ))
                                            })
                                            .collect()
                                    })
                                })
                                .collect()
                        })
                        .unwrap_or_default(),
                })
                .collect()
        })
        .unwrap_or_default()
}

pub fn raster_of(bundle: &serde_json::Value, id: &str) -> Option<(Vec<u8>, f64, f64, f64, f64)> {
    let layer = bundle
        .get("layers")
        .and_then(|v| v.as_array())?
        .iter()
        .find(|l| l.get("id").and_then(|v| v.as_str()) == Some(id))?;
    let b64 = layer.get("raster_b64")?.as_str()?;
    let png = stratum_view::b64_decode(b64).ok()?;
    let bbox = layer.get("raster_bbox")?.as_array()?;
    Some((
        png,
        bbox.get(0)?.as_f64()?,
        bbox.get(1)?.as_f64()?,
        bbox.get(2)?.as_f64()?,
        bbox.get(3)?.as_f64()?,
    ))
}

pub fn globe(
    dir: &Path,
    out: &Path,
    lon: f64,
    lat: f64,
    size: usize,
    raster_id: Option<&str>,
) -> Result<String, String> {
    let bundle = pack_bundle(dir)?;
    let layers = geo_layers(&bundle);
    let raster = raster_id.and_then(|id| raster_of(&bundle, id));
    let png = stratum_view::render_globe(
        &layers,
        &stratum_view::GlobeParams {
            lon,
            lat,
            size,
            raster,
        },
    )?;
    std::fs::write(out, &png).map_err(|e| e.to_string())?;
    Ok(format!("wrote {} ({} bytes)", out.display(), png.len()))
}

/// Minimal static server: serves the web assets plus /bundle.json built
/// on the fly from a study bundle directory. No dependencies, no threads.
pub fn serve(bundle_dir: &Path, web_dir: &Path, port: u16) -> Result<String, String> {
    let listener = std::net::TcpListener::bind(("127.0.0.1", port)).map_err(|e| e.to_string())?;
    let addr = listener.local_addr().map_err(|e| e.to_string())?;
    eprintln!("serving stratum viewer at http://{addr}/ (ctrl-c to stop)");
    let bundle_cache = pack_bundle(bundle_dir)?;
    for stream in listener.incoming() {
        let Ok(mut stream) = stream else { continue };
        let mut buf = [0u8; 4096];
        let n = std::io::Read::read(&mut stream, &mut buf).unwrap_or(0);
        let request = String::from_utf8_lossy(&buf[..n]).to_string();
        let path = request
            .lines()
            .next()
            .and_then(|l| l.split_whitespace().nth(1))
            .unwrap_or("/")
            .to_string();
        let path = path.trim_start_matches('/');
        let (bytes, ctype): (Vec<u8>, &str) = if path.is_empty() || path == "index.html" {
            (
                std::fs::read(web_dir.join("index.html")).unwrap_or_default(),
                "text/html",
            )
        } else if path == "stratum_web.js" {
            (
                std::fs::read(web_dir.join("stratum_web.js")).unwrap_or_default(),
                "text/javascript",
            )
        } else if path == "stratum_web_bg.wasm" {
            (
                std::fs::read(web_dir.join("stratum_web_bg.wasm")).unwrap_or_default(),
                "application/wasm",
            )
        } else if path == "bundle.json" {
            (
                serde_json::to_vec(&bundle_cache).unwrap_or_default(),
                "application/json",
            )
        } else {
            (std::fs::read(web_dir.join(&path)).unwrap_or_default(), "application/octet-stream")
        };
        let header = format!(
            "HTTP/1.1 200 OK\r\ncontent-type: {ctype}\r\ncontent-length: {}\r\nconnection: close\r\n\r\n",
            bytes.len()
        );
        let _ = stream.write_all(header.as_bytes());
        let _ = stream.write_all(&bytes);
        let _ = stream.flush();
    }
    Ok("server stopped".to_string())
}