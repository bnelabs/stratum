//! Live sources: HTTPS fetch with a SHA-256-pinned local cache, and
//! GeoJSON parsing into the typed layer model.

use serde_json::Value;
use std::path::PathBuf;

pub fn cache_dir() -> PathBuf {
    if let Ok(dir) = std::env::var("STRATUM_CACHE") {
        return PathBuf::from(dir);
    }
    let home = std::env::var("HOME").unwrap_or_else(|_| ".".into());
    PathBuf::from(home).join(".cache").join("stratum")
}

pub fn fetch_cached(url: &str) -> Result<Vec<u8>, String> {
    if !url.starts_with("https://") && !url.starts_with("http://") {
        return Err(format!("unsupported URL {url}"));
    }
    let key = stratum_core::receipt::sha256_hex(url.as_bytes());
    let dir = cache_dir();
    std::fs::create_dir_all(&dir).map_err(|e| format!("cache dir: {e}"))?;
    let path = dir.join(&key);
    if path.is_file() {
        return std::fs::read(&path).map_err(|e| format!("read cache: {e}"));
    }
    let agent = ureq::AgentBuilder::new()
        .timeout_connect(std::time::Duration::from_secs(10))
        .timeout_read(std::time::Duration::from_secs(60))
        .build();
    let response = agent
        .get(url)
        .call()
        .map_err(|e| format!("GET {url}: {e}"))?;
    let mut reader = response.into_reader();
    let mut body: Vec<u8> = Vec::new();
    let mut buf = [0u8; 16384];
    let cap = 64 * 1024 * 1024;
    loop {
        let n = std::io::Read::read(&mut reader, &mut buf)
            .map_err(|e| format!("read body: {e}"))?;
        if n == 0 {
            break;
        }
        body.extend_from_slice(&buf[..n]);
        // A silent break here truncated oversized responses mid-stream and
        // cached the corrupt prefix; error instead so callers see the truth.
        if body.len() > cap {
            return Err(format!(
                "GET {url}: response exceeds the {cap}-byte cache cap"
            ));
        }
    }
    if body.is_empty() {
        return Err(format!("empty response from {url}"));
    }
    // Unique tmp name: a fixed ".tmp" suffix races when two fetches run
    // concurrently (both write the same file before either renames it).
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let tmp = path.with_extension(format!("{}.{}.tmp", std::process::id(), nanos));
    std::fs::write(&tmp, &body).map_err(|e| format!("write cache: {e}"))?;
    std::fs::rename(&tmp, &path).map_err(|e| format!("rename cache: {e}"))?;
    Ok(body)
}

/// Parse a USGS-style GeoJSON FeatureCollection into points.
pub fn parse_geojson(bytes: &[u8]) -> Result<super::LayerData, String> {
    let text = std::str::from_utf8(bytes).map_err(|e| format!("utf8: {e}"))?;
    let root: Value = serde_json::from_str(text).map_err(|e| format!("json: {e}"))?;
    let mut points = Vec::new();
    let features = root
        .get("features")
        .and_then(Value::as_array)
        .ok_or("no features array")?;
    for feature in features {
        let geometry = feature.get("geometry").ok_or("feature without geometry")?;
        let coords = geometry.get("coordinates").ok_or("geometry without coordinates")?;
        let (lon, lat) = match (coords.get(0).and_then(Value::as_f64), coords.get(1).and_then(Value::as_f64)) {
            (Some(lon), Some(lat)) => (lon, lat),
            _ => continue,
        };
        let props = feature.get("properties").cloned().unwrap_or(Value::Null);
        let label = props
            .get("place")
            .and_then(Value::as_str)
            .or_else(|| props.get("name").and_then(Value::as_str))
            .unwrap_or("event")
            .to_string();
        let magnitude = props.get("mag").and_then(Value::as_f64);
        points.push(super::Point {
            lat,
            lon,
            label,
            magnitude,
        });
    }
    Ok(super::LayerData {
        layer_id: "live".into(),
        title: "live layer".into(),
        citation: "live source".into(),
        sha256: stratum_core::receipt::sha256_hex(bytes),
                points,
        polylines: Vec::new(),
        raster_png: Vec::new(),
    })
}

/// Macrostrat v2: stratigraphic columns near a point. Only the `units`
/// endpoint is spatially filtered; the coordinates live on columns, so
/// units are fetched first and joined by `col_id`.
pub fn macrostrat_query(lon: f64, lat: f64, radius_km: f64, limit: usize) -> String {
    format!(
        "https://macrostrat.org/api/v2/units?lon={lon}&lat={lat}&radius={radius_km}&limit={limit}"
    )
}

pub fn parse_macrostrat(url: &str) -> Result<super::LayerData, String> {
    let bytes = fetch_cached(url)?;
    let root: Value = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    let units = root
        .get("success")
        .and_then(|s| s.get("data"))
        .and_then(Value::as_array)
        .ok_or("macrostrat: no units array")?;
    let mut col_ids: Vec<i64> = Vec::new();
    for u in units {
        if let Some(cid) = u.get("col_id").and_then(Value::as_i64) {
            if !col_ids.contains(&cid) {
                col_ids.push(cid);
            }
        }
        if col_ids.len() >= 60 {
            break;
        }
    }
    let mut points = Vec::new();
    for cid in col_ids {
        let curl = format!("https://macrostrat.org/api/v2/columns?col_id={cid}");
        let cbytes = fetch_cached(&curl)?;
        let croot: Value = serde_json::from_slice(&cbytes).map_err(|e| e.to_string())?;
        let rec = croot
            .get("success")
            .and_then(|s| s.get("data"))
            .and_then(Value::as_array)
            .and_then(|a| a.first().cloned())
            .ok_or_else(|| format!("macrostrat: column {cid} not found"))?;
        let lat: f64 = rec
            .get("lat")
            .and_then(Value::as_str)
            .and_then(|s| s.parse().ok())
            .ok_or("macrostrat: column without lat")?;
        let lon: f64 = rec
            .get("lng")
            .and_then(Value::as_str)
            .and_then(|s| s.parse().ok())
            .ok_or("macrostrat: column without lng")?;
        let name = rec
            .get("col_name")
            .and_then(Value::as_str)
            .unwrap_or("column")
            .to_string();
        points.push(super::Point {
            lat,
            lon,
            label: name,
            magnitude: None,
        });
    }
    Ok(super::LayerData {
        layer_id: "live".into(),
        title: "live layer".into(),
        citation: "live source".into(),
        sha256: stratum_core::receipt::sha256_hex(&bytes),
        points,
        polylines: Vec::new(),
        raster_png: Vec::new(),
    })
}

/// Build a USGS FDSN earthquake query URL for a region.
pub fn usgs_eq_query(lat: f64, lon: f64, radius_km: f64, starttime: &str) -> String {
    format!(
        "https://earthquake.usgs.gov/fdsnws/event/1/query?format=geojson&latitude={lat}&longitude={lon}&maxradiuskm={radius_km}&starttime={starttime}&minmagnitude=2"
    )
}