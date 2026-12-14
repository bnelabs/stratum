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
    loop {
        let n = std::io::Read::read(&mut reader, &mut buf)
            .map_err(|e| format!("read body: {e}"))?;
        if n == 0 {
            break;
        }
        body.extend_from_slice(&buf[..n]);
        if body.len() >= 64 * 1024 * 1024 {
            break;
        }
    }
    if body.is_empty() {
        return Err(format!("empty response from {url}"));
    }
    let tmp = path.with_extension("tmp");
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
    })
}

/// Build a USGS FDSN earthquake query URL for a region.
pub fn usgs_eq_query(lat: f64, lon: f64, radius_km: f64, starttime: &str) -> String {
    format!(
        "https://earthquake.usgs.gov/fdsnws/event/1/query?format=geojson&latitude={lat}&longitude={lon}&maxradiuskm={radius_km}&starttime={starttime}&minmagnitude=2"
    )
}