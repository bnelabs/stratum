//! NASA EONET: open natural-event feed (volcanoes, wildfires, storms...).
//! Used as a live layer source: open volcano events become points dated by
//! their detection time, which is genuinely new information next to the
//! bundled catalogue.

use serde_json::Value;

use crate::live::fetch_cached;

pub struct EonetEvent {
    pub title: String,
    pub lon: f64,
    pub lat: f64,
    pub date: String,
}

pub const VOLCANOES_URL: &str =
    "https://eonet.gsfc.nasa.gov/api/v3/events?category=volcanoes&status=open&limit=250";

pub fn fetch_volcano_events(url: &str) -> Result<Vec<EonetEvent>, String> {
    let bytes = fetch_cached(url)?;
    let text = std::str::from_utf8(&bytes).map_err(|e| format!("utf8: {e}"))?;
    let root: Value = serde_json::from_str(text).map_err(|e| format!("json: {e}"))?;
    let mut out = Vec::new();
    if let Some(events) = root.get("events").and_then(|e| e.as_array()) {
        for ev in events {
            let title = ev
                .get("title")
                .and_then(|v| v.as_str())
                .unwrap_or("?")
                .to_string();
            let geom = ev.get("geometry").and_then(|g| g.as_array()).and_then(|a| a.first());
            let (lon, lat) = match geom.and_then(|g| g.get("coordinates")).and_then(|c| c.as_array())
            {
                Some(c) if c.len() >= 2 => match (c[0].as_f64(), c[1].as_f64()) {
                    (Some(lo), Some(la)) => (lo, la),
                    _ => continue,
                },
                _ => continue,
            };
            let date = geom
                .and_then(|g| g.get("date"))
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string();
            out.push(EonetEvent { title, lon, lat, date });
        }
    }
    Ok(out)
}