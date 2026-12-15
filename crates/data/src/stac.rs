//! STAC item search against a public STAC API (Element 84 Earth Search by
//! default). Returns item ids, datetimes, bboxes and the first COG href so
//! the CLI can chain `stratum stac` into `stratum cog`.

use serde_json::{json, Value};

pub struct StacItem {
    pub id: String,
    pub collection: String,
    pub datetime: Option<String>,
    pub bbox: [f64; 4],
    pub href: String,
    /// (asset key, href) for every asset of the item, in JSON order.
    pub assets: Vec<(String, String)>,
}

pub const DEFAULT_ENDPOINT: &str = "https://earth-search.aws.element84.com/v1/search";

pub fn search(
    endpoint: &str,
    west: f64,
    south: f64,
    east: f64,
    north: f64,
    collection: Option<&str>,
    limit: u32,
) -> Result<Vec<StacItem>, String> {
    let mut body = json!({
        "intersects": {
            "type": "Polygon",
            "coordinates": [[
                [west, south], [east, south], [east, north], [west, north], [west, south]
            ]]
        },
        "limit": limit
    });
    if let Some(c) = collection {
        body["collections"] = json!([c]);
    }
    let agent = ureq::AgentBuilder::new()
        .timeout_connect(std::time::Duration::from_secs(10))
        .timeout_read(std::time::Duration::from_secs(60))
        .build();
    let resp = agent
        .post(endpoint)
        .set("Content-Type", "application/json")
        .send_string(&body.to_string())
        .map_err(|e| format!("STAC search {endpoint}: {e}"))?;
    let text = resp
        .into_string()
        .map_err(|e| format!("STAC body: {e}"))?;
    let root: Value = serde_json::from_str(&text).map_err(|e| format!("STAC json: {e}"))?;
    let mut out = Vec::new();
    if let Some(features) = root.get("features").and_then(|f| f.as_array()) {
        for f in features {
            let id = f
                .get("id")
                .and_then(|v| v.as_str())
                .unwrap_or("?")
                .to_string();
            let collection = f
                .get("collection")
                .and_then(|v| v.as_str())
                .unwrap_or("?")
                .to_string();
            let datetime = f
                .get("properties")
                .and_then(|p| p.get("datetime"))
                .and_then(|v| v.as_str())
                .map(|s| s.to_string());
            let bbox = f
                .get("bbox")
                .and_then(|b| b.as_array())
                .and_then(|b| {
                    if b.len() >= 4 {
                        Some([
                            b[0].as_f64()?,
                            b[1].as_f64()?,
                            b[2].as_f64()?,
                            b[3].as_f64()?,
                        ])
                    } else if b.len() >= 6 {
                        Some([b[0].as_f64()?, b[1].as_f64()?, b[3].as_f64()?, b[4].as_f64()?])
                    } else {
                        None
                    }
                })
                .unwrap_or([0.0; 4]);
            let assets: Vec<(String, String)> = f
                .get("assets")
                .and_then(|a| a.as_object())
                .map(|m| {
                    m.iter()
                        .filter_map(|(k, v)| {
                            v.get("href")
                                .and_then(|h| h.as_str())
                                .map(|h| (k.clone(), h.to_string()))
                        })
                        .collect()
                })
                .unwrap_or_default();
            let href = assets.first().map(|a| a.1.clone()).unwrap_or_default();
            out.push(StacItem {
                id,
                collection,
                datetime,
                bbox,
                href,
                assets,
            });
        }
    }
    Ok(out)
}