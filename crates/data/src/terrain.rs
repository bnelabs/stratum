//! DEM hillshade backdrops from the Open Topo Data public API (SRTM 30 m,
//! no API key). A coarse lat/lon grid is fetched in batches of 100 points,
//! box-smoothed, hillshaded and written as a grayscale PNG. Every batch URL
//! goes through [`crate::live::fetch_cached`], so studies replay offline and
//! each fetch is SHA-256 pinned.
//!
//! (The classic Mapzen terrarium tile bucket was evaluated first and
//! rejected: its z6 tiles carry a checkerboard of void pixels that stripes
//! the hillshade. See docs/CALIBRATION.md.)

use serde_json::Value;

pub struct TerrainRequest {
    pub west: f64,
    pub south: f64,
    pub east: f64,
    pub north: f64,
    /// grid resolution along longitude; latitude follows the aspect ratio
    pub grid: usize,
}

/// Fetch one batch of `lat,lon` points; returns elevations in metres.
fn fetch_batch(points: &[(f64, f64)]) -> Result<Vec<f64>, String> {
    let locs: Vec<String> = points
        .iter()
        .map(|(la, lo)| format!("{la:.5},{lo:.5}"))
        .collect();
    let url = format!(
        "https://api.opentopodata.org/v1/srtm30m?locations={}",
        locs.join("|")
    );
    // the free tier rate-limits; back off on 429 instead of failing the study
    let bytes = loop {
        match crate::live::fetch_cached(&url) {
            Ok(b) => break b,
            Err(e) if e.contains("429") => {
                std::thread::sleep(std::time::Duration::from_millis(2500));
            }
            Err(e) => return Err(e),
        }
    };
    let text = std::str::from_utf8(&bytes).map_err(|e| e.to_string())?;
    let root: Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
    let results = root
        .get("results")
        .and_then(Value::as_array)
        .ok_or_else(|| format!("opentopodata: no results: {text}"))?;
    if results.len() != points.len() {
        return Err("opentopodata: result count mismatch".into());
    }
    Ok(results
        .iter()
        .map(|r| {
            // null over water outside SRTM coverage: sea level is fine
            r.get("elevation").and_then(Value::as_f64).unwrap_or(0.0)
        })
        .collect())
}

/// Fetch, smooth, hillshade; returns a grayscale PNG.
pub fn build(req: &TerrainRequest) -> Result<Vec<u8>, String> {
    let nw = req.grid.max(16);
    let ne = ((nw as f64) * (req.north - req.south) / (req.east - req.west)).round() as usize;
    let mut elev = vec![0f64; nw * ne];
    let mut batch: Vec<(f64, f64)> = Vec::new();
    let mut batch_base = 0usize;
    let mut flush = |batch: &mut Vec<(f64, f64)>,
                     elev: &mut Vec<f64>,
                     nw: usize,
                     batch_base: usize|
     -> Result<(), String> {
        if batch.is_empty() {
            return Ok(());
        }
        let vals = fetch_batch(batch)?;
        for (i, v) in vals.into_iter().enumerate() {
            elev[batch_base + i] = v;
        }
        batch.clear();
        Ok(())
    };
    for oy in 0..ne {
        for ox in 0..nw {
            let lon = req.west + (req.east - req.west) * (ox as f64 + 0.5) / nw as f64;
            let lat = req.north - (req.north - req.south) * (oy as f64 + 0.5) / ne as f64;
            let idx = oy * nw + ox;
            let _ = idx;
            batch.push((lat, lon));
            if batch.len() == 100 {
                batch_base = idx - batch.len() + 1;
                flush(&mut batch, &mut elev, nw, batch_base)?;
                // stay under the free-tier rate limit
                std::thread::sleep(std::time::Duration::from_millis(300));
            }
        }
    }
    flush(&mut batch, &mut elev, nw, batch_base)?;
    // sea level sanity: SRTM returns 0 or small negatives over water
    let mut e = elev;
    // one box-smooth pass to suppress SRTM speckle
    let mut sm = vec![0f64; e.len()];
    for oy in 0..ne {
        for ox in 0..nw {
            let mut acc = 0.0;
            let mut n = 0;
            for dy in -1i64..=1 {
                for dx in -1i64..=1 {
                    let yy = (oy as i64 + dy).clamp(0, ne as i64 - 1) as usize;
                    let xx = (ox as i64 + dx).clamp(0, nw as i64 - 1) as usize;
                    acc += e[yy * nw + xx];
                    n += 1;
                }
            }
            sm[oy * nw + ox] = acc / n as f64;
        }
    }
    e = sm;

    // hillshade: light from NW at 45 degrees altitude
    let lat0 = (req.north + req.south) / 2.0;
    let dlon = (req.east - req.west) / nw as f64;
    let cell_m = 111320.0 * dlon * lat0.to_radians().cos();
    let az = 315.0f64.to_radians();
    let alt = 45.0f64.to_radians();
    let lx = alt.cos() * az.sin();
    let ly = alt.cos() * az.cos();
    let lz = alt.sin();
    let mut shade = vec![0u8; nw * ne];
    let mut dots = vec![0f64; nw * ne];
    for oy in 0..ne {
        for ox in 0..nw {
            let xl = e[oy * nw + ox.saturating_sub(1)];
            let xr = e[oy * nw + (ox + 1).min(nw - 1)];
            let yu = e[oy.saturating_sub(1) * nw + ox];
            let yd = e[(oy + 1).min(ne - 1) * nw + ox];
            // vertical exaggeration: at ~15 km spacing real gradients are
            // ~1e-2 and the shade would come out featureless
            let gx = (xr - xl) / (2.0 * cell_m) * 25.0;
            let gs = (yd - yu) / (2.0 * cell_m) * 25.0;
            let nx = -gx;
            let ny = gs;
            let nz = 1.0;
            let len = (nx * nx + ny * ny + nz * nz).sqrt();
            let dot = (nx * lx + ny * ly + nz * lz) / len;
            dots[oy * nw + ox] = dot.max(0.0);
        }
    }

    // min-max stretch so the backdrop actually shows relief
    let dmin = dots.iter().cloned().fold(f64::INFINITY, f64::min);
    let dmax = dots.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let span = (dmax - dmin).max(1e-9);
    for i in 0..dots.len() {
        shade[i] = (30.0 + 210.0 * (dots[i] - dmin) / span).clamp(0.0, 255.0) as u8;
    }

    // encode grayscale PNG
    let mut png_bytes: Vec<u8> = Vec::new();
    {
        let mut encoder = png::Encoder::new(&mut png_bytes, nw as u32, ne as u32);
        encoder.set_color(png::ColorType::Grayscale);
        encoder.set_depth(png::BitDepth::Eight);
        let mut writer = encoder.write_header().map_err(|e| e.to_string())?;
        writer.write_image_data(&shade).map_err(|e| e.to_string())?;
    }
    Ok(png_bytes)
}