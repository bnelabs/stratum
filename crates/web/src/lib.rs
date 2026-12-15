//! stratum-web: interactive equirectangular map viewer compiled to wasm.
//!
//! The page loads one self-contained bundle.json (study + layers + rasters,
//! produced by `stratum pack`) and hands it to [`load_bundle`]. All drawing,
//! projection and layer toggling happens in Rust; the page only forwards
//! pointer events and blits the resulting ImageData.

use wasm_bindgen::prelude::*;
use web_sys::{CanvasRenderingContext2d, HtmlCanvasElement};

struct LayerData {
    id: String,
    title: String,
    color: [u8; 3],
    points: Vec<(f64, f64)>,
    polylines: Vec<Vec<(f64, f64)>>,
    raster: Option<stratum_view::Raster>,
    bbox: Option<(f64, f64, f64, f64)>,
    visible: bool,
}

struct State {
    layers: Vec<LayerData>,
    title: String,
    center_lon: f64,
    center_lat: f64,
    scale: f64, // pixels per degree of longitude
}

static mut STATE: Option<State> = None;

fn state() -> Option<&'static mut State> {
    // addr_of_mut keeps the mutable-static reference within the borrow rules
    unsafe { Option::as_mut(&mut *std::ptr::addr_of_mut!(STATE)) }
}

#[wasm_bindgen]
pub fn load_bundle(json: &str) -> Result<(), JsValue> {
    let bundle: serde_json::Value = serde_json::from_str(json).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let title = bundle
        .pointer("/study/title")
        .and_then(|v| v.as_str())
        .unwrap_or("untitled study")
        .to_string();
    let mut layers = Vec::new();
    for layer in bundle
        .get("layers")
        .and_then(|v| v.as_array())
        .map(|a| a.as_slice())
        .unwrap_or(&[])
    {
        let id = layer.get("id").and_then(|v| v.as_str()).unwrap_or("?").to_string();
        let lt = layer
            .get("title")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        let color = layer
            .get("color")
            .and_then(|v| v.as_array())
            .map(|c| {
                [
                    c.first().and_then(|v| v.as_u64()).unwrap_or(200) as u8,
                    c.get(1).and_then(|v| v.as_u64()).unwrap_or(200) as u8,
                    c.get(2).and_then(|v| v.as_u64()).unwrap_or(200) as u8,
                ]
            })
            .unwrap_or([200, 200, 200]);
        let points: Vec<(f64, f64)> = layer
            .get("points")
            .and_then(|v| v.as_array())
            .map(|a| {
                a.iter()
                    .filter_map(|p| Some((p.get(0)?.as_f64()?, p.get(1)?.as_f64()?)))
                    .collect()
            })
            .unwrap_or_default();
        let polylines: Vec<Vec<(f64, f64)>> = layer
            .get("polylines")
            .and_then(|v| v.as_array())
            .map(|a| {
                a.iter()
                    .filter_map(|t| {
                        t.as_array().map(|coords| {
                            coords
                                .iter()
                                .filter_map(|c| Some((c.get(0)?.as_f64()?, c.get(1)?.as_f64()?)))
                                .collect::<Vec<_>>()
                        })
                    })
                    .collect()
            })
            .unwrap_or_default();
        let raster = layer
            .get("raster_b64")
            .and_then(|v| v.as_str())
            .and_then(|b| stratum_view::b64_decode(b).ok())
            .and_then(|bytes| stratum_view::decode_png(&bytes).ok());
        let bbox = layer
            .get("raster_bbox")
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
            });
        layers.push(LayerData {
            id,
            title: lt,
            color,
            points,
            polylines,
            raster,
            bbox,
            visible: true,
        });
    }
    unsafe {
        STATE = Some(State {
            layers,
            title,
            center_lon: 15.0,
            center_lat: 40.0,
            scale: 6.0,
        });
    }
    Ok(())
}

#[wasm_bindgen]
pub fn layer_titles() -> Vec<String> {
    state()
        .map(|s| {
            s.layers
                .iter()
                .map(|l| {
                    if l.title.is_empty() {
                        l.id.clone()
                    } else {
                        l.title.clone()
                    }
                })
                .collect()
        })
        .unwrap_or_default()
}

#[wasm_bindgen]
pub fn set_visible(index: u32, visible: bool) {
    if let Some(s) = state() {
        if let Some(l) = s.layers.get_mut(index as usize) {
            l.visible = visible;
        }
    }
}

#[wasm_bindgen]
pub fn pan(dx: f64, dy: f64) {
    if let Some(s) = state() {
        s.center_lon -= dx / s.scale;
        s.center_lat += dy / s.scale;
        s.center_lat = s.center_lat.clamp(-89.0, 89.0);
    }
}

#[wasm_bindgen]
pub fn zoom(factor: f64) {
    if let Some(s) = state() {
        s.scale = (s.scale * factor).clamp(0.5, 400.0);
    }
}

#[wasm_bindgen]
pub fn study_title() -> String {
    state().map(|s| s.title.clone()).unwrap_or_default()
}

fn lon_to_px(lon: f64, s: &State, w: f64) -> f64 {
    w / 2.0 + (lon - s.center_lon) * s.scale
}

fn lat_to_px(lat: f64, s: &State, h: f64) -> f64 {
    h / 2.0 - (lat - s.center_lat) * s.scale
}

#[wasm_bindgen]
pub fn draw(canvas: &HtmlCanvasElement) -> Result<(), JsValue> {
    let s = match state() {
        Some(s) => s,
        None => return Ok(()),
    };
    let w = canvas.width().max(1) as f64;
    let h = canvas.height().max(1) as f64;
    let ctx: CanvasRenderingContext2d = canvas
        .get_context("2d")
        .map_err(|e| JsValue::from_str(&format!("{e:?}")))?
        .and_then(|c| c.dyn_into::<CanvasRenderingContext2d>().ok())
        .ok_or_else(|| JsValue::from_str("no 2d context"))?;

    // background + raster backdrops into an ImageData
    let arr = js_sys::Uint8ClampedArray::new(&JsValue::from((w as u32 * h as u32 * 4) as u32));
    let img = web_sys::ImageData::new_with_js_u8_clamped_array_and_sh(&arr, w as u32, h as u32)
        .map_err(|e| JsValue::from_str(&format!("{e:?}")))?;
    let px = arr.clone();
    for y in 0..h as u32 {
        for x in 0..w as u32 {
            let i = (y * w as u32 + x) * 4;
            px.set_index(i, 13);
            px.set_index(i + 1, 17);
            px.set_index(i + 2, 22);
            px.set_index(i + 3, 255);
        }
    }
    for layer in s.layers.iter().filter(|l| l.visible) {
        let Some(raster) = &layer.raster else { continue };
        let (west, south, east, north) = match layer.bbox {
            Some(b) => b,
            None => continue,
        };
        let x0 = (lon_to_px(west, s, w).max(0.0)) as u32;
        let x1 = (lon_to_px(east, s, w).min(w)) as u32;
        let y0 = (lat_to_px(north, s, h).max(0.0)) as u32;
        let y1 = (lat_to_px(south, s, h).min(h)) as u32;
        for y in y0..y1 {
            for x in x0..x1 {
                let lon = s.center_lon + (x as f64 - w / 2.0) / s.scale;
                let lat = s.center_lat - (y as f64 - h / 2.0) / s.scale;
                let u = ((lon - west) / (east - west)).clamp(0.0, 1.0);
                let v = ((north - lat) / (north - south)).clamp(0.0, 1.0);
                let sx = (u * (raster.width as f64 - 1.0)) as usize;
                let sy = (v * (raster.height as f64 - 1.0)) as usize;
                let si = (sy * raster.width + sx) * 3;
                let i = (y * w as u32 + x) * 4;
                px.set_index(i, raster.rgb[si]);
                px.set_index(i + 1, raster.rgb[si + 1]);
                px.set_index(i + 2, raster.rgb[si + 2]);
            }
        }
    }
    ctx.put_image_data(&img, 0.0, 0.0)?;

    // graticule
    ctx.begin_path();
    ctx.set_stroke_style_str("rgba(255,255,255,0.14)");
    ctx.set_line_width(0.5);
    let mut lon = -180.0f64;
    while lon <= 180.0 {
        let x = lon_to_px(lon, s, w);
        if x >= 0.0 && x <= w {
            ctx.move_to(x, 0.0);
            ctx.line_to(x, h);
        }
        lon += 10.0;
    }
    let mut lat = -80.0f64;
    while lat <= 80.0 {
        let y = lat_to_px(lat, s, h);
        if y >= 0.0 && y <= h {
            ctx.move_to(0.0, y);
            ctx.line_to(w, y);
        }
        lat += 10.0;
    }
    ctx.stroke();

    // layers: polylines then points
    for layer in s.layers.iter().filter(|l| l.visible) {
        let rgb = format!("rgb({},{},{})", layer.color[0], layer.color[1], layer.color[2]);
        for trace in &layer.polylines {
            ctx.begin_path();
            ctx.set_stroke_style_str(&rgb);
            ctx.set_line_width(1.2);
            for (i, &(la, lo)) in trace.iter().enumerate() {
                let (x, y) = (lon_to_px(lo, s, w), lat_to_px(la, s, h));
                if i == 0 {
                    ctx.move_to(x, y);
                } else {
                    ctx.line_to(x, y);
                }
            }
            ctx.stroke();
        }
        ctx.set_fill_style_str(&rgb);
        for &(la, lo) in &layer.points {
            let (x, y) = (lon_to_px(lo, s, w), lat_to_px(la, s, h));
            if x < -8.0 || y < -8.0 || x > w + 8.0 || y > h + 8.0 {
                continue;
            }
            ctx.begin_path();
            ctx.arc(x, y, 4.0, 0.0, std::f64::consts::PI * 2.0)?;
            ctx.fill();
        }
    }

    // title + scale note
    #[allow(deprecated)]
    ctx.set_fill_style(&JsValue::from_str("rgba(255,255,255,0.85)"));
    ctx.set_font("13px sans-serif");
    ctx.fill_text(&s.title, 10.0, 18.0)?;
    #[allow(deprecated)]
    ctx.set_fill_style(&JsValue::from_str("rgba(255,255,255,0.5)"));
    ctx.set_font("11px sans-serif");
    ctx.fill_text(
        &format!("drag: pan   wheel: zoom   {:.1} px/deg", s.scale),
        10.0,
        h - 8.0,
    )?;
    Ok(())
}