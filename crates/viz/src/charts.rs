//! Publication-style figure builders: multi-series line charts with
//! optional error bars, and equirectangular map panels.

use crate::svg::Svg;

pub struct Series {
    pub label: String,
    pub color_index: usize,
    pub points: Vec<(f64, f64)>,
    /// asymmetric errors [minus, plus] per point, in data units
    pub errors: Vec<Option<(f64, f64)>>,
}

impl Series {
    pub fn new(label: &str, color_index: usize, points: Vec<(f64, f64)>) -> Self {
        let count = points.len();
        Self {
            label: label.into(),
            color_index,
            points,
            errors: vec![None; count],
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn line_chart(
    title: &str,
    x_label: &str,
    y_label: &str,
    series: &[Series],
) -> Result<String, String> {
    if series.is_empty() || series.iter().all(|s| s.points.is_empty()) {
        return Err("line chart needs at least one series".into());
    }
    let w = 720.0;
    let h = 480.0;
    let left = 70.0;
    let right = 20.0;
    let top = 50.0;
    let bottom = 60.0;

    let mut xmin = f64::MAX;
    let mut xmax = f64::MIN;
    let mut ymin = f64::MAX;
    let mut ymax = f64::MIN;
    for s in series {
        for &(x, y) in &s.points {
            xmin = xmin.min(x);
            xmax = xmax.max(x);
            ymin = ymin.min(y);
            ymax = ymax.max(y);
        }
        for (i, e) in s.errors.iter().enumerate() {
            if let Some((minus, plus)) = e {
                if let Some(&(_, y)) = s.points.get(i) {
                    ymin = ymin.min(y - minus);
                    ymax = ymax.max(y + plus);
                }
            }
        }
    }
    if !(xmax > xmin) {
        xmin -= 1.0;
        xmax += 1.0;
    }
    if !(ymax > ymin) {
        ymin -= 1.0;
        ymax += 1.0;
    }
    let pad_y = (ymax - ymin) * 0.05;
    ymin -= pad_y;
    ymax += pad_y;

    let sx = |x: f64| left + (x - xmin) / (xmax - xmin) * (w - left - right);
    let sy = |y: f64| top + (ymax - y) / (ymax - ymin) * (h - top - bottom);

    let mut svg = Svg::new(w, h);
    svg.text(w / 2.0, 28.0, title, 17.0, "#111111", "middle");
    svg.text(w / 2.0, h - 14.0, x_label, 12.0, "#333333", "middle");

    // frame + gridlines + ticks
    svg.rect(left, top, w - left - right, h - top - bottom, "none", "#bbbbbb");
    for i in 0..=4 {
        let yv = ymin + (ymax - ymin) * (i as f64 / 4.0);
        let y = sy(yv);
        svg.line(left, y, w - right, y, "#eeeeee", 1.0);
        svg.text(left - 8.0, y + 4.0, &crate::fmt(yv), 11.0, "#555555", "end");
    }
    for i in 0..=4 {
        let xv = xmin + (xmax - xmin) * (i as f64 / 4.0);
        let x = sx(xv);
        svg.line(x, top, x, h - bottom, "#eeeeee", 1.0);
        svg.text(x, h - bottom + 18.0, &crate::fmt(xv), 11.0, "#555555", "middle");
    }

    // series
    for (si, s) in series.iter().enumerate() {
        let color = crate::color(s.color_index);
        let pts: Vec<(f64, f64)> = s.points.iter().map(|&(x, y)| (sx(x), sy(y))).collect();
        svg.polyline(&pts, color, 2.0);
        for (i, &(_, y)) in s.points.iter().enumerate() {
            let (cx, cy) = pts[i];
            svg.circle(cx, cy, 2.5, color, 1.0);
            if let Some((minus, plus)) = s.errors[i] {
                svg.line(cx, sy(y - minus), cx, sy(y + plus), "#444444", 1.0);
                svg.line(cx - 4.0, sy(y - minus), cx + 4.0, sy(y - minus), "#444444", 1.0);
                svg.line(cx - 4.0, sy(y + plus), cx + 4.0, sy(y + plus), "#444444", 1.0);
            }
        }
        // legend
        let lx = w - right - 190.0;
        let ly = top + 16.0 + si as f64 * 18.0;
        svg.line(lx, ly - 4.0, lx + 18.0, ly - 4.0, color, 2.0);
        svg.text(lx + 24.0, ly, &s.label, 11.0, "#222222", "start");
    }

    // y axis label (rotated)
    svg.push(format!(
        "<text x=\"18\" y=\"{}\" font-family=\"DejaVu Sans, sans-serif\" font-size=\"12\" fill=\"#333333\" text-anchor=\"middle\" transform=\"rotate(-90 18 {})\">{}</text>",
        crate::fmt(h / 2.0),
        crate::fmt(h / 2.0),
        escape_text(y_label)
    ));
    Ok(svg.to_string())
}

pub struct MapPoints {
    pub color_index: usize,
    pub points: Vec<(f64, f64, String)>,
}

pub struct MapLines {
    pub color: &'static str,
    pub polylines: Vec<Vec<(f64, f64)>>,
}

/// Raster backdrop (hillshaded PNG) stretched over the map extent.
pub struct MapRaster {
    pub png: Vec<u8>,
    pub west: f64,
    pub south: f64,
    pub east: f64,
    pub north: f64,
}

fn base64(data: &[u8]) -> String {
    const CH: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity((data.len() + 2) / 3 * 4);
    for chunk in data.chunks(3) {
        let b0 = chunk[0] as u32;
        let b1 = *chunk.get(1).unwrap_or(&0) as u32;
        let b2 = *chunk.get(2).unwrap_or(&0) as u32;
        let n = (b0 << 16) | (b1 << 8) | b2;
        out.push(CH[((n >> 18) & 63) as usize] as char);
        out.push(CH[((n >> 12) & 63) as usize] as char);
        if chunk.len() > 1 {
            out.push(CH[((n >> 6) & 63) as usize] as char);
        } else {
            out.push('=');
        }
        if chunk.len() > 2 {
            out.push(CH[(n & 63) as usize] as char);
        } else {
            out.push('=');
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
pub fn map_panel(
    title: &str,
    west: f64,
    south: f64,
    east: f64,
    north: f64,
    points: &[MapPoints],
    lines: &[MapLines],
    raster: Option<&MapRaster>,
) -> Result<String, String> {
    if !(east > west) || !(north > south) {
        return Err("invalid map extent".into());
    }
    let w = 760.0;
    let h = 520.0;
    let mut svg = Svg::new(w, h);
    let px = |lon: f64| (lon - west) / (east - west) * w;
    let py = |lat: f64| h - (lat - south) / (north - south) * h;

    svg.rect(0.0, 0.0, w, h, "#f4f7fb", "#999999");
    if let Some(r) = raster {
        // the raster covers its own bbox, not the figure extent
        let rx = px(r.west);
        let ry = py(r.north);
        let rw = px(r.east) - rx;
        let rh = py(r.south) - ry;
        svg.push(format!(
            "<image x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" opacity=\"0.95\" preserveAspectRatio=\"none\" href=\"data:image/png;base64,{}\"/>",
            crate::fmt(rx),
            crate::fmt(ry),
            crate::fmt(rw),
            crate::fmt(rh),
            base64(&r.png)
        ));
    }
    svg.text(w / 2.0, 26.0, title, 16.0, "#111111", "middle");

    // graticule every 5 degrees, labelled
    let mut lon = (west / 5.0).ceil() * 5.0;
    while lon < east {
        let x = px(lon);
        svg.line(x, 0.0, x, h, "#d8e0ea", 1.0);
        svg.text(x + 3.0, h - 6.0, &format!("{}°", crate::fmt(lon)), 10.0, "#7788aa", "start");
        lon += 5.0;
    }
    let mut lat = (south / 5.0).ceil() * 5.0;
    while lat < north {
        let y = py(lat);
        svg.line(0.0, y, w, y, "#d8e0ea", 1.0);
        svg.text(4.0, y - 4.0, &format!("{}°", crate::fmt(lat)), 10.0, "#7788aa", "start");
        lat += 5.0;
    }

    for group in lines {
        for trace in group.polylines.iter() {
            let projected: Vec<(f64, f64)> =
                trace.iter().map(|&(la, lo)| (px(lo), py(la))).collect();
            svg.polyline(&projected, group.color, 1.2);
        }
    }
    for group in points {
        let color = crate::color(group.color_index);
        for (la, lo, label) in group.points.iter().cloned() {
            if la < south || la > north || lo < west || lo > east {
                continue;
            }
            let radius = if label.is_empty() { 3.0 } else { 4.0 };
            svg.circle(px(lo), py(la), radius, color, 0.85);
        }
    }
    Ok(svg.to_string())
}

fn escape_text(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}