//! Orthographic globe: rasterize an equirectangular raster plus point and
//! line layers onto a sphere, shaded with a northwest light, and encode PNG.

/// One geometry layer on the globe.
#[derive(Clone, Debug, serde::Deserialize, serde::Serialize)]
pub struct GeoLayer {
    pub id: String,
    pub color: [u8; 3],
    pub points: Vec<(f64, f64)>,
    pub polylines: Vec<Vec<(f64, f64)>>,
}

#[derive(Clone, Debug)]
pub struct GlobeParams {
    /// centre longitude (degrees east)
    pub lon: f64,
    /// centre latitude (degrees north)
    pub lat: f64,
    /// image is size x size pixels
    pub size: usize,
    /// optional (png bytes, west, south, east, north) equirectangular texture
    pub raster: Option<(Vec<u8>, f64, f64, f64, f64)>,
}

/// Orthographic forward projection (Snyder, ch. 5). Returns
/// (x, y, z) in unit-sphere view coordinates; None on the far side.
fn project_xy(lon: f64, lat: f64, p: &GlobeParams) -> Option<(f64, f64, f64)> {
    let phi0 = p.lat.to_radians();
    let lam0 = p.lon.to_radians();
    let phi = lat.to_radians();
    let lam = lon.to_radians();
    let dlam = lam - lam0;
    let x = phi.cos() * dlam.sin();
    let y = phi0.sin() * phi.sin() - phi0.cos() * phi.cos() * dlam.cos();
    let z = phi0.cos() * phi.cos() * dlam.cos() + phi0.sin() * phi.sin();
    if z <= 0.0 {
        return None;
    }
    Some((x, y, z))
}

pub fn render_globe(layers: &[GeoLayer], p: &GlobeParams) -> Result<Vec<u8>, String> {
    let size = p.size.max(64);
    let r = (size as f64 / 2.0) - 2.0;
    let cx = size as f64 / 2.0;
    let cy = size as f64 / 2.0;
    let mut rgb = vec![12u8; size * size * 3]; // space background

    let az = 315.0f64.to_radians();
    let alt = 45.0f64.to_radians();
    let lx = alt.cos() * az.sin();
    let ly = alt.cos() * az.cos();
    let lz = alt.sin();

    let ras = match &p.raster {
        Some((png_bytes, ..)) => Some(crate::decode_png(png_bytes)?),
        None => None,
    };
    let (west, south, east, north) = match &p.raster {
        Some((_, w, s, e, n)) => (*w, *s, *e, *n),
        None => (0.0, 0.0, 0.0, 0.0),
    };

    for py in 0..size {
        for px in 0..size {
            let x = (px as f64 + 0.5 - cx) / r;
            let y = (cy - py as f64 - 0.5) / r;
            let rho2 = x * x + y * y;
            if rho2 > 1.0 {
                continue;
            }
            let rho = rho2.sqrt();
            let nz = (1.0 - rho2).max(0.0).sqrt();
            let len = (x * x + y * y + nz * nz).sqrt();
            let dot = ((x * lx + y * ly + nz * lz) / len).max(0.05);
            let shade = 0.35 + 0.75 * dot;
            let mut base = [90u8, 96u8, 110u8];
            if let Some(ras) = &ras {
                // inverse orthographic (Snyder 5-14/5-15 form)
                let c = rho.asin();
                let phi0 = p.lat.to_radians();
                let yr = if rho > 1e-9 { y / rho } else { 0.0 };
                let sin_phi = c.cos() * phi0.sin() + c.sin() * phi0.cos() * yr;
                let phi = sin_phi.clamp(-1.0, 1.0).asin();
                let denom = c.cos() * phi0.cos() - c.sin() * phi0.sin() * yr;
                let lam = p.lon.to_radians() + x.atan2(denom);
                let lon = lam.to_degrees();
                let lat = phi.to_degrees();
                let u = (((lon + 180.0) / 360.0).clamp(0.0, 1.0) * (ras.width as f64 - 1.0)) as usize;
                let v = (((90.0 - lat) / 180.0).clamp(0.0, 1.0) * (ras.height as f64 - 1.0)) as usize;
                let si = (v * ras.width + u) * 3;
                base = [ras.rgb[si], ras.rgb[si + 1], ras.rgb[si + 2]];
                let _ = (west, south, east, north);
            }
            let i = (py * size + px) * 3;
            for k in 0..3 {
                rgb[i + k] = (base[k] as f64 * shade).clamp(0.0, 255.0) as u8;
            }
        }
    }

    // lines: project vertices, draw front-facing segments
    for layer in layers {
        for trace in &layer.polylines {
            let mut prev: Option<(usize, usize)> = None;
            for &(la, lo) in trace {
                if let Some((x, y, _)) = project_xy(lo, la, p) {
                    let ix = (cx + x * r) as usize;
                    let iy = (cy - y * r) as usize;
                    if let Some((pxx, pyy)) = prev {
                        draw_line(&mut rgb, size, pxx, pyy, ix, iy, layer.color);
                    }
                    prev = Some((ix, iy));
                } else {
                    prev = None;
                }
            }
        }
        for &(la, lo) in &layer.points {
            if let Some((x, y, _)) = project_xy(lo, la, p) {
                fill_disk(&mut rgb, size, (cx + x * r) as i64, (cy - y * r) as i64, 3, layer.color);
            }
        }
    }

    crate::encode_png_rgb(size, size, &rgb)
}

fn draw_line(rgb: &mut [u8], size: usize, x0: usize, y0: usize, x1: usize, y1: usize, c: [u8; 3]) {
    let (mut x, mut y) = (x0 as i64, y0 as i64);
    let x1 = x1 as i64;
    let y1 = y1 as i64;
    let dx = (x1 - x).abs();
    let dy = (y1 - y).abs();
    let sx = if x < x1 { 1 } else { -1 };
    let sy = if y < y1 { 1 } else { -1 };
    let mut err = dx - dy;
    let size_i = size as i64;
    loop {
        if x >= 0 && y >= 0 && x < size_i && y < size_i {
            let i = (y as usize * size + x as usize) * 3;
            rgb[i] = c[0];
            rgb[i + 1] = c[1];
            rgb[i + 2] = c[2];
        }
        if x == x1 && y == y1 {
            break;
        }
        let e2 = 2 * err;
        if e2 > -dy {
            err -= dy;
            x += sx;
        }
        if e2 < dx {
            err += dx;
            y += sy;
        }
    }
}

fn fill_disk(rgb: &mut [u8], size: usize, cx: i64, cy: i64, rad: i64, c: [u8; 3]) {
    let size_i = size as i64;
    for dy in -rad..=rad {
        for dx in -rad..=rad {
            if dx * dx + dy * dy > rad * rad {
                continue;
            }
            let x = cx + dx;
            let y = cy + dy;
            if x < 0 || y < 0 || x >= size_i || y >= size_i {
                continue;
            }
            let i = (y as usize * size + x as usize) * 3;
            rgb[i] = c[0];
            rgb[i + 1] = c[1];
            rgb[i + 2] = c[2];
        }
    }
}