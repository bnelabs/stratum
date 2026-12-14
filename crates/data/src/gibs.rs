//! NASA GIBS truecolor satellite imagery as a raster backdrop.
//!
//! Tiles come from the public WMTS endpoint (no API key), are decoded with
//! a pure-Rust JPEG decoder, stitched in Web-Mercator pixel space,
//! nearest-resampled to the figure's equirectangular grid and re-encoded as
//! an RGB PNG. Every tile fetch goes through [`crate::live::fetch_cached`].

pub struct GibsRequest {
    pub west: f64,
    pub south: f64,
    pub east: f64,
    pub north: f64,
    pub zoom: u8,
    pub date: String,
}

fn lon2x(lon: f64, z: u8) -> f64 {
    (lon + 180.0) / 360.0 * (1u32 << z) as f64
}

fn lat2y(lat: f64, z: u8) -> f64 {
    let cl = lat.clamp(-85.05112878, 85.05112878);
    let r = cl.to_radians();
    (1.0 - (r.tan() + 1.0 / r.cos()).ln() / std::f64::consts::PI) / 2.0 * (1u32 << z) as f64
}

pub fn build(req: &GibsRequest) -> Result<Vec<u8>, String> {
    let z = req.zoom;
    let x0 = lon2x(req.west, z).floor() as i64;
    let x1 = lon2x(req.east, z).floor() as i64;
    let y0 = lat2y(req.north, z).floor() as i64;
    let y1 = lat2y(req.south, z).floor() as i64;
    let gw = ((x1 - x0 + 1) * 256) as usize;
    let gh = ((y1 - y0 + 1) * 256) as usize;
    let mut grid = vec![0u8; gw * gh * 3];
    for ty in y0..=y1 {
        for tx in x0..=x1 {
            let url = format!(
                "https://gibs.earthdata.nasa.gov/wmts/epsg3857/best/\
                 MODIS_Terra_CorrectedReflectance_TrueColor/default/{}/\
                 GoogleMapsCompatible_Level9/{z}/{ty}/{tx}.jpg",
                req.date
            );
            let bytes = crate::live::fetch_cached(&url)?;
            let mut dec = zune_jpeg::JpegDecoder::new(bytes.as_slice());
            let rgb = dec.decode().map_err(|e| format!("jpeg: {e}"))?;
            let info = dec.info().ok_or("jpeg: missing image info")?;
            let tw = info.width as usize;
            let ox = ((tx - x0) * 256) as usize;
            let oy = ((ty - y0) * 256) as usize;
            for py in 0..256usize {
                for px in 0..256usize {
                    let si = (py * tw + px) * 3;
                    let di = ((oy + py) * gw + ox + px) * 3;
                    grid[di] = rgb[si];
                    grid[di + 1] = rgb[si + 1];
                    grid[di + 2] = rgb[si + 2];
                }
            }
        }
    }

    // nearest-resample to an equirectangular grid over the bbox
    let out_w = 768usize;
    let out_h =
        ((out_w as f64) * (req.north - req.south) / (req.east - req.west)).round() as usize;
    let mut out = vec![0u8; out_w * out_h * 3];
    for oy in 0..out_h {
        for ox in 0..out_w {
            let lon = req.west + (req.east - req.west) * (ox as f64 + 0.5) / out_w as f64;
            let lat = req.north - (req.north - req.south) * (oy as f64 + 0.5) / out_h as f64;
            let fx = (lon2x(lon, z) * 256.0 - x0 as f64 * 256.0).clamp(0.0, gw as f64 - 1.0);
            let fy = (lat2y(lat, z) * 256.0 - y0 as f64 * 256.0).clamp(0.0, gh as f64 - 1.0);
            let sx = fx.floor() as usize;
            let sy = fy.floor() as usize;
            let si = (sy * gw + sx) * 3;
            let di = (oy * out_w + ox) * 3;
            out[di] = grid[si];
            out[di + 1] = grid[si + 1];
            out[di + 2] = grid[si + 2];
        }
    }

    let mut png_bytes: Vec<u8> = Vec::new();
    {
        let mut encoder = png::Encoder::new(&mut png_bytes, out_w as u32, out_h as u32);
        encoder.set_color(png::ColorType::Rgb);
        encoder.set_depth(png::BitDepth::Eight);
        let mut writer = encoder.write_header().map_err(|e| e.to_string())?;
        writer.write_image_data(&out).map_err(|e| e.to_string())?;
    }
    Ok(png_bytes)
}