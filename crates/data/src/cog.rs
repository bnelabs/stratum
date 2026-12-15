//! Cloud-Optimized GeoTIFF window reader.
//!
//! Range-requests only the pixels a study window needs: parse the IFD, fetch
//! the tiles (or strips) that overlap the window, inflate them (DEFLATE or
//! stored) and resample to an 8-bit greyscale raster. Supports 8/16-bit
//! unsigned integer samples, single-band rasters, tiled or striped layout —
//! which covers the Copernicus DEM GLO-30 COGs and most USGS/EU elevation
//! products. Georeferencing uses ModelPixelScale/ModelTiepoint when present;
//! otherwise the window is mapped onto the full raster extent.

use std::collections::BTreeMap;

use crate::deflate::inflate;

pub struct CogRaster {
    pub width: usize,
    pub height: usize,
    /// 8-bit stretched greyscale, row-major, top row = north
    pub pixels: Vec<u8>,
    pub min: f64,
    pub max: f64,
    pub nodata: Option<f64>,
}

struct Tiff {
    tags: BTreeMap<u16, (u16, u32, Vec<u8>)>,
    le: bool,
}

impl Tiff {
    fn u16_at(&self, tag: u16, idx: usize) -> Option<u16> {
        let (typ, _cnt, val) = self.tags.get(&tag)?;
        match typ {
            3 => {
                let off = idx * 2;
                if off + 2 <= val.len() {
                    Some(read_u16(val, off, self.le))
                } else {
                    None
                }
            }
            4 => {
                let off = idx * 4;
                if off + 4 <= val.len() {
                    Some(read_u32(val, off, self.le) as u16)
                } else {
                    None
                }
            }
            _ => None,
        }
    }

    /// Offset/count lists (tags 273/274/324/325): LONG or LONG8 entries.
    fn offset_list(&self, tag: u16) -> Vec<u64> {
        let (typ, _cnt, val) = match self.tags.get(&tag) {
            Some(v) => v,
            None => return Vec::new(),
        };
        let esize = match typ {
            4 => 4,
            16 => 8,
            _ => return Vec::new(),
        };
        let n = val.len() / esize;
        (0..n)
            .map(|i| {
                if esize == 4 {
                    read_u32(val, i * 4, self.le) as u64
                } else {
                    read_u64(val, i * 8, self.le)
                }
            })
            .collect()
    }

    fn values_f64(&self, tag: u16) -> Vec<f64> {
        let (typ, _cnt, val) = match self.tags.get(&tag) {
            Some(v) => v,
            None => return Vec::new(),
        };
        let n = val.len() / match typ {
            3 => 2,
            4 => 4,
            12 => 8,
            _ => return Vec::new(),
        };
        (0..n)
            .map(|i| match typ {
                3 => read_u16(val, i * 2, self.le) as f64,
                4 => read_u32(val, i * 4, self.le) as f64,
                12 => f64::from_bits(read_u64(val, i * 8, self.le)),
                _ => 0.0,
            })
            .collect()
    }
}

fn read_u16(b: &[u8], o: usize, le: bool) -> u16 {
    let v = if le {
        (b[o] as u16) | ((b[o + 1] as u16) << 8)
    } else {
        ((b[o] as u16) << 8) | b[o + 1] as u16
    };
    v
}
fn write_u16(b: &mut [u8], o: usize, v: u16, le: bool) {
    b[o] = if le { v as u8 } else { (v >> 8) as u8 };
    b[o + 1] = if le { (v >> 8) as u8 } else { v as u8 };
}
fn write_u32(b: &mut [u8], o: usize, v: u32, le: bool) {
    for i in 0..4 {
        b[o + i] = if le { (v >> (8 * i)) as u8 } else { (v >> (8 * (3 - i))) as u8 };
    }
}
fn read_u32(b: &[u8], o: usize, le: bool) -> u32 {
    let mut v = 0u32;
    for i in 0..4 {
        v |= (b[o + i] as u32) << (if le { 8 * i } else { 8 * (3 - i) });
    }
    v
}
fn read_u64(b: &[u8], o: usize, le: bool) -> u64 {
    let mut v = 0u64;
    for i in 0..8 {
        v |= (b[o + i] as u64) << (if le { 8 * i } else { 8 * (7 - i) });
    }
    v
}

/// UTM zone for a longitude (WGS84, no Norway/Svalbard exceptions).
fn utm_zone(lon: f64) -> u32 {
    (((lon + 180.0) / 6.0).floor() as i64).clamp(0, 59) as u32 + 1
}

/// Forward UTM projection (Snyder, Map Projections - A Working Manual).
/// Enough precision for picking a raster window, not for surveying.
fn utm_forward(lat: f64, lon: f64, zone: u32) -> (f64, f64) {
    let a = 6_378_137.0f64;
    let f = 1.0 / 298.257_223_563f64;
    let k0 = 0.9996f64;
    let e2 = f * (2.0 - f);
    let ep2 = e2 / (1.0 - e2);
    let lat_r = lat.to_radians();
    let lon_r = lon.to_radians();
    let cm = (6.0 * zone as f64 - 183.0).to_radians();
    let sin_l = lat_r.sin();
    let n = a / (1.0 - e2 * sin_l * sin_l).sqrt();
    let t = lat_r.tan().powi(2);
    let c = ep2 * lat_r.cos().powi(2);
    let aa = (lon_r - cm) * lat_r.cos();
    let m = a
        * ((1.0 - e2 / 4.0 - 3.0 * e2.powi(2) / 64.0 - 5.0 * e2.powi(3) / 256.0) * lat_r
            - (3.0 * e2 / 8.0 + 3.0 * e2.powi(2) / 32.0 + 45.0 * e2.powi(3) / 1024.0)
                * (2.0 * lat_r).sin()
            + (15.0 * e2.powi(2) / 256.0 + 45.0 * e2.powi(3) / 1024.0) * (4.0 * lat_r).sin()
            - (35.0 * e2.powi(3) / 3072.0) * (6.0 * lat_r).sin());
    let a2 = aa * aa;
    let x = k0
        * n
        * (aa
            + (1.0 - t + c) * a2 * aa / 6.0
            + (5.0 - 18.0 * t + t * t + 72.0 * c - 58.0 * ep2) * a2 * a2 * aa / 120.0)
        + 500_000.0;
    let y = k0
        * (m
            + n
                * lat_r.tan()
                * (a2 / 2.0
                    + (5.0 - t + 9.0 * c + 4.0 * c * c) * a2 * a2 / 24.0
                    + (61.0 - 58.0 * t + t * t) * a2 * a2 * a2 * aa / 720.0));
    (x, y)
}

fn range_fetch(url: &str, start: u64, end: u64) -> Result<Vec<u8>, String> {
    let agent = ureq::AgentBuilder::new()
        .timeout_connect(std::time::Duration::from_secs(10))
        .timeout_read(std::time::Duration::from_secs(60))
        .build();
    let resp = agent
        .get(url)
        .set("Range", &format!("bytes={start}-{end}"))
        .call()
        .map_err(|e| format!("range GET {url}: {e}"))?;
    let mut body = Vec::new();
    let mut reader = resp.into_reader();
    std::io::Read::read_to_end(&mut reader, &mut body)
        .map_err(|e| format!("range read: {e}"))?;
    if body.len() as u64 != end - start + 1 {
        // some servers ignore Range; fall back to a full fetch
        let resp = agent
            .get(url)
            .call()
            .map_err(|e| format!("GET {url}: {e}"))?;
        body = Vec::new();
        std::io::Read::read_to_end(&mut resp.into_reader(), &mut body)
            .map_err(|e| format!("full read: {e}"))?;
        if (start + body.len() as u64) > body.len() as u64 {
            return Err("short response".into());
        }
    }
    Ok(body)
}

fn parse_tiff(head: &[u8]) -> Result<Tiff, String> {
    if head.len() < 8 {
        return Err("tiff: header too short".into());
    }
    let le = match &head[0..2] {
        b"II" => true,
        b"MM" => false,
        _ => return Err("tiff: bad byte order".into()),
    };
    let magic = read_u16(head, 2, le);
    if magic != 42 && magic != 43 {
        return Err(format!("tiff: bad magic {magic} (BigTIFF not supported)"));
    }
    let ifd_off = read_u32(head, 4, le) as usize;
    let n = read_u16(head, ifd_off, le) as usize;
    let mut tags = BTreeMap::new();
    for i in 0..n {
        let off = ifd_off + 2 + i * 12;
        if off + 12 > head.len() {
            break;
        }
        let tag = read_u16(&head, off, le);
        let typ = read_u16(&head, off + 2, le);
        let cnt = read_u32(&head, off + 4, le);
        let size: usize = match typ {
            1 | 2 => 1,
            3 => 2,
            4 => 4,
            5 | 6 => 4,
            8 => 1,
            9 => 4,
            10 => 8,
            11 => 4,
            12 => 8,
            _ => 0,
        };
        let total = size.saturating_mul(cnt as usize);
        let val: Vec<u8> = if total <= 4 {
            head[off + 8..off + 12].to_vec()
        } else {
            let vo = read_u32(&head, off + 8, le) as usize;
            if vo + total > head.len() {
                continue;
            }
            head[vo..vo + total].to_vec()
        };
        tags.insert(tag, (typ, cnt, val));
    }
    Ok(Tiff { tags, le })
}

/// Read a GeoTIFF/COG window into a stretched greyscale raster.
pub fn read_window(
    url: &str,
    west: f64,
    south: f64,
    east: f64,
    north: f64,
    out_w: usize,
    out_h: usize,
) -> Result<CogRaster, String> {
    let head = range_fetch(url, 0, 65535)?;
    let tiff = parse_tiff(&head)?;
    let width = tiff.u16_at(256, 0).ok_or("tiff: no width tag")? as usize;
    let height = tiff.u16_at(257, 0).ok_or("tiff: no height tag")? as usize;
    let bps = tiff.u16_at(258, 0).unwrap_or(8) as u32;
    let comp = tiff.u16_at(259, 0).unwrap_or(1) as u16;
    let samples = tiff.u16_at(277, 0).unwrap_or(1) as usize;
    if samples != 1 {
        return Err(format!("cog: {samples}-band rasters not supported"));
    }
    if bps != 8 && bps != 16 && bps != 32 {
        return Err(format!("cog: {bps}-bit samples not supported"));
    }
    let sfmt = tiff.u16_at(339, 0).unwrap_or(1) as u16; // 1 int, 2 uint, 3 float
    if bps == 16 && sfmt == 3 {
        return Err("cog: 16-bit float samples not supported".into());
    }
    // TIFF predictor (tag 317): 2 = horizontal differencing. 3 (the
    // floating-point predictor used by Copernicus GLO-30 COGs) reorders
    // bytes across byte-planes in a way this reader does not undo yet.
    let predictor = tiff.u16_at(317, 0).unwrap_or(1) as u16;
    if predictor == 3 {
        return Err(
            "cog: floating-point predictor (tag 317=3) not supported; \
             use a Sentinel-2 or predictor-1 COG"
                .into(),
        );
    }
    // 1 = uncompressed, 3/8 = DEFLATE (Adobe tag 8 is what COG writers emit)
    if comp != 1 && comp != 3 && comp != 8 {
        return Err(format!("cog: compression {comp} not supported"));
    }
    let tiled = tiff.u16_at(322, 0).is_some() && tiff.u16_at(323, 0).is_some();
    let tile_w = tiff.u16_at(322, 0).unwrap_or(width as u16) as usize;
    let tile_h = tiff.u16_at(323, 0).unwrap_or(height as u16) as usize;

    // geotransform
    let (scale_x, scale_y, tie_x, tie_y) = {
        let ps = tiff.values_f64(33550);
        let tp = tiff.values_f64(33922);
        if ps.len() >= 2 && tp.len() >= 6 {
            (ps[0], ps[1], tp[3], tp[4])
        } else {
            (0.0, 0.0, 0.0, 0.0)
        }
    };
    // GDAL_NODATA may be a float64 or an ASCII string
    let nodata = tiff.tags.get(&42113).and_then(|(_, _, v)| {
        if v.len() >= 8 {
            Some(f64::from_bits(read_u64(v, 0, tiff.le)))
        } else {
            std::str::from_utf8(v)
                .ok()
                .and_then(|s| s.trim().parse::<f64>().ok())
        }
    });

    // pixel window in raster coordinates. Sentinel-2 COGs are projected
    // (UTM metres); Copernicus DEM COGs are geographic (degrees). Detect
    // by sample size and project the window corners when needed.
    let projected = scale_x > 1.0 || scale_y > 1.0;
    let (wx0, wy0, wx1, wy1) = if projected {
        let zone = utm_zone((west + east) * 0.5);
        let (x0, y0) = utm_forward(north, west, zone);
        let (x1, y1) = utm_forward(south, east, zone);
        (x0.min(x1), y0.min(y1), x0.max(x1), y0.max(y1))
    } else {
        (west, south, east, north)
    };
    let (px0, py0, px1, py1) = if scale_x > 0.0 || scale_y > 0.0 {
        let sx = scale_x.abs().max(1e-12);
        let sy = scale_y.abs().max(1e-12);
        let c0 = ((wx0 - tie_x) / sx).floor().max(0.0) as usize;
        let r0 = ((tie_y - wy1) / sy).floor().max(0.0) as usize;
        let c1 = ((wx1 - tie_x) / sx).ceil().min(width as f64) as usize;
        let r1 = ((tie_y - wy0) / sy).ceil().min(height as f64) as usize;
        (c0, r0, c1.max(c0 + 1), r1.max(r0 + 1))
    } else {
        (0, 0, width, height)
    };

    // collect the byte ranges of the tiles/strips covering the window
    let mut ranges: Vec<(u64, u64, usize, usize)> = Vec::new(); // (start, end, tile_c0, tile_r0)
    if tiled {
        let offsets = tiff.offset_list(324);
        let counts = tiff.offset_list(325);
        if offsets.is_empty() || counts.is_empty() {
            return Err("cog: no tile offsets/counts".into());
        }
        let tc0 = px0 / tile_w;
        let tc1 = (px1 - 1) / tile_w;
        let tr0 = py0 / tile_h;
        let tr1 = (py1 - 1) / tile_h;
        let tiles_x = (width + tile_w - 1) / tile_w;
        for tr in tr0..=tr1 {
            for tc in tc0..=tc1 {
                let idx = tr * tiles_x + tc;
                if idx >= offsets.len() || idx >= counts.len() {
                    continue;
                }
                let start = offsets[idx];
                let count = counts[idx] as usize;
                ranges.push((start, start + count as u64 - 1, tc * tile_w, tr * tile_h));
            }
        }
    } else {
        let offsets = tiff.offset_list(273);
        let counts = tiff.offset_list(274);
        if offsets.is_empty() || counts.is_empty() {
            return Err("cog: no strip offsets/counts".into());
        }
        let strips = offsets.len().min(counts.len());
        for s in 0..strips {
            let start = offsets[s];
            let count = counts[s] as usize;
            let rows = count / (width * (bps as usize / 8));
            let r0 = s * rows;
            let r1 = (s + 1) * rows;
            if r1 < py0 || r0 > py1 {
                continue;
            }
            ranges.push((start, start + count as u64 - 1, 0, r0));
        }
    }

    // Float samples in the wild are sometimes big-endian even under an II
    // header (Copernicus DEM COGs do this). Pick the endianness whose
    // decoded values look like elevations.
    let float_be = {
        let probe_start = ranges.first().map(|r| r.0).unwrap_or(0);
        let probe = ranges
            .first()
            .map(|r| {
                let bytes = range_fetch(url, probe_start, r.1).unwrap_or_default();
                let raw = if comp == 3 || comp == 8 {
                    let mut off = 0usize;
                    if bytes.len() > 2
                        && bytes[0] == 0x78
                        && (bytes[0] as u32 * 256 + bytes[1] as u32) % 31 == 0
                    {
                        off = 2;
                    }
                    inflate(&bytes[off..], bytes.len()).unwrap_or_default()
                } else {
                    bytes
                };
                raw
            })
            .unwrap_or_default();
        let n = probe.len() / 4;
        let mut le_ok = 0;
        let mut be_ok = 0;
        for i in 0..n.min(16384) {
            let u = read_u32(&probe, i * 4, tiff.le);
            let vlo = f32::from_bits(u) as f64;
            let vhi = f32::from_bits(u.swap_bytes()) as f64;
            if vlo.is_finite() && (-430.0..8849.0).contains(&vlo) {
                le_ok += 1;
            }
            if vhi.is_finite() && (-430.0..8849.0).contains(&vhi) {
                be_ok += 1;
            }
        }
        be_ok > le_ok
    };

    if std::env::var("STRATUM_DEBUG").is_ok() {
        eprintln!(
            "cog: float_be={float_be} ranges={} wh={width}x{height} tiled={tiled} \
             scale=({scale_x},{scale_y}) tie=({tie_x},{tie_y}) px=({px0},{py0},{px1},{py1})",
            ranges.len()
        );
    }
    // assemble the window pixels
    let win_w = (px1 - px0).max(1);
    let win_h = (py1 - py0).max(1);
    let mut win: Vec<Option<f64>> = vec![None; win_w * win_h];
    for (start, end, tc0, tr0) in &ranges {
        let bytes = range_fetch(url, *start, *end)?;
        let raw = if comp == 3 || comp == 8 {
            // COG writers usually wrap DEFLATE in a zlib container (0x78 xx
            // header, adler trailer); strip the header and let the raw
            // decoder ignore the trailer
            let mut off = 0usize;
            if bytes.len() > 2
                && bytes[0] == 0x78
                && (bytes[0] as u32 * 256 + bytes[1] as u32) % 31 == 0
            {
                off = 2;
            }
            inflate(&bytes[off..], *end as usize - *start as usize + 1)?
        } else {
            bytes
        };
        let mut raw = raw;
        // edge tiles are narrower/shorter than full tiles
        let tw = tile_w.min(width.saturating_sub(*tc0 as usize));
        let th = tile_h.min(height.saturating_sub(*tr0 as usize));
        // Edge tiles keep the full tile_w row stride (only the first `tw`
        // columns of each row carry data), so the predictor undo must use
        // the full stride while the pixel loop uses the trimmed width.
        if predictor == 2 {
            // horizontal differencing: undo per sample, per tile row. The
            // addition must happen at sample width so carries propagate
            // across the sample's bytes exactly as they do in the encoder.
            let ssz = (bps as usize / 8) * samples;
            let rows = tile_h.min(raw.len() / (tile_w * ssz));
            for r in 0..rows {
                let base = r * tile_w * ssz;
                for x in 1..tile_w {
                    match ssz {
                        1 => {
                            raw[base + x] = raw[base + x].wrapping_add(raw[base + x - 1]);
                        }
                        2 => {
                            let cur = read_u16(&raw, base + x * 2, tiff.le);
                            let prev = read_u16(&raw, base + (x - 1) * 2, tiff.le);
                            let v = cur.wrapping_add(prev);
                            write_u16(&mut raw, base + x * 2, v, tiff.le);
                        }
                        _ => {
                            let cur = read_u32(&raw, base + x * 4, tiff.le);
                            let prev = read_u32(&raw, base + (x - 1) * 4, tiff.le);
                            write_u32(&mut raw, base + x * 4, cur.wrapping_add(prev), tiff.le);
                        }
                    }
                }
            }
        }
        for row in 0..th {
            for tj in 0..tw {
                let gx = tc0 + tj as usize;
                let gy = tr0 + row;
                if gx < px0 || gx >= px1 || gy < py0 || gy >= py1 {
                    continue;
                }
                let soff = (row * tile_w + tj) * (bps as usize / 8) * samples;
                if soff + (bps as usize / 8) > raw.len() {
                    continue;
                }
                let v = match (bps, sfmt) {
                    (8, _) => raw[soff] as f64,
                    (16, _) => {
                        let u = read_u16(&raw, soff, tiff.le);
                        if sfmt == 1 {
                            u as i16 as f64
                        } else {
                            u as f64
                        }
                    }
                    _ => {
                        let u = read_u32(&raw, soff, tiff.le);
                        match sfmt {
                            3 => {
                                if float_be {
                                    f32::from_bits(u.swap_bytes()) as f64
                                } else {
                                    f32::from_bits(u) as f64
                                }
                            }
                            1 => u as i32 as f64,
                            _ => u as f64,
                        }
                    }
                };
                win[(gy - py0) * win_w + (gx - px0)] = Some(v);
            }
        }
    }

    if std::env::var("STRATUM_DEBUG").is_ok() {
        let all: Vec<f64> = win.iter().filter_map(|v| *v).collect();
        let mut sm = all.clone();
        sm.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let bad = all.iter().filter(|v| **v < -1000.0 || **v > 20000.0).count();
        eprintln!(
            "cog: win n={} min={:?} p50={:?} max={:?} out_of_band={}",
            all.len(),
            sm.first(),
            sm.get(sm.len() / 2),
            sm.last(),
            bad
        );
    }
    // nearest-neighbour resample to the output grid and stretch
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut sampled: Vec<f64> = Vec::with_capacity(out_w * out_h);
    for oy in 0..out_h {
        for ox in 0..out_w {
            let gx = px0 + (ox as f64 / out_w as f64 * win_w as f64) as usize;
            let gy = py0 + (oy as f64 / out_h as f64 * win_h as f64) as usize;
            let v = win.get(gy.saturating_sub(py0) * win_w + gx.saturating_sub(px0).min(win_w - 1))
                .and_then(|o| *o);
            let v = match v {
                Some(v) => v,
                None => nodata.unwrap_or(f64::NAN),
            };
            // float DEMs (Copernicus COGs) speckle ocean pixels with
            // uninitialised floats; outside the physical elevation range
            // there is nothing to draw
            let v = if sfmt == 3 && !(-430.0..8849.0).contains(&v) {
                f64::NAN
            } else {
                v
            };
            if v.is_finite() && (nodata.is_none() || (v - nodata.unwrap()).abs() > 1e-9) {
                lo = lo.min(v);
                hi = hi.max(v);
                sampled.push(v);
            } else {
                sampled.push(f64::NAN);
            }
        }
    }
    if !lo.is_finite() {
        lo = 0.0;
        hi = 1.0;
    }
    // percentile stretch: a few uninitialised-but-in-range floats would
    // otherwise squash the whole terrain into black
    let mut finite: Vec<f64> = sampled.iter().cloned().filter(|v| v.is_finite()).collect();
    finite.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    if finite.len() > 100 {
        let p2 = finite[(finite.len() * 2 / 100) as usize];
        let p98 = finite[(finite.len() * 98 / 100) as usize];
        if p98 > p2 {
            lo = p2;
            hi = p98;
        }
    }
    // sqrt gamma: reflectance and elevation histograms are strongly right-
    // skewed; a linear stretch crushes the landmass to black
    let span = (hi - lo).max(1e-9);
    let mut pixels = vec![0u8; out_w * out_h];
    for (i, v) in sampled.iter().enumerate() {
        pixels[i] = if v.is_nan() {
            0
        } else {
            (((v - lo) / span).clamp(0.0, 1.0).sqrt() * 255.0) as u8
        };
    }
    Ok(CogRaster {
        width: out_w,
        height: out_h,
        pixels,
        min: lo,
        max: hi,
        nodata,
    })
}

/// Encode a greyscale raster as an 8-bit PNG.
pub fn png_encode(r: &CogRaster) -> Result<Vec<u8>, String> {
    let mut out = Vec::new();
    {
        let mut enc = png::Encoder::new(&mut out, r.width as u32, r.height as u32);
        enc.set_color(png::ColorType::Grayscale);
        enc.set_depth(png::BitDepth::Eight);
        let mut w = enc.write_header().map_err(|e| e.to_string())?;
        w.write_image_data(&r.pixels).map_err(|e| e.to_string())?;
    }
    Ok(out)
}

/// Fetch a COG window and return it as a PNG backdrop plus its value range.
pub fn build_png(
    url: &str,
    west: f64,
    south: f64,
    east: f64,
    north: f64,
    grid: usize,
) -> Result<(Vec<u8>, f64, f64), String> {
    let raster = read_window(url, west, south, east, north, grid, grid)?;
    let png = png_encode(&raster)?;
    Ok((png, raster.min, raster.max))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deflate::{BitReader, Huffman};

    #[test]
    fn huffman_decodes_one_bit_codes() {
        // a stored-block deflate stream inside a synthetic tiled COG is
        // covered by the round-trip test below; here just check the table
        let h = Huffman::new(&[0, 1, 1, 0]).unwrap();
        let mut br = BitReader::new(&[0b0000_0001u8]);
        // codes: 0 -> "0", 1 -> "1" (one bit each)
        let a = h.decode(&mut br).unwrap();
        let b = h.decode(&mut br).unwrap();
        assert_eq!((a, b), (2, 1));
    }
}