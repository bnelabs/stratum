//! Cloud-Optimized GeoTIFF window reader.
//!
//! Range-requests only the pixels a study window needs: parse the IFD, fetch
//! the tiles (or strips) that overlap the window, inflate them (DEFLATE or
//! stored), undo the TIFF predictor — horizontal differencing (tag 317=2)
//! or the libtiff floating-point byte-plane predictor (tag 317=3) used by
//! Copernicus GLO-30 COGs — and resample to an 8-bit greyscale raster.
//! Supports 8/16/32-bit samples, single-band rasters, tiled or striped
//! layout — which covers the Copernicus DEM GLO-30 COGs and most USGS/EU
//! elevation products. Georeferencing uses ModelPixelScale/ModelTiepoint
//! when present; otherwise the window is mapped onto the full raster extent.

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

/// A decoded COG window at raster resolution, before resampling.
pub struct RawWindow {
    /// decoded samples, row-major over the pixel window; `None` where no
    /// tile covered the pixel
    pub values: Vec<Option<f64>>,
    /// window size in pixels
    pub width: usize,
    pub height: usize,
    /// raster coordinates of the window's top-left pixel
    pub px0: usize,
    pub py0: usize,
    pub nodata: Option<f64>,
}

struct WindowAsm {
    values: Vec<Option<f64>>,
    win_w: usize,
    win_h: usize,
    px0: usize,
    py0: usize,
    nodata: Option<f64>,
    sfmt: u16,
}

/// Undo the libtiff floating-point predictor (tag 317 = 3) on one encoded
/// row, in place.
///
/// Mirrors libtiff's `fpAcc`: the encoder reorders each sample's bytes into
/// byte planes (plane 0 = most significant byte, plane `bps-1` = least
/// significant) and then horizontally differences the whole row as one
/// contiguous run — the carry crosses plane boundaries, so the undo must
/// prefix-sum the full row before de-interleaving. After the prefix sum,
/// sample `i`'s byte `b` (in file order) is plane `bps-1-b` at position `i`.
fn fp_undo_row(raw: &mut [u8], samples_per_row: usize) {
    let n = raw.len();
    for i in 1..n {
        raw[i] = raw[i].wrapping_add(raw[i - 1]);
    }
    let bps = n / samples_per_row;
    let mut out = vec![0u8; n];
    for i in 0..samples_per_row {
        for b in 0..bps {
            out[i * bps + b] = raw[(bps - 1 - b) * samples_per_row + i];
        }
    }
    raw.copy_from_slice(&out);
}

/// Undo the tile/strip predictor on an inflated tile or strip buffer.
/// Edge tiles keep the full `tile_w` row stride (only the first `tw`
/// columns carry data), so both undos work at the full stride.
fn undo_tile_predictor(
    raw: &mut [u8],
    predictor: u16,
    bps: u32,
    samples: usize,
    tile_w: usize,
    tile_h: usize,
    le: bool,
) {
    let ssz = (bps as usize / 8) * samples;
    if ssz == 0 || tile_w == 0 {
        return;
    }
    let rows = tile_h.min(raw.len() / (tile_w * ssz));
    if predictor == 3 {
        for r in 0..rows {
            let base = r * tile_w * ssz;
            fp_undo_row(&mut raw[base..base + tile_w * ssz], tile_w * samples);
        }
    } else if predictor == 2 {
        // horizontal differencing: undo per sample, per tile row. The
        // addition must happen at sample width so carries propagate
        // across the sample's bytes exactly as they do in the encoder.
        for r in 0..rows {
            let base = r * tile_w * ssz;
            for x in 1..tile_w {
                match ssz {
                    1 => {
                        raw[base + x] = raw[base + x].wrapping_add(raw[base + x - 1]);
                    }
                    2 => {
                        let cur = read_u16(raw, base + x * 2, le);
                        let prev = read_u16(raw, base + (x - 1) * 2, le);
                        let v = cur.wrapping_add(prev);
                        write_u16(raw, base + x * 2, v, le);
                    }
                    _ => {
                        let cur = read_u32(raw, base + x * 4, le);
                        let prev = read_u32(raw, base + (x - 1) * 4, le);
                        write_u32(raw, base + x * 4, cur.wrapping_add(prev), le);
                    }
                }
            }
        }
    }
}

/// Decode the COG window covering `west,south,east,north` at raster
/// resolution. `fetch` serves inclusive byte ranges — an HTTPS range GET in
/// production, an in-memory buffer in tests.
fn assemble_window(
    fetch: &dyn Fn(u64, u64) -> Result<Vec<u8>, String>,
    west: f64,
    south: f64,
    east: f64,
    north: f64,
) -> Result<WindowAsm, String> {
    let head = fetch(0, 65535)?;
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
    // TIFF 6.0 tag 339 (SampleFormat): 1 = UINT, 2 = INT, 3 = IEEEFP.
    // The spec default when the tag is absent is 1 (unsigned).
    let sfmt = tiff.u16_at(339, 0).unwrap_or(1) as u16;
    if bps == 16 && sfmt == 3 {
        return Err("cog: 16-bit float samples not supported".into());
    }
    // TIFF predictor (tag 317): 2 = horizontal differencing, 3 = the
    // floating-point byte-plane predictor used by Copernicus GLO-30 COGs.
    let predictor = tiff.u16_at(317, 0).unwrap_or(1) as u16;
    if predictor != 1 && predictor != 2 && predictor != 3 {
        return Err(format!("cog: predictor {predictor} not supported"));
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
    // decoded values look like elevations. The probe runs on predictor-
    // undone bytes so the heuristic sees sample-aligned floats.
    let float_be = {
        let probe_start = ranges.first().map(|r| r.0).unwrap_or(0);
        let probe = ranges
            .first()
            .map(|r| {
                let bytes = fetch(probe_start, r.1).unwrap_or_default();
                let mut raw = if comp == 3 || comp == 8 {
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
                if predictor != 1 {
                    undo_tile_predictor(
                        &mut raw,
                        predictor,
                        bps,
                        samples,
                        tile_w,
                        tile_h,
                        tiff.le,
                    );
                }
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
        let bytes = fetch(*start, *end)?;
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
        if predictor != 1 {
            undo_tile_predictor(
                &mut raw,
                predictor,
                bps,
                samples,
                tile_w,
                tile_h,
                tiff.le,
            );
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
                        if sfmt == 2 {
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
                            2 => u as i32 as f64,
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
    Ok(WindowAsm {
        values: win,
        win_w,
        win_h,
        px0,
        py0,
        nodata,
        sfmt,
    })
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
    let WindowAsm {
        values: win,
        win_w,
        win_h,
        px0,
        py0,
        nodata,
        sfmt,
    } = assemble_window(&(|s, e| range_fetch(url, s, e)), west, south, east, north)?;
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

/// Decode a COG window without resampling or stretching: the raw sample
/// values at raster resolution. Pins the predictor undos against reference
/// patches in tests; numeric workflows can use it for the elevations
/// themselves rather than a display raster.
pub fn read_raw_window(
    url: &str,
    west: f64,
    south: f64,
    east: f64,
    north: f64,
) -> Result<RawWindow, String> {
    read_raw_window_with(&(|s, e| range_fetch(url, s, e)), west, south, east, north)
}

fn read_raw_window_with(
    fetch: &dyn Fn(u64, u64) -> Result<Vec<u8>, String>,
    west: f64,
    south: f64,
    east: f64,
    north: f64,
) -> Result<RawWindow, String> {
    let asm = assemble_window(fetch, west, south, east, north)?;
    Ok(RawWindow {
        values: asm.values,
        width: asm.win_w,
        height: asm.win_h,
        px0: asm.px0,
        py0: asm.py0,
        nodata: asm.nodata,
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

    // ------------------------------------------------------------------
    // synthetic COG generator + floating-point predictor round-trip
    // ------------------------------------------------------------------

    /// One final stored-block deflate stream. The crate ships a deflate
    /// decoder, not an encoder; stored blocks exercise the same inflate
    /// path as real COG tiles without pulling in a compressor.
    fn deflate_stored(data: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(data.len() + 16);
        let mut chunks = data.chunks(65535).peekable();
        while let Some(chunk) = chunks.next() {
            let last = chunks.peek().is_none();
            out.push(if last { 1 } else { 0 });
            let len = chunk.len() as u16;
            out.extend_from_slice(&len.to_le_bytes());
            out.extend_from_slice(&(!len).to_le_bytes());
            out.extend_from_slice(chunk);
        }
        out
    }

    /// FP-predictor encode of one row, in place: the mirror of
    /// [`fp_undo_row`] (same plane layout, right-to-left differencing as
    /// libtiff's `fpDiff`).
    fn fp_diff_row(row: &mut [u8], samples_per_row: usize) {
        let n = row.len();
        let bps = n / samples_per_row;
        let mut planes = vec![0u8; n];
        for i in 0..samples_per_row {
            for b in 0..bps {
                planes[(bps - 1 - b) * samples_per_row + i] = row[i * bps + b];
            }
        }
        for i in (1..n).rev() {
            planes[i] = planes[i].wrapping_sub(planes[i - 1]);
        }
        row.copy_from_slice(&planes);
    }

    /// Build a minimal little-endian tiled COG: float32 samples, predictor
    /// 3, compression `compress` (1 = stored deflate, 8 = raw deflate).
    /// Image `width` x `height`, tiles `tile_w` x `tile_h`, row-major tile
    /// order. No georeferencing tags: the reader maps any window onto the
    /// full raster extent.
    fn build_synthetic_cog(
        width: usize,
        height: usize,
        tile_w: usize,
        tile_h: usize,
        compress: u16,
        values: &[f32],
    ) -> Vec<u8> {
        assert_eq!(values.len(), width * height);
        let tiles_x = (width + tile_w - 1) / tile_w;
        let tiles_y = (height + tile_h - 1) / tile_h;
        let mut tiles: Vec<Vec<u8>> = Vec::new();
        for tr in 0..tiles_y {
            for tc in 0..tiles_x {
                let mut tile = Vec::new();
                for r in 0..tile_h {
                    let gy = tr * tile_h + r;
                    let mut row = vec![0u8; tile_w * 4];
                    if gy < height {
                        for c in 0..tile_w {
                            let gx = tc * tile_w + c;
                            if gx < width {
                                row[c * 4..c * 4 + 4]
                                    .copy_from_slice(&values[gy * width + gx].to_le_bytes());
                            }
                        }
                    }
                    fp_diff_row(&mut row, tile_w);
                    tile.extend_from_slice(&row);
                }
                tiles.push(if compress == 8 {
                    deflate_stored(&tile)
                } else {
                    tile
                });
            }
        }
        // layout: header, IFD, tile-offset array, tile-count array, tiles
        let n_tags = 12usize; // 256 257 258 259 262 277 317 322 323 324 325 339
        let ifd_size = 2 + n_tags * 12 + 4;
        let hdr = 8usize;
        let off_arr1 = hdr + ifd_size;
        let off_arr2 = off_arr1 + tiles.len() * 4;
        let tiles_start = off_arr2 + tiles.len() * 4;
        let mut file: Vec<u8> = Vec::new();
        file.extend_from_slice(b"II");
        file.extend_from_slice(&42u16.to_le_bytes());
        file.extend_from_slice(&(hdr as u32).to_le_bytes());
        file.extend_from_slice(&(n_tags as u16).to_le_bytes());
        let mut entry = |tag: u16, typ: u16, cnt: u32, val: [u8; 4]| {
            file.extend_from_slice(&tag.to_le_bytes());
            file.extend_from_slice(&typ.to_le_bytes());
            file.extend_from_slice(&cnt.to_le_bytes());
            file.extend_from_slice(&val);
        };
        let short = |v: u16| [v as u8, (v >> 8) as u8, 0, 0];
        entry(256, 3, 1, short(width as u16));
        entry(257, 3, 1, short(height as u16));
        entry(258, 3, 1, short(32));
        entry(259, 3, 1, short(compress));
        entry(262, 3, 1, short(1));
        entry(277, 3, 1, short(1));
        entry(317, 3, 1, short(3));
        entry(322, 3, 1, short(tile_w as u16));
        entry(323, 3, 1, short(tile_h as u16));
        entry(324, 4, tiles.len() as u32, (off_arr1 as u32).to_le_bytes());
        entry(325, 4, tiles.len() as u32, (off_arr2 as u32).to_le_bytes());
        entry(339, 3, 1, short(3));
        file.extend_from_slice(&0u32.to_le_bytes()); // no next IFD
        assert_eq!(file.len(), off_arr1);
        let mut offs = Vec::new();
        let mut o = tiles_start;
        for t in &tiles {
            offs.push(o);
            o += t.len();
        }
        for x in offs {
            file.extend_from_slice(&(x as u32).to_le_bytes());
        }
        for t in &tiles {
            file.extend_from_slice(&(t.len() as u32).to_le_bytes());
        }
        assert_eq!(file.len(), tiles_start);
        for t in &tiles {
            file.extend_from_slice(t);
        }
        file
    }

    #[test]
    fn synthetic_cog_fp_predictor_round_trip() {
        // 20x8 image with 8x8 tiles: the third tile column is a 4-column
        // edge tile, exercising the full-stride predictor undo on a
        // clipped tile. Values include negatives, zero and a value near
        // the upper physical bound so no pixel falls outside the range
        // filter.
        let (w, h, tw, th) = (20usize, 8usize, 8usize, 8usize);
        let values: Vec<f32> = (0..w * h)
            .map(|i| {
                let x = (i % w) as f64;
                let y = (i / w) as f64;
                let mut v = 1200.0 + 400.0 * (0.7 * x).sin() * (0.4 * y).cos() + 3.0 * x - 7.0 * y;
                if i % 97 == 0 {
                    v = -120.5;
                } else if i % 89 == 0 {
                    v = 8500.25;
                } else if i % 83 == 0 {
                    v = 0.0;
                }
                v as f32
            })
            .collect();
        for compress in [1u16, 8u16] {
            let cog = build_synthetic_cog(w, h, tw, th, compress, &values);
            let data = std::sync::Arc::new(cog);
            let fetch = {
                let d = data.clone();
                move |s: u64, e: u64| -> Result<Vec<u8>, String> {
                    let end = (e as usize).min(d.len() - 1);
                    if s as usize > end {
                        return Err("empty range".into());
                    }
                    Ok(d[s as usize..=end].to_vec())
                }
            };
            let rw = read_raw_window_with(&fetch, 0.0, 0.0, 1.0, 1.0)
                .expect("synthetic COG window");
            assert_eq!((rw.width, rw.height), (w, h), "compress={compress}");
            assert_eq!((rw.px0, rw.py0), (0, 0), "compress={compress}");
            for (i, got) in rw.values.iter().enumerate() {
                let got =
                    got.unwrap_or_else(|| panic!("pixel {i} missing (compress={compress})"));
                // f32 -> f64 is exact and the predictor undo is integer-
                // exact, so the round-trip must be bit-identical
                assert_eq!(got, values[i] as f64, "pixel {i} (compress={compress})");
            }
        }
    }

    /// Build a single-tile, uncompressed integer-sample COG (no predictor,
    /// no GeoTIFF tags → the reader maps the whole raster) with an explicit
    /// SampleFormat tag. `samples` are the raw little-endian sample bytes,
    /// row-major.
    fn build_synthetic_cog_int(
        width: usize,
        height: usize,
        bps: u16,
        sfmt: u16,
        samples: &[u8],
    ) -> Vec<u8> {
        assert_eq!(samples.len(), width * height * (bps as usize / 8));
        let n_tags = 11usize; // 256 257 258 259 262 277 322 323 324 325 339
        let ifd_size = 2 + n_tags * 12 + 4;
        let hdr = 8usize;
        // single tile: count*esize == 4, so per the TIFF spec the offset
        // and the byte count are stored inline in their IFD value fields
        let tiles_start = hdr + ifd_size;
        let count = (width * height * (bps as usize / 8)) as u32;
        let mut file: Vec<u8> = Vec::new();
        file.extend_from_slice(b"II");
        file.extend_from_slice(&42u16.to_le_bytes());
        file.extend_from_slice(&(hdr as u32).to_le_bytes());
        file.extend_from_slice(&(n_tags as u16).to_le_bytes());
        let mut entry = |tag: u16, typ: u16, cnt: u32, val: [u8; 4]| {
            file.extend_from_slice(&tag.to_le_bytes());
            file.extend_from_slice(&typ.to_le_bytes());
            file.extend_from_slice(&cnt.to_le_bytes());
            file.extend_from_slice(&val);
        };
        let short = |v: u16| [v as u8, (v >> 8) as u8, 0, 0];
        entry(256, 3, 1, short(width as u16));
        entry(257, 3, 1, short(height as u16));
        entry(258, 3, 1, short(bps));
        entry(259, 3, 1, short(1)); // uncompressed
        entry(262, 3, 1, short(1));
        entry(277, 3, 1, short(1));
        entry(322, 3, 1, short(width as u16));
        entry(323, 3, 1, short(height as u16));
        entry(324, 4, 1, (tiles_start as u32).to_le_bytes());
        entry(325, 4, 1, count.to_le_bytes());
        entry(339, 3, 1, short(sfmt));
        file.extend_from_slice(&0u32.to_le_bytes()); // no next IFD
        assert_eq!(file.len(), tiles_start);
        file.extend_from_slice(samples);
        file
    }

    fn whole_raster_window(cog: &[u8]) -> RawWindow {
        let data = std::sync::Arc::new(cog.to_vec());
        let fetch = {
            let d = data.clone();
            move |s: u64, e: u64| -> Result<Vec<u8>, String> {
                let end = (e as usize).min(d.len() - 1);
                if s as usize > end {
                    return Err("empty range".into());
                }
                Ok(d[s as usize..=end].to_vec())
            }
        };
        read_raw_window_with(&fetch, 0.0, 0.0, 1.0, 1.0).expect("synthetic int COG window")
    }

    #[test]
    fn sample_format_tag_339_follows_tiff_spec() {
        // TIFF 6.0 tag 339: 1 = UINT, 2 = INT, 3 = IEEEFP. Regression test
        // for the inverted interpretation that decoded explicit-unsigned
        // 16-bit rasters as signed: every sample >= 32768 came back
        // negative, corrupting the most common real-world case (16-bit
        // reflectance/terrain rasters).
        let (w, h) = (8, 4);

        // 16-bit unsigned, explicit tag 339 = 1, spanning the sign boundary
        let u16: Vec<u16> = (0..w * h)
            .map(|i| [0u16, 1, 32767, 32768, 40000, 65534, 65535, 12345][i % 8])
            .collect();
        let bytes: Vec<u8> = u16.iter().flat_map(|v| v.to_le_bytes()).collect();
        let rw = whole_raster_window(&build_synthetic_cog_int(w, h, 16, 1, &bytes));
        for (i, got) in rw.values.iter().enumerate() {
            assert_eq!(
                *got,
                Some(u16[i] as f64),
                "u16 sample {i}: expected {}, got {got:?}",
                u16[i]
            );
        }

        // 16-bit signed, tag 339 = 2: the fix must not break the rarer
        // signed case
        let i16: Vec<i16> = (0..w * h)
            .map(|i| [-32768i16, -2, -1, 0, 1, 1000, 32767, -12345][i % 8])
            .collect();
        let bytes: Vec<u8> = i16.iter().flat_map(|v| v.to_le_bytes()).collect();
        let rw = whole_raster_window(&build_synthetic_cog_int(w, h, 16, 2, &bytes));
        for (i, got) in rw.values.iter().enumerate() {
            assert_eq!(*got, Some(i16[i] as f64), "i16 sample {i}");
        }

        // 32-bit unsigned at the 2^31 boundary
        let u32: Vec<u32> = (0..w * h)
            .map(|i| [0u32, 1, (1u32 << 31) - 1, 1u32 << 31, u32::MAX, 3_000_000_000][i % 6])
            .collect();
        let bytes: Vec<u8> = u32.iter().flat_map(|v| v.to_le_bytes()).collect();
        let rw = whole_raster_window(&build_synthetic_cog_int(w, h, 32, 1, &bytes));
        for (i, got) in rw.values.iter().enumerate() {
            assert_eq!(*got, Some(u32[i] as f64), "u32 sample {i}");
        }

        // 32-bit signed
        let i32: Vec<i32> = (0..w * h)
            .map(|i| [i32::MIN, -1, 0, 1, i32::MAX, -2_000_000_000][i % 6])
            .collect();
        let bytes: Vec<u8> = i32.iter().flat_map(|v| v.to_le_bytes()).collect();
        let rw = whole_raster_window(&build_synthetic_cog_int(w, h, 32, 2, &bytes));
        for (i, got) in rw.values.iter().enumerate() {
            assert_eq!(*got, Some(i32[i] as f64), "i32 sample {i}");
        }
    }

    // ------------------------------------------------------------------
    // Copernicus GLO-30 reference patch (libtiff ground truth)
    // ------------------------------------------------------------------

    /// 16x16 float32 patch decoded from the Copernicus GLO-30 tile
    /// `Copernicus_DSM_COG_10_N37_00_E014_00_DEM` (AWS Open Data), pixels
    /// (3150..3166, 900..916) — the south flank of Etna. Generated with
    /// the system libtiff 4.7.0, the reference implementation of tag 317=3
    /// and the library GDAL used when writing the COG. (ImageMagick's Q16
    /// pipeline clamps float samples to [0,1] on import, so it cannot
    /// preserve elevation-scale values; libtiff is the ground truth here.)
    /// Little-endian float32 bits, row-major, hex-encoded.
    const GLO30_REF_HEX: &str = concat!(
        "de069244a9489244637092447bb8924420e592449afc924458099344703e934496909344f2d49344c8549444ea70944430919444b5b49444c2cd94440c009544",
        "020d9244846d924460bf924434139344db449344555593445d639344b36b9344e0f69344444f9444aa9f94445cdd944427ff944448ff9444780d9544be1a9544",
        "010a9244a04b9244738f92440be392447041934403909344f8ce9344dff6934489129444664a94441a8694448ec29444aa179544731e95440d339544ef4b9544",
        "e10a924404419244767d9244e3c392447e2d9344fd859344cbd29344b6259444c96a944428639444739e9444d4cf9444c10595446e199544f23d9544945e9544",
        "d036924431959244a8d292444218934475699344ccd89344bc1a9444854e9444c381944418999444ccac94446ccb9444ac2a95441e389544d23e95446e5a9544",
        "914692445dbb92448311934401689344689b934488d0934456069444fc4794442d849444a7b7944465df9444a726954495319544e432954470459544675b9544",
        "120f924479709244b3d59244c33a9344b97c9344389993443cce9344711c9444f08f94447bf49444aeff944497199544701c954440279544923a9544964b9544",
        "172892448b64924423bd9244f5269344e4489344da8b934429ad934413fb9344746394449bb0944416e69444c0ec94444c0995445a2b95444d3395446a499544",
        "5b299244d86d9244cec19244ec1e9344ef519344ac7c93448cbf9344e9069444a84b94447655944451889444849d944434d39444f3129544e73595446d219544",
        "0e599244479392442fc992441c2493447c4993445b85934408bd9344bffb93440f429444b8489444ea569444237394449cb4944469d0944427ec944465159544",
        "4db59244e5bf9244ad079344f62f9344965393448a92934491c59344f8f593447e0e94449b169444252994440a5d9444bf8f944467c1944485f294448e099544",
        "3ec092449bf29244d5319344974b9344d56b9344f191934435c9934415f49344c9f99344842c9444c85a94442879944460a594448dc7944417fc9444000d9544",
        "bec2924462e79244792193444b499344ac729344eca593445ce19344d1f6934431fa9344f8159444cd3f9444e37194448b8d944474de9444b011954406069544",
        "e1cc9244ba0c93445f4e934415869344789b9344e8c693448bd693446ae99344daf99344caf393440611944430369444ff6c9444da9c9444b5b9944473da9444",
        "63e29244060a9344d9569344bdaa93447dc593448ec5934495d793443df4934485f79344a5ee934492389444bd579444e6739444cfb29444c7be9444f5c49444",
        "0c099344d0319344956093441b659344df93934425bf934446c49344aac59344e6f79344c5189444d8299444e8209444866794448ab59444daea9444610c9544"
    );

    #[test]
    #[ignore = "live network: fetches a Copernicus GLO-30 tile from AWS S3; run via `just test-net`"]
    fn glo30_fp_predictor_matches_reference() {
        const URL: &str = "https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N37_00_E014_00_DEM/Copernicus_DSM_COG_10_N37_00_E014_00_DEM.tif";
        // Window chosen so the reader's pixel window lands exactly on the
        // reference patch: raster pixels (3150, 900), 16x16, on the tile's
        // geographic grid (tiepoint 14.0/38.0, 1/3600 degree pixels).
        let west = 14.875_f64;
        let north = 37.75_f64;
        let east = 14.879_305_555_555_556_f64;
        let south = 37.745_694_444_444_446_f64;
        let rw =
            read_raw_window(URL, west, south, east, north).expect("GLO-30 window (network)");
        assert_eq!(
            (rw.px0, rw.py0, rw.width, rw.height),
            (3150, 900, 16, 16),
            "pixel window drifted from the reference patch"
        );
        let hx = |c: u8| -> u32 {
            (c as char)
                .to_digit(16)
                .unwrap_or_else(|| panic!("bad hex {c}"))
        };
        let bytes = GLO30_REF_HEX.as_bytes();
        assert_eq!(bytes.len(), 16 * 16 * 8);
        let mut reference: Vec<f64> = Vec::with_capacity(256);
        for p in bytes.chunks(8) {
            let mut a = [0u8; 4];
            for k in 0..4 {
                a[k] = (hx(p[2 * k]) << 4 | hx(p[2 * k + 1])) as u8;
            }
            reference.push(f32::from_le_bytes(a) as f64);
        }
        let mut in_range = 0usize;
        let mut exact = 0usize;
        let mut within_1_ulp = 0usize;
        for (i, got) in rw.values.iter().enumerate() {
            let got = got.unwrap_or_else(|| panic!("pixel {i} missing"));
            let exp = reference[i];
            if !(got.is_finite() && (-430.0..8849.0).contains(&got)) {
                continue;
            }
            in_range += 1;
            if got == exp {
                exact += 1;
                within_1_ulp += 1;
                continue;
            }
            // 1 LSB = 1 ULP of the reference float32
            let e32 = exp as f32;
            let ulp = if e32 == 0.0 {
                f32::from_bits(1) as f64
            } else {
                (f32::from_bits(e32.to_bits() + 1) as f64 - e32 as f64).abs()
            };
            if (got - exp).abs() <= ulp {
                within_1_ulp += 1;
            }
        }
        assert!(
            in_range * 100 >= reference.len() * 95,
            "only {}/{} pixels inside the physical elevation range",
            in_range,
            reference.len()
        );
        assert!(
            within_1_ulp * 100 >= in_range * 95,
            "fewer than 95% of in-range pixels within 1 LSB of the libtiff reference ({within_1_ulp}/{in_range})"
        );
        // the undo is integer-exact, so every in-range pixel must match
        // the reference bit-for-bit
        assert_eq!(
            exact, in_range,
            "decoded bits differ from the libtiff reference on {} of {in_range} in-range pixels",
            in_range - exact
        );
    }
}