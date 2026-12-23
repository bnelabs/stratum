//! stratum-view: shared software rendering for native and wasm targets.
//!
//! No GPU, no windowing: the globe is rasterized by an orthographic
//! projection into an RGB buffer and encoded as PNG, which keeps the whole
//! pipeline verifiable on a headless build server (and inside the browser
//! viewer, which blits the same projections to a canvas).

pub mod globe;

pub use globe::{render_globe, GlobeParams, GeoLayer};

/// Decoded raster in RGB8.
#[derive(Clone, Debug)]
pub struct Raster {
    pub width: usize,
    pub height: usize,
    pub rgb: Vec<u8>,
}

/// Decode a PNG (grayscale or RGB) into RGB8.
pub fn decode_png(bytes: &[u8]) -> Result<Raster, String> {
    let decoder = png::Decoder::new(std::io::Cursor::new(bytes));
    let mut reader = decoder.read_info().map_err(|e| e.to_string())?;
    let info = reader.info().clone();
    let channels = match info.color_type {
        png::ColorType::Grayscale => 1,
        png::ColorType::Rgb => 3,
        other => return Err(format!("unsupported color type {other:?}")),
    };
    if info.bit_depth != png::BitDepth::Eight {
        return Err("unsupported bit depth".into());
    }
    let mut buf = vec![0u8; info.width as usize * info.height as usize * channels];
    reader.next_frame(&mut buf).map_err(|e| e.to_string())?;
    let w = info.width as usize;
    let h = info.height as usize;
    let mut rgb = vec![0u8; w * h * 3];
    match info.color_type {
        png::ColorType::Grayscale => {
            for i in 0..w * h {
                let v = buf[i];
                rgb[i * 3] = v;
                rgb[i * 3 + 1] = v;
                rgb[i * 3 + 2] = v;
            }
        }
        _ => {
            rgb.copy_from_slice(&buf[..w * h * 3]);
        }
    }
    Ok(Raster { width: w, height: h, rgb })
}

/// Encode RGB8 as a PNG.
pub fn encode_png_rgb(w: usize, h: usize, rgb: &[u8]) -> Result<Vec<u8>, String> {
    let mut out: Vec<u8> = Vec::new();
    {
        let mut encoder = png::Encoder::new(&mut out, w as u32, h as u32);
        encoder.set_color(png::ColorType::Rgb);
        encoder.set_depth(png::BitDepth::Eight);
        let mut writer = encoder.write_header().map_err(|e| e.to_string())?;
        writer.write_image_data(rgb).map_err(|e| e.to_string())?;
    }
    Ok(out)
}

/// Standard base64 (used for rasters inside the web bundle JSON).
pub fn b64_encode(data: &[u8]) -> String {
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

pub fn b64_decode(s: &str) -> Result<Vec<u8>, String> {
    fn val(c: u8) -> Result<u32, String> {
        match c {
            b'A'..=b'Z' => Ok((c - b'A') as u32),
            b'a'..=b'z' => Ok((c - b'a' as u8 + 26) as u32),
            b'0'..=b'9' => Ok((c - b'0' + 52) as u32),
            b'+' => Ok(62),
            b'/' => Ok(63),
            _ => Err(format!("bad base64 char {}", c as char)),
        }
    }
    let bytes: Vec<u8> = s.bytes().filter(|c| !c.is_ascii_whitespace() && *c != b'=').collect();
    let mut out = Vec::with_capacity(bytes.len() / 4 * 3 + 3);
    for chunk in bytes.chunks(4) {
        let mut n = 0u32;
        for &c in chunk {
            n = (n << 6) | val(c)?;
        }
        // The shifts must depend on the chunk length: a full chunk carries
        // 24 bits in 3 bytes, but a 3-char tail carries 18 bits in 2 bytes
        // and a 2-char tail 12 bits in 1 byte. Shifting every tail as if it
        // were full-width corrupts the final 1-2 bytes of unpadded input.
        match chunk.len() {
            4 => {
                out.push((n >> 16) as u8);
                out.push((n >> 8) as u8);
                out.push(n as u8);
            }
            3 => {
                out.push((n >> 10) as u8);
                out.push((n >> 2) as u8);
            }
            2 => out.push((n >> 4) as u8),
            _ => return Err("base64: trailing single character".into()),
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn b64_round_trips_every_tail_length() {
        // the packed-bundle path encodes rasters and the viewers decode
        // them; also cover unpadded input, which the decoder strips '=' from
        for len in 0..17usize {
            let data: Vec<u8> = (0..len).map(|i| (i * 37 + 11) as u8).collect();
            let encoded = b64_encode(&data);
            assert_eq!(
                b64_decode(&encoded).expect("padded round trip"),
                data,
                "len {len} padded"
            );
            let unpadded: String = encoded.chars().filter(|c| *c != '=').collect();
            assert_eq!(
                b64_decode(&unpadded).expect("unpadded round trip"),
                data,
                "len {len} unpadded"
            );
        }
    }

    #[test]
    fn b64_known_vectors_and_errors() {
        // RFC 4648 appendix C vectors
        assert_eq!(b64_decode("").unwrap(), Vec::<u8>::new());
        assert_eq!(b64_decode("QQ").unwrap(), b"A");
        assert_eq!(b64_decode("QUI").unwrap(), b"AB");
        assert_eq!(b64_decode("QUJD").unwrap(), b"ABC");
        assert_eq!(b64_decode("QUJD\nRA==").unwrap(), b"ABCD");
        // whitespace inside the payload is tolerated (MCP transports wrap)
        assert_eq!(b64_decode("QU JD").unwrap(), b"ABC");
        // a lone trailing character carries 4 bits — not a byte: 4k+1
        // unpadded lengths are malformed and must error
        assert!(b64_decode("Q").is_err(), "single char must error");
        assert!(b64_decode("QUIIU").is_err(), "5 chars = 4+1 tail must error");
        assert!(b64_decode("Q!*bad").is_err());
    }
}