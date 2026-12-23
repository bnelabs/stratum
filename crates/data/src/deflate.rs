//! Minimal DEFLATE (RFC 1951) decoder: stored, fixed and dynamic Huffman
//! blocks. Enough to inflate GeoTIFF tiles from Cloud-Optimized GeoTIFFs
//! without pulling in a compression crate.

pub struct BitReader<'a> {
    data: &'a [u8],
    byte: usize,
    acc: u64,
    nbits: u32,
}

impl<'a> BitReader<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        BitReader {
            data,
            byte: 0,
            acc: 0,
            nbits: 0,
        }
    }

    fn fill(&mut self, need: u32) -> Result<(), String> {
        while self.nbits < need {
            if self.byte >= self.data.len() {
                return Err("deflate: input truncated".into());
            }
            self.acc |= (self.data[self.byte] as u64) << self.nbits;
            self.byte += 1;
            self.nbits += 8;
        }
        Ok(())
    }

    pub fn bits(&mut self, n: u32) -> Result<u32, String> {
        if n == 0 {
            return Ok(0);
        }
        self.fill(n)?;
        let v = (self.acc & ((1u64 << n) - 1)) as u32;
        self.acc >>= n;
        self.nbits -= n;
        Ok(v)
    }

    /// Discard the bits of the current byte (stored blocks are byte-aligned).
    pub fn align(&mut self) -> Result<(), String> {
        let drop = self.nbits % 8;
        self.bits(drop)?;
        Ok(())
    }
}

/// Canonical Huffman table built from code lengths (as in RFC 1951 3.2.2).
#[derive(Debug)]
pub struct Huffman {
    counts: [u16; 16],
    symbols: Vec<u16>,
}

impl Huffman {
    pub fn new(lengths: &[u8]) -> Result<Self, String> {
        if lengths.len() > u16::MAX as usize {
            return Err("deflate: too many code lengths".into());
        }
        let mut counts = [0u16; 16];
        for &l in lengths {
            // counts is indexed by code length; a malformed table with an
            // entry > 15 would otherwise panic instead of erroring
            if l > 15 {
                return Err(format!("deflate: code length {l} exceeds 15"));
            }
            counts[l as usize] += 1;
        }
        counts[0] = 0;
        let mut offs = [0u16; 16];
        for i in 1..16 {
            offs[i] = offs[i - 1] + counts[i - 1];
        }
        let mut symbols = vec![0u16; lengths.len()];
        for (sym, &l) in lengths.iter().enumerate() {
            if l != 0 {
                symbols[offs[l as usize] as usize] = sym as u16;
                offs[l as usize] += 1;
            }
        }
        Ok(Huffman { counts, symbols })
    }

    /// Decode one symbol one bit at a time; slow but dependency-free and
    /// tile-sized inputs make it irrelevant.
    pub fn decode(&self, br: &mut BitReader) -> Result<u16, String> {
        let mut code: i32 = 0;
        let mut first: i32 = 0;
        let mut index: i32 = 0;
        for len in 1..16 {
            code |= br.bits(1)? as i32;
            let count = self.counts[len] as i32;
            if code - count < first {
                return Ok(self.symbols[(index + (code - first)) as usize]);
            }
            index += count;
            first += count;
            first <<= 1;
            code <<= 1;
        }
        Err("deflate: invalid huffman code".into())
    }
}

const LENGTH_BASE: [u16; 29] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115,
    131, 163, 195, 227, 258,
];
const LENGTH_EXTRA: [u8; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];
const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
];
const DIST_EXTRA: [u8; 30] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12,
    13, 13,
];
const CLEN_ORDER: [usize; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

fn fixed_tables() -> (Huffman, Huffman) {
    let mut lit = [0u8; 288];
    for (i, l) in lit.iter_mut().enumerate() {
        *l = if i < 144 {
            8
        } else if i < 256 {
            9
        } else if i < 280 {
            7
        } else {
            8
        };
    }
    let dist = vec![5u8; 30];
    (
        Huffman::new(&lit).expect("fixed literal table"),
        Huffman::new(&dist).expect("fixed distance table"),
    )
}

/// Inflate `input` to at least `expected` bytes (hint only; the decoder
/// grows as needed).
pub fn inflate(input: &[u8], expected: usize) -> Result<Vec<u8>, String> {
    let mut out: Vec<u8> = Vec::with_capacity(expected.max(1024));
    let mut br = BitReader::new(input);
    loop {
        let bfinal = br.bits(1)?;
        let btype = br.bits(2)?;
        match btype {
            0 => {
                br.align()?;
                let len = br.bits(16)? as usize;
                let nlen = br.bits(16)? as usize;
                if (len ^ 0xFFFF) != nlen {
                    return Err("deflate: stored block length mismatch".into());
                }
                for _ in 0..len {
                    let b = br.bits(8)? as u8;
                    out.push(b);
                }
            }
            1 | 2 => {
                let (lit_huff, dist_huff) = if btype == 1 {
                    fixed_tables()
                } else {
                    let hlit = br.bits(5)? as usize + 257;
                    let hdist = br.bits(5)? as usize + 1;
                    let hclen = br.bits(4)? as usize + 4;
                    let mut clen_lengths = [0u8; 19];
                    for i in 0..hclen {
                        clen_lengths[CLEN_ORDER[i]] = br.bits(3)? as u8;
                    }
                    let clen_huff = Huffman::new(&clen_lengths)?;
                    let mut lengths = vec![0u8; hlit + hdist];
                    let mut i = 0;
                    while i < hlit + hdist {
                        let sym = clen_huff.decode(&mut br)?;
                        match sym {
                            0..=15 => {
                                lengths[i] = sym as u8;
                                i += 1;
                            }
                            16 => {
                                if i == 0 {
                                    return Err("deflate: repeat with no previous".into());
                                }
                                let prev = lengths[i - 1];
                                let rep = 3 + br.bits(2)? as usize;
                                for _ in 0..rep {
                                    if i >= lengths.len() {
                                        break;
                                    }
                                    lengths[i] = prev;
                                    i += 1;
                                }
                            }
                            17 => {
                                let rep = 3 + br.bits(3)? as usize;
                                i += rep;
                            }
                            18 => {
                                let rep = 11 + br.bits(7)? as usize;
                                i += rep;
                            }
                            _ => return Err("deflate: bad code-length symbol".into()),
                        }
                    }
                    if i > hlit + hdist {
                        return Err("deflate: code lengths overflow".into());
                    }
                    let lit_huff = Huffman::new(&lengths[..hlit])?;
                    let dist_huff = Huffman::new(&lengths[hlit..])?;
                    (lit_huff, dist_huff)
                };
                loop {
                    let sym = lit_huff.decode(&mut br)?;
                    if sym < 256 {
                        out.push(sym as u8);
                    } else if sym == 256 {
                        break;
                    } else {
                        let idx = sym as usize - 257;
                        if idx >= 29 {
                            return Err("deflate: bad length symbol".into());
                        }
                        let len =
                            LENGTH_BASE[idx] as usize + br.bits(LENGTH_EXTRA[idx] as u32)? as usize;
                        let dsym = dist_huff.decode(&mut br)? as usize;
                        if dsym >= 30 {
                            return Err("deflate: bad distance symbol".into());
                        }
                        let dist =
                            DIST_BASE[dsym] as usize + br.bits(DIST_EXTRA[dsym] as u32)? as usize;
                        if dist > out.len() {
                            return Err("deflate: distance before start".into());
                        }
                        let start = out.len() - dist;
                        for k in 0..len {
                            let b = out[start + k];
                            out.push(b);
                        }
                    }
                }
            }
            _ => return Err("deflate: reserved block type".into()),
        }
        if bfinal == 1 {
            break;
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stored_blocks_round_trip() {
        // hand-built stored-block stream: one final block, "abcdefg"
        let mut acc: u32 = 0b1; // BFINAL=1
        let mut nbits = 1;
        let mut bytes: Vec<u8> = Vec::new();
        let emit = |acc: &mut u32, nbits: &mut u32, bytes: &mut Vec<u8>, val: u32, n: u32| {
            *acc |= val << *nbits;
            *nbits += n;
            while *nbits >= 8 {
                bytes.push((*acc & 0xFF) as u8);
                *acc >>= 8;
                *nbits -= 8;
            }
        };
        emit(&mut acc, &mut nbits, &mut bytes, 0b00, 2); // stored
        emit(&mut acc, &mut nbits, &mut bytes, 0, 5); // pad to byte boundary
        emit(&mut acc, &mut nbits, &mut bytes, 7, 16); // LEN
        emit(&mut acc, &mut nbits, &mut bytes, !7u32 & 0xFFFF, 16); // NLEN
        for &b in b"abcdefg" {
            emit(&mut acc, &mut nbits, &mut bytes, b as u32, 8);
        }
        if nbits > 0 {
            bytes.push((acc & 0xFF) as u8);
        }
        let out = inflate(&bytes, 7).expect("stored inflate");
        assert_eq!(&out, b"abcdefg");
    }

    /// LSB-first bit emitter for hand-built deflate streams.
    struct BitWriter {
        bytes: Vec<u8>,
        acc: u32,
        n: u32,
    }

    impl BitWriter {
        fn new() -> Self {
            BitWriter {
                bytes: Vec::new(),
                acc: 0,
                n: 0,
            }
        }
        fn bit(&mut self, b: u32) {
            self.acc |= (b & 1) << self.n;
            self.n += 1;
            if self.n == 8 {
                self.bytes.push(self.acc as u8);
                self.acc = 0;
                self.n = 0;
            }
        }
        /// n bits, value LSB-first (raw field order)
        fn bits(&mut self, v: u32, n: u32) {
            for i in 0..n {
                self.bit((v >> i) & 1);
            }
        }
        /// a Huffman code: its bits go into the stream starting from the
        /// code's most significant bit (RFC 1951 §3.1.1)
        fn code(&mut self, code: u32, len: u32) {
            for i in (0..len).rev() {
                self.bit((code >> i) & 1);
            }
        }
        fn finish(mut self) -> Vec<u8> {
            if self.n > 0 {
                self.bytes.push(self.acc as u8);
            }
            self.bytes
        }
    }

    /// Fixed literal/length code for symbol s (RFC 1951 §3.2.6).
    fn fixed_lit(s: u32) -> (u32, u32) {
        match s {
            0..=143 => (48 + s, 8),
            144..=255 => (400 + s - 144, 9),
            256..=279 => (s - 256, 7),
            _ => (192 + s - 280, 8),
        }
    }

    #[test]
    fn fixed_huffman_literals_round_trip() {
        let mut bw = BitWriter::new();
        bw.bit(1); // final
        bw.bits(1, 2); // fixed Huffman
        for &c in b"ABC" {
            let (code, len) = fixed_lit(c as u32);
            bw.code(code, len);
        }
        let (code, len) = fixed_lit(256); // end of block
        bw.code(code, len);
        let out = inflate(&bw.finish(), 3).expect("fixed inflate");
        assert_eq!(&out, b"ABC");
    }

    #[test]
    fn adversarial_streams_error_not_panic() {
        // reserved block type 3
        let mut bw = BitWriter::new();
        bw.bit(1);
        bw.bits(0b11, 2);
        bw.bits(0, 5); // padding
        let e = inflate(&bw.finish(), 0).unwrap_err();
        assert!(e.contains("reserved"), "unexpected error: {e}");

        // truncated mid-block: literal emitted, no end-of-block
        let mut bw = BitWriter::new();
        bw.bit(1);
        bw.bits(1, 2);
        let (code, len) = fixed_lit(b'A' as u32);
        bw.code(code, len);
        let e = inflate(&bw.finish(), 1).unwrap_err();
        assert!(e.contains("truncated"), "unexpected error: {e}");

        // length symbol before any output: distance 1 > out.len() == 0
        let mut bw = BitWriter::new();
        bw.bit(1);
        bw.bits(1, 2);
        let (code, len) = fixed_lit(257); // length 3, zero extra bits
        bw.code(code, len);
        bw.bits(0, LENGTH_EXTRA[0] as u32);
        bw.code(0, 5); // distance symbol 0 → distance 1
        bw.bits(0, DIST_EXTRA[0] as u32);
        let e = inflate(&bw.finish(), 3).unwrap_err();
        assert!(e.contains("distance before start"), "unexpected: {e}");
    }

    #[test]
    fn huffman_rejects_out_of_range_lengths() {
        // pub API hardening: a code length > 15 used to index counts[16]
        // out of bounds and panic
        let e = Huffman::new(&[0, 16, 0]).unwrap_err();
        assert!(e.contains("exceeds 15"), "unexpected error: {e}");
        assert!(Huffman::new(&[0, 15, 1, 1]).is_ok());
    }
}
