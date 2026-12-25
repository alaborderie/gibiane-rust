//! A small RGB raster and its PNG encoding, without any dependency: the image
//! data is a zlib stream of stored (uncompressed) blocks.

pub struct Image {
    width: usize,
    height: usize,
    pixels: Vec<u8>,
}

impl Image {
    /// A white image.
    pub fn new(width: usize, height: usize) -> Self {
        Self { width, height, pixels: vec![255; width * height * 3] }
    }

    fn set(&mut self, x: f64, y: f64, color: [u8; 3]) {
        if x >= 0.0 && y >= 0.0 && (x as usize) < self.width && (y as usize) < self.height {
            let at = 3 * (y as usize * self.width + x as usize);
            self.pixels[at..at + 3].copy_from_slice(&color);
        }
    }

    /// One pixel wide segments through the points.
    pub fn stroke(&mut self, points: &[[f64; 2]], color: [u8; 3]) {
        for pair in points.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            // The drawing lies in the page; the bound only guards the loop.
            let steps = (b[0] - a[0]).abs().max((b[1] - a[1]).abs()).ceil().clamp(1.0, 1e5) as u32;
            for i in 0..=steps {
                let t = f64::from(i) / f64::from(steps);
                self.set(a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), color);
            }
        }
    }

    /// Fills a polygon by the even-odd rule, sampled at pixel centres.
    pub fn fill(&mut self, points: &[[f64; 2]], color: [u8; 3]) {
        let low = points.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min).max(0.0) as usize;
        let high = points.iter().map(|p| p[1]).fold(0.0, f64::max).min(self.height as f64 - 1.0) as usize;
        for row in low..=high {
            let y = row as f64 + 0.5;
            let mut cuts: Vec<f64> = points
                .iter()
                .zip(points.iter().cycle().skip(1))
                .filter(|(a, b)| (a[1] <= y) != (b[1] <= y))
                .map(|(a, b)| a[0] + (y - a[1]) / (b[1] - a[1]) * (b[0] - a[0]))
                .collect();
            cuts.sort_by(f64::total_cmp);
            for span in cuts.as_chunks::<2>().0 {
                let mut x = (span[0] - 0.5).ceil();
                while x + 0.5 <= span[1] {
                    self.set(x, row as f64, color);
                    x += 1.0;
                }
            }
        }
    }

    pub fn encode(&self) -> Vec<u8> {
        // Each row starts with its filter type, 0 for none.
        let mut raw = Vec::with_capacity((3 * self.width + 1) * self.height);
        for row in self.pixels.chunks_exact(3 * self.width) {
            raw.push(0);
            raw.extend_from_slice(row);
        }
        let mut data = vec![0x78, 0x01];
        let mut blocks = raw.chunks(0xFFFF).peekable();
        while let Some(block) = blocks.next() {
            let length = block.len() as u16;
            data.push(u8::from(blocks.peek().is_none()));
            data.extend_from_slice(&length.to_le_bytes());
            data.extend_from_slice(&(!length).to_le_bytes());
            data.extend_from_slice(block);
        }
        data.extend_from_slice(&adler32(&raw).to_be_bytes());
        let mut header = Vec::new();
        header.extend_from_slice(&(self.width as u32).to_be_bytes());
        header.extend_from_slice(&(self.height as u32).to_be_bytes());
        // 8 bits per channel, RGB, no interlace.
        header.extend_from_slice(&[8, 2, 0, 0, 0]);
        let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
        for (name, body) in [(b"IHDR", &header), (b"IDAT", &data), (b"IEND", &Vec::new())] {
            out.extend_from_slice(&(body.len() as u32).to_be_bytes());
            let start = out.len();
            out.extend_from_slice(name);
            out.extend_from_slice(body);
            let crc = crc32(&out[start..]);
            out.extend_from_slice(&crc.to_be_bytes());
        }
        out
    }
}

fn crc32(bytes: &[u8]) -> u32 {
    !bytes.iter().fold(!0u32, |mut c, &b| {
        c ^= u32::from(b);
        for _ in 0..8 {
            c = (c >> 1) ^ (0xEDB8_8320 & (c & 1).wrapping_neg());
        }
        c
    })
}

fn adler32(bytes: &[u8]) -> u32 {
    let (a, b) = bytes.iter().fold((1u32, 0u32), |(a, b), &v| {
        let a = (a + u32::from(v)) % 65521;
        (a, (b + a) % 65521)
    });
    (b << 16) | a
}
