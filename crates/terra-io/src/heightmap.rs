use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter};
use std::path::Path;
use tiff::decoder::DecodingResult;
use tiff::encoder::{colortype, TiffEncoder};

/// Grayscale bit depth for exported heightmap and uplift images.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HeightmapBitDepth {
    Bit8,
    Bit16,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ImageContainer {
    Png,
    Tiff,
}

fn detect_container(path: &Path) -> io::Result<ImageContainer> {
    let ext = path
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.to_ascii_lowercase());
    match ext.as_deref() {
        Some("png") => Ok(ImageContainer::Png),
        Some("tif" | "tiff") => Ok(ImageContainer::Tiff),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Unsupported image extension for '{}' (expected .png, .tif, or .tiff)",
                path.display()
            ),
        )),
    }
}

/// Read a `.png`, `.tif`, or `.tiff` image into a normalized `[0.0, 1.0]` scalar grid
/// `(width, height, values)`.
///
/// - 8-bit and 16-bit integer grayscale, grayscale+alpha, RGB, and RGBA images are converted
///   to scalar luminance in `[0.0, 1.0]`.
/// - Floating-point TIFFs inside `[0.0, 1.0]` keep their exact values; wider float ranges are
///   affinely normalized to `[0.0, 1.0]`.
pub fn read_normalized_grid(path: &Path) -> io::Result<(usize, usize, Vec<f64>)> {
    match detect_container(path)? {
        ImageContainer::Png => read_png_normalized(path),
        ImageContainer::Tiff => read_tiff_normalized(path),
    }
}

fn read_png_normalized(path: &Path) -> io::Result<(usize, usize, Vec<f64>)> {
    let file = File::open(path)?;
    let mut decoder = png::Decoder::new(BufReader::new(file));
    decoder.set_transformations(png::Transformations::EXPAND);
    let mut reader = decoder
        .read_info()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("PNG header error: {e}")))?;

    let mut buf = vec![0u8; reader.output_buffer_size()];
    let info = reader
        .next_frame(&mut buf)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("PNG decode error: {e}")))?;

    let width = info.width as usize;
    let height = info.height as usize;
    let pixels = width * height;
    let raw = &buf[..info.buffer_size()];

    let channels = match info.color_type {
        png::ColorType::Grayscale => 1usize,
        png::ColorType::GrayscaleAlpha => 2usize,
        png::ColorType::Rgb => 3usize,
        png::ColorType::Rgba => 4usize,
        png::ColorType::Indexed => 1usize,
    };

    let mut out = Vec::with_capacity(pixels);
    match info.bit_depth {
        png::BitDepth::Eight => {
            if raw.len() < pixels * channels {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "PNG frame buffer smaller than expected 8-bit dimensions",
                ));
            }
            for px in raw[..pixels * channels].chunks_exact(channels) {
                out.push(channels_to_luminance_f64(
                    px[0] as f64 / 255.0,
                    px.get(1).map(|&v| v as f64 / 255.0),
                    px.get(2).map(|&v| v as f64 / 255.0),
                    channels,
                ));
            }
        }
        png::BitDepth::Sixteen => {
            let stride = channels * 2;
            if raw.len() < pixels * stride {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "PNG frame buffer smaller than expected 16-bit dimensions",
                ));
            }
            for px in raw[..pixels * stride].chunks_exact(stride) {
                let c0 = u16::from_be_bytes([px[0], px[1]]) as f64 / 65535.0;
                let c1 = if channels >= 2 {
                    Some(u16::from_be_bytes([px[2], px[3]]) as f64 / 65535.0)
                } else {
                    None
                };
                let c2 = if channels >= 3 {
                    Some(u16::from_be_bytes([px[4], px[5]]) as f64 / 65535.0)
                } else {
                    None
                };
                out.push(channels_to_luminance_f64(c0, c1, c2, channels));
            }
        }
        other => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Unsupported PNG bit depth: {other:?}"),
            ));
        }
    }

    Ok((width, height, out))
}

fn read_tiff_normalized(path: &Path) -> io::Result<(usize, usize, Vec<f64>)> {
    let file = File::open(path)?;
    let mut decoder = tiff::decoder::Decoder::new(BufReader::new(file))
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("TIFF open error: {e}")))?;

    let (w, h) = decoder
        .dimensions()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("TIFF dimensions error: {e}")))?;
    let width = w as usize;
    let height = h as usize;
    let pixels = width * height;
    if pixels == 0 {
        return Ok((width, height, Vec::new()));
    }

    let decoded = decoder
        .read_image()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("TIFF decode error: {e}")))?;

    let extract_channels = |samples: &[f64]| -> io::Result<Vec<f64>> {
        if !samples.len().is_multiple_of(pixels) || samples.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "TIFF sample count is not a multiple of width * height",
            ));
        }
        let channels = samples.len() / pixels;
        let mut out = Vec::with_capacity(pixels);
        for px in samples.chunks_exact(channels) {
            out.push(channels_to_luminance_f64(
                px[0],
                px.get(1).copied(),
                px.get(2).copied(),
                channels,
            ));
        }
        Ok(out)
    };

    let out = match decoded {
        DecodingResult::U8(buf) => {
            let scaled: Vec<f64> = buf.into_iter().map(|v| v as f64 / 255.0).collect();
            extract_channels(&scaled)?
        }
        DecodingResult::U16(buf) => {
            let scaled: Vec<f64> = buf.into_iter().map(|v| v as f64 / 65535.0).collect();
            extract_channels(&scaled)?
        }
        DecodingResult::U32(buf) => {
            let scaled: Vec<f64> = buf
                .into_iter()
                .map(|v| v as f64 / (u32::MAX as f64))
                .collect();
            extract_channels(&scaled)?
        }
        DecodingResult::F32(buf) => {
            let vals: Vec<f64> = buf.into_iter().map(|v| v as f64).collect();
            normalize_float_samples(&extract_channels(&vals)?)
        }
        DecodingResult::F64(buf) => normalize_float_samples(&extract_channels(&buf)?),
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Unsupported TIFF sample format (expected U8, U16, U32, F32, or F64)",
            ));
        }
    };

    Ok((width, height, out))
}

#[inline]
fn channels_to_luminance_f64(c0: f64, c1: Option<f64>, c2: Option<f64>, channels: usize) -> f64 {
    if channels >= 3 {
        let g = c1.unwrap_or(c0);
        let b = c2.unwrap_or(c0);
        (0.2126 * c0 + 0.7152 * g + 0.0722 * b).clamp(0.0, 1.0)
    } else {
        c0.clamp(0.0, 1.0)
    }
}

fn normalize_float_samples(values: &[f64]) -> Vec<f64> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for &v in values {
        if v.is_finite() {
            lo = lo.min(v);
            hi = hi.max(v);
        }
    }
    if !lo.is_finite() || !hi.is_finite() {
        return vec![0.0; values.len()];
    }
    if lo >= 0.0 && hi <= 1.0 {
        return values.iter().map(|&v| v.clamp(0.0, 1.0)).collect();
    }
    let span = (hi - lo).max(1e-12);
    values
        .iter()
        .map(|&v| ((v - lo) / span).clamp(0.0, 1.0))
        .collect()
}

/// Write a scalar 2D grid (`values.len() == width * height`) to an 8-bit or 16-bit grayscale
/// `.png`, `.tif`, or `.tiff` heightmap.
///
/// When `range` is `None`, `(min_val, max_val)` is computed automatically from `values`.
pub fn write_heightmap(
    path: &Path,
    width: usize,
    height: usize,
    values: &[f64],
    range: Option<(f64, f64)>,
    depth: HeightmapBitDepth,
) -> io::Result<()> {
    if values.len() != width * height {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Heightmap value count ({}) does not match {}x{}",
                values.len(),
                width,
                height
            ),
        ));
    }
    let container = detect_container(path)?;
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }

    let (min_v, max_v) = range.unwrap_or_else(|| {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for &v in values {
            if v.is_finite() {
                lo = lo.min(v);
                hi = hi.max(v);
            }
        }
        if !lo.is_finite() {
            (0.0, 1.0)
        } else {
            (lo, hi)
        }
    });
    let span = (max_v - min_v).abs();

    let norm = |v: f64| -> f64 {
        if span <= 1e-15 {
            0.0
        } else {
            ((v - min_v) / span).clamp(0.0, 1.0)
        }
    };

    let file = File::create(path)?;
    let mut writer = BufWriter::new(file);

    match (container, depth) {
        (ImageContainer::Png, HeightmapBitDepth::Bit8) => {
            let pixels: Vec<u8> = values
                .iter()
                .map(|&v| (norm(v) * 255.0).round() as u8)
                .collect();
            let mut encoder = png::Encoder::new(&mut writer, width as u32, height as u32);
            encoder.set_color(png::ColorType::Grayscale);
            encoder.set_depth(png::BitDepth::Eight);
            let mut png_writer = encoder
                .write_header()
                .map_err(|e| io::Error::other(format!("PNG header write error: {e}")))?;
            png_writer
                .write_image_data(&pixels)
                .map_err(|e| io::Error::other(format!("PNG data write error: {e}")))?;
        }
        (ImageContainer::Png, HeightmapBitDepth::Bit16) => {
            let mut bytes = Vec::with_capacity(values.len() * 2);
            for &v in values {
                let q = (norm(v) * 65535.0).round() as u16;
                bytes.extend_from_slice(&q.to_be_bytes());
            }
            let mut encoder = png::Encoder::new(&mut writer, width as u32, height as u32);
            encoder.set_color(png::ColorType::Grayscale);
            encoder.set_depth(png::BitDepth::Sixteen);
            let mut png_writer = encoder
                .write_header()
                .map_err(|e| io::Error::other(format!("PNG header write error: {e}")))?;
            png_writer
                .write_image_data(&bytes)
                .map_err(|e| io::Error::other(format!("PNG data write error: {e}")))?;
        }
        (ImageContainer::Tiff, HeightmapBitDepth::Bit8) => {
            let pixels: Vec<u8> = values
                .iter()
                .map(|&v| (norm(v) * 255.0).round() as u8)
                .collect();
            let mut tiff = TiffEncoder::new(&mut writer)
                .map_err(|e| io::Error::other(format!("TIFF encoder init error: {e}")))?;
            tiff.write_image::<colortype::Gray8>(width as u32, height as u32, &pixels)
                .map_err(|e| io::Error::other(format!("TIFF write error: {e}")))?;
        }
        (ImageContainer::Tiff, HeightmapBitDepth::Bit16) => {
            let pixels: Vec<u16> = values
                .iter()
                .map(|&v| (norm(v) * 65535.0).round() as u16)
                .collect();
            let mut tiff = TiffEncoder::new(&mut writer)
                .map_err(|e| io::Error::other(format!("TIFF encoder init error: {e}")))?;
            tiff.write_image::<colortype::Gray16>(width as u32, height as u32, &pixels)
                .map_err(|e| io::Error::other(format!("TIFF write error: {e}")))?;
        }
    }

    Ok(())
}
