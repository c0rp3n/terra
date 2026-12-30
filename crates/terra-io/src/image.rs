use std::fs::{self, File};
use std::io::{self, BufWriter, Cursor};
use std::path::Path;
use terra_types::Bitmap;

pub fn load_image(filepath: &str) -> Bitmap {
    let data = std::fs::read(filepath).unwrap();
    let cursor = Cursor::new(&data);

    if filepath.ends_with(".png") {
        let decoder = png::Decoder::new(cursor);
        let mut reader = decoder.read_info().unwrap();
        let mut buf = vec![0; reader.output_buffer_size()];
        let info = reader.next_frame(&mut buf).unwrap();
        let w = info.width as usize;
        let h = info.height as usize;
        let spp = match info.color_type {
            png::ColorType::Grayscale => 1,
            png::ColorType::GrayscaleAlpha => 2,
            png::ColorType::Rgb => 3,
            png::ColorType::Rgba => 4,
            png::ColorType::Indexed => 1,
        } as usize;
        let bpp = info.bit_depth as usize;

        Bitmap::new(w, h, bpp, spp, buf[..info.buffer_size()].to_vec())
    } else {
        panic!("Unsupported image format: {}", filepath);
    }
}

pub fn try_write_image(path: &Path, bitmap: &Bitmap) -> io::Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }

    let w = bitmap.width() as u32;
    let h = bitmap.height() as u32;
    let spp = bitmap.samples_per_pixel() as u8;

    let color = match spp {
        1 => png::ColorType::Grayscale,
        3 => png::ColorType::Rgb,
        4 => png::ColorType::Rgba,
        other => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("Unsupported PNG sample count: {other}"),
            ));
        }
    };

    let file = File::create(path)?;
    let mut encoder = png::Encoder::new(BufWriter::new(file), w, h);
    encoder.set_color(color);

    let mut writer = encoder
        .write_header()
        .map_err(|e| io::Error::other(format!("PNG header error: {e}")))?;
    writer
        .write_image_data(bitmap.raster())
        .map_err(|e| io::Error::other(format!("PNG write error: {e}")))
}

pub fn write_image(filepath: &str, bitmap: &Bitmap) {
    try_write_image(Path::new(filepath), bitmap).unwrap();
}
