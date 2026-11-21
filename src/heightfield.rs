use crate::types::Bitmap;

pub fn raster(
    x: usize,
    y: usize,
    min: f32,
    max: f32,
    data: &[f32],
) -> Bitmap {
    let diff = max - min;
    let mut raster = vec![0u8; data.len()];
    
    for (i, &h) in data.iter().enumerate() {
        let ci = (((h - min) / diff) * 255.0) as u8;
        raster[i] = ci;
    }
    
    Bitmap::new(x, y, 8, 1, raster)
}
