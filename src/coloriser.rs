use crate::Bitmap;

pub fn raster(
    x: usize,
    y: usize,
    min: f64,
    max: f64,
    data: &[f64],
    colors: &[(u8, u8, u8)],
) -> Bitmap {
    let diff = max - min;
    let mut raster = vec![0u8; data.len() * 3];
    
    for (i, &h) in data.iter().enumerate() {
        let ci = (((h - min) / diff) * 255.0) as usize;
        let ci = ci.clamp(0, 255);
        
        let color = colors[ci];
        let idx = i * 3;
        raster[idx] = color.0;
        raster[idx + 1] = color.1;
        raster[idx + 2] = color.2;
    }
    
    Bitmap::new(x, y, 8, 3, raster)
}
