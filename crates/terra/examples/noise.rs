use terra::noise::SdNoise;
use terra::coloriser::raster;
use terra::io::write_image;

fn main() {
    let width = 512;
    let height = 512;
    
    let noise = SdNoise::new(2552);
    
    let mut data = Vec::with_capacity(width * height);
    for y in 0..height {
        for x in 0..width {
            let n = noise.get(x as f64 * 0.01, y as f64 * 0.01);
            data.push(n);
        }
    }
    
    // Simple grayscale colors
    let colors: Vec<(u8, u8, u8)> = (0..=255)
        .map(|i| {
            let v = i as u8;
            (v, v, v)
        })
        .collect();
    
    let bitmap = raster(width, height, -1.0, 1.0, &data, &colors);
    write_image("noise.png", &bitmap);
    println!("Wrote noise.png");
}
