use std::io::Write;
use terra::TerrainGenerator;
use terra::ConstantUplift;
use terra::coloriser::raster;
use terra::io::write_image;

fn main() {
    let width = 512;
    let height = 512;

    let generator = TerrainGenerator::new(42);
    let uplift = ConstantUplift::new(1.0);

    let (points, _triangles, heights) = generator.generate_with_uplift(
        width,
        height,
        5.0,
        0.005,
        100,
        Box::new(uplift),
    );

    println!("Generated {} points", points.len());

    // Find height range
    let min_h = heights.iter().cloned().fold(f64::INFINITY, f64::min);
    let max_h = heights.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    println!("Height range: {:.2} to {:.2}", min_h, max_h);

    // Create color palette (256 entries)
    let mut colors = Vec::with_capacity(256);
    for i in 0..=255 {
        let t = i as f64 / 255.0;
        if t < 0.5 {
            // Low: green to yellow
            let u = t * 2.0;
            colors.push((
                (u * 128.0) as u8,
                128,
                ((1.0 - u) * 128.0) as u8,
            ));
        } else {
            // High: yellow to white
            let u = (t - 0.5) * 2.0;
            colors.push((
                128,
                (128.0 + u * 127.0) as u8,
                (128.0 + u * 127.0) as u8,
            ));
        }
    }

    // Write heights as text file for inspection
    let mut f = std::fs::File::create("uplift_constant_heights.txt").unwrap();
    for (i, h) in heights.iter().enumerate() {
        writeln!(f, "{} {}", i, h).unwrap();
    }
    println!("Wrote uplift_constant_heights.txt");
}
