use std::io::Write;
use terra::TerrainGenerator;
use terra::NoiseUplift;

fn main() {
    let width = 512;
    let height = 512;

    let generator = TerrainGenerator::new(42);
    let uplift = NoiseUplift::new(1.0, 123, 0.01);

    let (points, _triangles, heights) = generator.generate_with_uplift(
        width,
        height,
        5.0,
        0.005,
        100,
        Box::new(uplift),
    );

    println!("Generated {} points", points.len());
    let min_h = heights.iter().cloned().fold(f64::INFINITY, f64::min);
    let max_h = heights.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    println!("Height range: {:.2} to {:.2}", min_h, max_h);

    let mut f = std::fs::File::create("uplift_noise_heights.txt").unwrap();
    for (i, h) in heights.iter().enumerate() {
        writeln!(f, "{} {}", i, h).unwrap();
    }
    println!("Wrote uplift_noise_heights.txt");
}
