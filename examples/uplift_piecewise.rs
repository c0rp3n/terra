use std::io::Write;
use terra::TerrainGenerator;
use terra::PiecewiseUplift;

fn main() {
    let width = 512;
    let height = 512;

    let generator = TerrainGenerator::new(42);
    // Piecewise banded uplift along x-axis with 5 bands
    let uplift = PiecewiseUplift::new(1.0, 0, 5); // axis 0 = x, 5 bands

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

    let mut f = std::fs::File::create("uplift_piecewise_heights.txt").unwrap();
    for (i, h) in heights.iter().enumerate() {
        writeln!(f, "{} {}", i, h).unwrap();
    }
    println!("Wrote uplift_piecewise_heights.txt");
}
