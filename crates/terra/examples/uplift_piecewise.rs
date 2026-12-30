use terra::io::{write_image, write_obj};
use terra::{
    rasterize_barycentric, render_shaded_terrain, PiecewiseUplift, RenderConfig, TerrainConfig,
    TerrainGenerator,
};

fn main() {
    std::fs::create_dir_all("output").unwrap();

    let generator = TerrainGenerator::new(42);
    let config = TerrainConfig::default();
    let uplift = PiecewiseUplift::new(5.0e-4, 1, 5);

    let output = generator.simulate(&config, &uplift);
    println!(
        "Piecewise uplift: {} nodes, {} triangles, height {:.1} m to {:.1} m",
        output.points.len(),
        output.triangles.len(),
        output.min_height(),
        output.max_height()
    );

    let dem = rasterize_barycentric(
        &output.points,
        &output.triangles,
        &output.heights,
        output.domain_width,
        output.domain_height,
        512,
        512,
    );
    let bitmap = render_shaded_terrain(&output, &dem, 512, 512, &RenderConfig::default());
    write_image("output/uplift_piecewise.png", &bitmap);
    write_obj(
        "output/uplift_piecewise.obj",
        &output.points,
        &output.heights,
        &output.triangles,
    );
    println!("Wrote output/uplift_piecewise.png and output/uplift_piecewise.obj");
}
