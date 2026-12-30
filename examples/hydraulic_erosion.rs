use terra::noise::SdNoise;
use terra::erosion::hydraulic_grid::HydraulicConfig;

fn main() {
    let width = 512;
    let height = 512;
    
    // Generate heights with noise
    let noise = SdNoise::new(1337);
    let mut heights = Vec::with_capacity(width * height);
    for y in 0..height {
        for x in 0..width {
            let h = noise.get(x as f64 * 0.01, y as f64 * 0.01) * 20.0;
            heights.push(h);
        }
    }
    
    println!("Generated initial heightfield with noise");
    
    // Apply hydraulic erosion using grid-based approach
    let config = HydraulicConfig {
        seed: 1337,
        max_droplet_lifetime: 500,
        initial_speed: 0.1,
        initial_water_volume: 1.0,
        erosion_radius: 1.0,
        sediment_capacity_factor: 0.01,
        min_sediment_capacity: 0.0,
        erode_speed: 0.1,
        deposit_speed: 0.1,
        inertia: 0.5,
        gravity: 9.8,
        evaporate_speed: 0.0,
    };
    
    let mut erosion = terra::erosion::HydraulicGrid::new(
        width,
        height,
        heights,
        config,
    );
    
    let bounds = terra::Rect {
        x0: 0.0,
        y0: 0.0,
        x1: width as f64,
        y1: height as f64,
    };
    
    erosion.erode(100000, bounds);
    
    // Output final heights as heightfield image
    let final_heights = erosion.heights();
    let _raster = terra::heightfield::raster(width, height, 0.0, 20.0, final_heights);
    println!("Erosion complete. Final heightfield generated.");
}
