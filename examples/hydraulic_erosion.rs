use terra::poisson_disc_sampler::PoissonDiscSampler;
use terra::delaunay::delaunay_triangulate;
use terra::noise::SdNoise;
use terra::erosion::{HydraulicGraph, HydraulicConfig};
use terra::io::write_obj;
use terra::Vec2;

fn main() {
    let width = 512;
    let height = 512;
    let radius = 2.0;
    
    // Sample points
    let mut sampler = PoissonDiscSampler::new(100);
    let (points, hash_grid) = sampler.sample(width as u32, height as u32, radius);
    
    let node_count = points.len();
    
    // Triangulate
    let triangles = delaunay_triangulate(&points);
    
    // Generate heights with noise
    let noise = SdNoise::new(1337);
    let mut heights = Vec::with_capacity(node_count);
    for p in &points {
        let h = noise.get(p.x * 0.01, p.y * 0.01) * 20.0;
        heights.push(h);
    }
    
    // Write initial terrain
    write_obj("fbm_terrain.obj", &points, &heights, &triangles);
    println!("Wrote fbm_terrain.obj");
    
    // Apply hydraulic erosion
    let config = HydraulicConfig {
        seed: 1337,
        max_droplet_lifetime: 500,
        initial_speed: 0.1,
        erosion_radius: 1.0,
        sediment_capacity_factor: 0.01,
        erode_speed: 0.1,
        deposit_speed: 0.1,
        inertia: 0.5,
        gravity: 9.8,
        evaporate_speed: 0.0,
    };
    
    let mut erosion = HydraulicGraph::new(
        points,
        hash_grid,
        triangles,
        heights,
        config,
    );
    
    let bounds = terra::Rect {
        x0: 0.0,
        y0: 0.0,
        x1: width as f32,
        y1: height as f32,
    };
    
    erosion.erode(100000, bounds);
    
    // Write eroded terrain
    let final_heights = erosion.heights();
    let final_points = erosion.points();
    write_obj("he_terrain.obj", final_points, final_heights, &erosion.triangles());
    println!("Wrote he_terrain.obj");
}
