//! Reproduces the experimental figures and geomorphological benchmarks from:
//! Guillaume Cordonnier et al., "Large Scale Terrain Generation from Tectonic Uplift
//! and Fluvial Erosion", Computer Graphics Forum (Proc. EUROGRAPHICS 2016), 35(2), pp. 165–175.

use terra::io::{write_image, write_obj};
use terra::{
    delaunay::triangulate,
    poisson_disc_sampler::PoissonDiscSampler,
    rasterize_barycentric, rasterize_gaussian, render_shaded_terrain,
    ConstantUplift, CustomUplift, DiscUplift, FlowGraph, InitialHeights, PiecewiseUplift,
    RenderConfig, SmoothUplift, StreamPowerEquation, TerrainColorStyle, TerrainConfig,
    TerrainGenerator, TerrainOutput, ThermalSlopeMode, ZeroUplift, NODE_LAKE,
};

const OUT_DIR: &str = "output/cordonnier_2016";
const RASTER_SIZE: usize = 512;

fn save_render_and_obj(
    stem: &str,
    output: &TerrainOutput,
    render_cfg: &RenderConfig,
    write_mesh: bool,
) {
    let dem = rasterize_barycentric(
        &output.points,
        &output.triangles,
        &output.heights,
        output.domain_width,
        output.domain_height,
        RASTER_SIZE,
        RASTER_SIZE,
    );
    let bmp = render_shaded_terrain(output, &dem, RASTER_SIZE, RASTER_SIZE, render_cfg);
    let png_path = format!("{OUT_DIR}/{stem}.png");
    write_image(&png_path, &bmp);

    if write_mesh {
        let obj_path = format!("{OUT_DIR}/{stem}.obj");
        write_obj(&obj_path, &output.points, &output.heights, &output.triangles);
    }
}

fn build_snapshot_output(
    config: &TerrainConfig,
    points: &[terra::Vec2],
    triangles: &[terra::Triangle],
    solver: &terra::FluvialErosion,
) -> TerrainOutput {
    let mut fg = FlowGraph::from_mesh(
        points,
        triangles,
        solver.heights().to_vec(),
        terra::Rect::new(0.0, 0.0, config.domain_width, config.domain_height),
        Some(solver.flow_graph().is_external.clone()),
    );
    fg.enable_lake_overflow = config.enable_lake_overflow;
    fg.update();

    TerrainOutput {
        domain_width: config.domain_width,
        domain_height: config.domain_height,
        points: points.to_vec(),
        triangles: triangles.to_vec(),
        heights: solver.heights().to_vec(),
        drainage_areas: fg.drainage_areas,
        cell_areas: fg.cell_areas,
        lake_water_level: fg.lake_water_level,
        flow: fg.flow,
        base_flow: fg.base_flow,
        is_external: fg.is_external,
        history: Vec::new(),
    }
}

/// Build a painted ridge/fault uplift map reminiscent of Paper Figs. 1, 11, and 12.
fn ridge_fault_uplift(width: usize, height: usize, max_rate: f64) -> CustomUplift {
    let mut map = vec![0.0; width * height];
    for y in 0..height {
        let ny = y as f64 / (height - 1) as f64;
        for x in 0..width {
            let nx = x as f64 / (width - 1) as f64;
            // Curved main cordillera ridge + secondary spur
            let ridge_y = 0.52 + 0.14 * (nx * std::f64::consts::PI * 1.4).sin();
            let d_main = (ny - ridge_y).abs();
            let main_band = if d_main < 0.18 {
                max_rate
            } else if d_main < 0.34 {
                0.55 * max_rate
            } else {
                0.20 * max_rate
            };
            map[y * width + x] = main_band;
        }
    }
    CustomUplift::new(width, height, map)
}

/// Build a plateau heightmap with a meandering pre-carved river channel (Paper Fig. 15).
fn canyon_plateau_heightmap(width: usize, height: usize) -> Vec<f64> {
    let mut map = vec![0.0; width * height];
    for y in 0..height {
        let ny = y as f64 / (height - 1) as f64;
        for x in 0..width {
            let nx = x as f64 / (width - 1) as f64;
            // Gently tilting plateau from 950 m down to 250 m
            let plateau = 250.0 + 700.0 * (0.65 * ny + 0.35 * (1.0 - nx));
            // Meandering central river stroke
            let river_x = 0.50 + 0.18 * (ny * std::f64::consts::PI * 2.2).sin();
            let dist = (nx - river_x).abs();
            let carve = (-((dist / 0.035).powi(2))).exp();
            let river_bed = 35.0 + 120.0 * ny;
            map[y * width + x] = plateau * (1.0 - carve) + river_bed * carve;
        }
    }
    map
}

fn main() {
    std::fs::create_dir_all(OUT_DIR).unwrap();
    println!("=== Cordonnier et al. (2016) Validation & Reproduction Suite ===");

    let generator = TerrainGenerator::new(2016);
    let base_cfg = TerrainConfig {
        domain_width: 50_000.0,
        domain_height: 50_000.0,
        min_distance: 380.0,
        max_iterations: 200,
        ..TerrainConfig::default()
    };

    // -------------------------------------------------------------------------
    // 1. Figure 12 & Figure 11 (Sec. 6.2 & 6.3): Convergence (1, 10, 50, 300 steps)
    //    and Barycentric vs. Gaussian Kernel Elevation Interpolation
    // -------------------------------------------------------------------------
    println!("\n[1/5] Running Fig. 11 & Fig. 12 convergence (1, 10, 50, 300 steps)...");
    let fig12_cfg = TerrainConfig {
        max_iterations: 300,
        ..base_cfg.clone()
    };
    let fault_uplift = ridge_fault_uplift(512, 512, 5.0e-4);

    // Pre-build identical deterministic sample mesh to snapshot inside observer
    let mut snap_sampler = PoissonDiscSampler::with_seed(generator.seed() as u64);
    let snap_domain = snap_sampler.sample_domain(
        fig12_cfg.domain_width,
        fig12_cfg.domain_height,
        fig12_cfg.min_distance,
        fig12_cfg.poisson_attempts,
        true,
    );
    let snap_tris = triangulate(&snap_domain.points);

    let snapshot_render_cfg = RenderConfig {
        max_elevation_override: Some(2100.0),
        ..RenderConfig::default()
    };

    let final_fig12 = generator.simulate_with_observer(&fig12_cfg, &fault_uplift, |iter, solver, stats| {
        if matches!(iter, 1 | 10 | 50 | 300) {
            println!(
                "  iter {:>3}: max_h = {:>7.1} m, max_dh = {:>6.2} m, lakes = {:>3}, topology_changes = {:>4}",
                iter, stats.max_height, stats.max_dh, stats.lake_count, stats.receiver_changes
            );
            let snap = build_snapshot_output(&fig12_cfg, &snap_domain.points, &snap_tris, solver);
            let stem = format!("fig12_iter_{iter:03}");
            save_render_and_obj(&stem, &snap, &snapshot_render_cfg, iter == 300);
        }
    });

    // Fig. 11 / Sec. 6.2 comparison: Barycentric mesh DEM vs. Normalized Gaussian kernel DEM
    save_render_and_obj(
        "fig11_barycentric_cartographic",
        &final_fig12,
        &RenderConfig::default(),
        true,
    );
    let alpine_cfg = RenderConfig {
        style: TerrainColorStyle::AlpineHypsometric,
        ..RenderConfig::default()
    };
    save_render_and_obj("fig11_barycentric_alpine", &final_fig12, &alpine_cfg, false);

    let gaussian_dem = rasterize_gaussian(
        &final_fig12.points,
        &final_fig12.heights,
        fig12_cfg.min_distance * 0.85,
        final_fig12.domain_width,
        final_fig12.domain_height,
        RASTER_SIZE,
        RASTER_SIZE,
    );
    let gaussian_bmp = render_shaded_terrain(
        &final_fig12,
        &gaussian_dem,
        RASTER_SIZE,
        RASTER_SIZE,
        &alpine_cfg,
    );
    write_image(&format!("{OUT_DIR}/fig11_gaussian_alpine.png"), &gaussian_bmp);

    // -------------------------------------------------------------------------
    // 2. Figure 13 (Sec. 6.4): Influence of Uplift Distribution & Gradient
    // -------------------------------------------------------------------------
    println!("\n[2/5] Running Fig. 13 uplift patterns (Constant, Disc, Smooth, Piecewise)...");
    let constant_out = generator.simulate(&base_cfg, &ConstantUplift::new(5.0e-4));
    println!(
        "  Constant uplift : h_max = {:.1} m (paper empirical rule 2.244 * u / k = {:.1} m)",
        constant_out.max_height(),
        2.244 * (5.0e-4 / 5.61e-7)
    );
    save_render_and_obj("fig13_constant", &constant_out, &RenderConfig::default(), true);

    let disc_out = generator.simulate(
        &base_cfg,
        &DiscUplift::uniform_disc(5.0e-4, 256.0, 256.0, 185.0, 0.4e-4),
    );
    println!("  Disc uplift     : h_max = {:.1} m", disc_out.max_height());
    save_render_and_obj("fig13_disc", &disc_out, &RenderConfig::default(), true);

    let smooth_out = generator.simulate(&base_cfg, &SmoothUplift::new(5.0e-4, 1));
    println!("  Smooth uplift   : h_max = {:.1} m", smooth_out.max_height());
    save_render_and_obj("fig13_smooth", &smooth_out, &RenderConfig::default(), true);

    let piecewise_out = generator.simulate(&base_cfg, &PiecewiseUplift::new(5.0e-4, 1, 5));
    println!("  Piecewise uplift: h_max = {:.1} m", piecewise_out.max_height());
    save_render_and_obj(
        "fig13_piecewise",
        &piecewise_out,
        &RenderConfig::default(),
        true,
    );

    // -------------------------------------------------------------------------
    // 3. Figure 14 & Figure 15 (Sec. 6.4): Stream Power Erosion Without Uplift
    // -------------------------------------------------------------------------
    println!("\n[3/5] Running Fig. 14 (fractal terrain + erosion without uplift) & Fig. 15 (canyon)...");
    let fig14_before_cfg = TerrainConfig {
        initial_heights: InitialHeights::Fractal {
            amplitude: 1600.0,
            frequency: 1.0 / 14_000.0,
            octaves: 6,
            persistence: 0.55,
        },
        max_iterations: 0,
        pin_boundary_to_zero: false,
        ..base_cfg.clone()
    };
    let fractal_before = generator.simulate(&fig14_before_cfg, &ZeroUplift::new());
    let no_river_render = RenderConfig {
        style: TerrainColorStyle::AlpineHypsometric,
        show_rivers: false,
        show_lakes: false,
        max_elevation_override: Some(1500.0),
        ..RenderConfig::default()
    };
    save_render_and_obj("fig14_fractal_before", &fractal_before, &no_river_render, false);

    // Small time steps & few iterations as specified in Paper Sec. 6.4 ("Stream power erosion without the uplift")
    let fig14_eroded_cfg = TerrainConfig {
        dt: 3.5e4,
        max_iterations: 12,
        ..fig14_before_cfg
    };
    let fractal_eroded = generator.simulate(&fig14_eroded_cfg, &ZeroUplift::new());
    let fractal_hydro_render = RenderConfig {
        style: TerrainColorStyle::AlpineHypsometric,
        max_elevation_override: Some(1500.0),
        river_area_cell_multiple: 10.0,
        ..RenderConfig::default()
    };
    save_render_and_obj(
        "fig14_fractal_eroded",
        &fractal_eroded,
        &fractal_hydro_render,
        true,
    );

    // Fig. 15: Carved canyon plateau with stratified height-dependent cliff/talus slopes
    let canyon_map = canyon_plateau_heightmap(512, 512);
    let fig15_cfg = TerrainConfig {
        initial_heights: InitialHeights::Heightmap {
            width: 512,
            height: 512,
            values: canyon_map,
        },
        stream_power: StreamPowerEquation::new(8.0e-7, 0.5, 1.0),
        dt: 4.5e4,
        max_iterations: 28,
        pin_boundary_to_zero: false,
        thermal_mode: ThermalSlopeMode::Stratified {
            talus_angle_deg: 22.0,
            cliff_angle_deg: 68.0,
            band_height: 150.0,
            cliff_fraction: 0.45,
        },
        ..base_cfg.clone()
    };
    let canyon_out = generator.simulate(&fig15_cfg, &ZeroUplift::new());
    let canyon_render = RenderConfig {
        river_area_cell_multiple: 85.0,
        show_sea_border: false,
        ..RenderConfig::default()
    };
    save_render_and_obj("fig15_canyon_stratified", &canyon_out, &canyon_render, true);

    // -------------------------------------------------------------------------
    // 4. Figure 16 (Sec. 6.4): Without vs. With Lake Overflow (175 iterations)
    // -------------------------------------------------------------------------
    println!("\n[4/5] Running Fig. 16 comparison (without vs. with lake overflow at 175 steps)...");
    // Two parallel mountain belts enclosing an interior basin over rough crust (Paper Fig. 16)
    let mut basin_fault_map = vec![0.0; 512 * 512];
    for y in 0..512 {
        let ny = y as f64 / 511.0;
        for x in 0..512 {
            let nx = x as f64 / 511.0;
            let ring_dx = (nx - 0.5).abs();
            let ring_dy = (ny - 0.5).abs();
            let r = (ring_dx * ring_dx + ring_dy * ring_dy).sqrt();
            let belt = if (0.20..=0.38).contains(&r) {
                5.0e-4
            } else if r < 0.20 {
                0.0 // Enclosed intermontane graben basin
            } else {
                0.6e-4
            };
            basin_fault_map[y * 512 + x] = belt;
        }
    }
    let fig16_uplift = CustomUplift::new(512, 512, basin_fault_map);
    let fig16_with_cfg = TerrainConfig {
        max_iterations: 175,
        enable_lake_overflow: true,
        initial_heights: InitialHeights::Fractal {
            amplitude: 120.0,
            frequency: 1.0 / 6_000.0,
            octaves: 4,
            persistence: 0.5,
        },
        ..base_cfg.clone()
    };
    let fig16_without_cfg = TerrainConfig {
        enable_lake_overflow: false,
        ..fig16_with_cfg.clone()
    };

    let without_lakes = generator.simulate(&fig16_without_cfg, &fig16_uplift);
    let with_lakes = generator.simulate(&fig16_with_cfg, &fig16_uplift);

    let unrouted_without = without_lakes
        .flow
        .iter()
        .filter(|&&f| f == NODE_LAKE)
        .count();
    let unrouted_with = with_lakes.flow.iter().filter(|&&f| f == NODE_LAKE).count();
    println!(
        "  After 175 iterations: unrouted interior lake sinks = {} (without overflow) vs {} (with overflow)",
        unrouted_without, unrouted_with
    );
    save_render_and_obj(
        "fig16_without_lake_overflow",
        &without_lakes,
        &RenderConfig::default(),
        false,
    );
    save_render_and_obj(
        "fig16_with_lake_overflow",
        &with_lakes,
        &RenderConfig::default(),
        false,
    );

    // -------------------------------------------------------------------------
    // 5. Figure 17 & Figure 18 (Sec. 6.4): Thermal Talus Angle Modulation
    // -------------------------------------------------------------------------
    println!("\n[5/5] Running Fig. 17 (3D Perlin rock strength 6°..54°) & Fig. 18 (summit cliffs)...");
    // High uplift highlights valley wall regularity vs 3D-noise rock heterogeneity (Sec. 6.4)
    let high_uplift = ConstantUplift::new(7.5e-4);
    let fig17_uniform_cfg = TerrainConfig {
        thermal_mode: ThermalSlopeMode::Uniform {
            max_angle_deg: 30.0,
        },
        ..base_cfg.clone()
    };
    let fig17_noise_cfg = TerrainConfig {
        thermal_mode: ThermalSlopeMode::Noise3D {
            min_angle_deg: 6.0,
            max_angle_deg: 54.0,
            frequency: 1.0 / 3_500.0,
            octaves: 4,
            persistence: 0.75,
            seed: 9001,
        },
        ..base_cfg.clone()
    };
    let fig17_uniform = generator.simulate(&fig17_uniform_cfg, &high_uplift);
    let fig17_noise = generator.simulate(&fig17_noise_cfg, &high_uplift);
    save_render_and_obj(
        "fig17_uniform_30deg",
        &fig17_uniform,
        &RenderConfig::default(),
        false,
    );
    save_render_and_obj(
        "fig17_noise3d_6_to_54deg",
        &fig17_noise,
        &RenderConfig::default(),
        true,
    );

    let fig18_cfg = TerrainConfig {
        thermal_mode: ThermalSlopeMode::HeightDependent {
            low_angle_deg: 18.0,
            high_angle_deg: 62.0,
            threshold_height: 1100.0,
            transition_width: 250.0,
        },
        ..base_cfg
    };
    let fig18_cliffs = generator.simulate(&fig18_cfg, &high_uplift);
    save_render_and_obj(
        "fig18_summit_cliffs",
        &fig18_cliffs,
        &alpine_cfg,
        true,
    );

    println!("\nAll paper validation renders and 3D OBJ meshes written to `{OUT_DIR}/`.");
}
