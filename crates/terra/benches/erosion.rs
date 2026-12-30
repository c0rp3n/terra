//! Criterion benchmarks for the Cordonnier et al. (2016) fluvial/thermal erosion solver
//! (reproducing Table 1 sample scales: ~10k, ~40k, ~90k, ~160k nodes) and DEM rasterisation.

use criterion::{black_box, criterion_group, criterion_main, BenchmarkId, Criterion};
use terra::delaunay::triangulate;
use terra::poisson_disc_sampler::PoissonDiscSampler;
use terra::{
    rasterize_barycentric, rasterize_gaussian, render_shaded_terrain, ConstantUplift, ElaSchedule,
    FluvialErosion, FlowGraph, FlowRouting, GlacialConfig, GlacialSimulator, IceFlowModel,
    NoiseUplift, Rect, RenderConfig, StreamPowerEquation, TerrainConfig, TerrainGenerator,
    ThermalSlopeMode, Uplift, sample_uplift_normalized,
};

const DOMAIN_SIZE: f64 = 50_000.0;

fn build_warmed_solver(
    min_distance: f64,
    thermal_mode: ThermalSlopeMode,
    warmup_steps: usize,
) -> (usize, FluvialErosion) {
    let mut sampler = PoissonDiscSampler::with_seed(2016);
    let sampled = sampler.sample_domain(DOMAIN_SIZE, DOMAIN_SIZE, min_distance, 30, true);
    let points = sampled.points;
    let n = points.len();
    let triangles = triangulate(&points);
    let bounds = Rect::new(0.0, 0.0, DOMAIN_SIZE, DOMAIN_SIZE);

    let heights = vec![0.0; n];
    let mut flow_graph = FlowGraph::from_mesh(
        &points,
        &triangles,
        heights.clone(),
        bounds,
        Some(sampled.is_external),
    );
    flow_graph.routing = FlowRouting::SteepestDescent;
    flow_graph.enable_lake_overflow = true;

    let uplift = NoiseUplift::new(5.0e-4, 2016, 0.012);
    let uplift_map = uplift.generate(512, 512);
    let uplift_rates: Vec<f64> = points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            if flow_graph.is_external[i] {
                0.0
            } else {
                sample_uplift_normalized(&uplift_map, 512, 512, p[0], p[1], DOMAIN_SIZE, DOMAIN_SIZE)
            }
        })
        .collect();

    let mut solver = FluvialErosion::with_uplift_and_thermal(
        points,
        heights,
        flow_graph,
        StreamPowerEquation::default(),
        thermal_mode,
        uplift_rates,
        2.5e5,
    );

    for _ in 0..warmup_steps {
        solver.step();
    }

    (n, solver)
}

fn bench_cordonnier_table1_single_step(c: &mut Criterion) {
    let mut group = c.benchmark_group("cordonnier_table1_single_step");

    // Spacing calibrated on 50x50 km^2 to match Cordonnier et al. (2016) Table 1 sample counts:
    // ~10,000, ~40,000, ~90,000, and ~160,000 nodes.
    let cases = [
        ("10k_uniform30", 398.5, ThermalSlopeMode::default(), 40usize),
        ("40k_uniform30", 197.8, ThermalSlopeMode::default(), 30usize),
        (
            "40k_noise3d",
            197.8,
            ThermalSlopeMode::Noise3D {
                min_angle_deg: 6.0,
                max_angle_deg: 54.0,
                frequency: 1.0 / 3_500.0,
                octaves: 4,
                persistence: 0.75,
                seed: 9001,
            },
            25usize,
        ),
        ("90k_uniform30", 131.5, ThermalSlopeMode::default(), 20usize),
        ("160k_uniform30", 98.4, ThermalSlopeMode::default(), 15usize),
    ];

    for (label, min_dist, thermal, samples) in cases {
        group.sample_size(samples);
        let (actual_n, mut solver) = build_warmed_solver(min_dist, thermal, 25);
        let id = BenchmarkId::new(label, format!("{actual_n}_nodes"));
        group.bench_function(id, |b| {
            b.iter(|| black_box(solver.step()));
        });
    }

    group.finish();
}

fn bench_full_simulation_10k(c: &mut Criterion) {
    let mut group = c.benchmark_group("cordonnier_full_simulation");
    group.sample_size(10);

    let generator = TerrainGenerator::new(2016);
    let cfg = TerrainConfig {
        domain_width: DOMAIN_SIZE,
        domain_height: DOMAIN_SIZE,
        min_distance: 398.5,
        max_iterations: 100,
        ..TerrainConfig::default()
    };
    let uplift = ConstantUplift::new(5.0e-4);

    group.bench_function("simulate_10k_100_steps", |b| {
        b.iter(|| black_box(generator.simulate(&cfg, &uplift)));
    });

    group.finish();
}

fn bench_dem_rasterisation_and_rendering(c: &mut Criterion) {
    let mut group = c.benchmark_group("dem_raster_and_render");
    group.sample_size(25);

    let generator = TerrainGenerator::new(2016);
    let cfg = TerrainConfig {
        domain_width: DOMAIN_SIZE,
        domain_height: DOMAIN_SIZE,
        min_distance: 380.0,
        max_iterations: 80,
        ..TerrainConfig::default()
    };
    let out = generator.simulate(&cfg, &NoiseUplift::new(5.0e-4, 2016, 0.01));
    let sigma = cfg.min_distance * 0.85;
    let render_cfg = RenderConfig::default();

    for res in [512usize, 1024usize] {
        group.bench_with_input(
            BenchmarkId::new("rasterize_barycentric", format!("{res}x{res}")),
            &res,
            |b, &r| {
                b.iter(|| {
                    black_box(rasterize_barycentric(
                        &out.points,
                        &out.triangles,
                        &out.heights,
                        out.domain_width,
                        out.domain_height,
                        r,
                        r,
                    ))
                });
            },
        );

        group.bench_with_input(
            BenchmarkId::new("rasterize_gaussian", format!("{res}x{res}")),
            &res,
            |b, &r| {
                b.iter(|| {
                    black_box(rasterize_gaussian(
                        &out.points,
                        &out.heights,
                        sigma,
                        out.domain_width,
                        out.domain_height,
                        r,
                        r,
                    ))
                });
            },
        );

        let dem = rasterize_barycentric(
            &out.points,
            &out.triangles,
            &out.heights,
            out.domain_width,
            out.domain_height,
            res,
            res,
        );
        group.bench_with_input(
            BenchmarkId::new("render_shaded_terrain", format!("{res}x{res}")),
            &res,
            |b, &r| {
                b.iter(|| black_box(render_shaded_terrain(&out, &dem, r, r, &render_cfg)));
            },
        );
    }

    group.finish();
}

fn bench_cordonnier_2023_glacial_step(c: &mut Criterion) {
    let mut group = c.benchmark_group("cordonnier_2023_glacial_step");
    group.sample_size(15);

    for &(grid_n, model, label) in &[
        (128usize, IceFlowModel::ShallowIce, "128x128_sia"),
        (128usize, IceFlowModel::Blatter, "128x128_blatter3d"),
        (256usize, IceFlowModel::ShallowIce, "256x256_sia"),
        (256usize, IceFlowModel::Blatter, "256x256_blatter3d"),
    ] {
        let mut bedrock = vec![0.0; grid_n * grid_n];
        for iy in 0..grid_n {
            let uy = iy as f64 / ((grid_n - 1) as f64);
            for ix in 0..grid_n {
                let ux = ix as f64 / ((grid_n - 1) as f64);
                let valley = (ux - 0.5).abs();
                bedrock[iy * grid_n + ix] = 400.0 + 1_900.0 * uy + 950.0 * valley;
            }
        }
        let cfg = GlacialConfig {
            nx: grid_n,
            ny: grid_n,
            dx: 100.0,
            ice_model: model,
            ela: ElaSchedule::Constant { ela: 1_450.0 },
            blatter_max_iters: 18,
            ..GlacialConfig::default()
        };
        let mut sim = GlacialSimulator::new(cfg, bedrock);
        // Warm up glacier accumulation & warm-started Blatter velocity state
        for _ in 0..8 {
            sim.step();
        }
        group.bench_function(label, |b| {
            b.iter(|| black_box(sim.step()));
        });
    }

    group.finish();
}

criterion_group!(
    erosion_benches,
    bench_cordonnier_table1_single_step,
    bench_full_simulation_10k,
    bench_dem_rasterisation_and_rendering,
    bench_cordonnier_2023_glacial_step
);
criterion_main!(erosion_benches);
