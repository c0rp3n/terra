use criterion::{black_box, criterion_group, criterion_main, Criterion};
use terra::noise::{ErosiveNoise, SdNoise};
use terra::{ConstantUplift, TerrainConfig, TerrainGenerator};

fn benchmark_fbm_noise(c: &mut Criterion) {
    let noise = SdNoise::new(1337);
    c.bench_function("fbm_noise", |b| {
        b.iter(|| {
            let mut sum = 0.0f64;
            for y in 0..512 {
                for x in 0..512 {
                    sum += noise.get(x as f64 * 0.002, y as f64 * 0.002);
                }
            }
            sum
        })
    });
}

fn benchmark_billowy_noise(c: &mut Criterion) {
    let noise = SdNoise::new(1337);
    c.bench_function("billowy_noise", |b| {
        b.iter(|| {
            let mut sum = 0.0f64;
            for y in 0..512 {
                for x in 0..512 {
                    let n = noise.get(x as f64 * 0.002, y as f64 * 0.002);
                    sum += n.abs();
                }
            }
            sum
        })
    });
}

fn benchmark_ridged_noise(c: &mut Criterion) {
    let noise = SdNoise::new(1337);
    c.bench_function("ridged_noise", |b| {
        b.iter(|| {
            let mut sum = 0.0f64;
            for y in 0..512 {
                for x in 0..512 {
                    let n = noise.get(x as f64 * 0.002, y as f64 * 0.002);
                    sum += 1.0 - n.abs();
                }
            }
            sum
        })
    });
}

fn benchmark_erosive_noise(c: &mut Criterion) {
    let noise = ErosiveNoise::new(1337);
    c.bench_function("erosive_noise", |b| {
        b.iter(|| {
            let mut sum = 0.0f64;
            for y in 0..512 {
                for x in 0..512 {
                    sum += noise.get(x as f64 * 0.002, y as f64 * 0.002);
                }
            }
            sum
        })
    });
}

fn benchmark_cordonnier_erosion_10k(c: &mut Criterion) {
    let generator = TerrainGenerator::new(2016);
    let cfg = TerrainConfig {
        domain_width: 50_000.0,
        domain_height: 50_000.0,
        min_distance: 415.0,
        max_iterations: 50,
        ..TerrainConfig::default()
    };
    let uplift = ConstantUplift::new(5.0e-4);

    let mut group = c.benchmark_group("erosion_simulation");
    group.sample_size(10);
    group.bench_function("cordonnier_10k_50_steps", |b| {
        b.iter(|| black_box(generator.simulate(&cfg, &uplift)))
    });
    group.finish();
}

criterion_group!(
    name = noise_benchmarks;
    config = Criterion::default();
    targets = benchmark_fbm_noise, benchmark_billowy_noise, benchmark_ridged_noise, benchmark_erosive_noise, benchmark_cordonnier_erosion_10k
);
criterion_main!(noise_benchmarks);
