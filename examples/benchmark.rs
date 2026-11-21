use criterion::{criterion_group, criterion_main, Criterion};
use terra::noise::{ErosiveNoise, SdNoise};

fn benchmark_fbm_noise(c: &mut Criterion) {
    let noise = SdNoise::new(1337);
    c.bench_function("fbm_noise", |b| {
        b.iter(|| {
            let mut sum = 0.0f32;
            for y in 0..512 {
                for x in 0..512 {
                    sum += noise.get(x as f32 * 0.002, y as f32 * 0.002);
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
            let mut sum = 0.0f32;
            for y in 0..512 {
                for x in 0..512 {
                    let n = noise.get(x as f32 * 0.002, y as f32 * 0.002);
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
            let mut sum = 0.0f32;
            for y in 0..512 {
                for x in 0..512 {
                    let n = noise.get(x as f32 * 0.002, y as f32 * 0.002);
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
            let mut sum = 0.0f32;
            for y in 0..512 {
                for x in 0..512 {
                    sum += noise.get(x as f32 * 0.002, y as f32 * 0.002);
                }
            }
            sum
        })
    });
}

criterion_group!(
    name = noise_benchmarks;
    config = Criterion::default();
    targets = benchmark_fbm_noise, benchmark_billowy_noise, benchmark_ridged_noise, benchmark_erosive_noise
);
criterion_main!(noise_benchmarks);
