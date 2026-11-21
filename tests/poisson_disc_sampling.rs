use terra::poisson_disc_sampler::PoissonDiscSampler;
use terra::VecExt;

#[test]
fn poisson_disc_sample_basic() {
    let mut sampler = PoissonDiscSampler::new();
    let points = sampler.sample(100, 100, 5.0, 30);
    assert!(!points.is_empty());
    assert!(points.len() < 100 * 100);
}

#[test]
fn poisson_disc_sample_min_distance() {
    let mut sampler = PoissonDiscSampler::new();
    let points = sampler.sample(200, 200, 10.0, 30);
    for i in 0..points.len() {
        for j in (i + 1)..points.len() {
            let dist = points[i].distance(&points[j]);
            assert!(dist >= 9.99, "Points too close: {}", dist);
        }
    }
}

#[test]
fn poisson_disc_sample_all_in_bounds() {
    let width = 100;
    let height = 100;
    let mut sampler = PoissonDiscSampler::new();
    let points = sampler.sample(width, height, 5.0, 30);
    for p in &points {
        assert!(p[0] > 0.0 && p[0] < width as f64);
        assert!(p[1] > 0.0 && p[1] < height as f64);
    }
}
