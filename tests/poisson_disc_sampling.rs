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

#[test]
fn poisson_disc_seeded_determinism() {
    let mut s1 = PoissonDiscSampler::with_seed(12345);
    let mut s2 = PoissonDiscSampler::with_seed(12345);
    let d1 = s1.sample_domain(500.0, 500.0, 25.0, 30, true);
    let d2 = s2.sample_domain(500.0, 500.0, 25.0, 30, true);

    assert_eq!(d1.points, d2.points);
    assert_eq!(d1.is_external, d2.is_external);
}

#[test]
fn poisson_disc_boundary_sampling_covers_corners_and_perimeter() {
    let w = 1000.0;
    let h = 800.0;
    let min_dist = 50.0;
    let mut sampler = PoissonDiscSampler::with_seed(99);
    let domain = sampler.sample_domain(w, h, min_dist, 30, true);

    assert_eq!(domain.points.len(), domain.is_external.len());
    let ext_count = domain.is_external.iter().filter(|&&b| b).count();
    let int_count = domain.points.len() - ext_count;
    assert!(ext_count >= 4, "Must have perimeter river-mouth nodes");
    assert!(int_count > 50, "Must populate interior domain");

    for (i, p) in domain.points.iter().enumerate() {
        if domain.is_external[i] {
            let on_border = (p[0] - 0.0).abs() < 1e-9
                || (p[0] - w).abs() < 1e-9
                || (p[1] - 0.0).abs() < 1e-9
                || (p[1] - h).abs() < 1e-9;
            assert!(on_border, "External point must lie on domain boundary: {:?}", p);
        } else {
            assert!(p[0] > 0.0 && p[0] < w && p[1] > 0.0 && p[1] < h);
            // Every interior point must respect min_distance from all other points (including border)
            for (j, q) in domain.points.iter().enumerate() {
                if i != j {
                    let dist = p.distance(q);
                    assert!(
                        dist >= min_dist - 1e-9,
                        "Interior point {i} too close to point {j}: dist={dist}"
                    );
                }
            }
        }
    }
}
