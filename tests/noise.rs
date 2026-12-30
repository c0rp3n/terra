use terra::noise::{ErosiveNoise, Noise, SdNoise};

#[test]
fn perlin_2d_and_3d_bounds_and_determinism() {
    let n1 = SdNoise::new(42);
    let n2 = SdNoise::new(42);
    let n3 = SdNoise::new(99);

    let mut differs_across_seeds = false;
    for iy in -10..=10 {
        for ix in -10..=10 {
            let x = ix as f64 * 0.37;
            let y = iy as f64 * 0.41;
            let z = (ix - iy) as f64 * 0.29;

            let v2_a = n1.get(x, y);
            let v2_b = n2.get(x, y);
            let v2_c = n3.get(x, y);
            assert_eq!(v2_a, v2_b, "Same seed must be bit-identical");
            assert!((-1.0..=1.0).contains(&v2_a), "2D noise out of range: {v2_a}");
            if (v2_a - v2_c).abs() > 1e-6 {
                differs_across_seeds = true;
            }

            let v3_a = n1.get3d(x, y, z);
            let v3_b = n2.get3d(x, y, z);
            assert_eq!(v3_a, v3_b);
            assert!((-1.0..=1.0).contains(&v3_a), "3D noise out of range: {v3_a}");
        }
    }
    assert!(differs_across_seeds, "Distinct seeds should produce distinct fields");
}

#[test]
fn perlin_2d_and_3d_are_smooth_across_integer_boundaries() {
    let noise = SdNoise::new(1337);
    let eps = 1e-4;

    // Cross integer lattice lines where broken integer-truncation noise used to jump discontinuously
    for k in 0..20 {
        let x = k as f64 + 1.0 - 0.5 * eps;
        let y = 3.37;
        let z = 2.0 - 0.5 * eps;

        let diff_2d = (noise.get(x + eps, y) - noise.get(x, y)).abs();
        assert!(
            diff_2d < 5e-3,
            "2D Perlin must be continuous across integer grid line x={}: diff={}",
            k + 1,
            diff_2d
        );

        let diff_3d = (noise.get3d(x + eps, y, z + eps) - noise.get3d(x, y, z)).abs();
        assert!(
            diff_3d < 5e-3,
            "3D Perlin must be continuous across integer grid line: diff={}",
            diff_3d
        );
    }
}

#[test]
fn perlin_2d_analytical_derivative_matches_finite_differences() {
    let noise = SdNoise::new(2026);
    let h = 1e-6;

    for &(x, y) in &[(0.25, 0.75), (2.41, -1.83), (-4.12, 3.67), (10.5, 7.2)] {
        let (_val, dx, dy) = noise.get_with_derivative(x, y);
        let fd_x = (noise.get(x + h, y) - noise.get(x - h, y)) / (2.0 * h);
        let fd_y = (noise.get(x, y + h) - noise.get(x, y - h)) / (2.0 * h);

        assert!(
            (dx - fd_x).abs() < 1e-4,
            "Analytical dx ({dx}) != finite diff ({fd_x}) at ({x}, {y})"
        );
        assert!(
            (dy - fd_y).abs() < 1e-4,
            "Analytical dy ({dy}) != finite diff ({fd_y}) at ({x}, {y})"
        );
    }
}

#[test]
fn fbm_and_erosive_noise_stay_bounded_and_nontrivial() {
    let sd = SdNoise::new(77);
    let erosive = ErosiveNoise::new(77);
    let wrapper = Noise::new(77);

    let mut min_v = f64::INFINITY;
    let mut max_v = f64::NEG_INFINITY;

    for y in 0..16 {
        for x in 0..16 {
            let fx = x as f64 * 0.19;
            let fy = y as f64 * 0.23;

            let f2 = sd.fbm2d(fx, fy, 5, 2.0, 0.5);
            let f3 = sd.fbm3d(fx, fy, 0.7, 5, 2.0, 0.65);
            let er = erosive.get(fx, fy);
            let wr = wrapper.erosive(fx, fy);

            assert!((-1.0..=1.0).contains(&f2));
            assert!((-1.0..=1.0).contains(&f3));
            assert!((-1.0..=1.0).contains(&er));
            assert_eq!(er, wr);

            min_v = min_v.min(f2);
            max_v = max_v.max(f2);
        }
    }

    assert!(max_v - min_v > 0.2, "fBm field should vary significantly");
}
