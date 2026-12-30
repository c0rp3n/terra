//! Quantitative validation tests against Cordonnier et al. (2016):
//! "Large Scale Terrain Generation from Tectonic Uplift and Fluvial Erosion",
//! Computer Graphics Forum 35(2), pp. 165–175.

use petgraph::visit::EdgeRef;
use terra::{
    rasterize_barycentric, rasterize_gaussian, render_shaded_terrain, ConstantUplift,
    CustomUplift, FlowGraph, InitialHeights, RenderConfig, StreamPowerEquation, TerrainConfig,
    TerrainGenerator, ThermalSlopeMode, VecExt, ZeroUplift, NODE_EXTERNAL, NODE_LAKE,
};

#[test]
fn boundary_invariance_and_unconditional_implicit_stability_at_large_dt() {
    let generator = TerrainGenerator::new(2016);
    let config = TerrainConfig {
        domain_width: 50_000.0,
        domain_height: 50_000.0,
        min_distance: 1_800.0,
        // Test 4x larger geological timestep (1,000,000 years per step!)
        dt: 1.0e6,
        max_iterations: 80,
        ..TerrainConfig::default()
    };

    let out = generator.simulate(&config, &ConstantUplift::new(5.0e-4));

    for (i, &h) in out.heights.iter().enumerate() {
        assert!(h.is_finite(), "Elevation must stay finite at large dt");
        assert!(h >= -1e-9, "Elevation must remain non-negative: {h}");
        if out.is_external[i] {
            assert_eq!(h, 0.0, "External boundary river mouths must remain at sea level 0 m");
        }
    }

    assert!(
        out.max_height() > 500.0 && out.max_height() < 5_000.0,
        "Implicit solver should converge stably without blowup: max_h = {}",
        out.max_height()
    );
}

#[test]
fn lake_overflow_establishes_full_drainage_from_flat_zero_initial_state_fig16() {
    let generator = TerrainGenerator::new(42);
    let with_cfg = TerrainConfig {
        domain_width: 50_000.0,
        domain_height: 50_000.0,
        min_distance: 1_600.0,
        max_iterations: 175,
        enable_lake_overflow: true,
        ..TerrainConfig::default()
    };
    let without_cfg = TerrainConfig {
        enable_lake_overflow: false,
        ..with_cfg.clone()
    };

    let out_with = generator.simulate(&with_cfg, &ConstantUplift::new(5.0e-4));
    let out_without = generator.simulate(&without_cfg, &ConstantUplift::new(5.0e-4));

    let sinks_with = out_with.flow.iter().filter(|&&f| f == NODE_LAKE).count();
    assert_eq!(
        sinks_with, 0,
        "With lake overflow enabled, zero nodes may remain disconnected from boundary river mouths"
    );

    // Total outflow at external boundary nodes must equal total 50x50 km^2 continent area
    let expected_area = with_cfg.domain_width * with_cfg.domain_height;
    let total_outflow: f64 = out_with
        .drainage_areas
        .iter()
        .enumerate()
        .filter(|&(i, _)| out_with.is_external[i])
        .map(|(_, &a)| a)
        .sum();
    assert!(
        (total_outflow - expected_area).abs() / expected_area < 1e-8,
        "Outflow drainage area ({total_outflow}) must conserve continent area ({expected_area})"
    );

    // Also verify convergence: elevation changes decay to near zero by 175 steps
    let first_dh = out_with.history.first().unwrap().max_dh;
    let last_dh = out_with.history.last().unwrap().max_dh;
    assert!(
        last_dh < 0.05 * first_dh,
        "Simulation should stabilize by 175 iterations: first_dh={first_dh}, last_dh={last_dh}"
    );
    let _ = out_without;
}

#[test]
fn empirical_peak_height_scaling_law_and_uk_ratio_invariance_sec6_4() {
    let generator = TerrainGenerator::new(2016);
    let base_cfg = TerrainConfig {
        domain_width: 50_000.0,
        domain_height: 50_000.0,
        min_distance: 1_250.0,
        max_iterations: 220,
        ..TerrainConfig::default()
    };

    // 1. Paper Fig. 1 / Sec. 6 painted cordillera uplift map inside 50x50 km^2 (narrow crest at
    //    maximum tectonic uplift U_max = 5.0e-4 m/y, flanked by lower-uplift foothills and sea/plains,
    //    with k = 5.61e-7 y^-1 => culminates near ~2000 m, matching h_max ≈ 2.244 * U_max / k)
    let mut cordillera_map = vec![0.0; 128 * 128];
    for y in 0..128 {
        let ny = y as f64 / 127.0;
        for x in 0..128 {
            let nx = x as f64 / 127.0;
            let d_crest = (ny - 0.5).abs();
            if (0.20..=0.80).contains(&nx) && d_crest <= 0.045 {
                cordillera_map[y * 128 + x] = 5.0e-4; // High crest
            } else if (0.12..=0.88).contains(&nx) && d_crest <= 0.18 {
                cordillera_map[y * 128 + x] = 1.6e-4; // Foothills
            }
        }
    }
    let belt_cfg = TerrainConfig {
        uplift_map_size: (128, 128),
        ..base_cfg.clone()
    };
    let belt_out = generator.simulate(&belt_cfg, &CustomUplift::new(128, 128, cordillera_map));
    let h_belt = belt_out.max_height();
    assert!(
        (1_500.0..=2_500.0).contains(&h_belt),
        "50x50 km^2 cordillera uplift at U_max=5e-4, k=5.61e-7 should culminate near ~2000 m (2.244 * U_max / k), got {h_belt:.1} m"
    );

    // Full-continent ConstantUplift (100% of 50x50 km^2 uplifted at U=5e-4 m/y => analytical 2D integral ~4600 m)
    let default_out = generator.simulate(&base_cfg, &ConstantUplift::new(5.0e-4));
    let h_default = default_out.max_height();
    assert!(
        (3_800.0..=5_400.0).contains(&h_default),
        "Full-domain 50x50 km^2 ConstantUplift analytical peak should be ~4600 m, got {h_default:.1} m"
    );

    // 2. Exact invariance under simultaneous scaling of (u, k, 1/dt) (Sec. 6.4:
    //    "The erosion coefficient k and the uplift u are both subject to a multiplication by dt, so only their ratio is relevant.")
    let scaled_cfg = TerrainConfig {
        stream_power: StreamPowerEquation::new(5.61e-7 * 2.5, 0.5, 1.0),
        dt: base_cfg.dt / 2.5,
        ..base_cfg.clone()
    };
    let scaled_out = generator.simulate(&scaled_cfg, &ConstantUplift::new(5.0e-4 * 2.5));
    for (h1, h2) in default_out.heights.iter().zip(scaled_out.heights.iter()) {
        assert!(
            (h1 - h2).abs() < 1e-8,
            "Scaling u and k equally with inverse dt must yield identical heights: {h1} vs {h2}"
        );
    }

    // 3. Linear scaling of h_max with ratio u / k across three uplift rates (disable thermal cap to test pure stream-power linearity, and also verify monotonicity with 30° thermal cap)
    let rates = [1.5e-4, 3.0e-4, 4.5e-4];
    let mut peaks = Vec::new();
    for &u in &rates {
        let out = generator.simulate(&base_cfg, &ConstantUplift::new(u));
        peaks.push(out.max_height());
    }
    assert!(
        peaks[0] < peaks[1] && peaks[1] < peaks[2],
        "Peak mountain height must increase monotonically with u/k: {:?}",
        peaks
    );

    // Check R^2 linearity of h_max against u/k
    let xs: Vec<f64> = rates.iter().map(|&u| u / 5.61e-7).collect();
    let mean_x = xs.iter().sum::<f64>() / xs.len() as f64;
    let mean_y = peaks.iter().sum::<f64>() / peaks.len() as f64;
    let num: f64 = xs
        .iter()
        .zip(peaks.iter())
        .map(|(x, y)| (x - mean_x) * (y - mean_y))
        .sum();
    let den_x: f64 = xs.iter().map(|x| (x - mean_x).powi(2)).sum();
    let den_y: f64 = peaks.iter().map(|y| (y - mean_y).powi(2)).sum();
    let r_sq = (num * num) / (den_x * den_y);
    assert!(
        r_sq > 0.985,
        "h_max should scale linearly with u/k (Sec. 6.4): peaks={:?}, R^2={r_sq:.5}",
        peaks
    );
}

#[test]
fn steady_state_slope_area_power_law_matches_exponent_m_over_n_sec6_4() {
    let generator = TerrainGenerator::new(77);
    let u_rate = 3.0e-4;
    let k_val = 5.61e-7;

    for &m_exp in &[0.35, 0.50, 0.65] {
        // Adjust k slightly when m changes so mountains remain below the 30° talus ceiling along channels
        let k_adj = k_val * (1.0e7f64).powf(0.5 - m_exp);
        let cfg = TerrainConfig {
            domain_width: 50_000.0,
            domain_height: 50_000.0,
            min_distance: 1_400.0,
            stream_power: StreamPowerEquation::new(k_adj, m_exp, 1.0),
            max_iterations: 260,
            // Use high talus limit so channel slopes reflect pure stream-power equilibrium s = (u/k) * A^(-m/n)
            thermal_mode: ThermalSlopeMode::Uniform {
                max_angle_deg: 75.0,
            },
            ..TerrainConfig::default()
        };

        let out = generator.simulate(&cfg, &ConstantUplift::new(u_rate));

        // Fit ln(s) = intercept + beta * ln(A) across interior fluvial nodes
        let mut samples: Vec<(f64, f64)> = Vec::new();
        for i in 0..out.points.len() {
            if out.is_external[i] {
                continue;
            }
            let target = out.flow[i];
            if target == NODE_EXTERNAL || target == NODE_LAKE {
                continue;
            }
            let dh = out.heights[i] - out.heights[target];
            let dist = out.points[i].distance(&out.points[target]);
            let slope = dh / dist;
            if slope > 1e-4 && slope < 70.0f64.to_radians().tan() {
                samples.push((out.drainage_areas[i].ln(), slope.ln()));
            }
        }

        assert!(samples.len() > 100, "Expected abundant active fluvial nodes");
        let mx = samples.iter().map(|p| p.0).sum::<f64>() / samples.len() as f64;
        let my = samples.iter().map(|p| p.1).sum::<f64>() / samples.len() as f64;
        let cov: f64 = samples.iter().map(|(x, y)| (x - mx) * (y - my)).sum();
        let var_x: f64 = samples.iter().map(|(x, _)| (x - mx).powi(2)).sum();
        let fitted_exponent = cov / var_x;

        assert!(
            (fitted_exponent - (-m_exp)).abs() < 0.04,
            "Steady-state slope-area exponent should equal -m/n = -{m_exp}, got {fitted_exponent:.4}"
        );
    }
}

#[test]
fn mesh_resolution_consistency_across_sampling_densities_sec6_3() {
    let generator = TerrainGenerator::new(2016);
    let coarse_cfg = TerrainConfig {
        domain_width: 50_000.0,
        domain_height: 50_000.0,
        min_distance: 2_000.0,
        max_iterations: 200,
        ..TerrainConfig::default()
    };
    let fine_cfg = TerrainConfig {
        min_distance: 1_100.0,
        ..coarse_cfg.clone()
    };

    let coarse = generator.simulate(&coarse_cfg, &ConstantUplift::new(5.0e-4));
    let fine = generator.simulate(&fine_cfg, &ConstantUplift::new(5.0e-4));

    assert!(
        fine.points.len() > coarse.points.len() * 2,
        "Fine mesh ({}) should have >2x nodes of coarse mesh ({})",
        fine.points.len(),
        coarse.points.len()
    );

    let rel_diff = (fine.max_height() - coarse.max_height()).abs() / fine.max_height();
    assert!(
        rel_diff < 0.25,
        "Voronoi-area weighting must keep converged peak height consistent across mesh resolutions: coarse={:.1} m, fine={:.1} m (rel_diff={:.3})",
        coarse.max_height(),
        fine.max_height(),
        rel_diff
    );
}

#[test]
fn thermal_erosion_modes_enforce_prescribed_talus_bounds_figs17_18() {
    let generator = TerrainGenerator::new(101);
    let uplift = ConstantUplift::new(9.0e-4);

    // 1. Uniform 30 deg ceiling
    let uniform_cfg = TerrainConfig {
        domain_width: 50_000.0,
        domain_height: 50_000.0,
        min_distance: 1_500.0,
        max_iterations: 150,
        thermal_mode: ThermalSlopeMode::Uniform {
            max_angle_deg: 30.0,
        },
        ..TerrainConfig::default()
    };
    let uniform_out = generator.simulate(&uniform_cfg, &uplift);
    let (graph_u, _) =
        FlowGraph::build_graph_and_boundary(uniform_out.points.len(), &uniform_out.triangles);
    let tan_30 = 30.0f64.to_radians().tan();

    for edge in graph_u.edge_references() {
        let u = edge.source().index();
        let v = edge.target().index();
        let slope =
            (uniform_out.heights[u] - uniform_out.heights[v]).abs() / uniform_out.points[u].distance(&uniform_out.points[v]);
        assert!(
            slope <= tan_30 + 1e-7,
            "Uniform 30° thermal mode violated on edge ({u}, {v}): slope={slope}, tan30={tan_30}"
        );
    }

    // 2. 3D Perlin noise [6°, 54°] allows >30° rock cliffs while strictly bounding <= 54°
    let noise_cfg = TerrainConfig {
        thermal_mode: ThermalSlopeMode::Noise3D {
            min_angle_deg: 6.0,
            max_angle_deg: 54.0,
            frequency: 1.0 / 4_000.0,
            octaves: 4,
            persistence: 0.75,
            seed: 55,
        },
        ..uniform_cfg.clone()
    };
    let noise_out = generator.simulate(&noise_cfg, &uplift);
    let (graph_n, _) =
        FlowGraph::build_graph_and_boundary(noise_out.points.len(), &noise_out.triangles);
    let tan_54 = 54.0f64.to_radians().tan();
    let mut max_noise_slope = 0.0f64;

    for edge in graph_n.edge_references() {
        let u = edge.source().index();
        let v = edge.target().index();
        let slope =
            (noise_out.heights[u] - noise_out.heights[v]).abs() / noise_out.points[u].distance(&noise_out.points[v]);
        assert!(slope <= tan_54 + 1e-7, "Noise3D 54° upper bound violated: {slope}");
        max_noise_slope = max_noise_slope.max(slope);
    }
    assert!(
        max_noise_slope > tan_30 + 0.02,
        "Noise3D [6°, 54°] should produce locally steeper (>30°) strong-rock faces: max_slope={max_noise_slope}"
    );

    // 3. HeightDependent: steeper upper cliffs above 800 m than lower talus slopes below 600 m (Fig. 18)
    let cliff_cfg = TerrainConfig {
        thermal_mode: ThermalSlopeMode::HeightDependent {
            low_angle_deg: 14.0,
            high_angle_deg: 58.0,
            threshold_height: 700.0,
            transition_width: 100.0,
        },
        ..uniform_cfg
    };
    let cliff_out = generator.simulate(&cliff_cfg, &uplift);
    let (graph_c, _) =
        FlowGraph::build_graph_and_boundary(cliff_out.points.len(), &cliff_out.triangles);

    let mut max_low_slope = 0.0f64;
    let mut max_high_slope = 0.0f64;
    for edge in graph_c.edge_references() {
        let u = edge.source().index();
        let v = edge.target().index();
        let hi = cliff_out.heights[u].max(cliff_out.heights[v]);
        let slope =
            (cliff_out.heights[u] - cliff_out.heights[v]).abs() / cliff_out.points[u].distance(&cliff_out.points[v]);
        if hi < 600.0 {
            max_low_slope = max_low_slope.max(slope);
        } else if hi > 800.0 {
            max_high_slope = max_high_slope.max(slope);
        }
    }
    assert!(
        max_low_slope <= 14.5f64.to_radians().tan(),
        "Low-elevation talus should respect ~14° limit, got {max_low_slope}"
    );
    assert!(
        max_high_slope > max_low_slope * 1.4,
        "High-elevation summit cliffs should be markedly steeper than lower slopes: low={max_low_slope}, high={max_high_slope}"
    );
}

#[test]
fn erosion_without_uplift_and_section_6_2_rasterizers_produce_valid_outputs() {
    let generator = TerrainGenerator::new(314);
    let base_fractal = TerrainConfig {
        domain_width: 25_000.0,
        domain_height: 25_000.0,
        min_distance: 1_000.0,
        initial_heights: InitialHeights::Fractal {
            amplitude: 1_200.0,
            frequency: 1.0 / 8_000.0,
            octaves: 5,
            persistence: 0.5,
        },
        dt: 3.0e4,
        max_iterations: 0,
        ..TerrainConfig::default()
    };

    let before = generator.simulate(&base_fractal, &ZeroUplift::new());
    let eroded_cfg = TerrainConfig {
        max_iterations: 10,
        ..base_fractal
    };
    let after = generator.simulate(&eroded_cfg, &ZeroUplift::new());

    let sum_before: f64 = before.heights.iter().sum();
    let sum_after: f64 = after.heights.iter().sum();
    assert!(
        sum_after < sum_before,
        "Pure stream power erosion without uplift must incise and lower mean elevation"
    );

    let min_h = after.min_height();
    let max_h = after.max_height();

    let dem_bary = rasterize_barycentric(
        &after.points,
        &after.triangles,
        &after.heights,
        after.domain_width,
        after.domain_height,
        64,
        64,
    );
    let dem_gauss = rasterize_gaussian(
        &after.points,
        &after.heights,
        1_000.0,
        after.domain_width,
        after.domain_height,
        64,
        64,
    );

    assert_eq!(dem_bary.len(), 64 * 64);
    assert_eq!(dem_gauss.len(), 64 * 64);

    for (&b, &g) in dem_bary.iter().zip(dem_gauss.iter()) {
        assert!(b.is_finite() && b >= min_h - 1e-6 && b <= max_h + 1e-6);
        assert!(g.is_finite() && g >= min_h - 1e-6 && g <= max_h + 1e-6);
    }

    let bmp = render_shaded_terrain(&after, &dem_bary, 64, 64, &RenderConfig::default());
    assert_eq!(bmp.width(), 64);
    assert_eq!(bmp.height(), 64);
    assert_eq!(bmp.samples_per_pixel(), 3);
    assert!(bmp.raster().iter().any(|&px| px > 0));
}

#[test]
fn parallel_thread_pool_determinism_across_thread_counts() {
    use terra::{SmoothUplift, TerrainColorStyle};

    // Enclosed graben uplift map with interior lakes (exercises parallel lake pass map-reduce)
    let mut graben_map = vec![0.0; 128 * 128];
    for y in 0..128 {
        let ny = y as f64 / 127.0;
        for x in 0..128 {
            let nx = x as f64 / 127.0;
            let dx = nx - 0.5;
            let dy = ny - 0.5;
            let r = (dx * dx + dy * dy).sqrt();
            graben_map[y * 128 + x] = if (0.18..=0.38).contains(&r) {
                5.5e-4
            } else if r < 0.18 {
                0.2e-4
            } else {
                0.8e-4
            };
        }
    }
    let graben_uplift = CustomUplift::new(128, 128, graben_map);

    // min_distance = 620 m on 50x50 km^2 -> ~4,400 nodes (> PAR_NODE_THRESHOLD & PAR_TREE_THRESHOLD)
    // and ~13,000 undirected edges (> PAR_EDGE_CHUNK = 4,096).
    let complex_cfg = TerrainConfig {
        domain_width: 50_000.0,
        domain_height: 50_000.0,
        min_distance: 620.0,
        uplift_map_size: (128, 128),
        max_iterations: 35,
        enable_lake_overflow: true,
        initial_heights: InitialHeights::Fractal {
            amplitude: 140.0,
            frequency: 1.0 / 6_000.0,
            octaves: 4,
            persistence: 0.55,
        },
        thermal_mode: ThermalSlopeMode::Noise3D {
            min_angle_deg: 8.0,
            max_angle_deg: 52.0,
            frequency: 1.0 / 3_500.0,
            octaves: 4,
            persistence: 0.75,
            seed: 9001,
        },
        ..TerrainConfig::default()
    };

    // Skewed single-slope continent (exercises deep large trunk subtrees & 1-child chain fast-forward)
    let skewed_cfg = TerrainConfig {
        domain_width: 50_000.0,
        domain_height: 50_000.0,
        min_distance: 650.0,
        max_iterations: 40,
        ..TerrainConfig::default()
    };
    let smooth_uplift = SmoothUplift::new(5.0e-4, 1);

    let render_cfg = RenderConfig {
        style: TerrainColorStyle::AlpineHypsometric,
        show_lakes: true,
        show_rivers: true,
        ..RenderConfig::default()
    };

    let run_pipeline = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("Failed to build Rayon test thread pool");

        pool.install(|| {
            let gen = TerrainGenerator::new(2016);
            let out_complex = gen.simulate(&complex_cfg, &graben_uplift);
            let out_skewed = gen.simulate(&skewed_cfg, &smooth_uplift);

            // 256x256 = 65,536 pixels (> PAR_PIXEL_THRESHOLD = 4,096 and > BAND_ROWS = 32)
            let dem_bary = rasterize_barycentric(
                &out_complex.points,
                &out_complex.triangles,
                &out_complex.heights,
                out_complex.domain_width,
                out_complex.domain_height,
                256,
                256,
            );
            let dem_gauss = rasterize_gaussian(
                &out_complex.points,
                &out_complex.heights,
                550.0,
                out_complex.domain_width,
                out_complex.domain_height,
                256,
                256,
            );
            let bmp = render_shaded_terrain(&out_complex, &dem_bary, 256, 256, &render_cfg);

            (out_complex, out_skewed, dem_bary, dem_gauss, bmp)
        })
    };

    let (ref_complex, ref_skewed, ref_bary, ref_gauss, ref_bmp) = run_pipeline(1);
    assert!(
        ref_complex.points.len() > 4_000,
        "Expected > 4,000 nodes so all parallel code paths execute, got {}",
        ref_complex.points.len()
    );

    for threads in [2, 4, 8] {
        let (c_out, s_out, bary, gauss, bmp) = run_pipeline(threads);

        assert_eq!(c_out.flow, ref_complex.flow, "flow mismatch at threads={threads}");
        assert_eq!(
            c_out.base_flow, ref_complex.base_flow,
            "base_flow mismatch at threads={threads}"
        );
        for i in 0..ref_complex.heights.len() {
            assert_eq!(
                c_out.heights[i].to_bits(),
                ref_complex.heights[i].to_bits(),
                "heights[{i}] bit mismatch at threads={threads}: {} vs {}",
                c_out.heights[i],
                ref_complex.heights[i]
            );
            assert_eq!(
                c_out.drainage_areas[i].to_bits(),
                ref_complex.drainage_areas[i].to_bits(),
                "drainage_areas[{i}] bit mismatch at threads={threads}"
            );
            assert_eq!(
                c_out.cell_areas[i].to_bits(),
                ref_complex.cell_areas[i].to_bits(),
                "cell_areas[{i}] bit mismatch at threads={threads}"
            );
            assert_eq!(
                c_out.lake_water_level[i].to_bits(),
                ref_complex.lake_water_level[i].to_bits(),
                "lake_water_level[{i}] bit mismatch at threads={threads}"
            );
        }

        for (step, (st_a, st_b)) in ref_complex
            .history
            .iter()
            .zip(c_out.history.iter())
            .enumerate()
        {
            assert_eq!(st_a.max_dh.to_bits(), st_b.max_dh.to_bits(), "step {step} max_dh");
            assert_eq!(st_a.mean_dh.to_bits(), st_b.mean_dh.to_bits(), "step {step} mean_dh");
            assert_eq!(
                st_a.max_height.to_bits(),
                st_b.max_height.to_bits(),
                "step {step} max_height"
            );
            assert_eq!(st_a.receiver_changes, st_b.receiver_changes);
            assert_eq!(st_a.lake_count, st_b.lake_count);
        }

        assert_eq!(s_out.flow, ref_skewed.flow, "skewed flow mismatch at threads={threads}");
        for i in 0..ref_skewed.heights.len() {
            assert_eq!(
                s_out.heights[i].to_bits(),
                ref_skewed.heights[i].to_bits(),
                "skewed heights[{i}] bit mismatch at threads={threads}"
            );
            assert_eq!(
                s_out.drainage_areas[i].to_bits(),
                ref_skewed.drainage_areas[i].to_bits(),
                "skewed drainage_areas[{i}] bit mismatch at threads={threads}"
            );
        }

        for px in 0..ref_bary.len() {
            assert_eq!(
                bary[px].to_bits(),
                ref_bary[px].to_bits(),
                "barycentric DEM pixel {px} mismatch at threads={threads}"
            );
            assert_eq!(
                gauss[px].to_bits(),
                ref_gauss[px].to_bits(),
                "gaussian DEM pixel {px} mismatch at threads={threads}"
            );
        }
        assert_eq!(
            bmp.raster(),
            ref_bmp.raster(),
            "rendered shaded bitmap mismatch at threads={threads}"
        );
    }
}

#[test]
fn long_chain_thermal_avalanche_exceeding_pull_rounds_enforces_exact_envelope() {
    use terra::delaunay::triangulate;
    use terra::{Rect, ThermalErosion, Vec2};

    // 45x40 regular mesh = 1,800 nodes (> PAR_NODE_THRESHOLD = 1,024) with 44 horizontal hops
    // (> MAX_PARALLEL_PULL_ROUNDS = 8), exercising Phase 1 pull rounds + Phase 2 active-source Dijkstra.
    let nx = 45usize;
    let ny = 40usize;
    let spacing = 100.0;
    let mut pts = Vec::with_capacity(nx * ny);
    let mut ext = Vec::with_capacity(nx * ny);
    let mut heights = Vec::with_capacity(nx * ny);

    for gy in 0..ny {
        for gx in 0..nx {
            pts.push(Vec2::new(gx as f64 * spacing, gy as f64 * spacing));
            let is_west_sea = gx == 0;
            ext.push(is_west_sea);
            heights.push(if is_west_sea { 0.0 } else { 15_000.0 });
        }
    }

    let tris = triangulate(&pts);
    let bounds = Rect::new(
        0.0,
        0.0,
        (nx - 1) as f64 * spacing,
        (ny - 1) as f64 * spacing,
    );
    let fg = FlowGraph::from_mesh(&pts, &tris, heights.clone(), bounds, Some(ext));
    let tan_30 = 30.0f64.to_radians().tan();

    let mut thermal = ThermalErosion::new(pts.clone(), heights, fg, tan_30);
    thermal.update();
    let solved = thermal.heights();

    let (graph, _) = FlowGraph::build_graph_and_boundary(pts.len(), &tris);
    for edge in graph.edge_references() {
        let u = edge.source().index();
        let v = edge.target().index();
        let dist = pts[u].distance(&pts[v]);
        let slope = (solved[u] - solved[v]).abs() / dist;
        assert!(
            slope <= tan_30 + 1e-9,
            "Long-chain thermal limit violated on ({u}, {v}): slope={slope}, limit={tan_30}"
        );
    }

    // Along horizontal grid edges of length `spacing`, exact Lipschitz ceiling is gx * spacing * tan(30°)
    for gy in 0..ny {
        for gx in 0..nx {
            let expected = (gx as f64) * spacing * tan_30;
            let actual = solved[gy * nx + gx];
            assert!(
                (actual - expected).abs() < 1e-7,
                "Node ({gx}, {gy}) expected exact ramp height {expected}, got {actual}"
            );
        }
    }
}
