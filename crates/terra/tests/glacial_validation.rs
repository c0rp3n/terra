//! Quantitative validation tests against Cordonnier et al. (2023):
//! "Forming Terrains by Glacial Erosion", ACM Transactions on Graphics 42(4).

use terra::glacial::{
    AdiHillslopeWorkspace, BlatterSolver, ElaSchedule, GlacialConfig, GlacialSimulator,
    GlacierLattice, GridDrainage, IceFlowModel, SlidingMode,
};
use terra::{render_glacial_terrain, GlacialRenderConfig};

#[test]
fn blatter_3d_lattice_analytic_gradient_matches_finite_differences_and_lbfgs_converges() {
    // Small 7x6 grid with 5 vertical layers, deformed sloped bed, AND mixed thick/thin/zero ice
    // so both full 5-layer columns and collapsed thin-ice columns (h < N * dz_min = 25 m) are tested.
    let nx = 7usize;
    let ny = 6usize;
    let layers = 5usize;
    let levels = layers + 1;
    let cfg = GlacialConfig {
        nx,
        ny,
        dx: 100.0,
        vertical_layers: layers,
        dz_min: 5.0,
        sliding: SlidingMode::Uniform { c: 1_800.0 },
        ..GlacialConfig::default()
    };

    let mut bedrock = vec![0.0; nx * ny];
    let mut ice = vec![0.0; nx * ny];
    for iy in 0..ny {
        for ix in 0..nx {
            let idx = iy * nx + ix;
            bedrock[idx] = 1_200.0 + 95.0 * (iy as f64) + 25.0 * ((ix as f64) * 0.8).sin();
            // Center has thick ice (65 m > 25 m), margins have thin collapsed ice (8 m, 14 m < 25 m), outer ring has 0 m
            let dist_center = ((ix as f64 - 3.0).powi(2) + (iy as f64 - 2.5).powi(2)).sqrt();
            ice[idx] = if dist_center < 1.3 {
                65.0 - 15.0 * dist_center
            } else if dist_center < 2.4 {
                14.0 - 4.0 * (dist_center - 1.3)
            } else {
                0.0
            };
        }
    }

    let mut lattice = GlacierLattice::new(nx, ny, layers, cfg.dx, cfg.dz_min);
    lattice.update(&bedrock, &ice, |col, z| cfg.sliding.resistance_at(col, z));
    assert!(lattice.active_columns > 5);
    // Verify at least one collapsed thin column (0 < top_free_level < layers) exists
    assert!(
        lattice
            .top_free_level
            .iter()
            .any(|&m| m > 0 && (m as usize) < layers),
        "Test must exercise collapsed upper vertical edges (h < N * dz_min)"
    );

    // Non-trivial smooth 3D velocity field
    let mut u = vec![[0.0, 0.0]; nx * ny * levels];
    for col in 0..(nx * ny) {
        let m = lattice.top_free_level[col] as usize;
        if m == 0 {
            continue;
        }
        for k in 0..=m {
            let phase = (col as f64) * 0.37 + (k as f64) * 0.51;
            u[col * levels + k] = [-12.0 - 4.0 * (k as f64) + 3.0 * phase.sin(), -18.0 - 6.0 * (k as f64) + 2.5 * phase.cos()];
        }
    }
    lattice.project_velocity_constraints(&mut u);

    let mut solver = BlatterSolver::new(nx, ny, layers);
    let e0 = solver.evaluate_energy_and_gradient(&cfg, &lattice, &mut u);
    assert!(e0.is_finite());
    let analytic_grad = solver.gradient_3d().to_vec();

    // Directly compare analytic pull-based gradient against central finite differences across all free DOFs
    // (eps = 2e-4 balances O(eps^2) truncation against f64 cancellation on E ~ 10^10 J/yr)
    let eps = 2.0e-4;
    let mut max_rel_err = 0.0_f64;
    let mut checked = 0usize;
    for col in 0..(nx * ny) {
        let m = lattice.top_free_level[col] as usize;
        if m == 0 {
            for k in 0..levels {
                assert_eq!(analytic_grad[col * levels + k], [0.0, 0.0]);
            }
            continue;
        }
        // Slave collapsed levels k > m must have zero projected gradient
        for k in (m + 1)..levels {
            assert_eq!(analytic_grad[col * levels + k], [0.0, 0.0]);
        }
        for k in 0..=m {
            for comp in 0..2usize {
                let mut u_plus = u.clone();
                let mut u_minus = u.clone();
                u_plus[col * levels + k][comp] += eps;
                u_minus[col * levels + k][comp] -= eps;
                let e_plus = solver.evaluate_energy_and_gradient(&cfg, &lattice, &mut u_plus);
                let e_minus = solver.evaluate_energy_and_gradient(&cfg, &lattice, &mut u_minus);
                let fd_deriv = (e_plus - e_minus) / (2.0 * eps);
                let exact_deriv = analytic_grad[col * levels + k][comp];

                let scale = exact_deriv.abs().max(fd_deriv.abs()).max(1.0);
                let err = (exact_deriv - fd_deriv).abs() / scale;
                max_rel_err = max_rel_err.max(err);
                checked += 1;
            }
        }
    }
    assert!(checked >= 40);
    assert!(
        max_rel_err < 1.0e-6,
        "Analytic 3D Blatter gradient must match central finite differences to < 1e-6: max_rel_err={max_rel_err}"
    );

    // Verify BlatterSolver L-BFGS minimizes energy well below zero-velocity energy E(0) = 0
    let mut basal = vec![[0.0, 0.0]; nx * ny];
    let mut depth_avg = vec![[0.0, 0.0]; nx * ny];
    let mut solve_cfg = cfg.clone();
    solve_cfg.blatter_max_iters = 120;
    solve_cfg.blatter_grad_tol = 1.0e-8;
    let rep = solver.solve(&solve_cfg, &lattice, &bedrock, &ice, &mut basal, &mut depth_avg);

    assert!(
        rep.energy < -1.0e5,
        "Minimized Blatter energy on sloped glacier must be strictly negative ( < E(0) = 0 ), got {}",
        rep.energy
    );

    // Verify optimality: perturbing the converged 3D solution `u*` in any direction must INCREASE E(u)!
    let u_star = solver.velocities_3d().to_vec();
    for delta in [-0.25, 0.25] {
        let mut u_pert = u_star.clone();
        for col in 0..(nx * ny) {
            let m = lattice.top_free_level[col] as usize;
            for k in 0..=m {
                if m > 0 {
                    u_pert[col * levels + k][0] += delta;
                    u_pert[col * levels + k][1] -= 0.7 * delta;
                }
            }
        }
        let e_pert = solver.evaluate_energy_and_gradient(&solve_cfg, &lattice, &mut u_pert);
        assert!(
            e_pert > rep.energy,
            "Converged Blatter velocity u* must be a true global minimizer of E(u): E(u*)={}, E(u*+delta)={}",
            rep.energy,
            e_pert
        );
    }
}

#[test]
fn blatter_sliding_resistance_and_lateral_valley_drag_physics() {
    let nx = 25usize;
    let ny = 25usize;
    let layers = 5usize;

    // Narrow inclined parabolic valley sloped in -y, bounded by steep valley walls in x
    let mut bedrock = vec![0.0; nx * ny];
    let mut ice = vec![0.0; nx * ny];
    for iy in 0..ny {
        for ix in 0..nx {
            let x_rel = (ix as f64 - 12.0) / 6.0;
            let z = 900.0 + 35.0 * (iy as f64) + 240.0 * x_rel * x_rel;
            let s_flat = 1_120.0 + 35.0 * (iy as f64);
            let h = if (2..=22).contains(&iy) {
                (s_flat - z).max(0.0)
            } else {
                0.0
            };
            bedrock[iy * nx + ix] = z;
            ice[iy * nx + ix] = h;
        }
    }

    type VelocityTriplet = (Vec<[f64; 2]>, Vec<[f64; 2]>, Vec<[f64; 2]>);
    let run_with_c = |c_val: f64| -> VelocityTriplet {
        let cfg = GlacialConfig {
            nx,
            ny,
            dx: 80.0,
            vertical_layers: layers,
            sliding: SlidingMode::Uniform { c: c_val },
            blatter_max_iters: 55,
            blatter_grad_tol: 1.0e-4,
            ..GlacialConfig::default()
        };
        let mut lat = GlacierLattice::new(nx, ny, layers, cfg.dx, cfg.dz_min);
        lat.update(&bedrock, &ice, |col, z| cfg.sliding.resistance_at(col, z));
        let mut solver = BlatterSolver::new(nx, ny, layers);
        let mut basal = vec![[0.0, 0.0]; nx * ny];
        let mut avg = vec![[0.0, 0.0]; nx * ny];
        solver.solve(&cfg, &lat, &bedrock, &ice, &mut basal, &mut avg);
        (basal, avg, solver.velocities_3d().to_vec())
    };

    let (basal_fast, avg_fast, u3d_fast) = run_with_c(800.0);
    let (basal_frozen, avg_frozen, _) = run_with_c(2.0e5);

    let center = 12 * nx + 12;
    let levels = layers + 1;
    let u_base = u3d_fast[center * levels];
    let u_surf = u3d_fast[center * levels + layers];

    // 1. Ice flows downhill (-y)
    assert!(
        avg_fast[center][1] < -5.0,
        "Ice must flow downhill (-y), got {:?}",
        avg_fast[center]
    );

    // 2. Surface speed exceeds basal sliding speed due to vertical Glen shear
    let spd_base = (u_base[0].powi(2) + u_base[1].powi(2)).sqrt();
    let spd_surf = (u_surf[0].powi(2) + u_surf[1].powi(2)).sqrt();
    assert!(
        spd_surf > spd_base,
        "Surface ice velocity ({spd_surf:.2}) must exceed basal sliding velocity ({spd_base:.2})"
    );

    // 3. Increasing Weertman C (cold-based frozen bed) strongly suppresses basal sliding
    let spd_base_frozen = (basal_frozen[center][0].powi(2) + basal_frozen[center][1].powi(2)).sqrt();
    let spd_avg_frozen = (avg_frozen[center][0].powi(2) + avg_frozen[center][1].powi(2)).sqrt();
    assert!(
        spd_base_frozen < 0.08 * spd_base,
        "Frozen bed (C=2e5) must sharply reduce basal sliding: fast={spd_base:.2}, frozen={spd_base_frozen:.2}"
    );
    assert!(
        spd_avg_frozen > spd_base_frozen * 2.0,
        "Frozen-bed glacier still deforms internally via Glen creep: avg={spd_avg_frozen:.2}, basal={spd_base_frozen:.2}"
    );

    // 4. Transverse velocity profile decreases monotonically from valley thalweg (ix=12) toward valley walls
    let center_spd = (avg_fast[center][0].powi(2) + avg_fast[center][1].powi(2)).sqrt();
    let midwall_spd = (avg_fast[12 * nx + 15][0].powi(2) + avg_fast[12 * nx + 15][1].powi(2)).sqrt();
    assert!(
        center_spd > midwall_spd * 1.25,
        "Valley centerline ice speed ({center_spd:.2}) must exceed lateral margin speed ({midwall_spd:.2})"
    );
    let _ = basal_fast;
}

#[test]
fn glacial_erosion_transforms_v_valley_toward_u_shaped_trough_and_shields_bed() {
    let nx = 41usize;
    let ny = 41usize;
    let dx = 100.0;

    // V-shaped valley (center ix = 20) flanked by two arete ridge divides at ix = 10 and ix = 30:
    // - Lower valley (iy = 0..24, uy <= 0.60): gentle 3-deg longitudinal floor (1150..1270 m) with +160 m
    //   arete walls (max 1430 m < ELA = 1450 m), so zero local snow falls anywhere in iy <= 24.
    // - Northern accumulation cirque basin (iy = 25..40, uy > 0.60): rises to 2,150 m >> ELA = 1450 m,
    //   funneling a thick confined valley-glacier tongue down ix = 20 through the ice-free lower valley!
    let mut initial_bedrock = vec![0.0; nx * ny];
    for iy in 0..ny {
        let uy = iy as f64 / ((ny - 1) as f64);
        let headwall = if uy > 0.60 {
            750.0 * ((uy - 0.60) / 0.40)
        } else {
            0.0
        };
        let floor = 1_150.0 + 200.0 * uy + headwall;
        let wall_height = 70.0;
        for ix in 0..nx {
            let ux = ix as f64 / ((nx - 1) as f64);
            let d = (ux - 0.5).abs();
            let wall = if d <= 0.25 {
                wall_height * (d / 0.25)
            } else {
                wall_height * (1.0 - (d - 0.25) / 0.25).max(0.0)
            };
            initial_bedrock[iy * nx + ix] = floor + wall;
        }
    }

    let cfg = GlacialConfig {
        nx,
        ny,
        dx,
        dt: 35.0,
        iterations: 90,
        beta: 0.006,
        ice_model: IceFlowModel::Blatter,
        blatter_max_iters: 18,
        ela: ElaSchedule::Constant { ela: 1_450.0 },
        sliding: SlidingMode::Uniform { c: 950.0 },
        k_abrasion: 9.5e-7,
        k_quarrying: 2.2e-4,
        ..GlacialConfig::default()
    };

    let out = GlacialSimulator::simulate(&cfg, initial_bedrock.clone());
    assert!(
        out.max_ice_thickness() > 40.0,
        "Expected substantial valley glacier accumulation above ELA, got {:.1} m",
        out.max_ice_thickness()
    );

    // Pick the thickest interior valley-glacier cross-section where the flanking arete ridge crest (`c + 10`) is ice-free
    let iy = (3..(ny - 3))
        .filter(|&row| {
            let c = row * nx + 20;
            out.ice_thickness[c] > 15.0 && out.ice_thickness[c + 10] < 1.0
        })
        .max_by(|&r0, &r1| {
            out.ice_thickness[r0 * nx + 20].total_cmp(&out.ice_thickness[r1 * nx + 20])
        })
        .unwrap_or_else(|| {
            panic!(
                "No confined tongue row found; sample rows (center, ridge+10): iy=15: ({:.1}, {:.1}), iy=20: ({:.1}, {:.1}), iy=25: ({:.1}, {:.1})",
                out.ice_thickness[15 * nx + 20], out.ice_thickness[15 * nx + 30],
                out.ice_thickness[20 * nx + 20], out.ice_thickness[20 * nx + 30],
                out.ice_thickness[25 * nx + 20], out.ice_thickness[25 * nx + 30],
            )
        });
    let c = iy * nx + 20;

    let center_erosion = initial_bedrock[c] - out.bedrock[c];
    let flank_erosion = initial_bedrock[c + 1] - out.bedrock[c + 1];
    assert!(
        center_erosion > 1.0 && flank_erosion > 0.4,
        "Confined glacier tongue at iy={iy} must erode both valley floor ({center_erosion:.2} m) and submerged lower walls ({flank_erosion:.2} m)"
    );

    // Compare against unglaciated fluvial + hillslope baseline at identical Table 1 parameters (ELA = 9000 m):
    // 1. Glacier excavates the submerged valley flanks (`c + 2`) far more deeply than unglaciated erosion.
    // 2. Glacier carves steep U-trough sidewalls below the glacier trimline (`z(c+6) - z(c+2)` steepens!).
    let unglaciated_cfg = GlacialConfig {
        ela: ElaSchedule::Constant { ela: 9_000.0 },
        ..cfg.clone()
    };
    let unglaciated_out = GlacialSimulator::simulate(&unglaciated_cfg, initial_bedrock.clone());

    let glac_flank2_erosion = initial_bedrock[c + 2] - out.bedrock[c + 2];
    let unglac_flank2_erosion = (initial_bedrock[c + 2] - unglaciated_out.bedrock[c + 2]).max(0.0);
    assert!(
        glac_flank2_erosion > unglac_flank2_erosion * 4.0 + 0.3,
        "Glacier must excavate submerged valley flanks (c+2) far deeper than unglaciated erosion: glacial={glac_flank2_erosion:.3} m vs unglaciated={unglac_flank2_erosion:.3} m"
    );

    // Verify U-shaped cross-section emergence (Svensson 1959; Cordonnier et al. 2023 Sec. 7.1):
    // Initially the linear V-valley has equal relief across inner floor (c..c+4) and upper wall (c+4..c+8).
    // Glaciation widens the subglacial trough floor and increases the upper-wall-to-floor slope ratio!
    let init_inner_floor = initial_bedrock[c + 3] - initial_bedrock[c];
    let glac_inner_floor = (out.bedrock[c + 3] - out.bedrock[c]).max(1.0);
    let glac_upper_wall = out.bedrock[c + 8] - out.bedrock[c + 3];
    let unglac_inner_floor = (unglaciated_out.bedrock[c + 3] - unglaciated_out.bedrock[c]).max(1.0);
    let unglac_upper_wall = unglaciated_out.bedrock[c + 8] - unglaciated_out.bedrock[c + 3];

    let glac_u_index = glac_upper_wall / glac_inner_floor;
    let unglac_u_index = unglac_upper_wall / unglac_inner_floor;
    assert!(
        glac_u_index > unglac_u_index + 0.015,
        "Glaciation must increase U-trough parabolicity relative to unglaciated V-valley: inner_floor={glac_inner_floor:.2} (init {init_inner_floor:.2}), upper_wall={glac_upper_wall:.2}, glac_u_index={glac_u_index:.3} vs unglac={unglac_u_index:.3}"
    );

    // 3. Direct ice-shielding verification (Sec. 6): starting from an active >3 m glacier state,
    // subglacial cells (h > 3 m) must be 100% shielded from fluvial/hillslope erosion!
    let shield_cfg_a = GlacialConfig {
        iterations: 1,
        initial_ice_thickness: Some(out.ice_thickness.clone()),
        k_fluvial: 0.0,
        k_debris: 0.0,
        k_hillslope: 0.0,
        ..cfg.clone()
    };
    let mut shield_cfg_b = shield_cfg_a.clone();
    shield_cfg_b.k_fluvial = 5.0e-4;
    shield_cfg_b.k_hillslope = 0.2;

    let step_a = GlacialSimulator::simulate(&shield_cfg_a, out.bedrock.clone());
    let step_b = GlacialSimulator::simulate(&shield_cfg_b, out.bedrock.clone());
    let (c_shield, &h_shield_cell) = step_a
        .ice_thickness
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .unwrap();
    assert!(
        h_shield_cell > 10.0,
        "Glacier core cell must remain well above 3 m ice-shielding threshold, got {h_shield_cell}"
    );
    assert_eq!(
        step_a.bedrock[c_shield].to_bits(),
        step_b.bedrock[c_shield].to_bits(),
        "Subglacial bedrock under >3 m ice must be 100% shielded from fluvial and hill-slope erosion"
    );
}

#[test]
fn adi_hillslope_diffusion_conserves_mass_shields_subglacial_bed_and_is_unconditionally_stable() {
    let nx = 32usize;
    let ny = 28usize;
    let mut bedrock = vec![0.0; nx * ny];
    let mut ice = vec![0.0; nx * ny];

    for iy in 0..ny {
        for ix in 0..nx {
            let idx = iy * nx + ix;
            bedrock[idx] = 500.0
                + 180.0 * ((ix as f64) * 0.45).sin() * ((iy as f64) * 0.35).cos()
                + if (ix + iy) % 2 == 0 { 35.0 } else { -35.0 };
            // Glaciate a central patch with h = 25 m > h_shield = 3 m
            if (10..=20).contains(&ix) && (8..=18).contains(&iy) {
                ice[idx] = 25.0;
            }
        }
    }

    let initial = bedrock.clone();
    let initial_unshielded_sum: f64 = initial
        .iter()
        .zip(ice.iter())
        .filter(|(_, &h)| h <= 3.0)
        .map(|(&z, _)| z)
        .sum();
    let initial_unshielded_roughness: f64 = initial
        .iter()
        .zip(ice.iter())
        .filter(|(_, &h)| h <= 3.0)
        .map(|(&z, _)| (z - 500.0).powi(2))
        .sum();

    let mut adi = AdiHillslopeWorkspace::new(nx, ny);
    // Huge timestep: Fourier number k_h * dt / dx^2 = 2.0 * 5000 / 10^2 = 100.0 (>> 0.25 explicit limit!)
    adi.step_diffusion(2.0, 5_000.0, 10.0, 3.0, &ice, &mut bedrock);

    for i in 0..(nx * ny) {
        assert!(bedrock[i].is_finite(), "ADI output must remain finite at r = 50");
        if ice[i] > 3.0 {
            assert_eq!(
                bedrock[i].to_bits(),
                initial[i].to_bits(),
                "Ice-shielded cell {i} must remain bit-identical during hill-slope diffusion"
            );
        }
    }

    let final_unshielded_sum: f64 = bedrock
        .iter()
        .zip(ice.iter())
        .filter(|(_, &h)| h <= 3.0)
        .map(|(&z, _)| z)
        .sum();
    let rel_mass_err =
        (final_unshielded_sum - initial_unshielded_sum).abs() / initial_unshielded_sum.abs();
    assert!(
        rel_mass_err < 1.0e-11,
        "ADI diffusion must conserve total unshielded bedrock mass: rel_err={rel_mass_err}"
    );

    let final_unshielded_roughness: f64 = bedrock
        .iter()
        .zip(ice.iter())
        .filter(|(_, &h)| h <= 3.0)
        .map(|(&z, _)| (z - 500.0).powi(2))
        .sum();
    assert!(
        final_unshielded_roughness < 0.25 * initial_unshielded_roughness,
        "ADI diffusion must damp high-frequency ridges without oscillation"
    );
}

#[test]
fn priority_flood_grid_drainage_fills_overdeepened_tarns_and_routes_monotonically() {
    let nx = 24usize;
    let ny = 24usize;
    let dx = 50.0;
    let mut bedrock = vec![0.0; nx * ny];

    for iy in 0..ny {
        for ix in 0..nx {
            let mut z = 200.0 + 6.0 * (iy as f64) + 8.0 * ((ix as f64 - 12.0).abs());
            // Carve a true enclosed overdeepened glacial tarn basin centered at (12, 12)
            let r = ((ix as f64 - 12.0).powi(2) + (iy as f64 - 12.0).powi(2)).sqrt();
            if r < 4.5 {
                z -= 125.0 * (1.0 - (r / 4.5).powi(2));
            }
            bedrock[iy * nx + ix] = z;
        }
    }

    let mut gd = GridDrainage::new(nx, ny);
    gd.update(&bedrock, dx);

    let tarn_center = 12 * nx + 12;
    assert!(
        gd.filled_elevation[tarn_center] > bedrock[tarn_center] + 30.0,
        "Priority-Flood must fill overdeepened glacial tarn up to its outlet sill"
    );

    // Every interior cell must have a valid downstream receiver with strictly lower filled_elevation,
    // and total perimeter drainage area must equal total grid area nx * ny * dx^2!
    let mut perimeter_area = 0.0;
    for iy in 0..ny {
        for ix in 0..nx {
            let idx = iy * nx + ix;
            if ix == 0 || iy == 0 || ix == nx - 1 || iy == ny - 1 {
                perimeter_area += gd.drainage_area[idx];
            } else {
                let rec = gd.receiver[idx];
                assert!(rec < nx * ny, "Interior cell {idx} must route to a valid neighbor");
                assert!(
                    gd.filled_elevation[idx] > gd.filled_elevation[rec],
                    "Filled surface must decrease strictly along drainage graph"
                );
            }
        }
    }
    let expected_area = (nx * ny) as f64 * dx * dx;
    assert!(
        (perimeter_area - expected_area).abs() / expected_area < 1.0e-10,
        "Perimeter drainage outflow ({perimeter_area}) must conserve total grid area ({expected_area})"
    );
}

#[test]
fn rayon_thread_pool_bit_exact_determinism_for_3d_blatter_simulation_and_rendering() {
    // 64x64 = 4,096 grid cells (> PAR_THRESHOLD = 2,048 and > PAR_PIXEL_THRESHOLD = 4,096)
    // and 63*63*5 = 19,845 3D hexahedral cells, exercising every parallel Rayon kernel!
    let nx = 64usize;
    let ny = 64usize;
    let dx = 100.0;

    let mut initial_bedrock = vec![0.0; nx * ny];
    for iy in 0..ny {
        let uy = iy as f64 / ((ny - 1) as f64);
        for ix in 0..nx {
            let ux = ix as f64 / ((nx - 1) as f64);
            let trunk = (ux - (0.5 + 0.08 * (uy * 4.0).sin())).abs();
            let ridge = ((ux * 9.0).sin() * (uy * 7.0).cos()) * 140.0;
            initial_bedrock[iy * nx + ix] =
                (350.0 + 1_900.0 * uy + 950.0 * trunk + ridge).max(0.0);
        }
    }

    let cfg = GlacialConfig {
        nx,
        ny,
        dx,
        vertical_layers: 5,
        dt: 25.0,
        iterations: 12,
        ice_model: IceFlowModel::Blatter,
        blatter_max_iters: 18,
        ela: ElaSchedule::Cyclic {
            glacial_ela: 1_300.0,
            interglacial_ela: 2_200.0,
            period_years: 400.0,
            glacial_duty_cycle: 0.75,
        },
        sliding: SlidingMode::AltitudeDependent {
            c_temperate: 1_200.0,
            c_cold: 1.5e5,
            cold_altitude: 2_250.0,
            transition_width: 250.0,
        },
        ..GlacialConfig::default()
    };
    let render_cfg = GlacialRenderConfig::default();

    let run_pipeline = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("Failed to build Rayon thread pool");

        pool.install(|| {
            let out = GlacialSimulator::simulate(&cfg, initial_bedrock.clone());
            let mut gd = GridDrainage::new(nx, ny);
            gd.update(&out.bedrock, dx);
            let bmp = render_glacial_terrain(
                &out.bedrock,
                &out.ice_thickness,
                Some(&gd.filled_elevation),
                Some(&out.drainage_area),
                nx,
                ny,
                dx,
                128,
                128,
                &render_cfg,
            );
            (out, bmp)
        })
    };

    let (ref_out, ref_bmp) = run_pipeline(1);
    assert!(ref_out.max_ice_thickness() > 10.0);

    for threads in [2, 4, 8] {
        let (out, bmp) = run_pipeline(threads);

        for i in 0..(nx * ny) {
            assert_eq!(
                out.bedrock[i].to_bits(),
                ref_out.bedrock[i].to_bits(),
                "bedrock[{i}] bit mismatch at threads={threads}: {} vs {}",
                out.bedrock[i],
                ref_out.bedrock[i]
            );
            assert_eq!(
                out.ice_thickness[i].to_bits(),
                ref_out.ice_thickness[i].to_bits(),
                "ice_thickness[{i}] bit mismatch at threads={threads}"
            );
            assert_eq!(
                out.basal_velocity[i][0].to_bits(),
                ref_out.basal_velocity[i][0].to_bits(),
                "basal_velocity[{i}].x bit mismatch at threads={threads}"
            );
            assert_eq!(
                out.basal_velocity[i][1].to_bits(),
                ref_out.basal_velocity[i][1].to_bits(),
                "basal_velocity[{i}].y bit mismatch at threads={threads}"
            );
        }

        assert_eq!(
            bmp.raster(),
            ref_bmp.raster(),
            "rendered glacial RGB bitmap mismatch at threads={threads}"
        );
    }
}
