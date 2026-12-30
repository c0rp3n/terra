use crate::adi::AdiHillslopeWorkspace;
use crate::blatter::{solve_sia, BlatterSolver};
use crate::config::{GlacialConfig, GlacialOutput, GlacialStepStats, IceFlowModel};
use crate::erosion::{apply_fluvial_and_debris_erosion, apply_glacial_erosion};
use crate::hydrology_grid::GridDrainage;
use crate::lattice::GlacierLattice;
use crate::transport::IceTransportWorkspace;
use rayon::prelude::*;

const PAR_THRESHOLD: usize = 2048;

/// Stateful, zero-reallocation solver executing the coupled Cordonnier et al. (2023) loop:
/// 1. 3D Blatter L-BFGS (or 2D SIA) ice velocity prediction (`u_s`, `u_bar`),
/// 2. Multi-scale Gaussian residual upwind ice transport (`h(t) -> h(t + dt)`),
/// 3. Subglacial abrasion + quarrying erosion,
/// 4. Ice-shielded (`h <= 3 m`) Peaceman–Rachford ADI hill-slope diffusion,
/// 5. Ice-shielded (`h <= 3 m`) Priority-Flood drainage + fluvial + debris-flow erosion.
pub struct GlacialSimulator {
    config: GlacialConfig,
    initial_bedrock: Vec<f64>,
    bedrock: Vec<f64>,
    bedrock_scratch: Vec<f64>,
    prev_bedrock: Vec<f64>,
    ice: Vec<f64>,
    basal_vel: Vec<[f64; 2]>,
    depth_avg_vel: Vec<[f64; 2]>,
    lattice: GlacierLattice,
    blatter: BlatterSolver,
    transport: IceTransportWorkspace,
    adi: AdiHillslopeWorkspace,
    drainage: GridDrainage,
    step_index: usize,
    elapsed_years: f64,
}

impl GlacialSimulator {
    pub fn new(config: GlacialConfig, initial_bedrock: Vec<f64>) -> Self {
        let nx = config.nx;
        let ny = config.ny;
        let n = nx * ny;
        assert_eq!(
            initial_bedrock.len(),
            n,
            "initial_bedrock length ({}) must equal nx * ny ({})",
            initial_bedrock.len(),
            n
        );

        let ice = match &config.initial_ice_thickness {
            Some(init_h) => {
                assert_eq!(init_h.len(), n, "initial_ice_thickness length mismatch");
                init_h.iter().map(|&v| v.max(0.0)).collect()
            }
            None => vec![0.0; n],
        };

        let layers = config.vertical_layers.max(1);
        let lattice = GlacierLattice::new(nx, ny, layers, config.dx, config.dz_min);
        let blatter = BlatterSolver::new(nx, ny, layers);
        let transport = IceTransportWorkspace::new(nx, ny, config.multiscale_levels);
        let adi = AdiHillslopeWorkspace::new(nx, ny);
        let mut drainage = GridDrainage::new(nx, ny);
        drainage.update(&initial_bedrock, config.dx);

        Self {
            config,
            bedrock: initial_bedrock.clone(),
            bedrock_scratch: initial_bedrock.clone(),
            prev_bedrock: initial_bedrock.clone(),
            initial_bedrock,
            ice,
            basal_vel: vec![[0.0, 0.0]; n],
            depth_avg_vel: vec![[0.0, 0.0]; n],
            lattice,
            blatter,
            transport,
            adi,
            drainage,
            step_index: 0,
            elapsed_years: 0.0,
        }
    }

    /// Execute one coupled glaciological + geomorphic erosion timestep `dt`.
    pub fn step(&mut self) -> GlacialStepStats {
        let nx = self.config.nx;
        let ny = self.config.ny;
        let n = nx * ny;
        let total_years = (self.config.iterations.max(1) as f64) * self.config.dt;
        let ela = self.config.ela.evaluate(self.elapsed_years, total_years);

        self.prev_bedrock.copy_from_slice(&self.bedrock);

        // Optional tectonic uplift on interior bedrock nodes
        if self.config.uplift_rate != 0.0 {
            let dz_up = self.config.uplift_rate * self.config.dt;
            for iy in 1..ny.saturating_sub(1) {
                for ix in 1..nx.saturating_sub(1) {
                    self.bedrock[iy * nx + ix] += dz_up;
                }
            }
        }

        // 1. Rebuild deformed 3D glacier lattice and solve for ice velocities (u_s, u_bar)
        let sliding_cfg = &self.config.sliding;
        self.lattice
            .update(&self.bedrock, &self.ice, |idx, z| sliding_cfg.resistance_at(idx, z));

        let vel_report = match self.config.ice_model {
            IceFlowModel::Blatter => {
                // Use more L-BFGS iterations on the first active ice step to settle cold initial fields
                let mut step_cfg = self.config.clone();
                if self.step_index <= 1 {
                    step_cfg.blatter_max_iters = step_cfg.blatter_max_iters.max(45);
                }
                self.blatter.solve(
                    &step_cfg,
                    &self.lattice,
                    &self.bedrock,
                    &self.ice,
                    &mut self.basal_vel,
                    &mut self.depth_avg_vel,
                )
            }
            IceFlowModel::ShallowIce => {
                solve_sia(
                    &self.config,
                    &self.lattice,
                    &self.bedrock,
                    &self.ice,
                    None,
                    &mut self.basal_vel,
                    &mut self.depth_avg_vel,
                );
                Default::default()
            }
        };

        // 2. Multi-scale Gaussian residual upwind ice transport: h(t) -> h(t + dt)
        self.transport.step_ice_thickness(
            &self.config,
            ela,
            &self.bedrock,
            &self.depth_avg_vel,
            &mut self.ice,
        );

        // 3. Subglacial abrasion + quarrying erosion
        apply_glacial_erosion(
            &self.config,
            &self.ice,
            &self.basal_vel,
            &self.bedrock,
            &mut self.bedrock_scratch,
        );
        self.bedrock.copy_from_slice(&self.bedrock_scratch);

        // 4. Ice-shielded (h <= 3 m) ADI hill-slope thermal diffusion
        self.adi.step_diffusion(
            self.config.k_hillslope,
            self.config.dt,
            self.config.dx,
            self.config.ice_shield_threshold,
            &self.ice,
            &mut self.bedrock,
        );

        // 5. Refresh depression-filled monotonic drainage & apply ice-shielded fluvial + debris-flow erosion
        if self.config.k_fluvial > 0.0 || self.config.k_debris > 0.0 {
            self.drainage.update(&self.bedrock, self.config.dx);
            apply_fluvial_and_debris_erosion(
                &self.config,
                &self.ice,
                &self.drainage.drainage_area,
                &self.bedrock,
                &mut self.bedrock_scratch,
            );
            self.bedrock.copy_from_slice(&self.bedrock_scratch);
        }

        self.step_index += 1;
        self.elapsed_years += self.config.dt;

        self.compute_step_stats(ela, vel_report.energy, vel_report.iterations, n)
    }

    /// Run `config.iterations` steps while invoking `observer(step_1_based, &simulator, stats)` after each step.
    pub fn simulate_with_observer<F>(
        config: &GlacialConfig,
        initial_bedrock: Vec<f64>,
        mut observer: F,
    ) -> GlacialOutput
    where
        F: FnMut(usize, &GlacialSimulator, GlacialStepStats),
    {
        let mut sim = Self::new(config.clone(), initial_bedrock);
        let mut history = Vec::with_capacity(config.iterations);
        for iter in 0..config.iterations {
            let stats = sim.step();
            history.push(stats);
            observer(iter + 1, &sim, stats);
        }
        // Ensure final drainage & depression-filled lake levels reflect the final bedrock surface
        sim.drainage.update(&sim.bedrock, sim.config.dx);
        sim.into_output(history)
    }

    /// Run `config.iterations` steps and return the complete `GlacialOutput`.
    pub fn simulate(config: &GlacialConfig, initial_bedrock: Vec<f64>) -> GlacialOutput {
        Self::simulate_with_observer(config, initial_bedrock, |_, _, _| {})
    }

    pub fn bedrock(&self) -> &[f64] {
        &self.bedrock
    }

    pub fn ice_thickness(&self) -> &[f64] {
        &self.ice
    }

    pub fn basal_velocity(&self) -> &[[f64; 2]] {
        &self.basal_vel
    }

    pub fn depth_avg_velocity(&self) -> &[[f64; 2]] {
        &self.depth_avg_vel
    }

    pub fn drainage_area(&self) -> &[f64] {
        &self.drainage.drainage_area
    }

    pub fn filled_bedrock(&self) -> &[f64] {
        &self.drainage.filled_elevation
    }

    pub fn config(&self) -> &GlacialConfig {
        &self.config
    }

    pub fn into_output(self, history: Vec<GlacialStepStats>) -> GlacialOutput {
        GlacialOutput {
            nx: self.config.nx,
            ny: self.config.ny,
            dx: self.config.dx,
            initial_bedrock: self.initial_bedrock,
            bedrock: self.bedrock,
            ice_thickness: self.ice,
            basal_velocity: self.basal_vel,
            depth_avg_velocity: self.depth_avg_vel,
            drainage_area: self.drainage.drainage_area,
            history,
        }
    }

    fn compute_step_stats(
        &self,
        ela: f64,
        blatter_energy: f64,
        blatter_iters: usize,
        n: usize,
    ) -> GlacialStepStats {
        let cell_km2 = (self.config.dx * self.config.dx) * 1.0e-6;

        let eval_slice = |range: std::ops::Range<usize>| {
            let mut max_h = 0.0_f64;
            let mut sum_h = 0.0_f64;
            let mut glac_cells = 0usize;
            let mut max_ubar = 0.0_f64;
            let mut max_us = 0.0_f64;
            let mut max_dz = 0.0_f64;
            let mut sum_dz = 0.0_f64;

            for i in range {
                let h = self.ice[i];
                if h > max_h {
                    max_h = h;
                }
                sum_h += h;
                if h > 1.0 {
                    glac_cells += 1;
                }
                let ub = self.depth_avg_vel[i];
                let ub_spd = (ub[0] * ub[0] + ub[1] * ub[1]).sqrt();
                if ub_spd > max_ubar {
                    max_ubar = ub_spd;
                }
                let us = self.basal_vel[i];
                let us_spd = (us[0] * us[0] + us[1] * us[1]).sqrt();
                if us_spd > max_us {
                    max_us = us_spd;
                }
                let dz = (self.bedrock[i] - self.prev_bedrock[i]).abs();
                if dz > max_dz {
                    max_dz = dz;
                }
                sum_dz += dz;
            }
            (max_h, sum_h, glac_cells, max_ubar, max_us, max_dz, sum_dz)
        };

        let (max_h, sum_h, glac_cells, max_ubar, max_us, max_dz, sum_dz) = if n >= PAR_THRESHOLD {
            let chunk = 1024usize;
            let num_chunks = n.div_ceil(chunk);
            let partials: Vec<_> = (0..num_chunks)
                .into_par_iter()
                .map(|c| {
                    let start = c * chunk;
                    let end = (start + chunk).min(n);
                    eval_slice(start..end)
                })
                .collect();

            let mut acc = (0.0_f64, 0.0_f64, 0usize, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
            for p in partials {
                acc.0 = acc.0.max(p.0);
                acc.1 += p.1;
                acc.2 += p.2;
                acc.3 = acc.3.max(p.3);
                acc.4 = acc.4.max(p.4);
                acc.5 = acc.5.max(p.5);
                acc.6 += p.6;
            }
            acc
        } else {
            eval_slice(0..n)
        };

        let inv_n = 1.0 / (n.max(1) as f64);
        GlacialStepStats {
            iteration: self.step_index,
            time_years: self.elapsed_years,
            ela,
            max_ice_thickness: max_h,
            mean_ice_thickness: sum_h * inv_n,
            glaciated_area_km2: (glac_cells as f64) * cell_km2,
            max_depth_avg_speed: max_ubar,
            max_basal_speed: max_us,
            max_dz,
            mean_dz: sum_dz * inv_n,
            blatter_energy,
            blatter_iters,
        }
    }
}
