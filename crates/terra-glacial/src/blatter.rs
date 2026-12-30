use crate::config::GlacialConfig;
use crate::lattice::{GlacierLattice, MIN_ACTIVE_ICE_M};
use rayon::prelude::*;

const PAR_THRESHOLD: usize = 2048;
const CHUNK_SIZE: usize = 1024;
const LBFGS_HISTORY: usize = 6;
const EPS_STRAIN: f64 = 1.0e-5; // y^-1 regularization for |D|_F^(p-2)
const EPS_SLIDING: f64 = 1.0e-3; // m y^-1 regularization for |u_s|_M^(sigma-2)

#[derive(Clone, Copy, Default)]
struct CellStress {
    mu: f64,
    tau_xx: f64,
    tau_yy: f64,
    tau_xy: f64,
    tau_xz: f64,
    tau_yz: f64,
    fg_x: f64,
    fg_y: f64,
    /// Exact 2x2x2 Gauss-quadrature Flanagan-Belytschko hourglass stress components `[h1, h2, h3, h4]`
    hg_x: [f64; 4],
    hg_y: [f64; 4],
}

/// Corner signs `[s_x * s_y, s_x * s_z, s_y * s_z, s_x * s_y * s_z]` for corner `(gamma << 2) | (beta << 1) | alpha`.
const HG_SIGNS: [[f64; 4]; 8] = [
    [1.0, 1.0, 1.0, -1.0],   // (0,0,0): sx=-1, sy=-1, sz=-1
    [-1.0, -1.0, 1.0, 1.0],  // (1,0,0): sx=+1, sy=-1, sz=-1
    [-1.0, 1.0, -1.0, 1.0],  // (0,1,0): sx=-1, sy=+1, sz=-1
    [1.0, -1.0, -1.0, -1.0], // (1,1,0): sx=+1, sy=+1, sz=-1
    [1.0, -1.0, -1.0, 1.0],  // (0,0,1): sx=-1, sy=-1, sz=+1
    [-1.0, 1.0, -1.0, -1.0], // (1,0,1): sx=+1, sy=-1, sz=+1
    [-1.0, -1.0, 1.0, -1.0], // (0,1,1): sx=-1, sy=+1, sz=+1
    [1.0, 1.0, 1.0, 1.0],    // (1,1,1): sx=+1, sy=+1, sz=+1
];

/// Summary returned by a single ice velocity solve.
#[derive(Debug, Clone, Copy, Default)]
pub struct VelocitySolveReport {
    pub energy: f64,
    pub grad_norm: f64,
    pub iterations: usize,
}

/// Compute the analytical 2D Shallow Ice Approximation + Weertman basal sliding velocity field,
/// writing `basal_velocity`, `depth_avg_velocity`, and (optionally) populating the 3D `u_lattice`
/// profile for warm-starting the 3D Blatter solver.
pub fn solve_sia(
    config: &GlacialConfig,
    lattice: &GlacierLattice,
    bedrock: &[f64],
    ice: &[f64],
    mut u_lattice_out: Option<&mut [[f64; 2]]>,
    basal_out: &mut [[f64; 2]],
    depth_avg_out: &mut [[f64; 2]],
) {
    let nx = config.nx;
    let ny = config.ny;
    let n_cols = nx * ny;
    let dx = config.dx;
    let rho_g = config.ice_density * config.gravity;
    let p = config.glen_p.max(1.05);
    let n_glen = 1.0 / (p - 1.0); // p = 4/3 => n_glen = 3.0
    // Exact consistency with Frobenius norm |D|_F in Eqn. (7): A_eff = 2^(p/(2*(p-1)) - 1) * B^(-1/(p-1))
    let a_eff = 2.0_f64.powf(0.5 * p * n_glen - 1.0) * config.glen_b.max(1.0).powf(-n_glen);
    let sigma = config.weertman_sigma.max(0.2);
    let inv_sigma = 1.0 / sigma;

    let levels = lattice.levels();

    let eval_col = |col: usize| -> ([f64; 2], [f64; 2], f64, [f64; 2]) {
        let h = ice[col];
        if h < MIN_ACTIVE_ICE_M {
            return ([0.0, 0.0], [0.0, 0.0], 0.0, [0.0, 0.0]);
        }
        let ix = col % nx;
        let iy = col / nx;

        let xm = ix.saturating_sub(1);
        let xp = (ix + 1).min(nx - 1);
        let ym = iy.saturating_sub(1);
        let yp = (iy + 1).min(ny - 1);

        let s_c = bedrock[col] + h;
        let sample_s = |nb: usize| -> f64 {
            let s_nb = bedrock[nb] + ice[nb];
            // Do not treat bare rock walls towering above the glacier margin (ice == 0, z > s_c) as ice surface
            if ice[nb] < MIN_ACTIVE_ICE_M && s_nb > s_c {
                s_c
            } else {
                s_nb
            }
        };

        let s_xm = sample_s(iy * nx + xm);
        let s_xp = sample_s(iy * nx + xp);
        let s_ym = sample_s(ym * nx + ix);
        let s_yp = sample_s(yp * nx + ix);

        let ds_dx = if xp > xm {
            (s_xp - s_xm) / ((xp - xm) as f64 * dx)
        } else {
            0.0
        };
        let ds_dy = if yp > ym {
            (s_yp - s_ym) / ((yp - ym) as f64 * dx)
        } else {
            0.0
        };

        let slope_mag = (ds_dx * ds_dx + ds_dy * ds_dy).sqrt();
        if slope_mag <= 1.0e-12 {
            return ([0.0, 0.0], [0.0, 0.0], 0.0, [0.0, 0.0]);
        }

        let dir_x = -ds_dx / slope_mag;
        let dir_y = -ds_dy / slope_mag;

        // Driving stress tau_d = rho * g * h * |nabla s|
        let tau_d = rho_g * h * slope_mag;

        // Basal sliding speed from Weertman M-norm boundary condition
        let basal_info = &lattice.basal[col];
        let c_val = basal_info.sliding_c.max(1.0);
        let dz_along = dir_x * basal_info.grad_z[0] + dir_y * basal_info.grad_z[1];
        let area_factor =
            (1.0 + basal_info.grad_z[0].powi(2) + basal_info.grad_z[1].powi(2)).sqrt();
        let m_metric = (1.0 + dz_along * dz_along).powf(0.5 * (sigma + 1.0));
        let slide_speed = (tau_d / (c_val * area_factor * m_metric))
            .max(0.0)
            .powf(inv_sigma)
            .min(2_500.0);

        let u_s = [slide_speed * dir_x, slide_speed * dir_y];

        // Vertical Glen shear contribution
        let shear_coeff =
            (2.0 * a_eff / (n_glen + 1.0)) * (rho_g * slope_mag).powf(n_glen);
        let mean_shear_speed =
            (shear_coeff * (n_glen + 1.0) / (n_glen + 2.0) * h.powf(n_glen + 1.0)).min(10_000.0);

        let u_bar = [
            u_s[0] + mean_shear_speed * dir_x,
            u_s[1] + mean_shear_speed * dir_y,
        ];

        (u_s, u_bar, shear_coeff, [dir_x, dir_y])
    };

    if let Some(ref mut u_lat) = u_lattice_out {
        assert_eq!(u_lat.len(), n_cols * levels);
        let fill_with_3d = |col: usize,
                            u_col: &mut [[f64; 2]],
                            b_out: &mut [f64; 2],
                            avg_out: &mut [f64; 2]| {
            let (u_s, u_bar, shear_coeff, dir) = eval_col(col);
            *b_out = u_s;
            *avg_out = u_bar;
            let h = ice[col];
            if h < MIN_ACTIVE_ICE_M {
                for v in u_col.iter_mut() {
                    *v = [0.0, 0.0];
                }
                return;
            }
            let z_base = lattice.zeta[col * levels];
            let h_pow = h.powf(n_glen + 1.0);
            for (k, v) in u_col.iter_mut().enumerate() {
                let z_rel = (lattice.zeta[col * levels + k] - z_base).clamp(0.0, h);
                let shear_z = (shear_coeff * (h_pow - (h - z_rel).powf(n_glen + 1.0))).min(12_000.0);
                *v = [u_s[0] + shear_z * dir[0], u_s[1] + shear_z * dir[1]];
            }
            let m = lattice.top_free_level[col] as usize;
            if m > 0 && m < lattice.layers {
                let top_v = u_col[m];
                for v in &mut u_col[(m + 1)..levels] {
                    *v = top_v;
                }
            }
        };

        if n_cols >= PAR_THRESHOLD {
            u_lat
                .par_chunks_mut(levels)
                .zip(basal_out.par_iter_mut())
                .zip(depth_avg_out.par_iter_mut())
                .enumerate()
                .for_each(|(col, ((u_col, b_out), avg_out))| {
                    fill_with_3d(col, u_col, b_out, avg_out);
                });
        } else {
            for col in 0..n_cols {
                fill_with_3d(
                    col,
                    &mut u_lat[col * levels..(col + 1) * levels],
                    &mut basal_out[col],
                    &mut depth_avg_out[col],
                );
            }
        }
    } else if n_cols >= PAR_THRESHOLD {
        basal_out
            .par_iter_mut()
            .zip(depth_avg_out.par_iter_mut())
            .enumerate()
            .for_each(|(col, (b_out, avg_out))| {
                let (u_s, u_bar, _, _) = eval_col(col);
                *b_out = u_s;
                *avg_out = u_bar;
            });
    } else {
        for col in 0..n_cols {
            let (u_s, u_bar, _, _) = eval_col(col);
            basal_out[col] = u_s;
            depth_avg_out[col] = u_bar;
        }
    }
}

/// Variational 3D Blatter ice-velocity solver minimizing Eqn. (7) directly on `GlacierLattice`
/// via `rayon`-parallel preconditioned L-BFGS.
pub struct BlatterSolver {
    /// 3D velocity state `u` (`nx * ny * (layers + 1)`), persisted across timesteps for warm-starting.
    u: Vec<[f64; 2]>,
    u_trial: Vec<[f64; 2]>,
    grad: Vec<[f64; 2]>,
    grad_prev: Vec<[f64; 2]>,
    dir: Vec<[f64; 2]>,
    inv_diag_hess: Vec<f64>,
    cell_stresses: Vec<CellStress>,
    s_hist: Vec<Vec<[f64; 2]>>,
    y_hist: Vec<Vec<[f64; 2]>>,
    rho_hist: Vec<f64>,
    has_warm_state: bool,
}

impl BlatterSolver {
    pub fn new(nx: usize, ny: usize, layers: usize) -> Self {
        let layers = layers.max(1);
        let n_verts = nx * ny * (layers + 1);
        let n_cells = nx.saturating_sub(1) * ny.saturating_sub(1) * layers;
        Self {
            u: vec![[0.0, 0.0]; n_verts],
            u_trial: vec![[0.0, 0.0]; n_verts],
            grad: vec![[0.0, 0.0]; n_verts],
            grad_prev: vec![[0.0, 0.0]; n_verts],
            dir: vec![[0.0, 0.0]; n_verts],
            inv_diag_hess: vec![1.0; n_verts],
            cell_stresses: vec![CellStress::default(); n_cells],
            s_hist: (0..LBFGS_HISTORY).map(|_| vec![[0.0, 0.0]; n_verts]).collect(),
            y_hist: (0..LBFGS_HISTORY).map(|_| vec![[0.0, 0.0]; n_verts]).collect(),
            rho_hist: vec![0.0; LBFGS_HISTORY],
            has_warm_state: false,
        }
    }

    pub fn velocities_3d(&self) -> &[[f64; 2]] {
        &self.u
    }

    pub fn gradient_3d(&self) -> &[[f64; 2]] {
        &self.grad
    }

    /// Evaluate the exact discretized Blatter energy functional `E(u)` (Eqn. 7) and its projected
    /// free-subspace gradient `grad` (plus positive-definite diagonal Hessian preconditioner).
    pub fn evaluate_energy_and_gradient(
        &mut self,
        config: &GlacialConfig,
        lattice: &GlacierLattice,
        u_in: &mut [[f64; 2]],
    ) -> f64 {
        Self::eval_energy_grad_internal(
            config,
            lattice,
            u_in,
            &mut self.cell_stresses,
            &mut self.grad,
            &mut self.inv_diag_hess,
        )
    }

    fn eval_energy_grad_internal(
        config: &GlacialConfig,
        lattice: &GlacierLattice,
        u_in: &mut [[f64; 2]],
        cell_stresses: &mut [CellStress],
        grad_out: &mut [[f64; 2]],
        inv_diag_out: &mut [f64],
    ) -> f64 {
        lattice.project_velocity_constraints(u_in);

        let nx = lattice.nx;
        let ny = lattice.ny;
        let layers = lattice.layers;
        let levels = layers + 1;
        let n_cols = nx * ny;

        if lattice.active_columns == 0 || nx < 2 || ny < 2 {
            grad_out.fill([0.0, 0.0]);
            inv_diag_out.fill(1.0);
            return 0.0;
        }

        let b_glen = config.glen_b;
        let p_glen = config.glen_p;
        let inv_p = 1.0 / p_glen;
        let eps_d_sq = EPS_STRAIN * EPS_STRAIN;
        let eps_d_pow_p = EPS_STRAIN.powf(p_glen);

        let sigma = config.weertman_sigma;
        let sigma_p1 = sigma + 1.0;
        let inv_sigma_p1 = 1.0 / sigma_p1;
        let eps_u_sq = EPS_SLIDING * EPS_SLIDING;
        let eps_u_pow_sp1 = EPS_SLIDING.powf(sigma_p1);

        let rho_g = config.ice_density * config.gravity;
        let cells_x = nx - 1;
        let n_cells = cell_stresses.len();
        let u_ref: &[[f64; 2]] = u_in;

        // Pass 1: Parallel hexahedral cell energy & stress evaluation
        let eval_cell = |c_idx: usize, stress_out: &mut CellStress| -> f64 {
            let cell = &lattice.cells[c_idx];
            if cell.volume <= 0.0 {
                *stress_out = CellStress::default();
                return 0.0;
            }

            let k = c_idx % layers;
            let hcell = c_idx / layers;
            let cx = hcell % cells_x;
            let cy = hcell / cells_x;

            let b00 = (cy * nx + cx) * levels + k;
            let b10 = (cy * nx + (cx + 1)) * levels + k;
            let b01 = ((cy + 1) * nx + cx) * levels + k;
            let b11 = ((cy + 1) * nx + (cx + 1)) * levels + k;

            let corners = [
                u_ref[b00],
                u_ref[b10],
                u_ref[b01],
                u_ref[b11],
                u_ref[b00 + 1],
                u_ref[b10 + 1],
                u_ref[b01 + 1],
                u_ref[b11 + 1],
            ];

            let mut dx_ux = 0.0;
            let mut dx_uy = 0.0;
            let mut dy_ux = 0.0;
            let mut dy_uy = 0.0;
            let mut dz_ux = 0.0;
            let mut dz_uy = 0.0;
            let mut sum_ux = 0.0;
            let mut sum_uy = 0.0;
            let mut hx = [0.0_f64; 4];
            let mut hy = [0.0_f64; 4];

            for c in 0..8 {
                let ux = corners[c][0];
                let uy = corners[c][1];
                let wx = cell.wx[c];
                let wy = cell.wy[c];
                let wz = cell.wz[c];

                dx_ux += wx * ux;
                dx_uy += wx * uy;
                dy_ux += wy * ux;
                dy_uy += wy * uy;
                dz_ux += wz * ux;
                dz_uy += wz * uy;
                sum_ux += ux;
                sum_uy += uy;

                let hs = &HG_SIGNS[c];
                hx[0] += hs[0] * ux;
                hx[1] += hs[1] * ux;
                hx[2] += hs[2] * ux;
                hx[3] += hs[3] * ux;
                hy[0] += hs[0] * uy;
                hy[1] += hs[1] * uy;
                hy[2] += hs[2] * uy;
                hy[3] += hs[3] * uy;
            }

            for m in 0..4 {
                hx[m] *= 0.125;
                hy[m] *= 0.125;
            }

            let u_cell_x = 0.125 * sum_ux;
            let u_cell_y = 0.125 * sum_uy;

            // 2x2x2 Gauss-quadrature hourglass strain invariant eliminating Q1 checkerboard modes
            // without locking physical bilinear valley-wall shear (d^2 u / dx dz, where h1 = h4 = 0)
            let k_xy = 4.0 / (3.0 * lattice.dx * lattice.dx);
            let k_z = 2.0 / (3.0 * cell.ct_eff * cell.ct_eff);
            let k_z23 = k_xy + 0.08 * k_z;
            let k_z4 = k_xy + k_z;
            let norm_hg_sq = k_xy * (hx[0] * hx[0] + hy[0] * hy[0])
                + k_z23 * (hx[1] * hx[1] + hy[1] * hy[1] + hx[2] * hx[2] + hy[2] * hy[2])
                + k_z4 * (hx[3] * hx[3] + hy[3] * hy[3]);

            // Frobenius norm squared of 3x3 Blatter strain-rate tensor D(u) (Sec. 4.1, Eqn. 7)
            let d_sum = dx_ux + dy_uy;
            let shear_xy = dy_ux + dx_uy;
            let norm_d_sq = dx_ux * dx_ux
                + dy_uy * dy_uy
                + d_sum * d_sum
                + 0.5 * shear_xy * shear_xy
                + 0.5 * dz_ux * dz_ux
                + 0.5 * dz_uy * dz_uy
                + norm_hg_sq;

            let d_reg = (norm_d_sq + eps_d_sq).sqrt();
            let d_pow_pm2 = d_reg.powf(p_glen - 2.0);
            let mu = cell.volume * b_glen * d_pow_pm2;

            let fg_scale = 0.125 * cell.volume * rho_g;
            let hg_c_xy = 0.125 * mu * k_xy;
            let hg_c_z23 = 0.125 * mu * k_z23;
            let hg_c_z4 = 0.125 * mu * k_z4;
            *stress_out = CellStress {
                mu,
                tau_xx: mu * (2.0 * dx_ux + dy_uy),
                tau_yy: mu * (2.0 * dy_uy + dx_ux),
                tau_xy: 0.5 * mu * shear_xy,
                tau_xz: 0.5 * mu * dz_ux,
                tau_yz: 0.5 * mu * dz_uy,
                fg_x: fg_scale * cell.grad_s[0],
                fg_y: fg_scale * cell.grad_s[1],
                hg_x: [
                    hg_c_xy * hx[0],
                    hg_c_z23 * hx[1],
                    hg_c_z23 * hx[2],
                    hg_c_z4 * hx[3],
                ],
                hg_y: [
                    hg_c_xy * hy[0],
                    hg_c_z23 * hy[1],
                    hg_c_z23 * hy[2],
                    hg_c_z4 * hy[3],
                ],
            };

            let e_visc = cell.volume * b_glen * inv_p * (d_reg * d_reg * d_pow_pm2 - eps_d_pow_p);
            let e_grav = cell.volume * rho_g * (cell.grad_s[0] * u_cell_x + cell.grad_s[1] * u_cell_y);
            e_visc + e_grav
        };

        let cell_energy = if n_cells >= PAR_THRESHOLD {
            let chunk_sums: Vec<f64> = cell_stresses
                .par_chunks_mut(CHUNK_SIZE)
                .enumerate()
                .map(|(chunk_idx, chunk)| {
                    let base = chunk_idx * CHUNK_SIZE;
                    let mut sum = 0.0;
                    for (off, s_out) in chunk.iter_mut().enumerate() {
                        sum += eval_cell(base + off, s_out);
                    }
                    sum
                })
                .collect();
            chunk_sums.into_iter().sum()
        } else {
            let mut sum = 0.0;
            for (c_idx, s_out) in cell_stresses.iter_mut().enumerate() {
                sum += eval_cell(c_idx, s_out);
            }
            sum
        };

        // Pass 2: Pull-based parallel vertex gradient assembly & basal sliding energy
        let stresses_ref: &[CellStress] = cell_stresses;

        let gather_col = |col: usize, g_col: &mut [[f64; 2]], inv_d_col: &mut [f64]| -> f64 {
            let m = lattice.top_free_level[col] as usize;
            if m == 0 {
                g_col.fill([0.0, 0.0]);
                inv_d_col.fill(1.0);
                return 0.0;
            }

            let ix = col % nx;
            let iy = col / nx;

            g_col.fill([0.0, 0.0]);
            let mut diag_h = vec![0.0_f64; levels];

            // Basal Weertman sliding term at k = 0:
            // Table 1 gives [C] = Pa * m^(-sigma) * y^(sigma) with sigma = 3/2, so basal stress is
            // tau_b = C * |u_s|_M^sigma and variational potential is (C / (sigma + 1)) * |u_s|_M^(sigma + 1) dS.
            let basal = &lattice.basal[col];
            let mut e_basal = 0.0;
            if basal.area_ds > 0.0 {
                let ux = u_ref[col * levels][0];
                let uy = u_ref[col * levels][1];
                let zx = basal.grad_z[0];
                let zy = basal.grad_z[1];
                let w = ux * zx + uy * zy;
                let norm_m_sq = ux * ux + uy * uy + w * w;
                let u_reg = (norm_m_sq + eps_u_sq).sqrt();
                let u_pow_sm1 = u_reg.powf(sigma - 1.0);
                let coeff = basal.area_ds * basal.sliding_c * u_pow_sm1;

                e_basal = basal.area_ds
                    * basal.sliding_c
                    * inv_sigma_p1
                    * (u_reg * u_reg * u_pow_sm1 - eps_u_pow_sp1);
                g_col[0][0] += coeff * (ux + w * zx);
                g_col[0][1] += coeff * (uy + w * zy);
                diag_h[0] += coeff * (1.0 + zx * zx + zy * zy);
            }

            // Gather from up to 4 incident horizontal cell columns `(cx, cy)`
            // If `cx = ix - alpha` (`alpha in 0..=1`) and `cy = iy - beta` (`beta in 0..=1`):
            for beta in 0..=1usize {
                if iy < beta || iy - beta >= ny - 1 {
                    continue;
                }
                let cy = iy - beta;
                for alpha in 0..=1usize {
                    if ix < alpha || ix - alpha >= nx - 1 {
                        continue;
                    }
                    let cx = ix - alpha;
                    let hcell_base = (cy * cells_x + cx) * layers;

                    for k in 0..layers {
                        let c_idx = hcell_base + k;
                        let cell = &lattice.cells[c_idx];
                        if cell.volume <= 0.0 {
                            continue;
                        }
                        let st = &stresses_ref[c_idx];
                        let k_hg_diag = 0.015625
                            * (16.0 / (3.0 * lattice.dx * lattice.dx)
                                + 2.32 / (3.0 * cell.ct_eff * cell.ct_eff));

                        for gamma in 0..=1usize {
                            let v_lvl = k + gamma;
                            let corner = (gamma << 2) | (beta << 1) | alpha;
                            let wx = cell.wx[corner];
                            let wy = cell.wy[corner];
                            let wz = cell.wz[corner];
                            let hs = &HG_SIGNS[corner];

                            let ghx = hs[0] * st.hg_x[0]
                                + hs[1] * st.hg_x[1]
                                + hs[2] * st.hg_x[2]
                                + hs[3] * st.hg_x[3];
                            let ghy = hs[0] * st.hg_y[0]
                                + hs[1] * st.hg_y[1]
                                + hs[2] * st.hg_y[2]
                                + hs[3] * st.hg_y[3];

                            g_col[v_lvl][0] +=
                                st.tau_xx * wx + st.tau_xy * wy + st.tau_xz * wz + st.fg_x + ghx;
                            g_col[v_lvl][1] +=
                                st.tau_xy * wx + st.tau_yy * wy + st.tau_yz * wz + st.fg_y + ghy;

                            diag_h[v_lvl] +=
                                st.mu * (4.0 * (wx * wx + wy * wy) + wz * wz + k_hg_diag);
                        }
                    }
                }
            }

            // Fold collapsed upper levels `k > m` onto free master level `m`
            if m < layers {
                let mut gx_m = g_col[m][0];
                let mut gy_m = g_col[m][1];
                let mut dh_m = diag_h[m];
                for k in (m + 1)..levels {
                    gx_m += g_col[k][0];
                    gy_m += g_col[k][1];
                    dh_m += diag_h[k];
                    g_col[k] = [0.0, 0.0];
                    inv_d_col[k] = 0.0;
                }
                g_col[m] = [gx_m, gy_m];
                diag_h[m] = dh_m;
            }

            for k in 0..=m {
                inv_d_col[k] = 1.0 / diag_h[k].max(1.0);
            }

            e_basal
        };

        let basal_energy = if n_cols >= PAR_THRESHOLD {
            let chunk_sums: Vec<f64> = grad_out
                .par_chunks_mut(levels * 64)
                .zip(inv_diag_out.par_chunks_mut(levels * 64))
                .enumerate()
                .map(|(c_idx, (g_chunk, d_chunk))| {
                    let col_start = c_idx * 64;
                    let cols_in_chunk = g_chunk.len() / levels;
                    let mut sum = 0.0;
                    for local in 0..cols_in_chunk {
                        sum += gather_col(
                            col_start + local,
                            &mut g_chunk[local * levels..(local + 1) * levels],
                            &mut d_chunk[local * levels..(local + 1) * levels],
                        );
                    }
                    sum
                })
                .collect();
            chunk_sums.into_iter().sum()
        } else {
            let mut sum = 0.0;
            for col in 0..n_cols {
                sum += gather_col(
                    col,
                    &mut grad_out[col * levels..(col + 1) * levels],
                    &mut inv_diag_out[col * levels..(col + 1) * levels],
                );
            }
            sum
        };

        cell_energy + basal_energy
    }

    /// Solve for the 3D Blatter velocity field minimizing Eqn. (7) and extract `basal_out` + `depth_avg_out`.
    pub fn solve(
        &mut self,
        config: &GlacialConfig,
        lattice: &GlacierLattice,
        bedrock: &[f64],
        ice: &[f64],
        basal_out: &mut [[f64; 2]],
        depth_avg_out: &mut [[f64; 2]],
    ) -> VelocitySolveReport {
        if lattice.active_columns == 0 {
            self.u.fill([0.0, 0.0]);
            basal_out.fill([0.0, 0.0]);
            depth_avg_out.fill([0.0, 0.0]);
            return VelocitySolveReport::default();
        }

        // Evaluate analytical 2D SIA velocity profile into `self.u_trial` and compare against warm-start
        // `self.u` (and zero velocity `E(0) = 0`), picking the strictly lowest-energy starting state!
        solve_sia(
            config,
            lattice,
            bedrock,
            ice,
            Some(&mut self.u_trial),
            basal_out,
            depth_avg_out,
        );

        let e_sia = Self::eval_energy_grad_internal(
            config,
            lattice,
            &mut self.u_trial,
            &mut self.cell_stresses,
            &mut self.grad_prev,
            &mut self.inv_diag_hess,
        );

        let mut use_warm = false;
        let mut energy = e_sia;
        if self.has_warm_state {
            let e_warm = Self::eval_energy_grad_internal(
                config,
                lattice,
                &mut self.u,
                &mut self.cell_stresses,
                &mut self.grad,
                &mut self.inv_diag_hess,
            );
            if e_warm.is_finite() && e_warm < e_sia && e_warm <= 0.0 {
                use_warm = true;
                energy = e_warm;
            }
        }

        if !use_warm {
            if e_sia.is_finite() && e_sia <= 0.0 {
                self.u.copy_from_slice(&self.u_trial);
            } else {
                self.u.fill([0.0, 0.0]);
            }
            energy = Self::eval_energy_grad_internal(
                config,
                lattice,
                &mut self.u,
                &mut self.cell_stresses,
                &mut self.grad,
                &mut self.inv_diag_hess,
            );
        }
        self.has_warm_state = true;
        zero_slave_dofs(lattice, &mut self.u);

        let max_iters = config.blatter_max_iters.max(1);
        let initial_grad_norm = vec2_l2_norm(&self.grad);
        if initial_grad_norm <= 1.0e-9 {
            lattice.project_velocity_constraints(&mut self.u);
            lattice.extract_velocities(&self.u, basal_out, depth_avg_out);
            return VelocitySolveReport {
                energy,
                grad_norm: initial_grad_norm,
                iterations: 0,
            };
        }

        let grad_tol_abs = (config.blatter_grad_tol * initial_grad_norm).max(1.0e-6);
        let mut hist_len = 0usize;
        let mut hist_head = 0usize;
        let mut alpha_buf = [0.0_f64; LBFGS_HISTORY];
        let mut grad_norm = initial_grad_norm;
        let mut iters_done = 0usize;

        for iter in 0..max_iters {
            if grad_norm <= grad_tol_abs && iter > 0 {
                break;
            }

            // Two-loop L-BFGS search direction `dir = -H_k * grad`
            self.dir.copy_from_slice(&self.grad);

            for h in 0..hist_len {
                let slot = (hist_head + LBFGS_HISTORY - 1 - h) % LBFGS_HISTORY;
                let a = self.rho_hist[slot] * vec2_dot(&self.s_hist[slot], &self.dir);
                alpha_buf[slot] = a;
                vec2_axpy(&mut self.dir, -a, &self.y_hist[slot]);
            }

            // Apply per-vertex diagonal Hessian preconditioner D_k, scaled by dimensionless quasi-Newton
            // curvature ratio gamma_k = <s, y> / <y, D_k y> (Nocedal & Wright Alg. 7.4)
            vec2_mul_diag(&mut self.dir, &self.inv_diag_hess);
            if hist_len > 0 {
                let newest = (hist_head + LBFGS_HISTORY - 1) % LBFGS_HISTORY;
                let sy = vec2_dot(&self.s_hist[newest], &self.y_hist[newest]);
                let y_dy = vec2_weighted_dot(
                    &self.y_hist[newest],
                    &self.y_hist[newest],
                    &self.inv_diag_hess,
                );
                let gamma = if y_dy > 1.0e-24 && sy > 0.0 {
                    (sy / y_dy).clamp(1.0e-2, 1.0e2)
                } else {
                    1.0
                };
                vec2_scale(&mut self.dir, gamma);
            }

            for h in (0..hist_len).rev() {
                let slot = (hist_head + LBFGS_HISTORY - 1 - h) % LBFGS_HISTORY;
                let beta = self.rho_hist[slot] * vec2_dot(&self.y_hist[slot], &self.dir);
                vec2_axpy(&mut self.dir, alpha_buf[slot] - beta, &self.s_hist[slot]);
            }

            vec2_scale(&mut self.dir, -1.0);

            let mut dir_deriv = vec2_dot(&self.grad, &self.dir);
            if dir_deriv >= 0.0 || !dir_deriv.is_finite() {
                // Reset L-BFGS history and fall back to preconditioned steepest descent
                hist_len = 0;
                self.dir.copy_from_slice(&self.grad);
                vec2_mul_diag(&mut self.dir, &self.inv_diag_hess);
                vec2_scale(&mut self.dir, -1.0);
                dir_deriv = vec2_dot(&self.grad, &self.dir);
                if dir_deriv >= 0.0 {
                    break;
                }
            }

            self.grad_prev.copy_from_slice(&self.grad);

            // Backtracking Armijo line search
            let mut step = 1.0_f64;
            let c1 = 1.0e-4;
            let mut accepted = false;
            let mut trial_energy = energy;

            for _ls in 0..24 {
                vec2_add_scaled(&mut self.u_trial, &self.u, step, &self.dir);
                trial_energy = Self::eval_energy_grad_internal(
                    config,
                    lattice,
                    &mut self.u_trial,
                    &mut self.cell_stresses,
                    &mut self.grad,
                    &mut self.inv_diag_hess,
                );
                if trial_energy.is_finite() && trial_energy <= energy + c1 * step * dir_deriv {
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }

            if !accepted {
                // Restore gradient at current `self.u` and terminate cleanly
                self.grad.copy_from_slice(&self.grad_prev);
                break;
            }

            zero_slave_dofs(lattice, &mut self.u_trial);

            // Record L-BFGS `(s, y)` pair in the constrained free subspace
            let slot = hist_head;
            vec2_diff(&mut self.s_hist[slot], &self.u_trial, &self.u);
            vec2_diff(&mut self.y_hist[slot], &self.grad, &self.grad_prev);
            let sy = vec2_dot(&self.s_hist[slot], &self.y_hist[slot]);
            if sy > 1.0e-18 {
                self.rho_hist[slot] = 1.0 / sy;
                hist_head = (hist_head + 1) % LBFGS_HISTORY;
                if hist_len < LBFGS_HISTORY {
                    hist_len += 1;
                }
            }

            self.u.copy_from_slice(&self.u_trial);
            energy = trial_energy;
            grad_norm = vec2_l2_norm(&self.grad);
            iters_done = iter + 1;
        }

        lattice.project_velocity_constraints(&mut self.u);
        lattice.extract_velocities(&self.u, basal_out, depth_avg_out);

        VelocitySolveReport {
            energy,
            grad_norm,
            iterations: iters_done,
        }
    }
}

fn zero_slave_dofs(lattice: &GlacierLattice, u: &mut [[f64; 2]]) {
    let levels = lattice.levels();
    let apply = |(col, u_col): (usize, &mut [[f64; 2]])| {
        let m = lattice.top_free_level[col] as usize;
        if m == 0 {
            u_col.fill([0.0, 0.0]);
        } else if m < lattice.layers {
            u_col[(m + 1)..levels].fill([0.0, 0.0]);
        }
    };
    if lattice.nx * lattice.ny >= PAR_THRESHOLD {
        u.par_chunks_mut(levels).enumerate().for_each(apply);
    } else {
        u.chunks_mut(levels).enumerate().for_each(apply);
    }
}

fn vec2_dot(a: &[[f64; 2]], b: &[[f64; 2]]) -> f64 {
    if a.len() >= PAR_THRESHOLD * 2 {
        let partials: Vec<f64> = a
            .par_chunks(CHUNK_SIZE)
            .zip(b.par_chunks(CHUNK_SIZE))
            .map(|(ca, cb)| {
                let mut sum = 0.0;
                for (va, vb) in ca.iter().zip(cb.iter()) {
                    sum += va[0] * vb[0] + va[1] * vb[1];
                }
                sum
            })
            .collect();
        partials.into_iter().sum()
    } else {
        let mut sum = 0.0;
        for (va, vb) in a.iter().zip(b.iter()) {
            sum += va[0] * vb[0] + va[1] * vb[1];
        }
        sum
    }
}

fn vec2_weighted_dot(a: &[[f64; 2]], b: &[[f64; 2]], w: &[f64]) -> f64 {
    if a.len() >= PAR_THRESHOLD * 2 {
        let partials: Vec<f64> = a
            .par_chunks(CHUNK_SIZE)
            .zip(b.par_chunks(CHUNK_SIZE).zip(w.par_chunks(CHUNK_SIZE)))
            .map(|(ca, (cb, cw))| {
                let mut sum = 0.0;
                for ((va, vb), & sw) in ca.iter().zip(cb.iter()).zip(cw.iter()) {
                    sum += sw * (va[0] * vb[0] + va[1] * vb[1]);
                }
                sum
            })
            .collect();
        partials.into_iter().sum()
    } else {
        let mut sum = 0.0;
        for ((va, vb), &sw) in a.iter().zip(b.iter()).zip(w.iter()) {
            sum += sw * (va[0] * vb[0] + va[1] * vb[1]);
        }
        sum
    }
}

#[inline]
fn vec2_l2_norm(a: &[[f64; 2]]) -> f64 {
    vec2_dot(a, a).sqrt()
}

fn vec2_axpy(dst: &mut [[f64; 2]], alpha: f64, x: &[[f64; 2]]) {
    if dst.len() >= PAR_THRESHOLD * 2 {
        dst.par_iter_mut().zip(x.par_iter()).for_each(|(d, v)| {
            d[0] += alpha * v[0];
            d[1] += alpha * v[1];
        });
    } else {
        for (d, v) in dst.iter_mut().zip(x.iter()) {
            d[0] += alpha * v[0];
            d[1] += alpha * v[1];
        }
    }
}

fn vec2_add_scaled(dst: &mut [[f64; 2]], base: &[[f64; 2]], alpha: f64, dir: &[[f64; 2]]) {
    if dst.len() >= PAR_THRESHOLD * 2 {
        dst.par_iter_mut()
            .zip(base.par_iter().zip(dir.par_iter()))
            .for_each(|(out, (b, d))| {
                out[0] = b[0] + alpha * d[0];
                out[1] = b[1] + alpha * d[1];
            });
    } else {
        for (out, (b, d)) in dst.iter_mut().zip(base.iter().zip(dir.iter())) {
            out[0] = b[0] + alpha * d[0];
            out[1] = b[1] + alpha * d[1];
        }
    }
}

fn vec2_diff(dst: &mut [[f64; 2]], a: &[[f64; 2]], b: &[[f64; 2]]) {
    if dst.len() >= PAR_THRESHOLD * 2 {
        dst.par_iter_mut()
            .zip(a.par_iter().zip(b.par_iter()))
            .for_each(|(out, (va, vb))| {
                out[0] = va[0] - vb[0];
                out[1] = va[1] - vb[1];
            });
    } else {
        for (out, (va, vb)) in dst.iter_mut().zip(a.iter().zip(b.iter())) {
            out[0] = va[0] - vb[0];
            out[1] = va[1] - vb[1];
        }
    }
}

fn vec2_scale(dst: &mut [[f64; 2]], scale: f64) {
    if dst.len() >= PAR_THRESHOLD * 2 {
        dst.par_iter_mut().for_each(|d| {
            d[0] *= scale;
            d[1] *= scale;
        });
    } else {
        for d in dst.iter_mut() {
            d[0] *= scale;
            d[1] *= scale;
        }
    }
}

fn vec2_mul_diag(dst: &mut [[f64; 2]], diag: &[f64]) {
    if dst.len() >= PAR_THRESHOLD * 2 {
        dst.par_iter_mut().zip(diag.par_iter()).for_each(|(d, &s)| {
            d[0] *= s;
            d[1] *= s;
        });
    } else {
        for (d, &s) in dst.iter_mut().zip(diag.iter()) {
            d[0] *= s;
            d[1] *= s;
        }
    }
}
