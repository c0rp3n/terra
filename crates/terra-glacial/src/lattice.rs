use rayon::prelude::*;

const PAR_CELL_THRESHOLD: usize = 2048;

/// Minimum ice thickness (meters) for a vertex column to participate as active glacier ice.
pub const MIN_ACTIVE_ICE_M: f64 = 1.0e-2;

/// Precomputed cell geometry and trilinear finite-element derivative weights for one deformed
/// hexahedral prism `(cx, cy, layer)` of the 3D glacier lattice (Sec. 4.2 & Appendix A, Eqns. 9–10).
///
/// Corner index `c in 0..8` maps to `(alpha, beta, gamma) in {0,1}^3` via:
/// `c = (gamma << 2) | (beta << 1) | alpha`, i.e. vertex `(cx + alpha, cy + beta, layer + gamma)`.
#[derive(Clone, Copy, Debug, Default)]
pub struct HexCellWeights {
    /// Deformed hexahedral cell volume `c_v = (a_z o f_a) * c_t` in `m^3` (`0.0` if inactive/collapsed).
    pub volume: f64,
    /// Effective vertical cell thickness `c_t_eff` in meters (for 2x2x2 Gauss hourglass stiffness).
    pub ct_eff: f64,
    /// Ice surface gradient `nabla s = (ds/dx, ds/dy)` above this cell (dimensionless).
    pub grad_s: [f64; 2],
    /// Linear weights `w_x[c]` such that `d_x u = sum_{c=0..8} w_x[c] * u_c` (`m^-1`, Eqn. 9 chain-rule).
    pub wx: [f64; 8],
    /// Linear weights `w_y[c]` such that `d_y u = sum_{c=0..8} w_y[c] * u_c` (`m^-1`, Eqn. 10 chain-rule).
    pub wy: [f64; 8],
    /// Linear weights `w_z[c]` such that `d_z u = sum_{c=0..8} w_z[c] * u_c` (`m^-1`).
    pub wz: [f64; 8],
}

/// Precomputed basal sliding boundary element on `Gamma_m` for vertex column `(ix, iy)`.
#[derive(Clone, Copy, Debug, Default)]
pub struct BasalNodeWeights {
    /// Active sliding area `dS = dx^2 * sqrt(1 + (dz/dx)^2 + (dz/dy)^2)` weighted by ice presence (`0.0` if ice-free).
    pub area_ds: f64,
    /// Local bedrock gradient `nabla z = (dz/dx, dz/dy)` for the `M`-norm `|u|_M^2 = u_x^2 + u_y^2 + (u . nabla z)^2`.
    pub grad_z: [f64; 2],
    /// Local Weertman sliding resistance `C(ix, iy)`.
    pub sliding_c: f64,
}

/// Deformed 3D hexahedral glacier lattice over an `nx * ny` regular bedrock grid with `layers` (`N`)
/// vertical intervals (`N + 1` vertex levels per column).
pub struct GlacierLattice {
    pub nx: usize,
    pub ny: usize,
    pub layers: usize,
    pub dx: f64,
    pub dz_min: f64,
    /// Vertex vertical elevations `zeta[(iy * nx + ix) * (layers + 1) + k]`.
    pub zeta: Vec<f64>,
    /// Highest independent vertical vertex level `top_free_level[iy * nx + ix] in 0..=layers`.
    ///- `0`: column is ice-free (`h < MIN_ACTIVE_ICE_M`), all vertex velocities `k in 0..=layers` are fixed to `0`.
    ///- `m in 1..=layers`: levels `0..=m` are free degrees of freedom, while collapsed upper levels `k > m`
    ///  satisfy `u_{ix,iy,k} = u_{ix,iy,m}` (Sec. 4.2).
    pub top_free_level: Vec<u8>,
    /// Active column count (`top_free_level[col] > 0`).
    pub active_columns: usize,
    /// Precomputed 3D hexahedral cell weights laid out as `((cy * (nx - 1) + cx) * layers + k)`.
    pub cells: Vec<HexCellWeights>,
    /// Precomputed basal sliding interface weights per column `iy * nx + ix`.
    pub basal: Vec<BasalNodeWeights>,
}

impl GlacierLattice {
    pub fn new(nx: usize, ny: usize, layers: usize, dx: f64, dz_min: f64) -> Self {
        let layers = layers.max(1);
        let n_cols = nx * ny;
        let n_cells = nx.saturating_sub(1) * ny.saturating_sub(1) * layers;
        Self {
            nx,
            ny,
            layers,
            dx,
            dz_min: dz_min.max(0.1),
            zeta: vec![0.0; n_cols * (layers + 1)],
            top_free_level: vec![0; n_cols],
            active_columns: 0,
            cells: vec![HexCellWeights::default(); n_cells],
            basal: vec![BasalNodeWeights::default(); n_cols],
        }
    }

    #[inline]
    pub fn levels(&self) -> usize {
        self.layers + 1
    }

    #[inline]
    pub fn vertex_index(&self, ix: usize, iy: usize, k: usize) -> usize {
        (iy * self.nx + ix) * (self.layers + 1) + k
    }

    #[inline]
    pub fn cell_index(&self, cx: usize, cy: usize, k: usize) -> usize {
        (cy * (self.nx - 1) + cx) * self.layers + k
    }

    /// Rebuild deformed lattice elevations `zeta`, collapsed-layer constraints, basal `Gamma_m` weights,
    /// and 3D hexahedral finite-element derivative weights from `bedrock` (`z`) and `ice` (`h`).
    pub fn update<F>(&mut self, bedrock: &[f64], ice: &[f64], sliding_c_fn: F)
    where
        F: Fn(usize, f64) -> f64 + Sync,
    {
        let nx = self.nx;
        let ny = self.ny;
        let layers = self.layers;
        let levels = layers + 1;
        let n_cols = nx * ny;
        assert_eq!(bedrock.len(), n_cols);
        assert_eq!(ice.len(), n_cols);

        let dx = self.dx;
        let dz_min = self.dz_min;
        let full_thickness = (layers as f64) * dz_min;

        // 1. Update per-column vertical coordinates `zeta`, collapse levels, and basal sliding metrics
        let build_col = |col: usize, zeta_col: &mut [f64], top_lvl: &mut u8, basal_out: &mut BasalNodeWeights| {
            let ix = col % nx;
            let iy = col / nx;
            let z = bedrock[col];
            let h = ice[col];

            // Central differences on bedrock for M-norm and basal area dS
            let xm = ix.saturating_sub(1);
            let xp = (ix + 1).min(nx - 1);
            let ym = iy.saturating_sub(1);
            let yp = (iy + 1).min(ny - 1);
            let dz_dx = if xp > xm {
                (bedrock[iy * nx + xp] - bedrock[iy * nx + xm]) / ((xp - xm) as f64 * dx)
            } else {
                0.0
            };
            let dz_dy = if yp > ym {
                (bedrock[yp * nx + ix] - bedrock[ym * nx + ix]) / ((yp - ym) as f64 * dx)
            } else {
                0.0
            };

            if h < MIN_ACTIVE_ICE_M {
                *top_lvl = 0;
                for z_out in zeta_col.iter_mut() {
                    *z_out = z;
                }
                *basal_out = BasalNodeWeights {
                    area_ds: 0.0,
                    grad_z: [dz_dx, dz_dy],
                    sliding_c: sliding_c_fn(col, z),
                };
                return;
            }

            if h >= full_thickness {
                let step = h / (layers as f64);
                for (k, z_out) in zeta_col.iter_mut().enumerate() {
                    *z_out = if k == layers {
                        z + h
                    } else {
                        z + (k as f64) * step
                    };
                }
                *top_lvl = layers as u8;
            } else {
                // Enforce minimum thickness dz_min between active adjacent layers, collapsing upper spacings to 0 (Sec. 4.2)
                let mut m = 1usize;
                for (k, z_out) in zeta_col.iter_mut().enumerate() {
                    let offset = ((k as f64) * dz_min).min(h);
                    *z_out = z + offset;
                    if k > 0 && offset > ((k - 1) as f64) * dz_min + 1.0e-9 {
                        m = k;
                    }
                }
                *top_lvl = m.min(layers) as u8;
            }

            // Boundary nodes at domain perimeter remain open outflow (no artificial wall freeze)
            let area_factor = (1.0 + dz_dx * dz_dx + dz_dy * dz_dy).sqrt();
            *basal_out = BasalNodeWeights {
                area_ds: dx * dx * area_factor,
                grad_z: [dz_dx, dz_dy],
                sliding_c: sliding_c_fn(col, z),
            };
        };

        if n_cols >= PAR_CELL_THRESHOLD {
            self.zeta
                .par_chunks_mut(levels)
                .zip(self.top_free_level.par_iter_mut())
                .zip(self.basal.par_iter_mut())
                .enumerate()
                .for_each(|(col, ((zeta_col, top_lvl), basal_out))| {
                    build_col(col, zeta_col, top_lvl, basal_out);
                });
        } else {
            for col in 0..n_cols {
                build_col(
                    col,
                    &mut self.zeta[col * levels..(col + 1) * levels],
                    &mut self.top_free_level[col],
                    &mut self.basal[col],
                );
            }
        }

        self.active_columns = self.top_free_level.iter().filter(|&&lvl| lvl > 0).count();

        if nx < 2 || ny < 2 {
            return;
        }

        // 2. Precompute 3D hexahedral cell volumes, surface slopes, and chain-rule derivative weights
        let cells_x = nx - 1;
        let n_horiz_cells = cells_x * (ny - 1);
        let zeta = &self.zeta;
        let top_free = &self.top_free_level;

        let build_cell_column = |hcell: usize, col_cells: &mut [HexCellWeights]| {
            let cx = hcell % cells_x;
            let cy = hcell / cells_x;

            let c00 = cy * nx + cx;
            let c10 = c00 + 1;
            let c01 = c00 + nx;
            let c11 = c01 + 1;

            // A 3D glacier hexahedron belongs to the ice volume V iff all 4 corner columns carry active ice;
            // otherwise bare rock valley walls / nunataks (h = 0, z_rock > s_ice) would be misinterpreted
            // as steep ice-surface gradients grad(s).
            if top_free[c00] == 0 || top_free[c10] == 0 || top_free[c01] == 0 || top_free[c11] == 0 {
                for cell in col_cells.iter_mut() {
                    *cell = HexCellWeights::default();
                }
                return;
            }

            // Ice surface s = z + h is stored at the top vertex level `k = layers`
            let s00 = zeta[c00 * levels + layers];
            let s10 = zeta[c10 * levels + layers];
            let s01 = zeta[c01 * levels + layers];
            let s11 = zeta[c11 * levels + layers];

            let ds_dx = 0.5 * ((s10 - s00) + (s11 - s01)) / dx;
            let ds_dy = 0.5 * ((s01 - s00) + (s11 - s10)) / dx;
            let grad_s = [ds_dx, ds_dy];

            for (k, cell_out) in col_cells.iter_mut().enumerate() {
                // 8 corner elevations: index `(gamma << 2) | (beta << 1) | alpha`
                let zb00 = zeta[c00 * levels + k];
                let zb10 = zeta[c10 * levels + k];
                let zb01 = zeta[c01 * levels + k];
                let zb11 = zeta[c11 * levels + k];

                let zt00 = zeta[c00 * levels + k + 1];
                let zt10 = zeta[c10 * levels + k + 1];
                let zt01 = zeta[c01 * levels + k + 1];
                let zt11 = zeta[c11 * levels + k + 1];

                // c_t = a_x o a_y o d_z o zeta
                let ct = 0.25 * ((zt00 - zb00) + (zt10 - zb10) + (zt01 - zb01) + (zt11 - zb11));
                if ct <= 1.0e-6 {
                    // Collapsed upper cell: zero volume, zero energy contribution
                    *cell_out = HexCellWeights::default();
                    continue;
                }

                // f_a at bottom face (gamma = 0) and top face (gamma = 1):
                // f_a = sqrt(dx^2 + (a_x o d_y o zeta)^2) * sqrt(dx^2 + (a_y o d_x o zeta)^2)
                let dy_zb = 0.5 * ((zb01 - zb00) + (zb11 - zb10));
                let dx_zb = 0.5 * ((zb10 - zb00) + (zb11 - zb01));
                let fa_b = (dx * dx + dy_zb * dy_zb).sqrt() * (dx * dx + dx_zb * dx_zb).sqrt();

                let dy_zt = 0.5 * ((zt01 - zt00) + (zt11 - zt10));
                let dx_zt = 0.5 * ((zt10 - zt00) + (zt11 - zt01));
                let fa_t = (dx * dx + dy_zt * dy_zt).sqrt() * (dx * dx + dx_zt * dx_zt).sqrt();

                let cv = 0.5 * (fa_b + fa_t) * ct;

                // Effective denominator thickness guarded by 0.25 * dz_min at glacier margins where 1..3 corners taper to 0
                let ct_eff = ct.max(0.25 * dz_min);
                let inv_4dx = 0.25 / dx;
                let inv_4ct = 0.25 / ct_eff;

                // Mid-layer horizontal slopes of zeta:
                // d_x u = (d_x o a_y o a_z o u) / dx - (d_z u) * ((d_x o a_y o a_z o zeta) / dx)
                // which equals Appendix A Eqn. (9) with exact translational & chain-rule invariance!
                let dzeta_dx = 0.5 * (dx_zb + dx_zt) / dx;
                let dzeta_dy = 0.5 * (dy_zb + dy_zt) / dx;

                let mut wx = [0.0; 8];
                let mut wy = [0.0; 8];
                let mut wz = [0.0; 8];

                for gamma in 0..2usize {
                    let sgn_z = if gamma == 1 { 1.0 } else { -1.0 };
                    let wz_val = sgn_z * inv_4ct;
                    for beta in 0..2usize {
                        let sgn_y = if beta == 1 { 1.0 } else { -1.0 };
                        for alpha in 0..2usize {
                            let sgn_x = if alpha == 1 { 1.0 } else { -1.0 };
                            let idx = (gamma << 2) | (beta << 1) | alpha;
                            wz[idx] = wz_val;
                            wx[idx] = sgn_x * inv_4dx - wz_val * dzeta_dx;
                            wy[idx] = sgn_y * inv_4dx - wz_val * dzeta_dy;
                        }
                    }
                }

                *cell_out = HexCellWeights {
                    volume: cv,
                    ct_eff,
                    grad_s,
                    wx,
                    wy,
                    wz,
                };
            }
        };

        if n_horiz_cells * layers >= PAR_CELL_THRESHOLD {
            self.cells
                .par_chunks_mut(layers)
                .enumerate()
                .for_each(|(hcell, col_cells)| build_cell_column(hcell, col_cells));
        } else {
            for hcell in 0..n_horiz_cells {
                build_cell_column(hcell, &mut self.cells[hcell * layers..(hcell + 1) * layers]);
            }
        }

        // Deactivate any isolated ice column that does not participate in at least one positive-volume
        // 3D hexahedron so every free DOF in the 3D Blatter solve has strictly positive viscous stiffness.
        let mut has_hex = vec![false; n_cols];
        for cy in 0..(ny - 1) {
            for cx in 0..cells_x {
                let hcell = cy * cells_x + cx;
                if self.cells[hcell * layers].volume > 0.0 {
                    let c00 = cy * nx + cx;
                    has_hex[c00] = true;
                    has_hex[c00 + 1] = true;
                    has_hex[c00 + nx] = true;
                    has_hex[c00 + nx + 1] = true;
                }
            }
        }
        for col in 0..n_cols {
            if self.top_free_level[col] > 0 && !has_hex[col] {
                self.top_free_level[col] = 0;
                self.basal[col].area_ds = 0.0;
            }
        }
        self.active_columns = self.top_free_level.iter().filter(|&&lvl| lvl > 0).count();
    }

    /// Enforce collapsed-layer and ice-free boundary constraints in-place on a 3D velocity buffer
    /// `u` of length `nx * ny * (layers + 1)`.
    pub fn project_velocity_constraints(&self, u: &mut [[f64; 2]]) {
        let levels = self.layers + 1;
        assert_eq!(u.len(), self.nx * self.ny * levels);

        let apply_col = |(col, u_col): (usize, &mut [[f64; 2]])| {
            let m = self.top_free_level[col] as usize;
            if m == 0 {
                for v in u_col.iter_mut() {
                    *v = [0.0, 0.0];
                }
            } else if m < self.layers {
                let u_top = u_col[m];
                for v in &mut u_col[(m + 1)..levels] {
                    *v = u_top;
                }
            }
        };

        if self.nx * self.ny >= PAR_CELL_THRESHOLD {
            u.par_chunks_mut(levels).enumerate().for_each(apply_col);
        } else {
            u.chunks_mut(levels).enumerate().for_each(apply_col);
        }
    }

    /// Project an adjoint gradient buffer `grad` onto the constrained subspace:
    ///- Ice-free columns (`m == 0`) have zero gradient.
    ///- Collapsed upper vertices (`k > m`) accumulate their gradient onto the master free vertex `m`,
    ///  and are then copied/zeroed consistently so constrained steps maintain `u_k == u_m`.
    pub fn project_gradient_constraints(&self, grad: &mut [[f64; 2]]) {
        let levels = self.layers + 1;
        assert_eq!(grad.len(), self.nx * self.ny * levels);

        let apply_col = |(col, g_col): (usize, &mut [[f64; 2]])| {
            let m = self.top_free_level[col] as usize;
            if m == 0 {
                for g in g_col.iter_mut() {
                    *g = [0.0, 0.0];
                }
            } else if m < self.layers {
                let mut sum_x = g_col[m][0];
                let mut sum_y = g_col[m][1];
                for g in &g_col[(m + 1)..levels] {
                    sum_x += g[0];
                    sum_y += g[1];
                }
                g_col[m] = [sum_x, sum_y];
                // Set collapsed slave gradients identical to master `m` ONLY if step updates all indices,
                // OR zero them and re-project velocity after updates.Wait: if L-BFGS inner product `<s, y>`
                // sums over `0..u.len()`, keeping `g_col[k > m] = [0.0, 0.0]` while `g_col[m]` holds the total
                // chain-rule derivative `dE / du_m = sum_{k=m..layers} dE / du_k` ensures `<g, d>` is the EXACT
                // directional derivative!
                for g in &mut g_col[(m + 1)..levels] {
                    *g = [0.0, 0.0];
                }
            }
        };

        if self.nx * self.ny >= PAR_CELL_THRESHOLD {
            grad.par_chunks_mut(levels).enumerate().for_each(apply_col);
        } else {
            grad.chunks_mut(levels).enumerate().for_each(apply_col);
        }
    }

    /// Extract basal velocity `u_s = u_{k=0}` and thickness-averaged horizontal velocity `u_bar`
    /// (`(1 / h) * integral_z^{z+h} u(zeta) dzeta`) for every 3D-active grid cell `(ix, iy)`.
    /// Isolated 1-cell summit snow patches (`top_free_level == 0` while `basal_out` was pre-seeded
    /// by `solve_sia`) retain their SIA downhill velocity so snow sheds naturally into cirques.
    pub fn extract_velocities(
        &self,
        u: &[[f64; 2]],
        basal_out: &mut [[f64; 2]],
        depth_avg_out: &mut [[f64; 2]],
    ) {
        let n_cols = self.nx * self.ny;
        let levels = self.layers + 1;
        assert_eq!(u.len(), n_cols * levels);
        assert_eq!(basal_out.len(), n_cols);
        assert_eq!(depth_avg_out.len(), n_cols);

        let extract_col = |col: usize, b_out: &mut [f64; 2], avg_out: &mut [f64; 2]| {
            if self.top_free_level[col] == 0 {
                // Keep pre-populated SIA velocity if this is an isolated 1-cell snow patch,
                // otherwise it is already [0.0, 0.0] for ice-free cells.
                return;
            }
            let base = col * levels;
            *b_out = u[base];

            let z_bottom = self.zeta[base];
            let z_top = self.zeta[base + self.layers];
            let h = z_top - z_bottom;
            if h <= MIN_ACTIVE_ICE_M {
                *avg_out = u[base];
                return;
            }

            let mut int_ux = 0.0;
            let mut int_uy = 0.0;
            for k in 0..self.layers {
                let dz = self.zeta[base + k + 1] - self.zeta[base + k];
                if dz > 0.0 {
                    int_ux += 0.5 * (u[base + k][0] + u[base + k + 1][0]) * dz;
                    int_uy += 0.5 * (u[base + k][1] + u[base + k + 1][1]) * dz;
                }
            }
            *avg_out = [int_ux / h, int_uy / h];
        };

        if n_cols >= PAR_CELL_THRESHOLD {
            basal_out
                .par_iter_mut()
                .zip(depth_avg_out.par_iter_mut())
                .enumerate()
                .for_each(|(col, (b_out, avg_out))| extract_col(col, b_out, avg_out));
        } else {
            for col in 0..n_cols {
                extract_col(col, &mut basal_out[col], &mut depth_avg_out[col]);
            }
        }
    }
}
