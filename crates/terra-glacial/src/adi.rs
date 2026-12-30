use rayon::prelude::*;

const PAR_THRESHOLD: usize = 2048;

/// Pre-allocated workspace for Section 6.4 Peaceman–Rachford Alternating Direction Implicit (ADI)
/// hill-slope diffusion (`dz / dt = k_h * Laplacian(z)`), restricted to unshielded cells
/// where ice thickness `h <= ice_shield_threshold` (3 m).
pub struct AdiHillslopeWorkspace {
    nx: usize,
    ny: usize,
    half_z: Vec<f64>,
    transposed_in: Vec<f64>,
    transposed_mask: Vec<bool>,
    transposed_out: Vec<f64>,
    unshielded: Vec<bool>,
}

impl AdiHillslopeWorkspace {
    pub fn new(nx: usize, ny: usize) -> Self {
        let n = nx * ny;
        Self {
            nx,
            ny,
            half_z: vec![0.0; n],
            transposed_in: vec![0.0; n],
            transposed_mask: vec![false; n],
            transposed_out: vec![0.0; n],
            unshielded: vec![true; n],
        }
    }

    /// Advance `bedrock` by `dt` under masked linear diffusion `dz/dt = div(D * grad(z))`
    /// with zero-flux Neumann boundaries at domain edges and across subglacial (`h > ice_shield`) margins.
    ///
    /// Properties:
    /// - Unconditionally stable for arbitrarily large `k_h * dt / dx^2`.
    /// - Subglacial shielded cells (`h > ice_shield`) remain bit-identical.
    /// - Total bedrock mass across unshielded cells is conserved to machine precision.
    pub fn step_diffusion(
        &mut self,
        k_hillslope: f64,
        dt: f64,
        dx: f64,
        ice_shield_threshold: f64,
        ice: &[f64],
        bedrock: &mut [f64],
    ) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        assert_eq!(ice.len(), n);
        assert_eq!(bedrock.len(), n);

        if k_hillslope <= 0.0 || dt <= 0.0 || nx < 2 || ny < 2 {
            return;
        }

        // Full-step directional Fourier ratio r = k_h * dt / dx^2 for L-stable Locally One-Dimensional (LOD)
        // implicit ADI splitting: `(I - r * D_xx) z* = z^n`, `(I - r * D_yy) z^{n+1} = z*`.
        // Unlike Crank-Nicolson ADI (whose Nyquist factor -> +1 as r -> inf), LOD implicit ADI is
        // strictly L-stable, maximum-principle preserving, oscillation-free at all r > 0, and conserves
        // total unshielded mass to machine precision.
        let r = k_hillslope * dt / (dx * dx);
        if r <= 1.0e-15 {
            return;
        }

        for i in 0..n {
            self.unshielded[i] = ice[i] <= ice_shield_threshold;
        }

        // --- Sweep 1: Implicit in X (`bedrock -> half_z`) ---
        {
            let z_in: &[f64] = bedrock;
            let mask: &[bool] = &self.unshielded;

            let solve_x_row = |iy: usize, row_out: &mut [f64]| {
                let mut c_prime = vec![0.0_f64; nx];
                let mut d_prime = vec![0.0_f64; nx];

                for ix in 0..nx {
                    let idx = iy * nx + ix;
                    if !mask[idx] {
                        row_out[ix] = z_in[idx];
                        c_prime[ix] = 0.0;
                        d_prime[ix] = z_in[idx];
                        continue;
                    }

                    let rhs = z_in[idx];

                    // Implicit X tridiagonal coefficients: `a * z_{ix-1} + b * z_{ix} + c * z_{ix+1} = rhs`
                    let active_left = ix > 0 && mask[idx - 1];
                    let active_right = ix + 1 < nx && mask[idx + 1];
                    let a = if active_left { -r } else { 0.0 };
                    let c = if active_right { -r } else { 0.0 };
                    let b = 1.0 - a - c; // strictly >= 1.0

                    if ix == 0 || !active_left {
                        c_prime[ix] = c / b;
                        d_prime[ix] = rhs / b;
                    } else {
                        let denom = b - a * c_prime[ix - 1];
                        c_prime[ix] = c / denom;
                        d_prime[ix] = (rhs - a * d_prime[ix - 1]) / denom;
                    }
                }

                // Back-substitution
                row_out[nx - 1] = d_prime[nx - 1];
                for ix in (0..(nx - 1)).rev() {
                    row_out[ix] = d_prime[ix] - c_prime[ix] * row_out[ix + 1];
                }
            };

            if n >= PAR_THRESHOLD {
                self.half_z
                    .par_chunks_mut(nx)
                    .enumerate()
                    .for_each(|(iy, row_out)| solve_x_row(iy, row_out));
            } else {
                for (iy, row_out) in self.half_z.chunks_mut(nx).enumerate() {
                    solve_x_row(iy, row_out);
                }
            }
        }

        // Transpose `half_z` and `unshielded` to `(nx rows of length ny)` so Sweep 2 is contiguous
        for iy in 0..ny {
            for ix in 0..nx {
                let src = iy * nx + ix;
                let dst = ix * ny + iy;
                self.transposed_in[dst] = self.half_z[src];
                self.transposed_mask[dst] = self.unshielded[src];
            }
        }

        // --- Sweep 2: Implicit in Y (on transposed layout `ix * ny + iy`) ---
        {
            let z_t: &[f64] = &self.transposed_in;
            let mask_t: &[bool] = &self.transposed_mask;

            let solve_y_col = |ix: usize, col_out: &mut [f64]| {
                let mut c_prime = vec![0.0_f64; ny];
                let mut d_prime = vec![0.0_f64; ny];

                for iy in 0..ny {
                    let t_idx = ix * ny + iy;
                    if !mask_t[t_idx] {
                        col_out[iy] = z_t[t_idx];
                        c_prime[iy] = 0.0;
                        d_prime[iy] = z_t[t_idx];
                        continue;
                    }

                    let rhs = z_t[t_idx];

                    let active_down = iy > 0 && mask_t[t_idx - 1];
                    let active_up = iy + 1 < ny && mask_t[t_idx + 1];
                    let a = if active_down { -r } else { 0.0 };
                    let c = if active_up { -r } else { 0.0 };
                    let b = 1.0 - a - c;

                    if iy == 0 || !active_down {
                        c_prime[iy] = c / b;
                        d_prime[iy] = rhs / b;
                    } else {
                        let denom = b - a * c_prime[iy - 1];
                        c_prime[iy] = c / denom;
                        d_prime[iy] = (rhs - a * d_prime[iy - 1]) / denom;
                    }
                }

                col_out[ny - 1] = d_prime[ny - 1];
                for iy in (0..(ny - 1)).rev() {
                    col_out[iy] = d_prime[iy] - c_prime[iy] * col_out[iy + 1];
                }
            };

            if n >= PAR_THRESHOLD {
                self.transposed_out
                    .par_chunks_mut(ny)
                    .enumerate()
                    .for_each(|(ix, col_out)| solve_y_col(ix, col_out));
            } else {
                for (ix, col_out) in self.transposed_out.chunks_mut(ny).enumerate() {
                    solve_y_col(ix, col_out);
                }
            }
        }

        // Transpose back into `bedrock`
        for ix in 0..nx {
            for iy in 0..ny {
                bedrock[iy * nx + ix] = self.transposed_out[ix * ny + iy];
            }
        }
    }
}
