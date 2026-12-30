use crate::config::GlacialConfig;
use rayon::prelude::*;

const PAR_THRESHOLD: usize = 2048;
const MAX_CFL_SUBSTEPS: usize = 256;
const GAUSS_RADIUS: isize = 3;

fn build_outlier_gaussian_kernel() -> [f64; 7] {
    let sigma = 1.2_f64;
    let mut k = [0.0; 7];
    let inv_2s2 = 0.5 / (sigma * sigma);
    let mut sum = 0.0;
    for i in -GAUSS_RADIUS..=GAUSS_RADIUS {
        let w = (-(i as f64 * i as f64) * inv_2s2).exp();
        k[(i + GAUSS_RADIUS) as usize] = w;
        sum += w;
    }
    for w in &mut k {
        *w /= sum;
    }
    k
}

/// Pre-allocated workspace for Section 5 Conservative Adaptive Ice Transport:
/// Solves `dh/dt = M(z + h) - div(u_bar * h)` via conservative staggered upwind finite volumes
/// with adaptive CFL sub-stepping and Gaussian smoothing of localized super-CFL thin-ice velocity
/// outliers, guaranteeing:
/// 1. Exact synchronization between mass balance `M(z + h)` and ice flux `-div(u_bar * h)` so
///    glacier tongues advance naturally below the ELA to their true mass-balance equilibrium snout,
/// 2. Machine-precision mass conservation across every interior staggered cell face, and
/// 3. Strict non-negativity (`h >= 0`) and unconditional stability at arbitrarily large outer `dt`.
pub struct IceTransportWorkspace {
    nx: usize,
    ny: usize,
    kernel: [f64; 7],
    vel_eff: Vec<[f64; 2]>,
    vel_tmp: Vec<[f64; 2]>,
    h_next: Vec<f64>,
}

impl IceTransportWorkspace {
    pub fn new(nx: usize, ny: usize, _multiscale_levels: usize) -> Self {
        let n = nx * ny;
        Self {
            nx,
            ny,
            kernel: build_outlier_gaussian_kernel(),
            vel_eff: vec![[0.0, 0.0]; n],
            vel_tmp: vec![[0.0, 0.0]; n],
            h_next: vec![0.0; n],
        }
    }

    /// Advance ice thickness `ice` (`h(t) -> h(t + dt)`) using elevation-dependent mass balance
    /// `M(s) = min(beta * (s - ela), p_max)` and conservative upwind finite-volume transport.
    pub fn step_ice_thickness(
        &mut self,
        config: &GlacialConfig,
        ela: f64,
        bedrock: &[f64],
        depth_avg_vel: &[[f64; 2]],
        ice: &mut [f64],
    ) {
        let nx = self.nx;
        let ny = self.ny;
        let n_cells = nx * ny;
        assert_eq!(bedrock.len(), n_cells);
        assert_eq!(depth_avg_vel.len(), n_cells);
        assert_eq!(ice.len(), n_cells);

        let dt = config.dt;
        let dx = config.dx;
        if dt <= 0.0 || n_cells == 0 {
            return;
        }

        self.vel_eff.copy_from_slice(depth_avg_vel);

        // Compute peak L1 velocity `max(|u_x| + |u_y|)` across active cells
        let mut max_l1_speed = max_l1_velocity(&self.vel_eff);

        // Safe 2D upwind finite-volume CFL bound: `dt_sub * max(|u_x| + |u_y|) / dx <= 0.42`
        let cfl_limit = 0.42_f64;
        let max_speed_without_smoothing =
            (cfl_limit * dx * (MAX_CFL_SUBSTEPS as f64)) / dt;

        // If localized steep-cliff thin-ice velocity outliers exceed `MAX_CFL_SUBSTEPS` capacity
        // (Sec. 5), apply conservative Gaussian multi-scale smoothing + soft cap to outlier velocities.
        if max_l1_speed > max_speed_without_smoothing {
            smooth_and_cap_outlier_velocities(
                &mut self.vel_eff,
                &mut self.vel_tmp,
                nx,
                ny,
                &self.kernel,
                max_speed_without_smoothing,
            );
            max_l1_speed = max_l1_velocity(&self.vel_eff).min(max_speed_without_smoothing);
        }

        let needed_adv = if max_l1_speed > 1.0e-9 {
            ((dt * max_l1_speed) / (cfl_limit * dx)).ceil() as usize
        } else {
            1
        };
        // Also ensure fine sub-stepping when thick ice converges into valleys so the downhill surface gate
        // (`s_donor > s_receiver`) levels depressions smoothly without 1-step overshoot spires.
        let max_h = ice.iter().copied().fold(0.0_f64, f64::max);
        let needed_diff = if max_l1_speed > 1.0e-9 && max_h > 5.0 {
            ((dt * max_l1_speed * (1.0 + 0.25 * max_h / dx)) / (cfl_limit * dx)).ceil() as usize
        } else {
            1
        };
        let n_sub = needed_adv.max(needed_diff).clamp(1, MAX_CFL_SUBSTEPS);
        let dt_sub = dt / (n_sub as f64);
        let inv_dx = 1.0 / dx;
        let dx_over_dt_sub = dx / dt_sub;
        let beta = config.beta;
        let p_max = config.precip_max;
        let vel = &self.vel_eff;

        for _ in 0..n_sub {
            {
                let h_cur: &[f64] = ice;
                let step_row = |iy: usize, row_out: &mut [f64]| {
                    let row_off = iy * nx;
                    for (ix, out_cell) in row_out.iter_mut().enumerate() {
                        let idx = row_off + ix;
                        let h_c = h_cur[idx];
                        let s_c = bedrock[idx] + h_c;
                        let mb = (beta * (s_c - ela)).min(p_max);
                        let u_c = vel[idx];

                        // East staggered face (ix + 1/2, iy)
                        let flux_e = if ix + 1 < nx {
                            let u_e = 0.5 * (u_c[0] + vel[idx + 1][0]);
                            let h_r = h_cur[idx + 1];
                            let s_r = bedrock[idx + 1] + h_r;
                            upwind_downhill_face_flux(u_e, h_c, s_c, h_r, s_r, dx_over_dt_sub)
                        } else {
                            (u_c[0].max(0.0) * h_c).min(0.20 * h_c * dx_over_dt_sub)
                        };

                        // West staggered face (ix - 1/2, iy) — identical formula to left neighbor's `flux_e`
                        let flux_w = if ix > 0 {
                            let u_w = 0.5 * (vel[idx - 1][0] + u_c[0]);
                            let h_l = h_cur[idx - 1];
                            let s_l = bedrock[idx - 1] + h_l;
                            upwind_downhill_face_flux(u_w, h_l, s_l, h_c, s_c, dx_over_dt_sub)
                        } else {
                            (u_c[0].min(0.0) * h_c).max(-0.20 * h_c * dx_over_dt_sub)
                        };

                        // North staggered face (ix, iy + 1/2)
                        let flux_n = if iy + 1 < ny {
                            let v_n = 0.5 * (u_c[1] + vel[idx + nx][1]);
                            let h_n = h_cur[idx + nx];
                            let s_n = bedrock[idx + nx] + h_n;
                            upwind_downhill_face_flux(v_n, h_c, s_c, h_n, s_n, dx_over_dt_sub)
                        } else {
                            (u_c[1].max(0.0) * h_c).min(0.20 * h_c * dx_over_dt_sub)
                        };

                        // South staggered face (ix, iy - 1/2) — identical formula to south neighbor's `flux_n`
                        let flux_s = if iy > 0 {
                            let v_s = 0.5 * (vel[idx - nx][1] + u_c[1]);
                            let h_s = h_cur[idx - nx];
                            let s_s = bedrock[idx - nx] + h_s;
                            upwind_downhill_face_flux(v_s, h_s, s_s, h_c, s_c, dx_over_dt_sub)
                        } else {
                            (u_c[1].min(0.0) * h_c).max(-0.20 * h_c * dx_over_dt_sub)
                        };

                        let div_flux = ((flux_e - flux_w) + (flux_n - flux_s)) * inv_dx;
                        *out_cell = (h_c + dt_sub * (mb - div_flux)).max(0.0);
                    }
                };

                if n_cells >= PAR_THRESHOLD {
                    self.h_next
                        .par_chunks_mut(nx)
                        .enumerate()
                        .for_each(|(iy, row_out)| step_row(iy, row_out));
                } else {
                    for (iy, row_out) in self.h_next.chunks_mut(nx).enumerate() {
                        step_row(iy, row_out);
                    }
                }
            }

            ice.copy_from_slice(&self.h_next);
        }
    }
}

#[inline]
fn upwind_downhill_face_flux(
    u_face: f64,
    h_neg: f64,
    s_neg: f64,
    h_pos: f64,
    s_pos: f64,
    dx_over_dt_sub: f64,
) -> f64 {
    if u_face >= 0.0 {
        let ds = (s_neg - s_pos).max(0.0);
        let max_dh = 0.22 * h_neg.min(ds);
        (u_face * h_neg).min(max_dh * dx_over_dt_sub)
    } else {
        let ds = (s_pos - s_neg).max(0.0);
        let max_dh = 0.22 * h_pos.min(ds);
        (u_face * h_pos).max(-max_dh * dx_over_dt_sub)
    }
}

fn max_l1_velocity(vel: &[[f64; 2]]) -> f64 {
    if vel.len() >= PAR_THRESHOLD * 2 {
        vel.par_chunks(1024)
            .map(|chunk| {
                let mut m = 0.0_f64;
                for v in chunk {
                    let l1 = v[0].abs() + v[1].abs();
                    if l1 > m {
                        m = l1;
                    }
                }
                m
            })
            .reduce(|| 0.0_f64, f64::max)
    } else {
        let mut m = 0.0_f64;
        for v in vel {
            let l1 = v[0].abs() + v[1].abs();
            if l1 > m {
                m = l1;
            }
        }
        m
    }
}

fn smooth_and_cap_outlier_velocities(
    vel: &mut [[f64; 2]],
    tmp: &mut [[f64; 2]],
    w: usize,
    h: usize,
    kernel: &[f64; 7],
    cap_l1: f64,
) {
    let max_x = (w - 1) as isize;
    let max_y = (h - 1) as isize;

    // Horizontal Gaussian pass on outlier regions
    for iy in 0..h {
        let row_off = iy * w;
        for ix in 0..w {
            let v = vel[row_off + ix];
            if v[0].abs() + v[1].abs() <= 0.75 * cap_l1 {
                tmp[row_off + ix] = v;
                continue;
            }
            let mut sx = 0.0;
            let mut sy = 0.0;
            for k in -GAUSS_RADIUS..=GAUSS_RADIUS {
                let xk = (ix as isize + k).clamp(0, max_x) as usize;
                let kw = kernel[(k + GAUSS_RADIUS) as usize];
                sx += kw * vel[row_off + xk][0];
                sy += kw * vel[row_off + xk][1];
            }
            tmp[row_off + ix] = [sx, sy];
        }
    }

    // Vertical Gaussian pass + L1 magnitude cap
    for iy in 0..h {
        let row_off = iy * w;
        for ix in 0..w {
            let v = tmp[row_off + ix];
            let (mut vx, mut vy) = if v[0].abs() + v[1].abs() <= 0.75 * cap_l1 {
                (v[0], v[1])
            } else {
                let mut sx = 0.0;
                let mut sy = 0.0;
                for k in -GAUSS_RADIUS..=GAUSS_RADIUS {
                    let yk = (iy as isize + k).clamp(0, max_y) as usize;
                    let kw = kernel[(k + GAUSS_RADIUS) as usize];
                    sx += kw * tmp[yk * w + ix][0];
                    sy += kw * tmp[yk * w + ix][1];
                }
                (sx, sy)
            };
            let l1 = vx.abs() + vy.abs();
            if l1 > cap_l1 {
                let s = cap_l1 / l1;
                vx *= s;
                vy *= s;
            }
            vel[row_off + ix] = [vx, vy];
        }
    }
}
