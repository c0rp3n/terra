use crate::config::GlacialConfig;
use rayon::prelude::*;

const PAR_THRESHOLD: usize = 2048;

/// Fast, high-accuracy Gaussian error function `erf(x)` (Abramowitz & Stegun 7.1.26, max error `< 1.5e-7`).
#[inline]
pub fn erf_approx(x: f64) -> f64 {
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    let t = 1.0 / (1.0 + 0.3275911 * ax);
    let poly = t
        * (0.254829592
            + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    sign * (1.0 - poly * (-ax * ax).exp())
}

/// Compute downward bedrock gradient components `(dz_dx, dz_dy)` at `(ix, iy)`:
/// As specified in Cordonnier et al. (2023) Sec. 6.1 & Sec. 6.2, the `x` and `y` components of the
/// bedrock gradient are chosen in the steepest downward directions along `x` and `y` respectively,
/// eliminating grid aliasing artifacts in quarrying, fluvial, and debris-flow erosion.
///
/// Note on sign convention for vector `nabla z`:
/// When `z(ix + 1) < z(ix)`, elevation decreases in `+x`, so `dz/dx = (z(ix + 1) - z(ix)) / dx < 0`.
/// When `z(ix - 1) < z(ix)` is steeper downward, elevation decreases in `-x` (increases in `+x`),
/// so `dz/dx = (z(ix) - z(ix - 1)) / dx > 0`.
/// Thus `-u_s . nabla z > 0` whenever `u_s` flows *downhill* along the lee slope (lee-side plucking!),
/// matching `Q(u_s, nabla z) = 0.5 * (erf(-(u_s . nabla z) / (0.4 * ||u_s||)) + 1)` in Sec. 6.1!
#[inline]
pub fn downward_bedrock_gradient_and_floor(
    bedrock: &[f64],
    nx: usize,
    ny: usize,
    ix: usize,
    iy: usize,
    dx: f64,
) -> ([f64; 2], f64) {
    let idx = iy * nx + ix;
    let z_c = bedrock[idx];
    let inv_dx = 1.0 / dx;
    let mut lowest_neighbor = z_c;

    // X downward component
    let drop_west = if ix > 0 {
        let zw = bedrock[idx - 1];
        lowest_neighbor = lowest_neighbor.min(zw);
        (z_c - zw).max(0.0)
    } else {
        0.0
    };
    let drop_east = if ix + 1 < nx {
        let ze = bedrock[idx + 1];
        lowest_neighbor = lowest_neighbor.min(ze);
        (z_c - ze).max(0.0)
    } else {
        0.0
    };
    let dz_dx = if drop_east >= drop_west && drop_east > 0.0 {
        -drop_east * inv_dx
    } else if drop_west > 0.0 {
        drop_west * inv_dx
    } else {
        0.0
    };

    // Y downward component
    let drop_south = if iy > 0 {
        let zs = bedrock[idx - nx];
        lowest_neighbor = lowest_neighbor.min(zs);
        (z_c - zs).max(0.0)
    } else {
        0.0
    };
    let drop_north = if iy + 1 < ny {
        let zn = bedrock[idx + nx];
        lowest_neighbor = lowest_neighbor.min(zn);
        (z_c - zn).max(0.0)
    } else {
        0.0
    };
    let dz_dy = if drop_north >= drop_south && drop_north > 0.0 {
        -drop_north * inv_dx
    } else if drop_south > 0.0 {
        drop_south * inv_dx
    } else {
        0.0
    };

    // Also include diagonal D8 neighbors in `lowest_neighbor` and check steepest diagonal slope
    // so talus / debris-flow relaxation is rotationally isotropic without axis-aligned streaks.
    let mut gx = dz_dx;
    let mut gy = dz_dy;
    let mut max_slope_sq = gx * gx + gy * gy;
    let inv_diag = std::f64::consts::FRAC_1_SQRT_2 * inv_dx;

    for (ox, oy) in [(-1isize, -1isize), (1, -1), (-1, 1), (1, 1)] {
        let nx_i = ix as isize + ox;
        let ny_i = iy as isize + oy;
        if nx_i >= 0 && ny_i >= 0 && nx_i < nx as isize && ny_i < ny as isize {
            let zd = bedrock[(ny_i as usize) * nx + (nx_i as usize)];
            lowest_neighbor = lowest_neighbor.min(zd);
            let drop = z_c - zd;
            if drop > 0.0 {
                let diag_slope = drop * inv_diag;
                let diag_sq = diag_slope * diag_slope;
                if diag_sq > max_slope_sq {
                    max_slope_sq = diag_sq;
                    // Vector `nabla z` points uphill (opposite to downward `(ox, oy)`)
                    gx = -(ox as f64) * std::f64::consts::FRAC_1_SQRT_2 * diag_slope;
                    gy = -(oy as f64) * std::f64::consts::FRAC_1_SQRT_2 * diag_slope;
                }
            }
        }
    }

    ([gx, gy], lowest_neighbor)
}

/// Section 6.1: Apply subglacial abrasion (`-k_e ||u_s||^l`) and quarrying (`-k_q ||u_s|| Q(u_s, nabla z)`).
pub fn apply_glacial_erosion(
    config: &GlacialConfig,
    ice: &[f64],
    basal_vel: &[[f64; 2]],
    bedrock_in: &[f64],
    bedrock_out: &mut [f64],
) {
    let nx = config.nx;
    let ny = config.ny;
    let n = nx * ny;
    assert_eq!(ice.len(), n);
    assert_eq!(basal_vel.len(), n);
    assert_eq!(bedrock_in.len(), n);
    assert_eq!(bedrock_out.len(), n);

    let dt = config.dt;
    let dx = config.dx;
    let k_e = config.k_abrasion.max(0.0);
    let l_exp = config.l_abrasion;
    let k_q = config.k_quarrying.max(0.0);

    if (k_e == 0.0 && k_q == 0.0) || dt <= 0.0 {
        bedrock_out.copy_from_slice(bedrock_in);
        return;
    }

    let erode_row = |iy: usize, row_out: &mut [f64]| {
        for (ix, out_cell) in row_out.iter_mut().enumerate() {
            let idx = iy * nx + ix;
            let z_c = bedrock_in[idx];
            // Pin domain outer boundary cells or allow interior erosion only so base level stays anchored
            if ix == 0 || iy == 0 || ix == nx - 1 || iy == ny - 1 || ice[idx] <= 1.0e-3 {
                *out_cell = z_c;
                continue;
            }

            let us = basal_vel[idx];
            let raw_speed = (us[0] * us[0] + us[1] * us[1]).sqrt();
            if raw_speed <= 1.0e-8 {
                *out_cell = z_c;
                continue;
            }
            let speed = raw_speed.min(1_500.0);

            let abrasion_rate = if k_e > 0.0 {
                k_e * speed.powf(l_exp)
            } else {
                0.0
            };

            let quarrying_rate = if k_q > 0.0 {
                let (grad_z, _) =
                    downward_bedrock_gradient_and_floor(bedrock_in, nx, ny, ix, iy, dx);
                let dot = (us[0] * grad_z[0] + us[1] * grad_z[1]) * (speed / raw_speed);
                let q_factor = 0.5 * (erf_approx(-dot / (0.4 * speed)) + 1.0);
                k_q * speed * q_factor
            } else {
                0.0
            };

            let dz = (dt * (abrasion_rate + quarrying_rate)).min(0.25 * dx);
            *out_cell = z_c - dz;
        }
    };

    if n >= PAR_THRESHOLD {
        bedrock_out
            .par_chunks_mut(nx)
            .enumerate()
            .for_each(|(iy, row_out)| erode_row(iy, row_out));
    } else {
        for (iy, row_out) in bedrock_out.chunks_mut(nx).enumerate() {
            erode_row(iy, row_out);
        }
    }
}

/// Sections 6.2 & 6.3: Apply combined subaerial fluvial stream-power (`-k_f A^m ||nabla z||^n`) and
/// drainage-weighted debris-flow (`-k_df (1 + k_da A^q) max(0, ||nabla z|| - s_c)^{q'}`) erosion
/// strictly where ice thickness `h <= ice_shield_threshold` (default 3 m).
pub fn apply_fluvial_and_debris_erosion(
    config: &GlacialConfig,
    ice: &[f64],
    drainage_area: &[f64],
    bedrock_in: &[f64],
    bedrock_out: &mut [f64],
) {
    let nx = config.nx;
    let ny = config.ny;
    let n = nx * ny;
    assert_eq!(ice.len(), n);
    assert_eq!(drainage_area.len(), n);
    assert_eq!(bedrock_in.len(), n);
    assert_eq!(bedrock_out.len(), n);

    let dt = config.dt;
    let dx = config.dx;
    let h_shield = config.ice_shield_threshold;
    let k_f = config.k_fluvial.max(0.0);
    let m_exp = config.m_fluvial;
    let n_exp = config.n_fluvial;
    let k_df = config.k_debris.max(0.0);
    let k_da = config.k_debris_area.max(0.0);
    let q_exp = config.q_debris_area;
    let qp_exp = config.q_prime_debris;
    let s_c = config.critical_slope.max(0.0);

    if (k_f == 0.0 && k_df == 0.0) || dt <= 0.0 {
        bedrock_out.copy_from_slice(bedrock_in);
        return;
    }

    let erode_row = |iy: usize, row_out: &mut [f64]| {
        for (ix, out_cell) in row_out.iter_mut().enumerate() {
            let idx = iy * nx + ix;
            let z_c = bedrock_in[idx];

            // Outer boundary outlets and subglacial shielded cells (h > 3 m) are protected
            if ix == 0
                || iy == 0
                || ix == nx - 1
                || iy == ny - 1
                || ice[idx] > h_shield
            {
                *out_cell = z_c;
                continue;
            }

            let (grad_z, lowest_neighbor) =
                downward_bedrock_gradient_and_floor(bedrock_in, nx, ny, ix, iy, dx);
            let slope = (grad_z[0] * grad_z[0] + grad_z[1] * grad_z[1]).sqrt();
            if slope <= 1.0e-10 {
                *out_cell = z_c;
                continue;
            }

            let area = drainage_area[idx].max(dx * dx);

            let fluvial_rate = if k_f > 0.0 {
                k_f * area.powf(m_exp) * slope.powf(n_exp)
            } else {
                0.0
            };

            let debris_rate = if k_df > 0.0 && slope > s_c {
                k_df * (1.0 + k_da * area.powf(q_exp)) * (slope - s_c).powf(qp_exp)
            } else {
                0.0
            };

            let raw_drop = dt * (fluvial_rate + debris_rate);
            // Explicit monotonicity guard: never erode below the steepest downward neighbor in a single step
            let max_drop = (z_c - lowest_neighbor).max(0.0) * 0.95;
            *out_cell = z_c - raw_drop.min(max_drop);
        }
    };

    if n >= PAR_THRESHOLD {
        bedrock_out
            .par_chunks_mut(nx)
            .enumerate()
            .for_each(|(iy, row_out)| erode_row(iy, row_out));
    } else {
        for (iy, row_out) in bedrock_out.chunks_mut(nx).enumerate() {
            erode_row(iy, row_out);
        }
    }
}
