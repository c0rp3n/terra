use crate::types::{HashGrid, Triangle, Vec2, VecExt};
use rayon::prelude::*;
use std::f64::consts::FRAC_1_SQRT_2;

const BAND_ROWS: usize = 32;
const PAR_PIXEL_THRESHOLD: usize = 4096;

pub fn rasterize_triangle(
    width: usize,
    height: usize,
    tri: &Triangle,
    points: &[Vec2],
) -> Vec<(usize, usize)> {
    let mut pixels = Vec::new();

    let p0 = &points[tri.v0];
    let p1 = &points[tri.v1];
    let p2 = &points[tri.v2];

    let min_x = p0[0].min(p1[0]).min(p2[0]).max(0.0) as usize;
    let max_x = (p0[0].max(p1[0]).max(p2[0]).ceil() as usize + 1).min(width);
    let min_y = p0[1].min(p1[1]).min(p2[1]).max(0.0) as usize;
    let max_y = (p0[1].max(p1[1]).max(p2[1]).ceil() as usize + 1).min(height);

    for y in min_y..max_y {
        for x in min_x..max_x {
            let p = Vec2::new(x as f64, y as f64);
            if Triangle::point_within(p0, p1, p2, &p) {
                pixels.push((x, y));
            }
        }
    }

    pixels
}

#[derive(Clone, Copy)]
struct TriBounds {
    tri_idx: usize,
    min_px: usize,
    max_px: usize,
    min_py: usize,
    max_py: usize,
}

/// Rasterize scalar vertex `values` (e.g. `heights`) from a Delaunay mesh over
/// `[0, domain_width] x [0, domain_height]` onto a `raster_width x raster_height` DEM
/// using exact barycentric interpolation (Cordonnier et al. 2016, Sec. 6.2 Method 1).
pub fn rasterize_barycentric(
    points: &[Vec2],
    triangles: &[Triangle],
    values: &[f64],
    domain_width: f64,
    domain_height: f64,
    raster_width: usize,
    raster_height: usize,
) -> Vec<f64> {
    assert_eq!(points.len(), values.len());
    let total_pixels = raster_width * raster_height;
    if total_pixels == 0 {
        return Vec::new();
    }

    let mut grid = vec![0.0; total_pixels];
    let mut covered = vec![false; total_pixels];

    let scale_x = (raster_width.saturating_sub(1).max(1)) as f64 / domain_width.max(1e-9);
    let scale_y = (raster_height.saturating_sub(1).max(1)) as f64 / domain_height.max(1e-9);
    let inv_scale_x = 1.0 / scale_x;
    let inv_scale_y = 1.0 / scale_y;

    let compute_bounds = |(tri_idx, tri): (usize, &Triangle)| -> TriBounds {
        let p0 = &points[tri.v0];
        let p1 = &points[tri.v1];
        let p2 = &points[tri.v2];

        let min_px = (p0[0].min(p1[0]).min(p2[0]) * scale_x)
            .floor()
            .max(0.0) as usize;
        let max_px = ((p0[0].max(p1[0]).max(p2[0]) * scale_x).ceil() as usize)
            .min(raster_width - 1);
        let min_py = (p0[1].min(p1[1]).min(p2[1]) * scale_y)
            .floor()
            .max(0.0) as usize;
        let max_py = ((p0[1].max(p1[1]).max(p2[1]) * scale_y).ceil() as usize)
            .min(raster_height - 1);

        TriBounds {
            tri_idx,
            min_px,
            max_px,
            min_py,
            max_py,
        }
    };

    if total_pixels >= PAR_PIXEL_THRESHOLD && raster_height > BAND_ROWS {
        let tri_bounds: Vec<TriBounds> = if triangles.len() >= 1024 {
            triangles
                .par_iter()
                .enumerate()
                .map(compute_bounds)
                .collect()
        } else {
            triangles.iter().enumerate().map(compute_bounds).collect()
        };

        let num_bands = raster_height.div_ceil(BAND_ROWS);
        let mut band_tris: Vec<Vec<TriBounds>> = vec![Vec::new(); num_bands];
        for tb in tri_bounds {
            if tb.min_px > tb.max_px || tb.min_py > tb.max_py {
                continue;
            }
            let b0 = tb.min_py / BAND_ROWS;
            let b1 = (tb.max_py / BAND_ROWS).min(num_bands - 1);
            for band in &mut band_tris[b0..=b1] {
                band.push(tb);
            }
        }

        let band_pixels = BAND_ROWS * raster_width;
        grid.par_chunks_mut(band_pixels)
            .zip(covered.par_chunks_mut(band_pixels))
            .enumerate()
            .for_each(|(band_idx, (band_grid, band_cov))| {
                let band_y0 = band_idx * BAND_ROWS;
                let band_rows = band_grid.len() / raster_width;
                let band_y1 = band_y0 + band_rows;

                for tb in &band_tris[band_idx] {
                    let tri = &triangles[tb.tri_idx];
                    let p0 = &points[tri.v0];
                    let p1 = &points[tri.v1];
                    let p2 = &points[tri.v2];
                    let v0 = values[tri.v0];
                    let v1 = values[tri.v1];
                    let v2 = values[tri.v2];

                    let py_start = tb.min_py.max(band_y0);
                    let py_end = tb.max_py.min(band_y1 - 1);

                    for py in py_start..=py_end {
                        let y = py as f64 * inv_scale_y;
                        let row_off = (py - band_y0) * raster_width;
                        for px in tb.min_px..=tb.max_px {
                            let x = px as f64 * inv_scale_x;
                            let p = Vec2::new(x, y);
                            let (w0, w1, w2) = Triangle::barycentric(p0, p1, p2, &p);
                            if w0 >= -1e-6 && w1 >= -1e-6 && w2 >= -1e-6 {
                                let cw0 = w0.max(0.0);
                                let cw1 = w1.max(0.0);
                                let cw2 = w2.max(0.0);
                                let w_sum = cw0 + cw1 + cw2;
                                let val = if w_sum > 0.0 {
                                    (cw0 * v0 + cw1 * v1 + cw2 * v2) / w_sum
                                } else {
                                    (v0 + v1 + v2) / 3.0
                                };
                                let idx = row_off + px;
                                band_grid[idx] = val;
                                band_cov[idx] = true;
                            }
                        }
                    }
                }
            });
    } else {
        for (tri_idx, tri) in triangles.iter().enumerate() {
            let tb = compute_bounds((tri_idx, tri));
            if tb.min_px > tb.max_px || tb.min_py > tb.max_py {
                continue;
            }
            let p0 = &points[tri.v0];
            let p1 = &points[tri.v1];
            let p2 = &points[tri.v2];
            let v0 = values[tri.v0];
            let v1 = values[tri.v1];
            let v2 = values[tri.v2];

            for py in tb.min_py..=tb.max_py {
                let y = py as f64 * inv_scale_y;
                for px in tb.min_px..=tb.max_px {
                    let x = px as f64 * inv_scale_x;
                    let p = Vec2::new(x, y);
                    let (w0, w1, w2) = Triangle::barycentric(p0, p1, p2, &p);
                    if w0 >= -1e-6 && w1 >= -1e-6 && w2 >= -1e-6 {
                        let cw0 = w0.max(0.0);
                        let cw1 = w1.max(0.0);
                        let cw2 = w2.max(0.0);
                        let w_sum = cw0 + cw1 + cw2;
                        let val = if w_sum > 0.0 {
                            (cw0 * v0 + cw1 * v1 + cw2 * v2) / w_sum
                        } else {
                            (v0 + v1 + v2) / 3.0
                        };
                        let idx = py * raster_width + px;
                        grid[idx] = val;
                        covered[idx] = true;
                    }
                }
            }
        }
    }

    // Fill any uncovered perimeter pixels (e.g. when interior-only sampling was used) via nearest point
    let has_uncovered = if total_pixels >= PAR_PIXEL_THRESHOLD {
        covered.par_iter().any(|&c| !c)
    } else {
        covered.iter().any(|&c| !c)
    };

    if has_uncovered && !points.is_empty() {
        let approx_spacing = ((domain_width * domain_height) / (points.len() as f64)).sqrt();
        let mut spatial =
            HashGrid::from_domain(domain_width, domain_height, approx_spacing.max(1.0));
        for (i, pt) in points.iter().enumerate() {
            spatial.set(pt, i);
        }

        let fill_uncovered_row = |py: usize, row_grid: &mut [f64], row_cov: &[bool]| {
            let y = py as f64 * inv_scale_y;
            for (px, cell) in row_grid.iter_mut().enumerate() {
                if !row_cov[px] {
                    let p = Vec2::new(px as f64 * inv_scale_x, y);
                    let mut found_any = false;
                    let mut best_i = 0usize;
                    let mut best_d = f64::INFINITY;

                    spatial.for_each_neighbour(&p, 4, |i| {
                        found_any = true;
                        let d = p.distance_squared(&points[i]);
                        if d < best_d {
                            best_d = d;
                            best_i = i;
                        }
                    });

                    if !found_any {
                        for (i, pt) in points.iter().enumerate() {
                            let d = p.distance_squared(pt);
                            if d < best_d {
                                best_d = d;
                                best_i = i;
                            }
                        }
                    }
                    *cell = values[best_i];
                }
            }
        };

        if total_pixels >= PAR_PIXEL_THRESHOLD {
            grid.par_chunks_mut(raster_width)
                .zip(covered.par_chunks(raster_width))
                .enumerate()
                .for_each(|(py, (rg, rc))| fill_uncovered_row(py, rg, rc));
        } else {
            for (py, (rg, rc)) in grid
                .chunks_mut(raster_width)
                .zip(covered.chunks(raster_width))
                .enumerate()
            {
                fill_uncovered_row(py, rg, rc);
            }
        }
    }

    grid
}

/// Evaluate the terrain elevation surface as a normalized sum of Gaussian kernels centered at
/// each stream-graph node (Cordonnier et al. 2016, Sec. 6.2 Method 2 & Fig. 2):
///
/// `h(x) = sum_k w_k(x) * h_k / sum_k w_k(x)`, where `w_k(x) = exp(-||x - p_k||^2 / (2 * sigma^2))`.
pub fn rasterize_gaussian(
    points: &[Vec2],
    values: &[f64],
    sigma: f64,
    domain_width: f64,
    domain_height: f64,
    raster_width: usize,
    raster_height: usize,
) -> Vec<f64> {
    assert_eq!(points.len(), values.len());
    let total_pixels = raster_width * raster_height;
    if total_pixels == 0 || points.is_empty() {
        return vec![0.0; total_pixels];
    }

    let sigma = sigma.max(1e-6);
    let inv_two_sigma_sq = 1.0 / (2.0 * sigma * sigma);
    let cutoff_radius = 3.5 * sigma;
    let cutoff_sq = cutoff_radius * cutoff_radius;

    let mut spatial = HashGrid::from_domain(domain_width, domain_height, sigma);
    for (i, p) in points.iter().enumerate() {
        spatial.set(p, i);
    }

    let cell_radius = ((3.5 / FRAC_1_SQRT_2).ceil() as usize).max(2);
    let inv_scale_x = domain_width / (raster_width.saturating_sub(1).max(1) as f64);
    let inv_scale_y = domain_height / (raster_height.saturating_sub(1).max(1) as f64);

    let mut grid = vec![0.0; total_pixels];

    let eval_row = |py: usize, row: &mut [f64]| {
        let y = py as f64 * inv_scale_y;
        for (px, out) in row.iter_mut().enumerate() {
            let x = px as f64 * inv_scale_x;
            let p = Vec2::new(x, y);

            let mut weighted_sum = 0.0;
            let mut weight_total = 0.0;
            let mut nearest_idx = 0;
            let mut nearest_dist_sq = f64::INFINITY;

            spatial.for_each_neighbour(&p, cell_radius, |idx| {
                let d_sq = p.distance_squared(&points[idx]);
                if d_sq < nearest_dist_sq {
                    nearest_dist_sq = d_sq;
                    nearest_idx = idx;
                }
                if d_sq <= cutoff_sq {
                    let w = (-d_sq * inv_two_sigma_sq).exp();
                    weighted_sum += w * values[idx];
                    weight_total += w;
                }
            });

            *out = if weight_total > 1e-15 {
                weighted_sum / weight_total
            } else if nearest_dist_sq.is_finite() {
                values[nearest_idx]
            } else {
                // Fallback wide search if domain has sparse voids
                let mut best_i = 0;
                let mut best_d = f64::INFINITY;
                for (i, pt) in points.iter().enumerate() {
                    let d = p.distance_squared(pt);
                    if d < best_d {
                        best_d = d;
                        best_i = i;
                    }
                }
                values[best_i]
            };
        }
    };

    if total_pixels >= PAR_PIXEL_THRESHOLD {
        grid.par_chunks_mut(raster_width)
            .enumerate()
            .for_each(|(py, row)| eval_row(py, row));
    } else {
        for (py, row) in grid.chunks_mut(raster_width).enumerate() {
            eval_row(py, row);
        }
    }

    grid
}
