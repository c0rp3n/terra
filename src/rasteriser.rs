use crate::types::{HashGrid, Triangle, Vec2, VecExt};
use std::f64::consts::FRAC_1_SQRT_2;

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
    if raster_width == 0 || raster_height == 0 {
        return Vec::new();
    }

    let mut grid = vec![0.0; raster_width * raster_height];
    let mut covered = vec![false; raster_width * raster_height];

    let scale_x = (raster_width.saturating_sub(1).max(1)) as f64 / domain_width.max(1e-9);
    let scale_y = (raster_height.saturating_sub(1).max(1)) as f64 / domain_height.max(1e-9);
    let inv_scale_x = 1.0 / scale_x;
    let inv_scale_y = 1.0 / scale_y;

    for tri in triangles {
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

        let v0 = values[tri.v0];
        let v1 = values[tri.v1];
        let v2 = values[tri.v2];

        for py in min_py..=max_py {
            let y = py as f64 * inv_scale_y;
            for px in min_px..=max_px {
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

    // Fill any uncovered perimeter pixels (e.g. when interior-only sampling was used) via nearest point
    if covered.iter().any(|&c| !c) && !points.is_empty() {
        let approx_spacing = ((domain_width * domain_height) / (points.len() as f64)).sqrt();
        let mut spatial = HashGrid::from_domain(domain_width, domain_height, approx_spacing.max(1.0));
        for (i, pt) in points.iter().enumerate() {
            spatial.set(pt, i);
        }

        for py in 0..raster_height {
            let y = py as f64 * inv_scale_y;
            for px in 0..raster_width {
                let idx = py * raster_width + px;
                if !covered[idx] {
                    let p = Vec2::new(px as f64 * inv_scale_x, y);
                    let mut candidates = spatial.get_neighbours(&p, 4);
                    if candidates.is_empty() {
                        candidates = (0..points.len()).collect();
                    }
                    let mut best_i = candidates[0];
                    let mut best_d = f64::INFINITY;
                    for i in candidates {
                        let d = p.distance_squared(&points[i]);
                        if d < best_d {
                            best_d = d;
                            best_i = i;
                        }
                    }
                    grid[idx] = values[best_i];
                }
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
    if raster_width == 0 || raster_height == 0 || points.is_empty() {
        return vec![0.0; raster_width * raster_height];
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

    let mut grid = vec![0.0; raster_width * raster_height];

    for py in 0..raster_height {
        let y = py as f64 * inv_scale_y;
        for px in 0..raster_width {
            let x = px as f64 * inv_scale_x;
            let p = Vec2::new(x, y);

            let neighbors = spatial.get_neighbours(&p, cell_radius);
            let mut weighted_sum = 0.0;
            let mut weight_total = 0.0;
            let mut nearest_idx = 0;
            let mut nearest_dist_sq = f64::INFINITY;

            for &idx in &neighbors {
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
            }

            grid[py * raster_width + px] = if weight_total > 1e-15 {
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
    }

    grid
}
