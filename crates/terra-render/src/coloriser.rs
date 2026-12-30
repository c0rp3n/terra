use rayon::prelude::*;
use terra_types::{Bitmap, TerrainOutput, Triangle, Vec2, VecExt, NODE_EXTERNAL, NODE_LAKE};

const PAR_PIXEL_THRESHOLD: usize = 4096;
const BAND_ROWS: usize = 32;

pub fn raster(
    x: usize,
    y: usize,
    min: f64,
    max: f64,
    data: &[f64],
    colors: &[(u8, u8, u8)],
) -> Bitmap {
    let diff = (max - min).abs().max(1e-12);
    let mut raster = vec![0u8; data.len() * 3];

    let map_pixel = |(px_rgb, &h): (&mut [u8], &f64)| {
        let ci = (((h - min) / diff) * 255.0).round() as isize;
        let ci = ci.clamp(0, 255) as usize;
        let color = colors[ci];
        px_rgb[0] = color.0;
        px_rgb[1] = color.1;
        px_rgb[2] = color.2;
    };

    if data.len() >= PAR_PIXEL_THRESHOLD {
        raster
            .par_chunks_mut(3)
            .zip(data.par_iter())
            .for_each(map_pixel);
    } else {
        raster.chunks_mut(3).zip(data.iter()).for_each(map_pixel);
    }

    Bitmap::new(x, y, 8, 3, raster)
}

/// Visual color palette style for shaded relief terrain rendering.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TerrainColorStyle {
    /// Warm limestone-parchment cartographic relief matching Cordonnier et al. (2016) Figs. 12–17.
    PaperCartographic,
    /// Natural alpine hypsometric tinting (lowland greens -> rock browns/grays -> snow peaks).
    AlpineHypsometric,
}

/// Options for rendering a `TerrainOutput` DEM with hillshading, lakes, and river drainage networks.
#[derive(Debug, Clone)]
pub struct RenderConfig {
    pub style: TerrainColorStyle,
    /// Vertical exaggeration factor applied when computing hillshade normals.
    pub vertical_exaggeration: f64,
    /// Optional fixed maximum elevation for consistent color scaling across snapshots (e.g. Fig. 12).
    pub max_elevation_override: Option<f64>,
    /// Overlay submerged internal lake surfaces (`dem_h < lake_water_level`) in lake blue (Sec. 6.2).
    pub show_lakes: bool,
    /// Overlay dendritic river network arcs weighted by `log10(A_k)` (Sec. 6.2, Figs. 12–17).
    pub show_rivers: bool,
    /// Minimum drainage area `A_min` (as a multiple of mean Voronoi cell area) required to draw a river.
    pub river_area_cell_multiple: f64,
    /// Highlight the sea-level domain border in ocean blue (matching Paper Figs. 12, 13, 16).
    pub show_sea_border: bool,
}

impl Default for RenderConfig {
    fn default() -> Self {
        Self {
            style: TerrainColorStyle::PaperCartographic,
            vertical_exaggeration: 2.2,
            max_elevation_override: None,
            show_lakes: true,
            show_rivers: true,
            river_area_cell_multiple: 10.0,
            show_sea_border: true,
        }
    }
}

/// Render a rasterized DEM (`dem.len() == raster_width * raster_height`) and optional vector
/// hydrology from `TerrainOutput` into an 8-bit RGB `Bitmap`.
pub fn render_shaded_terrain(
    output: &TerrainOutput,
    dem: &[f64],
    raster_width: usize,
    raster_height: usize,
    config: &RenderConfig,
) -> Bitmap {
    let total_pixels = raster_width * raster_height;
    assert_eq!(dem.len(), total_pixels);
    let mut rgb = vec![0u8; total_pixels * 3];
    if total_pixels == 0 {
        return Bitmap::new(raster_width, raster_height, 8, 3, rgb);
    }

    let (raw_min, raw_max) = if total_pixels >= PAR_PIXEL_THRESHOLD {
        dem.par_chunks(1024)
            .map(|c| {
                let mut lo = f64::INFINITY;
                let mut hi = f64::NEG_INFINITY;
                for &v in c {
                    lo = lo.min(v);
                    hi = hi.max(v);
                }
                (lo, hi)
            })
            .reduce(
                || (f64::INFINITY, f64::NEG_INFINITY),
                |(l0, h0), (l1, h1)| (l0.min(l1), h0.max(h1)),
            )
    } else {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for &v in dem {
            lo = lo.min(v);
            hi = hi.max(v);
        }
        (lo, hi)
    };

    let min_h = raw_min.min(0.0);
    let max_h = config.max_elevation_override.unwrap_or(raw_max).max(min_h + 1.0);

    let dx = output.domain_width / (raster_width.saturating_sub(1).max(1) as f64);
    let dy = output.domain_height / (raster_height.saturating_sub(1).max(1) as f64);

    // Sun from NW (azimuth 315 deg, altitude 43 deg)
    let lx = -0.516;
    let ly = -0.516;
    let lz = 0.683;

    let shade_row = |py: usize, row_rgb: &mut [u8]| {
        let y_prev = py.saturating_sub(1);
        let y_next = (py + 1).min(raster_height - 1);
        let span_y = ((y_next - y_prev).max(1) as f64) * dy;

        for px in 0..raster_width {
            let x_prev = px.saturating_sub(1);
            let x_next = (px + 1).min(raster_width - 1);
            let span_x = ((x_next - x_prev).max(1) as f64) * dx;

            let dh_dx =
                (dem[py * raster_width + x_next] - dem[py * raster_width + x_prev]) / span_x;
            let dh_dy =
                (dem[y_next * raster_width + px] - dem[y_prev * raster_width + px]) / span_y;

            let nx = -config.vertical_exaggeration * dh_dx;
            let ny = -config.vertical_exaggeration * dh_dy;
            let nz = 1.0;
            let norm = (nx * nx + ny * ny + nz * nz).sqrt();

            let lambert = ((nx * lx + ny * ly + nz * lz) / norm).max(0.0);
            let shade = (0.32 + 0.78 * lambert).clamp(0.18, 1.12);

            let h = dem[py * raster_width + px];
            let t = ((h - min_h) / (max_h - min_h)).clamp(0.0, 1.0);
            let base = sample_palette(config.style, t);

            let idx = px * 3;
            row_rgb[idx] = (base.0 * shade).round().clamp(0.0, 255.0) as u8;
            row_rgb[idx + 1] = (base.1 * shade).round().clamp(0.0, 255.0) as u8;
            row_rgb[idx + 2] = (base.2 * shade).round().clamp(0.0, 255.0) as u8;
        }
    };

    if total_pixels >= PAR_PIXEL_THRESHOLD {
        rgb.par_chunks_mut(raster_width * 3)
            .enumerate()
            .for_each(|(py, row_rgb)| shade_row(py, row_rgb));
    } else {
        for (py, row_rgb) in rgb.chunks_mut(raster_width * 3).enumerate() {
            shade_row(py, row_rgb);
        }
    }

    // Optional lake water surface overlay (Sec. 6.2: compare lake pass sill height with node/DEM height)
    if config.show_lakes && output.lake_water_level.iter().any(|&w| w > 0.0) {
        overlay_lakes(output, dem, raster_width, raster_height, &mut rgb);
    }

    // Optional dendritic river network overlay weighted by drainage area A_k
    if config.show_rivers && !output.points.is_empty() {
        overlay_rivers(output, raster_width, raster_height, config, &mut rgb);
    }

    // Optional thin sea-level perimeter frame matching Paper Figs. 12, 13, 16
    if config.show_sea_border && raster_width >= 8 && raster_height >= 8 {
        let border = 3usize;
        let sea = (74u8, 132u8, 189u8);
        for py in 0..raster_height {
            for px in 0..raster_width {
                if px < border
                    || py < border
                    || px >= raster_width - border
                    || py >= raster_height - border
                {
                    let idx = (py * raster_width + px) * 3;
                    rgb[idx] = sea.0;
                    rgb[idx + 1] = sea.1;
                    rgb[idx + 2] = sea.2;
                }
            }
        }
    }

    Bitmap::new(raster_width, raster_height, 8, 3, rgb)
}

fn sample_palette(style: TerrainColorStyle, t: f64) -> (f64, f64, f64) {
    let stops: &[(f64, (f64, f64, f64))] = match style {
        TerrainColorStyle::PaperCartographic => &[
            (0.00, (198.0, 198.0, 186.0)),
            (0.25, (212.0, 208.0, 194.0)),
            (0.55, (222.0, 217.0, 203.0)),
            (0.85, (232.0, 228.0, 216.0)),
            (1.00, (244.0, 242.0, 235.0)),
        ],
        TerrainColorStyle::AlpineHypsometric => &[
            (0.00, (96.0, 138.0, 92.0)),
            (0.22, (146.0, 168.0, 112.0)),
            (0.48, (178.0, 164.0, 130.0)),
            (0.75, (158.0, 148.0, 138.0)),
            (1.00, (242.0, 242.0, 245.0)),
        ],
    };

    for w in stops.windows(2) {
        let (t0, c0) = w[0];
        let (t1, c1) = w[1];
        if t <= t1 {
            let u = ((t - t0) / (t1 - t0).max(1e-9)).clamp(0.0, 1.0);
            return (
                c0.0 + u * (c1.0 - c0.0),
                c0.1 + u * (c1.1 - c0.1),
                c0.2 + u * (c1.2 - c0.2),
            );
        }
    }
    stops.last().unwrap().1
}

#[derive(Clone, Copy)]
struct LakeTriSpan {
    tri_idx: usize,
    sill_h: f64,
    min_px: usize,
    max_px: usize,
    min_py: usize,
    max_py: usize,
}

fn overlay_lakes(
    output: &TerrainOutput,
    dem: &[f64],
    raster_width: usize,
    raster_height: usize,
    rgb: &mut [u8],
) {
    let total_pixels = raster_width * raster_height;
    let scale_x = (raster_width.saturating_sub(1).max(1)) as f64 / output.domain_width.max(1e-9);
    let scale_y = (raster_height.saturating_sub(1).max(1)) as f64 / output.domain_height.max(1e-9);
    let inv_scale_x = 1.0 / scale_x;
    let inv_scale_y = 1.0 / scale_y;

    // Extract submerged lake triangles (`heights[v] < lake_water_level[v]`)
    let extract_lake_tri = |(tri_idx, tri): (usize, &Triangle)| -> Option<LakeTriSpan> {
        let verts = [tri.v0, tri.v1, tri.v2];
        let mut sill_h = f64::NEG_INFINITY;
        for &v in &verts {
            let wl = output.lake_water_level[v];
            if wl > output.heights[v] + 1e-2 && wl > sill_h {
                sill_h = wl;
            }
        }
        if !sill_h.is_finite() {
            return None;
        }
        let basin_water_consistent = verts
            .iter()
            .all(|&v| (output.lake_water_level[v] - sill_h).abs() < 1e-6 || output.heights[v] >= sill_h);
        if !basin_water_consistent {
            return None;
        }

        let p0 = &output.points[tri.v0];
        let p1 = &output.points[tri.v1];
        let p2 = &output.points[tri.v2];

        let min_px = (p0[0].min(p1[0]).min(p2[0]) * scale_x).floor().max(0.0) as usize;
        let max_px =
            ((p0[0].max(p1[0]).max(p2[0]) * scale_x).ceil() as usize).min(raster_width - 1);
        let min_py = (p0[1].min(p1[1]).min(p2[1]) * scale_y).floor().max(0.0) as usize;
        let max_py =
            ((p0[1].max(p1[1]).max(p2[1]) * scale_y).ceil() as usize).min(raster_height - 1);

        if min_px > max_px || min_py > max_py {
            None
        } else {
            Some(LakeTriSpan {
                tri_idx,
                sill_h,
                min_px,
                max_px,
                min_py,
                max_py,
            })
        }
    };

    let lake_tris: Vec<LakeTriSpan> = if output.triangles.len() >= 1024 {
        output
            .triangles
            .par_iter()
            .enumerate()
            .filter_map(extract_lake_tri)
            .collect()
    } else {
        output
            .triangles
            .iter()
            .enumerate()
            .filter_map(extract_lake_tri)
            .collect()
    };

    if lake_tris.is_empty() {
        return;
    }

    let mut water_level_grid = vec![f64::NEG_INFINITY; total_pixels];

    if total_pixels >= PAR_PIXEL_THRESHOLD && raster_height > BAND_ROWS {
        let num_bands = raster_height.div_ceil(BAND_ROWS);
        let mut band_tris: Vec<Vec<LakeTriSpan>> = vec![Vec::new(); num_bands];
        for lt in lake_tris {
            let b0 = lt.min_py / BAND_ROWS;
            let b1 = (lt.max_py / BAND_ROWS).min(num_bands - 1);
            for band in &mut band_tris[b0..=b1] {
                band.push(lt);
            }
        }

        water_level_grid
            .par_chunks_mut(BAND_ROWS * raster_width)
            .enumerate()
            .for_each(|(band_idx, band_wl)| {
                let band_y0 = band_idx * BAND_ROWS;
                let band_rows = band_wl.len() / raster_width;
                let band_y1 = band_y0 + band_rows;

                for lt in &band_tris[band_idx] {
                    let tri = &output.triangles[lt.tri_idx];
                    let p0 = &output.points[tri.v0];
                    let p1 = &output.points[tri.v1];
                    let p2 = &output.points[tri.v2];

                    let py_start = lt.min_py.max(band_y0);
                    let py_end = lt.max_py.min(band_y1 - 1);
                    for py in py_start..=py_end {
                        let y = py as f64 * inv_scale_y;
                        let row_off = (py - band_y0) * raster_width;
                        for px in lt.min_px..=lt.max_px {
                            let p = Vec2::new(px as f64 * inv_scale_x, y);
                            if Triangle::point_within(p0, p1, p2, &p) {
                                let idx = row_off + px;
                                if lt.sill_h > band_wl[idx] {
                                    band_wl[idx] = lt.sill_h;
                                }
                            }
                        }
                    }
                }
            });
    } else {
        for lt in &lake_tris {
            let tri = &output.triangles[lt.tri_idx];
            let p0 = &output.points[tri.v0];
            let p1 = &output.points[tri.v1];
            let p2 = &output.points[tri.v2];

            for py in lt.min_py..=lt.max_py {
                let y = py as f64 * inv_scale_y;
                for px in lt.min_px..=lt.max_px {
                    let p = Vec2::new(px as f64 * inv_scale_x, y);
                    if Triangle::point_within(p0, p1, p2, &p) {
                        let idx = py * raster_width + px;
                        if lt.sill_h > water_level_grid[idx] {
                            water_level_grid[idx] = lt.sill_h;
                        }
                    }
                }
            }
        }
    }

    let blend_pixel = |(px_rgb, (&wl, &dem_h)): (&mut [u8], (&f64, &f64))| {
        if wl.is_finite() {
            let depth = wl - dem_h;
            if depth > 1e-2 {
                let alpha = (0.58 + 0.34 * (depth / 30.0).min(1.0)).clamp(0.58, 0.92);
                let lake_color = (62.0, 128.0, 196.0);
                px_rgb[0] = ((1.0 - alpha) * (px_rgb[0] as f64) + alpha * lake_color.0) as u8;
                px_rgb[1] = ((1.0 - alpha) * (px_rgb[1] as f64) + alpha * lake_color.1) as u8;
                px_rgb[2] = ((1.0 - alpha) * (px_rgb[2] as f64) + alpha * lake_color.2) as u8;
            }
        }
    };

    if total_pixels >= PAR_PIXEL_THRESHOLD {
        rgb.par_chunks_mut(3)
            .zip(water_level_grid.par_iter().zip(dem.par_iter()))
            .for_each(blend_pixel);
    } else {
        rgb.chunks_mut(3)
            .zip(water_level_grid.iter().zip(dem.iter()))
            .for_each(blend_pixel);
    }
}

fn overlay_rivers(
    output: &TerrainOutput,
    raster_width: usize,
    raster_height: usize,
    config: &RenderConfig,
    rgb: &mut [u8],
) {
    let n = output.points.len();
    let mean_cell_area = (output.domain_width * output.domain_height) / (n.max(1) as f64);
    let min_area = (config.river_area_cell_multiple * mean_cell_area).max(mean_cell_area);
    let max_area = output
        .drainage_areas
        .iter()
        .copied()
        .fold(min_area * 2.0, f64::max);

    let log_min = min_area.ln();
    let log_span = (max_area.ln() - log_min).max(1.0);

    let scale_x = (raster_width.saturating_sub(1).max(1)) as f64 / output.domain_width.max(1e-9);
    let scale_y = (raster_height.saturating_sub(1).max(1)) as f64 / output.domain_height.max(1e-9);
    let approx_spacing = mean_cell_area.sqrt();

    let extract_segment = |i: usize| -> Option<(usize, usize, f64)> {
        let target = output.flow[i];
        if target == NODE_EXTERNAL || target == NODE_LAKE {
            return None;
        }
        let area = output.drainage_areas[i];
        if area < min_area {
            return None;
        }
        // Skip long non-neighbor lake-bottom -> pass chord jumps when wide lakes are drawn
        if output.base_flow[i] == NODE_LAKE
            && output.points[i].distance(&output.points[target]) > 2.6 * approx_spacing
        {
            return None;
        }
        Some((i, target, area))
    };

    // Sort river segments from smallest tributaries to largest trunks so major rivers render on top
    let mut segments: Vec<(usize, usize, f64)> = if n >= 2048 {
        (0..n).into_par_iter().filter_map(extract_segment).collect()
    } else {
        (0..n).filter_map(extract_segment).collect()
    };

    if segments.len() >= 1024 {
        segments.par_sort_by(|a, b| a.2.total_cmp(&b.2).then_with(|| a.0.cmp(&b.0)));
    } else {
        segments.sort_by(|a, b| a.2.total_cmp(&b.2).then_with(|| a.0.cmp(&b.0)));
    }

    for (i, target, area) in segments {
        let strength = ((area.ln() - log_min) / log_span).clamp(0.0, 1.0);
        let radius_px = 0.45 + 1.55 * strength.powf(0.85);
        let alpha_max = (0.38 + 0.58 * strength).clamp(0.35, 0.96);
        let river_rgb = (
            68.0 - 22.0 * strength,
            132.0 - 24.0 * strength,
            198.0 - 12.0 * strength,
        );

        let p0 = Vec2::new(output.points[i][0] * scale_x, output.points[i][1] * scale_y);
        let p1 = Vec2::new(
            output.points[target][0] * scale_x,
            output.points[target][1] * scale_y,
        );
        draw_soft_segment(
            rgb,
            raster_width,
            raster_height,
            p0,
            p1,
            radius_px,
            alpha_max,
            river_rgb,
        );
    }
}

#[allow(clippy::too_many_arguments)]
fn draw_soft_segment(
    rgb: &mut [u8],
    width: usize,
    height: usize,
    p0: Vec2,
    p1: Vec2,
    radius: f64,
    alpha_max: f64,
    color: (f64, f64, f64),
) {
    let pad = radius + 1.0;
    let min_x = (p0[0].min(p1[0]) - pad).floor().max(0.0) as usize;
    let max_x = ((p0[0].max(p1[0]) + pad).ceil() as usize).min(width.saturating_sub(1));
    let min_y = (p0[1].min(p1[1]) - pad).floor().max(0.0) as usize;
    let max_y = ((p0[1].max(p1[1]) + pad).ceil() as usize).min(height.saturating_sub(1));

    let ab = p1 - p0;
    let ab_len_sq = ab[0] * ab[0] + ab[1] * ab[1];

    for py in min_y..=max_y {
        for px in min_x..=max_x {
            let p = Vec2::new(px as f64, py as f64);
            let t = if ab_len_sq > 1e-12 {
                let ap = p - p0;
                ((ap[0] * ab[0] + ap[1] * ab[1]) / ab_len_sq).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let closest = p0 + ab * t;
            let dist = p.distance(&closest);
            if dist <= radius + 0.75 {
                let coverage = ((radius + 0.5 - dist) / 1.0).clamp(0.0, 1.0);
                let a = alpha_max * coverage;
                let idx = (py * width + px) * 3;
                rgb[idx] = ((1.0 - a) * (rgb[idx] as f64) + a * color.0).round() as u8;
                rgb[idx + 1] = ((1.0 - a) * (rgb[idx + 1] as f64) + a * color.1).round() as u8;
                rgb[idx + 2] = ((1.0 - a) * (rgb[idx + 2] as f64) + a * color.2).round() as u8;
            }
        }
    }
}

/// Options for rendering a regular-grid glacial terrain (`bedrock`, `ice_thickness`, optional
/// depression-filled lake surface `filled_bedrock`, and `drainage_area`) into a shaded RGB `Bitmap`.
#[derive(Debug, Clone)]
pub struct GlacialRenderConfig {
    pub style: TerrainColorStyle,
    pub vertical_exaggeration: f64,
    pub max_elevation_override: Option<f64>,
    /// Render translucent hillshaded 3D glacier ice surfaces where `h > min_ice_render_thickness`.
    pub show_ice: bool,
    /// Minimum ice thickness in meters to render as active glacier cover (default: `1.0` m).
    pub min_ice_render_thickness: f64,
    /// Render overdeepened glacial tarns and valley lakes (`filled_bedrock - bedrock > 0.35 m`).
    pub show_lakes: bool,
    /// Render proglacial and ice-free drainage channels weighted by `ln(A)`.
    pub show_rivers: bool,
    /// Minimum drainage area (as a multiple of `dx^2`) to render proglacial rivers.
    pub river_area_cell_multiple: f64,
}

impl Default for GlacialRenderConfig {
    fn default() -> Self {
        Self {
            style: TerrainColorStyle::AlpineHypsometric,
            vertical_exaggeration: 2.0,
            max_elevation_override: None,
            show_ice: true,
            min_ice_render_thickness: 1.0,
            show_lakes: true,
            show_rivers: true,
            river_area_cell_multiple: 65.0,
        }
    }
}

/// Render a regular `nx * ny` glacial simulation state (resampled bilinearly to `raster_width * raster_height`)
/// with bedrock hillshading, overdeepened tarns/lakes, proglacial rivers, and 3D hillshaded glacier ice.
#[allow(clippy::too_many_arguments)]
pub fn render_glacial_terrain(
    bedrock: &[f64],
    ice_thickness: &[f64],
    filled_bedrock: Option<&[f64]>,
    drainage_area: Option<&[f64]>,
    nx: usize,
    ny: usize,
    dx: f64,
    raster_width: usize,
    raster_height: usize,
    config: &GlacialRenderConfig,
) -> Bitmap {
    let n_grid = nx * ny;
    assert_eq!(bedrock.len(), n_grid);
    assert_eq!(ice_thickness.len(), n_grid);
    if let Some(fb) = filled_bedrock {
        assert_eq!(fb.len(), n_grid);
    }
    if let Some(da) = drainage_area {
        assert_eq!(da.len(), n_grid);
    }

    let total_pixels = raster_width * raster_height;
    let mut rgb = vec![0u8; total_pixels * 3];
    if total_pixels == 0 || nx < 2 || ny < 2 {
        return Bitmap::new(raster_width, raster_height, 8, 3, rgb);
    }

    // Resample bedrock, ice, and optional lake depth onto `(raster_width, raster_height)`
    let z_dem = resample_grid_bilinear(bedrock, nx, ny, raster_width, raster_height);
    let h_dem = resample_grid_bilinear(ice_thickness, nx, ny, raster_width, raster_height);
    let lake_wl_dem = filled_bedrock.map(|fb| resample_grid_bilinear(fb, nx, ny, raster_width, raster_height));

    let (raw_min, raw_max) = z_dem
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| {
            (lo.min(v), hi.max(v))
        });
    let min_h = raw_min.min(0.0);
    let max_h = config
        .max_elevation_override
        .unwrap_or(raw_max)
        .max(min_h + 1.0);

    let domain_w = ((nx - 1) as f64) * dx;
    let domain_h = ((ny - 1) as f64) * dx;
    let r_dx = domain_w / (raster_width.saturating_sub(1).max(1) as f64);
    let r_dy = domain_h / (raster_height.saturating_sub(1).max(1) as f64);

    // NW Sun direction
    let lx = -0.516;
    let ly = -0.516;
    let lz = 0.683;

    // 1. Base hillshaded bedrock + optional overdeepened glacial lakes/tarns (Fig. 7)
    let lake_ref = lake_wl_dem.as_deref();
    let shade_bedrock_row = |py: usize, row_rgb: &mut [u8]| {
        let y_prev = py.saturating_sub(1);
        let y_next = (py + 1).min(raster_height - 1);
        let span_y = ((y_next - y_prev).max(1) as f64) * r_dy;

        for px in 0..raster_width {
            let x_prev = px.saturating_sub(1);
            let x_next = (px + 1).min(raster_width - 1);
            let span_x = ((x_next - x_prev).max(1) as f64) * r_dx;

            let idx_p = py * raster_width + px;
            let dz_dx = (z_dem[py * raster_width + x_next] - z_dem[py * raster_width + x_prev]) / span_x;
            let dz_dy = (z_dem[y_next * raster_width + px] - z_dem[y_prev * raster_width + px]) / span_y;

            let nx_v = -config.vertical_exaggeration * dz_dx;
            let ny_v = -config.vertical_exaggeration * dz_dy;
            let norm = (nx_v * nx_v + ny_v * ny_v + 1.0).sqrt();
            let lambert = ((nx_v * lx + ny_v * ly + lz) / norm).max(0.0);
            let shade = (0.30 + 0.80 * lambert).clamp(0.16, 1.12);

            let z_val = z_dem[idx_p];
            let t = ((z_val - min_h) / (max_h - min_h)).clamp(0.0, 1.0);
            let base = sample_palette(config.style, t);

            let mut r = (base.0 * shade).clamp(0.0, 255.0);
            let mut g = (base.1 * shade).clamp(0.0, 255.0);
            let mut b = (base.2 * shade).clamp(0.0, 255.0);

            // Overlay overdeepened tarn / valley lake where ice does not cover the basin
            if config.show_lakes {
                if let Some(wl) = lake_ref {
                    let depth = wl[idx_p] - z_val;
                    let ice_here = if config.show_ice { h_dem[idx_p] } else { 0.0 };
                    if depth > 0.45 && ice_here <= config.min_ice_render_thickness {
                        let d_norm = (depth / 25.0).clamp(0.0, 1.0);
                        let alpha = (0.62 + 0.32 * d_norm).clamp(0.60, 0.94);
                        let lr = 56.0 - 22.0 * d_norm;
                        let lg = 142.0 - 38.0 * d_norm;
                        let lb = 186.0 - 24.0 * d_norm;
                        r = (1.0 - alpha) * r + alpha * lr;
                        g = (1.0 - alpha) * g + alpha * lg;
                        b = (1.0 - alpha) * b + alpha * lb;
                    }
                }
            }

            let out = px * 3;
            row_rgb[out] = r.round() as u8;
            row_rgb[out + 1] = g.round() as u8;
            row_rgb[out + 2] = b.round() as u8;
        }
    };

    if total_pixels >= PAR_PIXEL_THRESHOLD {
        rgb.par_chunks_mut(raster_width * 3)
            .enumerate()
            .for_each(|(py, row_rgb)| shade_bedrock_row(py, row_rgb));
    } else {
        for (py, row_rgb) in rgb.chunks_mut(raster_width * 3).enumerate() {
            shade_bedrock_row(py, row_rgb);
        }
    }

    // 2. Optional proglacial & ice-free river network overlay
    if config.show_rivers {
        if let Some(da) = drainage_area {
            overlay_grid_rivers(
                bedrock,
                filled_bedrock,
                ice_thickness,
                da,
                nx,
                ny,
                dx,
                raster_width,
                raster_height,
                config,
                &mut rgb,
            );
        }
    }

    // 3. Optional hillshaded 3D glacier ice surface `s = z + h`
    if config.show_ice {
        let min_ice = config.min_ice_render_thickness.max(0.05);
        let shade_ice_row = |py: usize, row_rgb: &mut [u8]| {
            let y_prev = py.saturating_sub(1);
            let y_next = (py + 1).min(raster_height - 1);
            let span_y = ((y_next - y_prev).max(1) as f64) * r_dy;

            for px in 0..raster_width {
                let idx_p = py * raster_width + px;
                let h_val = h_dem[idx_p];
                if h_val <= min_ice {
                    continue;
                }

                let x_prev = px.saturating_sub(1);
                let x_next = (px + 1).min(raster_width - 1);
                let span_x = ((x_next - x_prev).max(1) as f64) * r_dx;

                let s_xp = z_dem[py * raster_width + x_next] + h_dem[py * raster_width + x_next];
                let s_xm = z_dem[py * raster_width + x_prev] + h_dem[py * raster_width + x_prev];
                let s_yp = z_dem[y_next * raster_width + px] + h_dem[y_next * raster_width + px];
                let s_ym = z_dem[y_prev * raster_width + px] + h_dem[y_prev * raster_width + px];

                let ds_dx = (s_xp - s_xm) / span_x;
                let ds_dy = (s_yp - s_ym) / span_y;

                let nx_v = -config.vertical_exaggeration * ds_dx;
                let ny_v = -config.vertical_exaggeration * ds_dy;
                let norm = (nx_v * nx_v + ny_v * ny_v + 1.0).sqrt();
                let lambert = ((nx_v * lx + ny_v * ly + lz) / norm).max(0.0);
                let ice_shade = (0.48 + 0.58 * lambert).clamp(0.32, 1.06);

                // Transition from cyan-tinted glacier tongue ice at thin margins to bright snow-ice on thick domes
                let depth_t = ((h_val - min_ice) / 85.0).clamp(0.0, 1.0);
                let ice_r = (176.0 + 68.0 * depth_t) * ice_shade;
                let ice_g = (218.0 + 30.0 * depth_t) * ice_shade;
                let ice_b = (244.0 + 11.0 * depth_t) * ice_shade;

                let alpha = (0.42 + 0.54 * ((h_val - min_ice) / 18.0).clamp(0.0, 1.0)).clamp(0.40, 0.96);
                let out = px * 3;
                row_rgb[out] = ((1.0 - alpha) * (row_rgb[out] as f64) + alpha * ice_r.clamp(0.0, 255.0)).round() as u8;
                row_rgb[out + 1] = ((1.0 - alpha) * (row_rgb[out + 1] as f64) + alpha * ice_g.clamp(0.0, 255.0)).round() as u8;
                row_rgb[out + 2] = ((1.0 - alpha) * (row_rgb[out + 2] as f64) + alpha * ice_b.clamp(0.0, 255.0)).round() as u8;
            }
        };

        if total_pixels >= PAR_PIXEL_THRESHOLD {
            rgb.par_chunks_mut(raster_width * 3)
                .enumerate()
                .for_each(|(py, row_rgb)| shade_ice_row(py, row_rgb));
        } else {
            for (py, row_rgb) in rgb.chunks_mut(raster_width * 3).enumerate() {
                shade_ice_row(py, row_rgb);
            }
        }
    }

    Bitmap::new(raster_width, raster_height, 8, 3, rgb)
}

fn resample_grid_bilinear(
    grid: &[f64],
    nx: usize,
    ny: usize,
    rw: usize,
    rh: usize,
) -> Vec<f64> {
    if nx == rw && ny == rh {
        return grid.to_vec();
    }
    let total = rw * rh;
    let mut out = vec![0.0; total];
    let scale_x = (nx.saturating_sub(1) as f64) / (rw.saturating_sub(1).max(1) as f64);
    let scale_y = (ny.saturating_sub(1) as f64) / (rh.saturating_sub(1).max(1) as f64);

    let interp_row = |py: usize, row_out: &mut [f64]| {
        let fy = py as f64 * scale_y;
        let y0 = (fy.floor() as usize).min(ny - 1);
        let y1 = (y0 + 1).min(ny - 1);
        let ty = fy - (y0 as f64);

        for (px, cell) in row_out.iter_mut().enumerate() {
            let fx = px as f64 * scale_x;
            let x0 = (fx.floor() as usize).min(nx - 1);
            let x1 = (x0 + 1).min(nx - 1);
            let tx = fx - (x0 as f64);

            let v00 = grid[y0 * nx + x0];
            let v10 = grid[y0 * nx + x1];
            let v01 = grid[y1 * nx + x0];
            let v11 = grid[y1 * nx + x1];

            let top = v00 + tx * (v10 - v00);
            let bot = v01 + tx * (v11 - v01);
            *cell = top + ty * (bot - top);
        }
    };

    if total >= PAR_PIXEL_THRESHOLD {
        out.par_chunks_mut(rw)
            .enumerate()
            .for_each(|(py, row_out)| interp_row(py, row_out));
    } else {
        for (py, row_out) in out.chunks_mut(rw).enumerate() {
            interp_row(py, row_out);
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn overlay_grid_rivers(
    bedrock: &[f64],
    filled_bedrock: Option<&[f64]>,
    ice: &[f64],
    drainage_area: &[f64],
    nx: usize,
    ny: usize,
    dx: f64,
    rw: usize,
    rh: usize,
    config: &GlacialRenderConfig,
    rgb: &mut [u8],
) {
    let cell_area = dx * dx;
    let min_area = (config.river_area_cell_multiple * cell_area).max(cell_area * 12.0);
    let max_area = drainage_area
        .iter()
        .copied()
        .fold(min_area * 2.0, f64::max);
    let log_min = min_area.ln();
    let log_span = (max_area.ln() - log_min).max(1.0);

    let scale_x = (rw.saturating_sub(1).max(1) as f64) / (nx.saturating_sub(1).max(1) as f64);
    let scale_y = (rh.saturating_sub(1).max(1) as f64) / (ny.saturating_sub(1).max(1) as f64);

    let d8 = [
        (-1isize, 0isize, 1.0),
        (1, 0, 1.0),
        (0, -1, 1.0),
        (0, 1, 1.0),
        (-1, -1, std::f64::consts::SQRT_2),
        (1, -1, std::f64::consts::SQRT_2),
        (-1, 1, std::f64::consts::SQRT_2),
        (1, 1, std::f64::consts::SQRT_2),
    ];

    let routing_surface = filled_bedrock.unwrap_or(bedrock);
    let mut segments: Vec<(usize, usize, f64)> = Vec::new();
    for iy in 1..(ny - 1) {
        for ix in 1..(nx - 1) {
            let idx = iy * nx + ix;
            let area = drainage_area[idx];
            if area < min_area {
                continue;
            }
            if config.show_ice && ice[idx] > config.min_ice_render_thickness {
                continue;
            }
            // Do not draw river centerlines across open lake/tarn surfaces
            if config.show_lakes {
                if let Some(fb) = filled_bedrock {
                    if fb[idx] - bedrock[idx] > 0.45 {
                        continue;
                    }
                }
            }
            let z_c = routing_surface[idx];
            let mut best_target = None;
            let mut best_slope = 0.0_f64;
            for &(ox, oy, dist_s) in &d8 {
                let n_idx = ((iy as isize + oy) as usize) * nx + ((ix as isize + ox) as usize);
                let dh = z_c - routing_surface[n_idx];
                if dh > 0.0 {
                    let s = dh / (dist_s * dx);
                    if s > best_slope {
                        best_slope = s;
                        best_target = Some(n_idx);
                    }
                }
            }
            if best_slope <= 5.0e-4 {
                continue;
            }
            if let Some(target) = best_target {
                segments.push((idx, target, area));
            }
        }
    }

    segments.sort_by(|a, b| a.2.total_cmp(&b.2).then_with(|| a.0.cmp(&b.0)));

    for (src, dst, area) in segments {
        let strength = ((area.ln() - log_min) / log_span).clamp(0.0, 1.0);
        let radius_px = 0.40 + 1.35 * strength.powf(0.85);
        let alpha_max = (0.35 + 0.55 * strength).clamp(0.32, 0.92);
        let river_rgb = (
            62.0 - 20.0 * strength,
            130.0 - 24.0 * strength,
            194.0 - 14.0 * strength,
        );
        let p0 = Vec2::new((src % nx) as f64 * scale_x, (src / nx) as f64 * scale_y);
        let p1 = Vec2::new((dst % nx) as f64 * scale_x, (dst / nx) as f64 * scale_y);
        draw_soft_segment(rgb, rw, rh, p0, p1, radius_px, alpha_max, river_rgb);
    }
}
