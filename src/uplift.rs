use crate::noise::SdNoise;
use rayon::prelude::*;

const PAR_UPLIFT_PIXELS: usize = 4096;

/// Uplift pattern trait - generates a 2D grid of tectonic uplift rates `U(x, y)` (`m / year`).
pub trait Uplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64>;
}

/// Sample an uplift map in map-grid coordinates `[0, width - 1] x [0, height - 1]` via bilinear interpolation.
pub fn sample_uplift_map(map: &[f64], width: usize, height: usize, x: f64, y: f64) -> f64 {
    if map.is_empty() || width == 0 || height == 0 {
        return 0.0;
    }

    let max_x = (width - 1) as f64;
    let max_y = (height - 1) as f64;
    let x = x.clamp(0.0, max_x);
    let y = y.clamp(0.0, max_y);

    let x0 = x.floor() as usize;
    let y0 = y.floor() as usize;
    let x1 = (x0 + 1).min(width - 1);
    let y1 = (y0 + 1).min(height - 1);

    let fx = x - x0 as f64;
    let fy = y - y0 as f64;

    let v00 = map[y0 * width + x0];
    let v10 = map[y0 * width + x1];
    let v01 = map[y1 * width + x0];
    let v11 = map[y1 * width + x1];

    let v0 = v00 + (v10 - v00) * fx;
    let v1 = v01 + (v11 - v01) * fx;
    v0 + (v1 - v0) * fy
}

/// Sample an uplift map of dimensions `(map_width, map_height)` at physical domain coordinates
/// `(x, y)` inside `[0, domain_width] x [0, domain_height]`.
pub fn sample_uplift_normalized(
    map: &[f64],
    map_width: usize,
    map_height: usize,
    x: f64,
    y: f64,
    domain_width: f64,
    domain_height: f64,
) -> f64 {
    let u = if domain_width > 0.0 {
        (x / domain_width).clamp(0.0, 1.0) * (map_width.saturating_sub(1) as f64)
    } else {
        0.0
    };
    let v = if domain_height > 0.0 {
        (y / domain_height).clamp(0.0, 1.0) * (map_height.saturating_sub(1) as f64)
    } else {
        0.0
    };
    sample_uplift_map(map, map_width, map_height, u, v)
}

/// Zero tectonic uplift (`u(p) = 0`), used for pure stream-power erosion on existing terrains
/// (Cordonnier et al. 2016, Sec. 6.4, Figs. 14 & 15).
#[derive(Debug, Clone, Copy, Default)]
pub struct ZeroUplift;

impl ZeroUplift {
    pub fn new() -> Self {
        Self
    }
}

impl Uplift for ZeroUplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64> {
        vec![0.0; width * height]
    }
}

/// Constant uniform uplift across the entire domain (Paper Fig. 13 top-left).
#[derive(Debug, Clone, Copy)]
pub struct ConstantUplift {
    rate: f64,
}

impl ConstantUplift {
    pub fn new(rate: f64) -> Self {
        Self { rate }
    }
}

impl Uplift for ConstantUplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64> {
        vec![self.rate; width * height]
    }
}

/// Multi-octave smooth Perlin fBm uplift (`[0, rate]`).
#[derive(Debug, Clone, Copy)]
pub struct NoiseUplift {
    rate: f64,
    seed: i32,
    noise_scale: f64,
}

impl NoiseUplift {
    pub fn new(rate: f64, seed: i32, noise_scale: f64) -> Self {
        Self {
            rate,
            seed,
            noise_scale,
        }
    }
}

impl Uplift for NoiseUplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64> {
        let total = width * height;
        if width == 0 || height == 0 {
            return Vec::new();
        }
        let noise = SdNoise::new(self.seed);
        let rate = self.rate;
        let scale = self.noise_scale;

        let mut map = vec![0.0; total];
        let fill_row = |y: usize, row: &mut [f64]| {
            let yf = y as f64 * scale;
            for (x, cell) in row.iter_mut().enumerate() {
                let n = noise.fbm2d(x as f64 * scale, yf, 4, 2.0, 0.5);
                let factor = (0.5 + 0.65 * n).clamp(0.0, 1.0);
                *cell = rate * factor;
            }
        };

        if total >= PAR_UPLIFT_PIXELS {
            map.par_chunks_mut(width)
                .enumerate()
                .for_each(|(y, row)| fill_row(y, row));
        } else {
            for (y, row) in map.chunks_mut(width).enumerate() {
                fill_row(y, row);
            }
        }
        map
    }
}

/// Disc-shaped uplift centered at `(center_x, center_y)` in uplift-map pixel coordinates
/// (Paper Fig. 13 top-right).
#[derive(Debug, Clone, Copy)]
pub struct DiscUplift {
    rate: f64,
    center_x: f64,
    center_y: f64,
    radius: f64,
    uniform_interior: bool,
    background_rate: f64,
}

impl DiscUplift {
    /// Smooth radially decaying disc uplift (`rate * (1 - r/R)^2` inside `radius`).
    pub fn new(rate: f64, center_x: f64, center_y: f64, radius: f64) -> Self {
        Self {
            rate,
            center_x,
            center_y,
            radius,
            uniform_interior: false,
            background_rate: 0.0,
        }
    }

    /// Piece-wise constant circular uplift disc matching Paper Fig. 13 top-right thumbnail.
    pub fn uniform_disc(
        rate: f64,
        center_x: f64,
        center_y: f64,
        radius: f64,
        background_rate: f64,
    ) -> Self {
        Self {
            rate,
            center_x,
            center_y,
            radius,
            uniform_interior: true,
            background_rate,
        }
    }
}

impl Uplift for DiscUplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64> {
        let total = width * height;
        if width == 0 || height == 0 {
            return Vec::new();
        }
        let mut map = vec![0.0; total];
        let fill_row = |y: usize, row: &mut [f64]| {
            let dy = y as f64 - self.center_y;
            for (x, cell) in row.iter_mut().enumerate() {
                let dx = x as f64 - self.center_x;
                let dist = (dx * dx + dy * dy).sqrt();
                *cell = if dist < self.radius {
                    if self.uniform_interior {
                        self.rate
                    } else {
                        let factor = 1.0 - (dist / self.radius);
                        self.background_rate
                            + (self.rate - self.background_rate) * factor * factor
                    }
                } else {
                    self.background_rate
                };
            }
        };

        if total >= PAR_UPLIFT_PIXELS {
            map.par_chunks_mut(width)
                .enumerate()
                .for_each(|(y, row)| fill_row(y, row));
        } else {
            for (y, row) in map.chunks_mut(width).enumerate() {
                fill_row(y, row);
            }
        }
        map
    }
}

/// Smooth linear gradient uplift (`0` to `rate` along `axis`: `0 = x`, `1 = y`, Paper Fig. 13 bottom-left).
#[derive(Debug, Clone, Copy)]
pub struct SmoothUplift {
    rate: f64,
    axis: u8,
}

impl SmoothUplift {
    pub fn new(rate: f64, axis: u8) -> Self {
        Self { rate, axis }
    }
}

impl Uplift for SmoothUplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64> {
        let total = width * height;
        if width == 0 || height == 0 {
            return Vec::new();
        }
        let denom_x = (width.saturating_sub(1).max(1)) as f64;
        let denom_y = (height.saturating_sub(1).max(1)) as f64;
        let mut map = vec![0.0; total];
        let fill_row = |y: usize, row: &mut [f64]| {
            if self.axis == 0 {
                for (x, cell) in row.iter_mut().enumerate() {
                    *cell = self.rate * (x as f64 / denom_x);
                }
            } else {
                let val = self.rate * (y as f64 / denom_y);
                row.fill(val);
            }
        };

        if total >= PAR_UPLIFT_PIXELS {
            map.par_chunks_mut(width)
                .enumerate()
                .for_each(|(y, row)| fill_row(y, row));
        } else {
            for (y, row) in map.chunks_mut(width).enumerate() {
                fill_row(y, row);
            }
        }
        map
    }
}

/// Piecewise stepped uplift bands along `axis` (Paper Fig. 13 bottom-right).
#[derive(Debug, Clone, Copy)]
pub struct PiecewiseUplift {
    rate: f64,
    axis: u8,
    bands: usize,
}

impl PiecewiseUplift {
    pub fn new(rate: f64, axis: u8, bands: usize) -> Self {
        Self {
            rate,
            axis,
            bands: bands.max(1),
        }
    }
}

impl Uplift for PiecewiseUplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64> {
        let total = width * height;
        if width == 0 || height == 0 {
            return Vec::new();
        }
        let denom_x = (width.saturating_sub(1).max(1)) as f64;
        let denom_y = (height.saturating_sub(1).max(1)) as f64;
        let b_count = self.bands as f64;
        let mut map = vec![0.0; total];
        let fill_row = |y: usize, row: &mut [f64]| {
            for (x, cell) in row.iter_mut().enumerate() {
                let coord = if self.axis == 0 {
                    x as f64 / denom_x
                } else {
                    y as f64 / denom_y
                };
                // Equal-width bands spanning (1/bands) ..= 1.0 (or 0 ..= 1 when bands > 1)
                let idx = (coord * b_count).floor().clamp(0.0, b_count - 1.0);
                let factor = (idx + 1.0) / b_count;
                *cell = self.rate * factor;
            }
        };

        if total >= PAR_UPLIFT_PIXELS {
            map.par_chunks_mut(width)
                .enumerate()
                .for_each(|(y, row)| fill_row(y, row));
        } else {
            for (y, row) in map.chunks_mut(width).enumerate() {
                fill_row(y, row);
            }
        }
        map
    }
}

/// User-provided custom uplift map.
#[derive(Debug, Clone)]
pub struct CustomUplift {
    map: Vec<f64>,
    _width: usize,
    _height: usize,
}

impl CustomUplift {
    pub fn new(width: usize, height: usize, map: Vec<f64>) -> Self {
        assert!(
            map.len() == width * height,
            "map size must match width*height"
        );
        Self {
            map,
            _width: width,
            _height: height,
        }
    }
}

impl Uplift for CustomUplift {
    fn generate(&self, _width: usize, _height: usize) -> Vec<f64> {
        self.map.clone()
    }
}
