use crate::noise::SdNoise;
use crate::types::Vec2;

/// Uplift pattern trait - generates a heightmap of uplift rates
/// The heightmap is sampled at each point's location to determine uplift rate
pub trait Uplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64>;
}

/// Sample an uplift map at a given point using bilinear interpolation
pub fn sample_uplift_map(map: &[f64], width: usize, height: usize, x: f64, y: f64) -> f64 {
    // Clamp to map bounds
    let x = x.clamp(0.0, (width - 1) as f64);
    let y = y.clamp(0.0, (height - 1) as f64);

    let x0 = x.floor() as usize;
    let y0 = y.floor() as usize;
    let x1 = (x0 + 1).min(width - 1);
    let y1 = (y0 + 1).min(height - 1);

    let fx = x - x0 as f64;
    let fy = y - y0 as f64;

    // Bilinear interpolation
    let v00 = map[y0 * width + x0];
    let v10 = map[y0 * width + x1];
    let v01 = map[y1 * width + x0];
    let v11 = map[y1 * width + x1];

    let v0 = v00 + (v10 - v00) * fx;
    let v1 = v01 + (v11 - v01) * fx;
    v0 + (v1 - v0) * fy
}

/// Constant uniform uplift everywhere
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

/// Noise-driven uplift (fault lines)
pub struct NoiseUplift {
    rate: f64,
    seed: i32,
    noise_scale: f64,
}

impl NoiseUplift {
    pub fn new(rate: f64, seed: i32, noise_scale: f64) -> Self {
        Self { rate, seed, noise_scale }
    }
}

impl Uplift for NoiseUplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64> {
        let noise = SdNoise::new(self.seed);
        let mut map = Vec::with_capacity(width * height);
        for y in 0..height {
            for x in 0..width {
                let factor = 1.0 + noise.get(x as f64 * self.noise_scale, y as f64 * self.noise_scale);
                map.push(self.rate * factor);
            }
        }
        map
    }
}

/// Disc-shaped uplift (bump at center)
pub struct DiscUplift {
    rate: f64,
    center_x: f64,
    center_y: f64,
    radius: f64,
}

impl DiscUplift {
    pub fn new(rate: f64, center_x: f64, center_y: f64, radius: f64) -> Self {
        Self { rate, center_x, center_y, radius }
    }
}

impl Uplift for DiscUplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64> {
        let mut map = Vec::with_capacity(width * height);
        for y in 0..height {
            for x in 0..width {
                let dx = x as f64 - self.center_x;
                let dy = y as f64 - self.center_y;
                let dist = (dx * dx + dy * dy).sqrt();
                if dist < self.radius {
                    let factor = 1.0 - (dist / self.radius);
                    map.push(self.rate * factor * factor);
                } else {
                    map.push(0.0);
                }
            }
        }
        map
    }
}

/// Smooth linear gradient uplift (0 to 1 along one axis)
pub struct SmoothUplift {
    rate: f64,
    axis: u8, // 0 = x, 1 = y
}

impl SmoothUplift {
    pub fn new(rate: f64, axis: u8) -> Self {
        Self { rate, axis }
    }
}

impl Uplift for SmoothUplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64> {
        let mut map = Vec::with_capacity(width * height);
        for y in 0..height {
            for x in 0..width {
                let factor = if self.axis == 0 {
                    x as f64 / (width - 1) as f64
                } else {
                    y as f64 / (height - 1) as f64
                };
                map.push(self.rate * factor);
            }
        }
        map
    }
}

/// Piecewise banded uplift (stepped bands)
pub struct PiecewiseUplift {
    rate: f64,
    axis: u8,
    bands: usize,
}

impl PiecewiseUplift {
    pub fn new(rate: f64, axis: u8, bands: usize) -> Self {
        Self { rate, axis, bands }
    }
}

impl Uplift for PiecewiseUplift {
    fn generate(&self, width: usize, height: usize) -> Vec<f64> {
        let mut map = Vec::with_capacity(width * height);
        for y in 0..height {
            for x in 0..width {
                let coord = if self.axis == 0 {
                    x as f64 / (width - 1) as f64
                } else {
                    y as f64 / (height - 1) as f64
                };
                let band = (coord * self.bands as f64).floor() / self.bands as f64;
                map.push(self.rate * band);
            }
        }
        map
    }
}

/// User-provided custom uplift map
pub struct CustomUplift {
    map: Vec<f64>,
    width: usize,
    height: usize,
}

impl CustomUplift {
    pub fn new(width: usize, height: usize, map: Vec<f64>) -> Self {
        assert!(map.len() == width * height, "map size must match width*height");
        Self { map, width, height }
    }
}

impl Uplift for CustomUplift {
    fn generate(&self, _width: usize, _height: usize) -> Vec<f64> {
        self.map.clone()
    }
}
