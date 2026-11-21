use crate::noise::SdNoise;
use crate::types::Vec2;

pub struct Uplift {
    rate: f64,
    noise: SdNoise,
    noise_scale: f64,
}

impl Uplift {
    pub fn new(rate: f64, seed: i32, noise_scale: f64) -> Self {
        Self {
            rate,
            noise: SdNoise::new(seed),
            noise_scale,
        }
    }

    pub fn update(&self, points: &[Vec2], heights: &mut [f64]) {
        for i in 0..points.len() {
            // Use noise to create varying uplift rates (fault lines)
            let uplift_factor = 1.0 + self.noise.get(points[i][0] * self.noise_scale, points[i][1] * self.noise_scale);
            heights[i] += self.rate * uplift_factor;
        }
    }
}
