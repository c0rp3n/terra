use super::sdnoise::SdNoise;

pub struct ErosiveNoise {
    noise: SdNoise,
}

impl ErosiveNoise {
    pub fn new(seed: i32) -> Self {
        Self {
            noise: SdNoise::new(seed),
        }
    }

    pub fn get(&self, x: f64, y: f64) -> f64 {
        let n = self.noise.get(x, y);
        n + 0.1 * self.noise.get(x * 2.0, y * 2.0)
    }
}
