use super::sdnoise::SdNoise;

/// Gradient-damped erosive multi-octave noise (IQ / Musgrave style).
pub struct ErosiveNoise {
    noise: SdNoise,
    octaves: u8,
    lacunarity: f64,
    persistence: f64,
}

impl ErosiveNoise {
    pub fn new(seed: i32) -> Self {
        Self {
            noise: SdNoise::new(seed),
            octaves: 5,
            lacunarity: 2.0,
            persistence: 0.5,
        }
    }

    pub fn with_params(seed: i32, octaves: u8, lacunarity: f64, persistence: f64) -> Self {
        Self {
            noise: SdNoise::new(seed),
            octaves,
            lacunarity,
            persistence,
        }
    }

    pub fn get(&self, x: f64, y: f64) -> f64 {
        let mut sum = 0.0;
        let mut amp = 1.0;
        let mut amp_sum = 0.0;
        let mut freq = 1.0;
        let mut grad_x = 0.0;
        let mut grad_y = 0.0;

        for oct in 0..self.octaves.max(1) {
            let offset = (oct as f64) * 23.5;
            let (n, dx, dy) = self
                .noise
                .get_with_derivative(x * freq + offset, y * freq + offset);
            grad_x += dx;
            grad_y += dy;
            let damping = 1.0 / (1.0 + grad_x * grad_x + grad_y * grad_y);
            sum += amp * n * damping;
            amp_sum += amp;
            amp *= self.persistence;
            freq *= self.lacunarity;
        }

        if amp_sum > 0.0 {
            (sum / amp_sum).clamp(-1.0, 1.0)
        } else {
            0.0
        }
    }
}
