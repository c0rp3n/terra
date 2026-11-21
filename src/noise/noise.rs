use super::sdnoise::SdNoise;
use super::erosive::ErosiveNoise;

pub struct Noise {
    sd_noise: SdNoise,
    erosive_noise: ErosiveNoise,
}

impl Noise {
    pub fn new(seed: i32) -> Self {
        Self {
            sd_noise: SdNoise::new(seed),
            erosive_noise: ErosiveNoise::new(seed),
        }
    }

    pub fn get(&self, x: f32, y: f32) -> f32 {
        self.sd_noise.get(x, y)
    }

    pub fn erosive(&self, x: f32, y: f32) -> f32 {
        self.erosive_noise.get(x, y)
    }
}
