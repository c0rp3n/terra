pub struct SdNoise {
    seed: i32,
}

impl SdNoise {
    pub fn new(seed: i32) -> Self {
        Self { seed }
    }

    pub fn get(&self, x: f64, y: f64) -> f64 {
        let hash = self.hash(x as i32, y as i32, self.seed);
        ((hash % 256) as f64) / 255.0 - 0.5
    }

    fn hash(&self, x: i32, y: i32, seed: i32) -> i32 {
        let mut h = (x as i64) ^ ((y as i64) << 16);
        h ^= (seed as i64) << 32;
        h = h.wrapping_mul(6364136223846793005);
        h = (h ^ (h >> 29)).wrapping_mul(2246822507);
        h = h ^ (h >> 32);
        h as i32
    }
}
