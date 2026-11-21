pub struct StreamPowerEquation {
    k: f32,
    m: f32,
    n: f32,
}

impl StreamPowerEquation {
    pub fn new(k: f32, m: f32, n: f32) -> Self {
        Self { k, m, n }
    }

    pub fn erode(&self, drainage_area: f32, slope: f32) -> f32 {
        self.k * drainage_area.powf(self.m) * slope.powf(self.n)
    }
}
