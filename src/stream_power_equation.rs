#[derive(Clone, Copy)]
pub struct StreamPowerEquation {
    k: f64,
    m: f64,
    n: f64,
}

impl StreamPowerEquation {
    pub fn new(k: f64, m: f64, n: f64) -> Self {
        Self { k, m, n }
    }

    pub fn erode(&self, drainage_area: f64, slope: f64) -> f64 {
        self.k * drainage_area.powf(self.m) * slope.powf(self.n)
    }
}
