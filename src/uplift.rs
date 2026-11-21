pub struct Uplift {
    rate: f64,
}

impl Uplift {
    pub fn new(rate: f64) -> Self {
        Self { rate }
    }

    pub fn update(&self, heights: &mut [f64]) {
        for h in heights.iter_mut() {
            *h += self.rate;
        }
    }
}
