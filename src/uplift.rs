pub struct Uplift {
    rate: f32,
}

impl Uplift {
    pub fn new(rate: f32) -> Self {
        Self { rate }
    }

    pub fn update(&self, heights: &mut [f32]) {
        for h in heights.iter_mut() {
            *h += self.rate;
        }
    }
}
