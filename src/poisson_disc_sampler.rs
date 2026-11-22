use crate::types::{Vec2, HashGrid, VecExt};
use crate::math;
use rand::{rngs::StdRng, Rng, SeedableRng};

pub struct PoissonDiscSampler {
    width: f64,
    height: f64,
    min_distance: f64,
    rng: StdRng,
    points: Vec<Vec2>,
    active: Vec<usize>,
    hash_grid: HashGrid,
}

impl PoissonDiscSampler {
    pub fn new() -> Self {
        let seed = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_secs();

        Self {
            width: 0.0,
            height: 0.0,
            min_distance: 0.0,
            rng: StdRng::seed_from_u64(seed),
            points: Vec::new(),
            active: Vec::new(),
            hash_grid: HashGrid::new(1, 1, 1.0),
        }
    }

    pub fn sample(
        &mut self,
        width: usize,
        height: usize,
        min_distance: f64,
        max_attempts: usize,
    ) -> Vec<Vec2> {
        self.width = width as f64;
        self.height = height as f64;
        self.min_distance = min_distance;

        self.hash_grid = HashGrid::new(width, height, min_distance);

        let point_estimate = 0.8 * ((width as f64) * (height as f64)) / (min_distance * min_distance);
        self.points.reserve(point_estimate as usize);

        let mut start = Vec2::new(
            self.random(self.width),
            self.random(self.height),
        );
        while !self.in_area(&start) {
            start[0] = self.random(self.width);
            start[1] = self.random(self.height);
        }

        self.add(&start);

        while !self.active.is_empty() {
            let idx = *self.active.last().unwrap();
            self.active.pop();

            let point = self.points[idx];

            for _ in 0..max_attempts {
                let p = self.point_around(&point);
                if self.in_area(&p) && !self.point_too_close(&p) {
                    self.add(&p);
                }
            }
        }

        let result = self.points.clone();
        self.points.clear();
        result
    }

    fn random(&mut self, range: f64) -> f64 {
        self.rng.gen_range(0.0..range)
    }

    fn point_around(&mut self, p: &Vec2) -> Vec2 {
        let radius = self.min_distance * math::sqrt(3.0).sqrt() * self.random(3.0);
        let angle = self.random(2.0 * math::PI);

        Vec2::new(
            p[0] + (angle.cos() * radius),
            p[1] + (angle.sin() * radius),
        )
    }

    fn in_area(&self, p: &Vec2) -> bool {
        p[0] > 0.0 && p[0] < self.width && p[1] > 0.0 && p[1] < self.height
    }

    fn add(&mut self, p: &Vec2) {
        let index = self.points.len();

        self.active.push(index);
        self.hash_grid.set(p, index);
        self.points.push(*p);
    }

    fn point_too_close(&self, p: &Vec2) -> bool {
        if !self.hash_grid.is_cell_empty(p) {
            return true;
        }

        let min_dist_squared = self.min_distance * self.min_distance;
        for &n in &self.hash_grid.get_neighbours(p, 2) {
            let pn = &self.points[n];
            if p.distance_squared(pn) < min_dist_squared {
                return true;
            }
        }

        false
    }
}

impl Default for PoissonDiscSampler {
    fn default() -> Self {
        Self::new()
    }
}
