use crate::types::{Vec2, HashGrid};
use crate::math;
use rand::{rngs::StdRng, Rng, SeedableRng};

pub struct PoissonDiscSampler {
    width: f32,
    height: f32,
    min_distance: f32,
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
        min_distance: f32,
        max_attempts: usize,
    ) -> Vec<Vec2> {
        self.width = width as f32;
        self.height = height as f32;
        self.min_distance = min_distance;

        self.hash_grid = HashGrid::new(width, height, min_distance);

        let point_estimate = 0.8 * ((width as f32) * (height as f32)) / (min_distance * min_distance);
        self.points.reserve(point_estimate as usize);

        let mut start = Vec2 {
            x: self.random(self.width),
            y: self.random(self.height),
        };
        while !self.in_area(&start) {
            start.x = self.random(self.width);
            start.y = self.random(self.height);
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

    fn random(&mut self, range: f32) -> f32 {
        self.rng.gen_range(0.0..range)
    }

    fn point_around(&mut self, p: &Vec2) -> Vec2 {
        let radius = self.min_distance * math::sqrt(3.0).sqrt() * self.random(3.0);
        let angle = self.random((2.0 * math::PI) as f32);

        Vec2 {
            x: p.x + (angle.cos() * radius),
            y: p.y + (angle.sin() * radius),
        }
    }

    fn in_area(&self, p: &Vec2) -> bool {
        p.x > 0.0 && p.x < self.width && p.y > 0.0 && p.y < self.height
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
