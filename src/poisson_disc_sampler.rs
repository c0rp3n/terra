use crate::math;
use crate::types::{HashGrid, Vec2, VecExt};
use rand::{rngs::StdRng, Rng, SeedableRng};

/// Result of sampling a 2D rectangular domain with optional perimeter river-mouth points.
#[derive(Debug, Clone)]
pub struct SampledDomain {
    pub points: Vec<Vec2>,
    pub is_external: Vec<bool>,
}

pub struct PoissonDiscSampler {
    width: f64,
    height: f64,
    min_distance: f64,
    rng: StdRng,
    points: Vec<Vec2>,
    is_external: Vec<bool>,
    active: Vec<usize>,
    hash_grid: HashGrid,
}

impl PoissonDiscSampler {
    pub fn new() -> Self {
        Self::with_seed(0x5EED_CAFE_1234_5678)
    }

    pub fn with_seed(seed: u64) -> Self {
        Self {
            width: 0.0,
            height: 0.0,
            min_distance: 0.0,
            rng: StdRng::seed_from_u64(seed),
            points: Vec::new(),
            is_external: Vec::new(),
            active: Vec::new(),
            hash_grid: HashGrid::new(1, 1, 1.0),
        }
    }

    /// Sample interior points strictly inside `(0, width) x (0, height)`.
    pub fn sample(
        &mut self,
        width: usize,
        height: usize,
        min_distance: f64,
        max_attempts: usize,
    ) -> Vec<Vec2> {
        self.sample_domain(width as f64, height as f64, min_distance, max_attempts, false)
            .points
    }

    /// Sample domain `[0, width] x [0, height]` using Bridson's algorithm.
    ///
    /// When `include_boundary` is `true`, perimeter nodes (including the 4 corners) are placed
    /// along the border at spacing `<= min_distance` and flagged in `is_external`. By Gabriel's
    /// circle property, every border segment is guaranteed to be an edge of the Delaunay hull.
    pub fn sample_domain(
        &mut self,
        width: f64,
        height: f64,
        min_distance: f64,
        max_attempts: usize,
        include_boundary: bool,
    ) -> SampledDomain {
        assert!(width > 0.0 && height > 0.0 && min_distance > 0.0);
        self.width = width;
        self.height = height;
        self.min_distance = min_distance;

        self.points.clear();
        self.is_external.clear();
        self.active.clear();
        self.hash_grid = HashGrid::from_domain(width, height, min_distance);

        let point_estimate = (0.85 * (width * height) / (min_distance * min_distance)) as usize;
        self.points.reserve(point_estimate + 64);
        self.is_external.reserve(point_estimate + 64);

        if include_boundary {
            self.seed_boundary();
        } else {
            let start = Vec2::new(
                self.rng.gen_range(0.0..width),
                self.rng.gen_range(0.0..height),
            );
            let start = Vec2::new(
                start[0].clamp(1e-6 * width, width * (1.0 - 1e-6)),
                start[1].clamp(1e-6 * height, height * (1.0 - 1e-6)),
            );
            self.add(&start, false);
        }

        while !self.active.is_empty() {
            let active_pos = self.rng.gen_range(0..self.active.len());
            let idx = self.active[active_pos];
            let point = self.points[idx];

            let mut found = false;
            for _ in 0..max_attempts {
                let candidate = self.point_around(&point);
                if self.in_interior(&candidate) && !self.point_too_close(&candidate) {
                    self.add(&candidate, false);
                    found = true;
                    break;
                }
            }

            if !found {
                self.active.swap_remove(active_pos);
            }
        }

        SampledDomain {
            points: std::mem::take(&mut self.points),
            is_external: std::mem::take(&mut self.is_external),
        }
    }

    fn seed_boundary(&mut self) {
        let nx = (self.width / self.min_distance).ceil().max(1.0) as usize;
        let ny = (self.height / self.min_distance).ceil().max(1.0) as usize;
        let dx = self.width / nx as f64;
        let dy = self.height / ny as f64;

        // Bottom edge: (0, 0) -> (W - dx, 0)
        for i in 0..nx {
            let p = Vec2::new(i as f64 * dx, 0.0);
            self.add(&p, true);
        }
        // Right edge: (W, 0) -> (W, H - dy)
        for j in 0..ny {
            let p = Vec2::new(self.width, j as f64 * dy);
            self.add(&p, true);
        }
        // Top edge: (W, H) -> (dx, H)
        for i in 0..nx {
            let p = Vec2::new((nx - i) as f64 * dx, self.height);
            self.add(&p, true);
        }
        // Left edge: (0, H) -> (0, dy)
        for j in 0..ny {
            let p = Vec2::new(0.0, (ny - j) as f64 * dy);
            self.add(&p, true);
        }
    }

    fn point_around(&mut self, p: &Vec2) -> Vec2 {
        // Uniform area distribution on the annulus [min_distance, 2 * min_distance]
        let u: f64 = self.rng.gen_range(0.0..1.0);
        let radius = self.min_distance * (1.0 + 3.0 * u).sqrt();
        let angle = self.rng.gen_range(0.0..(2.0 * math::PI));

        Vec2::new(p[0] + angle.cos() * radius, p[1] + angle.sin() * radius)
    }

    #[inline]
    fn in_interior(&self, p: &Vec2) -> bool {
        p[0] > 0.0 && p[0] < self.width && p[1] > 0.0 && p[1] < self.height
    }

    fn add(&mut self, p: &Vec2, external: bool) {
        let index = self.points.len();
        self.active.push(index);
        self.hash_grid.set(p, index);
        self.points.push(*p);
        self.is_external.push(external);
    }

    fn point_too_close(&self, p: &Vec2) -> bool {
        let min_dist_squared = self.min_distance * self.min_distance;
        for n in self.hash_grid.get_neighbours(p, 2) {
            if p.distance_squared(&self.points[n]) < min_dist_squared {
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
