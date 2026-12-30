use rand::{rngs::StdRng, Rng, SeedableRng};
use terra_math as math;
use terra_types::{HashGrid, Rect, Triangle, Vec2, Vec3, VecExt, INVALID_TRIANGLE};

pub struct HydraulicConfig {
    pub seed: i32,
    pub max_droplet_lifetime: usize,
    pub initial_speed: f64,
    pub erosion_radius: f64,
    pub sediment_capacity_factor: f64,
    pub erode_speed: f64,
    pub deposit_speed: f64,
    pub inertia: f64,
    pub gravity: f64,
    pub evaporate_speed: f64,
}

impl Default for HydraulicConfig {
    fn default() -> Self {
        Self {
            seed: 0,
            max_droplet_lifetime: 1000,
            initial_speed: 1.0,
            erosion_radius: 1.0,
            sediment_capacity_factor: 0.1f64,
            erode_speed: 0.1f64,
            deposit_speed: 0.1f64,
            inertia: 0.5f64,
            gravity: 9.8f64,
            evaporate_speed: 0.001f64,
        }
    }
}

pub struct HydraulicGraph {
    config: HydraulicConfig,
    points: Vec<Vec2>,
    _hash_grid: HashGrid,
    triangles: Vec<Triangle>,
    heights: Vec<f64>,
}

impl HydraulicGraph {
    pub fn new(
        points: Vec<Vec2>,
        hash_grid: HashGrid,
        triangles: Vec<Triangle>,
        heights: Vec<f64>,
        config: HydraulicConfig,
    ) -> Self {
        Self {
            config,
            points,
            _hash_grid: hash_grid,
            triangles,
            heights,
        }
    }

    pub fn erode(&mut self, droplets: usize, bounds: Rect<f64>) {
        let mut rng = StdRng::seed_from_u64(self.config.seed as u64);

        for _ in 0..droplets {
            let mut p = Vec2::new(
                rng.gen_range(bounds.x0..bounds.x1),
                rng.gen_range(bounds.y0..bounds.y1),
            );

            let mut dir = Vec2::default();
            let mut speed = self.config.initial_speed;
            let mut sediment = 0.0f64;

            let dn = self.find_nearest_node(&p);
            let tri = self.find_triangle(&p, dn);
            if tri == INVALID_TRIANGLE {
                continue;
            }

            let mut h = self.interpolate_height(tri, &p);

            for _ in 0..self.config.max_droplet_lifetime {
                let grad = self.compute_gradient(tri, &p, h);
                dir = Vec2::new(
                    (dir[0] * self.config.inertia) - (grad[0] * (1.0 - self.config.inertia)),
                    (dir[1] * self.config.inertia) - (grad[1] * (1.0 - self.config.inertia)),
                );
                p[0] += dir[0];
                p[1] += dir[1];

                if !bounds.within_extent(&p) {
                    break;
                }

                let nn = self.find_nearest_node(&p);
                let ntri = self.find_triangle(&p, nn);
                if ntri == INVALID_TRIANGLE {
                    break;
                }

                let nh = self.interpolate_height(ntri, &p);
                let dh = nh - h;

                let sediment_capacity =
                    math::max(-dh * speed * self.config.sediment_capacity_factor, 0.0);

                if sediment > sediment_capacity || dh > 0.0 {
                    let amount = math::min(sediment, dh);
                    self.deposit(ntri, &p, amount);
                    sediment -= amount;
                } else {
                    let amount = math::min(sediment_capacity - sediment, -dh);
                    let eroded = self.erode_node(nn, amount);
                    sediment += eroded;
                }

                speed = math::sqrt(speed * speed + dh * self.config.gravity);
                h = nh;
            }
        }
    }

    fn find_nearest_node(&self, p: &Vec2) -> usize {
        let mut min_dist = f64::MAX;
        let mut min_idx = 0;
        for (i, pt) in self.points.iter().enumerate() {
            let d = p.distance_squared(pt);
            if d < min_dist {
                min_dist = d;
                min_idx = i;
            }
        }
        min_idx
    }

    fn find_triangle(&self, p: &Vec2, node: usize) -> Triangle {
        for tri in &self.triangles {
            if tri.v0 == node || tri.v1 == node || tri.v2 == node {
                let p0 = &self.points[tri.v0];
                let p1 = &self.points[tri.v1];
                let p2 = &self.points[tri.v2];
                if Triangle::point_within(p0, p1, p2, p) {
                    return *tri;
                }
            }
        }
        INVALID_TRIANGLE
    }

    fn interpolate_height(&self, tri: Triangle, p: &Vec2) -> f64 {
        let p0 = Vec3::new(
            self.points[tri.v0][0],
            self.points[tri.v0][1],
            self.heights[tri.v0],
        );
        let p1 = Vec3::new(
            self.points[tri.v1][0],
            self.points[tri.v1][1],
            self.heights[tri.v1],
        );
        let p2 = Vec3::new(
            self.points[tri.v2][0],
            self.points[tri.v2][1],
            self.heights[tri.v2],
        );
        Triangle::spatial_interp(&p0, &p1, &p2, p)
    }

    fn compute_gradient(&self, tri: Triangle, p: &Vec2, h: f64) -> Vec2 {
        let p0 = &self.points[tri.v0];
        let p1 = &self.points[tri.v1];
        let p2 = &self.points[tri.v2];
        let h0 = self.heights[tri.v0];
        let h1 = self.heights[tri.v1];
        let h2 = self.heights[tri.v2];

        let e0 = Vec2::new(p0[0] - p[0], p0[1] - p[1]);
        let e1 = Vec2::new(p1[0] - p[0], p1[1] - p[1]);
        let e2 = Vec2::new(p2[0] - p[0], p2[1] - p[1]);
        let d0 = h0 - h;
        let d1 = h1 - h;
        let d2 = h2 - h;

        if d0 > d1 && d0 > d2 {
            Vec2::new(-e0[0] / d0, -e0[1] / d0)
        } else if d1 > d2 {
            Vec2::new(-e1[0] / d1, -e1[1] / d1)
        } else {
            Vec2::new(-e2[0] / d2, -e2[1] / d2)
        }
    }

    fn deposit(&mut self, tri: Triangle, p: &Vec2, amount: f64) {
        let d0 = p.distance(&self.points[tri.v0]);
        let d1 = p.distance(&self.points[tri.v1]);
        let d2 = p.distance(&self.points[tri.v2]);
        let total = d0 + d1 + d2;
        self.heights[tri.v0] += amount * (d0 / total);
        self.heights[tri.v1] += amount * (d1 / total);
        self.heights[tri.v2] += amount * (d2 / total);
    }

    fn erode_node(&mut self, node: usize, amount: f64) -> f64 {
        let actual = math::min(amount, self.heights[node]);
        self.heights[node] -= actual;
        actual
    }

    pub fn heights(&self) -> &[f64] {
        &self.heights
    }

    pub fn points(&self) -> &[Vec2] {
        &self.points
    }

    pub fn triangles(&self) -> &[Triangle] {
        &self.triangles
    }
}
