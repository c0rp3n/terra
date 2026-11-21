use crate::{Vec2, Vec3, HashGrid, Rect, INVALID_TRIANGLE};
use crate::types::triangle::Triangle;
use crate::math;

use rand::{rngs::StdRng, Rng, SeedableRng};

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
    hash_grid: HashGrid,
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
            hash_grid,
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
                    (dir.x * self.config.inertia) - (grad.x * (1.0 - self.config.inertia)),
                    (dir.y * self.config.inertia) - (grad.y * (1.0 - self.config.inertia)),
                );
                p.x += dir.x;
                p.y += dir.y;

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

                let sediment_capacity = math::max(
                    -dh * speed * self.config.sediment_capacity_factor,
                    0.0,
                );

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
        let p0 = Vec3 { x: self.points[tri.v0].x, y: self.points[tri.v0].y, z: self.heights[tri.v0] };
        let p1 = Vec3 { x: self.points[tri.v1].x, y: self.points[tri.v1].y, z: self.heights[tri.v1] };
        let p2 = Vec3 { x: self.points[tri.v2].x, y: self.points[tri.v2].y, z: self.heights[tri.v2] };
        Triangle::spatial_interp(&p0, &p1, &p2, p)
    }

    fn compute_gradient(&self, tri: Triangle, p: &Vec2, h: f64) -> Vec2 {
        let p0 = &self.points[tri.v0];
        let p1 = &self.points[tri.v1];
        let p2 = &self.points[tri.v2];
        let h0 = self.heights[tri.v0];
        let h1 = self.heights[tri.v1];
        let h2 = self.heights[tri.v2];

        let e0 = Vec2::new(p0.x - p.x, p0.y - p.y);
        let e1 = Vec2::new(p1.x - p.x, p1.y - p.y);
        let e2 = Vec2::new(p2.x - p.x, p2.y - p.y);
        let d0 = h0 - h;
        let d1 = h1 - h;
        let d2 = h2 - h;

        if d0 > d1 && d0 > d2 {
            return Vec2::new(-e0.x / d0, -e0.y / d0);
        } else if d1 > d2 {
            return Vec2::new(-e1.x / d1, -e1.y / d1);
        } else {
            return Vec2::new(-e2.x / d2, -e2.y / d2);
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
