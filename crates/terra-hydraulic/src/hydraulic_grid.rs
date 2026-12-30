use rand::{rngs::StdRng, Rng, SeedableRng};
use terra_math as math;
use terra_types::{Rect, Vec2, VecExt};

pub struct HydraulicConfig {
    pub seed: i32,
    pub max_droplet_lifetime: usize,
    pub initial_speed: f64,
    pub initial_water_volume: f64,
    pub erosion_radius: f64,
    pub sediment_capacity_factor: f64,
    pub min_sediment_capacity: f64,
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
            initial_water_volume: 1.0,
            erosion_radius: 1.0,
            sediment_capacity_factor: 0.1,
            min_sediment_capacity: 0.0,
            erode_speed: 0.1,
            deposit_speed: 0.1,
            inertia: 0.5,
            gravity: 9.8,
            evaporate_speed: 0.001,
        }
    }
}

pub struct HydraulicGrid {
    config: HydraulicConfig,
    width: usize,
    height: usize,
    heights: Vec<f64>,
    weights: Vec<Vec<(usize, f64)>>,
}

impl HydraulicGrid {
    pub fn new(width: usize, height: usize, heights: Vec<f64>, config: HydraulicConfig) -> Self {
        let weights = vec![vec![]; width * height];
        let mut grid = Self {
            config,
            width,
            height,
            heights,
            weights,
        };
        grid.init_weights();
        grid
    }

    fn init_weights(&mut self) {
        let iradius = math::ceil(self.config.erosion_radius) as usize;
        let radius = self.config.erosion_radius;
        let r2 = radius * radius;

        for y in 0..self.height {
            for x in 0..self.width {
                let offset = y * self.width + x;

                let mut weights = Vec::new();
                let mut weight_sum = 0.0f64;

                let min_x = x.saturating_sub(iradius);
                let min_y = y.saturating_sub(iradius);
                let max_x = if x + iradius + 1 < self.width {
                    x + iradius + 1
                } else {
                    self.width
                };
                let max_y = if y + iradius + 1 < self.height {
                    y + iradius + 1
                } else {
                    self.height
                };

                for i in min_y..max_y {
                    for j in min_x..max_x {
                        let offset_ij = i * self.width + j;
                        let dx = j as f64 - x as f64;
                        let dy = i as f64 - y as f64;
                        let dist2 = dx * dx + dy * dy;
                        if dist2 > r2 {
                            continue;
                        }
                        let dist = math::sqrt(dist2);
                        weights.push((offset_ij, dist));
                        weight_sum += dist;
                    }
                }

                let mut normalized = Vec::with_capacity(weights.len());
                for (idx, dist) in weights {
                    normalized.push((idx, dist / weight_sum));
                }
                self.weights[offset] = normalized;
            }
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
            let mut water = self.config.initial_water_volume;
            let mut sediment = 0.0f64;

            let (dx, dy) = self.droplet_node(p);
            let mut dw = self.droplet_node_weights(p, dx, dy);
            let (mut n00, mut n01, mut n10, mut n11) = self.droplet_nodes(p, dx, dy);

            let mut h = self.droplet_height(dw, n00, n01, n10, n11);

            for _ in 0..self.config.max_droplet_lifetime {
                let grad = self.droplet_gradient(dw, n00, n01, n10, n11);
                let inertia = self.config.inertia;
                let new_dir = Vec2::new(
                    dir[0] * inertia - grad[0] * (1.0 - inertia),
                    dir[1] * inertia - grad[1] * (1.0 - inertia),
                );
                dir = new_dir.normalized();

                let new_p = Vec2::new(p[0] + dir[0], p[1] + dir[1]);

                if (dir[0] == 0.0 && dir[1] == 0.0)
                    || new_p[0] < 0.0
                    || new_p[0] >= (self.width - 1) as f64
                    || new_p[1] < 0.0
                    || new_p[1] >= (self.height - 1) as f64
                {
                    break;
                }

                let (ndx, ndy) = self.droplet_node(new_p);
                let ndw = self.droplet_node_weights(new_p, ndx, ndy);
                let (nn00, nn01, nn10, nn11) = self.droplet_nodes(new_p, ndx, ndy);

                let nh = self.droplet_height(ndw, nn00, nn01, nn10, nn11);
                let dh = nh - h;

                let sediment_capacity = math::max(
                    -dh * speed * water * self.config.sediment_capacity_factor,
                    self.config.min_sediment_capacity,
                );

                if sediment > sediment_capacity || dh > 0.0 {
                    let amount_to_deposit = if dh > 0.0 {
                        math::min(dh, sediment)
                    } else {
                        (sediment - sediment_capacity) * self.config.deposit_speed
                    };
                    sediment -= amount_to_deposit;

                    self.heights[nn00] += amount_to_deposit * (1.0 - ndw.x) * (1.0 - ndw.y);
                    self.heights[nn01] += amount_to_deposit * ndw.x * (1.0 - ndw.y);
                    self.heights[nn10] += amount_to_deposit * (1.0 - ndw.x) * ndw.y;
                    self.heights[nn11] += amount_to_deposit * ndw.x * ndw.y;
                } else {
                    let amount_to_erode = math::min(
                        (sediment_capacity - sediment) * self.config.erode_speed,
                        -dh,
                    );

                    for (idx, weight) in &self.weights[nn00] {
                        let weighed_erode_amount = amount_to_erode * weight;
                        let ds = if self.heights[*idx] < weighed_erode_amount {
                            self.heights[*idx]
                        } else {
                            weighed_erode_amount
                        };
                        self.heights[*idx] -= ds;
                        sediment += ds;
                    }
                }

                speed = math::sqrt(speed * speed + dh * self.config.gravity);
                water *= 1.0 - self.config.evaporate_speed;
                h = nh;
                p = new_p;
                dw = ndw;
                n00 = nn00;
                n01 = nn01;
                n10 = nn10;
                n11 = nn11;
            }
        }
    }

    fn droplet_node(&self, p: Vec2) -> (usize, usize) {
        (p.x as usize, p.y as usize)
    }

    fn droplet_nodes(&self, _p: Vec2, x: usize, y: usize) -> (usize, usize, usize, usize) {
        let n00 = y * self.width + x;
        let n01 = n00 + 1;
        let n10 = n00 + self.width;
        let n11 = n10 + 1;
        (n00, n01, n10, n11)
    }

    fn droplet_node_weights(&self, p: Vec2, x: usize, y: usize) -> Vec2 {
        Vec2::new(math::abs(p.x - x as f64), math::abs(p.y - y as f64))
    }

    fn droplet_height(
        &self,
        weights: Vec2,
        n00: usize,
        n01: usize,
        n10: usize,
        n11: usize,
    ) -> f64 {
        let h00 = self.heights[n00];
        let h01 = self.heights[n01];
        let h10 = self.heights[n10];
        let h11 = self.heights[n11];

        let h00_01 = math::lerp(h00, h01, weights.x);
        let h10_11 = math::lerp(h10, h11, weights.x);
        math::lerp(h00_01, h10_11, weights.y)
    }

    fn droplet_gradient(
        &self,
        weights: Vec2,
        n00: usize,
        n01: usize,
        n10: usize,
        n11: usize,
    ) -> Vec2 {
        let h00 = self.heights[n00];
        let h01 = self.heights[n01];
        let h10 = self.heights[n10];
        let h11 = self.heights[n11];

        let gx = (h10 - h11) * (1.0 - weights.x) + (h00 - h01) * weights.x;
        let gy = (h00 - h10) * (1.0 - weights.y) + (h01 - h11) * weights.y;
        Vec2::new(gx, gy)
    }

    pub fn heights(&self) -> &[f64] {
        &self.heights
    }

    pub fn width(&self) -> usize {
        self.width
    }

    pub fn height(&self) -> usize {
        self.height
    }
}
