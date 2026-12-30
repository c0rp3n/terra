use std::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

const GRAD2: [(f64, f64); 8] = [
    (1.0, 0.0),
    (-1.0, 0.0),
    (0.0, 1.0),
    (0.0, -1.0),
    (FRAC_1_SQRT_2, FRAC_1_SQRT_2),
    (-FRAC_1_SQRT_2, FRAC_1_SQRT_2),
    (FRAC_1_SQRT_2, -FRAC_1_SQRT_2),
    (-FRAC_1_SQRT_2, -FRAC_1_SQRT_2),
];

const GRAD3: [(f64, f64, f64); 12] = [
    (1.0, 1.0, 0.0),
    (-1.0, 1.0, 0.0),
    (1.0, -1.0, 0.0),
    (-1.0, -1.0, 0.0),
    (1.0, 0.0, 1.0),
    (-1.0, 0.0, 1.0),
    (1.0, 0.0, -1.0),
    (-1.0, 0.0, -1.0),
    (0.0, 1.0, 1.0),
    (0.0, -1.0, 1.0),
    (0.0, 1.0, -1.0),
    (0.0, -1.0, -1.0),
];

/// Deterministic scalar 2D and 3D gradient Perlin noise with analytical derivatives and fBm.
#[derive(Debug, Clone, Copy)]
pub struct SdNoise {
    seed: i32,
}

impl SdNoise {
    pub fn new(seed: i32) -> Self {
        Self { seed }
    }

    pub fn seed(&self) -> i32 {
        self.seed
    }

    #[inline]
    fn fade(t: f64) -> f64 {
        t * t * t * (t * (t * 6.0 - 15.0) + 10.0)
    }

    #[inline]
    fn dfade(t: f64) -> f64 {
        30.0 * t * t * (t * (t - 2.0) + 1.0)
    }

    #[inline]
    fn lerp(a: f64, b: f64, t: f64) -> f64 {
        a + t * (b - a)
    }

    #[inline]
    fn hash2(&self, x: i32, y: i32) -> usize {
        let mut h = (x as i64 as u64).wrapping_mul(0x9E3779B97F4A7C15);
        h ^= (y as i64 as u64).wrapping_mul(0xBF58476D1CE4E5B9);
        h ^= (self.seed as i64 as u64).wrapping_mul(0x94D049BB133111EB);
        h = (h ^ (h >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        h = (h ^ (h >> 27)).wrapping_mul(0x94D049BB133111EB);
        h ^= h >> 31;
        (h as usize) & 7
    }

    #[inline]
    fn hash3(&self, x: i32, y: i32, z: i32) -> usize {
        let mut h = (x as i64 as u64).wrapping_mul(0x9E3779B97F4A7C15);
        h ^= (y as i64 as u64).wrapping_mul(0xBF58476D1CE4E5B9);
        h ^= (z as i64 as u64).wrapping_mul(0x94D049BB133111EB);
        h ^= (self.seed as i64 as u64).wrapping_mul(0xD6E8FEB86659FD93);
        h = (h ^ (h >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        h = (h ^ (h >> 27)).wrapping_mul(0x94D049BB133111EB);
        h ^= h >> 31;
        (h as usize) % 12
    }

    /// Evaluate smooth 2D gradient Perlin noise in `[-1.0, 1.0]`.
    pub fn get(&self, x: f64, y: f64) -> f64 {
        self.get_with_derivative(x, y).0
    }

    /// Evaluate smooth 2D gradient Perlin noise and its analytical gradient `(value, dx, dy)`.
    pub fn get_with_derivative(&self, x: f64, y: f64) -> (f64, f64, f64) {
        let x0 = x.floor();
        let y0 = y.floor();
        let ix = x0 as i32;
        let iy = y0 as i32;

        let fx = x - x0;
        let fy = y - y0;

        let u = Self::fade(fx);
        let v = Self::fade(fy);
        let du = Self::dfade(fx);
        let dv = Self::dfade(fy);

        let g00 = GRAD2[self.hash2(ix, iy)];
        let g10 = GRAD2[self.hash2(ix.wrapping_add(1), iy)];
        let g01 = GRAD2[self.hash2(ix, iy.wrapping_add(1))];
        let g11 = GRAD2[self.hash2(ix.wrapping_add(1), iy.wrapping_add(1))];

        let n00 = g00.0 * fx + g00.1 * fy;
        let n10 = g10.0 * (fx - 1.0) + g10.1 * fy;
        let n01 = g01.0 * fx + g01.1 * (fy - 1.0);
        let n11 = g11.0 * (fx - 1.0) + g11.1 * (fy - 1.0);

        let k0 = n00;
        let k1 = n10 - n00;
        let k2 = n01 - n00;
        let k3 = n00 - n10 - n01 + n11;

        let val = (k0 + k1 * u + k2 * v + k3 * u * v) * SQRT_2;
        let dx = (g00.0 + (g10.0 - g00.0) * u + (g01.0 - g00.0) * v
            + (g00.0 - g10.0 - g01.0 + g11.0) * u * v
            + du * (k1 + k3 * v))
            * SQRT_2;
        let dy = (g00.1 + (g10.1 - g00.1) * u + (g01.1 - g00.1) * v
            + (g00.1 - g10.1 - g01.1 + g11.1) * u * v
            + dv * (k2 + k3 * u))
            * SQRT_2;

        (val.clamp(-1.0, 1.0), dx, dy)
    }

    /// Evaluate smooth 3D gradient Perlin noise in `[-1.0, 1.0]`.
    pub fn get3d(&self, x: f64, y: f64, z: f64) -> f64 {
        let x0 = x.floor();
        let y0 = y.floor();
        let z0 = z.floor();
        let ix = x0 as i32;
        let iy = y0 as i32;
        let iz = z0 as i32;

        let fx = x - x0;
        let fy = y - y0;
        let fz = z - z0;

        let u = Self::fade(fx);
        let v = Self::fade(fy);
        let w = Self::fade(fz);

        let dot3 = |gx: i32, gy: i32, gz: i32, dx: f64, dy: f64, dz: f64| -> f64 {
            let g = GRAD3[self.hash3(gx, gy, gz)];
            g.0 * dx + g.1 * dy + g.2 * dz
        };

        let n000 = dot3(ix, iy, iz, fx, fy, fz);
        let n100 = dot3(ix.wrapping_add(1), iy, iz, fx - 1.0, fy, fz);
        let n010 = dot3(ix, iy.wrapping_add(1), iz, fx, fy - 1.0, fz);
        let n110 = dot3(
            ix.wrapping_add(1),
            iy.wrapping_add(1),
            iz,
            fx - 1.0,
            fy - 1.0,
            fz,
        );
        let n001 = dot3(ix, iy, iz.wrapping_add(1), fx, fy, fz - 1.0);
        let n101 = dot3(
            ix.wrapping_add(1),
            iy,
            iz.wrapping_add(1),
            fx - 1.0,
            fy,
            fz - 1.0,
        );
        let n011 = dot3(
            ix,
            iy.wrapping_add(1),
            iz.wrapping_add(1),
            fx,
            fy - 1.0,
            fz - 1.0,
        );
        let n111 = dot3(
            ix.wrapping_add(1),
            iy.wrapping_add(1),
            iz.wrapping_add(1),
            fx - 1.0,
            fy - 1.0,
            fz - 1.0,
        );

        let nx00 = Self::lerp(n000, n100, u);
        let nx10 = Self::lerp(n010, n110, u);
        let nx01 = Self::lerp(n001, n101, u);
        let nx11 = Self::lerp(n011, n111, u);

        let nxy0 = Self::lerp(nx00, nx10, v);
        let nxy1 = Self::lerp(nx01, nx11, v);

        Self::lerp(nxy0, nxy1, w).clamp(-1.0, 1.0)
    }

    /// Normalized multi-octave 2D fractional Brownian motion in `[-1.0, 1.0]`.
    pub fn fbm2d(&self, x: f64, y: f64, octaves: u8, lacunarity: f64, persistence: f64) -> f64 {
        let mut sum = 0.0;
        let mut amp = 1.0;
        let mut amp_sum = 0.0;
        let mut freq = 1.0;

        for oct in 0..octaves.max(1) {
            // Offset each octave slightly to decorrelate grid axes across octaves
            let offset = (oct as f64) * 31.7;
            sum += amp * self.get(x * freq + offset, y * freq + offset);
            amp_sum += amp;
            amp *= persistence;
            freq *= lacunarity;
        }

        if amp_sum > 0.0 {
            (sum / amp_sum).clamp(-1.0, 1.0)
        } else {
            0.0
        }
    }

    /// Normalized multi-octave 3D fractional Brownian motion in `[-1.0, 1.0]`.
    pub fn fbm3d(
        &self,
        x: f64,
        y: f64,
        z: f64,
        octaves: u8,
        lacunarity: f64,
        persistence: f64,
    ) -> f64 {
        let mut sum = 0.0;
        let mut amp = 1.0;
        let mut amp_sum = 0.0;
        let mut freq = 1.0;

        for oct in 0..octaves.max(1) {
            let offset = (oct as f64) * 19.3;
            sum += amp * self.get3d(x * freq + offset, y * freq + offset, z * freq + offset);
            amp_sum += amp;
            amp *= persistence;
            freq *= lacunarity;
        }

        if amp_sum > 0.0 {
            (sum / amp_sum).clamp(-1.0, 1.0)
        } else {
            0.0
        }
    }
}

impl Default for SdNoise {
    fn default() -> Self {
        Self::new(0)
    }
}
