/// Detachment-limited Stream Power Equation `dh/dt = u - k * A^m * s^n`
/// (Whipple & Tucker 1999; Braun & Willett 2013; Cordonnier et al. 2016, Eq. 1 & Eq. 2).
#[derive(Debug, Clone, Copy)]
pub struct StreamPowerEquation {
    /// Erosion coefficient `k` (for `m = 0.5, n = 1.0`, units are `year^-1`).
    pub k: f64,
    /// Drainage area exponent `m` (typically `0.5`).
    pub m: f64,
    /// Slope exponent `n` (typically `1.0`).
    pub n: f64,
}

impl StreamPowerEquation {
    pub fn new(k: f64, m: f64, n: f64) -> Self {
        Self { k, m, n }
    }

    /// Evaluate instantaneous bedrock incision rate `k * A^m * s^n` for `A > 0, s > 0`.
    #[inline]
    pub fn erode(&self, drainage_area: f64, slope: f64) -> f64 {
        if drainage_area <= 0.0 || slope <= 0.0 || self.k <= 0.0 {
            return 0.0;
        }
        self.k * drainage_area.powf(self.m) * slope.powf(self.n)
    }

    /// Solve the implicit backward-Euler stream power update for node `i` flowing to receiver `j`
    /// whose new height `h_receiver_new = h_j(t + dt)` has already been computed (Sec. 5, Eq. 2):
    ///
    /// `(h_i(t + dt) - h_i(t)) / dt = u_i - k * A_i^m * ((h_i(t + dt) - h_j(t + dt)) / dist)^n`
    ///
    /// When `h_i(t) + dt * u_i <= h_j(t + dt)` (e.g. a submerged lake node below its outlet sill),
    /// stream incision is zero and `h_i(t + dt) = h_i(t) + dt * u_i`.
    #[inline]
    pub fn solve_implicit(
        &self,
        h_old: f64,
        h_receiver_new: f64,
        uplift_rate: f64,
        drainage_area: f64,
        dist: f64,
        dt: f64,
    ) -> f64 {
        let h_uplifted = h_old + dt * uplift_rate;
        if dt <= 0.0
            || self.k <= 0.0
            || drainage_area <= 0.0
            || dist <= 1e-12
            || h_uplifted <= h_receiver_new
        {
            return h_uplifted;
        }

        // Exact O(1) closed-form solution for n = 1 (Cordonnier et al. 2016, Eq. 2)
        if (self.n - 1.0).abs() < 1e-12 {
            let factor = (self.k * drainage_area.powf(self.m)) / dist;
            return (h_old + dt * (uplift_rate + factor * h_receiver_new)) / (1.0 + factor * dt);
        }

        // Safeguarded Newton-Raphson on `u = h_new - h_receiver_new in (0, u_max]` for n != 1:
        // g(u) = u - u_max + c * u^n = 0, with c = dt * k * A^m / dist^n > 0.
        let u_max = h_uplifted - h_receiver_new;
        let c = dt * self.k * drainage_area.powf(self.m) / dist.powf(self.n);
        let mut lo = 0.0;
        let mut hi = u_max;
        let mut u = 0.5 * u_max;
        let tol = 1e-12 * u_max.max(1.0);

        for _ in 0..32 {
            let u_pow_n_minus_1 = u.powf(self.n - 1.0);
            let g = u - u_max + c * u * u_pow_n_minus_1;
            if g.abs() <= tol {
                break;
            }
            if g < 0.0 {
                lo = u;
            } else {
                hi = u;
            }

            let dg = 1.0 + c * self.n * u_pow_n_minus_1;
            let next = u - g / dg;
            if next > lo && next < hi {
                u = next;
            } else {
                u = 0.5 * (lo + hi);
            }
            if (hi - lo) <= tol {
                break;
            }
        }

        h_receiver_new + u
    }
}

impl Default for StreamPowerEquation {
    /// Cordonnier et al. (2016) Section 6 default erosion parameters (`k = 5.61e-7 y^-1, m = 0.5, n = 1.0`).
    fn default() -> Self {
        Self {
            k: 5.61e-7,
            m: 0.5,
            n: 1.0,
        }
    }
}
