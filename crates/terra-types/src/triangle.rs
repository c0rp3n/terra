use super::{Vec2, Vec3, Vec3Ext};

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Triangle {
    pub v0: usize,
    pub v1: usize,
    pub v2: usize,
}

impl Triangle {
    pub fn new(v0: usize, v1: usize, v2: usize) -> Self {
        Self { v0, v1, v2 }
    }

    pub fn vert_indices(&self) -> [usize; 3] {
        [self.v0, self.v1, self.v2]
    }

    pub fn area(a: &Vec2, b: &Vec2, c: &Vec2) -> f64 {
        let det = a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]);
        det / 2.0
    }

    /// Compute barycentric coordinates `(w0, w1, w2)` of `p` with respect to `(p0, p1, p2)`.
    #[inline]
    pub fn barycentric(p0: &Vec2, p1: &Vec2, p2: &Vec2, p: &Vec2) -> (f64, f64, f64) {
        let denom = (p1[1] - p2[1]) * (p0[0] - p2[0]) + (p2[0] - p1[0]) * (p0[1] - p2[1]);
        if denom.abs() < 1e-15 {
            return (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0);
        }
        let w0 = ((p1[1] - p2[1]) * (p[0] - p2[0]) + (p2[0] - p1[0]) * (p[1] - p2[1])) / denom;
        let w1 = ((p2[1] - p0[1]) * (p[0] - p2[0]) + (p0[0] - p2[0]) * (p[1] - p2[1])) / denom;
        let w2 = 1.0 - w0 - w1;
        (w0, w1, w2)
    }

    pub fn point_within(p0: &Vec2, p1: &Vec2, p2: &Vec2, p: &Vec2) -> bool {
        let (w0, w1, w2) = Self::barycentric(p0, p1, p2, p);
        let eps = -1e-9;
        w0 >= eps && w1 >= eps && w2 >= eps
    }

    pub fn spatial_interp(p0: &Vec3, p1: &Vec3, p2: &Vec3, p: &Vec2) -> f64 {
        let (w0, w1, w2) = Self::barycentric(&p0.to_vec2(), &p1.to_vec2(), &p2.to_vec2(), p);
        p0[2] * w0 + p1[2] * w1 + p2[2] * w2
    }

    pub fn normal(p0: &Vec3, p1: &Vec3, p2: &Vec3) -> Vec3 {
        let e1 = *p1 - *p0;
        let e2 = *p2 - *p0;
        let n = Vec3::new(
            e1[1] * e2[2] - e1[2] * e2[1],
            e1[2] * e2[0] - e1[0] * e2[2],
            e1[0] * e2[1] - e1[1] * e2[0],
        );
        Vec3Ext::normalize(&n)
    }
}

pub const INVALID_NODE: usize = usize::MAX;
pub const INVALID_TRIANGLE: Triangle = Triangle {
    v0: INVALID_NODE,
    v1: INVALID_NODE,
    v2: INVALID_NODE,
};
