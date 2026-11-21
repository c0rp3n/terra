use super::{Vec2, Vec3, VecExt, Vec3Ext};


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

    pub fn point_within(p0: &Vec2, p1: &Vec2, p2: &Vec2, p: &Vec2) -> bool {
        let total = Triangle::area(p0, p1, p2).abs();
        let a0 = Triangle::area(p, p1, p2).abs();
        let a1 = Triangle::area(p, p0, p2).abs();
        let a2 = Triangle::area(p, p0, p1).abs();
        let eps = 1e-12;
        a0 + a1 + a2 <= total + eps
    }

    pub fn spatial_interp(p0: &Vec3, p1: &Vec3, p2: &Vec3, p: &Vec2) -> f64 {
        let a = p.distance(&p0.to_vec2());
        let b = p.distance(&p1.to_vec2());
        let c = p.distance(&p2.to_vec2());
        let t = a + b + c;
        let wa = a / t;
        let wb = b / t;
        let wc = c / t;
        p0[2] * wa + p1[2] * wb + p2[2] * wc
    }

    pub fn normal(p0: &Vec3, p1: &Vec3, p2: &Vec3) -> Vec3 {
        let e1 = p1.clone() - p0.clone();
        let e2 = p2.clone() - p0.clone();
        let n = Vec3::new(
            e1[1] * e2[2] - e1[2] * e2[1],
            e1[2] * e2[0] - e1[0] * e2[2],
            e1[0] * e2[1] - e1[1] * e2[0],
        );
        n.normalize()
    }
}

pub const INVALID_NODE: usize = usize::MAX;
pub const INVALID_TRIANGLE: Triangle = Triangle {
    v0: INVALID_NODE,
    v1: INVALID_NODE,
    v2: INVALID_NODE,
};
