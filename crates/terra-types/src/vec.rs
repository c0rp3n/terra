use nalgebra::{Vector2, Vector3};

pub type Vec2 = Vector2<f64>;
pub type Vec3 = Vector3<f64>;

pub trait VecExt {
    fn distance(&self, other: &Vec2) -> f64;
    fn distance_squared(&self, other: &Vec2) -> f64;
    fn normalized(&self) -> Vec2;
}

impl VecExt for Vec2 {
    fn distance(&self, other: &Vec2) -> f64 {
        (self - other).norm()
    }

    fn distance_squared(&self, other: &Vec2) -> f64 {
        let d = self - other;
        d[0] * d[0] + d[1] * d[1]
    }

    fn normalized(&self) -> Vec2 {
        self.normalize()
    }
}

pub trait Vec3Ext {
    fn distance(&self, other: &Vec3) -> f64;
    fn normalize(&self) -> Vec3;
    fn dot(&self, other: &Vec3) -> f64;
    fn to_vec2(&self) -> Vec2;
}

impl Vec3Ext for Vec3 {
    fn distance(&self, other: &Vec3) -> f64 {
        (self - other).norm()
    }

    fn normalize(&self) -> Vec3 {
        self.normalize()
    }

    fn dot(&self, other: &Vec3) -> f64 {
        self.dot(other)
    }

    fn to_vec2(&self) -> Vec2 {
        Vec2::new(self[0], self[1])
    }
}
