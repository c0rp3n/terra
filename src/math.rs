pub const PI: f64 = std::f64::consts::PI;

pub fn clamp<T: PartialOrd + Copy>(v: T, min: T, max: T) -> T {
    if v < min { min } else if v > max { max } else { v }
}

pub fn floor(x: f32) -> f32 { x.floor() }
pub fn ceil(x: f32) -> f32 { x.ceil() }
pub fn round(x: f32) -> f32 { x.round() }
pub fn sqrt(x: f32) -> f32 { x.sqrt() }
pub fn abs(x: f32) -> f32 { x.abs() }
pub fn max(a: f32, b: f32) -> f32 { if a > b { a } else { b } }
pub fn min(a: f32, b: f32) -> f32 { if a < b { a } else { b } }

pub fn lerp(a: f32, b: f32, t: f32) -> f32 { a + (b - a) * t }

pub fn modf(x: f32, y: f32) -> f32 {
    x - (x / y).floor() * y
}

pub fn sum(xs: &[f32]) -> f32 {
    xs.iter().fold(0.0f32, |a, &x| a + x)
}
