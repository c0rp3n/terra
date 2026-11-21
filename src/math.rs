pub const PI: f64 = std::f64::consts::PI;

pub fn clamp<T: PartialOrd + Copy>(v: T, min: T, max: T) -> T {
    if v < min { min } else if v > max { max } else { v }
}

pub fn floor(x: f64) -> f64 { x.floor() }
pub fn ceil(x: f64) -> f64 { x.ceil() }
pub fn round(x: f64) -> f64 { x.round() }
pub fn sqrt(x: f64) -> f64 { x.sqrt() }
pub fn abs(x: f64) -> f64 { x.abs() }
pub fn max(a: f64, b: f64) -> f64 { if a > b { a } else { b } }
pub fn min(a: f64, b: f64) -> f64 { if a < b { a } else { b } }

pub fn lerp(a: f64, b: f64, t: f64) -> f64 { a + (b - a) * t }

pub fn modf(x: f64, y: f64) -> f64 {
    x - (x / y).floor() * y
}

pub fn sum(xs: &[f64]) -> f64 {
    xs.iter().fold(0.0f64, |a, &x| a + x)
}
