use terra_math as math;

#[test]
fn clamp_basic() {
    assert_eq!(math::clamp(5.0, 0.0, 10.0), 5.0);
    assert_eq!(math::clamp(15.0, 0.0, 10.0), 10.0);
    assert_eq!(math::clamp(-5.0, 0.0, 10.0), 0.0);
}

#[test]
fn floor_basic() {
    assert_eq!(math::floor(5.7), 5.0);
    assert_eq!(math::floor(-5.3), -6.0);
}

#[test]
fn ceil_basic() {
    assert_eq!(math::ceil(5.3), 6.0);
    assert_eq!(math::ceil(-5.7), -5.0);
}

#[test]
fn round_basic() {
    assert_eq!(math::round(5.5), 6.0);
    assert_eq!(math::round(5.4), 5.0);
}

#[test]
fn lerp_basic() {
    assert_eq!(math::lerp(0.0, 10.0, 0.5), 5.0);
    assert_eq!(math::lerp(0.0, 10.0, 0.0), 0.0);
    assert_eq!(math::lerp(0.0, 10.0, 1.0), 10.0);
}

#[test]
fn sqrt_basic() {
    assert_eq!(math::sqrt(4.0), 2.0);
    assert_eq!(math::sqrt(9.0), 3.0);
}

#[test]
fn abs_basic() {
    assert_eq!(math::abs(5.0), 5.0);
    assert_eq!(math::abs(-5.0), 5.0);
}

#[test]
fn pi_constant() {
    assert_eq!(math::PI, std::f64::consts::PI);
}
