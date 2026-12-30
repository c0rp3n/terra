use terra_types::Vec2;
use terra_types::Vec3;
use terra_types::Triangle;

#[test]
fn vec2_default() {
    let v = Vec2::default();
    assert_eq!(v[0], 0.0);
    assert_eq!(v[1], 0.0);
}

#[test]
fn vec2_new() {
    let v = Vec2::new(1.0, 2.0);
    assert_eq!(v[0], 1.0);
    assert_eq!(v[1], 2.0);
}

#[test]
fn vec3_default() {
    let v = Vec3::default();
    assert_eq!(v[0], 0.0);
    assert_eq!(v[1], 0.0);
    assert_eq!(v[2], 0.0);
}

#[test]
fn vec3_new() {
    let v = Vec3::new(1.0, 2.0, 3.0);
    assert_eq!(v[0], 1.0);
    assert_eq!(v[1], 2.0);
    assert_eq!(v[2], 3.0);
}

#[test]
fn vec3_from_vec2() {
    let v2 = Vec2::new(1.0, 2.0);
    let v3 = Vec3::new(v2[0], v2[1], 3.0);
    assert_eq!(v3[0], 1.0);
    assert_eq!(v3[1], 2.0);
    assert_eq!(v3[2], 3.0);
}

#[test]
fn triangle_new() {
    let t = Triangle::new(1, 2, 3);
    assert_eq!(t.v0, 1);
    assert_eq!(t.v1, 2);
    assert_eq!(t.v2, 3);
}

#[test]
fn triangle_vert_indices() {
    let t = Triangle::new(1, 2, 3);
    let idx = t.vert_indices();
    assert_eq!(idx, [1, 2, 3]);
}
