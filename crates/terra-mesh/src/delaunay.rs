use delaunator::{self, Point};
use terra_types::{Triangle, Vec2};

pub fn triangulate(points: &[Vec2]) -> Vec<Triangle> {
    if points.len() < 3 {
        return Vec::new();
    }

    let pts: Vec<Point> = points
        .iter()
        .map(|p| Point { x: p[0], y: p[1] })
        .collect();

    let result = delaunator::triangulate(&pts);

    let mut triangles = Vec::new();
    let n = points.len();

    for i in 0..result.triangles.len() / 3 {
        let v0 = result.triangles[i * 3];
        let v1 = result.triangles[i * 3 + 1];
        let v2 = result.triangles[i * 3 + 2];

        if v0 < n && v1 < n && v2 < n {
            triangles.push(Triangle::new(v0, v1, v2));
        }
    }

    triangles
}
