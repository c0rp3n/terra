use crate::types::{Vec2, Triangle};

pub fn rasterize_triangle(width: usize, height: usize, tri: &Triangle, points: &[Vec2]) -> Vec<(usize, usize)> {
    let mut pixels = Vec::new();
    
    let p0 = &points[tri.v0];
    let p1 = &points[tri.v1];
    let p2 = &points[tri.v2];
    
    // Find bounding box
    let min_x = p0.x.min(p1.x).min(p2.x) as usize;
    let max_x = p0.x.max(p1.x).max(p2.x) as usize + 1;
    let min_y = p0.y.min(p1.y).min(p2.y) as usize;
    let max_y = p0.y.max(p1.y).max(p2.y) as usize + 1;
    
    for y in min_y..max_y {
        for x in min_x..max_x {
            if x < width && y < height {
                let p = Vec2::new(x as f64, y as f64);
                if Triangle::point_within(p0, p1, p2, &p) {
                    pixels.push((x, y));
                }
            }
        }
    }
    
    pixels
}
