use crate::types::{Vec2, Triangle};

pub fn rasterize_triangle(width: usize, height: usize, tri: &Triangle, points: &[Vec2]) -> Vec<(usize, usize)> {
    let mut pixels = Vec::new();
    
    let p0 = &points[tri.v0];
    let p1 = &points[tri.v1];
    let p2 = &points[tri.v2];
    
    // Find bounding box
    let min_x = p0[0].min(p1[0]).min(p2[0]) as usize;
    let max_x = p0[0].max(p1[0]).max(p2[0]) as usize + 1;
    let min_y = p0[1].min(p1[1]).min(p2[1]) as usize;
    let max_y = p0[1].max(p1[1]).max(p2[1]) as usize + 1;
    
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
