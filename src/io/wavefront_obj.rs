use crate::{Vec2, Vec3, Triangle};
use std::fs::File;
use std::io::Write;

pub fn write_obj(filepath: &str, points: &[Vec2], heights: &[f64], triangles: &[Triangle]) {
    let mut file = File::create(filepath).unwrap();
    
    for (i, p) in points.iter().enumerate() {
        let h = heights[i];
        let p3 = Vec3::new(p[0], p[1], h);
        writeln!(file, "v {} {} {}", p3[0], p3[1], p3[2]).unwrap();
    }
    
    for tri in triangles {
        writeln!(file, "f {} {} {}", tri.v0 + 1, tri.v1 + 1, tri.v2 + 1).unwrap();
    }
}
