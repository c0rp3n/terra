use crate::types::{Vec2, Triangle};

pub struct VoronoiEdge {
    pub p0: Vec2,
    pub p1: Vec2,
}

pub struct Voronoi {
    pub edges: Vec<VoronoiEdge>,
}

impl Voronoi {
    pub fn new() -> Self {
        Self { edges: Vec::new() }
    }

    pub fn generate(&mut self, points: &[Vec2], triangles: &[Triangle]) {
        self.edges.clear();
        
        // Compute circumcenters of triangles
        let mut circumcenters = Vec::new();
        for tri in triangles {
            let p0 = points[tri.v0];
            let p1 = points[tri.v1];
            let p2 = points[tri.v2];
            
            match circumcenter(&p0, &p1, &p2) {
                Some(cc) => circumcenters.push(cc),
                None => circumcenters.push(Vec2::default()),
            }
        }
        
        // Build Voronoi edges between circumcenters of adjacent triangles
        for i in 0..triangles.len() {
            let t1 = &triangles[i];
            let cc1 = &circumcenters[i];
            
            for j in (i + 1)..triangles.len() {
                let t2 = &triangles[j];
                
                // Check if triangles share an edge
                if triangles_share_edge(t1, t2) {
                    let cc2 = &circumcenters[j];
                    self.edges.push(VoronoiEdge {
                        p0: *cc1,
                        p1: *cc2,
                    });
                }
            }
        }
    }
}

impl Default for Voronoi {
    fn default() -> Self {
        Self::new()
    }
}

fn circumcenter(a: &Vec2, b: &Vec2, c: &Vec2) -> Option<Vec2> {
    let ax = a[0];
    let ay = a[1];
    let bx = b[0];
    let by = b[1];
    let cx = c[0];
    let cy = c[1];
    
    let d = 2.0 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
    if d == 0.0 {
        return None;
    }
    
    let ux = ((ax * ax + ay * ay) * (by - cy) + (bx * bx + by * by) * (cy - ay) + (cx * cx + cy * cy) * (ay - by)) / d;
    let uy = ((ax * ax + ay * ay) * (cx - bx) + (bx * bx + by * by) * (ax - cx) + (cx * cx + cy * cy) * (bx - ax)) / d;
    
    Some(Vec2::new(ux, uy))
}

fn triangles_share_edge(t1: &Triangle, t2: &Triangle) -> bool {
    let e1 = [(t1.v0, t1.v1), (t1.v1, t1.v2), (t1.v2, t1.v0)];
    let e2 = [(t2.v0, t2.v1), (t2.v1, t2.v2), (t2.v2, t2.v0)];
    
    for e in e1 {
        for e2e in e2 {
            if (e.0 == e2e.0 && e.1 == e2e.1) || (e.0 == e2e.1 && e.1 == e2e.0) {
                return true;
            }
        }
    }
    
    false
}
