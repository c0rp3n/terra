use crate::types::{FlowGraph, Vec2, VecExt, NODE_EXTERNAL, NODE_LAKE};

pub struct Slope {
    pub slopes: Vec<f64>,
}

impl Slope {
    pub fn new(points: &[Vec2], _heights: &[f64], _flow: &FlowGraph) -> Self {
        let slopes = vec![0.0f64; points.len()];
        Slope { slopes }
    }

    /// Evaluate downhill receiver slope `s(p_k) = max(0, (h_k - h_l) / ||p_k - p_l||)` (Sec. 5).
    pub fn update(&mut self, points: &[Vec2], heights: &[f64], flow: &FlowGraph) {
        if self.slopes.len() != points.len() {
            self.slopes.resize(points.len(), 0.0);
        }

        for (i, &flow_idx) in flow.flow.iter().enumerate() {
            if flow_idx == NODE_LAKE || flow_idx == NODE_EXTERNAL {
                self.slopes[i] = 0.0;
            } else {
                let dh = heights[i] - heights[flow_idx];
                let dist = points[i].distance(&points[flow_idx]);
                self.slopes[i] = if dist > 1e-12 && dh > 0.0 {
                    dh / dist
                } else {
                    0.0
                };
            }
        }
    }
}
