use crate::types::{Vec2, FlowGraph, NODE_LAKE, VecExt};

pub struct Slope {
    pub slopes: Vec<f64>,
}

impl Slope {
    pub fn new(
        points: &[Vec2],
        _heights: &[f64],
        _flow: &FlowGraph,
    ) -> Self {
        let slopes = vec![0.0f64; points.len()];
        Slope { slopes }
    }

    pub fn update(
        &mut self,
        points: &[Vec2],
        heights: &[f64],
        flow: &FlowGraph,
    ) {
        for (i, &flow_idx) in flow.flow.iter().enumerate() {
            if flow_idx == NODE_LAKE {
                self.slopes[i] = 0.0f64;
            } else {
                let dh = heights[flow_idx] - heights[i];
                let dist = points[i].distance(&points[flow_idx]);
                self.slopes[i] = dh / dist;
            }
        }
    }
}
