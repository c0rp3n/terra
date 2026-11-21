use crate::{Vec2, FlowGraph, VecExt};
use petgraph::graph::NodeIndex;

pub struct ThermalErosion {
    points: Vec<Vec2>,
    heights: Vec<f64>,
    graph: FlowGraph,
    talus_slope: f64,
}

impl ThermalErosion {
    pub fn new(
        points: Vec<Vec2>,
        heights: Vec<f64>,
        graph: FlowGraph,
        talus_slope: f64,
    ) -> Self {
        Self {
            points,
            heights,
            graph,
            talus_slope,
        }
    }

    pub fn update(&mut self) {
        let mut changed = true;
        while changed {
            changed = false;

            for i in 0..self.points.len() {
                let ih = self.heights[i];

                let mut dh_sum = 0.0f64;
                let mut mdh = 0.0f64;
                let mut deposition_nodes = Vec::new();

                let node = NodeIndex::new(i);
                let neighbors = self.graph.get_graph().neighbors(node);
                for j in neighbors {
                    let j_idx = j.index();
                    let jh = self.heights[j_idx];
                    let dh = ih - jh;
                    if dh <= 0.0 {
                        continue;
                    }

                    if dh > mdh {
                        mdh = dh;
                    }

                    let dist = self.points[i].distance(&self.points[j_idx]);
                    let slope = dh / dist;
                    if slope >= self.talus_slope {
                        dh_sum += dh;
                        deposition_nodes.push((j_idx, dh));
                    }
                }

                if deposition_nodes.is_empty() {
                    continue;
                }

                let deposit_amount = mdh / 2.0;
                self.heights[i] -= deposit_amount;

                for (j, dh) in &deposition_nodes {
                    self.heights[*j] += deposit_amount * (*dh / dh_sum);
                }

                changed = true;
            }
        }
    }

    pub fn heights(&self) -> &[f64] {
        &self.heights
    }
}
