use crate::{Vec2, FlowGraph};
type tfloat = f32;

pub struct ThermalErosion {
    points: Vec<Vec2>,
    heights: Vec<tfloat>,
    graph: FlowGraph,
    talus_slope: f32,
}

impl ThermalErosion {
    pub fn new(
        points: Vec<Vec2>,
        heights: Vec<tfloat>,
        graph: FlowGraph,
        talus_slope: f32,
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

                let mut dh_sum = 0.0f32;
                let mut mdh = 0.0f32;
                let mut deposition_nodes = Vec::new();

                let neighbors = self.graph.get_graph().neighbors(i);
                for j in neighbors {
                    let jh = self.heights[*j];
                    let dh = ih - jh;
                    if dh <= 0.0 {
                        continue;
                    }

                    if dh > mdh {
                        mdh = dh;
                    }

                    let dist = self.points[i].distance(&self.points[*j]);
                    let slope = dh / dist;
                    if slope >= self.talus_slope {
                        dh_sum += dh;
                        deposition_nodes.push((*j, dh));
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

    pub fn heights(&self) -> &[tfloat] {
        &self.heights
    }
}
