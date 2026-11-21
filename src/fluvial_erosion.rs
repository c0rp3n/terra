use crate::types::{FlowGraph, Vec2, NODE_LAKE, NODE_EXTERNAL, VecExt};
use crate::stream_power_equation::StreamPowerEquation;

pub struct FluvialErosion {
    points: Vec<Vec2>,
    heights: Vec<f64>,
    flow_graph: FlowGraph,
    stream_power: StreamPowerEquation,
    sediment: Vec<f64>,
}

impl FluvialErosion {
    pub fn new(
        points: Vec<Vec2>,
        heights: Vec<f64>,
        flow_graph: FlowGraph,
        stream_power: StreamPowerEquation,
    ) -> Self {
        let n = heights.len();
        Self {
            points,
            heights,
            flow_graph,
            stream_power,
            sediment: vec![0.0; n],
        }
    }

    pub fn update(&mut self) {
        // Update flow graph with current heights
        self.flow_graph.set_heights(self.heights.clone());
        self.flow_graph.update();

        // Process nodes in topological order (sinks first)
        for &node in &self.flow_graph.sorted_nodes {
            let target = self.flow_graph.flow[node];
            if target == NODE_LAKE || target == NODE_EXTERNAL {
                continue;
            }

            // Compute slope to downstream node
            let dh = self.heights[node] - self.heights[target];
            let dist = self.points[node].distance(&self.points[target]);
            if dist < 1e-10 {
                continue;
            }
            let slope = dh / dist;
            if slope <= 0.0 {
                continue;
            }

            // Compute erosion using stream power equation
            let drainage_area = self.flow_graph.drainage_areas[node];
            let erosion = self.stream_power.erode(drainage_area, slope);

            // Erode the source node
            self.heights[node] -= erosion;

            // Transport sediment downstream
            let transport_capacity = drainage_area * slope;
            let sediment_to_transport = erosion + self.sediment[node];

            if sediment_to_transport <= transport_capacity {
                // All sediment is transported
                self.sediment[target] += sediment_to_transport;
                self.sediment[node] = 0.0;
            } else {
                // Excess sediment is deposited
                let deposited = sediment_to_transport - transport_capacity;
                self.sediment[node] = deposited;
                self.sediment[target] += transport_capacity;
                self.heights[target] += transport_capacity;
            }
        }
    }

    pub fn heights(&self) -> &[f64] {
        &self.heights
    }

    pub fn flow_graph(&self) -> &FlowGraph {
        &self.flow_graph
    }
}
