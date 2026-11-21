use super::UndirectedGraph;
use petgraph::graph::NodeIndex;

pub const NODE_LAKE: usize = usize::MAX - 1;
pub const NODE_EXTERNAL: usize = usize::MAX;

pub struct FlowGraph {
    pub flow: Vec<usize>,
    pub lakes: Vec<usize>,
    pub drainage_areas: Vec<f64>,
    pub sorted_nodes: Vec<usize>,
    graph: UndirectedGraph,
    heights: Vec<f64>,
    points: Vec<f64>,
}

impl FlowGraph {
    pub fn new(node_count: usize, graph: UndirectedGraph, points: Vec<f64>, heights: Vec<f64>) -> Self {
        Self {
            flow: vec![NODE_LAKE; node_count],
            lakes: Vec::new(),
            drainage_areas: vec![1.0; node_count],
            sorted_nodes: (0..node_count).collect(),
            graph,
            heights,
            points,
        }
    }

    pub fn update(&mut self) {
        // Steepest-descent flow routing
        for i in 0..self.flow.len() {
            let node = NodeIndex::new(i);
            let neighbors = self.graph.neighbors(node);
            let mut best = NODE_LAKE;
            let mut best_slope = f64::NEG_INFINITY;

            for j in neighbors {
                let j_idx = j.index();
                if j_idx == i {
                    continue;
                }

                // Compute slope: (height_i - height_j) / distance
                let dh = self.heights[i] - self.heights[j_idx];
                let dist = self.distance(i, j_idx);
                if dist < 1e-10 {
                    continue;
                }
                let slope = dh / dist;

                // Only route to neighbors that are actually lower
                if dh > 0.0 && slope > best_slope {
                    best_slope = slope;
                    best = j_idx;
                }
            }

            self.flow[i] = best;
        }

        // Compute drainage areas using reverse topological sort
        self.compute_drainage_areas();
    }

    fn distance(&self, i: usize, j: usize) -> f64 {
        let dx = self.points[i * 2] - self.points[j * 2];
        let dy = self.points[i * 2 + 1] - self.points[j * 2 + 1];
        (dx * dx + dy * dy).sqrt()
    }

    pub fn compute_drainage_areas(&mut self) {
        // Reset drainage areas
        self.drainage_areas = vec![1.0; self.flow.len()];

        // Count how many nodes flow into each node
        let mut inflow_count = vec![0; self.flow.len()];
        for &target in &self.flow {
            if target != NODE_LAKE && target != NODE_EXTERNAL {
                inflow_count[target] += 1;
            }
        }

        // Topological sort: start with sinks (nodes with no inflow)
        let mut queue: Vec<usize> = Vec::new();
        for i in 0..self.flow.len() {
            if inflow_count[i] == 0 {
                queue.push(i);
            }
        }

        self.sorted_nodes.clear();
        while !queue.is_empty() {
            let node = queue.pop().unwrap();
            self.sorted_nodes.push(node);

            // Accumulate drainage area to downstream node
            let target = self.flow[node];
            if target != NODE_LAKE && target != NODE_EXTERNAL {
                self.drainage_areas[target] += self.drainage_areas[node];
                inflow_count[target] -= 1;
                if inflow_count[target] == 0 {
                    queue.push(target);
                }
            }
        }

        // Detect lakes: nodes that flow to NODE_LAKE but have inflow
        self.lakes.clear();
        for i in 0..self.flow.len() {
            if self.flow[i] == NODE_LAKE {
                // Check if any node flows into this one
                for j in 0..self.flow.len() {
                    if self.flow[j] == i {
                        self.lakes.push(i);
                        break;
                    }
                }
            }
        }
    }

    pub fn get_graph(&self) -> &UndirectedGraph {
        &self.graph
    }

    pub fn set_heights(&mut self, heights: Vec<f64>) {
        self.heights = heights;
    }

    pub fn heights(&self) -> &[f64] {
        &self.heights
    }
}
