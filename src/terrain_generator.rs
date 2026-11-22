use crate::poisson_disc_sampler::PoissonDiscSampler;
use crate::delaunay::triangulate;
use crate::noise::SdNoise;
use crate::types::{FlowGraph, Vec2, Triangle};
use crate::uplift::{Uplift, sample_uplift_map};
use crate::thermal_erosion::ThermalErosion;
use crate::fluvial_erosion::FluvialErosion;
use crate::stream_power_equation::StreamPowerEquation;
use std::boxed::Box;
use petgraph::graph::NodeIndex;

pub struct TerrainGenerator {
    seed: i32,
}

impl TerrainGenerator {
    pub fn new(seed: i32) -> Self {
        Self { seed }
    }

    pub fn generate_with_uplift(
        &self,
        width: usize,
        height: usize,
        min_distance: f64,
        scale: f64,
        iterations: usize,
        uplift: Box<dyn Uplift>,
    ) -> (Vec<Vec2>, Vec<Triangle>, Vec<f64>) {
        // Step 1: Generate points using Poisson disc sampling
        let mut sampler = PoissonDiscSampler::new();
        let points = sampler.sample(width, height, min_distance, 30);

        // Step 2: Create Delaunay triangulation
        let triangles = triangulate(&points);

        // Step 3: Initialize heights from noise
        let noise = SdNoise::new(self.seed);
        let mut heights = Vec::with_capacity(points.len());
        for p in &points {
            let h = noise.get(p[0] * scale, p[1] * scale) * 100.0;
            heights.push(h);
        }

        // Step 4: Generate uplift map
        let uplift_map = uplift.generate(width, height);

        // Step 5: Run iterative uplift/erosion cycle
        let stream_power = StreamPowerEquation::new(0.01, 0.5, 1.0);
        let graph = self.build_graph(&triangles);
        let flat_points = self.flatten_points(&points);

        for _iter in 0..iterations {
            // Tectonic uplift - sample uplift map at each point
            for i in 0..points.len() {
                let rate = sample_uplift_map(&uplift_map, width, height, points[i][0], points[i][1]);
                heights[i] += rate;
            }

            // Thermal erosion
            let flow_graph = FlowGraph::new(
                points.len(),
                graph.clone(),
                flat_points.clone(),
                heights.clone(),
            );
            let mut thermal = ThermalErosion::new(
                points.clone(),
                heights.clone(),
                flow_graph,
                0.01,
            );
            thermal.update();
            heights = thermal.heights().to_vec();

            // Fluvial erosion
            let flow_graph = FlowGraph::new(
                points.len(),
                graph.clone(),
                flat_points.clone(),
                heights.clone(),
            );
            let mut fluvial = FluvialErosion::new(
                points.clone(),
                heights.clone(),
                flow_graph,
                stream_power,
            );
            fluvial.update();
            heights = fluvial.heights().to_vec();
        }

        (points, triangles, heights)
    }

    pub fn generate(
        &self,
        width: usize,
        height: usize,
        min_distance: f64,
        scale: f64,
        iterations: usize,
    ) -> (Vec<Vec2>, Vec<Triangle>, Vec<f64>) {
        use crate::uplift::NoiseUplift;
        let uplift = Box::new(NoiseUplift::new(1.0, self.seed, 0.01));
        self.generate_with_uplift(width, height, min_distance, scale, iterations, uplift)
    }

    fn build_graph(&self, triangles: &[Triangle]) -> crate::types::UndirectedGraph {
        use crate::types::UndirectedGraph;
        let mut graph = UndirectedGraph::new_undirected();

        // Add nodes
        let node_count = triangles.iter()
            .flat_map(|t| [t.v0, t.v1, t.v2])
            .max()
            .map(|m| m + 1)
            .unwrap_or(0);

        for _i in 0..node_count {
            graph.add_node(());
        }

        // Add edges from triangles
        for t in triangles {
            let a = NodeIndex::new(t.v0);
            let b = NodeIndex::new(t.v1);
            let c = NodeIndex::new(t.v2);

            graph.add_edge(a, b, ());
            graph.add_edge(b, c, ());
            graph.add_edge(c, a, ());
        }

        graph
    }

    fn flatten_points(&self, points: &[Vec2]) -> Vec<f64> {
        let mut flat = Vec::with_capacity(points.len() * 2);
        for p in points {
            flat.push(p[0]);
            flat.push(p[1]);
        }
        flat
    }
}
