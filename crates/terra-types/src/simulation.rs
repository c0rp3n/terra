use super::{Triangle, Vec2};

/// Per-iteration convergence and hydrology diagnostics for the Cordonnier simulation loop.
#[derive(Debug, Clone, Copy, Default)]
pub struct StepStats {
    /// `max_k |h_k(t + dt) - h_k(t)|` in meters (Sec. 3.2 stabilization criterion).
    pub max_dh: f64,
    /// Mean absolute elevation change across all nodes in meters.
    pub mean_dh: f64,
    /// Maximum elevation across the domain after this step in meters.
    pub max_height: f64,
    /// Number of nodes whose receiver in `T_tilde` changed on this step (Sec. 5 predictor).
    pub receiver_changes: usize,
    /// Number of internal local-minimum root basins (`lakes`) in `T` before overflow routing.
    pub lake_count: usize,
}

/// Complete vector stream-graph and elevation output produced by `TerrainGenerator::simulate`.
#[derive(Clone, Debug)]
pub struct TerrainOutput {
    pub domain_width: f64,
    pub domain_height: f64,
    pub points: Vec<Vec2>,
    pub triangles: Vec<Triangle>,
    pub heights: Vec<f64>,
    pub drainage_areas: Vec<f64>,
    pub cell_areas: Vec<f64>,
    pub lake_water_level: Vec<f64>,
    pub flow: Vec<usize>,
    pub base_flow: Vec<usize>,
    pub is_external: Vec<bool>,
    pub history: Vec<StepStats>,
}

impl TerrainOutput {
    pub fn min_height(&self) -> f64 {
        self.heights.iter().copied().fold(f64::INFINITY, f64::min)
    }

    pub fn max_height(&self) -> f64 {
        self.heights
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max)
    }
}
