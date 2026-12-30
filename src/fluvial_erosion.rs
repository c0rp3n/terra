use crate::stream_power_equation::StreamPowerEquation;
use crate::thermal_erosion::{apply_thermal_slope_limit, ThermalSlopeMode};
use crate::types::{FlowGraph, Vec2, VecExt, NODE_EXTERNAL, NODE_LAKE};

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

/// Coupled tectonic uplift, implicit stream power fluvial incision, and thermal talus solver
/// (Cordonnier et al. 2016, Sections 4 & 5).
pub struct FluvialErosion {
    points: Vec<Vec2>,
    heights: Vec<f64>,
    next_heights: Vec<f64>,
    flow_graph: FlowGraph,
    stream_power: StreamPowerEquation,
    thermal_mode: ThermalSlopeMode,
    uplift_rates: Vec<f64>,
    dt: f64,
}

impl FluvialErosion {
    /// Create a pure fluvial erosion solver (`u = 0, dt = 1.0`, thermal clamping disabled).
    pub fn new(
        points: Vec<Vec2>,
        heights: Vec<f64>,
        flow_graph: FlowGraph,
        stream_power: StreamPowerEquation,
    ) -> Self {
        let n = heights.len();
        Self::with_uplift_and_thermal(
            points,
            heights,
            flow_graph,
            stream_power,
            ThermalSlopeMode::Disabled,
            vec![0.0; n],
            1.0,
        )
    }

    pub fn with_uplift_and_thermal(
        points: Vec<Vec2>,
        heights: Vec<f64>,
        flow_graph: FlowGraph,
        stream_power: StreamPowerEquation,
        thermal_mode: ThermalSlopeMode,
        uplift_rates: Vec<f64>,
        dt: f64,
    ) -> Self {
        let n = heights.len();
        assert_eq!(points.len(), n);
        assert_eq!(uplift_rates.len(), n);
        Self {
            points,
            next_heights: heights.clone(),
            heights,
            flow_graph,
            stream_power,
            thermal_mode,
            uplift_rates,
            dt,
        }
    }

    /// Execute one full time step `t -> t + dt`:
    /// 1. Extract stream trees `T` and connect lake overflows `T -> T_tilde` (`O(N + M log M)`).
    /// 2. Accumulate Voronoi-weighted drainage areas `A_k` from leaves to roots (`O(N)`).
    /// 3. Solve the coupled uplift + implicit stream power equation from roots to leaves (`O(N)`),
    ///    clamping receiver slopes against `thermal_mode`.
    /// 4. Project the mesh elevations onto the full-graph thermal talus envelope (`O(N log N)`).
    pub fn step(&mut self) -> StepStats {
        let n = self.heights.len();
        if n == 0 {
            return StepStats::default();
        }

        // Steps 1-3 of Figure 4: stream trees, lake overflow, and drainage area
        self.flow_graph.set_heights_from_slice(&self.heights);
        self.flow_graph.update();

        // Step 4 of Figure 4: O(N) root-to-leaf implicit stream power resolution (Eq. 2)
        for idx in 0..n {
            let i = self.flow_graph.root_to_leaf_order[idx];
            if self.flow_graph.is_external[i] {
                // External river-mouth boundary nodes remain fixed at sea level (Sec. 4.1)
                self.next_heights[i] = self.heights[i];
                continue;
            }

            let target = self.flow_graph.flow[i];
            let u_i = self.uplift_rates[i];

            if target == NODE_EXTERNAL || target == NODE_LAKE {
                // Internal unrouted sink (only occurs when lake overflow is disabled)
                self.next_heights[i] = self.heights[i] + self.dt * u_i;
                continue;
            }

            let dist = self.points[i].distance(&self.points[target]);
            let h_target_new = self.next_heights[target];
            let area = self.flow_graph.drainage_areas[i];

            let mut h_solved = self.stream_power.solve_implicit(
                self.heights[i],
                h_target_new,
                u_i,
                area,
                dist,
                self.dt,
            );

            // Immediate thermal talus slope clamp along true graph edges in T_tilde
            // (skipping non-local lake-bottom -> pass jumps where base_flow[i] == NODE_LAKE)
            if self.flow_graph.base_flow[i] == target {
                if let Some(tan_max) = self.thermal_mode.max_slope_tan(&self.points[i], h_solved) {
                    let max_allowed = h_target_new + dist * tan_max;
                    if h_solved > max_allowed {
                        h_solved = max_allowed;
                    }
                }
            }

            self.next_heights[i] = h_solved;
        }

        // Enforce thermal talus ceiling across all mesh edges (including cross-divide ridges)
        if self.thermal_mode.is_enabled() {
            apply_thermal_slope_limit(
                &self.points,
                &mut self.next_heights,
                self.flow_graph.get_graph(),
                &self.flow_graph.is_external,
                &self.thermal_mode,
            );
        }

        // Compute convergence diagnostics and commit new elevations
        let mut max_dh = 0.0f64;
        let mut sum_dh = 0.0f64;
        let mut max_height = f64::NEG_INFINITY;

        for i in 0..n {
            let dh = (self.next_heights[i] - self.heights[i]).abs();
            if dh > max_dh {
                max_dh = dh;
            }
            sum_dh += dh;
            if self.next_heights[i] > max_height {
                max_height = self.next_heights[i];
            }
        }

        self.heights.copy_from_slice(&self.next_heights);
        self.flow_graph.set_heights_from_slice(&self.heights);

        StepStats {
            max_dh,
            mean_dh: sum_dh / (n as f64),
            max_height,
            receiver_changes: self.flow_graph.receiver_changes,
            lake_count: self.flow_graph.lakes.len(),
        }
    }

    /// Refresh the final hydrology (`T_tilde`, `drainage_areas`, `lake_water_level`) for the
    /// current `heights` without advancing time.
    pub fn refresh_hydrology(&mut self) {
        self.flow_graph.set_heights_from_slice(&self.heights);
        self.flow_graph.update();
    }

    pub fn update(&mut self) {
        self.step();
    }

    pub fn set_dt(&mut self, dt: f64) {
        self.dt = dt;
    }

    pub fn set_uplift_rates(&mut self, uplift_rates: Vec<f64>) {
        assert_eq!(uplift_rates.len(), self.heights.len());
        self.uplift_rates = uplift_rates;
    }

    pub fn set_thermal_mode(&mut self, mode: ThermalSlopeMode) {
        self.thermal_mode = mode;
    }

    pub fn heights(&self) -> &[f64] {
        &self.heights
    }

    pub fn flow_graph(&self) -> &FlowGraph {
        &self.flow_graph
    }

    pub fn into_parts(self) -> (Vec<f64>, FlowGraph) {
        (self.heights, self.flow_graph)
    }
}
