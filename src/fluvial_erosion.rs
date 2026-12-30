use crate::stream_power_equation::StreamPowerEquation;
use crate::thermal_erosion::{
    apply_thermal_slope_limit_csr, ThermalSlopeMode, ThermalWorkspace,
};
use crate::types::flow_graph::{find_balanced_sibling_split, TreeLayoutRef, PAR_TREE_THRESHOLD};
use crate::types::{FlowGraph, Vec2, VecExt, NODE_EXTERNAL, NODE_LAKE};
use rayon::prelude::*;

const PAR_NODE_THRESHOLD: usize = 1024;
const STATS_CHUNK_SIZE: usize = 1024;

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
    solved_preorder: Vec<f64>,
    flow_graph: FlowGraph,
    stream_power: StreamPowerEquation,
    thermal_mode: ThermalSlopeMode,
    thermal_ws: ThermalWorkspace,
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
            solved_preorder: vec![0.0; n],
            heights,
            flow_graph,
            stream_power,
            thermal_mode,
            thermal_ws: ThermalWorkspace::with_capacity(n),
            uplift_rates,
            dt,
        }
    }

    /// Execute one full time step `t -> t + dt`:
    /// 1. Extract stream trees `T` and connect lake overflows `T -> T_tilde` (`O(N + M log M)`).
    /// 2. Accumulate Voronoi-weighted drainage areas `A_k` from leaves to roots (`O(N)`).
    /// 3. Solve the coupled uplift + implicit stream power equation from roots to leaves (`O(N)`),
    ///    clamping receiver slopes against `thermal_mode` in parallel across disjoint river basins and subtrees.
    /// 4. Project the mesh elevations onto the full-graph thermal talus envelope.
    pub fn step(&mut self) -> StepStats {
        let n = self.heights.len();
        if n == 0 {
            return StepStats::default();
        }

        // Steps 1-3 of Figure 4: stream trees, lake overflow, and drainage area
        self.flow_graph.set_heights_from_slice(&self.heights);
        self.flow_graph.update();

        // Step 4 of Figure 4: Parallel O(N) root-to-leaf implicit stream power resolution (Eq. 2 & [BW13])
        {
            let layout = self.flow_graph.tree_layout();
            let ctx = FluvialSolveCtx {
                points: &self.points,
                heights: &self.heights,
                uplift_rates: &self.uplift_rates,
                drainage_areas: &self.flow_graph.drainage_areas,
                flow: &self.flow_graph.flow,
                base_flow: &self.flow_graph.base_flow,
                is_external: &self.flow_graph.is_external,
                stream_power: self.stream_power,
                thermal_mode: &self.thermal_mode,
                dt: self.dt,
                layout,
            };

            solve_sibling_subtrees(
                0,
                &mut self.solved_preorder,
                ctx.layout.roots,
                None,
                &ctx,
            );

            let pos_in_order = ctx.layout.pos_in_order;
            let solved_preorder = &self.solved_preorder;
            if n >= PAR_NODE_THRESHOLD {
                self.next_heights
                    .par_iter_mut()
                    .enumerate()
                    .for_each(|(node, out)| *out = solved_preorder[pos_in_order[node]]);
            } else {
                for (node, out) in self.next_heights.iter_mut().enumerate() {
                    *out = solved_preorder[pos_in_order[node]];
                }
            }
        }

        // Enforce thermal talus ceiling across all mesh edges (including cross-divide ridges)
        if self.thermal_mode.is_enabled() {
            apply_thermal_slope_limit_csr(
                &self.points,
                &mut self.next_heights,
                self.flow_graph.topology(),
                &self.flow_graph.is_external,
                &self.thermal_mode,
                &mut self.thermal_ws,
            );
        }

        // Compute deterministic convergence diagnostics over fixed-size chunks and commit new elevations
        let (max_dh, sum_dh, max_height) = compute_step_diagnostics(&self.heights, &self.next_heights);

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

struct FluvialSolveCtx<'a> {
    points: &'a [Vec2],
    heights: &'a [f64],
    uplift_rates: &'a [f64],
    drainage_areas: &'a [f64],
    flow: &'a [usize],
    base_flow: &'a [usize],
    is_external: &'a [bool],
    stream_power: StreamPowerEquation,
    thermal_mode: &'a ThermalSlopeMode,
    dt: f64,
    layout: TreeLayoutRef<'a>,
}

impl FluvialSolveCtx<'_> {
    #[inline]
    fn solve_node(&self, i: usize, h_target_solved: Option<f64>) -> f64 {
        if self.is_external[i] {
            // External river-mouth boundary nodes remain fixed at sea level (Sec. 4.1)
            return self.heights[i];
        }

        let target = self.flow[i];
        let u_i = self.uplift_rates[i];

        if target == NODE_EXTERNAL || target == NODE_LAKE {
            // Internal unrouted sink (only occurs when lake overflow is disabled)
            return self.heights[i] + self.dt * u_i;
        }

        let h_target_new =
            h_target_solved.expect("Non-root stream node must have solved receiver height");
        let dist = self.points[i].distance(&self.points[target]);
        let area = self.drainage_areas[i];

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
        if self.base_flow[i] == target {
            if let Some(tan_max) = self.thermal_mode.max_slope_tan(&self.points[i], h_solved) {
                let max_allowed = h_target_new + dist * tan_max;
                if h_solved > max_allowed {
                    h_solved = max_allowed;
                }
            }
        }

        h_solved
    }
}

fn solve_sibling_subtrees(
    start_pos: usize,
    slice: &mut [f64],
    siblings: &[usize],
    parent_height: Option<f64>,
    ctx: &FluvialSolveCtx<'_>,
) {
    if siblings.is_empty() || slice.is_empty() {
        return;
    }

    if slice.len() <= PAR_TREE_THRESHOLD {
        for &s in siblings {
            let s_offset = ctx.layout.pos_in_order[s] - start_pos;
            let s_len = ctx.layout.subtree_len[s];
            let sub = &mut slice[s_offset..s_offset + s_len];
            let sub_global_start = start_pos + s_offset;
            sub[0] = ctx.solve_node(s, parent_height);

            for local_idx in 1..s_len {
                let node = ctx.layout.preorder[sub_global_start + local_idx];
                let target = ctx.flow[node];
                let parent_local = ctx.layout.pos_in_order[target] - sub_global_start;
                let h_target_new = sub[parent_local];
                sub[local_idx] = ctx.solve_node(node, Some(h_target_new));
            }
        }
        return;
    }

    if siblings.len() == 1 {
        let mut curr = siblings[0];
        let mut h_curr = ctx.solve_node(curr, parent_height);
        slice[0] = h_curr;
        let mut chain_len = 0usize;

        loop {
            let c_start = ctx.layout.child_offsets[curr];
            let c_end = ctx.layout.child_offsets[curr + 1];
            if c_end - c_start == 1 && (slice.len() - (chain_len + 1)) > PAR_TREE_THRESHOLD {
                let only_child = ctx.layout.children[c_start];
                chain_len += 1;
                h_curr = ctx.solve_node(only_child, Some(h_curr));
                slice[chain_len] = h_curr;
                curr = only_child;
            } else {
                break;
            }
        }

        let c_start = ctx.layout.child_offsets[curr];
        let c_end = ctx.layout.child_offsets[curr + 1];
        let curr_children = &ctx.layout.children[c_start..c_end];
        if !curr_children.is_empty() {
            solve_sibling_subtrees(
                start_pos + chain_len + 1,
                &mut slice[chain_len + 1..],
                curr_children,
                Some(h_curr),
                ctx,
            );
        }
        return;
    }

    let (mid, left_nodes) =
        find_balanced_sibling_split(siblings, ctx.layout.subtree_len, slice.len());
    let (left_slice, right_slice) = slice.split_at_mut(left_nodes);
    let (left_sibs, right_sibs) = siblings.split_at(mid);

    rayon::join(
        || solve_sibling_subtrees(start_pos, left_slice, left_sibs, parent_height, ctx),
        || {
            solve_sibling_subtrees(
                start_pos + left_nodes,
                right_slice,
                right_sibs,
                parent_height,
                ctx,
            )
        },
    );
}

fn compute_step_diagnostics(heights: &[f64], next_heights: &[f64]) -> (f64, f64, f64) {
    let eval_chunk = |(h_chunk, nh_chunk): (&[f64], &[f64])| -> (f64, f64, f64) {
        let mut max_dh = 0.0f64;
        let mut sum_dh = 0.0f64;
        let mut max_h = f64::NEG_INFINITY;
        for (&h_old, &h_new) in h_chunk.iter().zip(nh_chunk.iter()) {
            let dh = (h_new - h_old).abs();
            if dh > max_dh {
                max_dh = dh;
            }
            sum_dh += dh;
            if h_new > max_h {
                max_h = h_new;
            }
        }
        (max_dh, sum_dh, max_h)
    };

    if heights.len() >= PAR_NODE_THRESHOLD * 2 {
        // Fixed-size chunking guarantees identical IEEE-754 summation order across thread counts
        let partials: Vec<(f64, f64, f64)> = heights
            .par_chunks(STATS_CHUNK_SIZE)
            .zip(next_heights.par_chunks(STATS_CHUNK_SIZE))
            .map(eval_chunk)
            .collect();

        let mut max_dh = 0.0f64;
        let mut sum_dh = 0.0f64;
        let mut max_h = f64::NEG_INFINITY;
        for (c_max_dh, c_sum_dh, c_max_h) in partials {
            if c_max_dh > max_dh {
                max_dh = c_max_dh;
            }
            sum_dh += c_sum_dh;
            if c_max_h > max_h {
                max_h = c_max_h;
            }
        }
        (max_dh, sum_dh, max_h)
    } else {
        eval_chunk((heights, next_heights))
    }
}
