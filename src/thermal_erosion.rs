use crate::noise::SdNoise;
use crate::types::{FlowGraph, MeshTopology, UndirectedGraph, Vec2};
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::sync::atomic::{AtomicBool, Ordering as AtomicOrdering};

const PAR_NODE_THRESHOLD: usize = 1024;
const MAX_PARALLEL_PULL_ROUNDS: usize = 8;

/// Thermal erosion maximum talus angle specification (Cordonnier et al. 2016, Sec. 5 & Sec. 6.4).
#[derive(Clone, Debug)]
pub enum ThermalSlopeMode {
    /// Disable thermal slope clamping.
    Disabled,
    /// Constant maximum talus angle across the domain (Paper Sec. 5 default: `30.0` degrees).
    Uniform { max_angle_deg: f64 },
    /// Constant maximum slope tangent `tan(theta_max)` directly.
    UniformSlope { max_slope: f64 },
    /// 3D high-persistence Perlin noise modulation of rock strength (Paper Sec. 6.4, Fig. 17:
    /// `min_angle_deg = 6.0`, `max_angle_deg = 54.0`).
    Noise3D {
        min_angle_deg: f64,
        max_angle_deg: f64,
        frequency: f64,
        octaves: u8,
        persistence: f64,
        seed: i32,
    },
    /// Elevation-thresholded maximum slope: gentler slopes below `threshold_height` and steeper
    /// cliffs above it (Paper Sec. 6.4, Fig. 18).
    HeightDependent {
        low_angle_deg: f64,
        high_angle_deg: f64,
        threshold_height: f64,
        transition_width: f64,
    },
    /// Alternating horizontal rock strata creating tiered canyon cliffs and talus slopes
    /// (Paper Sec. 6.4, Fig. 15).
    Stratified {
        talus_angle_deg: f64,
        cliff_angle_deg: f64,
        band_height: f64,
        cliff_fraction: f64,
    },
}

impl Default for ThermalSlopeMode {
    fn default() -> Self {
        Self::Uniform {
            max_angle_deg: 30.0,
        }
    }
}

impl ThermalSlopeMode {
    pub fn is_enabled(&self) -> bool {
        !matches!(self, Self::Disabled)
    }

    /// Return `Some(tan_max)` when the slope ceiling is spatially uniform across all positions and elevations.
    #[inline]
    fn uniform_slope_tan(&self) -> Option<f64> {
        match *self {
            Self::Uniform { max_angle_deg } => {
                Some(max_angle_deg.clamp(0.5, 89.0).to_radians().tan())
            }
            Self::UniformSlope { max_slope } => Some(max_slope.max(1e-4)),
            _ => None,
        }
    }

    /// Evaluate `tan(theta_max)` at position `p` and elevation `h`.
    #[inline]
    pub fn max_slope_tan(&self, p: &Vec2, h: f64) -> Option<f64> {
        match *self {
            Self::Disabled => None,
            Self::Uniform { max_angle_deg } => {
                Some(max_angle_deg.clamp(0.5, 89.0).to_radians().tan())
            }
            Self::UniformSlope { max_slope } => Some(max_slope.max(1e-4)),
            Self::Noise3D {
                min_angle_deg,
                max_angle_deg,
                frequency,
                octaves,
                persistence,
                seed,
            } => {
                let noise = SdNoise::new(seed);
                let n = noise.fbm3d(
                    p[0] * frequency,
                    p[1] * frequency,
                    h * frequency,
                    octaves.max(1),
                    2.0,
                    persistence,
                );
                // Scale slightly before clamping so multi-octave fBm spans the full [min, max] range
                let t = (0.5 + 0.75 * n).clamp(0.0, 1.0);
                let angle = min_angle_deg + t * (max_angle_deg - min_angle_deg);
                Some(angle.clamp(0.5, 89.0).to_radians().tan())
            }
            Self::HeightDependent {
                low_angle_deg,
                high_angle_deg,
                threshold_height,
                transition_width,
            } => {
                let t = if transition_width <= 1e-9 {
                    if h >= threshold_height {
                        1.0
                    } else {
                        0.0
                    }
                } else {
                    let half = 0.5 * transition_width;
                    let u = ((h - (threshold_height - half)) / transition_width).clamp(0.0, 1.0);
                    u * u * (3.0 - 2.0 * u)
                };
                let angle = low_angle_deg + t * (high_angle_deg - low_angle_deg);
                Some(angle.clamp(0.5, 89.0).to_radians().tan())
            }
            Self::Stratified {
                talus_angle_deg,
                cliff_angle_deg,
                band_height,
                cliff_fraction,
            } => {
                let period = band_height.max(1e-3);
                let phase = h.rem_euclid(period) / period;
                let angle = if phase < cliff_fraction.clamp(0.05, 0.95) {
                    cliff_angle_deg
                } else {
                    talus_angle_deg
                };
                Some(angle.clamp(0.5, 89.0).to_radians().tan())
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct HeapNode {
    height: f64,
    index: usize,
}

impl PartialEq for HeapNode {
    fn eq(&self, other: &Self) -> bool {
        self.height.to_bits() == other.height.to_bits() && self.index == other.index
    }
}

impl Eq for HeapNode {}

impl PartialOrd for HeapNode {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for HeapNode {
    fn cmp(&self, other: &Self) -> Ordering {
        // Min-heap by elevation
        other
            .height
            .total_cmp(&self.height)
            .then_with(|| other.index.cmp(&self.index))
    }
}

/// Reusable scratch buffers for allocation-free thermal slope projection across simulation steps.
#[derive(Default)]
pub(crate) struct ThermalWorkspace {
    tan_limits: Vec<f64>,
    scratch_heights: Vec<f64>,
    finalized: Vec<bool>,
    heap: BinaryHeap<HeapNode>,
}

impl ThermalWorkspace {
    pub(crate) fn with_capacity(n: usize) -> Self {
        Self {
            tan_limits: Vec::with_capacity(n),
            scratch_heights: Vec::with_capacity(n),
            finalized: Vec::with_capacity(n),
            heap: BinaryHeap::with_capacity(n / 4),
        }
    }
}

#[derive(Clone, Copy)]
enum TanLimitView<'a> {
    Uniform(f64),
    PerNode(&'a [f64]),
}

impl TanLimitView<'_> {
    #[inline]
    fn get(&self, idx: usize) -> f64 {
        match *self {
            Self::Uniform(val) => val,
            Self::PerNode(slice) => slice[idx],
        }
    }
}

/// Enforce the paper's thermal talus slope ceiling over the full mesh graph `G`
/// via parallel synchronous Bellman-Ford pull rounds (resolving short cross-divide talus chains
/// without heap overhead) followed by active-source upward Dijkstra fallback for any remaining
/// long-chain avalanches.
///
/// External river-mouth nodes (`is_external[i] == true`) remain fixed, and interior node
/// elevations are only ever reduced so every edge `(u, v)` with `h_v > h_u` satisfies
/// `(h_v - h_u) / ||p_v - p_u|| <= tan(theta_max(v))`.
pub fn apply_thermal_slope_limit(
    points: &[Vec2],
    heights: &mut [f64],
    graph: &UndirectedGraph,
    is_external: &[bool],
    mode: &ThermalSlopeMode,
) {
    let n = points.len();
    if n == 0 || !mode.is_enabled() {
        return;
    }
    let topology = MeshTopology::from_graph_points(points, graph);
    let mut ws = ThermalWorkspace::with_capacity(n);
    apply_thermal_slope_limit_csr(points, heights, &topology, is_external, mode, &mut ws);
}

pub(crate) fn apply_thermal_slope_limit_csr(
    points: &[Vec2],
    heights: &mut [f64],
    topology: &MeshTopology,
    is_external: &[bool],
    mode: &ThermalSlopeMode,
    ws: &mut ThermalWorkspace,
) {
    let n = points.len();
    if n == 0 || !mode.is_enabled() {
        return;
    }

    let tan_view = if let Some(uniform_tan) = mode.uniform_slope_tan() {
        TanLimitView::Uniform(uniform_tan)
    } else {
        ws.tan_limits.resize(n, f64::INFINITY);
        if n >= PAR_NODE_THRESHOLD {
            ws.tan_limits
                .par_iter_mut()
                .enumerate()
                .for_each(|(i, out)| {
                    *out = mode
                        .max_slope_tan(&points[i], heights[i])
                        .unwrap_or(f64::INFINITY);
                });
        } else {
            for (i, out) in ws.tan_limits.iter_mut().enumerate() {
                *out = mode
                    .max_slope_tan(&points[i], heights[i])
                    .unwrap_or(f64::INFINITY);
            }
        }
        TanLimitView::PerNode(&ws.tan_limits)
    };

    ws.scratch_heights.resize(n, 0.0);

    // Phase 1: Parallel synchronous pull relaxation rounds (`src -> dst`)
    // Resolves typical 1..8 hop cross-divide ridge/tributary slope violations with zero heap ops.
    let mut latest_in_scratch = false;
    let mut converged = false;

    for _ in 0..MAX_PARALLEL_PULL_ROUNDS {
        let changed = if !latest_in_scratch {
            relax_pull_round(heights, &mut ws.scratch_heights, topology, is_external, tan_view)
        } else {
            relax_pull_round(&ws.scratch_heights, heights, topology, is_external, tan_view)
        };

        if !changed {
            converged = true;
            break;
        }
        latest_in_scratch = !latest_in_scratch;
    }

    if latest_in_scratch {
        heights.copy_from_slice(&ws.scratch_heights);
    }

    if converged {
        return;
    }

    // Phase 2: Active-source CSR upward Dijkstra fallback for multi-hop avalanches (> 8 hops)
    let is_active_source = |u: usize| -> bool {
        if u >= topology.node_count() {
            return false;
        }
        let h_u = heights[u];
        for (v, dist) in topology.neighbors_with_distances(u) {
            if !is_external[v] && h_u + dist * tan_view.get(v) < heights[v] {
                return true;
            }
        }
        false
    };

    ws.heap.clear();
    if n >= PAR_NODE_THRESHOLD {
        let active_sources: Vec<usize> = (0..n)
            .into_par_iter()
            .filter(|&u| is_active_source(u))
            .collect();
        if active_sources.is_empty() {
            return;
        }
        for u in active_sources {
            ws.heap.push(HeapNode {
                height: heights[u],
                index: u,
            });
        }
    } else {
        for (u, &h_u) in heights.iter().enumerate().take(n) {
            if is_active_source(u) {
                ws.heap.push(HeapNode {
                    height: h_u,
                    index: u,
                });
            }
        }
        if ws.heap.is_empty() {
            return;
        }
    }

    ws.finalized.clear();
    ws.finalized.resize(n, false);

    while let Some(HeapNode {
        height: h_u,
        index: u,
    }) = ws.heap.pop()
    {
        if ws.finalized[u] {
            continue;
        }
        ws.finalized[u] = true;

        if u >= topology.node_count() {
            continue;
        }

        for (v, dist) in topology.neighbors_with_distances(u) {
            if ws.finalized[v] || is_external[v] {
                continue;
            }

            let allowed = h_u + dist * tan_view.get(v);
            if allowed < heights[v] {
                heights[v] = allowed;
                ws.heap.push(HeapNode {
                    height: allowed,
                    index: v,
                });
            }
        }
    }
}

fn relax_pull_round(
    src: &[f64],
    dst: &mut [f64],
    topology: &MeshTopology,
    is_external: &[bool],
    tan_view: TanLimitView<'_>,
) -> bool {
    let n = src.len();
    let topo_nodes = topology.node_count();

    if n >= PAR_NODE_THRESHOLD {
        let any_changed = AtomicBool::new(false);
        dst.par_iter_mut().enumerate().for_each(|(v, out)| {
            let cur = src[v];
            if is_external[v] || v >= topo_nodes {
                *out = cur;
                return;
            }
            let tan_v = tan_view.get(v);
            let mut best = cur;
            for (u, dist) in topology.neighbors_with_distances(v) {
                let allowed = src[u] + dist * tan_v;
                if allowed < best {
                    best = allowed;
                }
            }
            *out = best;
            if best < cur {
                any_changed.store(true, AtomicOrdering::Relaxed);
            }
        });
        any_changed.load(AtomicOrdering::Relaxed)
    } else {
        let mut any_changed = false;
        for (v, out) in dst.iter_mut().enumerate() {
            let cur = src[v];
            if is_external[v] || v >= topo_nodes {
                *out = cur;
                continue;
            }
            let tan_v = tan_view.get(v);
            let mut best = cur;
            for (u, dist) in topology.neighbors_with_distances(v) {
                let allowed = src[u] + dist * tan_v;
                if allowed < best {
                    best = allowed;
                }
            }
            *out = best;
            if best < cur {
                any_changed = true;
            }
        }
        any_changed
    }
}

pub struct ThermalErosion {
    points: Vec<Vec2>,
    heights: Vec<f64>,
    graph: FlowGraph,
    mode: ThermalSlopeMode,
    ws: ThermalWorkspace,
}

impl ThermalErosion {
    pub fn new(points: Vec<Vec2>, heights: Vec<f64>, graph: FlowGraph, talus_slope: f64) -> Self {
        Self::with_mode(
            points,
            heights,
            graph,
            ThermalSlopeMode::UniformSlope {
                max_slope: talus_slope,
            },
        )
    }

    pub fn with_mode(
        points: Vec<Vec2>,
        heights: Vec<f64>,
        graph: FlowGraph,
        mode: ThermalSlopeMode,
    ) -> Self {
        let n = points.len();
        Self {
            points,
            heights,
            graph,
            mode,
            ws: ThermalWorkspace::with_capacity(n),
        }
    }

    pub fn update(&mut self) {
        apply_thermal_slope_limit_csr(
            &self.points,
            &mut self.heights,
            self.graph.topology(),
            &self.graph.is_external,
            &self.mode,
            &mut self.ws,
        );
    }

    pub fn heights(&self) -> &[f64] {
        &self.heights
    }
}
