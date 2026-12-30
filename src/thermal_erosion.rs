use crate::noise::SdNoise;
use crate::types::{FlowGraph, UndirectedGraph, Vec2, VecExt};
use petgraph::graph::NodeIndex;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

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

/// Enforce the paper's thermal talus slope ceiling over the full mesh graph `G` in `O(N log N)`
/// via upward Dijkstra Lipschitz projection from low elevations to high elevations.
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

    let tan_limits: Vec<f64> = (0..n)
        .map(|i| {
            mode.max_slope_tan(&points[i], heights[i])
                .unwrap_or(f64::INFINITY)
        })
        .collect();

    let mut finalized = vec![false; n];
    let mut heap = BinaryHeap::with_capacity(n * 2);
    for (i, &h) in heights.iter().enumerate() {
        heap.push(HeapNode {
            height: h,
            index: i,
        });
    }

    while let Some(HeapNode { height: h_u, index: u }) = heap.pop() {
        if finalized[u] {
            continue;
        }
        finalized[u] = true;

        let node_u = NodeIndex::new(u);
        if node_u.index() >= graph.node_count() {
            continue;
        }

        for nb in graph.neighbors(node_u) {
            let v = nb.index();
            if finalized[v] || is_external[v] {
                continue;
            }

            let dist = points[u].distance(&points[v]);
            let allowed = h_u + dist * tan_limits[v];
            if allowed < heights[v] {
                heights[v] = allowed;
                heap.push(HeapNode {
                    height: allowed,
                    index: v,
                });
            }
        }
    }
}

pub struct ThermalErosion {
    points: Vec<Vec2>,
    heights: Vec<f64>,
    graph: FlowGraph,
    mode: ThermalSlopeMode,
}

impl ThermalErosion {
    pub fn new(points: Vec<Vec2>, heights: Vec<f64>, graph: FlowGraph, talus_slope: f64) -> Self {
        Self {
            points,
            heights,
            graph,
            mode: ThermalSlopeMode::UniformSlope {
                max_slope: talus_slope,
            },
        }
    }

    pub fn with_mode(
        points: Vec<Vec2>,
        heights: Vec<f64>,
        graph: FlowGraph,
        mode: ThermalSlopeMode,
    ) -> Self {
        Self {
            points,
            heights,
            graph,
            mode,
        }
    }

    pub fn update(&mut self) {
        apply_thermal_slope_limit(
            &self.points,
            &mut self.heights,
            self.graph.get_graph(),
            &self.graph.is_external,
            &self.mode,
        );
    }

    pub fn heights(&self) -> &[f64] {
        &self.heights
    }
}
