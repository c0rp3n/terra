use crate::delaunay::triangulate;
use crate::fluvial_erosion::{FluvialErosion, StepStats};
use crate::noise::SdNoise;
use crate::poisson_disc_sampler::PoissonDiscSampler;
use crate::stream_power_equation::StreamPowerEquation;
use crate::thermal_erosion::ThermalSlopeMode;
use crate::types::{FlowGraph, FlowRouting, MeshTopology, Rect, Triangle, Vec2};
use crate::uplift::{sample_uplift_normalized, NoiseUplift, Uplift};
use crate::voronoi::compute_clipped_voronoi_areas_csr;
use rayon::prelude::*;
use std::boxed::Box;

const PAR_NODE_THRESHOLD: usize = 1024;

/// Initial node elevation specification prior to running the uplift/erosion simulation loop.
#[derive(Clone, Debug, Default)]
pub enum InitialHeights {
    /// Start from a flat continent at sea level `h_k(0) = 0` (Cordonnier et al. 2016, Sec. 4.1).
    #[default]
    Zero,
    /// Initialize from a multi-octave fBm fractal heightfield in `[0, amplitude]`
    /// (for stream-power erosion without uplift, Sec. 6.4, Fig. 14).
    Fractal {
        amplitude: f64,
        frequency: f64,
        octaves: u8,
        persistence: f64,
    },
    /// Initialize from a 2D elevation grid `(grid_width, grid_height, data)` sampled bilinearly
    /// over the domain (e.g. sketched plateau/canyon strokes, Sec. 6.4, Fig. 15).
    Heightmap {
        width: usize,
        height: usize,
        values: Vec<f64>,
    },
}

/// Physical and numerical parameters for the Cordonnier et al. (2016) terrain simulation.
#[derive(Clone, Debug)]
pub struct TerrainConfig {
    /// Physical domain width in meters (Paper Sec. 6 default: `50_000.0` m = 50 km).
    pub domain_width: f64,
    /// Physical domain height in meters (Paper Sec. 6 default: `50_000.0` m = 50 km).
    pub domain_height: f64,
    /// Minimum Poisson-disc point spacing in meters (controls mesh resolution `N`).
    pub min_distance: f64,
    /// Max candidate attempts per active point during Bridson Poisson-disc sampling.
    pub poisson_attempts: usize,
    /// Resolution `(width, height)` of the rasterized uplift map `U`.
    pub uplift_map_size: (usize, usize),
    /// Stream power law parameters `(k, m, n)` (Paper Sec. 6 default: `k = 5.61e-7 y^-1, m = 0.5, n = 1.0`).
    pub stream_power: StreamPowerEquation,
    /// Geological time step `dt` in years (Paper Sec. 6 default: `2.5e5` years).
    pub dt: f64,
    /// Maximum number of solver iterations (Paper Sec. 6: converges in `100..300` steps).
    pub max_iterations: usize,
    /// Optional stabilization threshold on `max_k |h_k(t + dt) - h_k(t)|` in meters (Sec. 3.2).
    pub convergence_threshold: Option<f64>,
    /// Enable the `O(N + M log M)` lake overflow pass-connection step (Sec. 4.3).
    pub enable_lake_overflow: bool,
    /// Local stream tree routing rule (`SteepestDescent` or `LowestNeighbor`).
    pub routing: FlowRouting,
    /// Thermal erosion talus slope limiting mode (Sec. 5 & Sec. 6.4; default: `Uniform(30°)`).
    pub thermal_mode: ThermalSlopeMode,
    /// Initial elevation distribution before iteration 0.
    pub initial_heights: InitialHeights,
    /// Pin perimeter external nodes (`is_external`) to sea level `h = 0.0`.
    pub pin_boundary_to_zero: bool,
}

impl Default for TerrainConfig {
    /// Exact default physical settings reported in Cordonnier et al. (2016) Section 6:
    /// `50 x 50 km^2`, `k = 5.61e-7 y^-1`, `m = 0.5`, `n = 1.0`, `dt = 2.5e5 y`, `30°` talus.
    fn default() -> Self {
        Self {
            domain_width: 50_000.0,
            domain_height: 50_000.0,
            min_distance: 400.0,
            poisson_attempts: 30,
            uplift_map_size: (512, 512),
            stream_power: StreamPowerEquation::default(),
            dt: 2.5e5,
            max_iterations: 200,
            convergence_threshold: None,
            enable_lake_overflow: true,
            routing: FlowRouting::SteepestDescent,
            thermal_mode: ThermalSlopeMode::Uniform {
                max_angle_deg: 30.0,
            },
            initial_heights: InitialHeights::Zero,
            pin_boundary_to_zero: true,
        }
    }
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
        self.heights
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min)
    }

    pub fn max_height(&self) -> f64 {
        self.heights
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max)
    }
}

pub struct TerrainGenerator {
    seed: i32,
}

impl TerrainGenerator {
    pub fn new(seed: i32) -> Self {
        Self { seed }
    }

    pub fn seed(&self) -> i32 {
        self.seed
    }

    /// Run the Cordonnier et al. (2016) coupled tectonic uplift and fluvial erosion simulation.
    pub fn simulate(&self, config: &TerrainConfig, uplift: &dyn Uplift) -> TerrainOutput {
        self.simulate_with_observer(config, uplift, |_, _, _| {})
    }

    /// Run the simulation while invoking `observer(iteration_1_based, &solver, step_stats)`
    /// after each time step (useful for capturing intermediate snapshots such as Fig. 12).
    pub fn simulate_with_observer<F>(
        &self,
        config: &TerrainConfig,
        uplift: &dyn Uplift,
        mut observer: F,
    ) -> TerrainOutput
    where
        F: FnMut(usize, &FluvialErosion, StepStats),
    {
        // Step 1 (Sec. 4.1): Seeded Poisson-disc sampling with sea-level boundary nodes
        let mut sampler = PoissonDiscSampler::with_seed(self.seed as u64);
        let sampled = sampler.sample_domain(
            config.domain_width,
            config.domain_height,
            config.min_distance,
            config.poisson_attempts,
            true,
        );
        let points = sampled.points;
        let n = points.len();

        // Step 2 (Sec. 4.1): Delaunay triangulation, planar graph G, and static CSR topology
        let triangles = triangulate(&points);
        let (graph, hull_boundary) = FlowGraph::build_graph_and_boundary(n, &triangles);
        let flat_points = Self::flatten_points(&points);
        let topology = MeshTopology::from_graph_flat_points(n, &graph, &flat_points);

        let mut is_external = sampled.is_external;
        for i in 0..n {
            if hull_boundary[i] {
                is_external[i] = true;
            }
        }

        // Step 3 (Sec. 4.1): Clipped Voronoi cell areas a_k (m^2)
        let bounds = Rect::new(0.0, 0.0, config.domain_width, config.domain_height);
        let cell_areas = compute_clipped_voronoi_areas_csr(&points, &topology, bounds);

        // Step 4: Initial elevations h_k(0)
        let mut heights = self.build_initial_heights(config, &points, &is_external);

        // Step 5: Sample uplift map U(p_k) at each graph node
        let (uw, uh) = config.uplift_map_size;
        let uplift_map = uplift.generate(uw, uh);
        let sample_node_uplift = |(i, p): (usize, &Vec2)| -> f64 {
            if is_external[i] {
                0.0
            } else {
                sample_uplift_normalized(
                    &uplift_map,
                    uw,
                    uh,
                    p[0],
                    p[1],
                    config.domain_width,
                    config.domain_height,
                )
            }
        };
        let uplift_rates: Vec<f64> = if n >= PAR_NODE_THRESHOLD {
            points
                .par_iter()
                .enumerate()
                .map(sample_node_uplift)
                .collect()
        } else {
            points.iter().enumerate().map(sample_node_uplift).collect()
        };

        let flow_graph = FlowGraph::with_topology_and_metadata(
            n,
            graph,
            topology,
            flat_points,
            heights.clone(),
            cell_areas,
            is_external,
            config.enable_lake_overflow,
            config.routing,
        );

        let mut solver = FluvialErosion::with_uplift_and_thermal(
            points.clone(),
            heights,
            flow_graph,
            config.stream_power,
            config.thermal_mode.clone(),
            uplift_rates,
            config.dt,
        );

        let mut history = Vec::with_capacity(config.max_iterations);
        for iter in 0..config.max_iterations {
            let stats = solver.step();
            history.push(stats);
            observer(iter + 1, &solver, stats);

            if iter > 0 {
                if let Some(tol) = config.convergence_threshold {
                    if stats.max_dh < tol {
                        break;
                    }
                }
            }
        }

        // Refresh hydrology so drainage_areas, flow, and lake_water_level reflect final heights
        solver.refresh_hydrology();
        let (final_heights, final_flow_graph) = solver.into_parts();
        heights = final_heights;

        TerrainOutput {
            domain_width: config.domain_width,
            domain_height: config.domain_height,
            points,
            triangles,
            heights,
            drainage_areas: final_flow_graph.drainage_areas,
            cell_areas: final_flow_graph.cell_areas,
            lake_water_level: final_flow_graph.lake_water_level,
            flow: final_flow_graph.flow,
            base_flow: final_flow_graph.base_flow,
            is_external: final_flow_graph.is_external,
            history,
        }
    }

    /// Convenience wrapper over a `[0, width] x [0, height]` domain with a custom `Uplift`.
    ///
    /// Automatically scales `k` and `dt` when `uplift` uses normalized unit rates (e.g. `1.0`)
    /// or small pixel domains so relief scales proportionally to domain dimensions.
    pub fn generate_with_uplift(
        &self,
        width: usize,
        height: usize,
        min_distance: f64,
        _scale: f64,
        iterations: usize,
        uplift: Box<dyn Uplift>,
    ) -> (Vec<Vec2>, Vec<Triangle>, Vec<f64>) {
        let domain_w = width as f64;
        let domain_h = height as f64;
        let domain_ref = domain_w.max(domain_h).max(1.0);

        // Peek at peak uplift rate to choose physically consistent dt & k if normalized (u ~ 1.0)
        let preview = uplift.generate(width.clamp(2, 64), height.clamp(2, 64));
        let u_peak = preview
            .iter()
            .copied()
            .fold(0.0f64, f64::max)
            .max(5.0e-4);

        // Paper ratio at 50 km: h_max ≈ 2000 m = 0.04 * 50_000 m, with u_ref * dt_ref = 125 m
        let scale_ratio = domain_ref / 50_000.0;
        let dt = (125.0 * scale_ratio) / u_peak;
        let k = (5.61e-7 / (5.0e-4 * scale_ratio)) * u_peak;

        let config = TerrainConfig {
            domain_width: domain_w,
            domain_height: domain_h,
            min_distance,
            uplift_map_size: (width.max(2), height.max(2)),
            stream_power: StreamPowerEquation::new(k, 0.5, 1.0),
            dt,
            max_iterations: iterations,
            ..TerrainConfig::default()
        };

        let out = self.simulate(&config, uplift.as_ref());
        (out.points, out.triangles, out.heights)
    }

    pub fn generate(
        &self,
        width: usize,
        height: usize,
        min_distance: f64,
        scale: f64,
        iterations: usize,
    ) -> (Vec<Vec2>, Vec<Triangle>, Vec<f64>) {
        let uplift = Box::new(NoiseUplift::new(5.0e-4, self.seed, scale));
        self.generate_with_uplift(width, height, min_distance, scale, iterations, uplift)
    }

    fn build_initial_heights(
        &self,
        config: &TerrainConfig,
        points: &[Vec2],
        is_external: &[bool],
    ) -> Vec<f64> {
        let n = points.len();
        let mut heights = match &config.initial_heights {
            InitialHeights::Zero => vec![0.0; n],
            InitialHeights::Fractal {
                amplitude,
                frequency,
                octaves,
                persistence,
            } => {
                let noise = SdNoise::new(self.seed);
                let eval = |p: &Vec2| -> f64 {
                    let fbm = noise.fbm2d(
                        p[0] * *frequency,
                        p[1] * *frequency,
                        *octaves,
                        2.0,
                        *persistence,
                    );
                    ((0.5 + 0.6 * fbm).clamp(0.0, 1.0)) * *amplitude
                };
                if n >= PAR_NODE_THRESHOLD {
                    points.par_iter().map(eval).collect()
                } else {
                    points.iter().map(eval).collect()
                }
            }
            InitialHeights::Heightmap {
                width,
                height,
                values,
            } => {
                let eval = |p: &Vec2| -> f64 {
                    sample_uplift_normalized(
                        values,
                        *width,
                        *height,
                        p[0],
                        p[1],
                        config.domain_width,
                        config.domain_height,
                    )
                };
                if n >= PAR_NODE_THRESHOLD {
                    points.par_iter().map(eval).collect()
                } else {
                    points.iter().map(eval).collect()
                }
            }
        };

        if config.pin_boundary_to_zero {
            for (i, &ext) in is_external.iter().enumerate() {
                if ext {
                    heights[i] = 0.0;
                }
            }
        }

        heights
    }

    fn flatten_points(points: &[Vec2]) -> Vec<f64> {
        let mut flat = Vec::with_capacity(points.len() * 2);
        for p in points {
            flat.push(p[0]);
            flat.push(p[1]);
        }
        flat
    }
}
