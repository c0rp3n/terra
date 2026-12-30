//! Terra - Terrain generation and simulation library

pub mod erosion;
pub mod io;
pub mod math;
pub mod noise;
pub mod types;

// Core type re-exports
pub use types::{
    Bitmap, DirectedEdge, FlowGraph, FlowRouting, HashGrid, Rect, Triangle, UndirectedGraph, Vec2,
    Vec3, Vec3Ext, VecExt, INVALID_NODE, INVALID_TRIANGLE, NODE_EXTERNAL, NODE_LAKE,
};

// Core modules
pub mod coloriser;
pub mod delaunay;
pub mod fluvial_erosion;
pub mod heightfield;
pub mod poisson_disc_sampler;
pub mod rasteriser;
pub mod slope;
pub mod stream_power_equation;
pub mod terrain_generator;
pub mod thermal_erosion;
pub mod uplift;
pub mod voronoi;

// Re-exports for convenience
pub use coloriser::{render_shaded_terrain, RenderConfig, TerrainColorStyle};
pub use fluvial_erosion::{FluvialErosion, StepStats};
pub use rasteriser::{rasterize_barycentric, rasterize_gaussian};
pub use stream_power_equation::StreamPowerEquation;
pub use terrain_generator::{InitialHeights, TerrainConfig, TerrainGenerator, TerrainOutput};
pub use thermal_erosion::{apply_thermal_slope_limit, ThermalErosion, ThermalSlopeMode};
pub use uplift::{
    sample_uplift_map, sample_uplift_normalized, ConstantUplift, CustomUplift, DiscUplift,
    NoiseUplift, PiecewiseUplift, SmoothUplift, Uplift, ZeroUplift,
};
