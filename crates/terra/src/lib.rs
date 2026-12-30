//! Terra - Terrain generation and geomorphological erosion simulation library.
//!
//! Umbrella crate re-exporting all specialized workspace sub-crates (`terra-types`, `terra-math`,
//! `terra-noise`, `terra-uplift`, `terra-mesh`, `terra-hydrology`, `terra-hydraulic`,
//! `terra-erosion`, `terra-glacial`, `terra-sim`, `terra-render`, and `terra-io`).

pub use terra_hydraulic as erosion;
pub use terra_glacial as glacial;
pub use terra_io as io;
pub use terra_math as math;
pub use terra_noise as noise;

pub mod types {
    pub use terra_hydrology::flow_graph;
    pub use terra_hydrology::{FlowGraph, FlowRouting};
    pub use terra_types::*;
}

pub use terra_erosion::{fluvial_erosion, stream_power_equation, thermal_erosion};
pub use terra_hydrology::slope;
pub use terra_mesh::{delaunay, poisson_disc_sampler, voronoi};
pub use terra_render::{coloriser, heightfield, rasteriser};
pub use terra_sim::terrain_generator;
pub use terra_uplift as uplift;

// Core type re-exports
pub use types::{
    Bitmap, DirectedEdge, FlowGraph, FlowRouting, HashGrid, MeshTopology, Rect, Triangle,
    UndirectedEdge, UndirectedGraph, Vec2, Vec3, Vec3Ext, VecExt, INVALID_NODE, INVALID_TRIANGLE,
    NODE_EXTERNAL, NODE_LAKE,
};

// Convenience re-exports
pub use coloriser::{
    render_glacial_terrain, render_shaded_terrain, GlacialRenderConfig, RenderConfig,
    TerrainColorStyle,
};
pub use fluvial_erosion::{FluvialErosion, StepStats};
pub use glacial::{
    ElaSchedule, GlacialConfig, GlacialOutput, GlacialSimulator, GlacialStepStats, IceFlowModel,
    SlidingMode,
};
pub use rasteriser::{rasterize_barycentric, rasterize_gaussian};
pub use stream_power_equation::StreamPowerEquation;
pub use terrain_generator::{InitialHeights, TerrainConfig, TerrainGenerator, TerrainOutput};
pub use thermal_erosion::{apply_thermal_slope_limit, ThermalErosion, ThermalSlopeMode};
pub use uplift::{
    sample_uplift_map, sample_uplift_normalized, ConstantUplift, CustomUplift, DiscUplift,
    NoiseUplift, PiecewiseUplift, SmoothUplift, Uplift, ZeroUplift,
};
