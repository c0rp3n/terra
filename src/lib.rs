//! Terra - Terrain generation and simulation library

pub mod math;
pub mod noise;
pub mod io;
pub mod erosion;
pub mod types;

// Core type re-exports
pub use types::{
    Vec2, Vec3, VecExt, Vec3Ext, Triangle,
    INVALID_NODE, INVALID_TRIANGLE,
    NODE_LAKE,
    Rect, HashGrid, FlowGraph, UndirectedGraph, Bitmap,
    DirectedEdge,
};

// Core modules
pub mod heightfield;
pub mod coloriser;
pub mod poisson_disc_sampler;
pub mod delaunay;
pub mod voronoi;
pub mod slope;
pub mod thermal_erosion;
pub mod uplift;
pub mod stream_power_equation;
pub mod fluvial_erosion;
pub mod terrain_generator;
pub mod rasteriser;

// Re-exports for convenience
pub use fluvial_erosion::FluvialErosion;
pub use terrain_generator::TerrainGenerator;
pub use uplift::{Uplift, ConstantUplift, NoiseUplift, DiscUplift, SmoothUplift, PiecewiseUplift, CustomUplift, sample_uplift_map};
