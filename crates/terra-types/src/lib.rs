pub mod bitmap;
pub mod directed_edge;
pub mod hash_grid;
pub mod mesh_topology;
pub mod rect;
pub mod simulation;
pub mod triangle;
pub mod undirected_edge;
pub mod undirected_graph;
pub mod vec;

pub const NODE_LAKE: usize = usize::MAX - 1;
pub const NODE_EXTERNAL: usize = usize::MAX;

pub use bitmap::Bitmap;
pub use directed_edge::DirectedEdge;
pub use hash_grid::HashGrid;
pub use mesh_topology::MeshTopology;
pub use rect::Rect;
pub use simulation::{StepStats, TerrainOutput};
pub use triangle::{Triangle, INVALID_NODE, INVALID_TRIANGLE};
pub use undirected_edge::UndirectedEdge;
pub use undirected_graph::UndirectedGraph;
pub use vec::{Vec2, Vec3, Vec3Ext, VecExt};
