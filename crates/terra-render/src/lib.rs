pub mod coloriser;
pub mod heightfield;
pub mod rasteriser;

pub use coloriser::{raster, render_shaded_terrain, RenderConfig, TerrainColorStyle};
pub use rasteriser::{rasterize_barycentric, rasterize_gaussian, rasterize_triangle};
