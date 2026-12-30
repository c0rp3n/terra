pub mod coloriser;
pub mod heightfield;
pub mod rasteriser;

pub use coloriser::{
    raster, render_glacial_terrain, render_shaded_terrain, GlacialRenderConfig, RenderConfig,
    TerrainColorStyle,
};
pub use rasteriser::{rasterize_barycentric, rasterize_gaussian, rasterize_triangle};
