use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;
use terra_types::{Triangle, Vec2, Vec3};

/// Export a triangulated Delaunay terrain mesh to a Wavefront `.obj` file (with Z-up or Y-up?
/// Coordinates match `(x, y, height)` used across `terra`).
pub fn try_write_obj(
    path: &Path,
    points: &[Vec2],
    heights: &[f64],
    triangles: &[Triangle],
) -> io::Result<()> {
    if points.len() != heights.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "points and heights length mismatch",
        ));
    }
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }

    let file = File::create(path)?;
    let mut out = BufWriter::new(file);

    for (i, p) in points.iter().enumerate() {
        let p3 = Vec3::new(p[0], p[1], heights[i]);
        writeln!(out, "v {} {} {}", p3[0], p3[1], p3[2])?;
    }

    for tri in triangles {
        writeln!(out, "f {} {} {} ", tri.v0 + 1, tri.v1 + 1, tri.v2 + 1)?;
    }

    out.flush()
}

/// Export a regular `raster_width x raster_height` DEM grid over `[0, domain_width] x [0, domain_height]`
/// as a triangulated Wavefront `.obj` surface mesh.
pub fn try_write_dem_obj(
    path: &Path,
    dem: &[f64],
    raster_width: usize,
    raster_height: usize,
    domain_width: f64,
    domain_height: f64,
) -> io::Result<()> {
    if dem.len() != raster_width * raster_height {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "DEM buffer length does not match raster_width * raster_height",
        ));
    }
    if raster_width < 2 || raster_height < 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "DEM OBJ export requires raster dimensions >= 2x2",
        ));
    }
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }

    let file = File::create(path)?;
    let mut out = BufWriter::new(file);

    let dx = domain_width / ((raster_width - 1) as f64);
    let dy = domain_height / ((raster_height - 1) as f64);

    for py in 0..raster_height {
        let y = py as f64 * dy;
        for px in 0..raster_width {
            let x = px as f64 * dx;
            let z = dem[py * raster_width + px];
            writeln!(out, "v {x} {y} {z}")?;
        }
    }

    for py in 0..(raster_height - 1) {
        for px in 0..(raster_width - 1) {
            let v00 = py * raster_width + px + 1;
            let v10 = v00 + 1;
            let v01 = (py + 1) * raster_width + px + 1;
            let v11 = v01 + 1;
            writeln!(out, "f {v00} {v10} {v11}")?;
            writeln!(out, "f {v00} {v11} {v01}")?;
        }
    }

    out.flush()
}

pub fn write_obj(filepath: &str, points: &[Vec2], heights: &[f64], triangles: &[Triangle]) {
    try_write_obj(Path::new(filepath), points, heights, triangles).unwrap();
}
