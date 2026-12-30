use serde::{Deserialize, Serialize};
use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter};
use std::path::Path;
use terra_glacial::{GlacialOutput, GlacialStepStats};
use terra_types::{StepStats, TerrainOutput, Triangle, Vec2};

#[derive(Debug, Clone, Serialize, Deserialize)]
struct StepStatsDto {
    max_dh: f64,
    mean_dh: f64,
    max_height: f64,
    receiver_changes: usize,
    lake_count: usize,
}

impl From<StepStats> for StepStatsDto {
    fn from(s: StepStats) -> Self {
        Self {
            max_dh: s.max_dh,
            mean_dh: s.mean_dh,
            max_height: s.max_height,
            receiver_changes: s.receiver_changes,
            lake_count: s.lake_count,
        }
    }
}

impl From<StepStatsDto> for StepStats {
    fn from(d: StepStatsDto) -> Self {
        Self {
            max_dh: d.max_dh,
            mean_dh: d.mean_dh,
            max_height: d.max_height,
            receiver_changes: d.receiver_changes,
            lake_count: d.lake_count,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct TerrainOutputDto {
    domain_width: f64,
    domain_height: f64,
    points: Vec<[f64; 2]>,
    triangles: Vec<[usize; 3]>,
    heights: Vec<f64>,
    drainage_areas: Vec<f64>,
    cell_areas: Vec<f64>,
    lake_water_level: Vec<f64>,
    flow: Vec<usize>,
    base_flow: Vec<usize>,
    is_external: Vec<bool>,
    history: Vec<StepStatsDto>,
}

/// Summary and per-step convergence diagnostics exported via `--save-stats`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SimulationStatsReport {
    pub domain_width: f64,
    pub domain_height: f64,
    pub node_count: usize,
    pub triangle_count: usize,
    pub iterations_executed: usize,
    pub min_height: f64,
    pub max_height: f64,
    pub mean_height: f64,
    pub submerged_lake_nodes: usize,
    pub elapsed_ms: f64,
    pub history: Vec<StepStatsSummary>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StepStatsSummary {
    pub iteration: usize,
    pub max_dh: f64,
    pub mean_dh: f64,
    pub max_height: f64,
    pub receiver_changes: usize,
    pub lake_count: usize,
}

impl SimulationStatsReport {
    pub fn from_output(output: &TerrainOutput, elapsed_ms: f64) -> Self {
        let n = output.heights.len();
        let mean_height = if n > 0 {
            output.heights.iter().sum::<f64>() / (n as f64)
        } else {
            0.0
        };
        let submerged_lake_nodes = output
            .heights
            .iter()
            .zip(output.lake_water_level.iter())
            .filter(|(&h, &wl)| wl > h + 1e-2)
            .count();

        let history = output
            .history
            .iter()
            .enumerate()
            .map(|(idx, s)| StepStatsSummary {
                iteration: idx + 1,
                max_dh: s.max_dh,
                mean_dh: s.mean_dh,
                max_height: s.max_height,
                receiver_changes: s.receiver_changes,
                lake_count: s.lake_count,
            })
            .collect();

        Self {
            domain_width: output.domain_width,
            domain_height: output.domain_height,
            node_count: output.points.len(),
            triangle_count: output.triangles.len(),
            iterations_executed: output.history.len(),
            min_height: if n > 0 { output.min_height() } else { 0.0 },
            max_height: if n > 0 { output.max_height() } else { 0.0 },
            mean_height,
            submerged_lake_nodes,
            elapsed_ms,
            history,
        }
    }
}

/// Serialize a complete `TerrainOutput` vector stream graph to a JSON file.
pub fn save_terrain_output_json(path: &Path, output: &TerrainOutput) -> io::Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    let dto = TerrainOutputDto {
        domain_width: output.domain_width,
        domain_height: output.domain_height,
        points: output.points.iter().map(|p| [p[0], p[1]]).collect(),
        triangles: output
            .triangles
            .iter()
            .map(|t| [t.v0, t.v1, t.v2])
            .collect(),
        heights: output.heights.clone(),
        drainage_areas: output.drainage_areas.clone(),
        cell_areas: output.cell_areas.clone(),
        lake_water_level: output.lake_water_level.clone(),
        flow: output.flow.clone(),
        base_flow: output.base_flow.clone(),
        is_external: output.is_external.clone(),
        history: output.history.iter().copied().map(Into::into).collect(),
    };

    let file = File::create(path)?;
    serde_json::to_writer(BufWriter::new(file), &dto)
        .map_err(|e| io::Error::other(format!("JSON write error: {e}")))
}

/// Deserialize a `TerrainOutput` vector stream graph from a JSON file.
pub fn load_terrain_output_json(path: &Path) -> io::Result<TerrainOutput> {
    let file = File::open(path)?;
    let dto: TerrainOutputDto = serde_json::from_reader(BufReader::new(file))
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("JSON parse error: {e}")))?;

    let n = dto.points.len();
    if dto.heights.len() != n
        || dto.drainage_areas.len() != n
        || dto.cell_areas.len() != n
        || dto.lake_water_level.len() != n
        || dto.flow.len() != n
        || dto.base_flow.len() != n
        || dto.is_external.len() != n
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Corrupt stream-graph JSON: per-node array lengths do not match point count",
        ));
    }

    for &[v0, v1, v2] in &dto.triangles {
        if v0 >= n || v1 >= n || v2 >= n {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Corrupt stream-graph JSON: triangle vertex index out of bounds",
            ));
        }
    }

    Ok(TerrainOutput {
        domain_width: dto.domain_width,
        domain_height: dto.domain_height,
        points: dto.points.into_iter().map(|[x, y]| Vec2::new(x, y)).collect(),
        triangles: dto
            .triangles
            .into_iter()
            .map(|[v0, v1, v2]| Triangle::new(v0, v1, v2))
            .collect(),
        heights: dto.heights,
        drainage_areas: dto.drainage_areas,
        cell_areas: dto.cell_areas,
        lake_water_level: dto.lake_water_level,
        flow: dto.flow,
        base_flow: dto.base_flow,
        is_external: dto.is_external,
        history: dto.history.into_iter().map(Into::into).collect(),
    })
}

/// Write a pretty-printed `SimulationStatsReport` JSON file.
pub fn save_stats_report_json(path: &Path, report: &SimulationStatsReport) -> io::Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    let file = File::create(path)?;
    serde_json::to_writer_pretty(BufWriter::new(file), report)
        .map_err(|e| io::Error::other(format!("JSON stats write error: {e}")))
}

/// Summary and per-step diagnostics for Cordonnier et al. (2023) glacial erosion (`terra glacial --save-stats`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GlacialStatsReport {
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub domain_width: f64,
    pub domain_height: f64,
    pub iterations_executed: usize,
    pub min_bedrock: f64,
    pub max_bedrock: f64,
    pub mean_bedrock: f64,
    pub max_ice_thickness: f64,
    pub mean_ice_thickness: f64,
    pub final_glaciated_area_km2: f64,
    pub mean_total_erosion_m: f64,
    pub max_total_erosion_m: f64,
    pub elapsed_ms: f64,
    pub history: Vec<GlacialStepStats>,
}

impl GlacialStatsReport {
    pub fn from_output(output: &GlacialOutput, elapsed_ms: f64) -> Self {
        let n = output.bedrock.len();
        let inv_n = if n > 0 { 1.0 / (n as f64) } else { 0.0 };
        let mean_bedrock = output.bedrock.iter().sum::<f64>() * inv_n;
        let mean_ice_thickness = output.ice_thickness.iter().sum::<f64>() * inv_n;
        let cell_km2 = (output.dx * output.dx) * 1.0e-6;
        let final_glaciated_area_km2 =
            (output.ice_thickness.iter().filter(|&&h| h > 1.0).count() as f64) * cell_km2;

        let mut sum_erosion = 0.0_f64;
        let mut max_erosion = 0.0_f64;
        for (&z0, &z1) in output.initial_bedrock.iter().zip(output.bedrock.iter()) {
            let e = (z0 - z1).max(0.0);
            sum_erosion += e;
            if e > max_erosion {
                max_erosion = e;
            }
        }

        Self {
            nx: output.nx,
            ny: output.ny,
            dx: output.dx,
            domain_width: output.domain_width(),
            domain_height: output.domain_height(),
            iterations_executed: output.history.len(),
            min_bedrock: if n > 0 { output.min_bedrock() } else { 0.0 },
            max_bedrock: if n > 0 { output.max_bedrock() } else { 0.0 },
            mean_bedrock,
            max_ice_thickness: if n > 0 { output.max_ice_thickness() } else { 0.0 },
            mean_ice_thickness,
            final_glaciated_area_km2,
            mean_total_erosion_m: sum_erosion * inv_n,
            max_total_erosion_m: max_erosion,
            elapsed_ms,
            history: output.history.clone(),
        }
    }
}

/// Write a pretty-printed `GlacialStatsReport` JSON file.
pub fn save_glacial_stats_json(path: &Path, report: &GlacialStatsReport) -> io::Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    let file = File::create(path)?;
    serde_json::to_writer_pretty(BufWriter::new(file), report)
        .map_err(|e| io::Error::other(format!("JSON glacial stats write error: {e}")))
}
