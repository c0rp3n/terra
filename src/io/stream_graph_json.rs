use crate::fluvial_erosion::StepStats;
use crate::terrain_generator::TerrainOutput;
use crate::types::{Triangle, Vec2};
use serde::{Deserialize, Serialize};
use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter};
use std::path::Path;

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
