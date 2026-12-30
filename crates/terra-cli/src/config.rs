use crate::presets::{
    build_canyon_plateau_heightmap, build_glacial_cirque_peak_grid,
    build_glacial_piedmont_front_grid, build_glacial_v_valley_mountain_grid,
    build_graben_uplift_map, build_ridge_fault_uplift_map, glacial_preset_config, preset_config,
};
use clap::parser::ValueSource;
use clap::ArgMatches;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::fs::{self, File};
use std::io::{BufReader, BufWriter};
use std::path::{Path, PathBuf};
use terra::io::{read_normalized_grid, HeightmapBitDepth};
use terra::noise::SdNoise;
use terra::{
    ConstantUplift, CustomUplift, DiscUplift, ElaSchedule, FlowRouting, GlacialConfig,
    GlacialRenderConfig, IceFlowModel, InitialHeights, NoiseUplift, PiecewiseUplift, RenderConfig,
    SlidingMode, SmoothUplift, StreamPowerEquation, TerrainColorStyle, TerrainConfig,
    ThermalSlopeMode, Uplift, ZeroUplift,
};

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct SimulationJobConfig {
    pub seed: i32,
    pub domain_width: f64,
    pub domain_height: f64,
    pub min_distance: f64,
    pub target_samples: Option<usize>,
    pub poisson_attempts: usize,
    pub uplift: UpliftSpec,
    pub stream_power_k: f64,
    pub stream_power_m: f64,
    pub stream_power_n: f64,
    pub target_height: Option<f64>,
    pub dt: f64,
    pub max_iterations: usize,
    pub convergence_threshold: Option<f64>,
    pub routing: RoutingMode,
    pub enable_lake_overflow: bool,
    pub pin_boundary_to_zero: bool,
    pub initial_heights: InitialReliefSpec,
    pub thermal: ThermalSpec,
    pub render: RenderOptionsSpec,
}

impl Default for SimulationJobConfig {
    fn default() -> Self {
        Self {
            seed: 2016,
            domain_width: 50_000.0,
            domain_height: 50_000.0,
            min_distance: 400.0,
            target_samples: None,
            poisson_attempts: 30,
            uplift: UpliftSpec::default(),
            stream_power_k: 5.61e-7,
            stream_power_m: 0.5,
            stream_power_n: 1.0,
            target_height: None,
            dt: 2.5e5,
            max_iterations: 200,
            convergence_threshold: None,
            routing: RoutingMode::Steepest,
            enable_lake_overflow: true,
            pin_boundary_to_zero: true,
            initial_heights: InitialReliefSpec::default(),
            thermal: ThermalSpec::default(),
            render: RenderOptionsSpec::default(),
        }
    }
}

impl SimulationJobConfig {
    /// Defaults tailored for eroding an existing terrain without uplift (Cordonnier et al. 2016, Sec. 6.4).
    pub fn default_erode() -> Self {
        Self {
            uplift: UpliftSpec {
                kind: UpliftKind::Zero,
                rate: 0.0,
                ..UpliftSpec::default()
            },
            dt: 3.5e4,
            max_iterations: 15,
            pin_boundary_to_zero: false,
            initial_heights: InitialReliefSpec {
                kind: InitialReliefKind::Fractal,
                amplitude: 1600.0,
                frequency: 1.0 / 14_000.0,
                octaves: 6,
                persistence: 0.55,
                offset: 0.0,
                image_path: None,
            },
            ..Self::default()
        }
    }

    pub fn load_json(path: &Path) -> Result<Self, String> {
        let file = File::open(path)
            .map_err(|e| format!("Failed to open config '{}': {e}", path.display()))?;
        serde_json::from_reader(BufReader::new(file))
            .map_err(|e| format!("Invalid JSON config '{}': {e}", path.display()))
    }

    pub fn save_json(&self, path: &Path) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)
                    .map_err(|e| format!("Failed to create directory '{}': {e}", parent.display()))?;
            }
        }
        let file = File::create(path)
            .map_err(|e| format!("Failed to create config '{}': {e}", path.display()))?;
        serde_json::to_writer_pretty(BufWriter::new(file), self)
            .map_err(|e| format!("Failed to write config '{}': {e}", path.display()))
    }

    pub fn resolved_min_distance(&self) -> Result<f64, String> {
        if self.domain_width <= 0.0 || self.domain_height <= 0.0 {
            return Err("Domain width and height must be strictly positive".to_string());
        }
        let d = if let Some(samples) = self.target_samples {
            if samples < 4 {
                return Err("--samples must be at least 4".to_string());
            }
            min_distance_from_target_samples(self.domain_width, self.domain_height, samples)
        } else {
            self.min_distance
        };
        if d <= 0.0 || !d.is_finite() {
            return Err("Resolved --min-distance must be finite and positive".to_string());
        }
        Ok(d)
    }

    pub fn resolved_k(&self) -> Result<f64, String> {
        if let Some(target_h) = self.target_height {
            if target_h <= 0.0 {
                return Err("--target-height must be strictly positive".to_string());
            }
            if self.uplift.rate <= 0.0 {
                return Err("--target-height requires a positive --uplift-rate".to_string());
            }
            // Cordonnier et al. (2016) Sec. 6.4 empirical rule: h_max (km) = 2.244 * u / k * 1e-3 => h_max (m) = 2.244 * u / k?
            // Note: at u = 5e-4 m/y, k = 5.61e-7 y^-1, u / k = 891.265 m and 2.244 * (u / k) = 2000.0 m.
            Ok(2.244 * self.uplift.rate / target_h)
        } else {
            if self.stream_power_k < 0.0 {
                return Err("--k must be non-negative".to_string());
            }
            Ok(self.stream_power_k)
        }
    }

    pub fn build_terrain_config_and_uplift(
        &self,
    ) -> Result<(TerrainConfig, Box<dyn Uplift>), String> {
        let min_distance = self.resolved_min_distance()?;
        let k = self.resolved_k()?;

        let (uplift_map_size, uplift_box): ((usize, usize), Box<dyn Uplift>) =
            self.uplift.build_uplift()?;

        let initial_heights = self.initial_heights.build_initial_heights()?;
        let thermal_mode = self.thermal.build_thermal_mode(self.seed);

        let routing = match self.routing {
            RoutingMode::Steepest => FlowRouting::SteepestDescent,
            RoutingMode::Lowest => FlowRouting::LowestNeighbor,
        };

        let config = TerrainConfig {
            domain_width: self.domain_width,
            domain_height: self.domain_height,
            min_distance,
            poisson_attempts: self.poisson_attempts.max(1),
            uplift_map_size,
            stream_power: StreamPowerEquation::new(k, self.stream_power_m, self.stream_power_n),
            dt: self.dt,
            max_iterations: self.max_iterations,
            convergence_threshold: self.convergence_threshold,
            enable_lake_overflow: self.enable_lake_overflow,
            routing,
            thermal_mode,
            initial_heights,
            pin_boundary_to_zero: self.pin_boundary_to_zero,
        };

        Ok((config, uplift_box))
    }
}

/// Estimate Poisson-disc `min_distance` on `[0, width] x [0, height]` (including boundary river-mouth
/// points) to achieve approximately `target_samples` total nodes:
/// `N(r) ≈ 0.6155 * W * H / r^2 + 2 * (W + H) / r`.
pub fn min_distance_from_target_samples(
    width: f64,
    height: f64,
    target_samples: usize,
) -> f64 {
    let area = width * height;
    let half_perim = width + height;
    let c = 0.6155 * area;
    let n = target_samples as f64;
    let inv_r = (-half_perim + (half_perim * half_perim + c * n).sqrt()) / c;
    (1.0 / inv_r.max(1e-12)).min(width.min(height))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RoutingMode {
    Steepest,
    Lowest,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum UpliftKind {
    Constant,
    Noise,
    Disc,
    Smooth,
    Piecewise,
    Ridge,
    Graben,
    Zero,
    Image,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct UpliftSpec {
    pub kind: UpliftKind,
    pub rate: f64,
    pub map_width: usize,
    pub map_height: usize,
    pub noise_scale: f64,
    pub seed_offset: i32,
    pub disc_radius: Option<f64>,
    pub background_rate_fraction: f64,
    pub axis: u8,
    pub bands: usize,
    pub image_path: Option<PathBuf>,
}

impl Default for UpliftSpec {
    fn default() -> Self {
        Self {
            kind: UpliftKind::Noise,
            rate: 5.0e-4,
            map_width: 512,
            map_height: 512,
            noise_scale: 0.008,
            seed_offset: 0,
            disc_radius: None,
            background_rate_fraction: 0.08,
            axis: 1,
            bands: 5,
            image_path: None,
        }
    }
}

pub type BuiltUplift = ((usize, usize), Box<dyn Uplift>);

impl UpliftSpec {
    pub fn build_uplift(&self) -> Result<BuiltUplift, String> {
        let w = self.map_width.max(2);
        let h = self.map_height.max(2);

        if let Some(ref img_path) = self.image_path {
            let (iw, ih, norm) = read_normalized_grid(img_path)
                .map_err(|e| format!("Failed to read uplift image '{}': {e}", img_path.display()))?;
            let scaled: Vec<f64> = norm.into_iter().map(|v| v * self.rate).collect();
            return Ok(((iw, ih), Box::new(CustomUplift::new(iw, ih, scaled))));
        }

        let boxed: Box<dyn Uplift> = match self.kind {
            UpliftKind::Zero => Box::new(ZeroUplift::new()),
            UpliftKind::Constant => Box::new(ConstantUplift::new(self.rate)),
            UpliftKind::Noise => Box::new(NoiseUplift::new(
                self.rate,
                2016_i32.wrapping_add(self.seed_offset),
                self.noise_scale,
            )),
            UpliftKind::Disc => {
                let cx = (w as f64) * 0.5;
                let cy = (h as f64) * 0.5;
                let radius = self
                    .disc_radius
                    .unwrap_or_else(|| 0.36 * (w.min(h) as f64));
                let bg = self.rate * self.background_rate_fraction;
                Box::new(DiscUplift::uniform_disc(self.rate, cx, cy, radius, bg))
            }
            UpliftKind::Smooth => Box::new(SmoothUplift::new(self.rate, self.axis)),
            UpliftKind::Piecewise => {
                Box::new(PiecewiseUplift::new(self.rate, self.axis, self.bands))
            }
            UpliftKind::Ridge => {
                let map = build_ridge_fault_uplift_map(w, h, self.rate);
                Box::new(CustomUplift::new(w, h, map))
            }
            UpliftKind::Graben => {
                let map = build_graben_uplift_map(w, h, self.rate);
                Box::new(CustomUplift::new(w, h, map))
            }
            UpliftKind::Image => {
                return Err(
                    "Uplift kind 'image' requires --uplift-image <path> to be specified"
                        .to_string(),
                );
            }
        };

        Ok(((w, h), boxed))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InitialReliefKind {
    Zero,
    Fractal,
    Heightmap,
    Canyon,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct InitialReliefSpec {
    pub kind: InitialReliefKind,
    pub amplitude: f64,
    pub offset: f64,
    pub frequency: f64,
    pub octaves: u8,
    pub persistence: f64,
    pub image_path: Option<PathBuf>,
}

impl Default for InitialReliefSpec {
    fn default() -> Self {
        Self {
            kind: InitialReliefKind::Zero,
            amplitude: 1500.0,
            offset: 0.0,
            frequency: 1.0 / 14_000.0,
            octaves: 6,
            persistence: 0.55,
            image_path: None,
        }
    }
}

impl InitialReliefSpec {
    pub fn build_initial_heights(&self) -> Result<InitialHeights, String> {
        match self.kind {
            InitialReliefKind::Zero => Ok(InitialHeights::Zero),
            InitialReliefKind::Fractal => Ok(InitialHeights::Fractal {
                amplitude: self.amplitude,
                frequency: self.frequency,
                octaves: self.octaves.max(1),
                persistence: self.persistence,
            }),
            InitialReliefKind::Canyon => {
                let w = 512usize;
                let h = 512usize;
                let values = build_canyon_plateau_heightmap(w, h);
                Ok(InitialHeights::Heightmap {
                    width: w,
                    height: h,
                    values,
                })
            }
            InitialReliefKind::Heightmap => {
                let Some(ref path) = self.image_path else {
                    return Err(
                        "Heightmap initial relief requires an image path (--init-image or --input)"
                            .to_string(),
                    );
                };
                let (w, h, norm) = read_normalized_grid(path)
                    .map_err(|e| format!("Failed to read initial heightmap '{}': {e}", path.display()))?;
                let values: Vec<f64> = norm
                    .into_iter()
                    .map(|v| self.offset + v * self.amplitude)
                    .collect();
                Ok(InitialHeights::Heightmap {
                    width: w,
                    height: h,
                    values,
                })
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ThermalKind {
    Uniform,
    Noise3d,
    Height,
    Stratified,
    None,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct ThermalSpec {
    pub kind: ThermalKind,
    pub talus_angle_deg: f64,
    pub min_angle_deg: f64,
    pub max_angle_deg: f64,
    pub frequency: f64,
    pub octaves: u8,
    pub persistence: f64,
    pub low_angle_deg: f64,
    pub high_angle_deg: f64,
    pub threshold_height: f64,
    pub transition_width: f64,
    pub cliff_angle_deg: f64,
    pub band_height: f64,
    pub cliff_fraction: f64,
}

impl Default for ThermalSpec {
    fn default() -> Self {
        Self {
            kind: ThermalKind::Uniform,
            talus_angle_deg: 30.0,
            min_angle_deg: 6.0,
            max_angle_deg: 54.0,
            frequency: 1.0 / 3_500.0,
            octaves: 4,
            persistence: 0.75,
            low_angle_deg: 18.0,
            high_angle_deg: 62.0,
            threshold_height: 1100.0,
            transition_width: 250.0,
            cliff_angle_deg: 68.0,
            band_height: 150.0,
            cliff_fraction: 0.45,
        }
    }
}

impl ThermalSpec {
    pub fn build_thermal_mode(&self, base_seed: i32) -> ThermalSlopeMode {
        match self.kind {
            ThermalKind::None => ThermalSlopeMode::Disabled,
            ThermalKind::Uniform => ThermalSlopeMode::Uniform {
                max_angle_deg: self.talus_angle_deg,
            },
            ThermalKind::Noise3d => ThermalSlopeMode::Noise3D {
                min_angle_deg: self.min_angle_deg,
                max_angle_deg: self.max_angle_deg,
                frequency: self.frequency,
                octaves: self.octaves.max(1),
                persistence: self.persistence,
                seed: base_seed.wrapping_add(7005),
            },
            ThermalKind::Height => ThermalSlopeMode::HeightDependent {
                low_angle_deg: self.low_angle_deg,
                high_angle_deg: self.high_angle_deg,
                threshold_height: self.threshold_height,
                transition_width: self.transition_width,
            },
            ThermalKind::Stratified => ThermalSlopeMode::Stratified {
                talus_angle_deg: self.talus_angle_deg,
                cliff_angle_deg: self.cliff_angle_deg,
                band_height: self.band_height,
                cliff_fraction: self.cliff_fraction,
            },
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DemMethod {
    Barycentric,
    Gaussian,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ObjMeshMode {
    Delaunay,
    Dem,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ColorPalette {
    Cartographic,
    Alpine,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct RenderOptionsSpec {
    pub raster_width: usize,
    pub raster_height: usize,
    pub dem_method: DemMethod,
    pub gaussian_sigma: Option<f64>,
    pub style: ColorPalette,
    pub vertical_exaggeration: f64,
    pub max_elevation_override: Option<f64>,
    pub river_area_cell_multiple: f64,
    pub show_rivers: bool,
    pub show_lakes: bool,
    pub show_sea_border: bool,
    pub heightmap_bit_depth: u8,
    pub obj_mode: ObjMeshMode,
}

impl Default for RenderOptionsSpec {
    fn default() -> Self {
        Self {
            raster_width: 512,
            raster_height: 512,
            dem_method: DemMethod::Barycentric,
            gaussian_sigma: None,
            style: ColorPalette::Cartographic,
            vertical_exaggeration: 2.2,
            max_elevation_override: None,
            river_area_cell_multiple: 10.0,
            show_rivers: true,
            show_lakes: true,
            show_sea_border: true,
            heightmap_bit_depth: 16,
            obj_mode: ObjMeshMode::Delaunay,
        }
    }
}

impl RenderOptionsSpec {
    pub fn to_render_config(&self) -> RenderConfig {
        RenderConfig {
            style: match self.style {
                ColorPalette::Cartographic => TerrainColorStyle::PaperCartographic,
                ColorPalette::Alpine => TerrainColorStyle::AlpineHypsometric,
            },
            vertical_exaggeration: self.vertical_exaggeration,
            max_elevation_override: self.max_elevation_override,
            show_lakes: self.show_lakes,
            show_rivers: self.show_rivers,
            river_area_cell_multiple: self.river_area_cell_multiple,
            show_sea_border: self.show_sea_border,
        }
    }

    pub fn bit_depth(&self) -> HeightmapBitDepth {
        if self.heightmap_bit_depth == 8 {
            HeightmapBitDepth::Bit8
        } else {
            HeightmapBitDepth::Bit16
        }
    }
}

#[inline]
pub fn is_cli(matches: &ArgMatches, id: &str) -> bool {
    matches.try_contains_id(id).is_ok()
        && matches.value_source(id) == Some(ValueSource::CommandLine)
}

/// Resolve `SimulationJobConfig` obeying 4-tier precedence:
/// `Base defaults < --preset <name> < --config <file.json> < Explicit CLI flags`.
pub fn resolve_job_config(
    matches: &ArgMatches,
    is_erode_subcommand: bool,
) -> Result<SimulationJobConfig, String> {
    let mut cfg = if is_erode_subcommand {
        SimulationJobConfig::default_erode()
    } else {
        SimulationJobConfig::default()
    };

    if is_cli(matches, "preset") {
        if let Some(name) = matches.get_one::<String>("preset") {
            cfg = preset_config(name)
                .ok_or_else(|| format!("Unknown preset '{name}'"))?;
        }
    }

    if is_cli(matches, "config") {
        if let Some(path) = matches.get_one::<PathBuf>("config") {
            cfg = SimulationJobConfig::load_json(path)?;
        }
    }

    // Domain & Detail CLI overrides
    if is_cli(matches, "size-km") {
        let km = *matches.get_one::<f64>("size-km").unwrap();
        cfg.domain_width = km * 1000.0;
        cfg.domain_height = km * 1000.0;
    }
    if is_cli(matches, "width") {
        cfg.domain_width = *matches.get_one::<f64>("width").unwrap();
    }
    if is_cli(matches, "height") {
        cfg.domain_height = *matches.get_one::<f64>("height").unwrap();
    }
    if is_cli(matches, "min-distance") {
        cfg.min_distance = *matches.get_one::<f64>("min-distance").unwrap();
        cfg.target_samples = None;
    }
    if is_cli(matches, "samples") {
        cfg.target_samples = Some(*matches.get_one::<usize>("samples").unwrap());
    }
    if is_cli(matches, "poisson-attempts") {
        cfg.poisson_attempts = *matches.get_one::<usize>("poisson-attempts").unwrap();
    }
    if is_cli(matches, "seed") {
        cfg.seed = *matches.get_one::<i32>("seed").unwrap();
    }

    // Tectonic Uplift CLI overrides
    if is_cli(matches, "uplift") {
        cfg.uplift.kind = match matches.get_one::<String>("uplift").unwrap().as_str() {
            "constant" => UpliftKind::Constant,
            "noise" => UpliftKind::Noise,
            "disc" => UpliftKind::Disc,
            "smooth" => UpliftKind::Smooth,
            "piecewise" => UpliftKind::Piecewise,
            "ridge" => UpliftKind::Ridge,
            "graben" => UpliftKind::Graben,
            "zero" => UpliftKind::Zero,
            other => return Err(format!("Unsupported uplift pattern '{other}'")),
        };
        cfg.uplift.image_path = None;
    }
    if is_cli(matches, "uplift-image") {
        let p = matches.get_one::<PathBuf>("uplift-image").unwrap().clone();
        cfg.uplift.kind = UpliftKind::Image;
        cfg.uplift.image_path = Some(p);
    }
    if is_cli(matches, "uplift-rate") {
        cfg.uplift.rate = *matches.get_one::<f64>("uplift-rate").unwrap();
        if cfg.uplift.rate > 0.0 && cfg.uplift.kind == UpliftKind::Zero && !is_cli(matches, "uplift") {
            cfg.uplift.kind = UpliftKind::Constant;
        }
    }
    if is_cli(matches, "uplift-map-size") {
        let raw = matches.get_one::<String>("uplift-map-size").unwrap();
        let (uw, uh) = parse_dimensions(raw)?;
        cfg.uplift.map_width = uw;
        cfg.uplift.map_height = uh;
    }
    if is_cli(matches, "uplift-scale") {
        cfg.uplift.noise_scale = *matches.get_one::<f64>("uplift-scale").unwrap();
    }
    if is_cli(matches, "disc-radius") {
        cfg.uplift.disc_radius = Some(*matches.get_one::<f64>("disc-radius").unwrap());
    }
    if is_cli(matches, "uplift-axis") {
        cfg.uplift.axis = if matches.get_one::<String>("uplift-axis").unwrap() == "x" {
            0
        } else {
            1
        };
    }
    if is_cli(matches, "bands") {
        cfg.uplift.bands = *matches.get_one::<usize>("bands").unwrap();
    }

    // Stream Power & Hydrology CLI overrides
    if is_cli(matches, "k") {
        cfg.stream_power_k = *matches.get_one::<f64>("k").unwrap();
        cfg.target_height = None;
    }
    if is_cli(matches, "target-height") {
        cfg.target_height = Some(*matches.get_one::<f64>("target-height").unwrap());
    }
    if is_cli(matches, "m") {
        cfg.stream_power_m = *matches.get_one::<f64>("m").unwrap();
    }
    if is_cli(matches, "n") {
        cfg.stream_power_n = *matches.get_one::<f64>("n").unwrap();
    }
    if is_cli(matches, "dt") {
        cfg.dt = *matches.get_one::<f64>("dt").unwrap();
    }
    if is_cli(matches, "iterations") {
        cfg.max_iterations = *matches.get_one::<usize>("iterations").unwrap();
    }
    if is_cli(matches, "convergence") {
        cfg.convergence_threshold = Some(*matches.get_one::<f64>("convergence").unwrap());
    }
    if is_cli(matches, "routing") {
        cfg.routing = match matches.get_one::<String>("routing").unwrap().as_str() {
            "steepest" => RoutingMode::Steepest,
            "lowest" => RoutingMode::Lowest,
            other => return Err(format!("Unsupported routing mode '{other}'")),
        };
    }
    if is_cli(matches, "no-lake-overflow") && matches.get_flag("no-lake-overflow") {
        cfg.enable_lake_overflow = false;
    }
    if is_cli(matches, "lake-overflow") && matches.get_flag("lake-overflow") {
        cfg.enable_lake_overflow = true;
    }
    if is_cli(matches, "unpinned-boundary") && matches.get_flag("unpinned-boundary") {
        cfg.pin_boundary_to_zero = false;
    }
    if is_cli(matches, "pin-boundary") && matches.get_flag("pin-boundary") {
        cfg.pin_boundary_to_zero = true;
    }

    // Initial Relief CLI overrides (`generate` vs `erode`)
    if !is_erode_subcommand {
        if is_cli(matches, "init") {
            cfg.initial_heights.kind = match matches.get_one::<String>("init").unwrap().as_str() {
                "zero" => InitialReliefKind::Zero,
                "fractal" => InitialReliefKind::Fractal,
                "heightmap" => InitialReliefKind::Heightmap,
                "canyon" => InitialReliefKind::Canyon,
                other => return Err(format!("Unsupported --init mode '{other}'")),
            };
        }
        if is_cli(matches, "init-image") {
            cfg.initial_heights.kind = InitialReliefKind::Heightmap;
            cfg.initial_heights.image_path =
                Some(matches.get_one::<PathBuf>("init-image").unwrap().clone());
        }
        if is_cli(matches, "init-amplitude") {
            cfg.initial_heights.amplitude = *matches.get_one::<f64>("init-amplitude").unwrap();
        }
        if is_cli(matches, "init-frequency") {
            cfg.initial_heights.frequency = *matches.get_one::<f64>("init-frequency").unwrap();
        }
        if is_cli(matches, "init-octaves") {
            cfg.initial_heights.octaves = *matches.get_one::<u8>("init-octaves").unwrap();
        }
        if is_cli(matches, "init-persistence") {
            cfg.initial_heights.persistence = *matches.get_one::<f64>("init-persistence").unwrap();
        }
    } else {
        if is_cli(matches, "fractal") && matches.get_flag("fractal") {
            cfg.initial_heights.kind = InitialReliefKind::Fractal;
            cfg.initial_heights.image_path = None;
        }
        if is_cli(matches, "input") {
            cfg.initial_heights.kind = InitialReliefKind::Heightmap;
            cfg.initial_heights.image_path =
                Some(matches.get_one::<PathBuf>("input").unwrap().clone());
        }
        if is_cli(matches, "elevation-scale") {
            cfg.initial_heights.amplitude = *matches.get_one::<f64>("elevation-scale").unwrap();
        }
        if is_cli(matches, "elevation-offset") {
            cfg.initial_heights.offset = *matches.get_one::<f64>("elevation-offset").unwrap();
        }
        if is_cli(matches, "amplitude") {
            cfg.initial_heights.amplitude = *matches.get_one::<f64>("amplitude").unwrap();
        }
        if is_cli(matches, "frequency") {
            cfg.initial_heights.frequency = *matches.get_one::<f64>("frequency").unwrap();
        }
        if is_cli(matches, "octaves") {
            cfg.initial_heights.octaves = *matches.get_one::<u8>("octaves").unwrap();
        }
        if is_cli(matches, "persistence") {
            cfg.initial_heights.persistence = *matches.get_one::<f64>("persistence").unwrap();
        }
    }

    // Thermal Talus CLI overrides
    if is_cli(matches, "thermal") {
        cfg.thermal.kind = match matches.get_one::<String>("thermal").unwrap().as_str() {
            "uniform" => ThermalKind::Uniform,
            "noise3d" => ThermalKind::Noise3d,
            "height" => ThermalKind::Height,
            "stratified" => ThermalKind::Stratified,
            "none" => ThermalKind::None,
            other => return Err(format!("Unsupported thermal mode '{other}'")),
        };
    }
    if is_cli(matches, "talus-angle") {
        cfg.thermal.talus_angle_deg = *matches.get_one::<f64>("talus-angle").unwrap();
    }
    if is_cli(matches, "min-angle") {
        cfg.thermal.min_angle_deg = *matches.get_one::<f64>("min-angle").unwrap();
    }
    if is_cli(matches, "max-angle") {
        cfg.thermal.max_angle_deg = *matches.get_one::<f64>("max-angle").unwrap();
    }
    if is_cli(matches, "thermal-freq") {
        cfg.thermal.frequency = *matches.get_one::<f64>("thermal-freq").unwrap();
    }
    if is_cli(matches, "thermal-octaves") {
        cfg.thermal.octaves = *matches.get_one::<u8>("thermal-octaves").unwrap();
    }
    if is_cli(matches, "thermal-persistence") {
        cfg.thermal.persistence = *matches.get_one::<f64>("thermal-persistence").unwrap();
    }
    if is_cli(matches, "low-angle") {
        cfg.thermal.low_angle_deg = *matches.get_one::<f64>("low-angle").unwrap();
    }
    if is_cli(matches, "high-angle") {
        cfg.thermal.high_angle_deg = *matches.get_one::<f64>("high-angle").unwrap();
    }
    if is_cli(matches, "threshold-height") {
        cfg.thermal.threshold_height = *matches.get_one::<f64>("threshold-height").unwrap();
    }
    if is_cli(matches, "transition-width") {
        cfg.thermal.transition_width = *matches.get_one::<f64>("transition-width").unwrap();
    }
    if is_cli(matches, "cliff-angle") {
        cfg.thermal.cliff_angle_deg = *matches.get_one::<f64>("cliff-angle").unwrap();
    }
    if is_cli(matches, "band-height") {
        cfg.thermal.band_height = *matches.get_one::<f64>("band-height").unwrap();
    }
    if is_cli(matches, "cliff-fraction") {
        cfg.thermal.cliff_fraction = *matches.get_one::<f64>("cliff-fraction").unwrap();
    }

    apply_render_cli_overrides(matches, &mut cfg.render);

    Ok(cfg)
}

pub fn apply_render_cli_overrides(matches: &ArgMatches, render: &mut RenderOptionsSpec) {
    if is_cli(matches, "raster-size") {
        let s = *matches.get_one::<usize>("raster-size").unwrap();
        render.raster_width = s;
        render.raster_height = s;
    }
    if is_cli(matches, "raster-width") {
        render.raster_width = *matches.get_one::<usize>("raster-width").unwrap();
    }
    if is_cli(matches, "raster-height") {
        render.raster_height = *matches.get_one::<usize>("raster-height").unwrap();
    }
    if is_cli(matches, "dem-method") {
        render.dem_method = match matches.get_one::<String>("dem-method").unwrap().as_str() {
            "gaussian" => DemMethod::Gaussian,
            _ => DemMethod::Barycentric,
        };
    }
    if is_cli(matches, "gaussian-sigma") {
        render.gaussian_sigma = Some(*matches.get_one::<f64>("gaussian-sigma").unwrap());
    }
    if is_cli(matches, "style") {
        render.style = match matches.get_one::<String>("style").unwrap().as_str() {
            "alpine" => ColorPalette::Alpine,
            _ => ColorPalette::Cartographic,
        };
    }
    if is_cli(matches, "exaggeration") {
        render.vertical_exaggeration = *matches.get_one::<f64>("exaggeration").unwrap();
    }
    if is_cli(matches, "max-elevation") {
        render.max_elevation_override = Some(*matches.get_one::<f64>("max-elevation").unwrap());
    }
    if is_cli(matches, "river-threshold") {
        render.river_area_cell_multiple = *matches.get_one::<f64>("river-threshold").unwrap();
    }
    if is_cli(matches, "no-rivers") && matches.get_flag("no-rivers") {
        render.show_rivers = false;
    }
    if is_cli(matches, "rivers") && matches.get_flag("rivers") {
        render.show_rivers = true;
    }
    if is_cli(matches, "no-lakes") && matches.get_flag("no-lakes") {
        render.show_lakes = false;
    }
    if is_cli(matches, "lakes") && matches.get_flag("lakes") {
        render.show_lakes = true;
    }
    if is_cli(matches, "no-sea-border") && matches.get_flag("no-sea-border") {
        render.show_sea_border = false;
    }
    if is_cli(matches, "sea-border") && matches.get_flag("sea-border") {
        render.show_sea_border = true;
    }
    if is_cli(matches, "bit-depth") {
        render.heightmap_bit_depth = match matches.get_one::<String>("bit-depth").unwrap().as_str()
        {
            "8" => 8,
            _ => 16,
        };
    }
    if is_cli(matches, "obj-mode") {
        render.obj_mode = match matches.get_one::<String>("obj-mode").unwrap().as_str() {
            "dem" => ObjMeshMode::Dem,
            _ => ObjMeshMode::Delaunay,
        };
    }
}

fn parse_dimensions(raw: &str) -> Result<(usize, usize), String> {
    if let Some((w_str, h_str)) = raw.split_once('x').or_else(|| raw.split_once('X')) {
        let w: usize = w_str
            .parse()
            .map_err(|_| format!("Invalid width in '{raw}'"))?;
        let h: usize = h_str
            .parse()
            .map_err(|_| format!("Invalid height in '{raw}'"))?;
        if w < 2 || h < 2 {
            return Err("Uplift map dimensions must be at least 2x2".to_string());
        }
        Ok((w, h))
    } else {
        let s: usize = raw
            .parse()
            .map_err(|_| format!("Invalid uplift map size '{raw}' (expected N or WxH)"))?;
        if s < 2 {
            return Err("Uplift map size must be at least 2".to_string());
        }
        Ok((s, s))
    }
}

// ============================================================================
// Cordonnier et al. (2023) Glacial Erosion Job Configuration (`terra glacial`)
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum GlacialInitialReliefKind {
    #[default]
    AlpineValleys,
    CirqueMassif,
    PiedmontFront,
    Fractal,
    Heightmap,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum GlacialObjSurface {
    #[default]
    Bedrock,
    IceSurface,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct GlacialInitialReliefSpec {
    pub kind: GlacialInitialReliefKind,
    pub amplitude: f64,
    pub offset: f64,
    pub frequency: f64,
    pub octaves: u8,
    pub persistence: f64,
    pub image_path: Option<PathBuf>,
}

impl Default for GlacialInitialReliefSpec {
    fn default() -> Self {
        Self {
            kind: GlacialInitialReliefKind::AlpineValleys,
            amplitude: 2_850.0,
            offset: 0.0,
            frequency: 1.0 / 8_000.0,
            octaves: 6,
            persistence: 0.54,
            image_path: None,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct GlacialRenderSpec {
    pub raster_width: Option<usize>,
    pub raster_height: Option<usize>,
    pub style: ColorPalette,
    pub vertical_exaggeration: f64,
    pub max_elevation_override: Option<f64>,
    pub show_ice: bool,
    pub min_ice_render_thickness: f64,
    pub show_lakes: bool,
    pub show_rivers: bool,
    pub river_area_cell_multiple: f64,
    pub heightmap_bit_depth: u8,
    pub obj_surface: GlacialObjSurface,
}

impl Default for GlacialRenderSpec {
    fn default() -> Self {
        Self {
            raster_width: None,
            raster_height: None,
            style: ColorPalette::Alpine,
            vertical_exaggeration: 2.0,
            max_elevation_override: None,
            show_ice: true,
            min_ice_render_thickness: 1.0,
            show_lakes: true,
            show_rivers: true,
            river_area_cell_multiple: 65.0,
            heightmap_bit_depth: 16,
            obj_surface: GlacialObjSurface::Bedrock,
        }
    }
}

impl GlacialRenderSpec {
    pub fn resolved_dimensions(&self, nx: usize, ny: usize) -> (usize, usize) {
        (
            self.raster_width.unwrap_or(nx).max(2),
            self.raster_height.unwrap_or(ny).max(2),
        )
    }

    pub fn to_render_config(&self, show_ice_override: Option<bool>) -> GlacialRenderConfig {
        GlacialRenderConfig {
            style: match self.style {
                ColorPalette::Cartographic => TerrainColorStyle::PaperCartographic,
                ColorPalette::Alpine => TerrainColorStyle::AlpineHypsometric,
            },
            vertical_exaggeration: self.vertical_exaggeration,
            max_elevation_override: self.max_elevation_override,
            show_ice: show_ice_override.unwrap_or(self.show_ice),
            min_ice_render_thickness: self.min_ice_render_thickness,
            show_lakes: self.show_lakes,
            show_rivers: self.show_rivers,
            river_area_cell_multiple: self.river_area_cell_multiple,
        }
    }

    pub fn bit_depth(&self) -> HeightmapBitDepth {
        if self.heightmap_bit_depth == 8 {
            HeightmapBitDepth::Bit8
        } else {
            HeightmapBitDepth::Bit16
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct GlacialJobConfig {
    pub seed: i32,
    pub initial_relief: GlacialInitialReliefSpec,
    pub simulation: GlacialConfig,
    pub render: GlacialRenderSpec,
}

impl Default for GlacialJobConfig {
    fn default() -> Self {
        glacial_preset_config("alpine-valley").unwrap_or(Self {
            seed: 2023,
            initial_relief: GlacialInitialReliefSpec::default(),
            simulation: GlacialConfig::default(),
            render: GlacialRenderSpec::default(),
        })
    }
}

impl GlacialJobConfig {
    pub fn load_json(path: &Path) -> Result<Self, String> {
        let file = File::open(path)
            .map_err(|e| format!("Failed to open glacial config '{}': {e}", path.display()))?;
        serde_json::from_reader(BufReader::new(file))
            .map_err(|e| format!("Invalid JSON glacial config '{}': {e}", path.display()))
    }

    pub fn save_json(&self, path: &Path) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)
                    .map_err(|e| format!("Failed to create directory '{}': {e}", parent.display()))?;
            }
        }
        let file = File::create(path)
            .map_err(|e| format!("Failed to create glacial config '{}': {e}", path.display()))?;
        serde_json::to_writer_pretty(BufWriter::new(file), self)
            .map_err(|e| format!("Failed to write glacial config '{}': {e}", path.display()))
    }

    /// Synthesize or load the initial bedrock grid (`nx * ny`), adapting `(nx, ny)` automatically
    /// to an input heightmap's dimensions when `adopt_image_dims` is true.
    pub fn build_initial_bedrock(&mut self, adopt_image_dims: bool) -> Result<Vec<f64>, String> {
        if self.simulation.dx <= 0.0 || !self.simulation.dx.is_finite() {
            return Err("--dx must be finite and strictly positive".to_string());
        }
        if self.simulation.dt <= 0.0 || !self.simulation.dt.is_finite() {
            return Err("--dt must be finite and strictly positive".to_string());
        }

        match self.initial_relief.kind {
            GlacialInitialReliefKind::Heightmap => {
                let Some(ref path) = self.initial_relief.image_path else {
                    return Err("Glacial heightmap mode requires `--input <IMAGE>`".to_string());
                };
                let (iw, ih, norm) = read_normalized_grid(path)
                    .map_err(|e| format!("Failed to read input heightmap '{}': {e}", path.display()))?;
                if adopt_image_dims {
                    self.simulation.nx = iw.max(4);
                    self.simulation.ny = ih.max(4);
                }
                let nx = self.simulation.nx;
                let ny = self.simulation.ny;
                if nx < 4 || ny < 4 {
                    return Err("Grid dimensions must be at least 4x4".to_string());
                }
                let offset = self.initial_relief.offset;
                let amp = self.initial_relief.amplitude;
                if iw == nx && ih == ny {
                    Ok(norm.into_iter().map(|v| offset + v * amp).collect())
                } else {
                    Ok(resample_heightmap_bilinear(&norm, iw, ih, nx, ny, offset, amp))
                }
            }
            kind => {
                let nx = self.simulation.nx;
                let ny = self.simulation.ny;
                if nx < 4 || ny < 4 {
                    return Err("Grid dimensions must be at least 4x4".to_string());
                }
                let dx = self.simulation.dx;
                let amp = self.initial_relief.amplitude;
                let grid = match kind {
                    GlacialInitialReliefKind::AlpineValleys => {
                        build_glacial_v_valley_mountain_grid(nx, ny, dx, self.seed, amp)
                    }
                    GlacialInitialReliefKind::CirqueMassif => {
                        build_glacial_cirque_peak_grid(nx, ny, dx, self.seed, amp)
                    }
                    GlacialInitialReliefKind::PiedmontFront => {
                        build_glacial_piedmont_front_grid(nx, ny, dx, self.seed, amp)
                    }
                    GlacialInitialReliefKind::Fractal => {
                        let noise = SdNoise::new(self.seed);
                        let freq = self.initial_relief.frequency;
                        let octs = self.initial_relief.octaves.max(1);
                        let pers = self.initial_relief.persistence;
                        let offset = self.initial_relief.offset;
                        let mut out = vec![0.0; nx * ny];
                        out.par_chunks_mut(nx).enumerate().for_each(|(iy, row)| {
                            let y_m = iy as f64 * dx;
                            for (ix, cell) in row.iter_mut().enumerate() {
                                let x_m = ix as f64 * dx;
                                let fbm = noise.fbm2d(x_m * freq, y_m * freq, octs, 2.0, pers);
                                *cell = offset + ((0.5 + 0.6 * fbm).clamp(0.0, 1.0)) * amp;
                            }
                        });
                        out
                    }
                    GlacialInitialReliefKind::Heightmap => unreachable!(),
                };
                Ok(grid)
            }
        }
    }
}

fn resample_heightmap_bilinear(
    norm: &[f64],
    iw: usize,
    ih: usize,
    nx: usize,
    ny: usize,
    offset: f64,
    amp: f64,
) -> Vec<f64> {
    let mut out = vec![0.0; nx * ny];
    let sx = (iw.saturating_sub(1) as f64) / (nx.saturating_sub(1).max(1) as f64);
    let sy = (ih.saturating_sub(1) as f64) / (ny.saturating_sub(1).max(1) as f64);

    out.par_chunks_mut(nx).enumerate().for_each(|(iy, row)| {
        let fy = iy as f64 * sy;
        let y0 = (fy.floor() as usize).min(ih - 1);
        let y1 = (y0 + 1).min(ih - 1);
        let ty = fy - (y0 as f64);
        for (ix, cell) in row.iter_mut().enumerate() {
            let fx = ix as f64 * sx;
            let x0 = (fx.floor() as usize).min(iw - 1);
            let x1 = (x0 + 1).min(iw - 1);
            let tx = fx - (x0 as f64);
            let v00 = norm[y0 * iw + x0];
            let v10 = norm[y0 * iw + x1];
            let v01 = norm[y1 * iw + x0];
            let v11 = norm[y1 * iw + x1];
            let top = v00 + tx * (v10 - v00);
            let bot = v01 + tx * (v11 - v01);
            *cell = offset + (top + ty * (bot - top)) * amp;
        }
    });
    out
}

/// Resolve `GlacialJobConfig` obeying 4-tier precedence:
/// `Base defaults < --preset <name> < --config <file.json> < Explicit CLI flags`.
pub fn resolve_glacial_job_config(matches: &ArgMatches) -> Result<(GlacialJobConfig, bool), String> {
    let mut cfg = GlacialJobConfig::default();

    if is_cli(matches, "preset") {
        if let Some(name) = matches.get_one::<String>("preset") {
            cfg = glacial_preset_config(name)
                .ok_or_else(|| format!("Unknown glacial preset '{name}'"))?;
        }
    }

    if is_cli(matches, "config") {
        if let Some(path) = matches.get_one::<PathBuf>("config") {
            cfg = GlacialJobConfig::load_json(path)?;
        }
    }

    let explicit_grid_dims = is_cli(matches, "grid-size")
        || is_cli(matches, "grid-width")
        || is_cli(matches, "grid-height")
        || is_cli(matches, "config");

    if is_cli(matches, "grid-size") {
        let s = *matches.get_one::<usize>("grid-size").unwrap();
        cfg.simulation.nx = s;
        cfg.simulation.ny = s;
    }
    if is_cli(matches, "grid-width") {
        cfg.simulation.nx = *matches.get_one::<usize>("grid-width").unwrap();
    }
    if is_cli(matches, "grid-height") {
        cfg.simulation.ny = *matches.get_one::<usize>("grid-height").unwrap();
    }
    if is_cli(matches, "dx") {
        cfg.simulation.dx = *matches.get_one::<f64>("dx").unwrap();
    }
    if is_cli(matches, "seed") {
        cfg.seed = *matches.get_one::<i32>("seed").unwrap();
    }

    // Input Relief overrides
    if is_cli(matches, "fractal") && matches.get_flag("fractal") {
        cfg.initial_relief.kind = GlacialInitialReliefKind::Fractal;
        cfg.initial_relief.image_path = None;
    }
    if is_cli(matches, "input") {
        cfg.initial_relief.kind = GlacialInitialReliefKind::Heightmap;
        cfg.initial_relief.image_path =
            Some(matches.get_one::<PathBuf>("input").unwrap().clone());
    }
    if is_cli(matches, "elevation-scale") {
        cfg.initial_relief.amplitude = *matches.get_one::<f64>("elevation-scale").unwrap();
    }
    if is_cli(matches, "elevation-offset") {
        cfg.initial_relief.offset = *matches.get_one::<f64>("elevation-offset").unwrap();
    }
    if is_cli(matches, "amplitude") {
        cfg.initial_relief.amplitude = *matches.get_one::<f64>("amplitude").unwrap();
    }
    if is_cli(matches, "frequency") {
        cfg.initial_relief.frequency = *matches.get_one::<f64>("frequency").unwrap();
    }
    if is_cli(matches, "octaves") {
        cfg.initial_relief.octaves = *matches.get_one::<u8>("octaves").unwrap();
    }
    if is_cli(matches, "persistence") {
        cfg.initial_relief.persistence = *matches.get_one::<f64>("persistence").unwrap();
    }

    // Climate & Ice Flow overrides
    if is_cli(matches, "ice-model") {
        cfg.simulation.ice_model = match matches.get_one::<String>("ice-model").unwrap().as_str() {
            "sia" => IceFlowModel::ShallowIce,
            _ => IceFlowModel::Blatter,
        };
    }
    if is_cli(matches, "layers") {
        cfg.simulation.vertical_layers = (*matches.get_one::<usize>("layers").unwrap()).max(1);
    }
    if is_cli(matches, "dz-min") {
        cfg.simulation.dz_min = *matches.get_one::<f64>("dz-min").unwrap();
    }
    if is_cli(matches, "blatter-iters") {
        cfg.simulation.blatter_max_iters = *matches.get_one::<usize>("blatter-iters").unwrap();
    }
    if is_cli(matches, "ela") {
        let ela = *matches.get_one::<f64>("ela").unwrap();
        cfg.simulation.ela = ElaSchedule::Constant { ela };
    }
    if is_cli(matches, "ela-linear") {
        let raw = matches.get_one::<String>("ela-linear").unwrap();
        let parts: Vec<&str> = raw.split(',').map(str::trim).collect();
        if parts.len() != 2 {
            return Err(format!(
                "Invalid --ela-linear '{raw}': expected 'START_M,END_M' (e.g. '2800,1300')"
            ));
        }
        let start_ela: f64 = parts[0]
            .parse()
            .map_err(|_| format!("Invalid start ELA in --ela-linear '{raw}'"))?;
        let end_ela: f64 = parts[1]
            .parse()
            .map_err(|_| format!("Invalid end ELA in --ela-linear '{raw}'"))?;
        cfg.simulation.ela = ElaSchedule::Linear { start_ela, end_ela };
    }
    if is_cli(matches, "ela-cycle") {
        let raw = matches.get_one::<String>("ela-cycle").unwrap();
        let parts: Vec<&str> = raw.split(',').map(str::trim).collect();
        if parts.len() != 3 {
            return Err(format!(
                "Invalid --ela-cycle '{raw}': expected 'GLACIAL_M,INTERGLACIAL_M,PERIOD_YR'"
            ));
        }
        let glacial_ela: f64 = parts[0]
            .parse()
            .map_err(|_| format!("Invalid glacial ELA in --ela-cycle '{raw}'"))?;
        let interglacial_ela: f64 = parts[1]
            .parse()
            .map_err(|_| format!("Invalid interglacial ELA in --ela-cycle '{raw}'"))?;
        let period_years: f64 = parts[2]
            .parse()
            .map_err(|_| format!("Invalid period in --ela-cycle '{raw}'"))?;
        cfg.simulation.ela = ElaSchedule::Cyclic {
            glacial_ela,
            interglacial_ela,
            period_years,
            glacial_duty_cycle: 0.72,
        };
    }
    if is_cli(matches, "beta") {
        cfg.simulation.beta = *matches.get_one::<f64>("beta").unwrap();
    }
    if is_cli(matches, "precip-max") {
        cfg.simulation.precip_max = *matches.get_one::<f64>("precip-max").unwrap();
    }

    if is_cli(matches, "sliding-c") || is_cli(matches, "cold-altitude") || is_cli(matches, "cold-sliding-c") {
        let c_temp = if is_cli(matches, "sliding-c") {
            *matches.get_one::<f64>("sliding-c").unwrap()
        } else {
            match cfg.simulation.sliding {
                SlidingMode::Uniform { c } => c,
                SlidingMode::AltitudeDependent { c_temperate, .. } => c_temperate,
                SlidingMode::CustomMap { .. } => 1_600.0,
            }
        };

        if is_cli(matches, "cold-altitude") {
            let cold_alt = *matches.get_one::<f64>("cold-altitude").unwrap();
            let c_cold = if is_cli(matches, "cold-sliding-c") {
                *matches.get_one::<f64>("cold-sliding-c").unwrap()
            } else {
                2.5e5
            };
            cfg.simulation.sliding = SlidingMode::AltitudeDependent {
                c_temperate: c_temp,
                c_cold,
                cold_altitude: cold_alt,
                transition_width: 280.0,
            };
        } else {
            cfg.simulation.sliding = SlidingMode::Uniform { c: c_temp };
        }
    }

    if is_cli(matches, "dt") {
        cfg.simulation.dt = *matches.get_one::<f64>("dt").unwrap();
    }
    if is_cli(matches, "iterations") {
        cfg.simulation.iterations = *matches.get_one::<usize>("iterations").unwrap();
    }
    if is_cli(matches, "cfl") {
        cfg.simulation.cfl_factor = *matches.get_one::<f64>("cfl").unwrap();
    }
    if is_cli(matches, "multiscale-levels") {
        cfg.simulation.multiscale_levels = *matches.get_one::<usize>("multiscale-levels").unwrap();
    }
    if is_cli(matches, "multiscale-factor") {
        cfg.simulation.multiscale_factor = *matches.get_one::<f64>("multiscale-factor").unwrap();
    }

    // Erosion parameters & Fig. 5 process ablation switches
    if is_cli(matches, "ice-shield") {
        cfg.simulation.ice_shield_threshold = *matches.get_one::<f64>("ice-shield").unwrap();
    }
    if is_cli(matches, "k-abrasion") {
        cfg.simulation.k_abrasion = *matches.get_one::<f64>("k-abrasion").unwrap();
    }
    if is_cli(matches, "l-abrasion") {
        cfg.simulation.l_abrasion = *matches.get_one::<f64>("l-abrasion").unwrap();
    }
    if is_cli(matches, "k-quarrying") {
        cfg.simulation.k_quarrying = *matches.get_one::<f64>("k-quarrying").unwrap();
    }
    if is_cli(matches, "k-hillslope") {
        cfg.simulation.k_hillslope = *matches.get_one::<f64>("k-hillslope").unwrap();
    }
    if is_cli(matches, "k-fluvial") {
        cfg.simulation.k_fluvial = *matches.get_one::<f64>("k-fluvial").unwrap();
    }
    if is_cli(matches, "m") {
        cfg.simulation.m_fluvial = *matches.get_one::<f64>("m").unwrap();
    }
    if is_cli(matches, "n") {
        cfg.simulation.n_fluvial = *matches.get_one::<f64>("n").unwrap();
    }
    if is_cli(matches, "k-debris") {
        cfg.simulation.k_debris = *matches.get_one::<f64>("k-debris").unwrap();
    }
    if is_cli(matches, "k-debris-area") {
        cfg.simulation.k_debris_area = *matches.get_one::<f64>("k-debris-area").unwrap();
    }
    if is_cli(matches, "critical-slope-deg") {
        let deg = *matches.get_one::<f64>("critical-slope-deg").unwrap();
        cfg.simulation.critical_slope = deg.clamp(0.0, 88.0).to_radians().tan();
    }
    if is_cli(matches, "uplift-rate") {
        cfg.simulation.uplift_rate = *matches.get_one::<f64>("uplift-rate").unwrap();
    }

    if is_cli(matches, "no-abrasion") && matches.get_flag("no-abrasion") {
        cfg.simulation.k_abrasion = 0.0;
    }
    if is_cli(matches, "no-quarrying") && matches.get_flag("no-quarrying") {
        cfg.simulation.k_quarrying = 0.0;
    }
    if is_cli(matches, "no-hillslope") && matches.get_flag("no-hillslope") {
        cfg.simulation.k_hillslope = 0.0;
    }
    if is_cli(matches, "no-fluvial") && matches.get_flag("no-fluvial") {
        cfg.simulation.k_fluvial = 0.0;
    }
    if is_cli(matches, "no-debris") && matches.get_flag("no-debris") {
        cfg.simulation.k_debris = 0.0;
    }

    // Render overrides
    if is_cli(matches, "raster-size") {
        let s = *matches.get_one::<usize>("raster-size").unwrap();
        cfg.render.raster_width = Some(s);
        cfg.render.raster_height = Some(s);
    }
    if is_cli(matches, "raster-width") {
        cfg.render.raster_width = Some(*matches.get_one::<usize>("raster-width").unwrap());
    }
    if is_cli(matches, "raster-height") {
        cfg.render.raster_height = Some(*matches.get_one::<usize>("raster-height").unwrap());
    }
    if is_cli(matches, "style") {
        cfg.render.style = match matches.get_one::<String>("style").unwrap().as_str() {
            "cartographic" => ColorPalette::Cartographic,
            _ => ColorPalette::Alpine,
        };
    }
    if is_cli(matches, "exaggeration") {
        cfg.render.vertical_exaggeration = *matches.get_one::<f64>("exaggeration").unwrap();
    }
    if is_cli(matches, "max-elevation") {
        cfg.render.max_elevation_override = Some(*matches.get_one::<f64>("max-elevation").unwrap());
    }
    if is_cli(matches, "no-ice") && matches.get_flag("no-ice") {
        cfg.render.show_ice = false;
    }
    if is_cli(matches, "ice") && matches.get_flag("ice") {
        cfg.render.show_ice = true;
    }
    if is_cli(matches, "no-rivers") && matches.get_flag("no-rivers") {
        cfg.render.show_rivers = false;
    }
    if is_cli(matches, "no-lakes") && matches.get_flag("no-lakes") {
        cfg.render.show_lakes = false;
    }
    if is_cli(matches, "bit-depth") {
        cfg.render.heightmap_bit_depth = match matches.get_one::<String>("bit-depth").unwrap().as_str() {
            "8" => 8,
            _ => 16,
        };
    }
    if is_cli(matches, "obj-surface") {
        cfg.render.obj_surface = match matches.get_one::<String>("obj-surface").unwrap().as_str() {
            "ice" => GlacialObjSurface::IceSurface,
            _ => GlacialObjSurface::Bedrock,
        };
    }

    let adopt_image_dims = !explicit_grid_dims;
    Ok((cfg, adopt_image_dims))
}
