use crate::config::{
    ColorPalette, GlacialInitialReliefKind, GlacialInitialReliefSpec, GlacialJobConfig,
    GlacialRenderSpec, InitialReliefKind, InitialReliefSpec, RenderOptionsSpec,
    SimulationJobConfig, ThermalKind, ThermalSpec, UpliftKind, UpliftSpec,
};
use rayon::prelude::*;
use terra::noise::SdNoise;
use terra::{
    rasterize_barycentric, CustomUplift, ElaSchedule, GlacialConfig, SlidingMode,
    StreamPowerEquation, TerrainConfig, TerrainGenerator, ThermalSlopeMode,
};

pub const PRESET_NAMES: [&str; 10] = [
    "default",
    "cordillera",
    "disc",
    "smooth",
    "piecewise",
    "fractal-erosion",
    "canyon",
    "graben",
    "noise3d-cliffs",
    "summit-cliffs",
];

pub const GLACIAL_PRESET_NAMES: [&str; 5] = [
    "alpine-valley",
    "cirque",
    "piedmont",
    "cold-vs-temperate",
    "glacial-cycle",
];

pub const ALL_PRESET_NAMES: [&str; 15] = [
    "default",
    "cordillera",
    "disc",
    "smooth",
    "piecewise",
    "fractal-erosion",
    "canyon",
    "graben",
    "noise3d-cliffs",
    "summit-cliffs",
    "alpine-valley",
    "cirque",
    "piedmont",
    "cold-vs-temperate",
    "glacial-cycle",
];

pub struct PresetMetadata {
    pub name: &'static str,
    pub paper_ref: &'static str,
    pub summary: &'static str,
}

pub const PRESET_CATALOG: [PresetMetadata; 10] = [
    PresetMetadata {
        name: "default",
        paper_ref: "Sec. 6 baseline",
        summary: "50x50 km multi-octave Perlin uplift, k=5.61e-7, dt=2.5e5 yr, 30 deg uniform talus",
    },
    PresetMetadata {
        name: "cordillera",
        paper_ref: "Figs. 1, 11, 12",
        summary: "Curved fault-belt cordillera ridge with flanking foothills over 300 steps",
    },
    PresetMetadata {
        name: "disc",
        paper_ref: "Fig. 13 top-right",
        summary: "Circular uniform uplift dome producing radial dendritic valleys",
    },
    PresetMetadata {
        name: "smooth",
        paper_ref: "Fig. 13 bottom-left",
        summary: "Linear tectonic uplift gradient producing parallel gradient-aligned valleys",
    },
    PresetMetadata {
        name: "piecewise",
        paper_ref: "Fig. 13 bottom-right",
        summary: "Five stepped fault-block uplift bands across the continent",
    },
    PresetMetadata {
        name: "fractal-erosion",
        paper_ref: "Sec. 6.4, Fig. 14",
        summary: "fBm fractal mountain range eroded without uplift over 12 short steps",
    },
    PresetMetadata {
        name: "canyon",
        paper_ref: "Sec. 6.4, Fig. 15",
        summary: "Tilted plateau with meandering river carved into stratified cliff/talus bands",
    },
    PresetMetadata {
        name: "graben",
        paper_ref: "Sec. 6.4, Fig. 16",
        summary: "Enclosed intermontane graben ring demonstrating O(N + M log M) lake overflow",
    },
    PresetMetadata {
        name: "noise3d-cliffs",
        paper_ref: "Sec. 6.4, Fig. 17",
        summary: "High-uplift range with 3D Perlin rock-strength talus modulation (6..54 deg)",
    },
    PresetMetadata {
        name: "summit-cliffs",
        paper_ref: "Sec. 6.4, Fig. 18",
        summary: "Gentle 18 deg lower slopes transitioning to 62 deg alpine summit cliffs above 1100 m",
    },
];

pub fn preset_config(name: &str) -> Option<SimulationJobConfig> {
    let base = SimulationJobConfig {
        min_distance: 380.0,
        ..SimulationJobConfig::default()
    };

    match name {
        "default" => Some(SimulationJobConfig::default()),
        "cordillera" => Some(SimulationJobConfig {
            max_iterations: 300,
            uplift: UpliftSpec {
                kind: UpliftKind::Ridge,
                rate: 5.0e-4,
                ..UpliftSpec::default()
            },
            render: RenderOptionsSpec {
                style: ColorPalette::Alpine,
                ..RenderOptionsSpec::default()
            },
            ..base
        }),
        "disc" => Some(SimulationJobConfig {
            uplift: UpliftSpec {
                kind: UpliftKind::Disc,
                rate: 5.0e-4,
                disc_radius: Some(185.0),
                background_rate_fraction: 0.08,
                ..UpliftSpec::default()
            },
            ..base
        }),
        "smooth" => Some(SimulationJobConfig {
            uplift: UpliftSpec {
                kind: UpliftKind::Smooth,
                rate: 5.0e-4,
                axis: 1,
                ..UpliftSpec::default()
            },
            ..base
        }),
        "piecewise" => Some(SimulationJobConfig {
            uplift: UpliftSpec {
                kind: UpliftKind::Piecewise,
                rate: 5.0e-4,
                axis: 1,
                bands: 5,
                ..UpliftSpec::default()
            },
            ..base
        }),
        "fractal-erosion" => Some(SimulationJobConfig {
            uplift: UpliftSpec {
                kind: UpliftKind::Zero,
                rate: 0.0,
                ..UpliftSpec::default()
            },
            dt: 3.5e4,
            max_iterations: 12,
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
            render: RenderOptionsSpec {
                style: ColorPalette::Alpine,
                ..RenderOptionsSpec::default()
            },
            ..base
        }),
        "canyon" => Some(SimulationJobConfig {
            uplift: UpliftSpec {
                kind: UpliftKind::Zero,
                rate: 0.0,
                ..UpliftSpec::default()
            },
            stream_power_k: 8.0e-7,
            dt: 4.5e4,
            max_iterations: 28,
            pin_boundary_to_zero: false,
            initial_heights: InitialReliefSpec {
                kind: InitialReliefKind::Canyon,
                ..InitialReliefSpec::default()
            },
            thermal: ThermalSpec {
                kind: ThermalKind::Stratified,
                talus_angle_deg: 22.0,
                cliff_angle_deg: 68.0,
                band_height: 150.0,
                cliff_fraction: 0.45,
                ..ThermalSpec::default()
            },
            render: RenderOptionsSpec {
                river_area_cell_multiple: 85.0,
                show_sea_border: false,
                ..RenderOptionsSpec::default()
            },
            ..base
        }),
        "graben" => Some(SimulationJobConfig {
            max_iterations: 175,
            uplift: UpliftSpec {
                kind: UpliftKind::Graben,
                rate: 5.0e-4,
                ..UpliftSpec::default()
            },
            initial_heights: InitialReliefSpec {
                kind: InitialReliefKind::Fractal,
                amplitude: 120.0,
                frequency: 1.0 / 6_000.0,
                octaves: 4,
                persistence: 0.5,
                offset: 0.0,
                image_path: None,
            },
            ..base
        }),
        "noise3d-cliffs" => Some(SimulationJobConfig {
            uplift: UpliftSpec {
                kind: UpliftKind::Constant,
                rate: 7.5e-4,
                ..UpliftSpec::default()
            },
            thermal: ThermalSpec {
                kind: ThermalKind::Noise3d,
                min_angle_deg: 6.0,
                max_angle_deg: 54.0,
                frequency: 1.0 / 3_500.0,
                octaves: 4,
                persistence: 0.75,
                ..ThermalSpec::default()
            },
            ..base
        }),
        "summit-cliffs" => Some(SimulationJobConfig {
            uplift: UpliftSpec {
                kind: UpliftKind::Constant,
                rate: 7.5e-4,
                ..UpliftSpec::default()
            },
            thermal: ThermalSpec {
                kind: ThermalKind::Height,
                low_angle_deg: 18.0,
                high_angle_deg: 62.0,
                threshold_height: 1100.0,
                transition_width: 250.0,
                ..ThermalSpec::default()
            },
            render: RenderOptionsSpec {
                style: ColorPalette::Alpine,
                ..RenderOptionsSpec::default()
            },
            ..base
        }),
        _ => None,
    }
}

/// Curved main cordillera ridge + foothills matching Cordonnier et al. (2016) Figs. 1, 11, 12.
pub fn build_ridge_fault_uplift_map(width: usize, height: usize, max_rate: f64) -> Vec<f64> {
    let mut map = vec![0.0; width * height];
    let denom_x = (width.saturating_sub(1).max(1)) as f64;
    let denom_y = (height.saturating_sub(1).max(1)) as f64;

    for y in 0..height {
        let ny = y as f64 / denom_y;
        for x in 0..width {
            let nx = x as f64 / denom_x;
            let ridge_y = 0.52 + 0.14 * (nx * std::f64::consts::PI * 1.4).sin();
            let d_main = (ny - ridge_y).abs();
            let val = if d_main < 0.18 {
                max_rate
            } else if d_main < 0.34 {
                0.55 * max_rate
            } else {
                0.20 * max_rate
            };
            map[y * width + x] = val;
        }
    }
    map
}

/// Enclosed ring mountain belt surrounding an intermontane graben basin (Paper Fig. 16).
pub fn build_graben_uplift_map(width: usize, height: usize, max_rate: f64) -> Vec<f64> {
    let mut map = vec![0.0; width * height];
    let denom_x = (width.saturating_sub(1).max(1)) as f64;
    let denom_y = (height.saturating_sub(1).max(1)) as f64;

    for y in 0..height {
        let ny = y as f64 / denom_y;
        for x in 0..width {
            let nx = x as f64 / denom_x;
            let dx = nx - 0.5;
            let dy = ny - 0.5;
            let r = (dx * dx + dy * dy).sqrt();
            map[y * width + x] = if (0.20..=0.38).contains(&r) {
                max_rate
            } else if r < 0.20 {
                0.0
            } else {
                0.12 * max_rate
            };
        }
    }
    map
}

/// Gently tilted plateau pre-carved by a meandering trunk river stroke (Paper Fig. 15).
pub fn build_canyon_plateau_heightmap(width: usize, height: usize) -> Vec<f64> {
    let mut map = vec![0.0; width * height];
    let denom_x = (width.saturating_sub(1).max(1)) as f64;
    let denom_y = (height.saturating_sub(1).max(1)) as f64;

    for y in 0..height {
        let ny = y as f64 / denom_y;
        for x in 0..width {
            let nx = x as f64 / denom_x;
            let plateau = 250.0 + 700.0 * (0.65 * ny + 0.35 * (1.0 - nx));
            let river_x = 0.50 + 0.18 * (ny * std::f64::consts::PI * 2.2).sin();
            let dist = (nx - river_x).abs();
            let carve = (-((dist / 0.035).powi(2))).exp();
            let river_bed = 35.0 + 120.0 * ny;
            map[y * width + x] = plateau * (1.0 - carve) + river_bed * carve;
        }
    }
    map
}

pub const GLACIAL_PRESET_CATALOG: [PresetMetadata; 5] = [
    PresetMetadata {
        name: "alpine-valley",
        paper_ref: "2023 Sec. 8.1, Fig. 5",
        summary: "Fluvial V-valley mountain range carved into U-shaped glacial troughs, aretes, and hanging valleys",
    },
    PresetMetadata {
        name: "cirque",
        paper_ref: "2023 Sec. 6.1, Fig. 6",
        summary: "High alpine massif with active lee-slope quarrying carving cirque headwalls and overdeepened tarns",
    },
    PresetMetadata {
        name: "piedmont",
        paper_ref: "2023 Sec. 8.1, Fig. 9",
        summary: "Steep mountain canyon debouching onto a flat foreland plain to form a spreading piedmont glacier lobe",
    },
    PresetMetadata {
        name: "cold-vs-temperate",
        paper_ref: "2023 Sec. 8.2, Fig. 11",
        summary: "Polythermal range with cold frozen high peaks (large C) vs fast-sliding temperate lower valleys",
    },
    PresetMetadata {
        name: "glacial-cycle",
        paper_ref: "2023 Sec. 7 & 8.3, Fig. 12",
        summary: "Glacial-interglacial ELA cycle (1250..2900 m) ending in retreat to expose tarns and U-troughs",
    },
];

pub fn glacial_preset_config(name: &str) -> Option<GlacialJobConfig> {
    let base_sim = GlacialConfig::default();
    match name {
        "alpine-valley" => Some(GlacialJobConfig {
            seed: 2023,
            initial_relief: GlacialInitialReliefSpec {
                kind: GlacialInitialReliefKind::AlpineValleys,
                amplitude: 2_650.0,
                ..GlacialInitialReliefSpec::default()
            },
            simulation: GlacialConfig {
                nx: 192,
                ny: 192,
                dx: 100.0,
                dt: 25.0,
                iterations: 140,
                ela: ElaSchedule::Constant { ela: 1_550.0 },
                sliding: SlidingMode::Uniform { c: 1_600.0 },
                k_abrasion: 7.5e-7,
                k_quarrying: 1.6e-4,
                ..base_sim
            },
            render: GlacialRenderSpec::default(),
        }),
        "cirque" => Some(GlacialJobConfig {
            seed: 2023,
            initial_relief: GlacialInitialReliefSpec {
                kind: GlacialInitialReliefKind::CirqueMassif,
                amplitude: 3_000.0,
                ..GlacialInitialReliefSpec::default()
            },
            simulation: GlacialConfig {
                nx: 160,
                ny: 160,
                dx: 85.0,
                dt: 25.0,
                iterations: 140,
                ela: ElaSchedule::Constant { ela: 1_750.0 },
                sliding: SlidingMode::Uniform { c: 1_800.0 },
                k_abrasion: 5.5e-7,
                k_quarrying: 2.4e-4,
                ..base_sim
            },
            render: GlacialRenderSpec::default(),
        }),
        "piedmont" => Some(GlacialJobConfig {
            seed: 2023,
            initial_relief: GlacialInitialReliefSpec {
                kind: GlacialInitialReliefKind::PiedmontFront,
                amplitude: 2_650.0,
                ..GlacialInitialReliefSpec::default()
            },
            simulation: GlacialConfig {
                nx: 192,
                ny: 192,
                dx: 100.0,
                dt: 25.0,
                iterations: 150,
                ela: ElaSchedule::Constant { ela: 1_550.0 },
                sliding: SlidingMode::Uniform { c: 1_350.0 },
                ..base_sim
            },
            render: GlacialRenderSpec::default(),
        }),
        "cold-vs-temperate" => Some(GlacialJobConfig {
            seed: 2023,
            initial_relief: GlacialInitialReliefSpec {
                kind: GlacialInitialReliefKind::AlpineValleys,
                amplitude: 3_100.0,
                ..GlacialInitialReliefSpec::default()
            },
            simulation: GlacialConfig {
                nx: 192,
                ny: 192,
                dx: 100.0,
                dt: 25.0,
                iterations: 150,
                ela: ElaSchedule::Constant { ela: 1_350.0 },
                sliding: SlidingMode::AltitudeDependent {
                    c_temperate: 1_200.0,
                    c_cold: 2.5e5,
                    cold_altitude: 2_150.0,
                    transition_width: 280.0,
                },
                k_abrasion: 8.0e-7,
                k_quarrying: 1.5e-4,
                ..base_sim
            },
            render: GlacialRenderSpec::default(),
        }),
        "glacial-cycle" => Some(GlacialJobConfig {
            seed: 2023,
            initial_relief: GlacialInitialReliefSpec {
                kind: GlacialInitialReliefKind::AlpineValleys,
                amplitude: 2_650.0,
                ..GlacialInitialReliefSpec::default()
            },
            simulation: GlacialConfig {
                nx: 192,
                ny: 192,
                dx: 100.0,
                dt: 30.0,
                iterations: 200,
                // One full 6,000-yr cycle ending back in warm interglacial retreat so tarns & U-valleys emerge
                ela: ElaSchedule::Cyclic {
                    glacial_ela: 1_450.0,
                    interglacial_ela: 2_900.0,
                    period_years: 6_000.0,
                    glacial_duty_cycle: 0.72,
                },
                sliding: SlidingMode::Uniform { c: 1_500.0 },
                k_abrasion: 8.5e-7,
                k_quarrying: 1.8e-4,
                ..base_sim
            },
            render: GlacialRenderSpec::default(),
        }),
        _ => None,
    }
}

/// Pre-incised dendritic V-valley alpine mountain range synthesized via Cordonnier et al. (2016)
/// coupled tectonic uplift + implicit stream-power fluvial erosion (`TerrainGenerator`), exactly
/// reproducing the pre-glacial warm-climate fluvial initialization described in Cordonnier et al. (2023) Sec. 7 & Fig. 6!
pub fn build_glacial_v_valley_mountain_grid(
    nx: usize,
    ny: usize,
    dx: f64,
    seed: i32,
    peak_height: f64,
) -> Vec<f64> {
    let domain_w = (nx.saturating_sub(1).max(1) as f64) * dx;
    let domain_h = (ny.saturating_sub(1).max(1) as f64) * dx;
    let min_dist = (domain_w.max(domain_h) / 68.0).max(dx * 1.1);

    let uplift_w = 128usize;
    let uplift_h = 128usize;
    let ridge_map = build_ridge_fault_uplift_map(uplift_w, uplift_h, 5.0e-4);
    let uplift = CustomUplift::new(uplift_w, uplift_h, ridge_map);

    let tcfg = TerrainConfig {
        domain_width: domain_w,
        domain_height: domain_h,
        min_distance: min_dist,
        uplift_map_size: (uplift_w, uplift_h),
        stream_power: StreamPowerEquation::new(1.15e-6, 0.5, 1.0),
        dt: 1.8e5,
        max_iterations: 110,
        thermal_mode: ThermalSlopeMode::Uniform {
            max_angle_deg: 36.0,
        },
        ..TerrainConfig::default()
    };

    let out = TerrainGenerator::new(seed).simulate(&tcfg, &uplift);
    let mut dem = rasterize_barycentric(
        &out.points,
        &out.triangles,
        &out.heights,
        domain_w,
        domain_h,
        nx,
        ny,
    );

    let cur_max = dem.iter().copied().fold(0.0_f64, f64::max);
    if cur_max > 1.0e-6 {
        let scale = peak_height / cur_max;
        for z in &mut dem {
            *z = (*z * scale).max(0.0);
        }
    }
    dem
}

/// Steep high-altitude alpine massif with concave upper hollows tailored for cirque & tarn formation.
pub fn build_glacial_cirque_peak_grid(
    nx: usize,
    ny: usize,
    dx: f64,
    seed: i32,
    peak_height: f64,
) -> Vec<f64> {
    let noise = SdNoise::new(seed);
    let mut grid = vec![0.0; nx * ny];
    let denom_x = (nx.saturating_sub(1).max(1)) as f64;
    let denom_y = (ny.saturating_sub(1).max(1)) as f64;

    grid.par_chunks_mut(nx).enumerate().for_each(|(iy, row)| {
        let uy = iy as f64 / denom_y;
        let y_m = iy as f64 * dx;
        for (ix, out) in row.iter_mut().enumerate() {
            let ux = ix as f64 / denom_x;
            let x_m = ix as f64 * dx;

            let dx_c = (ux - 0.5) * 1.85;
            let dy_c = (uy - 0.56) * 1.75;
            let r = (dx_c * dx_c + dy_c * dy_c).sqrt();
            let dome = (1.0 - 0.78 * r).clamp(0.05, 1.0).powf(0.85);

            // Pre-existing radial V-notches around the summit pyramid (classic horn + 3 cirque hollows)
            let theta = dy_c.atan2(dx_c);
            let radial_v = 0.74 + 0.26 * (3.0 * theta).cos().abs();
            let fbm = noise.fbm2d(x_m / 3_600.0, y_m / 3_600.0, 5, 2.0, 0.54);

            *out = (peak_height * dome * radial_v * (0.88 + 0.22 * fbm)).max(0.0);
        }
    });
    grid
}

/// High mountain range cut by a narrow gorge debouching onto a wide flat foreland plain (Paper Fig. 9).
pub fn build_glacial_piedmont_front_grid(
    nx: usize,
    ny: usize,
    dx: f64,
    seed: i32,
    peak_height: f64,
) -> Vec<f64> {
    let noise = SdNoise::new(seed);
    let mut grid = vec![0.0; nx * ny];
    let denom_x = (nx.saturating_sub(1).max(1)) as f64;
    let denom_y = (ny.saturating_sub(1).max(1)) as f64;

    grid.par_chunks_mut(nx).enumerate().for_each(|(iy, row)| {
        let uy = iy as f64 / denom_y;
        let y_m = iy as f64 * dx;
        for (ix, out) in row.iter_mut().enumerate() {
            let ux = ix as f64 / denom_x;
            let x_m = ix as f64 * dx;

            // Southern 42% is a gently sloping foreland plain (120..380 m); northern 58% rises steeply
            let front_t = ((uy - 0.40) / 0.14).clamp(0.0, 1.0);
            let front_smooth = front_t * front_t * (3.0 - 2.0 * front_t);

            let plain_h = 80.0 + 320.0 * uy;
            // Central outlet canyon cutting through the mountain front at ux = 0.5, with smooth
            // sinusoidal walls so glacier ice funnels through the gorge onto the foreland plain
            let gorge_dist = (ux - 0.50).abs();
            let gorge_t = (gorge_dist / 0.16).clamp(0.0, 1.0);
            let gorge_smooth = gorge_t * gorge_t * (3.0 - 2.0 * gorge_t);
            let gorge_carve = 0.34 + 0.66 * gorge_smooth;

            let fbm = noise.fbm2d(x_m / 4_800.0, y_m / 4_800.0, 5, 2.0, 0.52);
            let mountain_h = peak_height
                * (0.48 + 0.52 * ((uy - 0.40).max(0.0) / 0.60))
                * gorge_carve
                * (0.86 + 0.20 * fbm);

            *out = (plain_h * (1.0 - front_smooth) + mountain_h * front_smooth).max(0.0);
        }
    });
    grid
}
