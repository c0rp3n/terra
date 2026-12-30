use crate::config::{
    ColorPalette, InitialReliefKind, InitialReliefSpec, RenderOptionsSpec, SimulationJobConfig,
    ThermalKind, ThermalSpec, UpliftKind, UpliftSpec,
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
