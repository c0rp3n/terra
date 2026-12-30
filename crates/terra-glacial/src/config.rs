use serde::{Deserialize, Serialize};

/// Ice velocity model used to compute basal sliding `u_s` and depth-averaged transport velocity `u_bar`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum IceFlowModel {
    /// Higher-order 3D Blatter model minimizing Eqn. (7) on the N-layer deformed lattice (Sec. 4 & Appendix A).
    #[default]
    Blatter,
    /// Analytical 2D Shallow Ice Approximation (Glen vertical shear + Weertman basal sliding).
    ShallowIce,
}

/// Equilibrium Line Altitude `E(t)` temporal schedule (Sec. 3.2 & Sec. 8.3).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "mode", rename_all = "snake_case")]
pub enum ElaSchedule {
    /// Static Equilibrium Line Altitude `E` in meters.
    Constant { ela: f64 },
    /// Linearly drifting ELA from `start_ela` at `t = 0` to `end_ela` at `t = total_time`.
    Linear { start_ela: f64, end_ela: f64 },
    /// Asymmetric glacial-interglacial climate cycle (Sec. 8.3, e.g., slow cooling into glaciation
    /// followed by rapid warming into interglacial retreat).
    Cyclic {
        glacial_ela: f64,
        interglacial_ela: f64,
        period_years: f64,
        /// Fraction of each period spent in the cold glacial phase `(0.0..=1.0)`, default `0.75`.
        glacial_duty_cycle: f64,
    },
}

impl Default for ElaSchedule {
    fn default() -> Self {
        Self::Constant { ela: 1_500.0 }
    }
}

impl ElaSchedule {
    /// Evaluate `E(t)` in meters at elapsed simulation time `time_years` (out of `total_years`).
    pub fn evaluate(&self, time_years: f64, total_years: f64) -> f64 {
        match *self {
            Self::Constant { ela } => ela,
            Self::Linear { start_ela, end_ela } => {
                if total_years <= 1e-9 {
                    start_ela
                } else {
                    let u = (time_years / total_years).clamp(0.0, 1.0);
                    start_ela + u * (end_ela - start_ela)
                }
            }
            Self::Cyclic {
                glacial_ela,
                interglacial_ela,
                period_years,
                glacial_duty_cycle,
            } => {
                let period = period_years.max(1.0);
                let duty = glacial_duty_cycle.clamp(0.05, 0.95);
                let phase = (time_years.max(0.0) % period) / period;
                if phase < duty {
                    // Progressive cooling from interglacial toward full glacial maximum
                    let u = phase / duty;
                    let smooth = 0.5 - 0.5 * (std::f64::consts::PI * u).cos();
                    interglacial_ela + smooth * (glacial_ela - interglacial_ela)
                } else {
                    // Rapid deglaciation back to interglacial ELA
                    let u = (phase - duty) / (1.0 - duty);
                    let smooth = 0.5 - 0.5 * (std::f64::consts::PI * u).cos();
                    glacial_ela + smooth * (interglacial_ela - glacial_ela)
                }
            }
        }
    }
}

/// Spatial parameterization of the Weertman basal sliding resistance `C(x, y)` (Table 1 & Sec. 8.2).
/// Smaller `C` corresponds to temperate wet-based fast sliding; huge `C` corresponds to cold-based frozen beds.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "mode", rename_all = "snake_case")]
pub enum SlidingMode {
    /// Spatially uniform Weertman resistance `C` (`Pa m^(-1/2) y^(1/2)` for `sigma = 1.5`).
    Uniform { c: f64 },
    /// Polythermal glacier transition (Sec. 8.2, Fig. 11): temperate sliding below `cold_altitude`
    /// transitioning smoothly over `transition_width` meters to cold frozen bed above `cold_altitude`.
    AltitudeDependent {
        c_temperate: f64,
        c_cold: f64,
        cold_altitude: f64,
        transition_width: f64,
    },
    /// Explicit per-cell `C` map of length `nx * ny`.
    CustomMap { values: Vec<f64> },
}

impl Default for SlidingMode {
    fn default() -> Self {
        Self::Uniform { c: 2_500.0 }
    }
}

impl SlidingMode {
    #[inline]
    pub fn resistance_at(&self, cell_idx: usize, bedrock_z: f64) -> f64 {
        match self {
            Self::Uniform { c } => c.max(1.0),
            Self::AltitudeDependent {
                c_temperate,
                c_cold,
                cold_altitude,
                transition_width,
            } => {
                let w = transition_width.max(1.0);
                let t = ((bedrock_z - (cold_altitude - 0.5 * w)) / w).clamp(0.0, 1.0);
                let smooth = t * t * (3.0 - 2.0 * t);
                let log_c0 = c_temperate.max(1.0).ln();
                let log_c1 = c_cold.max(1.0).ln();
                (log_c0 + smooth * (log_c1 - log_c0)).exp()
            }
            Self::CustomMap { values } => values.get(cell_idx).copied().unwrap_or(2_500.0).max(1.0),
        }
    }
}

/// Complete physical and numerical configuration for Cordonnier et al. (2023) glacial erosion.
/// All defaults correspond directly to Table 1 (Appendix B).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct GlacialConfig {
    /// Grid width in cells (`W`).
    pub nx: usize,
    /// Grid height in cells (`H`).
    pub ny: usize,
    /// Horizontal grid spacing `dx` in meters (Table 1 default: `100.0` m).
    pub dx: f64,
    /// Number of vertical hexahedral ice layers `N` (Sec. 7 default: `5`, yielding `N + 1 = 6` vertex levels).
    pub vertical_layers: usize,
    /// Minimum vertical layer thickness `dz_min` in meters before upper layers collapse (Table 1: `5.0` m).
    pub dz_min: f64,

    /// Outer simulation timestep `dt` in years (Table 1: `10..100` yr, default `25.0` yr).
    pub dt: f64,
    /// Number of simulation steps to execute.
    pub iterations: usize,
    /// CFL safety factor `c` for finest-scale ice transport `delta_t(x) = min(dt, c * dx / ||u_bar||)` (Table 1: `0.1`).
    pub cfl_factor: f64,
    /// Number of Gaussian pyramid decomposition levels `n` in multi-scale ice transport (Sec. 7: `5`).
    pub multiscale_levels: usize,
    /// Multi-scale timestep progression factor `f` across pyramid levels (Table 1: `1.7`).
    pub multiscale_factor: f64,

    /// Mass-balance vertical gradient `beta` in `y^-1` (Table 1: `1.0e-2`).
    pub beta: f64,
    /// Maximum annual snow accumulation `p_max` in `m y^-1` (Table 1: `2.0`).
    pub precip_max: f64,
    /// Equilibrium Line Altitude schedule `E(t)` in meters (Table 1: `5.0e2..2.0e3`).
    pub ela: ElaSchedule,

    /// Ice velocity solver (`Blatter` 3D variational lattice solver vs `ShallowIce` 2D analytical closure).
    pub ice_model: IceFlowModel,
    /// Ice density `rho` in `kg m^-3` (Table 1: `917.0`).
    pub ice_density: f64,
    /// Gravitational acceleration `g` in `m s^-2` (`rho * g = 8986.6 Pa m^-1`, Table 1: `9.8`).
    pub gravity: f64,
    /// Glen viscosity consistency factor `B` in `Pa y^(1/3)` (Table 1: `2.9e5`).
    pub glen_b: f64,
    /// Blatter strain-rate power exponent `p` (`p = 1 + 1/n_Glen = 4/3`, Table 1: `4/3`).
    pub glen_p: f64,
    /// Weertman basal sliding power exponent `sigma` (Table 1: `3/2`).
    pub weertman_sigma: f64,
    /// Weertman basal sliding resistance `C` parameterization (Table 1: `500..inf`).
    pub sliding: SlidingMode,
    /// Maximum L-BFGS iterations per warm-started step for the 3D Blatter solver.
    pub blatter_max_iters: usize,
    /// Relative gradient norm convergence tolerance for the 3D Blatter solver.
    pub blatter_grad_tol: f64,

    /// Ice thickness threshold `h_shield` (meters) above which bedrock is shielded from subaerial
    /// hill-slope, fluvial, and debris-flow erosion (Sec. 6: `3.0` m).
    pub ice_shield_threshold: f64,
    /// Subglacial abrasion coefficient `k_e` in `m^(1-l) y^(l-1)` (Table 1: `1.3e-7..1.1e-6`).
    pub k_abrasion: f64,
    /// Subglacial abrasion velocity exponent `l` (Table 1: `2.02`).
    pub l_abrasion: f64,
    /// Subglacial quarrying / plucking coefficient `k_q` (Table 1: `3.2e-5..2.6e-4`).
    pub k_quarrying: f64,
    /// Subaerial hill-slope thermal diffusivity `k_h` in `m^2 y^-1` (Table 1: `1.0e-2..5.0e-2`).
    pub k_hillslope: f64,
    /// Fluvial stream-power erodibility `k_f` in `m^(2m-1) y^-1` (Table 1: `1.5e-6..5.0e-6`).
    pub k_fluvial: f64,
    /// Fluvial drainage area exponent `m` (Table 1: `0.4`).
    pub m_fluvial: f64,
    /// Fluvial slope exponent `n` (Table 1: `1.0`).
    pub n_fluvial: f64,
    /// Debris-flow erosion coefficient `k_df` in `m^(2q-1) y^-1` (Table 1: `1.0e-4..2.5e-4`).
    pub k_debris: f64,
    /// Debris-flow drainage weighting coefficient `k_da` in `m^(-2q)` (`10 km^(-2q) ≈ 1.6e-4 m^(-2q)` for `q = 0.8`).
    pub k_debris_area: f64,
    /// Debris-flow drainage area exponent `q` (Table 1: `0.8`).
    pub q_debris_area: f64,
    /// Debris-flow excess-slope exponent `q'` (Table 1: `2.0`).
    pub q_prime_debris: f64,
    /// Critical talus slope `s_c = tan(theta_c)` for debris-flow initiation (Table 1: `37 deg` => `tan(37 deg) ≈ 0.75355`).
    pub critical_slope: f64,

    /// Optional uniform tectonic uplift rate in `m y^-1` (applied across interior cells when `> 0`).
    pub uplift_rate: f64,
    /// Optional initial ice thickness field (`nx * ny`) if starting from an already-glaciated state.
    pub initial_ice_thickness: Option<Vec<f64>>,
}

impl Default for GlacialConfig {
    fn default() -> Self {
        Self {
            nx: 256,
            ny: 256,
            dx: 100.0,
            vertical_layers: 5,
            dz_min: 5.0,
            dt: 25.0,
            iterations: 200,
            cfl_factor: 0.1,
            multiscale_levels: 5,
            multiscale_factor: 1.7,
            beta: 1.0e-2,
            precip_max: 2.0,
            ela: ElaSchedule::default(),
            ice_model: IceFlowModel::Blatter,
            ice_density: 917.0,
            gravity: 9.8,
            glen_b: 2.9e5,
            glen_p: 4.0 / 3.0,
            weertman_sigma: 1.5,
            sliding: SlidingMode::default(),
            blatter_max_iters: 24,
            blatter_grad_tol: 1.0e-3,
            ice_shield_threshold: 3.0,
            k_abrasion: 5.0e-7,
            l_abrasion: 2.02,
            k_quarrying: 1.2e-4,
            k_hillslope: 2.5e-2,
            k_fluvial: 3.0e-6,
            m_fluvial: 0.4,
            n_fluvial: 1.0,
            k_debris: 1.8e-4,
            k_debris_area: 1.6e-4,
            q_debris_area: 0.8,
            q_prime_debris: 2.0,
            critical_slope: 37.0_f64.to_radians().tan(),
            uplift_rate: 0.0,
            initial_ice_thickness: None,
        }
    }
}

impl GlacialConfig {
    #[inline]
    pub fn domain_width(&self) -> f64 {
        (self.nx.saturating_sub(1).max(1) as f64) * self.dx
    }

    #[inline]
    pub fn domain_height(&self) -> f64 {
        (self.ny.saturating_sub(1).max(1) as f64) * self.dx
    }
}

/// Per-iteration glaciological and erosion diagnostics.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct GlacialStepStats {
    /// 1-based step index.
    pub iteration: usize,
    /// Elapsed simulated time in years at the end of this step.
    pub time_years: f64,
    /// Equilibrium Line Altitude `E(t)` active during this step (meters).
    pub ela: f64,
    /// Peak ice thickness `max(h)` across the grid (meters).
    pub max_ice_thickness: f64,
    /// Mean ice thickness across the entire domain (meters).
    pub mean_ice_thickness: f64,
    /// Total glaciated surface area where `h > 1.0 m` (`km^2`).
    pub glaciated_area_km2: f64,
    /// Peak depth-averaged ice speed `max ||u_bar||` (`m y^-1`).
    pub max_depth_avg_speed: f64,
    /// Peak basal sliding speed `max ||u_s||` (`m y^-1`).
    pub max_basal_speed: f64,
    /// Maximum bedrock elevation change `max |z(t+dt) - z(t)|` on this step (meters).
    pub max_dz: f64,
    /// Mean absolute bedrock elevation change on this step (meters).
    pub mean_dz: f64,
    /// Final Blatter energy functional value `E(u)` (`J y^-1`, `0.0` when `ShallowIce` is used).
    pub blatter_energy: f64,
    /// Number of L-BFGS iterations executed by the Blatter solver on this step.
    pub blatter_iters: usize,
}

/// Complete regular-grid output produced by `GlacialSimulator`.
#[derive(Debug, Clone)]
pub struct GlacialOutput {
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub initial_bedrock: Vec<f64>,
    pub bedrock: Vec<f64>,
    pub ice_thickness: Vec<f64>,
    pub basal_velocity: Vec<[f64; 2]>,
    pub depth_avg_velocity: Vec<[f64; 2]>,
    pub drainage_area: Vec<f64>,
    pub history: Vec<GlacialStepStats>,
}

impl GlacialOutput {
    #[inline]
    pub fn domain_width(&self) -> f64 {
        (self.nx.saturating_sub(1).max(1) as f64) * self.dx
    }

    #[inline]
    pub fn domain_height(&self) -> f64 {
        (self.ny.saturating_sub(1).max(1) as f64) * self.dx
    }

    pub fn min_bedrock(&self) -> f64 {
        self.bedrock.iter().copied().fold(f64::INFINITY, f64::min)
    }

    pub fn max_bedrock(&self) -> f64 {
        self.bedrock
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max)
    }

    pub fn max_surface_elevation(&self) -> f64 {
        self.bedrock
            .iter()
            .zip(self.ice_thickness.iter())
            .map(|(&z, &h)| z + h)
            .fold(f64::NEG_INFINITY, f64::max)
    }

    pub fn max_ice_thickness(&self) -> f64 {
        self.ice_thickness
            .iter()
            .copied()
            .fold(0.0f64, f64::max)
    }

    /// Compute ice surface elevation `s = z + h` for every grid cell.
    pub fn surface_elevation(&self) -> Vec<f64> {
        self.bedrock
            .iter()
            .zip(self.ice_thickness.iter())
            .map(|(&z, &h)| z + h)
            .collect()
    }
}
