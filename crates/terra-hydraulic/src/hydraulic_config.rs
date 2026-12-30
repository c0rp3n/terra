#[derive(Debug, Clone, Copy)]
pub struct HydraulicConfig {
    pub seed: i32,
    pub max_droplet_lifetime: usize,
    pub initial_speed: f64,
    pub initial_water_volume: f64,
    pub erosion_radius: f64,
    pub sediment_capacity_factor: f64,
    pub min_sediment_capacity: f64,
    pub erode_speed: f64,
    pub deposit_speed: f64,
    pub inertia: f64,
    pub gravity: f64,
    pub evaporate_speed: f64,
}

impl Default for HydraulicConfig {
    fn default() -> Self {
        Self {
            seed: 0,
            max_droplet_lifetime: 1000,
            initial_speed: 1.0,
            initial_water_volume: 1.0,
            erosion_radius: 1.0,
            sediment_capacity_factor: 0.1,
            min_sediment_capacity: 0.0,
            erode_speed: 0.1,
            deposit_speed: 0.1,
            inertia: 0.5,
            gravity: 9.8,
            evaporate_speed: 0.001,
        }
    }
}
