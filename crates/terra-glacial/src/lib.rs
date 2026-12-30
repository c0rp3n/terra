//! Glacial terrain formation and erosion simulator implementing Cordonnier et al. (2023):
//! *"Forming Terrains by Glacial Erosion"*, ACM Transactions on Graphics 42(4).

pub mod adi;
pub mod blatter;
pub mod config;
pub mod erosion;
pub mod hydrology_grid;
pub mod lattice;
pub mod simulator;
pub mod transport;

pub use adi::AdiHillslopeWorkspace;
pub use blatter::{solve_sia, BlatterSolver, VelocitySolveReport};
pub use config::{
    ElaSchedule, GlacialConfig, GlacialOutput, GlacialStepStats, IceFlowModel, SlidingMode,
};
pub use erosion::{apply_fluvial_and_debris_erosion, apply_glacial_erosion, erf_approx};
pub use hydrology_grid::GridDrainage;
pub use lattice::{BasalNodeWeights, GlacierLattice, HexCellWeights};
pub use simulator::GlacialSimulator;
pub use transport::IceTransportWorkspace;
