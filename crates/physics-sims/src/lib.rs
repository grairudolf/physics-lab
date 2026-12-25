//! # physics-sims
//!
//! One module per physics topic, all driven through the same [`Sim`] trait so
//! the CLI and the GUI can run any of them interchangeably.

pub mod energy;
pub mod electricity;
pub mod fluids;
pub mod gravitation;
pub mod kinematics;
pub mod machines;
pub mod momentum;
pub mod newton;
pub mod nuclear;
pub mod oscillations;
pub mod registry;
pub mod rotation;
pub mod thermo;
pub mod traits;
pub mod waves;

pub use registry::{all_metas, build, keys};
pub use traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};
