//! # physics-sims
//!
//! One module per physics topic, all driven through the same [`Sim`] trait so
//! the CLI and the GUI can run any of them interchangeably.

pub mod energy;
pub mod kinematics;
pub mod machines;
pub mod momentum;
pub mod newton;
pub mod registry;
pub mod rotation;
pub mod traits;

pub use registry::{all_metas, build, keys};
pub use traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};
