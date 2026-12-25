//! # physics-sims
//!
//! One module per physics topic, all driven through the same [`Sim`] trait so
//! the CLI and the GUI can run any of them interchangeably.

pub mod traits;

pub use traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};
