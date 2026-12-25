//! The topic registry: the single place that knows every simulation.
//!
//! Adding a topic means implementing [`Sim`] and adding two lines here — the
//! CLI and the GUI both pick it up automatically, which is the whole reason
//! the [`Sim`] trait exists.

use crate::traits::{Sim, SimMeta};

/// Every simulation, in menu order.
pub fn all_metas() -> Vec<SimMeta> {
    vec![
        crate::kinematics::Projectile::new().meta(),
        crate::newton::BlockOnSurface::new().meta(),
        crate::momentum::Collisions::new().meta(),
        crate::rotation::AngularMomentum::new().meta(),
        crate::machines::InclinedPlaneSim::new().meta(),
        crate::machines::LeverSim::new().meta(),
        crate::machines::PulleySim::new().meta(),
        crate::machines::GearSim::new().meta(),
        crate::energy::Pendulum::new().meta(),
        crate::oscillations::Resonance::new().meta(),
        crate::gravitation::Orbit::new().meta(),
        crate::fluids::BuoyancySim::new().meta(),
        crate::fluids::BernoulliSim::new().meta(),
        crate::waves::Interference::new().meta(),
        crate::thermo::CarnotEngine::new().meta(),
        crate::thermo::KineticGas::new().meta(),
        crate::electricity::DcCircuit::new().meta(),
        crate::electricity::MagneticDeflection::new().meta(),
        crate::nuclear::RadioactiveDecay::new().meta(),
        crate::nuclear::ChainReaction::new().meta(),
        crate::nuclear::MassDefect::new().meta(),
    ]
}

/// Command-line keys, in the same order as [`all_metas`].
pub fn keys() -> Vec<&'static str> {
    all_metas().iter().map(|m| m.key).collect()
}

/// Construct a fresh simulation by its key.
///
/// Returns `None` for an unknown key, which the CLI turns into a helpful
/// "did you mean…" message.
pub fn build(key: &str) -> Option<Box<dyn Sim>> {
    match key {
        "projectile" => Some(Box::new(crate::kinematics::Projectile::new())),
        "newton" => Some(Box::new(crate::newton::BlockOnSurface::new())),
        "collisions" => Some(Box::new(crate::momentum::Collisions::new())),
        "rotation" => Some(Box::new(crate::rotation::AngularMomentum::new())),
        "inclined-plane" => Some(Box::new(crate::machines::InclinedPlaneSim::new())),
        "lever" => Some(Box::new(crate::machines::LeverSim::new())),
        "pulley" => Some(Box::new(crate::machines::PulleySim::new())),
        "gear" => Some(Box::new(crate::machines::GearSim::new())),
        "pendulum" => Some(Box::new(crate::energy::Pendulum::new())),
        "resonance" => Some(Box::new(crate::oscillations::Resonance::new())),
        "orbit" => Some(Box::new(crate::gravitation::Orbit::new())),
        "buoyancy" => Some(Box::new(crate::fluids::BuoyancySim::new())),
        "bernoulli" => Some(Box::new(crate::fluids::BernoulliSim::new())),
        "interference" => Some(Box::new(crate::waves::Interference::new())),
        "carnot" => Some(Box::new(crate::thermo::CarnotEngine::new())),
        "kinetic-gas" => Some(Box::new(crate::thermo::KineticGas::new())),
        "circuit" => Some(Box::new(crate::electricity::DcCircuit::new())),
        "magnetic-deflection" => Some(Box::new(crate::electricity::MagneticDeflection::new())),
        "decay" => Some(Box::new(crate::nuclear::RadioactiveDecay::new())),
        "fission" => Some(Box::new(crate::nuclear::ChainReaction::new())),
        "mass-defect" => Some(Box::new(crate::nuclear::MassDefect::new())),
        _ => None,
    }
}

/// The topics (curriculum groups) present in the registry, in first-seen order.
pub fn topics() -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for m in all_metas() {
        if !out.iter().any(|t| t == &m.topic) {
            out.push(m.topic.to_string());
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_registered_sim_builds_and_has_a_unique_key() {
        let metas = all_metas();
        assert!(!metas.is_empty(), "registry must not be empty");
        let mut seen = std::collections::HashSet::new();
        for m in &metas {
            assert!(seen.insert(m.key), "duplicate key {}", m.key);
            assert!(!m.title.is_empty());
            assert!(!m.topic.is_empty());
            assert!(!m.summary.is_empty());
            assert!(!m.equations.is_empty());
            assert!(!m.takeaways.is_empty(), "{} needs takeaways", m.key);
        }
    }

    #[test]
    fn build_responds_to_every_registered_key() {
        for key in keys() {
            let mut sim = build(key).unwrap_or_else(|| panic!("cannot build {key}"));
            sim.reset();
            sim.step(1.0 / 60.0);
            let obs = sim.observe();
            assert!(
                !obs.readouts.is_empty(),
                "{key} produced no readouts — students would see an empty table"
            );
        }
    }

    #[test]
    fn unknown_key_returns_none() {
        assert!(build("not-a-sim").is_none());
    }

    #[test]
    fn every_sim_survives_a_hundred_steps_without_going_nan() {
        for key in keys() {
            let mut sim = build(key).expect("registered key must build");
            sim.reset();
            for _ in 0..100 {
                sim.step(1.0 / 60.0);
            }
            let obs = sim.observe();
            for r in &obs.readouts {
                assert!(
                    r.value.is_finite(),
                    "{key} readout '{}' went non-finite: {}",
                    r.label,
                    r.value
                );
            }
        }
    }

    #[test]
    fn every_sim_reports_a_world_bounds_it_can_be_drawn_in() {
        for key in keys() {
            let mut sim = build(key).expect("registered key must build");
            sim.reset();
            let (min, max) = sim.bounds();
            assert!(min.is_finite() && max.is_finite(), "{key} bounds not finite");
            assert!(
                max.x > min.x && max.y > min.y,
                "{key} bounds are inverted: {min:?} {max:?}"
            );
        }
    }

    #[test]
    fn topics_are_grouped_sensibly() {
        let t = topics();
        assert!(t.contains(&"Mechanics".to_string()), "mechanics must be present: {t:?}");
        assert!(t.len() >= 1, "expected at least one topic group");
    }
}
