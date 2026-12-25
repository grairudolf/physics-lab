//! The topic registry: the single place that knows every simulation.

use crate::traits::{Sim, SimMeta};

/// Every simulation, in menu order, grouped by topic.
///
/// Adding a topic means implementing [`Sim`] and adding one line here — the
/// CLI and the GUI both pick it up automatically.
pub fn all_metas() -> Vec<SimMeta> {
    vec![
        crate::kinematics::Projectile::new().meta(),
        crate::newton::BlockOnSurface::new().meta(),
        crate::energy::Pendulum::new().meta(),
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
        "pendulum" => Some(Box::new(crate::energy::Pendulum::new())),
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
}
