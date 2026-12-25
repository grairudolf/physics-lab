//! Momentum — head-on collisions and what happens to the energy.
//!
//! Momentum is conserved in *every* collision. Kinetic energy is only
//! conserved when the coefficient of restitution is 1. Watching those two
//! numbers behave differently is the whole point of this topic.

use physics_core::collision::{circle_circle, Contact};
use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

const RADIUS: f64 = 0.8;

#[derive(Clone, Copy, Default)]
struct Snapshot {
    v1: f64,
    v2: f64,
    p: f64,
    ke: f64,
}

pub struct Collisions {
    params: Vec<Param>,
    /// `[x1, x2, v1, v2]`.
    state: [f64; 4],
    t: f64,
    before: Snapshot,
    after: Snapshot,
    collisions: usize,
    contact: Option<Contact>,
}

impl Collisions {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            state: [-8.0, 8.0, 6.0, -4.0],
            t: 0.0,
            before: Snapshot::default(),
            after: Snapshot::default(),
            collisions: 0,
            contact: None,
        };
        sim.params = vec![
            Param::new(
                "mass1",
                "Mass 1",
                2.0,
                0.2,
                20.0,
                "kg",
                "Heavier bodies carry more momentum for the same speed.",
            ),
            Param::new(
                "mass2",
                "Mass 2",
                4.0,
                0.2,
                20.0,
                "kg",
                "A light body hitting a heavy one bounces back; a heavy one ploughs through.",
            ),
            Param::new(
                "speed1",
                "Speed 1",
                6.0,
                -20.0,
                20.0,
                "m/s",
                "Positive moves right. Momentum is mass × velocity, so sign matters.",
            ),
            Param::new(
                "speed2",
                "Speed 2",
                -4.0,
                -20.0,
                20.0,
                "m/s",
                "Head-on means opposite signs — that is where the interesting exchange happens.",
            ),
            Param::new(
                "restitution",
                "Restitution e",
                0.7,
                0.0,
                1.0,
                "",
                "0 = perfectly inelastic (they stick), 1 = perfectly elastic (all KE survives).",
            ),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    fn snapshot(&self) -> Snapshot {
        let m1 = self.get("mass1");
        let m2 = self.get("mass2");
        Snapshot {
            v1: self.state[2],
            v2: self.state[3],
            p: m1 * self.state[2] + m2 * self.state[3],
            ke: 0.5 * m1 * self.state[2] * self.state[2] + 0.5 * m2 * self.state[3] * self.state[3],
        }
    }
}

impl Default for Collisions {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for Collisions {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "collisions",
            title: "Momentum & collisions",
            topic: "Mechanics",
            summary: "Two bodies collide head-on; momentum survives, kinetic energy may not.",
            equations: "p = m v   ·   m₁v₁ + m₂v₂ = const   ·   e = |v₁′ − v₂′| / |v₁ − v₂|",
            takeaways: &[
                "Total momentum is identical before and after — always, for every e.",
                "Kinetic energy only survives when e = 1; at e = 0 the loss is maximal.",
                "An equal-mass elastic collision simply SWAPS the two velocities.",
                "Energy loss = what becomes heat, sound and deformation.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.state = [-8.0, 8.0, self.get("speed1"), self.get("speed2")];
        self.t = 0.0;
        self.collisions = 0;
        self.contact = None;
        self.before = Snapshot {
            v1: self.state[2],
            v2: self.state[3],
            p: self.get("mass1") * self.state[2] + self.get("mass2") * self.state[3],
            ke: 0.5 * self.get("mass1") * self.state[2].powi(2)
                + 0.5 * self.get("mass2") * self.state[3].powi(2),
        };
        self.after = self.before;
    }

    fn step(&mut self, dt: f64) {
        let m1 = self.get("mass1");
        let m2 = self.get("mass2");
        let e = self.get("restitution");

        // Advance.
        self.state[0] += self.state[2] * dt;
        self.state[1] += self.state[3] * dt;
        self.t += dt;

        let pos1 = Vec2::new(self.state[0], 0.0);
        let pos2 = Vec2::new(self.state[1], 0.0);

        if let Some(mut contact) = circle_circle(pos1, RADIUS, pos2, RADIUS, e, 0.0) {
            contact.friction = 0.0;
            if self.collisions == 0 {
                self.before = self.snapshot();
            }

            // Build throwaway bodies so we can reuse the engine's solver.
            let mut a = physics_core::RigidBody::disc(pos1, RADIUS, m1);
            let mut b = physics_core::RigidBody::disc(pos2, RADIUS, m2);
            a.restitution = e;
            b.restitution = e;
            a.velocity = Vec2::new(self.state[2], 0.0);
            b.velocity = Vec2::new(self.state[3], 0.0);

            contact.resolve(&mut a, &mut b);

            self.state[2] = a.velocity.x;
            self.state[3] = b.velocity.x;
            self.collisions += 1;
            self.after = self.snapshot();
            self.contact = Some(contact);

            // Nudge apart so they do not re-trigger next frame.
            let overlap = RADIUS * 2.0 - (self.state[1] - self.state[0]).abs();
            if overlap > 0.0 {
                self.state[0] -= overlap * 0.5;
                self.state[1] += overlap * 0.5;
            }
        }

        // Recycle once both bodies have left the stage.
        if self.state[0].abs() > 25.0 && self.state[1].abs() > 25.0 {
            self.reset();
        }
    }

    fn observe(&self) -> Observation {
        let m1 = self.get("mass1");
        let m2 = self.get("mass2");
        let now = self.snapshot();

        let p_before = m1 * self.before.v1 + m2 * self.before.v2;
        let p_after = m1 * self.after.v1 + m2 * self.after.v2;
        let ke_before = self.before.ke;
        let ke_after = self.after.ke;
        let lost = (ke_before - ke_after).max(0.0);

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Collisions", self.collisions as f64, "count"),
            Readout::new("Momentum (now)", now.p, "kg·m/s"),
            Readout::new("Momentum before", p_before, "kg·m/s"),
            Readout::new("Momentum after", p_after, "kg·m/s"),
            Readout::new("Momentum change", p_after - p_before, "kg·m/s (must be 0)"),
            Readout::new("KE before", ke_before, "J"),
            Readout::new("KE after", ke_after, "J"),
            Readout::new("KE lost", lost, "J"),
            Readout::new(
                "KE lost",
                if ke_before > 0.0 { lost / ke_before * 100.0 } else { 0.0 },
                "%",
            ),
            Readout::new("Velocity 1", self.state[2], "m/s"),
            Readout::new("Velocity 2", self.state[3], "m/s"),
            Readout::new(
                "Predicted common velocity (e=0)",
                (m1 * self.before.v1 + m2 * self.before.v2) / (m1 + m2),
                "m/s",
            ),
        ];

        Observation {
            readouts,
            series: vec![("momentum".into(), vec![now.p])],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let mut out = vec![
            BodyView::Circle {
                centre: Vec2::new(self.state[0], 0.0),
                radius: RADIUS,
                label: "mass 1",
            },
            BodyView::Circle {
                centre: Vec2::new(self.state[1], 0.0),
                radius: RADIUS * (self.get("mass2") / self.get("mass1")).cbrt().clamp(0.6, 2.0),
                label: "mass 2",
            },
            // Velocity arrows.
            BodyView::Line {
                a: Vec2::new(self.state[0], 2.0),
                b: Vec2::new(self.state[0] + self.state[2] * 0.3, 2.0),
                width: 0.18,
                label: "v1",
            },
            BodyView::Line {
                a: Vec2::new(self.state[1], 2.8),
                b: Vec2::new(self.state[1] + self.state[3] * 0.3, 2.8),
                width: 0.18,
                label: "v2",
            },
        ];
        if let Some(c) = &self.contact {
            out.push(BodyView::Point {
                position: c.point,
                label: "contact",
            });
        }
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        (Vec2::new(-14.0, -4.0), Vec2::new(14.0, 5.0))
    }

    fn time(&self) -> f64 {
        self.t
    }

    fn default_speed(&self) -> f64 {
        1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use physics_core::vec::constants::G0 as _G0;

    const EPS: f64 = 1e-9;

    fn set(sim: &mut Collisions, key: &str, value: f64) {
        for p in sim.params() {
            if p.key == key {
                p.set(value);
            }
        }
    }

    /// Run until the bodies have collided once and separated.
    fn collide(sim: &mut Collisions) {
        for _ in 0..4000 {
            sim.step(1.0 / 240.0);
            if sim.collisions >= 1 && sim.state[1] - sim.state[0] > RADIUS * 2.0 + 0.05 {
                break;
            }
        }
        assert!(sim.collisions >= 1, "bodies never collided");
    }

    #[test]
    fn momentum_is_conserved_for_every_restitution() {
        for e in [0.0, 0.3, 0.7, 1.0] {
            let mut sim = Collisions::new();
            set(&mut sim, "restitution", e);
            sim.reset();
            collide(&mut sim);

            let m1 = sim.get("mass1");
            let m2 = sim.get("mass2");
            let before = m1 * sim.before.v1 + m2 * sim.before.v2;
            let after = m1 * sim.after.v1 + m2 * sim.after.v2;
            assert!(
                (before - after).abs() < 1e-9,
                "e = {e}: momentum {before} → {after}"
            );
        }
    }

    #[test]
    fn perfectly_elastic_collision_keeps_all_the_kinetic_energy() {
        let mut sim = Collisions::new();
        set(&mut sim, "restitution", 1.0);
        sim.reset();
        collide(&mut sim);

        let ke_b = sim.before.ke;
        let ke_a = sim.after.ke;
        assert!((ke_b - ke_a).abs() / ke_b < 1e-9, "KE {ke_b} → {ke_a}");
    }

    #[test]
    fn perfectly_inelastic_collision_loses_the_maximum_energy() {
        let mut sim = Collisions::new();
        set(&mut sim, "restitution", 0.0);
        sim.reset();
        collide(&mut sim);

        let frac_lost = (sim.before.ke - sim.after.ke) / sim.before.ke;
        // For a perfectly inelastic collision the analytical loss fraction is
        //   ΔKE/KE₀ = m₁m₂(v₁−v₂)² / (2(m₁+m₂)·KE₀)
        // — computed from the sim's own parameters so the test stays honest if
        // the defaults ever change.
        let m1 = sim.get("mass1");
        let m2 = sim.get("mass2");
        let v1 = sim.before.v1;
        let v2 = sim.before.v2;
        let dv = v1 - v2;
        let ke0 = sim.before.ke;
        let expected = (m1 * m2 * dv * dv) / (2.0 * (m1 + m2) * ke0);
        assert!(
            (frac_lost - expected).abs() < 1e-6,
            "lost {frac_lost}, expected {expected}"
        );
        assert!(frac_lost > 0.4, "should be a substantial loss, got {frac_lost}");
    }

    #[test]
    fn equal_mass_elastic_collision_swaps_velocities() {
        let mut sim = Collisions::new();
        set(&mut sim, "mass1", 3.0);
        set(&mut sim, "mass2", 3.0);
        set(&mut sim, "speed1", 5.0);
        set(&mut sim, "speed2", -5.0);
        set(&mut sim, "restitution", 1.0);
        sim.reset();
        collide(&mut sim);

        assert!((sim.after.v1 - (-5.0)).abs() < 1e-6, "v1 = {}", sim.after.v1);
        assert!((sim.after.v2 - 5.0).abs() < 1e-6, "v2 = {}", sim.after.v2);
    }

    #[test]
    fn light_body_bounces_back_off_a_heavy_one() {
        let mut sim = Collisions::new();
        set(&mut sim, "mass1", 1.0);
        set(&mut sim, "mass2", 20.0);
        set(&mut sim, "speed1", 10.0);
        set(&mut sim, "speed2", 0.0);
        set(&mut sim, "restitution", 1.0);
        sim.reset();
        collide(&mut sim);

        assert!(
            sim.after.v1 < 0.0,
            "the light body should rebound, v1 = {}",
            sim.after.v1
        );
        // The heavy body barely moves.
        assert!(sim.after.v2 < 2.0, "heavy body should creep, v2 = {}", sim.after.v2);
    }

    #[test]
    fn momentum_readout_reports_zero_change() {
        let mut sim = Collisions::new();
        set(&mut sim, "restitution", 0.5);
        sim.reset();
        collide(&mut sim);
        let obs = sim.observe();
        let change = obs.readout("Momentum change").expect("readout present");
        assert!(change.abs() < 1e-9, "Δp must be 0, got {change}");
    }

    #[test]
    fn bodies_do_not_pass_through_each_other() {
        let mut sim = Collisions::new();
        sim.reset();
        for _ in 0..2000 {
            sim.step(1.0 / 240.0);
            let gap = sim.state[1] - sim.state[0];
            assert!(
                gap > RADIUS * 1.999,
                "bodies overlapped too deeply: gap {gap}"
            );
        }
    }

    #[test]
    fn gravity_constant_is_the_expected_si_value() {
        assert!((_G0 - 9.80665).abs() < EPS);
    }
}
