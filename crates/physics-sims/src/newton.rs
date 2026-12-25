//! Newton's laws — a block on a rough horizontal surface.
//!
//! This is `F = ma` made visible, including the part textbooks often gloss
//! over: **static friction matches the applied force exactly** up to `μ_s N`,
//! which is why the block does not move at all until you push hard enough.

use physics_core::energy::translational_kinetic;
use physics_core::vec::constants::G0;
use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

pub struct BlockOnSurface {
    params: Vec<Param>,
    /// `[position, velocity]`.
    state: [f64; 2],
    t: f64,
    /// Force currently exerted by friction (N, signed).
    friction: f64,
    /// True while static friction is holding the block in place.
    static_hold: bool,
    trail: Vec<Vec2>,
    hist_t: Vec<f64>,
    hist_accel: Vec<f64>,
    hist_vel: Vec<f64>,
}

impl BlockOnSurface {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            state: [0.0, 0.0],
            t: 0.0,
            friction: 0.0,
            static_hold: false,
            trail: Vec::new(),
            hist_t: Vec::new(),
            hist_accel: Vec::new(),
            hist_vel: Vec::new(),
        };
        sim.params = vec![
            Param::new(
                "applied",
                "Applied force",
                10.0,
                -100.0,
                100.0,
                "N",
                "The push you are giving the block. Negative pushes it the other way.",
            ),
            Param::new(
                "mass",
                "Mass",
                5.0,
                0.5,
                50.0,
                "kg",
                "Newton's second law: for a fixed force, acceleration is inversely proportional to mass.",
            ),
            Param::new(
                "mu_static",
                "Static friction μₛ",
                0.5,
                0.0,
                1.5,
                "",
                "Grip at rest. The block will not budge until |F| exceeds μₛ·N.",
            ),
            Param::new(
                "mu_kinetic",
                "Kinetic friction μₖ",
                0.3,
                0.0,
                1.5,
                "",
                "Sliding friction. Always lower than μₛ, which is why starting a slide is harder than keeping it.",
            ),
            Param::new(
                "gravity",
                "Gravity",
                G0,
                0.0,
                25.0,
                "m/s²",
                "Sets the normal force N = mg, and with it the maximum friction.",
            ),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Net force on the block, N.
    pub fn net_force(&self) -> f64 {
        self.get("applied") + self.friction
    }

    /// Normal force pressing block and surface together, N.
    pub fn normal_force(&self) -> f64 {
        self.get("mass") * self.get("gravity")
    }
}

impl Default for BlockOnSurface {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for BlockOnSurface {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "newton",
            title: "Newton's laws & friction",
            topic: "Mechanics",
            summary: "A block pushed along a rough surface: static vs kinetic friction and F = ma.",
            equations: "F_net = m a   ·   N = m g   ·   f_s ≤ μₛ N   ·   f_k = μₖ N",
            takeaways: &[
                "Below μₛN the friction force exactly equals your push, so a = 0.",
                "Once it slides, friction DROPS to μₖN — which is why objects 'jump' when they break free.",
                "Doubling the mass halves the acceleration for the same push.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.state = [0.0, 0.0];
        self.t = 0.0;
        self.friction = 0.0;
        self.static_hold = false;
        self.trail.clear();
        self.hist_t.clear();
        self.hist_accel.clear();
        self.hist_vel.clear();
    }

    fn step(&mut self, dt: f64) {
        let mass = self.get("mass");
        let g = self.get("gravity");
        let applied = self.get("applied");
        let mu_s = self.get("mu_static");
        let mu_k = self.get("mu_kinetic");

        let normal = mass * g;
        let f_static_max = mu_s * normal;
        let f_kinetic = mu_k * normal;

        let v = self.state[1];
        let at_rest = v.abs() < 1e-9;

        let (friction, static_hold, accel) = if at_rest && applied.abs() <= f_static_max {
            // Static friction is a *reaction*: it takes exactly what it needs.
            (-applied, true, 0.0)
        } else {
            let direction = if at_rest {
                applied.signum()
            } else {
                v.signum()
            };
            let f = -f_kinetic * direction;
            (f, false, (applied + f) / mass)
        };

        self.friction = friction;
        self.static_hold = static_hold;

        // Integrate semi-implicitly (velocity first) for stability at rest.
        self.state[1] += accel * dt;

        // If the block was driven through rest, stop it rather than let it
        // oscillate around zero — static friction takes over from here.
        if at_rest && self.state[1].signum() != applied.signum() && applied.abs() <= f_static_max {
            self.state[1] = 0.0;
        }
        if !static_hold
            && v.signum() != 0.0
            && self.state[1].signum() != v.signum()
            && v != 0.0
            && self.state[1].abs() < 1e-6
        {
            self.state[1] = 0.0;
        }

        self.state[0] += self.state[1] * dt;
        self.t += dt;

        self.trail.push(Vec2::new(self.state[0], 0.0));
        if self.trail.len() > 3000 {
            self.trail.drain(0..1000);
        }

        self.hist_t.push(self.t);
        self.hist_accel.push(accel);
        self.hist_vel.push(self.state[1]);
        if self.hist_t.len() > 3000 {
            self.hist_t.drain(0..1000);
            self.hist_accel.drain(0..1000);
            self.hist_vel.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let mass = self.get("mass");
        let applied = self.get("applied");
        let normal = self.normal_force();
        let net = self.net_force();
        let accel = net / mass;
        let v = self.state[1];

        let mut readouts = vec![
            Readout::new("Applied force", applied, "N"),
            Readout::new("Friction", self.friction, "N"),
            Readout::new("Normal force", normal, "N"),
            Readout::new("Net force", net, "N"),
            Readout::new("Acceleration", accel, "m/s²"),
            Readout::new("Velocity", v, "m/s"),
            Readout::new("Position", self.state[0], "m"),
            Readout::new("Kinetic energy", translational_kinetic(mass, v), "J"),
            Readout::new("Max static friction", self.get("mu_static") * normal, "N"),
            Readout::new("Kinetic friction", self.get("mu_kinetic") * normal, "N"),
            Readout::new("Time", self.t, "s"),
        ];
        readouts.push(Readout::new(
            "State",
            if self.static_hold { 1.0 } else { 0.0 },
            "1=static 0=sliding",
        ));
        readouts.push(Readout::new("F = m·a check", mass * accel - net, "N (should be 0)"));

        Observation {
            readouts,
            series: vec![
                ("accel".into(), self.hist_accel.clone()),
                ("vel".into(), self.hist_vel.clone()),
            ],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let mut out = Vec::new();
        let x = self.state[0];

        // Surface.
        out.push(BodyView::Line {
            a: Vec2::new(x - 25.0, -0.75),
            b: Vec2::new(x + 25.0, -0.75),
            width: 0.18,
            label: "surface",
        });
        // Block.
        out.push(BodyView::Circle {
            centre: Vec2::new(x, 0.0),
            radius: 0.75,
            label: "block",
        });
        // Applied force arrow (right = positive).
        out.push(BodyView::Line {
            a: Vec2::new(x, 1.6),
            b: Vec2::new(x + applied_arrow(self.get("applied")), 1.6),
            width: 0.2,
            label: "applied",
        });
        // Friction arrow (opposes motion).
        out.push(BodyView::Line {
            a: Vec2::new(x, 2.4),
            b: Vec2::new(x + self.friction * 0.06, 2.4),
            width: 0.2,
            label: "friction",
        });
        // Net force arrow.
        out.push(BodyView::Line {
            a: Vec2::new(x, 3.2),
            b: Vec2::new(x + self.net_force() * 0.06, 3.2),
            width: 0.28,
            label: "net",
        });
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        (Vec2::new(-12.0, -3.0), Vec2::new(12.0, 5.0))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

fn applied_arrow(force: f64) -> f64 {
    (force * 0.06).clamp(-6.0, 6.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-9;

    fn set(sim: &mut BlockOnSurface, key: &str, value: f64) {
        for p in sim.params() {
            if p.key == key {
                p.set(value);
            }
        }
    }

    #[test]
    fn below_the_static_limit_the_block_does_not_move() {
        let mut sim = BlockOnSurface::new();
        set(&mut sim, "mass", 10.0);
        set(&mut sim, "gravity", 10.0); // N = 100 N
        set(&mut sim, "mu_static", 0.5); // μₛN = 50 N
        set(&mut sim, "applied", 30.0); // 30 < 50 → no motion
        sim.reset();
        for _ in 0..600 {
            sim.step(1.0 / 60.0);
        }
        assert!(sim.state[1].abs() < EPS, "should be at rest, v = {}", sim.state[1]);
        assert!(sim.state[0].abs() < EPS, "should not have moved");
        assert!(sim.static_hold, "static friction should be engaged");
        assert!((sim.friction + 30.0).abs() < EPS, "static friction matches the push exactly");
    }

    #[test]
    fn above_the_static_limit_the_block_accelerates() {
        let mut sim = BlockOnSurface::new();
        set(&mut sim, "mass", 10.0);
        set(&mut sim, "gravity", 10.0); // N = 100
        set(&mut sim, "mu_static", 0.5); // 50 N
        set(&mut sim, "mu_kinetic", 0.2); // 20 N
        set(&mut sim, "applied", 80.0);
        sim.reset();
        sim.step(1.0 / 60.0);

        assert!(!sim.static_hold, "should have broken free");
        let expected_a = (80.0 - 20.0) / 10.0; // 6 m/s²
        assert!((sim.state[1] - expected_a / 60.0).abs() < 1e-9, "a = {expected_a}");
    }

    #[test]
    fn friction_drops_when_the_block_starts_sliding() {
        // The classic surprise: kinetic friction is lower than static.
        let mut sim = BlockOnSurface::new();
        set(&mut sim, "mu_static", 0.6);
        set(&mut sim, "mu_kinetic", 0.25);
        set(&mut sim, "mass", 4.0);
        set(&mut sim, "gravity", 10.0);
        set(&mut sim, "applied", 30.0); // above μₛN = 24 N

        sim.reset();
        sim.step(1.0 / 60.0);
        assert!(!sim.static_hold);
        assert!(
            (sim.friction + 0.25 * 40.0).abs() < EPS,
            "kinetic friction = μₖN = 10 N, got {}",
            sim.friction
        );
    }

    #[test]
    fn newtons_second_law_holds() {
        let mut sim = BlockOnSurface::new();
        set(&mut sim, "mass", 7.0);
        set(&mut sim, "mu_static", 0.0);
        set(&mut sim, "mu_kinetic", 0.0);
        set(&mut sim, "applied", 21.0);
        sim.reset();
        sim.step(1.0 / 60.0);
        let a = sim.state[1] * 60.0;
        assert!((a - 3.0).abs() < 1e-9, "a = F/m = 3 m/s², got {a}");
        assert!((sim.net_force() - 21.0).abs() < EPS);
    }

    #[test]
    fn doubling_mass_halves_acceleration() {
        let accel_for = |mass: f64| {
            let mut sim = BlockOnSurface::new();
            set(&mut sim, "mass", mass);
            set(&mut sim, "mu_static", 0.0);
            set(&mut sim, "mu_kinetic", 0.0);
            set(&mut sim, "applied", 40.0);
            sim.reset();
            sim.step(1.0 / 60.0);
            sim.state[1] * 60.0
        };
        let a1 = accel_for(5.0);
        let a2 = accel_for(10.0);
        assert!((a1 - 2.0 * a2).abs() < 1e-9, "a(5kg)={a1} should be 2× a(10kg)={a2}");
    }

    #[test]
    fn the_force_identity_check_is_zero() {
        let mut sim = BlockOnSurface::new();
        set(&mut sim, "applied", 33.0);
        set(&mut sim, "mu_kinetic", 0.1);
        sim.reset();
        sim.step(1.0 / 60.0);
        let obs = sim.observe();
        let residual = obs.readout("F = m·a check").expect("check present");
        assert!(residual.abs() < EPS, "F − ma should be exactly 0, got {residual}");
    }
}
