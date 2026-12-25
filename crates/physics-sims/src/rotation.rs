//! Rotation — conservation of angular momentum, the figure-skater effect.
//!
//! `L = I ω` is conserved when no external torque acts. Pull your arms in and
//! `I` falls, so `ω` must rise — and because `KE = L²/(2I)`, the kinetic energy
//! rises *with* it. That extra energy comes from the work your arms did pulling
//! the masses inward, which is why it is not free.

use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

pub struct AngularMomentum {
    params: Vec<Param>,
    /// Angular momentum L, kg·m²/s.
    l: f64,
    t: f64,
    l0: f64,
    ke0: f64,
    hist_t: Vec<f64>,
    hist_omega: Vec<f64>,
    hist_inertia: Vec<f64>,
}

impl AngularMomentum {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            l: 0.0,
            t: 0.0,
            l0: 0.0,
            ke0: 0.0,
            hist_t: Vec::new(),
            hist_omega: Vec::new(),
            hist_inertia: Vec::new(),
        };
        sim.params = vec![
            Param::new(
                "arm_mass",
                "Arm mass (each)",
                4.0,
                0.0,
                20.0,
                "kg",
                "The two handheld masses. Heavier arms mean a bigger moment of inertia.",
            ),
            Param::new(
                "arm_radius",
                "Arm reach",
                1.0,
                0.2,
                1.5,
                "m",
                "How far the masses sit from the axis. I grows with r², so reach dominates.",
            ),
            Param::new(
                "omega0",
                "Initial spin",
                3.0,
                0.5,
                20.0,
                "rad/s",
                "How fast the skater is turning before pulling the arms in.",
            ),
            Param::new(
                "body_inertia",
                "Body inertia",
                1.5,
                0.0,
                10.0,
                "kg·m²",
                "The skater's own torso. Sets the floor: I can never fall below this.",
            ),
            Param::new(
                "sweep_speed",
                "Arm sweep rate",
                0.35,
                0.0,
                2.0,
                "Hz",
                "0 = hold the arms still (then the slider sets the reach directly).",
            ),
            Param::new(
                "damping",
                "Damping",
                0.0,
                0.0,
                1.0,
                "1/s",
                "Ice friction and air drag — an external torque, so L is no longer conserved.",
            ),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Effective arm reach right now, metres.
    ///
    /// Derived from the parameters rather than cached, so changing the
    /// `arm_radius` slider takes effect immediately — even before the next
    /// `step()`. That matters for an interactive slider-driven UI.
    pub fn radius(&self) -> f64 {
        let sweep = self.get("sweep_speed");
        let reach = self.get("arm_radius");
        if sweep > 0.0 {
            let phase = (std::f64::consts::TAU * sweep * self.t).cos();
            reach * (0.575 + 0.425 * phase)
        } else {
            reach
        }
    }

    /// Moment of inertia: torso plus two point masses at the current radius.
    pub fn inertia(&self) -> f64 {
        let r = self.radius();
        self.get("body_inertia") + 2.0 * self.get("arm_mass") * r * r
    }

    /// Angular velocity implied by the current L and I.
    pub fn omega(&self) -> f64 {
        let i = self.inertia();
        if i > 0.0 {
            self.l / i
        } else {
            0.0
        }
    }

    /// Rotational kinetic energy `L² / (2I)`.
    pub fn kinetic_energy(&self) -> f64 {
        let i = self.inertia();
        if i > 0.0 {
            self.l * self.l / (2.0 * i)
        } else {
            0.0
        }
    }
}

impl Default for AngularMomentum {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for AngularMomentum {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "rotation",
            title: "Angular momentum",
            topic: "Mechanics",
            summary: "A spinning platform with pull-in masses: I falls, ω rises, L stays put.",
            equations: "L = I ω = const   ·   I = I_body + 2 m r²   ·   KE = L²/(2I)   ·   τ = I α",
            takeaways: &[
                "Pulling the masses inward speeds the spin up — and slows it when you push them out.",
                "Angular momentum stays constant; kinetic energy does not (your arms supply the difference).",
                "I depends on r², so reach matters far more than mass.",
                "Add damping and L leaks away: an external torque is exactly what breaks conservation.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.t = 0.0;
        let i0 = self.inertia();
        self.l = i0 * self.get("omega0");
        self.l0 = self.l;
        self.ke0 = self.kinetic_energy();
        self.hist_t.clear();
        self.hist_omega.clear();
        self.hist_inertia.clear();
    }

    fn step(&mut self, dt: f64) {
        // Damping is an external torque: L decays.
        let damping = self.get("damping");
        if damping > 0.0 {
            self.l *= (-damping * dt).exp();
        }

        self.t += dt;

        self.hist_t.push(self.t);
        self.hist_omega.push(self.omega());
        self.hist_inertia.push(self.inertia());
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_omega.drain(0..1000);
            self.hist_inertia.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let i = self.inertia();
        let omega = self.omega();
        let ke = self.kinetic_energy();

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Arm radius", self.radius(), "m"),
            Readout::new("Moment of inertia I", i, "kg·m²"),
            Readout::new("Angular velocity ω", omega, "rad/s"),
            Readout::new("Angular momentum L", self.l, "kg·m²/s"),
            Readout::new("L (initial)", self.l0, "kg·m²/s"),
            Readout::new("L drift", if self.l0.abs() > 0.0 { (self.l - self.l0).abs() / self.l0.abs() * 100.0 } else { 0.0 }, "%"),
            Readout::new("Rotational KE", ke, "J"),
            Readout::new("KE (initial)", self.ke0, "J"),
            Readout::new("KE gain", if self.ke0 > 0.0 { ke / self.ke0 } else { 0.0 }, "×"),
            Readout::new("Spin period", if omega.abs() > 1e-9 { std::f64::consts::TAU / omega.abs() } else { 0.0 }, "s"),
        ];

        Observation {
            readouts,
            series: vec![
                ("omega".into(), self.hist_omega.clone()),
                ("inertia".into(), self.hist_inertia.clone()),
            ],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let r = self.radius();
        let angle = self.omega() * self.t;
        let arm1 = Vec2::from_polar(r, angle);
        let arm2 = Vec2::from_polar(r, angle + std::f64::consts::PI);

        vec![
            // Platform.
            BodyView::Circle {
                centre: Vec2::ZERO,
                radius: r.max(0.4) + 0.25,
                label: "platform",
            },
            // Axis.
            BodyView::Point {
                position: Vec2::ZERO,
                label: "axis",
            },
            // Arms.
            BodyView::Line {
                a: Vec2::ZERO,
                b: arm1,
                width: 0.1,
                label: "arm 1",
            },
            BodyView::Line {
                a: Vec2::ZERO,
                b: arm2,
                width: 0.1,
                label: "arm 2",
            },
            // Masses, sized by mass.
            BodyView::Circle {
                centre: arm1,
                radius: (self.get("arm_mass") * 0.05).cbrt().max(0.2),
                label: "mass 1",
            },
            BodyView::Circle {
                centre: arm2,
                radius: (self.get("arm_mass") * 0.05).cbrt().max(0.2),
                label: "mass 2",
            },
            // Spin direction indicator.
            BodyView::Line {
                a: Vec2::from_polar(r.max(0.4) + 0.55, angle),
                b: Vec2::from_polar(r.max(0.4) + 0.55, angle + 0.6),
                width: 0.14,
                label: "spin",
            },
        ]
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let extent = self.get("arm_radius") + 1.4;
        (Vec2::new(-extent, -extent), Vec2::new(extent, extent))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use physics_core::vec::constants::G0;

    const EPS: f64 = 1e-9;

    fn set(sim: &mut AngularMomentum, key: &str, value: f64) {
        for p in sim.params() {
            if p.key == key {
                p.set(value);
            }
        }
    }

    #[test]
    fn pulling_the_masses_in_speeds_the_spin_up() {
        let mut sim = AngularMomentum::new();
        set(&mut sim, "sweep_speed", 0.0); // hold the reach fixed
        set(&mut sim, "arm_radius", 1.2);
        sim.reset();
        let omega_out = sim.omega();

        set(&mut sim, "arm_radius", 0.3);
        let omega_in = sim.omega();

        assert!(
            omega_in > omega_out * 4.0,
            "reaching in should spin much faster ({omega_out} → {omega_in})"
        );
    }

    #[test]
    fn angular_momentum_is_conserved_without_damping() {
        let mut sim = AngularMomentum::new();
        set(&mut sim, "damping", 0.0);
        set(&mut sim, "sweep_speed", 0.5);
        sim.reset();
        let l_start = sim.l;
        for _ in 0..600 {
            sim.step(1.0 / 60.0);
            assert!(
                (sim.l - l_start).abs() / l_start < 1e-12,
                "L drifted: {l_start} → {}",
                sim.l
            );
        }
    }

    #[test]
    fn damping_makes_angular_momentum_leak_away() {
        let mut sim = AngularMomentum::new();
        set(&mut sim, "damping", 0.8);
        sim.reset();
        let l_start = sim.l;
        for _ in 0..600 {
            sim.step(1.0 / 60.0);
        }
        assert!(sim.l < l_start * 0.6, "L should decay: {l_start} → {}", sim.l);
    }

    #[test]
    fn kinetic_energy_rises_as_the_inertia_falls() {
        // L is fixed, so KE = L²/(2I): halving I must DOUBLE the KE.
        let mut sim = AngularMomentum::new();
        set(&mut sim, "sweep_speed", 0.0);
        set(&mut sim, "arm_radius", 1.0);
        sim.reset();
        let i_out = sim.inertia();
        let ke_out = sim.kinetic_energy();

        set(&mut sim, "arm_radius", 0.5);
        let i_in = sim.inertia();
        let ke_in = sim.kinetic_energy();

        assert!(i_in < i_out, "reaching in must reduce I ({i_out} → {i_in})");
        let ratio = ke_in / ke_out;
        let expected = i_out / i_in;
        assert!(
            (ratio - expected).abs() / expected < 1e-12,
            "KE ratio {ratio} should equal I ratio {expected}"
        );
    }

    #[test]
    fn momentum_product_l_equals_i_omega_stays_constant() {
        let mut sim = AngularMomentum::new();
        set(&mut sim, "sweep_speed", 0.6);
        set(&mut sim, "damping", 0.0);
        sim.reset();
        let l0 = sim.inertia() * sim.omega();
        for _ in 0..300 {
            sim.step(1.0 / 60.0);
            let l = sim.inertia() * sim.omega();
            assert!((l - l0).abs() / l0 < 1e-12, "I·ω drifted: {l0} → {l}");
        }
    }

    #[test]
    fn inertia_grows_with_radius_squared() {
        let mut sim = AngularMomentum::new();
        set(&mut sim, "sweep_speed", 0.0);
        set(&mut sim, "body_inertia", 0.0);
        set(&mut sim, "arm_mass", 2.0);
        set(&mut sim, "arm_radius", 0.5);
        sim.reset();
        let i1 = sim.inertia();
        set(&mut sim, "arm_radius", 1.0);
        let i2 = sim.inertia();
        // I = 2 m r², so doubling r (0.5 → 1.0) quadruples it.
        assert!((i1 - 1.0).abs() < EPS, "2·2·0.5² = 1.0, got {i1}");
        assert!((i2 - 4.0 * i1).abs() / i1 < 1e-9, "I {i1} → {i2}, expected 4×");
    }

    #[test]
    fn gravity_constant_is_not_needed_here_but_is_stable() {
        // Guards against an accidental edit to the shared constants.
        assert!((G0 - 9.80665).abs() < EPS);
    }
}
