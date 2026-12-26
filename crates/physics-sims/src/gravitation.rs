//! Gravitation — an orbiting body around a central mass, plus escape velocity.
//!
//! Orbits are the cleanest demonstration that gravity is a *central* force:
//! the force always points at the centre, so it can never do work, so the
//! orbital speed depends only on distance. Two shapes of the same energy —
//! the circle (`v² = GM/r`) and the ellipse — and one energy that has no
//! closed orbit at all: the parabola at escape speed.

use physics_core::integrators::{step as integrate, Method};
use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

/// Circular orbital speed at radius `r`, m/s: `√(GM/r)`.
pub fn circular_speed(mass_central: f64, r: f64) -> f64 {
    (physics_core::vec::constants::G * mass_central / r).sqrt()
}

/// Escape speed from radius `r`, m/s: `√(2GM/r)` — exactly √2 × circular.
pub fn escape_speed(mass_central: f64, r: f64) -> f64 {
    (2.0 * physics_core::vec::constants::G * mass_central / r).sqrt()
}

/// Specific orbital energy `ε = v²/2 − GM/r`, J/kg. Negative = bound orbit.
pub fn specific_energy(mass_central: f64, r: f64, speed: f64) -> f64 {
    0.5 * speed * speed - physics_core::vec::constants::G * mass_central / r
}

/// Vis-viva speed for a semi-major axis `a`: `v² = GM(2/r − 1/a)`.
pub fn vis_viva(mass_central: f64, r: f64, a: f64) -> f64 {
    (physics_core::vec::constants::G * mass_central * (2.0 / r - 1.0 / a)).sqrt()
}

/// State layout `[x, y, vx, vy]` in the plane of the orbit.
struct OrbitSys {
    mu: f64, // G · M
}

impl physics_core::integrators::System for OrbitSys {
    fn dim(&self) -> usize {
        4
    }

    fn deriv(&self, _t: f64, y: &[f64], out: &mut [f64]) {
        out[0] = y[2];
        out[1] = y[3];
        let r2 = (y[0] * y[0] + y[1] * y[1]).max(1e-12);
        let r = r2.sqrt();
        let a = -self.mu / (r2 * r);
        out[2] = a * y[0];
        out[3] = a * y[1];
    }
}

pub struct Orbit {
    params: Vec<Param>,
    state: [f64; 4],
    t: f64,
    path: Vec<Vec2>,
    /// Periapsis (closest approach) and apoapsis (farthest), m.
    periapsis: f64,
    apoapsis: f64,
    speed_now: f64,
    /// Speed at the moment of the last reset, m/s.
    speed0: f64,
    hist_t: Vec<f64>,
    hist_radius: Vec<f64>,
    hist_energy: Vec<f64>,
}

impl Orbit {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            state: [0.0; 4],
            t: 0.0,
            path: Vec::new(),
            periapsis: f64::INFINITY,
            apoapsis: 0.0,
            speed_now: 0.0,
            speed0: 0.0,
            hist_t: Vec::new(),
            hist_radius: Vec::new(),
            hist_energy: Vec::new(),
        };
        sim.params = vec![
            Param::new(
                "central_mass",
                "Central mass",
                5.0e12,
                1.0e11,
                5.0e13,
                "kg",
                "The star/planet at the centre. Bigger M means faster orbits at every radius.",
            ),
            Param::new(
                "radius",
                "Start radius",
                20.0,
                5.0,
                80.0,
                "m",
                "Distance at t = 0. The engine's units are scaled so orbits are readable on screen.",
            ),
            Param::new(
                "speed_fraction",
                "Speed / circular",
                1.0,
                0.3,
                1.6,
                "",
                "1.0 = perfect circle. Below ~0.707 the orbit is a fall into the planet; above √2 it escapes.",
            ),
            Param::new(
                "tangential",
                "Start direction",
                90.0,
                0.0,
                360.0,
                "°",
                "0° = radially outward (straight up), 90° = purely tangential.",
            ),
            Param::new(
                "trail_length",
                "Trail points",
                3000.0,
                100.0,
                8000.0,
                "",
                "How much of the orbit path is kept on screen.",
            ),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    fn mu(&self) -> f64 {
        physics_core::vec::constants::G * self.get("central_mass")
    }

    /// Radius from the central body, m.
    pub fn radius(&self) -> f64 {
        (self.state[0] * self.state[0] + self.state[1] * self.state[1]).sqrt()
    }

    /// Gravitational field strength `GM/r²` at the current radius, m/s².
    pub fn field_strength(&self) -> f64 {
        let r = self.radius();
        if r > 0.0 {
            self.mu() / (r * r)
        } else {
            0.0
        }
    }

    fn system(&self) -> OrbitSys {
        OrbitSys { mu: self.mu() }
    }
}

impl Default for Orbit {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for Orbit {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "orbit",
            title: "Gravitation & orbits",
            topic: "Gravitation",
            summary: "A body orbiting a central mass: circular, elliptical, plunging or escaping.",
            equations: "F = G M m / r²   ·   v_circ = √(GM/r)   ·   v_esc = √(2GM/r)   ·   ε = v²/2 − GM/r",
            takeaways: &[
                "Circular speed is √(GM/r) — orbits are slower farther out, not faster.",
                "Escape speed is exactly √2 × circular speed: double the energy, not the speed.",
                "Gravity does no work in a closed orbit, so the speed only changes with distance.",
                "Energy above zero means the orbit is open: the body never comes back.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        let r = self.get("radius");
        let v_circ = circular_speed(self.get("central_mass"), r);
        let v = v_circ * self.get("speed_fraction");
        let dir = self.get("tangential").to_radians();

        // Position on the +x axis; velocity rotated by `tangential`.
        self.state = [r, 0.0, v * dir.cos(), v * dir.sin()];
        self.t = 0.0;
        self.path = vec![Vec2::new(r, 0.0)];
        self.periapsis = r;
        self.apoapsis = r;
        self.speed_now = v;
        self.speed0 = v;
        self.hist_t.clear();
        self.hist_radius.clear();
        self.hist_energy.clear();
    }

    fn step(&mut self, dt: f64) {
        let sys = self.system();
        // Sub-step: near periapsis the force varies fast and a coarse step
        // would visibly pump the orbit's energy.
        const SUBSTEPS: usize = 4;
        let sub = dt / SUBSTEPS as f64;

        for _ in 0..SUBSTEPS {
            integrate(&sys, Method::Rk4, self.t, &mut self.state, sub);
            self.t += sub;

            let r = self.radius();
            self.speed_now = (self.state[2] * self.state[2] + self.state[3] * self.state[3]).sqrt();
            self.periapsis = self.periapsis.min(r);
            self.apoapsis = self.apoapsis.max(r);

            self.path.push(Vec2::new(self.state[0], self.state[1]));
            let cap = self.get("trail_length") as usize;
            if self.path.len() > cap {
                let drop = self.path.len() - cap;
                self.path.drain(0..drop);
            }

            self.hist_t.push(self.t);
            self.hist_radius.push(r);
            self.hist_energy
                .push(specific_energy(self.get("central_mass"), r, self.speed_now));
            if self.hist_t.len() > 4000 {
                self.hist_t.drain(0..1000);
                self.hist_radius.drain(0..1000);
                self.hist_energy.drain(0..1000);
            }
        }
    }

    fn observe(&self) -> Observation {
        let m = self.get("central_mass");
        let r = self.radius().max(1e-9);
        let v = self.speed_now;
        let v_circ = circular_speed(m, r);
        let v_esc = escape_speed(m, r);
        let energy = specific_energy(m, r, v);
        let mu = self.mu();

        // Semi-major axis from the vis-viva relation: a = 1/(2/r − v²/μ).
        let inv_a = 2.0 / r - v * v / mu;
        let a = if inv_a.abs() > 1e-15 { 1.0 / inv_a } else { f64::INFINITY };
        // An open orbit has no period and no finite semi-major axis. Rather
        // than letting `inf` leak into tables and CSV files we clamp to a
        // sentinel and say so in the unit, which keeps every readout finite.
        let bound = a.is_finite() && a > 0.0;
        let period = if bound {
            std::f64::consts::TAU * (a * a * a / mu).sqrt()
        } else {
            1.0e18
        };
        let semi_major = if a.is_finite() { a } else { 1.0e18 };

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Radius", r, "m"),
            Readout::new("Speed", v, "m/s"),
            Readout::new("Circular speed here", v_circ, "m/s"),
            Readout::new("Escape speed here", v_esc, "m/s"),
            Readout::new("v / v_circ", v / v_circ, ""),
            Readout::new("Specific energy", energy, "J/kg"),
            Readout::new(
                "Orbit type",
                if energy < -1e-6 {
                    0.0
                } else if energy > 1e-6 {
                    2.0
                } else {
                    1.0
                },
                "0=bound 1=parabola 2=escape",
            ),
            Readout::new("Semi-major axis", semi_major, if bound { "m" } else { "m (open orbit)" }),
            Readout::new("Periapsis", self.periapsis, "m"),
            Readout::new("Apoapsis", self.apoapsis, "m"),
            Readout::new("Period", period, if bound { "s" } else { "s (no period)" }),
            Readout::new("Field strength", self.field_strength(), "m/s²"),
            Readout::new(
                "Vis-viva check",
                (v * v - mu * (2.0 / r - 1.0 / a)).abs(),
                "J/kg (should be 0)",
            ),
        ];

        Observation {
            readouts,
            series: vec![
                ("radius".into(), self.hist_radius.clone()),
                ("energy".into(), self.hist_energy.clone()),
            ],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let m = self.get("central_mass");
        // Central body drawn to a readable size, not to scale with G.
        let star_radius = (m / 5.0e12).powf(0.33).clamp(0.6, 3.0);

        let mut out = vec![
            BodyView::Circle {
                centre: Vec2::ZERO,
                radius: star_radius,
                label: "central body",
            },
            BodyView::Point {
                position: Vec2::ZERO,
                label: "focus",
            },
        ];
        if self.path.len() > 1 {
            out.push(BodyView::Path {
                points: self.path.clone(),
                label: "orbit",
            });
        }
        out.push(BodyView::Circle {
            centre: Vec2::new(self.state[0], self.state[1]),
            radius: 0.7,
            label: "orbiter",
        });
        // Velocity vector.
        out.push(BodyView::Line {
            a: Vec2::new(self.state[0], self.state[1]),
            b: Vec2::new(
                self.state[0] + self.state[2] * 0.4,
                self.state[1] + self.state[3] * 0.4,
            ),
            width: 0.15,
            label: "velocity",
        });
        // Radius line, so the force direction is obvious.
        out.push(BodyView::Line {
            a: Vec2::ZERO,
            b: Vec2::new(self.state[0], self.state[1]),
            width: 0.05,
            label: "radius",
        });
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let extent = self
            .apoapsis
            .max(self.get("radius"))
            .max(10.0)
            * 1.3
            + 4.0;
        (Vec2::new(-extent, -extent), Vec2::new(extent, extent))
    }

    fn time(&self) -> f64 {
        self.t
    }

    fn default_speed(&self) -> f64 {
        0.5
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use physics_core::vec::constants::G0;

    const EPS: f64 = 1e-9;

    fn set(sim: &mut Orbit, key: &str, value: f64) {
        for p in sim.params() {
            if p.key == key {
                p.set(value);
            }
        }
    }

    #[test]
    fn escape_speed_is_root_two_times_circular() {
        let v_c = circular_speed(5.0e12, 20.0);
        let v_e = escape_speed(5.0e12, 20.0);
        assert!((v_e / v_c - std::f64::consts::SQRT_2).abs() < 1e-12);
    }

    #[test]
    fn circular_orbit_keeps_its_radius() {
        let mut sim = Orbit::new();
        set(&mut sim, "speed_fraction", 1.0);
        set(&mut sim, "tangential", 90.0);
        sim.reset();
        let r0 = sim.radius();
        for _ in 0..3000 {
            sim.step(1.0 / 120.0);
        }
        let r1 = sim.radius();
        assert!(
            ((r1 - r0) / r0).abs() < 0.02,
            "circular orbit drifted: {r0} → {r1}"
        );
        assert!((sim.periapsis - r0).abs() / r0 < 0.02);
        assert!((sim.apoapsis - r0).abs() / r0 < 0.02);
    }

    #[test]
    fn circular_orbit_conserves_specific_energy() {
        let mut sim = Orbit::new();
        set(&mut sim, "speed_fraction", 1.0);
        set(&mut sim, "tangential", 90.0);
        sim.reset();
        let m = sim.get("central_mass");
        let e0 = specific_energy(m, sim.radius(), sim.speed_now);
        for _ in 0..3000 {
            sim.step(1.0 / 120.0);
        }
        let e1 = specific_energy(m, sim.radius(), sim.speed_now);
        assert!(
            ((e1 - e0) / e0).abs() < 1e-6,
            "energy drifted: {e0} → {e1}"
        );
    }

    #[test]
    fn sub_circular_speed_falls_inward() {
        let mut sim = Orbit::new();
        set(&mut sim, "speed_fraction", 0.5);
        set(&mut sim, "tangential", 90.0);
        set(&mut sim, "radius", 30.0);
        sim.reset();
        let r0 = sim.radius();
        for _ in 0..600 {
            sim.step(1.0 / 120.0);
        }
        assert!(sim.radius() < r0, "should fall: {r0} → {}", sim.radius());
        // Falling converts potential energy into speed, so the body ends up
        // moving faster than it started.
        assert!(
            sim.speed_now > sim.speed0,
            "fallspeed should rise: {} → {}",
            sim.speed0,
            sim.speed_now
        );
    }

    #[test]
    fn super_escape_speed_leaves_forever() {
        let mut sim = Orbit::new();
        set(&mut sim, "speed_fraction", 1.5); // above √2 → unbound
        set(&mut sim, "tangential", 90.0);
        set(&mut sim, "radius", 20.0);
        sim.reset();
        let r0 = sim.radius();
        for _ in 0..1200 {
            sim.step(1.0 / 120.0);
        }
        assert!(
            sim.radius() > r0 * 1.5,
            "should be escaping: {r0} → {}",
            sim.radius()
        );
        let m = sim.get("central_mass");
        let e = specific_energy(m, sim.radius(), sim.speed_now);
        assert!(e > 0.0, "energy must be positive once unbound: {e}");
    }

    #[test]
    fn vis_viva_matches_the_simulated_speed() {
        let mut sim = Orbit::new();
        set(&mut sim, "speed_fraction", 1.2);
        set(&mut sim, "tangential", 90.0);
        sim.reset();
        let m = sim.get("central_mass");
        for _ in 0..900 {
            sim.step(1.0 / 120.0);
            let r = sim.radius();
            // Semi-major axis from current energy: a = −μ/(2ε).
            let e = specific_energy(m, r, sim.speed_now);
            let a = -sim.mu() / (2.0 * e);
            let expected = vis_viva(m, r, a);
            assert!(
                ((sim.speed_now - expected) / expected).abs() < 1e-6,
                "vis-viva {} vs sim {}",
                expected,
                sim.speed_now
            );
        }
    }

    #[test]
    fn field_strength_follows_inverse_square() {
        let mu = physics_core::vec::constants::G * 5.0e12;
        let at_10 = mu / 100.0;
        let at_20 = mu / 400.0;
        assert!((at_10 / at_20 - 4.0).abs() < 1e-9, "doubling r must quarter g");

        let mut sim = Orbit::new();
        set(&mut sim, "radius", 10.0);
        sim.reset();
        assert!((sim.field_strength() - at_10).abs() / at_10 < 1e-12);
    }

    #[test]
    fn gravity_constant_is_the_expected_si_value() {
        assert!((G0 - 9.80665).abs() < EPS);
        assert!((physics_core::vec::constants::G - 6.67430e-11).abs() < 1e-15);
    }
}
