//! Kinematics — projectile motion, with and without air resistance.
//!
//! The vacuum case has a closed-form answer,
//! `R = v₀² sin(2θ) / g`, which makes it the ideal place to see what air drag
//! actually costs: turn the drag knob up and watch the range fall short of the
//! textbook value.

use physics_core::energy::{gravitational_potential, translational_kinetic};
use physics_core::integrators::{step as integrate, Method, System};
use physics_core::vec::constants::G0;
use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

/// State layout `[x, y, vx, vy]`.
struct ProjectileSys {
    g: f64,
    /// Quadratic drag constant `k` in `F = −k |v| v` (kg/m). `0` = vacuum.
    drag: f64,
    mass: f64,
}

impl System for ProjectileSys {
    fn dim(&self) -> usize {
        4
    }

    fn deriv(&self, _t: f64, y: &[f64], out: &mut [f64]) {
        let (vx, vy) = (y[2], y[3]);
        let speed = (vx * vx + vy * vy).sqrt();
        out[0] = vx;
        out[1] = vy;
        out[2] = -self.drag * speed * vx / self.mass;
        out[3] = -self.g - self.drag * speed * vy / self.mass;
    }
}

/// Range of a projectile in a vacuum, m.
pub fn vacuum_range(speed: f64, angle_deg: f64, g: f64) -> f64 {
    if g <= 0.0 {
        return 0.0;
    }
    let theta = angle_deg.to_radians();
    speed * speed * (2.0 * theta).sin() / g
}

/// Maximum height in a vacuum, m.
pub fn vacuum_peak(speed: f64, angle_deg: f64, g: f64) -> f64 {
    if g <= 0.0 {
        return 0.0;
    }
    let s = angle_deg.to_radians().sin();
    speed * speed * s * s / (2.0 * g)
}

/// Flight time in a vacuum, s.
pub fn vacuum_flight_time(speed: f64, angle_deg: f64, g: f64) -> f64 {
    if g <= 0.0 {
        return 0.0;
    }
    2.0 * speed * angle_deg.to_radians().sin() / g
}

/// The 45° launch angle that maximises range in a vacuum.
pub fn optimal_angle() -> f64 {
    45.0
}

pub struct Projectile {
    params: Vec<Param>,
    state: [f64; 4],
    t: f64,
    path: Vec<Vec2>,
    landed: bool,
    /// Peak height reached, m.
    peak: f64,
    /// Horizontal distance at touchdown, m.
    range: f64,
    /// Flight time, s.
    flight: f64,
    hist_t: Vec<f64>,
    hist_height: Vec<f64>,
    hist_speed: Vec<f64>,
}

impl Projectile {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            state: [0.0; 4],
            t: 0.0,
            path: Vec::new(),
            landed: false,
            peak: 0.0,
            range: 0.0,
            flight: 0.0,
            hist_t: Vec::new(),
            hist_height: Vec::new(),
            hist_speed: Vec::new(),
        };
        sim.params = vec![
            Param::new(
                "speed",
                "Launch speed",
                25.0,
                1.0,
                120.0,
                "m/s",
                "Initial muzzle speed v₀. Range grows with v₀², so doubling it quadruples the range.",
            ),
            Param::new(
                "angle",
                "Launch angle",
                45.0,
                0.0,
                90.0,
                "°",
                "45° maximises range in a vacuum. With drag, the optimum drops well below 45°.",
            ),
            Param::new(
                "gravity",
                "Gravity",
                G0,
                0.0,
                25.0,
                "m/s²",
                "Surface gravity. Set it to 0 to watch the projectile sail off forever.",
            ),
            Param::new(
                "drag",
                "Air drag",
                0.0,
                0.0,
                0.05,
                "kg/m",
                "Quadratic drag coefficient k in F = −k|v|v. 0 = perfect vacuum.",
            ),
            Param::new(
                "mass",
                "Mass",
                1.0,
                0.05,
                20.0,
                "kg",
                "Heavier projectiles are less affected by drag — same shape, more inertia.",
            ),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params
            .iter()
            .find(|p| p.key == key)
            .map(|p| p.value)
            .unwrap_or(0.0)
    }

    fn speed(&self) -> f64 {
        (self.state[2] * self.state[2] + self.state[3] * self.state[3]).sqrt()
    }
}

impl Default for Projectile {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for Projectile {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "projectile",
            title: "Projectile motion",
            topic: "Mechanics",
            summary: "A launched body under gravity, optionally with quadratic air drag.",
            equations: "R = v₀² sin(2θ)/g   ·   H = v₀² sin²θ/(2g)   ·   F_drag = −k|v|v",
            takeaways: &[
                "Range is proportional to v₀², not v₀ — double the speed, quadruple the range.",
                "45° is only optimal in a vacuum; drag pulls the best angle down.",
                "Horizontal and vertical motion are independent: gravity only acts on the vertical component.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        let speed = self.get("speed");
        let angle = self.get("angle").to_radians();
        self.state = [0.0, 0.0, speed * angle.cos(), speed * angle.sin()];
        self.t = 0.0;
        self.path = vec![Vec2::new(0.0, 0.0)];
        self.landed = false;
        self.peak = 0.0;
        self.range = 0.0;
        self.flight = 0.0;
        self.hist_t.clear();
        self.hist_height.clear();
        self.hist_speed.clear();
    }

    fn step(&mut self, dt: f64) {
        if self.landed {
            return;
        }

        let sys = ProjectileSys {
            g: self.get("gravity"),
            drag: self.get("drag"),
            mass: self.get("mass"),
        };

        // Sub-step so a fast projectile cannot tunnel through the ground.
        const SUBSTEPS: usize = 8;
        let sub = dt / SUBSTEPS as f64;

        for _ in 0..SUBSTEPS {
            integrate(&sys, Method::Rk4, self.t, &mut self.state, sub);
            self.t += sub;

            let pos = Vec2::new(self.state[0], self.state[1]);
            self.peak = self.peak.max(pos.y);

            // Touchdown: y crossed zero while descending.
            if pos.y <= 0.0 && self.state[3] < 0.0 {
                self.state[1] = 0.0;
                self.landed = true;
                self.range = self.state[0];
                self.flight = self.t;
                self.path.push(Vec2::new(self.state[0], 0.0));
                break;
            }

            self.path.push(pos);
            if self.path.len() > 8000 {
                self.path.drain(0..2000);
            }

            self.hist_t.push(self.t);
            self.hist_height.push(self.state[1]);
            self.hist_speed.push(self.speed());
            if self.hist_t.len() > 4000 {
                self.hist_t.drain(0..1000);
                self.hist_height.drain(0..1000);
                self.hist_speed.drain(0..1000);
            }
        }
    }

    fn observe(&self) -> Observation {
        let g = self.get("gravity");
        let angle = self.get("angle");
        let speed0 = self.get("speed");
        let drag = self.get("drag");
        let mass = self.get("mass");

        let height = self.state[1];
        let speed = self.speed();
        let ke = translational_kinetic(mass, speed);
        let pe = gravitational_potential(mass, g, height);

        let terminal = if drag > 0.0 {
            (mass * g / drag).sqrt()
        } else {
            0.0
        };

        let mut readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Height", height, "m"),
            Readout::new("Range", self.state[0], "m"),
            Readout::new("Speed", speed, "m/s"),
            Readout::new("Peak height", self.peak, "m"),
            Readout::new("Kinetic energy", ke, "J"),
            Readout::new("Potential energy", pe, "J"),
            Readout::new("Total energy", ke + pe, "J"),
            Readout::new("Vacuum range (theory)", vacuum_range(speed0, angle, g), "m"),
            Readout::new("Vacuum peak (theory)", vacuum_peak(speed0, angle, g), "m"),
        ];
        if self.landed {
            readouts.push(Readout::new("Range at landing", self.range, "m"));
            readouts.push(Readout::new("Flight time", self.flight, "s"));
        }
        if drag > 0.0 {
            readouts.push(Readout::new("Terminal velocity", terminal, "m/s"));
        }

        Observation {
            readouts,
            series: vec![
                ("height".into(), self.hist_height.clone()),
                ("speed".into(), self.hist_speed.clone()),
            ],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let mut out = Vec::new();
        // Ground.
        out.push(BodyView::Line {
            a: Vec2::new(-2.0, 0.0),
            b: Vec2::new(self.state[0].max(30.0) + 5.0, 0.0),
            width: 0.15,
            label: "ground",
        });
        // Trajectory.
        if self.path.len() > 1 {
            out.push(BodyView::Path {
                points: self.path.clone(),
                label: "trajectory",
            });
        }
        // Projectile.
        out.push(BodyView::Circle {
            centre: Vec2::new(self.state[0], self.state[1]),
            radius: 0.45,
            label: "projectile",
        });
        // Velocity vector.
        out.push(BodyView::Line {
            a: Vec2::new(self.state[0], self.state[1]),
            b: Vec2::new(self.state[0] + self.state[2] * 0.25, self.state[1] + self.state[3] * 0.25),
            width: 0.12,
            label: "velocity",
        });
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let width = self
            .path
            .iter()
            .map(|p| p.x)
            .fold(30.0_f64, f64::max)
            .max(10.0);
        let height = self.peak.max(8.0) * 1.25;
        (Vec2::new(-3.0, -2.0), Vec2::new(width + 3.0, height))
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

    const EPS: f64 = 1e-9;

    #[test]
    fn vacuum_range_matches_the_textbook_formula() {
        // v = 25 m/s at 45°, g = 9.80665 → R = 625/9.80665 ≈ 63.73 m.
        let r = vacuum_range(25.0, 45.0, G0);
        assert!((r - 625.0 / G0).abs() < EPS, "R = {r}");
        assert!((r - 63.73).abs() < 0.01, "expected ≈63.73 m, got {r}");
    }

    #[test]
    fn forty_five_degrees_is_the_vacuum_optimum() {
        let best = (0..=90)
            .map(|a| (a as f64, vacuum_range(30.0, a as f64, G0)))
            .max_by(|a, b| a.1.partial_cmp(&b.1).unwrap())
            .unwrap();
        assert!((best.0 - 45.0).abs() < 1.0, "best angle = {}", best.0);
        assert!((optimal_angle() - 45.0).abs() < EPS);
    }

    #[test]
    fn range_scales_with_speed_squared() {
        let r1 = vacuum_range(20.0, 30.0, G0);
        let r2 = vacuum_range(40.0, 30.0, G0);
        assert!((r2 - 4.0 * r1).abs() / r1 < 1e-12, "doubling v must quadruple R");
    }

    #[test]
    fn forty_five_degrees_splits_range_equally_for_complementary_angles() {
        // sin(2θ) is symmetric about 45°, so 30° and 60° give the same range.
        let a = vacuum_range(30.0, 30.0, G0);
        let b = vacuum_range(30.0, 60.0, G0);
        assert!((a - b).abs() / a < 1e-12);
    }

    #[test]
    fn simulation_lands_at_the_analytic_range_in_vacuum() {
        let mut sim = Projectile::new();
        // Force vacuum and known launch parameters.
        for p in sim.params() {
            match p.key {
                "speed" => p.set(40.0),
                "angle" => p.set(30.0),
                "gravity" => p.set(G0),
                "drag" => p.set(0.0),
                "mass" => p.set(1.0),
                _ => {}
            }
        }
        sim.reset();
        for _ in 0..20_000 {
            sim.step(1.0 / 240.0);
            if sim.landed {
                break;
            }
        }
        assert!(sim.landed, "projectile should have landed");

        let expected = vacuum_range(40.0, 30.0, G0);
        let err = (sim.range - expected).abs() / expected;
        assert!(err < 0.01, "range {} vs analytic {} ({:.3}% off)", sim.range, expected, err * 100.0);
    }

    #[test]
    fn drag_shortens_the_range() {
        let mut dry = Projectile::new();
        let mut wet = Projectile::new();
        for p in dry.params() {
            if p.key == "drag" {
                p.set(0.0);
            }
        }
        for p in wet.params() {
            if p.key == "drag" {
                p.set(0.03);
            }
        }
        dry.reset();
        wet.reset();
        for _ in 0..20_000 {
            dry.step(1.0 / 240.0);
            wet.step(1.0 / 240.0);
            if dry.landed && wet.landed {
                break;
            }
        }
        assert!(dry.landed && wet.landed);
        assert!(
            wet.range < dry.range,
            "drag must shorten the range ({} vs {})",
            wet.range,
            dry.range
        );
    }

    #[test]
    fn heavier_projectile_is_less_drag_affected() {
        // Same drag coefficient, different mass: the light one falls short more.
        let mut light = Projectile::new();
        let mut heavy = Projectile::new();
        for p in light.params() {
            match p.key {
                "mass" => p.set(0.5),
                "drag" => p.set(0.02),
                _ => {}
            }
        }
        for p in heavy.params() {
            match p.key {
                "mass" => p.set(20.0),
                "drag" => p.set(0.02),
                _ => {}
            }
        }
        light.reset();
        heavy.reset();
        for _ in 0..30_000 {
            light.step(1.0 / 240.0);
            heavy.step(1.0 / 240.0);
            if light.landed && heavy.landed {
                break;
            }
        }
        assert!(light.landed && heavy.landed);
        assert!(
            heavy.range > light.range,
            "heavy ({}) should outrun light ({})",
            heavy.range,
            light.range
        );
    }
}
