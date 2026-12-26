//! Energy — a simple pendulum trading kinetic for gravitational potential.
//!
//! In a frictionless pendulum the total `KE + PE` is a horizontal line. Turn on
//! damping and watch it decay exponentially. The interesting subtlety here is
//! the **period**: `T = 2π√(L/g)` assumes small swings, and this sim also
//! reports the exact amplitude-dependent period so you can see the two agree
//! only near the bottom.

use physics_core::energy::EnergyBook;
use physics_core::integrators::{step as integrate, Method, System};
use physics_core::vec::constants::G0;
use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

/// State layout `[theta, omega]` (radians, rad/s).
struct PendulumSys {
    g: f64,
    length: f64,
    /// Viscous damping coefficient (1/s) acting on ω.
    damping: f64,
}

impl System for PendulumSys {
    fn dim(&self) -> usize {
        2
    }

    fn deriv(&self, _t: f64, y: &[f64], out: &mut [f64]) {
        out[0] = y[1];
        out[1] = -(self.g / self.length) * y[0].sin() - self.damping * y[1];
    }
}

/// Exact period of a pendulum released from `amplitude` radians,
/// `T = 4√(L/g) · K(sin(θ₀/2))`, using the complete elliptic integral `K`.
///
/// This is the honest answer: the small-angle formula is just its leading term.
pub fn exact_period(length: f64, g: f64, amplitude: f64) -> f64 {
    // With no restoring gravity there is no period. Report a sentinel rather
    // than `inf` so tables and CSV files stay printable.
    if g <= 0.0 || length <= 0.0 {
        return 1.0e18;
    }
    let k = (amplitude * 0.5).sin();
    4.0 * (length / g).sqrt() * elliptic_k(k)
}

/// Complete elliptic integral of the first kind, `K(k)`, by series:
/// `K(k) = (π/2) Σ [Cₙ k²ⁿ]²` with `Cₙ = binom(2n,n)/4ⁿ`.
fn elliptic_k(k: f64) -> f64 {
    let k2 = k * k;
    let mut term = 1.0; // C₀² k⁰
    let mut sum = 1.0;
    let mut c = 1.0; // Cₙ
    for n in 1..60 {
        c *= (2.0 * n as f64 - 1.0) / (2.0 * n as f64);
        term *= k2;
        let add = c * c * term;
        sum += add;
        if add.abs() < 1e-16 {
            break;
        }
    }
    std::f64::consts::FRAC_PI_2 * sum
}

/// Small-angle period `2π√(L/g)`.
pub fn small_angle_period(length: f64, g: f64) -> f64 {
    if g <= 0.0 || length <= 0.0 {
        return 1.0e18;
    }
    std::f64::consts::TAU * (length / g).sqrt()
}

pub struct Pendulum {
    params: Vec<Param>,
    /// `[theta, omega]`.
    state: [f64; 2],
    t: f64,
    book: EnergyBook,
    initial_energy: f64,
    bob_trace: Vec<Vec2>,
    hist_t: Vec<f64>,
    hist_energy: Vec<f64>,
}

impl Pendulum {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            state: [0.0; 2],
            t: 0.0,
            book: EnergyBook::new(),
            initial_energy: 0.0,
            bob_trace: Vec::new(),
            hist_t: Vec::new(),
            hist_energy: Vec::new(),
        };
        sim.params = vec![
            Param::new(
                "length",
                "String length",
                1.0,
                0.1,
                5.0,
                "m",
                "Longer pendulums swing more slowly: T grows as √L.",
            ),
            Param::new(
                "mass",
                "Bob mass",
                1.0,
                0.1,
                20.0,
                "kg",
                "Mass cancels out of the period — a heavy and a light bob swing together.",
            ),
            Param::new(
                "gravity",
                "Gravity",
                G0,
                0.0,
                25.0,
                "m/s²",
                "Higher gravity means a stronger restoring torque and a shorter period.",
            ),
            Param::new(
                "amplitude",
                "Release angle",
                30.0,
                1.0,
                175.0,
                "°",
                "The small-angle period is only accurate below about 15°. Push it up and compare.",
            ),
            Param::new(
                "damping",
                "Damping",
                0.0,
                0.0,
                2.0,
                "1/s",
                "Air resistance and pivot friction. Non-conservative, so energy leaves the system.",
            ),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Height of the bob above its lowest point, m.
    fn height(&self) -> f64 {
        self.get("length") * (1.0 - self.state[0].cos())
    }

    /// Tension in the string, N — largest at the bottom of the swing.
    pub fn tension(&self) -> f64 {
        let m = self.get("mass");
        let g = self.get("gravity");
        let l = self.get("length");
        m * (g * self.state[0].cos() + l * self.state[1] * self.state[1])
    }

    fn energy(&self) -> physics_core::energy::Energy {
        let m = self.get("mass");
        let l = self.get("length");
        let g = self.get("gravity");
        let v = l * self.state[1];
        physics_core::energy::Energy {
            kinetic: 0.5 * m * v * v,
            potential: m * g * self.height(),
            ..Default::default()
        }
    }

    fn bob_position(&self) -> Vec2 {
        let l = self.get("length");
        // Pivot sits at the origin of the swing; θ = 0 hangs straight down.
        Vec2::new(l * self.state[0].sin(), -l * self.state[0].cos())
    }
}

impl Default for Pendulum {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for Pendulum {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "pendulum",
            title: "Pendulum & energy conservation",
            topic: "Mechanics",
            summary: "A pendulum trading kinetic for potential energy, with optional damping.",
            equations: "θ̈ = −(g/L) sin θ − c θ̇   ·   E = ½mL²ω² + mgL(1−cos θ)   ·   T ≈ 2π√(L/g)",
            takeaways: &[
                "KE and PE swap continuously; their sum stays flat when damping is zero.",
                "The period depends only on length and gravity — not on the bob's mass.",
                "At large amplitudes the true period runs longer than 2π√(L/g).",
                "Tension peaks at the bottom of the swing: m(g + Lω²).",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.state = [self.get("amplitude").to_radians(), 0.0];
        self.t = 0.0;
        let e = self.energy();
        self.initial_energy = e.mechanical();
        self.book.reset(e);
        self.bob_trace.clear();
        self.hist_t.clear();
        self.hist_energy.clear();
    }

    fn step(&mut self, dt: f64) {
        let sys = PendulumSys {
            g: self.get("gravity"),
            length: self.get("length"),
            damping: self.get("damping"),
        };

        // Sub-step: at large amplitudes and long strings the pendulum is stiff.
        const SUBSTEPS: usize = 4;
        let sub = dt / SUBSTEPS as f64;
        for _ in 0..SUBSTEPS {
            integrate(&sys, Method::Rk4, self.t, &mut self.state, sub);
            self.t += sub;

            let e = self.energy();
            self.book.record(e);

            self.bob_trace.push(self.bob_position());
            if self.bob_trace.len() > 4000 {
                self.bob_trace.drain(0..1000);
            }

            self.hist_t.push(self.t);
            self.hist_energy.push(e.mechanical());
            if self.hist_t.len() > 4000 {
                self.hist_t.drain(0..1000);
                self.hist_energy.drain(0..1000);
            }
        }
    }

    fn observe(&self) -> Observation {
        let e = self.energy();
        let amplitude = self.get("amplitude").to_radians();
        let length = self.get("length");
        let g = self.get("gravity");
        let drift = self.book.relative_drift();

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Angle", self.state[0].to_degrees(), "°"),
            Readout::new("Angular speed", self.state[1], "rad/s"),
            Readout::new("Height", self.height(), "m"),
            Readout::new("Kinetic energy", e.kinetic, "J"),
            Readout::new("Potential energy", e.potential, "J"),
            Readout::new("Total energy", e.mechanical(), "J"),
            Readout::new("Energy drift", drift * 100.0, "%"),
            Readout::new("String tension", self.tension(), "N"),
            Readout::new("Period (small angle)", small_angle_period(length, g), "s"),
            Readout::new("Period (exact)", exact_period(length, g, amplitude), "s"),
        ];

        Observation {
            readouts,
            series: vec![
                ("energy".into(), self.hist_energy.clone()),
                ("angle".into(), Vec::new()),
            ],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let pivot = Vec2::ZERO;
        let bob = self.bob_position();
        let mut out = vec![
            // Pivot.
            BodyView::Point {
                position: pivot,
                label: "pivot",
            },
            // String.
            BodyView::Line {
                a: pivot,
                b: bob,
                width: 0.05,
                label: "string",
            },
            // Bob.
            BodyView::Circle {
                centre: bob,
                radius: (self.get("mass") * 0.12).cbrt().max(0.15),
                label: "bob",
            },
        ];
        if self.bob_trace.len() > 1 {
            out.push(BodyView::Path {
                points: self.bob_trace.clone(),
                label: "trace",
            });
        }
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let l = self.get("length");
        let pad = l * 0.35 + 0.5;
        (
            Vec2::new(-l - pad, -l - pad),
            Vec2::new(l + pad, l * 0.4 + pad),
        )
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

    fn set(sim: &mut Pendulum, key: &str, value: f64) {
        for p in sim.params() {
            if p.key == key {
                p.set(value);
            }
        }
    }

    #[test]
    fn small_angle_period_matches_the_formula() {
        // L = 1 m, g = 9.80665 → T ≈ 2.0064 s.
        let t = small_angle_period(1.0, G0);
        assert!((t - std::f64::consts::TAU / G0.sqrt()).abs() < EPS);
        assert!((t - 2.0064).abs() < 0.001, "T ≈ 2.006 s, got {t}");
    }

    #[test]
    fn exact_period_converges_to_small_angle_at_tiny_amplitude() {
        let l = 1.0;
        let exact = exact_period(l, G0, 0.001_f64.to_radians());
        let approx = small_angle_period(l, G0);
        assert!(
            (exact - approx).abs() / approx < 1e-6,
            "exact {exact} vs approx {approx}"
        );
    }

    #[test]
    fn exact_period_grows_with_amplitude() {
        let small = exact_period(1.0, G0, 5.0_f64.to_radians());
        let large = exact_period(1.0, G0, 90.0_f64.to_radians());
        assert!(large > small, "bigger swings take longer ({large} vs {small})");
        // At 90° the exact period is ~18% longer than the small-angle value.
        let ratio = large / small_angle_period(1.0, G0);
        assert!((ratio - 1.18).abs() < 0.02, "90° period should be ≈1.18×, got {ratio}");
    }

    #[test]
    fn period_is_independent_of_mass() {
        // Measuring the simulated period directly: same length, same gravity,
        // bob mass 1 kg vs 20 kg must swing in lockstep.
        // Measure the period as the interval between two successive zero
        // crossings in the *same* direction (that is a full period, not a
        // quarter — θ first crosses zero only a quarter-period in).
        let period_of = |mass: f64| {
            let mut s = Pendulum::new();
            set(&mut s, "mass", mass);
            set(&mut s, "amplitude", 5.0);
            set(&mut s, "damping", 0.0);
            s.reset();
            let mut prev = s.state[0];
            let mut t = 0.0;
            let mut first: Option<f64> = None;
            while t < 10.0 {
                s.step(1.0 / 2000.0);
                t += 1.0 / 2000.0;
                let now = s.state[0];
                if prev > 0.0 && now <= 0.0 {
                    if let Some(start) = first {
                        return t - start;
                    }
                    first = Some(t);
                }
                prev = now;
            }
            f64::NAN
        };
        let p1 = period_of(1.0);
        let p2 = period_of(20.0);
        assert!((p1 - p2).abs() / p1 < 0.01, "periods must match: {p1} vs {p2}");
        // And the simulated period must match 2π√(L/g).
        let theory = small_angle_period(1.0, G0);
        assert!(
            (p1 - theory).abs() / theory < 0.02,
            "simulated {p1} vs theory {theory}"
        );
    }

    #[test]
    fn undamped_pendulum_conserves_energy() {
        let mut sim = Pendulum::new();
        set(&mut sim, "damping", 0.0);
        set(&mut sim, "amplitude", 40.0);
        sim.reset();
        for _ in 0..6000 {
            sim.step(1.0 / 240.0);
        }
        let drift = sim.book.relative_drift();
        assert!(drift < 0.01, "energy drifted {drift:.5} — should be ~0");
    }

    #[test]
    fn damped_pendulum_loses_energy() {
        let mut sim = Pendulum::new();
        set(&mut sim, "damping", 1.5);
        set(&mut sim, "amplitude", 60.0);
        sim.reset();
        let start = sim.book.reference();
        for _ in 0..4800 {
            sim.step(1.0 / 240.0);
        }
        let end = sim.observe().readout("Total energy").unwrap();
        assert!(end < start * 0.5, "energy should have halved: {start} → {end}");
    }

    #[test]
    fn tension_is_greatest_at_the_bottom() {
        let mut sim = Pendulum::new();
        set(&mut sim, "amplitude", 45.0);
        set(&mut sim, "damping", 0.0);
        sim.reset();
        let mut min_tension = f64::INFINITY;
        let mut max_tension: f64 = 0.0;
        for _ in 0..4000 {
            sim.step(1.0 / 240.0);
            let t = sim.tension();
            min_tension = min_tension.min(t);
            max_tension = max_tension.max(t);
        }
        assert!(max_tension > min_tension * 1.3, "tension must vary through the swing");
        // At the bottom tension = m(g + Lω²) > mg.
        assert!(max_tension > sim.get("mass") * sim.get("gravity"));
    }

    #[test]
    fn energy_splits_correctly_at_release() {
        let mut sim = Pendulum::new();
        set(&mut sim, "amplitude", 30.0);
        set(&mut sim, "length", 2.0);
        set(&mut sim, "mass", 3.0);
        sim.reset();
        let obs = sim.observe();
        let ke = obs.readout("Kinetic energy").unwrap();
        let pe = obs.readout("Potential energy").unwrap();
        assert!(ke.abs() < EPS, "released from rest means KE = 0");
        // PE = mgL(1 − cos30°) = 3 × 9.80665 × 2 × (1 − 0.86603) ≈ 7.887 J
        let expected = 3.0 * G0 * 2.0 * (1.0 - 30.0_f64.to_radians().cos());
        assert!((pe - expected).abs() < 1e-6, "PE = {pe}, expected {expected}");
    }
}
