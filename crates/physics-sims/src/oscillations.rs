//! Oscillations — damping, driving and resonance.
//!
//! Resonance is what happens when you push a swing at exactly its natural
//! frequency: the amplitude grows without bound (in the undamped case). Push at
//! any *other* frequency and the response collapses. The theoretical steady-state
//! amplitude is `F₀/m / (ω₀² √((1−r²)² + (2ζr)²))`, and this sim measures the
//! real amplitude so the two can be compared directly.

use physics_core::energy::Energy;
use physics_core::integrators::{step as integrate, HarmonicOscillator, Method};
use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

pub struct Resonance {
    params: Vec<Param>,
    /// `[displacement, velocity]`.
    state: [f64; 2],
    t: f64,
    /// Peak |x| seen since the last settle window, for measuring amplitude.
    peak: f64,
    /// Whether the peak tracker has been reset recently.
    hist_t: Vec<f64>,
    hist_x: Vec<f64>,
    hist_energy: Vec<f64>,
}

impl Resonance {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            state: [0.0; 2],
            t: 0.0,
            peak: 0.0,
            hist_t: Vec::new(),
            hist_x: Vec::new(),
            hist_energy: Vec::new(),
        };
        sim.params = vec![
            Param::new(
                "stiffness",
                "Spring constant k",
                100.0,
                1.0,
                500.0,
                "N/m",
                "Stiffer springs oscillate faster: ω₀ = √(k/m).",
            ),
            Param::new(
                "mass",
                "Mass",
                1.0,
                0.1,
                20.0,
                "kg",
                "Heavier masses oscillate slower. Together k and m set ω₀.",
            ),
            Param::new(
                "damping",
                "Damping ratio ζ",
                0.05,
                0.0,
                1.5,
                "",
                "ζ = 0 is undamped (resonance grows forever), ζ = 1 is critically damped.",
            ),
            Param::new(
                "drive_force",
                "Drive force F₀",
                5.0,
                0.0,
                60.0,
                "N",
                "How hard you push the swing each cycle. 0 = free oscillation.",
            ),
            Param::new(
                "drive_freq",
                "Drive frequency",
                10.0,
                0.1,
                30.0,
                "rad/s",
                "Push here. Match ω₀ and the amplitude climbs — that is resonance.",
            ),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Natural angular frequency `ω₀ = √(k/m)`.
    pub fn omega0(&self) -> f64 {
        (self.get("stiffness") / self.get("mass")).sqrt()
    }

    /// Quality factor `Q = 1/(2ζ)` — how sharp the resonance peak is.
    ///
    /// ζ = 0 would be infinite; reported as a large sentinel instead so
    /// readout tables and plots never show `inf`.
    pub fn quality_factor(&self) -> f64 {
        let zeta = self.get("damping");
        if zeta > 0.0 {
            1.0 / (2.0 * zeta)
        } else {
            1.0e9
        }
    }

    fn oscillator(&self) -> HarmonicOscillator {
        let omega0 = self.omega0();
        let mass = self.get("mass");
        HarmonicOscillator {
            omega0,
            zeta: self.get("damping"),
            omega_d: self.get("drive_freq"),
            drive_a: self.get("drive_force") / mass,
        }
    }

    /// Analytic steady-state amplitude, m.
    pub fn theoretical_amplitude(&self) -> f64 {
        let amplitude = self.oscillator().steady_amplitude();
        // Driven without damping at resonance the answer really is unbounded;
        // a sentinel keeps the table printable without hiding that fact.
        if amplitude.is_finite() {
            amplitude
        } else {
            1.0e9
        }
    }

    fn energy(&self) -> Energy {
        let m = self.get("mass");
        let k = self.get("stiffness");
        Energy {
            kinetic: 0.5 * m * self.state[1] * self.state[1],
            potential: 0.5 * k * self.state[0] * self.state[0],
            ..Default::default()
        }
    }
}

impl Default for Resonance {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for Resonance {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "resonance",
            title: "Oscillations & resonance",
            topic: "Mechanics",
            summary: "A driven, damped spring-mass system sweeping through its resonance.",
            equations: "ẍ + 2ζω₀ẋ + ω₀²x = (F₀/m)cos ω_d t   ·   ω₀=√(k/m)   ·   Q = 1/(2ζ)",
            takeaways: &[
                "Drive at ω₀ and the amplitude peaks — every bridge and wine glass story starts here.",
                "Damping sets both the peak height and how sharply it is tuned (Q = 1/2ζ).",
                "Below resonance the mass follows the force; above it, it lags by 180°.",
                "Undamped resonance grows without limit — real systems always have some ζ.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.state = [0.0, 0.0];
        self.t = 0.0;
        self.peak = 0.0;
        self.hist_t.clear();
        self.hist_x.clear();
        self.hist_energy.clear();
    }

    fn step(&mut self, dt: f64) {
        let sys = self.oscillator();
        const SUBSTEPS: usize = 4;
        let sub = dt / SUBSTEPS as f64;

        for _ in 0..SUBSTEPS {
            integrate(&sys, Method::Rk4, self.t, &mut self.state, sub);
            self.t += sub;

            self.peak = self.peak.max(self.state[0].abs());

            self.hist_t.push(self.t);
            self.hist_x.push(self.state[0]);
            self.hist_energy.push(self.energy().mechanical());
            if self.hist_t.len() > 4000 {
                self.hist_t.drain(0..1000);
                self.hist_x.drain(0..1000);
                self.hist_energy.drain(0..1000);
            }
        }
    }

    fn observe(&self) -> Observation {
        let omega0 = self.omega0();
        let omega_d = self.get("drive_freq");
        let ratio = omega_d / omega0;
        let theory = self.theoretical_amplitude();
        let e = self.energy();

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("ω₀ natural", omega0, "rad/s"),
            Readout::new("ω_d drive", omega_d, "rad/s"),
            Readout::new("Frequency ratio ω_d/ω₀", ratio, ""),
            Readout::new(
                "Resonance?",
                if (ratio - 1.0).abs() < 0.05 { 1.0 } else { 0.0 },
                "1=yes 0=no",
            ),
            Readout::new("Period T₀", std::f64::consts::TAU / omega0, "s"),
            Readout::new("Displacement", self.state[0], "m"),
            Readout::new("Velocity", self.state[1], "m/s"),
            Readout::new("Amplitude (measured)", self.peak, "m"),
            Readout::new("Amplitude (theory)", theory, "m"),
            Readout::new("Quality factor Q", self.quality_factor(), ""),
            Readout::new("Kinetic energy", e.kinetic, "J"),
            Readout::new("Potential energy", e.potential, "J"),
            Readout::new("Total energy", e.mechanical(), "J"),
        ];

        Observation {
            readouts,
            series: vec![
                ("displacement".into(), self.hist_x.clone()),
                ("energy".into(), self.hist_energy.clone()),
            ],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let x = self.state[0];
        let wall_x = -3.0;
        let mass_x = x;

        // Draw the spring as a zigzag polyline from the wall to the mass.
        let mut spring = vec![Vec2::new(wall_x, 0.0)];
        let coils = 8;
        let start = wall_x;
        let end = mass_x;
        let span = end - start;
        for i in 0..coils * 2 {
            let frac = (i + 1) as f64 / (coils * 2) as f64;
            let px = start + span * frac;
            let py = if i % 2 == 0 { 0.45 } else { -0.45 };
            // Taper the zigzag at both ends so it reads as a spring.
            let taper = (frac * std::f64::consts::PI).sin();
            spring.push(Vec2::new(px, py * taper));
        }
        spring.push(Vec2::new(end, 0.0));

        vec![
            // Wall.
            BodyView::Line {
                a: Vec2::new(wall_x, -1.4),
                b: Vec2::new(wall_x, 1.4),
                width: 0.3,
                label: "wall",
            },
            BodyView::Path {
                points: spring,
                label: "spring",
            },
            BodyView::Circle {
                centre: Vec2::new(mass_x, 0.0),
                radius: (self.get("mass") * 0.14).cbrt().max(0.3),
                label: "mass",
            },
            // Drive arrow, sized by F₀.
            BodyView::Line {
                a: Vec2::new(mass_x, 1.4),
                b: Vec2::new(mass_x + self.get("drive_force") * 0.05, 1.4),
                width: 0.2,
                label: "drive",
            },
        ]
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let extent = self.peak.max(1.5) + 1.5;
        (Vec2::new(-4.5, -extent), Vec2::new(extent, extent + 1.0))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-9;

    fn set(sim: &mut Resonance, key: &str, value: f64) {
        for p in sim.params() {
            if p.key == key {
                p.set(value);
            }
        }
    }

    /// Run for `seconds` of simulated time.
    fn run(sim: &mut Resonance, seconds: f64) {
        let steps = (seconds * 240.0) as usize;
        for _ in 0..steps {
            sim.step(1.0 / 240.0);
        }
    }

    #[test]
    fn natural_frequency_is_sqrt_k_over_m() {
        let mut sim = Resonance::new();
        set(&mut sim, "stiffness", 400.0);
        set(&mut sim, "mass", 4.0);
        assert!((sim.omega0() - 10.0).abs() < EPS, "√(400/4) = 10");
    }

    #[test]
    fn resonance_gives_a_much_bigger_response_than_off_resonance() {
        let amplitude_at = |drive_freq: f64| {
            let mut s = Resonance::new();
            set(&mut s, "damping", 0.05);
            set(&mut s, "drive_force", 10.0);
            let w0 = s.omega0();
            set(&mut s, "drive_freq", drive_freq * w0);
            s.reset();
            run(&mut s, 40.0);
            s.observe().readout("Amplitude (measured)").unwrap()
        };

        let on_amp = amplitude_at(1.0);
        let off_amp = amplitude_at(3.0);

        assert!(
            on_amp > off_amp * 3.0,
            "on-resonance {on_amp} should dwarf off-resonance {off_amp}"
        );
    }

    #[test]
    fn measured_amplitude_approaches_the_theory() {
        let mut sim = Resonance::new();
        set(&mut sim, "damping", 0.1);
        set(&mut sim, "drive_force", 8.0);
        let w0 = sim.omega0();
        set(&mut sim, "drive_freq", w0);
        sim.reset();
        run(&mut sim, 60.0);

        let measured = sim.observe().readout("Amplitude (measured)").unwrap();
        let theory = sim.theoretical_amplitude();
        assert!(theory > 0.0);
        // Allow 5%: the measured peak includes whatever transient is left.
        assert!(
            (measured - theory).abs() / theory < 0.05,
            "measured {measured} vs theory {theory}"
        );
    }

    #[test]
    fn higher_damping_means_a_smaller_response_at_resonance() {
        let amp_for = |zeta: f64| {
            let mut s = Resonance::new();
            set(&mut s, "damping", zeta);
            set(&mut s, "drive_force", 10.0);
            let w0 = s.omega0();
            set(&mut s, "drive_freq", w0);
            s.reset();
            run(&mut s, 40.0);
            s.observe().readout("Amplitude (measured)").unwrap()
        };
        let low = amp_for(0.05);
        let high = amp_for(0.5);
        assert!(low > high * 3.0, "low damping {low} should beat high damping {high}");
    }

    #[test]
    fn quality_factor_is_inverse_of_damping() {
        let mut sim = Resonance::new();
        set(&mut sim, "damping", 0.0);
        // ζ = 0 has no resonance width at all — reported as a large sentinel
        // rather than infinity so tables and plots stay finite.
        assert!(sim.quality_factor() > 1e8);
        set(&mut sim, "damping", 0.02);
        assert!((sim.quality_factor() - 25.0).abs() < EPS, "Q = 1/(2×0.02) = 25");
    }

    #[test]
    fn undamped_free_oscillation_conserves_energy() {
        let mut sim = Resonance::new();
        set(&mut sim, "damping", 0.0);
        set(&mut sim, "drive_force", 0.0);
        sim.reset();
        // Start it off with a displacement by nudging through a drive kick.
        set(&mut sim, "drive_force", 40.0);
        run(&mut sim, 1.0);
        set(&mut sim, "drive_force", 0.0);
        let before = sim.observe().readout("Total energy").unwrap();
        run(&mut sim, 10.0);
        let after = sim.observe().readout("Total energy").unwrap();
        assert!(before > 1e-6, "need energy in the system to test conservation");
        assert!(
            (after - before).abs() / before < 0.02,
            "undamped energy should hold: {before} → {after}"
        );
    }

    #[test]
    fn damping_drains_the_energy() {
        let mut sim = Resonance::new();
        set(&mut sim, "damping", 0.5);
        set(&mut sim, "drive_force", 40.0);
        run(&mut sim, 1.0);
        set(&mut sim, "drive_force", 0.0);
        let before = sim.observe().readout("Total energy").unwrap();
        run(&mut sim, 8.0);
        let after = sim.observe().readout("Total energy").unwrap();
        assert!(after < before * 0.5, "energy should drain: {before} → {after}");
    }

    #[test]
    fn state_stays_finite_under_extreme_driving() {
        let mut sim = Resonance::new();
        set(&mut sim, "drive_force", 60.0);
        set(&mut sim, "damping", 0.0);
        set(&mut sim, "drive_freq", 30.0);
        sim.reset();
        run(&mut sim, 5.0);
        let obs = sim.observe();
        for r in &obs.readouts {
            assert!(r.value.is_finite(), "{} went non-finite", r.label);
        }
    }
}
