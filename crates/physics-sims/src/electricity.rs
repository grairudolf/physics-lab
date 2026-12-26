//! Electricity — DC circuits with an RC transient, and magnetic deflection.
//!
//! * **Circuit**: a battery, three resistors you can wire in series or
//!   parallel, and a capacitor you can charge through them. The exponential
//!   approach to `V_c = V` with time constant `τ = RC` is the whole lesson:
//!   half-charged at `τ ln 2`, fully charged only "in the limit".
//! * **Deflection**: a charge crossing a magnetic field goes in a circle —
//!   the force is always perpendicular to the velocity, so it can bend the
//!   path but never change the speed.

use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

/// Elementary charge, C.
pub const E_CHARGE: f64 = 1.602_176_634e-19;

// ---------------------------------------------------------------------------
// DC circuit + RC charging
// ---------------------------------------------------------------------------

pub struct DcCircuit {
    params: Vec<Param>,
    t: f64,
    /// Capacitor voltage, V.
    vc: f64,
    /// Energy dissipated in the resistors so far, J.
    dissipated: f64,
    hist_t: Vec<f64>,
    hist_current: Vec<f64>,
    hist_vc: Vec<f64>,
}

impl DcCircuit {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            t: 0.0,
            vc: 0.0,
            dissipated: 0.0,
            hist_t: Vec::new(),
            hist_current: Vec::new(),
            hist_vc: Vec::new(),
        };
        sim.params = vec![
            Param::new("voltage", "Battery voltage", 12.0, 0.5, 240.0, "V",
                "The electromotive force. Everything scales with it."),
            Param::new("r1", "Resistor R₁", 10.0, 0.0, 500.0, "Ω",
                "Series resistances simply add: R_eq = R₁ + R₂ + R₃."),
            Param::new("r2", "Resistor R₂", 20.0, 0.0, 500.0, "Ω",
                "In parallel they share voltage and split the current."),
            Param::new("r3", "Resistor R₃", 30.0, 0.0, 500.0, "Ω",
                "The third resistor switches topology with the mode slider."),
            Param::new("topology", "Wiring", 0.0, 0.0, 2.0, "",
                "0 = all series, 1 = R₂∥R₃ in series with R₁, 2 = all parallel."),
            Param::new("capacitance", "Capacitance C", 0.02, 0.0, 1.0, "F",
                "0 = plain resistive circuit. τ = R·C sets the charging time."),
            Param::new("switch", "Switch", 1.0, 0.0, 1.0, "",
                "1 = closed (charging), 0 = open (capacitor holds its charge)."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Equivalent resistance of the configured wiring, Ω.
    pub fn equivalent_resistance(&self) -> f64 {
        let (r1, r2, r3) = (self.get("r1"), self.get("r2"), self.get("r3"));
        match self.get("topology") as i32 {
            1 => {
                let parallel = 1.0 / (1.0 / r2 + 1.0 / r3);
                r1 + parallel
            }
            2 => 1.0 / (1.0 / r1 + 1.0 / r2 + 1.0 / r3),
            _ => r1 + r2 + r3,
        }
    }

    /// RC time constant, s.
    ///
    /// With `C = 0` there is no capacitor to charge, so the constant is
    /// effectively infinite; a sentinel keeps the readout finite.
    pub fn time_constant(&self) -> f64 {
        let c = self.get("capacitance");
        if c > 0.0 {
            self.equivalent_resistance() * c
        } else {
            1.0e18
        }
    }

    /// Current right now, A: `(V − V_c)/R` while the switch is closed.
    pub fn current(&self) -> f64 {
        if self.get("switch") < 0.5 {
            return 0.0;
        }
        let r = self.equivalent_resistance();
        if r > 0.0 {
            (self.get("voltage") - self.vc) / r
        } else {
            0.0
        }
    }

    /// Theoretical capacitor voltage at time `t` after closing the switch.
    pub fn theoretical_voltage(&self, t: f64) -> f64 {
        let tau = self.time_constant();
        if tau.is_finite() {
            self.get("voltage") * (1.0 - (-t / tau).exp())
        } else {
            0.0
        }
    }
}

impl Default for DcCircuit {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for DcCircuit {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "circuit",
            title: "DC circuits & RC charging",
            topic: "Electricity",
            summary: "Series/parallel resistors and a capacitor charging with τ = RC.",
            equations: "V = I R   ·   R_series = ΣR   ·   1/R_parallel = Σ1/R   ·   V_c = V(1 − e^{−t/RC})",
            takeaways: &[
                "Series resistances add; parallel conductances add — never mix the two rules.",
                "A capacitor charges fast at first and slow later: half-charged at 0.69τ.",
                "The current starts at V/R and decays to zero as the capacitor fills.",
                "Energy delivered by the battery splits: half stored, half lost as heat (for R·C charging).",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.t = 0.0;
        self.vc = 0.0;
        self.dissipated = 0.0;
        self.hist_t.clear();
        self.hist_current.clear();
        self.hist_vc.clear();
    }

    fn step(&mut self, dt: f64) {
        if self.get("switch") > 0.5 {
            // Analytic-exponential step of the exact ODE dV/dt = (V−Vc)/(RC):
            // unconditionally stable, so any dt gives the right curve.
            let tau = self.time_constant();
            if tau.is_finite() && tau > 0.0 {
                let v = self.get("voltage");
                let before = self.vc;
                self.vc = v - (v - before) * (-dt / tau).exp();
                // Heat = I²R dt, with I taken at both ends of the step and a
                // quadratic mean so coarse steps do not over-count it.
                let r = self.equivalent_resistance();
                let i_avg = {
                    let i0 = (v - before) / r;
                    let i1 = (v - self.vc) / r;
                    ((i0 * i0 + i1 * i1) * 0.5).sqrt()
                };
                self.dissipated += i_avg * i_avg * r * dt;
            }
        }

        self.t += dt;
        self.hist_t.push(self.t);
        self.hist_current.push(self.current());
        self.hist_vc.push(self.vc);
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_current.drain(0..1000);
            self.hist_vc.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let v = self.get("voltage");
        let r = self.equivalent_resistance();
        let i = self.current();
        let c = self.get("capacitance");
        let tau = self.time_constant();

        // Per-resistor voltages, from the topology.
        let (vr1, vr2, vr3) = match self.get("topology") as i32 {
            1 => {
                // R₂ + R₃ = 0 is a degenerate branch: no current can be split
                // between two zero resistors, so report zero drops.
                let sum = self.get("r2") + self.get("r3");
                if sum <= 0.0 {
                    (i * self.get("r1"), 0.0, 0.0)
                } else {
                    let ipar = i * (self.get("r3") / sum);
                    (i * self.get("r1"), ipar * self.get("r2"), (i - ipar) * self.get("r3"))
                }
            }
            2 => (v, v, v), // parallel: every branch sees the full voltage
            _ => (i * self.get("r1"), i * self.get("r2"), i * self.get("r3")),
        };

        let stored = 0.5 * c * self.vc * self.vc;
        let battery_energy = v * i * self.t; // rough cumulative supply

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Battery", v, "V"),
            Readout::new("Equivalent resistance", r, "Ω"),
            Readout::new("Current", i, "A"),
            Readout::new("V across R₁", vr1, "V"),
            Readout::new("V across R₂", vr2, "V"),
            Readout::new("V across R₃", vr3, "V"),
            Readout::new("Capacitor voltage", self.vc, "V"),
            Readout::new("Capacitor voltage (theory)", self.theoretical_voltage(self.t), "V"),
            Readout::new("Charge on capacitor", c * self.vc, "C"),
            Readout::new("Stored energy", stored, "J"),
            Readout::new("Dissipated in resistors", self.dissipated, "J"),
            Readout::new("Time constant τ", tau, "s"),
            Readout::new("t / τ", if tau.is_finite() { self.t / tau } else { 0.0 }, ""),
            Readout::new("Charged", self.vc / v * 100.0, "% of V"),
            Readout::new("Voltage loop check", (vr1 + vr2 + vr3 + self.vc - v).abs(), "V (should be 0)"),
            Readout::new("Battery energy (approx)", battery_energy, "J"),
        ];

        Observation {
            readouts,
            series: vec![
                ("current".into(), self.hist_current.clone()),
                ("capacitor".into(), self.hist_vc.clone()),
            ],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        // Schematic laid out as a rectangle: battery left, resistors top,
        // capacitor right. Wire lengths are cosmetic, values drive the labels.
        let out = [
            Vec2::new(0.0, 0.0),
            Vec2::new(10.0, 0.0),
            Vec2::new(10.0, 6.0),
            Vec2::new(0.0, 6.0),
        ];

        let mut shapes = vec![
            // Wires.
            BodyView::Path { points: out.to_vec(), label: "wires" },
            // Battery on the left edge.
            BodyView::Line {
                a: Vec2::new(0.0, 2.2),
                b: Vec2::new(0.0, 3.8),
                width: 0.45,
                label: "battery",
            },
            // Resistors as thicker segments along the top wire.
            BodyView::Line {
                a: Vec2::new(2.0, 6.0),
                b: Vec2::new(4.0, 6.0),
                width: 0.5,
                label: "R₁",
            },
            BodyView::Line {
                a: Vec2::new(5.0, 6.0),
                b: Vec2::new(7.0, 6.0),
                width: 0.5,
                label: "R₂",
            },
            // Capacitor on the right edge: two plates.
            BodyView::Line {
                a: Vec2::new(10.0, 2.4),
                b: Vec2::new(10.0, 3.2),
                width: 0.7,
                label: "capacitor",
            },
            BodyView::Line {
                a: Vec2::new(10.0, 3.6),
                b: Vec2::new(10.0, 4.4),
                width: 0.7,
                label: "capacitor",
            },
            // Current arrow along the bottom wire, length ∝ current.
        ];
        let i = self.current();
        shapes.push(BodyView::Line {
            a: Vec2::new(8.0, 0.0),
            b: Vec2::new(8.0 - (i * 1.5).clamp(0.2, 4.0), 0.0),
            width: 0.2,
            label: "current",
        });
        // Charge bars on the capacitor: fill height ∝ Vc/V.
        let fill = (self.vc / self.get("voltage")).clamp(0.0, 1.0);
        shapes.push(BodyView::Line {
            a: Vec2::new(11.0, 4.0),
            b: Vec2::new(11.0, 4.0 - fill * 3.0),
            width: 0.35,
            label: "charge",
        });
        shapes
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        (Vec2::new(-2.0, -2.0), Vec2::new(14.0, 8.0))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

// ---------------------------------------------------------------------------
// Magnetic deflection
// ---------------------------------------------------------------------------

/// The equations of motion here are the standard Lorentz system
///
/// ```text
/// dx/dt = vₓ   dy/dt = v_y
/// dvₓ/dt = −ω v_y   dv_y/dt = ω vₓ      with ω = qB/m
/// ```
///
/// which `step()` solves in closed form rather than numerically — see the
/// comment there. The system is spelled out here so students can compare
/// the general formulation with the exact solution.

pub struct MagneticDeflection {
    params: Vec<Param>,
    state: [f64; 4],
    t: f64,
    path: Vec<Vec2>,
    /// Total path length travelled, m.
    travelled: f64,
    hist_t: Vec<f64>,
    hist_speed: Vec<f64>,
}

impl MagneticDeflection {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            state: [0.0; 4],
            t: 0.0,
            path: Vec::new(),
            travelled: 0.0,
            hist_t: Vec::new(),
            hist_speed: Vec::new(),
        };
        sim.params = vec![
            Param::new("charge", "Charge q", 1.0, -3.0, 3.0, "×e",
                "Sign flips the bend direction: protons one way, electrons the other."),
            Param::new("mass", "Mass", 1.67e-27, 1.0e-31, 30e-27, "kg",
                "Proton 1.67e−27, electron 9.11e−31, alpha 6.65e−27 kg."),
            Param::new("b_field", "Magnetic field B", 0.5, -2.0, 2.0, "T",
                "Stronger field = tighter circle: r = mv/qB."),
            Param::new("speed", "Entry speed", 2.0e6, 0.1e6, 10e6, "m/s",
                "Speed across the field. Faster particles make wider arcs."),
            Param::new("field_width", "Field width", 4.0, 1.0, 12.0, "m",
                "The region where B ≠ 0. Outside it the particle flies straight."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    fn q_over_m(&self) -> f64 {
        self.get("charge") * E_CHARGE / self.get("mass").max(1e-40)
    }

    /// Cyclotron radius `r = mv / |qB|`, m.
    pub fn gyroradius(&self) -> f64 {
        let v = (self.state[2] * self.state[2] + self.state[3] * self.state[3]).sqrt();
        let qb = (self.get("charge") * E_CHARGE * self.get("b_field")).abs();
        if qb > 0.0 {
            self.get("mass") * v / qb
        } else {
            // q = 0 or B = 0: nothing bends the particle, so the "radius" is
            // unbounded. Sentinel instead of `inf`.
            1.0e18
        }
    }

    /// Cyclotron period `T = 2πm / |qB|`, s — independent of speed.
    pub fn period(&self) -> f64 {
        let qb = (self.get("charge") * E_CHARGE * self.get("b_field")).abs();
        if qb > 0.0 {
            std::f64::consts::TAU * self.get("mass") / qb
        } else {
            1.0e18
        }
    }

    /// True while inside the magnetic field region.
    fn in_field(&self) -> bool {
        self.state[0] >= 0.0 && self.state[0] <= self.get("field_width")
    }
}

impl Default for MagneticDeflection {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for MagneticDeflection {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "magnetic-deflection",
            title: "Magnetic deflection",
            topic: "Electricity",
            summary: "A charge crossing a uniform B field: it bends into a circle and never speeds up.",
            equations: "F = qv × B   ·   r = mv/|qB|   ·   T = 2πm/|qB|   ·   W = F·s·cos90° = 0",
            takeaways: &[
                "The magnetic force is always perpendicular to v, so it does ZERO work.",
                "Speed is constant; only the direction changes — compare with the electric circuit.",
                "Heavier particles make wider circles: r ∝ m.",
                "The period does not depend on speed — the basis of the cyclotron.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        // Enter from the left, moving +x, at the configured speed.
        let v = self.get("speed");
        self.state = [0.0, 0.0, v, 0.0];
        self.t = 0.0;
        self.path = vec![Vec2::new(0.0, 0.0)];
        self.travelled = 0.0;
        self.hist_t.clear();
        self.hist_speed.clear();
    }

    fn step(&mut self, dt: f64) {
        // Outside the field: straight-line drift.
        //
        // Inside: the exact solution of dv/dt = ω(−v_y, v_x) is a pure
        // rotation of the velocity by θ = ω·dt, with the position following
        // in closed form. Using it instead of a general integrator matters
        // here: cyclotron frequencies are ~10⁷ rad/s, so any explicit
        // scheme would need dt ≪ 10⁻⁷ s to stay stable — and would still
        // bleed energy. The exact map is stable at any dt and preserves the
        // speed to machine precision, which is precisely the lesson.
        if self.in_field() {
            let omega = self.q_over_m() * self.get("b_field");
            let theta = omega * dt;
            let (s, c) = (theta.sin(), theta.cos());
            let (vx, vy) = (self.state[2], self.state[3]);

            let (x, y) = (self.state[0], self.state[1]);
            if omega.abs() > 1e-12 {
                self.state[0] = x + (vx * s + vy * (c - 1.0)) / omega;
                self.state[1] = y + (vy * s + vx * (1.0 - c)) / omega;
            } else {
                // B = 0 (or q = 0): no force at all.
                self.state[0] += vx * dt;
                self.state[1] += vy * dt;
            }
            self.state[2] = vx * c - vy * s;
            self.state[3] = vx * s + vy * c;
        } else {
            self.state[0] += self.state[2] * dt;
            self.state[1] += self.state[3] * dt;
        }
        self.t += dt;

        let after = Vec2::new(self.state[0], self.state[1]);
        self.travelled += (after - self.path.last().copied().unwrap_or(after)).length();

        self.path.push(after);
        if self.path.len() > 8000 {
            self.path.drain(0..2000);
        }

        let speed = (self.state[2] * self.state[2] + self.state[3] * self.state[3]).sqrt();
        self.hist_t.push(self.t);
        self.hist_speed.push(speed);
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_speed.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let speed =
            (self.state[2] * self.state[2] + self.state[3] * self.state[3]).sqrt();
        let m = self.get("mass");
        let b = self.get("b_field");
        let q = self.get("charge") * E_CHARGE;
        let ke = 0.5 * m * speed * speed;
        let ke_mev = ke / E_CHARGE / 1e6;

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Position x", self.state[0], "m"),
            Readout::new("Position y", self.state[1], "m"),
            Readout::new("Speed", speed, "m/s"),
            Readout::new("Speed (initial)", self.get("speed"), "m/s"),
            Readout::new(
                "Speed change",
                speed - self.get("speed"),
                "m/s (should be 0)",
            ),
            Readout::new("Kinetic energy", ke_mev, "MeV"),
            Readout::new("Gyroradius r", self.gyroradius(), "m"),
            Readout::new("Gyroradius (theory mv/qB)", {
                let qb = (q * b).abs();
                if qb > 0.0 { m * self.get("speed") / qb } else { 1.0e18 }
            }, "m"),
            Readout::new("Cyclotron period T", self.period(), "s"),
            Readout::new("Cyclotron frequency", 1.0 / self.period(), "Hz"),
            Readout::new("In field?", if self.in_field() { 1.0 } else { 0.0 }, "1=yes"),
            Readout::new("Path length", self.travelled, "m"),
            Readout::new("Deflection y", self.state[1], "m"),
        ];

        Observation {
            readouts,
            series: vec![("speed".into(), self.hist_speed.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let w = self.get("field_width");
        let mut out = vec![
            // The field region (a slab).
            BodyView::Line {
                a: Vec2::new(0.0, -4.0),
                b: Vec2::new(0.0, 4.0),
                width: 0.14,
                label: "field edge",
            },
            BodyView::Line {
                a: Vec2::new(w, -4.0),
                b: Vec2::new(w, 4.0),
                width: 0.14,
                label: "field edge",
            },
            // Trajectory.
            BodyView::Path {
                points: self.path.clone(),
                label: "path",
            },
            // The particle.
            BodyView::Circle {
                centre: Vec2::new(self.state[0], self.state[1]),
                radius: 0.22,
                label: "charge",
            },
            // Velocity vector.
            BodyView::Line {
                a: Vec2::new(self.state[0], self.state[1]),
                b: Vec2::new(
                    self.state[0] + self.state[2] * 3e-7,
                    self.state[1] + self.state[3] * 3e-7,
                ),
                width: 0.16,
                label: "velocity",
            },
        ];
        // B-field direction markers (dots = out of screen, crosses = in).
        for i in 0..5 {
            let x = w * (i as f64 + 0.5) / 5.0;
            for j in -1..=1 {
                out.push(BodyView::Point {
                    position: Vec2::new(x, j as f64 * 2.0),
                    label: "B",
                });
            }
        }
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let extent = self.gyroradius().min(20.0).max(4.0);
        (
            Vec2::new(-3.0, -extent),
            Vec2::new(self.get("field_width") + extent, extent),
        )
    }

    fn time(&self) -> f64 {
        self.t
    }

    fn default_speed(&self) -> f64 {
        0.3
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-9;

    fn set<T: Sim>(sim: &mut T, key: &str, value: f64) {
        for p in sim.params() {
            if p.key == key {
                p.set(value);
            }
        }
    }

    // --- Circuits --------------------------------------------------------------

    #[test]
    fn series_resistances_add() {
        let mut sim = DcCircuit::new();
        set(&mut sim, "topology", 0.0);
        set(&mut sim, "r1", 10.0);
        set(&mut sim, "r2", 20.0);
        set(&mut sim, "r3", 30.0);
        assert!((sim.equivalent_resistance() - 60.0).abs() < EPS, "10+20+30");
    }

    #[test]
    fn parallel_resistances_share_the_load() {
        let mut sim = DcCircuit::new();
        set(&mut sim, "topology", 2.0);
        set(&mut sim, "r1", 6.0);
        set(&mut sim, "r2", 3.0);
        set(&mut sim, "r3", 2.0);
        // 1/R = 1/6 + 1/3 + 1/2 = 1 → R = 1 Ω.
        assert!((sim.equivalent_resistance() - 1.0).abs() < 1e-12, "R = {}", sim.equivalent_resistance());
    }

    #[test]
    fn ohms_law_holds_across_the_whole_circuit() {
        let mut sim = DcCircuit::new();
        set(&mut sim, "topology", 0.0);
        set(&mut sim, "voltage", 12.0);
        set(&mut sim, "r1", 4.0);
        set(&mut sim, "r2", 5.0);
        set(&mut sim, "r3", 3.0);
        set(&mut sim, "capacitance", 0.0); // resistive only
        sim.reset();
        sim.step(1.0 / 60.0);
        let i = sim.current();
        assert!((i - 12.0 / 12.0).abs() < EPS, "I = V/R = 1 A, got {i}");
    }

    #[test]
    fn capacitor_charges_exponentially_with_tau_rc() {
        let mut sim = DcCircuit::new();
        set(&mut sim, "topology", 0.0);
        set(&mut sim, "r1", 100.0);
        set(&mut sim, "r2", 0.0);
        set(&mut sim, "r3", 0.0);
        set(&mut sim, "capacitance", 0.1); // τ = 10 s
        set(&mut sim, "voltage", 10.0);
        sim.reset();

        assert!((sim.time_constant() - 10.0).abs() < EPS, "τ = RC = 10 s");

        // At t = τ the theory says V(1 − 1/e) ≈ 63.2%.
        for _ in 0..600 {
            sim.step(1.0 / 60.0); // 10 s total
        }
        let vc = sim.vc;
        let expected = 10.0 * (1.0 - (-1.0_f64).exp());
        assert!(
            (vc - expected).abs() / expected < 1e-6,
            "V(τ) = {vc}, expected {expected}"
        );
    }

    #[test]
    fn half_charge_takes_tau_ln2() {
        let mut sim = DcCircuit::new();
        set(&mut sim, "topology", 0.0);
        set(&mut sim, "r1", 10.0);
        set(&mut sim, "r2", 0.0);
        set(&mut sim, "r3", 0.0);
        set(&mut sim, "capacitance", 1.0); // τ = 10 s
        set(&mut sim, "voltage", 10.0);
        sim.reset();

        let half_time = 10.0 * std::f64::consts::LN_2;
        while sim.t < half_time {
            sim.step(1.0 / 1000.0);
        }
        let frac = sim.vc / 10.0;
        assert!(
            (frac - 0.5).abs() < 1e-3,
            "at τ ln2 the capacitor should be half charged: {frac}"
        );
    }

    #[test]
    fn current_starts_at_v_over_r_and_decays_to_zero() {
        let mut sim = DcCircuit::new();
        set(&mut sim, "topology", 0.0);
        set(&mut sim, "r1", 10.0);
        set(&mut sim, "r2", 0.0);
        set(&mut sim, "r3", 0.0);
        set(&mut sim, "capacitance", 0.1);
        set(&mut sim, "voltage", 20.0);
        sim.reset();

        let i0 = sim.current();
        assert!((i0 - 2.0).abs() < EPS, "I(0) = V/R = 2 A, got {i0}");

        for _ in 0..3600 {
            sim.step(1.0 / 60.0); // a minute — many τ
        }
        // Fully charged: Vc has converged to the battery voltage.
        assert!(
            (20.0 - sim.vc).abs() < 1e-6,
            "should be fully charged: Vc = {}",
            sim.vc
        );
        assert!(sim.current().abs() < 1e-6, "current should have died out");
    }

    #[test]
    fn opening_the_switch_freezes_the_charge() {
        let mut sim = DcCircuit::new();
        set(&mut sim, "topology", 0.0);
        set(&mut sim, "r1", 10.0);
        set(&mut sim, "r2", 0.0);
        set(&mut sim, "r3", 0.0);
        set(&mut sim, "capacitance", 0.2);
        set(&mut sim, "switch", 1.0);
        sim.reset();
        for _ in 0..600 {
            sim.step(1.0 / 60.0);
        }
        let held = sim.vc;
        assert!(held > 5.0, "should be partly charged: {held}");

        set(&mut sim, "switch", 0.0);
        for _ in 0..600 {
            sim.step(1.0 / 60.0);
        }
        assert!((sim.vc - held).abs() < 1e-12, "open switch must hold Vc");
        assert!(sim.current().abs() < EPS);
    }

    #[test]
    fn kvl_loop_sums_to_zero() {
        let mut sim = DcCircuit::new();
        set(&mut sim, "topology", 0.0);
        set(&mut sim, "capacitance", 0.05);
        sim.reset();
        for _ in 0..120 {
            sim.step(1.0 / 60.0);
            let obs = sim.observe();
            let loop_check = obs.readout("Voltage loop check").expect("present");
            assert!(loop_check.abs() < 1e-9, "KVL violated by {loop_check} V");
        }
    }

    // --- Magnetic deflection ----------------------------------------------------

    #[test]
    fn gyroradius_is_mv_over_qb() {
        let mut sim = MagneticDeflection::new();
        set(&mut sim, "charge", 1.0);
        set(&mut sim, "mass", 1.67e-27);
        set(&mut sim, "b_field", 0.5);
        set(&mut sim, "speed", 2.0e6);
        sim.reset();
        let expected = 1.67e-27 * 2.0e6 / (E_CHARGE * 0.5);
        let r = sim.gyroradius();
        assert!(
            (r - expected).abs() / expected < 1e-12,
            "r = {r}, expected {expected}"
        );
        assert!(r > 0.04 && r < 0.06, "proton at 0.5 T should curl in ~5 cm, got {r} m");
    }

    #[test]
    fn the_period_does_not_depend_on_speed() {
        let t_for = |speed: f64| {
            let mut s = MagneticDeflection::new();
            set(&mut s, "speed", speed);
            s.reset();
            s.period()
        };
        let slow = t_for(1.0e6);
        let fast = t_for(9.0e6);
        assert!((slow - fast).abs() / slow < 1e-12, "T must be speed-independent");
        // T = 2πm/qB.
        let expected = std::f64::consts::TAU * 1.67e-27 / (E_CHARGE * 0.5);
        assert!((slow - expected).abs() / expected < 1e-12);
    }

    #[test]
    fn magnetic_force_does_no_work_speed_is_constant() {
        let mut sim = MagneticDeflection::new();
        set(&mut sim, "speed", 3.0e6);
        set(&mut sim, "field_width", 4.0);
        sim.reset();
        let v0 = sim.get("speed");
        for _ in 0..2400 {
            sim.step(1.0 / 1200.0);
        }
        let speed = (sim.state[2] * sim.state[2] + sim.state[3] * sim.state[3]).sqrt();
        assert!(
            ((speed - v0) / v0).abs() < 1e-9,
            "speed must not change: {v0} → {speed}"
        );
    }

    #[test]
    fn flipping_the_charge_flips_the_bend() {
        // Run each particle through exactly a quarter turn, so it lands at
        // y = ±r regardless of how the final phase lines up.
        let bend = |charge: f64| {
            let mut s = MagneticDeflection::new();
            set(&mut s, "charge", charge);
            set(&mut s, "field_width", 4.0);
            s.reset();
            let quarter = s.period() * 0.25;
            let steps = 2000;
            for _ in 0..steps {
                s.step(quarter / steps as f64);
            }
            s.state[1]
        };
        let up = bend(1.0);
        let down = bend(-1.0);
        assert!(up * down < 0.0, "opposite charges must bend opposite ways: {up} vs {down}");
        assert!(up.abs() > 1e-6 && down.abs() > 1e-6, "both should actually bend");
        // Each should have landed at exactly one gyroradius.
        let r = 1.67e-27 * 2.0e6 / (E_CHARGE * 0.5);
        assert!((up - r).abs() / r < 1e-6, "up = {up}, expected r = {r}");
        assert!((down + r).abs() / r < 1e-6, "down = {down}, expected −r = {}", -r);
    }

    #[test]
    fn heavier_particles_make_wider_arcs() {
        let radius = |mass: f64| {
            let mut s = MagneticDeflection::new();
            set(&mut s, "mass", mass);
            s.reset();
            s.gyroradius()
        };
        let light = radius(1.0e-27);
        let heavy = radius(4.0e-27);
        assert!((heavy / light - 4.0).abs() < 1e-9, "r ∝ m: {heavy} vs {light}");
    }

    #[test]
    fn the_particle_actually_travels_along_a_circle_inside_the_field() {
        let mut sim = MagneticDeflection::new();
        set(&mut sim, "field_width", 30.0); // wide enough that we stay inside
        set(&mut sim, "speed", 2.0e6);
        sim.reset();
        let r = sim.gyroradius();
        let period = sim.period();

        // Follow the particle for a quarter period — by then it has swept a
        // clean 90° of the circle without ever leaving the field.
        let quarter = period * 0.25;
        let steps = 4000;
        for _ in 0..steps {
            sim.step(quarter / steps as f64);
            // Guiding centre for a +x entry bends toward +y: centre = (0, r).
            let dx = sim.state[0];
            let dy = sim.state[1] - r;
            let dist = (dx * dx + dy * dy).sqrt();
            assert!(
                (dist - r).abs() / r < 0.02,
                "left the circular orbit: distance {dist} vs r {r}"
            );
        }
        // It should have moved up and to the right by ~r each.
        assert!(sim.state[0] > 0.5 * r, "should have moved right");
        assert!(sim.state[1] > 0.5 * r, "should have moved up");
    }

    #[test]
    fn everything_stays_finite() {
        let mut sim = MagneticDeflection::new();
        sim.reset();
        for _ in 0..300 {
            sim.step(1.0 / 60.0);
        }
        for readout in &sim.observe().readouts {
            assert!(readout.value.is_finite(), "{} = {}", readout.label, readout.value);
        }
        let mut circuit = DcCircuit::new();
        circuit.reset();
        for _ in 0..300 {
            circuit.step(1.0 / 60.0);
        }
        for readout in &circuit.observe().readouts {
            // τ is legitimately infinite with C = 0; skip that one.
            if readout.label == "Time constant τ" {
                continue;
            }
            assert!(readout.value.is_finite(), "{} = {}", readout.label, readout.value);
        }
    }

    #[test]
    fn elementary_charge_is_exact_by_definition() {
        assert!((E_CHARGE - 1.602_176_634e-19).abs() < 1e-35);
    }
}
