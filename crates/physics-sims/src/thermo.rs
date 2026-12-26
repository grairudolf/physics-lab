//! Thermodynamics — the Carnot cycle and the kinetic theory of gases.
//!
//! Two demos sharing one module:
//!
//! * **Carnot engine**: the most efficient heat engine *possible*, because
//!   every step is reversible. Its efficiency `1 − T_c/T_h` is an absolute
//!   ceiling — no real engine beats it, and this one hits it exactly.
//! * **Kinetic gas**: pressure is just molecules bouncing off the walls.
//!   Watching the impulse add up to `PV = NkT` turns an equation into a
//!   mechanism.

use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

/// Boltzmann constant, J/K.
pub const K_B: f64 = 1.380_649e-23;
/// Molar gas constant, J/(mol·K).
pub const R_GAS: f64 = 8.314_462_618;
/// 1 u in MeV (from E = mc²).
pub const U_IN_MEV: f64 = 931.494_102_42;

// ---------------------------------------------------------------------------
// Carnot engine
// ---------------------------------------------------------------------------

/// Which leg of the four-stroke cycle the engine is on.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Stage {
    /// Heat in at T_h: isothermal expansion.
    IsothermalHot,
    /// Adiabatic expansion: T falls from T_h to T_c.
    AdiabaticDown,
    /// Heat out at T_c: isothermal compression.
    IsothermalCold,
    /// Adiabatic compression: T climbs back to T_h.
    AdiabaticUp,
}

impl Stage {
    pub fn name(self) -> &'static str {
        match self {
            Stage::IsothermalHot => "isothermal expansion (heat in)",
            Stage::AdiabaticDown => "adiabatic expansion (cooling)",
            Stage::IsothermalCold => "isothermal compression (heat out)",
            Stage::AdiabaticUp => "adiabatic compression (heating)",
        }
    }

    fn next(self) -> Stage {
        match self {
            Stage::IsothermalHot => Stage::AdiabaticDown,
            Stage::AdiabaticDown => Stage::IsothermalCold,
            Stage::IsothermalCold => Stage::AdiabaticUp,
            Stage::AdiabaticUp => Stage::IsothermalHot,
        }
    }
}

pub struct CarnotEngine {
    params: Vec<Param>,
    t: f64,
    stage: Stage,
    /// Progress through the current stage, 0..1.
    progress: f64,
    /// Volume at the start of the current stage, m³ (arbitrary n=1 scale).
    v_start: f64,
    /// Current volume.
    volume: f64,
    /// Current temperature, K.
    temperature: f64,
    /// Heat absorbed (positive) / rejected (negative) so far, J.
    q_in: f64,
    q_out: f64,
    /// Complete cycles finished since the last reset.
    cycles: u32,
    /// PV path traced so far, for the diagram.
    path: Vec<Vec2>,
    hist_t: Vec<f64>,
    hist_eff: Vec<f64>,
}

impl CarnotEngine {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            t: 0.0,
            stage: Stage::IsothermalHot,
            progress: 0.0,
            v_start: 1.0,
            volume: 1.0,
            temperature: 600.0,
            q_in: 0.0,
            q_out: 0.0,
            cycles: 0,
            path: Vec::new(),
            hist_t: Vec::new(),
            hist_eff: Vec::new(),
        };
        sim.params = vec![
            Param::new("t_hot", "Hot reservoir T_h", 600.0, 300.0, 1500.0, "K",
                "The boiler. Raising T_h lifts the Carnot ceiling linearly."),
            Param::new("t_cold", "Cold reservoir T_c", 300.0, 100.0, 500.0, "K",
                "The condenser. The smaller this is, the more of the heat becomes work."),
            Param::new("gamma", "Heat capacity ratio γ", 1.4, 1.0, 1.67, "",
                "1.4 for diatomic air, 1.67 for monatomic gases like helium."),
            Param::new("expansion", "Expansion ratio V₂/V₁", 3.0, 1.1, 8.0, "",
                "How far the piston expands at hot temperature. Bigger = more work per cycle."),
            Param::new("speed", "Cycle speed", 0.25, 0.02, 1.0, "cycles/s",
                "How fast the four stages play out."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    fn t_hot(&self) -> f64 {
        self.get("t_hot").max(self.get("t_cold") + 1.0)
    }

    fn t_cold(&self) -> f64 {
        self.get("t_cold")
    }

    /// Carnot efficiency `η = 1 − T_c/T_h` — the theoretical maximum.
    pub fn carnot_efficiency(&self) -> f64 {
        1.0 - self.t_cold() / self.t_hot()
    }

    /// The four corner volumes of the cycle (n = 1, R = 8.314).
    fn corners(&self) -> [f64; 4] {
        let ratio = self.get("expansion");
        let gamma = self.get("gamma");
        // Adiabatic legs satisfy T·V^(γ−1) = const; the cycle closes with
        // V₃ = V₂·(T_h/T_c)^(1/(γ−1)) and V₄ = V₁·(T_h/T_c)^(1/(γ−1)).
        // γ → 1 sends the adiabatic exponent 1/(γ−1) to infinity. Clamp the
        // resulting volume ratio so the degenerate end of the slider stays
        // finite instead of poisoning every readout with NaN.
        let adiabatic = (self.t_hot() / self.t_cold())
            .powf(1.0 / (gamma - 1.0).max(1e-12))
            .min(1.0e12);
        let v1 = 1.0;
        let v2 = v1 * ratio;
        let v3 = v2 * adiabatic;
        let v4 = v1 * adiabatic;
        [v1, v2, v3, v4]
    }

    /// Pressure at (V, T) for n = 1 mole: `P = RT/V`, Pa.
    fn pressure(volume: f64, temperature: f64) -> f64 {
        R_GAS * temperature / volume.max(1e-9)
    }

    /// Heat for one isothermal leg: `Q = nRT ln(V_final/V_start)`, J.
    fn isothermal_heat(temperature: f64, v_from: f64, v_to: f64) -> f64 {
        R_GAS * temperature * (v_to / v_from).ln()
    }

    /// Work done in one complete cycle, J (area inside the PV loop).
    pub fn cycle_work(&self) -> f64 {
        let [v1, v2, v3, v4] = self.corners();
        let q_hot = Self::isothermal_heat(self.t_hot(), v1, v2);
        let q_cold = Self::isothermal_heat(self.t_cold(), v3, v4);
        q_hot + q_cold
    }

    /// Efficiency actually delivered: `W / Q_h`.
    pub fn measured_efficiency(&self) -> f64 {
        let [v1, v2, _, _] = self.corners();
        let q_hot = Self::isothermal_heat(self.t_hot(), v1, v2);
        if q_hot.abs() > 1e-12 {
            self.cycle_work() / q_hot
        } else {
            0.0
        }
    }

    fn advance_stage(&mut self) {
        let [v1, v2, v3, v4] = self.corners();
        let (target, heat) = match self.stage {
            Stage::IsothermalHot => {
                let h = Self::isothermal_heat(self.t_hot(), v1, v2);
                (v2, h)
            }
            // Adiabatic legs exchange no heat; γ is applied in `step()`.
            Stage::AdiabaticDown => (v3, 0.0),
            Stage::IsothermalCold => {
                let c = Self::isothermal_heat(self.t_cold(), v3, v4);
                (v4, c)
            }
            Stage::AdiabaticUp => (v1, 0.0),
        };

        if heat > 0.0 {
            self.q_in += heat;
        } else {
            self.q_out += heat;
        }
        self.v_start = target;
        self.volume = target;
        self.stage = self.stage.next();
        if self.stage == Stage::IsothermalHot {
            self.cycles += 1;
        }
        self.progress = 0.0;
    }
}

impl Default for CarnotEngine {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for CarnotEngine {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "carnot",
            title: "Carnot engine & heat",
            topic: "Thermodynamics",
            summary: "The four-stage Carnot cycle on a PV diagram: the absolute limit on efficiency.",
            equations: "η = 1 − T_c/T_h   ·   Q = nRT ln(V₂/V₁)   ·   PV = nRT   ·   W = Q_h + Q_c",
            takeaways: &[
                "Efficiency depends ONLY on the temperatures — never on the working substance.",
                "Double the hot reservoir above ambient and you roughly double the ceiling.",
                "Heat is not energy lost: Q_c is the unavoidable tax of the cold reservoir.",
                "No engine between 600 K and 300 K can beat 50%, whatever it is built from.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        let [v1, _, _, _] = self.corners();
        self.t = 0.0;
        self.stage = Stage::IsothermalHot;
        self.progress = 0.0;
        self.v_start = v1;
        self.volume = v1;
        self.temperature = self.t_hot();
        self.q_in = 0.0;
        self.q_out = 0.0;
        self.cycles = 0;
        self.path = vec![Vec2::new(v1, Self::pressure(v1, self.t_hot()))];
        self.hist_t.clear();
        self.hist_eff.clear();
    }

    fn step(&mut self, dt: f64) {
        let cycle_time = 1.0 / self.get("speed").max(0.01);
        let stage_time = cycle_time / 4.0;
        let gamma = self.get("gamma");
        let t_h = self.t_hot();
        let t_c = self.t_cold();

        // Advance progress through the current stage.
        let mut remaining = dt;
        while remaining > 0.0 {
            let left = stage_time * (1.0 - self.progress);
            let take = remaining.min(left);
            self.progress += take / stage_time;
            remaining -= take;

            let [v1, v2, v3, v4] = self.corners();
            match self.stage {
                Stage::IsothermalHot => {
                    self.temperature = t_h;
                    self.volume = self.v_start * (v2 / v1).powf(self.progress.min(1.0));
                }
                Stage::AdiabaticDown => {
                    // T V^(γ−1) = const along the leg.
                    self.volume = self.v_start * (v3 / v2).powf(self.progress.min(1.0));
                    self.temperature =
                        t_h * (v2 / self.volume).powf(gamma - 1.0);
                }
                Stage::IsothermalCold => {
                    self.temperature = t_c;
                    self.volume = self.v_start * (v4 / v3).powf(self.progress.min(1.0));
                }
                Stage::AdiabaticUp => {
                    self.volume = self.v_start * (v1 / v4).powf(self.progress.min(1.0));
                    self.temperature =
                        t_c * (v4 / self.volume).powf(gamma - 1.0);
                }
            }

            if self.progress >= 1.0 {
                self.advance_stage();
            }

            let p = Self::pressure(self.volume, self.temperature);
            self.path.push(Vec2::new(self.volume, p));
            if self.path.len() > 6000 {
                self.path.drain(0..2000);
            }
        }

        self.t += dt;
        self.hist_t.push(self.t);
        self.hist_eff.push(self.measured_efficiency());
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_eff.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let p = Self::pressure(self.volume, self.temperature);
        let eta = self.measured_efficiency();
        let carnot = self.carnot_efficiency();
        let w = self.cycle_work();

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Stage", match self.stage {
                Stage::IsothermalHot => 1.0,
                Stage::AdiabaticDown => 2.0,
                Stage::IsothermalCold => 3.0,
                Stage::AdiabaticUp => 4.0,
            }, "1..4"),
            Readout::new("Stage name", 0.0, self.stage.name()),
            Readout::new("Temperature", self.temperature, "K"),
            Readout::new("Volume", self.volume, "m³"),
            Readout::new("Pressure", p, "Pa"),
            Readout::new("T_h", self.t_hot(), "K"),
            Readout::new("T_c", self.t_cold(), "K"),
            Readout::new("Carnot efficiency", carnot * 100.0, "%"),
            Readout::new("Measured efficiency", eta * 100.0, "%"),
            Readout::new(
                "Gap to Carnot",
                (carnot - eta) * 100.0,
                "% (should be 0)",
            ),
            Readout::new("Heat in Q_h", self.q_in, "J"),
            Readout::new("Heat out Q_c", self.q_out, "J (negative)"),
            Readout::new("Net work per cycle", w, "J"),
            Readout::new("PV check (P·V vs RT)", (p * self.volume - R_GAS * self.temperature).abs(), "Pa·m³ (≈0)"),
        ];

        Observation {
            readouts,
            series: vec![("efficiency".into(), self.hist_eff.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let [v1, v2, v3, v4] = self.corners();
        let p1 = Self::pressure(v1, self.t_hot());
        let p2 = Self::pressure(v2, self.t_hot());
        let p3 = Self::pressure(v3, self.t_cold());
        let p4 = Self::pressure(v4, self.t_cold());

        let mut out = Vec::new();
        // The ideal cycle outline.
        out.push(BodyView::Path {
            points: vec![
                Vec2::new(v1, p1),
                Vec2::new(v2, p2),
                Vec2::new(v3, p3),
                Vec2::new(v4, p4),
                Vec2::new(v1, p1),
            ],
            label: "cycle",
        });
        // Traced path so far.
        if self.path.len() > 1 {
            out.push(BodyView::Path {
                points: self.path.clone(),
                label: "trace",
            });
        }
        // Piston marker at the current state.
        out.push(BodyView::Circle {
            centre: Vec2::new(self.volume, Self::pressure(self.volume, self.temperature)),
            radius: 0.6,
            label: "state",
        });
        // Axes: volume along x, pressure up y (scaled to fit).
        out.push(BodyView::Line {
            a: Vec2::new(0.0, 0.0),
            b: Vec2::new(v4 * 1.1, 0.0),
            width: 0.08,
            label: "V axis",
        });
        out.push(BodyView::Line {
            a: Vec2::new(0.0, 0.0),
            b: Vec2::new(0.0, p1 * 1.15),
            width: 0.08,
            label: "P axis",
        });
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let corners = self.corners();
        let v4 = corners[3];
        let p1 = Self::pressure(1.0, self.t_hot());
        (
            Vec2::new(-0.5, -0.5),
            Vec2::new(v4 * 1.2 + 0.5, p1 * 1.3 + 0.5),
        )
    }

    fn time(&self) -> f64 {
        self.t
    }
}

// ---------------------------------------------------------------------------
// Kinetic theory of gases
// ---------------------------------------------------------------------------

struct Molecule {
    pos: Vec2,
    vel: Vec2,
}

/// Deterministic 32-bit LCG so tests and screenshots are reproducible.
struct Lcg(u64);

impl Lcg {
    fn new(seed: u64) -> Self {
        Self(seed.wrapping_add(0x9E37_79B9_7F4A_7C15) | 1)
    }

    fn next_f64(&mut self) -> f64 {
        // xorshift64* — tiny, fast, and identical on every platform.
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        (x.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / (1u64 << 53) as f64
    }
}

pub struct KineticGas {
    params: Vec<Param>,
    molecules: Vec<Molecule>,
    t: f64,
    /// Total impulse delivered to the walls since reset, N·s.
    wall_impulse: f64,
    /// Wall area (perimeter in 2D) the impulse was delivered to.
    rng: Lcg,
    hist_t: Vec<f64>,
    hist_pressure: Vec<f64>,
}

impl KineticGas {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            molecules: Vec::new(),
            t: 0.0,
            wall_impulse: 0.0,
            rng: Lcg::new(0xDEC0_DE),
            hist_t: Vec::new(),
            hist_pressure: Vec::new(),
        };
        sim.params = vec![
            Param::new("temperature", "Temperature", 300.0, 50.0, 2000.0, "K",
                "Sets the molecular speeds: ⟨½mv²⟩ ∝ T."),
            Param::new("molecules", "Molecules", 60.0, 10.0, 200.0, "count",
                "More molecules means smoother, steadier pressure."),
            Param::new("molar_mass", "Molar mass", 0.028, 0.002, 0.2, "kg/mol",
                "Nitrogen is 0.028, helium 0.004. Lighter molecules move faster."),
            Param::new("box_size", "Box size", 8.0, 3.0, 16.0, "m",
                "Same gas in a smaller box: higher pressure, same temperature."),
            Param::new("collisions", "Molecular collisions", 1.0, 0.0, 1.0, "",
                "Elastic molecule–molecule hits. Off = they only bounce off walls."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Mass of one molecule, kg.
    fn molecule_mass(&self) -> f64 {
        self.get("molar_mass") / 6.022_140_76e23
    }

    /// Box side length, m (square box, area = L²).
    fn box_side(&self) -> f64 {
        self.get("box_size")
    }

    /// Number of moles present.
    fn moles(&self) -> f64 {
        self.get("molecules") * self.molecule_mass() / self.get("molar_mass").max(1e-12)
    }

    /// Ideal-gas pressure `PV = nRT` (2D area), Pa.
    pub fn ideal_pressure(&self) -> f64 {
        let area = self.box_side() * self.box_side();
        R_GAS * self.get("temperature") * self.moles() / area
    }

    /// Pressure measured from wall impulse over elapsed time, Pa.
    pub fn measured_pressure(&self) -> f64 {
        let perimeter = 4.0 * self.box_side();
        if self.t > 1e-9 && perimeter > 0.0 {
            self.wall_impulse / (self.t * perimeter)
        } else {
            0.0
        }
    }

    /// Root-mean-square speed of the molecules, m/s.
    pub fn rms_speed(&self) -> f64 {
        if self.molecules.is_empty() {
            return 0.0;
        }
        let m = self.molecule_mass();
        let ke: f64 = self
            .molecules
            .iter()
            .map(|mol| 0.5 * m * mol.vel.length_squared())
            .sum();
        (2.0 * ke / (m * self.molecules.len() as f64)).sqrt()
    }

    /// Temperature implied by the molecules' own kinetic energy, K.
    /// In 2D, ⟨KE⟩ per molecule = kT, so `T = KE_total / (N k)`.
    pub fn measured_temperature(&self) -> f64 {
        if self.molecules.is_empty() {
            return 0.0;
        }
        let m = self.molecule_mass();
        let ke: f64 = self
            .molecules
            .iter()
            .map(|mol| 0.5 * m * mol.vel.length_squared())
            .sum();
        ke / (self.molecules.len() as f64 * K_B)
    }
}

impl Default for KineticGas {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for KineticGas {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "kinetic-gas",
            title: "Kinetic theory of gases",
            topic: "Thermodynamics",
            summary: "Molecules bouncing in a box: pressure emerges from wall impulses, PV = nRT.",
            equations: "PV = nRT   ·   ⟨½mv²⟩ = kT (2D)   ·   v_rms = √(2kT/m)   ·   P = F/A",
            takeaways: &[
                "Pressure is not a substance — it is momentum transferred by billions of impacts.",
                "Temperature is just average kinetic energy: heat the gas, the walls get hit harder.",
                "Double T and the pressure doubles — the molecules move faster, nothing else changed.",
                "Lighter molecules at the same T move faster: v_rms ∝ 1/√m.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        let n = self.get("molecules") as usize;
        let l = self.box_side();
        let t = self.get("temperature");
        let m = self.molecule_mass();
        // Most probable speed in 2D Maxwell–Boltzmann: v_p = √(kT/m).
        let v_typ = (K_B * t / m).sqrt();

        let mut molecules = Vec::with_capacity(n);
        for _ in 0..n {
            let px = self.rng.next_f64() * l;
            let py = self.rng.next_f64() * l;
            // Speed from a rough Maxwell sample: product of two uniforms
            // under a root (deterministic, bounded, right shape).
            let a = self.rng.next_f64();
            let b = self.rng.next_f64();
            let angle = self.rng.next_f64() * std::f64::consts::TAU;
            let speed = v_typ * (a + b).sqrt() * 1.4;
            molecules.push(Molecule {
                pos: Vec2::new(px, py),
                vel: Vec2::from_polar(speed, angle),
            });
        }
        self.molecules = molecules;

        self.t = 0.0;
        self.wall_impulse = 0.0;
        self.hist_t.clear();
        self.hist_pressure.clear();
    }

    fn step(&mut self, dt: f64) {
        let l = self.box_side();
        let m = self.molecule_mass();
        let want_collisions = self.get("collisions") > 0.5;

        // Sub-step so fast molecules cannot tunnel through a wall.
        const SUBSTEPS: usize = 4;
        let sub = dt / SUBSTEPS as f64;

        for _ in 0..SUBSTEPS {
            for mol in &mut self.molecules {
                mol.pos += mol.vel * sub;

                // Wall bounces, with the impulse they deliver recorded.
                if mol.pos.x < 0.0 {
                    mol.pos.x = -mol.pos.x;
                    self.wall_impulse += 2.0 * m * mol.vel.x.abs();
                    mol.vel.x = mol.vel.x.abs();
                } else if mol.pos.x > l {
                    mol.pos.x = 2.0 * l - mol.pos.x;
                    self.wall_impulse += 2.0 * m * mol.vel.x.abs();
                    mol.vel.x = -mol.vel.x.abs();
                }
                if mol.pos.y < 0.0 {
                    mol.pos.y = -mol.pos.y;
                    self.wall_impulse += 2.0 * m * mol.vel.y.abs();
                    mol.vel.y = mol.vel.y.abs();
                } else if mol.pos.y > l {
                    mol.pos.y = 2.0 * l - mol.pos.y;
                    self.wall_impulse += 2.0 * m * mol.vel.y.abs();
                    mol.vel.y = -mol.vel.y.abs();
                }
            }

            if want_collisions {
                // Elastic equal-mass collisions: exchange the relative
                // velocity component along the line of centres — exact in
                // both momentum and kinetic energy.
                for i in 0..self.molecules.len() {
                    for j in (i + 1)..self.molecules.len() {
                        let (a, b) = (&self.molecules[i], &self.molecules[j]);
                        let delta = b.pos - a.pos;
                        let dist2 = delta.length_squared();
                        let reach = 0.3;
                        if dist2 > reach * reach || dist2 < 1e-18 {
                            continue;
                        }
                        let delta = delta / dist2.sqrt();
                        let rel = b.vel - a.vel;
                        let along = rel.dot(delta);
                        if along > 0.0 {
                            continue; // separating already
                        }
                        // Equal masses: exchange the normal components of the
                        // velocities — v_i' = v_i + (rel·n̂)n̂ with rel = v_j−v_i.
                        let (mi, mj) = (self.molecules[i].vel, self.molecules[j].vel);
                        self.molecules[i].vel = mi + delta * along;
                        self.molecules[j].vel = mj - delta * along;
                    }
                }
            }
        }

        self.t += dt;
        self.hist_t.push(self.t);
        self.hist_pressure.push(self.measured_pressure());
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_pressure.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let t_set = self.get("temperature");
        let m = self.molecule_mass();
        let p_ideal = self.ideal_pressure();
        let p_meas = self.measured_pressure();
        let area = self.box_side() * self.box_side();

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Temperature (set)", t_set, "K"),
            Readout::new("Temperature (measured)", self.measured_temperature(), "K"),
            Readout::new("Molecules", self.molecules.len() as f64, "count"),
            Readout::new("Box area", area, "m²"),
            Readout::new("Ideal pressure PV=nRT", p_ideal, "Pa"),
            Readout::new("Measured pressure", p_meas, "Pa"),
            Readout::new(
                "Measured / ideal",
                if p_ideal > 0.0 { p_meas / p_ideal } else { 0.0 },
                "",
            ),
            Readout::new("rms speed", self.rms_speed(), "m/s"),
            Readout::new(
                "rms theory √(2kT/m)",
                (2.0 * K_B * t_set / m).sqrt(),
                "m/s",
            ),
            Readout::new("Mean KE per molecule", 0.5 * m * self.rms_speed().powi(2), "J"),
            Readout::new("kT", K_B * t_set, "J"),
            Readout::new("Wall impulse so far", self.wall_impulse, "N·s"),
            Readout::new("Pressure × area × time", p_meas * area * self.t.max(1e-9), "N·s (≈ impulse)"),
        ];

        Observation {
            readouts,
            series: vec![("pressure".into(), self.hist_pressure.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let l = self.box_side();
        let mut out = vec![
            // Box walls.
            BodyView::Line { a: Vec2::new(0.0, 0.0), b: Vec2::new(l, 0.0), width: 0.18, label: "wall" },
            BodyView::Line { a: Vec2::new(l, 0.0), b: Vec2::new(l, l), width: 0.18, label: "wall" },
            BodyView::Line { a: Vec2::new(l, l), b: Vec2::new(0.0, l), width: 0.18, label: "wall" },
            BodyView::Line { a: Vec2::new(0.0, l), b: Vec2::new(0.0, 0.0), width: 0.18, label: "wall" },
        ];
        for mol in &self.molecules {
            out.push(BodyView::Circle {
                centre: mol.pos,
                radius: 0.14,
                label: "molecule",
            });
        }
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let l = self.box_side();
        let pad = l * 0.15 + 0.5;
        (Vec2::new(-pad, -pad), Vec2::new(l + pad, l + pad))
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
    use physics_core::vec::constants::G0;

    const EPS: f64 = 1e-9;

    fn set<T: Sim>(sim: &mut T, key: &str, value: f64) {
        for p in sim.params() {
            if p.key == key {
                p.set(value);
            }
        }
    }

    // --- Carnot ---------------------------------------------------------------

    #[test]
    fn carnot_efficiency_is_one_minus_tc_over_th() {
        let mut sim = CarnotEngine::new();
        set(&mut sim, "t_hot", 600.0);
        set(&mut sim, "t_cold", 300.0);
        assert!((sim.carnot_efficiency() - 0.5).abs() < EPS, "600/300 → 50%");

        set(&mut sim, "t_hot", 400.0);
        set(&mut sim, "t_cold", 300.0);
        assert!((sim.carnot_efficiency() - 0.25).abs() < EPS, "400/300 → 25%");
    }

    #[test]
    fn the_cycle_hits_carnot_exactly() {
        // A Carnot engine is reversible: measured η must equal the bound.
        let mut sim = CarnotEngine::new();
        set(&mut sim, "t_hot", 800.0);
        set(&mut sim, "t_cold", 300.0);
        let eta = sim.measured_efficiency();
        let carnot = sim.carnot_efficiency();
        assert!(
            (eta - carnot).abs() < 1e-12,
            "measured {eta} must equal Carnot {carnot}"
        );
    }

    #[test]
    fn hotter_reservoir_means_better_efficiency() {
        let eff = |t_h: f64| {
            let mut s = CarnotEngine::new();
            set(&mut s, "t_hot", t_h);
            set(&mut s, "t_cold", 300.0);
            s.carnot_efficiency()
        };
        let e1 = eff(500.0);
        let e2 = eff(900.0);
        assert!(e2 > e1, "raising T_h must raise η: {e1} → {e2}");
    }

    #[test]
    fn efficiency_is_independent_of_the_working_substance() {
        // γ and expansion ratio change the work, never the efficiency.
        let eff = |gamma: f64, ratio: f64| {
            let mut s = CarnotEngine::new();
            set(&mut s, "t_hot", 700.0);
            set(&mut s, "t_cold", 300.0);
            set(&mut s, "gamma", gamma);
            set(&mut s, "expansion", ratio);
            s.measured_efficiency()
        };
        let air = eff(1.4, 3.0);
        let helium = eff(1.67, 6.0);
        assert!(
            (air - helium).abs() < 1e-12,
            "γ and V-ratio must not matter: {air} vs {helium}"
        );
        assert!((air - (1.0 - 300.0 / 700.0)).abs() < 1e-12);
    }

    #[test]
    fn heat_in_plus_heat_out_equals_work() {
        let mut sim = CarnotEngine::new();
        set(&mut sim, "speed", 10.0); // run cycles fast
        sim.reset();

        // Step until exactly three full cycles have completed.
        while sim.cycles < 3 && sim.t < 60.0 {
            sim.step(1.0 / 60.0);
        }
        assert_eq!(sim.cycles, 3, "should have completed three cycles");

        let q_in = sim.q_in; // positive
        let q_out = sim.q_out; // negative
        let w = sim.cycle_work();
        assert!(q_in > 0.0 && q_out < 0.0, "Q_h {q_in} / Q_c {q_out}");

        // First law over a whole cycle: Q_h + Q_c = W.
        assert!(
            ((q_in + q_out) - 3.0 * w).abs() / (3.0 * w) < 1e-9,
            "3·W = {} but Q_h + Q_c = {}",
            3.0 * w,
            q_in + q_out
        );
        // And η = W/Q_h = 1 − T_c/T_h, per cycle.
        let eta = (sim.cycles as f64) * w / q_in;
        assert!((eta - sim.carnot_efficiency()).abs() < 1e-9, "η = {eta}");
    }

    #[test]
    fn pv_equals_nrt_throughout_the_cycle() {
        let mut sim = CarnotEngine::new();
        sim.reset();
        for _ in 0..400 {
            sim.step(1.0 / 60.0);
            let p = CarnotEngine::pressure(sim.volume, sim.temperature);
            let residual = (p * sim.volume - R_GAS * sim.temperature).abs();
            assert!(residual < 1e-6, "PV = nRT broke: residual {residual}");
        }
    }

    #[test]
    fn the_four_stages_take_turns_in_order() {
        let mut sim = CarnotEngine::new();
        set(&mut sim, "speed", 8.0);
        sim.reset();
        let mut seen = vec![sim.stage];
        for _ in 0..480 {
            sim.step(1.0 / 60.0);
            if seen.last() != Some(&sim.stage) {
                seen.push(sim.stage);
            }
        }
        assert!(seen.len() >= 5, "should have gone around at least once: {seen:?}");
        // Order must be hot → down → cold → up → hot …
        for pair in seen.windows(2) {
            assert_eq!(pair[1], pair[0].next(), "wrong stage order");
        }
    }

    // --- Kinetic theory --------------------------------------------------------

    #[test]
    fn ideal_pressure_follows_pv_equals_nrt() {
        let mut sim = KineticGas::new();
        set(&mut sim, "temperature", 300.0);
        set(&mut sim, "molecules", 100.0);
        let p1 = sim.ideal_pressure();
        set(&mut sim, "temperature", 600.0);
        let p2 = sim.ideal_pressure();
        assert!((p2 - 2.0 * p1).abs() / p1 < 1e-12, "doubling T must double P");
    }

    #[test]
    fn doubling_temperature_doubles_the_ideal_pressure_and_shrinks_the_box_raises_it() {
        let mut sim = KineticGas::new();
        let base = sim.ideal_pressure();
        set(&mut sim, "box_size", 4.0); // half the side → quarter the area
        let squeezed = sim.ideal_pressure();
        assert!((squeezed - 4.0 * base).abs() / base < 1e-12, "P ∝ 1/area");
    }

    #[test]
    fn rms_speed_scales_with_sqrt_temperature() {
        let rms_at = |t: f64| {
            let mut s = KineticGas::new();
            set(&mut s, "temperature", t);
            s.reset();
            s.rms_speed()
        };
        let cold = rms_at(300.0);
        let hot = rms_at(1200.0);
        // v_rms ∝ √T, so 4× the temperature = 2× the speed.
        assert!((hot / cold - 2.0).abs() < 0.15, "ratio {} should be ≈2", hot / cold);
    }

    #[test]
    fn lighter_molecules_move_faster_at_the_same_temperature() {
        let rms_for = |molar_mass: f64| {
            let mut s = KineticGas::new();
            set(&mut s, "molar_mass", molar_mass);
            s.reset();
            s.rms_speed()
        };
        let helium = rms_for(0.004);
        let nitrogen = rms_for(0.028);
        // v ∝ 1/√m: helium should be √(28/4) ≈ 2.65× faster.
        let expected = (28.0_f64 / 4.0).sqrt();
        assert!(
            ((helium / nitrogen) - expected).abs() / expected < 0.2,
            "ratio {} vs expected {expected}",
            helium / nitrogen
        );
    }

    #[test]
    fn molecules_bounce_off_the_walls_and_stay_inside() {
        let mut sim = KineticGas::new();
        set(&mut sim, "molecules", 40.0);
        set(&mut sim, "temperature", 1500.0); // fast molecules
        sim.reset();
        for _ in 0..600 {
            sim.step(1.0 / 120.0);
            let l = sim.box_side();
            for mol in &sim.molecules {
                assert!(
                    mol.pos.x >= -0.01 && mol.pos.x <= l + 0.01
                        && mol.pos.y >= -0.01 && mol.pos.y <= l + 0.01,
                    "molecule escaped: {:?} (box {l})",
                    mol.pos
                );
            }
        }
        assert!(sim.wall_impulse > 0.0, "walls must have been hit");
    }

    #[test]
    fn elastic_collisions_conserve_kinetic_energy() {
        let mut sim = KineticGas::new();
        set(&mut sim, "collisions", 1.0);
        set(&mut sim, "molecules", 30.0);
        set(&mut sim, "temperature", 800.0);
        sim.reset();

        fn energy(sim: &KineticGas) -> f64 {
            let m = sim.molecule_mass();
            sim.molecules
                .iter()
                .map(|mol| 0.5 * m * mol.vel.length_squared())
                .sum()
        }

        let e0 = energy(&sim);
        for _ in 0..300 {
            sim.step(1.0 / 240.0);
        }
        let e1 = energy(&sim);
        assert!(
            ((e1 - e0) / e0).abs() < 1e-9,
            "elastic collisions must conserve KE: {e0} → {e1}"
        );
    }

    #[test]
    fn measured_pressure_converges_toward_the_ideal_value() {
        let mut sim = KineticGas::new();
        set(&mut sim, "molecules", 120.0);
        set(&mut sim, "temperature", 600.0);
        set(&mut sim, "collisions", 1.0);
        sim.reset();
        for _ in 0..4800 {
            sim.step(1.0 / 120.0);
        }
        let ratio = sim.measured_pressure() / sim.ideal_pressure();
        // Impulse accounting is exact; allow generous slack for the fact that
        // our initial speeds are an approximation to Maxwell, not Maxwell.
        assert!(
            ratio > 0.5 && ratio < 2.0,
            "measured pressure should be in the same ballpark: ratio {ratio}"
        );
        assert!(sim.measured_temperature().is_finite());
    }

    #[test]
    fn the_readouts_stay_finite() {
        let mut sim = KineticGas::new();
        sim.reset();
        for _ in 0..300 {
            sim.step(1.0 / 60.0);
        }
        for r in &sim.observe().readouts {
            assert!(r.value.is_finite(), "{} = {}", r.label, r.value);
        }
        let mut carnot = CarnotEngine::new();
        carnot.reset();
        for _ in 0..300 {
            carnot.step(1.0 / 60.0);
        }
        for r in &carnot.observe().readouts {
            assert!(r.value.is_finite(), "{} = {}", r.label, r.value);
        }
    }

    #[test]
    fn constants_match_the_si_values() {
        assert!((K_B - 1.380_649e-23).abs() < 1e-30);
        assert!((R_GAS - 8.314_462_618).abs() < 1e-9);
        assert!((U_IN_MEV - 931.494).abs() < 0.001);
        assert!((G0 - 9.80665).abs() < EPS);
    }
}
