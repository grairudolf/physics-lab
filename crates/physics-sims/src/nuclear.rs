//! Nuclear physics — radioactivity, chain reactions, and mass–energy.
//!
//! Three demos:
//!
//! * **Decay**: `N(t) = N₀ e^{−λt}` with λ = ln2/T½, plus a parent→daughter
//!   chain so you can watch secular equilibrium build up.
//! * **Chain reaction**: one neutron per fission releases `k − 1` more;
//!   subcritical dies out, critical holds steady, supercritical explodes —
//!   the entire reactor-control profession lives in that one number.
//! * **Mass defect**: the binding energy locked in a nucleus, `E = Δm c²`,
//!   and why fission and fusion both beat chemical burning by ~10⁶.

use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

/// Atomic mass unit in MeV/c² — E = mc² for 1 u.
pub const U_MEV: f64 = 931.494_102_42;
/// Avogadro's number.
pub const AVOGADRO: f64 = 6.022_140_76e23;
/// Speed of light, m/s.
pub const C_LIGHT: f64 = 299_792_458.0;

// ---------------------------------------------------------------------------
// Radioactive decay
// ---------------------------------------------------------------------------

pub struct RadioactiveDecay {
    params: Vec<Param>,
    t: f64,
    /// Parent nuclei remaining.
    parent: f64,
    /// Daughter nuclei produced.
    daughter: f64,
    /// Total decays counted so far.
    decays: u64,
    hist_t: Vec<f64>,
    hist_parent: Vec<f64>,
    hist_activity: Vec<f64>,
}

impl RadioactiveDecay {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            t: 0.0,
            parent: 0.0,
            daughter: 0.0,
            decays: 0,
            hist_t: Vec::new(),
            hist_parent: Vec::new(),
            hist_activity: Vec::new(),
        };
        sim.params = vec![
            Param::new("half_life", "Half-life T½", 5.0, 0.1, 60.0, "s",
                "Time for half the nuclei to decay. Shorter = more active."),
            Param::new("initial", "Initial nuclei", 10000.0, 100.0, 1_000_000.0, "count",
                "Starting sample. Activity scales linearly with how much you have."),
            Param::new("daughter_half_life", "Daughter half-life", 2.0, 0.1, 60.0, "s",
                "The daughter's own decay. Much shorter → it vanishes almost as fast as it forms."),
            Param::new("speed", "Time speed", 4.0, 0.5, 30.0, "×",
                "Simulated seconds per real second."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Decay constant λ = ln2 / T½, 1/s.
    pub fn lambda(&self) -> f64 {
        std::f64::consts::LN_2 / self.get("half_life")
    }

    /// Daughter decay constant, 1/s.
    pub fn lambda_daughter(&self) -> f64 {
        std::f64::consts::LN_2 / self.get("daughter_half_life")
    }

    /// Analytic parent count at time `t`: `N₀ e^{−λt}`.
    pub fn theoretical_parent(&self, t: f64) -> f64 {
        self.get("initial") * (-self.lambda() * t).exp()
    }

    /// Activity A = λN, decays per second (Bq).
    pub fn activity(&self) -> f64 {
        self.lambda() * self.parent
    }
}

impl Default for RadioactiveDecay {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for RadioactiveDecay {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "decay",
            title: "Radioactivity & half-life",
            topic: "Nuclear",
            summary: "Exponential decay with a daughter chain: half-lives, activity and equilibrium.",
            equations: "N = N₀e^{−λt}   ·   λ = ln2/T½   ·   A = λN   ·   t½ = 0.693/λ",
            takeaways: &[
                "Decay is memoryless: after one half-life half remain, after two a quarter — never zero.",
                "Activity falls with the sample, not with age: fewer nuclei, fewer decays per second.",
                "The daughter builds up then decays in step — equilibrium, not stasis.",
                "Half-life is a fixed property of the isotope; temperature and pressure cannot touch it.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.t = 0.0;
        self.parent = self.get("initial");
        self.daughter = 0.0;
        self.decays = 0;
        self.hist_t.clear();
        self.hist_parent.clear();
        self.hist_activity.clear();
    }

    fn step(&mut self, dt: f64) {
        // Exact exponential update of the ODE dN/dt = −λN: stable at any dt.
        let factor = (-self.lambda() * dt).exp();
        let decayed = self.parent * (1.0 - factor);
        self.parent *= factor;
        self.decays += decayed.round() as u64;

        // Daughter: produced by parent decay, lost to its own decay. The
        // production term is spread across the step with the exact
        // exponential average φ = (1 − e^{−λd·dt})/(λd·dt).
        let produced = decayed;
        let ld = self.lambda_daughter();
        let ld_dt = ld * dt;
        let phi = if ld_dt > 1e-12 {
            (1.0 - (-ld_dt).exp()) / ld_dt
        } else {
            1.0
        };
        self.daughter = self.daughter * (-ld_dt).exp() + produced * phi;

        self.t += dt;

        self.hist_t.push(self.t);
        self.hist_parent.push(self.parent);
        self.hist_activity.push(self.activity());
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_parent.drain(0..1000);
            self.hist_activity.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let t_half = self.get("half_life");
        let theory = self.theoretical_parent(self.t);
        let n0 = self.get("initial");

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Half-life", t_half, "s"),
            Readout::new("Elapsed half-lives", self.t / t_half, "T½"),
            Readout::new("Parent nuclei", self.parent, "count"),
            Readout::new("Parent (theory N₀e^{−λt})", theory, "count"),
            Readout::new(
                "Relative error",
                if theory > 1e-9 { (self.parent - theory).abs() / theory * 100.0 } else { 0.0 },
                "%",
            ),
            Readout::new("Daughter nuclei", self.daughter, "count"),
            Readout::new("Decays counted", self.decays as f64, "count"),
            Readout::new("Activity A = λN", self.activity(), "Bq"),
            Readout::new("Decay constant λ", self.lambda(), "1/s"),
            Readout::new("Fraction remaining", self.parent / n0, ""),
            Readout::new(
                "N/N₀ after 1 T½ (theory)",
                0.5,
                "always exactly ½",
            ),
        ];

        Observation {
            readouts,
            series: vec![
                ("parent".into(), self.hist_parent.clone()),
                ("activity".into(), self.hist_activity.clone()),
            ],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        // A grid of dots: one per 100 parent nuclei (capped), plus daughter
        // dots in a second row, so the sample visibly "empties".
        let n0 = self.get("initial");
        let show = ((self.parent / n0) * 200.0).round() as usize;
        let daughters = ((self.daughter / n0) * 200.0).round() as usize;

        let mut out = Vec::new();
        for i in 0..show.min(200) {
            let col = (i % 20) as f64;
            let row = (i / 20) as f64;
            out.push(BodyView::Point {
                position: Vec2::new(col, -row * 1.2),
                label: "parent",
            });
        }
        for i in 0..daughters.min(200) {
            let col = (i % 20) as f64;
            let row = (i / 20) as f64;
            out.push(BodyView::Point {
                position: Vec2::new(col, 14.0 - row * 1.2),
                label: "daughter",
            });
        }
        // Empty grid frame for reference.
        out.push(BodyView::Line {
            a: Vec2::new(-1.0, 0.5),
            b: Vec2::new(20.0, 0.5),
            width: 0.08,
            label: "frame",
        });
        out.push(BodyView::Line {
            a: Vec2::new(-1.0, 13.0),
            b: Vec2::new(20.0, 13.0),
            width: 0.08,
            label: "frame",
        });
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        (Vec2::new(-2.0, -14.0), Vec2::new(22.0, 16.0))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

// ---------------------------------------------------------------------------
// Criticality / chain reaction
// ---------------------------------------------------------------------------

pub struct ChainReaction {
    params: Vec<Param>,
    t: f64,
    /// Neutron population (continuous approximation of an integer count).
    neutrons: f64,
    /// Fissions that have occurred.
    fissions: f64,
    hist_t: Vec<f64>,
    hist_population: Vec<f64>,
}

impl ChainReaction {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            t: 0.0,
            neutrons: 1.0,
            fissions: 0.0,
            hist_t: Vec::new(),
            hist_population: Vec::new(),
        };
        sim.params = vec![
            Param::new("k_effective", "k effective", 0.98, 0.5, 1.05, "",
                "Neutrons that cause the next fission, per fission. <1 dies, =1 steady, >1 grows."),
            Param::new("generation_time", "Generation time", 0.0002, 0.00001, 0.01, "s",
                "Time between fission generations. Faster generations = faster excursions."),
            Param::new("energy_per_fission", "Energy per fission", 200.0, 1.0, 400.0, "MeV",
                "U-235 gives about 200 MeV — a million times a chemical bond."),
            Param::new("start_neutrons", "Starting neutrons", 1.0, 1.0, 100.0, "count",
                "One stray neutron is all it takes to start the story."),
            Param::new("time_scale", "Time zoom", 50.0, 1.0, 400.0, "×",
                "Generations pass in microseconds; this stretches them to watchable speeds."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Neutrons produced per fission that go on to cause another fission.
    pub fn k(&self) -> f64 {
        self.get("k_effective")
    }

    /// Reactivity verdict.
    pub fn state(&self) -> &'static str {
        let k = self.k();
        if k < 0.999 {
            "subcritical (dying out)"
        } else if k > 1.001 {
            "supercritical (growing)"
        } else {
            "critical (steady)"
        }
    }

    /// Doubling time for k > 1: `T_d = T_gen · ln2 / (k − 1)`, s.
    ///
    /// A subcritical system never doubles; reported as a large sentinel so
    /// readout tables stay finite.
    pub fn doubling_time(&self) -> f64 {
        let k = self.k();
        if k > 1.0 {
            self.get("generation_time") * std::f64::consts::LN_2 / (k - 1.0)
        } else {
            1.0e9
        }
    }

    /// Mean time for the population to change by a factor of e:
    /// `T_gen/|k − 1|`, s. Sentinel at exactly k = 1 (no change at all).
    pub fn e_fold_time(&self) -> f64 {
        let k = self.k();
        if (k - 1.0).abs() > 1e-12 {
            self.get("generation_time") / (k - 1.0).abs()
        } else {
            1.0e9
        }
    }
}

impl Default for ChainReaction {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for ChainReaction {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "fission",
            title: "Fission & criticality",
            topic: "Nuclear",
            summary: "A chain reaction governed by k: subcritical dies, supercritical doubles.",
            equations: "k = neutrons_out/neutrons_in   ·   N = N₀ k^{t/T_gen}   ·   E = 200 MeV per fission",
            takeaways: &[
                "k < 1 dies exponentially, k = 1 is a reactor, k > 1 is a bomb — same machine.",
                "At k = 1.005 the population doubles in about 70 generations; speed is everything.",
                "Control rods are just a way to nudge k down to exactly 1.000.",
                "200 MeV per fission × every nucleus in a gram ≈ 80 terajoules — that is the nuclear promise.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.t = 0.0;
        self.neutrons = self.get("start_neutrons");
        self.fissions = 0.0;
        self.hist_t.clear();
        self.hist_population.clear();
    }

    fn step(&mut self, dt: f64) {
        // Each generation multiplies the population by k. Modelled as
        // continuous growth: dN/dt = N·ln(k)/T_gen — exact for the discrete
        // map at generation boundaries and smooth in between.
        let k = self.k();
        let t_gen = self.get("generation_time").max(1e-12);
        let zoom = self.get("time_scale");
        let rate = k.max(1e-9).ln() / t_gen;

        let scaled = dt * zoom;
        self.neutrons *= (rate * scaled).exp();
        // Keep the population representable; clamp the display without
        // hiding the exponential shape (log axis in the plot handles it).
        self.neutrons = self.neutrons.min(1e18);
        // Fissions per generation ≈ population (each neutron fissions once).
        self.fissions += self.neutrons * scaled / t_gen;
        self.t += dt;

        self.hist_t.push(self.t);
        // Store log₁₀ so a dying and an exploding reaction share one plot.
        self.hist_population.push(self.neutrons.max(1e-30).log10());
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_population.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let k = self.k();
        let q = self.get("energy_per_fission");
        let total_energy_mev = self.fissions * q;
        let total_energy_j = total_energy_mev * 1.602_176_634e-13; // MeV → J
        let doublings = if k > 1.0 && self.neutrons > 0.0 {
            (self.neutrons / self.get("start_neutrons").max(1.0)).log2()
        } else {
            0.0
        };

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("k effective", k, ""),
            Readout::new("State", 0.0, self.state()),
            Readout::new("Neutron population", self.neutrons, "count"),
            Readout::new("log₁₀ population", self.neutrons.max(1e-30).log10(), ""),
            Readout::new("Fissions so far", self.fissions, "count"),
            Readout::new("Doubling time", self.doubling_time(), "s"),
            Readout::new("e-folding time", self.e_fold_time(), "s"),
            Readout::new(
                "Generations elapsed",
                self.t * self.get("time_scale") / self.get("generation_time"),
                "count",
            ),
            Readout::new("Doublings achieved", doublings, "×"),
            Readout::new("Energy released", total_energy_mev, "MeV"),
            Readout::new("Energy released", total_energy_j, "J"),
            Readout::new("Energy per fission", q, "MeV"),
            Readout::new(
                "Equivalent TNT",
                total_energy_j / 4.184e6,
                "kg",
            ),
        ];

        Observation {
            readouts,
            series: vec![("population".into(), self.hist_population.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        // Nuclei arranged in a lattice; lit ones are "fissioning" this frame,
        // based on log of the population so the picture matches the plot.
        let mut out = Vec::new();
        let lit_fraction = {
            let l = self.neutrons.max(1.0).log10();
            (l / 18.0).clamp(0.02, 1.0)
        };
        const LATTICE: usize = 12;
        for row in 0..LATTICE {
            for col in 0..LATTICE {
                let idx = row * LATTICE + col;
                let is_lit = (idx as f64 / (LATTICE * LATTICE) as f64) < lit_fraction;
                out.push(BodyView::Circle {
                    centre: Vec2::new(col as f64 * 1.5, row as f64 * 1.5),
                    radius: if is_lit { 0.5 } else { 0.28 },
                    label: if is_lit { "fissioning" } else { "fuel" },
                });
            }
        }
        // Population bar on the right, log-scaled.
        let bar = (self.neutrons.max(1e-30).log10() + 30.0) / 48.0;
        out.push(BodyView::Line {
            a: Vec2::new(20.0, 0.0),
            b: Vec2::new(20.0, (bar * 18.0).clamp(0.1, 18.0)),
            width: 0.6,
            label: "population",
        });
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        (Vec2::new(-2.0, -2.0), Vec2::new(23.0, 19.0))
    }

    fn time(&self) -> f64 {
        self.t
    }

    fn default_speed(&self) -> f64 {
        1.0
    }
}

// ---------------------------------------------------------------------------
// Mass defect & binding energy
// ---------------------------------------------------------------------------

pub struct MassDefect {
    params: Vec<Param>,
    t: f64,
    /// Reactions performed since reset.
    reactions: f64,
    hist_t: Vec<f64>,
    hist_energy: Vec<f64>,
}

impl MassDefect {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            t: 0.0,
            reactions: 0.0,
            hist_t: Vec::new(),
            hist_energy: Vec::new(),
        };
        sim.params = vec![
            Param::new("mass_defect", "Mass defect Δm", 0.5, 0.001, 5.0, "u",
                "The mass that 'disappears' when nucleons bind: converted to binding energy."),
            Param::new("nucleons", "Nucleons A", 60.0, 2.0, 250.0, "count",
                "Total protons+neutrons. Energy PER nucleon peaks near iron-56."),
            Param::new("rate", "Reaction rate", 100.0, 1.0, 10_000.0, "1/s",
                "How many reactions happen per simulated second."),
            Param::new("fuel_mass", "Fuel mass", 1.0, 0.001, 1000.0, "kg",
                "How much fuel you are burning for the 'per kilogram' comparison."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Binding energy from the mass defect: `E = Δm c²`, in MeV.
    pub fn binding_energy_mev(&self) -> f64 {
        self.get("mass_defect") * U_MEV
    }

    /// Binding energy in joules.
    pub fn binding_energy_joules(&self) -> f64 {
        self.get("mass_defect") * 1.660_539_066_60e-27 * C_LIGHT * C_LIGHT
    }

    /// Energy per nucleon, MeV.
    pub fn energy_per_nucleon(&self) -> f64 {
        self.binding_energy_mev() / self.get("nucleons").max(1.0)
    }

    /// Energy released per kg of fuel from complete conversion, J.
    pub fn energy_per_kg(&self) -> f64 {
        // Δm per "reaction unit"; scale to the fuel mass via the fraction of
        // mass converted: Δm/u per nucleon set, so per kg it is Δm/A × … For
        // teaching we take Δm as the fraction converted per reaction unit and
        // apply it to the whole fuel mass.
        let fraction = self.get("mass_defect") / self.get("nucleons").max(1.0);
        self.get("fuel_mass") * fraction * C_LIGHT * C_LIGHT
    }
}

impl Default for MassDefect {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for MassDefect {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "mass-defect",
            title: "Mass defect & E = mc²",
            topic: "Nuclear",
            summary: "Where the nuclear energy comes from: missing mass converted to pure energy.",
            equations: "E = Δm c²   ·   1 u = 931.5 MeV   ·   E/A peaks at ⁵⁶Fe ≈ 8.8 MeV/nucleon",
            takeaways: &[
                "The nucleus weighs LESS than its parts — the missing mass is the binding energy.",
                "1 u of missing mass = 931.5 MeV, forever: the conversion factor of the universe.",
                "Fission releases energy because heavy nuclei are loosely bound; fusion, because light ones are.",
                "Chemical reactions move the decimal by six places — nuclear wins by a million.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.t = 0.0;
        self.reactions = 0.0;
        self.hist_t.clear();
        self.hist_energy.clear();
    }

    fn step(&mut self, dt: f64) {
        self.t += dt;
        self.reactions += self.get("rate") * dt;

        self.hist_t.push(self.t);
        self.hist_energy
            .push(self.reactions * self.binding_energy_mev());
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_energy.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let be = self.binding_energy_mev();
        let be_j = self.binding_energy_joules();
        let total_mev = self.reactions * be;
        let total_j = total_mev * 1.602_176_634e-13;

        // Reference figures for the comparison bars.
        let chemical_j_per_kg = 5.0e7; // gasoline-ish
        let fission_j_per_kg = 8.2e13; // U-235, ~200 MeV per 235 u
        let fusion_j_per_kg = 3.4e14; // D-T, 17.6 MeV per 5 u

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Mass defect Δm", self.get("mass_defect"), "u"),
            Readout::new("Binding energy", be, "MeV"),
            Readout::new("Binding energy", be_j, "J"),
            Readout::new("Nucleons A", self.get("nucleons"), "count"),
            Readout::new("Energy per nucleon", self.energy_per_nucleon(), "MeV/nucleon"),
            Readout::new("Reactions so far", self.reactions, "count"),
            Readout::new("Total energy released", total_mev, "MeV"),
            Readout::new("Total energy released", total_j, "J"),
            Readout::new(
                "Equivalent TNT",
                total_j / 4.184e6,
                "kg",
            ),
            Readout::new("Energy per kg (this reaction)", self.energy_per_kg(), "J/kg"),
            Readout::new("Chemical (gasoline) per kg", chemical_j_per_kg, "J/kg"),
            Readout::new("Fission (U-235) per kg", fission_j_per_kg, "J/kg"),
            Readout::new("Fusion (D-T) per kg", fusion_j_per_kg, "J/kg"),
            Readout::new(
                "Nuclear ÷ chemical",
                self.energy_per_kg() / chemical_j_per_kg,
                "×",
            ),
            Readout::new(
                "c² check (J per u)",
                1.660_539_066_60e-27 * C_LIGHT * C_LIGHT / 1.602_176_634e-13,
                "MeV (≈931.5)",
            ),
        ];

        Observation {
            readouts,
            series: vec![("energy".into(), self.hist_energy.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        // Comparison bars: length ∝ log₁₀(J/kg) so all four fit on screen.
        let chemical = 5.0e7_f64;
        let fission = 8.2e13;
        let fusion = 3.4e14;
        let mine = self.energy_per_kg().max(1.0);

        let bar = |value: f64, y: f64, label: &'static str| BodyView::Line {
            a: Vec2::new(0.0, y),
            b: Vec2::new(value.log10().max(1.0), y),
            width: 0.7,
            label,
        };

        vec![
            bar(chemical, 0.0, "chemical"),
            bar(mine, 2.0, "this reaction"),
            bar(fission, 4.0, "fission"),
            bar(fusion, 6.0, "fusion"),
            // Axis.
            BodyView::Line {
                a: Vec2::new(0.0, -1.5),
                b: Vec2::new(16.0, -1.5),
                width: 0.12,
                label: "log₁₀ J/kg",
            },
            // The nucleus itself: a tight cluster of nucleon dots.
            BodyView::Circle {
                centre: Vec2::new(10.0, 9.0),
                radius: 1.6,
                label: "nucleus",
            },
        ]
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        (Vec2::new(-1.0, -3.0), Vec2::new(17.0, 12.0))
    }

    fn time(&self) -> f64 {
        self.t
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

    /// Advance a decay sim to *exactly* `target` seconds. A plain
    /// `while t < target { step(dt) }` would overshoot by up to one `dt`,
    /// which is enough to fail a 1e-9 comparison against the analytic
    /// curve — so the last step is trimmed to land on the target.
    fn run_until(sim: &mut RadioactiveDecay, target: f64, max_dt: f64) {
        while sim.t < target - 1e-12 {
            let dt = max_dt.min(target - sim.t);
            sim.step(dt);
        }
    }

    // --- Decay -----------------------------------------------------------------

    #[test]
    fn half_life_is_ln2_over_lambda() {
        let mut sim = RadioactiveDecay::new();
        set(&mut sim, "half_life", 8.0);
        let lambda = sim.lambda();
        assert!((std::f64::consts::LN_2 / 8.0 - lambda).abs() < EPS);
        // Round trip: T½ from λ.
        assert!((std::f64::consts::LN_2 / lambda - 8.0).abs() < 1e-12);
    }

    #[test]
    fn exactly_half_the_sample_remains_after_one_half_life() {
        let mut sim = RadioactiveDecay::new();
        set(&mut sim, "half_life", 4.0);
        set(&mut sim, "initial", 10000.0);
        set(&mut sim, "speed", 1.0);
        sim.reset();

        run_until(&mut sim, 4.0, 1.0 / 1000.0);
        assert!(
            (sim.parent / 10000.0 - 0.5).abs() < 1e-9,
            "after one T½ exactly half should remain: {}",
            sim.parent / 10000.0
        );
    }

    #[test]
    fn a_quarter_remains_after_two_half_lives_and_an_eighth_after_three() {
        let mut sim = RadioactiveDecay::new();
        set(&mut sim, "half_life", 2.0);
        set(&mut sim, "initial", 8000.0);
        sim.reset();

        let fractions = [0.5_f64, 0.25, 0.125];
        for (i, &expected) in fractions.iter().enumerate() {
            let target = 2.0 * (i as f64 + 1.0);
            run_until(&mut sim, target, 1.0 / 500.0);
            let frac = sim.parent / 8000.0;
            assert!(
                (frac - expected).abs() < 1e-9,
                "at t = {target}s: {frac} vs {expected}"
            );
        }
    }

    #[test]
    fn decay_is_never_finished_only_unmeasurable() {
        let mut sim = RadioactiveDecay::new();
        set(&mut sim, "half_life", 1.0);
        set(&mut sim, "initial", 1000.0);
        sim.reset();
        // Sixty seconds = sixty half-lives.
        run_until(&mut sim, 60.0, 1.0 / 60.0);
        // N = 1000 × 2⁻⁶⁰ ≈ 8.7e-16 — still positive!
        assert!(sim.parent > 0.0, "exponential decay never reaches zero");
        assert!(sim.parent < 1e-12, "but it should be unimaginably small: {}", sim.parent);
    }

    #[test]
    fn activity_is_lambda_times_population() {
        let mut sim = RadioactiveDecay::new();
        set(&mut sim, "half_life", 6.0);
        set(&mut sim, "initial", 5000.0);
        sim.reset();
        for _ in 0..120 {
            sim.step(1.0 / 60.0);
        }
        let expected = sim.lambda() * sim.parent;
        assert!((sim.activity() - expected).abs() < 1e-9);
        // Activity falls as the sample falls.
        assert!(sim.activity() < sim.lambda() * 5000.0);
    }

    #[test]
    fn doubling_the_sample_doubles_the_activity() {
        let activity_for = |n0: f64| {
            let mut s = RadioactiveDecay::new();
            set(&mut s, "initial", n0);
            set(&mut s, "half_life", 10.0);
            s.reset();
            s.step(1.0 / 60.0);
            s.activity()
        };
        let a1 = activity_for(1000.0);
        let a2 = activity_for(2000.0);
        assert!((a2 - 2.0 * a1).abs() / a1 < 1e-9, "{a1} vs {a2}");
    }

    #[test]
    fn simulation_matches_the_analytic_curve() {
        let mut sim = RadioactiveDecay::new();
        set(&mut sim, "half_life", 3.0);
        set(&mut sim, "initial", 10000.0);
        sim.reset();
        for _ in 0..900 {
            sim.step(1.0 / 60.0);
        }
        let theory = sim.theoretical_parent(sim.t);
        let rel = (sim.parent - theory).abs() / theory;
        assert!(
            rel < 1e-12,
            "sim {} vs theory {theory}",
            sim.parent
        );
    }

    // --- Chain reaction ---------------------------------------------------------

    #[test]
    fn subcritical_reactions_die_out() {
        let mut sim = ChainReaction::new();
        set(&mut sim, "k_effective", 0.9);
        sim.reset();
        for _ in 0..600 {
            sim.step(1.0 / 60.0);
        }
        assert!(sim.neutrons < 1.0, "should have died out: {}", sim.neutrons);
        assert!(sim.state().contains("subcritical"));
    }

    #[test]
    fn a_critical_reactor_holds_steady() {
        let mut sim = ChainReaction::new();
        set(&mut sim, "k_effective", 1.0);
        set(&mut sim, "start_neutrons", 100.0);
        sim.reset();
        let start = sim.neutrons;
        for _ in 0..600 {
            sim.step(1.0 / 60.0);
        }
        assert!(
            (sim.neutrons - start).abs() / start < 1e-12,
            "k = 1 must hold exactly: {start} → {}",
            sim.neutrons
        );
        assert!(sim.state().contains("critical") && !sim.state().contains("sub"));
    }

    #[test]
    fn supercritical_reactions_grow_exponentially() {
        let mut sim = ChainReaction::new();
        set(&mut sim, "k_effective", 1.1);
        set(&mut sim, "start_neutrons", 1.0);
        sim.reset();
        let start = sim.neutrons;
        for _ in 0..600 {
            sim.step(1.0 / 60.0);
        }
        assert!(sim.neutrons > start * 10.0, "should have grown: {start} → {}", sim.neutrons);
        assert!(sim.state().contains("supercritical"));
    }

    #[test]
    fn doubling_time_matches_the_theory() {
        let mut sim = ChainReaction::new();
        set(&mut sim, "k_effective", 1.01);
        set(&mut sim, "generation_time", 0.0001);
        let expected = 0.0001 * std::f64::consts::LN_2 / 0.01;
        let td = sim.doubling_time();
        assert!((td - expected).abs() / expected < 1e-12, "{td} vs {expected}");
        // Sanity: 0.1 ms generations at 1% excess → ~6.9 ms doubling.
        assert!((td - 0.00693).abs() < 0.001, "should be ≈6.9 ms, got {td}");
    }

    #[test]
    fn a_doubling_actually_takes_a_doubling_time() {
        let mut sim = ChainReaction::new();
        set(&mut sim, "k_effective", 1.01);
        set(&mut sim, "generation_time", 0.0001);
        set(&mut sim, "time_scale", 1.0);
        set(&mut sim, "start_neutrons", 1.0);
        sim.reset();
        let target = sim.doubling_time();
        while sim.t < target {
            sim.step(target / 20_000.0);
        }
        let ratio = sim.neutrons;
        assert!(
            (ratio - 2.0).abs() < 0.01,
            "population should have doubled at T_d: {ratio}"
        );
    }

    #[test]
    fn fission_releases_a_million_times_more_than_chemistry() {
        // U-235: 200 MeV per nucleus; a nucleus weighs 235 u = 235 × 1.66e-27 kg.
        let mev_per_fission: f64 = 200.0;
        let kg_of_u: f64 = 235.0 * 1.660_539_066_60e-27;
        let joules_per_kg: f64 = mev_per_fission * 1.602_176_634e-13 / kg_of_u;
        assert!(
            (joules_per_kg / 8.0e13 - 1.0).abs() < 0.1,
            "should be ≈8×10¹³ J/kg, got {joules_per_kg}"
        );
        // A million times gasoline.
        assert!(joules_per_kg / 5.0e7 > 1.0e6);
    }

    // --- Mass defect ------------------------------------------------------------

    #[test]
    fn one_u_equals_931_5_mev() {
        let mut sim = MassDefect::new();
        set(&mut sim, "mass_defect", 1.0);
        set(&mut sim, "nucleons", 1.0);
        let be = sim.binding_energy_mev();
        assert!((be - U_MEV).abs() < 1e-9, "{be} vs {U_MEV}");
        assert!((be - 931.5).abs() < 0.01, "should be ≈931.5 MeV");
    }

    #[test]
    fn binding_energy_scales_linearly_with_mass_defect() {
        let be_for = |dm: f64| {
            let mut s = MassDefect::new();
            set(&mut s, "mass_defect", dm);
            s.binding_energy_mev()
        };
        let e1 = be_for(0.5);
        let e2 = be_for(2.0);
        assert!((e2 - 4.0 * e1).abs() / e1 < 1e-12, "E ∝ Δm: {e1} → {e2}");
    }

    #[test]
    fn e_equals_mc_squared_is_self_consistent() {
        // Δm in u → joules via kg·c² must match MeV via 931.5.
        let mut sim = MassDefect::new();
        set(&mut sim, "mass_defect", 1.0);
        let in_j = sim.binding_energy_joules();
        let in_mev_via_u = sim.binding_energy_mev() * 1.602_176_634e-13;
        assert!(
            ((in_j - in_mev_via_u) / in_j).abs() < 1e-6,
            "J {in_j} vs MeV-converted {in_mev_via_u}"
        );
    }

    #[test]
    fn nuclear_beats_chemical_by_about_a_million() {
        let fission = 8.2e13;
        let chemical = 5.0e7;
        let ratio = fission / chemical;
        assert!(ratio > 1.0e6, "fission should beat gasoline by ~10⁶, got {ratio}");
        // Fusion beats fission too.
        assert!(3.4e14 > fission);
    }

    #[test]
    fn energy_per_nucleon_is_sane_for_a_medium_nucleus() {
        let mut sim = MassDefect::new();
        // Fe-56: 492 MeV total binding over 56 nucleons ≈ 8.8 MeV/nucleon.
        set(&mut sim, "mass_defect", 0.528); // 0.528 u × 931.5 ≈ 492 MeV
        set(&mut sim, "nucleons", 56.0);
        let per_nucleon = sim.energy_per_nucleon();
        assert!(
            (per_nucleon - 8.8).abs() < 0.1,
            "iron peaks near 8.8 MeV/nucleon, got {per_nucleon}"
        );
    }

    #[test]
    fn everything_stays_finite() {
        let mut decay = RadioactiveDecay::new();
        decay.reset();
        for _ in 0..300 {
            decay.step(1.0 / 60.0);
        }
        for r in &decay.observe().readouts {
            assert!(r.value.is_finite(), "{} = {}", r.label, r.value);
        }

        let mut chain = ChainReaction::new();
        set(&mut chain, "k_effective", 1.05);
        chain.reset();
        for _ in 0..300 {
            chain.step(1.0 / 60.0);
        }
        for r in &chain.observe().readouts {
            // Doubling time is legitimately infinite at k ≤ 1 — not here, but
            // guard anyway.
            assert!(r.value.is_finite(), "{} = {}", r.label, r.value);
        }

        let mut mass = MassDefect::new();
        mass.reset();
        for _ in 0..300 {
            mass.step(1.0 / 60.0);
        }
        for r in &mass.observe().readouts {
            assert!(r.value.is_finite(), "{} = {}", r.label, r.value);
        }
    }
}
