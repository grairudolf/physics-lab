//! Fluids — buoyancy (Archimedes) and Bernoulli's principle side by side.
//!
//! Two independent demos sharing one topic:
//!
//! * **Buoyancy**: a submerged object feels an upward force equal to the
//!   weight of the fluid it displaces. Whether it sinks, floats or hovers is
//!   decided *only* by the density ratio — mass and volume both cancel.
//! * **Bernoulli**: in a flowing fluid, `p + ½ρv² + ρgh` is constant along a
//!   streamline, so a wider pipe means slower flow and higher pressure.

use physics_core::forces::buoyancy;
use physics_core::vec::constants::G0;
use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

// ---------------------------------------------------------------------------
// Buoyancy
// ---------------------------------------------------------------------------

pub struct BuoyancySim {
    params: Vec<Param>,
    /// Depth of the object's centre below the surface, m (negative = airborne).
    depth: f64,
    v: f64,
    t: f64,
    hist_t: Vec<f64>,
    hist_depth: Vec<f64>,
}

impl BuoyancySim {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            depth: 0.0,
            v: 0.0,
            t: 0.0,
            hist_t: Vec::new(),
            hist_depth: Vec::new(),
        };
        sim.params = vec![
            Param::new("object_density", "Object density", 600.0, 50.0, 12000.0, "kg/m³",
                "Ice is ~917, wood ~600, aluminium ~2700, steel ~7850."),
            Param::new("fluid_density", "Fluid density", 1000.0, 50.0, 14000.0, "kg/m³",
                "Water is 1000, seawater ~1025, mercury ~13546."),
            Param::new("object_size", "Object size", 0.25, 0.05, 1.0, "m",
                "The cube's edge length. Bigger objects are less affected by drag."),
            Param::new("drag_coeff", "Drag coefficient", 1.05, 0.1, 2.5, "",
                "Bluff body. Shape decides this, not material."),
            Param::new("fluid_viscosity", "Drag scaling", 0.6, 0.0, 5.0, "",
                "How much the fluid resists motion. Higher = it settles faster."),
            Param::new("gravity", "Gravity", G0, 0.0, 25.0, "m/s²", "Surface gravity."),
            Param::new("drop_height", "Drop height", 1.0, 0.0, 6.0, "m",
                "How far above the water the object starts."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    fn volume(&self) -> f64 {
        let s = self.get("object_size");
        s * s * s
    }

    /// Fraction of the object currently submerged (0 = in air, 1 = fully under).
    ///
    /// The object spans depth ∈ [d − half, d + half]; the part below depth 0
    /// is underwater. At the surface (d = 0) exactly half of it is submerged.
    fn submerged_fraction(&self) -> f64 {
        let half = self.get("object_size") * 0.5;
        ((self.depth + half) / self.get("object_size")).clamp(0.0, 1.0)
    }

    /// Net vertical force, N, positive = up.
    pub fn net_force(&self) -> f64 {
        let g = self.get("gravity");
        let m = self.get("object_density") * self.volume();
        let weight = m * g;
        // Only the submerged part displaces fluid — that IS Archimedes.
        let buoy = buoyancy(self.get("fluid_density"), self.volume(), g) * self.submerged_fraction();

        // Quadratic drag opposing motion: F = ½ ρ Cd A |v| v (signed), acting
        // only on the submerged frontal area.
        let drag = if self.v.abs() > 1e-9 {
            let frontal = self.get("object_size") * self.get("object_size");
            0.5
                * self.get("fluid_density")
                * self.get("drag_coeff")
                * frontal
                * self.v
                * self.v
                .abs()
                * self.submerged_fraction()
                * self.get("fluid_viscosity")
        } else {
            0.0
        };
        // `drag` is signed as c·|v|·v in depth coordinates, so it always
        // opposes the motion; add it to get the upward-positive result.
        buoy - weight + drag
    }
}

impl Default for BuoyancySim {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for BuoyancySim {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "buoyancy",
            title: "Buoyancy & Archimedes",
            topic: "Fluids",
            summary: "A block dropped into a fluid: it sinks, floats or hovers purely on density.",
            equations: "F_b = ρ_fluid V g   ·   W = ρ_object V g   ·   floats ⟺ ρ_object < ρ_fluid",
            takeaways: &[
                "Buoyancy equals the weight of the fluid DISPLACED, not of the object.",
                "Whether it floats depends only on the density ratio — size cancels out.",
                "A floating object is partly above the water: the submerged fraction is ρ_obj/ρ_fluid.",
                "Steel sinks as a ship because its AVERAGE density, hull and all, is below water.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        // depth measured downward from the surface: start above → negative.
        self.depth = -self.get("drop_height") - self.get("object_size") * 0.5;
        self.v = 0.0;
        self.t = 0.0;
        self.hist_t.clear();
        self.hist_depth.clear();
    }

    fn step(&mut self, dt: f64) {
        const SUBSTEPS: usize = 4;
        let sub = dt / SUBSTEPS as f64;

        for _ in 0..SUBSTEPS {
            // `net_force` is positive upward; `depth` and `v` are positive
            // downward, so the acceleration flips sign.
            let accel = -self.net_force() / (self.get("object_density") * self.volume()).max(1e-9);
            self.v += accel * sub;
            self.depth += self.v * sub;
            self.t += sub;

            // Floor of the tank.
            let floor = 4.0;
            if self.depth > floor - self.get("object_size") * 0.5 {
                self.depth = floor - self.get("object_size") * 0.5;
                self.v = 0.0;
            }

            self.hist_t.push(self.t);
            self.hist_depth.push(self.depth);
            if self.hist_t.len() > 4000 {
                self.hist_t.drain(0..1000);
                self.hist_depth.drain(0..1000);
            }
        }
    }

    fn observe(&self) -> Observation {
        let g = self.get("gravity");
        let rho_o = self.get("object_density");
        let rho_f = self.get("fluid_density");
        let v = self.volume();
        let sub = self.submerged_fraction();

        let weight = rho_o * v * g;
        let full_buoy = rho_f * v * g;
        let actual_buoy = full_buoy * sub;

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Object density", rho_o, "kg/m³"),
            Readout::new("Fluid density", rho_f, "kg/m³"),
            // The unit carries the verdict, so it has to follow the value:
            // printing "<1 floats" next to a ratio of 7.85 would be a lie.
            Readout::new(
                "Density ratio",
                rho_o / rho_f,
                if rho_o < rho_f {
                    "<1 floats"
                } else if rho_o > rho_f {
                    ">1 sinks"
                } else {
                    "=1 neutral"
                },
            ),
            Readout::new("Submerged fraction", sub * 100.0, "%"),
            Readout::new("Volume", v, "m³"),
            Readout::new("Weight", weight, "N"),
            Readout::new("Buoyant force", actual_buoy, "N"),
            Readout::new("Net force", self.net_force(), "N"),
            Readout::new("Depth (below surface)", self.depth, "m"),
            Readout::new("Velocity", self.v, "m/s"),
            Readout::new(
                "Verdict",
                if rho_o < rho_f { 0.0 } else if (rho_o - rho_f).abs() < 1.0 { 1.0 } else { 2.0 },
                "0=floats 1=neutral 2=sinks",
            ),
            Readout::new(
                "Floating draft (theory)",
                if rho_o < rho_f { rho_o / rho_f } else { 1.0 } * 100.0,
                // Percent, so it is directly comparable with the measured
                // "Submerged fraction" above rather than needing a ×100.
                "%",
            ),
        ];

        Observation {
            readouts,
            series: vec![("depth".into(), self.hist_depth.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let s = self.get("object_size");
        let depth = self.depth;
        // The object's centre sits at `depth` below the surface (y = 0).
        let centre = Vec2::new(0.0, -depth);
        let size = s.max(0.1);

        vec![
            // Water surface.
            BodyView::Line {
                a: Vec2::new(-6.0, 0.0),
                b: Vec2::new(6.0, 0.0),
                width: 0.16,
                label: "surface",
            },
            // Tank walls and floor.
            BodyView::Line {
                a: Vec2::new(-4.0, 0.0),
                b: Vec2::new(-4.0, 4.4),
                width: 0.25,
                label: "tank",
            },
            BodyView::Line {
                a: Vec2::new(4.0, 0.0),
                b: Vec2::new(4.0, 4.4),
                width: 0.25,
                label: "tank",
            },
            BodyView::Line {
                a: Vec2::new(-4.0, 4.4),
                b: Vec2::new(4.0, 4.4),
                width: 0.25,
                label: "tank",
            },
            BodyView::Circle {
                centre,
                radius: size * 0.6,
                label: "object",
            },
            // Weight arrow (down) and buoyancy arrow (up), scaled to be visible.
            BodyView::Line {
                a: centre + Vec2::new(-size, 0.0),
                b: centre + Vec2::new(-size, size * 1.6),
                width: 0.2,
                label: "weight",
            },
            BodyView::Line {
                a: centre + Vec2::new(size, 0.0),
                b: centre + Vec2::new(size, -size * 1.6 * self.submerged_fraction()),
                width: 0.2,
                label: "buoyancy",
            },
        ]
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        (Vec2::new(-6.0, -4.0), Vec2::new(6.0, 7.0))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

// ---------------------------------------------------------------------------
// Bernoulli
// ---------------------------------------------------------------------------

pub struct BernoulliSim {
    params: Vec<Param>,
    t: f64,
    hist_t: Vec<f64>,
    hist_speed: Vec<f64>,
    hist_pressure: Vec<f64>,
}

impl BernoulliSim {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            t: 0.0,
            hist_t: Vec::new(),
            hist_speed: Vec::new(),
            hist_pressure: Vec::new(),
        };
        sim.params = vec![
            Param::new("density", "Fluid density", 1000.0, 100.0, 2000.0, "kg/m³",
                "Water by default. A denser fluid gives bigger pressure swings."),
            Param::new("flow_rate", "Volume flow rate", 0.06, 0.001, 0.5, "m³/s",
                "Q is constant along the pipe: A₁v₁ = A₂v₂."),
            Param::new("area_wide", "Wide section area", 0.02, 0.002, 0.2, "m²",
                "The fat part of the pipe."),
            Param::new("area_narrow", "Narrow section area", 0.005, 0.001, 0.2, "m²",
                "Squeeze the pipe here and the fluid speeds up."),
            Param::new("height_wide", "Wide section height", 0.0, -3.0, 3.0, "m",
                "Raise one section to see the ρgh term trade against the speed term."),
            Param::new("height_narrow", "Narrow section height", 0.0, -3.0, 3.0, "m",
                "Both heights equal → the speed and pressure terms trade directly."),
        ];
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Velocity in a section of area `a`, m/s.
    pub fn velocity(&self, a: f64) -> f64 {
        if a > 0.0 {
            self.get("flow_rate") / a
        } else {
            0.0
        }
    }

    /// Dynamic pressure `½ρv²` in a section, Pa.
    pub fn dynamic_pressure(&self, a: f64) -> f64 {
        0.5 * self.get("density") * self.velocity(a) * self.velocity(a)
    }

    /// Bernoulli constant `p + ½ρv² + ρgh` — the same everywhere.
    pub fn bernoulli_constant(&self, reference_pressure: f64, a: f64, h: f64) -> f64 {
        reference_pressure + self.dynamic_pressure(a) + self.get("density") * G0 * h
    }

    /// Pressure at a section given the pressure at the reference section.
    pub fn pressure_at(&self, reference_pressure: f64, a_ref: f64, h_ref: f64, a: f64, h: f64) -> f64 {
        reference_pressure
            + self.dynamic_pressure(a_ref)
            + self.get("density") * G0 * h_ref
            - self.dynamic_pressure(a)
            - self.get("density") * G0 * h
    }
}

impl Default for BernoulliSim {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for BernoulliSim {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "bernoulli",
            title: "Bernoulli & flowing fluid",
            topic: "Fluids",
            summary: "Flow through a wide and a narrow pipe section: speed and pressure trade places.",
            equations: "A₁v₁ = A₂v₂   ·   p + ½ρv² + ρgh = const   ·   p_dynamic = ½ρv²",
            takeaways: &[
                "Continuity first: the fluid is faster wherever the pipe narrows.",
                "Bernoulli then: faster means LOWER pressure at the same height.",
                "That pressure difference is what lifts an aeroplane wing (and why shower curtains blow in).",
                "Add height and the ρgh term enters: pressure also falls as you climb.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.t = 0.0;
        self.hist_t.clear();
        self.hist_speed.clear();
        self.hist_pressure.clear();
    }

    fn step(&mut self, dt: f64) {
        self.t += dt;
        self.hist_t.push(self.t);
        self.hist_speed.push(self.velocity(self.get("area_narrow")));
        self.hist_pressure.push(self.pressure_at(101_325.0,
            self.get("area_wide"), self.get("height_wide"),
            self.get("area_narrow"), self.get("height_narrow")));
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_speed.drain(0..1000);
            self.hist_pressure.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let a1 = self.get("area_wide");
        let a2 = self.get("area_narrow");
        let h1 = self.get("height_wide");
        let h2 = self.get("height_narrow");
        let rho = self.get("density");
        let p_ref = 101_325.0;

        let v1 = self.velocity(a1);
        let v2 = self.velocity(a2);
        let p1 = p_ref;
        let p2 = self.pressure_at(p_ref, a1, h1, a2, h2);

        let total1 = p1 + 0.5 * rho * v1 * v1 + rho * G0 * h1;
        let total2 = p2 + 0.5 * rho * v2 * v2 + rho * G0 * h2;

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Flow rate Q", self.get("flow_rate"), "m³/s"),
            Readout::new("Area (wide)", a1, "m²"),
            Readout::new("Area (narrow)", a2, "m²"),
            Readout::new("Speed (wide)", v1, "m/s"),
            Readout::new("Speed (narrow)", v2, "m/s"),
            Readout::new("Speed ratio", v2 / v1, "= A₁/A₂"),
            Readout::new("Pressure (wide)", p1, "Pa"),
            Readout::new("Pressure (narrow)", p2, "Pa"),
            Readout::new("Pressure drop", p1 - p2, "Pa"),
            Readout::new("Dynamic pressure (wide)", 0.5 * rho * v1 * v1, "Pa"),
            Readout::new("Dynamic pressure (narrow)", 0.5 * rho * v2 * v2, "Pa"),
            Readout::new("Bernoulli total (wide)", total1, "Pa"),
            Readout::new("Bernoulli total (narrow)", total2, "Pa"),
            Readout::new("Bernoulli residual", total1 - total2, "Pa (should be 0)"),
            Readout::new(
                "Area × speed check",
                a1 * v1 - a2 * v2,
                "m³/s (should be 0)",
            ),
        ];

        Observation {
            readouts,
            series: vec![
                ("speed".into(), self.hist_speed.clone()),
                ("pressure".into(), self.hist_pressure.clone()),
            ],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let h1 = self.get("height_wide");
        let h2 = self.get("height_narrow");
        // Pipe drawn as two stacked horizontal bands whose vertical gap is
        // proportional to the area (a proxy for the diameter).
        let gap = |a: f64| (a * 40.0).sqrt().clamp(0.4, 3.0);

        let g1 = gap(self.get("area_wide"));
        let g2 = gap(self.get("area_narrow"));

        let wall = |y_top: Vec2, y_bot: Vec2| BodyView::Path {
            points: vec![y_top, y_bot],
            label: "wall",
        };

        vec![
            // Wide section walls, centred on h1.
            wall(Vec2::new(-5.0, h1 - g1 * 0.5), Vec2::new(0.0, h2 - g2 * 0.5)),
            wall(Vec2::new(-5.0, h1 + g1 * 0.5), Vec2::new(0.0, h2 + g2 * 0.5)),
            // Narrow section walls.
            wall(Vec2::new(0.0, h2 - g2 * 0.5), Vec2::new(5.0, h2 - g2 * 0.5)),
            wall(Vec2::new(0.0, h2 + g2 * 0.5), Vec2::new(5.0, h2 + g2 * 0.5)),
            // Flow arrows: longer = faster.
            BodyView::Line {
                a: Vec2::new(-4.0, h1),
                b: Vec2::new(-4.0 + self.velocity(self.get("area_wide")).min(4.0), h1),
                width: 0.24,
                label: "flow (wide)",
            },
            BodyView::Line {
                a: Vec2::new(1.0, h2),
                b: Vec2::new(1.0 + self.velocity(self.get("area_narrow")).min(4.0), h2),
                width: 0.24,
                label: "flow (narrow)",
            },
            BodyView::Point {
                position: Vec2::new(0.0, h2),
                label: "throat",
            },
        ]
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let h1 = self.get("height_wide");
        let h2 = self.get("height_narrow");
        let lo = h1.min(h2) - 4.0;
        let hi = h1.max(h2) + 4.0;
        (Vec2::new(-6.0, lo), Vec2::new(7.0, hi))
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

    // --- Buoyancy -------------------------------------------------------------

    #[test]
    fn buoyancy_equals_the_weight_of_displaced_fluid() {
        // 1 m³ of water displaced lifts with exactly ρ V g = 1000 × 1 × 9.80665.
        let f = buoyancy(1000.0, 1.0, G0);
        assert!((f - 1000.0 * G0).abs() < 1e-9, "F_b = {f}");
    }

    #[test]
    fn an_object_less_dense_than_the_fluid_floats() {
        let mut sim = BuoyancySim::new();
        set(&mut sim, "object_density", 600.0);
        set(&mut sim, "fluid_density", 1000.0);
        set(&mut sim, "drop_height", 0.5);
        sim.reset();
        for _ in 0..3600 {
            sim.step(1.0 / 120.0);
        }
        // It should be hovering at the surface, not resting on the floor.
        assert!(sim.depth < 0.3, "should be near the surface, depth = {}", sim.depth);
        assert!(sim.depth > -0.5, "should be partly submerged, depth = {}", sim.depth);
        // Draft theory: submerged fraction = ρ_obj/ρ_fluid = 0.6.
        let theory = 600.0 / 1000.0;
        assert!((sim.submerged_fraction() - theory).abs() < 0.05,
            "draft {} vs theory {}", sim.submerged_fraction(), theory);
    }

    #[test]
    fn an_object_denser_than_the_fluid_sinks() {
        let mut sim = BuoyancySim::new();
        set(&mut sim, "object_density", 2700.0); // aluminium
        set(&mut sim, "fluid_density", 1000.0);
        sim.reset();
        for _ in 0..3600 {
            sim.step(1.0 / 120.0);
        }
        assert!(sim.depth > 3.0, "should have sunk, depth = {}", sim.depth);
        assert!(sim.v.abs() < 1e-6, "resting on the floor");
    }

    #[test]
    fn neutrally_buoyant_object_hovers() {
        let mut sim = BuoyancySim::new();
        set(&mut sim, "object_density", 1000.0);
        set(&mut sim, "fluid_density", 1000.0);
        sim.reset();
        // Start fully submerged: net force must be zero, so it just hangs.
        sim.depth = 1.0;
        sim.v = 0.0;
        let f0 = sim.net_force();
        assert!(f0.abs() < 1e-6, "neutral buoyancy means zero net force, got {f0}");
        for _ in 0..600 {
            sim.step(1.0 / 120.0);
        }
        assert!(sim.v.abs() < 1e-6, "should not move, v = {}", sim.v);
        assert!((sim.depth - 1.0).abs() < 1e-6, "should stay put");
    }

    #[test]
    fn size_does_not_decide_float_or_sink() {
        // Two cubes of the same material, wildly different sizes: same verdict.
        for size in [0.08_f64, 0.9] {
            let mut sim = BuoyancySim::new();
            set(&mut sim, "object_density", 700.0);
            set(&mut sim, "fluid_density", 1000.0);
            set(&mut sim, "object_size", size);
            sim.reset();
            for _ in 0..3600 {
                sim.step(1.0 / 120.0);
            }
            assert!(
                sim.depth < 0.3,
                "size {size} should also float, depth = {}",
                sim.depth
            );
        }
    }

    #[test]
    fn buoyancy_readouts_stay_finite() {
        let mut sim = BuoyancySim::new();
        sim.reset();
        for _ in 0..200 {
            sim.step(1.0 / 60.0);
        }
        for r in &sim.observe().readouts {
            assert!(r.value.is_finite(), "{} = {}", r.label, r.value);
        }
    }

    // --- Bernoulli -------------------------------------------------------------

    #[test]
    fn continuity_makes_the_fluid_faster_in_the_narrow_section() {
        let sim = BernoulliSim::new();
        let v1 = sim.velocity(sim.get("area_wide"));
        let v2 = sim.velocity(sim.get("area_narrow"));
        assert!(v2 > v1 * 3.0, "narrow should be much faster: {v1} vs {v2}");
        // A₁v₁ = A₂v₂ exactly.
        let a1 = sim.get("area_wide");
        let a2 = sim.get("area_narrow");
        assert!((a1 * v1 - a2 * v2).abs() < EPS);
    }

    #[test]
    fn faster_flow_means_lower_pressure_at_equal_height() {
        let mut sim = BernoulliSim::new();
        set(&mut sim, "height_wide", 0.0);
        set(&mut sim, "height_narrow", 0.0);
        let p1 = 101_325.0;
        let p2 = sim.pressure_at(p1,
            sim.get("area_wide"), 0.0,
            sim.get("area_narrow"), 0.0);
        assert!(p2 < p1, "pressure must drop in the throat: {p1} → {p2}");
        // The drop equals the dynamic-pressure rise exactly.
        let rise = sim.dynamic_pressure(sim.get("area_narrow")) - sim.dynamic_pressure(sim.get("area_wide"));
        assert!((p1 - p2 - rise).abs() < 1e-6, "drop {}/{rise}", p1 - p2);
    }

    #[test]
    fn bernoulli_constant_is_the_same_in_both_sections() {
        let mut sim = BernoulliSim::new();
        set(&mut sim, "height_wide", 0.5);
        set(&mut sim, "height_narrow", -1.5);
        let c1 = sim.bernoulli_constant(101_325.0, sim.get("area_wide"), 0.5);
        // Pressure at the second section, derived from the first via
        // Bernoulli — recombining it must give back the original constant.
        let p2 = sim.pressure_at(101_325.0, sim.get("area_wide"), 0.5,
            sim.get("area_narrow"), -1.5);
        let c2 = p2 + sim.dynamic_pressure(sim.get("area_narrow"))
            + sim.get("density") * G0 * (-1.5);
        assert!((c1 - c2).abs() < 1e-6, "{c1} vs {c2}");
    }

    #[test]
    fn raising_a_section_trades_height_for_pressure() {
        let mut sim = BernoulliSim::new();
        set(&mut sim, "height_wide", 0.0);
        let base = sim.pressure_at(101_325.0,
            sim.get("area_wide"), 0.0,
            sim.get("area_narrow"), 0.0);
        set(&mut sim, "height_narrow", 2.0);
        let raised = sim.pressure_at(101_325.0,
            sim.get("area_wide"), 0.0,
            sim.get("area_narrow"), 2.0);
        assert!(raised < base, "climbing costs pressure: {base} → {raised}");
        let expected_drop = sim.get("density") * G0 * 2.0;
        assert!(((base - raised) - expected_drop).abs() < 1e-6);
    }

    #[test]
    fn the_readout_residual_is_zero() {
        let mut sim = BernoulliSim::new();
        set(&mut sim, "height_wide", 0.3);
        set(&mut sim, "height_narrow", -0.7);
        sim.reset();
        sim.step(1.0 / 60.0);
        let obs = sim.observe();
        let residual = obs.readout("Bernoulli residual").expect("present");
        assert!(residual.abs() < 1e-6, "residual {residual}");
        let continuity = obs.readout("Area × speed check").expect("present");
        assert!(continuity.abs() < 1e-12, "continuity {continuity}");
    }
}
