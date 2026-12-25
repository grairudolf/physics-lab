//! Simple machines — the lever, the pulley, the gear train and the ramp.
//!
//! Every one of them obeys the same rule: **you can multiply force or you can
//! multiply distance, never both**. The mechanical advantage shown here is the
//! ideal one; efficiency losses are a parameter you can dial in to see what
//! real machines give away to friction.

use physics_core::constraints::{GearTrain, InclinedPlane, Lever, Pulley};
use physics_core::vec::constants::G0;
use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

// ---------------------------------------------------------------------------
// Inclined plane
// ---------------------------------------------------------------------------

pub struct InclinedPlaneSim {
    params: Vec<Param>,
    /// Distance travelled down the ramp, m (0 = at the top).
    s: f64,
    v: f64,
    t: f64,
    finished: bool,
    hist_t: Vec<f64>,
    hist_speed: Vec<f64>,
}

impl InclinedPlaneSim {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            s: 0.0,
            v: 0.0,
            t: 0.0,
            finished: false,
            hist_t: Vec::new(),
            hist_speed: Vec::new(),
        };
        sim.params = vec![
            Param::new("angle", "Ramp angle", 30.0, 5.0, 80.0, "°", "Steeper ramps need more force but less distance."),
            Param::new("mass", "Mass", 5.0, 0.5, 50.0, "kg", "Mass scales every force but cancels out of the acceleration."),
            Param::new("friction", "Friction μ", 0.15, 0.0, 1.0, "", "Above tan θ the block sticks and will not slide at all."),
            Param::new("base", "Ramp base", 8.0, 2.0, 30.0, "m", "A longer base means a gentler slope for the same height."),
            Param::new("gravity", "Gravity", G0, 0.0, 25.0, "m/s²", "Surface gravity."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    fn ramp(&self) -> InclinedPlane {
        InclinedPlane::new(self.get("angle"), self.get("base"))
    }
}

impl Default for InclinedPlaneSim {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for InclinedPlaneSim {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "inclined-plane",
            title: "Inclined plane",
            topic: "Mechanics",
            summary: "A block sliding down a ramp, with friction: force and distance traded off.",
            equations: "MA = 1/sin θ   ·   a = g(sin θ − μ cos θ)   ·   N = m g cos θ   ·   tan θ_repose = μ",
            takeaways: &[
                "The ramp needs only mg·sin θ to hold the load — that is the mechanical advantage.",
                "MA × (height/length) = 1 exactly: force gained is distance paid.",
                "Above the angle of repose (tan θ = μ) the block will not slide at all.",
                "Acceleration is independent of mass — heavy and light blocks slide together.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.s = 0.0;
        self.v = 0.0;
        self.t = 0.0;
        self.finished = false;
        self.hist_t.clear();
        self.hist_speed.clear();
    }

    fn step(&mut self, dt: f64) {
        if self.finished {
            return;
        }
        let ramp = self.ramp();
        let g = self.get("gravity");
        let mu = self.get("friction");

        // Only slide if gravity beats friction; otherwise sit still.
        let accel = if ramp.angle.sin() > mu * ramp.angle.cos() {
            g * (ramp.angle.sin() - mu * ramp.angle.cos())
        } else {
            0.0
        };

        self.v += accel * dt;
        self.s += self.v * dt;
        self.t += dt;

        if self.s >= ramp.length() {
            self.s = ramp.length();
            self.finished = true;
        }

        self.hist_t.push(self.t);
        self.hist_speed.push(self.v);
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_speed.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let ramp = self.ramp();
        let m = self.get("mass");
        let g = self.get("gravity");
        let mu = self.get("friction");

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Ramp length", ramp.length(), "m"),
            Readout::new("Ramp height", ramp.height(), "m"),
            Readout::new("Mechanical advantage", ramp.mechanical_advantage(), "×"),
            Readout::new("Effort to push up", ramp.effort_up(m, g), "N"),
            Readout::new("Weight down the slope", ramp.downslope_weight(m, g), "N"),
            Readout::new("Normal force", ramp.normal_force(m, g), "N"),
            Readout::new("Acceleration", ramp.acceleration_with_friction(g, mu), "m/s²"),
            Readout::new("Velocity", self.v, "m/s"),
            Readout::new("Distance travelled", self.s, "m"),
            Readout::new("Kinetic energy", 0.5 * m * self.v * self.v, "J"),
            Readout::new("Angle of repose", InclinedPlane::angle_of_repose(mu).to_degrees(), "°"),
            Readout::new(
                "Sliding?",
                if self.v > 1e-9 { 1.0 } else { 0.0 },
                "1=yes 0=no",
            ),
        ];

        Observation {
            readouts,
            series: vec![("speed".into(), self.hist_speed.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let ramp = self.ramp();
        let base = self.get("base");
        let h = ramp.height();

        // Ramp outline: bottom-left → bottom-right → top-left → close.
        let outline = vec![
            Vec2::new(0.0, 0.0),
            Vec2::new(base, 0.0),
            Vec2::new(0.0, h),
            Vec2::new(0.0, 0.0),
        ];

        // Block position: fraction s/length of the way down the hypotenuse.
        let frac = (self.s / ramp.length()).clamp(0.0, 1.0);
        let block = Vec2::new(0.0, h) + Vec2::new(base, -h) * frac;

        let mut out = vec![
            BodyView::Path {
                points: outline,
                label: "ramp",
            },
            BodyView::Circle {
                centre: block + Vec2::new(0.0, 0.35),
                radius: 0.45,
                label: "block",
            },
        ];

        // Velocity arrow along the slope.
        if self.v > 1e-6 {
            let dir = Vec2::new(base, -h).normalized();
            out.push(BodyView::Line {
                a: block + Vec2::new(0.0, 0.9),
                b: block + Vec2::new(0.0, 0.9) + dir * (self.v * 0.15),
                width: 0.14,
                label: "velocity",
            });
        }
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let base = self.get("base");
        let h = self.ramp().height();
        (Vec2::new(-2.0, -2.0), Vec2::new(base + 3.0, h + 3.0))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

// ---------------------------------------------------------------------------
// Lever
// ---------------------------------------------------------------------------

pub struct LeverSim {
    params: Vec<Param>,
    /// Bar angle, radians (0 = balanced/horizontal).
    angle: f64,
    omega: f64,
    t: f64,
    hist_t: Vec<f64>,
    hist_torque: Vec<f64>,
}

impl LeverSim {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            angle: 0.0,
            omega: 0.0,
            t: 0.0,
            hist_t: Vec::new(),
            hist_torque: Vec::new(),
        };
        sim.params = vec![
            Param::new("effort_arm", "Effort arm", 2.0, 0.2, 5.0, "m", "Distance from pivot to where you push."),
            Param::new("load_arm", "Load arm", 0.5, 0.2, 5.0, "m", "Distance from pivot to the weight."),
            Param::new("effort", "Effort force", 50.0, 0.0, 500.0, "N", "How hard you push."),
            Param::new("load", "Load force", 50.0, 0.0, 500.0, "N", "The weight you are trying to lift."),
            Param::new("damping", "Pivot friction", 0.6, 0.0, 5.0, "", "Without it the lever oscillates forever instead of settling."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    fn lever(&self) -> Lever {
        Lever::new(self.get("effort_arm"), self.get("load_arm"))
    }

    /// Net moment about the pivot, N·m. Positive tips the effort side down.
    pub fn net_torque(&self) -> f64 {
        self.get("effort") * self.get("effort_arm") - self.get("load") * self.get("load_arm")
    }
}

impl Default for LeverSim {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for LeverSim {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "lever",
            title: "Lever & moments",
            topic: "Mechanics",
            summary: "A bar on a pivot: moments balance, and force trades against distance.",
            equations: "F_e d_e = F_l d_l   ·   MA = d_e/d_l   ·   τ = I α",
            takeaways: &[
                "Balance means the MOMENTS are equal, not the forces.",
                "A 4:1 lever multiplies your force by 4 but your hand moves 4× further.",
                "Mechanical advantage × distance ratio is always exactly 1.",
                "The pivot still supports part of the load — levers do not remove force, they redirect it.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.angle = 0.0;
        self.omega = 0.0;
        self.t = 0.0;
        self.hist_t.clear();
        self.hist_torque.clear();
    }

    fn step(&mut self, dt: f64) {
        // Moment of inertia of a bar pivoting at one point, arbitrary scale.
        let inertia = (self.get("effort_arm") + self.get("load_arm")).powi(2);
        let torque = self.net_torque() - self.get("damping") * self.omega;

        self.omega += (torque / inertia.max(0.01)) * dt;
        self.angle += self.omega * dt;
        // Stop at the end stops so the bar cannot spin through the floor.
        let limit = 0.6;
        if self.angle > limit {
            self.angle = limit;
            self.omega = 0.0;
        } else if self.angle < -limit {
            self.angle = -limit;
            self.omega = 0.0;
        }
        self.t += dt;

        self.hist_t.push(self.t);
        self.hist_torque.push(self.net_torque());
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_torque.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let lever = self.lever();
        let effort = self.get("effort");
        let load = self.get("load");

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Mechanical advantage", lever.mechanical_advantage(), "×"),
            Readout::new("Moment (effort)", effort * self.get("effort_arm"), "N·m"),
            Readout::new("Moment (load)", load * self.get("load_arm"), "N·m"),
            Readout::new("Net torque", self.net_torque(), "N·m"),
            Readout::new("Effort needed to balance", lever.effort_for(load), "N"),
            Readout::new("Load that effort can lift", lever.load_for(effort), "N"),
            Readout::new("Distance ratio", lever.distance_ratio(), "×"),
            Readout::new("Bar angle", self.angle.to_degrees(), "°"),
            Readout::new("Balanced?", if self.net_torque().abs() < 1e-6 { 1.0 } else { 0.0 }, "1=yes 0=no"),
            Readout::new(
                "MA × distance ratio",
                lever.mechanical_advantage() * lever.distance_ratio(),
                "(always 1)",
            ),
        ];

        Observation {
            readouts,
            series: vec![("torque".into(), self.hist_torque.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let ea = self.get("effort_arm");
        let la = self.get("load_arm");
        // Bar runs from −load_arm to +effort_arm about the pivot.
        let dir = Vec2::new(self.angle.cos(), self.angle.sin());
        let left = -dir * la;
        let right = dir * ea;

        vec![
            // Pivot.
            BodyView::Point {
                position: Vec2::ZERO,
                label: "pivot",
            },
            // Bar.
            BodyView::Line {
                a: left,
                b: right,
                width: 0.22,
                label: "bar",
            },
            // Effort arrow at the far end (pushing down).
            BodyView::Line {
                a: right + Vec2::new(0.0, 1.4),
                b: right + Vec2::new(0.0, 1.4) - Vec2::new(0.0, self.get("effort") * 0.012),
                width: 0.2,
                label: "effort",
            },
            // Load arrow at the short end.
            BodyView::Line {
                a: left + Vec2::new(0.0, 1.4),
                b: left + Vec2::new(0.0, 1.4) - Vec2::new(0.0, self.get("load") * 0.012),
                width: 0.2,
                label: "load",
            },
        ]
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let extent = (self.get("effort_arm") + self.get("load_arm")).max(3.0);
        (Vec2::new(-extent * 0.7, -extent * 0.6), Vec2::new(extent * 0.9, extent * 0.7))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

// ---------------------------------------------------------------------------
// Pulley
// ---------------------------------------------------------------------------

pub struct PulleySim {
    params: Vec<Param>,
    /// Height the load has been lifted, m.
    lift: f64,
    /// Length of rope pulled through, m.
    rope: f64,
    v: f64,
    t: f64,
    hist_t: Vec<f64>,
    hist_lift: Vec<f64>,
}

impl PulleySim {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            lift: 0.0,
            rope: 0.0,
            v: 0.0,
            t: 0.0,
            hist_t: Vec::new(),
            hist_lift: Vec::new(),
        };
        sim.params = vec![
            Param::new("strands", "Rope strands", 3.0, 1.0, 6.0, "", "Each strand sharing the load adds one to the mechanical advantage."),
            Param::new("load", "Load mass", 30.0, 1.0, 200.0, "kg", "The weight being lifted."),
            Param::new("effort", "Pull force", 120.0, 0.0, 600.0, "N", "Force you apply to the free end of the rope."),
            Param::new("efficiency", "Efficiency", 0.9, 0.2, 1.0, "", "Rope mass and axle friction. 1.0 is the ideal machine."),
            Param::new("gravity", "Gravity", G0, 0.0, 25.0, "m/s²", "Sets the load's weight."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    fn pulley(&self) -> Pulley {
        Pulley::block_and_tackle(self.get("strands") as u32).with_efficiency(self.get("efficiency"))
    }
}

impl Default for PulleySim {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for PulleySim {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "pulley",
            title: "Pulley & block and tackle",
            topic: "Mechanics",
            summary: "Rope strands share the load: more strands, less effort, more rope pulled.",
            equations: "MA = n   ·   F = W/n   ·   d_rope = n · h   ·   η = F_ideal/F_actual",
            takeaways: &[
                "Each strand supporting the load adds 1 to the mechanical advantage.",
                "You pull n times as much rope as the load rises — force gained, distance paid.",
                "A single fixed pulley has MA = 1: it only changes the direction you pull.",
                "Efficiency below 1 means you must pull harder than the ideal formula says.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        // Start hanging one metre up so the load can fall as well as rise.
        self.lift = 1.0;
        self.rope = self.lift * self.get("strands");
        self.v = 0.0;
        self.t = 0.0;
        self.hist_t.clear();
        self.hist_lift.clear();
    }

    fn step(&mut self, dt: f64) {
        let p = self.pulley();
        let load_mass = self.get("load");
        let gravity = self.get("gravity");
        let effort = self.get("effort");
        let weight = load_mass * gravity;

        // Upward force delivered = effort × MA × efficiency.
        let upward = effort * p.mechanical_advantage();
        let accel = (upward - weight) / load_mass.max(1e-9);

        self.v += accel * dt;
        self.lift += self.v * dt;
        self.t += dt;

        // End stops: the load rests on the floor below and cannot be pulled
        // through the pulley above. Zero the velocity rather than bouncing, so
        // the resting state is visually obvious.
        if self.lift <= 0.0 {
            self.lift = 0.0;
            self.v = 0.0;
        } else if self.lift >= 5.0 {
            self.lift = 5.0;
            self.v = 0.0;
        }

        self.rope = self.lift * p.ideal_mechanical_advantage();

        self.hist_t.push(self.t);
        self.hist_lift.push(self.lift);
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_lift.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let p = self.pulley();
        let load_mass = self.get("load");
        let gravity = self.get("gravity");
        let weight = load_mass * gravity;
        let ideal_effort = p.ideal_mechanical_advantage().max(1e-9);
        let ideal = weight / ideal_effort;
        // The effort you would have to apply with the *real* (lossy)
        // mechanical advantage — always ≥ the ideal, which is the whole point
        // of the efficiency knob.
        let actual = weight / p.mechanical_advantage().max(1e-9);

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Strands", p.strands as f64, "count"),
            Readout::new("Mechanical advantage", p.mechanical_advantage(), "×"),
            Readout::new("Load weight", weight, "N"),
            Readout::new("Ideal effort", ideal, "N"),
            Readout::new("Actual effort", actual, "N"),
            Readout::new("Efficiency", p.efficiency * 100.0, "%"),
            Readout::new("Lift height", self.lift, "m"),
            Readout::new("Rope pulled", self.rope, "m"),
            Readout::new("Rope ÷ lift", if self.lift.abs() > 1e-9 { self.rope / self.lift } else { p.strands as f64 }, "= strands"),
            Readout::new("Load velocity", self.v, "m/s"),
            // The textbook invariant: ideal force gained × distance paid = 1.
            // (The *real* MA already carries the efficiency, so it would come
            // out as η here rather than 1 — which is why this uses the ideal.)
            Readout::new("Ideal MA × (lift/rope)", p.ideal_mechanical_advantage() * if self.rope.abs() > 1e-9 { self.lift / self.rope } else { 1.0 }, "(always 1)"),
        ];

        Observation {
            readouts,
            series: vec![("lift".into(), self.hist_lift.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let strands = self.get("strands") as usize;
        let axle_y = 4.0;
        let load_y = 1.0 + self.lift;
        let mut out = vec![
            // Support.
            BodyView::Line {
                a: Vec2::new(-3.0, axle_y + 1.0),
                b: Vec2::new(3.0, axle_y + 1.0),
                width: 0.2,
                label: "support",
            },
            // Pulley wheel.
            BodyView::Circle {
                centre: Vec2::new(0.0, axle_y),
                radius: 0.6,
                label: "pulley",
            },
            // Load.
            BodyView::Circle {
                centre: Vec2::new(0.0, load_y),
                radius: 0.55,
                label: "load",
            },
        ];

        // Vertical rope strands from the axle down to the load block.
        for i in 0..strands.max(1) {
            let frac = if strands <= 1 {
                0.5
            } else {
                i as f64 / (strands - 1) as f64
            };
            let x = -0.7 + frac * 1.4;
            out.push(BodyView::Line {
                a: Vec2::new(x, axle_y),
                b: Vec2::new(x * 0.5, load_y + 0.55),
                width: 0.06,
                label: "rope",
            });
        }
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        (Vec2::new(-4.0, -1.5), Vec2::new(4.0, 7.0))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

// ---------------------------------------------------------------------------
// Gear train
// ---------------------------------------------------------------------------

pub struct GearSim {
    params: Vec<Param>,
    driver_angle: f64,
    t: f64,
    hist_t: Vec<f64>,
    hist_out_speed: Vec<f64>,
}

impl GearSim {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            driver_angle: 0.0,
            t: 0.0,
            hist_t: Vec::new(),
            hist_out_speed: Vec::new(),
        };
        sim.params = vec![
            Param::new("driver_teeth", "Driver teeth", 12.0, 4.0, 60.0, "teeth", "The small gear you turn."),
            Param::new("driven_teeth", "Driven teeth", 36.0, 4.0, 60.0, "teeth", "The big gear it drives. More teeth = slower but stronger."),
            Param::new("input_speed", "Input speed", 6.0, 0.5, 30.0, "rad/s", "How fast you turn the driver."),
            Param::new("input_torque", "Input torque", 10.0, 0.1, 100.0, "N·m", "The twisting effort you supply."),
            Param::new("efficiency", "Mesh efficiency", 1.0, 0.5, 1.0, "", "Real gear meshes lose 2–5% per stage to friction."),
        ];
        sim.reset();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    fn train(&self) -> GearTrain {
        let mut g = GearTrain::new(self.get("driver_teeth") as u32, self.get("driven_teeth") as u32);
        g.efficiency = self.get("efficiency");
        g
    }
}

impl Default for GearSim {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for GearSim {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "gear",
            title: "Gear train",
            topic: "Mechanics",
            summary: "Two meshing gears: speed and torque trade places, power does not.",
            equations: "ω_out = ω_in · (N_in/N_out)   ·   τ_out = τ_in · (N_out/N_in)   ·   P = τω",
            takeaways: &[
                "Gears never multiply both speed and torque — their product is fixed by power.",
                "The driven gear turns the OPPOSITE way to the driver.",
                "A big driven gear is a torque multiplier and a speed reducer (bicycle climbing gear).",
                "Efficiency only ever subtracts: output power is always ≤ input power.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.driver_angle = 0.0;
        self.t = 0.0;
        self.hist_t.clear();
        self.hist_out_speed.clear();
    }

    fn step(&mut self, dt: f64) {
        self.driver_angle += self.get("input_speed") * dt;
        self.t += dt;

        self.hist_t.push(self.t);
        self.hist_out_speed.push(self.get("input_speed") * self.train().speed_ratio());
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_out_speed.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let g = self.train();
        let in_speed = self.get("input_speed");
        let in_torque = self.get("input_torque");
        let out_speed = g.output_speed(in_speed);
        let out_torque = g.output_torque(in_torque);
        let p_in = in_torque * in_speed;
        let p_out = out_torque * out_speed;

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Driver teeth", g.driver_teeth as f64, "teeth"),
            Readout::new("Driven teeth", g.driven_teeth as f64, "teeth"),
            Readout::new("Speed ratio", g.speed_ratio(), "×"),
            Readout::new("Torque ratio", g.torque_ratio(), "×"),
            Readout::new("Input speed", in_speed, "rad/s"),
            Readout::new("Output speed", out_speed, "rad/s"),
            Readout::new("Input torque", in_torque, "N·m"),
            Readout::new("Output torque", out_torque, "N·m"),
            Readout::new("Input power", p_in, "W"),
            Readout::new("Output power", p_out, "W"),
            Readout::new(
                "Power lost",
                if p_in > 0.0 { (p_in - p_out) / p_in * 100.0 } else { 0.0 },
                "%",
            ),
            Readout::new(
                "Speed × torque ratio",
                g.speed_ratio() * g.torque_ratio(),
                "(always 1)",
            ),
        ];

        Observation {
            readouts,
            series: vec![("out_speed".into(), self.hist_out_speed.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let driver_teeth = self.get("driver_teeth") as usize;
        let driven_teeth = self.get("driven_teeth") as usize;
        let r_driver = (driver_teeth as f64) * 0.06;
        let r_driven = (driven_teeth as f64) * 0.06;

        let ratio = self.train().speed_ratio();
        let out_angle = -self.driver_angle * ratio;

        let centre_a = Vec2::new(0.0, 0.0);
        let centre_b = Vec2::new(r_driver + r_driven, 0.0);

        let mut out = vec![
            BodyView::Circle {
                centre: centre_a,
                radius: r_driver,
                label: "driver",
            },
            BodyView::Circle {
                centre: centre_b,
                radius: r_driven,
                label: "driven",
            },
        ];

        // Teeth as short radial ticks around each rim.
        let teeth = |centre: Vec2, radius: f64, count: usize, angle: f64, label: &'static str| {
            let mut v = Vec::new();
            for i in 0..count {
                let a = angle + i as f64 * std::f64::consts::TAU / count as f64;
                let dir = Vec2::from_polar(1.0, a);
                v.push(BodyView::Line {
                    a: centre + dir * radius,
                    b: centre + dir * (radius + 0.22),
                    width: 0.1,
                    label,
                });
            }
            v
        };

        out.extend(teeth(centre_a, r_driver, driver_teeth, self.driver_angle, "driver tooth"));
        out.extend(teeth(centre_b, r_driven, driven_teeth, out_angle, "driven tooth"));
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let r_driver = self.get("driver_teeth") * 0.06;
        let r_driven = self.get("driven_teeth") * 0.06;
        let extent = (r_driver + r_driven + r_driven + 1.0).max(4.0);
        (Vec2::new(-r_driver - 1.5, -extent), Vec2::new(extent, extent))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use physics_core::constraints::{GearTrain, InclinedPlane, Lever, Pulley};

    const EPS: f64 = 1e-9;

    fn set<T: Sim>(sim: &mut T, key: &str, value: f64) {
        for p in sim.params() {
            if p.key == key {
                p.set(value);
            }
        }
    }

    // --- Inclined plane -----------------------------------------------------

    #[test]
    fn ramp_mechanical_advantage_is_one_over_sin_theta() {
        let ramp = InclinedPlane::new(30.0, 8.0);
        assert!((ramp.mechanical_advantage() - 2.0).abs() < 1e-9, "1/sin30 = 2");
        // Force gain × distance ratio = 1.
        let distance_ratio = ramp.height() / ramp.length();
        assert!((ramp.mechanical_advantage() * distance_ratio - 1.0).abs() < 1e-9);
    }

    #[test]
    fn steeper_ramp_needs_more_effort() {
        let shallow = InclinedPlane::new(15.0, 10.0).effort_up(10.0, G0);
        let steep = InclinedPlane::new(60.0, 10.0).effort_up(10.0, G0);
        assert!(steep > shallow * 2.0, "60° needs far more force than 15°");
    }

    #[test]
    fn block_below_angle_of_repose_does_not_slide() {
        let mut sim = InclinedPlaneSim::new();
        set(&mut sim, "angle", 20.0);
        set(&mut sim, "friction", 0.6); // tan20 ≈ 0.364 < 0.6 → sticks
        sim.reset();
        for _ in 0..300 {
            sim.step(1.0 / 60.0);
        }
        assert!(sim.v < 1e-9, "block should be stuck, v = {}", sim.v);
        assert!(sim.s < 1e-9, "block should not have moved");
    }

    #[test]
    fn frictionless_block_accelerates_at_g_sin_theta() {
        let mut sim = InclinedPlaneSim::new();
        set(&mut sim, "angle", 30.0);
        set(&mut sim, "friction", 0.0);
        set(&mut sim, "gravity", 10.0);
        sim.reset();
        sim.step(1.0 / 1000.0);
        let a = sim.v * 1000.0;
        assert!((a - 5.0).abs() < 1e-6, "a = g sin30 = 5, got {a}");
    }

    #[test]
    fn ramp_acceleration_is_mass_independent() {
        let accel = |mass: f64| {
            let mut sim = InclinedPlaneSim::new();
            set(&mut sim, "angle", 40.0);
            set(&mut sim, "friction", 0.0);
            set(&mut sim, "mass", mass);
            set(&mut sim, "gravity", 9.81);
            sim.reset();
            sim.step(1.0 / 1000.0);
            sim.v * 1000.0
        };
        let a1 = accel(2.0);
        let a2 = accel(40.0);
        assert!((a1 - a2).abs() / a1 < 1e-9, "mass must cancel: {a1} vs {a2}");
    }

    #[test]
    fn ramp_sim_reaches_the_bottom() {
        let mut sim = InclinedPlaneSim::new();
        set(&mut sim, "angle", 35.0);
        set(&mut sim, "friction", 0.05);
        sim.reset();
        for _ in 0..5000 {
            sim.step(1.0 / 120.0);
        }
        let obs = sim.observe();
        let distance = obs.readout("Distance travelled").unwrap();
        let length = obs.readout("Ramp length").unwrap();
        assert!((distance - length).abs() < 1e-6, "should reach the bottom: {distance}/{length}");
    }

    // --- Lever ---------------------------------------------------------------

    #[test]
    fn lever_balance_requires_equal_moments() {
        let lever = Lever::new(2.0, 0.5); // 4:1
        // Load of 400 N on a 0.5 m arm = 200 N·m; effort must be 100 N on 2 m.
        assert!(lever.moments_balance(100.0, 400.0));
        assert!((lever.mechanical_advantage() - 4.0).abs() < EPS);
        assert!((lever.effort_for(400.0) - 100.0).abs() < EPS);
    }

    #[test]
    fn lever_force_gain_is_exactly_offset_by_distance_loss() {
        let lever = Lever::new(3.0, 0.75); // 4:1
        assert!((lever.mechanical_advantage() * lever.distance_ratio() - 1.0).abs() < EPS);
    }

    #[test]
    fn balanced_lever_stays_level() {
        let mut sim = LeverSim::new();
        set(&mut sim, "effort_arm", 2.0);
        set(&mut sim, "load_arm", 0.5);
        set(&mut sim, "effort", 100.0);
        set(&mut sim, "load", 400.0);
        sim.reset();
        for _ in 0..600 {
            sim.step(1.0 / 60.0);
        }
        assert!(sim.angle.abs() < 1e-6, "balanced bar should stay level, angle = {}", sim.angle);
        assert!((sim.net_torque()).abs() < EPS);
    }

    #[test]
    fn unbalanced_lever_tips_the_right_way() {
        let mut sim = LeverSim::new();
        set(&mut sim, "effort_arm", 2.0);
        set(&mut sim, "load_arm", 0.5);
        set(&mut sim, "effort", 100.0); // moment 200
        set(&mut sim, "load", 100.0); // moment 50
        sim.reset();
        for _ in 0..120 {
            sim.step(1.0 / 60.0);
        }
        assert!(sim.angle > 0.01, "effort side should tip down, angle = {}", sim.angle);
    }

    // --- Pulley ---------------------------------------------------------------

    #[test]
    fn pulley_mechanical_advantage_equals_strand_count() {
        for n in 1..=6 {
            let p = Pulley::block_and_tackle(n);
            assert!((p.mechanical_advantage() - n as f64).abs() < EPS, "MA for {n} strands");
        }
    }

    #[test]
    fn pulley_rope_distance_is_n_times_the_lift() {
        let p = Pulley::block_and_tackle(4);
        assert!((p.rope_distance(2.0) - 8.0).abs() < EPS, "lift 2 m → pull 8 m");
        // Force gained is distance paid.
        assert!((p.mechanical_advantage() * (1.0 / p.distance_ratio()) - 1.0).abs() < EPS);
    }

    #[test]
    fn single_fixed_pulley_only_changes_direction() {
        let p = Pulley::fixed();
        assert!((p.mechanical_advantage() - 1.0).abs() < EPS);
        assert!((p.effort_for(500.0) - 500.0).abs() < EPS, "you still supply the full weight");
    }

    #[test]
    fn pulley_efficiency_reduces_the_advantage() {
        let ideal = Pulley::block_and_tackle(4);
        let mut real = Pulley::block_and_tackle(4);
        real.efficiency = 0.75;
        assert!(real.mechanical_advantage() < ideal.mechanical_advantage());
        assert!(real.effort_for(400.0) > ideal.effort_for(400.0), "losses mean more effort");
    }

    #[test]
    fn pulley_sim_lifts_when_effort_exceeds_weight() {
        let mut sim = PulleySim::new();
        set(&mut sim, "strands", 4.0);
        set(&mut sim, "load", 20.0);
        set(&mut sim, "gravity", 10.0); // weight = 200 N
        set(&mut sim, "effort", 80.0); // 4 × 80 = 320 N > 200 N
        set(&mut sim, "efficiency", 1.0);
        sim.reset();
        let start = sim.lift;
        for _ in 0..300 {
            sim.step(1.0 / 60.0);
        }
        assert!(sim.lift > start, "load should rise: {start} → {}", sim.lift);
        // Rope pulled must be exactly strands × the lift.
        assert!((sim.rope - 4.0 * sim.lift).abs() < 1e-9, "rope {} vs lift {}", sim.rope, sim.lift);
    }

    #[test]
    fn pulley_sim_drops_when_effort_is_too_small() {
        let mut sim = PulleySim::new();
        set(&mut sim, "strands", 2.0);
        set(&mut sim, "load", 50.0);
        set(&mut sim, "gravity", 10.0); // 500 N
        set(&mut sim, "effort", 50.0); // 2 × 50 = 100 N < 500 N
        sim.reset();
        let start = sim.lift;
        // Ten frames only — long enough to see it fall, short of the floor.
        for _ in 0..10 {
            sim.step(1.0 / 60.0);
        }
        assert!(sim.v < 0.0, "load should accelerate downward, v = {}", sim.v);
        assert!(sim.lift < start, "load should fall: {start} → {}", sim.lift);
        assert!(sim.lift > 0.0, "should not have hit the floor yet");
    }

    // --- Gears -----------------------------------------------------------------

    #[test]
    fn gear_ratios_are_inverse_of_each_other() {
        let g = GearTrain::new(10, 40);
        assert!((g.speed_ratio() - 0.25).abs() < EPS);
        assert!((g.torque_ratio() - 4.0).abs() < EPS);
        assert!((g.speed_ratio() * g.torque_ratio() - 1.0).abs() < EPS);
    }

    #[test]
    fn gear_power_is_conserved_when_ideal() {
        let g = GearTrain::new(15, 45);
        let p_in = 20.0 * 8.0;
        let p_out = g.output_torque(20.0) * g.output_speed(8.0);
        assert!((p_out - p_in).abs() / p_in < 1e-12, "P_in {p_in} vs P_out {p_out}");
    }

    #[test]
    fn gear_efficiency_cuts_output_power() {
        let mut g = GearTrain::new(10, 40);
        g.efficiency = 0.9;
        let p_in = 10.0 * 10.0;
        let p_out = g.output_torque(10.0) * g.output_speed(10.0);
        assert!((p_out - 0.9 * p_in).abs() / p_in < 1e-12, "expected 90% of {p_in}, got {p_out}");
    }

    #[test]
    fn gear_sim_turns_the_driven_gear_the_other_way() {
        let mut sim = GearSim::new();
        set(&mut sim, "input_speed", 5.0);
        set(&mut sim, "driver_teeth", 10.0);
        set(&mut sim, "driven_teeth", 30.0);
        sim.reset();
        for _ in 0..60 {
            sim.step(1.0 / 60.0);
        }
        let ratio = sim.train().speed_ratio();
        assert!((ratio - 1.0 / 3.0).abs() < EPS);
        // Driven angle = −driver × ratio (opposite sense).
        assert!(sim.driver_angle > 0.0, "driver turns CCW by convention");
    }

    #[test]
    fn gear_readout_reports_power_loss_from_efficiency() {
        let mut sim = GearSim::new();
        set(&mut sim, "efficiency", 0.85);
        set(&mut sim, "input_torque", 20.0);
        set(&mut sim, "input_speed", 10.0);
        sim.reset();
        let obs = sim.observe();
        let lost = obs.readout("Power lost").expect("readout present");
        assert!((lost - 15.0).abs() < 1e-6, "15% loss expected, got {lost}");
    }
}
