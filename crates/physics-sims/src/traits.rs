//! The contract every simulation implements.
//!
//! Keeping this tiny is the point: a topic only has to describe *itself*
//! (parameters, visuals, numbers) and both front-ends get it for free.

/// A tunable parameter a student can change.
#[derive(Clone, Debug)]
pub struct Param {
    /// Machine-readable key, e.g. `"mass"`.
    pub key: &'static str,
    /// Label shown in the UI, e.g. `"Mass"`.
    pub label: &'static str,
    pub value: f64,
    pub min: f64,
    pub max: f64,
    pub unit: &'static str,
    /// One-line explanation of what this knob does physically.
    pub hint: &'static str,
}

impl Param {
    pub fn new(
        key: &'static str,
        label: &'static str,
        value: f64,
        min: f64,
        max: f64,
        unit: &'static str,
        hint: &'static str,
    ) -> Self {
        Self {
            key,
            label,
            value,
            min,
            max,
            unit,
            hint,
        }
    }

    /// Fraction of the range the current value sits at (0..1), for sliders.
    pub fn fraction(&self) -> f64 {
        if (self.max - self.min).abs() < f64::EPSILON {
            return 0.0;
        }
        ((self.value - self.min) / (self.max - self.min)).clamp(0.0, 1.0)
    }

    /// Move to `fraction` of the range and clamp into `[min, max]`.
    pub fn set_fraction(&mut self, fraction: f64) {
        self.value = (self.min + fraction * (self.max - self.min)).clamp(self.min, self.max);
    }

    pub fn set(&mut self, value: f64) {
        self.value = value.clamp(self.min, self.max);
    }
}

/// A named numeric readout: what to print in a table and plot in a graph.
#[derive(Clone, Debug)]
pub struct Readout {
    pub label: &'static str,
    pub value: f64,
    pub unit: &'static str,
}

impl Readout {
    pub fn new(label: &'static str, value: f64, unit: &'static str) -> Self {
        Self {
            label,
            value,
            unit,
        }
    }
}

/// Current observable state of a simulation.
#[derive(Clone, Debug, Default)]
pub struct Observation {
    /// Values shown as a table / numeric readouts.
    pub readouts: Vec<Readout>,
    /// Time-series history for graphing: `(label, samples)`.
    pub series: Vec<(String, Vec<f64>)>,
}

impl Observation {
    pub fn readout(&self, label: &str) -> Option<f64> {
        self.readouts.iter().find(|r| r.label == label).map(|r| r.value)
    }
}

/// Something to draw: the GUI renders these, the CLI draws them as ASCII.
#[derive(Clone, Debug)]
pub enum BodyView {
    /// Filled circle at `centre` with `radius` metres.
    Circle {
        centre: physics_core::Vec2,
        radius: f64,
        label: &'static str,
    },
    /// Line segment between two points.
    Line {
        a: physics_core::Vec2,
        b: physics_core::Vec2,
        width: f64,
        label: &'static str,
    },
    /// A small marker (used for tracers and trace points).
    Point {
        position: physics_core::Vec2,
        label: &'static str,
    },
    /// A polyline path, e.g. an orbit or a trajectory.
    Path {
        points: Vec<physics_core::Vec2>,
        label: &'static str,
    },
}

/// Static description of a topic — shown in the list and never changes.
#[derive(Clone, Debug)]
pub struct SimMeta {
    /// Stable key used on the command line, e.g. `"projectile"`.
    pub key: &'static str,
    /// Human title, e.g. `"Projectile motion"`.
    pub title: &'static str,
    /// Curriculum group, e.g. `"Mechanics"`, `"Nuclear physics"`.
    pub topic: &'static str,
    /// One-sentence description.
    pub summary: &'static str,
    /// The equations this simulation demonstrates.
    pub equations: &'static str,
    /// What a student should notice when they play with it.
    pub takeaways: &'static [&'static str],
}

/// The simulation interface itself.
pub trait Sim {
    /// Static metadata.
    fn meta(&self) -> SimMeta;

    /// Tunable parameters (the knobs).
    fn params(&mut self) -> &mut [Param];

    /// Advance by `dt` seconds.
    fn step(&mut self, dt: f64);

    /// Reset to the initial conditions given the current parameters.
    fn reset(&mut self);

    /// Current numbers to display.
    fn observe(&self) -> Observation;

    /// Shapes to draw, in world coordinates.
    fn draw(&self) -> Vec<BodyView> {
        Vec::new()
    }

    /// World-space bounds the camera should fit: `(min, max)`.
    fn bounds(&self) -> (physics_core::Vec2, physics_core::Vec2) {
        (physics_core::Vec2::new(-10.0, -1.0), physics_core::Vec2::new(10.0, 10.0))
    }

    /// Seconds of simulated time elapsed.
    fn time(&self) -> f64 {
        0.0
    }

    /// Recommended simulation speed (multiplier applied by the front-end).
    fn default_speed(&self) -> f64 {
        1.0
    }
}
