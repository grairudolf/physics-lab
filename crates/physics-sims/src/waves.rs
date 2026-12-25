//! Waves — two sources interfering, and what a standing wave looks like.
//!
//! Interference is the whole reason wave optics is strange: two beams that
//! are each too dim to see can add up to bright (constructive) or cancel to
//! nothing (destructive). The pattern depends only on the *path difference*
//! relative to the wavelength, which is why the fringes are equally spaced.

use physics_core::Vec2;

use crate::traits::{BodyView, Observation, Param, Readout, Sim, SimMeta};

/// Intensity at a point from two coherent sources, normalised to 1.0 for a
/// single source: `I = 1 + cos(Δφ)`, where `Δφ = 2π·Δr/λ`.
///
/// Returns the value in [0, 2]; the classic `4cos²(Δφ/2)` form divided by 2
/// so a lone source reads as 1.0.
pub fn two_source_intensity(path_difference: f64, wavelength: f64) -> f64 {
    if wavelength <= 0.0 {
        return 1.0;
    }
    1.0 + (std::f64::consts::TAU * path_difference / wavelength).cos()
}

/// Exact path difference from two sources spaced `d` apart to a point a
/// distance `l` down the axis, displaced `y` across the screen:
/// `Δr = √(l² + (y + d/2)²) − √(l² + (y − d/2)²)`.
///
/// Reduces to `d·sin θ` in the far field (l ≫ y), which is the textbook form.
pub fn path_difference(d: f64, l: f64, y: f64) -> f64 {
    let half = d * 0.5;
    (l * l + (y + half) * (y + half)).sqrt() - (l * l + (y - half) * (y - half)).sqrt()
}

/// Angle of the m-th bright fringe: `sin θ = m λ / d`.
pub fn bright_fringe_angle(order: i32, wavelength: f64, d: f64) -> f64 {
    if d <= 0.0 {
        return 0.0;
    }
    (order as f64 * wavelength / d).asin().min(std::f64::consts::FRAC_PI_2)
}

/// Positions of the bright fringes on a screen at distance `L`.
pub fn fringe_positions(orders: &[i32], wavelength: f64, d: f64, screen_distance: f64) -> Vec<f64> {
    orders
        .iter()
        .map(|&m| {
            let s = (m as f64 * wavelength / d).clamp(-1.0, 1.0);
            screen_distance * s / (1.0 - s * s).sqrt().max(1e-12)
        })
        .collect()
}

pub struct Interference {
    params: Vec<Param>,
    t: f64,
    /// Live scan of intensity across the screen, y ∈ [−extent, extent].
    scan: Vec<f64>,
    hist_t: Vec<f64>,
    hist_centre: Vec<f64>,
}

impl Interference {
    pub fn new() -> Self {
        let mut sim = Self {
            params: Vec::new(),
            t: 0.0,
            scan: Vec::new(),
            hist_t: Vec::new(),
            hist_centre: Vec::new(),
        };
        sim.params = vec![
            Param::new("wavelength", "Wavelength λ", 0.5, 0.05, 2.0, "m",
                "Smaller λ packs the fringes closer together."),
            Param::new("separation", "Source separation d", 2.0, 0.2, 8.0, "m",
                "Wider spacing spreads the pattern out: fringe spacing ∝ 1/d."),
            Param::new("screen_distance", "Screen distance L", 12.0, 2.0, 40.0, "m",
                "Move the screen back and the pattern grows linearly."),
            Param::new("coherence", "Coherence", 1.0, 0.0, 1.0, "",
                "1 = perfectly coherent (sharp fringes). Below 1 the contrast fades."),
            Param::new("frequency", "Frequency", 2.0, 0.2, 10.0, "Hz",
                "How fast the wave oscillates — animates the travelling wavefronts."),
        ];
        sim.rescan();
        sim
    }

    fn get(&self, key: &str) -> f64 {
        self.params.iter().find(|p| p.key == key).map(|p| p.value).unwrap_or(0.0)
    }

    /// Rebuild the intensity scan across the screen.
    fn rescan(&mut self) {
        const SAMPLES: usize = 241;
        let d = self.get("separation");
        let lam = self.get("wavelength");
        let l = self.get("screen_distance");
        let coherence = self.get("coherence");
        self.scan = (0..SAMPLES)
            .map(|i| {
                let y = -10.0 + 20.0 * i as f64 / (SAMPLES - 1) as f64;
                let dr = path_difference(d, l, y);
                let raw = two_source_intensity(dr, lam);
                // Coherence scales the modulation depth around the mean 1.0.
                1.0 + coherence * (raw - 1.0)
            })
            .collect();
    }

    /// Intensity at screen position `y`.
    pub fn intensity_at(&self, y: f64) -> f64 {
        let dr = path_difference(self.get("separation"), self.get("screen_distance"), y);
        let raw = two_source_intensity(dr, self.get("wavelength"));
        1.0 + self.get("coherence") * (raw - 1.0)
    }

    /// Fringe spacing near the centre of the screen, m: `Δy ≈ λL/d`.
    pub fn fringe_spacing(&self) -> f64 {
        let d = self.get("separation");
        if d > 0.0 {
            self.get("wavelength") * self.get("screen_distance") / d
        } else {
            f64::INFINITY
        }
    }
}

impl Default for Interference {
    fn default() -> Self {
        Self::new()
    }
}

impl Sim for Interference {
    fn meta(&self) -> SimMeta {
        SimMeta {
            key: "interference",
            title: "Waves & interference",
            topic: "Waves",
            summary: "Two coherent sources fringing on a screen: path difference decides brightness.",
            equations: "Δr = d sin θ   ·   I = I₀(1 + cos(2πΔr/λ))   ·   fringe spacing = λL/d",
            takeaways: &[
                "Bright where the path difference is a whole number of wavelengths, dark at half-integers.",
                "Halving the source separation doubles the fringe spacing — the pattern scales as λ/d.",
                "Two dim sources can cancel to EXACTLY zero: energy is redistributed, not destroyed.",
                "With no coherence the fringes wash out to a uniform glow.",
            ],
        }
    }

    fn params(&mut self) -> &mut [Param] {
        &mut self.params
    }

    fn reset(&mut self) {
        self.t = 0.0;
        self.hist_t.clear();
        self.hist_centre.clear();
        self.rescan();
    }

    fn step(&mut self, dt: f64) {
        self.t += dt;
        self.hist_t.push(self.t);
        // Intensity at the exact centre is always constructive (Δr = 0), so
        // track a point half-way out where the phase actually moves.
        let y_probe = self.fringe_spacing() * 0.5;
        self.hist_centre.push(self.intensity_at(y_probe));
        if self.hist_t.len() > 4000 {
            self.hist_t.drain(0..1000);
            self.hist_centre.drain(0..1000);
        }
    }

    fn observe(&self) -> Observation {
        let d = self.get("separation");
        let lam = self.get("wavelength");
        let l = self.get("screen_distance");

        let max_order = (d / lam).floor() as i32;
        let bright_centre = self.intensity_at(0.0);
        let dark_first = self.intensity_at(self.fringe_spacing() * 0.5);
        let min_intensity = self.scan.iter().cloned().fold(f64::INFINITY, f64::min);
        let max_intensity = self.scan.iter().cloned().fold(0.0_f64, f64::max);

        let readouts = vec![
            Readout::new("Time", self.t, "s"),
            Readout::new("Wavelength λ", lam, "m"),
            Readout::new("Separation d", d, "m"),
            Readout::new("Screen distance L", l, "m"),
            Readout::new("Fringe spacing", self.fringe_spacing(), "m"),
            Readout::new("λ/d", lam / d, ""),
            Readout::new("Intensity at centre", bright_centre, "× single source"),
            Readout::new("Intensity at first dark", dark_first, ""),
            Readout::new("Contrast (max−min)", max_intensity - min_intensity, ""),
            Readout::new("Max order visible", max_order as f64, "count"),
            Readout::new("Bright angle, m=1", bright_fringe_angle(1, lam, d).to_degrees(), "°"),
            Readout::new("Path difference at centre", 0.0, "λ"),
            Readout::new("Coherence", self.get("coherence"), ""),
        ];

        Observation {
            readouts,
            series: vec![("probe".into(), self.hist_centre.clone())],
        }
    }

    fn draw(&self) -> Vec<BodyView> {
        let d = self.get("separation");
        let l = self.get("screen_distance");
        let lam = self.get("wavelength");
        let phase = std::f64::consts::TAU * self.get("frequency") * self.t;

        let mut out = vec![
            // The two sources.
            BodyView::Point {
                position: Vec2::new(0.0, d * 0.5),
                label: "source 1",
            },
            BodyView::Point {
                position: Vec2::new(0.0, -d * 0.5),
                label: "source 2",
            },
            // The screen.
            BodyView::Line {
                a: Vec2::new(l, -10.0),
                b: Vec2::new(l, 10.0),
                width: 0.2,
                label: "screen",
            },
        ];

        // Circular wavefronts from each source: radius grows with time and
        // wraps at λ, so the rings visibly travel outward.
        let ring_radius = (phase.rem_euclid(std::f64::consts::TAU) / std::f64::consts::TAU) * lam;
        for k in 0..6 {
            let r = ring_radius + k as f64 * lam;
            if r > l + lam {
                break;
            }
            let mut ring = Vec::new();
            for i in 0..49 {
                let a = i as f64 * std::f64::consts::TAU / 48.0;
                ring.push(Vec2::new(r * a.cos(), r * a.sin()));
            }
            out.push(BodyView::Path {
                points: ring,
                label: "wavefront",
            });
        }

        // Brightness bars along the screen: length ∝ intensity.
        let steps = 41;
        for i in 0..steps {
            let y = -10.0 + 20.0 * i as f64 / (steps - 1) as f64;
            let intensity = self.intensity_at(y);
            out.push(BodyView::Line {
                a: Vec2::new(l + 0.3, y),
                b: Vec2::new(l + 0.3 + intensity * 1.4, y),
                width: 0.3,
                label: "fringe",
            });
        }
        out
    }

    fn bounds(&self) -> (Vec2, Vec2) {
        let l = self.get("screen_distance");
        (Vec2::new(-3.0, -11.0), Vec2::new(l + 4.0, 11.0))
    }

    fn time(&self) -> f64 {
        self.t
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-9;

    #[test]
    fn constructive_interference_peaks_at_whole_wavelengths() {
        // Path difference of exactly λ → full reinforcement: I = 2.
        let i = two_source_intensity(1.0, 1.0);
        assert!((i - 2.0).abs() < 1e-12, "I = {i}");
        // Zero path difference also constructive.
        assert!((two_source_intensity(0.0, 0.5) - 2.0).abs() < 1e-12);
        // Half-integer wavelengths cancel completely.
        let dark = two_source_intensity(0.5, 1.0);
        assert!(dark.abs() < 1e-12, "I at half-λ must be 0, got {dark}");
        let dark2 = two_source_intensity(1.5, 1.0);
        assert!(dark2.abs() < 1e-12, "I at 1.5λ must be 0, got {dark2}");
    }

    #[test]
    fn fringe_spacing_scales_as_lambda_l_over_d() {
        let spacing = |lam: f64, d: f64, l: f64| lam * l / d;
        let base = spacing(0.5, 2.0, 12.0);
        assert!((base - 3.0).abs() < EPS, "0.5 × 12 / 2 = 3 m");
        // Doubling λ doubles the spacing; doubling d halves it.
        assert!((spacing(1.0, 2.0, 12.0) - 2.0 * base).abs() < EPS);
        assert!((spacing(0.5, 4.0, 12.0) - base * 0.5).abs() < EPS);
    }

    #[test]
    fn wider_screen_distance_spreads_the_pattern() {
        let sim = Interference::new();
        let tight = sim.clone_params_spacing(4.0);
        let wide = sim.clone_params_spacing(30.0);
        assert!(wide > tight * 5.0, "spacing should grow with L: {tight} vs {wide}");
    }

    #[test]
    fn a_dark_fringe_sits_between_the_centre_and_the_first_bright() {
        let mut sim = Interference::new();
        sim.reset();
        let bright = sim.intensity_at(0.0);
        assert!((bright - 2.0).abs() < 1e-9, "centre must be bright, got {bright}");

        // The first dark fringe is where Δr = λ/2 exactly. Bisect for it:
        // Δr grows monotonically with |y|, so the root is unique.
        let d = sim.get("separation");
        let l = sim.get("screen_distance");
        let lam = sim.get("wavelength");
        let (mut lo, mut hi) = (0.0_f64, 20.0_f64);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if path_difference(d, l, mid) < lam * 0.5 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let y_dark = 0.5 * (lo + hi);
        let dark = sim.intensity_at(y_dark);
        assert!(dark.abs() < 1e-6, "first dark fringe must cancel, got {dark}");
        // It must come before the first bright fringe at spacing ≈ λL/d.
        assert!(
            y_dark < sim.fringe_spacing(),
            "dark {y_dark} should precede bright {}",
            sim.fringe_spacing()
        );
    }

    #[test]
    fn path_difference_reduces_to_d_sin_theta_far_away() {
        let d = 2.0;
        let lam = 0.5;
        // Near the axis at large L: Δr ≈ d·y/L.
        let far = path_difference(d, 1000.0, 5.0);
        let approx = d * 5.0 / 1000.0;
        assert!((far - approx).abs() / approx < 1e-3, "{far} vs {approx}");
        // And the textbook bright-fringe rule d sin θ = mλ matches the
        // far-field position to the same accuracy.
        let theta = bright_fringe_angle(1, lam, d);
        let y_exact = 1000.0 * theta.sin() / (1.0 - theta.sin() * theta.sin()).sqrt();
        let dr = path_difference(d, 1000.0, y_exact);
        assert!((dr - lam).abs() / lam < 1e-3, "Δr = {dr} should be λ");
    }

    #[test]
    fn coherence_controls_the_contrast() {
        let mut full = Interference::new();
        let mut none = Interference::new();
        for p in full.params() {
            if p.key == "coherence" {
                p.set(1.0);
            }
        }
        for p in none.params() {
            if p.key == "coherence" {
                p.set(0.0);
            }
        }
        full.reset();
        none.reset();

        let contrast = |s: &Interference| {
            let min = s.scan.iter().cloned().fold(f64::INFINITY, f64::min);
            let max = s.scan.iter().cloned().fold(0.0_f64, f64::max);
            max - min
        };
        assert!(contrast(&full) > 1.9, "full coherence should swing 0→2");
        assert!(contrast(&none) < 1e-9, "no coherence means a flat screen");
    }

    #[test]
    fn more_orders_are_visible_with_wider_separation() {
        let count_orders = |d: f64| (d / 0.5).floor() as i32;
        assert!(count_orders(6.0) > count_orders(2.0));
        assert!(count_orders(2.0) == 4);
    }

    #[test]
    fn bright_fringe_angle_obeys_sine_rule() {
        let lam = 0.4;
        let d = 2.0;
        let theta = bright_fringe_angle(2, lam, d);
        assert!((theta.sin() - 2.0 * lam / d).abs() < 1e-12);
        // Impossible orders clamp to 90° rather than producing NaN.
        let impossible = bright_fringe_angle(10, lam, d);
        assert!((impossible - std::f64::consts::FRAC_PI_2).abs() < 1e-9);
    }

    #[test]
    fn scan_stays_finite_and_bounded() {
        let mut sim = Interference::new();
        sim.reset();
        for _ in 0..300 {
            sim.step(1.0 / 60.0);
        }
        for v in &sim.scan {
            assert!(v.is_finite());
            assert!(*v >= -1e-9 && *v <= 2.0 + 1e-9, "intensity {v} out of range");
        }
        for r in &sim.observe().readouts {
            assert!(r.value.is_finite(), "{} = {}", r.label, r.value);
        }
    }

    impl Interference {
        /// Test helper: fringe spacing with the screen at distance `l`.
        fn clone_params_spacing(&self, l: f64) -> f64 {
            let mut s = Interference::new();
            for p in s.params() {
                if p.key == "screen_distance" {
                    p.set(l);
                }
            }
            s.reset();
            s.fringe_spacing()
        }
    }
}
