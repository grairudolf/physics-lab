//! Energy bookkeeping.
//!
//! Every simulation reports its energy budget through [`EnergyBook`], which is
//! what makes the integrator comparison meaningful: a student sees kinetic +
//! potential stay flat with Verlet and climb with Euler.

use crate::vec::Vec2;

/// A snapshot of the energy in a system, in joules.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Energy {
    /// Translational kinetic energy, `½ m v²`.
    pub kinetic: f64,
    /// Rotational kinetic energy, `½ I ω²`.
    pub rotational: f64,
    /// Gravitational / elastic / any other stored potential energy.
    pub potential: f64,
    /// Energy removed by non-conservative forces (drag, friction) so far.
    pub dissipated: f64,
    /// Energy added by driving forces so far.
    pub supplied: f64,
}

impl Energy {
    /// Energy stored in the system (what conservation laws track).
    #[inline]
    pub fn mechanical(&self) -> f64 {
        self.kinetic + self.rotational + self.potential
    }

    /// Everything, including what left the system: should stay constant if the
    /// bookkeeping is complete.
    #[inline]
    pub fn total(&self) -> f64 {
        self.mechanical() + self.dissipated - self.supplied
    }
}

/// Tracks energy over time and reports how well it is conserved.
///
/// The headline number is [`EnergyBook::relative_drift`]: `|E − E₀| / |E₀|`.
/// For an undamped oscillator driven by a symplectic integrator this should
/// stay around `1e-3`; for explicit Euler it grows without bound.
#[derive(Clone, Debug)]
pub struct EnergyBook {
    initial: f64,
    min: f64,
    max: f64,
    latest: Energy,
    /// Number of samples folded into `min`/`max`.
    samples: usize,
}

impl Default for EnergyBook {
    fn default() -> Self {
        Self::new()
    }
}

impl EnergyBook {
    pub fn new() -> Self {
        Self {
            initial: 0.0,
            min: f64::INFINITY,
            max: f64::NEG_INFINITY,
            latest: Energy::default(),
            samples: 0,
        }
    }

    /// Start (or restart) tracking at the given energy.
    pub fn reset(&mut self, e: Energy) {
        self.initial = e.mechanical();
        self.min = self.initial;
        self.max = self.initial;
        self.latest = e;
        self.samples = 1;
    }

    /// Record a new sample.
    pub fn record(&mut self, e: Energy) {
        let m = e.mechanical();
        self.min = self.min.min(m);
        self.max = self.max.max(m);
        self.latest = e;
        self.samples += 1;
    }

    /// Most recent snapshot.
    pub fn latest(&self) -> Energy {
        self.latest
    }

    /// Total mechanical energy now.
    pub fn current(&self) -> f64 {
        self.latest.mechanical()
    }

    /// Reference energy (the value at `reset`).
    pub fn reference(&self) -> f64 {
        self.initial
    }

    /// `(max − min) / |E₀|` — how much the mechanical energy wobbled.
    ///
    /// A better quality measure than `|E − E₀|` alone, because a method can
    /// wander far and come back.
    pub fn spread(&self) -> f64 {
        if self.samples < 2 || self.initial.abs() < 1e-12 {
            return 0.0;
        }
        (self.max - self.min) / self.initial.abs()
    }

    /// `|E − E₀| / |E₀|` — the headline conservation number.
    pub fn relative_drift(&self) -> f64 {
        if self.initial.abs() < 1e-12 {
            return 0.0;
        }
        (self.current() - self.initial).abs() / self.initial.abs()
    }

    /// Peak mechanical energy reached — used to prove Euler pumps energy in.
    pub fn peak(&self) -> f64 {
        self.max
    }

    /// Lowest mechanical energy reached.
    pub fn trough(&self) -> f64 {
        self.min
    }
}

/// Potential energy of a mass `m` at height `h` above a reference level: `mgh`.
///
/// The "reference level" is arbitrary — only *differences* in potential energy
/// are physically meaningful, which is why the zero can be put anywhere.
pub fn gravitational_potential(mass: f64, g: f64, height: f64) -> f64 {
    mass * g * height
}

/// Elastic potential energy stored in a spring: `½ k x²`.
///
/// Quadratic in extension: doubling the stretch stores four times the energy.
pub fn spring_potential(k: f64, extension: f64) -> f64 {
    0.5 * k * extension * extension
}

/// Rotational kinetic energy: `½ I ω²`.
pub fn rotational_kinetic(inertia: f64, omega: f64) -> f64 {
    0.5 * inertia * omega * omega

}

/// Translational kinetic energy: `½ m v²`.
pub fn translational_kinetic(mass: f64, speed: f64) -> f64 {
    0.5 * mass * speed * speed
}

/// Work done by a constant force over a displacement: `W = F · d`.
///
/// Only the component of force *along* the displacement counts — pushing a
/// wall sideways does no work.
pub fn work(force: Vec2, displacement: Vec2) -> f64 {
    force.dot(displacement)
}

/// Power delivered by a force at a velocity: `P = F · v`, in watts.
pub fn power(force: Vec2, velocity: Vec2) -> f64 {
    force.dot(velocity)
}

/// Work–energy theorem check: change in kinetic energy should equal net work.
///
/// Returned as a residual so tests can assert it is near zero.
pub fn work_energy_residual(
    initial_kinetic: f64,
    final_kinetic: f64,
    net_work: f64,
) -> f64 {
    (final_kinetic - initial_kinetic) - net_work
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-9;

    #[test]
    fn mechanical_energy_sums_the_parts() {
        let e = Energy {
            kinetic: 10.0,
            rotational: 5.0,
            potential: 20.0,
            dissipated: 0.0,
            supplied: 0.0,
        };
        assert!((e.mechanical() - 35.0).abs() < EPS);
        assert!((e.total() - 35.0).abs() < EPS);
    }

    #[test]
    fn total_includes_dissipated_and_supplied() {
        let e = Energy {
            kinetic: 10.0,
            potential: 10.0,
            dissipated: 4.0,
            supplied: 3.0,
            ..Default::default()
        };
        // E_mech + left the system − entered the system
        assert!((e.total() - 21.0).abs() < EPS);
    }

    #[test]
    fn book_reports_zero_drift_for_constant_energy() {
        let mut book = EnergyBook::new();
        book.reset(Energy {
            potential: 50.0,
            ..Default::default()
        });
        for i in 0..100 {
            book.record(Energy {
                potential: 50.0 + i as f64 * 1e-15,
                kinetic: 0.0,
                ..Default::default()
            });
        }
        assert!(book.relative_drift() < 1e-12);
        assert!(book.spread() < 1e-12);
    }

    #[test]
    fn book_detects_energy_gain() {
        let mut book = EnergyBook::new();
        book.reset(Energy {
            kinetic: 100.0,
            ..Default::default()
        });
        book.record(Energy {
            kinetic: 150.0,
            ..Default::default()
        });
        assert!((book.relative_drift() - 0.5).abs() < EPS, "50% drift expected");
        assert!((book.peak() - 150.0).abs() < EPS);
    }

    #[test]
    fn spring_energy_is_quadratic_in_extension() {
        let e1 = spring_potential(100.0, 0.1);
        let e2 = spring_potential(100.0, 0.2);
        assert!((e2 - 4.0 * e1).abs() < EPS, "doubling x must quadruple E");
    }

    #[test]
    fn work_only_counts_the_along_component() {
        // Force perpendicular to displacement does no work.
        let w = work(Vec2::new(0.0, 100.0), Vec2::new(5.0, 0.0));
        assert!(w.abs() < EPS);
        let w = work(Vec2::new(3.0, 4.0), Vec2::new(2.0, 0.0));
        assert!((w - 6.0).abs() < EPS);
    }

    #[test]
    fn work_energy_theorem_holds() {
        // A2 N force over 5 m on a 4 kg mass starting from rest:
        // W = 10 J, so ΔKE = 10 J.
        let residual = work_energy_residual(0.0, 10.0, 10.0);
        assert!(residual.abs() < EPS);
    }

    #[test]
    fn power_equals_force_times_velocity() {
        let p = power(Vec2::new(10.0, 0.0), Vec2::new(3.0, 4.0));
        assert!((p - 30.0).abs() < EPS, "only the parallel component transmits power");
    }
}
