//! Numerical integrators — the heart of every simulation here.
//!
//! Why four methods instead of one? Because **the choice of integrator is a
//! physics decision**, not just an engineering one:
//!
//! | method | order | good for | typical failure |
//! |---|---|---|---|
//! | [`Method::Euler`] | 1 | quick demos, showing *what integration is* | energy grows without bound — the classic "ball gains energy out of nowhere" |
//! | [`Method::Symplectic`] | 1 | orbits, pendulums, anything oscillatory | still coarse, but energy stays bounded (no drift) |
//! | [`Method::Verlet`] | 2 | conservative systems, collisions | struggles with velocity-dependent drag |
//! | [`Method::Rk4`] | 4 | accuracy checks, stiff-ish teaching demos | 4× the cost, not symplectic |
//! | [`Method::Rk45`] | 4/5 | adaptive step size, sharp transients | overhead per step |
//!
//! A student can run the *same* pendulum under each and watch the total energy
//! flatline with the symplectic methods and climb with plain Euler.

/// A dynamical system in phase space.
///
/// States are flat `f64` slices. By convention (and required by the
/// symplectic methods) the layout is **coordinates first, velocities second**:
/// `[q0, q1, …, qn-1, v0, v1, …, vn-1]`, so `velocity_offset() == n`.
pub trait System {
    /// Total number of state entries (must be even for symplectic methods).
    fn dim(&self) -> usize;

    /// Write `dy/dt` for the current state into `out`.
    ///
    /// For a phase-space system the first half of `out` must equal the
    /// velocities held in `y`.
    fn deriv(&self, t: f64, y: &[f64], out: &mut [f64]);

    /// Index at which velocities begin. Defaults to `dim() / 2`.
    fn velocity_offset(&self) -> usize {
        self.dim() / 2
    }
}

/// Integration scheme. See the module docs for the trade-offs.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Method {
    /// Explicit (forward) Euler — first order, energy-drifting.
    Euler,
    /// Symplectic (semi-implicit) Euler — first order but energy-bounded.
    Symplectic,
    /// Störmer–Verlet — second order, symplectic.
    Verlet,
    /// Classical 4th-order Runge–Kutta — accurate, not symplectic.
    Rk4,
    /// Dormand–Prince RK4(5) with adaptive step sizing.
    Rk45,
}

impl Method {
    pub const ALL: [Method; 5] = [
        Method::Euler,
        Method::Symplectic,
        Method::Verlet,
        Method::Rk4,
        Method::Rk45,
    ];

    /// Human-readable name used in tables and the GUI menu.
    pub fn label(self) -> &'static str {
        match self {
            Method::Euler => "Euler",
            Method::Symplectic => "Symplectic Euler",
            Method::Verlet => "Verlet",
            Method::Rk4 => "Runge-Kutta 4",
            Method::Rk45 => "Runge-Kutta 4(5) adaptive",
        }
    }

    /// Short label for compact tables.
    pub fn short(self) -> &'static str {
        match self {
            Method::Euler => "Euler",
            Method::Symplectic => "Sympl.",
            Method::Verlet => "Verlet",
            Method::Rk4 => "RK4",
            Method::Rk45 => "RK45",
        }
    }

    /// Approximate number of derivative evaluations per step (cost proxy).
    pub fn evals_per_step(self) -> usize {
        match self {
            Method::Euler | Method::Symplectic => 1,
            Method::Verlet => 2,
            Method::Rk4 => 4,
            // 6 stages, plus a FSAL reuse and occasional error-control retries.
            Method::Rk45 => 6,
        }
    }

    /// Whether the method preserves phase-space volume (no secular energy drift).
    pub fn is_symplectic(self) -> bool {
        matches!(self, Method::Symplectic | Method::Verlet)
    }
}

/// Result of one adaptive step: the accepted increment and the step actually used.
pub struct StepReport {
    /// The step size that was taken (≤ the requested `dt` for adaptive methods).
    pub dt_used: f64,
    /// Estimated local truncation error (0.0 for fixed-step methods).
    pub error: f64,
}

/// Advance `y` in place by `dt` using `method`.
///
/// For [`Method::Rk45`] the step may be shortened to meet the tolerance; the
/// returned [`StepReport`] says how much was actually stepped.
pub fn step<S: System>(sys: &S, method: Method, t: f64, y: &mut [f64], dt: f64) -> StepReport {
    match method {
        Method::Euler => {
            let mut d = vec![0.0; sys.dim()];
            sys.deriv(t, y, &mut d);
            for (yi, di) in y.iter_mut().zip(d.iter()) {
                *yi += dt * di;
            }
            StepReport {
                dt_used: dt,
                error: 0.0,
            }
        }
        Method::Symplectic => {
            let n = sys.dim();
            let voff = sys.velocity_offset();
            debug_assert_eq!(n % 2, 0, "symplectic methods need even state dim");
            let mut d = vec![0.0; n];
            sys.deriv(t, y, &mut d);
            // 1. v += a·dt   (accelerations live in the second half of dy/dt)
            for i in voff..n {
                y[i] += dt * d[i];
            }
            // 2. q += v_new·dt
            for i in 0..voff {
                y[i] += dt * y[voff + i];
            }
            StepReport {
                dt_used: dt,
                error: 0.0,
            }
        }
        Method::Verlet => {
            let n = sys.dim();
            let voff = sys.velocity_offset();
            debug_assert_eq!(n % 2, 0, "Verlet needs even state dim");
            let mut d = vec![0.0; n];
            sys.deriv(t, y, &mut d);

            // Accelerations at the current state.
            let a_old: Vec<f64> = d[voff..n].to_vec();

            // q_new = q + v·dt + ½a·dt², and a provisional v = v + a·dt so that
            // the second derivative evaluation has a sensible state to read.
            for i in 0..voff {
                let q = y[i];
                let v = y[voff + i];
                let a = a_old[i];
                y[i] = q + v * dt + 0.5 * a * dt * dt;
                y[voff + i] = v + a * dt; // provisional; corrected below
            }

            // a_new at (t+dt, q_new, v_provisional)
            let mut d2 = vec![0.0; n];
            sys.deriv(t + dt, y, &mut d2);

            // v_new = v_provisional − a_old·dt + ½(a_old + a_new)·dt
            //       = v + ½(a_old + a_new)·dt
            for i in 0..voff {
                y[voff + i] = y[voff + i] - a_old[i] * dt + 0.5 * (a_old[i] + d2[voff + i]) * dt;
            }

            StepReport {
                dt_used: dt,
                error: 0.0,
            }
        }
        Method::Rk4 => {
            let n = sys.dim();
            let k1 = deriv_vec(sys, t, y);
            let y2 = axpy(y, &k1, dt * 0.5);
            let k2 = deriv_vec(sys, t + dt * 0.5, &y2);
            let y3 = axpy(y, &k2, dt * 0.5);
            let k3 = deriv_vec(sys, t + dt * 0.5, &y3);
            let y4 = axpy(y, &k3, dt);
            let k4 = deriv_vec(sys, t + dt, &y4);

            for i in 0..n {
                y[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
            StepReport {
                dt_used: dt,
                error: 0.0,
            }
        }
        Method::Rk45 => rk45_step(sys, t, y, dt),
    }
}

/// Convenience: take `n` fixed steps of `dt`.
pub fn integrate_n<S: System>(
    sys: &S,
    method: Method,
    mut t: f64,
    y: &mut [f64],
    dt: f64,
    n: usize,
) {
    for _ in 0..n {
        t += step(sys, method, t, y, dt).dt_used;
    }
}

fn deriv_vec<S: System>(sys: &S, t: f64, y: &[f64]) -> Vec<f64> {
    let mut d = vec![0.0; sys.dim()];
    sys.deriv(t, y, &mut d);
    d
}

fn axpy(y: &[f64], d: &[f64], scale: f64) -> Vec<f64> {
    y.iter().zip(d.iter()).map(|(a, b)| a + scale * b).collect()
}

/// Dormand–Prince RK4(5): one step with embedded error estimate.
///
/// Returns the step actually taken (possibly shortened so the local error
/// falls under the tolerance) and that error estimate.
fn rk45_step_with_retries<S: System>(
    sys: &S,
    t: f64,
    y: &mut [f64],
    dt: f64,
    retries: u32,
) -> StepReport {
    const ATOL: f64 = 1e-9;
    const RTOL: f64 = 1e-7;
    const MIN_FACTOR: f64 = 0.2;
    const MAX_FACTOR: f64 = 5.0;

    let n = sys.dim();
    // Dormand–Prince coefficients.
    const C: [f64; 6] = [0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0];
    const A2: [f64; 1] = [1.0 / 5.0];
    const A3: [f64; 2] = [3.0 / 40.0, 9.0 / 40.0];
    const A4: [f64; 3] = [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0];
    const A5: [f64; 4] = [
        19372.0 / 6561.0,
        -25360.0 / 2187.0,
        64448.0 / 6561.0,
        -212.0 / 729.0,
    ];
    const A6: [f64; 5] = [
        9017.0 / 3168.0,
        -355.0 / 33.0,
        46732.0 / 5247.0,
        49.0 / 176.0,
        -5103.0 / 18656.0,
    ];
    // 5th-order solution weights.
    const B5: [f64; 6] = [
        35.0 / 384.0,
        0.0,
        500.0 / 1113.0,
        125.0 / 192.0,
        -2187.0 / 6784.0,
        11.0 / 84.0,
    ];

    let mut k: Vec<Vec<f64>> = vec![vec![0.0; n]; 6];
    let mut stage = y.to_vec();
    let mut d = vec![0.0; n];

    // Stage 1: k1 = f(t, y)
    sys.deriv(t, y, &mut d);
    k[0] = d.clone();

    for s in 1..6 {
        let a: &[f64] = match s {
            1 => &A2,
            2 => &A3,
            3 => &A4,
            4 => &A5,
            5 => &A6,
            _ => unreachable!(),
        };
        for i in 0..n {
            let mut acc = y[i];
            for (j, aij) in a.iter().enumerate() {
                acc += aij * k[j][i] * dt;
            }
            stage[i] = acc;
        }
        sys.deriv(t + C[s] * dt, &stage, &mut d);
        k[s] = d.clone();
    }

    // 5th-order solution.
    let mut y5 = vec![0.0; n];
    for i in 0..n {
        let mut acc = y[i];
        for (s, bs) in B5.iter().enumerate() {
            acc += bs * k[s][i] * dt;
        }
        y5[i] = acc;
    }

    // 4th-order solution for the embedded error estimate.
    // The DP45 pair's 4th-order weights have SEVEN entries: the six stages plus
    // the FSAL stage at t+dt. They must sum to exactly 1.0 — dropping the last
    // one makes the error estimate systematically too large and the controller
    // rejects every step.
    const B4: [f64; 7] = [
        5179.0 / 57600.0,
        0.0,
        7571.0 / 16695.0,
        393.0 / 640.0,
        -92097.0 / 339200.0,
        187.0 / 2100.0,
        1.0 / 40.0,
    ];

    // y5 was just written into `stage`-independent form; evaluate the FSAL stage.
    let k7 = {
        let mut d7 = vec![0.0; n];
        sys.deriv(t + dt, &y5, &mut d7);
        d7
    };

    let mut y4 = vec![0.0; n];
    for i in 0..n {
        let mut acc = y[i];
        for (s, bs) in B4.iter().enumerate() {
            let kk = if s == 6 { &k7 } else { &k[s] };
            acc += bs * kk[i] * dt;
        }
        y4[i] = acc;
    }

    // Scaled error norm (RMS).
    let mut err = 0.0;
    for i in 0..n {
        let scale = ATOL + RTOL * y[i].abs().max(y5[i].abs());
        let r = (y5[i] - y4[i]) / scale;
        err += r * r;
    }
    err = (err / n as f64).sqrt();

    // Step-size controller: Euler method's error order is 1 for safety.
    let factor = if err <= 1e-12 {
        MAX_FACTOR
    } else {
        (0.9 / err).powf(0.2).clamp(MIN_FACTOR, MAX_FACTOR)
    };

    // Retry budget: a bounded number of rejections keeps a pathological
    // tolerance from stalling the simulation forever.
    const MAX_RETRIES: u32 = 40;

    if err <= 1.0 || retries >= MAX_RETRIES || dt * factor <= 1e-15 {
        y.copy_from_slice(&y5);
        StepReport {
            dt_used: dt,
            error: err,
        }
    } else {
        // Reject and retry with the reduced step. `factor` is floored at 0.2,
        // so the step shrinks geometrically and this terminates quickly.
        rk45_step_with_retries(sys, t, y, dt * factor, retries + 1)
    }
}

fn rk45_step<S: System>(sys: &S, t: f64, y: &mut [f64], dt: f64) -> StepReport {
    rk45_step_with_retries(sys, t, y, dt, 0)
}

/// A ready-made system: a damped, driven harmonic oscillator.
///
/// `ẍ + 2γ ẋ + ω₀² x = (F₀/m) cos(ω_d t)`
///
/// Used by the oscillations topic *and* by the tests below to demonstrate
/// that a driven oscillator near resonance blows up while a damped one settles.
pub struct HarmonicOscillator {
    /// Natural angular frequency ω₀ = √(k/m), rad/s.
    pub omega0: f64,
    /// Damping ratio ζ (dimensionless); γ = ζ·ω₀.
    pub zeta: f64,
    /// Drive frequency, rad/s.
    pub omega_d: f64,
    /// Drive amplitude divided by mass, m/s².
    pub drive_a: f64,
}

impl HarmonicOscillator {
    pub fn new(omega0: f64, zeta: f64) -> Self {
        Self {
            omega0,
            zeta,
            omega_d: omega0,
            drive_a: 0.0,
        }
    }

    /// Analytic steady-state amplitude of the driven response, in metres.
    pub fn steady_amplitude(&self) -> f64 {
        let r = self.omega_d / self.omega0;
        let denom = ((1.0 - r * r).powi(2) + (2.0 * self.zeta * r).powi(2)).sqrt();
        if denom > 0.0 {
            self.drive_a / (self.omega0 * self.omega0 * denom)
        } else {
            f64::INFINITY
        }
    }
}

impl System for HarmonicOscillator {
    fn dim(&self) -> usize {
        2
    }

    fn deriv(&self, t: f64, y: &[f64], out: &mut [f64]) {
        let x = y[0];
        let v = y[1];
        let gamma = self.zeta * self.omega0;
        let accel = -self.omega0 * self.omega0 * x
            - 2.0 * gamma * v
            + self.drive_a * (self.omega_d * t).cos();
        out[0] = v;
        out[1] = accel;
    }
}

/// Free fall (no drag): state is `[height, velocity]`.
///
/// Analytic solution: `h(t) = h₀ + v₀t − ½g t²`.
pub struct FreeFall {
    pub g: f64,
}

impl System for FreeFall {
    fn dim(&self) -> usize {
        2
    }
    fn deriv(&self, _t: f64, y: &[f64], out: &mut [f64]) {
        out[0] = y[1];
        out[1] = -self.g;
    }
}

/// Planar gravity: state is `[x, y, vx, vy]` with a central source at the origin.
///
/// This is what the gravitation and orbits topics integrate.
pub struct CentralGravity {
    /// Standard gravitational parameter μ = G·M, m³/s².
    pub mu: f64,
}

impl System for CentralGravity {
    fn dim(&self) -> usize {
        4
    }
    fn deriv(&self, _t: f64, y: &[f64], out: &mut [f64]) {
        let (x, h) = (y[0], y[1]);
        let (vx, vy) = (y[2], y[3]);
        let r2 = x * x + h * h;
        let r = r2.sqrt().max(1e-9);
        let a = -self.mu / (r2 * r);
        out[0] = vx;
        out[1] = vy;
        out[2] = a * x;
        out[3] = a * h;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec::constants::G0;

    /// Energy of a simple harmonic oscillator with ω₀ = 1: E = ½(v² + x²).
    fn energy(y: &[f64]) -> f64 {
        0.5 * (y[1] * y[1] + y[0] * y[0])
    }

    fn run(method: Method, steps: usize, dt: f64) -> f64 {
        let sys = HarmonicOscillator::new(1.0, 0.0); // undamped, ω₀ = 1
        let mut y = [1.0, 0.0]; // released from rest at x = 1
        let mut t = 0.0;
        for _ in 0..steps {
            t += step(&sys, method, t, &mut y, dt).dt_used;
        }
        energy(&y)
    }

    /// Energy of the oscillator at the initial conditions used by `run`.
    fn initial_energy() -> f64 {
        energy(&[1.0, 0.0]) // ½(v² + x²) = ½(0 + 1) = 0.5 J
    }

    #[test]
    fn euler_gains_energy() {
        // Euler on an oscillator is famously unstable: energy should *grow*.
        let e0 = initial_energy();
        let e_final = run(Method::Euler, 20_000, 0.01);
        assert!(
            e_final > e0 * 2.0,
            "expected Euler to pump energy in (got {e_final:.4} J from {e0} J)"
        );
    }

    #[test]
    fn symplectic_methods_conserve_energy() {
        for method in [Method::Symplectic, Method::Verlet] {
            let e_final = run(method, 4000, 0.01);
            let drift = (e_final - initial_energy()).abs() / initial_energy();
            assert!(
                drift < 0.05,
                "{:?} energy drifted by {drift:.5} (should be bounded)",
                method
            );
        }
    }

    #[test]
    fn plain_euler_drifts_more_than_symplectic_euler() {
        // The headline pedagogical comparison: same problem, same step size.
        let e0 = initial_energy();
        let euler = run(Method::Euler, 4000, 0.01);
        let symplectic = run(Method::Symplectic, 4000, 0.01);
        let d_euler = (euler - e0).abs() / e0;
        let d_sym = (symplectic - e0).abs() / e0;
        assert!(
            d_euler > d_sym * 10.0,
            "Euler drift ({d_euler:.4}) should dwarf symplectic drift ({d_sym:.4})"
        );
    }

    #[test]
    fn rk4_is_accurate() {
        // After a full period (2π) the oscillator returns to x = 1, v = 0.
        let sys = HarmonicOscillator::new(1.0, 0.0);
        let mut y = [1.0, 0.0];
        let mut t = 0.0;
        let period = std::f64::consts::TAU;
        let dt: f64 = 0.01;
        while t < period {
            let remaining = period - t;
            t += step(&sys, Method::Rk4, t, &mut y, dt.min(remaining)).dt_used;
        }
        assert!((y[0] - 1.0).abs() < 1e-6, "x should return to 1, got {}", y[0]);
        assert!(y[1].abs() < 1e-6, "v should return to 0, got {}", y[1]);
    }

    #[test]
    fn free_fall_matches_analytic_solution() {
        let sys = FreeFall { g: G0 };
        let h0 = 100.0;
        let v0 = 10.0;
        let mut y = [h0, v0];
        let mut t = 0.0;
        let dt: f64 = 0.001;
        let total = 2.0;
        while t < total {
            let remaining = total - t;
            t += step(&sys, Method::Rk4, t, &mut y, dt.min(remaining)).dt_used;
        }
        let expected_h = h0 + v0 * total - 0.5 * G0 * total * total;
        let expected_v = v0 - G0 * total;
        assert!((y[0] - expected_h).abs() < 1e-6, "height {}", y[0]);
        assert!((y[1] - expected_v).abs() < 1e-6, "velocity {}", y[1]);
    }

    #[test]
    fn rk45_adapts_and_hits_target() {
        let sys = HarmonicOscillator::new(1.0, 0.0);
        let mut y = [1.0, 0.0];
        let mut t = 0.0;
        let target = 10.0;
        let mut guard = 0;
        while t < target && guard < 100_000 {
            guard += 1;
            let remaining = target - t;
            let r = step(&sys, Method::Rk45, t, &mut y, remaining.min(0.5));
            assert!(r.dt_used > 0.0, "step size must stay positive");
            t += r.dt_used;
        }
        assert!(guard < 100_000, "adaptive stepping stalled");
        // Analytic: x(t) = cos(t) for these initial conditions.
        assert!((y[0] - target.cos()).abs() < 1e-5, "x = {}", y[0]);
    }

    #[test]
    fn rk45_takes_larger_steps_than_rk4_for_the_same_accuracy() {
        // The point of adaptivity: on a smooth problem RK45 should reach the
        // same answer using fewer, bigger steps.
        let sys = HarmonicOscillator::new(1.0, 0.0);
        let target = 20.0;

        let mut y45 = [1.0, 0.0];
        let mut t = 0.0;
        let mut steps45 = 0usize;
        while t < target && steps45 < 1_000_000 {
            steps45 += 1;
            t += step(&sys, Method::Rk45, t, &mut y45, (target - t).min(1.0)).dt_used;
        }

        let mut y4 = [1.0, 0.0];
        let mut t = 0.0;
        let mut steps4 = 0usize;
        while t < target && steps4 < 1_000_000 {
            steps4 += 1;
            t += step(&sys, Method::Rk4, t, &mut y4, 0.01).dt_used;
        }

        // Both must land on the analytic answer cos(20).
        assert!((y45[0] - target.cos()).abs() < 1e-6, "RK45 got {}", y45[0]);
        assert!((y4[0] - target.cos()).abs() < 1e-6, "RK4 got {}", y4[0]);
        assert!(
            steps45 < steps4,
            "RK45 ({steps45} steps) should need fewer steps than RK4 ({steps4})"
        );
    }

    #[test]
    fn resonance_matches_analytic_amplitude() {
        let mut sys = HarmonicOscillator::new(1.0, 0.05);
        sys.omega_d = 1.0;
        sys.drive_a = 0.2;
        let expected = sys.steady_amplitude();

        let mut y = [0.0, 0.0];
        let mut t = 0.0;
        // Let transients die away, then measure the peak over one drive period.
        let settle = 400.0;
        while t < settle {
            t += step(&sys, Method::Rk4, t, &mut y, 0.01).dt_used;
        }
        let mut peak: f64 = 0.0;
        for _ in 0..600 {
            t += step(&sys, Method::Rk4, t, &mut y, 0.01).dt_used;
            peak = peak.max(y[0].abs());
        }
        assert!(
            (peak - expected).abs() / expected < 0.02,
            "peak {peak} vs analytic {expected}"
        );
    }

    #[test]
    fn central_gravity_circular_orbit_stays_circular() {
        // Circular orbit: v = √(μ/r). Radius must not wander.
        let mu = 1.0;
        let r0 = 1.0;
        let sys = CentralGravity { mu };
        let v = (mu / r0).sqrt();
        let mut y = [r0, 0.0, 0.0, v];
        let mut t = 0.0;
        let dt = 0.0005;
        let mut min_r = f64::INFINITY;
        let mut max_r: f64 = 0.0;
        for _ in 0..20_000 {
            t += step(&sys, Method::Verlet, t, &mut y, dt).dt_used;
            let r = (y[0] * y[0] + y[1] * y[1]).sqrt();
            min_r = min_r.min(r);
            max_r = max_r.max(r);
        }
        // One full period is 2π√(r³/μ) ≈ 6.28; 20000 × 0.0005 = 10 s ≈ 1.6 periods.
        assert!(
            (max_r - min_r) / r0 < 0.01,
            "circular orbit drifted: r ∈ [{min_r}, {max_r}]"
        );
    }

    #[test]
    fn all_methods_have_distinct_labels() {
        let mut seen = std::collections::HashSet::new();
        for m in Method::ALL {
            assert!(seen.insert(m.short()), "duplicate short label {:?}", m);
        }
    }
}
