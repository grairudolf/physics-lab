//! Textbook checks: every simulation is compared against the closed-form
//! answer a student would compute by hand.
//!
//! These are *integration* tests on purpose — they go through the public
//! [`Sim`] trait exactly the way the CLI and the GUI do, so a regression in
//! the registry, in a parameter default or in an integrator shows up here and
//! not only inside a topic's own unit tests.

use physics_sims::traits::Sim;
use physics_sims::build;

/// The front-ends step at 60 Hz; the tests do the same so the numbers here
/// are the numbers a student sees.
const DT: f64 = 1.0 / 60.0;

// ---------------------------------------------------------------------------
// helpers
// ---------------------------------------------------------------------------

fn new_sim(key: &str) -> Box<dyn Sim> {
    let mut sim = build(key).unwrap_or_else(|| panic!("unknown simulation key `{key}`"));
    sim.reset();
    sim
}

fn set(sim: &mut dyn Sim, key: &str, value: f64) {
    let param = sim
        .params()
        .iter_mut()
        .find(|p| p.key == key)
        .unwrap_or_else(|| panic!("no parameter `{key}`"));
    param.set(value);
}

fn value(sim: &dyn Sim, label: &str) -> f64 {
    sim.observe()
        .readout(label)
        .unwrap_or_else(|| panic!("no readout `{label}`"))
}

fn has_readout(sim: &dyn Sim, label: &str) -> bool {
    sim.observe().readout(label).is_some()
}

fn run(sim: &mut dyn Sim, seconds: f64) {
    run_steps(sim, (seconds / DT).round() as usize);
}

fn run_steps(sim: &mut dyn Sim, steps: usize) {
    for _ in 0..steps {
        sim.step(DT);
    }
}

/// `actual` must be within `tol` *relative* of `expected`.
fn rel_close(actual: f64, expected: f64, tol: f64, what: &str) {
    let denom = expected.abs().max(f64::MIN_POSITIVE);
    let err = (actual - expected).abs() / denom;
    assert!(
        err <= tol,
        "{what}: got {actual}, expected {expected} (relative error {err:e}, tolerance {tol:e})"
    );
}

/// `actual` must be within `eps` of zero — for quantities whose answer is 0.
fn near_zero(actual: f64, eps: f64, what: &str) {
    assert!(
        actual.abs() <= eps,
        "{what}: got {actual}, expected 0 ± {eps:e}"
    );
}

// ---------------------------------------------------------------------------
// 1. Kinematics — projectile motion
// ---------------------------------------------------------------------------

#[test]
fn vacuum_range_is_v0_squared_sin_2theta_over_g() {
    let mut sim = new_sim("projectile");
    set(&mut *sim, "drag", 0.0);
    set(&mut *sim, "angle", 45.0);
    set(&mut *sim, "speed", 25.0);
    set(&mut *sim, "gravity", 9.80665);
    sim.reset();

    let v0 = 25.0;
    let g = 9.80665;
    let theory = v0 * v0 * (2.0 * 45.0_f64.to_radians()).sin() / g;

    // The readout is computed from the formula itself, so it must match to
    // machine precision…
    rel_close(
        value(&*sim, "Vacuum range (theory)"),
        theory,
        1e-12,
        "vacuum range readout",
    );

    // …and the *simulated* trajectory must land close to it.
    run(&mut *sim, 6.0);
    assert!(
        has_readout(&*sim, "Range at landing"),
        "a 45° launch at 25 m/s flies ~3.6 s and must have landed by now"
    );
    rel_close(
        value(&*sim, "Range at landing"),
        theory,
        0.01,
        "simulated range vs closed form",
    );
    rel_close(
        value(&*sim, "Flight time"),
        2.0 * v0 * 45.0_f64.to_radians().sin() / g,
        0.01,
        "flight time",
    );
}

#[test]
fn vacuum_peak_height_is_v0_squared_sin_squared_theta_over_2g() {
    let mut sim = new_sim("projectile");
    set(&mut *sim, "drag", 0.0);
    set(&mut *sim, "angle", 30.0);
    set(&mut *sim, "speed", 40.0);
    set(&mut *sim, "gravity", 9.80665);
    sim.reset();
    run(&mut *sim, 6.0);

    let v0 = 40.0;
    let g = 9.80665;
    let theory = v0 * v0 * 30.0_f64.to_radians().sin().powi(2) / (2.0 * g);
    rel_close(value(&*sim, "Peak height"), theory, 0.01, "peak height");
}

#[test]
fn air_drag_always_costs_range() {
    let range_with = |drag: f64| {
        let mut sim = new_sim("projectile");
        set(&mut *sim, "drag", drag);
        set(&mut *sim, "angle", 45.0);
        set(&mut *sim, "speed", 40.0);
        sim.reset();
        run(&mut *sim, 12.0);
        value(&*sim, "Range at landing")
    };

    let vacuum = range_with(0.0);
    let dragged = range_with(0.02);
    assert!(
        dragged < vacuum * 0.95,
        "drag must cost range: {dragged} vs {vacuum}"
    );
}

// ---------------------------------------------------------------------------
// 2. Newton's laws — friction and F = ma
// ---------------------------------------------------------------------------

#[test]
fn static_friction_exactly_cancels_the_push_until_it_slides() {
    let mut sim = new_sim("newton");
    set(&mut *sim, "applied", 10.0);
    set(&mut *sim, "mass", 5.0);
    set(&mut *sim, "mu_static", 0.5);
    set(&mut *sim, "mu_kinetic", 0.3);
    set(&mut *sim, "gravity", 9.80665);
    sim.reset();
    run(&mut *sim, 2.0);

    // μₛ·N = 0.5 × 5 × 9.80665 = 24.52 N > 10 N, so nothing moves.
    assert_eq!(value(&*sim, "State"), 1.0, "block should be held static");
    // Friction is signed: it points against the push.
    rel_close(value(&*sim, "Friction").abs(), 10.0, 1e-12, "static friction");
    near_zero(value(&*sim, "Acceleration"), 1e-12, "acceleration at rest");
    rel_close(
        value(&*sim, "Max static friction"),
        0.5 * 5.0 * 9.80665,
        1e-12,
        "μₛN",
    );
}

#[test]
fn once_sliding_friction_drops_to_mu_k_times_n_and_f_equals_ma() {
    let mut sim = new_sim("newton");
    set(&mut *sim, "applied", 100.0);
    set(&mut *sim, "mass", 5.0);
    set(&mut *sim, "mu_static", 0.5);
    set(&mut *sim, "mu_kinetic", 0.3);
    set(&mut *sim, "gravity", 9.80665);
    sim.reset();
    run(&mut *sim, 1.0);

    let n = 5.0 * 9.80665;
    let friction = 0.3 * n;
    assert_eq!(value(&*sim, "State"), 0.0, "100 N breaks the block free");
    rel_close(value(&*sim, "Friction").abs(), friction, 1e-12, "kinetic friction");
    rel_close(
        value(&*sim, "Acceleration"),
        (100.0 - friction) / 5.0,
        1e-12,
        "a = F_net / m",
    );
    near_zero(
        value(&*sim, "F = m·a check"),
        1e-12,
        "F = m·a residual",
    );

    // Doubling the mass with the same push changes a — Newton's second law.
    set(&mut *sim, "mass", 10.0);
    sim.reset();
    run(&mut *sim, 1.0);
    let n10 = 10.0 * 9.80665;
    rel_close(
        value(&*sim, "Acceleration"),
        (100.0 - 0.3 * n10) / 10.0,
        1e-12,
        "a for a heavier block",
    );
}

// ---------------------------------------------------------------------------
// 3. Momentum & collisions
// ---------------------------------------------------------------------------

fn collide(restitution: f64, m1: f64, m2: f64, v1: f64, v2: f64) -> Box<dyn Sim> {
    let mut sim = new_sim("collisions");
    set(&mut *sim, "restitution", restitution);
    set(&mut *sim, "mass1", m1);
    set(&mut *sim, "mass2", m2);
    set(&mut *sim, "speed1", v1);
    set(&mut *sim, "speed2", v2);
    sim.reset();
    // Bodies start 16 m apart and close at v1 − v2 m/s.
    run(&mut *sim, 6.0);
    assert!(
        value(&*sim, "Collisions") >= 1.0,
        "the bodies should have met by now"
    );
    sim
}

#[test]
fn momentum_is_conserved_in_every_collision() {
    for restitution in [0.0, 0.5, 0.7, 1.0] {
        let sim = collide(restitution, 2.0, 4.0, 6.0, -4.0);
        near_zero(
            value(&*sim, "Momentum change"),
            1e-9,
            "momentum change across the collision",
        );
        // …and the "before" totals are the hand-computed ones.
        rel_close(
            value(&*sim, "Momentum before"),
            2.0 * 6.0 + 4.0 * (-4.0),
            1e-12,
            "momentum before",
        );
    }
}

#[test]
fn kinetic_energy_only_survives_a_perfectly_elastic_collision() {
    let elastic = collide(1.0, 2.0, 4.0, 6.0, -4.0);
    near_zero(value(&*elastic, "KE lost"), 1e-9, "elastic energy loss");

    let inelastic = collide(0.0, 2.0, 4.0, 6.0, -4.0);
    let lost = value(&*inelastic, "KE lost");
    assert!(lost > 1.0, "an inelastic collision must lose energy: {lost}");

    // Perfectly inelastic: both bodies end at the common velocity.
    let predicted = value(&*inelastic, "Predicted common velocity (e=0)");
    rel_close(value(&*inelastic, "Velocity 1"), predicted, 1e-9, "v₁ after e=0");
    rel_close(value(&*inelastic, "Velocity 2"), predicted, 1e-9, "v₂ after e=0");
}

#[test]
fn an_equal_mass_elastic_collision_swaps_the_velocities() {
    let sim = collide(1.0, 3.0, 3.0, 5.0, -3.0);
    rel_close(value(&*sim, "Velocity 1"), -3.0, 1e-9, "v₁ swapped");
    rel_close(value(&*sim, "Velocity 2"), 5.0, 1e-9, "v₂ swapped");
    near_zero(value(&*sim, "Momentum change"), 1e-9, "momentum change");
}

// ---------------------------------------------------------------------------
// 4. Rotation & torque
// ---------------------------------------------------------------------------

#[test]
fn angular_momentum_is_conserved_while_the_arms_move() {
    let mut sim = new_sim("rotation");
    set(&mut *sim, "damping", 0.0);
    set(&mut *sim, "arm_mass", 4.0);
    set(&mut *sim, "arm_radius", 1.0);
    set(&mut *sim, "omega0", 3.0);
    set(&mut *sim, "body_inertia", 1.5);
    sim.reset();

    run(&mut *sim, 8.0);
    let drift = value(&*sim, "L drift");
    assert!(
        drift < 1e-6,
        "L must be conserved without external torque: {drift}% drift"
    );
    rel_close(
        value(&*sim, "Angular momentum L"),
        (1.5 + 2.0 * 4.0 * 1.0f64.powi(2)) * 3.0,
        1e-6,
        "L = Iω at t = 0",
    );
}

#[test]
fn pulling_the_masses_in_speeds_the_spin_up() {
    let mut sim = new_sim("rotation");
    set(&mut *sim, "damping", 0.0);
    set(&mut *sim, "omega0", 3.0);
    set(&mut *sim, "sweep_speed", 0.35);
    sim.reset();

    let mut fastest = 0.0f64;
    for _ in 0..240 {
        sim.step(DT);
        fastest = fastest.max(value(&*sim, "Angular velocity ω").abs());
    }
    assert!(
        fastest > 3.0 * 1.5,
        "shrinking I must raise ω: fastest was {fastest} rad/s"
    );
}

// ---------------------------------------------------------------------------
// 5. Simple machines
// ---------------------------------------------------------------------------

#[test]
fn inclined_plane_acceleration_is_g_sin_theta_minus_mu_cos_theta() {
    let mut sim = new_sim("inclined-plane");
    set(&mut *sim, "angle", 30.0);
    set(&mut *sim, "friction", 0.15);
    set(&mut *sim, "mass", 5.0);
    set(&mut *sim, "gravity", 9.80665);
    sim.reset();

    let g = 9.80665;
    let theta = 30.0_f64.to_radians();
    rel_close(
        value(&*sim, "Acceleration"),
        g * (theta.sin() - 0.15 * theta.cos()),
        1e-12,
        "a down the ramp",
    );
    rel_close(
        value(&*sim, "Mechanical advantage"),
        1.0 / theta.sin(),
        1e-12,
        "MA = csc θ",
    );
    // Force gained × distance paid = 1: MA × height/length.
    let length = value(&*sim, "Ramp length");
    let height = value(&*sim, "Ramp height");
    rel_close(
        value(&*sim, "Mechanical advantage") * height / length,
        1.0,
        1e-12,
        "MA × height/length",
    );
}

#[test]
fn the_angle_of_repose_is_arctan_mu() {
    let mut sim = new_sim("inclined-plane");
    set(&mut *sim, "friction", 0.25);
    sim.reset();
    rel_close(
        value(&*sim, "Angle of repose"),
        0.25_f64.atan().to_degrees(),
        1e-12,
        "θ_repose = arctan μ",
    );
}

#[test]
fn lever_balance_is_about_moments_not_forces() {
    let mut sim = new_sim("lever");
    set(&mut *sim, "effort_arm", 2.0);
    set(&mut *sim, "load_arm", 0.5);
    set(&mut *sim, "effort", 12.5);
    set(&mut *sim, "load", 50.0);
    sim.reset();

    rel_close(value(&*sim, "Mechanical advantage"), 4.0, 1e-12, "MA");
    rel_close(value(&*sim, "Distance ratio"), 0.25, 1e-12, "distance ratio");
    rel_close(
        value(&*sim, "MA × distance ratio"),
        1.0,
        1e-12,
        "MA × distance ratio",
    );
    // 12.5 N × 2 m = 50 N × 0.5 m = 25 N·m → balanced.
    assert_eq!(value(&*sim, "Balanced?"), 1.0, "moments should balance");
    near_zero(value(&*sim, "Net torque"), 1e-12, "net torque");
    rel_close(value(&*sim, "Moment (effort)"), 25.0, 1e-12, "effort moment");
    rel_close(value(&*sim, "Moment (load)"), 25.0, 1e-12, "load moment");
}

#[test]
fn pulley_rope_distance_is_the_strand_count_times_the_lift() {
    let mut sim = new_sim("pulley");
    set(&mut *sim, "strands", 4.0);
    set(&mut *sim, "efficiency", 1.0);
    set(&mut *sim, "load", 40.0);
    set(&mut *sim, "gravity", 9.80665);
    sim.reset();

    rel_close(value(&*sim, "Mechanical advantage"), 4.0, 1e-12, "MA = n");
    rel_close(
        value(&*sim, "Ideal effort"),
        40.0 * 9.80665 / 4.0,
        1e-12,
        "F = W/n",
    );
    rel_close(value(&*sim, "Rope ÷ lift"), 4.0, 1e-12, "rope/lift");
    rel_close(
        value(&*sim, "Ideal MA × (lift/rope)"),
        1.0,
        1e-12,
        "force gained × distance paid",
    );

    // Losses only ever make you pull harder, never easier.
    set(&mut *sim, "efficiency", 0.5);
    sim.reset();
    rel_close(value(&*sim, "Mechanical advantage"), 2.0, 1e-12, "MA with η");
    assert!(
        value(&*sim, "Actual effort") > value(&*sim, "Ideal effort"),
        "an inefficient machine must demand more force"
    );
}

#[test]
fn gears_trade_speed_for_torque_but_never_power() {
    let mut sim = new_sim("gear");
    set(&mut *sim, "driver_teeth", 12.0);
    set(&mut *sim, "driven_teeth", 36.0);
    set(&mut *sim, "input_speed", 6.0);
    set(&mut *sim, "input_torque", 10.0);
    set(&mut *sim, "efficiency", 1.0);
    sim.reset();

    rel_close(value(&*sim, "Speed ratio"), 1.0 / 3.0, 1e-12, "N_in/N_out");
    rel_close(value(&*sim, "Torque ratio"), 3.0, 1e-12, "N_out/N_in");
    rel_close(value(&*sim, "Output speed"), 2.0, 1e-12, "ω_out");
    rel_close(value(&*sim, "Output torque"), 30.0, 1e-12, "τ_out");
    rel_close(
        value(&*sim, "Speed × torque ratio"),
        1.0,
        1e-12,
        "speed × torque",
    );
    near_zero(value(&*sim, "Power lost"), 1e-12, "power lost at η = 1");

    // With friction the output power is strictly smaller — never larger.
    set(&mut *sim, "efficiency", 0.9);
    sim.reset();
    assert!(
        value(&*sim, "Output power") < value(&*sim, "Input power"),
        "efficiency must subtract power"
    );
}

// ---------------------------------------------------------------------------
// 6. Oscillations, energy & resonance
// ---------------------------------------------------------------------------

/// Count zero-crossings of the angular speed to measure a period.
fn measured_period(sim: &mut dyn Sim, seconds: f64) -> f64 {
    let mut prev = value(sim, "Angular speed");
    let steps = (seconds / DT) as usize;
    let mut crossings: Vec<usize> = Vec::new();
    for i in 0..steps {
        sim.step(DT);
        let now = value(sim, "Angular speed");
        if prev <= 0.0 && now > 0.0 {
            crossings.push(i);
        }
        prev = now;
    }
    assert!(
        crossings.len() >= 3,
        "need at least three crossings, got {}",
        crossings.len()
    );
    let n = crossings.len() - 1;
    (crossings[n] - crossings[0]) as f64 * DT / n as f64
}

#[test]
fn pendulum_period_is_2pi_root_l_over_g() {
    let mut sim = new_sim("pendulum");
    set(&mut *sim, "length", 1.0);
    set(&mut *sim, "gravity", 9.80665);
    set(&mut *sim, "amplitude", 5.0);
    set(&mut *sim, "damping", 0.0);
    sim.reset();

    rel_close(
        value(&*sim, "Period (small angle)"),
        std::f64::consts::TAU * (1.0f64 / 9.80665).sqrt(),
        1e-12,
        "2π√(L/g)",
    );

    let measured = measured_period(&mut *sim, 30.0);
    rel_close(
        measured,
        std::f64::consts::TAU * (1.0f64 / 9.80665).sqrt(),
        0.01,
        "measured period",
    );
}

#[test]
fn pendulum_energy_is_conserved_without_damping() {
    let mut sim = new_sim("pendulum");
    set(&mut *sim, "length", 1.0);
    set(&mut *sim, "mass", 2.0);
    set(&mut *sim, "gravity", 9.80665);
    set(&mut *sim, "amplitude", 30.0);
    set(&mut *sim, "damping", 0.0);
    sim.reset();

    // At release all the energy is potential: mgL(1 − cos θ).
    let expected = 2.0 * 9.80665 * 1.0 * (1.0 - 30.0_f64.to_radians().cos());
    rel_close(value(&*sim, "Total energy"), expected, 1e-12, "E at release");
    near_zero(value(&*sim, "Kinetic energy"), 1e-12, "KE at release");

    run(&mut *sim, 20.0);
    let drift = value(&*sim, "Energy drift");
    assert!(drift.abs() < 0.5, "energy drifted {drift}% over 20 s");

    // Damping must drain it.
    set(&mut *sim, "damping", 1.0);
    sim.reset();
    run(&mut *sim, 20.0);
    assert!(
        value(&*sim, "Total energy") < expected * 0.5,
        "damping must remove energy"
    );
}

#[test]
fn resonance_peaks_when_the_drive_matches_the_natural_frequency() {
    let amplitude_at = |drive_freq: f64| {
        let mut sim = new_sim("resonance");
        set(&mut *sim, "damping", 0.05);
        set(&mut *sim, "drive_force", 5.0);
        set(&mut *sim, "drive_freq", drive_freq);
        sim.reset();
        run(&mut *sim, 60.0);
        value(&*sim, "Amplitude (measured)")
    };

    // ω₀ = √(k/m) = √(100/1) = 10 rad/s.
    let omega0 = 10.0;
    let on = amplitude_at(omega0);
    let off = amplitude_at(omega0 * 2.0);

    assert!(
        on > off * 3.0,
        "driving at ω₀ must dwarf driving at 2ω₀: {on} vs {off}"
    );
}

#[test]
fn resonance_amplitude_matches_the_driven_oscillator_formula() {
    let mut sim = new_sim("resonance");
    set(&mut *sim, "stiffness", 100.0);
    set(&mut *sim, "mass", 1.0);
    set(&mut *sim, "damping", 0.1);
    set(&mut *sim, "drive_force", 8.0);
    set(&mut *sim, "drive_freq", 10.0); // ω₀ = √(k/m) = 10
    sim.reset();
    run(&mut *sim, 60.0);

    let omega0: f64 = 10.0;
    let omega_d: f64 = 10.0;
    let zeta: f64 = 0.1;
    let f0_over_m: f64 = 8.0;
    let denom = ((omega0 * omega0 - omega_d * omega_d).powi(2)
        + (2.0 * zeta * omega0 * omega_d).powi(2))
    .sqrt();
    let theory = f0_over_m / denom;

    let measured = value(&*sim, "Amplitude (measured)");
    rel_close(measured, theory, 0.05, "resonant amplitude");
    rel_close(value(&*sim, "Quality factor Q"), 1.0 / (2.0 * zeta), 1e-12, "Q = 1/2ζ");
}

// ---------------------------------------------------------------------------
// 7. Gravitation & orbits
// ---------------------------------------------------------------------------

#[test]
fn circular_orbit_speed_is_root_gm_over_r() {
    let mut sim = new_sim("orbit");
    set(&mut *sim, "radius", 20.0);
    set(&mut *sim, "speed_fraction", 1.0);
    sim.reset();

    rel_close(value(&*sim, "v / v_circ"), 1.0, 1e-12, "v/v_circ");
    let v = value(&*sim, "Speed");
    let vc = value(&*sim, "Circular speed here");
    rel_close(v, vc, 1e-12, "speed equals circular speed");

    // Specific energy of a circular orbit is −v²/2.
    rel_close(
        value(&*sim, "Specific energy"),
        -0.5 * v * v,
        1e-12,
        "ε = −v²/2",
    );
    assert_eq!(value(&*sim, "Orbit type"), 0.0, "a circular orbit is bound");
}

#[test]
fn escape_speed_is_root_2_times_the_circular_speed() {
    let mut sim = new_sim("orbit");
    set(&mut *sim, "radius", 30.0);
    set(&mut *sim, "speed_fraction", std::f64::consts::SQRT_2);
    sim.reset();

    let vc = value(&*sim, "Circular speed here");
    let ve = value(&*sim, "Escape speed here");
    rel_close(ve, std::f64::consts::SQRT_2 * vc, 1e-12, "v_esc = √2 v_circ");

    // At exactly the escape speed the specific energy is zero.
    near_zero(value(&*sim, "Specific energy"), 1e-9 * vc * vc, "ε at escape");
    assert_eq!(value(&*sim, "Orbit type"), 1.0, "parabolic orbit");
    // An open orbit has no period — but a readout must never be `inf`.
    assert!(
        value(&*sim, "Period").is_finite(),
        "open-orbit period must stay finite for tables and CSV"
    );
    assert!(
        value(&*sim, "Semi-major axis").is_finite(),
        "open-orbit semi-major axis must stay finite"
    );
}

#[test]
fn circular_orbit_period_follows_keplers_third_law() {
    let mut sim = new_sim("orbit");
    set(&mut *sim, "radius", 25.0);
    set(&mut *sim, "speed_fraction", 1.0);
    sim.reset();

    let r = value(&*sim, "Radius");
    let vc = value(&*sim, "Circular speed here");
    // T = 2π√(r³/GM) and GM = v_circ²·r, so T = 2πr/v_circ.
    rel_close(
        value(&*sim, "Period"),
        std::f64::consts::TAU * r / vc,
        1e-9,
        "Kepler period",
    );
}

#[test]
fn a_slow_launch_falls_back() {
    let mut sim = new_sim("orbit");
    set(&mut *sim, "radius", 20.0);
    set(&mut *sim, "speed_fraction", 0.5);
    sim.reset();

    let start = value(&*sim, "Radius");
    assert!(
        value(&*sim, "Specific energy") < 0.0,
        "below circular speed the orbit is bound"
    );
    run(&mut *sim, 20.0);
    let end = value(&*sim, "Radius");
    assert!(end < start, "a sub-circular launch must fall inward: {start} → {end}");
}

// ---------------------------------------------------------------------------
// 8. Fluids
// ---------------------------------------------------------------------------

#[test]
fn an_object_floats_exactly_when_it_is_less_dense_than_the_fluid() {
    let verdict = |rho_object: f64| {
        let mut sim = new_sim("buoyancy");
        set(&mut *sim, "object_density", rho_object);
        set(&mut *sim, "fluid_density", 1000.0);
        sim.reset();
        run(&mut *sim, 40.0);
        (value(&*sim, "Verdict"), value(&*sim, "Submerged fraction"))
    };

    let (wood, wood_draft) = verdict(600.0);
    assert_eq!(wood, 0.0, "wood must float");
    // Archimedes: the submerged fraction is ρ_object / ρ_fluid.
    rel_close(wood_draft, 60.0, 0.05, "draft of floating wood (%)");

    // Real steel, not a stand-in: the slider range reaches 12000 kg/m³.
    let (steel, steel_draft) = verdict(7850.0);
    assert_eq!(steel, 2.0, "steel must sink");
    rel_close(steel_draft, 100.0, 1e-9, "a sunken block is fully wetted");
}

#[test]
fn buoyancy_equals_the_weight_of_fluid_displaced() {
    let mut sim = new_sim("buoyancy");
    set(&mut *sim, "object_density", 600.0);
    set(&mut *sim, "fluid_density", 1000.0);
    set(&mut *sim, "object_size", 0.25);
    set(&mut *sim, "gravity", 9.80665);
    sim.reset();
    run(&mut *sim, 40.0);

    let volume = 0.25f64.powi(3);
    let submerged = value(&*sim, "Submerged fraction") / 100.0;
    rel_close(
        value(&*sim, "Buoyant force"),
        1000.0 * volume * 9.80665 * submerged,
        1e-9,
        "F_b = ρ_fluid · V_sub · g",
    );
    rel_close(
        value(&*sim, "Weight"),
        600.0 * volume * 9.80665,
        1e-12,
        "W = ρ_object · V · g",
    );
}

#[test]
fn continuity_and_bernoulli_hold_along_the_pipe() {
    let mut sim = new_sim("bernoulli");
    set(&mut *sim, "density", 1000.0);
    set(&mut *sim, "flow_rate", 0.06);
    set(&mut *sim, "area_wide", 0.02);
    set(&mut *sim, "area_narrow", 0.005);
    sim.reset();

    let q = value(&*sim, "Flow rate Q");
    let a1 = value(&*sim, "Area (wide)");
    let a2 = value(&*sim, "Area (narrow)");
    let v1 = value(&*sim, "Speed (wide)");
    let v2 = value(&*sim, "Speed (narrow)");

    rel_close(v1, q / a1, 1e-12, "v = Q/A (wide)");
    rel_close(v2, q / a2, 1e-12, "v = Q/A (narrow)");
    rel_close(v1 * a1, v2 * a2, 1e-12, "A₁v₁ = A₂v₂");

    // Bernoulli at equal height: the pressure drop is the dynamic pressure gain.
    let rho = 1000.0;
    rel_close(
        value(&*sim, "Pressure drop"),
        0.5 * rho * (v2 * v2 - v1 * v1),
        1e-9,
        "Δp = ½ρ(v₂² − v₁²)",
    );
    near_zero(value(&*sim, "Bernoulli residual"), 1e-6, "Bernoulli constant");
}

// ---------------------------------------------------------------------------
// 9. Waves & interference
// ---------------------------------------------------------------------------

#[test]
fn fringe_spacing_is_lambda_l_over_d() {
    let mut sim = new_sim("interference");
    set(&mut *sim, "wavelength", 0.5);
    set(&mut *sim, "separation", 2.0);
    set(&mut *sim, "screen_distance", 12.0);
    sim.reset();

    rel_close(
        value(&*sim, "Fringe spacing"),
        0.5 * 12.0 / 2.0,
        1e-12,
        "λL/d",
    );
    // Bright maxima sit at whole-number path differences.
    let angle = value(&*sim, "Bright angle, m=1").to_radians();
    rel_close(
        2.0 * angle.sin(),
        0.5,
        1e-12,
        "d sin θ = λ for m = 1",
    );
}

#[test]
fn halving_the_source_separation_doubles_the_fringe_spacing() {
    let spacing = |separation: f64| {
        let mut sim = new_sim("interference");
        set(&mut *sim, "separation", separation);
        sim.reset();
        value(&*sim, "Fringe spacing")
    };

    let wide = spacing(4.0);
    let narrow = spacing(2.0);
    rel_close(narrow, 2.0 * wide, 1e-12, "spacing ∝ 1/d");
}

// ---------------------------------------------------------------------------
// 10. Thermodynamics
// ---------------------------------------------------------------------------

#[test]
fn carnot_efficiency_is_one_minus_tc_over_th() {
    let mut sim = new_sim("carnot");
    set(&mut *sim, "t_hot", 600.0);
    set(&mut *sim, "t_cold", 300.0);
    sim.reset();

    rel_close(
        value(&*sim, "Carnot efficiency"),
        (1.0 - 300.0 / 600.0) * 100.0,
        1e-12,
        "η = 1 − T_c/T_h",
    );

    // A colder sink is the only lever that raises the ceiling.
    set(&mut *sim, "t_cold", 150.0);
    sim.reset();
    rel_close(
        value(&*sim, "Carnot efficiency"),
        (1.0 - 150.0 / 600.0) * 100.0,
        1e-12,
        "η with a colder sink",
    );
}

#[test]
fn the_real_cycle_never_beats_the_carnot_limit() {
    let mut sim = new_sim("carnot");
    set(&mut *sim, "t_hot", 600.0);
    set(&mut *sim, "t_cold", 300.0);
    set(&mut *sim, "speed", 0.5);
    sim.reset();
    run(&mut *sim, 40.0); // several complete cycles

    let carnot = value(&*sim, "Carnot efficiency");
    let measured = value(&*sim, "Measured efficiency");
    assert!(
        measured <= carnot + 1e-6,
        "measured {measured}% beat the Carnot limit {carnot}%"
    );
    rel_close(measured, carnot, 1e-6, "a Carnot cycle is itself reversible");
}

#[test]
fn kinetic_theory_rms_speed_matches_the_maxwell_value() {
    let mut sim = new_sim("kinetic-gas");
    set(&mut *sim, "temperature", 300.0);
    set(&mut *sim, "molar_mass", 0.028); // nitrogen
    set(&mut *sim, "molecules", 200.0);
    set(&mut *sim, "collisions", 1.0);
    sim.reset();
    run(&mut *sim, 10.0);

    let k_b = physics_sims::thermo::K_B;
    let n_a = physics_core::vec::constants::N_A;
    let mass = 0.028 / n_a;
    let theory = (2.0 * k_b * 300.0 / mass).sqrt();

    let measured = value(&*sim, "rms speed");
    rel_close(measured, theory, 0.15, "v_rms = √(2kT/m)");

    // Temperature is just average kinetic energy: the gas must stay near the
    // temperature it was given.
    rel_close(
        value(&*sim, "Temperature (measured)"),
        300.0,
        0.25,
        "measured temperature",
    );
}

#[test]
fn ideal_pressure_is_proportional_to_absolute_temperature() {
    let pressure_at = |temperature: f64| {
        let mut sim = new_sim("kinetic-gas");
        set(&mut *sim, "temperature", temperature);
        sim.reset();
        value(&*sim, "Ideal pressure PV=nRT")
    };

    let p300 = pressure_at(300.0);
    let p600 = pressure_at(600.0);
    rel_close(p600, 2.0 * p300, 1e-12, "P ∝ T at fixed V");
}

// ---------------------------------------------------------------------------
// 11. Electricity
// ---------------------------------------------------------------------------

#[test]
fn series_resistances_add_and_parallel_conductances_add() {
    let resistance_at = |topology: f64| {
        let mut sim = new_sim("circuit");
        set(&mut *sim, "r1", 10.0);
        set(&mut *sim, "r2", 20.0);
        set(&mut *sim, "r3", 30.0);
        set(&mut *sim, "topology", topology);
        set(&mut *sim, "capacitance", 0.0);
        sim.reset();
        value(&*sim, "Equivalent resistance")
    };

    rel_close(resistance_at(0.0), 60.0, 1e-12, "R₁+R₂+R₃");
    // R₁ + (R₂ ∥ R₃) = 10 + 12
    rel_close(resistance_at(1.0), 22.0, 1e-12, "series-parallel mix");
    // 1/(1/10 + 1/20 + 1/30) = 5.4545…
    let parallel = 1.0 / (1.0 / 10.0 + 1.0 / 20.0 + 1.0 / 30.0);
    rel_close(resistance_at(2.0), parallel, 1e-12, "all parallel");
}

#[test]
fn a_capacitor_charges_with_time_constant_rc() {
    let mut sim = new_sim("circuit");
    set(&mut *sim, "voltage", 12.0);
    set(&mut *sim, "r1", 30.0);
    set(&mut *sim, "r2", 30.0);
    set(&mut *sim, "r3", 30.0);
    set(&mut *sim, "topology", 0.0); // R = 90 Ω
    set(&mut *sim, "capacitance", 0.02);
    set(&mut *sim, "switch", 1.0);
    sim.reset();

    let tau = 90.0 * 0.02; // 1.8 s
    rel_close(value(&*sim, "Time constant τ"), tau, 1e-12, "τ = RC");

    run(&mut *sim, tau);
    let v_theory = 12.0 * (1.0 - (-1.0f64).exp()); // 63.2 % of V at t = τ
    rel_close(value(&*sim, "Capacitor voltage"), v_theory, 0.01, "V(τ)");
    rel_close(
        value(&*sim, "Capacitor voltage (theory)"),
        v_theory,
        1e-9,
        "the sim's own exponential",
    );

    // Kirchhoff: the drops round the loop must add up to the battery.
    near_zero(value(&*sim, "Voltage loop check"), 1e-9, "loop rule");
}

#[test]
fn a_magnetic_field_changes_direction_but_never_speed() {
    let mut sim = new_sim("magnetic-deflection");
    set(&mut *sim, "charge", 1.0);
    set(&mut *sim, "mass", 1.67e-27);
    set(&mut *sim, "b_field", 0.5);
    set(&mut *sim, "speed", 2.0e6);
    sim.reset();

    let m = 1.67e-27;
    let v = 2.0e6;
    let q = 1.602_176_634e-19;
    let b = 0.5;
    rel_close(
        value(&*sim, "Gyroradius r"),
        m * v / (q * b),
        1e-9,
        "r = mv/qB",
    );
    rel_close(
        value(&*sim, "Cyclotron period T"),
        std::f64::consts::TAU * m / (q * b),
        1e-9,
        "T = 2πm/qB",
    );

    run(&mut *sim, 1.0);
    rel_close(
        value(&*sim, "Speed"),
        value(&*sim, "Speed (initial)"),
        1e-12,
        "magnetic force does no work",
    );
    near_zero(value(&*sim, "Speed change"), 1e-6, "speed change");
}

#[test]
fn reversing_the_charge_reverses_the_bend() {
    let bend = |charge: f64| {
        let mut sim = new_sim("magnetic-deflection");
        set(&mut *sim, "charge", charge);
        sim.reset();
        run(&mut *sim, 1.0 / 60.0);
        value(&*sim, "Deflection y")
    };

    let positive = bend(1.0);
    let negative = bend(-1.0);
    assert!(positive * negative < 0.0, "opposite charges must bend apart");
    rel_close(positive, -negative, 1e-9, "symmetric bend");
}

// ---------------------------------------------------------------------------
// 12. Radioactivity
// ---------------------------------------------------------------------------

#[test]
fn one_half_life_leaves_exactly_half_the_sample() {
    let mut sim = new_sim("decay");
    set(&mut *sim, "half_life", 5.0);
    set(&mut *sim, "initial", 100_000.0);
    set(&mut *sim, "daughter_half_life", 2.0);
    sim.reset();

    // Land exactly on one half-life: 300 steps of 1/60 s.
    run_steps(&mut *sim, 300);
    let remaining = value(&*sim, "Parent nuclei");
    rel_close(remaining, 50_000.0, 1e-9, "N after one half-life");
    rel_close(value(&*sim, "Fraction remaining"), 0.5, 1e-9, "N/N₀");

    // Two half-lives → a quarter, and the theory curve agrees at every step.
    run_steps(&mut *sim, 300);
    rel_close(value(&*sim, "Parent nuclei"), 25_000.0, 1e-9, "N after two half-lives");
    rel_close(
        value(&*sim, "Parent (theory N₀e^{−λt})"),
        value(&*sim, "Parent nuclei"),
        1e-12,
        "simulation vs N₀e^{−λt}",
    );
}

#[test]
fn activity_is_lambda_times_n() {
    let mut sim = new_sim("decay");
    set(&mut *sim, "half_life", 5.0);
    set(&mut *sim, "initial", 100_000.0);
    sim.reset();
    run(&mut *sim, 7.5); // 1.5 half-lives

    let lambda = std::f64::consts::LN_2 / 5.0;
    rel_close(value(&*sim, "Decay constant λ"), lambda, 1e-12, "λ = ln2/T½");
    rel_close(
        value(&*sim, "Activity A = λN"),
        lambda * value(&*sim, "Parent nuclei"),
        1e-12,
        "A = λN",
    );
    rel_close(
        value(&*sim, "Parent nuclei"),
        100_000.0 * (-lambda * value(&*sim, "Time")).exp(),
        1e-12,
        "exponential law",
    );
}

// ---------------------------------------------------------------------------
// 13. Nuclear energy
// ---------------------------------------------------------------------------

#[test]
fn the_population_follows_k_to_the_power_of_the_generation_count() {
    let mut sim = new_sim("fission");
    set(&mut *sim, "k_effective", 1.05);
    set(&mut *sim, "generation_time", 0.01);
    set(&mut *sim, "time_scale", 1.0);
    set(&mut *sim, "start_neutrons", 1.0);
    sim.reset();

    run(&mut *sim, 1.0);
    let k: f64 = 1.05;
    let t_gen: f64 = 0.01;
    let t = value(&*sim, "Time");
    rel_close(
        value(&*sim, "Neutron population"),
        k.powf(t / t_gen),
        1e-9,
        "N = k^(t/T_gen)",
    );
    assert!(value(&*sim, "Neutron population") > 100.0, "supercritical grows");
}

#[test]
fn subcritical_dies_and_supercritical_grows() {
    let population_after = |k: f64| {
        let mut sim = new_sim("fission");
        set(&mut *sim, "k_effective", k);
        set(&mut *sim, "generation_time", 0.01);
        set(&mut *sim, "time_scale", 1.0);
        set(&mut *sim, "start_neutrons", 100.0);
        sim.reset();
        run(&mut *sim, 1.0);
        value(&*sim, "Neutron population")
    };

    let n0 = 100.0;
    let dying = population_after(0.9);
    let steady = population_after(1.0);
    let growing = population_after(1.02);

    assert!(dying < n0 * 0.5, "k < 1 must die out: {dying}");
    rel_close(steady, n0, 1e-9, "k = 1 is flat");
    assert!(growing > n0 * 2.0, "k > 1 must grow: {growing}");
}

#[test]
fn mass_defect_releases_delta_m_c_squared() {
    let mut sim = new_sim("mass-defect");
    set(&mut *sim, "mass_defect", 1.0);
    set(&mut *sim, "nucleons", 56.0);
    sim.reset();

    let u_in_mev = physics_sims::thermo::U_IN_MEV;
    rel_close(
        value(&*sim, "Binding energy"),
        1.0 * u_in_mev,
        1e-12,
        "1 u = 931.5 MeV",
    );
    rel_close(
        value(&*sim, "Energy per nucleon"),
        u_in_mev / 56.0,
        1e-12,
        "E/A",
    );

    // The conversion factor itself: 1 u of mass is 931.494 MeV of energy.
    rel_close(
        value(&*sim, "c² check (J per u)"),
        u_in_mev,
        1e-9,
        "E = mc²",
    );
}

#[test]
fn nuclear_energy_dwarfs_chemical_energy() {
    let mut sim = new_sim("mass-defect");
    // `mass_defect` is the nucleus's *binding* mass defect, not the energy
    // one reaction releases. U-235 binds with 1785 MeV over 235 nucleons:
    // 1785 / 931.494 = 1.916 u, giving the textbook 7.59 MeV/nucleon.
    set(&mut *sim, "mass_defect", 1.916);
    set(&mut *sim, "nucleons", 235.0);
    set(&mut *sim, "fuel_mass", 1.0);
    sim.reset();
    rel_close(
        value(&*sim, "Energy per nucleon"),
        7.59465,
        1e-4,
        "U-235 binding energy per nucleon (MeV)",
    );

    let per_kg = value(&*sim, "Energy per kg (this reaction)");
    let chemical = value(&*sim, "Chemical (gasoline) per kg");
    assert!(
        per_kg > 1e13,
        "nuclear energy per kg should be ~1e13 J, got {per_kg}"
    );
    assert!(
        per_kg / chemical > 1e5,
        "nuclear must beat chemical by orders of magnitude: {}",
        per_kg / chemical
    );
    // The ratio must describe the reaction being modelled, not a fixed
    // reference value — a student changing Δm must see it move.
    rel_close(
        value(&*sim, "Nuclear ÷ chemical"),
        per_kg / chemical,
        1e-12,
        "the reported ratio",
    );
}

// ---------------------------------------------------------------------------
// 14. Robustness — the invariant every front-end relies on
// ---------------------------------------------------------------------------

/// A student will drag every slider to both ends. Tables, ASCII plots and CSV
/// files all assume the numbers they print are finite, so they must be.
/// Push every violation into `bad` so one run reports all of them.
fn check_finite(bad: &mut Vec<String>, key: &str, where_: &str, sim: &Box<dyn Sim>) {
    let obs = sim.observe();
    for readout in &obs.readouts {
        if !readout.value.is_finite() {
            bad.push(format!(
                "{key} {where_}: readout `{}` = {}",
                readout.label, readout.value
            ));
        }
    }
    for (label, samples) in &obs.series {
        for (i, sample) in samples.iter().enumerate() {
            if !sample.is_finite() {
                bad.push(format!("{key} {where_}: series `{label}`[{i}] = {sample}"));
            }
        }
    }
}

#[test]
fn every_readout_stays_finite_at_both_ends_of_every_slider() {
    let mut bad = Vec::new();
    for key in physics_sims::keys() {
        for fraction in [0.0, 1.0] {
            let mut sim = build(key).unwrap_or_else(|| panic!("unknown key {key}"));
            for param in sim.params().iter_mut() {
                param.set_fraction(fraction);
            }
            sim.reset();
            run_steps(&mut *sim, 120);

            check_finite(&mut bad, key, &format!("all sliders at {fraction:.0}"), &sim);
        }
    }
    assert!(
        bad.is_empty(),
        "{} non-finite readout(s):\n  {}",
        bad.len(),
        bad.join("\n  ")
    );
}

/// One slider at a time, everything else at its default — the more realistic
/// way a student explores.
#[test]
fn every_readout_stays_finite_when_one_slider_moves() {
    let mut bad = Vec::new();
    for key in physics_sims::keys() {
        let mut sim = build(key).unwrap_or_else(|| panic!("unknown key {key}"));
        let count = sim.params().len();
        for index in 0..count {
            for fraction in [0.0, 1.0] {
                let mut sim = build(key).expect("registered key must build");
                sim.params()[index].set_fraction(fraction);
                sim.reset();
                run_steps(&mut *sim, 120);
                let slider = sim.params()[index].key;
                check_finite(&mut bad, key, &format!("`{slider}` at {fraction:.0}"), &sim);
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} non-finite readout(s):\n  {}",
        bad.len(),
        bad.join("\n  ")
    );
}
