//! Constraints: ropes, rods, springs and pulleys.
//!
//! A constraint removes degrees of freedom. The simplest useful one is the
//! **distance constraint** — "these two points must stay `L` apart" — which is
//! what makes a pendulum swing on an arc instead of flying off, and what a
//! rope or a pulley cable is in practice.

use crate::vec::Vec2;

/// A rigid distance constraint between two world points.
#[derive(Clone, Copy, Debug)]
pub struct DistanceConstraint {
    /// Point A in world space (or a body's anchor if you recompute it each step).
    pub anchor_a: Vec2,
    /// Point B in world space.
    pub anchor_b: Vec2,
    /// Required separation, metres.
    pub length: f64,
    /// 0 = soft/springy, 1 = rigid. Values near 1 are stable for ropes.
    pub stiffness: f64,
    /// Inverse masses of the two endpoints (0 = pinned to the world).
    pub inv_mass_a: f64,
    pub inv_mass_b: f64,
}

impl DistanceConstraint {
    pub fn new(anchor_a: Vec2, anchor_b: Vec2, length: f64) -> Self {
        Self {
            anchor_a,
            anchor_b,
            length,
            stiffness: 1.0,
            inv_mass_a: 0.0,
            inv_mass_b: 1.0,
        }
    }

    /// A rope pinned at `anchor_a` with a mass at the other end.
    pub fn rope(pin: Vec2, bob: Vec2, length: f64, bob_mass: f64) -> Self {
        Self {
            anchor_a: pin,
            anchor_b: bob,
            length,
            stiffness: 1.0,
            inv_mass_a: 0.0,
            inv_mass_b: 1.0 / bob_mass,
        }
    }

    /// Current separation, metres.
    pub fn current_length(&self) -> f64 {
        self.anchor_b.distance(self.anchor_a)
    }

    /// How far the constraint is violated: positive = stretched, negative = compressed.
    pub fn error(&self) -> f64 {
        self.current_length() - self.length
    }

    /// Whether the rope is currently taut (a slack rope exerts no force).
    pub fn is_taut(&self) -> bool {
        self.current_length() >= self.length - 1e-9
    }

    /// Solve the constraint by projecting the endpoints apart/together.
    ///
    /// This is a *positional* (Gauss–Seidel) solve: it corrects positions
    /// directly rather than working through forces. It is simple, stable and
    /// exactly how position-based dynamics (PBD/XPBD) works.
    pub fn solve(&mut self, iterations: usize) {
        for _ in 0..iterations {
            let delta = self.anchor_b - self.anchor_a;
            let dist = delta.length();
            if dist < 1e-12 {
                continue;
            }

            let inv_mass_sum = self.inv_mass_a + self.inv_mass_b;
            if inv_mass_sum < 1e-12 {
                continue; // both ends pinned
            }

            // A slack rope must not push the endpoints together.
            if dist < self.length {
                continue;
            }

            let correction = (dist - self.length) / inv_mass_sum * self.stiffness;
            let n = delta / dist;
            self.anchor_a += n * (correction * self.inv_mass_a);
            self.anchor_b -= n * (correction * self.inv_mass_b);
        }
    }

    /// Tension in the rope for a given pair of endpoint accelerations.
    ///
    /// Returns a scalar in newtons; zero when slack. Useful for showing that a
    /// pendulum's string is tightest at the bottom of the swing.
    pub fn tension(&self, accel_a: Vec2, accel_b: Vec2) -> f64 {
        if !self.is_taut() {
            return 0.0;
        }
        let n = (self.anchor_b - self.anchor_a).normalized();
        // Relative acceleration along the rope direction.
        let a_rel = (accel_b - accel_a).dot(n);
        if a_rel >= 0.0 {
            return 0.0;
        }
        let inv_mass_sum = self.inv_mass_a + self.inv_mass_b;
        if inv_mass_sum < 1e-12 {
            return 0.0;
        }
        (-a_rel / inv_mass_sum).max(0.0)
    }
}

/// A Hookean spring between two points, integrated as a force.
///
/// Kept separate from [`DistanceConstraint`] because a spring *can* be
/// compressed and stores energy, while a rope cannot.
#[derive(Clone, Copy, Debug)]
pub struct Spring {
    pub anchor_a: Vec2,
    pub anchor_b: Vec2,
    /// Spring constant k, N/m.
    pub stiffness: f64,
    /// Natural (free) length, m.
    pub rest_length: f64,
    /// Viscous damping along the spring, N·s/m.
    pub damping: f64,
}

impl Spring {
    pub fn new(anchor_a: Vec2, anchor_b: Vec2, stiffness: f64, rest_length: f64) -> Self {
        Self {
            anchor_a,
            anchor_b,
            stiffness,
            rest_length,
            damping: 0.0,
        }
    }

    pub fn with_damping(mut self, damping: f64) -> Self {
        self.damping = damping;
        self
    }

    /// Extension from the free length (positive = stretched).
    pub fn extension(&self) -> f64 {
        self.anchor_b.distance(self.anchor_a) - self.rest_length
    }

    /// Magnitude of the spring force, N. `F = −k x` (Hooke's law).
    pub fn force_magnitude(&self) -> f64 {
        -self.stiffness * self.extension()
    }

    /// Energy stored in the spring, J: `½ k x²`.
    pub fn potential_energy(&self) -> f64 {
        0.5 * self.stiffness * self.extension().powi(2)
    }

    /// Force exerted **on point B** (point A gets the negative of this).
    pub fn force_on_b(&self, velocity_b: Vec2, velocity_a: Vec2) -> Vec2 {
        let delta = self.anchor_b - self.anchor_a;
        let dist = delta.length();
        if dist < 1e-12 {
            return Vec2::ZERO;
        }
        let n = delta / dist;
        let spring_force = n * self.force_magnitude();
        // Damping acts along the spring and opposes the separating speed.
        let rel_speed = (velocity_b - velocity_a).dot(n);
        let damping_force = n * (self.damping * rel_speed);
        spring_force + damping_force
    }

    /// Natural angular frequency `ω₀ = √(k/m)` for a mass hanging on this spring.
    pub fn natural_frequency(&self, mass: f64) -> f64 {
        (self.stiffness / mass).sqrt()
    }

    /// Period `T = 2π √(m/k)` — independent of amplitude (isochronism).
    pub fn period(&self, mass: f64) -> f64 {
        std::f64::consts::TAU / self.natural_frequency(mass)
    }
}

/// An Atwood machine: two masses over a frictionless pulley.
///
/// `a = (m₁ − m₂) g / (m₁ + m₂)` — a lovely result: the *sum* of the masses
/// appears in the denominator, so adding mass to the lighter side eventually
/// makes the whole system slower to accelerate.
#[derive(Clone, Copy, Debug)]
pub struct AtwoodMachine {
    pub mass_a: f64,
    pub mass_b: f64,
    pub g: f64,
    /// Distance from the pulley to the heavier mass (positive = hanging lower).
    pub separation: f64,
    /// Pulley radius, m (adds `½ M R²` to the effective inertia if `pulley_mass` > 0).
    pub pulley_radius: f64,
    pub pulley_mass: f64,
}

impl AtwoodMachine {
    pub fn new(mass_a: f64, mass_b: f64, g: f64) -> Self {
        assert!(mass_a > 0.0 && mass_b > 0.0, "masses must be positive");
        Self {
            mass_a,
            mass_b,
            g,
            separation: 0.0,
            pulley_radius: 0.05,
            pulley_mass: 0.0,
        }
    }

    /// Linear acceleration of the system, m/s² (positive = A descends).
    pub fn acceleration(&self) -> f64 {
        let i_pulley = 0.5 * self.pulley_mass * self.pulley_radius * self.pulley_radius;
        let denom = self.mass_a + self.mass_b + i_pulley / (self.pulley_radius * self.pulley_radius);
        if denom < 1e-12 {
            return 0.0;
        }
        (self.mass_a - self.mass_b) * self.g / denom
    }

    /// Tension in the rope, N.
    pub fn tension(&self) -> f64 {
        let a = self.acceleration();
        // On mass A: m₁ g − T = m₁ a
        (self.mass_a * (self.g - a)).max(0.0)
    }

    /// Whether the machine is in equilibrium (equal masses).
    pub fn is_balanced(&self) -> bool {
        (self.mass_a - self.mass_b).abs() < 1e-12
    }

    /// Advance the separation by `dt` seconds. Returns the new separation.
    pub fn step(&mut self, dt: f64) -> f64 {
        // Δs = ½ a t² with v carried forward would need velocity; keep it simple
        // by integrating the 2nd-order motion with an internal velocity.
        self.separation += self.acceleration() * dt * dt;
        self.separation
    }
}

/// A lever: effort × effort arm = load × load arm (moments about the pivot).
///
/// `F_e · d_e = F_l · d_l`, so the mechanical advantage is `d_e / d_l`.
#[derive(Clone, Copy, Debug)]
pub struct Lever {
    /// Distance from pivot to the effort, m.
    pub effort_arm: f64,
    /// Distance from pivot to the load, m.
    pub load_arm: f64,
}

impl Lever {
    pub fn new(effort_arm: f64, load_arm: f64) -> Self {
        Self {
            effort_arm,
            load_arm,
        }
    }

    /// Mechanical advantage — how much the lever multiplies force.
    ///
    /// `F_e·d_e = F_l·d_l` gives `F_l/F_e = d_e/d_l`, so a long effort arm
    /// relative to the load arm means you push *harder* over a *shorter* distance.
    pub fn mechanical_advantage(&self) -> f64 {
        self.effort_arm / self.load_arm
    }

    /// Effort needed to balance a given load, N.
    pub fn effort_for(&self, load: f64) -> f64 {
        load * self.load_arm / self.effort_arm
    }

    /// Load that a given effort can balance, N.
    pub fn load_for(&self, effort: f64) -> f64 {
        effort * self.effort_arm / self.load_arm
    }

    /// The load travels this much per metre of effort travel.
    ///
    /// Always *less* than 1 when the force is amplified — force and distance
    /// trade off, which is the whole content of "you cannot get something for
    /// nothing" in mechanics.
    pub fn distance_ratio(&self) -> f64 {
        self.load_arm / self.effort_arm
    }

    /// Ideal efficiency (100% by definition — real levers lose to friction).
    pub fn efficiency(&self) -> f64 {
        1.0
    }

    /// Check that moments balance about the pivot.
    pub fn moments_balance(&self, effort: f64, load: f64) -> bool {
        (effort * self.effort_arm - load * self.load_arm).abs() < 1e-9
    }
}

/// A pulley (or block-and-tackle) system.
///
/// Ideal MA equals the number of rope strands `n` supporting the load; real
/// systems fall short because of rope mass and axle friction.
#[derive(Clone, Copy, Debug)]
pub struct Pulley {
    /// Rope strands supporting the moving block (1 = single fixed pulley).
    pub strands: u32,
    /// Distance the rope end moves, m.
    pub rope_pull: f64,
    /// Friction/rope-mass efficiency, 0..1 (1.0 = ideal).
    pub efficiency: f64,
}

impl Pulley {
    pub fn fixed() -> Self {
        Self {
            strands: 1,
            rope_pull: 0.0,
            efficiency: 1.0,
        }
    }

    pub fn block_and_tackle(strands: u32) -> Self {
        assert!(strands >= 1, "a pulley needs at least one strand");
        Self {
            strands,
            rope_pull: 0.0,
            efficiency: 1.0,
        }
    }

    pub fn with_efficiency(mut self, efficiency: f64) -> Self {
        self.efficiency = efficiency.clamp(0.0, 1.0);
        self
    }

    /// Ideal mechanical advantage: the strand count.
    pub fn ideal_mechanical_advantage(&self) -> f64 {
        self.strands as f64
    }

    /// Real mechanical advantage including losses.
    pub fn mechanical_advantage(&self) -> f64 {
        self.ideal_mechanical_advantage() * self.efficiency
    }

    /// Effort needed to lift `load` newtons, N.
    pub fn effort_for(&self, load: f64) -> f64 {
        load / self.mechanical_advantage().max(1e-12)
    }

    /// Distance the rope must be pulled to raise the load by `lift` metres, m.
    pub fn rope_distance(&self, lift: f64) -> f64 {
        lift * self.ideal_mechanical_advantage()
    }

    /// Distance ratio (always > 1: you pull further than you lift).
    pub fn distance_ratio(&self) -> f64 {
        self.ideal_mechanical_advantage()
    }

    /// Efficiency implied by measured effort vs ideal effort.
    pub fn measured_efficiency(&self, ideal_effort: f64, actual_effort: f64) -> f64 {
        if actual_effort <= 0.0 {
            return 0.0;
        }
        (ideal_effort / actual_effort).clamp(0.0, 1.0)
    }
}

/// A gear pair: teeth must mesh, so the angular velocities scale with the
/// *inverse* of the tooth counts — and torque scales the other way.
#[derive(Clone, Copy, Debug)]
pub struct GearTrain {
    pub driver_teeth: u32,
    pub driven_teeth: u32,
    /// Efficiency per mesh, 0..1 (typical real value ≈ 0.95–0.98).
    pub efficiency: f64,
}

impl GearTrain {
    pub fn new(driver_teeth: u32, driven_teeth: u32) -> Self {
        assert!(driver_teeth > 0 && driven_teeth > 0, "gears need teeth");
        Self {
            driver_teeth,
            driven_teeth,
            efficiency: 1.0,
        }
    }

    /// Speed ratio `ω_out / ω_in` — greater than 1 means the output spins faster.
    pub fn speed_ratio(&self) -> f64 {
        self.driver_teeth as f64 / self.driven_teeth as f64
    }

    /// Torque ratio `τ_out / τ_in` — the inverse of the speed ratio.
    ///
    /// This is the gear trade-off in one line: **you can multiply torque or
    /// speed, never both** (power `P = τω` is conserved, minus losses).
    pub fn torque_ratio(&self) -> f64 {
        1.0 / self.speed_ratio()
    }

    /// Output speed given an input speed, rad/s.
    pub fn output_speed(&self, input_speed: f64) -> f64 {
        input_speed * self.speed_ratio()
    }

    /// Output torque including mesh losses, N·m.
    pub fn output_torque(&self, input_torque: f64) -> f64 {
        input_torque * self.torque_ratio() * self.efficiency
    }

    /// Power in vs power out — should match for an ideal train.
    pub fn output_power(&self, input_torque: f64, input_speed: f64) -> f64 {
        self.output_torque(input_torque) * self.output_speed(input_speed)
    }

    /// Efficiency from measured input/output power.
    pub fn measured_efficiency(&self, power_in: f64, power_out: f64) -> f64 {
        if power_in <= 0.0 {
            return 0.0;
        }
        (power_out / power_in).clamp(0.0, 1.0)
    }
}

/// An inclined plane — the simplest "simple machine".
///
/// A ramp of angle θ needs only `mg sin θ` to hold a mass in place (vs `mg`
/// lifting straight up), giving an MA of `1 / sin θ`.
#[derive(Clone, Copy, Debug)]
pub struct InclinedPlane {
    /// Ramp angle from horizontal, radians.
    pub angle: f64,
    /// Base length of the ramp, m.
    pub base: f64,
}

impl InclinedPlane {
    pub fn new(angle_degrees: f64, base: f64) -> Self {
        Self {
            angle: angle_degrees.to_radians(),
            base,
        }
    }

    /// Ramp length (the hypotenuse), m.
    pub fn length(&self) -> f64 {
        self.base / self.angle.cos()
    }

    /// Height gained, m.
    pub fn height(&self) -> f64 {
        self.base * self.angle.tan()
    }

    /// Ideal mechanical advantage: `1 / sin θ` (also `length / height`).
    pub fn mechanical_advantage(&self) -> f64 {
        1.0 / self.angle.sin()
    }

    /// Force needed to push a mass *up* the ramp without friction, N.
    pub fn effort_up(&self, mass: f64, g: f64) -> f64 {
        mass * g * self.angle.sin()
    }

    /// Force needed to hold a mass *in place* on the ramp, N.
    pub fn holding_force(&self, mass: f64, g: f64) -> f64 {
        self.effort_up(mass, g)
    }

    /// Component of weight pulling the mass *down* the slope, N.
    pub fn downslope_weight(&self, mass: f64, g: f64) -> f64 {
        mass * g * self.angle.sin()
    }

    /// Normal force pressing the mass into the ramp, N.
    pub fn normal_force(&self, mass: f64, g: f64) -> f64 {
        mass * g * self.angle.cos()
    }

    /// Acceleration down a *frictionless* ramp, m/s²: `g sin θ`.
    pub fn acceleration(&self, g: f64) -> f64 {
        g * self.angle.sin()
    }

    /// Acceleration down a ramp with friction: `g (sin θ − μ cos θ)`.
    ///
    /// Returns 0.0 when friction is enough to hold it (the block sticks).
    pub fn acceleration_with_friction(&self, g: f64, mu: f64) -> f64 {
        (g * (self.angle.sin() - mu * self.angle.cos())).max(0.0)
    }

    /// Angle of repose: the steepest angle at which a block with friction `μ`
    /// stays put. `tan θ = μ` — elegant, and measurable with a ruler.
    pub fn angle_of_repose(mu: f64) -> f64 {
        mu.atan()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec::constants::G0;

    const EPS: f64 = 1e-9;

    #[test]
    fn rope_keeps_its_length() {
        // Pin (0,5), bob at (3,1): distance = 5, but the rope is only 4 m long,
        // so it starts taut and must contract to exactly 4.
        let mut rope = DistanceConstraint::rope(Vec2::new(0.0, 5.0), Vec2::new(3.0, 1.0), 4.0, 1.0);
        let initial_error = rope.error();
        assert!(initial_error.abs() > 1e-6, "test needs a taut rope to start");
        for _ in 0..50 {
            rope.solve(8);
        }
        assert!(
            rope.error().abs() < 1e-6,
            "length should converge to 5 (error was {initial_error}, now {})",
            rope.error()
        );
    }

    #[test]
    fn slack_rope_does_not_pull_endpoints_together() {
        let mut rope = DistanceConstraint::rope(Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0), 10.0, 1.0);
        let before = rope.current_length();
        rope.solve(10);
        assert!(
            (rope.current_length() - before).abs() < EPS,
            "a slack rope must not contract"
        );
        assert!(!rope.is_taut());
    }

    #[test]
    fn pinned_end_does_not_move() {
        let pin = Vec2::new(0.0, 5.0);
        let mut rope = DistanceConstraint::rope(pin, Vec2::new(3.0, 1.0), 5.0, 1.0);
        rope.solve(20);
        assert!(
            (rope.anchor_a - pin).length() < 1e-9,
            "the pinned end must stay put"
        );
    }

    #[test]
    fn spring_follows_hooke_and_energy_is_quadratic() {
        let mut s = Spring::new(Vec2::ZERO, Vec2::new(2.0, 0.0), 100.0, 1.0);
        assert!((s.extension() - 1.0).abs() < EPS);
        assert!((s.force_magnitude() - (-100.0)).abs() < EPS, "F = −k x");
        assert!((s.potential_energy() - 50.0).abs() < EPS, "½ k x² = 50 J");

        s.anchor_b.x = 3.0; // double the extension
        assert!((s.potential_energy() - 200.0).abs() < EPS, "energy quadruples");
    }

    #[test]
    fn spring_pulls_b_toward_a_when_stretched() {
        let s = Spring::new(Vec2::ZERO, Vec2::new(2.0, 0.0), 50.0, 1.0);
        let f = s.force_on_b(Vec2::ZERO, Vec2::ZERO);
        assert!(f.x < 0.0, "B must be pulled back toward A, got {f:?}");
    }

    #[test]
    fn spring_period_matches_the_textbook_formula() {
        let s = Spring::new(Vec2::ZERO, Vec2::new(1.0, 0.0), 100.0, 1.0);
        let t = s.period(1.0); // k = 100, m = 1 → T = 2π/10 = 0.6283
        assert!((t - std::f64::consts::TAU / 10.0).abs() < EPS, "T = {t}");
    }

    #[test]
    fn atwood_acceleration_matches_formula() {
        // m₁ = 4, m₂ = 1, g = 9.81 → a = 3·9.81/5 = 5.886
        let atwood = AtwoodMachine::new(4.0, 1.0, G0);
        let a = atwood.acceleration();
        assert!((a - 3.0 * G0 / 5.0).abs() < EPS, "a = {a}");
        assert!(a > 0.0, "heavier mass descends");
    }

    #[test]
    fn balanced_atwood_does_not_move() {
        let mut atwood = AtwoodMachine::new(3.0, 3.0, G0);
        assert!(atwood.is_balanced());
        assert!(atwood.acceleration().abs() < EPS);
        atwood.step(1.0);
        assert!(atwood.separation.abs() < EPS);
    }

    #[test]
    fn atwood_tension_lies_between_the_two_weights() {
        let atwood = AtwoodMachine::new(4.0, 1.0, G0);
        let t = atwood.tension();
        let w_light = 1.0 * G0;
        let w_heavy = 4.0 * G0;
        assert!(t > w_light, "T = {t} must exceed the lighter weight");
        assert!(t < w_heavy, "T = {t} must be under the heavier weight");
    }

    #[test]
    fn lever_trades_force_for_distance() {
        // 3:1 lever: lifts3× the load but the effort moves 3× further.
        let lever = Lever::new(3.0, 1.0);
        assert!((lever.mechanical_advantage() - 3.0).abs() < EPS);
        assert!((lever.effort_for(90.0) - 30.0).abs() < EPS);
        assert!((lever.distance_ratio() - 1.0 / 3.0).abs() < EPS);
        // Force gain × distance ratio = 1: you never get both.
        assert!((lever.mechanical_advantage() * lever.distance_ratio() - 1.0).abs() < EPS);
        assert!(lever.moments_balance(30.0, 90.0), "moments must balance");
    }

    #[test]
    fn pulley_strands_double_the_mechanical_advantage() {
        let p = Pulley::block_and_tackle(4);
        assert!((p.mechanical_advantage() - 4.0).abs() < EPS);
        assert!((p.effort_for(400.0) - 100.0).abs() < EPS, "100 N lifts 400 N");
        assert!((p.rope_distance(1.0) - 4.0).abs() < EPS, "pull 4 m to lift 1 m");
        // The trade-off again: 4× force, ¼ the distance moved.
        assert!((p.mechanical_advantage() * (1.0 / p.distance_ratio()) - 1.0).abs() < EPS);
    }

    #[test]
    fn single_fixed_pulley_only_changes_direction() {
        let p = Pulley::fixed();
        assert!((p.mechanical_advantage() - 1.0).abs() < EPS, "MA = 1");
        assert!((p.effort_for(50.0) - 50.0).abs() < EPS, "you still lift 50 N with 50 N");
    }

    #[test]
    fn gear_train_speed_and_torque_are_inverse() {
        let g = GearTrain::new(12, 48); // 4:1 reduction
        assert!((g.speed_ratio() - 0.25).abs() < EPS, "output spins 4× slower");
        assert!((g.torque_ratio() - 4.0).abs() < EPS, "torque ×4");
        // Power in = power out for an ideal train.
        let p_in = 100.0 * 100.0; // τ·ω
        let p_out = g.output_torque(100.0) * g.output_speed(100.0);
        assert!((p_out - p_in).abs() / p_in < 1e-9, "power must be conserved");
    }

    #[test]
    fn gears_never_multiply_both_speed_and_torque() {
        for (d, n) in [(10, 40), (40, 10), (20, 20)] {
            let g = GearTrain::new(d, n);
            assert!(
                (g.speed_ratio() * g.torque_ratio() - 1.0).abs() < 1e-12,
                "τ·ω ratio must be exactly 1"
            );
        }
    }

    #[test]
    fn inclined_plane_reduces_the_effort() {
        let ramp = InclinedPlane::new(30.0, 10.0);
        // sin30 = 0.5 → half the weight is needed.
        assert!((ramp.effort_up(10.0, G0) - 5.0 * G0).abs() < 1e-9);
        assert!((ramp.mechanical_advantage() - 2.0).abs() < 1e-9, "MA = 1/sin30 = 2");
        // Force gain × distance ratio = 1 again.
        assert!((ramp.mechanical_advantage() * (ramp.height() / ramp.length()) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn frictionless_ramp_acceleration_is_g_sin_theta() {
        let ramp = InclinedPlane::new(30.0, 10.0);
        let a = ramp.acceleration(G0);
        assert!((a - G0 * 0.5).abs() < 1e-9, "a = g sin30 = 4.903, got {a}");
    }

    #[test]
    fn friction_can_hold_a_block_on_a_ramp() {
        let ramp = InclinedPlane::new(30.0, 10.0);
        // μ = 1.0 > tan30 ≈ 0.577 → the block sticks.
        assert!(ramp.acceleration_with_friction(G0, 1.0) < 1e-12);
        // μ = 0.2 < tan30 → it slides.
        assert!(ramp.acceleration_with_friction(G0, 0.2) > 0.0);
    }

    #[test]
    fn angle_of_repose_satisfies_tan_theta_equals_mu() {
        for mu in [0.1, 0.4, 0.8] {
            let theta = InclinedPlane::angle_of_repose(mu);
            assert!((theta.tan() - mu).abs() < 1e-12, "tan θ must equal μ");
        }
    }

    #[test]
    fn pulley_efficiency_cuts_the_advantage() {
        let ideal = Pulley::block_and_tackle(4);
        let mut lossy = Pulley::block_and_tackle(4).with_efficiency(0.8);
        assert!((lossy.efficiency - 0.8).abs() < 1e-12);
        assert!(lossy.mechanical_advantage() < ideal.mechanical_advantage());
        assert!(lossy.effort_for(400.0) > 100.0, "losses mean you push harder");
    }
}
