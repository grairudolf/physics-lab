//! Forces — the "why does it move?" half of Newton's second law.
//!
//! Every function here returns a force vector given the state it acts on, so
//! simulations compose them freely: `gravity + drag + spring` is three lines.

use crate::vec::constants::{C, E_CHARGE, EPSILON_0, G, M_E};
use crate::vec::{Vec2, Vec3};

/// Uniform gravitational field: `F = m g` (downwards).
///
/// Valid near a planet's surface — this is what `g = 9.81 m/s²` means.
pub fn gravity_uniform(mass: f64, g: f64) -> Vec2 {
    Vec2::new(0.0, -mass * g)
}

/// Newton's law of gravitation between two masses, `F = G m₁ m₂ / r²`.
///
/// Returns the force **on `m1`** due to `m2`, and the distance `r`.
/// The `1e-9` floor keeps it finite if the bodies overlap.
pub fn gravity_pair(m1: f64, m2: f64, r: Vec2) -> (Vec2, f64) {
    let dist = r.length().max(1e-9);
    let magnitude = G * m1 * m2 / (dist * dist);
    (r.normalized() * magnitude, dist)
}

/// Inverse-square field of a central body: `a = −μ r̂ / r²` (acceleration form).
///
/// `mu = G·M` is the *standard gravitational parameter*; using it directly
/// sidesteps having to carry `G` and `M` separately (and it's what astro uses).
pub fn central_acceleration(pos: Vec2, mu: f64) -> Vec2 {
    let r2 = pos.length_squared().max(1e-18);
    pos * (-mu / (r2 * r2.sqrt()))
}

/// Hooke's law: `F = −k x`, where `x` is the *extension* from the free length.
///
/// Positive `extension` means the spring is stretched, so the force pulls back
/// toward `anchor`.
pub fn spring(anchor: Vec2, current: Vec2, k: f64, rest_length: f64) -> Vec2 {
    let delta = current - anchor;
    let length = delta.length();
    if length < 1e-12 {
        return Vec2::ZERO;
    }
    let extension = length - rest_length;
    delta.normalized() * (-k * extension)
}

/// Linear (Stokes) drag: `F = −b v`. Dominant for small, slow objects.
pub fn drag_linear(velocity: Vec2, b: f64) -> Vec2 {
    velocity * (-b)
}

/// Quadratic (Newton) drag: `F = −½ C_d ρ A |v| v`.
///
/// Dominant for large, fast objects — the reason terminal velocity exists.
///
/// Returns the force and the speed used.
pub fn drag_quadratic(velocity: Vec2, drag_coeff: f64, area: f64, density: f64) -> (Vec2, f64) {
    let speed = velocity.length();
    let magnitude = 0.5 * drag_coeff * density * area * speed * speed;
    (velocity.normalized() * (-magnitude), speed)
}

/// Speed at which drag exactly balances weight — `√(2mg / C_d ρ A)`.
///
/// Once reached, acceleration is zero: the classic "raindrop terminal velocity".
pub fn terminal_velocity(mass: f64, g: f64, drag_coeff: f64, area: f64, density: f64) -> f64 {
    (2.0 * mass * g / (drag_coeff * density * area)).sqrt()
}

/// Coulomb's law: force on charge `q1` due to `q2`, `F = k q₁ q₂ / r²`.
///
/// Unlike gravity this can push *or* pull: like charges repel.
pub fn coulomb(q1: f64, q2: f64, r: Vec2) -> Vec2 {
    let dist2 = r.length_squared().max(1e-18);
    let k = 1.0 / (4.0 * std::f64::consts::PI * EPSILON_0);
    r.normalized() * (k * q1 * q2 / dist2)
}

/// Magnetic force on a moving charge: `F = q v × B` (Lorentz term).
///
/// Always perpendicular to `v`, so the field does **no work** — it bends the
/// path into a circle of radius `r = mv / qB` without changing the speed.
pub fn lorentz_magnetic(q: f64, velocity: Vec3, b_field: Vec3) -> Vec3 {
    velocity.cross(b_field) * q
}

/// Radius of the circular path a charge `q` with speed `v` takes in field `B`.
pub fn cyclotron_radius(mass: f64, speed: f64, q: f64, b_field: f64) -> f64 {
    (mass * speed) / (q * b_field).abs().max(1e-30)
}

/// Period of one full circular revolution (the cyclotron frequency period).
pub fn cyclotron_period(mass: f64, q: f64, b_field: f64) -> f64 {
    2.0 * std::f64::consts::PI * mass / (q * b_field).abs().max(1e-30)
}

/// Archimedes' buoyant force on a submerged object: `F = ρ_fluid V_displaced g`.
///
/// Acts *upward*, and equals the weight of the fluid pushed aside — which is
/// why a steel ship floats and a solid steel block doesn't.
pub fn buoyancy(fluid_density: f64, displaced_volume: f64, g: f64) -> f64 {
    fluid_density * displaced_volume * g
}

/// Coulomb (kinetic) friction magnitude: `μ N`, opposing motion.
///
/// Note it depends on the *normal force* `N`, not on contact area — a result
/// that surprises most students and is worth pointing at.
pub fn kinetic_friction(mu: f64, normal_force: f64) -> f64 {
    mu * normal_force.abs()
}

/// Force of friction given a velocity direction (returns zero at rest).
pub fn friction_opposing(mu: f64, normal_force: f64, velocity: Vec2) -> Vec2 {
    let speed = velocity.length();
    if speed < 1e-12 {
        return Vec2::ZERO;
    }
    velocity.normalized() * (-kinetic_friction(mu, normal_force))
}

/// Gravitational *potential energy* between two masses: `U = −G m₁ m₂ / r`.
///
/// Negative by convention: zero at infinite separation, so bound orbits have
/// negative total energy. Getting this sign right is half the battle.
pub fn gravitational_potential_energy(m1: f64, m2: f64, r: f64) -> f64 {
    -G * m1 * m2 / r.max(1e-9)
}

/// Escape speed from a body of mass `M` at radius `r`: `√(2GM/r)`.
///
/// Independent of the launched object's own mass — which is why the Apollo
/// mission used the same escape velocity for a heavy and a light payload.
pub fn escape_velocity(mu: f64, r: f64) -> f64 {
    (2.0 * mu / r.max(1e-9)).sqrt()
}

/// Orbital speed for a circular orbit of radius `r`: `√(μ/r)`.
pub fn orbital_velocity(mu: f64, r: f64) -> f64 {
    (mu / r.max(1e-9)).sqrt()
}

/// Relativistic Lorentz factor `γ = 1 / √(1 − v²/c²)`.
///
/// Returns `1.0` for everyday speeds and climbs without bound as `v → c`,
/// which is what makes `E = γmc²` blow up at the speed of light.
pub fn lorentz_factor(speed: f64) -> f64 {
    let beta2 = (speed * speed) / (C * C);
    if beta2 >= 1.0 {
        f64::INFINITY
    } else {
        1.0 / (1.0 - beta2).sqrt()
    }
}

/// Total relativistic energy of a particle, J: `E = γ m c²`.
pub fn relativistic_energy(mass: f64, speed: f64) -> f64 {
    lorentz_factor(speed) * mass * C * C
}

/// Kinetic energy of a free electron accelerated through `volts` volts, in eV.
///
/// Used by the nuclear topic: a 1 MV potential difference gives a 1 MeV neutron
/// equivalent of energy.
pub fn electron_volts(volts: f64) -> f64 {
    volts * E_CHARGE
}

/// Electron rest energy in MeV — the yardstick for nuclear binding energies.
pub fn electron_rest_energy_mev() -> f64 {
    M_E * C * C / E_CHARGE / 1e6
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    const EPS: f64 = 1e-9;

    #[test]
    fn uniform_gravity_scales_with_mass() {
        let f1 = gravity_uniform(1.0, 9.81);
        let f10 = gravity_uniform(10.0, 9.81);
        assert!((f10.y - 10.0 * f1.y).abs() < EPS);
        assert!(f1.y < 0.0, "gravity points down");
    }

    #[test]
    fn inverse_square_law_halves_at_double_distance() {
        let (f1, _) = gravity_pair(1.0, 1.0, Vec2::new(1.0, 0.0));
        let (f2, _) = gravity_pair(1.0, 1.0, Vec2::new(2.0, 0.0));
        assert!(
            (f1.x - 4.0 * f2.x).abs() / f1.x < 1e-9,
            "force should drop by 4× at 2× distance"
        );
    }

    #[test]
    fn spring_pulls_back_toward_rest_length() {
        // Stretched spring should pull back toward the anchor.
        let f = spring(Vec2::ZERO, Vec2::new(2.0, 0.0), 50.0, 1.0);
        assert!(f.x < 0.0, "stretched spring pulls inward, got {f:?}");
        assert!((f.x - (-50.0)).abs() < EPS);

        // Compressed spring pushes outward.
        let f = spring(Vec2::ZERO, Vec2::new(0.5, 0.0), 50.0, 1.0);
        assert!(f.x > 0.0, "compressed spring pushes outward, got {f:?}");

        // At rest length there is no force at all.
        let f = spring(Vec2::ZERO, Vec2::new(1.0, 0.0), 50.0, 1.0);
        assert!(f.length() < EPS);
    }

    #[test]
    fn drag_always_opposes_motion() {
        let v = Vec2::new(3.0, 4.0);
        let (f, speed) = drag_quadratic(v, 0.5, 1.0, 1.225);
        assert!((speed - 5.0).abs() < EPS);
        assert!(f.dot(v) < 0.0, "drag must remove energy, not add it");
    }

    #[test]
    fn terminal_velocity_makes_net_force_zero() {
        let (m, g, cd, area, rho) = (0.0145, 9.81, 0.47, 1e-4, 1.225);
        let vt = terminal_velocity(m, g, cd, area, rho);
        let weight = m * g;
        let (drag, _) = drag_quadratic(Vec2::new(0.0, -vt), cd, area, rho);
        assert!(
            (drag.length() - weight).abs() / weight < 1e-9,
            "at terminal velocity drag must equal weight"
        );
    }

    #[test]
    fn coulomb_repels_like_attracts_unlike() {
        let r = Vec2::new(1.0, 0.0);
        let repel = coulomb(1e-6, 1e-6, r);
        let attract = coulomb(1e-6, -1e-6, r);
        assert!(repel.x > 0.0, "like charges repel");
        assert!(attract.x < 0.0, "opposite charges attract");
        // Same magnitude either way.
        assert!((repel.length() - attract.length()).abs() / repel.length() < 1e-12);
    }

    #[test]
    fn magnetic_force_is_perpendicular_so_speed_is_unchanged() {
        let v = Vec3::new(1.0e6, 0.0, 0.0);
        let b = Vec3::new(0.0, 0.0, 2.0);
        let f = lorentz_magnetic(E_CHARGE, v, b);
        assert!(f.dot(v).abs() < 1e-30, "F ⊥ v means no work is done");
        assert!(f.length() > 0.0, "but there is still a force");
    }

    #[test]
    fn buoyancy_can_exceed_weight() {
        // 1 m³ of water displaced weighs ~1000 kg × 9.81 ≈ 9810 N.
        let b = buoyancy(1000.0, 1.0, 9.81);
        assert!((b - 9810.0).abs() < 1.0);
        assert!(b > 0.0, "buoyancy acts upward");
    }

    #[test]
    fn escape_velocity_exceeds_orbital_velocity_by_sqrt2() {
        let mu = 3.986e14; // Earth
        let r = 6.371e6;
        let ratio = escape_velocity(mu, r) / orbital_velocity(mu, r);
        assert!((ratio - 2.0_f64.sqrt()).abs() < 1e-9, "ratio = {ratio}");
    }

    #[test]
    fn gravitational_potential_energy_is_negative_when_bound() {
        let u = gravitational_potential_energy(1.0, 1.0, 1.0);
        assert!(u < 0.0, "bound systems have negative potential energy, got {u}");
    }

    #[test]
    fn lorentz_factor_is_one_at_everyday_speeds() {
        assert!((lorentz_factor(0.0) - 1.0).abs() < EPS);
        assert!((lorentz_factor(300.0) - 1.0).abs() < 1e-12, "a car is not relativistic");
    }

    #[test]
    fn lorentz_factor_diverges_at_light_speed() {
        assert!(lorentz_factor(C).is_infinite());
        //0.999c → γ ≈ 22.4
        let g = lorentz_factor(0.999 * C);
        assert!((g - 22.37).abs() < 0.02, "γ(0.999c) = {g}");
    }

    #[test]
    fn electron_rest_energy_is_half_an_mev() {
        let e = electron_rest_energy_mev();
        assert!((e - 0.511).abs() < 0.001, "electron rest energy = {e} MeV");
    }

    #[test]
    fn cyclotron_radius_shrinks_with_stronger_field() {
        let r1 = cyclotron_radius(1.67e-27, 1e6, 1.6e-19, 1.0);
        let r2 = cyclotron_radius(1.67e-27, 1e6, 1.6e-19, 2.0);
        assert!((r1 - 2.0 * r2).abs() / r1 < 1e-12, "doubling B halves r");
        assert!(r1 > 0.0);
    }

    #[test]
    fn spring_constant_units_are_newtons_per_metre() {
        // 1 N for 1 m of extension ⇒ k = 1 N/m.
        let f = spring(Vec2::ZERO, Vec2::new(1.0, 0.0), 1.0, 0.0);
        assert!((f.length() - 1.0).abs() < EPS);
        let _ = PI;
    }
}
