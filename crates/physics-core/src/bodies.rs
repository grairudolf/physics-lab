//! Rigid bodies and particles — the objects the simulations push around.

use crate::vec::Vec2;

/// A point mass with a position and a velocity.
///
/// The simplest possible object: used by kinematics, gravitation, radiation
/// and anything where rotational state doesn't matter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Particle {
    pub position: Vec2,
    pub velocity: Vec2,
    /// Accumulated force for the current step (N). Cleared each step.
    pub force: Vec2,
    /// Mass (kg). Must be > 0.
    pub mass: f64,
}

impl Particle {
    pub fn new(position: Vec2, mass: f64) -> Self {
        assert!(mass > 0.0, "mass must be positive, got {mass}");
        Self {
            position,
            velocity: Vec2::ZERO,
            force: Vec2::ZERO,
            mass,
        }
    }

    pub fn with_velocity(mut self, velocity: Vec2) -> Self {
        self.velocity = velocity;
        self
    }

    /// Current kinetic energy, J.
    #[inline]
    pub fn kinetic_energy(&self) -> f64 {
        0.5 * self.mass * self.velocity.length_squared()
    }

    /// Current momentum vector, kg·m/s.
    #[inline]
    pub fn momentum(&self) -> Vec2 {
        self.velocity * self.mass
    }

    /// Acceleration implied by the accumulated force, m/s².
    #[inline]
    pub fn acceleration(&self) -> Vec2 {
        self.force / self.mass
    }

    /// Velocity-corrected (semi-implicit) position update.
    pub fn integrate(&mut self, dt: f64) {
        self.velocity += self.force / self.mass * dt;
        self.position += self.velocity * dt;
        self.force = Vec2::ZERO;
    }

    /// Position-only update when the caller manages velocity itself.
    pub fn integrate_position(&mut self, dt: f64) {
        self.position += self.velocity * dt;
        self.force = Vec2::ZERO;
    }
}

/// A 2D rigid body: point mass *plus* an orientation and angular velocity.
///
/// Rotation matters for the torque, angular-momentum, rolling and gyroscope
/// topics, and for any collision where things can spin on contact.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RigidBody {
    pub position: Vec2,
    pub velocity: Vec2,
    /// Orientation in radians (CCW from +x).
    pub angle: f64,
    /// Angular velocity, rad/s.
    pub angular_velocity: f64,
    /// Accumulated force (N), cleared each step.
    pub force: Vec2,
    /// Accumulated torque (N·m), cleared each step.
    pub torque: f64,
    /// Mass (kg).
    pub mass: f64,
    /// Moment of inertia about the centre of mass, kg·m².
    pub inertia: f64,
    /// Restitution used by collisions (0 = perfectly inelastic, 1 = elastic).
    pub restitution: f64,
    /// Coulomb friction coefficient with the ground.
    pub friction: f64,
    /// Render radius in metres (used for collision and drawing).
    pub radius: f64,
    /// Set when the body should be removed from the world.
    pub alive: bool,
}

impl RigidBody {
    /// A disc of uniform density: `I = ½ m r²`.
    pub fn disc(position: Vec2, radius: f64, mass: f64) -> Self {
        assert!(radius > 0.0 && mass > 0.0, "radius and mass must be positive");
        Self {
            position,
            velocity: Vec2::ZERO,
            angle: 0.0,
            angular_velocity: 0.0,
            force: Vec2::ZERO,
            torque: 0.0,
            mass,
            inertia: 0.5 * mass * radius * radius,
            restitution: 0.6,
            friction: 0.4,
            radius,
            alive: true,
        }
    }

    /// A rod of length `len` rotating about its centre: `I = 1/12 m len²`.
    pub fn rod(position: Vec2, len: f64, mass: f64) -> Self {
        let mut b = Self::disc(position, len * 0.5, mass);
        b.inertia = mass * len * len / 12.0;
        b
    }

    /// A point-like body with negligible inertia (essentially a particle).
    pub fn point(position: Vec2, mass: f64) -> Self {
        let mut b = Self::disc(position, 0.05, mass);
        b.inertia = 1e-6;
        b
    }

    pub fn with_velocity(mut self, v: Vec2) -> Self {
        self.velocity = v;
        self
    }

    pub fn with_restitution(mut self, e: f64) -> Self {
        self.restitution = e.clamp(0.0, 1.0);
        self
    }

    #[inline]
    pub fn kinetic_energy(&self) -> f64 {
        0.5 * self.mass * self.velocity.length_squared()
            + 0.5 * self.inertia * self.angular_velocity * self.angular_velocity
    }

    #[inline]
    pub fn momentum(&self) -> Vec2 {
        self.velocity * self.mass
    }

    /// Angular momentum about the centre of mass, kg·m²/s.
    #[inline]
    pub fn angular_momentum(&self) -> f64 {
        self.inertia * self.angular_velocity
    }

    /// Apply a force at a world-space point, producing both force and torque.
    ///
    /// This is how levers, gears and wrenches actually work: the *lever arm*
    /// `r × F` is what creates the torque.
    pub fn apply_force_at(&mut self, world_point: Vec2, force: Vec2) {
        self.force += force;
        let r = world_point - self.position;
        self.torque += r.cross(force);
    }

    /// Apply a pure torque (N·m) with no net force — a couple.
    pub fn apply_torque(&mut self, torque: f64) {
        self.torque += torque;
    }

    /// Linear + angular update using accumulated force/torque.
    pub fn integrate(&mut self, dt: f64) {
        self.velocity += self.force / self.mass * dt;
        self.position += self.velocity * dt;
        self.angular_velocity += self.torque / self.inertia * dt;
        self.angle += self.angular_velocity * dt;
        self.force = Vec2::ZERO;
        self.torque = 0.0;
    }

    /// World-space position of a point given in body-local coordinates.
    pub fn world_point(&self, local: Vec2) -> Vec2 {
        self.position + local.rot(self.angle)
    }

    /// Velocity of a point fixed to this body (rigid-body velocity field).
    ///
    /// `v_point = v_cm + ω × r` — the reason a rolling wheel's top moves at
    /// twice the speed of its axle.
    pub fn point_velocity(&self, world_point: Vec2) -> Vec2 {
        let r = world_point - self.position;
        self.velocity + r.perp() * self.angular_velocity
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-9;

    #[test]
    fn particle_integrates_free_fall() {
        let mut p = Particle::new(Vec2::new(0.0, 100.0), 2.0);
        p.force = Vec2::new(0.0, -2.0 * 9.81); // F = m g
        p.integrate(1.0);
        // Semi-implicit Euler: v = −9.81, h = 100 − 9.81 = 90.19
        assert!((p.velocity.y - (-9.81)).abs() < EPS);
        assert!((p.position.y - 90.19).abs() < EPS);
        assert_eq!(p.force, Vec2::ZERO, "force must clear each step");
    }

    #[test]
    fn disc_inertia_is_half_mr_squared() {
        let b = RigidBody::disc(Vec2::ZERO, 2.0, 6.0);
        assert!((b.inertia - 0.5 * 6.0 * 4.0).abs() < EPS);
    }

    #[test]
    fn rod_inertia_is_one_twelfth_ml_squared() {
        let b = RigidBody::rod(Vec2::ZERO, 3.0, 12.0);
        assert!((b.inertia - 12.0 * 9.0 / 12.0).abs() < EPS);
    }

    #[test]
    fn force_off_centre_creates_torque() {
        let mut b = RigidBody::disc(Vec2::ZERO, 1.0, 1.0);
        // Push the right-hand edge upward: torque = r × F = (1,0) × (0,10) = +10
        b.apply_force_at(Vec2::new(1.0, 0.0), Vec2::new(0.0, 10.0));
        assert!((b.torque - 10.0).abs() < EPS);
        assert!((b.force.y - 10.0).abs() < EPS);
    }

    #[test]
    fn force_through_centre_creates_no_torque() {
        let mut b = RigidBody::disc(Vec2::new(3.0, 4.0), 1.0, 1.0);
        b.apply_force_at(Vec2::new(3.0, 4.0), Vec2::new(100.0, -50.0));
        assert!(b.torque.abs() < EPS, "torque should be 0, got {}", b.torque);
    }

    #[test]
    fn torque_spins_body_up() {
        let mut b = RigidBody::disc(Vec2::ZERO, 1.0, 2.0); // I = 1.0
        b.torque = 4.0;
        b.integrate(0.5);
        assert!((b.angular_velocity - 2.0).abs() < EPS, "ω = τ/I·dt = 2");
        assert!((b.angle - 1.0).abs() < EPS, "θ = ω·dt = 1");
    }

    #[test]
    fn rolling_top_moves_twice_as_fast_as_axle() {
        // Pure rolling to the right: v_cm = +v, so ω must be clockwise (negative
        // in our CCW-positive convention) for the contact point to be at rest.
        let r = 0.5;
        let mut b = RigidBody::disc(Vec2::ZERO, r, 1.0);
        b.velocity = Vec2::new(2.0, 0.0);
        b.angular_velocity = -2.0 / r; // rolling without slipping
        let top = b.position + Vec2::new(0.0, r);
        let v_top = b.point_velocity(top);
        assert!((v_top.x - 4.0).abs() < 1e-9, "top should move at 2v, got {}", v_top.x);
        // The contact point must be stationary for rolling without slipping.
        let contact = b.position + Vec2::new(0.0, -r);
        let v_contact = b.point_velocity(contact);
        assert!(v_contact.length() < 1e-9, "contact point slips: {v_contact:?}");
    }

    #[test]
    fn angular_momentum_is_inertia_times_omega() {
        let mut b = RigidBody::disc(Vec2::ZERO, 2.0, 5.0);
        b.angular_velocity = 3.0;
        assert!((b.angular_momentum() - b.inertia * 3.0).abs() < EPS);
    }
}
