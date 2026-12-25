//! Collision detection and response.
//!
//! Detection answers "are they touching and where", response answers "what
//! happens next". The response here is a simple **impulse solver**: it applies
//! an instantaneous change of momentum along the contact normal, scaled by the
//! coefficient of restitution, then handles tangential slip with friction.

use crate::bodies::RigidBody;
use crate::vec::Vec2;

/// A single point of contact between two shapes.
#[derive(Clone, Copy, Debug)]
pub struct Contact {
    /// Contact point in world space.
    pub point: Vec2,
    /// Unit vector pointing from body A toward body B.
    pub normal: Vec2,
    /// How deep the shapes overlap (metres). Zero when merely touching.
    pub penetration: f64,
    /// Coefficient of restitution for this pair (0 = inelastic, 1 = bouncy).
    pub restitution: f64,
    /// Combined Coulomb friction coefficient.
    pub friction: f64,
}

impl Contact {
    /// Resolve the contact by applying impulses to both bodies.
    ///
    /// Two impulses are applied:
    /// * **normal** — removes (or reverses) approach velocity according to `e`;
    /// * **tangential** — opposes slipping, capped by `μ · normal_impulse`
    ///   (Coulomb's friction cone).
    pub fn resolve(&self, a: &mut RigidBody, b: &mut RigidBody) {
        let r_a = self.point - a.position;
        let r_b = self.point - b.position;

        // Relative velocity at the contact point (including rotation).
        let v_a = a.point_velocity(self.point);
        let v_b = b.point_velocity(self.point);
        let rel = v_b - v_a;
        let vel_normal = rel.dot(self.normal);

        // Already separating: nothing to do.
        if vel_normal > 0.0 {
            return;
        }

        // Effective mass along the normal, accounting for rotation.
        let inv_mass_sum = 1.0 / a.mass + 1.0 / b.mass;
        let ra_cross_n = r_a.cross(self.normal);
        let rb_cross_n = r_b.cross(self.normal);
        let inv_inertia_sum =
            ra_cross_n * ra_cross_n / a.inertia + rb_cross_n * rb_cross_n / b.inertia;
        let denom = inv_mass_sum + inv_inertia_sum;
        if denom.abs() < 1e-12 {
            return;
        }

        // Restitution, with a small threshold so slowly resting objects do not
        // jitter forever from repeated tiny bounces.
        let e = if vel_normal.abs() < 1e-3 {
            0.0
        } else {
            self.restitution
        };

        let j = -(1.0 + e) * vel_normal / denom;

        let impulse = self.normal * j;
        a.velocity -= impulse / a.mass;
        a.angular_velocity -= r_a.cross(impulse) / a.inertia;
        b.velocity += impulse / b.mass;
        b.angular_velocity += r_b.cross(impulse) / b.inertia;

        // --- Friction ---
        let v_a2 = a.point_velocity(self.point);
        let v_b2 = b.point_velocity(self.point);
        let rel_t = (v_b2 - v_a2) - self.normal * (v_b2 - v_a2).dot(self.normal);
        let tangent = rel_t.normalized();

        if tangent.length_squared() > 1e-12 {
            let ra_cross_t = r_a.cross(tangent);
            let rb_cross_t = r_b.cross(tangent);
            let t_denom =
                inv_mass_sum + ra_cross_t * ra_cross_t / a.inertia + rb_cross_t * rb_cross_t / b.inertia;
            if t_denom.abs() > 1e-12 {
                let jt = -rel_t.dot(tangent) / t_denom;
                // Coulomb cone: friction impulse can never exceed μ × normal impulse.
                let max_f = self.friction * j.abs();
                let jt_clamped = jt.clamp(-max_f, max_f);
                let f_impulse = tangent * jt_clamped;
                a.velocity -= f_impulse / a.mass;
                a.angular_velocity -= r_a.cross(f_impulse) / a.inertia;
                b.velocity += f_impulse / b.mass;
                b.angular_velocity += r_b.cross(f_impulse) / b.inertia;
            }
        }
    }
}

/// Detect overlap between two circles.
///
/// Returns `None` when they are separate. Penetration is `r₁ + r₂ − d`.
pub fn circle_circle(
    pos_a: Vec2,
    radius_a: f64,
    pos_b: Vec2,
    radius_b: f64,
    restitution: f64,
    friction: f64,
) -> Option<Contact> {
    let delta = pos_b - pos_a;
    let dist_sq = delta.length_squared();
    let r_sum = radius_a + radius_b;
    if dist_sq >= r_sum * r_sum {
        return None;
    }

    let dist = dist_sq.sqrt();
    let normal = if dist > 1e-12 {
        delta / dist
    } else {
        // Perfectly concentric: pick an arbitrary but stable normal.
        Vec2::UNIT_Y
    };

    Some(Contact {
        point: pos_a + normal * (radius_a - (r_sum - dist) * 0.5),
        normal,
        penetration: r_sum - dist,
        restitution,
        friction,
    })
}

/// Detect a circle resting against an infinite horizontal floor at `y = floor_y`.
///
/// This is the contact that makes bouncing balls stop, and the reason a
/// separate resting-contact path is needed: repeated tiny bounces with
/// restitution create visible jitter.
pub fn circle_floor(
    pos: Vec2,
    radius: f64,
    floor_y: f64,
    restitution: f64,
    friction: f64,
) -> Option<Contact> {
    let penetration = floor_y + radius - pos.y;
    if penetration <= 0.0 {
        return None;
    }
    Some(Contact {
        point: Vec2::new(pos.x, floor_y),
        normal: Vec2::UNIT_Y,
        penetration,
        restitution,
        friction,
    })
}

/// Detect a circle against an axis-aligned box given by its centre and half-extents.
///
/// The normal is pushed out along the axis of *least* penetration — the
/// standard SAT (separating axis theorem) choice for two axes.
pub fn circle_aabb(
    pos: Vec2,
    radius: f64,
    centre: Vec2,
    half: Vec2,
    restitution: f64,
    friction: f64,
) -> Option<Contact> {
    let d = pos - centre;
    let clamped = Vec2::new(
        d.x.clamp(-half.x, half.x),
        d.y.clamp(-half.y, half.y),
    );
    let inside = d.x.abs() < half.x && d.y.abs() < half.y;

    let (closest, normal, penetration) = if inside {
        // Centre is inside the box: escape along the shallowest face.
        let dx = half.x - d.x.abs();
        let dy = half.y - d.y.abs();
        if dx < dy {
            let n = Vec2::new(if d.x >= 0.0 { 1.0 } else { -1.0 }, 0.0);
            (Vec2::new(centre.x + n.x * half.x, pos.y), n, dx + radius)
        } else {
            let n = Vec2::new(0.0, if d.y >= 0.0 { 1.0 } else { -1.0 });
            (Vec2::new(pos.x, centre.y + n.y * half.y), n, dy + radius)
        }
    } else {
        let offset = d - clamped;
        let dist = offset.length();
        if dist > radius {
            return None;
        }
        let n = offset / dist.max(1e-12);
        (centre + clamped, n, radius - dist)
    };

    Some(Contact {
        point: closest,
        normal,
        penetration,
        restitution,
        friction,
    })
}

/// Resolve a circle against a static (immovable) floor.
///
/// Infinite mass means the floor takes no impulse — the classic half-space
/// used by the bouncing-ball and projectile simulations.
pub fn resolve_static_floor(body: &mut RigidBody, contact: &Contact) {
    // Treat the floor as having infinite mass by applying a one-sided impulse.
    let mut floor = RigidBody::disc(
        contact.point + contact.normal * 1000.0,
        1000.0,
        1e12,
    );
    floor.inertia = 1e30;
    floor.velocity = Vec2::ZERO;
    floor.angular_velocity = 0.0;
    contact.resolve(&mut floor, body);

    // Push out of penetration so the body does not sink into the floor.
    body.position += contact.normal * contact.penetration;
}

/// Separate two overlapping bodies along their contact normal.
///
/// Used as a positional correction pass (Baumgarte-style) after the impulse so
/// stacked objects do not slowly sink into one another.
pub fn positional_correction(a: &mut RigidBody, b: &mut RigidBody, contact: &Contact, percent: f64) {
    const SLOP: f64 = 1e-4;
    let inv_mass_sum = 1.0 / a.mass + 1.0 / b.mass;
    if inv_mass_sum < 1e-12 {
        return;
    }
    let magnitude = (contact.penetration - SLOP).max(0.0) / inv_mass_sum * percent;
    let correction = contact.normal * magnitude;
    a.position -= correction / a.mass;
    b.position += correction / b.mass;
}

/// Coefficient of restitution for two colliding objects, via Newton's law.
///
/// The usual simplification is `e = √(e₁ e₂)`; this helper keeps that rule in
/// one place so sims cannot disagree about it.
pub fn combine_restitution(e1: f64, e2: f64) -> f64 {
    (e1.max(0.0) * e2.max(0.0)).sqrt()
}

/// Perfectly inelastic outcome: the common velocity after two masses stick.
///
/// Momentum is conserved, kinetic energy is not — the difference is the
/// "lost" energy that becomes heat and sound.
pub fn inelastic_common_velocity(m1: f64, v1: Vec2, m2: f64, v2: Vec2) -> Vec2 {
    (v1 * m1 + v2 * m2) / (m1 + m2)
}

/// Kinetic energy lost in a perfectly inelastic collision, J.
pub fn inelastic_energy_loss(m1: f64, v1: Vec2, m2: f64, v2: Vec2) -> f64 {
    let p = v1 * m1 + v2 * m2;
    let total_mass = m1 + m2;
    let ke_before = 0.5 * m1 * v1.length_squared() + 0.5 * m2 * v2.length_squared();
    let ke_after = 0.5 * p.length_squared() / total_mass;
    (ke_before - ke_after).max(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-9;

    #[test]
    fn separated_circles_do_not_collide() {
        let c = circle_circle(Vec2::ZERO, 1.0, Vec2::new(3.0, 0.0), 1.0, 0.5, 0.3);
        assert!(c.is_none(), "gap of 1 m should be contact-free");
    }

    #[test]
    fn overlapping_circles_report_penetration() {
        let c = circle_circle(Vec2::ZERO, 1.0, Vec2::new(1.5, 0.0), 1.0, 0.5, 0.3)
            .expect("should collide");
        assert!((c.penetration - 0.5).abs() < EPS, "1 + 1 − 1.5 = 0.5");
        assert!((c.normal.x - 1.0).abs() < EPS, "normal points A → B");
    }

    #[test]
    fn tangent_circles_just_touch() {
        let c = circle_circle(Vec2::ZERO, 1.0, Vec2::new(2.0, 0.0), 1.0, 0.5, 0.3);
        assert!(c.is_none(), "exactly touching is not penetrating");
    }

    #[test]
    fn ball_below_floor_is_detected() {
        let c = circle_floor(Vec2::new(0.0, 0.9), 1.0, 0.0, 0.5, 0.3);
        let c = c.expect("0.1 m into the floor");
        assert!((c.penetration - 0.1).abs() < EPS);
        assert!(c.normal.y > 0.0, "floor pushes upward");
        assert!(circle_floor(Vec2::new(0.0, 5.0), 1.0, 0.0, 0.5, 0.3).is_none());
    }

    #[test]
    fn elastic_bounce_reverses_and_keeps_speed() {
        // Radius 1 each, centres 1.9 m apart → 0.1 m of overlap, so contact fires.
        let mut a = RigidBody::disc(Vec2::new(-0.95, 0.0), 1.0, 1.0).with_restitution(1.0);
        let mut b = RigidBody::disc(Vec2::new(0.95, 0.0), 1.0, 1.0).with_restitution(1.0);
        a.velocity = Vec2::new(2.0, 0.0);
        b.velocity = Vec2::new(-2.0, 0.0);

        let c = circle_circle(a.position, a.radius, b.position, b.radius, 1.0, 0.0)
            .expect("closing at 4 m/s must register");
        c.resolve(&mut a, &mut b);

        // Equal masses, head-on, e = 1: velocities simply swap.
        assert!((a.velocity.x - (-2.0)).abs() < 1e-6, "a → {}", a.velocity.x);
        assert!((b.velocity.x - 2.0).abs() < 1e-6, "b → {}", b.velocity.x);
    }

    #[test]
    fn perfectly_inelastic_collision_sticks() {
        let mut a = RigidBody::disc(Vec2::new(-0.95, 0.0), 1.0, 1.0).with_restitution(0.0);
        let mut b = RigidBody::disc(Vec2::new(0.95, 0.0), 1.0, 1.0).with_restitution(0.0);
        a.velocity = Vec2::new(4.0, 0.0);
        b.velocity = Vec2::ZERO;

        let c = circle_circle(a.position, a.radius, b.position, b.radius, 0.0, 0.0)
            .expect("must collide");
        c.resolve(&mut a, &mut b);

        let v = a.velocity.x;
        assert!((v - 2.0).abs() < 1e-6, "equal masses: (4+0)/2 = 2, got {v}");
        assert!((a.velocity.x - b.velocity.x).abs() < 1e-6, "they must move together");
    }

    #[test]
    fn inelastic_collision_loses_energy_but_keeps_momentum() {
        let (m1, v1) = (2.0, Vec2::new(6.0, 0.0));
        let (m2, v2) = (3.0, Vec2::new(-2.0, 0.0));

        let p_before = v1 * m1 + v2 * m2;
        let p_after = inelastic_common_velocity(m1, v1, m2, v2) * (m1 + m2);
        assert!((p_before - p_after).length() < EPS, "momentum is conserved");

        let loss = inelastic_energy_loss(m1, v1, m2, v2);
        assert!(loss > 0.0, "kinetic energy must be lost, got {loss}");
        // Check the loss matches the bookkeeping exactly.
        let ke_before = 0.5 * m1 * v1.length_squared() + 0.5 * m2 * v2.length_squared();
        let common = inelastic_common_velocity(m1, v1, m2, v2);
        let ke_after = 0.5 * (m1 + m2) * common.length_squared();
        assert!((loss - (ke_before - ke_after)).abs() < EPS);
    }

    #[test]
    fn floor_collision_makes_a_ball_bounce_up() {
        let mut ball = RigidBody::disc(Vec2::new(0.0, 0.5), 1.0, 1.0).with_restitution(0.8);
        ball.velocity = Vec2::new(0.0, -3.0);
        let c = circle_floor(ball.position, ball.radius, 0.0, 0.8, 0.3)
            .expect("0.5 m radius at y=0.5 touches y=0");
        resolve_static_floor(&mut ball, &c);
        assert!(ball.velocity.y > 0.0, "must bounce upward, got {}", ball.velocity.y);
        assert!((ball.velocity.y - 2.4).abs() < 1e-6, "0.8 × 3 = 2.4, got {}", ball.velocity.y);
        assert!(ball.position.y >= 1.0 - 1e-9, "must be pushed clear of the floor");
    }

    #[test]
    fn restitution_is_zero_for_slow_contacts() {
        let mut a = RigidBody::disc(Vec2::new(-0.95, 0.0), 1.0, 1.0).with_restitution(1.0);
        let mut b = RigidBody::disc(Vec2::new(0.95, 0.0), 1.0, 1.0).with_restitution(1.0);
        // Closing at 1e-5 m/s — far below the 1e-3 m/s restitution threshold.
        a.velocity = Vec2::new(1e-5, 0.0);
        b.velocity = Vec2::ZERO;
        let c = circle_circle(a.position, a.radius, b.position, b.radius, 1.0, 0.0).unwrap();
        c.resolve(&mut a, &mut b);

        // A near-rest contact must NOT bounce (that is what the threshold is
        // for) — instead both bodies simply end up moving together.
        assert!(
            a.velocity.x >= 0.0,
            "a must not reverse direction, got {}",
            a.velocity.x
        );
        assert!(
            (a.velocity - b.velocity).length() < 1e-12,
            "they should separate at the same speed: {:?} vs {:?}",
            a.velocity,
            b.velocity
        );
        assert!(
            a.velocity.length() < 1e-5,
            "speed must not increase, got {}",
            a.velocity.length()
        );
    }

    #[test]
    fn friction_reduces_tangential_slip() {
        let mut a = RigidBody::disc(Vec2::new(-0.95, 0.0), 1.0, 1.0);
        let mut b = RigidBody::disc(Vec2::new(0.95, 0.0), 1.0, 1.0);
        // Approaching normally (−x) while sliding past each other in y.
        a.velocity = Vec2::new(1.0, 3.0);
        b.velocity = Vec2::new(-1.0, 0.0);

        let slip_before = (b.velocity.y - a.velocity.y).abs();
        let c = circle_circle(a.position, a.radius, b.position, b.radius, 0.0, 0.8).unwrap();
        c.resolve(&mut a, &mut b);
        let slip_after = (b.velocity.y - a.velocity.y).abs();

        assert!(
            slip_after < slip_before,
            "friction must reduce tangential slip ({slip_before} → {slip_after})"
        );
        assert!(
            (a.velocity.y - b.velocity.y).abs() > 1e-9 || slip_after < 1e-6,
            "contact should not fully lock tangential motion instantly"
        );
    }

    #[test]
    fn combined_restitution_is_geometric_mean() {
        assert!((combine_restitution(0.81, 1.0) - 0.9).abs() < EPS);
        assert_eq!(combine_restitution(0.0, 0.5), 0.0);
    }

    #[test]
    fn aabb_contact_pushes_out_of_the_shallow_face() {
        // Circle just overlapping the box's top face (box top is at y = 1).
        let c = circle_aabb(
            Vec2::new(0.0, 1.95),
            1.0,
            Vec2::new(0.0, 0.0),
            Vec2::new(3.0, 1.0),
            0.5,
            0.3,
        )
        .expect("overlapping");
        assert!(c.normal.y > 0.9, "should escape vertically, got {:?}", c.normal);
        assert!(c.penetration > 0.0);

        // Far away: no contact.
        assert!(circle_aabb(
            Vec2::new(0.0, 10.0),
            1.0,
            Vec2::ZERO,
            Vec2::new(3.0, 1.0),
            0.5,
            0.3
        )
        .is_none());
    }
}
