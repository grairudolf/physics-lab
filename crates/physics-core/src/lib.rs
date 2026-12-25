//! # physics-core
//!
//! A small, dependency-free 2D physics engine written to be *read*.
//!
//! Nothing in this crate talks to a screen, a file or the network — it is
//! pure numerics, so every simulation built on it runs headless and offline.
//!
//! ## The pieces
//!
//! | module | what it gives you |
//! |---|---|
//! | [`vec`] | [`Vec2`]/[`Vec3`], plus [`constants`] (SI values used everywhere) |
//! | [`integrators`] | Euler / symplectic / Verlet / RK4 / adaptive RK45 |
//! | [`bodies`] | [`Particle`] and [`RigidBody`] with torque and rolling |
//! | [`forces`] | gravity, Hooke, drag, Coulomb, Lorentz, buoyancy, relativity |
//! | [`energy`] | [`EnergyBook`] — conservation & drift measurement |
//! | [`collision`] | circle/floor/AABB detection plus an impulse solver |
//! | [`constraints`] | ropes, springs, and the simple machines (lever, pulley, gear, ramp) |
//!
//! ## Design notes
//!
//! * **`f64` everywhere.** These sims exist to show `9.80665`, not to be fast.
//! * **Flat `f64` state vectors** in [`integrators::System`] so any method can
//!   integrate any system — including swapping methods on the same problem to
//!   watch the energy behaviour change.
//! * **Position-based constraints** for ropes: simple, stable, and the same
//!   idea behind XPBD, which students meet later.
//! * **Zero dependencies**, so the whole project builds and runs offline.

pub mod bodies;
pub mod collision;
pub mod constraints;
pub mod energy;
pub mod forces;
pub mod integrators;
pub mod vec;

pub use bodies::{Particle, RigidBody};
pub use collision::{circle_circle, circle_floor, Contact};
pub use energy::{Energy, EnergyBook};
pub use integrators::{integrate_n, step, Method, System};
pub use vec::{Vec2, Vec3};

/// Version of the engine's public API.
pub const API_VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    use super::*;

    /// End-to-end sanity check: drop a ball, bounce it, and confirm energy is
    /// tracked sanely through the whole pipeline.
    #[test]
    fn dropped_ball_bounces_and_loses_energy_to_restitution() {
        let mut ball = RigidBody::disc(Vec2::new(0.0, 10.0), 0.5, 1.0).with_restitution(0.6);
        let dt = 1.0 / 240.0;
        let g = vec::constants::G0;

        let mut book = EnergyBook::new();
        book.reset(energy::Energy {
            potential: 10.0 * g,
            ..Default::default()
        });

        let mut peak_after_first_bounce = 0.0;
        let mut bounces = 0;
        let mut was_falling = true;

        for _ in 0..2400 {
            // Free fall.
            ball.velocity.y -= g * dt;
            ball.position += ball.velocity * dt;

            if let Some(c) = collision::circle_floor(ball.position, ball.radius, 0.0, 0.6, 0.3) {
                collision::resolve_static_floor(&mut ball, &c);
                bounces += 1;
            }

            let e = energy::Energy {
                kinetic: ball.kinetic_energy(),
                potential: ball.position.y * g,
                ..Default::default()
            };
            book.record(e);

            if ball.velocity.y > 0.0 && was_falling && bounces == 1 {
                peak_after_first_bounce = ball.position.y;
            }
            was_falling = ball.velocity.y < 0.0;
        }

        assert!(bounces >= 3, "expected several bounces, got {bounces}");
        // After an inelastic bounce the ball must not return to its start height.
        assert!(
            peak_after_first_bounce < 10.0 - 1.0,
            "first bounce peaked at {peak_after_first_bounce} m, should be well under 10 m"
        );
        // Mechanical energy must have decreased overall (restitution < 1).
        assert!(
            book.current() < book.reference(),
            "energy should end lower than it started"
        );
    }
}
