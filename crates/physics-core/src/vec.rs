//! Small vector maths used throughout the engine.
//!
//! Deliberately *not* a linear-algebra library: only 2D/3D vectors and the
//! handful of operations the simulations actually need. Everything is `f64`
//! because these sims are about **understanding physics**, where showing
//! `9.80665` matters more than squeezing out `f32` speed.

use std::fmt;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

/// 2D vector. Used by every planar simulation (projectiles, orbits, machines…).
#[derive(Clone, Copy, PartialEq, Default)]
pub struct Vec2 {
    pub x: f64,
    pub y: f64,
}

/// 3D vector. Reserved for the few genuinely spatial topics (magnetic
/// deflection, angular momentum / gyroscopes).
#[derive(Clone, Copy, PartialEq, Default)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec2 {
    pub const ZERO: Vec2 = Vec2 { x: 0.0, y: 0.0 };
    pub const UNIT_X: Vec2 = Vec2 { x: 1.0, y: 0.0 };
    pub const UNIT_Y: Vec2 = Vec2 { x: 0.0, y: 1.0 };

    #[inline]
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    /// Vector from polar coordinates (angle in radians, CCW from +x).
    #[inline]
    pub fn from_polar(r: f64, theta: f64) -> Self {
        let (s, c) = theta.sin_cos();
        Self {
            x: r * c,
            y: r * s,
        }
    }

    #[inline]
    pub fn dot(self, other: Vec2) -> f64 {
        self.x * other.x + self.y * other.y
    }

    /// 2D cross product (the z-component of the 3D cross product).
    #[inline]
    pub fn cross(self, other: Vec2) -> f64 {
        self.x * other.y - self.y * other.x
    }

    #[inline]
    pub fn length_squared(self) -> f64 {
        self.dot(self)
    }

    #[inline]
    pub fn length(self) -> f64 {
        self.length_squared().sqrt()
    }

    #[inline]
    pub fn distance(self, other: Vec2) -> f64 {
        (self - other).length()
    }

    /// Unit vector, or `Vec2::ZERO` if the vector is (near) zero.
    #[inline]
    pub fn normalized(self) -> Vec2 {
        let len = self.length();
        if len > f64::EPSILON {
            self / len
        } else {
            Vec2::ZERO
        }
    }

    /// Rotate by `angle` radians counter-clockwise.
    #[inline]
    pub fn rot(self, angle: f64) -> Vec2 {
        let (s, c) = angle.sin_cos();
        Vec2::new(self.x * c - self.y * s, self.x * s + self.y * c)
    }

    /// Perpendicular vector (90° counter-clockwise).
    #[inline]
    pub fn perp(self) -> Vec2 {
        Vec2::new(-self.y, self.x)
    }

    #[inline]
    pub fn lerp(self, other: Vec2, t: f64) -> Vec2 {
        self + (other - self) * t
    }

    #[inline]
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }
}

impl Vec3 {
    pub const ZERO: Vec3 = Vec3 {
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };

    #[inline]
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    #[inline]
    pub fn dot(self, other: Vec3) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    #[inline]
    pub fn cross(self, other: Vec3) -> Vec3 {
        Vec3::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    #[inline]
    pub fn length_squared(self) -> f64 {
        self.dot(self)
    }

    #[inline]
    pub fn length(self) -> f64 {
        self.length_squared().sqrt()
    }

    #[inline]
    pub fn normalized(self) -> Vec3 {
        let len = self.length();
        if len > f64::EPSILON {
            self / len
        } else {
            Vec3::ZERO
        }
    }

    /// Drop the z component — handy when a 3D result is drawn on a 2D canvas.
    #[inline]
    pub fn xy(self) -> Vec2 {
        Vec2::new(self.x, self.y)
    }
}

macro_rules! impl_vec_ops {
    ($t:ident { $($f:ident),+ }) => {
        impl Add for $t {
            type Output = Self;
            #[inline]
            fn add(self, rhs: Self) -> Self {
                Self { $($f: self.$f + rhs.$f),+ }
            }
        }
        impl Sub for $t {
            type Output = Self;
            #[inline]
            fn sub(self, rhs: Self) -> Self {
                Self { $($f: self.$f - rhs.$f),+ }
            }
        }
        impl Mul<f64> for $t {
            type Output = Self;
            #[inline]
            fn mul(self, rhs: f64) -> Self {
                Self { $($f: self.$f * rhs),+ }
            }
        }
        impl Div<f64> for $t {
            type Output = Self;
            #[inline]
            fn div(self, rhs: f64) -> Self {
                Self { $($f: self.$f / rhs),+ }
            }
        }
        impl Neg for $t {
            type Output = Self;
            #[inline]
            fn neg(self) -> Self {
                Self { $($f: -self.$f),+ }
            }
        }
        impl AddAssign for $t {
            #[inline]
            fn add_assign(&mut self, rhs: Self) {
                $(self.$f += rhs.$f;)+
            }
        }
        impl SubAssign for $t {
            #[inline]
            fn sub_assign(&mut self, rhs: Self) {
                $(self.$f -= rhs.$f;)+
            }
        }
    };
}

impl_vec_ops!(Vec2 { x, y });
impl_vec_ops!(Vec3 { x, y, z });

impl fmt::Debug for Vec2 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Vec2").field(&self.x).field(&self.y).finish()
    }
}

impl fmt::Debug for Vec3 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Vec3")
            .field(&self.x)
            .field(&self.y)
            .field(&self.z)
            .finish()
    }
}

/// Physical constants (SI). Re-exported so the sims all agree on the numbers.
pub mod constants {
    /// Standard gravity, m/s².
    pub const G0: f64 = 9.80665;
    /// Gravitational constant, m³/(kg·s²).
    pub const G: f64 = 6.674_30e-11;
    /// Speed of light in vacuum, m/s.
    pub const C: f64 = 299_792_458.0;
    /// Gas constant, J/(mol·K).
    pub const R: f64 = 8.314_462_618;
    /// Avogadro's number, 1/mol.
    pub const N_A: f64 = 6.022_140_76e23;
    /// Boltzmann constant, J/K.
    pub const K_B: f64 = 1.380_649e-23;
    /// Atomic mass unit, kg.
    pub const U: f64 = 1.660_539_066_60e-27;
    /// Elementary charge, C.
    pub const E_CHARGE: f64 = 1.602_176_634e-19;
    /// Electron rest mass, kg.
    pub const M_E: f64 = 9.109_383_7015e-31;
    /// Proton rest mass, kg.
    pub const M_P: f64 = 1.672_621_923_69e-27;
    /// Permittivity of free space, F/m.
    pub const EPSILON_0: f64 = 8.854_187_8128e-12;
    /// Permeability of free space, H/m.
    pub const MU_0: f64 = 1.256_637_062_12e-6;
    /// Stefan–Boltzmann constant, W/(m²·K⁴).
    pub const SIGMA: f64 = 5.670_374_419e-8;
    /// Earth mass, kg.
    pub const M_EARTH: f64 = 5.972_2e24;
    /// Earth mean radius, m.
    pub const R_EARTH: f64 = 6.371e6;
    /// Sun mass, kg.
    pub const M_SUN: f64 = 1.988_92e30;
    /// Earth–Sun mean distance, m.
    pub const AU: f64 = 1.495_978_707e11;
    /// Universal gas constant variant: k_B in eV/K.
    pub const K_B_EV: f64 = 8.617_333_262e-5;
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-12;

    #[test]
    fn dot_and_cross_are_orthogonal() {
        let a = Vec2::new(3.0, 4.0);
        let b = Vec2::new(-4.0, 3.0);
        assert!((a.dot(b)).abs() < EPS, "perpendicular vectors dot to 0");
        assert!((a.cross(b) - 25.0).abs() < EPS);
    }

    #[test]
    fn length_matches_pythagoras() {
        let v = Vec2::new(3.0, 4.0);
        assert!((v.length() - 5.0).abs() < EPS);
    }

    #[test]
    fn normalized_has_unit_length() {
        let v = Vec2::new(10.0, -3.0).normalized();
        assert!((v.length() - 1.0).abs() < EPS);
        assert_eq!(Vec2::ZERO.normalized(), Vec2::ZERO, "zero stays zero");
    }

    #[test]
    fn rotation_preserves_length() {
        let v = Vec2::new(2.0, 5.0);
        for angle in [0.0, 0.3, 1.7, std::f64::consts::PI] {
            assert!((v.rot(angle).length() - v.length()).abs() < EPS);
        }
    }

    #[test]
    fn cross3d_is_right_handed() {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let z = x.cross(y);
        assert!((z - Vec3::new(0.0, 0.0, 1.0)).length() < EPS);
    }

    #[test]
    fn scalar_distributes_over_add() {
        let a = Vec2::new(1.5, -2.5);
        let b = Vec2::new(-0.5, 4.0);
        let lhs = (a + b) * 3.0;
        let rhs = a * 3.0 + b * 3.0;
        assert!((lhs - rhs).length() < EPS);
    }
}
