// Copyright (c) 2026 Jorge Andre Castro
// SPDX-License-Identifier: MIT OR Apache-2.0

#![no_std]
#![warn(missing_docs)]
#![forbid(unsafe_code)]

//! # embedded-trig-fixed
//!
//! Trigonometry in **Q16.16 fixed-point** (`i32`) for `no_std` embedded systems:
//! no FPU, no `unsafe`, a single tiny dependency (`embedded-sqrt`).
//!
//! * `sin` / `cos`: 257-entry quarter-wave table + linear interpolation.
//! * `atan` / `atan2` / `asin` / `acos`: vectoring-mode CORDIC (24 iterations).
//! * `atan_norm`: arc tangent normalized to `[-1, 1]`.
//! * `sqrt_q15`: Q15 square root provided by the [`embedded-sqrt`](https://crates.io/crates/embedded-sqrt) crate.
//! * No floating-point operation in the computations (only the convenience
//!   conversions `from_f32` / `to_f32` use floats).
//!
//! ```
//! use embedded_trig_fixed::{Fixed, sin, cos, atan2, consts::FRAC_PI_2};
//!
//! let s = sin(FRAC_PI_2);
//! assert!((s.to_f32() - 1.0).abs() < 1e-3);
//! let c = cos(Fixed::ZERO);
//! assert!((c.to_f32() - 1.0).abs() < 1e-3);
//! let a = atan2(Fixed::ONE, Fixed::ONE).unwrap();
//! assert!((a.to_f32() - 0.785_398).abs() < 1e-3);
//! ```

mod table;

use core::ops::{Add, Mul, Neg, Sub};
use table::{ATAN_TURNS, SIN_QUARTER};

/// Number of fractional bits.
pub const FRAC_BITS: u32 = 16;

/// Domain or computation errors.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrigError {
    /// The argument is outside the function's domain (e.g. `asin(2.0)`).
    OutOfDomain,
    /// `atan2(0, 0)` is undefined.
    ZeroVector,
    /// Division by zero (e.g. `tan(π/2)`).
    DivisionByZero,
    /// The result is outside the representable Q16.16 range.
    Overflow,
}

/// Signed Q16.16 fixed-point number (range ≈ ±32768, resolution ≈ 1.5·10⁻⁵).
///
/// The operations `+`, `-`, `*` and `-x` **saturate** instead of overflowing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Default, Hash)]
pub struct Fixed(i32);

impl Fixed {
    /// 0.0
    pub const ZERO: Fixed = Fixed(0);
    /// 1.0
    pub const ONE: Fixed = Fixed(1 << FRAC_BITS);
    /// -1.0
    pub const NEG_ONE: Fixed = Fixed(-(1 << FRAC_BITS));
    /// Largest representable value.
    pub const MAX: Fixed = Fixed(i32::MAX);
    /// Smallest representable value.
    pub const MIN: Fixed = Fixed(i32::MIN);

    /// Builds from the raw representation (value × 2¹⁶).
    #[inline]
    pub const fn from_raw(raw: i32) -> Self {
        Fixed(raw)
    }

    /// Raw representation (value × 2¹⁶).
    #[inline]
    pub const fn to_raw(self) -> i32 {
        self.0
    }

    /// Builds from an integer (saturating).
    #[inline]
    pub const fn from_int(n: i32) -> Self {
        let v = (n as i64) << FRAC_BITS;
        Fixed(clamp_i64(v))
    }

    /// Integer part (rounded toward −∞).
    #[inline]
    pub const fn to_int(self) -> i32 {
        self.0 >> FRAC_BITS
    }

    /// Conversion from `f32` (round to nearest, saturating, NaN → 0).
    pub fn from_f32(x: f32) -> Self {
        if x != x {
            return Fixed::ZERO;
        }
        let scaled = x * 65536.0;
        let r = if scaled >= 0.0 { scaled + 0.5 } else { scaled - 0.5 };
        Fixed(r as i32) // `as` saturates for floats
    }

    /// Conversion to `f32`.
    #[inline]
    pub fn to_f32(self) -> f32 {
        self.0 as f32 / 65536.0
    }

    /// Absolute value (saturating).
    #[inline]
    pub const fn abs(self) -> Self {
        Fixed(self.0.saturating_abs())
    }

    /// Division with division-by-zero detection (saturating result).
    pub fn checked_div(self, rhs: Fixed) -> Option<Fixed> {
        if rhs.0 == 0 {
            return None;
        }
        let v = ((self.0 as i64) << FRAC_BITS) / rhs.0 as i64;
        Some(Fixed(clamp_i64(v)))
    }
}

#[inline]
const fn clamp_i64(v: i64) -> i32 {
    if v > i32::MAX as i64 {
        i32::MAX
    } else if v < i32::MIN as i64 {
        i32::MIN
    } else {
        v as i32
    }
}

impl Add for Fixed {
    type Output = Fixed;
    #[inline]
    fn add(self, rhs: Fixed) -> Fixed {
        Fixed(self.0.saturating_add(rhs.0))
    }
}

impl Sub for Fixed {
    type Output = Fixed;
    #[inline]
    fn sub(self, rhs: Fixed) -> Fixed {
        Fixed(self.0.saturating_sub(rhs.0))
    }
}

impl Neg for Fixed {
    type Output = Fixed;
    #[inline]
    fn neg(self) -> Fixed {
        Fixed(self.0.saturating_neg())
    }
}

impl Mul for Fixed {
    type Output = Fixed;
    #[inline]
    fn mul(self, rhs: Fixed) -> Fixed {
        let v = (self.0 as i64 * rhs.0 as i64) >> FRAC_BITS;
        Fixed(clamp_i64(v))
    }
}

/// Mathematical constants in Q16.16.
pub mod consts {
    use super::Fixed;
    /// π
    pub const PI: Fixed = Fixed::from_raw(205_887);
    /// 2π
    pub const TAU: Fixed = Fixed::from_raw(411_775);
    /// π/2
    pub const FRAC_PI_2: Fixed = Fixed::from_raw(102_944);
    /// π/4
    pub const FRAC_PI_4: Fixed = Fixed::from_raw(51_472);
}

// ─────────────────────────────────────────────────────────────
// Radians ↔ binary angle (BAM: 2³² = one full turn)
// ─────────────────────────────────────────────────────────────

/// 2³² / (2π), arrondi : converts a Q16.16 angle into a 32-bit phase.
const RAD_TO_TURN: i64 = 683_565_276;
/// 2π in Q16.16 (raw value), for the inverse conversion.
const TAU_RAW: i64 = 411_775;

#[inline]
fn rad_to_phase(x: Fixed) -> u32 {
    // The product fits in i64 (|x| ≤ 2³¹, K ≈ 2²⁹·⁷); truncating to u32
    // performs the reduction modulo one turn exactly.
    ((x.0 as i64 * RAD_TO_TURN) >> FRAC_BITS) as u32
}

// ─────────────────────────────────────────────────────────────
// sin / cos
// ─────────────────────────────────────────────────────────────

/// Sine of an angle expressed in BAM (`2³²` = one full turn).
///
/// Very fast: ideal for control loops (FOC, DDS, …).
pub fn sin_bam(phase: u32) -> Fixed {
    let quadrant = phase >> 30;
    let mut r = phase & 0x3FFF_FFFF;
    if quadrant & 1 == 1 {
        r = (1 << 30) - r; // mirror: sin(π − θ) = sin(θ)
    }
    let idx = (r >> 22) as usize; // 0..=256
    let frac = (r & 0x3F_FFFF) as i64; // 22 bits
    let t0 = SIN_QUARTER[idx] as i64;
    let t1 = SIN_QUARTER[(idx + 1).min(256)] as i64;
    let v = t0 + (((t1 - t0) * frac) >> 22); // Q2.30
    let v = (v + (1 << 13)) >> 14; // → Q16.16, rounded
    let v = v as i32;
    Fixed(if quadrant >= 2 { -v } else { v })
}

/// Cosine of an angle expressed in BAM.
#[inline]
pub fn cos_bam(phase: u32) -> Fixed {
    sin_bam(phase.wrapping_add(1 << 30))
}

/// Sine (argument in radians).
///
/// Typical accuracy: < 2·10⁻⁵ absolute error.
pub fn sin(x: Fixed) -> Fixed {
    sin_bam(rad_to_phase(x))
}

/// Cosine (argument in radians).
pub fn cos(x: Fixed) -> Fixed {
    cos_bam(rad_to_phase(x))
}

/// Computes `(sin, cos)` with a single angle reduction.
pub fn sin_cos(x: Fixed) -> (Fixed, Fixed) {
    let p = rad_to_phase(x);
    (sin_bam(p), cos_bam(p))
}

/// Tangent.
///
/// Returns `Err(DivisionByZero)` if the cosine is zero and `Err(Overflow)` if
/// the result is outside the Q16.16 range.
pub fn tan(x: Fixed) -> Result<Fixed, TrigError> {
    let (s, c) = sin_cos(x);
    if c.0 == 0 {
        return Err(TrigError::DivisionByZero);
    }
    let raw = ((s.0 as i64) << FRAC_BITS) / c.0 as i64;
    if raw > i32::MAX as i64 || raw < i32::MIN as i64 {
        return Err(TrigError::Overflow);
    }
    Ok(Fixed::from_raw(raw as i32))
}

// ─────────────────────────────────────────────────────────────
// sqrt: provided by the `embedded-sqrt` crate (Q15, Newton-Raphson)
// ─────────────────────────────────────────────────────────────

/// Q15 square root, delegated to [`embedded_sqrt::sqrt`] (Newton-Raphson).
///
/// `a` is a Q15 value in `[0, 32767]` (`real = a / 32768`).
/// Zero or negative input returns `0`.
#[inline]
pub fn sqrt_q15(a: i32) -> i32 {
    embedded_sqrt::sqrt(a)
}

// Exact integer square root, used internally by `asin` / `acos`, where
// `sqrt(1 - x²)` needs more precision than Q15 offers close to ±1.
fn isqrt_u64(n: u64) -> u64 {
    let mut rem = n;
    let mut root = 0u64;
    let mut bit = 1u64 << 62;
    while bit > n {
        bit >>= 2;
    }
    while bit != 0 {
        if rem >= root + bit {
            rem -= root + bit;
            root = (root >> 1) + bit;
        } else {
            root >>= 1;
        }
        bit >>= 2;
    }
    root
}

// ─────────────────────────────────────────────────────────────
// atan2 / atan / asin / acos (vectoring CORDIC)
// ─────────────────────────────────────────────────────────────

/// Arc tangent of `y / x`, result in `(-π, π]`.
///
/// Returns `Err(ZeroVector)` for `(0, 0)`.
pub fn atan2(y: Fixed, x: Fixed) -> Result<Fixed, TrigError> {
    if x.0 == 0 && y.0 == 0 {
        return Err(TrigError::ZeroVector);
    }
    const HALF_TURN: i64 = 1 << 31;
    const GUARD: u32 = 20;

    let mut vx = (x.0 as i64) << GUARD;
    let mut vy = (y.0 as i64) << GUARD;
    let mut z: i64 = 0;

    // Half-turn pre-rotation to bring x ≥ 0.
    if vx < 0 {
        z = if vy >= 0 { HALF_TURN } else { -HALF_TURN };
        vx = -vx;
        vy = -vy;
    }

    for (i, &a) in ATAN_TURNS.iter().enumerate() {
        let (dx, dy) = (vy >> i, vx >> i);
        if vy >= 0 {
            vx += dx;
            vy -= dy;
            z += a as i64;
        } else {
            vx -= dx;
            vy += dy;
            z -= a as i64;
        }
    }

    // turns → Q16.16 radians, rounded.
    let rad = (z * TAU_RAW + (1 << 31)) >> 32;
    Ok(Fixed(rad as i32))
}

/// Arc tangent, result in `(-π/2, π/2)`.
pub fn atan(x: Fixed) -> Fixed {
    // The second argument (ONE) guarantees the vector is never (0, 0).
    atan2(x, Fixed::ONE).unwrap_or(Fixed::ZERO)
}

/// Arc tangent normalized to the interval `[-1, 1]`.
pub fn atan_norm(x: Fixed) -> Fixed {
    let raw = i64::from(atan(x).to_raw()) * 41_722 / (1 << FRAC_BITS);
    Fixed::from_raw(raw as i32)
}

/// `sqrt(1 - x²)` for `|x| ≤ 1` (Q16.16).
fn sqrt_one_minus_sq(x: Fixed) -> Fixed {
    let sq = x.0 as i64 * x.0 as i64; // Q32
    let rem = (1i64 << 32) - sq; // ≥ 0 since |x| ≤ 1
    Fixed(isqrt_u64(rem as u64) as i32)
}

/// Arc sine, `x ∈ [-1, 1]`, result in `[-π/2, π/2]`.
pub fn asin(x: Fixed) -> Result<Fixed, TrigError> {
    if x.abs() > Fixed::ONE {
        return Err(TrigError::OutOfDomain);
    }
    atan2(x, sqrt_one_minus_sq(x))
}

/// Arc cosine, `x ∈ [-1, 1]`, result in `[0, π]`.
pub fn acos(x: Fixed) -> Result<Fixed, TrigError> {
    if x.abs() > Fixed::ONE {
        return Err(TrigError::OutOfDomain);
    }
    atan2(sqrt_one_minus_sq(x), x)
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;

    const EPS: f32 = 5e-4;

    fn f(x: f32) -> Fixed {
        Fixed::from_f32(x)
    }

    #[test]
    fn sin_cos_sweep() {
        let mut x = -20.0f32;
        while x < 20.0 {
            let (s, c) = sin_cos(f(x));
            assert!((s.to_f32() - libm_sin(x)).abs() < EPS, "sin({x})");
            assert!((c.to_f32() - libm_cos(x)).abs() < EPS, "cos({x})");
            x += 0.013;
        }
    }

    fn libm_sin(x: f32) -> f32 {
        (x as f64).sin() as f32
    }
    fn libm_cos(x: f32) -> f32 {
        (x as f64).cos() as f32
    }

    #[test]
    fn special_values() {
        assert_eq!(sin(Fixed::ZERO), Fixed::ZERO);
        assert_eq!(cos(Fixed::ZERO), Fixed::ONE);
        assert!((sin(consts::FRAC_PI_2).to_f32() - 1.0).abs() < EPS);
    }

    #[test]
    fn tan_pole() {
        assert!((tan(consts::FRAC_PI_4).unwrap().to_f32() - 1.0).abs() < 2e-3);
        assert_eq!(
            tan(Fixed::from_raw(consts::FRAC_PI_2.to_raw() + 1)),
            Err(TrigError::Overflow)
        );
        assert_eq!(tan(consts::FRAC_PI_2), Err(TrigError::DivisionByZero));
    }

    #[test]
    fn atan2_all_quadrants() {
        let mut a = -3.1f32;
        while a < 3.1 {
            let (y, x) = (3.0 * libm_sin(a), 3.0 * libm_cos(a));
            let r = atan2(f(y), f(x)).unwrap().to_f32();
            assert!((r - a).abs() < 1e-3, "atan2 angle {a} -> {r}");
            a += 0.017;
        }
        assert_eq!(atan2(Fixed::ZERO, Fixed::ZERO), Err(TrigError::ZeroVector));
    }

    #[test]
    fn inverse_functions() {
        assert!((asin(f(0.5)).unwrap().to_f32() - core::f32::consts::FRAC_PI_6).abs() < 1e-3);
        assert!((acos(f(0.5)).unwrap().to_f32() - core::f32::consts::FRAC_PI_3).abs() < 1e-3);
        assert!((atan_norm(Fixed::ONE).to_f32() - 0.5).abs() < 1e-3);
        assert!((asin(Fixed::ONE).unwrap().to_f32() - core::f32::consts::FRAC_PI_2).abs() < 1e-3);
        assert!((acos(Fixed::NEG_ONE).unwrap().to_f32() - core::f32::consts::PI).abs() < 1e-3);
        assert_eq!(asin(f(1.5)), Err(TrigError::OutOfDomain));
        assert_eq!(acos(f(-1.5)), Err(TrigError::OutOfDomain));
    }

    #[test]
    fn sqrt_q15_delegates_to_embedded_sqrt() {
        assert_eq!(sqrt_q15(8192), embedded_sqrt::sqrt(8192));
        assert!((sqrt_q15(8192) - 16384).abs() < 100);
        assert!((sqrt_q15(32767) - 32767).abs() < 150);
        assert_eq!(sqrt_q15(0), 0);
        assert_eq!(sqrt_q15(-1), 0);
    }
}
