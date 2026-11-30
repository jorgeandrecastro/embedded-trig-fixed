# embedded-trig-fixed

[![Crates.io](https://img.shields.io/crates/v/embedded-trig-fixed.svg)](https://crates.io/crates/embedded-trig-fixed)
[![Docs.rs](https://docs.rs/embedded-trig-fixed/badge.svg)](https://docs.rs/embedded-trig-fixed)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/License-MIT%20or%20Apache--2.0-blue.svg)](#license)
![no_std](https://img.shields.io/badge/no__std-yes-green.svg)

> Q16.16 fixed-point trigonometry and square root for `no_std` embedded systems, for targets without an FPU.

Pure Rust, `#![no_std]`, `#![forbid(unsafe_code)]`, integer arithmetic only. Its only dependency is [`embedded-sqrt`](https://crates.io/crates/embedded-sqrt) `0.3.0`.
Built for FPU-less MCUs (Cortex-M0/M0+ such as the RP2040, AVR, RISC-V without the F extension…).
Fixed-point sibling of [`embedded-trig-f32`](https://crates.io/crates/embedded-trig-f32).

## Features

- Deterministic and fast: no floating-point operations in the computations.
- `sin` / `cos`: 257-entry quarter-wave table (~1 KB) + linear interpolation, error < 2·10⁻⁵.
- `atan` / `atan2` / `asin` / `acos`: vectoring-mode CORDIC, 24 iterations, error ≈ 10⁻⁵.
- `atan_norm`: normalized arc tangent in `[-1, 1]`.
- `sqrt_q15`: Q15 square root provided by [`embedded-sqrt`](https://crates.io/crates/embedded-sqrt) 0.3.0 (Newton-Raphson).
- Fallible functions return `Result<Fixed, TrigError>`: domain errors, division by zero, and overflow are reported explicitly.
- `sin_bam` / `cos_bam` work on a binary angle (2³² = one full turn): the fastest path, no angle reduction.

## Installation

```toml
[dependencies]
embedded-trig-fixed = "0.2"
```

## Q16.16 format

A `Fixed` wraps an `i32`: `real_value = raw / 65536.0` (range ≈ ±32768, resolution ≈ 1.5·10⁻⁵).

| raw (`i32`) | Real value |
|-------------|------------|
| `0`         | 0.0        |
| `32768`     | 0.5        |
| `65536`     | 1.0        |
| `205887`    | ≈ π        |

`+`, `-`, `*` and unary `-` **saturate** instead of overflowing. Also available: `checked_div`,
`from_int`, `to_int`, `from_f32`, `to_f32`, `from_raw`, `to_raw`, `abs`.

## Functions

| Function             | Description                              | Returns                    |
|----------------------|------------------------------------------|----------------------------|
| `sin(x)`, `cos(x)`   | Sine / cosine (radians)                  | `Fixed`                    |
| `sin_cos(x)`         | Both, with one angle reduction           | `(Fixed, Fixed)`           |
| `tan(x)`             | Tangent; division by zero or overflow    | `Result<Fixed, TrigError>` |
| `atan(x)`            | Arc tangent, in (−π/2, π/2)              | `Fixed`                    |
| `atan_norm(x)`       | Arc tangent normalized to [−1, 1]        | `Fixed`                    |
| `atan2(y, x)`        | Two-argument arc tangent, in (−π, π]     | `Result<Fixed, TrigError>` |
| `asin(x)`, `acos(x)` | Arc sine / cosine, x ∈ [−1, 1]           | `Result<Fixed, TrigError>` |
| `sqrt_q15(a)`        | Q15 square root (calls `embedded-sqrt`)  | `i32`                      |
| `sin_bam`, `cos_bam` | Sine / cosine of a `u32` BAM angle       | `Fixed`                    |

## Usage

```rust
use embedded_trig_fixed::{atan2, atan_norm, sin_cos, sqrt_q15, consts::FRAC_PI_4, Fixed};

let (s, c) = sin_cos(FRAC_PI_4);                                     // ≈ 0.7071 each
let angle = atan2(Fixed::from_int(1), Fixed::from_int(1)).unwrap();  // ≈ π/4
let normalized = atan_norm(Fixed::ONE);                              // ≈ 0.5

// Q15 square root, delegated to `embedded-sqrt`
assert!((sqrt_q15(8192) - 16384).abs() < 100);  // sqrt(0.25) = 0.5
assert_eq!(sqrt_q15(-1), 0);                    // zero or negative input → 0
```

## Square root

`sqrt_q15` simply calls [`embedded_sqrt::sqrt`](https://docs.rs/embedded-sqrt) (Q15 Newton-Raphson, 6 iterations,
error < 150 ULP), declared as a regular dependency (`embedded-sqrt = "0.3.0"`).
Internally, `asin` and `acos` use a small exact integer square root for `sqrt(1 - x²)`, because Q15 precision
is not enough close to ±1.

## Compatibility

| Target                                            | Status |
|---------------------------------------------------|--------|
| `thumbv6m-none-eabi` (RP2040, Cortex-M0+)         | ✅ |
| `thumbv8m.main-none-eabihf` (RP2350, Cortex-M33)  | ✅ |
| `thumbv7em-none-eabihf` (STM32, Cortex-M4F)       | ✅ |
| any `no_std` target                               | ✅ |

## Regenerating the tables

`src/table.rs` contains `round(sin(k·π/2/256)·2³⁰)` for k = 0..=256 and
`round(atan(2⁻ⁱ)/(2π)·2³²)` for i = 0..24 (computed with Python's `math` module).

## License

Licensed under either of:

- MIT license ([LICENSE-MIT](LICENSE-MIT) or http://opensource.org/licenses/MIT)
- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE) or http://www.apache.org/licenses/LICENSE-2.0)

at your option.

## About

Developed by Jorge Andre Castro.
