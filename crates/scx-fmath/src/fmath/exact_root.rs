// Written for solidcorex, from Rattle. Apache-2.0.
// Copyright 2026 Anthropic PBC
// SPDX-License-Identifier: Apache-2.0
//! The nearest root by an exact search: the phase of `cbrt` and `hypot` that always decides.
//!
//! From Rattle (<https://github.com/anthropics/rattle>, commit `3237c149`), the files `roots`
//! and `marks` of `rattle/library/core/src/num/elementary/nearest/`. Changed for solidcorex:
//! the root is not an enum, the contracts are left out, and Rattle's intrinsics are Rust's own
//! functions. The functions keep Rattle's names, expressions and order of operations. They have
//! a proof: research note 70, section 4.5, says where it is.
//!
//! A mark is twice the bits of a size, a float from 0 up. So an odd mark is the tie between a
//! float and the next one. The powers of marks are compared exactly, in a few products.

/// The bits of infinity.
const INFINITE: u64 = 0x7ff0_0000_0000_0000;

/// The bits of the float nearest to the diagonal of a longer and a shorter mark, both of finite
/// sizes. A poor guess only costs time.
pub(super) fn diagonal(long: u64, short: u64, guess: u64) -> u64 {
    let mut bits = guess.min(INFINITE);
    while bits < INFINITE && rounds_above(long, short, bits) {
        bits += 1;
    }
    while bits > 0 && !rounds_above(long, short, bits - 1) {
        bits -= 1;
    }
    bits
}

/// The bits of the float nearest to the cube root of a mark of a finite size above 0. A poor
/// guess only costs time.
#[cfg_attr(target_arch = "wasm32", inline)] // On x86-64 the copy is slower than the call.
pub(super) fn cube(mark: u64, guess: u64) -> u64 {
    let mut bits = guess.min(INFINITE);
    while bits < INFINITE && exceeds_cube(mark, bits) {
        bits += 1;
    }
    while bits > 0 && !exceeds_cube(mark, bits - 1) {
        bits -= 1;
    }
    bits
}

/// Whether the mark is above the cube of the tie after this float. That cube has too many
/// digits to equal it.
#[cfg_attr(target_feature = "avx2", inline(never))] // It keeps the loops above out of vector code.
fn exceeds_cube(mark: u64, bits: u64) -> bool {
    let (size, up) = digits_and_twos(mark);
    let (tie, down) = digits_and_twos(bits * 2 + 1);
    if up + 2150 < 3 * down + 104 {
        return false;
    }
    high_cube(tie) >> (up + 2150 - (3 * down + 104)).min(63) < size
}

/// `x^3 / 2^104`, rounded down.
fn high_cube(x: u64) -> u64 {
    let square = product(x, x);
    let high = product((square >> 64) as u64, x);
    let low = product((square % 0x1_0000_0000_0000_0000) as u64, x);
    ((high + (low >> 64)) >> 40) as u64
}

/// Whether the diagonal rounds to a float above this one. A tie goes to the even one.
#[cfg_attr(target_feature = "avx2", inline(never))] // As `exceeds_cube`.
fn rounds_above(long: u64, short: u64, bits: u64) -> bool {
    exceeds_square(long, short, bits * 2 + 1, bits % 2)
}

/// The mark is at `digits * 2^(twos - 1075)`.
fn digits_and_twos(mark: u64) -> (u64, u64) {
    let field = mark / 0x20_0000_0000_0000;
    let twos = if field > 0 { field - 1 } else { 0 };
    (mark - twos * 0x20_0000_0000_0000, twos)
}

/// Whether the sum of the squares is above the mark's square. With a slack of 1, it may be
/// equal too.
fn exceeds_square(long: u64, short: u64, mark: u64, slack: u64) -> bool {
    let (x, x_twos) = digits_and_twos(long);
    let (y, y_twos) = digits_and_twos(short);
    let (tie, twos) = digits_and_twos(mark);
    if twos < x_twos || twos > x_twos + 1 {
        return twos < x_twos;
    }
    // Both sides are over the square of the longer one's unit.
    let rest = halved(product(y, y) + u128::from(slack), 2 * (x_twos - y_twos));
    let tie = if twos > x_twos { tie * 2 } else { tie };
    product(tie, tie) < product(x, x) + rest
}

fn product(x: u64, y: u64) -> u128 {
    u128::from(x) * u128::from(y)
}

/// `x / 2^times`, rounded up.
fn halved(x: u128, times: u64) -> u128 {
    if x == 0 {
        return 0;
    }
    ((x - 1) >> times.min(127)) + 1
}
