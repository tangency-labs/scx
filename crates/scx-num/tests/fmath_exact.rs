// Written for solidcorex. Apache-2.0.
//! `scx-fmath`'s functions that return a value in several doubles, against exact sums
//! ([`Expansion`]). The tests are here because the sums are `scx-num`'s, a layer above `scx-fmath`.

#![allow(missing_docs, clippy::pedantic, clippy::indexing_slicing)]

use scx_fmath::eft::{two_sum, two_sum_error};
use scx_fmath::fmath;
use scx_num::expansion::Expansion;

/// `2^k`.
fn pow2(k: i32) -> f64 {
    fmath::powi(2.0, k)
}

#[test]
fn two_sum_error_matches_two_sum_and_is_exact() {
    let pairs = [
        (1.0, pow2(-53)),
        (1.0, -pow2(-53)),
        (pow2(-53), 1.0),
        (1.0e16, 0.5),
        (1.0e16, -0.25),
        (0.1, 0.2),
        (-1.0 / 3.0, 1.0e-12),
        (f64::MIN_POSITIVE, f64::from_bits(1)),
        (0.0, 0.0),
    ];
    for (a, b) in pairs {
        let s = a + b;
        let e = two_sum_error(a, b, s);
        let (ts, te) = two_sum(a, b);
        assert_eq!((s, e), (ts, te), "pair ({a:e}, {b:e})");
        let diff = Expansion::of(a)
            .add(&Expansion::of(b))
            .sub(&Expansion::of(s).add(&Expansion::of(e)));
        assert_eq!(diff.sign(), 0, "exactness for ({a:e}, {b:e})");
    }
}

/// The three doubles of `sin 1.6`, from its series in exact fractions; and for any `x` the first of
/// each is the correctly rounded value and the two squares' sum is one.
#[test]
fn a_sine_and_cosine_in_three_doubles() {
    let (sin, _) = fmath::sin_cos_terms(1.6);
    let want = [
        0x3fef_fc81_c7e0_42c5_u64,
        0x3c8d_e6ae_be84_9990,
        0xb902_8bed_0151_a7ea,
    ];
    assert_eq!(sin.map(f64::to_bits), want);
    assert_eq!(fmath::sin_cos_terms(0.0), ([0.0; 3], [1.0, 0.0, 0.0]));
    let of = |v: [f64; 3]| {
        v.iter()
            .fold(Expansion::of(0.0), |s, &x| s.add(&Expansion::of(x)))
    };
    for x in [1e-9, -0.3, 0.785, 1.6, -2.5, 4.0, 6.3, 1e3, -1e10] {
        let (sin, cos) = fmath::sin_cos_terms(x);
        assert_eq!((sin[0], cos[0]), fmath::sin_cos(x), "{x}");
        let (s, c) = (of(sin), of(cos));
        let off = s.mul(&s).add(&c.mul(&c)).sub(&Expansion::of(1.0));
        assert!(
            off.enclosure().mag() <= fmath::powi(2.0, -149),
            "{x}: {off:?}"
        );
    }
}
