// Written for solidcorex. Apache-2.0.
//! Error-free transformations: a sum or product of two doubles as the rounded result and
//! its exact rounding error, `a ∘ b = s + e` exactly.
//!
//! This is the one module where `f64::mul_add` is allowed (`docs/01-architecture.md`
//! §8.3, `docs/07-conventions.md` §7 rule 4): Rust's `mul_add` is a single correctly
//! rounded fused multiply-add on every target (a library `fma` where the hardware has
//! none), so [`two_prod`] gives the same bits everywhere. Rust never fuses `a * b + c` on
//! its own, so plain arithmetic elsewhere is unfused.
//!
//! Depends on nothing else in the crate.
//!
//! Each result is exact when no intermediate overflows and, for [`two_prod`], when the
//! error term does not underflow (`|a * b| > 2^-969` is enough).

/// Knuth's two-sum: `(s, e)` with `s = fl(a + b)` and `a + b = s + e` exactly, for finite
/// `a` and `b` whose sum does not overflow and, when `|a| < |b|`, whose `s - a` does not
/// either. That can overflow, and `e` is then a NaN, where `|b|` is near `f64::MAX` and
/// `a` of the other sign: `TestFloat`'s `f64_mulAdd` operands hold 316 such pairs, every
/// one with `|b| = f64::MAX` and `|a|` in `[2^1021, 2^1022]`. With `|a| >= |b|`, `s - a`
/// is exact and never overflows.
#[inline]
#[must_use]
pub fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    (s, two_sum_error(a, b, s))
}

/// The exact rounding error `(a + b) - s` of `s = fl(a + b)` (Knuth's two-sum), for a sum
/// `s` that the caller has already formed. Valid under the same overflow conditions as
/// [`two_sum`].
#[inline]
#[must_use]
pub fn two_sum_error(a: f64, b: f64, s: f64) -> f64 {
    let bb = s - a;
    (a - (s - bb)) + (b - bb)
}

/// Dekker's fast two-sum: as [`two_sum`] with three operations instead of six, valid when
/// `a` is zero or the exponent of `a` is at least that of `b` (`|a| >= |b|` is enough).
#[inline]
#[must_use]
pub fn fast_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let e = b - (s - a);
    (s, e)
}

/// Two-product: `(p, e)` with `p = fl(a * b)` and `a * b = p + e` exactly.
///
/// `e` is one `mul_add` where that is a fused multiply-add instruction: with the `fma`
/// target feature, on aarch64, and on x86-64, where the `fma` Rust calls picks the
/// instruction at run time when the processor has it (one indirect call; Dekker's product
/// is shorter in throughput but longer in latency, and the Horner loops that use `two_prod`
/// are latency bound). Elsewhere (wasm32), where `mul_add` is a software `fma` (about 15 ns
/// against 2), it is Dekker's product of Veltkamp halves (`two_prod_split`) whenever that
/// is exact, and the `mul_add` otherwise. The checked implementation gives the pair of the fused
/// instruction, so the bits do not depend on the path (research note 70, section 4.0). The
/// identity `a * b = p + e` is exact under the module's range assumptions, not for every double.
/// An exactly zero residual is `+0`.
#[inline]
#[must_use]
pub fn two_prod(a: f64, b: f64) -> (f64, f64) {
    #[cfg(any(
        target_feature = "fma",
        target_arch = "aarch64",
        target_arch = "x86_64"
    ))]
    {
        two_prod_fma(a, b)
    }
    #[cfg(not(any(
        target_feature = "fma",
        target_arch = "aarch64",
        target_arch = "x86_64"
    )))]
    {
        if split_is_exact(a, b) {
            two_prod_split(a, b)
        } else {
            two_prod_fma(a, b)
        }
    }
}

/// `h - c * w` as `(x, err)`, the exact value within `err` of `x`: what a stored homogeneous
/// coordinate `h = w P` is about the point `c` (its numerator `w (P - c)`, for weight `w`), and,
/// for `c` its own control point, how far the two stand apart.
///
/// The product and the difference are each held in two numbers, so nothing is lost where they
/// cancel: `h` is a double of its own, not the product `c * w`, and far from the origin the
/// rounding between them is past any tolerance. Forming `(P - c) w` from the control point
/// instead drops it.
///
/// Where `|c w|` is at least `2^-968`, or `c` or `w` is 0, `err` is 0 where `x` is exact, and
/// else at most about an ulp of `x`. Below `2^-968` the lower part of the product can be lost,
/// and `err` is larger by [`f64::MIN_POSITIVE`] (`2^-1022`): it is then not 0 where `x` is
/// exact, and it can be more than an ulp of `x`, or more than `x`. `err` is infinite where the
/// product or the difference overflows.
#[inline]
#[must_use]
pub fn less_product(h: f64, c: f64, w: f64) -> (f64, f64) {
    let (p, below) = two_prod(c, w);
    let (d, e) = two_sum(h, -p);
    // what each of the two additions drops, exactly; the product's lower part is exact unless
    // the product is near the bottom of the range
    let (rest, e1) = two_sum(e, -below);
    let (x, e2) = two_sum(d, rest);
    let mut err = if e1 == 0.0 && e2 == 0.0 {
        0.0
    } else {
        (e1.abs() + e2.abs()).next_up()
    };
    if c != 0.0 && w != 0.0 && p.abs() < SMALLEST_PRODUCT {
        err += f64::MIN_POSITIVE;
    }
    (x, if x.is_finite() { err } else { f64::INFINITY })
}

/// The least product whose lower part [`two_prod`] holds exactly: `2^-968`.
const SMALLEST_PRODUCT: f64 = f64::from_bits((1023 - 968) << 52);

/// `a * b + c` rounded once (round to nearest, ties to even): IEEE 754's fused
/// multiply-add, the same bits on every target (a hardware instruction or a library
/// `fma`). Checked bit for bit against Berkeley `TestFloat`'s `f64_mulAdd` vectors
/// (`tests/testfloat_muladd.rs`). A NaN result is a quiet NaN, its payload and sign
/// unspecified.
#[inline]
#[must_use]
#[expect(
    clippy::disallowed_methods,
    reason = "eft is the one home of mul_add (01 §8.3)"
)]
pub fn fma(a: f64, b: f64, c: f64) -> f64 {
    a.mul_add(b, c)
}

/// [`two_prod`] by one fused multiply-add.
#[inline]
#[must_use]
#[expect(
    clippy::disallowed_methods,
    reason = "eft is the one home of mul_add (01 §8.3)"
)]
fn two_prod_fma(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let e = a.mul_add(b, -p);
    (p, e)
}

/// Whether [`two_prod_split`] is exact for `a` and `b`, from their exponent fields `ea`
/// and `eb` (biased by 1023): both normal and below `2^996` (`1 <= e <= 2018`: the
/// split's `(2^27 + 1) x` does not overflow), and `ea + eb` in `[1078, 3065]`, so
/// `|a b| >= 2^-968` (every partial product is a multiple of `ulp(a) ulp(b) >= 2^-1074`,
/// so none rounds) and `|a b| < 2^1021` (none overflows). Zero, subnormal, huge, infinite
/// and NaN operands are not, and go to the `mul_add`.
#[inline]
#[must_use]
#[cfg_attr(
    any(
        target_feature = "fma",
        target_arch = "aarch64",
        target_arch = "x86_64"
    ),
    allow(dead_code)
)]
const fn split_is_exact(a: f64, b: f64) -> bool {
    let ea = (a.to_bits() >> 52) & 0x7ff;
    let eb = (b.to_bits() >> 52) & 0x7ff;
    ea.wrapping_sub(1) < 2018 && eb.wrapping_sub(1) < 2018 && (ea + eb).wrapping_sub(1078) <= 1987
}

/// Veltkamp's split: `(h, l)` with `a = h + l` exactly, each half of at most 26 bits.
#[inline]
fn split(a: f64) -> (f64, f64) {
    let c = 134_217_729.0 * a; // 2^27 + 1
    let h = c - (c - a);
    (h, a - h)
}

/// Dekker's two-product (Ogita, Rump and Oishi's `TwoProduct`): exact where
/// [`split_is_exact`] holds; a zero error is `+0`, as the `mul_add` gives. A proof covers this
/// (research note 70, section 4.0). The error is also exact in the range of [`two_prod_err`],
/// which is a little larger at the top and permits a zero.
#[inline]
#[must_use]
#[cfg_attr(
    any(
        target_feature = "fma",
        target_arch = "aarch64",
        target_arch = "x86_64"
    ),
    allow(dead_code)
)]
fn two_prod_split(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    let e = al * bl - (((p - ah * bh) - al * bh) - ah * bl);
    // `-0 + 0 = +0`; a nonzero `e` is unchanged
    (p, e + 0.0)
}

/// `a * b - p` for `p = fl(a * b)`: the error of [`two_prod`] without its test of the range. It
/// is one `mul_add` on the targets where [`two_prod`] takes it, else [`two_prod_split`].
///
/// The two forms give the same bits, and the error is exact, in this range:
///
/// - each factor is a zero, or a normal number below `2^996` in size;
/// - the product is 0, or its size is from `2^-966` to `3 2^1020`.
///
/// Below that range, for `|a| <= 2^-900` and `|b| <= 1`, the error can be inexact. But it is at
/// most `2^-800` in size, and `p` plus the error is within `2^-800` of the product.
///
/// The callers are the fast paths of `fmath`. A proof covers the two cases, and that each result
/// that a caller uses is in one of them (research note 70, section 4.0). Only `exp2` needs the
/// second case, for a tiny argument.
#[inline]
#[must_use]
pub(crate) fn two_prod_err(a: f64, b: f64, p: f64) -> f64 {
    #[cfg(any(
        target_feature = "fma",
        target_arch = "aarch64",
        target_arch = "x86_64"
    ))]
    {
        fma(a, b, -p)
    }
    #[cfg(not(any(
        target_feature = "fma",
        target_arch = "aarch64",
        target_arch = "x86_64"
    )))]
    {
        let _ = p; // `two_prod_split` makes the same product again
        two_prod_split(a, b).1
    }
}

/// Whether `q` is `w p` exactly. The residual of a product is itself exact only clear of
/// underflow, so a smaller product that is not zero by a zero factor is not shown to be. For a
/// `w` or a `p` not finite it is `false`.
#[must_use]
pub fn exact_product(w: f64, p: f64, q: f64) -> bool {
    if w == 0.0 || p == 0.0 {
        return q == 0.0 && w.is_finite() && p.is_finite();
    }
    if w == 1.0 {
        return q == p && p.is_finite();
    }
    let (product, rest) = two_prod(w, p);
    product == q && rest == 0.0 && product.abs() > 1e-250 && product.is_finite()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `2^k` for a normal power of two.
    fn p2(k: i32) -> f64 {
        f64::from_bits(((1023 + k) as u64) << 52)
    }

    /// The three-row strip of weights 1, 3, 5 at `X = 2^38 + 2^-14`, and the square of weights 3
    /// at `B = 2^36 + 2^-16` (rows `PF7028`, `PF6984`): the stored products stand off the exact
    /// ones by `2^-14`, `-2^-14` and `2^-16`, exactly. From the control point about itself it is 0.
    #[test]
    fn a_stored_numerator_is_read_about_a_far_point_exactly() {
        let x = p2(38) + p2(-14);
        assert_eq!(less_product(x * 3.0, x, 3.0), (p2(-14), 0.0));
        assert_eq!(less_product(x * 5.0, x, 5.0), (-p2(-14), 0.0));
        let b = p2(36) + p2(-16);
        assert_eq!(less_product(b * 3.0, b, 3.0), (p2(-16), 0.0));
        // about another point: `(X + 2^-14 / 3 - 2^38) 3`
        assert_eq!(less_product(x * 3.0, p2(38), 3.0), (p2(-12), 0.0));
        // moved with it: nothing of the difference is lost
        assert_eq!(less_product(7.0, 2.0, 3.0), (1.0, 0.0));
    }

    /// Where the value itself rounds, the bound holds it: `1 - (1 + 2^-52)^2` is
    /// `-2^-51 - 2^-104`; and past either end of the range nothing is claimed.
    #[test]
    fn a_stored_numerator_that_rounds_carries_its_bound() {
        let c = 1.0 + f64::EPSILON;
        let (x, err) = less_product(1.0, c, c);
        assert_eq!(x, -p2(-51));
        assert!((p2(-104)..p2(-100)).contains(&err), "{err}");
        let (_, err) = less_product(1.0, 1e300, 1e300);
        assert!(!err.is_finite());
        let (x, err) = less_product(0.0, 1e-200, 1e-200);
        assert!(x == 0.0 && err >= 1e-308);
    }

    /// Near the bottom of the range the bound is at least `2^-1022`, though `x` is exact and
    /// smaller than that bound.
    #[test]
    fn a_stored_numerator_near_the_bottom_of_the_range_has_a_bound_that_is_not_zero() {
        // `0 - 2^-1030`, exactly
        let (x, err) = less_product(0.0, p2(-515), p2(-515));
        assert_eq!(x, -p2(-515) * p2(-515));
        assert_eq!(err, f64::MIN_POSITIVE);
        assert!(err > x.abs());
    }

    /// A weight that is not finite has no exact product with zero.
    #[test]
    fn a_product_by_a_weight_not_finite_is_not_exact() {
        for w in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            for p in [0.0, -0.0, 1.0] {
                assert!(!exact_product(w, p, 0.0), "{w} {p}");
                assert!(!exact_product(w, p, w * p), "{w} {p}");
            }
        }
        assert!(exact_product(3.0, 0.0, 0.0) && exact_product(1.0, 0.1, 0.1));
        assert!(exact_product(3.0, 0.5, 1.5) && !exact_product(3.0, 0.1, 3.0 * 0.1));
    }

    /// A zero factor of either sign on either side makes an exact product of 0, and of nothing
    /// else, also where the other factor is at an end of the range.
    #[test]
    fn a_zero_factor_on_either_side_makes_an_exact_zero() {
        let others = [0.0, 0.1, 1.0, 5.0, f64::MAX, f64::MIN_POSITIVE, 5e-324];
        for zero in [0.0, -0.0] {
            for x in others.into_iter().flat_map(|x| [x, -x]) {
                for (w, p) in [(zero, x), (x, zero)] {
                    assert!(exact_product(w, p, 0.0), "{w} {p}");
                    assert!(exact_product(w, p, -0.0), "{w} {p}");
                    for q in [5e-324, 1.0, f64::INFINITY, f64::NAN] {
                        assert!(!exact_product(w, p, q), "{w} {p} {q}");
                    }
                }
            }
        }
    }

    /// A point that is not finite has no exact product, by a weight of 1 or 0 no more than by
    /// another.
    #[test]
    fn a_product_by_a_point_not_finite_is_not_exact() {
        for p in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            for w in [0.0, -0.0, 1.0, -1.0, 2.0, 0.5] {
                for q in [0.0, p, w * p] {
                    assert!(!exact_product(w, p, q), "{w} {p} {q}");
                }
            }
        }
    }

    /// Exact rational check through integers: every value here is a small dyadic.
    fn exact_sum(a: f64, b: f64, s: f64, e: f64) -> bool {
        // Scale to integers: all test values are multiples of 2^-80 below 2^60.
        let k = p2(80);
        let to = |x: f64| (x * k) as i128;
        to(a) + to(b) == to(s) + to(e)
    }

    #[test]
    fn two_sum_is_exact() {
        let cases = [
            (1.0, p2(-60)),
            (p2(-60), 1.0),
            (1.0 + p2(-52), -1.0),
            (3.0, p2(-53)),
            (-7.5, p2(-55) * 3.0),
        ];
        for (a, b) in cases {
            let (s, e) = two_sum(a, b);
            assert_eq!(s, a + b);
            assert!(exact_sum(a, b, s, e), "{a} {b}");
            if a.abs() >= b.abs() {
                assert_eq!(fast_two_sum(a, b), (s, e));
            }
        }
        assert_eq!(fast_two_sum(0.0, p2(-70)), (p2(-70), 0.0));
    }

    /// The split path against the `mul_add` bit for bit, where the split is taken, and
    /// that it is taken across the range (so the fast path is the common one).
    fn same_bits(a: f64, b: f64) {
        let f = two_prod_fma(a, b);
        assert_eq!(two_prod(a, b).0.to_bits(), f.0.to_bits(), "{a:e} {b:e}");
        assert_eq!(two_prod(a, b).1.to_bits(), f.1.to_bits(), "{a:e} {b:e}");
        if split_is_exact(a, b) {
            let s = two_prod_split(a, b);
            assert_eq!(
                (s.0.to_bits(), s.1.to_bits()),
                (f.0.to_bits(), f.1.to_bits()),
                "{a:e} {b:e}: {s:?} against {f:?}"
            );
            assert_eq!(two_prod_err(a, b, f.0).to_bits(), f.1.to_bits());
        }
    }

    #[test]
    fn split_path_matches_the_fma() {
        let mut r = scx_base::hash::Rng::new(0x5EED_D3C3);
        let mut taken = 0;
        for i in 0..200_000 {
            // random bits: every exponent, sign and mantissa, NaN and infinity included
            let (a, b) = if i % 4 == 0 {
                (f64::from_bits(r.next_u64()), f64::from_bits(r.next_u64()))
            } else if i % 4 == 1 {
                // full mantissas at the ends of the split's range: products near `2^-968`
                // and `2^1021`, factors near `2^995` and near the smallest normal
                let ea = [-1022, -990, -500, 26, 500, 990, 995][(r.next_u64() % 7) as usize];
                let eb = if r.next_u64().is_multiple_of(2) {
                    -968 - ea
                } else {
                    1021 - ea
                };
                let eb = (eb + (r.next_u64() % 9) as i32 - 4).clamp(-1022, 1023);
                (
                    (1.0 + r.next_f64()) * p2(ea),
                    -(1.0 + r.next_f64()) * p2(eb),
                )
            } else {
                // ordinary sizes, where the split is taken
                let e = |r: &mut scx_base::hash::Rng| (r.next_u64() % 120) as i32 - 60;
                let (ea, eb) = (e(&mut r), e(&mut r));
                (r.next_signed_unit() * p2(ea), r.next_signed_unit() * p2(eb))
            };
            same_bits(a, b);
            taken += usize::from(split_is_exact(a, b));
        }
        assert!(taken > 90_000, "the split was taken {taken} times");
    }

    #[test]
    fn split_path_edges() {
        let ones = [
            1.0,
            1.0 + p2(-52),
            2.0 - p2(-52),
            1.5,
            1.0 + p2(-26),
            1.0 + p2(-27),
        ];
        let mut ks = vec![
            -1074, -1073, -1060, -1023, -1022, -1021, -1000, -970, -969, -968,
        ];
        ks.extend([-967, -600, -500, -27, -26, 0, 26, 27, 500, 600]);
        ks.extend([968, 969, 994, 995, 996, 997, 1000, 1021, 1022, 1023]);
        let at = |m: f64, k: i32| {
            // `m 2^k`, through two steps so the subnormal and top ends are reachable
            m * p2(k / 2) * p2(k - k / 2)
        };
        let mut xs = Vec::new();
        for &k in &ks {
            for &m in &ones {
                let x = at(m, k);
                xs.extend([x, -x, x.next_up(), x.next_down()]);
            }
        }
        xs.extend([
            0.0,
            -0.0,
            f64::MAX,
            f64::MIN_POSITIVE,
            5e-324,
            f64::INFINITY,
        ]);
        xs.extend([f64::NEG_INFINITY, f64::NAN, 0.1, 1.0 / 3.0, 134_217_729.0]);
        for &a in &xs {
            for &b in &xs {
                same_bits(a, b);
            }
        }
    }

    /// The error of the split against that of the `mul_add`, bit for bit, in the range of
    /// [`two_prod_err`]. That function is the `mul_add` on x86-64, so this calls the split itself.
    fn same_error(a: f64, b: f64) {
        let (p, e) = two_prod_fma(a, b);
        let split = two_prod_split(a, b).1;
        assert_eq!(
            split.to_bits(),
            e.to_bits(),
            "{a:e} {b:e}: {split:e}, {e:e}"
        );
        assert_eq!(two_prod_err(a, b, p).to_bits(), e.to_bits(), "{a:e} {b:e}");
    }

    #[test]
    fn the_error_of_the_split_is_exact_to_the_ends_of_its_range() {
        let (least, most) = (p2(-966), 3.0 * p2(1020));
        let below = p2(996).next_down();
        let mut r = scx_base::hash::Rng::new(0x5EED_0996);
        let (mut low, mut high) = (0, 0);
        for i in 0..100_000 {
            // products near an end, with factors to the smallest normal and to `2^996`
            let ea = [-1022, -1000, -500, 0, 25, 500, 995][(r.next_u64() % 7) as usize];
            let sum = if i % 2 == 0 { -966 } else { 1019 } + (r.next_u64() % 2) as i32;
            let eb = (sum - ea).clamp(-1022, 995);
            let a = (1.0 + r.next_f64()) * p2(ea);
            let b = -(1.0 + r.next_f64()) * p2(eb);
            let size = (a * b).abs();
            if a < p2(996) && -b < p2(996) && least < size && size < most {
                same_error(a, b);
                same_error(b, a);
                low += usize::from(size < p2(-963));
                high += usize::from(size > p2(1019));
            }
        }
        assert!(low > 20_000 && high > 20_000, "{low} and {high} products");
        // the ends themselves
        for (a, b) in [
            (f64::MIN_POSITIVE, p2(56)),
            (f64::MIN_POSITIVE.next_up(), p2(56).next_up()),
            (p2(995), 3.0 * p2(25)),
            (below, 3.0 * p2(24)),
            (below, f64::MIN_POSITIVE),
        ] {
            same_error(a, b);
            same_error(-b, a);
        }
        // zeros of both signs: the error is `+0`
        for zero in [0.0, -0.0] {
            for x in [0.0, 1.5, 0.1, f64::MIN_POSITIVE, below] {
                for (a, b) in [(zero, x), (zero, -x), (x, zero), (-x, zero)] {
                    same_error(a, b);
                    assert_eq!(two_prod_split(a, b).1.to_bits(), 0, "{a:e} {b:e}");
                }
            }
        }
    }

    /// Below the range, the error of the split is not always exact, but it is small.
    #[test]
    fn the_error_of_the_split_stays_small_for_a_small_factor() {
        let mut r = scx_base::hash::Rng::new(0x5EED_0900);
        for _ in 0..100_000 {
            // each size from 0 to `2^-900`, subnormal numbers too, and from 0 to 1
            let a = f64::from_bits(r.next_u64() % (p2(-900).to_bits() + 1));
            let b = f64::from_bits(r.next_u64() % (1.0_f64.to_bits() + 1));
            for (a, b) in [(a, b), (-a, b), (a, 1.0), (a, -0.7)] {
                let (p, e) = two_prod_split(a, b);
                assert!(p.abs() <= p2(-900) && e.abs() <= p2(-800), "{a:e} {b:e}");
            }
        }
    }

    #[test]
    fn two_prod_is_exact() {
        // (1 + 2^-30)^2 = 1 + 2^-29 + 2^-60: the last term is the error.
        let a = 1.0 + p2(-30);
        let (p, e) = two_prod(a, a);
        assert_eq!(p, 1.0 + p2(-29));
        assert_eq!(e, p2(-60));
        // (2^27 + 1)(2^27 - 1) = 2^54 - 1: rounds to 2^54, error -1.
        let (p, e) = two_prod(p2(27) + 1.0, p2(27) - 1.0);
        assert_eq!((p, e), (p2(54), -1.0));
        let (p, e) = two_prod(0.1, 0.1);
        assert_eq!(p, 0.1 * 0.1);
        assert!(e != 0.0 && e.abs() <= p * p2(-53));
    }
}
