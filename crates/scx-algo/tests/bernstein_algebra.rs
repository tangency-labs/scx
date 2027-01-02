// Written for solidcorex. Apache-2.0.
//! The tensor algebra the convexity certificate of an order-2 setback fill reads (PF911; the
//! pin's `blend_setback/certify.rs`): products, 3 x 3 and 4 x 4 determinants of polynomials,
//! and the nonnegativity test by halving.
//!
//! The pin's `products_from_the_table_are_the_per_coefficient_products_bit_for_bit` is
//! [`products_are_the_per_coefficient_products_bit_for_bit`]: a product whose factors are
//! scaled by their binomials once is the per-coefficient product, bit for bit.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_algo::bernstein::{Bernstein2, Nonneg, RootLimits, bernstein_roots, binomial};

/// A fixed-seed generator of coefficients in [-1, 1), with exact zeros (both signs)
/// sprinkled in (the pin test's own).
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let x = ((self.0 >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0;
        match self.0 % 11 {
            0 => 0.0,
            1 => -0.0,
            _ => x,
        }
    }

    fn poly(&mut self, p: usize, q: usize) -> Bernstein2 {
        let c = (0..(p + 1) * (q + 1)).map(|_| self.next()).collect();
        Bernstein2::new_wide(p, q, c).unwrap()
    }
}

/// The product with every coefficient scaled by its binomials at each use, in the
/// convolution's order.
fn reference_mul(a: &Bernstein2, b: &Bernstein2) -> Bernstein2 {
    let ((ap, aq), (bp, bq)) = (a.degrees(), b.degrees());
    let (p, q) = (ap + bp, aq + bq);
    let mut out = vec![0.0; (p + 1) * (q + 1)];
    for i in 0..=ap {
        for j in 0..=aq {
            let x = a.coefficients()[i * (aq + 1) + j] * binomial(ap, i) * binomial(aq, j);
            for k in 0..=bp {
                for l in 0..=bq {
                    let y = b.coefficients()[k * (bq + 1) + l] * binomial(bp, k) * binomial(bq, l);
                    out[(i + k) * (q + 1) + j + l] += x * y;
                }
            }
        }
    }
    for i in 0..=p {
        for j in 0..=q {
            out[i * (q + 1) + j] /= binomial(p, i) * binomial(q, j);
        }
    }
    Bernstein2::new_wide(p, q, out).unwrap()
}

fn same_bits(a: &Bernstein2, b: &Bernstein2) {
    assert_eq!(a.degrees(), b.degrees());
    for (x, y) in a.coefficients().iter().zip(b.coefficients()) {
        assert_eq!(x.to_bits(), y.to_bits(), "{x} vs {y}");
    }
}

#[test]
fn products_are_the_per_coefficient_products_bit_for_bit() {
    let mut rng = Lcg(1557);
    for (p, q, r, s) in [
        (0, 0, 0, 0),
        (0, 3, 2, 0),
        (1, 1, 9, 9),
        (3, 9, 12, 27),
        (9, 9, 9, 9),
        (2, 5, 0, 7),
        (33, 35, 35, 33),
        (3, 3, 3, 3),
        (1, 1, 2, 1),
        (2, 4, 3, 2),
        (4, 3, 1, 4),
        (2, 0, 4, 0),
        (0, 4, 0, 2),
        (0, 0, 8, 0),
        (0, 8, 0, 0),
    ] {
        let (a, b) = (rng.poly(p, q), rng.poly(r, s));
        same_bits(&a.mul(&b).unwrap(), &reference_mul(&a, &b));
    }
}

/// A square (a form times itself, as a distance bound squares each coordinate) is the
/// per-coefficient product too, whatever the row length of the factor (row SD157: the
/// products sums take a factors rows of two to five coefficients at fixed length).
#[test]
fn squares_are_the_per_coefficient_products_bit_for_bit() {
    let mut rng = Lcg(2026);
    for (p, q) in [
        (0, 0),
        (3, 3),
        (1, 2),
        (2, 3),
        (4, 4),
        (5, 1),
        (3, 6),
        (7, 7),
        (4, 0),
        (0, 4),
    ] {
        let a = rng.poly(p, q);
        same_bits(&a.mul(&a).unwrap(), &reference_mul(&a, &a));
    }
}

/// A sum (`add_scaled`) is each coefficient `p + x q` of its terms raised to the larger
/// degrees, bit for bit, whether both terms are already in them (read as they are, row
/// SD157) or one is raised first.
#[test]
fn sums_are_the_raised_terms_summed_bit_for_bit() {
    let mut rng = Lcg(157);
    for ((p, q), (r, s)) in [
        ((3, 3), (3, 3)),
        ((6, 6), (6, 6)),
        ((2, 5), (4, 1)),
        ((0, 0), (3, 2)),
    ] {
        let (a, b) = (rng.poly(p, q), rng.poly(r, s));
        let x = rng.next();
        let (du, dv) = (p.max(r), q.max(s));
        let (ra, rb) = (
            a.elevate_wide(du, dv).unwrap(),
            b.elevate_wide(du, dv).unwrap(),
        );
        let c = ra
            .coefficients()
            .iter()
            .zip(rb.coefficients())
            .map(|(u, v)| u + x * v);
        let want = Bernstein2::new_wide(du, dv, c.collect()).unwrap();
        same_bits(&a.add_scaled(&b, x).unwrap(), &want);
    }
}

/// A bounded sum taking its first term (`plus_scaled`) is the sum by reference
/// (`add_scaled`), coefficients and error bit for bit, in equal degrees (written in place,
/// row SD157) or not.
#[test]
fn bounded_sums_taking_a_term_are_the_sums_by_reference_bit_for_bit() {
    use scx_algo::bernstein::Bounded;
    let mut rng = Lcg(0x5d157);
    for ((p, q), (r, s)) in [
        ((3, 3), (3, 3)),
        ((6, 6), (6, 6)),
        ((2, 5), (4, 1)),
        ((0, 0), (3, 2)),
    ] {
        let a = Bounded {
            f: rng.poly(p, q),
            err: rng.next().abs() * 1e-15,
        };
        let b = Bounded {
            f: rng.poly(r, s),
            err: rng.next().abs() * 1e-15,
        };
        let x = rng.next();
        let want = a.add_scaled(&b, x).unwrap();
        let got = a.clone().plus_scaled(&b, x).unwrap();
        same_bits(&got.f, &want.f);
        assert_eq!(got.err.to_bits(), want.err.to_bits());
    }
}

/// A 3 x 3 determinant at a point is the determinant of the values there.
/// Wide products (the setback fill's normal-field certificate) are the same arithmetic past
/// the common guard: refused by `mul`, the per-coefficient product by `mul_wide`, bit for bit,
/// up to `MAX_WIDE_DEGREE` and refused past it.
#[test]
fn wide_products_are_the_same_products_past_the_guard() {
    use scx_algo::bernstein::{MAX_DEGREE, MAX_WIDE_DEGREE};
    let mut rng = Lcg(2343);
    let (a, b) = (rng.poly(100, 7), rng.poly(99, 6));
    assert!(a.mul(&b).is_err(), "past the common guard");
    same_bits(&a.mul_wide(&b).unwrap(), &reference_mul(&a, &b));
    // up to the representation's bound in u, and an elevation there
    let (c, d) = (rng.poly(256, 1), rng.poly(256, 1));
    let cd = c.mul_wide(&d).unwrap();
    assert_eq!(cd.degrees(), (MAX_WIDE_DEGREE, 2));
    same_bits(&cd, &reference_mul(&c, &d));
    assert!(
        cd.mul_wide(&Bernstein2::new(1, 0, vec![1.0, 1.0]).unwrap())
            .is_err()
    );
    assert!(rng.poly(3, 3).elevate_wide(MAX_WIDE_DEGREE, 3).is_ok());
    assert!(rng.poly(3, 3).elevate_wide(MAX_WIDE_DEGREE + 1, 3).is_err());
    // the plain forms keep the pin's guard, and a sum takes its terms' degrees
    assert!(rng.poly(3, 3).elevate(MAX_DEGREE + 1, 3).is_err());
    // a degree far above the bound is refused, and nothing is counted or allocated for it
    assert!(rng.poly(0, 0).elevate(usize::MAX, 0).is_err());
    assert!(rng.poly(3, 3).elevate_wide(1 << 30, 1 << 20).is_err());
    assert!(Bernstein2::new(MAX_DEGREE + 1, 0, vec![0.0; MAX_DEGREE + 2]).is_err());
    assert_eq!(
        cd.add(&rng.poly(3, 3)).unwrap().degrees(),
        (MAX_WIDE_DEGREE, 3)
    );
    // the guard still holds for the common product
    let (e, f) = (rng.poly(MAX_DEGREE, 0), rng.poly(1, 0));
    assert!(e.mul(&f).is_err());
    assert!(e.mul_wide(&f).is_ok());
}

#[test]
fn det3_is_the_determinant_of_the_values() {
    let mut rng = Lcg(7);
    let m: Vec<Bernstein2> = (0..9).map(|k| rng.poly(k % 3 + 1, 2)).collect();
    let r = |i: usize| [&m[3 * i], &m[3 * i + 1], &m[3 * i + 2]];
    let d = Bernstein2::det3([r(0), r(1), r(2)]).unwrap();
    assert_eq!(d.degrees(), (6, 6));
    for (u, v) in [(0.0, 0.0), (0.3, 0.7), (1.0, 0.25), (0.5, 1.0)] {
        let x = |i: usize| m[i].eval(u, v);
        let want = x(0) * (x(4) * x(8) - x(5) * x(7)) - x(1) * (x(3) * x(8) - x(5) * x(6))
            + x(2) * (x(3) * x(7) - x(4) * x(6));
        let got = d.eval(u, v);
        assert!(
            (got - want).abs() <= 1e-12 * (1.0 + want.abs()),
            "{got} vs {want}"
        );
    }
}

/// A 4 x 4 determinant along its last row, from the minors of the first three, is the
/// determinant of the values; constants in the last row (the certificate's `(e, 0)`) too.
#[test]
fn det4_along_its_last_row_is_the_determinant_of_the_values() {
    let mut rng = Lcg(31);
    let row = |rng: &mut Lcg, p: usize| -> [Bernstein2; 4] {
        [
            rng.poly(p, 2),
            rng.poly(p, 2),
            rng.poly(p, 2),
            rng.poly(p, 2),
        ]
    };
    let rows = [row(&mut rng, 2), row(&mut rng, 1), row(&mut rng, 2)];
    let minors = Bernstein2::det4_minors([&rows[0], &rows[1], &rows[2]]).unwrap();
    let last = row(&mut rng, 0);
    let constants = [0.6, -0.8, 0.0, 0.0].map(Bernstein2::constant);
    for last in [&last, &constants] {
        let d = Bernstein2::det4_along([&last[0], &last[1], &last[2], &last[3]], &minors).unwrap();
        for (u, v) in [(0.0, 1.0), (0.4, 0.6), (0.9, 0.1)] {
            let mut a = [[0.0; 4]; 4];
            for (r, row) in rows.iter().chain(core::iter::once(last)).enumerate() {
                for (c, x) in row.iter().enumerate() {
                    a[r][c] = x.eval(u, v);
                }
            }
            let want = det4(a);
            let got = d.eval(u, v);
            assert!(
                (got - want).abs() <= 1e-12 * (1.0 + want.abs()),
                "{got} vs {want}"
            );
        }
    }
}

fn det4(a: [[f64; 4]; 4]) -> f64 {
    let det3 = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    (0..4)
        .map(|c| {
            let mut m = [[0.0; 3]; 3];
            for (r, row) in m.iter_mut().enumerate() {
                let kept = (0..4).filter(|&k| k != c);
                for (slot, k) in row.iter_mut().zip(kept) {
                    *slot = a[r][k];
                }
            }
            let sign = if (3 + c) % 2 == 0 { 1.0 } else { -1.0 };
            sign * a[3][c] * det3(m)
        })
        .sum()
}

/// Proved where every coefficient is at least `-eps`; refuted by a negative value at a
/// corner of a piece; undecided where halving to the depth leaves a negative interior
/// coefficient only.
#[test]
fn nonneg_proves_refutes_and_stops_at_its_depth() {
    // (u - 1/2)^2 + (v - 1/2)^2 - eps: negative only near the middle
    let square = |t: f64| Bernstein2::new(2, 0, vec![t * t, t * (t - 1.0), (1.0 - t) * (1.0 - t)]);
    let x = square(0.5).unwrap();
    let y = Bernstein2::new(0, 2, vec![0.25, -0.25, 0.25]).unwrap();
    let f = x.add(&y).unwrap();
    assert_eq!(f.nonneg(0.0, 0), Nonneg::Undecided);
    assert_eq!(
        f.nonneg(0.0, 6),
        Nonneg::Proved,
        "the minimum, 0, is at the middle"
    );
    let lower = f.add(&Bernstein2::constant(-1e-3)).unwrap();
    assert_eq!(
        lower.nonneg(0.0, 6),
        Nonneg::Refuted,
        "below zero at the middle"
    );
    assert_eq!(lower.nonneg(2e-3, 6), Nonneg::Proved, "within eps");
    let tiny = f.add(&Bernstein2::constant(-1e-12)).unwrap();
    assert_eq!(
        tiny.nonneg(0.0, 2),
        Nonneg::Refuted,
        "the middle is a corner after one halving"
    );
    let corner = Bernstein2::new(1, 1, vec![-1.0, 1.0, 1.0, 1.0]).unwrap();
    assert_eq!(corner.nonneg(0.0, 6), Nonneg::Refuted);
    let interior = Bernstein2::new(2, 2, vec![1.0, 1.0, 1.0, 1.0, -0.5, 1.0, 1.0, 1.0, 1.0]);
    let interior = interior.unwrap();
    assert_eq!(interior.nonneg(0.0, 0), Nonneg::Undecided);
    assert_eq!(interior.nonneg(0.0, 3), Nonneg::Proved);
}

/// A coefficient, a slack or an error bound that is not finite proves nothing and refutes
/// nothing, wherever it stands among the coefficients.
#[test]
fn nonneg_of_what_is_not_finite_is_undecided() {
    use scx_algo::bernstein::Bounded;

    let ones = Bernstein2::new(2, 2, vec![1.0; 9]).unwrap();
    assert_eq!(ones.nonneg(0.0, 3), Nonneg::Proved);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for at in 0..9 {
            let mut c = ones.coefficients().to_vec();
            c[at] = bad;
            let f = Bernstein2::new(2, 2, c).unwrap();
            assert_eq!(f.nonneg(0.0, 3), Nonneg::Undecided, "{bad} at {at}");
            let f = Bounded::exact(f);
            assert_eq!(f.nonneg(0.0, 3), Nonneg::Undecided, "{bad} at {at}");
        }
        assert_eq!(ones.nonneg(bad, 3), Nonneg::Undecided, "a slack of {bad}");
        let f = Bounded::exact(ones.clone());
        assert_eq!(f.nonneg(bad, 3), Nonneg::Undecided, "a slack of {bad}");
        let f = Bounded { err: bad, ..f };
        assert_eq!(f.nonneg(0.0, 3), Nonneg::Undecided, "an error of {bad}");
    }
}

/// `x^2 - 2 x^2` for an `x` of 1e200 inside the square and 0 at its corners: negative, and only
/// its middle coefficient, `inf - inf`, would say so.
#[test]
fn an_overflow_inside_is_not_proved_nonnegative() {
    use scx_algo::bernstein::Bounded;

    let x = Bounded::exact(Bernstein2::new(2, 0, vec![0.0, 1e200, 0.0]).unwrap());
    let square = x.mul(&x).unwrap();
    let f = square.sub(&square.scale(2.0)).unwrap();
    assert!(f.f.coefficients()[2].is_nan());
    assert_eq!(f.f.nonneg(0.0, 3), Nonneg::Undecided);
    assert_eq!(f.nonneg(0.0, 3), Nonneg::Undecided);
}

// The pole forms (PF971, the pin's `offset/construction/bernstein.rs` transpose, flip,
// `1 - v` and its quotient), judged against the values they must take.

const GRID: [f64; 4] = [0.0, 0.25, 0.6, 1.0];

#[test]
fn transpose_and_flip_are_the_swapped_and_reversed_parameter() {
    let mut g = Lcg(7);
    let p = g.poly(3, 2);
    let (t, f) = (p.transpose_uv(), p.flip_v());
    assert_eq!(t.degrees(), (2, 3));
    assert_eq!(f.degrees(), (3, 2));
    for &u in &GRID {
        for &v in &GRID {
            assert!((t.eval(v, u) - p.eval(u, v)).abs() < 1e-14);
            assert!((f.eval(u, 1.0 - v) - p.eval(u, v)).abs() < 1e-14);
        }
    }
    same_bits(&f.flip_v(), &p);
    same_bits(&t.transpose_uv(), &p);
}

#[test]
fn one_minus_v_is_one_minus_v() {
    let p = Bernstein2::one_minus_v();
    for &u in &GRID {
        for &v in &GRID {
            assert!((p.eval(u, v) - (1.0 - v)).abs() < 1e-15);
        }
    }
}

#[test]
fn div_v1_undoes_the_product_with_one_minus_v() {
    let mut g = Lcg(11);
    let q = g.poly(2, 3);
    let p = q.mul(&Bernstein2::one_minus_v()).unwrap();
    let back = p.div_v1().unwrap();
    assert_eq!(back.degrees(), q.degrees());
    for &u in &GRID {
        for &v in &GRID {
            assert!((back.eval(u, v) - q.eval(u, v)).abs() < 1e-13);
        }
    }
}

#[test]
fn div_v1_refuses_what_does_not_vanish_on_v_one() {
    assert!(Bernstein2::constant(1.0).div_v1().is_none());
    assert!(
        Bernstein2::new(0, 1, vec![0.0, 1.0])
            .unwrap()
            .div_v1()
            .is_none()
    );
    assert!(
        Bernstein2::new(0, 1, vec![2.0, 0.0])
            .unwrap()
            .div_v1()
            .is_some()
    );
}

/// Whether a difference of two points is zero to rounding.
fn near(d: scx_num::vector3d::Vec3) -> bool {
    d.dot(d) < 1e-24
}

#[test]
fn bounded_and_vector_forms_carry_the_same_maps() {
    use scx_algo::bernstein::{Bounded, Poly3};
    let mut g = Lcg(3);
    let q = Poly3::new(g.poly(1, 2), g.poly(1, 2), g.poly(1, 2));
    let one_minus_v = Bernstein2::one_minus_v();
    let p = q.map(|c| c.mul(&one_minus_v).unwrap());
    let back = p.div_v1().unwrap();
    assert!(near(back.eval(0.3, 0.7) - q.eval(0.3, 0.7)));
    assert!(near(p.flip_v().eval(0.3, 0.2) - p.eval(0.3, 0.8)));
    assert!(near(p.transpose_uv().eval(0.8, 0.3) - p.eval(0.3, 0.8)));
    let sum = p.add(&q).unwrap().eval(0.5, 0.5);
    assert!(near(sum - (p.eval(0.5, 0.5) + q.eval(0.5, 0.5))));
    assert!(near(p.scale(-2.0).eval(0.5, 0.5) - p.eval(0.5, 0.5) * -2.0));
    // a bounded polynomial: the same coefficients, the error only grows by the quotient
    let b = Bounded {
        f: q.x.mul(&one_minus_v).unwrap(),
        err: 1e-16,
    };
    let d = b.div_v1().unwrap();
    assert!(d.err >= b.err && d.err < 1e-13);
    assert_eq!(b.flip_v().err, b.err);
    assert_eq!(b.transpose_uv().err, b.err);
}

/// A product's coefficient read alone (`mul_coefficient`, SD48) has the bits of the whole
/// product's, at every place and for factors of every pair of degrees; past the product's
/// degrees it is refused.
#[test]
fn a_products_coefficient_alone_has_the_whole_products_bits() {
    let mut g = Lcg(0x5d48);
    for (p, q, r, s) in [
        (0, 0, 3, 2),
        (1, 1, 1, 1),
        (3, 3, 3, 3),
        (2, 5, 4, 1),
        (9, 6, 3, 3),
        (0, 4, 7, 0),
    ] {
        let (a, b) = (g.poly(p, q), g.poly(r, s));
        let whole = a.mul(&b).unwrap();
        let (du, dv) = whole.degrees();
        for i in 0..=du {
            for j in 0..=dv {
                let x = a.mul_coefficient(&b, i, j).unwrap();
                let y = whole.coefficients()[i * (dv + 1) + j];
                assert_eq!(
                    x.to_bits(),
                    y.to_bits(),
                    "({p}, {q}) x ({r}, {s}) at ({i}, {j})"
                );
            }
        }
        assert!(a.mul_coefficient(&b, du + 1, 0).is_err());
        assert!(a.mul_coefficient(&b, 0, dv + 1).is_err());
    }
}

/// One direction's de Casteljau split with every level built anew, the left half the levels'
/// first coefficients, the right half their last ones from the deepest level out.
fn reference_split(c: &[f64], t: f64) -> (Vec<f64>, Vec<f64>) {
    let (mut left, mut right) = (Vec::new(), Vec::new());
    let mut level = c.to_vec();
    while let (Some(&first), Some(&last)) = (level.first(), level.last()) {
        left.push(first);
        right.push(last);
        level = level
            .windows(2)
            .map(|w| (1.0 - t) * w[0] + t * w[1])
            .collect();
    }
    right.reverse();
    (left, right)
}

/// The in-place splits (SD237's error forms quarter every piece) give the halves of the
/// levels built anew, bit for bit, along `v` row by row and along `u` column by column.
#[test]
fn splits_are_the_levels_built_anew_bit_for_bit() {
    let mut g = Lcg(23);
    for (p, q) in [(0, 0), (1, 3), (3, 3), (5, 2), (34, 34), (7, 20)] {
        let f = g.poly(p, q);
        for t in [0.5, 0.25, 0.8] {
            let (mut l, mut r) = (Vec::new(), Vec::new());
            for row in f.coefficients().chunks(q + 1) {
                let (a, b) = reference_split(row, t);
                l.extend(a);
                r.extend(b);
            }
            let (a, b) = f.split_v(t);
            same_bits(&a, &Bernstein2::new_wide(p, q, l).unwrap());
            same_bits(&b, &Bernstein2::new_wide(p, q, r).unwrap());
            let (mut l, mut r) = (vec![0.0; (p + 1) * (q + 1)], vec![0.0; (p + 1) * (q + 1)]);
            for j in 0..=q {
                let col: Vec<f64> = (0..=p).map(|i| f.coefficients()[i * (q + 1) + j]).collect();
                let (a, b) = reference_split(&col, t);
                for i in 0..=p {
                    l[i * (q + 1) + j] = a[i];
                    r[i * (q + 1) + j] = b[i];
                }
            }
            let (a, b) = f.split_u(t);
            same_bits(&a, &Bernstein2::new_wide(p, q, l).unwrap());
            same_bits(&b, &Bernstein2::new_wide(p, q, r).unwrap());
        }
    }
}

/// The one-parameter polynomials used for a traced span have degree zero in v.
/// Their halves agree with the two quarters, including signed zeros and carried error.
#[test]
fn the_two_halves_of_a_univariate_form_match_its_quarters() {
    use scx_algo::bernstein::{Bounded, Half};
    let mut g = Lcg(197);
    for p in [0, 1, 2, 3, 4, 6, 8, 34] {
        for err in [0.0, 1e-12] {
            let x = Bounded {
                f: g.poly(p, 0),
                err,
            };
            for (got, side) in x.halves_u().iter().zip([Half::Lower, Half::Upper]) {
                let want = x.quarter(side, Half::Lower);
                same_bits(&got.f, &want.f);
                assert_eq!(got.err.to_bits(), want.err.to_bits());
            }
        }
    }
}

/// Split each column along u. The added rounding allowance
/// depends only on the levels along u and the largest input coefficient.
#[test]
fn the_halves_carry_all_columns_with_the_same_rounding_as_one() {
    use scx_algo::bernstein::{Bounded, Half};
    let mut g = Lcg(118);
    for (p, q) in [(0, 3), (3, 5), (8, 2)] {
        let f = g.poly(p, q);
        let x = Bounded { f, err: 1e-10 };
        let (lo, hi) = x.f.split_u(0.5);
        let [a, b] = x.halves_u();
        same_bits(&a.f, &lo);
        same_bits(&b.f, &hi);
        let one = Bernstein2::new(p, 0, vec![x.f.max_abs_coefficient(); p + 1]).unwrap();
        let same_scale = Bounded { f: one, err: x.err };
        let want = same_scale.quarter(Half::Lower, Half::Lower).err;
        assert_eq!(a.err.to_bits(), want.to_bits());
        assert_eq!(b.err.to_bits(), want.to_bits());
    }
}

/// Pin #33577 (`a_bernstein_root_on_a_split_point_is_given_once`, issue 33570): a root on a
/// point a piece is split at came back from each piece ending there; (s - 1/2)(s - 3/4) gave
/// 0.5 three times and 0.75 twice. Each root is given once, in rising order, and so are roots
/// on the ends of the range. The coefficients are exact in binary, so are the roots.
#[test]
fn a_bernstein_root_on_a_split_point_is_given_once() {
    let find = |c: &[f64]| {
        let r = bernstein_roots(c, 0.0, 1.0, RootLimits::DEFAULT);
        (r.isolated, r.places)
    };
    // s^2 - (5/4) s + 3/8: 3/8, 3/8 - 5/8, 3/8 - 5/4 + 1
    assert_eq!(find(&[0.375, -0.25, 0.125]), (true, vec![0.5, 0.75]));
    // s (s - 1/2)(s - 1), roots on both ends and on the first split: 0, 1/6, -1/6, 0
    assert_eq!(
        find(&[0.0, 1.0 / 6.0, -1.0 / 6.0, 0.0]),
        (true, vec![0.0, 0.5, 1.0])
    );
    // (s - 1/4)(s - 3/4): neither root on the first split
    assert_eq!(
        find(&[0.1875, 0.1875 - 0.5, 0.1875]),
        (true, vec![0.25, 0.75])
    );
    // the double root at 1/2: once
    assert_eq!(find(&[0.25, -0.25, 0.25]).1, vec![0.5]);
}

#[test]
fn partials_of_a_bernstein_patch_are_the_closed_form_partials() {
    // f(u, v) = u v^2 + u^2 + v^3 at degrees (2, 3): each monomial's Bernstein coefficients
    // are the product of its two factors' (degree 2 in u: 1 = [1, 1, 1], u = [0, 1/2, 1],
    // u^2 = [0, 0, 1]; degree 3 in v: 1 = [1, 1, 1, 1], v^2 = [0, 0, 1/3, 1], v^3 = [0, 0, 0, 1]).
    // Its partials are f_u = v^2 + 2u and f_v = 2uv + 3v^2 (row PF6106 rewrote how they are
    // built; their degrees drop by one on their own parameter).
    let (u1, u2, one_u) = ([0.0, 0.5, 1.0], [0.0, 0.0, 1.0], [1.0; 3]);
    let (v2, v3, one_v) = ([0.0, 0.0, 1.0 / 3.0, 1.0], [0.0, 0.0, 0.0, 1.0], [1.0; 4]);
    let mut c = Vec::new();
    for i in 0..3 {
        for j in 0..4 {
            c.push(u1[i] * v2[j] + u2[i] * one_v[j] + one_u[i] * v3[j]);
        }
    }
    let f = Bernstein2::new(2, 3, c).unwrap();
    let (fu, fv) = (f.deriv_u(), f.deriv_v());
    assert_eq!(fu.coefficients().len(), 2 * 4);
    assert_eq!(fv.coefficients().len(), 3 * 3);
    for (u, v) in [(0.0, 0.0), (0.25, 0.75), (0.5, 0.5), (1.0, 0.3), (0.9, 1.0)] {
        assert!((fu.eval(u, v) - (v * v + 2.0 * u)).abs() < 1e-14);
        assert!((fv.eval(u, v) - (2.0 * u * v + 3.0 * v * v)).abs() < 1e-14);
    }
}

/// A simple root keeps its own last digits however near 0 it is: `t^2 - r^2` on `[0, 1]`, whose
/// control polygon crosses 0 half way.
#[test]
fn a_bernstein_root_near_the_start_is_found_to_its_own_digits() {
    for r in [1e-3_f64, 1e-10, 1e-16, 1e-20, 1e-30, 1e-60, 1e-120] {
        let c = [-r * r, -r * r, 1.0 - r * r];
        let found = bernstein_roots(&c, 0.0, 1.0, RootLimits::DEFAULT);
        assert!(found.isolated && found.places.len() == 1, "{found:?}");
        let off = (found.places[0] - r).abs() / r;
        assert!(off < 1e-14, "{r:e}: {:e}, off by {off:e}", found.places[0]);
    }
}
