// Written for solidcorex. Apache-2.0.
//! [`Grad`]'s derivative rules against their closed forms (research 79 §6, SK1), including
//! the magnitudes where the pin's dual cut its derivatives to zero.
#![allow(clippy::pedantic, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_base::Rng;
use scx_num::fmath;
use scx_num::ring::Ring;
use scx_num::trig::Elem;
use scx_num::vector3d::Point3;
use scx_sketch::{Grad, Scalar, SeedOutOfRange};

type G2 = Grad<2>;

/// Within `ulps` units in the last place of `expected` (relative), or exactly equal.
fn near(actual: f64, expected: f64, ulps: f64) -> bool {
    actual == expected || (actual - expected).abs() <= ulps * f64::EPSILON * expected.abs()
}

fn xy(x: f64, y: f64) -> (G2, G2) {
    (G2::var::<0>(x), G2::var::<1>(y))
}

#[test]
fn seeding_marks_one_variable_and_refuses_past_the_width() {
    let g = Grad::<3>::var::<1>(2.5);
    assert_eq!((g.v, g.d), (2.5, [0.0, 1.0, 0.0]));
    assert_eq!(
        Grad::<3>::seed(2.5, 2),
        Ok(Grad {
            v: 2.5,
            d: [0.0, 0.0, 1.0]
        })
    );
    assert_eq!(
        Grad::<3>::seed(2.5, 3),
        Err(SeedOutOfRange { index: 3, width: 3 })
    );
    assert_eq!(
        Grad::<3>::seed_point(Point3::new(1.0, 2.0, 3.0), 1),
        Err(SeedOutOfRange { index: 3, width: 3 })
    );
    let p = Grad::<6>::seed_point(Point3::new(1.0, 2.0, 3.0), 3).unwrap();
    assert_eq!((p.x.d, p.z.v), ([0.0, 0.0, 0.0, 1.0, 0.0, 0.0], 3.0));
    assert_eq!(Grad::<2>::lift(4.0), Grad::constant(4.0));
}

#[test]
fn values_are_the_f64_operations_bit_for_bit() {
    let mut rng = Rng::new(0x5c1);
    for _ in 0..1000 {
        let (x, y) = (
            rng.next_signed_unit() * 100.0,
            rng.next_signed_unit() * 1e-3 + 2.0,
        );
        let (gx, gy) = xy(x, y);
        assert_eq!((gx + gy).v, x + y);
        assert_eq!((gx - gy).v, x - y);
        assert_eq!((gx * gy).v, x * y);
        assert_eq!((gx / gy).v, x / y);
        assert_eq!((-gx).v, -x);
        assert_eq!(gy.sqrt().v, y.sqrt());
        assert_eq!(gx.sin_cos().0.v, fmath::sin_cos(x).0);
        assert_eq!(G2::atan2(gx, gy).v, fmath::atan2(x, y));
        assert_eq!(G2::hypot3(gx, gy, gx).v, f64::hypot3(x, y, x));
    }
}

#[test]
fn derivative_rules_match_their_closed_forms_at_random_points() {
    let mut rng = Rng::new(0x5c2);
    for _ in 0..2000 {
        let x = rng.next_signed_unit() * 50.0;
        let y = rng.next_f64() * 40.0 + 0.5;
        let (gx, gy) = xy(x, y);
        // Products and sums are exact rules: the derivative is the closed form's own value.
        assert_eq!((gx * gy).d, [y, x]);
        assert_eq!((gx + gy * gy).d, [1.0, y + y]);
        let q = gx / gy;
        assert!(
            near(q.d[0], 1.0 / y, 2.0) && near(q.d[1], -x / (y * y), 4.0),
            "{q:?}"
        );
        let s = gy.sqrt();
        assert!(near(s.d[1], 0.5 / y.sqrt(), 2.0) && s.d[0] == 0.0, "{s:?}");
        let (sn, cs) = gx.sin_cos();
        let (fs, fc) = fmath::sin_cos(x);
        assert_eq!((sn.d, cs.d), ([fc, 0.0], [-fs, 0.0]));
        let (sh, ch) = (gx * G2::lift(0.1)).sinh_cosh();
        let (fsh, fch) = fmath::sinh_cosh(x * 0.1);
        assert!(near(sh.d[0], 0.1 * fch, 2.0) && near(ch.d[0], 0.1 * fsh, 2.0));
        let a = G2::atan2(gy, gx);
        let r2 = x * x + y * y;
        assert!(
            near(a.d[1], x / r2, 8.0) && near(a.d[0], -y / r2, 8.0),
            "{a:?} at {x} {y}"
        );
        let h = G2::hypot3(gx, gy, gx);
        let l = (x * x + y * y + x * x).sqrt();
        assert!(
            near(h.d[0], 2.0 * x / l, 8.0) && near(h.d[1], y / l, 8.0),
            "{h:?}"
        );
    }
}

#[test]
fn chained_rules_match_the_closed_form_of_a_composite() {
    // f(x, y) = atan2(sin(x) y, sqrt(x^2 + y)) and its partials by hand.
    let mut rng = Rng::new(0x5c3);
    for _ in 0..1000 {
        let x = rng.next_signed_unit() * 3.0;
        let y = rng.next_f64() * 5.0 + 0.1;
        let (gx, gy) = xy(x, y);
        let f = G2::atan2(gx.sin_cos().0 * gy, (gx * gx + gy).sqrt());
        let (s, c) = fmath::sin_cos(x);
        let (u, w) = (s * y, (x * x + y).sqrt());
        let (du, dw) = ([c * y, s], [x / w, 0.5 / w]);
        let r2 = u * u + w * w;
        for k in 0..2 {
            let e = (w * du[k] - u * dw[k]) / r2;
            let scale = (w * du[k]).abs() + (u * dw[k]).abs();
            assert!(
                (f.d[k] - e).abs() <= 32.0 * f64::EPSILON * scale / r2,
                "{k}: {} {e}",
                f.d[k]
            );
        }
    }
}

#[test]
fn no_cut_off_at_tiny_or_huge_magnitudes() {
    // atan2 at a radius of 5e-200: its squares underflow, the pin's dual floored them at
    // 1e-300 and gave a derivative of zero. The closed form is x / r^2 = 1.2e199.
    let (gx, gy) = xy(3e-200, 4e-200);
    let a = G2::atan2(gy, gx);
    assert!(near(a.d[1], 3.0 / 25.0 * 1e200, 8.0), "{a:?}");
    assert!(near(a.d[0], -4.0 / 25.0 * 1e200, 8.0), "{a:?}");
    let (gx, gy) = xy(3e200, 4e200);
    let a = G2::atan2(gy, gx);
    assert!(near(a.d[1], 3.0 / 25.0 * 1e-200, 8.0), "{a:?}");
    // The root's derivative at 1e-300 is 0.5 / 1e-150, not a floor.
    let s = G2::var::<0>(1e-300).sqrt();
    assert!(near(s.d[0], 0.5e150, 4.0), "{s:?}");
    // The length at 1e-200 and at 1e200: the value scaled exactly, the gradient a unit vector.
    let tiny = f64::from_bits(1 << (1074 - 1030)); // 2^-1030, subnormal
    for m in [
        f64::from_bits((1023 - 700) << 52),
        f64::from_bits((1023 + 700) << 52),
        tiny,
    ] {
        let h = G2::hypot3(
            G2::var::<0>(3.0 * m),
            G2::var::<1>(4.0 * m),
            G2::constant(0.0),
        );
        assert!(
            near(h.v, 5.0 * m, 4.0) && near(h.d[0], 0.6, 4.0) && near(h.d[1], 0.8, 4.0),
            "{m}: {h:?}"
        );
    }
    // The quotient's derivative where b^2 underflows: -a / b^2 = -1e300.
    let q = G2::var::<0>(1.0) / G2::var::<1>(1e-150);
    assert!(
        near(q.d[1], -1e300, 4.0) && near(q.d[0], 1e150, 2.0),
        "{q:?}"
    );
}

#[test]
fn undefined_derivatives_are_nan_and_unrepresentable() {
    let zero = G2::var::<0>(0.0);
    let s = zero.sqrt();
    assert_eq!(s.v, 0.0);
    assert!(s.d.iter().all(|d| d.is_nan()) && !s.representable());
    let a = G2::atan2(zero, G2::var::<1>(0.0));
    assert!(a.d.iter().all(|d| d.is_nan()) && !a.representable());
    let h = G2::hypot3(zero, zero, zero);
    assert_eq!(h.v, 0.0);
    assert!(!h.representable());
    // Defined points stay representable; a value past the doubles does not.
    assert!(G2::var::<0>(2.0).sqrt().representable());
    assert!(!(G2::var::<0>(1.0) / G2::constant(0.0)).representable());
}
