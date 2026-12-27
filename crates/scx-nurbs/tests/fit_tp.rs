// Written for solidcorex. Apache-2.0.
//! Truth tests for the fitting layer (research 81, TP-nurbs-a; 02 §8.5). Every expected value
//! is a closed form, an invariant or a certificate; none is read from the pin or from an
//! earlier run of scx:
//!
//! - a directed least-squares fit reads a direction as its unit (any finite length, to the bit
//!   for a power of two), leaves the first point and reaches the last exactly, leaves along its
//!   directions, and has a residual orthogonal to every free column of the basis (the normal
//!   equations, held here as a certificate of the minimum), and with no direction is the plain
//!   fit;
//! - a fit of scalars is a coordinate of the fit of vectors;
//! - hostile degrees, counts, directions and data are refused with a typed cause, never a panic;
//! - a refit whose held end leg is a few roundings long reports the turn of the leg it stored,
//!   which is the angle the leg makes with the direction asked for.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_num::budget::{Budget, Stop};
use scx_nurbs::fit::{
    End, Ended, FitAim, FitError, Param, approximation, averaging, fit_within, interpolate,
    least_squares, least_squares_along, parameters,
};
use scx_nurbs::{Approach, KnotVector};

type P3 = [f64; 3];

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn len(a: P3) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: P3) -> P3 {
    let l = len(a);
    [a[0] / l, a[1] / l, a[2] / l]
}

fn bits(p: &[P3]) -> Vec<[u64; 3]> {
    p.iter().map(|q| q.map(f64::to_bits)).collect()
}

/// A quarter of a helix of radius 3, with the tangent at each end (not unit).
fn arc(count: usize) -> (Vec<P3>, Vec<f64>, P3, P3) {
    let top = core::f64::consts::FRAC_PI_2;
    let data: Vec<P3> = (0..count)
        .map(|i| {
            let a = top * i as f64 / (count - 1) as f64;
            [3.0 * a.cos(), 3.0 * a.sin(), 0.3 * a]
        })
        .collect();
    let t = parameters(&data, Param::ChordLength).unwrap();
    (data, t, [0.0, 3.0, 0.3], [-3.0, 0.0, 0.3])
}

/// A parabola `(s, s^2, 0)` on `[0, 1.5]` with the tangent at each end.
fn parabola(count: usize) -> (Vec<P3>, Vec<f64>, P3, P3) {
    let data: Vec<P3> = (0..count)
        .map(|i| {
            let s = 1.5 * i as f64 / (count - 1) as f64;
            [s, s * s, 0.0]
        })
        .collect();
    let t = parameters(&data, Param::ChordLength).unwrap();
    (data, t, [1.0, 0.0, 0.0], [1.0, 3.0, 0.0])
}

fn kv(t: &[f64], p: usize, n: usize) -> KnotVector {
    approximation(t, p, n).unwrap()
}

/// The two ends' directions, held in each of the three ways.
fn held(d0: P3, d1: P3) -> [(Option<P3>, Option<P3>); 3] {
    [(Some(d0), Some(d1)), (Some(d0), None), (None, Some(d1))]
}

/// A direction is read as its unit: a power-of-two scale of it gives the same fit to the bit,
/// any other finite scale the same fit to rounding, the same as the unit itself.
#[test]
fn a_direction_of_any_length_is_read_as_its_unit() {
    for (data, t, d0, d1) in [arc(30), parabola(30)] {
        let knots = kv(&t, 3, 6);
        for (s, e) in held(d0, d1) {
            let unit_of = |d: Option<P3>| d.map(unit);
            let base = least_squares_along(&knots, &data, &t, unit_of(s), unit_of(e)).unwrap();
            let same = least_squares_along(&knots, &data, &t, s, e).unwrap();
            for f in [8.0, 0.125, 1024.0] {
                let scaled = least_squares_along(
                    &knots,
                    &data,
                    &t,
                    s.map(|d| d.map(|x| x * f)),
                    e.map(|d| d.map(|x| x * f)),
                )
                .unwrap();
                assert_eq!(
                    bits(scaled.spline.points()),
                    bits(same.spline.points()),
                    "{f}"
                );
            }
            for f in [3.7, 1e-9, 1e9] {
                let scaled = least_squares_along(
                    &knots,
                    &data,
                    &t,
                    s.map(|d| d.map(|x| x * f)),
                    e.map(|d| d.map(|x| x * f)),
                )
                .unwrap();
                for (a, b) in scaled.spline.points().iter().zip(base.spline.points()) {
                    assert!(len(sub(*a, *b)) < 1e-12, "{f}");
                }
            }
            for (a, b) in same.spline.points().iter().zip(base.spline.points()) {
                assert!(len(sub(*a, *b)) < 1e-12);
            }
        }
    }
}

/// The fit through the first and last point leaves along `s T0` and arrives along `e T1`
/// (second and last-but-one control points on those lines), and no other choice of the free
/// control points and the two reaches comes closer: the residual is orthogonal to every free
/// column of the basis, and the reaches' columns hold `T . r = 0` (the stationarity of the
/// sum of squares in each).
#[test]
fn the_ends_hold_their_directions_and_the_residual_is_orthogonal() {
    for (data, t, d0, d1) in [arc(40), parabola(40)] {
        let knots = kv(&t, 3, 7);
        let m = data.len() - 1;
        for (s, e) in held(d0, d1) {
            let fit = least_squares_along(&knots, &data, &t, s, e).unwrap();
            let pts = fit.spline.points().to_vec();
            let count = pts.len();
            let curve = fit.spline.clone().into_curve().unwrap();
            // through the end data, exactly
            assert_eq!(pts[0], data[0]);
            assert_eq!(pts[count - 1], data[m]);
            // legs along the directions, reaches as reported
            if let Some(d) = s {
                let leg = sub(pts[1], pts[0]);
                let r = fit.start_reach.unwrap();
                let off = len(sub(leg, unit(d).map(|x| x * r)));
                assert!(
                    off < 1e-12 * (1.0 + len(leg)),
                    "start leg off its line by {off}"
                );
            } else {
                assert!(fit.start_reach.is_none());
            }
            if let Some(d) = e {
                let leg = sub(pts[count - 1], pts[count - 2]);
                let r = fit.end_reach.unwrap();
                let off = len(sub(leg, unit(d).map(|x| x * r)));
                assert!(
                    off < 1e-12 * (1.0 + len(leg)),
                    "end leg off its line by {off}"
                );
            } else {
                assert!(fit.end_reach.is_none());
            }
            // the normal equations: sum_i N_j(t_i) r_i = 0 for each free column j, and for the
            // reach columns the leg's direction against the residual
            let head = 1 + usize::from(s.is_some());
            let tail = 1 + usize::from(e.is_some());
            let mut cols = vec![[0.0f64; 3]; count];
            let mut size = vec![0.0f64; count];
            let mut cols_start = 0.0;
            let mut cols_end = 0.0;
            let (mut size_s, mut size_e) = (0.0f64, 0.0f64);
            for i in 1..m {
                let b = knots.basis(t[i], Approach::Above).unwrap();
                let at = curve.point(t[i], Approach::Above).unwrap();
                let r = sub(data[i], at);
                for (k, &v) in b.values().iter().enumerate() {
                    let j = b.first() + k;
                    for c in 0..3 {
                        cols[j][c] += v * r[c];
                    }
                    size[j] += (v * len(r)).abs();
                    if let (Some(d), 1) = (s, j) {
                        cols_start += v * dot(unit(d), r);
                        size_s += (v * len(r)).abs();
                    }
                    if let (Some(d), true) = (e, j == count - 2) {
                        cols_end += v * dot(unit(d), r);
                        size_e += (v * len(r)).abs();
                    }
                }
            }
            for j in head..count - tail {
                assert!(
                    len(cols[j]) <= 1e-11 * (1.0 + size[j]),
                    "column {j}: {:?} against {}",
                    cols[j],
                    size[j]
                );
            }
            assert!(cols_start.abs() <= 1e-11 * (1.0 + size_s), "{cols_start}");
            assert!(cols_end.abs() <= 1e-11 * (1.0 + size_e), "{cols_end}");
        }
    }
}

/// With no direction the fit is the plain least-squares fit with both ends held as points.
#[test]
fn with_no_direction_the_fit_is_the_plain_least_squares_fit() {
    for (data, t, _, _) in [arc(30), parabola(30)] {
        let knots = kv(&t, 3, 6);
        let along = least_squares_along(&knots, &data, &t, None, None).unwrap();
        let plain = least_squares(&knots, &data, &t, &End::Point, &End::Point).unwrap();
        assert_eq!((along.start_reach, along.end_reach), (None, None));
        assert_eq!(along.spline.knot_vector(), plain.knot_vector());
        assert_eq!(bits(along.spline.points()), bits(plain.points()));
    }
}

/// With no directions the two points of a line are fixed even when the reciprocal of
/// its parameter span overflows. No endpoint derivative is needed.
#[test]
fn a_line_with_no_directions_keeps_its_points_on_the_shortest_span() {
    let hi = f64::from_bits(1);
    let knots = KnotVector::new(1, vec![0.0, 0.0, hi, hi]).unwrap();
    let data = [[-0.0, 1.0, 2.0], [1.0, 0.0, -0.0]];
    let fit = least_squares_along(&knots, &data, &[0.0, hi], None, None).unwrap();
    assert_eq!((fit.start_reach, fit.end_reach), (None, None));
    assert_eq!(bits(fit.spline.points()), bits(&data));
}

/// With no directions the free middle control of a quadratic needs an interior datum.
/// A datum at the midpoint with both ends zero gives twice that datum as the control.
#[test]
fn a_fit_with_no_directions_reports_the_missing_pivot_or_overflowing_point() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    assert_eq!(
        least_squares_along(&knots, &[[0.0]; 2], &[0.0, 1.0], None, None),
        Err(FitError::Singular { column: 0 })
    );
    let data = [[0.0], [f64::MAX], [0.0]];
    assert_eq!(
        least_squares_along(&knots, &data, &[0.0, 0.5, 1.0], None, None),
        Err(FitError::Overflow { index: 1 })
    );
}

/// Directions that are not finite or have no length, data that are not finite, knots that are not
/// clamped, a degree below two with a direction and too few control points for both ends are
/// refused with their own cause.
#[test]
fn a_directed_fit_refuses_what_it_cannot_hold() {
    let (data, t, d0, d1) = parabola(30);
    let knots = kv(&t, 3, 6);
    for bad in [
        [0.0; 3],
        [f64::NAN, 0.0, 1.0],
        [0.0, f64::INFINITY, 0.0],
        [0.0, 0.0, f64::NEG_INFINITY],
    ] {
        for (s, e) in [(Some(bad), None), (None, Some(bad)), (Some(d0), Some(bad))] {
            assert_eq!(
                least_squares_along(&knots, &data, &t, s, e).map(|_| ()),
                Err(FitError::Direction),
                "{s:?} {e:?}"
            );
        }
    }
    // a degree below two cannot hold a direction
    let line = kv(&t, 1, 6);
    assert_eq!(
        least_squares_along(&line, &data, &t, Some(d0), None).map(|_| ()),
        Err(FitError::Directions { degree: 1 })
    );
    // three control points (a quadratic) cannot hold both directions: the one inner point
    // cannot lie on both lines; with one direction it is the leg's alone, and fits
    let few = kv(&t, 2, 3);
    assert_eq!(
        least_squares_along(&few, &data, &t, Some(d0), Some(d1)).map(|_| ()),
        Err(FitError::TooFewControlPoints {
            count: 3,
            needed: 4
        })
    );
    assert!(least_squares_along(&few, &data, &t, Some(d0), None).is_ok());
    // data that are not finite, at the ends and inside
    for at in [0, 6, 29] {
        let mut bad = data.clone();
        bad[at][1] = f64::NAN;
        assert!(matches!(
            least_squares_along(&knots, &bad, &t, Some(d0), None),
            Err(FitError::NotFinite { index }) if index == at
        ));
        let mut bad = data.clone();
        bad[at][0] = f64::INFINITY;
        assert!(matches!(
            least_squares_along(&knots, &bad, &t, None, Some(d1)),
            Err(FitError::NotFinite { index }) if index == at
        ));
    }
    // knots not clamped to the degree (uniform, so the domain is [0, 1] and no end knot is
    // repeated)
    let open = KnotVector::new(2, vec![-2.0, -1.0, 0.0, 1.0, 2.0, 3.0]).unwrap();
    let a = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    let u = [0.0, 0.5, 1.0];
    for (s, e) in [(Some([1.0, 0.0, 0.0]), None), (None, Some([1.0, 0.0, 0.0]))] {
        assert_eq!(
            least_squares_along(&open, &a, &u, s, e).map(|_| ()),
            Err(FitError::Unclamped)
        );
    }
    // interior parameters all the same fix no free control point: refused
    let mut same = t.clone();
    for x in same.iter_mut().take(29).skip(1) {
        *x = 0.5;
    }
    for (s, e) in held(d0, d1) {
        assert!(matches!(
            least_squares_along(&knots, &data, &same, s, e),
            Err(FitError::ParametersNotIncreasing { .. })
        ));
    }
    // no data, one datum, a parameter count that differs
    assert!(matches!(
        least_squares_along::<3>(&knots, &[], &[], None, None),
        Err(FitError::TooFewPoints { .. })
    ));
    assert!(matches!(
        least_squares_along(&knots, &data, &t[..29], None, None),
        Err(FitError::ParameterCount { .. })
    ));
}

/// A sample at the top of the floating range gives a fit whose control points and reaches are
/// finite, or [`FitError::Overflow`]: never a curve of numbers that are not finite, and never a
/// cause that blames the (finite) data (04 11-30, TP-nurbs-a B2).
#[test]
fn huge_samples_never_give_a_curve_of_numbers_that_are_not_finite() {
    let (data, t, d0, d1) = parabola(12);
    let knots = kv(&t, 3, 6);
    let finite = |fit: &scx_nurbs::fit::Directed<3>| {
        fit.spline
            .points()
            .iter()
            .all(|q| q.iter().all(|x| x.is_finite()))
            && [fit.start_reach, fit.end_reach]
                .into_iter()
                .flatten()
                .all(f64::is_finite)
    };
    let mut overflows = 0;
    let mut check = |r: Result<scx_nurbs::fit::Directed<3>, FitError>, what: &str| match r {
        Ok(fit) => assert!(
            finite(&fit),
            "{what}: {:?} {:?} {:?}",
            fit.spline.points(),
            fit.start_reach,
            fit.end_reach
        ),
        Err(FitError::Overflow { index }) => {
            assert!(index < knots.point_count(), "{what}: {index}");
            overflows += 1;
        }
        Err(e) => panic!("{what}: {e:?}"),
    };
    for (s, e) in held(d0, d1) {
        for big in [f64::MAX, -f64::MAX, 1e300, 1e200] {
            for at in [3, 6, 9] {
                let mut d = data.clone();
                d[at] = [big, big, 0.0];
                let what = format!("{s:?} {e:?} {big} at {at}");
                check(least_squares_along(&knots, &d, &t, s, e), &what);
            }
        }
        // the largest sample along a start direction on x: the reach overflows
        let mut d = data.clone();
        d[6] = [f64::MAX, 0.0, 0.0];
        check(
            least_squares_along(&knots, &d, &t, Some([1.0, 0.0, 0.0]), None),
            "reach",
        );
    }
    assert!(
        overflows > 0,
        "no sample at the top of the range overflowed"
    );
}

/// The plain fits, interpolation and least squares, on the same hostile samples: finite control
/// points or [`FitError::Overflow`] (04 11-30, TP-nurbs-a B2).
#[test]
fn huge_samples_in_the_plain_fits_give_a_refusal_or_finite_points() {
    let (data, t, _, _) = parabola(12);
    let knots = kv(&t, 3, 6);
    let mut overflows = 0;
    let mut check = |r: Result<scx_nurbs::fit::Spline<3>, FitError>, what: &str| match r {
        Ok(f) => {
            let bad = f.points().iter().any(|q| q.iter().any(|x| !x.is_finite()));
            assert!(!bad, "{what}: {:?}", f.points());
        }
        Err(FitError::Overflow { index }) => {
            assert!(index < data.len(), "{what}: {index}");
            overflows += 1;
        }
        Err(e) => panic!("{what}: {e:?}"),
    };
    for big in [f64::MAX, -f64::MAX, 1e300, 1e200] {
        for at in [3, 6, 9] {
            let mut d = data.clone();
            d[at] = [big, big, 0.0];
            let what = format!("{big} at {at}");
            check(
                least_squares(&knots, &d, &t, &End::Point, &End::Point),
                &format!("least squares {what}"),
            );
            check(
                interpolate(&d, &t, 3, &End::Point, &End::Point),
                &format!("interpolation {what}"),
            );
        }
    }
    assert!(
        overflows > 0,
        "no sample at the top of the range overflowed"
    );
}

/// Two points with a tangent at each end, cubic: the fit is the cubic Hermite curve, `h00 p0 +
/// h10 d0 + h01 p1 + h11 d1` (the pin refuses two points; the exact answer is a closed form). With
/// the tangents of a degree-1 fit refused, and a zero tangent held as the stationary end.
#[test]
fn two_points_with_end_tangents_are_the_cubic_hermite_curve() {
    let (p0, p1) = ([1.0, 2.0, 3.0], [4.0, -1.0, 0.5]);
    let (d0, d1) = ([3.0, 4.0, 0.0], [0.0, -5.0, 2.0]);
    let data = [p0, p1];
    let t = [0.0, 1.0];
    let fit = interpolate(&data, &t, 3, &End::Tangent { d1: d0 }, &End::Tangent { d1 })
        .unwrap()
        .into_curve()
        .unwrap();
    for i in 0..=40 {
        let u = f64::from(i) / 40.0;
        let (u2, u3) = (u * u, u * u * u);
        let (h00, h10, h01, h11) = (
            2.0 * u3 - 3.0 * u2 + 1.0,
            u3 - 2.0 * u2 + u,
            -2.0 * u3 + 3.0 * u2,
            u3 - u2,
        );
        let got = fit.point(u, Approach::Above).unwrap();
        for c in 0..3 {
            let want = h00 * p0[c] + h10 * d0[c] + h01 * p1[c] + h11 * d1[c];
            assert!(
                (got[c] - want).abs() < 1e-12,
                "{u} {c}: {} against {want}",
                got[c]
            );
        }
    }
    // a degree that cannot hold a tangent is refused with its cause
    assert!(matches!(
        interpolate(&data, &t, 1, &End::Tangent { d1: d0 }, &End::Tangent { d1 }),
        Err(FitError::DegreeTooLow {
            degree: 1,
            order: 1
        })
    ));
    // a zero tangent is a held condition like any other: the end is stationary
    let flat = interpolate(
        &data,
        &t,
        3,
        &End::Tangent { d1: [0.0; 3] },
        &End::Tangent { d1 },
    )
    .unwrap()
    .into_curve()
    .unwrap();
    let at = flat.point(0.0, Approach::Above).unwrap();
    assert!(len(sub(at, p0)) < 1e-12);
    // the derivative at the start is zero: the second control point is the first
    assert!(len(sub(flat.points()[1], p0)) < 1e-12);
}

/// A degree or a count no memory could hold, in any argument of the knot, interpolation and
/// least-squares functions, is an error and not an overflow or an allocation.
#[test]
fn absurd_degrees_and_counts_are_errors() {
    let u = [0.0, 0.5, 1.0];
    let d = [[0.0], [1.0], [0.0]];
    let big = i64::MAX as usize;
    for degree in [big, 1usize << 61, usize::MAX, 1 << 31] {
        assert!(averaging(&u, degree, 0, 0).is_err(), "{degree}");
        assert!(averaging(&u, degree, 1, 1).is_err(), "{degree}");
        assert!(approximation(&u, degree, 2).is_err(), "{degree}");
        assert!(approximation(&u, 2, degree).is_err(), "{degree}");
        assert!(
            interpolate(&d, &u, degree, &End::Point, &End::Point).is_err(),
            "{degree}"
        );
        assert!(
            interpolate(&d, &u, degree, &End::Tangent { d1: [1.0] }, &End::Point).is_err(),
            "{degree}"
        );
        // a knot vector of that degree is refused before a fit can use it
        assert!(
            KnotVector::new(degree, vec![0.0, 0.0, 1.0, 1.0]).is_err(),
            "{degree}"
        );
    }
    // orders at the ends equal to or above the degree
    assert!(matches!(
        averaging(&u, 2, 2, 0),
        Err(FitError::DegreeTooLow {
            degree: 2,
            order: 2
        })
    ));
    // no points at all
    assert!(averaging(&[], 3, 0, 0).is_err());
    assert!(approximation(&[], 3, 5).is_err());
    assert!(parameters::<3>(&[], Param::ChordLength).is_err());
    assert!(interpolate::<3>(&[], &[], 3, &End::Point, &End::Point).is_err());
}

/// The fit of the scalars of one coordinate is that coordinate of the fit of the vectors: each
/// coordinate of a fit is its own linear system.
#[test]
fn a_scalar_fit_is_a_coordinate_of_the_vector_fit() {
    let (data, t, _, _) = arc(25);
    for p in 1..=4 {
        let vector = interpolate(&data, &t, p, &End::Point, &End::Point).unwrap();
        for c in 0..3 {
            let scalars: Vec<[f64; 1]> = data.iter().map(|q| [q[c]]).collect();
            let one = interpolate(&scalars, &t, p, &End::Point, &End::Point).unwrap();
            assert_eq!(one.knot_vector(), vector.knot_vector());
            for (a, b) in one.points().iter().zip(vector.points()) {
                assert!((a[0] - b[c]).abs() < 1e-12, "p {p} coordinate {c}");
            }
        }
    }
}

/// A source of one cubic span on the grid of the floats near `2^29` (steps of `g = 2^-23`), forty
/// steps across; its first leg is the step (14, 3). The direction asked at the start has the slope
/// `sqrt(2) - 1.2`, which no step of the grid of up to 64 either way has: the nearest step is off
/// by `nearest` radians. The fit follows the source within the aim with a positive reach; its
/// stored leg is a step of the grid, so it cannot lie along the direction, and the turn it
/// reports is the angle between the stored leg and the direction, at least `nearest`. The same
/// steps at the origin, a unit each, hold the direction to rounding.
#[test]
fn a_leg_a_few_roundings_long_reports_how_far_it_turned() {
    use scx_nurbs::NurbsCurve;
    let g = 2.0_f64.powi(-23);
    let base = 2.0_f64.powi(29);
    let steps = [(0.0, 0.0), (14.0, 3.0), (28.0, 12.0), (40.0, 40.0)];
    let d = [1.0, 2.0_f64.sqrt() - 1.2, 0.0];
    let along = d[1].atan2(d[0]);
    let off = |i: f64, j: f64| {
        let a = (j.atan2(i) - along).abs();
        a.min(core::f64::consts::TAU - a)
    };
    let mut nearest = f64::INFINITY;
    for i in -64_i32..=64 {
        for j in -64_i32..=64 {
            if (i, j) != (0, 0) {
                nearest = nearest.min(off(f64::from(i), f64::from(j)));
            }
        }
    }
    assert!(nearest > 1e-6, "{nearest}");
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let far_points: Vec<P3> = steps
        .iter()
        .map(|&(x, y)| [base + x * g, base + y * g, 0.0])
        .collect();
    let source = NurbsCurve::new(knots.clone(), far_points, None).unwrap();
    let tol = 8.0 * g;
    let aim = FitAim {
        within: tol,
        degree: 3,
        start: Some(d),
        end: None,
    };
    let fit = fit_within(&source, &aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(fit.ended, Ended::Within);
    assert!(fit.bound <= tol, "{}", fit.bound);
    let held = fit.start.unwrap();
    assert!(held.reach > 0.0, "{held:?}");
    // the stored leg: whole steps of the grid among those searched, not the zero step
    let pts = fit.curve.points();
    let leg = sub(pts[1], pts[0]);
    let (i, j) = (leg[0] / g, leg[1] / g);
    assert!(i == i.round() && j == j.round() && leg[2] == 0.0, "{leg:?}");
    assert!(
        i.abs() <= 64.0 && j.abs() <= 64.0 && (i, j) != (0.0, 0.0),
        "{i} {j}"
    );
    // the turn is the leg's angle from the direction, and no grid step is nearer
    assert!(
        (held.turn - off(i, j)).abs() < 1e-12,
        "{} against {}",
        held.turn,
        off(i, j)
    );
    assert!(held.turn >= nearest, "{} against {nearest}", held.turn);
    assert!(fit.end.is_none());

    // at the origin, in steps of a unit, the same shape holds the direction
    let near_points: Vec<P3> = steps.iter().map(|&(x, y)| [x, y, 0.0]).collect();
    let source = NurbsCurve::new(knots, near_points, None).unwrap();
    let aim = FitAim {
        within: 1e-2,
        degree: 3,
        start: Some(d),
        end: None,
    };
    let fit = fit_within(&source, &aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(fit.bound <= 1e-2, "{}", fit.bound);
    assert!(fit.start.unwrap().turn < 1e-12, "{:?}", fit.start);
}
