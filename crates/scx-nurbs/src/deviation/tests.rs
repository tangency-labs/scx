// Written for solidcorex. Apache-2.0.
//! The pin's `crv_deviation` tests that assert truth, the rational ones, and the circle's
//! closed form (77 §8).

use super::*;
use crate::{Approach, KnotVector};
use scx_num::rational::Rational;

type Curve = NurbsCurve<3>;

fn clamped_uniform(n: usize, p: usize) -> Vec<f64> {
    let inner = n - p;
    let mut k = vec![0.0; p + 1];
    k.extend((1..inner).map(|j| j as f64 / inner as f64));
    k.extend(vec![1.0; p + 1]);
    k
}

fn spline(points: &[[f64; 3]], p: usize) -> Curve {
    let k = KnotVector::new(p, clamped_uniform(points.len(), p)).unwrap();
    NurbsCurve::new(k, points.to_vec(), None).unwrap()
}

const WAVE: [[f64; 3]; 6] = [
    [0.0, 0.0, 0.0],
    [1.0, 2.0, 0.0],
    [2.0, -1.0, 0.0],
    [3.0, 3.0, 0.0],
    [4.0, 0.0, 1.0],
    [5.0, 1.0, 0.0],
];

fn at(c: &Curve, t: f64) -> [f64; 3] {
    c.point(t, Approach::Above).unwrap()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(&b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

/// The largest sampled same-parameter distance.
fn sampled(a: &Curve, b: &Curve, n: usize) -> f64 {
    (0..=n)
        .map(|i| {
            let t = i as f64 / n as f64;
            dist(at(a, t), at(b, t))
        })
        .fold(0.0, f64::max)
}

#[test]
fn a_curve_is_no_distance_from_itself_its_refinements_or_elevations() {
    let c = spline(&WAVE, 3);
    let floor = distance_floor(&c).unwrap();
    let d = distance(&c, &c).unwrap();
    assert!(d >= floor && d < 1e-12 && d <= 2.0 * floor, "{d} {floor}");
    let more = c.insert_knot(0.3, 2).unwrap();
    let higher = c.elevate(2).unwrap();
    for other in [&more, &higher] {
        for d in [distance(&c, other).unwrap(), distance(other, &c).unwrap()] {
            assert!(d < 1e-12, "{d}");
            assert!(
                d >= distance_floor(&c)
                    .unwrap()
                    .min(distance_floor(other).unwrap())
            );
        }
    }
    // the bound is at most a few floors: its excess is rounding in the gap alone
    let d = distance(&c, &more).unwrap();
    assert!(d <= 2.0 * floor, "{d} against the floor {floor}");
}

#[test]
fn a_moved_control_point_is_bounded_by_its_move_and_holds_every_sampled_gap() {
    let c = spline(&WAVE, 3);
    let mut moved = WAVE;
    moved[2][2] += 1.0;
    let m = spline(&moved, 3);
    let d = distance(&c, &m).unwrap();
    assert!(d <= 1.0 + 1e-12, "{d}");
    let truth = sampled(&c, &m, 2000);
    assert!(d >= truth && d <= 1.0 + 1e-12, "{d} against {truth}");
}

#[test]
fn curves_of_other_degrees_and_knots_are_compared_on_common_pieces() {
    let polyline = spline(&[0.0, 1.0, 2.0, 3.0, 4.0, 5.0].map(|x| [x, 0.0, 0.0]), 1);
    let line = spline(&[[0.0; 3], [5.0, 0.0, 0.0]], 1);
    assert!(distance(&polyline, &line).unwrap() < 1e-12);
    let cubic = line.elevate(2).unwrap();
    assert!(distance(&polyline, &cubic).unwrap() < 1e-12);
    let bent = spline(
        &[[0.0; 3], [2.5, 4.0, 0.0], [5.0; 3].map(|x| x * 0.0 + x)],
        2,
    );
    let _ = bent;
    let bent = spline(&[[0.0; 3], [2.5, 4.0, 0.0], [5.0, 0.0, 0.0]], 2);
    let d = distance(&polyline, &bent).unwrap();
    // the true gap at the middle is 2 (the quadratic reaches y = 2 there)
    assert!(d >= 2.0, "{d}");
}

#[test]
fn a_periodic_curves_ends_are_read_through_the_general_basis() {
    let square = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    ];
    let pts: Vec<[f64; 3]> = square.iter().chain(&square[..3]).copied().collect();
    let knots: Vec<f64> = (0..11).map(|i| f64::from(i - 3) / 4.0).collect();
    let closed = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap();
    let start = [50.0 / 6.0, 10.0 / 6.0, 0.0];
    let d = interpolation_bound(&closed, &[0.0, 1.0], &[start, start]).unwrap();
    assert!(d < 1e-12, "{d}");
}

#[test]
fn an_interpolants_bound_holds_its_misses_and_counts_them() {
    let c = spline(&WAVE, 3);
    let params = [0.0, 0.25, 0.5, 1.0];
    let on: Vec<[f64; 3]> = params.iter().map(|&u| at(&c, u)).collect();
    assert!(interpolation_bound(&c, &params, &on).unwrap() < 1e-12);
    let mut off = on.clone();
    off[2][2] += 0.5;
    let d = interpolation_bound(&c, &params, &off).unwrap();
    assert!((0.5..0.5 + 1e-12).contains(&d), "{d}");
    assert_eq!(
        interpolation_bound(&c, &params[..3], &on),
        Err(DeviationError::Count {
            params: 3,
            points: 4
        })
    );
    let outside = interpolation_bound(&c, &[1.5], &[[0.0; 3]]).unwrap_err();
    assert!(matches!(
        outside,
        DeviationError::Curve(NurbsError::ParameterOutside { .. })
    ));
}

#[test]
fn numbers_not_finite_are_refused_not_dropped() {
    let c = spline(&WAVE, 3);
    let on = [at(&c, 0.0), at(&c, 0.5), at(&c, 1.0)];
    assert_eq!(
        interpolation_bound(&c, &[0.0, f64::NAN, 1.0], &on),
        Err(DeviationError::NotFinite)
    );
    let mut bad = on;
    bad[1][1] = f64::NAN;
    assert_eq!(
        interpolation_bound(&c, &[0.0, 0.5, 1.0], &bad),
        Err(DeviationError::NotFinite)
    );
    // a curve with a NaN point cannot be built
    let mut w = WAVE;
    w[2][0] = f64::NAN;
    let k = KnotVector::new(3, clamped_uniform(6, 3)).unwrap();
    assert!(NurbsCurve::new(k, w.to_vec(), None).is_err());
}

#[test]
fn curves_too_far_apart_for_the_bound_overflow_by_name() {
    let a = spline(&[[8e307, 8e307, 0.0], [8e307, 8e307, 1.0]], 1);
    let b = spline(&[[-8e307, -8e307, 0.0], [-8e307, -8e307, 1.0]], 1);
    let e = distance(&a, &b).unwrap_err();
    assert_eq!(e, DeviationError::BoundOverflows);
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

#[test]
fn a_gap_near_the_bottom_of_the_floating_range_is_not_lost_to_underflow() {
    let line = spline(&[[0.0; 3], [1e-200, 0.0, 0.0]], 1);
    let d = interpolation_bound(&line, &[0.0], &[[0.0, 1e-200, 0.0]]).unwrap();
    assert!(d >= 1e-200, "{d}");
    let beside = spline(&[[0.0, 1e-200, 0.0], [1e-200, 1e-200, 0.0]], 1);
    let d = distance(&line, &beside).unwrap();
    assert!((1e-200..=1.0001e-200).contains(&d), "{d}");
}

#[test]
fn the_bound_follows_the_curves_size_not_their_place() {
    let far: Vec<[f64; 3]> = WAVE.iter().map(|&[x, y, z]| [x + 1e9, y, z]).collect();
    let c = spline(&far, 3);
    assert!(distance(&c, &c).unwrap() < 1e-9);
    let higher = c.elevate(1).unwrap();
    // the elevation itself rounds at 1e9 (u 1e9 is about 1e-7)
    assert!(distance(&c, &higher).unwrap() < 1e-5);
}

/// Row PF7288: a coordinate far out has the rounding of its size and lends the others none.
#[test]
fn each_coordinate_is_the_same_to_its_own_rounding_alone() {
    let far = f64::from(1_u32 << 31);
    let moved = |by: [f64; 3], w: Option<Vec<f64>>| {
        let mut points = WAVE.map(|[x, y, z]| [far + x, y, z]);
        for (x, d) in points[3].iter_mut().zip(by) {
            *x += d;
        }
        let k = KnotVector::new(2, clamped_uniform(6, 2)).unwrap();
        NurbsCurve::new(k, points.to_vec(), w).unwrap()
    };
    let weights = vec![1.0, 1.5, 0.75, 1.25, 2.0, 1.0];
    for w in [None, Some(weights)] {
        let c = moved([0.0; 3], w.clone());
        let same = |d: &Curve| rounding_apart(&c, d).unwrap().is_some();
        assert!(same(&c));
        assert!(same(&moved([1e-6, 0.0, 0.0], w.clone())));
        assert!(!same(&moved([1e-3, 0.0, 0.0], w.clone())));
        // the bound holds the move, and the place's rounding with it
        let off = rounding_apart(&c, &moved([1e-6, 0.0, 0.0], w.clone()));
        assert!(
            matches!(off, Ok(Some(d)) if (1e-6..1e-3).contains(&d)),
            "{off:?}"
        );
        assert!(!same(&moved([0.0, 1e-6, 0.0], w.clone())));
        assert!(!same(&moved([0.0, 0.0, 1e-12], w.clone())));
    }
    // a weight is a coordinate; another degree is not compared
    let c = moved([0.0; 3], None);
    let weighed = moved([0.0; 3], Some(vec![1.0, 1.0, 1.0, 1.0 + 1e-12, 1.0, 1.0]));
    assert_eq!(rounding_apart(&c, &weighed), Ok(None));
    assert_eq!(rounding_apart(&c, &spline(&WAVE, 3)), Ok(None));
}

/// Row PF7288: the direction at a slow end is read from the points' differences, wherever the
/// curve lies: `(b, -c)` at the start and at a place inside of a quadratic whose first leg is
/// `2^-59` long, whose place in `y` is `2^-10`, and a rational one's 2000 out.
#[test]
fn a_heading_is_read_from_the_differences_of_the_stored_points() {
    let pow = |k: i32| scx_num::fmath::powi(2.0, k);
    let y = pow(-10);
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = [
        [0.0, y + pow(-59), 0.0],
        [pow(-59), y, 0.0],
        [pow(-21), y, 0.0],
    ];
    let slow = NurbsCurve::new(k.clone(), points.to_vec(), None).unwrap();
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let (d, off) = heading(&slow, 0.0, Approach::Above).unwrap();
    assert!(off < 1e-13, "{off}");
    assert!(
        (d[0] - half).abs() < 1e-13 && (d[1] + half).abs() < 1e-13,
        "{d:?}"
    );
    // on past the first span's end the legs cancel to rounding, and the bound says so
    let points = [[-pow(-21), 0.0, 0.0], [0.0, y, 0.0], [-pow(-21), 0.0, 0.0]];
    let back = NurbsCurve::new(k.clone(), points.to_vec(), None).unwrap();
    assert!(heading(&back, 0.5, Approach::Above).is_none_or(|(_, off)| off > 0.5));
    // a quarter circle, moved: its direction at each end and in the middle
    for at in [0.0, 2000.0] {
        let points = [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
            .map(|[x, y, z]| [x + at, y + at, z + at]);
        let c = NurbsCurve::new(k.clone(), points.to_vec(), Some(vec![1.0, 1.0, 2.0])).unwrap();
        // x = (1 - t^2) / (1 + t^2), y = 2 t / (1 + t^2)
        for (t, side) in [
            (0.0, Approach::Above),
            (0.5, Approach::Above),
            (0.5, Approach::Below),
            (1.0, Approach::Below),
        ] {
            let (d, off) = heading(&c, t, side).unwrap();
            let w = 1.0 + t * t;
            let truth = [-2.0 * t / w, (1.0 - t * t) / w, 0.0];
            let apart = norm_up(&[d[0] - truth[0], d[1] - truth[1], d[2]]).unwrap();
            // the weighted points of the moved curve are rounded to their size
            let stored = 4.0 * f64::EPSILON * (1.0 + at);
            assert!(
                off < 1e-13 && apart <= off + stored,
                "{at} {t}: {d:?} {off}"
            );
        }
    }
    assert!(heading(&slow, 2.0, Approach::Below).is_none());
}

#[test]
fn other_domains_are_refused_and_rational_ones_are_not() {
    let c = spline(&WAVE, 3);
    let k = KnotVector::new(3, clamped_uniform(6, 3).iter().map(|x| 2.0 * x).collect()).unwrap();
    let other = NurbsCurve::new(k, WAVE.to_vec(), None).unwrap();
    assert!(matches!(
        distance(&c, &other),
        Err(DeviationError::Domains { .. })
    ));
    let unit = NurbsCurve::new(
        KnotVector::new(3, clamped_uniform(6, 3)).unwrap(),
        WAVE.to_vec(),
        Some(vec![1.0; 6]),
    )
    .unwrap();
    // the rational bound counts the products of the numerators: a term of the size times the weight
    assert!(distance(&c, &unit).unwrap() < 1e-10);
    assert_eq!(distance_floor(&unit), Err(DeviationError::RationalFloor));
}

fn pairs() -> Vec<(Curve, Curve)> {
    let c = spline(&WAVE, 3);
    let mut moved = WAVE;
    moved[2][2] += 1.0;
    let m = spline(&moved, 3);
    let far: Vec<[f64; 3]> = WAVE.iter().map(|&[x, y, z]| [x + 1e9, y, z]).collect();
    let quad = spline(&WAVE, 2);
    let quartic = spline(
        &[
            WAVE[0], WAVE[3], WAVE[1], WAVE[5], WAVE[2], WAVE[4], WAVE[0],
        ],
        4,
    );
    vec![
        (c.clone(), m.clone()),
        (c.clone(), c.insert_knot(0.3, 2).unwrap()),
        (spline(&far, 3), spline(&far, 3)),
        (c.clone(), quad),
        (quartic, c.clone()),
        (m, c.elevate(1).unwrap()),
    ]
}

#[test]
fn the_largest_span_bound_is_the_distance_bit_for_bit() {
    for (a, b) in pairs() {
        let spans = distance_by_span(&a, &b).unwrap();
        let largest = spans.iter().map(|s| s.bound).fold(0.0, f64::max);
        assert_eq!(distance(&a, &b).unwrap().to_bits(), largest.to_bits());
    }
}

#[test]
fn within_a_range_the_bound_is_the_largest_of_the_spans_meeting_it_bit_for_bit() {
    // PF34: a piece of a long curve reads its own spans, each bound as the whole read gives it.
    let ranges = [
        [0.0, 1.0],
        [0.0, 0.2],
        [0.1, 0.2],
        [0.3, 0.7],
        [1.0 / 3.0, 2.0 / 3.0],
        [0.5, 0.5 + 1e-9],
        [0.9, 1.0],
    ];
    for (a, b) in pairs() {
        let spans = distance_by_span(&a, &b).unwrap();
        for [from, to] in ranges {
            let want = spans
                .iter()
                .filter(|s| s.to > from && s.from < to)
                .map(|s| s.bound)
                .fold(0.0, f64::max);
            let got = distance_within(&a, &b, [from, to]).unwrap();
            // A span touching the range at an end may be read too: never below.
            let touching = spans
                .iter()
                .filter(|s| s.to >= from && s.from <= to)
                .map(|s| s.bound)
                .fold(0.0, f64::max);
            assert!(
                want <= got && got <= touching,
                "{from}..{to}: {want} {got} {touching}"
            );
        }
        let whole = distance_within(&a, &b, [0.0, 1.0]).unwrap();
        assert_eq!(whole.to_bits(), distance(&a, &b).unwrap().to_bits());
    }
    let c = spline(&WAVE, 3);
    for bad in [[-0.1, 0.5], [0.5, 1.1], [0.6, 0.4]] {
        assert!(matches!(
            distance_within(&c, &c, bad),
            Err(DeviationError::Curve(NurbsError::ParameterOutside { .. }))
        ));
    }
}

/// Curves on domains that only overlap are compared on the shared part: the same polynomial
/// on `[0, 1]` and on `[1/4, 2]` is one curve there, and a point moved by `d` is seen.
#[test]
fn distance_within_reads_the_shared_part_of_two_domains() {
    let knots = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let line = |a: f64, b: f64, lift: f64| {
        let at = |t: f64| [2.0 * t, 1.0 - t, 0.5 * t + lift];
        NurbsCurve::new(knots(a, b), vec![at(a), at(b)], None).unwrap()
    };
    let (a, b) = (line(0.0, 1.0, 0.0), line(0.25, 2.0, 0.0));
    let d = distance_within(&a, &b, [0.25, 1.0]).unwrap();
    assert!(d < 1e-13, "{d}");
    let d = distance_within(&a, &line(0.25, 2.0, 0.125), [0.5, 0.75]).unwrap();
    assert!((0.125..0.125 + 1e-13).contains(&d), "{d}");
    assert!(matches!(
        distance_within(&a, &b, [0.2, 1.0]),
        Err(DeviationError::Curve(NurbsError::ParameterOutside { .. }))
    ));
    assert!(matches!(
        distance_within(&a, &line(1.0, 2.0, 0.0), [1.0, 1.0]),
        Err(DeviationError::Domains { .. })
    ));
}

#[test]
fn the_spans_are_the_union_of_the_breakpoints_in_order() {
    let a = spline(&WAVE, 3); // breakpoints 1/3, 2/3
    let b = a
        .insert_knot(0.5, 1)
        .unwrap()
        .insert_knot(1.0 / 3.0, 1)
        .unwrap();
    let spans = distance_by_span(&a, &b).unwrap();
    let ends: Vec<(f64, f64)> = spans.iter().map(|s| (s.from, s.to)).collect();
    assert_eq!(
        ends,
        vec![
            (0.0, 1.0 / 3.0),
            (1.0 / 3.0, 0.5),
            (0.5, 2.0 / 3.0),
            (2.0 / 3.0, 1.0)
        ]
    );
}

#[test]
fn each_span_bound_holds_the_gaps_sampled_in_its_span() {
    for (a, b) in pairs() {
        for s in distance_by_span(&a, &b).unwrap() {
            for i in 0..=100 {
                let t = s.from + (s.to - s.from) * f64::from(i) / 100.0;
                let g = dist(at(&a, t), at(&b, t));
                assert!(g <= s.bound, "at {t}: {g} past {}", s.bound);
            }
        }
    }
}

#[test]
fn no_bound_is_below_the_floor_of_the_first_curve() {
    for (a, b) in pairs() {
        let floor = distance_floor(&a).unwrap();
        assert!(floor >= 0.0 && floor.is_finite());
        for s in distance_by_span(&a, &b).unwrap() {
            assert!(s.bound >= floor, "{} below {floor}", s.bound);
        }
    }
    // the floor follows the curve's size, not its place
    let near = distance_floor(&spline(&WAVE, 3)).unwrap();
    let far: Vec<[f64; 3]> = WAVE.iter().map(|&[x, y, z]| [x + 1e9, y, z]).collect();
    assert!(distance_floor(&spline(&far, 3)).unwrap() > 0.0);
    let shifted: Vec<[f64; 3]> = WAVE.iter().map(|&[x, y, z]| [x + 4.0, y, z]).collect();
    assert_eq!(
        distance_floor(&spline(&shifted, 3)).unwrap().to_bits(),
        near.to_bits()
    );
}

#[test]
fn spans_outside_a_moved_control_points_support_are_at_rounding_level() {
    let c = spline(&WAVE, 3);
    let mut moved = WAVE;
    moved[5][1] += 1.0; // the last point: its support is the last span only
    let m = spline(&moved, 3);
    let spans = distance_by_span(&c, &m).unwrap();
    assert!(spans.first().is_some_and(|s| s.bound < 1e-12));
    assert!(spans.last().is_some_and(|s| s.bound > 0.9));
}

/// The quarter circle of radius 1 as a quadratic rational Bezier.
fn quarter() -> Curve {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(vec![1.0, 0.5_f64.sqrt(), 1.0]),
    )
    .unwrap()
}

/// The cubic Bezier through `c` at `t = 0, 1/3, 2/3, 1` (a non-rational fit).
fn cubic_through(c: &Curve) -> Curve {
    let ts = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    let b = |i: usize, t: f64| {
        let binom = [1.0, 3.0, 3.0, 1.0][i];
        binom * scx_num::fmath::powi(t, i as i32) * scx_num::fmath::powi(1.0 - t, 3 - i as i32)
    };
    // solve the 4 x 4 system by elimination, one right-hand side per coordinate
    let mut m: Vec<Vec<f64>> = ts
        .iter()
        .map(|&t| {
            let mut row: Vec<f64> = (0..4).map(|i| b(i, t)).collect();
            row.extend(at(c, t));
            row
        })
        .collect();
    for col in 0..4 {
        let piv = (col..4)
            .max_by(|&x, &y| m[x][col].abs().total_cmp(&m[y][col].abs()))
            .unwrap();
        m.swap(col, piv);
        for r in 0..4 {
            if r != col {
                let f = m[r][col] / m[col][col];
                for k in col..7 {
                    let v = m[col][k];
                    m[r][k] -= f * v;
                }
            }
        }
    }
    let pts: Vec<[f64; 3]> = (0..4)
        .map(|i| [m[i][4] / m[i][i], m[i][5] / m[i][i], m[i][6] / m[i][i]])
        .collect();
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        pts,
        None,
    )
    .unwrap()
}

#[test]
fn a_circles_rational_form_against_a_cubic_fit_is_bounded_by_the_radial_error() {
    let arc = quarter();
    let fit = cubic_through(&arc);
    // closed form: |C(t)| = 1 on the arc, so the radial error is max ||fit(t)| - 1|
    let radial = (0..=4000)
        .map(|i| {
            let p = at(&fit, f64::from(i) / 4000.0);
            ((p[0] * p[0] + p[1] * p[1]).sqrt() - 1.0).abs()
        })
        .fold(0.0, f64::max);
    assert!(radial > 1e-5 && radial < 1e-2, "{radial}");
    let truth = sampled(&arc, &fit, 4000);
    for (a, b) in [(&arc, &fit), (&fit, &arc)] {
        let d = distance(a, b).unwrap();
        assert!(d >= truth, "{d} below the sampled distance {truth}");
        assert!(d >= radial, "{d} below the radial error {radial}");
        assert!(d <= 8.0 * radial, "{d} against the radial error {radial}");
    }
}

#[test]
fn a_rational_curve_is_no_distance_from_its_refinements_and_elevations() {
    let arc = quarter();
    assert!(distance(&arc, &arc).unwrap() < 1e-12);
    for other in [
        arc.insert_knot(0.4, 1).unwrap(),
        arc.elevate(1).unwrap(),
        arc.elevate(2).unwrap(),
    ] {
        for d in [
            distance(&arc, &other).unwrap(),
            distance(&other, &arc).unwrap(),
        ] {
            assert!(d < 1e-12, "{d}");
        }
    }
}

#[test]
fn a_moved_rational_control_point_is_bounded_and_holds_every_sampled_gap() {
    let arc = quarter();
    let mut pts = arc.points().to_vec();
    pts[1][1] += 0.25;
    let moved = NurbsCurve::new(
        arc.knot_vector().clone(),
        pts,
        arc.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    let truth = sampled(&arc, &moved, 4000);
    let d = distance(&arc, &moved).unwrap();
    assert!(d >= truth, "{d} below {truth}");
    // the move is 0.25 of the point; its basis function is at most the weight share
    assert!(
        d <= 0.25 / 0.5_f64.sqrt() + 1e-9 && d <= 6.0 * truth,
        "{d} against {truth}"
    );
    for s in distance_by_span(&arc, &moved).unwrap() {
        assert!(s.bound >= 0.0);
    }
}

#[test]
fn weights_within_the_rounding_of_zero_are_refused() {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let tiny = NurbsCurve::new(k, pts, Some(vec![1.0, 1e-300, 1.0])).unwrap();
    assert_eq!(distance(&tiny, &tiny), Err(DeviationError::WeightsLost));
}

#[test]
fn the_work_is_linear_in_the_spans() {
    // a closed-form cubic on n spans against its refinement: the spans are the union
    for n in [4_usize, 40, 400] {
        let pts: Vec<[f64; 3]> = (0..n + 3)
            .map(|i| [i as f64, scx_num::fmath::sin(i as f64 * 0.7), 0.0])
            .collect();
        let a = spline(&pts, 3);
        let b = a.insert_knot(0.5 / n as f64, 1).unwrap();
        assert_eq!(distance_by_span(&a, &b).unwrap().len(), n + 1);
    }
}

#[test]
fn error_names_and_kinds() {
    assert_eq!(DeviationError::NotFinite.name(), "not_finite");
    assert_eq!(DeviationError::Defect { why: "" }.kind(), ErrorKind::Defect);
    assert_eq!(
        DeviationError::from(NurbsError::Unstable).kind(),
        ErrorKind::Unsupported
    );
}

#[test]
fn shared_blossom_levels_match_a_fresh_triangle_per_point() {
    // Uneven spans on both sides of a double knot, including cuts inside a span.
    let knots = KnotVector::new(3, vec![0., 0., 0., 0., 0.3, 0.3, 1., 1., 1., 1.]).unwrap();
    let weights = vec![0.4, 1.1, 0.7, 2.0, 1.2, 0.3];
    let curve = Curve::new(knots, WAVE.to_vec(), Some(weights)).unwrap();
    for homogeneous in [false, true] {
        let net = Net::new(&curve, [0.1, -0.5, 0.8], homogeneous).unwrap();
        for (k, s, e) in [(3, 0., 0.3), (3, 0.03, 0.14), (5, 0.3, 1.), (5, 0.37, 0.91)] {
            let piece = net.piece(k, s, e).unwrap();
            let (first, rows) = net.span_rows(k).unwrap();
            assert_eq!(piece.len(), rows.len());
            for (i, point) in piece.chunks_exact(net.dim).enumerate() {
                let mut buf = rows.to_vec();
                for r in 1..=net.degree {
                    let x = if r <= net.degree - i { s } else { e };
                    net.mix(first, r, x, &mut buf).unwrap();
                }
                for (got, want) in point.iter().zip(buf) {
                    assert_eq!(got.to_bits(), want.to_bits());
                }
            }
        }
    }
}

/// The segment `(t, y, z)` weighted `w` at both ends, or a polynomial one.
fn segment(y: f64, z: f64, w: Option<[f64; 2]>) -> Curve {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(k, vec![[0.0, y, z], [1.0, y, z]], w.map(|w| w.to_vec())).unwrap()
}

/// A rational curve is its stored homogeneous points. At `y = 3 2^26` the stored `1.3 y` is
/// above the product by exactly `2^-26`, so the segment weighted 1.3 lies `2^-26 / 1.3 =
/// 1.14624e-8` off its own points everywhere, and every bound says so.
#[test]
fn the_rounding_of_the_stored_homogeneous_points_is_in_the_bound() {
    let two_26 = f64::from(1 << 26);
    let y = 3.0 * two_26;
    let r = segment(y, 0.0, Some([1.3; 2]));
    let p = segment(y, 0.0, None);
    let gap = 1.0 / two_26 / 1.3;
    for (a, b) in [(&r, &p), (&p, &r)] {
        for d in [
            distance(a, b).unwrap(),
            distance_within(a, b, [0.2, 0.7]).unwrap(),
        ] {
            assert!(d >= gap && d <= 1.001 * gap, "{d} {gap}");
        }
    }
    let d = interpolation_bound(&r, &[0.0, 1.0], p.points()).unwrap();
    assert!(d >= gap, "{d} {gap}");
}

/// The same from homogeneous points: `1.3 y` one step up is `3 2^-26` above the product, and the
/// point read back from it, `y + 2^-25`, is `3 2^-26 / 1.3 - 2^-25 = 4.58497e-9` short of it.
#[test]
fn a_curve_from_homogeneous_points_is_bounded_from_them() {
    let y = 3.0 * f64::from(1 << 26);
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let h = (1.3 * y).next_up();
    let r =
        NurbsCurve::from_homogeneous(k, vec![[0.0, h, 0.0], [1.3, h, 0.0]], vec![1.3; 2]).unwrap();
    let p = segment(r.points()[0][1], 0.0, None);
    let gap = 4.584_972_675e-9;
    for d in [distance(&r, &p).unwrap(), distance(&p, &r).unwrap()] {
        assert!(d >= gap && d <= 1.001 * gap, "{d} {gap}");
    }
}

/// Two segments 2^-20 apart are that far apart at any common size of their weights, each
/// curve's its own: powers of two scale exactly, so the bound is the same to the bit.
#[test]
fn a_common_size_of_the_weights_is_no_part_of_the_bound() {
    let gap = 1.0 / f64::from(1 << 20);
    for shape in [[1.0; 2], [1.3, 0.7]] {
        let line = |z: f64, e: i32| {
            let k = scx_num::fmath::powi(2.0, e);
            segment(0.0, z, Some(shape.map(|w| w * k)))
        };
        let fit = |c: &Curve| interpolation_bound(c, &[0.0, 1.0], line(0.0, 0).points());
        let near = distance(&line(0.0, 0), &line(gap, 0)).unwrap();
        assert!(near >= gap && near <= 8.0 * gap, "{near}");
        let near_fit = fit(&line(gap, 0)).unwrap();
        assert!(near_fit >= gap, "{near_fit}");
        for e in [-530, -528, -1000, -300, 300, 528, 530, 1000] {
            for (ea, eb) in [(e, e), (e, 0), (0, e), (e, -e)] {
                let d = distance(&line(0.0, ea), &line(gap, eb));
                assert_eq!(d, Ok(near), "2^{ea}, 2^{eb}");
            }
            assert_eq!(fit(&line(gap, e)), Ok(near_fit), "2^{e}");
        }
    }
}

/// A weight times the frame's origin past the floating range has no moved net: refused, though
/// the curves' own numbers are finite.
#[test]
fn a_frame_past_the_floating_range_is_refused() {
    let far = segment(1.5e308, 0.0, None);
    let heavy = segment(0.0, 0.0, Some([1.9; 2]));
    assert_eq!(distance(&far, &heavy), Err(DeviationError::BoundOverflows));
}

/// A weight is a number of its own size, not of the curve's: the bound of a large rational curve
/// with itself is rounding of its size, not of its size squared (a quarter circle of radius 20000,
/// 1.6e-4 before, past the 5e-6 its pcurve on its own surface is held to).
#[test]
fn a_large_rational_curves_bound_is_of_its_size() {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let arc = |r: f64| {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(k, vec![[r, 0.0], [r, r], [0.0, r]], Some(vec![1.0, w, 1.0])).unwrap()
    };
    let same = |r: f64| distance(&arc(r), &arc(r)).unwrap();
    assert!(same(2e4) < 1e-8, "{}", same(2e4));
    assert!(same(2e4) < 1.01 * 2e4 * same(1.0), "{}", same(1.0));
    // and it still holds the gap of two arcs a known way apart
    let d = distance(&arc(2e4), &arc(2e4 + 1.0)).unwrap();
    assert!((1.0..2.1).contains(&d), "{d}");
}

/// Two knots further apart than the floating range give no mixing factor: the difference is
/// infinite and the factor, 1/2 here, comes out 0. The two curves are 12000 apart (every point is
/// the middle of controls 1 and 2, weights 1 and 1.5), and the bound was 3.2e-9.
#[test]
fn knots_further_apart_than_the_floating_range_are_refused() {
    let curve = |l: f64, x: f64| {
        let k = KnotVector::new(3, vec![-l, -l, -l, 0.0, 1.0, l, l, l]).unwrap();
        let points = vec![[0.0; 3], [0.0, 1.0, 0.0], [x, 2.0, 0.0], [0.0, 3.0, 0.0]];
        NurbsCurve::new(k, points, Some(vec![1.0, 1.0, 1.5, 1.0])).unwrap()
    };
    let far = [curve(1e308, 2e4), curve(1e308, 0.0)];
    let near = [curve(8e307, 2e4), curve(8e307, 0.0)];
    for (i, j) in [(0, 1), (1, 0)] {
        assert_eq!(
            distance(&far[i], &far[j]),
            Err(DeviationError::BoundOverflows)
        );
        assert_eq!(
            distance_within(&far[i], &far[j], [0.0, 1.0]),
            Err(DeviationError::BoundOverflows)
        );
        // the length just inside the range: the bound holds the gap
        let d = distance(&near[i], &near[j]).unwrap();
        assert!((11_999.999..6e4).contains(&d), "{d}");
    }
}

/// The sine of the angle between `a` and `b`.
fn sine(a: [f64; 3], b: [f64; 3]) -> f64 {
    let c = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let len = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    len(c) / (len(a) * len(b))
}

/// Row `PF7288` (t2 1236B): a straight line over knots `2^-100` apart, both weights one number.
/// Weights of `2^-537` leave products of two weights at the bottom of the floating range, and the
/// division by the knots' width magnified what they lost there: a direction half a radian off, stated good to
/// 1e-14. Scaling the weights alike moves no point, so the direction is the line's, both ways.
#[test]
fn a_heading_does_not_change_with_the_scale_of_the_weights() {
    let pow = |k: i32| scx_num::fmath::powi(2.0, k);
    let h = pow(-100);
    for w in [1.0, pow(-537), pow(500), pow(-1000)] {
        let knots = KnotVector::new(1, vec![0.0, 0.0, h, h]).unwrap();
        let line = NurbsCurve::new(
            knots,
            vec![[0.0, 0.0, 0.0], [1.0, 0.5, 0.0]],
            Some(vec![w; 2]),
        )
        .unwrap();
        let back = line.reversed();
        for (c, side, way) in [
            (&line, Approach::Above, 1.0),
            (&back, Approach::Below, -1.0),
        ] {
            let (unit, bound) = heading(c, 0.0, side).unwrap();
            assert!(
                way * unit[0] > 0.0 && bound <= 1e-13,
                "{w:e}: {unit:?}, {bound:e}"
            );
            let off = sine(unit, [1.0, 0.5, 0.0]);
            assert!(
                off <= bound,
                "{w:e}: {unit:?} is {off:e} off, stated {bound:e}"
            );
        }
    }
}

/// Row `PF7288` (t2 1236B): the polynomial form of the same loss. Over knots `2^1000` apart a basis
/// value divided by the width is a few of the least numbers, and the pole difference of `2^70` it
/// multiplies magnifies its rounding to 1.6 % of the derivative: not read. A curve whose
/// products stay normal is, however wide its knots.
#[test]
fn a_heading_out_of_the_normal_range_is_not_read() {
    let pow = |k: i32| scx_num::fmath::powi(2.0, k);
    let quadratic = |width: f64, far: f64| {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, width, width, width]).unwrap();
        let points = vec![[0.0; 3], [1.0, 0.0, 0.0], [1.0, far, 0.0]];
        NurbsCurve::new(knots, points, None).unwrap()
    };
    // at `sqrt(2) width / far` the derivative runs along `(1, sqrt(2), 0)` to `1 / far`
    let at = |width: f64, far: f64| {
        let t = core::f64::consts::SQRT_2 * (width / far);
        heading(&quadratic(width, far), t, Approach::Above)
    };
    assert_eq!(at(pow(1000), pow(70)), None);
    let (unit, bound) = at(pow(900), pow(70)).unwrap();
    let off = sine(unit, [1.0, core::f64::consts::SQRT_2, 0.0]);
    assert!(
        off <= bound + 1e-15 && bound <= 1e-13,
        "{unit:?}: {off:e}, {bound:e}"
    );
}

/// Row `PF7288`: two rational curves whose weights are a few of the least numbers, 1/15 apart in the
/// middle: read as stored, half a weight rounded to the other's and they passed for one curve. No
/// power of two brings such weights near 1 in the floating range, so they are refused.
#[test]
fn weights_of_the_least_numbers_do_not_make_two_curves_one() {
    let u = f64::from_bits(1);
    let line = |knots: Vec<f64>, x: &[f64], w: &[f64], unit: f64| {
        let points = x.iter().map(|&x| [x, 0.0, 0.0]).collect();
        let weights = w.iter().map(|w| w * unit).collect();
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, Some(weights)).unwrap()
    };
    let one = |unit| line(vec![0.0, 0.0, 1.0, 1.0], &[0.0, 1.0], &[3.0, 6.0], unit);
    let two = |unit| {
        let knots = vec![0.0, 0.0, 0.5, 1.0, 1.0];
        line(knots, &[0.0, 0.6, 1.0], &[3.0, 5.0, 6.0], unit)
    };
    let apart = |unit| rounding_apart(&one(unit), &two(unit));
    assert_eq!(apart(u), Err(DeviationError::WeightsLost));
    assert_eq!(apart(1.0), Ok(None));
    // weights that differ by a power of two alone are one curve
    let d = rounding_apart(&one(1.0), &one(f64::MIN_POSITIVE)).unwrap();
    assert!(d.is_some_and(|d| d <= 1e-13), "{d:?}");
}

/// [`distance_by_weight`], paid by nobody.
fn by_weight(a: &Curve, b: &Curve) -> Option<f64> {
    let Ok(d) = distance_by_weight(a, b, &mut |_| Ok::<_, core::convert::Infallible>(()));
    d
}

/// A line with a point of weight `1/e` in the middle, cut `e` before its last knot: the direct cut is
/// the line, and the cut with `1 - alpha` is not, by what is seen at its end. [`distance`] tells
/// nothing of either.
#[test]
fn a_cut_beside_a_heavy_point_is_judged_by_each_weight() {
    for (e, lost) in [(f64::EPSILON, 2.857), (1e-12, 6.7e-4)] {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.25, 1.0 + e, 1.0 + e]).unwrap();
        let points = vec![[1.0, 0.0, 0.0], [1.0, 2.0, 0.0], [101.0, 2.4, 0.0]];
        for s in [1.0, 1e-290] {
            let weights = Some(vec![s, s / e, s]);
            let c = NurbsCurve::new(knots.clone(), points.clone(), weights).unwrap();
            let over = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
            let (direct, other) = (c.trimmed_direct(over).unwrap(), c.trimmed(over).unwrap());
            let seen = |d: &Curve| sampled(d, &c, 64);
            assert!(seen(&direct) < 1e-11, "{e:e} {s:e}: {}", seen(&direct));
            let bound = by_weight(&direct, &c).unwrap();
            assert!(
                bound >= seen(&direct) && bound < 1e-10,
                "{e:e} {s:e}: {bound}"
            );
            let bound = by_weight(&other, &c).unwrap();
            assert!(seen(&other) > lost, "{e:e} {s:e}: {}", seen(&other));
            assert!(bound >= seen(&other), "{e:e} {s:e}: {bound}");
        }
    }
}

/// A curve and itself reweighted by a linear function, raised and with knots inserted are within
/// rounding; moved by a step they are that step apart; a curve on a shorter domain has no bound.
/// The other way round the weights are not the one's times a linear function: a true bound, and wide.
#[test]
fn a_reweighted_curve_is_the_same_curve() {
    let plain = spline(&WAVE, 3);
    let weights = Some(vec![1.0, 30.0, 0.2, 7.0, 1.5, 4.0]);
    let c = NurbsCurve::new(plain.knot_vector().clone(), WAVE.to_vec(), weights.clone()).unwrap();
    let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let f = NurbsCurve::new(line, vec![[1.0], [0.25]], None).unwrap();
    let f = c.reweighted(&f).unwrap();
    let raised = f.elevate(2).unwrap().insert_knot(0.3, 2).unwrap();
    for (a, b) in [(&f, &c), (&raised, &c), (&c, &c)] {
        let d = by_weight(a, b).unwrap();
        assert!(d >= sampled(a, b, 200) && d < 1e-10, "{d}");
    }
    let wide = by_weight(&c, &f).unwrap();
    assert!(wide >= sampled(&c, &f, 200), "{wide}");
    let moved = WAVE.map(|[x, y, z]| [x, y, z + 0.01]).to_vec();
    let moved = NurbsCurve::new(plain.knot_vector().clone(), moved, weights).unwrap();
    let d = by_weight(&moved, &c).unwrap();
    assert!((0.01..0.01 + 1e-10).contains(&d), "{d}");
    let part = c
        .trimmed_direct(scx_num::extent1d::Extent1d::new(0.2, 0.7).unwrap())
        .unwrap();
    assert!(by_weight(&part, &c).unwrap() < 1e-10);
    assert_eq!(by_weight(&c, &part), None);
}

/// The numbers are paid before they are read, span by span: an exact grant is enough, one less is
/// not, and the price grows with the spans.
#[test]
fn a_distance_by_weight_is_paid_first() {
    let of = |n: usize| {
        let points: Vec<_> = (0..n).map(|i| [i as f64, (i % 3) as f64, 0.0]).collect();
        let weights = (0..n).map(|i| 1.0 + (i % 2) as f64).collect();
        let knots = KnotVector::new(3, clamped_uniform(n, 3)).unwrap();
        NurbsCurve::new(knots, points, Some(weights)).unwrap()
    };
    let price = |n: usize, grant: usize| {
        let (c, mut used) = (of(n), 0);
        let d = c.insert_knot(0.31, 1).unwrap();
        let made = distance_by_weight(&d, &c, &mut |x| {
            used += x;
            if used > grant { Err(()) } else { Ok(()) }
        });
        made.map(|m| (m.unwrap(), used))
    };
    let (_, short) = price(20, usize::MAX).unwrap();
    let (_, long) = price(80, usize::MAX).unwrap();
    assert!(price(20, short).is_ok() && price(20, short - 1).is_err() && price(20, 0).is_err());
    assert!(long > 3 * short && long < 6 * short, "{short} {long}");
}

/// The `x` of a curve of degree 1 at `t`, from its stored knots, weights and weighted points, exactly:
/// `((v - t) H_i + (t - u) H_j) / ((v - t) w_i + (t - u) w_j)` on the span `[u, v]` of `t`.
fn exact_x(c: &Curve, t: &Rational) -> Rational {
    let of = |x: f64| Rational::from_f64(x).unwrap();
    let knots = c.knots();
    let below = |k: f64| of(k).try_cmp(t).unwrap() != core::cmp::Ordering::Greater;
    // the last span that starts at or before `t`, of those with a length
    let k = (1..c.points().len())
        .rev()
        .find(|&k| knots[k] < knots[k + 1] && below(knots[k]))
        .unwrap();
    let low = of(knots[k + 1]).try_sub(t).unwrap();
    let high = t.try_sub(&of(knots[k])).unwrap();
    let (w, h) = (c.weights().unwrap(), c.weighted_points().unwrap());
    let sum = |a: f64, b: f64| {
        let (a, b) = (low.try_mul(&of(a)).unwrap(), high.try_mul(&of(b)).unwrap());
        a.try_add(&b).unwrap()
    };
    let over = sum(w[k - 1], w[k]);
    sum(h[k - 1][0], h[k][0]).try_div(&over).unwrap()
}

/// How far two curves of degree 1 are apart in `x` at `t`, exactly.
fn exact_gap(a: &Curve, b: &Curve, t: &Rational) -> Rational {
    exact_x(a, t).try_sub(&exact_x(b, t)).unwrap().abs()
}

/// A curve of degree 1 along `x`.
fn along_x(knots: &[f64], x: &[f64], weights: &[f64]) -> Curve {
    let knots = KnotVector::new(1, knots.to_vec()).unwrap();
    let points = x.iter().map(|&x| [x, 0.0, 0.0]).collect();
    NurbsCurve::new(knots, points, Some(weights.to_vec())).unwrap()
}

/// Two lines whose cut needs a factor below the normal numbers, which a large weight then multiplies:
/// the cut ends 0.69 and 0.5 off the line by the explicit formula in exact numbers, and no bound is
/// stated. It was 9.6e-14 and 6.4e-14.
#[test]
fn a_factor_below_the_normal_numbers_has_no_bound() {
    let far = along_x(
        &[0.0, 0.0, 1.0, 1e308, 1e308],
        &[0.0, 1.0, 2.0],
        &[1e-300, 1e-300, 1e24],
    );
    let one = along_x(&[0.0, 0.0, 1e100, 1e100], &[0.0, 1.0], &[1e-100, 1e250]);
    for (c, end, off) in [(far, 1.0 + f64::EPSILON, 0.6895), (one, 1e-250, 0.5)] {
        let over = scx_num::extent1d::Extent1d::new(0.0, end).unwrap();
        let cut = c.trimmed_direct(over).unwrap();
        let gap = exact_gap(&cut, &c, &Rational::from_f64(end).unwrap()).to_f64_approx();
        assert!((gap - off).abs() < 1e-3, "{end:e}: {gap}");
        assert_eq!(by_weight(&cut, &c), None, "{end:e}");
    }
}

/// Lines with knots up to 1e308 apart and weights from 1e-300 to 1e250, cut by either rule near a knot
/// and far from one: where a bound is stated, the two are no farther apart in exact numbers, at the
/// ends and the middle of the last span of the cut.
#[test]
fn a_bound_by_weight_holds_in_exact_numbers() {
    let (mut stated, mut none, mut wide) = (0, 0, 0);
    let weights = [1e-300, 1e-100, 1.0, 1e15, 1e100, 1e250];
    for top in [2.0, 1e3, 1e100, 1e308] {
        let ends = [
            1.0 + f64::EPSILON,
            1.0 + 1e-9,
            1.5,
            0.5 * top + 0.5,
            top * (1.0 - f64::EPSILON),
        ];
        for (i, end) in (0..216).flat_map(|i| ends.map(|e| (i, e))) {
            let w = [weights[i / 36], weights[i / 6 % 6], weights[i % 6]];
            let c = along_x(&[0.0, 0.0, 1.0, top, top], &[0.0, 1.0, 2.0], &w);
            let over = scx_num::extent1d::Extent1d::new(0.0, end).unwrap();
            for cut in [c.trimmed_direct(over), c.trimmed(over)] {
                let made = cut.ok().and_then(|a| by_weight(&a, &c).map(|d| (a, d)));
                let Some((cut, bound)) = made else {
                    none += 1;
                    continue;
                };
                stated += 1;
                wide += usize::from(bound > 1e-10);
                let most = Rational::from_f64(bound).unwrap();
                let (from, to) = (Rational::one(), Rational::from_f64(end).unwrap());
                let half = Rational::from_f64(0.5).unwrap();
                let middle = from.try_add(&to).unwrap().try_mul(&half).unwrap();
                for t in [from, middle, to] {
                    let gap = exact_gap(&cut, &c, &t);
                    assert!(
                        gap.try_cmp(&most).unwrap() != core::cmp::Ordering::Greater,
                        "{top:e} {end:e} {w:?}: {} over {bound:e}",
                        gap.to_f64_approx()
                    );
                }
            }
        }
    }
    println!("{stated} bounds, {wide} above 1e-10, {none} none");
    assert!(
        stated > 1000 && wide > 0 && none > 0,
        "{stated} {wide} {none}"
    );
}
