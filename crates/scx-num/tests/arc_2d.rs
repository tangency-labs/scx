// Written for solidcorex. Apache-2.0.
//! The 2-D arc helpers of `scx_num::math` against exact rationals ([`scx_testkit::rat`]):
//! every refusal is the exact predicate's (equal points, `orient2d` zero, a direction exactly
//! along the chord), and every result is within its certified bound of the true construction
//! from the input doubles, ill-conditioned inputs included. The pin's own cases
//! (`sketch_arc.rs`'s six tests) are kept, tightened from `1e-9` to those bounds.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use scx_num::math::{
    ArcPoint2, ArcRefusal, arc_third_point_2d, bisector_centre_2d, circumcentre_2d,
    is_square_to_radius_2d, left_normal_between_2d, shorter_piece_middle_2d, tangent_arc_centre_2d,
    three_point_circle_2d, unit_2d, unit_between_2d,
};
use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;
use scx_testkit::rat::Rat;

fn rat(x: f64) -> Rat {
    Rat::from_f64(x).unwrap()
}

/// Whether the double `got` is within `bound` of the exact `want`.
fn within(got: f64, want: &Rat, bound: f64) -> bool {
    (&rat(got) - want).abs() <= rat(bound)
}

/// The exact circumcentre of three points not on one line.
fn true_centre(s: [f64; 2], e: [f64; 2], t: [f64; 2]) -> [Rat; 2] {
    let [ax, ay] = [&rat(s[0]) - &rat(t[0]), &rat(s[1]) - &rat(t[1])];
    let [bx, by] = [&rat(e[0]) - &rat(t[0]), &rat(e[1]) - &rat(t[1])];
    let a2 = &(&ax * &ax) + &(&ay * &ay);
    let b2 = &(&bx * &bx) + &(&by * &by);
    let d = (&(&ax * &by) - &(&ay * &bx)).scale(1);
    let nx = &(&by * &a2) - &(&ay * &b2);
    let ny = &(&ax * &b2) - &(&bx * &a2);
    [
        &rat(t[0]) + &nx.checked_div(&d).unwrap(),
        &rat(t[1]) + &ny.checked_div(&d).unwrap(),
    ]
}

fn dist2(p: [f64; 2], c: &[Rat; 2]) -> Rat {
    let dx = &rat(p[0]) - &c[0];
    let dy = &rat(p[1]) - &c[1];
    &(&dx * &dx) + &(&dy * &dy)
}

/// Whether `r` is within `bound` of the exact radius whose square is `r2`.
fn radius_within(r: f64, r2: &Rat, bound: f64) -> bool {
    let lo = (r - bound).max(0.0);
    let hi = r + bound;
    &(&rat(lo) * &rat(lo)) <= r2 && r2 <= &(&rat(hi) * &rat(hi))
}

/// A seeded generator of doubles of mixed sizes.
struct Gen(u64);

impl Gen {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// In `[-1, 1)` times `2^k`, `k` in `[-40, 40]`.
    fn double(&mut self) -> f64 {
        let m = (self.next() >> 11) as f64 / (1u64 << 52) as f64 - 1.0;
        let k = (self.next() % 81) as i32 - 40;
        m * scx_num::fmath::powi(2.0, k)
    }

    fn point(&mut self) -> [f64; 2] {
        [self.double(), self.double()]
    }
}

/// Random triples, a third of them nearly on one line (the third point a rounded convex
/// combination of the others: off the line by a rounding), and hand-picked extremes.
fn triples() -> Vec<[[f64; 2]; 3]> {
    let mut g = Gen(0x5eed_0a2c);
    let mut v = Vec::new();
    for i in 0..600 {
        let (s, e) = (g.point(), g.point());
        let t = if i % 3 == 0 {
            let l = (g.next() >> 11) as f64 / (1u64 << 53) as f64;
            [s[0] + l * (e[0] - s[0]), s[1] + l * (e[1] - s[1])]
        } else {
            g.point()
        };
        v.push([s, e, t]);
    }
    v.extend([
        [[1.0, 0.0], [1e-13, 1.0], [1e-6, 1e-6]],
        [[1e300, 0.0], [1e-300, 0.0], [0.0, 1e-300]],
        [[0.0, 0.0], [1.0, 1.0], [2.0, 2.0 + 2.0 * f64::EPSILON]],
        [[0.0, 0.0], [1e-300, 0.0], [5e-301, 1e-310]],
        [[-1e200, 3.0], [1e200, 3.0], [0.0, 3.0 + 1e-15]],
    ]);
    v
}

#[test]
fn unit_refuses_only_the_zero_vector_and_non_finite() {
    assert_eq!(unit_2d([3.0, 4.0]), Some([0.6, 0.8]));
    assert_eq!(unit_2d([0.0, 0.0]), None);
    assert_eq!(unit_2d([f64::NAN, 1.0]), None);
    // the pin's floor was 1e-9: these have directions
    assert_eq!(unit_2d([1e-300, 0.0]), Some([1.0, 0.0]));
    assert_eq!(unit_2d([f64::from_bits(1), 0.0]), Some([1.0, 0.0]));
    assert_eq!(unit_2d([f64::MAX, 0.0]), Some([1.0, 0.0]));
    let [x, y] = unit_2d([f64::MAX, f64::MAX]).unwrap();
    assert!((x - core::f64::consts::FRAC_1_SQRT_2).abs() <= f64::EPSILON && x == y);
}

#[test]
fn directions_are_unit_and_refuse_only_coincident_points() {
    // the pin's cases
    assert_eq!(unit_between_2d([1.0, 1.0], [4.0, 1.0]), Ok([1.0, 0.0]));
    assert_eq!(
        left_normal_between_2d([0.0, 0.0], [0.0, 2.0]),
        Ok([-1.0, 0.0])
    );
    assert_eq!(
        unit_between_2d([1.0, 1.0], [1.0, 1.0]),
        Err(ArcRefusal::Coincident)
    );
    assert_eq!(
        left_normal_between_2d([0.0, 0.0], [f64::NAN, 1.0]),
        Err(ArcRefusal::NotFinite)
    );
    // distinct points however close, and a difference that overflows
    assert_eq!(
        unit_between_2d([1.0, 1.0], [1.0 + f64::EPSILON, 1.0]),
        Ok([1.0, 0.0])
    );
    assert_eq!(unit_between_2d([0.0, 0.0], [0.0, -1e-320]), Ok([0.0, -1.0]));
    assert_eq!(
        unit_between_2d([-f64::MAX, 0.0], [f64::MAX, 0.0]),
        Ok([1.0, 0.0])
    );
    assert_eq!(
        unit_between_2d([0.0, 0.0], [-0.0, 0.0]),
        Err(ArcRefusal::Coincident)
    );
}

#[test]
fn the_circle_through_three_points_is_the_exact_one_within_its_bound() {
    let mut checked = 0;
    for [s, e, t] in triples() {
        let p = |[x, y]: [f64; 2]| Point2::new(x, y);
        let on_line = orient2d(p(s), p(e), p(t)) == core::cmp::Ordering::Equal;
        let got = three_point_circle_2d(s, e, t);
        let centre = circumcentre_2d(s, e, t);
        if on_line {
            assert_eq!(got, Err(ArcRefusal::Collinear), "{s:?} {e:?} {t:?}");
            assert_eq!(centre, Err(ArcRefusal::Collinear));
            continue;
        }
        let want = true_centre(s, e, t);
        // the exact centre is equidistant from the three points
        let r2 = dist2(s, &want);
        assert!(dist2(e, &want) == r2 && dist2(t, &want) == r2);
        let Ok(arc) = got else {
            // only a circle beyond the doubles may be refused
            assert_eq!(got, Err(ArcRefusal::Unrepresentable), "{s:?} {e:?} {t:?}");
            assert!(
                want.iter().any(|w| !w.to_f64().is_finite()) || !r2.to_f64().sqrt().is_finite()
            );
            continue;
        };
        let c = arc.circle;
        for i in 0..2 {
            assert!(
                within(c.centre[i], &want[i], c.centre_bound),
                "{s:?} {e:?} {t:?}"
            );
        }
        assert!(
            radius_within(c.radius, &r2, c.radius_bound),
            "{s:?} {e:?} {t:?}"
        );
        assert!(arc.sweep > 0.0 && arc.sweep < TAU + arc.sweep_bound);
        // circumcentre_2d is the same centre
        let cc = centre.unwrap();
        for i in 0..2 {
            assert!(within(cc.point[i], &want[i], cc.bound));
        }
        checked += 1;
    }
    assert!(checked > 550, "{checked}");
}

#[test]
fn sweeps_of_a_quarter_a_half_and_three_quarters_turn() {
    let side = core::f64::consts::FRAC_1_SQRT_2;
    let cases = [
        ([1.0, 0.0], [0.0, 1.0], [side, side], FRAC_PI_2),
        ([1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], PI),
        ([1.0, 0.0], [-1.0, 0.0], [0.0, -1.0], PI),
        ([1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], 1.5 * PI),
        ([0.0, 1.0], [1.0, 0.0], [-side, -side], 1.5 * PI),
    ];
    for (s, e, t, want) in cases {
        let arc = three_point_circle_2d(s, e, t).unwrap();
        // the constants are within half an ulp of k pi / 2
        assert!(
            (arc.sweep - want).abs() <= arc.sweep_bound + f64::EPSILON * want,
            "{s:?} {e:?} {t:?}: {}",
            arc.sweep
        );
    }
    // the pin's cases, tightened from 1e-9 to the bounds
    let arc = three_point_circle_2d([1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]).unwrap();
    assert_eq!(arc.circle.centre, [0.0, 0.0]);
    assert_eq!(arc.circle.radius, 1.0);
    assert_eq!(
        circumcentre_2d([1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]).map(|c| c.point),
        Ok([0.0, 0.0])
    );
}

#[test]
fn points_on_one_line_are_refused_only_when_orient2d_is_zero() {
    assert_eq!(
        circumcentre_2d([0.0, 0.0], [1.0, 1.0], [2.0, 2.0]),
        Err(ArcRefusal::Collinear)
    );
    assert_eq!(
        three_point_circle_2d([0.0, 0.0], [1.0, 0.0], [2.0, 0.0]),
        Err(ArcRefusal::Collinear)
    );
    assert_eq!(
        three_point_circle_2d([0.0, 0.0], [1.0, 0.0], [0.0, 0.0]),
        Err(ArcRefusal::Coincident)
    );
    // an ulp off the line (twice the area under 1e-15, the pin's floor 1e-12): a huge valid
    // circle
    let (s, e, t) = ([0.0, 0.0], [1.0, 1.0], [2.0, 2.0 + 2.0 * f64::EPSILON]);
    let arc = three_point_circle_2d(s, e, t).unwrap();
    let want = true_centre(s, e, t);
    assert!(within(
        arc.circle.centre[0],
        &want[0],
        arc.circle.centre_bound
    ));
    assert!(arc.circle.radius > 1e15);
    // points 1e-300 apart: the pin's chord floor refused them
    let small = three_point_circle_2d([0.0, 0.0], [2e-300, 0.0], [1e-300, 1e-300]).unwrap();
    assert!(within(
        small.circle.radius,
        &rat(1e-300),
        small.circle.radius_bound
    ));
    assert!((small.sweep - PI).abs() <= small.sweep_bound + f64::EPSILON * PI);
}

#[test]
fn a_radius_or_a_sweep_gives_the_third_point_nearest_the_cursor() {
    let (s, e) = ([1.0, 0.0], [-1.0, 0.0]);
    let point = |r, sw| arc_third_point_2d(s, e, [0.0, 5.0], r, sw);
    // the pin's cases, now within the bounds
    let close = |got: ArcPoint2, want: [f64; 2]| {
        (got.point[0] - want[0]).abs() <= got.bound + 1e-16
            && (got.point[1] - want[1]).abs() <= got.bound + 1e-16
    };
    // tan(PI / 4) is within 2^-53 of 1
    assert!(close(point(None, Some(PI)).unwrap(), [0.0, 1.0]));
    let below = arc_third_point_2d(s, e, [0.0, -5.0], None, Some(PI)).unwrap();
    assert!(close(below, [0.0, -1.0]));
    assert_eq!(point(Some(1.0), None).map(|p| p.point), Ok([0.0, 1.0]));
    assert!(close(point(Some(9.0), Some(PI)).unwrap(), [0.0, 1.0]));
    assert_eq!(point(Some(0.5), None), Err(ArcRefusal::RadiusTooSmall));
    assert_eq!(point(None, Some(0.0)), Err(ArcRefusal::SweepNotProper));
    assert_eq!(point(None, None), Err(ArcRefusal::NoSize));
    assert_eq!(
        arc_third_point_2d(s, s, [0.0, 5.0], Some(1.0), None),
        Err(ArcRefusal::Coincident)
    );
    // radius 5/4 over a chord of 2: k = 3/4, middles at 2 and 1/2 either side
    assert_eq!(point(Some(1.25), None).map(|p| p.point), Ok([0.0, 2.0]));
    let near = arc_third_point_2d(s, e, [0.0, 0.4], Some(1.25), None).unwrap();
    assert_eq!(near.point, [0.0, 0.5]);
    // exactly half the chord is a half circle; an ulp under it is no arc (the pin took
    // anything within 1e-9)
    assert_eq!(
        point(Some(1.0 - f64::EPSILON / 2.0), None),
        Err(ArcRefusal::RadiusTooSmall)
    );
    assert_eq!(point(Some(-2.0), None), Err(ArcRefusal::RadiusTooSmall));
    assert_eq!(point(Some(f64::NAN), None), Err(ArcRefusal::NotFinite));
    // every sweep in (0, 2 pi) has its point, the double nearest 2 pi too (it is below it)
    for sw in [1e-300, 1e-12, PI, TAU - 1e-12, TAU] {
        let p = point(None, Some(sw)).unwrap();
        assert!(p.point[1] > 0.0 && p.bound.is_finite(), "{sw}: {p:?}");
    }
    assert!(point(None, Some(TAU)).unwrap().point[1] > 1e15);
    for sw in [-1.0, 0.0, f64::NAN, f64::INFINITY, 7.0] {
        assert_eq!(
            point(None, Some(sw)),
            Err(ArcRefusal::SweepNotProper),
            "{sw}"
        );
    }
    // a small chord and a large radius: the offset's quotient would overflow, the point not
    let tiny =
        arc_third_point_2d([0.0, 0.0], [1e-300, 0.0], [0.0, 1.5e10], Some(1e10), None).unwrap();
    assert!((tiny.point[1] - 2e10).abs() <= tiny.bound && tiny.point[0] == 5e-301);
}

#[test]
fn the_tangent_arc_touches_the_direction_at_its_start() {
    // the pin's case, exact: the circle through (0, 0) and (0, 2) touching the x axis
    let c = tangent_arc_centre_2d([0.0, 0.0], [0.0, 2.0], [1.0, 0.0]).unwrap();
    assert_eq!((c.centre, c.radius), ([0.0, 1.0], 1.0));
    // any length of direction
    let c = tangent_arc_centre_2d([0.0, 0.0], [0.0, 2.0], [-5.0, 0.0]).unwrap();
    assert_eq!((c.centre, c.radius), ([0.0, 1.0], 1.0));
    assert_eq!(
        tangent_arc_centre_2d([0.0, 0.0], [5.0, 0.0], [1.0, 0.0]),
        Err(ArcRefusal::ChordAlongTangent)
    );
    assert_eq!(
        tangent_arc_centre_2d([0.0, 0.0], [0.0, 0.0], [1.0, 0.0]),
        Err(ArcRefusal::Coincident)
    );
    assert_eq!(
        tangent_arc_centre_2d([0.0, 0.0], [0.0, 1.0], [0.0, 0.0]),
        Err(ArcRefusal::NoDirection)
    );
    // random and nearly-along-the-chord cases: the exact centre lies on the normal at
    // `from` and is equidistant from both points; scx is within its bounds of it
    let mut g = Gen(0x7a6e);
    for i in 0..400 {
        let (from, other) = (g.point(), g.point());
        let dir = if i % 4 == 0 {
            [other[0] - from[0], other[1] - from[1] + g.double() * 1e-30]
        } else {
            g.point()
        };
        let Ok(c) = tangent_arc_centre_2d(from, other, dir) else {
            continue;
        };
        let n = [rat(-dir[1]), rat(dir[0])];
        let w = [
            &rat(from[0]) - &rat(other[0]),
            &rat(from[1]) - &rat(other[1]),
        ];
        let k = &(&n[0] * &w[0]) + &(&n[1] * &w[1]);
        let w2 = &(&w[0] * &w[0]) + &(&w[1] * &w[1]);
        let t = w2.checked_div(&k.scale(1)).unwrap();
        let want = [&rat(from[0]) - &(&n[0] * &t), &rat(from[1]) - &(&n[1] * &t)];
        let r2 = dist2(from, &want);
        assert!(dist2(other, &want) == r2);
        let along = &(&(&want[0] - &rat(from[0])) * &rat(dir[0]))
            + &(&(&want[1] - &rat(from[1])) * &rat(dir[1]));
        assert!(along.is_zero());
        for j in 0..2 {
            assert!(
                within(c.centre[j], &want[j], c.centre_bound),
                "{from:?} {other:?} {dir:?}"
            );
        }
        assert!(radius_within(c.radius, &r2, c.radius_bound));
    }
}

#[test]
fn the_bisector_centre_is_the_nearest_point_of_the_chord_s_bisector() {
    assert_eq!(
        bisector_centre_2d([-1.0, 0.0], [1.0, 0.0], [3.0, 4.0]).map(|c| c.point),
        Ok([0.0, 4.0])
    );
    assert_eq!(
        bisector_centre_2d([1.0, 1.0], [1.0, 1.0], [3.0, 4.0]),
        Err(ArcRefusal::Coincident)
    );
    let mut g = Gen(0xb15e);
    for _ in 0..300 {
        let (s, e, p) = (g.point(), g.point(), g.point());
        let got = bisector_centre_2d(s, e, p).unwrap();
        let c = [&rat(e[0]) - &rat(s[0]), &rat(e[1]) - &rat(s[1])];
        let mid = [
            (&rat(s[0]) + &rat(e[0])).scale(-1),
            (&rat(s[1]) + &rat(e[1])).scale(-1),
        ];
        let turned = [-&c[1], c[0].clone()];
        let q = [&rat(p[0]) - &mid[0], &rat(p[1]) - &mid[1]];
        let c2 = &(&c[0] * &c[0]) + &(&c[1] * &c[1]);
        let f = (&(&turned[0] * &q[0]) + &(&turned[1] * &q[1]))
            .checked_div(&c2)
            .unwrap();
        let want = [&mid[0] + &(&turned[0] * &f), &mid[1] + &(&turned[1] * &f)];
        // on the bisector, and p's foot on it
        let on = &(&(&want[0] - &mid[0]) * &c[0]) + &(&(&want[1] - &mid[1]) * &c[1]);
        let foot =
            &(&(&rat(p[0]) - &want[0]) * &turned[0]) + &(&(&rat(p[1]) - &want[1]) * &turned[1]);
        assert!(on.is_zero() && foot.is_zero());
        for j in 0..2 {
            assert!(
                within(got.point[j], &want[j], got.bound),
                "{s:?} {e:?} {p:?}"
            );
        }
    }
}

#[test]
fn a_direction_is_square_to_a_radius_when_across_it() {
    // the pin's cases
    assert_eq!(
        is_square_to_radius_2d([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]),
        Ok(true)
    );
    assert_eq!(
        is_square_to_radius_2d([0.0, 0.0], [1.0, 0.0], [1.0, 0.0]),
        Ok(false)
    );
    assert_eq!(
        is_square_to_radius_2d([1.0, 0.0], [1.0, 0.0], [0.0, 1.0]),
        Err(ArcRefusal::Coincident)
    );
    // the tolerance decided exactly, for any length of direction: sine 1e-6 / sqrt(1 +
    // 1e-12) is inside, a relative 1e-9 more is not
    assert_eq!(
        is_square_to_radius_2d([0.0, 0.0], [1.0, 0.0], [1e-6, 1.0]),
        Ok(true)
    );
    assert_eq!(
        is_square_to_radius_2d([0.0, 0.0], [1.0, 0.0], [3e-6, 3.0]),
        Ok(true)
    );
    assert_eq!(
        is_square_to_radius_2d([0.0, 0.0], [1.0, 0.0], [1e-6 * (1.0 + 1e-9), 1.0]),
        Ok(false)
    );
    // a radius of 1e-300 (the pin's floor answered false)
    assert_eq!(
        is_square_to_radius_2d([0.0, 0.0], [1e-300, 0.0], [0.0, 1.0]),
        Ok(true)
    );
    assert_eq!(
        is_square_to_radius_2d([0.0, 0.0], [1.0, 0.0], [0.0, 0.0]),
        Err(ArcRefusal::NoDirection)
    );
}

/// The pin's `short_lines_on_a_circle_give_its_centre_and_radius` (kernel math.rs): chords of a
/// circle give its centre and radius, in any order; an end off the circle by just under the
/// slack still fits and by just over does not; an ellipse, corners on one circle, two lines, a
/// bad tolerance and an end that is not finite give no circle, each with its cause.
#[test]
fn short_lines_on_a_circle_give_its_centre_and_radius() {
    use scx_num::fmath::sin_cos;
    use scx_num::math::{LinesOnCircleRefusal as R, lines_on_circle_2d};
    let centre = [127.0, 183.0];
    let lines = |at: &dyn Fn(f64) -> [f64; 2], from: f64, to: f64, n: usize| {
        let t = |i: usize| from + (to - from) * i as f64 / n as f64;
        (0..n).map(|i| [at(t(i)), at(t(i + 1))]).collect::<Vec<_>>()
    };
    let ellipse = |rx: f64, ry: f64| {
        move |t: f64| {
            let (s, c) = sin_cos(t);
            [centre[0] + rx * c, centre[1] + ry * s]
        }
    };
    let circle = |r: f64| ellipse(r, r);
    let distance = |p: [f64; 2], q: [f64; 2]| scx_num::fmath::hypot(p[0] - q[0], p[1] - q[1]);
    let mut reordered = lines(&circle(2.0), 0.0, PI, 40);
    reordered.reverse();
    reordered.swap(3, 17);
    for (path, r) in [
        (lines(&circle(2.0), FRAC_PI_2, PI, 1000), 2.0),
        (lines(&circle(2.0), 0.0, TAU, 64), 2.0),
        (lines(&circle(500.0), 0.0, 0.1, 50), 500.0),
        (lines(&circle(2.0), 0.0, FRAC_PI_2, 3), 2.0),
        (reordered, 2.0),
    ] {
        let found = lines_on_circle_2d(&path, 1e-6);
        assert!(
            found.is_ok_and(|c| distance(c.centre, centre) < 1e-6 && (c.radius - r).abs() < 1e-6),
            "{found:?} for {} lines of radius {r}",
            path.len()
        );
    }
    // The slack is `tol` times one more than the span from the first end to the one furthest
    // from it: 1e-6 * (1 + 2 sqrt 2), about 3.83e-6, for a quarter of radius 2.
    for (by, fits) in [(3.7e-6, true), (3.9e-6, false)] {
        let mut path = lines(&circle(2.0), 0.0, FRAC_PI_2, 100);
        let (s, c) = sin_cos(FRAC_PI_2 * 0.2);
        path[20][0] = [centre[0] + (2.0 + by) * c, centre[1] + (2.0 + by) * s];
        let got = lines_on_circle_2d(&path, 1e-6);
        assert_eq!(got.is_ok(), fits, "pushed out by {by}");
        if !fits {
            assert_eq!(got, Err(R::OffCircle));
        }
    }
    let corners = |at: &[[f64; 2]]| at.windows(2).map(|w| [w[0], w[1]]).collect::<Vec<_>>();
    let quarter = lines(&circle(2.0), 0.0, FRAC_PI_2, 100);
    let mut bad_end = quarter.clone();
    bad_end[50][1][0] = f64::NAN;
    for (path, tol, why) in [
        (
            lines(&ellipse(2.0, 1.9), 0.0, FRAC_PI_2, 100),
            1e-6,
            R::OffCircle,
        ),
        (
            corners(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0]]),
            1e-6,
            R::TooFewLines,
        ),
        (
            corners(&[[0.0, 0.0], [10.0, 0.0], [10.0, 5.0], [0.0, 5.0]]),
            1e-6,
            R::LineLongerThanRadius,
        ),
        (
            corners(&[
                [0.0, 0.0],
                [10.0, 0.0],
                [10.0, 10.0],
                [0.0, 10.0],
                [0.0, 0.0],
            ]),
            1e-6,
            R::LineLongerThanRadius,
        ),
        (lines(&circle(2.0), 0.0, FRAC_PI_2, 2), 1e-6, R::TooFewLines),
        (quarter.clone(), f64::NAN, R::BadTolerance),
        (quarter, -1e-6, R::BadTolerance),
        (bad_end, 1e-6, R::NotFinite),
    ] {
        assert_eq!(
            lines_on_circle_2d(&path, tol),
            Err(why),
            "{path:?} within {tol}"
        );
    }
    // Every line's ends on one line: no circle through the spread ends, decided exactly.
    let straight = corners(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]]);
    assert_eq!(
        lines_on_circle_2d(&straight, 1e-6),
        Err(R::NoCircle(ArcRefusal::Collinear))
    );
}

/// The pin's `the_shorter_piece_of_a_crossed_circle_faces_the_crossings` (#27724): two circles
/// of radius 10 with centres 15 apart cross at (7.5, +-6.61); the piece of each inside the
/// other is the shorter and faces the other's centre. A small circle mostly inside a large one
/// has its longer piece inside, so its shorter piece faces away. No direction, no piece.
#[test]
fn the_shorter_piece_of_a_crossed_circle_faces_the_crossings() {
    let y = (100.0_f64 - 56.25).sqrt();
    assert_eq!(
        shorter_piece_middle_2d([0.0, 0.0], 10.0, [15.0, 0.0], [7.5, y]),
        Ok([10.0, 0.0])
    );
    assert_eq!(
        shorter_piece_middle_2d([15.0, 0.0], 10.0, [0.0, 0.0], [7.5, -y]),
        Ok([5.0, 0.0])
    );
    // Radius 3 about (8, 0) crosses radius 10 about the origin at x = 155/16, past its centre.
    let x = (100.0 - 9.0 + 64.0) / 16.0;
    let h = (100.0_f64 - x * x).sqrt();
    assert!(x < 10.0);
    assert_eq!(
        shorter_piece_middle_2d([8.0, 0.0], 3.0, [0.0, 0.0], [x, h]),
        Ok([11.0, 0.0])
    );
    assert_eq!(
        shorter_piece_middle_2d([1.0, 2.0], 3.0, [1.0, 2.0], [4.0, 2.0]),
        Err(ArcRefusal::Coincident)
    );
}

/// The side is the exact sign of `(x - c) . (toward - c)`: crossings exactly at a right angle
/// (two pieces as long) give the piece facing `toward`, and a crossing one ulp past it, on a
/// slanted direction, gives the other. The
/// point is `|r|` from the centre along the direction (a negative radius is its magnitude),
/// and non-finite input is refused.
#[test]
fn the_shorter_piece_side_is_decided_exactly_at_a_right_angle() {
    let c = [0.0, 0.0];
    let toward = [3.0, 1.0];
    // (-1, 3) is square to (3, 1) exactly: the tie faces `toward`.
    let tie = shorter_piece_middle_2d(c, 2.0, toward, [-1.0, 3.0]).unwrap();
    assert!(tie[0] > 0.0 && tie[1] > 0.0);
    // One ulp further round, (-(1 + eps), 3): the dot product is -3 eps, so the piece faces away.
    let past = [-(1.0 + f64::EPSILON), 3.0];
    let away = shorter_piece_middle_2d(c, 2.0, toward, past).unwrap();
    assert_eq!(away, [-tie[0], -tie[1]]);
    // On the direction: |p - c| is the radius within a few ulps, for either sign of r.
    let p = shorter_piece_middle_2d(c, -2.0, toward, [1.0, 0.0]).unwrap();
    assert_eq!(p, tie);
    assert!((p[0] * p[0] + p[1] * p[1] - 4.0).abs() <= 32.0 * f64::EPSILON);
    assert!((p[0] - 3.0 * p[1]).abs() <= 8.0 * f64::EPSILON);
    assert_eq!(
        shorter_piece_middle_2d(c, f64::NAN, toward, [1.0, 0.0]),
        Err(ArcRefusal::NotFinite)
    );
    assert_eq!(
        shorter_piece_middle_2d(c, 2.0, toward, [f64::INFINITY, 0.0]),
        Err(ArcRefusal::NotFinite)
    );
    assert_eq!(
        shorter_piece_middle_2d(c, f64::MAX, [1.0, 0.0], [f64::MAX, 0.0]).map(|p| p[0]),
        Ok(f64::MAX)
    );
    assert_eq!(
        shorter_piece_middle_2d([0.75 * f64::MAX, 0.0], 0.5 * f64::MAX, c, [f64::MAX, 0.0]),
        Err(ArcRefusal::Unrepresentable)
    );
}
