// Written for solidcorex. Apache-2.0.
//! A curve lying on a NURBS patch over part of its length, through [`intersect_curve_ranged`]
//! (row PF694): the stretches inside the patch, their ends where the curve passes its sides.
//! Every case is a circle in a patch's plane or on its cylinder, so the ends are closed forms.
//! Each is asked as a circle and as the same circle held as a rational NURBS curve, on a
//! polynomial and on a rational patch, in place and turned.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Contact, CurveSurfaceHit, Surface, intersect_curve_ranged};

const TOL: f64 = 1e-6;

fn frames() -> [Frame; 2] {
    let at = |o, z, x| Frame::new(o, z, x).unwrap();
    [
        at(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ),
        at(
            Point3::new(7.0, -3.0, 11.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(2.0, -1.0, 0.3),
        ),
    ]
}

fn at(f: &Frame, p: [f64; 3]) -> Point3 {
    f.origin() + *f.x() * p[0] + *f.y() * p[1] + *f.z() * p[2]
}

fn net(f: &Frame, rows: usize, cols: usize, points: &[[f64; 3]]) -> Net<[f64; 3]> {
    let points = points
        .iter()
        .map(|&p| {
            let p = at(f, p);
            [p.x, p.y, p.z]
        })
        .collect();
    Net::new(rows, cols, points).unwrap()
}

/// The knots of one quadratic span over `[lo, hi]`.
fn span(lo: f64, hi: f64) -> KnotVector {
    KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap()
}

/// The plane patch over `x` and `y`, whose parameters are the coordinates. `creased` has a
/// double knot across its middle in `x`.
fn plane(f: &Frame, x: [f64; 2], y: [f64; 2], rational: bool, creased: bool) -> Surface {
    let line = |[a, b]: [f64; 2]| [a, 0.5 * (a + b), b];
    let m = 0.5 * (x[0] + x[1]);
    let (xs, ku) = if creased {
        let (a, b) = (line([x[0], m]), line([m, x[1]]));
        let knots = vec![x[0], x[0], x[0], m, m, x[1], x[1], x[1]];
        (
            vec![a[0], a[1], a[2], b[1], b[2]],
            KnotVector::new(2, knots).unwrap(),
        )
    } else {
        (line(x).to_vec(), span(x[0], x[1]))
    };
    let mut points = Vec::new();
    for &x in &xs {
        for y in line(y) {
            points.push([x, y, 0.0]);
        }
    }
    let weights = rational.then(|| Net::new(xs.len(), 3, vec![1.0; points.len()]).unwrap());
    let net = net(f, xs.len(), 3, &points);
    Surface::from(NurbsSurface::new(ku, span(y[0], y[1]), net, weights).unwrap())
}

/// The circle of radius `r` about `c` in the frame's xy plane and the same circle as four
/// rational quadratic arcs, each with its range. The second's parameter is `0..4`.
fn circles(f: &Frame, c: [f64; 3], r: f64) -> [(Curve, Extent1d); 2] {
    let around = Frame::from_axes(at(f, c), *f.x(), *f.z()).unwrap();
    let circle = Circle::new(around, Length::from_mm(r), Sense::Forward).unwrap();
    let w = FRAC_1_SQRT_2;
    let square = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let points = square
        .iter()
        .map(|q| {
            let p = at(f, [c[0] + r * q[0], c[1] + r * q[1], c[2]]);
            [p.x, p.y, p.z]
        })
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    let knots = KnotVector::new(2, knots).unwrap();
    let nurbs = NurbsCurve::new(knots, points, Some(weights)).unwrap();
    [
        (Curve::from(circle), Extent1d::new(0.0, TAU).unwrap()),
        (
            Curve::Nurbs(Arc::new(nurbs)),
            Extent1d::new(0.0, 4.0).unwrap(),
        ),
    ]
}

/// The overlaps of `c` with `s`, and whether they are sampled. Nothing else may be found.
fn overlaps(c: &Curve, ce: &Extent1d, s: &Surface) -> (Vec<Extent1d>, bool) {
    let Surface::Nurbs(n) = s else {
        panic!("a NURBS patch")
    };
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    let mut budget = Budget::new(50_000_000);
    let (hits, sampled) =
        intersect_curve_ranged(c, ce, s, &n.domain(), res, &mut budget, &Stop::new()).unwrap();
    let t = hits
        .iter()
        .map(|h| match h {
            CurveSurfaceHit::Overlap { t } => *t,
            h => panic!("{h:?}"),
        })
        .collect();
    (t, sampled)
}

/// Asks the circle about `c` of radius `r` against each patch and judges the stretches: from
/// angle to angle about `c`, counter-clockwise, each end within `slack` of the truth along the
/// circle. A stretch across angle 0 is one, which the NURBS circle gives as two that touch
/// there.
fn judge(
    patch: impl Fn(&Frame, bool) -> Surface,
    c: [f64; 3],
    r: f64,
    want: &[[f64; 2]],
    slack: f64,
) {
    for f in &frames() {
        for rational in [false, true] {
            let s = patch(f, rational);
            for (curve, ce) in circles(f, c, r) {
                let (got, sampled) = overlaps(&curve, &ce, &s);
                let label = format!("rational {rational} {curve:?}: {got:?}");
                assert_eq!(sampled, !want.is_empty(), "{label}");
                let angle = |t: f64| {
                    let d = curve.point(t) - at(f, c);
                    fmath::atan2(d.dot(*f.y()), d.dot(*f.x()))
                };
                // [start, end] by angle, a NURBS circle's two pieces about its seam as one
                let mut runs: Vec<[f64; 2]> = got
                    .iter()
                    .map(|t| [angle(t.min()), angle(t.max())])
                    .collect();
                let split = matches!(curve, Curve::Nurbs(_))
                    && got.len() > 1
                    && got[0].min() == ce.min()
                    && got[got.len() - 1].max() == ce.max();
                if split {
                    let last = runs.pop().unwrap();
                    runs[0][0] = last[0];
                }
                assert_eq!(runs.len(), want.len(), "{label}");
                for w in want {
                    let off = |a: f64, b: f64| fmath::sin(0.5 * (a - b)).abs() * 2.0 * r;
                    let hit = runs
                        .iter()
                        .any(|g| off(g[0], w[0]) <= slack && off(g[1], w[1]) <= slack);
                    assert!(hit, "{w:?} in {runs:?} of {label}");
                }
            }
        }
    }
}

#[test]
fn one_stretch_ends_on_the_side_the_circle_passes() {
    // square to the side x = 3 at both ends
    judge(
        |f, q| plane(f, [0.0, 3.0], [0.0, 3.0], q, false),
        [3.0, 1.5, 0.0],
        1.0,
        &[[FRAC_PI_2, 3.0 * FRAC_PI_2]],
        1e-9,
    );
}

/// Both stretches are 0.12 of a turn of 6.28, shorter than the steps of a walk along the whole
/// circle, and one of them spans its seam.
#[test]
fn two_short_stretches_are_found_and_one_spans_the_seam() {
    let h = 0.06_f64;
    let a = fmath::asin(h);
    judge(
        |f, q| plane(f, [-2.0, 2.0], [-h, h], q, false),
        [0.0, 0.0, 0.0],
        1.0,
        &[[-a, a], [PI - a, PI + a]],
        1e-9,
    );
}

/// As a helical channel's floor rim on the floor beside it: the stretches start at the
/// circle's seam and at its middle.
#[test]
fn two_short_stretches_start_at_the_seam_and_at_the_middle() {
    let h = 0.128_f64;
    let a = fmath::asin(h);
    for f in &frames() {
        // x from -2 to 2 and y from 0 to h: the arcs from 0 to a and from pi - a to pi
        let s = plane(f, [-2.0, 2.0], [0.0, h], false, false);
        for (curve, ce) in circles(f, [0.0; 3], 1.0) {
            let (got, sampled) = overlaps(&curve, &ce, &s);
            assert!(sampled);
            assert_eq!(got.len(), 2, "{got:?}");
            assert_eq!(got[0].min(), ce.min());
            for (t, want) in [
                (got[0].max(), a),
                (got[1].min(), PI - a),
                (got[1].max(), PI),
            ] {
                let p = at(f, [fmath::cos(want), fmath::sin(want), 0.0]);
                assert!(curve.point(t).distance(p) <= 1e-9, "{t} {want} {got:?}");
            }
        }
    }
}

#[test]
fn a_stretch_ends_at_a_corner_of_the_patch() {
    // through (3, 3), where it passes x = 3 and touches y = 3
    judge(
        |f, q| plane(f, [0.0, 3.0], [0.0, 3.0], q, false),
        [3.0, 2.0, 0.0],
        1.0,
        &[[FRAC_PI_2, 3.0 * FRAC_PI_2]],
        1e-9,
    );
}

#[test]
fn a_crease_of_the_patch_does_not_part_a_stretch() {
    judge(
        |f, q| plane(f, [0.0, 3.0], [0.0, 3.0], q, true),
        [1.5, 3.0, 0.0],
        1.0,
        &[[PI, TAU]],
        1e-9,
    );
}

#[test]
fn a_circle_inside_the_patch_lies_on_it_all_round() {
    for f in &frames() {
        let s = plane(f, [0.0, 3.0], [0.0, 3.0], false, false);
        for (curve, ce) in circles(f, [1.5, 1.5, 0.0], 1.0) {
            assert_eq!(overlaps(&curve, &ce, &s), (vec![ce], true));
        }
    }
}

/// The gap decides: the same stretch just under the tolerance, nothing just over it. (A circle
/// level with the patch is proved off it in pieces as fine as its gap is near the tolerance:
/// at 1.001 a call takes seconds, so the test stands a little farther off, and asks that only of
/// the turned rational patch.)
#[test]
fn a_circle_beside_the_patch_lies_on_it_up_to_the_tolerance() {
    let patch = |f: &Frame, q| plane(f, [0.0, 3.0], [0.0, 3.0], q, false);
    let half = [[FRAC_PI_2, 3.0 * FRAC_PI_2]];
    for gap in [0.5 * TOL, 0.999 * TOL] {
        judge(patch, [3.0, 1.5, gap], 1.0, &half, 2.0 * TOL);
    }
    let f = &frames()[1];
    for (curve, ce) in circles(f, [3.0, 1.5, 1.05 * TOL], 1.0) {
        assert_eq!(overlaps(&curve, &ce, &patch(f, true)), (vec![], false));
    }
    // at it, in place, where the gap is the tolerance to the bit
    let f = &frames()[0];
    for (curve, ce) in circles(f, [3.0, 1.5, TOL], 1.0) {
        let (got, sampled) = overlaps(&curve, &ce, &patch(f, false));
        assert!(sampled);
        assert_eq!(got.len(), 1, "{got:?}");
    }
}

/// A section of a quarter of a cylinder of radius 2.
#[test]
fn a_circle_lies_on_a_curved_patch_over_its_quarter() {
    let quarter = |f: &Frame| {
        let w = FRAC_1_SQRT_2;
        let mut points = Vec::new();
        for q in [[2.0, 0.0], [2.0, 2.0], [0.0, 2.0]] {
            for z in [-1.0, 0.0, 1.0] {
                points.push([q[0], q[1], z]);
            }
        }
        let weights = Net::new(3, 3, vec![1.0, 1.0, 1.0, w, w, w, 1.0, 1.0, 1.0]).unwrap();
        let net = net(f, 3, 3, &points);
        Surface::from(
            NurbsSurface::new(span(0.0, 1.0), span(0.0, 1.0), net, Some(weights)).unwrap(),
        )
    };
    for f in &frames() {
        for (curve, ce) in circles(f, [0.0; 3], 2.0) {
            let (got, sampled) = overlaps(&curve, &ce, &quarter(f));
            assert!(sampled);
            assert_eq!(got.len(), 1, "{got:?}");
            let ends = [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0]].map(|p| at(f, p));
            for (t, p) in [got[0].min(), got[0].max()].into_iter().zip(ends) {
                assert!(curve.point(t).distance(p) <= 1e-9, "{t} {got:?}");
            }
        }
    }
}

/// The parabola `z = p(y)` in the plane `x = k`, over a patch whose parameters are the
/// coordinates: its feet run along one parameter line, so the box that holds them is as narrow
/// as rounding. It crosses the patch twice, or runs off over its side in the tangent plane, on
/// that line inside the patch and along the patch's own side. Every one was left undecided.
#[test]
fn a_curve_over_one_parameter_line_is_decided() {
    for f in &frames() {
        for (x, y, z, want) in [
            ([-1.0, 11.0], [-4.0, 6.0], [0.0, -6.0, 4.0], &[0.0, 3.0][..]),
            ([-1.0, 11.0], [-4.0, 0.0], [0.0, 0.0, 8.0], &[0.0]),
            ([0.0, 10.0], [-4.0, 0.0], [0.0, 0.0, 8.0], &[0.0]),
            ([0.0, 10.0], [-4.0, 0.0], [0.0, 0.0, 0.0], &[0.0]),
        ] {
            let patch = plane(f, x, y, false, false);
            for k in [0.0, 10.0, 7.3] {
                let points = [0, 1, 2]
                    .map(|i| at(f, [k, 2.0 * f64::from(i), z[i as usize]]))
                    .map(|p| [p.x, p.y, p.z]);
                let curve = NurbsCurve::new(span(0.0, 4.0), points.to_vec(), None).unwrap();
                let (hits, _) = intersect_curve_ranged(
                    &Curve::from(curve),
                    &Extent1d::new(0.0, 4.0).unwrap(),
                    &patch,
                    &Extent2d::from_bounds(x[0], y[0], x[1], y[1]).unwrap(),
                    Resolution::new(Length::from_mm(TOL)).unwrap(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{k} {y:?} {z:?}: {e:?}"));
                assert_eq!(hits.len(), want.len(), "{k} {y:?} {z:?}: {hits:?}");
                for (hit, &t) in hits.iter().zip(want) {
                    let got = match hit {
                        CurveSurfaceHit::Point { t, .. } => *t,
                        CurveSurfaceHit::Overlap { t: over } => {
                            assert!(over.length() <= 2.0 * TOL, "{over:?}");
                            over.min()
                        }
                    };
                    assert!((got - t).abs() <= 1e-9, "{k} {y:?} {z:?}: {hits:?}");
                }
            }
        }
    }
}

/// The full turn about the line `x = 2, y = 0.6` (along z) of the arc of the circle about
/// `(2, 0, 0)` of radius 1 in the plane `x = 2` that runs from `(2, 0.6, -0.8)` the long way
/// round to `(2, 0.6, 0.8)`: both ends on the axis, so the net closes across `u` (its first
/// and last rows the same numbers) and its `v` sides are poles. The shape of the SolidCraft
/// 23057 circle-round-a-bend revolve.
fn spindle() -> NurbsSurface<3> {
    let (h0, sweep) = (fmath::atan2(-0.8, 0.6), TAU - 2.0 * fmath::atan2(0.8, 0.6));
    let half = sweep / 6.0;
    let w = fmath::cos(half);
    // the profile in (y, z), three spans of equal angle, decreasing from h0
    let mut profile = Vec::new();
    for k in 0..7 {
        let a = h0 - half * k as f64;
        let r = if k % 2 == 1 { 1.0 / w } else { 1.0 };
        profile.push((
            [2.0, r * fmath::cos(a), r * fmath::sin(a)],
            if k % 2 == 1 { w } else { 1.0 },
        ));
    }
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..9 {
        let turn = FRAC_PI_2 * 0.5 * i as f64;
        let s = if i % 2 == 1 { 1.0 / FRAC_1_SQRT_2 } else { 1.0 };
        for &(p, pw) in &profile {
            let (dx, dy) = (p[0] - 2.0, p[1] - 0.6);
            let (c, sn) = (fmath::cos(turn), fmath::sin(turn));
            points.push([
                2.0 + s * (c * dx - sn * dy),
                0.6 + s * (sn * dx + c * dy),
                p[2],
            ]);
            weights.push(pw * if i % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 });
        }
    }
    let ku = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let kv = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
    NurbsSurface::new(
        KnotVector::new(2, ku).unwrap(),
        KnotVector::new(2, kv).unwrap(),
        Net::new(9, 7, points).unwrap(),
        Some(Net::new(9, 7, weights).unwrap()),
    )
    .unwrap()
}

/// PF1280: a circle lying along the first side (`u = 0`) of a net closed across `u`, asked
/// over a clip from that side, is dropped by the global foot onto the last side (`u = 1`, the
/// same points): the coincidence check reads the foot across the seam on the clip's side, so
/// the circle's stretch along the profile arc is found (Sampled) instead of left undecided.
#[test]
fn a_circle_along_the_seam_side_of_a_closed_net_lies_on_it() {
    let n = spindle();
    let s = Surface::from(n);
    let around = Frame::from_axes(
        Point3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let circle = Curve::from(Circle::new(around, Length::from_mm(1.0), Sense::Forward).unwrap());
    let ce = Extent1d::new(0.0, TAU).unwrap();
    let clip = Extent2d::from_bounds(0.0, 0.0, 0.22, 3.0).unwrap();
    let (hits, sampled) = intersect_curve_ranged(
        &circle,
        &ce,
        &s,
        &clip,
        Resolution::new(Length::from_mm(1e-5)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(sampled);
    // the circle's point at t is (2, -sin t, cos t): on the arc from t = pi + atan(3/4)
    // down through 0 and round to 2 pi - atan(3/4)
    let a = fmath::atan2(0.6, 0.8);
    let [CurveSurfaceHit::Overlap { t }] = hits[..] else {
        panic!("{hits:?}");
    };
    assert!((t.min() - (TAU - a)).abs() < 1e-4, "{t:?}");
    assert!((t.max() - (TAU + PI + a)).abs() < 1e-4, "{t:?}");
}

/// A line that touches a patch bulging towards it midway along both, where the search cuts the line
/// into halves, or beside there: one touch, at the line's nearest point to the patch, not midway
/// along the half it was read on (row PF12600: a bar's edge at a barrel's widest circle).
#[test]
fn a_touch_where_two_halves_of_the_line_meet_is_at_its_nearest_point() {
    let (wide, long, bend) = (5.0, 10.0, 26.0);
    // Height -v^2 / (2 bend) over v in [-long, long], along y; the middle row's height is its tangents' meeting.
    let h = long * long / (2.0 * bend);
    for f in frames() {
        let rows = [-wide, 0.0, wide].map(|x| [[x, -long, -h], [x, 0.0, h], [x, long, -h]]);
        let patch = net(&f, 3, 3, &rows.concat());
        let patch = NurbsSurface::new(span(-wide, wide), span(-long, long), patch, None).unwrap();
        let s = Surface::Nurbs(Arc::new(patch));
        let over = Extent2d::from_bounds(-wide, -long, wide, long).unwrap();
        for off in [0.0, 1e-12, 1e-9, 0.5 * TOL, -1e-12] {
            for (from, to) in [
                (-15.0, 15.0),
                (-10.0, 10.0),
                (-15.0, 11.0),
                (0.0, 15.0),
                (-15.0, 0.0),
            ] {
                let line = Line::new(at(&f, [0.3, 0.0, off]), f.y().as_vec()).unwrap();
                let ce = Extent1d::new(from, to).unwrap();
                let (hits, _) = intersect_curve_ranged(
                    &Curve::Line(line),
                    &ce,
                    &s,
                    &over,
                    Resolution::new(Length::from_mm(TOL)).unwrap(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let [CurveSurfaceHit::Point { t, contact, .. }] = hits[..] else {
                    panic!("{off} {from} {to}: {hits:?}");
                };
                assert_eq!(contact, Contact::Tangent, "{off} {from} {to}");
                assert!(t.abs() < 1e-6, "{off} {from} {to}: {t}");
            }
        }
    }
}

/// A line that touches a round wall on the line where two of its quarters meet, a double knot, is told
/// one touch there, as beside it: not a stretch along the wall as long as the tolerance allows (row
/// PF12600: a bar's edge at the joint of a barrel's quarters). The wall is a barrel of radius 18 about
/// `y` whose side bends at 26, two of its quarters.
#[test]
fn a_touch_on_the_joint_of_two_smooth_quarters_is_one_point() {
    let (long, bend) = (10.0, 26.0);
    let half = FRAC_1_SQRT_2;
    let c = f64::sqrt(bend * bend - long * long) / bend;
    // the side's arc over y in [-10, 10]: its end radius, its poles' and the middle one's weight
    let end = 18.0 - bend + bend * c;
    let mid = 18.0 - bend + bend / c;
    let side = [(end, -long, 1.0), (mid, 0.0, c), (end, long, 1.0)];
    // half a turn from x round by z to -x, the joint at z
    let turn = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, half),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, half),
        (-1.0, 0.0, 1.0),
    ];
    for f in frames() {
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for (x, z, w) in turn {
            for (r, y, q) in side {
                points.push([r * x, y, r * z]);
                weights.push(w * q);
            }
        }
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let wall = NurbsSurface::new(
            u,
            v,
            net(&f, 5, 3, &points),
            Some(Net::new(5, 3, weights).unwrap()),
        )
        .unwrap();
        let s = Surface::Nurbs(Arc::new(wall));
        let over = Extent2d::from_bounds(0.0, 0.0, 2.0, 1.0).unwrap();
        for off in [0.0, 1e-9, -1e-12, 0.5 * TOL, 0.9 * TOL] {
            for turned in [0.0, 1e-9, 0.1] {
                let (sin, cos) = (fmath::sin(turned), fmath::cos(turned));
                let r = 18.0 + off;
                let line = Line::new(at(&f, [r * sin, 0.0, r * cos]), f.y().as_vec()).unwrap();
                let ce = Extent1d::new(-10.0, 10.0).unwrap();
                let (hits, _) = intersect_curve_ranged(
                    &Curve::Line(line),
                    &ce,
                    &s,
                    &over,
                    Resolution::new(Length::from_mm(TOL)).unwrap(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let [CurveSurfaceHit::Point { t, contact, .. }] = hits[..] else {
                    panic!("{off} {turned}: {hits:?}");
                };
                assert_eq!(contact, Contact::Tangent, "{off} {turned}");
                assert!(t.abs() < 1e-6, "{off} {turned}: {t}");
            }
        }
    }
}

/// A wall flat for a way under the line, along the joint of its two smooth halves, and falling off at both
/// ends: the line lies on it all along the flat, however short, and is told so, not as one touch (the
/// review of row PF12600). Beside it the same wall round under the line, which it touches at a point.
#[test]
fn a_line_on_a_flat_way_along_a_joint_overlaps_it_there() {
    let long = 10.0;
    for f in frames() {
        for a in [0.01, 0.2, 1.0, 2.0, 4.0] {
            let inner = 0.5 * (long + a);
            // z = -max(0, |y| - a)^2 / 20
            let drop = -(long - a) * (long - a) / 20.0;
            let side = [
                (-long, drop),
                (-inner, 0.0),
                (0.0, 0.0),
                (inner, 0.0),
                (long, drop),
            ];
            let points: Vec<[f64; 3]> = [-2.0, -1.0, 0.0, 1.0, 2.0]
                .iter()
                .flat_map(|&x| side.map(|(y, z)| [x, y, z]))
                .collect();
            let u = KnotVector::new(2, vec![-2.0, -2.0, -2.0, 0.0, 0.0, 2.0, 2.0, 2.0]).unwrap();
            let v = KnotVector::new(2, vec![-long, -long, -long, -a, a, long, long, long]).unwrap();
            let wall = NurbsSurface::new(u, v, net(&f, 5, 5, &points), None).unwrap();
            let over = Extent2d::from_bounds(-2.0, -long, 2.0, long).unwrap();
            for way in [1.0, -1.0] {
                let line = Line::new(at(&f, [0.0; 3]), f.y().as_vec() * way).unwrap();
                let (hits, _) = intersect_curve_ranged(
                    &Curve::Line(line),
                    &Extent1d::new(-8.0, 8.0).unwrap(),
                    &Surface::Nurbs(Arc::new(wall.clone())),
                    &over,
                    Resolution::new(Length::from_mm(TOL)).unwrap(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let [CurveSurfaceHit::Overlap { t }] = hits[..] else {
                    panic!("flat to {a}, {way}: {hits:?}");
                };
                // off the wall by the tolerance at sqrt(20 TOL) past the flat
                let past = (20.0 * TOL).sqrt() + 1e-4;
                assert!(
                    t.min() <= -a + 1e-9 && t.min() >= -a - past,
                    "{a} {way}: {t:?}"
                );
                assert!(
                    t.max() >= a - 1e-9 && t.max() <= a + past,
                    "{a} {way}: {t:?}"
                );
            }
        }
    }
}

/// A line across the joint of a wall's two smooth halves, along its crest. Within the tolerance of a round wall
/// over less than the tolerance it is one touch, at the crest (row PF12536); on a flat way it overlaps the wall,
/// as nothing shows the wall to bend away there.
#[test]
fn a_line_across_a_joint_is_one_touch_only_where_the_wall_bends_away_in_one_place() {
    for f in frames() {
        // z = -max(0, |x| - a)^2 / 2, joined at x = 0
        let hits = |a: f64, off: f64, way: f64| {
            let long = 1.0;
            let inner = 0.5 * (long + a);
            let drop = -0.5 * (long - a) * (long - a);
            let (xs, ku) = if a > 0.0 {
                (
                    vec![(-long, drop), (-inner, 0.0), (-0.5 * a, 0.0), (0.0, 0.0)],
                    vec![-long, -long, -long, -a, 0.0, 0.0, a, long, long, long],
                )
            } else {
                (
                    vec![(-long, drop), (-0.5 * long, 0.0), (0.0, 0.0)],
                    vec![-long, -long, -long, 0.0, 0.0, long, long, long],
                )
            };
            let right = xs.iter().rev().skip(1).map(|&(x, z)| (-x, z));
            let row: Vec<(f64, f64)> = xs.iter().copied().chain(right).collect();
            let points: Vec<[f64; 3]> = row
                .iter()
                .flat_map(|&(x, z)| [-1.0, 1.0].map(|y| [x, y, z]))
                .collect();
            let u = KnotVector::new(2, ku).unwrap();
            let v = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
            let wall = NurbsSurface::new(u, v, net(&f, row.len(), 2, &points), None).unwrap();
            let line = Line::new(at(&f, [0.0, 0.1, off]), f.x().as_vec() * way).unwrap();
            intersect_curve_ranged(
                &Curve::Line(line),
                &Extent1d::new(-0.9, 0.8).unwrap(),
                &Surface::Nurbs(Arc::new(wall)),
                &Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap(),
                Resolution::new(Length::from_mm(TOL)).unwrap(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .0
        };
        for way in [1.0, -1.0] {
            // within the tolerance for 4e-7 either side
            let got = hits(0.0, TOL - 8e-14, way);
            let [CurveSurfaceHit::Point { t, contact, .. }] = got[..] else {
                panic!("round, {way}: {got:?}");
            };
            assert_eq!(contact, Contact::Tangent, "{way}");
            assert!(t.abs() < TOL, "{way}: {t}");
            // The same with 2e-9 of it flat under the line: nothing shows that to be one touch. Only in the frame
            // whose axes are the coordinates': turned, the points' rounding bends so short a span.
            if f.origin() != Point3::ORIGIN {
                continue;
            }
            let got = hits(1e-9, TOL - 8e-14, way);
            let [CurveSurfaceHit::Overlap { t }] = got[..] else {
                panic!("flat, {way}: {got:?}");
            };
            assert!(t.min() <= -1e-9 && 1e-9 <= t.max(), "{way}: {t:?}");
        }
    }
}
