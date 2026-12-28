// Written for solidcorex. Apache-2.0.
//! Tangent arcs in space (`arc_leaving`, `biarc`, `corner_setback`) and the arcs that follow a free
//! span (`fit_arcs`): the pin's unit tests of `cad_geom::arc_fit` on scx types. What the fit is
//! judged by is dense samples of both curves, which its own bound does not use.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]
// The closed forms the tests check against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_paths::{PathSeg, SpaceBezier, arc_leaving, biarc, corner_setback, fit_arcs};

const O: Point3 = Point3::ORIGIN;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

fn close(a: Point3, b: Point3) -> bool {
    a.distance(b) < 1e-9
}

fn along(a: Vec3, b: Vec3) -> bool {
    (a - b).length() < 1e-9
}

/// A right angle sets back one radius (tan 45), 60 degrees a third of root 3, 120 degrees root 3;
/// straight on and a corner on its neighbour give none, a fold back an infinite one.
#[test]
fn a_corner_sets_back_the_tangent_of_half_its_turn() {
    let at = p(10.0, 0.0, 0.0);
    let to = |x: f64, y: f64| corner_setback(O, at, at + Vec3::new(x, y, 0.0));
    let root = 3.0_f64.sqrt();
    assert!((to(0.0, 5.0).unwrap() - 1.0).abs() < 1e-15);
    assert!((to(0.5, 0.5 * root).unwrap() - root / 3.0).abs() < 1e-15);
    assert!((to(-0.5, 0.5 * root).unwrap() - root).abs() < 1e-14);
    assert_eq!(to(10.0, 0.0), None);
    assert_eq!(to(0.0, 0.0), None);
    assert_eq!(to(-5.0, 0.0), Some(f64::INFINITY));
}

/// Each biarc starts at its point along its direction, ends at the next along that one, and its
/// two pieces meet tangent, by their own ends and tangents.
#[test]
fn a_biarc_joins_tangent_and_ends_where_and_as_asked() {
    let (x, y, slant) = (UnitVec3::X, UnitVec3::Y, unit(1.0, 1.0, 0.0));
    let (b, c) = (p(10.0, 4.0, 1.0), p(12.0, 15.0, -3.0));
    for (p0, t0, p1, t1) in [
        (O, x, b, slant),
        (b, slant, c, y),
        (c, y, p(0.0, 20.0, 0.0), -x),
        // alike directions across the chord: an S
        (O, y, p(10.0, 0.0, 0.0), y),
    ] {
        let [first, second] = biarc(p0, t0, p1, t1).unwrap();
        let (leaves, at_joint) = first.tangents().unwrap();
        let (from_joint, arrives) = second.tangents().unwrap();
        assert!(close(first.start(), p0) && along(leaves, *t0), "{first:?}");
        assert!(close(first.end(), second.start()), "{first:?} {second:?}");
        assert!(along(at_joint, from_joint), "{first:?} {second:?}");
        assert!(close(second.end(), p1) && along(arrives, *t1), "{second:?}");
    }
}

/// Points on one circle, each along it: every arc of their biarcs lies on that circle.
#[test]
fn biarcs_through_points_on_a_circle_are_that_circle() {
    let on = |a: f64| {
        let (s, c) = fmath::sin_cos(a);
        (p(7.0 * c, 7.0 * s, 0.0), unit(-s, c, 0.0))
    };
    for (from, to) in [(0.0, 0.7), (0.7, 1.5), (1.5, 2.6)] {
        let ((p0, t0), (p1, t1)) = (on(from), on(to));
        let mut turned = 0.0;
        for piece in biarc(p0, t0, p1, t1).unwrap() {
            let PathSeg::Arc {
                a, centre, angle, ..
            } = piece
            else {
                panic!("{piece:?}")
            };
            assert!(close(centre, O) && (a.distance(centre) - 7.0).abs() < 1e-9);
            turned += angle;
        }
        assert!((turned - (to - from)).abs() < 1e-9);
    }
}

/// Straight on is two lines; alike directions leading back, or one point twice, have no biarc; a
/// point straight behind is a line.
#[test]
fn what_no_arc_joins_is_a_line_or_nothing() {
    let x = UnitVec3::X;
    let (half, end) = (p(5.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    assert_eq!(
        biarc(O, x, end, x),
        Some([
            PathSeg::Line { a: O, b: half },
            PathSeg::Line { a: half, b: end }
        ])
    );
    assert_eq!(biarc(O, -x, end, -x), None);
    assert_eq!(biarc(O, x, O, x), None);
    assert_eq!(biarc(O, x, p(f64::NAN, 0.0, 0.0), x), None);
    assert_eq!(arc_leaving(end, x, O), PathSeg::Line { a: end, b: O });
    assert_eq!(arc_leaving(end, x, end), PathSeg::Line { a: end, b: end });
    // a quarter circle: leaving along x from the origin, through (5, 5)
    let PathSeg::Arc {
        centre,
        axis,
        angle,
        ..
    } = arc_leaving(O, x, p(5.0, 5.0, 0.0))
    else {
        panic!()
    };
    assert!(close(centre, p(0.0, 5.0, 0.0)) && along(axis, Vec3::Z));
    assert!((angle - FRAC_PI_2).abs() < 1e-12, "{angle}");
}

/// The cubic that leaves and arrives as the helix of radius 50 and pitch 80 about z does at 0 and
/// 1.5 radians.
fn helix() -> SpaceBezier {
    let rise = 80.0 / TAU;
    let at = |s: f64| p(50.0 * fmath::cos(s), 50.0 * fmath::sin(s), rise * s);
    let way = |s: f64| Vec3::new(-50.0 * fmath::sin(s), 50.0 * fmath::cos(s), rise) * 0.5;
    SpaceBezier::cubic([at(0.0), at(0.0) + way(0.0), at(1.5) - way(1.5), at(1.5)]).unwrap()
}

/// How far `q` is from the nearest of the chords of `points`.
fn off(points: &[Point3], q: Point3) -> f64 {
    points
        .windows(2)
        .map(|w| {
            let d = w[1] - w[0];
            let t = (q - w[0]).dot(d) / d.dot(d).max(f64::MIN_POSITIVE);
            q.distance(w[0] + d * t.clamp(0.0, 1.0))
        })
        .fold(f64::INFINITY, f64::min)
}

/// A helix's turn, a twisted cubic, one with a doubled control point and a rational quintic are
/// each followed by arcs end to end, tangent, from the curve's start to its end, and within the
/// tolerance both ways. Ten times closer takes more pieces, about the cube root of ten times as
/// many.
#[test]
fn a_curve_in_space_is_followed_by_tangent_arcs_both_ways() {
    let twisted =
        |p1: Point3| SpaceBezier::cubic([O, p1, p(40.0, -20.0, 30.0), p(60.0, 0.0, 0.0)]).unwrap();
    let rational = SpaceBezier::weighted(&[
        (O, 1.0),
        (p(20.0, 5.0, 0.0), 2.0),
        (p(40.0, 40.0, 10.0), 0.7),
        (p(60.0, 40.0, 30.0), 1.5),
        (p(80.0, 10.0, 40.0), 1.0),
        (p(120.0, 0.0, 30.0), 0.5),
    ])
    .unwrap();
    for span in [helix(), twisted(p(20.0, 20.0, 10.0)), twisted(O), rational] {
        let counts = [1e-2, 1e-3].map(|tol| {
            let pieces = fit_arcs(&span, tol).unwrap();
            assert!(close(pieces[0].start(), span.start()), "{pieces:?}");
            assert!(close(pieces[pieces.len() - 1].end(), span.end()));
            for pair in pieces.windows(2) {
                let (ends, starts) = (pair[0].tangents().unwrap().1, pair[1].tangents().unwrap().0);
                assert!(close(pair[0].end(), pair[1].start()), "{pair:?}");
                assert!((ends - starts).length() < 1e-6, "{ends:?} {starts:?}");
            }
            let curve: Vec<Point3> = (0..=10_000)
                .map(|i| span.point(f64::from(i) / 10_000.0).unwrap())
                .collect();
            let mut arcs = vec![span.start()];
            for piece in &pieces {
                arcs.extend((1..=200).map(|i| piece.along(f64::from(i) / 200.0).unwrap().0));
            }
            // (a hundredth of the tolerance for the chords between the samples)
            for q in arcs.iter().step_by(41) {
                assert!(off(&curve, *q) <= 1.01 * tol, "{q:?} off the curve");
            }
            for q in curve.iter().step_by(97) {
                assert!(off(&arcs, *q) <= 1.01 * tol, "{q:?} off the arcs");
            }
            pieces.len()
        });
        assert!(
            counts[1] > counts[0] && counts[1] < 5 * counts[0],
            "{counts:?}"
        );
    }
}

/// The rational quadratic that is a quarter circle of radius 50 in a tilted plane is followed by
/// arcs of that circle; a straight cubic by one line.
#[test]
fn a_circle_and_a_line_are_followed_by_themselves() {
    let at = |a: f64, b: f64| p(0.6 * a, b, 0.8 * a);
    let quarter = SpaceBezier::weighted(&[
        (at(50.0, 0.0), 1.0),
        (at(50.0, 50.0), FRAC_1_SQRT_2),
        (at(0.0, 50.0), 1.0),
    ])
    .unwrap();
    let mut turned = 0.0;
    for piece in fit_arcs(&quarter, 1e-3).unwrap() {
        let PathSeg::Arc {
            a, centre, angle, ..
        } = piece
        else {
            panic!("{piece:?}")
        };
        assert!(close(centre, O) && (a.distance(O) - 50.0).abs() < 1e-9);
        turned += angle;
    }
    assert!((turned - FRAC_PI_2).abs() < 1e-9);
    let (a, b) = (p(1.0, 2.0, 3.0), p(10.0, -7.0, 21.0));
    let straight = SpaceBezier::cubic([a, a.lerp(b, 0.2), a.lerp(b, 0.7), b]).unwrap();
    assert_eq!(
        fit_arcs(&straight, 1e-3),
        Some(vec![PathSeg::Line { a, b }])
    );
}

/// A tolerance of none, and a span of no length, have no fit; a curve with a cusp is followed up to
/// it and back. No piece turns past half a turn.
#[test]
fn a_cusp_is_followed_and_nothing_is_refused() {
    for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(fit_arcs(&helix(), tol), None);
    }
    let point = SpaceBezier::cubic([p(1.0, 2.0, 3.0); 4]).unwrap();
    assert_eq!(fit_arcs(&point, 1e-3), None);
    // x = 10 t^2, y = 10 t^3 on -1..1, a cusp at its middle: controls from its polar form
    let third = -10.0 / 3.0;
    let cusp = SpaceBezier::cubic([
        p(10.0, -10.0, 0.0),
        p(third, 10.0, 0.0),
        p(third, -10.0, 0.0),
        p(10.0, 10.0, 0.0),
    ])
    .unwrap();
    let pieces = fit_arcs(&cusp, 1e-3).unwrap();
    assert!(close(pieces[0].start(), cusp.start()));
    assert!(close(pieces[pieces.len() - 1].end(), cusp.end()));
    let nearest = pieces
        .iter()
        .map(|s| s.end().distance(O))
        .fold(1.0, f64::min);
    assert!(nearest < 1e-3, "{nearest} from the cusp");
    for piece in &pieces {
        if let PathSeg::Arc { angle, .. } = piece {
            assert!(*angle <= PI);
        }
    }
}

/// Opposite directions along the chord have no biarc: one of its arcs would have no length, and
/// the other would run against the direction asked. A little off the chord they have one.
#[test]
fn opposite_directions_along_the_chord_have_no_biarc() {
    let x = UnitVec3::X;
    for end in [p(10.0, 0.0, 0.0), p(1e-3, 0.0, 0.0), p(1e5, 0.0, 0.0)] {
        assert_eq!(biarc(O, x, end, -x), None, "{end:?}");
        assert_eq!(biarc(O, -x, end, x), None, "{end:?}");
    }
    let end = p(10.0, 1.0, 0.0);
    let [first, second] = biarc(O, x, end, -x).unwrap();
    let ((leaves, _), (_, arrives)) = (first.tangents().unwrap(), second.tangents().unwrap());
    assert!(
        along(leaves, *x) && along(arrives, *-x),
        "{first:?} {second:?}"
    );
}

/// The same far from the origin, where the joint's coordinates round: no biarc either, along the
/// chord or off it by less than the rounding can hold. The shortest chord there still has one
/// between other directions.
#[test]
fn opposite_directions_far_from_the_origin_have_no_biarc() {
    for k in 1..200 {
        let k = f64::from(k);
        let from = p(1e4 + 0.37 * k, -7e3 + 0.11 * k, 5e3 - 0.23 * k);
        for size in [1e-3, 1.0, 10.0] {
            let end = from + *unit(k, 3.0, -2.0) * size;
            let u = (end - from).normalized().unwrap();
            assert_eq!(biarc(from, u, end, -u), None, "{k} {size}");
            assert_eq!(biarc(from, -u, end, u), None, "{k} {size}");
            let side = u.cross(Vec3::Z).normalized().unwrap();
            assert!(biarc(from, side, end, side).is_some(), "{k} {size}");
            assert!(biarc(from, side, end, -side).is_some(), "{k} {size}");
        }
    }
}

/// The joint falls on a point though the directions are not opposite, or a hair off opposite (the
/// pin's `biarc_refuses_collapsed_joint_and_keeps_semicircle`).
#[test]
fn a_joint_on_one_of_the_points_is_no_biarc() {
    let (x, y, end) = (UnitVec3::X, UnitVec3::Y, p(10.0, 0.0, 0.0));
    let nearly = unit(-1.0, 1e-12, 0.0);
    assert_eq!(biarc(O, x, end, nearly), None);
    assert_eq!(biarc(O, nearly, end, x), None);
    assert_eq!(biarc(O, y, p(10.0, -10.0, 0.0), x), None);
    assert_eq!(biarc(O, y, p(-10.0, 10.0, 0.0), x), None);
    // square to the chord they make a half circle
    let [first, second] = biarc(O, y, end, -y).unwrap();
    let ((leaves, joint), (on, arrives)) = (first.tangents().unwrap(), second.tangents().unwrap());
    assert!(close(first.start(), O) && close(first.end(), second.start()));
    assert!(close(second.end(), end) && along(leaves, *y));
    assert!(along(joint, on) && along(arrives, *-y));
}

/// An arc to a point a hair off straight ahead bends to that point's side by the closed radius, and
/// ends on it: `chord^2 / (2 off)`.
#[test]
fn an_arc_almost_straight_ends_on_its_point() {
    for k in 1..400 {
        let k = f64::from(k);
        let t = unit(fmath::sin(k), fmath::cos(1.7 * k), fmath::sin(2.3 * k));
        let side = t.cross(*unit(1.0, k, -3.0)).normalized().unwrap();
        for lean in [3e-9, 1e-8, 1e-7, 1e-5] {
            let end = O + *t * 10.0 + *side * (10.0 * lean);
            let arc = arc_leaving(O, t, end);
            let PathSeg::Arc { centre, angle, .. } = arc else {
                panic!("{k} {lean}: {arc:?}")
            };
            let radius = 5.0 / lean;
            assert!(
                (angle / (2.0 * lean) - 1.0).abs() < 1e-6,
                "{k} {lean}: {angle}"
            );
            let off = centre.distance(O + *side * radius);
            assert!(off < 1e-6 * radius, "{k} {lean}: {centre:?} {off}");
            assert!(arc.end().distance(end) < 1e-15 * radius, "{k} {lean}");
        }
    }
}

/// Far out a short leg can be less than one step of the joint's coordinates: stored, it has no
/// length or runs another way. There is no biarc then, either way round; with the same directions
/// over a chord whose short leg the coordinates do hold there is one, as asked.
#[test]
fn a_leg_the_coordinates_cannot_hold_is_no_biarc() {
    let (far, step) = (34_359_738_368.0, 1.0 / 131_072.0);
    let from = p(far, far, 0.0);
    assert!(from.x + step > from.x && from.x + step / 4.0 == from.x);
    let t = unit(1.0, 0.005, 0.0);
    for steps in [128.0, 1.0] {
        let to = p(far + steps * step, far, 0.0);
        for t in [t, -t] {
            assert_eq!(biarc(from, t, to, -t), None, "{steps}");
            assert_eq!(biarc(to, t, from, -t), None, "{steps}");
        }
    }
    let to = p(far + 8192.0, far, 0.0);
    for t in [t, -t] {
        for (a, b) in [(from, to), (to, from)] {
            let [first, second] = biarc(a, t, b, -t).unwrap();
            let ((leaves, joint), (on, arrives)) =
                (first.tangents().unwrap(), second.tangents().unwrap());
            let as_asked = |is: Vec3, asked: Vec3| (is - asked).length() < 1e-5;
            assert!(first.start() == a && as_asked(leaves, *t), "{first:?}");
            assert!(as_asked(joint, on), "{first:?} {second:?}");
            assert!(second.end().distance(b) < 1e-4, "{second:?}");
            assert!(as_asked(arrives, *-t), "{second:?}");
        }
    }
}
