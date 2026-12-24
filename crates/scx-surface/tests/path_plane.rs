// Written for solidcorex. Apache-2.0.
//! A path against a plane (PF6342): a meeting at a joint once, two real ones near it twice.
//!
//! The plane is `x = c`. Every polyline's meetings follow by hand from its corners' `x`: a leg
//! whose ends stand on the two sides crosses once, where its `x` is linear. Each case runs both
//! ways round, at `c = 0` and moved to `c = 2000`, as lines and as degree-one NURBS curves.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::ptr_arg,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Contact, CurveSurfaceHit, MeetBy, PathPlaneMeet, PathPoint, Plane, Surface, SurfaceError,
    intersect_curve, path_plane_meets,
};

const Z: f64 = 1e-5;

fn plane(c: f64) -> Plane {
    Plane::new(Frame::new(Point3::new(c, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap())
}

fn meets(pieces: &[(Curve, Extent1d)], c: f64) -> Vec<PathPlaneMeet> {
    let refs: Vec<(&Curve, Extent1d)> = pieces.iter().map(|(k, e)| (k, *e)).collect();
    path_plane_meets(
        &refs,
        &plane(c),
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn points(found: &[PathPlaneMeet]) -> Vec<PathPoint> {
    found
        .iter()
        .filter_map(|m| match m {
            PathPlaneMeet::Point(p) => Some(*p),
            PathPlaneMeet::Overlap { .. } => None,
        })
        .collect()
}

fn unit() -> Extent1d {
    Extent1d::new(0.0, 1.0).unwrap()
}

/// The polyline through `corners` moved by `c` along x, each leg over `[0, 1]`.
fn legs(corners: &[[f64; 2]], c: f64, nurbs: bool) -> Vec<(Curve, Extent1d)> {
    let at = |p: [f64; 2]| Point3::new(p[0] + c, p[1], 0.0);
    corners
        .windows(2)
        .map(|w| {
            let line: Curve = Line::new(at(w[0]), at(w[1]) - at(w[0])).unwrap().into();
            let curve = if nurbs {
                Curve::Nurbs(Arc::new(line.nurbs_over(unit()).unwrap()))
            } else {
                line
            };
            (curve, unit())
        })
        .collect()
}

/// The polyline's points are at the heights `ys`, in order, with `contacts`, and `lying` of its
/// legs lie in the plane: both ways round, at both places, in both forms.
fn polyline(corners: &[[f64; 2]], wanted: &[(f64, Contact)], lying: usize) {
    for c in [0.0, 2000.0] {
        for back in [false, true] {
            for nurbs in [false, true] {
                let mut corners = corners.to_vec();
                let mut wanted = wanted.to_vec();
                if back {
                    corners.reverse();
                    wanted.reverse();
                }
                let path = legs(&corners, c, nurbs);
                let found = meets(&path, c);
                let label = format!("c {c}, back {back}, nurbs {nurbs}: {found:#?}");
                let points = points(&found);
                assert_eq!(points.len(), wanted.len(), "{label}");
                assert_eq!(found.len() - points.len(), lying, "{label}");
                for (p, (y, contact)) in points.iter().zip(wanted) {
                    // The corners' rounding in x, carried along the leg.
                    let (a, b) = (corners[p.piece], corners[p.piece + 1]);
                    let slope = ((b[1] - a[1]) / (b[0] - a[0])).abs().max(1.0);
                    let off = 1e-13 + 8.0 * f64::EPSILON * (c + 1.0) * slope;
                    assert!((p.point.y - y).abs() <= off, "y {y}, {label}");
                    assert_eq!(p.contact, contact, "{label}");
                    let on = path[p.piece].0.point(p.t);
                    assert_eq!(on, p.point, "{label}");
                }
            }
        }
    }
}

use Contact::{Crossing, Tangent};

#[test]
fn a_straight_path_cut_near_the_plane_crosses_it_once_at_the_root() {
    let on = |x: f64| [x, 2.0 * x];
    for cuts in [
        vec![0.0],
        vec![-4e-6],
        vec![4e-6],
        vec![-4e-6, 0.0],
        vec![-2e-6, 2e-6],
        vec![-4e-6, -2e-6, 0.0],
        vec![-0.5, 0.25],
    ] {
        let mut corners = vec![on(-1.0)];
        corners.extend(cuts.into_iter().map(on));
        corners.push(on(1.0));
        polyline(&corners, &[(0.0, Crossing)], 0);
    }
}

#[test]
fn a_shallow_path_cut_far_from_its_root_crosses_at_the_root() {
    // 1e-6 of x for 1 of y: the cut at y = -4 is 4e-6 short of the plane.
    let on = |y: f64| [1e-6 * y, y];
    polyline(&[on(-50.0), on(-4.0), on(50.0)], &[(0.0, Crossing)], 0);
}

#[test]
fn a_corner_past_the_plane_keeps_both_its_roots() {
    for d in [1.0 / 262144.0, 1.0 / 524288.0, 1e-3] {
        polyline(
            &[[d - 1.0, -2.0], [d, 0.0], [d - 1.0, 2.0]],
            &[(-2.0 * d, Crossing), (2.0 * d, Crossing)],
            0,
        );
    }
}

#[test]
fn a_corner_on_the_plane_or_just_short_of_it_is_one_touch() {
    for d in [0.0, -4e-6, -9e-6] {
        polyline(
            &[[d - 1.0, -2.0], [d, 0.0], [d - 1.0, 2.0]],
            &[(0.0, Tangent)],
            0,
        );
    }
    polyline(&[[-1.0, -2.0], [-2e-5, 0.0], [-1.0, 2.0]], &[], 0);
}

/// Legs smaller than the zone that cross back: three crossings through, four back to the first
/// side, also with one of them at a joint.
#[test]
fn small_legs_that_cross_back_keep_every_crossing() {
    let (a, b) = ([4e-6, 0.0], [-4e-6, 1e-6]);
    let y1 = 4e-6 / (1.0 + 4e-6);
    let y3 = 1e-6 + 4e-6 / (1.0 + 4e-6);
    let through = [(-y1, Crossing), (5e-7, Crossing), (y3, Crossing)];
    let first = [-1.0, -1.0];
    let last = [1.0, 1.0 + 1e-6];
    polyline(&[first, a, b, last], &through, 0);
    polyline(&[first, a, [0.0, 5e-7], b, last], &through, 0);

    let e = [4e-6, 2e-6];
    let back = [
        (-y1, Crossing),
        (5e-7, Crossing),
        (1.5e-6, Crossing),
        (2e-6 + y1, Crossing),
    ];
    let home = [-1.0, 1.0 + 2e-6];
    polyline(&[first, a, b, e, home], &back, 0);
    polyline(
        &[first, a, [0.0, 5e-7], b, [0.0, 1.5e-6], e, home],
        &back,
        0,
    );
}

#[test]
fn a_leg_lying_in_the_plane_is_not_stepped_across() {
    let ends = |middle: &[[f64; 2]]| {
        let mut all = vec![[-3.0 * Z, 0.0]];
        all.extend_from_slice(middle);
        all.push([3.0 * Z, 114.0]);
        all
    };
    let wanted = [(6.0, Crossing), (108.0, Crossing)];
    let (a, b) = ([0.5 * Z, 7.0], [-0.5 * Z, 107.0]);
    polyline(&ends(&[a, b]), &wanted, 1);
    polyline(&ends(&[a, [0.0, 57.0], b]), &wanted, 2);
    polyline(
        &ends(&[a, [0.25 * Z, 32.0], [-0.2 * Z, 87.0], b]),
        &wanted,
        3,
    );
}

/// `x = Z (0.25 + 1.25 t)`: an open end within the zone, the other out of it.
#[test]
fn an_open_end_within_the_zone_is_one_meeting() {
    polyline(&[[0.25 * Z, 0.0], [1.5 * Z, 10.0]], &[(0.0, Crossing)], 0);
    // The same line cut within the zone is the same line.
    polyline(
        &[[0.25 * Z, 0.0], [0.875 * Z, 5.0], [1.5 * Z, 10.0]],
        &[(0.0, Crossing)],
        0,
    );
    // A first leg that lies in the zone whole, a second that leaves it from a corner.
    polyline(
        &[[0.25 * Z, 0.0], [0.5 * Z, 5.0], [1.5 * Z, 10.0]],
        &[(5.0, Crossing)],
        1,
    );
    // It starts within the zone on one side and passes through: the root alone, cut or not.
    polyline(&[[-4e-6, -8e-6], [1.0, 2.0]], &[(0.0, Crossing)], 0);
    polyline(
        &[[-4e-6, -8e-6], [0.0, 0.0], [1.0, 2.0]],
        &[(0.0, Crossing)],
        0,
    );
}

#[test]
fn a_path_that_comes_back_beside_its_first_crossing_keeps_both() {
    let corners = [
        [-1.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 8e-6 + 0.5],
    ];
    polyline(&corners, &[(0.0, Crossing), (1.0, Crossing)], 0);
    let near = [[-1.0, 0.0], [1.0, 0.0], [1.0, 8e-6], [-1.0, 8e-6]];
    polyline(&near, &[(0.0, Crossing), (8e-6, Crossing)], 0);
}

/// A closed triangle whose first and last legs meet at a corner `d` past the plane.
#[test]
fn the_joint_that_closes_a_path_is_a_joint() {
    let tri = |d: f64| [[d, 0.0], [d - 1.0, 2.0], [d - 1.0, -2.0], [d, 0.0]];
    for d in [0.0, -4e-6] {
        polyline(&tri(d), &[(0.0, Tangent)], 0);
    }
    let d = 1.0 / 524288.0;
    polyline(&tri(d), &[(2.0 * d, Crossing), (-2.0 * d, Crossing)], 0);
    // Straight through the plane at the seam.
    let square = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [0.0, 0.0],
    ];
    for c in [0.0, 2000.0] {
        for nurbs in [false, true] {
            let found = points(&meets(&legs(&square, c, nurbs), c));
            assert_eq!(found.len(), 2, "{found:?}");
            assert!(found.iter().all(|p| p.contact == Crossing), "{found:?}");
            assert!(found[0].point.y.abs() < 1e-9 && (found[1].point.y - 1.0).abs() < 1e-9);
        }
    }
}

#[test]
fn curves_that_do_not_join_are_read_apart() {
    let mut path = legs(&[[-1.0, 0.0], [-4e-6, 0.0]], 0.0, false);
    path.extend(legs(&[[-4e-6, 1e-3], [-1.0, 1e-3]], 0.0, false));
    let found = points(&meets(&path, 0.0));
    assert_eq!(found.len(), 2, "{found:?}");
    assert!(found.iter().all(|p| p.by == MeetBy::End));
    assert_eq!(found[0].reaches, [false, true]);
    assert_eq!(found[1].reaches, [true, false]);
}

/// The circle of radius 30 about `(-30 + d, 0)`, its start turned to the angle `seam`, cut at
/// `cuts` (turns from the seam).
fn rim(d: f64, c: f64, seam: f64, cuts: &[f64], sense: Sense) -> Vec<(Curve, Extent1d)> {
    let x = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
    let frame = Frame::new(Point3::new(c + d - 30.0, 0.0, 0.0), Vec3::Z, x).unwrap();
    let curve: Curve = Circle::new(frame, Length::from_mm(30.0), sense)
        .unwrap()
        .into();
    cuts.windows(2)
        .map(|w| {
            (
                curve.clone(),
                Extent1d::new(w[0] * TAU, w[1] * TAU).unwrap(),
            )
        })
        .collect()
}

/// A rim that touches the plane, or passes it by less than the zone, is one touch wherever it
/// is cut; one that passes it deeper crosses twice, at `y = +-sqrt(2 r d - d^2)`.
#[test]
fn a_circle_reads_the_same_wherever_it_is_cut() {
    for c in [0.0, 2000.0] {
        for sense in [Sense::Forward, Sense::Reversed] {
            for seam in [0.0, 1e-9, 1e-5, 3e-4, -3e-4, 0.6131, PI] {
                for cuts in [&[0.0, 1.0][..], &[0.0, 0.5, 1.0], &[0.0, 0.01, 0.3, 1.0]] {
                    for d in [0.0, 1e-8, 4e-6, -4e-6] {
                        let found = points(&meets(&rim(d, c, seam, cuts, sense), c));
                        let label = format!("d {d}, c {c}, seam {seam}, {cuts:?}: {found:?}");
                        assert_eq!(found.len(), 1, "{label}");
                        assert_eq!(found[0].contact, Tangent, "{label}");
                        assert!(found[0].point.y.abs() < 1e-3, "{label}");
                    }
                    let d = 2e-5;
                    let found = points(&meets(&rim(d, c, seam, cuts, sense), c));
                    let label = format!("d {d}, c {c}, seam {seam}, {cuts:?}: {found:?}");
                    assert_eq!(found.len(), 2, "{label}");
                    let y = (60.0 * d - d * d).sqrt();
                    for p in &found {
                        assert_eq!(p.contact, Crossing, "{label}");
                        assert!((p.point.y.abs() - y).abs() < 1e-6, "{label}");
                    }
                    assert!(found[0].point.y * found[1].point.y < 0.0, "{label}");
                }
            }
        }
    }
}

/// Two arcs that meet in a corner past the plane cross it twice, at their roots and not at the
/// corner their runs end in.
#[test]
fn a_corner_of_two_arcs_keeps_both_roots() {
    let d = 1.0 / 524288.0;
    // Radius 10 about (d - 10 cos a, +-10 sin a): both through (d, 0), leaving the plane.
    let a = 0.5_f64;
    let arc = |up: f64| {
        let centre = Point3::new(d - 10.0 * fmath::cos(a), up * 10.0 * fmath::sin(a), 0.0);
        let x = Point3::new(d, 0.0, 0.0) - centre;
        let frame = Frame::new(centre, Vec3::Z * -up, x).unwrap();
        let c: Curve = Circle::new(frame, Length::from_mm(10.0), Sense::Forward)
            .unwrap()
            .into();
        c
    };
    // `up` = 1 leaves the corner downward, so the path comes up along its reverse.
    let first = Circle::new(
        Frame::new(
            Point3::new(d - 10.0 * fmath::cos(a), 10.0 * fmath::sin(a), 0.0),
            Vec3::Z,
            Point3::new(d, 0.0, 0.0)
                - Point3::new(d - 10.0 * fmath::cos(a), 10.0 * fmath::sin(a), 0.0),
        )
        .unwrap(),
        Length::from_mm(10.0),
        Sense::Forward,
    )
    .unwrap()
    .into();
    let path = [
        (first, Extent1d::new(-0.5, 0.0).unwrap()),
        (arc(-1.0), Extent1d::new(0.0, 0.5).unwrap()),
    ];
    let found = points(&meets(&path, 0.0));
    assert_eq!(found.len(), 2, "{found:?}");
    for p in &found {
        assert_eq!((p.by, p.contact), (MeetBy::Root, Crossing), "{found:?}");
        assert!(p.point.x.abs() < 1e-12, "{found:?}");
        assert!(p.point.y.abs() > 1e-7, "{found:?}");
    }
}

/// One curve whose ends are off the plane is read as `intersect_curve` reads it.
#[test]
fn one_curve_off_the_plane_at_its_ends_is_the_curve_surface_solve() {
    for (from, to) in [(-0.3, 0.4), (-1.0, 0.1), (0.5, 2.0)] {
        for d in [0.0, 4e-6, 2e-5, 1.0, -4e-6, -1.0] {
            let (curve, _) = rim(d, 0.0, 0.0, &[0.0, 1.0], Sense::Forward).remove(0);
            let e = Extent1d::new(from, to).unwrap();
            let solved = intersect_curve(
                &curve,
                &e,
                &Surface::Plane(plane(0.0)),
                &Extent2d::from_bounds(-1e3, -1e3, 1e3, 1e3).unwrap(),
                Resolution::DEFAULT,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let solved: Vec<(f64, Contact)> = solved
                .iter()
                .map(|h| match h {
                    CurveSurfaceHit::Point { t, contact, .. } => (*t, *contact),
                    CurveSurfaceHit::Overlap { .. } => panic!("{h:?}"),
                })
                .collect();
            let found: Vec<(f64, Contact)> = points(&meets(&[(curve, e)], 0.0))
                .iter()
                .map(|p| (p.t, p.contact))
                .collect();
            assert_eq!(found, solved, "{from}..{to}, d {d}");
        }
    }
}

/// An arc that starts past the plane by less than the zone crosses it at its root, at
/// `cos t = 1 - d / 30`; one that starts short of the plane by as little meets it at its start.
#[test]
fn an_arc_that_starts_past_the_plane_crosses_at_its_root() {
    let d = 4e-6;
    for sense in [Sense::Forward, Sense::Reversed] {
        let mut path = rim(d, 0.0, 0.0, &[0.0, 0.25], sense);
        let found = points(&meets(&path, 0.0));
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!((found[0].by, found[0].contact), (MeetBy::Root, Crossing));
        assert!((found[0].point.y.abs() - (60.0 * d - d * d).sqrt()).abs() < 1e-9);
        path = rim(-d, 0.0, 0.0, &[0.0, 0.25], sense);
        let found = points(&meets(&path, 0.0));
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!((found[0].t, found[0].by), (0.0, MeetBy::End), "{found:?}");
    }
}

#[test]
fn a_refusal_names_the_curve_and_no_path_meets_nothing() {
    assert!(meets(&[], 0.0).is_empty());
    let path = legs(&[[-1.0, 0.0], [0.5, 0.0], [1.0, 0.0]], 0.0, false);
    let refs: Vec<(&Curve, Extent1d)> = path.iter().map(|(k, e)| (k, *e)).collect();
    let refused = path_plane_meets(
        &refs,
        &plane(0.0),
        Resolution::DEFAULT,
        &mut Budget::new(3),
        &Stop::new(),
    )
    .unwrap_err();
    assert_eq!(refused.piece, 1);
    assert!(matches!(refused.source, SurfaceError::Exhausted(_)));
}

/// The arc of the circle of radius `r` about `centre` from the angle `from`, turned by `sweep`,
/// its parameter from `t0`.
fn arc(centre: [f64; 2], r: f64, from: f64, sweep: f64, t0: f64, c: f64) -> (Curve, Extent1d) {
    let start = from - t0 * sweep.signum();
    let x = Vec3::new(fmath::cos(start), fmath::sin(start), 0.0);
    let frame = Frame::new(Point3::new(centre[0] + c, centre[1], 0.0), Vec3::Z, x).unwrap();
    let sense = if sweep > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let curve = Circle::new(frame, Length::from_mm(r), sense)
        .unwrap()
        .into();
    (curve, Extent1d::new(t0, t0 + sweep.abs()).unwrap())
}

/// An arc run on into a line, the joint `e` off the plane: one crossing, wherever the arc's
/// parameter starts.
#[test]
fn an_arc_into_a_line_crosses_once() {
    for c in [0.0, 2000.0] {
        for t0 in [0.0, 10.0] {
            for e in [-4e-6, -1e-9, 0.0, 1e-9, 4e-6] {
                let mut path = vec![arc([e, -1.0], 1.0, PI, -0.5 * PI, t0, c)];
                path.extend(legs(&[[e, 0.0], [1.0, 0.0]], c, false));
                let found = points(&meets(&path, c));
                assert_eq!(found.len(), 1, "e {e}, t0 {t0}: {found:?}");
                assert_eq!(found[0].contact, Crossing, "{found:?}");
                assert!((found[0].point.x - c).abs() < 1e-9, "e {e}: {found:?}");
                assert!(found[0].point.y.abs() < 1e-9, "e {e}: {found:?}");
            }
        }
    }
}

/// An arc and a line meeting in a corner `d` past the plane: the arc's root is a hair before
/// its end, at `y = sqrt(1 - d^2) - 1`, the line's at `y = 2 d`.
#[test]
fn an_arc_and_a_line_in_a_corner_past_the_plane_keep_both_roots() {
    for (d, wanted) in [(1.0 / 262144.0, 2), (1.0 / 524288.0, 2), (0.0, 1)] {
        let mut path = vec![arc([d, -1.0], 1.0, PI, -0.5 * PI, 0.0, 0.0)];
        path.extend(legs(&[[d, 0.0], [d - 1.0, 2.0]], 0.0, false));
        let found = points(&meets(&path, 0.0));
        assert_eq!(found.len(), wanted, "d {d}: {found:?}");
        assert!(found[0].point.y.abs() < 1e-9, "d {d}: {found:?}");
        assert!(
            (found[wanted - 1].point.y - 2.0 * d).abs() < 1e-9,
            "{found:?}"
        );
        for p in &found {
            assert!(p.point.x.abs() < 1e-12, "d {d}: {found:?}");
        }
    }
}

/// A half circle of radius 2e-6 between two lines: it crosses at its top, the lines at its
/// centre, one before it and one after it.
#[test]
fn an_arc_smaller_than_the_zone_keeps_its_own_crossing() {
    let r = 2e-6;
    let mut path = legs(&[[-1.0, 0.0], [r, 0.0]], 0.0, false);
    path.push(arc([0.0, 0.0], r, 0.0, PI, 0.0, 0.0));
    path.extend(legs(&[[-r, 0.0], [1.0, 0.0]], 0.0, false));
    let found = points(&meets(&path, 0.0));
    let ys: Vec<f64> = found.iter().map(|p| p.point.y).collect();
    assert_eq!(found.len(), 3, "{found:?}");
    for (y, wanted) in ys.iter().zip([0.0, r, 0.0]) {
        assert!((y - wanted).abs() < 1e-12, "{found:?}");
    }
    assert!(found.iter().all(|p| p.contact == Crossing), "{found:?}");
}

/// A cubic into a line, the joint `e` off the plane.
#[test]
fn a_cubic_into_a_line_crosses_once() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    for e in [-4e-6, 0.0, 4e-6] {
        let poles = [[e - 1.0, -1.0], [e - 0.6, -1.0], [e - 0.2, -0.2], [e, 0.0]];
        let poles = poles.map(|p| [p[0], p[1], 0.0]).to_vec();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let cubic = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
        let mut path = vec![(cubic, unit())];
        path.extend(legs(&[[e, 0.0], [1.0, 0.0]], 0.0, false));
        let found = points(&meets(&path, 0.0));
        assert_eq!(found.len(), 1, "e {e}: {found:?}");
        assert_eq!(found[0].contact, Crossing, "{found:?}");
        assert!(found[0].point.x.abs() < 1e-9, "e {e}: {found:?}");
    }
}

/// A small leg within the zone between two long ones: through the plane once, or back from it
/// as one touch.
#[test]
fn a_small_leg_within_the_zone_is_a_place_on_the_path() {
    polyline(
        &[[-1.0, 0.0], [-3e-6, 0.0], [3e-6, 1e-6], [1.0, 1e-6]],
        &[(5e-7, Crossing)],
        0,
    );
    polyline(
        &[[-1.0, 0.0], [-3e-6, 0.0], [-2e-6, 1e-6], [-1.0, 2.0]],
        &[(1e-6, Tangent)],
        0,
    );
}

/// A path that starts in the zone and one that starts there, leaves and comes back.
#[test]
fn an_open_start_in_the_zone_and_a_crossing_apart_are_two() {
    for e in [-1e-6, 1e-6] {
        polyline(&[[-4e-6, 0.0], [e, 0.0], [1.0, 0.0]], &[(0.0, Crossing)], 0);
    }
    let wanted = [(0.0, Crossing), (3.0, Crossing)];
    polyline(&[[-4e-6, 0.0], [-1.0, 2.0], [1.0, 4.0]], &wanted, 0);
    polyline(&[[0.0, 0.0], [-1.0, 2.0], [1.0, 4.0]], &wanted, 0);
}

/// A rim cut in halves where it crosses the plane, at a joint and at the one that closes it.
#[test]
fn a_rim_cut_where_it_crosses_the_plane_crosses_twice() {
    for sense in [Sense::Forward, Sense::Reversed] {
        for c in [0.0, 2000.0] {
            let found = points(&meets(&rim(30.0, c, 0.5 * PI, &[0.0, 0.5, 1.0], sense), c));
            assert_eq!(found.len(), 2, "{found:?}");
            for (p, y) in found.iter().zip([30.0, -30.0]) {
                assert!((p.point.y - y).abs() < 1e-9, "{found:?}");
                assert_eq!(p.contact, Crossing, "{found:?}");
            }
        }
    }
}

/// The leg across the plane between two long ones, `length` long: up to the zone it is a place
/// on the path and its crossing a point, past it the leg lies in the plane and its neighbours'
/// roots stand on either side. So do two legs that are together that long.
#[test]
fn legs_are_a_place_up_to_the_zone_and_lie_in_the_plane_past_it() {
    // The corners 3e-6 past the plane on its two sides, the leg `h` high between them.
    let a = 3e-6;
    let height = |length: f64| (length * length - 4.0 * a * a).sqrt();
    // The long legs' height above the corner where they cross: slope 1.
    let up = a;
    for (length, place) in [
        (0.7 * Z, true),
        (0.99 * Z, true),
        (1.01 * Z, false),
        (2.0 * Z, false),
    ] {
        let h = height(length);
        let corners = [[a - 1.0, -1.0], [a, 0.0], [-a, h], [1.0 - a, h + 1.0]];
        let halves = [
            corners[0],
            corners[1],
            [0.0, 0.5 * h],
            corners[2],
            corners[3],
        ];
        let (first, last) = ((-up, Crossing), (h + up, Crossing));
        if place {
            let wanted = [first, (0.5 * h, Crossing), last];
            polyline(&corners, &wanted, 0);
            polyline(&halves, &wanted, 0);
        } else {
            polyline(&corners, &[first, last], 1);
            polyline(&halves, &[first, last], 2);
        }
    }
}

/// Two real roots closer than the zone are two, down to where rounding hides them: either side
/// of a corner, and on two legs that no small leg joins.
#[test]
fn a_second_root_within_the_zone_of_the_first_is_kept() {
    for d in [2e-6, 1e-7, 1e-8, 2e-9] {
        polyline(
            &[[d - 1.0, -2.0], [d, 0.0], [d - 1.0, 2.0]],
            &[(-2.0 * d, Crossing), (2.0 * d, Crossing)],
            0,
        );
        polyline(
            &[[-1.0, 0.0], [1.0, 0.0], [1.0, d], [-1.0, d]],
            &[(0.0, Crossing), (d, Crossing)],
            0,
        );
    }
}

/// The meetings are in the path's order, by curve and then by `t`; one at the joint that closes
/// the path is told at its start and so comes first, on one closed curve too.
#[test]
fn a_meeting_at_the_seam_comes_first() {
    let ordered = |found: &[PathPoint]| {
        found
            .windows(2)
            .all(|w| (w[0].piece, w[0].t) < (w[1].piece, w[1].t))
    };
    let square = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [0.0, 0.0],
    ];
    for c in [0.0, 2000.0] {
        let found = points(&meets(&legs(&square, c, false), c));
        assert!(ordered(&found), "{found:?}");
        let seam = found[0];
        assert_eq!((seam.piece, seam.t, seam.by), (0, 0.0, MeetBy::Joint));
        assert_eq!(seam.reaches, [true, false]);
        for cuts in [&[0.0, 1.0][..], &[0.0, 0.5, 1.0]] {
            // Across the plane at the seam and half a turn on; then a touch at the seam.
            for sense in [Sense::Forward, Sense::Reversed] {
                let found = points(&meets(&rim(30.0, c, 0.5 * PI, cuts, sense), c));
                assert_eq!(found.len(), 2, "{found:?}");
                assert!(ordered(&found), "{found:?}");
                assert_eq!((found[0].piece, found[0].t), (0, 0.0), "{found:?}");
                let found = points(&meets(&rim(0.0, c, 0.0, cuts, sense), c));
                assert_eq!(found.len(), 1, "{found:?}");
                assert_eq!((found[0].piece, found[0].t), (0, 0.0), "{found:?}");
            }
        }
        // One closed NURBS curve, its seam on the plane.
        let (circle, turn) = rim(30.0, c, 0.5 * PI, &[0.0, 1.0], Sense::Forward).remove(0);
        let closed = Curve::Nurbs(Arc::new(circle.nurbs_over(turn).unwrap()));
        let found = points(&meets(&[(closed, turn)], c));
        assert_eq!(found.len(), 2, "{found:?}");
        assert_eq!(found[0].t, turn.min(), "{found:?}");
    }
}

/// The path's direction is the curves': an arc turned the other way, over a rising extent, gives
/// the same points in the other order.
#[test]
fn a_curve_run_backwards_is_the_curve_so_directed() {
    let ahead = arc([0.0, 0.0], 5.0, 0.25 * PI, 1.5 * PI, 0.0, 0.0);
    let back = arc([0.0, 0.0], 5.0, 1.75 * PI, -1.5 * PI, 0.0, 0.0);
    let ys = |path: &[(Curve, Extent1d)]| -> Vec<f64> {
        points(&meets(path, 0.0))
            .iter()
            .map(|p| p.point.y)
            .collect()
    };
    for (found, wanted) in [(ys(&[ahead]), [5.0, -5.0]), (ys(&[back]), [-5.0, 5.0])] {
        assert_eq!(found.len(), 2);
        assert!(
            found.iter().zip(wanted).all(|(y, w)| (y - w).abs() < 1e-9),
            "{found:?}"
        );
    }
}

/// A curve of no length, between others or alone, and a path that is one point.
#[test]
fn a_curve_of_no_length_is_answered() {
    let still = |x: f64, nurbs: bool| {
        let (line, _) = legs(&[[x, 0.0], [x + 1.0, 0.0]], 0.0, nurbs).remove(0);
        (line, Extent1d::new(0.0, 0.0).unwrap())
    };
    for nurbs in [false, true] {
        assert!(meets(&[still(-1.0, nurbs)], 0.0).is_empty());
        for x in [0.0, 4e-6] {
            for path in [
                vec![still(x, nurbs)],
                vec![still(x, nurbs), still(x, nurbs)],
            ] {
                let found = meets(&path, 0.0);
                assert_eq!(found.len(), 1, "{found:?}");
                assert_eq!(points(&found).len(), 1, "{found:?}");
            }
            let mut path = legs(&[[-1.0, 0.0], [x, 0.0]], 0.0, nurbs);
            path.push(still(x, nurbs));
            path.extend(legs(&[[x, 0.0], [1.0, 0.0]], 0.0, nurbs));
            let found = meets(&path, 0.0);
            assert_eq!(found.len(), 1, "{found:?}");
            assert!(points(&found)[0].point.x.abs() < 1e-15, "{found:?}");
            assert_eq!(points(&found)[0].contact, Crossing);
        }
    }
    // A path no longer than the zone, crossing within it.
    polyline(
        &[[-2e-6, 0.0], [1e-6, 3e-6], [2e-6, 4e-6]],
        &[(2e-6, Crossing)],
        0,
    );
}

/// Every path of up to four corners at `x` -4e-6, 0 or 4e-6 between two long legs, no two on
/// the plane in a row. By hand: a crossing where a leg's ends stand on the two sides, one
/// meeting at a corner on the plane, a crossing or a touch by the corners beside it, and where
/// there is none of these one touch.
#[test]
fn every_short_zigzag_meets_the_plane_where_its_corners_say() {
    let xs = [-4e-6, 0.0, 4e-6];
    let mut tried = 0;
    for n in 1..=4_u32 {
        for code in 0..3_usize.pow(n) {
            for (from, to) in [(-1.0, -1.0), (-1.0, 1.0)] {
                let mut corners = vec![[from, -1.0]];
                corners.extend((0..n).map(|k| {
                    let x = xs[code / 3_usize.pow(k) % 3];
                    [x, f64::from(k) * 1e-6]
                }));
                corners.push([to, 1.0]);
                if corners.windows(2).any(|w| w[0][0] == 0.0 && w[1][0] == 0.0) {
                    continue;
                }
                let mut wanted = Vec::new();
                for (k, w) in corners.windows(2).enumerate() {
                    let ([a, ya], [b, yb]) = (w[0], w[1]);
                    if a * b < 0.0 {
                        wanted.push((ya + (yb - ya) * a / (a - b), Crossing));
                    } else if b == 0.0 {
                        let through = a * corners[k + 2][0] < 0.0;
                        wanted.push((yb, if through { Crossing } else { Tangent }));
                    }
                }
                if wanted.is_empty() {
                    // Several corners as near: which one stands for them is not asked here.
                    for c in [0.0, 2000.0] {
                        for nurbs in [false, true] {
                            let found = points(&meets(&legs(&corners, c, nurbs), c));
                            assert_eq!(found.len(), 1, "{corners:?}: {found:?}");
                            assert_eq!(found[0].contact, Tangent, "{corners:?}: {found:?}");
                        }
                    }
                } else {
                    polyline(&corners, &wanted, 0);
                }
                tried += 1;
            }
        }
    }
    assert_eq!(tried, 2 * (3 + 8 + 22 + 60));
}

/// The degree-one spline through `corners` moved by `c`, its knots the corners' places.
fn spline(corners: &[[f64; 2]], c: f64) -> Vec<(Curve, Extent1d)> {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let n = corners.len() - 1;
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(|k| k as f64));
    knots.push(n as f64);
    let poles = corners.iter().map(|p| [p[0] + c, p[1], 0.0]).collect();
    let knots = KnotVector::new(1, knots).unwrap();
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
    vec![(curve, Extent1d::new(0.0, n as f64).unwrap())]
}

/// [`polyline`], and one degree-one spline through the same corners says the same.
fn polyline_and_spline(corners: &[[f64; 2]], wanted: &[(f64, Contact)], lying: usize) {
    polyline(corners, wanted, lying);
    for c in [0.0, 2000.0] {
        for back in [false, true] {
            let (mut corners, mut wanted) = (corners.to_vec(), wanted.to_vec());
            if back {
                corners.reverse();
                wanted.reverse();
            }
            let found = meets(&spline(&corners, c), c);
            let label = format!("c {c}, back {back}: {found:#?}");
            let points = points(&found);
            assert_eq!(points.len(), wanted.len(), "{label}");
            // Legs that lie in the plane in a row are one part of the one curve.
            assert_eq!(found.len() - points.len(), lying.min(1), "{label}");
            for (p, (y, contact)) in points.iter().zip(wanted) {
                let (a, b) = (corners[p.t as usize], corners[p.t as usize + 1]);
                let slope = ((b[1] - a[1]) / (b[0] - a[0])).abs().max(1.0);
                let off = 1e-13 + 16.0 * f64::EPSILON * (c + 1.0) * slope;
                assert!((p.point.y - y).abs() <= off, "y {y}, {label}");
                assert_eq!(p.contact, contact, "{label}");
            }
        }
    }
}

/// Review 1222pR, 1. A corner of 5e-7 rad past the plane: the roots stand 20 either side of it.
#[test]
fn a_corner_however_flat_keeps_both_its_roots() {
    polyline_and_spline(
        &[[2.0 * Z, -100.0], [-0.5 * Z, 0.0], [2.0 * Z, 100.0]],
        &[(-20.0, Crossing), (20.0, Crossing)],
        0,
    );
    // Within 1e-8 rad.
    polyline_and_spline(
        &[[2.0 * Z, -5000.0], [-0.5 * Z, 0.0], [2.0 * Z, 5000.0]],
        &[(-1000.0, Crossing), (1000.0, Crossing)],
        0,
    );
}

/// Review 1222pR, 1. A spline's own corner is a corner as a joint of two curves is.
#[test]
fn a_corner_within_one_curve_reads_as_one_at_a_joint() {
    let y = 0.4 * Z / (1.0 + 0.4 * Z);
    polyline_and_spline(
        &[[1.0, -1.0], [-0.4 * Z, 0.0], [1.0, 1.0]],
        &[(-y, Crossing), (y, Crossing)],
        0,
    );
    for d in [0.0, 4e-6] {
        polyline_and_spline(&[[1.0, -1.0], [d, 0.0], [1.0, 1.0]], &[(0.0, Tangent)], 0);
    }
}

/// Review 1222pR, 2. Three corners in the plane, 0.9 of the zone across, turned about the
/// plane's normal: one place whichever way they lie, cut or not; 1.1 across lies in the plane.
#[test]
fn a_place_is_as_small_whichever_way_it_lies() {
    for turn in [0.0, 0.25 * PI, 0.3, 1.0, 0.5 * PI] {
        let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
        for (size, place) in [(1.0, true), (1.1 / 0.9, false)] {
            for cut in [false, true] {
                for nurbs in [false, true] {
                    let mut corners = vec![[-0.45, 0.0], [0.0, 0.5], [0.45, 0.0]];
                    if cut {
                        corners.insert(1, [-0.225, 0.25]);
                    }
                    let at = |p: [f64; 2]| {
                        let (y, z) = (p[0] * size * Z, p[1] * size * Z);
                        Point3::new(0.0, y * cos - z * sin, y * sin + z * cos)
                    };
                    let path: Vec<(Curve, Extent1d)> = corners
                        .windows(2)
                        .map(|w| {
                            let line: Curve =
                                Line::new(at(w[0]), at(w[1]) - at(w[0])).unwrap().into();
                            let curve = if nurbs {
                                Curve::Nurbs(Arc::new(line.nurbs_over(unit()).unwrap()))
                            } else {
                                line
                            };
                            (curve, unit())
                        })
                        .collect();
                    let found = meets(&path, 0.0);
                    let label = format!("turn {turn}, {size}, cut {cut}: {found:?}");
                    if place {
                        assert_eq!((found.len(), points(&found).len()), (1, 1), "{label}");
                    } else {
                        assert_eq!(
                            (found.len(), points(&found).len()),
                            (path.len(), 0),
                            "{label}"
                        );
                    }
                }
            }
        }
    }
}

/// A half circle in the plane is a place up to a diameter of the zone, whichever way it lies.
#[test]
fn an_arc_in_the_plane_is_a_place_up_to_the_zone_across() {
    for turn in [0.0, 0.25 * PI, 1.0] {
        for (across, place) in [(0.99, true), (1.01, false)] {
            let x = Vec3::new(0.0, fmath::cos(turn), fmath::sin(turn));
            let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, x).unwrap();
            let radius = Length::from_mm(0.5 * across * Z);
            let arc: Curve = Circle::new(frame, radius, Sense::Forward).unwrap().into();
            let half = Extent1d::new(0.0, PI).unwrap();
            let halves = [(0.0, 0.4 * PI), (0.4 * PI, PI)]
                .map(|(a, b)| (arc.clone(), Extent1d::new(a, b).unwrap()));
            for path in [vec![(arc.clone(), half)], halves.to_vec()] {
                let found = meets(&path, 0.0);
                let overlaps = found.len() - points(&found).len();
                let wanted = if place { 0 } else { path.len() };
                assert_eq!(overlaps, wanted, "turn {turn}, {across}: {found:?}");
            }
        }
    }
}

/// Review 1222pR, 3. A line at the zone's angle and a touching rim, cut into pieces that stay in
/// the zone over a length: they read as the line and the rim do.
#[test]
fn a_cut_within_the_zone_makes_no_overlap() {
    let on = |y: f64| [Z * y, y];
    for cuts in [
        vec![],
        vec![-0.5, 0.5],
        vec![-0.5, -0.2, 0.3, 0.5],
        vec![0.0],
    ] {
        let mut corners = vec![on(-2.0)];
        corners.extend(cuts.into_iter().map(on));
        corners.push(on(2.0));
        polyline_and_spline(&corners, &[(0.0, Crossing)], 0);
    }
    let a = 1e-4 / TAU;
    for c in [0.0, 2000.0] {
        for sense in [Sense::Forward, Sense::Reversed] {
            for d in [0.0, 4e-6, -4e-6] {
                for cuts in [
                    &[-0.5, -a, a, 0.5][..],
                    &[-0.5, -a, 0.0, a, 0.5],
                    &[-0.5, -a, -0.5 * a, 0.1 * a, a, 0.5],
                    &[-a, a, 1.0 - a],
                ] {
                    let path = rim(d, c, 0.0, cuts, sense);
                    let splines: Vec<(Curve, Extent1d)> = path
                        .iter()
                        .map(|(k, e)| (Curve::Nurbs(Arc::new(k.nurbs_over(*e).unwrap())), *e))
                        .collect();
                    for path in [path, splines] {
                        let found = meets(&path, c);
                        let label = format!("d {d}, c {c}, {sense:?}, {cuts:?}: {found:?}");
                        assert_eq!((found.len(), points(&found).len()), (1, 1), "{label}");
                        let p = points(&found)[0];
                        assert_eq!(p.contact, Tangent, "{label}");
                        assert!(p.point.y.abs() < 1e-3, "{label}");
                    }
                }
            }
        }
    }
}

/// A side that lies in the plane between two rounds stays an overlap, though the path runs on
/// into it smoothly: it is another curve than they are, on the plane or in the zone beside it.
#[test]
fn a_side_between_two_rounds_lies_in_the_plane() {
    for c in [0.0, 2000.0] {
        for x in [0.0, 4e-6, -4e-6] {
            for nurbs in [false, true] {
                for cuts in [vec![0.0, 50.0], vec![0.0, 20.0, 50.0]] {
                    let sides: Vec<[f64; 2]> = cuts.iter().map(|y| [x, *y]).collect();
                    // Wherever the rounds' own parameters start.
                    for t0 in [0.0, 0.7, 2.1, -5.3] {
                        let mut path = vec![arc([x - 5.0, 0.0], 5.0, -0.5 * PI, 0.5 * PI, t0, c)];
                        path.extend(legs(&sides, c, nurbs));
                        path.push(arc([x - 5.0, 50.0], 5.0, 0.0, 0.5 * PI, t0, c));
                        let found = meets(&path, c);
                        let overlaps = found.len() - points(&found).len();
                        assert_eq!(overlaps, cuts.len() - 1, "x {x}, c {c}, {t0}: {found:?}");
                    }
                }
            }
        }
    }
}

/// The bottom of a slot with drafted walls, 30 between round ends of radius 10, against a wall's plane, and
/// a side of 18 run into by an ellipse of 2.002 by 2.0006 at any place of its turn, against the plane
/// through the side: the side lies in it, and the rounds do not hide that.
#[test]
fn a_side_lies_in_the_plane_wherever_on_its_turn_a_round_ends() {
    let lies = |path: &[(Curve, Extent1d)], side: usize, o: Point3, n: Vec3| {
        let found = meets_plane(path, o, n);
        let whole = path[side].1;
        let lying: Vec<bool> = found
            .iter()
            .filter_map(|m| match m {
                PathPlaneMeet::Overlap { piece, t } => Some(*piece == side && *t == whole),
                PathPlaneMeet::Point(_) => None,
            })
            .collect();
        assert_eq!(lying, [true], "{path:?}: {found:?}");
        // The rounds are read apart from it: each ends on the plane, where the side does.
        let ends = [whole.min(), whole.max()].map(|t| path[side].0.point(t));
        for p in points(&found) {
            let apart = ends.map(|e| p.point.distance(e));
            assert!(apart[0].min(apart[1]) < Z, "{path:?}: {found:?}");
        }
    };
    for t0 in [0.0, 0.7, 0.5 * PI, 2.1, -1.5 * PI, -5.3] {
        for c in [0.0, 2000.0] {
            let slot = [
                arc([-10.0, 0.0], 10.0, -PI, PI, t0, c),
                legs(&[[0.0, 0.0], [0.0, 30.0]], c, false).remove(0),
                arc([-10.0, 30.0], 10.0, 0.0, PI, t0, c),
                legs(&[[-20.0, 30.0], [-20.0, 0.0]], c, false).remove(0),
            ];
            for lean in [0.0, 5_f64.to_radians(), -5_f64.to_radians()] {
                let n = Vec3::new(fmath::cos(lean), 0.0, fmath::sin(lean));
                lies(&slot, 1, Point3::new(c, 0.0, 0.0), n);
            }
            let frame = Frame::new(Point3::new(c, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let (a, b) = (Length::from_mm(2.002), Length::from_mm(2.0006));
            let round: Curve = Ellipse::new(frame, a, b, Sense::Forward).unwrap().into();
            let over = Extent1d::new(t0, t0 + 0.5 * PI).unwrap();
            let end = round.point(over.max());
            let t = over.max();
            let ahead = Vec3::new(-2.002 * fmath::sin(t), 2.0006 * fmath::cos(t), 0.0);
            let side: Curve = Line::new(end, ahead * 9.0).unwrap().into();
            let path = [(round, over), (side, unit())];
            lies(&path, 1, end, ahead.cross(Vec3::Z));
            let back: Vec<(Curve, Extent1d)> = path
                .iter()
                .rev()
                .map(|(k, e)| (k.reversed(), Extent1d::new(-e.max(), -e.min()).unwrap()))
                .collect();
            lies(&back, 0, end, ahead.cross(Vec3::Z));
        }
    }
}

/// A side of 7.25 past a corner, run into almost smoothly (2e-10 rad) by a round's fitted edge that starts
/// 4e-11 beside the side's end, as a rolled round's rail does: the side lies in the plane.
#[test]
fn a_side_lies_in_the_plane_beside_a_fitted_edge_with_a_gap() {
    for c in [0.0, 2000.0] {
        let line = |a: [f64; 2], b: [f64; 2]| {
            let at = |p: [f64; 2]| Point3::new(p[0] + c, p[1], 4e-11);
            let line = Line::new(at(a), at(b) - at(a)).unwrap();
            (Curve::from(line), unit())
        };
        let poles = [[0.0, 7.25], [-2e-11, 7.35], [-0.003, 7.45], [-0.01, 7.55]];
        let edge = planar(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &poles, c);
        let path = vec![
            line([10.0, 0.0], [0.0, 0.0]),
            line([0.0, 0.0], [0.0, 7.25]),
            (edge, unit()),
        ];
        let back: Vec<(Curve, Extent1d)> = path
            .iter()
            .rev()
            .map(|(k, e)| (k.reversed(), Extent1d::new(-e.max(), -e.min()).unwrap()))
            .collect();
        for path in [path, back] {
            let whole = path[1].1;
            let found = meets(&path, c);
            let lying: Vec<&PathPlaneMeet> = found
                .iter()
                .filter(|m| matches!(m, PathPlaneMeet::Overlap { .. }))
                .collect();
            assert!(
                matches!(lying[..], [PathPlaneMeet::Overlap { piece: 1, t }] if *t == whole),
                "c {c}: {found:?}"
            );
        }
    }
}

/// Review 1222mQ and 1222pR: the leg from y = 7 to 107 lies in the plane, a joint's or a
/// spline's own; the roots at 6 and 108 stand on either side.
#[test]
fn a_lying_leg_of_one_spline_is_a_separator_too() {
    polyline_and_spline(
        &[
            [-3.0 * Z, 0.0],
            [0.5 * Z, 7.0],
            [-0.5 * Z, 107.0],
            [3.0 * Z, 114.0],
        ],
        &[(6.0, Crossing), (108.0, Crossing)],
        1,
    );
}

/// Review 1222pR, 4. A joint with a gap whose first end is out of the zone is told as the other:
/// its curve, its parameter, its point and what that curve reaches.
#[test]
fn a_joint_is_told_at_the_end_within_the_zone() {
    let out = [[2.0 * Z, -1.0], [1.25 * Z, 0.0]];
    let near = [[0.5 * Z, 0.0], [2.0 * Z, 1.0]];
    let turned = |p: [[f64; 2]; 2]| [p[1], p[0]];
    for c in [0.0, 2000.0] {
        for nurbs in [false, true] {
            let path = |a: [[f64; 2]; 2], b: [[f64; 2]; 2]| {
                let mut path = legs(&a, c, nurbs);
                path.extend(legs(&b, c, nurbs));
                path
            };
            // The joint within the path, then the same where the path closes, each both ways.
            let far = [[2.0 * Z, 1.0], [2.0 * Z, -1.0]];
            let mut closing = path(near, far);
            closing.extend(legs(&out, c, nurbs));
            let mut closing_back = path(turned(out), turned(far));
            closing_back.extend(legs(&turned(near), c, nurbs));
            for (path, piece, t) in [
                (path(out, near), 1, 0.0),
                (path(turned(near), turned(out)), 0, 1.0),
                (closing, 0, 0.0),
                (closing_back, 2, 1.0),
            ] {
                let found = points(&meets(&path, c));
                assert_eq!(found.len(), 1, "{found:?}");
                let p = found[0];
                assert_eq!((p.piece, p.t, p.by), (piece, t, MeetBy::Joint), "{found:?}");
                assert_eq!(p.contact, Tangent, "{found:?}");
                assert_eq!(p.reaches, [t == 0.0, t == 1.0], "{found:?}");
                assert!((p.point.x - c - 0.5 * Z).abs() < 1e-12, "{found:?}");
            }
        }
    }
}

/// A chamfer so short that rounding hides its two corners, 1e-4 long at x = 2000, between two
/// long legs 5e-7 rad apart: the legs' own directions tell the corner between them, and their roots
/// stand 20 either side of it.
#[test]
fn a_chamfer_that_rounding_hides_does_not_hide_the_corner() {
    let h = 5e-5;
    let slope = 0.025 * Z;
    let corners = [
        [slope * 80.0, -100.0],
        [slope * -20.0, -h],
        [slope * -20.0, h],
        [slope * 80.0, 100.0],
    ];
    for nurbs in [false, true] {
        let found = points(&meets(&legs(&corners, 2000.0, nurbs), 2000.0));
        assert_eq!(found.len(), 2, "{found:?}");
        // The corners' rounding in x, over the legs' slope.
        let off = h + 8.0 * f64::EPSILON * 2001.0 / slope;
        for (p, y) in found.iter().zip([-20.0, 20.0]) {
            assert_eq!(p.contact, Crossing, "{found:?}");
            assert!((p.point.y - y).abs() < off, "{found:?}");
        }
    }
}

/// Many small legs to and fro across the plane in one run: every crossing kept, in work that
/// grows as the legs do.
#[test]
fn many_small_legs_keep_every_crossing() {
    let n = 2000_u32;
    let mut corners = vec![[-1.0, -1.0]];
    corners.extend((0..n).map(|k| {
        let x = if k % 2 == 0 { 4e-6 } else { -4e-6 };
        [x, f64::from(k) * 1e-9]
    }));
    corners.push([-1.0, 1.0]);
    for nurbs in [false, true] {
        let found = points(&meets(&legs(&corners, 0.0, nurbs), 0.0));
        assert_eq!(found.len(), n as usize, "{:?}", found.len());
        assert!(found.iter().all(|p| p.contact == Crossing));
    }
}

/// `x = 4 Z s (s^2 - 0.16)` over `s` in `[-1, 1]`: three roots in the zone, its turns 0.1 Z off
/// the plane. It goes from one side to the other, so it crosses, once.
#[test]
fn a_curve_that_wavers_through_the_plane_crosses_it() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let x = [-3.36, 4.0 + 0.64 / 3.0, -4.0 - 0.64 / 3.0, 3.36];
    let poles = (0..4).map(|k| [x[k] * Z, k as f64, 0.0]).collect();
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let cubic = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
    for cuts in [&[0.0, 1.0][..], &[0.0, 0.45, 0.5, 1.0]] {
        let path: Vec<(Curve, Extent1d)> = cuts
            .windows(2)
            .map(|w| (cubic.clone(), Extent1d::new(w[0], w[1]).unwrap()))
            .collect();
        let found = meets(&path, 0.0);
        assert_eq!((found.len(), points(&found).len()), (1, 1), "{found:?}");
        assert_eq!(points(&found)[0].contact, Crossing, "{found:?}");
        assert!((points(&found)[0].point.y - 1.5).abs() < 1e-6, "{found:?}");
    }
}

/// [`path_plane_meets`] against the plane through `o` square to `n`.
fn meets_plane(path: &[(Curve, Extent1d)], o: Point3, n: Vec3) -> Vec<PathPlaneMeet> {
    let refs: Vec<(&Curve, Extent1d)> = path.iter().map(|(k, e)| (k, *e)).collect();
    let plane = Plane::new(Frame::new(o, n, Vec3::Z).unwrap());
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    path_plane_meets(&refs, &plane, Resolution::DEFAULT, &mut budget, &stop).unwrap()
}

/// Review 1222tP, 1. What the path does 4e8 away takes nothing from two roots 40 apart: a leg run
/// on to there, or a piece of its own there, along the plane or on a plane turned by 45 degrees.
#[test]
fn a_remote_leg_leaves_the_roots_beside_it_alone() {
    let v = [[2.0 * Z, -100.0], [-0.5 * Z, 0.0], [2.0 * Z, 100.0]];
    let wanted = [(-20.0, Crossing), (20.0, Crossing)];
    polyline_and_spline(&[v[0], v[1], v[2], [1.0, 4e8]], &wanted, 0);
    polyline_and_spline(&[[1.0, -4e8], v[0], v[1], v[2], [1.0, 4e8]], &wanted, 0);
    for turn in [0.0, 0.25 * PI] {
        let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
        for nurbs in [false, true] {
            for back in [false, true] {
                for apart in [false, true] {
                    let mut runs = if apart {
                        vec![v.to_vec(), vec![[1.0, 4e8], [2.0, 4e8]]]
                    } else {
                        vec![vec![v[0], v[1], v[2], [1.0, 4e8]]]
                    };
                    if back {
                        runs.reverse();
                        for r in &mut runs {
                            r.reverse();
                        }
                    }
                    let turned = |p: &[f64; 2]| [p[0] * cos - p[1] * sin, p[0] * sin + p[1] * cos];
                    let path: Vec<(Curve, Extent1d)> = runs
                        .iter()
                        .flat_map(|r| legs(&r.iter().map(turned).collect::<Vec<_>>(), 0.0, nurbs))
                        .collect();
                    let n = Vec3::new(cos, sin, 0.0);
                    let found = meets_plane(&path, Point3::new(0.0, 0.0, 0.0), n);
                    let label = format!("{turn}, {nurbs}, {back}, {apart}: {found:#?}");
                    let points = points(&found);
                    assert_eq!((found.len(), points.len()), (2, 2), "{label}");
                    for (p, y) in points.iter().zip([-20.0, 20.0]) {
                        let y = if back { -y } else { y };
                        let along = p.point.y * cos - p.point.x * sin;
                        assert!((along - y).abs() < 1e-6, "{label}");
                        assert_eq!(p.contact, Crossing, "{label}");
                    }
                }
            }
        }
    }
}

/// At 2e8 the corner 0.5 Z past the plane is within the rounding of its own coordinates, while
/// the roots beside it are 40 apart: whether the path crosses twice or touches is not told.
#[test]
fn a_corner_on_a_side_that_rounding_hides_is_undecided() {
    let c = 2e8;
    let v = [[2.0 * Z, -100.0], [-0.5 * Z, 0.0], [2.0 * Z, 100.0]];
    let whole = spline(&v, c);
    for path in [legs(&v, c, false), legs(&v, c, true), whole] {
        let refs: Vec<(&Curve, Extent1d)> = path.iter().map(|(k, e)| (k, *e)).collect();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let refused = path_plane_meets(&refs, &plane(c), Resolution::DEFAULT, &mut budget, &stop)
            .unwrap_err();
        assert!(
            matches!(refused.source, SurfaceError::Undecided { .. }),
            "{refused:?}"
        );
    }
}

/// A NURBS curve in the plane z = 0 through poles `(x, y)`, `x` in zones from `c`.
fn planar(degree: usize, knots: &[f64], poles: &[[f64; 2]], c: f64) -> Curve {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let poles = poles.iter().map(|p| [p[0] * Z + c, p[1], 0.0]).collect();
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
}

/// The curve over the parts between `cuts`.
fn parts_of(curve: &Curve, cuts: &[f64]) -> Vec<(Curve, Extent1d)> {
    cuts.windows(2)
        .map(|w| (curve.clone(), Extent1d::new(w[0], w[1]).unwrap()))
        .collect()
}

/// What the meetings say of the path however it is cut: where it lies in the plane, by `y`, parts
/// that follow on as one; and its points by `y` and contact.
type Said = (Vec<[f64; 2]>, Vec<(f64, Contact)>);

fn said(path: &[(Curve, Extent1d)], c: f64) -> Said {
    let (mut lying, mut at): Said = (Vec::new(), Vec::new());
    for m in meets(path, c) {
        match m {
            PathPlaneMeet::Point(p) => at.push((p.point.y, p.contact)),
            PathPlaneMeet::Overlap { piece, t } => {
                let y = |t: f64| path[piece].0.point(t).y;
                let (a, b) = (y(t.min()), y(t.max()));
                match lying.last_mut() {
                    Some(last) if (last[1] - a).abs() < 1e-9 => last[1] = b,
                    _ => lying.push([a, b]),
                }
            }
        }
    }
    (lying, at)
}

/// The overlaps' ends agree within 1e-9, the points within `off`.
fn same(a: &Said, b: &Said, off: f64) -> bool {
    let ends = |s: &Said| -> Vec<f64> { s.0.iter().flatten().copied().collect() };
    a.0.len() == b.0.len()
        && a.1.len() == b.1.len()
        && ends(a)
            .iter()
            .zip(ends(b))
            .all(|(x, y)| (x - y).abs() < 1e-9)
        && a.1
            .iter()
            .zip(&b.1)
            .all(|(x, y)| (x.0 - y.0).abs() < off && x.1 == y.1)
}

fn turned_back(poles: &[[f64; 2]]) -> Vec<[f64; 2]> {
    poles.iter().rev().copied().collect()
}

/// Review 1222tP, 2. x/Z = 0.5 + y/4, with 4 y^2 more past y = 0, is a straight leg of 1 in the
/// zone and a bend out of it: one spline, that spline cut at its knot and elsewhere, and its two
/// spans as nets of their own all say so, both ways.
#[test]
fn a_spline_reads_the_same_whole_and_cut_at_a_curvature_jump() {
    let knots = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
    let one = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let poles = [[0.25, -1.0], [0.375, -0.5], [0.625, 0.5], [4.75, 1.0]];
    let nets = [
        vec![poles[0], poles[1], [0.5, 0.0]],
        vec![[0.5, 0.0], poles[2], poles[3]],
    ];
    for c in [0.0, 2000.0] {
        for back in [false, true] {
            let (poles, nets) = if back {
                let nets = [turned_back(&nets[1]), turned_back(&nets[0])];
                (turned_back(&poles), nets)
            } else {
                (poles.to_vec(), nets.clone())
            };
            let curve = planar(2, &knots, &poles, c);
            let whole = said(&parts_of(&curve, &[0.0, 1.0]), c);
            let wanted = if back { [0.0, -1.0] } else { [-1.0, 0.0] };
            assert_eq!(whole.0.len(), 1, "{whole:?}");
            assert!((whole.0[0][0] - wanted[0]).abs() < 1e-9, "{whole:?}");
            assert!((whole.0[0][1] - wanted[1]).abs() < 1e-9, "{whole:?}");
            let split: Vec<(Curve, Extent1d)> = nets
                .iter()
                .map(|n| (planar(2, &one, n, c), unit()))
                .collect();
            let mut paths = vec![split];
            for cuts in [
                &[0.0, 0.5, 1.0][..],
                &[0.0, 0.2, 0.5, 1.0],
                &[0.0, 0.499, 1.0],
                &[0.0, 0.501, 1.0],
                &[0.0, 0.3, 0.5, 0.52, 0.8, 1.0],
            ] {
                paths.push(parts_of(&curve, cuts));
            }
            for path in paths {
                let found = said(&path, c);
                assert!(
                    same(&found, &whole, 1e-9),
                    "c {c}, back {back}: {found:?}, {whole:?}"
                );
            }
        }
    }
}

/// Review 1222tP, 2. A span level with the plane lies in it though the cubic after it, x/Z = 4 y^3,
/// leaves with neither slope nor curvature: whole, cut anywhere and as two nets, both ways.
#[test]
fn a_level_span_lies_in_the_plane_beside_a_cubic_that_starts_flat() {
    let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let one = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let third = 1.0 / 3.0;
    for c in [0.0, 2000.0] {
        for h in [0.0, 0.4, -0.4] {
            // The root of h + 4 y^3: a few roundings of x there, over the curve's slope.
            let y = fmath::cbrt(0.1);
            let off = if h == 0.0 {
                1e-9
            } else {
                1e-9 + 8.0 * f64::EPSILON * (c + 1.0) / (12.0 * Z * y * y)
            };
            for back in [false, true] {
                let turned = |p: Vec<[f64; 2]>| if back { turned_back(&p) } else { p };
                let poles = turned(vec![
                    [h, -1.0],
                    [h, -2.0 * third],
                    [h, 0.0],
                    [h, 2.0 * third],
                    [h + 4.0, 1.0],
                ]);
                let mut nets = [
                    turned(vec![[h, -1.0], [h, -2.0 * third], [h, -third], [h, 0.0]]),
                    turned(vec![[h, 0.0], [h, third], [h, 2.0 * third], [h + 4.0, 1.0]]),
                ];
                if back {
                    nets.reverse();
                }
                let curve = planar(3, &knots, &poles, c);
                let whole = said(&parts_of(&curve, &[0.0, 1.0]), c);
                let label = format!("c {c}, h {h}, back {back}");
                assert_eq!(whole.0.len(), 1, "{label}: {whole:?}");
                let [a, b] = whole.0[0];
                assert!((a.min(b) + 1.0).abs() < 1e-9, "{label}: {whole:?}");
                assert!(a.max(b).abs() < 1e-9, "{label}: {whole:?}");
                let split: Vec<(Curve, Extent1d)> = nets
                    .iter()
                    .map(|n| (planar(3, &one, n, c), unit()))
                    .collect();
                let mut paths = vec![split];
                for cuts in [
                    &[0.0, 0.5, 1.0][..],
                    &[0.0, 0.499, 0.5, 1.0],
                    &[0.0, 0.5, 0.501, 1.0],
                    &[0.0, 0.49, 0.51, 1.0],
                    &[0.0, 0.2, 0.7, 1.0],
                ] {
                    paths.push(parts_of(&curve, cuts));
                }
                for path in paths {
                    let found = said(&path, c);
                    assert!(same(&found, &whole, off), "{label}: {found:?}, {whole:?}");
                }
            }
        }
    }
}

/// One smooth curve is one leg though a short piece about its flat point is level to rounding, and a
/// touch is a touch though the spline's curvature jumps at knots on either side of it in the zone.
#[test]
fn a_short_flat_piece_of_one_curve_is_no_leg_of_its_own() {
    // x/Z = 4 y^3 over y from -1 to 1.
    let one = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let third = 1.0 / 3.0;
    let cubic = [[-4.0, -1.0], [4.0, -third], [-4.0, third], [4.0, 1.0]];
    // x/Z = 4 y^2 between y = -0.3 and 0.3, past them 5 for 4 in the square's place, C1.
    let bent = [
        [18.89, -2.0],
        [2.4, -1.15],
        [-0.36, 0.0],
        [2.4, 1.15],
        [18.89, 2.0],
    ];
    let knots = [-2.0, -2.0, -2.0, -0.3, 0.3, 2.0, 2.0, 2.0];
    for c in [0.0, 2000.0] {
        let curve = planar(3, &one, &cubic, c);
        for cuts in [
            &[0.0, 1.0][..],
            &[0.0, 0.4995, 0.5005, 1.0],
            &[0.0, 0.5, 1.0],
        ] {
            let (lying, at) = said(&parts_of(&curve, cuts), c);
            assert_eq!((lying.len(), at.len()), (0, 1), "c {c}, {cuts:?}: {at:?}");
            assert_eq!(at[0].1, Crossing, "c {c}, {cuts:?}");
            // 4e-13 of x is 2e-3 of y here.
            assert!(at[0].0.abs() < 3e-3, "c {c}, {cuts:?}: {at:?}");
        }
        let curve = planar(2, &knots, &bent, c);
        for cuts in [
            &[-2.0, 2.0][..],
            &[-2.0, -0.3, 0.3, 2.0],
            &[-2.0, -0.1, 0.1, 2.0],
        ] {
            let (lying, at) = said(&parts_of(&curve, cuts), c);
            assert_eq!((lying.len(), at.len()), (0, 1), "c {c}, {cuts:?}: {at:?}");
            assert_eq!(at[0].1, Tangent, "c {c}, {cuts:?}");
            assert!(at[0].0.abs() < 1e-3, "c {c}, {cuts:?}: {at:?}");
        }
    }
}

/// A leg between two rounds that is nearly level, 1e-9 off over 50, lies in the plane as a level
/// one does, as lines and as splines.
#[test]
fn a_nearly_level_side_between_two_rounds_lies_in_the_plane() {
    let tilt = 1e-9_f64;
    let lean = fmath::atan2(tilt, 50.0);
    for c in [0.0, 2000.0] {
        for nurbs in [false, true] {
            let mut path = vec![arc([-5.0, 0.0], 5.0, -0.5 * PI, 0.5 * PI - lean, 0.0, c)];
            let start = path[0].0.point(path[0].1.max());
            let from = [start.x - c, start.y];
            let to = [from[0] + tilt, from[1] + 50.0];
            path.extend(legs(&[from, to], c, nurbs));
            path.push(arc([to[0] - 5.0, to[1]], 5.0, -lean, 0.5 * PI, 0.0, c));
            let (lying, _) = said(&path, c);
            assert_eq!(lying.len(), 1, "c {c}, {nurbs}: {lying:?}");
            assert!((lying[0][1] - lying[0][0] - 50.0).abs() < 1e-9, "{lying:?}");
        }
    }
}

/// A round of 5 stays in the zone for 0.01 past its end, `sqrt(2 r Z)`. A side between two of them
/// that is shorter makes one touch of the three; a longer one lies in the plane.
#[test]
fn a_side_shorter_than_its_rounds_stay_in_the_zone_is_a_touch() {
    for c in [0.0, 2000.0] {
        for nurbs in [false, true] {
            for (side, overlaps) in [(0.005, 0), (0.02, 1)] {
                let mut path = vec![arc([-5.0, 0.0], 5.0, -0.5 * PI, 0.5 * PI, 0.0, c)];
                path.extend(legs(&[[0.0, 0.0], [0.0, side]], c, nurbs));
                path.push(arc([-5.0, side], 5.0, 0.0, 0.5 * PI, 0.0, c));
                let (lying, at) = said(&path, c);
                assert_eq!(lying.len(), overlaps, "c {c}, {side}: {lying:?}, {at:?}");
                if overlaps == 0 {
                    assert_eq!((at.len(), at[0].1), (1, Tangent), "c {c}: {at:?}");
                }
            }
        }
    }
}

/// x/Z = y^2 + d over y from -2 to 2 as one spline of 1000 spans, most of its knots in the zone: a
/// touch wherever it is, as with one span.
#[test]
fn a_touch_of_a_spline_with_many_knots_in_the_zone_is_one() {
    let n = 1000_usize;
    let knot = |i: usize| -2.0 + 4.0 * (i.clamp(2, n + 2) - 2) as f64 / n as f64;
    let knots: Vec<f64> = (0..n + 5).map(knot).collect();
    for d in [-0.25, 0.0, 0.25] {
        let poles: Vec<[f64; 2]> = (0..n + 2)
            .map(|i| {
                let (a, b) = (knot(i + 1), knot(i + 2));
                [a * b + d, 0.5 * (a + b)]
            })
            .collect();
        let curve = planar(2, &knots, &poles, 0.0);
        let (lying, at) = said(&parts_of(&curve, &[-2.0, 2.0]), 0.0);
        assert_eq!((lying.len(), at.len()), (0, 1), "{d}: {lying:?}, {at:?}");
        assert_eq!(at[0].1, Tangent, "{d}");
        assert!(at[0].0.abs() < 1e-6, "{d}: {at:?}");
    }
}

/// A Bézier net `[x / Z, y, w]`, the points not yet times their weights.
type Net = Vec<[f64; 3]>;

fn net_curve(net: &Net, c: f64) -> (Curve, Extent1d) {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let p = net.len() - 1;
    let mut knots = vec![0.0; p + 1];
    knots.extend(vec![1.0; p + 1]);
    let poles = net.iter().map(|q| [q[0] * Z + c, q[1], 0.0]).collect();
    let weights = net.iter().map(|q| q[2]).collect();
    let knots = KnotVector::new(p, knots).unwrap();
    let curve = NurbsCurve::new(knots, poles, Some(weights)).unwrap();
    (Curve::Nurbs(Arc::new(curve)), unit())
}

fn answered(path: &[(Curve, Extent1d)], c: f64) -> Option<Said> {
    let refs: Vec<(&Curve, Extent1d)> = path.iter().map(|(k, e)| (k, *e)).collect();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    match path_plane_meets(&refs, &plane(c), Resolution::DEFAULT, &mut budget, &stop) {
        Ok(_) => Some(said(path, c)),
        Err(e) => {
            assert!(matches!(e.source, SurfaceError::Undecided { .. }), "{e}");
            None
        }
    }
}

/// The two halves of the net at `u`.
fn split(net: &Net, u: f64) -> [Net; 2] {
    let mut d: Vec<[f64; 3]> = net
        .iter()
        .map(|q| [q[0] * q[2], q[1] * q[2], q[2]])
        .collect();
    let (mut left, mut right) = (vec![d[0]], vec![d[d.len() - 1]]);
    while d.len() > 1 {
        d = d
            .windows(2)
            .map(|w| core::array::from_fn(|k| (1.0 - u) * w[0][k] + u * w[1][k]))
            .collect();
        left.push(d[0]);
        right.push(d[d.len() - 1]);
    }
    right.reverse();
    [left, right].map(|n| n.iter().map(|q| [q[0] / q[2], q[1] / q[2], q[2]]).collect())
}

fn raised(net: &Net) -> Net {
    let n = net.len();
    (0..=n)
        .map(|i| {
            let s = i as f64 / n as f64;
            let at = |i: usize| {
                net.get(i)
                    .map_or([0.0; 3], |q| [q[0] * q[2], q[1] * q[2], q[2]])
            };
            let a = if i == 0 { [0.0; 3] } else { at(i - 1) };
            let b = at(i);
            let q: [f64; 3] = core::array::from_fn(|k| s * a[k] + (1.0 - s) * b[k]);
            [q[0] / q[2], q[1] / q[2], q[2]]
        })
        .collect()
}

/// Review 1222xC. A flat of 768 into x/Z = 4 (y/768)^3, that cubic cut 2^-22 from its start into two
/// nets: its first is 1.8e-4 long and the exit of its law 484 behind it. The flat lies in the plane up to
/// the join, as it does uncut.
#[test]
fn a_sliver_of_a_law_does_not_move_the_leg_beside_it() {
    let flat: Net = (0..4)
        .map(|k| [0.0, 256.0 * f64::from(k) - 768.0, 1.0])
        .collect();
    let bend: Net = (0..4)
        .map(|k| [if k == 3 { 4.0 } else { 0.0 }, 256.0 * f64::from(k), 1.0])
        .collect();
    for cuts in [vec![], vec![2], vec![22], vec![22, 21], vec![40, 22, 5]] {
        let mut nets = vec![flat.clone()];
        let mut rest = bend.clone();
        let mut from = 0.0;
        for k in cuts {
            let at = fmath::powf(2.0, -f64::from(k));
            let [a, b] = split(&rest, (at - from) / (1.0 - from));
            nets.push(a);
            (rest, from) = (b, at);
        }
        nets.push(rest);
        for back in [false, true] {
            let path: Vec<(Curve, Extent1d)> = if back {
                let turned = |n: &Net| n.iter().rev().copied().collect::<Net>();
                nets.iter()
                    .rev()
                    .map(|n| net_curve(&turned(n), 0.0))
                    .collect()
            } else {
                nets.iter().map(|n| net_curve(n, 0.0)).collect()
            };
            let (lying, _) = answered(&path, 0.0).unwrap();
            assert_eq!(lying.len(), 1, "{lying:?}");
            let [a, b] = lying[0];
            assert!((a.min(b) + 768.0).abs() < 1e-9, "{lying:?}");
            assert!(a.max(b).abs() < 1e-9, "{lying:?}");
            // Where rounding hides the sliver's law the answer is the same or none.
            let moved: Vec<(Curve, Extent1d)> = if back {
                let turned = |n: &Net| n.iter().rev().copied().collect::<Net>();
                nets.iter()
                    .rev()
                    .map(|n| net_curve(&turned(n), 2000.0))
                    .collect()
            } else {
                nets.iter().map(|n| net_curve(n, 2000.0)).collect()
            };
            if let Some((lying, _)) = answered(&moved, 2000.0) {
                assert_eq!(lying.len(), 1, "{lying:?}");
                assert!(lying[0][0].max(lying[0][1]).abs() < 1e-9, "{lying:?}");
            }
        }
    }
}

/// Review 1222xC. A shallow corner past the plane whose second leg runs 4e8 on, on a plane turned
/// 45 degrees, where the far end is rounded by more than the corner is deep: the roots beside the corner
/// stay, the leg a line, the same line as a quadratic or a cubic, or either cut.
#[test]
fn a_long_leg_past_a_corner_keeps_its_rounding_to_itself() {
    let (sin, cos) = (fmath::sin(0.25 * PI), fmath::cos(0.25 * PI));
    let turned = |x: f64, y: f64| [(x * cos - y * sin) / Z, x * sin + y * cos, 1.0];
    let line = |a: [f64; 2], b: [f64; 2]| vec![turned(a[0], a[1]), turned(b[0], b[1])];
    let first = line([2.0 * Z, -100.0], [-0.5 * Z, 0.0]);
    let long = line([-0.5 * Z, 0.0], [0.9 * Z, 4e8]);
    let near = line([-0.5 * Z, 0.0], [2.0 * Z, 100.0]);
    let far = line([2.0 * Z, 100.0], [2.5 * Z, 4e8]);
    let square = raised(&long);
    let cube = raised(&square);
    let halves = split(&square, 0.25).to_vec();
    let flat = raised(&far);
    for (legs, wanted) in [
        (vec![first.clone(), long], 1),
        (vec![first.clone(), square], 1),
        (vec![first.clone(), cube], 1),
        ([vec![first.clone()], halves].concat(), 1),
        (vec![first.clone(), near.clone(), far], 2),
        (vec![first, near, flat], 2),
    ] {
        for back in [false, true] {
            let mut path: Vec<(Curve, Extent1d)> = legs.iter().map(|n| net_curve(n, 0.0)).collect();
            if back {
                path = legs
                    .iter()
                    .rev()
                    .map(|n| net_curve(&n.iter().rev().copied().collect(), 0.0))
                    .collect();
            }
            let found = meets_plane(&path, Point3::new(0.0, 0.0, 0.0), Vec3::new(cos, sin, 0.0));
            let near: Vec<f64> = points(&found)
                .iter()
                .map(|p| p.point.y * cos - p.point.x * sin)
                .filter(|y| y.abs() < 1e3)
                .collect();
            assert_eq!(near.len(), wanted, "back {back}: {found:#?}");
            assert!(near.iter().any(|y| (y + 20.0).abs() < 1e-3), "{found:#?}");
        }
    }
}

/// Review 1222xC. All weights times one number is the same curve, and one of 2^20 beside one of 1 is
/// a rounding 2^20 as large: the shallow corner of two rational legs is told the same way.
#[test]
fn a_scale_of_all_weights_changes_nothing() {
    for scale in [1.0, 1e-6, 1048576.0, 3e7] {
        for skew in [1.0, 1.0 / 1024.0, 1048576.0] {
            let legs: [Net; 2] = [
                vec![[2.0, -100.0, scale], [-0.5, 0.0, scale * skew]],
                vec![[-0.5, 0.0, scale * skew], [2.0, 100.0, scale]],
            ];
            let path: Vec<(Curve, Extent1d)> = legs.iter().map(|n| net_curve(n, 0.0)).collect();
            let (lying, at) = answered(&path, 0.0).unwrap();
            assert_eq!((lying.len(), at.len()), (0, 2), "{scale}, {skew}: {at:?}");
            assert!(
                (at[0].0 + 20.0).abs() < 1e-6 && (at[1].0 - 20.0).abs() < 1e-6,
                "{at:?}"
            );
        }
    }
}

/// Review 1224B. Each pole `i` of a net weighted by `r^i` more is the same curve at another rate. The
/// first nets lie within the zone up to where the path turns, at y = 0.148; so they do at any rates,
/// all weights scaled together, and run back.
#[test]
fn a_change_of_rate_keeps_an_overlap() {
    let nets: [&[[f64; 2]]; 5] = [
        &[
            [0.273_473_605_920_596_44, 0.0],
            [0.273_473_306_372_592_4, 3.337_143_037_103_666e-7],
            [0.273_473_006_824_588_25, 6.674_286_074_207_332e-7],
            [0.273_472_707_276_584_2, 1.001_142_911_131_1e-6],
            [0.273_472_407_728_580_1, 1.334_857_214_841_466_4e-6],
            [0.273_472_108_180_576, 1.668_571_518_551_832_9e-6],
        ],
        &[
            [0.273_472_108_180_576, 1.668_571_518_551_832_9e-6],
            [0.273_471_445_888_940_96, 2.406_403_815_252_131_6e-6],
            [0.273_470_783_597_305_9, 3.144_236_111_952_430_2e-6],
            [0.273_470_121_305_670_9, 3.882_068_408_652_73e-6],
        ],
        &[
            [0.273_470_121_305_670_9, 3.882_068_408_652_73e-6],
            [0.229_042_764_999_271_12, 0.049_498_601_018_758_71],
            [0.184_615_408_692_871_46, 0.098_993_319_969_108_76],
            [0.140_188_052_386_471_8, 0.148_488_038_919_458_8],
        ],
        &[
            [0.140_188_052_386_471_8, 0.148_488_038_919_458_8],
            [-0.276_832_498_211_785_74, 0.923_181_254_372_359_2],
            [-0.693_853_048_810_043_3, 1.697_874_469_825_259_5],
            [-1.110_873_599_408_300_8, 2.472_567_685_278_159_7],
            [-1.527_894_150_006_558_1, 3.247_260_900_731_06],
            [-1.944_914_700_604_815_5, 4.021_954_116_183_961],
        ],
        &[
            [-1.944_914_700_604_815_5, 4.021_954_116_183_961],
            [-2.052_245_095_931_165_3, 4.221_340_283_009_352_5],
            [-2.159_575_491_257_515, 4.420_726_449_834_744],
            [-2.266_905_886_583_865, 4.620_112_616_660_135],
        ],
    ];
    let path = |rates: [f64; 5], scale: f64, c: f64, back: bool| -> Vec<(Curve, Extent1d)> {
        let one = |(poles, rate): (&&[[f64; 2]], f64)| {
            let mut w = scale;
            let mut net: Net = Vec::new();
            for p in *poles {
                net.push([p[0], p[1], w]);
                w *= rate;
            }
            if back {
                net.reverse();
            }
            net_curve(&net, c)
        };
        let mut out: Vec<_> = nets.iter().zip(rates).map(one).collect();
        if back {
            out.reverse();
        }
        out
    };
    let mut dice = Dice(0x0b5e_55ed_ca5c_ade5);
    for c in [0.0, 2000.0] {
        let plain = answered(&path([1.0; 5], 1.0, c, false), c).unwrap();
        assert_eq!((plain.0.len(), plain.1.len()), (1, 1), "{c}: {plain:?}");
        assert!((plain.0[0][1] - 0.148_488).abs() < 1e-5, "{c}: {plain:?}");
        let mut sets = vec![[2.0, 2.0, 1.0, 16.0, 0.0625]];
        for _ in 0..60 {
            sets.push(core::array::from_fn(|_| {
                fmath::powf(2.0, dice.between(-6.0, 6.0))
            }));
        }
        for rates in sets {
            for (scale, back) in [(1.0, false), (1e-155, false), (1e3, true)] {
                let mut found = answered(&path(rates, scale, c, back), c).unwrap();
                if back {
                    found.0.iter_mut().for_each(|l| l.reverse());
                }
                assert!(
                    same(&found, &plain, if c == 0.0 { 1e-6 } else { 2e-2 }),
                    "{rates:?}, {scale:e}, {back}, c {c}: {found:?}, plain {plain:?}"
                );
            }
        }
    }
}

/// Review 1224B. A leg on the plane, then a bulge of 4/3 of the zone, `x / Z = 9 t^2 (1 - t)`: the leg
/// lies in the plane and the bulge starts and ends on it, whatever one factor all weights have. A factor so small
/// that the points have lost figures by it is refused.
#[test]
fn a_tiny_scale_of_all_weights_keeps_a_turn() {
    let nets = [
        [[0.0, -9.0], [0.0, -6.0], [0.0, -3.0], [0.0, 0.0]],
        [[0.0, 0.0], [0.0, 1.0], [3.0, 2.0], [0.0, 3.0]],
    ];
    let path = |w: f64| -> Vec<(Curve, Extent1d)> {
        let net = |n: &[[f64; 2]; 4]| net_curve(&n.map(|p| [p[0], p[1], w]).to_vec(), 0.0);
        nets.iter().map(net).collect()
    };
    let plain = answered(&path(1.0), 0.0).unwrap();
    assert_eq!(plain.0, [[-9.0, 0.0]], "{plain:?}");
    assert_eq!(plain.1.len(), 2, "{plain:?}");
    let ends = [plain.1[0].0, plain.1[1].0 - 3.0];
    assert!(ends.iter().all(|y| y.abs() < 1e-12), "{plain:?}");
    for w in [1e-80, 1e-150, 1e-155, 1e-180, 1e-250, 1e80, 1e155, 1e250] {
        let found = answered(&path(w), 0.0).unwrap();
        assert!(same(&found, &plain, 1e-9), "{w:e}: {found:?}");
    }
    assert_eq!(answered(&path(1e-300), 0.0), None);
}

/// The search for the legs is charged, and stops when told.
#[test]
fn the_search_for_legs_is_charged() {
    let corners: Vec<[f64; 2]> = (0..400).map(|k| [0.0, f64::from(k)]).collect();
    let path = legs(&corners, 0.0, true);
    let refs: Vec<(&Curve, Extent1d)> = path.iter().map(|(k, e)| (k, *e)).collect();
    let stop = Stop::new();
    let mut budget = Budget::new(300);
    let refused = path_plane_meets(&refs, &plane(0.0), Resolution::DEFAULT, &mut budget, &stop);
    let refused = refused.unwrap_err();
    assert!(
        matches!(refused.source, SurfaceError::Exhausted(_)),
        "{refused:?}"
    );
}

/// Numbers in `0..1` from a fixed seed.
struct Dice(u64);

impl Dice {
    fn roll(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn below(&mut self, n: usize) -> usize {
        (self.roll() * n as f64) as usize
    }

    fn between(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.roll()
    }
}

/// A path of up to four spans near the plane: level, straight or bent, each going on from the last
/// smoothly or in a corner.
fn drawn(dice: &mut Dice) -> Vec<Net> {
    let mut at: [f64; 2] = [dice.between(-2.0, 2.0), 0.0];
    let mut slope = dice.between(-1.0, 1.0);
    let mut out = Vec::new();
    for _ in 0..2 + dice.below(3) {
        let long = fmath::powf(10.0, dice.between(-1.0, 2.0));
        let smooth = dice.roll() < 0.6;
        let kind = dice.below(3);
        if !smooth {
            slope = dice.between(-3.0, 3.0) / long;
        }
        if kind == 0 && at[0].abs() < 0.9 {
            slope = 0.0;
        }
        let third = long / 3.0;
        let bend = |d: &mut Dice| if kind == 2 { d.between(-4.0, 4.0) } else { 0.0 };
        let (b, c) = (bend(dice), bend(dice));
        let x = |k: f64| at[0] + slope * third * k;
        out.push(vec![
            [x(0.0), at[1], 1.0],
            [x(1.0), at[1] + third, 1.0],
            [x(2.0) + b, at[1] + 2.0 * third, 1.0],
            [x(3.0) + b + c, at[1] + long, 1.0],
        ]);
        at = [x(3.0) + b + c, at[1] + long];
        slope += c / third;
    }
    out
}

/// The same path otherwise put together: its spans cut at random into nets of their own, these
/// raised by degrees, their weights scaled and stepped, all of it maybe run back.
fn redrawn(
    nets: &[Net],
    dice: &mut Dice,
    noise: f64,
    back: bool,
    rate: fn(&mut Dice) -> f64,
) -> Vec<Net> {
    let mut out: Vec<Net> = Vec::new();
    for net in nets {
        let mut rest = net.clone();
        for _ in 0..dice.below(4) {
            let u = match dice.below(4) {
                0 => fmath::powf(2.0, -dice.between(1.0, 20.0)),
                1 => 1.0 - fmath::powf(2.0, -dice.between(1.0, 20.0)),
                _ => dice.between(0.05, 0.95),
            };
            let [a, b] = split(&rest, u);
            out.push(a);
            rest = b;
        }
        out.push(rest);
    }
    for i in 1..out.len() {
        let off = [dice.between(-noise, noise) / Z, dice.between(-noise, noise)];
        let last = out[i - 1].len() - 1;
        for (net, k) in [(i - 1, last), (i, 0)] {
            out[net][k][0] += off[0];
            out[net][k][1] += off[1];
        }
    }
    for net in &mut out {
        for _ in 0..dice.below(3) {
            *net = raised(net);
        }
        let scale = fmath::powf(10.0, dice.between(-3.0, 3.0));
        let step = if dice.roll() < 0.5 { 1.0 } else { rate(dice) };
        let mut w = scale;
        for q in net.iter_mut() {
            q[2] *= w;
            w *= step;
        }
        if back {
            net.reverse();
        }
    }
    if back {
        out.reverse();
    }
    out
}

/// Review 1222xC. A path says the same however it is put together, at x = 0 and at 2000: its legs in the
/// plane and its points. With its joints moved by 1e-9 it has the same legs. Each may be undecided
/// instead, seldom.
#[test]
fn a_path_reads_the_same_however_it_is_put_together() {
    reads_the_same(0x5ca1_ab1e_0dd5_eed5, |dice| dice.between(0.5, 2.0));
}

/// Review 1224B. The same at other rates: the weights of each net step by a power of two up to 32 from
/// pole to pole, which changes no point of the curve.
#[test]
fn a_path_reads_the_same_at_any_rate_along_it() {
    reads_the_same(0x9898_8888_7777_6767, |dice| {
        fmath::powf(2.0, dice.below(11) as f64 - 5.0)
    });
}

fn reads_the_same(seed: u64, rate: fn(&mut Dice) -> f64) {
    let mut dice = Dice(seed);
    let (mut asked, mut open) = ([0_u32; 4], [0_u32; 4]);
    let mut lay = 0;
    let mut wrong: Vec<String> = Vec::new();
    for path in 0..300 {
        let nets = drawn(&mut dice);
        for c in [0.0, 2000.0] {
            let curves = |nets: &[Net]| -> Vec<(Curve, Extent1d)> {
                nets.iter().map(|n| net_curve(n, c)).collect()
            };
            let far = usize::from(c > 0.0);
            asked[2] += 1;
            let Some(whole) = answered(&curves(&nets), c) else {
                open[2] += 1;
                continue;
            };
            lay += usize::from(!whole.0.is_empty());
            for k in 0..4 {
                let (back, noise) = (k % 2 == 1, if k < 3 { 0.0 } else { 1e-9 });
                let cut = redrawn(&nets, &mut dice, noise, back, rate);
                let kind = if noise > 0.0 { 3 } else { far };
                asked[kind] += 1;
                let Some(mut found) = answered(&curves(&cut), c) else {
                    open[kind] += 1;
                    continue;
                };
                if back {
                    found.0.reverse();
                    found.0.iter_mut().for_each(|l| l.reverse());
                    found.1.reverse();
                }
                let near = |a: f64, b: f64, off: f64| (a - b).abs() <= off;
                let off = if c == 0.0 { 1e-5 } else { 2e-2 };
                // A leg's end is told to the zone.
                let ends = 1.01 * Z;
                let legs = found.0.len() == whole.0.len()
                    && found
                        .0
                        .iter()
                        .zip(&whole.0)
                        .all(|(a, b)| near(a[0], b[0], ends) && near(a[1], b[1], ends));
                let points = found.1.len() == whole.1.len()
                    && found
                        .1
                        .iter()
                        .zip(&whole.1)
                        .all(|(a, b)| near(a.0, b.0, off) && a.1 == b.1);
                if !(legs && (points || noise > 0.0)) {
                    wrong.push(format!(
                        "path {path}, {k}, c {c}: {found:?}, whole {whole:?}\n{nets:?}\n{cut:?}"
                    ));
                }
            }
        }
    }
    // At 0 and 2000 put together otherwise, as drawn, with noise.
    // The rest is of corners that turn a side by less than 4e-8, which noise may have made, and of
    // short pieces at 2000 that fit both their neighbours.
    for (k, share) in [0.05, 0.1, 0.02, 0.35].into_iter().enumerate() {
        let most = share * f64::from(asked[k]);
        assert!(f64::from(open[k]) <= most, "{open:?} of {asked:?}");
    }
    let some: Vec<&String> = wrong.iter().take(12).collect();
    assert!(wrong.is_empty(), "{} wrong: {some:#?}", wrong.len());
    assert!(lay > 60, "{lay}");
}

/// A path as drawn in a sketch, its corners on a grid of 0.5 and every other one or so on the plane, is
/// never undecided, its legs cut anywhere, some beside a corner: a leg lies in the plane where both its
/// ends do.
#[test]
fn a_path_drawn_on_a_grid_is_always_answered() {
    let mut dice = Dice(0x0dd_ba11_5eed_1234);
    for path in 0..400 {
        let mut corners: Vec<[f64; 2]> = Vec::new();
        while corners.len() < 6 {
            let x = [0.0, 0.0, 0.0, 0.5, -0.5, 1.0, -3.0][dice.below(7)];
            let y = 0.5 * dice.below(40) as f64;
            let next = [x, y];
            // Not back over the leg before, nor on along it.
            let bends = |a: [f64; 2], b: [f64; 2]| {
                (b[0] - a[0]) * (next[1] - b[1]) != (b[1] - a[1]) * (next[0] - b[0])
            };
            let ok = match corners.as_slice() {
                [.., a, b] => bends(*a, *b),
                [b] => *b != next,
                _ => true,
            };
            if ok {
                corners.push(next);
            }
        }
        let wanted: Vec<[f64; 2]> = corners
            .windows(2)
            .filter(|w| w[0][0] == 0.0 && w[1][0] == 0.0)
            .map(|w| [w[0][1], w[1][1]])
            .collect();
        let length: f64 = wanted.iter().map(|w| (w[1] - w[0]).abs()).sum();
        for c in [0.0, 2000.0] {
            for nurbs in [false, true] {
                let whole = legs(&corners, c, nurbs);
                let mut cut = Vec::new();
                for w in corners.windows(2) {
                    let u = match dice.below(3) {
                        0 => fmath::powf(2.0, -dice.between(1.0, 20.0)),
                        1 => 1.0 - fmath::powf(2.0, -dice.between(1.0, 20.0)),
                        _ => dice.between(0.05, 0.95),
                    };
                    let at = [
                        w[0][0] + u * (w[1][0] - w[0][0]),
                        w[0][1] + u * (w[1][1] - w[0][1]),
                    ];
                    cut.extend(legs(&[w[0], at, w[1]], c, nurbs));
                }
                for path_of in [whole, cut] {
                    let label = format!("path {path}, c {c}, {nurbs}: {corners:?}");
                    let (lying, _) = answered(&path_of, c).unwrap_or_else(|| panic!("{label}"));
                    let found: f64 = lying.iter().map(|l| (l[1] - l[0]).abs()).sum();
                    assert!((found - length).abs() < 1e-4, "{label}: {lying:?}");
                }
            }
        }
    }
}
