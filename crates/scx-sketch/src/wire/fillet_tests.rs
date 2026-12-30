// Written for solidcorex. Apache-2.0.
//! The pin's `wire_fillet` tests as truth tests: the round of a corner (setback
//! `r / tan(θ/2)`, centre `r / sin(θ/2)` along the bisector, a quarter circle at a square
//! corner), the constraints it leaves holding as built, what held the corner moved to a kept
//! point, and the refusals by cause.

use core::f64::consts::FRAC_PI_2;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_planar::wire3d::CornerRefusal;

use super::fillet::holds_all;
use super::{
    CurveShape, DrawnFillet, FilletRefusal, Operand, WireConstraint, WireCurve, WireKind,
    WireSystem, arc_through, fillet_lines, solve_wires,
};

fn v(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A drawn curve through `pts`; its index.
fn curve(sys: &mut WireSystem, pts: &[Point3], shape: CurveShape) -> usize {
    let first = sys.points.len();
    sys.points.extend_from_slice(pts);
    sys.curves.push(WireCurve {
        first,
        len: pts.len(),
        shape,
    });
    sys.curves.len() - 1
}

/// Curve `c`'s point `i`.
fn pt(sys: &WireSystem, c: usize, i: usize) -> usize {
    sys.curves[c].first + i
}

fn con(sys: &mut WireSystem, kind: WireKind, pts: &[usize]) -> usize {
    sys.constraints.push(WireConstraint {
        kind,
        operands: Some(pts.iter().map(|s| Operand::Moving(*s)).collect()),
    });
    sys.constraints.len() - 1
}

/// Lines end to end through `points`, joined as the pin's 3-D Line tool joins them.
fn path(points: &[Point3]) -> (WireSystem, Vec<usize>) {
    let mut sys = WireSystem::default();
    let ids: Vec<usize> = points
        .windows(2)
        .map(|w| curve(&mut sys, w, CurveShape::Through))
        .collect();
    for w in ids.windows(2) {
        let (p, q) = (pt(&sys, w[0], 1), pt(&sys, w[1], 0));
        con(&mut sys, WireKind::Coincident, &[p, q]);
    }
    (sys, ids)
}

fn fillet(sys: &WireSystem, a: usize, b: usize, r: f64) -> (WireSystem, DrawnFillet) {
    fillet_lines(sys, a, b, r, |_, _| true).unwrap()
}

fn refused(sys: &WireSystem, a: usize, b: usize, r: f64) -> FilletRefusal {
    fillet_lines(sys, a, b, r, |_, _| true).unwrap_err()
}

fn ends(sys: &WireSystem, c: usize) -> (Point3, Point3) {
    (sys.points[pt(sys, c, 0)], sys.points[pt(sys, c, 1)])
}

/// The arc's centre, radius and sweep from its three points.
fn arc_of(sys: &WireSystem, c: usize) -> (Point3, f64, f64) {
    let (s, t, e) = (
        sys.points[pt(sys, c, 0)],
        sys.points[pt(sys, c, 1)],
        sys.points[pt(sys, c, 2)],
    );
    let (centre, radius) = arc_through(s, t, e).unwrap();
    let (u, w) = (s - centre, e - centre);
    (centre, radius, fmath::atan2(u.cross(w).length(), u.dot(w)))
}

#[test]
fn a_square_corner_is_rounded_by_a_quarter_circle_that_holds_as_built() {
    let (sys, ids) = path(&[v(0.0, 0.0, 0.0), v(100.0, 0.0, 0.0), v(100.0, 0.0, 80.0)]);
    let (out, done) = fillet(&sys, ids[0], ids[1], 20.0);
    // 20 / tan 45° off each line.
    assert!(ends(&out, ids[0]).1.distance(v(80.0, 0.0, 0.0)) < 1e-9);
    assert!(ends(&out, ids[1]).0.distance(v(100.0, 0.0, 20.0)) < 1e-9);
    let (centre, radius, sweep) = arc_of(&out, done.arc);
    assert!(centre.distance(v(80.0, 0.0, 20.0)) < 1e-9 && (radius - 20.0).abs() < 1e-9);
    assert!((sweep - FRAC_PI_2).abs() < 1e-9);
    assert_eq!((done.corner, done.moved.len()), (None, 0));
    // The joint went; the two Tangents are the only constraints.
    assert_eq!(done.constraints, vec![None]);
    assert_eq!(out.constraints.len(), 2);
    assert!(holds_all(&out));
    let mut budget = Budget::new(super::WIRE_WORK);
    let solved = solve_wires(&out, None, true, &mut budget, &Stop::default()).unwrap();
    assert!(solved.report.ok);
    assert_eq!(solved.points, out.points, "a solve moves nothing");
}

#[test]
fn the_round_does_not_depend_on_how_the_lines_were_drawn() {
    let (corner, p, q) = (v(60.0, 0.0, 0.0), v(0.0, 0.0, 0.0), v(90.0, 40.0, 30.0));
    let mut centres = Vec::new();
    for (first, second) in [
        ([p, corner], [corner, q]),
        ([corner, p], [corner, q]),
        ([p, corner], [q, corner]),
        ([corner, p], [q, corner]),
    ] {
        for swap in [false, true] {
            let mut sys = WireSystem::default();
            let a = curve(&mut sys, &first, CurveShape::Through);
            let b = curve(&mut sys, &second, CurveShape::Through);
            let (out, done) = if swap {
                fillet(&sys, b, a, 10.0)
            } else {
                fillet(&sys, a, b, 10.0)
            };
            assert!(holds_all(&out));
            let (centre, radius, _) = arc_of(&out, done.arc);
            assert!((radius - 10.0).abs() < 1e-9);
            centres.push(centre);
        }
    }
    assert!(
        centres.iter().all(|c| c.distance(centres[0]) < 1e-9),
        "{centres:?}"
    );
    // The closed form: θ between the lines at the corner, the centre r / sin(θ/2) along the
    // bisector.
    let (u, w) = (
        (p - corner).normalized().unwrap(),
        (q - corner).normalized().unwrap(),
    );
    let (u, w) = (
        scx_num::vector3d::Vec3::from(u),
        scx_num::vector3d::Vec3::from(w),
    );
    let theta = fmath::atan2(u.cross(w).length(), u.dot(w));
    let bisector = (u + w) * (1.0 / (u + w).length());
    let want = corner + bisector * (10.0 / fmath::sin(0.5 * theta));
    assert!(
        centres[0].distance(want) < 1e-9,
        "{:?} vs {want:?}",
        centres[0]
    );
}

#[test]
fn what_held_the_corner_holds_a_point_kept_there() {
    let (mut sys, ids) = path(&[v(0.0, 0.0, 0.0), v(100.0, 0.0, 0.0), v(100.0, 0.0, 80.0)]);
    let third = curve(
        &mut sys,
        &[v(100.0, 0.0, 0.0), v(100.0, 50.0, 0.0)],
        CurveShape::Through,
    );
    let (a0, a1, b0, t0) = (
        pt(&sys, ids[0], 0),
        pt(&sys, ids[0], 1),
        pt(&sys, ids[1], 0),
        pt(&sys, third, 0),
    );
    // The third line joined to both ends at the corner: one joint once they are one point.
    let ja = con(&mut sys, WireKind::Coincident, &[a1, t0]);
    let jb = con(&mut sys, WireKind::Coincident, &[t0, b0]);
    let fix = con(
        &mut sys,
        WireKind::Fix {
            at: v(100.0, 0.0, 0.0),
        },
        &[b0],
    );
    let length = con(&mut sys, WireKind::Distance { value: 100.0 }, &[a0, a1]);
    let (out, done) = fillet(&sys, ids[0], ids[1], 20.0);
    let corner = done.corner.expect("the corner is kept");
    let k = pt(&out, corner, 0);
    assert_eq!(out.curves[corner].len, 1);
    assert_eq!(out.points[k], v(100.0, 0.0, 0.0));
    let new = |old: usize| done.constraints[old].unwrap();
    assert_eq!(done.constraints[0], None, "the lines' joint goes");
    assert_eq!(
        done.constraints[jb], None,
        "the second joint repeats the first"
    );
    assert_eq!(done.moved, vec![new(ja), new(fix), new(length)]);
    let ops = |i: usize| out.constraints[i].operands.clone().unwrap();
    assert_eq!(ops(new(ja)), vec![Operand::Moving(k), Operand::Moving(t0)]);
    assert_eq!(ops(new(fix)), vec![Operand::Moving(k)]);
    // The line's length is measured to the sharp corner still: 100.
    assert_eq!(
        ops(new(length)),
        vec![Operand::Moving(a0), Operand::Moving(k)]
    );
    for l in &ids {
        let (s, e) = (pt(&out, *l, 0), pt(&out, *l, 1));
        let on_line = WireConstraint {
            kind: WireKind::PointOnLine,
            operands: Some(vec![
                Operand::Moving(k),
                Operand::Moving(s),
                Operand::Moving(e),
            ]),
        };
        assert!(out.constraints.contains(&on_line));
    }
    assert!(holds_all(&out));
}

#[test]
fn two_fixed_ends_become_one_fixed_point_and_equal_lines_stay_equal() {
    let (mut sys, ids) = path(&[v(0.0, 0.0, 0.0), v(100.0, 0.0, 0.0), v(100.0, 0.0, 100.0)]);
    let (a0, a1, b0, b1) = (
        pt(&sys, ids[0], 0),
        pt(&sys, ids[0], 1),
        pt(&sys, ids[1], 0),
        pt(&sys, ids[1], 1),
    );
    let first = con(
        &mut sys,
        WireKind::Fix {
            at: v(100.0, 0.0, 0.0),
        },
        &[a1],
    );
    let second = con(
        &mut sys,
        WireKind::Fix {
            at: v(100.0, 0.0, 0.0),
        },
        &[b0],
    );
    let equal = con(&mut sys, WireKind::Equal { arcs: false }, &[a0, a1, b0, b1]);
    let (out, done) = fillet(&sys, ids[0], ids[1], 20.0);
    let k = pt(&out, done.corner.unwrap(), 0);
    let fixes: Vec<usize> = out
        .constraints
        .iter()
        .enumerate()
        .filter(|(_, c)| matches!(c.kind, WireKind::Fix { .. }))
        .map(|(i, _)| i)
        .collect();
    assert_eq!(fixes, vec![done.constraints[first].unwrap()]);
    assert_eq!(
        out.constraints[fixes[0]].operands,
        Some(vec![Operand::Moving(k)])
    );
    assert_eq!(
        done.constraints[second], None,
        "it said the same as the first"
    );
    assert_eq!(done.moved, vec![fixes[0]]);
    assert!(done.constraints[equal].is_some());
    let (pa, qa) = ends(&out, ids[0]);
    let (pb, qb) = ends(&out, ids[1]);
    assert!((pa.distance(qa) - 80.0).abs() < 1e-9 && (pb.distance(qb) - 80.0).abs() < 1e-9);
    assert!(holds_all(&out));
}

#[test]
fn what_cannot_be_rounded_is_refused_by_cause() {
    let (mut sys, ids) = path(&[v(0.0, 0.0, 0.0), v(100.0, 0.0, 0.0), v(100.0, 0.0, 80.0)]);
    let (a, b) = (ids[0], ids[1]);
    assert_eq!(refused(&sys, a, a, 5.0), FilletRefusal::SameLine);
    assert_eq!(refused(&sys, a, 99, 5.0), FilletRefusal::NotLines);
    // Lines by name, of points that are not there.
    for first in [sys.points.len() - 1, sys.points.len(), usize::MAX] {
        let mut sys = sys.clone();
        sys.curves[b].first = first;
        assert_eq!(refused(&sys, a, b, 5.0), FilletRefusal::NotLines);
        assert_eq!(refused(&sys, b, a, 5.0), FilletRefusal::NotLines);
    }
    // 80 mm of the second line is all of it.
    assert!(matches!(
        refused(&sys, a, b, 80.0),
        FilletRefusal::Corner(CornerRefusal::TooLarge { which: 1, needs, .. }) if (needs - 80.0).abs() < 1e-9
    ));
    assert!(matches!(
        refused(&sys, a, b, 1e12),
        FilletRefusal::Corner(CornerRefusal::TooLarge { .. })
    ));
    for r in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            refused(&sys, a, b, r),
            FilletRefusal::Corner(CornerRefusal::BadRadius)
        );
    }
    let apart = curve(
        &mut sys,
        &[v(0.0, 50.0, 0.0), v(0.0, 50.0, 40.0)],
        CurveShape::Through,
    );
    assert_eq!(refused(&sys, a, apart, 5.0), FilletRefusal::NoSharedEnd);
    let arc = curve(
        &mut sys,
        &[
            v(100.0, 0.0, 80.0),
            v(110.0, 0.0, 90.0),
            v(100.0, 0.0, 100.0),
        ],
        CurveShape::Arc,
    );
    assert_eq!(refused(&sys, b, arc, 5.0), FilletRefusal::NotLines);
    let (b0, b1, p0, p1) = (
        pt(&sys, b, 0),
        pt(&sys, b, 1),
        pt(&sys, apart, 0),
        pt(&sys, apart, 1),
    );
    let equal = con(&mut sys, WireKind::Equal { arcs: false }, &[b0, b1, p0, p1]);
    assert_eq!(
        refused(&sys, a, b, 5.0),
        FilletRefusal::HeldEqual { constraint: equal }
    );

    // Joined, but apart: the system is not solved there.
    let (mut sys, ids) = path(&[v(0.0, 0.0, 0.0), v(100.0, 0.0, 0.0), v(100.0, 0.0, 80.0)]);
    let b0 = pt(&sys, ids[1], 0);
    sys.points[b0] = v(100.0, 0.0, 1e-3);
    assert_eq!(
        refused(&sys, ids[0], ids[1], 5.0),
        FilletRefusal::JoinedApart
    );

    // Both ends at the corner fixed, placed unalike (the caller's expressions): neither goes.
    let (mut sys, ids) = path(&[v(0.0, 0.0, 0.0), v(100.0, 0.0, 0.0), v(100.0, 0.0, 80.0)]);
    let (a1, b0) = (pt(&sys, ids[0], 1), pt(&sys, ids[1], 0));
    let by_number = con(
        &mut sys,
        WireKind::Fix {
            at: v(100.0, 0.0, 0.0),
        },
        &[a1],
    );
    let by_expression = con(
        &mut sys,
        WireKind::Fix {
            at: v(100.0, 0.0, 0.0),
        },
        &[b0],
    );
    let unalike = fillet_lines(&sys, ids[0], ids[1], 20.0, |i, j| {
        !([i, j] == [by_number, by_expression] || [i, j] == [by_expression, by_number])
    });
    assert_eq!(
        unalike.unwrap_err(),
        FilletRefusal::FixedApart {
            first: by_number,
            second: by_expression
        }
    );

    // In one straight line, and back along each other.
    let (sys, ids) = path(&[v(0.0, 0.0, 0.0), v(10.0, 0.0, 5.0), v(20.0, 0.0, 10.0)]);
    assert_eq!(
        refused(&sys, ids[0], ids[1], 2.0),
        FilletRefusal::Corner(CornerRefusal::Straight)
    );
    let (sys, ids) = path(&[v(0.0, 0.0, 0.0), v(10.0, 0.0, 5.0), v(4.0, 0.0, 2.0)]);
    assert_eq!(
        refused(&sys, ids[0], ids[1], 2.0),
        FilletRefusal::Corner(CornerRefusal::OnEachOther)
    );
    // Lines that barely turn: within a millionth of a radian they are one straight line; at a
    // hundred-thousandth the arc would be 0.0002 mm long, too slight to hold as built.
    for turn in [1e-8_f64, 1e-5] {
        let (sys, ids) = path(&[
            v(0.0, 0.0, 0.0),
            v(100.0, 0.0, 0.0),
            v(
                100.0 + 100.0 * fmath::cos(turn),
                100.0 * fmath::sin(turn),
                0.0,
            ),
        ]);
        let why = refused(&sys, ids[0], ids[1], 20.0);
        assert!(
            matches!(
                why,
                FilletRefusal::Corner(CornerRefusal::Straight | CornerRefusal::TooSlight)
            ),
            "{turn}: {why:?}"
        );
    }

    // A line already tangent to an arc at the corner end.
    let (sys, ids) = path(&[v(0.0, 0.0, 0.0), v(100.0, 0.0, 0.0), v(100.0, 0.0, 80.0)]);
    let (mut out, done) = fillet(&sys, ids[0], ids[1], 20.0);
    let from_tangent_point = curve(
        &mut out,
        &[v(80.0, 0.0, 0.0), v(80.0, 30.0, 0.0)],
        CurveShape::Through,
    );
    assert_eq!(
        refused(&out, ids[0], from_tangent_point, 5.0),
        FilletRefusal::AlreadyTangent {
            constraint: done.tangents[0]
        }
    );
}

#[test]
fn the_bend_follows_its_lines_when_they_are_solved_again() {
    // Fix the round's radius and the first line's far end, then move the second line's far
    // end: the solve keeps the arc tangent to both lines at radius 20.
    let (sys, ids) = path(&[v(0.0, 0.0, 0.0), v(100.0, 0.0, 0.0), v(100.0, 0.0, 80.0)]);
    let (mut out, done) = fillet(&sys, ids[0], ids[1], 20.0);
    let arc = [
        pt(&out, done.arc, 0),
        pt(&out, done.arc, 1),
        pt(&out, done.arc, 2),
    ];
    con(&mut out, WireKind::Radius { value: 20.0 }, &arc);
    let (a0, a1) = (pt(&out, ids[0], 0), pt(&out, ids[0], 1));
    for p in [a0, a1] {
        let at = out.points[p];
        con(&mut out, WireKind::Fix { at }, &[p]);
    }
    let far = pt(&out, ids[1], 1);
    con(
        &mut out,
        WireKind::Fix {
            at: v(130.0, 0.0, 80.0),
        },
        &[far],
    );
    let mut budget = Budget::new(super::WIRE_WORK);
    let solved = solve_wires(&out, None, true, &mut budget, &Stop::default()).unwrap();
    assert!(solved.report.ok, "{:?}", solved.report);
    let moved = WireSystem {
        points: solved.points,
        ..out
    };
    assert!(holds_all(&moved));
    let (_, radius, _) = arc_of(&moved, done.arc);
    assert!((radius - 20.0).abs() < 1e-5, "{radius}");
}
