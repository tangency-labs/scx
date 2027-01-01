// Written for solidcorex. Apache-2.0.
//! Truth tests: each solve's result checked against the closed form it must satisfy.

use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::vector3d::{Axis, Point3, Vec3};

use super::meter::BLOCK;
use super::solve::solve_in;
use super::{
    CurveShape, Operand, WireConstraint, WireCurve, WireKind, WirePlane, WireSolved, WireSystem,
    arc_through, solve_wires,
};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn near(a: Point3, b: Point3, tol: f64) -> bool {
    (a.x - b.x).abs() <= tol && (a.y - b.y).abs() <= tol && (a.z - b.z).abs() <= tol
}

fn line(sys: &mut WireSystem, a: Point3, b: Point3) -> (usize, usize) {
    let first = sys.points.len();
    sys.points.extend([a, b]);
    sys.curves.push(WireCurve {
        first,
        len: 2,
        shape: CurveShape::Through,
    });
    (first, first + 1)
}

fn arc(sys: &mut WireSystem, a: Point3, b: Point3, c: Point3) -> [usize; 3] {
    let first = sys.points.len();
    sys.points.extend([a, b, c]);
    sys.curves.push(WireCurve {
        first,
        len: 3,
        shape: CurveShape::Arc,
    });
    [first, first + 1, first + 2]
}

/// A sketch of points alone.
fn dots(points: &[Point3]) -> WireSystem {
    WireSystem {
        points: points.to_vec(),
        ..WireSystem::default()
    }
}

fn con(sys: &mut WireSystem, kind: WireKind, pts: &[usize]) -> usize {
    sys.constraints.push(WireConstraint {
        kind,
        operands: Some(pts.iter().map(|s| Operand::Moving(*s)).collect()),
    });
    sys.constraints.len() - 1
}

fn fix(sys: &mut WireSystem, s: usize) {
    let at = sys.points[s];
    con(sys, WireKind::Fix { at }, &[s]);
}

fn solve(sys: &WireSystem, hold: Option<usize>) -> WireSolved {
    let mut budget = Budget::new(super::WIRE_WORK);
    solve_wires(sys, hold, true, &mut budget, &Stop::default()).expect("not stopped")
}

fn len(a: Point3, b: Point3) -> f64 {
    let (dx, dy, dz) = (a.x - b.x, a.y - b.y, a.z - b.z);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[test]
fn free_points_keep_every_freedom() {
    let mut sys = WireSystem::default();
    line(&mut sys, p(0.0, 0.0, 0.0), p(1.0, 2.0, 3.0));
    let s = solve(&sys, None);
    assert!(s.report.ok);
    assert_eq!(s.report.dof, 6);
    assert_eq!(s.points, sys.points);
}

#[test]
fn a_length_dimension_moves_the_free_end_along_the_line() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(3.0, 4.0, 0.0));
    fix(&mut sys, a);
    con(&mut sys, WireKind::Distance { value: 10.0 }, &[a, b]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    assert_eq!(s.report.dof, 2);
    assert!(
        near(s.points[b], p(6.0, 8.0, 0.0), 1e-6),
        "{:?}",
        s.points[b]
    );
}

#[test]
fn a_point_on_a_line_drops_square_onto_it() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    sys.points.push(p(4.0, 3.0, 0.0));
    let q = sys.points.len() - 1;
    con(&mut sys, WireKind::PointOnLine, &[q, a, b]);
    let s = solve(&sys, None);
    assert!(s.report.ok);
    assert_eq!(s.report.dof, 1);
    assert!(
        near(s.points[q], p(4.0, 0.0, 0.0), 1e-6),
        "{:?}",
        s.points[q]
    );
}

#[test]
fn along_an_axis_the_ends_share_the_other_two_coordinates() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(100.0, 3.0, -2.0));
    con(&mut sys, WireKind::AlongAxis { axis: Axis::X }, &[a, b]);
    let s = solve(&sys, None);
    assert!(s.report.ok);
    assert_eq!(s.report.dof, 4);
    let (pa, pb) = (s.points[a], s.points[b]);
    assert!((pa.y - pb.y).abs() < 1e-6 && (pa.z - pb.z).abs() < 1e-6);
    assert!((pb.x - pa.x - 100.0).abs() < 1e-3);
}

#[test]
fn conflicting_fixes_fail_and_move_nothing() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    let axis = con(
        &mut sys,
        WireKind::AxisDistance {
            axis: Axis::X,
            reversed: false,
            value: 5.0,
        },
        &[a, b],
    );
    let s = solve(&sys, None);
    assert!(!s.report.ok);
    assert_eq!(s.report.failing, vec![axis]);
    assert_eq!(s.points, sys.points);
}

#[test]
fn a_held_point_stays_where_it_is_put() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(3.0, 4.0, 0.0));
    fix(&mut sys, a);
    con(&mut sys, WireKind::Distance { value: 5.0 }, &[a, b]);
    // Dragged to a place the length allows.
    sys.points[b] = p(0.0, 0.0, 5.0);
    let s = solve(&sys, Some(b));
    assert!(s.report.ok);
    assert!(near(s.points[b], p(0.0, 0.0, 5.0), 1e-9));
}

#[test]
fn a_radius_dimension_sets_the_circumradius() {
    let mut sys = WireSystem::default();
    let [s0, t, e] = arc(
        &mut sys,
        p(-5.0, 0.0, 0.0),
        p(0.0, 5.0, 0.0),
        p(5.0, 0.0, 0.0),
    );
    fix(&mut sys, s0);
    fix(&mut sys, e);
    con(&mut sys, WireKind::Radius { value: 8.0 }, &[s0, t, e]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    let (_, r) = arc_through(s.points[s0], s.points[t], s.points[e]).expect("an arc");
    assert!((r - 8.0).abs() < 1e-6, "{r}");
}

#[test]
fn an_arc_squeezed_into_a_line_fails() {
    let mut sys = WireSystem::default();
    let [s0, t, e] = arc(
        &mut sys,
        p(-5.0, 0.0, 0.0),
        p(0.0, 5.0, 0.0),
        p(5.0, 0.0, 0.0),
    );
    fix(&mut sys, s0);
    fix(&mut sys, e);
    let on = con(&mut sys, WireKind::PointOnLine, &[t, s0, e]);
    let s = solve(&sys, None);
    assert!(!s.report.ok);
    assert_eq!(s.report.failing, vec![on]);
    assert_eq!(s.points, sys.points);
}

#[test]
fn an_angle_turns_a_line() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let (c, d) = line(&mut sys, p(0.0, 0.0, 0.0), p(8.0, 6.0, 0.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    con(&mut sys, WireKind::Coincident, &[a, c]);
    let third = core::f64::consts::FRAC_PI_3;
    con(
        &mut sys,
        WireKind::Angle {
            a_reversed: false,
            b_reversed: false,
            value: third,
        },
        &[a, b, c, d],
    );
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    let (u, v) = (s.points[b] - s.points[a], s.points[d] - s.points[c]);
    let cos = u.dot(v) / (len(s.points[a], s.points[b]) * len(s.points[c], s.points[d]));
    assert!((cos - 0.5).abs() < 1e-6, "{cos}");
}

#[test]
fn perpendicular_lines_that_start_parallel_are_nudged_square() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let (c, d) = line(&mut sys, p(0.0, 5.0, 0.0), p(10.0, 5.0, 0.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    fix(&mut sys, c);
    con(&mut sys, WireKind::Perpendicular, &[a, b, c, d]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    let (u, v) = (s.points[b] - s.points[a], s.points[d] - s.points[c]);
    assert!(u.dot(v).abs() < 1e-5, "{:?}", s.points[d]);
}

#[test]
fn a_point_on_a_plane_and_its_distance_from_another() {
    let mut sys = WireSystem::default();
    sys.points.push(p(1.0, 2.0, 3.0));
    let n = Vec3::new(1.0, 0.0, 1.0) * (0.5f64).sqrt();
    let plane = WirePlane {
        origin: p(0.0, 0.0, 5.0),
        normal: n,
    };
    con(&mut sys, WireKind::OnPlane { plane }, &[0]);
    con(
        &mut sys,
        WireKind::PlaneDistance {
            plane: WirePlane::origin_square_to(Axis::Y),
            reversed: false,
            value: 4.0,
        },
        &[0],
    );
    let s = solve(&sys, None);
    assert!(s.report.ok);
    assert_eq!(s.report.dof, 1);
    let q = s.points[0];
    assert!(
        (q.x + q.z - 5.0).abs() < 1e-6 && (q.y - 4.0).abs() < 1e-6,
        "{q:?}"
    );
}

#[test]
fn equal_lines_and_parallel_lines() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let (c, d) = line(&mut sys, p(0.0, 5.0, 0.0), p(4.0, 7.0, 1.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    fix(&mut sys, c);
    con(&mut sys, WireKind::Parallel, &[a, b, c, d]);
    con(&mut sys, WireKind::Equal { arcs: false }, &[a, b, c, d]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    assert_eq!(s.report.dof, 0);
    assert!(
        near(s.points[d], p(10.0, 5.0, 0.0), 1e-6),
        "{:?}",
        s.points[d]
    );
}

#[test]
fn operands_the_caller_could_not_place_fail() {
    let mut sys = WireSystem::default();
    line(&mut sys, p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    sys.constraints.push(WireConstraint {
        kind: WireKind::Coincident,
        operands: None,
    });
    let s = solve(&sys, None);
    assert!(!s.report.ok);
    assert_eq!(s.report.failing, vec![0]);
}

#[test]
fn a_point_held_to_fixed_geometry() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(1.0, 1.0, 1.0), p(10.0, 0.0, 0.0));
    sys.constraints.push(WireConstraint {
        kind: WireKind::Coincident,
        operands: Some(vec![Operand::Moving(a), Operand::Fixed(p(50.0, 0.0, 0.0))]),
    });
    con(&mut sys, WireKind::Distance { value: 10.0 }, &[a, b]);
    let s = solve(&sys, None);
    assert!(s.report.ok);
    assert_eq!(s.report.dof, 2);
    assert!(near(s.points[a], p(50.0, 0.0, 0.0), 0.0));
    assert!((len(s.points[a], s.points[b]) - 10.0).abs() < 1e-6);
}

#[test]
fn the_arc_through_three_points() {
    let (c, r) = arc_through(p(1.0, 0.0, 2.0), p(0.0, 1.0, 2.0), p(-1.0, 0.0, 2.0)).expect("arc");
    assert!(near(c, p(0.0, 0.0, 2.0), 1e-12) && (r - 1.0).abs() < 1e-12);
    assert!(arc_through(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(2.0, 0.0, 0.0)).is_none());
}

#[test]
fn measures() {
    let at = [p(0.0, 0.0, 0.0), p(3.0, 4.0, 0.0)];
    assert_eq!(WireKind::Distance { value: 0.0 }.measure(&at), Some(5.0));
    let tri = [p(-5.0, 0.0, 0.0), p(0.0, 5.0, 0.0), p(5.0, 0.0, 0.0)];
    let r = WireKind::Radius { value: 0.0 }
        .measure(&tri)
        .expect("radius");
    assert!((r - 5.0).abs() < 1e-12);
    let rise = WireKind::PlaneAngle {
        plane: WirePlane::origin_square_to(Axis::Z),
        reversed: false,
        value: 0.0,
    }
    .measure(&[p(0.0, 0.0, 0.0), p(3.0_f64.sqrt(), 0.0, 1.0)])
    .expect("angle");
    assert!((rise - core::f64::consts::FRAC_PI_6).abs() < 1e-12);
}

/// An arc of radius 5 whose top a [`WireKind::Fix`] pulls down onto the line between its ends,
/// where no circle runs through its three points: its slots and the constraint's id.
fn flattened(sys: &mut WireSystem, y: f64) -> ([usize; 3], usize) {
    let slots = arc(sys, p(-5.0, y, 0.0), p(0.0, y + 5.0, 0.0), p(5.0, y, 0.0));
    let at = p(0.0, y, 0.0);
    (slots, con(sys, WireKind::Fix { at }, &[slots[1]]))
}

/// The constraints that failed, in id order, each named once.
fn failing(s: &WireSolved) -> Vec<usize> {
    let mut ids = s.report.failing.clone();
    ids.sort_unstable();
    assert!(ids.windows(2).all(|w| w[0] != w[1]), "named twice: {ids:?}");
    ids
}

/// Each curve that can't be built again puts back its own points and names what moved them.
/// However many do, with however few solved groups beside them, the rest is placed.
#[test]
fn a_fix_that_flattens_an_arc_holds_back_that_arc_alone() {
    for arcs in 0..4 {
        for groups in 0..3 {
            let mut sys = WireSystem::default();
            let (_, moved) = line(&mut sys, p(0.0, 0.0, 9.0), p(1.0, 0.0, 9.0));
            con(
                &mut sys,
                WireKind::Fix {
                    at: p(7.0, 0.0, 9.0),
                },
                &[moved],
            );
            let sized: Vec<_> = (0..groups)
                .map(|g| {
                    let y = f64::from(g);
                    let (a, b) = line(&mut sys, p(0.0, y, 5.0), p(1.0, y, 5.0));
                    fix(&mut sys, a);
                    con(&mut sys, WireKind::Distance { value: 3.0 }, &[a, b]);
                    (a, b)
                })
                .collect();
            let (flat, want): (Vec<_>, Vec<_>) = (0..arcs)
                .map(|k| flattened(&mut sys, 20.0 * f64::from(k)))
                .unzip();
            let s = solve(&sys, None);
            let case = format!("{arcs} arcs, {groups} groups: {:?}", s.report);
            assert_eq!(s.report.ok, arcs == 0, "{case}");
            assert_eq!(failing(&s), want, "{case}");
            assert_eq!(s.points[moved], p(7.0, 0.0, 9.0), "{case}");
            for (a, b) in sized {
                assert!((len(s.points[a], s.points[b]) - 3.0).abs() < 1e-6, "{case}");
            }
            for i in flat.into_iter().flatten() {
                assert_eq!(s.points[i], sys.points[i], "{case}");
            }
        }
    }
}

/// A line whose two ends are joined to one point has no length: the joins are named.
#[test]
fn joins_that_close_a_line_up_are_named() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let (c, d) = line(&mut sys, p(0.0, 3.0, 0.0), p(4.0, 3.0, 0.0));
    let joins = [
        con(&mut sys, WireKind::Coincident, &[a, c]),
        con(&mut sys, WireKind::Coincident, &[b, c]),
    ];
    con(
        &mut sys,
        WireKind::Fix {
            at: p(9.0, 3.0, 0.0),
        },
        &[d],
    );
    let s = solve(&sys, None);
    assert!(!s.report.ok);
    assert_eq!(failing(&s), joins);
    assert_eq!(s.points[d], p(9.0, 3.0, 0.0));
    for i in [a, b, c] {
        assert_eq!(s.points[i], sys.points[i]);
    }
}

/// A group solved against a place its anchor then has to leave goes back with it, and so does
/// a constraint between fixed points.
#[test]
fn what_reads_a_rejected_anchor_fails_with_it() {
    let mut sys = WireSystem::default();
    let ([_, top, _], flat) = flattened(&mut sys, 0.0);
    let (_, free) = line(&mut sys, p(0.0, 0.0, 9.0), p(3.0, 0.0, 9.0));
    let reads = con(&mut sys, WireKind::Distance { value: 2.0 }, &[top, free]);
    // Holds of the places the two are fixed at, and not of the one the arc's top goes back to.
    let (_, other) = line(&mut sys, p(8.0, 0.0, 9.0), p(9.0, 0.0, 0.0));
    con(
        &mut sys,
        WireKind::Fix {
            at: p(6.0, 0.0, 0.0),
        },
        &[other],
    );
    let between = con(&mut sys, WireKind::Distance { value: 6.0 }, &[top, other]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![flat, reads, between]);
    assert_eq!(s.points, sys.points);
}

/// The ends of a flattened arc were fixed where they stood, or a rounding beside it: they are
/// not what broke the arc, so what is measured from one of them still solves.
#[test]
fn an_anchor_that_never_moved_still_holds() {
    for off in [0.0, 1e-12, 0.9 * super::ACCEPT] {
        let mut sys = WireSystem::default();
        let ([start, _, end], flat) = flattened(&mut sys, 0.0);
        fix(&mut sys, start);
        let at = sys.points[end] + Vec3::new(off, 0.0, 0.0);
        con(&mut sys, WireKind::Fix { at }, &[end]);
        let (_, free) = line(&mut sys, p(0.0, 0.0, 9.0), p(8.0, 0.0, 0.0));
        con(&mut sys, WireKind::Distance { value: 2.0 }, &[end, free]);
        let s = solve(&sys, None);
        assert_eq!(failing(&s), vec![flat], "off by {off}");
        assert_eq!(s.points[end], at, "off by {off}");
        assert!((len(s.points[end], s.points[free]) - 2.0).abs() < 1e-6);
    }
}

/// A join that is a rounding off has no part in it either, where a group moved the point it holds:
/// here the arc's top, onto the line between the ends.
#[test]
fn a_join_a_rounding_off_is_not_blamed_for_what_a_group_moved() {
    for off in [0.0, 1e-12, 0.9 * super::ACCEPT] {
        let mut sys = WireSystem::default();
        let (from, top, to) = (p(-5.0, 0.0, 0.0), p(0.0, 5.0, 0.0), p(5.0, 0.0, 0.0));
        let [a, b, c] = arc(&mut sys, from, top, to);
        let (d, _) = line(&mut sys, top + Vec3::new(off, 0.0, 0.0), p(0.0, 9.0, 0.0));
        con(&mut sys, WireKind::Coincident, &[b, d]);
        fix(&mut sys, a);
        fix(&mut sys, c);
        let flat = con(&mut sys, WireKind::PointOnLine, &[b, a, c]);
        let s = solve(&sys, None);
        assert_eq!(failing(&s), vec![flat], "off by {off}");
        assert_eq!(s.points, sys.points, "off by {off}");
    }
}

/// A line shorter than a constraint may be off, closed up by a fix of one end: the other end,
/// fixed where it stood, has no part in that, and what is measured from it still solves.
#[test]
fn a_hair_of_a_line_closed_up_at_one_end_leaves_the_other() {
    let o = p(0.0, 0.0, 0.0);
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, o, p(0.5 * super::ACCEPT, 0.0, 0.0));
    fix(&mut sys, a);
    let shut = con(&mut sys, WireKind::Fix { at: o }, &[b]);
    let free = sys.points.len();
    sys.points.push(p(8.0, 0.0, 0.0));
    con(&mut sys, WireKind::Distance { value: 2.0 }, &[a, free]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![shut]);
    assert_eq!(s.points[..2], sys.points[..2]);
    assert!((len(s.points[a], s.points[free]) - 2.0).abs() < 1e-6);
}

/// A line closed up by joins that are each within what a constraint may be off: no one of them
/// is off by more, so all are named.
#[test]
fn joins_that_break_a_curve_only_together_are_all_named() {
    let mut sys = WireSystem::default();
    let step = Vec3::new(0.9 * super::ACCEPT, 0.0, 0.0);
    let o = p(0.0, 0.0, 0.0);
    let (a, b) = line(&mut sys, o, o + step + step);
    sys.points.push(o + step);
    let joins = vec![
        con(&mut sys, WireKind::Coincident, &[a, 2]),
        con(&mut sys, WireKind::Coincident, &[2, b]),
    ];
    let s = solve(&sys, None);
    assert_eq!(failing(&s), joins);
    assert_eq!(s.points, sys.points);
}

/// Constraints between fixed points give one answer in every order they are listed.
#[test]
fn constraints_between_fixed_points_fail_alike_in_any_order() {
    // Three points fixed 1 mm on from where they are, 10 mm apart. The first distance holds,
    // the second doesn't.
    let kinds = [(10.0, [0, 1]), (12.0, [1, 2])];
    for order in [[0, 1], [1, 0]] {
        let mut sys = WireSystem::default();
        for i in 0..3 {
            let x = 10.0 * f64::from(i);
            sys.points.push(p(x, 0.0, 0.0));
        }
        for i in 0..3 {
            let at = sys.points[i] + Vec3::new(1.0, 0.0, 0.0);
            con(&mut sys, WireKind::Fix { at }, &[i]);
        }
        let mut ids = Vec::new();
        for k in order {
            let (value, ends) = kinds[k];
            ids.push(con(&mut sys, WireKind::Distance { value }, &ends));
        }
        let s = solve(&sys, None);
        assert!(!s.report.ok);
        assert_eq!(failing(&s), ids, "{order:?}");
        assert_eq!(s.points, sys.points, "{order:?}");
    }
}

/// A point that is no number ends the solve like any other curve that can't be built.
#[test]
fn a_curve_through_no_number_holds_back_itself_alone() {
    let mut sys = WireSystem::default();
    line(&mut sys, p(f64::NAN, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let (_, b) = line(&mut sys, p(0.0, 5.0, 0.0), p(1.0, 5.0, 0.0));
    let at = p(6.0, 5.0, 0.0);
    con(&mut sys, WireKind::Fix { at }, &[b]);
    let s = solve(&sys, None);
    assert!(!s.report.ok);
    assert_eq!(s.points[b], at);
}

/// A group the work doesn't reach stays, with no constraint said to conflict; a fixed point
/// needs no solve.
#[test]
fn a_group_out_of_work_stays_where_it_was() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(1.0, 2.0, 3.0));
    fix(&mut sys, a);
    con(&mut sys, WireKind::Distance { value: 9.0 }, &[a, b]);
    let (_, d) = line(&mut sys, p(0.0, 5.0, 0.0), p(1.0, 5.0, 0.0));
    let at = p(6.0, 5.0, 0.0);
    con(&mut sys, WireKind::Fix { at }, &[d]);
    // What is kept back to judge the points: four readings of them and of the two lines.
    let mut kept = Budget::new(4 * (4 + 2 * 2));
    let s = solve_wires(&sys, None, true, &mut kept, &Stop::default()).expect("runs");
    assert!(!s.report.ok && s.report.out_of_time, "{:?}", s.report);
    assert_eq!(s.report.failing, Vec::<usize>::new());
    assert_eq!((s.points[b], s.points[d]), (sys.points[b], at));
}

/// With work for one of two groups, the one with the first point is placed, whichever way a join
/// names its points.
#[test]
fn the_group_the_work_reaches_does_not_depend_on_how_a_join_is_named() {
    let run = |join: [usize; 2], lengths: &[[usize; 2]], grant: u64| {
        let mut sys = dots(&[0.0, 1.0, 10.0, 11.0, 0.0].map(|x| p(x, 0.0, 0.0)));
        con(&mut sys, WireKind::Coincident, &join);
        for ends in lengths {
            con(&mut sys, WireKind::Distance { value: 3.0 }, ends);
        }
        let mut budget = Budget::new(grant);
        let s = solve_wires(&sys, None, false, &mut budget, &Stop::default()).expect("runs");
        (s, sys, budget.used())
    };
    for join in [[0, 4], [4, 0]] {
        let (alone, _, used) = run(join, &[[0, 1]], super::WIRE_WORK);
        assert!(alone.report.ok, "{join:?}: {:?}", alone.report);
        // One less than the first group's solve takes, which ends after the step that passes it.
        // Of the five points one reading is charged and four are kept back.
        let (s, sys, _) = run(join, &[[0, 1], [2, 3]], used + 3 * 5 - 1);
        assert!(s.report.out_of_time, "{join:?}: {:?}", s.report);
        assert_eq!(s.points[..2], alone.points[..2], "{join:?}");
        assert_eq!(s.points[4], s.points[0], "{join:?}");
        assert_eq!(s.points[2..4], sys.points[2..4], "{join:?}");
    }
}

/// Where what is kept back for the placing ends the solves, the work charged is what was done:
/// the solve's step and the placing's reading, each once. The fix is placed all the same.
#[test]
fn work_that_ends_a_solve_is_charged_as_spent() {
    let n = 9;
    let run = |group: bool, fixed: bool, count: bool, grant: u64| {
        let mut sys = dots(&[]);
        sys.points = (0..n).map(|i| p(4.0 * i as f64, 0.0, 0.0)).collect();
        if group {
            con(&mut sys, WireKind::Distance { value: 1.0 }, &[0, 1]);
        }
        let at = p(4.0, 7.0, 0.0);
        if fixed {
            con(&mut sys, WireKind::Fix { at }, &[n - 1]);
        }
        let mut budget = Budget::new(grant);
        let s = solve_wires(&sys, None, count, &mut budget, &Stop::default()).expect("runs");
        let still = s.points[..n - 1] == sys.points[..n - 1];
        (s.report, still, s.points[n - 1] == at, budget.used())
    };
    let kept = 4 * n as u64;
    for count in [false, true] {
        let (rep, still, put, all) = run(true, true, count, super::WIRE_WORK);
        assert!(rep.ok && !still && put, "{rep:?}");
        for grant in n as u64..=kept {
            let (rep, still, put, both) = run(true, true, count, grant);
            assert!(
                rep.out_of_time && rep.failing.is_empty(),
                "{grant}: {rep:?}"
            );
            assert!(still && put, "{grant}");
            let (.., solve) = run(true, false, count, grant);
            let (.., placing) = run(false, true, count, grant);
            assert!(
                solve > 0 && placing == n as u64,
                "{grant}: {solve}, {placing}"
            );
            assert_eq!(both, solve + placing, "{grant}");
            assert!(both < all, "{grant}: {both} of {all}");
        }
    }
}

/// A curve that names more points than there are is left alone, however many it names.
#[test]
fn a_curve_past_the_last_point_is_left_out() {
    let mut sys = WireSystem::default();
    let (_, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    for (first, len) in [(0, 3), (0, usize::MAX), (usize::MAX, 2), (9, 0)] {
        let shape = CurveShape::Through;
        sys.curves.push(WireCurve { first, len, shape });
    }
    let at = p(4.0, 0.0, 0.0);
    con(&mut sys, WireKind::Fix { at }, &[b]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    assert_eq!(s.points[b], at);
}

/// An arc fixed 5 mm up from where it stands, still an arc: its slots and the three fixes.
fn raised(sys: &mut WireSystem) -> ([usize; 3], [usize; 3]) {
    let was = [p(-5.0, 0.0, 9.0), p(0.0, 5.0, 9.0), p(5.0, 0.0, 9.0)];
    let slots = arc(sys, was[0], was[1], was[2]);
    let up = Vec3::new(0.0, 5.0, 0.0);
    let ids = [0, 1, 2].map(|i| con(sys, WireKind::Fix { at: was[i] + up }, &[slots[i]]));
    (slots, ids)
}

/// A curve that stands as moved is judged again once a point of it goes back. The raised arc's
/// top goes back with the flattened one it is measured from, onto the line between the ends
/// that moved up, so they go back too. Whichever arc is listed first.
#[test]
fn a_curve_is_judged_again_when_a_point_of_it_goes_back() {
    for flat_first in [true, false] {
        let mut sys = WireSystem::default();
        let early = flat_first.then(|| flattened(&mut sys, 0.0));
        let ([_, top, _], [start, _, end]) = raised(&mut sys);
        let ([_, pulled, _], flat) = early.unwrap_or_else(|| flattened(&mut sys, 0.0));
        // Of the places they are fixed at, (0, 10, 9) and (0, 0, 0).
        let value = 181.0_f64.sqrt();
        let between = con(&mut sys, WireKind::Distance { value }, &[top, pulled]);
        let s = solve(&sys, None);
        let mut want = vec![flat, between, start, end];
        want.sort_unstable();
        assert_eq!(failing(&s), want, "flat first: {flat_first}");
        assert_eq!(s.points, sys.points, "flat first: {flat_first}");
    }
}

/// Arcs that go back one a round, each with a point of one long spline: what is read to judge
/// them grows as the sketch does, not as its square.
#[test]
fn a_spline_whose_points_go_back_one_by_one_is_read_in_parts() {
    let used = |n: usize| {
        let mut sys = WireSystem::default();
        let ([_, first, _], _) = flattened(&mut sys, 0.0);
        let (mut last, mut last_at) = (first, p(0.0, 0.0, 0.0));
        let mut ends = Vec::new();
        for _ in 0..n {
            // Its top is measured from the end of the arc before. Once that is back, so is the
            // top, and then the arc is flat.
            let ([_, top, end], _) = raised(&mut sys);
            let value = len(p(0.0, 10.0, 9.0), last_at);
            con(&mut sys, WireKind::Distance { value }, &[top, last]);
            (last, last_at) = (end, p(5.0, 5.0, 9.0));
            ends.push(end);
        }
        let first = sys.points.len();
        for (k, end) in ends.into_iter().enumerate() {
            let apart = Vec3::new(0.0, 0.0, 9.0 + k as f64);
            sys.points.push(p(5.0, 0.0, 0.0) + apart);
            // Holds of the places the two are fixed at, and of those they go back to.
            let slot = first + k;
            let at = p(5.0, 5.0, 0.0) + apart;
            con(&mut sys, WireKind::Fix { at }, &[slot]);
            let value = k as f64;
            con(&mut sys, WireKind::Distance { value }, &[end, slot]);
        }
        sys.curves.push(WireCurve {
            first,
            len: n,
            shape: CurveShape::Through,
        });
        let mut budget = Budget::new(super::WIRE_WORK);
        let s = solve_wires(&sys, None, false, &mut budget, &Stop::default()).expect("runs");
        assert!(!s.report.ok);
        assert_eq!(s.points, sys.points, "{n} arcs");
        budget.used()
    };
    let (few, many) = (used(100), used(400));
    assert!(few > 0 && many <= 5 * few, "{few}, {many}");
}

/// A spline that two fixes closed up waits while arcs with a point on it go back one a round, each
/// by one fix: it is not read whole each time. Once nothing else has to go back, its fixes do.
#[test]
fn a_spline_broken_by_two_fixes_waits_unread() {
    let used = |n: usize| {
        let mut sys = WireSystem::default();
        let ([_, first, _], _) = flattened(&mut sys, 0.0);
        let (mut last, mut last_at) = (first, p(0.0, 0.0, 0.0));
        let mut ends = Vec::new();
        for k in 1..=n {
            let z = 9.0 * k as f64;
            let was = [p(-5.0, 0.0, z), p(0.0, 5.0, z), p(5.0, 0.0, z)];
            let [_, top, end] = arc(&mut sys, was[0], was[1], was[2]);
            // With its top where it was, the arc is flat.
            let (top_at, end_at) = (p(0.0, 6.0, z), p(5.0, 10.0, z));
            con(&mut sys, WireKind::Fix { at: top_at }, &[top]);
            con(&mut sys, WireKind::Fix { at: end_at }, &[end]);
            let value = len(top_at, last_at);
            con(&mut sys, WireKind::Distance { value }, &[top, last]);
            (last, last_at) = (end, end_at);
            ends.push(end);
        }
        let first = sys.points.len();
        sys.points.extend([p(-50.0, 0.0, 0.0), p(-40.0, 0.0, 0.0)]);
        let at = p(-45.0, 0.0, 0.0);
        for slot in [first, first + 1] {
            con(&mut sys, WireKind::Fix { at }, &[slot]);
        }
        for end in ends {
            let slot = sys.points.len();
            sys.points.push(sys.points[end]);
            con(&mut sys, WireKind::Coincident, &[end, slot]);
        }
        sys.curves.push(WireCurve {
            first,
            len: n + 2,
            shape: CurveShape::Through,
        });
        let mut budget = Budget::new(super::WIRE_WORK);
        let s = solve_wires(&sys, None, false, &mut budget, &Stop::default()).expect("runs");
        assert!(!s.report.ok);
        assert_eq!(s.points, sys.points, "{n} arcs");
        budget.used()
    };
    let (few, many) = (used(100), used(400));
    assert!(few > 0 && many <= 5 * few, "{few}, {many}");
}

/// The join that closed a line up is named, also where its points are solved with a group. One
/// that already held is not: it moved its points by a rounding at most.
#[test]
fn a_join_solved_with_a_group_is_named_when_it_breaks_a_curve() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let (c, d) = line(&mut sys, p(1e-12, 0.0, 0.0), p(0.0, 3.0, 0.0));
    con(&mut sys, WireKind::Coincident, &[a, c]);
    let closes = con(&mut sys, WireKind::Coincident, &[a, b]);
    let group = con(&mut sys, WireKind::Distance { value: 3.0 }, &[a, d]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![closes, group]);
    assert_eq!(s.points, sys.points);
}

/// Two arcs are flattened by one shared point, the second with the help of a fix. The point has
/// to go back for the first arc's sake, and the second stands then, so its fix holds whichever is
/// listed first.
#[test]
fn only_what_has_to_goes_back_in_any_order_of_the_curves() {
    for second_first in [false, true] {
        let mut sys = WireSystem::default();
        let [a, m, b] = arc(
            &mut sys,
            p(-5.0, 0.0, 0.0),
            p(0.0, 5.0, 0.0),
            p(5.0, 0.0, 0.0),
        );
        let [_, n, d] = arc(
            &mut sys,
            p(-5.0, 20.0, 0.0),
            p(0.0, 25.0, 0.0),
            p(5.0, 20.0, 0.0),
        );
        fix(&mut sys, a);
        fix(&mut sys, b);
        let want = vec![
            con(&mut sys, WireKind::PointOnLine, &[m, a, b]),
            con(&mut sys, WireKind::Coincident, &[m, n]),
        ];
        let at = p(5.0, -20.0, 0.0);
        con(&mut sys, WireKind::Fix { at }, &[d]);
        if second_first {
            sys.curves.reverse();
        }
        let s = solve(&sys, None);
        assert_eq!(failing(&s), want, "second first: {second_first}");
        sys.points[d] = at;
        assert_eq!(s.points, sys.points, "second first: {second_first}");
    }
}

/// Two points fixed where they stand, and a length between them that is not theirs: it is named,
/// and nothing moves for it, so what is measured from either of them still solves, listed before
/// it or after. From a point that was fixed elsewhere nothing does: that one goes back.
#[test]
fn what_is_measured_from_a_point_that_never_moved_still_holds() {
    for (moved, wrong_first) in [(false, false), (false, true), (true, false), (true, true)] {
        let from = p(if moved { 1.0 } else { 0.0 }, 0.0, 0.0);
        let mut sys = dots(&[from, p(5.0, 0.0, 0.0), p(0.0, 5.0, 0.0), p(0.0, 0.0, 9.0)]);
        let hold = |sys: &mut WireSystem, value: f64, ends: [usize; 2]| {
            con(sys, WireKind::Distance { value }, &ends)
        };
        for i in 0..3 {
            let at = if i == 0 {
                p(0.0, 0.0, 0.0)
            } else {
                sys.points[i]
            };
            con(&mut sys, WireKind::Fix { at }, &[i]);
        }
        let first = wrong_first.then(|| hold(&mut sys, 7.0, [0, 1]));
        let read = [hold(&mut sys, 5.0, [0, 2]), hold(&mut sys, 4.0, [0, 3])];
        let wrong = first.unwrap_or_else(|| hold(&mut sys, 7.0, [0, 1]));
        let s = solve(&sys, None);
        let case = format!("moved {moved}, wrong first {wrong_first}");
        assert!(!s.report.ok, "{case}");
        let mut want = vec![wrong];
        if moved {
            want.extend(read);
            want.sort_unstable();
            assert_eq!(s.points, sys.points, "{case}");
        } else {
            assert_eq!(s.points[..3], sys.points[..3], "{case}");
            assert!((len(s.points[0], s.points[3]) - 4.0).abs() < 1e-6, "{case}");
        }
        assert_eq!(failing(&s), want, "{case}");
    }
}

/// A point fixed exactly where it stands and once more a rounding off it doesn't move, whichever
/// fix is listed first, so a length that isn't its own takes nothing else back.
#[test]
fn a_point_fixed_where_it_stands_stays_in_any_order_of_its_fixes() {
    for last in [2.0, 2.5] {
        let run = |places: [f64; 2]| {
            let mut sys = dots(&[0.0, 1.0, 3.0].map(|x| p(x, 0.0, 0.0)));
            let (c, d) = (2, sys.points.len());
            sys.points.push(p(4.0, 0.0, 0.0));
            sys.curves.push(WireCurve {
                first: c,
                len: 2,
                shape: CurveShape::Through,
            });
            let hold = |sys: &mut WireSystem, s: usize, x: f64| {
                let at = p(x, 0.0, 0.0);
                con(sys, WireKind::Fix { at }, &[s])
            };
            hold(&mut sys, 0, 0.0);
            for x in places {
                hold(&mut sys, 1, x);
            }
            let ends = [hold(&mut sys, c, 2.0), hold(&mut sys, d, last)];
            let wrong = con(&mut sys, WireKind::Distance { value: 5.0 }, &[0, 1]);
            let right = con(&mut sys, WireKind::Distance { value: 1.0 }, &[1, c]);
            (solve(&sys, None), sys, ends, wrong, right)
        };
        let (exact, sys, ends, wrong, right) = run([1.0, 1.000_000_3]);
        let (near, ..) = run([1.000_000_3, 1.0]);
        assert_eq!(exact.points, near.points, "last at {last}");
        assert_eq!(failing(&exact), failing(&near), "last at {last}");
        if last > 2.0 {
            let want = [0.0, 1.0, 2.0, 2.5].map(|x| p(x, 0.0, 0.0));
            assert_eq!(exact.points, want);
            assert_eq!(failing(&exact), [wrong]);
        } else {
            // The line closes up by its two fixes together, so both go back with what is
            // measured from them.
            assert_eq!(exact.points, sys.points);
            assert_eq!(failing(&exact), [ends[0], ends[1], wrong, right]);
        }
    }
}

/// `n` points in a row, the first put on the second, and curves through the first 2, 3, .. `n`.
fn prefixes(n: usize) -> WireSystem {
    let mut sys = dots(&[]);
    sys.points = (0..n).map(|i| p(i as f64, 0.0, 0.0)).collect();
    sys.curves = (2..=n)
        .map(|len| WireCurve {
            first: 0,
            len,
            shape: CurveShape::Through,
        })
        .collect();
    let at = p(1.0, 0.0, 0.0);
    con(&mut sys, WireKind::Fix { at }, &[0]);
    sys
}

/// Curves that share their points are read within the work given, each point paid for first.
/// Without enough of it every point stays and no constraint is said to conflict.
#[test]
fn curves_over_the_same_points_are_read_within_the_work() {
    for n in [256_usize, 512, 1024] {
        let sys = prefixes(n);
        let run = |grant: u64| {
            let mut budget = Budget::new(grant);
            let s = solve_wires(&sys, None, false, &mut budget, &Stop::default()).expect("runs");
            assert_eq!(s.points, sys.points, "{n} points, {grant}");
            assert!(!s.report.ok);
            assert!(budget.used() <= grant, "{n}: {} of {grant}", budget.used());
            (s.report, budget.used())
        };
        let read = (n * (n + 1) / 2 - 1) as u64;
        for grant in [0, 1, n as u64, read / 2, read] {
            let (rep, _) = run(grant);
            assert!(rep.out_of_time && rep.failing.is_empty(), "{n}, {grant}");
        }
        let (rep, used) = run(super::WIRE_WORK);
        assert!(!rep.out_of_time && rep.failing == [0], "{n}: {rep:?}");
        assert!(used <= 5 * read, "{n}: {used} for {read}");
    }
}

/// Where the work ends after a group was solved, its points stay too and it takes no freedoms.
#[test]
fn a_group_whose_place_is_not_judged_takes_no_freedoms() {
    let mut sys = prefixes(64);
    let (a, b) = line(&mut sys, p(0.0, 9.0, 0.0), p(3.0, 9.0, 0.0));
    con(&mut sys, WireKind::Distance { value: 5.0 }, &[a, b]);
    let run = |grant: u64| {
        let mut budget = Budget::new(grant);
        let s = solve_wires(&sys, None, true, &mut budget, &Stop::default()).expect("runs");
        (s, budget.used())
    };
    let (all, used) = run(super::WIRE_WORK);
    let free = 3 * (sys.points.len() - 1);
    assert_eq!((all.report.dof, all.report.out_of_time), (free - 1, false));
    for grant in 0..used {
        let (s, _) = run(grant);
        if s.points == sys.points {
            assert_eq!(s.report.dof, free, "{grant} of {used}");
        }
    }
    let (s, _) = run(used - 1);
    assert!(s.report.out_of_time && s.points == sys.points);
}

/// Whatever work a sketch of several rounds is given, it is placed as with all of it or not at
/// all, and only what fails with all of it is named.
#[test]
fn work_that_ends_in_any_round_places_nothing() {
    let mut sys = WireSystem::default();
    let ([_, top, _], _) = raised(&mut sys);
    let ([_, pulled, _], _) = flattened(&mut sys, 0.0);
    let value = len(p(0.0, 10.0, 9.0), p(0.0, 0.0, 0.0));
    con(&mut sys, WireKind::Distance { value }, &[top, pulled]);
    let (_, far) = line(&mut sys, p(0.0, 50.0, 0.0), p(1.0, 50.0, 0.0));
    let at = p(7.0, 50.0, 0.0);
    con(&mut sys, WireKind::Fix { at }, &[far]);
    let run = |grant: u64| {
        let mut budget = Budget::new(grant);
        let s = solve_wires(&sys, None, false, &mut budget, &Stop::default()).expect("runs");
        (s, budget.used())
    };
    let (all, used) = run(super::WIRE_WORK);
    assert!(!all.report.ok && !all.report.out_of_time);
    assert_eq!(all.points[far], at);
    let fails = failing(&all);
    let mut named_early = false;
    for grant in 0..used {
        let (s, spent) = run(grant);
        assert!(spent <= grant && s.report.out_of_time, "{grant} of {used}");
        assert_eq!(s.points, sys.points, "{grant} of {used}");
        assert!(s.report.failing.iter().all(|id| fails.contains(id)));
        named_early |= !s.report.failing.is_empty();
    }
    // Some of them ended after a round had found what fails.
    assert!(named_early);
    let (s, _) = run(used);
    assert_eq!(failing(&s), fails);
    assert_eq!(s.points, all.points);
}

/// One long spline is read in blocks: the stop is asked in each, and ends the solve wherever it
/// is set.
#[test]
fn a_long_spline_is_stopped_between_its_blocks() {
    let n = 50_000;
    let mut sys = prefixes(n);
    sys.curves.drain(..n - 2);
    let run = |stop_at: usize, limit: f64| {
        let (asked, mut work) = (AtomicUsize::new(0), 0.0);
        let ask = || {
            if asked.fetch_add(1, Relaxed) >= stop_at {
                Err(Stopped)
            } else {
                Ok(())
            }
        };
        let s = solve_in(&sys, None, false, limit, &mut work, &Stop::default(), &ask);
        (s, asked.load(Relaxed), work)
    };
    let (all, asks, work) = run(usize::MAX, f64::INFINITY);
    assert_eq!(all.expect("runs").report.failing, [0]);
    assert!(
        asks as f64 >= work / (2 * BLOCK) as f64,
        "{asks} for {work}"
    );
    for stop_at in [0, 1, asks / 2, asks - 1] {
        let (s, asked, _) = run(stop_at, f64::INFINITY);
        assert!(s.is_err() && asked == stop_at + 1, "{stop_at} of {asks}");
    }
    for limit in [0.0, n as f64, 1.5 * n as f64, work - 1.0] {
        let (s, _, used) = run(usize::MAX, limit);
        let s = s.expect("runs");
        assert!(used <= limit && s.report.out_of_time, "{used} of {limit}");
        assert_eq!(s.points, sys.points);
    }
}

/// A constraint between fixed places alone is judged like any other: a join of two and a fix
/// of one hold where they are met.
#[test]
fn a_join_or_fix_of_fixed_places_is_judged() {
    let (here, there) = (p(1.0, 2.0, 3.0), p(1.0, 2.0, 8.0));
    for (to, met) in [(here, true), (there, false)] {
        for (kind, operands) in [
            (WireKind::Coincident, vec![here, to]),
            (WireKind::Fix { at: to }, vec![here]),
            (WireKind::Distance { value: 0.0 }, vec![here, to]),
        ] {
            let mut sys = WireSystem::default();
            let operands = Some(operands.into_iter().map(Operand::Fixed).collect());
            sys.constraints.push(WireConstraint { kind, operands });
            let s = solve(&sys, None);
            assert_eq!(s.report.ok, met, "{kind:?}");
            assert_eq!(s.report.failing.is_empty(), met, "{kind:?}");
        }
    }
}

/// Every kind fails when it is given one point too few or too many, and the rest is solved.
#[test]
fn a_constraint_with_the_wrong_number_of_points_fails() {
    let plane = WirePlane::origin_square_to(Axis::Z);
    let (reversed, value) = (false, 1.0);
    let kinds = [
        WireKind::Coincident,
        WireKind::PointOnLine,
        WireKind::Fix {
            at: p(1.0, 1.0, 1.0),
        },
        WireKind::AlongAxis { axis: Axis::X },
        WireKind::Distance { value },
        WireKind::AxisDistance {
            axis: Axis::X,
            reversed,
            value,
        },
        WireKind::Angle {
            a_reversed: false,
            b_reversed: false,
            value,
        },
        WireKind::Radius { value },
        WireKind::Parallel,
        WireKind::Perpendicular,
        WireKind::Collinear,
        WireKind::Equal { arcs: false },
        WireKind::Equal { arcs: true },
        WireKind::Tangent {
            line_at_end: false,
            arc_at_end: false,
        },
        WireKind::ParallelToPlane { plane },
        WireKind::OnPlane { plane },
        WireKind::PlaneDistance {
            plane,
            reversed,
            value,
        },
        WireKind::PlaneAngle {
            plane,
            reversed,
            value,
        },
        WireKind::PointOnCurve,
    ];
    for kind in kinds {
        let (least, most) = kind.operands().map_or((3, 4), |n| (n, n));
        for count in [0, least - 1, most + 1] {
            let at = |i: usize| p(i as f64, (i * i) as f64, 1.0 + i as f64);
            let mut sys = dots(&(0..8).map(at).collect::<Vec<_>>());
            let wrong = con(&mut sys, kind, &(0..count).collect::<Vec<_>>());
            let to = p(9.0, 9.0, 9.0);
            con(&mut sys, WireKind::Fix { at: to }, &[7]);
            let s = solve(&sys, None);
            assert_eq!(failing(&s), vec![wrong], "{kind:?} of {count}");
            assert_eq!(s.points[..7], sys.points[..7], "{kind:?} of {count}");
            assert_eq!(s.points[7], to, "{kind:?} of {count}");
        }
    }
}

/// No point is placed where a sketch has none, with a curve or without: a fix or a join at such
/// a place fails, and so does a group that ends in one.
#[test]
fn no_point_is_placed_out_of_the_space() {
    for x in [f64::NAN, f64::INFINITY, -super::MAX_COORD, 1e300] {
        let far = p(0.0, x, 0.0);
        for fixed in [true, false] {
            let mut sys = dots(&[p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)]);
            let out = if fixed {
                con(&mut sys, WireKind::Fix { at: far }, &[0])
            } else {
                sys.constraints.push(WireConstraint {
                    kind: WireKind::Coincident,
                    operands: Some(vec![Operand::Fixed(far), Operand::Moving(0)]),
                });
                0
            };
            // The next one has the point to itself.
            let at = p(5.0, 0.0, 0.0);
            con(&mut sys, WireKind::Fix { at }, &[0]);
            con(&mut sys, WireKind::Distance { value: 2.0 }, &[0, 1]);
            let s = solve(&sys, None);
            assert_eq!(failing(&s), vec![out], "{far:?}");
            assert_eq!(s.points[0], at, "{far:?}");
            assert!((len(s.points[0], s.points[1]) - 2.0).abs() < 1e-6);
        }
    }
    let mut sys = dots(&[p(0.0, 0.9 * super::MAX_COORD, 0.0), p(0.0, 0.0, 0.0)]);
    let reversed = false;
    let past = WireKind::AxisDistance {
        axis: Axis::Y,
        reversed,
        value: 0.2 * super::MAX_COORD,
    };
    fix(&mut sys, 0);
    let past = con(&mut sys, past, &[0, 1]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![past]);
    assert_eq!(s.points, sys.points);
    // A join with a point that is no number places neither there.
    for ends in [[0, 1], [1, 0]] {
        let mut sys = dots(&[p(0.0, f64::NAN, 0.0), p(0.0, 0.0, 0.0)]);
        let join = con(&mut sys, WireKind::Coincident, &ends);
        let s = solve(&sys, None);
        assert_eq!(s.points[1], sys.points[1]);
        assert!(s.report.ok && s.points[0] == s.points[1] || failing(&s) == [join]);
    }
    // Nor any point that is joined to it by way of another, and each join is named.
    let mut sys = dots(&[p(0.0, f64::NAN, 0.0), p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)]);
    let joins = vec![
        con(&mut sys, WireKind::Coincident, &[0, 1]),
        con(&mut sys, WireKind::Coincident, &[1, 2]),
    ];
    let s = solve(&sys, None);
    assert_eq!(failing(&s), joins);
    assert_eq!(s.points[1..], sys.points[1..]);
    // Points that are out of it already are not moved to another place out there. Alone they
    // are asked nothing, and one is brought back in by a fix.
    let far = super::MAX_COORD;
    let mut sys = dots(&[
        p(2.0 * far, 0.0, 0.0),
        p(3.0 * far, 0.0, 0.0),
        p(far, f64::NAN, 0.0),
    ]);
    assert!(solve(&sys, None).report.ok);
    let join = con(&mut sys, WireKind::Coincident, &[0, 1]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![join]);
    assert_eq!(s.points[..2], sys.points[..2]);
    let o = p(0.0, 0.0, 0.0);
    con(&mut sys, WireKind::Fix { at: o }, &[1]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    assert_eq!(s.points[..2], [o, o]);
}

/// Of the fixes that hold one point apart, those are named that it doesn't meet where it stays,
/// in whatever order they are listed.
#[test]
fn clashing_fixes_are_named_alike_in_any_order() {
    let (was, one, two) = (p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    for (places, unmet) in [
        ([one, two], vec![0, 1]),
        ([two, one], vec![0, 1]),
        ([was, one], vec![1]),
        ([one, was], vec![0]),
    ] {
        let mut sys = dots(&[was]);
        for at in places {
            con(&mut sys, WireKind::Fix { at }, &[0]);
        }
        let s = solve(&sys, None);
        assert!(!s.report.ok);
        assert_eq!(failing(&s), unmet, "{places:?}");
        assert_eq!(s.points, sys.points, "{places:?}");
    }
    // One that the point meets to a rounding is met, whatever the other asks.
    let mut sys = dots(&[p(0.1 + 0.2, 0.0, 0.0)]);
    for x in [0.3, 1.0] {
        let at = p(x, 0.0, 0.0);
        con(&mut sys, WireKind::Fix { at }, &[0]);
    }
    assert_eq!(failing(&solve(&sys, None)), vec![1]);
    // Each is met where the point stands, and yet they are too far apart: both are named.
    // Closer together they are no clash.
    for (x, unmet) in [(0.9, vec![0, 1]), (0.25, vec![])] {
        let mut sys = dots(&[was]);
        for x in [-x, x] {
            let at = p(x * super::ACCEPT, 0.0, 0.0);
            con(&mut sys, WireKind::Fix { at }, &[0]);
        }
        assert_eq!(failing(&solve(&sys, None)), unmet, "{x}");
    }
    // Two points each fixed where it stands can't be joined: that is what fails.
    let mut sys = dots(&[one, two]);
    fix(&mut sys, 0);
    fix(&mut sys, 1);
    let join = con(&mut sys, WireKind::Coincident, &[0, 1]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![join]);
    assert_eq!(s.points, sys.points);
}

/// What is measured from a point that two fixes hold apart fails with them, and moves nothing:
/// a free point, and one that is fixed itself.
#[test]
fn what_is_measured_from_a_clash_fails_with_it() {
    let mut sys = dots(&[p(0.0, 0.0, 0.0), p(5.0, 0.0, 0.0), p(0.0, 5.0, 0.0)]);
    let (one, two) = (p(1.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    let up = p(1.0, 7.0, 0.0);
    let mut want = vec![
        con(&mut sys, WireKind::Fix { at: one }, &[0]),
        con(&mut sys, WireKind::Fix { at: two }, &[0]),
    ];
    con(&mut sys, WireKind::Fix { at: up }, &[2]);
    want.push(con(&mut sys, WireKind::Distance { value: 3.0 }, &[0, 1]));
    // Holds of the first fix's place.
    want.push(con(&mut sys, WireKind::Distance { value: 7.0 }, &[0, 2]));
    let s = solve(&sys, None);
    assert_eq!(failing(&s), want);
    assert_eq!(s.points, sys.points);
    // The free point keeps all its freedoms: the length it failed takes none.
    assert_eq!(s.report.dof, 3);
}

/// A curve is held to its shape's own rule: a spline's neighbouring points apart, and every
/// point within the largest coordinate.
#[test]
fn a_curve_that_closes_up_or_leaves_the_space_goes_back() {
    let near = p(1.0, 0.0, 0.0);
    let cases = [
        (CurveShape::Control, near, false),
        (CurveShape::Through, near, false),
        (CurveShape::Control, near + Vec3::new(0.0, 2e-9, 0.0), true),
        (
            CurveShape::Through,
            p(0.0, 0.999 * super::MAX_COORD, 0.0),
            true,
        ),
        (CurveShape::Through, p(0.0, super::MAX_COORD, 0.0), false),
        (CurveShape::Control, p(0.0, 0.0, -super::MAX_COORD), false),
        (CurveShape::Through, p(0.0, f64::INFINITY, 0.0), false),
    ];
    for (shape, at, stands) in cases {
        let mut sys = dots(&[p(0.0, 0.0, 0.0), near, p(2.0, 1.0, 0.0), p(3.0, 0.0, 0.0)]);
        sys.curves.push(WireCurve {
            first: 0,
            len: 4,
            shape,
        });
        let id = con(&mut sys, WireKind::Fix { at }, &[2]);
        let s = solve(&sys, None);
        assert_eq!(s.report.ok, stands, "{shape:?} to {at:?}");
        assert_eq!(s.report.failing.is_empty(), stands, "{shape:?} to {at:?}");
        let want = if stands { at } else { sys.points[2] };
        assert_eq!(s.points[2], want, "{shape:?} to {at:?}");
        assert!(stands || s.report.failing == [id]);
    }
}

/// A drag whose solve flattens an arc leaves its point where it was dragged to.
#[test]
fn a_drag_that_flattens_an_arc_leaves_the_point_where_it_was_put() {
    let mut sys = WireSystem::default();
    let [a, top, b] = arc(
        &mut sys,
        p(-5.0, 0.0, 0.0),
        p(0.0, 5.0, 0.0),
        p(5.0, 0.0, 0.0),
    );
    fix(&mut sys, a);
    fix(&mut sys, b);
    let on = con(&mut sys, WireKind::PointOnLine, &[top, a, b]);
    sys.points[top] = p(1.0, 3.0, 0.0);
    let s = solve(&sys, Some(top));
    assert_eq!(failing(&s), vec![on]);
    assert_eq!(s.points, sys.points);
}

/// A drag to where the constraints don't allow moves the point on to where they hold.
#[test]
fn a_drag_out_of_reach_ends_where_the_constraints_hold() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(3.0, 4.0, 0.0));
    fix(&mut sys, a);
    con(&mut sys, WireKind::Distance { value: 5.0 }, &[a, b]);
    sys.points[b] = p(0.0, 0.0, 20.0);
    let s = solve(&sys, Some(b));
    assert!(s.report.ok, "{:?}", s.report);
    assert!(near(s.points[b], p(0.0, 0.0, 5.0), 1e-6), "{:?}", s.points);
}

/// One point or one row more than a group may have, and it stays where it was with its size
/// told and nothing said to conflict; the rest is placed. Of two such groups the larger is told.
#[test]
fn a_group_too_large_stays_and_the_rest_is_placed() {
    // A star of `points` around its first, with `rows` lengths.
    let star = |sys: &mut WireSystem, points: usize, rows: usize| {
        let first = sys.points.len();
        for i in 0..points {
            sys.points.push(p(1.0, i as f64, 2.0));
        }
        for i in 0..rows {
            let to = first + 1 + i % (points - 1);
            con(sys, WireKind::Distance { value: 1.0 }, &[first, to]);
        }
    };
    let (points, rows) = (super::MAX_WIRE_VARS / 3, super::MAX_WIRE_ROWS);
    let stop = Stop::default();
    stop.set();
    for (stars, told) in [
        (vec![(points + 1, points)], (1503, 500)),
        (vec![(2, rows + 1)], (6, 3001)),
        (vec![(2, rows + 1), (3, rows + 2)], (9, 3002)),
        (vec![(3, rows + 2), (2, rows + 1)], (9, 3002)),
    ] {
        let mut sys = WireSystem::default();
        for (points, rows) in stars {
            star(&mut sys, points, rows);
        }
        let moved = sys.points.len();
        sys.points.push(p(0.0, 0.0, 9.0));
        let at = p(4.0, 0.0, 9.0);
        con(&mut sys, WireKind::Fix { at }, &[moved]);
        let s = solve(&sys, None);
        assert!(!s.report.ok && !s.report.out_of_time, "{told:?}");
        assert_eq!(failing(&s), Vec::<usize>::new());
        let size = s.report.oversized.map(|o| (o.unknowns, o.rows));
        assert_eq!(size, Some(told));
        assert_eq!(s.points[..moved], sys.points[..moved]);
        assert_eq!(s.points[moved], at);
    }
    // At either limit it is solved: a stop that is set ends that, and has nothing to end in a
    // group that is left out.
    for (points, rows, solved) in [
        (points, points - 1, true),
        (points + 1, points, false),
        (2, rows, true),
        (2, rows + 1, false),
    ] {
        let mut sys = WireSystem::default();
        star(&mut sys, points, rows);
        let mut budget = Budget::new(super::WIRE_WORK);
        let s = solve_wires(&sys, None, false, &mut budget, &stop);
        assert_eq!(s.is_err(), solved, "{points} points, {rows} rows");
    }
}

/// Of a group that can't be solved those are named that don't hold where it ended: two lengths
/// of one line, and not the length of the line it hangs from.
#[test]
fn of_an_unsolved_group_what_holds_is_not_named() {
    let mut sys = dots(&[p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0), p(4.0, 0.0, 0.0)]);
    fix(&mut sys, 0);
    con(&mut sys, WireKind::Distance { value: 2.0 }, &[0, 1]);
    let short = con(&mut sys, WireKind::Distance { value: 1.0 }, &[1, 2]);
    let long = con(&mut sys, WireKind::Distance { value: 3.0 }, &[1, 2]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![short, long]);
    assert_eq!(s.points, sys.points);
}

/// A constraint between fixed points holds to what any constraint may be off, no further.
#[test]
fn between_fixed_points_the_same_error_is_let_through() {
    for (off, ok) in [(0.5, true), (-0.5, true), (1.5, false), (-5.0, false)] {
        let mut sys = dots(&[p(0.0, 0.0, 0.0), p(3.0, 0.0, 0.0)]);
        fix(&mut sys, 0);
        fix(&mut sys, 1);
        let value = 3.0 + off * super::ACCEPT;
        con(&mut sys, WireKind::Distance { value }, &[0, 1]);
        assert_eq!(solve(&sys, None).report.ok, ok, "off by {off}");
    }
}

/// A join to a place that is fixed moves a point as a fix does: it is named where it flattens
/// an arc.
#[test]
fn a_join_to_a_fixed_place_that_flattens_an_arc_is_named() {
    let to = Operand::Fixed(p(0.0, 0.0, 0.0));
    for turned in [false, true] {
        let mut sys = WireSystem::default();
        let [_, top, _] = arc(
            &mut sys,
            p(-5.0, 0.0, 0.0),
            p(0.0, 5.0, 0.0),
            p(5.0, 0.0, 0.0),
        );
        let mut ends = vec![Operand::Moving(top), to];
        if turned {
            ends.reverse();
        }
        sys.constraints.push(WireConstraint {
            kind: WireKind::Coincident,
            operands: Some(ends),
        });
        let s = solve(&sys, None);
        assert_eq!(failing(&s), vec![0]);
        assert_eq!(s.points, sys.points);
    }
}

/// Points joined to the one that is dragged go where it was put, whichever is listed first.
#[test]
fn joined_points_follow_the_one_that_is_held() {
    let (a, b) = (p(1.0, 2.0, 3.0), p(4.0, 0.0, 0.0));
    for (held, at) in [(0, a), (1, b)] {
        for ends in [[0, 1], [1, 0]] {
            let mut sys = dots(&[a, b]);
            con(&mut sys, WireKind::Coincident, &ends);
            let s = solve(&sys, Some(held));
            assert!(s.report.ok);
            assert_eq!(s.points, [at, at], "{held} held, {ends:?}");
        }
    }
}

/// A point put on an arc's circle, by the three points of the arc, and on a line, by two.
#[test]
fn a_point_on_a_curve_lies_on_its_circle_or_its_line() {
    let ends = [p(-5.0, 0.0, 0.0), p(0.0, 5.0, 0.0), p(5.0, 0.0, 0.0)];
    for circle in [true, false] {
        let mut sys = dots(&ends);
        for i in 0..3 {
            fix(&mut sys, i);
        }
        sys.points.push(p(3.0, 6.0, 2.0));
        let on: &[usize] = if circle { &[3, 0, 1, 2] } else { &[3, 0, 1] };
        con(&mut sys, WireKind::PointOnCurve, on);
        let s = solve(&sys, None);
        assert!(s.report.ok, "{:?}", s.report);
        let at = s.points[3];
        assert!(at.z.abs() < 1e-6);
        if circle {
            assert!((len(at, p(0.0, 0.0, 0.0)) - 5.0).abs() < 1e-5, "{at:?}");
        } else {
            assert!((at.y - at.x - 5.0).abs() < 1e-5, "{at:?}");
        }
    }
}

/// Work enough to solve but not to count: every point is placed and the count is said to be
/// short.
#[test]
fn freedoms_the_work_does_not_reach_are_said_to_be_uncounted() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(1.0, 2.0, 3.0));
    let (c, d) = line(&mut sys, p(0.0, 9.0, 0.0), p(5.0, 7.0, 1.0));
    con(&mut sys, WireKind::Parallel, &[a, b, c, d]);
    con(&mut sys, WireKind::Distance { value: 9.0 }, &[a, c]);
    let run = |count: bool, budget: &mut Budget| {
        solve_wires(&sys, None, count, budget, &Stop::default()).expect("runs")
    };
    let mut full = Budget::new(super::WIRE_WORK);
    let solved = run(false, &mut full);
    assert!(solved.report.ok && solved.report.dof == 0 && !solved.report.uncounted);
    // The solve needs its work beside the four readings kept back for the placing.
    let short = run(true, &mut Budget::new(full.used() + 4 * (4 + 2 * 2)));
    assert!(
        short.report.ok && short.report.uncounted,
        "{:?}",
        short.report
    );
    assert_eq!(short.points, solved.points);
    let all = run(true, &mut Budget::new(super::WIRE_WORK));
    assert!(!all.report.uncounted);
    // Twelve coordinates, less two for the direction and one for the length.
    assert_eq!(all.report.dof, 9);
}

/// A solve that is stopped places nothing, whether it has a group to solve or curves alone.
#[test]
fn a_stopped_solve_is_no_solve() {
    let mut sys = WireSystem::default();
    flattened(&mut sys, 0.0);
    let stop = Stop::default();
    stop.set();
    let mut budget = Budget::new(super::WIRE_WORK);
    assert!(solve_wires(&sys, None, true, &mut budget, &stop).is_err());
}

/// A sketch of nothing, and one of points alone, are solved as they are.
#[test]
fn nothing_to_hold_moves_nothing() {
    let mut sys = WireSystem::default();
    let s = solve(&sys, Some(3));
    assert!(s.report.ok && s.report.dof == 0 && s.points.is_empty());
    sys.points.push(p(1.0, 2.0, 3.0));
    let s = solve(&sys, None);
    assert!(s.report.ok && s.report.dof == 3);
    assert_eq!(s.points, sys.points);
}

/// A line put on another's line, one that leaves an arc the way it runs, one level with a
/// plane: each against its closed form.
#[test]
fn a_line_on_a_line_out_of_an_arc_and_level_with_a_plane() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(6.0, 8.0, 0.0));
    let (c, d) = line(&mut sys, p(1.0, 3.0, 1.0), p(5.0, 5.0, -1.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    con(&mut sys, WireKind::Collinear, &[a, b, c, d]);
    let s = solve(&sys, None);
    assert!(s.report.ok && s.report.dof == 2, "{:?}", s.report);
    for i in [c, d] {
        let off = (s.points[b] - s.points[a]).cross(s.points[i] - s.points[a]);
        assert!(off.dot(off).sqrt() < 1e-5, "{:?}", s.points[i]);
    }

    // Counter-clockwise over the top to (-5, 0): it runs on there down, along -y.
    let mut sys = WireSystem::default();
    let arc = arc(
        &mut sys,
        p(5.0, 0.0, 0.0),
        p(0.0, 5.0, 0.0),
        p(-5.0, 0.0, 0.0),
    );
    let (near_end, far) = line(&mut sys, p(-6.0, 0.0, 0.0), p(-9.0, -3.0, 1.0));
    for i in arc {
        fix(&mut sys, i);
    }
    let kind = WireKind::Tangent {
        line_at_end: false,
        arc_at_end: true,
    };
    con(&mut sys, kind, &[near_end, far, arc[0], arc[1], arc[2]]);
    let s = solve(&sys, None);
    assert!(s.report.ok && s.report.dof == 1, "{:?}", s.report);
    let way = s.points[far] - s.points[near_end];
    assert!(near(s.points[near_end], p(-5.0, 0.0, 0.0), 1e-6));
    assert!(
        way.y < -1.0 && way.x.abs() < 1e-5 && way.z.abs() < 1e-5,
        "{way:?}"
    );

    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 2.0), p(4.0, 1.0, 5.0));
    fix(&mut sys, a);
    let plane = WirePlane::origin_square_to(Axis::Z);
    con(&mut sys, WireKind::ParallelToPlane { plane }, &[a, b]);
    let s = solve(&sys, None);
    assert!(s.report.ok && s.report.dof == 2, "{:?}", s.report);
    assert!((s.points[b].z - 2.0).abs() < 1e-5, "{:?}", s.points[b]);
}

/// Random sketches on a coarse grid, where points often meet and arcs often fall flat. Whatever
/// they ask: all of it holds where the report says so, else somebody is named, and no fix or join
/// that was met before; every curve that moved can be built; and the order of the curves changes
/// nothing.
#[test]
fn what_a_random_sketch_is_told_is_true() {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut draw = |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        usize::try_from(state >> 33).unwrap() % n
    };
    let (mut held, mut failed, mut moved) = (0, 0, 0);
    for case in 0..3000 {
        let mut spot = || {
            p(
                5.0 * draw(5) as f64,
                5.0 * draw(5) as f64,
                5.0 * draw(2) as f64,
            )
        };
        let mut sys = WireSystem::default();
        while sys.curves.len() < 1 + case % 5 {
            let (a, b, c) = (spot(), spot(), spot());
            if case % 2 == sys.curves.len() % 2 && arc_through(a, b, c).is_some() {
                arc(&mut sys, a, b, c);
            } else if a != b {
                line(&mut sys, a, b);
            }
        }
        let at: Vec<Point3> = (0..8).map(|_| spot()).collect();
        // Drawn to a rounding, as the fixes below are.
        for at in &mut sys.points {
            *at += Vec3::new(1e-13 * draw(3) as f64, 0.0, 0.0);
        }
        for at in at {
            let n = sys.points.len();
            let (a, b, c) = (draw(n), draw(n), draw(n));
            if a == b || b == c || a == c {
                continue;
            }
            // Where it stands, or a rounding beside it.
            let here = sys.points[a] + Vec3::new(1e-13 * draw(3) as f64, 0.0, 0.0);
            let reversed = false;
            let value = 5.0;
            let axis = Axis::X;
            match draw(8) {
                0 | 1 => con(&mut sys, WireKind::Fix { at }, &[a]),
                2 => con(&mut sys, WireKind::Fix { at: here }, &[a]),
                3 => con(&mut sys, WireKind::Coincident, &[a, b]),
                4 => con(&mut sys, WireKind::Distance { value }, &[a, b]),
                5 => con(
                    &mut sys,
                    WireKind::AxisDistance {
                        axis,
                        reversed,
                        value,
                    },
                    &[a, b],
                ),
                6 => con(&mut sys, WireKind::PointOnLine, &[a, b, c]),
                _ => con(&mut sys, WireKind::Radius { value: 8.0 }, &[a, b, c]),
            };
        }
        let s = solve(&sys, None);
        let holds = |c: &WireConstraint, points: &[Point3]| {
            let at = c.operands.iter().flatten().map(|o| match o {
                Operand::Moving(i) => points[*i],
                Operand::Fixed(at) => *at,
            });
            let at: Vec<Point3> = at.collect();
            // The solve's own limit, and the rounding of reading it again.
            c.kind
                .residuals_at(&at)
                .iter()
                .all(|r| r.abs() <= 1.001 * super::ACCEPT)
        };
        let named = failing(&s);
        assert_eq!(s.report.ok, named.is_empty(), "sketch {case}");
        if s.report.ok {
            let all = sys.constraints.iter().all(|c| holds(c, &s.points));
            assert!(all, "sketch {case}");
        }
        for c in named.iter().map(|i| &sys.constraints[*i]) {
            let moves = matches!(c.kind, WireKind::Fix { .. } | WireKind::Coincident);
            assert!(!moves || !holds(c, &sys.points), "sketch {case}: {c:?}");
        }
        for w in &sys.curves {
            let fit = &s.points[w.slots()];
            let stands = match fit {
                [a, b, c] => arc_through(*a, *b, *c).is_some(),
                _ => len(fit[0], fit[1]) >= 1e-9,
            };
            assert!(
                stands || *fit == sys.points[w.slots()],
                "sketch {case}: {fit:?}"
            );
        }
        let mut turned = sys.clone();
        turned.curves.reverse();
        assert_eq!(solve(&turned, None), s, "sketch {case}");
        held += usize::from(s.report.ok);
        failed += usize::from(!s.report.ok);
        moved += usize::from(s.points != sys.points);
    }
    // Enough of each for the above to say something.
    assert!(
        held > 500 && failed > 500 && moved > 1000,
        "{held} {failed} {moved}"
    );
}
