// Written for solidcorex. Apache-2.0.
//! Twin walls (rows PF1560, PF1577): two patches of one procedural record, and revolutions
//! or screws of collinear pieces of one line about one axis, answer their overlap exactly.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Procedural, Revolution, Surface};

use super::{Intersection, Overlap, intersect};

/// The revolution about `z` of the line `o + t d` over `t` in `[0, 1]`, as one motion
/// records a wall: a skew line, so a one-sheet hyperboloid.
fn wall(o: Point3, d: Vec3) -> Surface {
    let rev = Revolution::new(
        &Curve::Line(Line::new(o, d).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(rev).unwrap()))
}

fn ext(u1: f64, v0: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(0.0, v0, u1, v1).unwrap()
}

fn ask(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> Closed<Intersection> {
    let acc = Accuracy::new(Length::from_mm(1e-9)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    intersect(a, ae, b, be, [acc, acc], res)
}

fn pieces(x: Closed<Intersection>) -> Vec<Overlap> {
    match x {
        Closed::Solved(Intersection::Coincident(p)) => p,
        other => panic!("{other:?}"),
    }
}

/// Every vertex of every piece is one point on both surfaces.
fn one_place(a: &Surface, b: &Surface, ps: &[Overlap]) {
    for p in ps {
        for (x, y) in p.on_a.iter().zip(&p.on_b) {
            let d = (a.point(*x) - b.point(*y)).length();
            assert!(d < 1e-9, "{x:?} {y:?} {d}");
        }
    }
}

/// The bar end's twin walls: an edge split where two sub-patches meet stands a wall on each
/// collinear piece, about one axis. They touch along the split point's orbit: one piece of no
/// width, at the first's `v = 0` and the second's `v = 1`, over the shared turn.
#[test]
fn walls_on_collinear_pieces_of_a_line_touch_along_the_split_points_orbit() {
    let (o, d) = (Point3::new(13.0, 0.0, 1.8), Vec3::new(-0.1, 1.3, 0.04));
    let a = wall(o, d);
    let b = wall(o - d * 1.4, d * 1.4);
    let e = ext(0.78, 0.0, 1.0);
    let ps = pieces(ask(&a, &e, &b, &e));
    assert_eq!(ps.len(), 1);
    let p = &ps[0];
    assert!(p.on_a.iter().all(|q| q.y == 0.0), "{p:?}");
    assert!(p.on_b.iter().all(|q| q.y == 1.0), "{p:?}");
    let us: Vec<f64> = p.on_a.iter().map(|q| q.x).collect();
    assert_eq!(us.iter().copied().fold(f64::INFINITY, f64::min), 0.0);
    assert_eq!(us.iter().copied().fold(0.0, f64::max), 0.78);
    one_place(&a, &b, &ps);
    // swapped: the same touch, seen from the other side
    let back = pieces(ask(&b, &e, &a, &e));
    assert!(back[0].on_a.iter().all(|q| q.y == 1.0), "{back:?}");
}

/// Collinear pieces that overlap, the second run the other way along the line: one
/// rectangle with width, its `v` carried by the affine map between the two lines'
/// parameters, every corner one point on both.
#[test]
fn walls_on_overlapping_collinear_pieces_share_a_rectangle() {
    let (o, d) = (Point3::new(13.0, 0.0, 1.8), Vec3::new(-0.1, 1.3, 0.04));
    let a = wall(o, d);
    // the second from a's t = 1.5 back to t = 0.5
    let b = wall(o + d * 1.5, d * -1.0);
    let ps = pieces(ask(&a, &ext(0.5, 0.0, 1.0), &b, &ext(0.7, 0.0, 1.0)));
    assert_eq!(ps.len(), 1);
    let vs: Vec<f64> = ps[0].on_a.iter().map(|q| q.y).collect();
    assert!(
        (vs.iter().copied().fold(1.0, f64::min) - 0.5).abs() < 1e-15,
        "{vs:?}"
    );
    assert_eq!(vs.iter().copied().fold(0.0, f64::max), 1.0);
    one_place(&a, &b, &ps);
}

/// Two patches of one record (equal, not one allocation) over the same extent: the whole
/// extent, one rectangle.
#[test]
fn walls_of_one_record_are_one_surface() {
    let (o, d) = (Point3::new(13.0, 0.0, 1.8), Vec3::new(-0.1, 1.3, 0.04));
    let (a, b) = (wall(o, d), wall(o, d));
    let e = ext(0.78, 0.0, 1.0);
    let ps = pieces(ask(&a, &e, &b, &e));
    assert_eq!(ps.len(), 1);
    assert_eq!(ps[0].on_a, ps[0].on_b);
    one_place(&a, &b, &ps);
}

/// A line a thousandth off the other's carrier is another surface: not this answer.
#[test]
fn a_wall_off_the_carrier_is_not_a_twin() {
    let (o, d) = (Point3::new(13.0, 0.0, 1.8), Vec3::new(-0.1, 1.3, 0.04));
    let a = wall(o, d);
    let b = wall(o - d + Vec3::new(0.0, 0.0, 1e-3), d);
    let e = ext(0.78, 0.0, 1.0);
    assert!(
        !matches!(
            ask(&a, &e, &b, &e),
            Closed::Solved(Intersection::Coincident(_))
        ),
        "off by 1e-3 read as one surface"
    );
}

/// The screw about `z` at pitch 6 over two turns, at a resolution of `1e-5`, of the line
/// `o + t d` over `t` in `[0, 1]`: a prism wall as BB2's screwed bar stands one on an edge.
fn screw_wall(o: Point3, d: Vec3) -> Surface {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let m = scx_surface::Screw::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
        6.0,
        Extent1d::new(0.0, 4.0 * core::f64::consts::PI).unwrap(),
        None,
        res,
    )
    .unwrap();
    let sweep = scx_surface::Sweep::new(
        &Curve::Line(Line::new(o, d).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
        m,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

/// PF1577: two screw prisms on neighbouring pieces stand a wall each on the edge the pieces
/// share, the generators run opposite ways: one surface over the whole extent, `v` reversed,
/// every corner one point on both. Overlapping pieces share the rectangle of their common `v`.
#[test]
fn screws_of_one_line_run_either_way_are_one_surface() {
    let (o, d) = (Point3::new(4.0, -8.0, 1.0), Vec3::new(0.0, 8.0, 0.0));
    let a = screw_wall(o, d);
    let b = screw_wall(o + d, d * -1.0);
    let e = ext(4.0 * core::f64::consts::PI, 0.0, 1.0);
    let ps = pieces(ask(&a, &e, &b, &e));
    assert_eq!(ps.len(), 1);
    for (x, y) in ps[0].on_a.iter().zip(&ps[0].on_b) {
        assert_eq!(x.x, y.x);
        assert!((x.y + y.y - 1.0).abs() < 1e-15, "{x:?} {y:?}");
    }
    one_place(&a, &b, &ps);
    // the second from a's t = 1.5 back to t = 0.5: the rectangle over a's v in [0.5, 1]
    let c = screw_wall(o + d * 1.5, d * -1.0);
    let ps = pieces(ask(&a, &e, &c, &ext(2.0, 0.0, 1.0)));
    assert_eq!(ps.len(), 1);
    let vs: Vec<f64> = ps[0].on_a.iter().map(|q| q.y).collect();
    assert!(
        (vs.iter().copied().fold(1.0, f64::min) - 0.5).abs() < 1e-15,
        "{vs:?}"
    );
    assert!(ps[0].on_a.iter().all(|q| q.x <= 2.0));
    one_place(&a, &c, &ps);
}

/// PF1577: a screw of a line off the other's carrier, or by another screw, is not a twin.
#[test]
fn screws_of_another_line_or_screw_are_not_twins() {
    let (o, d) = (Point3::new(4.0, -8.0, 1.0), Vec3::new(0.0, 8.0, 0.0));
    let a = screw_wall(o, d);
    let e = ext(4.0 * core::f64::consts::PI, 0.0, 1.0);
    let off = screw_wall(o + Vec3::new(1e-3, 0.0, 0.0), d);
    assert!(!matches!(
        ask(&a, &e, &off, &e),
        Closed::Solved(Intersection::Coincident(_))
    ));
    let turned = wall(o, d);
    assert!(!matches!(
        ask(&a, &e, &turned, &ext(0.5, 0.0, 1.0)),
        Closed::Solved(Intersection::Coincident(_))
    ));
}

/// PF1577: the walls of two pieces of one split edge meeting end to end share only the helix
/// row their common end sweeps, a curve of no width: no overlap (the general method answers
/// it). Read as a twin of no width, it hung a coil meeting a whole turn
/// (`screw::meeting_turns_end_near_a_whole_turn_half_on_the_axis`).
#[test]
fn screws_of_pieces_meeting_end_to_end_are_not_twins() {
    let a = screw_wall(Point3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let b = screw_wall(Point3::new(1.0, -1.0, 0.0), Vec3::new(3.0, 0.0, 0.0));
    let e = ext(4.0 * core::f64::consts::PI, 0.0, 1.0);
    for r in [ask(&a, &e, &b, &e), ask(&b, &e, &a, &e)] {
        assert!(!matches!(r, Closed::Solved(Intersection::Coincident(_))));
    }
}

/// [`screw_wall`] with the screw's pitch and the line's turn given.
fn screw_wall_by(o: Point3, d: Vec3, pitch: f64, turn: f64) -> Surface {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let m = scx_surface::Screw::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
        pitch,
        Extent1d::new(0.0, turn).unwrap(),
        None,
        res,
    )
    .unwrap();
    let sweep = scx_surface::Sweep::new(
        &Curve::Line(Line::new(o, d).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
        m,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

/// `p` turned by `phi` about `z` and lifted `6 phi / 2 pi`: the pitch-6 screw.
fn screwed_by(p: Point3, phi: f64) -> Point3 {
    let (s, c) = (fmath::sin(phi), fmath::cos(phi));
    Point3::new(
        p.x * c - p.y * s,
        p.x * s + p.y * c,
        p.z + 6.0 * phi / core::f64::consts::TAU,
    )
}

/// PF1684: two threads on one helix, the second started `phi` on along the first: the walls
/// of a line square to the axis (a flank) and of one along it (a crest) are one surface over
/// the angles both turns reach, one rectangle in each `uv`, every corner one point. Phases off
/// the net's stations (one radian) read the angle through each net's `u` exactly.
#[test]
fn screws_of_one_line_a_phase_apart_share_the_turns_both_reach() {
    let tau = core::f64::consts::TAU;
    for phi in [core::f64::consts::PI, 0.5 * core::f64::consts::PI, 1.0] {
        for (o, d) in [
            (Point3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            (Point3::new(2.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)),
        ] {
            let a = screw_wall_by(o, d, 6.0, tau);
            let tip = screwed_by(o + d, phi) - screwed_by(o, phi);
            let b = screw_wall_by(screwed_by(o, phi), tip, 6.0, tau);
            let e = ext(tau, 0.0, 1.0);
            let ps = pieces(ask(&a, &e, &b, &e));
            assert_eq!(ps.len(), 1, "{phi} {d:?}");
            one_place(&a, &b, &ps);
            let us: Vec<f64> = ps[0].on_a.iter().map(|q| q.x).collect();
            let lo = us.iter().copied().fold(tau, f64::min);
            let hi = us.iter().copied().fold(0.0, f64::max);
            let Surface::Procedural(p) = &a else {
                unreachable!()
            };
            let scx_surface::Definition::Sweep(w) = p.definition() else {
                unreachable!()
            };
            let scx_surface::Motion::Screw(m) = w.motion() else {
                unreachable!()
            };
            assert!((m.turn_at(lo) - phi).abs() < 1e-14, "{phi} {d:?}: {lo}");
            assert_eq!(hi, tau, "{phi} {d:?}");
            // Either order: the same rectangle seen from the other side.
            let back = pieces(ask(&b, &e, &a, &e));
            assert_eq!(back.len(), 1);
            one_place(&b, &a, &back);
        }
    }
}

/// PF1684: a phase is read only for one screw: another pitch, a carrier a hair past the
/// tolerance, or a copy a whole turn round that overlaps nothing is no twin.
#[test]
fn screws_of_one_line_by_another_screw_are_not_phased_twins() {
    let tau = core::f64::consts::TAU;
    let (o, d) = (Point3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let a = screw_wall_by(o, d, 6.0, tau);
    let e = ext(tau, 0.0, 1.0);
    let other = screw_wall_by(
        screwed_by(o, 1.0),
        screwed_by(o + d, 1.0) - screwed_by(o, 1.0),
        7.0,
        tau,
    );
    assert!(!matches!(
        ask(&a, &e, &other, &e),
        Closed::Solved(Intersection::Coincident(_))
    ));
    let lifted = screwed_by(o, 1.0) + Vec3::new(0.0, 0.0, 2e-5);
    let off = screw_wall_by(
        lifted,
        screwed_by(o + d, 1.0) - screwed_by(o, 1.0),
        6.0,
        tau,
    );
    assert!(!matches!(
        ask(&a, &e, &off, &e),
        Closed::Solved(Intersection::Coincident(_))
    ));
    // The crest's copy a whole turn and a half on: a pitch and a half up, apart along it.
    let (o, d) = (Point3::new(2.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let a = screw_wall_by(o, d, 6.0, tau);
    let far = screw_wall_by(screwed_by(o, 3.0 * core::f64::consts::PI), d, 6.0, tau);
    assert!(!matches!(
        ask(&a, &e, &far, &e),
        Closed::Solved(Intersection::Coincident(_))
    ));
}

/// The pitch-2 screw sweep about `z` over half a turn of the arc of the circle of radius 1
/// about `(5, 0, 1)`, square to `z`, over the angles `from..to`, and its whole extent.
fn level_arc_wall(from: f64, to: f64) -> (Surface, Extent2d) {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let m = scx_surface::Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        2.0,
        Extent1d::new(0.0, core::f64::consts::PI).unwrap(),
        None,
        res,
    )
    .unwrap();
    let (u0, u1) = (m.param_at(0.0), m.param_at(core::f64::consts::PI));
    let frame = scx_num::frame::Frame::new(Point3::new(5.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
    let circle =
        scx_curve::Circle::new(frame, Length::from_mm(1.0), scx_num::frame::Sense::Forward)
            .unwrap();
    let sweep =
        scx_surface::Sweep::new(&Curve::Circle(circle), Extent1d::new(from, to).unwrap(), m)
            .unwrap();
    let range = sweep.range();
    let e = Extent2d::from_bounds(u0, range.min(), u1, range.max()).unwrap();
    (
        Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap())),
        e,
    )
}

/// PF1939: the two halves of a level rim split where a characteristic cut meets it (helical
/// milling of a rod beside the axis) stand walls of one circle by one screw. They touch end
/// to end at both cut points, so the closed form gives two rows of no width, one across the
/// circle's whole turn, each corner one point on both; overlapping arcs share a rectangle;
/// arcs a quarter apart do not meet (left to the general method).
#[test]
fn screws_of_arcs_of_one_level_circle_touch_along_their_shared_ends() {
    use core::f64::consts::PI;
    let (a, ae) = level_arc_wall(-PI / 2.0, PI / 2.0);
    let (b, be) = level_arc_wall(PI / 2.0, 3.0 * PI / 2.0);
    for (x, xe, y, ye) in [(&a, &ae, &b, &be), (&b, &be, &a, &ae)] {
        let ps = pieces(ask(x, xe, y, ye));
        assert_eq!(ps.len(), 2, "{ps:?}");
        for p in &ps {
            assert!(p.on_a.iter().all(|q| q.y == p.on_a[0].y), "{p:?}");
        }
        one_place(x, y, &ps);
    }
    let (c, ce) = level_arc_wall(0.0, PI);
    let ps = pieces(ask(&a, &ae, &c, &ce));
    assert_eq!(ps.len(), 1, "{ps:?}");
    assert!(ps[0].on_a.iter().all(|q| q.y >= ae.min().y));
    one_place(&a, &c, &ps);
    let (d, de) = level_arc_wall(0.0, PI / 4.0);
    let (f, fe) = level_arc_wall(PI / 2.0, 3.0 * PI / 4.0);
    assert!(!matches!(
        ask(&d, &de, &f, &fe),
        Closed::Solved(Intersection::Coincident(_))
    ));
}

/// PF1939: the two pieces of one level line split where it touches the cylinder of its
/// distance from the axis (a bored block's top edge) stand walls of one record but for their
/// ranges: one row of no width at the split, each corner one point on both. Pieces of other
/// records meeting end to end stay the general method's
/// ([`screws_of_pieces_meeting_end_to_end_are_not_twins`]).
#[test]
fn screws_of_pieces_of_one_level_line_touch_along_the_split() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let m = scx_surface::Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        6.0,
        Extent1d::new(0.0, core::f64::consts::PI / 3.0).unwrap(),
        None,
        res,
    )
    .unwrap();
    let (u0, u1) = (m.param_at(0.0), m.param_at(core::f64::consts::PI / 3.0));
    let line =
        Curve::Line(Line::new(Point3::new(6.0, -1.0, 1.0), Vec3::new(0.0, 2.0, 0.0)).unwrap());
    let piece = |v0: f64, v1: f64| {
        let sweep =
            scx_surface::Sweep::new(&line, Extent1d::new(v0, v1).unwrap(), m.clone()).unwrap();
        (
            Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap())),
            Extent2d::from_bounds(u0, v0, u1, v1).unwrap(),
        )
    };
    let ((a, ae), (b, be)) = (piece(0.0, 0.5), piece(0.5, 1.0));
    let ps = pieces(ask(&a, &ae, &b, &be));
    assert_eq!(ps.len(), 1, "{ps:?}");
    assert!(ps[0].on_a.iter().all(|q| q.y == 0.5));
    assert!(ps[0].on_b.iter().all(|q| q.y == 0.5));
    one_place(&a, &b, &ps);
}

/// PF2021: two extrusions of one circle along one vector, over arcs that meet end to end
/// (the rim walls of a cylinder's wall cut on its silhouette and slid aslant): one surface
/// with one uv, so they touch along the ruling at the shared end, a piece of no width; arcs
/// a quarter turn apart are apart by at least `2 k R sin(d / 2)`, `k = |E . n| / |E|`; arcs
/// that overlap share the rectangle.
#[test]
fn two_extrusions_of_one_circle_are_one_surface() {
    use super::twin::one_extruded;
    use scx_curve::Circle;
    use scx_num::frame::{Frame, Sense};
    use scx_surface::Extrusion;
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let circle = Curve::Circle(Circle::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap());
    let along = Vec3::new(3.0, 1.0, 2.0);
    let wall = |a: f64, b: f64| {
        let e = Extrusion::new(
            &circle,
            Extent1d::new(a, b).unwrap(),
            along,
            Extent1d::new(0.0, 1.0).unwrap(),
        )
        .unwrap();
        let u = e.range();
        let x = Extent2d::from_bounds(u.min(), 0.0, u.max(), 1.0).unwrap();
        (Procedural::new(e).unwrap(), x)
    };
    let (p, pe) = wall(0.0, 1.9);
    let (q, qe) = wall(1.9, 5.0);
    match one_extruded(&p, &pe, &q, &qe, 1e-6) {
        Some(Intersection::Coincident(o)) => {
            assert_eq!(o.len(), 1, "{o:?}");
            let piece = &o[0];
            assert!(piece.on_a.iter().all(|c| (c.x - pe.max().x).abs() < 1e-12));
            assert!(piece.on_b.iter().all(|c| (c.x - qe.min().x).abs() < 1e-12));
        }
        other => panic!("{other:?}"),
    }
    let (r, re) = wall(3.5, 5.0);
    assert_eq!(
        one_extruded(&p, &pe, &r, &re, 1e-6),
        Some(Intersection::Empty)
    );
    let (s, se) = wall(1.0, 3.0);
    match one_extruded(&p, &pe, &s, &se, 1e-6) {
        Some(Intersection::Coincident(o)) => {
            assert!(o.iter().any(|piece| {
                let w = piece.on_a.iter().map(|c| c.x).fold(f64::MIN, f64::max)
                    - piece.on_a.iter().map(|c| c.x).fold(f64::MAX, f64::min);
                w > 0.0
            }));
        }
        other => panic!("{other:?}"),
    }
}

/// The revolution about `axis` through `o` of one curve bending off it, its points
/// `(distance from the axis, height)` turned to `start`: no line, so only its net tells two
/// copies apart.
fn vase(o: Point3, axis: Vec3, start: Vec3, points: &[(f64, f64)]) -> Surface {
    let k = axis.normalized().unwrap().as_vec();
    let e = start.normalized().unwrap().as_vec();
    let net = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        points
            .iter()
            .map(|&(r, h)| (o + e * r + k * h).to_array())
            .collect(),
        None,
    )
    .unwrap();
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(net)),
        Extent1d::new(0.0, 1.0).unwrap(),
        o,
        axis,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

fn one_surface(x: &Closed<Intersection>) -> bool {
    matches!(
        x,
        Closed::Solved(Intersection::Coincident(_) | Intersection::Mixed { .. })
    )
}

const VASE: [(f64, f64); 3] = [(4.0, -3.0), (7.0, 0.5), (2.0, 5.0)];

/// PF7134: a revolution turned about its own axis covers itself: the whole turn in two pieces,
/// cut where the other's seam stands, vertex for vertex one point; the axis reversed and the
/// generator run backwards too.
#[test]
fn a_revolution_turned_about_its_axis_covers_itself() {
    let (o, z) = (Point3::new(5.0, 1.0, -2.0), Vec3::Z);
    let a = vase(o, z, Vec3::X, &VASE);
    let e = ext(1.0, 0.0, 1.0);
    let (s, c) = (
        fmath::sin(45f64.to_radians()),
        fmath::cos(45f64.to_radians()),
    );
    let start = Vec3::new(c, s, 0.0);
    let back: Vec<(f64, f64)> = VASE.iter().rev().copied().collect();
    let down = VASE.map(|(r, h)| (r, -h));
    for b in [
        vase(o, z, start, &VASE),
        vase(o, z, start, &back),
        vase(o, -z, start, &down),
        vase(o + z * 4.0, z, start, &VASE.map(|(r, h)| (r, h - 4.0))),
    ] {
        let ps = pieces(ask(&a, &e, &b, &e));
        assert_eq!(ps.len(), 2, "{ps:?}");
        one_place(&a, &b, &ps);
        let area: f64 = ps
            .iter()
            .map(|p| (p.on_a[1].x - p.on_a[0].x) * (p.on_a[2].y - p.on_a[1].y))
            .sum();
        assert!((area - 1.0).abs() < 1e-12, "{area}");
    }
}

/// PF6060: the NURBS images of the same revolutions, a net against a net and a net against a
/// record, closed across their ends or not and turning along `v`, cover each other as the records
/// do; the two are one surface 45 zones apart no more than the records are.
#[test]
fn the_nets_of_a_revolution_and_its_turned_copy_cover_each_other() {
    use scx_nurbs_surface::ParamAxis;
    let (o, z) = (Point3::new(5.0, 1.0, -2.0), Vec3::Z);
    let e = ext(1.0, 0.0, 1.0);
    let angle = 45f64.to_radians();
    let start = Vec3::new(fmath::cos(angle), fmath::sin(angle), 0.0);
    let back: Vec<(f64, f64)> = VASE.iter().rev().copied().collect();
    let down = VASE.map(|(r, h)| (r, -h));
    let net = |s: &Surface| s.to_nurbs(&e).unwrap();
    let nurbs = |n| Surface::Nurbs(Arc::new(n));
    let a = vase(o, z, Vec3::X, &VASE);
    let na = nurbs(net(&a));
    for b in [
        vase(o, z, start, &VASE),
        vase(o, z, start, &back),
        vase(o, -z, start, &down),
    ] {
        let nb = nurbs(net(&b));
        let closed = nurbs(net(&b).with_period(ParamAxis::U).unwrap());
        let across = nurbs(net(&b).swapped());
        for (x, y) in [
            (&na, &nb),
            (&nb, &na),
            (&na, &closed),
            (&na, &across),
            (&across, &na),
            (&a, &nb),
            (&nb, &a),
        ] {
            let ps = pieces(ask(x, &e, y, &e));
            assert_eq!(ps.len(), 2, "{ps:?}");
            one_place(x, y, &ps);
            let area: f64 = ps
                .iter()
                .map(|p| {
                    let [q0, q1, q2] = [p.on_a[0], p.on_a[1], p.on_a[2]];
                    (q1 - q0).cross(q2 - q1).abs()
                })
                .sum();
            assert!((area - 1.0).abs() < 1e-12, "{area}");
        }
    }
    let off = vase(o + Vec3::X * 4.5e-4, z, start, &VASE);
    assert!(!one_surface(&ask(&na, &e, &nurbs(net(&off)), &e)));
}

/// PF6060: the images of two trimmed faces of one revolution, each cut at its own face's height,
/// keep the revolution's parameter and cover each other over the stretch both hold, as does one
/// of them and the record; the same nets 4.5e-4 apart are two surfaces, and two that share no
/// stretch of height are not one.
#[test]
fn nets_of_one_revolution_cut_at_different_heights_cover_their_common_stretch() {
    use scx_nurbs_surface::ParamAxis;
    let (o, z) = (Point3::new(5.0, 1.0, -2.0), Vec3::Z);
    let angle = 45f64.to_radians();
    let start = Vec3::new(fmath::cos(angle), fmath::sin(angle), 0.0);
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let part = |v0: f64, v1: f64| Extent2d::from_intervals(whole, Extent1d::new(v0, v1).unwrap());
    let net = |s: &Surface, e: &Extent2d| {
        let n = s.to_nurbs(e).unwrap().with_period(ParamAxis::U).unwrap();
        Surface::Nurbs(Arc::new(n))
    };
    let (a, b) = (vase(o, z, Vec3::X, &VASE), vase(o, z, start, &VASE));
    for (ea, eb, common) in [
        (part(0.0, 0.6), part(0.25, 1.0), 0.35),
        (part(0.0, 0.3), part(0.0, 0.5), 0.3),
        (part(0.2, 0.4), part(0.0, 1.0), 0.2),
    ] {
        let (na, nb) = (net(&a, &ea), net(&b, &eb));
        for (x, ex, y, ey) in [
            (&na, &ea, &nb, &eb),
            (&nb, &eb, &na, &ea),
            (&a, &ea, &nb, &eb),
            (&na, &ea, &b, &eb),
        ] {
            let ps = pieces(ask(x, ex, y, ey));
            one_place(x, y, &ps);
            let area: f64 = ps
                .iter()
                .map(|p| {
                    let [q0, q1, q2] = [p.on_a[0], p.on_a[1], p.on_a[2]];
                    (q1 - q0).cross(q2 - q1).abs()
                })
                .sum();
            assert!((area - common).abs() < 1e-12, "{area}, want {common}");
        }
        let off = vase(o + Vec3::X * 4.5e-4, z, start, &VASE);
        assert!(!one_surface(&ask(&na, &ea, &net(&off, &eb), &eb)));
    }
    let (ea, eb) = (part(0.0, 0.3), part(0.5, 1.0));
    assert!(!one_surface(&ask(&net(&a, &ea), &ea, &net(&b, &eb), &eb)));
}

/// A whole turn over `[v0, v1]`.
fn rows(v0: f64, v1: f64) -> Extent2d {
    ext(1.0, v0, v1)
}

/// The net, closed on itself, and the record of the whole turn about `axis` of the generator
/// `(radius, height along z)` of these knots and points, its half plane through `start`; and
/// their extent.
fn wall_of(
    degree: usize,
    knots: &[f64],
    points: &[(f64, f64)],
    (start, axis): (Vec3, Vec3),
) -> ([Surface; 2], Extent2d) {
    let (lo, hi) = (knots[0], knots[knots.len() - 1]);
    let n = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(degree, knots.to_vec()).unwrap(),
        points
            .iter()
            .map(|&(r, h)| (Point3::ORIGIN + start * r + Vec3::Z * h).to_array())
            .collect(),
        None,
    )
    .unwrap();
    let range = Extent1d::new(lo, hi).unwrap();
    let r = Revolution::new(&Curve::Nurbs(Arc::new(n)), range, Point3::ORIGIN, axis);
    let e = rows(lo, hi);
    let record = Surface::Procedural(Arc::new(Procedural::new(r.unwrap()).unwrap()));
    let net = record.to_nurbs(&e).unwrap();
    let net = net.with_period(scx_nurbs_surface::ParamAxis::U).unwrap();
    ([Surface::Nurbs(Arc::new(net)), record], e)
}

/// The area of the first's uv the pieces hold.
fn covered(ps: &[Overlap]) -> f64 {
    ps.iter()
        .map(|p| {
            let [q0, q1, q2] = [p.on_a[0], p.on_a[1], p.on_a[2]];
            (q1 - q0).cross(q2 - q1).abs()
        })
        .sum()
}

/// Review 1243O: two generators that are one over the stretch of `v` both hold and part past it.
/// In the first pair one runs backwards over it, so both run on past the same end, there apart
/// (radius 3.375 against 3 at the end circles' halfway). In the second they agree forwards and
/// their tails, each past its own end, turn back and cross at height 0.5, at radius
/// `3 + 2 s^2`, `s = (1 + 7^(1/2)) / 6`. In the third (review 1247F) the stretch is 1e-10 high,
/// so they agree on it forwards though one goes up it and one down: both run on below it, and
/// cross at height -4/3. The stretch is not the answer for the whole patches,
/// as nets, as records or one of each, in either order and with the axes either way. For patches that reach no further than
/// the stretch it is, whatever the generators do past it.
#[test]
fn generators_that_agree_on_a_common_stretch_only_are_not_one_surface() {
    let angle = 45f64.to_radians();
    let turned = Vec3::new(fmath::cos(angle), fmath::sin(angle), 0.0);
    for axes in [
        [Vec3::Z, Vec3::Z],
        [Vec3::Z, -Vec3::Z],
        [-Vec3::Z, Vec3::Z],
        [-Vec3::Z, -Vec3::Z],
    ] {
        let backwards = (
            wall_of(
                3,
                &[0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0],
                &[(3.0, 0.0), (3.0, 2.0), (3.0, 4.0), (3.0, 6.0)],
                (Vec3::X, axes[0]),
            ),
            wall_of(
                3,
                &[1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0],
                &[
                    (3.0, 6.0),
                    (3.0, 5.0),
                    (3.0, 4.0),
                    (3.0, 3.0),
                    (3.0, 2.0),
                    (4.0, 1.0),
                    (3.0, 0.0),
                ],
                (turned, axes[1]),
            ),
        );
        let crossing = (
            wall_of(
                2,
                &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
                &[(5.0, 2.0), (3.0, -0.5), (3.0, 0.0), (3.0, 0.5), (3.0, 1.0)],
                (Vec3::X, axes[0]),
            ),
            wall_of(
                2,
                &[1.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0],
                &[(3.0, 0.0), (3.0, 0.5), (3.0, 1.0), (3.0, 1.5), (5.0, -1.0)],
                (turned, axes[1]),
            ),
        );
        let e = 1e-10;
        let opposed = (
            wall_of(
                2,
                &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
                &[
                    (3.0, -2.0),
                    (3.0, -1.0),
                    (3.0, 0.0),
                    (3.0, 0.5 * e),
                    (3.0, e),
                ],
                (Vec3::X, axes[0]),
            ),
            wall_of(
                2,
                &[1.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0],
                &[
                    (3.0, e),
                    (3.0, 0.5 * e),
                    (3.0, 0.0),
                    (4.0, -1.0),
                    (2.0, -2.0),
                ],
                (turned, axes[1]),
            ),
        );
        // the tails do cross
        let s = (1.0 + 7f64.sqrt()) / 6.0;
        let (p, q) = (
            crossing.0.0[1].point(Point2::new(0.0, 1.0 - s)),
            crossing.1.0[1].point(Point2::new(0.0, 2.0 + s)),
        );
        assert!((p.z - 0.5).abs() < 1e-12 && (q.z - 0.5).abs() < 1e-12);
        assert!((p - Point3::new(0.0, 0.0, 0.5)).length() > 3.7);
        let radius = |p: Point3| (p.x * p.x + p.y * p.y).sqrt();
        assert!((radius(p) - radius(q)).abs() < 1e-12);
        let (p, q) = (
            opposed.0.0[1].point(Point2::new(0.0, 1.0 / 3.0)),
            opposed.1.0[1].point(Point2::new(0.0, 2.0 + 2.0 / 3.0)),
        );
        assert!((p.z + 4.0 / 3.0).abs() < 1e-12 && (q.z + 4.0 / 3.0).abs() < 1e-12);
        assert!((radius(p) - 3.0).abs() < 1e-12 && (radius(q) - 3.0).abs() < 1e-12);

        let shared = rows(1.0, 2.0);
        for (what, ((xs, ex), (ys, ey))) in [
            ("backwards", &backwards),
            ("crossing", &crossing),
            ("opposed", &opposed),
        ] {
            for (i, x) in xs.iter().enumerate() {
                for (j, y) in ys.iter().enumerate() {
                    for (p, ep, q, eq) in [(x, ex, y, ey), (y, ey, x, ex)] {
                        let got = ask(p, ep, q, eq);
                        assert!(!one_surface(&got), "{what} {axes:?} {i} {j}: {got:?}");
                        let ps = pieces(ask(p, &shared, q, &shared));
                        one_place(p, q, &ps);
                        let area = covered(&ps);
                        assert!(
                            (area - 1.0).abs() < 1e-12,
                            "{what} {axes:?} {i} {j}: {area}"
                        );
                    }
                }
            }
        }
    }
}

/// One generator `(3 + h^2 / 4, h)` cut at different ends, its axis drawn either way: the parts
/// `[0, 2]` and `[1, 3]`, and `[0, 3]` with its own middle third run backwards, are one surface
/// over the unit of height both hold.
#[test]
fn a_climbing_generator_is_one_surface_with_its_parts_whichever_way_the_axis_points() {
    let angle = 45f64.to_radians();
    let turned = Vec3::new(fmath::cos(angle), fmath::sin(angle), 0.0);
    // the part from height `h0` to `h1` over the parameters `[v0, v1]`
    let part = |[v0, v1]: [f64; 2], [h0, h1]: [f64; 2], at: (Vec3, Vec3)| {
        let points = [
            (3.0 + 0.25 * h0 * h0, h0),
            (3.0 + 0.25 * h0 * h1, 0.5 * (h0 + h1)),
            (3.0 + 0.25 * h1 * h1, h1),
        ];
        wall_of(2, &[v0, v0, v0, v1, v1, v1], &points, at)
    };
    for za in [Vec3::Z, -Vec3::Z] {
        for zb in [Vec3::Z, -Vec3::Z] {
            for ((xs, ex), (ys, ey)) in [
                (
                    part([0.0, 2.0], [0.0, 2.0], (Vec3::X, za)),
                    part([1.0, 3.0], [1.0, 3.0], (turned, zb)),
                ),
                (
                    part([0.0, 3.0], [0.0, 3.0], (Vec3::X, za)),
                    part([1.0, 2.0], [2.0, 1.0], (turned, zb)),
                ),
            ] {
                for x in &xs {
                    for y in &ys {
                        for (p, ep, q, eq) in [(x, &ex, y, &ey), (y, &ey, x, &ex)] {
                            let ps = pieces(ask(p, ep, q, eq));
                            one_place(p, q, &ps);
                            let area = covered(&ps);
                            assert!((area - 1.0).abs() < 1e-12, "{za:?} {zb:?}: {area}");
                        }
                    }
                }
            }
        }
    }
}

/// Parts of one revolution, one turned: the stretch of angle and height they share, a side
/// where they meet end to end, and no coincidence where they stand apart or are two surfaces.
#[test]
fn parts_of_a_turned_revolution_share_what_both_reach() {
    let a = vase(Point3::ORIGIN, Vec3::Z, Vec3::X, &VASE);
    let b = vase(Point3::ORIGIN, Vec3::Z, Vec3::Y, &VASE);
    // the second's quarter turns start a quarter on
    let ae = Extent2d::from_bounds(0.25, 0.0, 0.75, 0.6).unwrap();
    let be = Extent2d::from_bounds(0.25, 0.4, 0.75, 1.0).unwrap();
    let ps = pieces(ask(&a, &ae, &b, &be));
    assert_eq!(ps.len(), 1, "{ps:?}");
    one_place(&a, &b, &ps);
    let (lo, hi) = (ps[0].on_a[0], ps[0].on_a[2]);
    assert!(
        (lo.x - 0.5).abs() < 1e-12 && (hi.x - 0.75).abs() < 1e-12,
        "{ps:?}"
    );
    assert!(
        (lo.y - 0.4).abs() < 1e-12 && (hi.y - 0.6).abs() < 1e-12,
        "{ps:?}"
    );
    // end to end along the generator
    let above = Extent2d::from_bounds(0.25, 0.6, 0.75, 1.0).unwrap();
    let ps = pieces(ask(&a, &ae, &b, &above));
    assert_eq!(ps.len(), 1, "{ps:?}");
    assert!(ps[0].on_a.iter().all(|q| q.y == 0.6), "{ps:?}");
    // apart along it
    let past = Extent2d::from_bounds(0.25, 0.7, 0.75, 1.0).unwrap();
    assert!(!one_surface(&ask(&a, &ae, &b, &past)));
    // 45 zones off across the axis: two surfaces
    let off = vase(Point3::new(4.5e-4, 0.0, 0.0), Vec3::Z, Vec3::Y, &VASE);
    assert!(!one_surface(&ask(&a, &ae, &off, &be)));
}

/// The degree-one vase `(1, 0), (2, 1), (2, 2)` about z, starting its turn towards `start`.
fn cup(start: Vec3) -> Surface {
    let e = start.normalized().unwrap().as_vec();
    let net = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
        [(1.0, 0.0), (2.0, 1.0), (2.0, 2.0)]
            .map(|(r, h)| (e * r + Vec3::Z * h).to_array())
            .to_vec(),
        None,
    )
    .unwrap();
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(net)),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::Z,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

/// Each piece's `u` on the two surfaces, lowest first.
fn us(ps: &[Overlap]) -> Vec<([f64; 2], [f64; 2])> {
    let mut us: Vec<_> = ps
        .iter()
        .map(|p| ([p.on_a[0].x, p.on_a[1].x], [p.on_b[0].x, p.on_b[1].x]))
        .collect();
    us.sort_by(|p, q| p.0[0].total_cmp(&q.0[0]));
    us
}

/// Review 1222yB: every meridian two parts of one turned revolution share is told. The two
/// halves of a vase meet along both their sides, in either order; a half and the rest of the
/// vase and a little more overlap by that and still meet along the other side; and a narrow
/// second overlap, a tenth of a millimetre and less, stands beside a wide one.
#[test]
fn every_side_two_parts_of_a_turned_revolution_share_is_told() {
    let (a, b) = (cup(Vec3::X), cup(Vec3::Y));
    let part = |lo: f64, hi: f64| Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
    // `b`'s u is a quarter behind `a`'s
    let (half, rest) = (part(0.0, 0.5), part(0.25, 0.75));
    for (x, xe, y, ye, want) in [
        (&a, &half, &b, &rest, [(0.0, 0.75), (0.5, 0.25)]),
        (&b, &rest, &a, &half, [(0.25, 0.5), (0.75, 0.0)]),
    ] {
        let ps = pieces(ask(x, xe, y, ye));
        one_place(x, y, &ps);
        let got = us(&ps);
        assert_eq!(got.len(), 2, "{got:?}");
        for ((on_x, on_y), (wx, wy)) in got.iter().zip(want) {
            assert!(on_x.iter().all(|u| (u - wx).abs() < 1e-12), "{got:?}");
            assert!(on_y.iter().all(|u| (u - wy).abs() < 1e-12), "{got:?}");
        }
    }
    // an overlap at one side, a touch at the other
    let more = part(0.125, 0.75);
    for (x, xe, y, ye) in [(&a, &half, &b, &more), (&b, &more, &a, &half)] {
        let ps = pieces(ask(x, xe, y, ye));
        one_place(x, y, &ps);
        let widths: Vec<f64> = us(&ps).iter().map(|(u, _)| u[1] - u[0]).collect();
        assert_eq!(widths.len(), 2, "{widths:?}");
        assert!(
            widths.iter().filter(|w| w.abs() < 1e-12).count() == 1
                && widths.iter().any(|w| (w - 0.125).abs() < 1e-12),
            "{widths:?}"
        );
    }
    // overlaps at both sides, one of them narrow: from far wider than the zone to about ten
    for narrow in [1e-2, 1e-5] {
        let both = part(0.125, 0.75 + narrow);
        for (x, xe, y, ye) in [(&a, &half, &b, &both), (&b, &both, &a, &half)] {
            let ps = pieces(ask(x, xe, y, ye));
            one_place(x, y, &ps);
            let mut widths: Vec<f64> = us(&ps).iter().map(|(u, _)| u[1] - u[0]).collect();
            widths.sort_by(f64::total_cmp);
            assert_eq!(widths.len(), 2, "{widths:?}");
            assert!(
                (widths[0] / narrow - 1.0).abs() < 0.2 && (widths[1] - 0.125).abs() < 1e-12,
                "{widths:?}"
            );
        }
    }
}

/// The same of the closed forms' walls: two half cylinders on one axis meet along both rulings.
#[test]
fn two_half_cylinders_touch_along_both_rulings() {
    use scx_num::frame::{Frame, Sense};
    use scx_surface::Cylinder;
    let wall = |x: Vec3| {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(3.0), Sense::Forward).unwrap())
    };
    // (a cylinder's u runs over its rim, 2 pi r)
    let whole = std::f64::consts::TAU * 3.0;
    let half = Extent2d::from_bounds(0.0, 0.0, whole / 2.0, 4.0).unwrap();
    let (a, b) = (wall(Vec3::X), wall(-Vec3::X));
    let ps = pieces(ask(&a, &half, &b, &half));
    one_place(&a, &b, &ps);
    assert_eq!(ps.len(), 2, "{ps:?}");
    let mut at: Vec<f64> = ps.iter().map(|p| a.point(p.on_a[0]).x).collect();
    at.sort_by(f64::total_cmp);
    assert!(
        (at[0] + 3.0).abs() < 1e-9 && (at[1] - 3.0).abs() < 1e-9,
        "{at:?}"
    );
}

/// A closed form's own uv at STEP's.
fn step(s: &Surface, u: f64, v: f64) -> Point2 {
    let p = Point2::new(u, v);
    match s {
        Surface::Cylinder(k) => k.from_step(p),
        Surface::Cone(k) => k.from_step(p),
        Surface::Sphere(k) => k.from_step(p),
        Surface::Torus(k) => k.from_step(p),
        other => panic!("{other:?}"),
    }
}

/// Two patches of one closed form's kind, their STEP extents given, asked in both orders: the
/// answers are one place on both to the tolerance, and as many pieces either way.
fn both_ways(a: (&Surface, [f64; 4]), b: (&Surface, [f64; 4])) -> usize {
    let e = |(s, [u0, v0, u1, v1]): (&Surface, [f64; 4])| {
        let (p, q) = (step(s, u0, v0), step(s, u1, v1));
        Extent2d::from_bounds(p.x, p.y, q.x, q.y).unwrap()
    };
    let count = |(s, x): (&Surface, [f64; 4]), (t, y): (&Surface, [f64; 4])| match ask(
        s,
        &e((s, x)),
        t,
        &e((t, y)),
    ) {
        Closed::Solved(Intersection::Coincident(ps)) => {
            for p in &ps {
                for (x, y) in p.on_a.iter().zip(&p.on_b) {
                    let d = (s.point(*x) - t.point(*y)).length();
                    assert!(d <= 1e-5 + 1e-13, "{d} at {x:?} {y:?}");
                }
            }
            ps.len()
        }
        Closed::Solved(Intersection::Empty) => 0,
        other => panic!("{other:?}"),
    };
    let (n, m) = (count(a, b), count(b, a));
    assert_eq!(n, m, "the two orders");
    n
}

const TURN: f64 = core::f64::consts::TAU;
const HALF: f64 = core::f64::consts::PI;

/// Review 1222zT: a side is told only where the radii's difference and the gaps in both
/// coordinates are together within the tolerance.
#[test]
fn a_walls_side_is_within_the_tolerance_by_all_its_gaps_together() {
    use scx_num::frame::{Frame, Sense};
    use scx_surface::Cylinder;
    let wall = |r: f64| {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    };
    let (a, b) = (wall(3.0), wall(3.000_008));
    let half = (&a, [0.0, 0.0, HALF, 4.0]);
    // 8e-6 out and 8e-6 round: 1.13e-5 apart, so the shared quarter alone
    let far = 8e-6 / 3.0;
    let past = |g: f64| [HALF / 2.0, 0.0, TURN - g, 4.0];
    assert_eq!(both_ways(half, (&b, past(far))), 1);
    // 8e-6 out and 3e-6 round, or 8e-6 round alone: the quarter and the side
    assert_eq!(both_ways(half, (&b, past(3e-6 / 3.0))), 2);
    assert_eq!(both_ways(half, (&a, past(far))), 2);
    // one wall, the parts apart round it, up it, and both at once
    let part = |g: f64, up: f64| (&a, [HALF + g, 4.0 + up, 1.5 * HALF, 8.0]);
    assert_eq!(both_ways(half, part(far, 0.0)), 1);
    assert_eq!(both_ways(half, part(0.0, 8e-6)), 1);
    assert_eq!(both_ways(half, part(far, 8e-6)), 0);
}

/// Whether two patches of closed forms, their STEP extents given, are told apart, in both orders.
fn told_apart(a: (&Surface, [f64; 4]), b: (&Surface, [f64; 4])) -> [bool; 2] {
    let of = |(s, [u0, v0, u1, v1]): (&Surface, [f64; 4])| {
        let (p, q) = (step(s, u0, v0), step(s, u1, v1));
        Extent2d::from_bounds(p.x, p.y, q.x, q.y).unwrap()
    };
    let (ea, eb) = (of(a), of(b));
    [ask(a.0, &ea, b.0, &eb), ask(b.0, &eb, a.0, &ea)]
        .map(|x| matches!(x, Closed::Solved(Intersection::Empty)))
}

/// The points of two patches at STEP's uv, apart.
fn apart(a: (&Surface, [f64; 2]), b: (&Surface, [f64; 2])) -> f64 {
    let at = |(s, [u, v]): (&Surface, [f64; 2])| s.point(step(s, u, v));
    (at(a) - at(b)).length()
}

fn upright_cone(r: f64, k: f64) -> Surface {
    use scx_num::frame::{Frame, Sense};
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let cone = scx_surface::Cone::new(f, Length::from_mm(r), fmath::atan(k), Sense::Forward);
    Surface::Cone(cone.unwrap())
}

fn upright_wall(r: f64) -> Surface {
    use scx_num::frame::{Frame, Sense};
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let wall = scx_surface::Cylinder::new(f, Length::from_mm(r), Sense::Forward);
    Surface::Cylinder(wall.unwrap())
}

/// Review 1225L: a cone and a cylinder over a shared band of heights, their nearest points off
/// it, down the cone: 9.88e-6 apart, though 1.009e-5 at every shared height.
#[test]
fn a_cone_nearer_below_the_shared_heights_is_not_told_apart() {
    let z = 1e-5;
    let (a, b) = (upright_cone(3.0 + 0.55 * z, 0.4), upright_wall(3.0));
    let start = 1.0 + 0.846 * z / 3.0;
    let h = -0.4 * 0.55 * z / 1.16;
    let d = apart((&a, [1.0, h]), (&b, [start, 0.0]));
    assert!((d - 9.881_766e-6).abs() < 1e-11, "{d}");
    let told = told_apart(
        (&a, [0.0, -3.0 * z, 1.0, 1.05 * z]),
        (&b, [start, 0.0, 2.0, 1.05 * z]),
    );
    assert_eq!(told, [false; 2]);
}

/// A cone below a cylinder 9e-6 wider than its end, the angles `g` apart: a little down the
/// cone, where it is wider, it is `9e-6 / sqrt(1.16)` from the cylinder's end in the meridian
/// plane, so 9.74e-6 in all where `3 g` is 5e-6 and 1.029e-5 where it is 6e-6.
#[test]
fn a_cone_below_a_wider_cylinder_is_apart_only_past_the_tolerance() {
    let (a, b) = (upright_cone(3.0, -0.4), upright_wall(3.000_009));
    let h = -0.4 * 9e-6 / 1.16;
    for (round, d, apart_there) in [(5e-6, 9.738e-6, false), (6e-6, 1.0288e-5, true)] {
        let start = HALF + round / 3.0;
        let nearest = apart((&a, [HALF, h]), (&b, [start, 0.0]));
        assert!((nearest - d).abs() < 1e-9, "{nearest}");
        let told = told_apart(
            (&a, [0.0, -2.0, HALF, 0.0]),
            (&b, [start, 0.0, 1.5 * HALF, 2.0]),
        );
        assert_eq!(told, [apart_there; 2], "{round}");
    }
}

/// Two steep cones (slope 10), radii 9e-6 apart, so 9e-7 square to the walls: apart by the
/// angle between them alone, 8e-6 and 1.1e-5 at the least radius.
#[test]
fn steep_cones_are_apart_by_the_distance_square_to_them() {
    let (a, b) = (upright_cone(3.0, 10.0), upright_cone(3.000_009, 10.0));
    let part = |round: f64| [1.0 + round / 3.0, 0.0, 2.0, 2.0];
    let first = (&a, [0.0, 0.0, 1.0, 2.0]);
    assert_eq!(told_apart(first, (&b, part(8e-6))), [false; 2]);
    assert_eq!(told_apart(first, (&b, part(1.1e-5))), [true; 2]);
}

/// PF7465: two patches of one sphere by its pole, the first reaching nearer to it. At the
/// latitudes both hold they are 1.35e-5 apart and more; across them, 8.47e-6. With the first's
/// top at the second's latitude and both farther down, 1.35e-4: apart.
#[test]
fn patches_of_a_sphere_nearest_across_latitudes_are_not_told_apart() {
    use scx_num::frame::{Frame, Sense};
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ball = scx_surface::Sphere::new(f, Length::from_mm(10.0), Sense::Forward).unwrap();
    let s = Surface::Sphere(ball);
    let below = |by: f64| HALF / 2.0 - by;
    let d = apart((&s, [1.0, below(1e-7)]), (&s, [3.0, below(8e-7)]));
    assert!((d - 8.465e-6).abs() < 1e-8, "{d}");
    let patches = |x: f64, y: f64| {
        let (a, b) = ([0.0, 0.0, 1.0, below(x)], [3.0, 0.0, 4.0, below(y)]);
        told_apart((&s, a), (&s, b))
    };
    assert_eq!(patches(1e-7, 8e-7), [false; 2]);
    assert_eq!(patches(8e-6, 8e-6), [true; 2]);
}

/// Two tori, the second 8e-6 lower, their tubes' angles 1.1e-5 of arc apart at the outer
/// equator: 3e-6 apart in space. Moved 5e-7 the other way they are
/// past the tolerance.
#[test]
fn a_torus_moved_towards_the_gap_round_its_tube_is_not_told_apart() {
    use scx_num::frame::{Frame, Sense};
    let mm = Length::from_mm;
    let torus = |h: f64| {
        let f = Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
        let t = scx_surface::Torus::new(f, mm(5.0), mm(2.0), Sense::Forward).unwrap();
        Surface::Torus(t)
    };
    let gap = 1.1e-5 / 2.0;
    let a = torus(0.0);
    let (below, above) = ([0.0, HALF, 1.0, TURN], [0.0, gap, 1.0, 1.0]);
    let lower = torus(-8e-6);
    let d = apart((&a, [0.5, 0.0]), (&lower, [0.5, gap]));
    assert!((d - 3e-6).abs() < 1e-9, "{d}");
    assert_eq!(told_apart((&a, below), (&lower, above)), [false; 2]);
    assert_eq!(told_apart((&a, below), (&torus(5e-7), above)), [true; 2]);
}

/// The same on a torus, where both coordinates turn: halves meet along both sides round the
/// axis and round the tube, quarters at four corners, and corners off by both gaps at none.
#[test]
fn a_torus_parts_meet_at_every_place_within_the_tolerance() {
    use scx_num::frame::{Frame, Sense};
    use scx_surface::Torus;
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let t = Surface::Torus(Torus::new(f, mm(5.0), mm(2.0), Sense::Forward).unwrap());
    let of = |u: [f64; 2], v: [f64; 2]| (&t, [u[0], v[0], u[1], v[1]]);
    let (lower, upper) = ([0.0, HALF], [HALF, TURN]);
    assert_eq!(both_ways(of(lower, lower), of(upper, lower)), 2);
    assert_eq!(both_ways(of(lower, lower), of(lower, upper)), 2);
    assert_eq!(both_ways(of(lower, lower), of(upper, upper)), 4);
    // the corners at tube angles 0 and pi are 7 and 3 off the axis: 8.4e-6 and 3.6e-6 round it,
    // with 9.5e-6 round the tube 1.27e-5 and 1.016e-5 apart
    let (gu, gv) = (1.2e-6, 9.5e-6 / 2.0);
    let short = |g: f64| [HALF + g, TURN - g];
    assert_eq!(both_ways(of(lower, lower), of(short(gu), short(gv))), 0);
    assert_eq!(both_ways(of(lower, lower), of(upper, short(gv))), 4);
}

/// Review 1222zT: a narrow overlap no wide one covers is kept whichever surface comes first,
/// the axes opposed.
#[test]
fn a_narrow_overlap_is_kept_in_both_orders() {
    let turn = scx_curve::arcs::Arcs::turn(1.0);
    let part = |to: f64| Extent2d::from_bounds(0.0, 0.0, turn.parameter(to), 1.0).unwrap();
    let points = [(1.0, 0.0), (2.0, 1.0), (2.0, 2.0)];
    let cup_about = |axis: Vec3, start: f64| {
        let e = Vec3::new(fmath::cos(start), fmath::sin(start), 0.0);
        let net = scx_nurbs::NurbsCurve::new(
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
            points
                .map(|(r, h)| (e * r + Vec3::Z * h).to_array())
                .to_vec(),
            None,
        )
        .unwrap();
        let r = Revolution::new(
            &Curve::Nurbs(Arc::new(net)),
            Extent1d::new(0.0, 1.0).unwrap(),
            Point3::ORIGIN,
            axis,
        )
        .unwrap();
        Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
    };
    // the second's angle b is the first's 4e-6 - b
    let (a, b) = (cup_about(Vec3::Z, 0.0), cup_about(-Vec3::Z, 4e-6));
    let (ae, be) = (part(TURN - 4e-6), part(TURN - 1e-5));
    for (x, xe, y, ye) in [(&a, &ae, &b, &be), (&b, &be, &a, &ae)] {
        let ps = pieces(ask(x, xe, y, ye));
        one_place(x, y, &ps);
        let mut widths: Vec<f64> = us(&ps)
            .iter()
            .map(|(u, _)| turn.angle(u[1]) - turn.angle(u[0]))
            .collect();
        widths.sort_by(f64::total_cmp);
        assert_eq!(widths.len(), 2, "{widths:?}");
        assert!((widths[0] - 4e-6).abs() < 1e-12, "{widths:?}");
        assert!((widths[1] - (TURN - 1.8e-5)).abs() < 1e-12, "{widths:?}");
    }
}
