// Written for solidcorex. Apache-2.0.
//! Closed-form truths of [`super`]: the pin's `geom::curve_sweep` tests (#22680) in scx's
//! forms, plus each piece's surface read back against the curve it sweeps.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use scx_base::hash::Rng;
use scx_curve::arcs::Arcs;
use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::rational::Rational;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::KnotVector;
use scx_surface::Surface;

use super::*;

/// The default document's resolution, which every sweep here is written for.
const RES: Resolution = Resolution::DEFAULT;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn sample(at: Point3, feet: &[(Point3, Vec3)]) -> Sample {
    Sample {
        at,
        feet: feet
            .iter()
            .map(|&(at, normal)| Foot { at, normal })
            .collect(),
    }
}

fn span(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece {
        curve: Curve::Line(Line::new(a, b - a).unwrap()),
        span: span(0.0, 1.0),
    }
}

/// The arc of `radius` about `centre` in the plane square to `z`, `x` toward its start, over
/// the angles `[a, b]`, run in `sense` about `z`.
fn arc(centre: Point3, z: Vec3, x: Vec3, radius: f64, sense: Sense, a: f64, b: f64) -> Piece {
    let frame = Frame::new(centre, z, x).unwrap();
    Piece {
        curve: Curve::Circle(Circle::new(frame, Length::from_mm(radius), sense).unwrap()),
        span: span(a, b),
    }
}

fn boxed(lo: Point3, hi: Point3) -> Extent3d {
    Extent3d::from_corners(lo, hi).unwrap()
}

/// The surface's point and front normal at `uv`.
fn at(s: &Surface, u: f64, v: f64) -> (Point3, Vec3) {
    let uv = Point2::new(u, v);
    (
        s.point(uv),
        s.normal(uv, [Approach::Above; 2]).unwrap().as_vec(),
    )
}

/// The curve's left as the sweep `d` sees it at `t`: `d x C'(t)`, unitized.
fn left(c: &Curve, t: f64, d: Vec3) -> Vec3 {
    let jet = c.jet::<1>(t, Approach::Above);
    d.cross(jet.d[0]).normalized().unwrap().as_vec()
}

#[test]
fn the_direction_is_the_mean_normal_at_the_nearest_feet() {
    // On a cylinder of radius 29 about y: the normals tilt either side and their mean is z.
    let n = |x: f64| Vec3::new(x / 29.0, 0.0, (29.0_f64 * 29.0 - x * x).sqrt() / 29.0);
    let s: Vec<Sample> = [-20.0, 0.0, 20.0]
        .iter()
        .map(|x| sample(p(*x, 0.0, 0.0), &[(p(*x, 0.0, 0.0), n(*x))]))
        .collect();
    let d = sweep_direction(&s, None).unwrap();
    assert!((d.as_vec() - Vec3::Z).length() < 1e-15, "{d:?}");
    // Of two faces, the nearer foot decides.
    let two = [sample(
        Point3::ORIGIN,
        &[
            (p(0.0, 0.0, 5.0), Vec3::X),
            (p(0.0, 0.0, 1.0), Vec3::Y * 3.0),
        ],
    )];
    assert_eq!(sweep_direction(&two, None).unwrap().as_vec(), Vec3::Y);
    // A given direction is unitized.
    assert_eq!(
        sweep_direction(&s, Some(Vec3::new(0.0, 0.0, -4.0)))
            .unwrap()
            .as_vec(),
        -Vec3::Z
    );
}

#[test]
fn a_sweep_along_the_face_everywhere_is_refused() {
    let flat: Vec<Sample> = (0..5)
        .map(|i| {
            let x = f64::from(i);
            sample(p(x, 0.0, 0.0), &[(p(x, 0.0, 0.0), Vec3::Z)])
        })
        .collect();
    assert_eq!(
        sweep_direction(&flat, Some(Vec3::Y)),
        Err(SweepRefusal::AlongFace)
    );
    // Half a degree off the face still runs along it; two degrees cut across.
    let tilt = |deg: f64| {
        let r = deg.to_radians();
        Vec3::new(0.0, fmath::cos(r), fmath::sin(r))
    };
    assert_eq!(
        sweep_direction(&flat, Some(tilt(0.5))),
        Err(SweepRefusal::AlongFace)
    );
    assert!(sweep_direction(&flat, Some(tilt(2.0))).is_ok());
    assert_eq!(
        sweep_direction(&flat, Some(Vec3::ZERO)),
        Err(SweepRefusal::NoDirection)
    );
    assert_eq!(
        sweep_direction(&flat, Some(Vec3::new(f64::NAN, 0.0, 1.0))),
        Err(SweepRefusal::NoDirection)
    );
    let bare = [sample(Point3::ORIGIN, &[])];
    assert_eq!(sweep_direction(&bare, None), Err(SweepRefusal::NoFace));
    // With no face under the curve a given direction stands.
    assert_eq!(
        sweep_direction(&bare, Some(Vec3::Y * 2.0))
            .unwrap()
            .as_vec(),
        Vec3::Y
    );
    // Normals that cancel give no direction.
    let both = [
        sample(Point3::ORIGIN, &[(Point3::ORIGIN, Vec3::Z)]),
        sample(p(1.0, 0.0, 0.0), &[(p(1.0, 0.0, 0.0), -Vec3::Z)]),
    ];
    assert_eq!(sweep_direction(&both, None), Err(SweepRefusal::NoDirection));
}

#[test]
fn the_cutoff_is_where_a_crossing_moves_57_times_an_error() {
    assert!((1.0 / ALONG_FACE - 57.298_688_498_550_18).abs() < 1e-9);
    assert!((ALONG_FACE - fmath::sin(1.0_f64.to_radians())).abs() < 1e-17);
    let flat = [sample(Point3::ORIGIN, &[(Point3::ORIGIN, Vec3::Z)])];
    let tilt = |deg: f64| {
        let r = deg.to_radians();
        Vec3::new(0.0, fmath::cos(r), fmath::sin(r))
    };
    assert_eq!(
        sweep_direction(&flat, Some(tilt(0.99))),
        Err(SweepRefusal::AlongFace)
    );
    assert!(sweep_direction(&flat, Some(tilt(1.01))).is_ok());
}

#[test]
fn a_closed_line_loop_is_plane_strips_on_its_left() {
    // The square (0,0)-(10,0)-(10,10)-(0,10) at z = 2, counter-clockwise seen from +z.
    let c = [
        p(0.0, 0.0, 2.0),
        p(10.0, 0.0, 2.0),
        p(10.0, 10.0, 2.0),
        p(0.0, 10.0, 2.0),
    ];
    let pieces: Vec<Piece> = (0..4).map(|i| line(c[i], c[(i + 1) % 4])).collect();
    let reach = boxed(p(-1.0, -1.0, -1.0), p(11.0, 11.0, 5.0));
    let s = sweep(&pieces, UnitVec3::Z, &reach, RES).unwrap();
    assert_eq!(s.len(), 4, "closed: no run-on lines");
    for (i, w) in s.iter().enumerate() {
        assert!(matches!(w.surface, Surface::Plane(_)));
        assert_eq!((w.u, w.v), (None, Some(span(0.0, 10.0))));
        // v runs the side from its start to its end; u is the height.
        let (a, b) = (c[i], c[(i + 1) % 4]);
        let (s0, n) = at(&w.surface, 0.0, 0.0);
        let (s1, _) = at(&w.surface, 3.0, 10.0);
        assert!(s0.distance(a) < 1e-14 && s1.distance(b + Vec3::Z * 3.0) < 1e-14);
        // The front is the left of travel seen from +z: inside the square.
        let want = Vec3::Z.cross((b - a).normalized().unwrap().as_vec());
        assert!((n - want).length() < 1e-15, "{i}: {n:?}");
    }
}

#[test]
fn a_slanting_line_sweeps_its_run_across_the_sweep() {
    // From (0,0,0) to (10,0,10) swept along z: v along x, ten long; the strip holds the line.
    let reach = boxed(p(-1.0, -1.0, -1.0), p(11.0, 1.0, 11.0));
    let open = sweep(
        &[line(Point3::ORIGIN, p(10.0, 0.0, 10.0))],
        UnitVec3::Z,
        &reach,
        RES,
    )
    .unwrap();
    assert_eq!(open.len(), 1, "an end line is lengthened, not added to");
    let w = &open[0];
    let v = w.v.unwrap();
    // Lengthened past the box both ways across the sweep: by the box's diagonal and the
    // distance from the farther end to its middle.
    let far = reach_past(&reach, Point3::ORIGIN).max(reach_past(&reach, p(10.0, 0.0, 10.0)));
    assert!(
        (v.max() - v.min() - (10.0 + 2.0 * far)).abs() < 1e-12,
        "{v:?}"
    );
    let (o, n) = at(&w.surface, 0.0, 0.0);
    assert!((n - Vec3::Y).length() < 1e-15);
    // The run-on start lies on the line's continuation.
    assert!((o.x + far).abs() < 1e-12 && (o.z + far).abs() < 1e-12 && o.y.abs() < 1e-15);
    // A line along the sweep has no area.
    assert_eq!(
        sweep(
            &[line(Point3::ORIGIN, p(0.0, 0.0, 3.0))],
            UnitVec3::Z,
            &reach,
            RES
        ),
        Err(SweepError::Refused(SweepRefusal::EndAlongSweep(0)))
    );
}

#[test]
fn an_arc_about_the_sweep_is_a_cylinder_strip_on_its_left() {
    let reach = boxed(p(-6.0, -6.0, -1.0), p(6.0, 6.0, 4.0));
    // A quarter turn of radius 5 about +z from (5, 0, 2), both senses and both sweeps.
    for (sense, d, inside) in [
        (Sense::Forward, UnitVec3::Z, true),
        (Sense::Forward, -UnitVec3::Z, false),
        (Sense::Reversed, UnitVec3::Z, false),
        (Sense::Reversed, -UnitVec3::Z, true),
    ] {
        let a = arc(
            p(0.0, 0.0, 2.0),
            Vec3::Z,
            Vec3::X,
            5.0,
            sense,
            0.0,
            FRAC_PI_2,
        );
        let ends = (a.curve.point(0.0), a.curve.point(FRAC_PI_2));
        // Closed with a chord so no run-on lines are added.
        let s = sweep(&[a.clone(), line(ends.1, ends.0)], d, &reach, RES).unwrap();
        let Surface::Cylinder(cyl) = &s[0].surface else {
            panic!("{:?}", s[0].surface)
        };
        assert_eq!(cyl.radius(), Length::from_mm(5.0));
        let u = s[0].u.unwrap();
        assert_eq!(s[0].v, None);
        let (p0, n0) = at(&s[0].surface, u.min(), 0.0);
        let (p1, _) = at(&s[0].surface, u.max(), 0.0);
        assert!(
            p0.distance(ends.0) < 1e-14 && p1.distance(ends.1) < 1e-14,
            "{sense:?}"
        );
        // The front is the left: inward (toward the axis) when the left is inside.
        let radial = (p0 - p(0.0, 0.0, 2.0)).normalized().unwrap().as_vec();
        assert!((n0 - radial * if inside { -1.0 } else { 1.0 }).length() < 1e-15);
        assert!((n0 - left(&a.curve, 0.0, d.as_vec())).length() < 1e-15);
    }
}

#[test]
fn only_an_exactly_parallel_axis_gets_a_cylinder() {
    // An axis 1e-12 off the sweep: a cylinder about it would drift from the sheet, so the arc
    // is extruded along the sweep itself.
    let reach = boxed(p(-6.0, -6.0, -100.0), p(6.0, 6.0, 100.0));
    let a = arc(
        p(0.0, 0.0, 2.0),
        Vec3::new(1e-12, 0.0, 1.0),
        Vec3::X,
        5.0,
        Sense::Forward,
        0.0,
        FRAC_PI_2,
    );
    let (s0, s1) = (a.curve.point(0.0), a.curve.point(FRAC_PI_2));
    let s = sweep(&[a.clone(), line(s1, s0)], UnitVec3::Z, &reach, RES).unwrap();
    let w = &s[0];
    assert!(matches!(w.surface, Surface::Procedural(_)));
    // u is the quarter-arc parameter of the angle: a quarter turn over [0, 1/4].
    let u = w.u.unwrap();
    assert!(
        u.min().abs() < 1e-15 && (u.max() - 0.25).abs() < 1e-15,
        "{u:?}"
    );
    let v = w.v.unwrap();
    for t in [0.0, 0.4, 1.1, FRAC_PI_2] {
        for h in [v.min(), 0.0, v.max()] {
            // S(t, h) = G(t) - h z: moved exactly along the sweep.
            let (q, n) = at(&w.surface, Arcs::turn(1.0).parameter(t), h);
            let g = a.curve.point(t);
            assert!(q.distance(g - Vec3::Z * h) < 1e-12, "{t} {h}");
            assert!((n - left(&a.curve, t, Vec3::Z)).length() < 1e-12);
        }
    }
    // The sheet passes the box along z from every point of the arc.
    assert!(v.max() - v.min() >= 200.0);
}

#[test]
fn a_tilted_open_arc_extrudes_and_runs_on_by_lines() {
    // Half a circle of radius 4 about (0, 1, 1)/sqrt 2 through (1, 2, 3), swept along z.
    let k = Vec3::new(0.0, 1.0, 1.0);
    let a = arc(p(1.0, 2.0, 3.0), k, Vec3::X, 4.0, Sense::Forward, 0.0, PI);
    let reach = boxed(p(-6.0, -6.0, -6.0), p(6.0, 8.0, 8.0));
    let s = sweep(std::slice::from_ref(&a), UnitVec3::Z, &reach, RES).unwrap();
    assert_eq!(s.len(), 3, "a line before, the arc, a line after");
    assert!(matches!(s[0].surface, Surface::Plane(_)));
    assert!(matches!(s[1].surface, Surface::Procedural(_)));
    assert!(matches!(s[2].surface, Surface::Plane(_)));
    // The lead line ends at the arc's start and runs along its tangent there.
    let (start, end) = (a.curve.point(0.0), a.curve.point(PI));
    let lead_v = s[0].v.unwrap();
    let (lead_start, _) = at(&s[0].surface, 0.0, 0.0);
    let (lead_end, _) = at(&s[0].surface, (start - lead_start).z, lead_v.max());
    assert!(lead_end.distance(start) < 1e-12, "{lead_end:?}");
    let (tail_start, _) = at(&s[2].surface, 0.0, 0.0);
    assert!(tail_start.distance(end) < 1e-12);
    // The extrusion's heights: every point of the circle passes every corner of the box.
    let v = s[1].v.unwrap();
    let kz = k.normalized().unwrap().as_vec();
    let half = 4.0 * (1.0 - kz.z * kz.z).sqrt();
    assert!((v.min() - (3.0 - half - 8.0)).abs() < 1e-12, "{v:?}");
    assert!((v.max() - (3.0 + half + 6.0)).abs() < 1e-12, "{v:?}");
}

#[test]
fn an_ellipse_arc_extrudes_exactly() {
    let frame = Frame::new(p(1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 1.0), Vec3::Y).unwrap();
    let e = Ellipse::new(
        frame,
        Length::from_mm(3.0),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let piece = Piece {
        curve: Curve::Ellipse(e),
        span: span(0.0, TAU),
    };
    let reach = boxed(p(-5.0, -5.0, -5.0), p(5.0, 5.0, 5.0));
    let s = sweep(std::slice::from_ref(&piece), UnitVec3::Z, &reach, RES).unwrap();
    assert_eq!(s.len(), 1, "a whole ellipse closes");
    assert_eq!(s[0].u, Some(span(0.0, 1.0)));
    for t in [0.0, 1.0, 4.0] {
        let (q, n) = at(&s[0].surface, Arcs::turn(1.0).parameter(t), 2.5);
        assert!(q.distance(piece.curve.point(t) - Vec3::Z * 2.5) < 1e-12);
        assert!((n - left(&piece.curve, t, Vec3::Z)).length() < 1e-12);
    }
}

#[test]
fn ends_closes_and_turns() {
    let reach = boxed(Point3::ORIGIN, p(3.0, 4.0, 0.0));
    assert_eq!(reach_past(&reach, p(1.5, 2.0, 0.0)), 5.0);
    // Square to the sweep: `far` itself. At 45 degrees: far / sin 45 along (1, 0, 1).
    assert_eq!(
        run_on_across(p(1.0, 0.0, 0.0), Vec3::Y * 2.0, Vec3::Z, -3.0),
        Some(p(1.0, -3.0, 0.0))
    );
    let slant = run_on_across(Point3::ORIGIN, Vec3::new(1.0, 0.0, 1.0), Vec3::Z, 2.0).unwrap();
    assert!(slant.distance(p(2.0, 0.0, 2.0)) < 1e-12, "{slant:?}");
    assert_eq!(
        run_on_across(Point3::ORIGIN, Vec3::Z, -Vec3::Z * 3.0, 2.0),
        None
    );
    assert!(closes(p(1.0, 0.0, 0.0), p(1.0, 0.0, 0.0)));
    assert!(!closes(p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0)));
    let square = [
        Point3::ORIGIN,
        p(1.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
        Point3::ORIGIN,
    ];
    assert_eq!(turn_about(&square, Vec3::Z), 1.0);
    assert_eq!(turn_about(&square, -Vec3::Z), -1.0);
    assert_eq!(
        sweep(&[], UnitVec3::Z, &reach, RES),
        Err(SweepError::Refused(SweepRefusal::NoPieces))
    );
}

#[test]
fn a_loop_turns_one_way_unless_it_crosses_itself_or_has_no_area() {
    let square = [
        Point3::ORIGIN,
        p(1.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
        Point3::ORIGIN,
    ];
    assert_eq!(loop_turn(&square, Vec3::Z), Some(Sense::Forward));
    assert_eq!(loop_turn(&square, -Vec3::Z), Some(Sense::Reversed));
    let reversed: Vec<Point3> = square.iter().rev().copied().collect();
    assert_eq!(loop_turn(&reversed, Vec3::Z), Some(Sense::Reversed));
    // A circle of radius 0.005 in 8 points either way round.
    let circle = |sign: f64| -> Vec<Point3> {
        (0..=8)
            .map(|i| {
                let t = sign * TAU * f64::from(i) / 8.0;
                p(0.005 * fmath::cos(t), 0.005 * fmath::sin(t), 0.0)
            })
            .collect()
    };
    assert_eq!(loop_turn(&circle(1.0), Vec3::Z), Some(Sense::Forward));
    assert_eq!(loop_turn(&circle(-1.0), Vec3::Z), Some(Sense::Reversed));
    // A chord there and back encloses nothing.
    let chord = [Point3::ORIGIN, p(0.01, 0.0, 0.0), Point3::ORIGIN];
    assert_eq!(loop_turn(&chord, Vec3::Z), None);
    // A bow tie whose lobes enclose +8 and -8.
    let bow = [
        Point3::ORIGIN,
        p(4.0, 4.0, 0.0),
        p(0.0, 4.0, 2.0),
        p(4.0, 0.0, 2.0),
        Point3::ORIGIN,
    ];
    assert_eq!(turn_about(&bow, Vec3::Z), 0.0);
    assert_eq!(loop_turn(&bow, Vec3::Z), None);
    // Lobes of unequal size: the total turn (16 - 24) / 2 = -4 favours one, and the view
    // still crosses itself.
    let uneven = [
        Point3::ORIGIN,
        p(4.0, 4.0, 0.0),
        p(0.0, 4.0, 0.0),
        p(6.0, 0.0, 0.0),
        Point3::ORIGIN,
    ];
    assert_eq!(turn_about(&uneven, Vec3::Z), -4.0);
    assert_eq!(loop_turn(&uneven, Vec3::Z), None);
    // The crossing at a vertex, (2.4, 2.4), which the edge from (0, 4) to (6, 0) passes.
    let through_vertex = [
        Point3::ORIGIN,
        p(2.4, 2.4, 0.0),
        p(4.0, 4.0, 0.0),
        p(0.0, 4.0, 0.0),
        p(6.0, 0.0, 0.0),
        Point3::ORIGIN,
    ];
    assert_eq!(loop_turn(&through_vertex, Vec3::Z), None);
    // A repeated point is no touch.
    let doubled = [
        Point3::ORIGIN,
        p(1.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
        Point3::ORIGIN,
    ];
    assert_eq!(loop_turn(&doubled, Vec3::Z), Some(Sense::Forward));
    assert_eq!(loop_turn(&square, Vec3::ZERO), None);
}

#[test]
fn a_short_edge_crossed_nearly_along_it_is_seen() {
    // The edge from A = (0, 0) to B = (0.001, 0) is crossed at x = 0.0005 by the edge from
    // D = (-0.1995, -7e-7) to E = (0.2005, 7e-7), whose ends lie 7e-7 either side of AB's
    // line: AB's cross products with them are 7e-10, under the pin's band of a billionth of
    // the size squared (0.9^2 1e-9), and A and B lie 1.75e-9 from DE's line, past the touch
    // distance (0.9e-9), so the pin calls the loop counter-clockwise. The loop does cross
    // itself: AB and DE cross, and so do FA and DE just past A.
    let pts = [
        Point3::ORIGIN,
        p(0.001, 0.0, 0.0),
        p(0.3, 0.9, 0.0),
        p(-0.1995, -7e-7, 0.0),
        p(0.2005, 7e-7, 0.0),
        p(0.25, -0.8, 0.0),
        Point3::ORIGIN,
    ];
    // The crossing is real: DE's height at A's and B's x has opposite signs to A and B (both
    // on y = 0)... DE at x = 0 is below 0, at x = 0.001 above.
    let de = |x: f64| -7e-7 + (x + 0.1995) * 1.4e-6 / 0.4;
    assert!(de(0.0) < 0.0 && de(0.001) > 0.0);
    assert_eq!(loop_turn(&pts, Vec3::Z), None);
}

#[test]
fn an_arc_off_the_quarters_is_trimmed_from_whole_quarter_arcs() {
    // A tilted circle from 0.3 to 0.3 + 2 pi: five quarter arcs, so two extrusions, the first
    // over [0, 1] trimmed to the angles from 0.3 and the second over [1, 5/4] to 0.3 + 2 pi.
    let a = arc(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 1.0),
        Vec3::Y,
        2.0,
        Sense::Reversed,
        0.3,
        0.3 + TAU,
    );
    let reach = boxed(p(-3.0, -3.0, -3.0), p(3.0, 3.0, 3.0));
    let s = sweep(std::slice::from_ref(&a), UnitVec3::Z, &reach, RES).unwrap();
    assert_eq!(s.len(), 2, "closed, two turns of quarter arcs");
    let arcs = Arcs::turn(1.0);
    let (u0, u1) = (s[0].u.unwrap(), s[1].u.unwrap());
    assert!(
        (u0.min() - arcs.parameter(0.3)).abs() < 1e-15 && u0.max() == 1.0,
        "{u0:?}"
    );
    assert!(u1.min() == 1.0 && (u1.max() - arcs.parameter(0.3 + TAU)).abs() < 1e-15);
    for (w, t) in [(&s[0], 0.3), (&s[0], 3.0), (&s[1], 6.4)] {
        let (q, n) = at(&w.surface, arcs.parameter(t), -1.0);
        assert!(q.distance(a.curve.point(t) + Vec3::Z) < 1e-12, "{t}");
        assert!((n - left(&a.curve, t, Vec3::Z)).length() < 1e-12);
    }
}

/// A plane strip's frame read back: its point at `(0, 0)`, its front and its `v` axis.
fn strip_axes(w: &Swept) -> (Point3, Vec3, Vec3) {
    let (o, n) = at(&w.surface, 0.0, 0.0);
    let (q, _) = at(&w.surface, 0.0, 1.0);
    (o, n, q - o)
}

/// Every point of `c` over `[t0, t1]` lies on the strip `w`, inside its `v`, its front the
/// curve's left as `d` sees it there; the strip's `v` ends are the part's ends' runs across.
fn holds_part(w: &Swept, c: &Curve, t0: f64, t1: f64, d: Vec3) {
    assert!(matches!(w.surface, Surface::Plane(_)), "{:?}", w.surface);
    assert_eq!(w.u, None, "a plane strip runs along the sweep without end");
    let (o, n, v_axis) = strip_axes(w);
    let v = w.v.unwrap();
    for i in 0..=16 {
        let t = t0 + (t1 - t0) * f64::from(i) / 16.0;
        let q = c.point(t) - o;
        assert!(q.dot(n).abs() < 1e-12, "{t}: off the strip's plane");
        let across = q.dot(v_axis);
        assert!(
            across >= v.min() - 1e-12 && across <= v.max() + 1e-12,
            "{t}: {across} outside {v:?}"
        );
        if 0 < i && i < 16 {
            assert!(
                (n - left(c, t, d)).length() < 1e-12,
                "{t}: the front is not the left"
            );
        }
    }
    let ends = [c.point(t0) - o, c.point(t1) - o].map(|q| q.dot(v_axis));
    assert!(
        ends[0].abs() < 1e-12 && (ends[1] - v.max()).abs() < 1e-12,
        "{ends:?} {v:?}"
    );
}

#[test]
fn an_arc_in_a_plane_that_holds_the_sweep_is_its_chords_plane_strip() {
    // A third of a turn of radius 5 about z from -60 to 60 degrees, swept along x in its
    // plane: its run across x (y = 5 sin t) only grows, so it sweeps its chord's strip.
    let a = arc(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        5.0,
        Sense::Forward,
        -PI / 3.0,
        PI / 3.0,
    );
    let reach = boxed(p(-6.0, -6.0, -1.0), p(6.0, 6.0, 1.0));
    let s = sweep(std::slice::from_ref(&a), UnitVec3::X, &reach, RES).unwrap();
    assert_eq!(s.len(), 3, "a line before, the arc's strip, a line after");
    holds_part(&s[1], &a.curve, -PI / 3.0, PI / 3.0, Vec3::X);
    let v = s[1].v.unwrap();
    assert!((v.max() - 10.0 * 0.75f64.sqrt()).abs() < 1e-12, "{v:?}");
    // The run-on lines lie in the same plane and meet the strip at its edges.
    for w in [&s[0], &s[2]] {
        let (_, n, _) = strip_axes(w);
        assert!((n - Vec3::Z).length() < 1e-15, "{n:?}");
    }
    // The other sense turns the front over.
    let r = arc(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        5.0,
        Sense::Reversed,
        -PI / 3.0,
        PI / 3.0,
    );
    let s = sweep(std::slice::from_ref(&r), UnitVec3::X, &reach, RES).unwrap();
    holds_part(&s[1], &r.curve, -PI / 3.0, PI / 3.0, Vec3::X);
    assert!((strip_axes(&s[1]).1 + Vec3::Z).length() < 1e-15);
}

#[test]
fn a_fold_parts_an_in_plane_arc_into_strips_of_opposite_fronts() {
    // From -60 to 120 degrees along x: the tangent runs along x at 90 degrees, where the run
    // across turns back, so two strips: [-60, 90] up to the fold and [90, 120] back from it,
    // the second inside the first's band, its front turned over.
    let (t0, t1) = (-PI / 3.0, 2.0 * PI / 3.0);
    let a = arc(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        5.0,
        Sense::Forward,
        t0,
        t1,
    );
    let reach = boxed(p(-6.0, -6.0, -1.0), p(6.0, 6.0, 1.0));
    let s = sweep(std::slice::from_ref(&a), UnitVec3::X, &reach, RES).unwrap();
    assert_eq!(s.len(), 4, "a line, two strips, a line");
    holds_part(&s[1], &a.curve, t0, FRAC_PI_2, Vec3::X);
    holds_part(&s[2], &a.curve, FRAC_PI_2, t1, Vec3::X);
    let (n1, n2) = (strip_axes(&s[1]).1, strip_axes(&s[2]).1);
    assert!((n1 - Vec3::Z).length() < 1e-15 && (n2 + Vec3::Z).length() < 1e-15);
    let (w1, w2) = (s[1].v.unwrap(), s[2].v.unwrap());
    assert!(
        (w1.max() - 5.0 * (1.0 + 0.75f64.sqrt())).abs() < 1e-12,
        "{w1:?}"
    );
    assert!(
        (w2.max() - 5.0 * (1.0 - 0.75f64.sqrt())).abs() < 1e-12,
        "{w2:?}"
    );
    // Both meet at the fold's line along the sweep: the first's far edge, the second's near.
    let fold = a.curve.point(FRAC_PI_2);
    let (o1, _, v1) = strip_axes(&s[1]);
    let (o2, _, _) = strip_axes(&s[2]);
    let off = (fold - (o1 + v1 * w1.max())).cross(Vec3::X).length();
    assert!(off < 1e-12 && o2.distance(fold) < 1e-12, "{off}");
}

#[test]
fn a_whole_circle_in_the_sweeps_plane_is_two_strips_across_its_diameter() {
    // x toward y, so the folds (tangent along x) are at 0 and 180 degrees: two halves, each
    // the strip across the whole diameter, fronts opposite.
    let a = arc(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::Y,
        5.0,
        Sense::Forward,
        0.0,
        TAU,
    );
    let reach = boxed(p(-6.0, -6.0, -1.0), p(6.0, 6.0, 1.0));
    let s = sweep(std::slice::from_ref(&a), UnitVec3::X, &reach, RES).unwrap();
    assert_eq!(s.len(), 2, "closed, two halves");
    holds_part(&s[0], &a.curve, 0.0, PI, Vec3::X);
    holds_part(&s[1], &a.curve, PI, TAU, Vec3::X);
    for w in &s {
        assert!((w.v.unwrap().max() - 10.0).abs() < 1e-12);
    }
    assert!((strip_axes(&s[0]).1 + strip_axes(&s[1]).1).length() < 1e-15);
    // From another start, a fold inside each end part: three strips, 5, 10 and 5 across.
    let b = arc(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        5.0,
        Sense::Forward,
        0.0,
        TAU,
    );
    let s = sweep(std::slice::from_ref(&b), UnitVec3::X, &reach, RES).unwrap();
    let widths: Vec<f64> = s.iter().map(|w| w.v.unwrap().max()).collect();
    assert_eq!(widths.len(), 3, "{widths:?}");
    for (w, want) in widths.iter().zip([5.0, 10.0, 5.0]) {
        assert!((w - want).abs() < 1e-12, "{widths:?}");
    }
}

#[test]
fn a_part_beside_a_fold_with_no_strip_is_left_out() {
    // A hair (1e-10 radians) past the fold: that part runs across the sweep 5 (1 - cos 1e-10),
    // under its ends' rounding and inside the band of the part before the fold, so only that
    // part is a strip. Closed by its chord, the chain's ends need no run-on.
    let a = arc(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        5.0,
        Sense::Forward,
        -PI / 3.0,
        FRAC_PI_2 + 1e-10,
    );
    let reach = boxed(p(-6.0, -6.0, -1.0), p(6.0, 6.0, 1.0));
    let (s0, s1) = (a.curve.point(a.span.min()), a.curve.point(a.span.max()));
    let s = sweep(&[a.clone(), line(s1, s0)], UnitVec3::X, &reach, RES).unwrap();
    assert_eq!(s.len(), 2, "one strip for the arc, one for its chord");
    holds_part(&s[0], &a.curve, -PI / 3.0, FRAC_PI_2 + 1e-10, Vec3::X);
    // A piece that is all hair has no sweep.
    let b = arc(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        5.0,
        Sense::Forward,
        FRAC_PI_2 - 1e-10,
        FRAC_PI_2 + 1e-10,
    );
    let ends = (b.curve.point(b.span.min()), b.curve.point(b.span.max()));
    assert_eq!(
        sweep(&[b, line(ends.1, ends.0)], UnitVec3::X, &reach, RES),
        Err(SweepError::Refused(SweepRefusal::AlongSweep(0)))
    );
}

#[test]
fn an_end_part_thinner_than_the_zone_inside_its_neighbour_is_left_out() {
    // PF2810: 1e-3 radians past the fold, the last part runs 5 (1 - cos 1e-3) = 2.5e-6
    // across, under the zone and inside the band of the part before the fold: left out, so
    // no strip thinner than the resolution is written. At 1e-2 (2.5e-4 across) it stays.
    let reach = boxed(p(-6.0, -6.0, -1.0), p(6.0, 6.0, 1.0));
    let past = |eps: f64| {
        arc(
            Point3::ORIGIN,
            Vec3::Z,
            Vec3::X,
            5.0,
            Sense::Forward,
            -PI / 3.0,
            FRAC_PI_2 + eps,
        )
    };
    let a = past(1e-3);
    let s = sweep(std::slice::from_ref(&a), UnitVec3::X, &reach, RES).unwrap();
    assert_eq!(s.len(), 3, "a line, the strip up to the fold, a line");
    holds_part(&s[1], &a.curve, -PI / 3.0, FRAC_PI_2, Vec3::X);
    let b = past(1e-2);
    let s = sweep(std::slice::from_ref(&b), UnitVec3::X, &reach, RES).unwrap();
    assert_eq!(s.len(), 4, "a line, two strips, a line");
    // The same hair before the fold at the start: the first part is left out.
    let c = arc(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        5.0,
        Sense::Forward,
        FRAC_PI_2 - 1e-3,
        2.0 * PI / 3.0,
    );
    let s = sweep(std::slice::from_ref(&c), UnitVec3::X, &reach, RES).unwrap();
    assert_eq!(s.len(), 3, "a line, the strip from the fold, a line");
    holds_part(&s[1], &c.curve, FRAC_PI_2, 2.0 * PI / 3.0, Vec3::X);
}

#[test]
fn an_ellipse_arc_in_the_sweeps_plane_is_strips_between_its_folds() {
    // Semi-axes 3 along x and 1 along y in z = 2, from 0 to 180 degrees, swept along x: the
    // run across (y = sin t) turns at 90 degrees.
    let frame = Frame::new(p(0.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
    let e = Ellipse::new(
        frame,
        Length::from_mm(3.0),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let piece = Piece {
        curve: Curve::Ellipse(e),
        span: span(0.0, PI),
    };
    let reach = boxed(p(-4.0, -2.0, 0.0), p(4.0, 2.0, 3.0));
    let s = sweep(std::slice::from_ref(&piece), UnitVec3::X, &reach, RES).unwrap();
    assert_eq!(s.len(), 4, "a line, two strips, a line");
    holds_part(&s[1], &piece.curve, 0.0, FRAC_PI_2, Vec3::X);
    holds_part(&s[2], &piece.curve, FRAC_PI_2, PI, Vec3::X);
    assert!((strip_axes(&s[1]).1 + strip_axes(&s[2]).1).length() < 1e-15);
}

#[test]
fn the_plane_route_is_the_extrusions_flat_refusal_exactly() {
    // A plane off the sweep within 16 roundings is the extrusion's flat case: strips; one
    // 1e-12 off is a true extrusion.
    let reach = boxed(p(-6.0, -6.0, -6.0), p(6.0, 6.0, 6.0));
    let tilted = |z: f64| {
        arc(
            Point3::ORIGIN,
            Vec3::new(z, 0.0, 1.0),
            Vec3::Y,
            5.0,
            Sense::Forward,
            0.5,
            1.5,
        )
    };
    let s = sweep(
        std::slice::from_ref(&tilted(1e-17)),
        UnitVec3::X,
        &reach,
        RES,
    )
    .unwrap();
    assert!(
        matches!(s[1].surface, Surface::Plane(_)),
        "{:?}",
        s[1].surface
    );
    let s = sweep(
        std::slice::from_ref(&tilted(1e-12)),
        UnitVec3::X,
        &reach,
        RES,
    )
    .unwrap();
    assert!(
        matches!(s[1].surface, Surface::Procedural(_)),
        "{:?}",
        s[1].surface
    );
}

/// A parabola piece is swept as its exact quadratic Bezier (row PF2962; the pin's
/// `extruded_rows` on the same Bezier): the parabola `(t^2 / 2, t, 0)`, `t` in `[-2, 2]`, closed
/// by its chord and swept along z across `[-5, 5]^2 x [-1, 1]`, is its extrusion over the
/// parabola's own parameter and the heights `[-1, 1]` (the pin's rows `z = -1` and `z = 1`),
/// its front the curve's left, then the chord's plane strip. A hyperbola piece's extrusion lies
/// on the hyperbola's cylinder.
#[test]
fn an_open_conic_is_swept_as_its_exact_form() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let parabola = Piece {
        curve: Curve::Parabola(Parabola::new(frame, Length::from_mm(0.5), Sense::Forward).unwrap()),
        span: span(-2.0, 2.0),
    };
    assert!(parabola.curve.point(2.0).distance(p(2.0, 2.0, 0.0)) < 1e-12);
    let reach = boxed(p(-5.0, -5.0, -1.0), p(5.0, 5.0, 1.0));
    let chain = [parabola.clone(), line(p(2.0, 2.0, 0.0), p(2.0, -2.0, 0.0))];
    let s = sweep(&chain, UnitVec3::Z, &reach, RES).unwrap();
    assert_eq!(s.len(), 2, "{s:?}");
    assert_eq!(s[0].u, Some(span(-2.0, 2.0)));
    assert_eq!(s[0].v, Some(span(-1.0, 1.0)));
    for t in [-2.0, -0.5, 0.0, 1.25, 2.0] {
        for v in [-1.0, 0.0, 1.0] {
            let (q, n) = at(&s[0].surface, t, v);
            assert!(
                q.distance(parabola.curve.point(t) - Vec3::Z * v) < 1e-12,
                "{t} {v}"
            );
            assert!((n - left(&parabola.curve, t, Vec3::Z)).length() < 1e-12);
        }
    }
    assert!(matches!(s[1].surface, Surface::Plane(_)));
    let h = Hyperbola::new(
        frame,
        Length::from_mm(1.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let piece = Piece {
        curve: Curve::Hyperbola(h),
        span: span(-1.0, 1.5),
    };
    let s = sweep(std::slice::from_ref(&piece), UnitVec3::Z, &reach, RES).unwrap();
    let ex = s
        .iter()
        .find(|w| matches!(w.surface, Surface::Procedural(_)))
        .unwrap();
    let u = ex.u.unwrap();
    for k in 0..=8 {
        let t = u.min() + (u.max() - u.min()) * f64::from(k) / 8.0;
        let (q, _) = at(&ex.surface, t, 0.5);
        let (x, y) = (q.x, q.y / 2.0);
        assert!((x * x - y * y - 1.0).abs() < 1e-12 && x > 0.0, "{q:?}");
        assert!((q.z + 0.5).abs() < 1e-12, "{q:?}");
    }
}

// ---------------------------------------------------------------------------------------
// NURBS pieces in a plane that holds the sweep (PF2792): plane strips between their folds,
// as a flat conic's (PF2694), never the folded extrusion.

/// The polynomial NURBS of `degree` on the control points `points`, uniform knots on
/// `[0, 1]`, as a piece over its whole domain.
fn spline(degree: usize, points: &[Point3]) -> Piece {
    let n = points.len();
    let inner = n - degree - 1;
    let mut knots = vec![0.0; degree + 1];
    #[allow(clippy::cast_precision_loss)]
    knots.extend((1..=inner).map(|k| k as f64 / (inner + 1) as f64));
    knots.extend(vec![1.0; degree + 1]);
    let net = NurbsCurve::new(
        KnotVector::new(degree, knots).unwrap(),
        points.iter().map(|q| q.to_array()).collect(),
        None,
    )
    .unwrap();
    Piece {
        curve: Curve::Nurbs(Arc::new(net)),
        span: span(0.0, 1.0),
    }
}

/// The plane strips among `s` (the run-on lines included), in order.
fn planes(s: &[Swept]) -> Vec<&Swept> {
    s.iter()
        .filter(|w| matches!(w.surface, Surface::Plane(_)))
        .collect()
}

/// The cubic `(-5, 0, 10)`, `(70, 0, 25)`, `(-30, 0, 30)`, `(45, 0, 35)` in the plane `y = 0`,
/// swept along z: its run across, `x(t)`, has the derivative `3 (75 - 350 t + 350 t^2)`, whose
/// roots `t = 1/2 -+ sqrt(17500) / 700` are its two folds. Three strips (up, back, up), each
/// its part's chord's, fronts alternating, between the run-on lines.
#[test]
fn a_flat_spline_is_strips_between_its_folds() {
    let pts = [
        p(-5.0, 0.0, 10.0),
        p(70.0, 0.0, 25.0),
        p(-30.0, 0.0, 30.0),
        p(45.0, 0.0, 35.0),
    ];
    let s = spline(3, &pts);
    let reach = boxed(p(-40.0, -40.0, -40.0), p(80.0, 40.0, 80.0));
    let got = sweep(std::slice::from_ref(&s), UnitVec3::Z, &reach, RES).unwrap();
    assert_eq!(got.len(), 5, "a line, three strips, a line: {got:?}");
    assert!(got.iter().all(|w| matches!(w.surface, Surface::Plane(_))));
    let r = 17500.0_f64.sqrt() / 700.0;
    let (f1, f2) = (0.5 - r, 0.5 + r);
    holds_part(&got[1], &s.curve, 0.0, f1, Vec3::Z);
    holds_part(&got[2], &s.curve, f1, f2, Vec3::Z);
    holds_part(&got[3], &s.curve, f2, 1.0, Vec3::Z);
    let fronts: Vec<Vec3> = got[1..4].iter().map(|w| strip_axes(w).1).collect();
    assert!((fronts[0] - Vec3::Y).length() < 1e-15, "{fronts:?}");
    assert!((fronts[1] + Vec3::Y).length() < 1e-15, "{fronts:?}");
    assert!((fronts[2] - Vec3::Y).length() < 1e-15, "{fronts:?}");
}

/// A flat arc's exact rational form sweeps as the arc does: the arc of radius 5 about z from
/// -60 to 120 degrees, along x, folds at 90 degrees; its NURBS form (rational quadratics)
/// gives the same strips, the same planes and runs across, to rounding.
#[test]
fn a_flat_arcs_rational_form_sweeps_as_the_arc() {
    let (t0, t1) = (-PI / 3.0, 2.0 * PI / 3.0);
    let a = arc(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        5.0,
        Sense::Forward,
        t0,
        t1,
    );
    let form = a.curve.nurbs_over(a.span).unwrap();
    assert!(form.weights().is_some(), "rational");
    let n = Piece {
        span: form.domain(),
        curve: Curve::Nurbs(Arc::new(form)),
    };
    let reach = boxed(p(-6.0, -6.0, -1.0), p(6.0, 6.0, 1.0));
    let by_arc = sweep(std::slice::from_ref(&a), UnitVec3::X, &reach, RES).unwrap();
    let by_form = sweep(std::slice::from_ref(&n), UnitVec3::X, &reach, RES).unwrap();
    assert_eq!(by_arc.len(), 4);
    assert_eq!(by_form.len(), 4, "{by_form:?}");
    for (x, y) in by_arc.iter().zip(&by_form) {
        let ((o1, n1, v1), (o2, n2, v2)) = (strip_axes(x), strip_axes(y));
        assert!(
            o1.distance(o2) < 1e-12 && (n1 - n2).length() < 1e-12 && (v1 - v2).length() < 1e-12
        );
        let (w1, w2) = (x.v.unwrap(), y.v.unwrap());
        assert!((w1.max() - w2.max()).abs() < 1e-12, "{w1:?} {w2:?}");
    }
}

/// A parabola in a plane that holds the sweep: `(t^2 / 2, t, 0)` swept along y folds at its
/// vertex (two strips); along x its run across, `t`, only grows (one strip).
#[test]
fn a_flat_parabola_folds_at_its_vertex() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let parabola = Piece {
        curve: Curve::Parabola(Parabola::new(frame, Length::from_mm(0.5), Sense::Forward).unwrap()),
        span: span(-2.0, 2.0),
    };
    let reach = boxed(p(-5.0, -5.0, -1.0), p(5.0, 5.0, 1.0));
    let s = sweep(std::slice::from_ref(&parabola), UnitVec3::Y, &reach, RES).unwrap();
    assert_eq!(s.len(), 4, "a line, two strips, a line: {s:?}");
    holds_part(&s[1], &parabola.curve, -2.0, 0.0, Vec3::Y);
    holds_part(&s[2], &parabola.curve, 0.0, 2.0, Vec3::Y);
    let s = sweep(std::slice::from_ref(&parabola), UnitVec3::X, &reach, RES).unwrap();
    assert_eq!(s.len(), 3, "a line, one strip, a line: {s:?}");
    holds_part(&s[1], &parabola.curve, -2.0, 2.0, Vec3::X);
}

/// A polyline of degree one turns back only at its knots: `(0, 0, 0)`, `(10, 0, 1)`,
/// `(3, 0, 2)`, `(12, 0, 3)` swept along z is three strips, one per span; `(0, 0, 0)`,
/// `(5, 0, 1)`, `(10, 0, 0)` runs one way across, one strip over both spans.
#[test]
fn a_flat_polyline_turns_back_at_its_knots() {
    let reach = boxed(p(-5.0, -5.0, -5.0), p(15.0, 5.0, 5.0));
    let zig = spline(
        1,
        &[
            p(0.0, 0.0, 0.0),
            p(10.0, 0.0, 1.0),
            p(3.0, 0.0, 2.0),
            p(12.0, 0.0, 3.0),
        ],
    );
    let s = sweep(std::slice::from_ref(&zig), UnitVec3::Z, &reach, RES).unwrap();
    let k = 1.0 / 3.0;
    assert_eq!(s.len(), 5, "{s:?}");
    holds_part(&s[1], &zig.curve, 0.0, k, Vec3::Z);
    holds_part(&s[2], &zig.curve, k, 2.0 * k, Vec3::Z);
    holds_part(&s[3], &zig.curve, 2.0 * k, 1.0, Vec3::Z);
    let tent = spline(1, &[p(0.0, 0.0, 0.0), p(5.0, 0.0, 1.0), p(10.0, 0.0, 0.0)]);
    let s = sweep(std::slice::from_ref(&tent), UnitVec3::Z, &reach, RES).unwrap();
    assert_eq!(planes(&s).len(), 3, "{s:?}");
    assert_eq!(s.len(), 3, "{s:?}");
    assert_eq!(s[1].v, Some(span(0.0, 10.0)));
}

/// The NURBS plane route has the extrusion's flat bound: the cubic of
/// [`a_flat_spline_is_strips_between_its_folds`] in the plane `y = e z` is strips for
/// `e = 1e-17` (within 16 roundings) and its extrusion for `e = 1e-12`.
#[test]
fn the_nurbs_plane_route_is_the_flat_bound() {
    let reach = boxed(p(-40.0, -40.0, -40.0), p(80.0, 40.0, 80.0));
    let tilted = |e: f64| {
        let pts =
            [(-5.0, 10.0), (70.0, 25.0), (-30.0, 30.0), (45.0, 35.0)].map(|(x, z)| p(x, e * z, z));
        spline(3, &pts)
    };
    let s = sweep(
        std::slice::from_ref(&tilted(1e-17)),
        UnitVec3::Z,
        &reach,
        RES,
    )
    .unwrap();
    assert_eq!(planes(&s).len(), s.len(), "{s:?}");
    let s = sweep(
        std::slice::from_ref(&tilted(1e-12)),
        UnitVec3::Z,
        &reach,
        RES,
    )
    .unwrap();
    assert!(
        s.iter()
            .any(|w| matches!(w.surface, Surface::Procedural(_))),
        "{s:?}"
    );
}

/// A NURBS piece whose control points all lie on a line along the sweep has no sweep, the
/// pin's `extruded_rows` test: refused `AlongSweep` (main built its extrusion of no area).
#[test]
fn a_nurbs_along_the_sweep_is_refused() {
    let reach = boxed(p(-5.0, -5.0, -5.0), p(15.0, 5.0, 5.0));
    let up = spline(2, &[p(0.0, 0.0, 0.0), p(0.0, 0.0, 1.0), p(0.0, 0.0, 3.0)]);
    let chain = [
        line(p(5.0, 0.0, 0.0), p(0.0, 0.0, 0.0)),
        up,
        line(p(0.0, 0.0, 3.0), p(5.0, 0.0, 3.0)),
    ];
    assert_eq!(
        sweep(&chain, UnitVec3::Z, &reach, RES),
        Err(SweepError::Refused(SweepRefusal::AlongSweep(1)))
    );
}

/// PF2810 for a NURBS: the rational form of an arc of radius 10 run 1e-3 radians past a fold
/// sweeps as the arc does. Its last part runs `10 (1 - cos 1e-3)`, under the zone, inside the
/// band of the part before the fold: it is left out, two strips as the arc's (and its run-on
/// lines).
#[test]
fn a_flat_spline_a_hair_past_a_fold_drops_the_thin_end() {
    let a = arc(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        10.0,
        Sense::Forward,
        -PI / 2.0,
        PI + 1e-3,
    );
    let form = a.curve.nurbs_over(a.span).unwrap();
    let n = Piece {
        span: form.domain(),
        curve: Curve::Nurbs(Arc::new(form)),
    };
    let reach = boxed(p(-11.0, -11.0, -1.0), p(11.0, 11.0, 1.0));
    let by_arc = sweep(std::slice::from_ref(&a), UnitVec3::Y, &reach, RES).unwrap();
    let by_form = sweep(std::slice::from_ref(&n), UnitVec3::Y, &reach, RES).unwrap();
    // Two strips and the two run-on lines past the ends.
    assert_eq!(by_arc.len(), 4, "{by_arc:?}");
    assert_eq!(by_form.len(), 4, "{by_form:?}");
    for (x, y) in by_arc.iter().zip(&by_form) {
        let ((o1, n1, _), (o2, n2, _)) = (strip_axes(x), strip_axes(y));
        assert!(
            o1.distance(o2) < 1e-9 && (n1 - n2).length() < 1e-12,
            "{x:?} {y:?}"
        );
    }
}

// ---------------------------------------------------------------------------------------
// Strips between two heights ([`sweep_between`]).

fn between(
    pieces: &[Piece],
    dir: Vec3,
    below: f64,
    above: f64,
) -> Result<Vec<HeightStrip>, SweepError> {
    let heights = Heights {
        below: Length::from_mm(below),
        above: Length::from_mm(above),
    };
    let dir = UnitVec3::checked(dir).unwrap();
    let mut budget = Budget::unlimited();
    match sweep_between(pieces, dir, heights, RES, &mut budget, &Stop::new()) {
        Ok(strips) => Ok(strips),
        Err(HeightError::Sweep(e)) => Err(e),
        Err(e) => panic!("{e:?}"),
    }
}

#[test]
fn a_flat_strip_s_work_is_paid_and_stops() {
    let heights = Heights {
        below: Length::from_mm(5.0),
        above: Length::from_mm(2.0),
    };
    let run = |budget: &mut Budget, stop: &Stop| {
        sweep_between(&on_rod(), UnitVec3::X, heights, RES, budget, stop).map(|s| s.len())
    };
    let mut free = Budget::unlimited();
    assert_eq!(run(&mut free, &Stop::new()), Ok(4));
    let used = free.used();
    assert_eq!(run(&mut Budget::new(used), &Stop::new()), Ok(4));
    for limit in [0, 3, used - 1] {
        assert_eq!(
            run(&mut Budget::new(limit), &Stop::new()),
            Err(HeightError::Exhausted(Exhausted { limit }))
        );
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        run(&mut Budget::unlimited(), &stop),
        Err(HeightError::Stopped(Stopped))
    );
}

/// The closed curve on the rod of radius 12 about z: arcs at z = 6 and 18, lines along z at
/// y = -7.5 and 7.5.
fn on_rod() -> Vec<Piece> {
    let a = fmath::asin(7.5 / 12.0);
    let x = (144.0_f64 - 56.25).sqrt();
    vec![
        arc(
            p(0.0, 0.0, 6.0),
            Vec3::Z,
            Vec3::X,
            12.0,
            Sense::Forward,
            -a,
            a,
        ),
        line(p(x, 7.5, 6.0), p(x, 7.5, 18.0)),
        arc(
            p(0.0, 0.0, 18.0),
            -Vec3::Z,
            Vec3::X,
            12.0,
            Sense::Forward,
            -a,
            a,
        ),
        line(p(x, -7.5, 18.0), p(x, -7.5, 6.0)),
    ]
}

/// The outline of a flat strip in space, `n` points a side.
fn outline(s: &HeightStrip, n: u32) -> Vec<Point3> {
    let region = s.region.as_ref().unwrap();
    region
        .outer()
        .segments()
        .iter()
        .flat_map(|g| (0..n).map(|k| g.point_at(f64::from(k) / f64::from(n))))
        .map(|q| s.swept.surface.point(q))
        .collect()
}

#[test]
fn flat_strips_end_at_the_heights_of_their_own_curve() {
    let strips = between(&on_rod(), Vec3::X, 5.0, 2.0).unwrap();
    assert_eq!(strips.len(), 4);
    let x = (144.0_f64 - 56.25).sqrt();
    // Moved along the sweep, the curve covers its run across (15, or 12) times the height 7.
    for (s, want) in strips.iter().zip([105.0, 84.0, 105.0, 84.0]) {
        let area = s.region.as_ref().unwrap().area();
        assert!((area - want).abs() < 1e-11, "{area}, by hand {want}");
    }
    // The arcs' strips: every point of the outline is on the arc moved by -5 or by 2, or on a
    // line along x through an end of it.
    for (s, z) in [(&strips[0], 6.0), (&strips[2], 18.0)] {
        for q in outline(s, 16) {
            assert!((q.z - z).abs() < 1e-12, "{q:?}");
            let h = q.x - (144.0 - q.y * q.y).sqrt();
            let on = (h + 5.0).abs() < 1e-12
                || (h - 2.0).abs() < 1e-12
                || ((q.y.abs() - 7.5).abs() < 1e-12 && h > -5.0 && h < 2.0);
            assert!(on, "{q:?} is {h} from the arc");
        }
    }
    // The lines' strips are rectangles from x - 5 to x + 2.
    for (s, y) in [(&strips[1], 7.5), (&strips[3], -7.5)] {
        let c = outline(s, 1);
        assert_eq!(c.len(), 4);
        for q in &c {
            assert!((q.y - y).abs() < 1e-12, "{q:?}");
            assert!(
                (q.x - x + 5.0).abs() < 1e-12 || (q.x - x - 2.0).abs() < 1e-12,
                "{q:?}"
            );
            assert!(
                (q.z - 6.0).abs() < 1e-12 || (q.z - 18.0).abs() < 1e-12,
                "{q:?}"
            );
        }
    }
    // Neighbours end on one line: each corner of the chain, at both heights, is on both strips.
    for k in 0..4 {
        let at = on_rod()[k].end();
        for h in [-5.0, 2.0] {
            let want = at + Vec3::X * h;
            for s in [&strips[k], &strips[(k + 1) % 4]] {
                assert!(
                    outline(s, 1).iter().any(|q| q.distance(want) < 1e-12),
                    "corner {k} at {h}"
                );
            }
        }
    }
    // The box holds the region, and the fronts are the whole sweep's.
    let whole = sweep(
        &on_rod(),
        UnitVec3::X,
        &boxed(p(-50.0, -50.0, -50.0), p(50.0, 50.0, 50.0)),
        RES,
    )
    .unwrap();
    for (s, w) in strips.iter().zip(&whole) {
        assert_eq!(s.swept.surface, w.surface);
        let (u, v) = (s.swept.u.unwrap(), s.swept.v.unwrap());
        for g in s.region.as_ref().unwrap().outer().segments() {
            let q = g.start();
            assert!(q.x >= u.min() && q.x <= u.max() && q.y >= v.min() && q.y <= v.max());
        }
    }
}

#[test]
fn a_leaning_line_sweeps_a_parallelogram() {
    // A triangle on the roof z = x: two lines lean to the sweep down, one is level.
    let c = [p(0.0, 0.0, 0.0), p(4.0, 0.0, 4.0), p(4.0, 3.0, 4.0)];
    let chain: Vec<Piece> = (0..3).map(|i| line(c[i], c[(i + 1) % 3])).collect();
    let strips = between(&chain, -Vec3::Z, 1.0, 2.0).unwrap();
    for (i, s) in strips.iter().enumerate() {
        let got = outline(s, 1);
        assert_eq!(got.len(), 4);
        for at in [c[i], c[(i + 1) % 3]] {
            // Against the sweep is up here.
            for want in [at + Vec3::Z, at - Vec3::Z * 2.0] {
                assert!(
                    got.iter().any(|q| q.distance(want) < 1e-12),
                    "{want:?}: {got:?}"
                );
            }
        }
        // Seen along the sweep the lines are 4, 3 and 5 long.
        let area = s.region.as_ref().unwrap().area();
        assert!(
            (area - 3.0 * [4.0, 3.0, 5.0][i]).abs() < 1e-12,
            "{i}: {area}"
        );
    }
}

#[test]
fn cylinder_and_extrusion_strips_run_the_same_heights() {
    // A circle about the sweep, turned either way about it; a circle tilted to it; a closed
    // spline off every plane. A point of the curve moves by -1.5 and by 4 along the sweep.
    let ring = |z: Vec3| arc(p(1.0, 2.0, 3.0), z, Vec3::X, 5.0, Sense::Forward, 0.0, TAU);
    let tilted = arc(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.6, 0.8),
        Vec3::X,
        5.0,
        Sense::Forward,
        0.0,
        TAU,
    );
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [9.0, 0.0, 2.0],
        [9.0, 9.0, -1.0],
        [0.0, 9.0, 3.0],
        [0.0, 0.0, 0.0],
    ];
    let loop_ = Piece {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
        span: span(0.0, 1.0),
    };
    for piece in [ring(Vec3::Z), ring(-Vec3::Z), tilted, loop_] {
        for d in [Vec3::Z, -Vec3::Z] {
            let strips = between(std::slice::from_ref(&piece), d, 1.5, 4.0).unwrap();
            assert_eq!(strips.len(), 1);
            let s = &strips[0];
            assert!(s.region.is_none());
            let (u, v) = (s.swept.u.unwrap(), s.swept.v.unwrap());
            assert!((v.max() - v.min() - 5.5).abs() < 1e-12);
            for k in 0..=8 {
                let t = u.min() + (u.max() - u.min()) * f64::from(k) / 8.0;
                let ends = [v.min(), v.max()].map(|v| at(&s.swept.surface, t, v).0);
                // One end is 1.5 against the sweep from a point of the curve, the other 4 along it.
                let (low, high) = if (ends[1] - ends[0]).dot(d) > 0.0 {
                    (ends[0], ends[1])
                } else {
                    (ends[1], ends[0])
                };
                let [a, b] = [low + d * 1.5, high - d * 4.0];
                assert!(a.distance(b) < 1e-12, "{a:?} {b:?}");
                // An extrusion of a spline runs in the spline's own parameter.
                let on = if matches!(piece.curve, Curve::Nurbs(_)) {
                    piece.curve.point(t)
                } else {
                    let foot = piece.curve.invert(a, None).unwrap().foot().at;
                    piece.curve.point(foot)
                };
                assert!(a.distance(on) < 1e-9, "{a:?}, the curve is at {on:?}");
            }
        }
    }
}

#[test]
fn what_has_no_strip_between_heights_is_refused_by_name() {
    let refused = |r: Result<Vec<HeightStrip>, SweepError>| match r {
        Err(e) => e,
        Ok(s) => panic!("built {} strips", s.len()),
    };
    let rod = on_rod();
    assert_eq!(
        refused(between(&[], Vec3::X, 1.0, 1.0)),
        SweepRefusal::NoPieces.into()
    );
    assert_eq!(
        refused(between(&rod[..3], Vec3::X, 1.0, 1.0)),
        SweepRefusal::Open(2).into()
    );
    for (below, above) in [
        (-1.0, 3.0),
        (3.0, -1.0),
        (0.0, 0.0),
        (4e-6, 5.9e-6),
        (f64::NAN, 1.0),
        (1.0, f64::INFINITY),
    ] {
        assert_eq!(
            refused(between(&rod, Vec3::X, below, above)),
            SweepRefusal::Heights.into(),
            "{below} {above}"
        );
    }
    // Exactly the resolution is still a height, on one side alone too. A flat arc's strip is
    // then thinner than its height where the arc leans to the sweep.
    let ring = [arc(
        p(0.0, 0.0, 0.0),
        Vec3::Z,
        Vec3::X,
        5.0,
        Sense::Forward,
        0.0,
        TAU,
    )];
    assert!(between(&ring, Vec3::Z, 1e-5, 0.0).is_ok());
    assert_eq!(
        refused(between(&rod, Vec3::X, 1e-5, 0.0)),
        SweepRefusal::ThinStrip(0).into()
    );
    // The sweep in the plane of the whole curve: a triangle, and a circle.
    let c = [p(0.0, 0.0, 0.0), p(4.0, 0.0, 1.0), p(2.0, 0.0, 3.0)];
    let flat: Vec<Piece> = (0..3).map(|i| line(c[i], c[(i + 1) % 3])).collect();
    let disc = [arc(
        p(0.0, 0.0, 0.0),
        Vec3::Y,
        Vec3::X,
        5.0,
        Sense::Forward,
        0.0,
        TAU,
    )];
    for chain in [flat.as_slice(), &disc] {
        assert_eq!(
            refused(between(chain, Vec3::X, 1.0, 1.0)),
            SweepRefusal::OwnPlane.into()
        );
    }
    // A line of the curve along the sweep: the rod's lines, swept along the axis.
    assert_eq!(
        refused(between(&rod, Vec3::Z, 1.0, 1.0)),
        SweepRefusal::AlongSweep(1).into()
    );
}

/// An arc that runs past the rod's side turns back across the sweep there: a strip for each part,
/// ending on one line. One that ends exactly there is one strip; one that ends less than the
/// resolution behind it has no strip there.
#[test]
fn an_arc_that_turns_back_is_a_strip_each_way() {
    let closed_by = |a: f64| {
        let (y, x) = (12.0 * fmath::sin(a), 12.0 * fmath::cos(a));
        let arc = arc(
            p(0.0, 0.0, 6.0),
            Vec3::Z,
            Vec3::X,
            12.0,
            Sense::Forward,
            0.0,
            a,
        );
        vec![
            arc,
            line(p(x, y, 6.0), p(x, y, 18.0)),
            line(p(x, y, 18.0), p(12.0, 0.0, 6.0)),
        ]
    };
    let areas = |a: f64| -> Vec<f64> {
        let strips = between(&closed_by(a), Vec3::X, 1.0, 1.0).unwrap();
        let n = strips.len() - 2;
        strips[..n]
            .iter()
            .map(|s| s.region.as_ref().unwrap().area())
            .collect()
    };
    for (got, want) in [
        (areas(1.4), vec![24.0 * fmath::sin(1.4)]),
        (areas(FRAC_PI_2), vec![24.0]),
        (areas(2.0), vec![24.0, 24.0 * (1.0 - fmath::sin(2.0))]),
    ] {
        assert_eq!(got.len(), want.len());
        for (g, w) in got.iter().zip(&want) {
            assert!((g - w).abs() < 1e-11, "{got:?}, by hand {want:?}");
        }
    }
    // 12 (1 - cos 1e-3) = 6e-6 behind the turn.
    assert!(matches!(
        between(&closed_by(FRAC_PI_2 + 1e-3), Vec3::X, 1.0, 1.0),
        Err(SweepError::Refused(SweepRefusal::ThinStrip(0)))
    ));
}

#[test]
fn flat_splines_are_strips_with_their_own_sides() {
    // The arc of the rod's curve as a rational quadratic, and a cubic S across the sweep.
    let a = fmath::asin(7.5 / 12.0);
    let x = (144.0_f64 - 56.25).sqrt();
    let quarter = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = vec![
        [x, -7.5, 6.0],
        [12.0 / fmath::cos(a), 0.0, 6.0],
        [x, 7.5, 6.0],
    ];
    let conic = NurbsCurve::new(quarter, net, Some(vec![1.0, fmath::cos(a), 1.0])).unwrap();
    let mut chain = on_rod();
    chain[0] = Piece {
        curve: Curve::Nurbs(Arc::new(conic)),
        span: span(0.0, 1.0),
    };
    let strips = between(&chain, Vec3::X, 5.0, 2.0).unwrap();
    assert!((strips[0].region.as_ref().unwrap().area() - 105.0).abs() < 1e-11);
    for q in outline(&strips[0], 16) {
        let h = q.x - (144.0 - q.y * q.y).sqrt();
        assert!((-5.0 - 1e-12..=2.0 + 1e-12).contains(&h), "{q:?}: {h}");
    }
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let net = vec![
        [0.0, 0.0, 0.0],
        [6.0, 3.0, 0.0],
        [-6.0, 6.0, 0.0],
        [0.0, 9.0, 0.0],
    ];
    let s_shape = Piece {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap())),
        span: span(0.0, 1.0),
    };
    let up = p(0.0, 4.0, 7.0);
    let chain = [
        s_shape,
        line(p(0.0, 9.0, 0.0), up),
        line(up, p(0.0, 0.0, 0.0)),
    ];
    let strips = between(&chain, Vec3::X, 1.0, 3.0).unwrap();
    assert!((strips[0].region.as_ref().unwrap().area() - 36.0).abs() < 1e-11);
}

/// A join holds where the ends are no further apart than the resolution, wherever the curve lies,
/// and every join is asked, not only the last piece's end against the first one's start.
#[test]
fn a_gap_wider_than_the_resolution_is_open_at_every_join() {
    // A square of side 10 whose corner `k` is drawn twice, `gap` apart.
    let square = |x: f64, k: usize, gap: f64| -> Vec<Piece> {
        let c = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        (0..4)
            .map(|i| {
                let (a, b) = (c[i], c[(i + 1) % 4]);
                let late = if (i + 1) % 4 == k { gap } else { 0.0 };
                line(p(x + a[0], a[1], 0.0), p(x + b[0], b[1] + late, 0.0))
            })
            .collect()
    };
    for x in [0.0, 1e6] {
        for k in 0..4 {
            for (gap, open) in [(0.0, false), (9e-6, false), (1.1e-5, true), (2e-4, true)] {
                let got = between(&square(x, k, gap), Vec3::Z, 1.0, 2.0).map(|s| s.len());
                let want = if open {
                    Err(SweepRefusal::Open((k + 3) % 4).into())
                } else {
                    Ok(4)
                };
                assert_eq!(got, want, "at {x}, corner {k}, gap {gap}");
            }
        }
    }
    // The rod's curve without its second piece still ends where it starts.
    let mut rod = on_rod();
    rod.remove(1);
    assert_eq!(
        between(&rod, Vec3::X, 1.0, 1.0).map(|s| s.len()),
        Err(SweepRefusal::Open(0).into())
    );
}

/// The strips of `pieces` between 1 below and 2 above, on `limit` units: how many, and the work.
fn paid(pieces: &[Piece], dir: Vec3, limit: u64) -> (Result<usize, HeightError>, u64) {
    let heights = Heights {
        below: Length::from_mm(1.0),
        above: Length::from_mm(2.0),
    };
    let dir = UnitVec3::checked(dir).unwrap();
    let mut budget = Budget::new(limit);
    let got = sweep_between(pieces, dir, heights, RES, &mut budget, &Stop::new());
    (got.map(|s| s.len()), budget.used())
}

/// A circle over many turns is many strips: each is paid before it is made, and a start angle too
/// large to count turns from is refused, not run through without end.
#[test]
fn every_turn_of_a_circle_is_paid() {
    let round = |z: Vec3, from: f64, to: f64| {
        arc(Point3::ORIGIN, z, Vec3::X, 5.0, Sense::Forward, from, to)
    };
    let tilted = Vec3::new(0.6, 0.0, 0.8);
    // Swept in its own plane the circle turns back twice a turn; two lines off the plane go with it.
    let flat = |from: f64, to: f64| {
        let (s, out) = (p(5.0, 0.0, 0.0), p(5.0, 0.0, 4.0));
        vec![round(Vec3::Z, from, to), line(s, out), line(out, s)]
    };
    let steep = |from: f64, to: f64| vec![round(Vec3::Z, from, to)];
    let free = u64::MAX;
    let one = [
        paid(&steep(0.0, TAU), tilted, free),
        paid(&flat(0.0, TAU), Vec3::Y, free),
    ];
    assert_eq!(one[0].0, Ok(1));
    assert_eq!(one[1].0, Ok(4));
    for n in [8_u32, 128, 512] {
        let to = TAU * f64::from(n);
        let n = u64::from(n);
        let (got, used) = paid(&steep(0.0, to), tilted, free);
        assert_eq!(got, Ok(n as usize));
        assert!(used >= one[0].1 + n - 1, "{n} turns for {used}");
        let (got, used) = paid(&flat(0.0, to), Vec3::Y, free);
        assert_eq!(got, Ok(2 * n as usize + 2));
        assert!(used >= one[1].1 + 2 * (n - 1), "{n} turns for {used}");
    }
    // A budget that one turn fits ends the many at the first unit past it.
    let many = TAU * 16_777_216.0;
    for (pieces, dir, limit) in [
        (steep(0.0, many), tilted, one[0].1),
        (flat(0.0, many), Vec3::Y, one[1].1),
    ] {
        let (got, used) = paid(&pieces, dir, limit);
        assert_eq!(got, Err(HeightError::Exhausted(Exhausted { limit })));
        assert_eq!(used, limit + 1);
    }
    // 1.2 billion half turns, each count under a billion: refused before any is listed, by the sweep
    // that takes no budget too.
    let wide = [round(Vec3::Z, -6e8 * PI, 6e8 * PI)];
    let reach = boxed(p(-9.0, -9.0, -9.0), p(9.0, 9.0, 9.0));
    assert_eq!(
        sweep(&wide, UnitVec3::Y, &reach, RES),
        Err(SweepRefusal::NotFinite(0).into())
    );
    // From 2^53 quarter or half turns on, one more is the same number.
    let far = 9_007_199_254_740_992.0 * PI;
    for (z, dir) in [(Vec3::Z, tilted), (Vec3::Z, Vec3::Y)] {
        let chain = [round(z, far, far + 64.0)];
        let chain = if dir == Vec3::Y {
            let at = chain[0].start();
            let out = at + Vec3::Z * 4.0;
            let end = chain[0].end();
            vec![chain[0].clone(), line(end, out), line(out, at)]
        } else {
            let (a, b) = (chain[0].start(), chain[0].end());
            vec![chain[0].clone(), line(b, a)]
        };
        assert_eq!(
            paid(&chain, dir, free).0,
            Err(HeightError::Sweep(SweepRefusal::NotFinite(0).into()))
        );
    }
}

/// A flat spline's parts between two turns are each cut out of the spans they lie on alone: what is
/// paid grows as the spline does, not as its size times its parts.
#[test]
fn a_spline_s_cuts_are_paid_by_its_size() {
    let wave = |n: usize| {
        let points: Vec<[f64; 3]> = (0..n)
            .map(|i| [i as f64, if i % 2 == 0 { 0.0 } else { 3.0 }, 0.0])
            .collect();
        let (first, last) = (Point3::from(points[0]), Point3::from(points[n - 1]));
        let mut knots = vec![0.0; 4];
        knots.extend((1..n - 3).map(|k| k as f64));
        knots.extend([(n - 3) as f64; 4]);
        let knots = KnotVector::new(3, knots).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let out = p(0.0, 0.0, 9.0);
        vec![
            Piece {
                curve,
                span: span(0.0, (n - 3) as f64),
            },
            line(last, out),
            line(out, first),
        ]
    };
    for n in [40, 80] {
        let (got, used) = paid(&wave(n), Vec3::X, u64::MAX);
        let parts = got.unwrap() - 2;
        assert!(parts > n / 2, "{parts} parts of {n} points");
        // Each part's own net at the least; twice the spline, about twice the work.
        assert!(used >= (16 * parts) as u64, "{used} for {parts} parts");
        let (_, twice) = paid(&wave(2 * n), Vec3::X, u64::MAX);
        assert!(2 * twice < 5 * used, "{twice} against {used}");
        assert!(matches!(
            paid(&wave(n), Vec3::X, used / 2).0,
            Err(HeightError::Exhausted(_))
        ));
    }
}

/// A chain is in one plane with the sweep where all of it is within the resolution of one, wherever
/// it is cut: a circle leaning so that it is 1.2 resolutions off either way is not, one 0.9 off is.
#[test]
fn a_leaning_circle_is_in_the_sweep_s_plane_by_its_real_thickness() {
    for (off, own) in [(9e-6, true), (1.2e-5, false), (1.01e-5, false)] {
        let t = off / 5.0;
        let leaning = |from: f64, to: f64| {
            arc(
                Point3::ORIGIN,
                Vec3::new(t, 0.0, 1.0),
                Vec3::new(1.0, 1.0, -t),
                5.0,
                Sense::Forward,
                from,
                to,
            )
        };
        for start in [0.0, 0.6131, FRAC_PI_4, 1.226, FRAC_PI_2, 1.9, 3.0] {
            for cuts in [
                vec![start, start + TAU],
                vec![start, start + PI, start + TAU],
                vec![start, start + 0.7, start + 2.9, start + TAU],
            ] {
                let chain: Vec<Piece> = cuts.windows(2).map(|w| leaning(w[0], w[1])).collect();
                let got = between(&chain, Vec3::X, 1.0, 1.0).map(|s| s.len());
                if own {
                    assert_eq!(got, Err(SweepRefusal::OwnPlane.into()), "{off} {cuts:?}");
                } else {
                    assert!(got.is_ok(), "{off} {cuts:?}: {got:?}");
                }
            }
        }
    }
}

/// Only the part of a spline that the piece runs over counts for the chain's plane.
#[test]
fn the_rest_of_a_spline_does_not_count_for_its_plane() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let net = vec![
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 5.0],
        [4.0, 0.0, 0.0],
        [6.0, 7.0, 0.0],
        [8.0, 9.0, 0.0],
    ];
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap()));
    let over = |hi: f64| {
        let first = Piece {
            curve: curve.clone(),
            span: span(0.0, hi),
        };
        let (a, b) = (first.end(), first.start());
        vec![first, line(a, b)]
    };
    assert_eq!(
        between(&over(1.0), Vec3::X, 1.0, 1.0).map(|s| s.len()),
        Err(SweepRefusal::OwnPlane.into())
    );
    assert_eq!(
        between(&over(2.0), Vec3::X, 1.0, 1.0).map(|s| s.len()),
        Ok(2)
    );
}

/// Straight lines from point to point as one spline, over the knots `knots` between its ends.
fn drawn_as_one(points: Vec<[f64; 3]>, inner: &[f64], last: f64) -> Piece {
    let mut knots = vec![0.0; 2];
    knots.extend(inner);
    knots.extend([last; 2]);
    let knots = KnotVector::new(1, knots).unwrap();
    Piece {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
        span: span(0.0, last),
    }
}

/// How fast a spline runs over each of its spans does not change whether it is in a plane with the
/// sweep: neither where a far corner is passed quickly, nor where even steps all meet one point.
#[test]
fn a_spline_s_plane_does_not_depend_on_its_speed() {
    for (y, own) in [(4e-6, true), (8e-6, true), (1.7e-5, true), (3e-5, false)] {
        for k in [0.5, 0.98, 0.999_99] {
            let points = [[0.0, 0.0], [1.0, y], [1.01, y], [1000.0, 0.0], [0.0, 0.0]];
            let points = points.map(|[x, y]| [x, y, 0.0]).to_vec();
            let thin = drawn_as_one(points, &[0.3, k, 0.5 * (k + 1.0)], 1.0);
            let want = if own {
                Err(SweepRefusal::OwnPlane.into())
            } else {
                Ok(1)
            };
            let got = between(&[thin], Vec3::Z, 1.0, 2.0).map(|s| s.len());
            assert_eq!(got, want, "{y} off, knot {k}");
        }
    }
    // Sixteen times out from the z axis to a corner of a regular polygon and back, climbing.
    let mut points = Vec::new();
    for i in 0..16 {
        let (sin, cos) = fmath::sin_cos(TAU * f64::from(i) / 16.0);
        let z = 10.0 * f64::from(i);
        points.extend([[0.0, 0.0, z], [cos, sin, z + 5.0]]);
    }
    points.push([0.0; 3]);
    for early in [0.0, 0.1] {
        let inner: Vec<f64> = (1..32).map(|k| f64::from(k) - early).collect();
        let star = drawn_as_one(points.clone(), &inner, 32.0);
        let got = between(&[star], Vec3::Z, 1.0, 2.0).map(|s| s.len());
        assert_eq!(got, Ok(1), "knots {early} early");
    }
    // A line along the sweep and back is in a plane with it, at any speed.
    for k in [0.5, 0.9] {
        let up = drawn_as_one(vec![[0.0; 3], [0.0, 0.0, 5.0], [0.0; 3]], &[k], 1.0);
        assert_eq!(
            between(&[up], Vec3::Z, 1.0, 2.0).map(|s| s.len()),
            Err(SweepRefusal::OwnPlane.into())
        );
    }
}

/// A bow in the middle of a thin path counts however few numbers lie between its two knots, and so
/// does the thickness of a bow whose control points stand further out than it does.
#[test]
fn a_bow_between_two_neighbouring_numbers_counts() {
    let bowed = |b: f64, x: [f64; 3]| {
        let knots = vec![0.0, 0.0, 0.0, 0.5, 0.5, b, b, 1.0, 1.0, 1.0];
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.5 * x[0], 0.0, 0.5],
            [x[0], 0.0, 1.0],
            [x[1], 2.0, 1.5],
            [x[2], 0.0, 2.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0],
        ];
        let knots = KnotVector::new(2, knots).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap()));
        let whole = Piece {
            curve,
            span: span(0.0, 1.0),
        };
        between(&[whole], Vec3::Z, 1.0, 2.0).map(|s| s.len())
    };
    let wound = |b: f64, c: f64| {
        let mut knots = vec![0.0; 4];
        knots.extend([0.5; 3]);
        knots.extend([b; 3]);
        knots.extend([1.0; 4]);
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.3],
            [0.0, 0.0, 0.6],
            [0.0, 0.0, 1.0],
            [c, 1.0, 1.5],
            [-c, 2.0, 2.0],
            [0.0, 3.0, 2.5],
            [0.0, 2.0, 2.0],
            [0.0, 1.0, 1.0],
            [0.0, 0.0, 0.0],
        ];
        let knots = KnotVector::new(3, knots).unwrap();
        let whole = Piece {
            curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap())),
            span: span(0.0, 1.0),
        };
        between(&[whole], Vec3::Z, 1.0, 2.0).map(|s| s.len())
    };
    for b in [0.75, 0.5_f64.next_up(), 0.500_000_000_000_001] {
        // 8e-6 thick in all.
        let own = Err(SweepRefusal::OwnPlane.into());
        assert_eq!(bowed(b, [4e-6, 6e-6, 8e-6]), own, "knot {b:e}");
        // An S whose control points are held by no planes nearer than 3.9e-5, 1.5e-5 thick itself.
        assert_eq!(wound(b, 2.6e-5), own, "knot {b:e}");
        assert_eq!(wound(b, 6e-5), Ok(1), "knot {b:e}");
        // The curve itself 3e-5.
        assert_eq!(bowed(b, [0.0, 6e-5, 3e-5]), Ok(1), "knot {b:e}");
    }
    // Knots too near 0 to tell a point between them from its ends are refused by name.
    let knots = vec![0.0, 0.0, 0.0, 1e-300, 1e-300, 1.0, 1.0, 1.0];
    let knots = KnotVector::new(2, knots).unwrap();
    let net = vec![
        [0.0; 3],
        [0.0, 2.0, 1.0],
        [0.0, 0.0, 2.0],
        [0.0, 0.0, 1.0],
        [0.0; 3],
    ];
    let short = Piece {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap())),
        span: span(0.0, 1.0),
    };
    assert_eq!(
        between(&[short], Vec3::Z, 1.0, 2.0).map(|s| s.len()),
        Err(SweepRefusal::NotFinite(0).into())
    );
}

/// A flat spline in the plane `y = 0` of `degree` over `[0, 2 a]` with its inner knots at `a` and
/// `b`, `times` each, as a piece over `[0, last]`; `at` its control points' `x` and `z`.
fn turning(degree: usize, times: usize, [a, b]: [f64; 2], last: f64, at: &[[f64; 2]]) -> Piece {
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![a; times]);
    knots.extend(vec![b; times]);
    knots.extend(vec![2.0 * a; degree + 1]);
    let knots = KnotVector::new(degree, knots).unwrap();
    let net = at.iter().map(|[x, z]| [*x, 0.0, *z]).collect();
    Piece {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap())),
        span: span(0.0, last),
    }
}

/// A quadratic arch over `x` from 0 to 8 with one knot in the middle, its highest point about
/// `off / 2` of a span beside the knot, closed off its plane.
fn turning_beside(off: f64) -> Vec<Piece> {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let net = vec![
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 4.0],
        [6.0, 0.0, 4.0 + 4.0 * off],
        [8.0, 0.0, 0.0],
    ];
    closed_off_plane(Piece {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap())),
        span: span(0.0, 2.0),
    })
}

/// `piece` closed by two lines through a point off its plane.
fn closed_off_plane(piece: Piece) -> Vec<Piece> {
    let off = p(4.0, 5.0, 0.0);
    let (end, start) = (piece.end(), piece.start());
    vec![piece, line(end, off), line(off, start)]
}

/// How far a polynomial of these Bernstein coefficients runs back against the way from its first
/// to its last, all its ways back added up: never less than that, and as near as 40 halvings
/// bring it. Exact: a curve runs back no more than its control points do, and a piece whose
/// control points run one way does not run back.
fn runs_back(c: &[Rational], up: bool, halvings: u32) -> Rational {
    let steps: Vec<Rational> = c.windows(2).map(|w| w[1].try_sub(&w[0]).unwrap()).collect();
    let against = |d: &&Rational| d.signum() == if up { -1 } else { 1 };
    let back = steps
        .iter()
        .filter(against)
        .fold(Rational::zero(), |sum, d| sum.try_add(&d.abs()).unwrap());
    // One way throughout, on or back: the sum is what the piece itself runs back.
    let mixed = steps.iter().any(|d| !against(&d) && !d.is_zero());
    if back.is_zero() || !mixed || halvings == 0 {
        return back;
    }
    let half = Rational::from_f64(0.5).unwrap();
    let (mut row, mut left, mut right) = (c.to_vec(), vec![], vec![]);
    while let (Some(first), Some(last)) = (row.first(), row.last()) {
        left.push(first.clone());
        right.push(last.clone());
        row = row
            .windows(2)
            .map(|w| w[0].try_add(&w[1]).unwrap().try_mul(&half).unwrap())
            .collect();
    }
    right.reverse();
    let ends = [left, right].map(|side| runs_back(&side, up, halvings - 1));
    ends[0].try_add(&ends[1]).unwrap()
}

/// How much further the loop `sides` runs across the sweep (`y`) than once there and once back, in
/// exact arithmetic. Its two curved sides are one curve moved along the sweep, so where this is
/// nothing no line along the sweep meets a side twice, and the loop does not cross itself; a
/// crossing is no deeper than this.
fn runs_over(sides: &[Segment]) -> f64 {
    let exact = |y: f64| Rational::from_f64(y).unwrap();
    let mut run = Rational::zero();
    let mut reach: Option<[f64; 2]> = None;
    for s in sides {
        let c: Vec<f64> = match s {
            Segment::Line { .. } => vec![s.start().y, s.end().y],
            Segment::Cubic { start, c1, c2, end } => vec![start.y, c1.y, c2.y, end.y],
            other => panic!("{other:?}"),
        };
        let (y0, y1) = (s.start().y, s.end().y);
        let [lo, hi] = reach.unwrap_or([y0, y0]);
        reach = Some([lo.min(y0).min(y1), hi.max(y0).max(y1)]);
        let c: Vec<Rational> = c.into_iter().map(exact).collect();
        let back = runs_back(&c, y1 >= y0, 40);
        let once = exact(y1).try_sub(&exact(y0)).unwrap().abs();
        for part in [&once, &back, &back] {
            run = run.try_add(part).unwrap();
        }
    }
    let [lo, hi] = reach.unwrap();
    let once = exact(hi).try_sub(&exact(lo)).unwrap();
    let twice = once.try_add(&once).unwrap();
    run.try_sub(&twice).unwrap().to_f64_approx()
}

/// A flat spline is cut at its turn however few numbers lie between the two knots about it: the
/// strips are those of the same curve with its knots far apart, for [`sweep`] too.
#[test]
fn a_flat_spline_s_turn_between_two_neighbouring_numbers_is_cut_there() {
    // A strip cut a nine-hundredth past its turn, its end 1.5e-5 behind it.
    let late = Segment::cubic(
        Point2::new(2.259_259_259_259_259_5, 0.701_916_049_382_715_9),
        Point2::new(1.370_370_370_370_370_2, 0.231_782_716_049_382_55),
        Point2::new(0.283_950_617_283_950_3, -0.002_189_300_411_522_765_4),
        Point2::new(-1.0, 0.0),
    );
    let back = Segment::line(late.end(), late.start());
    assert!(runs_over(&[late, back]) > 2.0 * 1.5e-5);
    let reach = Extent3d::from_corners(p(-10.0, -10.0, -10.0), p(10.0, 10.0, 10.0)).unwrap();
    // On the span between the two knots z = 1 + 4 t - (5 - h) t^2.
    for h in [1.0, 1.4133] {
        let at = [
            [0.0, 0.0],
            [0.0, 0.5],
            [0.0, 1.0],
            [6.0, 3.0],
            [9.0, h],
            [9.0, 0.5],
            [9.0, 0.0],
        ];
        let highest = 1.0 + 4.0 / (5.0 - h);
        let wide = closed_off_plane(turning(2, 2, [0.5, 0.75], 1.0, &at));
        let strips = between(&wide, Vec3::X, 1.0, 2.0).unwrap();
        let swept = sweep(&wide, UnitVec3::X, &reach, RES).unwrap();
        assert_eq!((strips.len(), swept.len()), (4, 4));
        assert!((swept[0].v.unwrap().length() - highest).abs() < 1e-14);
        for b in [0.5_f64.next_up(), 0.500_000_000_000_001] {
            let near = closed_off_plane(turning(2, 2, [0.5, b], 1.0, &at));
            let got = between(&near, Vec3::X, 1.0, 2.0).unwrap();
            assert_eq!(got, strips, "h {h}, knot {b}");
            let got = sweep(&near, UnitVec3::X, &reach, RES).unwrap();
            assert_eq!(got, swept, "h {h}, knot {b}");
        }
        for s in &strips {
            let sides = s.region.as_ref().unwrap().outer().segments();
            let over = runs_over(sides);
            assert!(over < 1e-14, "h {h}: {over:e}");
        }
    }
}

/// One parabola written with the weights 1, K and K^2 turns at the part `1 / (2 K + 1)` of its span,
/// as near its start as K is large, but always 1/3 across from it and 2/3 along: the turn is cut.
/// So too where the curve is run the other way, and at the end of a spline of many spans.
#[test]
fn a_turn_near_a_knot_by_its_parameter_only_is_cut() {
    let reach = Extent3d::from_corners(p(-10.0, -10.0, -10.0), p(10.0, 10.0, 10.0)).unwrap();
    let arch = [[0.0, 0.0], [1.0, -1.0], [2.0, 1.0]];
    let check = |chain: &[Piece], first: [f64; 2], back: bool, case: &str| {
        // Each strip's run across, and along between its two ends' heights 3 apart.
        let mut want = [first, [4.0 / 3.0, 3.0 + 4.0 / 3.0]];
        if back {
            want.reverse();
        }
        let swept = sweep(chain, UnitVec3::X, &reach, RES).unwrap();
        let strips = between(chain, Vec3::X, 1.0, 2.0).unwrap();
        assert_eq!((swept.len(), strips.len()), (4, 4), "{case}");
        for (k, [across, along]) in want.into_iter().enumerate() {
            let near = |x: Option<Extent1d>, y: f64| (x.unwrap().length() - y).abs() < 1e-9;
            assert!(near(swept[k].v, across), "{case}: {:?}", swept[k]);
            let s = &strips[k];
            assert!(near(s.swept.v, across), "{case}: {:?}", s.swept);
            assert!(near(s.swept.u, along), "{case}: {:?}", s.swept);
            let area = s.region.as_ref().unwrap().area();
            assert!((area - 3.0 * across).abs() < 1e-8, "{case}: area {area}");
        }
    };
    let ks = [1.0, 1e6, 1e8, 5e8, 6e8, 1e9, 2e9, 1e10];
    for k in ks {
        for back in [false, true] {
            let mut net = arch.map(|[x, z]| [x, 0.0, z]).to_vec();
            let mut weights = vec![1.0, k, k * k];
            if back {
                net.reverse();
                weights.reverse();
            }
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let curve = NurbsCurve::new(knots, net, Some(weights)).unwrap();
            let chain = closed_off_plane(Piece {
                curve: Curve::Nurbs(Arc::new(curve)),
                span: span(0.0, 1.0),
            });
            let case = format!("K {k:e}, back {back}");
            check(&chain, [1.0 / 3.0, 3.0 + 2.0 / 3.0], back, &case);
        }
    }
    // A straight run of 2000 spans up to the same arch, 4 across and 4 along.
    let many = 2000;
    for k in ks {
        let mut net: Vec<[f64; 3]> = (0..2 * many)
            .map(|j| f64::from(2 * many - j) * 2.0 / f64::from(many))
            .map(|d| [-d, 0.0, d])
            .collect();
        net.extend(arch.map(|[x, z]| [x, 0.0, z]));
        let mut weights = vec![1.0; 2 * many as usize + 1];
        weights.extend([k, k * k]);
        let mut knots = vec![0.0];
        knots.extend((0..=many + 1).flat_map(|j| [f64::from(j); 2]));
        knots.push(f64::from(many + 1));
        let knots = KnotVector::new(2, knots).unwrap();
        let curve = NurbsCurve::new(knots, net, Some(weights)).unwrap();
        let chain = closed_off_plane(Piece {
            curve: Curve::Nurbs(Arc::new(curve)),
            span: span(0.0, f64::from(many + 1)),
        });
        let first = [4.0 + 1.0 / 3.0, 3.0 + 4.0 + 2.0 / 3.0];
        check(&chain, first, false, &format!("K {k:e} after {many} spans"));
    }
}

/// The arch of [`a_turn_near_a_knot_by_its_parameter_only_is_cut`], 1/3 and 4/3 across, by the weights
/// `f (1, K, K^2)`, closed off its plane.
fn arch(k: f64, f: f64, back: bool) -> Vec<Piece> {
    let mut net = vec![[0.0, 0.0, 0.0], [1.0, 0.0, -1.0], [2.0, 0.0, 1.0]];
    let mut weights = vec![f, f * k, f * (k * k)];
    if back {
        net.reverse();
        weights.reverse();
    }
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = NurbsCurve::new(knots, net, Some(weights)).unwrap();
    closed_off_plane(Piece {
        curve: Curve::Nurbs(Arc::new(curve)),
        span: span(0.0, 1.0),
    })
}

/// One factor of all the weights of a curve changes no point of it, nor its strips: not where the
/// products of two weights are too small for a float, nor where they are too large.
#[test]
fn a_factor_of_all_weights_changes_no_strip() {
    let reach = Extent3d::from_corners(p(-10.0, -10.0, -10.0), p(10.0, 10.0, 10.0)).unwrap();
    let two_to = |e: i64| scx_num::rational::scale_by_pow2(1.0, e);
    for k in [1.0, 2.0, 6e8] {
        for back in [false, true] {
            let both = |f: f64| {
                let chain = arch(k, f, back);
                let swept = sweep(&chain, UnitVec3::X, &reach, RES).unwrap();
                (swept, between(&chain, Vec3::X, 1.0, 2.0).unwrap())
            };
            let want = both(1.0);
            // The powers of two next to the others, which scale without rounding: bit for bit.
            for f in [
                two_to(-950),
                two_to(-559),
                two_to(-532),
                two_to(524),
                two_to(900),
            ] {
                assert!(both(f) == want, "K {k:e}, back {back}, factor {f:e}");
            }
            for f in [1.0, 1e-280, 1e-168, 1e-160, 1e-155, 1e150, 1e158, 1e280] {
                let (swept, strips) = both(f);
                let case = format!("K {k:e}, back {back}, factor {f:e}");
                assert_eq!((swept.len(), strips.len()), (4, 4), "{case}");
                let mut across = [1.0 / 3.0, 4.0 / 3.0];
                if back {
                    across.reverse();
                }
                for (j, across) in across.into_iter().enumerate() {
                    let near = |x: Option<Extent1d>| (x.unwrap().length() - across).abs() < 1e-9;
                    assert!(near(swept[j].v), "{case}: {:?}", swept[j]);
                    assert!(near(strips[j].swept.v), "{case}: {:?}", strips[j].swept);
                    let area = strips[j].region.as_ref().unwrap().area();
                    assert!((area - 3.0 * across).abs() < 1e-8, "{case}: area {area}");
                }
            }
        }
    }
}

/// So too where only the weights of one span are that small, between spans that lead down to it.
#[test]
fn a_factor_of_one_span_s_weights_changes_no_strip() {
    let reach = Extent3d::from_corners(p(-10.0, -10.0, -10.0), p(10.0, 10.0, 10.0)).unwrap();
    // A straight run to the arch, the arch, and a straight run on from it.
    let net = [
        [-2.0, 2.0],
        [-1.0, 1.0],
        [0.0, 0.0],
        [1.0, -1.0],
        [2.0, 1.0],
        [2.5, 2.0],
        [3.0, 3.0],
    ];
    let both = |f: f64, back: bool| {
        let mut net = net.map(|[x, z]| [x, 0.0, z]).to_vec();
        let mut weights = vec![1.0, f.sqrt(), f, 2.0 * f, 4.0 * f, (4.0 * f).sqrt(), 1.0];
        if back {
            net.reverse();
            weights.reverse();
        }
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
        let curve = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), net, Some(weights));
        let chain = closed_off_plane(Piece {
            curve: Curve::Nurbs(Arc::new(curve.unwrap())),
            span: span(0.0, 3.0),
        });
        let swept = sweep(&chain, UnitVec3::X, &reach, RES).unwrap();
        (swept, between(&chain, Vec3::X, 1.0, 2.0).unwrap())
    };
    for f in [1.0, 1e-80, 1e-155, 1e-160, 1e-162, 1e-168, 1e-250] {
        for back in [false, true] {
            let (swept, strips) = both(f, back);
            let case = format!("factor {f:e}, back {back}");
            assert_eq!((swept.len(), strips.len()), (4, 4), "{case}");
            let mut across = [2.0 + 1.0 / 3.0, 2.0 + 4.0 / 3.0];
            if back {
                across.reverse();
            }
            for (j, across) in across.into_iter().enumerate() {
                let near = |x: Option<Extent1d>| (x.unwrap().length() - across).abs() < 1e-9;
                assert!(near(swept[j].v), "{case}: {:?}", swept[j]);
                assert!(near(strips[j].swept.v), "{case}: {:?}", strips[j].swept);
                let area = strips[j].region.as_ref().unwrap().area();
                assert!((area - 3.0 * across).abs() < 1e-8, "{case}: area {area}");
            }
        }
    }
}

/// Another parabola by the weights 1, K and K^2, that starts away from 0 across the sweep and turns 9/14
/// from there, however large or small K is.
#[test]
fn a_turn_by_weights_of_any_power_is_cut_where_it_is() {
    let reach = Extent3d::from_corners(p(-20.0, -20.0, -20.0), p(20.0, 20.0, 20.0)).unwrap();
    for k in [1.0, 1e8, 1e14, 1e17, 1e20, 1e30, 1e50, 1e100, 1e150] {
        for (k, back) in [(k, false), (k, true), (1.0 / k, false), (1.0 / k, true)] {
            let mut net = vec![[1.0, 0.0, -7.0], [-7.0, 0.0, -10.0], [1.0, 0.0, 1.0]];
            let mut weights = vec![1.0, k, k * k];
            if back {
                net.reverse();
                weights.reverse();
            }
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let curve = NurbsCurve::new(knots, net, Some(weights)).unwrap();
            let chain = closed_off_plane(Piece {
                curve: Curve::Nurbs(Arc::new(curve)),
                span: span(0.0, 1.0),
            });
            let mut across = [9.0 / 14.0, 8.0 + 9.0 / 14.0];
            if back {
                across.reverse();
            }
            let swept = sweep(&chain, UnitVec3::X, &reach, RES).unwrap();
            let strips = between(&chain, Vec3::X, 1.0, 2.0).unwrap();
            let case = format!("K {k:e}, back {back}");
            assert_eq!((swept.len(), strips.len()), (4, 4), "{case}");
            for (j, across) in across.into_iter().enumerate() {
                let near = |x: Option<Extent1d>| (x.unwrap().length() - across).abs() < 1e-9;
                assert!(near(swept[j].v), "{case}: {:?}", swept[j]);
                assert!(near(strips[j].swept.v), "{case}: {:?}", strips[j].swept);
            }
        }
    }
}

/// Weights so far apart that no one scale holds what their products say are refused by name, by both
/// calls, whatever factor they have.
#[test]
fn weights_too_far_apart_for_a_turn_are_refused() {
    let reach = Extent3d::from_corners(p(-10.0, -10.0, -10.0), p(10.0, 10.0, 10.0)).unwrap();
    // The product of the first two is lost; the middle one is no normal number beside the others.
    for (weights, factors) in [
        ([1e-290, 1e-290, 1.0], [1.0, 1e-10, 1e200]),
        ([1.0, 1e-310, 1.0], [1.0, 1e10, 1e200]),
    ] {
        for f in factors {
            let net = vec![[0.0, 0.0, 0.0], [1.0, 0.0, -1.0], [2.0, 0.0, 1.0]];
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let curve = NurbsCurve::new(knots, net, Some(weights.map(|w| w * f).to_vec())).unwrap();
            let chain = closed_off_plane(Piece {
                curve: Curve::Nurbs(Arc::new(curve)),
                span: span(0.0, 1.0),
            });
            let folds = SweepError::Unsupported(SweepUnsupported::Folds(0));
            let swept = sweep(&chain, UnitVec3::X, &reach, RES);
            assert_eq!(swept, Err(folds), "{weights:?} by {f:e}");
            let strips = between(&chain, Vec3::X, 1.0, 2.0);
            assert_eq!(strips, Err(folds), "{weights:?} by {f:e}");
        }
    }
}

/// A smooth spline that turns at a knot, or a rounding beside it, is cut at the knot: its strips
/// meet there.
#[test]
fn a_turn_beside_a_knot_is_cut_at_the_knot() {
    for off in [0.0, 1e-16, -1e-16, 1e-13, -1e-13, 1e-10, -1e-10] {
        let arch = turning_beside(off);
        let strips = between(&arch, Vec3::X, 1.0, 2.0).map(|s| s.len());
        assert_eq!(strips, Ok(4), "{off} beside the knot");
    }
}

/// Random flat splines whose middle span is from one to a thousand neighbouring numbers long: no
/// strip's outline crosses itself, and those whose knots stop the curve (so that its shape does not
/// hang on where they are) come out bit for bit as they do with that span 2^46 numbers long.
#[test]
fn random_turns_between_near_knots_leave_no_outline_that_crosses_itself() {
    let mut rng = Rng::new(12_814);
    let reach = Extent3d::from_corners(p(-30.0, -30.0, -30.0), p(30.0, 30.0, 30.0)).unwrap();
    let (mut built, mut turned, mut asked) = (0, 0, 0);
    for gap in [1_u64, 2, 3, 4, 6, 9, 16, 33, 100, 333, 1000] {
        for (k, (degree, times)) in [(2, 2), (3, 3), (3, 2)]
            .into_iter()
            .cycle()
            .take(18)
            .enumerate()
        {
            let a = [0.5_f64, 0.1, 1000.0][k / 3 % 3];
            let b = f64::from_bits(a.to_bits() + gap);
            let at: Vec<[f64; 2]> = (0..degree + 1 + 2 * times)
                .map(|_| [10.0 * rng.next_signed_unit(), 10.0 * rng.next_signed_unit()])
                .collect();
            // The whole spline, or up to the middle number of the short span.
            let ends = |b: f64| {
                if k < 9 || gap % 2 == 1 {
                    2.0 * a
                } else {
                    a + 0.5 * (b - a)
                }
            };
            let chain = |b: f64| closed_off_plane(turning(degree, times, [a, b], ends(b), &at));
            let near = between(&chain(b), Vec3::X, 1.0, 2.0);
            let swept = sweep(&chain(b), UnitVec3::X, &reach, RES);
            let case = format!("{gap} numbers past {a}, degree {degree}, knots {times} times, {k}");
            if times == degree {
                // Far apart, and with a middle number that is exactly the middle.
                let wide = chain(f64::from_bits(a.to_bits() + (1 << 46)));
                assert_eq!(near, between(&wide, Vec3::X, 1.0, 2.0), "{case}");
                assert_eq!(swept, sweep(&wide, UnitVec3::X, &reach, RES), "{case}");
            }
            asked += 1;
            let Ok(strips) = near else {
                assert_eq!(near, Err(SweepRefusal::ThinStrip(0).into()), "{case}");
                continue;
            };
            built += 1;
            turned += usize::from(strips.len() > 3);
            for s in &strips {
                let over = runs_over(s.region.as_ref().unwrap().outer().segments());
                assert!(over < 1e-12, "{case}: {over:e}");
            }
        }
    }
    assert!(
        built * 10 > asked * 9 && turned * 2 > built,
        "{turned} of {built} of {asked}"
    );
}
