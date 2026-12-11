// Written for solidcorex. Apache-2.0.
//! Closed-form truths of [`super`]: the pin's `geom::curve_sweep` tests (#22680) in scx's
//! forms, plus each piece's surface read back against the curve it sweeps.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::arcs::Arcs;
use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;

use super::*;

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
    let s = sweep(&pieces, UnitVec3::Z, &reach).unwrap();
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
            &reach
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
        let s = sweep(&[a.clone(), line(ends.1, ends.0)], d, &reach).unwrap();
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
    let s = sweep(&[a.clone(), line(s1, s0)], UnitVec3::Z, &reach).unwrap();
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
    let s = sweep(std::slice::from_ref(&a), UnitVec3::Z, &reach).unwrap();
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
    let s = sweep(std::slice::from_ref(&piece), UnitVec3::Z, &reach).unwrap();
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
        sweep(&[], UnitVec3::Z, &reach),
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
    let s = sweep(std::slice::from_ref(&a), UnitVec3::Z, &reach).unwrap();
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
    let s = sweep(std::slice::from_ref(&a), UnitVec3::X, &reach).unwrap();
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
    let s = sweep(std::slice::from_ref(&r), UnitVec3::X, &reach).unwrap();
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
    let s = sweep(std::slice::from_ref(&a), UnitVec3::X, &reach).unwrap();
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
    let s = sweep(std::slice::from_ref(&a), UnitVec3::X, &reach).unwrap();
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
    let s = sweep(std::slice::from_ref(&b), UnitVec3::X, &reach).unwrap();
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
    let s = sweep(&[a.clone(), line(s1, s0)], UnitVec3::X, &reach).unwrap();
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
        sweep(&[b, line(ends.1, ends.0)], UnitVec3::X, &reach),
        Err(SweepError::Refused(SweepRefusal::AlongSweep(0)))
    );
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
    let s = sweep(std::slice::from_ref(&piece), UnitVec3::X, &reach).unwrap();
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
    let s = sweep(std::slice::from_ref(&tilted(1e-17)), UnitVec3::X, &reach).unwrap();
    assert!(
        matches!(s[1].surface, Surface::Plane(_)),
        "{:?}",
        s[1].surface
    );
    let s = sweep(std::slice::from_ref(&tilted(1e-12)), UnitVec3::X, &reach).unwrap();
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
    let s = sweep(&chain, UnitVec3::Z, &reach).unwrap();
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
    let s = sweep(std::slice::from_ref(&piece), UnitVec3::Z, &reach).unwrap();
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
