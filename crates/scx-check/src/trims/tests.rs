// Written for solidcorex. Apache-2.0.
//! Tests 11 and 13 on UV trims (row `R10K1`): a reading below the tolerance in `(u, v)` is
//! passed over where the image on the surface clears it, and reported where it does not.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Sphere, Surface};

use super::{Fault, faults, limit_normal, sharp_trim, stretch};
use crate::error::CheckError;
use crate::findings::TrimFault;

/// The bilinear patch over the unit square spanning `x` along u by `y` along v.
fn patch(x: f64, y: f64) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![[0.0, 0.0, 0.0], [0.0, y, 0.0], [x, 0.0, 0.0], [x, y, 0.0]],
    )
    .unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

fn curve(p: usize, knots: &[f64], pts: &[[f64; 2]]) -> NurbsCurve<2> {
    NurbsCurve::new(
        KnotVector::new(p, knots.to_vec()).unwrap(),
        pts.to_vec(),
        None,
    )
    .unwrap()
}

fn run(trim: &NurbsCurve<2>, s: &Surface) -> Vec<Fault> {
    faults(
        trim,
        trim,
        s,
        |_| true,
        |_, _, _| Ok(false),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A polyline 0.8 along u, then 1e-5 along v, each over half the parameter: the second span
/// moves at 2e-5 in `(u, v)`, below `tol` (8e-5). On a patch whose v is 1e5 long its image
/// moves at 2 there, and the trim is passed; on the unit square it moves at 2e-5 and is slow.
#[test]
fn a_trim_slow_in_uv_is_passed_where_its_image_is_not() {
    let trim = curve(
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &[[0.1, 0.5], [0.9, 0.5], [0.9, 0.500_01]],
    );
    assert_eq!(run(&trim, &patch(1.0, 1e5)), []);
    let got = run(&trim, &patch(1.0, 1.0));
    let [f] = &got[..] else { panic!("{got:?}") };
    assert_eq!(f.kind, TrimFault::Slow);
    assert!((0.5..=1.0).contains(&f.at), "{f:?}");
    assert!((f.value - 2e-5).abs() < 1e-12 && f.value < f.tol, "{f:?}");
}

/// A trim that stops at an interior knot (its middle control points coincide) is slow
/// there on any surface: its image stops too.
#[test]
fn a_trim_that_stops_inside_is_slow() {
    let trim = curve(
        2,
        &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        &[[0.1, 0.2], [0.5, 0.5], [0.5, 0.5], [0.9, 0.8]],
    );
    let got = run(&trim, &patch(10.0, 10.0));
    let [f] = &got[..] else { panic!("{got:?}") };
    assert_eq!((f.kind, f.at, f.value), (TrimFault::Slow, 0.5, 0.0));
}

/// The r 6 sphere about the origin, its poles on z.
fn sphere() -> (Surface, Sphere) {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let s = Sphere::new(f, Length::from_mm(6.0), Sense::Forward).unwrap();
    (Surface::Sphere(s), s)
}

fn lon_lat(s: &Sphere, lon: f64, lat: f64) -> [f64; 2] {
    let p = s.from_step(Point2::new(lon, lat));
    [p.x, p.y]
}

/// Up a meridian and onto a latitude circle 0.01 rad from the pole: sharp in `(u, v)` mapped
/// at the trim's middle, but on the ball the latitude circle's radius is 0.06 and the turn's
/// at least about 7e-3, so the radius is passed. The same with a corner back down a meridian
/// at its end, whose radius on the ball is about 5e-6 at t = 0.97, is sharp: mapped, the
/// corner reads above the tolerance, so (as at the pin's test 13) the reading is the turn at
/// 0.9, whose pass-over is certified over the whole trim and fails at the corner.
#[test]
fn a_turn_near_a_pole_is_passed_and_a_kink_is_sharp() {
    let (surface, s) = sphere();
    let top = 0.5 * PI - 0.01;
    let ll = |lon, lat| lon_lat(&s, lon, lat);
    let turn = curve(
        2,
        &[0.0, 0.0, 0.0, 0.9, 0.95, 1.0, 1.0, 1.0],
        &[
            ll(0.0, 0.0),
            ll(0.0, top - 0.04),
            ll(0.0, top),
            ll(2.0, top),
            ll(2.06, top),
        ],
    );
    let got = run(&turn, &surface);
    assert!(got.iter().all(|f| f.kind != TrimFault::Sharp), "{got:?}");
    let kinked = curve(
        2,
        &[0.0, 0.0, 0.0, 0.9, 0.95, 0.97, 1.0, 1.0, 1.0],
        &[
            ll(0.0, 0.0),
            ll(0.0, top - 0.04),
            ll(0.0, top),
            ll(2.0, top),
            ll(2.06, top),
            ll(2.06, top - 0.3),
        ],
    );
    let got = run(&kinked, &surface);
    assert!(
        got.iter()
            .any(|f| f.kind == TrimFault::Sharp && (0.85..=1.0).contains(&f.at)),
        "{got:?}"
    );
    // a constructor's question of the same two trims, paid to the last unit
    let ask = |c: &NurbsCurve<2>, budget: &mut Budget, stop: &Stop| {
        sharp_trim(c, c.domain(), &surface, budget, stop)
    };
    let (mut all, go) = (Budget::unlimited(), Stop::new());
    assert_eq!(ask(&turn, &mut all, &go), Ok(None));
    let before = all.used();
    let at = ask(&kinked, &mut all, &go).unwrap().unwrap();
    assert!((0.85..=1.0).contains(&at), "{at}");
    let paid = all.used() - before;
    assert_eq!(ask(&kinked, &mut Budget::new(paid), &go), Ok(Some(at)));
    let short = ask(&kinked, &mut Budget::new(paid - 1), &go);
    assert!(
        matches!(short, Err(CheckError::Exhausted { .. })),
        "{short:?}"
    );
    let halted = Stop::new();
    halted.set();
    let short = ask(&kinked, &mut all, &halted);
    assert!(matches!(short, Err(CheckError::Cancelled)), "{short:?}");
}

/// WR-668's `C(t) = (t², t³)`: the Bezier `(0,0) (0,0) (1/3,0) (1,1)` with the knot 5e-5
/// inserted, its radius growing as `4/3 t` from its zero-speed start; with `back`, run
/// backwards so that the zero-speed end is the curve's end.
fn zero_speed_end_curve(back: bool) -> NurbsCurve<2> {
    let a = 5e-5;
    let p = [[0.0, 0.0], [0.0, 0.0], [1.0 / 3.0, 0.0], [1.0, 1.0]];
    let lerp =
        |x: [f64; 2], y: [f64; 2]| [(1.0 - a) * x[0] + a * y[0], (1.0 - a) * x[1] + a * y[1]];
    let mut pts = vec![
        p[0],
        lerp(p[0], p[1]),
        lerp(p[1], p[2]),
        lerp(p[2], p[3]),
        p[3],
    ];
    let mut knots = vec![0.0, 0.0, 0.0, 0.0, a, 1.0, 1.0, 1.0, 1.0];
    if back {
        pts.reverse();
        knots = knots.iter().rev().map(|u| 1.0 - u).collect();
    }
    curve(3, &knots, &pts)
}

/// The stretch is the growth rate's (the pin's `wr_668_radius_stretch_is_the_growth_rate`
/// and, backwards, `wr_668_zero_speed_tangent_end_at_the_curve_end`): rate
/// `2 |C''|³ / |C'' x C'''| = 4/3`, so the stretch is `3/4 tol` at the zero-speed end and
/// none at the regular one.
#[test]
fn the_zero_speed_stretch_is_the_growth_rate() {
    let tol = 1e-4;
    for (back, end) in [(false, 0), (true, 1)] {
        let c = zero_speed_end_curve(back);
        let s = stretch(&c, None, end, tol);
        assert!((s - tol * 0.75).abs() <= 1e-9 * s, "{s}");
        assert_eq!(stretch(&c, None, 1 - end, tol), 0.0);
    }
}

/// The stretch is read in the end's frame (the pin's
/// `wr_668_radius_stretch_is_read_in_the_end_frame`, here in (u, v)): the Bezier of
/// [`zero_speed_end_curve`] moved to (40, 0), at a tolerance whose stretch (7.5e-9) leaves
/// `C' x C''` under the rounding `C'` carries at those coordinates.
#[test]
fn the_zero_speed_stretch_is_read_in_the_end_frame() {
    let tol = 1e-8;
    let at = |x: f64, y: f64| [40.0 + x, y];
    let c = curve(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[at(0.0, 0.0), at(0.0, 0.0), at(1.0 / 3.0, 0.0), at(1.0, 1.0)],
    );
    let s = stretch(&c, None, 0, tol);
    assert!((s - tol * 0.75).abs() <= 1e-6 * s, "{s}");
}

/// The pin's genuine zero-speed end (`a_genuine_zero_speed_end_clears_its_stretch`, the
/// stretch half): the cubic `(0.2, 0.2) (0.2, 0.2) (0.6, 0.2) (0.6, 0.6)` has the growth
/// rate 4.8, so its stretch for 1e-3 is `1e-3 / 4.8`; so has the reversed cubic at its far
/// end, on [0, 1] and on [1000, 1001].
#[test]
fn a_genuine_zero_speed_end_has_its_stretch() {
    let pts = [[0.2, 0.2], [0.2, 0.2], [0.6, 0.2], [0.6, 0.6]];
    let mut back = pts;
    back.reverse();
    let tol = 1e-3;
    let on = |lo: f64| [lo, lo, lo, lo, lo + 1.0, lo + 1.0, lo + 1.0, lo + 1.0];
    for (cubic, end) in [
        (curve(3, &on(0.0), &pts), 0),
        (curve(3, &on(0.0), &back), 1),
        (curve(3, &on(1000.0), &back), 1),
    ] {
        let s = stretch(&cubic, None, end, tol);
        assert!((s - tol / 4.8).abs() <= 1e-9 * s, "{s:e}");
    }
}

/// Coincident end control points that are no zero-speed end (the pin's
/// `wr_668_coincident_points_without_curvature_stay_a_fault`): the quartic Bezier
/// `(0,0) (0,0) (0,0) (1,0) (1,1)` has its second derivative vanish at the start too, so
/// it has no stretch.
#[test]
fn coincident_points_without_curvature_have_no_stretch() {
    let c = curve(
        4,
        &[0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [1.0, 0.0], [1.0, 1.0]],
    );
    assert_eq!(stretch(&c, None, 0, 1e-4), 0.0);
}

/// The pin's `issue_891_uv_trim_radius_is_measured_on_its_surface` (WR-560): the exact
/// rational trim of a r 1 circle on a patch spanning 600 x 3 is an ellipse 200 times as long
/// as it is wide in (u, v), of radius 8.3e-6 at its ends; measured on the patch it is the
/// circle of radius 1, and is not sharp. On the unit square (the pin's trim read as it is) it is.
#[test]
fn a_circle_trim_is_measured_on_its_surface() {
    let (cx, cy, r, sx, sy) = (300.0, 1.5, 1.0, 600.0, 3.0);
    let s2 = 2.0_f64.sqrt();
    let pts: Vec<[f64; 2]> = (0..9_i32)
        .map(|i| {
            let t = f64::from(i) * PI / 4.0;
            let scale = if i % 2 == 1 { s2 } else { 1.0 };
            [
                (cx + scale * r * cos(t)) / sx,
                (cy + scale * r * sin(t)) / sy,
            ]
        })
        .collect();
    let w = 0.5_f64.sqrt();
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let trim = NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        pts,
        Some(vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0]),
    )
    .unwrap();
    let unit = run(&trim, &patch(1.0, 1.0));
    assert!(unit.iter().any(|f| f.kind == TrimFault::Sharp), "{unit:?}");
    let got = run(&trim, &patch(sx, sy));
    assert!(got.iter().all(|f| f.kind != TrimFault::Sharp), "{got:?}");
}

/// The edge half of the pin's `wr_668_zero_speed_tangent_end_is_no_kink` and
/// `wr_668_zero_speed_tangent_end_at_the_curve_end`: on a cylinder, the faces of the seam
/// ruling's two uses (the wall twice) are tangent at its ends, those of a rim (the wall and
/// a cap, at a right angle) are not. A trim ends at a tangent end only where it ends at the
/// edge's end: one over the inner part of the edge's interval has no tangent end.
#[test]
fn a_stretch_needs_a_vertex_where_the_faces_are_tangent() {
    use scx_brep::Document;
    use scx_testkit::bodies::made::cylinder;

    use super::{faces_tangent, tangent_end};

    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let body = cylinder(&frame, Length::from_mm(2.0), Length::from_mm(3.0), &doc)
        .unwrap()
        .body;
    let mut seen = [0usize; 2];
    for face in body.faces() {
        for u in face.uses() {
            let scx_brep::UseGeom::Pcurve { interval, .. } = u.geom() else {
                continue;
            };
            let (lo, hi) = (interval.min(), interval.max());
            let faces: Vec<_> = u.edge().uses().map(|o| o.face().id()).collect();
            let seam = faces.iter().all(|&f| f == face.id());
            seen[usize::from(seam)] += 1;
            assert_eq!(faces_tangent(u.edge(), lo), seam);
            assert_eq!(faces_tangent(u.edge(), hi), seam);
            let on = |a: f64, b: f64| curve(1, &[a, a, b, b], &[[0.0, 0.0], [1.0, 1.0]]);
            let ends = |c: &NurbsCurve<2>| [0, 1].map(|end| tangent_end(u, c, *interval, end));
            assert_eq!(ends(&on(lo, hi)), [seam; 2]);
            let inner = 0.25 * (hi - lo);
            assert_eq!(ends(&on(lo + inner, hi)), [false, seam]);
            assert_eq!(ends(&on(lo, hi - inner)), [seam, false]);
        }
    }
    assert_eq!(seen, [4, 2], "two rims each used twice, the seam twice");
}

/// The curve half's consequence (the pin's `wr_668_zero_speed_tangent_end_is_no_kink`, "where
/// the faces meet at an angle ... it still fails"): the zero-speed trim's radius below the
/// tolerance at its start is passed over at a tangent end and reported at one that is not.
#[test]
fn a_zero_speed_end_off_a_tangent_vertex_is_sharp() {
    let c = zero_speed_end_curve(false);
    let s = patch(1.0, 1.0);
    let at_tangent = faults(
        &c,
        &c,
        &s,
        |_| true,
        |_, _, _| Ok(false),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        at_tangent.iter().all(|f| f.kind != TrimFault::Sharp),
        "{at_tangent:?}"
    );
    let off = faults(
        &c,
        &c,
        &s,
        |_| false,
        |_, _, _| Ok(false),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(off.iter().any(|f| f.kind == TrimFault::Sharp), "{off:?}");
}

/// TG24 (the pin never builds it; its own test note says so): a whole trim with a zero-speed
/// start, a corner inside its stretch and a false-alarm turn elsewhere, on the r 6 ball. The
/// start is the cubic `(t^2, 1000 t^3)` over `[0, a]` (`a` 1e-5, so that its offsets are
/// resolved at `v` 0.5), then a corner onto the near-pole trim of
/// [`a_turn_near_a_pole_is_passed_and_a_kink_is_sharp`] (elevated to a cubic, so one curve),
/// whose turn reads below the tolerance in the mapped `(u, v)` and clears on the ball.
/// The corner kills the stretch: its radius at the stretch's far end is the corner's other
/// side's, not the growth line's, so `stretch` is 0 (what is true of the stretch is read at its
/// far end, as at the pin), the start's readings are not passed over, and the trim is `Sharp`
/// there, at the start, not at the turn (which clears). (The same start with no corner, a
/// genuine zero-speed end, has its stretch and is passed: [`a_zero_speed_end_off_a_tangent_vertex_is_sharp`].)
#[test]
fn a_corner_inside_a_zero_speed_stretch_is_sharp() {
    let (surface, s) = sphere();
    let top = 0.5 * PI - 0.01;
    let ll = |lon, lat| lon_lat(&s, lon, lat);
    let turn = curve(
        2,
        &[0.0, 0.0, 0.0, 0.9, 0.95, 1.0, 1.0, 1.0],
        &[
            ll(0.0, 0.0),
            ll(0.0, top - 0.04),
            ll(0.0, top),
            ll(2.0, top),
            ll(2.06, top),
        ],
    )
    .elevate(1)
    .unwrap();
    assert!(
        run(&turn, &surface)
            .iter()
            .all(|f| f.kind != TrimFault::Sharp)
    );
    let a = 1e-5;
    let q0 = turn.points()[0];
    let (dx, dy) = (a * a, 1e3 * a * a * a);
    let mut knots = vec![0.0, 0.0, 0.0, 0.0, a, a, a];
    let rest = turn.knots();
    knots.extend(rest[4..rest.len() - 4].iter().map(|k| a + k * (1.0 - a)));
    knots.extend([1.0; 4]);
    let mut pts = vec![
        [q0[0] - dx, q0[1] - dy],
        [q0[0] - dx, q0[1] - dy],
        [q0[0] - dx / 1.5, q0[1] - dy],
        q0,
    ];
    pts.extend_from_slice(&turn.points()[1..]);
    let trim = curve(3, &knots, &pts);
    let l = super::metric(&trim, &surface, 0.5);
    assert_eq!(stretch(&trim, l, 0, 1e-3), 0.0);
    let got = run(&trim, &surface);
    let [.., f] = &got[..] else { panic!("{got:?}") };
    assert_eq!(f.kind, TrimFault::Sharp, "{got:?}");
    assert!(f.at < a && f.value < f.tol, "{f:?}");
}

/// The biquadratic patch `(u^2, v^2, 0)` over the unit square: `S_u x S_v = (0, 0, 4uv)`
/// vanishes at the corner `(0, 0)` and along both sides through it.
fn pinched_corner() -> Surface {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let b = [0.0, 0.0, 1.0];
    let pts = b
        .iter()
        .flat_map(|&x| b.iter().map(move |&y| [x, y, 0.0]))
        .collect();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
    ))
}

/// Row `PF2421` (ruling 12-09): a face with no normal at an edge's end is read by its
/// one-sided limit normal along the pcurve. Into the pinched corner along the diagonal the
/// first term of `S_u x S_v` that does not vanish is `4 t^2` (order 2, within the patch's
/// degree), and the limit is the patch's plane normal, read from either end of the pcurve;
/// along the side `v = 0` every term vanishes, so there is no limit and the reading stays
/// `None` (the caller's finding).
#[test]
fn a_limit_normal_is_read_along_the_pcurve_and_only_where_a_term_survives() {
    let s = pinched_corner();
    let line = |to: [f64; 2]| {
        scx_curve::Curve2::Nurbs(Arc::new(curve(1, &[0.0, 0.0, 1.0, 1.0], &[[0.0, 0.0], to])))
    };
    let whole = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    let n = limit_normal(&s, &line([1.0, 1.0]), whole, 0.0).expect("a limit along the diagonal");
    assert!(
        n.as_vec().cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12,
        "{n:?}"
    );
    // the same corner from the far end of a pcurve running into it
    let back = scx_curve::Curve2::Nurbs(Arc::new(curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[1.0, 1.0], [0.0, 0.0]],
    )));
    let m = limit_normal(&s, &back, whole, 1.0).expect("a limit from the far end");
    assert!(
        m.as_vec().cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12,
        "{m:?}"
    );
    assert_eq!(limit_normal(&s, &line([1.0, 0.0]), whole, 0.0), None);
}

#[test]
fn a_conic_trim_needs_a_spatial_proof() {
    use crate::curves::conic::Radius;
    use scx_curve::Curve2;
    use scx_num::budget::Stop;
    use scx_surface::Plane;

    let c = NurbsCurve::from_homogeneous(
        KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
        vec![[15., -2.], [18., 1.], [12., 4.]],
        vec![17., 14., 20.],
    )
    .unwrap();
    let interval = c.domain();
    let trim = Curve2::Nurbs(Arc::new(c));
    let (ball, s) = sphere();
    let plane = Surface::Plane(Plane::new(*s.frame()));
    let read = |surface, zone| {
        super::conic_image(
            &trim,
            surface,
            interval,
            zone,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert_eq!(read(&plane, 0.0625), Some(Radius::Clear));
    assert!(matches!(read(&plane, 0.063), Some(Radius::Below { .. })));
    assert_eq!(read(&ball, 0.063), None);
    // an ellipse is paid like the rest, before it is read
    let one = Length::from_mm(1.0);
    let ellipse = scx_curve::Ellipse2::new(scx_num::frame::Frame2::WORLD, one, one, Sense::Forward);
    let ellipse = Curve2::Ellipse(ellipse.unwrap());
    let grant = |units| {
        let mut budget = Budget::new(units);
        super::conic_image(&ellipse, &plane, interval, 0.063, &mut budget, &Stop::new()).unwrap()
    };
    assert_eq!(grant(0), Some(Radius::Open(crate::ShapeOpen::Exhausted)));
    assert_eq!(grant(1), Some(Radius::Clear));
}

// Exercise the trim pass alone. Give a sheet boundary a quarter
// ellipse and its edge the same curve, or one shifted on the plane.
// The shift is inside the body zone and well outside scaled zero.
#[test]
fn replacing_a_sharp_reading_needs_the_same_lift_and_work_for_the_proof() {
    use crate::curves::{conic::Radius, section::Sections};
    use crate::{ShapeOpen, Undecided};
    use scx_brep::{Document, EdgeShape, UseGeom, op::Scratch};
    use scx_curve::{Curve, Curve2};
    use scx_num::budget::Stop;
    use scx_testkit::bodies::{Kind, generate};

    let stop = Stop::new();
    for shift in [0., 1e-7] {
        let mut d = generate(Kind::QuadSheet, 0, 1).unwrap().draft;
        let f = d.faces().next().unwrap().id();
        let face = d.face_mut(f).unwrap();
        // The first edge of the unit sheet runs from (0, 0) to (1, 0).
        // Fit perpendicular control legs in the same 0.95 : 100 ratio
        // to that chord, with the arc outside the square.
        let ratio = 0.95 / 100.;
        let offset = ratio / (1. + ratio * ratio);
        let points = [[0., 0.], [ratio * offset, -offset], [1., 0.]];
        let lifted = points.map(|[x, y]| {
            let p = face.surface.point(Point2::new(x + shift, y));
            [p.x, p.y, p.z]
        });
        let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let weights = Some(vec![1., core::f64::consts::FRAC_1_SQRT_2, 1.]);
        let trim = NurbsCurve::new(knots.clone(), points.to_vec(), weights.clone()).unwrap();
        let interval = trim.domain();
        let u = &mut face.loops[0].uses[0];
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(trim)),
            interval,
        };
        let edge = u.edge;
        let c = NurbsCurve::new(knots, lifted.to_vec(), weights).unwrap();
        d.edge_mut(edge).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(c)),
            interval,
        };
        let body = d
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        let mut sections = Sections::new(&body);
        let u = body.face(f).unwrap().uses().next().unwrap();
        let answer = sections
            .trim_radius(u, Radius::Clear, true, &mut Budget::unlimited(), &stop)
            .unwrap();
        assert_eq!(answer, (shift == 0.).then_some(Radius::Clear));

        let mut spent = Budget::unlimited();
        let creases = Some(super::Creases {
            res: body.resolution().zone().mm(),
            stop: &stop,
        });
        super::run_on(
            &body,
            &mut Scratch::new(),
            None,
            creases,
            &mut Vec::new(),
            &mut spent,
            &stop,
            None,
        )
        .unwrap();
        // Enough to finish all earlier readings, no unit left for
        // the radius. The report remains available with the question open.
        let mut open = Vec::new();
        super::run(
            &body,
            &mut sections,
            &mut open,
            &mut Scratch::new(),
            &mut Vec::new(),
            &mut Budget::new(spent.used()),
            &stop,
        )
        .unwrap();
        assert!(matches!(open.as_slice(),
            [Undecided::CurveShape { edge: e, open: ShapeOpen::Exhausted }] if *e == edge
        ));
    }
}
