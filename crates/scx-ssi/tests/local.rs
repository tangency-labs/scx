// Written for solidcorex. Apache-2.0.
//! TP-ssi-local (research 81 section 15): the truths behind pin tests of the surface
//! intersector's local cases, written against closed forms and invariants, never against pin
//! output.
//!
//! - a plane through a sphere's centre, and through its poles, is a great circle; a tilted
//!   plane across a cylinder's seam is one ellipse whose pcurve runs on across the seam;
//! - near-parallel planes are apart or coincident by the tolerance, not refused;
//! - a thin lens between two surfaces is typed by its depth against the tolerance (04 11-27,
//!   63 SS4), whatever its width: the touch and the circle both follow the closed forms;
//! - two contacts a few widths apart are never answered as nothing, and the answer lies on
//!   both surfaces;
//! - a run cut by the budget at any point ends with its typed cause, never with a different
//!   answer; the run that suffices is the same bits.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

mod common;

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use common::*;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Contact, Intersection};
use scx_ssi::general::{self, CurveBound, Traced, Withheld};
use scx_surface::{Closed, Cylinder, PcurveError, Plane, Surface, pcurve_of};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn res_of(tol: f64) -> Resolution {
    Resolution::new(mm(tol)).unwrap()
}

fn acc_of(tol: f64) -> [Accuracy; 2] {
    let a = Accuracy::new(mm(tol)).unwrap();
    [a, a]
}

/// The pieces of a solved answer.
fn pieces(
    got: &Closed<Intersection>,
) -> (
    &[analytic::IntersectionCurve],
    &[analytic::IntersectionPoint],
) {
    match got.as_solved() {
        Some(Intersection::Pieces { curves, points }) => (curves, points),
        other => panic!("not pieces: {other:?}"),
    }
}

fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

// ---------------------------------------------------------------- great circles

/// A plane through a sphere's centre meets it in a great circle: radius `R`, on both. A plane
/// through the poles is the one whose circle runs through them, and the pcurve of each half
/// between the poles stays on its meridian.
#[test]
fn a_plane_through_a_spheres_centre_is_a_great_circle_and_through_the_poles_a_meridian() {
    let tol = 1e-8;
    let r = 2.5;
    let c = p(1.0, -2.0, 0.5);
    let s = sphere(
        frame(c, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        r,
        Sense::Forward,
        TURN,
        [-PI / 2.0, PI / 2.0],
    );
    // (normal, x axis): the equator, a meridian plane, an oblique one.
    let planes = [
        (v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
        (v(0.3, 0.4, 0.2), v(-0.4, 0.3, 0.0)),
    ];
    for (n, x) in planes {
        let pl = plane_side(frame(c, n, x), [-50.0, 50.0], [-50.0, 50.0]);
        let Surface::Plane(plane) = &pl.surface else {
            unreachable!()
        };
        let got = analytic::section_by_plane(&s.surface, &s.extent, plane, &pl.extent, res_of(tol));
        let (curves, points) = pieces(&got);
        assert!(points.is_empty(), "{n:?}: {points:?}");
        // Together the pieces are the whole circle.
        let turn: f64 = curves.iter().map(|c| c.span.length()).sum();
        assert!((turn - TAU).abs() < 1e-9, "{n:?}: {turn}");
        for piece in curves {
            assert_eq!(piece.contact, Contact::Transversal);
            let (t0, t1) = (piece.span.min(), piece.span.max());
            for i in 0..=64 {
                let t = t0 + (t1 - t0) * f64::from(i) / 64.0;
                let q = piece.curve.point(t);
                assert!((dist(q, c) - r).abs() < 1e-9, "{n:?}: on the sphere");
                assert!(
                    ((q - c).dot(n) / n.length()).abs() < 1e-9,
                    "{n:?}: on the plane"
                );
            }
            // The pcurve is the circle's own where it meets no pole; where it runs through
            // the poles it is refused at the first, naming it (the caller splits there), and
            // each piece between the poles stays on its meridian.
            match pcurve_of(&piece.curve, &s.surface, piece.span, res_of(tol)) {
                Ok(pc) => {
                    for i in 0..=64 {
                        let t = t0 + (t1 - t0) * f64::from(i) / 64.0;
                        assert!(
                            dist(s.surface.point(pc.point(t)), piece.curve.point(t)) < 1e-8,
                            "{n:?}: lifts"
                        );
                    }
                }
                Err(PcurveError::CrossesPole { at }) => {
                    let pole = piece.curve.point(at);
                    assert!(
                        fmath::hypot(pole.x - c.x, pole.y - c.y) < 1e-9,
                        "a pole at {at}: {pole:?}"
                    );
                    assert!(
                        ((pole.z - c.z).abs() - r).abs() < 1e-9,
                        "a pole at {at}: {pole:?}"
                    );
                    // The poles are half a turn apart; split there.
                    let cuts = [t0, at, at + PI, t1];
                    for w in cuts.windows(2) {
                        let span = Extent1d::new(w[0], w[1]).unwrap();
                        let pc = pcurve_of(&piece.curve, &s.surface, span, res_of(tol)).unwrap();
                        let u = pc.point(span.min() + 0.25 * span.length()).x;
                        for i in 1..=31 {
                            let t = span.min() + span.length() * f64::from(i) / 32.0;
                            let uv = pc.point(t);
                            assert!(
                                dist(s.surface.point(uv), piece.curve.point(t)) < 1e-8,
                                "lifts"
                            );
                            // One meridian between the poles.
                            assert!((uv.x - u).abs() < 1e-9, "u {} against {u}", uv.x);
                        }
                    }
                }
                Err(e) => panic!("{n:?}: {e:?}"),
            }
        }
    }
}

// ---------------------------------------------------------------- seam
#[test]
fn a_tilted_plane_across_a_cylinders_seam_is_one_ellipse_and_its_pcurve_runs_on() {
    let tol = 1e-8;
    let s = cylinder(world(), 1.0, Sense::Forward, TURN, [-2.0, 2.0]);
    let n = v(0.3, 0.1, 1.0);
    let pl = plane_side(
        frame(p(0.0, 0.0, 0.2), n, v(1.0, 0.0, -0.3)),
        [-50.0, 50.0],
        [-50.0, 50.0],
    );
    let Surface::Plane(plane) = &pl.surface else {
        unreachable!()
    };
    let got = analytic::section_by_plane(&s.surface, &s.extent, plane, &pl.extent, res_of(tol));
    let (curves, points) = pieces(&got);
    assert!(points.is_empty());
    let turn: f64 = curves.iter().map(|c| c.span.length()).sum();
    assert!((turn - TAU).abs() < 1e-9, "{curves:?}");
    for piece in curves {
        for i in 0..=200 {
            let t = piece.span.min() + piece.span.length() * f64::from(i) / 200.0;
            let q = piece.curve.point(t);
            assert!(
                (fmath::hypot(q.x, q.y) - 1.0).abs() < 1e-9,
                "on the cylinder"
            );
            let off = (q - p(0.0, 0.0, 0.2)).dot(n) / n.length();
            assert!(off.abs() < 1e-9, "on the plane");
        }
        // The pcurve on the cylinder is continuous across the seam (it may pass the end of
        // the base turn: no jump of a period), and lifts to the curve.
        let pc = pcurve_of(&piece.curve, &s.surface, piece.span, res_of(tol)).unwrap();
        let mut last = pc.point(piece.span.min());
        let (base, top) = (0.0, TAU);
        assert!(
            last.x >= base - 1e-12 && last.x < top,
            "starts in the base turn"
        );
        for i in 1..=400 {
            let t = piece.span.min() + piece.span.length() * f64::from(i) / 400.0;
            let uv = pc.point(t);
            assert!(
                (uv.x - last.x).abs() < 0.2,
                "no jump at {t}: {last:?} {uv:?}"
            );
            let lifted = s.surface.point(uv);
            assert!(dist(lifted, piece.curve.point(t)) < 1e-8, "lifts at {t}");
            last = uv;
        }
    }
}

// ---------------------------------------------------------------- near-parallel planes

#[test]
fn planes_a_hair_apart_are_apart_or_coincident_by_the_tolerance() {
    for tol in [1e-8, 1e-6] {
        let zone = coincident(res_of(tol), acc_of(tol)[0], acc_of(tol)[1]).mm();
        for (gap, coincident_) in [
            (0.4 * zone, true),
            (0.9 * zone, true),
            // Exactly the zone apart: not the same place (PF2788, clause (e)).
            (zone, false),
            (1.5 * zone, false),
            (50.0 * zone, false),
        ] {
            for up in [1.0, -1.0] {
                let a = plane_side(world(), [-1.0, 1.0], [-1.0, 1.0]);
                let b = plane_side(
                    frame(p(0.5, 0.5, gap), v(0.0, 0.0, up), v(1.0, 0.0, 0.0)),
                    [0.0, 2.0],
                    [0.0, 2.0],
                );
                let got = analytic::intersect(
                    &a.surface,
                    &a.extent,
                    &b.surface,
                    &b.extent,
                    acc_of(tol),
                    res_of(tol),
                );
                let answered = got
                    .as_solved()
                    .cloned()
                    .unwrap_or_else(|| panic!("General: {got:?}"));
                match (&answered, coincident_) {
                    (Intersection::Coincident(pieces), true) => assert!(!pieces.is_empty()),
                    (Intersection::Empty, false) => {}
                    other => panic!("tol {tol}, gap {gap}, up {up}: {other:?}"),
                }
            }
        }
    }
}

// ---------------------------------------------------------------- thin lenses

fn sphere_at(c: Point3, r: f64) -> Side {
    sphere(
        frame(c, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        r,
        Sense::Forward,
        TURN,
        [-PI / 2.0, PI / 2.0],
    )
}

fn big_plane(o: Point3) -> Side {
    plane_side(
        frame(o, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-50.0, 50.0],
        [-50.0, 50.0],
    )
}

fn lens(a: &Side, b: &Side, tol: f64) -> Closed<Intersection> {
    analytic::intersect(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        acc_of(tol),
        res_of(tol),
    )
}

#[test]
fn a_thin_lens_is_a_touch_by_its_depth_and_a_circle_past_it() {
    let tol = 1e-8;
    let zone = coincident(res_of(tol), acc_of(tol)[0], acc_of(tol)[1]).mm();
    for r in [1.0, 3.0, 1000.0] {
        let s = sphere_at(p(0.0, 0.0, 0.0), r);
        for depth in [0.25 * zone, 0.9 * zone, 1.2 * zone, 4.0 * zone] {
            // The sphere's cap of height `depth` stands above the plane: the surfaces are
            // `depth` apart at the pole and nearer everywhere else in the cap.
            // The depth the plane's height really gives (the subtraction is exact).
            let height = r - depth;
            let depth = r - height;
            let pl = big_plane(p(0.0, 0.0, height));
            let got = lens(&s, &pl, tol);
            let (curves, points) = pieces(&got);
            let radius = (depth * (2.0 * r - depth)).sqrt();
            if depth <= zone {
                assert!(curves.is_empty(), "r {r} depth {depth}: {curves:?}");
                let [q] = points else { panic!("{points:?}") };
                assert_eq!(q.contact, Contact::Tangent);
                // Within the zone of both surfaces, at the deepest point.
                assert!((dist(q.point, p(0.0, 0.0, 0.0)) - r).abs() <= zone, "{q:?}");
                assert!((q.point.z - (r - depth)).abs() <= zone, "{q:?}");
            } else {
                assert!(points.is_empty(), "r {r} depth {depth}: {points:?}");
                let [c] = curves else { panic!("{curves:?}") };
                assert_eq!(c.contact, Contact::Transversal);
                let q = c.curve.point(c.span.min());
                assert!(
                    (fmath::hypot(q.x, q.y) - radius).abs() <= 1e-9 * radius.max(1.0),
                    "{q:?} {radius}"
                );
                // A circle past the depth rule is never shorter than the tolerance.
                assert!(TAU * radius > zone);
            }
        }
    }
}

#[test]
fn two_spheres_overlapping_by_a_thin_lens_follow_the_same_rule() {
    let tol = 1e-8;
    let zone = coincident(res_of(tol), acc_of(tol)[0], acc_of(tol)[1]).mm();
    let (r1, r2) = (2.0, 1.0);
    let a = sphere_at(p(0.0, 0.0, 0.0), r1);
    for depth in [0.25 * zone, 0.9 * zone, 1.2 * zone, 4.0 * zone] {
        // Overlapping by `depth` along the line of centres.
        let d = r1 + r2 - depth;
        let depth = r1 + r2 - d;
        let b = sphere_at(p(0.0, 0.0, d), r2);
        let got = lens(&a, &b, tol);
        let (curves, points) = pieces(&got);
        let x = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
        let radius = (r1 * r1 - x * x).sqrt();
        if depth <= zone {
            assert!(curves.is_empty(), "depth {depth}: {curves:?}");
            assert_eq!(points.len(), 1, "{points:?}");
        } else {
            assert!(points.is_empty(), "depth {depth}: {points:?}");
            let [c] = curves else { panic!("{curves:?}") };
            let q = c.curve.point(c.span.min());
            assert!(
                (fmath::hypot(q.x, q.y) - radius).abs() < 1e-9,
                "{q:?} {radius}"
            );
            assert!((q.z - x).abs() < 1e-9);
        }
    }
}

// ---------------------------------------------------------------- general path vs closed forms

fn nurbs_of(s: &Surface, e: &Extent2d) -> Surface {
    Surface::Nurbs(Arc::new(s.to_nurbs(e).unwrap()))
}

/// The general path on `a` and `b` at accuracy `tol`, resolution `1e-9`.
fn trace(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
    budget: &mut Budget,
) -> Result<Traced, SsiError> {
    let acc = acc_of(tol);
    let res = res_of(tol.min(1e-9));
    let zone = coincident(res, acc[0], acc[1]);
    general::intersect(a, ae, b, be, acc, res, zone, budget, &Stop::new())
}

#[test]
fn closed_forms_and_the_general_path_type_a_thin_cap_alike() {
    let tol = 1e-6;
    let delta = 1.6e-9;
    let s = sphere(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        3.0,
        Sense::Forward,
        TURN,
        [-PI / 2.0, PI / 2.0],
    );
    let pl = big_plane(p(0.0, 0.0, 3.0 - delta));
    // Closed forms: the cap is `delta` deep, within the zone: a touch.
    let closed = lens(&s, &pl, tol);
    let (curves, points) = pieces(&closed);
    assert!(
        curves.is_empty() && points.len() == 1,
        "{curves:?} {points:?}"
    );
    // The general path, on the same cap with the plane as a NURBS: the same answer.
    let general = trace(
        &s.surface,
        &s.extent,
        &nurbs_of(&pl.surface, &pl.extent),
        &pl.extent,
        tol,
        &mut Budget::unlimited(),
    )
    .unwrap();
    assert!(
        general.branches.is_empty(),
        "traced as a loop: {} branches",
        general.branches.len()
    );
    assert_eq!(
        general.touches.len(),
        1,
        "{} touches",
        general.touches.len()
    );
}

/// What the general path answers for a lens `depth` deep (by its closed form) with the
/// coincidence `zone`: no curve and one touch within the zone of both surfaces when
/// `depth <= zone`, one loop (closed, or from a node back to it) within it of both and no
/// touch past it (04 11-30, SS4 thin lens). `on` is each surface's distance from a point.
fn typed_by_depth(
    got: &Traced,
    depth: f64,
    zone: f64,
    on: [&dyn Fn(Point3) -> f64; 2],
    what: &str,
) {
    let show = |t: &Traced| format!("{} branches, touches {:?}", t.branches.len(), t.touches);
    if depth <= zone {
        assert!(got.branches.is_empty(), "{what} {depth}: {}", show(got));
        let [q] = got.touches.as_slice() else {
            panic!("{what} {depth}: {}", show(got))
        };
        for d in on {
            assert!(d(q.point) <= zone, "{what} {depth}: {q:?}");
        }
    } else {
        assert!(got.touches.is_empty(), "{what} {depth}: {}", show(got));
        let [c] = got.branches.as_slice() else {
            panic!("{what} {depth}: {}", show(got))
        };
        let closes = match c.ends {
            general::Ends::Closed => true,
            general::Ends::Open { start, end } => start == end,
        };
        assert!(closes, "{what} {depth}: {:?}", c.ends);
        let t = c.curve.domain().min();
        let [x, y, z] = c.curve.point(t, scx_nurbs::Approach::Above).unwrap();
        let q = p(x, y, z);
        for d in on {
            assert!(d(q) <= zone, "{what} {depth}: {q:?}");
        }
    }
}

/// The general path types a thin cap by its depth, as the closed forms do: a sphere against
/// a NURBS plane (the field path), just inside and just outside the coincidence.
#[test]
fn the_field_path_types_a_sphere_cap_by_its_depth() {
    let tol = 1e-6;
    let r = 3.0;
    let s = sphere_at(p(0.0, 0.0, 0.0), r);
    for k in [0.5, 0.9, 1.2, 2.0] {
        let height = r - k * tol;
        let depth = r - height;
        let pl = plane_side(
            frame(p(0.0, 0.0, height), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
            [-1.0, 1.0],
            [-1.0, 1.0],
        );
        let got = trace(
            &s.surface,
            &s.extent,
            &nurbs_of(&pl.surface, &pl.extent),
            &pl.extent,
            tol,
            &mut Budget::unlimited(),
        )
        .unwrap();
        let on_sphere = |q: Point3| (dist(q, p(0.0, 0.0, 0.0)) - r).abs();
        let on_plane = |q: Point3| (q.z - height).abs();
        typed_by_depth(&got, depth, tol, [&on_sphere, &on_plane], "sphere-plane");
    }
}

/// Two spheres overlapping by a thin lens along their centres' line, the second as a NURBS
/// turned so the lens lies on its equator (the field path).
#[test]
fn the_field_path_types_a_lens_of_two_spheres_by_its_depth() {
    let tol = 1e-6;
    let (r1, r2) = (2.0, 1.0);
    let a = sphere_at(p(0.0, 0.0, 0.0), r1);
    for k in [0.5, 0.9, 1.2, 2.0] {
        let d = r1 + r2 - k * tol;
        let depth = r1 + r2 - d;
        let b = sphere(
            frame(p(0.0, 0.0, d), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
            r2,
            Sense::Forward,
            TURN,
            [-PI / 2.0, PI / 2.0],
        );
        let got = trace(
            &a.surface,
            &a.extent,
            &nurbs_of(&b.surface, &b.extent),
            &b.extent,
            tol,
            &mut Budget::unlimited(),
        )
        .unwrap();
        let on_a = |q: Point3| (dist(q, p(0.0, 0.0, 0.0)) - r1).abs();
        let on_b = |q: Point3| (dist(q, p(0.0, 0.0, d)) - r2).abs();
        typed_by_depth(&got, depth, tol, [&on_a, &on_b], "sphere-sphere");
    }
}

/// A NURBS sphere against a NURBS plane (the survey and the march): the cap typed by its
/// depth. The cap lies off the pieces' edges in both uv (the plane's frame is off the
/// cap's middle, the sphere turned by angles no halving reaches), so the loop stays in one pair, whose proof bounds the lens's
/// depth by the gap. A loop that crosses the pieces' edges stays traced (the next test).
#[test]
fn the_survey_types_a_nurbs_cap_by_its_depth() {
    let tol = 1e-6;
    let r = 3.0;
    let (ca, sa, cb, sb) = (
        fmath::cos(0.3),
        fmath::sin(0.3),
        fmath::cos(0.4),
        fmath::sin(0.4),
    );
    let s = sphere(
        frame(p(0.0, 0.0, 0.0), v(ca, 0.0, sa), v(-sa * cb, sb, ca * cb)),
        r,
        Sense::Forward,
        TURN,
        [-PI / 2.0, PI / 2.0],
    );
    let ns = (nurbs_of(&s.surface, &s.extent), s.extent);
    for k in [0.5, 0.9, 1.2, 2.0] {
        let height = r - k * tol;
        let depth = r - height;
        let pl = plane_side(
            frame(p(0.1, 0.2, height), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
            [-1.0, 1.0],
            [-1.0, 1.0],
        );
        let np = (nurbs_of(&pl.surface, &pl.extent), pl.extent);
        let got = run_general(&ns, &np, tol).unwrap();
        let on_sphere = |q: Point3| (dist(q, p(0.0, 0.0, 0.0)) - r).abs();
        let on_plane = |q: Point3| (q.z - height).abs();
        typed_by_depth(&got, depth, tol, [&on_sphere, &on_plane], "nurbs cap");
    }
}

/// The same thin cap centred on the pieces' edges, so its loop leaves the pair whose proof
/// bounds the lens. The survey's residual case (research 73, "SS-align as built") traced
/// the loop from the edges' seeds; the NURBS plane's proved plane now answers first (row
/// PF2114), and the cap is typed by its depth as the closed forms type it: within the
/// coincidence, one touch.
#[test]
fn a_thin_cap_on_the_pieces_edges_is_typed_by_its_depth() {
    let tol = 1e-6;
    let r = 3.0;
    let s = sphere(
        frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
        r,
        Sense::Forward,
        TURN,
        [-PI / 2.0, PI / 2.0],
    );
    let ns = (nurbs_of(&s.surface, &s.extent), s.extent);
    let pl = plane_side(
        frame(
            p(0.0, 0.0, r - 0.5 * tol),
            v(0.0, 0.0, 1.0),
            v(1.0, 0.0, 0.0),
        ),
        [-1.0, 1.0],
        [-1.0, 1.0],
    );
    let np = (nurbs_of(&pl.surface, &pl.extent), pl.extent);
    let got = run_general(&ns, &np, tol).unwrap();
    let height = r - 0.5 * tol;
    let on_sphere = |q: Point3| (dist(q, p(0.0, 0.0, 0.0)) - r).abs();
    let on_plane = |q: Point3| (q.z - height).abs();
    typed_by_depth(&got, r - height, tol, [&on_sphere, &on_plane], "edge cap");
}

// ---------------------------------------------------------------- graphs touching a plane

/// `c`'s Bernstein coefficients of degree `n` over `[0, 1]`, for the polynomial `sum c_k s^k`
/// (`k <= n`): `b_i = sum_{k <= i} C(i, k) / C(n, k) c_k`.
fn bernstein(c: &[f64], n: usize) -> Vec<f64> {
    let choose = |m: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |a, j| a * (m - j) as f64 / (j + 1) as f64)
    };
    (0..=n)
        .map(|i| {
            (0..=i.min(c.len().saturating_sub(1)))
                .map(|k| choose(i, k) / choose(n, k) * c[k])
                .sum()
        })
        .collect()
}

/// The polynomial `sum a_k x^k` in `s`, where `x = half (2 s - 1)` runs over `[-half, half]`.
fn in_s(a: &[f64], half: f64) -> Vec<f64> {
    let mut out = vec![0.0; a.len()];
    let mut power = vec![1.0];
    for &ak in a {
        for (o, q) in out.iter_mut().zip(&power) {
            *o += ak * q;
        }
        // power *= (2 half s - half)
        let mut next = vec![0.0; power.len() + 1];
        for (i, q) in power.iter().enumerate() {
            next[i] += -half * q;
            next[i + 1] += 2.0 * half * q;
        }
        power = next;
    }
    out
}

/// The Bezier patch `z = sum_k f_k(x) g_k(y)` over `[-l, l] x [-b, b]`, degree `(m, n)`: each
/// `f_k` and `g_k` a polynomial given by its coefficients in `x` and in `y`. Exact: the net
/// holds the products' Bernstein coefficients.
fn graph_net(
    l: f64,
    b: f64,
    m: usize,
    n: usize,
    terms: &[(&[f64], &[f64])],
) -> scx_nurbs_surface::NurbsSurface<3> {
    let mut points = Vec::new();
    let basis: Vec<(Vec<f64>, Vec<f64>)> = terms
        .iter()
        .map(|(f, g)| (bernstein(&in_s(f, l), m), bernstein(&in_s(g, b), n)))
        .collect();
    for i in 0..=m {
        for j in 0..=n {
            let z: f64 = basis.iter().map(|(f, g)| f[i] * g[j]).sum();
            points.push([
                l * (2.0 * i as f64 / m as f64 - 1.0),
                b * (2.0 * j as f64 / n as f64 - 1.0),
                z,
            ]);
        }
    }
    let knots = |d: usize| {
        let mut k = vec![0.0; d + 1];
        k.extend(vec![1.0; d + 1]);
        scx_nurbs::KnotVector::new(d, k).unwrap()
    };
    let net = scx_nurbs_surface::Net::new(m + 1, n + 1, points).unwrap();
    scx_nurbs_surface::NurbsSurface::new(knots(m), knots(n), net, None).unwrap()
}

fn wrapped(s: scx_nurbs_surface::NurbsSurface<3>) -> (Surface, Extent2d) {
    let e = s.domain();
    (Surface::Nurbs(Arc::new(s)), e)
}

fn graph(l: f64, b: f64, m: usize, n: usize, terms: &[(&[f64], &[f64])]) -> (Surface, Extent2d) {
    wrapped(graph_net(l, b, m, n, terms))
}

/// The plane `z = 0` over `[-3, 3]^2`.
fn floor() -> (Surface, Extent2d) {
    let s = plane_side(world(), [-3.0, 3.0], [-3.0, 3.0]);
    (s.surface, s.extent)
}

fn touch_points(t: &Traced) -> Vec<Point3> {
    t.touches.iter().map(|q| q.point).collect()
}

fn run_general(
    a: &(Surface, Extent2d),
    b: &(Surface, Extent2d),
    tol: f64,
) -> Result<Traced, SsiError> {
    trace(&a.0, &a.1, &b.0, &b.1, tol, &mut Budget::new(40_000_000))
}

/// Where a graph `z = g(x, y) >= 0` has its zeros, a plane `z = 0` touches it: at isolated
/// points, one touch each at the zero, on both surfaces. A paraboloid's apex, and the four
/// zeros of `(x^2 - 1)^2 + (y^2 - 1)^2`.
#[test]
fn a_graph_touching_a_plane_at_isolated_points_gives_those_points() {
    let tol = 1e-6;
    let floor = floor();
    let apex = graph(
        2.0,
        2.0,
        2,
        2,
        &[(&[0.0, 0.0, 1.0], &[1.0]), (&[1.0], &[0.0, 0.0, 1.0])],
    );
    let four = graph(
        2.0,
        2.0,
        4,
        4,
        &[
            (&[1.0, 0.0, -2.0, 0.0, 1.0], &[1.0]),
            (&[1.0], &[1.0, 0.0, -2.0, 0.0, 1.0]),
        ],
    );
    type Case<'a> = (&'a str, &'a (Surface, Extent2d), Vec<[f64; 3]>);
    let cases: [Case<'_>; 2] = [
        ("apex", &apex, vec![[0.0; 3]]),
        (
            "four zeros",
            &four,
            vec![
                [1.0, 1.0, 0.0],
                [1.0, -1.0, 0.0],
                [-1.0, 1.0, 0.0],
                [-1.0, -1.0, 0.0],
            ],
        ),
    ];
    for (name, g, want) in cases {
        for swapped in [false, true] {
            let got = if swapped {
                run_general(&floor, g, tol)
            } else {
                run_general(g, &floor, tol)
            };
            let t = got.unwrap_or_else(|e| panic!("{name} {swapped}: {e:?}"));
            assert!(t.branches.is_empty(), "{name}: {t:?}");
            let got = touch_points(&t);
            assert_eq!(got.len(), want.len(), "{name}: {got:?}");
            for w in &want {
                let near = got
                    .iter()
                    .filter(|q| dist(**q, p(w[0], w[1], w[2])) < 1e-9)
                    .count();
                assert_eq!(near, 1, "{name}: {w:?} in {got:?}");
            }
        }
    }
}

/// Two contacts `2a` apart on the graph `z = (x^2 - a^2)^2 / (4 a^2) + y^2`, which is `a^2`
/// high at the middle (6e-10 here): two points of the exact intersection, `50` times the
/// coarse tolerance apart. Past the tolerance that tells them apart the answer is those two
/// points; at a tolerance the sheet stays within between them it is one touch there or a
/// refusal by name, never nothing and never a point off both surfaces.
#[test]
fn two_contacts_a_few_tolerances_apart_are_not_lost() {
    let a = 2.5e-5;
    let (l, b) = (1e-3, 1e-2);
    let a2 = a * a;
    let net = graph_net(
        l,
        b,
        4,
        2,
        &[
            (&[a2 / 4.0, 0.0, -0.5, 0.0, 1.0 / (4.0 * a2)], &[1.0]),
            (&[1.0], &[0.0, 0.0, 1.0]),
        ],
    );
    let height = |x: f64, y: f64| {
        let w = x * x - a2;
        w * w / (4.0 * a2) + y * y
    };
    let floor = floor();
    // The same sheet with a knot of multiplicity four (a C0 joint) away from the contacts.
    let knotted = net
        .insert_knot(scx_nurbs_surface::ParamAxis::U, 0.25, 4)
        .unwrap();
    for (swapped, g) in [
        (false, wrapped(net.clone())),
        (true, wrapped(net.clone())),
        (false, wrapped(knotted.clone())),
        (true, wrapped(knotted)),
    ] {
        let run = |tol| {
            if swapped {
                run_general(&floor, &g, tol)
            } else {
                run_general(&g, &floor, tol)
            }
        };
        // Told apart: both points, on the exact zeros.
        let t = run(1e-11).unwrap_or_else(|e| panic!("{swapped}: {e:?}"));
        assert!(t.branches.is_empty(), "{t:?}");
        let mut got = touch_points(&t);
        got.sort_by(|p, q| p.x.total_cmp(&q.x));
        assert_eq!(got.len(), 2, "{got:?}");
        for (q, want) in got.iter().zip([-a, a]) {
            assert!(dist(*q, p(want, 0.0, 0.0)) < 1e-9, "{q:?}");
        }
        // Not told apart: an answer is on both surfaces, within the coarse zone.
        match run(1e-6) {
            Ok(t) => {
                let got = touch_points(&t);
                assert!(t.branches.is_empty() && !got.is_empty(), "{t:?}");
                for q in got {
                    assert!(
                        q.z.abs() <= 1e-6 && (q.z - height(q.x, q.y)).abs() <= 1e-6,
                        "{q:?}"
                    );
                }
            }
            Err(SsiError::Unresolved { .. }) => {}
            Err(e) => panic!("{swapped}: {e:?}"),
        }
    }
}

/// `z = xy + e` over `[-1, 1]^2` against `z = 0`: the plane is `e` from the saddle's centre,
/// within the coarse tolerance, but they meet along the two branches of `xy = -e`, which do
/// not meet each other: no node. At a fine tolerance, two branches on both surfaces; at
/// a coarse one the same, or a refusal by name.
#[test]
fn a_saddle_a_hair_off_its_plane_has_two_branches_and_no_node() {
    let e = 1e-9;
    let saddle = graph(
        1.0,
        1.0,
        1,
        1,
        &[(&[0.0, 1.0], &[0.0, 1.0]), (&[e], &[1.0])],
    );
    let floor = floor();
    for tol in [1e-6, 1e-12] {
        for swapped in [false, true] {
            let got = if swapped {
                run_general(&floor, &saddle, tol)
            } else {
                run_general(&saddle, &floor, tol)
            };
            let t = match got {
                Ok(t) => t,
                Err(SsiError::Unresolved { .. }) if tol > 1e-9 => continue,
                Err(e) => panic!("{tol} {swapped}: {e:?}"),
            };
            assert_eq!(t.branches.len(), 2, "{tol}: {t:?}");
            assert!(
                t.nodes
                    .iter()
                    .all(|n| dist(n.point, p(0.0, 0.0, 0.0)) > 1e-5),
                "{t:?}"
            );
            for br in &t.branches {
                let ks = br.curve.knots();
                for i in 0..=64 {
                    let k = ks[0] + (ks[ks.len() - 1] - ks[0]) * f64::from(i) / 64.0;
                    let q = br.curve.point(k, scx_nurbs::Approach::Above).unwrap();
                    assert!(q[2].abs() <= 1e-8, "{q:?}: on the plane");
                    assert!((q[0] * q[1] + e).abs() <= 1e-8, "{q:?}: on the hyperbola");
                }
            }
        }
    }
}

/// `z = 1e8 x ((x - a)^2 + y^2)` over `[-l, l]^2`: its zeros are the line `x = 0` (a crossing)
/// and the isolated contact `(a, 0, 0)` beside it. Both are answered: the line as one branch
/// across the sheet, the contact as a touch.
#[test]
fn an_isolated_contact_beside_a_crossing_curve_is_retained() {
    let a = 5e-5;
    let l = 1e-3;
    let g = graph(
        l,
        l,
        3,
        2,
        &[
            (&[0.0, 1e8 * a * a, -2e8 * a, 1e8], &[1.0]),
            (&[0.0, 1e8], &[0.0, 0.0, 1.0]),
        ],
    );
    let floor = floor();
    for tol in [1e-6, 1e-12] {
        for swapped in [false, true] {
            let got = if swapped {
                run_general(&floor, &g, tol)
            } else {
                run_general(&g, &floor, tol)
            };
            let t = got.unwrap_or_else(|e| panic!("{tol} {swapped}: {e:?}"));
            assert_eq!(t.branches.len(), 1, "{t:?}");
            let br = &t.branches[0];
            let ks = br.curve.knots();
            let (k0, k1) = (ks[0], ks[ks.len() - 1]);
            for i in 0..=64 {
                let k = k0 + (k1 - k0) * f64::from(i) / 64.0;
                let q = br.curve.point(k, scx_nurbs::Approach::Above).unwrap();
                assert!(
                    q[0].abs() <= 1e-9 && q[2].abs() <= 1e-9,
                    "{q:?}: on the line x = 0"
                );
            }
            // It runs the sheet's whole width.
            let ends =
                [k0, k1].map(|k| br.curve.point(k, scx_nurbs::Approach::Above).unwrap()[1].abs());
            assert!(ends.iter().all(|y| (y - l).abs() <= 1e-9), "{ends:?}");
            let touches = touch_points(&t);
            assert_eq!(touches.len(), 1, "{touches:?}");
            assert!(dist(touches[0], p(a, 0.0, 0.0)) < 1e-9, "{touches:?}");
        }
    }
}

// ---------------------------------------------------------------- the budget, cut anywhere

#[test]
fn a_run_cut_by_the_budget_anywhere_ends_typed_and_the_whole_run_is_the_same_answer() {
    let tol = 1e-6;
    let delta = 0.5;
    let s = sphere(
        frame(
            p(0.0, 0.0, 0.0),
            v(0.3, -0.4, 0.866_025_403_784_438_6),
            v(0.0, 0.908, 0.419),
        ),
        3.0,
        Sense::Forward,
        [0.0, 1.0],
        [0.0, 1.0],
    );
    let pl = plane_side(
        frame(p(0.1, 0.2, 3.0 - delta), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-5.0, 5.0],
        [-5.0, 5.0],
    );
    let a = (nurbs_of(&s.surface, &s.extent), s.extent);
    let b = (nurbs_of(&pl.surface, &pl.extent), pl.extent);
    let mut whole = Budget::unlimited();
    let reference = trace(&a.0, &a.1, &b.0, &b.1, tol, &mut whole).unwrap();
    let used = whole.used();
    assert!(used > 16, "a run of {used} units");
    for cut in [
        0,
        1,
        used / 16,
        used / 8,
        used / 4,
        used / 2,
        3 * used / 4,
        used - 1,
    ] {
        let r = trace(&a.0, &a.1, &b.0, &b.1, tol, &mut Budget::new(cut));
        assert!(
            matches!(r, Err(SsiError::Budget(_))),
            "cut {cut} of {used}: {r:?}"
        );
    }
    for more in [used, used + 1, 2 * used] {
        let r = trace(&a.0, &a.1, &b.0, &b.1, tol, &mut Budget::new(more)).unwrap();
        assert_eq!(r, reference, "budget {more} of {used}");
    }
}

// ---------------------------------------------------------------- loops far below the usual tolerance

/// A plane `5e-15` under a unit sphere's pole cuts a circle of radius `sqrt((R - d)(R + d))`,
/// about `1e-7`: at a tolerance under its depth. The closed form answers the circle to the
/// digits the depth leaves, or leaves the pair to the general method (`General`: the loop is
/// at the closed forms' precision floor, `2^-50`); the general method traces it or refuses.
/// Whichever answers, the loop is a crossing (the pin's `CurveKind::Crossing`, #27159).
#[test]
fn a_loop_a_hair_deep_is_the_circle_of_the_exact_radius_or_left_to_the_general_method() {
    let tol = 1e-15;
    let d = 0.999_999_999_999_995_f64;
    let s = sphere_at(p(0.0, 0.0, d), 1.0);
    let pl = big_plane(p(0.0, 0.0, 0.0));
    let radius = ((1.0 - d) * (1.0 + d)).sqrt();
    let on_circle = |q: Point3| {
        let got = fmath::hypot(q.x, q.y);
        assert!(
            (got - radius).abs() <= 1e-6 * radius,
            "radius {got}, want {radius}"
        );
        assert!(q.z.abs() <= 1e-15, "{q:?}");
    };
    match lens(&s, &pl, tol).as_solved() {
        Some(Intersection::Pieces { curves, points }) => {
            assert!(points.is_empty(), "{points:?}");
            let [c] = &curves[..] else {
                panic!("{curves:?}")
            };
            assert_eq!(c.contact, Contact::Transversal);
            on_circle(c.curve.point(c.span.min()));
        }
        Some(other) => panic!("{other:?}"),
        None => {
            let got = trace(
                &s.surface,
                &s.extent,
                &nurbs_of(&pl.surface, &pl.extent),
                &pl.extent,
                tol,
                &mut Budget::new(40_000_000),
            );
            eprintln!("loop a hair deep, general: {}", describe(&got));
            match got {
                Ok(t) => {
                    assert_eq!(t.branches.len(), 1, "{} branches", t.branches.len());
                    let br = &t.branches[0];
                    assert_eq!(br.contact(), Contact::Transversal);
                    let ks = br.curve.knots();
                    for i in 0..=32 {
                        let k = ks[0] + (ks[ks.len() - 1] - ks[0]) * f64::from(i) / 32.0;
                        let q = br.curve.point(k, scx_nurbs::Approach::Above).unwrap();
                        on_circle(p(q[0], q[1], q[2] - 0.0));
                    }
                }
                Err(SsiError::Unresolved { .. } | SsiError::Uncertified { .. }) => {}
                Err(e) => panic!("{e:?}"),
            }
        }
    }
}

/// A paraboloid's apex a hair under a plane: a loop `sqrt(h)` across, where `h` is the gap.
/// At a tolerance under `h` it is traced on both surfaces, a crossing (the pin's
/// `CurveKind::Crossing`, #27159), or refused by name.
#[test]
fn a_paraboloid_apex_a_hair_under_a_plane_is_a_loop_or_a_refusal() {
    let h = 1e-14;
    let apex = graph(
        2.0,
        2.0,
        2,
        2,
        &[(&[0.0, 0.0, 1.0], &[1.0]), (&[1.0], &[0.0, 0.0, 1.0])],
    );
    let top = plane_side(
        frame(p(0.0, 0.0, h), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-1.0, 1.0],
        [-1.0, 1.0],
    );
    let top = (top.surface, top.extent);
    for swapped in [false, true] {
        let tol = 1e-15;
        let got = if swapped {
            run_general(&top, &apex, tol)
        } else {
            run_general(&apex, &top, tol)
        };
        eprintln!("apex under a plane {swapped}: {}", describe(&got));
        match got {
            Ok(t) => {
                assert_eq!(t.branches.len(), 1, "{} branches", t.branches.len());
                let br = &t.branches[0];
                assert_eq!(br.contact(), Contact::Transversal);
                let ks = br.curve.knots();
                for i in 0..=32 {
                    let k = ks[0] + (ks[ks.len() - 1] - ks[0]) * f64::from(i) / 32.0;
                    let q = br.curve.point(k, scx_nurbs::Approach::Above).unwrap();
                    assert!(
                        (fmath::hypot(q[0], q[1]) - h.sqrt()).abs() <= 1e-3 * h.sqrt(),
                        "{q:?}"
                    );
                }
            }
            Err(
                SsiError::Unresolved { .. }
                | SsiError::Uncertified { .. }
                | SsiError::Singular { .. }
                | SsiError::Untraced { .. },
            ) => {}
            Err(e) => panic!("{swapped}: {e:?}"),
        }
    }
}

fn describe(r: &Result<Traced, SsiError>) -> String {
    match r {
        Ok(t) => format!(
            "{} branches, {} nodes, touches {:?}",
            t.branches.len(),
            t.nodes.len(),
            touch_points(t)
        ),
        Err(e) => format!("refused {e:?}"),
    }
}

/// Two surfaces that do not meet, or one wholly inside the other, give no curve: the empty
/// answer is a proof.
#[test]
fn spheres_apart_and_one_inside_the_other_meet_nowhere() {
    let ball = |c: [f64; 3], r: f64| {
        let s = sphere(
            frame(
                p(c[0], c[1], c[2]),
                v(0.3, -0.4, 0.866_025_403_784_438_6),
                v(0.0, 0.908, 0.419),
            ),
            r,
            Sense::Forward,
            [0.0, 1.0],
            [0.0, 1.0],
        );
        (nurbs_of(&s.surface, &s.extent), s.extent)
    };
    let unit = ball([0.0; 3], 1.0);
    for (name, other) in [
        ("apart", ball([3.0, 0.0, 0.0], 1.0)),
        ("inside", ball([0.1, 0.0, 0.0], 0.5)),
    ] {
        for swapped in [false, true] {
            let t = if swapped {
                run_general(&other, &unit, 1e-6)
            } else {
                run_general(&unit, &other, 1e-6)
            }
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert!(t.is_empty(), "{name} {swapped}");
        }
    }
}

// ---------------------------------------------------------------- pcurves on NURBS surfaces

/// A curve on a NURBS surface off its straight iso rows has no closed-form pcurve: it is
/// refused by name, not fitted (the fit is the writer's, 63 section 4.11), even where the
/// curve lies on the surface. A line along a straight row is the affine line (PF1794).
#[test]
fn a_curve_on_a_nurbs_surface_is_refused_by_name_not_fitted() {
    let pl = plane_side(world(), [-2.0, 2.0], [-2.0, 2.0]);
    let nurbs = nurbs_of(&pl.surface, &pl.extent);
    let along =
        scx_curve::Curve::Line(scx_curve::Line::new(p(-1.0, 0.5, 0.0), v(1.0, 0.0, 0.0)).unwrap());
    let line =
        scx_curve::Curve::Line(scx_curve::Line::new(p(-1.0, -1.0, 0.0), v(1.0, 1.0, 0.0)).unwrap());
    let span = Extent1d::new(0.0, 2.0).unwrap();
    assert!(pcurve_of(&along, &nurbs, span, res_of(1e-8)).is_ok());
    // On the analytic plane it is its closed form; on the same plane as a NURBS, across the
    // rows, refused.
    assert!(pcurve_of(&line, &pl.surface, span, res_of(1e-8)).is_ok());
    match pcurve_of(&line, &nurbs, span, res_of(1e-8)) {
        Err(PcurveError::NoClosedForm { .. }) => {}
        other => panic!("{other:?}"),
    }
}

/// A plane `z = r^2` across the paraboloid `z = x^2 + y^2` is one loop of radius `r`: a
/// transversal cut, closed, in the middle of the sheet.
#[test]
fn a_plane_across_a_paraboloid_is_one_loop_of_the_exact_radius() {
    let bowl = graph(
        2.0,
        2.0,
        2,
        2,
        &[(&[0.0, 0.0, 1.0], &[1.0]), (&[1.0], &[0.0, 0.0, 1.0])],
    );
    for r in [0.5, 0.8] {
        let cut = plane_side(
            frame(p(0.0, 0.0, r * r), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
            [-3.0, 3.0],
            [-3.0, 3.0],
        );
        let cut = (cut.surface, cut.extent);
        for swapped in [false, true] {
            let t = if swapped {
                run_general(&cut, &bowl, 1e-6)
            } else {
                run_general(&bowl, &cut, 1e-6)
            }
            .unwrap_or_else(|e| panic!("r {r} {swapped}: {e:?}"));
            assert_eq!(t.branches.len(), 1, "r {r}: {} branches", t.branches.len());
            let br = &t.branches[0];
            assert_eq!(br.ends, general::Ends::Closed, "r {r}");
            assert_eq!(br.contact(), Contact::Transversal);
            let claim = br.certificate.curve.to_surfaces().mm();
            assert!(claim <= 2e-6, "r {r}: claims {claim}");
            let ks = br.curve.knots();
            for i in 0..=128 {
                let k = ks[0] + (ks[ks.len() - 1] - ks[0]) * f64::from(i) / 128.0;
                let q = br.curve.point(k, scx_nurbs::Approach::Above).unwrap();
                // The branch is a chord polyline: between its points it sags by the
                // tolerance, the certificate's claim.
                assert!(
                    (fmath::hypot(q[0], q[1]) - r).abs() <= claim,
                    "r {r}: {q:?}"
                );
                assert!((q[2] - r * r).abs() <= claim, "r {r}: {q:?}");
            }
        }
    }
}

/// Two weld beads' feet on a tube tee (PF1035-A): the main tube's wall, radius 20 about z,
/// and the branch's, radius 10 about x, each over the window the Boolean reads (to the bit).
/// Their quartic runs from `(sqrt 300, 10, 0)`, a corner of both windows where it is tangent
/// to the branch window's `v`-min side, down through `(20, 0, -10)`. At the beads' recorded
/// accuracy 0.01 and resolution 1e-5 the part inside both windows is within the
/// coincidence of that side, which is taken as the branch (a sampled answer, the pin's
/// boundary curve); at accuracy zero it is traced either way.
#[test]
fn a_tube_tees_bead_feet_meet_along_their_quartic_at_any_accuracy() {
    let a = Surface::Cylinder(
        Cylinder::new(
            Frame::new(Point3::new(0.0, 0.0, -60.0), Vec3::Z, Vec3::X).unwrap(),
            mm(20.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let b = Surface::Cylinder(
        Cylinder::new(
            Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap(),
            mm(10.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let ae = Extent2d::from_bounds(
        -1.612_373_617_865_330_7,
        37.799_983_117_238_945,
        22.857_206_318_567_222,
        60.000_000_000_000_35,
    )
    .unwrap();
    let be = Extent2d::from_bounds(
        -0.609_945_534_853_480_5,
        17.320_508_075_688_668,
        16.602_803_814_054_912,
        24.000_002_136_471_64,
    )
    .unwrap();
    let res = res_of(1e-5);
    for tol in [0.0, 0.01] {
        let acc = if tol == 0.0 {
            [Accuracy::ZERO; 2]
        } else {
            acc_of(tol)
        };
        // A certified answer at accuracy 0.01 is not had: the curve runs along the side
        // within the coincidence.
        let modes: &[bool] = if tol == 0.0 { &[false, true] } else { &[true] };
        for &sampled in modes {
            let got = if sampled {
                general::intersect_sampled(
                    &a,
                    &ae,
                    &b,
                    &be,
                    acc,
                    res,
                    mm(5e-6),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .map(|(t, _)| t)
            } else {
                general::intersect(
                    &a,
                    &ae,
                    &b,
                    &be,
                    acc,
                    res,
                    mm(5e-6),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
            }
            .unwrap_or_else(|e| panic!("{tol} {sampled}: {e:?}"));
            assert!(!got.branches.is_empty(), "{tol} {sampled}: {got:?}");
            for br in &got.branches {
                let d = br.curve.domain();
                for t in [d.min(), d.max(), 0.5 * (d.min() + d.max())] {
                    let p = br.curve.point(t, scx_nurbs::Approach::Above).unwrap();
                    assert!(
                        (fmath::hypot(p[0], p[1]) - 20.0).abs() <= 2.0 * tol + 1e-6,
                        "{tol}: {p:?}"
                    );
                    assert!(
                        (fmath::hypot(p[1], p[2]) - 10.0).abs() <= 2.0 * tol + 1e-6,
                        "{tol}: {p:?}"
                    );
                }
            }
        }
    }
}

/// Row `PF9189`: the drum of radius 2 about `z` as a net closed round it, against a rod of radius
/// 1 across it: the rod's mouth is one loop on both, whichever copy of the net's period its window
/// lies on, and over its cut, with knots a period moves exactly and with ones it rounds.
#[test]
fn a_window_on_another_copy_of_a_net_is_traced_as_at_home() {
    use scx_nurbs_surface::{NurbsSurface, ParamAxis};
    let at = |z: Vec3, x: Vec3| Frame::new(p(0.0, 0.0, 0.0), z, x).unwrap();
    let (up, out) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.2, 0.0));
    let drum = Cylinder::new(at(up, Vec3::new(1.0, 0.0, 0.0)), mm(2.0), Sense::Forward).unwrap();
    let rod = Cylinder::new(at(out, up), mm(1.0), Sense::Forward).unwrap();
    let axis = out * (1.0 / fmath::hypot(1.0, 0.2));
    let rod = (
        Surface::Cylinder(rod),
        Extent2d::from_bounds(0.0, 0.5, TAU, 4.0).unwrap(),
    );
    let turn = 2.0 * TAU;
    let mut wrong = Vec::new();
    // the net's cut, in its u from the x axis: away from the rod, or through its mouth
    for (dyadic, cut, copies) in [
        (true, -0.3 * turn, [0.0, 1.0, -1.0, 3.0].as_slice()),
        (true, 0.01 * turn, [0.0, 1.0, -1.0, 3.0].as_slice()),
        (false, -0.3 * turn, [0.0, 1.0, -1.0, 3.0].as_slice()),
        (false, 0.01 * turn, [1.0].as_slice()),
    ] {
        let e = Extent2d::from_bounds(cut, -2.0, cut + turn, 2.0).unwrap();
        let n = drum.to_nurbs(&e).unwrap();
        let kv = n.knot_vector(ParamAxis::U);
        let scale = if dyadic { 4.0 / turn } else { 1.0 };
        let (a, _) = kv.ends();
        let on = |k: f64| {
            if dyadic {
                ((k - a) * scale * 64.0).round() / 64.0
            } else {
                k
            }
        };
        let knots = kv.knots().iter().map(|&k| on(k)).collect();
        let net = NurbsSurface::new(
            scx_nurbs::KnotVector::new(kv.degree(), knots).unwrap(),
            n.knot_vector(ParamAxis::V).clone(),
            n.points().clone(),
            n.weights().cloned(),
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
        let period = net.period(ParamAxis::U).unwrap();
        let mid = net.knot_vector(ParamAxis::U).ends().0 - cut * scale;
        let s = Surface::Nurbs(Arc::new(net));
        for &k in copies {
            let c = mid + k * period;
            let eighth = period / 8.0;
            let w = Extent2d::from_bounds(c - eighth, -1.5, c + eighth, 1.5).unwrap();
            let what = format!("dyadic {dyadic}, cut {cut:.2}, copy {k}");
            let t = match run_general(&(s.clone(), w), &rod, 1e-6) {
                Ok(t) => t,
                Err(e) => {
                    wrong.push(format!("{what}: {e:?}"));
                    continue;
                }
            };
            if t.branches.len() != 1 || !t.touches.is_empty() {
                wrong.push(format!("{what}: {} branches", t.branches.len()));
            }
            for b in &t.branches {
                // Through the mouth, the cut's rows are a rounding apart.
                let why = (cut > 0.0).then_some(Withheld::Cut);
                if b.withheld() != why {
                    wrong.push(format!("{what}: claims {:?}", b.certificate.curve));
                }
                let (lo, hi) = b.curve.knot_vector().ends();
                let q = |i: u32| {
                    let x = lo + (hi - lo) * f64::from(i) / 200.0;
                    let q = b.curve.point(x, scx_nurbs::Approach::Below).unwrap();
                    Vec3::new(q[0], q[1], q[2])
                };
                if (q(0) - q(200)).length() > 1e-6 {
                    wrong.push(format!("{what}: not closed"));
                }
                let off = (0..=200)
                    .map(|i| {
                        let q = q(i);
                        let to_drum = fmath::hypot(q.x, q.y) - 2.0;
                        let to_rod = (q - axis * q.dot(axis)).length() - 1.0;
                        to_drum.abs().max(to_rod.abs())
                    })
                    .fold(0.0, f64::max);
                if off > 1e-6 {
                    wrong.push(format!("{what}: {off:e} off"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF9189`: a plane through the step a closed net makes at its cut meets it nowhere, so no
/// curve is proved there, though the net joined over the step crosses the plane either way it is
/// joined. Where the net's ends meet, the same plane meets it along one line. A plane across the
/// cut meets the net on both sides of it, whether or not the ends meet: one curve, which claims a
/// crossing on every plane across it only where the ends meet. Where they are apart it runs on
/// through the step, and claims its distance from both surfaces.
#[test]
fn a_plane_through_the_step_at_a_cut_has_no_curve() {
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    let wall = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let wall = (
        Surface::Plane(Plane::new(wall.unwrap())),
        Extent2d::from_bounds(-0.4, -0.4, 0.4, 0.4).unwrap(),
    );
    let tube = |d: f64| {
        let ring = [
            [d, 0.0],
            [1.0 + d, 0.0],
            [0.0, 1.0],
            [-1.0 - d, 0.0],
            [-d, 0.0],
        ];
        let pts = (ring.iter()).flat_map(|&[x, y]| [[x, y, -1.0], [x, y, 1.0]]);
        let knots = |k: Vec<f64>| scx_nurbs::KnotVector::new(1, k).unwrap();
        let round = knots(vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]);
        let up = knots(vec![-1.0, -1.0, 1.0, 1.0]);
        let net = NurbsSurface::new(round, up, Net::new(5, 2, pts.collect()).unwrap(), None);
        Surface::Nurbs(Arc::new(net.unwrap().with_period(ParamAxis::U).unwrap()))
    };
    let floor = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let floor = (Surface::Plane(Plane::new(floor.unwrap())), wall.1);
    for cut in [4.0, 0.0, 8.0] {
        let w = Extent2d::from_bounds(cut - 0.25, -0.5, cut + 0.25, 0.5).unwrap();
        let met = run_general(&(tube(0.0), w), &wall, 1e-6).unwrap();
        assert_eq!(met.branches.len(), 1, "{cut}");
        if let Ok(t) = run_general(&(tube(1e-10), w), &wall, 1e-6) {
            assert!(
                t.branches.is_empty(),
                "{cut}: {} branches",
                t.branches.len()
            );
        }
        for d in [0.0, 1e-10, -1e-10] {
            for flip in [false, true] {
                let what = format!("cut {cut}, step {d:e}, flip {flip}");
                let met = if flip {
                    run_general(&floor, &(tube(d), w), 1e-6)
                } else {
                    run_general(&(tube(d), w), &floor, 1e-6)
                };
                let met = met.unwrap();
                let [b] = met.branches.as_slice() else {
                    panic!("{what}: {} branches", met.branches.len());
                };
                assert_eq!(b.contact(), Contact::Transversal, "{what}");
                let claimed = matches!(b.certificate.curve, CurveBound::ToIntersection(_));
                assert_eq!(claimed, d == 0.0, "{what}");
                let why = (d != 0.0).then_some(Withheld::Cut);
                assert_eq!(b.withheld(), why, "{what}");
                let far = b.certificate.curve.to_surfaces().mm();
                assert!(far <= 1e-8, "{what}: {far:e}");
            }
        }
    }
}
