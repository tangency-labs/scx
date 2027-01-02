// Written for solidcorex. Apache-2.0.
//! The exact pcurve writer (63 §6.11): written onto every generated body (BR8) and onto
//! plane-section bodies built by hand, each finished and judged against truth by dense
//! sampling; every refusal by its cause.
//!
//! The dense judge stands in for T6 (no pcurve-agreement reference exists in the testkit):
//! at 1000 parameters per use the pcurve lifts onto its edge's curve within the zone, it
//! never jumps a period between neighbours, and on a surface with poles it neither runs
//! along a pole's line nor passes a pole inside itself (T7's `jumps`, `dog_leg`,
//! `passes_pole`).

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::redundant_closure_for_method_calls
)]

use core::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_brep::pcurve::shifted;
use scx_brep::{
    Between, Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord,
    FitCause, Given, LoopRecord, OnSurface, PcurveWriteError, RegionId, ShellId, ShellRecord,
    UseGeom, UvSide, VertexId, VertexRecord, between_samples, undecided, within_reach,
};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Circle, Circle2, Curve, Curve2, Line, Line2, OnChart};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Cert, Claim, EdgeEnd, Method, Owed, Reads, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_ssi::analytic::{Intersection, section_by_plane};
use scx_surface::{
    Aim, Closed, Cone, Cylinder, Definition, Extrusion, GapError, GapRoute, Offset, PcurveError,
    Plane, Procedural, Short, Sphere, Surface, Torus, curve_surface_gap, pcurve_gap_route,
    pcurve_of, pcurve_standing, standing_rounding,
};
use scx_testkit::bodies::{Kind, generate};
use scx_testkit::topology::{dog_leg, jumps, passes_pole};

const FWD: Sense = Sense::Forward;
const REV: Sense = Sense::Reversed;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn span(lo: f64, hi: f64) -> Extent1d {
    Extent1d::new(lo, hi).unwrap()
}

fn doc() -> Document {
    Document::default()
}

/// The surface's poles' `v`s.
fn pole_vs(s: &Surface) -> Vec<f64> {
    match s {
        Surface::Sphere(s) => s.poles().iter().map(|p| p.v).collect(),
        Surface::Cone(c) => vec![c.pole().v],
        _ => vec![],
    }
}

/// The dense judge over every use of every face of `b` with a curve edge.
fn judge(b: &Brep) {
    let zone = doc().resolution().zone().mm();
    for f in b.faces() {
        let s = f.surface();
        let dom = s.domain();
        let periods = [dom.u.period(), dom.v.period()];
        for u in f.uses() {
            let EdgeShape::Curve { curve, .. } = u.edge().shape() else {
                continue;
            };
            let UseGeom::Pcurve {
                curve: pc,
                interval,
            } = u.geom()
            else {
                panic!("a curve edge's use is a point");
            };
            // 01 §2.1: no record is an exact pcurve, a fit's record covers its distance.
            let fit = matches!(pc, Curve2::Nurbs(_));
            assert_eq!(u.bound().is_some(), fit, "face {}", f.id());
            let allowed = u.bound().map_or(1e-13, |r| r.acc.length().mm());
            assert!(allowed <= zone);
            let (lo, hi) = (interval.min(), interval.max());
            let uv: Vec<[f64; 2]> = (0..=1000)
                .map(|k| {
                    let t = lo + (hi - lo) * (f64::from(k) / 1000.0);
                    let p = pc.point(t);
                    let miss = (s.point(p) - curve.point(t)).length();
                    assert!(miss <= allowed, "face {}: lift misses by {miss}", f.id());
                    [p.x, p.y]
                })
                .collect();
            assert_eq!(jumps(&uv, periods), None, "face {}: period jump", f.id());
            for v in pole_vs(s) {
                assert_eq!(
                    dog_leg(&uv, v, 1e-9, 1e-9),
                    None,
                    "face {}: dog-leg",
                    f.id()
                );
                assert_eq!(passes_pole(&uv, v, 1e-9), None, "face {}", f.id());
            }
        }
    }
}

/// Whether two pcurves agree up to whole periods: their points over the interval differ
/// by one whole-period vector.
fn agree(a: &Curve2, b: &Curve2, iv: Extent1d, periods: [Option<f64>; 2]) -> bool {
    let d0 = a.point(iv.min()) - b.point(iv.min());
    let whole = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round() * p);
    let shift = Vec2::new(whole(d0.x, periods[0]), whole(d0.y, periods[1]));
    (0..=16).all(|k| {
        let t = iv.min() + (iv.max() - iv.min()) * (f64::from(k) / 16.0);
        let d = a.point(t) - b.point(t) - shift;
        d.x.abs().max(d.y.abs()) <= 1e-9
    })
}

/// `contains_uv` on the writer's pcurves: just left of each curve use's middle is inside
/// the face, just right is outside (the boundary tree BR4 builds from them).
fn contains_checks(b: &Brep) -> usize {
    let mut n = 0;
    for f in b.faces() {
        let Some(bx) = f.uv_box() else { continue };
        let (w, h) = (
            bx.x_interval().max() - bx.x_interval().min(),
            bx.y_interval().max() - bx.y_interval().min(),
        );
        let size = w.max(h);
        let dom = f.surface().domain();
        let wraps = [(dom.u.period(), w), (dom.v.period(), h)]
            .iter()
            .any(|&(p, x)| p.is_some_and(|p| x >= p * (1.0 - 1e-9)));
        for u in f.uses() {
            if !matches!(u.edge().shape(), EdgeShape::Curve { .. }) {
                continue;
            }
            let UseGeom::Pcurve {
                curve: pc,
                interval,
            } = u.geom()
            else {
                continue;
            };
            let (lo, hi) = (interval.min(), interval.max());
            let (m, h) = (0.5 * (lo + hi), 1e-3 * (hi - lo));
            let mut t = pc.point(m + h) - pc.point(m - h);
            if u.sense() == REV {
                t = -t;
            }
            let left = Vec2::new(-t.y, t.x) * (1e-3 * size / t.length());
            let p = pc.point(m);
            assert_eq!(
                f.contains_uv(p + left),
                Some(UvSide::Inside),
                "face {}",
                f.id()
            );
            if wraps {
                continue;
            }
            let out = f.contains_uv(p - left);
            // The far side of a face's edge is outside, unless the face wraps a whole
            // period: then it is the face again, in the next window (skipped above).
            assert!(
                matches!(out, Some(UvSide::Outside)),
                "face {} ({:?}) use {}: right of a use is {out:?}",
                f.id(),
                f.surface(),
                u.position()
            );
            n += 1;
        }
    }
    n
}

/// Every generated body: each face rewritten by the writer agrees with the generator's
/// pcurves up to whole periods (here exactly: the same rules), finishes, and passes the
/// dense judge and `contains_uv`.
#[test]
fn writes_every_generated_body() {
    let mut uses = 0;
    let mut checked = 0;
    for kind in Kind::ALL {
        for seed in 0..5 {
            for size in 1..=4 {
                let g = generate(kind, seed, size).unwrap();
                let mut d = g.draft.clone();
                let faces: Vec<FaceId> = d.faces().map(|f| f.id()).collect();
                for &f in &faces {
                    d.write_pcurves(f, &doc()).unwrap();
                }
                for &f in &faces {
                    let (was, now) = (g.draft.face(f).unwrap(), d.face(f).unwrap());
                    let dom = now.surface().domain();
                    let periods = [dom.u.period(), dom.v.period()];
                    for (a, b) in was.uses().zip(now.uses()) {
                        uses += 1;
                        match (a.geom(), b.geom()) {
                            (
                                UseGeom::Pcurve { curve: x, interval },
                                UseGeom::Pcurve { curve: y, .. },
                            ) => assert!(
                                x == y || agree(x, y, *interval, periods),
                                "{} seed {seed} size {size} face {f}",
                                kind.name()
                            ),
                            (x, y) => assert_eq!(x, y),
                        }
                    }
                }
                let (b, _) = d
                    .finish(&doc())
                    .unwrap_or_else(|e| panic!("{} {seed} {size}: {}", kind.name(), e.cause));
                judge(&b);
                if seed < 2 {
                    checked += contains_checks(&b);
                }
            }
        }
    }
    assert!(
        uses > 1000 && checked > 100,
        "{uses} uses, {checked} contains checks"
    );
}

/// Writing a face's loops together is writing each alone and placing them: the same
/// records, so a caller that wrote each loop alone (to sort cycles into faces) need not
/// write them again.
#[test]
fn loops_written_alone_and_placed_are_the_loops_written_together() {
    let mut faces = 0;
    for kind in Kind::ALL {
        for seed in 0..3 {
            for size in 1..=3 {
                let g = generate(kind, seed, size).unwrap();
                for f in g.draft.faces() {
                    let loops: Vec<Vec<(EdgeId, Sense)>> = f
                        .record()
                        .loops
                        .iter()
                        .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
                        .collect();
                    let together = g.draft.exact_loops(f.surface(), &loops, &doc());
                    let alone: Result<Vec<_>, _> = loops
                        .iter()
                        .map(|l| g.draft.exact_loop(f.surface(), l, &doc()))
                        .collect();
                    let placed = alone.and_then(|a| scx_brep::pcurve::placed(f.surface(), a));
                    assert_eq!(together, placed, "{} seed {seed} size {size}", kind.name());
                    faces += usize::from(loops.len() > 1);
                }
            }
        }
    }
    assert!(faces > 10, "{faces} faces of several loops");
}

/// A draft with the outside's shell and a solid's.
fn solid() -> (Draft, [ShellId; 2]) {
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let r = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(r)).unwrap();
    (d, [outer, inner])
}

fn vertex(d: &mut Draft, p: Point3) -> VertexId {
    d.add_vertex(VertexRecord::new(p)).unwrap()
}

fn edge(d: &mut Draft, c: Curve, iv: Extent1d, ends: [VertexId; 2]) -> EdgeId {
    d.add_edge(EdgeGeom::new(
        EdgeShape::Curve {
            curve: c,
            interval: iv,
        },
        ends,
    ))
    .unwrap()
}

fn face(
    d: &mut Draft,
    s: Surface,
    sides: [ShellId; 2],
    loops: &[Vec<(EdgeId, Sense)>],
) -> Result<FaceId, PcurveWriteError> {
    let records = d.exact_loops(&s, loops, &doc())?;
    Ok(d.add_face(FaceRecord::new(s, sides, records)).unwrap())
}

/// The one curve of a plane section from SS5's `section_by_plane`.
fn section(s: &Surface, plane: &Plane) -> (Curve, Extent1d) {
    let big = Extent2d::from_intervals(span(-100.0, 100.0), span(-100.0, 100.0));
    let se = if let Surface::Plane(_) = s {
        big
    } else {
        let d = s.domain();
        let u =
            d.u.period()
                .map_or_else(|| span(-100.0, 100.0), |p| span(0.0, p));
        let v = match d.v.period() {
            Some(p) => span(0.0, p),
            None => match s {
                Surface::Sphere(_) => span(0.0, 1.0),
                _ => span(-100.0, 100.0),
            },
        };
        Extent2d::from_intervals(u, v)
    };
    let Closed::Solved(Intersection::Pieces { curves, .. }) =
        section_by_plane(s, &se, plane, &big, Resolution::new(mm(1e-9)).unwrap())
    else {
        panic!("no section");
    };
    assert_eq!(curves.len(), 1);
    let c = curves.into_iter().next().unwrap();
    (c.curve, c.span)
}

/// Whether `c` runs counter-clockwise about `z` through `o` at `t`.
fn ccw(c: &Curve, t: f64, o: Point3, z: Vec3) -> bool {
    let (p, q) = (c.point(t), c.point(t + 1e-4));
    (p - o).cross(q - p).dot(z) > 0.0
}

/// A cylinder cut by the plane `z = 0` below and an oblique plane above: the top edge is
/// SS5's ellipse, whose pcurve on the wall is an `AngleWave2` and on the cap an `Ellipse2`.
fn oblique_cylinder(frame: Frame, r: f64, h: f64, k: f64) -> Draft {
    let (mut d, sides) = solid();
    let (o, x, z) = (frame.origin(), *frame.x(), *frame.z());
    let cyl = Surface::Cylinder(Cylinder::new(frame, mm(r), FWD).unwrap());
    let top = Plane::new(Frame::new(o + z * h, z - x * k, x).unwrap());
    let (ell, iv) = section(&cyl, &top);
    // The wall's loop runs the top edge clockwise about `z`, the cap's counter-clockwise.
    let up = ccw(&ell, iv.min(), o, z);
    let (wall_top, cap_top) = if up { (REV, FWD) } else { (FWD, REV) };
    let (a, b) = (iv.min(), iv.max());
    let pt = ell.point(a);
    let radial = {
        let w = pt - o;
        let w = w - z * w.dot(z);
        w * (1.0 / w.length())
    };
    let bot = o + radial * r;
    let (vb, vt) = (vertex(&mut d, bot), vertex(&mut d, pt));
    let circle = Curve::Circle(Circle::new(Frame::new(o, z, radial).unwrap(), mm(r), FWD).unwrap());
    let ec = edge(&mut d, circle, span(0.0, TAU), [vb, vb]);
    let et = edge(&mut d, ell, span(a, b), [vt, vt]);
    let seam = Curve::Line(Line::new(bot, pt - bot).unwrap());
    let es = edge(&mut d, seam, span(0.0, 1.0), [vb, vt]);
    face(
        &mut d,
        cyl,
        sides,
        &[vec![(ec, FWD), (es, FWD), (et, wall_top), (es, REV)]],
    )
    .unwrap();
    let bottom = Surface::Plane(Plane::new(Frame::new(o, -z, radial).unwrap()));
    face(&mut d, bottom, sides, &[vec![(ec, REV)]]).unwrap();
    face(&mut d, Surface::Plane(top), sides, &[vec![(et, cap_top)]]).unwrap();
    d
}

fn frames() -> Vec<Frame> {
    vec![
        Frame::WORLD,
        Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.3, 0.4, 1.0),
            Vec3::new(1.0, 0.0, -0.2),
        )
        .unwrap(),
        Frame::new(
            Point3::new(-3.0, 4.0, 2.0),
            Vec3::new(-1.0, 0.2, 0.1),
            Vec3::new(0.0, 1.0, 0.3),
        )
        .unwrap(),
    ]
}

#[test]
fn writes_an_oblique_cylinder_section() {
    for frame in frames() {
        for (r, h, k) in [(1.0, 3.0, 0.5), (2.5, 4.0, -1.2), (0.7, 1.0, 0.0)] {
            let d = oblique_cylinder(frame, r, h, k);
            let wall = d.faces().next().unwrap();
            let kinds: Vec<&str> = wall
                .uses()
                .map(|u| match u.geom() {
                    UseGeom::Pcurve {
                        curve: Curve2::AngleWave(_),
                        ..
                    } => "wave",
                    UseGeom::Pcurve {
                        curve: Curve2::AngleLine(_),
                        ..
                    } => "angle",
                    UseGeom::Pcurve {
                        curve: Curve2::Line(_),
                        ..
                    } => "line",
                    _ => "other",
                })
                .collect();
            // A level top (k = 0) is a parallel: SS5 gives a circle, an `AngleLine2`.
            let top = if k == 0.0 { "angle" } else { "wave" };
            assert_eq!(kinds, ["angle", "line", top, "line"]);
            let (b, _) = d.finish(&doc()).unwrap_or_else(|e| panic!("{}", e.cause));
            judge(&b);
            contains_checks_wall_free(&b);
        }
    }
}

/// `contains_uv` on the caps only: the wall wraps a whole period, so the far side of its
/// seam is the wall again.
fn contains_checks_wall_free(b: &Brep) {
    for f in b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
    {
        let bx = f.uv_box().unwrap();
        let c = Point2::new(
            0.5 * (bx.x_interval().min() + bx.x_interval().max()),
            0.5 * (bx.y_interval().min() + bx.y_interval().max()),
        );
        assert_eq!(f.contains_uv(c), Some(UvSide::Inside));
        let far = Point2::new(bx.x_interval().max() + 1.0, c.y);
        assert_eq!(f.contains_uv(far), Some(UvSide::Outside));
    }
}

/// A spherical cap above the plane `z = c`: SS5's parallel, a seam meridian up to the
/// north pole, the pole's collapsed edge (a whole-turn segment) and the seam back down;
/// and the planar disk under it.
fn cap(frame: Frame, r: f64, c: f64) -> Draft {
    let (mut d, sides) = solid();
    let (o, z) = (frame.origin(), *frame.z());
    let sphere = Surface::Sphere(Sphere::new(frame, mm(r), FWD).unwrap());
    let cut = Plane::new(Frame::new(o + z * c, z, *frame.x()).unwrap());
    let (par, iv) = section(&sphere, &cut);
    let up = ccw(&par, iv.min(), o, z);
    let (cap_par, disk_par) = if up { (FWD, REV) } else { (REV, FWD) };
    let (a, b) = (iv.min(), iv.max());
    let pa = par.point(a);
    let w = pa - o - z * c;
    let radial = w * (1.0 / w.length());
    let lat = fmath::asin(c / r);
    let north = o + z * r;
    let (va, vn) = (vertex(&mut d, pa), vertex(&mut d, north));
    let ep = edge(&mut d, par, span(a, b), [va, va]);
    // The meridian through `pa`: t the latitude, x radial, y up.
    let mer = Curve::Circle(
        Circle::new(Frame::new(o, radial.cross(z), radial).unwrap(), mm(r), FWD).unwrap(),
    );
    let em = edge(&mut d, mer, span(lat, FRAC_PI_2), [va, vn]);
    let en = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [vn, vn]))
        .unwrap();
    face(
        &mut d,
        sphere,
        sides,
        &[vec![(ep, cap_par), (em, FWD), (en, FWD), (em, REV)]],
    )
    .unwrap();
    let disk = Surface::Plane(Plane::new(Frame::new(o + z * c, -z, radial).unwrap()));
    face(&mut d, disk, sides, &[vec![(ep, disk_par)]]).unwrap();
    d
}

#[test]
fn writes_a_spherical_cap_with_a_whole_turn_pole() {
    for frame in frames() {
        for (r, c) in [(1.0, 0.3), (2.0, -1.5), (0.5, 0.0)] {
            let d = cap(frame, r, c);
            let s = d.faces().next().unwrap();
            let period = s.surface().domain().u.period().unwrap();
            let pole = s.uses().nth(2).unwrap();
            let UseGeom::Pcurve {
                curve: Curve2::Line(l),
                ..
            } = pole.geom()
            else {
                panic!("pole segment");
            };
            // The face lies below the north pole: the segment runs a whole turn toward -u.
            assert!((l.direction().x + period).abs() <= 1e-12 * period);
            assert_eq!(l.direction().y, 0.0);
            let (b, _) = d.finish(&doc()).unwrap_or_else(|e| panic!("{}", e.cause));
            judge(&b);
            contains_checks_wall_free(&b);
        }
    }
}

/// A ball-like net turned whole, `around` its turned axis: the profile's quadratic
/// `(0, -1), (2, 0), (0, 1)` in radius and height, so both sides across the turn are points.
fn turned_net(around: ParamAxis) -> Arc<NurbsSurface<3>> {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, w),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, w),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, w),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, w),
        (1.0, 0.0, 1.0),
    ];
    let profile = [(0.0, -1.0), (2.0, 0.0), (0.0, 1.0)];
    let turn = KnotVector::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
    )
    .unwrap();
    let up = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let at = |(x, y, w): (f64, f64, f64), (r, z): (f64, f64)| ([r * x, r * y, z], w);
    let (u, v, rows, cols, all): (_, _, _, _, Vec<_>) = match around {
        ParamAxis::U => (
            turn,
            up,
            9,
            3,
            ring.iter()
                .flat_map(|&c| profile.iter().map(move |&p| at(c, p)))
                .collect(),
        ),
        ParamAxis::V => (
            up,
            turn,
            3,
            9,
            profile
                .iter()
                .flat_map(|&p| ring.iter().map(move |&c| at(c, p)))
                .collect(),
        ),
    };
    let (points, weights): (Vec<_>, Vec<_>) = all.into_iter().unzip();
    Arc::new(
        NurbsSurface::new(
            u,
            v,
            Net::new(rows, cols, points).unwrap(),
            Some(Net::new(rows, cols, weights).unwrap()),
        )
        .unwrap(),
    )
}

/// The face of a whole turned net with its period, bounded by its seam up and back down and
/// a collapsed edge at each pole, gets the rectangle of its domain, the pole's sides as whole
/// turns, whichever axis the turn is. The same net with no period, closed across its seam, gets
/// the same rectangle (PF2718).
#[test]
fn a_turned_nets_poles_are_whole_turns_on_either_axis() {
    for around in [ParamAxis::U, ParamAxis::V] {
        let (own, open) = (Extent1d::new(0.0, 4.0).unwrap(), turned_net(around));
        let net = open.clone().with_smooth_periods();
        assert_eq!(net.period(around), Some(4.0));
        let (mut d, mut sides) = solid();
        // The net's normal is out of the ball where the turn is `u`, into it where it is `v`.
        if around == ParamAxis::V {
            sides.reverse();
        }
        let (s, n) = (
            vertex(&mut d, Point3::new(0.0, 0.0, -1.0)),
            vertex(&mut d, Point3::new(0.0, 0.0, 1.0)),
        );
        let seam = net.iso(around, 0.0).unwrap();
        let e = edge(&mut d, Curve::Nurbs(Arc::new(seam)), span(0.0, 1.0), [s, n]);
        let [es, en] = [s, n].map(|v| {
            d.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
                .unwrap()
        });
        let uses = vec![(e, FWD), (en, FWD), (e, REV), (es, REV)];
        // With no period the net still closes across its seam: each seam use takes the copy
        // its loop stands at, as by a whole turn (PF2718).
        let got = d
            .exact_loops(&Surface::Nurbs(open), std::slice::from_ref(&uses), &doc())
            .unwrap();
        let ends_of = |sense: Sense, geom: &UseGeom| {
            let UseGeom::Pcurve { curve, interval } = geom else {
                panic!("{geom:?}");
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            if sense == FWD { [a, b] } else { [b, a] }
        };
        // The seam up on one copy and back down on the other, a whole turn apart (the poles'
        // uses are points here; the face's writer turns them into whole turns).
        let seam = |k: usize| {
            let u = &got[0].uses[k];
            let [a, b] = ends_of(u.sense, &u.geom);
            if around == ParamAxis::U {
                [a.x, b.x]
            } else {
                [a.y, b.y]
            }
        };
        let (up, down) = (seam(0), seam(2));
        assert!(up[0] == up[1] && down[0] == down[1], "{up:?} {down:?}");
        assert_eq!((up[0] - down[0]).abs(), 4.0, "{up:?} {down:?}");

        let f = face(&mut d, Surface::Nurbs(net), sides, &[uses]).unwrap();
        let ends: Vec<[Point2; 2]> = d
            .face(f)
            .unwrap()
            .uses()
            .map(|u| ends_of(u.sense(), u.geom()))
            .collect();
        let mut area = 0.0;
        for (k, &[a, b]) in ends.iter().enumerate() {
            assert!((b - ends[(k + 1) % 4][0]).length() <= 1e-12, "{ends:?}");
            area += 0.5 * (a.x * b.y - a.y * b.x);
            // On the net's own knots, not the copy below that the pole's turn leads to.
            let turned = if around == ParamAxis::U { a.x } else { a.y };
            assert!(own.min() <= turned && turned <= own.max(), "{ends:?}");
        }
        // The whole domain, four by one, on the loop's left.
        assert!((area - 4.0).abs() <= 1e-12, "{around:?}: {area} {ends:?}");
        let (b, _) = d.finish(&doc()).unwrap_or_else(|e| panic!("{}", e.cause));
        judge(&b);
    }
}

/// A pole edge used in reverse gets its segment reversed: the same segment, run the
/// other way over `[0, 1]`.
#[test]
fn a_reversed_pole_use_runs_its_segment_backward() {
    let g = generate(Kind::Sphere, 3, 3).unwrap();
    let mut d = g.draft.clone();
    let f = d.faces().next().unwrap().id();
    let fwd = d.face(f).unwrap().record().clone();
    let loops: Vec<Vec<(EdgeId, Sense)>> = fwd
        .loops
        .iter()
        .map(|l| {
            l.uses
                .iter()
                .map(|u| {
                    let collapsed =
                        matches!(d.edge(u.edge).unwrap().shape(), Some(EdgeShape::Collapsed));
                    (u.edge, if collapsed { REV } else { u.sense })
                })
                .collect()
        })
        .collect();
    let rev = d.exact_loops(&fwd.surface, &loops, &doc()).unwrap();
    for (a, b) in fwd.loops[0].uses.iter().zip(&rev[0].uses) {
        let (UseGeom::Pcurve { curve: x, .. }, UseGeom::Pcurve { curve: y, .. }) =
            (&a.geom, &b.geom)
        else {
            panic!()
        };
        if a.sense == b.sense {
            assert_eq!(x, y);
        } else {
            let d0 = x.point(0.0) - y.point(1.0);
            let d1 = x.point(1.0) - y.point(0.0);
            assert!(d0.length().max(d1.length()) <= 1e-12, "{x:?} {y:?}");
        }
    }
    // Written into the face (its fins re-sensed with it), the body still finishes.
    d.edit_face(f, |r| r.loops = rev).unwrap();
    let (b, _) = d.finish(&doc()).unwrap_or_else(|e| panic!("{}", e.cause));
    judge(&b);
}

/// What the writer refuses, by cause.
#[test]
fn refusals_by_cause() {
    let f = frames()[1];
    let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
    let sphere = Surface::Sphere(Sphere::new(f, mm(1.0), FWD).unwrap());
    let cone = Surface::Cone(Cone::new(f, mm(1.0), 0.4, FWD).unwrap());
    let (mut d, _) = solid();
    let doc = doc();
    let err =
        |d: &Draft, s: &Surface, l: Vec<(EdgeId, Sense)>| d.exact_loops(s, &[l], &doc).unwrap_err();

    // An oblique section of a sphere and one of a cone (SS5 gives an ellipse) have no
    // closed-form pcurve but one through the surface's chart (73 SM1). Each goes round the
    // axis, so alone it winds and needs a seam, as a parallel does.
    let tilted = Plane::new(Frame::new(o + z * 0.2, z + x * 0.7, y).unwrap());
    let (c, iv) = section(&sphere, &tilted);
    let tilted = Plane::new(Frame::new(o + z * 2.0, z + x * 0.3, y).unwrap());
    let (k, kv) = section(&cone, &tilted);
    assert!(matches!(k, Curve::Ellipse(_)));
    for (s, c, iv) in [(&sphere, c, iv), (&cone, k, kv)] {
        let pc = pcurve_of(&c, s, iv, doc.resolution());
        assert!(matches!(pc, Ok(Curve2::OnChart(_))), "{pc:?}");
        let v = vertex(&mut d, c.point(iv.min()));
        let e = edge(&mut d, c, iv, [v, v]);
        assert_eq!(
            err(&d, s, vec![(e, FWD)]),
            PcurveWriteError::Winds { lp: 0 }
        );
    }

    // A NURBS surface has no chart: a circle on a plane given as NURBS needs a fit.
    let flat = Plane::new(f)
        .to_nurbs(&Extent2d::from_intervals(span(-2.0, 2.0), span(-2.0, 2.0)))
        .unwrap();
    let flat = Surface::Nurbs(flat.into());
    let ring = Curve::Circle(Circle::new(f, mm(1.0), FWD).unwrap());
    let v = vertex(&mut d, ring.point(0.0));
    let e = edge(&mut d, ring, span(0.0, TAU), [v, v]);
    let got = err(&d, &flat, vec![(e, FWD)]);
    assert_eq!(got, PcurveWriteError::NeedsFit { edge: e });
    assert_eq!(
        (got.kind(), got.name()),
        (ErrorKind::Unsupported, "pcurve_needs_fit")
    );

    // A circle off the sphere is refused, not fitted.
    let off = Curve::Circle(Circle::new(Frame::new(o, z, x).unwrap(), mm(1.5), FWD).unwrap());
    let v = vertex(&mut d, off.point(0.0));
    let e = edge(&mut d, off, span(0.0, TAU), [v, v]);
    let got = err(&d, &sphere, vec![(e, FWD)]);
    assert!(matches!(got, PcurveWriteError::OffSurface { edge, .. } if edge == e));
    assert_eq!(
        (got.kind(), got.name()),
        (ErrorKind::Refused, "pcurve_off_surface")
    );

    // An edge that leaves the plane is refused even when its first sample past the
    // tolerance is within the edge's reach: the split takes the largest miss (FU1). Here
    // the first miss past half the zone is 0.75 zone, the last 6 zones.
    let zone = doc.resolution().zone().mm();
    let plane = Surface::Plane(Plane::new(f));
    let leaving = Curve::Line(Line::new(o, x + z * (6.0 * zone)).unwrap());
    let (a, b) = (
        vertex(&mut d, leaving.point(0.0)),
        vertex(&mut d, leaving.point(1.0)),
    );
    let e = edge(&mut d, leaving, span(0.0, 1.0), [a, b]);
    let got = err(&d, &plane, vec![(e, FWD)]);
    assert!(
        matches!(got, PcurveWriteError::OffSurface { edge, at, miss }
            if edge == e && at == 1.0 && miss > 5.0 * zone),
        "{got:?}"
    );

    // A meridian across the north pole: split it there.
    let mer = Curve::Circle(Circle::new(Frame::new(o, -y, x).unwrap(), mm(1.0), FWD).unwrap());
    let (a, b) = (
        vertex(&mut d, mer.point(1.0)),
        vertex(&mut d, mer.point(2.0)),
    );
    let e = edge(&mut d, mer.clone(), span(1.0, 2.0), [a, b]);
    let got = err(&d, &sphere, vec![(e, FWD)]);
    assert!(matches!(got, PcurveWriteError::CrossesPole { edge, .. } if edge == e));

    // A parallel alone winds round the sphere: it needs a seam.
    let par = Curve::Circle(
        Circle::new(
            Frame::new(o + z * 0.5, z, x).unwrap(),
            mm(0.75f64.sqrt()),
            FWD,
        )
        .unwrap(),
    );
    let v = vertex(&mut d, par.point(0.0));
    let e = edge(&mut d, par, span(0.0, TAU), [v, v]);
    assert_eq!(
        err(&d, &sphere, vec![(e, FWD)]),
        PcurveWriteError::Winds { lp: 0 }
    );

    // A lune with no pole edges meets itself across the pole's line.
    let (s, n) = (vertex(&mut d, o - z), vertex(&mut d, o + z));
    let m0 = edge(&mut d, mer_at(f, 0.3), span(-FRAC_PI_2, FRAC_PI_2), [s, n]);
    let m1 = edge(&mut d, mer_at(f, 1.1), span(-FRAC_PI_2, FRAC_PI_2), [s, n]);
    let got = err(&d, &sphere, vec![(m1, FWD), (m0, REV)]);
    assert_eq!(
        got,
        PcurveWriteError::PoleNeedsEdge {
            lp: 0,
            at: 1,
            line: None
        }
    );
    assert_eq!(got.name(), "pcurve_pole_needs_edge");

    // The same lune with a collapsed edge at its north vertex, written five zones off the
    // pole (past the edge's and the vertex's reach): the edge is a point there, so the
    // loop does not turn along the pole's line, and the joint after it is refused as one
    // beside a collapsed edge off its pole, which another collapsed edge would not turn
    // either (rows PF2909, PF2928), not as one that needs an edge.
    let off = vertex(&mut d, o + z + x * (5.0 * zone));
    let k0 = edge(
        &mut d,
        mer_at(f, 0.3),
        span(-FRAC_PI_2, FRAC_PI_2),
        [s, off],
    );
    let k1 = edge(
        &mut d,
        mer_at(f, 1.1),
        span(-FRAC_PI_2, FRAC_PI_2),
        [s, off],
    );
    let at_off = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [off, off]))
        .unwrap();
    let got = err(&d, &sphere, vec![(k1, FWD), (at_off, FWD), (k0, REV)]);
    assert_eq!(got, PcurveWriteError::PoleEdgeOffPole { lp: 0, at: 2 });
    assert_eq!(
        (got.kind(), got.name()),
        (ErrorKind::Refused, "pcurve_pole_edge_off_pole")
    );

    // Two edges that do not meet.
    let l0 = edge(
        &mut d,
        Curve::Line(Line::new(o, x).unwrap()),
        span(0.0, 1.0),
        [s, n],
    );
    let l1 = edge(
        &mut d,
        Curve::Line(Line::new(o + y, x).unwrap()),
        span(0.0, 1.0),
        [n, s],
    );
    let plane = Surface::Plane(Plane::new(f));
    let got = err(&d, &plane, vec![(l0, FWD), (l1, FWD)]);
    assert!(matches!(
        got,
        PcurveWriteError::LoopOpen { lp: 0, at: 1, .. }
    ));

    // A loop of a collapsed edge alone, and two in a row.
    let c0 = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [n, n]))
        .unwrap();
    let c1 = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [n, n]))
        .unwrap();
    assert_eq!(
        err(&d, &sphere, vec![(c0, FWD)]),
        PcurveWriteError::NoCurveUse { lp: 0 }
    );
    // Two pole uses in a row (a face whose seam crosses its pole, research 80 `OF11`)
    // share the turn to the next meridian evenly, end to end.
    let c2 = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [s, s]))
        .unwrap();
    let lps = d
        .exact_loops(
            &sphere,
            &[vec![(m1, FWD), (c0, FWD), (c1, FWD), (m0, REV), (c2, FWD)]],
            &doc,
        )
        .unwrap();
    let ends = |k: usize| match &lps[0].uses[k].geom {
        UseGeom::Pcurve { curve, interval } => {
            [curve.point(interval.min()), curve.point(interval.max())]
        }
        UseGeom::Point(q) => [*q, *q],
    };
    let ([a0, a1], [b0, b1]) = (ends(1), ends(2));
    assert!((a1 - b0).length() <= 1e-12);
    assert!(((a1.x - a0.x) - (b1.x - b0.x)).abs() <= 1e-12);
    assert!((a1.x - a0.x).abs() > 1e-3);

    // A pending edge, a missing edge and a missing face.
    let p = d.add_edge_pending([s, n]).unwrap();
    assert_eq!(
        err(&d, &sphere, vec![(p, FWD)]),
        PcurveWriteError::Pending { edge: p }
    );
    let gone = EdgeId::from_raw(10_000);
    assert_eq!(err(&d, &sphere, vec![(gone, FWD)]).name(), "absent");
    assert_eq!(
        d.write_pcurves(FaceId::from_raw(10_000), &doc)
            .unwrap_err()
            .name(),
        "absent"
    );
}

/// The meridian of `f`'s unit sphere at azimuth `a`, from the south pole at `-pi/2`.
fn mer_at(f: Frame, a: f64) -> Curve {
    let (x, y, z) = (*f.x(), *f.y(), *f.z());
    let radial = x * fmath::cos(a) + y * fmath::sin(a);
    Curve::Circle(
        Circle::new(
            Frame::new(f.origin(), radial.cross(z), radial).unwrap(),
            mm(1.0),
            FWD,
        )
        .unwrap(),
    )
}

/// An ellipse on a plane keeps its kind: an `Ellipse2`.
#[test]
fn a_plane_cap_of_a_section_is_an_ellipse() {
    let d = oblique_cylinder(Frame::WORLD, 1.0, 2.0, 0.6);
    let top = d.faces().nth(2).unwrap();
    assert!(matches!(
        top.uses().next().unwrap().geom(),
        UseGeom::Pcurve {
            curve: Curve2::Ellipse(_),
            ..
        }
    ));
}

/// A failed write leaves the face as it was.
#[test]
fn a_refused_write_changes_nothing() {
    let g = generate(Kind::Cylinder, 2, 3).unwrap();
    let mut d = g.draft.clone();
    let f = d.faces().next().unwrap().id();
    let before = d.face(f).unwrap().record().clone();
    // Give one of its edges a curve off its surface.
    let e = before.loops[0].uses[0].edge;
    let far = Curve::Line(Line::new(Point3::new(100.0, 0.0, 0.0), Vec3::X).unwrap());
    d.edge_mut(e).unwrap().shape = EdgeShape::Curve {
        curve: far,
        interval: span(0.0, 1.0),
    };
    assert!(d.write_pcurves(f, &doc()).is_err());
    assert_eq!(d.face(f).unwrap().record().loops, before.loops);
}

/// The fitting writer (BR9, research 77 FT6): a spherical cap's disk given as a NURBS
/// plane has no exact pcurve for its circle; written fitting, the circle's use gets a
/// B-spline within D10's aim, certified, and the body finishes and passes the dense judge.
#[test]
fn the_fitting_writer_fits_a_circle_on_a_nurbs_disk() {
    let zone = doc().resolution().zone().mm();
    for frame in frames() {
        let mut d = cap(frame, 1.0, 0.3);
        let disk = d.faces().nth(1).unwrap().id();
        let flat = d
            .face(disk)
            .unwrap()
            .surface()
            .to_nurbs(&Extent2d::from_intervals(span(-2.0, 2.0), span(-2.0, 2.0)))
            .unwrap();
        d.edit_face(disk, |r| r.surface = Surface::Nurbs(flat.into()))
            .unwrap();
        assert!(matches!(
            d.write_pcurves(disk, &doc()),
            Err(PcurveWriteError::NeedsFit { .. })
        ));
        let fitted = d
            .write_pcurves_fitting(
                disk,
                &doc(),
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        assert_eq!(fitted.len(), 1);
        let f = fitted[0];
        assert!(
            f.proved && f.bound <= zone / 2.0 && f.raise.is_none(),
            "{f:?}"
        );
        assert!(f.fits >= 1);
        let (b, _) = d.finish(&doc()).unwrap_or_else(|e| panic!("{}", e.cause));
        judge(&b);
    }
}

/// Fast mode (research 99, PF2481): the same circle written fitting under `Proofs::Defer`
/// takes the same route, but a span seen within half the aim states twice what was seen and
/// skips its proof. The use's bound is recorded `Deferred { PcurveEdgeGap }`, the writer
/// hands the check no proof of it (`fitted_loops_proved`), `op::deferred` lists the edge,
/// and the check proves the use itself: the body finishes and passes the dense judge, its
/// pcurve within the aim of the circle by truth (the dense judge's samples).
#[test]
fn a_fit_under_defer_records_its_gap_deferred_and_proves_nothing() {
    use scx_brep::op::{Proofs, deferred};
    let zone = doc().resolution().zone().mm();
    for frame in frames() {
        let mut d = cap(frame, 1.0, 0.3);
        let disk = d.faces().nth(1).unwrap().id();
        let flat = d
            .face(disk)
            .unwrap()
            .surface()
            .to_nurbs(&Extent2d::from_intervals(span(-2.0, 2.0), span(-2.0, 2.0)))
            .unwrap();
        d.edit_face(disk, |r| r.surface = Surface::Nurbs(flat.into()))
            .unwrap();
        let surface = d.face(disk).unwrap().surface().clone();
        let loops: Vec<Vec<(EdgeId, Sense)>> = d
            .face(disk)
            .unwrap()
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        let written = |proofs| {
            d.fitted_loops_proved(
                &surface,
                &loops,
                &[],
                &std::collections::BTreeMap::new(),
                &[],
                &doc(),
                proofs,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        let (proved, fast) = (written(Proofs::Prove), written(Proofs::Defer));
        assert_eq!((proved.fitted.len(), fast.fitted.len()), (1, 1));
        let (p, f) = (proved.fitted[0], fast.fitted[0]);
        assert!(p.proved && !p.deferred && p.raise.is_none(), "{p:?}");
        assert!(
            f.deferred && f.bound <= zone / 2.0 && f.raise.is_none(),
            "{f:?}"
        );
        assert_eq!((proved.proofs.len(), fast.proofs.len()), (1, 0));
        let fitted = d
            .write_pcurves_fitting(
                disk,
                &doc(),
                Proofs::Defer,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        assert!(fitted.len() == 1 && fitted[0].deferred, "{fitted:?}");
        let e = fitted[0].edge;
        let bounds: Vec<Basis> = d
            .face(disk)
            .unwrap()
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .filter(|u| u.edge == e)
            .filter_map(|u| u.bound.as_ref().map(|r| r.basis))
            .collect();
        assert_eq!(
            bounds,
            vec![Basis::Deferred {
                owed: Owed::PcurveEdgeGap
            }]
        );
        let (b, _) = d.finish(&doc()).unwrap_or_else(|e| panic!("{}", e.cause));
        assert_eq!(deferred(&b), vec![(e.into(), Owed::PcurveEdgeGap)]);
        judge(&b);
    }
}

/// PF3758: an edge whose exact pcurve its curve stands off by more than rounding records the
/// gap (`standing_off` under Prove and Defer, its certified search). Under `Proofs::Sample`
/// the fitting writer (the Boolean's imprint write) takes the sample site
/// `BoundSite::PcurveEdgeGap`: a use seen within its reach at the pin's samples records twice
/// the distance seen, `Deferred { PcurveEdgeGap }` (the pin's `sampled_trim_raise_distance`),
/// at least the fine width of an exact use. A curve standing off its exact form is within
/// half the zone (`Resolution::approx`), so its use is always seen within its reach.
#[test]
fn a_standing_off_use_under_sample_states_twice_what_it_saw() {
    use scx_brep::op::Proofs;
    let zone = doc().resolution().zone().mm();
    let (mut d, _) = solid();
    let flat = Surface::Plane(Plane::new(Frame::WORLD));
    let written = |d: &mut Draft, off: f64, proofs: Proofs| {
        let at = Frame::new(Point3::new(0.0, 0.0, off), Vec3::Z, Vec3::X).unwrap();
        let ring = Curve::Circle(Circle::new(at, mm(1.0), FWD).unwrap());
        let v = vertex(d, ring.point(0.0));
        let e = edge(d, ring, span(0.0, TAU), [v, v]);
        let (recs, fitted) = d
            .fitted_loops(
                &flat,
                &[vec![(e, FWD)]],
                &[],
                &doc(),
                proofs,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        assert!(fitted.is_empty(), "{fitted:?}");
        recs[0].uses[0].bound.clone().unwrap()
    };
    let off = 0.3 * zone;
    let proved = written(&mut d, off, Proofs::Prove);
    assert!(matches!(proved.basis, Basis::Certified(_)), "{proved:?}");
    let got = proved.acc.length().mm();
    assert!(got >= off * (1.0 - 1e-6) && got <= zone, "{got}");
    assert_eq!(written(&mut d, off, Proofs::Defer), proved);
    let seen = written(&mut d, off, Proofs::Sample);
    assert_eq!(
        seen.basis,
        Basis::Deferred {
            owed: Owed::PcurveEdgeGap
        }
    );
    let got = seen.acc.length().mm();
    assert!((got - 2.0 * off).abs() <= 1e-6 * off, "{got}");
    // seen nearer than the fine width of an exact use: that width is recorded
    let off = 2e-4 * zone;
    let proved = written(&mut d, off, Proofs::Prove);
    assert!(matches!(proved.basis, Basis::Certified(_)), "{proved:?}");
    let seen = written(&mut d, off, Proofs::Sample);
    assert!(seen.basis.deferred().is_some(), "{seen:?}");
    assert_eq!(seen.acc.length().mm(), zone / 1024.0);
}

/// PF4844: a spline edge whose exact pcurve its curve lies on at the samples is searched
/// between them under Prove and Defer (`between_bound`; on its plane to rounding, so no
/// bound). Under `Proofs::Sample` the fitting writer (the Boolean's imprint write) takes the
/// sample site `BoundSite::PcurveEdgeGap` instead, as for a use standing off: the pin searches
/// no trim with "Certify geometry" off (`sampled_trim_raise_distance`), and the use records
/// twice the distance seen, at least the fine width of an exact use, `Deferred
/// { PcurveEdgeGap }`.
#[test]
fn an_exact_spline_use_under_sample_states_what_it_saw() {
    use scx_brep::op::Proofs;
    let zone = doc().resolution().zone().mm();
    let corners = [[1.0, 0.0], [0.0, 1.5], [-1.0, 0.0], [0.0, -1.5], [1.0, 0.0]];
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let ring = corners.iter().map(|c| [c[0], c[1], 0.0]).collect();
    let ring = Curve::Nurbs(NurbsCurve::new(knots, ring, None).unwrap().into());
    let (mut d, _) = solid();
    let v = vertex(&mut d, ring.point(0.0));
    let e = edge(&mut d, ring, span(0.0, 4.0), [v, v]);
    let flat = Surface::Plane(Plane::new(Frame::WORLD));
    let written = |d: &Draft, proofs: Proofs| {
        let (recs, fitted) = d
            .fitted_loops(
                &flat,
                &[vec![(e, FWD)]],
                &[],
                &doc(),
                proofs,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        assert!(fitted.is_empty(), "{fitted:?}");
        recs[0].uses[0].bound.clone()
    };
    assert_eq!(written(&d, Proofs::Prove), None);
    assert_eq!(written(&d, Proofs::Defer), None);
    let seen = written(&d, Proofs::Sample).unwrap();
    assert_eq!(
        seen.basis,
        Basis::Deferred {
            owed: Owed::PcurveEdgeGap
        }
    );
    assert_eq!(seen.acc.length().mm(), zone / 1024.0);
}

/// A given pcurve with no bound (01 §2.1): one on its edge to rounding keeps none, one off it
/// inside its edge's tube (the edge's reach and the face's zone, the pin's Edge test 13)
/// records its certified distance, and one past the tube is refused with the gap: no smaller
/// figure is written for it.
#[test]
fn a_given_pcurve_with_no_bound_records_its_distance() {
    let f = frames()[1];
    let (mut d, _) = solid();
    let flat = Plane::new(f)
        .to_nurbs(&Extent2d::from_intervals(span(-2.0, 2.0), span(-2.0, 2.0)))
        .unwrap();
    let flat = Surface::Nurbs(flat.into());
    let ring = Curve::Circle(Circle::new(f, mm(1.0), FWD).unwrap());
    let v = vertex(&mut d, ring.point(0.0));
    let e = edge(&mut d, ring, span(0.0, TAU), [v, v]);
    let zone = doc().resolution().zone().mm();
    let written = |d: &Draft, off: f64| {
        let pcurve = Curve2::Circle(Circle2::new(Frame2::WORLD, mm(1.0 + off), FWD).unwrap());
        let given = Given {
            edge: e,
            sense: FWD,
            pcurve,
            interval: span(0.0, TAU),
            bound: None,
        };
        d.fitted_loops(
            &flat,
            &[vec![(e, FWD)]],
            &[given],
            &doc(),
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map(|(recs, fitted)| {
            assert!(fitted.is_empty());
            recs[0].uses[0].bound.clone()
        })
    };
    assert_eq!(written(&d, 0.0), Ok(None));
    for off in [1e-9, 3e-6] {
        let r = written(&d, off).unwrap().unwrap();
        let got = r.acc.length().mm();
        assert!(matches!(r.basis, Basis::Certified(_)), "{off}: {r:?}");
        assert!(got >= off * (1.0 - 1e-6) && got <= zone, "{off}: {got}");
    }
    // past the edge's own reach, inside its tube
    let off = 1.5 * zone;
    let r = written(&d, off).unwrap().unwrap();
    let got = r.acc.length().mm();
    assert!(matches!(r.basis, Basis::Certified(_)), "{r:?}");
    assert!(off * (1.0 - 1e-6) <= got && got <= 2.0 * zone, "{got}");
    let off = 3.0 * zone;
    let got = written(&d, off).unwrap_err();
    assert!(
        matches!(got, PcurveWriteError::PastReach { edge, gap }
            if edge == e && gap.lower() > zone && gap.upper() >= off * (1.0 - 1e-6)),
        "{got:?}"
    );
    assert_eq!(got.kind(), ErrorKind::Unsupported);
    // The same pcurve on an edge recorded that far off is in its reach.
    d.edge_mut(e).unwrap().accuracy = Accuracy::new(mm(4.0 * zone)).map(|acc| {
        let basis = Basis::Measured;
        Arc::new(Recorded { acc, basis })
    });
    let r = written(&d, off).unwrap().unwrap();
    let got = r.acc.length().mm();
    assert!(matches!(r.basis, Basis::Certified(_)), "{r:?}");
    assert!(
        got >= off * (1.0 - 1e-6) && got <= off + zone / 64.0,
        "{got}"
    );
}

/// Row PF6835: a line edge whose caller gives a row of an extruded spline as its pcurve, with no
/// bound. The spline runs along the edge at the edge's pace but for a bump over [1/32, 3/32], which
/// none of the nine samples meets. The bump is searched for: past the tube it is refused, inside it
/// recorded, and without it there is none. The wall's straight ruling, given alike, is exact.
#[test]
fn a_given_row_of_an_extruded_spline_is_searched_between_the_samples() {
    let written = |bump: f64, ruling: bool| {
        let xs = [0.0, 1.0 / 32.0, 1.0 / 16.0, 3.0 / 32.0, 1.0];
        let mut knots = vec![0.0];
        knots.extend(xs);
        knots.push(1.0);
        let pts = xs.map(|x| [x, 0.0, if x == 1.0 / 16.0 { bump } else { 0.0 }]);
        let g = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), pts.to_vec(), None).unwrap();
        let unit = span(0.0, 1.0);
        let wall = Extrusion::new(&Curve::Nurbs(Arc::new(g)), unit, Vec3::Y, unit).unwrap();
        let wall = Surface::Procedural(Procedural::new(wall).unwrap().into());
        let (at, dir, uv, way) = if ruling {
            (
                Point3::new(1.0, 0.0, 0.0),
                Vec3::Y,
                Point2::new(1.0, 0.0),
                Vec2::Y,
            )
        } else {
            (Point3::ORIGIN, Vec3::X, Point2::ORIGIN, Vec2::X)
        };
        let line = Curve::Line(Line::new(at, dir).unwrap());
        let (mut d, _) = solid();
        let ends = [0.0, 1.0].map(|t| vertex(&mut d, line.point(t)));
        let e = edge(&mut d, line, unit, ends);
        let given = |sense| Given {
            edge: e,
            sense,
            pcurve: Curve2::Line(Line2::new(uv, way).unwrap()),
            interval: unit,
            bound: None,
        };
        d.fitted_loops(
            &wall,
            &[vec![(e, FWD), (e, REV)]],
            &[given(FWD), given(REV)],
            &doc(),
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map(|(recs, fitted)| {
            assert!(fitted.is_empty(), "the given pcurve is kept");
            recs[0].uses[0].bound.clone()
        })
    };
    let off = written(1e-3, false);
    assert!(
        matches!(off, Err(PcurveWriteError::PastReach { .. })),
        "{off:?}"
    );
    let r = written(3e-6, false).unwrap().unwrap();
    let got = r.acc.length().mm();
    assert!(matches!(r.basis, Basis::Certified(_)), "{r:?}");
    assert!((3e-6 * (1.0 - 1e-6)..3.1e-6).contains(&got), "{got}");
    assert_eq!(written(0.0, false), Ok(None));
    assert_eq!(written(1e-3, true), Ok(None));
}

/// Row PF6835: a hyperbola's or a circle's edge on the revolution of its own spline (a revolved
/// face's seam) records nothing under Prove and Defer: it is on its row by a bound, and the gap is
/// not searched. A search does not close on the hyperbola's pcurve, and the write was refused.
/// Sample states every such use from its samples, one seen on its curve as a thousandth of the zone.
#[test]
fn a_seam_on_the_revolution_of_its_own_spline_is_exact() {
    use scx_brep::op::Proofs;
    use scx_curve::{Boosts, Hyperbola};
    let f = Frame::new(Point3::new(5.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let over = span(-0.9, 1.1);
    let h = Hyperbola::new(f, mm(1.0), mm(1.5), FWD).unwrap();
    let circle = Curve::Circle(Circle::new(f, mm(2.0), FWD).unwrap());
    let form = circle.nurbs_form(over).unwrap().curve;
    let spline = Arc::new(Boosts::new(-0.9, 1.1, 2).unwrap().spline(&h).unwrap());
    for (curve, own) in [(circle, form), (Curve::Hyperbola(h), spline)] {
        let domain = own.domain();
        let r = scx_surface::Revolution::new(&Curve::Nurbs(own), domain, Point3::ORIGIN, Vec3::Z);
        let s = Surface::Procedural(Procedural::new(r.unwrap()).unwrap().into());
        let (mut d, _) = solid();
        let ends = [-0.9, 1.1].map(|t| vertex(&mut d, curve.point(t)));
        let e = edge(&mut d, curve, over, ends);
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            let (recs, _) = d
                .fitted_loops(
                    &s,
                    &[vec![(e, FWD), (e, REV)]],
                    &[],
                    &doc(),
                    proofs,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
            for u in &recs[0].uses {
                if proofs != Proofs::Sample {
                    assert_eq!(u.bound, None, "{proofs:?}");
                    continue;
                }
                let r = u.bound.as_deref().expect("stated from its samples");
                let owed = Owed::PcurveEdgeGap;
                assert_eq!(r.basis, Basis::Deferred { owed });
                assert_eq!(r.acc.length(), doc().resolution().zone() / 1024.0);
            }
        }
    }
}

/// PF2481 (fast mode, given trims): under [`Proofs::Defer`](scx_brep::op::Proofs) a given
/// pcurve seen at most `s` off its edge, with `2 s` within the tube a given trim is held to
/// (the edge's reach plus the face's tolerance, the pin's Edge test 13, as PF2240 holds it),
/// records `2 s` as `Deferred { PcurveEdgeGap }` (the pin's #27716 rule) and skips the search;
/// by truth (a circle `off` from the edge's circle everywhere) the stated bound is at least the
/// distance and at most twice it. One seen nearer the tube records what Prove certifies, and
/// one past the tube is refused alike: the refusal is always proved. A face whose own tolerance
/// is wider ([`Draft::fitted_loops_in_face`]) widens the tube for the deferral as for the proof.
#[test]
fn a_given_pcurve_under_defer_states_twice_what_it_saw() {
    use scx_brep::op::Proofs;
    let f = frames()[1];
    let (mut d, _) = solid();
    let flat = Plane::new(f)
        .to_nurbs(&Extent2d::from_intervals(span(-2.0, 2.0), span(-2.0, 2.0)))
        .unwrap();
    let flat = Surface::Nurbs(flat.into());
    let ring = Curve::Circle(Circle::new(f, mm(1.0), FWD).unwrap());
    let v = vertex(&mut d, ring.point(0.0));
    let e = edge(&mut d, ring, span(0.0, TAU), [v, v]);
    let zone = doc().resolution().zone().mm();
    // The edge has no record, so its reach is the zone, and with no face tolerance stated the
    // tube is the reach plus the zone.
    let tube = 2.0 * zone;
    let written = |off: f64, face: Option<f64>, proofs| {
        let pcurve = Curve2::Circle(Circle2::new(Frame2::WORLD, mm(1.0 + off), FWD).unwrap());
        let given = Given {
            edge: e,
            sense: FWD,
            pcurve,
            interval: span(0.0, TAU),
            bound: None,
        };
        let (loops, given) = (&[vec![(e, FWD)]], &[given]);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        match face {
            None => d.fitted_loops(&flat, loops, given, &doc(), proofs, budget, stop),
            Some(t) => {
                d.fitted_loops_in_face(&flat, loops, given, mm(t), &doc(), proofs, budget, stop)
            }
        }
        .map(|(recs, fitted)| {
            assert!(fitted.is_empty());
            recs[0].uses[0].bound.clone()
        })
    };
    let deferred = Basis::Deferred {
        owed: Owed::PcurveEdgeGap,
    };
    let defers = |off: f64, face: Option<f64>, tube: f64| {
        let r = written(off, face, Proofs::Defer).unwrap().unwrap();
        let got = r.acc.length().mm();
        assert_eq!(r.basis, deferred, "{off} {face:?}: {r:?}");
        assert!(
            got >= off * (1.0 - 1e-6) && got <= 2.0 * off + 1e-12 && got <= tube,
            "{off} {face:?}: {got}"
        );
    };
    let proves = |off: f64, face: Option<f64>| {
        let fast = written(off, face, Proofs::Defer);
        assert_eq!(fast, written(off, face, Proofs::Prove), "{off} {face:?}");
        assert!(
            matches!(fast, Ok(Some(ref r)) if matches!(r.basis, Basis::Certified(_))),
            "{off} {face:?}: {fast:?}"
        );
    };
    for off in [0.0, 1e-9, 3e-6, 0.4 * zone, 0.45 * tube] {
        defers(off, None, tube);
    }
    // Seen past half the tube: proved, as under Prove.
    for off in [0.6 * tube, 0.75 * tube] {
        proves(off, None);
    }
    let off = 1.5 * tube;
    let got = written(off, None, Proofs::Defer).unwrap_err();
    assert!(
        matches!(got, PcurveWriteError::PastReach { edge, .. } if edge == e),
        "{got:?}"
    );
    assert_eq!(Err(got), written(off, None, Proofs::Prove));
    // A face tolerance of three zones: the tube is four zones, so a trim seen 0.75 of the
    // default tube off (proved above) is deferred, and past half the wider tube it is proved.
    let wide = zone + 3.0 * zone;
    defers(0.75 * tube, Some(3.0 * zone), wide);
    proves(0.6 * wide, Some(3.0 * zone));
}

/// Research 98 §4 piece 2 (PF2329): an edge record that only says where the curve ends
/// against a vertex ([`Claim::EndsAtVertex`]) is no distance from the surfaces, so it does not
/// widen the reach a pcurve is held to; a record that bounds the curve off its surfaces does
/// (negative test). A given pcurve 3 zones off a NURBS plane is refused past an edge with no
/// record or an end claim of 4 zones, and recorded within an edge measured, or certified to
/// its intersection, at 4 zones.
#[test]
fn an_end_claim_does_not_widen_the_pcurve_reach() {
    let f = frames()[1];
    let (mut d, _) = solid();
    let flat = Plane::new(f)
        .to_nurbs(&Extent2d::from_intervals(span(-2.0, 2.0), span(-2.0, 2.0)))
        .unwrap();
    let flat = Surface::Nurbs(flat.into());
    let ring = Curve::Circle(Circle::new(f, mm(1.0), FWD).unwrap());
    let v = vertex(&mut d, ring.point(0.0));
    let e = edge(&mut d, ring, span(0.0, TAU), [v, v]);
    let zone = doc().resolution().zone().mm();
    let off = 3.0 * zone;
    let written = |d: &Draft| {
        let pcurve = Curve2::Circle(Circle2::new(Frame2::WORLD, mm(1.0 + off), FWD).unwrap());
        let given = Given {
            edge: e,
            sense: FWD,
            pcurve,
            interval: span(0.0, TAU),
            bound: None,
        };
        d.fitted_loops(
            &flat,
            &[vec![(e, FWD)]],
            &[given],
            &doc(),
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map(|(recs, _)| recs[0].uses[0].bound.clone())
    };
    let cert = |claim| {
        Basis::Certified(Cert {
            claim,
            bound: mm(4.0 * zone),
            method: Method::Interval,
            reads: Reads::NONE,
        })
    };
    let cases = [
        ("none", None, false),
        (
            "end claim",
            Some(cert(Claim::EndsAtVertex(EdgeEnd::End))),
            false,
        ),
        ("measured", Some(Basis::Measured), true),
        (
            "to intersection",
            Some(cert(Claim::CurveToIntersection)),
            true,
        ),
    ];
    for (name, basis, reaches) in cases {
        d.edge_mut(e).unwrap().accuracy = basis.map(|basis| {
            let acc = Accuracy::new(mm(4.0 * zone)).unwrap();
            Arc::new(Recorded { acc, basis })
        });
        match written(&d) {
            Ok(Some(r)) if reaches => {
                let got = r.acc.length().mm();
                assert!(
                    got >= off * (1.0 - 1e-6) && got <= off + zone / 64.0,
                    "{name}: {got}"
                );
            }
            Err(PcurveWriteError::PastReach { edge, .. }) if !reaches && edge == e => {}
            got => panic!("{name}: {got:?}"),
        }
    }
}

/// The search's work goes with the edge's spans: a traced edge of thousands of them, a hair
/// off its plane, records its distance as a short one does.
#[test]
fn an_edge_of_many_spans_records_its_distance() {
    const SPANS: usize = 3000;
    const OFF: f64 = 1e-7;
    let at = |i: usize| fmath::sin_cos(TAU * (i % SPANS) as f64 / SPANS as f64);
    let mut knots = vec![0.0];
    knots.extend((0..=SPANS).map(|i| i as f64));
    knots.push(SPANS as f64);
    let knots = KnotVector::new(1, knots).unwrap();
    let ring = (0..=SPANS).map(|i| [at(i).1, at(i).0, OFF]).collect();
    let flat = (0..=SPANS).map(|i| [at(i).1, at(i).0]).collect();
    let ring = Curve::Nurbs(NurbsCurve::new(knots.clone(), ring, None).unwrap().into());
    let pcurve = Curve2::Nurbs(NurbsCurve::new(knots, flat, None).unwrap().into());
    let (mut d, _) = solid();
    let v = vertex(&mut d, ring.point(0.0));
    let over = span(0.0, SPANS as f64);
    let e = edge(&mut d, ring, over, [v, v]);
    let given = Given {
        edge: e,
        sense: FWD,
        pcurve,
        interval: over,
        bound: None,
    };
    let (recs, _) = d
        .fitted_loops(
            &Surface::Plane(Plane::new(Frame::WORLD)),
            &[vec![(e, FWD)]],
            &[given],
            &doc(),
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let r = recs[0].uses[0].bound.clone().unwrap();
    let got = r.acc.length().mm();
    assert!(matches!(r.basis, Basis::Certified(_)), "{r:?}");
    assert!(
        got >= OFF * (1.0 - 1e-6) && got <= doc().resolution().zone().mm(),
        "{got}"
    );
}

/// An edge used twice on one face is fitted once, and each use is the fit, moved and
/// reversed as its loop needs; a refusal of the fit itself is by name.
#[test]
fn the_fitting_writer_fits_each_edge_once() {
    let f = frames()[1];
    let (mut d, _) = solid();
    let flat = Plane::new(f)
        .to_nurbs(&Extent2d::from_intervals(span(-2.0, 2.0), span(-2.0, 2.0)))
        .unwrap();
    let flat = Surface::Nurbs(flat.into());
    let ring = Curve::Circle(Circle::new(f, mm(1.0), FWD).unwrap());
    let v = vertex(&mut d, ring.point(0.0));
    let e = edge(&mut d, ring.clone(), span(0.0, TAU), [v, v]);
    let loops = [vec![(e, FWD)], vec![(e, REV)]];
    let (recs, fitted) = d
        .fitted_loops(
            &flat,
            &loops,
            &[],
            &doc(),
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(fitted.len(), 1);
    assert_eq!(fitted[0].edge, e);
    let zone = doc().resolution().zone().mm();
    for l in &recs {
        let u = &l.uses[0];
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            panic!()
        };
        assert!(matches!(curve, Curve2::Nurbs(_)));
        for k in 0..=200 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 200.0;
            let miss = (flat.point(curve.point(t)) - ring.point(t)).length();
            assert!(miss <= zone, "{miss}");
        }
    }
    // Stopped before any span is certified: the fit's own refusal, by name.
    let stop = Stop::new();
    stop.set();
    let got = d
        .fitted_loops(
            &flat,
            &loops[..1],
            &[],
            &doc(),
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap_err();
    assert!(
        matches!(got, PcurveWriteError::Fit { edge, .. } if edge == e),
        "{got:?}"
    );
    assert_eq!(got.kind(), ErrorKind::Cancelled);
}

/// A single arc's angle line (the pcurve of a circle on a B-spline face of revolution whose
/// angle runs over one rational arc) moves by whole periods: its middle's parameter moves
/// along its own axis, its other coordinate along the other (PF2028: a rebuild through
/// `AngleLine2::new` refused it, and the loop then waited on a fit).
#[test]
fn a_single_arc_line_moves_by_whole_periods() {
    let one = Arcs::mobius(1.5).unwrap();
    let periods = [Some(2.0), Some(TAU)];
    for axis in [AngleAxis::U, AngleAxis::V] {
        let pc = Curve2::AngleLine(AngleLine2::on_arc(one, 0.7, axis, -0.4, FWD, -3.0).unwrap());
        for m in [[0.0, 1.0], [1.0, 0.0], [-2.0, 3.0]] {
            let moved = shifted(&pc, m, periods).unwrap_or_else(|| panic!("{axis:?} {m:?}"));
            let d = Vec2::new(m[0] * 2.0, m[1] * TAU);
            for t in [-0.5, 0.0, 0.3, 1.0] {
                let (p, q) = (pc.point(t), moved.point(t));
                assert!(((q - p) - d).length() <= 1e-14, "{axis:?} {m:?} {t}");
            }
        }
    }
}

/// An edge off its face by more than the fit's aim but within D10's sum (its reach and the
/// zone) is fitted at the aim plus its certified distance, however loose the bracket the fit
/// decided its own aim with (PF2028: a translator's edges a few micrometres off a B-spline
/// face waited on the fit). One off past the sum is refused off the surface, by its bracket.
#[test]
fn an_edge_off_its_face_within_the_sum_is_fitted() {
    let zone = doc().resolution().zone().mm();
    let flat = Plane::new(Frame::WORLD)
        .to_nurbs(&Extent2d::from_intervals(span(-2.0, 2.0), span(-2.0, 2.0)))
        .unwrap();
    let flat = Surface::Nurbs(flat.into());
    let written = |off: f64| {
        let (mut d, _) = solid();
        let up = Frame::new(
            Point3::new(0.0, 0.0, off),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let ring = Curve::Circle(Circle::new(up, mm(1.0), FWD).unwrap());
        let v = vertex(&mut d, ring.point(0.0));
        let e = edge(&mut d, ring, span(0.0, TAU), [v, v]);
        let got = d.fitted_loops(
            &flat,
            &[vec![(e, FWD)]],
            &[],
            &doc(),
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        (e, got)
    };
    for off in [0.5 * zone, 0.6 * zone, zone, 1.5 * zone, 1.9 * zone] {
        let (e, got) = written(off);
        let (_, fitted) = got.unwrap_or_else(|err| panic!("{off}: {err:?}"));
        assert_eq!(fitted.len(), 1);
        let f = fitted[0];
        assert_eq!(f.edge, e);
        // Within the aim plus the distance, which is at least `off` and within the sum.
        assert!(
            f.bound >= off * (1.0 - 1e-6) && f.bound <= zone / 2.0 + 2.0 * zone,
            "{off}: {f:?}"
        );
    }
    let off = 2.5 * zone;
    let (e, got) = written(off);
    let err = got.unwrap_err();
    assert!(
        matches!(&err, PcurveWriteError::Fit { edge, cause: FitCause::OffSurface { bracket } }
            if *edge == e && bracket.lower() > 2.0 * zone && bracket.upper() >= off * (1.0 - 1e-6)),
        "{err:?}"
    );
}

/// A spherical cap cut by an oblique plane: its rim is a circle whose pcurve on the sphere
/// is an `OnChart`, with no exact move onto a shifted parameter.
fn tilted_cap(frame: Frame, r: f64, c: f64, tilt: f64) -> Draft {
    let (mut d, sides) = solid();
    let (o, x, y, z) = (frame.origin(), *frame.x(), *frame.y(), *frame.z());
    let sphere = Surface::Sphere(Sphere::new(frame, mm(r), FWD).unwrap());
    let n = z + x * tilt;
    let cut = Plane::new(Frame::new(o + z * c, n, y).unwrap());
    let (par, iv) = section(&sphere, &cut);
    let up = ccw(&par, iv.min(), o, z);
    let (cap_par, disk_par) = if up { (FWD, REV) } else { (REV, FWD) };
    let (a, b) = (iv.min(), iv.max());
    let pa = par.point(a);
    let h = (pa - o).dot(z);
    let w = pa - o - z * h;
    let radial = w * (1.0 / w.length());
    let lat = fmath::atan2(h, w.length());
    let north = o + z * r;
    let (va, vn) = (vertex(&mut d, pa), vertex(&mut d, north));
    let ep = edge(&mut d, par, span(a, b), [va, va]);
    let mer = Curve::Circle(
        Circle::new(Frame::new(o, radial.cross(z), radial).unwrap(), mm(r), FWD).unwrap(),
    );
    let em = edge(&mut d, mer, span(lat, FRAC_PI_2), [va, vn]);
    let en = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [vn, vn]))
        .unwrap();
    face(
        &mut d,
        sphere,
        sides,
        &[vec![(ep, cap_par), (em, FWD), (en, FWD), (em, REV)]],
    )
    .unwrap();
    let disk = Surface::Plane(Plane::new(Frame::new(o + z * c, -n, y).unwrap()));
    face(&mut d, disk, sides, &[vec![(ep, disk_par)]]).unwrap();
    d
}

/// 04 row 128: under a skew stretch the oblique cap's sphere becomes a NURBS face; the
/// rim's parameter shifts (its image is an ellipse on its principal axes) and its
/// `OnChart` pcurve moves exactly, by a `ParamShift`, with nothing fitted. The moved use
/// lies on its edge to 1e-12 and the stretched body finishes with every pcurve on its edge
/// within its reach.
#[test]
fn a_stretch_moves_an_on_chart_pcurve_exactly() {
    let zone = doc().resolution().zone().mm();
    let stretch = Affine::from_axes(
        Vec3::new(2.0, 0.5, 0.0),
        Vec3::new(0.3, 1.0, 0.2),
        Vec3::new(0.0, 0.1, 1.0),
        Point3::new(0.0, 0.0, 0.0),
    );
    for frame in frames() {
        let (b, _) = tilted_cap(frame, 1.0, 0.3, 0.3)
            .finish(&doc())
            .unwrap_or_else(|e| panic!("{}", e.cause));
        assert!(b.faces().next().unwrap().uses().any(|u| matches!(
            u.geom(),
            UseGeom::Pcurve {
                curve: Curve2::OnChart(_),
                ..
            }
        )));
        let mut d = b.edit();
        d.transform(&stretch, &doc()).unwrap();
        let (m, _) = d.finish(&doc()).unwrap_or_else(|e| panic!("{}", e.cause));
        let mut moved = 0;
        let mut worst: f64 = 0.0;
        for f in m.faces() {
            for u in f.uses() {
                let (
                    EdgeShape::Curve { curve, .. },
                    UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    },
                ) = (u.edge().shape(), u.geom())
                else {
                    continue;
                };
                assert!(!matches!(pc, Curve2::Nurbs(_)), "nothing is fitted");
                let shifted =
                    matches!(pc, Curve2::OnChart(o) if o.shift() != scx_curve::ParamShift::NONE);
                if shifted {
                    moved += 1;
                }
                let reach = u.bound().map_or(zone, |r| r.acc.length().mm().max(zone))
                    + u.edge()
                        .accuracy()
                        .map_or(zone, |r| r.acc.length().mm().max(zone));
                for k in 0..=400 {
                    let t =
                        interval.min() + (interval.max() - interval.min()) * f64::from(k) / 400.0;
                    let miss = (f.surface().point(pc.point(t)) - curve.point(t)).length();
                    if shifted {
                        worst = worst.max(miss);
                    }
                    assert!(
                        miss <= reach,
                        "face {}: misses by {miss} past {reach}",
                        f.id()
                    );
                }
            }
        }
        assert_eq!(moved, 1, "the rim's use on the sphere is moved");
        // Exact: the NURBS image keeps the sphere's uv, and the pcurve reads the old rim at
        // the old parameter, so the gap is the roundings of the images alone.
        assert!(worst <= 1e-12, "the moved rim misses by {worst}");
    }
}

/// FX3 (BO16's Open note): `exact_face_loops` refuses by name a first loop that runs
/// clockwise in uv (a polygon wound the wrong way about the normal), where `exact_loops`
/// writes it as given for importers; a clockwise inner loop and the same loop from the back
/// are fine, and a loop written alone (`exact_loop`) is a hole or an outer loop as the
/// caller places it.
#[test]
fn a_first_loop_wound_clockwise_is_refused() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let plane = Surface::Plane(Plane::new(f));
    let (mut d, _) = solid();
    let doc = doc();
    let square = |d: &mut Draft, r: f64| -> Vec<(EdgeId, Sense)> {
        let p = [(-r, -r), (r, -r), (r, r), (-r, r)].map(|(x, y)| Point3::new(x, y, 0.0));
        let v: Vec<VertexId> = p.iter().map(|&q| vertex(d, q)).collect();
        (0..4)
            .map(|i| {
                let (a, b) = (p[i], p[(i + 1) % 4]);
                let c = Curve::Line(Line::new(a, b - a).unwrap());
                (edge(d, c, span(0.0, 1.0), [v[i], v[(i + 1) % 4]]), FWD)
            })
            .collect()
    };
    let ccw = square(&mut d, 2.0);
    let cw: Vec<(EdgeId, Sense)> = ccw
        .iter()
        .rev()
        .map(|&(e, s)| (e, if s == FWD { REV } else { FWD }))
        .collect();
    assert!(
        d.exact_face_loops(&plane, std::slice::from_ref(&ccw), &doc)
            .is_ok()
    );
    let got = d
        .exact_face_loops(&plane, std::slice::from_ref(&cw), &doc)
        .unwrap_err();
    // `exact_loops` writes it as given: an importer decides which way the face goes.
    assert!(
        d.exact_loops(&plane, std::slice::from_ref(&cw), &doc)
            .is_ok()
    );
    assert_eq!(got, PcurveWriteError::Reversed { lp: 0 });
    assert_eq!(
        (got.kind(), got.name()),
        (ErrorKind::Refused, "pcurve_loop_reversed")
    );
    // The same polygon reads counter-clockwise from the back: the surface's sense.
    let back = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    assert!(
        d.exact_face_loops(&back, std::slice::from_ref(&cw), &doc)
            .is_ok()
    );
    // An inner loop is clockwise; a lone loop is written as it is.
    let inner = square(&mut d, 1.0);
    let hole: Vec<(EdgeId, Sense)> = inner
        .iter()
        .rev()
        .map(|&(e, s)| (e, if s == FWD { REV } else { FWD }))
        .collect();
    assert!(
        d.exact_face_loops(&plane, &[ccw, hole.clone()], &doc)
            .is_ok()
    );
    assert!(d.exact_loop(&plane, &hole, &doc).is_ok());
    assert_eq!(
        d.exact_face_loops(&plane, &[hole], &doc).unwrap_err(),
        PcurveWriteError::Reversed { lp: 0 }
    );
}

/// A closed spline through `pts`, of degree `p` and clamped.
fn spline(p: usize, pts: Vec<[f64; 3]>) -> Curve {
    let n = pts.len();
    let mut knots = vec![0.0; p];
    knots.extend(
        (0..=n - p).map(|k| {
            f64::from(u32::try_from(k).unwrap()) / f64::from(u32::try_from(n - p).unwrap())
        }),
    );
    knots.extend(vec![1.0; p]);
    let knots = KnotVector::new(p, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
}

/// A spline on its surface at the nine samples its pcurve is checked at, and off it between
/// them (research 91, row 1): inside the zone its use records the proved distance, past it
/// the body is refused, and one that lies on the surface has no record.
#[test]
fn a_spline_off_its_surface_between_samples_is_recorded_or_refused() {
    for f in frames() {
        let plane = Surface::Plane(Plane::new(f));
        let wall = Surface::Cylinder(Cylinder::new(f, mm(10.0), Sense::Forward).unwrap());
        // 16 straight pieces, the odd corners `h` off the surface: a ring on the plane, a
        // ruling of the wall run up and back
        let ring = |h: f64| {
            let at = |k: i32| {
                let (s, c) = fmath::sin_cos(TAU * f64::from(k % 16) / 16.0);
                let up = if k % 2 == 1 { h } else { 0.0 };
                let p = f.origin() + *f.x() * c + f.z().cross(*f.x()) * s + *f.z() * up;
                [p.x, p.y, p.z]
            };
            spline(1, (0..=16).map(at).collect())
        };
        let ruling = |h: f64| {
            let at = |k: i32| {
                let out = if k % 2 == 1 { h } else { 0.0 };
                let p = f.origin() + *f.x() * (10.0 + out) + *f.z() * f64::from(k);
                [p.x, p.y, p.z]
            };
            spline(1, (0..=16).map(at).collect())
        };
        let written = |s: &Surface, c: Curve| {
            let (mut d, _) = solid();
            let v = [0.0, 1.0].map(|t| vertex(&mut d, c.point(t)));
            let v = if c.point(0.0) == c.point(1.0) {
                [v[0]; 2]
            } else {
                v
            };
            let e = edge(&mut d, c, span(0.0, 1.0), v);
            d.exact_loops(s, &[vec![(e, FWD), (e, REV)]], &doc())
                .map(|recs| recs[0].uses[0].bound.clone())
        };
        for (s, at) in [(&plane, &ring as &dyn Fn(f64) -> Curve), (&wall, &ruling)] {
            assert_eq!(written(s, at(0.0)), Ok(None), "{s:?}");
            let r = written(s, at(3e-6)).unwrap().unwrap();
            let got = r.acc.length().mm();
            assert!(matches!(r.basis, Basis::Certified(_)), "{r:?}");
            assert!((3e-6 * (1.0 - 1e-6)..3.01e-6).contains(&got), "{got}");
            // inside a thousandth of the zone too: past rounding it is a gap (row PF7143)
            let r = written(s, at(3e-9)).unwrap().unwrap();
            let got = r.acc.length().mm();
            assert!(matches!(r.basis, Basis::Certified(_)), "{r:?}");
            assert!((3e-9 * (1.0 - 1e-5)..1e-8).contains(&got), "{got}");
            let off = written(s, at(1.0));
            assert!(
                matches!(off, Err(PcurveWriteError::PastReach { .. })),
                "{off:?}"
            );
        }
    }
}

/// A mark of no length on an edge says which proof it owes, not that it lies on its faces (row
/// PF7143): the exact writer still records how far the spline stands off its pcurve.
#[test]
fn a_mark_of_no_length_does_not_make_a_use_exact() {
    let wall = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(10.0), Sense::Forward).unwrap());
    let a = 0.45_f64;
    let k = 4.0 / 3.0 * fmath::tan(0.25 * a);
    let (s, c) = fmath::sin_cos(a);
    let ends = [[10.0, 0.0, 0.0], [10.0 * c, 10.0 * s, 3.0]];
    let arc = spline(
        3,
        vec![
            ends[0],
            [10.0, 10.0 * k, 1.0],
            [10.0 * (c + k * s), 10.0 * (s - k * c), 2.0],
            ends[1],
        ],
    );
    let off = (0..=1000)
        .map(|i| {
            let p = arc.point(f64::from(i) / 1000.0);
            (fmath::hypot(p.x, p.y) - 10.0).abs()
        })
        .fold(0.0, f64::max);
    for basis in [
        Basis::Sampled {
            owed: Owed::NurbsEdgeFoot,
        },
        Basis::Decided {
            owed: Owed::CoincidenceCheck,
        },
    ] {
        let (mut d, _) = solid();
        let v = ends.map(|[x, y, z]| vertex(&mut d, Point3::new(x, y, z)));
        let e = edge(&mut d, arc.clone(), span(0.0, 1.0), v);
        d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::ZERO,
            basis,
        }));
        let recs = d
            .exact_loops(&wall, &[vec![(e, FWD), (e, REV)]], &doc())
            .unwrap();
        for u in &recs[0].uses {
            let got = u.bound.as_ref().unwrap().acc.length().mm();
            assert!((off..=1e-5).contains(&got), "{got:e}, off by {off:e}");
        }
    }
}

/// A cubic's arc round a cylinder, 1.5e-6 off it in the middle, as a certified fit leaves one.
/// The first search ends at once on a point past a thousandth of the zone and has bounded
/// nothing yet; the distance is proved all the same.
#[test]
fn a_fitted_spline_near_its_surface_is_proved_there() {
    let r = 10.0;
    let wall = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
    let zone = doc().resolution().zone();
    let (a, over) = (0.45_f64, span(0.0, 1.0));
    let k = 4.0 / 3.0 * fmath::tan(0.25 * a);
    let (s, c) = fmath::sin_cos(a);
    let arc = spline(
        3,
        vec![
            [r, 0.0, 0.0],
            [r, r * k, 1.0],
            [r * (c + k * s), r * (s - k * c), 2.0],
            [r * c, r * s, 3.0],
        ],
    );
    // how far the cubic stands from the circle, at many points
    let off = (0..=1000)
        .map(|i| {
            let p = arc.point(f64::from(i) / 1000.0);
            (fmath::hypot(p.x, p.y) - r).abs()
        })
        .fold(0.0, f64::max);
    assert!((1e-6..2e-6).contains(&off), "{off}");
    let pc = pcurve_of(&arc, &wall, over, doc().resolution()).unwrap();
    let got = between_samples(&wall, &pc, &arc, over, zone, zone);
    let Between::Within(d) = got else {
        panic!("{got:?}")
    };
    assert!((off..=zone.mm()).contains(&d.mm()), "{d:?}");
}

/// A spline that neither proof decides owes [`Owed::CurveOnSurface`]: a rosette of 400 waves
/// on a plane whose pcurve is a hair from the curve's own projection and carries a knot the
/// curve lacks, so the closed form on shared knots does not apply, and the search ends on its
/// limit with no point off the plane.
#[test]
fn a_spline_no_proof_decides_between_the_samples_is_sampled() {
    let plane = Plane::new(Frame::WORLD);
    let n = 4000;
    let pts: Vec<[f64; 3]> = (0..=n)
        .map(|k| {
            let a = TAU * f64::from(k % n) / f64::from(n);
            let r = 1000.0 + 50.0 * fmath::sin_cos(400.0 * a).0;
            let (s, c) = fmath::sin_cos(a);
            [r * c, r * s, 0.0]
        })
        .collect();
    let c = spline(3, pts);
    let s = Surface::Plane(plane);
    let pc = pcurve_of(&c, &s, span(0.0, 1.0), doc().resolution()).unwrap();
    let zone = doc().resolution().zone();
    let own = between_samples(&s, &pc, &c, span(0.0, 1.0), zone, zone);
    assert!(matches!(own, Between::Exact(_)), "{own:?}");
    let Curve2::Nurbs(n) = &pc else {
        panic!("{pc:?}")
    };
    let mut pts = n.points().to_vec();
    pts[5][0] = pts[5][0].next_up();
    let hair = NurbsCurve::new(KnotVector::new(3, n.knots().to_vec()).unwrap(), pts, None).unwrap();
    // On its own knots the hair is the projection's B-spline less the curve's, which its
    // control points bound in closed form (PF1512, `gap::chart::plane_spline_gap`).
    let ks = hair.knots().to_vec();
    let hair = Curve2::Nurbs(Arc::new(hair));
    let got = between_samples(&s, &hair, &c, span(0.0, 1.0), zone, zone);
    assert!(
        matches!(got, Between::Exact(_) | Between::Within(_)),
        "{got:?}"
    );
    // With a knot of its own the closed form does not apply, and the search decides nothing.
    let at = ks[10] + (ks[11] - ks[10]) / 2.0;
    let Curve2::Nurbs(h) = &hair else {
        panic!("{hair:?}")
    };
    let hair = Curve2::Nurbs(Arc::new(h.insert_knot(at, 1).unwrap()));
    let got = between_samples(&s, &hair, &c, span(0.0, 1.0), zone, zone);
    assert_eq!(got, Between::Undecided);
    // its record
    let r = undecided(zone).unwrap();
    let basis = Basis::Sampled {
        owed: Owed::CurveOnSurface,
    };
    assert_eq!((r.acc.length(), r.basis), (zone, basis));
}

/// A NURBS face is searched between the samples as an analytic one is: a spline on its side
/// row, the side's line its pcurve, the odd corners of its 16 straight pieces `h` off the
/// face. On it, it is exact; inside the zone, the distance is proved; past it, it is off.
/// A circle, which the writer's own rule bounds, is not looked at.
#[test]
fn a_spline_on_a_nurbs_face_is_searched_between_the_samples() {
    let lin = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [16.0, 0.0, 0.0],
        [16.0, 1.0, 0.0],
    ];
    let patch = NurbsSurface::new(lin(), lin(), Net::new(2, 2, net).unwrap(), None).unwrap();
    let s = Surface::Nurbs(Arc::new(patch));
    let side = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let row = |h: f64| {
        spline(
            1,
            (0..=16)
                .map(|k| [f64::from(k), 0.0, if k % 2 == 1 { h } else { 0.0 }])
                .collect(),
        )
    };
    let (over, zone) = (span(0.0, 1.0), doc().resolution().zone());
    let on = between_samples(&s, &side, &row(0.0), over, zone, zone);
    assert!(
        matches!(on, Between::Exact(d) if d <= zone / 1024.0),
        "{on:?}"
    );
    let got = between_samples(&s, &side, &row(3e-6), over, zone, zone);
    let Between::Within(d) = got else {
        panic!("{got:?}")
    };
    assert!((3e-6 * (1.0 - 1e-6)..3.01e-6).contains(&d.mm()), "{d:?}");
    let got = between_samples(&s, &side, &row(1.0), over, zone, zone);
    assert!(matches!(got, Between::Off(_)), "{got:?}");
    let circle = Curve::Circle(Circle::new(Frame::WORLD, mm(1.0), FWD).unwrap());
    let got = between_samples(&s, &side, &circle, over, zone, zone);
    assert_eq!(got, Between::NotHere);
}

/// A caller that reads only whether a spline is within the reach ([`within_reach`]) gets the
/// answer [`between_samples`] gives, with [`Between::Exact`] and [`Between::Within`] one, and
/// more where that is undecided: on a NURBS face's row and on a plane's, on the surface, inside
/// the zone and past it, and where no proof decides. A circle is not looked at.
#[test]
fn a_reach_only_search_agrees_with_between_samples() {
    let near = |b: &Between| matches!(b, Between::Exact(_) | Between::Within(_));
    let zone = doc().resolution().zone();
    let over = span(0.0, 1.0);
    // `within_reach` decides what `between_samples` does: near, off or undecided alike, or
    // near where `between_samples` is undecided (it may decide more, never less)
    let agree = |s: &Surface, pc: &Curve2, c: &Curve, reach: Length, what: &str| {
        let (full, short) = (
            between_samples(s, pc, c, over, zone, reach),
            within_reach(s, pc, c, over, zone, reach),
        );
        let ok = match full {
            Between::Exact(_) | Between::Within(_) => near(&short),
            Between::Off(_) => matches!(short, Between::Off(_)),
            Between::Undecided => !matches!(short, Between::Off(_)),
            Between::NotHere => short == Between::NotHere,
        };
        assert!(ok, "{what} reach {reach:?}: {full:?} against {short:?}");
    };
    let reaches = [zone, Length::from_mm(3.0 * zone.mm())];
    // a NURBS face (searched the long way)
    let lin = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [16.0, 0.0, 0.0],
        [16.0, 1.0, 0.0],
    ];
    let patch = NurbsSurface::new(lin(), lin(), Net::new(2, 2, net).unwrap(), None).unwrap();
    let face = Surface::Nurbs(Arc::new(patch));
    let side = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let row = |h: f64| {
        spline(
            1,
            (0..=16)
                .map(|k| [f64::from(k), 0.0, if k % 2 == 1 { h } else { 0.0 }])
                .collect(),
        )
    };
    let heights = [0.0, 3e-6, 0.9 * zone.mm(), 1.5 * zone.mm(), 1.0];
    for h in heights {
        for reach in reaches {
            agree(&face, &side, &row(h), reach, &format!("face h {h}"));
        }
    }
    // a plane with the projection of a ring `h` off it (the plane's closed form and the search),
    // and the cylinder wall with a ruling run up and back
    for f in frames() {
        let plane = Surface::Plane(Plane::new(f));
        let ring = |h: f64| {
            let at = |k: i32| {
                let (s, c) = fmath::sin_cos(TAU * f64::from(k % 16) / 16.0);
                let up = if k % 2 == 1 { h } else { 0.0 };
                let p = f.origin() + *f.x() * c + f.z().cross(*f.x()) * s + *f.z() * up;
                [p.x, p.y, p.z]
            };
            spline(1, (0..=16).map(at).collect())
        };
        for h in heights {
            let c = ring(h);
            let own = ring(0.0);
            let Ok(pc) = pcurve_of(&own, &plane, over, doc().resolution()) else {
                continue;
            };
            for reach in reaches {
                agree(&plane, &pc, &c, reach, &format!("plane ring h {h}"));
            }
        }
    }
    // a plane whose pcurve is a hair off the curve's projection, and with a knot of its own:
    // the closed form does not apply and the search ends on its limit
    let pts: Vec<[f64; 3]> = (0..=4000)
        .map(|k| {
            let a = TAU * f64::from(k % 4000) / 4000.0;
            let r = 1000.0 + 50.0 * fmath::sin_cos(400.0 * a).0;
            let (s, c) = fmath::sin_cos(a);
            [r * c, r * s, 0.0]
        })
        .collect();
    let c = spline(3, pts);
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let pc = pcurve_of(&c, &plane, over, doc().resolution()).unwrap();
    let Curve2::Nurbs(n) = &pc else {
        panic!("{pc:?}")
    };
    let ks = n.knots().to_vec();
    let at = ks[10] + (ks[11] - ks[10]) / 2.0;
    let mut pts = n.points().to_vec();
    pts[5][0] = pts[5][0].next_up();
    let hair = NurbsCurve::new(KnotVector::new(3, ks).unwrap(), pts, None).unwrap();
    let hair = Curve2::Nurbs(Arc::new(hair.insert_knot(at, 1).unwrap()));
    for reach in reaches {
        agree(&plane, &pc, &c, reach, "rosette");
        agree(&plane, &hair, &c, reach, "rosette hair");
    }
    // a chart pcurve on a cylinder and on a torus (row PF2299): a parallel's quarter arc as a
    // rational spline, its middle point pushed out by `h` along the diagonal, read through the
    // surface's chart at its own parameter. Its gap is the arc's bulge, `w h sqrt 2 / (1 + w)`
    // with `w = sqrt 2 / 2` at the middle, about `0.586 h`: within the reach it is decided
    // within, past it off.
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = |r: f64, z: f64, h: f64| {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[r, 0.0, z], [r + h, r + h, z], [0.0, r, z]];
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, pts, Some(vec![1.0, w, 1.0])).unwrap(),
        ))
    };
    let cylinder = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(1.0), FWD).unwrap());
    let torus = Surface::Torus(Torus::new(Frame::WORLD, mm(3.0), mm(1.0), FWD).unwrap());
    for (s, r, z, what) in [
        (&cylinder, 1.0, 0.25, "cylinder"),
        (&torus, 4.0, 0.0, "torus"),
    ] {
        let own = pcurve_of(&arc(r, z, 0.0), s, over, doc().resolution()).unwrap();
        let Curve2::OnChart(o) = &own else {
            panic!("{what}: {own:?}")
        };
        let ends = [o.point(over.min()), o.point(over.max())];
        for h in heights {
            let c = arc(r, z, h);
            let on = OnChart::new(c.clone(), s.chart().unwrap(), over, ends).unwrap();
            let pc = Curve2::OnChart(Arc::new(on));
            assert_eq!(
                pcurve_gap_route(s, &pc, &c, &over, Aim::Width(zone.mm() / 64.0)),
                Ok(GapRoute::Analytic)
            );
            for reach in reaches {
                agree(s, &pc, &c, reach, &format!("{what} arc h {h}"));
                let got = within_reach(s, &pc, &c, over, zone, reach);
                let bulge = 0.586 * h;
                if bulge <= 0.6 * reach.mm() {
                    assert!(near(&got), "{what} h {h} reach {reach:?}: {got:?}");
                } else if bulge > 2.0 * reach.mm() {
                    assert!(matches!(got, Between::Off(_)), "{what} h {h}: {got:?}");
                }
            }
        }
    }
    // the NURBS face above reads its gap through its net, where `within_reach` is
    // `between_samples`
    assert_eq!(
        pcurve_gap_route(&face, &side, &row(0.0), &over, Aim::Width(zone.mm() / 64.0)),
        Ok(GapRoute::Net)
    );
    let circle = Curve::Circle(Circle::new(Frame::WORLD, mm(1.0), FWD).unwrap());
    assert_eq!(
        within_reach(&face, &side, &circle, over, zone, zone),
        Between::NotHere
    );
}

/// A given pcurve on an offset held by its definition, whose net is known to within a bound
/// past the width asked of a gap: the bracket is no narrower than that bound, so its upper end
/// is recorded where it is inside the edge's tube (its reach and the face's zone), and refused
/// where it is past it, though the gap itself is inside. No tube is stretched by the net's
/// bound, and the bracket is at most the width asked plus twice the bound wide: the bound is
/// added once, in `pcurve_edge_gap` (row PF2504; widened twice it was 9.95e-6 wide here, past
/// the 8.16e-6 of the width and two bounds).
#[test]
fn a_pcurve_on_a_net_with_a_bound_is_held_to_the_reach() {
    let f = frames()[1];
    let (mut d, _) = solid();
    let zone = doc().resolution().zone().mm();
    // a plane 0.5 along its normal, its net moved along it by `off`, within the zone
    let off = 0.3 * zone;
    let lifted = |h: f64| {
        f.transformed(&Affine::translation(f.z().as_vec() * h))
            .unwrap()
            .0
    };
    let net = Plane::new(lifted(0.5 + off))
        .to_nurbs(&Extent2d::from_intervals(span(-2.0, 2.0), span(-2.0, 2.0)))
        .unwrap();
    let base = Surface::Plane(Plane::new(f));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let stated = 0.4 * zone;
    let o = Offset::from_net(base, mm(0.5), net, stated, &mut budget, &stop).unwrap();
    let bound = o.bound();
    assert!(off <= bound && bound <= stated && 2.0 * bound > zone / 64.0);
    let s = Surface::from(Procedural::new(Definition::Offset(o)).unwrap());
    let ring = Curve::Circle(Circle::new(lifted(0.5), mm(1.0), FWD).unwrap());
    let v = vertex(&mut d, ring.point(0.0));
    let e = edge(&mut d, ring, span(0.0, TAU), [v, v]);
    let written = |d: &Draft, out: f64| {
        let circle = Circle2::new(Frame2::WORLD, mm(1.0 + out), FWD).unwrap();
        let given = Given {
            edge: e,
            sense: FWD,
            pcurve: Curve2::Circle(circle),
            interval: span(0.0, TAU),
            bound: None,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        d.fitted_loops(
            &s,
            &[vec![(e, FWD)]],
            &[given],
            &doc(),
            scx_brep::op::Proofs::Prove,
            &mut budget,
            &stop,
        )
        .map(|(recs, _)| recs[0].uses[0].bound.as_ref().map(|r| r.acc.length().mm()))
    };
    let reach = |d: &mut Draft, r: f64| {
        d.edge_mut(e).unwrap().accuracy = Accuracy::new(mm(r)).map(|acc| {
            let basis = Basis::Measured;
            Arc::new(Recorded { acc, basis })
        });
    };
    // on it: recorded, and no less than the gap
    let got = written(&d, 1e-3 * zone).unwrap().unwrap();
    assert!(got >= 1e-3 * zone && got <= zone, "{got}");
    // a gap past the zone: its upper end just inside the tube, and just past it
    let gap = 4.0 * zone;
    reach(&mut d, 8.0 * zone);
    let top = written(&d, gap).unwrap().unwrap();
    // the bracket is at most the width asked (a sixty-fourth of the zone) plus twice the bound
    // wide, never widened by the bound twice (row PF2504)
    let widest = (gap + zone / 64.0 + 2.0 * bound) * (1.0 + 1e-12);
    assert!(gap < top && top <= widest, "{top} vs {widest}");
    reach(&mut d, (top - zone) * (1.0 + 1e-9));
    assert_eq!(written(&d, gap), Ok(Some(top)));
    reach(&mut d, (top - zone) * (1.0 - 1e-9));
    let refused = written(&d, gap).unwrap_err();
    assert!(
        matches!(refused, PcurveWriteError::PastReach { edge, gap: g }
            if edge == e && g.lower() <= gap && g.upper() > top * (1.0 - 1e-9)
                && g.width() <= (zone / 64.0 + 2.0 * bound) * (1.0 + 1e-12)),
        "{refused:?}"
    );
}

/// A triangle on the plane `z = 0` whose edge into its corner `(1, 0)` ends `1e-7` off it
/// (as two operands' edges meeting at a merged vertex do), with the corner vertex recording
/// `acc` where given, written as `exact_loops` writes it and then, where `end`, ended at one
/// uv ([`Draft::end_at_one_uv`], as the Boolean ends its result's faces): the use ends at
/// that corner, in uv, and their bounds.
fn off_corner(acc: Option<f64>, end: bool) -> ([Point2; 2], [Option<f64>; 2]) {
    off_corner_with(acc, end, Side::Line)
}

/// The second side of [`off_corner_with`]'s loop, from the corner to the top.
#[derive(Clone, Copy)]
enum Side {
    /// A line.
    Line,
    /// A cubic Bezier curve over `[0, 1]`, clamped at the corner.
    Clamped,
    /// A cubic Bezier curve over `[-1, 1]` used over `[0, 1]`: the corner lies inside its
    /// domain, so its end there is no control point until the curve is cut there.
    Inner,
    /// [`Side::Inner`] with a double knot `7e-10` past the corner.
    Stub,
    /// [`Side::Clamped`] run on past its far end, with a triple knot `8e-15` before that end.
    FarStub,
    /// A polyline, along `y` for `4e-6` past the corner and straight to its far end from there:
    /// a short span with a bend of its own.
    Bend,
}

/// [`off_corner`], its second side `side`.
fn off_corner_with(acc: Option<f64>, end: bool, side: Side) -> ([Point2; 2], [Option<f64>; 2]) {
    let uses = off_corner_uses(acc, end, side);
    let end = |u: &EdgeUse, last: bool| match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            curve.point(if last { interval.max() } else { interval.min() })
        }
        UseGeom::Point(p) => *p,
    };
    let bound = |u: &EdgeUse| u.bound.as_ref().map(|r| r.acc.length().mm());
    (
        [end(&uses[0], true), end(&uses[1], false)],
        [bound(&uses[0]), bound(&uses[1])],
    )
}

/// The uses of [`off_corner_with`]'s loop.
fn off_corner_uses(acc: Option<f64>, end: bool, side: Side) -> Vec<EdgeUse> {
    let (mut d, sides) = solid();
    let o = Point3::new(0.0, 0.0, 0.0);
    let off = Point3::new(1.0, 1e-7, 0.0);
    let corner = Point3::new(1.0, 0.0, 0.0);
    let top = Point3::new(0.0, 1.0, 0.0);
    let a = vertex(&mut d, o);
    let mut at = VertexRecord::new(corner);
    at.accuracy = acc.and_then(|r| {
        Accuracy::new(mm(r)).map(|acc| {
            let basis = Basis::Measured;
            Arc::new(Recorded { acc, basis })
        })
    });
    let b = d.add_vertex(at).unwrap();
    let c = vertex(&mut d, top);
    let line = |p: Point3, q: Point3| Curve::Line(Line::new(p, q - p).unwrap());
    let e0 = edge(&mut d, line(o, off), span(0.0, 1.0), [a, b]);
    let bezier = |lo: f64, pts: Vec<[f64; 3]>| {
        let knots = KnotVector::new(3, vec![lo, lo, lo, lo, 1.0, 1.0, 1.0, 1.0]).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
    };
    let side = match side {
        Side::Line => line(corner, top),
        Side::Clamped => bezier(
            0.0,
            vec![
                [1.0, 0.0, 0.0],
                [1.0, 0.3, 0.0],
                [0.3, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
        ),
        Side::FarStub => {
            let own = bezier(
                0.0,
                vec![
                    [1.0, 0.0, 0.0],
                    [1.0, 0.3, 0.0],
                    [0.3, 1.0, 0.0],
                    [0.0, 1.0, 0.0],
                ],
            );
            let Curve::Nurbs(n) = own else { unreachable!() };
            let long = n.lengthened(span(0.0, 1.4)).unwrap();
            Curve::Nurbs(Arc::new(long.insert_knot(1.0 - 8e-15, 3).unwrap()))
        }
        Side::Bend => {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 4e-6, 1.0, 1.0]).unwrap();
            let pts = vec![[1.0, 0.0, 0.0], [1.0, 4e-6, 0.0], [0.0, 1.0, 0.0]];
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
        }
        // At 0 the curve is (P0 + 3 P1 + 3 P2 + P3) / 8 = (1, 0, 0), exactly.
        Side::Inner | Side::Stub => {
            let inner = bezier(
                -1.0,
                vec![
                    [2.0, -1.75, 0.0],
                    [1.5, -0.5, 0.0],
                    [0.5, 0.75, 0.0],
                    [0.0, 1.0, 0.0],
                ],
            );
            match (side, inner) {
                (Side::Stub, Curve::Nurbs(n)) => {
                    Curve::Nurbs(Arc::new(n.insert_knot(7e-10, 2).unwrap()))
                }
                (_, inner) => inner,
            }
        }
    };
    let e1 = edge(&mut d, side, span(0.0, 1.0), [b, c]);
    let e2 = edge(&mut d, line(top, o), span(0.0, 1.0), [c, a]);
    let plane = Surface::Plane(Plane::new(
        Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    let lp = vec![
        (e0, Sense::Forward),
        (e1, Sense::Forward),
        (e2, Sense::Forward),
    ];
    let f = face(&mut d, plane, [sides[0], sides[1]], &[lp]).unwrap();
    if end {
        d.end_at_one_uv(f, &doc()).unwrap();
    }
    d.face(f).unwrap().record().loops[0].uses.clone()
}

/// PF801 (Option B): ended as a boolean's result is ([`Draft::end_at_one_uv`]), at a vertex
/// that records an accuracy, the two uses' pcurves end at one uv (to the rounding of a
/// line's evaluation), the middle of the two ends, and each use's bound grows by its move
/// (certified, here half the `1e-7` gap on the plane's unit chart). A vertex recording none
/// keeps the joint within its budget as before, the ends a hair apart; and so does every
/// joint the exact writer alone writes (every other writer's).
#[test]
fn uses_meeting_at_a_recorded_vertex_end_at_one_uv() {
    let ([a, b], [ba, bb]) = off_corner(Some(1e-6), true);
    assert!(
        (a - b).length() < 1e-15,
        "one uv at the recorded corner: {a:?} {b:?}"
    );
    assert!((a - Point2::new(1.0, 5e-8)).length() < 1e-15, "{a:?}");
    for got in [ba, bb] {
        let got = got.expect("a moved use records its move");
        assert!((5e-8..=5e-8 * (1.0 + 1e-9)).contains(&got), "{got}");
    }
    for (acc, ends) in [(None, true), (Some(1e-6), false), (None, false)] {
        let ([a, b], [ba, bb]) = off_corner(acc, ends);
        assert!((a - b).length() > 9e-8, "{acc:?} {ends}: {a:?} {b:?}");
        assert_eq!([ba, bb], [None, None], "{acc:?} {ends}");
    }
}

/// A line meeting a NURBS pcurve at a recorded vertex keeps its place: turning the line about
/// its other end would move its image along all its length, a strip of the face's area
/// (brep-bench integration/utah-teapot lost 5.2e-6 of a body face to it, the face's top iso
/// tilted by a cut 2.4e-6 off it in uv). The NURBS end meets the line's end, and only the
/// NURBS use records the move (the whole `1e-7` gap).
#[test]
fn a_line_meeting_a_nurbs_pcurve_keeps_its_place() {
    // Clamped at the corner, and with the corner inside its domain (the teapot's: the NURBS
    // pcurve is cut there first, as the pin trims each pcurve to the vertex's parameter).
    for side in [Side::Clamped, Side::Inner] {
        let ([a, b], [ba, bb]) = off_corner_with(Some(1e-6), true, side);
        assert!((a - b).length() < 1e-15, "one uv: {a:?} {b:?}");
        assert!(
            (a - Point2::new(1.0, 1e-7)).length() < 1e-15,
            "the line's own end: {a:?}"
        );
        assert_eq!(ba, None, "the line is not moved");
        let got = bb.expect("the NURBS use records its move");
        assert!((1e-7..=1e-7 * (1.0 + 1e-6)).contains(&got), "{got}");
    }
}

/// The NURBS pcurve of [`off_corner_uses`]'s second side, its interval and its bound.
fn second_pcurve(end: bool, side: Side) -> (Arc<NurbsCurve<2>>, Extent1d, Option<f64>) {
    let uses = off_corner_uses(Some(1e-6), end, side);
    let bound = uses[1].bound.as_ref().map(|r| r.acc.length().mm());
    match &uses[1].geom {
        UseGeom::Pcurve {
            curve: Curve2::Nurbs(n),
            interval,
        } => (n.clone(), *interval, bound),
        other => panic!("a NURBS pcurve: {other:?}"),
    }
}

/// A short span whose own shape is more than the move stays, though its knot is within the zone
/// of the end: run on over it, the span before would be `4e-6` off the bend, forty times the
/// move (row PF6563).
#[test]
fn a_nurbs_end_moved_beside_a_bend_keeps_the_bend() {
    let (written, ..) = second_pcurve(false, Side::Bend);
    let (moved, over, bound) = second_pcurve(true, Side::Bend);
    assert_eq!(over, span(0.0, 1.0));
    assert_eq!(written.knot_vector().multiplicity(4e-6), 1, "the bend");
    assert_eq!(moved.knot_vector().multiplicity(4e-6), 1, "the bend");
    let bound = bound.expect("the NURBS use records its move");
    assert!((1e-7..=1e-7 * (1.0 + 1e-5)).contains(&bound), "{bound}");
}

/// A NURBS end moved to its corner where a knot lies a hair from it, inside the use: the knot
/// goes, so the trim has no span `7e-10` long, whose control points' rounding would be a turn of
/// it (row PF6563). The end still meets the line's end at the same parameter, the bound is the
/// move, and past the first span the curve is where it was.
#[test]
fn a_nurbs_end_moved_beside_a_knot_keeps_no_stub_of_a_span() {
    let pcurve = |end| second_pcurve(end, Side::Stub);
    let (written, over, none) = pcurve(false);
    assert_eq!((over, none), (span(0.0, 1.0), None));
    assert_eq!(
        written.knot_vector().multiplicity(7e-10),
        2,
        "the stub's knot"
    );
    let (moved, over, bound) = pcurve(true);
    assert_eq!(over, span(0.0, 1.0));
    assert_eq!(
        moved.knots(),
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        "one span, from the corner"
    );
    let bound = bound.expect("the NURBS use records its move");
    assert!((1e-7..=1e-7 * (1.0 + 1e-5)).contains(&bound), "{bound}");
    let at = |n: &NurbsCurve<2>, t: f64| n.point(t, scx_nurbs::Approach::Above).unwrap();
    let [x, y] = at(&moved, 0.0);
    assert!((x - 1.0).abs() < 1e-15 && (y - 1e-7).abs() < 1e-15);
    for i in 0..=16 {
        let t = f64::from(i) / 16.0;
        let ([x, y], [a, b]) = (at(&moved, t), at(&written, t));
        let far = fmath::hypot(x - a, y - b);
        assert!(far <= bound, "{far} at {t}");
    }
    let [x, y] = at(&moved, 1.0);
    assert!(x.abs() < 1e-15 && (y - 1.0).abs() < 1e-15);
}

/// The same at the use's other end, a knot `8e-15` before it, where the move runs over the whole
/// use and the curve is cut there too (row PF9058): no span is left between the knot and the end,
/// where the control points' rounding turned the trim at a radius of `3e-14`.
#[test]
fn a_nurbs_end_moved_along_the_whole_use_leaves_no_stub_at_the_far_end() {
    let (written, over, none) = second_pcurve(false, Side::FarStub);
    assert_eq!((over, none), (span(0.0, 1.0), None));
    assert_eq!(written.knot_vector().multiplicity(1.0 - 8e-15), 3);
    let (moved, over, bound) = second_pcurve(true, Side::FarStub);
    assert_eq!(over, span(0.0, 1.0));
    assert_eq!(
        moved.knots(),
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        "one span over the use"
    );
    let bound = bound.expect("the NURBS use records its move");
    assert!((1e-7..=1e-7 * (1.0 + 1e-5)).contains(&bound), "{bound}");
    let at = |n: &NurbsCurve<2>, t: f64| n.point(t, scx_nurbs::Approach::Below).unwrap();
    for i in 0..=16 {
        let t = f64::from(i) / 16.0;
        let ([x, y], [a, b]) = (at(&moved, t), at(&written, t));
        let far = fmath::hypot(x - a, y - b);
        assert!(far <= bound, "{far} at {t}");
    }
    let [x, y] = at(&moved, 1.0);
    assert!(x.abs() < 1e-14 && (y - 1.0).abs() < 1e-14, "{x} {y}");
}

/// A use whose exact form stands off an offset held by its definition, given with that same
/// pcurve and a certified record (a procedural offset's rail, fitted to the image of exactly
/// this pcurve by the definition: the pin's `offset_surface_rail`, row PF1107), keeps the
/// record: no gap is searched through the net, whose brackets are at least twice its bound
/// wide (row PF2495). Given with no record, or with a record not certified, the gap is
/// searched as before.
#[test]
fn a_given_exact_form_keeps_its_certified_record() {
    let f = frames()[1];
    let (mut d, _) = solid();
    let zone = doc().resolution().zone().mm();
    let lifted = |h: f64| {
        f.transformed(&Affine::translation(f.z().as_vec() * h))
            .unwrap()
            .0
    };
    let net = Plane::new(lifted(0.5 + 0.3 * zone))
        .to_nurbs(&Extent2d::from_intervals(span(-2.0, 2.0), span(-2.0, 2.0)))
        .unwrap();
    let rows_of = net.clone();
    let base = Surface::Plane(Plane::new(f));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let o = Offset::from_net(base, mm(0.5), net, 0.4 * zone, &mut budget, &stop).unwrap();
    let bound = o.bound();
    let s = Surface::from(Procedural::new(Definition::Offset(o)).unwrap());
    // the net's boundary rows: each one's exact form is its row's iso line, standing the net's
    // own miss off the offset
    let h = 0.3 * zone;
    let rows = [
        (ParamAxis::V, -2.0, FWD),
        (ParamAxis::U, 2.0, FWD),
        (ParamAxis::V, 2.0, REV),
        (ParamAxis::U, -2.0, REV),
    ]
    .map(|(axis, at, sense)| {
        (
            Curve::Nurbs(Arc::new(rows_of.iso(axis, at).unwrap())),
            sense,
        )
    });
    let corner = |u: f64, v: f64| {
        let p = rows_of
            .point([u, v], [scx_nurbs::Approach::Above; 2])
            .unwrap();
        Point3::new(p[0], p[1], p[2])
    };
    let corners = [(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)]
        .map(|(u, v)| vertex(&mut d, corner(u, v)));
    let mut uses = Vec::new();
    for (k, (row, sense)) in rows.into_iter().enumerate() {
        let (from, to) = (corners[k], corners[(k + 1) % 4]);
        let ends = if sense == FWD { [from, to] } else { [to, from] };
        uses.push((edge(&mut d, row, span(-2.0, 2.0), ends), sense));
    }
    let e = uses[0].0;
    let iv = span(-2.0, 2.0);
    let written = |given: &[Given]| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (recs, _) = d
            .fitted_loops(
                &s,
                &[uses.clone()],
                given,
                &doc(),
                scx_brep::op::Proofs::Prove,
                &mut budget,
                &stop,
            )
            .unwrap();
        recs[0].uses[0].clone()
    };
    let searched = written(&[]);
    let UseGeom::Pcurve { curve: pc, .. } = &searched.geom else {
        panic!("{searched:?}")
    };
    let by_net = searched.bound.as_ref().unwrap().acc.length().mm();
    assert!(by_net >= h && by_net >= bound, "{by_net}");
    let given = |r: Option<Basis>| Given {
        edge: e,
        sense: FWD,
        pcurve: pc.clone(),
        interval: iv,
        bound: r.and_then(|basis| {
            Accuracy::new(mm(1.2 * h)).map(|acc| Arc::new(Recorded { acc, basis }))
        }),
    };
    let rail = Basis::Certified(Cert {
        claim: Claim::PcurveOnSurface,
        bound: mm(1.2 * h),
        method: Method::Interval,
        reads: Reads::NONE,
    });
    let kept = written(&[given(Some(rail))]);
    assert_eq!(kept.geom, searched.geom);
    let r = kept.bound.unwrap();
    assert_eq!(r.acc.length().mm(), 1.2 * h);
    assert_eq!(r.basis, rail);
    for other in [None, Some(Basis::Measured)] {
        let again = written(&[given(other)]);
        assert_eq!(again.bound.unwrap().acc.length().mm(), by_net, "{other:?}");
    }
}

/// A circle off a cone square to its axis (coaxial, radius `1 + d` at the reference height of
/// a 45 degree cone of radius 1) is off the surface (`NotOnSurface`, its normal distance
/// `d cos 45`): the fitting writer takes PF46's route, the projection's exact form, which is the
/// parallel at the circle's feet, never the cone's parallel at the circle's own height, whose gap
/// is the radial `d`, `1 / cos 45` times the normal distance (near-review-1's repro of PF2899's
/// first build, where the parallel came in after the chart's projection read `Inexact`). The near circle is picked
/// only for a circle with no closed form on the surface, from that cause up front.
#[test]
fn a_circle_off_a_cone_is_not_taken_for_its_parallel() {
    let doc = Document::with_resolution(Resolution::new(mm(5e-6)).unwrap());
    let cone =
        Surface::Cone(Cone::new(Frame::WORLD, mm(1.0), core::f64::consts::FRAC_PI_4, FWD).unwrap());
    for d in [9e-6, 1.4e-5] {
        let (mut dr, _) = solid();
        let ring = Curve::Circle(Circle::new(Frame::WORLD, mm(1.0 + d), FWD).unwrap());
        let v = vertex(&mut dr, ring.point(0.0));
        let e = edge(&mut dr, ring, span(0.0, TAU), [v, v]);
        // A band up to the parallel at height 1 (radius 2), closed by a seam ruling.
        let up = Frame::new(
            Point3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let top = Curve::Circle(Circle::new(up, mm(2.0), FWD).unwrap());
        let w = vertex(&mut dr, top.point(0.0));
        let t = edge(&mut dr, top, span(0.0, TAU), [w, w]);
        let (p, q) = (Point3::new(1.0 + d, 0.0, 0.0), Point3::new(2.0, 0.0, 1.0));
        let len = (q - p).length();
        let seam = Curve::Line(Line::new(p, (q - p) / len).unwrap());
        let s = edge(&mut dr, seam, span(0.0, len), [v, w]);
        // Recorded 1.5e-5 off, so the reach and the zone sum to 2e-5, past both offsets.
        for x in [e, s] {
            dr.edge_mut(x).unwrap().accuracy = Accuracy::new(mm(1.5e-5)).map(|acc| {
                let basis = Basis::Measured;
                Arc::new(Recorded { acc, basis })
            });
        }
        let got = dr.fitted_loops(
            &cone,
            &[vec![(e, FWD), (s, FWD), (t, REV), (s, REV)]],
            &[],
            &doc,
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let (_, fitted) = got.unwrap_or_else(|err| panic!("{d}: {err:?}"));
        let f = *fitted
            .iter()
            .find(|f| f.edge == e)
            .unwrap_or_else(|| panic!("{d}: {fitted:?}"));
        // The parallel at the circle's feet, in closed form (PF13126): off by the normal distance, to
        // the width its gap is read to, a 64th of the zone. At the circle's own height (the first
        // build) it was the radial gap, 9.05e-6 at d 9e-6; a fit was up to half a zone past it.
        assert_eq!(f.fits, 0, "{d}: {f:?}");
        let normal = d * core::f64::consts::FRAC_1_SQRT_2;
        assert!(f.bound >= normal * (1.0 - 1e-6), "{d}: {f:?}");
        assert!(f.bound <= normal + 1e-5 / 64.0, "{d}: {f:?}");
    }
}

/// A quarter of the unit sphere, pole to pole, whose first side is a circle that starts at the
/// south pole and ends `d` = 1.6e-5 beside the north one: past the zone (1e-5), within the sum
/// (2e-5), so near enough to stand for the meridian at `u = 0`. It ends a quarter turn round
/// the pole from that meridian, and its vertex there decides the form:
///
/// - with no record the vertex stands clear of the pole. The other side leaves it along the
///   meridian at a quarter turn, so the circle must end there too: it is fitted;
/// - recorded 1.7e-5 it reaches the pole. A collapsed edge makes the quarter turn, so the
///   circle must end on the pole: it is the meridian, where a fit would stop short.
#[test]
fn a_circle_beside_a_pole_is_the_meridian_only_where_its_vertex_reaches_the_pole() {
    let (d, half_turn) = (1.6e-5, core::f64::consts::PI);
    let ball = Surface::Sphere(Sphere::new(Frame::WORLD, mm(1.0), FWD).unwrap());
    let south = Point3::new(0.0, 0.0, -1.0);
    let end = Point3::new(0.0, fmath::sin(d), fmath::cos(d));
    // The circle whose diameter runs from the south pole to the end, by way of +x.
    let half = (south - end) * 0.5;
    let beside = Curve::Circle(
        Circle::new(
            Frame::new(end + half, half.cross(Vec3::X), half).unwrap(),
            mm(half.length()),
            FWD,
        )
        .unwrap(),
    );
    assert!((beside.point(0.0) - south).length() < 1e-15);
    assert!((beside.point(half_turn) - end).length() < 1e-15);
    assert!(beside.point(FRAC_PI_2).x > 0.9);
    let side = mer_at(Frame::WORLD, FRAC_PI_2);
    for merged in [false, true] {
        let (mut dr, _) = solid();
        let bottom = vertex(&mut dr, south);
        let mut top = VertexRecord::new(end);
        if merged {
            top.accuracy = Accuracy::new(mm(1.7e-5)).map(|acc| {
                let basis = Basis::Measured;
                Arc::new(Recorded { acc, basis })
            });
        }
        let top = dr.add_vertex(top).unwrap();
        let first = edge(&mut dr, beside.clone(), span(0.0, half_turn), [bottom, top]);
        let to = if merged { FRAC_PI_2 } else { FRAC_PI_2 - d };
        let up = edge(&mut dr, side.clone(), span(-FRAC_PI_2, to), [bottom, top]);
        let mut turn = |v| {
            dr.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
                .unwrap()
        };
        let mut uses = vec![(turn(bottom), FWD), (up, FWD)];
        if merged {
            uses.push((turn(top), FWD));
        }
        uses.push((first, REV));
        let (_, fitted) = dr
            .fitted_loops(
                &ball,
                &[uses],
                &[],
                &doc(),
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|err| panic!("merged {merged}: {err:?}"));
        let f = *fitted
            .iter()
            .find(|f| f.edge == first)
            .unwrap_or_else(|| panic!("merged {merged}: {fitted:?}"));
        // The meridian is an exact form, no fits, and stands `d` off the circle at its end; a
        // fit follows the circle.
        assert_eq!(f.fits == 0, merged, "{f:?}");
        assert_eq!(f.bound >= d * (1.0 - 1e-6), merged, "{f:?}");
    }
}

/// Half a cone round its apex: the face between two rulings half a turn apart, its base
/// arc and its apex's collapsed edge. The pole pass runs half a turn, which rounds to a whole
/// period either way ([`f64::round`] of a half): where its side of the pole's line was read
/// the other way round, the loop wound by a whole turn and the pass was made a point, which
/// left the loop open by half a turn at the apex (a hole drilled at a cone's apex,
/// SolidCraft's apex hole beside another body's face). Each half, either way round, closes
/// in uv with the pole pass half a turn.
#[test]
fn half_a_cone_round_its_apex_closes_with_a_half_turn_pole_pass() {
    let doc = doc();
    let c = Cone::new(Frame::WORLD, mm(5.0), -fmath::atan(0.5), FWD).unwrap();
    let apex = c.pole().point;
    let cone = Surface::Cone(c);
    let period = cone.domain().u.period().unwrap();
    let base = Curve::Circle(Circle::new(Frame::WORLD, mm(5.0), FWD).unwrap());
    for from in [FRAC_PI_2, 1.5 * core::f64::consts::PI] {
        let (mut d, _) = solid();
        let to = from + core::f64::consts::PI;
        let (pa, pb) = (base.point(from), base.point(to));
        let (va, v1, v2) = (vertex(&mut d, apex), vertex(&mut d, pa), vertex(&mut d, pb));
        let pole = d
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [va, va]))
            .unwrap();
        let down = edge(
            &mut d,
            Curve::Line(Line::new(apex, pa - apex).unwrap()),
            span(0.0, 1.0),
            [va, v1],
        );
        let arc = edge(&mut d, base.clone(), span(from, to), [v1, v2]);
        let up = edge(
            &mut d,
            Curve::Line(Line::new(apex, pb - apex).unwrap()),
            span(0.0, 1.0),
            [va, v2],
        );
        let ways = [
            vec![(pole, FWD), (down, FWD), (arc, FWD), (up, REV)],
            vec![(up, FWD), (arc, REV), (down, REV), (pole, REV)],
        ];
        for lp in ways {
            let records = d
                .exact_loops(&cone, core::slice::from_ref(&lp), &doc)
                .unwrap_or_else(|e| panic!("from {from}: {e:?}"));
            let uses = &records[0].uses;
            let ends: Vec<[Point2; 2]> = uses
                .iter()
                .map(|u| match &u.geom {
                    UseGeom::Pcurve { curve, interval } => {
                        let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
                        if u.sense == FWD { [a, b] } else { [b, a] }
                    }
                    UseGeom::Point(p) => [*p, *p],
                })
                .collect();
            for (k, e) in ends.iter().enumerate() {
                let next = ends[(k + 1) % ends.len()][0];
                assert!(
                    (e[1] - next).length() <= 1e-9,
                    "from {from} {lp:?}: use {k} ends at {:?}, the next starts at {next:?}",
                    e[1]
                );
            }
            let at = uses.iter().position(|u| u.edge == pole).unwrap();
            let turn = (ends[at][1] - ends[at][0]).x.abs();
            assert!(
                (turn - 0.5 * period).abs() <= 1e-12,
                "from {from}: pole turns {turn}"
            );
        }
    }
}

/// t2 1218zzA6's net (PF5531): degree (1, 1), closed across `u` with no period, its first knot
/// span `k = 2^-36` long, so `u` near 0 is stretched: `X = 1024 u / k` there. Rims at `z = 0`
/// and 1, and a third edge up the seam, its middle control at `X = 1024 h / k`, whose given
/// pcurve `(0,0), (h,0.5), (0,1)` lies exactly on it (at the middle `u = h / 2`,
/// `X = 512 h / k`). Moved one turn, `1 + h` rounds to 1 and the image is the line `X = 0`, so
/// the moved use stands `512 h / k` off its edge at the middle, its largest gap.
struct StretchedNet {
    d: Draft,
    s: Surface,
    low: VertexId,
    bottom: EdgeId,
    top: EdgeId,
    third: EdgeId,
    up: Curve,
    gifts: Vec<Given>,
    lp: Vec<(EdgeId, Sense)>,
}

const STRETCH_K: f64 = 1.0 / 68_719_476_736.0; // 2^-36

impl StretchedNet {
    /// The net and its loop for the seam offset `h`, the seam uses given `seam_bound`, the
    /// third edge recorded `third_acc`.
    fn new(h: f64, seam_bound: Option<Arc<Recorded>>, third_acc: Option<Arc<Recorded>>) -> Self {
        let k = STRETCH_K;
        let u = Self::knots();
        let lin = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net: Vec<[f64; 3]> = Self::SQUARE
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        let s = Surface::Nurbs(
            NurbsSurface::new(u, lin(), Net::new(5, 2, net).unwrap(), None)
                .unwrap()
                .into(),
        );
        let uv_line = |v: f64| {
            Curve2::Nurbs(
                NurbsCurve::new(lin(), vec![[0.0, v], [1.0, v]], None)
                    .unwrap()
                    .into(),
            )
        };
        let quad = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let (mut d, _) = solid();
        let low = vertex(&mut d, Point3::new(0.0, 0.0, 0.0));
        let high = vertex(&mut d, Point3::new(0.0, 0.0, 1.0));
        let all = span(0.0, 1.0);
        let bottom = edge(&mut d, Self::rim(0.0), all, [low, low]);
        let top = edge(&mut d, Self::rim(1.0), all, [high, high]);
        let up = Curve::Nurbs(
            NurbsCurve::new(
                quad(),
                vec![[0.0, 0.0, 0.0], [1024.0 * h / k, 0.0, 0.5], [0.0, 0.0, 1.0]],
                None,
            )
            .unwrap()
            .into(),
        );
        let third = edge(&mut d, up.clone(), all, [low, high]);
        d.edge_mut(third).unwrap().accuracy = third_acc;
        let seam = Curve2::Nurbs(
            NurbsCurve::new(quad(), vec![[0.0, 0.0], [h, 0.5], [0.0, 1.0]], None)
                .unwrap()
                .into(),
        );
        let given = |edge, sense, pcurve, bound| Given {
            edge,
            sense,
            pcurve,
            interval: all,
            bound,
        };
        let gifts = vec![
            given(bottom, FWD, uv_line(0.0), None),
            given(third, FWD, seam.clone(), seam_bound.clone()),
            given(top, REV, uv_line(1.0), None),
            given(third, REV, seam, seam_bound),
        ];
        let lp = vec![(bottom, FWD), (third, FWD), (top, REV), (third, REV)];
        Self {
            d,
            s,
            low,
            bottom,
            top,
            third,
            up,
            gifts,
            lp,
        }
    }

    const SQUARE: [[f64; 2]; 5] = [
        [0.0, 0.0],
        [1024.0, 0.0],
        [1024.0, 1024.0],
        [0.0, 1024.0],
        [0.0, 0.0],
    ];

    fn knots() -> KnotVector {
        KnotVector::new(1, vec![0.0, 0.0, STRETCH_K, 0.5, 0.75, 1.0, 1.0]).unwrap()
    }

    fn rim(z: f64) -> Curve {
        let pts = Self::SQUARE.iter().map(|&[x, y]| [x, y, z]).collect();
        Curve::Nurbs(NurbsCurve::new(Self::knots(), pts, None).unwrap().into())
    }

    fn written(&self) -> Result<Vec<LoopRecord>, PcurveWriteError> {
        self.d
            .fitted_loops(
                &self.s,
                core::slice::from_ref(&self.lp),
                &self.gifts,
                &doc(),
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .map(|(recs, _)| recs)
    }

    /// The curve of the edge `e` of the loop.
    fn curve(&self, e: EdgeId) -> Curve {
        if e == self.bottom {
            Self::rim(0.0)
        } else if e == self.top {
            Self::rim(1.0)
        } else {
            self.up.clone()
        }
    }

    /// Every use of `recs` lifts within its reach (its record, at least the zone) of its edge
    /// at 1001 samples.
    fn assert_on_edges(&self, name: &str, recs: &[LoopRecord]) {
        let zone = doc().resolution().zone().mm();
        for u in &recs[0].uses {
            let UseGeom::Pcurve {
                curve: pc,
                interval,
            } = &u.geom
            else {
                panic!("{name}: {u:?}");
            };
            let c = self.curve(u.edge);
            let reach = u
                .bound
                .as_ref()
                .map_or(zone, |r| r.acc.length().mm().max(zone));
            for i in 0..=1000 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 1000.0;
                let off = self.s.point(pc.point(t)).distance(c.point(t));
                assert!(off <= reach, "{name}: edge {:?} at {t}: {off}", u.edge);
            }
        }
    }

    /// The record of the use of the third edge in `sense`.
    fn third_bound(recs: &[LoopRecord], third: EdgeId, sense: Sense) -> Option<Arc<Recorded>> {
        recs[0]
            .uses
            .iter()
            .find(|u| u.edge == third && u.sense == sense)
            .unwrap()
            .bound
            .clone()
    }
}

fn measured(r: f64) -> Option<Arc<Recorded>> {
    Accuracy::new(mm(r)).map(|acc| {
        let basis = Basis::Measured;
        Arc::new(Recorded { acc, basis })
    })
}

/// A rim whose gap from its plane is within the reach by less than a coordinate rounds 10 m up
/// (row PF10536): the writer reads it at rounded points, some of them past the reach. With no
/// record on the edge it is near where its gap is proved within, and off where the samples read it
/// past and no proof says otherwise. With a record it is near up to the record and no further.
#[test]
fn a_rim_proved_within_the_reach_is_near_though_its_samples_read_past_it() {
    const LEAN: f64 = 1.4e-6;
    const RADIUS: f64 = 5.0;
    let res = doc().resolution();
    let zone = res.zone().mm();
    let leaning =
        |o: Point3, s: f64| Frame::new(o, Vec3::new(s, 0.0, 1.0), Vec3::new(1.0, 0.0, -s)).unwrap();
    for o in [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, 0.0, 1e4),
        Point3::new(3e3, -2e3, 1e4),
    ] {
        for record in [None, measured(1.5 * zone)] {
            let re = record.as_ref().map_or(zone, |r| r.acc.length().mm());
            // Rims proved within the reach that a sample reads past it.
            let mut past = 0;
            for k in -40..=40 {
                let gap = re + f64::from(k) * 5e-14;
                let rim = Circle::new(leaning(o, LEAN), mm(RADIUS), FWD).unwrap();
                let rim = Curve::Circle(rim);
                let cap = Surface::Plane(Plane::new(leaning(o, LEAN - gap / RADIUS)));
                let turn = span(0.0, TAU);
                let what = format!("{o:?} reach {re:e} step {k}");
                let miss = match pcurve_standing(&rim, &cap, turn, res) {
                    Err(PcurveError::NotOnSurface { miss, .. }) => miss,
                    got => panic!("{what}: {got:?}"),
                };
                let (mut work, stop) = (Budget::new(10_000), Stop::new());
                let within =
                    curve_surface_gap(&rim, &turn, &cap, Aim::Against(re), &mut work, &stop)
                        .is_ok_and(|b| b.exceeds(re) == Some(false));
                past += usize::from(within && miss > re);
                let near = miss <= re || (record.is_none() && within);

                let (mut d, _) = solid();
                let v = vertex(&mut d, rim.point(0.0));
                let e = edge(&mut d, rim, turn, [v, v]);
                d.edge_mut(e).unwrap().accuracy = record.clone();
                let got = d.exact_loops(&cap, &[vec![(e, FWD)]], &doc()).unwrap_err();
                let want = if near {
                    matches!(got, PcurveWriteError::NeedsFit { edge } if edge == e)
                } else {
                    matches!(got, PcurveWriteError::OffSurface { edge, miss: m, .. }
                        if edge == e && m == miss)
                };
                assert!(want, "{what}: within {within}, miss {miss:e}: {got:?}");
                let off = d.off_surface_miss(e, &cap, res);
                assert_eq!(off, (!near).then_some(miss), "{what}");
            }
            assert!(o.z == 0.0 || past > 0, "{o:?} reach {re:e}: none read past");
        }
    }
}

/// The fitting writer asks the gap of a rim read a rounding past its reach once, of its caller's
/// budget and stop (row PF10536, t2 1349C): stopped or out of work it says so before it says the
/// rim is off, given enough it refuses the rim for that one search's work or writes it, and never
/// for more than it was given.
#[test]
fn a_rim_read_past_its_reach_is_asked_once_on_the_callers_budget() {
    use scx_brep::op::Proofs;
    // The most the question may take of a caller's budget.
    const CEILING: u64 = 4096;
    let res = doc().resolution();
    let re = res.zone().mm();
    let leaning = |s: f64| {
        let o = Point3::new(0.0, 0.0, 1e4);
        Frame::new(o, Vec3::new(s, 0.0, 1.0), Vec3::new(1.0, 0.0, -s)).unwrap()
    };
    let turn = span(0.0, TAU);
    // A rim leaning off a plane 10 m up, by gaps round the reach.
    let leant = (-40..=40).map(|k| {
        let gap = re + f64::from(k) * 5e-14;
        let rim = Curve::Circle(Circle::new(leaning(1.4e-6), mm(5.0), FWD).unwrap());
        let cap = Surface::Plane(Plane::new(leaning(1.4e-6 - gap / 5.0)));
        (k, rim, cap)
    });
    // A rim beside its own cylinder by the reach itself, which no search tells from it.
    let beside = (0..32).map(|k| {
        let radius = mm(1.0 + f64::from(k) / 16.0);
        let at = Frame::new(Point3::new(re, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let rim = Curve::Circle(Circle::new(at, radius, FWD).unwrap());
        let wall = Cylinder::new(Frame::WORLD, radius, FWD).unwrap();
        (100 + k, rim, Surface::Cylinder(wall))
    });
    // Rims past the reach, not told from it, and within it.
    let mut seen = [0; 3];
    for (k, rim, cap) in leant.chain(beside) {
        let miss = match pcurve_standing(&rim, &cap, turn, res) {
            Err(PcurveError::NotOnSurface { miss, .. }) => miss,
            got => panic!("step {k}: {got:?}"),
        };
        // The sample reads this within the reach, or so far past it that nothing is asked.
        if miss <= re || miss > re + standing_rounding(&rim, &cap, turn) {
            continue;
        }
        let mut one = Budget::new(CEILING);
        let answer = curve_surface_gap(&rim, &turn, &cap, Aim::Against(re), &mut one, &Stop::new())
            .ok()
            .and_then(|b| b.exceeds(re));
        let one = one.used().min(CEILING);
        let what = format!("step {k}, {answer:?} for {one}");
        assert!(one > 0, "{what}");

        let (mut d, _) = solid();
        let v = vertex(&mut d, rim.point(0.0));
        let e = edge(&mut d, rim, turn, [v, v]);
        let write = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let uses = [vec![(e, FWD)]];
            let got = d.fitted_loops(&cap, &uses, &[], &doc(), Proofs::Prove, &mut budget, stop);
            (got.map(|_| ()), budget.used())
        };
        let ended = |cause: FitCause| Err(PcurveWriteError::Fit { edge: e, cause });

        let stop = Stop::new();
        stop.set();
        assert_eq!(
            write(1_000_000, &stop),
            (ended(FitCause::Stopped), 0),
            "{what}"
        );

        let (got, need) = write(1_000_000, &Stop::new());
        if answer == Some(false) {
            assert_eq!(got, Ok(()), "{what}");
            assert!(one <= need && need <= 1_000_000, "{what}: {need}");
            // Exactly what it takes is enough.
            assert_eq!(write(need, &Stop::new()), (Ok(()), need), "{what}");
        } else {
            assert!(
                matches!(got, Err(PcurveWriteError::OffSurface { edge, miss: m, .. })
                    if edge == e && m == miss),
                "{what}: {got:?}"
            );
            assert_eq!(need, one, "{what}");
        }
        for limit in [0, 1, one / 2, one - 1] {
            let (got, used) = write(limit, &Stop::new());
            let cause = FitCause::Exhausted(Exhausted { limit });
            assert_eq!(got, ended(cause), "{what}, given {limit}");
            assert!(
                used >= limit && used <= one,
                "{what}, given {limit}: {used}"
            );
        }
        let at = match answer {
            Some(true) => 0,
            None => 1,
            Some(false) => 2,
        };
        seen[at] += 1;
    }
    assert!(seen.iter().all(|n| *n > 0), "{seen:?}");
}

/// An edge is fitted once on a face, however many uses it has and however many other edges were
/// fitted between them (row PF10536, t2 1350L): a later use takes the first fit and no work, and the
/// fits are told in the order of their first uses.
#[test]
fn an_edge_fitted_once_is_taken_again_after_a_thousand_others() {
    use scx_brep::op::Proofs;
    const RIMS: u32 = 1024;
    let zone = doc().resolution().zone().mm();
    let leaning =
        |o: Point3, s: f64| Frame::new(o, Vec3::new(s, 0.0, 1.0), Vec3::new(1.0, 0.0, -s)).unwrap();
    let write = |d: &Draft, s: &Surface, loops: &[Vec<(EdgeId, Sense)>]| {
        let mut budget = Budget::new(1_000_000);
        let (loops, fits) = d
            .fitted_loops_alone(
                s,
                loops,
                &[],
                &doc(),
                Proofs::Prove,
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
        let fits: Vec<EdgeId> = fits.iter().map(|f| f.edge).collect();
        let uses: Vec<_> = loops.iter().flat_map(|l| l.record().uses.clone()).collect();
        (uses, fits, budget.used())
    };
    let turn = span(0.0, TAU);

    // Both ways along one rim, read past the reach by its samples' rounding and proved within it.
    let up = Point3::new(0.0, 0.0, 1e4);
    let close = zone - 11.0 * 5e-14;
    let rim = Curve::Circle(Circle::new(leaning(up, 1.4e-6), mm(5.0), FWD).unwrap());
    let cap = Surface::Plane(Plane::new(leaning(up, 1.4e-6 - close / 5.0)));
    let miss = pcurve_standing(&rim, &cap, turn, doc().resolution());
    assert!(matches!(miss, Err(PcurveError::NotOnSurface { miss, .. }) if miss > zone));
    let (mut d, _) = solid();
    let v = vertex(&mut d, rim.point(0.0));
    let e = edge(&mut d, rim, turn, [v, v]);
    let (once, _, one) = write(&d, &cap, &[vec![(e, FWD)]]);
    let (uses, fits, both) = write(&d, &cap, &[vec![(e, FWD), (e, REV)]]);
    assert_eq!((fits, both), (vec![e], one));
    for u in &uses {
        assert_eq!((&u.geom, &u.bound), (&once[0].geom, &once[0].bound));
    }

    // Many rims on one plane, each leaning off it by 0.7 zone, then the first and the last again.
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let (mut d, _) = solid();
    let rims: Vec<EdgeId> = (0..RIMS)
        .map(|i| {
            let o = Point3::new(12.0 * f64::from(i % 32), 12.0 * f64::from(i / 32), 0.0);
            let rim = Circle::new(leaning(o, 0.7 * zone / 5.0), mm(5.0), FWD).unwrap();
            let rim = Curve::Circle(rim);
            let v = vertex(&mut d, rim.point(0.0));
            edge(&mut d, rim, turn, [v, v])
        })
        .collect();
    // The edges are not used in the order of their ids.
    let order: Vec<EdgeId> = rims.iter().rev().copied().collect();
    let mut loops: Vec<_> = order.iter().map(|e| vec![(*e, FWD)]).collect();
    let (first, fits, work) = write(&d, &plane, &loops);
    assert_eq!(fits, order);
    assert!(work >= u64::from(RIMS), "{work}");
    let (a, z) = (order[0], order[order.len() - 1]);
    loops.extend([vec![(a, REV)], vec![(z, REV)]]);
    let (uses, fits, again) = write(&d, &plane, &loops);
    assert_eq!((fits, again), (order, work));
    let (before, late) = uses.split_at(first.len());
    assert_eq!(before, first);
    assert_eq!(late.len(), 2);
    for (u, v) in late.iter().zip([&first[0], &first[first.len() - 1]]) {
        assert_eq!((u.edge, &u.geom, &u.bound), (v.edge, &v.geom, &v.bound));
    }
}

/// A rim that starts `h` past the seam of a net closed with no period, as a marched edge ends
/// near a seam and not on it (row `PF7262`): the square tube of side 1, `u` once round it, the
/// loop up the seam and back down. Within the zone the rim's pcurve starts on the seam and
/// every use lifts onto its edge; past it the loop is refused.
#[test]
fn a_rim_that_starts_past_a_closed_nets_seam_is_put_on_it_within_its_reach() {
    let lin = |k: Vec<f64>| KnotVector::new(1, k).unwrap();
    let around = || lin(vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]);
    let ring = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    let net = ring
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let up = || lin(vec![0.0, 0.0, 1.0, 1.0]);
    let s = NurbsSurface::new(around(), up(), Net::new(5, 2, net).unwrap(), None).unwrap();
    let s = Surface::Nurbs(s.into());
    let curve =
        |k: KnotVector, p: Vec<[f64; 3]>| Curve::Nurbs(NurbsCurve::new(k, p, None).unwrap().into());
    let zone = doc().resolution().zone().mm();
    for (h, built) in [(0.0, true), (0.1 * zone, true), (10.0 * zone, false)] {
        let (mut d, _) = solid();
        let low = vertex(&mut d, Point3::new(0.0, 0.0, 0.0));
        let far = vertex(&mut d, Point3::new(1.0, 1.0, 0.0));
        let high = vertex(&mut d, Point3::new(0.0, 0.0, 1.0));
        let first = lin(vec![-h, -h, 1.0, 2.0, 2.0]);
        let rims = [
            curve(
                first.clone(),
                vec![[-h, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
            ),
            curve(
                lin(vec![2.0, 2.0, 3.0, 4.0, 4.0]),
                vec![[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]],
            ),
            curve(around(), ring.iter().map(|&[x, y]| [x, y, 1.0]).collect()),
            curve(up(), vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]]),
        ];
        let spans = [
            span(-h, 2.0),
            span(2.0, 4.0),
            span(0.0, 4.0),
            span(0.0, 1.0),
        ];
        let ends = [[low, far], [far, low], [high, high], [low, high]];
        let e: Vec<EdgeId> = rims
            .iter()
            .zip(spans)
            .zip(ends)
            .map(|((c, i), v)| edge(&mut d, c.clone(), i, v))
            .collect();
        let line = NurbsCurve::new(first, vec![[-h, 0.0], [1.0, 0.0], [2.0, 0.0]], None).unwrap();
        let gift = Given {
            edge: e[0],
            sense: FWD,
            pcurve: Curve2::Nurbs(line.into()),
            interval: spans[0],
            bound: None,
        };
        let lp = vec![
            (e[0], FWD),
            (e[1], FWD),
            (e[3], FWD),
            (e[2], REV),
            (e[3], REV),
        ];
        let got = d.fitted_loops(
            &s,
            core::slice::from_ref(&lp),
            &[gift],
            &doc(),
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let Ok((recs, _)) = got else {
            assert!(!built, "{h}: {got:?}");
            continue;
        };
        assert!(built, "{h}: {recs:?}");
        for u in &recs[0].uses {
            let UseGeom::Pcurve {
                curve: pc,
                interval,
            } = &u.geom
            else {
                panic!("{h}: {u:?}");
            };
            let c = &rims[e.iter().position(|&x| x == u.edge).unwrap()];
            for i in 0..=200 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 200.0;
                let p = pc.point(t);
                assert!((-1e-11..=4.0 + 1e-11).contains(&p.x), "{h}: {p:?}");
                let off = s.point(p).distance(c.point(t));
                assert!(off <= zone, "{h}: {:?} at {t}: {off}", u.edge);
            }
        }
    }
}

/// t2 1218zzA6's reproducer (PF5531): a seam use within one rounding of a closed net's end in
/// uv is placed across the seam only where its image stays on its edge ([`StretchedNet`]):
/// 1/256 mm off the edge for `h = 2^-53` and 1/128 mm for `h = 2^-52` (the zone is 1e-5 mm),
/// so those refuse; `h = 0` is the exact seam, placed. Whatever is written lifts onto its
/// edges within each use's reach at dense samples.
#[test]
fn a_seam_use_moved_across_a_stretched_closed_net_stays_on_its_edge() {
    for (name, h, placed) in [
        ("h = 0", 0.0, true),
        ("h = 2^-53", 0.5 * f64::EPSILON, false),
        ("h = 2^-52", f64::EPSILON, false),
    ] {
        let n = StretchedNet::new(h, None, None);
        match (n.written(), placed) {
            (Ok(recs), true) => n.assert_on_edges(name, &recs),
            (Err(PcurveWriteError::PastReach { edge, .. }), false) if edge == n.third => {}
            (got, _) => panic!("{name}: {got:?}"),
        }
    }
}

/// t2 1218zzB1 item 1 (PF5531): a moved seam use inside the zone records its own gap, not the
/// record it was given. With `h = 2^-63` the forward seam use, moved one turn, stands
/// `512 h / k = 2^-18 = 3.814697265625e-6` mm off its edge at the middle (inside the zone of
/// 1e-5 mm, so it is placed). Given no bound, or a certified 1e-9 mm, it must record a
/// certificate of at least that gap (the search's upper end, within a millionth of it); the
/// reversed use is not moved and keeps what it was given.
#[test]
fn a_seam_use_moved_inside_the_zone_records_its_proved_gap() {
    let truth = 3.814_697_265_625e-6; // 2^-18
    let tiny = Accuracy::new(mm(1e-9)).map(|acc| {
        let basis = Basis::Certified(Cert {
            claim: Claim::PcurveOnSurface,
            bound: mm(1e-9),
            method: Method::Interval,
            reads: Reads::NONE,
        });
        Arc::new(Recorded { acc, basis })
    });
    for (name, given) in [("given None", None), ("given certified 1e-9", tiny)] {
        let n = StretchedNet::new(1.0 / 9_223_372_036_854_775_808.0, given.clone(), None);
        let recs = n.written().unwrap_or_else(|e| panic!("{name}: {e:?}"));
        n.assert_on_edges(name, &recs);
        let fwd = StretchedNet::third_bound(&recs, n.third, FWD)
            .unwrap_or_else(|| panic!("{name}: the moved use records nothing"));
        let Basis::Certified(c) = &fwd.basis else {
            panic!("{name}: {fwd:?}");
        };
        assert_eq!(c.claim, Claim::PcurveOnSurface, "{name}");
        let got = fwd.acc.length().mm();
        assert!(
            got >= truth && got <= truth * (1.0 + 1e-6) && c.bound.mm() >= truth,
            "{name}: recorded {got}, the gap {truth}"
        );
        assert_eq!(
            StretchedNet::third_bound(&recs, n.third, REV),
            given,
            "{name}: the reversed use"
        );
    }
}

/// t2 1218zzB1 item 2 (PF5531): with `h = 2^-60` the moved use's largest gap is exactly
/// `2^-15 = 3.0517578125e-5` mm (at the middle). On a seam edge recorded `2^-15` measured, the
/// search ends at a narrow bracket straddling that reach: the move is refused with that
/// bracket, which holds `2^-15`, never its upper end as an exact gap. On an edge recorded 4e-5
/// mm the use is placed and records the gap (within a millionth above it), the edge's record
/// unchanged.
#[test]
fn a_seam_use_moved_to_its_edges_reach_refuses_with_the_bracket() {
    let h = 1.0 / 1_152_921_504_606_846_976.0; // 2^-60
    let truth = 3.051_757_812_5e-5; // 2^-15
    let n = StretchedNet::new(h, None, measured(truth));
    match n.written() {
        Err(PcurveWriteError::PastReach { edge, gap }) if edge == n.third => assert!(
            gap.lower() <= truth && truth <= gap.upper(),
            "[{}, {}] does not hold {truth}",
            gap.lower(),
            gap.upper()
        ),
        got => panic!("{got:?}"),
    }
    let n = StretchedNet::new(h, None, measured(4e-5));
    let recs = n.written().unwrap();
    n.assert_on_edges("edge 4e-5", &recs);
    let fwd = StretchedNet::third_bound(&recs, n.third, FWD).unwrap();
    assert!(matches!(fwd.basis, Basis::Certified(_)), "{fwd:?}");
    let got = fwd.acc.length().mm();
    assert!(
        got >= truth && got <= truth * (1.0 + 1e-6),
        "recorded {got}"
    );
    assert_eq!(
        n.d.edge(n.third).unwrap().accuracy(),
        measured(4e-5).as_deref()
    );
}

/// t2 1218zzB1 (PF5531): a collapsed edge given a pcurve is read as a curve use; moved across
/// the inferred seam it has no curve to be proved against, so the move is withheld with its
/// own refusal, not read as an unfinished edge ([`PcurveWriteError::Pending`]). On the
/// stretched net's exact seam (`h = 0`), a collapsed edge at the bottom vertex whose given
/// pcurve is the point `(0, 0)` follows the bottom rim, which ends at `u = 1`: it is moved one
/// turn.
#[test]
fn a_collapsed_use_moved_across_an_inferred_seam_is_withheld() {
    let mut n = StretchedNet::new(0.0, None, None);
    let low = n.low;
    let point =
        n.d.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [low, low]))
            .unwrap();
    let still = Curve2::Nurbs(
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [0.0, 0.0]],
            None,
        )
        .unwrap()
        .into(),
    );
    n.gifts.push(Given {
        edge: point,
        sense: FWD,
        pcurve: still,
        interval: span(0.0, 1.0),
        bound: None,
    });
    n.lp.insert(1, (point, FWD));
    let got = n.written();
    assert!(
        matches!(got, Err(PcurveWriteError::MovedUnproved { edge }) if edge == point),
        "{got:?}"
    );
    let err = got.unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Unsupported);
    assert_ne!(err.name(), PcurveWriteError::Pending { edge: point }.name());
}

/// t2 1218zzB8's reproducer (PF5531, PF3475): a moved seam use whose record does not cover its
/// proved gap gets the new accuracy, but a mark the old record carries stays on it: a fresh
/// proof of the moved pcurve's distance does not settle a sampled decision, a debt or a
/// deferred proof the given pcurve was made under ([`scx_brep::op::rewrite`]). On the net of
/// `h = 2^-63` (the moved forward use `2^-18` mm off its edge), only the forward use is given
/// a record, so the reversed one cannot carry the mark for it: at 1e-9 mm, below the gap, it
/// records the gap (within a millionth above it) under its own basis; at 5e-6 mm, above the
/// gap, it keeps its record unchanged. The reversed use and the edge record nothing.
#[test]
fn a_moved_seam_use_keeps_its_records_mark() {
    let truth = 3.814_697_265_625e-6; // 2^-18
    let rec =
        |r: f64, basis: Basis| Accuracy::new(mm(r)).map(|acc| Arc::new(Recorded { acc, basis }));
    for (name, basis) in [
        (
            "Decided MarchCert",
            Basis::Decided {
                owed: Owed::MarchCert,
            },
        ),
        (
            "Sampled RibTrace",
            Basis::Sampled {
                owed: Owed::RibTrace,
            },
        ),
        (
            "Deferred FitWithin",
            Basis::Deferred {
                owed: Owed::FitWithin,
            },
        ),
    ] {
        for given in [1e-9, 5e-6] {
            let mut n = StretchedNet::new(1.0 / 9_223_372_036_854_775_808.0, None, None);
            let at = n
                .gifts
                .iter()
                .position(|g| g.edge == n.third && g.sense == FWD)
                .unwrap();
            n.gifts[at].bound = rec(given, basis);
            let recs = n
                .written()
                .unwrap_or_else(|e| panic!("{name} {given}: {e:?}"));
            n.assert_on_edges(name, &recs);
            let fwd = StretchedNet::third_bound(&recs, n.third, FWD)
                .unwrap_or_else(|| panic!("{name} {given}: the moved use records nothing"));
            assert_eq!(fwd.basis, basis, "{name} {given}: the mark");
            let got = fwd.acc.length().mm();
            if given < truth {
                assert!(
                    got >= truth && got <= truth * (1.0 + 1e-6),
                    "{name} {given}: recorded {got}, the gap {truth}"
                );
            } else {
                assert_eq!(Some(fwd), rec(given, basis), "{name} {given}: kept");
            }
            assert_eq!(
                StretchedNet::third_bound(&recs, n.third, REV),
                None,
                "{name} {given}: the reversed use"
            );
            assert_eq!(
                n.d.edge(n.third).unwrap().accuracy(),
                None,
                "{name} {given}"
            );
        }
    }
}

/// A radius-10 cylinder and a cone of half-angle 0.4 with their axis up `z` from `(0, 0, 1e9)`,
/// and a line from 2e-7 off each that climbs 1 and moves 2e-6 round it. Its pcurve is a ruling
/// at one azimuth, which the rounding of a point that far out lets pass as exact at the samples.
fn far_lines() -> [(&'static str, Surface, Curve); 2] {
    let at = Frame::new(Point3::new(0.0, 0.0, 1e9), Vec3::Z, Vec3::X).unwrap();
    let cone = Cone::new(at, mm(10.0), 0.4, Sense::Forward).unwrap();
    let slope = cone.slope();
    let line = |k: f64| {
        let from = Point3::new(10.000_000_2, 0.0, 1e9);
        Curve::Line(Line::new(from, Vec3::new(k, 2e-6, 1.0)).unwrap())
    };
    let cylinder = Cylinder::new(at, mm(10.0), Sense::Forward).unwrap();
    [
        ("cylinder", Surface::Cylinder(cylinder), line(0.0)),
        ("cone", Surface::Cone(cone), line(slope)),
    ]
}

/// How far `pc`'s image on `s` stands from `c` across the axis at the ends of `[0, 1]`: under the
/// whole distance, and free of the rounding of the heights, 1e9.
fn across(s: &Surface, pc: &Curve2, c: &Curve) -> f64 {
    [0.0, 1.0]
        .map(|t| {
            let d = s.point(pc.point(t)) - c.point(t);
            fmath::hypot(d.x, d.y)
        })
        .into_iter()
        .fold(0.0, f64::max)
}

/// The line written there and back over the surface, with `near`'s proofs; its accuracy
/// `recorded`.
fn there_and_back(
    s: &Surface,
    c: &Curve,
    recorded: Option<Recorded>,
    proved: bool,
) -> scx_brep::Written {
    there_and_back_over(s, c, span(0.0, 1.0), recorded, proved)
}

/// [`there_and_back`] over the parameters `over`.
fn there_and_back_over(
    s: &Surface,
    c: &Curve,
    over: Extent1d,
    recorded: Option<Recorded>,
    proved: bool,
) -> scx_brep::Written {
    let mut d = Draft::new();
    let ends = [over.min(), over.max()].map(|t| vertex(&mut d, c.point(t)));
    let e = edge(&mut d, c.clone(), over, ends);
    if let Some(r) = recorded {
        d.edge_mut(e).unwrap().accuracy = Some(Arc::new(r));
    }
    let near = proved.then(|| {
        let aim = Aim::Decide {
            allowance: 1e-5,
            width: 5e-6,
        };
        let budget = &mut Budget::new(1_000_000);
        OnSurface::prove(e, c, &over, s, aim, budget, &Stop::new())
            .unwrap()
            .1
            .unwrap()
    });
    d.exact_loops_proved(s, &[vec![(e, FWD), (e, REV)]], near.as_slice(), &doc())
        .unwrap()
}

/// A line's distance from the surface does not bound its ruling's gap from it: the line moves
/// round the surface too. The use's record and the proof handed to the check both cover the
/// gap itself, 2.0e-6 across the axis, where the distance is 2e-7.
#[test]
fn a_ruling_records_its_own_gap_and_not_its_lines_distance() {
    for (what, s, c) in far_lines() {
        let w = there_and_back(&s, &c, None, true);
        assert_eq!(w.proofs.len(), 2, "{what}");
        for u in w.records.iter().flat_map(|l| &l.uses) {
            let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
                panic!("{what}: a line's use");
            };
            let gap = across(&s, pc, &c);
            assert!(gap > 1.8e-6, "{what}: {gap:e}");
            let bound = u.bound.as_ref().unwrap().acc.length().mm();
            assert!(bound >= gap, "{what}: recorded {bound:e}, off {gap:e}");
            for p in &w.proofs {
                if let Some(cert) = p.cert_for(&s, &c, &span(0.0, 1.0), pc) {
                    let bound = cert.bound.mm();
                    assert!(bound >= gap, "{what}: proved {bound:e}, off {gap:e}");
                }
            }
        }
    }
}

/// The same of an edge that records its distance from the surface: the use's bound is the
/// ruling's own gap where that is wider than the distance recorded.
#[test]
fn a_recorded_edges_ruling_covers_its_own_gap() {
    let off = mm(2.5e-7);
    let recorded = Recorded {
        acc: Accuracy::new(off).unwrap(),
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: off,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    };
    for (what, s, c) in far_lines() {
        let w = there_and_back(&s, &c, Some(recorded), false);
        for u in w.records.iter().flat_map(|l| &l.uses) {
            let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
                panic!("{what}: a line's use");
            };
            let gap = across(&s, pc, &c);
            let bound = u.bound.as_ref().unwrap().acc.length().mm();
            assert!(bound >= gap, "{what}: recorded {bound:e}, off {gap:e}");
        }
    }
}

/// A radius-`r` circle at height 3 on the axis of a radius-10 cylinder, whose exact form there is a
/// parallel, and the cylinder.
fn parallel(r: f64) -> (Surface, Curve) {
    let at = Frame::new(Point3::new(0.0, 0.0, 3.0), Vec3::Z, Vec3::X).unwrap();
    let cylinder = Cylinder::new(Frame::WORLD, mm(10.0), Sense::Forward).unwrap();
    let circle = Circle::new(at, mm(r), Sense::Forward).unwrap();
    (Surface::Cylinder(cylinder), Curve::Circle(circle))
}

/// A record of no distance on each basis an edge may have.
fn at_no_distance() -> [Recorded; 5] {
    let acc = Accuracy::new(mm(0.0)).unwrap();
    let cert = Cert {
        claim: Claim::CurveOnSurfaces,
        bound: mm(0.0),
        method: Method::Interval,
        reads: Reads::NONE,
    };
    let owed = Owed::NurbsEdgeFoot;
    [
        Basis::Certified(cert),
        Basis::Unproven(cert),
        Basis::Measured,
        Basis::Stated,
        Basis::Sampled { owed },
    ]
    .map(|basis| Recorded { acc, basis })
}

/// A circle 5.5e-9 outside its cylinder, its edge recorded at no distance: every search proves
/// the gap is there, far inside the resolution as it is, and the use's record covers it whatever
/// the edge's basis. A closer record is no licence to state less than is proved.
#[test]
fn a_gap_far_inside_the_zone_is_covered_on_every_basis() {
    let off = 5.5e-9;
    let (s, c) = parallel(10.0 + off);
    for edge in at_no_distance() {
        let w = there_and_back(&s, &c, Some(edge), false);
        let uses: Vec<_> = w.records.iter().flat_map(|l| &l.uses).collect();
        assert_eq!(uses.len(), 2);
        for u in uses {
            let r = u.bound.as_ref().unwrap();
            let got = r.acc.length().mm();
            assert!((off * (1.0 - 1e-6)..1.5 * off).contains(&got), "{got:e}");
            assert!(matches!(r.basis, Basis::Certified(_)), "{r:?}");
        }
    }
}

/// A spline 5e-6 outside its cylinder at one end and on it at the other, its edge certified to
/// 2e-12, as an edge is that was proved on the wall it had before this one (PF8506): its pcurve is
/// its image through the cylinder's chart, and the use states the gap there. A record that holds
/// here is kept as it is.
#[test]
fn a_record_of_another_wall_is_not_the_chart_images_gap() {
    let s = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(10.0), Sense::Forward).unwrap());
    let points = [0.0, 1.0, 2.0, 3.0].map(|i| {
        let (r, turn) = (10.0 + 5e-6 * (1.0 - i / 3.0), 1e-4 * i);
        [r * fmath::cos(turn), r * fmath::sin(turn), 1e-4 * i]
    });
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let c = Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
    ));
    let off = (0..=64).fold(0.0_f64, |far, i| {
        let p = c.point(f64::from(i) / 64.0);
        far.max((fmath::hypot(p.x, p.y) - 10.0).abs())
    });
    assert!((4.9e-6..5.1e-6).contains(&off), "{off:e}");
    for (stated, holds) in [(2e-12, false), (5.5e-6, true)] {
        let edge = Recorded {
            acc: Accuracy::new(mm(stated)).unwrap(),
            basis: Basis::Certified(Cert {
                claim: Claim::CurveToIntersection,
                bound: mm(stated),
                method: Method::Krawczyk,
                reads: Reads::NONE,
            }),
        };
        let w = there_and_back(&s, &c, Some(edge), false);
        for u in w.records.iter().flat_map(|l| &l.uses) {
            let r = u.bound.as_ref().unwrap();
            let got = r.acc.length().mm();
            assert!(
                (off - 1e-13..1.2 * off).contains(&got),
                "{stated:e}: {got:e}"
            );
            assert!(matches!(r.basis, Basis::Certified(_)), "{r:?}");
            assert!(!holds || got == stated, "{got:e}");
        }
    }
}

/// The same circle on its cylinder: its parallel is it by construction, so the use states no
/// distance, on the edge's own basis, and a proof of it states rounding.
#[test]
fn a_true_zero_states_no_distance() {
    let (s, c) = parallel(10.0);
    for edge in at_no_distance() {
        let w = there_and_back(&s, &c, Some(edge), false);
        for u in w.records.iter().flat_map(|l| &l.uses) {
            let r = u.bound.as_ref().unwrap();
            assert_eq!(r.acc, edge.acc, "{edge:?}");
            assert_eq!(r.basis.owed(), edge.basis.owed());
        }
    }
    let w = there_and_back(&s, &c, None, true);
    for u in w.records.iter().flat_map(|l| &l.uses) {
        let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
            panic!("a circle's use");
        };
        assert!(u.bound.is_none(), "{:?}", u.bound);
        let cert = (w.proofs.iter())
            .find_map(|p| p.cert_for(&s, &c, &span(0.0, 1.0), pc))
            .unwrap();
        assert!(cert.bound.mm() < 1e-12, "{cert:?}");
    }
}

/// A radius-10 circle on the plane `z = 0`, tilted by `tilt` about its x axis and lifted by `lift`:
/// its height is `lift + 10 sin(tilt) sin t`, and its exact form on the plane a circle that lies flat.
fn tilted(tilt: f64, lift: f64) -> (Surface, Curve) {
    let plane = Plane::new(Frame::WORLD);
    let z = Vec3::new(0.0, -fmath::sin(tilt), fmath::cos(tilt));
    let at = Frame::new(Point3::new(0.0, 0.0, lift), z, Vec3::X).unwrap();
    let circle = Circle::new(at, mm(10.0), Sense::Forward).unwrap();
    (Surface::Plane(plane), Curve::Circle(circle))
}

/// Every use's record covers `gap`, certified, whatever the basis its edge states no distance on.
fn assert_covered(s: &Surface, c: &Curve, over: Extent1d, gap: f64) {
    for edge in at_no_distance() {
        let w = there_and_back_over(s, c, over, Some(edge), false);
        let uses: Vec<_> = w.records.iter().flat_map(|l| &l.uses).collect();
        assert_eq!(uses.len(), 2);
        for u in uses {
            let r = u.bound.as_ref().unwrap();
            let got = r.acc.length().mm();
            assert!(got >= gap * (1.0 - 1e-6), "recorded {got:e}, off {gap:e}");
        }
    }
}

/// Four turns of a tilted circle: the nine samples are `pi` apart, where it crosses its plane, and
/// each reads it as on it. The use records how far it leaves the plane between them.
#[test]
fn a_tilt_that_every_sample_misses_is_recorded() {
    let tilt = 1e-7;
    let (s, c) = tilted(tilt, 0.0);
    let over = span(0.0, 8.0 * core::f64::consts::PI);
    for k in 0..=8 {
        let t = over.max() * f64::from(k) / 8.0;
        assert!(c.point(t).z.abs() < 1e-20, "sample {k}");
    }
    assert_covered(&s, &c, over, 10.0 * tilt);
}

/// A tilted circle at parameters so far out that nine samples fall on two: it crosses its plane at
/// both, and the use records how far off it is between them.
#[test]
fn a_tilt_between_samples_that_fall_together_is_recorded() {
    let tilt = 1e-7;
    let lo = fmath::powi(2.0, 52);
    let over = span(lo, lo + 1.0);
    // The height is `lift + 1e-6 sin t`. Turned so that it peaks halfway, by moving the x axis.
    let mid = fmath::atan2(
        fmath::sin(lo) + fmath::sin(lo + 1.0),
        fmath::cos(lo) + fmath::cos(lo + 1.0),
    );
    let (sin, cos) = (fmath::sin(tilt), fmath::cos(tilt));
    let turn = FRAC_PI_2 - mid;
    let (ct, st) = (fmath::cos(turn), fmath::sin(turn));
    let x = Vec3::new(ct, st * cos, st * sin);
    let at = Point3::new(0.0, 0.0, -10.0 * sin * fmath::cos(0.5));
    let frame = Frame::new(at, Vec3::new(0.0, -sin, cos), x).unwrap();
    let c = Curve::Circle(Circle::new(frame, mm(10.0), Sense::Forward).unwrap());
    let s = Surface::Plane(Plane::new(Frame::WORLD));
    for t in [over.min(), over.max()] {
        assert!(c.point(t).z.abs() < 1e-14, "{:e}", c.point(t).z);
    }
    assert_covered(&s, &c, over, 10.0 * sin * (1.0 - fmath::cos(0.5)));
}

/// A whole turn of a circle on its cylinder and of one on its plane, from several starts: exact by
/// construction, so the use keeps its edge's record of no distance.
#[test]
fn a_full_turn_exact_by_construction_keeps_its_edges_record() {
    for (s, c) in [parallel(10.0), tilted(0.0, 0.0)] {
        for lo in [0.0, -1.0, 3.0] {
            let over = span(lo, lo + 2.0 * core::f64::consts::PI);
            for edge in at_no_distance() {
                let w = there_and_back_over(&s, &c, over, Some(edge), false);
                for u in w.records.iter().flat_map(|l| &l.uses) {
                    let r = u.bound.as_ref().unwrap();
                    assert_eq!(r.acc, edge.acc, "from {lo}: {edge:?}");
                    assert_eq!(r.basis.owed(), edge.basis.owed());
                }
            }
        }
    }
}

/// `c`'s uses on `s` read it as exact at the samples, and yet their records, whatever the basis the
/// edge states no distance on, and the proofs handed on where it is proved near `s` cover `gap`.
fn assert_covered_and_handed_on(s: &Surface, c: &Curve, gap: f64) {
    let over = span(0.0, 1.0);
    assert_covered(s, c, over, gap);
    let w = there_and_back(s, c, None, true);
    let uses: Vec<_> = w.records.iter().flat_map(|l| &l.uses).collect();
    assert_eq!(uses.len(), 2);
    for u in uses {
        let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
            panic!("a circle's use");
        };
        let standing = scx_surface::standing_of(pc, c, s, over);
        assert_eq!(standing, scx_surface::Standing::Exact, "{pc:?}");
        let got = u.bound.as_ref().map_or(0.0, |r| r.acc.length().mm());
        assert!(got >= gap, "recorded {got:e}, off {gap:e}");
        let cert = (w.proofs.iter())
            .find_map(|p| p.cert_for(s, c, &over, pc))
            .unwrap();
        assert!(cert.bound.mm() >= gap, "proved {cert:?}, off {gap:e}");
    }
}

/// A radius-`r` circle at height `z` about the world's axis.
fn ring(r: f64, z: f64) -> Curve {
    let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    Curve::Circle(Circle::new(at, mm(r), Sense::Forward).unwrap())
}

/// A circle on a cone 1e-8 short of flat: the radius there, 10, is the difference of two numbers of
/// 1.4e8, whose rounding is 5.6e-9 and hides at every sample.
#[test]
fn a_parallel_of_a_cone_all_but_flat_covers_what_its_radius_rounds_off() {
    let (half, h) = (FRAC_PI_2 - 1e-8, -1.375);
    let r = 10.0 - fmath::tan(half) * h;
    let cone = Cone::new(Frame::WORLD, mm(r), half, Sense::Forward).unwrap();
    // `r + k h - 10`: `r - 10` is exact, and the rest is rounded once.
    let gap = scx_num::eft::fma(cone.slope(), h, r - 10.0).abs();
    assert!(gap > 5e-9, "{gap:e}");
    assert_covered_and_handed_on(&Surface::Cone(cone), &ring(10.0, h), gap);
}

/// The same of a ring of tube radius 1e8 round a hole of radius 10, beside its inner equator: the
/// radius there is `R + r cos v`, and the tube's cosine and sine are rounded to 1e-8 of a length.
#[test]
fn a_parallel_inside_a_thick_ring_covers_what_its_radius_rounds_off() {
    let (big, small) = (1e8 + 10.0, 1e8);
    let torus = Torus::new(Frame::WORLD, mm(big), mm(small), Sense::Forward).unwrap();
    let s = Surface::Torus(torus);
    let over = span(0.0, 1.0);
    let t = core::f64::consts::SQRT_2 - 1.0;
    let (gap, c) = (1..=64)
        .filter_map(|k| {
            let v = 0.5 - f64::from(k) * fmath::powi(2.0, -30);
            let p = s.point(Point2::new(0.0, v));
            let c = ring(p.x, p.z);
            let (pc, standing) = pcurve_standing(&c, &s, over, doc().resolution()).ok()?;
            if standing != scx_surface::Standing::Exact {
                return None;
            }
            // The tube's quarter arc ends at `v = 1/2` with `tan(pi / 8)` for the tangent of half
            // the angle from its middle, and that tangent is linear in `v`. `x` is the tangent of
            // half the angle short of the end: nothing cancels.
            let short = 0.5 - pc.point(0.0).y;
            let x = 8.0 * t * short / (1.0 + t * t * (1.0 - 8.0 * short));
            let (rho, z) = (
                2.0 * small * x * x / (1.0 + x * x),
                2.0 * small * x / (1.0 + x * x),
            );
            Some((fmath::hypot(rho - (p.x - 10.0), z - p.z), c))
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(gap > 4e-9, "{gap:e}");
    // The gap is worked out to far less than a thousandth of it.
    assert_covered_and_handed_on(&s, &c, gap * 0.999);
}

/// A countersink's rim, a drill tip's and the two rings of a rounded rim are exact by construction
/// as a cylinder's parallel is, and keep their edge's record of no distance.
#[test]
fn a_plain_cones_and_rounds_parallels_keep_their_edges_record() {
    let cone =
        |half: f64| Surface::Cone(Cone::new(Frame::WORLD, mm(10.0), half, Sense::Forward).unwrap());
    let round = Torus::new(Frame::WORLD, mm(8.0), mm(2.0), Sense::Forward).unwrap();
    let round = Surface::Torus(round);
    let tip = 59.0_f64.to_radians();
    for (s, c) in [
        (cone(core::f64::consts::FRAC_PI_4), ring(10.0, 0.0)),
        (cone(tip), ring(10.0, 0.0)),
        (round.clone(), ring(10.0, 0.0)),
        (round.clone(), ring(6.0, 0.0)),
        (round, ring(8.0, 2.0)),
    ] {
        for edge in at_no_distance() {
            let w = there_and_back(&s, &c, Some(edge), false);
            for u in w.records.iter().flat_map(|l| &l.uses) {
                assert_eq!(u.bound.as_ref().unwrap().acc, edge.acc, "{s:?}: {edge:?}");
            }
        }
    }
}

/// The circle 5.5e-9 outside its cylinder with its distance proved, as an importer does: the use
/// records the gap, and the proof handed on covers it.
#[test]
fn a_proved_gap_far_inside_the_zone_is_recorded_and_handed_on() {
    let off = 5.5e-9;
    let (s, c) = parallel(10.0 + off);
    let w = there_and_back(&s, &c, None, true);
    for u in w.records.iter().flat_map(|l| &l.uses) {
        let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
            panic!("a circle's use");
        };
        let got = u.bound.as_ref().unwrap().acc.length().mm();
        assert!(got >= off * (1.0 - 1e-6), "{got:e}");
        let cert = (w.proofs.iter())
            .find_map(|p| p.cert_for(&s, &c, &span(0.0, 1.0), pc))
            .unwrap();
        assert!(cert.bound.mm() >= off * (1.0 - 1e-6), "{cert:?}");
    }
}

/// Splines on the cylinder at the nine samples and off it between them, 5e-9 (far inside the
/// zone) and 3e-6, their distance proved before their use is written, as an importer does. The use
/// records that distance, though every sample reads it as on the surface, and the proof handed
/// on covers it too. One on the cylinder throughout records nothing.
#[test]
fn a_proved_spline_off_its_surface_between_samples_records_its_gap() {
    let s = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(10.0), Sense::Forward).unwrap());
    for off in [0.0, 5e-9, 3e-6] {
        let at = |k: i32| {
            let out = if k % 2 == 1 { off } else { 0.0 };
            [10.0 + out, 0.0, f64::from(k)]
        };
        let c = spline(1, (0..=16).map(at).collect());
        let w = there_and_back(&s, &c, None, true);
        let uses: Vec<_> = w.records.iter().flat_map(|l| &l.uses).collect();
        assert_eq!(uses.len(), 2);
        for u in uses {
            let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
                panic!("a spline's use");
            };
            let proofs: Vec<f64> = (w.proofs.iter())
                .filter_map(|p| p.cert_for(&s, &c, &span(0.0, 1.0), pc))
                .map(|cert| cert.bound.mm())
                .collect();
            assert!(!proofs.is_empty(), "{off:e}");
            assert!(
                proofs.iter().all(|&p| p >= off * (1.0 - 1e-6)),
                "{off:e}: {proofs:?}"
            );
            let Some(r) = u.bound.as_ref() else {
                assert!(off == 0.0, "{off:e} is not recorded");
                continue;
            };
            assert!(matches!(r.basis, Basis::Certified(_)), "{r:?}");
            let got = r.acc.length().mm();
            assert!(
                off > 0.0 && (off * (1.0 - 1e-6)..1e-5).contains(&got),
                "{off:e}: {got:e}"
            );
        }
    }
}

/// A face's surface put again within a bound: every use of the face carries the bound on, and
/// no other's; a distance that is no bound changes nothing.
#[test]
fn a_restated_surface_widens_its_uses_by_its_bound() {
    let made = generate(Kind::Block, 1, 1).unwrap();
    let (body, _) = made.draft.finish(&doc()).unwrap();
    let mut d = body.edit();
    let (f, s) = body
        .faces()
        .next()
        .map(|f| (f.id(), f.surface().clone()))
        .unwrap();
    let widths = |b: &Brep, f| -> Vec<f64> {
        let rec = b.face(f).unwrap().record().clone();
        rec.loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| u.bound.as_ref().map_or(0.0, |r| r.acc.length().mm()))
            .collect()
    };
    for by in [f64::NAN, f64::INFINITY, -1.0] {
        assert_eq!(d.restate_surface(f, s.clone(), by), None, "{by}");
    }
    for by in [0.0, 1e-9, 2e-9] {
        d.restate_surface(f, s.clone(), by).unwrap();
    }
    let (got, _) = d.finish(&doc()).unwrap();
    for (g, b) in got.faces().zip(body.faces()) {
        let by = if g.id() == f { 3e-9 } else { 0.0 };
        for (x, y) in widths(&got, g.id()).iter().zip(widths(&body, b.id())) {
            assert!(*x >= y + by && *x <= y + by * (1.0 + 1e-9), "{x} {y} {by}");
        }
    }
}

/// A face's net cut where the face reads it: the uses and the edges that state a distance state it
/// wider, an edge that states none stays, and with a use that states none nothing changes.
#[test]
fn a_recut_surface_widens_what_uses_and_edges_state() {
    let made = generate(Kind::Block, 1, 1).unwrap();
    let (body, _) = made.draft.finish(&doc()).unwrap();
    let zone = body.resolution().zone();
    let (f, s) = body
        .faces()
        .next()
        .map(|f| (f.id(), f.surface().clone()))
        .unwrap();
    let mut d = body.edit();
    assert_eq!(d.recut_surface(f, s.clone(), 1e-9, zone), None);
    d.recut_surface(f, s.clone(), 0.0, zone).unwrap();
    let stated = |mm: f64| {
        Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        }))
    };
    let edges: Vec<_> = body
        .face(f)
        .unwrap()
        .uses()
        .map(|u| u.edge().id())
        .collect();
    let with = |mm: f64| {
        let mut d = body.edit();
        d.edit_face(f, |rec| {
            for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                u.bound = stated(mm);
            }
        })
        .unwrap();
        d.edge_mut(edges[0]).unwrap().accuracy = stated(2e-7);
        d
    };
    let mut d = with(1e-7);
    d.recut_surface(f, s.clone(), 1e-9, zone).unwrap();
    let (got, _) = d.finish(&doc()).unwrap();
    let near = |r: Option<&Recorded>, want: f64| {
        let mm = r.unwrap().acc.length().mm();
        assert!(mm >= want && mm <= want * (1.0 + 1e-9), "{mm} {want}");
    };
    for u in got.face(f).unwrap().uses() {
        near(u.bound(), 1.01e-7);
        let edge = u.edge();
        if edge.id() == edges[0] {
            near(edge.accuracy(), 2.01e-7);
        } else {
            assert_eq!(edge.accuracy(), None);
        }
    }
    // the edges that state none are within the resolution by their uses alone
    let mut d = with(zone.mm());
    assert_eq!(d.recut_surface(f, s, 1e-9, zone), None);
}

/// The debts [`owed_uses`] writes: how the use's face was made, and its pcurve's own gap.
const MADE: Basis = Basis::Decided {
    owed: Owed::SampledTrace,
};
const GAP: Basis = Basis::Deferred {
    owed: Owed::PcurveEdgeGap,
};

/// [`cap`] at half its ball's height, every use of the ball's face owing [`MADE`] and [`GAP`] on a
/// stated `mm`, with the face and what each use is given back to the writer.
fn owed_uses(mm: f64) -> (Draft, FaceId, Vec<Given>) {
    let mut d = cap(Frame::WORLD, 1.0, 0.3);
    let f = d.faces().next().unwrap().id();
    d.write_pcurves(f, &doc()).unwrap();
    let mut given = Vec::new();
    for u in d
        .face_mut(f)
        .unwrap()
        .loops
        .iter_mut()
        .flat_map(|l| &mut l.uses)
    {
        u.bound = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: MADE.join(GAP),
        }));
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            panic!("a pcurve")
        };
        given.push(Given {
            edge: u.edge,
            sense: u.sense,
            pcurve: curve.clone(),
            interval: *interval,
            bound: u.bound.clone(),
        });
    }
    assert_eq!(given.len(), 4, "the rim, the seam twice and the pole");
    (d, f, given)
}

/// Row PF8524: a use whose exact form is written afresh owes on what its record owed, but for its
/// old pcurve's own gap, whether that record states a length or none, whichever writer it is and
/// whether the record is the face's or given beside it; the old pcurve's length goes.
#[test]
fn a_debt_that_states_a_length_outlives_a_fresh_pcurve() {
    use scx_brep::op::Proofs;
    let written = |what: &str, bounds: Vec<Option<Arc<Recorded>>>| {
        assert_eq!(bounds.len(), 4, "{what}");
        for (k, b) in bounds.iter().enumerate() {
            let r = b
                .as_deref()
                .unwrap_or_else(|| panic!("{what}: use {k} owes nothing"));
            assert_eq!(r.basis, MADE, "{what}: use {k}");
            assert_eq!(r.stated(), None, "{what}: use {k} is exact");
        }
    };
    let of = |d: &Draft, f: FaceId| -> Vec<_> {
        let face = d.face(f).unwrap();
        let uses = face.record().loops.iter().flat_map(|l| &l.uses);
        uses.map(|u| u.bound.clone()).collect()
    };
    let stop = Stop::new();
    for states in [2.0e-6, 0.0] {
        let (mut d, f, _) = owed_uses(states);
        d.write_pcurves(f, &doc()).unwrap();
        written("exact", of(&d, f));

        let (mut d, f, _) = owed_uses(states);
        let mut budget = Budget::unlimited();
        d.write_pcurves_fitting(f, &doc(), Proofs::Prove, &mut budget, &stop)
            .unwrap();
        written("fitting", of(&d, f));

        let (mut d, f, _) = owed_uses(states);
        d.write_pcurves_projecting(f, &doc(), mm(1e-5), &mut budget, &stop)
            .unwrap();
        written("projecting", of(&d, f));

        let (d, f, given) = owed_uses(states);
        let face = d.face(f).unwrap();
        let loops: Vec<Vec<_>> = (face.record().loops.iter())
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        let (recs, _) = d
            .fitted_loops(
                face.surface(),
                &loops,
                &given,
                &doc(),
                Proofs::Prove,
                &mut budget,
                &stop,
            )
            .unwrap();
        let uses = recs.iter().flat_map(|l| &l.uses);
        written("given", uses.map(|u| u.bound.clone()).collect());
    }
}

/// Row PF8524: a fresh form's own record is joined to what is still owed, and settles only the
/// kinds its caller names.
#[test]
fn a_fresh_record_settles_what_its_caller_names() {
    use scx_brep::op::{afresh, of_pcurve_gap};
    let rec = |mm: f64, basis: Basis| {
        let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
        Some(Arc::new(Recorded { acc, basis }))
    };
    let told =
        |old: &Option<Arc<Recorded>>, new: Option<Arc<Recorded>>, settled: fn(Owed) -> bool| {
            afresh(old.as_deref(), new, settled).map(|r| (r.acc.length().mm(), r.basis))
        };
    let both = rec(2e-6, MADE.join(GAP));
    let fresh = || rec(3e-7, Basis::Measured);
    assert_eq!(told(&both, fresh(), of_pcurve_gap), Some((3e-7, MADE)));
    assert_eq!(told(&both, None, of_pcurve_gap), Some((0.0, MADE)));
    assert_eq!(told(&both, None, |_| false), Some((0.0, MADE.join(GAP))));
    // the fresh form owes its own gap where it only saw it
    let seen = rec(3e-7, GAP);
    assert_eq!(
        told(&both, seen, of_pcurve_gap),
        Some((3e-7, MADE.join(GAP)))
    );
    // nothing owed, or nothing left owed: the fresh record as it is
    for old in [None, rec(2e-6, Basis::Measured), rec(2e-6, GAP)] {
        assert_eq!(
            told(&old, fresh(), of_pcurve_gap),
            Some((3e-7, Basis::Measured))
        );
        assert_eq!(told(&old, None, of_pcurve_gap), None);
    }
}

/// A certified record of `bound` mm, as a fitted use has.
fn proved(bound: f64) -> Recorded {
    let cert = Cert {
        claim: Claim::CurveOnSurfaces,
        bound: mm(bound),
        method: Method::Interval,
        reads: Reads::NONE,
    };
    Recorded {
        acc: Accuracy::new(mm(bound)).unwrap(),
        basis: Basis::Certified(cert),
    }
}

/// `curve` over `over`, a use on `s` recording `bound`, moved by `m` whole periods: the record it
/// has then, the farthest its points on `s` moved and the farthest its points in uv stand from whole
/// periods on, at 65 places. `None` where it is declined, the use then as it was.
fn moved_on(
    s: &Surface,
    curve: &Curve2,
    over: Extent1d,
    m: [f64; 2],
    bound: Option<Recorded>,
) -> Option<(Option<Recorded>, [f64; 2])> {
    let mut d = Draft::new();
    let at = [Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)].map(|p| vertex(&mut d, p));
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let edge = edge(&mut d, line, span(0.0, 1.0), at);
    let geom = UseGeom::Pcurve {
        curve: curve.clone(),
        interval: over,
    };
    let mut u = EdgeUse::new(edge, Sense::Forward, geom);
    u.bound = bound.map(Arc::new);
    let before = u.clone();
    if scx_brep::pcurve::move_use(s, &mut u, m).is_none() {
        assert_eq!(u, before, "declined and changed");
        return None;
    }
    let UseGeom::Pcurve { curve: now, .. } = &u.geom else {
        panic!("a pcurve");
    };
    let [pu, pv] = [s.domain().u, s.domain().v].map(|d| d.period().unwrap_or(0.0));
    let mut far = [0.0_f64; 2];
    for i in 0..=64 {
        let t = over.min() + (over.max() - over.min()) * f64::from(i) / 64.0;
        let (p, q) = (curve.point(t), now.point(t));
        let off = Vec2::new((q.x - p.x) - m[0] * pu, (q.y - p.y) - m[1] * pv).length();
        let on = s.point(p).distance(s.point(q));
        assert!(on.is_finite() && off.is_finite());
        far = [far[0].max(on), far[1].max(off)];
    }
    Some((u.bound.as_deref().copied(), far))
}

/// `net` with its `u` or `v` run over `[0, turn]`, its period recorded there.
fn over_a_turn(net: &NurbsSurface<3>, axis: ParamAxis, turn: f64) -> NurbsSurface<3> {
    let scaled = |a: ParamAxis| {
        let k = net.knot_vector(a);
        let end = if a == axis { turn } else { k.ends().1 };
        let to = |t: &f64| {
            if *t == k.ends().1 {
                end
            } else {
                t / k.ends().1 * end
            }
        };
        KnotVector::new(k.degree(), k.knots().iter().map(to).collect()).unwrap()
    };
    let (u, v) = (scaled(ParamAxis::U), scaled(ParamAxis::V));
    let weights = net.weights().cloned();
    let net = NurbsSurface::new(u, v, net.points().clone(), weights).unwrap();
    net.with_period(axis).unwrap()
}

/// t2's 1294V: a line whose origin is `2^50` from the use it is drawn over. One turn is lost to the
/// origin's rounding (6.25 for `2 pi`), 0.03 mm on a unit cylinder, while the ends as evaluated show
/// a rounding. The record covers what the surface's points moved by: on the cylinder, and on nets
/// whose period is `2 pi` along `u` and along `v`, a turn on and a turn back, over a whole unit and over 1/8, certified before or stating nothing.
#[test]
fn a_line_moved_a_period_records_what_its_remote_origin_lost() {
    let h = fmath::powi(2.0, 50);
    let post = Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
    let net = |axis| Surface::Nurbs(Arc::new(over_a_turn(&turned_net(axis), axis, TAU)));
    for (s, along_v) in [
        (&Surface::Cylinder(post), false),
        (&net(ParamAxis::U), false),
        (&net(ParamAxis::V), true),
    ] {
        for (turns, to) in [(1.0, 1.0), (-1.0, 1.0), (1.0, 0.125), (-1.0, 0.125)] {
            let (o, d, m) = if along_v {
                (Point2::new(0.5, h), Vec2::new(0.0, 1.0), [0.0, turns])
            } else {
                (Point2::new(h, 0.5), Vec2::new(1.0, 0.0), [turns, 0.0])
            };
            let line = Curve2::Line(Line2::new(o, d).unwrap());
            for bound in [Some(proved(2.4e-14)), None] {
                let what = format!("along v {along_v}, {turns} turns, to {to}, {bound:?}");
                let (r, [far, _]) = moved_on(s, &line, span(-h, to - h), m, bound).unwrap();
                let r = r.unwrap_or_else(|| panic!("{what}: nothing recorded"));
                assert!(far > 0.02, "{what}: moved by {far:e}");
                assert!(r.acc.length().mm() >= far, "{what}: {r:?} for {far:e}");
                assert!(
                    matches!(r.basis, Basis::Certified(c) if c.bound == r.acc.length()),
                    "{what}: {r:?}"
                );
            }
        }
    }
}

/// Where the numbers a pcurve is moved by are of the size of the place it lies at, the move is a
/// rounding: an exact use stays one, and a certified one is certified still, by a rounding more. A
/// line, a spline and a spline whose weights are far apart, an angle's line and wave.
#[test]
fn a_use_moved_a_period_near_by_is_as_exact_as_it_was() {
    let s = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[0.1, 0.3], [0.7, 1.1], [1.3, 0.2]];
    let spline = |w: Option<Vec<f64>>| {
        let c = NurbsCurve::new(knots.clone(), points.clone(), w).unwrap();
        Curve2::Nurbs(Arc::new(c))
    };
    let arcs = Arcs::turn(s.domain().u.period().unwrap());
    let line = Line2::new(Point2::new(0.1, 0.3), Vec2::new(1.0, 0.5)).unwrap();
    let turn = AngleLine2::new(arcs, AngleAxis::U, 0.3, Sense::Forward, 0.2, 0.7).unwrap();
    let wave = scx_curve::AngleWave2::new(arcs, 0.3, Sense::Reversed, 0.2, 0.5, 0.1).unwrap();
    for (what, c) in [
        ("line", Curve2::Line(line)),
        ("spline", spline(None)),
        ("weighted", spline(Some(vec![1.0, 0.7, 1.0]))),
        ("weights far apart", spline(Some(vec![1.0, 1e-9, 1e6]))),
        ("angle", Curve2::AngleLine(turn)),
        ("wave", Curve2::AngleWave(wave)),
    ] {
        for m in [[1.0, 0.0], [-1.0, 0.0], [3.0, 0.0]] {
            let over = span(0.0, 1.0);
            let (none, _) = moved_on(&s, &c, over, m, None).unwrap();
            assert_eq!(none, None, "{what} {m:?}");
            let (r, [far, _]) = moved_on(&s, &c, over, m, Some(proved(1e-9))).unwrap();
            let r = r.unwrap();
            let grown = r.acc.length().mm() - 1e-9;
            assert!(
                (far..1e-12).contains(&grown),
                "{what} {m:?}: {grown:e}, {far:e}"
            );
            assert!(
                matches!(r.basis, Basis::Certified(_)),
                "{what} {m:?}: {r:?}"
            );
        }
    }
}

/// The other kinds and a rational spline read from remote numbers: a spline whose points stand at
/// `2^40`, its weights far apart, and an angle's line and wave that start there.
#[test]
fn a_remote_spline_or_angle_moved_a_period_records_what_it_lost() {
    let h = fmath::powi(2.0, 40);
    let s = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[h, 0.3], [h + 0.5, 1.1], [h + 1.0, 0.2]];
    let spline = |w: Option<Vec<f64>>| {
        let c = NurbsCurve::new(knots.clone(), points.clone(), w).unwrap();
        Curve2::Nurbs(Arc::new(c))
    };
    let arcs = Arcs::turn(s.domain().u.period().unwrap());
    let turn = AngleLine2::new(arcs, AngleAxis::U, h, Sense::Forward, 0.2, 0.7).unwrap();
    let wave = scx_curve::AngleWave2::new(arcs, h, Sense::Forward, 0.2, 0.5, 0.1).unwrap();
    for (what, c, over) in [
        ("spline", spline(None), span(0.0, 1.0)),
        (
            "weighted",
            spline(Some(vec![1.0, 0.7, 1.0])),
            span(0.0, 1.0),
        ),
        (
            "weights far apart",
            spline(Some(vec![1.0, 1e-6, 1e3])),
            span(0.0, 1.0),
        ),
        ("angle", Curve2::AngleLine(turn), span(-h, 1.0 - h)),
        ("wave", Curve2::AngleWave(wave), span(-h, 1.0 - h)),
    ] {
        for m in [[1.0, 0.0], [-1.0, 0.0]] {
            let (r, [far, off]) = moved_on(&s, &c, over, m, Some(proved(1e-9))).unwrap();
            let grown = r.unwrap().acc.length().mm() - 1e-9;
            // a point is read no nearer than its own remote parameter is, so what the pcurve lost
            // is asked in uv too: the wall's speed is 0.9 and more
            assert!(off > 1e-6, "{what} {m:?}: moved by {off:e}");
            assert!(
                grown >= far.max(0.9 * off),
                "{what} {m:?}: {grown:e} for {far:e}, {off:e}"
            );
        }
    }
}

/// An offset's partials have no enclosure: a rounding's move leaves a certified record with its
/// bound and no proof, an exact use exact, and a move that loses more is declined.
#[test]
fn a_move_with_no_enclosure_keeps_no_proof() {
    let at = |r: f64| Cylinder::new(Frame::WORLD, mm(r), Sense::Forward).unwrap();
    let turn = Surface::Cylinder(at(2.0)).domain().u.period().unwrap();
    let own = Surface::Cylinder(at(2.5)).domain().u.period().unwrap();
    let over = Extent2d::from_intervals(span(0.0, own), span(0.0, 1.0));
    // the offset's parameters are its base's
    let net = over_a_turn(&at(2.5).to_nurbs(&over).unwrap(), ParamAxis::U, turn);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let base = Surface::Cylinder(at(2.0));
    let o = Offset::from_net(base, mm(0.5), net, 1e-6, &mut budget, &stop).unwrap();
    let s = Surface::from(Procedural::new(Definition::Offset(o)).unwrap());
    let strip = Extent2d::from_intervals(span(0.5, 1.0), span(0.2, 0.4));
    assert!(s.domain().u.period().is_some());
    assert!(s.jet1_over(strip).is_none() && s.swept_jet_over(strip).is_none());

    let line = |x: f64| Curve2::Line(Line2::new(Point2::new(x, 0.3), Vec2::new(1.0, 0.0)).unwrap());
    let had = proved(1e-7);
    let Basis::Certified(cert) = had.basis else {
        panic!("certified");
    };
    let near = |bound| moved_on(&s, &line(0.5), span(0.0, 0.5), [1.0, 0.0], bound).unwrap();
    assert_eq!(near(None).0, None);
    let kept = near(Some(had)).0.unwrap();
    assert_eq!((kept.acc, kept.basis), (had.acc, Basis::Unproven(cert)));

    let h = fmath::powi(2.0, 50);
    for bound in [None, Some(had)] {
        let far = moved_on(&s, &line(h), span(-h, 1.0 - h), [1.0, 0.0], bound);
        assert_eq!(far, None, "{bound:?}");
    }
}

/// A cylinder's rim, three quarters of a turn long, as its chart's curve: the box of
/// the arc holds the axis, so the pcurve has no enclosure read whole. The move is a rounding like any
/// other: exact stays exact, certified stays certified.
#[test]
fn a_chart_curve_round_the_axis_moves_a_period_with_its_proof() {
    let s = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
    let at = Frame::new(Point3::new(0.0, 0.0, 0.5), Vec3::Z, Vec3::X).unwrap();
    let rim = Curve::Circle(Circle::new(at, mm(2.0), Sense::Forward).unwrap());
    let over = span(0.0, 1.5 * core::f64::consts::PI);
    // `u` is the arc's length at its ends and at every quarter
    let ends = [over.min(), over.max()].map(|t| Point2::new(2.0 * t, 0.5));
    let c = Arc::new(OnChart::new(rim, s.chart().unwrap(), over, ends).unwrap());
    let whole = c.enclose_over(over.min(), over.max());
    assert!(!(whole.x.is_finite() && whole.y.is_finite()), "{whole:?}");
    for m in [[1.0, 0.0], [-2.0, 0.0]] {
        let c = Curve2::OnChart(c.clone());
        assert_eq!(moved_on(&s, &c, over, m, None).unwrap().0, None);
        let (r, [far, _]) = moved_on(&s, &c, over, m, Some(proved(1e-9))).unwrap();
        let r = r.unwrap();
        let grown = r.acc.length().mm() - 1e-9;
        assert!((far..1e-12).contains(&grown), "{m:?}: {grown:e}, {far:e}");
        assert!(matches!(r.basis, Basis::Certified(_)), "{m:?}: {r:?}");
    }
}

/// t2's 1298T: the same rim at a parameter moved, and moved and stretched. A turn keeps that
/// parameter: the rim moved 0.99 mm where it was lost, under a record of 1e-9.
#[test]
fn a_chart_curve_at_a_moved_parameter_moves_a_period_with_its_proof() {
    let s = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
    let at = Frame::new(Point3::new(0.0, 0.0, 0.5), Vec3::Z, Vec3::X).unwrap();
    let rim = Curve::Circle(Circle::new(at, mm(2.0), Sense::Forward).unwrap());
    let over = span(0.0, 1.5 * core::f64::consts::PI);
    let ends = [over.min(), over.max()].map(|t| Point2::new(2.0 * t, 0.5));
    let c = OnChart::new(rim, s.chart().unwrap(), over, ends).unwrap();
    for (by, stretch) in [(0.5, 1.0), (0.5, 2.5)] {
        let by = scx_curve::ParamShift::try_affine(by, stretch).unwrap();
        let c = Curve2::OnChart(Arc::new(c.reparametrized(by).unwrap()));
        let over = by.extent(over).unwrap();
        for m in [[1.0, 0.0], [-2.0, 0.0], [0.0, 0.0]] {
            let (r, [far, _]) = moved_on(&s, &c, over, m, None).unwrap();
            assert_eq!(r, None, "{by:?} {m:?}");
            assert!(far < 1e-12, "{by:?} {m:?}: {far:e}");
            let (r, [far, _]) = moved_on(&s, &c, over, m, Some(proved(1e-9))).unwrap();
            let r = r.unwrap();
            let grown = r.acc.length().mm() - 1e-9;
            assert!(
                (far..1e-12).contains(&grown),
                "{by:?} {m:?}: {grown:e}, {far:e}"
            );
            assert!(matches!(r.basis, Basis::Certified(_)), "{m:?}: {r:?}");
        }
    }
}

/// t2's 1297W: a rational line across `v = 0` whose stored numerators are `1.5 * 2^45` either way, moved
/// a turn along `u`. Its `v` is not moved, and is the same numbers after: a product made again from
/// the divided point is a rounding larger, 0.0046 mm where the two cancel.
#[test]
fn a_coordinate_not_moved_keeps_its_stored_numbers() {
    let s = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
    let h = 1.5 * fmath::powi(2.0, 45);
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let weights = vec![0.71, 1.0];
    let c = NurbsCurve::from_homogeneous(knots, vec![[0.0, h], [1.0, -h]], weights).unwrap();
    let periods = [s.domain().u.period(), s.domain().v.period()];
    let c = Curve2::Nurbs(Arc::new(c));
    assert_eq!(c.point(0.5).y, 0.0);
    for m in [[1.0, 0.0], [-3.0, 0.0]] {
        let now = shifted(&c, m, periods).unwrap();
        assert_eq!(now.point(0.5).y, 0.0, "{m:?}");
        for bound in [None, Some(proved(1e-9))] {
            let (r, [far, _]) = moved_on(&s, &c, span(0.0, 1.0), m, bound).unwrap();
            let had = bound.map_or(0.0, |b| b.acc.length().mm());
            let grown = r.map_or(0.0, |r| r.acc.length().mm()) - had;
            assert!(
                grown.max(1e-13) >= far,
                "{m:?} {bound:?}: {grown:e} for {far:e}"
            );
        }
    }
}

/// t2's 1297W: a pcurve that turns about its own angle moves by a period of the surface only where its
/// chart's turn is that period. An angle's line and wave of turn 1 on a cylinder whose turn is
/// `4 pi`, and the chart curve of a cylinder half as large, are not moved, whatever they record; along
/// the axis, which has no period, nothing moves.
#[test]
fn a_chart_with_another_turn_is_not_moved() {
    let post =
        |r: f64| Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
    let s = post(2.0);
    let period = s.domain().u.period().unwrap();
    let lines = |arcs: Arcs| {
        let line = AngleLine2::new(arcs, AngleAxis::U, 0.0, Sense::Forward, 0.2, 0.7).unwrap();
        let wave = scx_curve::AngleWave2::new(arcs, 0.0, Sense::Forward, 0.2, 0.5, 0.1).unwrap();
        [Curve2::AngleLine(line), Curve2::AngleWave(wave)]
    };
    let rim = |r: f64| {
        let circle = Curve::Circle(Circle::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
        let ends = [Point2::new(0.0, 0.0), Point2::new(r, 0.0)];
        let c = OnChart::new(circle, post(r).chart().unwrap(), span(0.0, 1.0), ends);
        Curve2::OnChart(Arc::new(c.unwrap()))
    };
    let over = span(0.0, 1.0);
    let other = [lines(Arcs::turn(1.0)).to_vec(), vec![rim(1.0)]].concat();
    let own = [lines(Arcs::turn(period)).to_vec(), vec![rim(2.0)]].concat();
    for bound in [None, Some(proved(1e-9))] {
        for c in &other {
            for m in [[1.0, 0.0], [-1.0, 0.0]] {
                assert_eq!(moved_on(&s, c, over, m, bound), None, "{c:?} {m:?}");
            }
        }
        for c in &own {
            let (r, [far, _]) = moved_on(&s, c, over, [1.0, 0.0], bound).unwrap();
            assert!(far < 1e-13, "{c:?}: {far:e}");
            assert_eq!(r.is_some(), bound.is_some(), "{c:?}");
        }
        for c in other.iter().chain(&own) {
            let (r, [far, _]) = moved_on(&s, c, over, [0.0, 1.0], bound).unwrap();
            assert_eq!((r, far), (bound, 0.0), "{c:?}");
        }
    }
}

/// A hyperbola's row, its own parameter along `v` and its other coordinate the turn: that one moves
/// as a line's does, near by to a rounding and from `2^50` with what it lost recorded. Its own
/// parameter has no period and no move.
#[test]
fn a_boost_line_moves_its_turn_and_not_its_own_parameter() {
    let s = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
    let boosts = scx_curve::Boosts::new(0.0, 1.0, 2).unwrap();
    let row = |axis, start: f64, other: f64| {
        let c = scx_curve::BoostLine2::new(boosts, axis, start, Sense::Forward, other, 1.0);
        Curve2::BoostLine(c.unwrap())
    };
    let h = fmath::powi(2.0, 50);
    let near = row(AngleAxis::V, 0.0, 0.5);
    let far_off = row(AngleAxis::V, h, h);
    for m in [[1.0, 0.0], [-1.0, 0.0]] {
        let over = span(0.0, 1.0);
        assert_eq!(moved_on(&s, &near, over, m, None).unwrap().0, None);
        let (r, [far, _]) = moved_on(&s, &near, over, m, Some(proved(1e-9))).unwrap();
        let grown = r.unwrap().acc.length().mm() - 1e-9;
        assert!((far..1e-12).contains(&grown), "{m:?}: {grown:e}, {far:e}");
        for bound in [None, Some(proved(1e-9))] {
            let (r, [far, _]) = moved_on(&s, &far_off, span(-h, 1.0 - h), m, bound).unwrap();
            assert!(far > 0.02, "{m:?}: moved by {far:e}");
            assert!(r.unwrap().acc.length().mm() >= far, "{m:?}: {far:e}");
        }
        let own = row(AngleAxis::U, 0.0, 0.5);
        assert_eq!(moved_on(&s, &own, over, m, Some(proved(1e-9))), None);
    }
}

/// A hole a cut left as it was is drawn a turn on beside a new outline, and is never written again: what
/// its uses record covers what the move's rounding did to their points. One side is a line whose origin is
/// `2^50` from the hole, which one turn moves by 6.25 for `2 pi`; the others lose a rounding (#2478).
#[test]
fn a_kept_loop_records_what_its_move_lost() {
    use scx_brep::pcurve::{ExactLoop, placed};
    let h = fmath::powi(2.0, 50);
    let post = Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
    let s = Surface::Cylinder(post);
    let mut d = Draft::new();
    let at = [Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)].map(|p| vertex(&mut d, p));
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let e = edge(&mut d, line, span(0.0, 1.0), at);
    let used = |o: [f64; 2], way: [f64; 2], over: Extent1d, bound: Option<Recorded>| {
        let to = Vec2::new(way[0], way[1]);
        let curve = Curve2::Line(Line2::new(Point2::new(o[0], o[1]), to).unwrap());
        let geom = UseGeom::Pcurve {
            curve,
            interval: over,
        };
        let mut u = EdgeUse::new(e, Sense::Forward, geom);
        u.bound = bound.map(Arc::new);
        u
    };
    // a square from (x, 0.5) to (x + 1, 1.5), its first side's line from `from` before its start
    let square = |x: f64, from: f64, bound: Option<Recorded>| {
        let unit = span(0.0, 1.0);
        LoopRecord::new(vec![
            used([x - from, 0.5], [1.0, 0.0], span(from, from + 1.0), bound),
            used([x + 1.0, 0.5], [0.0, 1.0], unit, bound),
            used([x + 1.0, 1.5], [-1.0, 0.0], unit, bound),
            used([x, 1.5], [0.0, -1.0], unit, bound),
        ])
    };
    let on = |u: &EdgeUse, t: f64| match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            s.point(curve.point(interval.min() + t * (interval.max() - interval.min())))
        }
        UseGeom::Point(_) => panic!("a pcurve"),
    };
    for bound in [Some(proved(2.4e-14)), None] {
        let hole = square(0.5, -h, bound);
        let outline = |x: f64| ExactLoop::kept(&s, square(x, 0.0, None)).unwrap();
        // beside it already: as it is
        let kept = ExactLoop::kept(&s, hole.clone()).unwrap();
        assert_eq!(
            placed(&s, vec![outline(0.0), kept.clone()]).unwrap()[1],
            hole
        );
        let moved = placed(&s, vec![outline(TAU), kept]).unwrap().remove(1);
        for (i, (was, now)) in hole.uses.iter().zip(&moved.uses).enumerate() {
            let far = (0..=16)
                .map(|k| f64::from(k) / 16.0)
                .map(|t| on(was, t).distance(on(now, t)))
                .fold(0.0, f64::max);
            assert_eq!(far > 0.02, i == 0, "side {i}: {far:e}");
            let had = bound.map_or(0.0, |r| r.acc.length().mm());
            match now.bound.as_deref() {
                Some(r) => assert!(r.acc.length().mm() >= far.max(had), "side {i}: {r:?}"),
                None => assert!(bound.is_none() && far < 1e-14, "side {i}: {far:e}"),
            }
        }
    }
}

/// The use of a square of half a unit that runs clockwise as a hole does, from `(u, 0.25)`: along +u from
/// a line `from` before it, then up and back. Each records `bound`.
fn half_square(u: f64, from: f64, bound: Option<Recorded>) -> LoopRecord {
    let mut d = Draft::new();
    let at = [Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)].map(|p| vertex(&mut d, p));
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let e = edge(&mut d, line, span(0.0, 1.0), at);
    let right = u + 0.5;
    let sides = [
        ([u - from, 0.75], [1.0, 0.0], span(from, from + (right - u))),
        ([right, 0.75], [0.0, -1.0], span(0.0, 0.5)),
        ([right, 0.25], [-1.0, 0.0], span(0.0, right - u)),
        ([u, 0.25], [0.0, 1.0], span(0.0, 0.5)),
    ];
    let used = |(o, way, interval): ([f64; 2], [f64; 2], Extent1d)| {
        let to = Vec2::new(way[0], way[1]);
        let curve = Curve2::Line(Line2::new(Point2::new(o[0], o[1]), to).unwrap());
        let geom = UseGeom::Pcurve { curve, interval };
        let mut u = EdgeUse::new(e, Sense::Forward, geom);
        u.bound = bound.map(Arc::new);
        u
    };
    LoopRecord::new(sides.map(used).to_vec())
}

/// The farthest each use of `hole` moves where it is kept beside an outline one turn on, and what it
/// records then; `None` where it is declined, by its own call and by [`placed`] alike.
fn kept_a_turn_on(s: &Surface, hole: &LoopRecord) -> Option<Vec<(f64, Option<Recorded>)>> {
    use scx_brep::pcurve::{ExactLoop, PcurveWriteError, placed};
    let turn = s.domain().u.period().unwrap();
    let first = {
        let mut on = hole.clone();
        for u in &mut on.uses {
            u.geom = scx_brep::pcurve::moved_by_periods(s, &u.geom, [1.0, 0.0]).unwrap();
        }
        ExactLoop::kept(s, on).unwrap()
    };
    let kept = ExactLoop::kept(s, hole.clone()).unwrap();
    let whole = placed(s, vec![first.clone(), kept.clone()]);
    let moved = match kept.clone().beside(s, &first) {
        Ok(l) => {
            assert_eq!(whole.unwrap()[1], *l.record());
            // it lies there now, and is moved no more
            assert_eq!(placed(s, vec![first, l.clone()]).unwrap()[1], *l.record());
            l.into_record()
        }
        Err(l) => {
            assert_eq!(l, kept, "declined and changed");
            assert!(matches!(whole, Err(PcurveWriteError::NeedsFit { .. })));
            return None;
        }
    };
    let on = |u: &EdgeUse, t: f64| match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            let p = curve.point(interval.min() + t * (interval.max() - interval.min()));
            (p, s.point(p))
        }
        UseGeom::Point(_) => panic!("a pcurve"),
    };
    let uses = hole.uses.iter().zip(&moved.uses);
    Some(
        uses.map(|(was, now)| {
            let far = (0..=16).map(|k| f64::from(k) / 16.0).map(|t| {
                let ((p, at), (q, to)) = (on(was, t), on(now, t));
                assert!(((q.x - p.x) / turn - 1.0).abs() < 0.5);
                at.distance(to)
            });
            (far.fold(0.0, f64::max), now.bound.as_deref().copied())
        })
        .collect(),
    )
}

/// A cylinder's offset has no enclosure of its partials: a hole kept there is not moved, however far its
/// line's origin lies from it, as no bound is proved of the move (#2520's review: 0.04 mm for an origin
/// `2^50` out, still recorded as certified within 2.4e-14).
#[test]
fn a_kept_loop_with_no_proof_of_its_move_is_declined() {
    let post = Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, TAU, 2.0).unwrap();
    let post = Surface::Cylinder(post);
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    let offset = Offset::new(post.clone(), mm(0.25), over, 1e-4, budget, &stop).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(offset).unwrap()));
    for bound in [Some(proved(2.4e-14)), None] {
        for power in [0, 27, 38, 50] {
            let from = if power == 0 {
                0.0
            } else {
                -fmath::powi(2.0, power)
            };
            let hole = half_square(0.5, from, bound);
            assert_eq!(kept_a_turn_on(&s, &hole), None, "2^{power}");
            // on the cylinder itself the move is proved
            for (far, r) in kept_a_turn_on(&post, &hole).unwrap() {
                let told = r.map_or(1e-14, |r| r.acc.length().mm());
                assert!(told >= far, "2^{power}: {told:e}, not {far:e}");
            }
        }
    }
}

/// A hole put beside one outline and then given with another is asked again: it lies nearest the one it
/// is given with, also a turn back, and its record covers both moves (#2520's review: it stayed a whole
/// turn off).
#[test]
fn a_kept_loop_put_beside_one_outline_is_moved_on_beside_another() {
    use scx_brep::pcurve::{ExactLoop, placed};
    let post = Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
    let s = Surface::Cylinder(post);
    let at = |u: f64| ExactLoop::kept(&s, half_square(u, 0.0, None)).unwrap();
    let start = |l: &LoopRecord| match &l.uses[0].geom {
        UseGeom::Pcurve { curve, interval } => curve.point(interval.min()).x,
        UseGeom::Point(_) => panic!("a pcurve"),
    };
    let had = 2.4e-14;
    let hole = ExactLoop::kept(&s, half_square(0.5, 0.0, Some(proved(had)))).unwrap();
    let on = hole.beside(&s, &at(0.5 + TAU)).unwrap();
    assert!((start(on.record()) - 0.5 - TAU).abs() < 1e-14);
    for (u, turns) in [
        (0.5, 0.0),
        (1.5, 0.0),
        (0.5 + TAU, 1.0),
        (0.5 + 3.0 * TAU, 3.0),
    ] {
        let again = on.clone().beside(&s, &at(u)).unwrap().into_record();
        assert_eq!(placed(&s, vec![at(u), on.clone()]).unwrap()[1], again);
        assert!((start(&again) - 0.5 - turns * TAU).abs() < 1e-13, "{u}");
        if turns == 1.0 {
            assert_eq!(again, *on.record());
        }
        for (first, last) in on.record().uses.iter().zip(&again.uses) {
            let [first, last] =
                [first, last].map(|u| u.bound.as_deref().unwrap().acc.length().mm());
            assert!(first >= had && last >= first, "{u}: {first:e}, {last:e}");
        }
    }
}

/// A net closed to 3e-6 steps there at its cut, which its partials do not show. A hole whose side ends one
/// number short of the cut stands on it a turn on, and so 3e-6 off: its record covers that, also where it
/// had none (#2520's review: certified within 3.5e-14). Starting one number on it moves by nothing, and
/// where the net's ends are the same there is no step.
#[test]
fn a_kept_loop_records_the_step_at_a_net_s_cut() {
    let tube = |gap: f64| {
        let rows = [
            [0.25, 0.0],
            [0.0, 0.25],
            [-0.25, 0.0],
            [0.0, -0.25],
            [0.25, -gap],
        ];
        let pts = (rows.iter())
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 4096.0]])
            .collect();
        let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
        let up = vec![0.0, 0.0, 1.0, 1.0];
        let [ku, kv] = [knots, up].map(|k| KnotVector::new(1, k).unwrap());
        let net = NurbsSurface::new(ku, kv, Net::new(5, 2, pts).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()))
    };
    for (gap, u, steps) in [
        (3e-6, 3.5_f64.next_down(), true),
        (3e-6, 3.5, false),
        (3e-6, 1.25, false),
        (0.0, 3.5_f64.next_down(), false),
    ] {
        for bound in [Some(proved(2.4e-14)), None] {
            let told = kept_a_turn_on(&tube(gap), &half_square(u, 0.0, bound)).unwrap();
            for (i, (far, r)) in told.into_iter().enumerate() {
                let r = r.map_or(0.0, |r| r.acc.length().mm());
                // the points' own rounding, 4096 up, aside
                assert!(r >= far - 1e-12, "{gap:e} {u} {i}: {r:e}, not {far:e}");
                assert!(
                    r < if steps || u >= 3.5 && gap > 0.0 {
                        3.1e-6
                    } else {
                        1e-10
                    },
                    "{r:e}"
                );
                if steps && i == 1 {
                    assert!(far > 2.9e-6, "{far:e}");
                }
            }
        }
    }
}

/// [`cap`] with the seam of its ball's face `off` round from where its rim starts, as a stitch
/// leaves it that took the rim of the face beside. The face spans more than a turn, so the writer
/// straightens the seam's two uses and turns the uses beside them, the pole's too. With the face,
/// its rim, its seam, the pole's edge and the pole's vertex.
fn seam_off_its_rim(off: f64) -> (Draft, FaceId, [EdgeId; 3], VertexId) {
    let mut d = cap(Frame::WORLD, 1.0, 0.3);
    let face = d.faces().next().unwrap();
    let f = face.id();
    let edges: Vec<EdgeId> = face.uses().map(|u| u.edge().unwrap().id()).collect();
    let pole = d.edge(edges[2]).unwrap().start().unwrap().id();
    let seam = d.edge(edges[1]).unwrap();
    let Some(EdgeShape::Curve { interval, .. }) = seam.shape() else {
        panic!("the seam has a curve")
    };
    let (sin, cos) = (fmath::sin(off), fmath::cos(off));
    let (x, z) = (Vec3::new(cos, sin, 0.0), Vec3::new(sin, -cos, 0.0));
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
    let meridian = Curve::Circle(Circle::new(at, mm(1.0), FWD).unwrap());
    let interval = *interval;
    d.attach_curve(edges[1], meridian, interval).unwrap();
    (d, f, [edges[0], edges[1], edges[2]], pole)
}

/// A seam that ends `h` short of the pole leaves the pole's use on a circle of radius `h` about it,
/// and its collapsed edge's vertex may lie anywhere beside that end. The use is turned only where the
/// whole circle is proved within what the check allows, 1e-5 each for the use, the edge and the
/// vertex: its far side is up to `2 h` from the vertex. Past that the write is refused, and changes
/// nothing (#4631).
#[test]
fn a_pole_use_that_runs_round_a_circle_is_turned_only_within_its_vertexs_reach() {
    let uses = |d: &Draft, f: FaceId| -> Vec<(EdgeId, UseGeom)> {
        let face = d.face(f).unwrap();
        let uses = face.record().loops.iter().flat_map(|l| &l.uses);
        uses.map(|u| (u.edge, u.geom.clone())).collect()
    };
    // The fixture, its vertex `round` from the seam's end about the axis.
    let short_of = |off: f64, h: f64, round: f64| {
        let (mut d, f, edges, north) = seam_off_its_rim(off);
        let Some(EdgeShape::Curve { curve, interval }) = d.edge(edges[1]).unwrap().shape() else {
            panic!("the seam has a curve")
        };
        let (curve, to) = (curve.clone(), span(interval.min(), interval.max() - h));
        d.attach_curve(edges[1], curve, to).unwrap();
        let (r, z) = (fmath::sin(h), fmath::cos(h));
        let at = off + round;
        let p = Point3::new(r * fmath::cos(at), r * fmath::sin(at), z);
        d.vertex_mut(north).unwrap().point = p;
        (d, f, edges[2], p)
    };
    let (eighth, stop) = (core::f64::consts::FRAC_PI_8, Stop::new());
    for off in [3e-6, -3e-6] {
        for round in [eighth, -eighth, 0.0] {
            for (h, held) in [(1.49e-5, true), (1.51e-5, false), (1.54e-5, false)] {
                let (mut d, f, pole, p) = short_of(off, h, round);
                let given = uses(&d, f);
                let write = |d: &mut Draft, limit: u64, stop: &Stop| {
                    let mut work = Budget::new(limit);
                    let out = d.write_pcurves_projecting(f, &doc(), mm(1e-5), &mut work, stop);
                    (out.map(|o| o.len()), work.used())
                };
                let what = format!("seam {off}, {h} short, vertex {round} round");
                let (out, work) = write(&mut d, u64::MAX, &stop);
                if !held {
                    assert_eq!(out, Err(PcurveWriteError::Pending { edge: pole }), "{what}");
                    assert_eq!(
                        uses(&d, f),
                        given,
                        "{what}: a refused write changes nothing"
                    );
                    continue;
                }
                out.unwrap_or_else(|e| panic!("{what}: {e}"));
                let face = d.face(f).unwrap();
                let turned = face.uses().nth(2).unwrap();
                let UseGeom::Pcurve { curve, interval } = turned.geom() else {
                    panic!("{what}: a point")
                };
                let far = (0..=1000)
                    .map(|k| interval.min() + interval.length() * f64::from(k) / 1000.0)
                    .map(|t| face.surface().point(curve.point(t)).distance(p))
                    .fold(0.0, f64::max);
                assert!((1.99 * h..3e-5).contains(&far), "{what}: {far}");
                // A grant the proof of the circle takes more than, and a stop, end as themselves.
                assert!(work > 10, "{what}: {work}");
                let (mut d, f2, ..) = short_of(off, h, round);
                assert_eq!(f2, f);
                let cut = write(&mut d, 10, &stop).0.unwrap_err();
                assert!(
                    matches!(cut, PcurveWriteError::Gap { edge, cause: GapError::Undecided {
                        why: Short::Exhausted(_), .. } } if edge == pole),
                    "{what}: {cut:?}"
                );
                let set = Stop::new();
                set.set();
                let cut = write(&mut d, u64::MAX, &set).0.unwrap_err();
                assert!(
                    matches!(cut, PcurveWriteError::Gap { edge, cause: GapError::Undecided {
                        why: Short::Stopped, .. } } if edge == pole),
                    "{what}: {cut:?}"
                );
                assert_eq!(uses(&d, f), given, "{what}: neither changes anything");
            }
        }
    }
}

/// The writer that puts a seam on one pair of lines turns the pole's edge beside it along, and
/// that edge has no curve to be measured against (#4631). Only the pole's own edge is let
/// through: one that has a length and no curve stops the write and changes nothing, whether its
/// curve is still to come or it is called collapsed between two vertices.
#[test]
fn an_edge_with_a_length_and_no_curve_beside_a_seam_stops_the_writer() {
    let (stop, within) = (Stop::new(), mm(1e-5));
    let written = |d: &mut Draft, f: FaceId| {
        d.write_pcurves_projecting(f, &doc(), within, &mut Budget::unlimited(), &stop)
    };
    let uses = |d: &Draft, f: FaceId| -> Vec<(EdgeId, UseGeom)> {
        let face = d.face(f).unwrap();
        let uses = face.record().loops.iter().flat_map(|l| &l.uses);
        uses.map(|u| (u.edge, u.geom.clone())).collect()
    };
    for off in [3e-6, -3e-6, 6e-6] {
        // The pole's own edge: the seam and the pole's use are moved, and the body is whole.
        let (mut d, f, [rim, seam, pole], _) = seam_off_its_rim(off);
        let given = uses(&d, f);
        let out = written(&mut d, f).unwrap();
        assert!(out.iter().all(|p| [rim, seam].contains(&p.edge)));
        let now = uses(&d, f);
        assert_eq!(now[2].0, pole);
        for k in [1, 2, 3] {
            assert_ne!(now[k].1, given[k].1, "use {k} is turned");
        }
        d.finish(&doc()).unwrap_or_else(|e| panic!("{}", e.cause));

        // In its place an edge to a vertex beside the pole, its curve not there yet, or never.
        for (to_come, beside) in [
            (true, 1.0),
            (true, 1e-3),
            (true, 2e-5),
            (false, 1.0),
            (false, 1e-3),
            (false, 2e-5),
        ] {
            let (mut d, f, [_, _, pole], north) = seam_off_its_rim(off);
            let w = vertex(&mut d, Point3::new(beside, 0.0, 1.0));
            let long = if to_come {
                d.add_edge_pending([north, w]).unwrap()
            } else {
                d.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [north, w]))
                    .unwrap()
            };
            d.edit_face(f, |rec| {
                for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge == pole {
                        u.edge = long;
                    }
                }
            })
            .unwrap();
            let given = uses(&d, f);
            let refused = written(&mut d, f).unwrap_err();
            assert_eq!(refused, PcurveWriteError::Pending { edge: long });
            assert_eq!(uses(&d, f), given, "a refused write changes nothing");
        }
    }
}
