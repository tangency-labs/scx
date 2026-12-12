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
    Between, Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, FitCause,
    Given, PcurveWriteError, RegionId, ShellId, ShellRecord, UseGeom, UvSide, VertexId,
    VertexRecord, between_samples, undecided, within_reach,
};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Circle, Circle2, Curve, Curve2, Line, OnChart};
use scx_num::budget::{Budget, Stop};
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
    Aim, Closed, Cone, Cylinder, Definition, GapRoute, Offset, Plane, Procedural, Sphere, Surface,
    Torus, pcurve_gap_route, pcurve_of,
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
    assert_eq!(got, PcurveWriteError::PoleNeedsEdge { lp: 0, at: 1 });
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
    for off in [0.6 * zone, zone, 1.5 * zone, 1.9 * zone] {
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
            let off = written(s, at(1.0));
            assert!(
                matches!(off, Err(PcurveWriteError::PastReach { .. })),
                "{off:?}"
            );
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
    assert_eq!(own, Between::Exact);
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
        matches!(got, Between::Exact | Between::Within(_)),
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
    let side =
        Curve2::Line(scx_curve::Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let row = |h: f64| {
        spline(
            1,
            (0..=16)
                .map(|k| [f64::from(k), 0.0, if k % 2 == 1 { h } else { 0.0 }])
                .collect(),
        )
    };
    let (over, zone) = (span(0.0, 1.0), doc().resolution().zone());
    assert_eq!(
        between_samples(&s, &side, &row(0.0), over, zone, zone),
        Between::Exact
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
    let near = |b: &Between| matches!(b, Between::Exact | Between::Within(_));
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
            Between::Exact | Between::Within(_) => near(&short),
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
    let side =
        Curve2::Line(scx_curve::Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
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
}

/// [`off_corner`], its second side `side`.
fn off_corner_with(acc: Option<f64>, end: bool, side: Side) -> ([Point2; 2], [Option<f64>; 2]) {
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
        // At 0 the curve is (P0 + 3 P1 + 3 P2 + P3) / 8 = (1, 0, 0), exactly.
        Side::Inner => bezier(
            -1.0,
            vec![
                [2.0, -1.75, 0.0],
                [1.5, -0.5, 0.0],
                [0.5, 0.75, 0.0],
                [0.0, 1.0, 0.0],
            ],
        ),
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
    let uses = &d.face(f).unwrap().record().loops[0].uses;
    let end = |u: &scx_brep::EdgeUse, last: bool| match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            curve.point(if last { interval.max() } else { interval.min() })
        }
        UseGeom::Point(p) => *p,
    };
    let bound = |u: &scx_brep::EdgeUse| u.bound.as_ref().map(|r| r.acc.length().mm());
    (
        [end(&uses[0], true), end(&uses[1], false)],
        [bound(&uses[0]), bound(&uses[1])],
    )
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
/// `d cos 45`): the fitting writer takes PF46's route, the projection's exact form or else a
/// fit, never the cone's parallel at that height, whose gap is the radial `d`, `1 / cos 45`
/// more than the normal distance (near-review-1's repro of PF2899's first build, where the
/// parallel came in after the chart's projection read `Inexact`). The near circle is picked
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
        // Fitted (the parallel is an exact form, no fits: the first build took it at the
        // radial gap, 9.05e-6 at d 9e-6), no closer than the normal distance, within the sum.
        assert!(f.fits > 0, "{d}: {f:?}");
        let normal = d * core::f64::consts::FRAC_1_SQRT_2;
        assert!(f.bound >= normal * (1.0 - 1e-6), "{d}: {f:?}");
        assert!(f.bound <= 2e-5, "{d}: {f:?}");
    }
}
