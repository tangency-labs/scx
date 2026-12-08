// Written for solidcorex. Apache-2.0.
//! `Draft::transform` on every generated body (research 63 §6.5 BR6): the identity, rigid
//! motions, uniform scales and mirrors finish, move every point as the map does, keep
//! their boxes around the result and report every record as replaced in its geometry; a
//! map back undoes them, to the bit where the edits are exact; a surface of revolution under
//! a map that is not a similarity becomes a NURBS face and its pcurves are refitted.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{
    Brep, Carry, Changes, Document, Edge, EdgeShape, Face, FaceRecord, FaceSide, Touch,
    TransformError, UseGeom, Vertex, carry,
};
use scx_curve::Curve2;
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::pcurve_of;
use scx_testkit::bodies::{Kind, generate};

fn doc() -> Document {
    Document::default()
}

fn body(kind: Kind, seed: u64, size: usize) -> Brep {
    let g = generate(kind, seed, size).unwrap();
    g.draft.finish(&doc()).unwrap().0
}

fn moved(b: &Brep, a: &Affine) -> (Brep, Changes) {
    let mut d = b.edit();
    d.transform(a, &doc()).unwrap();
    d.finish(&doc())
        .unwrap_or_else(|u| panic!("finish after the map: {}", u.cause))
}

fn rigid() -> Affine {
    let turn =
        Affine::rotation(Point3::new(0.3, -1.2, 0.7), Vec3::new(1.0, 2.0, -0.5), 0.9).unwrap();
    Affine::translation(Vec3::new(4.0, -3.5, 12.25)) * turn
}

fn scale(k: f64) -> Affine {
    Affine::uniform_scaling(Point3::new(1.5, -0.25, 2.0), k).unwrap()
}

fn mirror() -> Affine {
    Affine::reflection(Point3::new(0.5, 1.0, -2.0), Vec3::new(0.3, -1.0, 0.8)).unwrap()
}

/// Every point of the body to compare: vertices, and nine samples along each edge.
fn samples(b: &Brep) -> Vec<Point3> {
    let mut out: Vec<Point3> = b.vertices().map(Vertex::point).collect();
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=8 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0;
                out.push(curve.point(t));
            }
        }
    }
    out
}

fn holds(b: Extent3d, p: Point3) -> bool {
    let (lo, hi) = (b.min(), b.max());
    (lo.x..=hi.x).contains(&p.x) && (lo.y..=hi.y).contains(&p.y) && (lo.z..=hi.z).contains(&p.z)
}

/// What every map but the identity must give: the same topology, each point where the map
/// takes it, boxes around the moved body, and every record replaced in its geometry.
fn check_moved(kind: Kind, b: &Brep, a: &Affine, tol: f64) {
    let (m, changes) = moved(b, a);
    let name = kind.name();
    assert_eq!(
        (m.faces().len(), m.edges().len(), m.vertices().len()),
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        "{name}"
    );
    // Each point (vertices, edge samples) is the old one's image.
    let before = samples(b);
    let after = samples(&m);
    let reach = tol
        * (1.0
            + before
                .iter()
                .map(|p| p.to_vec().length())
                .fold(0.0, f64::max));
    for (p, q) in before.iter().zip(&after) {
        assert!(
            (a.apply(*p) - *q).length() <= reach,
            "{name}: {p:?} -> {q:?}"
        );
    }
    // Each use's pcurve lies on its moved edge: S'(p(t)) = C'(t).
    for f in m.faces() {
        for l in f.loops() {
            for u in l.uses() {
                let rec = u.record();
                if let (UseGeom::Pcurve { curve, interval }, EdgeShape::Curve { curve: c, .. }) =
                    (&rec.geom, u.edge().shape())
                {
                    for i in 0..=4 {
                        let t =
                            interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4.0;
                        let on = f.surface().point(curve.point(t));
                        assert!((on - c.point(t)).length() <= reach, "{name}: {:?}", f.id());
                    }
                }
            }
        }
    }
    // The boxes after the map still hold the body: the body's box every sample, each
    // edge's box its own samples, each face's box its edges' samples.
    let bbox = m.bounding_box().unwrap();
    for p in &after {
        assert!(holds(bbox, *p), "{name}: body box");
    }
    for e in m.edges() {
        let eb = e.bounding_box().unwrap();
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=16 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
                assert!(holds(eb, curve.point(t)), "{name}: edge box");
            }
        }
        for v in [e.start(), e.end()] {
            assert!(holds(eb, v.point()), "{name}: edge box at its vertex");
        }
    }
    for f in m.faces() {
        let fb = f.bounding_box().unwrap();
        for l in f.loops() {
            for u in l.uses() {
                if let UseGeom::Pcurve { curve, interval } = &u.record().geom {
                    for i in 0..=8 {
                        let t =
                            interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0;
                        assert!(
                            holds(fb, f.surface().point(curve.point(t))),
                            "{name}: face box"
                        );
                    }
                }
            }
        }
    }
    // Under a mirror each face's sides swap and each edge's fins reverse.
    let mirrored = {
        let (x, y, z) = (a.x_axis(), a.y_axis(), a.z_axis());
        x.dot(y.cross(z)) < 0.0
    };
    for (f, g) in b.faces().zip(m.faces()) {
        let sides = |f: Face<'_>| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).id());
        let mut want = sides(f);
        if mirrored {
            want.reverse();
        }
        assert_eq!(sides(g), want, "{name}: sides");
    }
    for (e, g) in b.edges().zip(m.edges()) {
        let mut want: Vec<_> = e.fins().collect();
        if mirrored {
            want.reverse();
        }
        assert_eq!(g.fins().collect::<Vec<_>>(), want, "{name}: fins");
    }
    // Every record is replaced in its geometry; nothing else happened.
    assert_eq!(changes.faces.replaced.len(), b.faces().len(), "{name}");
    // A collapsed edge has no geometry to move: it is replaced only where its bound moves.
    let curved = b
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        .count();
    assert!(changes.edges.replaced.len() >= curved, "{name}");
    assert_eq!(
        changes.vertices.replaced.len(),
        b.vertices().len(),
        "{name}"
    );
    assert!(all_geometry(&changes.faces.replaced), "{name}");
    assert!(all_geometry(&changes.edges.replaced), "{name}");
    assert!(all_geometry(&changes.vertices.replaced), "{name}");
    assert!(changes.faces.created.is_empty() && changes.faces.removed.is_empty());
    // Carry keeps every value across it.
    let own: BTreeMap<_, u32> = b.faces().map(|f| (f.id(), f.id().index() as u32)).collect();
    assert_eq!(
        carry(&changes.faces, &own, &[], &Keep),
        own,
        "{name}: carry"
    );
}

fn all_geometry<I>(r: &[(I, Touch)]) -> bool {
    r.iter().all(|(_, t)| *t == Touch::Geometry)
}

struct Keep;

impl Carry<u32> for Keep {
    fn split(&self, from: &u32) -> Option<u32> {
        Some(*from)
    }
    fn merge(&self, values: &[&u32]) -> Option<u32> {
        values.first().map(|v| **v)
    }
    fn coincident(&self, onto: Option<&u32>, _: &u32) -> Option<u32> {
        onto.copied()
    }
    fn offset(&self, from: &u32) -> Option<u32> {
        Some(*from)
    }
}

#[test]
fn every_body_moves_under_rigid_scale_and_mirror() {
    for kind in Kind::ALL {
        for seed in [0, 7] {
            let b = body(kind, seed, 2);
            for (a, tol) in [
                (rigid(), 1e-12),
                (scale(2.5), 1e-12),
                (scale(0.375), 1e-12),
                (mirror(), 1e-12),
                (mirror() * rigid(), 1e-12),
            ] {
                check_moved(kind, &b, &a, tol);
            }
        }
    }
}

/// Under a uniform scale the circles, ellipses, hyperbolas, angle lines and angle waves are
/// mapped through the uv map, not made again (FU1, 63 §6.12 open question 2): each use keeps
/// its kind, and its points are `pcurve_of`'s for the moved edge to rounding, up to whole
/// periods.
#[test]
fn scaled_pcurves_keep_their_kind_and_match_pcurve_of() {
    let mut mapped = 0;
    for kind in Kind::ALL {
        for seed in [0, 7] {
            let b = body(kind, seed, 2);
            for k in [2.5, 0.375] {
                let (m, _) = moved(&b, &scale(k));
                for (f, g) in b.faces().zip(m.faces()) {
                    let domain = g.surface().domain();
                    for (l, n) in f.loops().zip(g.loops()) {
                        for (u, w) in l.uses().zip(n.uses()) {
                            let (
                                UseGeom::Pcurve { curve: old, .. },
                                UseGeom::Pcurve { curve, interval },
                                EdgeShape::Curve {
                                    curve: c,
                                    interval: over,
                                },
                            ) = (&u.record().geom, &w.record().geom, w.edge().shape())
                            else {
                                continue;
                            };
                            if !matches!(
                                old,
                                Curve2::Line(_) | Curve2::Nurbs(_) | Curve2::Parabola(_)
                            ) {
                                mapped += 1;
                            }
                            assert_eq!(
                                core::mem::discriminant(old),
                                core::mem::discriminant(curve),
                                "{}: {:?}",
                                kind.name(),
                                g.id()
                            );
                            let made = pcurve_of(
                                c,
                                g.surface(),
                                *over,
                                Resolution::new(Length::from_mm(2e-9)).unwrap(),
                            )
                            .unwrap();
                            for i in 0..=8 {
                                let t = interval.min()
                                    + (interval.max() - interval.min()) * f64::from(i) / 8.0;
                                let (p, q) = (curve.point(t), made.point(t));
                                let off = |d: f64, period: Option<f64>| {
                                    period.map_or(d, |w| d - w * (d / w).round()).abs()
                                };
                                let reach = 1e-12 * (1.0 + p.to_vec().length() + k * 100.0);
                                assert!(
                                    off(p.x - q.x, domain.u.period()) <= reach
                                        && off(p.y - q.y, domain.v.period()) <= reach,
                                    "{}: {p:?} against {q:?}",
                                    kind.name()
                                );
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(mapped > 0);
}

#[test]
fn the_identity_writes_nothing() {
    for kind in Kind::ALL {
        let b = body(kind, 3, 2);
        let (m, changes) = moved(&b, &Affine::IDENTITY);
        assert!(changes.is_empty(), "{}", kind.name());
        for (f, g) in b.faces().zip(m.faces()) {
            assert_eq!(f.record().surface, g.record().surface);
            assert_eq!(f.record().loops, g.record().loops);
        }
    }
}

/// The records of two bodies, compared field by field: surfaces, sides, loops, edge
/// shapes and accuracies, fins, points and vertex accuracies.
/// A use's `None` that a scale up widened comes
/// back as a record of the resolution, not as `None`: a use's bound is never dropped (01 §2.1),
/// so one of exactly the resolution is set aside.
fn same_records(b: &Brep, c: &Brep) -> bool {
    let zone = doc().resolution().zone();
    let loops = |f: &FaceRecord| {
        let mut loops = f.loops.clone();
        for u in loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.bound = u.bound.take().filter(|r| r.acc.reveal_length() != zone);
        }
        loops
    };
    b.faces().zip(c.faces()).all(|(f, g)| {
        let (f, g) = (f.record(), g.record());
        f.surface == g.surface && f.sides == g.sides && loops(f) == loops(g)
    }) && b.edges().zip(c.edges()).all(|(e, g)| {
        e.shape() == g.shape() && e.accuracy() == g.accuracy() && e.fins().eq(g.fins())
    }) && b
        .vertices()
        .zip(c.vertices())
        .all(|(v, w)| v.point() == w.point() && v.accuracy() == w.accuracy())
}

#[test]
fn a_map_and_its_inverse_return_the_body() {
    for kind in Kind::ALL {
        let b = body(kind, 5, 2);
        for a in [rigid(), scale(2.5), mirror()] {
            let back = a.inverse().unwrap();
            let (m, _) = moved(&b, &a);
            let (r, _) = moved(&m, &back);
            let reach = 1e-12 * 100.0;
            for (p, q) in samples(&b).iter().zip(&samples(&r)) {
                assert!(
                    (*p - *q).length() <= reach,
                    "{}: {p:?} vs {q:?}",
                    kind.name()
                );
            }
        }
    }
}

#[test]
fn exact_maps_return_the_body_to_the_bit() {
    // On the canonical bodies (round sizes; the planes of the prism, holed and stack kinds
    // on no world axis) a mirror in a coordinate plane through the origin, a scale by a power
    // of two about the origin and a quarter turn about a coordinate axis are exact, and so
    // is every record after the map and its inverse, planes' normals included (FU1).
    let o = Point3::new(0.0, 0.0, 0.0);
    let quadruple = Affine::uniform_scaling(o, 4.0).unwrap();
    let flip = Affine::reflection(o, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let quarter = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, o);
    // Up first: a scale down takes a `None` bound to half the zone, which stays `None`, and
    // the way back up then widens it past the zone (`bounds_scale_with_the_map`).
    let double_flip =
        Affine::uniform_scaling(o, 2.0).unwrap() * Affine::reflection(o, Vec3::Z).unwrap();
    for kind in Kind::ALL {
        let b = body(kind, 0, 2);
        for a in [flip, quadruple, quarter, double_flip] {
            let (m, _) = moved(&b, &a);
            let (r, _) = moved(&m, &a.inverse().unwrap());
            assert!(same_records(&b, &r), "{}: {a:?} and back", kind.name());
        }
    }
}

#[test]
fn bounds_scale_with_the_map() {
    let zone = doc().resolution().zone().mm();
    let b = body(Kind::Block, 1, 1);
    assert!(b.edges().all(|e| e.accuracy().is_none()));
    let (m, _) = moved(&b, &scale(8.0));
    for e in m.edges() {
        assert_eq!(
            e.accuracy().map(|r| r.acc.reveal_length().mm()),
            Some(8.0 * zone)
        );
    }
    for v in m.vertices() {
        assert_eq!(
            v.accuracy().map(|r| r.acc.reveal_length().mm()),
            Some(8.0 * zone)
        );
    }
    // Back down to the resolution: within it again.
    let (r, _) = moved(&m, &scale(8.0).inverse().unwrap());
    assert!(r.edges().all(|e| e.accuracy().is_none()));
    assert!(r.vertices().all(|v| v.accuracy().is_none()));
    // A rigid motion leaves every bound as it was.
    let (r, _) = moved(&b, &rigid());
    assert!(r.edges().all(|e| e.accuracy().is_none()));
}

fn certified(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: Length::from_mm(mm),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    })
}

/// `b` with every edge, vertex and use given the certified bound `bound`.
fn all_certified(b: &Brep, bound: f64) -> Brep {
    let rec = certified;
    let mut d = b.edit();
    let (es, vs, fs): (Vec<_>, Vec<_>, Vec<_>) = (
        b.edges().map(Edge::id).collect(),
        b.vertices().map(Vertex::id).collect(),
        b.faces().map(Face::id).collect(),
    );
    for e in es {
        d.edge_mut(e).unwrap().accuracy = Some(rec(bound));
    }
    for v in vs {
        d.vertex_mut(v).unwrap().accuracy = Some(rec(bound));
    }
    for f in fs {
        for u in d
            .face_mut(f)
            .unwrap()
            .loops
            .iter_mut()
            .flat_map(|l| &mut l.uses)
        {
            u.bound = Some(rec(bound));
        }
    }
    d.finish(&doc()).unwrap().0
}

/// Every edge's, vertex's and use's record, in order.
fn records(m: &Brep) -> Vec<Option<Recorded>> {
    let mut all: Vec<Option<Recorded>> = m.edges().map(|e| e.accuracy().copied()).collect();
    all.extend(m.vertices().map(|v| v.accuracy().copied()));
    all.extend(m.faces().flat_map(|f| {
        f.loops()
            .flat_map(|l| l.uses().map(|u| u.bound().copied()).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    }));
    all
}

/// Row PF1628: a similarity keeps a certificate. Every edge, vertex and use of a block given a
/// certified bound well inside the resolution: a rigid motion and a mirror keep each one
/// certified, a uniform scale keeps it certified with its bound times the scale (down as well
/// as up: the identity keeps it at any size), each widened only by the map's own rounding
/// (row PF1662: under 1e-12 here, the block within a few tens of the origin), and a map that
/// is not a similarity keeps none as a proof (the certificate read other geometry:
/// `Unproven`, or within the resolution gone).
#[test]
fn a_similarity_keeps_certified_records() {
    let bound = 1.0e-9;
    let rec = certified;
    let b = all_certified(&body(Kind::Block, 1, 1), bound);
    let n = records(&b).len();
    assert!(n > 0 && records(&b).iter().all(|r| *r == Some(*rec(bound))));
    for (name, a, k) in [
        ("rigid", rigid(), 1.0),
        ("mirror", mirror(), 1.0),
        ("up", scale(8.0), 8.0),
        ("down", scale(0.125), 0.125),
    ] {
        let got = records(&moved(&b, &a).0);
        assert_eq!(got.len(), n, "{name}");
        for r in got {
            let r = r.unwrap_or_else(|| panic!("{name}: a record dropped"));
            let Basis::Certified(c) = r.basis else {
                panic!("{name}: {:?}", r.basis);
            };
            for got in [r.acc.reveal_length().mm(), c.bound.mm()] {
                let added = got - bound * k;
                assert!(added > 0.0 && added < 1.0e-12, "{name}: {got:e}");
            }
        }
    }
    let shear = Affine::from_axes(
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.6, 1.3, 0.0),
        Vec3::new(0.2, -0.4, 0.7),
        Point3::new(1.0, 2.0, 3.0),
    );
    for r in records(&moved(&b, &shear).0).into_iter().flatten() {
        assert!(!matches!(r.basis, Basis::Certified(_)), "shear: {r:?}");
    }
}

/// Row PF1662: a certificate a similarity keeps takes the map's own rounding. A block far from
/// the origin (millions of millimetres), every record certified at 1e-9, turned by a rigid
/// motion: each vertex the map rounds lies within the added part of its bound of the exact
/// image (enclosed in intervals), and that part, which grows with the reach, is larger than
/// the bound itself there.
#[test]
fn a_kept_certificate_covers_the_maps_rounding_far_from_the_origin() {
    let bound = 1.0e-9;
    let far = moved(
        &body(Kind::Block, 1, 1),
        &Affine::translation(Vec3::new(3.0e6, -1.0e6, 2.0e6)),
    )
    .0;
    let far = all_certified(&far, bound);
    let a = rigid();
    let r = moved(&far, &a).0;
    let (x, y, z, t) = (a.x_axis(), a.y_axis(), a.z_axis(), a.translation_part());
    let iv = Ivl::from;
    let mut rounded = 0;
    for (old, new) in far.vertices().zip(r.vertices()) {
        let p = old.point();
        let exact = [
            iv(t.x) + iv(p.x) * iv(x.x) + iv(p.y) * iv(y.x) + iv(p.z) * iv(z.x),
            iv(t.y) + iv(p.x) * iv(x.y) + iv(p.y) * iv(y.y) + iv(p.z) * iv(z.y),
            iv(t.z) + iv(p.x) * iv(x.z) + iv(p.y) * iv(y.z) + iv(p.z) * iv(z.z),
        ];
        let q = new.point();
        let gap = [q.x, q.y, q.z]
            .iter()
            .zip(exact)
            .map(|(&c, e)| (c - e.lo).abs().max((c - e.hi).abs()))
            .map(|d| d * d)
            .sum::<f64>()
            .sqrt();
        let Some(Basis::Certified(c)) = new.accuracy().map(|r| r.basis) else {
            panic!("vertex record not kept: {:?}", new.accuracy());
        };
        let added = c.bound.mm() - bound;
        assert!(gap <= added, "{gap:e} > {added:e}");
        assert!(added > bound, "{added:e}");
        rounded += usize::from(gap > 0.0);
    }
    assert!(rounded > 0, "no vertex rounded: the test reaches nothing");
}

/// Row PF1662 (b): a reversed sheet keeps a use's certificate only where its pcurve was carried
/// exactly. A quad sheet, every use certified, one use's line pcurve given as the same line in
/// NURBS form: the reversal maps the lines by its uv map but makes that one again
/// (`pcurve_of` on the reversed plane), so its certificate, which read the old pcurve, is
/// kept as `Unproven` with its bound; every other use stays certified.
#[test]
fn a_reversed_sheet_keeps_a_remade_uses_certificate_only_as_unproven() {
    let bound = 1.0e-9;
    let b = all_certified(&body(Kind::QuadSheet, 1, 1), bound);
    let mut d = b.edit();
    let face = b.faces().next().unwrap().id();
    let picked = {
        let f = d.face_mut(face).unwrap();
        let u = f.loops.iter_mut().flat_map(|l| &mut l.uses).next().unwrap();
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            panic!("a point use on a quad sheet");
        };
        let (t0, t1) = (interval.min(), interval.max());
        let (p0, p1) = (curve.point(t0), curve.point(t1));
        let knots = KnotVector::new(1, vec![t0, t0, t1, t1]).unwrap();
        let line = NurbsCurve::new(knots, vec![[p0.x, p0.y], [p1.x, p1.y]], None).unwrap();
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(line)),
            interval: *interval,
        };
        u.edge
    };
    let b = d.finish(&doc()).unwrap().0;
    let mut d = b.edit();
    d.reverse_sheet(&doc()).unwrap();
    let r = d.finish(&doc()).unwrap().0;
    let (mut remade, mut kept) = (0, 0);
    for f in r.faces() {
        for u in f.loops().flat_map(|l| l.uses().collect::<Vec<_>>()) {
            let rec = u.bound().copied().expect("a use's record dropped");
            assert_eq!(rec.acc.reveal_length().mm(), bound);
            let is_picked = f.id() == face && u.edge().id() == picked;
            match rec.basis {
                Basis::Unproven(c) if is_picked => {
                    assert_eq!(c.bound.mm(), bound);
                    remade += 1;
                }
                Basis::Certified(_) if !is_picked => kept += 1,
                other => panic!("use of {:?}: {other:?}", u.edge().id()),
            }
        }
    }
    assert_eq!(remade, 1);
    assert!(kept > 0);
}

/// A body mapped there and back keeps no more than the first trip gave it: a use's record is
/// scaled by the map and by its inverse, never widened again (PF800).
#[test]
fn repeated_round_trips_do_not_grow_the_records() {
    let o = Point3::new(0.0, 0.0, 0.0);
    let largest = |b: &Brep| {
        b.faces()
            .filter_map(Face::accuracy)
            .map(|a| a.reveal_length().mm())
            .fold(0.0, f64::max)
    };
    let zone = doc().resolution().zone().mm();
    // Up then down ends at the resolution; down then up at the last map's own widening.
    for (k, most) in [(4.0, 1.0), (2.5, 1.0), (0.25, 4.0), (0.4, 2.5)] {
        let a = Affine::uniform_scaling(o, k).unwrap();
        let back = a.inverse().unwrap();
        let mut b = body(Kind::Block, 1, 1);
        for trip in 0..20 {
            b = moved(&moved(&b, &a).0, &back).0;
            let got = largest(&b);
            assert!(
                got <= most * zone * (1.0 + 1e-12),
                "{k}, trip {trip}: {got}"
            );
        }
    }
}

#[test]
fn a_planar_body_takes_any_regular_map() {
    let shear = Affine::from_axes(
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.6, 1.3, 0.0),
        Vec3::new(0.2, -0.4, 0.7),
        Point3::new(1.0, 2.0, 3.0),
    );
    for kind in [
        Kind::Block,
        Kind::Prism,
        Kind::Holed,
        Kind::Cavity,
        Kind::Stack,
        Kind::Checker,
        Kind::Touching,
        Kind::QuadSheet,
    ] {
        let b = body(kind, 2, 2);
        check_moved(kind, &b, &shear, 1e-12);
    }
}

#[test]
fn a_surface_of_revolution_is_refitted_under_a_map_not_similar() {
    // 04 row 128, FT6: the image of a cylinder, cone, sphere or torus under a stretch is
    // a NURBS face, and each use whose parameter moved gets its pcurve again (exactly, or
    // fitted within its recorded bound): the body finishes, every point moves as the map
    // takes it, and each pcurve lies on its moved edge within the resolution.
    let stretch = Affine::from_axes(
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(0.0, 0.0, 0.0),
    );
    let zone = doc().resolution().zone().mm();
    for kind in [Kind::Cylinder, Kind::Cone, Kind::Sphere, Kind::Torus] {
        let b = body(kind, 4, 2);
        check_moved(kind, &b, &stretch, zone);
    }
}

#[test]
fn a_map_not_regular_or_not_finite_is_refused() {
    let b = body(Kind::Block, 1, 1);
    let flat = Affine::from_axes(Vec3::X, Vec3::X, Vec3::Z, Point3::new(0.0, 0.0, 0.0));
    let nan = Affine::translation(Vec3::new(f64::NAN, 0.0, 0.0));
    let mut d = b.edit();
    assert_eq!(d.transform(&flat, &doc()), Err(TransformError::MapSingular));
    assert_eq!(d.transform(&nan, &doc()), Err(TransformError::MapNotFinite));
    assert_eq!(TransformError::MapSingular.kind(), ErrorKind::Refused);
    assert!(d.finish(&doc()).unwrap().1.is_empty());
}
