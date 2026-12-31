// Written for solidcorex. Apache-2.0.
//! `Draft::transform` on every generated body (research 63 §6.5 BR6): the identity, rigid
//! motions, uniform scales and mirrors finish, move every point as the map does, keep
//! their boxes around the result and report every record as replaced in its geometry; a
//! map back undoes them, to the bit where the edits are exact; a surface of revolution under
//! a map that is not a similarity becomes a NURBS face and its pcurves are refitted.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Removal, Removed};
use scx_brep::{
    Brep, Carry, Changes, Document, Draft, Edge, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Face,
    FaceId, FaceRecord, FaceSide, LinePiece, LoopRecord, RegionId, ShellRecord, Touch,
    TransformError, UseGeom, Vertex, VertexId, VertexRecord, carry,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface, pcurve_of};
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
    // an edge keeps the resolution a scale up and back leaves on it, as a use does (row PF8011)
    let own = |r: Option<&Recorded>| r.copied().filter(|r| r.acc.length() != zone);
    let loops = |f: &FaceRecord| {
        let mut loops = f.loops.clone();
        for u in loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.bound = u.bound.take().filter(|r| r.acc.length() != zone);
        }
        loops
    };
    b.faces().zip(c.faces()).all(|(f, g)| {
        let (f, g) = (f.record(), g.record());
        f.surface == g.surface && f.sides == g.sides && loops(f) == loops(g)
    }) && b.edges().zip(c.edges()).all(|(e, g)| {
        e.shape() == g.shape() && own(e.accuracy()) == own(g.accuracy()) && e.fins().eq(g.fins())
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
    // Up first: a scale down leaves a `None` bound `None`, and the way back up then widens it
    // past the zone (`bounds_scale_with_the_map`).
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
        assert_eq!(e.accuracy().map(|r| r.acc.length().mm()), Some(8.0 * zone));
    }
    for v in m.vertices() {
        assert_eq!(v.accuracy().map(|r| r.acc.length().mm()), Some(8.0 * zone));
    }
    // Back down to the resolution: within it again, which a vertex says by no record. An edge keeps
    // the length, as its uses do: whether it was measured or was none's is not recorded, and the
    // volume closes a measured gap by it (row PF8011).
    let (r, _) = moved(&m, &scale(8.0).inverse().unwrap());
    for e in r.edges() {
        let rec = e.accuracy().unwrap();
        assert_eq!(rec.acc.length().mm(), zone);
        assert!(!rec.beyond(doc().resolution().zone()));
    }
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
/// (row PF1662: under 4e-12 here, the block within a few tens of the origin, taken for the
/// curve or point and the surface each, row PF4190), and a map that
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
            for got in [r.acc.length().mm(), c.bound.mm()] {
                let added = got - bound * k;
                assert!(added > 0.0 && added < 4.0e-12, "{name}: {got:e}");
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
/// exactly. A quad sheet, every use certified, one use's line pcurve given as the same line on
/// the plane's chart and another's as the same line in rational NURBS form (elevated, a knot
/// inserted): the reversal maps the lines by its uv map and the NURBS line by its control and
/// homogeneous points, bit for bit (row PF3566), but makes the chart's
/// one again (`pcurve_of` on the reversed plane), so its certificate, which read the old
/// pcurve, is kept as `Unproven` with its bound; every other use stays certified.
#[test]
fn a_reversed_sheet_keeps_a_remade_uses_certificate_only_as_unproven() {
    let bound = 1.0e-9;
    let b = all_certified(&body(Kind::QuadSheet, 1, 1), bound);
    let face = b.faces().next().unwrap().id();
    let chart = b.faces().next().unwrap().surface().chart().unwrap();
    let curves: BTreeMap<EdgeId, (Curve, Extent1d)> = b
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => Some((e.id(), (curve.clone(), *interval))),
            EdgeShape::Collapsed => None,
        })
        .collect();
    let mut d = b.edit();
    let (on_chart, as_nurbs, line) = {
        let f = d.face_mut(face).unwrap();
        let mut uses = f.loops.iter_mut().flat_map(|l| &mut l.uses);
        let u = uses.next().unwrap();
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            panic!("a point use on a quad sheet");
        };
        let (curve3, over) = curves[&u.edge].clone();
        assert_eq!(
            over, *interval,
            "the generator's pcurves run on their edges' parameter"
        );
        let ends = [curve.point(interval.min()), curve.point(interval.max())];
        let on = scx_curve::OnChart::new(curve3, chart, over, ends).unwrap();
        u.geom = UseGeom::Pcurve {
            curve: Curve2::OnChart(Arc::new(on)),
            interval: over,
        };
        let on_chart = u.edge;
        let u = uses.next().unwrap();
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            panic!("a point use on a quad sheet");
        };
        let (t0, t1) = (interval.min(), interval.max());
        let (p0, p1) = (curve.point(t0), curve.point(t1));
        let knots = KnotVector::new(1, vec![t0, t0, t1, t1]).unwrap();
        // Rational with an even weight (the same parameter as the line), elevated and with a
        // knot inserted, so its stored homogeneous points are what those edits computed, not
        // its points times its weights to the bit: the image must carry them as stored.
        let line = NurbsCurve::new(
            knots,
            vec![[p0.x, p0.y], [p1.x, p1.y]],
            Some(vec![0.7, 0.7]),
        )
        .unwrap()
        .elevate(1)
        .unwrap()
        .insert_knot(t0 + 0.41 * (t1 - t0), 1)
        .unwrap();
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(line.clone())),
            interval: *interval,
        };
        (on_chart, u.edge, line)
    };
    let off = line
        .points()
        .iter()
        .zip(line.weights().unwrap())
        .zip(line.weighted_points().unwrap())
        .filter(|&((p, &w), h)| p.map(|x| x * w) != *h)
        .count();
    assert!(off > 0, "the test needs stored w P that differ from P * w");
    let b = d.finish(&doc()).unwrap().0;
    let mut d = b.edit();
    d.reverse_sheet(&doc()).unwrap();
    let r = d.finish(&doc()).unwrap().0;
    let (mut remade, mut kept, mut nurbs) = (0, 0, 0);
    for f in r.faces() {
        for u in f.loops().flat_map(|l| l.uses().collect::<Vec<_>>()) {
            let rec = u.bound().copied().expect("a use's record dropped");
            assert_eq!(rec.acc.length().mm(), bound);
            let is_picked = f.id() == face && u.edge().id() == on_chart;
            if f.id() == face && u.edge().id() == as_nurbs {
                let UseGeom::Pcurve {
                    curve: Curve2::Nurbs(n),
                    ..
                } = u.geom()
                else {
                    panic!("the NURBS pcurve was not carried: {:?}", u.geom());
                };
                assert_carried_exactly(&line, n);
                nurbs += 1;
            }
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
    assert_eq!((remade, nurbs), (1, 1));
    assert!(kept > 1);
}

/// `image` is `curve` with each coordinate kept or negated, the V coordinate negated (a plane
/// turned over), exactly: knots, weights, stored homogeneous points, points and values.
fn assert_carried_exactly(curve: &NurbsCurve<2>, image: &NurbsCurve<2>) {
    let sign = [1.0, -1.0];
    let flip = |x: &[f64; 2]| [sign[0] * x[0], sign[1] * x[1]];
    assert_eq!(image.knot_vector(), curve.knot_vector());
    assert_eq!(image.weights(), curve.weights());
    let wp: Vec<_> = curve.weighted_points().unwrap().iter().map(flip).collect();
    assert_eq!(image.weighted_points().unwrap(), wp.as_slice());
    let pts: Vec<_> = curve.points().iter().map(flip).collect();
    assert_eq!(image.points(), pts.as_slice());
    let d = curve.domain();
    for i in 0..=100 {
        let t = d.min() + (d.max() - d.min()) * f64::from(i) / 100.0;
        let p = curve.point(t, scx_nurbs::Approach::Above).unwrap();
        let q = image.point(t, scx_nurbs::Approach::Above).unwrap();
        // Equal as numbers: bit for bit but for the sign of a zero.
        assert_eq!(q, flip(&p), "at {t}");
    }
}

/// A body mapped there and back keeps no more than the first trip gave it: a use's record is
/// scaled by the map and by its inverse, never widened again (PF800).
#[test]
fn repeated_round_trips_do_not_grow_the_records() {
    let o = Point3::new(0.0, 0.0, 0.0);
    let largest = |b: &Brep| {
        b.faces()
            .filter_map(Face::accuracy)
            .map(|a| a.length().mm())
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

/// A stop that is set ends the move and leaves the draft as it was; one that is not changes nothing.
#[test]
fn a_stopped_move_leaves_the_draft_as_it_was() {
    let b = body(Kind::Cylinder, 4, 2);
    let by = Affine::translation(Vec3::new(3.0, -2.0, 5.0));
    let stop = Stop::new();
    let (mut plain, mut asked) = (b.edit(), b.edit());
    plain.transform(&by, &doc()).unwrap();
    asked.transform_until(&by, &doc(), &stop).unwrap();
    let points = |b: &Brep| b.vertices().map(Vertex::point).collect::<Vec<_>>();
    let asked = asked.finish(&doc()).unwrap().0;
    assert_eq!(points(&plain.finish(&doc()).unwrap().0), points(&asked));

    stop.set();
    let mut d = b.edit();
    let why = d.transform_until(&by, &doc(), &stop).unwrap_err();
    assert_eq!(why, TransformError::Stopped);
    assert_eq!(why.kind(), ErrorKind::Cancelled);
    assert!(d.finish(&doc()).unwrap().1.is_empty());
}

/// `b` with every edge's record certified at `bound` with `claim`.
fn edges_claim(b: &Brep, claim: Claim, bound: f64) -> Brep {
    let mut d = b.edit();
    for e in b.edges().map(Edge::id).collect::<Vec<_>>() {
        d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(bound)).unwrap(),
            basis: Basis::Certified(Cert {
                claim,
                bound: Length::from_mm(bound),
                method: Method::Interval,
                reads: Reads::NONE,
            }),
        }));
    }
    d.finish(&doc()).unwrap().0
}

/// Each edge's certified claim, in order; panics on an edge whose record is not certified.
fn edge_claims(b: &Brep) -> Vec<Claim> {
    b.edges()
        .map(|e| match e.accuracy().map(|r| r.basis) {
            Some(Basis::Certified(c)) => c.claim,
            other => panic!("edge {:?}: {other:?}", e.id()),
        })
        .collect()
}

/// Row PF4190: an intersection claim says where two surfaces meet, which moves by their
/// images' rounding over the sine of their angle; no kept bound reads that angle. So a map
/// that rounds keeps an edge's intersection claim only as the claim on each surface (still
/// certified), and an exact map (a signed permutation whose shift adds exactly) keeps it.
/// A shift keeps it where every face's frame origin takes it exactly (a block's faces at
/// quarter-millimetre corners shifted by whole millimetres), and not where one rounds (a
/// tenth of a millimetre, whose last bit no quarter-millimetre sum keeps).
#[test]
fn an_intersection_claim_is_kept_only_under_an_exact_map() {
    let bound = 1.0e-9;
    for kind in [Kind::Block, Kind::Cylinder, Kind::Sphere] {
        let b = edges_claim(&body(kind, 1, 2), Claim::CurveToIntersection, bound);
        let name = kind.name();
        let quarter = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::ORIGIN);
        let flip = Affine::from_axes(-Vec3::Z, Vec3::Y, Vec3::X, Point3::ORIGIN);
        for (map, a) in [("quarter turn", quarter), ("swap and mirror", flip)] {
            let claims = edge_claims(&moved(&b, &a).0);
            assert!(
                claims.iter().all(|&c| c == Claim::CurveToIntersection),
                "{name}, {map}: {claims:?}"
            );
        }
        // A rotation and a mirror off the world axes round every frame.
        for (map, a) in [("rigid", rigid()), ("mirror", mirror())] {
            let claims = edge_claims(&moved(&b, &a).0);
            assert!(
                claims.iter().all(|&c| c == Claim::CurveOnSurfaces),
                "{name}, {map}: {claims:?}"
            );
        }
    }
}

/// Row PF4190: an edge's claim reads its faces' surfaces, whose images the map rounds about
/// their own frames. A quad sheet whose plane's frame origin lies 1e7 along the plane from
/// its edges (the same plane, to the bit), every edge certified at 1e-12 on the plane: after
/// a rigid motion each edge is still certified, and its moved curve lies within its bound of
/// the moved plane, enclosed in intervals. The bound from the edge's own reach alone (about
/// 1e-14 here) does not hold: the plane's image is rounded at 1e7.
#[test]
fn an_edge_certificate_covers_its_faces_images_far_from_the_edge() {
    let bound = 1.0e-12;
    // Seed 0: the canonical sheet, in the world frame.
    let b = body(Kind::QuadSheet, 0, 2);
    let mut d = b.edit();
    for f in b.faces().map(Face::id).collect::<Vec<_>>() {
        let rec = d.face_mut(f).unwrap();
        let Surface::Plane(p) = &rec.surface else {
            panic!("a quad sheet face that is not a plane");
        };
        let fr = *p.frame();
        let (x, y, z) = (fr.x().as_vec(), fr.y().as_vec(), fr.z().as_vec());
        assert!(z.x == 0.0 && z.y == 0.0, "the test needs a plane z = c");
        let o = fr.origin();
        let far = Point3::new(o.x + 1.0e7 * x.x, o.y + 1.0e7 * x.y, o.z);
        let (du, dv) = ((far - o).dot(x), (far - o).dot(y));
        rec.surface = Surface::Plane(Plane::new(Frame::from_axes(far, x, z).unwrap()));
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if let UseGeom::Pcurve {
                curve: Curve2::Line(l),
                ..
            } = &mut u.geom
            {
                let at = l.origin();
                *l = Line2::new(Point2::new(at.x - du, at.y - dv), l.direction()).unwrap();
            }
        }
    }
    let b = edges_claim(&d.finish(&doc()).unwrap().0, Claim::CurveOnSurfaces, bound);
    let r = moved(&b, &rigid()).0;
    let mut checked = 0;
    for e in r.edges() {
        let Some(Basis::Certified(c)) = e.accuracy().map(|r| r.basis) else {
            panic!("edge {:?} not kept: {:?}", e.id(), e.accuracy());
        };
        let EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        } = e.shape()
        else {
            panic!("a quad sheet edge that is not a line");
        };
        let (lo, hi) = (interval.min(), interval.max());
        for f in r.faces() {
            if !f.loops().any(|l| l.uses().any(|u| u.edge().id() == e.id())) {
                continue;
            }
            let Surface::Plane(p) = f.surface() else {
                panic!("not a plane");
            };
            let fr = p.frame();
            let (o, z) = (fr.origin(), fr.z().as_vec());
            for t in [lo, 0.5 * (lo + hi), hi] {
                let q = line.point_over(Ivl::from(t));
                let gap = (q.x - Ivl::from(o.x)) * Ivl::from(z.x)
                    + (q.y - Ivl::from(o.y)) * Ivl::from(z.y)
                    + (q.z - Ivl::from(o.z)) * Ivl::from(z.z);
                assert!(
                    gap.mag() <= c.bound.mm(),
                    "edge {:?}: {:e} > {:e}",
                    e.id(),
                    gap.mag(),
                    c.bound.mm()
                );
                checked += 1;
            }
        }
    }
    assert!(checked > 0);
}

/// The block at whole-quarter corners, so whole-millimetre shifts add exactly.
fn quarter_block() -> Brep {
    let b = body(Kind::Block, 0, 1);
    let a = Affine::translation(Vec3::new(0.25, -0.5, 1.75));
    let m = moved(&b, &a).0;
    assert!(m.vertices().all(|v| {
        let p = v.point();
        [p.x, p.y, p.z].iter().all(|c| (c * 4.0).fract() == 0.0)
    }));
    m
}

/// Row PF4190, shifts: a signed permutation with a shift keeps an intersection claim only
/// where every face's image is exact (each frame origin's sum exact, by its two-sum error).
#[test]
fn a_shift_keeps_an_intersection_claim_only_where_it_adds_exactly() {
    let b = edges_claim(&quarter_block(), Claim::CurveToIntersection, 1.0e-9);
    let quarter = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::ORIGIN);
    let whole = Affine::translation(Vec3::new(8.0, -4.0, 2.0)) * quarter;
    let claims = edge_claims(&moved(&b, &whole).0);
    assert!(
        claims.iter().all(|&c| c == Claim::CurveToIntersection),
        "{claims:?}"
    );
    let tenth = Affine::translation(Vec3::new(0.1, 0.1, 0.1)) * quarter;
    let claims = edge_claims(&moved(&b, &tenth).0);
    assert!(
        claims.iter().all(|&c| c == Claim::CurveOnSurfaces),
        "{claims:?}"
    );
}

/// Row PF4190, a scale that rounds: a block's line pcurves are mapped by the plane's `UvMap`
/// `(3, 3)`, whose products round, so each use's certificate (which read the old pcurve) is
/// kept as `Unproven` with its bound times three; the edges and vertices, whose geometry the
/// scale maps as a similarity's, stay certified. A power-of-two scale keeps all (above).
#[test]
fn a_scale_that_rounds_keeps_a_mapped_pcurves_certificate_only_as_unproven() {
    let bound = 1.0e-9;
    let b = all_certified(&body(Kind::Block, 1, 1), bound);
    let m = moved(&b, &scale(3.0)).0;
    let certified = |r: Option<&Recorded>| matches!(r.map(|r| r.basis), Some(Basis::Certified(_)));
    assert!(m.edges().all(|e| certified(e.accuracy())));
    assert!(m.vertices().all(|v| certified(v.accuracy())));
    let mut uses = 0;
    for f in m.faces() {
        for u in f.loops().flat_map(|l| l.uses().collect::<Vec<_>>()) {
            let Some(Basis::Unproven(c)) = u.bound().map(|r| r.basis) else {
                panic!("use of {:?}: {:?}", u.edge().id(), u.bound());
            };
            assert!((c.bound.mm() - 3.0 * bound).abs() <= 1.0e-24);
            uses += 1;
        }
    }
    assert!(uses > 0);
}

#[test]
fn patch_certificates_include_stationary_edges_with_or_without_adjacency() {
    for warm in [false, true] {
        let b = all_certified(&body(Kind::Block, 1, 1), 1.0e-9);
        let face = b.faces().next().unwrap();
        let delta = Vec3::new(1., -2., 3.);
        let ids = face
            .uses()
            .flat_map(|u| u.edge().ends())
            .collect::<BTreeSet<_>>();
        if warm {
            assert!(b.vertices().all(|v| v.edges().count() == 3));
        }
        let mut patch = b.edit();
        patch
            .translate_patch(&[face.id()].into(), delta, &doc())
            .unwrap();
        let mut whole = b.edit();
        whole
            .transform(&Affine::translation(delta), &doc())
            .unwrap();
        for v in b.vertices() {
            let image = patch.vertex(v.id()).unwrap();
            let moved = whole.vertex(v.id()).unwrap();
            if ids.contains(&v.id()) {
                assert_eq!(image.point(), moved.point());
                assert_eq!(image.accuracy(), moved.accuracy());
            } else {
                assert_eq!(image.point(), v.point());
                assert_eq!(image.accuracy(), v.accuracy());
            }
        }
    }
}

/// A triangle on the plane of `frame`, its corners in space and in the plane's uv, its edges
/// between the corners `sides` names, in the loop's order. The first corner to the one its edge
/// `resting` ends at is the line `x = y` from 6 to 36, that edge a cubic of seven points that
/// stops at both ends along it, the fourth shared by the two; the cubic stands at height
/// `heights[0]` and the vertices at its ends `heights[1]` above their corners, where the other
/// edges end. Every record is `rec`; with the body, that edge.
fn resting_triangle(
    frame: Frame,
    corners: [([f64; 3], [f64; 2]); 3],
    sides: [(usize, usize, Sense); 3],
    resting: usize,
    heights: [f64; 2],
    rec: Option<&Arc<Recorded>>,
) -> (Brep, EdgeId) {
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let [z, rise] = heights;
    let mut k = 0;
    let ends = corners.map(|([x, y, up], _)| {
        let (from, to, _) = sides[resting];
        let up = if k == from || k == to { up + rise } else { up };
        k += 1;
        let mut v = VertexRecord::new(Point3::new(x, y, up));
        v.accuracy = rec.cloned();
        d.add_vertex(v).unwrap()
    });
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut edges = Vec::new();
    let mut uses = Vec::new();
    for (k, (i, j, sense)) in sides.into_iter().enumerate() {
        let ((p, a), (q, b)) = (corners[i], corners[j]);
        let (knots, points, on) = if k == resting {
            let at = [6.0, 6.0, 12.0, 24.0, 30.0, 36.0, 36.0];
            let uv = |x: f64| [0, 1].map(|c| a[c] + (b[c] - a[c]) * ((x - 6.0) / 30.0));
            (
                KnotVector::new(3, vec![0., 0., 0., 0., 0.5, 0.5, 0.5, 1., 1., 1., 1.]),
                at.map(|x| [x, x, z]).to_vec(),
                at.map(uv).to_vec(),
            )
        } else {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]);
            (knots, vec![p, q], vec![a, b])
        };
        let knots = knots.unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(
                NurbsCurve::new(knots.clone(), points, None).unwrap(),
            )),
            interval: unit,
        };
        let mut g = EdgeGeom::new(shape, [ends[i], ends[j]]);
        g.accuracy = rec.cloned();
        let edge = d.add_edge(g).unwrap();
        edges.push(edge);
        let on = NurbsCurve::new(knots, on, None).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(on)),
            interval: unit,
        };
        let mut u = EdgeUse::new(edge, sense, geom);
        u.bound = rec.cloned();
        uses.push(u);
    }
    d.add_face(FaceRecord::new(
        Surface::Plane(Plane::new(frame)),
        [outside, outside],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    (d.finish(&doc()).unwrap().0, edges[resting])
}

/// [`resting_triangle`] on the world's XY plane, `(6, 6), (36, 6), (36, 36)`.
fn flat_triangle(rec: Option<&Arc<Recorded>>) -> (Brep, EdgeId) {
    let corners = [[6.0, 6.0], [36.0, 6.0], [36.0, 36.0]].map(|[x, y]| ([x, y, 0.0], [x, y]));
    let (on, back) = (Sense::Forward, Sense::Reversed);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    resting_triangle(
        frame,
        corners,
        [(0, 1, on), (1, 2, on), (0, 2, back)],
        2,
        [0.0; 2],
        rec,
    )
}

/// [`resting_triangle`] on the upright plane `x = y`, square to which a shift of its resting
/// edge's x against its y takes the edge off it.
fn upright_triangle(rec: Option<&Arc<Recorded>>) -> (Brep, EdgeId) {
    lifted_triangle([0.0; 2], rec)
}

/// [`upright_triangle`] with the resting edge's curve and the two vertices at its ends at
/// `heights`, off its pcurve, the other edges (at height 0) and each other.
fn lifted_triangle(heights: [f64; 2], rec: Option<&Arc<Recorded>>) -> (Brep, EdgeId) {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, -1.0, 0.0),
        Vec3::new(1.0, 1.0, 0.0),
    );
    let u = |x: f64| x * std::f64::consts::SQRT_2;
    let corners = [
        ([6.0, 6.0, 0.0], [u(6.0), 0.0]),
        ([36.0, 36.0, 0.0], [u(36.0), 0.0]),
        ([36.0, 36.0, 30.0], [u(36.0), 30.0]),
    ];
    let on = Sense::Forward;
    resting_triangle(
        frame.unwrap(),
        corners,
        [(0, 1, on), (1, 2, on), (2, 0, on)],
        0,
        heights,
        rec,
    )
}

/// Row PF6632: an edge's curve that stops at both ends is put back on its line at each, and
/// where the two share a control point the curve is left as far as both moved it from its
/// plane's own image. The use's record covers that at the shared point: the one it had grows by
/// it, whatever its basis, and a use that was exact and had none gets one. The other sides are
/// moved by nothing and keep what they had.
#[test]
fn a_use_covers_what_both_resting_ends_moved_its_edge_by() {
    let a = Affine::translation(Vec3::new(10.0 / 3.0, 4.0 / 3.0, 0.0));
    let measured = Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(1.0e-12)).unwrap(),
        basis: Basis::Measured,
    });
    for before in [None, Some(measured), Some(certified(1.0e-12))] {
        let (b, side) = flat_triangle(before.as_ref());
        let m = moved(&b, &a).0;
        let had = before.as_ref().map_or(0.0, |r| r.acc.length().mm());
        let face = m.faces().next().unwrap();
        let mut seen = 0;
        for u in face.uses() {
            let what = format!("{before:?}: {:?}", u.bound());
            if u.edge().id() != side {
                if !matches!(before.as_ref().map(|r| r.basis), Some(Basis::Certified(_))) {
                    assert_eq!(u.bound(), before.as_deref(), "{what}");
                }
                continue;
            }
            let (EdgeShape::Curve { curve, .. }, UseGeom::Pcurve { curve: on, .. }) =
                (u.edge().shape(), u.geom())
            else {
                panic!("{what}");
            };
            let gap = (curve.point(0.5) - face.surface().point(on.point(0.5))).length();
            assert!(gap > 1.5e-14, "the side is no longer moved twice: {gap:e}");
            let rec = u.bound().unwrap_or_else(|| panic!("{what}"));
            let grown = rec.acc.length().mm() - had;
            assert!(grown >= gap && grown < 1.0e-12, "{what}: {gap:e}");
            if let Some(Basis::Certified(_)) = before.as_ref().map(|r| r.basis) {
                let Basis::Certified(c) = rec.basis else {
                    panic!("{what}");
                };
                assert!(c.bound.mm() - had >= gap, "{what}: {gap:e}");
            } else {
                assert_eq!(rec.basis, Basis::Measured, "{what}");
            }
            seen += 1;
        }
        assert_eq!(seen, 1);
    }
}

/// `2^36` mm.
const FAR: f64 = 68_719_476_736.0;

/// How far the image `m` of the upright triangle stands at the resting edge `side`: the most its
/// curve is off the face's plane, and off the vertices at its ends.
fn side_gaps(m: &Brep, side: EdgeId) -> (f64, f64) {
    let face = m.faces().next().unwrap();
    let Surface::Plane(plane) = face.surface() else {
        panic!("a plane's image is a plane");
    };
    let (o, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let e = m.edge(side).unwrap();
    let EdgeShape::Curve { curve, .. } = e.shape() else {
        panic!("the side has a curve");
    };
    let off = |t: f64| (curve.point(t) - o).dot(n).abs();
    let edge = (0..=16)
        .map(|i| off(f64::from(i) / 16.0))
        .fold(0.0, f64::max);
    let end = |v: Vertex<'_>, t: f64| (curve.point(t) - v.point()).length();
    (edge, end(e.start(), 0.0).max(end(e.end(), 1.0)))
}

/// Row PF6862: far out along z a resting end is put back on its line by steps as fine as x's and
/// y's own numbers: an exact edge stays on its face and its vertices, as near the origin. There
/// it and they get no record; far out the enclosed gap is as wide as z's numbers, and a record
/// may say so.
#[test]
fn a_bare_edge_far_out_stays_within_the_resolution() {
    let (b, side) = upright_triangle(None);
    for z in [0.0, FAR] {
        let a = Affine::translation(Vec3::new(10.0 / 3.0, 5.0 / 3.0, z));
        let m = moved(&b, &a).0;
        let (edge_gap, end_gap) = side_gaps(&m, side);
        assert!(edge_gap < 1.0e-13, "{z:e}: {edge_gap:e}");
        assert!(end_gap < 1.0e-13, "{z:e}: {end_gap:e}");
        if z == 0.0 {
            assert!(m.edges().all(|e| e.accuracy().is_none()));
            assert!(m.vertices().all(|v| v.accuracy().is_none()));
        }
    }
}

/// Row PF6632: what the resting edge's curve was moved by to be put back on its line reaches the
/// records of the edge and of the vertices at its ends, and is added before a vertex's that a
/// scale took under the resolution is dropped. Halved, turned so that the edge runs along z and
/// shifted there to an odd number of steps, it is moved a whole step of z's numbers, past the
/// resolution, the vertices not at all. The vertex that did not move
/// keeps no record, nor does any near the origin; every edge keeps the one it had, and only the
/// moved one gets one it had not.
#[test]
fn a_mended_ends_move_reaches_its_edge_and_its_vertices() {
    let zone = doc().resolution().zone().mm();
    let had = 1.2e-5;
    let before = Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(had)).unwrap(),
        basis: Basis::Measured,
    });
    // x to z, y to x, z to y: exact.
    let turn = Affine::from_axes(Vec3::Z, Vec3::X, Vec3::Y, Point3::ORIGIN);
    let half = Affine::uniform_scaling(Point3::ORIGIN, 0.5).unwrap();
    let step = 1.0 / 65_536.0;
    for (k, map, rec) in [(1.0, turn, None), (0.5, turn * half, Some(&before))] {
        let (b, side) = upright_triangle(rec);
        for z in [0.0, FAR] {
            let a = Affine::translation(Vec3::new(5.0 / 3.0, 0.0, z + step)) * map;
            let m = moved(&b, &a).0;
            let what = format!("scale {k} at {z:e}");
            let (edge_gap, end_gap) = side_gaps(&m, side);
            let far = z == FAR;
            assert_eq!(edge_gap > zone, far, "{what}: {edge_gap:e}");
            assert_eq!(end_gap > zone, far, "{what}: {end_gap:e}");
            let e = m.edge(side).unwrap();
            // an edge keeps the record it had, halved, near the origin too (row PF8011)
            let kept = rec.is_some();
            for (r, gap, has) in [
                (e.accuracy(), edge_gap, far || kept),
                (e.start().accuracy(), end_gap, far),
                (e.end().accuracy(), end_gap, far),
            ] {
                assert_eq!(r.is_some(), has, "{what}: {r:?} for {gap:e}");
                if let Some(r) = r {
                    assert_eq!(r.basis, Basis::Measured, "{what}");
                    // x's own rounding, which a measured record does not count, is under 1e-14
                    let whole = rec.map_or(0.0, |_| k * had) + gap - 1.0e-14;
                    assert!(r.acc.length().mm() >= whole, "{what}: {r:?} for {gap:e}");
                }
            }
            let bare = [m.edges().filter(|e| e.accuracy().is_none()).count(), {
                m.vertices().filter(|v| v.accuracy().is_none()).count()
            }];
            let edges = match (kept, far) {
                (true, _) => 0,
                (false, true) => 2,
                (false, false) => 3,
            };
            let want = [edges, if far { 1 } else { 3 }];
            assert_eq!(bare, want, "{what}");
        }
    }
}

/// Asserts that the records of the resting edge `side`, of its use and of the vertices at its ends
/// cover the image's own gaps, no record being the resolution's; and the vertices' gap.
fn assert_side_covered(m: &Brep, side: EdgeId, what: &str) -> f64 {
    let zone = doc().resolution().zone().mm();
    let (edge_gap, end_gap) = side_gaps(m, side);
    let says = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm());
    let e = m.edge(side).unwrap();
    assert!(says(e.accuracy()) >= edge_gap, "{what}: {edge_gap:e}");
    for v in [e.start(), e.end()] {
        let got = says(v.accuracy());
        assert!(got >= end_gap, "{what}: vertex {got:e} for {end_gap:e}");
    }
    let EdgeShape::Curve { curve, .. } = e.shape() else {
        panic!("the side has a curve");
    };
    let face = m.faces().next().unwrap();
    let u = face.uses().find(|u| u.edge().id() == side).unwrap();
    let UseGeom::Pcurve { curve: on, .. } = u.geom() else {
        panic!("the side's use has a pcurve");
    };
    let bound = says(u.bound());
    for i in 0..=16 {
        let t = f64::from(i) / 16.0;
        let gap = (curve.point(t) - face.surface().point(on.point(t))).length();
        assert!(bound >= gap, "{what}: use {bound:e} for {gap:e}");
    }
    end_gap
}

/// Row PF6632: far out the map rounds a vertex and the end of its edge's curve to numbers a whole
/// step apart, more than the resolution though both started inside it. A scale over 1 gives an
/// entity with no record the resolution's own image, which does not cover that; nor does a
/// record that was there, scaled. Near the origin the same scale leaves the resolution's image.
#[test]
fn a_record_at_a_mended_end_covers_the_maps_rounding() {
    let had = |mm: f64| {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        })
    };
    let step = 1.525e-5;
    // The heights, the scale, the shift in x and y that takes both ends off their line, and what
    // was recorded.
    let small = [1.0e-10, 0.0];
    for (heights, k, [x, y], before) in [
        ([6.78e-6, 6.79e-6], 1.125, small, None),
        ([6.78e-6, 6.79e-6], 1.125, small, Some(had(1.0e-5))),
        ([7.6e-6, 7.7e-6], 1.0, small, None),
        ([7.6e-6, 7.7e-6], 1.0, small, Some(had(1.0e-5))),
        (
            [1.52e-5, 1.53e-5],
            0.5,
            [10.0 / 3.0, 5.0 / 3.0],
            Some(had(1.6e-5)),
        ),
    ] {
        let (b, side) = lifted_triangle(heights, before.as_ref());
        let scale = Affine::uniform_scaling(Point3::ORIGIN, k).unwrap();
        for z in [0.0, FAR] {
            let a = Affine::translation(Vec3::new(x, y, z)) * scale;
            let what = format!("{heights:?} {k} {before:?} at {z:e}");
            let m = moved(&b, &a).0;
            let end_gap = assert_side_covered(&m, side, &what);
            assert_eq!(end_gap > step, z == FAR, "{what}: {end_gap:e}");
            if z == 0.0 && k > 1.0 && before.is_none() {
                for v in m.vertices() {
                    let r = v.accuracy().unwrap().acc.length().mm();
                    assert_eq!(r.to_bits(), (1.0e-5 * k).to_bits(), "{what}: {r:e}");
                }
            }
        }
    }
}

const NECK: Removed = Removed {
    how: Removal::Collapsed,
    area: 0.3,
    bound: 3.0e-6,
    owed: None,
};

/// The straight edge `e`, end to end.
fn piece_of(b: &Brep, e: EdgeId) -> LinePiece {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!("{e}: no curve");
    };
    LinePiece::of(curve, *interval).unwrap()
}

/// `b` with [`NECK`] noted along its edge `e`.
fn with_neck(b: &Brep, e: EdgeId) -> Brep {
    let mut d = b.edit();
    d.note_removed_along(NECK, piece_of(b, e), [e]);
    d.finish(&doc()).unwrap().0
}

/// PF6251: what a body left out is of the body as it stands. A similarity scales its area by the
/// square and its volume by the cube of the scale, never less, however near one the scale is, and
/// its contact with it; a move or a mirror leaves the figures, but for a turn's rounding. A map that stretches one way scales the volume by its
/// determinant and gives no contact, for nothing says how wide the feature stands then. A zero
/// bound stays zero, and a figure past the largest number is refused.
#[test]
fn what_a_body_left_out_is_scaled_with_it() {
    let base = body(Kind::Block, 1, 1);
    let e = base.edges().next().unwrap().id();
    let mut d = with_neck(&base, e).edit();
    d.note_removed(Removed {
        how: Removal::Rounded,
        area: 2.0,
        bound: 0.0,
        owed: None,
    });
    let b = d.finish(&doc()).unwrap().0;
    let up = |x: f64, exact: f64| exact <= x && x <= exact * (1.0 + 1.0e-13);
    // The last two are within the roundings a map is a similarity to, and still no isometry.
    let near = [1.0 + 8.0 * f64::EPSILON, 1.0 - 8.0 * f64::EPSILON];
    for k in [2.0, 2000.0, 3.0, 0.3].into_iter().chain(near) {
        let m = moved(&b, &scale(k)).0;
        let [neck, flat] = m.removed() else {
            panic!("{:?}", m.removed());
        };
        assert!(up(neck.area, NECK.area * k * k), "{k}: {neck:?}");
        assert!(up(neck.bound, NECK.bound * k * k * k), "{k}: {neck:?}");
        assert!(up(flat.area, 2.0 * k * k), "{k}: {flat:?}");
        assert_eq!(flat.bound, 0.0, "{k}");
        let ends = piece_of(&b, e).ends().map(|p| scale(k).apply(p));
        assert_eq!(m.removed_on(0).unwrap().ends(), ends, "{k}");
        assert_eq!(m.removed_along(0).collect::<Vec<_>>(), [e], "{k}");
        assert!(m.noted().is_empty(), "{k}");
    }
    // A move or a mirror in a world plane is an isometry exactly; a turn whose sines and
    // cosines are rounded is one to that rounding, which the figures take.
    let shift = Affine::translation(Vec3::new(1.0, 2.0, 3.0));
    let flip = Affine::reflection(Point3::new(0.5, 1.0, -2.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    for (a, exact) in [
        (shift, true),
        (flip, true),
        (rigid(), false),
        (mirror(), false),
    ] {
        let m = moved(&b, &a).0;
        for (now, was) in m.removed().iter().zip(b.removed()) {
            assert!(up(now.area, was.area) && up(now.bound, was.bound), "{a:?}");
            assert!(!exact || now == was, "{a:?}");
        }
        let ends = piece_of(&b, e).ends().map(|p| a.apply(p));
        assert_eq!(m.removed_on(0).unwrap().ends(), ends);
    }
    let axes = [
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 3.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let [x, y, z] = axes;
    let m = moved(&b, &Affine::from_axes(x, y, z, Point3::new(1.0, 2.0, 3.0))).0;
    assert!(up(m.removed()[0].bound, 6.0 * NECK.bound), "{m:?}");
    assert!(m.removed()[0].area >= 6.0 * NECK.area, "{m:?}");
    assert_eq!(m.removed_on(0), None);
    assert!(m.noted().is_empty());
    let huge = b.edit().transform(&scale(1.0e105), &doc()).unwrap_err();
    assert_eq!(huge, TransformError::RemovedOverflow { feature: 0 });
    assert_eq!(huge.name(), "transform_overflow");
}

/// PF6251: a slide of one face of a block, its four neighbours following. A feature on an edge of
/// the moved face loses its contact, one of its walls gone from the other, and the body owes its
/// figure. One on an edge the slide makes longer keeps its contact and owes the rest; made shorter,
/// or away from the slide, it owes nothing. Every face slid at once is the feature moved. A move or
/// a scale of the whole body in the same draft, before the slide or after it, changes none of that:
/// it hides no slide, and owes nothing itself.
#[test]
fn a_slide_that_moves_part_of_a_contact_owes_its_figure() {
    let base = body(Kind::Block, 1, 1);
    let top = base.faces().next().unwrap();
    let above: BTreeSet<VertexId> = top.uses().flat_map(|u| u.edge().ends()).collect();
    let held = |e: &Edge<'_>| e.ends().iter().filter(|v| above.contains(v)).count();
    let of = |n: usize| -> Vec<EdgeId> {
        let edges = base.edges().filter(|e| held(e) == n);
        edges.map(Edge::id).collect()
    };
    let (foot, standing, rim) = (of(0), of(1), of(2));
    assert_eq!((foot.len(), standing.len(), rim.len()), (4, 4, 4));
    // The slide, on a body moved whole by `whole` before it or after it.
    let slid = |b: &Brep, part: f64, whole: Option<(Affine, bool)>| {
        let first = whole.filter(|w| w.1).map(|w| w.0);
        let then = whole.filter(|w| !w.1).map(|w| w.0);
        // `b` as the slide finds it.
        let stood = first.map(|a| moved(b, &a).0);
        let from = b;
        let b = stood.as_ref().unwrap_or(from);
        // Whether the edge's curve runs up, to a vertex of the moved face.
        let runs_up = |e: EdgeId| {
            let [_, end] = piece_of(b, e).ends();
            let at = |v: &VertexId| (b.vertex(*v).unwrap().point() - end).length() < 1.0e-9;
            above.iter().any(at)
        };
        let up = piece_of(b, standing[0]).dir();
        let up = if runs_up(standing[0]) { up } else { -up };
        let by = part * piece_of(b, standing[0]).length();
        let mut d = from.edit();
        if let Some(a) = first {
            d.transform(&a, &doc()).unwrap();
        }
        d.translate_patch(&[top.id()].into(), up * by, &doc())
            .unwrap();
        for &e in &standing {
            let EdgeShape::Curve { interval, .. } = &mut d.edge_mut(e).unwrap().shape else {
                panic!("{e}: no curve");
            };
            let (low, high) = (interval.min(), interval.max());
            // In the edge's parameter, which need not run by length.
            let by = part * (high - low);
            *interval = if runs_up(e) {
                Extent1d::new(low, high + by)
            } else {
                Extent1d::new(low - by, high)
            }
            .unwrap();
        }
        let sides = b
            .faces()
            .filter(|f| f.id() != top.id() && f.uses().any(|u| standing.contains(&u.edge().id())));
        for f in sides {
            let loops = f.record().loops.iter();
            let paths: Vec<_> = loops
                .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
                .collect();
            let made = d.exact_loops(f.surface(), &paths, &doc()).unwrap();
            d.face_mut(f.id()).unwrap().loops = made;
        }
        if let Some(a) = then {
            d.transform(&a, &doc()).unwrap();
        }
        d.finish(&doc()).unwrap_or_else(|u| panic!("{}", u.cause)).0
    };
    let owes = |b: &Brep| {
        let owed = Owed::LensBound;
        b.noted().contains(&Basis::Sampled { owed })
    };
    let by = Affine::translation(Vec3::new(1.0, 2.0, 3.0));
    let maps = [by, rigid(), scale(2.0)].map(|a| [Some((a, false)), Some((a, true))]);
    let orders = || maps.iter().flatten().copied().chain([None]);
    for (part, whole) in [0.25, -0.25]
        .into_iter()
        .flat_map(|p| orders().map(move |w| (p, w)))
    {
        for (e, kept, owed) in [
            (rim[0], false, true),
            (standing[0], true, part > 0.0),
            (foot[0], true, false),
        ] {
            let b = with_neck(&base, e);
            let m = slid(&b, part, whole);
            let named = format!("{part} {e} {whole:?}");
            let a = whole.map_or(Affine::IDENTITY, |w| w.0);
            let alone = moved(&b, &a).0;
            assert_eq!(m.removed(), alone.removed(), "{named}");
            let on = kept.then(|| alone.removed_on(0).unwrap());
            assert_eq!(m.removed_on(0), on, "{named}");
            assert_eq!(owes(&m), owed, "{named}");
            assert!(!owes(&alone), "{named}");
        }
    }
    let b = with_neck(&base, rim[0]);
    let all: BTreeSet<FaceId> = b.faces().map(Face::id).collect();
    let (mut d, by) = (b.edit(), Vec3::new(1.0, 2.0, 3.0));
    d.translate_patch(&all, by, &doc()).unwrap();
    let m = d.finish(&doc()).unwrap().0;
    let ends = piece_of(&b, rim[0]).ends().map(|p| p + by);
    assert_eq!(m.removed_on(0).unwrap().ends(), ends);
    assert!(!owes(&m));
}

/// A wire of one circle, `1 + 12 eps` times as large again and again (t2, 1222yD): its start
/// vertex and its radius scale together, so it finishes each time however large the circle or
/// fine the zone. A radius kept against such a scale leaves the vertex 2.3e-5 mm behind at once.
#[test]
fn a_wire_scaled_by_roundings_again_and_again_finishes() {
    let o = Point3::ORIGIN;
    let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let a = Affine::uniform_scaling(o, 1.0 + 12.0 * f64::EPSILON).unwrap();
    for (r, zone) in [
        (8_589_934_592.0, 1e-5),
        (4_294_967_296.0, 1e-5),
        (1024.0, 1e-11),
    ] {
        let d = Document::with_resolution(Resolution::new(Length::from_mm(zone)).unwrap());
        let c = scx_curve::Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
        let round = Extent1d::new(0.0, 1.0).unwrap();
        let mut b = scx_testkit::bodies::made::wire(&Curve::Circle(c), round, &d).unwrap();
        for i in 1..=16 {
            let mut e = b.edit();
            e.transform(&a, &d).unwrap();
            b = match e.finish(&d) {
                Ok((b, _)) => b,
                Err(u) => panic!("r {r}, step {i}: {}", u.cause),
            };
        }
        let radius = b
            .edges()
            .find_map(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => Some(c.radius().mm()),
                _ => None,
            })
            .unwrap();
        let start = b.vertices().next().unwrap().point().x;
        assert!(
            (radius - start).abs() <= 16.0 * f64::EPSILON * r,
            "{radius} {start}"
        );
        assert!(radius > r * (1.0 + 150.0 * f64::EPSILON), "{radius}");
    }
}

/// A cylinder's wall and its rims take one scale, on either side of 16 roundings, and a turn
/// takes none from either.
#[test]
fn a_cylinder_s_wall_and_rims_scale_together() {
    let o = Point3::ORIGIN;
    let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let b = scx_testkit::bodies::made::cylinder(&f, mm(3.7), mm(16.0), &doc())
        .unwrap()
        .body;
    let sizes = |b: &Brep| -> Vec<f64> {
        let walls = b.faces().filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some(c.radius().mm()),
            _ => None,
        });
        let rims = b.edges().filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => Some(c.radius().mm()),
            _ => None,
        });
        walls.chain(rims).collect()
    };
    assert!(sizes(&b).len() >= 3);
    for n in [1.0, 4.0, 12.0, 15.0, 16.0, 17.0, 18.0, 1000.0] {
        let k = 1.0 + n * f64::EPSILON;
        let a = Affine::uniform_scaling(o, k).unwrap();
        for r in sizes(&moved(&b, &a).0) {
            assert!((r - 3.7 * k).abs() <= f64::EPSILON * 3.7, "{n}: {r}");
        }
    }
    for i in 0..100 {
        let t = f64::from(i);
        let a = Affine::rotation(o, Vec3::new(1.0, t, 3.0), 0.063 * t + 0.1).unwrap();
        assert!(
            sizes(&moved(&b, &a).0).iter().all(|&r| r == 3.7),
            "turn {i}"
        );
    }
}

/// The gap of a use's lift from its edge's curve at nine points, as `finish` reads it.
fn use_gap(s: &Surface, on: &Curve2, c: &Curve, over: &Extent1d) -> f64 {
    (0..=8)
        .map(|i| over.min() + f64::from(i) / 8.0 * (over.max() - over.min()))
        .map(|t| (s.point(on.point(t)) - c.point(t)).length())
        .fold(0.0, f64::max)
}

/// A flat sheet whose pcurves stand off its edges by `off` in the plane. Each use records its gap
/// times `on_use`, each edge that gap times `on_edge`, or nothing.
fn loose_sheet(off: [f64; 2], on_use: Option<f64>, on_edge: Option<f64>) -> Brep {
    let b = body(Kind::QuadSheet, 1, 1);
    let mut draft = b.edit();
    let mut gaps = Vec::new();
    let states = |mm: f64| Arc::new(Recorded::measured(Length::from_mm(mm)).unwrap());
    for f in b.faces() {
        let record = draft.face_mut(f.id()).unwrap();
        for u in record.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let EdgeShape::Curve { curve: c, .. } = b.edge(u.edge).unwrap().shape() else {
                panic!("a sheet's edge without a curve");
            };
            let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                panic!("a sheet's use without a pcurve");
            };
            let Curve2::Line(l) = &*curve else {
                panic!("a sheet's use that is no line");
            };
            let at = l.origin() + scx_num::vector2d::Vec2::new(off[0], off[1]);
            *curve = Curve2::Line(Line2::new(at, l.direction()).unwrap());
            let gap = use_gap(f.surface(), curve, c, interval);
            u.bound = on_use.map(|k| states(k * gap));
            gaps.push((u.edge, gap));
        }
    }
    for (e, gap) in gaps {
        draft.edge_mut(e).unwrap().accuracy = on_edge.map(|k| states(k * gap));
    }
    draft.finish(&doc()).unwrap().0
}

/// Row PF12855: a use whose gap is its whole record, as where a hole just touches a side face.
/// Scaled, turned, mirrored and moved far out, the image's gap is within the image's record, so the
/// body is taken. Each record is the image of its own source's length: it grows by the images'
/// rounding alone, also one below the resolution, and an edge's that is not its use's.
#[test]
fn a_gap_as_wide_as_its_record_is_within_the_images() {
    let far = Affine::translation(Vec3::new(1.0e4, 0.0, -3.0e3));
    let zone = doc().resolution().zone().mm();
    let mut grew = 0;
    for off in [[0.8e-5, 0.7e-5], [1.9e-6, 0.7e-6]] {
        for on_edge in [None, Some(0.4), Some(1.0), Some(3.0)] {
            let b = loose_sheet(off, Some(1.0), on_edge);
            for place in [Affine::IDENTITY, rigid(), mirror(), far] {
                for k in [0.037, 0.75, 1.0, 1.1, 1.2, 1.7, 2.0, 3.0, 7.3, 25.4, 304.8] {
                    let what = format!("{off:?} {on_edge:?} by {k}");
                    let m = moved(&b, &(place * scale(k))).0;
                    let uses = |b: &Brep| -> Vec<(Option<f64>, Option<f64>)> {
                        let mm = |r: Option<&Recorded>| r.map(|r| r.acc.length().mm());
                        let all = b.faces().flat_map(|f| f.uses().collect::<Vec<_>>());
                        all.map(|u| (mm(u.bound()), mm(u.edge().accuracy())))
                            .collect()
                    };
                    let (had, got) = (uses(&b), uses(&m));
                    let f = m.faces().next().unwrap();
                    for ((u, had), got) in f.uses().zip(had).zip(got) {
                        let (
                            UseGeom::Pcurve { curve, interval },
                            EdgeShape::Curve { curve: c, .. },
                        ) = (u.geom(), u.edge().shape())
                        else {
                            panic!("a sheet's use without a pcurve");
                        };
                        let gap = use_gap(f.surface(), curve, c, interval);
                        let (of, is) = (had.0.unwrap(), got.0.unwrap());
                        assert!(gap <= is.max(zone), "{what}: {gap:e} for {is:e}");
                        assert!(is >= k * of * (1.0 - 1e-15), "{what}: {is:e} of {of:e}");
                        assert!(is <= k * of + 1e-8, "{what}: {is:e} of {of:e}");
                        grew += usize::from(gap > k * of);
                        match (had.1, got.1) {
                            // no record: the resolution's image, where that is wider
                            (None, None) => assert!(k <= 1.0 + 1e-12, "{what}"),
                            (None, Some(is)) => {
                                assert!((is - k * zone).abs() <= 1e-8, "{what}: {is:e}");
                            }
                            (Some(of), Some(is)) if on_edge == Some(1.0) => {
                                assert!((is - k * of).abs() <= 1e-8, "{what}: {is:e} of {of:e}");
                            }
                            // a use's gap that is not the edge's length says nothing of the edge
                            (Some(of), Some(is)) => {
                                let off = (is - k * of).abs();
                                assert!(off <= 1e-14 * k * of, "{what}: {is:e} of {of:e}");
                            }
                            (Some(_), None) => panic!("{what}: an edge's record dropped"),
                        }
                    }
                }
            }
        }
    }
    assert!(
        grew > 0,
        "no image's gap passed the record scaled: the test reaches nothing"
    );
}

/// A record that states less than the gap is not made good by a map. Within the resolution `finish`
/// takes the body all the same. Scaled up past it the gap is refused, whatever the edges record.
#[test]
fn a_record_short_of_its_gap_is_refused_where_the_map_takes_it_past_the_resolution() {
    for on_edge in [None, Some(0.6), Some(1.0), Some(3.0)] {
        let b = loose_sheet([1.9e-6, 0.7e-6], Some(0.6), on_edge);
        moved(&b, &scale(2.0));
        for k in [7.3, 25.4] {
            let mut draft = b.edit();
            draft.transform(&scale(k), &doc()).unwrap();
            let e = draft.finish(&doc()).unwrap_err();
            let cause = format!("{:?}", e.cause);
            assert!(
                cause.contains("PcurveOffEdge"),
                "{on_edge:?} by {k}: {cause}"
            );
        }
    }
}

/// A rigid motion can keep the pcurve intact, including its original
/// 3-D frame. A later scale must carry both parts of that pcurve.
#[test]
fn an_on_chart_use_survives_a_scale_after_a_rigid_motion() {
    let taper = scx_testkit::bodies::made::cone(
        &Frame::WORLD,
        [Length::from_mm(11.), Length::from_mm(10.)],
        Length::from_mm(17.),
        &doc(),
    )
    .unwrap()
    .body;
    for b in [
        body(Kind::QuadSheet, 1, 1),
        taper,
        body(Kind::Cylinder, 1, 1),
    ] {
        let b = chart_lines(&b);
        let t = Affine::translation(Vec3::new(64000., -31000., 17000.));
        for a in [
            t,
            t * Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.23).unwrap(),
            t * Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap(),
        ] {
            let mut draft = b.edit();
            draft.transform(&a, &doc()).unwrap();
            let placed = draft.finish(&doc()).unwrap().0;
            for k in [0.25, 4.] {
                let mut draft = placed.edit();
                draft
                    .transform(&Affine::uniform_scaling(Point3::ORIGIN, k).unwrap(), &doc())
                    .unwrap();
                let result = draft.finish(&doc()).unwrap().0;
                assert_eq!(result.edges().len(), b.edges().len());
            }
        }
    }
}

fn chart_lines(b: &Brep) -> Brep {
    let mut draft = b.edit();
    let mut changed = 0;
    for face in b.faces() {
        let chart = face.surface().chart().unwrap();
        let record = draft.face_mut(face.id()).unwrap();
        for u in record.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                continue;
            };
            let EdgeShape::Curve {
                curve: c,
                interval: over,
            } = b.edge(u.edge).unwrap().shape()
            else {
                continue;
            };
            if over != interval || !matches!(c, Curve::Line(_)) {
                continue;
            }
            let ends = [curve.point(over.min()), curve.point(over.max())];
            let on = scx_curve::OnChart::new(c.clone(), chart, *over, ends).unwrap();
            u.geom = UseGeom::Pcurve {
                curve: Curve2::OnChart(Arc::new(on)),
                interval: *over,
            };
            changed += 1;
        }
    }
    assert!(changed > 0);
    draft.finish(&doc()).unwrap().0
}

#[test]
fn a_shear_can_scale_the_placed_sheet_equally_but_not_its_original_chart() {
    let sheet = chart_lines(&body(Kind::QuadSheet, 0, 1));
    let turn = Affine::from_axes(Vec3::X, Vec3::Z, -Vec3::Y, Point3::ORIGIN);
    let shear = Affine::from_axes(
        Vec3::X * 2.,
        (Vec3::Y + Vec3::Z) * 2.,
        Vec3::Z * 2.,
        Point3::ORIGIN,
    );
    let result = moved(&moved(&sheet, &turn).0, &shear).0;
    for v in sheet.vertices() {
        assert_eq!(
            result.vertex(v.id()).unwrap().point(),
            shear.apply(turn.apply(v.point()))
        );
    }
}

/// A box stood on its side by a quarter turn, then stretched by 2 along x and z and not along y.
/// The faces that lay along z = 0 now lie along x and z, so both their directions double, though
/// their pcurves are held in a frame along x and y, where one of the two would. Each edge's lift
/// is on it, and each corner of the 8 x 6 x 4 box where the maps take it: (x, y, z) to
/// (2 x, -z, 2 y).
#[test]
fn a_box_turned_and_then_stretched_keeps_its_lifts_on_its_edges() {
    let size = [8.0, 6.0, 4.0].map(Length::from_mm);
    let b = scx_testkit::bodies::made::block(&Frame::WORLD, size, &doc())
        .unwrap()
        .body;
    let b = chart_lines(&b);
    let quarter = Affine::from_axes(Vec3::X, Vec3::Z, -Vec3::Y, Point3::ORIGIN);
    let wide = Affine::from_axes(Vec3::X * 2.0, Vec3::Y, Vec3::Z * 2.0, Point3::ORIGIN);
    let m = moved(&moved(&b, &quarter).0, &wide).0;
    for (v, w) in b.vertices().zip(m.vertices()) {
        let p = v.point();
        assert_eq!(w.point(), Point3::new(2.0 * p.x, -p.z, 2.0 * p.y));
    }
    for f in m.faces() {
        for u in f.uses() {
            let (UseGeom::Pcurve { curve, interval }, EdgeShape::Curve { curve: c, .. }) =
                (u.geom(), u.edge().shape())
            else {
                panic!("a box's use without a pcurve");
            };
            for t in [interval.min(), interval.mid(), interval.max()] {
                let off = (f.surface().point(curve.point(t)) - c.point(t)).length();
                assert!(off <= 1e-13, "{:?}: {off}", f.id());
            }
        }
    }
}

/// #1460: a map that leans and mirrors swaps each face's sides and turns each edge's fins round at
/// any size it can be made at, and one that only leans leaves both. The two products its
/// determinant is the difference of are past `f64` from about 1e103 on. (Nothing with an edge can be
/// made as small as the size at which they are 0: the edge has no direction or no radius left.)
#[test]
fn a_leaning_mirror_swaps_the_sides_at_any_size() {
    let mut wrong = Vec::new();
    for kind in [Kind::Block, Kind::Prism, Kind::Holed, Kind::Cavity] {
        let b = body(kind, 0, 2);
        for k in [1.0, 1e100, 1e105, 1e120, 1e145] {
            // of determinant -3 and 3
            for (mirror, x, y) in [
                (true, [1.0, 2.0], [2.0, 1.0]),
                (false, [2.0, 1.0], [1.0, 2.0]),
            ] {
                let [x, y] = [x, y].map(|[a, b]| Vec3::new(a, b, 0.0) * k);
                let a = Affine::from_axes(x, y, Vec3::Z * k, Point3::ORIGIN);
                let mut d = b.edit();
                d.transform(&a, &doc()).unwrap();
                let turned = |now: bool| now == mirror;
                let faces = b.faces().filter(|f| {
                    let [front, back] = f.record().sides;
                    !turned(d.face(f.id()).unwrap().record().sides == [back, front])
                });
                let edges = b.edges().filter(|e| {
                    let fins: Vec<_> = e.fins().rev().collect();
                    let now: Vec<_> = d.edge(e.id()).unwrap().fins().collect();
                    !turned(now == fins)
                });
                let (faces, edges) = (faces.count(), edges.count());
                if faces + edges > 0 {
                    let what = if mirror { "mirror" } else { "no mirror" };
                    wrong.push(format!(
                        "{} {what} {k:e}: {faces} faces, {edges} edges",
                        kind.name()
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

/// #1460: a mirror stretched so far after a turn that its determinant's products vanish is refused
/// as singular and the draft left as it was, not taken for a map that is no mirror.
#[test]
fn a_mirror_stretched_too_far_after_a_turn_is_refused() {
    let b = body(Kind::Block, 0, 2);
    let stretch = Affine::from_axes(
        Vec3::X * -1e150,
        Vec3::Y * 1e-150,
        Vec3::Z * 1e-150,
        Point3::ORIGIN,
    );
    let mut d = b.edit();
    let said = d.transform(&(stretch * rigid()), &doc());
    assert_eq!(said, Err(TransformError::MapSingular));
    let (same, _) = d.finish(&doc()).unwrap();
    assert!(
        same.faces()
            .zip(b.faces())
            .all(|(f, g)| f.record() == g.record())
    );
}
