// Written for solidcorex. Apache-2.0.
//! Truth ports of the pin's B-rep editing tests (research 81 §35, TP-brep-c): what a map
//! does to the accuracies a body records, and how closely a curved face's box holds it.
//! Each is checked against what has to hold, never against numbers the pin wrote:
//!
//! - a bound on a distance is unchanged by an isometry and scales by `k` under a
//!   similarity of ratio `k` (a bound that falls inside the resolution is no longer kept);
//! - a face's box holds every point of the face, and stands off its sampled hull by a
//!   small part of the face's size.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, Face, UvSide, VertexId};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::{Kind, generate};

fn doc() -> Document {
    Document::default()
}

fn body(kind: Kind, seed: u64, size: usize) -> Brep {
    generate(kind, seed, size)
        .unwrap()
        .draft
        .finish(&doc())
        .unwrap()
        .0
}

fn moved(b: &Brep, a: &Affine) -> Brep {
    let mut d = b.edit();
    d.transform(a, &doc()).unwrap();
    d.finish(&doc())
        .unwrap_or_else(|u| panic!("finish after the map: {}", u.cause))
        .0
}

fn measured(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    })
}

fn edge_acc(b: &Brep, e: EdgeId) -> Option<f64> {
    b.edge(e).unwrap().accuracy().map(|r| r.acc.length().mm())
}

fn vertex_acc(b: &Brep, v: VertexId) -> Option<f64> {
    b.vertex(v).unwrap().accuracy().map(|r| r.acc.length().mm())
}

fn close(got: Option<f64>, want: f64) -> bool {
    got.is_some_and(|g| (g - want).abs() <= 1e-12 * want)
}

/// The pin's `transform_scales_each_tolerance_wr507`. A block records a wide bound on one
/// edge and one vertex and a narrow one (three times the resolution) on another edge. A
/// mirror and a rotation keep every bound; a scaling by 2 doubles each, and gives every
/// other entity twice the resolution; a scaling by 1/4 quarters the wide bounds and the
/// narrow one, now inside the resolution. The pin drops that one: an edge keeps it here, for
/// the volume closes its faces by it (row PF8011). A face's accuracy is its uses' pcurve bounds
/// only (research 98, as the pin's face tolerance never takes its edges'), less those its
/// edge's own record already holds ((a1e)), so no face using the wide edge reports the wide
/// bound.
#[test]
fn recorded_bounds_ride_isometries_and_scale_with_similarities() {
    let zone = doc().resolution().zone().mm();
    let block = body(Kind::Block, 1, 1);
    let edges: Vec<EdgeId> = block.edges().map(scx_brep::Edge::id).collect();
    let (wide_edge, narrow_edge) = (edges[0], edges[edges.len() - 1]);
    let v = block.edge(wide_edge).unwrap().ends()[0];
    assert!(!block.edge(narrow_edge).unwrap().ends().contains(&v));
    let wide = 1e-3;
    let narrow = 3.0 * zone;
    let mut d = block.edit();
    d.edge_mut(wide_edge).unwrap().accuracy = Some(measured(wide));
    d.edge_mut(narrow_edge).unwrap().accuracy = Some(measured(narrow));
    d.vertex_mut(v).unwrap().accuracy = Some(measured(wide));
    let (b, _) = d.finish(&doc()).unwrap();

    let turn = Affine::rotation(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
        std::f64::consts::FRAC_PI_4,
    )
    .unwrap();
    let mirror = Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap();
    let k2 = Affine::uniform_scaling(Point3::new(0.5, 0.5, 0.5), 2.0).unwrap();
    let k4 = Affine::uniform_scaling(Point3::new(0.5, 0.5, 0.5), 0.25).unwrap();
    let cases: [Case; 4] = [
        ("mirror", mirror, 1.0, narrow, None),
        ("rotate", turn, 1.0, narrow, None),
        ("scale 2", k2, 2.0, 2.0 * narrow, Some(2.0 * zone)),
        ("scale 1/4", k4, 0.25, 0.25 * narrow, None),
    ];
    for (name, map, k, narrow_after, rest) in cases {
        let m = moved(&b, &map);
        assert!(
            close(edge_acc(&m, wide_edge), k * wide),
            "{name}: wide edge"
        );
        assert!(close(vertex_acc(&m, v), k * wide), "{name}: vertex");
        assert!(
            close(edge_acc(&m, narrow_edge), narrow_after),
            "{name}: narrow edge"
        );
        for e in m
            .edges()
            .filter(|e| e.id() != wide_edge && e.id() != narrow_edge)
        {
            match rest {
                Some(r) => assert!(close(edge_acc(&m, e.id()), r), "{name}: {}", e.id()),
                None => assert_eq!(edge_acc(&m, e.id()), None, "{name}: {}", e.id()),
            }
        }
        let mut using = 0;
        for f in m.faces() {
            if f.uses().any(|u| u.edge().id() == wide_edge) {
                using += 1;
                let acc = f.accuracy().map(|a| a.length().mm());
                // (a1e): a use's bound its edge's record already holds is skipped
                let uses = f
                    .uses()
                    .filter_map(|u| {
                        let b = u.bound().map(|r| r.acc.length().mm())?;
                        let held = u.edge().accuracy().map(|r| r.acc.length().mm());
                        held.is_none_or(|e| e < b).then_some(b)
                    })
                    .fold(None, |a: Option<f64>, b| Some(a.map_or(b, |a| a.max(b))));
                assert_eq!(acc, uses, "{name}: face {}", f.id());
                assert!(
                    acc.is_none_or(|a| a < k * wide),
                    "{name}: face {} {acc:?}",
                    f.id()
                );
            }
        }
        assert_eq!(using, 2, "{name}: an edge of a block bounds two faces");
    }
}

/// PF13126: a block's top raised by `h` and its rim left where it was, each edge recorded at 0.005
/// and each of the top's uses at the gap: past the record by a hair (a hundredth of the zone) as by
/// more, the gap is the top's accuracy, for its surface is that far off all along the rim.
#[test]
fn a_gap_a_hair_past_its_edges_records_is_the_faces() {
    let block = body(Kind::Block, 1, 1);
    let up = |f: &Face<'_>| match f.surface() {
        Surface::Plane(p) => f.uses().next().is_some_and(|u| {
            p.frame().origin().z.abs() > 1e-9
                && p.frame().z().z.abs() > 0.5
                && u.edge().ends().len() == 2
        }),
        _ => false,
    };
    let top = block.faces().find(up).unwrap();
    let Surface::Plane(plane) = top.surface() else {
        unreachable!()
    };
    let f = *plane.frame();
    let rim: Vec<EdgeId> = top.uses().map(|u| u.edge().id()).collect();
    assert_eq!(rim.len(), 4);
    for h in [0.005_000_08, 0.005_000_18, 0.004_999] {
        let mut d = block.edit();
        for &e in &rim {
            d.edge_mut(e).unwrap().accuracy = Some(measured(0.005));
        }
        let rec = d.face_mut(top.id()).unwrap();
        let raised = Frame::new(f.origin() + Vec3::Z * h, *f.z(), *f.x());
        rec.surface = Surface::Plane(Plane::new(raised.unwrap()));
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.bound = Some(measured(h + 1e-12));
        }
        let (b, _) = d.finish(&doc()).unwrap();
        let face = b.face(top.id()).unwrap();
        let mm = |a: Option<Accuracy>| a.map(|a| a.length().mm());
        let past = h > 0.005;
        assert_eq!(mm(face.accuracy()), past.then_some(h + 1e-12));
        assert_eq!(
            mm(face.rim_accuracy()),
            Some(if past { h + 1e-12 } else { 0.005 })
        );
    }
}

/// Research 98 (PF2329): a face's accuracy is the largest pcurve bound of its uses, never its
/// edges' or vertices' own records, and (step (a1e)) not a bound its edge's own record already
/// holds. A block records wide bounds on one edge (1e-3) and its start vertex (2e-3), a tight
/// pcurve bound (5e-5) on one of that edge's two uses, inside the edge's record, and the same
/// 5e-5 on that face's use of another edge, which records nothing: the face reads 5e-5 from the
/// second use only (without it, nothing), the other face reads nothing, and every face away
/// from the edges reads nothing. The face box still holds each of the face's boundary curves (the
/// pcurve bound is the curve's distance to the surface), and the edge and vertex boxes are
/// still grown by their own records.
#[test]
fn a_face_takes_its_pcurve_bounds_not_its_edges_records() {
    let block = body(Kind::Block, 1, 1);
    let e = block.edges().next().unwrap().id();
    let v = block.edge(e).unwrap().ends()[0];
    let users: Vec<_> = block
        .faces()
        .filter(|f| f.uses().any(|u| u.edge().id() == e))
        .map(Face::id)
        .collect();
    assert_eq!(users.len(), 2, "an edge of a block bounds two faces");
    let (tight, edge_wide, vertex_wide) = (5e-5, 1e-3, 2e-3);
    let mut d = block.edit();
    d.edge_mut(e).unwrap().accuracy = Some(measured(edge_wide));
    d.vertex_mut(v).unwrap().accuracy = Some(measured(vertex_wide));
    let rec = d.face_mut(users[0]).unwrap();
    let u = rec
        .loops
        .iter_mut()
        .flat_map(|l| &mut l.uses)
        .find(|u| u.edge == e)
        .unwrap();
    u.bound = Some(measured(tight));
    // the same face's first other edge, and the other face using it (each block edge bounds
    // two faces)
    let other = block
        .face(users[0])
        .unwrap()
        .uses()
        .map(|u| u.edge().id())
        .find(|&g| g != e)
        .unwrap();
    // the face holding only the use inside its edge's record reads nothing ((a1e))
    let (inside, _) = d.clone().finish(&doc()).unwrap();
    assert_eq!(inside.face(users[0]).unwrap().accuracy(), None, "(a1e)");
    let rec = d.face_mut(users[0]).unwrap();
    let u = rec
        .loops
        .iter_mut()
        .flat_map(|l| &mut l.uses)
        .find(|u| u.edge == other)
        .unwrap();
    u.bound = Some(measured(tight));
    let (b, _) = d.finish(&doc()).unwrap();

    for f in b.faces() {
        let acc = f.accuracy().map(|a| a.length().mm());
        if f.id() == users[0] {
            assert!(close(acc, tight), "{}: {acc:?}", f.id());
        } else {
            assert_eq!(acc, None, "{}: takes no edge or vertex record", f.id());
        }
        // The rim's records still reach the face as a whole: the largest of its accuracy,
        // its edges' and their end vertices' records.
        let at_v = f
            .uses()
            .any(|u| u.edge().start().id() == v || u.edge().end().id() == v);
        let at_e = f.uses().any(|u| u.edge().id() == e);
        let rim = f.rim_accuracy().map(|a| a.length().mm());
        if at_v {
            assert!(close(rim, vertex_wide), "{}: rim {rim:?}", f.id());
        } else if at_e {
            assert!(close(rim, edge_wide), "{}: rim {rim:?}", f.id());
        } else {
            assert_eq!(rim, None, "{}: rim", f.id());
        }
        let fb = f.bounding_box().unwrap();
        for u in f.uses() {
            let edge = u.edge();
            if let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() {
                for i in 0..=16 {
                    let t =
                        interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
                    assert!(
                        holds(fb, curve.point(t)),
                        "{}: edge {} curve",
                        f.id(),
                        edge.id()
                    );
                }
            }
        }
    }
    assert!(close(edge_acc(&b, e), edge_wide));
    assert!(close(vertex_acc(&b, v), vertex_wide));
    let eb = b.edge(e).unwrap().bounding_box().unwrap();
    let vp = b.vertex(v).unwrap().point();
    let reach = |bx: Extent3d, p: Point3| {
        let (lo, hi) = (bx.min(), bx.max());
        [
            p.x - lo.x,
            p.y - lo.y,
            p.z - lo.z,
            hi.x - p.x,
            hi.y - p.y,
            hi.z - p.z,
        ]
        .into_iter()
        .fold(f64::INFINITY, f64::min)
    };
    assert!(
        reach(eb, vp) >= edge_wide,
        "the edge box is grown by its own record"
    );
}

/// (name, map, ratio, the narrow edge's bound after, every other entity's bound after)
type Case = (&'static str, Affine, f64, f64, Option<f64>);

fn holds(b: Extent3d, p: Point3) -> bool {
    let (lo, hi) = (b.min(), b.max());
    (lo.x..=hi.x).contains(&p.x) && (lo.y..=hi.y).contains(&p.y) && (lo.z..=hi.z).contains(&p.z)
}

/// The pin's `a_cone_side_face_gets_the_box_of_its_frustum` (and its cylinder, sphere and
/// torus kin): every face of each curved kind gets a box, the box holds a grid of the
/// face's points (its boundary circles among them), and on each side it stands off the
/// sampled hull by under a quarter of the hull's diagonal. A box that misses a point is
/// wrong; one much larger than the face would make every box query near it slow.
#[test]
fn a_curved_face_s_box_holds_it_closely() {
    const N: u32 = 24;
    for kind in [Kind::Cylinder, Kind::Cone, Kind::Sphere, Kind::Torus] {
        for size in [1, 3] {
            let b = body(kind, 7, size);
            for face in b.faces() {
                let bx = face
                    .bounding_box()
                    .unwrap_or_else(|| panic!("{kind:?}: {} has no box", face.id()));
                let uv = face.uv_box().unwrap();
                let (lo, hi) = (uv.min(), uv.max());
                let mut hull: Option<(Point3, Point3)> = None;
                for i in 0..=N {
                    for j in 0..=N {
                        let p = Point2::new(
                            lo.x + (hi.x - lo.x) * f64::from(i) / f64::from(N),
                            lo.y + (hi.y - lo.y) * f64::from(j) / f64::from(N),
                        );
                        match face.contains_uv(p) {
                            Some(UvSide::Inside | UvSide::Near) => {}
                            Some(UvSide::Outside) => continue,
                            None => panic!("{kind:?}: {} cannot tell {p:?}", face.id()),
                        }
                        let q = face.surface().point(p);
                        assert!(holds(bx, q), "{kind:?}: {q:?} of {} outside", face.id());
                        hull = Some(match hull {
                            None => (q, q),
                            Some((a, c)) => (
                                Point3::new(a.x.min(q.x), a.y.min(q.y), a.z.min(q.z)),
                                Point3::new(c.x.max(q.x), c.y.max(q.y), c.z.max(q.z)),
                            ),
                        });
                    }
                }
                let (a, c) = hull.unwrap_or_else(|| panic!("{kind:?}: {} empty", face.id()));
                let diag = (c - a).length();
                let slack = 0.25 * diag;
                let (blo, bhi) = (bx.min(), bx.max());
                for off in [
                    a.x - blo.x,
                    a.y - blo.y,
                    a.z - blo.z,
                    bhi.x - c.x,
                    bhi.y - c.y,
                    bhi.z - c.z,
                ] {
                    assert!(
                        off <= slack,
                        "{kind:?} size {size}: {} stands off {off} against {diag}",
                        face.id()
                    );
                }
            }
        }
    }
}

/// How far `p` lies inside `b` on its nearest side (negative when outside).
fn reach(b: Extent3d, p: Point3) -> f64 {
    let (lo, hi) = (b.min(), b.max());
    [
        p.x - lo.x,
        p.y - lo.y,
        p.z - lo.z,
        hi.x - p.x,
        hi.y - p.y,
        hi.z - p.z,
    ]
    .into_iter()
    .fold(f64::INFINITY, f64::min)
}

/// The pin's #26899 (`proved_face_box`, the split-face box a fillet and a boolean's apart test
/// read): a face's box holds every point of the face within the records of the face, its edges
/// and their end vertices. On a block (plane faces) and a cylinder (curved), one edge records
/// 1e-3 and its start vertex 2e-3: every face using the edge holds each point of the edge's
/// curve at least 1e-3 inside its box, and the vertex at least 2e-3 inside, so a point within
/// those records of the face is never outside its box. scx reads the trims in the body's
/// records, so the pin's second growth (trims a classification makes later) has no case here.
#[test]
fn a_face_s_box_holds_its_rim_within_their_records() {
    let (edge_wide, vertex_wide) = (1e-3, 2e-3);
    for kind in [Kind::Block, Kind::Cylinder] {
        let b0 = body(kind, 1, 1);
        let e = b0
            .edges()
            .find(|e| matches!(e.shape(), scx_brep::EdgeShape::Curve { .. }))
            .unwrap()
            .id();
        let v = b0.edge(e).unwrap().ends()[0];
        let mut d = b0.edit();
        d.edge_mut(e).unwrap().accuracy = Some(measured(edge_wide));
        d.vertex_mut(v).unwrap().accuracy = Some(measured(vertex_wide));
        let (b, _) = d.finish(&doc()).unwrap();
        let vp = b.vertex(v).unwrap().point();
        let mut using = 0;
        for f in b.faces().filter(|f| f.uses().any(|u| u.edge().id() == e)) {
            using += 1;
            let fb = f.bounding_box().unwrap();
            let edge = b.edge(e).unwrap();
            let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
                panic!("chosen with a curve");
            };
            for i in 0..=16 {
                let t = interval.min() + interval.length() * f64::from(i) / 16.0;
                let r = reach(fb, curve.point(t));
                assert!(r >= edge_wide, "{kind:?} {}: edge point {i} {r}", f.id());
            }
            let r = reach(fb, vp);
            assert!(r >= vertex_wide, "{kind:?} {}: vertex {r}", f.id());
        }
        assert!(using >= 1, "{kind:?}: the edge bounds a face");
    }
}
