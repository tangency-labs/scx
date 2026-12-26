// Written for solidcorex. Apache-2.0.
//! Pin fillets case `16654-fillet-tube-joint-across-a-chamfer-crease-r1`, row `PF994`: a
//! round along a slanted tube's joint on a cylinder's side, where the joint's ends lie on the
//! crease into the cylinder's top chamfer.
//!
//! A cylinder of radius 25 and height 60 on the `z` axis, its seam at 0.6131 radians from
//! `x`, with its top edge chamfered 10; a tube of radius 6 from `(0, 0, 37.5)` along
//! `(2, 0, 1) / sqrt 5` for 40, its seam at 0.6131 radians from `y` about its axis; their
//! union, and the joint rounded 1. Both seams lie away from the joint, but the cylinder's
//! seam ends on the crease where the chamfer cone's seam ends, so the open round's seam turn
//! (pin #24782) lifts it off that vertex onto the crease's arc (`seam::lift`).
//!
//! What the pin's route leaves on the corpus's copy of this part, the open round's seam turn
//! put back and each corner between a side edge and its continuation deleted, is checked by
//! the fillets corpus (`#16`). Here the part serves the join (row PF994) and the round at the
//! sizes the pin builds on its copy (rows PF1819, PF1844).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::Scope;
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The seams' angle, radians, from the case.
const SEAM: f64 = 0.6131;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body
}

/// The face on a cylinder of `radius`.
fn cylinder_face(b: &Brep, radius: f64) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - radius).abs() < 1e-9))
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The input: the chamfered cylinder and the tube, united.
fn part() -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(SEAM);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let big = made::cylinder(&frame, mm(25.0), mm(60.0), &doc)
        .unwrap()
        .body;
    let top: Vec<EdgeId> = big
        .edges()
        .filter(|e| {
            e.ends()
                .iter()
                .all(|&v| (big.vertex(v).unwrap().point().z - 60.0).abs() < 1e-9)
        })
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        })
        .map(scx_brep::Edge::id)
        .collect();
    let big = blended(
        &big,
        top,
        Size::Chamfer(Chamfer::Equal(mm(10.0))),
        Section::Chord,
    );
    let a = Vec3::new(2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
    let (y, z) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(-a.z, 0.0, a.x));
    let frame = Frame::new(Point3::new(0.0, 0.0, 37.5), a, y * c + z * s).unwrap();
    let tube = made::cylinder(&frame, mm(6.0), mm(40.0), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&big, &tube, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The joint: the edge between the two cylinders.
fn joint(b: &Brep) -> EdgeId {
    let (big, tube) = (cylinder_face(b, 25.0), cylinder_face(b, 6.0));
    let on: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            faces.contains(&big) && faces.contains(&tube)
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [edge] = on[..] else {
        panic!("one joint, not {on:?}")
    };
    edge
}

/// `Draft::join_curves_at` (row PF994): the joint cut in two, and its second piece's curve
/// replaced by that piece's own trimmed copy (the same points on the same parameters, but
/// another NURBS curve, so `join_edges_at` leaves the pair), joins back into one edge: the
/// vertex gone, the joint's points again, `check` clean, the part's volume.
#[test]
fn a_joint_cut_in_two_on_different_curves_joins_back() {
    let body = part();
    let e = joint(&body);
    let EdgeShape::Curve {
        curve: whole,
        interval,
    } = body.edge(e).unwrap().shape().clone()
    else {
        panic!("the joint has no curve")
    };
    let Curve::Nurbs(n) = &whole else {
        panic!("the joint is not NURBS: {whole:?}")
    };
    let mut d = body.edit();
    let (v, second) = d.split_edge(e, interval.mid()).unwrap();
    let g = d.edge_mut(second).unwrap();
    let EdgeShape::Curve { interval: iv, .. } = g.shape.clone() else {
        panic!("the piece has no curve")
    };
    let copy = Curve::Nurbs(Arc::new(n.trimmed(iv).unwrap()));
    assert_ne!(copy, whole);
    g.shape = EdgeShape::Curve {
        curve: copy,
        interval: iv,
    };
    assert!(
        d.join_edges_at(v, &BTreeSet::new(), &Document::default())
            .is_err()
    );
    let join = d.join_curves_at(v, &Document::default()).unwrap();
    assert_eq!((join.survivor, join.absorbed, join.vertex), (e, second, v));
    let b = d.finish(&Document::default()).unwrap().0;
    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
    assert_eq!(counts(&b), counts(&body));
    let EdgeShape::Curve {
        curve: joined,
        interval: over,
    } = b.edge(e).unwrap().shape()
    else {
        panic!("the joined edge has no curve")
    };
    assert_eq!(over, &interval);
    for i in 0..=16 {
        let t = interval.min() + interval.length() * f64::from(i) / 16.0;
        let gap = (joined.point(t) - whole.point(t)).length();
        assert!(gap <= 1e-12, "{t}: {gap}");
    }
    let (before, after) = (vol(&body), vol(&b));
    assert!(
        (before - after).abs() <= 1e-9 * before,
        "{before} vs {after}"
    );
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The joint rounded 1: scx builds the round on its own part (the refusal this row's note
/// recorded, `RunOut` at the cone end, is gone). A sound solid, one round face made, and the
/// concave joint filled: the volume grows.
fn rounded() -> (Brep, Brep) {
    let body = part();
    let ask = BlendAsk {
        edges: vec![joint(&body)],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend(&body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    (body, out)
}

#[test]
fn the_joint_s_round_on_the_part_built_here_is_a_sound_solid() {
    let (body, out) = rounded();
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    assert_eq!(report.class, scx_check::Class::Solid);
    let made: Vec<FaceId> = out
        .faces()
        .filter(|f| body.face(f.id()).is_none())
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(made.len(), 1, "{made:?}");
    // the joint is concave, so the round adds material
    let (before, after) = (vol(&body), vol(&out));
    assert!(after > before, "{before} -> {after}");
}

/// A point of `e` a thousandth of its parameter range in from its end `at_end`.
fn near_end(e: &scx_brep::Edge<'_>, at_end: bool) -> Option<(Point3, Point3)> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let (end, inside) = if at_end {
        (interval.max(), interval.max() - 1e-3 * interval.length())
    } else {
        (interval.min(), interval.min() + 1e-3 * interval.length())
    };
    Some((curve.point(end), curve.point(inside)))
}

/// Row `PF994`, the no-corner check: the pin deletes each corner between a side edge and its
/// continuation (its `DeleteTopologicalVertex`), so no vertex is left with two edges of the
/// same two faces that run on tangent through it. At the crease into the chamfer, at
/// `(24.27, 5.99, 50)`, the two NURBS edges between the same two faces both run out of the
/// corner (row PF1819): `Draft::join_curves_at` turns one, as the pin joins by the ends at
/// the vertex whichever way each edge runs, and the corner goes.
#[test]
fn the_round_leaves_no_vertex_between_edges_that_continue_each_other() {
    let (_, out) = rounded();
    let mut corners = Vec::new();
    for v in out.vertices() {
        let es: Vec<_> = v.edges().collect();
        let [a, b] = &es[..] else { continue };
        let faces =
            |e: &scx_brep::Edge<'_>| -> BTreeSet<FaceId> { e.fins().map(|f| f.face).collect() };
        if a.id() == b.id() || faces(a) != faces(b) || faces(a).len() != 2 {
            continue;
        }
        let at = |e: &scx_brep::Edge<'_>| {
            let [s, t] = [false, true]
                .map(|end| near_end(e, end).filter(|(p, _)| (*p - v.point()).length() < 1e-6));
            s.or(t).map(|(p, q)| (q - p).normalized())
        };
        if let (Some(Some(da)), Some(Some(db))) = (at(a), at(b)) {
            // opposite directions out of the vertex: the edges run on through it
            if da.dot(*db) < -0.999 {
                corners.push((v.id(), v.point()));
            }
        }
    }
    assert!(corners.is_empty(), "{corners:?}");
}

/// Row PF1844: the joint rounded 0.5. This part's round once refused `RibTrace` on the
/// chamfer cone at the joint's far end (docs/88 PF1819); the pin builds it on its copy of the
/// part (`16654` r1, fillets corpus `#16`, the size changed; pin 303f928276 `blend`,
/// `Corners::Filled`), as it builds 0.25, 0.75 and 1 (scx builds those too, adding the pin's
/// volumes; docs/88 ledger-blend-63 slice 1). A sound solid with one round face, adding the
/// material the pin's round adds: the pin's added volume, its rounded body's volume less its
/// part's, both at relative accuracy 1e-11.
#[test]
fn the_joint_s_half_round_builds_as_the_pin_s_adding_its_volume() {
    // r 0.5 only: a version looping over all four sizes sat past 5 minutes in a nextest lane
    // run (killed), where a probe building the same four sizes and volumes took 4.5 s
    // the pin's added volume
    const PIN: f64 = 0.381_491_030_7;
    let body = part();
    let ask = BlendAsk {
        edges: vec![joint(&body)],
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend(&body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    assert_eq!(report.class, scx_check::Class::Solid);
    let made = out.faces().filter(|f| body.face(f.id()).is_none()).count();
    assert_eq!(made, 1);
    // four volumes (two here, two the pin's), each within 1e-11 of the part's volume, plus
    // the pin's figure's last printed digit
    let before = vol(&body);
    let added = vol(&out) - before;
    let bound = 4.0 * 1e-11 * before + 1e-10;
    assert!((added - PIN).abs() <= bound, "{added} vs the pin's {PIN}");
}

/// Row PF7512: the part with no accuracy recorded, as a body read from a file (the corpus's
/// `#16`). The tube's crossing with the chamfer cone stands off the tube within the resolution
/// and says no more; the round's end runs it on by a marched piece read to `6.4e-9`, and the two
/// become one edge (row PF994). Every edge lies within what it records of its cylinders: the
/// joined ones recorded the marched piece's `6.4e-9` over the whole of both.
#[test]
fn a_joint_run_on_by_a_march_records_how_far_the_whole_edge_stands_off() {
    let body = part();
    let mut d = body.edit();
    for e in body.edges() {
        d.edge_mut(e.id()).unwrap().accuracy = None;
    }
    let body = d.finish(&Document::default()).unwrap().0;
    let out = blended(
        &body,
        vec![joint(&body)],
        Size::Radius(mm(1.0)),
        Section::Circle,
    );
    let zone = out.resolution().zone().mm();
    let mut recorded = 0;
    for e in out.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let says = (e.accuracy())
            .and_then(scx_num::cert::Recorded::stated)
            .map(|a| a.length().mm());
        for f in e.fins().filter_map(|f| out.face(f.face)) {
            let off = |p: Point3| {
                let axis = |frame: &Frame| {
                    let (d, z): (Vec3, Vec3) = (p - frame.origin(), frame.z().into());
                    let h = d.dot(z);
                    (h, (d - z * h).length())
                };
                match f.surface() {
                    Surface::Cylinder(c) => Some((axis(c.frame()).1 - c.radius().mm()).abs()),
                    _ => None,
                }
            };
            for i in 0..=1024 {
                let t = interval.min() + interval.length() * f64::from(i) / 1024.0;
                let Some(d) = off(curve.point(t)) else { break };
                assert!(
                    d <= says.unwrap_or(zone) + 1e-12,
                    "{:?} at {t}: {d} off, {says:?} recorded",
                    e.id()
                );
            }
        }
        recorded += usize::from(says.is_some());
    }
    assert!(recorded > 0);
}
