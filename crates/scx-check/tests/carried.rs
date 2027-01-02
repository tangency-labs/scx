// Written for solidcorex. Apache-2.0.
//! What a step's check tells apart as the body's own old faults (`Findings::carried`, row `PF12554`, scx issue
//! #3221): records past the ratio limit on an edge and a vertex of a block, as an import leaves them, and a
//! step that changes something else, widens them, or makes one of its own.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{
    Brep, Document, Draft, Edge, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord,
    LoopRecord, RegionId, ShellRecord, UseGeom, Vertex, VertexId, VertexRecord,
};
use scx_check::{Finding, Findings, Scope, check, check_edit, check_feature, check_since};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::block;

fn recorded(mm: f64) -> Arc<Recorded> {
    let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
    let basis = Basis::Stated;
    Arc::new(Recorded { acc, basis })
}

/// `body` with these records written.
fn with(body: &Brep, edges: &[(EdgeId, f64)], vertices: &[(VertexId, f64)]) -> Brep {
    let mut d = body.edit();
    for &(e, mm) in edges {
        d.edge_mut(e).unwrap().accuracy = Some(recorded(mm));
    }
    for &(v, mm) in vertices {
        d.vertex_mut(v).unwrap().accuracy = Some(recorded(mm));
    }
    d.finish(&Document::default()).unwrap().0
}

fn plain() -> Brep {
    let size = [40.0, 30.0, 20.0].map(Length::from_mm);
    block(&Frame::WORLD, size, &Document::default())
        .unwrap()
        .body
}

/// The step's check of `now` from `was`, the same answer from each entry that is given `was`.
fn step(now: &Brep, was: &Brep) -> Findings {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let found = check_edit(now, was, None, &mut plain.cx(&doc), Scope::Feature).unwrap();
    let since = check_since(now, was, None, &[], &mut plain.cx(&doc), Scope::Feature).unwrap();
    let feature = check_feature(now, was, &[], &mut plain.cx(&doc)).unwrap();
    for other in [&since, &feature] {
        assert_eq!((&other.list, &other.carried), (&found.list, &found.carried));
    }
    found
}

/// The entities named: edges past the limit, then vertices.
fn named(list: &[Finding]) -> (Vec<EdgeId>, Vec<VertexId>) {
    let (mut edges, mut vertices) = (Vec::new(), Vec::new());
    for f in list {
        match *f {
            Finding::WideEdge { edge, .. } => edges.push(edge),
            Finding::WideVertex { vertex, .. } => vertices.push(vertex),
            ref other => panic!("{other:?}"),
        }
    }
    (edges, vertices)
}

/// Two edges that share no vertex, and a vertex on neither.
fn picked(b: &Brep) -> (EdgeId, EdgeId, VertexId) {
    let ids: Vec<EdgeId> = b.edges().map(Edge::id).collect();
    let ends = |e: EdgeId| b.edge(e).unwrap().ends();
    let apart = |e: EdgeId, v: VertexId| !ends(e).contains(&v);
    let first = ids[0];
    let other = (ids.iter().copied())
        .find(|&e| ends(e).into_iter().all(|v| apart(first, v)))
        .unwrap();
    let corner = (b.vertices().map(Vertex::id))
        .find(|&v| apart(first, v) && apart(other, v))
        .unwrap();
    (first, other, corner)
}

#[test]
fn only_what_the_body_had_no_wider_is_carried() {
    let whole = plain();
    let (edge, other, corner) = picked(&whole);
    let was = with(&whole, &[(edge, 0.015)], &[(corner, 0.025)]);

    // a step on another edge leaves both, and one that narrows them does too
    for (e, v) in [(0.015, 0.025), (0.012, 0.022)] {
        let now = with(&whole, &[(edge, e), (other, 5e-5)], &[(corner, v)]);
        let found = step(&now, &was);
        assert!(found.list.is_empty(), "{:?}", found.list);
        assert_eq!(named(&found.carried), (vec![edge], vec![corner]));
        assert!(!found.is_clean());
        // asked without the body before, both are findings
        let doc = Document::default();
        for scope in [Scope::Feature, Scope::Full] {
            let alone = check(&now, &mut PlainCx::new().cx(&doc), scope).unwrap();
            assert_eq!(alone.list, found.carried);
            assert!(alone.carried.is_empty());
        }
    }

    // wider than before
    let now = with(&whole, &[(edge, 0.0151)], &[(corner, 0.0251)]);
    let found = step(&now, &was);
    assert_eq!(named(&found.list), (vec![edge], vec![corner]));
    assert!(found.carried.is_empty());

    // the step's own beside the old one
    let now = with(&was, &[(other, 0.015)], &[]);
    let found = step(&now, &was);
    assert_eq!(named(&found.list), (vec![other], vec![]));
    assert_eq!(named(&found.carried), (vec![edge], vec![corner]));

    // a body with none reads as it did
    let now = with(&whole, &[(other, 5e-5)], &[]);
    assert!(step(&now, &whole).is_clean());
}

/// The same record on an edge or a corner that the step moved is the step's.
#[test]
fn a_moved_edge_or_corner_is_the_step_s() {
    let whole = plain();
    let (edge, _, corner) = picked(&whole);
    let was = with(&whole, &[(edge, 0.015)], &[(corner, 0.025)]);
    let mut d = was.edit();
    let by = scx_num::math::Affine::translation(Vec3::new(0.0, 0.0, 1.0));
    d.transform(&by, &Document::default()).unwrap();
    let now = d.finish(&Document::default()).unwrap().0;
    let found = step(&now, &was);
    assert_eq!(named(&found.list), (vec![edge], vec![corner]));
    assert!(found.carried.is_empty());
}

/// `over` with its start moved in by `by[0]` and its end by `by[1]`.
fn within(over: &Extent1d, by: [f64; 2]) -> Extent1d {
    Extent1d::new(over.min() + by[0], over.max() - by[1]).unwrap()
}

/// `body` with the edge `id` and its two trims ending `by` short of its vertices, which stay, and recorded as
/// `mm` by `basis`; and its two ends' vertices recorded as `ends`, 0 for no record.
fn short(body: &Brep, id: EdgeId, by: [f64; 2], (mm, basis): (f64, Basis), ends: [f64; 2]) -> Brep {
    let edge = body.edge(id).unwrap();
    let EdgeShape::Curve { interval: all, .. } = edge.shape() else {
        panic!("a side of the block is a line");
    };
    // the line runs evenly: from a length to a stretch of its parameter
    let length = edge.start().point().distance(edge.end().point());
    let by = by.map(|mm| mm * (all.max() - all.min()) / length);
    let mut d = body.edit();
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    for f in faces {
        for l in &mut d.face_mut(f).unwrap().loops {
            for u in l.uses.iter_mut().filter(|u| u.edge == id) {
                if let UseGeom::Pcurve { interval, .. } = &mut u.geom {
                    *interval = within(interval, by);
                }
            }
        }
    }
    let e = d.edge_mut(id).unwrap();
    if let EdgeShape::Curve { interval, .. } = &mut e.shape {
        *interval = within(interval, by);
    }
    let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
    e.accuracy = Some(Arc::new(Recorded { acc, basis }));
    for (v, mm) in edge.ends().into_iter().zip(ends) {
        d.vertex_mut(v).unwrap().accuracy = (mm > 0.0).then(|| recorded(mm));
    }
    d.finish(&Document::default()).unwrap().0
}

/// How many findings name the edge's record: a bridge, or, past the limit, the width.
fn records(list: &[Finding], id: EdgeId) -> usize {
    (list.iter())
        .filter(|f| match f {
            Finding::LooseEdge { edge, .. } | Finding::WideEdge { edge, .. } => *edge == id,
            _ => false,
        })
        .count()
}

/// An edge that ends 0.0004 mm short of its vertex, at either end, has no fault there while an importer stated
/// its record or while the vertex's record reaches over the gap. Once the step takes that away the fault is new,
/// also in an edge that was too wide before, whose one finding names the width alone.
#[test]
fn an_end_that_was_bridged_otherwise_before_is_a_new_fault() {
    let whole = plain();
    let id = whole.edges().next().unwrap().id();
    let own = |now: &Brep, was: &Brep| {
        let found = step(now, was);
        let parts = (records(&found.list, id), records(&found.carried, id));
        assert!(parts == (1, 0) || parts == (0, 1), "{found:?}");
        parts.0 == 1
    };
    for (mm, by) in [1e-3, 0.015]
        .into_iter()
        .flat_map(|mm| [(mm, [4e-4, 0.0]), (mm, [0.0, 4e-4])])
    {
        let held = by.map(|b| if b > 0.0 { 5e-4 } else { 0.0 });
        let made = |by, basis, ends| short(&whole, id, by, (mm, basis), ends);
        let now = made(by, Basis::Measured, [0.0; 2]);
        // the same fault before, a vertex's record that reached, an importer's, and an edge that ran to its ends
        assert!(!own(&now, &now.clone()), "{mm} {by:?}");
        assert!(own(&now, &made(by, Basis::Measured, held)), "{mm} {by:?}");
        assert!(own(&now, &made(by, Basis::Stated, [0.0; 2])), "{mm} {by:?}");
        let full = made([0.0; 2], Basis::Measured, [0.0; 2]);
        assert!(own(&now, &full), "{mm} {by:?}");
        // the other end's fault does not answer for it
        let both = made([4e-4; 2], Basis::Measured, [0.0; 2]);
        assert!(
            own(&both, &made([4e-4; 2], Basis::Measured, held)),
            "{mm} {by:?}"
        );
    }
}

/// A wide edge cut 0.004 mm short of a vertex: a record of 0.005 there that the step wrote does not
/// excuse it, one the body had does.
#[test]
fn a_corner_s_record_counts_only_where_the_body_had_it() {
    let whole = plain();
    let id = whole.edges().next().unwrap().id();
    let wide = (0.015, Basis::Stated);
    let cut = short(&whole, id, [0.0, 0.004], wide, [0.0, 0.005]);
    let of = |l: &[Finding]| {
        (l.iter())
            .filter(|f| matches!(f, Finding::WideEdge { .. }))
            .count()
    };
    for (had, own, carried) in [(0.0, 1, 0), (0.002, 1, 0), (0.005, 0, 1)] {
        let was = short(&whole, id, [0.0; 2], wide, [0.0, had]);
        let found = step(&cut, &was);
        assert_eq!(
            (of(&found.list), of(&found.carried)),
            (own, carried),
            "{had}"
        );
    }
}

/// A flat sheet between a stretch of a quarter ellipse, written as a rational curve, and its chord. The ellipse
/// is 100 by 0.0225 mm, so its radius at the parameter 0 is half the resolution.
fn sliver(over: [f64; 2]) -> Brep {
    let (a, b): (f64, f64) = (100.0, 0.0225);
    let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let weights = Some(vec![1., core::f64::consts::FRAC_1_SQRT_2, 1.]);
    let flat = vec![[a, 0.], [a, b], [0., b]];
    let space = flat.iter().map(|p| [p[0], p[1], 0.0]).collect();
    let space = NurbsCurve::new(knots.clone(), space, weights.clone()).unwrap();
    let flat = NurbsCurve::new(knots, flat, weights).unwrap();
    let over = Extent1d::new(over[0], over[1]).unwrap();
    let (space, flat) = (Curve::Nurbs(Arc::new(space)), Curve2::Nurbs(Arc::new(flat)));
    let (p, q) = (flat.point(over.max()), flat.point(over.min()));
    let v = Vec2::new(q.x - p.x, q.y - p.y);
    let length = hypot(v.x, v.y);
    let v = v * (1.0 / length);
    let chord = Line::new(space.point(over.max()), Vec3::new(v.x, v.y, 0.0)).unwrap();
    let back = Extent1d::new(0.0, length).unwrap();
    let sides = [
        (space, flat, over),
        (
            Curve::Line(chord),
            Curve2::Line(Line2::new(p, v).unwrap()),
            back,
        ),
    ];
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let ends = [0, 1].map(|i: usize| {
        let (c, _, over) = &sides[i];
        d.add_vertex(VertexRecord::new(c.point(over.min())))
            .unwrap()
    });
    let uses = sides
        .into_iter()
        .enumerate()
        .map(|(i, (curve, flat, interval))| {
            let shape = EdgeShape::Curve { curve, interval };
            let e = d
                .add_edge(EdgeGeom::new(shape, [ends[i], ends[1 - i]]))
                .unwrap();
            let geom = UseGeom::Pcurve {
                curve: flat,
                interval,
            };
            EdgeUse::new(e, Sense::Forward, geom)
        });
    let loops = vec![LoopRecord::new(uses.collect())];
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    d.add_face(FaceRecord::new(plane, [shell, shell], loops))
        .unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A curve that turns too tightly outside the stretch the body used had no fault there, though the place lies in
/// the same span: a step that takes the edge on over it makes one. One that trims the edge elsewhere does not.
#[test]
fn a_tight_place_the_body_did_not_use_is_the_step_s() {
    let shapes = |l: &[Finding]| {
        (l.iter())
            .filter(|f| matches!(f, Finding::CurveShape { .. }))
            .count()
    };
    let [clear, all, less] = [[0.2, 0.9], [0.0, 0.9], [0.0, 0.8]].map(sliver);
    assert_eq!(shapes(&step(&clear, &clear).list), 0);
    let found = step(&all, &clear);
    assert_eq!((shapes(&found.list), shapes(&found.carried)), (1, 0));
    let found = step(&less, &all);
    assert_eq!((shapes(&found.list), shapes(&found.carried)), (0, 1));
}
