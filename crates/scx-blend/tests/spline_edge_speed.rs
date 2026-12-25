// Written for solidcorex. Apache-2.0.
//! A spline edge's blend does not depend on how fast the edge's parameter runs (row `PF7499`): one
//! block under a spline outline, the same edge on knots from `1e-6` to `1e9` long, rounded and
//! chamfered. A net's end knot read its derivative over a fixed step of the parameter, 23 mm of
//! the edge at the fast end, and stood 0.18 rad off; at the slow end the full check called the
//! round's surface a curve, for its partial along the edge was small.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::Scope;
use scx_curve::{Curve, Curve2};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The block, 20 wide and 10 deep, and its spline edge.
fn block(doc: Document) -> (Brep, EdgeId) {
    let p = Point2::new;
    let top = [
        p(10.0, 0.0),
        p(5.0, 3.0),
        p(0.0, 4.0),
        p(-6.0, 3.0),
        p(-10.0, 0.0),
    ];
    let outline = vec![
        Segment::bezier(&top).unwrap(),
        Segment::line(p(-10.0, 0.0), p(-10.0, -10.0)),
        Segment::line(p(-10.0, -10.0), p(10.0, -10.0)),
        Segment::line(p(10.0, -10.0), p(10.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let on = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(10.0));
    let body = scx_make::extrude(&region, &on, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let spline = |e: &scx_brep::Edge<'_>| {
        matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Nurbs(_),
                ..
            }
        )
    };
    let edge = body.edges().find(spline).unwrap().id();
    (body, edge)
}

/// `body` with the edge `e` on knots over `[0, to]`, its curve and its two trims.
fn on_knots(body: &Brep, e: EdgeId, to: f64, doc: Document) -> Brep {
    let scaled = |k: &KnotVector| {
        let knots = k.knots().iter().map(|x| x * to).collect();
        KnotVector::new(k.degree(), knots).unwrap()
    };
    let interval = Extent1d::new(0.0, to).unwrap();
    let mut draft = body.edit();
    let g = draft.edge_mut(e).unwrap();
    let EdgeShape::Curve {
        curve: Curve::Nurbs(n),
        ..
    } = &g.shape
    else {
        panic!("{:?}", g.shape)
    };
    let n = NurbsCurve::new(scaled(n.knot_vector()), n.points().to_vec(), None).unwrap();
    g.shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(n)),
        interval,
    };
    for f in body.faces() {
        let rec = draft.face_mut(f.id()).unwrap();
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.edge != e {
                continue;
            }
            let UseGeom::Pcurve { curve, .. } = &u.geom else {
                panic!("{:?}", u.geom)
            };
            let n = match curve {
                Curve2::Nurbs(n) => {
                    NurbsCurve::new(scaled(n.knot_vector()), n.points().to_vec(), None)
                }
                c => {
                    let ends = [0.0, 1.0].map(|t| c.point(t)).map(|q| [q.x, q.y]);
                    let knots = KnotVector::new(1, vec![0.0, 0.0, to, to]).unwrap();
                    NurbsCurve::new(knots, ends.to_vec(), None)
                }
            };
            u.geom = UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(n.unwrap())),
                interval,
            };
        }
    }
    draft.finish(&doc).unwrap().0
}

#[test]
fn a_spline_edges_blend_is_sound_whatever_its_parameters_speed() {
    let doc = Document::default();
    let (plain, e) = block(doc);
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let asks = [
        (Size::Radius(mm(1.0)), Section::Circle),
        (Size::Chamfer(Chamfer::Equal(mm(1.0))), Section::Chord),
    ];
    for (size, section) in asks {
        let mut first = None;
        for to in [1.0, 1e-6, 1e-5, 1e-4, 1e6, 1e9] {
            let body = on_knots(&plain, e, to, doc);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = BlendAsk {
                edges: vec![e],
                size: size.clone(),
                section,
            };
            let made = blend_with(&body, &[ask], &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|x| panic!("{section:?} {to:e}: {x:?}"));
            let found = scx_check::check(&made.done.body, &mut cx, Scope::Full).unwrap();
            assert!(
                found.list.is_empty(),
                "{section:?} {to:e}: {:?}",
                found.list
            );
            let v = vol(&made.done.body);
            let want = *first.get_or_insert(v);
            // the band's face is over 20 mm2: 1e-5 is a mean move of it by less than 1e-6
            assert!((v - want).abs() < 1e-5, "{section:?} {to:e}: {v} {want}");
        }
    }
}
