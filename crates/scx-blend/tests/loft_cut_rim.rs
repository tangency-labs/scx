// Written for solidcorex. Apache-2.0.
//! Rounds and chamfers on the floor edges of a shallow loft cut, whose sides are bilinear
//! NURBS patches as a loft writes them (row `PF1600`; the pin's
//! `issue_2906_loft_cut_rim.rs::the_floor_edges_of_the_long_sides_take_their_closed_forms`,
//! #2906). Each long side's floor edge runs on, within the tangency tolerance, into the side
//! edge between two walls, so the blend ends square to its edge at the floor's corner; its cap
//! is split off the short wall along the floor's short edge, which may run away from that
//! corner (the spoke is then that edge reversed, on its own line).
//!
//! **Truth.** A 900 x 480 x 160 slab less the prismatoid from a 556.68 x 99 rectangle on its
//! top face down 4 mm to an 80 x 80 square. A long side meets the floor at
//! `phi = atan(4 / 9.5)` along 80 mm, so a round of radius 8 adds `80 r^2 (tan(phi/2) - phi/2)`
//! and a chamfer of 8 on each face `80 r^2 sin(phi) / 2`. The operand is the prismoidal
//! formula's. Held to the pin's 2e-10 of the body.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The hexahedron between a lower and an upper ring, each counterclockwise from above.
fn prismatoid(lo: [Point3; 4], hi: [Point3; 4]) -> Brep {
    let corners: Vec<Point3> = lo.into_iter().chain(hi).collect();
    let rings = [
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    cx_run(|cx| scx_make::polyhedron(&corners, &rings, cx).unwrap().body)
}

fn rect(x: [f64; 2], y: [f64; 2], z: f64) -> [Point3; 4] {
    [
        Point3::new(x[0], y[0], z),
        Point3::new(x[1], y[0], z),
        Point3::new(x[1], y[1], z),
        Point3::new(x[0], y[1], z),
    ]
}

/// The cut's ring at height `z`: the 80 x 80 floor at 156, the 556.68 x 99 rim at 160.
fn ring(z: f64) -> [Point3; 4] {
    let t = (z - 156.0) / 4.0;
    let (hx, hy) = (40.0 + (278.34 - 40.0) * t, 40.0 + (49.5 - 40.0) * t);
    rect([450.0 - hx, 450.0 + hx], [378.84 - hy, 378.84 + hy], z)
}

/// The face of `body` with every point of `c` at an end of one of its edges.
fn face_through(body: &Brep, c: &[Point3]) -> FaceId {
    let mut found = body.faces().filter(|f| {
        c.iter().all(|q| {
            f.uses().any(|u| {
                let e = body.edge(u.record().edge).unwrap();
                [e.start(), e.end()]
                    .iter()
                    .any(|v| (v.point() - *q).length() < 1e-9)
            })
        })
    });
    let f = found.next().unwrap().id();
    assert!(found.next().is_none());
    f
}

/// The slab less the loft, each side the bilinear patch on its four corners.
fn operand() -> Brep {
    let slab = prismatoid(
        rect([0.0, 900.0], [0.0, 480.0], 0.0),
        rect([0.0, 900.0], [0.0, 480.0], 160.0),
    );
    let tool = prismatoid(ring(156.0), ring(161.0));
    let body = cx_run(|cx| boolean(&slab, &tool, BooleanOp::Subtract, cx).unwrap().body);
    let mut draft = body.clone().into_draft();
    let (lo, hi) = (ring(156.0), ring(160.0));
    let mut walls = Vec::new();
    for k in 0..4 {
        let (a0, a1, b0, b1) = (lo[k], lo[(k + 1) % 4], hi[k], hi[(k + 1) % 4]);
        let f = face_through(&body, &[a0, a1, b1, b0]);
        let a = |q: Point3| [q.x, q.y, q.z];
        let net = Net::new(2, 2, vec![a(a0), a(b0), a(a1), a(b1)]).unwrap();
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let patch = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(patch));
        walls.push(f);
    }
    let doc = Document::default();
    for f in walls {
        draft
            .write_pcurves_fitting(
                f,
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The edge whose middle is `q`.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut found = body.edges().filter(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if (curve.point(interval.mid()) - q).length() < 1e-9)
    });
    found.next().unwrap().id()
}

fn measured(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut s, mut u, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    volume(b, acc, &mut s, &mut u, &stop).unwrap().value
}

/// The slab less the loft's frustum, by the prismoidal formula.
fn slab_less_loft() -> f64 {
    let (top, bottom) = (556.68 * 99.0, 80.0 * 80.0);
    let middle = (556.68 + 80.0) / 2.0 * (99.0 + 80.0) / 2.0;
    900.0 * 480.0 * 160.0 - 4.0 / 6.0 * (top + 4.0 * middle + bottom)
}

/// The operand's volume to 1e-8, so the closed forms are held to 2e-10 of the body (the pin's).
const TOL: f64 = 2e-10;

#[test]
fn the_floor_edges_of_the_long_sides_take_their_closed_forms() {
    let body = operand();
    let v = slab_less_loft();
    assert!((measured(&body) - v).abs() <= TOL * v);
    let phi = fmath::atan(4.0 / 9.5);
    let round = 80.0 * 64.0 * (fmath::tan(phi / 2.0) - phi / 2.0);
    let chamfer = 80.0 * 32.0 * fmath::sin(phi);
    let l = Length::from_mm(8.0);
    for y in [418.84, 338.84] {
        let e = edge_at(&body, Point3::new(450.0, y, 156.0));
        for (size, section, added) in [
            (Size::Radius(l), Section::Circle, round),
            (Size::Chamfer(Chamfer::Equal(l)), Section::Chord, chamfer),
        ] {
            let ask = BlendAsk {
                edges: vec![e],
                size,
                section,
            };
            let out = cx_run(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
            cx_run(|cx| {
                let report = scx_check::check(&out, cx, Scope::Import).unwrap();
                assert_eq!(report.class, Class::Solid, "{y} {section:?}: {report:?}");
                scx_check::contract(&out, cx, Contacts::Refused).unwrap();
            });
            let got = measured(&out);
            assert!(
                (got - (v + added)).abs() <= TOL * v,
                "{y} {section:?}: {got} != {}",
                v + added
            );
        }
    }
}
