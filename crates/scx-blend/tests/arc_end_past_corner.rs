// Written for solidcorex. Apache-2.0.
//! PF8269. The arc where a round ends on a wall, blended by more than reaches the corner of the
//! round's two faces: the rail on the wall meets each face's line twice, as far either side of
//! the vertex, and ends on the edge, not on its line past it.
#![allow(clippy::unwrap_used)]
use core::f64::consts::PI;
use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use std::sync::Arc;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edge between the two points.
fn edge(b: &Brep, ends: [Point3; 2]) -> EdgeId {
    let near = |p: Point3, q: Point3| (p - q).length() < 1e-6;
    b.edges()
        .find(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            (near(p, ends[0]) && near(q, ends[1])) || (near(p, ends[1]) && near(q, ends[0]))
        })
        .unwrap()
        .id()
}

fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(
        c.is_clean() && c.class == scx_check::Class::Solid,
        "{:?}",
        c.list
    );
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A block with a corner cut out, the wall's far edge chamfered by `far`, and the bottom edge of
/// the wall rounded at 1.
fn rounded(far: f64, cx: &mut Cx<'_>) -> Brep {
    let block = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(12., 12., -2.), Vec3::Z, Vec3::X).unwrap();
    let tool = scx_make::block(&at, [mm(25.); 3], cx).unwrap().body;
    let mut b = boolean(&block, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let point = Point3::new;
    if far > 0. {
        let ends = [point(20., 12., 0.), point(20., 12., 20.)];
        b = put(&b, ends, chamfer(far), Section::Chord, cx).unwrap();
    }
    let ends = [point(12., 12., 0.), point(20. - far, 12., 0.)];
    put(&b, ends, Size::Radius(mm(1.)), Section::Circle, cx).unwrap()
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

fn put(
    b: &Brep,
    ends: [Point3; 2],
    size: Size,
    section: Section,
    cx: &mut Cx<'_>,
) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: vec![edge(b, ends)],
        size,
        section,
    };
    Ok(blend(b, &[ask], cx)?.done.body)
}

/// The arc where the round ends.
const ARC: [Point3; 2] = [Point3::new(12., 11., 0.), Point3::new(12., 12., 1.)];

/// What a chamfer of the arc by `d` adds: a quarter turn of the ring between the radii 1 and
/// 1 + t, t growing from 0 to d, whatever was done to the wall's far edge. Past d = sqrt 2 - 1
/// the ring passes the corner of the wall and the bottom.
fn ring(d: f64) -> f64 {
    0.25 * PI * (d * d + d * d * d / 3.)
}

#[test]
fn a_wide_chamfer_on_the_end_of_a_round_ends_on_the_edges() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for far in [0., 0.05, 0.4, 1.] {
            for d in [0.3, 0.41, 0.42, 0.5, 0.66] {
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (stop, mut scratch) = (Stop::new(), Scratch::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let b = rounded(far, cx);
                let before = volume(&b, cx);
                let out = put(&b, ARC, chamfer(d), Section::Chord, cx).unwrap();
                let (added, truth) = (volume(&out, cx) - before, ring(d));
                assert!(
                    (added - truth).abs() < 1e-6,
                    "{proofs:?} far {far} d {d}: {added} for {truth}"
                );
                assert_eq!(out.faces().len(), b.faces().len() + 1);
            }
        }
    }
}

/// The same where the round's own two faces, on whose edges the rail ends, are nets that stop at
/// the face or run on past it, promotion off. A rail whose trace stops on such an edge ends at the
/// crossing just before (PF6877); these run on past it, and PF8269's rule finds the end.
#[test]
fn a_wide_chamfer_on_the_end_of_a_round_ends_on_the_edges_of_nets() {
    let walls = [(Vec3::Y, 12.), (Vec3::Z, 0.)];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (far, d) in [(0., 0.42), (0.4, 0.42), (0.4, 0.66)] {
            for (nets, past) in [(&walls[..1], 0.), (&walls[1..], 0.3), (&walls[..], 0.3)] {
                let doc = Document::default();
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(true);
                let (stop, mut scratch) = (Stop::new(), Scratch::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let b = on_nets(&rounded(far, cx), nets, past);
                let before = volume(&b, cx);
                let out = put(&b, ARC, chamfer(d), Section::Chord, cx).unwrap();
                let (added, truth) = (volume(&out, cx) - before, ring(d));
                assert!(
                    (added - truth).abs() < 1e-6,
                    "{proofs:?} far {far} d {d} {nets:?} past {past}: {added} for {truth}"
                );
                assert_eq!(out.faces().len(), b.faces().len() + 1);
            }
        }
    }
}

/// The body with its flat faces of each normal and height as nets that run `past` their faces.
fn on_nets(b: &Brep, flats: &[(Vec3, f64)], past: f64) -> Brep {
    let doc = Document::default();
    let mut draft = b.clone().into_draft();
    for &(n, at) in flats {
        let f = b
            .faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let (z, o) = (p.frame().z().as_vec(), p.frame().origin());
                z.dot(n).abs() > 0.999 && ((o - Point3::ORIGIN).dot(n) - at).abs() < 1e-7
            })
            .unwrap();
        let on = f.uv_box().unwrap().expanded(past).unwrap();
        let net = Surface::Nurbs(Arc::new(f.surface().to_nurbs(&on).unwrap()));
        draft.face_mut(f.id()).unwrap().surface = net;
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        draft
            .write_pcurves_fitting(f.id(), &doc, Proofs::Prove, budget, &stop)
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}
