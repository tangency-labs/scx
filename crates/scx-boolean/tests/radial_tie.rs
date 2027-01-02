// Written for solidcorex. Apache-2.0.
//! A block meeting a cylinder tangent to it (#18639): the block's face lies `d` off the
//! cylinder's wall. Within the resolution (an overlap up to it, inside the coincidence, an
//! exact touch, a gap under it) the line is the sole link between the two free solids, so the
//! union keeps the line edge of four fins (D5, PF3404 by PF3356's rule; one solid, the
//! crevice closed, from PF2957 to PF3407), and at a gap of exactly the resolution too (clause
//! (e)). Two of the fins (the block's face and the cylinder's) leave it in one direction, and
//! the check reads that tie past the tangent faces' contact band, as the pin's
//! `tangent_sections` does, and finds the order kept: no finding and no undecided order (bodyq
//! port slice 14; the tie was left `Why::Tangent` before).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Finding, Scope, Undecided, check};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// The unit cylinder at the origin and the unit block whose face `x = 1 - d` lies `d` into it.
fn pair(d: f64, doc: Document) -> (Brep, Brep) {
    let mm = Length::from_mm;
    let at = Frame::new(
        Point3::new(1.0 - d, -0.5, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let drum = cylinder(&Frame::WORLD, mm(1.0), mm(1.0), &doc)
        .unwrap()
        .body;
    let brick = block(&at, [1.0, 1.0, 1.0].map(mm), &doc).unwrap().body;
    (drum, brick)
}

#[test]
fn a_block_tangent_to_a_cylinder_within_the_resolution_keeps_its_order_round_their_line_edge() {
    let doc = Document::default();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    // Exactly tangent, inside by the issue's 5e-6 and by 1e-8, and outside by 5e-6.
    for d in [0.0, 5e-6, 1e-8, -5e-6] {
        let (drum, brick) = pair(d, doc);
        let u = boolean(&drum, &brick, BooleanOp::Union, &mut cx)
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"))
            .body;
        assert_eq!(u.regions().filter(|r| r.is_solid()).count(), 2, "d {d}");
        assert_line_kept(&u, &mut cx, &format!("d {d}"));
        scx_check::contract(&u, &mut cx, Contacts::Radial)
            .unwrap_or_else(|e| panic!("d {d}: contract {e:?}"));
        // The summed volume, within the lens of depth `d` the two share over the height 1.
        let o = d.max(0.0);
        let lens = scx_num::fmath::acos(1.0 - o) - (1.0 - o) * (2.0 * o - o * o).sqrt();
        // Inside, the neck that lens is collapses into the line, recorded no smaller than it
        // (PF6251); tangent or outside there is none.
        if d > 0.0 {
            let [r] = u.removed() else {
                panic!("d {d}: {:?}", u.removed());
            };
            assert_eq!(r.how, scx_brep::op::Removal::Collapsed, "d {d}");
            assert!(r.bound >= lens, "d {d}: bound {} < lens {lens}", r.bound);
        } else {
            assert!(u.removed().is_empty(), "d {d}: {:?}", u.removed());
        }
        let sum = core::f64::consts::PI + 1.0;
        let got = scx_mass::volume(
            &u,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (got - sum).abs() <= lens + 1e-11 * sum,
            "d {d}: volume {got} against {sum}, lens {lens}"
        );
    }
}

/// One edge of four fins in `u`, whose radial order the check finds kept: no finding and no
/// undecided order.
fn assert_line_kept(u: &Brep, cx: &mut Cx<'_>, what: &str) {
    let fins: Vec<usize> = u
        .edges()
        .map(|e| e.fins().len())
        .filter(|&n| n > 2)
        .collect();
    assert_eq!(fins, [4], "{what}: one four-fin edge");
    let f = check(u, cx, Scope::Import).unwrap();
    assert!(
        !f.list
            .iter()
            .any(|x| matches!(x, Finding::RadialOrder { .. })),
        "{what}: {:?}",
        f.list
    );
    assert!(
        !f.undecided
            .iter()
            .any(|x| matches!(x, Undecided::RadialOrder { .. })),
        "{what}: {:?}",
        f.undecided
    );
}

#[test]
fn a_block_the_resolution_off_a_cylinder_keeps_its_order_round_their_line_edge() {
    let doc = Document::default();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (drum, brick) = pair(-1e-5, doc);
    let u = boolean(&drum, &brick, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    assert_line_kept(&u, &mut cx, "d -1e-5");
}

/// A cone of radii `r0` and `r0 + k h` over the height `h`, and a rod of radius `rr` inside it
/// along the ruling at `y = 0`: from `from` of the cone's height for `len` of the ruling's
/// length, its axis turned about the ruling by `turn`.
fn cone_and_rod(
    [r0, k, h, rr]: [f64; 4],
    [from, len]: [f64; 2],
    turn: f64,
    doc: Document,
) -> (Brep, Brep) {
    let mm = Length::from_mm;
    let radii = [mm(r0), mm(r0 + k * h)];
    let cone = scx_testkit::bodies::made::cone(&Frame::WORLD, radii, mm(h), &doc)
        .unwrap()
        .body;
    let slant = (1.0 + k * k).sqrt();
    let along = Vec3::new(k / slant, 0.0, 1.0 / slant);
    let (sin, cos) = (scx_num::fmath::sin(turn), scx_num::fmath::cos(turn));
    let out = Vec3::new(cos / slant, sin, -k * cos / slant);
    let on = Point3::new(r0 + k * from * h, 0.0, from * h);
    let rod = Frame::new(on - out * rr, along, out).unwrap();
    let rod = cylinder(&rod, mm(rr), mm(len * h * slant), &doc)
        .unwrap()
        .body;
    (cone, rod)
}

/// PF7645: a rod inside a cone, tangent to it along a ruling, leaves an edge of four fins on the
/// ruling when one is taken off the other. Its faces leave the ruling in pairs of one direction
/// and bend to one side, so only their curvatures order them; the check left each such edge
/// undecided. Every order is right: the curvature of the cone across the ruling is under the rod's
/// all along each (over it in the first two, where the rod is the wider and the cone is taken off
/// it), and a turn of the rod's axis within the resolution changes nothing.
#[test]
fn a_rod_inside_a_cone_keeps_its_order_round_their_ruling() {
    let doc = Document::default();
    for (shape, at, rod_less_cone, turns) in [
        ([0.5, -0.05, 9.0, 0.5], [0.05, 0.1], true, 3e-5),
        ([0.5, -0.05, 9.0, 0.5], [0.4, 0.2], true, 1e-4),
        ([1.0, 0.3, 5.0, 1.0], [0.05, 0.1], false, 3e-5),
        ([1.0, 0.3, 5.0, 1.0], [-0.1, 1.2], false, 3e-5),
        ([4.0, -0.5, 6.0, 1.0], [0.05, 0.1], false, 4.714e-6),
        ([4.0, -0.5, 6.0, 1.0], [-0.1, 1.2], false, 4.714e-6),
        ([4.0, -0.1, 6.0, 3.0], [0.4, 0.2], false, 4.714e-6),
        ([4.0, -0.1, 6.0, 3.0], [-0.1, 1.2], false, 4.714e-6),
    ] {
        for turn in [0.0, 1e-6, turns, -turns] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{shape:?} {at:?} turned {turn} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let (cone, rod) = cone_and_rod(shape, at, turn, doc);
                let (a, b) = if rod_less_cone {
                    (&rod, &cone)
                } else {
                    (&cone, &rod)
                };
                let left = boolean(a, b, BooleanOp::Subtract, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                assert!(left.edges().any(|e| e.fins().len() == 4), "{what}");
                let f = check(&left, &mut cx, Scope::Full).unwrap();
                assert!(f.list.is_empty(), "{what}: {:?}", f.list);
                assert!(f.undecided.is_empty(), "{what}: {:?}", f.undecided);
            }
        }
    }
}

/// Strips on which a rod of 3.7 comes past the cone of [`tightened`] by less than the contact
/// tolerance. Much narrower ones cannot be cut: they stay under 1e-5 from the wider cone.
const NARROW: f64 = 0.06;

/// How much wider than its last shape the cone of [`tightened`] is cut.
const SPARE: f64 = 0.5;

/// A cone of radius 4 at the bottom, leaning in by a tenth, less a rod of radius `rr` along its
/// ruling from `z = 2.4` to `3.6`, the faces round the ruling in the order a wide cone has them:
/// the rod is taken off a cone [`SPARE`] wider, and that cone's wall and rims then shrunk about
/// the ruling, which stays. The last cone bends across the ruling as circles of 3.779 at the
/// lower end, 3.658 at the upper one. With `strip` the rod is cut to a slab that far to either side
/// of the ruling before, so its two faces beside the ruling are strips of that width.
fn tightened(rr: f64, strip: Option<f64>, doc: Document) -> Result<Brep, scx_brep::FinishCause> {
    use scx_brep::{EdgeShape, UseGeom};
    use scx_curve::{Circle, Circle2, Curve, Curve2};
    use scx_num::frame::Frame2;
    use scx_num::vector2d::Vec2;
    use scx_surface::{Cone, Surface};
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (cone, mut rod) = cone_and_rod([4.0 + SPARE, -0.1, 6.0, rr], [0.4, 0.2], 0.0, doc);
    if let Some(strip) = strip {
        let corner = Point3::new(2.0, -strip, 0.0);
        let at = Frame::new(corner, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let slab = block(&at, [4.0, 2.0 * strip, 6.0].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        rod = boolean(&rod, &slab, BooleanOp::Intersect, &mut cx)
            .unwrap()
            .body;
    }
    let body = boolean(&cone, &rod, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let moved = Vec3::new(SPARE, 0.0, 0.0);
    let less = |r: Length| Length::from_mm(r.mm() - SPARE);
    let shrunk =
        |f: &Frame| Frame::new(f.origin() + moved, f.z().as_vec(), f.x().as_vec()).unwrap();
    let rims: Vec<_> = body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } if c.frame().origin().x.abs() < 1e-9 => Some((e.id(), *c)),
            _ => None,
        })
        .collect();
    assert_eq!(rims.len(), 2);
    let faces: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let mut d = body.into_draft();
    for &(id, c) in &rims {
        let new = Circle::new(shrunk(c.frame()), less(c.radius()), c.sense()).unwrap();
        if let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(id).unwrap().shape {
            *curve = Curve::Circle(new);
        }
    }
    for id in faces {
        let face = d.face_mut(id).unwrap();
        match face.surface.clone() {
            Surface::Cone(c) => {
                let frame = shrunk(c.frame());
                let new = Cone::new(frame, less(c.radius()), c.half_angle(), c.sense()).unwrap();
                face.surface = new.into();
            }
            Surface::Plane(p) => {
                let (x, y) = (p.frame().x().as_vec(), p.frame().y().as_vec());
                let by = Vec2::new(moved.dot(x), moved.dot(y));
                let uses = face.loops.iter_mut().flat_map(|l| l.uses.iter_mut());
                for u in uses.filter(|u| rims.iter().any(|(e, _)| *e == u.edge)) {
                    let UseGeom::Pcurve { curve, .. } = &mut u.geom else {
                        panic!("a rim's pcurve");
                    };
                    let Curve2::Circle(c) = &*curve else {
                        panic!("a rim is a circle on its cap");
                    };
                    let f = c.frame();
                    let frame = Frame2::new(f.origin() + by, f.x().as_vec()).unwrap();
                    let new = Circle2::new(frame, less(c.radius()), c.sense()).unwrap();
                    *curve = Curve2::Circle(new);
                }
            }
            _ => {}
        }
    }
    d.finish(&doc).map(|(b, _)| b).map_err(|u| u.cause)
}

/// `body`, the far trims of the rod's two strips moved toward the ruling by `shape` (a share of
/// the edge, how far there), each within its use's own bound; the edges stay, with no record.
fn bowed(body: &Brep, shape: &[(f64, f64)], doc: Document) -> Brep {
    use scx_brep::{EdgeShape, UseGeom};
    use scx_curve::{Curve, Curve2};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    let ruling = body.edges().find(|e| e.fins().len() == 4).unwrap().id();
    let line = |e| {
        matches!(
            body.edge(e).unwrap().shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    };
    let most = shape.iter().fold(0.0_f64, |m, &(_, by)| m.max(by));
    let mut moved = 0;
    let mut d = body.edit();
    for face in body.faces().map(scx_brep::Face::id) {
        let face = d.face_mut(face).unwrap();
        if !matches!(face.surface, scx_surface::Surface::Cylinder(_)) {
            continue;
        }
        let uses = || face.loops.iter().flat_map(|l| &l.uses);
        let Some(foot) = uses().find_map(|u| match &u.geom {
            UseGeom::Pcurve { curve, interval } if u.edge == ruling => {
                Some(curve.point(interval.min()).x)
            }
            _ => None,
        }) else {
            continue;
        };
        for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.edge == ruling || !line(u.edge) {
                continue;
            }
            let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                panic!("a line's pcurve");
            };
            let (a, b) = (interval.min(), interval.max());
            let toward = (foot - curve.point(a).x).signum();
            let (mut knots, mut points) = (vec![a, a], vec![curve.point(a)]);
            for &(share, by) in shape {
                let t = a + share * (b - a);
                knots.push(t);
                let mut q = curve.point(t);
                q.x += toward * by;
                points.push(q);
            }
            knots.extend([b, b]);
            points.push(curve.point(b));
            let points = points.iter().map(|q| [q.x, q.y]).collect();
            let knots = KnotVector::new(1, knots).unwrap();
            *curve = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
            u.bound = Some(Arc::new(scx_num::cert::Recorded {
                acc: scx_num::units::Accuracy::new(Length::from_mm(most * 1.001)).unwrap(),
                basis: scx_num::cert::Basis::Measured,
            }));
            moved += 1;
        }
    }
    assert_eq!(moved, 2);
    d.finish(&doc).unwrap().0
}

/// PF7645: a face ends at its trim, which may lie off its edge by the use's own bound. On strips of
/// 0.12 the rod of 3.7 is seen past the cone by more than the contact tolerance only
/// near their far side, so it is found; with that side's trim bowed 0.06 into the strip it is not
/// proved, nor is it on strips of 0.5 whose trims leave 0.06 of them wherever the check looks.
#[test]
fn a_rod_past_its_cone_only_beyond_its_faces_trims_is_not_proved_out_of_order() {
    let doc = Document::default();
    let peak: &[(f64, f64)] = &[(0.5, 0.06)];
    let plateau: &[(f64, f64)] = &[(0.1, 0.44), (0.9, 0.44)];
    for (strip, shape, found) in [
        (0.12, None, true),
        (0.12, Some(peak), false),
        (0.5, None, true),
        (0.5, Some(plateau), false),
    ] {
        let mut body = tightened(3.7, Some(strip), doc).unwrap();
        if let Some(shape) = shape {
            body = bowed(&body, shape, doc);
        }
        let edge = body.edges().find(|e| e.fins().len() == 4).unwrap().id();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let f = check(&body, &mut cx, Scope::Full).unwrap();
            let listed = (f.list.iter())
                .any(|x| matches!(x, Finding::RadialOrder { edge: e, .. } if *e == edge));
            let open = (f.undecided.iter())
                .any(|x| matches!(x, Undecided::RadialOrder { edge: e, .. } if *e == edge));
            assert_eq!(
                (listed, open),
                (found, !found),
                "{strip} {shape:?} {proofs:?}: {f:?}"
            );
        }
    }
}

/// PF7645: the order that is wrong is found. A rod of 3.6 is right all along the ruling.
/// One of 3.7 is right at the ruling's middle, where the finish reads the order, and outside the
/// cone past the place where the two bend alike, 0.65 of the way up: the check finds it there,
/// where both faces are seen past the contact tolerance apart. One of 3.9 is outside the cone all
/// along: the finish refuses the body. With the rod's faces cut to strips beside the ruling the
/// same holds while they are wide enough to part on; strips of [`NARROW`] are nowhere more than
/// 5.6e-6 past the cone, so their order is not proved wrong, nor right.
#[test]
fn a_rod_too_wide_for_its_cone_is_found_out_of_order_round_their_ruling() {
    let doc = Document::default();
    for strip in [None, Some(0.5), Some(NARROW)] {
        let right = tightened(3.6, strip, doc).unwrap();
        let body = tightened(3.7, strip, doc).unwrap();
        let edge = body.edges().find(|e| e.fins().len() == 4).unwrap();
        let scx_brep::EdgeShape::Curve { curve, .. } = edge.shape() else {
            panic!("a curve edge");
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{strip:?} {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let f = check(&right, &mut cx, Scope::Full).unwrap();
            assert!(f.list.is_empty() && f.undecided.is_empty(), "{what}: {f:?}");
            let f = check(&body, &mut cx, Scope::Full).unwrap();
            let at = f.list.iter().find_map(|x| match x {
                Finding::RadialOrder { edge: e, at, .. } if *e == edge.id() => Some(at.mid()),
                _ => None,
            });
            if strip == Some(NARROW) {
                let open = |u: &Undecided| matches!(u, Undecided::RadialOrder { edge: e, .. } if *e == edge.id());
                assert!(
                    at.is_none() && f.undecided.iter().any(open),
                    "{what}: {f:?}"
                );
                continue;
            }
            let z = curve.point(at.unwrap_or_else(|| panic!("{what}: {f:?}"))).z;
            assert!(z > 3.18 && z < 3.6, "{what}: found at {z}");
        }
    }
    let refused = tightened(3.9, None, doc);
    assert!(
        matches!(
            refused,
            Err(scx_brep::FinishCause::Geometry(
                scx_brep::GeometryCause::RadialOrder { .. }
            ))
        ),
        "{refused:?}"
    );
}

/// The faces at the line leave it in one direction, so their order is read only as far out as the other edges of
/// those faces leave free (#2468). A pocket in the block's face close beside the line leaves the edge, its uses and
/// its surfaces as they were, and a check of that edit asks its order again, as it does where the pocket is taken
/// away. A wider record on an edge of the block's far face does not. The earlier result is one that does not prove,
/// so each edge not asked stays owed.
#[test]
fn a_pocket_beside_a_tied_edge_asks_its_order_again() {
    let doc = Document::default();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (drum, brick) = pair(0.0, doc);
    let plain = boolean(&drum, &brick, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let edge = (plain.edges().find(|e| e.fins().len() == 4)).unwrap().id();
    // in the face x = 1, a ten thousandth off the line
    let (z, along) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let at = Frame::new(Point3::new(1.0, 0.0201, 0.5), z, along).unwrap();
    let mm = Length::from_mm;
    let tool = cylinder(&at, mm(0.02), mm(0.3), &doc).unwrap().body;
    let beside = boolean(&plain, &tool, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    // the edge x = 2, y = 0.5, on no face of the line's edge
    let away = (plain.edges())
        .find(|e| {
            let on = |p: Point3| (p.x - 2.0).abs() < 1e-9 && (p.y - 0.5).abs() < 1e-9;
            on(e.start().point()) && on(e.end().point())
        })
        .unwrap()
        .id();
    let mut d = plain.edit();
    d.edge_mut(away).unwrap().accuracy = Some(std::sync::Arc::new(scx_num::cert::Recorded {
        acc: scx_num::units::Accuracy::new(mm(2e-5)).unwrap(),
        basis: scx_num::cert::Basis::Measured,
    }));
    let far = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    for (now, was, asked) in [
        (&beside, &plain, true),
        (&plain, &beside, true),
        (&far, &plain, false),
        (&plain, &far, false),
    ] {
        let changed = now.edges_since(was, &now.changed_since(was).unwrap());
        assert!(!changed.contains(&edge), "the edge is as it was");
        let sampling = Settings::new().with_proofs(Proofs::Sample);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &sampling, &mut scratch, &stop, &NoTrace);
        let earlier = check(was, &mut cx, Scope::Feature).unwrap();
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let edited =
            scx_check::check_edit(now, was, Some(&earlier), &mut cx, Scope::Feature).unwrap();
        let since =
            scx_check::check_since(now, was, Some(&earlier), &[], &mut cx, Scope::Feature).unwrap();
        let order = (
            scx_brep::Entity::Edge(edge),
            scx_num::cert::Owed::RadialOrderAtPoint,
        );
        for f in [&edited, &since] {
            assert_eq!(f.unchecked.contains(&order), !asked, "{:?}", f.unchecked);
            assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
        }
    }
}
