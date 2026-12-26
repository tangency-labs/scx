// Written for solidcorex. Apache-2.0.
//! A face whose edges are stored off its surface (row PF8153: an imported wall of radius 2 with its rims and its
//! seam at 2.0005, each within its recorded accuracy): how near such a face comes is read from its surface and from
//! its edges, each where it is stored, whichever aim asks, whichever body is first and wherever the budget ends.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_bodyq::{ContactError, contact, faces_contact};
use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_curve::{Circle, Circle2, Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Surface};
use scx_testkit::bodies::made::{block, cylinder};

/// The wall's radius.
const R: f64 = 2.0;
/// How far the edges are stored off it.
const OFF: f64 = 5e-4;
/// The allowance asked about.
const ALLOWED: f64 = 1e-5;
/// Rounding of the closed forms at these coordinates.
const SLACK: f64 = 1e-12;

fn proved(claim: Claim, off: f64) -> Arc<Recorded> {
    let bound = Length::from_mm(off + 1e-14);
    Arc::new(Recorded {
        acc: Accuracy::new(bound).unwrap(),
        basis: Basis::Certified(Cert {
            claim,
            bound,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    })
}

/// A post of radius 2 and height 4 whose wall's rims, seam and vertices are stored at radius `e`, its discs trimmed
/// there; with `net`, its wall is the cylinder's NURBS image. Its wall's id.
fn post(e: f64, net: bool) -> (Brep, FaceId) {
    let doc = Document::default();
    let made = cylinder(
        &Frame::WORLD,
        Length::from_mm(R),
        Length::from_mm(4.0),
        &doc,
    )
    .unwrap();
    let (body, wall) = (made.body, made.faces.wall);
    let off = (e - R).abs();
    let edges: Vec<_> = body.edges().map(scx_brep::Edge::id).collect();
    let vertices: Vec<_> = body.vertices().map(scx_brep::Vertex::id).collect();
    let faces: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let image = body.face(wall).unwrap();
    let image = image.surface().to_nurbs(&image.uv_box().unwrap()).unwrap();
    let mut d = body.edit();
    for id in vertices {
        let v = d.vertex_mut(id).unwrap();
        v.point = Point3::new(v.point.x * e / R, v.point.y * e / R, v.point.z);
    }
    for id in edges {
        let edge = d.edge_mut(id).unwrap();
        if off > 0.0 {
            edge.accuracy = Some(proved(Claim::CurveOnSurfaces, off));
        }
        let EdgeShape::Curve { curve, .. } = &mut edge.shape else {
            panic!("a post has no collapsed edge");
        };
        *curve = match &*curve {
            Curve::Circle(k) => {
                Curve::Circle(Circle::new(*k.frame(), Length::from_mm(e), k.sense()).unwrap())
            }
            Curve::Line(l) => {
                let o = l.origin();
                let o = Point3::new(o.x * e / R, o.y * e / R, o.z);
                Curve::Line(Line::new(o, l.direction()).unwrap())
            }
            _ => panic!("a post's edges are circles and a line"),
        };
    }
    for id in faces {
        let face = d.face_mut(id).unwrap();
        if id == wall && net {
            face.surface = Surface::Nurbs(Arc::new(image.clone()));
        }
        for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if id == wall {
                if off > 0.0 {
                    u.bound = Some(proved(Claim::PcurveOnSurface, off));
                }
            } else if let UseGeom::Pcurve {
                curve: Curve2::Circle(k),
                ..
            } = &mut u.geom
            {
                *k = Circle2::new(*k.frame(), Length::from_mm(e), k.sense()).unwrap();
            }
        }
    }
    let (body, _) = d.finish(&doc).map_err(|u| u.cause).unwrap();
    (body, wall)
}

/// A box over `z0..z0 + 0.2` and `|y| <= 1e-3`, across the seam, with its near side at `x`: outside the wall, or
/// inside it. (Inside, its corners are 2.5e-7 nearer the wall than its middle is.)
fn beside(x: f64, z0: f64, inside: bool) -> Brep {
    let x0 = if inside { x - 0.1 } else { x };
    let at = Frame::new(Point3::new(x0, -1e-3, z0), Vec3::Z, Vec3::X).unwrap();
    let size = [0.1, 2e-3, 0.2].map(Length::from_mm);
    block(&at, size, &Document::default()).unwrap().body
}

fn aims() -> [Aim; 4] {
    let (allowance, width) = (ALLOWED, 1e-9);
    [
        Aim::Width(width),
        Aim::Against(allowance),
        Aim::Decide { allowance, width },
        Aim::Bound { allowance, width },
    ]
}

/// The wall's edges at 2.0005 and at 1.9995, and a box beside the seam on the side the seam stands out to, 0, 5e-6,
/// 1e-3 and 0.5 from it: every aim's bracket holds the gap, wherever the budget ends, and the allowance of 1e-5 is
/// passed exactly where the gap is under it.
///
/// Across a rim that stands inside, the box's corners at `|y| = 1e-3` are nearer than its middle: the gap to a circle
/// of radius `e` about them is `e - hypot(e - gap, 1e-3)`, 2.5e-7 less.
fn holds(net: bool, z0: f64) {
    let mut wrong = Vec::new();
    for (e, inside) in [(R + OFF, false), (R - OFF, true)] {
        let (post, wall) = post(e, net);
        for from_seam in [0.0, 5e-6, 1e-3, 0.5] {
            let x = if inside { e - from_seam } else { e + from_seam };
            let b = beside(x, z0, inside);
            let past_rim = z0 < 4.0 && 4.0 < z0 + 0.2;
            let gap = if inside && past_rim {
                (e - (x * x + 1e-6).sqrt()).max(0.0)
            } else {
                from_seam
            };
            let all: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
            for (first, aim) in [true, false]
                .into_iter()
                .flat_map(|f| aims().map(|a| (f, a)))
            {
                let name = format!("net {net}, edges {e}, gap {gap}, wall first {first}, {aim:?}");
                let ask = |work: u64| {
                    let (mut budget, stop) = (Budget::new(work), Stop::new());
                    let got = if first {
                        faces_contact(&post, &[wall], &b, &all, aim, &mut budget, &stop)
                    } else {
                        faces_contact(&b, &all, &post, &[wall], aim, &mut budget, &stop)
                    };
                    (got, budget.used())
                };
                match ask(100_000) {
                    (Ok(found), used) => {
                        let br = found.gap;
                        println!("{name}: {br:?} in {used}");
                        let settled = match aim {
                            Aim::Width(w) => br.width() <= w,
                            _ if gap <= ALLOWED => br.upper() <= ALLOWED,
                            _ => br.lower() > ALLOWED,
                        };
                        if !settled || br.lower() > gap + SLACK || gap > br.upper() + SLACK {
                            wrong.push(format!("{name}: {br:?}"));
                        }
                    }
                    (Err(e), _) => wrong.push(format!("{name}: {e}")),
                }
                for work in (0..64).chain([100, 200, 400, 800]) {
                    let br = match ask(work).0 {
                        Ok(found) => found.gap,
                        Err(ContactError::Short { reached, .. }) => reached.gap,
                        Err(e) => panic!("{name}: {e}"),
                    };
                    if br.lower() > gap + SLACK {
                        wrong.push(format!("{name}, {work} units: {br:?}"));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// Beside the seam's end and the rim, as the reported box, and beside the seam's middle.
#[test]
fn a_wall_is_as_near_as_its_edges_stand_off_it() {
    holds(false, 3.9);
    holds(false, 1.9);
}

#[test]
fn a_net_wall_is_as_near_as_its_edges_stand_off_it() {
    holds(true, 3.9);
    holds(true, 1.9);
}

/// The surface is nearer than an edge stored behind it: from outside, the wall whose edges are at 1.9995 is as near as
/// its radius says.
#[test]
fn a_wall_nearer_than_its_edges_is_as_near_as_its_surface() {
    let (post, wall) = post(R - OFF, false);
    for gap in [0.0, 5e-6, 1e-3] {
        let b = beside(R + gap, 1.9, false);
        let all: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
        for aim in aims() {
            let mut budget = Budget::new(1_000_000);
            let got = faces_contact(&post, &[wall], &b, &all, aim, &mut budget, &Stop::new());
            let br = got.unwrap().gap;
            println!(
                "surface nearer, gap {gap}, {aim:?}: {br:?} in {}",
                budget.used()
            );
            assert!(
                br.lower() <= gap + SLACK && gap <= br.upper() + SLACK,
                "{gap} {aim:?}: {br:?}"
            );
        }
    }
}

/// The whole post, by [`contact`]: its seam alone stands out at its middle.
#[test]
fn a_post_meets_what_its_seam_touches() {
    let (post, _) = post(R + OFF, false);
    for (gap, meets) in [(0.0, true), (5e-6, true), (1e-3, false)] {
        let b = beside(R + OFF + gap, 1.9, false);
        for (x, y) in [(&post, &b), (&b, &post)] {
            let mut budget = Budget::new(1_000_000);
            let c = contact(x, y, Aim::Against(ALLOWED), &mut budget, &Stop::new()).unwrap();
            println!("contact, gap {gap}: {c:?} in {}", budget.used());
            assert_eq!(c.meets(ALLOWED), Some(meets), "{gap}: {c:?}");
        }
    }
}

/// Two such walls side by side, their axes 10 apart: their surfaces are 6 apart and their rims 5.999. Asked at the
/// surfaces' own gap, where the faces alone can narrow no further, and either side of it and of the rims': every
/// bracket holds the rims' gap, wherever the budget ends, and every question is settled.
#[test]
fn two_walls_are_as_near_as_their_rims() {
    let (a, wall) = post(R + OFF, false);
    let mut d = a.edit();
    let doc = Document::default();
    d.transform(&Affine::translation(Vec3::new(6.0, 8.0, 0.0)), &doc)
        .unwrap();
    let (b, _) = d.finish(&doc).map_err(|u| u.cause).unwrap();
    let other = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let gap = 10.0 - 2.0 * (R + OFF);
    let width = 1e-9;
    let mut wrong = Vec::new();
    for allowance in [gap - 1e-4, gap + 1e-4, 6.0, 6.0 + 1e-4] {
        for aim in [
            Aim::Width(width),
            Aim::Against(allowance),
            Aim::Decide { allowance, width },
        ] {
            for (x, f, y, g) in [(&a, wall, &b, other), (&b, other, &a, wall)] {
                for work in (0..64).chain([500, 5000, 20_000, 100_000]) {
                    let mut budget = Budget::new(work);
                    let got = faces_contact(x, &[f], y, &[g], aim, &mut budget, &Stop::new());
                    let (br, settled) = match got {
                        Ok(found) => (found.gap, true),
                        Err(ContactError::Short { reached, .. }) => (reached.gap, false),
                        Err(e) => panic!("{aim:?}: {e}"),
                    };
                    let held = br.lower() <= gap + SLACK && gap <= br.upper() + SLACK;
                    if !held || (work == 100_000 && !settled) {
                        wrong.push(format!("{aim:?}, {work} units, settled {settled}: {br:?}"));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
