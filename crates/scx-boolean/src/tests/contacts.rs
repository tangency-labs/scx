// Written for solidcorex. Apache-2.0.
//! Where a result meets itself, or one lump nests in another's cavity (BO7, 72 §14.36).
//! D5: a vertex or edge contact is built (a vertex of two regions, an edge of four fins in
//! radial order); BO25 builds a touch inside a face too, as a vertex of a point loop (a
//! collapsed edge used at one uv point) in each face that holds it. Every built result passes `scx_check::contract`, an empty one excepted,
//! and one with an edge of four fins passes it only with `Contacts::Radial` (see [`result`]);
//! every volume is the closed form's.
//!
//! Ported (judged by outcome, against closed forms): solidcore's `boolean_api` cases
//! `tangent-sphere-box`, `seam-sphere-box`, `seam-box-sphere`, `off-seam-sphere-box`,
//! `seam-sphere-sphere` and `seam-box-minus-sphere`, and `point_contact_unions_check_clean`
//! over all eleven of its point contacts. The pin builds each with a point loop, and so
//! does this crate (BO25); the operations that keep only one side of the touch are built
//! as well. The three spheres touching a cylinder or a torus off its axis answer by BO22's
//! closed form (75 §13.13).

use std::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId, RegionId};
use scx_check::{Breach, Contacts, ContractError};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_tess::{TessSpec, tessellate};
use scx_testkit::bodies::made::torus;

use super::face_face::{X, Z, ball, cyl};
use super::whole::{INTERSECT, SUBTRACT, UNION, checked, near, op, volume};
use super::{cuboid, pt, run};
use crate::contact::{On, Span};
use crate::faceface::{CornerOn, FaceFace, corner_on, edge_touches};
use crate::geom::{Operands, Side};
use crate::imprint::{Dangling, imprint};
use crate::{BooleanError, BooleanOp, BooleanUnsupported};

fn sphere_v(r: f64) -> f64 {
    4.0 / 3.0 * PI * r * r * r
}

pub(super) fn ring(major: f64, minor: f64, doc: Document) -> Brep {
    let frame = Frame::new(
        pt([0.0; 3]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    torus(&frame, Length::from_mm(major), Length::from_mm(minor), &doc)
        .unwrap()
        .body
}

/// The pin's operation on a touch inside a face, built (BO25): a point loop holds the
/// touch on each face, the default contract proves the body, and its volume and form are
/// the closed form's.
fn touched(c: &Point, doc: Document) {
    let (want, shape) = &c.touch;
    let body = result(&c.a, &c.b, c.pin, doc);
    let v = volume(&body);
    assert!(
        (v - want).abs() <= 1e-7 * want,
        "{} {:?}: {v} against {want}",
        c.name,
        c.pin
    );
    assert_eq!(&form(&body), shape, "{}", c.name);
    // A cavity wall's other side is a void of its own.
    let voids = body
        .regions()
        .filter(|r| !r.is_solid() && !r.is_outside())
        .count();
    assert_eq!(voids, shape.1.iter().sum::<usize>() - shape.0, "{}", c.name);
    assert!(body.edges().all(|e| e.fins().len() <= 2), "{}", c.name);
    // Each touch is a vertex of a point loop (a collapsed edge) in a face of each side, but
    // where it was opened (PF2787: the wall at the touch under the resolution, recorded).
    if !body.removed().is_empty() {
        return;
    }
    let points = body
        .edges()
        .filter(|e| e.start().id() == e.end().id() && e.fins().len() == 1)
        .count();
    assert!(points >= 1, "{}: no point loop", c.name);
}

/// The Boolean's result, checked. A body with no face is the empty result (the contract
/// refuses it by its first test, so it is not run). A body with an edge of more than two
/// fins is a pinch D5 builds: the default contract must refuse it at exactly that edge
/// (its third test), and the contract that allows radial edges (CK3) must prove it, which
/// includes the shells' orientation. Any other body passes the default contract.
pub(super) fn result(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Brep {
    let body = op(a, b, which, doc)
        .unwrap_or_else(|e| panic!("{which:?}: {e:?}"))
        .body;
    if body.faces().len() == 0 {
        assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 0);
        return body;
    }
    let Some(pinch) = body.edges().find(|e| e.fins().len() > 2) else {
        return checked(a, b, which, doc).body;
    };
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_check::contract(&body, &mut cx, Contacts::Refused) {
        Err(ContractError::Broken(Breach::NonManifoldEdge { edge, fins })) => {
            assert_eq!((edge, fins), (pinch.id(), pinch.fins().len()), "{which:?}");
        }
        other => panic!("{which:?}: contract {other:?}"),
    }
    scx_check::contract(&body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("{which:?}: contract with radial edges {e:?}"));
    body
}

/// Solid regions, and shells per region (solid ones first, then the outside).
fn form(body: &Brep) -> (usize, Vec<usize>, usize) {
    let solid: Vec<usize> = body
        .regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .collect();
    let outside = body
        .regions()
        .find(|r| r.is_outside())
        .map_or(0, |r| r.shells().count());
    (solid.len(), solid, outside)
}

/// One of the pin's point contacts: operands, the pin's operation, and what each
/// operation that keeps one side of the touch builds (its volume; zero is empty).
struct Point {
    name: &'static str,
    a: Brep,
    b: Brep,
    pin: BooleanOp,
    built: Vec<(BooleanOp, bool, f64)>,
    /// What the pin's operation builds: its volume, and its form (see [`form`]).
    touch: (f64, (usize, Vec<usize>, usize)),
}

fn point_contacts(doc: Document) -> Vec<Point> {
    let box_v = 1312.5;
    let tor = 2.0 * PI * PI * 5.0 * 1.5 * 1.5;
    let (sin, cos) = (fmath::sin(PI / 6.0), fmath::cos(PI / 6.0));
    let a45 = PI / 4.0;
    let box_a = || cuboid([10.0, 0.0, 0.0], [15.0, 17.5, 15.0], doc);
    // (op, operands swapped, volume): b - a is `SUBTRACT` with the operands swapped.
    // Two lumps touching at a point: two solid regions, one shell each, and one outside
    // shell round each (no edge joins them).
    let two = |va: f64, vb: f64| (va + vb, (2, vec![1, 1], 2));
    let apart = |va: f64, vb: f64| {
        vec![
            (SUBTRACT, false, va),
            (SUBTRACT, true, vb),
            (INTERSECT, false, 0.0),
        ]
    };
    vec![
        Point {
            name: "tangent-sphere-box",
            a: cuboid([0.0; 3], [10.0; 3], doc),
            b: ball([5.0, 5.0, 13.0], 3.0, doc),
            pin: UNION,
            built: apart(1000.0, sphere_v(3.0)),
            touch: two(1000.0, sphere_v(3.0)),
        },
        Point {
            name: "seam-sphere-box",
            a: ball([2.5, 15.0, 12.5], 7.5, doc),
            b: box_a(),
            pin: UNION,
            built: apart(sphere_v(7.5), box_v),
            touch: two(sphere_v(7.5), box_v),
        },
        Point {
            name: "seam-box-sphere",
            a: box_a(),
            b: ball([2.5, 15.0, 12.5], 7.5, doc),
            pin: UNION,
            built: apart(box_v, sphere_v(7.5)),
            touch: two(box_v, sphere_v(7.5)),
        },
        Point {
            name: "off-seam-sphere-box",
            a: ball([12.5, -7.5, 7.5], 7.5, doc),
            b: box_a(),
            pin: UNION,
            built: apart(sphere_v(7.5), box_v),
            touch: two(sphere_v(7.5), box_v),
        },
        Point {
            name: "seam-sphere-sphere",
            a: ball([0.0; 3], 3.0, doc),
            b: ball([5.0 * cos, 0.0, 5.0 * sin], 2.0, doc),
            pin: UNION,
            built: apart(sphere_v(3.0), sphere_v(2.0)),
            touch: two(sphere_v(3.0), sphere_v(2.0)),
        },
        Point {
            name: "seam-cylinder-sphere",
            a: cyl([0.0; 3], Z, X, 2.0, 10.0, doc),
            b: ball([5.0, 0.0, 5.0], 3.0, doc),
            pin: UNION,
            built: apart(40.0 * PI, sphere_v(3.0)),
            touch: two(40.0 * PI, sphere_v(3.0)),
        },
        Point {
            name: "off-seam-cylinder-sphere",
            a: cyl([0.0; 3], Z, X, 2.0, 10.0, doc),
            b: ball([0.0, 5.0, 5.0], 3.0, doc),
            pin: UNION,
            built: apart(40.0 * PI, sphere_v(3.0)),
            touch: two(40.0 * PI, sphere_v(3.0)),
        },
        Point {
            name: "seam-torus-sphere",
            a: ring(5.0, 1.5, doc),
            b: ball(
                [5.0 + 3.5 * fmath::cos(a45), 0.0, 3.5 * fmath::sin(a45)],
                2.0,
                doc,
            ),
            pin: UNION,
            built: apart(tor, sphere_v(2.0)),
            touch: two(tor, sphere_v(2.0)),
        },
        Point {
            name: "seam-torus-box",
            a: ring(5.0, 1.5, doc),
            b: cuboid([-3.0, 6.5, -3.0], [3.0, 10.5, 3.0], doc),
            pin: UNION,
            built: apart(tor, 144.0),
            touch: two(tor, 144.0),
        },
        Point {
            name: "seam-vertex-torus-box",
            a: ring(5.0, 1.5, doc),
            b: cuboid([6.5, -3.0, -3.0], [10.5, 3.0, 3.0], doc),
            pin: UNION,
            built: apart(tor, 144.0),
            touch: two(tor, 144.0),
        },
        Point {
            // The box less its inscribed sphere, which touches every face at its centre.
            name: "seam-box-minus-sphere",
            a: cuboid([0.0; 3], [10.0; 3], doc),
            b: ball([5.0; 3], 5.0, doc),
            pin: SUBTRACT,
            built: vec![
                (UNION, false, 1000.0),
                (INTERSECT, false, sphere_v(5.0)),
                (SUBTRACT, true, 0.0),
            ],
            // The box's wall is thinner than the resolution at each of the six touches: since
            // PF2787 each is opened, a mouth where the face and the ball part by the zone, and
            // the ball's inside is open to the outside, one region of one shell (it was a void
            // of its own meeting the outside at six point loops before).
            touch: (1000.0 - sphere_v(5.0), (1, vec![1], 1)),
        },
    ]
}

#[test]
fn point_contacts_are_built() {
    // `point_contact_unions_check_clean`: the pin builds each with a point loop, and so
    // does BO25: the operation that keeps both sides of the touch builds a vertex of a
    // point loop in each face (D5 had it `NonManifold`). Each operation, both sides or
    // one, passes the contract and has the closed-form volume.
    let doc = Document::default();
    for c in point_contacts(doc) {
        touched(&c, doc);
        for (which, swapped, want) in c.built {
            let (a, b) = if swapped { (&c.b, &c.a) } else { (&c.a, &c.b) };
            let body = result(a, b, which, doc);
            if want == 0.0 {
                assert_eq!(body.faces().count(), 0, "{} {which:?}: empty", c.name);
            } else {
                let v = volume(&body);
                assert!(
                    (v - want).abs() <= 1e-7 * want,
                    "{} {which:?} swapped {swapped}: {v} against {want}",
                    c.name
                );
            }
        }
    }
}

#[test]
fn point_contacts_held_by_a_vertex_are_not_shells_touching() {
    // PF1120: each touch is built on a vertex of a point loop in both faces, so the full
    // check's shells-touching test passes over it (a contact within its reach and the
    // allowance of a vertex the faces share is the vertex's).
    use scx_check::{Finding, Scope, Undecided};
    let doc = Document::default();
    for c in point_contacts(doc) {
        let body = result(&c.a, &c.b, c.pin, doc);
        let mut scratch = Scratch::new();
        let (stop, settings) = (Stop::new(), Settings::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let f = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
        assert!(
            !f.list
                .iter()
                .any(|x| matches!(x, Finding::ShellsTouch { .. }))
                && !f
                    .undecided
                    .iter()
                    .any(|x| matches!(x, Undecided::ShellsTouch { .. })),
            "{}: {:?} {:?}",
            c.name,
            f.list,
            f.undecided
        );
    }
}

/// The unit cube and the cube sharing its edge x = y = 1.
fn edge_pair(doc: Document) -> (Brep, Brep) {
    (
        cuboid([0.0; 3], [1.0; 3], doc),
        cuboid([1.0, 1.0, 0.0], [2.0, 2.0, 1.0], doc),
    )
}

#[test]
fn blocks_sharing_an_edge_unite_into_two_regions_with_one_outer_shell() {
    // D5: built. The edge x = y = 1 has four fins; the two solids are two regions, one
    // shell each, and the outside has one shell: the two void sectors at the edge are one
    // piece of space.
    let doc = Document::default();
    let (a, b) = edge_pair(doc);
    let body = result(&a, &b, UNION, doc);
    near(volume(&body), 2.0, 1e-9);
    assert_eq!(form(&body), (2, vec![1, 1], 1));
    let pinched: Vec<_> = body.edges().filter(|e| e.fins().len() > 2).collect();
    assert_eq!(pinched.len(), 1);
    assert_eq!(pinched[0].fins().len(), 4);
    // Both orders, and the swapped operands, build the same form.
    let body = result(&b, &a, UNION, doc);
    assert_eq!(form(&body), (2, vec![1, 1], 1));
}

#[test]
fn blocks_sharing_a_corner_unite_into_two_regions_and_two_outer_shells() {
    // D5: built. The vertex (1, 1, 1) is shared by two regions; no edge has more than two
    // fins, so the outside keeps one shell per lump: two shells meeting at the vertex.
    let doc = Document::default();
    let a = cuboid([0.0; 3], [1.0; 3], doc);
    let b = cuboid([1.0; 3], [2.0; 3], doc);
    let body = result(&a, &b, UNION, doc);
    near(volume(&body), 2.0, 1e-9);
    assert_eq!(form(&body), (2, vec![1, 1], 2));
    assert!(body.edges().all(|e| e.fins().len() == 2));
}

#[test]
fn a_body_touching_itself_along_an_edge_is_one_region_and_one_shell() {
    // Two pillars on the diagonal, bridged at the top: once the second pillar is added,
    // the body touches itself along the line x = y = 1, z in [0, 2].
    let doc = Document::default();
    let a = cuboid([0.0; 3], [1.0, 1.0, 3.0], doc);
    let bridge = cuboid([0.0, 0.0, 2.0], [2.0, 2.0, 3.0], doc);
    let b = cuboid([1.0, 1.0, 0.0], [2.0, 2.0, 3.0], doc);
    let ad = result(&a, &bridge, UNION, doc);
    let body = result(&ad, &b, UNION, doc);
    near(volume(&body), 8.0, 1e-9);
    assert_eq!(form(&body), (1, vec![1], 1));
    let pinched: Vec<_> = body.edges().filter(|e| e.fins().len() > 2).collect();
    assert_eq!(pinched.len(), 1);
    // The same body cut back: less the bridge's middle is two pillars meeting on a line.
    let cut = cuboid([0.0, 0.0, 2.0], [2.0, 2.0, 3.0], doc);
    let pillars = result(&body, &cut, SUBTRACT, doc);
    near(volume(&pillars), 4.0, 1e-9);
    assert_eq!(form(&pillars), (2, vec![1, 1], 1));
}

#[test]
fn a_cylinder_tangent_to_a_face_along_a_cube_edge_unites_at_an_edge_of_four_fins() {
    // A cylinder lying along the unit cube's edge x = 1, z = 1, its side tangent to the
    // face x = 1 there. BO7 refused it (two faces leave the edge in one direction); BO22
    // orders those two by how they bend apart, so the union builds: one edge of four
    // fins, two regions meeting there inside one outer shell (as two blocks sharing an
    // edge), volume 1 + pi.
    let doc = Document::default();
    let a = cuboid([0.0; 3], [1.0; 3], doc);
    let b = cyl([2.0, 0.0, 1.0], [0.0, 1.0, 0.0], X, 1.0, 1.0, doc);
    let body = result(&a, &b, UNION, doc);
    near(volume(&body), 1.0 + PI, 1e-9);
    assert_eq!(body.edges().filter(|e| e.fins().len() == 4).count(), 1);
    assert_eq!(form(&body), (2, vec![1, 1], 1));
}

#[test]
fn the_pinched_body_answers_queries() {
    // D5's smoke test on the edge contact: point classification, mass, tessellation and the
    // vertex star all take a vertex of two regions and an edge of four fins.
    let doc = Document::default();
    let (a, b) = edge_pair(doc);
    let body = result(&a, &b, UNION, doc);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let class = |p: [f64; 3], budget: &mut Budget| classify_point(&body, pt(p), budget, &stop);
    let (PointClass::In(ra), PointClass::In(rb)) = (
        class([0.5; 3], &mut budget).unwrap(),
        class([1.5, 1.5, 0.5], &mut budget).unwrap(),
    ) else {
        panic!("inside points");
    };
    assert!(ra != rb && ra != RegionId::OUTSIDE && rb != RegionId::OUTSIDE);
    for p in [[1.5, 0.5, 0.5], [0.5, 1.5, 0.5], [3.0; 3]] {
        assert_eq!(
            class(p, &mut budget).unwrap(),
            PointClass::In(RegionId::OUTSIDE),
            "{p:?}"
        );
    }
    let pinched = body.edges().find(|e| e.fins().len() == 4).unwrap();
    assert_eq!(
        class([1.0, 1.0, 0.5], &mut budget).unwrap(),
        PointClass::On(Entity::Edge(pinched.id()))
    );
    // Mass: volume and area (each cube's six faces).
    near(volume(&body), 2.0, 1e-9);
    let area = scx_mass::area(
        &body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    near(area, 12.0, 1e-9);
    // Tessellation: the mesh encloses the volume.
    let spec = TessSpec::new(Length::from_mm(0.01), body.resolution()).unwrap();
    let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &stop).unwrap();
    let six: f64 = mesh
        .triangles
        .iter()
        .map(|t| {
            let [p, q, r] = t.map(|i| mesh.positions[i as usize]);
            let (p, q, r) = (p.to_vec(), q.to_vec(), r.to_vec());
            p.dot(q.cross(r))
        })
        .sum();
    near(six / 6.0, 2.0, 1e-9);
    // The vertex star: each end of the contact edge has the contact edge and two edges of
    // each cube.
    for v in [pinched.start(), pinched.end()] {
        assert_eq!(v.edges().count(), 5, "{:?}", v.point());
    }
}

#[test]
fn two_lumps_one_with_a_cavity_place_the_cavity_by_a_point_test() {
    // BO4's open question 1: a block with a cavity, and a block apart from it. The far
    // block's box does not hold the cavity's, so the boxes decide with no point test.
    let doc = Document::default();
    let shell = cuboid([0.0; 3], [4.0; 3], doc);
    let hole = cuboid([1.0; 3], [3.0; 3], doc);
    let holed = result(&shell, &hole, SUBTRACT, doc);
    let far = cuboid([10.0, 0.0, 0.0], [12.0, 2.0, 2.0], doc);
    for (a, b) in [(&holed, &far), (&far, &holed)] {
        let body = result(a, b, UNION, doc);
        near(volume(&body), 56.0 + 8.0, 1e-9);
        let mut f = form(&body);
        f.1.sort_unstable();
        assert_eq!(f, (2, vec![1, 2], 2));
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let PointClass::In(r) = classify_point(&body, pt([2.0; 3]), &mut budget, &stop).unwrap()
        else {
            panic!("the cavity's middle");
        };
        assert!(!body.region(r).unwrap().is_solid());
        assert_ne!(r, RegionId::OUTSIDE);
    }
    // A square ring round the holed block: both lumps' boxes hold the cavity's, so the
    // point test, not the boxes, puts the cavity in the holed block.
    let slab = cuboid([-2.0, -2.0, 0.0], [6.0, 6.0, 4.0], doc);
    let through = cuboid([-1.0, -1.0, -1.0], [5.0, 5.0, 5.0], doc);
    let frame = result(&slab, &through, SUBTRACT, doc);
    for (a, b) in [(&holed, &frame), (&frame, &holed)] {
        let body = result(a, b, UNION, doc);
        near(volume(&body), 56.0 + 112.0, 1e-9);
        let mut f = form(&body);
        f.1.sort_unstable();
        assert_eq!(f, (2, vec![1, 2], 2));
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let PointClass::In(r) = classify_point(&body, pt([0.5; 3]), &mut budget, &stop).unwrap()
        else {
            panic!("the holed block's material");
        };
        let holder = body.region(r).unwrap();
        assert!(holder.is_solid());
        assert_eq!(
            holder.shells().count(),
            2,
            "the cavity is the holed block's"
        );
    }
}

#[test]
fn a_lump_inside_a_cavity_sits_in_the_cavity_void() {
    // A block with a cavity, and a block inside the cavity: the inner block's outer void
    // shell is the cavity's, not the outside's.
    let doc = Document::default();
    let shell = cuboid([0.0; 3], [6.0; 3], doc);
    let hole = cuboid([1.0; 3], [5.0; 3], doc);
    let holed = result(&shell, &hole, SUBTRACT, doc);
    let inner = cuboid([2.0; 3], [4.0; 3], doc);
    for (a, b) in [(&holed, &inner), (&inner, &holed)] {
        let body = result(a, b, UNION, doc);
        near(volume(&body), 216.0 - 64.0 + 8.0, 1e-9);
        let mut f = form(&body);
        f.1.sort_unstable();
        assert_eq!(f, (2, vec![1, 2], 1));
        let voids: Vec<_> = body
            .regions()
            .filter(|r| !r.is_solid() && !r.is_outside())
            .collect();
        assert_eq!(voids.len(), 1);
        assert_eq!(
            voids[0].shells().count(),
            2,
            "the cavity and the lump's outside"
        );
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        assert_eq!(
            classify_point(&body, pt([1.5; 3]), &mut budget, &stop).unwrap(),
            PointClass::In(voids[0].id())
        );
    }
}

#[test]
fn a_union_that_fills_nothing_new_keeps_working_when_nested() {
    // Subtracting a lump inside a cavity from the holed block changes nothing: the block
    // inside the cavity is outside the material.
    let doc = Document::default();
    let shell = cuboid([0.0; 3], [6.0; 3], doc);
    let hole = cuboid([1.0; 3], [5.0; 3], doc);
    let holed = result(&shell, &hole, SUBTRACT, doc);
    let inner = cuboid([2.0; 3], [4.0; 3], doc);
    let body = result(&holed, &inner, SUBTRACT, doc);
    near(volume(&body), 216.0 - 64.0, 1e-9);
    assert_eq!(result(&holed, &inner, INTERSECT, doc).faces().count(), 0);
}

#[test]
fn one_sided_edge_contacts_build_each_operand() {
    // The two cubes sharing an edge: subtraction and intersection keep one side only.
    let doc = Document::default();
    let (a, b) = edge_pair(doc);
    near(volume(&result(&a, &b, SUBTRACT, doc)), 1.0, 1e-9);
    assert_eq!(result(&a, &b, INTERSECT, doc).faces().count(), 0);
}

/// How a corner on a face is read (row PF7363, [`corner_on`]): a cylinder's seam vertex on a
/// block's top, or a cavity's on its top from within. Leaning away, the seam leaves by its
/// direction and the rim by its bend: one point. Standing on its rim's side, the rim crosses the
/// top: no lone point. Lying along the top, its seam leaves to neither side: a line where stage 2
/// found the whole seam on the top, and not proved, so refused, where it found none or a part.
/// The same seam level with the top and two tolerances off it does not meet the top.
#[test]
fn a_corner_on_a_face_is_a_point_only_where_every_edge_leaves_to_one_side() {
    use scx_brep::EdgeShape;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made::cylinder;
    let doc = Document::default();
    let slab = cuboid([0.0; 3], [20.0, 20.0, 10.0], doc);
    let at = Point3::new(5.0, 10.0, 10.0);
    let top = slab
        .faces()
        .find(|f| f.uses().all(|u| u.edge().start().point().z == 10.0))
        .unwrap();
    let uv: Point2 = top
        .surface()
        .invert(at, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .foot()
        .at;
    // A cylinder of radius 2 along `axis`, its seam from `at` on, `out` from its axis to it.
    let rod_from = |at: Point3, axis: Vec3, out: Vec3| {
        let out = out / out.length();
        let frame = Frame::new(at - out * 2.0, axis, out).unwrap();
        cylinder(&frame, Length::from_mm(2.0), Length::from_mm(6.0), &doc)
            .unwrap()
            .body
    };
    let rod = |axis: Vec3, out: Vec3| rod_from(at, axis, out);
    let read = |b: &Brep, spans: &[Span]| {
        let v = b
            .vertices()
            .find(|v| v.point().distance(at) < 1e-3)
            .unwrap()
            .id();
        let ops = Operands { a: &slab, b };
        corner_on(ops, Side::B, v, (top.id(), uv), spans)
    };
    let (x, up) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    for side in [1.0, -1.0] {
        let leaning = rod(x + up * (0.5 * side), x * 0.5 - up * side);
        assert_eq!(read(&leaning, &[]), CornerOn::Point, "{side}");
        let lying = rod(x, up * -side);
        assert_eq!(read(&lying, &[]), CornerOn::Unproved, "{side}");
        let seam = lying
            .edges()
            .find(|e| e.start().id() != e.end().id())
            .unwrap();
        let EdgeShape::Curve { interval, .. } = seam.shape() else {
            panic!("a seam line");
        };
        for (hi, want) in [
            (interval.max(), CornerOn::Through),
            (interval.mid(), CornerOn::Unproved),
        ] {
            let span = Span {
                side: Side::B,
                edge: seam.id(),
                face: top.id(),
                t: Extent1d::new(interval.min(), hi).unwrap(),
                ranged: false,
                read: 1e-5,
                stub: 1e-5,
                bridged: None,
            };
            assert_eq!(read(&lying, &[span]), want, "{side} {hi}");
        }
        let approx = slab.resolution().approx().mm();
        for (times, want) in [(0.5, CornerOn::Unproved), (2.0, CornerOn::Apart)] {
            for way in [1.0, -1.0] {
                let level = rod_from(at + up * (way * times * approx), x, up * -side);
                assert_eq!(read(&level, &[]), want, "{side} {times} {way}");
            }
        }
    }
    let standing = rod(up + Vec3::new(0.0, 1e-3, 0.0), x);
    assert_eq!(read(&standing, &[]), CornerOn::Through);
}

/// A rim that lies on a wall is a line contact only where the spans stage 2 found cover it (row
/// PF7363, review 1256G). `b`'s rim starts at its seam vertex, on `a`'s wall of radius 2:
/// - of radius 2 about the same axis, it lies on the wall all round;
/// - of radius 4 in a plane at 45 degrees to the axis, it has the wall's tangent and its curvature,
///   `cos^2 45 / 2`, at the vertex, and leaves the wall by its fourth order alone.
fn rim_on_wall(level: bool, doc: Document) -> (Brep, Brep, scx_brep::VertexId, EdgeId, FaceId) {
    let wall = cyl([0.0; 3], Z, [-1.0, 0.0, 0.0], 2.0, 20.0, doc);
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let (from, axis, r) = if level {
        ([0.0, 0.0, 10.0], Z, 2.0)
    } else {
        ([-2.0, 0.0, 10.0], [0.0, -half, half], 4.0)
    };
    let disc = cyl(from, axis, X, r, 1.0, doc);
    let v = disc
        .vertices()
        .find(|v| v.point().distance(pt([2.0, 0.0, 10.0])) < 1e-9)
        .unwrap();
    let rim = v.edges().find(|e| e.start().id() == e.end().id()).unwrap();
    let side = wall
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let (v, rim) = (v.id(), rim.id());
    (wall, disc, v, rim, side)
}

fn lying_on(edge: EdgeId, face: FaceId, [lo, hi]: [f64; 2]) -> Span {
    Span {
        side: Side::B,
        edge,
        face,
        t: Extent1d::new(lo, hi).unwrap(),
        ranged: false,
        read: 1e-5,
        stub: 1e-5,
        bridged: None,
    }
}

#[test]
fn a_rim_lies_on_a_wall_only_where_its_spans_cover_it() {
    let doc = Document::default();
    // The stretches are short of the capture distance: 2e-3 to 4e-3 of an edge 12.6 or 25.1 long.
    let (d, turn) = (5e-4, 2.0 * PI);
    let short: [&[[f64; 2]]; 6] = [
        &[],
        &[[turn - d, turn + d]],
        &[[-d, d]],
        &[[0.0, d]],
        &[[turn - d, turn]],
        &[[0.0, d], [turn - d, turn]],
    ];
    let whole: [&[[f64; 2]]; 5] = [
        &[[0.0, turn]],
        &[[PI, 3.0 * PI]],
        &[[turn, 2.0 * turn]],
        &[[0.0, 4.0], [3.0, turn]],
        &[[1e-7, turn - 1e-7]],
    ];
    // Nearly all of it, but more left out than the tolerance, at the vertex or away from it.
    let nearly: [&[[f64; 2]]; 3] = [
        &[[d, turn - d]],
        &[[d, turn]],
        &[[0.0, 3.0], [3.0 + d, turn]],
    ];
    for level in [true, false] {
        let (a, b, v, rim, wall) = rim_on_wall(level, doc);
        let ops = Operands { a: &a, b: &b };
        let at = b.vertex(v).unwrap().point();
        let uv = a.face(wall).unwrap().surface();
        let uv = uv
            .invert(at, None, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .foot()
            .at;
        let read = |on: &[[f64; 2]]| {
            let spans: Vec<Span> = on.iter().map(|&t| lying_on(rim, wall, t)).collect();
            corner_on(ops, Side::B, v, (wall, uv), &spans)
        };
        for on in short.iter().chain(&nearly) {
            assert_eq!(read(on), CornerOn::Unproved, "level {level} {on:?}");
        }
        for on in whole {
            assert_eq!(read(on), CornerOn::Through, "level {level} {on:?}");
        }
        // A whole lap of another face, or of another edge, says nothing of this one.
        let other = a.faces().find(|f| f.id() != wall).unwrap().id();
        let lap = lying_on(rim, other, [0.0, turn]);
        let got = corner_on(ops, Side::B, v, (wall, uv), &[lap]);
        assert_eq!(got, CornerOn::Unproved, "level {level}");
    }
}

/// The contact of [`rim_on_wall`]'s leaning rim, its span a short one across the rim's vertex, goes
/// through the build's own steps, the point and that span alone stage 2's: where both bodies keep
/// their faces it is refused by name with its features and its point, and where one keeps none it is
/// not in the result.
#[test]
fn a_contact_not_proved_one_point_is_refused_where_both_sides_are_kept() {
    let doc = Document::default();
    let (a, b, v, rim, wall) = rim_on_wall(false, doc);
    let ops = Operands { a: &a, b: &b };
    let at = b.vertex(v).unwrap().point();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let uv = a.face(wall).unwrap().surface();
    let uv = uv
        .invert(at, None, None, &mut budget, &stop)
        .unwrap()
        .foot()
        .at;
    let mut found = run(&a, &b).unwrap();
    found.points = vec![crate::points::Point {
        at,
        anchor: Some((Side::B, v)),
        gap: 0.0,
        on: [vec![On::Face { face: wall, uv }], vec![On::Vertex(v)]],
        tangent: false,
        banded: false,
        crossed: 0.0,
    }];
    let turn = 2.0 * PI;
    found.spans = vec![lying_on(rim, wall, [turn - 5e-4, turn + 5e-4])];
    let none = FaceFace::default();
    let ff = FaceFace {
        edge_touches: edge_touches(ops, &found.points, &found.spans, &none),
        ..none
    };
    assert!(!ff.edge_touches.is_empty());
    assert!(ff.edge_touches.iter().all(|t| !t.alone), "{ff:?}");
    let m = imprint(
        ops,
        &found,
        &ff,
        doc,
        Proofs::Prove,
        Dangling::Dropped,
        &mut budget,
        &stop,
    )
    .unwrap();
    let kept = |sides: &[Side]| -> Vec<(FaceId, Side, FaceId)> {
        m.pieces
            .iter()
            .filter(|((s, _), _)| sides.contains(s))
            .flat_map(|(&(s, of), fs)| fs.iter().map(move |&f| (f, s, of)))
            .collect()
    };
    let mut touch = |sides: &[Side]| {
        let mut m = m.clone();
        let live = crate::cells::Pieces {
            live: kept(sides),
            merged: Vec::new(),
        };
        crate::cells::touches(ops, &mut m, &ff.edge_touches, &live, &mut budget, &stop)
    };
    match touch(&Side::BOTH) {
        Err(BooleanError::Unsupported(BooleanUnsupported::TouchUnshared { on, at: p })) => {
            assert_eq!(on, [Entity::Face(wall), Entity::Vertex(v)]);
            assert!(p.distance(at) < 1e-9, "{p:?}");
        }
        other => panic!("{other:?}"),
    }
    for side in Side::BOTH {
        assert!(touch(&[side]).is_ok(), "{side:?}");
    }
}

/// A cube on its corner on the top of a slab, the top kept only as a part of a face it was merged into
/// (`PF8892`). That face gets the corner as a point of its own only where its surface passes it: it
/// is as the top lies, and 5 or 20 millionths over it, half and twice the tolerance. On a net the
/// foot is a search: out of work, or stopped, the step says so, and never leaves the point out
/// without a word.
#[test]
fn a_touch_is_joined_to_a_merged_face_only_where_that_face_passes_it() {
    use scx_surface::{Plane, Surface};
    let doc = Document::default();
    let slab = cuboid([-5.0, -5.0, -4.0], [5.0, 5.0, 0.0], doc);
    let up = Vec3::new(1.0, 1.0, 1.0) / 3.0_f64.sqrt();
    let across = Vec3::new(1.0, -1.0, 0.0) / 2.0_f64.sqrt();
    // The cube's edges from the corner, each `up` of the axis z.
    let turned = |v: [f64; 3]| {
        let v = pt(v).to_vec();
        Vec3::new(v.dot(across), v.dot(up.cross(across)), v.dot(up))
    };
    let frame = Frame::new(
        pt([0.0; 3]),
        turned([0.0, 0.0, 1.0]),
        turned([1.0, 0.0, 0.0]),
    )
    .unwrap();
    let cube = scx_testkit::bodies::made::block(&frame, [2.0; 3].map(Length::from_mm), &doc)
        .unwrap()
        .body;
    let top = slab
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z == 0.0))
        .unwrap()
        .id();
    let ops = Operands { a: &slab, b: &cube };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let found = run(&slab, &cube).unwrap();
    let none = FaceFace::default();
    let ff = FaceFace {
        edge_touches: edge_touches(ops, &found.points, &found.spans, &none),
        ..none
    };
    assert!(!ff.edge_touches.is_empty());
    assert!(ff.edge_touches.iter().all(|t| t.alone), "{ff:?}");
    let m = imprint(
        ops,
        &found,
        &ff,
        doc,
        Proofs::Prove,
        Dangling::Dropped,
        &mut budget,
        &stop,
    )
    .unwrap();
    let kept = |side: Side| -> Vec<(FaceId, Side, FaceId)> {
        let of = m.pieces.iter().filter(|((s, _), _)| *s == side);
        of.flat_map(|(&(s, of), fs)| fs.iter().map(move |&f| (f, s, of)))
            .collect()
    };
    let pieces = crate::cells::Pieces {
        live: kept(Side::B),
        merged: kept(Side::A),
    };
    let survivor = m.pieces[&(Side::A, top)][0];
    // the loops the survivor gets with its surface so, and the work done
    let touch = |surface: Surface, limit: u64, stop: &Stop| {
        let mut m = m.clone();
        m.draft.face_mut(survivor).unwrap().surface = surface;
        let mut budget = Budget::new(limit);
        let one = &ff.edge_touches[..1];
        crate::cells::touches(ops, &mut m, one, &pieces, &mut budget, stop)?;
        let loops = m.draft.face(survivor).unwrap().record().loops.len();
        Ok::<_, BooleanError>((loops, budget.used()))
    };
    let own = m.draft.face(survivor).unwrap().record().clone();
    let before = own.loops.len();
    let Surface::Plane(plane) = &own.surface else {
        panic!("{:?}", own.surface)
    };
    for (off, joined) in [(0.0, 1), (5e-6, 1), (-5e-6, 1), (2e-5, 0), (-2e-5, 0)] {
        let f = plane.frame();
        let at = f.origin() + Vec3::new(0.0, 0.0, off);
        let moved = Frame::new(at, f.z().as_vec(), f.x().as_vec()).unwrap();
        let got = touch(Surface::Plane(Plane::new(moved)), u64::MAX, &stop).unwrap();
        assert_eq!(got.0 - before, joined, "{off}");
    }
    let uv = m.draft.face(survivor).unwrap().uv_box().unwrap();
    let net = Surface::Nurbs(std::sync::Arc::new(own.surface.to_nurbs(&uv).unwrap()));
    let (loops, work) = touch(net.clone(), u64::MAX, &stop).unwrap();
    assert_eq!(loops - before, 1);
    assert!(work > 1);
    for limit in [0, work / 2, work - 1] {
        let out = touch(net.clone(), limit, &stop);
        assert!(
            matches!(out, Err(BooleanError::Exhausted { .. })),
            "{limit}: {out:?}"
        );
    }
    let stopped = Stop::new();
    stopped.set();
    assert_eq!(touch(net, u64::MAX, &stopped), Err(BooleanError::Cancelled));
}

/// PF8382 (review 1268M): the gap recorded for a straight run along a plane bounds how far the
/// stored line stands from the stored plane, however far along it its origin lies. Here the
/// origin is 2^30 back and the slope 2^-27 past the plane's: both ends, as evaluated, round onto
/// one height, 1e-5 off the plane, and the far one stands 4.7e-8 farther. The line's own run,
/// written from its near end, is recorded within a rounding of its gap.
#[test]
fn a_runs_recorded_gap_bounds_the_stored_line_however_far_off_its_origin() {
    use crate::contact::plane_run_gap;
    use scx_curve::Line;
    use scx_surface::{Plane, Surface};

    let reach = 1e-5;
    let across = Vec3::new(-1.0, 0.0, 1.0);
    // the plane `z - x = -2^(1/2) reach`
    let frame = Frame::new(
        pt([0.0, 0.0, -reach * 2.0_f64.sqrt()]),
        across,
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let plane = Surface::Plane(Plane::new(frame));
    let gap = |from: [f64; 3], along: Vec3, t: [f64; 2], miss: f64| {
        let line = Line::new(pt(from), along).unwrap();
        plane_run_gap(
            &line,
            &Extent1d::new(t[0], t[1]).unwrap(),
            &plane,
            miss,
            reach,
        )
    };
    let far = f64::from(1_u32 << 30);
    let lean = 1.0 / f64::from(1_u32 << 27);
    let truth = reach + 9.0 * lean / 2.0_f64.sqrt();
    let got = gap(
        [-far, 0.0, -far - 8.0],
        Vec3::new(1.0, 0.0, 1.0 + lean),
        [far + 1.0, far + 9.0],
        reach,
    );
    assert!(got.is_none_or(|g| g >= truth), "{got:?} under {truth:e}");
    // a level run beside its own origin
    let near = gap(
        [1.0, 0.0, 1.0],
        Vec3::new(1.0, 0.0, 1.0),
        [0.0, 8.0],
        0.9 * reach,
    );
    assert_eq!(near, None, "a miss read apart from the ends is no such run");
    let near = gap([1.0, 0.0, 1.0], Vec3::new(1.0, 0.0, 1.0), [0.0, 8.0], reach).unwrap();
    let rounding = scx_num::tol::rounding_of_copies(9.0).mm();
    assert!((near - reach).abs() <= rounding, "{near:e}");
}
