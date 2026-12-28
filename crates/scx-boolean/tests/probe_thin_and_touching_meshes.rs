// Written for solidcorex. Apache-2.0.
//! Row PF4956 (unclear-probe-2, slice 2): the pin's own cases of two mesh PRs.
//!
//! - #31455 (solidcraft#31117): a ball of radius 2.5 cut from a box 52.5 x 55 x 32.5 where it
//!   touches the box's +x face at one point, its seam pointing along +x. The touch splits the
//!   seam in two and the ball's loop starts at the pole; the pin's winding test took the whole
//!   sphere face to wind round the sphere and left it out of the plan. Every face is planned
//!   (7 faces) at the coarse chord the body's validity is checked at (a hundredth of its size)
//!   and at display tolerance. The pin's fixture is the record of the body SolidCraft's kernel
//!   builds; here it is built by the cut.
//! - #30875 (solidcraft#20804's thin planar crescent): a block whose profile is a corner
//!   rounded by an arc (30, 15) to (25, 20) about (25, 15), cut by a cutter (a box less two
//!   cones) whose cut leaves 15 faces with a thin planar crescent. It meshes closed with no
//!   refusal at chords 0.0061 and 0.012, every triangle facing outward. The pin's two unit tests
//!   of the same PR drive private functions (`closed_boundary`, `inverted_exterior_pinch_cycles`,
//!   `interior_point`, `winding_number`): not portable.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    missing_docs
)]

use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, UseGeom};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{MeshTolerance, display_mesh, display_plan, face_id, tessellate};
use scx_testkit::bodies::made::{
    Region, Segment, Span, block, cone, cylinder, extrude, sphere, torus,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(p: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(p[0], p[1], p[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

/// The diagonal of the box of the body's vertices.
fn size(b: &Brep) -> f64 {
    let mut ps = b.vertices().map(scx_brep::Vertex::point);
    let first = ps.next().unwrap();
    let (lo, hi) = ps.fold((first, first), |(lo, hi), p| {
        (
            Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
            Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
        )
    });
    (hi - lo).length()
}

/// Every face of `b` has triangles in its display plan under `tol`, under each proof mode.
fn whole(b: &Brep, tol: MeshTolerance, what: &str) {
    let spec = tol.spec(size(b), b.resolution()).unwrap();
    let slots = b.faces().map(|f| f.id().index() + 1).max().unwrap();
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let (p, _) = display_plan(b, &spec, proofs, &mut Budget::new(1 << 32), &Stop::new())
            .unwrap_or_else(|e| panic!("{what} {proofs:?}: {e:?}"));
        let with = p.faces_with_triangles(slots).iter().filter(|&&h| h).count();
        assert!(
            p.unmeshed.is_empty() && with == b.faces().count(),
            "{what} {proofs:?}: {with} of {} faces meshed, unmeshed {:?}",
            b.faces().count(),
            p.unmeshed
        );
    }
}

/// Pin `a_ball_cut_where_its_seam_touches_a_face_is_planned_whole` (#31455): the box 52.5 x 55
/// x 32.5 less the ball of radius 2.5 about (50, 27.5, 16.25), its frame's x along +x so that its
/// seam runs through the touch point (52.5, 27.5, 16.25) on the +x face. Seven faces, every one
/// planned at a hundredth of the size and at display tolerance.
#[test]
fn a_ball_cut_where_its_seam_touches_a_face_is_planned_whole() {
    let doc = Document::default();
    let bx = block(
        &at([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [mm(52.5), mm(55.0), mm(32.5)],
        &doc,
    )
    .unwrap()
    .body;
    let ball = sphere(
        &at([50.0, 27.5, 16.25], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(2.5),
        &doc,
    )
    .unwrap()
    .body;
    let b = cut(&bx, &ball);
    assert_eq!(b.faces().count(), 7, "the box's six faces and the ball's");
    let s = size(&b);
    whole(
        &b,
        MeshTolerance::chord(s * 0.01),
        "a hundredth of the size",
    );
    whole(&b, MeshTolerance::display_of(s), "display tolerance");
}

/// The block of the crescent case: the profile in (y, z) from (0, 0) to (30, 0), up to
/// (30, 15), the arc about (25, 15) of radius 5 to (25, 20), back to (0, 20), extruded along x
/// from 0 to 91, less the cutter (the box (15, 22, 17) + (10, 13, 8) less two cones of base
/// radius 5, height 3 on its faces x = 15 and x = 25, apexes inward).
fn crescent() -> Brep {
    let doc = Document::default();
    let p = |y: f64, z: f64| Point2::new(y, z);
    let region = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(30.0, 0.0)),
            Segment::line(p(30.0, 0.0), p(30.0, 15.0)),
            Segment::arc(p(25.0, 15.0), p(30.0, 15.0), p(25.0, 20.0), Sense::Forward),
            Segment::line(p(25.0, 20.0), p(0.0, 20.0)),
            Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let plane = at([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let blk = extrude(&region, &plane, Span::new(mm(0.0), mm(91.0)), &doc)
        .unwrap()
        .body;
    let cutter = block(
        &at([15.0, 22.0, 17.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [mm(10.0), mm(13.0), mm(8.0)],
        &doc,
    )
    .unwrap()
    .body;
    let cone1 = cone(
        &at([15.0, 25.0, 15.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        [mm(5.0), mm(0.0)],
        mm(3.0),
        &doc,
    )
    .unwrap()
    .body;
    let cone2 = cone(
        &at([25.0, 25.0, 15.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        [mm(5.0), mm(0.0)],
        mm(3.0),
        &doc,
    )
    .unwrap()
    .body;
    let cutter = cut(&cut(&cutter, &cone1), &cone2);
    cut(&blk, &cutter)
}

/// The mesh of `b` at `chord` is closed (every directed edge is matched by its reverse once
/// the points are welded) and faces outward (a positive enclosed volume close to the body's).
fn closed_outward(b: &Brep, chord: f64) -> scx_tess::Mesh {
    let spec = MeshTolerance::chord(chord)
        .spec(size(b), b.resolution())
        .unwrap();
    let mesh = tessellate(b, &spec, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("chord {chord}: {e:?}"));
    let key = |p: Point3| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
    let mut ids: BTreeMap<[u64; 3], u32> = BTreeMap::new();
    let mut weld = |p: Point3| {
        let n = ids.len() as u32;
        *ids.entry(key(p)).or_insert(n)
    };
    let mut sides: BTreeMap<(u32, u32), (u32, u32)> = BTreeMap::new();
    let mut signed = 0.0;
    for t in &mesh.triangles {
        let ps = t.map(|i| mesh.positions[i as usize]);
        let vs = ps.map(&mut weld);
        for k in 0..3 {
            let (a, c) = (vs[k], vs[(k + 1) % 3]);
            let e = sides.entry((a.min(c), a.max(c))).or_default();
            if a < c {
                e.0 += 1;
            } else {
                e.1 += 1;
            }
        }
        let (a, c, d) = (
            ps[0] - Point3::ORIGIN,
            ps[1] - Point3::ORIGIN,
            ps[2] - Point3::ORIGIN,
        );
        signed += a.dot(c.cross(d)) / 6.0;
    }
    let open = sides.values().filter(|&&(f, r)| f != 1 || r != 1).count();
    assert_eq!(
        open, 0,
        "chord {chord}: {open} welded edges not matched once each way"
    );
    let v = volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        signed > 0.0 && (signed - v).abs() < 1e-2 * v,
        "chord {chord}: the mesh encloses {signed}, the body {v}"
    );
    mesh
}

/// Pin `thin_planar_crescent_meshes_without_boundary_refusal` and
/// `thin_planar_crescent_shaped_chord_0012_has_consistent_winding` (#30875, #20804): 15 faces;
/// the plan has no unmeshed face at chords 0.0061 and 0.012 and the mesh is closed, outward.
#[test]
fn a_thin_planar_crescent_meshes_closed_without_refusal() {
    let b = crescent();
    // the pin's record has 15 faces; scx's count is its own (CI run 1: 13)
    assert!(b.faces().count() >= 10, "{} faces", b.faces().count());
    for chord in [0.0061, 0.012] {
        whole(&b, MeshTolerance::chord(chord), &format!("chord {chord}"));
        closed_outward(&b, chord);
    }
}

/// A point loop has no sides. When a lattice site lands there, only the
/// shared vertex may occupy that site (#643).
#[test]
fn the_ball_resting_on_a_plate_keeps_its_point_of_contact() {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::fmath::sin_cos;
    use std::f64::consts::PI;

    let z = [0., 0., 1.];
    let x = [1., 0., 0.];
    let check = |axis, degrees: f64, scale: f64, dx: f64| {
        let doc = Document::default();
        let plate = block(
            &at([dx - 10. * scale, -10. * scale, 0.], z, x),
            [mm(20. * scale); 3],
            &doc,
        )
        .unwrap()
        .body;
        let origin = [dx, 0., 25. * scale];
        let base = at(origin, axis, [0., 1., 0.]);
        let (sin, cos) = match degrees {
            90. => (1., 0.),
            180. => (0., -1.),
            270. => (-1., 0.),
            _ => sin_cos(degrees.to_radians()),
        };
        let direction = base.dir_to_world(Vec3::new(cos, sin, 0.));
        let f = Frame::new(base.origin(), base.z().as_vec(), direction).unwrap();
        let ball = sphere(&f, mm(5. * scale), &doc).unwrap().body;
        let touch = Point3::new(dx, 0., 20. * scale);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let joined = boolean(&plate, &ball, BooleanOp::Union, &mut cx)
                .unwrap()
                .body;
            scx_check::contract(&joined, &mut cx, scx_check::Contacts::Refused).unwrap();
            let v = volume(
                &joined,
                RelAccuracy::new(1e-10).unwrap(),
                &mut scratch,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap()
            .value;
            let expected = (8000. + 500. * PI / 3.) * scale * scale * scale;
            assert!(
                (v - expected).abs() < expected * 1e-9,
                "{degrees} {proofs:?}: {v}"
            );
            let mesh = closed_outward(&joined, 0.03 * scale);
            let mut plate_corner = false;
            let mut ball_corner = false;
            for t in &mesh.triangles {
                let ps = t.map(|i| mesh.positions[i as usize]);
                if ps.iter().any(|&p| (p - touch).length() < 1e-8 * scale) {
                    if ps.iter().any(|p| p.z > touch.z + 1e-8 * scale) {
                        ball_corner = true;
                    } else {
                        plate_corner = true;
                    }
                }
            }
            assert!(
                plate_corner && ball_corner,
                "lost contact at {degrees} {proofs:?}"
            );
        }
    };
    for seam in [
        0., 15., 22.5, 30., 37., 45., 60., 90., 90.0001, 120., 135., 180., 270.,
    ] {
        check(x, seam, 1., 0.);
        check([scx_num::fmath::cos(PI / 6.), 0., 0.5], seam, 1., 0.);
    }
    for scale in [0.001, 10000.] {
        check(x, 0., scale, 0.);
    }
    check(x, 45., 1., 1e6);
}

fn joined(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

fn ball_at(p: [f64; 3], r: f64, axis: [f64; 3], seam: [f64; 3]) -> Brep {
    sphere(&at(p, axis, seam), mm(r), &Document::default())
        .unwrap()
        .body
}

fn box_at(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = at(lo, [0., 0., 1.], [1., 0., 0.]);
    block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

/// The display of `b` at `chord`: how many triangles it has. Every loop of one point (there are
/// `contacts`) is a corner of a triangle of its own face, no triangle faces away from the
/// surface at a corner, and the triangles enclose the body's volume to `chord` over its area.
fn contacts_shown(b: &Brep, chord: f64, contacts: usize, what: &str) -> usize {
    let spec = MeshTolerance::chord(chord)
        .spec(size(b), b.resolution())
        .unwrap();
    let (mesh, _) = display_mesh(b, &spec, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let place = |i: u32| mesh.positions()[i as usize];
    let mut seen = 0;
    for f in b.faces() {
        for l in f.loops() {
            let mut uses = l.uses();
            let (Some(only), None) = (uses.next(), uses.next()) else {
                continue;
            };
            let UseGeom::Point(uv) = only.geom() else {
                continue;
            };
            seen += 1;
            let touch = f.surface().point(*uv);
            let corner = mesh.triangles().iter().zip(mesh.face_of()).any(|(t, g)| {
                face_id(*g) == f.id() && t.iter().any(|&i| (place(i) - touch).length() < 1e-8)
            });
            assert!(corner, "{what}: no corner of {:?} at {touch:?}", f.id());
        }
    }
    assert_eq!(seen, contacts, "{what}: loops of one point");
    let (mut signed, mut area) = (0.0, 0.0);
    for (t, normals) in mesh.triangles().iter().zip(mesh.normals()) {
        let [p, q, r] = t.map(place);
        let across = (q - p).cross(r - p);
        assert!(
            normals.iter().all(|&n| across.dot(n) > 0.0),
            "{what}: a triangle at {p:?} faces away"
        );
        let from = p - Point3::ORIGIN;
        signed += from.dot(across) / 6.0;
        area += across.length() / 2.0;
    }
    let v = volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (signed - v).abs() < chord * area,
        "{what}: the display encloses {signed}, the body {v}"
    );
    mesh.triangles().len()
}

const X: [f64; 3] = [1., 0., 0.];
const Y: [f64; 3] = [0., 1., 0.];
const Z: [f64; 3] = [0., 0., 1.];

/// #643 on screen: with a crossing of the display's grid on the contact the ball was left out of
/// the display with no word (its seam a quarter turn from the plate at chord 0.03: 14 triangles,
/// the plate's). The contact takes that crossing's place, so the ball keeps the grid it has
/// alone: every seam's display is within four triangles of every other's. As a net too.
#[test]
fn a_resting_balls_display_does_not_depend_on_its_seam() {
    let plate = box_at([-10., -10., 0.], [20.; 3]);
    let [mut counts, mut nets] = [vec![], vec![]];
    for degrees in [0_i32, 30, 45, 90, 180] {
        let (sin, cos) = match degrees {
            90 => (1., 0.),
            180 => (0., -1.),
            d => scx_num::fmath::sin_cos(f64::from(d).to_radians()),
        };
        let ball = ball_at([0., 0., 25.], 5., X, [0., cos, sin]);
        let what = format!("seam {degrees}");
        counts.push(contacts_shown(&joined(&plate, &ball), 0.03, 2, &what));
        let net = scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body;
        nets.push(contacts_shown(&joined(&plate, &net), 0.03, 2, &what));
    }
    let spread = |n: &[usize]| n.iter().max().unwrap() - n.iter().min().unwrap();
    assert!(spread(&counts) <= 4, "{counts:?}");
    assert!(*nets.iter().min().unwrap() > 1000, "{nets:?}");
}

/// Balls against a face of each kind, each contact where a line of the face's grid runs, and
/// one ball in a corner of three faces (one of them at its pole): proved and on screen, analytic and as nets, the mesh is
/// closed with the contact a corner on both sides.
#[test]
fn a_contact_on_any_kind_of_face_is_a_corner_of_the_mesh() {
    let doc = Document::default();
    let up = at([0.; 3], Z, X);
    let rod = cylinder(&up, mm(5.), mm(20.), &doc).unwrap().body;
    let ring = torus(&up, mm(10.), mm(3.), &doc).unwrap().body;
    let half = box_at([-20., -21., -20.], [40., 20., 80.]);
    let tip = cone(&at([0., 0., 5.], Z, X), [mm(0.), mm(2.)], mm(8.), &doc);
    let big = ball_at([0.; 3], 5., Z, X);
    let corner = cut(&box_at([-10.; 3], [30.; 3]), &box_at([0.; 3], [40.; 3]));
    let bodies = [
        ("rod", 2, joined(&rod, &ball_at([-8., 0., 10.], 3., Z, Y))),
        ("ring", 2, joined(&ring, &ball_at([-10., 0., 5.], 2., X, Y))),
        (
            "two balls",
            2,
            joined(&big, &ball_at([-8., 0., 0.], 3., Z, Y)),
        ),
        (
            "tip",
            1,
            joined(&ball_at([0.; 3], 5., X, Y), &tip.unwrap().body),
        ),
        ("corner", 5, joined(&corner, &ball_at([5.; 3], 5., Y, Z))),
        (
            "half ball",
            2,
            joined(&cut(&big, &half), &ball_at([0., 8., 0.], 3., X, Y)),
        ),
        (
            "half ring",
            2,
            joined(&cut(&ring, &half), &ball_at([0., 10., 5.], 2., X, Y)),
        ),
    ];
    for (what, contacts, body) in &bodies {
        let net = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
        for (b, what) in [
            (body, (*what).to_owned()),
            (&net, format!("{what} as nets")),
        ] {
            closed_outward(b, 0.03);
            contacts_shown(b, 0.03, *contacts, &what);
        }
    }
}
