// Written for solidcorex. Apache-2.0.
//! `delete_faces_within` (row `PT39`) on rounds: the closures whose growth was measured only in
//! the difftest replay, or not at all, given a reach that is too short, each against the closed
//! form of the reach that is enough, and the retry with enough against the closed-form body.
//!
//! - **Edge round** (a four-run collapse, the pin's single fillet removal): a box's edge round
//!   `r` closes to the sharp edge; the planes it rolls on grow `r`, the end faces `r (sqrt 2 - 1)`
//!   from the round's end arcs to the new corner.
//! - **Ball corner** (`corner`): the three rounds `r` of a box corner run on to the point
//!   `r (1 - 1/sqrt 2)` from each of the corner's planes, `r / sqrt 2` from each round's arc on
//!   the ball.
//! - **Round ends** (`round_ends`): a round deleted with its two corner balls; the two planes
//!   meet on the sharp edge `r` from the rail, between the points where the other rounds' rails
//!   run on to cross, and each other round grows `r` from its arc on the ball to that point.
//! - **Ring** and **split ring** (`ring`, `ring_chain`, through `ring_grown`): the rim round
//!   `r = 1` between a post of radius 4 and a ball cap of radius 5 about `(0, 0, 3)` (not a
//!   coaxial cylinder or cone pair). The round's centre is at `(3, 3 + sqrt 7)` in the
//!   meridian, so the post grows `3 - sqrt 7` up to the sharp rim and the cap
//!   `hypot(1/4, 5 sqrt 7 / 4 - 3)` down to it. The cap's frame turned about the axis puts its
//!   seam off the post's: the rim is two edges, and the round is still one face (row `PF7072`).
//!   The split ring's round is one a plane through the axis cuts across, three faces with its
//!   own seam.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;
use std::collections::BTreeMap;

use scx_blend::{BlendAsk, Blended, Size, blend};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DeleteRefusal, Deleted, LocalError, LocalRefusal, delete_faces_within};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn solid(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Blended {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx)).unwrap()
}

fn within(
    b: &Brep,
    faces: &[FaceId],
    reach: &[(FaceId, f64)],
) -> Result<Done<Deleted>, LocalError> {
    let reach: BTreeMap<FaceId, Length> = reach.iter().map(|&(f, l)| (f, mm(l))).collect();
    with_cx(|cx| delete_faces_within(b, faces, &reach, cx))
}

/// The one face whose surface `kind` keeps and whose box holds `p`.
fn face_at(b: &Brep, p: [f64; 3], kind: impl Fn(&Surface) -> bool) -> FaceId {
    let p = Point3::new(p[0], p[1], p[2]);
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| kind(f.surface()))
        .filter(|f| {
            let x: Extent3d = f.bounding_box().unwrap();
            let (a, z) = (x.min(), x.max());
            (a.x..=z.x).contains(&p.x) && (a.y..=z.y).contains(&p.y) && (a.z..=z.z).contains(&p.z)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "{p:?}: {found:?}");
    found[0]
}

fn is_plane(s: &Surface) -> bool {
    matches!(s, Surface::Plane(_))
}

fn is_cylinder(s: &Surface) -> bool {
    matches!(s, Surface::Cylinder(_))
}

/// The refusal names `face` alone with `given`, and the reach it reports is within 1e-4 above
/// `need`; that reach is returned.
fn short(b: &Brep, gone: &[FaceId], face: FaceId, given: f64, need: f64) -> f64 {
    let err = within(b, gone, &[(face, given)]).unwrap_err();
    let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
        supports,
        ..
    })) = err
    else {
        panic!("{err:?}");
    };
    let [s] = supports.as_slice() else {
        panic!("{supports:?}")
    };
    assert_eq!((s.face, s.available), (face, Some(mm(given))));
    let got = s.sufficient.mm();
    assert!((need..=need + 1e-4).contains(&got), "{got} for {need}");
    got
}

/// With the reach reported the deletion builds `want`; so it does with no reach.
fn enough(b: &Brep, gone: &[FaceId], face: FaceId, reach: f64, want: f64) {
    let done = within(b, gone, &[(face, reach)]).unwrap();
    solid(&done.body);
    close(vol(&done.body), want);
    let free = within(b, gone, &[]).unwrap();
    close(vol(&free.body), want);
}

/// The pin's `box_30_20_10`.
fn box_30_20_10() -> Brep {
    made::block(
        &Frame::WORLD,
        [mm(30.0), mm(20.0), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The box's edge through `mid`.
fn edge_at(b: &Brep, mid: [f64; 3]) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            q.distance(Point3::new(mid[0], mid[1], mid[2])) < 1e-9
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

#[test]
fn an_edge_round_s_planes_grow_its_radius_and_its_ends_to_the_corner() {
    let b = box_30_20_10();
    let r = 3.0;
    let got = rounded(&b, vec![edge_at(&b, [15.0, 0.0, 10.0])], r);
    let out = &got.done.body;
    let round = face_at(out, [15.0, 0.9, 9.1], is_cylinder);
    let top = face_at(out, [15.0, 10.0, 10.0], is_plane);
    let front = face_at(out, [15.0, 0.0, 3.0], is_plane);
    let end = face_at(out, [0.0, 10.0, 5.0], is_plane);
    for face in [top, front] {
        let need = short(out, &[round], face, r - 0.5, r);
        enough(out, &[round], face, need, 6000.0);
    }
    let need = short(out, &[round], end, 0.5, r * (2.0_f64.sqrt() - 1.0));
    enough(out, &[round], end, need, 6000.0);
}

/// The rounded box: every edge rounded 3; the box less its edge gaps and corner gaps.
fn rounded_box() -> (Brep, f64, f64, f64) {
    let b = box_30_20_10();
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let out = rounded(&b, edges, 3.0).done.body;
    let r: f64 = 3.0;
    let straight = (30.0 - 2.0 * r) + (20.0 - 2.0 * r) + (10.0 - 2.0 * r);
    let edge_gaps = 4.0 * r * r * (1.0 - PI / 4.0) * straight;
    let corner = r * r * r * (1.0 - PI / 6.0);
    // The bare corner's gap: the cube of side r less an eighth of the tricylinder.
    let bare = r * r * r * (2.0_f64.sqrt() - 1.0);
    close(vol(&out), 6000.0 - edge_gaps - 8.0 * corner);
    (out, 6000.0 - edge_gaps, corner, bare)
}

fn is_sphere(s: &Surface) -> bool {
    matches!(s, Surface::Sphere(_))
}

#[test]
fn a_ball_corner_s_rounds_grow_to_where_they_meet() {
    let (out, gapped, corner, bare) = rounded_box();
    let r: f64 = 3.0;
    let ball = face_at(&out, [1.3; 3], is_sphere);
    // the round along x at the corner's foot, and the one up it
    let along = face_at(&out, [15.0, 0.9, 0.9], is_cylinder);
    let up = face_at(&out, [0.9, 0.9, 5.0], is_cylinder);
    let want = gapped - 7.0 * corner - bare;
    for face in [along, up] {
        let need = short(&out, &[ball], face, 1.5, r / 2.0_f64.sqrt());
        enough(&out, &[ball], face, need, want);
    }
}

#[test]
fn a_round_off_with_its_ends_grows_its_planes_and_the_corners_rounds() {
    let (out, gapped, corner, _) = rounded_box();
    let r: f64 = 3.0;
    // the round along x at the foot of the front, with the balls at its ends
    let strip = face_at(&out, [15.0, 0.9, 0.9], is_cylinder);
    let balls = [
        face_at(&out, [1.3; 3], is_sphere),
        face_at(&out, [28.7, 1.3, 1.3], is_sphere),
    ];
    let gone = [strip, balls[0], balls[1]];
    let bottom = face_at(&out, [15.0, 10.0, 0.0], is_plane);
    // the round up the corner at the origin
    let up = face_at(&out, [0.9, 0.9, 5.0], is_cylinder);
    // The strip's own gap comes back square along its 24. At each end corner the two rounds
    // left cross: in the corner's cube of side r the material is where both cylinders hold
    // it, the integral of r^2 - u^2 over [0, r], `2 r^3 / 3`, so the corner's gap is `r^3 / 3`.
    let want = gapped + r * r * (1.0 - PI / 4.0) * 24.0 - 6.0 * corner - 2.0 * r * r * r / 3.0;
    for face in [bottom, up] {
        let need = short(&out, &gone, face, 1.5, r);
        enough(&out, &gone, face, need, want);
    }
}

/// The post of radius 4 to `z = 6` under the cap of the ball of radius 5 about `(0, 0, 3)`
/// above `z = 6`, the cap's frame turned `turn` about the axis; the rim between them rounded 1,
/// and with `cut` the round split at two places by a plane through the axis, 1 rad from `xz`.
fn domed_post(turn: f64, cut: bool) -> (Brep, Vec<FaceId>, FaceId, FaceId) {
    let doc = Document::default();
    let at = Frame::new(
        Point3::new(0.0, 0.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos(turn), sin(turn), 0.0),
    )
    .unwrap();
    let ball = made::sphere(&at, mm(5.0), &doc).unwrap().body;
    let clip = made::block(
        &Frame::new(
            Point3::new(-6.0, -6.0, 6.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [mm(12.0), mm(12.0), mm(3.0)],
        &doc,
    )
    .unwrap()
    .body;
    let cap = with_cx(|cx| boolean(&ball, &clip, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    let post = made::cylinder(&Frame::WORLD, mm(4.0), mm(6.0), &doc)
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&cap, &post, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let rims: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            (q.z - 6.0).abs() < 1e-9 && (hypot(q.x, q.y) - 4.0).abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect();
    let round_of = |b: &Brep| -> Vec<FaceId> {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Torus(_)))
            .map(scx_brep::Face::id)
            .collect()
    };
    let mut out = rounded(&body, rims, 1.0).done.body;
    if cut {
        let normal = Vec3::new(-sin(1.0), cos(1.0), 0.0);
        let through = Frame::new(Point3::new(0.0, 0.0, 0.0), normal, Vec3::Z).unwrap();
        let plane = Surface::Plane(Plane::new(through));
        out = with_cx(|cx| split_faces(&out, &round_of(&out), &[Tool::Surface(&plane)], cx))
            .unwrap()
            .body;
    }
    let round = round_of(&out);
    let wall = out.faces().find(|f| is_cylinder(f.surface())).unwrap().id();
    let dome = out.faces().find(|f| is_sphere(f.surface())).unwrap().id();
    (out, round, wall, dome)
}

/// A cylinder (r 4, h 6) under the cap of height 2 of a ball of radius 5.
const DOMED_POST: f64 = PI * 16.0 * 6.0 + PI * 4.0 * (15.0 - 2.0) / 3.0;

#[test]
fn a_rim_round_s_post_and_dome_grow_to_the_sharp_rim() {
    // the seams together and apart, and a round cut across at two places, its own seam a third
    for (turn, cut, faces) in [(0.0, false, 1), (1.5, false, 1), (0.0, true, 3)] {
        let (out, round, wall, dome) = domed_post(turn, cut);
        assert_eq!(round.len(), faces, "turn {turn}, cut {cut}");
        let post = 3.0 - 7.0_f64.sqrt();
        let need = short(&out, &round, wall, 0.5 * post, post);
        enough(&out, &round, wall, need, DOMED_POST);
        let cap = hypot(0.25, 5.0 * 7.0_f64.sqrt() / 4.0 - 3.0);
        let need = short(&out, &round, dome, 0.5 * cap, cap);
        enough(&out, &round, dome, need, DOMED_POST);
    }
}
