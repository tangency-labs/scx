// Written for solidcorex. Apache-2.0.
//! A move that closes a face or carries a plane past its side, refused by name (row `PT16`,
//! research 88 "PT16 as built"; the pin's `FaceCloses`, #19904, and `PastSide`, #18564):
//! the face named and how far the move could go, each from its closed form. A band that
//! closes and does not move itself is left out (the pin's #25602).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{hypot, sin_cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}
fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}
fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}
fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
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
fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The pin's countersunk block with the cone's wide rim at `base`: 40 x 30 x 16 from z = -3,
/// a through hole of radius 2, a well of radius 4 up to z = 1.5, and a cone from radius
/// `base` at z = 1.5 to radius 2 at z = 3.5. Below 4 a ring `4 - base` wide is left at
/// z = 1.5 between the well and the cone.
fn sunk(base: f64) -> Brep {
    sunk_turned(base, 0.0)
}

/// [`sunk`] with the cone turned `turn` degrees about the vertical, so its seam lies at
/// another angle than the well's and the hole's (the pin's `countersunk_block_turned`).
fn sunk_turned(base: f64, turn: f64) -> Brep {
    let d = Document::default();
    let b = scx_make::block(
        &at([-20.0, -15.0, -3.0]),
        [40.0, 30.0, 16.0].map(mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let hole = scx_make::cylinder(
        &at([0.0, 0.0, -5.0]),
        mm(2.0),
        mm(20.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let well = scx_make::cylinder(
        &at([0.0, 0.0, -3.0]),
        mm(4.0),
        mm(4.5),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let (sn, cs) = sin_cos(turn.to_radians());
    let turned = Frame::new(
        Point3::new(0.0, 0.0, 1.5),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cs, sn, 0.0),
    )
    .unwrap();
    let sink = scx_make::cone(
        &turned,
        [mm(base), mm(2.0)],
        mm(2.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let b = op(&b, &hole, BooleanOp::Subtract);
    let b = op(&b, &well, BooleanOp::Subtract);
    op(&b, &sink, BooleanOp::Subtract)
}

fn the_cone(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id()
}

/// The plane face at height `z`.
fn plane_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - z).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id()
}

/// The cone's slant from radius 3.99 at z = 1.5 to radius 2 at z = 3.5, and the sine and
/// cosine of its half-angle.
fn ringed_cone() -> (f64, f64) {
    let side = (1.99_f64 * 1.99 + 4.0).sqrt();
    (1.99 / side, 2.0 / side)
}

#[test]
fn a_ring_beside_a_countersinks_cone_that_the_move_closes_is_left_out() {
    // The pin's test (#25602). The cone moved `δ` into the hole closes the ring 0.01 wide at
    // 0.01 cos θ; past that the ring is left out and the moved cone meets the well r 4 at
    // `z_m = 1.5 + (δ / cos θ - 0.01) / tan θ`, the hole `2 / tan θ` above, so the block loses
    // the hole, the well up to `z_m` and the frustum r 4 to 2 above it less its core. Turned,
    // the cone's seam meets the ring's sides away from the well's and the hole's.
    let side = hypot(1.99, 2.0);
    let (cos, tan) = (2.0 / side, 1.99 / 2.0);
    for (delta, turn) in [(0.5, 0.0), (1.0, 0.0), (2.0, 0.0), (2.0, 35.0), (1.0, 35.0)] {
        let b = sunk_turned(3.99, turn);
        let faces = b.faces().count();
        let cone = the_cone(&b);
        let made = with_cx(|cx| offset_faces(&b, &[(cone, mm(-delta))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{delta}, {turn} deg: {e:?}"));
        let z_m = 1.5 + (delta / cos - 0.01) / tan;
        let want = 19200.0 - 64.0 * PI - 12.0 * PI * (z_m + 3.0) - 16.0 / 3.0 * PI * 2.0 / tan;
        let v = vol(&made.body);
        assert!(
            ((v - want) / want).abs() < 1e-9,
            "{delta}, {turn} deg: {v} vs {want}"
        );
        assert_eq!(class(&made.body), Class::Solid, "{delta}, {turn} deg");
        assert_eq!(made.body.faces().count(), faces - 1, "{delta}, {turn} deg");
    }
}

#[test]
fn a_ringed_countersinks_cone_moved_out_closes_itself() {
    // The cone moved 2 into the material: its side on the ring's plane runs out along it at
    // tan θ of the move and its side on the hole runs in at cot θ, so its slant `side` closes
    // at side sin θ cos θ, which is 2 sin θ.
    let b = sunk(3.99);
    let cone = the_cone(&b);
    let (sin, _) = ringed_cone();
    let made = with_cx(|cx| offset_faces(&b, &[(cone, mm(2.0))], Join::Extend, cx));
    let Err(OffsetError::FaceCloses { face, largest, .. }) = made else {
        panic!("{made:?}");
    };
    assert_eq!(face, cone);
    let want = 2.0 * sin;
    assert!(
        (largest.mm() - want).abs() <= 1e-12,
        "{} != {want}",
        largest.mm()
    );
}

#[test]
fn a_ringed_countersinks_cone_moved_within_the_ring_is_not_named() {
    // Within the ring's width nothing closes: the move builds.
    let b = sunk(3.99);
    let cone = the_cone(&b);
    let made = with_cx(|cx| offset_faces(&b, &[(cone, mm(-0.005))], Join::Extend, cx));
    assert!(made.is_ok(), "{made:?}");
}

/// A ball of radius 50 about the origin cut at z = 30, the cap above taken off.
fn cut_ball() -> Brep {
    let d = Document::default();
    let ball = scx_make::sphere(&at([0.0; 3]), mm(50.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let cut = scx_make::block(
        &at([-60.0, -60.0, 30.0]),
        [120.0, 120.0, 40.0].map(mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    op(&ball, &cut, BooleanOp::Subtract)
}

#[test]
fn a_cut_balls_cap_moved_past_the_sphere_names_how_far_it_could_go() {
    // The cap at z = 30 moved out 25 lands at z = 55, above the sphere's top at 50: no
    // extension of the sphere meets it. It could move 50 - 30.
    let b = cut_ball();
    let cap = plane_at(&b, 30.0);
    let sphere = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let made = with_cx(|cx| offset_faces(&b, &[(cap, mm(25.0))], Join::Extend, cx));
    let Err(OffsetError::PastSide {
        face,
        side,
        largest,
    }) = made
    else {
        panic!("{made:?}");
    };
    assert_eq!((face, side), (cap, sphere));
    assert!((largest.mm() - 20.0).abs() <= 1e-12, "{}", largest.mm());
    // Within the sphere it builds.
    let made = with_cx(|cx| offset_faces(&b, &[(cap, mm(10.0))], Join::Extend, cx));
    assert!(made.is_ok(), "{made:?}");
}

#[test]
fn the_shell_keeps_its_own_routes() {
    // The shell reads the join's own change of topology for its fallbacks: the names are
    // given at `offset_faces` only, so a shell of the ringed countersink is not refused by
    // them.
    let b = sunk(3.99);
    let made = with_cx(|cx| shell(&b, &[], mm(-0.5), Join::Extend, cx));
    assert!(
        !matches!(
            made,
            Err(OffsetError::FaceCloses { .. } | OffsetError::PastSide { .. })
        ),
        "{made:?}"
    );
}

#[test]
fn a_ring_between_a_turned_cone_and_its_well_deletes_to_two_arcs() {
    // The ring the move leaves out, deleted on its own (`scx_local::delete_faces`): the cone
    // turned 35 degrees, its seam meets the ring 35 degrees from the well's, so the cone and
    // the well close to the circle r 4 at `z_w = 1.5 - 0.01 / tan θ` cut at both seams (the
    // pin's `band_pairs` split). The block loses the hole, the well up to `z_w` and the
    // frustum r 4 to 2 above it less its core.
    let b = sunk_turned(3.99, 35.0);
    let ring = plane_at(&b, 1.5);
    let cut = with_cx(|cx| scx_local::delete_faces(&b, &[ring], cx)).unwrap();
    let z_w = 1.5 - 0.01 / (1.99 / 2.0);
    let h = 3.5 - z_w;
    let want = 19200.0 - 64.0 * PI - 12.0 * PI * (z_w + 3.0) - (28.0 * PI * h / 3.0 - 4.0 * PI * h);
    let v = vol(&cut.body);
    assert!(((v - want) / want).abs() < 1e-9, "{v} vs {want}");
    assert_eq!(class(&cut.body), Class::Solid);
    assert_eq!(cut.body.faces().count(), b.faces().count() - 1);
    // The new edge between the cone and the well is two arcs.
    let cone = the_cone(&cut.body);
    let well = cut
        .body
        .faces()
        .find(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 4.0).abs() < 1e-9),
        )
        .unwrap()
        .id();
    let shared = cut
        .body
        .edges()
        .filter(|e| {
            let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            fs.contains(&cone) && fs.contains(&well)
        })
        .count();
    assert_eq!(shared, 2);
}
