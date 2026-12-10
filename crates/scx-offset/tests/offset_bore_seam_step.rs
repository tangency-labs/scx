// Written for solidcorex. Apache-2.0.
//! Row `PF2721` (SolidCraft `remove_history_again_and_again_reopens_the_same_body_every_time`):
//! a bore through a block and a plate united on it, the two bores coaxial but with their seams
//! at different angles. The union keeps one cylinder face whose seam runs up one ruling, round
//! part of the parallel where the two met, and up the other ruling. Offsetting that face
//! refused `Replace(Seam)`: a cylinder seam was always given a ruling, and the vertices where
//! the ruling turns onto the parallel had no place. Each is now put on the new cylinder: the
//! parallel at its own height, the turning vertices on their rulings at that height.
//!
//! Truth: the offset bore is the coaxial cylinder of radius `5 - d` (the face's normal points
//! into the hole), so the volume changes by `pi ((5 - d)^2 - 25) h` with `h = 23`, the bore's
//! height.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3], x: [f64; 2]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(x[0], x[1], 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let d = Document::default();
    scx_make::block(&frame(o, [1.0, 0.0]), s.map(mm), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// A bore of radius 5 about `(15, 20)`, from `z0` up `h`, its seam at angle `a` from `x`.
fn bore(z0: f64, h: f64, a: f64) -> Brep {
    let d = Document::default();
    let f = frame([15.0, 20.0, z0], [cos(a), sin(a)]);
    scx_make::cylinder(&f, mm(5.0), mm(h), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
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

/// The block 60 x 40 x 20 and the plate 40 x 40 x 3 on it, each bored, the block's seam at
/// 0.613 rad (as in the SolidCraft body) and the plate's at 0.
fn stepped_seam() -> Brep {
    let lower = op(
        &block([0.0; 3], [60.0, 40.0, 20.0]),
        &bore(-10.0, 40.0, 0.6131),
        BooleanOp::Subtract,
    );
    let upper = op(
        &block([0.0, 0.0, 20.0], [40.0, 40.0, 3.0]),
        &bore(10.0, 20.0, 0.0),
        BooleanOp::Subtract,
    );
    op(&lower, &upper, BooleanOp::Union)
}

/// The bore's face, and that its seam steps: it bounds the face along more than one edge
/// twice (two rulings and the parallel between them).
fn bore_face(b: &Brep) -> FaceId {
    let f = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let mut edges: Vec<_> = f.uses().map(|u| u.record().edge).collect();
    edges.sort();
    let all = edges.len();
    edges.dedup();
    assert_eq!(
        all - edges.len(),
        3,
        "the seam's three edges bound the face twice"
    );
    f.id()
}

#[test]
fn bore_with_a_stepped_seam_offsets() {
    let b = stepped_seam();
    let face = bore_face(&b);
    let before = vol(&b);
    for d in [-1.0, 1.0] {
        let made = with_cx(|cx| offset_faces(&b, &[(face, mm(d))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"))
            .body;
        let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert_eq!(found.class, Class::Solid, "d {d}");
        assert!(found.list.is_empty(), "d {d}: {:?}", found.list);
        let r = 5.0 - d;
        let want = before - PI * (r * r - 25.0) * 23.0;
        let got = vol(&made);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "d {d}: volume {got}, closed form {want}"
        );
    }
}
