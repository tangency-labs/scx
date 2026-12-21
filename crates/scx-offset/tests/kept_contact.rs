// Written for solidcorex. Apache-2.0.

//! t2 1221zzPK, 1221zzQD and 1221zzRA on PF6232 (rig `24992-offset-face-past-two-pins-overlapping-
//! by-a-hair`): the controls of keeping an existing contact, on bodies made here. The body
//! is a 4 x 4 x 1 block with two pins of radius 0.07 and length 0.14 hanging from its
//! bottom, their axes `0.14 - o` apart. A pin moved (its wall offset 1e-5 out, the overlap
//! deepened) is a new contact, met again as two crossings; the same pins united at the
//! default resolution cross along two edges, a fresh lens made under the zone rule, and the
//! same offset builds them with no exception asked; each counts the lens once, to 2e-10. A
//! legacy touch recorded as two edges stays under the zone rule (walls that share an edge,
//! t2 1221zzRA) and is refused by the replacement first (row PF6282). The recorded pinch itself
//! is read on the rig's body (`t_kept_contact` in scx-difftest).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::acos;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces};
use scx_surface::Surface;

const R: f64 = 0.07;
const O: f64 = 1e-5;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc(res: f64) -> Document {
    Document::with_resolution(Resolution::new(mm(res)).unwrap())
}

fn with_cx<T>(d: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The block and its two pins overlapping by `o`, united at resolution `res`.
fn pinned(o: f64, res: f64) -> Brep {
    let d = doc(res);
    with_cx(d, |cx| {
        let block = scx_make::block(&at([-2.0, -2.0, 0.0]), [4.0, 4.0, 1.0].map(mm), cx)
            .unwrap()
            .body;
        let y = R - o / 2.0;
        let pin = |s: f64, cx: &mut Cx<'_>| {
            scx_make::cylinder(&at([1.5, s * y, -2.0 * R]), mm(R), mm(2.0 * R), cx)
                .unwrap()
                .body
        };
        let one = pin(-1.0, cx);
        let two = pin(1.0, cx);
        let b = boolean(&block, &one, BooleanOp::Union, cx).unwrap().body;
        boolean(&b, &two, BooleanOp::Union, cx).unwrap().body
    })
}

/// The body as an existing document at the default resolution holds it: made at 1e-4, the
/// contact recorded there, and carried into the default document unchanged.
fn legacy() -> Brep {
    pinned(O, 1e-4)
        .into_draft()
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The block's bottom: the plane face at `z = 0`.
fn bottom(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().origin().z.abs() < 1e-12
                    && p.frame().z().as_vec().cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12)
        })
        .unwrap()
        .id()
}

/// A pin's wall: the cylinder face whose axis is at `y` of sign `s`.
fn wall(b: &Brep, s: f64) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.frame().origin().y * s > 0.0))
        .unwrap()
        .id()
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

/// The block 1.07 tall and the pins' 0.07 below it, their section two disks less the lens
/// `o` deep between them once: `2 r^2 acos(y / r) - 2 y sqrt(r^2 - y^2)`, `y = r - o / 2`.
fn want(o: f64) -> f64 {
    let y = R - o / 2.0;
    let lens = 2.0 * R * R * acos(y / R) - 2.0 * y * (R * R - y * y).sqrt();
    16.0 * 1.07 + 0.07 * (2.0 * PI * R * R - lens)
}

fn moved(b: &Brep, asks: &[(FaceId, Length)]) -> Result<Brep, OffsetError> {
    with_cx(Document::default(), |cx| {
        offset_faces(b, asks, Join::Extend, cx).map(|d| d.body)
    })
}

fn valid(b: &Brep) -> bool {
    with_cx(Document::default(), |cx| {
        scx_check::check(b, cx, Scope::Import).is_ok_and(|r| r.class == Class::Solid)
    })
}

/// A legacy body's touch recorded as two edges (the pins united at 1e-4, carried into the
/// default document), its bottom offset by 0.07: the block 1.07 tall and the pins' 0.07
/// below it, their section the two disks less the lens once. Tracked under row PF6282: the
/// replacement refuses it before the gate, and walls that share an edge stay under the zone
/// rule at the gate (t2 1221zzRA), so a fix needs both, the gate's showing each generator's
/// crossing covered. Kept apart from the recorded pinch (`t_kept_contact` in scx-difftest).
#[test]
#[ignore = "scx-local replace refuses GapDoesNotClose on the moved bottom; PF6282"]
fn a_recorded_edge_touch_the_offset_leaves_as_it_was_is_kept() {
    let legacy = legacy();
    let out = moved(&legacy, &[(bottom(&legacy), mm(0.07))]).unwrap();
    assert!(valid(&out), "not a valid solid");
    let (got, want) = (vol(&out), want(O));
    assert!((got - want).abs() <= 2e-10, "{got}, want {want}");
}

/// The pins' section with one wall moved out `m`: a disk of `R` and one of `R + m`, their
/// axes `2 R - O` apart, less their lens once (the two circles' lens, `O + m` deep).
fn moved_want(m: f64) -> f64 {
    let (r1, r2, d) = (R, R + m, 2.0 * R - O);
    let lens = r1 * r1 * acos((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1))
        + r2 * r2 * acos((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2))
        - 0.5 * ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).sqrt();
    16.0 * 1.07 + 0.07 * (PI * r1 * r1 + PI * r2 * r2 - lens)
}

/// A pin moved (its wall offset 1e-5 out, the lens 2e-5 deep, past the zone) is a new
/// contact: not kept (`contact_kept` reads the moved wall as new geometry), the walls are
/// met again under the zone rule as two crossings, and the result is the block 1.07 tall
/// with the two pins' section, the wider disk's, less their new lens.
#[test]
fn a_pin_moved_deeper_is_a_new_contact_met_under_the_zone_rule() {
    let legacy = legacy();
    let asks = [(bottom(&legacy), mm(0.07)), (wall(&legacy, 1.0), mm(1e-5))];
    let out = moved(&legacy, &asks).unwrap();
    assert!(valid(&out), "not a valid solid");
    let (got, want) = (vol(&out), moved_want(1e-5));
    assert!((got - want).abs() <= 2e-10, "{got}, want {want}");
}

#[test]
fn pins_crossing_at_the_zone_are_offset_with_no_contact_kept() {
    let crossed = pinned(O, 1e-5);
    let out = moved(&crossed, &[(bottom(&crossed), mm(0.07))]).unwrap();
    assert!(valid(&out), "not a valid solid");
    let (got, want) = (vol(&out), want(O));
    assert!((got - want).abs() <= 2e-10, "{got}, want {want}");
}
