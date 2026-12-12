// Written for solidcorex. Apache-2.0.
//! An intersection whose only common material is thinner than the resolution is empty
//! (PF3173, Brett 12-12: "if the geometry being generated is less than the document
//! resolution, it should not exist"): no faces, no solid region, as a disjoint intersection,
//! a [`WarningKind::FeatureRemoved`] warning ([`Removal::Opened`]) naming the pieces of the
//! faces it was lost between, and a [`Brep::removed`] record whose bound covers the exact
//! common volume (the ruling's (d)). The pin answers no body (`None`) on the finger, the slab
//! and the tombstone; SolidCraft's finger-joint and tombstone checks read that as "the parts
//! do not intersect" (`scx_boolean::interference` answers the same, PF2681).
//!
//! The decision is the guard's own thinness reading: a solid of a kind no kept face bounds,
//! proved thinner than the resolution. A slab at the resolution is not proved under it and
//! stays refused (the ruling's (e): nothing at or above it is removed; the build reads the
//! faces coincident, so it cannot keep the slab either); twice the resolution it is built.
//! A thick overlap with a hair-thin lid still builds (the lid dropped as before), and a
//! subtraction or a union is unchanged.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn at(c: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(c[0], c[1], c[2]), z, x).unwrap()
}

fn blk(o: [f64; 3], s: [f64; 3]) -> Brep {
    let doc = Document::default();
    block(&at(o, Vec3::Z, Vec3::X), s.map(Length::from_mm), &doc)
        .unwrap()
        .body
}

/// A 10 mm cube with a 10 x 6 x 6 block beside it in +x, its face at `x`.
fn finger(x: f64) -> (Brep, Brep) {
    (
        blk([0.0; 3], [10.0; 3]),
        blk([x, 2.0, 2.0], [10.0, 6.0, 6.0]),
    )
}

/// A 10 mm cube with a radius 5 cylinder lying across its top along x, `e` into it: a
/// tombstone's round on the next part's face.
fn tombstone(e: f64) -> (Brep, Brep) {
    let doc = Document::default();
    let c = cylinder(
        &at([-1.0, 5.0, 15.0 - e], Vec3::X, Vec3::Y),
        Length::from_mm(5.0),
        Length::from_mm(12.0),
        &doc,
    )
    .unwrap()
    .body;
    (blk([0.0; 3], [10.0; 3]), c)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<scx_boolean::NoItems>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

fn opened(d: &Done<scx_boolean::NoItems>) -> usize {
    d.report
        .warnings
        .iter()
        .filter(|w| {
            w.kind
                == WarningKind::FeatureRemoved {
                    how: Removal::Opened,
                }
        })
        .count()
}

/// Empty as a disjoint intersection is, named by at least one opened-wall warning, and
/// recorded removed with a bound no less than `exact`, the common volume's closed form.
fn empty_and_named(a: &Brep, b: &Brep, exact: f64, what: &str) {
    for (x, y) in [(a, b), (b, a)] {
        let d = run(x, y, BooleanOp::Intersect).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(d.body.faces().count(), 0, "{what}");
        assert_eq!(solids(&d.body), 0, "{what}");
        assert!(opened(&d) > 0, "{what}: {:?}", d.report.warnings);
        let bound: f64 = d.body.removed().iter().map(|r| r.bound).sum();
        assert!(bound >= exact, "{what}: bound {bound} < {exact}");
    }
}

fn refused_thin(a: &Brep, b: &Brep, what: &str) {
    for (x, y) in [(a, b), (b, a)] {
        let got = run(x, y, BooleanOp::Intersect).map(|_| ());
        assert!(
            matches!(
                got,
                Err(BooleanError::Refused(
                    BooleanRefusal::ThinnerThanResolution { .. }
                ))
            ),
            "{what}: {got:?}"
        );
    }
}

#[test]
fn a_finger_a_hair_into_its_slot_intersects_to_nothing() {
    for t in [1e-8, 1e-6, 9e-6] {
        let (a, b) = finger(10.0 - t);
        empty_and_named(&a, &b, 36.0 * t, &format!("finger {t}"));
    }
    let (a, b) = finger(10.0 - 1e-6);
    // The subtraction and the union are as before: the cube, and one solid.
    let d = run(&a, &b, BooleanOp::Subtract).unwrap();
    assert_eq!((d.body.faces().count(), solids(&d.body)), (6, 1));
    let d = run(&a, &b, BooleanOp::Union).unwrap();
    assert_eq!((d.body.faces().count(), solids(&d.body)), (11, 1));
}

#[test]
fn a_tombstone_round_a_hair_into_the_next_face_intersects_to_nothing() {
    for e in [1e-6, 5e-6] {
        let (a, b) = tombstone(e);
        // The segment of the radius 5 disc `e` deep, 10 long: under 10 x (4/3) sqrt(2 r e) e.
        let exact = 10.0 * 4.0 / 3.0 * (2.0 * 5.0 * e).sqrt() * e;
        empty_and_named(&a, &b, exact, &format!("tombstone {e}"));
        let d = run(&a, &b, BooleanOp::Subtract).unwrap();
        assert_eq!((d.body.faces().count(), solids(&d.body)), (6, 1), "{e}");
    }
    // The resolution deep, the segment is not proved under it (the ruling's (e)): refused,
    // as on main.
    let (a, b) = tombstone(1e-5);
    refused_thin(&a, &b, "tombstone at the resolution");
    // A millimetre in, the common part is built.
    let (a, b) = tombstone(1e-3);
    let d = run(&a, &b, BooleanOp::Intersect).unwrap();
    assert_eq!((d.body.faces().count(), solids(&d.body)), (4, 1));
}

/// Apart, touching exactly or a hair apart, the intersection was empty before and stays so,
/// with no warning: the same empty body as the thin case.
#[test]
fn disjoint_and_touching_parts_intersect_to_the_same_empty_body_unnamed() {
    for x in [11.0, 10.0 + 1e-6, 10.0] {
        let (a, b) = finger(x);
        let d = run(&a, &b, BooleanOp::Intersect).unwrap();
        assert_eq!(d.body.faces().count(), 0, "{x}");
        assert_eq!(solids(&d.body), 0, "{x}");
        assert_eq!(opened(&d), 0, "{x}");
    }
}

/// At the resolution itself the faces are read coincident, but the slab is not proved
/// thinner than the resolution: it is not removed (the ruling's (e)) and, as the build cannot
/// keep it, stays refused as on main (the pin answers empty). Twice the resolution and past
/// it, the slab is built as before.
#[test]
fn a_slab_at_the_resolution_is_refused_and_past_it_built() {
    let (a, b) = finger(10.0 - 1e-5);
    refused_thin(&a, &b, "at the resolution");
    for t in [2e-5, 5e-5] {
        let (a, b) = finger(10.0 - t);
        let d = run(&a, &b, BooleanOp::Intersect).unwrap();
        assert_eq!((d.body.faces().count(), solids(&d.body)), (6, 1), "{t}");
    }
}

/// A thick overlap with a hair-thin lid over the rest: the intersection keeps material, so
/// the guard reads as before and the lid's film is dropped as before (one solid, the lid's
/// pieces named).
#[test]
fn a_thick_overlap_with_a_thin_lid_still_builds() {
    let a = blk([0.0; 3], [10.0; 3]);
    let wall = blk([-5.0, -5.0, -5.0], [7.0, 20.0, 17.0]);
    let lid = blk([-5.0, -5.0, 10.0 - 1e-6], [20.0, 20.0, 2.0]);
    let cap = run(&wall, &lid, BooleanOp::Union).unwrap().body;
    let d = run(&a, &cap, BooleanOp::Intersect).unwrap();
    assert_eq!((d.body.faces().count(), solids(&d.body)), (6, 1));
    assert_eq!(d.body.removed().len(), 1);
}

/// A pin (radius 0.07, height 0.14) hanging under a block's bottom face, its cap's centre at
/// height `d` and its axis tilted `t` about x (near-touch-1's case A, coordinator 12-12).
fn hanging_pin(d: f64, t: f64) -> (Brep, Brep) {
    let doc = Document::default();
    let z = Vec3::new(0.0, t.sin(), t.cos());
    let base = Point3::new(0.0, 0.0, d) - z * 0.14;
    let pin = cylinder(
        &Frame::new(base, z, Vec3::X).unwrap(),
        Length::from_mm(0.07),
        Length::from_mm(0.14),
        &doc,
    )
    .unwrap()
    .body;
    (blk([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]), pin)
}

/// The cap tilted under the zone at the block's bottom: the common part is a wedge of the cap
/// no more than `0.07 sin t` deep (7e-6 at 1e-4), thinner than the resolution everywhere:
/// empty, named and recorded, in either order (main refused it). With the cap 3e-6 or 5e-6 below the face at
/// a tilt of 1e-5 the parts are apart (the rim stands 2.3e-6 or more below): nothing is
/// common, so nothing is removed and nothing is named, as for blocks a hair apart.
#[test]
fn a_pin_cap_tilted_a_hair_at_a_face_intersects_to_nothing() {
    // Both orders agree (PF3268: the pin first was refused at the cap). The cap 3e-6 in at
    // 1e-4 fails `loop_sense` / `imprint_trace` (PF3269, open).
    for t in [1e-5, 1e-4, 1.4e-4] {
        let (a, b) = hanging_pin(0.0, t);
        let exact = core::f64::consts::PI * 0.07 * 0.07 * 0.07 * t.sin();
        for (x, y, first) in [(&a, &b, "block"), (&b, &a, "pin")] {
            let d = run(x, y, BooleanOp::Intersect)
                .unwrap_or_else(|e| panic!("{t} {first} first: {e:?}"));
            crate::x::gone(&d, exact, &format!("{t} {first} first"));
        }
    }
    for d in [-3e-6, -5e-6] {
        let (a, b) = hanging_pin(d, 1e-5);
        for (x, y) in [(&a, &b), (&b, &a)] {
            let got = run(x, y, BooleanOp::Intersect).unwrap();
            assert_eq!(got.body.faces().count(), 0, "{d}");
            assert_eq!(opened(&got), 0, "{d}");
            assert!(got.body.removed().is_empty(), "{d}");
        }
    }
}
