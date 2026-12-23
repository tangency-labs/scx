// Written for solidcorex. Apache-2.0.
//! A cone face moved past its narrow rim's apex, with the hole's wall meeting it further down,
//! and a ball offset to its centre (research 80 `OF10`): closed-form volume and area, the
//! checker's `Solid` and equal record bytes on a second run; the refusals by name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, SQRT_2};
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, offset_sheet, shell};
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
fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-12).unwrap()
}
fn vol(b: &Brep) -> f64 {
    volume(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
fn area_of(b: &Brep) -> f64 {
    area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The pin's countersunk block: 40 x 30 x 16 from z = -3, a through hole of radius 2, a
/// well of radius 4 from the bottom up to z = 1.5, and a 45 degree cone from the well's rim
/// (radius 4 at z = 1.5) to the hole's (radius 2 at z = 3.5).
fn sunk() -> Brep {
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
    let sink = scx_make::cone(
        &at([0.0, 0.0, 1.5]),
        [mm(4.0), mm(2.0)],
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

/// The cone moved `d` into the hole: every ring of it moves down by `d sqrt 2`, so the
/// volume grows by the annulus `12 pi` times that; the cone's own area is the same frustum,
/// and the hole's wall grows by `4 pi d sqrt 2` where the well's shrinks by `8 pi d sqrt 2`.
fn truths(d: f64) -> (f64, f64) {
    let base = 19200.0 - 64.0 * PI - 54.0 * PI - (2.0 * PI * 28.0 / 3.0 - 8.0 * PI);
    let s = d * SQRT_2;
    let v = base + 12.0 * PI * s;
    let a = 4640.0 - 20.0 * PI + 4.0 * PI * (9.5 + s) + 8.0 * PI * (4.5 - s) + 12.0 * SQRT_2 * PI;
    (v, a)
}

#[test]
fn a_countersinks_cone_moves_past_its_narrow_rims_apex() {
    // From d = 2 sqrt 2 the narrow rim carried along the normals would pass the new apex;
    // the hole's wall meets the moved cone at radius 2, clear of it, down to d = 3.18 (the
    // cone's foot at z = 1.5 - 3.18 sqrt 2, just above the well's foot at z = -3).
    let b = sunk();
    let cone = the_cone(&b);
    for d in [1.0, 2.9, 3.0, 3.1, 3.18] {
        let run = || {
            with_cx(|cx| offset_faces(&b, &[(cone, mm(d))], Join::Extend, cx))
                .unwrap()
                .body
        };
        let made = run();
        let (v, a) = (vol(&made), area_of(&made));
        let (tv, ta) = truths(d);
        assert!((v - tv).abs() <= 1e-9 * tv, "d = {d}: volume {v} != {tv}");
        assert!((a - ta).abs() <= 1e-9 * ta, "d = {d}: area {a} != {ta}");
        let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "d = {d}");
        assert_eq!(
            scx_record::encode(&made).unwrap(),
            scx_record::encode(&run()).unwrap(),
            "d = {d}"
        );
    }
}

#[test]
fn a_countersinks_cone_moved_past_the_wells_foot_meets_the_underside() {
    // At d = 3.5 the moved cone's foot (z = 1.5 - 3.5 sqrt 2) is below the block: the well's
    // wall is gone, and the cone runs from the hole's wall to the underside at
    // R = 8.5 - 3.5 sqrt 2 (pin #36366).
    let b = sunk();
    let cone = the_cone(&b);
    let made = with_cx(|cx| offset_faces(&b, &[(cone, mm(3.5))], Join::Extend, cx))
        .unwrap()
        .body;
    assert_eq!(made.faces().len(), 8);
    let s = 3.5 * SQRT_2;
    let r = 8.5 - s;
    let v = 19200.0 - 64.0 * PI - PI * (r - 2.0) * (r * r + 2.0 * r - 8.0) / 3.0;
    let a = 4640.0 - PI * (r * r + 4.0) + 4.0 * PI * (9.5 + s) + SQRT_2 * PI * (r * r - 4.0);
    assert!((vol(&made) - v).abs() <= 1e-9 * v, "{} != {v}", vol(&made));
    assert!(
        (area_of(&made) - a).abs() <= 1e-9 * a,
        "{} != {a}",
        area_of(&made)
    );
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

fn ball() -> Brep {
    scx_make::sphere(
        &at([0.0; 3]),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

#[test]
fn a_ball_offset_to_its_centre_leaves_no_solid() {
    // The erosion of a ball by its radius is its centre, a set of no volume: the regularized
    // offset is empty, just reached (short zero), and past the radius short by the overshoot.
    let b = ball();
    for (d, short) in [(-10.0, 0.0), (-12.0, 2.0)] {
        let made = with_cx(|cx| offset_sheet(&b, mm(d), Join::Extend, cx));
        match made {
            Err(OffsetError::Collapses { short: s }) => {
                assert!((s - short).abs() <= 1e-9, "d = {d}: short {s}");
            }
            other => panic!("d = {d}: {other:?}"),
        }
    }
    // Short of the radius the ball shrinks.
    let made = with_cx(|cx| offset_sheet(&b, mm(-9.0), Join::Extend, cx))
        .unwrap()
        .body;
    let v = vol(&made);
    assert!((v - 4.0 / 3.0 * PI).abs() <= 1e-9 * v, "{v}");
}

#[test]
fn a_ball_shelled_by_its_radius_is_the_ball_with_a_warning() {
    // A wall as thick as the radius leaves a cavity of no volume, with no face open: the
    // cavity is thinner than the resolution and gone (the owner's 12-12 ruling, row PF3289),
    // the ball returned as it was with a `CavityGone` warning on its solid region. The pin
    // refuses it (`NoRoom`, PF1439), as scx did before.
    let b = ball();
    let done = with_cx(|cx| shell(&b, &[], mm(-10.0), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"));
    let region = b
        .regions()
        .find(|r| r.is_solid())
        .map(scx_brep::Region::id)
        .unwrap();
    assert_eq!(
        done.report.warnings,
        [scx_brep::op::Warning {
            entity: scx_brep::Entity::Region(region),
            kind: scx_brep::op::WarningKind::CavityGone,
        }]
    );
    assert_eq!(done.body.faces().count(), 1);
}
