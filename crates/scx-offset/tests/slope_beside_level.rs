// Written for solidcorex. Apache-2.0.
//! A slope moved up past the level of a flat face beside it (row `PF10599`). A wall parts the two, so
//! the slope goes on up between its own sides; it was cut off flat at that level. Volumes are worked
//! out by hand from the planes.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(&at, size.map(mm), cx).unwrap().body
}

/// The half space over the plane `z = a x + b y + c`, as a large block.
fn over([a, b, c]: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let up = Vec3::new(-a, -b, 1.0);
    let f = Frame::new(Point3::new(0.0, 0.0, c), up, Vec3::new(1.0, 0.0, a)).unwrap();
    let o = f.origin() - f.x().as_vec() * 150.0 - f.y().as_vec() * 150.0;
    let f = Frame::new(o, f.z().as_vec(), f.x().as_vec()).unwrap();
    scx_make::block(&f, [mm(300.0); 3], cx).unwrap().body
}

/// A plate 40 by 40 by 20, x and y from -20, cut down to `plane` over x > 0.
fn plate(plane: [f64; 3]) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        let plate = block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0], cx);
        let part = block([0.0, -30.0, -40.0], [30.0, 60.0, 100.0], cx);
        let off = over(plane, cx);
        let off = boolean(&part, &off, BooleanOp::Intersect, cx).unwrap().body;
        boolean(&plate, &off, BooleanOp::Subtract, cx).unwrap().body
    })
}

/// The volume of a clean solid.
fn clean_volume(body: &Brep, what: &str) -> f64 {
    let check = with_cx(Proofs::Prove, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap()
    });
    assert!(
        check.is_clean() && check.class == Class::Solid,
        "{what}: {check:?}"
    );
    let made = volume(
        body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    made.unwrap().value
}

/// The slope's far corner starts at z 19 under the other half's top at 20 and climbs past it from a
/// rise of 1 on; from 11 on the slope is over all of the wall between them. From a rise of 3 on it is
/// over the bottom everywhere, and its middle is at z 8 + rise.
#[test]
fn a_slope_goes_on_up_past_the_level_beside_it() {
    let body = plate([0.5, 0.3, 3.0]);
    let up = Vec3::new(-0.5, -0.3, 1.0);
    let n = up * (1.0 / up.length());
    let mut on = body.faces().filter(|f| {
        f.outward_flat()
            .is_some_and(|(_, m)| (m - n).length() < 1e-9)
    });
    let slope: FaceId = on.next().unwrap().id();
    assert!(on.next().is_none());
    for rise in [3.0, 10.9, 12.0, 14.0, 17.0] {
        let want = 16000.0 + 800.0 * (8.0 + rise);
        let by = mm(rise / up.length());
        let whole = Motion::Translate(Vec3::Z * rise);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = with_cx(proofs, |cx| {
                [
                    direct::move_faces(&body, &[slope], Motion::Offset(by), cx).map(|d| d.body),
                    direct::move_faces(&body, &[slope], whole, cx).map(|d| d.body),
                    offset_faces(&body, &[(slope, by)], Join::Extend, cx).map(|d| d.body),
                ]
            });
            for (way, made) in ["move", "whole", "offset"].into_iter().zip(made) {
                let what = format!("up {rise}, {way}, {proofs:?}");
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let has = clean_volume(&made, &what);
                assert!((has - want).abs() < 1e-9 * want, "{what}: {has} for {want}");
            }
        }
    }
}
