// Written for solidcorex. Apache-2.0.
//! Offset Face on bodies of planes where part of a face's outline turns inside out on the way
//! (row PF8509). Which way a raw face looks was read from the area of its whole outline, which
//! says nothing of a part of it, and is nothing where as much is inside out as not.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The box from corner to corner.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    run(Proofs::Prove, |cx| scx_make::block(&at, size, cx))
        .unwrap()
        .body
}

fn all(start: &Brep, tools: &[Brep], op: BooleanOp) -> Brep {
    tools.iter().fold(start.clone(), |b, t| {
        run(Proofs::Prove, |cx| boolean(&b, t, op, cx))
            .unwrap()
            .body
    })
}

/// Every face of `b` out by `by` along the axis it looks along, under both proof modes: checked in
/// full, the volume, and the face `keeps`, if any, still there under its name.
fn builds(b: &Brep, by: [f64; 3], volume: f64, keeps: Option<FaceId>) {
    let asks: Vec<(FaceId, Length)> = b
        .faces()
        .map(|f| {
            let ps: Vec<Point3> = f.uses().map(|u| u.start().point()).collect();
            let flat = |r: fn(&Point3) -> f64| ps.iter().all(|p| (r(p) - r(&ps[0])).abs() < 1e-9);
            let axis = if flat(|p| p.x) {
                0
            } else if flat(|p| p.y) {
                1
            } else {
                2
            };
            (f.id(), mm(by[axis]))
        })
        .collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        run(proofs, |cx| {
            let made = offset_faces(b, &asks, Join::Extend, cx).unwrap();
            let check = scx_check::check(&made.body, cx, scx_check::Scope::Full).unwrap();
            assert!(check.is_clean(), "{by:?}: {check:?}");
            let got = scx_mass::volume(
                &made.body,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!((got - volume).abs() < 1e-5, "{by:?}: {got} for {volume}");
            if let Some(f) = keeps {
                assert_eq!(made.changes.faces.kept(f).len(), 1, "{by:?}");
            }
        });
    }
}

/// Two crossed bars under one top, moved in: the narrower one is gone first, and more of the
/// top's outline is inside out than not. What is left of the top is still the top, named after it.
#[test]
fn a_top_that_is_mostly_inside_out_keeps_its_name() {
    let b = all(
        &block([9., 8., 6.], [16., 11., 16.]),
        &[block([10., 6., 9.], [14., 16., 16.])],
        BooleanOp::Union,
    );
    let top = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 16.).abs() < 1e-9))
        .unwrap()
        .id();
    let by = [-3. * 0.77, -0.77, -2. * 0.77];
    builds(&b, by, 2.38 * 1.46 * 6.92, Some(top));
}

/// A pit of three crossed boxes in a cube, all moved in by 2: on the way the outline of a floor is
/// turned inside out by as much as is left of it, so that its area is nothing. It is a floor still.
/// What is left is a chamber 1 x 1 x 1.
#[test]
fn a_floor_half_inside_out_still_counts() {
    let b = all(
        &block([0.; 3], [20.; 3]),
        &[
            block([9., 5., 5.], [13., 12., 15.]),
            block([8., 7., 7.], [11., 13., 12.]),
            block([8., 8., 5.], [10., 14., 12.]),
        ],
        BooleanOp::Subtract,
    );
    builds(&b, [2.; 3], 24. * 24. * 24. - 1., None);
}
