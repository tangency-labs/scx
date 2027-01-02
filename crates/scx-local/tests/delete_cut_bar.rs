// Written for solidcorex. Apache-2.0.
//! What a leaning bar has outside a block, with the two faces the block cut into it deleted: the bar's own
//! faces close it again, to the whole bar.
//!
//! The block is 40 x 40 x 20 with a corner at the origin. The bar has a radius of 5 and is 30 long, its middle
//! at (20, 0, 20) on the block's edge; it leans 20 degrees down and `lean` to the side.
//!
//! **Truth.** The bar: `25 pi 30`.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_local::{LocalError, delete_picks_alone};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(Proofs::Sample);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The bar without what of it is in the block, its two cut faces deleted.
fn closed_again(lean: f64) -> Result<Brep, LocalError> {
    let (tilt, half) = (PI / 9.0, 15.0);
    let d = Vec3::new(sin(lean), -cos(lean) * cos(tilt), -cos(lean) * sin(tilt));
    let at = Point3::new(20.0, 0.0, 20.0) - d * half;
    let at = Frame::new(at, d, Vec3::new(d.z, 0.0, -d.x)).unwrap();
    let mm = Length::from_mm;
    let cut = with(|cx| {
        let bar = scx_make::cylinder(&at, mm(5.0), mm(2.0 * half), cx)
            .unwrap()
            .body;
        let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&at, [40.0, 40.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        let both = boolean(&block, &bar, BooleanOp::Union, cx).unwrap().body;
        boolean(&both, &block, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    // in the block's front and in its top; no face of the bar's own is square to y or z
    let square = |f: &Face<'_>| match f.surface() {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            n.y.abs().max(n.z.abs()) > 0.9999
        }
        _ => false,
    };
    let caps: Vec<FaceId> = cut.faces().filter(square).map(Face::id).collect();
    assert_eq!(caps.len(), 2);
    with(|cx| delete_picks_alone(&cut, &caps, cx).map(|d| d.body))
}

#[test]
fn a_bar_with_its_cut_faces_deleted_is_whole_again() {
    for lean in [0.0, PI / 12.0] {
        let whole = closed_again(lean).unwrap();
        let (acc, stop) = (RelAccuracy::new(1e-10).unwrap(), Stop::new());
        let mut budget = Budget::unlimited();
        let got = volume(&whole, acc, &mut Scratch::new(), &mut budget, &stop);
        let (got, want) = (got.unwrap().value, PI * 25.0 * 30.0);
        assert!((got - want).abs() < 1e-7 * want, "{lean}: {got}, {want}");
        assert_eq!(whole.faces().count(), 3, "{lean}");
    }
}

/// A fault that stands: at 30 degrees to the side the bar's upper end dips 0.33 into the block's top, so the
/// end disc is cut as well, and the deletion's own Boolean gives a loop that closes
/// nowhere, and the caller gets an internal error (`pcurve_loop_winds`) where the bar is as whole as at 15.
/// When this fails because it builds, put 30 degrees with the others above.
#[test]
fn a_bar_leaning_far_to_the_side_still_ends_in_an_internal_error() {
    let e = closed_again(PI / 6.0).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Defect, "{e:?}");
    assert!(format!("{e:?}").contains("pcurve_loop_winds"), "{e:?}");
}
