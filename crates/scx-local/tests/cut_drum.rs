// Written for solidcorex. Apache-2.0.
//! PF10402: a drum with a flat, cut in two across the flat, and the cut face deleted. The flat and
//! the drum meet in two lines. With the cut through the flat's middle both are as far from it: at one
//! the flat has no width left, which is no solid, and at the other it is whole again.
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common::{class, doc, mm};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_check::Class;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, sin_cos};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

/// The piece of a drum of radius `r` and height 4 about `at`, its seam `turn` round, beyond the flat
/// at `y` and on the side `side` of a cut `past` its middle, with the cut face deleted: whether it is
/// a sound solid of four faces, and its volume.
fn healed(at: Point3, [r, y]: [f64; 2], turn: f64, (side, past): (f64, f64)) -> f64 {
    let doc = doc();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (sin, cos) = sin_cos(turn);
    let about = Frame::new(at, Vec3::Z, Vec3::new(cos, sin, 0.)).unwrap();
    let drum = scx_make::cylinder(&about, mm(r), mm(4.), cx).unwrap().body;
    // The block's own x runs away from the cut on the side kept, `past` short of the middle there.
    let low = if side > 0. { past } else { -past - 40. };
    let low = Frame::new(at + Vec3::new(low, y, -1.), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&low, [40., 40., 6.].map(mm), cx)
        .unwrap()
        .body;
    let half = boolean(&drum, &block, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let on_cut = |p: Point3| (p.x - at.x - side * past).abs() < 1e-7;
    let mut faces = half.faces();
    let cut = faces.find(|f| f.uses().all(|u| on_cut(u.start().point())));
    let out = scx_local::delete_faces(&half, &[cut.unwrap().id()], cx);
    let out = out.unwrap_or_else(|e| panic!("{at:?} r {r} y {y} turn {turn} {side} {past}: {e:?}"));
    assert_eq!(
        (out.body.faces().count(), class(&out.body)),
        (4, Class::Solid)
    );
    let (accuracy, mut scratch) = (RelAccuracy::new(1e-12).unwrap(), Scratch::new());
    volume(
        &out.body,
        accuracy,
        &mut scratch,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The segment's area `r^2 acos(y / r) - y sqrt(r^2 - y^2)` times the height, whichever way round the
/// two crossings come: with the seam turned, on either side of the cut, and far from the origin. A cut
/// a hair past the middle is as near to both.
#[test]
fn a_drum_cut_through_the_middle_of_its_flat_is_whole_again() {
    for [r, y] in [[5., 3.], [5., 0.], [5., -3.], [7.3, 1.1], [13., 5.]] {
        let want = 4. * (r * r * acos(y / r) - y * (r * r - y * y).sqrt());
        for at in [Point3::ORIGIN, Point3::new(1234.567, -765.4321, 98.7)] {
            for turn in [0., 0.7, 2.] {
                for side in [1., -1.] {
                    for past in [0., 1e-9, 1e-6, 1e-5] {
                        let got = healed(at, [r, y], turn, (side, past));
                        assert!((got - want).abs() < 1e-9 * want, "{got} for {want}");
                    }
                }
            }
        }
    }
}
