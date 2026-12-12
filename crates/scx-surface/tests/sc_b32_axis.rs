// Written for solidcorex. Apache-2.0.
//! PF3018 batch B32: SolidCraft's `faces_of_two_tubes_share_their_axis`
//! (`crates/kernel-solidcore/src/surface_kind.rs` at 3ca17ff6e4, T49, #18500), restated on
//! [`common_axis`] over the surfaces of SolidCraft's two V tubes, each the revolution about x
//! of its profile `(x, r)`: an inner and an outer cylinder, a land and an end plane, and a
//! bevel cone at 60 degrees. Both tubes on the x axis share it; the right tube lifted 0.01 in
//! y is named; the planes alone give none. SolidCraft refuses a face index past the body's;
//! surfaces are passed here, and a NURBS surface in the list is refused by name.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{AxialError, CommonAxis, Cone, Cylinder, Plane, Surface, common_axis};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The frame at `x` along the x axis (lifted `lift` in y), its z along `dir` x.
fn on_axis(x: f64, lift: f64, dir: f64) -> Frame {
    Frame::new(Point3::new(x, lift, 0.0), Vec3::new(dir, 0.0, 0.0), Vec3::Y).unwrap()
}

/// The box of a face of the tube between `x0` and `x1` reaching `r` from the axis.
fn around(x0: f64, x1: f64, r: f64, lift: f64) -> Extent3d {
    Extent3d::from_corners(
        Point3::new(x0.min(x1), lift - r, -r),
        Point3::new(x0.max(x1), lift + r, r),
    )
    .unwrap()
}

/// The surfaces of one tube, each with its face's box: the inner wall r 40 from `outer` to
/// `inner`, the land at `inner` from r 40 to 42, the bevel from (inner, 42) to (inner - s o,
/// 48) where `s` is the way out (-1 for the left tube, +1 for the right), the outer wall r 48
/// back to `outer` and the end plane there.
fn tube(outer: f64, inner: f64, lift: f64) -> Vec<(Surface, Extent3d)> {
    let s = (outer - inner).signum();
    let o = 6.0 * 30f64.to_radians().tan();
    let bevel = Cone::new(
        on_axis(inner, lift, s),
        mm(42.0),
        (6.0 / o).atan(),
        Sense::Forward,
    )
    .unwrap();
    vec![
        (
            Cylinder::new(on_axis(0.0, lift, 1.0), mm(40.0), Sense::Reversed)
                .unwrap()
                .into(),
            around(outer, inner, 40.0, lift),
        ),
        (
            Plane::new(on_axis(inner, lift, -s)).into(),
            around(inner, inner, 42.0, lift),
        ),
        (bevel.into(), around(inner, inner + s * o, 48.0, lift)),
        (
            Cylinder::new(on_axis(0.0, lift, 1.0), mm(48.0), Sense::Forward)
                .unwrap()
                .into(),
            around(inner + s * o, outer, 48.0, lift),
        ),
        (
            Plane::new(on_axis(outer, lift, s)).into(),
            around(outer, outer, 48.0, lift),
        ),
    ]
}

fn res() -> Resolution {
    Resolution::new(mm(1e-5)).unwrap()
}

fn axis_of(set: &[(Surface, Extent3d)]) -> CommonAxis {
    let refs: Vec<(&Surface, Extent3d)> = set.iter().map(|(s, b)| (s, *b)).collect();
    common_axis(&refs, res()).unwrap()
}

#[test]
fn surfaces_of_two_tubes_share_their_axis() {
    let left = tube(-30.0, -1.0, 0.0);
    let both: Vec<_> = left.iter().cloned().chain(tube(30.0, 1.0, 0.0)).collect();
    match axis_of(&both) {
        CommonAxis::About { origin, axis, .. } => {
            assert!(origin.y.abs() < 1e-9 && origin.z.abs() < 1e-9, "{origin:?}");
            assert!((axis.x.abs() - 1.0).abs() < 1e-12, "{axis:?}");
        }
        other => panic!("{other:?}"),
    }
    let lifted: Vec<_> = left.iter().cloned().chain(tube(30.0, 1.0, 0.01)).collect();
    match axis_of(&lifted) {
        CommonAxis::NotAbout { surface } => {
            assert!(surface >= left.len(), "a right tube's surface: {surface}");
        }
        other => panic!("{other:?}"),
    }
    let planes: Vec<_> = left
        .iter()
        .filter(|(s, _)| matches!(s, Surface::Plane(_)))
        .cloned()
        .collect();
    assert_eq!(planes.len(), 2, "the land and the far end");
    assert_eq!(axis_of(&planes), CommonAxis::Undetermined);
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.5],
        ],
    )
    .unwrap();
    let free = Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
    let b = around(0.0, 1.0, 1.0, 0.0);
    assert!(matches!(
        common_axis(&[(&left[0].0, left[0].1), (&free, b)], res()),
        Err(AxialError::NotRevolved)
    ));
}
