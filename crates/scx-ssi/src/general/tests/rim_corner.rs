// Written for solidcorex. Apache-2.0.
//! A sphere octant against the plane through its centre that holds one of its sides (row
//! PF2528, from 22186's free caps: the R2 round's housing, cut through its openings, asks the
//! octant at a corner of the outer shell against the opening's wall). The octant is read from
//! `pf2528_octant.txt` (the form [`super::node_join::wall`] reads, a rational net): radius 6
//! about `(-11, 35, 48)`, its `v = 0` side the pole `(-11, 41, 48)`, its `u = 0` side the
//! quarter circle from the pole to `(-11, 35, 54)` in the plane `x = -11`. The plane's frame,
//! the boxes and the accuracies are the ask's.
//!
//! Truth: the plane holds the centre, so it meets the sphere in the great circle
//! `x = -11`, `|p - c| = 6`; over the octant that is its `u = 0` side, from the pole to
//! `(-11, 35, 54)`. The plane's box ends at `z = 48` (its frame's `v = z - 11` up to 37) and
//! at `y = 41` (`u = 41 - y` from 0), so within both boxes the two surfaces meet only at the
//! pole, a corner of both. There the field is a saddle within its rounding: the node squares
//! at the octant's `(0, 0)` corner read no crossing, and no square beside them holds an arc.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::super::{Traced, intersect};
use super::node_join::wall;
use crate::SsiError;

/// The ask as the round makes it.
fn ask() -> Result<Traced, SsiError> {
    let a = wall(include_str!("pf2528_octant.txt"));
    let frame = Frame::from_axes(
        Point3::new(-11.0, 41.0, 11.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .unwrap_or_else(|e| panic!("frame: {e:?}"));
    let b = Surface::Plane(Plane::new(frame));
    let ae = Extent2d::from_bounds(
        9.531_061_417_179_105e-11,
        0.0,
        0.999_999_999_904_689_4,
        0.999_999_999_864_418_9,
    );
    let be = Extent2d::from_bounds(
        3.097_932_020_187_350_4e-7,
        2.000_000_013_436_596_7,
        51.999_999_986_563_43,
        36.999_999_690_206_81,
    );
    let (Some(ae), Some(be)) = (ae, be) else {
        panic!("the boxes")
    };
    let acc = |mm: f64| Accuracy::new(Length::from_mm(mm)).unwrap_or_else(|| panic!("accuracy"));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    intersect(
        &a,
        &ae,
        &b,
        &be,
        [acc(4.030_979_301_017_202_4e-5), acc(4e-5)],
        Resolution::DEFAULT,
        Length::from_mm(2.519_362_075_126_171e-6),
        &mut budget,
        &stop,
    )
}

/// Row PF2528: the node group at the pole corner reads no crossing and no square beside it
/// holds an arc, so its branches leave by the rim within its box: the pin's crossing with no
/// ends (`trace2d::crossing`), dropped. The ask answers no branch and no node; a touch, if
/// any, is the pole.
#[test]
fn a_node_group_on_a_rim_corner_with_nothing_beside_it_is_dropped() {
    let t = ask().unwrap_or_else(|e| panic!("refused: {e:?}"));
    assert!(t.branches.is_empty() && t.nodes.is_empty(), "{t:?}");
    let pole = Point3::new(-11.0, 41.0, 48.0);
    for touch in &t.touches {
        assert!(touch.point.distance(pole) <= 1e-6, "{touch:?}");
    }
}
