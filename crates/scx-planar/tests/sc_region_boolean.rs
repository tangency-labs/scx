// Written for solidcorex. Apache-2.0.
//! SolidCraft's `crates/kernel-solidcore/src/backend/regions.rs` test (PF3018 batch B8): its
//! region Boolean is the pin's `planar_regions_boolean`, here [`boolean`].

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Region, RegionOp, Segment, boolean};

/// The square of side `s` with its low corner at `(x, y)`.
fn square(x: f64, y: f64, s: f64, res: Resolution) -> Region {
    let c = [
        Point2::new(x, y),
        Point2::new(x + s, y),
        Point2::new(x + s, y + s),
        Point2::new(x, y + s),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    Region::new(segs, vec![], res).unwrap()
}

/// `square_booleans_have_the_areas_of_their_overlap`: two 4 by 4 squares overlapping in a 2 by
/// 2 corner: their union, difference and common part have areas 28, 12 and 4 exactly; a square
/// apart cuts nothing; a tolerance that is not a number is no resolution.
#[test]
fn square_booleans_have_the_areas_of_their_overlap() {
    let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
    let (a, b) = (square(0.0, 0.0, 4.0, res), square(2.0, 2.0, 4.0, res));
    let total = |op: RegionOp, b: &Region| -> f64 {
        boolean(&[&a], &[b], op, res, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .iter()
            .map(|p| p.region.area())
            .sum()
    };
    for (op, want) in [
        (RegionOp::Union, 28.0),
        (RegionOp::Subtract, 12.0),
        (RegionOp::Intersect, 4.0),
    ] {
        let got = total(op, &b);
        assert!((got - want).abs() < 1e-12, "{op:?}: {got} vs {want}");
    }
    let apart = total(RegionOp::Subtract, &square(10.0, 0.0, 1.0, res));
    assert!((apart - 16.0).abs() < 1e-12, "{apart}");
    assert!(Resolution::new(Length::from_mm(f64::NAN)).is_none());
}
