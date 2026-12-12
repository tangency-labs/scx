// Written for solidcorex. Apache-2.0.
//! SolidCraft's `a_square_places_points_inside_outside_and_on_it`
//! (`crates/kernel-solidcore/src/backend/regions.rs`, PF3018 batch B30), restated on
//! [`Region::classify`]: a point in a 4 mm square's material is inside, one past it outside,
//! one on its side on the boundary, and a point at infinity is refused.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Place, PlanarError, Region, Segment};

fn p(q: [f64; 2]) -> Point2 {
    Point2::new(q[0], q[1])
}

fn square() -> Region {
    let c = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
    let segs = (0..4)
        .map(|i| Segment::line(p(c[i]), p(c[(i + 1) % 4])))
        .collect();
    Region::new(
        segs,
        Vec::new(),
        Resolution::new(Length::from_mm(1e-6)).unwrap(),
    )
    .unwrap()
}

#[test]
fn a_square_places_points_inside_outside_and_on_it() {
    let r = square();
    assert_eq!(r.classify(p([1.0, 1.0])), Ok(Place::Inside));
    assert_eq!(r.classify(p([5.0, 1.0])), Ok(Place::Outside));
    assert_eq!(r.classify(p([4.0, 2.0])), Ok(Place::Boundary));
}

/// The last line of SolidCraft's test: the pin refuses a point that is not finite.
#[test]
fn a_point_at_infinity_is_refused() {
    for bad in [
        [f64::INFINITY, 0.0],
        [1.0, f64::NEG_INFINITY],
        [f64::NAN, 1.0],
        [1.0, f64::NAN],
    ] {
        assert_eq!(
            square().classify(p(bad)),
            Err(PlanarError::PointNotFinite),
            "{bad:?}"
        );
    }
}
