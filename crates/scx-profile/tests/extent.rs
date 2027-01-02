// Written for solidcorex. Apache-2.0.
//! The reach of curves along a direction ([`Seg2::max_along`], [`Loop2::extent_along`]) near the
//! end of a double's range. The pin's own cases are in scx-planar's `tests/profile_extent.rs`.

#![allow(clippy::unwrap_used)]

use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_profile::{Bezier, Loop2, ProfileError, Seg2};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The curves from `(x, 0)` up to `y = 7.5` (the conic's 5) and back, every `x` the same.
fn bumps(x: f64) -> [(Seg2, f64); 3] {
    let c = [p(x, 0.0), p(x, 10.0), p(x, 10.0), p(x, 0.0)];
    let [p0, p1, p2, p3] = c;
    let conic = Seg2::Conic {
        a: p0,
        apex: p1,
        b: p3,
        w: 1.0,
    };
    [
        (Seg2::Cubic { p0, p1, p2, p3 }, 7.5),
        (Seg2::Bezier(Bezier::new(&c).unwrap()), 7.5),
        (conic, 5.0),
    ]
}

/// Halving adds two control points, which past half the greatest double is no finite number. The
/// reach of such a curve is refused, also along the other axis, and not told without its middle.
#[test]
fn a_reach_whose_halving_leaves_the_range_is_refused() {
    for x in [0.9e308, 1.7e308, -0.9e308, -1.7e308] {
        for (seg, _) in bumps(x) {
            let got = seg.max_along(UnitVec2::Y, 1e-9);
            assert_eq!(got, Err(ProfileError::Malformed), "{seg:?}");
            let round = Loop2 { segs: vec![seg] };
            let got = round.extent_along(UnitVec2::Y, 1e-9);
            assert_eq!(got, Err(ProfileError::Malformed), "{seg:?}");
        }
    }
    // the middle stands at -1.175e308, above both ends
    let low = Seg2::Cubic {
        p0: p(-1.7e308, 0.0),
        p1: p(-1e308, 0.0),
        p2: p(-1e308, 0.0),
        p3: p(-1.7e308, 0.0),
    };
    assert_eq!(
        low.max_along(UnitVec2::X, 1e290),
        Err(ProfileError::Malformed)
    );
}

/// Where every sum is finite the reach is told, however far out the curve lies, and so is one
/// whose other end lies further back along the direction than a double can say.
#[test]
fn a_far_curve_keeps_its_reach() {
    for x in [0.0, 1e300, 0.8e308, -0.8e308] {
        for (seg, top) in bumps(x) {
            let got = seg.max_along(UnitVec2::Y, 1e-9).unwrap();
            assert!((got - top).abs() <= 1e-9, "{got} {seg:?}");
        }
    }
    let far = Seg2::Bezier(Bezier::new(&[p(-1.7e308, -1.7e308), p(0.0, 0.0)]).unwrap());
    let diagonal = Vec2::new(1.0, 1.0).normalized().unwrap();
    assert_eq!(far.max_along(diagonal, 1e-9), Ok(0.0));
}
