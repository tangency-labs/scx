// Written for solidcorex. Apache-2.0.
//! How far the faces of one end are shown to lean out past it.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::{Leaning, Past, placed, reach_over};

/// The net of degree 1 both ways over the unit square with the inner knots `us` and `vs` and the poles `at`.
fn net(us: &[f64], vs: &[f64], at: impl Fn(f64, f64) -> [f64; 3]) -> Surface {
    let lines = |x: &[f64]| [&[0.0], x, &[1.0]].concat();
    let knots = |x: &[f64]| {
        let all = [&[0.0, 0.0], x, &[1.0, 1.0]].concat();
        KnotVector::new(1, all).unwrap()
    };
    let (u, v) = (lines(us), lines(vs));
    let poles = u.iter().flat_map(|u| v.iter().map(|v| at(*u, *v)));
    let poles = Net::new(u.len(), v.len(), poles.collect()).unwrap();
    let net = NurbsSurface::new(knots(us), knots(vs), poles, None).unwrap();
    Surface::Nurbs(Arc::new(net))
}

fn unit() -> Extent2d {
    Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
}

/// Whether `faces` at an end along +X are shown to lean out by no more than `held` together, and the work.
fn within(faces: &[&Surface], held: f64) -> (bool, u64) {
    let past = Past {
        du: Vec3::X,
        faces: (faces.iter())
            .map(|s| Leaning {
                s,
                trim: None,
                uv: unit(),
                way: Vec3::X,
            })
            .collect(),
    };
    let mut budget = Budget::unlimited();
    let shown = past.within(held, &mut budget, &Stop::new()).unwrap();
    (shown, budget.used())
}

/// Two faces one behind the other over a part below them. Each climbs 4, falls 1 and climbs 4 (in
/// `unit`), 7 in all, so together they rise 14 (t2's 1310X): each by itself is within 8 and the two are not.
#[test]
fn two_faces_of_one_end_are_added_up() {
    for unit in [1e-6, 0.5e-6] {
        let face = |i: f64| {
            net(&[0.25, 0.75], &[], |u, v| {
                let y = if u == 0.25 {
                    4.0
                } else if u == 0.75 {
                    3.0
                } else {
                    7.0 * u
                };
                [i + u, unit * (7.0 * i + y), 1.0 - v]
            })
        };
        let (one, two) = (face(0.0), face(1.0));
        let shown = |faces: &[&Surface], of: f64| within(faces, of * unit).0;
        assert!(shown(&[&one], 8.001) && shown(&[&two], 8.001), "{unit}");
        assert!(!shown(&[&one, &two], 14.0), "{unit}");
        assert!(shown(&[&one, &two], 16.001), "{unit}");
    }
}

/// A piece 1e-5 long along the edge is never read as shorter, 2^37 from the origin too, where a
/// coordinate's own step is 3e-5; and no place is told there.
#[test]
fn a_reach_is_not_lost_far_from_the_origin() {
    for far in [0.0, 137_438_953_472.0] {
        let s = net(&[], &[], |u, v| [far + u, u, 1.0 - v]);
        let r = Extent2d::from_bounds(0.0, 0.0, 1e-5, 1.0).unwrap();
        let reach = reach_over(&s, r, Vec3::X).unwrap();
        assert!(reach >= 1e-5, "{far}: {reach}");
        assert!(far > 0.0 || reach < 1.001e-5, "{reach}");
        assert_eq!(placed(far, 1e-5), far == 0.0);
    }
}

/// A net of more knot rectangles than an end may be cut into is turned down before one is read,
/// even where every one of them faces out.
#[test]
fn a_net_of_too_many_rectangles_is_not_read() {
    let square = |n: u32| {
        let inner: Vec<f64> = (1..n).map(|k| f64::from(k) / f64::from(n)).collect();
        net(&inner, &inner, |u, v| [0.0, u, v])
    };
    assert_eq!(within(&[&square(16)], 1e-9), (true, 256));
    assert_eq!(within(&[&square(17)], 1e-9), (false, 0));
    // nor two nets that pass it together
    let half = square(12);
    assert_eq!(within(&[&half], 1e-9), (true, 144));
    assert_eq!(within(&[&half, &half], 1e-9), (false, 0));
}
