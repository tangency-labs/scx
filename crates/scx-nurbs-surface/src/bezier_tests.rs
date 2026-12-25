// Written for solidcorex. Apache-2.0.
//! A net cut to a part of its domain in floating point, against the net's own points there (row
//! PF7608, its review).

use scx_num::extent2d::Extent2d;
use scx_nurbs::KnotVector;

use crate::bezier::{patches, patches_within, restriction_error};
use crate::hull::Hull;
use crate::{Net, NurbsSurface};

/// 2^k.
fn two(k: i32) -> f64 {
    scx_num::fmath::powi(2.0, k)
}

/// The bilinear net on `u` in -1..1, `v` in 0..1, whose `x` runs from 2^40 down to 0; one far
/// point is raised, so that it is not planar.
fn far_net() -> NurbsSurface<3> {
    let kv = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let far = two(40);
    let points = vec![
        [far, 0.0, 0.0],
        [far, 1.0, far],
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    NurbsSurface::new(
        kv(-1.0, 1.0),
        kv(0.0, 1.0),
        Net::new(2, 2, points).unwrap(),
        None,
    )
    .unwrap()
}

fn most_x(hulls: &[Hull]) -> f64 {
    let xs = hulls
        .iter()
        .flat_map(|h| h.points().iter().map(|p| p[0].hi));
    xs.fold(f64::NEG_INFINITY, f64::max)
}

/// The part from `u = 1 - 2^-35 - 2^-53` begins at `x = 16 + 2^-14`: its fraction of the net,
/// `2^-36 + 2^-54`, is lost where `u + 1` is rounded first, and the restriction begins at 16. The
/// patches cut from the net's own points reach the true end, and the restriction's error is
/// proved no less than what it lost, and little more.
#[test]
fn a_sliver_of_a_net_is_cut_at_its_own_end() {
    let n = far_net();
    let uv = Extent2d::from_bounds(1.0 - two(-35) - two(-53), 0.0, 1.0, 1.0).unwrap();
    let end = 16.0 + two(-14);
    let hulls = |ps: Vec<crate::bezier::Patch>| -> Vec<Hull> {
        ps.iter().map(|p| Hull::of(p, 0.0).unwrap()).collect()
    };
    let part = n.restrict(&uv).unwrap();
    assert!(
        most_x(&hulls(patches(&part))) < 16.0 + two(-15),
        "nothing lost"
    );
    let reach = most_x(&hulls(patches_within(&n, &uv).unwrap()));
    assert!(reach >= end && reach < end + 1e-9, "{reach}");
    let off = restriction_error(&n, &uv, &part).unwrap();
    // It lost 2^-14 of `x`, and as much of `z` at the raised point.
    assert!(off >= two(-14) && off < 2.0 * two(-14), "{off}");
}

/// An ordinary part, over whole spans and parts of them, plain and rational: the error is
/// rounding, and holds the distance at every place tried. A part of another extent has none.
#[test]
fn a_restriction_lies_within_its_proved_error() {
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let (x, y) = (f64::from(i), f64::from(j));
            points.push([10.0 * x, 7.0 * y + x, (x - 1.5) * (y - 1.0)]);
        }
    }
    let weights = (0..16).map(|k| 1.0 + 0.25 * f64::from(k % 3)).collect();
    for w in [None, Some(Net::new(4, 4, weights).unwrap())] {
        let net = Net::new(4, 4, points.clone()).unwrap();
        let n = NurbsSurface::new(kv.clone(), kv.clone(), net, w).unwrap();
        for [a, b, c, d] in [[0.1, 0.9, 0.0, 0.4], [0.4, 0.7, 0.3, 1.0]] {
            let uv = Extent2d::from_bounds(a, c, b, d).unwrap();
            let part = n.restrict(&uv).unwrap();
            let off = restriction_error(&n, &uv, &part).unwrap();
            assert!(off < 1e-12, "{off}");
            let other = Extent2d::from_bounds(a, c, b, 0.5 * (c + d)).unwrap();
            assert!(restriction_error(&n, &other, &part).is_none());
        }
        let past = Extent2d::from_bounds(0.5, 0.0, 1.5, 1.0).unwrap();
        assert!(patches_within(&n, &past).is_none());
    }
}
