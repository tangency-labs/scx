// Written for solidcorex. Apache-2.0.
//! Row PF7639: one net that crosses itself, asked against itself over two extents. The curve lies
//! on both cells, and every point of it has two places on the whole net.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::{Traced, intersect};

/// A hook, the cubic (0, 0), (15, 0), (4, 12), (4, 6) in x, y over `u` in `0..1`, run on straight
/// down x = 4 to y = -4 over `1..2`, 20 tall over `v` in `0..1`. The straight part crosses the
/// hook's start. With a `bend`, that part's inner controls stand so far off x = 4, and no cell is
/// flat.
fn hook(bend: f64) -> Surface {
    let line = |t: f64| [4.0 + if t < 1.0 { bend } else { 0.0 }, 6.0 - 10.0 * t];
    let c = [
        [0.0, 0.0],
        [15.0, 0.0],
        [4.0, 12.0],
        [4.0, 6.0],
        line(1.0 / 3.0),
        line(2.0 / 3.0),
        line(1.0),
    ];
    let points = c
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 20.0]])
        .collect();
    let ku = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
    let ku = KnotVector::new(3, ku).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(7, 2, points).unwrap();
    Surface::from(NurbsSurface::new(ku, kv, net, None).unwrap())
}

fn over(u: [f64; 2], v: [f64; 2]) -> Extent2d {
    Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap()
}

fn ask(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> Traced {
    let (mut budget, stop) = (Budget::new(400_000), Stop::new());
    intersect(
        a,
        ae,
        b,
        be,
        [Accuracy::ZERO; 2],
        Resolution::default(),
        Length::from_mm(1e-6),
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
}

/// The hook's first half against its straight run: one upright line at x = 4, as tall as the
/// extents share, each pcurve in its own cell. Either order, and the same with the two cells cut
/// out as patches of their own. A bent run crosses as well, along an upright line on both cells.
#[test]
fn a_net_that_crosses_itself_meets_itself_between_two_extents() {
    let flat = hook(0.0);
    let bent = hook(0.5);
    // x(u) = 45 u (1-u)^2 + 12 u^2 (1-u) + 4 u^3 = 4, y(u) = 36 u^2 (1-u) + 6 u^3
    let x = |u: f64| 45.0 * u * (1.0 - u) * (1.0 - u) + 12.0 * u * u * (1.0 - u) + 4.0 * u * u * u;
    let (mut lo, mut hi) = (0.0, 0.2);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if x(m) < 4.0 { lo = m } else { hi = m }
    }
    let y = 36.0 * lo * lo * (1.0 - lo) + 6.0 * lo * lo * lo;
    let mut wrong = Vec::new();
    for (s, first, last) in [
        (&flat, [0.0, 0.5], [1.0, 2.0]),
        (&flat, [0.0, 0.5], [1.2, 1.9]),
        (&bent, [0.0, 0.5], [1.0, 2.0]),
    ] {
        let straight = *s == flat;
        let cut = |e: &Extent2d| Surface::from(s.to_nurbs(e).unwrap());
        for vs in [[0.0, 0.5], [0.0, 1.0], [0.25, 0.75]] {
            let (ea, eb) = (over(first, vs), over(last, vs));
            for swapped in [false, true] {
                let (ea, eb) = if swapped { (eb, ea) } else { (ea, eb) };
                for own in [false, true] {
                    let t = if own {
                        ask(&cut(&ea), &ea, &cut(&eb), &eb)
                    } else {
                        ask(s, &ea, s, &eb)
                    };
                    let tag = (straight, last, vs, swapped, own);
                    if t.branches.len() != 1 || !t.touches.is_empty() || !t.coincident.is_empty() {
                        wrong.push(format!("{tag:?}: {} branches", t.branches.len()));
                        continue;
                    }
                    let br = &t.branches[0];
                    let d = br.curve.domain();
                    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
                    for k in 0..=20 {
                        let at = d.min() + d.length() * f64::from(k) / 20.0;
                        let p = br.curve.point(at, scx_nurbs::Approach::Above).unwrap();
                        (low, high) = (low.min(p[2]), high.max(p[2]));
                        let on = [(0, ea), (1, eb)].iter().all(|&(k, e)| {
                            let q = br.pcurves[k].point(at);
                            let off = s.point(q).distance(Point3::new(p[0], p[1], p[2]));
                            e.contains_point(q, 1e-9) && off <= 1e-6
                        });
                        if (straight && fmath::hypot(p[0] - 4.0, p[1] - y) > 1e-6) || !on {
                            wrong.push(format!("{tag:?}: off at {p:?}"));
                        }
                    }
                    if (low - 20.0 * vs[0]).abs() > 1e-6 || (high - 20.0 * vs[1]).abs() > 1e-6 {
                        wrong.push(format!("{tag:?}: from {low} to {high}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Two cells of the hook that do not meet share nothing.
#[test]
fn cells_of_a_net_that_do_not_meet_share_nothing() {
    let s = hook(0.0);
    let t = ask(
        &s,
        &over([0.3, 0.5], [0.0, 1.0]),
        &s,
        &over([1.2, 1.9], [0.0, 1.0]),
    );
    assert!(t.is_empty(), "{t:?}");
}
