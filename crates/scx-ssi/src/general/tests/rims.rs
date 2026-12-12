// Written for solidcorex. Apache-2.0.
//! The sides of one NURBS patch against the other patch (row PF693): the stretches, their
//! ends, kinds and pcurves, the points, and each of the pin's limits just inside and just
//! outside. Every patch is a biquadratic Bézier patch whose sides are lines or parabolas, so
//! the ends are closed forms. Each case is asked in both orders, in place and turned.

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Contact, Surface};

use super::super::loops::Side;
use super::super::rims::{
    Bends, Kind, Rims, Stretch, are_parallel, is_even, is_long, is_near, normal, rims, sides_touch,
};
use super::{frame, mm, tpipe};
use crate::SsiError;

pub(super) const TOL: f64 = 1e-6;

pub(super) type Patch = (Surface, Extent2d);

pub(super) fn res() -> Resolution {
    Resolution::new(mm(TOL)).unwrap()
}

pub(super) fn frames() -> [Frame; 2] {
    [
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        frame([7.0, -3.0, 11.0], [1.0, 2.0, 3.0], [2.0, -1.0, 0.3]),
    ]
}

pub(super) fn place(f: &Frame, p: [f64; 3]) -> Point3 {
    f.origin() + *f.x() * p[0] + *f.y() * p[1] + *f.z() * p[2]
}

/// The biquadratic Bézier patch over `u` and `v` with control point `at(i, j)`.
pub(super) fn patch(
    f: &Frame,
    u: [f64; 2],
    v: [f64; 2],
    at: impl Fn(usize, usize) -> [f64; 3],
) -> Patch {
    let kv = |[a, b]: [f64; 2]| KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
    let points = (0..9)
        .map(|k| {
            let p = place(f, at(k / 3, k % 3));
            [p.x, p.y, p.z]
        })
        .collect();
    let n = NurbsSurface::new(kv(u), kv(v), Net::new(3, 3, points).unwrap(), None).unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap(),
    )
}

/// The control value `i` of the line from `a` to `b`.
pub(super) fn line([a, b]: [f64; 2], i: usize) -> f64 {
    [a, 0.5 * (a + b), b][i]
}

/// The flat patch over `x` and `y` at height `z`, its parameters the coordinates.
pub(super) fn floor(f: &Frame, x: [f64; 2], y: [f64; 2], z: f64) -> Patch {
    patch(f, x, y, |i, j| [line(x, i), line(y, j), z])
}

/// The upright patch over `x` and `z` at `y = 0`, its parameters the coordinates.
pub(super) fn wall(f: &Frame, x: [f64; 2], z: [f64; 2]) -> Patch {
    patch(f, x, z, |i, j| [line(x, i), 0.0, line(z, j)])
}

fn ask(a: &Patch, b: &Patch) -> Rims {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    rims(
        [&a.0, &b.0],
        [&a.1, &b.1],
        res(),
        res().zone(),
        &mut budget,
        &stop,
    )
    .unwrap()
    .unwrap()
}

/// `check` of the answer for the patches `make` gives, in place and turned and in both orders:
/// with the frame, the patches as asked, which of them is `make`'s first, and the answer.
fn each_side(
    make: impl Fn(&Frame) -> [Patch; 2],
    check: impl Fn(&Frame, [&Patch; 2], usize, &Rims),
) {
    for f in frames() {
        let [a, b] = make(&f);
        for (pair, first) in [([&a, &b], 0), ([&b, &a], 1)] {
            let r = ask(pair[0], pair[1]);
            for s in &r.stretches {
                holds(pair, s);
            }
            check(&f, pair, first, &r);
        }
    }
}

/// [`each_side`] where every side is decided.
fn each(make: impl Fn(&Frame) -> [Patch; 2], check: impl Fn(&Frame, [&Patch; 2], usize, &Rims)) {
    each_side(make, |f, pair, first, r| {
        assert!(r.undecided.is_empty(), "{:?}", r.undecided);
        check(f, pair, first, r);
    });
}

/// The pcurves' images are the curve to the reach stated, the ends are theirs, and the twin's
/// side is the pcurve's.
fn holds(pair: [&Patch; 2], s: &Stretch) {
    for k in 0..2 {
        let reach = s.reach[k].mm();
        assert!(reach <= TOL, "{reach}");
        for i in 0..=32 {
            let t = s.over.evaluate(f64::from(i) / 32.0);
            let d = (pair[k].0.point(s.pcurves[k].point(t)) - s.curve.point(t)).length();
            // The points compared are rounded; the reach is of the exact ones.
            assert!(d <= reach + 1e-13, "{d} past {reach}");
        }
        for (end, t) in s.ends.iter().zip([s.over.min(), s.over.max()]) {
            assert_eq!(end.uv[k], s.pcurves[k].point(t));
        }
    }
    if let Some((side, range)) = s.twin {
        let other = 1 - s.on.0;
        let e = &pair[other].1;
        for end in &s.ends {
            let q = end.uv[other];
            let (held, at, run) = match side {
                Side::ULow => (q.x, e.x_min(), q.y),
                Side::UHigh => (q.x, e.x_max(), q.y),
                Side::VLow => (q.y, e.y_min(), q.x),
                Side::VHigh => (q.y, e.y_max(), q.x),
            };
            assert!((held - at).abs() < 1e-12);
            assert!((run - range.min()).abs().min((run - range.max()).abs()) < 1e-12);
        }
    }
}

pub(super) fn near(p: Point3, q: Point3, tol: f64) -> bool {
    (p - q).length() <= tol
}

/// A floor and a wall with one whole side in common: one stretch, which names both sides and
/// ends at both corners.
#[test]
fn a_shared_side_is_one_stretch() {
    each(
        |f| {
            [
                floor(f, [0.0, 10.0], [0.0, 4.0], 0.0),
                wall(f, [0.0, 10.0], [0.0, 3.0]),
            ]
        },
        |f, _, _, r| {
            let [s] = &r.stretches[..] else {
                panic!("{r:?}");
            };
            assert_eq!(s.on, (0, Side::VLow));
            let (side, range) = s.twin.unwrap();
            assert_eq!(side, Side::VLow);
            assert!((range.min()).abs() < 1e-12 && (range.max() - 10.0).abs() < 1e-12);
            assert_eq!(s.kind, Kind::Crossing);
            assert!(s.ends.iter().all(|e| e.corner));
            assert!(near(s.ends[0].point, place(f, [0.0; 3]), 1e-12));
            assert!(near(s.ends[1].point, place(f, [10.0, 0.0, 0.0]), 1e-12));
            // A straight side's range is decided, not read at stations.
            // Computed, not the tolerance.
            assert!(s.reach.iter().all(|d| d.mm() < 1e-2 * TOL), "{:?}", s.reach);
            assert!(r.points.is_empty(), "{:?}", r.points);
        },
    );
}

/// A wall standing inside a floor: its foot is the stretch, with no twin.
#[test]
fn a_side_inside_the_other_patch_has_no_twin() {
    each(
        |f| {
            [
                wall(f, [2.0, 8.0], [0.0, 3.0]),
                floor(f, [0.0, 10.0], [-5.0, 5.0], 0.0),
            ]
        },
        |_, _, first, r| {
            let [s] = &r.stretches[..] else {
                panic!("{r:?}");
            };
            assert_eq!(s.on, (first, Side::VLow));
            assert!(s.twin.is_none());
            assert!(s.ends.iter().all(|e| e.corner));
            assert!(r.points.is_empty(), "{:?}", r.points);
        },
    );
}

/// A wall whose foot runs off the floor at one end: the stretch ends there where the floor
/// does, and that end is no corner of the wall.
#[test]
fn a_stretch_ends_where_the_side_leaves_the_patch() {
    each(
        |f| {
            [
                wall(f, [2.0, 13.0], [0.0, 3.0]),
                floor(f, [0.0, 10.0], [-5.0, 5.0], 0.0),
            ]
        },
        |f, _, first, r| {
            let [s] = &r.stretches[..] else {
                panic!("{r:?}");
            };
            assert_eq!(s.on, (first, Side::VLow));
            assert_eq!(s.ends.map(|e| e.corner), [true, false]);
            assert!(near(s.ends[1].point, place(f, [10.0, 0.0, 0.0]), 2.0 * TOL));
        },
    );
}

/// A wall on a parabola `y = x^2 - 1` over `-2..2`, beside a floor with `y >= 0`: its foot is
/// on the floor twice, from each corner to `x = -1` and `x = 1`.
#[test]
fn a_side_may_have_two_stretches() {
    each(
        |f| {
            [
                patch(f, [-2.0, 2.0], [0.0, 3.0], |i, j| {
                    // The blossom of `x^2 - 1` at (-2,-2), (-2,2), (2,2).
                    [
                        line([-2.0, 2.0], i),
                        [3.0, -5.0, 3.0][i],
                        line([0.0, 3.0], j),
                    ]
                }),
                floor(f, [-4.0, 4.0], [0.0, 5.0], 0.0),
            ]
        },
        |f, _, first, r| {
            let mut s: Vec<_> = r.stretches.iter().collect();
            s.sort_by(|a, b| a.over.min().total_cmp(&b.over.min()));
            let [a, b] = s[..] else {
                panic!("{r:?}");
            };
            assert_eq!([a.on, b.on], [(first, Side::VLow); 2]);
            assert_eq!(a.ends.map(|e| e.corner), [true, false]);
            assert_eq!(b.ends.map(|e| e.corner), [false, true]);
            assert!(near(a.ends[1].point, place(f, [-1.0, 0.0, 0.0]), 2.0 * TOL));
            assert!(near(b.ends[0].point, place(f, [1.0, 0.0, 0.0]), 2.0 * TOL));
        },
    );
}

/// Two floors side by side run on together past their common side, a floor and an arch
/// `z = y^2 / 2` touch along it, and a floor and a slope cross there.
#[test]
fn the_kind_is_read_from_the_normals_and_curvatures() {
    for (c, want) in [
        ([0.0, 0.0, 0.0], Kind::Coincident),
        ([0.0, 0.0, 8.0], Kind::Tangent),
        ([0.0, 2.0, 4.0], Kind::Crossing),
    ] {
        each_side(
            |f| {
                [
                    floor(f, [0.0, 10.0], [-4.0, 0.0], 0.0),
                    patch(f, [0.0, 10.0], [0.0, 4.0], |i, j| {
                        [line([0.0, 10.0], i), line([0.0, 4.0], j), c[j]]
                    }),
                ]
            },
            |_, _, first, r| {
                let [s] = &r.stretches[..] else {
                    panic!("{r:?}");
                };
                let at_first = if first == 0 { Side::VHigh } else { Side::VLow };
                assert_eq!(s.on, (0, at_first));
                assert!(s.twin.is_some());
                assert_eq!(s.kind, want);
                // An upright side that leaves the other patch's corner in its tangent plane may
                // be undecided (the curve/surface search's own limit), and says so; the common
                // side never is.
                for (k, side) in &r.undecided {
                    assert!(matches!(side, Side::ULow | Side::UHigh), "{k} {side:?}");
                    assert_ne!(want, Kind::Crossing);
                }
            },
        );
    }
}

/// A range of just over 1/100 of a side is a stretch, one of just under is a point on it.
#[test]
fn a_range_of_under_a_hundredth_is_a_point() {
    for (width, stretches) in [(0.11, 1), (0.09, 0)] {
        each(
            |f| {
                [
                    wall(f, [0.0, 10.0], [0.0, 3.0]),
                    floor(f, [4.0, 4.0 + width], [-0.5, 0.5], 0.0),
                ]
            },
            |f, _, first, r| {
                assert_eq!(r.stretches.len(), stretches, "{r:?}");
                // The floor's own sides cross the wall at the range's two ends, so the point is
                // one of those.
                let ends = [4.0, 4.0 + width].map(|x| place(f, [x, 0.0, 0.0]));
                assert_eq!(r.points.len(), 2 * (1 - stretches), "{r:?}");
                for p in &r.points {
                    assert!(ends.iter().any(|q| near(p.point, *q, 2.0 * TOL)), "{p:?}");
                }
                if stretches == 0 && first == 0 {
                    assert_eq!(r.points[0].on, (0, Side::VLow));
                }
            },
        );
    }
}

/// A wall through a floor meets it at two points of its upright sides, and a floor through a
/// wall at the points of its own; nothing is a stretch.
#[test]
fn a_side_crossing_the_patch_is_a_point() {
    each(
        |f| {
            [
                wall(f, [2.0, 8.0], [-1.0, 3.0]),
                floor(f, [0.0, 10.0], [-5.0, 5.0], 0.0),
            ]
        },
        |f, pair, first, r| {
            assert!(r.stretches.is_empty());
            let mut p: Vec<_> = r.points.iter().collect();
            p.sort_by_key(|p| p.on.1);
            let [a, b] = p[..] else {
                panic!("{r:?}");
            };
            for (p, side, x) in [(a, Side::ULow, 2.0), (b, Side::UHigh, 8.0)] {
                assert_eq!((p.on, p.contact), ((first, side), Contact::Crossing));
                assert!(!p.on_both);
                assert!(near(p.point, place(f, [x, 0.0, 0.0]), TOL));
                for (q, uv) in pair.iter().zip(p.uv) {
                    assert!(near(q.0.point(uv), p.point, TOL));
                }
            }
        },
    );
}

/// An upright patch whose foot is the parabola `z = x^2` touches the floor at one point: a
/// touching point and no stretch.
#[test]
fn a_side_touching_the_patch_is_a_point() {
    each(
        |f| {
            [
                patch(f, [-1.0, 1.0], [0.0, 1.0], |i, j| {
                    let x2 = [1.0, -1.0, 1.0][i];
                    [line([-1.0, 1.0], i), 0.0, x2 + line([0.0, 2.0], j)]
                }),
                floor(f, [-4.0, 4.0], [-5.0, 5.0], 0.0),
            ]
        },
        |f, _, first, r| {
            assert!(r.stretches.is_empty());
            let [p] = &r.points[..] else {
                panic!("{r:?}");
            };
            assert_eq!((p.on, p.contact), ((first, Side::VLow), Contact::Tangent));
            assert!(p.gap.mm() <= TOL);
            // Within the tolerance the parabola is flat over `sqrt(TOL)`.
            assert!(near(p.point, place(f, [0.0; 3]), 2.0 * TOL.sqrt()));
        },
    );
}

/// A floor lifted off a wall's foot by a little under the tolerance still has the stretch, and
/// its reach is that distance; by a little over, it has none.
#[test]
fn the_reach_is_the_distance_computed() {
    for (lift, stretches) in [(0.4 * TOL, 1), (1.01 * TOL, 0)] {
        each(
            |f| {
                [
                    wall(f, [2.0, 8.0], [0.0, 3.0]),
                    floor(f, [0.0, 10.0], [-5.0, 5.0], -lift),
                ]
            },
            |_, _, first, r| {
                assert_eq!(r.stretches.len(), stretches, "{r:?}");
                for s in &r.stretches {
                    let [this, other] = if first == 0 { [0, 1] } else { [1, 0] };
                    assert!(s.reach[this].mm() < 1e-2 * TOL);
                    assert!((s.reach[other].mm() - lift).abs() < 1e-2 * TOL);
                }
            },
        );
    }
}

/// The pin's limits, just inside and just outside.
#[test]
fn the_limits_of_a_stretch() {
    let side = Extent1d::new(2.0, 102.0).unwrap();
    let over = |len: f64| Extent1d::new(50.0, 50.0 + len).unwrap();
    assert!(is_long(&over(1.001), &side));
    assert!(!is_long(&over(0.999), &side));

    assert!(is_even(1e-7, 1.001e-9) && is_even(1.001e-9, 1e-7));
    assert!(!is_even(1e-7, 0.999e-9) && !is_even(0.999e-9, 1e-7));
    // Each distance is read as at least 1e-12.
    assert!(is_even(0.0, 0.999e-10) && is_even(0.999e-10, 0.0) && is_even(0.0, 0.0));
    assert!(!is_even(0.0, 1.001e-10) && !is_even(1.001e-10, 0.0));

    assert!(is_near(0.999 * TOL, TOL) && is_near(TOL, TOL));
    assert!(!is_near(1.001 * TOL, TOL));
}

/// The pin's limits on parallel normals and agreeing curvatures, just inside and just outside.
#[test]
fn the_limits_of_a_kind() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let tilted = |cos: f64| Vec3::new((1.0 - cos * cos).sqrt(), 0.0, cos);
    assert!(are_parallel(z, tilted(1.0 - 0.99e-4)) && are_parallel(z, -tilted(1.0 - 0.99e-4)));
    assert!(!are_parallel(z, tilted(1.0 - 1.01e-4)));

    let b = |k1: f64, k2: f64, angle: f64| Bends { k: [k1, k2], angle };
    // A cylinder of radius 1 (limit 2e-4 on the round curvature, 1e-4 on the flat one).
    let c = b(1.0, 0.0, 0.3);
    assert!(c.agrees(&b(1.0 + 1.99e-4, 0.0, 0.3)) && !c.agrees(&b(1.0 + 2.01e-4, 0.0, 0.3)));
    assert!(c.agrees(&b(1.0, 0.99e-4, 0.3)) && !c.agrees(&b(1.0, 1.01e-4, 0.3)));
    // The directions: cos of the angle between them past 1 - 1e-4, either way round.
    let turn = |x: f64| fmath::acos(1.0 - x);
    assert!(c.agrees(&b(1.0, 0.0, 0.3 + turn(0.99e-4))));
    assert!(!c.agrees(&b(1.0, 0.0, 0.3 + turn(1.01e-4))));
    assert!(c.agrees(&b(1.0, 0.0, 0.3 + core::f64::consts::PI)));
    // Where both bend the same every way there is no direction to compare.
    let s = b(1.0, 1.0, 0.0);
    assert!(s.agrees(&b(1.0 + 1.99e-4, 1.0 + 1.99e-4, 1.0)));
    assert!(!s.agrees(&b(1.0 + 2.01e-4, 1.0 + 2.01e-4, 1.0)));
    assert!(!s.agrees(&c) && !c.agrees(&s));
}

/// Anything but two NURBS patches has no answer, and the budget and the stop end the call.
#[test]
fn only_two_nurbs_patches_have_an_answer() {
    let f = &frames()[0];
    let (a, b) = (
        floor(f, [0.0, 10.0], [0.0, 4.0], 0.0),
        wall(f, [0.0, 10.0], [0.0, 3.0]),
    );
    let [(pipe, pe), _] = tpipe();
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let out = rims(
        [&a.0, &pipe],
        [&a.1, &pe],
        res(),
        res().zone(),
        &mut budget,
        &stop,
    )
    .unwrap();
    assert!(out.is_none());
    let mut none = Budget::new(0);
    let out = rims(
        [&a.0, &b.0],
        [&a.1, &b.1],
        res(),
        res().zone(),
        &mut none,
        &stop,
    );
    assert!(matches!(out, Err(SsiError::Budget(_))), "{out:?}");
    stop.set();
    let out = rims(
        [&a.0, &b.0],
        [&a.1, &b.1],
        res(),
        res().zone(),
        &mut budget,
        &stop,
    );
    assert!(matches!(out, Err(SsiError::Stopped)), "{out:?}");
}

/// A half-turn sheet closed on itself along `x = 10`: where a wall's whole side lies on the
/// seam, a low side takes the low end of the closed parameter and a high side the high one.
#[test]
fn a_side_on_a_seam_takes_the_end_of_its_own_side() {
    // A closed loop of four parabolas in (x, z) about (9, 0), seam at (10, 0), swept along y.
    let ring = |f: &Frame| {
        let loop_ = [
            [10.0, 0.0],
            [10.0, 1.0],
            [9.0, 1.0],
            [8.0, 1.0],
            [8.0, 0.0],
            [8.0, -1.0],
            [9.0, -1.0],
            [10.0, -1.0],
            [10.0, 0.0],
        ];
        let ku = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let kv = vec![0.0, 0.0, 0.0, 4.0, 4.0, 4.0];
        let points = (0..27)
            .map(|k| {
                let [x, z] = loop_[k / 3];
                let p = place(f, [x, line([0.0, 4.0], k % 3), z]);
                [p.x, p.y, p.z]
            })
            .collect();
        let n = NurbsSurface::new(
            KnotVector::new(2, ku).unwrap(),
            KnotVector::new(2, kv).unwrap(),
            Net::new(9, 3, points).unwrap(),
            None,
        )
        .unwrap();
        (
            Surface::Nurbs(Arc::new(n)),
            Extent2d::from_bounds(0.0, 0.0, 4.0, 4.0).unwrap(),
        )
    };
    for f in frames() {
        for (x, side, at) in [
            ([10.0, 20.0], Side::ULow, 0.0),
            ([11.0, 10.0], Side::UHigh, 4.0),
        ] {
            let sheet = patch(&f, [0.0, 1.0], [0.0, 4.0], |i, j| {
                [line(x, i), line([0.0, 4.0], j), 0.0]
            });
            let ring = ring(&f);
            let r = ask(&sheet, &ring);
            let [s] = &r.stretches[..] else {
                panic!("{r:?}");
            };
            holds([&sheet, &ring], s);
            assert_eq!(s.on, (0, side));
            assert_eq!(
                s.twin.unwrap().0,
                if at == 0.0 { Side::ULow } else { Side::UHigh }
            );
            let Curve2::Line(l) = &s.pcurves[1] else {
                panic!("{s:?}");
            };
            assert_eq!(l.point(2.0), Point2::new(at, 2.0));
        }
    }
}

/// A floor of two quadratic spans in `y` over `x` and `y` in [0, 10] x [0, 4], and a sheet over
/// `x` in [0, 10] whose side `v = 0` is the floor's side `y = 0`. The sheet goes down from that
/// side, turns under it, and comes back up through it at `v = 2`, its second knot, only at
/// `x = 5`: its height is raised by `(x - 5) / 5` past the first span. The section at `v = 2`
/// runs along `y = z`, so the sheet crosses the floor along `y = (5 - x) / 5` from `(5, 0, 0)`
/// to `(0, 1, 0)`.
pub(super) fn fold(f: &Frame) -> [Patch; 2] {
    let kv = |n: usize, k: &[f64]| KnotVector::new(n, k.to_vec()).unwrap();
    let floor_y = [0.0, 1.0, 3.0, 4.0];
    let points = [0.0, 10.0]
        .iter()
        .flat_map(|&x| floor_y.iter().map(move |&y| place(f, [x, y, 0.0])))
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let net = Net::new(2, 4, points).unwrap();
    let floor = NurbsSurface::new(
        kv(1, &[0.0, 0.0, 10.0, 10.0]),
        kv(2, &[0.0, 0.0, 0.0, 2.0, 4.0, 4.0, 4.0]),
        net,
        None,
    )
    .unwrap();
    let section = [
        [0.0, 0.0],
        [0.0, -1.0],
        [-1.0, -1.0],
        [1.0, 1.0],
        [2.0, 2.0],
    ];
    let lift = [0.0, 0.0, 1.0, 1.0, 1.0];
    let points = [0.0, 10.0]
        .iter()
        .flat_map(|&x| {
            section
                .iter()
                .zip(lift)
                .map(move |(&[y, z], l)| place(f, [x, y, z + l * (x - 5.0) / 5.0]))
        })
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let net = Net::new(2, 5, points).unwrap();
    let sheet = NurbsSurface::new(
        kv(1, &[0.0, 0.0, 10.0, 10.0]),
        kv(2, &[0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]),
        net,
        None,
    )
    .unwrap();
    [
        (
            Surface::Nurbs(Arc::new(floor)),
            Extent2d::from_bounds(0.0, 0.0, 10.0, 4.0).unwrap(),
        ),
        (
            Surface::Nurbs(Arc::new(sheet)),
            Extent2d::from_bounds(0.0, 0.0, 10.0, 3.0).unwrap(),
        ),
    ]
}

/// Where a sheet folds back through the side it shares with the other patch, the point there
/// is found apart from the stretch (the pin's short range at the side's start, row PF1053):
/// on the side in space, but at the fold's parameters on the sheet.
#[test]
fn a_sheet_that_folds_back_through_a_shared_side_meets_it_at_a_point() {
    each(fold, |f, _, first, r| {
        let [s] = &r.stretches[..] else {
            panic!("{:?}", r.stretches);
        };
        assert!(s.twin.is_some(), "{s:?}");
        let sheet = 1 - first;
        let at = place(f, [5.0, 0.0, 0.0]);
        let folds: Vec<_> = r.points.iter().filter(|p| near(p.point, at, TOL)).collect();
        let [p] = &folds[..] else {
            panic!("{:?}", r.points);
        };
        let uv = p.uv[sheet];
        assert!(
            (uv.x - 5.0).abs() < 1e-6 && (uv.y - 2.0).abs() < 1e-6,
            "{p:?}"
        );
    });
}

/// A fan whose side `u = 0` is one point (a pole, as a weld bead's root end at a part's corner
/// vertex), resting with that pole on a floor's side and rising off the floor everywhere else
/// (row PF3007): no rim stretch, proved by `sides_touch` from the pole side's control points
/// ([`rims`] reads no stretch on a point side), though the fan has no normal along its pole
/// side, so its pieces there have no normal cone and are never decided by their angle.
#[test]
fn a_pole_on_the_other_patch_s_side_holds_no_rim_stretch() {
    let (a, b) = ([-1.0, -1.0, 1.0], [1.0, -1.0, 1.0]);
    for f in &frames() {
        let fan = patch(f, [0.0, 1.0], [0.0, 1.0], |i, j| {
            let (u, v) = (line([0.0, 1.0], i), line([0.0, 1.0], j));
            [0, 1, 2].map(|k| u * ((1.0 - v) * a[k] + v * b[k]))
        });
        let floor = floor(f, [-2.0, 2.0], [-2.0, 0.0], 0.0);
        assert!(normal(&fan.0, Point2::new(0.0, 0.5)).is_none());
        assert!(normal(&fan.0, Point2::new(0.5, 0.5)).is_some());
        let touch = |p: &Patch, q: &Patch| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            sides_touch([&p.0, &q.0], [&p.1, &q.1], TOL, &mut budget, &stop)
                .unwrap()
                .is_some()
        };
        assert!(!touch(&fan, &floor));
        assert!(!touch(&floor, &fan));
    }
}

/// A floor and a sheet that share the floor's side `y = 0`, the sheet leaving it tangent at
/// `x = 0` and at a slant past it: only the shared sides may hold a rim stretch with a touch
/// (row PF3007), so `sides_touch` names them and no other, in either order.
#[test]
fn only_the_sides_that_may_hold_a_rim_stretch_are_named() {
    for f in &frames() {
        let floor = floor(f, [0.0, 10.0], [0.0, 4.0], 0.0);
        let h = [0.0, 1.0, 1.0];
        let sheet = patch(f, [0.0, 10.0], [0.0, 1.0], |i, j| {
            let k = [0.0, 1.0, 2.0][j];
            [line([0.0, 10.0], i), -k, k * h[i]]
        });
        for (p, q) in [(&floor, &sheet), (&sheet, &floor)] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let on = sides_touch([&p.0, &q.0], [&p.1, &q.1], TOL, &mut budget, &stop).unwrap();
            // [`SIDES`]' order: ULow, VLow, UHigh, VHigh.
            let v_low = [false, true, false, false];
            assert_eq!(on, Some([v_low, v_low]));
        }
    }
}

/// A bilinear floor whose straight side runs along a biquadratic wall's straight foot and on
/// past its corner: the side is read as the line it is, so its stretch along the foot is
/// decided before any search (row PF3007, the pin's line intersector; pf87's block edge on
/// the loft's top side).
#[test]
fn a_straight_side_along_a_straight_rim_is_decided() {
    for f in &frames() {
        let flat = bilinear(f, [-4.0, 14.0], [0.0, 4.0]);
        let wall = wall(f, [0.0, 10.0], [0.0, 3.0]);
        for pair in [[&flat, &wall], [&wall, &flat]] {
            let r = ask(pair[0], pair[1]);
            assert!(r.undecided.is_empty(), "{:?}", r.undecided);
            let [s] = &r.stretches[..] else {
                panic!("{r:?}");
            };
            assert_eq!(s.on.1, Side::VLow);
        }
    }
}

/// The flat bilinear patch over `x` and `y` at `z = 0`: degree 1 both ways, its sides
/// two-point lines.
fn bilinear(f: &Frame, x: [f64; 2], y: [f64; 2]) -> Patch {
    let kv = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let points = (0..4)
        .map(|k| {
            let p = place(f, [x[k / 2], y[k % 2], 0.0]);
            [p.x, p.y, p.z]
        })
        .collect();
    let n = NurbsSurface::new(kv(x), kv(y), Net::new(2, 2, points).unwrap(), None).unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(x[0], y[0], x[1], y[1]).unwrap(),
    )
}
