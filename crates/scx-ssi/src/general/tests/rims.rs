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
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cone, Contact, CurveSurfaceHit, Cylinder, Surface};

use super::super::compact::compacted;
use super::super::loops::Side;
use super::super::march::Rule;
use super::super::restated::restated;
use super::super::rim_curves::{crossing_reach, only_stretch, strip_foot};
use super::super::rims::{
    Bends, Kind, Rims, Stretch, are_parallel, is_long, is_near, normal, rims, sides_touch,
};
use super::super::{CurveBound, SideReach, Traced, Withheld};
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
    ask_by(a, b, Rule::CERTIFIED)
}

fn ask_by(a: &Patch, b: &Patch, rule: Rule) -> Rims {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    rims(
        [&a.0, &b.0],
        [&a.1, &b.1],
        res(),
        res().zone(),
        rule,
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

/// [`each_side`]'s patches and orders, asked by `rule`.
fn each_by(
    rule: Rule,
    make: impl Fn(&Frame) -> [Patch; 2],
    check: impl Fn([&Patch; 2], usize, &Rims),
) {
    for f in frames() {
        let [a, b] = make(&f);
        for (pair, first) in [([&a, &b], 0), ([&b, &a], 1)] {
            check(pair, first, &ask_by(pair[0], pair[1], rule));
        }
    }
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

/// The same with the wall running one to nine floor lengths past the floor's end (row
/// `PF6275`): the pieces of its side are then read by either form of the floor net's sums,
/// the plain one near the floor and the one about its end entry past the first length.
#[test]
fn a_stretch_ends_where_the_side_leaves_the_patch_however_far_it_runs_on() {
    for to in [20.0, 31.0, 40.0, 57.0, 100.0] {
        each(
            |f| {
                [
                    wall(f, [2.0, to], [0.0, 3.0]),
                    floor(f, [0.0, 10.0], [-5.0, 5.0], 0.0),
                ]
            },
            |f, _, first, r| {
                let [s] = &r.stretches[..] else {
                    panic!("{to}: {r:?}");
                };
                assert_eq!(s.on, (first, Side::VLow));
                assert_eq!(s.ends.map(|e| e.corner), [true, false]);
                assert!(near(s.ends[1].point, place(f, [10.0, 0.0, 0.0]), 2.0 * TOL));
            },
        );
    }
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

/// The hundredth is read on where the side leaves the other patch, not on where the search's
/// range of it ends (row PF2812). A range that runs off the floor's two sides may be read a
/// 64th past the tolerance beyond each, and is cut back to them first: a tenth of the
/// tolerance over or under the hundredth decides it.
#[test]
fn a_range_a_tenth_of_a_tolerance_from_a_hundredth_is_read_by_its_own_length() {
    for (past, stretches) in [(-0.1, 0), (0.1, 1)] {
        let width = 0.1 + past * TOL;
        each(
            |f| {
                [
                    wall(f, [0.0, 10.0], [0.0, 3.0]),
                    floor(f, [4.0, 4.0 + width], [-0.5, 0.5], 0.0),
                ]
            },
            |f, _, first, r| {
                let foot = (first, Side::VLow);
                assert_eq!(r.stretches.len(), stretches, "{past}: {r:?}");
                for s in &r.stretches {
                    assert_eq!(s.on, foot);
                    assert!(
                        (s.over.length() - width).abs() < 1e-3 * TOL,
                        "{past}: {s:?}"
                    );
                }
                // the floor's own sides cross the wall at the range's two ends, and asked first
                // they are the points named
                assert_eq!(r.points.len(), 2 * (1 - stretches), "{past}: {r:?}");
                let ends = [4.0, 4.0 + width].map(|x| place(f, [x, 0.0, 0.0]));
                for p in &r.points {
                    assert!(ends.iter().any(|q| near(p.point, *q, 2.0 * TOL)), "{p:?}");
                }
                if stretches == 0 && first == 0 {
                    assert_eq!(r.points[0].on, foot);
                }
            },
        );
    }
}

/// A side that rises off the floor along its edge, `z = k x^2` over a side 1 long, is on it to
/// where it is the tolerance over it. The search's range of it ends within a 64th past that, so
/// within 1/128 of its length: long at the tolerance is [`is_long`], and still under a
/// hundredth a 64th past it is not (row PF2812).
#[test]
fn a_rising_range_is_long_by_where_it_leaves() {
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    for f in frames() {
        let (on, extent) = floor(&f, [-1.0, 2.0], [0.0, 5.0], 0.0);
        for (width, long) in [(0.01002, true), (0.0099, false)] {
            let k = TOL / (width * width);
            let poles = [[0.0; 3], [0.5, 0.0, 0.0], [1.0, 0.0, k]].map(|p| {
                let p = place(&f, p);
                [p.x, p.y, p.z]
            });
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let side = scx_nurbs::NurbsCurve::new(knots, poles.to_vec(), None).unwrap();
            let c = scx_curve::Curve::Nurbs(Arc::new(side));
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let (hits, _) = scx_surface::intersect_curve_ranged(
                &c,
                &ce,
                &on,
                &extent,
                res(),
                &mut budget,
                &stop,
            )
            .unwrap();
            let [CurveSurfaceHit::Overlap { t }] = hits[..] else {
                panic!("{width}: {hits:?}");
            };
            assert_eq!(t.min(), 0.0);
            assert!(t.max() <= width * (1.0 + 1.0 / 128.0), "{width}: {t:?}");
            assert_eq!(is_long(&t, &ce), long, "{width}: {t:?}");
        }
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

/// Row PF7452: an upright patch's foot over a floor whose `x` runs unevenly along its own
/// parameter, so the foot's image on it is no line and is fitted. Asked to the whole coincidence
/// it is a stretch wherever it stands within that of the floor; asked to half, only to there.
#[test]
fn a_side_off_the_patch_is_a_stretch_as_far_as_asked_where_its_image_is_fitted() {
    for (off, half, whole) in [
        (0.0, 1, 1),
        (0.4, 1, 1),
        (0.6, 0, 1),
        (0.9, 0, 1),
        (1.1, 0, 0),
    ] {
        let make = |f: &Frame| {
            let x = [-2.0, 0.7, 2.0];
            let uneven = patch(f, [0.0, 1.0], [-1.0, 1.0], |i, j| {
                [x[i], line([-1.0, 1.0], j), 0.0]
            });
            [wall(f, [-1.0, 1.0], [off * TOL, 1.0]), uneven]
        };
        for (sides, stretches) in [(SideReach::Half, half), (SideReach::Whole, whole)] {
            each_by(Rule::SAMPLED.with_sides(sides), make, |pair, first, r| {
                assert_eq!(r.stretches.len(), stretches, "{off}: {:?}", r.stretches);
                assert!(r.undecided.is_empty(), "{off}: {:?}", r.undecided);
                for s in &r.stretches {
                    holds(pair, s);
                    assert_eq!(
                        (s.on, s.kind),
                        ((first, Side::VLow), Kind::Crossing),
                        "{off}"
                    );
                    assert!((s.over.length() - 2.0).abs() < 1e-9, "{off}: {:?}", s.over);
                }
            });
        }
    }
}

/// Row PF7452: the foot rises off the uneven floor as `1.2 x^2` coincidences, so it leaves the
/// coincidence at `x = 0.9129`, where no image has room to be fitted. The stretch ends a little
/// short of there, still past `x = 0.8957`, where the foot is `0.963` of it up.
#[test]
fn a_stretch_to_the_whole_coincidence_ends_with_room_for_its_image() {
    let make = |f: &Frame| {
        let x = [-2.0, 0.7, 2.0];
        let uneven = patch(f, [0.0, 1.0], [-1.0, 1.0], |i, j| {
            [x[i], line([-1.0, 1.0], j), 0.0]
        });
        let rise = [1.2 * TOL, -1.2 * TOL, 1.2 * TOL];
        let foot = patch(f, [-1.0, 1.0], [0.0, 1.0], |i, j| {
            [line([-1.0, 1.0], i), 0.0, rise[i] + line([0.0, 1.0], j)]
        });
        [foot, uneven]
    };
    each_by(
        Rule::SAMPLED.with_sides(SideReach::Whole),
        make,
        |pair, first, r| {
            let [s] = r.stretches.as_slice() else {
                panic!("{:?}", r.stretches)
            };
            holds(pair, s);
            assert_eq!(s.on, (first, Side::VLow));
            for x in [-s.over.min(), s.over.max()] {
                assert!((0.8957..0.9129).contains(&x), "{:?}", s.over);
            }
        },
    );
}

/// Row PF7452: a foot that crosses the floor's own side at `x = 0`, within `0.3` of the
/// coincidence of it over its whole length, runs along that side: it is one stretch, not two
/// that end where the two lines meet.
#[test]
fn a_side_that_runs_along_the_patchs_own_side_is_not_ended_where_they_meet() {
    let make = |f: &Frame| {
        let foot = patch(f, [-1.0, 1.0], [0.0, 1.0], |i, j| {
            let x = line([-1.0, 1.0], i);
            [x, 0.3 * TOL * x, line([0.0, 1.0], j)]
        });
        [foot, floor(f, [-2.0, 2.0], [0.0, 1.0], 0.0)]
    };
    each_side(make, |_, _, first, r| {
        let on: Vec<_> = r.stretches.iter().filter(|s| s.on.0 == first).collect();
        let [s] = on.as_slice() else {
            panic!("{:?}", r.stretches)
        };
        assert!((s.over.length() - 2.0).abs() < 1e-9, "{:?}", s.over);
    });
}

/// The pin's limits, just inside and just outside.
#[test]
fn the_limits_of_a_stretch() {
    let side = Extent1d::new(2.0, 102.0).unwrap();
    let over = |len: f64| Extent1d::new(50.0, 50.0 + len).unwrap();
    assert!(is_long(&over(1.001), &side));
    assert!(!is_long(&over(0.999), &side));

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
        Rule::CERTIFIED,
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
        Rule::CERTIFIED,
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
        Rule::CERTIFIED,
        &mut budget,
        &stop,
    );
    assert!(matches!(out, Err(SsiError::Stopped)), "{out:?}");
}

/// A closed loop of four parabolas in (x, z) about (9, 0), seam at (10, 0), swept along y.
fn closed_sheet(f: &Frame) -> Patch {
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
}

/// A half-turn sheet closed on itself along `x = 10`: where a wall's whole side lies on the
/// seam, a low side takes the low end of the closed parameter and a high side the high one.
#[test]
fn a_side_on_a_seam_takes_the_end_of_its_own_side() {
    for f in frames() {
        for (x, side, at) in [
            ([10.0, 20.0], Side::ULow, 0.0),
            ([11.0, 10.0], Side::UHigh, 4.0),
        ] {
            let sheet = patch(&f, [0.0, 1.0], [0.0, 4.0], |i, j| {
                [line(x, i), line([0.0, 4.0], j), 0.0]
            });
            let ring = closed_sheet(&f);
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

/// A cone's rim lies along a cylinder about the same axis for two thirds of a turn, and less
/// than a hundredth of it is past the cylinder's seam: that part is a stretch as the rest is, not a point,
/// whichever end of the rim it is at (row `PF9743`).
#[test]
fn a_part_the_seam_cuts_from_a_contact_is_a_stretch_however_short() {
    let net = |s: Surface, e: Extent2d| (Surface::Nurbs(Arc::new(s.to_nurbs(&e).unwrap())), e);
    for f in frames() {
        let forward = Sense::Forward;
        let wall = Surface::Cylinder(Cylinder::new(f, mm(3.0), forward).unwrap());
        let cone = Surface::Cone(Cone::new(f, mm(3.0), 0.5, forward).unwrap());
        let turn = |s: &Surface| s.domain().u.period().unwrap();
        let (round, about) = (turn(&wall), turn(&cone));
        let wall = net(wall, Extent2d::from_bounds(0.0, -5.0, round, 5.0).unwrap());
        for (from, to) in [(-0.0025, 0.6625), (0.3375, 1.0025)] {
            let over = Extent2d::from_bounds(from * about, 0.0, to * about, 2.0).unwrap();
            let ring = net(cone.clone(), over);
            for rule in [Rule::CERTIFIED, Rule::SAMPLED] {
                let r = ask_by(&ring, &wall, rule);
                assert!(r.undecided.is_empty() && r.points.is_empty(), "{r:?}");
                let mut parts: Vec<f64> = r
                    .stretches
                    .iter()
                    .inspect(|s| {
                        assert_eq!((s.on, s.kind), ((0, Side::VLow), Kind::Crossing));
                        holds([&ring, &wall], s);
                    })
                    .map(|s| s.over.length() / about)
                    .collect();
                parts.sort_by(f64::total_cmp);
                let [short, long] = parts[..] else {
                    panic!("{parts:?}");
                };
                assert!(
                    (short - 0.0025).abs() < 1e-6 && (long - 0.6625).abs() < 1e-6,
                    "{parts:?}"
                );
            }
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

/// The upright patch over `x` and `0..len` leaning from the floor at `ang`: its `v` side at
/// `0` is its foot along `y = z = 0`, and its point at `v` stands `v` from the foot.
fn leaning(f: &Frame, x: [f64; 2], len: f64, ang: f64) -> Patch {
    let (s, c) = fmath::sin_cos(ang);
    patch(f, x, [0.0, len], |i, j| {
        [line(x, i), line([0.0, len * c], j), line([0.0, len * s], j)]
    })
}

/// Row PF3006: a point of a wall leaning at `0.05` rad from a floor is in the crossing
/// stretch's coincidence strip up to `tol / sin 0.05` from the foot, where the walls stand
/// the coincidence apart, and not past it; a point beyond the stretch's ends is in no strip.
#[test]
fn a_crossing_stretch_s_strip_is_as_wide_as_the_walls_stand_within_the_coincidence() {
    let ang = 0.05;
    let width = TOL / fmath::sin(ang);
    for f in frames() {
        let a = leaning(&f, [2.0, 8.0], 1.0, ang);
        let b = floor(&f, [0.0, 10.0], [-5.0, 5.0], 0.0);
        for (pair, first) in [([&a, &b], 0), ([&b, &a], 1)] {
            let r = ask(pair[0], pair[1]);
            let [s] = &r.stretches[..] else {
                panic!("{r:?}");
            };
            assert_eq!((s.on, s.kind), ((first, Side::VLow), Kind::Crossing));
            let at = |x: f64, v: f64| {
                strip_foot(
                    [&pair[0].0, &pair[1].0],
                    TOL,
                    first,
                    Side::VLow,
                    &s.over,
                    &s.pcurves,
                    Point2::new(x, v),
                )
                .map(|(t, _)| t)
            };
            let foot = at(5.0, 0.98 * width).unwrap();
            assert!((foot - 5.0).abs() < 1e-9, "{foot}");
            assert!(at(5.0, 0.0).is_some());
            assert_eq!(at(5.0, 1.02 * width), None);
            assert_eq!(at(5.0, 0.5), None);
            // Past the stretch's end the foot is on no stretch.
            assert_eq!(at(1.0, 0.0), None);
        }
    }
}

/// Row PF7452: the leaning wall's foot stands `0.9` of the coincidence under the floor or over it.
/// Under it the wall crosses the floor `0.9 tol / sin 0.05` in, where the two stand no way apart:
/// that crossing is in the strip, and so is the wall until it is the coincidence over the floor.
/// Over it the wall leaves the coincidence a tenth of the way in.
#[test]
fn a_strip_holds_the_crossing_of_a_foot_past_half_the_coincidence_off() {
    let ang = 0.05;
    let width = TOL / fmath::sin(ang);
    for f in frames() {
        for (low, near) in [(-0.9, 1.9), (0.9, 0.1)] {
            let (s, c) = fmath::sin_cos(ang);
            let a = patch(&f, [2.0, 8.0], [0.0, 1.0], |i, j| {
                let v = line([0.0, 1.0], j);
                [line([2.0, 8.0], i), v * c, low * TOL + v * s]
            });
            let b = floor(&f, [0.0, 10.0], [-5.0, 5.0], 0.0);
            for (pair, first) in [([&a, &b], 0), ([&b, &a], 1)] {
                let whole = Rule::SAMPLED.with_sides(SideReach::Whole);
                let r = ask_by(pair[0], pair[1], whole);
                let [s] = &r.stretches[..] else {
                    panic!("{low}: {r:?}");
                };
                let held = |v: f64| {
                    strip_foot(
                        [&pair[0].0, &pair[1].0],
                        TOL,
                        first,
                        Side::VLow,
                        &s.over,
                        &s.pcurves,
                        Point2::new(5.0, v * width),
                    )
                    .is_some()
                };
                assert!(held(0.0) && held(0.98 * near), "{low}");
                assert!(!held(1.02 * near + 0.01), "{low}");
            }
        }
    }
}

/// Row PF7452: the branch such a foot stands for is a crossing whose certificate says how far the
/// foot is from the two walls, never how far from their crossing: with the coincidence `1e-5` and
/// the foot `0.9` of it under the floor the walls cross `1.8e-4` away, and with it as far over the floor they
/// cross outside the wall's own patch. No later step makes more of it.
///
/// With half the reach a foot stands for the crossing only where that is within the coincidence of it
/// (row PF7890): `0.045` of it off the floor the walls cross `0.9` of it away. `0.4` of it off they
/// cross eight times it away, and that is a curve of its own.
#[test]
fn a_foot_standing_for_the_crossing_claims_its_distance_from_the_walls_alone() {
    let ang = 0.05;
    let tol = 1e-5;
    let res = Resolution::new(mm(tol)).unwrap();
    let (whole, half) = (SideReach::Whole, SideReach::Half);
    for f in frames() {
        for (low, sides) in [
            (-0.9, whole),
            (0.9, whole),
            (-0.045, half),
            (0.045, half),
            (-0.4, half),
            (0.4, half),
        ] {
            let rule = Rule::SAMPLED.with_sides(sides);
            let (s, c) = fmath::sin_cos(ang);
            let a = patch(&f, [2.0, 8.0], [0.0, 1.0], |i, j| {
                let v = line([0.0, 1.0], j);
                [line([2.0, 8.0], i), v * c, low * tol + v * s]
            });
            let b = floor(&f, [0.0, 10.0], [-5.0, 5.0], 0.0);
            for pair in [[&a, &b], [&b, &a]] {
                let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
                let br = only_stretch(
                    [&pair[0].0, &pair[1].0],
                    [&pair[0].1, &pair[1].1],
                    res,
                    rule,
                );
                if sides == half && low.abs() > 0.1 {
                    assert!(br.is_none(), "{low}");
                    continue;
                }
                let got = Traced {
                    branches: vec![br.unwrap()],
                    ..Traced::default()
                };
                let surfaces = [&pair[0].0, &pair[1].0];
                let short = compacted(got.clone(), surfaces, tol, None, budget, &stop);
                let moved = restated(got.clone(), surfaces, [1e-7, 0.0], budget, &stop).unwrap();
                let turned = got.clone().turned().unwrap();
                for (t, far) in [(&got, 0.0), (&short, 0.0), (&turned, 0.0), (&moved, 1e-7)] {
                    let [br] = &t.branches[..] else {
                        panic!("{low}: {t:?}");
                    };
                    assert_eq!(br.contact(), crate::general::Contact::Transversal, "{low}");
                    let c = &br.certificate;
                    assert_eq!(c.stretch, Some(sides));
                    let CurveBound::ToSurfaces(d) = c.curve else {
                        panic!("{low}: {c:?}");
                    };
                    let least = low.abs() * tol;
                    assert!(
                        d.mm() >= least && d.mm() < least + far + 1e-7,
                        "{low}: {d:?}"
                    );
                    assert!(c.walls.as_ref().is_some_and(|w| w.is_empty()));
                    let withheld = br.withheld().unwrap();
                    if far == 0.0 {
                        assert_eq!(withheld, Withheld::Strip);
                    }
                }
            }
        }
    }
}

/// Row PF7452: a wall's foot runs along the seam of a closed sheet, `0.3` of the coincidence
/// beside it, over the last three quarters of its length. Where it left the seam before that,
/// by forty coincidences, and came back across it on the first eighth, that crossing is one of
/// its own and ends a stretch, in every mode; a foot along the seam all the way is one stretch.
#[test]
fn a_side_along_a_seam_is_still_cut_where_it_crosses_it_elsewhere() {
    let off = 40.0 * TOL;
    let on = 0.3 * TOL;
    let across = [-off, -off, off, off];
    for (first_four, cuts) in [(across, 1), ([on; 4], 0)] {
        for f in frames() {
            let sheet = closed_sheet(&f);
            // Sixteen even spans along the seam, a line in `y`; the foot stands off it in `z`.
            let mut ku = vec![0.0; 2];
            ku.extend((0..=16).map(f64::from));
            ku.extend([16.0; 2]);
            let greville = |i: usize| 0.5 * (ku[i + 1] + ku[i + 2]);
            let points = (0..54)
                .map(|k| {
                    let (i, j) = (k / 3, k % 3);
                    let z = first_four.get(i).copied().unwrap_or(on);
                    let y = 0.5 + 3.0 * greville(i) / 16.0;
                    let p = place(&f, [line([10.0, 12.0], j), y, z]);
                    [p.x, p.y, p.z]
                })
                .collect();
            let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let net = Net::new(18, 3, points).unwrap();
            let n = NurbsSurface::new(KnotVector::new(2, ku.clone()).unwrap(), kv, net, None);
            let wall = (
                Surface::Nurbs(Arc::new(n.unwrap())),
                Extent2d::from_bounds(0.0, 0.0, 16.0, 1.0).unwrap(),
            );
            for (pair, first) in [([&wall, &sheet], 0), ([&sheet, &wall], 1)] {
                for rule in [Rule::CERTIFIED, Rule::SAMPLED] {
                    let r = ask_by(pair[0], pair[1], rule);
                    if cuts == 0 {
                        // along both patches' sides, so it is the first operand's
                        let [s] = &r.stretches[..] else {
                            panic!("{r:?}");
                        };
                        let whole = if first == 0 { [0.0, 16.0] } else { [0.5, 3.5] };
                        let ends = [s.over.min(), s.over.max()];
                        let off = ends.iter().zip(whole).map(|(x, w)| (x - w).abs());
                        assert!(s.on.0 == 0 && off.sum::<f64>() < 1e-9, "{r:?}");
                        continue;
                    }
                    let mut over: Vec<[f64; 2]> = r
                        .stretches
                        .iter()
                        .filter(|s| s.on == (first, Side::VLow))
                        .map(|s| [s.over.min(), s.over.max()])
                        .collect();
                    over.sort_by(|a, b| a[0].total_cmp(&b[0]));
                    assert_eq!(over.len(), cuts + 1, "{over:?}");
                    assert_eq!([over[0][0], over[cuts][1]], [0.0, 16.0], "{over:?}");
                    // the foot is at height 0 at its first inner knot
                    assert!((over[0][1] - 1.0).abs() < 0.05, "{over:?}");
                    assert!((over[1][0] - over[0][1]).abs() < 1e-9, "{over:?}");
                }
            }
        }
    }
}

/// PF3006 (coordinator 12-12, `net_shift` at a section end inside the touch): where two walls
/// touch, the first order's `gap / sin` is unbounded, but the strip where they stand within
/// `gap` of each other is `sqrt(2 gap R)` across for the unit cylinder on its tangent plane
/// `x = 1` (relative bend `1 / R`): the crossing's reach is that, a few percent wider by the bend's enclosure over the ball.
#[test]
fn a_touch_bounds_the_crossing_s_reach_by_the_walls_bend() {
    use scx_num::frame::Sense;
    use scx_surface::{Cylinder, Plane};
    let c = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let p = Plane::new(frame([1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]));
    let (c, p) = (Surface::Cylinder(c), Surface::Plane(p));
    let uv = [
        Point2::new(core::f64::consts::FRAC_PI_2, 0.0),
        Point2::new(0.0, 0.0),
    ];
    for gap in [1e-9_f64, 1e-6, 4.5e-6] {
        let exact = (2.0 * gap).sqrt();
        for (s, uv) in [([&c, &p], uv), ([&p, &c], [uv[1], uv[0]])] {
            let w = crossing_reach(s, uv, Vec3::new(0.0, 0.0, 1.0), gap).unwrap();
            assert!(w >= exact && w <= exact * 1.05, "gap {gap}: {w} vs {exact}");
        }
    }
}

/// PF3006 slice 2 (ruling 12-12, aslant regression option (c), and "PF3006 strip samples"
/// (a), (b)): beside a touch the walls stand within the tolerance of each other over a strip
/// far wider than it, so a point on both walls there is judged by its distance to both, not by
/// the first-order crossing, and records the distance to the nearest crossing on its own side
/// of the walls. Here the unit cylinder and the plane `x = 1 - delta`, crossing at
/// `y = +-yc`: a point of the plane `e` beyond or short of `yc` is about `yc e` off the
/// cylinder, the first-order solve reads it past the tolerance where `e` is large, and the
/// sample records at least its true distance `e` to its own crossing, within the bend's
/// enclosure over the ball (a few percent), never more than the strip's half-width. On
/// the tangent plane (`delta = 0`) the walls only touch: the bend turns them apart before
/// they cross, and the sample records its distance to the nearer span end plus that end's
/// recorded residual (an end with none bounds nothing: with neither recorded, refused).
/// A point farther off than the tolerance from a wall is no sample of the strip.
#[test]
fn a_sample_in_a_touch_s_strip_is_judged_by_both_walls_and_records_its_own_crossing() {
    use super::super::sampled::{sample_deviation, strip_sample};
    use scx_num::frame::Sense;
    use scx_surface::{Cylinder, Plane};
    let c = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let c = Surface::Cylinder(c);
    let tol = 5e-6;
    let along = Vec3::new(0.0, 0.0, 1.0);
    // Span ends too far to bound anything.
    let far = [(Point3::new(9.0, 9.0, 9.0), Some(0.0)); 2];
    // The plane's point at `y`, its foot on the cylinder, and both parameters.
    let feet = |p: &Surface, x: f64, y: f64| {
        let at = Point3::new(x, y, 0.0);
        let foot = |s: &Surface| {
            s.chart_parameters(
                at,
                None,
                f64::INFINITY,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap()
        };
        (at, foot(&c), foot(p))
    };
    let delta = 1e-6_f64;
    let x = 1.0 - delta;
    let yc = (1.0 - x * x).sqrt();
    let p = Surface::Plane(Plane::new(frame(
        [x, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )));
    for e in [1e-5_f64, 1e-4, 1e-3, -1e-5, -1e-4, -1e-3] {
        let (at, uc, up) = feet(&p, x, yc + e);
        let gap = at.distance(c.point(uc));
        for (s, uv) in [([&c, &p], [uc, up]), ([&p, &c], [up, uc])] {
            let got = strip_sample(at, uv, along, s, tol, far);
            if gap <= tol {
                if e.abs() >= 1e-3 {
                    assert!(sample_deviation(at, uv, s).unwrap().dev > tol, "e {e}");
                }
                let got = got.unwrap();
                assert!(
                    got.dev >= e.abs() && got.dev <= 1.1 * e.abs(),
                    "e {e}: {} vs {}",
                    got.dev,
                    e.abs()
                );
                // The strip's half-width is never the narrower.
                let w = crossing_reach(s, uv, along, gap).unwrap();
                assert!(w >= got.dev * (1.0 - 1e-9), "e {e}: {w}");
                assert!(!got.tangent);
            } else {
                assert!(got.is_none(), "e {e}: gap {gap}");
            }
        }
    }
    // On the tangent plane the walls touch and turn apart before they cross: the crossing is
    // no farther than the nearer span end, here the touch.
    let p = Surface::Plane(Plane::new(frame(
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )));
    let (at, uc, up) = feet(&p, 1.0, 1e-3);
    let [touch, beyond] = [Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.01, 0.0)];
    let r = 3e-8;
    for (s, uv) in [([&c, &p], [uc, up]), ([&p, &c], [up, uc])] {
        let ends = [(touch, Some(r)), (beyond, Some(r))];
        let got = strip_sample(at, uv, along, s, tol, ends).unwrap();
        assert!((got.dev - (1e-3 + r)).abs() < 1e-12, "{}", got.dev);
        // The nearer end with no residual recorded bounds nothing: the farther one does.
        let ends = [(touch, None), (beyond, Some(r))];
        let got = strip_sample(at, uv, along, s, tol, ends).unwrap();
        assert!((got.dev - (9e-3 + r)).abs() < 1e-12, "{}", got.dev);
        assert!(strip_sample(at, uv, along, s, tol, [(touch, None), (beyond, None)]).is_none());
    }
    // Far off a wall: no sample of the strip.
    let p = Surface::Plane(Plane::new(frame(
        [x, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )));
    let (at, uc, up) = feet(&p, x, 0.1);
    assert!(strip_sample(at, [uc, up], along, [&c, &p], tol, far).is_none());
}

/// Row PF4388 (`Owed::RimSidesSeeded`): an upright patch whose foot is the parabola
/// `z = x^2 - 1/4` crosses the floor at `x = ±1/2`. Under Sample its curved side is met as the
/// pin's `find_boundary_start_points_under` meets an iso boundary curve, by seeds and Newton,
/// not by the certified search; the points, their sides and contacts are Prove's, each at the
/// same place to the tolerance.
#[test]
fn a_curved_side_met_by_the_pins_seeds_crosses_where_the_certified_search_finds_it() {
    let make = |f: &Frame| {
        [
            patch(f, [-1.0, 1.0], [0.0, 1.0], |i, j| {
                let x2 = [0.75, -1.25, 0.75][i];
                [line([-1.0, 1.0], i), 0.0, x2 + line([0.0, 2.0], j)]
            }),
            floor(f, [-4.0, 4.0], [-5.0, 5.0], 0.0),
        ]
    };
    let under = |a: &Patch, b: &Patch, proofs| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        rims(
            [&a.0, &b.0],
            [&a.1, &b.1],
            res(),
            res().zone(),
            Rule::CERTIFIED.under(proofs),
            &mut budget,
            &stop,
        )
        .unwrap()
        .unwrap()
    };
    for f in frames() {
        let [a, b] = make(&f);
        for (pair, first) in [([&a, &b], 0), ([&b, &a], 1)] {
            let proved = under(pair[0], pair[1], scx_num::cert::Proofs::Prove);
            let seeded = under(pair[0], pair[1], scx_num::cert::Proofs::Sample);
            for r in [&proved, &seeded] {
                assert!(r.stretches.is_empty() && r.undecided.is_empty(), "{r:?}");
                let mut x: Vec<f64> = r.points.iter().map(|p| p.point.x).collect();
                x.sort_by(f64::total_cmp);
                assert_eq!(r.points.len(), 2, "{r:?}");
                for p in &r.points {
                    assert_eq!((p.on, p.contact), ((first, Side::VLow), Contact::Crossing));
                    let near_one = [-0.5, 0.5]
                        .iter()
                        .any(|&x| near(p.point, place(&f, [x, 0.0, 0.0]), TOL));
                    assert!(near_one, "{p:?}");
                }
            }
        }
    }
}

/// PF4990: a floor within a wider one, `0.3` of the tolerance over it, whose parameter along `x`
/// bows: the line between the feet of a side's ends stands `0.6` of the tolerance off the side at
/// the same parameter, past the approximation's half, and a fit stands `0.3`. The side has the
/// fit, not the loose line.
#[test]
fn a_loose_line_does_not_stand_in_for_a_fit() {
    each(
        |f| {
            let bowed = patch(f, [-1.0, 2.0], [-1.0, 2.0], |i, j| {
                let bow = if i == 1 { 9.4 * TOL } else { 0.0 };
                [line([-1.0, 2.0], i) + bow, line([-1.0, 2.0], j), 0.0]
            });
            [floor(f, [0.0, 1.0], [0.0, 1.0], 0.3 * TOL), bowed]
        },
        |_, _, _, r| {
            assert_eq!((r.stretches.len(), r.films.len()), (4, 0));
            for s in &r.stretches {
                let reach = s.reach.map(scx_num::units::Length::mm);
                assert!(reach.iter().all(|d| *d <= 0.501 * TOL), "{reach:?}");
            }
        },
    );
}

/// PF4990: a floor `0.75` of the tolerance over a wider one has no pcurve on it within the
/// approximation: its sides are proposed as films, and are no stretches.
#[test]
fn a_side_off_by_more_than_the_approximation_is_a_film() {
    each(
        |f| {
            [
                floor(f, [0.0, 1.0], [0.0, 1.0], 0.75 * TOL),
                floor(f, [-1.0, 2.0], [-1.0, 2.0], 0.0),
            ]
        },
        |_, _, _, r| {
            assert_eq!((r.stretches.len(), r.films.len()), (0, 4));
        },
    );
}
