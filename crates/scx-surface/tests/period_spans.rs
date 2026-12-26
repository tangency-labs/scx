// Written for solidcorex. Apache-2.0.
//! A closed net whose period does not meet its last knot, and one whose knots start far out (row
//! `PF9314`). Moved home by the period alone, a box on the last spans was read on the first ones: its
//! bounds did not hold the surface, and what crosses it there was not found.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::trace_refit::image_speed;
use scx_surface::{CurveSurfaceHit, Surface, intersect_curve};

/// `2^40`, and a span `2^-16` long: the period, `FAR + 4 H`, rounds to `FAR`.
const FAR: f64 = 1_099_511_627_776.0;
const H: f64 = 1.0 / 65_536.0;

/// The tube of straight walls through `rows`, each a corner's place and its height, closed in u;
/// `v` runs up it from 0 to 1.
fn tube(knots: &[f64], rows: &[[f64; 3]]) -> NurbsSurface<3> {
    let pts = (rows.iter())
        .flat_map(|&[x, y, z]| [[x, y, 0.0], [x, y, z]])
        .collect();
    NurbsSurface::new(
        KnotVector::new(1, knots.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(rows.len(), 2, pts).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap()
}

/// Its corner at `2 H` is 100 high, the others 1.
fn spiked() -> NurbsSurface<3> {
    let knots = [
        -FAR,
        -FAR,
        -FAR / 2.0,
        0.0,
        H,
        2.0 * H,
        3.0 * H,
        4.0 * H,
        4.0 * H,
    ];
    let rows = [
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [2.0, 1.0, 1.0],
        [2.0, 2.0, 1.0],
        [1.0, 3.0, 100.0],
        [0.0, 2.0, 1.0],
        [0.0, 0.0, 1.0],
    ];
    let net = tube(&knots, &rows);
    assert!(!net.period_meets_knots(ParamAxis::U));
    net
}

/// Ranges of [`spiked`]'s u within its knots, past either end, and off them.
const RANGES: [[f64; 2]; 9] = [
    [-FAR, 4.0 * H],
    [H, 3.0 * H],
    [1.5 * H, 2.25 * H],
    [0.0, 4.0 * H],
    [-FAR - 1.0, 4.0 * H],
    [1.25 * H, FAR / 2.0],
    [1.5 * H, 5.0 * H],
    [5.0 * H, 1.0],
    [-FAR - 2.0, -FAR - 1.0],
];

/// Places of `[lo, hi]`: the knots in it, and 40 steps along it.
fn places([lo, hi]: [f64; 2]) -> Vec<f64> {
    let mut at: Vec<f64> = (0..=16)
        .map(|k| 0.25 * f64::from(k) * H)
        .filter(|&t| lo <= t && t <= hi)
        .collect();
    at.extend((0..=40).map(|k| (lo + (hi - lo) * f64::from(k) / 40.0).clamp(lo, hi)));
    at
}

fn hits(l: &Curve, s: &Surface, uv: &Extent2d, length: f64) -> Vec<(Point2, Point3)> {
    let zone = Resolution::new(Length::from_mm(1e-6)).unwrap();
    let ce = Extent1d::new(0.0, length).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let found = intersect_curve(l, &ce, s, uv, zone, &mut budget, &stop).unwrap();
    (found.into_iter())
        .map(|h| match h {
            CurveSurfaceHit::Point { uv, point, .. } => (uv, point),
            h @ CurveSurfaceHit::Overlap { .. } => panic!("{h:?}"),
        })
        .collect()
}

/// Each bound over a box holds the surface at the box's places, on the spans past the period too.
#[test]
fn a_bound_holds_the_spans_past_a_rounded_period() {
    let n = spiked();
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let mut wrong = Vec::new();
    for r in RANGES {
        let uv = Extent2d::from_bounds(r[0], 0.0, r[1], 1.0).unwrap();
        let b = s.box_over(uv).unwrap();
        let along = s.range_along(Vec3::Z, uv).unwrap();
        let jet = s.jet1_over(uv).unwrap();
        let net = n.point_over([Ivl::new(r[0], r[1]), Ivl::from(1.0)], [Approach::Above; 2]);
        let mut hulls = f64::NEG_INFINITY;
        n.visit_hulls_over(&uv, |h| {
            hulls = hulls.max(h.range_along(Vec3::Z).hi);
            Some(())
        })
        .unwrap();
        let speed = image_speed(&s, [r, [0.0, 1.0]]).unwrap();
        for u in places(r) {
            let p = s.point(Point2::new(u, 1.0));
            // the shear of a span's wall, at the size its corners differ by
            let slack = 1e-9;
            let grown = |lo: f64, hi: f64, x: f64| lo - slack <= x && x <= hi + slack;
            let within = [
                b.min().z <= p.z + slack && p.z <= b.max().z + slack,
                grown(along.lo, along.hi, p.z),
                grown(net[2].lo, net[2].hi, p.z),
                p.z <= hulls + slack,
            ];
            let j = s.jet::<1>(Point2::new(u, 1.0), [Approach::Above; 2]);
            let su: Vec3 = j.get(1, 0).unwrap();
            let fast = su.length();
            let moves = [
                fast <= speed * (1.0 + 1e-12),
                grown(jet.su.z.lo, jet.su.z.hi, su.z),
            ];
            if !(within.iter().all(|&w| w) && moves.iter().all(|&w| w)) {
                wrong.push(format!("{r:?} at {u:e}: {} {within:?} {moves:?}", p.z));
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{}\n{}",
        wrong.len(),
        wrong[..wrong.len().min(20)].join("\n")
    );
}

/// The line `y = 2.5` half way up a wall crosses [`spiked`] at `1.5 H` and `2.5 H`, and is found on
/// each the box holds, where the box says it is.
#[test]
fn a_crossing_past_a_rounded_period_is_found() {
    let s = Surface::Nurbs(Arc::new(spiked()));
    let l = Line::new(Point3::new(-1.0, 2.5, 0.5), Vec3::X)
        .unwrap()
        .into();
    for (r, want) in [
        ([-FAR, 4.0 * H], 2),
        ([H, 3.0 * H], 2),
        ([1.75 * H, 5.0 * H], 1),
        ([H, 1.0], 2),
        ([-FAR - 1.0, 4.0 * H], 2),
        ([5.0 * H, 1.0], 0),
    ] {
        let uv = Extent2d::from_bounds(r[0], 0.0, r[1], 1.0).unwrap();
        let found = hits(&l, &s, &uv, 4.0);
        assert_eq!(found.len(), want, "{r:?}: {found:?}");
        for (at, p) in found {
            assert!(r[0] <= at.x && at.x <= r[1], "{r:?}: {at:?}");
            assert!((s.point(at) - p).length() < 1e-6, "{r:?}: {at:?} {p:?}");
        }
    }
}

/// The start of [`far_square`]'s knots.
const START: f64 = 1_073_741_824.0;

/// A square tube of corners `half` from its axis, closed in u over `[2^30, 2^30 + 4]`.
fn far_square(half: f64) -> Surface {
    far_ring([half, 0.0], half, 1.0)
}

/// [`far_square`] of a height, its last corner put at `last`.
fn far_ring(last: [f64; 2], half: f64, high: f64) -> Surface {
    let b = START;
    let square = [
        [half, 0.0, high],
        [0.0, half, high],
        [-half, 0.0, high],
        [0.0, -half, high],
        [last[0], last[1], high],
    ];
    let net = tube(
        &[b, b, b + 1.0, b + 2.0, b + 3.0, b + 4.0, b + 4.0],
        &square,
    );
    assert!(net.period_meets_knots(ParamAxis::U));
    Surface::Nurbs(Arc::new(net))
}

/// With knots from `2^30` a box that runs `2^-11` past the cut holds a strip of the surface, and
/// the line that crosses the strip is found.
#[test]
fn a_strip_past_a_cut_far_out_is_searched() {
    let (b, s) = (START, far_square(1.0));
    let strip = 1.0 / 2048.0;
    for (r, y) in [
        ([b + 3.5, b + 4.0 + strip], 0.5 * strip),
        ([b - strip, b + 0.5], -0.5 * strip),
    ] {
        let from = Point3::new(1.0 - 0.5 * strip - 1e-4, y, 0.5);
        let l = Line::new(from, Vec3::X).unwrap().into();
        let uv = Extent2d::from_bounds(r[0], 0.0, r[1], 1.0).unwrap();
        let found = hits(&l, &s, &uv, 2e-4);
        assert_eq!(found.len(), 1, "{r:?}: {found:?}");
        let at = found[0].0;
        assert!(r[0] <= at.x && at.x <= r[1], "{r:?}: {at:?}");
    }
}

/// A strip of four steps of the parameter past the cut is `1.4e-3` mm of a tube 1024 mm across its
/// corner. The line through its middle, two steps past the cut, meets it there, whether the box ends
/// with the strip or a strip on, on both sides of the cut and on the net's own knots beside it; and
/// the parameter answered is at the point answered (t2 1307B).
#[test]
fn a_strip_of_a_few_steps_is_searched_and_its_crossing_is_where_it_is_said() {
    let (b, s) = (START, far_square(1024.0));
    let strip = 1.0 / 1_048_576.0;
    let half = 0.5 * strip;
    for (r, at) in [
        ([b + 3.5, b + 4.0 + strip], b + 4.0 + half),
        ([b + 3.5, b + 4.0 + 2.0 * strip], b + 4.0 + half),
        ([b - strip, b + 0.5], b - half),
        ([b - 2.0 * strip, b + 0.5], b - half),
        ([b, b + 2.0 * strip], b + half),
        ([b + 4.0 - 2.0 * strip, b + 4.0], b + 4.0 - half),
    ] {
        let p = s.point(Point2::new(at, 0.5));
        assert_eq!((p.x, p.y.abs()), (1024.0 - 1024.0 * half, 1024.0 * half));
        let l = Line::new(Point3::new(p.x - 1e-4, p.y, 0.5), Vec3::X)
            .unwrap()
            .into();
        let uv = Extent2d::from_bounds(r[0], 0.0, r[1], 1.0).unwrap();
        let found = hits(&l, &s, &uv, 2e-4);
        assert_eq!(found.len(), 1, "{r:?}: {found:?}");
        let (told, point) = found[0];
        assert_eq!(told.x, at, "{r:?}");
        assert!((s.point(told) - point).length() < 1e-6, "{r:?}: {told:?}");
        assert!((p - point).length() < 1e-6, "{r:?}: {point:?}");
    }
}

/// A net 4096 high closes though its end rows are `3e-6` mm apart. A strip of four steps past its
/// cut is `3.4e-7` mm long, but stands off the end on the cut's other side by that step, so the line
/// through the strip's middle is found on the strip alone, whether the box ends with it or a strip
/// on. With the rows the same the strip is within the tolerance of the end, and the line is found
/// too (t2 1308P).
#[test]
fn a_strip_past_a_step_at_the_cut_is_searched() {
    let b = START;
    let strip = 1.0 / 1_048_576.0;
    for off in [-3e-6, 0.0] {
        let s = far_ring([0.25, off], 0.25, 4096.0);
        for (r, at) in [
            ([b + 3.5, b + 4.0 + strip], b + 4.0 + 0.5 * strip),
            ([b + 3.5, b + 4.0 + 2.0 * strip], b + 4.0 + 0.5 * strip),
            ([b - strip, b + 0.5], b - 0.5 * strip),
            ([b - 2.0 * strip, b + 0.5], b - 0.5 * strip),
        ] {
            let what = format!("{off} {r:?}");
            let p = s.point(Point2::new(at, 0.5));
            // the row on the box's side of the cut, where it is not the strip's own
            let row = if at > b + 1.0 { off } else { 0.0 };
            assert_eq!((p.y - row).abs() > 1e-6, off != 0.0, "{what}: {p:?}");
            let l = Line::new(Point3::new(p.x - 1e-4, p.y, p.z), Vec3::X)
                .unwrap()
                .into();
            let uv = Extent2d::from_bounds(r[0], 0.0, r[1], 1.0).unwrap();
            let found = hits(&l, &s, &uv, 2e-4);
            assert_eq!(found.len(), 1, "{what}: {found:?}");
            let (told, point) = found[0];
            assert!(r[0] <= told.x && told.x <= r[1], "{what}: {told:?}");
            assert!((s.point(told) - point).length() < 1e-6, "{what}: {told:?}");
            assert!((p - point).length() < 1e-6, "{what}: {point:?}");
        }
    }
}
