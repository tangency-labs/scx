// Written for solidcorex. Apache-2.0.
//! Which starts found on the sides an answer without a curve may pass over (row PF7324): a
//! point within the contact along a stretch, proved to run there from the stretch's end and to
//! hold no meeting on the way ([`in_contact`]), and one an answer's touch is at ([`held`]).
//!
//! The net is `z = f(t)`, straight in `y`, over the plane `z = 0`: its side `y = 0` is the
//! graph of `f`, whose distance from the plane is `|f|`. Both lie 20 out along `x`, where a
//! distance has a body's rounding.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Contact, Surface, end_reach};

use super::super::loops::Side;
use super::super::rim_curves::{Start, held};
use super::super::rims::{RimPoint, StretchEnd, in_contact, ordered};
use super::super::traced::{Touch, Traced};

const TOL: f64 = 1e-6;

/// How far out the patches lie.
const X: f64 = 20.0;

/// The cubic of `t` with a simple knot at each of `inner` and the coefficients `f` (one more
/// than `inner` by three), straight in `y` over 0..1, whose parameter runs over `v`.
fn sheet(inner: &[f64], f: &[f64], v: f64) -> (Surface, Extent2d) {
    let mut k = vec![0.0; 4];
    k.extend(inner);
    k.extend([1.0; 4]);
    let pts = f
        .iter()
        .enumerate()
        .flat_map(|(i, &z)| {
            let x = (k[i + 1] + k[i + 2] + k[i + 3]) / 3.0;
            [[X + x, 0.0, z], [X + x, 1.0, z]]
        })
        .collect();
    let s = NurbsSurface::new(
        KnotVector::new(3, k).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, v, v]).unwrap(),
        Net::new(f.len(), 2, pts).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, v).unwrap();
    (Surface::Nurbs(Arc::new(s)), e)
}

/// The plane `z = 0` over -1..2 each way from the net's corner.
fn plane() -> (Surface, Extent2d) {
    let ends = |c: f64| KnotVector::new(1, [-1.0, -1.0, 2.0, 2.0].map(|x| c + x).to_vec()).unwrap();
    let pts = vec![
        [X - 1.0, -1.0, 0.0],
        [X - 1.0, 2.0, 0.0],
        [X + 2.0, -1.0, 0.0],
        [X + 2.0, 2.0, 0.0],
    ];
    let s = NurbsSurface::new(ends(X), ends(0.0), Net::new(2, 2, pts).unwrap(), None).unwrap();
    let e = Extent2d::from_bounds(X - 1.0, -1.0, X + 2.0, 2.0).unwrap();
    (Surface::Nurbs(Arc::new(s)), e)
}

/// Whether the net's point at `t` of its side `y = 0` is in the contact of a stretch that ends
/// at the parameters `end` of the net: the same in both orders of the two patches.
fn is_passed(net: &(Surface, Extent2d), t: f64, end: Point2) -> bool {
    is_passed_from(net, t, end, net.0.point(end))
}

/// [`is_passed`] where the stretch's end is at `from`, beside the net's point at `end`.
fn is_passed_from(net: &(Surface, Extent2d), t: f64, end: Point2, from: Point3) -> bool {
    let flat = plane();
    let below = |p: Point3| Point2::new(p.x, p.y);
    let at = Point2::new(t, 0.0);
    let point = net.0.point(at);
    let [one, two] = [0, 1].map(|own| {
        let p = RimPoint {
            on: (own, Side::VLow),
            t,
            point,
            uv: ordered(own, [at, below(point)]),
            gap: Length::from_mm(point.z.abs()),
            meets: false,
            contact: Contact::Tangent,
            on_both: false,
        };
        let end = StretchEnd {
            point: from,
            uv: ordered(own, [end, below(from)]),
            corner: true,
        };
        in_contact(
            (
                ordered(own, [&net.0, &flat.0]),
                ordered(own, [&net.1, &flat.1]),
            ),
            &p,
            &[(end, Length::from_mm(TOL))],
            Resolution::new(Length::from_mm(TOL)).unwrap(),
            Length::from_mm(TOL),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or(false)
    });
    assert_eq!(one, two);
    one
}

/// `f = t^2 / 100`, tangent to the plane at `t = 0`, from the stretch's end there: every point up
/// to the tolerance is in the contact, wherever the search stopped.
#[test]
fn a_side_that_leaves_a_stretch_smoothly_is_its_contact() {
    let net = sheet(&[], &[0.0, 0.0, 0.01 / 3.0, 0.01], 1.0);
    for t in [1e-3, 5e-3, 9.9e-3] {
        assert!(is_passed(&net, t, Point2::ORIGIN), "{t}");
    }
}

/// The same side where the search stopped past the tolerance: it may end an overlap up to a 64th
/// of the tolerance further off ([`end_reach`]), and so far the side is the contact, no further
/// (row PF7882).
#[test]
fn a_side_is_a_contact_as_far_as_the_search_ends_an_overlap() {
    let net = sheet(&[], &[0.0, 0.0, 0.01 / 3.0, 0.01], 1.0);
    for (part, held) in [(1.0001, true), (1.01, true), (1.02, false), (1.5, false)] {
        assert_eq!(part * TOL < end_reach(TOL), held);
        let t = (part * TOL / 0.01).sqrt();
        assert_eq!(is_passed(&net, t, Point2::ORIGIN), held, "{part}");
    }
}

/// A side a quarter of the tolerance off the plane at 63 stations out of 63 between the
/// stretch's end and the point, that leaves the plane by several tolerances between two of them
/// and comes back through it.
#[test]
fn an_excursion_between_stations_keeps_the_start() {
    let q = 0.25 * TOL;
    let inner: Vec<f64> = (0..=12)
        .map(|i| (31.0 + f64::from(i) / 12.0) / 64.0)
        .collect();
    let mut f = vec![q; inner.len() + 4];
    f[7] = 12.0 * TOL;
    f[8] = -8.0 * TOL;
    let net = sheet(&inner, &f, 1.0);
    let z = |t: f64| net.0.point(Point2::new(t, 0.0)).z;
    assert!((0..=64).all(|i| (z(f64::from(i) / 64.0) - q).abs() < 1e-3 * q));
    let fine = || (0..=1200).map(|i| z((31.0 + f64::from(i) / 1200.0) / 64.0));
    assert!(fine().fold(0.0, f64::max) > 5.0 * TOL && fine().fold(0.0, f64::min) < -TOL);
    assert!(!is_passed(&net, 1.0, Point2::ORIGIN));
}

/// A side within the tolerance of the plane all the way that crosses it, before the point or
/// past it: the crossing is a start, and the point is the only one found near it.
#[test]
fn a_crossing_within_the_contact_keeps_the_start() {
    let q = 0.25 * TOL;
    let inner = [0.2, 0.4, 0.6, 0.8];
    for f in [
        [0.0, 0.0, q, -q, -q, -q, -q, -q],
        [0.0, 0.0, q, -2.0 * q, 2.0 * q, q, q, q],
        [0.0, 0.0, q, q, q, q, -q, -q],
    ] {
        let net = sheet(&inner, &f, 1.0);
        assert!(!is_passed(&net, 0.5, Point2::ORIGIN), "{f:?}");
    }
}

/// A side that starts under the plane by less than the rounding of a point 20 out, and rises so
/// slowly that it crosses the plane some twenty tolerances along: `f = 0.001 t^2 + 4e-11 t -
/// 4e-13`, whose slope is above 0 all the way and whose zero is at `t = 1.998e-5` (row
/// PF7324). The crossing is a start of its own, and the end's height is no
/// rounding to be let pass. The same side raised to start on the plane is a contact.
#[test]
fn a_slow_rise_from_under_the_patch_keeps_the_start() {
    let (a, b) = (0.001, 4e-11);
    let rise = |h: f64| {
        let f = [-h, b / 3.0 - h, 2.0 * b / 3.0 + a / 3.0 - h, b + a - h];
        sheet(&[], &f, 1.0)
    };
    assert!(!is_passed(&rise(4e-13), 0.01, Point2::ORIGIN));
    assert!(is_passed(&rise(0.0), 0.01, Point2::ORIGIN));
}

/// `f = t^2 / 100 - h`, from an end `h` under the plane, crosses it at `t = 10 sqrt(h)`: within
/// the tolerance of the end that is the end's own point, and past it a crossing of its own.
#[test]
fn a_crossing_is_the_end_s_only_within_the_tolerance_along_the_side() {
    let from_under = |h: f64| sheet(&[], &[-h, -h, 0.01 / 3.0 - h, 0.01 - h], 1.0);
    // 0.3 and 3.2 tolerances along.
    assert!(is_passed(&from_under(1e-15), 5e-3, Point2::ORIGIN));
    assert!(!is_passed(&from_under(1e-13), 5e-3, Point2::ORIGIN));
    // The end stands back from the side: 0.3 along is over the tolerance from the end or not.
    let back = |d: f64| {
        let end = Point3::new(X - d * TOL, 0.0, 0.0);
        is_passed_from(&from_under(1e-15), 5e-3, Point2::ORIGIN, end)
    };
    assert!(back(0.5));
    assert!(!back(0.8));
}

/// A point on one long side of a chart far narrower than it is long is not next to a stretch
/// that ends on the other.
#[test]
fn a_stretch_on_a_narrow_chart_s_other_side_keeps_the_start() {
    let v = 1e-9;
    let net = sheet(&[], &[0.0, 0.0, 0.01 / 3.0, 0.01], v);
    assert!(is_passed(&net, 5e-3, Point2::ORIGIN));
    assert!(!is_passed(&net, 5e-3, Point2::new(0.0, v)));
}

/// A touch answers for the start it is at and for no other, whichever was found first.
#[test]
fn a_touch_at_one_start_does_not_answer_for_another() {
    let [a, b, far] = [0.0, 1.0, 2.0].map(|x| Point3::new(x, 0.0, 0.0));
    let touching = |at: &[Point3]| Traced {
        touches: at
            .iter()
            .map(|&point| Touch {
                point,
                uv: [Point2::ORIGIN; 2],
            })
            .collect(),
        ..Traced::default()
    };
    // With no curve in the answer, a start that is not shown to be a meeting is asked for alike.
    let loses = |t: &Traced, left: &[Point3]| {
        let [shown, unshown] = [true, false].map(|shown| {
            let left: Vec<Start> = left
                .iter()
                .map(|&point| Start {
                    point,
                    shown,
                    uv: [Point2::ORIGIN; 2],
                })
                .collect();
            let kept = held(
                t.clone(),
                &left,
                TOL,
                |_, _, _| panic!("no curve to be joined to"),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            kept.unwrap().is_none()
        });
        assert_eq!(shown, unshown);
        shown
    };
    for left in [[a, b], [b, a]] {
        for at in [&[][..], &[a], &[b], &[far], &[a, far]] {
            assert!(loses(&touching(at), &left), "{at:?}");
        }
        assert!(!loses(&touching(&[a, b]), &left));
        assert!(!loses(&touching(&[b, far, a]), &left));
    }
    assert!(!loses(&touching(&[]), &[]));
}
