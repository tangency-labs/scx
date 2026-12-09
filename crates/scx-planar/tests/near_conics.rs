// Written for solidcorex. Apache-2.0.
//! PF2411: crossings of two conics closer than the resolution. Two arcs of circles or
//! ellipses `1e-13` to `2e-11` apart (moved, turned or grown) cross at an angle of that
//! order, or touch, so `F` is lost to rounding over a stretch far longer than the resolution.
//! The halving cut that stretch to leaves of the resolution: work in its length over the
//! resolution (32611 units at `1e-6` for an ellipse moved `1e-11`, 33 million at `1e-9`; a
//! near tangency 3.7 million at `1e-6`). Rolle now settles it from `F'` and `F''`, in tens
//! of units at either resolution, with the same meets. Every expected place is a closed form.
//! solidcore reads these pairs as one overlap instead:
//! bug:near-coincident-conics-meet-not-overlap.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, atan2, cos, hypot, sin, tan};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Crossings, Curve2, crossings};

/// Work for one call; the halving took 32611 to 33 million units on these. Rolle's searches
/// halve to the resolution, so the work goes as its logarithm: the touch takes 161 units at
/// `1e-6` and 201 at `1e-9`.
const WORK: u64 = 400;

const CENTRE: Point2 = Point2::new(3.0, -2.0);

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res(r: f64) -> Resolution {
    Resolution::new(Length::from_mm(r)).unwrap()
}

/// The arc `c + u cos t + v sin t` over `[a, b]` (at most a quarter turn) as a rational
/// quadratic: apex `c + (u cos m + v sin m) / cos h`, weight `cos h`.
fn arc(c: Point2, u: [f64; 2], v: [f64; 2], a: f64, b: f64) -> Curve2 {
    let at = |t: f64| {
        p(
            c.x + u[0] * cos(t) + v[0] * sin(t),
            c.y + u[1] * cos(t) + v[1] * sin(t),
        )
    };
    let (h, m) = (0.5 * (b - a), 0.5 * (a + b));
    Curve2::Conic {
        start: at(a),
        apex: p(
            c.x + (u[0] * cos(m) + v[0] * sin(m)) / cos(h),
            c.y + (u[1] * cos(m) + v[1] * sin(m)) / cos(h),
        ),
        end: at(b),
        weight: cos(h),
    }
}

fn circle(c: Point2, r: f64, a: f64, b: f64) -> Curve2 {
    arc(c, [r, 0.0], [0.0, r], a, b)
}

/// The quarter circle of radius 20 about [`CENTRE`] from angle 0: the first curve of every
/// circle case. Its parameter at angle `th` (`tan((th - m) / 2) = tan(h / 2) (2 t - 1)`, the
/// rational quadratic's own).
fn quarter() -> Curve2 {
    circle(CENTRE, 20.0, 0.0, FRAC_PI_2)
}

fn quarter_t(th: f64) -> f64 {
    0.5 + 0.5 * tan(0.5 * (th - FRAC_PI_4)) / tan(0.5 * FRAC_PI_4)
}

/// The crossings both ways round, with the units of the first; the second's are the
/// first's swapped.
fn both(a: &Curve2, b: &Curve2, r: Resolution) -> (Crossings, u64) {
    let mut budget = Budget::new(WORK);
    let ab = crossings(a, b, r, &mut budget, &Stop::new()).unwrap();
    let ba = crossings(b, a, r, &mut Budget::new(WORK), &Stop::new()).unwrap();
    assert_eq!(ab.meets.len(), ba.meets.len(), "{ab:?} {ba:?}");
    for (x, y) in ab.meets.iter().zip(&ba.meets) {
        assert_eq!((x.a, x.b, x.multiplicity), (y.b, y.a, y.multiplicity));
    }
    (ab, budget.used())
}

/// Two circles of radius 20, the second's centre `1e-11` off along `(1, -1)`: they cross on
/// the line through the centres' middle square to that, at 45 degrees on the quarter, at an
/// angle of `7e-13`. One simple crossing, its bracket holding the quarter's parameter there,
/// in a few units (104089 by halving at `1e-6`).
#[test]
fn circles_closer_than_the_resolution_cross_once_where_the_closed_form_says() {
    let b = circle(p(CENTRE.x + 1e-11, CENTRE.y - 1e-11), 20.0, 0.3, 1.9);
    for r in [res(1e-6), res(1e-9)] {
        let (c, units) = both(&quarter(), &b, r);
        assert!(c.overlaps.is_empty(), "{c:?}");
        let [m] = c.meets[..] else { panic!("{c:?}") };
        assert_eq!((m.multiplicity, m.exact), (1, true), "{m:?}");
        let t = quarter_t(FRAC_PI_4);
        assert!(m.a[0] <= t && t <= m.a[1], "{m:?} {t}");
        assert!(units <= 10, "{units}");
    }
}

/// An ellipse (semi-axes 20 and 12) against itself moved `1e-11` or `1e-13` along its major
/// axis, or turned `1e-12` about its centre: either crosses the first at the ends of its
/// minor axis, here the first arc's end (t = 1, at (3, 10)), and nowhere else on the arcs.
/// One meet holding that end (32611, 3943049 and 16631 units by halving at `1e-6`; 33
/// million and more at `1e-9`).
#[test]
fn ellipses_moved_or_turned_by_less_than_the_resolution_meet_once_at_the_minor_vertex() {
    let (u, v) = ([20.0, 0.0], [0.0, 12.0]);
    let turn = |r: [f64; 2], t: f64| [r[0] * cos(t) - r[1] * sin(t), r[0] * sin(t) + r[1] * cos(t)];
    let a = arc(CENTRE, u, v, 0.0, FRAC_PI_2);
    let others = [
        arc(p(CENTRE.x + 1e-11, CENTRE.y), u, v, 0.3, 1.9),
        arc(p(CENTRE.x + 1e-13, CENTRE.y), u, v, 0.3, 1.9),
        arc(CENTRE, turn(u, 1e-12), turn(v, 1e-12), 0.3, 1.9),
    ];
    for b in &others {
        for r in [res(1e-6), res(1e-9)] {
            let (c, units) = both(&a, b, r);
            assert!(c.overlaps.is_empty(), "{c:?}");
            let [m] = c.meets[..] else { panic!("{c:?}") };
            assert_eq!(m.multiplicity, 1, "{m:?}");
            assert_eq!(m.a[1], 1.0, "{m:?}");
            let top = p(3.0, 10.0);
            let dist = hypot(m.at.x - top.x, m.at.y - top.y);
            // On both arcs to the resolution: on the first by its evaluation, near the vertex
            // in angle as far as the stretch lost to rounding reaches.
            assert!(dist < 1.0, "{m:?}");
            assert!(units <= 50, "{units}");
        }
    }
}

/// Circles tangent inside to within the resolution: the second of radius `20 + 2e-11 + e`
/// about a centre `2e-11` off along 225 degrees, so with `e = 0` it touches the quarter at 45
/// degrees from outside; with `e = -1e-13` it crosses it twice, `phi` either side of 45
/// degrees with `cos(phi) = 1 + e/d + e/r + e^2 / 2dr` (`d = 2e-11`, `r = 20`); with
/// `e = 1e-13` it holds the quarter inside, no meet. The touch is one meet of multiplicity 2
/// holding 45 degrees (3698467 units by halving at `1e-6`).
#[test]
fn circles_tangent_to_within_the_resolution_touch_once_or_cross_where_the_closed_form_says() {
    let (d, r0) = (2e-11, 20.0);
    let centre = p(CENTRE.x - d * cos(FRAC_PI_4), CENTRE.y - d * sin(FRAC_PI_4));
    for r in [res(1e-6), res(1e-9)] {
        let touch = circle(centre, r0 + d, 0.3, 1.9);
        let (c, units) = both(&quarter(), &touch, r);
        assert!(c.overlaps.is_empty(), "{c:?}");
        let [m] = c.meets[..] else { panic!("{c:?}") };
        assert_eq!(m.multiplicity, 2, "{m:?}");
        let t = quarter_t(FRAC_PI_4);
        assert!(m.a[0] <= t && t <= m.a[1], "{m:?} {t}");
        assert!(units <= 250, "{units}");

        let e = -1e-13;
        let cross = circle(centre, r0 + d + e, 0.3, 1.9);
        let (c, units) = both(&quarter(), &cross, r);
        let phi = acos(1.0 + e / d + e / r0 + e * e / (2.0 * d * r0));
        assert_eq!(c.meets.len(), 2, "{c:?}");
        for (m, th) in c.meets.iter().zip([FRAC_PI_4 - phi, FRAC_PI_4 + phi]) {
            assert_eq!((m.multiplicity, m.exact), (1, true), "{m:?}");
            let t = quarter_t(th);
            assert!(m.a[0] <= t && t <= m.a[1], "{m:?} {t}");
            let at = atan2(m.at.y - CENTRE.y, m.at.x - CENTRE.x);
            assert!((at - th).abs() < 0.05, "{m:?} {th}");
        }
        assert!(units <= 50, "{units}");

        let apart = circle(centre, r0 + d - e, 0.3, 1.9);
        let (c, _) = both(&quarter(), &apart, r);
        assert_eq!(c, Crossings::default());
    }
}
