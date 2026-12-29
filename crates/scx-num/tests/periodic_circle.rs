// Written for solidcorex. Apache-2.0.
//! [`PeriodicExtent1d`] against a plain model of the circle: an arc is every place reached going
//! forward from its start, no further than its length, and two arcs are one where no place between
//! them is farther than the tolerance from both. The ends lie on a few places of the circle and up to
//! two tolerances beside them, exactly one tolerance among those.
//!
//! Not asked, as the type does not answer it: `0` and the period are one place of the circle and two
//! values to it, so two extents that meet only there are apart, and one that ends at one of them does
//! not hold the other.
#![allow(clippy::unwrap_used, clippy::float_cmp)]

use scx_num::periodic_extent1d::PeriodicExtent1d;
use scx_num::tol::ScaledZero;

const PERIOD: f64 = 12.0;

#[derive(Clone, Copy, Debug)]
struct Arc {
    from: f64,
    to: f64,
}

impl Arc {
    /// Whether `v` is on the arc, or within `by` of an end of it.
    fn holds(self, v: f64, by: f64) -> bool {
        let length = if self.to >= self.from {
            self.to - self.from
        } else {
            PERIOD - self.from + self.to
        };
        let on = (v - self.from).rem_euclid(PERIOD);
        on <= length + by || on >= PERIOD - by
    }

    /// The extent, the whole period where the type's own rule says so.
    fn extent(self) -> PeriodicExtent1d {
        let mut e = PeriodicExtent1d::full(PERIOD);
        e.set_min_max(self.from, self.to, None, true).unwrap();
        e
    }

    /// Whether an end is within two tolerances of the seam.
    fn at_seam(self, sz: f64) -> bool {
        [self.from, self.to]
            .iter()
            .any(|&v| v <= 2.0 * sz || v >= PERIOD - 2.0 * sz)
    }
}

/// The ends, and the arcs between them. Ends that agree to the tolerance the wrong way round are a
/// point by the type's own rule and the whole circle by the model's, and are left out.
fn arcs(sz: f64) -> (Vec<f64>, Vec<Arc>) {
    let mut ends: Vec<f64> = [0.0, 3.0, 5.0, 8.0, PERIOD]
        .iter()
        .flat_map(|at| [-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0].map(|k| at + k * sz))
        .filter(|v| (0.0..=PERIOD).contains(v))
        .collect();
    ends.sort_by(f64::total_cmp);
    let arcs = ends
        .iter()
        .flat_map(|&from| ends.iter().map(move |&to| Arc { from, to }))
        .filter(|a| !(a.from > a.to && a.from - a.to <= 1.5 * sz))
        .collect();
    (ends, arcs)
}

/// Places well away from every end.
fn places() -> impl Iterator<Item = f64> {
    (0..12).map(|k| f64::from(k) + 0.5)
}

#[test]
fn an_extent_and_its_complement_cover_what_the_arcs_do() {
    let sz = PERIOD.scaled_zero();
    let (ends, arcs) = arcs(sz);
    for a in &arcs {
        let e = a.extent();
        for v in places() {
            assert_eq!(e.contains_value(v), a.holds(v, 0.0), "{a:?} {v}");
        }
        for &v in &ends {
            let seam = v <= 2.0 * sz || v >= PERIOD - 2.0 * sz;
            if a.holds(v, 0.4 * sz) && !(seam && a.at_seam(sz)) {
                assert!(e.contains_value(v), "{a:?} leaves {v} out");
            }
            if !a.holds(v, 1.6 * sz) {
                assert!(!e.contains_value(v), "{a:?} lets {v} in");
            }
        }
        let mut c = e;
        c.complement();
        for v in places().filter(|_| !c.is_full_period()) {
            assert_eq!(c.contains_value(v), !a.holds(v, 0.0), "{a:?} {c:?} {v}");
        }
        if places().any(|v| a.holds(v, 0.0)) {
            assert!(!c.is_full_period(), "{a:?}");
        }
    }
    let mut seam = Arc {
        from: PERIOD,
        to: 0.0,
    }
    .extent();
    seam.complement();
    assert!(
        seam.is_full_period(),
        "the complement of the point on the seam"
    );
}

#[test]
fn the_union_of_two_arcs_covers_what_they_do() {
    let sz = PERIOD.scaled_zero();
    let (ends, arcs) = arcs(sz);
    let between = ends.windows(2).map(|w| 0.5 * (w[0] + w[1]));
    let fine: Vec<f64> = ends.iter().copied().chain(between).collect();
    for a in &arcs {
        for b in &arcs {
            let mut e = a.extent();
            let done = e.add_interval(b.from, b.to, true);
            let meet = |by: f64| {
                a.holds(b.from, by) || a.holds(b.to, by) || b.holds(a.from, by) || b.holds(a.to, by)
            };
            if done.is_err() {
                assert_eq!(e, a.extent(), "{a:?} {b:?}: changed by a refusal");
                if !(a.at_seam(sz) && b.at_seam(sz)) {
                    assert!(!meet(0.4 * sz), "{a:?} {b:?}: apart, though they meet");
                }
                continue;
            }
            assert!(meet(1.6 * sz), "{a:?} {b:?}: {e:?}, though they are apart");
            for v in places() {
                let on = a.holds(v, 0.0) || b.holds(v, 0.0);
                assert_eq!(e.contains_value(v), on, "{a:?} {b:?}: {e:?} at {v}");
            }
            let closed = |by: f64| fine.iter().all(|&v| a.holds(v, by) || b.holds(v, by));
            if closed(0.4 * sz) {
                assert!(e.is_full_period(), "{a:?} {b:?}: {e:?} is the whole circle");
            }
            if !closed(1.1 * sz) {
                assert!(!e.is_full_period(), "{a:?} {b:?}: a gap is lost");
            }
        }
    }
}

/// The point on the seam in both its forms: a span is added to it, or refused and the point left.
#[test]
fn a_span_is_added_to_the_point_on_the_seam() {
    let sz = PERIOD.scaled_zero();
    let (_, arcs) = arcs(sz);
    for (min, max) in [(0.0, PERIOD), (PERIOD, 0.0), (0.4 * sz, PERIOD - 0.4 * sz)] {
        let point = PeriodicExtent1d::from_parts(min, max, PERIOD, false);
        for b in &arcs {
            let mut e = point;
            if e.add_interval(b.from, b.to, true).is_err() {
                assert_eq!(e, point, "{b:?}: changed by a refusal");
                assert!(!b.holds(0.0, 0.4 * sz), "{b:?}: apart, though they meet");
                continue;
            }
            assert!(
                b.holds(0.0, 1.6 * sz),
                "{b:?}: {e:?}, though they are apart"
            );
            for v in places() {
                assert_eq!(e.contains_value(v), b.holds(v, 0.0), "{b:?}: {e:?} at {v}");
            }
            let whole = b.extent().is_full_period();
            assert!(
                !e.is_full_period() || whole || b.at_seam(sz),
                "{b:?}: {e:?}"
            );
        }
    }
}

/// A gap in the circle is there or not by its length alone: a point in the extent added to it, or
/// the extent to the point, says it is the whole circle where the gap is no more than the
/// tolerance, whichever way the span is given and wherever the gap lies, the seam in it or not.
#[test]
fn a_gap_is_lost_only_up_to_the_tolerance() {
    let sz = PERIOD.scaled_zero();
    // the gap in tolerances, and the part of it after the place it lies at
    let mut gaps = vec![(1.0, 0.0), (1.0, 1.0), (1.5, 0.5)];
    for k in [0.5, 0.99, 1.01, 1.5, 1.99, 2.5] {
        gaps.extend([0.0, 0.25, 0.5, 1.0].map(|part| (k, part)));
    }
    for (k, part) in gaps {
        let (after, before) = (k * part * sz, k * (1.0 - part) * sz);
        for (from, to, inside) in [
            (after, PERIOD - before, 6.0),
            (3.0 + after, 3.0 - before, 9.0),
        ] {
            let what = format!("{k} {part} at {from}");
            let mut extent = PeriodicExtent1d::full(PERIOD);
            extent.set_min_max(from, to, None, false).unwrap();
            let point = PeriodicExtent1d::from_parts(inside, inside, PERIOD, false);
            for forward in [true, false] {
                let (mut e, mut p) = (extent, point);
                e.add_interval(inside, inside, forward).unwrap();
                let (x, y) = if forward { (from, to) } else { (to, from) };
                p.add_interval(x, y, forward).unwrap();
                for (order, mut u) in [("extent", e), ("point", p)] {
                    assert_eq!(
                        u.is_full_period(),
                        k <= 1.0,
                        "{what} {order} {forward}: {u:?}"
                    );
                    if k > 1.0 {
                        assert_eq!((u.min(), u.max()), (from, to), "{what} {order} {forward}");
                    }
                    u.complement();
                    assert_eq!(u.is_empty(), k <= 1.0, "{what} {order} {forward}: {u:?}");
                }
            }
        }
    }
    // the same span on its own
    for (k, whole) in [(0.99, true), (1.5, false)] {
        let mut e = PeriodicExtent1d::from_parts(1.0, 1.0, PERIOD, false);
        e.complement();
        e.complement();
        assert!(e.is_empty());
        e.add_interval(0.5 * k * sz, PERIOD - 0.5 * k * sz, true)
            .unwrap();
        assert_eq!(e.is_full_period(), whole, "{k} added to nothing: {e:?}");
    }
}

/// Two ends that agree to the tolerance the wrong way round: `set_min_max` is told whether they are
/// a point or the whole circle, and keeps to it. The point takes in one beside either of its ends,
/// refuses one apart and is left as it was.
#[test]
fn a_point_declared_with_its_ends_the_wrong_way_round_stays_a_point() {
    let sz = PERIOD.scaled_zero();
    let (from, to) = (3.0 + 0.5 * sz, 3.0);
    let mut point = PeriodicExtent1d::full(PERIOD);
    point.set_min_max(from, to, None, true).unwrap();
    assert_eq!((point.min(), point.max()), (to, from));
    assert!((point.mid() - 3.0).abs() < sz);
    let mut other = point;
    other.complement();
    assert!(other.is_full_period());
    for v in [3.0 + 1.25 * sz, 3.0 - 0.75 * sz] {
        assert!(point.contains_value(v));
        for forward in [true, false] {
            let mut e = point;
            e.add_interval(v, v, forward).unwrap();
            assert_eq!((e.min(), e.max()), (to.min(v), from.max(v)));
            assert!(!e.is_full_period() && !e.contains_value(6.0), "{v}: {e:?}");
            assert!(e.contains_value(from) && e.contains_value(to) && e.contains_value(v));
        }
    }
    let mut e = point;
    assert!(e.add_interval(9.0, 9.0, true).is_err());
    assert_eq!(e, point);
    e.set_min_max(from, to, None, false).unwrap();
    assert_eq!(e, PeriodicExtent1d::full(PERIOD));
}

/// A span has a direction: from a little past `3` forward to `3` it is the whole circle, whatever it
/// is added to and whichever way it is given, and from `3` forward to a little past it a point.
#[test]
fn a_span_that_nearly_closes_is_the_whole_circle() {
    let sz = PERIOD.scaled_zero();
    let empty = PeriodicExtent1d::from_parts(
        scx_num::math::BIG_DOUBLE,
        -scx_num::math::BIG_DOUBLE,
        PERIOD,
        false,
    );
    assert!(empty.is_empty());
    let nine = PeriodicExtent1d::from_parts(9.0, 9.0, PERIOD, false);
    let (past, at) = (3.0 + 0.5 * sz, 3.0);
    for extent in [empty, nine] {
        // the same span forward and backward
        for (x, y, forward) in [(past, at, true), (at, past, false)] {
            let mut e = extent;
            e.add_interval(x, y, forward).unwrap();
            assert_eq!(e, PeriodicExtent1d::full(PERIOD), "{extent:?} {forward}");
        }
        // the point between them, forward and backward
        for (x, y, forward) in [(at, past, true), (past, at, false)] {
            let mut e = extent;
            if extent.is_empty() {
                e.add_interval(x, y, forward).unwrap();
                assert_eq!(e, PeriodicExtent1d::from_parts(at, past, PERIOD, false));
            } else {
                assert!(e.add_interval(x, y, forward).is_err());
                assert_eq!(e, extent);
            }
        }
        // a gap over the tolerance stays
        let mut e = extent;
        e.add_interval(3.0 + 1.5 * sz, 3.0, true).unwrap();
        assert!(!e.is_full_period() && e.contains_value(6.0), "{e:?}");
    }
}

/// Nothing is called contained that is not.
#[test]
fn an_extent_lies_only_in_what_covers_it() {
    let (_, arcs) = arcs(PERIOD.scaled_zero());
    for a in &arcs {
        for b in &arcs {
            if a.extent().is_contained_by(&b.extent()) {
                let covered = places().all(|v| !a.holds(v, 0.0) || b.holds(v, 0.0));
                assert!(covered, "{a:?} is not in {b:?}");
            }
        }
    }
}
