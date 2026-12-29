// Written for solidcorex. Apache-2.0.
// Ported from solidcore-nurbs `form_fill/ring.rs` (`ring_sides`, pin #27981).
//! Where the four sides of a ring fill ([`IsoLayout::Ring`](super::IsoLayout::Ring)) start on a
//! loop of fewer than three corners: four stretches of the loop of about one length, every
//! corner ending one (the pin's `form_fill::ring::ring_sides`).
//!
//! The lengths are measured along the edges by chords ([`RING_LENGTH_SAMPLES`] an edge). They only
//! place the breaks: each side is exactly its pieces of the edges, whatever their lengths.
//!
//! - **Two corners**: both are breaks, and the other two share out the stretches between them
//!   as evenly as the stretches allow. **One corner**: a quarter of the length each from it.
//! - **No corner**: a quarter of the length each from the loop's start.
//! - A break near a vertex ([`SNAP_SHARE`] of a side) is that vertex, and one near an edge's
//!   own knot is that knot, so no patch gets a sliver of a span: equations over a cut a
//!   rounding off a knot are too ill-conditioned to solve (#27981).

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;

use crate::nurbs_form::circle_form;

/// Chords an edge's length is measured by (the pin's `RING_LENGTH_SAMPLES`).
pub const RING_LENGTH_SAMPLES: usize = 64;

/// The share of a side's length within which a break is moved onto a vertex or a knot (the
/// pin's `RING_SNAP_SHARE`).
const SNAP_SHARE: f64 = 0.1;

/// An edge of the loop: `curve` over `interval`, run by `sense` the loop's way round.
#[derive(Debug, Clone, Copy)]
pub struct RingEdge<'a> {
    /// The edge's curve.
    pub curve: &'a Curve,
    /// Its interval.
    pub interval: Extent1d,
    /// Which way the loop runs it.
    pub sense: Sense,
}

impl RingEdge<'_> {
    /// The curve's parameter at the fraction `f` of the edge's run.
    fn at(&self, f: f64) -> f64 {
        let (a, b) = (self.interval.min(), self.interval.max());
        match (self.sense, f >= 1.0) {
            (Sense::Forward, true) => b,
            (Sense::Reversed, true) => a,
            (Sense::Forward, false) => a + (b - a) * f,
            (Sense::Reversed, false) => b - (b - a) * f,
        }
    }

    /// The fraction of the run at the fraction `x` of the interval.
    fn run(&self, x: f64) -> f64 {
        match self.sense {
            Sense::Forward => x,
            Sense::Reversed => 1.0 - x,
        }
    }

    /// The knot inside the edge nearest `along` by the length `table` of the edge, with its
    /// distance: the fraction of the run at it, and the knot itself where the curve has it (a
    /// NURBS curve's own; the joints of a circle's held form are no parameters of the circle).
    /// Of knots as near, the first of the run; of knots at one fraction, the lowest.
    fn nearest_knot(&self, table: &[(f64, f64)], along: f64) -> Option<((f64, Option<f64>), f64)> {
        let off = |x: f64| (between(table, |t| t.0, |t| t.1, x) - along).abs();
        match self.curve {
            Curve::Nurbs(n) => {
                let (a, b) = (self.interval.min(), self.interval.max());
                let knots = n.knots();
                let from = knots.partition_point(|k| *k <= a);
                let count = knots.partition_point(|k| *k < b).saturating_sub(from);
                // the `i`th of the run
                let knot = |i: usize| {
                    let j = match self.sense {
                        Sense::Forward => i,
                        Sense::Reversed => count - 1 - i,
                    };
                    knots.get(from + j).copied().unwrap_or(b)
                };
                let at = |i: usize| self.run((knot(i) - a) / (b - a));
                let i = nearest(
                    count,
                    at,
                    |x| between(table, |t| t.0, |t| t.1, x) < along,
                    off,
                )?;
                let x = at(i);
                // Fractions that round to one: the lowest knot, last of a reversed run.
                let i = match self.sense {
                    Sense::Forward => i,
                    Sense::Reversed => first(i, count, |j| at(j) > x) - 1,
                };
                Some(((x, Some(knot(i))), off(x)))
            }
            // A quarter turn or less a span: a handful of joints.
            Curve::Circle(c) => circle_form(c, self.interval)
                .ok()?
                .knots()
                .iter()
                .map(|x| self.run(*x))
                .filter(|x| *x > 0.0 && *x < 1.0)
                .map(|x| ((x, None), off(x)))
                .min_by(|p, q| p.1.total_cmp(&q.1).then(p.0.0.total_cmp(&q.0.0))),
            _ => None,
        }
    }
}

/// The first of `from..to` where `holds`, which once true stays true; `to` where none does.
fn first(from: usize, to: usize, holds: impl Fn(usize) -> bool) -> usize {
    let (mut lo, mut hi) = (from, to);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if holds(mid) {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    lo
}

/// Of `count` places in order, the fraction of the run at each by `at`, the one of least `off`
/// strictly inside the run, and the first of those as near. `before` says whether a fraction
/// lies short of the place looked for; `off` falls to there and rises after. By binary search:
/// a curve may have any number of knots.
fn nearest(
    count: usize,
    at: impl Fn(usize) -> f64,
    before: impl Fn(f64) -> bool,
    off: impl Fn(f64) -> f64,
) -> Option<usize> {
    let from = first(0, count, |i| at(i) > 0.0);
    let to = first(from, count, |i| at(i) >= 1.0);
    let past = first(from, to, |i| !before(at(i)));
    let right = (past < to).then(|| (past, off(at(past))));
    let left = (past > from).then(|| {
        let least = off(at(past - 1));
        (first(from, past, |i| off(at(i)) <= least), least)
    });
    match (left, right) {
        (Some(l), Some(r)) => Some(if l.1 <= r.1 { l.0 } else { r.0 }),
        (l, r) => l.or(r).map(|x| x.0),
    }
}

/// Where a side of the ring starts on the loop.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RingBreak {
    /// The edge it lies on.
    pub edge: usize,
    /// The fraction of the edge's run (0: the edge's start).
    pub at: f64,
    /// The curve's own knot there, where the break was put on one: the parameter to cut at.
    /// The fraction gives it back only to a few roundings, and an end a rounding off a knot
    /// leaves a span of that rounding.
    pub knot: Option<f64>,
}

/// The samples of the loop: per edge, the fraction of its run and the length along the loop to
/// there.
type Tables = Vec<Vec<(f64, f64)>>;

/// The breaks of the ring's four sides on the loop `edges` (each ending where the next starts),
/// in order from the first.
/// `corner[k]` says whether the loop turns where edge `k` starts. The caller pays for
/// [`RING_LENGTH_SAMPLES`] points an edge; the knots are only searched. `None` for a loop of three or
/// more corners, of no length, or whose breaks are not four distinct points in order.
#[must_use]
pub fn ring_breaks(edges: &[RingEdge<'_>], corner: &[bool]) -> Option<[RingBreak; 4]> {
    let n = edges.len();
    let tables = lengths(edges);
    let total = tables.last()?.last()?.1;
    if !(total.is_finite() && total > 0.0) {
        return None;
    }
    let start = |k: usize| tables.get(k).and_then(|t| t.first()).map_or(0.0, |x| x.1);
    let corners: Vec<f64> = (0..n)
        .filter(|k| corner.get(*k).copied().unwrap_or(false))
        .map(start)
        .collect();
    // The breaks as lengths along the loop from its start, and whether each is a corner.
    let breaks: Vec<(f64, bool)> = match *corners.as_slice() {
        [] => (0..4)
            .map(|i| (total * f64::from(i) / 4.0, false))
            .collect(),
        [first] => (0..4)
            .map(|i| ((first + total * f64::from(i) / 4.0) % total, i == 0))
            .collect(),
        [first, second] => {
            let (a, b) = (second - first, total - (second - first));
            // The two other breaks: both in one stretch or one in each, whichever is most even.
            let spread = |(x, y): (u8, u8)| {
                let (p, q) = (a / f64::from(x + 1), b / f64::from(y + 1));
                p.max(q) / p.min(q)
            };
            let (x, y) = [(2, 0), (1, 1), (0, 2)]
                .into_iter()
                .min_by(|p, q| spread(*p).total_cmp(&spread(*q)))?;
            let inside = |from: f64, over: f64, count: u8| {
                (0..=count).map(move |i| {
                    let s = from + over * f64::from(i) / f64::from(count + 1);
                    (s % total, i == 0)
                })
            };
            inside(first, a, x).chain(inside(second, b, y)).collect()
        }
        _ => return None,
    };
    let near = SNAP_SHARE * total / 4.0;
    let vertex_break = |edge: usize| RingBreak {
        edge,
        at: 0.0,
        knot: None,
    };
    let mut out = [vertex_break(0); 4];
    for (slot, (along, is_corner)) in out.iter_mut().zip(breaks) {
        let (vertex, gap) = (0..n)
            .map(|k| {
                let d = (start(k) - along).abs();
                (k, d.min(total - d))
            })
            .min_by(|x, y| x.1.total_cmp(&y.1))?;
        if is_corner || gap <= near {
            *slot = vertex_break(vertex);
            continue;
        }
        let k = (0..n).rev().find(|k| start(*k) <= along)?;
        let table = tables.get(k)?;
        let f = between(table, |x| x.1, |x| x.0, along);
        // The edge's own knot nearest along it.
        let knot = edges
            .get(k)?
            .nearest_knot(table, along)
            .filter(|(_, d)| *d <= near);
        let (at, knot) = knot.map_or((f, None), |(x, _)| x);
        *slot = RingBreak { edge: k, at, knot };
    }
    // Four distinct breaks in order round the loop: at most one step back over the start.
    let back = out
        .iter()
        .zip(out.iter().cycle().skip(1))
        .filter(|(p, q)| (q.edge, q.at.to_bits()) <= (p.edge, p.at.to_bits()))
        .count();
    (back == 1).then_some(out)
}

/// Per edge, its samples at [`RING_LENGTH_SAMPLES`] even steps of its run, the length along the loop
/// (by chords) to each.
fn lengths(edges: &[RingEdge<'_>]) -> Tables {
    let mut from = 0.0;
    edges
        .iter()
        .map(|e| {
            let mut last: Option<Point3> = None;
            (0..=RING_LENGTH_SAMPLES)
                .map(|i| {
                    let f = i as f64 / RING_LENGTH_SAMPLES as f64;
                    let p = e.curve.point(e.at(f));
                    from += last.map_or(0.0, |q| q.distance(p));
                    last = Some(p);
                    (f, from)
                })
                .collect()
        })
        .collect()
}

/// The value of `out` where `by` reaches `at`, straight between the samples of `table`, both
/// never falling along it: never past the later sample, so a larger `at` never gives less.
fn between<T>(table: &[T], by: impl Fn(&T) -> f64, out: impl Fn(&T) -> f64, at: f64) -> f64 {
    let i = table
        .partition_point(|x| by(x) < at)
        .clamp(1, table.len().saturating_sub(1).max(1));
    let (Some(a), Some(b)) = (table.get(i - 1), table.get(i)) else {
        return 0.0;
    };
    let (x0, x1) = (by(a), by(b));
    let f = if x1 > x0 {
        ((at - x0) / (x1 - x0)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (out(a) + (out(b) - out(a)) * f).min(out(b))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use core::f64::consts::TAU;
    use core::sync::atomic::{AtomicUsize, Ordering::Relaxed};

    use scx_curve::Circle;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    fn circle() -> Curve {
        let c = Circle::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
        Curve::Circle(c)
    }

    fn edge(curve: &Curve, a: f64, b: f64) -> RingEdge<'_> {
        RingEdge {
            curve,
            interval: Extent1d::new(a, b).unwrap(),
            sense: Sense::Forward,
        }
    }

    fn place(b: RingBreak) -> (usize, f64) {
        (b.edge, b.at)
    }

    /// A break beside a knot carries the knot itself, on a chart far from zero whose fractions
    /// do not give it back, and two knots one step of that chart (2^-18) apart stay two: the
    /// outline of a unit square from a corner, a knot at each of the others, the first of them
    /// doubled one step on.
    #[test]
    fn a_break_on_a_knot_carries_the_knot() {
        // 2^34, its step 2^-18, and a third to that step.
        let (a, step) = (17_179_869_184.0, 1.0 / 262_144.0);
        let third = a + 87_381.0 * step;
        for base in [0.0, a] {
            let inner = [
                base + (third - a),
                base + (third - a) + step,
                base + 0.5,
                base + 0.75,
            ];
            let mut knots = vec![base, base];
            knots.extend(inner);
            knots.extend([base + 1.0, base + 1.0]);
            let points = vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1e-6, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0],
            ];
            let net = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
            let c = Curve::Nurbs(net.into());
            for sense in [Sense::Forward, Sense::Reversed] {
                let e = RingEdge {
                    curve: &c,
                    interval: Extent1d::new(base, base + 1.0).unwrap(),
                    sense,
                };
                let mut own = inner;
                if sense == Sense::Reversed {
                    own.reverse();
                }
                let tables = lengths(&[e]);
                for knot in own {
                    let x = e.run(knot - base);
                    let along = between(&tables[0], |t| t.0, |t| t.1, x);
                    let got = e.nearest_knot(&tables[0], along).unwrap();
                    assert_eq!(got, ((x, Some(knot)), 0.0), "{sense:?}");
                }
                let got = ring_breaks(&[e], &[false]).unwrap();
                assert_eq!((got[0].at, got[0].knot), (0.0, None));
                for b in &got[1..] {
                    let knot = b.knot.unwrap();
                    assert!(inner.contains(&knot), "{b:?}");
                }
            }
        }
    }

    /// The knot found by search is the one a scan of every knot finds, ties and all: on a closed
    /// edge of 20,000 knots, some of them double and some so close that their fractions round
    /// to one, on the whole of it and on a trim, both ways round. Only a few knots are read.
    #[test]
    fn a_dense_edge_s_knot_is_searched_for() {
        let mut inner: Vec<f64> = (1..20_000_u32).map(|i| f64::from(i) / 20_000.0).collect();
        for i in [5_000, 10_000, 15_000] {
            let k: f64 = inner[i];
            inner.extend([k, k.next_up(), k.next_up().next_up()]);
        }
        // near zero, where many knots have one distance from the end of a reversed run
        inner.extend([1e-30, 2e-30, 1e-20]);
        inner.sort_by(f64::total_cmp);
        let ends = [0.0, 0.0, 0.0];
        let knots = [&ends[..], &inner[..], &ends.map(|_| 1.0)[..]].concat();
        let n = knots.len() - 3;
        let points = (0..n)
            .map(|i| {
                let a = TAU * i as f64 / (n - 1) as f64;
                [
                    10.0 * scx_num::fmath::cos(a),
                    10.0 * scx_num::fmath::sin(a),
                    0.0,
                ]
            })
            .collect();
        let net = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
        let c = Curve::Nurbs(net.into());
        let own = inner;
        for (a, b) in [(0.0, 1.0), (0.123_456, 0.876_5), (0.300_01, 0.300_02)] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let e = RingEdge {
                    curve: &c,
                    interval: Extent1d::new(a, b).unwrap(),
                    sense,
                };
                let table = &lengths(&[e])[0];
                let total = table[RING_LENGTH_SAMPLES].1;
                let off = |x: f64, along: f64| (between(table, |t| t.0, |t| t.1, x) - along).abs();
                let mut scan: Vec<(f64, Option<f64>)> = own
                    .iter()
                    .filter(|k| a < **k && **k < b)
                    .map(|k| (e.run((k - a) / (b - a)), Some(*k)))
                    .filter(|(x, _)| *x > 0.0 && *x < 1.0)
                    .collect();
                scan.sort_by(|p, q| p.0.total_cmp(&q.0));
                let mut places: Vec<f64> = (0..=16).map(|i| total * f64::from(i) / 16.0).collect();
                // on a double knot, and midway between two
                for i in [scan.len() / 4, scan.len() / 2] {
                    let at = |i: usize| scan.get(i).map_or(0.0, |k| off(k.0, 0.0));
                    places.extend([at(i), f64::midpoint(at(i), at(i + 1))]);
                }
                for along in places {
                    let want = scan
                        .iter()
                        .map(|k| (*k, off(k.0, along)))
                        .min_by(|p, q| p.1.total_cmp(&q.1));
                    let got = e.nearest_knot(table, along);
                    assert_eq!(got, want, "{a} {b} {sense:?} {along}");
                }
            }
        }
        let read = AtomicUsize::new(0);
        let at = |i: usize| {
            read.fetch_add(1, Relaxed);
            (i + 1) as f64 / 1_000_001.0
        };
        let got = nearest(1_000_000, at, |x| x < 0.25, |x| (x - 0.25).abs());
        assert_eq!(got, Some(249_999));
        assert!(read.load(Relaxed) < 100, "{read:?}");
    }

    /// A whole circle in one edge: its breaks are its start and the joints of its
    /// held form, a quarter of it each (the pin's `a_circle_in_one_edge_breaks_at_its_quarter_knots`).
    #[test]
    fn a_circle_in_one_edge_breaks_at_its_quarter_joints() {
        let c = circle();
        let got = ring_breaks(&[edge(&c, 0.3, 0.3 + TAU)], &[false]).unwrap();
        assert_eq!(got.map(place), [(0, 0.0), (0, 0.25), (0, 0.5), (0, 0.75)]);
        assert!(got.iter().all(|b| b.knot.is_none()), "{got:?}");
    }

    /// Three thirds of a circle meeting smoothly: a quarter turn each from the start, three
    /// breaks inside arcs (the pin's `three_smooth_arcs_break_at_quarter_turns`).
    #[test]
    fn three_smooth_arcs_break_at_quarter_turns() {
        let (c, third) = (circle(), TAU / 3.0);
        let edges: Vec<_> = (0..3)
            .map(|k| edge(&c, third * f64::from(k), third * f64::from(k + 1)))
            .collect();
        let got = ring_breaks(&edges, &[false; 3]).unwrap();
        for (i, (k, f)) in got.map(place).into_iter().enumerate() {
            let angle = third * (k as f64 + f);
            assert!((angle - 0.25 * TAU * i as f64).abs() < 1e-9, "{got:?}");
        }
    }

    /// Two corners a third of the loop apart: both are breaks, the longer stretch cut in three
    /// (sides of 1/3, 2/9, 2/9, 2/9 are more even than 1/6, 1/6, 1/3, 1/3).
    #[test]
    fn two_corners_are_both_breaks() {
        let (c, third) = (circle(), TAU / 3.0);
        let edges = [edge(&c, 0.0, third), edge(&c, third, TAU)];
        let got = ring_breaks(&edges, &[true, true]).unwrap().map(place);
        assert_eq!((got[0], got[1]), ((0, 0.0), (1, 0.0)));
        assert!(
            got[2].0 == 1 && (got[2].1 - 1.0 / 3.0).abs() < 1e-9,
            "{got:?}"
        );
        assert!(
            got[3].0 == 1 && (got[3].1 - 2.0 / 3.0).abs() < 1e-9,
            "{got:?}"
        );
    }

    /// Three corners are no ring.
    #[test]
    fn three_corners_have_no_ring() {
        let (c, third) = (circle(), TAU / 3.0);
        let edges: Vec<_> = (0..3)
            .map(|k| edge(&c, third * f64::from(k), third * f64::from(k + 1)))
            .collect();
        assert_eq!(ring_breaks(&edges, &[true; 3]), None);
    }
}
