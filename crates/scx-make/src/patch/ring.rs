// Written for solidcorex. Apache-2.0.
// Ported from solidcore-nurbs `form_fill/ring.rs` (`ring_sides`, pin #27981).
//! Where the four sides of a ring fill ([`IsoLayout::Ring`](super::IsoLayout::Ring)) start on a
//! loop of fewer than three corners: four stretches of the loop of about one length, every
//! corner ending one (the pin's `form_fill::ring::ring_sides`).
//!
//! The lengths are measured along the edges by chords ([`LENGTH_SAMPLES`] an edge). They only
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
const LENGTH_SAMPLES: usize = 64;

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

    /// The knots inside the edge, in the run's order: the fraction of the run at each, and the
    /// knot itself where the curve has it (a NURBS curve's own; the joints of a circle's held
    /// form are no parameters of the circle). Knots a rounding apart stay apart.
    fn knots(&self) -> Vec<(f64, Option<f64>)> {
        let (a, b) = (self.interval.min(), self.interval.max());
        let run = |x: f64| match self.sense {
            Sense::Forward => x,
            Sense::Reversed => 1.0 - x,
        };
        let inside: Vec<(f64, Option<f64>)> = match self.curve {
            Curve::Nurbs(n) => n
                .knots()
                .iter()
                .filter(|k| a < **k && **k < b)
                .map(|k| ((k - a) / (b - a), Some(*k)))
                .collect(),
            Curve::Circle(c) => circle_form(c, self.interval).map_or(Vec::new(), |f| {
                f.knots().iter().map(|x| (*x, None)).collect()
            }),
            _ => Vec::new(),
        };
        let mut out: Vec<(f64, Option<f64>)> = inside
            .into_iter()
            .map(|(x, knot)| (run(x), knot))
            .filter(|(x, _)| *x > 0.0 && *x < 1.0)
            .collect();
        out.sort_by(|p, q| p.0.total_cmp(&q.0));
        out.dedup();
        out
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
/// `corner[k]` says whether the loop turns where edge `k` starts. `None` for a loop of three or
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
            .knots()
            .into_iter()
            .map(|x| (x, (between(table, |t| t.0, |t| t.1, x.0) - along).abs()))
            .min_by(|p, q| p.1.total_cmp(&q.1))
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

/// Per edge, its samples at [`LENGTH_SAMPLES`] even steps of its run, the length along the loop
/// (by chords) to each.
fn lengths(edges: &[RingEdge<'_>]) -> Tables {
    let mut from = 0.0;
    edges
        .iter()
        .map(|e| {
            let mut last: Option<Point3> = None;
            (0..=LENGTH_SAMPLES)
                .map(|i| {
                    let f = i as f64 / LENGTH_SAMPLES as f64;
                    let p = e.curve.point(e.at(f));
                    from += last.map_or(0.0, |q| q.distance(p));
                    last = Some(p);
                    (f, from)
                })
                .collect()
        })
        .collect()
}

/// The value of `out` where `by` reaches `at`, straight between the samples of `table`.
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
    out(a) + (out(b) - out(a)) * f
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use core::f64::consts::TAU;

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
                let own: Vec<f64> = e.knots().iter().filter_map(|k| k.1).collect();
                let mut want = inner.to_vec();
                if sense == Sense::Reversed {
                    want.reverse();
                }
                assert_eq!(own, want, "{sense:?}");
                let got = ring_breaks(&[e], &[false]).unwrap();
                assert_eq!((got[0].at, got[0].knot), (0.0, None));
                for b in &got[1..] {
                    let knot = b.knot.unwrap();
                    assert!(inner.contains(&knot), "{b:?}");
                }
            }
        }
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
