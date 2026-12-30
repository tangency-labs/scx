// Written for solidcorex. Apache-2.0.
//! The whole NURBS edge hulls asked for by one pair's crossing search (#2385).
//! Only the points, in their original order, and their rounding belong to the edge.
//! The other hull, direction, projected ranges and decision belong to each question.

use std::borrow::Cow;

use super::{Bound, Curve, EdgeId, Point3};

type Hull = (Vec<Point3>, f64);

/// Bound both the linear scan and the retained point buffers, including spare capacity.
/// The two groove edges have 7,424 and 7,456 points. Either limit leaves further
/// hulls to the ordinary one-stretch calculation.
const EDGES: usize = 8;
const BYTES: usize = 512 * 1024;

struct Kept<'a> {
    edge: EdgeId,
    curve: &'a Curve,
    ends: [u64; 2],
    hull: Hull,
}

#[derive(Default)]
pub(super) struct EdgeHulls<'a> {
    kept: Vec<Kept<'a>>,
    bytes: usize,
    #[cfg(test)]
    built: usize,
}

impl<'a> EdgeHulls<'a> {
    /// Called after charging the stretch and testing its box. Only the complete
    /// trim can be kept. Halving an edge never fills the store with its children.
    pub(super) fn stretch(&mut self, b: &Bound<'a>, t0: f64, t1: f64) -> Option<Cow<'_, Hull>> {
        let make = || b.curve.hull_points(t0, t1);
        let ends = [t0.to_bits(), t1.to_bits()];
        if !matches!(b.curve, Curve::Nurbs(_))
            || ends != [b.over.min().to_bits(), b.over.max().to_bits()]
        {
            return make().map(Cow::Owned);
        }
        // Keep the curve borrowed: its identity stays valid for the whole search.
        if let Some(i) = self
            .kept
            .iter()
            .position(|k| k.edge == b.edge && core::ptr::eq(k.curve, b.curve) && k.ends == ends)
        {
            return Some(Cow::Borrowed(&self.kept.get(i)?.hull));
        }
        #[cfg(test)]
        {
            self.built += 1;
        }
        let hull = make()?;
        let bytes = hull.0.capacity() * size_of::<Point3>();
        if self.kept.len() == EDGES || bytes > BYTES - self.bytes {
            return Some(Cow::Owned(hull));
        }
        self.bytes += bytes;
        self.kept.push(Kept {
            edge: b.edge,
            curve: b.curve,
            ends,
            hull,
        });
        Some(Cow::Borrowed(&self.kept.last()?.hull))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::super::{Budget, Extent1d, Halt, Stop, boxed, edge_apart, tests::cubic};
    use super::*;

    fn bound(curve: &Curve, id: u32, a: f64, b: f64) -> Bound<'_> {
        Bound {
            edge: EdgeId::from_raw(id),
            curve,
            over: Extent1d::new(a, b).unwrap(),
            bx: boxed(curve.enclose_over(a, b)),
            uv: None,
        }
    }

    fn diagonal(spans: usize) -> Curve {
        cubic(
            (0..=spans + 2)
                .map(|i| {
                    let x = i as f64 / (spans + 2) as f64;
                    [x, x, 0.0]
                })
                .collect(),
        )
    }

    /// The diagonal shifted along y. The boxes meet even when the hulls prove a gap.
    fn ask<'a>(
        edges: &mut EdgeHulls<'a>,
        edge: &Bound<'a>,
        shift: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Halt> {
        let p = Point3::new(0.0, shift, 0.0);
        let q = Point3::new(1.0, 1.0 + shift, 0.0);
        let piece = Curve::Line(scx_curve::Line::through(p, q).unwrap());
        let bx = boxed(piece.enclose_over(0.0, 1.0));
        edge_apart(
            edge,
            Some(&(vec![p, q], 0.0)),
            &bx,
            1e-5,
            edges,
            budget,
            stop,
        )
    }

    /// Replay the full-edge request counts and point counts of the 5 mm groove
    /// with synthetic curves. The actual body is checked in `groove_contact.rs`.
    #[test]
    fn forty_questions_build_two_whole_hulls_and_pay_for_every_stretch() {
        let (a, b) = (diagonal(1856), diagonal(1864));
        let mut edges = EdgeHulls::default();
        let mut budget = Budget::new(40);
        let stop = Stop::new();
        for (edge, count) in [(bound(&a, 0, 0.0, 1.0), 30), (bound(&b, 1, 0.0, 1.0), 10)] {
            for i in 0..count {
                let shift = 0.25 + f64::from(i) / 128.0;
                let gap = ask(&mut edges, &edge, shift, &mut budget, &stop).unwrap();
                assert!(gap > 0.17 && gap <= shift / 2.0_f64.sqrt(), "{gap}");
            }
        }
        assert_eq!(budget.used(), 40);
        assert_eq!(edges.built, 2);
        assert_eq!(
            edges
                .kept
                .iter()
                .map(|k| k.hull.0.len())
                .collect::<Vec<_>>(),
            [7424, 7456]
        );
        // A third such buffer would go over the byte limit. Use it once, in full.
        let third = bound(&a, 2, 0.0, 1.0);
        let hull = edges.stretch(&third, 0.0, 1.0).unwrap();
        assert!(matches!(hull, Cow::Owned(_)));
        assert_eq!(hull.0.len(), 7424);
        assert_eq!(edges.kept.len(), 2);
        assert!(edges.bytes <= BYTES);
    }

    #[test]
    fn only_the_same_curve_edge_and_exact_trim_share_the_points_and_rounding() {
        let (a, b) = (diagonal(3), diagonal(4));
        let mut edges = EdgeHulls::default();
        let over = 0.875_f64;
        for edge in [
            bound(&a, 0, 0.25, over),
            bound(&a, 0, 0.25, over.next_up()),
            bound(&a, 0, 0.25_f64.next_down(), over),
            bound(&b, 0, 0.25, over),
            bound(&a, 1, 0.25, over),
        ] {
            let (lo, hi) = (edge.over.min(), edge.over.max());
            let (pts, err) = edge.curve.hull_points(lo, hi).unwrap();
            let bits = |p: &Point3| [p.x, p.y, p.z].map(f64::to_bits);
            for _ in 0..2 {
                let hull = edges.stretch(&edge, lo, hi).unwrap();
                assert_eq!(hull.1.to_bits(), err.to_bits());
                assert!(hull.0.iter().map(bits).eq(pts.iter().map(bits)));
            }
        }
        assert_eq!(edges.built, 5);
        let edge = bound(&a, 0, 0.25, over);
        assert!(matches!(
            edges.stretch(&edge, 0.25, 0.5),
            Some(Cow::Owned(_))
        ));
        let line = Curve::Line(scx_curve::Line::through(a.point(0.0), a.point(1.0)).unwrap());
        let straight = bound(&line, 0, 0.25, over);
        assert!(matches!(
            edges.stretch(&straight, 0.25, over),
            Some(Cow::Owned(_))
        ));
        let mut other_pair = EdgeHulls::default();
        assert!(other_pair.stretch(&edge, 0.25, over).is_some());
        assert_eq!(other_pair.built, 1);
    }

    #[test]
    fn a_hit_still_checks_the_other_piece_budget_and_stop() {
        let curve = diagonal(1);
        let edge = bound(&curve, 0, 0.0, 1.0);
        let mut edges = EdgeHulls::default();
        let mut budget = Budget::new(2);
        let stop = Stop::new();
        assert!(ask(&mut edges, &edge, 0.25, &mut budget, &stop).unwrap() > 0.17);
        assert_eq!(
            ask(&mut edges, &edge, 0.0, &mut budget, &stop).unwrap(),
            0.0
        );
        // A missing piece hull still leaves only the box gap, without a stretch.
        let gap = edge_apart(&edge, None, &edge.bx, 1e-5, &mut edges, &mut budget, &stop);
        assert_eq!(gap.unwrap(), 0.0);
        assert_eq!(budget.used(), 2);
        assert!(matches!(
            ask(&mut edges, &edge, 0.25, &mut budget, &stop),
            Err(Halt::Exhausted)
        ));
        stop.set();
        assert!(matches!(
            ask(&mut edges, &edge, 0.25, &mut budget, &stop),
            Err(Halt::Cancelled)
        ));
        assert_eq!(budget.used(), 3);
        assert_eq!(edges.built, 1);
    }

    #[test]
    fn the_halves_and_their_work_are_the_same_when_the_store_is_full() {
        fn read<'a>(edges: &mut EdgeHulls<'a>, edge: &Bound<'a>) -> (u64, u64) {
            let mut budget = Budget::unlimited();
            let gap = ask(edges, edge, 7.0 / 32.0, &mut budget, &Stop::new()).unwrap();
            assert!(gap > 1e-5);
            (gap.to_bits(), budget.used())
        }

        // y-x reaches 3/16 at the middle. The controls reach 1/4, so the
        // diagonal at 7/32 needs both halves to prove it is clear.
        let curve = cubic(vec![
            [0.0, 0.0, 0.0],
            [0.25, 0.5, 0.0],
            [0.75, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ]);
        let mut edges = EdgeHulls::default();
        let stop = Stop::new();
        let first = bound(&curve, 0, 0.0, 1.0);
        let cold = read(&mut edges, &first);
        assert_eq!(cold.1, 3);
        assert!(matches!(
            ask(&mut edges, &first, 7.0 / 32.0, &mut Budget::new(1), &stop),
            Err(Halt::Exhausted)
        ));
        assert_eq!(read(&mut edges, &first), cold);
        assert_eq!(edges.kept.len(), 1);
        for id in 1..=EDGES as u32 {
            assert_eq!(read(&mut edges, &bound(&curve, id, 0.0, 1.0)), cold);
        }
        assert_eq!(edges.kept.len(), EDGES);
        assert_eq!(read(&mut edges, &first), cold);
    }
}
