// Written for solidcorex. Apache-2.0.
//! A curve's knot spans in a hierarchy of control-point boxes (research 87 `QK1`).
//!
//! With every weight positive, the piece of a NURBS curve over knot span `s` lies in the
//! convex hull of its `p + 1` control points `P[s - p] ..= P[s]`, so the box of those points
//! holds it. A polynomial curve's box is exact: the least and greatest coordinate of floats
//! already stored, with no arithmetic. A rational curve is read in two ways, from its control
//! points and from its stored numerators `w P`, each a rounding of the other
//! ([`NurbsCurve::numerators_off`]): the box holds both curves ([`SpanBox::add_control`]). A
//! node holds a run of spans in order and the union of their boxes; each node halves its run
//! at the middle span (a fixed rule, so the tree is a function of the curve alone), down to
//! runs of at most [`LEAF`] spans.
//!
//! A search over a curve of many spans (a traced section has up to 10^5-10^6) walks the
//! tree best first by box and reaches only the spans near its question, where a scan pays
//! for every span. [`NurbsCurve::span_tree`] builds the tree once per curve, on first use,
//! and every clone of the curve shares it.

use std::sync::Arc;

use crate::NurbsCurve;
use crate::eval_over::numerator_off;

/// The most spans of a leaf.
pub const LEAF: usize = 8;

/// An axis-aligned box: the least and greatest of each coordinate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpanBox<const D: usize> {
    /// The least of each coordinate.
    pub lo: [f64; D],
    /// The greatest of each coordinate.
    pub hi: [f64; D],
}

impl<const D: usize> SpanBox<D> {
    /// The empty box: least above greatest on every axis.
    pub const EMPTY: Self = Self {
        lo: [f64::INFINITY; D],
        hi: [f64::NEG_INFINITY; D],
    };

    /// Grows the box to hold `p`.
    pub fn add_point(&mut self, p: &[f64; D]) {
        for ((l, h), &x) in self.lo.iter_mut().zip(&mut self.hi).zip(p) {
            *l = l.min(x);
            *h = h.max(x);
        }
    }

    /// Grows the box to hold a rational curve's (or surface's) control point `p` and its stored
    /// numerators `h` over its positive weight `w`. Where `h` is `w p` exactly the two are one
    /// point; elsewhere the quotient is enclosed outward, so the box holds at any weight: a
    /// numerator that underflowed is far from its control point (row PF8613).
    pub fn add_control(&mut self, p: &[f64; D], h: &[f64; D], w: f64) {
        self.add_point(p);
        for ((l, g), (&x, &h)) in self.lo.iter_mut().zip(&mut self.hi).zip(p.iter().zip(h)) {
            // perf: a product test for each coordinate of a rational control point, and a division
            // where it is not exact. A search that boxes spans at each question pays it each time
            // (PF8613: `Curve::invert_within` up to 14% on 512 spans, a ray's pick 2 to 9%).
            if numerator_off(h, w, x).is_some() {
                // Not by [`Ivl`]'s reciprocal, which overflows for the smallest weights.
                let q = h / w;
                *l = l.min(q.next_down());
                *g = g.max(q.next_up());
            }
        }
    }

    /// Grows the box to hold `other`.
    pub fn join(&mut self, other: &Self) {
        for ((l, h), (&ol, &oh)) in self
            .lo
            .iter_mut()
            .zip(&mut self.hi)
            .zip(other.lo.iter().zip(&other.hi))
        {
            *l = l.min(ol);
            *h = h.max(oh);
        }
    }
}

/// A node of the tree: a run of spans and the union of their boxes.
#[derive(Debug, Clone, PartialEq)]
pub struct SpanNode<const D: usize> {
    /// The box of the run's control points.
    pub bbox: SpanBox<D>,
    /// The run, as a range of positions in [`SpanTree::spans`].
    pub run: core::ops::Range<usize>,
    /// The two halves of the run, as indices in [`SpanTree::nodes`]; `None` for a leaf.
    pub halves: Option<[usize; 2]>,
}

/// The tree of a curve's non-empty knot spans ([`NurbsCurve::span_tree`]).
#[derive(Debug, Clone, PartialEq)]
pub struct SpanTree<const D: usize> {
    spans: Vec<usize>,
    nodes: Vec<SpanNode<D>>,
}

impl<const D: usize> SpanTree<D> {
    fn build(curve: &NurbsCurve<D>) -> Self {
        let knots = curve.knots();
        let p = curve.degree();
        let spans: Vec<usize> = (p..curve.points().len())
            .filter(|&s| matches!((knots.get(s), knots.get(s + 1)), (Some(a), Some(b)) if a < b))
            .collect();
        let mut tree = Self {
            spans,
            nodes: Vec::new(),
        };
        if !tree.spans.is_empty() {
            tree.node(curve, 0..tree.spans.len());
        }
        tree
    }

    /// Builds the node of `run` and those below it, in pre-order; its index.
    fn node(&mut self, curve: &NurbsCurve<D>, run: core::ops::Range<usize>) -> usize {
        let at = self.nodes.len();
        self.nodes.push(SpanNode {
            bbox: SpanBox::EMPTY,
            run: run.clone(),
            halves: None,
        });
        let bbox = if run.len() <= LEAF {
            let mut b = SpanBox::EMPTY;
            for &s in self.spans.get(run).unwrap_or_default() {
                b.join(&span_box(curve, s));
            }
            b
        } else {
            let mid = run.start + run.len() / 2;
            let a = self.node(curve, run.start..mid);
            let b = self.node(curve, mid..run.end);
            let mut bbox = self.nodes.get(a).map_or(SpanBox::EMPTY, |n| n.bbox);
            if let Some(n) = self.nodes.get(b) {
                bbox.join(&n.bbox);
            }
            if let Some(n) = self.nodes.get_mut(at) {
                n.halves = Some([a, b]);
            }
            bbox
        };
        if let Some(n) = self.nodes.get_mut(at) {
            n.bbox = bbox;
        }
        at
    }

    /// The curve's non-empty knot spans in order, each by the index `s` of its first knot
    /// (`knots[s] < knots[s + 1]`).
    #[must_use]
    pub fn spans(&self) -> &[usize] {
        &self.spans
    }

    /// The nodes in pre-order: the root (every span) first.
    #[must_use]
    pub fn nodes(&self) -> &[SpanNode<D>] {
        &self.nodes
    }
}

/// The box of span `s`'s control points `P[s - p] ..= P[s]`, and of their stored numerators
/// over their weights where the curve is rational; empty (least above greatest) for an index
/// the curve has no span at.
#[must_use]
pub fn span_box<const D: usize>(curve: &NurbsCurve<D>, s: usize) -> SpanBox<D> {
    let mut b = SpanBox::EMPTY;
    let local = s.saturating_sub(curve.degree())..=s;
    let points = curve.points().get(local.clone()).unwrap_or_default();
    let (Some(weighted), Some(weights)) = (curve.weighted_points(), curve.weights()) else {
        for p in points {
            b.add_point(p);
        }
        return b;
    };
    let stored = weighted.get(local.clone()).unwrap_or_default();
    let weights = weights.get(local).unwrap_or_default();
    for ((p, h), &w) in points.iter().zip(stored).zip(weights) {
        b.add_control(p, h, w);
    }
    b
}

impl<const D: usize> NurbsCurve<D> {
    /// The curve's [`SpanTree`]: built on the first call, then shared by every clone.
    #[must_use]
    pub fn span_tree(&self) -> &Arc<SpanTree<D>> {
        self.span_tree_cell()
            .get_or_init(|| Arc::new(SpanTree::build(self)))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::{Approach, KnotVector};

    /// A cubic of `n` spans along a wave, with one repeated (empty-span) knot.
    fn wave(n: usize) -> NurbsCurve<3> {
        let mut k = vec![0.0; 4];
        for i in 1..n {
            k.push(i as f64);
            if i == n / 2 {
                k.push(i as f64);
            }
        }
        k.extend([n as f64; 4]);
        let m = k.len() - 4;
        let pts = (0..m)
            .map(|i| {
                let x = i as f64;
                [x, (0.37 * x).fract(), 0.01 * x * x]
            })
            .collect();
        NurbsCurve::new(KnotVector::new(3, k).unwrap(), pts, None).unwrap()
    }

    #[test]
    fn every_span_is_in_one_leaf_and_every_box_holds_its_curve() {
        for n in [1, 5, 8, 9, 100] {
            let c = wave(n);
            let tree = c.span_tree();
            assert_eq!(tree.spans().len(), n, "{n}");
            let mut seen: Vec<usize> = Vec::new();
            for node in tree.nodes() {
                match node.halves {
                    None => seen.extend(&tree.spans()[node.run.clone()]),
                    Some([a, b]) => {
                        let (a, b) = (&tree.nodes()[a], &tree.nodes()[b]);
                        assert_eq!(a.run.start, node.run.start);
                        assert_eq!(a.run.end, b.run.start);
                        assert_eq!(b.run.end, node.run.end);
                    }
                }
                // The curve sampled over the run lies in the node's box.
                let knots = c.knots();
                for &s in &tree.spans()[node.run.clone()] {
                    for i in 0..=16 {
                        let t = knots[s] + (knots[s + 1] - knots[s]) * f64::from(i) / 16.0;
                        let x = c.point(t, Approach::Above).unwrap();
                        for d in 0..3 {
                            assert!(node.bbox.lo[d] <= x[d] && x[d] <= node.bbox.hi[d]);
                        }
                    }
                }
            }
            assert_eq!(seen, tree.spans());
        }
    }

    /// The box holds the curve as stored at any weight, not only its control points: at the
    /// smallest weight 0.25 is stored as zero (row PF8613). An exact product leaves the box alone.
    #[test]
    fn a_box_holds_the_stored_numerators_over_their_weights() {
        let line = |w: f64| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.25, 0.1], [0.25, 0.3]];
            NurbsCurve::<2>::new(knots, points, Some(vec![w; 2])).unwrap()
        };
        let least = span_box(&line(f64::from_bits(1)), 1);
        assert!(least.lo[0] <= 0.0 && least.hi[0] == 0.25, "{least:?}");
        let half = span_box(&line(0.5), 1);
        assert_eq!((half.lo, half.hi), ([0.25, 0.1], [0.25, 0.3]));
        let plain = span_box(&line(0.7), 1);
        for (d, (p, q)) in [(0.25, 0.25), (0.1, 0.3)].into_iter().enumerate() {
            assert!(plain.lo[d] <= p && p - plain.lo[d] < 1e-16, "{plain:?}");
            assert!(plain.hi[d] >= q && plain.hi[d] - q < 2e-16, "{plain:?}");
        }
    }

    #[test]
    fn a_clone_shares_the_tree_and_equality_ignores_it() {
        let c = wave(20);
        let fresh = c.clone();
        let t = Arc::clone(c.span_tree());
        let d = c.clone();
        assert!(Arc::ptr_eq(&t, d.span_tree()));
        assert_eq!(fresh, c);
        assert_eq!(format!("{fresh:?}"), format!("{c:?}"));
    }
}
