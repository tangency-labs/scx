// Written for solidcorex. Apache-2.0.
//! A surface's patches (knot span pairs) in a hierarchy of control-point boxes, the surface
//! form of the curve's [`scx_nurbs::span_tree`].
//!
//! With every weight positive, the piece of a NURBS surface over the span pair `(su, sv)`
//! lies in the convex hull of its `(p + 1) x (q + 1)` control points
//! `P[su - p ..= su][sv - q ..= sv]`, so the box of those points holds it. A rational
//! surface's box holds its stored numerators over their weights as well
//! ([`SpanBox::add_control`]), a polynomial one's is exact. Each box comes
//! with the least and greatest weight of the same points (1 and 1 for a polynomial surface),
//! which bounds how far a point computed from them can stray.
//!
//! The patches are listed `u` span outer, `v` span inner, every span of positive length. A
//! node holds a run of them in that order and the union of their boxes; each node halves
//! its run at `start + len / 2` (a fixed rule, so the tree is a function of the surface
//! alone), down to runs of at most [`LEAF`] patches. A search can halve a leaf's run on by
//! the same rule, from [`patch_box`].
//!
//! A query near one part of a surface of many patches walks the tree by box and reaches only
//! the patches near it, where a scan pays for every patch. [`NurbsSurface::patch_tree`]
//! builds the tree once per surface, on first use, and every clone of the surface shares it.
//!
//! The tree also keeps the control net's [`NetShape`] (row PF3677), made on its first ask: the
//! pin keeps it in its control-net cell index (`CellIndex`'s `shape`, `surface_point_solve`),
//! the index a sampled foot's first guess reads, as this tree is scx's.

use std::sync::{Arc, OnceLock};

use scx_nurbs::span_tree::SpanBox;

use crate::{NurbsSurface, ParamAxis};

/// The most patches of a leaf.
pub const LEAF: usize = 8;

/// The box of some control points and the range of their weights.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PatchBox<const D: usize> {
    /// The box of the points.
    pub bbox: SpanBox<D>,
    /// The least and the greatest weight (1 and 1 for a polynomial surface).
    pub weights: [f64; 2],
}

impl<const D: usize> PatchBox<D> {
    const EMPTY: Self = Self {
        bbox: SpanBox::EMPTY,
        weights: [f64::INFINITY, f64::NEG_INFINITY],
    };

    /// The union of `self` and `other`.
    #[must_use]
    pub fn join(mut self, other: &Self) -> Self {
        self.bbox.join(&other.bbox);
        self.weights = [
            self.weights[0].min(other.weights[0]),
            self.weights[1].max(other.weights[1]),
        ];
        self
    }
}

/// A node of the tree: a run of patches and the union of their boxes.
#[derive(Debug, Clone, PartialEq)]
pub struct PatchNode<const D: usize> {
    /// The box of the run's control points, and their weights' range.
    pub bounds: PatchBox<D>,
    /// The run, as a range of positions in [`PatchTree::patches`].
    pub run: core::ops::Range<usize>,
    /// The two halves of the run, as indices in [`PatchTree::nodes`]; `None` for a leaf.
    pub halves: Option<[usize; 2]>,
}

/// The tree of a surface's patches ([`NurbsSurface::patch_tree`]).
#[derive(Debug, Clone, PartialEq)]
pub struct PatchTree<const D: usize> {
    patches: Vec<[usize; 2]>,
    /// Each patch's [`patch_box`], by position in `patches`.
    boxes: Vec<PatchBox<D>>,
    nodes: Vec<PatchNode<D>>,
    /// The control net's shape, made on its first ask ([`NurbsSurface::net_shape`]).
    shape: OnceLock<NetShape>,
}

/// Whether a control net may lie far from its surface, and the mean distance between
/// neighbouring control points: the pin's `NetShape` (`surface_point_solve::cell_index`,
/// `Net::shape`), which a sampled foot's first guess reads ([`NurbsSurface::net_shape`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NetShape {
    /// The net may be far from the surface (the pin's `rbSuspicious`): rational, or not
    /// [`well_behaved`] about some control point.
    pub suspicious: bool,
    /// The mean distance between control points neighbouring along `u` or `v` (the pin's
    /// `rdAveCPtDist`); NaN for a net of one point.
    pub average_spacing: f64,
}

/// The pin's `EFF_ZERO`, below which two control points are one (`WellBehavedControlNet`).
const EFF_ZERO: f64 = 1e-12;

/// `x - y` for two points of `D` coordinates.
fn diff<const D: usize>(x: &[f64; D], y: &[f64; D]) -> [f64; D] {
    core::array::from_fn(|k| x.get(k).copied().unwrap_or(0.0) - y.get(k).copied().unwrap_or(0.0))
}

fn dot<const D: usize>(x: &[f64; D], y: &[f64; D]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn length<const D: usize>(x: &[f64; D]) -> f64 {
    scx_num::vector3d::sqrt(dot(x, x))
}

/// Whether the control net of `surface` is well behaved about control point `(i, j)`, so that
/// a guess from its triangles cannot be fooled: the pin's `well_behaved_control_net`
/// (`surface_point_solve::p1`, `WellBehavedControlNet`), its constants its own. No sharp turn
/// along `u` or `v` (the cosine of the turn below `-0.61`, about 127.6 degrees), no point
/// coincident with a neighbour inside the net (coincident points are allowed along the net's
/// first and last rows and columns, a pole), and the `u` and `v` legs neither too acute nor
/// too oblique (their cosine within `+-0.8`).
#[must_use]
pub fn well_behaved<const D: usize>(surface: &NurbsSurface<D>, i: usize, j: usize) -> bool {
    const COSINE_LIMIT0: f64 = -0.61;
    const COSINE_LIMIT1: f64 = -0.80;
    let points = surface.points();
    let (rows, cols) = (points.nrows(), points.ncols());
    let at = |i: usize, j: usize| points.get(i, j).copied().unwrap_or([f64::NAN; D]);
    let mid = at(i, j);
    // A turn of more than the limit between the legs into and out of the middle point.
    let turn = |before: [f64; D], after: [f64; D], ends: bool| -> Option<bool> {
        let (a, b) = (diff(&mid, &before), diff(&after, &mid));
        let (la, lb) = (length(&a), length(&b));
        if la < EFF_ZERO || lb < EFF_ZERO {
            return Some(ends);
        }
        (dot(&a, &b) / (la * lb) < COSINE_LIMIT0).then_some(false)
    };
    if i > 0
        && i + 1 < rows
        && let Some(answer) = turn(at(i - 1, j), at(i + 1, j), j == 0 || j + 1 >= cols)
    {
        return answer;
    }
    if j > 0
        && j + 1 < cols
        && let Some(answer) = turn(at(i, j - 1), at(i, j + 1), i == 0 || i + 1 >= rows)
    {
        return answer;
    }
    if i + 1 < rows && j + 1 < cols {
        let (a, b) = (diff(&at(i + 1, j), &mid), diff(&at(i, j + 1), &mid));
        let (la, lb) = (length(&a), length(&b));
        if la < EFF_ZERO {
            return j == 0 || j + 1 >= cols;
        }
        if lb < EFF_ZERO {
            return i == 0 || i + 1 >= rows;
        }
        let cosine = dot(&a, &b) / (la * lb);
        if cosine < COSINE_LIMIT1 || cosine > -COSINE_LIMIT1 {
            return false;
        }
    }
    true
}

impl NetShape {
    /// The shape of `surface`'s control net (the pin's `Net::shape`): suspicious when the
    /// surface is rational or the net is not [`well_behaved`] about some point, scanned in
    /// order as the pin scans it (the first ill-behaved point settles it).
    fn of<const D: usize>(surface: &NurbsSurface<D>) -> Self {
        let points = surface.points();
        let mut suspicious = surface.is_rational();
        let (mut total, mut count) = (0.0, 0_u64);
        for i in 0..points.nrows() {
            for j in 0..points.ncols() {
                if !suspicious && !well_behaved(surface, i, j) {
                    suspicious = true;
                }
                let Some(p) = points.get(i, j) else { continue };
                if let Some(q) = i.checked_sub(1).and_then(|k| points.get(k, j)) {
                    total += length(&diff(p, q));
                    count += 1;
                }
                if let Some(q) = j.checked_sub(1).and_then(|k| points.get(i, k)) {
                    total += length(&diff(p, q));
                    count += 1;
                }
            }
        }
        Self {
            suspicious,
            average_spacing: total / count as f64,
        }
    }
}

/// The spans of positive length of `knots` for `count` control points of degree `p`, each
/// by the index `s` of its first knot.
fn spans(knots: &[f64], p: usize, count: usize) -> Vec<usize> {
    (p..count)
        .filter(|&s| matches!((knots.get(s), knots.get(s + 1)), (Some(a), Some(b)) if a < b))
        .collect()
}

impl<const D: usize> PatchTree<D> {
    fn build(surface: &NurbsSurface<D>) -> Self {
        let points = surface.points();
        let us = spans(
            surface.knots(ParamAxis::U),
            surface.degree(ParamAxis::U),
            points.nrows(),
        );
        let vs = spans(
            surface.knots(ParamAxis::V),
            surface.degree(ParamAxis::V),
            points.ncols(),
        );
        let patches: Vec<[usize; 2]> = us
            .iter()
            .flat_map(|&su| vs.iter().map(move |&sv| [su, sv]))
            .collect();
        let boxes = patches
            .iter()
            .map(|&[su, sv]| patch_box(surface, su, sv))
            .collect();
        let mut tree = Self {
            patches,
            boxes,
            nodes: Vec::new(),
            shape: OnceLock::new(),
        };
        if !tree.patches.is_empty() {
            tree.node(0..tree.patches.len());
        }
        tree
    }

    /// Builds the node of `run` and those below it, in pre-order; its index.
    fn node(&mut self, run: core::ops::Range<usize>) -> usize {
        let at = self.nodes.len();
        self.nodes.push(PatchNode {
            bounds: PatchBox::EMPTY,
            run: run.clone(),
            halves: None,
        });
        let bounds = if run.len() <= LEAF {
            self.boxes
                .get(run)
                .unwrap_or_default()
                .iter()
                .fold(PatchBox::EMPTY, PatchBox::join)
        } else {
            let mid = run.start + run.len() / 2;
            let a = self.node(run.start..mid);
            let b = self.node(mid..run.end);
            let first = self.nodes.get(a).map_or(PatchBox::EMPTY, |n| n.bounds);
            let bounds = self.nodes.get(b).map_or(first, |n| first.join(&n.bounds));
            if let Some(n) = self.nodes.get_mut(at) {
                n.halves = Some([a, b]);
            }
            bounds
        };
        if let Some(n) = self.nodes.get_mut(at) {
            n.bounds = bounds;
        }
        at
    }

    /// The surface's patches in order (`u` span outer), each by the indices `[su, sv]` of
    /// its first knots (`knots_u[su] < knots_u[su + 1]`, the same in `v`).
    #[must_use]
    pub fn patches(&self) -> &[[usize; 2]] {
        &self.patches
    }

    /// Each patch's [`patch_box`], by position in [`PatchTree::patches`]: built with the
    /// tree, so a search reads it instead of taking the points' box again (PF1931).
    #[must_use]
    pub fn patch_boxes(&self) -> &[PatchBox<D>] {
        &self.boxes
    }

    /// The nodes in pre-order: the root (every patch) first.
    #[must_use]
    pub fn nodes(&self) -> &[PatchNode<D>] {
        &self.nodes
    }
}

/// The box of patch `(su, sv)`'s control points `P[su - p ..= su][sv - q ..= sv]` and their
/// weights' range; empty (least above greatest) for indices the surface has no points at.
#[must_use]
pub fn patch_box<const D: usize>(surface: &NurbsSurface<D>, su: usize, sv: usize) -> PatchBox<D> {
    let (p, q) = (surface.degree(ParamAxis::U), surface.degree(ParamAxis::V));
    let mut b = PatchBox::EMPTY;
    for i in su.saturating_sub(p)..=su {
        for j in sv.saturating_sub(q)..=sv {
            if let Some(x) = surface.points().get(i, j) {
                match (surface.weighted_points(), surface.weights()) {
                    (Some(h), Some(w)) => {
                        if let (Some(h), Some(&w)) = (h.get(i, j), w.get(i, j)) {
                            b.bbox.add_control(x, h, w);
                        }
                    }
                    _ => b.bbox.add_point(x),
                }
                let w = surface
                    .weights()
                    .map_or(Some(1.0), |w| w.get(i, j).copied())
                    .unwrap_or(f64::NAN);
                b.weights = [b.weights[0].min(w), b.weights[1].max(w)];
            }
        }
    }
    b
}

impl<const D: usize> NurbsSurface<D> {
    /// The surface's [`PatchTree`]: built on the first call, then shared by every clone.
    #[must_use]
    pub fn patch_tree(&self) -> &Arc<PatchTree<D>> {
        self.patch_tree_cell()
            .get_or_init(|| Arc::new(PatchTree::build(self)))
    }

    /// The shape of the surface's control net ([`NetShape`]), made on the first ask and kept
    /// with its [`PatchTree`], so every clone shares it.
    #[must_use]
    pub fn net_shape(&self) -> NetShape {
        *self.patch_tree().shape.get_or_init(|| NetShape::of(self))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::Net;
    use scx_nurbs::{Approach, KnotVector};

    /// A rational biquadratic of `m x n` spans over a wave, with one repeated (empty-span)
    /// knot in `u`.
    fn wave(m: usize, n: usize) -> NurbsSurface<3> {
        let knots = |m: usize, repeat: bool| {
            let mut k = vec![0.0; 3];
            for i in 1..m {
                k.push(i as f64);
                if repeat && i == m / 2 {
                    k.push(i as f64);
                }
            }
            k.extend([m as f64; 3]);
            k
        };
        let (ku, kv) = (knots(m, true), knots(n, false));
        let (rows, cols) = (ku.len() - 3, kv.len() - 3);
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..rows {
            for j in 0..cols {
                let (x, y) = (i as f64, j as f64);
                points.push([x, y, (0.37 * x + 0.21 * y).fract()]);
                weights.push(1.0 + 0.5 * ((i + j) % 3) as f64);
            }
        }
        NurbsSurface::new(
            KnotVector::new(2, ku).unwrap(),
            KnotVector::new(2, kv).unwrap(),
            Net::new(rows, cols, points).unwrap(),
            Some(Net::new(rows, cols, weights).unwrap()),
        )
        .unwrap()
    }

    #[test]
    fn every_patch_is_in_one_leaf_and_every_box_holds_its_surface() {
        for (m, n) in [(1, 1), (3, 2), (5, 5), (9, 4)] {
            let s = wave(m, n);
            let tree = s.patch_tree();
            assert_eq!(tree.patches().len(), m * n, "{m} {n}");
            let mut seen: Vec<[usize; 2]> = Vec::new();
            for node in tree.nodes() {
                match node.halves {
                    None => seen.extend(&tree.patches()[node.run.clone()]),
                    Some([a, b]) => {
                        let (a, b) = (&tree.nodes()[a], &tree.nodes()[b]);
                        assert_eq!(a.run.start, node.run.start);
                        assert_eq!(a.run.end, b.run.start);
                        assert_eq!(b.run.end, node.run.end);
                    }
                }
                assert_eq!(node.bounds.weights, [1.0, 2.0]);
                // The surface sampled over the run lies in the node's box.
                let (ku, kv) = (s.knots(ParamAxis::U), s.knots(ParamAxis::V));
                for &[su, sv] in &tree.patches()[node.run.clone()] {
                    for i in 0..=8 {
                        for j in 0..=8 {
                            let u = ku[su] + (ku[su + 1] - ku[su]) * f64::from(i) / 8.0;
                            let v = kv[sv] + (kv[sv + 1] - kv[sv]) * f64::from(j) / 8.0;
                            let x = s.point([u, v], [Approach::Above; 2]).unwrap();
                            for d in 0..3 {
                                let b = &node.bounds.bbox;
                                let slack = 4.0 * f64::EPSILON * x[d].abs();
                                assert!(b.lo[d] - slack <= x[d] && x[d] <= b.hi[d] + slack);
                            }
                        }
                    }
                }
            }
            assert_eq!(seen, tree.patches());
        }
    }

    #[test]
    fn a_clone_shares_the_tree_and_equality_ignores_it() {
        let s = wave(4, 3);
        let fresh = s.clone();
        let t = Arc::clone(s.patch_tree());
        let d = s.clone();
        assert!(Arc::ptr_eq(&t, d.patch_tree()));
        assert_eq!(fresh, s);
        assert_eq!(format!("{fresh:?}"), format!("{s:?}"));
    }

    /// A bilinear-spaced bicubic net over the unit square, lifted by `z(i, j)`.
    fn grid(k: usize, z: impl Fn(usize, usize) -> f64, w: Option<f64>) -> NurbsSurface<3> {
        let mut knots = vec![0.0; 4];
        knots.extend((1..k - 3).map(|i| i as f64));
        knots.extend([(k - 3) as f64; 4]);
        let mut points = Vec::new();
        for i in 0..k {
            for j in 0..k {
                points.push([i as f64, j as f64, z(i, j)]);
            }
        }
        NurbsSurface::new(
            KnotVector::new(3, knots.clone()).unwrap(),
            KnotVector::new(3, knots).unwrap(),
            Net::new(k, k, points).unwrap(),
            w.map(|w| Net::new(k, k, vec![w; k * k]).unwrap()),
        )
        .unwrap()
    }

    /// Row PF3677: the pin's `NetShape`. A gentle net is not suspicious and its spacing is
    /// the mean of its neighbour gaps; a rational one is, whatever its weights; a net that
    /// doubles back (a turn sharper than the pin's cosine -0.61) is, and so is one with two
    /// coincident points inside, but coincident points along an end row (a pole) are not.
    #[test]
    fn a_net_is_suspicious_where_the_pin_calls_it_so() {
        let flat = grid(6, |_, _| 0.0, None);
        assert_eq!(
            flat.net_shape(),
            NetShape {
                suspicious: false,
                average_spacing: 1.0
            }
        );
        assert!(grid(6, |_, _| 0.0, Some(1.0)).net_shape().suspicious);
        // A spike at (2, 2): the legs into and out of it along u turn by more than 127.6 deg.
        let spike = grid(6, |i, j| if (i, j) == (2, 2) { 5.0 } else { 0.0 }, None);
        assert!(!well_behaved(&spike, 2, 2));
        assert!(spike.net_shape().suspicious);
        // Gentle waves are fine everywhere.
        let wave = grid(6, |i, j| 0.1 * (i as f64 - j as f64).abs(), None);
        assert!(!wave.net_shape().suspicious);
        // Two coincident points along v inside the net, and along the first row (a pole).
        let points = |pole_row: usize| {
            let mut points = Vec::new();
            for i in 0..5 {
                for j in 0..5_usize {
                    let y = if i == pole_row && j == 2 {
                        1.0
                    } else {
                        j as f64
                    };
                    points.push([i as f64, y, 0.0]);
                }
            }
            points
        };
        let net = |row: usize| {
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0];
            NurbsSurface::new(
                KnotVector::new(3, knots.clone()).unwrap(),
                KnotVector::new(3, knots).unwrap(),
                Net::new(5, 5, points(row)).unwrap(),
                None,
            )
            .unwrap()
        };
        assert!(!well_behaved(&net(2), 2, 2));
        assert!(well_behaved(&net(0), 0, 2));
        // A clone shares the shape with the tree.
        let c = spike.clone();
        assert!(Arc::ptr_eq(c.patch_tree(), spike.patch_tree()));
        assert!(c.net_shape().suspicious);
    }
}
