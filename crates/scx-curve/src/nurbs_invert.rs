// Written for solidcorex. Apache-2.0.
//! The nearest point of a NURBS curve to a query: a certified branch and bound over the
//! curve's Bezier pieces (research 77 RY4; the curve form of `scx-surface`'s `nurbs_invert`).
//!
//! - **Pieces.** Each knot span, cut to the domain asked about, is a rational Bezier piece
//!   whose homogeneous points are enclosed ([`crate::hull::controls`]) as `D = H - w q`
//!   and `w`, `H` the stored numerators a point is read from: summed as `w (P - q)` and what
//!   `H` is off `w P`, so the enclosure is as wide as `D`, not as the coordinates; each coefficient is the midpoint of its enclosure and a bound of its
//!   half width.
//! - **Lazy pieces.** A traced curve has up to 10^5-10^6 spans and an answer needs a few, so
//!   a piece is built only when the search reaches it (research 87 `QK1`). The curve's
//!   [`SpanTree`] (built once per curve, shared by its clones) holds each span's control
//!   points' box, which holds the span's piece as stored (the weights are positive), and
//!   unions of them. Its nodes and spans wait in a heap by the squared distance from the query to
//!   their box, rounded down; before a piece is taken, every node or span whose bound is not
//!   above the piece's is opened, so the search takes the pieces in the order it would if
//!   every span had been built first. A built piece's bound is the greater of its own and
//!   its box's (both hold). The seed is the nearest end of a span's part of the range,
//!   found the same way, and the gap's size is the box of the spans in the range (the
//!   Bezier points of a span the range cuts).
//! - **Bound.** `|C - q|^2 = N / W` with `N = D . D` and `W = w^2`, of degree `2p`; it is no
//!   less than `min_k N_k / W_k`, made certain by the running error ([`Bounded`]). The bound is
//!   exact where the distance is constant (a circle queried at its centre, whole at once) and
//!   tightens as `h^2` elsewhere.
//! - **Search.** The incumbent starts at the best piece end, polished by Newton. Pieces are
//!   taken best bound first (a heap keyed by the bound, then a sequence number: a total
//!   order) and halved by de Casteljau until the least bound left is not below the incumbent
//!   less the gap `eps`. Every piece dropped is no nearer than the answer less `eps`.
//! - **The gap** is [`GAP_REL`] of the curve's size plus the distance, never below `NOISE`
//!   ulps of the largest coordinate in play: the bounds are built from `w P - q w`, which
//!   carries an ulp of that coordinate, so a curve 1e4 from the origin cannot certify a
//!   smaller gap (the lesson of `RY3b` for surfaces).
//!
//! One unit of the [`Budget`] for each node or span opened, each piece taken and each Newton
//! evaluation; the [`Stop`] is polled at the same places. Both end the search with an error,
//! never a partial foot.
//!
//! The search runs over `domain` (cut to the curve's own) when it meets it, so the foot is
//! [`Inversion::Inside`]; when it does not meet it the search runs over the whole curve and
//! the foot is [`Inversion::Outside`].

use core::cmp::Ordering;
use std::collections::BinaryHeap;
use std::sync::Arc;

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs::span_tree::{SpanBox, SpanTree, span_box};
use scx_nurbs::{Approach, NurbsCurve};

use crate::error::{CurveError, Unsupported};
use crate::hull::controls;
use crate::invert::{Foot, Inversion};

/// The certified gap relative to the problem's size.
const GAP_REL: f64 = 1e-12;

/// The floor of the gap in ulps of the largest coordinate.
const NOISE: f64 = 32.0 * f64::EPSILON;

/// The narrowest piece split, as a fraction of the searched range: below it a piece is settled
/// by its ends (about 1e-9, so `h^2` is 1e-18 of the range squared).
const DEPTH_FLOOR: f64 = 1.0 / 1_073_741_824.0;

/// The most steps of one Newton run, and the most halvings of a step.
const NEWTON_STEPS: u32 = 40;
const HALVINGS: u32 = 30;

/// The weights between which [`linear`] takes a segment's fraction as it is written: the products
/// of a weight and a part of the segment then keep their digits.
const PLAIN_WEIGHTS: core::ops::RangeInclusive<f64> = 1e-90..=1e90;

/// How much farther than the segment's own nearest place [`linear`]'s answer may be past those
/// weights, relative to the segment and the distance: past it a term of the curve is lost at every
/// parameter near the foot, and the foot is refused.
const FOOT_REL: f64 = 1e-9;

/// How many segments of a polyline [`linear`] reads for one unit of work, and between two looks at
/// whether to stop.
const BLOCK: usize = 64;

const UNSUPPORTED: CurveError = CurveError::Unsupported(Unsupported::NurbsInversion);

fn mid(x: Ivl) -> f64 {
    0.5 * x.lo + 0.5 * x.hi
}

/// A bound of the distance of `x`'s ends from its midpoint, rounded up.
fn half(x: Ivl) -> f64 {
    let m = mid(x);
    let e = (x.hi - m).max(m - x.lo);
    e * (1.0 + 4.0 * f64::EPSILON) + 4.0 * f64::MIN_POSITIVE
}

/// A piece of the curve over `[lo, hi]`: the enclosures of `D = w (P - q)` (three
/// coordinates) and `w`, and the certified lower bound of `|C - q|^2` over it.
struct Piece {
    lo: f64,
    hi: f64,
    d: [Vec<Ivl>; 3],
    w: Vec<Ivl>,
    lb_sq: f64,
}

impl Piece {
    fn new(lo: f64, hi: f64, d: [Vec<Ivl>; 3], w: Vec<Ivl>) -> Result<Self, CurveError> {
        let degree = w.len().saturating_sub(1);
        let form = |c: &[Ivl]| -> Result<Bounded, CurveError> {
            let err = c.iter().map(|&x| half(x)).fold(0.0, f64::max);
            Bernstein2::new(degree, 0, c.iter().map(|&x| mid(x)).collect())
                .map(|f| Bounded { f, err })
                .map_err(|_| UNSUPPORTED)
        };
        let forms = [form(&d[0])?, form(&d[1])?, form(&d[2])?];
        let lb_sq = lower_bound_sq(&forms, &form(&w)?)?;
        Ok(Self {
            lo,
            hi,
            d,
            w,
            lb_sq,
        })
    }

    /// The squared distance at the piece's two ends, with their parameters.
    fn ends(&self) -> [(f64, f64); 2] {
        let at = |k: usize, t: f64| {
            let w = self.w.get(k).map_or(f64::NAN, |&w| mid(w));
            let sq: f64 = self
                .d
                .iter()
                .map(|c| {
                    let x = c.get(k).map_or(f64::NAN, |&x| mid(x)) / w;
                    x * x
                })
                .sum();
            (sq, t)
        };
        [at(0, self.lo), at(self.w.len().saturating_sub(1), self.hi)]
    }

    /// The piece halved at its parameter midpoint, by de Casteljau.
    fn split(&self, floor: f64) -> Result<Option<[Self; 2]>, CurveError> {
        let m = 0.5 * self.lo + 0.5 * self.hi;
        // A piece narrower than the floor is settled by its ends: the distance varies over it
        // by under `h^2` times the curve's second derivative, far under the gap.
        if !(self.lo < m && m < self.hi) || self.hi - self.lo <= floor {
            return Ok(None);
        }
        let halves = |c: &[Ivl]| halves(c);
        let ((d0a, d0b), (d1a, d1b), (d2a, d2b), (wa, wb)) = (
            halves(&self.d[0]),
            halves(&self.d[1]),
            halves(&self.d[2]),
            halves(&self.w),
        );
        Ok(Some([
            Self::new(self.lo, m, [d0a, d1a, d2a], wa)?,
            Self::new(m, self.hi, [d0b, d1b, d2b], wb)?,
        ]))
    }
}

/// The two halves of a Bezier curve's coefficients, by de Casteljau at 1/2.
fn halves(c: &[Ivl]) -> (Vec<Ivl>, Vec<Ivl>) {
    let [lower, upper] = scx_num::de_casteljau::split_by(c, |&a, &b| (a + b) * Ivl::from(0.5));
    (lower, upper)
}

/// `min_k N_k / W_k` of `N = D . D`, `W = w^2`, each coefficient at the side of its error
/// that lowers the quotient, rounded down; 0 where a form is not finite (no bound).
fn lower_bound_sq(d: &[Bounded; 3], w: &Bounded) -> Result<f64, CurveError> {
    let mut n = d[0].mul(&d[0]).map_err(|_| UNSUPPORTED)?;
    for c in d.iter().skip(1) {
        n = n
            .plus_scaled(&c.mul(c).map_err(|_| UNSUPPORTED)?, 1.0)
            .map_err(|_| UNSUPPORTED)?;
    }
    // perf: a coefficient which gives zero already settles the minimum,
    // so the weights' square is not formed. For nonnegative weight
    // controls the square has nonnegative coefficients, and its rounding
    // allowance is at least `f64::MIN_POSITIVE` however small they are.
    // A nonfinite form also gives zero. The degrees are the same as
    // in the three products above, so this skips no degree check.
    if !n.is_finite()
        || (n.f.coefficients().iter().any(|&x| x <= n.err)
            && w.f.coefficients().iter().all(|&x| x >= 0.0))
    {
        return Ok(0.0);
    }
    let ww = w.mul(w).map_err(|_| UNSUPPORTED)?;
    if !ww.is_finite() {
        return Ok(0.0);
    }
    let lb =
        n.f.coefficients()
            .iter()
            .zip(ww.f.coefficients())
            .map(|(&nk, &wk)| (nk - n.err).max(0.0) / (wk + ww.err))
            .fold(f64::INFINITY, f64::min);
    Ok((lb * (1.0 - 4.0 * f64::EPSILON)).max(0.0))
}

/// A heap entry: least bound first, then arrival order.
struct Queued {
    seq: u64,
    piece: Piece,
}

impl PartialEq for Queued {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Queued {}
impl PartialOrd for Queued {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Queued {
    fn cmp(&self, other: &Self) -> Ordering {
        // `BinaryHeap` is a max-heap: the least bound is the greatest.
        other
            .piece
            .lb_sq
            .total_cmp(&self.piece.lb_sq)
            .then(other.seq.cmp(&self.seq))
    }
}

struct Search<'a> {
    curve: &'a NurbsCurve<3>,
    q: Point3,
    domain: Extent1d,
    best_sq: f64,
    best_t: f64,
    eps: f64,
}

impl Search<'_> {
    fn side(&self, t: f64) -> Approach {
        if t >= self.domain.max() {
            Approach::Below
        } else {
            Approach::Above
        }
    }

    fn sq_at(&self, t: f64) -> Option<f64> {
        let c = self.curve.point(t, self.side(t)).ok()?;
        let (dx, dy, dz) = (c[0] - self.q.x, c[1] - self.q.y, c[2] - self.q.z);
        let sq = dx * dx + dy * dy + dz * dz;
        sq.is_finite().then_some(sq)
    }

    fn take(&mut self, sq: f64, t: f64) {
        if sq < self.best_sq {
            self.best_sq = sq;
            self.best_t = t;
        }
    }

    /// The squared distance a region must beat to matter: `(best - eps)^2`.
    fn target_sq(&self) -> f64 {
        let t = self.best_sq.sqrt() - self.eps;
        if t > 0.0 { t * t } else { 0.0 }
    }

    fn tick(budget: &mut Budget, stop: &Stop) -> Result<(), CurveError> {
        budget.charge(1).map_err(CurveError::Exhausted)?;
        stop.check().map_err(|_| CurveError::Stopped)
    }

    /// Newton on `|C - q|^2 / 2` from `t`, kept only where it lowers the distance.
    fn newton(&mut self, t0: f64, budget: &mut Budget, stop: &Stop) -> Result<(), CurveError> {
        let (lo, hi) = (self.domain.min(), self.domain.max());
        let mut t = t0.clamp(lo, hi);
        let Some(mut f) = self.sq_at(t) else {
            return Ok(());
        };
        self.take(f, t);
        for _ in 0..NEWTON_STEPS {
            Self::tick(budget, stop)?;
            let Ok((c, [d1, d2])) = self.curve.jet::<2>(t, self.side(t)) else {
                break;
            };
            let r = [c[0] - self.q.x, c[1] - self.q.y, c[2] - self.q.z];
            let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let g = dot(r, d1);
            let h = dot(d1, d1) + dot(r, d2);
            let step = if h > 0.0 {
                g / h
            } else {
                g / dot(d1, d1).max(f64::MIN_POSITIVE)
            };
            if !step.is_finite() || step == 0.0 {
                break;
            }
            let mut s = 1.0;
            let mut moved = false;
            for _ in 0..HALVINGS {
                let next = (t - s * step).clamp(lo, hi);
                if let Some(fn_) = self.sq_at(next).filter(|&x| x < f) {
                    t = next;
                    f = fn_;
                    self.take(f, t);
                    moved = true;
                    break;
                }
                s *= 0.5;
            }
            if !moved {
                break;
            }
        }
        Ok(())
    }
}

/// The piece of span `s` over `[x, y]` for the query `q`: its enclosed controls and bound.
fn build(
    curve: &NurbsCurve<3>,
    s: usize,
    x: f64,
    y: f64,
    q: [f64; 3],
) -> Result<Piece, CurveError> {
    let homog = controls(curve, s, x, y, Some(q)).ok_or(UNSUPPORTED)?;
    if homog
        .iter()
        .any(|h| h.w.lo.partial_cmp(&0.0) != Some(Ordering::Greater))
    {
        return Err(UNSUPPORTED);
    }
    let d = [0, 1, 2].map(|k| {
        homog
            .iter()
            .filter_map(|h| h.p.get(k).copied())
            .collect::<Vec<_>>()
    });
    let w = homog.iter().map(|h| h.w).collect();
    Piece::new(x, y, d, w)
}

/// A lower bound of `|x - q|^2` over the box `b`, rounded down; infinite for an empty box.
fn box_sq(b: &SpanBox<3>, q: [f64; 3]) -> f64 {
    let mut sum = 0.0;
    for ((&l, &h), &c) in b.lo.iter().zip(&b.hi).zip(&q) {
        let g = if c < l {
            l - c
        } else if c > h {
            c - h
        } else {
            0.0
        };
        sum += g * g;
    }
    // Each gap is within half an ulp, its square and the sum within a few: `16 eps` covers
    // them with room.
    sum * (1.0 - 16.0 * f64::EPSILON)
}

/// What the box heap holds: a node of the span tree, or one span (by its first knot).
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Item {
    Node(usize),
    Span(usize),
}

/// A box heap entry: least bound first, then the item's order.
struct Boxed {
    key: f64,
    item: Item,
}

impl PartialEq for Boxed {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Boxed {}
impl PartialOrd for Boxed {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Boxed {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .key
            .total_cmp(&self.key)
            .then(other.item.cmp(&self.item))
    }
}

/// The span tree read for one query over one range.
struct Walk<'a> {
    tree: &'a SpanTree<3>,
    knots: &'a [f64],
    q: [f64; 3],
    range: Extent1d,
}

impl Walk<'_> {
    /// Span `s`'s part `[x, y]` of the range, when it has one of positive length.
    fn part(&self, s: usize) -> Option<(f64, f64)> {
        let (&a, &b) = (self.knots.get(s)?, self.knots.get(s + 1)?);
        let (x, y) = (a.max(self.range.min()), b.min(self.range.max()));
        (x < y).then_some((x, y))
    }

    /// The parameter range of node `i`'s run of spans.
    fn node_range(&self, i: usize) -> Option<(f64, f64)> {
        let node = self.tree.nodes().get(i)?;
        let spans = self.tree.spans();
        let first = *spans.get(node.run.start)?;
        let last = *spans.get(node.run.end.checked_sub(1)?)?;
        Some((*self.knots.get(first)?, *self.knots.get(last + 1)?))
    }

    /// Whether node `i`'s run can meet the range (some span of it may have a part).
    fn meets(&self, i: usize) -> bool {
        self.node_range(i)
            .is_some_and(|(lo, hi)| lo < self.range.max() && hi > self.range.min())
    }

    /// Queues node `i`'s halves, or a leaf's spans that have a part, by their boxes' bounds.
    fn open(&self, curve: &NurbsCurve<3>, i: usize, boxes: &mut BinaryHeap<Boxed>) {
        let Some(node) = self.tree.nodes().get(i) else {
            return;
        };
        match node.halves {
            Some(halves) => {
                for h in halves {
                    if let Some(n) = self.tree.nodes().get(h).filter(|_| self.meets(h)) {
                        boxes.push(Boxed {
                            key: box_sq(&n.bbox, self.q),
                            item: Item::Node(h),
                        });
                    }
                }
            }
            None => {
                for &s in self.tree.spans().get(node.run.clone()).unwrap_or_default() {
                    if self.part(s).is_some() {
                        boxes.push(Boxed {
                            key: box_sq(&span_box(curve, s), self.q),
                            item: Item::Span(s),
                        });
                    }
                }
            }
        }
    }

    /// The box of the curve over the range: the spans' control boxes where a span lies
    /// wholly in it, the Bezier points of a span's part where the range cuts it.
    fn size(&self, curve: &NurbsCurve<3>) -> Result<([f64; 3], [f64; 3]), CurveError> {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        let mut add = |l: &[f64; 3], h: &[f64; 3]| {
            for k in 0..3 {
                if let (Some(a), Some(b), Some(&x), Some(&y)) =
                    (lo.get_mut(k), hi.get_mut(k), l.get(k), h.get(k))
                {
                    *a = a.min(x);
                    *b = b.max(y);
                }
            }
        };
        let mut stack = if self.tree.nodes().is_empty() {
            Vec::new()
        } else {
            vec![0]
        };
        while let Some(i) = stack.pop() {
            let (Some(node), Some((a, b))) = (self.tree.nodes().get(i), self.node_range(i)) else {
                continue;
            };
            if !(a < self.range.max() && b > self.range.min()) {
                continue;
            }
            if a >= self.range.min() && b <= self.range.max() {
                add(&node.bbox.lo, &node.bbox.hi);
                continue;
            }
            if let Some([l, r]) = node.halves {
                stack.push(r);
                stack.push(l);
                continue;
            }
            for &s in self.tree.spans().get(node.run.clone()).unwrap_or_default() {
                let Some((x, y)) = self.part(s) else { continue };
                if self.knots.get(s) == Some(&x) && self.knots.get(s + 1) == Some(&y) {
                    let bx = span_box(curve, s);
                    add(&bx.lo, &bx.hi);
                    continue;
                }
                for h in controls(curve, s, x, y, None).ok_or(UNSUPPORTED)? {
                    let w = mid(h.w);
                    let v = h.p.map(|c| mid(c) / w);
                    add(&v, &v);
                }
            }
        }
        Ok((lo, hi))
    }

    /// Takes into `search` the nearest end of a span's part of the range (the least `t` of
    /// equal ones), walking the tree best first by box: a node whose box is farther than
    /// the nearest end so far holds no nearer end.
    fn seed(
        &self,
        curve: &NurbsCurve<3>,
        search: &mut Search<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), CurveError> {
        let mut boxes = BinaryHeap::new();
        if !self.tree.nodes().is_empty() {
            boxes.push(Boxed {
                key: 0.0,
                item: Item::Node(0),
            });
        }
        while let Some(Boxed { key, item }) = boxes.pop() {
            if key > search.best_sq {
                break;
            }
            Search::tick(budget, stop)?;
            match item {
                Item::Node(i) => self.open(curve, i, &mut boxes),
                Item::Span(s) => {
                    let Some((x, y)) = self.part(s) else { continue };
                    for t in [x, y] {
                        if let Some(sq) = search.sq_at(t) {
                            let nearer =
                                sq < search.best_sq || (sq == search.best_sq && t < search.best_t);
                            if nearer {
                                search.best_sq = sq;
                                search.best_t = t;
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

/// The nearest point of a degree-1 `curve` to `p` over `over`, in closed form (no search).
///
/// Each span `[a, b]` is the segment `A B` of its two control points as a point is read, the
/// stored numerators over their weights (a numerator that underflowed is far from its control
/// point's: row PF8858), reached by the
/// fraction `l(s) = wb s / (wa (1 - s) + wb s)` of `s = (t - a)/(b - a)`, increasing in `s`
/// (the weights are positive). The span's part in `over` is `l` over `[l(sx), l(sy)]`; the
/// nearest point of a segment is the projection `(p - A).(B - A) / |B - A|^2` clamped to it,
/// and `s = l wa / (wb (1 - l) + l wa)` inverts the fraction exactly. A clamped foot is the
/// range's end itself, never a round trip through `l`. The nearest of the spans' feet is the
/// answer, the first (least `t`) of equal ones.
///
/// Past [`PLAIN_WEIGHTS`] the fraction and its inverse are formed with their products' exponents
/// apart ([`share`]), and the answer is held to the segments' own nearest place ([`FOOT_REL`]): the
/// weights may be so few of the least double, or so far apart, that no parameter reaches it.
///
/// # Errors
///
/// [`Unsupported::NurbsInversion`] for a malformed curve and for such a foot.
///
/// `more` is asked before each further [`BLOCK`] of segments, and of weights, is read.
fn linear(
    curve: &NurbsCurve<3>,
    p: Point3,
    over: Extent1d,
    more: &mut dyn FnMut() -> Result<(), CurveError>,
) -> Result<Foot, CurveError> {
    // perf: within these weights a stored numerator is its control point's to a rounding, or to
    // 1e-200 of a unit where it underflowed, and no product loses bits: the same segments, read
    // with no quotients, in a loop of their own.
    let mut plain = true;
    for (k, block) in curve
        .weights()
        .unwrap_or_default()
        .chunks(BLOCK)
        .enumerate()
    {
        if k > 0 {
            more()?;
        }
        plain = block.iter().all(|w| PLAIN_WEIGHTS.contains(w));
        if !plain {
            break;
        }
    }
    if plain {
        linear_by::<false>(curve, p, over, more)
    } else {
        linear_apart(curve, p, over, more)
    }
}

/// [`linear`] past [`PLAIN_WEIGHTS`].
#[cold]
#[inline(never)]
fn linear_apart(
    curve: &NurbsCurve<3>,
    p: Point3,
    over: Extent1d,
    more: &mut dyn FnMut() -> Result<(), CurveError>,
) -> Result<Foot, CurveError> {
    linear_by::<true>(curve, p, over, more)
}

/// [`linear`], with the products' exponents taken `APART` or not.
#[inline]
fn linear_by<const APART: bool>(
    curve: &NurbsCurve<3>,
    p: Point3,
    over: Extent1d,
    more: &mut dyn FnMut() -> Result<(), CurveError>,
) -> Result<Foot, CurveError> {
    let knots = curve.knots();
    let points = curve.points();
    let weight = |i: usize| curve.weights().map_or(Some(1.0), |w| w.get(i).copied());
    let stored = |i: usize, w: f64| -> Option<[f64; 3]> {
        Some(curve.weighted_points()?.get(i)?.map(|x| x / w))
    };
    // the nearest place of the segments themselves, and how far past it a foot may be
    let mut nearest = (f64::INFINITY, 0.0);
    let side = |t: f64| {
        if t >= over.max() {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let q = [p.x, p.y, p.z];
    let mut best: Option<Foot> = None;
    for s in 1..points.len() {
        if s > BLOCK && s % BLOCK == 1 {
            more()?;
        }
        let (Some(&a), Some(&b)) = (knots.get(s), knots.get(s + 1)) else {
            return Err(UNSUPPORTED);
        };
        let (x, y) = (a.max(over.min()), b.min(over.max()));
        if !(a < b && x <= y) {
            continue;
        }
        let (Some(mut pa), Some(mut pb), Some(wa), Some(wb)) =
            (points.get(s - 1), points.get(s), weight(s - 1), weight(s))
        else {
            return Err(UNSUPPORTED);
        };
        let ends;
        if APART {
            let (Some(a), Some(b)) = (stored(s - 1, wa), stored(s, wb)) else {
                return Err(UNSUPPORTED);
            };
            ends = [a, b];
            let [a, b] = &ends;
            (pa, pb) = (a, b);
        }
        if APART && !(b - a).is_finite() {
            return Err(UNSUPPORTED);
        }
        let frac = |t: f64| {
            if APART {
                // each knot difference is rounded once: `1 - (t - a)/(b - a)` has lost the whole
                // of a small `b - t`, which a lesser weight there makes a share of the segment
                return share([wb, t - a], [wa, b - t]);
            }
            let u = (t - a) / (b - a);
            wb * u / (wa * (1.0 - u) + wb * u)
        };
        let ab = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
        let ap = [q[0] - pa[0], q[1] - pa[1], q[2] - pa[2]];
        let len_sq: f64 = ab.iter().map(|c| c * c).sum();
        let along: f64 = ab.iter().zip(&ap).map(|(u, v)| u * v).sum();
        let (lx, ly) = (frac(x), frac(y));
        // A point segment (`len_sq` 0) is nearest everywhere: its range's start.
        let l = if len_sq > 0.0 { along / len_sq } else { lx };
        if APART {
            let l = l.max(lx).min(ly);
            let off = ap.iter().zip(&ab).map(|(p, d)| (p - l * d) * (p - l * d));
            let off = off.sum::<f64>().sqrt();
            if off < nearest.0 {
                let scale = pa.iter().chain(pb).chain(&q);
                let scale = scale.fold(0.0_f64, |m, c| m.max(c.abs()));
                let gap = FOOT_REL * (len_sq.sqrt() + off);
                nearest = (off, gap.max(NOISE * scale));
            }
        }
        let t = if l <= lx {
            x
        } else if l >= ly {
            y
        } else {
            let at = if APART {
                // from the nearer knot, where the parameter is as fine as it is stored
                let (from_a, from_b) = ([l, wa], [wb, 1.0 - l]);
                if share(from_a, from_b) <= 0.5 {
                    a + share_of(b - a, from_a, from_b)
                } else {
                    b - share_of(b - a, from_b, from_a)
                }
            } else {
                a + (b - a) * (l * wa / (wb * (1.0 - l) + l * wa))
            };
            at.clamp(x, y)
        };
        let c = curve.point(t, side(t)).map_err(|_| UNSUPPORTED)?;
        let point = Point3::new(c[0], c[1], c[2]);
        let distance = (p - point).length();
        if best.is_none_or(|f| distance < f.distance) {
            best = Some(Foot {
                at: t,
                point,
                distance,
            });
        }
    }
    match best {
        Some(foot) if !APART || foot.distance <= nearest.0 + nearest.1 => Ok(foot),
        _ => Err(UNSUPPORTED),
    }
}

/// `p q / (p q + r s)` for finite factors not below zero, not both products zero.
fn share(near: [f64; 2], far: [f64; 2]) -> f64 {
    share_of(1.0, near, far)
}

/// `d p q / (p q + r s)`, `d` finite and above zero, for finite factors not below zero, not both
/// products zero: the mantissas and the exponents are taken apart, so nothing underflows or
/// overflows on the way, and the answer is rounded among the subnormals only as it is given.
fn share_of(d: f64, [p, q]: [f64; 2], [r, s]: [f64; 2]) -> f64 {
    let ((m, e), (n, f)) = (product(p, q), product(r, s));
    if m == 0.0 {
        return 0.0;
    }
    if n == 0.0 {
        return d;
    }
    // `2^e m / (2^e m + 2^f n)`: a term `2^-1074` of the greater one adds nothing to it
    let gap = f - e;
    if gap <= 0 {
        return d * (m / (m + n * two_to(gap.max(-1074))));
    }
    let (dm, de) = parts(d);
    let part = dm * (m / (n + m * two_to((-gap).max(-1074))));
    let k = de - gap;
    if k >= -1000 {
        part * two_to(k)
    } else {
        // the first product is exact, so the answer is rounded once
        part * two_to(-1000) * two_to((k + 1000).max(-1074))
    }
}

/// `x y` as `m 2^e`, `m` rounded once and in `[1, 4)`, or 0.
fn product(x: f64, y: f64) -> (f64, i32) {
    let ((m, e), (n, f)) = (parts(x), parts(y));
    (m * n, e + f)
}

/// `x`, finite and not below zero, as `m 2^e` exactly, `m` in `[1, 2)`, or 0.
fn parts(x: f64) -> (f64, i32) {
    let (x, by) = if x < f64::MIN_POSITIVE {
        (x * two_to(64), -64)
    } else {
        (x, 0)
    };
    if x == 0.0 {
        return (0.0, 0);
    }
    let e = ((x.to_bits() >> 52) & 0x7ff) as i32 - 1023;
    // two steps: `2^-1023` is no normal number
    (x * two_to(-(e / 2)) * two_to(-(e - e / 2)), e + by)
}

/// `2^e` for `e` in `-1074..=1023`, exactly.
fn two_to(e: i32) -> f64 {
    if e < -1022 {
        f64::from_bits(1 << (e + 1074).max(0))
    } else {
        f64::from_bits(((e + 1023) as u64) << 52)
    }
}

/// The foot of a non-finite query: every part NaN, outside (as evaluation gives).
fn nan_foot() -> Inversion {
    let nan = f64::NAN;
    Inversion::Outside(Foot {
        at: nan,
        point: Point3::new(nan, nan, nan),
        distance: nan,
    })
}

/// The range searched for `p` and whether its foot is inside `domain`: `domain` cut to the
/// curve's own when they meet, else the curve's own; `None` for a non-finite query.
fn range(curve: &NurbsCurve<3>, p: Point3, domain: Option<&Extent1d>) -> Option<(Extent1d, bool)> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return None;
    }
    let own = curve.domain();
    Some(match domain {
        Some(d) => d.intersect(own).map_or((own, false), |i| (i, true)),
        None => (own, true),
    })
}

/// A point of `curve` over `domain` near `p`, by Newton from `start` alone (no search, so
/// a local nearest only): its parameter. `None` where `p` is not finite, `domain` misses
/// the curve's own, or no point evaluates. Each Newton step is one unit of `budget`.
pub(crate) fn local_foot(
    curve: &NurbsCurve<3>,
    p: Point3,
    domain: &Extent1d,
    start: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, CurveError> {
    let Some((domain, true)) = range(curve, p, Some(domain)) else {
        return Ok(None);
    };
    let mut search = Search {
        curve,
        q: p,
        domain,
        best_sq: f64::INFINITY,
        best_t: start,
        eps: 0.0,
    };
    search.newton(start, budget, stop)?;
    Ok(search.best_sq.is_finite().then_some(search.best_t))
}

/// The nearest point of a degree-1 `curve` to `p` over `domain`, in closed form ([`linear`]):
/// inside `domain` when it meets the curve's own, as [`invert`]. `more` is asked before each
/// further [`BLOCK`] of its segments is read.
///
/// # Errors
///
/// [`Unsupported::NurbsInversion`] for a curve that is not degree 1.
pub(crate) fn invert_linear(
    curve: &NurbsCurve<3>,
    p: Point3,
    domain: Option<&Extent1d>,
    more: &mut dyn FnMut() -> Result<(), CurveError>,
) -> Result<Inversion, CurveError> {
    if curve.degree() != 1 {
        return Err(UNSUPPORTED);
    }
    let Some((search, inside)) = range(curve, p, domain) else {
        return Ok(nan_foot());
    };
    let foot = linear(curve, p, search, more)?;
    Ok(if inside {
        Inversion::Inside(foot)
    } else {
        Inversion::Outside(foot)
    })
}

/// The nearest point of `curve` to `p` over `domain` (`None`: the curve's own).
///
/// A degree-1 curve is answered in closed form ([`linear`]), each further [`BLOCK`] of its
/// segments, and of its weights, a unit of `budget`; a higher degree by the search.
pub(crate) fn invert(
    curve: &NurbsCurve<3>,
    p: Point3,
    domain: Option<&Extent1d>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Inversion, CurveError> {
    stop.check().map_err(|_| CurveError::Stopped)?;
    if curve.degree() == 1 {
        return invert_linear(curve, p, domain, &mut || Search::tick(budget, stop));
    }
    let Some((search, inside)) = range(curve, p, domain) else {
        return Ok(nan_foot());
    };
    let tree = Arc::clone(curve.span_tree());
    let knots = curve.knots();
    let q = [p.x, p.y, p.z];
    let mut search = Search {
        curve,
        q: p,
        domain: search,
        best_sq: f64::INFINITY,
        best_t: search.min(),
        eps: 0.0,
    };
    let walk = Walk {
        tree: &tree,
        knots,
        q,
        range: search.domain,
    };
    // A domain of one value, or one no span meets: the point there.
    if let Some(sq) = search.sq_at(search.best_t) {
        search.best_sq = sq;
    }
    // The size of the problem, from the boxes of the spans the range meets.
    let (lo, hi) = walk.size(curve)?;
    let scale = lo
        .iter()
        .chain(&hi)
        .chain(&q)
        .filter(|x| x.is_finite())
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    let diagonal = lo
        .iter()
        .zip(&hi)
        .map(|(l, h)| if h >= l { (h - l) * (h - l) } else { 0.0 })
        .sum::<f64>()
        .sqrt();
    // The seed: the nearest end of a span's part of the range, the first (least `t`) of
    // equal ones, found best first by box.
    walk.seed(curve, &mut search, budget, stop)?;
    let seed = search.best_t;
    search.newton(seed, budget, stop)?;
    search.eps = (GAP_REL * (diagonal + search.best_sq.sqrt())).max(NOISE * scale);
    let floor = DEPTH_FLOOR * (search.domain.max() - search.domain.min());
    // Two heaps: the tree's nodes and spans not yet built, by their boxes' bound, and the
    // built pieces, by their own. Before a piece is taken, every node or span whose bound is
    // not above the piece's is opened, so the piece taken is the least of all the curve's
    // (by bound, then sequence) as if every span had been built first: the result does not
    // depend on the tree's shape. A node or span at or past the target is dropped: the
    // target only falls, and every piece under it is bounded by its box.
    let mut boxes: BinaryHeap<Boxed> = BinaryHeap::new();
    if !tree.nodes().is_empty() {
        boxes.push(Boxed {
            key: 0.0,
            item: Item::Node(0),
        });
    }
    let mut heap = BinaryHeap::new();
    // Initial pieces are ordered by span index, halves after every span (as when every
    // span was queued first, in order).
    let mut seq = u64::try_from(knots.len()).unwrap_or(u64::MAX);
    loop {
        while let Some(top) = boxes.peek() {
            let target = search.target_sq();
            if top.key >= target {
                boxes.clear();
                break;
            }
            if heap
                .peek()
                .is_some_and(|p: &Queued| top.key > p.piece.lb_sq)
            {
                break;
            }
            let Some(Boxed { key, item }) = boxes.pop() else {
                break;
            };
            Search::tick(budget, stop)?;
            match item {
                Item::Node(i) => walk.open(curve, i, &mut boxes),
                Item::Span(s) => {
                    let Some((x, y)) = walk.part(s) else { continue };
                    let mut piece = build(curve, s, x, y, q)?;
                    // Both bounds hold the span's distance: keep the greater.
                    piece.lb_sq = piece.lb_sq.max(key);
                    if piece.lb_sq < target {
                        heap.push(Queued {
                            seq: u64::try_from(s).unwrap_or(u64::MAX),
                            piece,
                        });
                    }
                }
            }
        }
        let Some(Queued { piece, .. }) = heap.pop() else {
            break;
        };
        if piece.lb_sq >= search.target_sq() {
            break; // the least bound left: every other is no lower
        }
        Search::tick(budget, stop)?;
        let ends = piece.ends();
        for (sq, t) in ends {
            if sq < search.best_sq {
                let gain = search.best_sq.sqrt() - sq.sqrt();
                search.take(sq, t);
                if gain > search.eps {
                    search.newton(t, budget, stop)?;
                }
            }
        }
        if piece.lb_sq >= search.target_sq() {
            continue;
        }
        if let Some(children) = piece.split(floor)? {
            for child in children {
                if child.lb_sq < search.target_sq() {
                    seq += 1;
                    heap.push(Queued { seq, piece: child });
                }
            }
        }
    }
    // Polish the place: the search fixed the distance, Newton fixes the parameter.
    let best = search.best_t;
    search.newton(best, budget, stop)?;
    let t = search.best_t;
    let c = curve.point(t, search.side(t)).map_err(|_| UNSUPPORTED)?;
    let point = Point3::new(c[0], c[1], c[2]);
    let foot = Foot {
        at: t,
        point,
        distance: (p - point).length(),
    };
    Ok(if inside {
        Inversion::Inside(foot)
    } else {
        Inversion::Outside(foot)
    })
}

/// Whether a point of `curve` over `domain` lies within `d` of `p`: [`invert`]'s answer compared with `d`,
/// but for a distance within the gap of it. A piece of the curve farther off than `d` is dropped at once and
/// the first point found as near ends the search, where a foot is polished to the gap.
///
/// Paid and polled as [`invert`].
pub(crate) fn comes_within(
    curve: &NurbsCurve<3>,
    p: Point3,
    domain: &Extent1d,
    d: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    stop.check().map_err(|_| CurveError::Stopped)?;
    if curve.degree() == 1 {
        let found = invert_linear(curve, p, Some(domain), &mut || Search::tick(budget, stop))?;
        return Ok(matches!(found, Inversion::Inside(f) if f.distance <= d));
    }
    let Some((over, true)) = range(curve, p, Some(domain)) else {
        return Ok(false);
    };
    let tree = Arc::clone(curve.span_tree());
    let q = [p.x, p.y, p.z];
    let mut search = Search {
        curve,
        q: p,
        domain: over,
        best_sq: f64::INFINITY,
        best_t: over.min(),
        eps: 0.0,
    };
    let walk = Walk {
        tree: &tree,
        knots: curve.knots(),
        q,
        range: over,
    };
    let reached = |search: &Search<'_>| search.best_sq.sqrt() <= d;
    for t in [over.min(), over.max()] {
        if let Some(sq) = search.sq_at(t) {
            search.take(sq, t);
        }
    }
    if reached(&search) {
        return Ok(true);
    }
    // what is no nearer than this is passed by: as wide a gap as an inversion leaves
    let size = q.iter().fold(d, |m, c| m.max(c.abs()));
    let least = (d - (GAP_REL * d).max(NOISE * size)).max(0.0);
    let far = |lb_sq: f64| lb_sq >= least * least && lb_sq > 0.0;
    let floor = DEPTH_FLOOR * (over.max() - over.min());
    let mut boxes: BinaryHeap<Boxed> = BinaryHeap::new();
    if !tree.nodes().is_empty() {
        boxes.push(Boxed {
            key: 0.0,
            item: Item::Node(0),
        });
    }
    // the nearest box first
    while let Some(Boxed { key, item }) = boxes.pop() {
        if far(key) {
            break;
        }
        Search::tick(budget, stop)?;
        let s = match item {
            Item::Node(i) => {
                walk.open(curve, i, &mut boxes);
                continue;
            }
            Item::Span(s) => s,
        };
        let Some((x, y)) = walk.part(s) else { continue };
        let mut pieces = vec![build(curve, s, x, y, q)?];
        while let Some(piece) = pieces.pop() {
            if far(piece.lb_sq) {
                continue;
            }
            Search::tick(budget, stop)?;
            let [a, b] = piece.ends();
            let (sq, t) = if b.0 < a.0 { b } else { a };
            if sq < search.best_sq {
                search.newton(t, budget, stop)?;
                if reached(&search) {
                    return Ok(true);
                }
            }
            if let Some([l, r]) = piece.split(floor)? {
                // the nearer half is read first
                let halves = if l.lb_sq <= r.lb_sq { [r, l] } else { [l, r] };
                pieces.extend(halves);
            }
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_nurbs::KnotVector;

    const W: f64 = core::f64::consts::FRAC_1_SQRT_2;

    /// The full circle of radius `r` in the plane `z = o.2`, about `(o.0, o.1)`: nine
    /// rational quadratic points.
    fn circle(r: f64, o: [f64; 3]) -> NurbsCurve<3> {
        let k = KnotVector::new(
            2,
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap();
        let c = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let pts = c
            .iter()
            .map(|&(x, y)| [o[0] + r * x, o[1] + r * y, o[2]])
            .collect();
        let w = (0..9).map(|i| if i % 2 == 0 { 1.0 } else { W }).collect();
        NurbsCurve::<3>::new(k, pts, Some(w)).unwrap()
    }

    fn run(c: &NurbsCurve<3>, p: [f64; 3], domain: Option<&Extent1d>) -> (Inversion, u64) {
        let mut b = Budget::new(200_000);
        let r = invert(
            c,
            Point3::new(p[0], p[1], p[2]),
            domain,
            &mut b,
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{p:?}: {e:?}"));
        (r, b.used())
    }

    #[test]
    fn halving_reuses_the_row_without_changing_either_boundary() {
        for n in 1..=18 {
            let controls: Vec<_> = (0..n)
                .map(|i| {
                    let x = f64::from(i * i - 3 * i - 1) / 7.0;
                    Ivl::new(x.next_down(), x.next_up())
                })
                .collect();
            let (left, right) = halves(&controls);
            let mut row = controls;
            assert_eq!((left.len(), right.len()), (row.len(), row.len()));
            for (a, b) in left.iter().zip(right.iter().rev()) {
                assert_eq!((*a, *b), (row[0], row[row.len() - 1]));
                row = row
                    .windows(2)
                    .map(|w| (w[0] + w[1]) * Ivl::from(0.5))
                    .collect();
            }
        }
    }

    #[test]
    fn a_zero_lower_bound_matches_the_full_quotient() {
        for scale in [f64::MIN_POSITIVE, 0.5, 1.0, 2.0, 1e150] {
            let form = |v| Bounded {
                f: Bernstein2::new(2, 0, v).unwrap(),
                err: f64::EPSILON,
            };
            let w = form(vec![scale, scale * W, scale]);
            let ww = w.mul(&w).unwrap();
            for a in [-1., 0., 2.] {
                let d = [
                    form(vec![a, 1., 2.]),
                    form(vec![0., 0.5, 0.]),
                    form(vec![0., 0., 0.]),
                ];
                let mut n = d[0].mul(&d[0]).unwrap();
                for v in &d[1..] {
                    n = n.add(&v.mul(v).unwrap()).unwrap();
                }
                let min =
                    n.f.coefficients()
                        .iter()
                        .zip(ww.f.coefficients())
                        .map(|(&x, &y)| (x - n.err).max(0.) / (y + ww.err))
                        .fold(f64::INFINITY, f64::min);
                let expected = (min * (1. - 4. * f64::EPSILON)).max(0.);
                assert_eq!(
                    lower_bound_sq(&d, &w).unwrap().to_bits(),
                    expected.to_bits()
                );
            }
        }
    }

    /// Weights and points at the ends of the doubles' range give the bits of the plain
    /// formula, on the way that skips the weights' square and on the other.
    #[test]
    fn a_lower_bound_is_the_plain_quotient_at_the_ends_of_the_range() {
        let plain = |d: &[Bounded; 3], w: &Bounded| {
            let [x, y, z] = d.each_ref().map(|c| c.mul(c).unwrap());
            let (n, ww) = (x.add(&y).unwrap().add(&z).unwrap(), w.mul(w).unwrap());
            if !(n.is_finite() && ww.is_finite()) {
                return 0.0;
            }
            // whatever the size of the weights: the reason the skipped quotient is a number
            assert!(ww.err >= f64::MIN_POSITIVE);
            let least =
                n.f.coefficients()
                    .iter()
                    .zip(ww.f.coefficients())
                    .map(|(&x, &y)| (x - n.err).max(0.0) / (y + ww.err))
                    .fold(f64::INFINITY, f64::min);
            (least * (1.0 - 4.0 * f64::EPSILON)).max(0.0)
        };
        let tiny = f64::from_bits(1);
        let form = |v: [f64; 3], err| Bounded {
            f: Bernstein2::new(2, 0, v.to_vec()).unwrap(),
            err,
        };
        let points = [
            [3.0, 4.0, 5.0],
            [0.0, 1.0, 2.0],
            [tiny, 1e-170, 1e-150],
            [1e150, 1e155, 1.0],
            [f64::NAN, 1.0, 1.0],
            [f64::INFINITY, 0.0, 1.0],
        ];
        let weights = [
            [1.0, W, 1.0],
            [0.0, -0.0, 0.0],
            [tiny, 1e-310, f64::MIN_POSITIVE],
            [1.0, -0.5, 1.0],
            [1e155, 1.0, 1.0],
            [f64::NAN, 1.0, 1.0],
        ];
        let (mut zero, mut above) = (0, 0);
        for a in points {
            for b in points {
                for w in weights {
                    for err in [0.0, tiny, 1e-16, 0.1] {
                        let d = [form(a, err), form(b, err), form([0.0; 3], err)];
                        let w = form(w, err);
                        let got = lower_bound_sq(&d, &w).unwrap();
                        assert_eq!(got.to_bits(), plain(&d, &w).to_bits(), "{d:?} {w:?}");
                        if got > 0.0 {
                            above += 1;
                        } else {
                            zero += 1;
                        }
                    }
                }
            }
        }
        assert!(zero > 100 && above > 50, "{zero} {above}");
    }

    #[test]
    fn a_circle_gives_the_analytic_distance_and_a_query_at_its_centre_finishes() {
        for o in [[0.0; 3], [3.1, -2.7, 1.9], [12000.0, -8000.0, 5000.0]] {
            let c = circle(2.0, o);
            let tol = 1e-11 + 64.0 * f64::EPSILON * 12000.0 * f64::from(o[0] > 1e3);
            for d in [
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 0.7],
                [0.5, 0.3, 0.2],
                [3.0, -1.0, -0.4],
            ] {
                let p = [o[0] + d[0], o[1] + d[1], o[2] + d[2]];
                let (r, used) = run(&c, p, None);
                let rho = scx_num::fmath::hypot(d[0], d[1]);
                let want = scx_num::fmath::hypot(rho - 2.0, d[2]);
                let f = r.into_foot();
                assert!(
                    (f.distance - want).abs() <= tol,
                    "{o:?} {d:?}: {} {want}",
                    f.distance
                );
                println!("circle {o:?} {d:?}: work {used}");
                assert!(used < 400, "{o:?} {d:?}: work {used}");
            }
        }
    }

    /// Out along `y = 2^-17` and back along `y = 2^-16` at a weight so small that the stored
    /// `y` is zero there: the curve passes through the origin on its way back. The search starts
    /// on the way out, whose ends are nearer; the control points alone say nothing is nearer than
    /// that, and it was given as the nearest (row PF8613).
    #[test]
    fn a_stretch_whose_numerators_underflow_is_not_ruled_out() {
        let k = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
        let (out, back) = (1.0 / 131_072.0, 1.0 / 65_536.0);
        let points = vec![
            [-0.5, out, 0.0],
            [0.0, out, 0.0],
            [0.5, out, 0.0],
            [5.0, 0.0, 0.0],
            [1.0, back, 0.0],
            [0.0, back, 0.0],
            [-1.0, back, 0.0],
        ];
        let w = f64::from_bits(1 << 14);
        let weights = vec![1.0, 1.0, 1.0, 1.0, w, w, w];
        let c = NurbsCurve::new(KnotVector::new(2, k).unwrap(), points, Some(weights)).unwrap();
        assert_eq!(c.point(2.5, Approach::Above).unwrap(), [0.0; 3]);
        let (r, _) = run(&c, [0.0; 3], None);
        assert_eq!((r.foot().at, r.foot().distance), (2.5, 0.0));
    }

    /// Degree one: control points 2^-16 either side of the axis at a weight of `2^-1060`, which
    /// stores them on it. The foot of `(1/4, 1000)` is at `x = 1/4`, `t = 0.625`; along the
    /// control points' own segment it was `2000 / 2^18` of the length short (row PF8858).
    #[test]
    fn a_segment_whose_numerators_underflow_is_read_as_stored() {
        let y = 1.0 / 65_536.0;
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![[-1.0, y, 0.0], [1.0, -y, 0.0]];
        let c = NurbsCurve::new(knots, points, Some(vec![f64::from_bits(1 << 14); 2])).unwrap();
        let (r, _) = run(&c, [0.25, 1000.0, 0.0], None);
        assert!((r.foot().at - 0.625).abs() < 1e-12, "{:?}", r.foot());
    }

    /// Two subnormal weights, 3 and 5 of the least double: the fraction's products are read to
    /// full precision, so the foot of `(1/2, 1)` on the segment from the origin to `(1, 0)` is
    /// `s = 3 / (3 + 5)` and not an end (row PF8858).
    #[test]
    fn a_segment_of_the_least_weights_has_its_own_foot() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let weights = Some(vec![f64::from_bits(3), f64::from_bits(5)]);
        let points = vec![[0.0; 3], [1.0, 0.0, 0.0]];
        let c = NurbsCurve::new(knots, points, weights).unwrap();
        let foot = linear(&c, Point3::new(0.5, 1.0, 0.0), c.domain(), &mut || Ok(())).unwrap();
        assert!((foot.at - 0.375).abs() < 1e-15, "{foot:?}");
    }

    /// A weight a few of the least double beside a common one (t2 1294B): the segment from the
    /// origin to `(1, 0, 0)` turns within a few of the least double of its start, and the curve's
    /// own point there is its foot. Scaled together the lesser weight lost its digits.
    #[test]
    fn a_segment_of_a_least_and_a_common_weight_has_its_own_foot() {
        let m = f64::from_bits(1);
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let curve = |wa: f64, wb: f64| {
            let points = vec![[0.0; 3], [1.0, 0.0, 0.0]];
            NurbsCurve::new(knots.clone(), points, Some(vec![wa, wb])).unwrap()
        };
        for (wa, x) in [(3.0 * m, 4.0 / 7.0), (m, 0.8), (4.0 * m, 0.5)] {
            let c = curve(wa, 4.0);
            let own = c.point(m, Approach::Above).unwrap();
            assert!((own[0] - x).abs() < 1e-15, "{own:?}");
            for y in [0.0, 1.0] {
                let foot =
                    linear(&c, Point3::new(own[0], y, 0.0), c.domain(), &mut || Ok(())).unwrap();
                assert_eq!((foot.at, foot.distance), (m, y), "{x}: {foot:?}");
            }
            // the other way round it turns within the last rounding of its end: no parameter
            // is near the place, so there is no foot; the ends' own are there
            let c = curve(4.0, wa);
            for (x, foot) in [(1.0 - x, None), (-1.0, Some(0.0)), (2.0, Some(1.0))] {
                let got = linear(&c, Point3::new(x, 1.0, 0.0), c.domain(), &mut || Ok(()));
                assert_eq!(got.ok().map(|f| f.at), foot, "{x}");
            }
        }
        // between two parameters the least double apart there is no foot either
        let c = curve(m, 4.0);
        assert!(linear(&c, Point3::new(0.4, 0.0, 0.0), c.domain(), &mut || Ok(())).is_err());
        // and the greatest weights, whose sum is past the greatest double
        let c = curve(1e308, 1.5e308);
        if let Ok(foot) = linear(&c, Point3::new(0.6, 1.0, 0.0), c.domain(), &mut || Ok(())) {
            assert!((foot.at - 0.5).abs() < 1e-15, "{foot:?}");
        }
    }

    /// A small weight at a segment's end at `t = 0` (t2 1296T): the curve turns within about that
    /// weight of the knot, where a parameter is told from the knot though its share of the span,
    /// taken from the other knot, is 1. The segment `x` in `0..=1`; its own point at `f w` from
    /// the knot is `x = 1/(1 + f)` of the way from there, trimmed at `3 w` or not, and the same
    /// the other way round.
    #[test]
    fn a_segment_that_turns_beside_a_knot_has_its_own_foot() {
        let points = || vec![[0.0; 3], [1.0, 0.0, 0.0]];
        for w in [1e-95, 1e-100, 1e-160, 1e-290] {
            let upper = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 0.0]).unwrap();
            let upper = NurbsCurve::new(upper, points(), Some(vec![1.0, w])).unwrap();
            let lower = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let lower = NurbsCurve::new(lower, points(), Some(vec![w, 1.0])).unwrap();
            for (c, sign) in [(&upper, -1.0), (&lower, 1.0)] {
                let end = sign * 3.0 * w;
                let trimmed = Extent1d::new(end.min(0.0), end.max(0.0)).unwrap();
                for over in [trimmed, c.domain()] {
                    for f in [0.125, 0.5, 1.0, 1.5, 3.0] {
                        let t = sign * f * w;
                        let own = c.point(t, Approach::Above).unwrap()[0];
                        let x = if sign < 0.0 {
                            1.0 / (1.0 + f)
                        } else {
                            f / (1.0 + f)
                        };
                        assert!((own - x).abs() < 1e-15, "{w} {t}: {own}");
                        for y in [0.0, 1.0] {
                            let foot =
                                linear(c, Point3::new(own, y, 0.0), over, &mut || Ok(())).unwrap();
                            assert!((foot.at - t).abs() <= 1e-14 * w, "{w} {t}: {foot:?}");
                            assert!((foot.distance - y).abs() < 1e-15, "{w} {t}: {foot:?}");
                        }
                    }
                }
            }
            // the same turn beside a knot at 1 is finer than a parameter there: no foot
            let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let c = NurbsCurve::new(k, points(), Some(vec![1.0, w])).unwrap();
            assert!(linear(&c, Point3::new(0.5, 0.0, 0.0), c.domain(), &mut || Ok(())).is_err());
        }
    }

    /// The fraction against its value by hand at the exponents' ends.
    #[test]
    fn a_share_keeps_both_products() {
        let m = f64::from_bits(1);
        assert_eq!(share([4.0, m], [3.0 * m, 1.0]), 4.0 / 7.0);
        assert_eq!(share([4.0, m], [4.0 * m, 1.0]), 0.5);
        assert_eq!(share([0.5, 3.0 * m], [1.0, 1.0]), 2.0 * m);
        assert_eq!(share([m, m], [1.0, 1.0]), 0.0);
        assert_eq!(share([1.0, 1.0], [m, m]), 1.0);
        assert_eq!(share([0.0, 1.0], [m, 1.0]), 0.0);
        assert_eq!(share([m, 1.0], [4.0, 0.0]), 1.0);
        assert_eq!(share([1.5e308, 0.5], [1.5e308, 0.5]), 0.5);
        assert_eq!(share([f64::MAX, f64::MAX], [f64::MAX, f64::MAX]), 0.5);
        assert_eq!(share([1.0, 3.0], [1.0, 1.0]), 0.75);
        assert_eq!(share_of(8.0, [1.0, 1.0], [3.0, 1.0]), 2.0);
        assert_eq!(share_of(1e300, [m, 1.0], [1.0, 1.0]), 1e300 * m);
        assert_eq!(share_of(2.0 * m, [1.0, 1.0], [1.0, 1.0]), m);
    }

    /// The unit segment as a polyline of `n` equal spans, with these weights.
    fn polyline(n: u32, weights: Option<Vec<f64>>) -> NurbsCurve<3> {
        let at = |k: u32| f64::from(k) / f64::from(n);
        let ends = [vec![0.0], (0..=n).map(at).collect(), vec![1.0]];
        let points = (0..=n).map(|k| [at(k), 0.0, 0.0]).collect();
        NurbsCurve::new(KnotVector::new(1, ends.concat()).unwrap(), points, weights).unwrap()
    }

    /// Each 64 segments of a polyline past the first 64 are a unit, paid before they are read, and
    /// a stop between two such ends the search there. Its weights are paid for the same way.
    #[test]
    fn a_polyline_s_foot_is_paid_for_by_the_block() {
        let end = Point3::new(1.0, 1.0, 0.0);
        let look = |c: &NurbsCurve<3>, limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            (invert(c, end, None, &mut budget, stop), budget.used())
        };
        let go = Stop::new();
        for (n, units) in [
            (2, 0),
            (64, 0),
            (65, 1),
            (128, 1),
            (10_000, 156),
            (20_000, 312),
        ] {
            let c = polyline(n, None);
            let (foot, used) = look(&c, units, &go);
            assert_eq!((foot.unwrap().foot().at, used), (1.0, units), "{n}");
            if let Some(short) = units.checked_sub(1) {
                let (foot, used) = look(&c, short, &go);
                assert!(
                    matches!(foot, Err(CurveError::Exhausted(_))),
                    "{n}: {foot:?}"
                );
                assert_eq!(used, units, "{n}");
            }
        }
        // (the weights are one more than the segments)
        for (n, units) in [(63, 0), (64, 1), (65, 2), (128, 3)] {
            let weighted = polyline(n, Some(vec![2.0; n as usize + 1]));
            assert_eq!(look(&weighted, 100, &go).1, units, "{n}");
        }
        // a stop set once the search is under way
        let (c, stop, mut budget) = (polyline(20_000, None), Stop::new(), Budget::new(1000));
        let mut blocks = 0;
        let foot = invert_linear(&c, end, None, &mut || {
            blocks += 1;
            if blocks == 100 {
                stop.set();
            }
            Search::tick(&mut budget, &stop)
        });
        assert!(matches!(foot, Err(CurveError::Stopped)), "{foot:?}");
        assert_eq!(budget.used(), 100);
    }

    #[test]
    fn a_cubic_is_no_farther_than_a_dense_sample() {
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::<3>::new(
            k,
            vec![
                [0.0, 0.0, 0.0],
                [1.0, 3.0, 0.5],
                [2.0, -1.0, 1.0],
                [4.0, 2.0, -1.0],
                [5.0, 0.0, 0.0],
            ],
            None,
        )
        .unwrap();
        for p in [
            [1.0, 1.0, 0.0],
            [3.0, 0.5, 2.0],
            [-1.0, 2.0, 0.3],
            [5.5, 0.1, 0.0],
        ] {
            let (r, used) = run(&c, p, None);
            let f = r.into_foot();
            let mut best = f64::INFINITY;
            for i in 0..=20000 {
                let t = f64::from(i) / 20000.0;
                let x = c.point(t, Approach::Above).unwrap();
                best = best.min(scx_num::fmath::hypot(
                    scx_num::fmath::hypot(x[0] - p[0], x[1] - p[1]),
                    x[2] - p[2],
                ));
            }
            assert!(f.distance <= best + 1e-12, "{p:?}: {} {best}", f.distance);
            assert!(f.distance >= best - 1e-6, "{p:?}: {} {best}", f.distance);
            println!("cubic {p:?}: work {used}");
            assert!(used < 1000, "{p:?}: work {used}");
        }
    }

    /// The same answer as the certified foot's distance gives, near and far, a hair to either side of it,
    /// over all of a curve and a part of it, for less work in all.
    #[test]
    fn comes_within_is_what_the_foot_says() {
        let n = 60_u32;
        let wave = |weights: Option<Vec<f64>>| {
            let mut knots = vec![0.0; 4];
            knots.extend((1..n - 3).map(f64::from));
            knots.extend([f64::from(n - 3); 4]);
            let points = (0..n)
                .map(|i| {
                    let x = 0.1 * f64::from(i);
                    [
                        x,
                        scx_num::fmath::sin(x),
                        0.3 * scx_num::fmath::cos(2.0 * x),
                    ]
                })
                .collect();
            NurbsCurve::<3>::new(KnotVector::new(3, knots).unwrap(), points, weights).unwrap()
        };
        let uneven = (0..n).map(|i| 1.0 + 0.3 * f64::from(i % 3)).collect();
        let curves = [
            (wave(None), [7.3, 31.0]),
            (wave(Some(uneven)), [0.0, 57.0]),
            (circle(2.0, [1.0, 0.0, 0.0]), [0.2, 0.7]),
        ];
        let (mut polished, mut told) = (0, 0);
        for (c, part) in curves {
            let (own, c) = (c.domain(), crate::Curve::Nurbs(Arc::new(c)));
            let part = Extent1d::new(part[0], part[1]).unwrap();
            for over in [own, part] {
                for i in 0..40 {
                    let t = over.min() + (over.max() - over.min()) * f64::from(i) / 39.0;
                    for off in [0.0, 1e-7, 1e-5, 1e-2, 1.0] {
                        let p = c.point(t) + scx_num::vector3d::Vec3::new(0.3, 0.5, -0.8) * off;
                        let stop = Stop::new();
                        let mut budget = Budget::unlimited();
                        let foot = c.invert_within(p, Some(&over), &mut budget, &stop).unwrap();
                        let Inversion::Inside(foot) = foot else {
                            panic!("{t} {off:e}")
                        };
                        polished += budget.used();
                        let gone = foot.distance;
                        for d in [1e-5, gone + 1e-10, (gone - 1e-10).max(0.0), 0.5 * gone] {
                            // (within the gap either answer is right)
                            if (d - gone).abs() < 1e-11 {
                                continue;
                            }
                            let mut budget = Budget::unlimited();
                            let got = c.comes_within(p, &over, d, &mut budget, &stop).unwrap();
                            assert_eq!(got, gone <= d, "{t} {off:e}: {gone:e} {d:e}");
                            if d == 1e-5 {
                                told += budget.used();
                            }
                        }
                    }
                }
            }
        }
        println!("feet {polished} units, within {told}");
        assert!(told < polished, "{told} {polished}");
    }

    #[test]
    fn comes_within_ends_with_the_budget_and_the_stop() {
        let c = crate::Curve::Nurbs(Arc::new(circle(2.0, [0.0; 3])));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        for (p, d) in [
            (Point3::new(1.0, 1.5, 0.0), 0.1),
            (Point3::new(1.0, 1.5, 0.0), 0.3),
        ] {
            let ask = |budget: &mut Budget, stop: &Stop| c.comes_within(p, &over, d, budget, stop);
            let mut free = Budget::unlimited();
            let told = ask(&mut free, &Stop::new()).unwrap();
            let whole = free.used();
            assert!(whole > 0);
            assert_eq!(ask(&mut Budget::new(whole), &Stop::new()), Ok(told));
            for grant in 0..whole {
                let got = ask(&mut Budget::new(grant), &Stop::new());
                assert!(matches!(got, Err(CurveError::Exhausted(_))), "{grant}");
            }
            let stop = Stop::new();
            stop.set();
            assert_eq!(ask(&mut free, &stop), Err(CurveError::Stopped));
        }
    }

    #[test]
    fn a_domain_is_searched_when_it_meets_the_curve() {
        let c = circle(2.0, [0.0; 3]);
        let quarter = Extent1d::new(0.0, 0.25).unwrap();
        // The nearest point of the whole circle is at the top, off the first quarter.
        let (r, _) = run(&c, [0.0, 3.0, 0.0], Some(&quarter));
        assert!(r.is_inside());
        assert!((r.foot().distance - (4.0_f64 + 1.0).sqrt()).abs() < 1e-5 || r.foot().at <= 0.25);
        let far = Extent1d::new(2.0, 3.0).unwrap();
        let (r, _) = run(&c, [0.0, 3.0, 0.0], Some(&far));
        assert!(!r.is_inside());
        assert!((r.foot().distance - 1.0).abs() < 1e-11);
    }

    #[test]
    fn the_budget_and_the_stop_end_the_search() {
        let c = circle(2.0, [0.0; 3]);
        let p = Point3::new(0.5, 0.3, 0.2);
        let mut full = Budget::unlimited();
        let want = invert(&c, p, None, &mut full, &Stop::new()).unwrap();
        let mut b = Budget::new(full.used());
        assert_eq!(invert(&c, p, None, &mut b, &Stop::new()), Ok(want));
        let mut b = Budget::new(full.used() - 1);
        assert!(matches!(
            invert(&c, p, None, &mut b, &Stop::new()),
            Err(CurveError::Exhausted(_))
        ));
        let stop = Stop::new();
        stop.set();
        assert_eq!(
            invert(&c, p, None, &mut Budget::unlimited(), &stop),
            Err(CurveError::Stopped)
        );
    }
}
