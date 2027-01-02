// Written for solidcorex. Apache-2.0.
//! The coarse net (row PF2287): a certified net's spans merged where the merge stays within
//! the bound budget, as a construction step after the certificate.
//!
//! The certified net is the bisection's: on an ill-conditioned station system its spans halve
//! until each span's enclosure is narrow enough, often thousands of spans, where the surface
//! itself would hold the tolerance with tens. Every reader of the face (pcurves, the check, the
//! mass) evaluates the net, so its cost scales with the span count.
//!
//! **Merging two spans** is removing all three copies of the knot between them: the Hermite
//! span over `[a, b]` from the outer ends' rows and derivatives, read from the stored rows (the
//! first and last rows kept, the inner rows the end tangents scaled to the new length). The net
//! stays a cubic Hermite net, `C1` at the ends it keeps exactly as before. NURBS knot removal
//! ([`NurbsSurface::remove_knots`], the pin's `remove_all_knots`) does the same job on any
//! surface, but each of its steps edits the whole surface and every pass tries every knot, so
//! on a net of thousands of spans it is quadratic in steps with linear work in each; here a
//! merge touches one span pair.
//!
//! **The bound.** A merged span `C` over `[a, b]` split at the old end `m` (de Casteljau, in
//! intervals) has, over `[a, m]`, the same Bernstein basis as the old span `A`, so
//! `C - A = ((C_P - A_P) - C (C_w - A_w)) / A_w` homogeneously (as `removal.rs`): within
//! `(dP + R dw) / wmin`, `dP` and `dw` the largest control point and weight differences, `R` the
//! farthest of `C`'s points from a centre the points are shifted by, `wmin` `A`'s least weight.
//! Each coarse span carries how far it moved from the certified spans under it, the larger of
//! its parts' moves plus their merge bound (the triangle inequality), every rounding counted.
//!
//! **The order** is the pin's for knot removal: the merge that moves least first, kept while its
//! span's move stays within the budget, until none fits. The net keeps every run end, spine
//! break and knot ([`super::cuts`], [`super::breaks::at_spine_knot`]), rail joint, and every end of a
//! span not certified (a closing piece's).

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_num::interval::Ivl;
use scx_nurbs_surface::NurbsSurface;

use super::{Hom, Laid, NetError, SpanProof, mag3};

/// A span of the coarse net: its run, its four rows, and how far it moved from the certified
/// spans under it.
#[derive(Clone)]
pub(super) struct Span {
    pub(super) t: [f64; 2],
    pub(super) rows: [Vec<Hom<f64>>; 4],
    pub(super) moved: f64,
}

/// A merge to try, smallest bound first, then by position.
#[derive(PartialEq)]
struct Merge {
    moved: f64,
    /// The left span's slot.
    at: usize,
    /// The two spans' versions when the merge was worked out.
    stamp: [u32; 2],
}

impl Eq for Merge {}

impl Ord for Merge {
    fn cmp(&self, other: &Self) -> Ordering {
        // a max-heap: the smallest move, then the earliest slot, first
        other
            .moved
            .total_cmp(&self.moved)
            .then_with(|| other.at.cmp(&self.at))
    }
}

impl PartialOrd for Merge {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// `p + s (q - p)` entry by entry.
fn toward(p: &Hom<f64>, q: &Hom<f64>, s: f64) -> Hom<f64> {
    let [p0, p1, p2, p3] = *p;
    let [q0, q1, q2, q3] = *q;
    [
        p0 + s * (q0 - p0),
        p1 + s * (q1 - p1),
        p2 + s * (q2 - p2),
        p3 + s * (q3 - p3),
    ]
}

/// The merged rows of two neighbouring spans `a` and `b`: the Hermite span over both from
/// their outer rows and end tangents. `None` where a weight is not positive or a value not
/// finite.
fn merged_rows(a: &Span, b: &Span) -> Option<[Vec<Hom<f64>>; 4]> {
    let ([t0, m], [_, t1]) = (a.t, b.t);
    let (sa, sb) = ((t1 - t0) / (m - t0), (t1 - t0) / (t1 - m));
    let step = |p: &[Hom<f64>], q: &[Hom<f64>], s: f64| -> Vec<Hom<f64>> {
        p.iter().zip(q).map(|(p, q)| toward(p, q, s)).collect()
    };
    let [a0, a1, _, _] = &a.rows;
    let [_, _, b2, b3] = &b.rows;
    let rows = [a0.clone(), step(a0, a1, sa), step(b3, b2, sb), b3.clone()];
    let ok = rows.iter().flatten().all(|&[x, y, z, w]| {
        x.is_finite() && y.is_finite() && z.is_finite() && w.is_finite() && w > 0.0
    });
    ok.then_some(rows)
}

fn lerp(x: Ivl, y: Ivl, s: Ivl) -> Ivl {
    x + s * (y - x)
}

/// One control point's coordinate down a Bezier span's four rows split at `s`: its four
/// values over the part before and over the part after.
fn split1([p0, p1, p2, p3]: [Ivl; 4], s: Ivl) -> [[Ivl; 4]; 2] {
    let (q01, q12, q23) = (lerp(p0, p1, s), lerp(p1, p2, s), lerp(p2, p3, s));
    let (r012, r123) = (lerp(q01, q12, s), lerp(q12, q23, s));
    let mid = lerp(r012, r123, s);
    [[p0, q01, r012, mid], [mid, r123, q23, p3]]
}

/// The rows of the merged span `c` (over `[t0, t1]`) split at `m`, in intervals: its rows over
/// `[t0, m]` and over `[m, t1]`.
fn split(c: &[Vec<Hom<f64>>; 4], t0: f64, m: f64, t1: f64) -> [[Vec<Hom<Ivl>>; 4]; 2] {
    let s = (Ivl::from(m) - Ivl::from(t0)) / (Ivl::from(t1) - Ivl::from(t0));
    let [c0, c1, c2, c3] = c;
    let mut left: [Vec<Hom<Ivl>>; 4] = Default::default();
    let mut right: [Vec<Hom<Ivl>>; 4] = Default::default();
    for (((p0, p1), p2), p3) in c0.iter().zip(c1).zip(c2).zip(c3) {
        let coord = |i: usize| {
            let at = |p: &Hom<f64>| Ivl::from(p.get(i).copied().unwrap_or(f64::NAN));
            split1([at(p0), at(p1), at(p2), at(p3)], s)
        };
        let [[x0, x1], [y0, y1], [z0, z1], [w0, w1]] = [coord(0), coord(1), coord(2), coord(3)];
        for (k, (l, r)) in left.iter_mut().zip(right.iter_mut()).enumerate() {
            let pick = |v: [Ivl; 4]| v.get(k).copied().unwrap_or_else(Ivl::whole);
            l.push([pick(x0), pick(y0), pick(z0), pick(w0)]);
            r.push([pick(x1), pick(y1), pick(z1), pick(w1)]);
        }
    }
    [left, right]
}

/// A bound on how far the surface of rows `y` (intervals) stands from that of `x` over the
/// same span (module docs); infinite where a weight of `y` may not be positive.
fn rows_apart(x: &[Vec<Hom<f64>>; 4], y: &[Vec<Hom<Ivl>>; 4]) -> f64 {
    let Some(&[cx, cy, cz, cw]) = x.first().and_then(|r| r.first()) else {
        return f64::INFINITY;
    };
    let centre = [cx / cw, cy / cw, cz / cw].map(Ivl::from);
    let [ox, oy, oz] = centre;
    let (mut dp, mut dw, mut reach) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut wmin = f64::INFINITY;
    for (xr, yr) in x.iter().zip(y) {
        for (&[xx, xy, xz, xw], &[yx, yy, yz, yw]) in xr.iter().zip(yr) {
            if !(yw.lo > 0.0) || !(xw > 0.0) {
                return f64::INFINITY;
            }
            let xwi = Ivl::from(xw);
            // the homogeneous points moved by the centre
            let xs = [
                Ivl::from(xx) - xwi * ox,
                Ivl::from(xy) - xwi * oy,
                Ivl::from(xz) - xwi * oz,
            ];
            let ys = [yx - yw * ox, yy - yw * oy, yz - yw * oz];
            let [xs0, xs1, xs2] = xs;
            let [ys0, ys1, ys2] = ys;
            dp = dp.max(mag3([xs0 - ys0, xs1 - ys1, xs2 - ys2]).hi);
            dw = dw.max((xwi - yw).mag());
            reach = reach.max(mag3([ys0 / yw, ys1 / yw, ys2 / yw]).hi);
            wmin = wmin.min(xw);
        }
    }
    let b = (Ivl::from(dp) + Ivl::from(reach) * Ivl::from(dw)) / Ivl::from(wmin);
    if b.hi.is_finite() {
        b.hi
    } else {
        f64::INFINITY
    }
}

/// The merge of `a` and `b`: its rows and how far it moved from the certified spans under
/// both. `None` where it cannot be made.
fn merge(a: &Span, b: &Span) -> Option<Span> {
    let rows = merged_rows(a, b)?;
    let ([t0, m], [_, t1]) = (a.t, b.t);
    let [left, right] = split(&rows, t0, m, t1);
    let up = |d: f64, moved: f64| (Ivl::from(d) + Ivl::from(moved)).hi;
    let moved =
        up(rows_apart(&a.rows, &left), a.moved).max(up(rows_apart(&b.rows, &right), b.moved));
    moved.is_finite().then_some(Span {
        t: [t0, t1],
        rows,
        moved,
    })
}

/// A slot of the merge list: its span while live, its version, its live neighbours, and
/// whether its upper end may go.
struct Node {
    span: Option<Span>,
    stamp: u32,
    prev: Option<usize>,
    next: Option<usize>,
    open_above: bool,
}

/// Asked before each merge is worked out: its error ends the merging.
type Pay<'a> = dyn FnMut() -> Result<(), NetError> + 'a;

/// The merge of the live spans in slots `at` and `nx`, queued where it fits `budget`.
fn queue(
    heap: &mut BinaryHeap<Merge>,
    nodes: &[Node],
    at: usize,
    nx: usize,
    budget: f64,
    pay: &mut Pay<'_>,
) -> Result<(), NetError> {
    let (Some(a), Some(b)) = (nodes.get(at), nodes.get(nx)) else {
        return Ok(());
    };
    if !a.open_above {
        return Ok(());
    }
    pay()?;
    if let (Some(sa), Some(sb)) = (&a.span, &b.span)
        && let Some(m) = merge(sa, sb)
        && m.moved <= budget
    {
        heap.push(Merge {
            moved: m.moved,
            at,
            stamp: [a.stamp, b.stamp],
        });
    }
    Ok(())
}

/// The certified spans `laid` merged within `budget` (module docs), every end `keep` holds
/// for kept; the spans in order. `None` where a span is not cubic (four rows). `pay` is asked
/// before each merge.
///
/// # Errors
///
/// What `pay` answers, at once.
pub(super) fn coarsen(
    laid: Vec<Laid>,
    budget: f64,
    keep: impl Fn(f64) -> bool,
    pay: &mut Pay<'_>,
) -> Result<Option<Vec<Span>>, NetError> {
    let n = laid.len();
    let certified = |p: SpanProof| matches!(p, SpanProof::Certified { .. });
    let opens: Vec<bool> = laid
        .iter()
        .zip(laid.iter().skip(1).map(Some).chain([None]))
        .map(|(l, after)| {
            certified(l.proof) && after.is_some_and(|x| certified(x.proof)) && !keep(l.t[1])
        })
        .collect();
    let nodes: Option<Vec<Node>> = laid
        .into_iter()
        .zip(opens)
        .enumerate()
        .map(|(i, (l, open_above))| {
            Some(Node {
                span: Some(Span {
                    t: l.t,
                    rows: l.rows.try_into().ok()?,
                    moved: 0.0,
                }),
                stamp: 0,
                prev: i.checked_sub(1),
                next: (i + 1 < n).then_some(i + 1),
                open_above,
            })
        })
        .collect();
    let Some(mut nodes) = nodes else {
        return Ok(None);
    };
    let mut heap = BinaryHeap::new();
    if !(budget > 0.0) {
        return Ok(Some(nodes.into_iter().filter_map(|x| x.span).collect()));
    }
    for at in 0..n.saturating_sub(1) {
        queue(&mut heap, &nodes, at, at + 1, budget, pay)?;
    }
    while let Some(m) = heap.pop() {
        let at = m.at;
        let Some(nx) = nodes.get(at).and_then(|x| x.next) else {
            continue;
        };
        let (Some(a), Some(b)) = (nodes.get(at), nodes.get(nx)) else {
            continue;
        };
        if [a.stamp, b.stamp] != m.stamp {
            continue;
        }
        let (Some(sa), Some(sb)) = (&a.span, &b.span) else {
            continue;
        };
        pay()?;
        let Some(merged) = merge(sa, sb) else {
            continue;
        };
        let (b_next, b_open) = (b.next, b.open_above);
        if let Some(b) = nodes.get_mut(nx) {
            b.span = None;
        }
        let prev = nodes.get_mut(at).and_then(|a| {
            a.span = Some(merged);
            a.stamp += 1;
            a.next = b_next;
            // the right span's upper end passes to the merged one
            a.open_above = b_open;
            a.prev
        });
        if let Some(after) = b_next {
            if let Some(x) = nodes.get_mut(after) {
                x.prev = Some(at);
            }
            queue(&mut heap, &nodes, at, after, budget, pay)?;
        }
        if let Some(before) = prev {
            queue(&mut heap, &nodes, before, at, budget, pay)?;
        }
    }
    Ok(Some(nodes.into_iter().filter_map(|x| x.span).collect()))
}

/// The coarse net of a certified net: its surface and how far it moved from the certified net
/// at most.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Coarse {
    pub(super) surface: NurbsSurface<3>,
    pub(super) removed: f64,
}
