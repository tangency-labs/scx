// Written for solidcorex. Apache-2.0.
//! The walk of a closed form along its curves (research 80 `BL15s`, shared since PF2205): a
//! closed form gives each of its curves as a point of one angle `t` on one `Way` ([`Walk::at`]),
//! with the point's uv on both surfaces; the curves are cut at their tangent nodes into pieces,
//! each walked span by span until the span's bounds ([`Walk::span`]) meet the bar, then clipped
//! to both extents ([`clip`]) and made a certified branch ([`branches`]): a cubic through the
//! vertices, its tangent there the normals' cross product (C1 wherever the normals give one;
//! along its chord at a node or on a contact curve, [`Walk::normals`]), each span within
//! [`bulge`] of its chord (PF2292: a polyline's every vertex is a corner, and near a knee of
//! the curve tighter than the bar's spans they turned past Full's one degree; PF2246: a
//! polyline's sag put its crossings with a third surface past coincidence of the true
//! curve's), and pcurves through the vertices' uv, the chords' on each surface. Each form's
//! module docs give its form and its bounds (`tube`: a ring torus and a cylinder;
//! `ring_pair`: two ring tori of one size).

use core::ops::Range;
use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::math::EFF_ZERO;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

use super::Traced;
use super::net::up;
use super::traced::{
    Branch, Certificate, CurveBound, End, Ends, Node, NodeKind, OnSurface, Rim, Touch,
};
use crate::SsiError;

use core::f64::consts::TAU;

/// A span is halved at most this often below its first try before the pair is left to the
/// general method.
pub(super) const MAX_HALVINGS: u32 = 60;

/// The most vertices one piece of a closed form's walk takes (row PF2363): a hard bound on
/// the walk's memory, about a hundred megabytes a piece. A walk past it is refused,
/// [`SsiError::Stalled`] where it got to, and not answered another way: a pair the form takes
/// is walked well within it, and one that is not the form's is decided before the walk
/// (`tube::Pair::of`).
pub(super) const MAX_WALK_VERTICES: usize = 1 << 20;

/// Why a stretch was not walked ([`Walk::stretch`]).
pub(super) enum Unwalked {
    /// Halving does not reach the bar: the pair is the general method's.
    Unreached,
    /// The piece passed [`MAX_WALK_VERTICES`]: refused.
    Overrun(SsiError),
}

/// Bisection steps for a crossing of an extent's side or seam.
pub(super) const CUT_STEPS: u32 = 60;

/// Which curve of a closed form a point is on, by two signs: `sigma` and `s`, `s` zero at a
/// node where the form reads it so (each form's docs).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Way {
    pub(super) sigma: f64,
    pub(super) s: f64,
}

impl Way {
    pub(super) fn side(sigma: f64) -> Self {
        Self { sigma, s: 1.0 }
    }
}

/// A point of a closed form: its angle `t` on its way, the form's own coordinate `w`, the 3D
/// point, and its STEP angles on both surfaces in the walk's order (unwrapped later).
#[derive(Clone, Copy, Debug)]
pub(super) struct Pt {
    pub(super) t: f64,
    pub(super) way: Way,
    pub(super) w: f64,
    pub(super) p: Point3,
    /// The STEP coordinates on the walk's first surface and on its second.
    pub(super) st: [f64; 2],
    pub(super) sk: [f64; 2],
    /// The point's exact distances to both surfaces (rounding included).
    pub(super) res: f64,
    /// The form's own offset (`tube`: `rho - R`), and a bound on how far the point stands
    /// from the closed form's exact point at its `t` (each form's docs).
    pub(super) off: f64,
    pub(super) fe: f64,
}

/// One stretch of a walk: the walk's angle `beta + side delta` with `delta` from `d0` to
/// `d1`, on the curve `way`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Seg {
    pub(super) side: f64,
    pub(super) way: Way,
    pub(super) d0: f64,
    pub(super) d1: f64,
}

/// A walk's piece: its vertices, and whether it is a closed loop (else node to node).
pub(super) struct Piece {
    pub(super) verts: Vec<Pt>,
    pub(super) closed: bool,
    /// The node index at each end, for an open piece.
    pub(super) nodes: [Option<usize>; 2],
}

/// Bounds of one span: the pcurves' distances from the chord on each surface and the
/// chord's distance to the intersection.
pub(super) struct Bounds {
    pub(super) on: [f64; 2],
    pub(super) to: f64,
    /// The chord's distance to a crossing of the two surfaces: `to`, but of a pair the numbers do
    /// not tell from the form's ([`Walk::told`]) only where the surfaces are proved to cross
    /// beside the span, else infinite.
    pub(super) cross: f64,
}

/// A closed form walked along its curves: its points, its curves' way between two points, the
/// points' uv on both surfaces (the walk's first surface first), their periods and a span's
/// bounds.
pub(super) trait Walk {
    /// The point at the angle `t` on `way`.
    fn at(&self, t: f64, way: Way) -> Pt;
    /// The curve between two points of one piece.
    fn way(&self, a: &Pt, b: &Pt) -> Way;
    /// `a`'s uv on the walk's first surface and on its second.
    fn uvs(&self, a: &Pt) -> [Point2; 2];
    /// The periods of the two surfaces' uv.
    fn periods(&self) -> [[f64; 2]; 2];
    /// The bounds of the span from `a` to `b`.
    fn span(&self, a: &Pt, b: &Pt) -> Bounds;
    /// The two surfaces' normals at `a` (any length, sign free), the walk's first surface
    /// first: their cross product is the curve's tangent off a node.
    fn normals(&self, a: &Pt) -> [Vec3; 2];
    /// The bar every span meets.
    fn bar(&self) -> f64;
    /// The angle a stretch's `delta`s are measured from.
    fn base(&self) -> f64;
    /// Whether the walk's first surface is the pair's second.
    fn swapped(&self) -> bool;
    /// Whether a run's curve is one along which the surfaces touch (its bound is to the
    /// surfaces, not to a crossing).
    fn contact(&self, vs: &[RunPt]) -> bool;

    /// Whether the pair's numbers tell that it is the form's. Where they do not, a run is a
    /// crossing only over the spans that prove one ([`Bounds::cross`]), and is split from the
    /// rest, beside its nodes ([`branches`]).
    fn told(&self) -> bool {
        true
    }

    /// `a`'s angle on the curve from `a` to `b` (the one [`Walk::at`] takes on
    /// [`Walk::way`]): its `t`, unless a node shared by curves on different angles (a tube's
    /// secant pair, PF2620) stands elsewhere on this one. Bisections between two points read
    /// both ends here, else one between a node and its neighbour mixes two angles.
    fn place(&self, a: &Pt, _b: &Pt) -> f64 {
        a.t
    }

    /// How far the surfaces stand from the pair the curves are of, where they are read as one a
    /// gap away: each normal is told only to it ([`tangent`]).
    fn read_across(&self) -> f64 {
        0.0
    }

    /// `v`'s uv on each surface moved into its extent, or `None` outside it.
    fn ins(&self, v: &Pt, ext: [&Extent2d; 2]) -> [Option<Point2>; 2] {
        zip3(self.uvs(v), ext, self.periods(), |uv, e, [pu, pv]| {
            inside(uv, e, pu, pv)
        })
    }

    /// Whether a span's bounds meet the bar. A pair the numbers do not tell from the form's
    /// ([`Walk::told`]) keeps a quarter of it for what parts a crossing of the surfaces from the
    /// form's curve: a span that filled the bar would prove none however little that is, and end
    /// the crossing's branch wherever the walk's steps put one.
    fn ok(&self, b: &Bounds) -> bool {
        let share = if self.told() { 1.0 } else { 0.75 };
        b.on[0] <= self.bar() && b.on[1] <= self.bar() && b.to <= share * self.bar()
    }

    /// The vertices of a stretch from its start (excluded) to its end, each span meeting
    /// the bar, none left over at the end: where a step would leave less than itself, the rest is
    /// halved, and one that fails is halved from what it tried. (A leftover span is as short as
    /// chance has it, and its direction is its points' rounding over its length: 2e-6 mm beside
    /// a pipe's node, PF6806.) [`Unwalked::Unreached`] where halving does not reach it, and
    /// [`Unwalked::Overrun`] where the piece's vertices in `out` reach [`MAX_WALK_VERTICES`].
    fn stretch(&self, s: &Seg, from: &Pt, out: &mut Vec<Pt>) -> Result<(), Unwalked> {
        let total = s.d1 - s.d0;
        let mut step = total / 8.0;
        let min = total.abs() * fmath::exp2(-f64::from(MAX_HALVINGS)) + f64::EPSILON;
        let mut x = s.d0;
        let mut last = *from;
        while (s.d1 - x) * total.signum() > 0.0 {
            let rest = s.d1 - x;
            let nx = if step.abs() >= rest.abs() {
                s.d1
            } else if 2.0 * step.abs() > rest.abs() {
                x + 0.5 * rest
            } else {
                x + step
            };
            let q = self.at(self.base() + s.side * nx, s.way);
            let d = q.p - last.p;
            let b = self.span(&last, &q);
            let b = b.lifted(bulge(
                [tangent(self, &last, d), tangent(self, &q, d)],
                &last,
                &q,
            ));
            if self.ok(&b) {
                if out.len() >= MAX_WALK_VERTICES {
                    return Err(Unwalked::Overrun(SsiError::Stalled {
                        at: last.p,
                        step: Length::from_mm(d.length()),
                    }));
                }
                out.push(q);
                last = q;
                x = nx;
                step *= 1.5;
            } else {
                step = 0.5 * (nx - x);
                if step.abs() < min {
                    return Err(Unwalked::Unreached);
                }
            }
        }
        Ok(())
    }
}

impl Bounds {
    /// The bounds of a span's cubic standing `lift` off its chord ([`bulge`]): each grows by
    /// it.
    pub(super) fn lifted(self, lift: f64) -> Self {
        Self {
            on: self.on.map(|x| up(x + lift)),
            to: up(self.to + lift),
            cross: up(self.cross + lift),
        }
    }
}

/// The curve's unit tangent at `a`, signed along `along`: the normals' cross product
/// ([`Walk::normals`]), or `along` itself where that has no direction beyond the normals'
/// rounding (a node, where the normals are parallel) and the gap the pair is read across
/// ([`Walk::read_across`]: at a node read so the normals are parallel but for the tilt, and
/// their cross product is the tilt's direction, not a curve's: PF7390). Any direction makes a valid span ([`bulge`] bounds what it costs);
/// this one makes it close to the curve.
pub(super) fn tangent(cx: &(impl Walk + ?Sized), a: &Pt, along: Vec3) -> Vec3 {
    let [na, nb] = cx.normals(a);
    let t = na.cross(nb);
    let (lt, la) = (t.length(), along.length());
    // the normals' rounding, each within a few units of the point's size: a cross product
    // no longer than its share of that has no direction
    let size = a.p.x.abs().max(a.p.y.abs()).max(a.p.z.abs()).max(1.0);
    let noise = (32.0 * f64::EPSILON * size + cx.read_across()) * (na.length() + nb.length());
    if lt > noise && lt.is_finite() {
        let t = t / lt;
        if t.dot(along) < 0.0 { -t } else { t }
    } else if la > 0.0 {
        along / la
    } else {
        along
    }
}

/// How far a span's cubic stands from its chord (PF2292): the span from `a` to `b`, `h`
/// long, is the Bezier cubic `a, a + t0 h / 3, b - t1 h / 3, b` on its chord-length
/// parameter, and the chord is the cubic `a, a + d / 3, b - d / 3, b` (`d = b - a`), so their
/// difference is the cubic `0, (t0 h - d) / 3, (d - t1 h) / 3, 0`: at most `3 s (1 - s) <= 3/4`
/// (its two inner Bernstein weights) times the larger of those, plus the rounding of the
/// control points.
pub(super) fn bulge(t: [Vec3; 2], a: &Pt, b: &Pt) -> f64 {
    let d = b.p - a.p;
    let h = d.length();
    let [t0, t1] = t;
    let inner = (t0 * h - d).length().max((t1 * h - d).length());
    let reach = [a.p.x, a.p.y, a.p.z, b.p.x, b.p.y, b.p.z]
        .iter()
        .fold(h, |m, x| m.max(x.abs()));
    up(0.25 * inner + 16.0 * f64::EPSILON * reach)
}

/// `x` moved by whole periods into `(-period / 2, period / 2]`.
pub(super) fn wrap(x: f64, period: f64) -> f64 {
    if period.is_finite() {
        x - (x / period).round() * period
    } else {
        x
    }
}

/// The slack an extent's side from `lo` to `hi` is read within: the rounding of its numbers.
fn slack(lo: f64, hi: f64) -> f64 {
    64.0 * f64::EPSILON * lo.abs().max(hi.abs()).max(1.0)
}

/// Whether `uv` lies in the extent `e`, within [`slack`].
fn within(uv: Point2, e: &Extent2d) -> bool {
    let (sx, sy) = (slack(e.x_min(), e.x_max()), slack(e.y_min(), e.y_max()));
    uv.x >= e.x_min() - sx
        && uv.x <= e.x_max() + sx
        && uv.y >= e.y_min() - sy
        && uv.y <= e.y_max() + sy
}

/// `uv` moved by whole periods into the extent, within a small slack; `None` outside.
pub(super) fn inside(uv: Point2, e: &Extent2d, pu: f64, pv: f64) -> Option<Point2> {
    let fit = |x: f64, lo: f64, hi: f64, per: f64| {
        let sl = slack(lo, hi);
        let x = if per.is_finite() {
            x - ((x - lo) / per).floor() * per
        } else {
            x
        };
        if x >= lo - sl && x <= hi + sl {
            Some(x.clamp(lo, hi))
        } else if per.is_finite() && x - per >= lo - sl && x - per <= hi + sl {
            Some((x - per).clamp(lo, hi))
        } else {
            None
        }
    };
    Some(Point2::new(
        fit(uv.x, e.x_min(), e.x_max(), pu)?,
        fit(uv.y, e.y_min(), e.y_max(), pv)?,
    ))
}

/// A run's vertex: the point and its uv on both surfaces, continuous along
/// the run.
#[derive(Clone, Copy, Debug)]
pub(super) struct RunPt {
    pub(super) pt: Pt,
    pub(super) uv: [Point2; 2],
}

pub(super) type Run = (Vec<RunPt>, [End; 2]);

/// Whether a run ends at the walk's vertex `v` in place of its cut `q` beside it (row PF8586): where
/// a span between them would have its first two poles in one place to a curve's check
/// (`ShapeTest::StartPoles`: [`EFF_ZERO`] scaled by the place, the poles a third of the span apart;
/// the fourth third is for their own rounding). No vertex of the walk goes: it may be where two
/// stretches join, and no span's bound reaches over that. The check's measure grows with the place
/// and is no leave to end short of the extent's side: `None` where `v` may stand farther from the cut
/// than the bar, the two points' placement rounding included, and the pair is the general method's.
fn ends_at(cx: &impl Walk, q: &Pt, v: &Pt) -> Option<bool> {
    let (gap, size) = ((q.p - v.p).length(), 1.0 + v.p.max_dimension());
    // the same point is `branches`' to drop
    if gap == 0.0 || gap > 4.0 * EFF_ZERO * size {
        return Some(false);
    }
    (up(gap + 32.0 * f64::EPSILON * size) <= cx.bar()).then_some(true)
}

/// The runs of `piece` inside both extents, cut where it leaves either (an end on that
/// rim) and where it crosses a periodic seam of an extent one period wide (a seam node).
pub(super) fn clip(
    cx: &impl Walk,
    piece: &Piece,
    ext: [&Extent2d; 2],
    node_ix: &[Option<usize>],
    nodes: &mut Vec<Node>,
) -> Option<Vec<Run>> {
    let periods = cx.periods();
    let vs = &piece.verts;
    let n = vs.len();
    if n < 2 {
        return Some(Vec::new());
    }
    let ins = |v: &Pt| cx.ins(v, ext);
    let both = |v: &Pt| matches!(ins(v), [Some(_), Some(_)]);
    // a closed loop starts at a vertex outside, where there is one
    let start = if piece.closed {
        (0..n)
            .find(|&i| vs.get(i).is_some_and(|v| !both(v)))
            .unwrap_or(0)
    } else {
        0
    };
    let count = if piece.closed { n + 1 } else { n };
    let seq: Vec<Pt> = (0..count)
        .filter_map(|k| vs.get((start + k) % n).copied())
        .collect();
    let whole = piece.closed && seq.iter().all(both);
    let mut runs: Vec<Run> = Vec::new();
    let mut cur: Vec<RunPt> = Vec::new();
    let mut cur_start = End::Rim(Rim::Both);
    let to_rp = |v: &Pt| -> Option<RunPt> {
        let [Some(t), Some(k)] = ins(v) else {
            return None;
        };
        Some(RunPt { pt: *v, uv: [t, k] })
    };
    let end_node = |end: Option<usize>| -> Option<End> {
        end.and_then(|k| node_ix.get(k).copied().flatten())
            .map(End::Node)
    };
    for (i, v) in seq.iter().enumerate() {
        let here = to_rp(v);
        match (cur.is_empty(), here) {
            (true, Some(rp)) => {
                if i == 0 {
                    cur_start = if piece.closed {
                        End::Rim(Rim::Both)
                    } else {
                        end_node(piece.nodes[0]).unwrap_or(End::Rim(Rim::Both))
                    };
                    cur.push(rp);
                } else {
                    // entering: cut at the side crossed
                    let prev = seq.get(i - 1)?;
                    let (q, rim) = cut(cx, prev, v, &ins);
                    cur_start = End::Rim(rim);
                    if !ends_at(cx, &q, v)? {
                        cur.push(to_rp_force(cx, &q, ext, periods));
                    }
                    cur.push(rp);
                }
            }
            (false, Some(mut rp)) => {
                // a seam jump within the run: split there
                let last = *cur.last()?;
                let jump = zip3(rp.uv, last.uv, periods, |x, y, [pu, pv]| {
                    (x.x - y.x).abs() > 0.5 * pu || (x.y - y.y).abs() > 0.5 * pv
                })
                .contains(&true);
                // A run's end on the seam line itself (a node there, PF5329: a rim round's
                // torus and a boss's cylinder tangent at the torus's seam) has its uv on both
                // sides of it: the end is read on the side the run lies, and no seam is
                // crossed. Cut there, the cut stood a rounding from the end, where the closed
                // form's points are off the curve by the square root of the rounding and the
                // normals' cross product there is no tangent of it.
                let on_seam = |v: &RunPt, near: &RunPt| {
                    let uv = align(v.uv, near.uv, periods);
                    (zip2(uv, ext, within) == [true, true]).then(|| clamp(uv, ext))
                };
                let first = cur.len() == 1;
                let end = i + 1 == seq.len() && !piece.closed;
                if jump
                    && first
                    && let Some(uv) = on_seam(&last, &rp)
                {
                    if let Some(f) = cur.first_mut() {
                        f.uv = uv;
                    }
                } else if jump
                    && end
                    && let Some(uv) = on_seam(&rp, &last)
                {
                    rp.uv = uv;
                } else if jump {
                    let node = nodes.len();
                    let q = seam_cut(cx, &last, &rp, ext, periods);
                    nodes.push(Node {
                        point: q.pt.p,
                        uv: if cx.swapped() {
                            [q.uv[1], q.uv[0]]
                        } else {
                            q.uv
                        },
                        kind: NodeKind::Seam,
                        owed: None,
                    });
                    let mut endq = q;
                    endq.uv = align(q.uv, last.uv, periods);
                    cur.push(endq);
                    runs.push((core::mem::take(&mut cur), [cur_start, End::Node(node)]));
                    cur_start = End::Node(node);
                    let mut startq = q;
                    startq.uv = align(q.uv, rp.uv, periods);
                    cur.push(startq);
                }
                cur.push(rp);
            }
            (false, None) => {
                let prev = seq.get(i - 1)?;
                let (q, rim) = cut(cx, prev, v, &ins);
                let mut rq = to_rp_force(cx, &q, ext, periods);
                if let Some(l) = cur.last() {
                    rq.uv = align(rq.uv, l.uv, periods);
                }
                // a run of one vertex keeps its cut: it has no other end
                if !ends_at(cx, &q, prev)? || cur.len() < 2 {
                    cur.push(rq);
                }
                runs.push((core::mem::take(&mut cur), [cur_start, End::Rim(rim)]));
            }
            (true, None) => {}
        }
    }
    if !cur.is_empty() {
        let end = if piece.closed {
            End::Rim(Rim::Both)
        } else {
            end_node(piece.nodes[1]).unwrap_or(End::Rim(Rim::Both))
        };
        runs.push((cur, [cur_start, end]));
    }
    if whole {
        // one loop inside: closed unless a seam split it
        if let [(vs, [End::Rim(_), End::Rim(_)])] = runs.as_slice() {
            let vs = vs.clone();
            return Some(vec![(vs, [CLOSED; 2])]);
        }
        // the seam pieces: the first and last runs join across the loop's start
        if runs.len() >= 2 {
            let first = runs.remove(0);
            if let Some(last) = runs.last_mut() {
                let mut tail = first.0;
                if let (Some(l), Some(f)) = (last.0.last(), tail.first())
                    && (l.pt.p - f.pt.p).length() == 0.0
                {
                    tail.remove(0);
                }
                last.0.extend(tail);
                last.1[1] = first.1[1];
            }
        }
    }
    Some(runs)
}

/// The ends of a run that is a whole loop.
pub(super) const CLOSED: End = End::Node(usize::MAX);

/// `f` over the pairs of two arrays of two.
pub(super) fn zip2<A: Copy, B: Copy, C>(a: [A; 2], b: [B; 2], f: impl Fn(A, B) -> C) -> [C; 2] {
    let ([a0, a1], [b0, b1]) = (a, b);
    [f(a0, b0), f(a1, b1)]
}

/// `f` over the triples of three arrays of two.
pub(super) fn zip3<A: Copy, B: Copy, C: Copy, D>(
    a: [A; 2],
    b: [B; 2],
    c: [C; 2],
    f: impl Fn(A, B, C) -> D,
) -> [D; 2] {
    let ([a0, a1], [b0, b1], [c0, c1]) = (a, b, c);
    [f(a0, b0, c0), f(a1, b1, c1)]
}

/// `uv` clamped into the extents.
pub(super) fn clamp(uv: [Point2; 2], ext: [&Extent2d; 2]) -> [Point2; 2] {
    zip2(uv, ext, |x, e| {
        Point2::new(
            x.x.clamp(e.x_min(), e.x_max()),
            x.y.clamp(e.y_min(), e.y_max()),
        )
    })
}

/// `uv` moved by whole periods next to `near`.
pub(super) fn align(uv: [Point2; 2], near: [Point2; 2], periods: [[f64; 2]; 2]) -> [Point2; 2] {
    zip3(uv, near, periods, |x, n, [pu, pv]| {
        Point2::new(n.x + wrap(x.x - n.x, pu), n.y + wrap(x.y - n.y, pv))
    })
}

pub(super) fn to_rp_force(
    cx: &impl Walk,
    q: &Pt,
    ext: [&Extent2d; 2],
    periods: [[f64; 2]; 2],
) -> RunPt {
    let mids = zip2(ext, ext, |e, _| e.mid());
    RunPt {
        pt: *q,
        uv: clamp(align(cx.uvs(q), mids, periods), ext),
    }
}

/// The closed-form point between `a` (inside both extents) and `b` (outside one) where the
/// curve crosses the side, by bisection on the walk's angle, and the rim crossed.
pub(super) fn cut(
    cx: &impl Walk,
    a: &Pt,
    b: &Pt,
    ins: &dyn Fn(&Pt) -> [Option<Point2>; 2],
) -> (Pt, Rim) {
    let (a_in, b_in) = (ins(a), ins(b));
    let (inside_pt, outside_pt) = if a_in.iter().all(Option::is_some) {
        (*a, *b)
    } else {
        (*b, *a)
    };
    let out_flags = ins(&outside_pt);
    let _ = b_in;
    let way = cx.way(&inside_pt, &outside_pt);
    let (mut lo, mut hi) = (
        cx.place(&inside_pt, &outside_pt),
        cx.place(&outside_pt, &inside_pt),
    );
    // stay on the stretch: the angles are within one step, never across a turn
    hi = lo + wrap(hi - lo, TAU);
    let mut best = inside_pt;
    for _ in 0..CUT_STEPS {
        let mid = 0.5 * (lo + hi);
        let mut q = cx.at(mid, way);
        if (q.w == 0.0) && inside_pt.w != 0.0 {
            q.w = 0.0;
        }
        if ins(&q).iter().all(Option::is_some) {
            lo = mid;
            best = q;
        } else {
            hi = mid;
        }
    }
    let rim = match (out_flags[0].is_none(), out_flags[1].is_none()) {
        (true, true) => Rim::Both,
        (true, false) => {
            if cx.swapped() {
                Rim::B
            } else {
                Rim::A
            }
        }
        _ => {
            if cx.swapped() {
                Rim::A
            } else {
                Rim::B
            }
        }
    };
    (best, rim)
}

/// The point between run vertices `a` and `b` where the run crosses a seam of an extent
/// one period wide: bisected on the closed form while its uv, continued from `a`, stays in
/// the extents, then put on the seam (its uv the extents' clamp, the seam's own value).
pub(super) fn seam_cut(
    cx: &impl Walk,
    a: &RunPt,
    b: &RunPt,
    ext: [&Extent2d; 2],
    periods: [[f64; 2]; 2],
) -> RunPt {
    let way = cx.way(&a.pt, &b.pt);
    let held = |q: &Pt| {
        let uv = align(cx.uvs(q), a.uv, periods);
        clamp(uv, ext) == uv
    };
    let (ta, tb) = (cx.place(&a.pt, &b.pt), cx.place(&b.pt, &a.pt));
    let (mut lo, mut hi) = (ta, ta + wrap(tb - ta, TAU));
    for _ in 0..CUT_STEPS {
        let mid = 0.5 * (lo + hi);
        if held(&cx.at(mid, way)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let q = cx.at(hi, way);
    let uv = align(cx.uvs(&q), a.uv, periods);
    RunPt {
        pt: q,
        uv: clamp(uv, ext),
    }
}

/// A closed form the steps could not certify within the bar: the pair goes to the general
/// method.
#[derive(Debug)]
pub(super) struct Unmet;

/// The span from `a` to `b`, its cubic leaving them along `t`: its bounds.
fn bounds(cx: &impl Walk, a: &RunPt, b: &RunPt, t: [Vec3; 2]) -> Bounds {
    cx.span(&a.pt, &b.pt).lifted(bulge(t, &a.pt, &b.pt))
}

/// The tangents at the ends of the span from `a` to `b`, signed along its chord.
fn tangents(cx: &impl Walk, a: &RunPt, b: &RunPt) -> [Vec3; 2] {
    let d = b.pt.p - a.pt.p;
    [tangent(cx, &a.pt, d), tangent(cx, &b.pt, d)]
}

/// The branches of a run, oriented along `n_a x n_b`, each on a chord-length parameter with its
/// certificate (module docs): one, but of a pair the numbers do not tell from the form's
/// ([`Walk::told`]), where the longest stretch of spans that prove a crossing is a branch of its
/// own ([`CurveBound::ToIntersection`]), split at a [`NodeKind::Seam`] node of `nodes` from what
/// lies beside the run's nodes, where only the distance to both surfaces is proved: those are
/// [`CurveBound::ToSurfaces`], and the selected crossing's curve goes on through them
/// ([`Certificate::walls`]). A run with no span that proves a crossing, or a closed one with only
/// some, is one such branch whole.
fn branches(
    cx: &impl Walk,
    mut vs: Vec<RunPt>,
    mut ends: [End; 2],
    surfaces: [&Surface; 2],
    swap: bool,
    nodes: &mut Vec<Node>,
) -> Result<Vec<Branch>, Unmet> {
    vs.dedup_by(|b, a| (b.pt.p - a.pt.p).length() == 0.0);
    let closed = ends[0] == CLOSED;
    // A curve the surfaces touch along is within its bound of both, not of a crossing.
    let contact = cx.contact(&vs);
    if let (true, Some(f)) = (closed, vs.first().copied()) {
        vs.push(f);
    }
    if vs.len() < 2 {
        return Ok(Vec::new());
    }
    let told = contact || cx.told();
    let crosses = |w: &[RunPt]| match w {
        [a, b] => bounds(cx, a, b, tangents(cx, a, b)).cross <= cx.bar(),
        _ => false,
    };
    // orientation at the middle chord, or at the nearest one that proves a crossing: beside a
    // node the normals' cross product may be the tilt's
    let mid = (vs.len() - 1) / 2;
    let m = if told {
        mid
    } else {
        vs.windows(2)
            .enumerate()
            .filter(|(_, w)| crosses(w))
            .map(|(i, _)| i)
            .min_by_key(|i| i.abs_diff(mid))
            .unwrap_or(mid)
    };
    let (va, vb) = (vs.get(m).ok_or(Unmet)?, vs.get(m + 1).ok_or(Unmet)?);
    let uv_of = |v: &RunPt| if swap { [v.uv[1], v.uv[0]] } else { v.uv };
    let [ua, ub] = uv_of(va);
    let na = surfaces[0]
        .normal(ua, [Approach::Above; 2])
        .ok_or(Unmet)?
        .as_vec();
    let nb = surfaces[1]
        .normal(ub, [Approach::Above; 2])
        .ok_or(Unmet)?
        .as_vec();
    if (vb.pt.p - va.pt.p).dot(na.cross(nb)) < 0.0 {
        vs.reverse();
        ends.reverse();
    }
    // each span's end tangents, signed along its chord, as the walk bounded them
    // ([`Walk::stretch`]): where the normals give a direction both spans at a vertex share
    // it (C1 there); where they do not (a node, a contact curve) each span runs along its
    // own chord
    let tans: Vec<[Vec3; 2]> = vs
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some(tangents(cx, a, b)),
            _ => None,
        })
        .collect();
    let spans: Vec<Bounds> = vs
        .windows(2)
        .zip(&tans)
        .filter_map(|(w, t)| match w {
            [a, b] => Some(bounds(cx, a, b, *t)),
            _ => None,
        })
        .collect();
    let part = |r: Range<usize>, claim: Claim, ends: [End; 2]| {
        let (Some(vs), Some(tans), Some(spans)) = (
            vs.get(r.start..=r.end),
            tans.get(r.clone()),
            spans.get(r.clone()),
        ) else {
            return Err(Unmet);
        };
        branch(vs, tans, spans, claim, ends, swap)
    };
    let all = 0..spans.len();
    if told {
        let claim = if contact {
            Claim::Contact
        } else {
            Claim::Crossing
        };
        return Ok(part(all, claim, ends)?.into_iter().collect());
    }
    let proved = longest(spans.iter().map(|b| b.cross <= cx.bar()));
    if proved.is_empty() || (closed && proved != all) {
        return Ok(part(all, Claim::Through, ends)?.into_iter().collect());
    }
    let mut at = |i: usize| -> Result<End, Unmet> {
        let v = vs.get(i).ok_or(Unmet)?;
        nodes.push(Node {
            point: v.pt.p,
            uv: uv_of(v),
            kind: NodeKind::Seam,
            owed: None,
        });
        Ok(End::Node(nodes.len() - 1))
    };
    let from = if proved.start == 0 {
        ends[0]
    } else {
        at(proved.start)?
    };
    let to = if proved.end == all.end {
        ends[1]
    } else {
        at(proved.end)?
    };
    let mut out = Vec::new();
    if proved.start > 0 {
        out.extend(part(0..proved.start, Claim::Through, [ends[0], from])?);
    }
    out.extend(part(proved.clone(), Claim::Crossing, [from, to])?);
    if proved.end < all.end {
        out.extend(part(proved.end..all.end, Claim::Through, [to, ends[1]])?);
    }
    Ok(out)
}

/// What a branch of a walk claims.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Claim {
    /// The surfaces cross along it.
    Crossing,
    /// They touch along it.
    Contact,
    /// The selected crossing's curve goes on along it: its distance to both surfaces is proved,
    /// a crossing there is not. Mostly a piece beside a node, but a whole run where no span proves
    /// one.
    Through,
}

/// The longest run of `true`, the first of equals; empty where there is none.
fn longest(flags: impl Iterator<Item = bool>) -> Range<usize> {
    let (mut best, mut start) = (0..0, 0);
    for (i, f) in flags.enumerate() {
        if !f {
            start = i + 1;
        } else if i + 1 - start > best.len() {
            best = start..i + 1;
        }
    }
    best
}

/// One branch over the vertices `vs`, its spans' end tangents and bounds given.
fn branch(
    vs: &[RunPt],
    tans: &[[Vec3; 2]],
    bounds: &[Bounds],
    claim: Claim,
    ends: [End; 2],
    swap: bool,
) -> Result<Option<Branch>, Unmet> {
    let closed = ends[0] == CLOSED;
    let mut on = [0.0_f64; 2];
    let mut to = 0.0_f64;
    for bd in bounds {
        on = [on[0].max(bd.on[0]), on[1].max(bd.on[1])];
        to = to.max(if claim == Claim::Crossing {
            bd.cross
        } else {
            bd.to
        });
    }
    let walls = (claim == Claim::Through).then(|| {
        vs.windows(2)
            .zip(bounds)
            .filter_map(|(w, bd)| match w {
                [a, b] => Some(([a.pt.p, b.pt.p], bd.to)),
                _ => None,
            })
            .collect()
    });
    // the curve: a cubic, each span the Bezier cubic of [`bulge`]; the pcurves: the chords'
    // (within [`Walk::span`]'s `on` of the chord, so within the lifted bound of the cubic)
    let mut knots = vec![0.0, 0.0];
    let mut cknots = vec![0.0; 4];
    // poles: the start, each span's two inner Bezier points, the end. Where the spans at a
    // vertex share its tangent the knot is double and the vertex is its two neighbours'
    // knot-weighted mean (C1); where they do not it is triple and the vertex a pole (C0)
    let mut p3: Vec<[f64; 3]> = Vec::with_capacity(2 * vs.len());
    let mut t = 0.0;
    let mut spans = vs.windows(2).zip(tans).peekable();
    while let Some((w, [t0, t1])) = spans.next() {
        let [a, b] = w else {
            continue;
        };
        let l = (b.pt.p - a.pt.p).length();
        if t + l <= t || l.is_nan() {
            return Ok(None);
        }
        t += l;
        knots.push(t);
        if p3.is_empty() {
            p3.push(a.pt.p.to_array());
        }
        p3.push((a.pt.p + *t0 * (l / 3.0)).to_array());
        p3.push((b.pt.p - *t1 * (l / 3.0)).to_array());
        match spans.peek() {
            Some((_, [n0, _])) if n0 == t1 => cknots.extend([t, t]),
            _ => {
                cknots.extend([t, t, t]);
                p3.push(b.pt.p.to_array());
            }
        }
    }
    knots.push(t);
    cknots.push(t);
    let kv = KnotVector::new(1, knots).map_err(|_| Unmet)?;
    let ckv = KnotVector::new(3, cknots).map_err(|_| Unmet)?;
    let pt: Vec<[f64; 2]> = vs.iter().map(|v| v.uv[0].to_array()).collect();
    let pk: Vec<[f64; 2]> = vs.iter().map(|v| v.uv[1].to_array()).collect();
    let curve = NurbsCurve::new(ckv, p3, None).map_err(|_| Unmet)?;
    let ct = NurbsCurve::new(kv.clone(), pt, None).map_err(|_| Unmet)?;
    let ck = NurbsCurve::new(kv, pk, None).map_err(|_| Unmet)?;
    let (pa, pb, oa, ob) = if swap {
        (ck, ct, on[1], on[0])
    } else {
        (ct, ck, on[0], on[1])
    };
    let ends = if closed {
        Ends::Closed
    } else {
        Ends::Open {
            start: ends[0],
            end: ends[1],
        }
    };
    Ok(Some(Branch {
        curve: Arc::new(curve),
        pcurves: [Curve2::Nurbs(Arc::new(pa)), Curve2::Nurbs(Arc::new(pb))],
        ends,
        certificate: Certificate {
            curve: if claim == Claim::Crossing {
                CurveBound::ToIntersection(Length::from_mm(to))
            } else {
                CurveBound::ToSurfaces(Length::from_mm(to))
            },
            on_surface: [
                OnSurface::Within(Length::from_mm(oa)),
                OnSurface::Within(Length::from_mm(ob)),
            ],
            away: None,
            definitions: None,
            walls,
            read: None,
            displaced: false,
            at_cut: false,
            stretch: None,
        },
    }))
}

/// The branches, nodes and touches of a closed form within the extents `ext` (the walk's order):
/// each piece of `cuts` walked from its start ([`Walk::stretch`]), its ends put on its nodes
/// exactly, then clipped ([`clip`]) and made branches ([`branches`]); the nodes and `touches`
/// inside both extents kept. `Ok(None)` where a span cannot meet the bar (the pair is the
/// general method's); [`SsiError::Stalled`] where a piece passes [`MAX_WALK_VERTICES`].
pub(super) fn traced(
    cx: &impl Walk,
    cuts: Vec<(Vec<Seg>, Option<[usize; 2]>)>,
    node_pts: &[Pt],
    touches: &[Pt],
    ext: [&Extent2d; 2],
    surfaces: [&Surface; 2],
) -> Result<Option<Traced>, SsiError> {
    let mut walk_pieces = Vec::new();
    for (segs, ends) in cuts {
        let Some(first) = segs.first() else {
            return Ok(None);
        };
        let mut verts = vec![cx.at(cx.base() + first.side * first.d0, first.way)];
        for s in &segs {
            let Some(&from) = verts.last() else {
                return Ok(None);
            };
            match cx.stretch(s, &from, &mut verts) {
                Ok(()) => {}
                Err(Unwalked::Unreached) => return Ok(None),
                Err(Unwalked::Overrun(e)) => return Err(e),
            }
        }
        if let Some(e) = ends {
            // the ends are the nodes, exactly
            if let (Some(v), Some(n)) = (verts.first_mut(), node_pts.get(e[0])) {
                *v = *n;
            }
            if let (Some(v), Some(n)) = (verts.last_mut(), node_pts.get(e[1])) {
                *v = *n;
            }
        } else {
            // a loop's last vertex is its first
            verts.pop();
        }
        walk_pieces.push(Piece {
            verts,
            closed: ends.is_none(),
            nodes: ends.map_or([None, None], |e| e.map(Some)),
        });
    }
    Ok(clipped(cx, walk_pieces, node_pts, touches, ext, surfaces))
}

/// [`traced`]'s pieces, walked, clipped to the extents and made branches.
fn clipped(
    cx: &impl Walk,
    walk_pieces: Vec<Piece>,
    node_pts: &[Pt],
    touches: &[Pt],
    ext: [&Extent2d; 2],
    surfaces: [&Surface; 2],
) -> Option<Traced> {
    let mut out = Traced::default();
    let swap = cx.swapped();
    let order = |[t, k]: [Point2; 2]| if swap { [k, t] } else { [t, k] };
    // nodes inside both extents
    let mut node_ix: Vec<Option<usize>> = Vec::new();
    for n in node_pts {
        match cx.ins(n, ext) {
            [Some(t), Some(k)] => {
                node_ix.push(Some(out.nodes.len()));
                out.nodes.push(Node {
                    point: n.p,
                    uv: order([t, k]),
                    kind: NodeKind::Crossing,
                    owed: None,
                });
            }
            _ => node_ix.push(None),
        }
    }
    for q in touches {
        if let [Some(t), Some(k)] = cx.ins(q, ext) {
            out.touches.push(Touch {
                point: q.p,
                uv: order([t, k]),
            });
        }
    }
    for piece in walk_pieces {
        let runs = clip(cx, &piece, ext, &node_ix, &mut out.nodes)?;
        for (vs, ends) in runs {
            let found = branches(cx, vs, ends, surfaces, swap, &mut out.nodes).ok()?;
            out.branches.extend(found);
        }
    }
    Some(out)
}
