// Written for solidcorex. Apache-2.0.
//! A seam's largest normal angle, proved over the whole seam (the pin's
//! `query::seam_bound`, WR-613): [`super::seam_angle`].
//!
//! **What is bracketed.** The seam is a curve `C(t)` over a range and two NURBS sides `S_1`,
//! `S_2`. At each `t` the angle is the acute angle (`min(θ, π − θ)`) between the sides' unit
//! normals at their nearest points to `C(t)` near a correspondence `W_s(t)`: the same
//! [`super::search`] as the gaps, a piece's points the certified nearest points of
//! [`crate::nurbs_invert`] (the marks), `W_s` over a piece those feet joined linearly, as the
//! curve-to-NURBS gap's piece bound joins them. The nearest point read at `t` is the local
//! one next to `W_s(t)` (a box the proof shows holds it, not on its edge): where a side has
//! another local nearest point far along the surface, it is not seen. The bracket is
//! `lower <= Θ <= upper` for `Θ` the largest over the range, in `[0, π / 2]`.
//!
//! **The proof**, each fact in outward-rounded interval arithmetic on the surface's partials
//! over a box ([`super::nurbs`]'s hull over the knot pieces the box meets, clipped to the
//! domain, where every foot and correspondence lies):
//!
//! 1. *The feet are near the correspondence.* Over a station or a piece, `G >= |C(t) −
//!    S(W(t))|` (the station's own value; over a piece the curve-to-NURBS gap's linear
//!    bound). A foot `w` at `t` is within `G` of `C(t)`, so `|S(w) − S(W)| <= 2G`; by the
//!    mean value theorem along the segment and Weyl's inequality about the midpoints of the
//!    hull `[J]` of `[S_u S_v]` over a box `B`, `|w − W| <= ρ := 2G / σ`, `σ = σ_min(J_m) −
//!    |rad J|_F`. `B` starts at `W ± 2 · 2G / σ_0` and is regrown to `2ρ` while `ρ` overruns
//!    it, at most [`FOOT_GROWTHS`] boxes ([`feet_reach`]).
//!    *1b.* The box of feet is narrowed to one holding the nearest point (`nearest_box`): a
//!    zero of `J^T (S − C)` inside the domain, a zero of the one partial on an edge, or a
//!    corner, each by a Krawczyk step, at most [`NEAREST_STEPS`] while a side halves.
//! 2. *The normal over the feet.* The box is cut at the knot lines across which the surface
//!    is not C1, at most [`MAX_PARTS`] parts; on a part with centre `c` and half-diagonal `r`
//!    the unit normal is Lipschitz with `D = sqrt(sup|N_u|^2 + sup|N_v|^2) / inf|N|`, so a
//!    foot's normal is within `δ = 2 asin(D r / 2)` of `n(c)` ([`regular_cones`]). The acute
//!    angle is a metric on lines: the angle at the feet is within `δ_P + δ_Q` of the acute
//!    angle between the parts' centre normals.
//! 3. *Near a side collapsed to a point* (a triangular patch's apex, where `σ` and `N`
//!    vanish): the feet lie in a strip along that side, `r |e| / κ` deep (`r = |C − A| + G`,
//!    `κ` the least of `e · S_t` over the strip), and the normal is on the line of `S_st ×
//!    S_t`, within `atan(|E_⊥| / (|m| − |E_∥|))` of the hull's midpoint `m`
//!    ([`apex_cones`], [`APEX_PARTS`] parts along the side). Tried only where facts 1 and 2
//!    do not close.
//! 4. *Along the seam* (a piece only, [`seam_piece_upper`]): `f(t) = n_1(W_1(t)) − σ
//!    n_2(W_2(t))` enclosed as `f(m) + [−h, h] [f']`, plus each side's foot term `D ρ`. The
//!    sides' turns along the seam cancel in `f'`, so long pieces close where the sides turn
//!    together.
//!
//! A piece's upper bound is fact 4's where that is within the aim's reach, else the least of
//! it and the largest over the parts' pairs of their upper angle plus `δ`s; at most `π / 2`.
//! A station's lower bound is the least over its pairs of the lower angle less the `δ`s, its
//! upper bound the largest pair's upper; a pair whose normals' dot product straddles zero
//! gives `[0, π / 2]`. A fact that does not close bounds nothing: a station `[0, π / 2]`, a
//! piece infinite (the search cuts it).
//!
//! The arcsine and arctangent are [`fmath`]'s, correctly rounded, so one outward rounding
//! holds them (the pin widened `f64::asin` by a relative `1e-14`).
//!
//! Every piece and station bracket is a proof: the result is certified, not sampled. One
//! budget unit per point evaluated, as the gaps, and the nearest point search's own units.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::{Jet2, SurfaceJet};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::nurbs::{linear_gap, partials, point_over, short};
use super::{Bracket, Field, Short, ivl3, jets3};
use crate::nurbs_invert;

/// The most boxes a foot bound tries, each regrown to twice the last foot bound where that
/// overran it.
pub(super) const FOOT_GROWTHS: u32 = 4;
/// The most parts a box of feet is cut into at the knot lines it crosses.
pub(super) const MAX_PARTS: usize = 16;
/// The Krawczyk steps [`nearest_box`] takes at most.
pub(super) const NEAREST_STEPS: u32 = 4;
/// The least number of parts a collapsed side's strip is cut into along the side (fact 3):
/// the fan's normal turns along it.
pub(super) const APEX_PARTS: usize = 32;

const HALF_PI: f64 = core::f64::consts::FRAC_PI_2;

type V = Vec3<Ivl>;
/// A parameter box `[u, v]`.
type Box2 = [Ivl; 2];

fn lift(x: f64) -> Ivl {
    Ivl::from(x)
}

fn vec(a: [Ivl; 3]) -> V {
    Vec3::from_array(a)
}

/// Partial `(i, j)` of a jet, as a vector.
fn d<const N: usize>(j: &SurfaceJet<[Ivl; 3], N>, i: usize, k: usize) -> Option<V> {
    j.get(i, k).map(vec)
}

fn finite(v: V) -> bool {
    [v.x, v.y, v.z].iter().all(|c| c.is_finite())
}

/// An upper bound of `|v|`, `None` unless finite.
fn norm_hi(v: V) -> Option<f64> {
    let hi = v.norm().hi;
    (finite(v) && hi.is_finite()).then_some(hi)
}

/// A lower bound of `|v|` (0 where it holds 0), `None` unless finite.
fn norm_lo(v: V) -> Option<f64> {
    let lo = v.norm().lo;
    (finite(v) && lo.is_finite()).then_some(lo.max(0.0))
}

/// `2 asin(c / 2)` rounded up: the angle of a chord `c` between unit vectors (π past 2).
fn chord_angle_hi(c: f64) -> f64 {
    let half = round_up(0.5 * c);
    if half.is_nan() || half >= 1.0 {
        return core::f64::consts::PI;
    }
    round_up(2.0 * fmath::asin(half.max(0.0)))
}

/// `2 asin(c / 2)` rounded down.
fn chord_angle_lo(c: f64) -> f64 {
    let half = round_down(0.5 * c);
    if half.is_nan() || half <= 0.0 {
        return 0.0;
    }
    round_down(2.0 * fmath::asin(half.min(1.0))).max(0.0)
}

/// Parameter `i` of a box (0 for u, else v).
const fn coord(b: Box2, i: usize) -> Ivl {
    if i == 0 { b[0] } else { b[1] }
}

/// `b` with parameter `i` set to `x`.
const fn with(mut b: Box2, i: usize, x: Ivl) -> Box2 {
    if i == 0 {
        b[0] = x;
    } else {
        b[1] = x;
    }
    b
}

const fn axis(i: usize) -> ParamAxis {
    if i == 0 { ParamAxis::U } else { ParamAxis::V }
}

/// `a` widened by `by` each way, rounded outward.
fn grow(a: Ivl, by: f64) -> Ivl {
    if by == 0.0 {
        return a;
    }
    Ivl::new(round_down(a.lo - by), round_up(a.hi + by))
}

/// `[lo, hi]` cut at `lines` (sorted, strictly inside).
fn cut(a: Ivl, lines: &[f64]) -> Vec<Ivl> {
    let mut out = Vec::with_capacity(lines.len() + 1);
    let mut from = a.lo;
    for &x in lines {
        out.push(Ivl::new(from, x));
        from = x;
    }
    out.push(Ivl::new(from, a.hi));
    out
}

/// The knots strictly inside `t` and inside the domain of multiplicity at least `at_least`:
/// with `degree`, the lines across which the surface is not C1 (the pin's
/// `NetSurface::low_lines`); with `degree + 1`, those across which it is not continuous.
fn lines(kv: &KnotVector, t: Ivl, at_least: usize) -> Vec<f64> {
    let (dlo, dhi) = (kv.domain().min(), kv.domain().max());
    let mut out: Vec<f64> = Vec::new();
    for &k in kv.knots() {
        if k > t.lo
            && k < t.hi
            && k > dlo
            && k < dhi
            && out.last() != Some(&k)
            && kv.multiplicity(k) >= at_least
        {
            out.push(k);
        }
    }
    out
}

/// A side collapsed to one point (fact 3): the row of the net at a clamped end of `across`
/// whose points are all the same point exactly.
#[derive(Clone, Copy, Debug)]
struct Apex {
    /// The parameter across the side: 0 for u, 1 for v.
    across: usize,
    /// The side is at the domain's upper end of `across`.
    at_max: bool,
    point: [f64; 3],
    /// The net proves fact 3's normal line has a limit all along the side
    /// ([`apex_regular`]); where not, a seam reaching the side is [`Short::DegenerateApex`].
    regular: bool,
}

/// The sides of `n` collapsed to a point (the pin's `NetSurface::collapsed_sides`).
fn apexes(n: &NurbsSurface<3>) -> Vec<Apex> {
    let net = n.points();
    let mut out = Vec::new();
    for across in [0, 1] {
        let kv = n.knot_vector(axis(across));
        let (lo, hi) = (kv.domain().min(), kv.domain().max());
        let p1 = kv.degree() + 1;
        let count = if across == 0 {
            net.nrows()
        } else {
            net.ncols()
        };
        for at_max in [false, true] {
            let clamped = if at_max {
                kv.knots().iter().rev().take(p1).all(|&k| k == hi)
            } else {
                kv.knots().iter().take(p1).all(|&k| k == lo)
            };
            if !clamped || count == 0 {
                continue;
            }
            let row = if at_max { count - 1 } else { 0 };
            let others = if across == 0 {
                net.ncols()
            } else {
                net.nrows()
            };
            let at = |k: usize| {
                if across == 0 {
                    net.get(row, k)
                } else {
                    net.get(k, row)
                }
            };
            let Some(&first) = at(0) else {
                continue;
            };
            if (1..others).all(|k| at(k) == Some(&first)) {
                let next = if at_max {
                    row.checked_sub(1)
                } else {
                    Some(row + 1)
                };
                let beside = next.filter(|&r| r < count).map(|r| {
                    (0..others)
                        .filter_map(|k| {
                            if across == 0 {
                                net.get(r, k)
                            } else {
                                net.get(k, r)
                            }
                        })
                        .copied()
                        .collect::<Vec<_>>()
                });
                let positive = n
                    .weights()
                    .is_none_or(|w| w.points().iter().all(|&x| x > 0.0));
                out.push(Apex {
                    across,
                    at_max,
                    point: first,
                    regular: positive
                        && beside.is_some_and(|q| q.len() == others && apex_regular(first, &q)),
                });
            }
        }
    }
    out
}

/// Whether the net proves fact 3 holds all along a side collapsed to `a`, from the row of
/// control points `q` beside it (weights positive). At the side, `S_t = f (C − A)` with `f >
/// 0` and `C` the rational curve of `q`, so `C − A` lies in the cone of the `q_k − A`; and
/// `M = S_st × S_t = f² C' × (C − A)`, `C'` in the cone of the consecutive differences `q_{k+1}
/// − q_k` (a rational B-spline's derivative is a nonnegative combination of them). The side
/// is regular where every `(q_{k+1} − q_k) × (q_j − A)` has a positive dot product with
/// their sum, so `M` is not zero there; that also keeps `S_t` from vanishing. Outward
/// rounded.
fn apex_regular(a: [f64; 3], q: &[[f64; 3]]) -> bool {
    let a = vec(a.map(lift));
    let q: Vec<V> = q.iter().map(|x| vec(x.map(lift))).collect();
    let mut terms = Vec::with_capacity(q.len() * q.len());
    for (x, y) in q.iter().zip(q.iter().skip(1)) {
        for z in &q {
            terms.push((*y - *x).cross(*z - a));
        }
    }
    let Some(&first) = terms.first() else {
        return false;
    };
    let sum = terms.iter().skip(1).fold(first, |acc, &t| acc + t);
    let dir = sum.map(|x| lift(x.mid()));
    finite(sum) && terms.iter().all(|t| t.dot(dir).lo > 0.0)
}

/// One side prepared: its surface, domain and collapsed sides.
struct Side<'a> {
    n: &'a NurbsSurface<3>,
    dom: Box2,
    apexes: Vec<Apex>,
}

impl<'a> Side<'a> {
    fn new(n: &'a NurbsSurface<3>) -> Self {
        let dom = n.domain();
        let (lo, hi) = (dom.min(), dom.max());
        Self {
            n,
            dom: [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)],
            apexes: apexes(n),
        }
    }

    fn kv(&self, i: usize) -> &KnotVector {
        self.n.knot_vector(axis(i))
    }

    /// `b` clipped to the domain, `None` where it misses it.
    fn clip(&self, b: Box2) -> Option<Box2> {
        Some([b[0].meet(self.dom[0])?, b[1].meet(self.dom[1])?])
    }

    /// Whether the surface is continuous over `b` (no knot line of full multiplicity inside).
    fn continuous(&self, b: Box2) -> bool {
        (0..2).all(|i| {
            let kv = self.kv(i);
            lines(kv, coord(b, i), kv.degree() + 1).is_empty()
        })
    }

    /// The partials to order `N` over `b`, and whether the surface is C1 across the lines
    /// `b` crosses.
    fn partials<const N: usize>(&self, b: Box2) -> Option<(SurfaceJet<[Ivl; 3], N>, bool)> {
        partials::<N>(self.n, b)
    }
}

/// A lower bound of the least singular value of every `[S_u S_v]` in the enclosure, `None`
/// unless proved positive (fact 1, Weyl's inequality about the midpoints).
fn sigma_lo(su: V, sv: V) -> Option<f64> {
    let rad = |a: Ivl| {
        let m = a.mid();
        round_up(a.hi - m).max(round_up(m - a.lo))
    };
    let mut sq = lift(0.0);
    for c in [su.x, su.y, su.z, sv.x, sv.y, sv.z] {
        let r = lift(rad(c));
        sq = sq + r * r;
    }
    let r = sq.sqrt().hi;
    let s = point_sigma_lo(su.map(|a| lift(a.mid())), sv.map(|a| lift(a.mid())))?;
    let out = round_down(s - r);
    (r.is_finite() && out > 0.0).then_some(out)
}

/// A lower bound of the least singular value of `[S_u S_v]` enclosed in `su`, `sv` (direct;
/// tight for point enclosures), `None` unless proved positive.
fn point_sigma_lo(su: V, sv: V) -> Option<f64> {
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let half = lift(0.5);
    let mean = (a + c) * half;
    let diff = (a - c) * half;
    let lambda = mean - (diff * diff + b * b).sqrt();
    let lo = lambda.lo;
    if !(lo.is_finite() && lo > 0.0) {
        return None;
    }
    let s = round_down(lift(lo).sqrt().lo);
    (s > 0.0).then_some(s)
}

/// `N = S_u × S_v`, `N_u` and `N_v` over an enclosure of the second partials.
fn normal_partials(p: &SurfaceJet<[Ivl; 3], 2>) -> Option<(V, V, V)> {
    let (su, sv) = (d(p, 1, 0)?, d(p, 0, 1)?);
    let (suu, suv, svv) = (d(p, 2, 0)?, d(p, 1, 1)?, d(p, 0, 2)?);
    Some((
        su.cross(sv),
        suu.cross(sv) + su.cross(suv),
        suv.cross(sv) + su.cross(svv),
    ))
}

/// The normal's Lipschitz bound `D` over the enclosure (fact 2), `None` unless finite.
fn normal_lipschitz(p: &SurfaceJet<[Ivl; 3], 2>) -> Option<f64> {
    let (n, nu, nv) = normal_partials(p)?;
    let len = norm_lo(n)?;
    if len.is_nan() || len <= 0.0 {
        return None;
    }
    let l = lift(len);
    let du = lift(norm_hi(nu)?) / l;
    let dv = lift(norm_hi(nv)?) / l;
    let out = (du * du + dv * dv).sqrt().hi;
    out.is_finite().then_some(out)
}

/// The unit normal over an enclosure of the first partials and `|N|` enclosed, `None`
/// where `|N|` is not proved positive.
fn unit_normal(su: V, sv: V) -> Option<(V, Ivl)> {
    let nn = su.cross(sv);
    let (lo, hi) = (norm_lo(nn)?, norm_hi(nn)?);
    if !(lo.is_finite() && lo > 0.0) {
        return None;
    }
    let len = Ivl::new(lo, hi);
    Some((nn * (lift(1.0) / len), len))
}

/// The foot bound `ρ` of fact 1: every foot at `t` is within `ρ` (Euclidean, in the
/// parameters) of `W(t)`, for a correspondence sweeping `w` with gap at most `gap`; `None`
/// where it does not close; 0 where the gap is 0.
fn feet_reach(side: &Side, w: Box2, gap: f64) -> Option<f64> {
    if !(gap.is_finite() && gap >= 0.0) {
        return None;
    }
    let apart = round_up(2.0 * gap);
    if !apart.is_finite() {
        return None;
    }
    if apart == 0.0 {
        return Some(0.0);
    }
    let (p0, _) = side.partials::<1>(w)?;
    let s0 = sigma_lo(d(&p0, 1, 0)?, d(&p0, 0, 1)?)?;
    let mut reach = round_up(round_up(2.0 * apart) / s0);
    for _ in 0..FOOT_GROWTHS {
        if !reach.is_finite() {
            return None;
        }
        let b = side.clip([grow(w[0], reach), grow(w[1], reach)])?;
        if !side.continuous(b) {
            return None;
        }
        let (p, _) = side.partials::<1>(b)?;
        let s = sigma_lo(d(&p, 1, 0)?, d(&p, 0, 1)?)?;
        let rho = round_up(apart / s);
        if rho < reach {
            return Some(rho);
        }
        reach = round_up(2.0 * rho);
    }
    None
}

/// The box of feet `f` (fact 1) narrowed to a box of the nearest point (fact 1b). The
/// nearest point lies in `f`, away from the edges of the foot bound's box that are not the
/// domain's, so in each coordinate it is inside the domain, where that partial of `F(w) =
/// J(w)^T (S(w) − C)` vanishes, or on the domain's edge. So it is a zero of `F` in the
/// Krawczyk box `x − Y F(x) + (I − Y [F'](X)) (X − x)` (`x` the midpoint, `Y` the inverse
/// of `[F']`'s midpoint), a zero of an edge's one partial in that edge's one-dimensional
/// Krawczyk interval, or a corner. The hull of those within `X` is the next `X`, at most
/// [`NEAREST_STEPS`] times while a side halves; the box is kept where a step is not proved.
fn nearest_box(side: &Side, f: Box2, c: V) -> Box2 {
    let Some(mut x) = side.clip(f) else {
        return f;
    };
    for _ in 0..NEAREST_STEPS {
        let Some(next) = nearest_step(side, x, c) else {
            break;
        };
        let width = |a: Ivl| a.hi - a.lo;
        let shrunk = width(next[0]) < 0.5 * width(x[0]) || width(next[1]) < 0.5 * width(x[1]);
        x = next;
        if !shrunk {
            break;
        }
    }
    x
}

/// One step of [`nearest_box`]: the hull of the nearest point's candidates in `x`, `None`
/// where a candidate set is not proved (or none is left, which fact 1 rules out).
fn nearest_step(side: &Side, x: Box2, c: V) -> Option<Box2> {
    let mut hull: Option<Box2> = None;
    let mut add = |b: Box2| {
        hull = Some(match hull {
            Some(h) => [h[0].hull(b[0]), h[1].hull(b[1])],
            None => b,
        });
    };
    let k = krawczyk(side, x, c)?;
    if let (Some(u), Some(v)) = (k[0].meet(x[0]), k[1].meet(x[1])) {
        add([u, v]);
    }
    let dom = side.dom;
    for (pinned, at) in [
        (0, dom[0].lo),
        (0, dom[0].hi),
        (1, dom[1].lo),
        (1, dom[1].hi),
    ] {
        let (pin, free) = (coord(x, pinned), coord(x, 1 - pinned));
        if !(pin.lo <= at && at <= pin.hi) {
            continue;
        }
        let k = krawczyk_edge(side, pinned, at, free, c)?;
        if let Some(s) = k.meet(free) {
            add(with([s, s], pinned, lift(at)));
        }
    }
    for u in [dom[0].lo, dom[0].hi] {
        for v in [dom[1].lo, dom[1].hi] {
            if x[0].lo <= u && u <= x[0].hi && x[1].lo <= v && v <= x[1].hi {
                add([lift(u), lift(v)]);
            }
        }
    }
    hull
}

/// The one-dimensional Krawczyk interval of [`nearest_step`] on the domain's edge at `at`
/// in parameter `pinned`, over `free` in the other: every zero there of `f(s) = S_s · (S −
/// C)` lies in `m − y f(m) + (1 − y [f'](free)) (free − m)`, `f' = S_s · S_s + S_ss · (S −
/// C)`, `y = 1 / mid [f']`. `None` where not proved.
fn krawczyk_edge(side: &Side, pinned: usize, at: f64, free: Ivl, c: V) -> Option<Ivl> {
    let box_of = |s: Ivl| with([s, s], pinned, lift(at));
    let (p, c1) = side.partials::<2>(box_of(free))?;
    if !c1 {
        return None;
    }
    let m = free.mid();
    let (q, _) = side.partials::<1>(box_of(lift(m)))?;
    let ((i1, j1), (i2, j2)) = if pinned == 0 {
        ((0, 1), (0, 2))
    } else {
        ((1, 0), (2, 0))
    };
    let f = d(&q, i1, j1)?.dot(d(&q, 0, 0)? - c);
    let s1 = d(&p, i1, j1)?;
    let fp = s1.dot(s1) + d(&p, i2, j2)?.dot(d(&p, 0, 0)? - c);
    let ym = fp.mid();
    if !(ym.is_finite() && ym != 0.0) {
        return None;
    }
    let y = 1.0 / ym;
    if !y.is_finite() {
        return None;
    }
    let y = lift(y);
    let k = lift(m) - y * f + (lift(1.0) - y * fp) * (free - lift(m));
    (k.lo.is_finite() && k.hi.is_finite()).then_some(k)
}

/// One Krawczyk box of [`nearest_step`] inside the domain, `None` where it is not proved.
fn krawczyk(side: &Side, x: Box2, c: V) -> Option<Box2> {
    let (p, c1) = side.partials::<2>(x)?;
    if !c1 {
        return None;
    }
    let (mu, mv) = (x[0].mid(), x[1].mid());
    let (q, _) = side.partials::<1>([lift(mu), lift(mv)])?;
    // F at the midpoint, over the curve points
    let g = d(&q, 0, 0)? - c;
    let (f0, f1) = (d(&q, 1, 0)?.dot(g), d(&q, 0, 1)?.dot(g));
    // [F'] over the box
    let gx = d(&p, 0, 0)? - c;
    let (su, sv) = (d(&p, 1, 0)?, d(&p, 0, 1)?);
    let a = su.dot(su) + d(&p, 2, 0)?.dot(gx);
    let b = su.dot(sv) + d(&p, 1, 1)?.dot(gx);
    let e = sv.dot(sv) + d(&p, 0, 2)?.dot(gx);
    // Y: the midpoint's inverse (any matrix is valid; this one makes K tight)
    let (am, bm, em) = (a.mid(), b.mid(), e.mid());
    let det = am * em - bm * bm;
    if !(det.is_finite() && det.abs() > 0.0) {
        return None;
    }
    let y = [[em / det, -bm / det], [-bm / det, am / det]];
    if !y.iter().flatten().all(|v| v.is_finite()) {
        return None;
    }
    let [[y00, y01], [y10, y11]] = y.map(|r| r.map(lift));
    let (dxu, dxv) = (x[0] - lift(mu), x[1] - lift(mv));
    let (one, zero) = (lift(1.0), lift(0.0));
    // K = mid − Y F(mid) + (I − Y [F']) (X − mid), row by row
    let row = |at: f64, ya: Ivl, yb: Ivl, ea: Ivl, eb: Ivl| {
        let m0 = ea - (ya * a + yb * b);
        let m1 = eb - (ya * b + yb * e);
        lift(at) - (ya * f0 + yb * f1) + m0 * dxu + m1 * dxv
    };
    let ku = row(mu, y00, y01, one, zero);
    let kv = row(mv, y10, y11, zero, one);
    [ku.lo, ku.hi, kv.lo, kv.hi]
        .iter()
        .all(|v| v.is_finite())
        .then_some([ku, kv])
}

/// A part of a box of feet (fact 2): the unit normal at its centre, and the angle `δ`
/// within which every normal of the part lies of it.
#[derive(Clone, Copy, Debug)]
struct Cone {
    n: V,
    delta: f64,
}

/// The cones of `side` over the feet of a correspondence sweeping `w` with gap at most
/// `gap` (facts 1 and 2), else near a collapsed side (fact 3), each cut to within `aim`
/// where that converges; `c` encloses the curve's points. `None` where neither closes.
///
/// # Errors
///
/// [`Short::DegenerateApex`] where the correspondence reaches a collapsed side the net does
/// not prove regular; the budget and stop of fact 3's cuts.
fn cones(
    side: &Side,
    w: Box2,
    gap: f64,
    c: V,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Cone>>, Short> {
    if let Some(regular) = regular_cones(side, w, gap, c) {
        return Ok(Some(regular));
    }
    for &apex in &side.apexes {
        if let Some(found) = apex_cones(side, apex, w, gap, c, aim, budget, stop)? {
            return Ok(Some(found));
        }
    }
    Ok(None)
}

/// [`cones`] by facts 1 and 2 alone.
fn regular_cones(side: &Side, w: Box2, gap: f64, c: V) -> Option<Vec<Cone>> {
    let rho = feet_reach(side, w, gap)?;
    let f = side.clip([grow(w[0], rho), grow(w[1], rho)])?;
    let f = nearest_box(side, f, c);
    let (us, vs) = (
        cut(f[0], &lines(side.kv(0), f[0], side.kv(0).degree())),
        cut(f[1], &lines(side.kv(1), f[1], side.kv(1).degree())),
    );
    if us.len().saturating_mul(vs.len()) > MAX_PARTS {
        return None;
    }
    let mut out = Vec::with_capacity(us.len() * vs.len());
    for &pu in &us {
        for &pv in &vs {
            let (cu, cv) = (pu.mid(), pv.mid());
            let (at, _) = side.partials::<1>([lift(cu), lift(cv)])?;
            let (n, _) = unit_normal(d(&at, 1, 0)?, d(&at, 0, 1)?)?;
            let delta = if pu.lo == pu.hi && pv.lo == pv.hi {
                0.0
            } else {
                let (p, _) = side.partials::<2>([pu, pv])?;
                let dl = normal_lipschitz(&p)?;
                let hu = round_up(pu.hi - cu).max(round_up(cu - pu.lo));
                let hv = round_up(pv.hi - cv).max(round_up(cv - pv.lo));
                let r = (lift(hu) * lift(hu) + lift(hv) * lift(hv)).sqrt().hi;
                chord_angle_hi(round_up(dl * r))
            };
            out.push(Cone { n, delta });
        }
    }
    Some(out)
}

/// The cones over the feet near a side collapsed to the point `apex.point` (fact 3), for a
/// correspondence sweeping `w` with gap at most `gap` and curve points in `c`, each part cut
/// until its cone is within half of `aim` where the cuts converge (`Ok(None)` where they are
/// not proved).
///
/// Write `s` for the parameter along the side and `t` across it, `t_e` its value there.
/// `S(s, t_e) = A`, so `S_s(s, t_e) = 0` and `S_s(s, t) = (t − t_e) Ā`, `Ā` a mean of
/// `S_st` between `t_e` and `t` (`S_s` is continuous across every line of constant `t`
/// where `S` is). `N = S_u × S_v = ±(t − t_e) Ā × S_t`: off the side, on the line of some
/// `M` in `[S_st] × [S_t]` over the part's strip, within `atan(|E_⊥| / (|m| − |E_∥|))` of
/// the box's midpoint `m` (`E = M − m` split along `m` and across it, where `|E_∥| < |m|`).
/// On the side itself the normal is taken as its limit, the line of `M` there.
///
/// The feet: a foot is within `r = |C − A| + gap` of `A`. With `e` the midpoint of `[S_t]`
/// over a part's strip `t_e .. t_e ± η`, a foot at `s` in the part has `|e · (S − A)| >=
/// |t − t_e| κ`, `κ > 0` the least of `e · S_t` over the strip, so it is within `r |e| / κ`
/// of the side, the largest over the parts. Where that is under `η` (and the correspondence
/// is in the strip) the feet are inside it; the strip is regrown to twice that otherwise, at
/// most [`FOOT_GROWTHS`] strips.
///
/// The cuts: the side starts in [`APEX_PARTS`] parts and at its lines across which the
/// surface is not C1. A part whose cone is wider than half of `aim` (the two sides share
/// it) is halved, one budget unit each, while its last halving at least halved its excess
/// over that: the hull's error is first order in the part's width plus a floor from the
/// strip's depth, and halving the width halves the excess exactly while the floor is
/// under the target, so the cuts stop where they no longer converge to it (the floor
/// above it) and otherwise reach it in a halving per halving of the excess.
///
/// # Errors
///
/// [`Short::DegenerateApex`] where the correspondence reaches a side the net does not prove
/// regular ([`apex_regular`]); [`Short::Exhausted`] and [`Short::Stopped`] in the cuts.
#[allow(clippy::too_many_arguments)]
fn apex_cones(
    side: &Side,
    apex: Apex,
    w: Box2,
    gap: f64,
    c: V,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Cone>>, Short> {
    let Some(strip) = apex_strip(side, apex, w, gap, c)? else {
        return Ok(None);
    };
    let target = round_down(0.5 * aim);
    let mut out = Vec::with_capacity(strip.parts.len());
    // each part with the excess its parent had over the target (none for a first part)
    let mut todo: Vec<(Ivl, f64)> = strip
        .parts
        .iter()
        .rev()
        .map(|&p| (p, f64::INFINITY))
        .collect();
    while let Some((ps, parent)) = todo.pop() {
        let Some(cone) = apex_cone(side, &strip, ps) else {
            return Ok(None);
        };
        let excess = cone.delta - target;
        let m = ps.lo + (ps.hi - ps.lo) / 2.0;
        if excess > 0.0 && excess <= 0.5 * parent && m > ps.lo && m < ps.hi {
            stop.check().map_err(|_| Short::Stopped)?;
            budget.charge(1).map_err(Short::Exhausted)?;
            todo.push((Ivl::new(m, ps.hi), excess));
            todo.push((Ivl::new(ps.lo, m), excess));
        } else {
            out.push(cone);
        }
    }
    Ok(Some(out))
}

/// Fact 3's strip near a collapsed side: the side's parts and the strip that holds the feet.
struct ApexStrip {
    parts: Vec<Ivl>,
    along: usize,
    across: usize,
    /// The feet's strip across the side.
    feet: Ivl,
}

/// The strip of [`apex_cones`]: `Ok(None)` where the feet are not proved inside one.
///
/// # Errors
///
/// [`Short::DegenerateApex`] where the correspondence reaches the side and the side is not
/// regular.
fn apex_strip(
    side: &Side,
    apex: Apex,
    w: Box2,
    gap: f64,
    c: V,
) -> Result<Option<ApexStrip>, Short> {
    if !(gap.is_finite() && gap >= 0.0) {
        return Ok(None);
    }
    let (along_i, across_i) = (1 - apex.across, apex.across);
    let (along, across) = (coord(side.dom, along_i), coord(side.dom, across_i));
    let Some(w_across) = coord(w, across_i).meet(across) else {
        return Ok(None);
    };
    let edge = if apex.at_max { across.hi } else { across.lo };
    let w_off = if apex.at_max {
        round_up(edge - w_across.lo)
    } else {
        round_up(w_across.hi - edge)
    };
    if !w_off.is_finite() {
        return Ok(None);
    }
    let reaches = if apex.at_max {
        w_across.hi >= edge
    } else {
        w_across.lo <= edge
    };
    if reaches && !apex.regular {
        return Err(Short::DegenerateApex);
    }
    Ok(
        feet_strip(side, apex, along, across, w_off, gap, c).map(|feet| ApexStrip {
            parts: apex_parts(side, along_i, along),
            along: along_i,
            across: across_i,
            feet,
        }),
    )
}

/// The side's starting parts: [`APEX_PARTS`] and the lines along it across which the
/// surface is not C1.
fn apex_parts(side: &Side, along_i: usize, along: Ivl) -> Vec<Ivl> {
    let kv = side.kv(along_i);
    let mut cuts: Vec<f64> = (1..APEX_PARTS)
        .map(|i| along.lo + (along.hi - along.lo) * (i as f64) / (APEX_PARTS as f64))
        .filter(|&x| x > along.lo && x < along.hi)
        .collect();
    cuts.extend(lines(kv, along, kv.degree()));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    cut(along, &cuts)
}

/// `S_t`'s and `S_st`'s places in the jet, `t` the parameter `across`.
const fn across_partials(across: usize) -> ((usize, usize), (usize, usize)) {
    if across == 0 {
        ((1, 0), (1, 1))
    } else {
        ((0, 1), (1, 1))
    }
}

/// The box of `s` along the side and `t` across it.
const fn apex_box(along: usize, s: Ivl, t: Ivl) -> Box2 {
    with([s, s], 1 - along, t)
}

/// The strip across the side that holds the feet ([`apex_cones`]' feet), `None` where it
/// is not proved: the correspondence is `w_off` off the side, the curve's points in `c`.
fn feet_strip(
    side: &Side,
    apex: Apex,
    along: Ivl,
    across: Ivl,
    w_off: f64,
    gap: f64,
    c: V,
) -> Option<Ivl> {
    let (along_i, across_i) = (1 - apex.across, apex.across);
    let edge = if apex.at_max { across.hi } else { across.lo };
    let a = vec(apex.point.map(lift));
    let r = round_up(norm_hi(c - a)? + gap);
    if !r.is_finite() {
        return None;
    }
    let width = round_up(across.hi - across.lo);
    let strip = |eta: f64| {
        if apex.at_max {
            Ivl::new(round_down(edge - eta).max(across.lo), edge)
        } else {
            Ivl::new(edge, round_up(edge + eta).min(across.hi))
        }
    };
    let parts = apex_parts(side, along_i, along);
    let (t1, _) = across_partials(across_i);
    if !side.continuous(side.dom) {
        return None;
    }
    let mut eta = round_up(2.0 * w_off).max(round_up(width * 1.0e-6));
    for _ in 0..FOOT_GROWTHS {
        if !(eta.is_finite() && eta > 0.0) || eta < w_off {
            return None;
        }
        let eta_c = eta.min(width);
        let mut need = 0.0_f64;
        for &ps in &parts {
            let (p, _) = side.partials::<1>(apex_box(along_i, ps, strip(eta_c)))?;
            let s_t = d(&p, t1.0, t1.1)?;
            let e = s_t.map(|x| lift(x.mid()));
            let kappa = e.dot(s_t).lo;
            let e_len = norm_hi(e)?;
            if !(kappa.is_finite() && kappa > 0.0) {
                return None;
            }
            let part = (lift(r) * lift(e_len) / lift(kappa)).hi;
            if !part.is_finite() {
                return None;
            }
            need = need.max(part);
        }
        if need < eta_c || (eta_c == width && need <= width) {
            return Some(strip(need.min(width)));
        }
        eta = round_up(2.0 * need);
    }
    None
}

/// The cone of fact 3 over the part `ps` of the side and the feet's strip.
fn apex_cone(side: &Side, strip: &ApexStrip, ps: Ivl) -> Option<Cone> {
    let (t1, st) = across_partials(strip.across);
    let (p, _) = side.partials::<2>(apex_box(strip.along, ps, strip.feet))?;
    let m_box = d(&p, st.0, st.1)?.cross(d(&p, t1.0, t1.1)?);
    if !finite(m_box) {
        return None;
    }
    let m = m_box.map(|x| lift(x.mid()));
    let (m_lo, m_hi) = (norm_lo(m)?, norm_hi(m)?);
    if !(m_lo.is_finite() && m_lo > 0.0) {
        return None;
    }
    let n = m * (lift(1.0) / Ivl::new(m_lo, m_hi));
    // M = m + E: the angle from m is atan(|E_perp| / |m + E_par|), E_par = E . n
    let e = m_box - m;
    let along_m = e.dot(n);
    let perp = norm_hi(e - n * along_m)?;
    let base = round_down(m_lo - along_m.mag());
    if !(base.is_finite() && base > 0.0) {
        return None;
    }
    let tan = (lift(perp) / lift(base)).hi;
    if !tan.is_finite() {
        return None;
    }
    Some(Cone {
        n,
        delta: round_up(fmath::atan(tan)),
    })
}

/// The acute angle between the lines of two unit normals enclosed in `a`, `b`: `(lower,
/// upper)`, `None` where the dot product straddles 0 (the sign is not proved).
fn line_angle(a: V, b: V) -> Option<(f64, f64)> {
    let dot = a.dot(b);
    let sign = if dot.lo > 0.0 {
        1.0
    } else if dot.hi < 0.0 {
        -1.0
    } else {
        return None;
    };
    let chord = a - b * lift(sign);
    Some((
        chord_angle_lo(norm_lo(chord)?),
        chord_angle_hi(norm_hi(chord)?),
    ))
}

/// The bracket of the angle over two sides' cones: the least lower angle less the `δ`s and
/// the largest upper plus them, at most `π / 2`; `[0, π / 2]` where a pair's sign is not
/// proved.
fn cones_bracket(one: &[Cone], two: &[Cone]) -> Bracket {
    let mut lower = f64::INFINITY;
    let mut upper = 0.0_f64;
    for p in one {
        for q in two {
            if let Some((lo, hi)) = line_angle(p.n, q.n) {
                lower = lower.min(round_down(round_down(lo - p.delta) - q.delta).max(0.0));
                upper = upper.max(round_up(round_up(hi + p.delta) + q.delta).min(HALF_PI));
            } else {
                lower = 0.0;
                upper = HALF_PI;
            }
        }
    }
    if !(lower.is_finite() && upper.is_finite()) {
        return Bracket {
            lower: 0.0,
            upper: HALF_PI,
        };
    }
    Bracket {
        lower: lower.min(upper),
        upper,
    }
}

/// One side's terms of fact 4 over a piece: the unit normal at `W(m)`, the enclosure of
/// `d/dt n(W(t))` over the piece, and the angle within which every foot's normal lies of
/// `n(W(t))` at the same `t`.
struct SeamSide {
    n_mid: V,
    n_dot: V,
    feet: f64,
}

/// Fact 4's terms of `side` over a piece whose correspondence sweeps `w` at the rate `w1`
/// and is `wm` at the piece's middle, gap at most `gap`; `None` where one is not proved.
fn seam_side(side: &Side, w: Box2, w1: [Ivl; 2], wm: Box2, gap: f64) -> Option<SeamSide> {
    // the feet: within rho of W(t) (fact 1), their normals within D rho of n(W(t))
    let rho = feet_reach(side, w, gap)?;
    let feet = if rho == 0.0 {
        0.0
    } else {
        let b = side.clip([grow(w[0], rho), grow(w[1], rho)])?;
        let (p, c1) = side.partials::<2>(b)?;
        if !c1 {
            return None;
        }
        chord_angle_hi(round_up(normal_lipschitz(&p)? * rho))
    };
    // d/dt n(W(t)) over the piece: n_u u' + n_v v', n_u = (N_u − n (n · N_u)) / |N|
    let (p, c1) = side.partials::<2>(w)?;
    if !c1 {
        return None;
    }
    let (n, len) = unit_normal(d(&p, 1, 0)?, d(&p, 0, 1)?)?;
    let (_, nu, nv) = normal_partials(&p)?;
    let off = |x: V| (x - n * n.dot(x)) * (lift(1.0) / len);
    let n_dot = off(nu) * w1[0] + off(nv) * w1[1];
    let (q, _) = side.partials::<1>(wm)?;
    let (n_mid, _) = unit_normal(d(&q, 1, 0)?, d(&q, 0, 1)?)?;
    (finite(n_dot) && finite(n_mid) && feet.is_finite()).then_some(SeamSide { n_mid, n_dot, feet })
}

/// The upper bound by fact 4 over a piece of half-length `h` from both sides' terms: with
/// `σ` the sign of `n_1 · n_2` at the middle (any sign bounds the acute angle), `f(t) = n_1 −
/// σ n_2` lies in `f(m) + [−h, h] [f']`, and the angle at the feet is at most `A_1 + 2
/// asin(|f| / 2) + A_2`.
fn seam_piece_upper(s1: &SeamSide, s2: &SeamSide, h: f64) -> Option<f64> {
    let sign = lift(if s1.n_mid.dot(s2.n_mid).mid() < 0.0 {
        -1.0
    } else {
        1.0
    });
    let f_mid = s1.n_mid - s2.n_mid * sign;
    let f_dot = s1.n_dot - s2.n_dot * sign;
    let f = f_mid + f_dot * Ivl::new(-h, h);
    let chord = norm_hi(f)?;
    let upper = round_up(round_up(chord_angle_hi(chord) + s1.feet) + s2.feet);
    upper.is_finite().then_some(upper.min(HALF_PI))
}

/// A station's mark: each side's foot (the certified nearest point's `uv`, in the domain)
/// and `|C(t) − S(foot)|` enclosed.
#[derive(Clone, Copy)]
pub(super) struct Feet {
    uv: [Point2; 2],
    g: [Ivl; 2],
}

/// The largest acute normal angle along `curve` between two NURBS sides.
pub(super) struct Seam<'a> {
    curve: &'a Curve,
    sides: [Side<'a>; 2],
    /// A piece bound at or under this needs no cones (the aim's [`super::Aim::fine`]).
    enough: f64,
}

impl<'a> Seam<'a> {
    pub(super) fn new(curve: &'a Curve, sides: [&'a NurbsSurface<3>; 2], enough: f64) -> Self {
        Self {
            curve,
            sides: sides.map(Side::new),
            enough,
        }
    }

    /// Both sides' cones over the correspondence boxes `w`, gaps `gaps`, curve points `c`,
    /// each cut to within half of the aim where that converges ([`cones`]).
    ///
    /// # Errors
    ///
    /// As [`cones`].
    fn both_cones(
        &self,
        w: [Box2; 2],
        gaps: [f64; 2],
        c: V,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Vec<Cone>; 2]>, Short> {
        let [s1, s2] = &self.sides;
        let Some(one) = cones(s1, w[0], gaps[0], c, self.enough, budget, stop)? else {
            return Ok(None);
        };
        let Some(two) = cones(s2, w[1], gaps[1], c, self.enough, budget, stop)? else {
            return Ok(None);
        };
        Ok(Some([one, two]))
    }
}

impl Field for Seam<'_> {
    type Mark = Feet;

    fn at(&self, t: f64, budget: &mut Budget, stop: &Stop) -> Result<(Bracket, Feet), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        let c = vec(ivl3(self.curve.point_over(lift(t))));
        let q = self.curve.point(t);
        let mut uv = [Point2::new(f64::NAN, f64::NAN); 2];
        let mut g = [Ivl::whole(); 2];
        for (k, side) in self.sides.iter().enumerate() {
            let inv = nurbs_invert::invert(side.n, q, None, None, budget, stop).map_err(short)?;
            let at = inv.foot().at;
            // any point of the domain is a correspondence; the foot is one near the nearest
            let at = Point2::new(
                at.x.clamp(side.dom[0].lo, side.dom[0].hi),
                at.y.clamp(side.dom[1].lo, side.dom[1].hi),
            );
            if let (Some(slot), Some(gs)) = (uv.get_mut(k), g.get_mut(k)) {
                *slot = at;
                if let Some(s) = point_over(side.n, [lift(at.x), lift(at.y)]) {
                    *gs = (c - vec(s)).norm();
                }
            }
        }
        let open = Bracket {
            lower: 0.0,
            upper: HALF_PI,
        };
        if !uv.iter().all(|p| p.x.is_finite() && p.y.is_finite()) {
            return Ok((open, Feet { uv, g }));
        }
        let w = uv.map(|p| [lift(p.x), lift(p.y)]);
        let b = self
            .both_cones(w, g.map(|x| x.hi), c, budget, stop)?
            .map_or(open, |[one, two]| cones_bracket(&one, &two));
        Ok((b, Feet { uv, g }))
    }

    fn over(
        &self,
        (ta, fa): (f64, Feet),
        (tb, fb): (f64, Feet),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Short> {
        Ok(self
            .piece_upper(ta, tb, fa, fb, budget, stop)?
            .unwrap_or(f64::INFINITY))
    }
}

impl Seam<'_> {
    /// The upper bound over the piece `[ta, tb]`: fact 4's where it is at most `enough`,
    /// else the least of it and the cones'. `None` where neither is proved.
    ///
    /// # Errors
    ///
    /// As [`cones`].
    fn piece_upper(
        &self,
        ta: f64,
        tb: f64,
        fa: Feet,
        fb: Feet,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Short> {
        let Some(bounds) = self.piece_terms(ta, tb, fa, fb) else {
            return Ok(None);
        };
        let PieceTerms { w, gaps, c, along } = bounds;
        if let Some(x) = along
            && x <= self.enough
        {
            return Ok(Some(x));
        }
        let cones = self
            .both_cones(w, gaps, c, budget, stop)?
            .map(|[one, two]| cones_bracket(&one, &two).upper);
        Ok(match (along, cones) {
            (Some(x), Some(y)) => Some(x.min(y)),
            (x, y) => x.or(y),
        })
    }

    /// A piece's correspondence boxes, gaps and curve points, and fact 4's bound; `None`
    /// where the piece cannot be cut or a gap is not finite.
    fn piece_terms(&self, ta: f64, tb: f64, fa: Feet, fb: Feet) -> Option<PieceTerms> {
        let m = ta + (tb - ta) / 2.0;
        if !(ta < m && m < tb) {
            return None;
        }
        let ti = Ivl::new(ta, tb);
        let cj = self.curve.jet_over::<Ivl, 2>(ti, Approach::Above);
        let cj: [Jet2; 3] = jets3(cj.point, cj.d[0], cj.d[1]);
        let c = vec([cj[0].f, cj[1].f, cj[2].f]);
        let span = lift(tb) - lift(ta);
        let dm = lift(m) - lift(ta);
        let mut w = [[Ivl::whole(); 2]; 2];
        let mut w1 = [[Ivl::whole(); 2]; 2];
        let mut wm = [[Ivl::whole(); 2]; 2];
        let mut gaps = [f64::INFINITY; 2];
        for k in 0..2 {
            let (side, a, b) = (self.sides.get(k)?, fa.uv.get(k)?, fb.uv.get(k)?);
            let (ga, gb) = (*fa.g.get(k)?, *fb.g.get(k)?);
            let gap = linear_gap(side.n, cj, (ta, *a, ga), (tb, *b, gb));
            if !gap.is_finite() {
                return None;
            }
            let range = |x: f64, y: f64| Ivl::new(x.min(y), x.max(y));
            let rate = |x: f64, y: f64| (lift(y) - lift(x)) / span;
            let (ku, kv) = (rate(a.x, b.x), rate(a.y, b.y));
            let mid = |x: f64, k: Ivl, r: Ivl| (lift(x) + k * dm).meet(r);
            let (bu, bv) = (range(a.x, b.x), range(a.y, b.y));
            *w.get_mut(k)? = [bu, bv];
            *w1.get_mut(k)? = [ku, kv];
            *wm.get_mut(k)? = [mid(a.x, ku, bu)?, mid(a.y, kv, bv)?];
            *gaps.get_mut(k)? = gap;
        }
        let [s1, s2] = &self.sides;
        let along = match (
            seam_side(s1, w[0], w1[0], wm[0], gaps[0]),
            seam_side(s2, w[1], w1[1], wm[1], gaps[1]),
        ) {
            (Some(a), Some(b)) => seam_piece_upper(&a, &b, round_up((tb - m).max(m - ta))),
            _ => None,
        };
        Some(PieceTerms { w, gaps, c, along })
    }
}

/// [`Seam::piece_terms`]: a piece's correspondence boxes, gaps, curve points and fact 4's
/// bound.
struct PieceTerms {
    w: [Box2; 2],
    gaps: [f64; 2],
    c: V,
    along: Option<f64>,
}

#[cfg(test)]
mod tests;
