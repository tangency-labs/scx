// Written for solidcorex. Apache-2.0.
//! A pcurve's gap on a NURBS surface in closed form (PF109, PF524).
//!
//! Inside one span of the pcurve and one knot cell of the surface, `S(p(t))` is a polynomial
//! in `t` (a ratio of two on a rational surface). Its Bernstein coefficients over the span
//! are built once, in interval arithmetic, every rounding enclosed:
//!
//! - the pcurve's piece over `[a, b]` from its blossom, `f(a, .., a, b, .., b)` by de Boor's
//!   algorithm with those arguments (Ramshaw 1989);
//! - the surface's piece over its knot cell from its blossom in each direction, the pcurve
//!   mapped into the cell's `[0, 1]` (an end cell continued past the domain, the surface's
//!   own extension there, as the search reads it);
//! - `B_i^m(s(t))` as `C(m, i) s^i (1 - s)^(m-i)` by Bernstein products, and `S(p(t))` as
//!   `sum_i B_i^m(s) sum_j Q_ij B_j^n(r)` (Farin, *Curves and Surfaces for CAGD*, §5).
//!
//! **A plane's chart** (row SD237). A pcurve that is a 3-D line or NURBS curve through a
//! plane's chart at the curve's own parameter (a fill's edges, whose parameters are its
//! plane's coordinates, `scx_repair::patch_loop`) is the affine image of the curve, so its
//! piece is the curve's homogeneous Bernstein coefficients mapped ([`chart_piece`]),
//! rational where the curve is.
//!
//! **A weighted pcurve** (that image, or a NURBS pcurve with weights, PF7047). A weighted
//! `s = x / W` gives
//! `W^m B_i^m(s) = C(m, i) x^i (W - x)^(m-i)`, one factor `W^(m+n)` for every term of
//! `S(p(t))`'s homogeneous form, which its ratio cancels; the degree is the polynomial one's.
//!
//! **Several cells.** Where the pcurve's control hull meets more than one cell, each has its
//! own polynomial over the whole piece ([`Node`]). At every `t` the surface is the polynomial
//! of a cell `p(t)` lies in, so the largest of the cells' bounds holds. A periodic direction
//! is taken in by whole periods, and a cell there is one of the period's copies. A cell the
//! pcurve's part proves to miss is dropped, so the polynomials continued past their cells
//! count only beside the line the pcurve crosses.
//!
//! **The edge's curve** over the same piece ([`curve_piece`]): a line and one span of a NURBS
//! curve exactly; a circle or an ellipse as its Taylor polynomial about the piece's middle,
//! within `sup |C^(6)| h^6 / 720`; a polynomial NURBS curve across its knots as a cubic
//! within a proved distance ([`across`]). An intersection curve has hundreds of knots to one
//! span of its pcurve, and no part between two of them is worth a polynomial of its own. A
//! part with one that is still open is cut there ([`Node::cut`]).
//!
//! **The bound.** `D = S(p) - C = (S_w c - C_w W) / (W c)`. With every denominator coefficient
//! `d_k` positive, `D(t) = sum_k (d_k B_k / sum d B) (N_k / d_k)` is a convex combination, so
//! `|D| <= max_k |N_k| / d_k` (Farouki and Rajan 1987), and the first and last ratios are `D`
//! at the ends, a lower bound of the gap where the end lies in the cell. The bound closes on
//! the gap at the second order as a piece is halved. Halving is de Casteljau's algorithm at
//! the middle, or the edge's knot nearest it, on the coefficients already built, the largest bound first, until the aim is
//! met: no point of the surface is evaluated and no piece is built again.
//!
//! What has no such form goes back to the search ([`Closed::left`]): a piece whose pcurve
//! meets more than [`CELLS`] cells however it is cut, or is outside a procedural surface's
//! net box, and a part whose enclosure is as wide as the bracket it should close.

// `!(x > 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap, btree_map::Entry};
use std::f64::consts::FRAC_1_SQRT_2;

use scx_curve::{ChartKind, Curve, Curve2, OnChart, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_nurbs::bezier::binomial;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::nurbs::{PcurveOnNurbs, kept_to};
use super::{Aim, Bracket, Field, Short, norm};

/// The largest degree of the composed difference: the last one whose every binomial is an exact
/// double ([`binomial`]: `C(56, 28)` is under `2^53`, `C(57, 28)` past it). A quintic edge on a
/// net of degrees 3 and 7, a mitre of two rounds that match curvature, takes 55.
pub(super) const MOST: usize = 56;

/// The largest degree at which an edge on a torus's own chart, two sheets' difference and two trims'
/// images are composed: what they cost past it against the search was not measured.
pub(super) const MOST_ELSEWHERE: usize = 40;

/// The most cells of the surface one piece is composed over.
const CELLS: usize = 4;

/// How often a piece whose pcurve meets more than [`CELLS`] cells is cut in two for fewer.
const CUTS: u32 = 5;

/// How often a part is halved at most: a part this deep is not closing.
const DEPTH: u32 = 30;

/// The halvings allowed for each piece built, and for the whole: past them what is left
/// goes to the search. A bound that closes takes a handful.
const HALVINGS: u64 = 64;

/// A polynomial over `[0, 1]` by its Bernstein coefficients, of degree one less than their
/// count.
type Poly = Vec<Ivl>;

fn one() -> Ivl {
    Ivl::from(1.0)
}

/// A polynomial over `[0, 1]` in the scaled Bernstein form: `sum_k c_k t^k (1 - t)^(n - k)`,
/// each `c_k` its Bernstein coefficient times `C(n, k)`. A product is the plain convolution
/// and a sum of one degree the plain sum, so no binomial or division is taken but at the
/// ends, and at the last only as a ratio of two coefficients of one degree, where it cancels.
#[derive(Clone, Copy)]
pub(super) struct Scaled {
    c: [Ivl; MOST + 1],
    len: usize,
}

impl Scaled {
    /// The zero of degree `len - 1`.
    fn zero(len: usize) -> Option<Self> {
        (1..=MOST + 1).contains(&len).then_some(Self {
            c: [Ivl::default(); MOST + 1],
            len,
        })
    }

    /// From Bernstein coefficients (each binomial an exact double).
    pub(super) fn of(bern: &[Ivl]) -> Option<Self> {
        let n = bern.len().checked_sub(1)?;
        let mut out = Self::zero(n + 1)?;
        for (k, (o, &x)) in out.c.iter_mut().zip(bern).enumerate() {
            *o = x.times_point(binomial(n, k)?);
        }
        Some(out)
    }

    pub(super) fn coeffs(&self) -> &[Ivl] {
        self.c.get(..self.len).unwrap_or_default()
    }

    /// The product.
    pub(super) fn times(&self, b: &Self) -> Option<Self> {
        let mut out = Self::zero(self.len + b.len - 1)?;
        for (i, &x) in self.coeffs().iter().enumerate() {
            for (o, &y) in out.c.get_mut(i..)?.iter_mut().zip(b.coeffs()) {
                *o = *o + x * y;
            }
        }
        Some(out)
    }

    /// `self + x b`, both of one degree.
    pub(super) fn add_times(&mut self, b: &Self, x: Ivl) -> Option<()> {
        if self.len != b.len {
            return None;
        }
        for (o, &y) in self.c.iter_mut().zip(b.coeffs()) {
            *o = *o + x * y;
        }
        Some(())
    }
}

/// The blossom of span `s` of a B-spline of degree `p` (control values `pts`) at `args`,
/// by de Boor's algorithm, one argument a level.
fn blossom<const K: usize>(
    knots: &[f64],
    p: usize,
    s: usize,
    pts: &[[Ivl; K]],
    args: &[Ivl],
) -> Option<[Ivl; K]> {
    let first = s.checked_sub(p)?;
    let mut d: Vec<[Ivl; K]> = pts.get(first..=s)?.to_vec();
    for (r, &x) in (1..=p).zip(args) {
        for i in (r..=p).rev() {
            let k = first + i;
            let (u0, u1) = (*knots.get(k)?, *knots.get(k + p + 1 - r)?);
            let w = Ivl::from(u1) - Ivl::from(u0);
            if !(w.lo > 0.0) {
                return None;
            }
            // A point argument at a knot selects one control exactly.
            // A nontrivial interval touching that knot still needs both.
            if x.lo == x.hi {
                if x.lo == u1 {
                    continue;
                }
                if x.lo == u0 {
                    *d.get_mut(i)? = *d.get(i - 1)?;
                    continue;
                }
            }
            let al = (x - Ivl::from(u0)) / w;
            let be = one() - al;
            let prev = *d.get(i - 1)?;
            for (o, q) in d.get_mut(i)?.iter_mut().zip(prev) {
                *o = be * q + al * *o;
            }
        }
    }
    d.get(p).copied()
}

/// The Bernstein coefficients over `[a, b]` of span `s`: the blossom at `p - k` copies of
/// `a` and `k` of `b`, for each `k`.
fn piece<const K: usize>(
    knots: &[f64],
    p: usize,
    s: usize,
    pts: &[[Ivl; K]],
    (a, b): (Ivl, Ivl),
) -> Option<Vec<[Ivl; K]>> {
    (0..=p)
        .map(|k| {
            let args: Vec<Ivl> = (0..p).map(|i| if i < p - k { a } else { b }).collect();
            blossom(knots, p, s, pts, &args)
        })
        .collect()
}

/// Coordinate `c` of each of `v`.
fn column<const K: usize>(v: &[[Ivl; K]], c: usize) -> Option<Poly> {
    v.iter().map(|x| x.get(c).copied()).collect()
}

/// The hull of a polynomial's coefficients, which holds its values over `[0, 1]`.
fn hull(x: &[Ivl]) -> (f64, f64) {
    x.iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), c| {
            (l.min(c.lo), h.max(c.hi))
        })
}

/// The span of a NURBS curve over `[a, b]`, an end span continued past the domain; `None`
/// where a knot lies strictly inside.
pub(super) fn one_span(knots: &[f64], p: usize, a: f64, b: f64) -> Option<usize> {
    let (s, e) = spans(knots, p, a, b)?;
    (s == e).then_some(s)
}

/// The knot of a polynomial NURBS curve strictly between `a` and `b` that is nearest the
/// middle; `None` for any other curve, or with none there.
fn knot_between(curve: &Curve, (a, b): (Ivl, Ivl)) -> Option<f64> {
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    if n.weights().is_some() {
        return None;
    }
    let (knots, m) = (n.knots(), 0.5 * a.lo + 0.5 * b.hi);
    let i = knots.partition_point(|&k| k < m);
    [i.checked_sub(1), Some(i)]
        .into_iter()
        .flatten()
        .filter_map(|i| knots.get(i).copied())
        .filter(|&k| a.hi < k && k < b.lo)
        .min_by(|x, y| (x - m).abs().total_cmp(&(y - m).abs()))
}

/// The first and the last span `[a, b]` meets in more than an end, the end spans continued
/// past the domain.
fn spans(knots: &[f64], p: usize, a: f64, b: f64) -> Option<(usize, usize)> {
    let last = knots.len().checked_sub(p + 2)?;
    if last < p || !(a < b) {
        return None;
    }
    let s = knots.partition_point(|&k| k <= a).saturating_sub(1);
    let e = knots.partition_point(|&k| k < b).saturating_sub(1);
    Some((s.clamp(p, last), e.clamp(p, last)))
}

/// The Bernstein coefficients over `ab` of span `s` of a NURBS curve of degree `p`, its
/// control values the `coords` of each index.
pub(super) fn span_piece<const K: usize>(
    knots: &[f64],
    p: usize,
    s: usize,
    coords: impl Fn(usize) -> Option<[f64; K]>,
    ab: (Ivl, Ivl),
) -> Option<Vec<[Ivl; K]>> {
    let first = s.checked_sub(p)?;
    let pts = (first..=s)
        .map(|i| Some(coords(i)?.map(Ivl::from)))
        .collect::<Option<Vec<_>>>()?;
    piece(knots.get(first..=s + p + 1)?, p, p, &pts, ab)
}

/// A pcurve's piece over a part of its parameter as Bernstein forms over `[0, 1]`: `u` and
/// `v`, and where it is rational its weight `w`, `u` and `v` then weighted (the pcurve is
/// `(u / w, v / w)`).
struct UvPiece {
    u: Poly,
    v: Poly,
    w: Option<Poly>,
}

/// The pcurve's piece over `[a, b]`, a NURBS curve's from its homogeneous points and weights
/// as they are stored, so with no remainder; `None` for a NURBS pcurve crossing a knot, or a
/// kind other than a line, a NURBS curve or a plane's chart of a line or a NURBS curve
/// ([`chart_piece`]).
fn pcurve_piece(pcurve: &Curve2, (a, b): (f64, f64)) -> Option<UvPiece> {
    let ab = (Ivl::from(a), Ivl::from(b));
    match pcurve {
        Curve2::Line(_) => {
            let ends = [ab.0, ab.1].map(|t| pcurve.point_over(t));
            Some(UvPiece {
                u: ends.iter().map(|p| p.x).collect(),
                v: ends.iter().map(|p| p.y).collect(),
                w: None,
            })
        }
        Curve2::Nurbs(n) => {
            let (p, knots) = (n.degree(), n.knots());
            let s = one_span(knots, p, a, b)?;
            if let (Some(h), Some(ws)) = (n.weighted_points(), n.weights()) {
                let at = |i: usize| {
                    let &[x, y] = h.get(i)?;
                    Some([x, y, *ws.get(i)?])
                };
                let bern = span_piece(knots, p, s, at, ab)?;
                return Some(UvPiece {
                    u: column(&bern, 0)?,
                    v: column(&bern, 1)?,
                    w: Some(column(&bern, 2)?),
                });
            }
            let bern = span_piece(knots, p, s, |i| n.points().get(i).copied(), ab)?;
            Some(UvPiece {
                u: column(&bern, 0)?,
                v: column(&bern, 1)?,
                w: None,
            })
        }
        Curve2::OnChart(o) => chart_piece(o, ab),
        _ => None,
    }
}

/// The 3-D curve of a pcurve through a plane's chart at the curve's own parameter, where it
/// is a line or a NURBS curve; `None` for any other chart or curve, or a pcurve moved by a
/// [`ParamShift`].
pub(super) fn on_plane(o: &OnChart) -> Option<&Curve> {
    let plane = matches!(o.chart().kind(), ChartKind::Plane) && o.shift() == ParamShift::NONE;
    let kind = matches!(o.curve(), Curve::Line(_) | Curve::Nurbs(_));
    (plane && kind).then_some(o.curve())
}

/// [`on_plane`]'s pcurve over `ab`, inside one span of its curve. A plane's chart inverse
/// is affine, `(u, v) = ((C - O).x, (C - O).y)` with the frame's origin and axes (the
/// chart's own formula, row SD237), and an affine map takes the homogeneous Bernstein
/// coefficients `(P, W)` of a curve to the pcurve's, `((P - O W).x, (P - O W).y, W)`: the
/// pcurve is rational exactly where the curve is, with the curve's weights. In interval
/// arithmetic (every rounding of the map enclosed); exact, with no remainder term.
fn chart_piece(o: &OnChart, ab: (Ivl, Ivl)) -> Option<UvPiece> {
    let (points, w): (Vec<[Ivl; 3]>, Option<Poly>) = match on_plane(o)? {
        Curve::Line(l) => (
            [ab.0, ab.1]
                .map(|t| l.point_over(t))
                .map(|p| [p.x, p.y, p.z])
                .to_vec(),
            None,
        ),
        Curve::Nurbs(n) => {
            let (p, knots) = (n.degree(), n.knots());
            let s = one_span(knots, p, ab.0.lo, ab.1.hi)?;
            match (n.weighted_points(), n.weights()) {
                (Some(h), Some(ws)) => {
                    let at = |i: usize| {
                        let &[x, y, z] = h.get(i)?;
                        Some([x, y, z, *ws.get(i)?])
                    };
                    let c = span_piece(knots, p, s, at, ab)?;
                    (
                        c.iter().map(|&[x, y, z, _]| [x, y, z]).collect(),
                        Some(c.iter().map(|&[.., w]| w).collect()),
                    )
                }
                _ => (
                    span_piece(knots, p, s, |i| n.points().get(i).copied(), ab)?,
                    None,
                ),
            }
        }
        _ => return None,
    };
    let f = o.chart().frame();
    let origin = f.origin();
    let [ox, oy, oz] = [origin.x, origin.y, origin.z].map(Ivl::from);
    let along = |axis: scx_num::vector3d::Vec3| -> Option<Poly> {
        let [ax, ay, az] = [axis.x, axis.y, axis.z].map(Ivl::from);
        points
            .iter()
            .enumerate()
            .map(|(k, &[x, y, z])| {
                let wk = match &w {
                    Some(w) => *w.get(k)?,
                    None => one(),
                };
                Some((x - ox * wk) * ax + (y - oy * wk) * ay + (z - oz * wk) * az)
            })
            .collect()
    };
    Some(UvPiece {
        u: along(f.x().as_vec())?,
        v: along(f.y().as_vec())?,
        w,
    })
}

/// The largest ratio of two of a NURBS pcurve's weights that is composed: `2^(DEPTH - 6)`.
///
/// The ratio caps the work, by experience: it enters no certificate. A weight of degree `p`
/// whose coefficients are `r` apart is at most `1 + p r h` apart over a part of width `h`
/// beside its least one, so it is even there only after about `log2(p r)` halvings. At this
/// ratio they are `DEPTH` less a few; past it a part is likely to run out of halvings before
/// its bound closes, and the search, which reads the pcurve's own points, takes the edge.
/// An even weight alone does not make the bound tight: a Bernstein hull may lie well above
/// its polynomial at any ratio.
///
/// The enclosures too widen with the ratio, about `eps` times it of the points' size (5e-10
/// at this ratio on a net 4 long): an aim finer than that leaves the part to the search
/// after one piece, as [`Node::blur`] decides for any other.
const SPREAD: f64 = (1_u32 << (DEPTH - 6)) as f64;

/// Whether no weight of a NURBS pcurve (each positive, [`NurbsCurve::new`]) is more than
/// [`SPREAD`] times another.
fn evenly_weighted(w: &[f64]) -> bool {
    let (lo, hi) = w
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
    hi <= SPREAD * lo
}

/// The hull of a piece's values over `[0, 1]`: of its coefficients, or of their ratios to
/// the weight's where weighted (`x / w` is a convex combination of them where every
/// weight is positive: Farouki and Rajan 1987); `None` where a weight is not proved
/// positive.
fn hull_over(x: &[Ivl], w: Option<&[Ivl]>) -> Option<(f64, f64)> {
    let Some(w) = w else {
        return Some(hull(x));
    };
    let mut out = (f64::INFINITY, f64::NEG_INFINITY);
    for (&c, &d) in x.iter().zip(w) {
        if !(d.lo > 0.0) {
            return None;
        }
        let r = c / d;
        out = (out.0.min(r.lo), out.1.max(r.hi));
    }
    Some(out)
}

/// `B_i^m(x(t))` for `i` in `0..=m`, from `x`'s Bernstein coefficients; where `x` is
/// weighted by `w`, `W^m B_i^m(x / W) = C(m, i) x^i (W - x)^(m - i)`: every `B_i` of one
/// cell takes the same factor `W^m`, and `W^(m + n)` in all, which the homogeneous ratio
/// `S = sum w Q B B / sum w B B` cancels.
fn basis_of(x: &[Ivl], w: Option<&[Ivl]>, m: usize) -> Option<Vec<Scaled>> {
    let rest: Vec<Ivl> = match w {
        Some(w) => x.iter().zip(w).map(|(&c, &d)| d - c).collect(),
        None => x.iter().map(|&c| one() - c).collect(),
    };
    let powers = |x: &[Ivl]| -> Option<Vec<Scaled>> {
        let x = Scaled::of(x)?;
        let mut out = vec![Scaled::of(&[one()])?];
        for _ in 0..m {
            let next = out.last()?.times(&x)?;
            out.push(next);
        }
        Some(out)
    };
    let (xs, ys) = (powers(x)?, powers(&rest)?);
    (0..=m)
        .map(|i| {
            let mut p = xs.get(i)?.times(ys.get(m - i)?)?;
            let c = binomial(m, i)?;
            for o in p.c.iter_mut().take(p.len) {
                *o = o.times_point(c);
            }
            Some(p)
        })
        .collect()
}

/// The surface's homogeneous Bernstein net over the knot cell `(su, sv)`, `[i][j]` with `i`
/// along `u`: each row's piece over the cell in `v`, then each column's in `u`.
fn cell_net(n: &NurbsSurface<3>, (su, sv): (usize, usize)) -> Option<Vec<Vec<[Ivl; 4]>>> {
    let ends = |k: &[f64], s: usize| Some((Ivl::from(*k.get(s)?), Ivl::from(*k.get(s + 1)?)));
    let (ku, kv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    box_net(n, (su, sv), (ends(ku, su)?, ends(kv, sv)?))
}

/// [`cell_net`]'s polynomial over the box `cu` by `cv` (each its two ends) in place of the knot
/// cell: a part of the cell, or past it (the cell's polynomial continued).
pub(super) fn box_net(
    n: &NurbsSurface<3>,
    (su, sv): (usize, usize),
    (cu, cv): ((Ivl, Ivl), (Ivl, Ivl)),
) -> Option<Vec<Vec<[Ivl; 4]>>> {
    let (m, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let (ku, kv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let (pts, ws, wp) = (n.points(), n.weights(), n.weighted_points());
    let point = |i: usize, j: usize| -> Option<[f64; 4]> {
        let w = ws.map_or(Some(1.0), |w| w.get(i, j).copied())?;
        let [x, y, z] = match wp {
            Some(h) => *h.get(i, j)?,
            None => *pts.get(i, j)?,
        };
        Some([x, y, z, w])
    };
    let first = su.checked_sub(m)?;
    let mut by_row: Vec<Vec<[Ivl; 4]>> = Vec::with_capacity(m + 1);
    for i in first..=su {
        by_row.push(span_piece(kv, q, sv, |j| point(i, j), cv)?);
    }
    let mut net: Vec<Vec<[Ivl; 4]>> = vec![Vec::with_capacity(q + 1); m + 1];
    for j in 0..=q {
        let column: Vec<[Ivl; 4]> = by_row
            .iter()
            .map(|r| r.get(j).copied())
            .collect::<Option<_>>()?;
        let knots = ku.get(first..=su + m + 1)?;
        for (i, x) in piece(knots, m, m, &column, cu)?.into_iter().enumerate() {
            net.get_mut(i)?.push(x);
        }
    }
    Some(net)
}

/// The middle of two values.
fn middle(a: Ivl, b: Ivl) -> Ivl {
    (a + b).times_point(0.5)
}

/// The Bernstein coefficients of a polynomial over the two parts of its piece, by
/// de Casteljau's algorithm: `mix` is the value between two at the cut.
fn parted<const K: usize>(
    c: &[[Ivl; K]],
    mix: &impl Fn(Ivl, Ivl) -> Ivl,
) -> (Vec<[Ivl; K]>, Vec<[Ivl; K]>) {
    let mut d = c.to_vec();
    let mut left = Vec::with_capacity(d.len());
    for done in 0..d.len() {
        left.extend(d.first().copied());
        let mut prev: Option<&mut [Ivl; K]> = None;
        for x in d.iter_mut().take(c.len() - done) {
            if let Some(p) = prev {
                for (a, &b) in p.iter_mut().zip(x.iter()) {
                    *a = mix(*a, b);
                }
            }
            prev = Some(x);
        }
    }
    (left, d)
}

/// The Bernstein coefficients over `x` in `[a, b]` of `sum_k c_k x^k`: the blossom, the
/// `k`-th elementary symmetric function of the arguments over `C(n, k)` for `x^k`.
fn from_powers(c: &[[Ivl; 3]], (a, b): (Ivl, Ivl)) -> Option<Vec<[Ivl; 3]>> {
    let n = c.len().checked_sub(1)?;
    (0..=n)
        .map(|j| {
            let mut e = vec![Ivl::from(0.0); n + 1];
            *e.first_mut()? = one();
            for i in 0..n {
                let x = if i < n - j { a } else { b };
                symmetric(&mut e, x, |p, q| p + q, |p, q| p * q);
            }
            let mut out = [Ivl::from(0.0); 3];
            for (k, (&ek, ck)) in e.iter().zip(c).enumerate() {
                let f = ek / Ivl::from(binomial(n, k)?);
                for (o, &x) in out.iter_mut().zip(ck) {
                    *o = *o + x * f;
                }
            }
            Some(out)
        })
        .collect()
}

/// The elementary symmetric functions `e_0, e_1, ..` of some arguments with one more, `x`.
fn symmetric<T: Copy>(e: &mut [T], x: T, add: impl Fn(T, T) -> T, mul: impl Fn(T, T) -> T) {
    let mut below = None;
    for v in e.iter_mut() {
        let was = *v;
        if let Some(b) = below {
            *v = add(was, mul(x, b));
        }
        below = Some(was);
    }
}

/// The edge's curve over a piece by its Bernstein coefficients there.
struct CurvePiece {
    /// The points, times their weights where there are any.
    points: Vec<[Ivl; 3]>,
    /// The weights' coefficients (one without).
    weights: Option<Vec<Ivl>>,
    /// The curve is within this of the polynomial.
    off: f64,
}

/// The edge's curve over the piece between the parameters `a` and `b` (each a double or the
/// middle of two, enclosed); `None` for a rational curve across a knot, or another kind.
fn curve_piece(curve: &Curve, (a, b): (Ivl, Ivl)) -> Option<CurvePiece> {
    let exact = |points| CurvePiece {
        points,
        weights: None,
        off: 0.0,
    };
    match curve {
        Curve::Line(l) => Some(exact(
            [a, b]
                .map(|t| l.point_over(t))
                .map(|p| [p.x, p.y, p.z])
                .to_vec(),
        )),
        Curve::Circle(_) | Curve::Ellipse(_) => turned(curve, (a, b)),
        Curve::Nurbs(n) => {
            let (p, knots) = (n.degree(), n.knots());
            let (s, e) = spans(knots, p, a.lo, b.hi)?;
            let (points, weights) = (n.points(), n.weights());
            let (Some(h), Some(w)) = (n.weighted_points(), weights) else {
                if s < e {
                    return across(n, curve, (s, e), (a, b));
                }
                return Some(exact(span_piece(
                    knots,
                    p,
                    s,
                    |i| points.get(i).copied(),
                    (a, b),
                )?));
            };
            if s < e {
                return None;
            }
            let at = |i: usize| {
                let &[x, y, z] = h.get(i)?;
                Some([x, y, z, *w.get(i)?])
            };
            let c = span_piece(knots, p, s, at, (a, b))?;
            Some(CurvePiece {
                points: c.iter().map(|&[x, y, z, _]| [x, y, z]).collect(),
                weights: Some(c.iter().map(|&[.., w]| w).collect()),
                off: 0.0,
            })
        }
        _ => None,
    }
}

/// A circle or an ellipse over `[a, b]` as its Taylor polynomial of degree five about a
/// double `m` near the middle: `C = O + A cos t + B sin t` has `C^(k+4) = C^(k)` from the
/// first on and `C^(3) = -C'`, and `|C^(6)| = |C' sin + C'' cos| <= sqrt(|C'(m)|^2 +
/// |C''(m)|^2)`, so it is within that times `h^6 / 720`, `h` the farther end from `m`.
fn turned(curve: &Curve, (a, b): (Ivl, Ivl)) -> Option<CurvePiece> {
    let m = 0.5 * a.lo + 0.5 * b.hi;
    let jet = curve.jet_over::<Ivl, 2>(Ivl::from(m), Approach::Above);
    let [d1, d2] = jet.d.map(|d| [d.x, d.y, d.z]);
    let minus = |d: [Ivl; 3]| d.map(|x| Ivl::from(0.0) - x);
    let mut f = 1.0;
    let mut powers = vec![[jet.point.x, jet.point.y, jet.point.z]];
    for (d, k) in [d1, d2, minus(d1), minus(d2), d1]
        .into_iter()
        .zip([1.0, 2.0, 3.0, 4.0, 5.0])
    {
        f *= k;
        powers.push(d.map(|x| x / Ivl::from(f)));
    }
    let x = (a - Ivl::from(m), b - Ivl::from(m));
    let h = Ivl::from(x.0.mag().max(x.1.mag()));
    let (h2, r) = (h * h, norm(d1).mag());
    let top = norm([Ivl::from(r), Ivl::from(norm(d2).mag()), Ivl::from(0.0)]);
    Some(CurvePiece {
        points: from_powers(&powers, x)?,
        weights: None,
        off: (top * h2 * h2 * h2 / Ivl::from(720.0)).hi,
    })
}

/// The degree of the polynomial a spline is read as across its knots.
const READ: usize = 3;

/// A polynomial NURBS curve over `[a, b]` across the knots between its spans `s` and `e`: a
/// polynomial `q` of degree `d <= 3` near it, and the distance between them ([`apart`]).
fn across(
    n: &NurbsCurve<3>,
    curve: &Curve,
    (s, e): (usize, usize),
    (a, b): (Ivl, Ivl),
) -> Option<CurvePiece> {
    let d = n.degree().min(READ);
    let (m, h) = (0.5 * a.lo + 0.5 * b.hi, 0.5 * (b.hi - a.lo));
    if !(h > 0.0) {
        return None;
    }
    let c = interpolant(curve, (m, h), d)?;
    let (off, rounding) = apart(n, (s, e), (m, h), &c)?;
    let x = |t: Ivl| (t - Ivl::from(m)) / Ivl::from(h);
    let c: Vec<[Ivl; 3]> = c.iter().map(|v| v.map(Ivl::from)).collect();
    Some(CurvePiece {
        points: from_powers(&c, (x(a), x(b)))?,
        weights: None,
        off: round_up(off + rounding),
    })
}

/// How far a polynomial NURBS curve is from `q = sum_k c_k x^k`, `x = (t - m) / h`, over its
/// spans `s` to `e`: at most the sum of the two lengths, the second for the rounding of the
/// first.
///
/// `q` is the interpolant at the piece's `d + 1` Chebyshev points, but any would do: a
/// polynomial of degree at most the curve's is in the curve's own spline space, its control
/// points there its blossom at the knots, `Q_i = q(t_(i+1), .., t_(i+p))` (Ramshaw 1989). The
/// difference of the curve and `q` is then the spline of the control points' differences, and
/// over the spans at most the largest among those they read.
///
/// **The rounding.** The doubles `c_k`, `m` and `h` are `q` as they are, so only the
/// differences are rounded: the point's coordinate less the sum over `k` of `c_k` times
/// `e_k(x_(i+1), .., x_(i+p)) / C(p, k)`. A product of `k` of the `x` passes at most `2 k`
/// roundings in them, `k` in the products and `p` in the sums of `e_k`, two in the factor,
/// one by `c_k` and `d + 1` in the sum over `k`. So each coordinate is within
/// `gamma(4 d + p + 4)` times the sum of the terms' sizes, `|P_i| + sum_k |c_k| X^k` with `X`
/// the largest `|x|`; the four more are for those sizes' own rounding.
fn apart(
    n: &NurbsCurve<3>,
    (s, e): (usize, usize),
    (m, h): (f64, f64),
    c: &[[f64; 3]],
) -> Option<(f64, f64)> {
    let p = n.degree();
    let over = (0..c.len())
        .map(|k| Some(1.0 / binomial(p, k)?))
        .collect::<Option<Vec<f64>>>()?;
    let x: Vec<f64> = n
        .knots()
        .get((s + 1).checked_sub(p)?..=e + p)?
        .iter()
        .map(|&k| (k - m) / h)
        .collect();
    let (mut off, mut most) = (0.0_f64, 0.0_f64);
    for (q, args) in n
        .points()
        .get(s.checked_sub(p)?..=e)?
        .iter()
        .zip(x.windows(p))
    {
        let mut sym = [1.0, 0.0, 0.0, 0.0];
        let mut far = 0.0_f64;
        for &x in args {
            symmetric(&mut sym, x, |p, q| p + q, |p, q| p * q);
            far = far.max(x.abs());
        }
        let mut apart = *q;
        let mut size = q.map(f64::abs);
        let mut power = 1.0;
        for ((ck, &ek), &ok) in c.iter().zip(&sym).zip(&over) {
            let f = ek * ok;
            for ((o, z), &v) in apart.iter_mut().zip(&mut size).zip(ck) {
                *o -= v * f;
                *z += v.abs() * power;
            }
            power *= far;
        }
        let [x, y, z] = apart;
        let sq = x * x + y * y + z * z;
        let [x, y, z] = size;
        let size = x + y + z;
        // `max` would drop a NaN.
        if !(sq.is_finite() && size.is_finite()) {
            return None;
        }
        off = off.max(sq);
        most = most.max(size);
    }
    let off = off.sqrt();
    let rounding = gamma(4 * READ + p + 8) * most + gamma(8) * off + UNDERFLOW;
    Some((off, rounding))
}

/// Above what a length from squares below the normal doubles can lose.
const UNDERFLOW: f64 = 1e-150;

/// The powers' coefficients in `x = (t - m) / h` of the polynomial of degree `d` through the
/// curve's points at the `d + 1` Chebyshev points of `[-1, 1]`, in doubles.
fn interpolant(curve: &Curve, (m, h): (f64, f64), d: usize) -> Option<Vec<[f64; 3]>> {
    let x: &[f64] = match d {
        1 => &[-FRAC_1_SQRT_2, FRAC_1_SQRT_2],
        2 => &[-0.866_025_403_784_438_6, 0.0, 0.866_025_403_784_438_6],
        _ => &[
            -0.923_879_532_511_286_7,
            -0.382_683_432_365_089_8,
            0.382_683_432_365_089_8,
            0.923_879_532_511_286_7,
        ],
    };
    // Newton's divided differences, then Horner's scheme into powers.
    let mut f: Vec<[f64; 3]> = x
        .iter()
        .map(|x| curve.point(m + h * x).to_array())
        .collect();
    for r in 1..=d {
        for i in (r..=d).rev() {
            let (below, w) = (*f.get(i - 1)?, x.get(i)? - x.get(i - r)?);
            for (o, b) in f.get_mut(i)?.iter_mut().zip(below) {
                *o = (*o - b) / w;
            }
        }
    }
    let mut c = vec![[0.0; 3]; d + 1];
    for (fi, xi) in f.iter().zip(x).rev() {
        let mut below = *fi;
        for v in &mut c {
            for (o, b) in v.iter_mut().zip(&mut below) {
                let was = *o;
                *o = *b - xi * was;
                *b = was;
            }
        }
    }
    Some(c)
}

/// One direction of a surface's knot cell: its span, the whole periods it is moved by, and
/// whether the surface stops being its polynomial below and above it (an end cell is
/// continued past the domain of a direction without a period).
#[derive(Clone, Copy)]
struct Cell {
    span: usize,
    shift: Ivl,
    below: bool,
    above: bool,
}

/// The cells along `axis` that values in `[lo, hi]` lie in; `None` for more than [`CELLS`],
/// or a range as wide as the period.
///
/// `kept` is the domain where the pcurve's values keep to it (a fitted seam is on the cut to
/// the rounding of a parameter, [`super::nurbs::kept_in`]): the end cell on its side is then
/// continued by that rounding, and the surface is not taken round to the other side.
fn cells(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    (lo, hi): (f64, f64),
    kept: Option<Ivl>,
) -> Option<Vec<Cell>> {
    if !(lo.is_finite() && hi.is_finite()) {
        return None;
    }
    let (da, db) = n.knot_vector(axis).ends();
    let mut out = Vec::new();
    let Some(period) = n
        .period(axis)
        .filter(|_| kept.is_none() && !(da <= lo && hi <= db))
    else {
        cells_at(n, axis, (lo, hi), None, &mut out)?;
        return Some(out);
    };
    if !(hi - lo < period) {
        return None;
    }
    // The whole periods that bring the range into the domain, one more on either side for
    // the rounding.
    let first = ((lo - da) / period).floor() - 1.0;
    for i in 0..4_u8 {
        let shift = Ivl::from(first + f64::from(i)).mul_ulp(Ivl::from(period));
        let t = Ivl::new(lo, hi).sub_ulp(shift);
        if t.hi >= da && t.lo <= db {
            cells_at(n, axis, (t.lo, t.hi), Some(shift), &mut out)?;
        }
    }
    (!out.is_empty()).then_some(out)
}

/// As [`cells`], of one copy of the domain: all of a direction (`shift` `None`), its end
/// cells continued, or one period's, each cell ending at its knots.
fn cells_at(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    (lo, hi): (f64, f64),
    shift: Option<Ivl>,
    out: &mut Vec<Cell>,
) -> Option<()> {
    let (knots, p) = (n.knots(axis), n.degree(axis));
    let (da, db) = n.knot_vector(axis).ends();
    let last = knots.len().checked_sub(p + 2)?;
    // Every span whose closed cell meets the range; where the range has a width, a cell it
    // meets at one end alone is left to its neighbour.
    let wide = lo < hi;
    let from = knots
        .partition_point(|&k| if wide { k <= lo } else { k < lo })
        .saturating_sub(1)
        .clamp(p, last);
    for s in from..=last {
        let (&a, &b) = (knots.get(s)?, knots.get(s + 1)?);
        if !(a < b) {
            continue;
        }
        let (below, above) = (shift.is_some() || a > da, shift.is_some() || b < db);
        if below && (hi < a || (wide && hi <= a)) {
            break;
        }
        if above && (b < lo || (wide && b <= lo)) {
            continue;
        }
        if out.len() == CELLS {
            return None;
        }
        out.push(Cell {
            span: s,
            shift: shift.unwrap_or_default(),
            below,
            above,
        });
    }
    Some(())
}

/// A part of a piece on one cell of the surface.
struct Node {
    /// A bound of the gap over the part, where the pcurve is in the cell.
    upper: f64,
    /// How much of `upper` may be the enclosures' width, which halving does not take away.
    blur: f64,
    /// The part's ends.
    ends: (Ivl, Ivl),
    /// `S(p(t))` by the cell's polynomial: homogeneous Bernstein coefficients over the part.
    surface: Vec<[Ivl; 4]>,
    /// The pcurve in the cell's `[0, 1]^2`, where its hull leaves it on a side at which the
    /// surface is another polynomial.
    uv: Option<Vec<[Ivl; 3]>>,
    /// Whether `uv` is weighted (its third coordinate the weight), else the weight is 1.
    weighted: bool,
    /// Those sides, below and above in each direction.
    sides: [(bool, bool); 2],
    depth: u32,
}

impl PartialEq for Node {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Node {}
impl PartialOrd for Node {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Node {
    /// The larger bound first, then the earlier part: deterministic.
    fn cmp(&self, o: &Self) -> Ordering {
        self.upper
            .total_cmp(&o.upper)
            .then_with(|| o.ends.0.lo.total_cmp(&self.ends.0.lo))
    }
}

impl Node {
    /// Whether the part's pcurve is proved outside the cell, and else whether each of its
    /// ends is proved inside.
    fn place(&self) -> Option<[bool; 2]> {
        let mut inside = [true; 2];
        let Some(uv) = &self.uv else {
            return Some(inside);
        };
        for (k, &(below, above)) in self.sides.iter().enumerate() {
            let x = column(uv, k).unwrap_or_default();
            // A weighted pcurve's values by its ratios ([`hull_over`]): where a weight is not
            // proved positive, no side is proved, as for an end outside.
            let x = if self.weighted {
                let w = column(uv, 2).unwrap_or_default();
                let ratios: Option<Poly> = x
                    .iter()
                    .zip(&w)
                    .map(|(&c, &d)| (d.lo > 0.0).then(|| c / d))
                    .collect();
                let Some(r) = ratios else {
                    return Some([false; 2]);
                };
                r
            } else {
                x
            };
            let (lo, hi) = hull(&x);
            if (below && hi < 0.0) || (above && lo > 1.0) {
                return None;
            }
            for (i, e) in inside.iter_mut().zip([x.first(), x.last()]) {
                *i &= e.is_some_and(|e| (!below || e.lo >= 0.0) && (!above || e.hi <= 1.0));
            }
        }
        Some(inside)
    }

    /// Sets the bound of the gap over the part, the surface within `pad` of its net, and
    /// gives the largest lower bound at its ends; `None` where the pcurve misses the cell,
    /// and an infinite bound where the weights are not proved positive. `Err` where the
    /// curve has no polynomial here.
    fn judge(&mut self, curve: &Curve, pad: f64) -> Result<Option<f64>, NoForm> {
        let Some(inside) = self.place() else {
            return Ok(None);
        };
        let c = curve_piece(curve, self.ends).ok_or(NoForm)?;
        let d = difference(&self.surface, &c).ok_or(NoForm)?;
        let pad = round_up(pad + c.off);
        let mut lower = 0.0_f64;
        (self.upper, self.blur) = (0.0, 0.0);
        let last = d.len().saturating_sub(1);
        for (k, (v, w)) in d.iter().enumerate() {
            if !(w.lo > 0.0) {
                self.upper = f64::INFINITY;
                return Ok(Some(lower));
            }
            let g = norm(*v) / *w;
            self.upper = self.upper.max(g.mag());
            self.blur = self.blur.max(g.hi - g.lo);
            let [first, end] = inside;
            if (k == 0 && first) || (k == last && end) {
                lower = lower.max(round_down(g.lo - pad));
            }
        }
        self.upper = round_up(self.upper + pad);
        if self.upper.is_nan() {
            self.upper = f64::INFINITY;
        }
        Ok(Some(lower))
    }

    /// The part cut in two, not yet judged: at the edge's knot nearest the middle where
    /// there is one inside, else at the middle. A part smaller than the spans beside a knot
    /// is no nearer one polynomial for being halved, and is one on each side of the knot.
    fn cut(self, curve: &Curve) -> [Self; 2] {
        let (a, b) = self.ends;
        match knot_between(curve, self.ends) {
            Some(k) => {
                let k = Ivl::from(k);
                let (x, y) = ((b - k) / (b - a), (k - a) / (b - a));
                self.cut_at(k, &|p, q| p * x + q * y)
            }
            None => self.cut_at(middle(a, b), &middle),
        }
    }

    /// The part cut at `m`, where the value between two is their `mix`.
    fn cut_at(self, m: Ivl, mix: &impl Fn(Ivl, Ivl) -> Ivl) -> [Self; 2] {
        let (sa, sb) = parted(&self.surface, mix);
        let (ua, ub) = match self.uv.as_deref().map(|uv| parted(uv, mix)) {
            Some((a, b)) => (Some(a), Some(b)),
            None => (None, None),
        };
        let half = |ends, surface, uv| Self {
            upper: f64::INFINITY,
            blur: 0.0,
            ends,
            surface,
            uv,
            weighted: self.weighted,
            sides: self.sides,
            depth: self.depth + 1,
        };
        [
            half((self.ends.0, m), sa, ua),
            half((m, self.ends.1), sb, ub),
        ]
    }
}

/// The edge's curve has no polynomial over a part.
struct NoForm;

/// `S_w c - C_w W` and `W c` in the scaled Bernstein form of the sum of the two degrees.
fn difference(surface: &[[Ivl; 4]], c: &CurvePiece) -> Option<Vec<([Ivl; 3], Ivl)>> {
    let (ns, nc) = (
        surface.len().checked_sub(1)?,
        c.points.len().checked_sub(1)?,
    );
    let binomials = |n: usize| -> Option<Vec<f64>> { (0..=n).map(|k| binomial(n, k)).collect() };
    let (bs, bc) = (binomials(ns)?, binomials(nc)?);
    // The curve's terms once, scaled.
    let terms: Vec<([Ivl; 3], Ivl)> = match &c.weights {
        Some(w) => c.points.iter().zip(w).map(|(p, &w)| (*p, w)).collect(),
        None => c.points.iter().map(|p| (*p, one())).collect(),
    };
    let terms: Vec<([Ivl; 3], Ivl)> = terms
        .iter()
        .zip(&bc)
        .map(|((p, w), &b)| (p.map(|x| x.times_point(b)), w.times_point(b)))
        .collect();
    let zero = Ivl::from(0.0);
    let mut out = vec![([zero; 3], zero); ns + nc + 1];
    for (i, (s, &b)) in surface.iter().zip(&bs).enumerate() {
        let [x, y, z, w] = s.map(|x| x.times_point(b));
        for ((v, d), (p, cw)) in out.get_mut(i..)?.iter_mut().zip(&terms) {
            for ((o, s), &c) in v.iter_mut().zip([x, y, z]).zip(p) {
                *o = *o + (s * *cw - w * c);
            }
            *d = *d + w * *cw;
        }
    }
    Some(out)
}

/// What [`PcurveOnCells::gap`] found: the bracket over the pieces in closed form, and the
/// parts of the edge that are not.
pub(super) struct Closed {
    pub(super) bracket: Bracket,
    pub(super) left: Vec<[f64; 2]>,
}

/// The gap of the search's `PcurveOnNurbs`, piece by piece of the pcurve in closed form.
pub(super) struct PcurveOnCells<'a>(pub(super) &'a PcurveOnNurbs<'a>);

/// The homogeneous Bernstein nets of the cells met so far.
pub(super) type Nets = BTreeMap<(usize, usize), Vec<Vec<[Ivl; 4]>>>;

impl PcurveOnCells<'_> {
    /// Whether the edge has a closed form at all: the curve a line, a circle, an ellipse or a
    /// NURBS curve, the pcurve a line, a NURBS curve whose weights are within [`SPREAD`]
    /// of each other or a plane's chart of a line or a NURBS curve ([`on_plane`]), and the difference of no
    /// more than degree [`MOST`]. Asked once an edge, so an edge of any other kind builds no
    /// piece only to drop it.
    pub(super) fn composes(&self) -> bool {
        let curve = match self.0.curve {
            Curve::Line(_) => 1,
            Curve::Circle(_) | Curve::Ellipse(_) => 5,
            Curve::Nurbs(n) => n.degree(),
            _ => return false,
        };
        let pcurve = match self.0.pcurve {
            Curve2::Line(_) => 1,
            Curve2::Nurbs(n) if n.weights().is_none_or(evenly_weighted) => n.degree(),
            // A plane's chart of a curve: of the curve's degree, rational where it is.
            Curve2::OnChart(o) => match on_plane(o) {
                Some(Curve::Line(_)) => 1,
                Some(Curve::Nurbs(n)) => n.degree(),
                _ => return false,
            },
            _ => return false,
        };
        let surface = self.0.n.degree(ParamAxis::U) + self.0.n.degree(ParamAxis::V);
        pcurve * surface + curve <= MOST
    }

    /// The largest gap over the pieces between consecutive `cuts`, to `aim`: cut at every
    /// knot of the pcurve, and of the curve where it is rational or not C1. A unit of the
    /// budget for each piece built and each halving. One cut alone has no piece: nothing is
    /// bounded there ([`Short::Precision`]), and a single parameter is the search's to read.
    pub(super) fn gap(
        &self,
        cuts: &[f64],
        aim: Aim,
        nets: &mut Nets,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Closed, (Bracket, Short)> {
        let pad = self.0.net.map_or(0.0, |p| p.bound);
        let mut out = Closed {
            bracket: Bracket {
                lower: 0.0,
                upper: 0.0,
            },
            left: Vec::new(),
        };
        let mut heap = BinaryHeap::new();
        let mut todo: Vec<(f64, f64, u32)> = cuts
            .iter()
            .zip(cuts.iter().skip(1))
            .rev()
            .map(|(&a, &b)| (a, b, 0))
            .collect();
        let unbounded = |lower| Bracket {
            lower,
            upper: f64::INFINITY,
        };
        if todo.is_empty() {
            return Err((unbounded(0.0), Short::Precision));
        }
        let mut built = 1;
        while let Some((a, b, depth)) = todo.pop() {
            let short = |why| (unbounded(out.bracket.lower), why);
            stop.check().map_err(|_| short(Short::Stopped))?;
            budget.charge(1).map_err(|e| short(Short::Exhausted(e)))?;
            built += 1;
            if let Some(lower) = self.build((a, b), pad, nets, &mut heap) {
                out.bracket.lower = out.bracket.lower.max(lower);
                continue;
            }
            let m = a + (b - a) / 2.0;
            if depth < CUTS && a < m && m < b {
                todo.extend([(m, b, depth + 1), (a, m, depth + 1)]);
            } else {
                out.left.push([a, b]);
            }
        }
        let mut halvings = HALVINGS * built;
        let mut spare = built;
        loop {
            let top = heap.peek().map_or(0.0, |x: &Node| x.upper);
            out.bracket.upper = top.max(out.bracket.lower);
            // Part of the edge without a bound is cut further even where the aim is met by a
            // lower bound: the caller may go on with the upper one.
            let met = out.bracket.upper.is_finite() && aim.met(out.bracket);
            // A bound under the allowance is recorded as it is, so it is narrowed a little more,
            // where the budget has the two units a halving takes. What is met stays met:
            // whatever stops the narrowing gives the bracket found.
            let narrow = spare > 0
                && budget.remaining() >= 2
                && out.left.is_empty()
                && aim.loose(out.bracket);
            if met && !narrow {
                return Ok(out);
            }
            let Some(node) = heap.pop() else {
                return Ok(out);
            };
            // Where half of what is open is the enclosure's width, halving will not close it.
            let blurred = 2.0 * node.blur > node.upper - out.bracket.lower;
            if blurred || node.depth >= DEPTH || halvings == 0 {
                if met {
                    return Ok(out);
                }
                out.left.push(part(&node, cuts));
                continue;
            }
            halvings -= 1;
            spare -= u64::from(met);
            // What went to the search has no bound here.
            let now = if out.left.is_empty() {
                out.bracket
            } else {
                unbounded(out.bracket.lower)
            };
            // An end beside a cell's line is proved in no cell, and gives no lower bound: the
            // gap at the part's middle is read on the surface itself.
            if node.place().is_some_and(|[a, b]| !a && !b) {
                let [a, b] = part(&node, cuts);
                let (at, _) = self
                    .0
                    .at(a + (b - a) / 2.0, budget, stop)
                    .map_err(|w| (now, w))?;
                out.bracket.lower = out.bracket.lower.max(at.lower);
            }
            stop.check().map_err(|_| (now, Short::Stopped))?;
            budget.charge(1).map_err(|e| (now, Short::Exhausted(e)))?;
            let was = node.upper;
            for mut half in node.cut(self.0.curve) {
                match half.judge(self.0.curve, pad) {
                    Ok(None) => {}
                    Ok(Some(lower)) => {
                        half.upper = half.upper.min(was);
                        out.bracket.lower = out.bracket.lower.max(lower);
                        heap.push(half);
                    }
                    Err(NoForm) if met => return Ok(out),
                    Err(NoForm) => out.left.push(part(&half, cuts)),
                }
            }
        }
    }

    /// Judges the piece `[a, b]` on every cell its pcurve meets, pushes its parts, and gives
    /// the largest lower bound at its ends; `None` where it is not composed, nothing pushed.
    fn build(
        &self,
        ab: (f64, f64),
        pad: f64,
        nets: &mut Nets,
        heap: &mut BinaryHeap<Node>,
    ) -> Option<f64> {
        let image = Image {
            n: self.0.n,
            pcurve: self.0.pcurve,
            kept: self.0.kept,
            net: self.0.net,
        };
        let mut lower = 0.0_f64;
        let parts = image.pieces(ab, nets, |node| {
            let at = node.judge(self.0.curve, pad).ok()?;
            if let Some(at) = at {
                lower = lower.max(at);
            }
            Some(at.is_some())
        })?;
        heap.extend(parts);
        Some(lower)
    }
}

/// A trim on its net, independent of the curve or second image it is measured against.
struct Image<'a> {
    n: &'a NurbsSurface<3>,
    pcurve: &'a Curve2,
    kept: [Option<Ivl>; 2],
    net: Option<super::nurbs::NetPad>,
}

impl Image<'_> {
    /// The homogeneous image over every cell that may contain a point of the trim.
    fn pieces(
        &self,
        ab: (f64, f64),
        nets: &mut Nets,
        mut keep: impl FnMut(&mut Node) -> Option<bool>,
    ) -> Option<Vec<Node>> {
        let UvPiece { u, v, w } = pcurve_piece(self.pcurve, ab)?;
        let w = w.as_deref();
        let (hu, hv) = (hull_over(&u, w)?, hull_over(&v, w)?);
        let [ku, kv] = self.kept;
        if self.net.is_some_and(|p| {
            let on = |(lo, hi), kept| kept_to(Ivl::new(lo, hi), kept);
            !p.holds(on(hu, ku), on(hv, kv))
        }) {
            return None;
        }
        let us = cells(self.n, ParamAxis::U, hu, ku)?;
        let vs = cells(self.n, ParamAxis::V, hv, kv)?;
        if us.len() * vs.len() > CELLS {
            return None;
        }
        let (m, q) = (self.n.degree(ParamAxis::U), self.n.degree(ParamAxis::V));
        let along = |x: &[Ivl], axis: ParamAxis, cells: &[Cell], degree: usize| {
            cells
                .iter()
                .map(|c| {
                    let x = self.in_cell(x, w, axis, c)?;
                    let basis = basis_of(&x, w, degree)?;
                    Some((*c, x, basis))
                })
                .collect::<Option<Vec<_>>>()
        };
        let us = along(&u, ParamAxis::U, &us, m)?;
        let vs = along(&v, ParamAxis::V, &vs, q)?;
        let mut parts = Vec::with_capacity(us.len() * vs.len());
        for (cu, lu, bu) in &us {
            for (cv, lv, bv) in &vs {
                let net = net_of(nets, self.n, (cu.span, cv.span))?;
                let sides = [(cu.below, cu.above), (cv.below, cv.above)];
                let leaves = [lu, lv].into_iter().zip(sides).any(|(x, (below, above))| {
                    let Some((lo, hi)) = hull_over(x, w) else {
                        return true;
                    };
                    (below && !(lo >= 0.0)) || (above && !(hi <= 1.0))
                });
                let mut node = Node {
                    upper: f64::INFINITY,
                    blur: 0.0,
                    ends: (Ivl::from(ab.0), Ivl::from(ab.1)),
                    surface: composed(net, bu, bv)?,
                    uv: leaves.then(|| {
                        let wk = |k: usize| w.and_then(|w| w.get(k).copied()).unwrap_or_else(one);
                        lu.iter()
                            .zip(lv)
                            .enumerate()
                            .map(|(k, (&x, &y))| [x, y, wk(k)])
                            .collect()
                    }),
                    weighted: w.is_some(),
                    sides,
                    depth: 0,
                };
                if keep(&mut node)? {
                    parts.push(node);
                }
            }
        }
        Some(parts)
    }

    /// Values along `axis` mapped so that the cell is `[0, 1]`; weighted by `wt` where
    /// given, `(x - (shift + lo) W) / (hi - lo)`, the weight kept.
    fn in_cell(&self, x: &[Ivl], wt: Option<&[Ivl]>, axis: ParamAxis, c: &Cell) -> Option<Poly> {
        let knots = self.n.knots(axis);
        let (lo, hi) = (
            Ivl::from(*knots.get(c.span)?),
            Ivl::from(*knots.get(c.span + 1)?),
        );
        let w = hi - lo;
        let Some(wt) = wt else {
            return Some(x.iter().map(|&t| (t.sub_ulp(c.shift) - lo) / w).collect());
        };
        let at = c.shift + lo;
        x.iter()
            .zip(wt)
            .map(|(&t, &d)| Some((t - at * d) / w))
            .collect()
    }
}

/// The part of the edge a node covers, in doubles around its ends.
fn part(node: &Node, cuts: &[f64]) -> [f64; 2] {
    let (lo, hi) = (cuts.first(), cuts.last());
    [
        node.ends.0.lo.max(lo.copied().unwrap_or(f64::NEG_INFINITY)),
        node.ends.1.hi.min(hi.copied().unwrap_or(f64::INFINITY)),
    ]
}

/// The cell's net, built when first met.
fn net_of<'a>(
    nets: &'a mut Nets,
    n: &NurbsSurface<3>,
    cell: (usize, usize),
) -> Option<&'a [Vec<[Ivl; 4]>]> {
    Some(match nets.entry(cell) {
        Entry::Occupied(e) => e.into_mut(),
        Entry::Vacant(e) => e.insert(cell_net(n, cell)?),
    })
}

/// `S(p(t)) = sum_i B_i(s) sum_j Q_ij B_j(r)` by its homogeneous Bernstein coefficients. The
/// `B_i` are of one degree and the `B_j` of one, so every sum is of one degree.
fn composed(net: &[Vec<[Ivl; 4]>], bu: &[Scaled], bv: &[Scaled]) -> Option<Vec<[Ivl; 4]>> {
    let (iu, jv) = (bu.first()?.len, bv.first()?.len);
    let mut s = [Scaled::zero(iu + jv - 1)?; 4];
    for (bi, row) in bu.iter().zip(net) {
        for (c, out) in s.iter_mut().enumerate() {
            let mut inner = Scaled::zero(jv)?;
            for (bj, x) in bv.iter().zip(row) {
                inner.add_times(bj, *x.get(c)?)?;
            }
            out.add_times(&bi.times(&inner)?, one())?;
        }
    }
    let degree = iu + jv - 2;
    let [x, y, z, w] = &s;
    (x.coeffs().iter().zip(y.coeffs()))
        .zip(z.coeffs().iter().zip(w.coeffs()))
        .enumerate()
        .map(|(k, ((&x, &y), (&z, &w)))| {
            let b = Ivl::from(binomial(degree, k)?);
            Some([x / b, y / b, z / b, w / b])
        })
        .collect()
}

/// A certified upper bound in mm on the distance between two trim images at
/// matching parameters throughout one piece. Both surfaces must be the actual
/// nets being compared. Split at the trims' knots first. Returns `None` if
/// the piece cannot be bounded this way, including at a periodic cut.
///
/// On each possible pair of knot cells the images are homogeneous Bernstein
/// polynomials. Subtract them *before* taking the norm, as for an edge against
/// one image. With positive denominator coefficients the difference is a convex
/// combination of the coefficient ratios. A cell met only partway through the
/// piece is bounded on the entire piece, one the trim is proved to miss on none.
///
/// The bound is the same to the bit whichever side is given first.
///
/// A trim meets at most [`CELLS`] cells of its net, so composing the two is a
/// bounded piece of work, which the caller pays for with the piece. Each pair of
/// cells past the first is a unit of `budget`, taken before the pair is read.
/// `None` too where that runs out or `stop` is set.
#[must_use]
pub fn pcurve_pair_bound(
    nets: [&NurbsSurface<3>; 2],
    trims: [&Curve2; 2],
    span: (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let (a, b) = span;
    if !(a.is_finite() && b.is_finite() && a < b) {
        return None;
    }
    stop.check().ok()?;
    let mut degree = 0;
    for (n, p) in nets.into_iter().zip(trims) {
        let d = match p {
            Curve2::Line(_) => 1,
            Curve2::Nurbs(c) => c.degree(),
            _ => return None,
        };
        degree += d * (n.degree(ParamAxis::U) + n.degree(ParamAxis::V));
        if degree > MOST_ELSEWHERE
            || [ParamAxis::U, ParamAxis::V]
                .into_iter()
                .any(|axis| n.period(axis).is_some())
        {
            return None;
        }
    }
    let pieces = |n, pcurve| {
        let image = Image {
            n,
            pcurve,
            kept: [None; 2],
            net: None,
        };
        let parts = image.pieces(span, &mut Nets::new(), |node| Some(node.place().is_some()))?;
        (!parts.is_empty()).then_some(parts)
    };
    let [na, nb] = nets;
    let [pa, pb] = trims;
    let (mut left, mut right) = (pieces(na, pa)?, pieces(nb, pb)?);
    // The sums below round by the order of their terms.
    if order(&right, &left).is_lt() {
        core::mem::swap(&mut left, &mut right);
    }
    let mut upper = 0.0_f64;
    let mut first = true;
    for r in right {
        let c = CurvePiece {
            points: r.surface.iter().map(|&[x, y, z, _]| [x, y, z]).collect(),
            weights: Some(column(&r.surface, 3)?),
            off: 0.0,
        };
        for l in &left {
            if !core::mem::take(&mut first) {
                stop.check().ok()?;
                budget.charge(1).ok()?;
            }
            for (v, w) in difference(&l.surface, &c)? {
                if !(w.lo > 0.0) || !w.is_finite() || !v.iter().all(|x| x.is_finite()) {
                    return None;
                }
                let bound = norm(v) / w;
                if !bound.is_finite() {
                    return None;
                }
                upper = upper.max(bound.mag());
            }
        }
    }
    Some(upper)
}

/// An order of two images by their composed coefficients alone.
fn order(a: &[Node], b: &[Node]) -> Ordering {
    let ends = |nodes: &[Node]| {
        let coefficients = nodes.iter().flat_map(|n| n.surface.iter().flatten());
        coefficients.flat_map(|x| [x.lo, x.hi]).collect::<Vec<_>>()
    };
    let (a, b) = (ends(a), ends(b));
    let differ = a.iter().zip(&b).map(|(x, y)| x.total_cmp(y));
    a.len().cmp(&b.len()).then_with(|| {
        differ
            .into_iter()
            .find(|o| o.is_ne())
            .unwrap_or(Ordering::Equal)
    })
}

#[cfg(test)]
mod tests;
