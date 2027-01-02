// Written for solidcorex. Apache-2.0.

//! Stretches of answers of [`Curve::pair_zeros`](crate::Curve::pair_zeros): two curves with
//! a line of answers (parallel stretches, concentric circles in one plane) are answered as
//! the stretch the pin's `RangeOfValues` gives, not by running out of the budget.
//!
//! A pair of ranges the Krawczyk test cannot settle, whose Jacobian may be singular there, is
//! tested as a stretch: one curve's parameter `u` runs over its range, the other's `v` over
//! its range widened by the width of `u`'s (within the same limits as the widening of a
//! small pair). It is a stretch where
//!
//! - the derivative of one equation (the held one) by `v` is of one sign over the box, and
//!   the held equation is of opposite signs at the two ends of `v`'s range all along `u`:
//!   for each `u` it holds at exactly one `v(u)`, and every answer in the box is on that
//!   curve;
//! - the other equation along the curve, `g(u_m, v(u_m)) + (g_u + g_v v′) (u − u_m)` with
//!   `v′ = −h_u / h_v` over the box and `v(u_m)` enclosed by interval Newton, is within the
//!   tolerance times the equation's scale: the lengths of the tangents for `Normal` (so the
//!   tolerance is a length: the gap along a tangent), `|B′|` and `|W| + d` for `AtDistance`,
//!   `|A′||N||B′|` (a sine) and `|along × N|` for `Directed`, `|A′||N|` and `|B′||N|` for
//!   `Tangent` (the gap off each tangent seen along the view), `|N|(r_A + r_B)` and
//!   `|N|²r_A|A′||B′|` for `Pivot`, `r` the distance from the axis (a radius gap, and the
//!   radius times the sine between the tangents' angles to the radii).
//!
//! That bound closes as the square of the box. Where it is too wide, the other equation is
//! bounded to second order, `g(u_m, v(u_m)) + g′(u_m)(u − u_m) + ½ g″ (u − u_m)²`, with the
//! slope `g′` at the middle's enclosed `v` and the second derivative along the curve over the
//! box (`k_uu + 2k_uv v′ + k_vv v′² + k_v v″`, `v″` from the held equation's second
//! derivatives): on a stretch `g′` and `g″` are nought, so this bound closes as the cube of
//! the box and the pieces are about `∛tol` long rather than `√tol`. Pieces that meet are
//! joined, and small unproved pairs touching a stretch are its ends.
//!
//! Within the tolerance is not a line of answers: two curves that cross at a small angle,
//! or touch (`y = x²` and `y = 2x²`), stay within the tolerance of each other over a short
//! run about the meeting. So a pair is no stretch where, following some way, `h = 0` is a
//! curve over the pair (`h_v` of one sign) along which the other equation is proved strictly
//! monotone (`k′ = k_u − k_v h_u / h_v` of one sign: at most one answer, which the Krawczyk
//! test proves once the pair is small enough) or strictly convex or concave (`k″` of one
//! sign: at most two, a touch left to the search as a small unproved pair). On a line of
//! answers `k` is nought along the curve, so `k′` and `k″` are too and their enclosures
//! hold 0: no line is lost. A contact of higher order (`k′` and `k″` both nought at it, as
//! the common normal where two circles touch inside each other) is not told apart this way
//! and is still answered as a short stretch about it.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::vector3d::Point3;

use super::diff::{self, Dual2, derivs3};
use super::{
    POLISH_STEPS, PairEquations, PairZero, Result, Seen, Sys, compared, cross, diameter, dot,
    extents, grouped, holds_zero, ivl3, meet, pt, square_pair, sub, sum_sq, vc,
};

/// The steps an end of a stretch is enclosed in, at most: each at least halves what is left, and
/// a double has 53 bits.
const END_STEPS: usize = 60;

/// A stretch proved in one box.
#[derive(Clone, Copy, Debug)]
pub(super) struct Piece {
    /// Whether `s` runs (and `t` is the function of it), or `t`.
    by_s: bool,
    /// Its ends, `(s, t)`, `from` at the low end of the running parameter.
    from: [f64; 2],
    to: [f64; 2],
    /// The box it lies in, and in which every answer is on it.
    within: [[f64; 2]; 2],
    /// Ranges proved to hold the whole of it: the box, or tighter where its ends are enclosed
    /// ([`stretch`]).
    cover: [[f64; 2]; 2],
    /// The range of each parameter proved to lie on it, where its ends are enclosed: all of the
    /// running one's, and of the other's what lies between the two enclosures.
    sure: [Option<[f64; 2]>; 2],
    /// Whether it is proved to the tolerance asked, not a wider one it was left at.
    exact: bool,
}

/// What [`settle`] is told of the places of the two curves, for the stretches of crossings.
#[derive(Clone, Copy)]
pub(super) struct Places<'a> {
    /// Whether an undecided place is too long to be the end of a stretch.
    pub(super) long: &'a dyn Fn(&PairZero) -> bool,
    /// Whether a range of the first curve (0) or the second is no longer than the rounding.
    pub(super) shut: &'a dyn Fn(usize, [f64; 2]) -> bool,
}

impl Piece {
    /// This, proved to the tolerance asked where `exact`.
    pub(super) const fn left_at(self, exact: bool) -> Self {
        Self { exact, ..self }
    }

    /// The box's range of the parameter that runs, and `z`'s.
    const fn runs(&self, z: &PairZero) -> [[f64; 2]; 2] {
        let [s, t] = self.within;
        let [zs, zt] = z.within;
        if self.by_s {
            [s, [zs.min(), zs.max()]]
        } else {
            [t, [zt.min(), zt.max()]]
        }
    }
}

impl Sys<'_> {
    /// Each equation's scale, enclosed (module docs).
    fn scales(&self, a: &CurveJet<2, Ivl>, b: &CurveJet<2, Ivl>) -> [Ivl; 2] {
        let len = |v: [Ivl; 3]| {
            let r = sum_sq(v).sqrt();
            Ivl::outward_ulp(r.lo, r.hi)
        };
        let (a1, b1) = (len(vc(a.d[0])), len(vc(b.d[0])));
        match self.equations {
            PairEquations::Normal(Seen::Whole) => [a1, b1],
            PairEquations::Normal(Seen::Along(v)) => {
                let n = ivl3(v);
                let nn = dot(n, n);
                [nn.mul_ulp(a1), nn.mul_ulp(b1)]
            }
            PairEquations::AtDistance(d) => {
                [b1, len(sub(pt(a.point), pt(b.point))).add_ulp(Ivl::from(d))]
            }
            PairEquations::Directed { normal, along } => [
                a1.mul_ulp(len(ivl3(normal))).mul_ulp(b1),
                len(ivl3(along.cross(normal))),
            ],
            PairEquations::Tangent { view } => {
                let n = len(ivl3(view));
                [a1.mul_ulp(n), b1.mul_ulp(n)]
            }
            PairEquations::Pivot { view, pivot } => {
                // `|N × R| = |N|·r`, r the distance from the axis.
                let nv = ivl3(view);
                let (n, c) = (len(nv), ivl3(pivot - Point3::ORIGIN));
                let off = |p: Point3<Ivl>| len(cross(sub(pt(p), c), nv));
                let (ra, rb) = (off(a.point), off(b.point));
                [
                    n.mul_ulp(ra.add_ulp(rb)),
                    n.mul_ulp(n).mul_ulp(ra).mul_ulp(a1).mul_ulp(b1),
                ]
            }
            PairEquations::Crossing { view } => {
                let (u, v) = square_pair(view);
                [len(ivl3(u)), len(ivl3(v))]
            }
            PairEquations::Sighted { eye, normal } => {
                // a move of B across the ray turns the cross by |A − E| per unit, of A by
                // |B − E|
                let (u, v) = square_pair(normal);
                let e = ivl3(eye - Point3::ORIGIN);
                let r = len(sub(pt(a.point), e)).add_ulp(len(sub(pt(b.point), e)));
                [r.mul_ulp(len(ivl3(u))), r.mul_ulp(len(ivl3(v)))]
            }
            PairEquations::Turned { point, axis } => {
                let nv = ivl3(axis);
                let (n, c) = (len(nv), ivl3(point - Point3::ORIGIN));
                let off = |p: Point3<Ivl>| len(cross(sub(pt(p), c), nv));
                let (ra, rb) = (off(a.point), off(b.point));
                // |N × R|² = |N|² r²: |N|² (r_A + r_B) per unit of r_A − r_B
                [n, n.mul_ulp(n).mul_ulp(ra.add_ulp(rb))]
            }
        }
    }

    /// The two equations over `ranges` to second order, from jets of the curves.
    fn second(&self, ranges: [[f64; 2]; 2]) -> [Dual2; 2] {
        let [[a0, a1], [b0, b1]] = ranges;
        let [a, b] = self.curves;
        let ja = a.enclose_derivs_over::<3>(Ivl::new(a0, a1));
        let jb = b.enclose_derivs_over::<3>(Ivl::new(b0, b1));
        diff::equations::<Dual2>(self.equations, &derivs3(&ja), &derivs3(&jb))
    }

    /// The second derivative along the curve `h = 0` of the other equation `k` over `ranges`
    /// ([`bend`]).
    fn curvature(&self, ranges: [[f64; 2]; 2], by_s: bool, first: bool) -> Ivl {
        bend(self.second(ranges), by_s, first)
    }

    /// The jets of the two curves over `ranges` (a point where a range is one).
    fn jets(&self, ranges: [[f64; 2]; 2]) -> (CurveJet<2, Ivl>, CurveJet<2, Ivl>) {
        let [[a0, a1], [b0, b1]] = ranges;
        let [a, b] = self.curves;
        (
            a.enclose_derivs_over::<2>(Ivl::new(a0, a1)),
            b.enclose_derivs_over::<2>(Ivl::new(b0, b1)),
        )
    }
}

/// `(held, other)` of a pair: the first first where `first`.
const fn pick(x: [Ivl; 2], first: bool) -> (Ivl, Ivl) {
    let [x0, x1] = x;
    if first { (x0, x1) } else { (x1, x0) }
}

/// The second derivative along the curve `h = 0` of the other equation `k`, `g` the
/// equations to second order, `u` running (`s` where `by_s`) and `h` the first equation
/// where `first`: `k_uu + 2k_uv v′ + k_vv v′² + k_v v″`, with `v′ = −h_u / h_v` and
/// `v″ = −(h_uu + 2h_uv v′ + h_vv v′²) / h_v`.
fn bend(g: [Dual2; 2], by_s: bool, first: bool) -> Ivl {
    let [g0, g1] = g;
    let (h, k) = if first { (g0, g1) } else { (g1, g0) };
    let parts = |g: Dual2| {
        if by_s {
            (g.d.s, g.d.t, g.ss, g.st, g.tt)
        } else {
            (g.d.t, g.d.s, g.tt, g.st, g.ss)
        }
    };
    let (hu, hv, huu, huv, hvv) = parts(h);
    let (_, kv, kuu, kuv, kvv) = parts(k);
    let vp = hu.div_ulp(hv).times_point(-1.0);
    let vp2 = vp.square_ulp();
    let vpp = huu
        .add_ulp(huv.mul_ulp(vp).times_point(2.0))
        .add_ulp(hvv.mul_ulp(vp2))
        .div_ulp(hv)
        .times_point(-1.0);
    kuu.add_ulp(kuv.mul_ulp(vp).times_point(2.0))
        .add_ulp(kvv.mul_ulp(vp2))
        .add_ulp(kv.mul_ulp(vpp))
}

/// The four ways of following one equation along the other's running parameter:
/// `(by_s, first)`, `s` running where `by_s`, the first equation held where `first`.
const WAYS: [(bool, bool); 4] = [(true, true), (true, false), (false, true), (false, false)];

/// `(h_u, h_v, k_u, k_v)` from the Jacobian `j`, `h` the held equation.
const fn slopes(j: [[Ivl; 2]; 2], by_s: bool, first: bool) -> (Ivl, Ivl, Ivl, Ivl) {
    let [[j00, j01], [j10, j11]] = j;
    let (du, dv) = if by_s {
        ([j00, j10], [j01, j11])
    } else {
        ([j01, j11], [j00, j10])
    };
    let (hu, ku) = pick(du, first);
    let (hv, kv) = pick(dv, first);
    (hu, hv, ku, kv)
}

/// What [`stretch`] says of a pair of ranges.
pub(super) enum Stretch {
    /// A stretch is proved there.
    Line(Piece),
    /// Its answers are proved isolated: no stretch there, nor in any part of it.
    Isolated,
    /// Neither.
    Open,
}

/// The stretch in `ranges`, if one is proved there, or whether its answers are proved
/// isolated (module docs).
///
/// Its ends are where Newton's steps from its middle lead, as near as they come; for `ends`,
/// they are enclosed, no two points of the place of one farther apart than that, or no stretch is
/// given, and so are all it covers and what is sure to be on it.
pub(super) fn stretch(
    sys: &Sys<'_>,
    ranges: [[f64; 2]; 2],
    limits: [[f64; 2]; 2],
    tol: f64,
    ends: Option<f64>,
) -> Stretch {
    let (ja, jb) = sys.jets(ranges);
    let (_, j) = sys.equations(&ja, &jb);
    let [[j00, j01], [j10, j11]] = j;
    // a regular Jacobian leaves the box to the Krawczyk test
    if !holds_zero(j00.mul_ulp(j11).sub_ulp(j01.mul_ulp(j10))) {
        return Stretch::Open;
    }
    // where `h = 0` is a curve `v(u)` over the pair (`h_v` of one sign) along which the
    // other equation is strictly monotone (`k′ = k_u − k_v h_u / h_v` of one sign), its
    // answers there are isolated, no line: a crossing the Krawczyk test proves once the
    // pair is small enough
    let monotone = WAYS.into_iter().any(|(by_s, first)| {
        let (hu, hv, ku, kv) = slopes(j, by_s, first);
        !holds_zero(hv) && !holds_zero(ku.sub_ulp(kv.mul_ulp(hu.div_ulp(hv))))
    });
    if monotone {
        return Stretch::Isolated;
    }
    let Some(piece) = WAYS
        .into_iter()
        .find_map(|way| along(sys, ranges, limits, tol, ends, way))
    else {
        return Stretch::Open;
    };
    // and where it is strictly convex or concave along it (`k″` of one sign), at most two:
    // a touch (the curves within the tolerance about one point and parting on both sides
    // of it) is no line either, and is left to the search as a small pair
    let g = sys.second(ranges);
    let bent = WAYS.into_iter().any(|(by_s, first)| {
        let (_, hv, _, _) = slopes(j, by_s, first);
        !holds_zero(hv) && !holds_zero(bend(g, by_s, first))
    });
    if bent {
        Stretch::Isolated
    } else {
        Stretch::Line(piece)
    }
}

fn along(
    sys: &Sys<'_>,
    ranges: [[f64; 2]; 2],
    limits: [[f64; 2]; 2],
    tol: f64,
    ends: Option<f64>,
    (by_s, first): (bool, bool),
) -> Option<Piece> {
    let [rs, rt] = ranges;
    let [ls, lt] = limits;
    let (u, v, lv) = if by_s { (rs, rt, lt) } else { (rt, rs, ls) };
    let place = |uu: [f64; 2], vv: [f64; 2]| if by_s { [uu, vv] } else { [vv, uu] };
    let w = u[1] - u[0];
    let vw = [(v[0] - w).max(lv[0]), (v[1] + w).min(lv[1])];
    let boxed = place(u, vw);
    // the equations' values, derivatives by u and by v, held first
    let at = |r: [[f64; 2]; 2]| {
        let (ja, jb) = sys.jets(r);
        let (e, [[j00, j01], [j10, j11]]) = sys.equations(&ja, &jb);
        let (du, dv) = if by_s {
            ([j00, j10], [j01, j11])
        } else {
            ([j01, j11], [j00, j10])
        };
        (
            pick(e, first),
            pick(du, first),
            pick(dv, first),
            sys.scales(&ja, &jb),
        )
    };
    let (_, (hu, ku), (hv, kv), scales) = at(boxed);
    if holds_zero(hv) {
        return None;
    }
    let ((low, _), ..) = at(place(u, [vw[0], vw[0]]));
    let ((high, _), ..) = at(place(u, [vw[1], vw[1]]));
    let opposite = (low.lo > 0.0 && high.hi < 0.0) || (low.hi < 0.0 && high.lo > 0.0);
    if !opposite {
        return None;
    }
    // v at one u, enclosed by interval Newton on the held equation
    let v_at = |uu: f64, steps: usize| {
        let mut vi = vw;
        for _ in 0..steps {
            let c = vi[0] + (vi[1] - vi[0]) / 2.0;
            let ((value, _), ..) = at(place([uu, uu], [c, c]));
            let (_, _, (slope, _), _) = at(place([uu, uu], vi));
            let n = Ivl::from(c).sub_ulp(value.div_ulp(slope));
            let next = [n.lo.max(vi[0]), n.hi.min(vi[1])];
            if matches!(
                next[0].partial_cmp(&next[1]),
                None | Some(Ordering::Greater)
            ) {
                return None;
            }
            if next == vi {
                break;
            }
            vi = next;
        }
        Some(vi)
    };
    let um = u[0] + (u[1] - u[0]) / 2.0;
    let vi = v_at(um, POLISH_STEPS)?;
    let ((_, other), ..) = at(place([um, um], vi));
    // along the curve: d(other)/du = k_u + k_v v′, v′ = −h_u / h_v
    let total = ku.sub_ulp(kv.mul_ulp(hu.div_ulp(hv)));
    let du = Ivl::new(u[0], u[1]).sub_ulp(Ivl::from(um));
    let bound = other.add_ulp(total.mul_ulp(du));
    let (_, scale) = pick(scales, first);
    let allowed = Ivl::from(tol).mul_ulp(Ivl::from(scale.lo)).lo;
    let within = |b: Ivl| scale.lo > 0.0 && b.lo >= -allowed && b.hi <= allowed;
    if !within(bound) {
        // to second order: the slope at the middle and the curvature along the curve over
        // the box, so the bound closes as the cube of the box
        let (_, (hum, kum), (hvm, kvm), _) = at(place([um, um], vi));
        let slope = kum.sub_ulp(kvm.mul_ulp(hum.div_ulp(hvm)));
        let taylor = other.add_ulp(slope.mul_ulp(du)).add_ulp(
            sys.curvature(boxed, by_s, first)
                .mul_ulp(du.square_ulp())
                .times_point(0.5),
        );
        if !within(meet(bound, taylor)) {
            return None;
        }
    }
    if let Some(most) = ends {
        // perf: two enclosures more a stretch, asked for only by `Curve::pair_crossings`
        let [a, b] = [v_at(u[0], END_STEPS)?, v_at(u[1], END_STEPS)?];
        let [this, other] = sys.curves;
        let along_v = if by_s { other } else { this };
        if [a, b]
            .iter()
            .any(|&[lo, hi]| diameter(along_v.point_over(Ivl::new(lo, hi))) > most)
        {
            return None;
        }
        // all of `v(u)`: between its ends where it runs one way, else as far from the middle's
        // as its slope takes it
        let turn = hu.div_ulp(hv);
        let ends = Ivl::new(a[0].min(b[0]), a[1].max(b[1]));
        let all = if holds_zero(turn) {
            let from_middle = Ivl::new(vi[0], vi[1]).sub_ulp(turn.mul_ulp(du));
            meet(from_middle, Ivl::new(vw[0], vw[1])).hull(ends)
        } else {
            ends
        };
        // `v` takes every value between its ends', so all between the two enclosures
        let between = if a[1] <= b[0] {
            Some([a[1], b[0]])
        } else if b[1] <= a[0] {
            Some([b[1], a[0]])
        } else {
            None
        };
        let end = |uu: f64, [lo, hi]: [f64; 2]| {
            let v = lo + (hi - lo) / 2.0;
            let [[s, _], [t, _]] = place([uu, uu], [v, v]);
            [s, t]
        };
        return Some(Piece {
            by_s,
            from: end(u[0], a),
            to: end(u[1], b),
            within: boxed,
            cover: place(u, [all.lo, all.hi]),
            sure: if by_s {
                [Some(u), between]
            } else {
                [between, Some(u)]
            },
            exact: true,
        });
    }
    // the ends: Newton on the held equation from the middle's v, kept in the box
    let end = |uu: f64| {
        let mut vv = vi[0] + (vi[1] - vi[0]) / 2.0;
        for _ in 0..POLISH_STEPS {
            let ((value, _), _, (slope, _), _) = at(place([uu, uu], [vv, vv]));
            let (g, d) = (value.mid(), slope.mid());
            if !(d.is_finite() && d != 0.0) {
                break;
            }
            let next = (vv - g / d).clamp(vw[0], vw[1]);
            if next == vv || next.is_nan() {
                break;
            }
            vv = next;
        }
        let [[s, _], [t, _]] = place([uu, uu], [vv, vv]);
        [s, t]
    };
    Some(Piece {
        by_s,
        from: end(u[0]),
        to: end(u[1]),
        within: boxed,
        cover: boxed,
        sure: [None; 2],
        exact: true,
    })
}

/// The pieces joined where they connect, each group one stretch, and the small unproved pairs
/// `near` holding a stretch's end taken as its ends; the rest of `near` as they are. Where
/// `places` says which are too long to be an end, one that reaches past the pieces it lies on,
/// along them or across, is not dropped, and a stretch that takes a long one is not proved: it
/// covers that place, and its ends stay where they were proved. What is sure to be on a stretch
/// is what its pieces prove, and nothing of the places taken with it.
pub(super) fn settle(
    mut pieces: Vec<Piece>,
    near: Vec<PairZero>,
    places: Option<Places<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<PairZero>> {
    let long = places.map(|p| p.long);
    pieces.sort_by(|p, q| p.within[0][0].total_cmp(&q.within[0][0]));
    // the farthest any piece up to each reaches in `s`
    let mut far = f64::NEG_INFINITY;
    let reach: Vec<f64> = pieces
        .iter()
        .map(|p| {
            far = far.max(p.within[0][1]);
            far
        })
        .collect();
    // A small pair on a piece's curve is part of it. It is on none whose range of `s` its own does
    // not meet ([`across`]), so it is compared only with those from the first that reaches it to
    // the last that starts by its end.
    let mut due = 0;
    let mut apart: Vec<PairZero> = Vec::new();
    for z in near {
        let first = reach.partition_point(|&end| end < z.within[0].min());
        let last = pieces.partition_point(|p| p.within[0][0] <= z.within[0].max());
        let by = pieces.get(first..last).unwrap_or_default();
        compared(&mut due, by.len(), budget, stop)?;
        let mut on = by.iter().filter(|p| across(p, &z));
        let part = match long {
            None => on.next().is_some(),
            // across a piece's box every answer is on the piece, past it none need be
            Some(long) => {
                let long = long(&z);
                covered(
                    &on.filter(|p| !long || holds(p, &z)).collect::<Vec<_>>(),
                    &z,
                )
            }
        };
        if !part {
            apart.push(z);
        }
    }
    let boxes: Vec<[[f64; 2]; 2]> = pieces.iter().map(|p| p.within).collect();
    let meet = |i: usize, j: usize| match (pieces.get(i), pieces.get(j)) {
        (Some(p), Some(q)) => connected(p, q),
        _ => false,
    };
    let roots = grouped(&boxes, meet, budget, stop)?;
    let mut stretches: BTreeMap<usize, Piece> = BTreeMap::new();
    for (p, &root) in pieces.iter().zip(&roots) {
        stretches
            .entry(root)
            .and_modify(|group| {
                group.exact &= p.exact;
                *group = join(*group, p.from, p.within, p.cover);
                *group = join(*group, p.to, p.within, p.cover);
            })
            .or_insert(*p);
    }
    if let Some(Places { shut, .. }) = places {
        let mut sure: BTreeMap<usize, [Vec<[f64; 2]>; 2]> = BTreeMap::new();
        for (p, &root) in pieces.iter().zip(&roots) {
            compared(&mut due, 1, budget, stop)?;
            for (of, range) in sure.entry(root).or_default().iter_mut().zip(p.sure) {
                of.extend(range);
            }
        }
        for (group, [s, t]) in stretches.values_mut().zip(sure.into_values()) {
            group.sure = [
                unbroken(s, &|gap| shut(0, gap)),
                unbroken(t, &|gap| shut(1, gap)),
            ];
        }
    }
    let mut stretches: Vec<Piece> = stretches.into_values().collect();
    let mut out = Vec::new();
    for z in apart {
        compared(&mut due, stretches.len(), budget, stop)?;
        let r = z.within.map(|e| [e.min(), e.max()]);
        // a small pair holding a stretch's end continues it
        let ends_in = |x: [f64; 2]| {
            let [[s0, s1], [t0, t1]] = r;
            s0 <= x[0] && x[0] <= s1 && t0 <= x[1] && x[1] <= t1
        };
        match stretches
            .iter_mut()
            .find(|p| ends_in(p.from) || ends_in(p.to))
        {
            Some(p) => {
                let long = long.is_some_and(|long| long(&z));
                p.exact &= !long;
                *p = join(*p, if long { p.from } else { z.at }, r, r);
            }
            None => out.push(z),
        }
    }
    for p in stretches {
        if let Some(within) = extents(p.cover) {
            out.push(PairZero {
                at: p.from,
                within,
                proved: p.exact,
                to: Some(p.to),
                sure: p
                    .sure
                    .map(|r| r.and_then(|[a, b]| Extent1d::spanning(a, b))),
            });
        }
    }
    Ok(out)
}

/// The longest range `ranges` hold without a break, a gap that is `shut` being none. Pieces of
/// one stretch that follow different equations may leave one between them.
fn unbroken(mut ranges: Vec<[f64; 2]>, shut: &dyn Fn([f64; 2]) -> bool) -> Option<[f64; 2]> {
    ranges.sort_by(|p, q| p[0].total_cmp(&q[0]));
    let mut runs: Vec<[f64; 2]> = Vec::new();
    for [a, b] in ranges {
        match runs.last_mut() {
            Some([_, end]) if a <= *end || shut([*end, a]) => *end = end.max(b),
            _ => runs.push([a, b]),
        }
    }
    runs.into_iter()
        .max_by(|p, q| (p[1] - p[0]).total_cmp(&(q[1] - q[0])))
}

/// Whether pieces of `on`, which `z` lies on, run over the whole of it one after another.
fn covered(on: &[&Piece], z: &PairZero) -> bool {
    [true, false].into_iter().any(|by_s| {
        let mut runs: Vec<_> = on
            .iter()
            .filter(|p| p.by_s == by_s)
            .map(|p| p.runs(z))
            .collect();
        let Some(&[_, [lo, hi]]) = runs.first() else {
            return false;
        };
        runs.sort_by(|[p, _], [q, _]| p[0].total_cmp(&q[0]));
        let end = runs
            .iter()
            .fold(lo, |at, &[[a, b], _]| if a <= at { at.max(b) } else { at });
        end >= hi
    })
}

/// Whether an end of either piece lies on the other's curve: within its box along the
/// running parameter and strictly inside it across, where the held equation has one zero
/// for each value of the running parameter (and none at the box's ends across).
fn connected(p: &Piece, q: &Piece) -> bool {
    on(p, q.from) || on(p, q.to) || on(q, p.from) || on(q, p.to)
}

/// Whether the small pair `z` meets `p`'s box along the running parameter and its middle
/// lies strictly inside it across.
fn across(p: &Piece, z: &PairZero) -> bool {
    let [[s0, s1], [t0, t1]] = p.within;
    let [zs, zt] = z.within;
    let [s, t] = z.at;
    if p.by_s {
        zs.min() <= s1 && s0 <= zs.max() && t0 < t && t < t1
    } else {
        zt.min() <= t1 && t0 <= zt.max() && s0 < s && s < s1
    }
}

/// Whether `p`'s box holds the whole of `z` across it.
const fn holds(p: &Piece, z: &PairZero) -> bool {
    let [[s0, s1], [t0, t1]] = p.within;
    let [zs, zt] = z.within;
    if p.by_s {
        t0 <= zt.min() && zt.max() <= t1
    } else {
        s0 <= zs.min() && zs.max() <= s1
    }
}

/// Whether `x` lies within `p`'s box along the running parameter and strictly inside it
/// across.
fn on(p: &Piece, x: [f64; 2]) -> bool {
    let [[s0, s1], [t0, t1]] = p.within;
    let [s, t] = x;
    if p.by_s {
        s0 <= s && s <= s1 && t0 < t && t < t1
    } else {
        t0 <= t && t <= t1 && s0 < s && s < s1
    }
}

/// `p` grown to the box `r`, covering `cover` too, and to the point `x` where it lies past an end
/// along the running parameter.
fn join(mut p: Piece, x: [f64; 2], r: [[f64; 2]; 2], cover: [[f64; 2]; 2]) -> Piece {
    let run = |y: [f64; 2]| if p.by_s { y[0] } else { y[1] };
    if run(x) < run(p.from) {
        p.from = x;
    }
    if run(x) > run(p.to) {
        p.to = x;
    }
    let both = |[[a0, a1], [b0, b1]]: [[f64; 2]; 2], [[c0, c1], [d0, d1]]: [[f64; 2]; 2]| {
        [[a0.min(c0), a1.max(c1)], [b0.min(d0), b1.max(d1)]]
    };
    p.within = both(p.within, r);
    p.cover = both(p.cover, cover);
    p
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A piece of the line `t = s` over `[a, b]`, its parameter `t` known to be on it over `t`.
    const fn piece(a: f64, b: f64, t: [f64; 2]) -> Piece {
        Piece {
            by_s: true,
            from: [a, a],
            to: [b, b],
            within: [[a, b], [a - 1.0, b + 1.0]],
            cover: [[a, b], [a, b]],
            sure: [Some([a, b]), Some(t)],
            exact: true,
        }
    }

    fn sure_of(pieces: Vec<Piece>, near: Vec<PairZero>, long: bool) -> [Option<[f64; 2]>; 2] {
        let places = Places {
            long: &|_| long,
            shut: &|_, [lo, hi]| hi - lo <= 1e-3,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let out = settle(pieces, near, Some(places), &mut budget, &stop)
            .unwrap_or_else(|e| unreachable!("{e:?}"));
        let [run] = out[..] else {
            unreachable!("{out:?}")
        };
        run.sure.map(|r| r.map(|r| [r.min(), r.max()]))
    }

    /// An undecided place moves the end of a stretch, not what is sure to be on it.
    #[test]
    fn an_undecided_place_at_an_end_is_not_sure() {
        let place = PairZero {
            at: [1.01, 1.01],
            within: extents([[0.99, 1.03], [0.99, 3.0]]).unwrap_or_else(|| unreachable!()),
            proved: false,
            to: None,
            sure: [None; 2],
        };
        let on = piece(0.0, 1.0, [0.1, 0.9]);
        for long in [false, true] {
            assert_eq!(
                sure_of(vec![on], vec![place], long),
                [Some([0.0, 1.0]), Some([0.1, 0.9])]
            );
        }
    }

    /// Many stretches apart from each other, and a place that many pieces cover together, are
    /// settled in time in proportion: each stretch read every piece, and each piece run over
    /// looked at them all again.
    #[test]
    fn many_pieces_are_settled_in_one_pass() {
        let n = 200_000_u32;
        let settled = |pieces: Vec<Piece>, near: Vec<PairZero>| {
            let places = Places {
                long: &|_| false,
                shut: &|_, _| false,
            };
            let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
            settle(pieces, near, Some(places), &mut budget, &stop)
                .unwrap_or_else(|e| unreachable!("{e:?}"))
        };
        let apart = (0..n)
            .map(|i| f64::from(3 * i))
            .map(|a| piece(a, a + 1.0, [a + 0.25, a + 0.75]));
        let out = settled(apart.collect(), Vec::new());
        assert_eq!(out.len(), 200_000);
        for (i, z) in (0..n).zip(&out) {
            let a = f64::from(3 * i);
            let sure = z.sure.map(|r| r.map(|r| [r.min(), r.max()]));
            assert_eq!(sure, [Some([a, a + 1.0]), Some([a + 0.25, a + 0.75])]);
        }

        let end = f64::from(n);
        let chain = (0..n).rev().map(f64::from).map(|a| Piece {
            within: [[a, a + 1.0], [-1.0, end + 1.0]],
            ..piece(a, a + 1.0, [a, a + 1.0])
        });
        let place = |to: f64| PairZero {
            at: [0.5 * to; 2],
            within: extents([[0.0, to]; 2]).unwrap_or_else(|| unreachable!()),
            proved: false,
            to: None,
            sure: [None; 2],
        };
        let out = settled(chain.collect(), vec![place(end)]);
        let [run] = out[..] else {
            unreachable!("{} answers", out.len())
        };
        assert!(run.proved);
        assert_eq!(run.at, [0.0; 2]);
        assert_eq!(run.to, Some([end; 2]));
    }

    /// Of a parameter with a gap between its pieces the longest part without one is sure.
    #[test]
    fn a_gap_between_pieces_is_not_sure() {
        let [a, b] = [piece(0.0, 1.0, [0.0, 0.9]), piece(1.0, 3.0, [1.1, 3.0])];
        assert_eq!(
            sure_of(vec![a, b], Vec::new(), false),
            [Some([0.0, 3.0]), Some([1.1, 3.0])]
        );
        let b = piece(1.0, 3.0, [0.9005, 3.0]);
        assert_eq!(
            sure_of(vec![b, a], Vec::new(), false),
            [Some([0.0, 3.0]); 2]
        );
    }
}
