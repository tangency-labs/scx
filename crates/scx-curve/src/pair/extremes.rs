// Written for solidcorex. Apache-2.0.

//! Every nearest or farthest pair of two curves within a tolerance of the best: the pin's
//! `global_curve_solve` for `Minimize`, `Maximize`, `ProjectedMinimize` and
//! `ProjectedMaximize` with `SolutionRequested::All`.
//!
//! The pin keeps each answer of its local solves whose distance is within the tolerance of
//! the best so far (`add_sorted_solution`), and two answers closer than a part of the domains
//! as one. Its not-upstream structural classes for a projected `All` maximum
//! (`projected_pair_all` for two affine pieces, `projected_pair_monotone` for one NURBS
//! against itself, `projected_pair_ellipse` for one ellipse arc against itself) each prove
//! the complete set of maxima for their class. Here one search proves it for any two curves:
//! an answer is a strict local extreme of the distance over the two ranges, the ranges' ends
//! and a NURBS curve's breaks (where it can turn a corner) taken as edges of the domain.
//!
//! - Inside: the zeros of the distance's gradient ([`Curve::pair_zeros`] with
//!   [`PairEquations::Normal`]), kept where the Hessian over the zero's pair of ranges is
//!   definite of the goal's kind.
//! - On an edge (one parameter at an end or a break): the zeros of the derivative along it,
//!   each proved unique by the one-parameter Krawczyk test, kept where the second derivative
//!   along the edge has the goal's sign and the distance strictly worsens into the domain
//!   from every side of the edge.
//! - At a corner (both parameters at ends or breaks): kept where the distance strictly
//!   worsens along both edges into every quarter of the domain beside it.
//!
//! A point whose derivative into the domain cannot be told from 0 is a zero of the whole
//! gradient there, and is left to the search inside. Pairs of ranges that cannot reach
//! within the tolerance of the best distance (from [`Curve::pair_extreme`]) are not searched.
//!
//! | pin | here |
//! |---|---|
//! | `Minimize`, `Maximize`, `ProjectedMinimize`, `ProjectedMaximize` with `All` | [`Curve::pair_extremes`] |
//! | `add_sorted_solution`'s band about the best answer (`tolerance_3d`) | `tol` |
//! | `target_distance` seeding the best answer | `cutoff` |
//! | the duplicate rule (parameters within a part of the domains) | each answer proved the only one in its ranges |
//! | `projected_pair_all::supports`, `solve`, `construct`, `accumulate`, `corner_maximum` | corners and edges, proved |
//! | `projected_pair_monotone::supports`, `solve` and its sign certificate | the same, for any curves |
//! | `projected_pair_ellipse::supports`, `solve` and its stationary cells | edge and inside zeros, proved |
//! | a line of extremes (`RangeOfValues`) | a stretch of the gradient's zeros, unproved an extreme ([`PairExtreme::to`]) |
//! | a continuum of maxima refused | an area of them, or a line along an edge: the search runs out of its budget |

use std::cmp::Ordering;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_nurbs::Approach;

use super::{
    POLISH_STEPS, Pair, PairAnswer, PairEquations, PairGoal, PairZero, Result, Seen, Sys,
    holds_zero, limit, meet, spread, square, zero_search,
};
use crate::Curve;
use crate::property::{PropertyError, charge, pieces, tolerance};

/// One answer of [`Curve::pair_extremes`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairExtreme {
    /// The pair: its parameters, points and distance as seen.
    pub answer: PairAnswer,
    /// The ranges the extreme is known within, one of each curve (a single parameter where
    /// it lies on an end of a range or a break).
    pub within: [Extent1d; 2],
    /// Whether exactly one strict local extreme is proved within `within` (`answer` then at
    /// it, polished); otherwise one is not ruled out there, and each curve's points over its
    /// range spread less than the tolerance.
    pub proved: bool,
    /// For a stretch of extremes (a line of them, as the pin's `RangeOfValues`), its other
    /// end: [`PairZero::to`]'s stretch of the gradient's zeros, never proved an extreme.
    /// `None` for one extreme.
    pub to: Option<[f64; 2]>,
}

impl Curve {
    /// Every pair of points of this curve over `over` and `other` over `other_over` whose
    /// distance, seen as `seen`, is a strict local extreme of the goal's kind (the module
    /// docs: the ranges' ends and a NURBS curve's breaks are edges), and within `tol` of the
    /// best of them; with a `cutoff`, also no worse than it by more than `tol`. Best first.
    ///
    /// Two curves with a line of extremes inside the ranges (parallel stretches, concentric
    /// circles) give it as a stretch ([`PairExtreme::to`]). An area of extremes, or a line
    /// of them along an edge, cannot be isolated: the search then runs out of its budget.
    ///
    /// # Errors
    ///
    /// As [`Curve::pair_extreme`]; [`PropertyError::Tolerance`] also for a cutoff that is not
    /// finite and not negative, and [`PropertyError::Parallel`] for a view that is nought or
    /// not finite.
    #[allow(clippy::too_many_arguments)]
    pub fn pair_extremes(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        goal: PairGoal,
        seen: Seen,
        tol: f64,
        cutoff: Option<f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<PairExtreme>> {
        let tol = tolerance(tol)?;
        if let Some(c) = cutoff
            && !(c.is_finite() && c >= 0.0)
        {
            return Err(PropertyError::Tolerance { tol: c });
        }
        let sys = Sys::new([self, other], PairEquations::Normal(seen))?;
        let best = self.pair_extreme(over, other, other_over, goal, seen, tol, budget, stop)?;
        let all = All {
            sys,
            pair: Pair {
                curves: [self, other],
                goal,
                seen,
            },
            overs: [over, other_over],
            lines: [lines(self, over)?, lines(other, other_over)?],
            tol,
            worst: worst(goal, best.distance, cutoff, tol),
        };
        let mut found = Vec::new();
        let keep = |ranges| all.reaches(ranges);
        for zero in zero_search(&all.sys, all.overs, tol, &keep, None, budget, stop)? {
            found.extend(all.inside(zero));
        }
        for fixed in [Axis::S, Axis::T] {
            for &p in all.lines(fixed) {
                all.edge(fixed, p, &mut found, budget, stop)?;
            }
        }
        for &p in all.lines(Axis::S) {
            for &q in all.lines(Axis::T) {
                found.extend(all.corner(p, q));
            }
        }
        Ok(all.band(found, best.distance, cutoff))
    }
}

/// One of the two parameters: `s` of the curve asked, `t` of the other.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Axis {
    S,
    T,
}

impl Axis {
    const fn other(self) -> Self {
        match self {
            Self::S => Self::T,
            Self::T => Self::S,
        }
    }

    /// `[s, t]` from this axis's value and the other's.
    const fn place<T: Copy>(self, mine: T, theirs: T) -> [T; 2] {
        match self {
            Self::S => [mine, theirs],
            Self::T => [theirs, mine],
        }
    }

    /// The sign taking an equation of `Sys::equations` for `Normal` to the derivative of
    /// the squared distance along this axis: `W·A′ = ∂f/∂s / 2`, `W·B′ = −∂f/∂t / 2`.
    const fn sign(self) -> f64 {
        match self {
            Self::S => 1.0,
            Self::T => -1.0,
        }
    }

    /// This axis's equation and its derivative along this axis.
    const fn pick(self, e: [Ivl; 2], j: [[Ivl; 2]; 2]) -> (Ivl, Ivl) {
        let [e0, e1] = e;
        let [[j00, _], [_, j11]] = j;
        match self {
            Self::S => (e0, j00),
            Self::T => (e1, j11),
        }
    }
}

/// The parameters an edge of the domain lies at: the range's ends, and a NURBS curve's
/// breaks inside it.
fn lines(c: &Curve, over: Extent1d) -> Result<Vec<f64>> {
    match c {
        Curve::Nurbs(_) => pieces(c, over),
        _ => Ok(vec![over.min(), over.max()]),
    }
}

/// The sides of `p` the range `over` lies on, with the direction into it.
fn sides(p: f64, over: Extent1d) -> impl Iterator<Item = (Approach, f64)> {
    let above = (p < over.max()).then_some((Approach::Above, 1.0));
    let below = (p > over.min()).then_some((Approach::Below, -1.0));
    above.into_iter().chain(below)
}

/// Whether `x` times `sign` is proved positive (`Some(true)`), proved negative
/// (`Some(false)`), or neither.
fn proves(x: Ivl, sign: f64) -> Option<bool> {
    let y = x.times_point(sign);
    if y.lo > 0.0 {
        Some(true)
    } else if y.hi < 0.0 {
        Some(false)
    } else {
        None
    }
}

/// The worst distance a kept answer can have: within `tol` of the best, and of the cutoff.
fn worst(goal: PairGoal, best: f64, cutoff: Option<f64>, tol: f64) -> f64 {
    match goal {
        PairGoal::Nearest => {
            let m = cutoff.map_or(best, |c| best.min(c));
            Ivl::from(m).add_ulp(Ivl::from(tol)).hi
        }
        PairGoal::Farthest => {
            let m = cutoff.map_or(best, |c| best.max(c));
            Ivl::from(m).sub_ulp(Ivl::from(tol)).lo
        }
    }
}

/// What the one-parameter Krawczyk test says of a range along an edge.
enum Line {
    /// No zero of the derivative along the edge there.
    None,
    /// Exactly one, polished to this parameter, within the first range; the only one in
    /// the second, the range tested.
    One(f64, [f64; 2], [f64; 2]),
    /// Not ruled out, and the moving curve's points spread less than the tolerance.
    Small,
    /// Undecided: halve it.
    Split,
}

struct All<'a> {
    sys: Sys<'a>,
    pair: Pair<'a>,
    overs: [Extent1d; 2],
    lines: [Vec<f64>; 2],
    tol: f64,
    /// See [`worst`].
    worst: f64,
}

impl All<'_> {
    fn curve(&self, axis: Axis) -> &Curve {
        let [a, b] = self.sys.curves;
        match axis {
            Axis::S => a,
            Axis::T => b,
        }
    }

    fn over(&self, axis: Axis) -> Extent1d {
        let [a, b] = self.overs;
        match axis {
            Axis::S => a,
            Axis::T => b,
        }
    }

    fn lines(&self, axis: Axis) -> &[f64] {
        let [a, b] = &self.lines;
        match axis {
            Axis::S => a,
            Axis::T => b,
        }
    }

    /// `+1` where the goal wants the squared distance to grow away from an answer (the
    /// nearest), `−1` where it wants it to shrink (the farthest).
    const fn goal(&self) -> f64 {
        match self.pair.goal {
            PairGoal::Nearest => 1.0,
            PairGoal::Farthest => -1.0,
        }
    }

    /// Whether a pair of ranges can hold a distance no worse than [`worst`].
    fn reaches(&self, ranges: [[f64; 2]; 2]) -> bool {
        let b = self.pair.cell(ranges).bound;
        match self.pair.goal {
            PairGoal::Nearest => b.lo.is_nan() || b.lo <= self.worst,
            PairGoal::Farthest => b.hi.is_nan() || b.hi >= self.worst,
        }
    }

    /// The equations of `Normal` with `fixed`'s curve at `p` from `side` and the other's
    /// jet `moving`.
    fn equations(
        &self,
        fixed: Axis,
        p: f64,
        side: Approach,
        moving: &CurveJet<2, Ivl>,
    ) -> ([Ivl; 2], [[Ivl; 2]; 2]) {
        let at = self.curve(fixed).jet_over::<Ivl, 2>(Ivl::from(p), side);
        match fixed {
            Axis::S => self.sys.equations(&at, moving),
            Axis::T => self.sys.equations(moving, &at),
        }
    }

    fn answer(&self, at: [f64; 2], within: [[f64; 2]; 2], proved: bool) -> Option<PairExtreme> {
        let [[a0, a1], [b0, b1]] = within;
        let [s, t] = at;
        let points = [self.curve(Axis::S).point(s), self.curve(Axis::T).point(t)];
        Some(PairExtreme {
            answer: PairAnswer {
                at,
                points,
                distance: self.pair.float_distance(points[0], points[1]),
            },
            within: [Extent1d::spanning(a0, a1)?, Extent1d::spanning(b0, b1)?],
            proved,
            to: None,
        })
    }

    /// Whether a range of `axis` touches no edge of the domain.
    fn clear(&self, axis: Axis, range: Extent1d) -> bool {
        !self
            .lines(axis)
            .iter()
            .any(|&l| range.min() <= l && l <= range.max())
    }

    /// A zero of the gradient, kept by its Hessian over its ranges.
    fn inside(&self, zero: PairZero) -> Option<PairExtreme> {
        let [x, y] = zero.within;
        let ja = self
            .curve(Axis::S)
            .enclose_derivs_over::<2>(Ivl::new(x.min(), x.max()));
        let jb = self
            .curve(Axis::T)
            .enclose_derivs_over::<2>(Ivl::new(y.min(), y.max()));
        let (_, [[j00, j01], [j10, j11]]) = self.sys.equations(&ja, &jb);
        // the Hessian of f = |W|², halved: [[∂(W·A′)/∂s, ∂(W·A′)/∂t], [−∂(W·B′)/∂s, −∂(W·B′)/∂t]]
        let h00 = j00;
        let h11 = j11.times_point(-1.0);
        let h01 = meet(j01, j10.times_point(-1.0));
        let det = h00.mul_ulp(h11).sub_ulp(square(h01));
        let ranges = [[x.min(), x.max()], [y.min(), y.max()]];
        if zero.to.is_some() {
            // a line of zeros: its Hessian is singular along it
            return self
                .answer(zero.at, ranges, false)
                .map(|e| PairExtreme { to: zero.to, ..e });
        }
        match proves(h00, self.goal()) {
            // definite of the goal's kind: at most one zero there, an extreme
            Some(true) if det.lo > 0.0 => self.answer(zero.at, ranges, zero.proved),
            // definite of the other kind
            Some(false) if det.lo > 0.0 => None,
            // a saddle away from every edge
            _ if det.hi < 0.0 && self.clear(Axis::S, x) && self.clear(Axis::T, y) => None,
            _ => self.answer(zero.at, ranges, false),
        }
    }

    /// The extremes on the edge where `fixed`'s parameter is `p`.
    fn edge(
        &self,
        fixed: Axis,
        p: f64,
        found: &mut Vec<PairExtreme>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<()> {
        let moving = fixed.other();
        let (curve, over) = (self.curve(moving), self.over(moving));
        let cuts = pieces(curve, over)?;
        let mut stack: Vec<([f64; 2], [f64; 2])> = Vec::new();
        for w in cuts.windows(2).rev() {
            if let [a, b] = w {
                stack.push(([*a, *b], limit(curve, over, [*a, *b])));
            }
        }
        let mut proved: Vec<[f64; 2]> = Vec::new();
        while let Some((x, lim)) = stack.pop() {
            if !self.reaches(fixed.place([p, p], x)) {
                continue;
            }
            match self.line_test(fixed, p, x, lim) {
                Line::None => {}
                Line::One(t, x, tested) => {
                    // one found before inside the range tested is this one
                    if !proved
                        .iter()
                        .any(|[a, b]| tested[0] <= *a && *b <= tested[1])
                    {
                        proved.push(x);
                        found.extend(self.on_edge(fixed, p, t, x, true));
                    }
                }
                Line::Small => {
                    found.extend(self.on_edge(fixed, p, x[0] + (x[1] - x[0]) / 2.0, x, false));
                }
                Line::Split => {
                    charge(budget, stop)?;
                    let [a, b] = x;
                    let m = a + (b - a) / 2.0;
                    if a < m && m < b {
                        stack.push(([m, b], lim));
                        stack.push(([a, m], lim));
                    } else {
                        found.extend(self.on_edge(fixed, p, m, x, false));
                    }
                }
            }
        }
        Ok(())
    }

    /// The one-parameter Krawczyk test on a range `x` of the edge, widened once (within
    /// `lim`) when small and undecided, as [`super::normal_test`].
    fn line_test(&self, fixed: Axis, p: f64, x: [f64; 2], lim: [f64; 2]) -> Line {
        match self.krawczyk(fixed, p, x) {
            Kraw1::None => Line::None,
            Kraw1::One(t, within) => Line::One(t, within, x),
            Kraw1::Open(spread) if spread <= self.tol => {
                let [a, b] = x;
                let w = b - a;
                let wide = [(a - w).max(lim[0]), (b + w).min(lim[1])];
                match self.krawczyk(fixed, p, wide) {
                    Kraw1::One(t, within) => Line::One(t, within, wide),
                    _ => Line::Small,
                }
            }
            Kraw1::Open(_) => Line::Split,
        }
    }

    /// The side `fixed`'s curve is evaluated from where only its point matters.
    fn any_side(&self, fixed: Axis, p: f64) -> Approach {
        if p < self.over(fixed).max() {
            Approach::Above
        } else {
            Approach::Below
        }
    }

    fn krawczyk(&self, fixed: Axis, p: f64, x: [f64; 2]) -> Kraw1 {
        let (k, spread) = self.image(fixed, p, x);
        match k {
            Image1::K(k) if k.lo > x[0] && k.hi < x[1] => {
                // exactly one zero, and it is in K: contract to it as `super::krawczyk`
                let mut b = [k.lo, k.hi];
                for _ in 0..POLISH_STEPS {
                    let (Image1::K(k), _) = self.image(fixed, p, b) else {
                        break;
                    };
                    let next = [k.lo.max(b[0]), k.hi.min(b[1])];
                    if next == b
                        || matches!(
                            next[0].partial_cmp(&next[1]),
                            None | Some(Ordering::Greater)
                        )
                    {
                        break;
                    }
                    b = next;
                }
                let m = b[0] + (b[1] - b[0]) / 2.0;
                Kraw1::One(self.polish(fixed, p, m, b), b)
            }
            Image1::Out => Kraw1::None,
            _ => Kraw1::Open(spread),
        }
    }

    /// The one-parameter Krawczyk image of `x`, and how wide the moving curve's points
    /// spread over it.
    fn image(&self, fixed: Axis, p: f64, x: [f64; 2]) -> (Image1, f64) {
        let moving = fixed.other();
        let curve = self.curve(moving);
        let side = self.any_side(fixed, p);
        let [a, b] = x;
        let xi = Ivl::new(a, b);
        let jx = curve.enclose_derivs_over::<2>(xi);
        let spread = spread(jx.point);
        let (e, j) = self.equations(fixed, p, side, &jx);
        let (g_box, d_box) = moving.pick(e, j);
        let m = a + (b - a) / 2.0;
        let jm = curve.jet_over::<Ivl, 2>(Ivl::from(m), Approach::Above);
        let (e, j) = self.equations(fixed, p, side, &jm);
        let (g_mid, d_mid) = moving.pick(e, j);
        let dx = xi.sub_ulp(Ivl::from(m));
        let g = meet(g_box, g_mid.add_ulp(d_box.mul_ulp(dx)));
        if !holds_zero(g) {
            return (Image1::Out, spread);
        }
        let d = d_mid.mid();
        if !(d.is_finite() && d != 0.0) {
            return (Image1::Open, spread);
        }
        // K = m − y g(m) + (1 − y g′(X)) (X − m), y the inverse of g′ at the middle
        let y = Ivl::from(1.0 / d);
        let k = Ivl::from(m)
            .sub_ulp(y.mul_ulp(g_mid))
            .add_ulp(Ivl::from(1.0).sub_ulp(y.mul_ulp(d_box)).mul_ulp(dx));
        if k.lo > xi.hi || k.hi < xi.lo {
            return (Image1::Out, spread);
        }
        (Image1::K(k), spread)
    }

    /// Newton steps along the edge from `m`, kept inside `x`, where exactly one zero is
    /// proved.
    fn polish(&self, fixed: Axis, p: f64, m: f64, x: [f64; 2]) -> f64 {
        let moving = fixed.other();
        let side = self.any_side(fixed, p);
        let mut at = m;
        for _ in 0..POLISH_STEPS {
            let jm = self
                .curve(moving)
                .jet_over::<Ivl, 2>(Ivl::from(at), Approach::Above);
            let (e, j) = self.equations(fixed, p, side, &jm);
            let (g, d) = moving.pick(e, j);
            let (g, d) = (g.mid(), d.mid());
            if !(d.is_finite() && d != 0.0) {
                break;
            }
            let next = (at - g / d).clamp(x[0], x[1]);
            if next == at || next.is_nan() {
                break;
            }
            at = next;
        }
        at
    }

    /// A zero of the derivative along the edge where `fixed`'s parameter is `p`, at `t`
    /// within `x`, kept by its second derivative along the edge and its derivatives into the
    /// domain.
    fn on_edge(
        &self,
        fixed: Axis,
        p: f64,
        t: f64,
        x: [f64; 2],
        proved: bool,
    ) -> Option<PairExtreme> {
        let moving = fixed.other();
        let jx = self
            .curve(moving)
            .enclose_derivs_over::<2>(Ivl::new(x[0], x[1]));
        let mut along = None;
        let mut level = false;
        for (side, inward) in sides(p, self.over(fixed)) {
            let (e, j) = self.equations(fixed, p, side, &jx);
            let (_, d) = moving.pick(e, j);
            along = proves(d, self.goal() * moving.sign());
            let (g, _) = fixed.pick(e, j);
            match proves(g, self.goal() * inward * fixed.sign()) {
                Some(true) => {}
                Some(false) => return None,
                None => level = true,
            }
        }
        // the wrong kind along the edge; or level into the domain, which makes it a zero of
        // the whole gradient, the search inside's
        if along == Some(false) || level {
            return None;
        }
        self.answer(
            fixed.place(p, t),
            fixed.place([p, p], x),
            proved && along == Some(true),
        )
    }

    /// The corner at `(p, q)`, kept where the distance strictly worsens along both edges
    /// into every quarter of the domain beside it.
    fn corner(&self, p: f64, q: f64) -> Option<PairExtreme> {
        if !self.reaches([[p, p], [q, q]]) {
            return None;
        }
        let mut level = false;
        for (sa, ia) in sides(p, self.over(Axis::S)) {
            let ja = self.curve(Axis::S).jet_over::<Ivl, 2>(Ivl::from(p), sa);
            for (sb, ib) in sides(q, self.over(Axis::T)) {
                let jb = self.curve(Axis::T).jet_over::<Ivl, 2>(Ivl::from(q), sb);
                let ([e0, e1], _) = self.sys.equations(&ja, &jb);
                for (e, sign) in [(e0, ia * Axis::S.sign()), (e1, ib * Axis::T.sign())] {
                    match proves(e, self.goal() * sign) {
                        Some(true) => {}
                        Some(false) => return None,
                        None => level = true,
                    }
                }
            }
        }
        // level along an edge: a zero of the derivative along it, the edge's search
        if level {
            return None;
        }
        self.answer([p, q], [[p, p], [q, q]], true)
    }

    /// The answers within the tolerance of the best (and of the cutoff), an unproved one
    /// dropped where it meets one kept before it; best first.
    fn band(
        &self,
        mut found: Vec<PairExtreme>,
        best: f64,
        cutoff: Option<f64>,
    ) -> Vec<PairExtreme> {
        let nearest = self.pair.goal == PairGoal::Nearest;
        let top = found
            .iter()
            .map(|e| e.answer.distance)
            .fold(best, |a, d| if nearest { a.min(d) } else { a.max(d) });
        let edge = worst(self.pair.goal, top, cutoff, self.tol);
        found.retain(|e| {
            let d = e.answer.distance;
            if nearest { d <= edge } else { d >= edge }
        });
        // proved first, so an unproved answer never hides a proved one
        found.sort_by_key(|e| !e.proved);
        let meets = |a: &PairExtreme, b: &PairExtreme| {
            a.within
                .iter()
                .zip(&b.within)
                .all(|(x, y)| x.min() <= y.max() && y.min() <= x.max())
        };
        let mut kept: Vec<PairExtreme> = Vec::new();
        for e in found {
            if e.proved || !kept.iter().any(|k| meets(k, &e)) {
                kept.push(e);
            }
        }
        kept.sort_by(|a, b| {
            let by = a.answer.distance.total_cmp(&b.answer.distance);
            (if nearest { by } else { by.reverse() })
                .then(a.answer.at[0].total_cmp(&b.answer.at[0]))
                .then(a.answer.at[1].total_cmp(&b.answer.at[1]))
        });
        kept
    }
}

/// What [`All::krawczyk`] says of a range along an edge.
enum Kraw1 {
    /// No zero there.
    None,
    /// Exactly one, polished to this parameter, within this range.
    One(f64, [f64; 2]),
    /// Undecided; how wide the moving curve's points spread.
    Open(f64),
}

/// The one-parameter Krawczyk image of a range ([`All::image`]).
enum Image1 {
    /// No zero there.
    Out,
    /// The image `K`: every zero in the range is in it.
    K(Ivl),
    /// The derivative at the middle is 0.
    Open,
}
