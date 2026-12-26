// Written for solidcorex. Apache-2.0.
//! A net beside a side that is one point (row `PF9135`): the pairs of boxes there that meet
//! nowhere but at that point.
//!
//! All of the side is one point, so parameters any distance apart along it have one image, and
//! those just off it have images as near each other as asked: no block that reaches the side is
//! one to one, and a search for a crossing ends beside it. That contact is the pole, no crossing.
//! What is proved here is that a block has no other.
//!
//! The net is read in the pole's tangent plane, in polar coordinates about the pole. With `X`
//! the offset from the pole in that plane, `k` the parameter across less the side's and
//! `s = ln |k|`, the map `(u, s) -> (ln |X|, angle of X)` has the partials
//!
//! `a = X.X_u / |X|²`, `b = k X.X_k / |X|²`, `c = X x X_u / |X|²`, `d = k X x X_k / |X|²`.
//!
//! `X = λ P` in the last span ([`PoleFactor`]), `λ` a multiple of `k`, so there they are
//! `P.P_u / |P|²`, `1 + k P.P_k / |P|²` and so on: they do not degenerate at the side, and are
//! enclosed up to it. Over a block (convex in `(u, s)` too) the difference of two images is a
//! matrix in their enclosure times the difference of the parameters. Where every such matrix is
//! invertible and the angle turns by less than a whole turn over the block, two points off the
//! side with one image are one point.
//!
//! The mean value needs the map continuous along the whole way. Two boxes either side of a closed
//! direction's ends are not: the ends close within a tolerance only, and a net can cross itself in
//! that step. The step is paid for as a move of the images, by the most the ends are apart over the
//! least radius ([`PoleFactor::cut_gap`], [`NurbsSurface::cut_gap`]).
//!
//! The surface read in the last span lies within [`PoleFactor::face_gap`] of the net's own, a few
//! roundings: the side's own spread where its points agree only so far, and the stored points'.
//! So what is proved of the net is that points a floor box or more apart meet, if at all, within
//! a reach of the pole that is a multiple of that gap ([`Beside::clear`]). A block is cleared
//! where that reach is within the caller's tolerance; anything else stays with the search, and a
//! meeting it finds is the pole where the box of its two points and the side is cleared so
//! ([`Beside::is_at`]).

use scx_num::interval::{Ivl, round_up};
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis, PoleFactor};

/// The least slices of a block along the side, and those of the last span across it: over a wide box
/// an enclosure of the map is far wider than its range.
const SLICES: u8 = 4;

/// The least slices of the whole side: a whole turn about the pole in steps of 22 degrees.
const ROUND: u8 = 16;

/// The steps of a block along the side the turn about the pole is summed over, at the side itself.
const TURNS: u8 = 64;

/// The most slices of a block across the side past the last span, each half as far from the side
/// as the one before.
const HALVINGS: usize = 24;

/// A net's sides that are one point, each with its factor.
pub(super) struct Beside<'s> {
    s: &'s NurbsSurface<3>,
    poles: Vec<PoleFactor>,
}

/// The partials of the polar map (module docs) over some of a block, enclosed.
#[derive(Clone, Copy)]
struct Polar {
    /// `a, b, c, d`.
    map: [Ivl; 4],
    /// `X x X_k / |X|²`: the angle's rate across, in the parameter itself.
    turn: Ivl,
    /// The least `|X|²`, and the most `|S - A|² / |X|²`.
    near: f64,
    lift: f64,
}

impl Polar {
    /// From the offset from the pole (or that over `λ`, in the last span: `whole` 1) and its
    /// partials along and across, in the pole's frame, over a box with `k` across.
    fn of([x, xu, xk]: [[Ivl; 3]; 3], k: Ivl, whole: f64) -> Option<Self> {
        let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1];
        let cross = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[1] - a[1] * b[0];
        let p2 = x[0].square() + x[1].square();
        if !(p2.lo > 0.0 && p2.is_finite()) {
            return None;
        }
        let turn = cross(x, xk) / p2;
        let out = Self {
            map: [
                dot(x, xu) / p2,
                Ivl::from(whole) + k * (dot(x, xk) / p2),
                cross(x, xu) / p2,
                k * turn,
            ],
            turn,
            near: p2.lo,
            lift: (Ivl::from(1.0) + x[2].square() / p2).hi,
        };
        let finite = out.map.iter().all(|m| m.is_finite()) && out.turn.is_finite();
        (finite && out.lift.is_finite()).then_some(out)
    }

    fn hull(self, o: Self) -> Self {
        let mut map = self.map;
        for (m, n) in map.iter_mut().zip(o.map) {
            *m = m.hull(n);
        }
        Self {
            map,
            turn: self.turn.hull(o.turn),
            near: self.near.min(o.near),
            lift: self.lift.max(o.lift),
        }
    }
}

impl<'s> Beside<'s> {
    pub(super) fn new(s: &'s NurbsSurface<3>) -> Self {
        Self {
            s,
            poles: s.leaning_pole_factors(),
        }
    }

    /// Whether the net over `parts` (one box, or one either side of a closed direction's ends
    /// that run on into each other) meets itself only at a pole on its side: two points of it at
    /// least `floor` apart along or across have images apart, or both within `tol` of the pole.
    ///
    /// A block inside the last span is read on to the side: what holds of the larger block holds of
    /// it, and round a pole no left inverse of the partials at its middle need serve all of it.
    pub(super) fn clear(&self, parts: &[[Ivl; 2]], floor: [f64; 2], tol: f64) -> bool {
        self.poles.iter().any(|p| {
            let (end, (lo, hi)) = (p.end(), p.band());
            let on = |x: Ivl| {
                if lo <= x.lo && x.hi <= hi {
                    Ivl::new(x.lo.min(end), x.hi.max(end))
                } else {
                    x
                }
            };
            let parts: Vec<[Ivl; 2]> = (parts.iter())
                .map(|&[u, v]| match p.across() {
                    ParamAxis::U => [on(u), v],
                    ParamAxis::V => [u, on(v)],
                })
                .collect();
            self.clear_at(p, &parts, floor, tol).is_some()
        })
    }

    /// Whether the place `at` where a search found the net to meet itself is a pole: over the box of its
    /// two points and the pole's side, `along` the intervals between them in each direction, the net
    /// meets itself nowhere but there ([`Self::clear`]). A search that starts beside a pole runs into
    /// it: the images of any two points come within `tol` of each other there.
    pub(super) fn is_at(
        &self,
        at: [[f64; 2]; 2],
        along: &[Vec<Ivl>; 2],
        floor: [f64; 2],
        tol: f64,
    ) -> bool {
        let ([[pu, pv], [qu, qv]], [us, vs]) = (at, along);
        self.poles.iter().any(|pole| {
            let end = pole.end();
            let to = |p: f64, q: f64| Ivl::new(p.min(q).min(end), p.max(q).max(end));
            let parts: Vec<[Ivl; 2]> = match pole.across() {
                ParamAxis::U => vs.iter().map(|&v| [to(pu, qu), v]).collect(),
                ParamAxis::V => us.iter().map(|&u| [u, to(pv, qv)]).collect(),
            };
            self.clear_at(pole, &parts, floor, tol).is_some()
        })
    }

    fn clear_at(
        &self,
        pole: &PoleFactor,
        parts: &[[Ivl; 2]],
        floor: [f64; 2],
        tol: f64,
    ) -> Option<()> {
        let ([fu, fv], end) = (floor, pole.end());
        let turned = pole.across() == ParamAxis::U;
        let place = |[u, v]: [Ivl; 2]| if turned { (v, u) } else { (u, v) };
        let (floor_along, floor_across) = if turned { (fv, fu) } else { (fu, fv) };
        let over = place(*parts.first()?).1;
        // the block reaches the side, one stretch across
        if !(over.lo == end || over.hi == end) || parts.iter().any(|&p| place(p).1 != over) {
            return None;
        }
        let high = over.hi == end;
        let far = if high { over.lo } else { over.hi };
        let gap = pole.face_gap()?;
        let (band_lo, band_hi) = pole.band();
        let inner = if high { band_lo } else { band_hi };
        // the slices across, from the far end in: past the last span, each half as far from the side as
        // the one before, then in it
        let past = |a: f64, b: f64| if high { a < b } else { a > b };
        let mut cuts = vec![far];
        let mut at = far;
        while past(at, inner) {
            if cuts.len() > HALVINGS {
                return None;
            }
            let half = 0.5 * (at + end);
            at = if past(half, inner) { half } else { inner };
            cuts.push(at);
        }
        cuts.extend(evenly(at, end, SLICES).skip(1));
        let outside = cuts.iter().filter(|&&c| past(c, inner)).count();
        let (lo, hi) = self.s.knot_vector(pole.across().opposite()).ends();
        let mut places = Vec::new();
        for &part in parts {
            let t = place(part).0;
            // no slice wider than a `ROUND`th of the side
            let n =
                (1..ROUND).find(|&n| (t.hi - t.lo) * f64::from(ROUND) <= (hi - lo) * f64::from(n));
            let cuts: Vec<f64> = evenly(t.lo, t.hi, n.unwrap_or(ROUND).max(SLICES)).collect();
            places.extend(cuts.windows(2).filter_map(|w| match *w {
                [a, b] => Some(Ivl::new(a, b)),
                _ => None,
            }));
        }

        let mut all: Option<Polar> = None;
        // over the last span alone: the least `|P|²`
        let mut inside = f64::INFINITY;
        // and past it: the least `|X|²`
        let mut beyond = f64::INFINITY;
        // the most the angle turns across at one place along
        let mut across = Ivl::from(0.0);
        for (i, w) in cuts.windows(2).enumerate() {
            let &[a, b] = w else { return None };
            let c = Ivl::new(a.min(b), a.max(b));
            let mut slice: Option<Polar> = None;
            for &t in &places {
                let uv = if turned { [c, t] } else { [t, c] };
                let one = if i < outside {
                    let one = self.outside(pole, uv, c)?;
                    beyond = beyond.min(one.near);
                    one
                } else {
                    let one = Self::inside(pole, uv, c)?;
                    inside = inside.min(one.near);
                    one
                };
                slice = Some(slice.map_or(one, |s| s.hull(one)));
            }
            let slice = slice?;
            across = across + Ivl::from(slice.turn.mag()) * Ivl::difference(c.hi, c.lo);
            all = Some(all.map_or(slice, |s| s.hull(slice)));
        }
        let all = all?;
        let [a, b, c, d] = all.map;
        let det = b * c - a * d;
        let det = det.mig();
        let one_to_one = det > 0.0;
        if !one_to_one {
            return None;
        }
        let radius = |near: f64| Ivl::from(Ivl::from(near).sqrt().lo);
        // the step between the two parts, over the least radius on either side of it
        let step = if parts.len() > 1 {
            let mut step = Ivl::from(pole.cut_gap()?) / radius(inside);
            if outside > 0 {
                let gap = self.s.cut_gap(pole.across().opposite())?;
                step = Ivl::from(step.hi.max((Ivl::from(gap) / radius(beyond)).hi));
            }
            step
        } else {
            Ivl::from(0.0)
        };
        // Two points with one image, the farther from the pole at `|X| = r`: the images read lie
        // within `gap` of theirs, the reading may step by `gap` where the segment between them enters
        // the last span, at a radius of at least `sqrt inside`, and by `step` of its radius where it
        // passes from one part to the other. A move of `m` at a radius of at least `2 m` moves
        // `ln |X|` and the angle by at most `2 m` over it. So they differ by at most `4 gap / r` and
        // `fixed`, where `r >= 24 gap` and the last span's inner end stands as far.
        let near_steps = step.hi <= 0.5 && (outside == 0 || radius(inside).lo >= 24.0 * gap);
        if !near_steps {
            return None;
        }
        let mut fixed = step.times_point(2.0);
        if outside > 0 {
            fixed = fixed + Ivl::from(2.0 * gap) / radius(inside);
        }
        // By Cramer's rule the parameters then differ by at most that times the entries below, over
        // the determinant, and `|k|` by at most twice its size times `s`'s difference where that is at
        // most a half. `fixed` takes at most half of the floor, and `4 gap / r` the rest past `reach`.
        let mag = |x: Ivl| Ivl::from(x.mag());
        let along = (mag(b) + mag(d)) / Ivl::from(det) / Ivl::from(floor_along);
        let k = mag(Ivl::difference(far, end));
        let over = if k.hi < floor_across {
            Ivl::from(0.0)
        } else {
            (mag(a) + mag(c)) / Ivl::from(det) * k.times_point(2.0) / Ivl::from(floor_across)
        };
        let share = Ivl::from(along.hi.max(over.hi));
        let half_left = (fixed * share).hi < 0.5;
        if !half_left {
            return None;
        }
        let reach = (Ivl::from(8.0 * gap) * share).hi.max(round_up(24.0 * gap));
        // The angle turns by less than a whole turn: from a point across to the side, along it, and
        // across to the other. The steps on that way and the images' own moves are at most a third of a
        // radian more, but for the step between the parts, which is added.
        let mut turn = across.times_point(2.0) + step.times_point(2.0);
        for &part in parts {
            let t = place(part).0;
            let cuts: Vec<f64> = evenly(t.lo, t.hi, TURNS).collect();
            for w in cuts.windows(2) {
                let &[a, b] = w else { return None };
                let (t, c) = (Ivl::new(a, b), Ivl::from(end));
                let one = Self::inside(pole, if turned { [c, t] } else { [t, c] }, c)?;
                let [_, _, along, _] = one.map;
                turn = turn + Ivl::difference(b, a) * Ivl::from(along.mag());
            }
        }
        let less_than_whole = turn.hi < 5.9;
        if !less_than_whole {
            return None;
        }
        // from the plane to space, and the net's own points beside those read
        let off = Ivl::from(reach) * Ivl::from(all.lift).sqrt() + Ivl::from(gap).times_point(3.0);
        (off.hi <= tol).then_some(())
    }

    /// The polar map over a box of the last span, up to the side.
    fn inside(pole: &PoleFactor, uv: [Ivl; 2], c: Ivl) -> Option<Polar> {
        let jet = pole.leaving_over(uv, [Approach::Above; 2])?;
        Polar::of(sorted(pole, jet), c - Ivl::from(pole.end()), 1.0)
    }

    /// The polar map over a box past the last span, from the net itself.
    fn outside(&self, pole: &PoleFactor, uv: [Ivl; 2], c: Ivl) -> Option<Polar> {
        let j = self.s.partials_over::<1>(uv, 0, About::Middle).ok()?;
        let [x, y, z] = j.point();
        let [ax, ay, az] = pole.apex().map(Ivl::from);
        let from = [x - ax, y - ay, z - az];
        let frame = pole.frame();
        let turned = |v: [Ivl; 3]| {
            frame.map(|e| v[0].times_point(e[0]) + v[1].times_point(e[1]) + v[2].times_point(e[2]))
        };
        let jet = [turned(from), turned(j.get(1, 0)?), turned(j.get(0, 1)?)];
        Polar::of(sorted(pole, jet), c - Ivl::from(pole.end()), 0.0)
    }
}

/// `n` even steps from `a` to `b`, both ends as given.
fn evenly(a: f64, b: f64, n: u8) -> impl Iterator<Item = f64> {
    (0..=n).map(move |i| {
        if i == 0 {
            a
        } else if i == n {
            b
        } else {
            a + (b - a) * (f64::from(i) / f64::from(n))
        }
    })
}

/// A jet's point and its partials along the pole's side and across it.
fn sorted(pole: &PoleFactor, [p, pu, pv]: [[Ivl; 3]; 3]) -> [[Ivl; 3]; 3] {
    match pole.across() {
        ParamAxis::U => [p, pv, pu],
        ParamAxis::V => [p, pu, pv],
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::FRAC_PI_4;

    use scx_num::fmath::{cos, sin};
    use scx_num::interval::Ivl;
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::closure::{Tol, closes};
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

    use super::Beside;

    use crate::Flaw;
    use crate::health::NET_TOL;
    use crate::health::crossing::self_crossing;

    /// `S = A + λ Q(u) + λ² H(u) n`, `λ = 1 - v`: `Q` the unit circle's arc `arcs` quarter turns long,
    /// `H` of the control heights `h`, sized `size`, the axis `n` leant by `lean` about `(1, 1, 0)`,
    /// `A = (31.7, -84.3, 12.9)`. The points of the pole are moved by `off` roundings to and fro.
    fn fan(arcs: u8, h: impl Fn(f64) -> f64, size: f64, lean: f64, off: f64) -> NurbsSurface<3> {
        let half = FRAC_PI_4;
        let (s, k) = (sin(lean), cos(lean));
        let r = core::f64::consts::FRAC_1_SQRT_2;
        let put = |[x, y, z]: [f64; 3]| {
            let along = (x + y) * r;
            let (a, b) = ((x - y) * r, z);
            let (a, b) = (a * k - b * s, a * s + b * k);
            [
                31.7 + size * (along + a) * r,
                -84.3 + size * (along - a) * r,
                12.9 + size * b,
            ]
        };
        let (mut p, mut w) = (Vec::new(), Vec::new());
        for i in 0..=2 * arcs {
            let t = f64::from(i) * half;
            let c = if i % 2 == 1 { cos(half) } else { 1.0 };
            let (x, y) = (cos(t) / c, sin(t) / c);
            p.push(put([x, y, h(f64::from(i) - f64::from(arcs))]));
            p.push(put([0.5 * x, 0.5 * y, 0.0]));
            let e = off * f64::EPSILON * if i % 2 == 0 { 64.0 } else { -64.0 };
            p.push(core::array::from_fn(|c| put([0.0; 3])[c] + e));
            w.extend([c; 3]);
        }
        let n = usize::from(2 * arcs + 1);
        let inner = (1..arcs).flat_map(|i| [f64::from(i) / f64::from(arcs); 2]);
        let knots = [0.0; 3].into_iter().chain(inner).chain([1.0; 3]).collect();
        NurbsSurface::new(
            KnotVector::new(2, knots).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(n, 3, p).unwrap(),
            Some(Net::new(n, 3, w).unwrap()),
        )
        .unwrap()
    }

    /// The net and what else its numbers may be: raised along the pole, and turned over.
    fn forms(s: &NurbsSurface<3>) -> [NurbsSurface<3>; 4] {
        let raised = s.elevate(ParamAxis::U, 1).unwrap();
        let across = s.elevate(ParamAxis::V, 1).unwrap();
        [
            s.clone(),
            raised.reversed(ParamAxis::V),
            across,
            s.swapped(),
        ]
    }

    #[test]
    fn a_pole_is_no_crossing() {
        // a bowl from a quarter turn to a whole one, its pole one point or a rounding apart
        for arcs in [1, 2, 3, 4] {
            for size in [0.5, 7.3, 200.0] {
                for lean in [0.0, 0.7] {
                    for off in [0.0, 1.0] {
                        let s = fan(arcs, |_| -0.4, size, lean, off);
                        for (i, s) in forms(&s).into_iter().enumerate() {
                            let found = self_crossing(&s, 0.0, NET_TOL);
                            assert_eq!(found, None, "{arcs} {size} {lean} {off} {i}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_crossing_that_runs_from_a_pole_is_found() {
        // one turn and a quarter, its height the same half a turn either side of the middle: the two
        // ends of the sheet pass through each other along a line from the pole to the rim. At the arcs'
        // joints (odd `t`) the height is halfway between those either side, so the sheet is smooth there
        let height = |t: f64| {
            let joint = t.abs() < 5.0 && t % 2.0 != 0.0;
            0.02 * (t * t + if joint { 1.0 } else { 0.0 })
        };
        for size in [0.5, 7.3, 200.0] {
            for lean in [0.0, 0.7] {
                for off in [0.0, 1.0] {
                    let s = fan(5, height, size, lean, off);
                    for (i, s) in forms(&s).into_iter().enumerate() {
                        let found = self_crossing(&s, 0.0, NET_TOL);
                        assert!(
                            matches!(found, Some(Flaw::SelfIntersecting { .. })),
                            "{size} {lean} {off} {i}: {found:?}"
                        );
                    }
                }
            }
        }
    }

    /// A net whose ends along the pole's side are 2^-22 apart, within the tolerance of closed, passes
    /// through itself in that step, half a unit from the pole.
    #[test]
    fn a_crossing_in_the_step_of_a_seam_is_no_pole() {
        let h = 1.0 / f64::from(1_u32 << 21);
        let rows = [
            [1.0, 0.0, 0.0],
            [1.0, h, h],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [-1.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, -0.5 * h, h],
            [1.0, 0.5 * h, 0.0],
        ];
        let p = (rows.iter())
            .flat_map(|&[x, y, z]| [[x, y, z], [0.5 * x, 0.5 * y, 0.0], [0.0; 3]])
            .collect();
        let knots = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 8.0];
        let s = NurbsSurface::new(
            KnotVector::new(1, knots.to_vec()).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 3, p).unwrap(),
            None,
        )
        .unwrap();
        assert!(closes(&s, ParamAxis::U, Tol::Within(NET_TOL)));
        let at = [[0.25, 0.5], [7.75, 0.5]];
        let [a, b] = at.map(|[u, v]| s.jet::<1>([u, v], [Approach::Above; 2]).unwrap().point());
        assert_eq!(a, b, "the net meets itself there");
        let (poles, floor) = (Beside::new(&s), [0.125, 1.0 / 64.0]);
        assert_eq!(poles.poles.len(), 1);
        let v = Ivl::new(0.5, 1.0);
        let parts = [[Ivl::new(7.5, 8.0), v], [Ivl::new(0.0, 0.5), v]];
        assert!(!poles.clear(&parts, floor, NET_TOL));
        let along = [
            vec![Ivl::new(7.75, 8.0), Ivl::new(0.0, 0.25)],
            vec![Ivl::from(0.5)],
        ];
        assert!(!poles.is_at(at, &along, floor, NET_TOL));
        // either part alone is one to one but at the pole
        assert!(parts.iter().all(|&p| poles.clear(&[p], floor, NET_TOL)));
    }

    /// A whole turn about its pole, its ends one line to rounding: the boxes either side of the cut.
    #[test]
    fn a_true_closed_fan_is_cleared_across_its_cut() {
        for size in [0.5, 7.3, 200.0] {
            for off in [0.0, 1.0] {
                let s = fan(4, |_| -0.4, size, 0.7, off);
                let v = Ivl::new(0.5, 1.0);
                let parts = [[Ivl::new(0.875, 1.0), v], [Ivl::new(0.0, 0.125), v]];
                let floor = [1.0 / 64.0; 2];
                assert!(
                    Beside::new(&s).clear(&parts, floor, NET_TOL),
                    "{size} {off}"
                );
            }
        }
    }
}
