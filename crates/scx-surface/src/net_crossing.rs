// Written for solidcorex. Apache-2.0.
//! Where a curve crosses a NURBS net near a known place: a certified local solve (PF2242).
//!
//! A caller that has located a crossing on a surface standing in for the net (a plane or
//! cylinder the net is proved within a bound of, PF907) holds the crossing's `t` and the
//! net's foot there, but the point lies on the stand-in, off the net by up to that bound.
//! [`net_crossing`] moves it onto the net: Newton on `F(u, v, t) = S(u, v) - C(t)` from the
//! given start, then Krawczyk's test ([`krawczyk_region`]) over a box about Newton's root,
//! with `F` and its columns `(S_u, S_v, -C')` enclosed over the box (the net's partials over
//! its pieces, [`NurbsSurface::partials_over_lifted`], hulled across the knot lines, on both
//! sides of a closed net's cut where the box passes it and the ends meet there, row PF9189; the
//! curve's [`Curve::enclose_derivs_over`]). A proved box holds exactly one crossing of the
//! curve with the net; the answer is its middle, the curve's point there, and the box's reach
//! in space as the bound. [`net_crossing`] also takes a start already on the net within the gap
//! a foot is known to as the crossing's place, which proves no root; a caller that infers
//! from the crossing that there is one asks [`net_root`], which answers proved roots only.
//!
//! A start whose system is singular there (the curve tangent to the net) or whose box is not
//! proved is not answered: no other start, step or box is tried (no retry). The caller
//! decides the route from the hit's kind, up front, and refuses by name where a crossing is
//! not proved.

use core::convert::Infallible;

use scx_algo::krawczyk::{Invert, Linearised, krawczyk_region, newton};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

/// Where a curve crosses a NURBS net: a proved root, or a start on the net within the gap a
/// foot is known to ([`net_crossing`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NetCrossing {
    /// The curve's parameter: the middle of the proved box's `t` side, or the end of the
    /// curve's interval that side holds; the start's, where that is the answer.
    pub t: f64,
    /// The net's parameters: the middle of the proved box's `(u, v)` sides, or the start's.
    pub uv: Point2,
    /// The curve's point at `t` (the net's foot may lie past the net's domain, on its end
    /// pieces continued, where the crossing is outside the face).
    pub point: Point3,
    /// For a proved root, how far, in mm, the crossing may lie from `point`: the reach of the
    /// proved box's `t` side through the curve's derivative over it, and how far `point` may
    /// lie from the curve's own at `t` (its evaluation's rounding). For a start, and for an end
    /// of the interval where that is less, how far the net's point at `uv` may lie from `point`;
    /// that says nothing of how far along the curve a crossing is, or, for a start, that there is
    /// one.
    pub bound: f64,
}

/// A crossing [`net_root`] proved: Krawczyk's box holds a root of the curve and the net (its
/// end pieces continued past the sides it does not repeat over), the only one in that box.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NetRoot {
    /// The crossing, on the curve whatever part of it the caller asks about.
    pub crossing: NetCrossing,
    /// The proved box's `(u, v)` sides, which hold the root's parameters.
    pub uv_box: Extent2d,
    /// The proved box's `t` side, which holds the root's parameter on the curve.
    pub t_box: Extent1d,
}

impl NetRoot {
    /// The crossing on `curve` (the one the root was proved on) over `interval`: `None` where
    /// it is proved past an end. One whose box holds an end is at that end within the box (a
    /// hit at the edge's vertex, its `t` a rounding past it).
    #[must_use]
    pub fn over(&self, curve: &Curve, interval: Extent1d) -> Option<NetCrossing> {
        if self.t_box.max() < interval.min() || self.t_box.min() > interval.max() {
            return None;
        }
        let x = self.crossing;
        let t = x.t.clamp(interval.min(), interval.max());
        if t == x.t {
            return Some(x);
        }
        // both places are in the box, whose reach the bound holds
        let point = curve.point(t);
        let bound = (x.bound + evaluation_gap(curve, t, point)).next_up();
        (bound.is_finite() && point.is_finite()).then_some(NetCrossing {
            t,
            point,
            bound,
            ..x
        })
    }
}

type V3 = [Ivl; 3];

/// The net as the solve reads it: along a direction with a period, over all its copies, each
/// parameter taken to the net's own knots ([`NurbsSurface::partials_over_lifted`]).
///
/// The test needs one continuous surface over its box. Where a closed net's two ends are the same
/// to the bit, that is the net across its cut too. Where they are apart at all
/// ([`NurbsSurface::cut_gap`]) the net jumps there, and a line may pass through the step: no bound
/// on the step gives a root. There the root is proved on the copy the start is on, its end pieces
/// carried on past its ends, and is the net's only where its box lies on that copy
/// ([`Read::holds`]).
struct Read<'n> {
    net: &'n NurbsSurface<3>,
    /// The axes whose cut a box may pass, the ends being the same there.
    over_cut: [bool; 2],
    /// The copy read, in whole periods from the net's own by axis, where an end is apart.
    copy: Option<[f64; 2]>,
}

impl<'n> Read<'n> {
    /// The net for single points, and boxes that pass no cut.
    const fn plain(net: &'n NurbsSurface<3>) -> Self {
        Self {
            net,
            over_cut: [false; 2],
            copy: None,
        }
    }

    /// The net to prove a root about `uv`: across the cuts `uv` is beside, by the root of the
    /// rounding of a period, where every end is met to the bit, else on the copy `uv` is on. A box
    /// that reaches a cut from farther off is not read ([`system`]). `None` where that copy cannot
    /// be told.
    fn about(net: &'n NurbsSurface<3>, uv: [f64; 2]) -> Option<Self> {
        let mut out = Self::plain(net);
        let axes = || [ParamAxis::U, ParamAxis::V].into_iter().zip(uv);
        let torn =
            |(axis, _)| net.period(axis).is_some() && net.cut_gap(axis).is_none_or(|g| g > 0.0);
        if axes().any(torn) {
            let mut copy = [0.0; 2];
            for ((axis, x), k) in axes().zip(&mut copy) {
                let (a, b) = net.knot_vector(axis).ends();
                if net.period(axis).is_none() || (a <= x && x <= b) {
                    continue;
                }
                if !net.period_meets_knots(axis) {
                    return None;
                }
                *k = *net.copies_met(axis, x, x)?.start() as f64;
            }
            out.copy = Some(copy);
            return Some(out);
        }
        for ((axis, x), over) in axes().zip(&mut out.over_cut) {
            let Some(p) = net.period(axis) else { continue };
            let turns = (x - net.knot_vector(axis).ends().0) / p;
            *over = (turns - turns.round()).abs() <= f64::EPSILON.sqrt();
        }
        Some(out)
    }

    /// The box `uv` in the parameters of the net's own knots, from the copy `copy`.
    fn home(&self, copy: [f64; 2], uv: [Ivl; 2]) -> [Ivl; 2] {
        let [(u, ku), (v, kv)] = [(uv[0], copy[0]), (uv[1], copy[1])];
        [
            self.net.param_domain(ParamAxis::U).turned_back(u, ku),
            self.net.param_domain(ParamAxis::V).turned_back(v, kv),
        ]
    }

    /// Whether a root proved in the box `uv` is the net's: where one copy is read, the box lies on
    /// it. A copy's end is the next one's start, read there by one of the two rows: on it only for
    /// the net's own.
    fn holds(&self, uv: [Ivl; 2]) -> bool {
        let Some(copy) = self.copy else { return true };
        let axes = [ParamAxis::U, ParamAxis::V].into_iter();
        axes.zip(self.home(copy, uv))
            .zip(copy)
            .all(|((axis, t), k)| {
                let (a, b) = self.net.knot_vector(axis).ends();
                self.net.period(axis).is_none()
                    || (a < t.lo && t.hi < b)
                    || (k == 0.0 && a <= t.lo && t.hi <= b)
            })
    }

    /// The partials over the box `uv`, `None` where they are not enclosed, or it passes a cut that
    /// is not read across.
    fn partials(&self, uv: [Ivl; 2], about: About<3>) -> Option<SurfaceJet<[Ivl; 3], 1>> {
        if let Some(copy) = self.copy {
            let own = self.home(copy, uv);
            return self.net.partials_over_continued::<1>(own, 0, about).ok();
        }
        let axes = [ParamAxis::U, ParamAxis::V].into_iter().zip(uv);
        let passes = axes.zip(self.over_cut).any(|((axis, t), over)| {
            !over
                && self.net.period(axis).is_some()
                && self.net.own_parts(axis, t).is_none_or(|own| own.len() > 1)
        });
        if passes {
            return None;
        }
        self.net.partials_over_lifted::<1>(uv, about).ok()
    }
}

/// `F = S - C` over the box `x = (u, v, t)`, and its columns `(S_u, S_v, -C')`, about the
/// point `o` (the curve's at the start, so the values stay small); `None` where an enclosure
/// is not finite or the net's partials are not enclosed there ([`Read`]).
fn system(net: &Read<'_>, curve: &Curve, x: &V3, o: [f64; 3]) -> Option<(V3, [V3; 3])> {
    let [u, v, t] = *x;
    let j = net.partials([u, v], About::Point(o))?;
    let (s, su, sv) = (j.point(), j.get(1, 0)?, j.get(0, 1)?);
    let c = curve.enclose_derivs_over::<1>(t);
    let [d] = c.d;
    let p = c.point;
    let [o0, o1, o2] = o;
    let [s0, s1, s2] = s;
    let f = [
        s0 - (p.x - Ivl::from(o0)),
        s1 - (p.y - Ivl::from(o1)),
        s2 - (p.z - Ivl::from(o2)),
    ];
    let minus = [
        Ivl::from(0.0) - d.x,
        Ivl::from(0.0) - d.y,
        Ivl::from(0.0) - d.z,
    ];
    let ok = |a: &V3| a.iter().all(|x| x.is_finite());
    (ok(&f) && ok(&su) && ok(&sv) && ok(&minus)).then_some((f, [su, sv, minus]))
}

/// The diagonal of the box of `net`'s control points (`nurbs_invert`'s size of the problem).
fn diagonal(net: &NurbsSurface<3>) -> f64 {
    Extent3d::hull(net.points().points().iter().map(|&p| Point3::from(p)))
        .map_or(f64::INFINITY, |b| b.size().length())
}

/// How far `point`, evaluated on `curve` at `t`, may lie from the curve's own point there.
fn evaluation_gap(curve: &Curve, t: f64, point: Point3) -> f64 {
    let p = curve.enclose_derivs_over::<0>(Ivl::from(t)).point;
    let off = [
        p.x - Ivl::from(point.x),
        p.y - Ivl::from(point.y),
        p.z - Ivl::from(point.z),
    ];
    1.75 * off.iter().fold(0.0_f64, |m, x| m.max(x.mag()))
}

/// A crossing of `curve` (over `interval`) with `net` near the start `(t, uv)`: the start
/// itself where it is on the net, else [`net_root`]'s where that is not past the interval. One proved
/// past an end is at that end where the end is proved within `reach` of the net, the distance at which
/// the caller takes a point and the net to touch: the answer's bound is that distance (row `PF10049`:
/// two blocks side by side on nets 7e5 mm out, an edge of one starting 1.2e-10 mm past the
/// other's wall, by a coordinate's rounding). So is one proved in a box about the end that is wider
/// than `reach`, as of a curve that crosses the net at some 1e-5 rad 1e4 mm out: where the end itself is
/// proved that near the net, that distance is its bound. With a `reach` of zero the interval is kept to.
///
/// So a bound at an end says how near the net the end is, not how near the crossing: where the two run
/// beside each other the crossing may lie farther along the curve than that. A caller that wants the
/// crossing's own place asks [`net_root`] and [`NetRoot::over`], whose bound is the root's box.
///
/// A start whose curve point lies on the net at `uv` within the gap a certified foot is
/// known to (`GAP_REL` of the control net's diagonal, as `Surface::invert` proves it) is the
/// crossing's place already: no solve places it closer than the foot that gave `uv`, and the
/// answer is the start, its bound that enclosed distance. This is decided before any solve,
/// from the start alone; it is where the solve has no footing too (a start at a net's pole
/// or on a collapsing side, where `S_u` or `S_v` vanishes and the system is singular).
#[must_use]
pub fn net_crossing(
    curve: &Curve,
    interval: Extent1d,
    net: &NurbsSurface<3>,
    t: f64,
    uv: Point2,
    reach: f64,
) -> Option<NetCrossing> {
    let start = curve.point(t);
    let o = [start.x, start.y, start.z];
    if !o.iter().all(|c| c.is_finite()) {
        return None;
    }
    // perf: one enclosure of the system at the start, and one pass over the control points.
    let (f0, _) = system(&Read::plain(net), curve, &[uv.x, uv.y, t].map(Ivl::from), o)?;
    let off = f0
        .iter()
        .fold(0.0_f64, |m, x| m + x.mag() * x.mag())
        .sqrt()
        .next_up();
    if off <= crate::nurbs_invert::GAP_REL * diagonal(net) {
        let bound = (off + evaluation_gap(curve, t, start)).next_up();
        return (t >= interval.min() && t <= interval.max()).then_some(NetCrossing {
            t,
            uv,
            point: start,
            bound,
        });
    }
    let root = net_root(curve, net, t, uv)?;
    let x = root
        .over(curve, interval)
        .or_else(|| at_end(root.crossing, curve, interval, reach))?;
    let ends = x.t == interval.min() || x.t == interval.max();
    if !ends || x.bound <= reach || reach <= 0.0 {
        return Some(x);
    }
    // The box of a root is as long as the two run beside each other within its rounding: at an end
    // the distance asked is the end's own, where that is within the reach. Else the root keeps its
    // own bound.
    Some(match apart(net, curve, &x) {
        Some(bound) if bound <= reach => NetCrossing { bound, ..x },
        _ => x,
    })
}

/// No less than the distance from the curve's point at `x.t` to the net's at `x.uv`; `None` where the
/// two are not enclosed.
fn apart(net: &NurbsSurface<3>, curve: &Curve, x: &NetCrossing) -> Option<f64> {
    let o = [x.point.x, x.point.y, x.point.z];
    let (f, _) = system(
        &Read::plain(net),
        curve,
        &[x.uv.x, x.uv.y, x.t].map(Ivl::from),
        o,
    )?;
    // (rounded up at every step, a square too small to be a number counted as the least one)
    let off = f.iter().fold(0.0_f64, |m, d| {
        (m + (d.mag() * d.mag()).next_up()).next_up()
    });
    Some((off.sqrt().next_up() + evaluation_gap(curve, x.t, x.point)).next_up())
}

/// The crossing `x` of `curve`, proved past an end of `interval`, at that end: `None` where the end is
/// not proved within `reach` of it, both points' own distances from the curve counted.
fn at_end(x: NetCrossing, curve: &Curve, interval: Extent1d, reach: f64) -> Option<NetCrossing> {
    let t = x.t.clamp(interval.min(), interval.max());
    let point = curve.point(t);
    let way = (point - x.point).length() * (1.0 + 8.0 * f64::EPSILON);
    let bound = (x.bound + way + evaluation_gap(curve, t, point)) * (1.0 + 4.0 * f64::EPSILON);
    (bound <= reach).then_some(NetCrossing {
        t,
        point,
        bound,
        ..x
    })
}

/// The crossing of `curve` with `net` that Newton reaches from the start `(t, uv)`, proved by
/// Krawczyk's test (module docs): the only one in its box, but not said to be the nearest to
/// the start, nor to be on any part of the curve ([`NetRoot::over`]). `None` where Newton does
/// not settle, the system is singular at its root (a tangent contact), or the box is not
/// proved; that says nothing of whether, or where, there is a crossing. How near the start is
/// to the net proves nothing either: a curve grazing the net passes that near it far from any
/// crossing, or without one.
#[must_use]
pub fn net_root(curve: &Curve, net: &NurbsSurface<3>, t: f64, uv: Point2) -> Option<NetRoot> {
    let start = curve.point(t);
    let o = [start.x, start.y, start.z];
    if !o.iter().all(|c| c.is_finite()) {
        return None;
    }
    let plain = &Read::plain(net);
    let at = |y: [f64; 3]| -> Result<Linearised<3>, Infallible> {
        Ok(system(plain, curve, &y.map(Ivl::from), o)
            .map(|(f, cols)| (f.map(Ivl::mid), cols.map(|c| c.map(Ivl::mid)))))
    };
    let root = newton([uv.x, uv.y, t], at).ok().flatten()?;
    let [ru, rv, _] = root;
    let net = &Read::about(net, [ru, rv])?;
    let (_, cols) = system(net, curve, &root.map(Ivl::from), o)?;
    let c = cols.map(|c| c.map(Ivl::mid)).inverse_of_columns()?;
    let value = |y: V3| -> Result<_, Infallible> { Ok(system(net, curve, &y, o).map(|(f, _)| f)) };
    let jacobian =
        |y: V3| -> Result<_, Infallible> { Ok(system(net, curve, &y, o).map(|(_, c)| c)) };
    let proved = krawczyk_region(root, c, value, jacobian).ok().flatten()?;
    let [u, v, ts] = proved.root;
    if !net.holds([u, v]) {
        return None;
    }
    let (_, [_, _, minus]) = system(net, curve, &proved.root, o)?;
    // |C(t) - C(t*)| <= |t - t*| |C'| per component over the proved box; sqrt 3 for the
    // three components, rounded up past the operations' roundings.
    let mag = |a: &V3| a.iter().fold(0.0_f64, |m, x| m.max(x.mag()));
    let motion = 1.75 * (ts.hi - ts.lo).next_up() * mag(&minus);
    let t = ts.mid();
    let point = curve.point(t);
    let bound = (motion + evaluation_gap(curve, t, point)).next_up();
    let uv_box = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
    let t_box = Extent1d::new(ts.lo, ts.hi)?;
    (bound.is_finite() && point.is_finite()).then(|| NetRoot {
        crossing: NetCrossing {
            t,
            uv: Point2::new(u.mid(), v.mid()),
            point,
            bound,
        },
        uv_box,
        t_box,
    })
}

#[cfg(test)]
mod tests;
