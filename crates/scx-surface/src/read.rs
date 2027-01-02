// Written for solidcorex. Apache-2.0.
//! The surface a query reads a face as: a procedural face through its certified net when the
//! net is close enough, else the surface itself (BO32, `BO32c`, `BO32f`). One rule for every
//! caller (the Boolean's face-face stage and contact, the body query's ray cast and pick).

use std::borrow::Cow;
use std::sync::Arc;

use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

use crate::Surface;
use crate::error::SurfaceError;

/// `uv` with each periodic direction it spans a whole period or more of replaced by the
/// surface's own period, `[base, base + period]`. A face's box is a rounded-out enclosure,
/// so a face that closes around the surface (a whole cylinder wall) has one a few ulps wider
/// than the period, which the surface's NURBS image refuses. A face covers each point of
/// its surface once, so the period covers it whole; the general intersector's answer is in
/// 3D, so nothing downstream reads which window it was traced in.
///
/// A bounded direction is cut back to the domain the same way: a NURBS surface has no
/// points past its knots and a sphere none past its poles, and the few ulps a rounded box
/// pokes past them left the patch enclosure and the NURBS image nothing to read (BO23). A
/// direction bounded at one end is cut back at that end: a cone has no points past its
/// apex, and a face running to the apex has a box a few ulps past it, which the cone's
/// NURBS image refuses (PF1032).
///
/// A periodic direction shorter than the period whose end lies a rounding past a seam
/// (`base` plus a whole number of periods) is cut back to that seam the same way: a face
/// that starts at the seam has a box a few ulps across it, and the strip past it is a piece
/// of no width on the far side of the NURBS image's knot there, which no trace reads
/// (PF1280: 23057, a revolved face starting at its profile's seam). Only a procedural
/// surface's: its NURBS image is built over the window, while a NURBS surface reads on any
/// copy of its closed net (PF826), and cutting its window puts a curve that crosses the
/// seam on the window's rim (scx-weld's two-edge corner refused there).
///
/// The period of a NURBS surface ends at its last knot, read from the knots: `base + period` is
/// rounded twice, and where the numbers about the last knot are further apart than its last spans
/// are wide it stands before them, so a period ending there left those spans out. A window shorter
/// than the period is as given, also one that ends at that rounded end: a face's box ends there only
/// where the face does ([`up_to_cut`]).
#[must_use]
pub fn one_period(s: &Surface, uv: Extent2d) -> Extent2d {
    let d = s.domain();
    let procedural = matches!(s, Surface::Procedural(_));
    let knots = match s {
        Surface::Nurbs(net) => Some(net.domain()),
        _ => None,
    };
    let axis = |dom: ParamDomain, e: Extent1d, knots: Option<Extent1d>| match dom {
        ParamDomain::Periodic { period, base, .. } if e.length() >= period => knots
            .or_else(|| Extent1d::new(base, base + period))
            .unwrap_or(e),
        ParamDomain::Periodic { period, base, .. } if period > 0.0 && procedural => {
            let seam = |x: f64| base + ((x - base) / period).round() * period;
            let rounding =
                |x: f64, at: f64| (x - at).abs() <= 16.0 * f64::EPSILON * (period + at.abs());
            let (lo, hi) = (seam(e.min()), seam(e.max()));
            let lo = if lo > e.min() && lo < e.max() && rounding(e.min(), lo) {
                lo
            } else {
                e.min()
            };
            let hi = if hi < e.max() && hi > lo && rounding(e.max(), hi) {
                hi
            } else {
                e.max()
            };
            Extent1d::new(lo, hi).unwrap_or(e)
        }
        ParamDomain::Bounded(b) => e.intersect(b).unwrap_or(e),
        ParamDomain::AtLeast { from, .. } if e.min() < from => {
            Extent1d::new(from, e.max()).unwrap_or(e)
        }
        ParamDomain::AtMost { to, .. } if to < e.max() => Extent1d::new(e.min(), to).unwrap_or(e),
        _ => e,
    };
    let u = axis(
        d.u,
        uv.x_interval(),
        knots.as_ref().map(Extent2d::x_interval),
    );
    let v = axis(
        d.v,
        uv.y_interval(),
        knots.as_ref().map(Extent2d::y_interval),
    );
    Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap_or(uv)
}

/// `uv` without what its ends pass the cut of a direction with a period by only a rounding
/// ([`ParamDomain::up_to_cut`]). A direction with no period is as given.
///
/// `None` where nothing is left: the whole box lies past one cut, before the first knot or after the
/// end of the period, by no more than that rounding. It does not say that what was boxed is empty:
/// that lies just past the seam, on the next copy of the surface. A caller that can read any copy keeps
/// the box it has; one that reads within the surface's own knots has no box to read there, and must
/// refuse or leave it undecided, not take it for a face with nothing on it. A box that reaches from
/// there to the cut is not `None`: it is left with no width, on the cut.
///
/// The upper cut of a NURBS surface is where its own copy ends ([`NurbsSurface::period_end`]): at its
/// last knot, where the base and the period round to less. What lies between the two is on the
/// surface's own knots and is kept, so a box cut once ends where it did when it is cut again.
#[must_use]
pub fn up_to_cut(s: &Surface, uv: Extent2d) -> Option<Extent2d> {
    let d = s.domain();
    let axis = |along: ParamAxis, dom: ParamDomain, e: Extent1d| {
        let (lo, hi) = dom.up_to_cut(e.min(), e.max());
        let end = match s {
            Surface::Nurbs(net) if hi < e.max() => net.period_end(along),
            _ => None,
        };
        (lo, end.map_or(hi, |end| e.max().min(end)))
    };
    let (u, v) = (
        axis(ParamAxis::U, d.u, uv.x_interval()),
        axis(ParamAxis::V, d.v, uv.y_interval()),
    );
    Extent2d::from_bounds(u.0, v.0, u.1, v.1)
}

/// The surface a curve or another face is intersected with for `surface` over `uv`, and the
/// gap that adds. A procedural face is read through its net, as the pin reads its screw
/// walls (they are their nets there): the net and the definition share their `uv`, and the
/// net's bound holds where its knots' box covers `uv`. Its certificate is the net's
/// ([`Procedural::net_over`](crate::Procedural::net_over): certified, or a fit's
/// conservative upper bound), and the read is taken only when it lies within `zone`, so the
/// face's points stay one with the net's; the caller widens its reach by the gap. Any
/// other surface, or a net past `zone` or short of `uv` by more than that, is read as itself with
/// no gap (a procedural one is then refused by the intersector's own name): a box a little past
/// the net's edge is read through the net cut back to it, the strip in the gap (row `PF8450`). The net is asked of `uv`
/// as the intersector reads it, each direction cut to one period or the domain
/// ([`one_period`]): a face that closes around a screw wall's profile has a box a few ulps
/// past the net's knots, and the net covers the period whole (CO33).
/// A box across the seam of a wall whose net repeats is read on the net's copies (row `PF11101`).
///
/// A net fitted without its proof states an estimate and no bound
/// ([`Procedural::pad_is_estimate`]). Under [`Proofs::Prove`] its gap is proved at the first
/// ask ([`Procedural::proved_gap`], charged to `budget` at every one) and the net is read only
/// where the proof comes within `zone` (row PF7071): what the fit's samples missed is then no
/// longer read as absent. A mode that takes the estimate as stated
/// ([`Procedural::stated_estimate`]) reads the net on it, which the fitted face owes
/// ([`Owed::OffsetFit`](scx_num::cert::Owed::OffsetFit)), and a caller that records it says so.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] and [`SurfaceError::Stopped`], from that proof alone.
///
/// [`Procedural::pad_is_estimate`]: crate::Procedural::pad_is_estimate
/// [`Procedural::proved_gap`]: crate::Procedural::proved_gap
/// [`Procedural::stated_estimate`]: crate::Procedural::stated_estimate
pub fn read_as<'s>(
    surface: &'s Surface,
    uv: &Extent2d,
    zone: f64,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Cow<'s, Surface>, f64), SurfaceError> {
    if let Surface::Procedural(p) = surface
        && p.pad_is_estimate()
        && p.stated_estimate(proofs).is_none()
        && through_net(surface, p, uv, zone, p.net_pad()).is_some()
    {
        // perf: the certificate of the whole net, once a face (docs/research/88 "PF7071 as
        // built")
        let gap = p.proved_gap(budget, stop)?;
        let read = through_net(surface, p, uv, zone, gap);
        return Ok(read.unwrap_or((Cow::Borrowed(surface), 0.0)));
    }
    Ok(read_stated(surface, uv, zone))
}

/// [`read_as`] with a net's pad taken as it is stated, an estimate too: for a sampled arm, whose
/// result owes its own decision, and for a caller that asks itself whether the pad is a bound
/// ([`Procedural::pad_is_estimate`](crate::Procedural::pad_is_estimate)).
#[must_use]
pub fn read_stated<'s>(surface: &'s Surface, uv: &Extent2d, zone: f64) -> (Cow<'s, Surface>, f64) {
    let read = match surface {
        Surface::Procedural(p) => through_net(surface, p, uv, zone, p.net_pad()),
        _ => None,
    };
    read.unwrap_or((Cow::Borrowed(surface), 0.0))
}

/// The net of `p` (`surface`'s) standing for it over `uv`, `pad` its distance from the
/// definition over its knots' box, and the gap that adds; `None` where it does not cover `uv`
/// or the gap is past `zone`.
fn through_net<'s>(
    surface: &Surface,
    p: &crate::Procedural,
    uv: &Extent2d,
    zone: f64,
    pad: f64,
) -> Option<(Cow<'s, Surface>, f64)> {
    let window = one_period(surface, *uv);
    let read = p.net_over(&window).map(|(net, _)| (net, pad)).or_else(|| {
        let (cut, strip) = past_the_seam(surface, p.net(), window)?;
        p.net_over(&cut).map(|(net, _)| (net, pad + strip))
    });
    if let Some((net, bound)) = read
        && bound <= zone
    {
        return Some((Cow::Owned(Surface::Nurbs(Arc::clone(net))), bound));
    }
    // A box a whole number of periods from the net's knots (a face on a turned wall
    // whose first side sits on the seam, read one period up): the same points a period
    // on, so the net with its knots moved by those periods is the surface there, exactly.
    if let Some((shifted, gap)) = whole_periods(surface, p, window)
        && pad + gap <= zone
    {
        return Some((Cow::Owned(Surface::Nurbs(Arc::new(shifted))), pad + gap));
    }
    if pad <= zone && on_its_copies(p.net(), &window) {
        return Some((Cow::Owned(Surface::Nurbs(Arc::clone(p.shared_net()))), pad));
    }
    let (cut, strip) = past_the_edge(surface, p, window)?;
    let (net, _) = p.net_over(&cut)?;
    let bound = (Ivl::from(pad) + Ivl::from(strip)).hi;
    (bound <= zone).then(|| (Cow::Owned(Surface::Nurbs(Arc::clone(net))), bound))
}

/// Whether `net` holds every place of the box `uv` on its own knots or, in a direction it carries a
/// period in ([`NurbsSurface::period`]), on a copy of them a period on: a face across the seam of a
/// wall that closes on itself, where the wall's own points repeat as the net's do. The net is then
/// the wall there as it is on its knots, and a reader of a repeating net takes such a box as it is
/// (row `PF11101`).
fn on_its_copies(net: &NurbsSurface<3>, uv: &Extent2d) -> bool {
    let (u, v) = (uv.x_interval(), uv.y_interval());
    [(ParamAxis::U, u), (ParamAxis::V, v)]
        .into_iter()
        .all(|(axis, e)| net.own_parts(axis, Ivl::new(e.min(), e.max())).is_some())
}

/// Row `PF8450`: a box `uv` that pokes past the edges of the net's knots' box, where the
/// definition runs on: the box cut back to the net, and a bound on how far a point of the strips
/// cut off lies from the box kept. A rail that ends on a pocket's rim or touches it is a fitted
/// curve on the wall, and runs past the wall's net by its fit (`6e-9`) or to a corner that stands
/// off the net's end (`3e-6`). A point past the net is within the strip's width times the
/// definition's greatest speed across the strip of the point on the net's edge on the same line.
/// `None` where the box does not poke past, does not reach the net, or the definition's partials
/// cannot be enclosed.
fn past_the_edge(s: &Surface, p: &crate::Procedural, uv: Extent2d) -> Option<(Extent2d, f64)> {
    let have = p.net().domain();
    let (u, v) = (uv.x_interval(), uv.y_interval());
    let cut = Extent2d::from_bounds(
        u.min().max(have.min().x),
        v.min().max(have.min().y),
        u.max().min(have.max().x),
        v.max().min(have.max().y),
    )?;
    // the farthest a point past `from` of the interval `e` is carried back to it
    let strip = |from: f64, to: f64, along_u: bool| -> Option<Ivl> {
        if to <= from {
            return Some(Ivl::from(0.0));
        }
        let over = |b: [f64; 4]| {
            let b = Extent2d::from_bounds(b[0], b[1], b[2], b[3])?;
            p.defining_jet_over(b).or_else(|| s.swept_jet_over(b))
        };
        let width = Ivl::from(to) - Ivl::from(from);
        let speed = if along_u {
            over([from, v.min(), to, v.max()])?.su
        } else {
            over([u.min(), from, u.max(), to])?.sv
        };
        Some(width * speed.norm())
    };
    let gu = [
        strip(u.min(), cut.x_min(), true)?,
        strip(cut.x_max(), u.max(), true)?,
    ];
    let gv = [
        strip(v.min(), cut.y_min(), false)?,
        strip(cut.y_max(), v.max(), false)?,
    ];
    let gap = (Ivl::from(gu[0].hi.max(gu[1].hi)) + Ivl::from(gv[0].hi.max(gv[1].hi))).hi;
    (gap > 0.0).then_some((cut, gap))
}

/// [`read_as`]'s read of a box `uv` that lies a whole number of periods from the net's knots'
/// box in a periodic direction: the net with that direction's knots moved by those periods
/// (the surface's points a period on are its own, so the moved net stands for the surface
/// over `uv` as the net does over the box moved back), and what that adds to the net's gap (0, or
/// [`past_the_seam`]'s strip where the moved-back box pokes a little past a period's end).
/// `None` where no direction is so placed or the moved-back box is not read either.
fn whole_periods(
    surface: &Surface,
    p: &crate::Procedural,
    uv: Extent2d,
) -> Option<(NurbsSurface<3>, f64)> {
    let d = surface.domain();
    let net = p.net();
    let have = net.domain();
    let steps = |dom: ParamDomain, e: Extent1d, h: Extent1d| match dom {
        ParamDomain::Periodic { period, .. } if period > 0.0 => {
            let k = ((e.min() - h.min()) / period).round();
            (k != 0.0 && k.is_finite()).then_some(k * period)
        }
        _ => None,
    };
    let du = steps(d.u, uv.x_interval(), have.x_interval());
    let dv = steps(d.v, uv.y_interval(), have.y_interval());
    if du.is_none() && dv.is_none() {
        return None;
    }
    let (su, sv) = (du.unwrap_or(0.0), dv.unwrap_or(0.0));
    let back = Extent2d::from_bounds(
        uv.min().x - su,
        uv.min().y - sv,
        uv.max().x - su,
        uv.max().y - sv,
    )?;
    let gap = if p.net_over(&back).is_some() {
        0.0
    } else {
        let (cut, strip) = past_the_seam(surface, net, back)?;
        p.net_over(&cut)?;
        strip
    };
    let moved = |axis: ParamAxis, by: f64| {
        let kv = net.knot_vector(axis);
        scx_nurbs::KnotVector::new(
            kv.degree(),
            net.knots(axis).iter().map(|k| k + by).collect(),
        )
        .ok()
    };
    let mut shifted = NurbsSurface::remade(
        moved(ParamAxis::U, su)?,
        moved(ParamAxis::V, sv)?,
        net.points().clone(),
        net.weights().cloned(),
        *net.side_origins(),
    )
    .ok()?;
    for axis in [ParamAxis::U, ParamAxis::V] {
        if net.period(axis).is_some() {
            shifted = shifted.with_period(axis).ok()?;
        }
    }
    Some((shifted, gap))
}

/// A box `uv` that pokes past one end of a periodic direction's period `[base, base +
/// period]` while spanning less than the period, on a net that covers the period whole: the
/// box cut back to the period, and a bound on how far a point of the strip cut off lies from
/// the box kept. The strip is the period's other end on the net (the surface is the same a
/// period on), and each of its points is within `delta sup |S_u|` (`S_v` in `v`) of the point
/// on the period's end on the same line, which the box kept holds: `delta` the strip's width
/// rounded up, `|S_u|` enclosed over the strip on the net. A face's box is a rounded-out
/// enclosure, so a face that starts on the seam (a partial revolution's first side at `u =
/// 0`) has one a little past it. `None` where no direction pokes past so, or the partials
/// cannot be enclosed.
fn past_the_seam(s: &Surface, net: &NurbsSurface<3>, uv: Extent2d) -> Option<(Extent2d, f64)> {
    let d = s.domain();
    let have = net.domain();
    let (u, v) = (uv.x_interval(), uv.y_interval());
    let (u, gu) = cut_back(net, d.u, have.x_interval(), u, v, true)?;
    let (v, gv) = cut_back(net, d.v, have.y_interval(), v, u, false)?;
    let gap = (gu + gv).hi;
    (gap > 0.0)
        .then(|| Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()))
        .flatten()
        .map(|b| (b, gap))
}

/// One direction of [`past_the_seam`]: `e` (along `u` where `along_u`, else `v`, with
/// `other` the box's other direction) cut back to the period, and the strip's bound;
/// `e` itself and no gap where it does not poke past so.
fn cut_back(
    net: &NurbsSurface<3>,
    dom: ParamDomain,
    covered: Extent1d,
    e: Extent1d,
    other: Extent1d,
    along_u: bool,
) -> Option<(Extent1d, Ivl)> {
    let none = Some((e, Ivl::from(0.0)));
    let ParamDomain::Periodic { period, base, .. } = dom else {
        return none;
    };
    let top = base + period;
    if !(covered.min() <= base && top <= covered.max()) || e.length() >= period {
        return none;
    }
    // the strip's width rounded up, and the strip at the other end rounded out
    let width = |a: f64, b: f64| (Ivl::from(a) - Ivl::from(b)).hi;
    let (cut, delta, strip) = if e.min() < base && e.max() <= top {
        let delta = width(base, e.min());
        let from = (Ivl::from(top) - Ivl::from(delta)).lo;
        (Extent1d::new(base, e.max())?, delta, Ivl::new(from, top))
    } else if e.max() > top && e.min() >= base {
        let delta = width(e.max(), top);
        let to = (Ivl::from(base) + Ivl::from(delta)).hi;
        (Extent1d::new(e.min(), top)?, delta, Ivl::new(base, to))
    } else {
        return none;
    };
    let other = Ivl::new(other.min(), other.max());
    let (b, along) = if along_u {
        ([strip, other], (1, 0))
    } else {
        ([other, strip], (0, 1))
    };
    let jet = net.partials_over::<1>(b, 0, About::Middle).ok()?;
    let p = jet.get(along.0, along.1)?;
    let speed = Vec3::new(p[0], p[1], p[2]).norm();
    Some((cut, Ivl::from(delta) * speed))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Cylinder;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    /// PF1280: an analytic kind's or a NURBS surface's window a rounding across its seam
    /// is kept (a procedural one's is cut: scx-surface `eval_tp`
    /// `a_revolution_box_a_hair_past_the_seam_is_read_through_its_net`).
    #[test]
    fn only_a_procedural_window_is_cut_at_its_seam() {
        let cyl = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap(),
        );
        let past = Extent2d::from_bounds(-2.0 * f64::EPSILON, 0.0, 1.0, 1.0).unwrap();
        assert_eq!(one_period(&cyl, past), past);
    }

    /// A square tube's net of degree one, closed along `axis`, its corners at the knots `corners`.
    fn tube(axis: ParamAxis, corners: [f64; 5]) -> Surface {
        let kv = |k: &[f64]| scx_nurbs::KnotVector::new(1, k.to_vec()).unwrap();
        let [a, b, c, d, e] = corners;
        let (round, line) = (kv(&[a, a, b, c, d, e, e]), kv(&[0.0, 0.0, 1.0, 1.0]));
        let ring = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let at = |i: usize, j: usize| [ring[i][0], ring[i][1], [0.0, 1.0][j]];
        let (n, m, points, u, v) = match axis {
            ParamAxis::U => {
                let p = (0..10).map(|k| at(k / 2, k % 2)).collect();
                (5, 2, p, round, line)
            }
            ParamAxis::V => {
                let p = (0..10).map(|k| at(k % 5, k / 5)).collect();
                (2, 5, p, line, round)
            }
        };
        let points = scx_nurbs_surface::Net::new(n, m, points).unwrap();
        let net = NurbsSurface::new(u, v, points, None).unwrap();
        Surface::Nurbs(Arc::new(net.with_period(axis).unwrap()))
    }

    /// [`one_period`] of [`tube`]'s window from `lo` to `hi` along `axis`, along it.
    fn read_along(axis: ParamAxis, corners: [f64; 5], [lo, hi]: [f64; 2]) -> [f64; 2] {
        let read = |window: Option<Extent2d>| one_period(&tube(axis, corners), window.unwrap());
        let got = match axis {
            ParamAxis::U => read(Extent2d::from_bounds(lo, 0.0, hi, 1.0)).x_interval(),
            ParamAxis::V => read(Extent2d::from_bounds(0.0, lo, 1.0, hi)).y_interval(),
        };
        [got.min(), got.max()]
    }

    /// A net closed along u or v whose knots go from `-2^40` to `2^-14`: its period rounds to `2^40`
    /// and ends at 0, three spans short of the last knot. The whole period reaches the last knot,
    /// also asked for by a window that is cut to the rounded end.
    #[test]
    fn a_nets_period_ends_at_its_last_knot() {
        let (first, last) = (-fmath::powi(2.0, 40), fmath::powi(2.0, -14));
        assert_eq!(first + (last - first), 0.0);
        let corners = [first, 0.0, last / 4.0, last / 2.0, last];
        for axis in [ParamAxis::U, ParamAxis::V] {
            for to in [last, 0.0] {
                let got = read_along(axis, corners, [first, to]);
                assert_eq!(got, [first, last], "{axis:?}: to {to}");
            }
        }
    }

    /// A window shorter than the period is as given where it ends at the period's rounded end, be
    /// that past the last knot (a part of the next copy is asked for) or before it.
    #[test]
    fn a_window_that_ends_at_the_rounded_period_is_as_given() {
        let (a, unit) = (-fmath::powi(2.0, 40), fmath::powi(2.0, -14));
        for axis in [ParamAxis::U, ParamAxis::V] {
            for (z, cut, from) in [
                (3.0 * unit, 4.0 * unit, 1.5 * unit),
                (unit, 0.0, -1.0),
                (unit, 0.0, a / 2.0),
            ] {
                assert_eq!(a + (z - a), cut);
                let corners = [a, a.next_up(), 0.0, z / 2.0, z];
                let got = read_along(axis, corners, [from, cut]);
                assert_eq!(got, [from, cut], "{axis:?}: last knot {z}");
            }
        }
    }

    /// The box from `lo` to `hi` along `axis`, over the whole of [`tube`]'s other direction.
    fn strip(axis: ParamAxis, [lo, hi]: [f64; 2]) -> Extent2d {
        match axis {
            ParamAxis::U => Extent2d::from_bounds(lo, 0.0, hi, 1.0),
            ParamAxis::V => Extent2d::from_bounds(0.0, lo, 1.0, hi),
        }
        .unwrap()
    }

    /// What of a box lies past the net's own copy by a rounding is taken off, and nothing before its
    /// last knot: also where the first knot and the period round to an end short of that. A box that
    /// runs on past the seam is as given.
    #[test]
    fn a_box_is_cut_no_sooner_than_the_last_knot() {
        let (a, unit) = (-fmath::powi(2.0, 40), fmath::powi(2.0, -14));
        for axis in [ParamAxis::U, ParamAxis::V] {
            for (z, from, to, cut) in [
                // the sum rounds to 0
                (unit, -1.0, unit, unit),
                (unit, -1.0, 1.5 * unit, unit),
                (unit, -1.0, unit / 2.0, unit / 2.0),
                (unit, -1.0, 0.0, 0.0),
                (unit, a, unit, unit),
                (unit, -1.0, 9.0, 9.0),
                // and to 4 units, past the last knot
                (3.0 * unit, -1.0, 3.0 * unit, 3.0 * unit),
                (3.0 * unit, -1.0, 5.0 * unit, 4.0 * unit),
            ] {
                let on = tube(axis, [a, a / 2.0, 0.0, z / 2.0, z]);
                let once = up_to_cut(&on, strip(axis, [from, to])).unwrap();
                assert_eq!(once, strip(axis, [from, cut]), "{axis:?}: {z} {to}");
                assert_eq!(up_to_cut(&on, once), Some(once), "{axis:?}: {z} {to}");
            }
        }
    }

    /// At the first knot, which is stored as it is, the cut is that knot: what a box has before it by a
    /// rounding is taken off, nothing after it is, and one that starts further before it is as given. So
    /// too where the last knot less the period rounds to a place a quarter of the turn after the first:
    /// a box that starts there still does, and one from the first knot is not cut there.
    #[test]
    fn a_box_is_cut_at_the_first_knot() {
        let (far, unit) = (fmath::powi(2.0, 40), fmath::powi(2.0, -14));
        let (short, late) = (
            [-far, -far / 2.0, -unit, 0.0, unit],
            [-unit, 0.0, unit, far / 2.0, far],
        );
        assert_eq!(late[4] - (late[4] - late[0]), 0.0);
        for axis in [ParamAxis::U, ParamAxis::V] {
            for (corners, from, to, cut) in [
                (short, -far, -unit, -far),
                (short, -far - 0.5, -unit, -far),
                (short, -far + 0.5, -unit, -far + 0.5),
                (short, -far - 9.0, -unit, -far - 9.0),
                (short, -far - 9.0, -far, -far - 9.0),
                (late, -unit, 0.0, -unit),
                (late, -1.5 * unit, 0.0, -unit),
                (late, -0.5, unit, -unit),
                (late, -0.5 * unit, unit, -0.5 * unit),
                (late, 0.0, unit, 0.0),
                (late, 0.0, far, 0.0),
                (late, -unit, far, -unit),
                (late, -9.0, unit, -9.0),
                (late, -9.0, -unit, -9.0),
            ] {
                let on = tube(axis, corners);
                let once = up_to_cut(&on, strip(axis, [from, to])).unwrap();
                assert_eq!(once, strip(axis, [cut, to]), "{axis:?}: {from} to {to}");
                assert_eq!(up_to_cut(&on, once), Some(once), "{axis:?}: {from} to {to}");
            }
        }
    }

    /// Nothing is left of a box that lies past a cut by only a rounding, at either end; one that ends on
    /// the cut has no width left, and one that lies further past it is as given.
    #[test]
    fn nothing_is_left_of_a_box_in_the_rounding_past_a_cut() {
        let (far, unit) = (fmath::powi(2.0, 40), fmath::powi(2.0, -14));
        for corners in [
            [0.0, 1.0, 2.0, 3.0, 4.0],
            [-far, -far / 2.0, -unit, 0.0, unit],
            [-unit, 0.0, unit, far / 2.0, far],
        ] {
            let [first, .., last] = corners;
            let bar = scx_num::domain::cut_rounding(last - first, 0.0);
            for axis in [ParamAxis::U, ParamAxis::V] {
                let on = tube(axis, corners);
                let cut = |from: f64, to: f64| up_to_cut(&on, strip(axis, [from, to]));
                let past = |k: f64| (first - k * bar, last + k * bar);
                let ((near, after), (far_off, beyond)) = (past(0.25), past(0.5));
                assert_eq!(cut(far_off, near), None, "{axis:?} {corners:?}");
                assert_eq!(cut(after, beyond), None, "{axis:?} {corners:?}");
                let none = |at: f64| Some(strip(axis, [at, at]));
                assert_eq!(cut(near, first), none(first), "{axis:?} {corners:?}");
                assert_eq!(cut(last, after), none(last), "{axis:?} {corners:?}");
                let (before, behind) = (past(8.0), past(4.0));
                for [from, to] in [[before.0, behind.0], [behind.1, before.1]] {
                    let given = Some(strip(axis, [from, to]));
                    assert_eq!(cut(from, to), given, "{axis:?} {corners:?}");
                }
            }
        }
    }

    /// A box up to a net's last knot is read where it is, and one across the seam over the whole
    /// period, to that knot, also where the first knot and the period round to an end short of it. So too
    /// one from the first knot, where the last less the period rounds to a place after it.
    #[test]
    fn a_box_up_to_the_last_knot_is_in_the_nets_own_period() {
        let (a, z) = (-fmath::powi(2.0, 40), fmath::powi(2.0, -14));
        for axis in [ParamAxis::U, ParamAxis::V] {
            let on = tube(axis, [a, a / 2.0, 0.0, z / 2.0, z]);
            for (asked, read) in [([-1.0, z], [-1.0, z]), ([-1.0, 9.0], [a, z])] {
                let turns = crate::Turns::of(&on, &strip(axis, asked)).unwrap();
                assert_eq!(*turns.window(), strip(axis, read), "{axis:?}: {asked:?}");
            }
            let on = tube(axis, [-z, 0.0, z, -a / 2.0, -a]);
            for (asked, read) in [
                ([-z, z], [-z, z]),
                ([0.0, z], [0.0, z]),
                ([-1.5 * z, z], [-z, -a]),
                ([-9.0, -z], [-z, -a]),
            ] {
                let turns = crate::Turns::of(&on, &strip(axis, asked)).unwrap();
                assert_eq!(*turns.window(), strip(axis, read), "{axis:?}: {asked:?}");
            }
        }
    }
}
