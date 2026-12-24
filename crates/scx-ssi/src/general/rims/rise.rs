// Written for solidcorex. Apache-2.0.
//! Whether a point the search of a side stopped at is part of the contact along a stretch, and
//! no meeting of its own (row PF7324): proved, by a pcurve's gap and by the side's rise off the
//! other patch.
//!
//! # The rise
//!
//! Over a piece `[a, b]` of the side `C`, let the box `U` of the other patch `S` hold a foot of
//! `C(a)`, at `u`, and let `C'` over the piece and `S_u`, `S_v` over `U` be enclosed. If `C`
//! meets `S` at `C(t) = S(w)`, `w` in `U`, then by the mean value forms
//!
//! `(t - a) D = p A + q B - (C(a) - S(u))`
//!
//! with `D`, `A` and `B` in the three enclosures and `w = u + (p, q)`. So
//! `(t - a) D . (A x B) = -(C(a) - S(u)) . (A x B)`. Where `D . (A x B)` is above 0 over the
//! enclosures and `C(a)` is proved on the same side of the patch, there is no such `t`; nor
//! where that height outweighs all that `D . (A x B)` may lack over the piece's length. The
//! rest of the patch, off `U`, is parted from the piece by boxes.
//!
//! `C(a) - S(u)` is enclosed from the two nets, both taken less one point near them, so it
//! carries the roundings of the patches' own size and not of their distance from the origin.
//! Where its sign is not proved, `h` at most on the wrong side and the slope `m` at least, a
//! meeting is no later than `a + h / m`: that is let pass only where the side to there, and the
//! stretch's end from the side, are together no longer than the tolerance ([`SideEnd::room`]), so
//! the meeting is the end's own point.
//! Pieces halve towards the end, where the two are tangent, until what is left of the side is
//! no longer than that either. No height is taken for zero because it is small: over a shallow
//! rise a height under the rounding of a point is a crossing many tolerances further on.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::{Cut, Patch, Rim, RimPoint, Rims, StretchEnd, Work, on_side, ordered};

/// The most times the way back to the stretch's end is halved: past the last the piece left is
/// as short as the parameter's rounding.
const HALVINGS: usize = 52;

/// The most times one of those pieces is halved again to prove its rise (a choice of the
/// search: 1/64 of it).
const SPLITS: u32 = 6;

/// The most boxes the other patch is cut into to part a piece from it (a choice of the search).
const BOXES: usize = 4096;

/// Whether `p`, which stands off the other patch by more than the rounding of the distance, is
/// part of the contact along a stretch that ends at one of `ends` and no meeting of its own (row PF7324). The two
/// walls of a smooth sweep, tangent along a shared rim, stay within the tolerance for a way down
/// their other sides, and the search stops anywhere on it. All of these are proved, by bounds
/// and never from stations:
///
/// - an end of the stretch is on `p`'s side: its parameter is the side's to the rounding of
///   that parameter's own range, and the side's point there is within `tol` of it;
/// - the side from there to `p` runs along the other patch: a pcurve on that patch is within
///   `tol` of it at every parameter ([`Work::other_pcurve`], the stretches' own test);
/// - from there to past `p`, to where the side is further than `tol` from the other patch or
///   ends, the side meets the other patch nowhere further than `tol` along it from the
///   stretch's end ([`Work::stays_off`]).
///
/// What cannot be proved is no contact.
// perf: a pcurve and some tens to hundreds of enclosures of the two patches for each such point
// next to a stretch, on pairs the sides gave no answer for.
pub(in crate::general) fn in_contact(
    (s, e): ([&Surface; 2], [&Extent2d; 2]),
    p: &RimPoint,
    ends: &[StretchEnd],
    res: Resolution,
    tol: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let rounding = gamma(64) * p.point.to_vec().length();
    let [Surface::Nurbs(a), Surface::Nurbs(b)] = s else {
        return Ok(false);
    };
    if p.gap.mm() <= rounding {
        return Ok(false);
    }
    let (own, side) = p.on;
    let patches = [(s[0], a, e[0]), (s[1], b, e[1])].map(|(s, n, e)| Patch { s, n, e: *e });
    let [this, other] = ordered(own, [&patches[0], &patches[1]]);
    let tol = tol.mm();
    let mut w = Work {
        tol,
        // The pcurve only shows the side within the tolerance: it is no curve of an answer, which
        // is held to half of it.
        approx: tol,
        res,
        proofs: Proofs::Prove,
        budget,
        stop,
        out: Rims::default(),
        beside: Vec::new(),
        met: Vec::new(),
    };
    let Some(rim) = w.rim(own, side, this, other)? else {
        return Ok(false);
    };
    let held = match rim.axis {
        ParamAxis::U => this.e.x_interval(),
        ParamAxis::V => this.e.y_interval(),
    };
    for end in ends {
        let [uv, _] = ordered(own, end.uv);
        let (c, t) = match rim.axis {
            ParamAxis::U => (uv.x, uv.y),
            ParamAxis::V => (uv.y, uv.x),
        };
        let from = rim.ivl.clamp_value(t);
        if (c - rim.at).abs() > EFF_ZERO_SQRT * held.length() {
            continue;
        }
        let Some(off) = strays(&rim, from, end.point) else {
            continue;
        };
        let room = (Ivl::from(tol) - Ivl::from(off)).lo;
        if room >= 0.0 && w.runs_to(&rim, SideEnd { t: from, room }, p.t)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A stretch's end as it lies on a side.
#[derive(Clone, Copy)]
struct SideEnd {
    /// The side's parameter there.
    t: f64,
    /// The length along the side from there within which every point is within the tolerance of
    /// the end: the tolerance less the end's distance from the side's point at `t`.
    room: f64,
}

impl Work<'_> {
    /// Whether `rim` runs along the other patch from `from` to `to`, and does not come back to
    /// it before it leaves the tolerance past `to` or ends ([`in_contact`]).
    fn runs_to(&mut self, rim: &Rim, from: SideEnd, to: f64) -> Result<bool, Cut> {
        let Some(over) = Extent1d::spanning(from.t, to).filter(|o| o.length() > 0.0) else {
            return Ok(false);
        };
        let ends = [over.min(), over.mid(), over.max()].map(|t| rim.curve.point(t));
        let [p0, pm, p1] = ends;
        let feet = [
            self.foot(rim.other, p0)?.0,
            self.foot(rim.other, pm)?.0,
            self.foot(rim.other, p1)?.0,
        ];
        let feet = self.unseam(rim, ends, feet);
        if self.other_pcurve(rim, over, feet, self.approx)?.is_none() {
            return Ok(false);
        }
        // Past the point, as far again each time, until the side is proved off the patch or
        // ends. A foot further than the tolerance is one candidate and proves nothing: it only
        // says where the bound of the distance is worth its cost.
        let mut past = to;
        loop {
            let next = rim.ivl.clamp_value(from.t + 2.0 * (past - from.t));
            let ended = next.to_bits() == past.to_bits();
            past = next;
            if ended || self.is_apart(rim, past)? {
                break;
            }
        }
        self.stays_off(rim, from, past, to)
    }

    /// Whether `rim`'s point at `t`, of the side's own net, is proved further than the
    /// tolerance from the other patch.
    fn is_apart(&mut self, rim: &Rim, t: f64) -> Result<bool, Cut> {
        let p = rim.curve.point(t);
        if self.foot(rim.other, p)?.1 <= self.tol {
            return Ok(false);
        }
        // The floor is `p`'s: the side's own point is up to `off` nearer the patch.
        let Some(off) = strays(rim, t, p) else {
            return Ok(false);
        };
        let bar = (Ivl::from(self.tol) + Ivl::from(off)).hi;
        let floor = rim
            .other
            .s
            .distance_floor(p, Some(&rim.other.e), bar.next_up());
        Ok(floor.is_some_and(|d| d > bar))
    }

    /// Whether `rim`, on the side of the other patch it is on at `at`, meets that patch from
    /// `from` to `past` nowhere further along it than `from`'s room (module docs).
    fn stays_off(&mut self, rim: &Rim, from: SideEnd, past: f64, at: f64) -> Result<bool, Cut> {
        let p = rim.curve.point(at);
        let (uv, _) = self.foot(rim.other, p)?;
        let Some((_, _, n)) = partials(rim.other.s, uv) else {
            return Ok(false);
        };
        // The side to prove: nothing below rests on this reading of it.
        let sign = (p - rim.other.s.point(uv)).dot(n).signum();
        let mut end = past;
        for _ in 0..HALVINGS {
            // The rest in one piece, where the side leaves the end at an angle.
            if self.rises(rim, from, [from.t, end], sign, 0)? {
                return Ok(true);
            }
            let start = from.t.midpoint(end);
            if !self.rises(rim, from, [start, end], sign, SPLITS)? {
                return Ok(false);
            }
            end = start;
            if is_near(rim, from, end) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether `rim` rises off the other patch all along the way from `a` to `b`, on the side
    /// `sign` of it but for `from`'s room, in pieces halved `splits` times
    /// at most.
    fn rises(
        &mut self,
        rim: &Rim,
        from: SideEnd,
        way: [f64; 2],
        sign: f64,
        splits: u32,
    ) -> Result<bool, Cut> {
        let mut left = vec![(way, splits)];
        while let Some(([a, b], splits)) = left.pop() {
            if self.rises_over(rim, from, [a, b], sign)? {
                continue;
            }
            if splits == 0 {
                return Ok(false);
            }
            let m = a.midpoint(b);
            left.extend([([a, m], splits - 1), ([m, b], splits - 1)]);
        }
        Ok(true)
    }

    /// [`Work::rises`] over one piece (module docs).
    fn rises_over(
        &mut self,
        rim: &Rim,
        from: SideEnd,
        [a, b]: [f64; 2],
        sign: f64,
    ) -> Result<bool, Cut> {
        self.stop
            .check()
            .map_err(|_| Cut::End(crate::error::SsiError::Stopped))?;
        let Some(over) = Extent1d::spanning(a, b).filter(|o| o.length() > 0.0) else {
            return Ok(false);
        };
        let (s, e) = (rim.other.s, &rim.other.e);
        let [pa, pb] = [a, b].map(|t| rim.curve.point(t));
        let (ua, _) = self.foot(rim.other, pa)?;
        let (ub, _) = self.foot(rim.other, pb)?;
        let Some((su, sv, n)) = partials(s, ua) else {
            return Ok(false);
        };
        // The feet with twice the piece's length about them: what is off the box stands clear.
        let l = 2.0 * (pb - pa).length();
        let about = Vec2::new(l / su.length(), l / sv.length());
        let Some(near) = Extent2d::spanning(ua, ub)
            .and_then(|x| x.expanded_vec(about))
            .and_then(|x| x.intersect(*e))
        else {
            return Ok(false);
        };
        // The frame of the piece and the patch: the enclosures' width along the patch then
        // adds nothing across it.
        let ahead = pb - pa;
        let Some(x) = (ahead - n * ahead.dot(n)).normalized() else {
            return Ok(false);
        };
        let (x, z) = (x.as_vec(), n);
        let frame = [x, z.cross(x), z];
        let turned = |v: Vec3<Ivl>| Vec3::from_array(frame.map(|r| r.map(Ivl::from).dot(v)));
        // Two enclosures of each, both good: the control points' over the piece alone, tight
        // where it is long, whose rounding grows as it shortens, and the interval form's.
        let hulls = s.jet_over_mapped(near, &frame.map(|r| [r.x, r.y, r.z]));
        let Some((hulls, spans)) = hulls.zip(s.jet_over(near)) else {
            return Ok(false);
        };
        let across = met(hulls.su, turned(spans.su)).cross(met(hulls.sv, turned(spans.sv)));
        // The side from its own net, as every enclosure here: the curve cut from it carries
        // roundings of its own.
        // It is a strip of the patch along the side, as thin as its range's rounding: the control
        // points' form of the partials divides by a box's width each way.
        let held = match rim.axis {
            ParamAxis::U => rim.this.e.x_interval(),
            ParamAxis::V => rim.this.e.y_interval(),
        };
        let thin = EFF_ZERO * held.length();
        let inner = if rim.is_high() {
            rim.at - thin
        } else {
            rim.at + thin
        };
        let Some(side) = Extent2d::spanning(rim.this_uv(a), on_side(rim.axis, inner, b)) else {
            return Ok(false);
        };
        let this = rim.this.s;
        let hulls = this.jet_over_mapped(side, &frame.map(|r| [r.x, r.y, r.z]));
        let Some(((hulls, spans), piece)) = hulls.zip(this.jet_over(side)).zip(this.box_over(side))
        else {
            return Ok(false);
        };
        let along = match rim.axis {
            ParamAxis::U => met(hulls.sv, turned(spans.sv)),
            ParamAxis::V => met(hulls.su, turned(spans.su)),
        };
        let way = Ivl::from(if a < b { sign } else { -sign });
        let slope = (along.dot(across) * way).lo;
        if !slope.is_finite() {
            return Ok(false);
        }
        let Some(off) = apart(rim, a, ua) else {
            return Ok(false);
        };
        let height = (turned(off).dot(across) * Ivl::from(sign)).lo;
        // The least height over the piece: the start outweighs what the slope may lack.
        let long = (Ivl::from(b) - Ivl::from(a)).mag();
        let least = Ivl::from(height) + Ivl::from(long) * Ivl::from(slope.min(0.0));
        let stands = least.lo > 0.0 || slope > 0.0 && height >= 0.0;
        if !stands {
            if slope <= 0.0 {
                return Ok(false);
            }
            // The latest the side can still meet the patch near the foot.
            let late = (Ivl::from(-height) / Ivl::from(slope)).hi;
            let to = Ivl::from(a) + Ivl::from(if a < b { late } else { -late });
            let to = if a < b { to.hi } else { to.lo };
            if !(to.is_finite() && over.contains_value(to, 0.0) && is_near(rim, from, to)) {
                return Ok(false);
            }
        }
        self.is_clear(rim.other, &near, &piece)
    }

    /// Whether `on` outside `near` is parted from `piece` by boxes: the patch cut along `near`'s
    /// sides, then in halves.
    fn is_clear(&mut self, on: &Patch, near: &Extent2d, piece: &Extent3d) -> Result<bool, Cut> {
        let mut left = vec![on.e];
        let mut read = 0;
        while let Some(q) = left.pop() {
            read += 1;
            self.budget.charge(1).map_err(|e| Cut::End(e.into()))?;
            if near.contains_point(q.min(), 0.0) && near.contains_point(q.max(), 0.0)
                || on.s.box_over(q).is_some_and(|b| b.are_disjoint(piece, 0.0))
            {
                continue;
            }
            if read > BOXES {
                return Ok(false);
            }
            let (u, v) = (q.x_interval(), q.y_interval());
            let inside = |i: Extent1d, c: f64| i.min() < c && c < i.max();
            let cut_u = [near.x_min(), near.x_max()]
                .into_iter()
                .find(|&c| inside(u, c));
            let cut_v = [near.y_min(), near.y_max()]
                .into_iter()
                .find(|&c| inside(v, c));
            let wide =
                u.length() * on.e.y_interval().length() >= v.length() * on.e.x_interval().length();
            let (at_u, c) = match (cut_u, cut_v) {
                (Some(c), _) => (true, c),
                (None, Some(c)) => (false, c),
                (None, None) if wide => (true, u.mid()),
                (None, None) => (false, v.mid()),
            };
            let i = if at_u { u } else { v };
            if !inside(i, c) {
                return Ok(false);
            }
            let halves = Extent1d::new(i.min(), c).zip(Extent1d::new(c, i.max()));
            let Some((lo, hi)) = halves else {
                return Ok(false);
            };
            left.extend([lo, hi].map(|i| {
                if at_u {
                    q.with_x_interval(i)
                } else {
                    q.with_y_interval(i)
                }
            }));
        }
        Ok(true)
    }
}

/// Whether `rim` is no longer than `from`'s room from there to `to`.
fn is_near(rim: &Rim, from: SideEnd, to: f64) -> bool {
    let Some(way) = Extent2d::spanning(rim.this_uv(from.t), rim.this_uv(to)) else {
        return false;
    };
    rim.this.s.jet1_over(way).is_some_and(|j| {
        let speed = match rim.axis {
            ParamAxis::U => j.sv,
            ParamAxis::V => j.su,
        };
        let run = Ivl::from(to) - Ivl::from(from.t);
        (Ivl::from(run.mag()) * speed.norm_squared().sqrt()).hi <= from.room
    })
}

/// `C(t) - S(uv)` of the side and the other patch, enclosed from the two nets less one point
/// near them both (module docs).
fn apart(rim: &Rim, t: f64, uv: Point2) -> Option<Vec3<Ivl>> {
    let about = rim.other.s.point(uv);
    Some(less(rim.this.n, rim.this_uv(t), about)? - less(rim.other.n, uv, about)?)
}

/// The furthest `rim`'s point at `t` can be from `p`, from the side's own net. The curve cut
/// from the net is another curve: the knots put in to cut it round sums of control points,
/// which may be far larger than the point they cancel to.
fn strays(rim: &Rim, t: f64, p: Point3) -> Option<f64> {
    let off = less(rim.this.n, rim.this_uv(t), p)?.norm_squared().sqrt();
    off.is_finite().then_some(off.hi)
}

/// `n`'s point at `uv` less `p`, enclosed from the net.
fn less(n: &NurbsSurface<3>, uv: Point2, p: Point3) -> Option<Vec3<Ivl>> {
    let at = [Ivl::from(uv.x), Ivl::from(uv.y)];
    let j = n
        .partials_over::<0>(at, 0, About::Point(p.to_array()))
        .ok()?;
    j.get(0, 0).map(Vec3::from_array)
}

/// `s`'s partials at `uv` and the unit normal `S_u x S_v` points along.
fn partials(s: &Surface, uv: Point2) -> Option<(Vec3, Vec3, Vec3)> {
    let j = s.jet::<1>(uv, [Approach::Above; 2]);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    Some((su, sv, su.cross(sv).normalized()?.as_vec()))
}

/// What two enclosures of one vector have in common.
fn met(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    let common = |a: Ivl, b: Ivl| Ivl::new(a.lo.max(b.lo), a.hi.min(b.hi));
    Vec3::new(common(a.x, b.x), common(a.y, b.y), common(a.z, b.z))
}

#[cfg(test)]
mod reach_tests {
    #![allow(clippy::unwrap_used)]
    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use scx_curve::Curve;

    use super::super::super::loops::Side;
    use super::*;

    const TOL: f64 = 1e-6;

    /// The Bezier net of `pts`, straight in `v`, over 0..1 each way, its extent cut at `u`.
    fn net(pts: Vec<[f64; 3]>, u: f64) -> (Surface, Extent2d) {
        let ends =
            |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
        let wide = pts.len() / 2;
        let s = NurbsSurface::new(
            ends(wide - 1),
            ends(1),
            Net::new(wide, 2, pts).unwrap(),
            None,
        );
        let e = Extent2d::from_bounds(0.0, 0.0, u, 1.0).unwrap();
        (Surface::Nurbs(Arc::new(s.unwrap())), e)
    }

    /// What `ask` answers of the side `u = 0.5` of the net `x = u - 0.5`, `z` the quadratic of
    /// the Bernstein coefficients 8192, `2 h` and -8192, against the plane `z = 0`. The side is
    /// the line `x = 0`, `z = h`; the curve cut from the net at two knots put in there holds the
    /// rounding of sums of 4096.
    fn of_side<T>(h: f64, ask: impl Fn(&mut Work, &Rim) -> T) -> T {
        let pts = [(-0.5, 8192.0), (0.0, 2.0 * h), (0.5, -8192.0)]
            .into_iter()
            .flat_map(|(x, z)| [[x, -1.0, z], [x, 1.0, z]])
            .collect();
        let bent = net(pts, 0.5);
        let flat = [[-2.0, -2.0], [-2.0, 2.0], [2.0, -2.0], [2.0, 2.0]];
        let flat = net(flat.map(|[x, y]| [x, y, 0.0]).to_vec(), 1.0);
        let [this, other] = [&bent, &flat].map(|(s, e)| {
            let Surface::Nurbs(n) = s else { unreachable!() };
            Patch { s, n, e: *e }
        });
        let mut w = Work {
            tol: TOL,
            approx: TOL,
            res: Resolution::new(Length::from_mm(TOL)).unwrap(),
            proofs: Proofs::Prove,
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
            out: Rims::default(),
            beside: Vec::new(),
            met: Vec::new(),
        };
        // Made by hand: [`Work::rim`] gives no side whose curve is off the other patch all along.
        let (axis, at, ivl) = this.held(Side::UHigh);
        let rim = Rim {
            on: (0, Side::UHigh),
            this: &this,
            other: &other,
            axis,
            at,
            ivl,
            curve: Curve::Nurbs(Arc::new(this.side_line(Side::UHigh).unwrap().0)),
        };
        ask(&mut w, &rim)
    }

    /// A side 1e-14 inside the tolerance of the patch, whose curve reads 1e-13 outside it: the
    /// search along the side does not end there (row PF7324). One clear of the tolerance by more than
    /// the curve's rounding does.
    #[test]
    fn a_side_is_apart_by_its_own_net_and_not_by_the_curve_cut_from_it() {
        let apart = |h| of_side(h, |w, rim| w.is_apart(rim, 0.5).ok().unwrap());
        let inside = TOL - 1e-14;
        let read = of_side(inside, |_, rim| rim.curve.point(0.5).z);
        assert!(read > TOL + 1e-13, "{read:e}");
        assert!(!apart(inside));
        assert!(apart(TOL + 1e-10));
        assert!(apart(2.0 * TOL));
    }

    /// A stretch's end 5e-14 further than the tolerance from the side, whose curve reads within
    /// it, is not on the side. One nearer by more than the curve's rounding is.
    #[test]
    fn a_stretch_s_end_is_on_the_side_by_its_own_net() {
        let h = TOL - 1e-14;
        let on = |z: f64| {
            of_side(h, |_, rim| {
                let end = Point3::new(0.0, 0.0, z);
                let read = (rim.curve.point(0.5) - end).length();
                (read <= TOL, strays(rim, 0.5, end).unwrap() <= TOL)
            })
        };
        assert_eq!(on(h + TOL + 5e-14), (true, false));
        assert_eq!(on(h + TOL - 1e-10), (true, true));
    }
}
