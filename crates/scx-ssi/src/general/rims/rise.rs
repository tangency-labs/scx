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

use scx_curve::Curve2;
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
use scx_surface::{Surface, end_reach};

use super::super::loops::Side;
use super::super::net::up;
use super::{
    Cut, Kind, Patch, Rim, RimPoint, Rims, SIDES, SideReach, Stretch, StretchEnd, Work, on_side,
    ordered,
};
use crate::error::SsiError;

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
/// - the side from there to `p` runs along the other patch: a pcurve clipped into that patch's
///   extent is within [`end_reach`] of it at every parameter ([`Work::runs_along`]);
/// - from there to past `p`, to where the side is further than [`end_reach`] from the other patch or
///   ends, the side meets the other patch nowhere further along it from the stretch's end
///   than that end's reach, `tol` or as far as the caller takes a meeting for the stretch's
///   own ([`Work::stays_off`]).
///
/// The bound shown of the side is so not `tol` but the one the search that gives `p` holds an
/// overlap's end to, a 64th of `tol` more: held to `tol`, a `p` just past it would never be proved
/// (row PF7882). No caller reads the answer as `tol`: it drops a start and gives no curve and no
/// distance. The stretch's end is still held to its own reach, and a meeting to that.
///
/// What cannot be proved is no contact.
// perf: a pcurve and some tens to hundreds of enclosures of the two patches for each such point
// next to a stretch, on pairs the sides gave no answer for.
pub(in crate::general) fn in_contact(
    pair: ([&Surface; 2], [&Extent2d; 2]),
    p: &RimPoint,
    ends: &[(StretchEnd, Length)],
    res: Resolution,
    tol: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let rounding = gamma(64) * p.point.to_vec().length();
    if p.gap.mm() <= rounding {
        return Ok(false);
    }
    // `p` may be the end of an overlap, which stands that far off at the most (row PF7882).
    let near = Length::from_mm(end_reach(tol.mm()));
    on_rim(pair, p.on, res, near, budget, stop, |w, rim| {
        for (end, reach) in ends {
            let [uv, _] = ordered(p.on.0, end.uv);
            let (c, t) = rim.across_and_along(uv);
            let from = rim.ivl.clamp_value(t);
            if (c - rim.at).abs() > EFF_ZERO_SQRT * rim.held().length() {
                continue;
            }
            let Some(off) = strays(rim, from, end.point) else {
                continue;
            };
            let room = (Ivl::from(reach.mm()) - Ivl::from(off)).lo;
            if room >= 0.0 && w.runs_to(rim, SideEnd { t: from, room }, p.t)? {
                return Ok(true);
            }
        }
        Ok(false)
    })
    .map(|x| x.unwrap_or(false))
}

/// Whether `start` is in one contact with one of `ends` (row PF7637), each a point near both
/// patches and its parameters on them: some side of a patch passes within `tol` of both points,
/// and is within `tol` of the other patch all the way between ([`Work::stays_within`]). Both are
/// proved. Every side is asked, whichever the start was found on: a start at a patch's corner is
/// on two. Unlike [`in_contact`] this says nothing about where in the contact the side goes
/// through the patch, and it may do so more than once.
// perf: a pcurve for each side and end where the side is within the tolerance of both points.
pub(in crate::general) fn in_one_contact(
    pair: ([&Surface; 2], [&Extent2d; 2]),
    start: (Point3, [Point2; 2]),
    ends: &[(Point3, [Point2; 2])],
    res: Resolution,
    tol: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let near = |rim: &Rim<'_>, (p, uv): (Point3, [Point2; 2])| {
        let [uv, _] = ordered(rim.on.0, uv);
        let t = rim.ivl.clamp_value(rim.across_and_along(uv).1);
        strays(rim, t, p)
            .is_some_and(|off| off <= tol.mm())
            .then_some(t)
    };
    let mut undecided = false;
    for on in [0, 1]
        .into_iter()
        .flat_map(|own| SIDES.map(|side| (own, side)))
    {
        let joins = on_rim(pair, on, res, tol, budget, stop, |w, rim| {
            let Some(to) = near(rim, start) else {
                return Ok(false);
            };
            for from in ends.iter().filter_map(|&end| near(rim, end)) {
                if w.stays_within(rim, from, to)? {
                    return Ok(true);
                }
            }
            Ok(false)
        });
        match joins {
            Ok(Some(true)) => return Ok(true),
            Ok(_) => {}
            Err(Cut::Undecided) => undecided = true,
            Err(end @ Cut::End(_)) => return Err(end),
        }
    }
    if undecided {
        Err(Cut::Undecided)
    } else {
        Ok(false)
    }
}

/// What `ask` answers of the side `on` of the pair, under `tol`. `None` where a patch is no net
/// or the side is off the other patch all along.
fn on_rim<T>(
    (s, e): ([&Surface; 2], [&Extent2d; 2]),
    (own, side): (usize, Side),
    res: Resolution,
    tol: Length,
    budget: &mut Budget,
    stop: &Stop,
    ask: impl FnOnce(&mut Work<'_>, &Rim<'_>) -> Result<T, Cut>,
) -> Result<Option<T>, Cut> {
    let [Surface::Nurbs(a), Surface::Nurbs(b)] = s else {
        return Ok(None);
    };
    let patches = [(s[0], a, e[0]), (s[1], b, e[1])].map(|(s, n, e)| Patch { s, n, e: *e });
    let [this, other] = ordered(own, [&patches[0], &patches[1]]);
    let mut w = Work {
        tol: tol.mm(),
        // A pcurve only shows the side within the tolerance: it is no curve of an answer, which
        // is held to half of it.
        approx: tol.mm(),
        res,
        proofs: Proofs::Prove,
        sides: SideReach::Half,
        budget,
        stop,
        out: Rims::default(),
        beside: Vec::new(),
        met: Vec::new(),
        runs: Vec::new(),
    };
    let Some(rim) = w.rim(own, side, this, other)? else {
        return Ok(None);
    };
    ask(&mut w, &rim).map(Some)
}

impl Rim<'_> {
    /// The range of the side's own patch across the side.
    fn held(&self) -> Extent1d {
        match self.axis {
            ParamAxis::U => self.this.e.x_interval(),
            ParamAxis::V => self.this.e.y_interval(),
        }
    }

    /// `uv` of the side's own patch, as its parameter across the side and along it.
    fn across_and_along(&self, uv: Point2) -> (f64, f64) {
        match self.axis {
            ParamAxis::U => (uv.x, uv.y),
            ParamAxis::V => (uv.y, uv.x),
        }
    }
}

/// Whether `p`, where a side of the other patch crosses the patch whose side holds `stretch`, is
/// on the curve that stretch stands for, met a second time past the stretch's end (row PF7775: the
/// rail of a slit torus's bevel, which leaves the torus face's window at so shallow an angle that
/// the window's side meets the bevel 1.6e-5 past the rail's own crossing of it). It is proved, over
/// the side from `p`'s foot to the stretch's end and as far again along the stretch:
///
/// - the side stays within `tol` of the other patch as trimmed ([`Work::holds_clipped`]);
/// - in a strip of the side's own patch along it, and a box of the other about the side's pcurve,
///   the patches meet at most once at each parameter of the side, and only nearer the side than
///   the strip is wide ([`Work::meets_once`]). `p` is in that box: its curve runs on beside the
///   side to the stretch's end. Beyond that end this says only that no second curve is in the
///   strip, not how far the one goes;
/// - all the way from `p` to the stretch's end that curve is on both patches as trimmed, but for
///   the stretch's own side ([`Found::stays`]): it goes on into the other patch across `p`'s side,
///   and comes to no other side of either. One that enters going away from the stretch goes on
///   past `p`, and starts there; one that leaves by another side ends there, and the stretch is
///   another curve;
/// - on that way it is within `tol` of the side. So where it does leave across the stretch's own
///   side, what is left out is no farther from the side, which is in contact all along, than that:
///   up to its end the stretch covers the curve to `tol`.
///
/// Two curves that leave the other patch side by side, however near, are not one: between them
/// the patches part and come back, so the strip that holds both has no such proof, and `p` is a
/// start. So is any `p` whose proof falls short.
// perf: for each start past the end of a crossing stretch, one clipped pcurve and the two patches'
// partials over it, in pieces.
pub(in crate::general) fn is_an_end(
    pair: ([&Surface; 2], [&Extent2d; 2]),
    p: &RimPoint,
    stretch: &Stretch,
    (res, tol): (Resolution, Length),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let own = stretch.on.0;
    if stretch.kind != Kind::Crossing || p.on.0 == own {
        return Ok(false);
    }
    on_rim(pair, stretch.on, res, tol, budget, stop, |w, rim| {
        let [at, there] = ordered(own, p.uv);
        let (across, to) = rim.across_and_along(at);
        let (lo, hi) = (stretch.over.min(), stretch.over.max());
        let [start, end] = &stretch.ends;
        let (from, tie, corner) = if to < lo {
            (lo, (2.0 * lo - to).min(hi), start.corner)
        } else if to > hi {
            (hi, (2.0 * hi - to).max(lo), end.corner)
        } else {
            return Ok(false);
        };
        let Some(over) = Extent1d::spanning(tie, to).filter(|_| !corner) else {
            return Ok(false);
        };
        let Some((pc, gap)) = w.pcurve_along(rim, over)? else {
            return Ok(false);
        };
        if !w.holds_clipped(rim.other, &pc, over, gap)? {
            return Ok(false);
        }
        let found = Found {
            t: to,
            from,
            across: (across - rim.at).abs(),
            uv: there,
            side: p.on.1,
            toward: from - to,
        };
        w.meets_once(rim, (&pc, gap), tie, &found)
    })
    .map(|x| x.unwrap_or(false))
}

/// The point [`is_an_end`] asks of, as it lies by the stretch's side.
struct Found {
    /// The side's parameter at its foot.
    t: f64,
    /// The stretch's end it is past.
    from: f64,
    /// Its parameter off the side, into the side's own patch.
    across: f64,
    /// Its parameters on the other patch, and the side of that it is on.
    uv: Point2,
    side: Side,
    /// Of the sign of the side's parameter going to the stretch.
    toward: f64,
}

/// The partials of the side's own patch into it from the side and along the side, and of the
/// other patch, over a box.
struct Partials {
    into: Vec3<Ivl>,
    along: Vec3<Ivl>,
    su: Vec3<Ivl>,
    sv: Vec3<Ivl>,
}

impl Partials {
    /// The patches' partials' determinant, `None` where it may vanish.
    fn det(&self) -> Option<Ivl> {
        let det = self.into.dot(self.su.cross(self.sv));
        (det.is_finite() && (det.lo > 0.0 || det.hi < 0.0)).then_some(det)
    }

    /// How far a meeting in the box may be from a point of the side within `gap` of its pcurve's:
    /// into the side's own patch, and in each parameter of the other from the pcurve. The three
    /// steps `w`, `du`, `dv` solve `w into - du su - dv sv = -off` with each partial a mean over
    /// the box, and `off` no longer than `gap`.
    fn reach(&self, gap: f64) -> Option<[f64; 3]> {
        let det = Ivl::from(self.det()?.mig());
        let by = |n: Vec3<Ivl>| (Ivl::from(gap) * n.norm() / det).hi;
        let to = [
            by(self.su.cross(self.sv)),
            by(self.sv.cross(self.into)),
            by(self.into.cross(self.su)),
        ];
        to.iter().all(|x| x.is_finite()).then_some(to)
    }

    /// Whether the meeting's parameter across `side` of the other patch is proved to go into it
    /// as the side's parameter goes the way of `toward`.
    fn enters(&self, side: Side, toward: f64) -> bool {
        let Some(det) = self.det() else {
            return false;
        };
        let rate = match side {
            Side::ULow | Side::UHigh => self.along.dot(self.sv.cross(self.into)),
            Side::VLow | Side::VHigh => self.along.dot(self.into.cross(self.su)),
        };
        let low = matches!(side, Side::ULow | Side::VLow);
        let way = if low == (toward > 0.0) { 1.0 } else { -1.0 };
        (rate / det * Ivl::from(way)).lo > 0.0
    }
}

/// The box [`Partials`] are over, as cut at the ends of the patches' nets and of the side's own
/// patch: a meeting is told only in it.
struct Beside {
    /// How far it goes into the side's own patch, no more than that.
    into: f64,
    /// Its range in each parameter of the other patch.
    near: [[f64; 2]; 2],
}

impl Beside {
    /// How far the box goes past `feet` at each side of the other patch, no more than that.
    fn past(&self, feet: [Ivl; 2]) -> [[f64; 2]; 2] {
        let [u, v] = self.near;
        let [x, y] = feet;
        [(u, x), (v, y)].map(|([lo, hi], i)| [(i.lo - lo).next_down(), (hi - i.hi).next_down()])
    }
}

impl Found {
    /// Whether the meetings over a piece on the way from the point to the stretch, each within
    /// `reach` of the side and of `feet`, the pcurve's box, are proved to come to no side of a
    /// patch but the stretch's own, and to be within `tol` of that: the box holds all they may
    /// reach, on the other patch as trimmed too, but at the side the point is on, which they
    /// leave behind them.
    fn stays(
        &self,
        rim: &Rim,
        (d, beside): (&Partials, &Beside),
        feet: [Ivl; 2],
        reach: [f64; 3],
        tol: f64,
    ) -> bool {
        let [into, u, v] = reach;
        if !((Ivl::from(into) * d.into.norm()).hi <= tol && into < beside.into) {
            return false;
        }
        let e = &rim.other.e;
        let room = beside.past(feet);
        let sides = [
            (ParamAxis::U, [Side::ULow, Side::UHigh], e.x_interval(), u),
            (ParamAxis::V, [Side::VLow, Side::VHigh], e.y_interval(), v),
        ];
        sides
            .into_iter()
            .zip(feet)
            .zip(room)
            .all(|(((axis, sides, held, by), i), room)| {
                // a patch that goes all the way round has no side there
                let whole = (rim.other.n.period(axis)).is_some_and(|p| held.length() >= p);
                let trim = [
                    (i.lo - held.min()).next_down(),
                    (held.max() - i.hi).next_down(),
                ];
                sides
                    .into_iter()
                    .zip(room)
                    .zip(trim)
                    .all(|((side, room), trim)| {
                        (by < room && (whole || by < trim))
                            || (side == self.side && d.enters(side, self.toward))
                    })
            })
    }
}

/// The most times the box of [`once_over`] is grown to what a meeting in it may reach.
const GROWN: usize = 4;

/// [`Work::meets_once`] over one piece: how far from the side and its pcurve the meetings in it
/// may be, `None` where the proof falls short. `least` is what the box has to hold: how far the
/// meeting it begins at may be, the point's own steps or what the piece before says.
fn once_over(
    rim: &Rim,
    (pc, gap, tol): (&Curve2, f64, f64),
    [a, b]: [f64; 2],
    least: [f64; 3],
    way: Option<&Found>,
) -> Option<[f64; 3]> {
    let feet = pc.enclose_over(a, b);
    let thin = [
        rim.held(),
        rim.other.e.x_interval(),
        rim.other.e.y_interval(),
    ]
    .map(|i| EFF_ZERO * i.length());
    let mut grown = widest(least.map(up), thin);
    for _ in 0..GROWN {
        let (d, beside) = partials_beside(rim, [a, b], feet, grown)?;
        let reach = d.reach(gap)?;
        if reach.iter().zip(&grown).all(|(r, g)| r < g) {
            // the meeting that comes in is in the box as cut, and none leaves through the
            // strip's far side
            let held = least[0] <= beside.into && reach[0] < beside.into;
            let stays = way.is_none_or(|f| {
                let feet = [feet.x, feet.y];
                f.stays(rim, (&d, &beside), feet, reach, tol)
            });
            return (held && stays).then_some(reach);
        }
        grown = widest(grown, reach.map(|r| 2.0 * r));
    }
    None
}

/// The larger of each two.
fn widest([a, b, c]: [f64; 3], [x, y, z]: [f64; 3]) -> [f64; 3] {
    [a.max(x), b.max(y), c.max(z)]
}

/// The partials over the side's piece `[a, b]`, `grown[0]` into its own patch, and over the box
/// `feet` of the other grown by the rest: each within its net, whose curves are all there are. And
/// the box they are over.
fn partials_beside(
    rim: &Rim,
    [a, b]: [f64; 2],
    feet: Point2<Ivl>,
    grown: [f64; 3],
) -> Option<(Partials, Beside)> {
    let held = rim.held();
    let inner = if rim.is_high() {
        (rim.at - grown[0]).next_down().max(held.min())
    } else {
        (rim.at + grown[0]).next_up().min(held.max())
    };
    let wide = (inner - rim.at).abs().next_down();
    let strip = Extent2d::spanning(rim.this_uv(a), on_side(rim.axis, inner, b))?;
    let own = rim.this.s.jet_over(strip)?;
    let way = Ivl::from(if rim.is_high() { -1.0 } else { 1.0 });
    let (into, along) = match rim.axis {
        ParamAxis::U => (own.su, own.sv),
        ParamAxis::V => (own.sv, own.su),
    };
    let sides = [
        (ParamAxis::U, feet.x, grown[1]),
        (ParamAxis::V, feet.y, grown[2]),
    ];
    let [u, v] = sides.map(|(axis, i, by)| {
        let (lo, hi) = ((i.lo - by).next_down(), (i.hi + by).next_up());
        if rim.other.n.period(axis).is_some() {
            return (lo, hi);
        }
        let net = rim.other.n.knot_vector(axis).ends();
        (lo.max(net.0), hi.min(net.1))
    });
    let near = Extent2d::from_bounds(u.0, v.0, u.1, v.1)?;
    let other = rim.other.s.jet_over(near)?;
    let d = Partials {
        into: into.map(|x| x * way),
        along,
        su: other.su,
        sv: other.sv,
    };
    let beside = Beside {
        into: wide,
        near: [[u.0, u.1], [v.0, v.1]],
    };
    Some((d, beside))
}

/// A stretch's end as it lies on a side.
#[derive(Clone, Copy)]
struct SideEnd {
    /// The side's parameter there.
    t: f64,
    /// The length along the side from there within which every point is within the end's reach
    /// ([`in_contact`]): the reach less the end's distance from the side's point at `t`.
    room: f64,
}

impl Work<'_> {
    /// Whether from `found` to the stretch's end and on to `tie` the patches meet at most once at
    /// each parameter of `rim` beside it, near enough to it to stay beside it, with `found` one of
    /// those meetings and its curve on both patches as far as that end ([`is_an_end`]). `pc` is
    /// `rim`'s pcurve on the other patch and `gap` its distance.
    ///
    /// Over a piece: a strip of the side's own patch from the side in, and the pcurve's box on the
    /// other, grown. Two meetings in them at one parameter differ by steps that solve
    /// `w into = du su + dv sv` with each partial a mean over the box, so by none where their
    /// determinant does not vanish there. The meetings are then a curve over the side's parameter,
    /// which goes on as long as it is in the box, and in the box it is within [`Partials::reach`].
    /// So it leaves only where the box as cut is no larger than that: at the piece's ends, across
    /// the side, or off a patch, which [`Found::stays`] excludes on the way to the stretch. The
    /// pieces are read from `found` on, each box holding all that the piece before may hand it.
    fn meets_once(
        &mut self,
        rim: &Rim,
        (pc, gap): (&Curve2, Length),
        tie: f64,
        found: &Found,
    ) -> Result<bool, Cut> {
        let first = pc.enclose_over(found.t, found.t);
        let past = |x: f64, i: Ivl| (i.lo - x).max(x - i.hi).max(0.0);
        let mut least = [
            found.across,
            past(found.uv.x, first.x),
            past(found.uv.y, first.y),
        ];
        // each piece from its end nearer the point, the nearest last
        let mut left = vec![
            ([found.from, tie], false, SPLITS),
            ([found.t, found.from], true, SPLITS),
        ];
        while let Some(([a, b], way, splits)) = left.pop() {
            self.budget.charge(1).map_err(|e| Cut::End(e.into()))?;
            self.stop.check().map_err(|_| Cut::End(SsiError::Stopped))?;
            let over = [a.min(b), a.max(b)];
            let on = way.then_some(found);
            if let Some(reach) = once_over(rim, (pc, gap.mm(), self.tol), over, least, on) {
                least = reach;
                continue;
            }
            let m = a.midpoint(b);
            if splits == 0 || m <= over[0] || m >= over[1] {
                return Ok(false);
            }
            left.extend([([m, b], way, splits - 1), ([a, m], way, splits - 1)]);
        }
        Ok(true)
    }

    /// Whether `rim` runs along the other patch from `from` to `to`, and does not come back to
    /// it before it leaves the tolerance past `to` or ends ([`in_contact`]).
    fn runs_to(&mut self, rim: &Rim, from: SideEnd, to: f64) -> Result<bool, Cut> {
        let Some(over) = Extent1d::spanning(from.t, to).filter(|o| o.length() > 0.0) else {
            return Ok(false);
        };
        if !self.runs_along(rim, over)? {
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
    /// tolerance worked with from the other patch.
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
        self.stop.check().map_err(|_| Cut::End(SsiError::Stopped))?;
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
        let thin = EFF_ZERO * rim.held().length();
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

/// Whether `rim`'s point at `t` and the other patch at `uv`, its foot there, are compatible with a
/// meeting to rounding: the two nets' enclosures overlap in each coordinate once each parameter is
/// given its own rounding. That is one number either way for the side's, and for the foot's the
/// linear step it lacks to be square under the point as well, which is how far the search for the
/// foot stopped short. The patch ends at its extent, so a foot on its side with the point past it
/// stands apart.
///
/// It is a numerical check and no proof of a meeting. `false` shows that the two boxes of parameters
/// hold no common point; coordinates that overlap do not show that they hold one, and the foot's
/// step is a linear reading. The enclosures ([`less_over`]) are computed for the point, so
/// no length here is a chosen one.
pub(super) fn meets(rim: &Rim, t: f64, uv: Point2) -> bool {
    let (s, e) = (rim.other.s, &rim.other.e);
    let p = rim.curve.point(t);
    let Some((su, sv, _)) = partials(s, uv) else {
        return false;
    };
    let off = p - s.point(uv);
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (x, y, det) = (off.dot(su), off.dot(sv), a * c - b * b);
    let round = |at: f64, by: f64, ivl: Extent1d| {
        let to = |x: f64| ivl.clamp_value(x);
        Ivl::new(to((at - by).next_down()), to((at + by).next_up()))
    };
    let foot = [
        round(uv.x, ((c * x - b * y) / det).abs(), e.x_interval()),
        round(uv.y, ((a * y - b * x) / det).abs(), e.y_interval()),
    ];
    let along = round(t, 0.0, rim.ivl);
    let side = match rim.axis {
        ParamAxis::U => [Ivl::from(rim.at), along],
        ParamAxis::V => [along, Ivl::from(rim.at)],
    };
    less_over(rim.this.n, side, p)
        .zip(less_over(rim.other.n, foot, p))
        .is_some_and(|(c, s)| {
            (c - s)
                .to_array()
                .iter()
                .all(|d| d.lo <= 0.0 && d.hi >= 0.0)
        })
}

/// `n`'s point at `uv` less `p`, enclosed from the net.
fn less(n: &NurbsSurface<3>, uv: Point2, p: Point3) -> Option<Vec3<Ivl>> {
    less_over(n, [Ivl::from(uv.x), Ivl::from(uv.y)], p)
}

/// [`less`] over a box of the parameters.
fn less_over(n: &NurbsSurface<3>, at: [Ivl; 2], p: Point3) -> Option<Vec3<Ivl>> {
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
    #![allow(clippy::unwrap_used, clippy::panic)]
    use std::sync::Arc;

    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;

    use scx_curve::{Curve, Curve2};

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
            sides: SideReach::Half,
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
            out: Rims::default(),
            beside: Vec::new(),
            met: Vec::new(),
            runs: Vec::new(),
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

    /// What `ask` answers of the side `(x, 0, z(x))` of a net, `z` the spline of `degree` on
    /// `knots` with the coefficients `z`, against the plane `z = 0` over `-1 <= x <= end`.
    fn of_graph<T>(
        degree: usize,
        knots: &[f64],
        z: &[f64],
        end: f64,
        ask: impl Fn(&mut Work, &Rim) -> T,
    ) -> T {
        let pts = z
            .iter()
            .zip(knots[1..].windows(degree))
            .flat_map(|(&z, k)| {
                let x = k.iter().sum::<f64>() / degree as f64;
                [[x, 0.0, z], [x, 1.0, z]]
            })
            .collect();
        let graph = NurbsSurface::new(
            KnotVector::new(degree, knots.to_vec()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(z.len(), 2, pts).unwrap(),
            None,
        )
        .unwrap();
        let graph = (
            Surface::Nurbs(Arc::new(graph)),
            Extent2d::from_bounds(-1.0, 0.0, 1.0, 1.0).unwrap(),
        );
        let flat = [[-1.0, -1.0], [-1.0, 1.0], [end, -1.0], [end, 1.0]];
        let flat = net(flat.map(|[x, y]| [x, y, 0.0]).to_vec(), 1.0);
        let [this, other] = [&graph, &flat].map(|(s, e)| {
            let Surface::Nurbs(n) = s else { unreachable!() };
            Patch { s, n, e: *e }
        });
        let mut w = Work {
            tol: TOL,
            approx: 0.5 * TOL,
            res: Resolution::new(Length::from_mm(TOL)).unwrap(),
            proofs: Proofs::Prove,
            sides: SideReach::Half,
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
            out: Rims::default(),
            beside: Vec::new(),
            met: Vec::new(),
            runs: Vec::new(),
        };
        let rim = w.rim(0, Side::VLow, &this, &other).ok().flatten().unwrap();
        ask(&mut w, &rim)
    }

    /// Where the point at `x = 0` of [`of_graph`]'s side goes, and its distance from the plane as
    /// trimmed there.
    fn goes(degree: usize, knots: &[f64], z: &[f64], end: f64) -> (f64, f64) {
        of_graph(degree, knots, z, end, |w, rim| {
            let (uv, _) = w.foot(rim.other, rim.curve.point(0.0)).ok().unwrap();
            let (t, uv) = w.passed(rim, (0.0, uv)).ok().unwrap();
            (t, (rim.curve.point(t) - rim.other.s.point(uv)).length())
        })
    }

    /// `z = h + x^2 / 1000 - x^3` on -1..1, `h` half the tolerance: level at `x = 0`, within the
    /// tolerance from there on until it has gone through `z = 0` past `x = 0.008`.
    fn cubic() -> ([f64; 8], [f64; 4], f64) {
        let h = 0.5 * TOL;
        // The blossom of the cubic at the ends' mixes.
        let z = [
            (-1.0, 3.0, -1.0),
            (-1.0, -1.0, 1.0),
            (1.0, -1.0, -1.0),
            (1.0, 3.0, 1.0),
        ]
        .map(|(_, pairs, cube)| h + 1e-3 * pairs / 3.0 - cube);
        let k = [-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0];
        let (mut lo, mut hi) = (0.005, 0.02);
        for _ in 0..60 {
            let x: f64 = 0.5 * (lo + hi);
            if h + 1e-3 * x * x - x * x * x > 0.0 {
                lo = x;
            } else {
                hi = x;
            }
        }
        (k, z, lo)
    }

    /// What `ask` answers of the side `(t, 100 v(t), 0)`, `v(t) = 2e-7 - 4 dip t (1 - t)`, against
    /// the plane `(u, 100 v, 0)`, a net over `-1 <= v <= 1` trimmed to `0 <= v`. The side lies on
    /// the net everywhere, `100 (dip - 2e-7)` past the trimmed patch at its middle, and `100 dip`
    /// from the chord between its ends' feet.
    fn of_dip<T>(dip: f64, ask: impl Fn(&mut Work, &Rim) -> T) -> T {
        let dipped = [2e-7, 2e-7 - 2.0 * dip, 2e-7];
        let pts = dipped
            .iter()
            .zip([0.0, 0.5, 1.0])
            .flat_map(|(v, x)| [[x, 100.0 * v, 0.0], [x, 100.0 * v, 1.0]])
            .collect();
        let bent = net(pts, 1.0);
        let wide = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap(),
            Net::new(
                2,
                2,
                vec![
                    [0.0, -100.0, 0.0],
                    [0.0, 100.0, 0.0],
                    [1.0, -100.0, 0.0],
                    [1.0, 100.0, 0.0],
                ],
            )
            .unwrap(),
            None,
        );
        let wide = (
            Surface::Nurbs(Arc::new(wide.unwrap())),
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
        );
        let [this, other] = [&bent, &wide].map(|(s, e)| {
            let Surface::Nurbs(n) = s else { unreachable!() };
            Patch { s, n, e: *e }
        });
        let mut w = Work {
            tol: TOL,
            approx: 0.5 * TOL,
            res: Resolution::new(Length::from_mm(TOL)).unwrap(),
            proofs: Proofs::Prove,
            sides: SideReach::Half,
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
            out: Rims::default(),
            beside: Vec::new(),
            met: Vec::new(),
            runs: Vec::new(),
        };
        let rim = w.rim(0, Side::VLow, &this, &other).ok().flatten().unwrap();
        ask(&mut w, &rim)
    }

    /// The side's own image on the plane, exact.
    fn dip_image(dip: f64) -> Curve2 {
        let v = [2e-7, 2e-7 - 2.0 * dip, 2e-7];
        let pts = vec![[0.0, v[0]], [0.5, v[1]], [1.0, v[2]]];
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
    }

    /// A pcurve on the untrimmed plane with no gap, whose middle is forty tolerances past the
    /// trimmed patch and only 4e-7 of its size in the parameter, does not show the side on the
    /// patch. One half a tolerance past it does, and not where the gap takes up the rest.
    #[test]
    fn a_pcurve_past_the_patch_s_end_counts_the_way_back() {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let holds = |dip: f64, gap: f64| {
            of_dip(dip, |w, rim| {
                let pc = dip_image(dip);
                let on = w.reach(rim.other, &pc, rim, over).ok().unwrap().unwrap();
                assert!(on.mm() < 1e-12, "{on:?}");
                w.holds_clipped(rim.other, &pc, over, Length::from_mm(gap))
                    .ok()
                    .unwrap()
            })
        };
        assert!(!holds(6e-7, 0.0));
        assert!(holds(2.05e-7, 0.0));
        assert!(holds(2.05e-7, 0.49 * TOL));
        assert!(!holds(2.05e-7, 0.51 * TOL));
        // In the extent all along, but for the rounding of its box: the gap alone.
        assert!(holds(0.9e-7, 0.999 * TOL));
        assert!(!holds(0.9e-7, 1.001 * TOL));
    }

    /// The same two sides through the pcurve the walk makes: the chord is off the side, the one
    /// found leaves the trimmed patch as the side does.
    #[test]
    fn a_side_that_leaves_the_patch_between_its_ends_is_not_within_it() {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        for (dip, within) in [(6e-7, false), (2.05e-7, true)] {
            of_dip(dip, |w, rim| {
                let [q0, qm, q1] =
                    [0.0, 0.5, 1.0].map(|t| w.foot(rim.other, rim.curve.point(t)).ok().unwrap().0);
                assert!(w.line(rim, over, q0, q1, TOL).ok().unwrap().is_none());
                let found = w.other_pcurve(rim, over, [q0, qm, q1], TOL).ok().unwrap();
                let v = found.unwrap().0.point(0.5).y;
                assert!((v - (2e-7 - dip)).abs() < 1e-8, "{v:e}");
                assert_eq!(
                    w.stays_within(rim, 0.0, 1.0).ok().unwrap(),
                    within,
                    "{dip:e}"
                );
            });
        }
    }

    /// The side comes down to the plane's own height only past the plane's end, 7 thousand times the
    /// tolerance from it: the point stays where the two are near (row PF7324).
    #[test]
    fn a_point_is_not_moved_to_a_height_off_the_patch_s_end() {
        let (k, z, root) = cubic();
        assert!(root > 0.008 && root < 0.009, "{root}");
        let (t, gap) = goes(3, &k, &z, 0.001);
        assert!(t == 0.0 && gap < TOL, "{t} {gap:e}");
    }

    /// The same side over a plane that reaches past the root meets it there, in one contact.
    #[test]
    fn a_point_is_moved_to_where_the_side_goes_through_the_patch() {
        let (k, z, root) = cubic();
        let (t, gap) = goes(3, &k, &z, 0.02);
        assert!((t - root).abs() < 1e-9 && gap < 1e-15, "{t} {gap:e}");
    }

    /// A plane that ends at `x = 0`, where the side `z = h - x^2 / 1000` stands half the tolerance
    /// over it. The side goes down through the plane at `x = -sqrt(1000 h)`, but the other way it
    /// leaves past the plane's end, on no side of it: the point stays.
    #[test]
    fn a_point_at_the_patch_s_end_stays() {
        let h = 0.5 * TOL;
        let k = [-1.0, -1.0, -1.0, 1.0, 1.0, 1.0];
        let (t, gap) = goes(2, &k, &[h - 1e-3, h + 1e-3, h - 1e-3], 0.0);
        assert!(t == 0.0 && gap < TOL, "{t} {gap:e}");
    }

    /// A side that rises to ten times the tolerance at `x = 0.1` and goes through the plane past
    /// `x = 0.2`: the steps, at 0.066 and 0.131, pass over the rise, and the meeting past it is no
    /// part of the contact at `x = 0`. The point stays.
    #[test]
    fn a_point_is_not_moved_to_a_separate_meeting() {
        let k = [
            -1.0, -1.0, -1.0, -0.3, 0.07, 0.08, 0.1, 0.12, 0.13, 0.2, 1.0, 1.0, 1.0,
        ];
        let h = 0.5 * TOL;
        let z = [0.1, h, h, h, 10.0 * TOL, h, h, h, -0.1, -0.2];
        let (t, gap) = goes(2, &k, &z, 1.0);
        assert!(t == 0.0 && gap < TOL, "{t} {gap:e}");
    }

    /// Both of a side's meetings with the plane are found, the near one level at `x = 0` and the
    /// one past the rise where the side goes through.
    #[test]
    fn separate_meetings_stay_separate() {
        let k = [
            -1.0, -1.0, -1.0, -0.05, 0.05, 0.08, 0.1, 0.12, 0.2, 0.4, 1.0, 1.0, 1.0,
        ];
        // Level at `x = 0`, half the tolerance up: twice `d` is the rise at the span's ends.
        let d = 1e-4;
        let c = 0.5 * TOL - 0.5 * d;
        let z = [
            0.1,
            c + d * 1.05 / 0.1,
            c,
            c + d * 0.13 / 0.1,
            1e-3,
            1e-3,
            1e-3,
            -1e-2,
            -0.1,
            -0.2,
        ];
        let at = of_graph(2, &k, &z, 1.0, |w, rim| {
            assert!(w.search(rim, rim.ivl, true).ok().unwrap());
            w.out
                .points
                .iter()
                .map(|p| (p.t, p.gap.mm()))
                .collect::<Vec<_>>()
        });
        let [near, far] = at[..] else {
            panic!("{at:?}")
        };
        assert!(near.0.abs() < 6e-3 && near.1 <= TOL, "{at:?}");
        assert!(far.0 > 0.12 && far.1 < 1e-15, "{at:?}");
    }
}
