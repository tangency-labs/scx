// Written for solidcorex. Apache-2.0.
//! A wall pinched along a straight line, opened (row `PF8542`): the tip of a three-cornered hole
//! exactly on a cutting plane, or a net's wall touching it along a ruling.
//!
//! The build leaves an edge of four fins there, two sharp ends of material meeting along it, and
//! `mouth` opens the like for a cylinder (PF2786). Here each end gets an edge of its own:
//!
//! - **a corner** (straight sides): the plane and the side meet at an angle `a` in the material.
//!   The new edge stands `d` off both, inside the material, which is `d cot(a / 2)` along each
//!   from where the two meet. The two angles make less than half a turn, so with the plane
//!   anywhere within the zone of the tip the two edges stand more than two zones apart for `d`
//!   the zone, and `d` is taken midway between that and the least that parts them so;
//! - **a tangent wall** (bent sides): as at a point ([`Corner::extent`]), back to where the wall
//!   has turned from the plane by half the zone, the edge midway between them.
//!
//! What is taken off is enclosed all along, never read at the line alone: each end's stretch by its
//! first derivative over every span it touches ([`straight`], [`Tangent::taken`]), each face's strip by
//! its partials over the whole of it ([`strip`]). A side that is straight at the line and bends before
//! its new end is in neither arm, and the line stays, said
//! ([`WarningKind::LineContactKept`](scx_brep::op::WarningKind::LineContactKept)).
//!
//! The new edges are straight between their two vertices; how far each stands off its two faces
//! is proved over the whole of it and recorded, within the zone too. Only a line whose
//! material is joined elsewhere is opened: one that alone holds two parts together stays (ruling B
//! of `PF3057`). A line that ends inside a side (a pocket's floor half way down the hole) has
//! more than four other edges at that end and is left as it is.

use super::{Corner, Cut, End, Opening, Reach, Tip, apart, around, end, joined, profile, solids};
use super::{along, middle, offset, stands};
use crate::build::Kept;
use crate::error::{BooleanDefect, BooleanError};
use crate::geom::Side;
use crate::imprint::{EndsRaised, reached_by};
use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, Fin, Origin, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::{
    budget::{Budget, Stop},
    cert::{Basis, Cert, Claim, Method, Reads, Recorded},
    extent1d::Extent1d,
    extent2d::Extent2d,
    frame::Sense,
    interval::Ivl,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_surface::{Aim, GapError, Surface, pcurve_edge_gap};
use std::{cmp::Ordering, collections::BTreeMap, sync::Arc};

/// The line's fins by side: the cutting plane's piece, then the wall's. By the fin, not its
/// face: a closed wall touched along one line runs up to it from both sides.
type Fans = [[Fin; 2]; 2];

/// One new edge's use on a face: the fin it takes the place of, its side, its place there.
struct Use {
    fin: Fin,
    side: usize,
    uv: Curve2,
}

pub(super) struct Strip {
    id: EdgeId,
    at: [Opening; 2],
    lines: [Curve; 2],
    /// The farthest each line stands off its faces.
    off: [f64; 2],
    uses: Vec<Use>,
    area: f64,
}

/// What an edge of four fins is.
pub(super) enum Found {
    /// No line between two thin ends of material joined elsewhere, or two hollows meeting.
    None,
    /// Such a line, left as it is: what opening it would take off is not proved small.
    Kept,
    /// Such a line, and its opening.
    Strip(Box<Strip>),
}

/// How far the end `tip` of `curve` goes on the way to `t`, a bound on its length over all of it;
/// `None` where it turns back or leaves the straight line it starts along by more than half the zone.
/// Read off the first derivative over every span the stretch touches: at the end alone a spline
/// says nothing of the span after the next knot.
fn straight(curve: &Curve, tip: &Tip, t: f64, zone: f64) -> Option<f64> {
    let [reach, off] = runs(curve, tip, t)?;
    (off <= 0.5 * zone).then_some(reach)
}

/// What [`straight`] reads: a bound on the stretch's length, and one on how far any of it stands off the
/// straight line it starts along; `None` where it turns back.
fn runs(curve: &Curve, tip: &Tip, t: f64) -> Option<[f64; 2]> {
    let long = (Ivl::from(t) - Ivl::from(tip.t)).mag();
    if long == 0.0 {
        return Some([0.0; 2]);
    }
    let whole = Ivl::new(t.min(tip.t), t.max(tip.t));
    let [first] = curve.enclose_derivs_over::<1>(whole).d;
    let (x, y) = across(tip.direction);
    let goes = along(first, tip.direction) * Ivl::from(tip.rate.signum());
    let off = (along(first, x).mag() + along(first, y).mag()) * long;
    let reach = first.norm().hi * long;
    (goes.lo > 0.0 && off.is_finite() && reach.is_finite()).then_some([reach, off])
}

/// How far the contact `id` stands at most off the straight line it starts along; `None` where that is
/// more than half the zone, or it turns back. A net's ruling is no stored line. It is not read as one
/// either, which is a promotion an operation may have turned off (docs/research/112): its own first derivative
/// over all of it says so, alike in both settings.
fn bent(d: &Draft, id: EdgeId, zone: f64) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = d.edge(id)?.shape()? else {
        return None;
    };
    if matches!(curve, Curve::Line(_)) {
        return Some(0.0);
    }
    let [_, off] = runs(curve, &Tip::read(d, (id, 0))?, interval.max())?;
    (off <= 0.5 * zone).then_some(off)
}

/// Two unit vectors square to `u` and each other.
fn across(u: Vec3) -> (Vec3, Vec3) {
    let least = if u.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
    let x = u.cross(least);
    let x = x * (1.0 / x.length());
    (x, u.cross(x))
}

/// How many parts [`strip`] takes a strip in, across, and [`lifted`] a line in, along: a wall that
/// curves away stands about half as far off as its slope at the far side says.
const PARTS: u8 = 8;

/// How far `had`, over its interval, lifted to `surface`, stands along `out` from the plane through
/// `origin`: signed, enclosed over all of it. The edge it is a use of may stand elsewhere, by up to the
/// zone or the gap on its record. Each part goes from its middle by the derivative over all of it.
fn lifted(
    surface: &Surface,
    (had, over): (&Curve2, Extent1d),
    (origin, out): (Point3, Vec3),
) -> Option<Ivl> {
    let at = |ts: Ivl| {
        let on = had.enclose_over(ts.lo, ts.hi);
        let uv = Extent2d::from_intervals(
            Extent1d::new(on.x.lo, on.x.hi)?,
            Extent1d::new(on.y.lo, on.y.hi)?,
        );
        surface.swept_jet_over(uv)
    };
    let stop = |i: u8| {
        let share = f64::from(i) / f64::from(PARTS);
        (over.min() + (over.max() - over.min()) * share).min(over.max())
    };
    let mut all: Option<Ivl> = None;
    for i in 0..PARTS {
        let part = Ivl::new(
            stop(i),
            if i + 1 == PARTS {
                over.max()
            } else {
                stop(i + 1)
            },
        );
        let mid = Ivl::from(0.5 * (part.lo + part.hi));
        let (here, j) = (at(mid)?.p, at(part)?);
        let [d] = had.enclose_derivs_over::<1>(part).d;
        let rate = along(j.su, out) * d.x + along(j.sv, out) * d.y;
        let here = along(offset(Point3::new(here.x, here.y, here.z), origin), out);
        let high = here + rate * (part - mid);
        all = Some(all.map_or(high, |a| a.hull(high)));
    }
    all.filter(|a| a.mag().is_finite())
}

/// The strip of `surface` between the pcurve `had`, over its interval, and the straight one between the
/// two places `to`, each point of the one with the other's at the same share of the way: the
/// farthest two such stand apart along the surface, and the farthest any of the strip stands from the
/// plane through `origin`, along its normal `out`, counted from where `had` itself stands ([`lifted`]).
/// Both by the partials over boxes that hold it.
fn strip(
    surface: &Surface,
    (had, over): (&Curve2, Extent1d),
    to: [Point2; 2],
    (origin, out): (Point3, Vec3),
) -> Option<[f64; 2]> {
    let from = lifted(surface, (had, over), (origin, out))?;
    let whole = Ivl::new(over.min(), over.max());
    let moves = had.enclose_derivs_over::<1>(whole).d[0];
    let long = Ivl::from(over.max()) - Ivl::from(over.min());
    let share = Ivl::new(0.0, 1.0);
    let start = had.point_over(Ivl::from(over.min()));
    // where it starts from `had`, and how much farther it gets on the way
    let apart = |a: Ivl, m: Ivl, p: f64, q: f64| {
        let (p, q) = (Ivl::from(p), Ivl::from(q));
        (p - a) + share * (q - p - m * long)
    };
    let [p, q] = to;
    let (du, dv) = (
        apart(start.x, moves.x, p.x, q.x),
        apart(start.y, moves.y, p.y, q.y),
    );
    let on = had.enclose_over(over.min(), over.max());
    // of the box from the one to the other, the part between two shares of the way across
    let side = |on: Ivl, p: f64, q: f64, d: Ivl, part: Ivl| {
        let all = on.hull(Ivl::from(p)).hull(Ivl::from(q));
        let at = on + part * d;
        Extent1d::new(all.lo.max(at.lo), all.hi.min(at.hi))
    };
    let (mut wide, mut at, mut high) = (Ivl::from(0.0), from, from.mag());
    let share = |i: u8| f64::from(i) / f64::from(PARTS);
    for i in 0..PARTS {
        let part = Ivl::new(share(i), share(i + 1));
        let uv = Extent2d::from_intervals(
            side(on.x, p.x, q.x, du, part)?,
            side(on.y, p.y, q.y, dv, part)?,
        );
        let j = surface.swept_jet_over(uv)?;
        let by = |a: Ivl, b: Ivl| (a * du + b * dv) * Ivl::from(1.0 / f64::from(PARTS));
        let step = Vec3::new(by(j.su.x, j.sv.x), by(j.su.y, j.sv.y), by(j.su.z, j.sv.z));
        wide = wide + step.norm();
        // anywhere within the part, and at its far side
        let up = along(step, out);
        high = high.max((at + up * Ivl::new(0.0, 1.0)).mag());
        at = at + up;
    }
    (wide.hi.is_finite() && high.is_finite()).then_some([wide.hi, high])
}

/// The four other edge ends at one end of the line, two a side in the order of [`Fans`].
struct Foot {
    v: VertexId,
    ends: [[End; 2]; 2],
}

/// The end beside `x` round the face it shares with it, and the fin of the line `id` beside it.
fn beside(d: &Draft, x: End, id: EdgeId) -> Option<(End, Fin)> {
    let edge = d.edge(x.0)?;
    if edge.fins().len() != 2 {
        return None;
    }
    let (mut next, mut on) = (None, None);
    for fin in edge.fins() {
        let [before, after] = around(d, fin.face, x.0, fin.sense)?;
        let first = (x.1 == 0) == (fin.sense == Sense::Forward);
        let u = if first { before } else { after };
        if u.edge == id {
            let is = |f: &Fin| f.face == fin.face && f.sense == u.sense;
            on = d.edge(id)?.fins().find(is);
        } else {
            next = Some(end(u, first));
        }
    }
    Some((next?, on?))
}

impl Foot {
    fn read(d: &Draft, v: VertexId, ends: &[End], id: EdgeId, fans: Fans) -> Option<Self> {
        if ends.len() != 4 {
            return None;
        }
        let of = |fin: Fin| {
            ends.iter()
                .find_map(|&x| beside(d, x, id).filter(|b| b.1 == fin).map(|b| (x, b.0)))
        };
        let mut out = [[(id, 0); 2]; 2];
        for (out, [plane, side]) in out.iter_mut().zip(fans) {
            let ((p, q), (r, s)) = (of(plane)?, of(side)?);
            if q != r || s != p {
                return None;
            }
            *out = [p, r];
        }
        Some(Self { v, ends: out })
    }

    fn tips(&self, d: &Draft) -> Option<Vec<Tip>> {
        let all = self.ends.iter().flatten();
        all.map(|&x| Tip::read(d, x)).collect()
    }

    /// The opening from its cuts and the two new points.
    fn opening(
        &self,
        d: &Draft,
        cuts: Vec<Cut>,
        points: [Point3; 2],
        reach: f64,
    ) -> Option<Opening> {
        let mut points = points.map(|p| (p, 0.0));
        for c in &cuts {
            let (p, miss) = points.get_mut(c.side)?;
            *miss = f64::max(*miss, stands(d, c, *p)?);
        }
        Some(Opening {
            v: self.v,
            points,
            cuts,
            width: 0.0,
            reach,
        })
    }

    /// Straight sides: each new point `off` from both of its side's two edges, inside.
    fn corner(&self, d: &Draft, zone: f64) -> Option<Opening> {
        let tips = self.tips(d)?;
        let mut sides = Vec::with_capacity(2);
        for [a, b] in tips.as_chunks::<2>().0 {
            let at = |t: &Tip| match d.edge(t.end.0)?.shape()? {
                EdgeShape::Curve { curve, .. } => Some(curve.point(t.t)),
                EdgeShape::Collapsed => None,
            };
            let (p, q) = (at(a)?, at(b)?);
            let (u, w) = (a.direction, b.direction);
            let cosine = u.dot(w);
            let square = 1.0 - cosine * cosine;
            // where the two lines come nearest: they meet there, both in the end's own face
            let between = q - p;
            let l = (between.dot(u) - cosine * between.dot(w)) / square;
            let m = (cosine * between.dot(u) - between.dot(w)) / square;
            // half the angle between them, as `cot = (1 + cos) / sin`
            let cot = (1.0 + cosine) / scx_num::vector3d::sqrt(square);
            // the point a unit off both: that far along each, and a unit across
            let unit = (u + w) * (cot / (1.0 + cosine));
            if !(cot.is_finite() && cot > 0.0 && l.is_finite() && m.is_finite()) {
                return None;
            }
            sides.push(((p + u * l), unit, [(a, l), (b, m)], cot));
        }
        let [(p, u, ta, ca), (q, w, tb, cb)] = &sides[..] else {
            return None;
        };
        // the least `off` that puts the two points two zones apart, and midway from it to the zone
        let (from, by) = (*q - *p, *w - *u);
        let (k2, k1, k0) = (
            by.length_squared(),
            from.dot(by),
            from.length_squared() - 4.0 * zone * zone,
        );
        let root = scx_num::vector3d::sqrt(k1 * k1 - k2 * k0);
        let least = (root - k1) / k2;
        if least.partial_cmp(&zone) != Some(Ordering::Less) {
            return None;
        }
        let off = (0.5 * (least + zone)).max(0.0);
        let mut cuts = Vec::with_capacity(4);
        let mut reach = 0.0_f64;
        for (side, (ends, cot)) in [(ta, ca), (tb, cb)].into_iter().enumerate() {
            for (tip, l) in ends {
                // never past where the end was: a net has no surface there. Short of the tip the
                // new vertex then stands off the end by what is left, under the zone or so, and
                // records it.
                let run = (l + off * cot).max(0.0);
                let t = tip.t + tip.rate * run;
                let EdgeShape::Curve { curve, interval } = d.edge(tip.end.0)?.shape()? else {
                    return None;
                };
                // it may not be used up
                let kept = if tip.end.1 == 0 {
                    t < interval.max()
                } else {
                    t > interval.min()
                };
                if !(kept && t.is_finite()) {
                    return None;
                }
                reach = reach.max(straight(curve, tip, t, zone)?);
                cuts.push(Cut {
                    end: tip.end,
                    t,
                    side,
                });
            }
        }
        self.opening(d, cuts, [*p + *u * off, *q + *w * off], reach)
    }

    /// The common tangent across the line, and where each end leaves it.
    fn tangent(&self, d: &Draft) -> Option<(Corner, Vec<Reach>)> {
        let ends: Vec<End> = self.ends.iter().flatten().copied().collect();
        let c = Corner::read(d, self.v, &ends)?;
        let mut reaches = Vec::with_capacity(4);
        for (i, t) in c.tips.iter().enumerate() {
            let EdgeShape::Curve { curve, .. } = d.edge(t.end.0)?.shape()? else {
                return None;
            };
            let r = c.line.reach(curve, t);
            // the plane's end is straight, the side's bent, and the two go one way
            if (t.bend == 0.0) != (i % 2 == 0) {
                return None;
            }
            reaches.push(r);
        }
        let [a, b, x, y] = &reaches[..] else {
            return None;
        };
        (a.side == b.side && x.side == y.side && a.side != x.side).then_some((c, reaches))
    }

    /// Bent sides, taken back to `s` along the common tangent, by the side of [`Fans`].
    fn bent(
        &self,
        d: &Draft,
        (c, ends): &(Corner, Vec<Reach>),
        s: f64,
        zone: f64,
    ) -> Option<Opening> {
        let o = c.trim(d, ends, s, zone)?;
        let side = |e: End| self.ends.iter().position(|x| x.contains(&e));
        let mut cuts = Vec::with_capacity(4);
        let mut at: [Vec<_>; 2] = [Vec::new(), Vec::new()];
        for c in o.cuts {
            let i = side(c.end)?;
            let EdgeShape::Curve { curve, .. } = d.edge(c.end.0)?.shape()? else {
                return None;
            };
            at.get_mut(i)?.push(curve.point(c.t));
            cuts.push(Cut { side: i, ..c });
        }
        let [p, q] = at.map(|x| middle(&x));
        self.opening(d, cuts, [p?, q?], o.reach)
    }
}

impl Strip {
    /// The strip along the edge `id` of four fins, the other edge ends at a vertex being `at` it;
    /// `None` where it is no such contact, or one to be left (module docs).
    ///
    /// # Errors
    ///
    /// The search for what a new edge stands off its faces was stopped, ran out of work or failed:
    /// that says nothing of the contact.
    pub(super) fn read(
        d: &Draft,
        id: EdgeId,
        at: impl Fn(VertexId) -> Vec<End>,
        kept: &BTreeMap<FaceId, Kept>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Found, BooleanError> {
        let Some(fans) = Self::contact(d, id, at, kept, zone) else {
            return Ok(Found::None);
        };
        let (fans, feet) = fans;
        let Some(at) = Self::openings(d, &feet, zone) else {
            return Ok(Found::Kept);
        };
        for o in &at {
            match o.connected(d, Some(id)).and_then(|()| material(d, o, fans)) {
                Some(true) => {}
                Some(false) => return Ok(Found::None),
                None => return Ok(Found::Kept),
            }
        }
        let strip = Self::along(d, id, fans, at, zone, budget, stop)?;
        Ok(strip.map_or(Found::Kept, |s| Found::Strip(Box::new(s))))
    }

    /// The fans of the edge `id` and its two feet, where it is a line between two thin ends of
    /// material joined elsewhere.
    fn contact(
        d: &Draft,
        id: EdgeId,
        at: impl Fn(VertexId) -> Vec<End>,
        kept: &BTreeMap<FaceId, Kept>,
        zone: f64,
    ) -> Option<(Fans, [Foot; 2])> {
        let edge = d.edge(id)?;
        bent(d, id, zone)?;
        // One operand's two fins lie on one plane, its piece either side of the line.
        let of = |side: Side| {
            let mut own = edge
                .fins()
                .filter(|f| kept.get(&f.face).is_some_and(|k| k.side == side));
            let two = [own.next()?, own.next()?];
            (own.next().is_none()).then_some(two)
        };
        let (a, b) = (of(Side::A)?, of(Side::B)?);
        let flat = |[f, g]: [Fin; 2]| {
            let (f, g) = (d.face(f.face)?, d.face(g.face)?);
            let one = matches!(f.surface(), Surface::Plane(_)) && f.surface() == g.surface();
            Some(one)
        };
        let (planes, walls) = if flat(b)? {
            (b, a)
        } else if flat(a)? {
            (a, b)
        } else {
            return None;
        };
        let [v, q] = edge.ends();
        if v == q {
            return None;
        }
        let (at_v, at_q) = (at(v), at(q));
        // which wall goes with which piece of the plane, both ends alike
        let feet = |fans| {
            Some([
                Foot::read(d, v, &at_v, id, fans)?,
                Foot::read(d, q, &at_q, id, fans)?,
            ])
        };
        let straight = [[planes[0], walls[0]], [planes[1], walls[1]]];
        let turned = [[planes[0], walls[1]], [planes[1], walls[0]]];
        let (fans, feet) = feet(straight)
            .map(|x| (straight, x))
            .or_else(|| feet(turned).map(|x| (turned, x)))?;
        (joined(d, &fans.map(|x| x.map(|f| f.face).to_vec())) == Some(true)).then_some((fans, feet))
    }

    /// Where each foot is taken back to.
    fn openings(d: &Draft, feet: &[Foot; 2], zone: f64) -> Option<[Opening; 2]> {
        let bends: Vec<bool> = {
            let mut all = feet[0].tips(d)?;
            all.extend(feet[1].tips(d)?);
            all.iter().map(|t| t.bend != 0.0).collect()
        };
        Some(if bends.iter().all(|b| !b) {
            [feet[0].corner(d, zone)?, feet[1].corner(d, zone)?]
        } else {
            let read = [feet[0].tangent(d)?, feet[1].tangent(d)?];
            let mut s = 0.0_f64;
            for (c, ends) in &read {
                s = s.max(c.extent(ends, zone)?);
            }
            [
                feet[0].bent(d, &read[0], s, zone)?,
                feet[1].bent(d, &read[1], s, zone)?,
            ]
        })
    }

    /// The new edges on their faces, and what they take off; `None` where that is not proved small.
    fn along(
        d: &Draft,
        id: EdgeId,
        fans: Fans,
        at: [Opening; 2],
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, BooleanError> {
        let Some((lines, places, size)) = Self::laid(d, id, fans, &at, zone) else {
            return Ok(None);
        };
        let Some(range) = Extent1d::new(0.0, 1.0) else {
            return Err(BooleanError::Defect(BooleanDefect::Build));
        };
        let mut off = [0.0_f64; 2];
        let mut uses = Vec::with_capacity(4);
        for Use { fin, side, uv } in places {
            let (Some(face), Some(curve), Some(most)) =
                (d.face(fin.face), lines.get(side), off.get_mut(side))
            else {
                return Err(BooleanError::Defect(BooleanDefect::Build));
            };
            let aim = Aim::near(zone);
            let gap = pcurve_edge_gap(face.surface(), &uv, curve, &range, aim, budget, stop);
            let gap = match gap {
                Ok(b) => b,
                // stopped, out of work or at fault: passed on; else what it came to
                Err(GapError::Undecided { reached, why }) => reached_by(id, reached, why)?,
                Err(GapError::BadAim { .. }) => {
                    return Err(BooleanError::Defect(BooleanDefect::Build));
                }
                Err(_) => return Ok(None),
            };
            // as a point's opening: past that it is no contact of this kind
            if gap.upper().partial_cmp(&(3.0 * zone)) != Some(Ordering::Less) {
                return Ok(None);
            }
            *most = most.max(gap.upper());
            uses.push(Use { fin, side, uv });
        }
        // Each side takes a strip off the plane and one off the wall, each `reach` wide at most, and a
        // corner off each end. The wall's stands `high` over the plane at most, so a side's volume is
        // `reach x high` along the line: within the area by the zone, as recorded, for `high` to twice the
        // zone, and past that the area says more.
        let long = lines.iter().map(|l| l.point(0.0).distance(l.point(1.0)));
        let long = long.fold(0.0, f64::max);
        let [reach, high] = size;
        let reach = reach.max(at[0].reach).max(at[1].reach);
        if high.partial_cmp(&(3.0 * zone)) != Some(Ordering::Less) {
            return Ok(None);
        }
        let area = (2.0 * high / zone).max(4.0) * reach * (long + 2.0 * reach);
        Ok(Some(Self {
            id,
            at,
            lines,
            off,
            uses,
            area,
        }))
    }

    /// The new lines, the place of each on its faces, and over all four strips between the line and
    /// them the widest and the farthest any of it stands off the plane.
    fn laid(
        d: &Draft,
        id: EdgeId,
        fans: Fans,
        at: &[Opening; 2],
        zone: f64,
    ) -> Option<([Curve; 2], Vec<Use>, [f64; 2])> {
        let line = |side: usize| {
            let [p, q] = [&at[0], &at[1]].map(|o| o.points.get(side).map(|x| x.0));
            Some(Curve::Line(Line::through(p?, q?).ok()?))
        };
        let lines = [line(0)?, line(1)?];
        let edge = d.edge(id)?;
        let EdgeShape::Curve { curve, interval } = edge.shape()? else {
            return None;
        };
        let Surface::Plane(plane) = d.face(fans[0][0].face)?.surface() else {
            return None;
        };
        let out = plane.frame().z().as_vec();
        // It is straight but for `bent`: between its ends it stands no farther off the plane than at one
        // of them, but for that much there and at the far end.
        let over = |t: f64| {
            let p = curve.point_over(Ivl::from(t));
            along(offset(p, plane.frame().origin()), out)
        };
        let line = over(interval.min()).hull(over(interval.max()));
        let bent = Ivl::from(2.0) * Ivl::from(bent(d, id, zone)?);
        let (mut wide, mut high) = (0.0_f64, (Ivl::from(line.mag()) + bent).hi);
        let mut uses = Vec::with_capacity(4);
        for fin in edge.fins() {
            let side = fans.iter().position(|x| x.contains(&fin))?;
            let [before, after] = around(d, fin.face, id, fin.sense)?;
            let (first, last) = if fin.sense == Sense::Forward {
                ((before, end(before, true)), (after, end(after, false)))
            } else {
                ((after, end(after, false)), (before, end(before, true)))
            };
            let place = |o: &Opening, (u, x): (&EdgeUse, End)| profile(u, o.cut(x)?.t);
            let to = [place(&at[0], first)?, place(&at[1], last)?];
            let face = d.face(fin.face)?;
            let own = face.record().loops.iter().flat_map(|l| &l.uses);
            let own = own
                .into_iter()
                .find(|u| u.edge == id && u.sense == fin.sense)?;
            let UseGeom::Pcurve {
                curve: had,
                interval,
            } = &own.geom
            else {
                return None;
            };
            let [w, h] = strip(
                face.surface(),
                (had, *interval),
                to,
                (plane.frame().origin(), out),
            )?;
            wide = wide.max(w);
            high = high.max(h);
            let uv = Curve2::Line(Line2::through(to[0], to[1]).ok()?);
            uses.push(Use { fin, side, uv });
        }
        Some((lines, uses, [wide, high]))
    }

    pub(super) fn cuts(&self) -> impl Iterator<Item = &Cut> {
        self.at.iter().flat_map(|o| &o.cuts)
    }

    pub(super) const fn edge(&self) -> EdgeId {
        self.id
    }

    pub(super) const fn area(&self) -> f64 {
        self.area
    }

    pub(super) fn apply(self, d: &mut Draft, raised: &EndsRaised, zone: f64) -> Option<()> {
        let [one, two] = &self.at;
        let (a, b) = (one.apply(d, raised, zone)?, two.apply(d, raised, zone)?);
        let range = Extent1d::new(0.0, 1.0)?;
        let [first, second] = self.lines;
        let geom = |curve: Curve, side: usize| {
            let (p, q) = (*a.get(side)?, *b.get(side)?);
            let at = curve.point(0.0);
            let shape = EdgeShape::Curve {
                curve,
                interval: range,
            };
            let mut g = EdgeGeom::new(shape, [p, q]);
            // Recorded within the zone too: the edge stands off both its faces all along, and the
            // body's volume is closed over the strip between only where that is on record
            // (`scx_mass`, "Gap closure"). Left out, the volume misses the strip's length times its
            // width times its distance from the body's middle.
            // The number bounds the whole edge: it is the proved upper end of each face's gap over
            // all of the edge's interval, the larger of the two, not a reading at stations.
            let acc = apart(*self.off.get(side)?, at)?;
            let basis = Basis::Certified(Cert {
                claim: Claim::CurveOnSurfaces,
                bound: acc.length(),
                method: Method::Interval,
                reads: Reads::NONE,
            });
            g.accuracy = Some(Arc::new(Recorded { acc, basis }));
            Some(g)
        };
        *d.edge_mut(self.id)? = geom(first, 0)?;
        let other = d.add_edge(geom(second, 1)?).ok()?;
        d.derive(other, Origin::Edge(self.id)).ok()?;
        for Use { fin, side, uv } in self.uses {
            d.edit_face(fin.face, |face| {
                let mut uses = face.loops.iter_mut().flat_map(|l| &mut l.uses);
                let u = uses.find(|u| u.edge == self.id && u.sense == fin.sense)?;
                let geom = UseGeom::Pcurve {
                    curve: uv,
                    interval: range,
                };
                *u = EdgeUse::new(*[self.id, other].get(side)?, fin.sense, geom);
                Some(())
            })??;
        }
        Some(())
    }
}

/// Whether each side of `o` is a sharp end of material: at the plane's piece of it the wall's end
/// leaves to the material side, by an enclosed distance. (Two hollows meeting along a line inside
/// material leave to the other side, as a union's crevice does; they stay.)
fn material(d: &Draft, o: &Opening, fans: Fans) -> Option<bool> {
    for (side, [plane, wall]) in fans.into_iter().enumerate() {
        let face = d.face(plane.face)?;
        let Surface::Plane(p) = face.surface() else {
            return Some(false);
        };
        let out: Vec3 = match solids(d, face)? {
            [None, Some(_)] => p.frame().z().as_vec(),
            [Some(_), None] => -p.frame().z().as_vec(),
            _ => return Some(false),
        };
        let own = o.cuts.iter().filter(|c| c.side == side);
        let on = |c: &&Cut| {
            d.edge(c.end.0)
                .is_some_and(|e| e.fins().any(|f| f.face == wall.face))
        };
        let c = own.into_iter().find(on)?;
        let EdgeShape::Curve { curve, .. } = d.edge(c.end.0)?.shape()? else {
            return None;
        };
        let far = curve.point_over(Ivl::from(c.t));
        let height = along(offset(far, p.frame().origin()), out).hi;
        if height.partial_cmp(&0.0) != Some(Ordering::Less) {
            return Some(false);
        }
    }
    Some(true)
}

#[cfg(test)]
mod tests;
