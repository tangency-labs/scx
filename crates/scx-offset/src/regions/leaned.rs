// Written for solidcorex. Apache-2.0.
//! The shell of a drafted prism whose corners the wall uses up (row `PF12069`).
//!
//! **Cavity.** At every height it is the intersection of the sides there, each moved in by the
//! wall. A side leaning by the slope `g` moves by `t sqrt(1 + g^2)` in the plane across the axis for
//! a wall `t` along its normal, and by `g` more for each unit of height. Where all sides lean alike
//! the cavity's sections are one region's, moved: the drafted extrusion ([`scx_taper::extrude`]) of
//! the widest one. A corner used up on the way ends there in a point, its walls meeting sharp beyond
//! it. One used up at the widest section already is sharp all along.
//!
//! **Certificate.** Every vertex lies on a cap, so the sides follow one another alike at every
//! height, and one section says of all that the body is the intersection of its sides. That says
//! nothing of how alike they lean. So each face, a cap too, is held to its own offset: how far the
//! surface made for it stands from that offset at both ends of the solid that is cut away, what runs
//! past an open cap included, and across the whole outline ([`Leaned::off`]). For a plane the
//! distance is linear in the height, for a cone it is bounded by a convex function of it, so the ends
//! bound the way between.
//!
//! **Corners.** Two walls each near their place meet further from theirs, the more so the sharper or
//! the flatter their corner, and a corner that runs out does so at a height found from a small slope.
//! [`corner_off`] bounds how far the places where flat walls meet, and where they run out, can be
//! from those of the walls' own offsets; the route is taken only where that too is within the
//! approximation tolerance. That says nothing of where along a wall a round begins that the cavity
//! keeps: it is tangent there, and only the two surfaces are held to their places. Where the bound is
//! more, the ordinary route answers.
//!
//! **Inside corners, holes and corners that run out.** Such an outline is no intersection of its sides.
//! Its sections are the outline's own, moved in ([`outline`]). A corner of the body's own may run out in
//! its cone's tip, an outside one towards the narrow end and an inside one towards the wide end. Every
//! other vertex is on a cap or only cuts an edge in two, so the outline read between those tips
//! ([`height_to_read`]) is the body's all the way but for the corners that run out. The cavity's outside
//! corners do so too. An inside one of the cavity has the wall more of radius; where that runs out all
//! the same before the wide end, it would have to come back on the way, which a drafted extrusion doesn't
//! make, and the ordinary route answers.
//!
//! **Closing.** The walls may meet before the narrow end: the cavity ends in a ridge or a point there,
//! as the drafted extrusion does. A cap asked open that it does not reach can't be opened. It gets the
//! wall of a closed one, as in the shell without that pick, and is named
//! ([`NotHonoured::ShellSealed`], row `PF12184`). Corners run out no later than the walls meet: a corner's
//! radius and that of the largest disc in the section shrink alike, and the disc's is no less.
//!
//! **Reads.** Nothing here reads a trim before it is paid for: a face's side is told from its
//! surface and a vertex. The section does read them, so they are paid for part by part before it
//! ([`read_whole`]), the same on a body read before.

mod outline;

use std::collections::BTreeSet;

use scx_boolean::{NoItems, section};
use scx_brep::op::{Cx, Done, NotHonoured, Report, StepBudget, Warning, WarningKind};
use scx_brep::{Brep, Changes, EdgeShape, Entity, Face, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion as Exact;
use scx_num::fmath::{atan2, hypot, sin_cos, tan};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Loop, Region, Segment};
use scx_surface::{Plane, Surface};

use super::{
    PARALLEL, Reading, Side, boolean, intersect, parallel, planar_err, proved_sides, sheet_regions,
};
use crate::error::OffsetError;
use crate::shell::{Outer, Shelled};

/// The one balance of the route's steps, and what of it others have told already.
struct Balance {
    budget: StepBudget,
    /// What the steps noted on the scratch themselves.
    noted: u64,
    /// The steps' reports, composed.
    report: Report<NoItems>,
}

impl Balance {
    /// Polls the stop, then charges `n` units for what is read next.
    fn pay(&mut self, n: usize, stop: &Stop) -> Result<(), OffsetError> {
        #[cfg(test)]
        tests::sets_the_stop(stop);
        stop.check().map_err(|_| OffsetError::Stopped)?;
        let n = u64::try_from(n).unwrap_or(u64::MAX);
        self.budget.charge(n).map_err(|_| OffsetError::Exhausted)
    }

    /// [`Balance::pay`] for a walk over `n` slots of a table, freed ones too, the stop polled for each
    /// thousand.
    fn slots(&mut self, n: usize, stop: &Stop) -> Result<(), OffsetError> {
        let mut left = n;
        while left > 0 {
            let some = left.min(1024);
            self.pay(some, stop)?;
            left -= some;
        }
        Ok(())
    }

    /// `f` on what is left, and what it did taken off: what it charged or noted on the scratch.
    fn step<T, E>(
        &mut self,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut Cx<'_>) -> Result<T, E>,
    ) -> Result<T, E> {
        #[cfg(test)]
        tests::sets_the_stop(cx.stop);
        let (used, lost) = (self.budget.used(), cx.scratch.unreported());
        let made = cx.metered(&mut self.budget, f);
        let charged = self.budget.used().saturating_sub(used);
        let lost = cx.scratch.unreported().saturating_sub(lost);
        self.budget.record(lost.saturating_sub(charged));
        self.noted = self.noted.saturating_add(lost);
        made
    }

    /// [`Balance::step`] for an operation with a report, which is composed with the others whole;
    /// the work it tells is taken off where it is more than was charged.
    fn told<E>(
        &mut self,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut Cx<'_>) -> Result<Done<NoItems>, E>,
    ) -> Result<(Brep, Changes), E> {
        let used = self.budget.used();
        let Done {
            body,
            changes,
            report,
        } = self.step(cx, f)?;
        let charged = self.budget.used().saturating_sub(used);
        self.budget.record(report.work.saturating_sub(charged));
        self.report.extend(report);
        Ok((body, changes))
    }

    /// The steps' report with the rest of the work, the route's own, which no step tells.
    fn close(self) -> Report<NoItems> {
        let own = self.own();
        let Self { report, .. } = self;
        let rest = own.saturating_sub(report.work);
        report.plus_work(rest)
    }

    /// The work no one else tells.
    fn own(&self) -> u64 {
        self.budget.used().saturating_sub(self.noted)
    }
}

/// A face as it is, not as the side read for it.
#[derive(Clone, Copy)]
enum Is {
    /// A plane through `q`, `out` its unit normal away from the material.
    Plane { q: Point3, out: Vec3 },
    /// A cone about `up` (a unit vector on the reading's axis, upward) through `at`, of radius `r`
    /// there and growing by `grows` for each unit along `up`.
    Cone {
        at: Point3,
        up: Vec3,
        r: f64,
        grows: f64,
    },
}

/// One wall's face as read.
struct Wall {
    /// The direction it faces, about the axis.
    faces: f64,
    /// Its side at the height the body is read at, a corner's as its circle.
    side: Side,
    /// An outside corner's reading by its two rails, where it has them on both caps.
    round: Option<Side>,
    slope: f64,
    is: Is,
}

/// A cap's face: a point of it, its unit normal out, and whether it is open.
#[derive(Clone, Copy)]
struct Cap {
    face: FaceId,
    q: Point3,
    out: Vec3,
    open: bool,
}

/// A drafted prism as read ([`leaned`]).
struct Leaned {
    /// Its sides at the height `at`, in the order they face round the axis; none where they are not
    /// `ordered`.
    reading: Reading,
    /// Every corner is an outside one between two flat walls, from cap to cap.
    ordered: bool,
    /// An inside corner of the body's own runs out on the way.
    inside_tip: bool,
    /// The height the body is read at, where it has all its corners ([`height_to_read`]).
    at: f64,
    /// How far each side moves out for a unit of height.
    slope: f64,
    /// Each wall's face as it is, with the side made for it.
    walls: Vec<(Side, Is)>,
    caps: Vec<Cap>,
    /// The outline's box, and the lengths from its middle to its corners.
    middle: [f64; 2],
    half: [f64; 2],
}

/// The shell of a drafted prism by the inward wall `t < 0` where the wall uses a corner's radius up
/// at one of the cavity's ends or both, chosen from the faces before any offset runs; `None` for
/// every other body and wall, where the certificate fails, and where a step refuses (module docs).
///
/// The cavity runs past an open cap by the wall's thickness, and ends the wall inside a closed one, or
/// where its walls meet before that. A cap asked open that they close it under is walled as a closed
/// one, and named.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], all steps being on one budget.
pub(crate) fn corner_used_up(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let mut balance = Balance {
        budget: cx.budget(),
        noted: 0,
        report: Report::empty(0),
    };
    match used_up(body, opened, outer, t, &mut balance, cx) {
        Ok(Some((body, changes, sealed))) => {
            let mut report = balance.close();
            report
                .warnings
                .extend(sealed.into_iter().map(|face| Warning {
                    entity: Entity::Face(face),
                    kind: WarningKind::PickNotHonoured {
                        why: NotHonoured::ShellSealed,
                    },
                }));
            Ok(Some(Done::new(body, changes, report.kind())))
        }
        // What was read for nothing counts before the next route is given its share.
        none => {
            cx.scratch.note_unreported(balance.own());
            none.map(|_| None)
        }
    }
}

/// `e` where it is a stop or a spent budget, else a refusal of the route alone.
fn declined<T>(e: Option<OffsetError>) -> Result<Option<T>, OffsetError> {
    e.map_or(Ok(None), Err)
}

/// The heights a cavity of the inward wall `t` ends at between `caps`, each with whether it is open,
/// and those its tool is made to.
fn heights([low, high]: [(f64, bool); 2], t: f64) -> [[f64; 2]; 2] {
    let ends = [
        if low.1 { low.0 } else { low.0 - t },
        if high.1 { high.0 } else { high.0 + t },
    ];
    let lo = if low.1 { low.0 + t } else { ends[0] };
    let hi = if high.1 { high.0 - t } else { ends[1] };
    [ends, [lo, hi]]
}

/// [`corner_used_up`] on `balance`, with the caps asked open that stay closed.
fn used_up(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    balance: &mut Balance,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes, Vec<FaceId>)>, OffsetError> {
    // perf: a walk over the faces for the first cone; only a body that has one is read further.
    let Some(mut read) = leaned(body, opened, t, balance, cx.stop)? else {
        return Ok(None);
    };
    let (reading, slope) = (&read.reading, read.slope);
    let Some(caps @ [low, high]) = reading.caps else {
        return Ok(None);
    };
    let res = body.resolution();
    let tol = res.zone().mm();
    let middle = read.at;
    let moved = |z: f64| t * hypot(1.0, slope) + slope * (z - middle);
    let [ends, [lo, hi]] = heights(caps, t);
    balance.pay(read.walls.len(), cx.stop)?;
    let used_up = read.walls.iter().any(|(side, _)| {
        matches!(side, Side::Circle { r, inside: true, .. }
            if ends.iter().any(|&z| r + moved(z) <= tol))
    });
    if !(used_up || read.inside_tip) || ends[1] - ends[0] < tol {
        return Ok(None);
    }
    balance.pay(read.walls.len() + read.caps.len(), cx.stop)?;
    let limit = res.approx().mm();
    let held = |read: &Leaned, [lo, hi]: [f64; 2]| {
        let off = read.off(t, [(lo, moved(lo)), (hi, moved(hi))], tol);
        off.filter(|&off| off <= limit)
    };
    let Some(mut off) = held(&read, [lo, hi]) else {
        return Ok(None);
    };
    let fr = reading.frame;
    let at = fr.origin() + fr.z().as_vec() * middle;
    let Some(across) = Frame::new(at, fr.z().as_vec(), fr.x().as_vec()) else {
        return Ok(None);
    };
    let across = Surface::Plane(Plane::new(across));
    read_whole(body, balance, cx.stop)?;
    let cut = match balance.told(cx, |cx| section(body, &across, cx)) {
        Ok((cut, _)) => cut,
        Err(e) => return declined(OffsetError::of_spent(e.kind())),
    };
    let budget = &mut *balance.budget;
    let Some(p) = sheet_regions(&cut, &fr, at, reading.bounds, res, budget, cx)? else {
        return Ok(None);
    };
    let [section] = p.as_slice() else {
        return Ok(None);
    };
    // What the outline read stands from the walls' sides, which goes into every bound below.
    let mut apart = 0.0;
    outline::pay(budget, outline::size(section), cx.stop)?;
    let way = if read.ordered && outline::convex(section) {
        let Some(sides) = proved_sides(reading, &p, t, res, budget, cx)? else {
            return Ok(None);
        };
        // A corner read as its whole circle has no rails to stand on its walls.
        if !(sides.iter()).all(|(s, _)| matches!(s, Side::Line { .. } | Side::Round { .. })) {
            return Ok(None);
        }
        Way::Sides(sides, reading.bounds)
    } else {
        let n = outline::size(section).saturating_mul(read.walls.len());
        outline::pay(budget, n, cx.stop)?;
        let Some(off) = read.apart_from(section) else {
            return Ok(None);
        };
        apart = off;
        Way::Outline(section.clone())
    };
    off += apart;
    if off > limit {
        return Ok(None);
    }
    // Up the way it narrows, so that a corner only ever runs out.
    let at_low = slope > 0.0;
    let narrow_of = |ends: [f64; 2]| if at_low { ends[0] } else { ends[1] };
    let (mut narrow, mut tool) = (narrow_of(ends), [lo, hi]);
    let Some(mut least) = way.section(moved(narrow), res, budget, cx)? else {
        return Ok(None);
    };
    let mut sealed = Vec::new();
    if least.is_empty() && (if at_low { low.1 } else { high.1 }) {
        // The walls meet under the cap asked open: it is closed like any other.
        let mut shut = caps;
        if at_low {
            shut[0].1 = false;
        } else {
            shut[1].1 = false;
        }
        let ends;
        [ends, tool] = heights(shut, t);
        if ends[1] - ends[0] < tol {
            return Ok(None);
        }
        balance.pay(read.walls.len() + 2 * read.caps.len(), cx.stop)?;
        let z = fr.z().as_vec();
        for cap in &mut read.caps {
            if (cap.out.dot(z) > 0.0) != at_low {
                cap.open = false;
                sealed.push(cap.face);
            }
        }
        let Some(now) = held(&read, tool) else {
            return Ok(None);
        };
        (off, narrow) = (now + apart, narrow_of(ends));
        let Some(now) = way.section(moved(narrow), res, &mut balance.budget, cx)? else {
            return Ok(None);
        };
        least = now;
    }
    let (from, to) = if at_low {
        (tool[1], tool[0])
    } else {
        (tool[0], tool[1])
    };
    let Some(wide) = way.section(moved(from), res, &mut balance.budget, cx)? else {
        return Ok(None);
    };
    let [region] = wide.as_slice() else {
        return Ok(None);
    };
    // Where the walls meet on the way no disc is clear of them all up to there, and the widest section
    // is measured.
    let closes = least.is_empty();
    let (section, height) = match least.as_slice() {
        [] => (region, from),
        [least] => (least, narrow),
        _ => return Ok(None),
    };
    balance.pay(
        4 * outline::size(region) + 3 * outline::size(section) + 2 * read.walls.len(),
        cx.stop,
    )?;
    let corners = match way {
        Way::Sides(..) => {
            let within: Vec<[f64; 2]> = (section.outer().segments().iter())
                .map(|s| [s.start().x, s.start().y])
                .collect();
            read.corners(&within, moved(height))
        }
        Way::Outline(ref p) => {
            // An inside corner gone at the wide end would have to come back. Where the cavity has one, which
            // walls meet is told only while none runs out; without one they stay in their order, and the
            // corners are those of the two ends and those a wall runs out in.
            let same = outline::same_walls(region, section);
            let told = outline::inside_arcs(region) == outline::inside_arcs(p)
                && (outline::convex(region) || (same && !closes));
            let measured = |r: &Region, further: f64| {
                let joints = told.then(|| outline::joints(r, further, tol)).flatten();
                joints.map(|[turn, slim]| Corners { turn, slim })
            };
            let wide = measured(region, moved(narrow) - moved(from));
            if same {
                wide
            } else {
                let both = wide.zip(measured(section, 0.0));
                both.map(|(a, b)| a.least(b).running_out())
            }
        }
    };
    let corners = corners.map(|c| if closes { c.running_out() } else { c });
    if !corners.is_some_and(|c| corner_off(off, slope.abs(), c) <= limit) {
        return Ok(None);
    }
    // The taper compares its walls two by two and tells no work of that.
    let n = outline::size(region);
    balance.pay(n.saturating_mul(n), cx.stop)?;
    let span = Span::new(Length::from_mm(from), Length::from_mm(to));
    let taper = scx_taper::Taper::new(atan2(slope.abs(), 1.0), scx_planar::Corner::Extend);
    let tool = balance.step(cx, |cx| scx_taper::extrude(region, &fr, span, taper, cx));
    // Its walls are planes and cones with no proof owed, and it has no report to pass on.
    let tool = match tool {
        Ok(made) => made.body,
        Err(e) => return declined(OffsetError::of_spent(e.kind())),
    };
    let subtract = scx_boolean::BooleanOp::Subtract;
    match balance.told(cx, |cx| boolean(outer.body, &tool, subtract, cx)) {
        Ok((made, changes)) => Ok(Some((made, changes, sealed))),
        Err(e) => declined(OffsetError::of_spent(e.kind())),
    }
}

/// What the cavity's sections are made from, chosen from the outline alone.
enum Way {
    /// The sides a convex outline is the intersection of, in the box they are clipped to.
    Sides(Vec<(Side, bool)>, [f64; 4]),
    /// Any other, and one with a corner that runs out.
    Outline(Region),
}

impl Way {
    /// The cavity's section where the sides have moved out by `out`; `None` where it is not told.
    fn section(
        &self,
        out: f64,
        res: Resolution,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Vec<Region>>, OffsetError> {
        match self {
            Self::Sides(sides, bounds) => {
                match intersect(sides, *bounds, Some(out), false, res, budget, cx) {
                    Ok(section) => Ok(Some(section)),
                    Err(e) => declined(planar_err(e)),
                }
            }
            Self::Outline(p) => outline::inset(p, -out, res, budget, cx.stop),
        }
    }
}

impl Leaned {
    /// How far the sides of `p`, the body's section at the height it is read at, stand from the walls'
    /// at most, each from the one it is nearest to, across the whole outline; `None` for a curve no wall
    /// has.
    fn apart_from(&self, p: &Region) -> Option<f64> {
        let reach = 2.0 * hypot(self.half[0], self.half[1]);
        let holes = p.holes().iter().flat_map(Loop::segments);
        let mut most = 0.0_f64;
        for s in p.outer().segments().iter().chain(holes) {
            let from = |side: &Side| match (*s, *side) {
                (Segment::Line { start, end }, Side::Line { p, n }) => {
                    let (dx, dy) = (end.x - start.x, end.y - start.y);
                    let l = hypot(dx, dy);
                    let (along, across) = (dx * n[0] + dy * n[1], dy * n[0] - dx * n[1]);
                    let off = (start.x - p[0]) * n[0] + (start.y - p[1]) * n[1];
                    (across > 0.0).then(|| off.abs() + reach * along.abs() / l)
                }
                (
                    Segment::Arc {
                        centre,
                        start,
                        end,
                        sense,
                    },
                    Side::Circle { c, r, inside },
                ) if inside == matches!(sense, Sense::Forward) => {
                    let apart = hypot(centre.x - c[0], centre.y - c[1]);
                    let off = |p: Point2| ((p - centre).length() - r).abs();
                    Some(apart + off(start).max(off(end)))
                }
                (
                    Segment::Circle {
                        centre,
                        radius,
                        sense,
                        ..
                    },
                    Side::Circle { c, r, inside },
                ) if inside == matches!(sense, Sense::Forward) => {
                    Some(hypot(centre.x - c[0], centre.y - c[1]) + (radius - r).abs())
                }
                _ => None,
            };
            let near = self.walls.iter().filter_map(|(side, _)| from(side));
            most = most.max(near.min_by(f64::total_cmp)?);
        }
        Some(most)
    }

    /// How far what is cut away by the wall `t` stands from each face's own offset at most (module
    /// docs), with what rounding may add: `ends` its two heights, each with how far its sides have moved
    /// out there from half way between the caps. `None` where a face was made as another kind, or an
    /// open cap is not passed by `tol` for sure.
    fn off(&self, t: f64, ends: [(f64, f64); 2], tol: f64) -> Option<f64> {
        let fr = &self.reading.frame;
        let (x, y, z) = (fr.x().as_vec(), fr.y().as_vec(), fr.z().as_vec());
        // Nothing of the cavity is further from the outline's middle than this at either end.
        let grown = ends.iter().map(|e| e.1.abs()).fold(0.0, f64::max);
        let reach = hypot(self.half[0], self.half[1]) + 2.0 * grown;
        let mut most = 0.0_f64;
        for &(h, out) in &ends {
            for &(side, is) in &self.walls {
                match (side, is) {
                    (Side::Line { p, n }, Is::Plane { q, out: normal }) => {
                        let (m, along) = (self.middle, [-n[1], n[0]]);
                        let s = (m[0] - p[0]) * along[0] + (m[1] - p[1]) * along[1];
                        for s in [s - reach, s + reach] {
                            let at = |i: usize| -> Option<f64> {
                                Some(p.get(i)? + n.get(i)? * out + along.get(i)? * s)
                            };
                            let (past, rounded) = past(fr, (q, normal), [at(0)?, at(1)?], h);
                            most = most.max((past - t).abs() + rounded);
                        }
                    }
                    (
                        Side::Circle { c, r, inside },
                        Is::Cone {
                            at,
                            up,
                            r: own,
                            grows,
                        },
                    ) => {
                        // Its own axis at this height, and how far along that is.
                        let from = at - fr.origin();
                        let along = (h - from.dot(z)) / up.dot(z);
                        let axis = from + up * along;
                        let apart = hypot(axis.dot(x) - c[0], axis.dot(y) - c[1]);
                        // The material is outside a hole's cone and an inside corner's.
                        let s = if inside { 1.0 } else { -1.0 };
                        let made = r + s * out;
                        let own = own + grows * along + s * t * hypot(1.0, grows);
                        // An axis leaning by `lean` tilts the section by no more than that over its
                        // width.
                        let lean = up.cross(z).length();
                        let tilt = (made.abs() + apart) * lean * (grows.abs() + lean);
                        let local = from.length() + along.abs() * (1.0 + grows.abs());
                        let rounded = rounding(fr, local + made.abs() + own.abs() + t.abs());
                        most = most.max(apart + (made - own).abs() + tilt + rounded);
                    }
                    _ => return None,
                }
            }
        }
        for cap in &self.caps {
            let [(low, _), (high, _)] = ends;
            let h = if cap.out.dot(z) > 0.0 { high } else { low };
            for k in [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]] {
                let ([a, b], [u, v]) = (self.middle, self.half);
                let at = [a + k[0] * (u + grown), b + k[1] * (v + grown)];
                let (past, rounded) = past(fr, (cap.q, cap.out), at, h);
                if !cap.open {
                    most = most.max((past - t).abs() + rounded);
                } else if past - rounded < tol {
                    return None;
                }
            }
        }
        Some(most)
    }

    /// The measures of the corners the flat walls make, `least` the cavity's narrowest section by its
    /// corners and `out` how far its sides have moved out there ([`Corners`]). `None` where the
    /// middle of those corners is not inside every flat wall.
    fn corners(&self, least: &[[f64; 2]], out: f64) -> Option<Corners> {
        let n = f64::from(u32::try_from(least.len()).ok()?);
        let sum = least
            .iter()
            .fold([0.0; 2], |s, p| [s[0] + p[0], s[1] + p[1]]);
        let c = [sum[0] / n, sum[1] / n];
        let flat = || {
            (self.reading.sides.iter()).filter_map(|&(s, _)| match s {
                Side::Line { p, n } => Some((p, n)),
                _ => None,
            })
        };
        let room = flat()
            .map(|(p, n)| out - (c[0] - p[0]) * n[0] - (c[1] - p[1]) * n[1])
            .fold(f64::INFINITY, f64::min);
        let next = flat().skip(1).chain(flat().take(1));
        let turn = flat()
            .zip(next)
            .map(|((_, a), (_, b))| {
                let turn = atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1]);
                // Half of it, by its sine; a turn of a half or more is none of a closed outline's.
                if turn > 0.0 {
                    sin_cos(0.5 * turn).0
                } else {
                    0.0
                }
            })
            .fold(f64::INFINITY, f64::min);
        let wide = 2.0 * hypot(self.half[0], self.half[1]);
        (room > 0.0 && turn > 0.0 && turn.is_finite()).then_some(Corners {
            turn,
            slim: room / wide,
        })
    }
}

/// The corners flat walls can make in a cavity's sections ([`Leaned::corners`]).
#[derive(Clone, Copy, Debug)]
struct Corners {
    /// The sine of half the least turn from one flat wall to the next.
    turn: f64,
    /// The radius of a disc that every section keeps clear of its flat walls, over the length no
    /// section is longer than: the sine of half the angle inside any corner is no less, the disc being
    /// between its two walls and no further than that from their meeting.
    slim: f64,
}

impl Corners {
    /// The least of both.
    fn least(self, o: Self) -> Self {
        Self {
            turn: self.turn.min(o.turn),
            slim: self.slim.min(o.slim),
        }
    }

    /// The same with the places between where a wall runs out, `self` measured at the cavity's ends, or at
    /// its widest section where it closes. Three walls meet there. Their turns add up to a whole one, so
    /// some two of them turn by a third of it at most and place it in its section: half the angle inside
    /// has a sine of a half or more.
    fn running_out(self) -> Self {
        Self {
            slim: self.slim.min(0.5),
            ..self
        }
    }
}

/// How far a place where flat walls meet may be from the one of their own offsets, each wall and cap
/// off by `off` at most, the walls leaning by the slope `g`.
///
/// In a section each side is off by `e = off sqrt(1 + g^2)`. Two of them that turn by `a` meet
/// within `e / min(sin a/2, cos a/2)` of the right place, and an end cap moves that along their edge,
/// which leans by `g` over the same sine. Where a side between two others runs out, turned by `a` and
/// `b` from them, its length goes with the height at the rate
/// `4 g sin(a/2) sin(b/2) sin((a+b)/2)` over the product of sines that its error `e (sin a + sin b +
/// sin(a+b))` is over too, so the height is off by `1.5 e / (g s^2)` at most, `s` the least of the
/// half turns' sines; a corner's cone runs out within less. Twice the sum, for the directions being
/// off as well.
fn corner_off(off: f64, g: f64, Corners { turn, slim }: Corners) -> f64 {
    let e = off * hypot(1.0, g);
    let meet = 1.0 / turn.min(slim);
    let height = 1.0 + 1.5 / (g * turn * turn);
    2.0 * e * (meet + height * hypot(1.0, g * meet))
}

/// How far the point `[a, b]` at the height `h` of `fr` is past the plane through `q` square to the
/// unit `out`, and what rounding may be in that and in a surface stored for it. The frame's place is
/// told from the plane exactly, so neither being far off costs a digit but the storing's.
fn past(fr: &Frame, (q, out): (Point3, Vec3), [a, b]: [f64; 2], h: f64) -> (f64, f64) {
    let far = Exact::height(q, out, fr.origin());
    let part = |along: Vec3, by: f64| along.dot(out) * by;
    let local = part(fr.x().as_vec(), a) + part(fr.y().as_vec(), b) + part(fr.z().as_vec(), h);
    let rounded = rounding(fr, a.abs() + b.abs() + h.abs() + far.mag());
    (far.mid() + local, rounded + (far.hi - far.lo))
}

/// What a dozen operations on lengths of `local` in `fr`, and storing a point there, may be off by.
fn rounding(fr: &Frame, local: f64) -> f64 {
    16.0 * f64::EPSILON * (fr.origin().to_vec().length() + local)
}

/// Pays for the first read of every face's trim and every edge's curve, and makes that of the trims:
/// the section reads them all, and tells neither the stop nor the budget while it does. The sum is the
/// same on a body read before.
fn read_whole(body: &Brep, balance: &mut Balance, stop: &Stop) -> Result<(), OffsetError> {
    let count = |n: u64| usize::try_from(n).unwrap_or(usize::MAX);
    balance.slots(body.face_slots(), stop)?;
    for f in body.faces() {
        for l in f.loops() {
            balance.pay(1, stop)?;
            for u in l.uses() {
                balance.pay(count(1 + u.geom().stored_points()), stop)?;
            }
        }
        f.uv_box_by(|n| balance.pay(count(n), stop))?;
    }
    balance.slots(body.edge_slots(), stop)?;
    for e in body.edges() {
        if let EdgeShape::Curve { curve, .. } = e.shape()
            && let Curve::Nurbs(n) = curve
        {
            balance.pay(n.points().len(), stop)?;
        }
    }
    balance.slots(body.vertex_slots(), stop)
}

/// A point of the plane or cone face `f`'s surface with its unit normal away from the material, and a
/// place of the face on the plane (on a cone that point again); read from the surface and one vertex,
/// not from the trim.
fn facing(f: Face<'_>, tol: f64) -> Option<(Point3, Vec3, Point3)> {
    let s = f.surface();
    // A cone told from its tip has no normal there.
    let v = match s {
        Surface::Cone(c) if c.radius().mm() <= tol => 1.0,
        _ => 0.0,
    };
    let uv = Point2::new(0.0, v);
    let n = s.normal(uv, [Approach::Above; 2])?.as_vec();
    let front = f.shell(FaceSide::Front).region().is_solid();
    let (q, out) = (s.point(uv), if front { -n } else { n });
    if !matches!(s, Surface::Plane(_)) {
        return Some((q, out, q));
    }
    let near = f.uses().next()?.start().point();
    Some((q, out, near - out * Exact::height(q, out, near).mid()))
}

/// The reading of a drafted prism, or `None`: two caps across one direction, and between them
/// planes and cones about it that lean the same way, every vertex on a cap, at the tip of a cone or
/// between two edges only, and no side open. The slope is the middle one of the faces', so it does not
/// hang on the order they come in; how far each may be from it is [`Leaned::off`]'s to say.
///
/// # Errors
///
/// The stop's and the budget's: a unit for each slot of a face, an edge or a vertex, each loop and edge use.
fn leaned(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    balance: &mut Balance,
    stop: &Stop,
) -> Result<Option<Leaned>, OffsetError> {
    let tol = body.resolution().zone().mm();
    let mut axis = None;
    balance.slots(body.face_slots(), stop)?;
    for f in body.faces() {
        if let Surface::Cone(c) = f.surface() {
            axis = Some((c.frame().origin(), c.frame().z().as_vec()));
            break;
        }
    }
    let Some((o, d)) = axis else {
        return Ok(None);
    };
    let any = if d.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let Some(frame) = Frame::new(o, d, any) else {
        return Ok(None);
    };
    let z = frame.z().as_vec();
    let height = |p: Point3| (p - o).dot(z);
    let mut heights: [Option<(f64, bool)>; 2] = [None, None];
    let (mut caps, mut sides) = (Vec::new(), Vec::new());
    balance.slots(body.face_slots(), stop)?;
    for f in body.faces() {
        let open = opened.contains(&f.id());
        match f.surface() {
            Surface::Plane(p) if parallel(p.frame().z().as_vec(), z) => {
                let Some((q, out, near)) = facing(f, tol) else {
                    return Ok(None);
                };
                caps.push(Cap {
                    face: f.id(),
                    q,
                    out,
                    open,
                });
                let Some(slot) = heights.get_mut(usize::from(out.dot(z) > 0.0)) else {
                    return Ok(None);
                };
                match *slot {
                    None => *slot = Some((height(near), open)),
                    Some((g, was)) if (g - height(near)).abs() <= tol && was == open => {}
                    Some(_) => return Ok(None),
                }
            }
            Surface::Plane(_) | Surface::Cone(_) if !open => sides.push(f),
            _ => return Ok(None),
        }
    }
    let [Some(lo), Some(hi)] = heights else {
        return Ok(None);
    };
    if hi.0 <= lo.0 + tol {
        return Ok(None);
    }
    let mut span = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    let mut hold = |p: [f64; 2], r: f64| {
        for ([least, most], x) in span.iter_mut().zip(p) {
            (*least, *most) = (least.min(x - r), most.max(x + r));
        }
    };
    let mut tips: Vec<Point3> = Vec::new();
    balance.slots(body.vertex_slots(), stop)?;
    balance.slots(body.edge_slots(), stop)?;
    for v in body.vertices() {
        hold(flat(&frame, v.point()), 2.0 * tol);
        let h = height(v.point());
        // Between two edges it only cuts a line in two, as the drafted extrusion leaves them at the height
        // where another corner runs out.
        let between = (h - lo.0).abs() > tol && (h - hi.0).abs() > tol;
        if between && v.edges().take(3).count() != 2 {
            tips.push(v.point());
        }
    }
    balance.pay(sides.len().saturating_mul(tips.len() + 1), stop)?;
    let Some(at) = height_to_read(&sides, &tips, &frame, [lo.0, hi.0], tol) else {
        return Ok(None);
    };
    let mut walls = Vec::new();
    for f in sides {
        for l in f.loops() {
            balance.pay(1, stop)?;
            balance.slots(l.uses().len(), stop)?;
        }
        let Some(wall) = wall_of(f, &frame, ([lo.0, hi.0], at), tol) else {
            return Ok(None);
        };
        // Its arcs on the caps run beyond their ends.
        if let Side::Circle { c, r, .. } = wall.side {
            let far = (at - lo.0).max(hi.0 - at);
            hold(c, r + wall.slope.abs() * far + 2.0 * tol);
        }
        walls.push(wall);
    }
    // The sides of a convex one come in the order they face.
    walls.sort_by(|a, b| a.faces.total_cmp(&b.faces));
    let slopes = walls.iter().map(|w| w.slope);
    let least = slopes.clone().fold(f64::INFINITY, f64::min);
    let most = slopes.fold(f64::NEG_INFINITY, f64::max);
    if !(least > 0.0 || most < 0.0) {
        return Ok(None);
    }
    let slope = 0.5 * (least + most);
    let [[x0, x1], [y0, y1]] = span;
    let half = [0.5 * (x1 - x0), 0.5 * (y1 - y0)];
    let middle = [0.5 * (x0 + x1), 0.5 * (y0 + y1)];
    let size = 2.0 * half[0].max(half[1]);
    let reach = (walls.iter())
        .map(|w| match w.side {
            Side::Circle { c, r, .. } => hypot(c[0] - middle[0], c[1] - middle[1]) + r,
            _ => 0.0,
        })
        .fold(0.0, f64::max);
    let m = size + reach + (hi.0 - lo.0 + t.abs()) * (1.0 + slope.abs()) + 1.0;
    let bounds = [x0 - m, y0 - m, x1 + m, y1 + m];
    let across = hypot(bounds[2] - bounds[0], bounds[3] - bounds[1]);
    let limit = body.resolution().approx().mm();
    let railed = |w: &Wall| matches!(w.side, Side::Line { .. }) || w.round.is_some();
    let order = (tips.is_empty() && walls.iter().all(railed))
        .then(|| in_order(&walls, across, limit, tol))
        .flatten();
    let ordered = order.is_some();
    let InOrder {
        sides,
        rounds,
        made,
    } = order.unwrap_or_else(|| InOrder {
        sides: Vec::new(),
        rounds: Vec::new(),
        made: walls.iter().map(|w| w.side).collect(),
    });
    Ok(Some(Leaned {
        walls: made.into_iter().zip(walls.iter().map(|w| w.is)).collect(),
        caps,
        ordered,
        inside_tip: !tips.is_empty() && walls.iter().any(|w| w.ends_inside([lo.0, hi.0], &frame)),
        at,
        slope,
        middle,
        half,
        reading: Reading {
            frame,
            revolved: false,
            turn: None,
            sides,
            rounds,
            faces: Vec::new(),
            arcs: Vec::new(),
            caps: Some([lo, hi]),
            bounds,
        },
    }))
}

/// The walls' sides in the order they face ([`in_order`]).
struct InOrder {
    /// Each with whether it is open.
    sides: Vec<(Side, bool)>,
    /// The corners among them, by their rails.
    rounds: Vec<(usize, Side)>,
    /// The side each wall is made as.
    made: Vec<Side>,
}

/// The sides of `walls`, in the order they face, planes of one side as one; `None` unless each
/// corner lies between two planes that its rails' lines run along.
///
/// Over the whole length `across`, not at the rail alone: only then is a rail's line that plane's,
/// and need not clip a section beside it ([`intersect`]). A line a little askew would cut a corner
/// off the wall further along.
fn in_order(walls: &[Wall], across: f64, limit: f64, tol: f64) -> Option<InOrder> {
    let mut sides: Vec<(Side, bool)> = Vec::new();
    let mut rounds: Vec<(usize, Side)> = Vec::new();
    let mut made: Vec<Side> = Vec::new();
    for w in walls {
        if let Some(&(before, _)) = sides.last()
            && before.same(&w.side, tol)
        {
            if w.round.is_some() {
                return None; // one corner in two faces
            }
            made.push(before);
            continue;
        }
        rounds.extend(w.round.map(|round| (sides.len(), round)));
        sides.push((w.side, false));
        made.push(w.side);
    }
    // The order is round the axis: the last may go on as the first.
    if let &[(first, _), .., (last, _)] = sides.as_slice()
        && first.same(&last, tol)
    {
        if matches!(first, Side::Circle { .. }) {
            return None;
        }
        sides.pop();
        for side in made.iter_mut().rev().take_while(|s| s.same(&last, 0.0)) {
            *side = first;
        }
    }
    let n = sides.len();
    if n < 3 {
        return None;
    }
    let along = |i: usize, c: [f64; 2], r: f64, e: [f64; 2]| {
        let Some(&(Side::Line { p, n: m }, _)) = sides.get(i % n) else {
            return false;
        };
        let off = (c[0] + r * e[0] - p[0]) * m[0] + (c[1] + r * e[1] - p[1]) * m[1];
        let askew = across * (m[1] * e[0] - m[0] * e[1]).abs();
        m[0] * e[0] + m[1] * e[1] > 0.0 && off.abs() + askew <= limit
    };
    let tangent = rounds.iter().all(|&(i, round)| {
        matches!(round, Side::Round { c, r, u: [a, b] }
            if along(i + n - 1, c, r, a) && along(i + 1, c, r, b))
    });
    tangent.then_some(InOrder {
        sides,
        rounds,
        made,
    })
}

/// `p` in the plane of `frame`.
fn flat(frame: &Frame, p: Point3) -> [f64; 2] {
    let p = p - frame.origin();
    [p.dot(frame.x().as_vec()), p.dot(frame.y().as_vec())]
}

impl Wall {
    /// Whether it is an inside corner's and its cone ends in its tip between the heights `caps`.
    fn ends_inside(&self, [lo, hi]: [f64; 2], frame: &Frame) -> bool {
        let (Side::Circle { inside: false, .. }, Is::Cone { at, up, r, grows }) =
            (self.side, self.is)
        else {
            return false;
        };
        let h = (at - up * (r / grows) - frame.origin()).dot(frame.z().as_vec());
        grows != 0.0 && h > lo && h < hi
    }
}

/// The height between the caps `[lo, hi]` that `sides`, planes and cones about `frame`'s axis, are read
/// at, half way between the nearest places where one ends: an outside corner that runs out does so
/// towards the narrow end, an inside one towards the wide end, each in the tip of its cone. `None`
/// where one of `tips`, the vertices between the caps where more than two edges meet, is no such tip, or an inside corner runs out nearer to
/// the narrow end than an outside one.
fn height_to_read(
    sides: &[Face<'_>],
    tips: &[Point3],
    frame: &Frame,
    [lo, hi]: [f64; 2],
    tol: f64,
) -> Option<f64> {
    let z = frame.z().as_vec();
    let height = |p: Point3| (p - frame.origin()).dot(z);
    let (mut lowest, mut highest) = (lo, hi);
    for &p in tips {
        // whether what is at the tip stands over it, its cone opening upward
        let opens_up = sides.iter().find_map(|f| {
            let Surface::Cone(c) = f.surface() else {
                return None;
            };
            let (up, grows) = (
                c.frame().z().as_vec() * c.sense().sign(),
                tan(c.half_angle()),
            );
            let tip = c.frame().origin() - up * (c.radius().mm() / grows);
            ((tip - p).length() <= tol).then(|| up.dot(z) * grows > 0.0)
        })?;
        if opens_up {
            lowest = lowest.max(height(p));
        } else {
            highest = highest.min(height(p));
        }
    }
    (highest - lowest > 2.0 * tol).then_some(0.5 * (lowest + highest))
}

/// The wall of the plane or cone face `f` between the caps' heights, its side at the height `middle`, or
/// `None` where it is neither.
fn wall_of(f: Face<'_>, frame: &Frame, (caps, middle): ([f64; 2], f64), tol: f64) -> Option<Wall> {
    let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
    let height = |p: Point3| (p - frame.origin()).dot(z);
    let (q, out, near) = facing(f, tol)?;
    let away = [out.dot(x), out.dot(y)];
    let Surface::Cone(c) = f.surface() else {
        let len = hypot(away[0], away[1]);
        let n = [away[0] / len, away[1] / len];
        let slope = -out.dot(z) / len;
        let (p, g) = (flat(frame, near), slope * (middle - height(near)));
        return Some(Wall {
            faces: atan2(n[1], n[0]),
            side: Side::Line {
                p: [p[0] + n[0] * g, p[1] + n[1] * g],
                n,
            },
            round: None,
            slope,
            is: Is::Plane { q, out },
        });
    };
    let up = c.frame().z().as_vec() * c.sense().sign();
    if !parallel(up, z) {
        return None;
    }
    let (at, turned) = (c.frame().origin(), up.dot(z).signum());
    let (up, grows) = (up * turned, tan(c.half_angle()) * turned);
    let c0 = flat(frame, at);
    let radius = |h: f64| c.radius().mm() + grows * (h - height(at));
    let p = flat(frame, q);
    let faces_out = (p[0] - c0[0]) * away[0] + (p[1] - c0[1]) * away[1];
    if faces_out == 0.0 {
        return None;
    }
    let inside = faces_out > 0.0;
    // its two rulings, by their ends on each cap: the same directions on both
    let r = radius(middle);
    if r <= tol {
        return None;
    }
    let near = |a: [f64; 2], b: [f64; 2]| hypot(a[0] - b[0], a[1] - b[1]) * r <= tol;
    let u = match caps.map(|cap| ruled(f, cap, (c0, radius(cap)), frame, tol)) {
        [Some(u), Some(v)] if inside && near(u[0], v[0]) && near(u[1], v[1]) => Some(u),
        _ => None,
    };
    Some(Wall {
        faces: u.map_or(0.0, |u| atan2(u[0][1] + u[1][1], u[0][0] + u[1][0])),
        side: Side::Circle { c: c0, r, inside },
        round: u.map(|u| Side::Round { c: c0, r, u }),
        slope: if inside { grows } else { -grows },
        is: Is::Cone {
            at,
            up,
            r: c.radius().mm(),
            grows,
        },
    })
}

/// The unit directions from `c` to the two vertices of the cone face `f` at the height `cap`, each
/// `r` from it, counter-clockwise the short way round; `None` where there are not two, or they are
/// not less than a half turn apart ([`round_side`]'s limits).
fn ruled(
    f: Face<'_>,
    cap: f64,
    (c, r): ([f64; 2], f64),
    frame: &Frame,
    tol: f64,
) -> Option<[[f64; 2]; 2]> {
    let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
    let mut ends: Vec<VertexId> = Vec::new();
    let mut to = Vec::new();
    for u in f.loops().flat_map(scx_brep::Loop::uses) {
        let v = u.start();
        let p = v.point() - frame.origin();
        if ends.contains(&v.id()) || (p.dot(z) - cap).abs() > tol {
            continue;
        }
        if ends.len() == 2 {
            return None;
        }
        ends.push(v.id());
        let (dx, dy) = (p.dot(x) - c[0], p.dot(y) - c[1]);
        let l = hypot(dx, dy);
        if (l - r).abs() > tol || l == 0.0 {
            return None;
        }
        to.push([dx / l, dy / l]);
    }
    let &[a, b] = to.as_slice() else {
        return None;
    };
    let turn = atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1]);
    if turn.abs() <= PARALLEL || turn.abs() >= core::f64::consts::PI - 1.0e-6 {
        return None;
    }
    Some(if turn > 0.0 { [a, b] } else { [b, a] })
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
mod tests {
    use core::f64::consts::PI;
    use std::collections::BTreeMap;
    use std::sync::{Arc, Mutex};

    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Document, UseGeom};
    use scx_curve::Curve2;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_planar::Corner;
    use scx_taper::{Taper, extrude};

    use super::*;

    /// The stops (by address) set at a payment or before a step here, and how many go first.
    static STOPS: Mutex<BTreeMap<usize, usize>> = Mutex::new(BTreeMap::new());

    fn key(stop: &Stop) -> usize {
        core::ptr::from_ref(stop).addr()
    }

    pub(super) fn sets_the_stop(stop: &Stop) {
        let mut at = STOPS.lock().unwrap();
        match at.get_mut(&key(stop)) {
            Some(0) => {
                stop.set();
                at.remove(&key(stop));
            }
            Some(left) => *left -= 1,
            None => {}
        }
    }

    /// A 20 by 14 box with corners of 3, 12 high and drawn in by 10 degrees upward, and its top. With
    /// `poles` one straight side of the top is trimmed by a spline of so many on the same line, and
    /// nothing of the body is read yet.
    fn prism(poles: Option<u32>) -> (Brep, BTreeSet<FaceId>) {
        let p = Point2::new;
        let (x, y, r) = (10.0, 7.0, 3.0);
        // each side's line and the round after it
        let at = [
            (p(-x + r, -y), p(x - r, -y), p(x - r, -y + r)),
            (p(x, -y + r), p(x, y - r), p(x - r, y - r)),
            (p(x - r, y), p(-x + r, y), p(-x + r, y - r)),
            (p(-x, y - r), p(-x, -y + r), p(-x + r, -y + r)),
        ];
        let mut outline = Vec::new();
        for (i, &(a, b, c)) in at.iter().enumerate() {
            outline.push(Segment::line(a, b));
            outline.push(Segment::arc(c, b, at[(i + 1) % 4].0, Sense::Forward));
        }
        let doc = Document::default();
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let made = {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let span = Span::new(Length::ZERO, Length::from_mm(12.0));
            let taper = Taper::new(PI / 18.0, Corner::Extend);
            extrude(&region, &frame, span, taper, &mut cx).unwrap()
        };
        let opened: BTreeSet<FaceId> = made.faces.ends.iter().copied().collect();
        let Some(n) = poles else {
            return (made.body, opened);
        };
        let mut d = made.body.edit();
        let top = *opened.first().unwrap();
        let mut sides = d.face_mut(top).unwrap().loops[0].uses.iter_mut();
        let side = sides.find_map(|u| match &mut u.geom {
            UseGeom::Pcurve { curve, interval } if matches!(curve, Curve2::Line(_)) => {
                Some((curve, *interval))
            }
            _ => None,
        });
        let (curve, over) = side.unwrap();
        let (from, to) = (over.min(), over.max());
        let part = |k: u32| from + (to - from) * f64::from(k) / f64::from(n - 1);
        let stops: Vec<f64> = (0..n)
            .map(|k| if k + 1 == n { to } else { part(k) })
            .collect();
        let points = stops
            .iter()
            .map(|&t| curve.point(t))
            .map(|p| [p.x, p.y])
            .collect();
        let knots = KnotVector::new(1, [&[from], &stops[..], &[to]].concat()).unwrap();
        *curve = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let done = d.finish_unoriented(&doc);
        (done.map_err(|u| u.cause).unwrap().0, opened)
    }

    /// The route on [`prism`], its top open, by the wall `t`, a stop set after `stop_after` payments
    /// and steps. Gives the answer's reported work, and what the scratch holds that no report tells.
    fn route(
        t: f64,
        limit: u64,
        stop_after: Option<usize>,
    ) -> (Result<Option<u64>, OffsetError>, u64) {
        let doc = Document::default();
        let (body, opened) = prism(None);
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if let Some(k) = stop_after {
            STOPS.lock().unwrap().insert(key(&stop), k);
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let own = Outer::own(&body, &opened);
        let got = corner_used_up(&body, &opened, own, t, &mut cx);
        STOPS.lock().unwrap().remove(&key(&stop));
        let got = got.map(|done| done.map(|Done { report, .. }| report.work));
        (got, scratch.unreported())
    }

    /// A stop at any payment, and at the start of the section, the extrusion and the cut, ends the
    /// route as a stop. A wall of 5 closes the cavity below the opening, and one of 7.2 leaves
    /// none, which only a planar step past the section tells: that late decline leaves the work of the section and all before it noted, a
    /// smaller grant than that ends as spent, and a stop is a stop there too.
    #[test]
    fn a_stop_ends_the_route_at_every_step_and_a_late_decline_tells_its_work() {
        for (t, built) in [(-1.0, true), (-2.9, true), (-5.0, true), (-7.2, false)] {
            let (got, noted) = route(t, u64::MAX, None);
            let work = got.unwrap();
            assert_eq!(work.is_some(), built, "wall {t}: {work:?}");
            let mut after = 0;
            loop {
                let (got, _) = route(t, u64::MAX, Some(after));
                if got.is_ok() {
                    break;
                }
                assert!(matches!(got, Err(OffsetError::Stopped)), "{after}: {got:?}");
                after += 1;
            }
            // Ten faces twice or once, sixteen vertices and the walls, then the certificate and
            // the section; the built ones pay for the extrusion's walls and make it and the cut.
            assert!(after > if built { 38 } else { 35 }, "wall {t}: {after}");
            let all = work.unwrap_or(noted);
            // No fewer than the reading's units: 26 faces and vertices, 40 edge uses.
            assert!(all > 66, "wall {t}: {all}");
            for part in 0..10 {
                let limit = all * part / 10;
                let (got, _) = route(t, limit, None);
                assert!(
                    matches!(got, Err(OffsetError::Exhausted)),
                    "wall {t}, {limit} of {all}: {got:?}"
                );
            }
        }
    }

    /// What `f` gives on a balance of `limit`, a stop set after `stop_after` payments, and the units.
    fn on<T>(
        limit: u64,
        stop_after: Option<usize>,
        f: impl FnOnce(&mut Balance, &Stop) -> Result<T, OffsetError>,
    ) -> (Result<T, OffsetError>, u64) {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut balance = Balance {
            budget: Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace).budget(),
            noted: 0,
            report: Report::empty(0),
        };
        if let Some(k) = stop_after {
            STOPS.lock().unwrap().insert(key(&stop), k);
        }
        let got = f(&mut balance, &stop);
        STOPS.lock().unwrap().remove(&key(&stop));
        (got, balance.budget.used())
    }

    /// A top trimmed by a long spline, never read. The reading tells the shape without the trim, for
    /// the same units whatever its length. Before the section the trims are read, each part paid
    /// first: a grant or a stop that ends inside the long one leaves it unread, and the whole costs
    /// the same on a body read before.
    #[test]
    fn a_long_trim_is_paid_for_before_it_is_read() {
        let mut units = Vec::new();
        for poles in [8, 8192] {
            let (body, opened) = prism(Some(poles));
            let top = *opened.first().unwrap();
            let seen = |b: &Brep| b.face(top).unwrap().uv_box_is_read();
            assert!(!seen(&body), "read before it is asked for");
            let (got, used) = on(u64::MAX, None, |b, stop| {
                leaned(&body, &opened, -1.0, b, stop)
            });
            assert!(got.unwrap().is_some() && !seen(&body), "{poles}");
            units.push(used);

            let whole = |b: &Brep| on(u64::MAX, None, |balance, stop| read_whole(b, balance, stop));
            let (got, all) = whole(&body);
            got.unwrap();
            assert!(seen(&body) && all > u64::from(poles), "{poles}: {all}");
            assert_eq!(whole(&body).1, all, "{poles}: read before");
            assert_eq!(
                on(all, None, |b, stop| read_whole(&body, b, stop)).0,
                Ok(())
            );
            // The first use of the top is past its own price; its parts are not.
            let mut inside = 0;
            for part in 0..24 {
                let (body, _) = prism(Some(poles));
                let (got, _) = on(all * part / 24, None, |b, stop| read_whole(&body, b, stop));
                assert_eq!(got, Err(OffsetError::Exhausted), "{poles}: {part}");
                inside += usize::from(!seen(&body));
            }
            assert!(inside > 0, "{poles}");
        }
        assert_eq!(units[0], units[1]);

        let mut inside = 0;
        for after in (0..).step_by(97) {
            let (body, opened) = prism(Some(8192));
            let (got, _) = on(u64::MAX, Some(after), |b, stop| read_whole(&body, b, stop));
            if got.is_ok() {
                break;
            }
            assert_eq!(got, Err(OffsetError::Stopped), "{after}");
            let top = body.face(*opened.first().unwrap()).unwrap();
            inside += usize::from(!top.uv_box_is_read());
        }
        assert!(inside > 1, "no stop fell inside the long trim: {inside}");
    }

    /// Two walls 4e-6 off meet 4.6e-5 off in a corner of 10 degrees, which half the resolution on each
    /// says nothing of; and a corner of a hair's draft runs out far from its height. Rounding's error
    /// passes in all of them.
    #[test]
    fn a_sharp_corner_moves_further_than_its_walls() {
        let half = sin_cos(5.0 * PI / 180.0).0;
        let sharp = Corners {
            turn: 0.5,
            slim: half,
        };
        let square = Corners {
            turn: core::f64::consts::FRAC_1_SQRT_2,
            slim: 0.3,
        };
        let blunt = Corners {
            turn: half,
            slim: 0.3,
        };
        assert!(corner_off(4.0e-6, 1.0, sharp) > 4.0e-6 / half);
        assert!(corner_off(4.0e-6, 1.0, blunt) > 4.0e-6 / half);
        assert!(corner_off(1.0e-6, 0.002, square) > 5.0e-6);
        for corners in [sharp, square, blunt] {
            assert!(corner_off(1.0e-13, 0.002, corners) < 5.0e-6, "{corners:?}");
        }
    }

    /// A frame 2^36 off, where a coordinate steps by 1.5e-5: the plane's distance is told to its last
    /// digit, and that nothing stored there can be held to the tolerance is told beside it.
    #[test]
    fn a_far_frame_is_measured_exactly_and_said_to_be_coarse() {
        for (far, coarse) in [(0.0, false), (68_719_476_738.0, true)] {
            let o = Point3::new(far, 0.0, 0.0);
            let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            for a in [-1.0, -1.0 + 6.0e-6] {
                let (off, rounded) = past(&frame, (o, Vec3::X), [a, 0.3], 12.0);
                assert!((off - a).abs() < 1.0e-14, "{far}: {off} for {a}");
                assert_eq!(rounded > 5.0e-6, coarse, "{far}: {rounded}");
            }
        }
    }
}
