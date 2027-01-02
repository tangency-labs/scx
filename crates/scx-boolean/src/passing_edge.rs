// Written for solidcorex. Apache-2.0.
//! A seam of one operand that passes a corner of the section a hair beside it (`PF12710`).
//!
//! **The case.** An edge `g` of one body meets a face `f` of the other at a point `P`: two of the
//! section's curves end there, one for each face beside `g`. A seam `e` of `f` (a ball's) passes
//! `P` nearer than the coincidence, so `e` goes through `P` too and is cut there. A little on it crosses
//! one of the two curves, at `Q`. How far on is its distance from `P` over the sine of its angle to the
//! curve, so `Q` can stand past the coincidence though `e` never leaves it: a ball of radius 10, its seam
//! `8e-6` beside the edge of a box, crosses the box's side `2.5e-5` from the corner. Then `f` has two
//! edges from `P` to `Q`, the section's and a piece of `e`, and between them a face thinner than the
//! resolution whose class no point of it tells.
//!
//! **The rule.** The two are one edge (entities within coincidence of each other all along coincide,
//! the 12-10 ruling, clause (a)): the piece of `e` lies on the other operand's face. It is given here as
//! the [`Lying`] piece it is, and stage 5 folds the section into it ([`crate::imprint`], `doubled`).
//! Stage 2 gives no such piece: it reads `e` against that face alone, which it crosses at an open angle.
//! `e` stays where it is, and both places stay.
//!
//! **A seam alone** ([`bounds_nothing`]): what goes is a sliver of one wall between a line that bounds
//! nothing and the section. Beside an edge between two walls the same sliver can be the end of a body
//! exactly as thin as the resolution (two rods' lens at a chamfer), which stays (D190).
//!
//! **The proof** ([`one_line`]) is of both curves. That the section lies along `e` lets it fold into
//! `e`; that `e`'s piece lies along the section, and so on the other wall, is what makes the piece fit to
//! be kept. Neither follows from the other: a spline can leave the section and come back between two
//! places the section's points find near them. Each is within `e`'s coincidence of the other all along,
//! but for the stretch at a merged point that the point itself holds. Nothing else is between the two
//! places on `e`.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Edge, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, CurveError, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::Contact;

use crate::contact::On;
use crate::error::BooleanError;
use crate::faceface::{FaceFace, Lying, Section, curve_failed};
use crate::geom::{Operands, Side, recorded};
use crate::imprint::near;
use crate::points::Point;
use crate::seam_strip::{Join, apply, covered_paid};

/// How often [`held_stretch`] halves a stretch, and then halves what is left between.
const HALVINGS: usize = 24;

/// What the merged point `p` is on, of `side`.
fn on_side(p: &Point, side: Side) -> &[On] {
    let [a, b] = &p.on;
    match side {
        Side::A => a,
        Side::B => b,
    }
}

/// Pays for a look at `n` items and asks for the stop.
pub(crate) fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check()?;
    budget.charge(n as u64)?;
    Ok(())
}

/// The entries of lists looked through, all of them together: a unit for each 64, so that a small body
/// pays no more than before and a long list is paid for in proportion.
#[derive(Default)]
pub(crate) struct Walk(usize);

impl Walk {
    pub(crate) fn on(
        &mut self,
        n: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        self.0 += n;
        if self.0 >= 64 {
            pay(self.0 / 64, budget, stop)?;
            self.0 %= 64;
        }
        Ok(())
    }
}

/// The parameter of `side`'s `edge` at the merged point `p`, where `p` is on it.
pub(crate) fn at(ops: Operands<'_>, side: Side, edge: EdgeId, p: &Point) -> Option<f64> {
    let e = ops.of(side).edge(edge)?;
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return None;
    };
    let [first, last] = e.ends();
    on_side(p, side).iter().find_map(|on| match *on {
        On::Edge { edge: x, t } if x == edge => Some(t),
        // a closed edge's vertex is at both of its ends
        On::Vertex(v) if first != last && v == first => Some(interval.min()),
        On::Vertex(v) if first != last && v == last => Some(interval.max()),
        _ => None,
    })
}

/// Whether both sides of `e` are the face `own`: a seam, or a line across the face.
pub(crate) fn bounds_nothing(e: Edge<'_>, own: FaceId) -> bool {
    // a third fin tells as much as all of them
    e.fins().take(3).filter(|f| f.face == own).count() == 2 && e.fins().take(3).count() == 2
}

/// The seams of `side`'s face `own` that `p` is inside of.
fn seams_at<'a>(
    ops: Operands<'a>,
    p: &'a Point,
    side: Side,
    own: FaceId,
) -> impl Iterator<Item = EdgeId> + 'a {
    on_side(p, side).iter().filter_map(move |on| match *on {
        On::Edge { edge, .. } => {
            let e = ops.of(side).edge(edge)?;
            bounds_nothing(e, own).then_some(edge)
        }
        _ => None,
    })
}

/// Pays for the hulls of `curve` over `t`.
fn pay_hull(
    curve: &Curve,
    t: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CurveError> {
    if matches!(curve, Curve::Nurbs(_)) {
        if stop.check().is_err() {
            return Err(CurveError::Stopped);
        }
        let spans = curve.spans_over(t.min(), t.max()) as u64;
        (budget.charge(spans.saturating_mul(enclosure_units(curve))))
            .map_err(CurveError::Exhausted)?;
    }
    Ok(())
}

/// Whether the curves `a` and `b` are one line between the two `places` they join: every point of each
/// is within `reach` of the other, but for the stretches at the places that stay in one ball of radius
/// `zone` with the merged point and the ends of both, so one place whatever lies between them (a box's edge that leans passes a seam
/// nearer than its corner stands from it: a seam `1.00009e-5` beside the corner, `8.4e-6` from the edge).
/// A bound on how far apart they are, both ways; `None` where that is not proved.
///
/// The width at the ends says nothing of the middle: a lens wider than `reach` past the places is no line.
///
/// # Errors
///
/// [`CurveError`] where the proof runs out of budget or is stopped.
pub(crate) fn one_line(
    a: (&Curve, Extent1d),
    b: (&Curve, Extent1d),
    places: [Point3; 2],
    [reach, zone]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, CurveError> {
    let Some(x) = lies_along(b, a, places, [reach, zone], budget, stop)? else {
        return Ok(None);
    };
    Ok(lies_along(a, b, places, [reach, zone], budget, stop)?.map(|y| x.max(y)))
}

/// A bound on how far any point of `other` lies from `keep` ([`one_line`], one way).
fn lies_along(
    (other, to): (&Curve, Extent1d),
    (keep, tk): (&Curve, Extent1d),
    places: [Point3; 2],
    [reach, zone]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, CurveError> {
    pay_hull(keep, tk, budget, stop)?;
    pay_hull(other, to, budget, stop)?;
    let whole = near(keep, tk, other, to, reach, &[], reach, budget, stop)?;
    if whole.is_some() {
        return Ok(whole);
    }
    // What the stretches at the places can excuse lies within a few of the zone too: two curves that
    // only share their ends are told apart here, before any stretch is looked for.
    let wide = reach.max(4.0 * zone);
    pay_hull(other, to, budget, stop)?;
    if near(keep, tk, other, to, wide, &[], wide, budget, stop)?.is_none() {
        return Ok(None);
    }
    let (mut lo, mut hi, mut most) = (to.min(), to.max(), reach);
    for first in [true, false] {
        let end = other.point(if first { to.min() } else { to.max() });
        let nearest = |of: [Point3; 2]| {
            let [p, q] = of;
            if p.distance(end) <= q.distance(end) {
                p
            } else {
                q
            }
        };
        let place = nearest(places);
        let kept = nearest([keep.point(tk.min()), keep.point(tk.max())]);
        // one ball takes in the ends of both and the merged point, which can itself stand farther than
        // the zone from an end it merged
        let middle = end + (kept - end) * 0.5;
        if middle.distance(end) > zone || middle.distance(place) > zone {
            continue;
        }
        if let Some((part, d)) = held_stretch(other, to, first, [middle, kept], zone, budget, stop)?
        {
            most = most.max(d);
            if first {
                lo = part.max();
            } else {
                hi = part.min();
            }
        }
    }
    let Some(rest) = Extent1d::new(lo, hi).filter(|r| (r.min(), r.max()) != (to.min(), to.max()))
    else {
        return Ok(None);
    };
    pay_hull(other, rest, budget, stop)?;
    Ok(near(keep, tk, other, rest, reach, &[], reach, budget, stop)?.map(|d| d.max(most)))
}

/// The stretch of `curve` from the start of `t` (its end, without `first`) proved to stay within `zone`
/// of `place`, at most half of `t`, and how far any point of it stands from `kept`.
fn held_stretch(
    curve: &Curve,
    t: Extent1d,
    first: bool,
    [place, kept]: [Point3; 2],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent1d, f64)>, CurveError> {
    let part = |len: f64| {
        if first {
            Extent1d::new(t.min(), t.min() + len)
        } else {
            Extent1d::new(t.max() - len, t.max())
        }
    };
    let (mut held, mut past) = (None, 0.5 * (t.max() - t.min()));
    let mut len = past;
    for _ in 0..HALVINGS {
        let Some(p) = part(len) else { break };
        if curve
            .near_segment(&p, [place; 2], zone, budget, stop)?
            .is_some()
        {
            held = Some((len, p));
        } else {
            past = len;
        }
        len = 0.5 * (held.as_ref().map_or(0.0, |h| h.0) + past);
        if held.as_ref().is_some_and(|h| past - h.0 <= 1e-3 * past) {
            break;
        }
    }
    let Some((_, p)) = held else {
        return Ok(None);
    };
    // both are within the zone of the place
    let d = curve.near_segment(&p, [kept; 2], 2.0 * zone, budget, stop)?;
    Ok(d.map(|d| (p, d)))
}

/// What ends at a pair of merged points, and how much at each point: made once, at the first question.
struct Ends {
    at: Vec<usize>,
    /// The sections, then the lying pieces, by their two points, the lesser first.
    between: BTreeMap<[usize; 2], [Vec<usize>; 2]>,
}

impl Ends {
    fn of(
        points: &[Point],
        ff: &FaceFace,
        walk: &mut Walk,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let items = [
            points.len(),
            ff.sections.len(),
            ff.lying.len(),
            ff.touches.len(),
            ff.dips.len(),
            ff.shared_corners.len(),
        ];
        walk.on(items.iter().sum(), budget, stop)?;
        let mut at = vec![0_usize; points.len()];
        let mut between: BTreeMap<[usize; 2], [Vec<usize>; 2]> = BTreeMap::new();
        let sections = ff.sections.iter().map(|s| s.ends);
        let lying = ff.lying.iter().map(|l| Some(l.ends));
        for (i, e) in sections.enumerate() {
            if let Some([p, q]) = e {
                between.entry([p.min(q), p.max(q)]).or_default()[0].push(i);
            }
        }
        for (i, e) in lying.enumerate() {
            if let Some([p, q]) = e {
                between.entry([p.min(q), p.max(q)]).or_default()[1].push(i);
            }
        }
        let pairs = between.iter().flat_map(|(&[p, q], [s, l])| {
            let n = s.len() + l.len();
            [(p, n), (q, if p == q { 0 } else { n })]
        });
        let alone = (ff.touches.iter().filter_map(|t| t.point))
            .chain(ff.dips.iter().map(|d| d.point))
            .chain(ff.shared_corners.iter().map(|&(_, i)| i));
        for (i, n) in pairs.chain(alone.map(|i| (i, 1))) {
            if let Some(slot) = at.get_mut(i) {
                *slot += n;
            }
        }
        Ok(Self { at, between })
    }

    fn count(&self, i: usize) -> usize {
        self.at.get(i).copied().unwrap_or(0)
    }
}

/// Joins two merged points at a seam that are one place read twice, no farther apart than the merge
/// lets one point spread, where one is on nothing the other is not on:
///
/// - the ends of a section without length on its own curve: a traced one, whose start and whose crossing
///   with the seam are one place to the trace, though the merge holds them apart (a ring's seam
///   `8e-6` beside a box's edge: `1.36e-5`). Left, the section's next piece starts at the crossing's
///   vertex with its curve at the corner's;
/// - the ends of an edge's piece on a face, from a point on the face's seam to one inside the face where
///   nothing else ends: every section has its end at the other, and no section ends inside a face, so the
///   edge crosses the face there. (A box's leaning edge crosses a cone `1.2e-5` beside its seam: it passes
///   the seam `1.14e-5` on, and the corner's curves end there.) Left, the piece bounds nothing on one side,
///   and the draft doesn't close.
///
/// Joining two points drops every section and lying piece between them, so each of those is proved to stay
/// within the coincidence of the middle of the two all along ([`stays`]): a place, whatever its ends. One
/// that leaves it and comes back keeps both points.
///
/// perf: a distance for each section and lying piece; the index of what ends where only once two points at
/// a seam are that near.
fn one_place(
    ops: Operands<'_>,
    points: &mut Vec<Point>,
    ff: &mut FaceFace,
    walk: &mut Walk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let zone = ops.coincidence(None, None);
    // a trace closes on a crossing to within its rounding, which no exact limit there would tell from it
    let no_length = zone / 1024.0;
    let mut ends: Option<Ends> = None;
    let mut taken: BTreeSet<usize> = BTreeSet::new();
    let mut joins: Vec<Join> = Vec::new();
    let pair = |[p, q]: [usize; 2]| {
        let (a, b) = (points.get(p)?, points.get(q)?);
        (p != q && a.at.distance(b.at) <= 2.0 * zone).then_some([a, b])
    };
    walk.on(ff.sections.len() + ff.lying.len(), budget, stop)?;
    let sections = ff.sections.iter().map(|s| (s.ends, Ok(s)));
    let lying = ff.lying.iter().map(|l| (Some(l.ends), Err(l)));
    for (e, item) in sections.chain(lying) {
        let Some(([p, q], [a, b])) = e.and_then(|e| Some((e, pair(e)?))) else {
            continue;
        };
        if taken.contains(&p) || taken.contains(&q) {
            continue;
        }
        walk.on(a.on.iter().chain(&b.on).map(Vec::len).sum(), budget, stop)?;
        // which of the two may go into the other
        let ways = match item {
            Ok(s) => {
                let seam = |x| {
                    (Side::BOTH.into_iter().zip(s.faces))
                        .any(|(side, f)| seams_at(ops, x, side, f).next().is_some())
                };
                let start = s.curve.point(s.t.min());
                if s.contact != Contact::Transversal
                    || ff.opened.contains(&s.faces)
                    || !(seam(a) || seam(b))
                    || (s
                        .curve
                        .near_segment(&s.t, [start; 2], no_length, budget, stop))
                    .map_err(|e| section_failed(ops, e, a, b))?
                    .is_none()
                {
                    continue;
                }
                [Some((q, p)), Some((p, q))]
            }
            Err(l) => {
                if l.along.is_some() {
                    continue;
                }
                let seam = |x| seams_at(ops, x, l.side.other(), l.face).next().is_some();
                let (at_a, at_b) = (seam(a), seam(b));
                if at_a == at_b {
                    continue;
                }
                let (from, into) = if at_a { (q, p) } else { (p, q) };
                if ends.is_none() {
                    ends = Some(Ends::of(points, ff, walk, budget, stop)?);
                }
                // this piece ends there, and nothing else
                if ends
                    .as_ref()
                    .is_none_or(|e| e.count(from) != 1 || e.count(into) < 2)
                {
                    continue;
                }
                [Some((from, into)), None]
            }
        };
        if ends.is_none() {
            ends = Some(Ends::of(points, ff, walk, budget, stop)?);
        }
        let Some([ss, ls]) = ends
            .as_ref()
            .and_then(|e| e.between.get(&[p.min(q), p.max(q)]))
        else {
            continue;
        };
        let middle = a.at + (b.at - a.at) * 0.5;
        if !stays(ops, ff, [ss, ls], (middle, zone), [a, b], budget, stop)? {
            continue;
        }
        for (from, into) in ways.into_iter().flatten() {
            let (Some(f), Some(t)) = (points.get(from), points.get(into)) else {
                continue;
            };
            if covered_paid(ops, f, t, budget, stop)? {
                joins.push(Join { from, into });
                taken.extend([from, into]);
                break;
            }
        }
    }
    if !joins.is_empty() {
        apply(points, ff, &joins, &[], &BTreeSet::new());
    }
    Ok(())
}

/// A failed proof of a section's curve, said of the first edge at its ends.
fn section_failed(ops: Operands<'_>, e: CurveError, a: &Point, b: &Point) -> BooleanError {
    let edge = Side::BOTH.into_iter().find_map(|side| {
        (on_side(a, side).iter().chain(on_side(b, side))).find_map(|on| match *on {
            On::Edge { edge, .. } if ops.of(side).edge(edge).is_some() => Some((edge, side)),
            _ => None,
        })
    });
    let (edge, side) = edge.unwrap_or((EdgeId::from_raw(0), Side::A));
    curve_failed(e, edge, side)
}

/// Whether each of these sections and lying pieces stays within `zone` of `middle` from end to end.
fn stays(
    ops: Operands<'_>,
    ff: &FaceFace,
    [sections, lying]: [&[usize]; 2],
    (middle, zone): (Point3, f64),
    [a, b]: [&Point; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for s in sections.iter().filter_map(|&i| ff.sections.get(i)) {
        let near = (s.curve.near_segment(&s.t, [middle; 2], zone, budget, stop))
            .map_err(|e| section_failed(ops, e, a, b))?;
        if near.is_none() {
            return Ok(false);
        }
    }
    for l in lying.iter().filter_map(|&i| ff.lying.get(i)) {
        let Some(e) = ops.of(l.side).edge(l.edge) else {
            return Ok(false);
        };
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            return Ok(false);
        };
        let near = (curve.near_segment(&l.t, [middle; 2], zone, budget, stop))
            .map_err(|x| curve_failed(x, l.edge, l.side))?;
        if near.is_none() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// What a seam that passes a section is asked against, each made once, at the first question: the places
/// inside each edge, in order, and the lying pieces of each edge on each face.
struct Beside {
    inside: BTreeMap<(Side, EdgeId), Vec<f64>>,
    lying: BTreeMap<(Side, EdgeId, FaceId), Vec<Extent1d>>,
}

impl Beside {
    fn of(
        points: &[Point],
        lying: &[Lying],
        walk: &mut Walk,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        walk.on(points.len() + lying.len(), budget, stop)?;
        let on = points.iter().flat_map(|p| &p.on).map(Vec::len).sum();
        walk.on(on, budget, stop)?;
        let mut inside: BTreeMap<(Side, EdgeId), Vec<f64>> = BTreeMap::new();
        for p in points {
            for side in Side::BOTH {
                for on in on_side(p, side) {
                    if let On::Edge { edge, t } = *on {
                        inside.entry((side, edge)).or_default().push(t);
                    }
                }
            }
        }
        for ts in inside.values_mut() {
            ts.sort_by(f64::total_cmp);
        }
        let mut by: BTreeMap<(Side, EdgeId, FaceId), Vec<Extent1d>> = BTreeMap::new();
        for l in lying {
            by.entry((l.side, l.edge, l.face)).or_default().push(l.t);
        }
        Ok(Self { inside, lying: by })
    }

    /// Whether a merged point is inside `edge` strictly between the ends of `t`.
    fn between(&self, side: Side, edge: EdgeId, t: Extent1d) -> bool {
        self.inside.get(&(side, edge)).is_some_and(|ts| {
            let i = ts.partition_point(|&u| u <= t.min());
            ts.get(i).is_some_and(|&u| u < t.max())
        })
    }

    /// Whether a lying piece of `edge` on `face` shares a stretch with `t`.
    fn overlaps(
        &self,
        key: (Side, EdgeId, FaceId),
        t: Extent1d,
        walk: &mut Walk,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let Some(ts) = self.lying.get(&key) else {
            return Ok(false);
        };
        walk.on(ts.len(), budget, stop)?;
        Ok(ts.iter().any(|x| x.min() < t.max() && t.min() < x.max()))
    }
}

/// The pieces of the operands' seams that a section runs beside from one merged point to another
/// (module docs), as lying pieces of `ff`.
///
/// perf: for each section the entities of its two points ([`Walk`]); only where a seam is among them the
/// index of the points and the lying pieces, once, and the two curves' distance.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] when `stop` is set, [`BooleanError::Exhausted`] when `budget` runs out,
/// and the proof's curve failures.
pub(crate) fn passing_edges(
    ops: Operands<'_>,
    points: &mut Vec<Point>,
    ff: &mut FaceFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut walk = Walk::default();
    one_place(ops, points, ff, &mut walk, budget, stop)?;
    let mut index: Option<Beside> = None;
    let mut found: Vec<Lying> = Vec::new();
    for s in &ff.sections {
        if s.contact != Contact::Transversal || ff.opened.contains(&s.faces) {
            continue;
        }
        for (side, own) in Side::BOTH.into_iter().zip(s.faces) {
            let Some(l) = beside(
                ops,
                (points, &ff.lying),
                (s, side, own),
                &mut index,
                &mut walk,
                budget,
                stop,
            )?
            else {
                continue;
            };
            if let Some(x) = &mut index {
                x.lying
                    .entry((l.side, l.edge, l.face))
                    .or_default()
                    .push(l.t);
            }
            found.push(l);
        }
    }
    ff.lying.append(&mut found);
    Ok(())
}

/// The piece of a seam of `side`'s face `own` that the section `s` runs beside from end to end.
fn beside(
    ops: Operands<'_>,
    (points, lying): (&[Point], &[Lying]),
    (s, side, own): (&Section, Side, FaceId),
    index: &mut Option<Beside>,
    walk: &mut Walk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Lying>, BooleanError> {
    let [fa, fb] = s.faces;
    let other = if side == Side::A { fb } else { fa };
    let Some(([p, q], [from, to])) = s.ends.and_then(|e| {
        let [p, q] = e;
        (p != q).then_some(())?;
        Some((e, [points.get(p)?, points.get(q)?]))
    }) else {
        return Ok(None);
    };
    let entries = on_side(from, side).len() + on_side(to, side).len();
    walk.on(entries, budget, stop)?;
    let seams: BTreeSet<EdgeId> =
        (seams_at(ops, from, side, own).chain(seams_at(ops, to, side, own))).collect();
    for edge in seams {
        // each end's list is looked through for this seam
        walk.on(entries, budget, stop)?;
        let (Some(a), Some(b)) = (at(ops, side, edge, from), at(ops, side, edge, to)) else {
            continue;
        };
        let Some(e) = ops.of(side).edge(edge) else {
            continue;
        };
        let (EdgeShape::Curve { curve, .. }, Some(t)) =
            (e.shape(), Extent1d::new(a.min(b), a.max(b)))
        else {
            continue;
        };
        if t.min() >= t.max() {
            continue;
        }
        if index.is_none() {
            *index = Some(Beside::of(points, lying, walk, budget, stop)?);
        }
        let Some(x) = index.as_ref() else { continue };
        if x.between(side, edge, t) || x.overlaps((side, edge, other), t, walk, budget, stop)? {
            continue;
        }
        let reach = ops.coincidence(recorded(e.accuracy()), None);
        let zone = ops.coincidence(None, None);
        let one = one_line(
            (curve, t),
            (&s.curve, s.t),
            [from.at, to.at],
            [reach, zone],
            budget,
            stop,
        );
        if one.map_err(|e| curve_failed(e, edge, side))?.is_some() {
            return Ok(Some(Lying {
                side,
                edge,
                face: other,
                t,
                along: None,
                ends: if a < b { [p, q] } else { [q, p] },
            }));
        }
    }
    Ok(None)
}

#[cfg(test)]
#[path = "passing_edge_tests.rs"]
mod tests;
