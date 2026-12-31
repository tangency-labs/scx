// Written for solidcorex. Apache-2.0.
//! A plane face that crosses the other body's plane face beside a corner, where the strip between
//! the crossing and the corner's edge is thinner than the resolution and two edges leave the corner
//! as one place (PF12521).
//!
//! A box's front passes a plate's corner less than the resolution off it. One wall at the corner lies on
//! the front, and so does the upright edge there. The next wall leaves the corner at a slant, and the front
//! crosses it a little on: at ten times the front's distance where the slant is a tenth. An edge of something
//! that stands on the plate starts at the same corner and lies on the front too. Up to the crossing that
//! edge and the slanted wall's own are one place on the front. Imprinted both, two edges leave the corner one way and no
//! walk round the front can order them.
//!
//! The strip of the slanted wall between the crossing and the upright edge lies on the front
//! within the resolution, all of it: both walls are planes and the strip's other sides are straight edges that
//! lie on the other wall, so how far a point of it stands off the other is largest at the strip's corners, and
//! each is measured. So the front meets the body along the upright edge there, and the crossing inside the
//! strip is no feature (as [`crate::strip_crossing`] reads two whole faces). It goes, and so does what then
//! ends in the middle of a face: the strip's short sides. How an edge is divided says nothing: the sides
//! are followed from piece to piece.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, edge_curve_closest_point};
use scx_brep::{Brep, Edge, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::contact::On;
use crate::error::{BooleanError, BooleanUnsupported};
use crate::faceface::{FaceFace, Lying, Section};
use crate::geom::{Operands, Side, edge_foot_by_span, hull_beyond_by_span, recorded};
use crate::mouth::Pinch;
use crate::points::Point;

/// The frame of `side`'s face `f` where it is a plane.
fn plane(ops: Operands<'_>, side: Side, f: FaceId) -> Option<Frame> {
    match ops.of(side).face(f)?.surface() {
        Surface::Plane(p) => Some(*p.frame()),
        _ => None,
    }
}

/// The two places of the straight edge piece `l`, at its ends; `None` on a curve.
fn places(ops: Operands<'_>, l: &Lying) -> Option<[Point3; 2]> {
    let EdgeShape::Curve { curve, .. } = ops.of(l.side).edge(l.edge)?.shape() else {
        return None;
    };
    curve.as_line()?;
    Some([curve.point(l.t.min()), curve.point(l.t.max())])
}

/// Whether `l` is a piece of an edge of one face of the pair `faces` (`a`'s, then `b`'s) that lies on the
/// other, straight and with both ends measured within the coincidence of the other's plane.
fn on_pair(ops: Operands<'_>, faces: [FaceId; 2], l: &Lying) -> bool {
    let (own, other) = match l.side {
        Side::A => (faces[0], faces[1]),
        Side::B => (faces[1], faces[0]),
    };
    if l.face != other {
        return false;
    }
    let Some(ed) = ops.of(l.side).edge(l.edge) else {
        return false;
    };
    let (Some(on), Some(at)) = (plane(ops, l.side.other(), other), places(ops, l)) else {
        return false;
    };
    let reach = ops.coincidence(recorded(ed.accuracy()), None);
    ed.fins().any(|f| f.face == own)
        && at
            .iter()
            .all(|p| (*p - on.origin()).dot(on.z().as_vec()).abs() <= reach)
}

/// The looks at a piece, a section or an index entry a call has taken: a unit for each 64 begun, paid before they
/// are taken, with the stop asked at each unit.
struct Looks<'a> {
    left: u64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Looks<'_> {
    fn take(&mut self, n: usize) -> Result<(), BooleanError> {
        let n = n as u64;
        if n > self.left {
            let units = (n - self.left).div_ceil(64);
            self.stop.check()?;
            self.budget.charge(units)?;
            self.left += units.saturating_mul(64);
        }
        self.left -= n;
        Ok(())
    }
}

/// The one way from the point `from` to the point `to` along the pieces `of`, each by its place; `None`
/// where there is none, or where a ring of pieces leaves a choice. Each piece is looked at a fixed number of times.
fn way(
    of: &[(usize, [usize; 2])],
    from: usize,
    to: usize,
    looks: &mut Looks<'_>,
) -> Result<Option<Vec<usize>>, BooleanError> {
    // Each point's pieces, by their place in `of`.
    let mut met: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (k, (_, ends)) in of.iter().enumerate() {
        looks.take(2)?;
        for at in ends {
            met.entry(*at).or_default().push(k);
        }
    }
    if !met.contains_key(&from) || !met.contains_key(&to) {
        return Ok(None);
    }
    let other = |k: usize, at: usize| of.get(k).map(|(_, [p, q])| if *p == at { *q } else { *p });
    // Pieces that lead nowhere go, until none does.
    let mut left: BTreeMap<usize, usize> = met.iter().map(|(at, of)| (*at, of.len())).collect();
    let mut gone: BTreeSet<usize> = BTreeSet::new();
    let mut ends: Vec<usize> = left
        .iter()
        .filter(|(_, n)| **n == 1)
        .map(|(at, _)| *at)
        .collect();
    while let Some(at) = ends.pop() {
        if at == from || at == to || left.get(&at) != Some(&1) {
            continue;
        }
        let here = met.get(&at).map_or(&[][..], Vec::as_slice);
        looks.take(here.len())?;
        let Some(&k) = here.iter().find(|k| !gone.contains(k)) else {
            continue;
        };
        gone.insert(k);
        for end in [Some(at), other(k, at)].into_iter().flatten() {
            if let Some(n) = left.get_mut(&end) {
                *n = n.saturating_sub(1);
                if *n == 1 {
                    ends.push(end);
                }
            }
        }
    }
    let mut by = Vec::new();
    let (mut at, mut last) = (from, None);
    while at != to {
        let here = met.get(&at).map_or(&[][..], Vec::as_slice);
        looks.take(here.len())?;
        let mut next = here
            .iter()
            .copied()
            .filter(|k| Some(*k) != last && !gone.contains(k));
        let (Some(k), None) = (next.next(), next.next()) else {
            return Ok(None);
        };
        let (Some((place, _)), Some(far)) = (of.get(k), other(k, at)) else {
            return Ok(None);
        };
        by.push(*place);
        (at, last) = (far, Some(k));
    }
    Ok(Some(by))
}

/// A point on a face that edges of the other operand lie on: the face with its side, and the point.
type Spot = (Side, FaceId, usize);

/// The spots of the lying piece `l`'s ends.
fn spots(l: &Lying) -> [Spot; 2] {
    l.ends.map(|at| (l.side.other(), l.face, at))
}

/// Of the pieces `sides`, each by its place with the spots of its ends, those that end in the middle of a face
/// once nothing else goes on from the spots `open`: a piece goes where it is the last at such a spot, and its other
/// end is asked next. `left` counts what is at each spot, `held` says that the face ends there. The answer is one,
/// whichever spot is asked first: a piece that goes only takes from what is left.
fn dangling(
    sides: &BTreeMap<usize, [Spot; 2]>,
    mut open: Vec<Spot>,
    left: &mut BTreeMap<Spot, usize>,
    held: impl Fn(Spot) -> bool,
    looks: &mut Looks<'_>,
) -> Result<BTreeSet<usize>, BooleanError> {
    let mut at: BTreeMap<Spot, Vec<usize>> = BTreeMap::new();
    for (&i, ends) in sides {
        looks.take(2)?;
        for spot in ends {
            at.entry(*spot).or_default().push(i);
        }
    }
    let mut gone = BTreeSet::new();
    while let Some(spot) = open.pop() {
        looks.take(1)?;
        if left.get(&spot) != Some(&1) || held(spot) {
            continue;
        }
        let here = at.get(&spot).map_or(&[][..], Vec::as_slice);
        looks.take(here.len())?;
        let Some(&i) = here.iter().find(|i| !gone.contains(*i)) else {
            continue;
        };
        gone.insert(i);
        for end in sides.get(&i).into_iter().flatten() {
            if let Some(n) = left.get_mut(end) {
                *n = n.saturating_sub(1);
            }
            open.push(*end);
        }
    }
    Ok(gone)
}

/// Whether the pieces `l` and `m` of two edges of one side leave the point `corner` as one place: the far
/// end of the one that ends first is within the coincidence of the other.
fn one_place(
    ops: Operands<'_>,
    points: &[Point],
    [l, m]: [&Lying; 2],
    corner: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for (short, long) in [(l, m), (m, l)] {
        let far = if short.ends[0] == corner {
            short.ends[1]
        } else {
            short.ends[0]
        };
        let (Some(p), Some(ed)) = (points.get(far), ops.of(long.side).edge(long.edge)) else {
            continue;
        };
        let reach = ops.coincidence(recorded(ed.accuracy()), None);
        let foot = edge_foot_by_span(ed, long.side, p.at, reach, budget, stop)?;
        // along the longer from the corner, not back at the corner's own end of it
        let start = if long.ends[0] == corner {
            long.t.min()
        } else {
            long.t.max()
        };
        if foot.is_some_and(|f| {
            f.owed.is_none()
                && f.distance <= reach
                && (f.t - start).abs() > 0.0
                && long.t.contains_value(f.t, 0.0)
        }) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The lying pieces by the face they lie on, and by the spots of their ends.
struct Index {
    on: BTreeMap<(Side, FaceId), Vec<usize>>,
    at: BTreeMap<Spot, Vec<usize>>,
}

impl Index {
    fn of(lying: &[Lying], looks: &mut Looks<'_>) -> Result<Self, BooleanError> {
        let (mut on, mut at) = (BTreeMap::new(), BTreeMap::new());
        for (i, l) in lying.iter().enumerate() {
            looks.take(1)?;
            let host: &mut Vec<usize> = on.entry((l.side.other(), l.face)).or_default();
            host.push(i);
            for spot in spots(l) {
                let here: &mut Vec<usize> = at.entry(spot).or_default();
                here.push(i);
            }
        }
        Ok(Self { on, at })
    }
}

/// The lying pieces that close a strip with the section `s`, where one of them leaves a corner as one place
/// with an edge outside the strip; `None` for any other section.
fn strip(
    ops: Operands<'_>,
    points: &[Point],
    ff: &FaceFace,
    index: &Index,
    s: &Section,
    looks: &mut Looks<'_>,
) -> Result<Option<Vec<usize>>, BooleanError> {
    let Some([p, q]) = s.ends.filter(|[p, q]| p != q) else {
        return Ok(None);
    };
    if plane(ops, Side::A, s.faces[0]).is_none() || plane(ops, Side::B, s.faces[1]).is_none() {
        return Ok(None);
    }
    let mut sides: Vec<(usize, [usize; 2])> = Vec::new();
    for host in [(Side::A, s.faces[0]), (Side::B, s.faces[1])] {
        for &i in index.on.get(&host).into_iter().flatten() {
            looks.take(1)?;
            if let Some(l) = ff.lying.get(i)
                && on_pair(ops, s.faces, l)
            {
                sides.push((i, l.ends));
            }
        }
    }
    let Some(way) = way(&sides, p, q, looks)? else {
        return Ok(None);
    };
    let within: BTreeSet<usize> = way.iter().copied().collect();
    for l in way.iter().filter_map(|&i| ff.lying.get(i)) {
        for spot in spots(l) {
            for &i in index.at.get(&spot).into_iter().flatten() {
                looks.take(1)?;
                if !within.contains(&i)
                    && let Some(m) = ff.lying.get(i)
                    && one_place(ops, points, [l, m], spot.2, looks.budget, looks.stop)?
                {
                    return Ok(Some(way));
                }
            }
        }
    }
    Ok(None)
}

/// Whether the selection may read such a strip as on the front: a difference's, which keeps one operand's walls
/// outside the other and the other's inside it. A union keeps both walls outside, a common part both inside: there
/// the two would stand across each other in the result, past the crossing on either side.
pub(crate) fn folds(pinch: Pinch) -> bool {
    pinch.keeps_walls(Side::A, false) != pinch.keeps_walls(Side::B, false)
}

/// Takes the crossings inside such strips out of `ff`, with the strips' short sides, and says so
/// ([`FaceFace::folded`]). All strips are found first and their sides left out together, so none counts on a piece
/// or a crossing another takes.
// perf: a unit for up to 64 lying pieces indexed and looked at for a section of two planes; feet on edges only where
// lying edges of a section's two faces join both its ends.
pub(crate) fn fold(
    ops: Operands<'_>,
    points: &[Point],
    ff: &mut FaceFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    if ff.sections.is_empty() || ff.lying.is_empty() {
        return Ok(());
    }
    let mut looks = Looks {
        left: 0,
        budget,
        stop,
    };
    let index = Index::of(&ff.lying, &mut looks)?;
    let mut lines = BTreeSet::new();
    let mut sides = BTreeMap::new();
    for (i, s) in ff.sections.iter().enumerate() {
        looks.take(1)?;
        if let Some(way) = strip(ops, points, ff, &index, s, &mut looks)? {
            lines.insert(i);
            for i in way {
                if let Some(l) = ff.lying.get(i) {
                    sides.insert(i, spots(l));
                }
            }
        }
    }
    if lines.is_empty() {
        return Ok(());
    }
    let mut left: BTreeMap<Spot, usize> = index.at.iter().map(|(s, of)| (*s, of.len())).collect();
    let mut open = Vec::new();
    for (i, s) in ff.sections.iter().enumerate() {
        looks.take(4)?;
        for at in s.ends.into_iter().flatten() {
            for spot in [(Side::A, s.faces[0], at), (Side::B, s.faces[1], at)] {
                if lines.contains(&i) {
                    open.push(spot);
                } else {
                    *left.entry(spot).or_default() += 1;
                }
            }
        }
    }
    let held = |(side, _, at): Spot| {
        let on = points
            .get(at)
            .and_then(|p| p.on.get(usize::from(side == Side::B)));
        on.is_none_or(|on| on.iter().any(|o| !matches!(o, On::Face { .. })))
    };
    let gone = dangling(&sides, open, &mut left, held, &mut looks)?;
    ff.folded = true;
    let mut at = 0..;
    ff.sections
        .retain(|_| at.next().is_none_or(|i| !lines.contains(&i)));
    let mut at = 0..;
    ff.lying
        .retain(|_| at.next().is_none_or(|i| !gone.contains(&i)));
    Ok(())
}

/// The refusal of `body`, built with crossings left out, for an edge known too loosely: recorded at the most an edge
/// may be ([`MAX_ACCURACY_RATIO`]) or past it, which the full check finds faulty, or so far that it may run along
/// another edge of its faces ([`runs_along`]). The second is cautious: it reads the run at a few places. Every edge
/// recorded past the resolution is asked, whatever the operands' own are: a loose edge of theirs says nothing of the
/// ones beside this one.
// perf: a unit for up to 64 edges, then for each edge recorded past the resolution a unit for up to 64 uses of its
// faces, and for each edge there four feet, three to six more where a run joins two ends, and up to 24 where one edge
// turns back. A foot is a unit or two; on a spline or on the cut-away side of a parabola or hyperbola its search, once
// no bound puts it past reach.
fn too_loose(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Option<Loose>, BooleanError> {
    let mut looks = Looks {
        left: 0,
        budget,
        stop,
    };
    let zone = body.resolution().zone().mm();
    let mut raised = Vec::new();
    for e in body.edges() {
        looks.take(1)?;
        let accuracy = recorded(e.accuracy()).map_or(0.0, |a| a.length().mm());
        if accuracy >= zone * MAX_ACCURACY_RATIO {
            return Ok(Some(Loose::of(e, accuracy)));
        }
        if accuracy > zone {
            raised.push((e, accuracy));
        }
    }
    for (e, accuracy) in raised {
        if runs_beside(body, e, accuracy, &mut looks)? {
            return Ok(Some(Loose::of(e, accuracy)));
        }
    }
    Ok(None)
}

/// Whether another edge of a face of `e`, recorded to `accuracy`, may run along it ([`runs_along`]).
fn runs_beside(
    body: &Brep,
    e: Edge<'_>,
    accuracy: f64,
    looks: &mut Looks<'_>,
) -> Result<bool, BooleanError> {
    let mut asked = BTreeSet::from([e.id()]);
    for f in e.fins() {
        looks.take(1)?;
        let Some(face) = body.face(f.face) else {
            continue;
        };
        for u in face.uses() {
            looks.take(1)?;
            let beside = u.edge();
            if !asked.insert(beside.id()) {
                continue;
            }
            // the wider record of the two, as the full check reads them
            let own = recorded(beside.accuracy()).map_or(0.0, |a| a.length().mm());
            if runs_along(body, [e, beside], accuracy.max(own), looks)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// An overlap is longer than this many times what its edges lie within, as in the full check.
const LONG: f64 = 10.0;

/// A place where an end of one of two edges is on the other: the parameter on each, and whether both end there, at a
/// corner they share.
type Mark = ([f64; 2], bool);

/// Whether the two edges `pair` may lie along each other within `same` over more than [`LONG`] times that: a run from
/// an end of either to another end, each within `same` of the other edge, and the run too at three places of it. These
/// are the first steps of the full check, which then proves the whole run and reads what follows past its ends: so this
/// may hold where it finds no overlap. It is no proof the other way, as the two may find other ends on the other edge,
/// or an end at another place. A nearest place that cannot be settled counts as a run. Where one edge turns back over
/// the other (the ends found on them are in another order along each), the furthest two may be on either side of the
/// turn, and the run between two neighbours is asked too. A corner the two share is one end of a run like any other;
/// between two such corners the full check finds no fault for sure, and nothing is said.
fn runs_along(
    body: &Brep,
    pair: [Edge<'_>; 2],
    same: f64,
    looks: &mut Looks<'_>,
) -> Result<bool, BooleanError> {
    let [a, b] = pair;
    let (Some(ta), Some(tb)) = (limits(a), limits(b)) else {
        return Ok(false);
    };
    let mut marks: Vec<Mark> = Vec::new();
    let joint = |v: usize, w: usize| a.ends().get(v) == b.ends().get(w);
    for (v, t) in ta.into_iter().enumerate() {
        for (w, s) in tb.into_iter().enumerate() {
            if joint(v, w) {
                marks.push(([t, s], true));
            }
        }
    }
    for (v, t) in ta.into_iter().enumerate() {
        if joint(v, 0) || joint(v, 1) {
            continue;
        }
        match place(body, b, a, t, same, looks)? {
            Nearest::On(s) => marks.push(([t, s], false)),
            Nearest::Off => {}
            Nearest::Unread => return Ok(true),
        }
    }
    for (w, s) in tb.into_iter().enumerate() {
        if joint(0, w) || joint(1, w) {
            continue;
        }
        match place(body, a, b, s, same, looks)? {
            Nearest::On(t) => marks.push(([t, s], false)),
            Nearest::Off => {}
            Nearest::Unread => return Ok(true),
        }
    }
    // the furthest two apart along the one, then along the other (where the first is closed)
    for (edges, first) in [([a, b], true), ([b, a], false)] {
        let on = |m: &Mark| if first { m.0[0] } else { m.0[1] };
        let across = |m: &Mark| if first { m.0[1] } else { m.0[0] };
        marks.sort_by(|x, y| on(x).total_cmp(&on(y)));
        let next = || marks.iter().zip(marks.iter().skip(1));
        let turns = next().any(|(x, y)| across(x) < across(y))
            && next().any(|(x, y)| across(x) > across(y));
        let outer = marks.first().zip(marks.last());
        for (from, to) in outer.into_iter().chain(next().filter(|_| turns)) {
            if !(from.1 && to.1) && lies_along(body, edges, [on(from), on(to)], same, looks)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether `on` over `[lo, hi]` is longer than [`LONG`] times `same`, and not found farther than `same` from `other`
/// in the middle and an eighth from each end.
fn lies_along(
    body: &Brep,
    [on, other]: [Edge<'_>; 2],
    [lo, hi]: [f64; 2],
    same: f64,
    looks: &mut Looks<'_>,
) -> Result<bool, BooleanError> {
    let EdgeShape::Curve { curve, .. } = on.shape() else {
        return Ok(false);
    };
    let at = |k: u32| lo + (hi - lo) * (f64::from(k) / 8.0);
    looks.take(8)?;
    let length: f64 = (0..8)
        .map(|k| curve.point(at(k)).distance(curve.point(at(k + 1))))
        .sum();
    if length <= LONG * same {
        return Ok(false);
    }
    for k in [4, 1, 7] {
        if place(body, other, on, at(k), same, looks)? == Nearest::Off {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The two ends of the interval of `e`; `None` where it has no curve.
fn limits(e: Edge<'_>) -> Option<[f64; 2]> {
    match e.shape() {
        EdgeShape::Curve { interval, .. } => Some([interval.min(), interval.max()]),
        EdgeShape::Collapsed => None,
    }
}

/// Where on an edge a point's nearest place is, as [`place`] reads it.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Nearest {
    /// Within the allowance, at this parameter.
    On(f64),
    /// Farther than the allowance.
    Off,
    /// The search could not settle it.
    Unread,
}

/// The nearest place on `e`, over its interval alone, to the point of `from` at `t`, against `same`. The nearest of
/// the whole curve is not enough: on a trimmed conic it may be on the part cut away, and another inside.
fn place(
    body: &Brep,
    e: Edge<'_>,
    from: Edge<'_>,
    t: f64,
    same: f64,
    looks: &mut Looks<'_>,
) -> Result<Nearest, BooleanError> {
    let (
        EdgeShape::Curve { curve, .. },
        EdgeShape::Curve {
            curve: own,
            interval,
        },
    ) = (from.shape(), e.shape())
    else {
        return Ok(Nearest::Off);
    };
    looks.take(1)?;
    let p = curve.point(t);
    let far = match own {
        Curve::Nurbs(n) => hull_beyond_by_span(n, *interval, p, same, looks.budget, looks.stop)?,
        // no part of the curve is nearer than the whole, and that is a closed form
        Curve::Parabola(c) => c.invert(p, None).foot().distance > same,
        Curve::Hyperbola(c) => c.invert(p, None).foot().distance > same,
        _ => false,
    };
    if far {
        return Ok(Nearest::Off);
    }
    match edge_curve_closest_point(body, e.id(), p, looks.budget, looks.stop) {
        Ok(near) if near.distance.mm() <= same => Ok(Nearest::On(near.parameter)),
        Ok(_) => Ok(Nearest::Off),
        Err(BodyqError::Exhausted { limit }) => Err(BooleanError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => Err(BooleanError::Cancelled),
        Err(_) => Ok(Nearest::Unread),
    }
}

/// An edge of a result known too loosely: its middle, and what it is recorded to.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Loose {
    at: Point3,
    accuracy: Length,
}

impl Loose {
    fn of(e: Edge<'_>, accuracy: f64) -> Self {
        let at = match e.shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
            EdgeShape::Collapsed => e.start().point(),
        };
        Self {
            at,
            accuracy: Length::from_mm(accuracy),
        }
    }
}

/// Asks the result `body` of a selection for an edge known too loosely, where the merge left a crossing out
/// (`folded`).
///
/// # Errors
///
/// [`BooleanUnsupported::EdgeTooLoose`] for the first one, [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
pub(crate) fn guard(
    folded: bool,
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    if !folded {
        return Ok(());
    }
    match too_loose(body, budget, stop)? {
        None => Ok(()),
        Some(Loose { at, accuracy }) => Err(BooleanError::Unsupported(
            BooleanUnsupported::EdgeTooLoose { at, accuracy },
        )),
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};
    use std::f64::consts::PI;
    use std::sync::Arc;

    use scx_base::hash::Rng;
    use scx_brep::op::PlainCx;
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
        Vertex, VertexRecord,
    };
    use scx_check::{Finding, Scope, check};
    use scx_curve::{Curve, Ellipse, Hyperbola, Line, Parabola};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::error::ErrorKind;
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath::{acos, acosh, sinh_cosh};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Plane, Surface};
    use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

    use super::{Looks, Loose, Spot, dangling, guard, too_loose, way};
    use crate::error::BooleanError;
    use crate::geom::Side;

    /// The answer of `ask` on `limit` units, with what it used.
    fn on<T>(
        limit: u64,
        stop: &Stop,
        ask: impl FnOnce(&mut Looks<'_>) -> Result<T, BooleanError>,
    ) -> (Result<T, BooleanError>, u64) {
        let mut budget = Budget::new(limit);
        let made = ask(&mut Looks {
            left: 0,
            budget: &mut budget,
            stop,
        });
        (made, budget.used())
    }

    fn found(of: &[[usize; 2]]) -> Option<Vec<usize>> {
        let of: Vec<_> = of.iter().copied().enumerate().collect();
        on(u64::MAX, &Stop::new(), |looks| way(&of, 0, 9, looks))
            .0
            .unwrap()
    }

    /// A side is the same way whole or divided, whichever way its pieces run, with pieces beside it that
    /// lead nowhere; two ways are none.
    #[test]
    fn a_strips_side_is_followed_from_piece_to_piece() {
        assert_eq!(found(&[[0, 9]]), Some(vec![0]));
        assert_eq!(found(&[[5, 9], [0, 4], [5, 4]]), Some(vec![1, 2, 0]));
        assert_eq!(
            found(&[[0, 4], [4, 9], [4, 6], [6, 7], [0, 8]]),
            Some(vec![0, 1])
        );
        assert_eq!(found(&[[0, 4], [5, 9]]), None);
        assert_eq!(found(&[[0, 4], [4, 9], [0, 5], [5, 9]]), None);
        // a ring beside the way, and a piece back to its own start
        assert_eq!(found(&[[0, 4], [4, 9], [4, 5], [5, 6], [6, 4]]), None);
        assert_eq!(found(&[[0, 4], [4, 9], [4, 4]]), None);
    }

    /// What `ask` costs at `n` pieces, after a unit less, half of it and a stop were heard.
    fn cost<T: std::fmt::Debug + PartialEq>(
        ask: impl Fn(&mut Looks<'_>) -> Result<T, BooleanError>,
        want: &T,
    ) -> u64 {
        let go = Stop::new();
        let (made, all) = on(u64::MAX, &go, &ask);
        assert_eq!(&made.unwrap(), want);
        assert_eq!(&on(all, &go, &ask).0.unwrap(), want);
        for short in [all - 1, all / 2, 0] {
            let (made, _) = on(short, &go, &ask);
            assert_eq!(made.unwrap_err().kind(), ErrorKind::Exhausted, "{short}");
        }
        let stop = Stop::new();
        stop.set();
        let (made, used) = on(u64::MAX, &stop, &ask);
        assert!(matches!(made, Err(BooleanError::Cancelled)));
        assert_eq!(used, 0);
        all
    }

    /// A way of `n` pieces costs by their number, beside as many that lead nowhere, on one string or each
    /// on its own, and a ladder too, whose ways are more than could be walked.
    #[test]
    fn a_long_way_costs_by_its_pieces_and_hears_the_stop() {
        let costs = [1_024_usize, 4_096].map(|n| {
            // the way 0, 1, .., n; a string from its middle; a piece beside each of its points
            let line: Vec<[usize; 2]> = (0..n).map(|k| [k, k + 1]).collect();
            let string = (0..n).map(|k| [if k == 0 { n / 2 } else { n + k }, n + k + 1]);
            let combs = (0..n).map(|k| [k, 3 * n + k]);
            let all = |of: Vec<[usize; 2]>| of.into_iter().enumerate().collect::<Vec<_>>();
            let want = Some((0..n).collect::<Vec<_>>());
            let ladder = (0..n).flat_map(|k| {
                [
                    [2 * k, 2 * k + 2],
                    [2 * k + 1, 2 * k + 3],
                    [2 * k, 2 * k + 1],
                ]
            });
            [
                (all(line.clone()), n, want.clone()),
                (
                    all(line.iter().copied().chain(string).collect()),
                    n,
                    want.clone(),
                ),
                (all(line.iter().copied().chain(combs).collect()), n, want),
                (all(ladder.collect()), 2 * n, None),
            ]
            .map(|(of, to, want)| cost(|looks| way(&of, 0, to, looks), &want))
        });
        for (small, large) in costs[0].iter().zip(costs[1]) {
            assert!(*small <= 160 && large <= 4 * small + 1, "{costs:?}");
        }
    }

    fn spot(at: usize) -> Spot {
        (Side::A, FaceId::from_raw(0), at)
    }

    /// The pieces of `of` that go once nothing else is at the points `open`, with `more` counted at each point beside
    /// them and the face ending at the points `held`.
    fn left_out(
        of: &[[usize; 2]],
        open: &[usize],
        more: &[usize],
        held: &[usize],
        looks: &mut Looks<'_>,
    ) -> Result<BTreeSet<usize>, BooleanError> {
        let sides: BTreeMap<usize, [Spot; 2]> =
            of.iter().map(|e| e.map(spot)).enumerate().collect();
        let mut left = BTreeMap::new();
        for at in of.iter().flatten().chain(more) {
            *left.entry(spot(*at)).or_default() += 1;
        }
        let open = open.iter().map(|at| spot(*at)).collect();
        let ends = |(_, _, at): Spot| held.contains(&at);
        dangling(&sides, open, &mut left, ends, looks)
    }

    /// A strip's side goes from the end the crossing left to where the face ends or something goes on.
    /// Two strips that share a side: it goes where both crossings that held it do, whichever is asked first.
    #[test]
    fn a_side_goes_once_nothing_goes_on_from_its_end() {
        let gone = |of: &[[usize; 2]], open: &[usize], more: &[usize], held: &[usize]| {
            on(u64::MAX, &Stop::new(), |l| {
                left_out(of, open, more, held, l)
            })
            .0
            .unwrap()
            .into_iter()
            .collect::<Vec<_>>()
        };
        let line = [[1, 2], [2, 3], [3, 4]];
        assert_eq!(gone(&line, &[1], &[], &[4]), [0, 1, 2]);
        assert_eq!(gone(&line, &[1], &[3], &[4]), [0, 1]);
        assert_eq!(gone(&line, &[1], &[], &[1, 4]), Vec::<usize>::new());
        assert_eq!(gone(&line, &[1], &[1], &[4]), Vec::<usize>::new());
        // the crossings end at 1 and at 5, the sides meet at 2 and go on to 3 as one
        let two = [[1, 2], [5, 2], [2, 3]];
        for open in [[1, 5], [5, 1]] {
            assert_eq!(gone(&two, &open, &[], &[3]), [0, 1, 2]);
        }
        assert_eq!(gone(&two, &[1], &[], &[3, 5]), [0]);
    }

    /// Leaving out costs by the pieces and hears the stop, on a line and on a star.
    #[test]
    fn many_sides_go_at_a_cost_by_their_number() {
        let costs = [1_024_usize, 4_096].map(|n| {
            let line: Vec<_> = (0..n).map(|k| [k, k + 1]).collect();
            let star: Vec<_> = (1..=n).map(|k| [0, k]).collect();
            let ends: Vec<_> = (1..=n).collect();
            let every: BTreeSet<_> = (0..n).collect();
            [
                cost(|l| left_out(&line, &[0], &[], &[], l), &every),
                cost(|l| left_out(&star, &ends, &[], &[], l), &every),
            ]
        });
        for (small, large) in costs[0].iter().zip(costs[1]) {
            assert!(*small <= 160 && large <= 4 * small + 1, "{costs:?}");
        }
    }

    /// `body` with the record of its edge from `from` to `to` raised to `acc` mm.
    fn known(body: &Brep, [from, to]: [[f64; 3]; 2], acc: f64) -> Brep {
        let ends = [from, to].map(|[x, y, z]| Point3::new(x, y, z));
        let edge = body.edges().find(|e| {
            let at = [e.start().point(), e.end().point()];
            at == ends || at == [ends[1], ends[0]]
        });
        let mut d = body.edit();
        d.edge_mut(edge.unwrap().id()).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
            basis: Basis::Measured,
        }));
        d.finish(&Document::default()).unwrap().0
    }

    /// The prism of height 1 under the corners `ring`.
    fn prism(ring: &[[f64; 2]]) -> Brep {
        let doc = Document::default();
        let next = ring.iter().cycle().skip(1);
        let sides = (ring.iter().zip(next))
            .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        extrude(&region, &frame, span, &doc).unwrap().body
    }

    fn block(deep: f64) -> Brep {
        prism(&[[0.0, 0.0], [1.0, 0.0], [1.0, deep], [0.0, deep]])
    }

    const X_EDGE: [[f64; 3]; 2] = [[0.0; 3], [1.0, 0.0, 0.0]];

    /// The guard names the edge it finds and agrees with the full check: a block 0.001 deep whose edge is known to
    /// 0.002 has another along it, one 1 deep has none, and past a thousand resolutions the edge alone is enough.
    #[test]
    fn an_edge_known_too_loosely_is_found_as_the_full_check_finds_it() {
        for (body, acc, found) in [
            (block(1e-3), None, false),
            (block(1e-3), Some(2e-3), true),
            (block(1.0), Some(2e-3), false),
            (block(1.0), Some(1.1e-2), true),
        ] {
            let body = acc.map_or_else(|| body.clone(), |acc| known(&body, X_EDGE, acc));
            let doc = Document::default();
            let full = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert_eq!(!full.list.is_empty(), found, "{acc:?}: {full:?}");
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let want = acc.filter(|_| found).map(|acc| Loose {
                at: Point3::new(0.5, 0.0, 0.0),
                accuracy: Length::from_mm(acc),
            });
            assert_eq!(too_loose(&body, &mut budget, &stop).unwrap(), want);
            assert_eq!(guard(false, &body, &mut budget, &stop), Ok(()));
            assert_eq!(guard(true, &body, &mut budget, &stop).is_err(), found);
        }
    }

    /// Whether the full check finds an edge along another on `body`, one of the two known to 0.002 or so, and whether
    /// the guard finds one. Two edges known to the resolution are none of the guard's.
    fn along(body: &Brep) -> [bool; 2] {
        let doc = Document::default();
        let full = check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        let overlaps =
            |f: &Finding| matches!(f, Finding::EdgesOverlap { allowed, .. } if allowed.mm() > 1e-3);
        let found = too_loose(body, &mut Budget::unlimited(), &Stop::new()).unwrap();
        [full.list.iter().any(overlaps), found.is_some()]
    }

    /// A flat prism whose edge of length `l`, known to 0.002, is beside one longer by `e` at either end, `deep` off:
    /// the longer one's ends are past the shorter's, whose own are on the longer. The run is the shorter edge whole,
    /// told from ten times 0.002 on, however near its middle is to an end. The longer edge known as loosely is the
    /// same.
    #[test]
    fn an_edge_along_a_longer_one_is_found_by_the_length_of_the_run() {
        let flat =
            |l: f64, e: f64, deep: f64| prism(&[[0.0, 0.0], [l, 0.0], [l + e, deep], [-e, deep]]);
        for e in [0.0021, 0.003, 0.005] {
            for (l, runs) in [
                (0.019, false),
                (0.021, true),
                (0.030, true),
                (0.039, true),
                (0.041, true),
                (1.0, true),
            ] {
                let body = flat(l, e, 0.001);
                let short = [[0.0; 3], [l, 0.0, 0.0]];
                let long = [[-e, 0.001, 0.0], [l + e, 0.001, 0.0]];
                for edge in [short, long] {
                    assert_eq!(
                        along(&known(&body, edge, 2e-3)),
                        [runs; 2],
                        "{l} {e} {edge:?}"
                    );
                }
            }
        }
        let apart = known(&flat(1.0, 0.1, 0.0021), X_EDGE, 2e-3);
        assert_eq!(along(&apart), [false; 2]);
    }

    /// Longer at one end only, so that the longer edge's middle is not over the run at all.
    #[test]
    fn a_run_is_found_where_the_longer_edge_has_its_middle_elsewhere() {
        let body = prism(&[
            [0.0, 0.0],
            [0.03, 0.0],
            [0.03, -1.0],
            [1.0, -1.0],
            [1.0, 1e-3],
            [-3e-3, 1e-3],
        ]);
        let edge = [[0.0; 3], [0.03, 0.0, 0.0]];
        assert_eq!(along(&known(&body, edge, 2e-3)), [true; 2]);
    }

    /// Two edges that leave a corner they share at a small angle are within any allowance over some length, and are no
    /// run: nothing ends on the other but that corner.
    #[test]
    fn edges_that_part_from_a_corner_they_share_are_no_run() {
        let wedge = prism(&[[0.0, 0.0], [1.0, 0.0], [1.0, 0.01]]);
        assert_eq!(along(&known(&wedge, X_EDGE, 2e-3)), [false; 2]);
        // the other side ends on the edge: a spike
        let spike = prism(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.5, 1e-3]]);
        assert!(along(&known(&spike, X_EDGE, 2e-3))[1]);
    }

    /// A spline edge with another along the whole of it: every foot is beside an end of its own or within it.
    #[test]
    fn a_run_along_the_whole_of_a_spline_is_found() {
        let flat = known(&block(1e-3), X_EDGE, 2e-3);
        let edge = flat.edges().find(|e| e.accuracy().is_some()).unwrap();
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            panic!("the edge has a curve");
        };
        let (ends, id, interval) = ([edge.start(), edge.end()], edge.id(), *interval);
        let [p, q] = ends.map(Vertex::point);
        let (lo, hi) = (interval.min(), interval.max());
        let knots = KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap();
        let points = [p, Point3::midpoint(p, q), q].map(|p| [p.x, p.y, p.z]);
        let spline = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
        let mut d = flat.edit();
        d.edge_mut(id).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(spline)),
            interval,
        };
        let body = d.finish(&Document::default()).unwrap().0;
        assert_eq!(along(&body), [true; 2]);
    }

    /// The plane sheet under `arc` over `[lo, hi]`, which runs right to left, and over the level line at `y` from `x0`
    /// to `x1`. Where the line stops short of the arc's end the sheet hangs down beside it there, and where it goes
    /// past the end the sheet stands up beside the arc. The arc (`true`) or the line is known to 0.002.
    fn sheet(arc: &Curve, [lo, hi]: [f64; 2], [x0, x1]: [f64; 2], y: f64, loose: bool) -> Brep {
        let doc = Document::default();
        let (right, left) = (arc.point(lo), arc.point(hi));
        let side = |past: bool| if past { 0.05 } else { -0.05 };
        let (l, r) = (side(x0 < left.x), side(x1 > right.x));
        let flat = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let ring = [
            right,
            left,
            flat(left.x, l),
            flat(x0, l),
            flat(x0, y),
            flat(x1, y),
            flat(x1, r),
            flat(right.x, r),
        ];
        let mut d = Draft::new();
        let at = ring.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        let next = |i: usize| (i + 1) % ring.len();
        let uses = (0..ring.len())
            .map(|i| {
                let (p, q) = (ring[i], ring[next(i)]);
                let (curve, over) = if i == 0 {
                    (arc.clone(), [lo, hi])
                } else {
                    (Curve::Line(Line::new(p, q - p).unwrap()), [0.0, 1.0])
                };
                let interval = Extent1d::new(over[0], over[1]).unwrap();
                let shape = EdgeShape::Curve { curve, interval };
                let mut e = EdgeGeom::new(shape, [at[i], at[next(i)]]);
                e.accuracy = (i == if loose { 0 } else { 4 }).then(|| {
                    Arc::new(Recorded {
                        acc: Accuracy::new(Length::from_mm(2e-3)).unwrap(),
                        basis: Basis::Measured,
                    })
                });
                (d.add_edge(e).unwrap(), Sense::Forward)
            })
            .collect();
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, [shell, shell], loops))
            .unwrap();
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The upper half of an ellipse with these half axes, its angle running right to left.
    fn ellipse(a: f64, b: f64) -> Curve {
        let [a, b] = [a, b].map(Length::from_mm);
        Curve::Ellipse(Ellipse::new(Frame::WORLD, a, b, Sense::Forward).unwrap())
    }

    /// The upper branch of `y^2 = 4 focal x`, right to left over parameters below 0.
    fn parabola(focal: f64) -> Curve {
        let focal = Length::from_mm(focal);
        Curve::Parabola(Parabola::new(Frame::WORLD, focal, Sense::Reversed).unwrap())
    }

    /// A trimmed arc within 0.002 of a line that is on the other side of its axis: the whole curve's nearest place to
    /// the line is on the half cut away, for the marks and for the places between them. On the arc's own side, and
    /// too far off, as controls.
    #[test]
    fn a_run_is_found_where_the_whole_conic_is_nearest_on_the_part_cut_away() {
        let from = acos(0.8);
        let e = (ellipse(0.1, 1e-3), [from, PI - from], [-0.03, 0.03]);
        let p = (parabola(1e-6), [-400.0, -100.0], [0.05, 0.12]);
        for (arc, over, line) in [e, p] {
            for (y, runs) in [(-2e-4, true), (2e-4, true), (-1.5e-3, false)] {
                for loose in [false, true] {
                    let body = sheet(&arc, over, line, y, loose);
                    assert_eq!(along(&body), [runs; 2], "{arc:?} {y} {loose}");
                }
            }
        }
    }

    /// An arc that runs round its ellipse's tip and on over the top, beside a line under its start. The line's far end
    /// is on the arc too, past the top, and the run between those two is too far off in its middle. The short run at
    /// the start is found all the same. Farther off, as a control, there is none.
    #[test]
    fn a_run_is_found_beside_an_arc_that_turns_back_over_it() {
        let arc = ellipse(0.19, 1.45e-3);
        let over = [-0.57, 3.993_392];
        for (y, runs) in [
            (-8.1e-4, true),
            (-8.3e-4, true),
            (-8.5e-4, true),
            (-8.7e-4, true),
            (-2.99e-3, false),
        ] {
            let body = sheet(&arc, over, [-0.123, 0.184], y, true);
            assert_eq!(along(&body), [runs; 2], "{y}");
        }
    }

    /// The arcs of the table below.
    #[derive(Debug, Clone, Copy)]
    enum Arcs {
        Ellipse,
        Parabola,
        Hyperbola,
        Spline,
        /// An ellipse's, and on round its tips.
        Round,
    }

    /// Of `n` sheets under random arcs of a kind, each the upper side of a curve less than 0.004 thick whose lower side
    /// is cut away, beside random lines: those with an overlap to the full check and to the guard, to the full check
    /// alone, to the guard alone, and to neither.
    fn trims(kind: Arcs, n: usize) -> [usize; 4] {
        let mut rng = Rng::new(12_521);
        let mut told = [0; 4];
        for k in 0..n {
            let mut between = |lo: f64, hi: f64| lo + (hi - lo) * rng.next_f64();
            let (far, h) = (between(0.05, 0.5), between(1e-4, 2e-3));
            let near = far * between(0.05, 0.5);
            let (arc, over) = match kind {
                Arcs::Ellipse => {
                    let over = [between(0.1, 1.2), PI - between(0.1, 1.2)];
                    (ellipse(far, h), over)
                }
                Arcs::Round => {
                    let over = [between(-1.0, 0.6), PI - between(-1.0, 0.6)];
                    (ellipse(far, h), over)
                }
                Arcs::Parabola => {
                    let focal = h * h / (4.0 * far);
                    let over = [far, near].map(|x| -(x / focal).sqrt());
                    (parabola(focal), over)
                }
                Arcs::Hyperbola => {
                    let a = near * between(0.2, 0.9);
                    let over = [far, near].map(|x| -acosh(x / a));
                    let b = h / -sinh_cosh(over[0]).0;
                    let [a, b] = [a, b].map(Length::from_mm);
                    let c = Hyperbola::new(Frame::WORLD, a, b, Sense::Reversed).unwrap();
                    (Curve::Hyperbola(c), over)
                }
                Arcs::Spline => {
                    let points = [(far, h), (near, h), (-0.01, 0.0), (near, -h), (far, -h)];
                    let points = points.map(|(x, y)| [x, y, 0.0]).to_vec();
                    let knots = vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];
                    let knots = KnotVector::new(2, knots).unwrap();
                    let c = NurbsCurve::new(knots, points, None).unwrap();
                    let over = [between(0.0, 0.2), between(0.4, 1.2)];
                    (Curve::Nurbs(Arc::new(c)), over)
                }
            };
            let [right, left] = over.map(|t| arc.point(t).x);
            let wide = right - left;
            let x0 = left + wide * between(-0.2, 0.8);
            let x1 = x0 + 0.01 + wide * between(0.0, 1.0);
            let y = arc.point(0.5 * (over[0] + over[1])).y - between(-1e-3, 3e-3);
            let [full, guard] = along(&sheet(&arc, over, [x0, x1], y, k % 2 == 0));
            told[usize::from(!guard) + 2 * usize::from(!full)] += 1;
        }
        // both, full alone, guard alone, neither
        told
    }

    /// The guard finds each overlap the full check does under random trims of each kind, and refuses few beside them.
    #[test]
    fn the_guard_finds_what_the_full_check_does_under_random_trims() {
        for kind in [
            Arcs::Ellipse,
            Arcs::Parabola,
            Arcs::Hyperbola,
            Arcs::Spline,
            Arcs::Round,
        ] {
            let [both, full, guard, neither] = trims(kind, 60);
            assert_eq!(full, 0, "{kind:?}");
            // more are refused beside an arc that goes on round its tip
            let most = if matches!(kind, Arcs::Round) { 12 } else { 6 };
            assert!(
                both >= 10 && neither >= 10 && guard <= most,
                "{kind:?} {both} {guard} {neither}"
            );
        }
    }

    /// The guard pays for each use before it looks at it and hears the stop, on a face of many sides. One edge at the
    /// limit is told before any face is walked.
    #[test]
    fn the_guard_pays_for_the_uses_and_hears_the_stop() {
        let ring = |n: usize| -> Vec<[f64; 2]> {
            let bow = (1..n).map(|k| {
                let x = 1.0 - k as f64 / n as f64;
                [x, 1.0 + x * (1.0 - x)]
            });
            let start = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]];
            start.into_iter().chain(bow).chain([[0.0, 1.0]]).collect()
        };
        let costs = [32_usize, 128].map(|n| {
            let body = known(&prism(&ring(n)), X_EDGE, 2e-3);
            let ask = |looks: &mut Looks<'_>| too_loose(&body, looks.budget, looks.stop);
            let all = cost(ask, &None);
            let wide = known(&body, X_EDGE, 1.1e-2);
            let (made, used) = on(u64::MAX, &Stop::new(), |l| {
                too_loose(&wide, l.budget, l.stop)
            });
            assert!(made.unwrap().is_some());
            assert!(
                used <= 1 + (body.edges().count() as u64).div_ceil(64),
                "{used}"
            );
            all
        });
        assert!(costs[0] > 64 && costs[1] <= 5 * costs[0], "{costs:?}");
    }
}
