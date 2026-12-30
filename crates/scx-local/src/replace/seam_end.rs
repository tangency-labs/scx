// Written for solidcorex. Apache-2.0.
//! A seam's end the move passes on its rim goes on to the edge the seam now ends at (row
//! `PF9303`, the pin's `periodic_boundary_end` and `reconstruct_periodic_boundaries`, #19714,
//! #22792, #38484).
//!
//! A cup with a notch in its rim, near the wall's seam. The wall is bounded there by the
//! rim's arc up to the notch, the notch's side and its floor. The seam ends on the rim, where
//! it cuts the rim's circle in two arcs. A wall moved in with the notch grown brings the
//! notch's corner past the seam: the short arc between them is gone, and the seam, coming up
//! the wall, meets the notch's floor. The other way round, a seam that ends on the floor ends
//! on the rim once the notch has shrunk past it.
//!
//! So too where the seam ended at a corner, the notch's side standing on it: the moved corner
//! leaves the seam, which ends on the notch's floor or on the rim. The seams of two faces may end
//! at one corner (two round bars joined at their ends); each is a cut of its own face and goes on
//! by itself.
//!
//! Where both its ends stood at corners that left it, neither says where the seam is in the face.
//! Each is looked for from between the two, a place that is not known to be on the face. So the
//! outline must be seen to leave the face there, both ways: each end is a simple crossing at which
//! the face lies on the side the line comes from ([`goes_out`]), and nothing else of the face's
//! boundaries may meet the line from the one to the other. Else neither end is known.
//!
//! And where a corner the seam did not end at passes it, between its ends: the outline now
//! crosses the seam before the old end, which stays behind as a plain place on its edge.
//!
//! A thread's groove in a bore (row `PF9743`) that starts on the bore's seam has all of them: with
//! a turn or more the wall has one seam below the groove and one above, on one line, and that
//! line crosses the groove's edges once a turn. Each seam ends at the first edge it crosses,
//! coming from the end that stays: up to there it lies in the face, so it is a cut of it whatever
//! the line meets beyond.
//!
//! A seam is a cut of the face's chart and bounds nothing, so its end is wherever it first
//! meets the face's outline. The rim's two arcs become one, from the corner that passed, and
//! the edge the seam meets is cut there. The seam's curve is not turned: it is the moved
//! surface's own.
//!
//! Decided before anything is built, from the moved curves and corners: which arcs have lost
//! their whole length to a corner that passed ([`Work::signed_runs`]), and where the seam's
//! curve, going the way the old seam ran from its other end, first meets the outline. Two
//! answers count:
//!
//! - a crossing inside an edge that comes before every other meeting: the edge goes across the
//!   line once, and the whole stretch of it that may meet the line ([`near`]) stands clear of
//!   the end that stays and of every stretch of the rest of the outline that may;
//! - else the one place it meets the rest of its outline at all. A notch's side that lies along
//!   the seam is one such place, from its floor's corner up.
//!
//! Both only where the face's other boundaries, the run round the end that stays and the other
//! loops, are known to be clear of the seam up to there ([`Read::clear`]): each stretch of them
//! that may meet the line ends behind the end that stays or begins past the latest place the
//! seam may end at, its record counted; but for an edge that comes to the very corner that stays
//! and, but for what the two are known to, does not meet the line ahead of it again. One that is not clear, or of which nothing can
//! be said, leaves the seam as it is. So does one ahead, where how far the edge the seam ends at
//! may be met is not known.
//!
//! A touch is neither: it may stand for two crossings on either side of it, so where the seam
//! leaves the face is not known. With no answer
//! nothing is changed and the arc is refused as before
//! ([`ReplaceRefusal::SeamPassed`](super::ReplaceRefusal)). So is every seam but a ruling (a
//! straight one): on a circle both ways round lead to the old end.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Absent, Brep, Draft, EdgeId, EdgeShape, EdgeUse, FaceId, SplitError, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Contact, CurveSurfaceHit};

use super::{GapCause, NewCurve, SIDES, SQUARE, SignedRuns, Work, absent, flip};
use crate::error::{LocalDefect, LocalError};

mod near;

use near::{Near, stretches};

/// Where a seam ends now.
#[derive(Clone, Copy)]
enum Onto {
    /// At a corner of the outline.
    Corner(VertexId),
    /// Inside an edge of the outline, at its curve's parameter.
    Edge(EdgeId, f64),
}

/// A meeting of a seam's line with its face's outline.
#[derive(Clone, Copy)]
struct Meet {
    /// How far along the line from the end that stays, in mm.
    d: f64,
    /// Where the seam can end there, if it can.
    onto: Option<Onto>,
    /// How far from there it may really be, for all that the meeting itself says: for a corner,
    /// its record and the line's tolerance. A place inside an edge may be farther ([`near`]).
    doubt: f64,
}

/// The line of a seam, ahead of the end that stays.
struct Ahead {
    line: Curve,
    /// Where the end that stays is.
    start: Point3,
    /// The same, enclosed: the point of the line itself, which `start` is rounded from.
    known: Point3<Ivl>,
    /// The way the seam runs from there, of length 1.
    along: Vec3,
}

impl Ahead {
    /// `line` from its parameter `from` on, the way `along`.
    fn new(line: Curve, from: f64, along: Vec3) -> Self {
        Self {
            start: line.point(from),
            known: line.point_over(Ivl::from(from)),
            along,
            line,
        }
    }

    /// Whether the line's points are far finer than `tol`, so that places on it may be told apart
    /// by their rounded points. Those of a line whose origin is very far off are not.
    fn is_fine(&self, tol: f64) -> bool {
        let Point3 { x, y, z } = self.known;
        [x, y, z].iter().all(|i| i.hi - i.lo <= 1e-3 * tol)
    }

    /// How far along `p` is, in mm.
    fn of(&self, p: Point3) -> f64 {
        (p - self.start).dot(self.along)
    }

    /// The line's point `d` mm along.
    fn at(&self, d: f64) -> Point3 {
        self.start + self.along * d
    }

    /// The meeting with a corner at `p`, known to `acc`, where it stands on the line past its
    /// start.
    fn corner(&self, (p, acc): (Point3, f64), onto: Option<Onto>, tol: f64) -> Option<Meet> {
        let d = self.of(p);
        let doubt = tol + acc.max(tol);
        (p.distance(self.at(d)) <= tol && d > tol).then_some(Meet { d, onto, doubt })
    }
}

/// An edge a seam's line is asked to meet, as it is after the move.
struct Asked<'a> {
    edge: EdgeId,
    run: (&'a Curve, &'a Extent1d),
    /// Its corners' places.
    ends: [Point3; 2],
    /// Whether a seam may end inside it: it moved.
    cut: bool,
}

/// What [`Work::meets_edge`] finds.
struct Found {
    at: Vec<Meet>,
    /// Whether the line only touches the edge somewhere.
    touch: bool,
}

/// The curve and run of `edge` after the move, its own where it has no new one.
fn run_of(
    edge: scx_brep::Edge<'_>,
    edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
) -> Option<(Curve, Extent1d)> {
    match (edges.get(&edge.id()), edge.shape()) {
        (Some(new), _) => Some(new.clone()),
        (None, EdgeShape::Curve { curve, interval }) => Some((curve.clone(), *interval)),
        (None, EdgeShape::Collapsed) => None,
    }
}

/// Another seam of the face, on the line of the one whose end is looked for.
struct Taken {
    /// From and to along the line, in mm, as its ends stand now.
    span: [f64; 2],
    /// The vertices it runs between, in the same order.
    ends: [VertexId; 2],
}

impl Taken {
    /// The seam between `ends`, enclosed along the line at `at`, in the same order; `on`, whether the
    /// second is farther along than the first. `None` where that is not known: where the enclosures
    /// overlap they do not order the vertices, and which of them is this seam's own start does decide.
    fn of(at: [Ivl; 2], [v, w]: [VertexId; 2], on: Option<bool>) -> Option<Self> {
        let whole = at[0].hull(at[1]);
        on.map(|on| Self {
            span: [whole.lo, whole.hi],
            ends: if on { [v, w] } else { [w, v] },
        })
    }
}

/// Whether the straight `own` runs on the way `along` from its parameter `run[0]` to `run[1]`; `None`
/// where they are one parameter, or its direction is not known to run either way.
fn runs_on(own: &Curve, run: [f64; 2], along: Vec3) -> Option<bool> {
    let Curve::Line(own) = own else {
        return None;
    };
    let way = own.direction().map(Ivl::from).dot(along.map(Ivl::from));
    let forward = match way {
        w if w.lo > 0.0 => true,
        w if w.hi < 0.0 => false,
        _ => return None,
    };
    let [from, to] = run;
    match from.partial_cmp(&to)? {
        core::cmp::Ordering::Less => Some(forward),
        core::cmp::Ordering::Greater => Some(!forward),
        core::cmp::Ordering::Equal => None,
    }
}

/// A stretch of an edge of the face that may meet the line, and where it comes from.
#[derive(Clone, Copy, Debug)]
struct Stretch {
    edge: EdgeId,
    /// Its span along the line has the edge's record in it.
    near: Near,
    /// Whether the edge ends in it at the very corner that stays, and leaves the line there
    /// ([`Near::leaves`]).
    leaves: bool,
}

impl Stretch {
    /// The stretch `near` of `edge`, which runs between `ends` and is known to `off`, on a face
    /// whose seam keeps its end at `start`, if it keeps one.
    fn of(
        edge: EdgeId,
        ends: [VertexId; 2],
        start: Option<VertexId>,
        mut near: Near,
        off: f64,
    ) -> Self {
        let [lo, hi] = near.span;
        near.span = [lo - off, hi + off];
        let [first, last] = ends.map(|v| Some(v) == start);
        let leaves = match [first && near.ends[0], last && near.ends[1]] {
            [true, false] => near.leaves[0],
            [false, true] => near.leaves[1],
            // round to the corner again, or not there at all
            _ => false,
        };
        Self { edge, near, leaves }
    }

    /// Whether it is no hindrance to a cut from the end that stays to `cut`, the earliest and
    /// the latest: it ends behind the start, begins past the latest, or leaves the very start
    /// before the earliest. With no `cut` known nothing is past it.
    fn clear_of(&self, cut: Option<[f64; 2]>, tol: f64) -> bool {
        let [lo, hi] = self.near.span;
        hi < -tol
            || cut.is_some_and(|c| lo > c[1])
            || (self.leaves && cut.is_none_or(|c| hi < c[0]))
    }
}

/// All that is read of a face to say where its seam ends, lengths in mm along the seam's line
/// from the end that stays.
struct Read<'a> {
    /// The end that stays; `None` where both ends are looked for, from a place between them that no
    /// edge is known to end at.
    start: Option<VertexId>,
    /// The line's meetings with the rest of the seam's outline, in order.
    met: &'a [Meet],
    /// Where the outline's straight edges run, by their ends.
    straight: &'a [[VertexId; 2]],
    /// The stretches of the rest of the outline that may meet the line, of each edge that could be
    /// read.
    rest: &'a [Stretch],
    /// Whether that is every edge of it.
    whole: bool,
    /// The stretches of the face's other boundaries; `None` where not all of them are known.
    others: Option<&'a [Stretch]>,
    /// The other seams on the line.
    taken: &'a [Taken],
    /// Whether the rest of the outline has one.
    seams: bool,
    tol: f64,
}

impl Read<'_> {
    /// Where the seam ends (module docs), and the latest it may be there, where that is known.
    fn end(&self) -> Option<(Onto, Option<f64>)> {
        let first = self.met.first()?;
        let onto = first.onto?;
        let least = [first.d - first.doubt, first.d + first.doubt];
        // the stretch of the edge met, whatever of the other edges could not be read
        let own = match onto {
            Onto::Edge(e, t) => self.rest.iter().find(|s| {
                let [from, to] = s.near.run;
                s.edge == e && from <= t && t <= to
            }),
            Onto::Corner(_) => None,
        };
        let cut = match (onto, own) {
            (Onto::Corner(_), _) => Some(least),
            (Onto::Edge(..), Some(s)) => {
                let [lo, hi] = s.near.span;
                Some([lo.min(least[0]), hi.max(least[1])])
            }
            // nothing says how far from the place found the edge may be met
            (Onto::Edge(..), None) => None,
        };
        let latest = cut.map(|c| c[1]);
        if !self.clear(cut, onto) {
            return None;
        }
        let alone = own.zip(cut).is_some_and(|(own, cut)| {
            own.near.once()
                && cut[0] > self.tol
                && self.whole
                && self
                    .rest
                    .iter()
                    .filter(|s| !core::ptr::eq(*s, own))
                    .all(|s| s.clear_of(Some(cut), self.tol))
        });
        if alone {
            return Some((onto, latest));
        }
        // from a place that is not known to be on the face one meeting says nothing
        self.start?;
        // no first exit is known: the outline met in one place only. Past a corner it may only go
        // on along the seam, corner to corner: a line that touches a corner and crosses farther on
        // need not end at the corner.
        let one = self.met.windows(2).all(|w| match w {
            [
                Meet {
                    onto: Some(Onto::Corner(a)),
                    ..
                },
                Meet {
                    onto: Some(Onto::Corner(b)),
                    ..
                },
            ] => self
                .straight
                .iter()
                .any(|e| e == &[*a, *b] || e == &[*b, *a]),
            _ => false,
        });
        (one && !self.seams).then_some((onto, latest))
    }

    /// Whether the face's other boundaries and its other seams on the line are known to leave the
    /// line free up to `cut`, where it ends at `onto`. Another seam is past it from a tolerance
    /// after the latest the cut may be, or from the very corner it ends at; and behind the start
    /// by as much, or up to the very end that stays. With no `cut` known none is past it.
    fn clear(&self, cut: Option<[f64; 2]>, onto: Onto) -> bool {
        let shared = |v: VertexId| matches!(onto, Onto::Corner(c) if c == v);
        self.others
            .is_some_and(|others| others.iter().all(|o| o.clear_of(cut, self.tol)))
            && self.taken.iter().all(|t| {
                let ([from, to], [v, w]) = (t.span, t.ends);
                cut.is_some_and(|c| from - self.tol > c[1] || (shared(v) && from >= c[0]))
                    || to + self.tol < 0.0
                    || (Some(w) == self.start && to <= self.tol)
            })
    }
}

/// The two ends of the stretch `run` of the straight `own`, enclosed, where the whole of it is
/// known to lie on `line` within `tol`: a straight stretch does where its ends do. Asked of the
/// stretch itself, so however `own` is parametrised, and of its enclosure: points of a line whose
/// origin is far off are rounded by more than they tell.
fn lies_on(line: &Curve, own: &Curve, run: [f64; 2], tol: f64) -> Option<[Point3<Ivl>; 2]> {
    let (Curve::Line(line), Curve::Line(own)) = (line, own) else {
        return None;
    };
    let (o, way) = (
        line.origin().map(Ivl::from),
        line.direction().map(Ivl::from),
    );
    let long = way.dot(way).sqrt();
    let ends = run.map(|t| own.point_over(Ivl::from(t)));
    let on = |p: &Point3<Ivl>| {
        let Vec3 { x, y, z } = (*p - o).cross(way);
        let off = (x.square() + y.square() + z.square()).sqrt();
        off.div_ulp(long).hi <= tol
    };
    ends.iter().all(on).then_some(ends)
}

/// The way the seam's line runs from its other end to this one, of length 1: `rate` is the line's own
/// way there. A line the move carried runs as the old one did, from the edge's first end to its last,
/// whichever way the move has turned it: `last`, whether this end is the last. Any other is told by
/// the way `ran` between the old ends. `None` where that is square to the line, to `tol`.
fn way_on(rate: Vec3, last: Option<bool>, ran: Vec3, tol: f64) -> Option<Vec3> {
    let long = rate.length();
    let towards = match last {
        Some(true) => long,
        Some(false) => -long,
        None => ran.dot(rate),
    };
    // nor does a rate that is not a number show a side
    if towards.is_nan() || towards.abs() <= tol * long {
        return None;
    }
    Some(rate * (towards.signum() / long))
}

/// Whether a line that runs `along` goes out of a face at an edge of it: the use runs the way `run`,
/// and the face, seen from the front, to which its `normal` points, lies on the left of it. Not
/// known within [`SQUARE`] of running along the edge.
fn goes_out(along: Vec3, normal: Vec3, run: Vec3) -> bool {
    let inwards = normal.cross(run);
    along.dot(inwards) < -SQUARE * inwards.length()
}

/// The seams both of whose ends a corner left, and the arcs whose two ends came to one place
/// (`met`): nothing is left of those to be in a seam's way.
///
/// # Errors
///
/// A spent budget (one unit an end) or a stop.
fn sorted(
    loose: &[Loose],
    met: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(BTreeSet<EdgeId>, BTreeSet<EdgeId>), LocalError> {
    let (mut lone, mut twice, mut void) = (BTreeSet::new(), BTreeSet::new(), BTreeSet::new());
    for l in loose {
        paid(budget, stop)?;
        match l.rim {
            Some(rim) if met.contains(&rim.gone) => {
                void.insert(rim.gone);
            }
            None if l.gap.is_some() && !lone.insert(l.seam) => {
                twice.insert(l.seam);
            }
            _ => {}
        }
    }
    Ok((twice, void))
}

/// Takes the arcs `void` out of `beside`, the edges beside a seam that keeps its end at `other`, and
/// gives the vertices that are at that end: a closed arc's other corner is there too.
///
/// # Errors
///
/// A spent budget (one unit an edge of `beside`, in `void` or not) or a stop.
fn at_start(
    body: &Brep,
    beside: &mut BTreeSet<EdgeId>,
    void: &BTreeSet<EdgeId>,
    other: VertexId,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<BTreeSet<VertexId>, LocalError> {
    let mut at = BTreeSet::from([other]);
    let mut left = BTreeSet::new();
    for &e in &*beside {
        paid(budget, stop)?;
        if !void.contains(&e) {
            left.insert(e);
            continue;
        }
        let ends = body.edge(e).ok_or_else(|| absent(e.into()))?.ends();
        if ends.contains(&other) {
            at.extend(ends);
        }
    }
    *beside = left;
    Ok(at)
}

/// One unit of work.
fn paid(budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    budget.charge(1).map_err(CurveError::Exhausted)?;
    Ok(())
}

/// One end of a seam that goes on along its face's outline (module docs).
pub(super) struct SeamEnd {
    face: FaceId,
    seam: EdgeId,
    /// The seam's end; it moves with the seam.
    end: VertexId,
    /// The rim it cut in two arcs; `None` where it ended at a corner, which stays.
    rim: Option<Rim>,
    onto: Onto,
}

impl SeamEnd {
    /// The arc that is gone, if one is.
    pub(super) fn gone(&self) -> Option<EdgeId> {
        self.rim.map(|r| r.gone)
    }
}

/// The two arcs in which a seam's end cuts a rim: `gone` has lost its length, and `stays` runs
/// from `corner`, the other end of `gone`.
#[derive(Clone, Copy)]
struct Rim {
    gone: EdgeId,
    stays: EdgeId,
    corner: VertexId,
}

impl Rim {
    /// Whether the two take an arc from one another.
    fn touches(&self, o: &Self) -> bool {
        o.stays == self.gone || o.gone == self.stays || o.stays == self.stays
    }
}

/// A seam's end that leaves the place it had in its face's outline.
struct Loose {
    face: FaceId,
    seam: EdgeId,
    end: VertexId,
    rim: Option<Rim>,
    /// The gap left where the seam meets nothing; `None` where the arc's own run says it
    /// ([`SignedRuns::refusal`](super::SignedRuns)).
    gap: Option<GapCause>,
}

/// The arc `gone` of `body`, one of the two in which the end of a straight seam cuts a rim: three
/// edges meet there, the seam and two arcs between the seam's face and one other.
fn lost(body: &Brep, gone: EdgeId) -> Option<(Loose, Rim)> {
    let arc = body.edge(gone)?;
    let of = |e: scx_brep::Edge<'_>| {
        let mut fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.sort_unstable();
        fs
    };
    let sides = of(arc);
    let ends = arc.ends();
    let mut found = None;
    for (end, corner) in [(ends[0], ends[1]), (ends[1], ends[0])] {
        let mut seam = None;
        let mut stays = None;
        let round: BTreeSet<EdgeId> = body.vertex(end)?.edges().map(scx_brep::Edge::id).collect();
        if round.len() != 3 || end == corner {
            continue;
        }
        for &e in round.iter().filter(|&&e| e != gone) {
            let fs = of(body.edge(e)?);
            match fs.as_slice() {
                [f, g] if f == g && sides.contains(f) => {
                    let ruled = matches!(body.edge(e)?.shape(), EdgeShape::Curve { curve, .. }
                        if matches!(curve, Curve::Line(_)));
                    seam = ruled.then_some((e, *f));
                }
                _ if fs == sides => stays = Some(e),
                _ => {}
            }
        }
        if let (Some((seam, face)), Some(stays)) = (seam, stays) {
            // an arc between two seams' ends has no corner that passed
            if found.is_some() {
                return None;
            }
            let rim = Rim {
                gone,
                stays,
                corner,
            };
            let loose = Loose {
                face,
                seam,
                end,
                rim: Some(rim),
                gap: None,
            };
            found = Some((loose, rim));
        }
    }
    found
}

/// Adds `l`, whose rim lost an arc, to `loose`, in place of what a corner that passed the seam
/// between its ends said of the same end. Both look for the seam's new end the same way, from the
/// end that stays. They differ in the old end alone: where both its arcs keep some length it is a
/// plain place on the outline still, and where one is gone it is off the outline, whatever shape
/// the notch has, and the two arcs must become one.
fn instead(loose: &mut Vec<Loose>, l: Loose) {
    loose.retain(|o| o.rim.is_some() || o.gap.is_some() || (o.seam, o.end) != (l.seam, l.end));
    loose.push(l);
}

/// `uses`, one round of a loop, parted at the end `end` of `seam`: the run from the use that
/// leaves it along the seam to the one that comes back, and the rest of the outline.
fn parted(
    uses: &[EdgeUse],
    seam: EdgeId,
    leaves: impl Fn(&EdgeUse) -> bool,
) -> Option<(Vec<EdgeUse>, Vec<EdgeUse>)> {
    let first = uses.iter().position(|u| u.edge == seam && leaves(u))?;
    let mut round: Vec<EdgeUse> = uses.iter().skip(first).cloned().collect();
    round.extend(uses.iter().take(first).cloned());
    let back = round.iter().position(|u| u.edge == seam && !leaves(u))?;
    let rest = round.split_off(back + 1);
    Some((round, rest))
}

/// What the replacement has worked out when the seams' ends are decided.
#[derive(Clone, Copy)]
pub(super) struct Moved<'a> {
    /// The arcs' new runs.
    pub(super) runs: &'a SignedRuns,
    /// The changed edges' new curves.
    pub(super) curves: &'a BTreeMap<EdgeId, NewCurve>,
    /// The vertices another change places.
    pub(super) decided: &'a BTreeSet<VertexId>,
    /// The box the new surfaces are met in.
    pub(super) corners: Option<&'a [Point3; 8]>,
}

/// The seams' ends their corners left ([`Work::left_corners`]).
pub(super) struct Left(Vec<Loose>);

impl Left {
    /// Whether `seam` is met only once its end is found.
    pub(super) fn holds(&self, seam: EdgeId) -> bool {
        self.0.iter().any(|l| l.seam == seam)
    }
}

impl Work<'_, '_> {
    /// The straight seams among `touched` whose end at a corner of their face's outline is left by the
    /// corner (module docs), each with that end: three faces or more place the corner, off
    /// the seam's moved curve.
    // perf: nothing but its edges' fins read for a seam that ends on a rim or on another
    // seam; else one foot on the seam's curve.
    pub(super) fn left_corners(
        &mut self,
        touched: &BTreeSet<EdgeId>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        decided: &BTreeSet<VertexId>,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<Left, LocalError> {
        let body = self.body;
        let mut out = Vec::new();
        for &seam in touched {
            let edge = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
            let mut fins = edge.fins().map(|f| f.face);
            let (Some(face), Some(other), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            let [v0, v1] = edge.ends();
            if face != other || v0 == v1 {
                continue;
            }
            // A rigid image keeps the seam's trimmed line. The divider
            // at its end can still move off that line during replacement.
            let line = match (curves.get(&seam), edge.shape()) {
                (Some(NewCurve::Seam(c) | NewCurve::Carried(c, _)), _) => c.clone(),
                (None, EdgeShape::Curve { curve, .. }) => curve.clone(),
                _ => continue,
            };
            if !matches!(line, Curve::Line(_)) {
                continue;
            }
            let carried = matches!(curves.get(&seam), Some(NewCurve::Carried(..)));
            let before = out.len();
            for end in [v0, v1] {
                let Some(&p) = vertices.get(&end).filter(|_| !decided.contains(&end)) else {
                    continue;
                };
                let at = body.vertex(end).ok_or_else(|| absent(end.into()))?;
                let mut beyond = BTreeSet::new();
                let mut sides = 0;
                for e in at.edges().filter(|e| e.id() != seam) {
                    let mut on = e.fins().map(|f| f.face);
                    match (on.next(), on.next(), on.next()) {
                        (Some(f), Some(g), None) if f != g => {
                            sides += usize::from(f == face || g == face);
                            beyond.extend([f, g]);
                        }
                        // the seam of another face bounds nothing here: it is a cut of its own face
                        (Some(f), Some(g), None) if f == g && f != face => {}
                        // another seam of this face, or an edge of a sheet, ends there too
                        _ => sides = usize::MAX / 2,
                    }
                }
                if sides != 2 || beyond.len() < 3 {
                    continue;
                }
                let inv = self.feet.invert(&line, p, None, self.budget, self.stop)?;
                let foot = inv.foot();
                if foot.distance > self.tol {
                    out.push(Loose {
                        face,
                        seam,
                        end,
                        rim: None,
                        gap: Some(GapCause::NoPoint { vertex: end }),
                    });
                }
            }
            // a corner that left its own seam says what becomes of that end
            if out.len() > before {
                continue;
            }
            if let Some(end) = self.passed_by(face, (seam, [v0, v1]), (&line, carried), vertices)? {
                out.push(Loose {
                    face,
                    seam,
                    end,
                    rim: None,
                    gap: None,
                });
            }
        }
        Ok(Left(out))
    }

    /// The end of the straight `seam` of `face` that is worth looking for anew: a corner of the
    /// outline on that end's side, on neither end, seems to have passed the seam's line between
    /// its two ends, its offsets from the line before and after more than a right angle apart.
    /// That proves neither that it passed nor on which way round: where the seam ends is
    /// [`Self::seam_meets`]' to say, which must find the outline crossed before the old end.
    /// `None` where no corner says so, or corners on both ends' sides do.
    // perf: two feet on lines for each moved corner of the outline.
    fn passed_by(
        &mut self,
        face: FaceId,
        (seam, ends): (EdgeId, [VertexId; 2]),
        (line, carried): (&Curve, bool),
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<Option<VertexId>, LocalError> {
        let body = self.body;
        let edge = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
        let EdgeShape::Curve { curve: old, .. } = edge.shape() else {
            return Ok(None);
        };
        let rec = body.face(face).ok_or_else(|| absent(face.into()))?.record();
        let mut run = [0.0; 2];
        for (t, v) in run.iter_mut().zip(ends) {
            let p = self.place(v, vertices)?;
            *t = self
                .feet
                .invert(line, p, None, self.budget, self.stop)?
                .foot()
                .at;
        }
        let run = [run[0].min(run[1]), run[0].max(run[1])];
        let mut claimed = None;
        for end in ends {
            let leaves = |u: &EdgeUse| (u.sense == Sense::Forward) == (ends[0] == end);
            let Some((_, rest)) = rec
                .loops
                .iter()
                .find_map(|lp| parted(&lp.uses, seam, leaves))
            else {
                return Ok(None);
            };
            let mut corners = BTreeSet::new();
            for u in &rest {
                corners.extend(
                    body.edge(u.edge)
                        .ok_or_else(|| absent(u.edge.into()))?
                        .ends(),
                );
            }
            let mut claims = false;
            for v in corners.into_iter().filter(|v| !ends.contains(v)) {
                let Some(&now) = vertices.get(&v) else {
                    continue;
                };
                let was = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                let a = self
                    .feet
                    .invert(old, was, None, self.budget, self.stop)?
                    .foot()
                    .at;
                let b = self
                    .feet
                    .invert(line, now, None, self.budget, self.stop)?
                    .foot()
                    .at;
                let (off, to) = (was - old.point(a), now - line.point(b));
                // a line the move carried has the move's turn in it
                let off = match &self.carry {
                    Some(carry) if carried => carry.map.apply_vec(off),
                    _ => off,
                };
                let apart = off.length() > self.tol && to.length() > self.tol;
                if apart && off.dot(to) < 0.0 && b > run[0] && b < run[1] {
                    claims = true;
                    break;
                }
            }
            if claims && claimed.replace(end).is_some() {
                return Ok(None);
            }
        }
        Ok(claimed)
    }

    /// The arcs among `touched` on a closed curve, between a seam's end and a corner
    /// ([`lost`]), whose two ends the move brings to one place: the corner has just reached
    /// the seam.
    // perf: one distance per open arc on a closed curve; the vertices' edges only where it is
    // within the zone.
    pub(super) fn met_arcs(
        &self,
        touched: &BTreeSet<EdgeId>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        decided: &BTreeSet<VertexId>,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<BTreeSet<EdgeId>, LocalError> {
        let mut out = BTreeSet::new();
        for &e in touched {
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            let [v0, v1] = edge.ends();
            let turns = matches!(edge.shape(), EdgeShape::Curve { curve, .. }
                if curve.domain().period().is_some());
            if v0 == v1 || decided.contains(&v0) || decided.contains(&v1) {
                continue;
            }
            // A transverse move can leave a bounded trace between the
            // divider and the seam. On the way back the section closes
            // again. Only take an unambiguous new periodic section here.
            if !turns
                && !matches!(curves.get(&e), Some(NewCurve::Pieces(ps, false))
                if matches!(ps.as_slice(), [piece] if piece.curve.domain().period().is_some()))
            {
                continue;
            }
            let apart = self
                .place(v0, vertices)?
                .distance(self.place(v1, vertices)?);
            if apart <= self.res.zone().mm() && lost(self.body, e).is_some() {
                out.insert(e);
            }
        }
        Ok(out)
    }

    /// The seams' ends that go on (module docs), with `vertices` and `edges` brought to them:
    /// each gone arc is taken out, and the seam and the arc that stays run to their new ends.
    /// An end in `decided` is another change's. A seam in `left` that meets nothing leaves the
    /// gap refused.
    // perf: nothing where no arc lost its length and no corner left its seam; else, per such
    // end, the seam's meetings with each edge of the outline.
    pub(super) fn seam_ends(
        &mut self,
        left: Left,
        met: &BTreeSet<EdgeId>,
        moved: &Moved<'_>,
        vertices: &mut BTreeMap<VertexId, Point3>,
        edges: &mut BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<Vec<SeamEnd>, LocalError> {
        let body = self.body;
        let &Moved {
            runs,
            curves,
            decided,
            corners,
        } = moved;
        let mut loose = left.0;
        let mut rims: Vec<Rim> = Vec::new();
        for (&gone, &(run, speed)) in &runs.open {
            if run * speed > self.tol {
                continue;
            }
            let Some((l, rim)) = lost(body, gone) else {
                continue;
            };
            let clash = rims.iter().any(|o| rim.touches(o));
            let stays = runs.open.get(&rim.stays).map_or(0.0, |r| r.0);
            if clash
                || decided.contains(&l.end)
                || decided.contains(&rim.corner)
                || (stays + run) * speed <= self.tol
            {
                continue;
            }
            rims.push(rim);
            instead(&mut loose, l);
        }
        for &gone in met {
            let vanishes = GapCause::EdgeVanishes { edge: gone };
            let turns = |w: &mut Self| -> Result<Option<Loose>, LocalError> {
                let Some((mut l, rim)) = lost(body, gone) else {
                    return Ok(None);
                };
                let Some((curve, _)) = edges.get(&rim.stays) else {
                    return Ok(None);
                };
                let Some(per) = curve.domain().period() else {
                    return Ok(None);
                };
                let [v0, v1] = body.edge(gone).ok_or_else(|| absent(gone.into()))?.ends();
                let mut now = [0.0; 2];
                for (t, v) in now.iter_mut().zip([v0, v1]) {
                    let p = w.place(v, vertices)?;
                    *t = w.feet.invert(curve, p, None, w.budget, w.stop)?.foot().at;
                }
                // its ends are one place: it has nothing left, or has grown to the whole turn
                let (run, _) = w.signed_run(gone, (curve, per), now)?;
                l.gap = Some(vanishes);
                Ok((run.abs() < 0.5 * per).then_some(l))
            };
            let clash = |l: &Loose| rims.iter().any(|o| l.rim.is_some_and(|r| r.touches(o)));
            let Some(l) = turns(self)?.filter(|l| !clash(l)) else {
                return Err(super::gap(self.around(gone)?, vanishes).into());
            };
            rims.extend(l.rim);
            instead(&mut loose, l);
        }
        let (twice, void) = sorted(&loose, met, self.budget, self.stop)?;
        // where each seam's ends are now, both of one seam together
        let mut now: BTreeMap<EdgeId, BTreeMap<VertexId, Point3>> = BTreeMap::new();
        let mut out: Vec<SeamEnd> = Vec::new();
        for l in loose {
            // an edge another seam already cuts holds no second cut
            let free = |onto: &Onto| {
                !matches!(onto, Onto::Edge(e, _)
                    if out.iter().any(|o| matches!(o.onto, Onto::Edge(x, _) if x == *e)))
            };
            let both = twice.contains(&l.seam);
            let met = self.seam_meets((&l, both), &void, curves, corners, vertices, edges)?;
            let Some(onto) = met.filter(free) else {
                let Some(cause) = l.gap else {
                    // a seam a corner passed keeps its end, and its loop is judged as it is
                    if l.rim.is_none() {
                        let seam = self.edge(l.seam, curves.get(&l.seam), vertices)?;
                        edges.insert(l.seam, seam);
                    }
                    continue;
                };
                return Err(super::gap(vec![l.face], cause).into());
            };
            let at = match onto {
                Onto::Corner(v) => self.place(v, vertices)?,
                Onto::Edge(e, t) => edges.get(&e).ok_or_else(|| absent(e.into()))?.0.point(t),
            };
            if let Some(rim) = l.rim {
                let mut rewired = vertices.clone();
                rewired.insert(l.end, self.place(rim.corner, vertices)?);
                let stays = self.edge(rim.stays, curves.get(&rim.stays), &rewired)?;
                edges.insert(rim.stays, stays);
                edges.remove(&rim.gone);
                vertices.insert(l.end, at);
            }
            let ends = now.entry(l.seam).or_default();
            ends.insert(l.end, at);
            // the other corner is off the line: the seam's run is met once both ends are found
            if !both || ends.len() == 2 {
                let mut placed = vertices.clone();
                placed.extend(ends.iter().map(|(v, p)| (*v, *p)));
                let seam = self.edge(l.seam, curves.get(&l.seam), &placed)?;
                edges.insert(l.seam, seam);
            }
            out.push(SeamEnd {
                face: l.face,
                seam: l.seam,
                end: l.end,
                rim: l.rim,
                onto,
            });
        }
        Ok(out)
    }

    /// Where vertex `v` stands: its new place, or its own.
    fn place(
        &self,
        v: VertexId,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<Point3, LocalError> {
        match vertices.get(&v) {
            Some(&p) => Ok(p),
            None => Ok(self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
        }
    }

    /// Where `l`'s straight seam ends now, going from the seam's other end the way the old seam
    /// ran ([`Read::end`]): the first crossing where it stands clear; else the one place it meets
    /// the rest of its face's outline, a corner, a place inside an edge, or the first corner of a
    /// stretch of the outline that lies along the seam, each corner joined to the next by a
    /// straight edge. `None` where it meets none, touches the outline anywhere, meets first an
    /// edge that did not move or, for all that is known, another boundary of the face, or meets
    /// first a corner and then the outline anywhere else; and for an end no corner left and no rim
    /// lost, where the outline is not met before that end. With `both` its ends left by corners it
    /// is looked for from between them, and refused unless the outline leaves the face there
    /// ([`Self::leaves_at`]). The arcs `void` have no length left.
    // perf: per end, the seam's line met with the surface beyond each edge of its outline, and
    // the enclosures of each edge of the face ([`stretches`]).
    fn seam_meets(
        &mut self,
        (l, both): (&Loose, bool),
        void: &BTreeSet<EdgeId>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: Option<&[Point3; 8]>,
        vertices: &BTreeMap<VertexId, Point3>,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<Option<Onto>, LocalError> {
        let body = self.body;
        let Some(corners) = corners else {
            return Ok(None);
        };
        let seam = body.edge(l.seam).ok_or_else(|| absent(l.seam.into()))?;
        let line = match (curves.get(&l.seam), seam.shape()) {
            (Some(NewCurve::Seam(c) | NewCurve::Carried(c, _)), _) => c.clone(),
            (None, EdgeShape::Curve { curve, .. }) => curve.clone(),
            _ => return Ok(None),
        };
        let [v0, v1] = seam.ends();
        if v0 == v1 || !matches!(line, Curve::Line(_)) {
            return Ok(None);
        }
        let other = if v0 == l.end { v1 } else { v0 };
        let stays = (!both).then_some(other);
        let from = {
            let mut foot = |v: VertexId| -> Result<f64, LocalError> {
                let p = self.place(v, vertices)?;
                let inv = self.feet.invert(&line, p, None, self.budget, self.stop)?;
                Ok(inv.foot().at)
            };
            let from = foot(other)?;
            if both {
                0.5 * (from + foot(l.end)?)
            } else {
                from
            }
        };
        // the way the seam runs from its other end to this one
        let old = |v: VertexId| body.vertex(v).ok_or_else(|| absent(v.into()));
        let ran = old(l.end)?.point() - old(other)?.point();
        let rate = line.jet::<1>(from, Approach::Above).d[0];
        let carried = matches!(curves.get(&l.seam), Some(NewCurve::Carried(..)));
        let last = carried.then_some(v1 == l.end);
        let Some(along) = way_on(rate, last, ran, self.tol) else {
            return Ok(None);
        };
        let ahead = Ahead::new(line, from, along);
        if !ahead.is_fine(self.tol) {
            return Ok(None);
        }
        let face = body.face(l.face).ok_or_else(|| absent(l.face.into()))?;
        let leaves = |u: &EdgeUse| (u.sense == Sense::Forward) == (v0 == l.end);
        let loops = &face.record().loops;
        let Some((at, (kept, rest))) = loops
            .iter()
            .enumerate()
            .find_map(|(i, lp)| Some((i, parted(&lp.uses, l.seam, leaves)?)))
        else {
            return Ok(None);
        };
        let gone = |e: EdgeId| l.rim.is_some_and(|r| r.gone == e);
        let whole_arc = |e: EdgeId| l.rim.is_some_and(|r| r.stays == e);
        let named = |v: VertexId| l.rim.filter(|_| v == l.end).map_or(v, |r| r.corner);
        let mut met: Vec<Meet> = Vec::new();
        // the stretches that may meet the line: of the rest of the outline, and whether every edge
        // of it could be read; of the face's other boundaries, while all of them could
        let mut near: Vec<Stretch> = Vec::new();
        let mut whole = true;
        let mut others: Option<Vec<Stretch>> = Some(Vec::new());
        let mut taken: Vec<Taken> = Vec::new();
        let mut seams = false;
        let mut round: BTreeMap<VertexId, usize> = BTreeMap::new();
        for u in rest.iter().filter(|u| !gone(u.edge)) {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            for v in edge.ends() {
                *round.entry(named(v)).or_default() += 1;
            }
        }
        let mut places = Vec::new();
        for (&v, &uses) in &round {
            let p = self.place(v, vertices)?;
            places.push(p);
            // a corner the outline passes twice says nothing of where the seam goes in
            let onto = (uses == 2).then_some(Onto::Corner(v));
            let known = body.vertex(v).ok_or_else(|| absent(v.into()))?.accuracy();
            let acc = known.map_or(0.0, |r| r.acc.length().mm());
            met.extend(ahead.corner((p, acc), onto, self.tol));
        }
        // the straight edges that bound the face, by their ends
        let mut straight: Vec<[VertexId; 2]> = Vec::new();
        for u in rest.iter().filter(|u| !gone(u.edge) && !whole_arc(u.edge)) {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            if edge.fins().all(|f| f.face == l.face) {
                // a second seam in the outline says nothing of where this one goes, but one on
                // this seam's own line: a groove of a turn or more leaves the wall one below it
                // and one above
                let Some(run) = self.on_line(&ahead, edge, curves, vertices, edges)? else {
                    return Ok(None);
                };
                taken.push(run);
                seams = true;
                continue;
            }
            let Some((curve, ivl)) = run_of(edge, edges) else {
                // a point of the outline: its corner is met or not, and how near it is is not read
                whole = false;
                continue;
            };
            if matches!(curve, Curve::Line(_)) {
                straight.push(edge.ends());
            }
            let ends = edge.ends().map(|v| self.place(named(v), vertices));
            let [a, b] = ends;
            let asked = Asked {
                edge: u.edge,
                run: (&curve, &ivl),
                ends: [a?, b?],
                cut: edges.contains_key(&u.edge),
            };
            let Some(found) = self.meets_edge(&ahead, l.face, &asked, &places, corners)? else {
                return Ok(None);
            };
            // where it only touches the outline, whether it left the face there is not known
            if found.touch {
                return Ok(None);
            }
            met.extend(found.at);
            let ends = edge.ends().map(named);
            match self.near(&ahead, (u.edge, ends, stays), (&curve, &ivl))? {
                Some(here) => near.extend(here),
                None => whole = false,
            }
        }
        // the rim's arc as it will be, a part of the outline too
        if let Some(rim) = l.rim {
            let mut rewired = vertices.clone();
            rewired.insert(l.end, self.place(rim.corner, vertices)?);
            let arc = match self.edge(rim.stays, curves.get(&rim.stays), &rewired) {
                Ok((curve, ivl)) => {
                    let arc = body.edge(rim.stays);
                    let ends = arc.ok_or_else(|| absent(rim.stays.into()))?.ends();
                    self.near(&ahead, (rim.stays, ends.map(named), stays), (&curve, &ivl))?
                }
                // refused, it leaves the rest unknown; a stop, a spent budget or a defect is the
                // answer
                Err(e) if e.refused() => None,
                Err(e) => return Err(e),
            };
            match arc {
                Some(arc) => near.extend(arc),
                None => whole = false,
            }
        }
        // the face's other boundaries: the run round the end that stays, and the other loops
        let mut beside: BTreeSet<EdgeId> = kept.iter().map(|u| u.edge).collect();
        for (_, lp) in loops.iter().enumerate().filter(|(i, _)| *i != at) {
            beside.extend(lp.uses.iter().map(|u| u.edge));
        }
        beside.remove(&l.seam);
        let start = at_start(
            body,
            &mut beside,
            void,
            other,
            (&mut *self.budget, self.stop),
        )?;
        for e in beside {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let seam = edge.fins().all(|f| f.face == l.face);
            if seam && let Some(run) = self.on_line(&ahead, edge, curves, vertices, edges)? {
                taken.push(run);
                continue;
            }
            let here = if matches!(edge.shape(), EdgeShape::Collapsed) {
                let ends = edge.ends();
                let at = body.vertex(ends[0]).ok_or_else(|| absent(ends[0].into()))?;
                let acc = at.accuracy().map_or(0.0, |r| r.acc.length().mm());
                let off = acc.max(self.tol);
                let p = self.place(ends[0], vertices)?;
                let d = ahead.of(p);
                let here = (p.distance(ahead.at(d)) <= self.tol + off).then(|| Stretch {
                    edge: e,
                    near: Near {
                        span: [d - off, d + off],
                        run: [0.0; 2],
                        across: false,
                        ends: [true; 2],
                        leaves: [false; 2],
                    },
                    leaves: Some(ends[0]) == stays,
                });
                Some(here.into_iter().collect())
            } else if seam && !edges.contains_key(&e) {
                // a seam whose end is not decided yet
                None
            } else if let Some((curve, ivl)) = run_of(edge, edges) {
                let ends = edge
                    .ends()
                    .map(|v| if start.contains(&v) { other } else { v });
                self.near(&ahead, (e, ends, stays), (&curve, &ivl))?
            } else {
                None
            };
            if let (Some(all), Some(here)) = (&mut others, here) {
                all.extend(here);
            } else {
                others = None;
            }
        }
        met.sort_by(|a, b| a.d.total_cmp(&b.d));
        let read = Read {
            start: stays,
            met: &met,
            straight: &straight,
            rest: &near,
            whole,
            others: others.as_deref(),
            taken: &taken,
            seams,
            tol: self.tol,
        };
        let Some((onto, latest)) = read.end() else {
            return Ok(None);
        };
        // from between two ends that are not known the outline must be seen to leave the face
        if both && !self.leaves_at(onto, &rest, (l.face, along), edges)? {
            return Ok(None);
        }
        // an end that is still a place on the outline is let go of only for one before it
        if l.rim.is_none() && l.gap.is_none() {
            let p = self.place(l.end, vertices)?;
            if latest.is_none_or(|d| d >= ahead.of(p) - self.tol) {
                return Ok(None);
            }
        }
        Ok(Some(onto))
    }

    /// Whether a line on `face` that runs `along` goes out of it where it meets its `outline`, inside
    /// one moved edge that bounds the face once ([`goes_out`]).
    fn leaves_at(
        &mut self,
        onto: Onto,
        outline: &[EdgeUse],
        (face, along): (FaceId, Vec3),
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<bool, LocalError> {
        let Onto::Edge(e, t) = onto else {
            return Ok(false);
        };
        let mut uses = outline.iter().filter(|u| u.edge == e);
        let (Some(u), None, Some((curve, _))) = (uses.next(), uses.next(), edges.get(&e)) else {
            return Ok(false);
        };
        let run = curve.jet::<1>(t, Approach::Above).d[0];
        let run = if u.sense == Sense::Forward { run } else { -run };
        let surface = self.surface_of(face)?.clone();
        let (uv, _) = self.foot(&surface, curve.point(t))?;
        let normal = surface.normal(uv, SIDES);
        Ok(normal.is_some_and(|n| goes_out(along, n.as_vec(), run)))
    }

    /// The stretches of the edge `e`, on its curve and run after the move, that may meet the
    /// line, for a seam that keeps its end at `start`; `None` where they cannot be told. What it stands for lies within its recorded accuracy of it, or the tolerance where
    /// that is more, and the line is read to the tolerance.
    fn near(
        &mut self,
        ahead: &Ahead,
        (e, ends, start): (EdgeId, [VertexId; 2], Option<VertexId>),
        (curve, ivl): (&Curve, &Extent1d),
    ) -> Result<Option<Vec<Stretch>>, LocalError> {
        let now = self.sampled.as_ref().and_then(|s| s.edges.get(&e));
        let was = self.body.edge(e).and_then(scx_brep::Edge::accuracy);
        let off = [now.map(|t| t.acc), was.map(|r| r.acc)]
            .into_iter()
            .flatten()
            .map(|a| a.length().mm())
            .fold(self.tol, f64::max);
        let allow = self.tol + off;
        let near = stretches(ahead, curve, ivl, allow, self.budget, self.stop)?;
        let of = |n: Near| Stretch::of(e, ends, start, n, off);
        Ok(near.map(|near| near.into_iter().map(of).collect()))
    }

    /// Where the seam `edge` lies along `ahead`'s line, both its ends as they
    /// are now within the tolerance of it ([`lies_on`]); `None` where it does not.
    fn on_line(
        &mut self,
        ahead: &Ahead,
        edge: scx_brep::Edge<'_>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        vertices: &BTreeMap<VertexId, Point3>,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<Option<Taken>, LocalError> {
        let (own, run) = match (edges.get(&edge.id()), curves.get(&edge.id()), edge.shape()) {
            (Some((c, ivl)), ..) => (c, Some([ivl.min(), ivl.max()])),
            (None, Some(NewCurve::Seam(c) | NewCurve::Carried(c, _)), _) => (c, None),
            (None, None, EdgeShape::Curve { curve, .. }) => (curve, None),
            _ => return Ok(None),
        };
        if !matches!(own, Curve::Line(_)) {
            return Ok(None);
        }
        let run = if let Some(run) = run {
            run
        } else {
            let mut run = [0.0; 2];
            for (t, v) in run.iter_mut().zip(edge.ends()) {
                let p = self.place(v, vertices)?;
                *t = self
                    .feet
                    .invert(own, p, None, self.budget, self.stop)?
                    .foot()
                    .at;
            }
            run
        };
        let Some(ends) = lies_on(&ahead.line, own, run, self.tol) else {
            return Ok(None);
        };
        let along = ahead.along.map(Ivl::from);
        let ends = ends.map(|p| (p - ahead.known).dot(along));
        Ok(Taken::of(ends, edge.ends(), runs_on(own, run, ahead.along)))
    }

    /// Where `ahead`'s line meets the edge `asked` of `face`, past its start and away from the
    /// corners `places`. `None` where the surface beyond is not met there, or the line lies on it
    /// other than beside the edge.
    fn meets_edge(
        &mut self,
        ahead: &Ahead,
        face: FaceId,
        asked: &Asked<'_>,
        places: &[Point3],
        corners: &[Point3; 8],
    ) -> Result<Option<Found>, LocalError> {
        let body = self.body;
        let edge = body
            .edge(asked.edge)
            .ok_or_else(|| absent(asked.edge.into()))?;
        let Some(beyond) = edge.fins().map(|f| f.face).find(|&f| f != face) else {
            return Ok(None);
        };
        let surface = self.surface_of(beyond)?.clone();
        let near = places.first().copied().unwrap_or(corners[0]);
        let Some(hits) = self.curve_hits(&ahead.line, &surface, near, corners)? else {
            return Ok(None);
        };
        let (curve, ivl) = asked.run;
        // where the seam lies on the face beyond, a straight edge as far from it at both ends is
        // along it, or beside it and never meets it; of another nothing is known
        let [a, b] = asked.ends.map(|p| p - ahead.at(ahead.of(p)));
        let beside = matches!(curve, Curve::Line(_)) && (a - b).length() <= self.tol;
        let mut found = Found {
            at: Vec::new(),
            touch: false,
        };
        for hit in hits {
            let CurveSurfaceHit::Point {
                t,
                point: p,
                contact,
                ..
            } = hit
            else {
                if beside {
                    continue;
                }
                return Ok(None);
            };
            let d = ahead.of(ahead.line.point(t));
            let touch = contact == Contact::Tangent;
            if d.abs() <= self.tol || places.iter().any(|q| q.distance(p) <= self.tol) {
                continue;
            }
            let inv = self.feet.invert(curve, p, None, self.budget, self.stop)?;
            let foot = inv.foot();
            if foot.distance > self.tol || !self.on_run(curve, ivl, foot.at) {
                continue;
            }
            if d < 0.0 {
                continue;
            }
            found.touch |= touch;
            let at = curve.domain().period().map_or(foot.at, |per| {
                ivl.min() + (foot.at - ivl.min()).rem_euclid(per)
            });
            let inside = asked.cut && at > ivl.min() && at < ivl.max();
            found.at.push(Meet {
                d,
                onto: inside.then_some(Onto::Edge(asked.edge, at)),
                doubt: 2.0 * self.tol,
            });
        }
        Ok(Some(found))
    }
}

/// Writes the seams' new ends into `draft`, whose edges have their new curves and whose gone
/// arcs are already out: the arc that stays ends at the corner, the edge the seam meets is cut
/// there, and the seam's run is put into the outline at its end.
///
/// The merges are paid for, a unit for each vertex and for each run of a crossing read there.
pub(super) fn build(
    draft: &mut Draft,
    ends: &[SeamEnd],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    for s in ends {
        if let Some(rim) = s.rim {
            flip::rewire(draft, s.end, rim.corner, Some(rim.stays))?;
        }
        let at = match s.onto {
            Onto::Corner(v) => {
                flip::rewire(draft, s.end, v, Some(s.seam))?;
                if s.rim.is_some() {
                    crate::merge::pairs(draft, &[(s.end, v)], budget, stop)?;
                }
                v
            }
            Onto::Edge(e, t) => {
                let (cut, piece) = draft.split_edge(e, t).map_err(|why| match why {
                    SplitError::Full(t) => LocalDefect::Full(t),
                    _ => LocalDefect::Absent(Absent { entity: e.into() }),
                })?;
                if s.rim.is_some() {
                    for x in [e, piece] {
                        flip::rewire(draft, cut, s.end, Some(x))?;
                    }
                    crate::merge::pairs(draft, &[(cut, s.end)], budget, stop)?;
                    s.end
                } else {
                    flip::rewire(draft, s.end, cut, Some(s.seam))?;
                    cut
                }
            }
        };
        let ends_of = |draft: &Draft, e: EdgeId| {
            let edge = draft.edge(e).ok_or_else(|| absent(e.into()))?;
            Ok::<_, LocalError>(edge.geometry().ends)
        };
        let forward = ends_of(draft, s.seam)?[0] == at;
        let rec = draft
            .face(s.face)
            .ok_or_else(|| absent(s.face.into()))?
            .record();
        let mut placed = None;
        for (i, lp) in rec.loops.iter().enumerate() {
            let leaves = |u: &EdgeUse| (u.sense == Sense::Forward) == forward;
            let Some((run, mut rest)) = parted(&lp.uses, s.seam, leaves) else {
                continue;
            };
            let mut after = None;
            for (j, u) in rest.iter().enumerate() {
                let [a, b] = ends_of(draft, u.edge)?;
                if at == if u.sense == Sense::Forward { b } else { a } {
                    after = Some(j + 1);
                }
            }
            let j = after.ok_or_else(|| absent(at.into()))?;
            rest.splice(j..j, run);
            placed = Some((i, rest));
            break;
        }
        let (i, uses) = placed.ok_or_else(|| absent(s.seam.into()))?;
        let rec = draft
            .face_mut(s.face)
            .ok_or_else(|| absent(s.face.into()))?;
        rec.loops
            .get_mut(i)
            .ok_or_else(|| absent(s.face.into()))?
            .uses = uses;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::*;

    /// The arcs of a body a seam's end cuts from a rim ([`lost`]).
    fn arcs(body: &Brep) -> usize {
        body.edges()
            .filter(|e| lost(body, e.id()).is_some())
            .count()
    }

    fn notched(ball: bool, up: f64) -> Brep {
        let (d, mut cx) = (Document::default(), PlainCx::new());
        let mm = Length::from_mm;
        let at = |o: [f64; 3], z: f64| {
            let o = Point3::new(o[0], o[1], o[2]);
            Frame::new(o, Vec3::new(0.0, 0.0, z), Vec3::X).unwrap()
        };
        let mut cut = |a: &Brep, b: &Brep| {
            boolean(a, b, BooleanOp::Subtract, &mut cx.cx(&d))
                .unwrap()
                .body
        };
        let mut own = PlainCx::new();
        let body = if ball {
            let whole = scx_make::sphere(&at([0.0; 3], up), mm(10.0), &mut own.cx(&d));
            let above = scx_make::cylinder(&at([0.0; 3], 1.0), mm(20.0), mm(20.0), &mut own.cx(&d));
            cut(&whole.unwrap().body, &above.unwrap().body)
        } else {
            let foot = [0.0, 0.0, if up > 0.0 { -20.0 } else { 0.0 }];
            scx_make::cylinder(&at(foot, up), mm(10.0), mm(20.0), &mut own.cx(&d))
                .unwrap()
                .body
        };
        let (sin, cos) = fmath::sin_cos(9.0_f64.to_radians());
        let foot = [10.0 * cos, 10.0 * sin, -5.0];
        let tool = scx_make::cylinder(&at(foot, 1.0), mm(1.2), mm(10.0), &mut own.cx(&d));
        cut(&body, &tool.unwrap().body)
    }

    /// Only a straight seam's end goes on: beside a notch, a cylinder's ruling cuts its rim in
    /// two arcs either of which can go, whichever way its curve runs. A ball's seam is a
    /// circle, whose two ways round both lead to the old end: it is left to the refusal.
    #[test]
    fn a_rim_is_given_up_only_to_a_straight_seam() {
        for up in [1.0, -1.0] {
            assert_eq!(arcs(&notched(false, up)), 2, "cylinder {up}");
            assert_eq!(arcs(&notched(true, up)), 0, "ball {up}");
        }
    }

    /// A line a rigid turn carried runs from the edge's first end to its last whatever the way the old
    /// ends lay: half a turn turns it back on the old seam, a quarter sets it square to it. A line
    /// that was not carried goes the way the old ends lay, and square to them no way.
    #[test]
    fn a_carried_seam_runs_from_its_first_end_to_its_last() {
        let ran = Vec3::Z * 17.0;
        for rate in [Vec3::Z * 3.0, -Vec3::Z * 3.0, Vec3::X * 0.5] {
            let unit = rate * (1.0 / rate.length());
            assert_eq!(way_on(rate, Some(true), ran, T), Some(unit));
            assert_eq!(way_on(rate, Some(false), -ran, T), Some(-unit));
        }
        assert_eq!(way_on(-Vec3::Z * 3.0, None, ran, T), Some(Vec3::Z));
        assert_eq!(way_on(Vec3::X, None, ran, T), None);
        assert_eq!(way_on(Vec3::Z * f64::NAN, None, ran, T), None);
    }

    /// On a face that looks along +z, with its outline counter-clockwise: at its right side, run
    /// upwards, a line going right leaves it and one going left comes in; at a hole's right side,
    /// run downwards, it is the other way round. Along the edge neither is known.
    #[test]
    fn a_line_leaves_a_face_on_the_right_of_its_outline() {
        let slant = Vec3::new(1.0, 5.0, 0.0);
        for (run, out) in [(Vec3::Y, true), (slant, true), (-Vec3::Y, false)] {
            assert_eq!(goes_out(Vec3::X, Vec3::Z, run), out, "{run:?}");
            assert_eq!(goes_out(-Vec3::X, Vec3::Z, run), !out, "{run:?}");
        }
        for along in [Vec3::X, -Vec3::X] {
            assert!(!goes_out(along, Vec3::Z, Vec3::new(1.0, 1e-4, 0.0)));
        }
    }

    /// With no end that stays the outline is clear only where nothing meets the line from the place
    /// it is looked at from: no edge is let off for a corner it ends at there, and a single place
    /// where the outline is met is no answer.
    #[test]
    fn between_two_lost_ends_nothing_is_let_off() {
        let lost = |change: &dyn Fn(&mut Seen)| {
            ends_at_6(|s| {
                s.start = false;
                s.others = Some(vec![over(s.edge, [-4.0, -3.0]), over(s.edge, [7.0, 8.0])]);
                change(s);
            })
        };
        assert!(lost(&|_| ()));
        // a hole or a notch over that place, one that begins there, and one before the exit
        for span in [[-1.0, 1.0], [-T, T], [0.0, 2.0], [2.0, 3.0]] {
            let edge = |s: &Seen| over(s.edge, span);
            assert!(!lost(&|s| s.others = Some(vec![edge(s)])), "{span:?}");
            assert!(!lost(&|s| s.rest.push(edge(s))), "{span:?}");
        }
        // another seam that ends there, let off where that end stays
        assert!(!lost(&|s| s.take([-5.0, 0.0], 1, 0)));
        assert!(ends_at_6(|s| s.take([-5.0, 0.0], 1, 0)));
        // met once, but an edge unread; or at a corner
        assert!(ends_at_6(|s| s.once().whole = false));
        assert!(!lost(&|s| s.once().whole = false));
        let corner = |s: &mut Seen| {
            let onto = Some(Onto::Corner(s.vs[1]));
            if let Some(m) = s.once().met.first_mut() {
                m.onto = onto;
            }
        };
        assert!(!lost(&corner));
    }

    /// Ten thousand closed arcs elsewhere cost a seam's end nothing: its own edges are asked, one
    /// unit each, whether among them or not. Sorting the ends costs one unit each. Both stop.
    #[test]
    fn closed_arcs_elsewhere_are_not_walked() {
        let body = notched(false, 1.0);
        let gone = body.edges().find(|e| lost(&body, e.id()).is_some());
        let gone = gone.unwrap();
        let [v, w] = gone.ends();
        let own: BTreeSet<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
        let mut void: BTreeSet<EdgeId> = (1_000_000..1_010_000).map(EdgeId::from_raw).collect();
        void.insert(gone.id());
        let units = own.len() as u64;
        let ask = |limit: u64, stop: &Stop| {
            let (mut beside, mut budget) = (own.clone(), Budget::new(limit));
            at_start(&body, &mut beside, &void, v, (&mut budget, stop)).map(|at| (at, beside))
        };
        let (at, beside) = ask(units, &Stop::new()).unwrap();
        assert_eq!(at, BTreeSet::from([v, w]));
        assert!(!beside.contains(&gone.id()) && beside.len() + 1 == own.len());
        assert_eq!(
            ask(units - 1, &Stop::new()).unwrap_err().kind(),
            ErrorKind::Exhausted
        );
        let stop = Stop::new();
        stop.set();
        assert!(matches!(ask(units, &stop), Err(LocalError::Stopped)));

        let loose = || lost(&body, gone.id()).unwrap().0;
        let many: Vec<Loose> = (0..1000).map(|_| loose()).collect();
        let sort = |limit, stop: &Stop| sorted(&many, &void, &mut Budget::new(limit), stop);
        let (twice, closed) = sort(1000, &Stop::new()).unwrap();
        assert!(twice.is_empty() && closed == BTreeSet::from([gone.id()]));
        assert_eq!(
            sort(999, &Stop::new()).unwrap_err().kind(),
            ErrorKind::Exhausted
        );
        assert!(matches!(sort(1000, &stop), Err(LocalError::Stopped)));
    }

    /// Two generators through one apex, 5e-6 apart at 1 from it and 5e-4 at 100: one line over the
    /// first stretch and two over the second, however fast either is run along.
    #[test]
    fn a_second_seam_is_on_the_line_by_its_own_run() {
        let gen_at = |off: f64, speed: f64| {
            let way = Vec3::new(off, 0.0, 1.0) * speed;
            Curve::Line(scx_curve::Line::new(Point3::ORIGIN, way).unwrap())
        };
        for fast in [1.0, -3.0, 250.0] {
            for own in [1.0, -7.0, 1e-3] {
                let line = gen_at(0.0, fast);
                let other = gen_at(5e-6, own);
                let on = |a: f64, b: f64| lies_on(&line, &other, [a / own, b / own], 1e-5);
                assert!(on(0.1, 1.0).is_some(), "{fast} {own}");
                assert!(on(1.0, 100.0).is_none(), "{fast} {own}");
                assert!(on(100.0, 1.0).is_none(), "{fast} {own}");
            }
        }
        // one 1.5 tolerances off, whose origin is so far away that its point reads as on the line
        let (a, x) = (
            fmath::powi(2.0, 43) + fmath::powi(2.0, -9),
            3.0 * fmath::powi(2.0, 36),
        );
        let far = Point3::new(x + fmath::powi(2.0, -14), 0.0, -a);
        let far = scx_curve::Line::new(far, Vec3::new(-3.0 / 128.0, 0.0, 1.0)).unwrap();
        assert_eq!(far.point(a), Point3::ORIGIN);
        assert!(lies_on(&gen_at(0.0, 1.0), &Curve::Line(far), [a, a], 1e-5).is_none());
        // nor is a seam read ahead of whose own points are so coarse
        assert!(!Ahead::new(Curve::Line(far), a, Vec3::Z).is_fine(1e-5));
        assert!(Ahead::new(gen_at(0.0, 1.0), 1e3, Vec3::Z).is_fine(1e-5));
    }

    const T: f64 = 1e-5;

    /// A stretch over `span` of an edge that crosses the line once.
    fn over(edge: EdgeId, span: [f64; 2]) -> Stretch {
        Stretch {
            edge,
            near: Near {
                span,
                run: span,
                across: true,
                ends: [false; 2],
                leaves: [false; 2],
            },
            leaves: false,
        }
    }

    /// What is read of a face whose seam crosses its outline at 6 first, the crossing known to
    /// 0.002, and again at 9: `change` makes the case, and the answer is whether the seam ends
    /// at 6.
    fn ends_at_6(change: impl FnOnce(&mut Seen)) -> bool {
        let body = notched(false, 1.0);
        let mut es = body.edges().map(scx_brep::Edge::id);
        let (a, b) = (es.next().unwrap(), es.next().unwrap());
        let vs: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
        let mut rim = over(b, [-T, T]);
        rim.leaves = true;
        let meet = |d: f64, e: EdgeId| Meet {
            d,
            onto: Some(Onto::Edge(e, d)),
            doubt: 2.0 * T,
        };
        let mut seen = Seen {
            start: true,
            vs: [vs[0], vs[1], vs[2]],
            edge: b,
            met: vec![meet(6.0, a), meet(9.0, b)],
            rest: vec![over(a, [5.998, 6.002]), over(b, [8.99, 9.01])],
            whole: true,
            // the rim at the end that stays, behind it, and past the exit
            others: Some(vec![rim, over(b, [-4.0, -3.0]), over(b, [7.0, 8.0])]),
            taken: Vec::new(),
            seams: false,
        };
        change(&mut seen);
        let read = Read {
            start: seen.start.then_some(seen.vs[0]),
            met: &seen.met,
            straight: &[],
            rest: &seen.rest,
            whole: seen.whole,
            others: seen.others.as_deref(),
            taken: &seen.taken,
            seams: seen.seams,
            tol: T,
        };
        read.end().is_some()
    }

    struct Seen {
        /// Whether one end stays.
        start: bool,
        /// The end that stays, and two more.
        vs: [VertexId; 3],
        /// Another edge than the one met at 6.
        edge: EdgeId,
        met: Vec<Meet>,
        rest: Vec<Stretch>,
        whole: bool,
        others: Option<Vec<Stretch>>,
        taken: Vec<Taken>,
        seams: bool,
    }

    impl Seen {
        /// The outline met at 6 alone.
        fn once(&mut self) -> &mut Self {
            self.met.truncate(1);
            self.rest.truncate(1);
            self
        }

        /// The edge met at 6 could not be read.
        fn unread(&mut self) {
            self.rest.remove(0);
            self.whole = false;
        }

        fn take(&mut self, span: [f64; 2], from: usize, to: usize) {
            self.taken.push(Taken {
                span,
                ends: [self.vs[from], self.vs[to]],
            });
        }
    }

    /// Two ends whose enclosures along the line overlap are ordered by the way the seam runs, not by
    /// their enclosures' lows, and the span holds both; a seam that runs neither way is not told.
    #[test]
    fn a_seam_s_ends_are_ordered_by_the_way_it_runs() {
        let body = notched(false, 1.0);
        let mut ids = body.vertices().map(scx_brep::Vertex::id);
        let vs = [ids.next().unwrap(), ids.next().unwrap()];
        let at = [Ivl::new(1.0, 1.5), Ivl::new(1.25, 1.375)];
        let line = |z: f64| {
            let to = Point3::new(1.0, 2.0, z);
            Curve::Line(scx_curve::Line::through(Point3::new(1.0, 2.0, 0.0), to).unwrap())
        };
        for (z, run, turned) in [
            (3.0, [0.25, 0.5], false),
            (3.0, [0.5, 0.25], true),
            (-3.0, [0.25, 0.5], true),
            (-3.0, [0.5, 0.25], false),
        ] {
            for (at, swapped) in [(at, false), ([at[1], at[0]], true)] {
                let on = runs_on(&line(z), run, Vec3::Z);
                let t = Taken::of(at, vs, on).unwrap();
                assert_eq!(t.span, [1.0, 1.5], "{z} {run:?} {swapped}");
                let want = if turned { [vs[1], vs[0]] } else { vs };
                assert_eq!(t.ends, want, "{z} {run:?} {swapped}");
            }
        }
        assert!(runs_on(&line(3.0), [0.5, 0.5], Vec3::Z).is_none());
        assert!(runs_on(&line(3.0), [0.25, 0.5], Vec3::X).is_none());
    }

    /// The first exit gives way to a stretch of the outline that may come before it, or lies over
    /// it, and to one of its own that does not simply cross; not to one farther on. With an edge
    /// of the outline unread it is taken where the outline is met but once.
    #[test]
    fn a_first_exit_stands_clear() {
        let set = |s: &mut Seen, i: usize, span: [f64; 2]| s.rest[i].near.span = span;
        assert!(ends_at_6(|_| ()));
        assert!(ends_at_6(|s| {
            s.once();
        }));
        assert!(!ends_at_6(|s| set(s, 1, [5.0, 5.1])));
        assert!(!ends_at_6(|s| set(s, 1, [6.0015, 9.0])));
        assert!(!ends_at_6(|s| set(s, 1, [-T, 3.0])));
        assert!(!ends_at_6(|s| set(s, 0, [5.998, 8.995])));
        assert!(!ends_at_6(|s| set(s, 0, [0.0, 6.002])));
        assert!(!ends_at_6(|s| s.rest[0].near.across = false));
        assert!(!ends_at_6(|s| s.whole = false));
        assert!(ends_at_6(|s| s.once().whole = false));
    }

    /// The face's other boundaries must be known to be clear, both for the first exit and for the
    /// one meeting: one not known, or that may lie before, leaves the seam alone. Only an edge
    /// that leaves the very end that stays may begin there.
    #[test]
    fn another_boundary_must_be_known_to_be_clear() {
        for once in [false, true] {
            let ends = |others: Option<(bool, [f64; 2])>| {
                ends_at_6(|s| {
                    if once {
                        s.once();
                    }
                    let edge = s.edge;
                    s.others = others.map(|(leaves, span)| {
                        let mut o = over(edge, span);
                        o.leaves = leaves;
                        vec![o]
                    });
                })
            };
            assert!(ends(Some((false, [6.003, 7.0]))), "{once}");
            assert!(!ends(None), "{once}");
            assert!(!ends(Some((false, [2.0, 3.0]))), "{once}");
            assert!(!ends(Some((false, [6.001, 7.0]))), "{once}");
            for leaves in [false, true] {
                assert!(ends(Some((leaves, [-3.0, -2.0 * T]))), "{once}");
                assert_eq!(ends(Some((leaves, [-3.0, 0.0]))), leaves, "{once}");
                assert_eq!(ends(Some((leaves, [-T, 16.0 * T]))), leaves, "{once}");
                assert!(!ends(Some((leaves, [-1.0, 6.0]))), "{once}");
            }
        }
    }

    /// Where the edge met could not be read, how far along the line it may be met is not known:
    /// nothing ahead of the start is past it. With nothing there the one meeting stands. Where it
    /// was read, its own stretch counts, whatever other edge was not.
    #[test]
    fn nothing_is_past_an_end_that_is_not_known() {
        let past = [6.0 + 10.0 * T, 8.0];
        let alone = |s: &mut Seen| {
            s.once();
            s.others.as_mut().unwrap().truncate(2);
        };
        assert!(ends_at_6(|s| {
            alone(s);
            s.unread();
        }));
        assert!(!ends_at_6(|s| {
            alone(s);
            s.unread();
            s.take(past, 1, 2);
        }));
        assert!(!ends_at_6(|s| {
            alone(s);
            s.unread();
            let o = over(s.edge, [7.0, 8.0]);
            s.others.as_mut().unwrap().push(o);
        }));
        assert!(ends_at_6(|s| {
            alone(s);
            s.unread();
            s.take([-3.0, 0.0], 1, 0);
        }));
        for (to, ends) in [(2.0, true), (24.5, false)] {
            for whole in [false, true] {
                let got = ends_at_6(|s| {
                    alone(s);
                    s.whole = whole;
                    s.rest[0].near.span = [6.0 - 2.0 * T, 6.0 + to * T];
                    s.take(past, 1, 2);
                });
                assert_eq!(got, ends, "{to} {whole}");
            }
        }
    }

    /// A slender window whose corners lie at (-1.9, -2), (3, 20) and (3, 200) tolerances across
    /// and along the seam: its sides may meet the line from behind the end that stays to well
    /// inside the cut, and do at 6.5 and 76.3. It holds the seam, beside the rim that ends at the
    /// very end that stays and does not.
    #[test]
    fn a_window_over_the_start_is_not_the_rim_there() {
        let body = notched(false, 1.0);
        let vs: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
        let edge = body.edges().next().unwrap().id();
        let up = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::Z).unwrap());
        let ahead = Ahead::new(up, 0.0, Vec3::Z);
        let read_on = |line: scx_curve::Line, [a, b]: [f64; 2], ends: [VertexId; 2]| {
            let (line, run) = (Curve::Line(line), Extent1d::new(a, b).unwrap());
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let near = stretches(&ahead, &line, &run, 2.0 * T, &mut budget, &stop);
            let of = |n: Near| Stretch::of(edge, ends, Some(vs[0]), n, T);
            near.unwrap().unwrap().into_iter().map(of).collect()
        };
        let read = |a: [f64; 2], b: [f64; 2], ends: [VertexId; 2]| -> Vec<Stretch> {
            let [a, b] = [a, b].map(|[x, z]| Point3::new(x * T, 0.0, z * T));
            read_on(scx_curve::Line::through(a, b).unwrap(), [0.0, 1.0], ends)
        };
        let corners = [[-1.9, -2.0], [3.0, 20.0], [3.0, 200.0]];
        let sides: [Vec<Stretch>; 3] =
            [(0, 1), (1, 2), (2, 0)].map(|(i, j)| read(corners[i], corners[j], [vs[1], vs[2]]));
        assert_eq!(sides.each_ref().map(Vec::len), [1, 0, 1]);
        for (side, hi) in [(0, 15.51), (2, 158.78)] {
            let span = sides[side][0].near.span;
            assert!((span[0] + 3.0 * T).abs() < 0.01 * T, "{span:?}");
            assert!((span[1] - (hi + 1.0) * T).abs() < 0.01 * T, "{span:?}");
        }
        let far = 1e5;
        let rim: [Vec<Stretch>; 2] = [
            read([0.0; 2], [far, 0.0], [vs[0], vs[1]]),
            read([-far, 0.0], [0.0; 2], [vs[2], vs[0]]),
        ];
        assert!(rim.iter().flatten().all(|s| s.leaves));
        // a rim that starts half a tolerance to one side of the line and goes to the other: it
        // crosses the line 20 tolerances up, whichever way it runs
        let astray = [
            read([0.5, 0.0], [-4.5, 200.0], [vs[0], vs[1]]),
            read([-4.5, 200.0], [0.5, 0.0], [vs[1], vs[0]]),
        ];
        for side in &astray {
            assert_eq!(side.len(), 1);
            let [lo, hi] = side[0].near.span;
            assert!((lo + T).abs() < 1e-12 && (hi - 101.0 * T).abs() < 1e-12);
            assert!(!side[0].leaves);
            assert!(!side[0].clear_of(Some([6.0, 6.0]), T));
            assert!(!side[0].clear_of(None, T));
            // alone, with no other boundary there
            for once in [false, true] {
                assert!(!ends_at_6(|s| {
                    if once {
                        s.once();
                    }
                    s.others = Some(side.clone());
                }));
            }
        }
        // the like of it 4.07 tolerances up, its origin beside the seam and 2^39 off
        let (a, long) = (
            fmath::powi(2.0, 39) + fmath::powi(2.0, -13),
            fmath::powi(2.0, -9),
        );
        let far_x = 3.0 * fmath::powi(2.0, 32) + fmath::powi(2.0, -18);
        for (x, z, from) in [(fmath::powi(2.0, -20), 0.0, 0.0), (far_x, -a, a)] {
            let line = |way: f64| {
                let way = Vec3::new(-3.0 / 128.0, 0.0, 1.0) * way;
                scx_curve::Line::new(Point3::new(x, 0.0, z), way).unwrap()
            };
            for side in [
                read_on(line(1.0), [from, from + long], [vs[0], vs[1]]),
                read_on(line(-1.0), [-from - long, -from], [vs[1], vs[0]]),
            ] {
                assert_eq!(side.len(), 1);
                assert!(!side[0].leaves);
                assert!(!side[0].clear_of(Some([6.0, 6.0]), T));
                assert!(!side[0].clear_of(None, T));
            }
        }
        for once in [false, true] {
            for (held, sides) in [
                (false, &[][..]),
                (true, &sides[..1]),
                (true, &sides[2..]),
                (true, &astray[..1]),
                (true, &astray[1..]),
            ] {
                let ends = ends_at_6(|s| {
                    if once {
                        s.once();
                    }
                    s.others = Some(rim.iter().chain(sides).flatten().copied().collect());
                });
                assert_eq!(ends, !held, "{once}");
            }
        }
    }

    /// Another seam on the line is past the cut only from after the latest place the cut may end,
    /// and behind the start only up to it: closer, where the two share that very vertex.
    #[test]
    fn another_seam_must_not_lie_on_the_cut() {
        for once in [false, true] {
            let ends = |span: [f64; 2], from: usize, to: usize| {
                ends_at_6(|s| {
                    if once {
                        s.once();
                    }
                    s.take(span, from, to);
                })
            };
            assert!(!ends([5.999, 8.0], 1, 2), "{once}");
            assert!(!ends([6.002, 8.0], 1, 2), "{once}");
            assert!(ends([6.0021, 8.0], 1, 2), "{once}");
            assert!(!ends([-3.0, 0.0], 1, 2), "{once}");
            assert!(ends([-3.0, 0.0], 1, 0), "{once}");
            assert!(!ends([0.0, 3.0], 0, 1), "{once}");
        }
        // from the corner the seam ends at
        let corner = |from: usize| {
            ends_at_6(|s| {
                s.once();
                s.others.as_mut().unwrap().truncate(1);
                s.met[0].onto = Some(Onto::Corner(s.vs[1]));
                s.take([6.0, 8.0], from, 2);
            })
        };
        assert!(corner(1) && !corner(0));
    }
}
