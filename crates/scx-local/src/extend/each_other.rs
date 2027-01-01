// Written for solidcorex. Apache-2.0.
//! [`extend_each_other`]: two faces of a sheet continued past their end edges at a corner they
//! share until they meet right across each other, each cut where it runs into the other and
//! the two sewn along the line they meet on (the pin's `kernel-solidcore::surface_extend::
//! each_other`, SolidCraft #31078).
//!
//! The pin's route, step for step:
//!
//! - Each face's sides at both ends of its picked edge must run on free: a side shared with a
//!   face whose outer boundary goes on past that end along a free edge, or one the face meets
//!   tangent across, is not built (that face would have to grow with it); a side that would
//!   run into a face round its end is refused, and one along an edge there is not built
//!   ([`scx_bodyq::past_corner`] at half a degree).
//! - The reaches tried go by the two faces' size (their vertices' box diagonal):
//!   `size x [1/16, 1/8, ..., 4]`, nearest first, each at most 1e6 mm. A reach a face can't be
//!   continued to ([`extend_sheet_to_cut`] refuses it) halves the gap back to the last reach that fell
//!   short, four times at most.
//! - At a reach, each face alone is continued past its edge as `how` says; the other face's
//!   continuation, continued naturally past its far side too, is the tool the first is cut by
//!   (the tool's face exactly as it is: the continuation imprinted by it, the piece holding the
//!   face kept, the steps of the pin's stop). Where the tool meets the face alone, they meet
//!   behind their end edges (refused); where the continuation is not met, or the kept piece
//!   still holds part of its far end, they don't meet right across each other (short: a
//!   farther reach may).
//! - Each cut face must cross no other face of the sheet: a neighbour off the edges they share
//!   (a meeting edge along a shared line edge is read exactly, one along a shared curved edge is
//!   proved within the zone of it all along; any other meeting, one not decided too, counts as a
//!   crossing), any other face anywhere.
//! - The faces joined to the two by edges are sewn with the cuts within ten times the zone; a
//!   part of the sheet apart from them is added back unsewn.
//! - The result must close the corner: as many faces as before, every two faces that met
//!   still meeting, no new meeting but the two's, and exactly one edge more between them, from
//!   the corner.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::Sets;
use scx_bodyq::{BodyqError, PastCorner, Tangency, past_corner, tangent_all_along};
use scx_boolean::{BooleanError, Imprint, imprint};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, Origins, VertexId,
};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_stitch::{Want, gather, sew_within};
use scx_surface::{Aim, GapError, Short, curve_curve_gap};

use super::{Continuation, Extended, Measure, extend_sheet_to_cut};
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::merge::pay;
use crate::remove::remove_faces;

/// The angle, radians, within which a side runs along a face's edge or two faces join smooth
/// (the pin's `smooth_edges::ANGLE`, half a degree).
pub(super) const STRAIGHT: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// The reaches tried, as multiples of the two faces' size, nearest first (the pin's
/// `MEET_REACHES`).
const MEET_REACHES: [f64; 7] = [0.0625, 0.125, 0.25, 0.5, 1.0, 2.0, 4.0];

/// How many times the reaches between a short one and one a face can't be continued to are
/// halved (the pin's `MEET_HALVINGS`).
const MEET_HALVINGS: usize = 4;

/// The farthest a face is continued, mm (the pin's `MAX_DISTANCE`).
const MAX_DISTANCE: f64 = 1e6;

/// The gap the cut faces are sewn within, in zones (the pin's `10 x tolerance`).
const SEW_ZONES: f64 = 10.0;

/// Why extending two faces at each other is refused.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum MeetRefusal {
    /// Other than two picks.
    TwoEdges,
    /// A picked edge is not on its face's outer loop.
    NotOnFace {
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
    },
    /// Both picks are on one face.
    OneFace(FaceId),
    /// The two edges share no end.
    NoCorner,
    /// The two faces already meet at the corner.
    AlreadyMeet(VertexId),
    /// Continued past `edge`, the face's side `side` would run on across a face next to it,
    /// which turns a re-entrant corner there or goes on past it.
    ReEntrant {
        /// The picked edge.
        edge: EdgeId,
        /// The side.
        side: EdgeId,
    },
    /// The other face's surface cuts into this face itself: the two meet behind their end
    /// edges, not past them.
    Behind(FaceId),
    /// The two don't meet within `within` mm past their end edges.
    Apart {
        /// The reach, mm.
        within: f64,
    },
    /// The other face's surface meets this face's continuation only in part: it doesn't run
    /// right across it.
    InPart(FaceId),
    /// The two don't meet right across each other within `within` mm, and can't be continued
    /// farther as the continuation asks (`farther` says why).
    Farther {
        /// The last reach that fell short, mm.
        within: f64,
        /// Why the next could not be built.
        farther: Box<LocalError>,
    },
    /// A continued face would cross this face of the sheet.
    Crosses(FaceId),
    /// The result has more faces than the sheet: a continued face came apart.
    MoreFaces,
    /// A continued face parts from a face it was sewn to.
    Parts,
    /// A continued face would be sewn to this face, which it did not meet before.
    SewnTo(FaceId),
    /// The two continuations don't close the corner: they meet along `new` new edges,
    /// `from_corner` of them from the corner, not one.
    NotClosed {
        /// The new edges between the two.
        new: usize,
        /// Those of them from the corner.
        from_corner: usize,
    },
    /// The faces are too large: the nearest reach is past 1e6 mm.
    TooLarge {
        /// The nearest reach, mm.
        reach: f64,
    },
}

/// What extending two faces at each other does not build yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeetUnsupported {
    /// The picked edge's side `side` is shared with a face whose edge `goes_on` goes on past
    /// that end along the sheet's boundary: that face would have to grow with it.
    GrowsWith {
        /// The picked edge.
        edge: EdgeId,
        /// The side.
        side: EdgeId,
        /// The neighbour's edge past the end.
        goes_on: EdgeId,
    },
    /// The face runs on tangent into the face next to it along `side`.
    Tangent {
        /// The picked edge.
        edge: EdgeId,
        /// The side.
        side: EdgeId,
    },
    /// The side would run on along an edge of a face next to it.
    Along {
        /// The picked edge.
        edge: EdgeId,
        /// The side.
        side: EdgeId,
    },
    /// `side` is the only side of the face next to it: nothing continues it there.
    OnlySide(EdgeId),
    /// The two faces are the sheet's only faces joined to them: there is no rest to sew the
    /// cuts into (the pin sews the two alone).
    NoRest,
}

/// Faces `picks[0].1` and `picks[1].1` of `sheet`, each continued past its edge
/// `picks[i].0` as `how` says, until the two meet right across each other at the corner the
/// two edges share (module docs). The two cut faces are each the face it was (a face of the
/// rest joined to them is kept; one apart from them comes back made from itself).
///
/// The work in the report is every step's.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`], [`LocalRefusal::NoEdge`], [`LocalRefusal::NoFace`] and
/// [`MeetRefusal`] for picks that cannot meet; [`MeetUnsupported`] for those not built yet;
/// an extension's own error where a single reach fails for that cause; a Boolean or stitch
/// error as it is ([`LocalError::Boolean`], [`LocalError::Stitch`]); [`LocalError::Stopped`].
pub fn extend_each_other(
    sheet: &Brep,
    picks: &[(EdgeId, FaceId)],
    how: Continuation,
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    if sheet.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let &[(e1, f1), (e2, f2)] = picks else {
        return Err(MeetRefusal::TwoEdges.into());
    };
    for (e, f) in [(e1, f1), (e2, f2)] {
        sheet.edge(e).ok_or(LocalRefusal::NoEdge(e))?;
        sheet.face(f).ok_or(LocalRefusal::NoFace(f))?;
    }
    if f1 == f2 {
        return Err(MeetRefusal::OneFace(f1).into());
    }
    let corner = shared_end(sheet, e1, e2).ok_or(MeetRefusal::NoCorner)?;
    if sheet
        .shared_edges(f1, f2)
        .into_iter()
        .filter_map(|e| sheet.edge(e))
        .any(|e| e.ends().contains(&corner))
    {
        return Err(MeetRefusal::AlreadyMeet(corner).into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    for (e, f) in [(e1, f1), (e2, f2)] {
        ends_run_free(sheet, e, f, cx)?;
    }
    let size = size_of(sheet, &[f1, f2]).max(1e-6);
    let mut m = Meet {
        sheet,
        picks: [(e1, f1), (e2, f2)],
        corner,
        how,
        alone: BTreeMap::new(),
        report: Report::empty(0),
    };
    let mut ladder = MEET_REACHES
        .into_iter()
        .map(|k| size * k)
        .filter(|d| *d <= MAX_DISTANCE);
    let mut short: Option<(f64, LocalError)> = None;
    let mut unbuilt: Option<(f64, LocalError)> = None;
    let mut halvings = 0;
    let mut next = ladder.next();
    while let Some(reach) = next {
        match m.met_at(reach, cx)? {
            Tried::Met(out) => return Ok(*out),
            Tried::Short(e) => short = Some((reach, e)),
            Tried::Unbuilt(e) => unbuilt = Some((reach, e)),
        }
        next = match (&short, &unbuilt) {
            (Some((lo, _)), Some((hi, _))) if halvings < MEET_HALVINGS => {
                halvings += 1;
                Some(0.5 * (lo + hi))
            }
            (_, Some(_)) => None,
            (_, None) => ladder.next(),
        };
    }
    Err(match (short, unbuilt) {
        (Some((within, _)), Some((_, e))) => MeetRefusal::Farther {
            within,
            farther: Box::new(e),
        }
        .into(),
        (Some((_, e)), None) | (None, Some((_, e))) => e,
        (None, None) => MeetRefusal::TooLarge {
            reach: size * MEET_REACHES[0],
        }
        .into(),
    })
}

/// What one try at a reach came to.
enum Tried {
    /// The two met and closed the corner.
    Met(Box<Done<Extended>>),
    /// They don't meet right across each other this far out.
    Short(LocalError),
    /// A face (or the surface it is cut by) can't be continued this far.
    Unbuilt(LocalError),
}

/// What a cut came to.
enum Met {
    Cut(Brep),
    Short(LocalError),
}

/// One call's state: the sheet, its picks and corner, each face alone (made once), the
/// report of every step taken.
struct Meet<'b> {
    sheet: &'b Brep,
    picks: [(EdgeId, FaceId); 2],
    corner: VertexId,
    how: Continuation,
    alone: BTreeMap<FaceId, Brep>,
    report: Report<Extended>,
}

impl Meet<'_> {
    /// Face `f` of the sheet alone, its ids kept.
    fn alone(&mut self, f: FaceId, cx: &mut Cx<'_>) -> Result<Brep, LocalError> {
        if let Some(b) = self.alone.get(&f) {
            return Ok(b.clone());
        }
        let others: Vec<FaceId> = self
            .sheet
            .faces()
            .map(scx_brep::Face::id)
            .filter(|g| *g != f)
            .collect();
        let b = if others.is_empty() {
            self.sheet.clone()
        } else {
            let r = remove_faces(self.sheet, &others, cx)?;
            self.add(r.done.report);
            r.done.body
        };
        self.alone.insert(f, b.clone());
        Ok(b)
    }

    fn add<C>(&mut self, r: Report<C>) {
        self.report
            .extend(Report::new(r.warnings, Vec::new(), r.raised, r.work));
    }

    /// `body` continued `reach` past `edge` as `how` says; `Err(Ok(e))` where the extension
    /// refuses or does not build it.
    fn continued(
        &mut self,
        body: &Brep,
        edge: EdgeId,
        reach: f64,
        how: Continuation,
        cx: &mut Cx<'_>,
    ) -> Result<Result<Brep, LocalError>, LocalError> {
        // a reach, cut back where the two meet: a limit on the edge's offset is none here
        let by = Length::from_mm(reach);
        match extend_sheet_to_cut(body, &[edge], by, how, Measure::AtMiddle, cx) {
            Ok(done) => {
                self.add(done.report);
                Ok(Ok(done.body))
            }
            Err(e @ (LocalError::Refused(_) | LocalError::Unsupported(_))) => Ok(Err(e)),
            Err(e) => Err(e),
        }
    }

    /// The pin's `met_at`.
    fn met_at(&mut self, reach: f64, cx: &mut Cx<'_>) -> Result<Tried, LocalError> {
        let [(e1, f1), (e2, f2)] = self.picks;
        let mut longs = Vec::with_capacity(2);
        let mut tools = Vec::with_capacity(2);
        for (e, f) in [(e1, f1), (e2, f2)] {
            let alone = self.alone(f, cx)?;
            let long = match self.continued(&alone, e, reach, self.how, cx)? {
                Ok(b) => b,
                Err(why) => return Ok(Tried::Unbuilt(why)),
            };
            let tool = match next_to(self.sheet, f, e)?
                .into_iter()
                .find(|(_, at)| *at != self.corner)
            {
                None => long.clone(),
                Some((far, _)) => {
                    match self.continued(&long, far, reach, Continuation::Natural, cx)? {
                        Ok(b) => b,
                        Err(why) => return Ok(Tried::Unbuilt(why)),
                    }
                }
            };
            longs.push(long);
            tools.push(tool);
        }
        let (Some(long1), Some(long2), Some(tool1), Some(tool2)) =
            (longs.first(), longs.get(1), tools.first(), tools.get(1))
        else {
            return Err(LocalDefect::Boundary.into());
        };
        let cut1 = match self.cut_where_met(f1, long1, tool2, reach, cx)? {
            Met::Cut(b) => b,
            Met::Short(e) => return Ok(Tried::Short(e)),
        };
        let cut2 = match self.cut_where_met(f2, long2, tool1, reach, cx)? {
            Met::Cut(b) => b,
            Met::Short(e) => return Ok(Tried::Short(e)),
        };
        self.crosses_nothing(f1, &cut1, f2, cx)?;
        self.crosses_nothing(f2, &cut2, f1, cx)?;
        let (out, changes) = self.sewn_at_corner([(f1, &cut1), (f2, &cut2)], cx)?;
        closes_corner(self.sheet, &out, &changes, [f1, f2], self.corner, cx)?;
        let report = core::mem::replace(&mut self.report, Report::empty(0));
        Ok(Tried::Met(Box::new(Done::new(out, changes, report))))
    }

    /// The pin's `cut_where_met`: `long` (face `f` continued) cut where it first runs into
    /// `tool`, keeping the piece face `f` lies in.
    ///
    /// The pin's stop keeps the pieces joined to the original face; `extend_sheet_to_cut` grows the
    /// face itself (one face, no seam at the old edge), so [`scx_boolean::stop::stop_extension`]
    /// would read every piece as the original's. The stop's steps are taken here instead:
    /// `long` imprinted by `tool`, the one piece holding the original face's vertices (those the
    /// extension leaves where they are) kept, refused where the tool cuts the original, short
    /// where the kept piece still holds a piece of the far end (the tool does not run right
    /// across it).
    fn cut_where_met(
        &mut self,
        f: FaceId,
        long: &Brep,
        tool: &Brep,
        reach: f64,
        cx: &mut Cx<'_>,
    ) -> Result<Met, LocalError> {
        let alone = self.alone(f, cx)?;
        let mut budget = cx.budget();
        if meeting(&alone, tool, &mut budget, cx)? {
            return Err(MeetRefusal::Behind(f).into());
        }
        let far: BTreeSet<EdgeId> = far_edges(long, &alone).into_iter().collect();
        let short = |cut: bool| -> LocalError {
            if cut {
                MeetRefusal::InPart(f).into()
            } else {
                MeetRefusal::Apart { within: reach }.into()
            }
        };
        let done = imprint(long, tool, Imprint::Edges, cx).map_err(boolean)?;
        if done.changes.is_empty() {
            return Ok(Met::Short(short(meeting(long, tool, &mut budget, cx)?)));
        }
        self.add(done.report);
        let (cut, changes) = (done.body, done.changes);
        let unmoved = |v: VertexId| {
            alone
                .vertex(v)
                .zip(cut.vertex(v))
                .is_some_and(|(a, b)| a.point() == b.point())
        };
        let kept: Vec<FaceId> = cut
            .faces()
            .filter(|g| {
                g.loops()
                    .flat_map(|lp| lp.uses().map(|u| u.start().id()).collect::<Vec<_>>())
                    .any(unmoved)
            })
            .map(scx_brep::Face::id)
            .collect();
        let [keep] = kept.as_slice() else {
            return Ok(Met::Short(short(meeting(long, tool, &mut budget, cx)?)));
        };
        let of_far = |e: EdgeId| match changes.edges.origins(e) {
            None => far.contains(&e),
            Some(o) => o
                .as_slice()
                .iter()
                .any(|x| matches!(x, Origin::Edge(g) if far.contains(g))),
        };
        let holds_far = cut.face(*keep).is_some_and(|g| {
            g.loops()
                .flat_map(|lp| lp.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
                .any(of_far)
        });
        if holds_far {
            return Ok(Met::Short(short(meeting(long, tool, &mut budget, cx)?)));
        }
        let off: Vec<FaceId> = cut
            .faces()
            .map(scx_brep::Face::id)
            .filter(|g| g != keep)
            .collect();
        if off.is_empty() {
            return Ok(Met::Cut(cut));
        }
        let r = remove_faces(&cut, &off, cx)?;
        self.add(r.done.report);
        Ok(Met::Cut(r.done.body))
    }

    /// The pin's `crosses_nothing`: refuses `piece` (face `f` cut) where it crosses another
    /// face of the sheet but `skip`.
    fn crosses_nothing(
        &mut self,
        f: FaceId,
        piece: &Brep,
        skip: FaceId,
        cx: &mut Cx<'_>,
    ) -> Result<(), LocalError> {
        let mut budget = cx.budget();
        let faces: Vec<FaceId> = self.sheet.faces().map(scx_brep::Face::id).collect();
        for h in faces {
            if h == f || h == skip {
                continue;
            }
            let other = self.alone(h, cx)?;
            let shared = self.sheet.shared_edges(f, h);
            let crosses = if shared.is_empty() {
                meeting(piece, &other, &mut budget, cx)?
            } else {
                meets_off_shared(self.sheet, piece, &other, &shared, &mut budget, cx)?
            };
            if crosses {
                return Err(MeetRefusal::Crosses(h).into());
            }
        }
        Ok(())
    }

    /// The pin's `sewn_at_corner`: the faces joined by edges to the two, less the two, sewn
    /// with the cuts; a part of the sheet apart from them added back unsewn. The result and
    /// its history over the sheet.
    fn sewn_at_corner(
        &mut self,
        cuts: [(FaceId, &Brep); 2],
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, Changes), LocalError> {
        let is_cut = |f: &FaceId| cuts.iter().any(|(c, _)| c == f);
        let groups = connected_faces(self.sheet);
        let (near, apart): (Vec<Vec<FaceId>>, Vec<Vec<FaceId>>) =
            groups.into_iter().partition(|g| g.iter().any(is_cut));
        let rest: BTreeSet<FaceId> = near.into_iter().flatten().filter(|f| !is_cut(f)).collect();
        if rest.is_empty() {
            return Err(MeetUnsupported::NoRest.into());
        }
        let off: Vec<FaceId> = self
            .sheet
            .faces()
            .map(scx_brep::Face::id)
            .filter(|g| !rest.contains(g))
            .collect();
        let near_rest = remove_faces(self.sheet, &off, cx)?.done;
        self.add(near_rest.report);
        let [(fa, ca), (fb, cb)] = cuts;
        let g = gather(&[&near_rest.body, ca, cb], cx).map_err(stitch)?;
        self.add(g.report);
        let from_cut = |k: u32| if k == 1 { fa } else { fb };
        let g_changes = retag(g.changes, |op, _| vec![Origin::Face(from_cut(op.raw()))]);
        let mut changes = near_rest.changes.then(g_changes, &g.body, |o| o);
        let gap = Length::from_mm(SEW_ZONES * cx.doc.resolution().zone().mm());
        let sewn = sew_within(&g.body, gap, Want::Sheets, cx).map_err(stitch)?;
        self.add(sewn.done.report);
        changes = changes.then(
            retag(sewn.done.changes, |_, e| vec![plain(e)]),
            &sewn.done.body,
            |o| o,
        );
        let mut out = sewn.done.body;
        let apart: Vec<FaceId> = apart.into_iter().flatten().collect();
        if !apart.is_empty() {
            let keep: BTreeSet<FaceId> = apart.iter().copied().collect();
            let off: Vec<FaceId> = self
                .sheet
                .faces()
                .map(scx_brep::Face::id)
                .filter(|g| !keep.contains(g))
                .collect();
            let part = remove_faces(self.sheet, &off, cx)?.done;
            self.add(part.report);
            let d = gather(&[&out, &part.body], cx).map_err(stitch)?;
            self.add(d.report);
            changes = changes.then(retag(d.changes, |_, e| vec![plain(e)]), &d.body, |o| o);
            out = d.body;
        }
        Ok((out, changes))
    }
}

/// A Boolean's error as the operation's.
fn boolean(e: BooleanError) -> LocalError {
    if e.kind() == ErrorKind::Cancelled {
        LocalError::Stopped
    } else {
        LocalError::Boolean(e)
    }
}

/// A stitch error as the operation's.
fn stitch(e: scx_stitch::StitchError) -> LocalError {
    if e.kind() == ErrorKind::Cancelled {
        LocalError::Stopped
    } else {
        LocalError::Stitch(e)
    }
}

/// An entity as the origin naming it in the body edited.
const fn plain(e: Entity) -> Origin {
    match e {
        Entity::Face(f) => Origin::Face(f),
        Entity::Edge(x) => Origin::Edge(x),
        Entity::Vertex(v) => Origin::Vertex(v),
        _ => Origin::Free,
    }
}

/// `c` with each origin naming another operand's entity replaced by what `of` says it stands
/// for in the sheet, and the operands' coincidences dropped: an edit of the body it edited.
fn retag(mut c: Changes, of: impl Fn(Operand, Entity) -> Vec<Origin>) -> Changes {
    c.map_operand_origins(of);
    c
}

/// The vertex edges `a` and `b` both end at, if any.
fn shared_end(body: &Brep, a: EdgeId, b: EdgeId) -> Option<VertexId> {
    let av = body.edge(a)?.ends();
    let bv = body.edge(b)?.ends();
    av.into_iter().find(|v| bv.contains(v))
}

/// The pin's `crosses_nothing_now`: refuses `out` (a sheet extended) where one of the faces
/// `free` (grown with a side run on free past a corner) crosses another face of it, or ends on
/// one: each face taken alone, a face it shares edges with read off those edges
/// ([`meets_off_shared`]), any other wherever they meet ([`meeting`]). One of the faces `cut`
/// (grown with a neighbour cut back at an inner corner) may not touch another face either, but
/// along the edges and at the corners they share ([`touches_off_shared`]). The search, the copies and
/// the intersections are paid from `budget`.
pub(super) fn crosses_nothing_now(
    out: &Brep,
    free: &BTreeSet<FaceId>,
    cut: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    if out.faces().len() < 2 {
        return Ok(());
    }
    let mut alone: BTreeMap<FaceId, Brep> = BTreeMap::new();
    for &f in free.union(cut) {
        take(&mut alone, out, f, budget, cx)?;
        let stop = cx.stop;
        let beside = Beside::of(out, f, &mut |units| pay(budget, stop, units))?;
        for (h, shared) in &beside.near {
            take(&mut alone, out, *h, budget, cx)?;
            let (Some(piece), Some(other)) = (alone.get(&f), alone.get(h)) else {
                return Err(LocalDefect::Boundary.into());
            };
            let crosses = if cut.contains(&f) {
                let corners = (&beside.corners, *h);
                touches_off_shared(out, (piece, other), corners, shared, budget, cx)?
            } else if shared.is_empty() {
                meeting(piece, other, budget, cx)?
            } else {
                meets_off_shared(out, piece, other, shared, budget, cx)?
            };
            if crosses {
                return Err(super::ExtendRefusal::CrossesFace(*h).into());
            }
        }
    }
    Ok(())
}

/// Puts face `f` of `out` taken alone into `alone`, once: a copy of the whole sheet less its other
/// faces, so charged the sheet's faces, edges and vertices, before any is read.
fn take(
    alone: &mut BTreeMap<FaceId, Brep>,
    out: &Brep,
    f: FaceId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    if alone.contains_key(&f) {
        return Ok(());
    }
    pay(budget, cx.stop, size(out))?;
    let ids = out.faces().map(scx_brep::Face::id);
    let others: Vec<FaceId> = ids.filter(|g| *g != f).collect();
    alone.insert(f, remove_faces(out, &others, cx)?.done.body);
    Ok(())
}

/// How many faces, edges and vertices `body` has.
fn size(body: &Brep) -> usize {
    body.faces().len() + body.edges().len() + body.vertices().len()
}

/// What a face of a sheet may touch: its corners, and the other faces whose boxes meet its own,
/// each with the edges the two share.
struct Beside {
    corners: BTreeSet<VertexId>,
    near: Vec<(FaceId, Vec<EdgeId>)>,
}

impl Beside {
    /// Face `f`'s of `out`. Its boundary is walked once, whatever the number of faces near it. Each
    /// use with its edge's fins, and each face, is charged to `pay` before it is read.
    fn of(
        out: &Brep,
        f: FaceId,
        pay: &mut dyn FnMut(usize) -> Result<(), LocalError>,
    ) -> Result<Self, LocalError> {
        let face = out.face(f).ok_or(LocalDefect::Boundary)?;
        let mut corners = BTreeSet::new();
        let mut shared: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
        for u in face.uses() {
            let edge = u.edge();
            pay(1 + edge.fins().len())?;
            corners.insert(u.start().id());
            for fin in edge.fins().filter(|x| x.face != f) {
                shared.entry(fin.face).or_default().insert(edge.id());
            }
        }
        // the box holds the face grown by its records and the resolution
        let reach = face.bounding_box();
        let mut near = Vec::new();
        for h in out.faces() {
            pay(1)?;
            if h.id() == f {
                continue;
            }
            if let (Some(a), Some(b)) = (reach, h.bounding_box())
                && a.are_disjoint(&b, 0.0)
            {
                continue;
            }
            let edges = shared.remove(&h.id()).unwrap_or_default();
            near.push((h.id(), edges.into_iter().collect()));
        }
        Ok(Self { corners, near })
    }
}

/// The faces of `body` in groups joined by edges, each ascending, the groups by their least.
fn connected_faces(body: &Brep) -> Vec<Vec<FaceId>> {
    let mut group: Sets<FaceId> = Sets::default();
    for e in body.edges() {
        let mut fs = e.fins().map(|x| x.face);
        let Some(first) = fs.next() else { continue };
        for other in fs {
            group.join(first, other);
        }
    }
    let mut out: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for f in body.faces().map(scx_brep::Face::id) {
        out.entry(group.root(f)).or_default().push(f);
    }
    out.into_values().collect()
}

/// The diagonal of the box of faces `faces`' vertices (the pin's `taken(..).size()`), 1 for
/// none or a point.
fn size_of(body: &Brep, faces: &[FaceId]) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for &f in faces {
        let Some(face) = body.face(f) else { continue };
        for lp in face.loops() {
            for u in lp.uses() {
                let p = u.start().point();
                for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                    if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                        *l = l.min(c);
                        *h = h.max(c);
                    }
                }
            }
        }
    }
    let d = lo
        .iter()
        .zip(hi)
        .map(|(l, h)| (h - l) * (h - l))
        .sum::<f64>()
        .sqrt();
    if d.is_finite() && d > 0.0 { d } else { 1.0 }
}

/// The uses of face `f`'s outer loop and where edge `e` is in it.
fn in_outer_loop(
    body: &Brep,
    f: FaceId,
    e: EdgeId,
) -> Result<(Vec<scx_brep::Use<'_>>, usize), LocalError> {
    let not_on = || MeetRefusal::NotOnFace { edge: e, face: f };
    let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
    let lp = face.loops().next().ok_or_else(not_on)?;
    let uses: Vec<scx_brep::Use<'_>> = lp.uses().collect();
    let i = uses
        .iter()
        .position(|u| u.edge().id() == e)
        .ok_or_else(not_on)?;
    Ok((uses, i))
}

/// The sides of face `f` next to its edge `e` round its outer loop, each with the vertex it
/// shares with `e` (the pin's `next_to`).
fn next_to(body: &Brep, f: FaceId, e: EdgeId) -> Result<Vec<(EdgeId, VertexId)>, LocalError> {
    let (uses, i) = in_outer_loop(body, f, e)?;
    let n = uses.len();
    let (Some(prev), Some(this), Some(next)) = (
        uses.get((i + n - 1) % n),
        uses.get(i),
        uses.get((i + 1) % n),
    ) else {
        return Ok(Vec::new());
    };
    let (from, to) = (this.start().id(), this.end().id());
    let mut out: Vec<(EdgeId, VertexId)> = Vec::with_capacity(2);
    for (u, v) in [(prev, from), (next, to)] {
        let s = u.edge().id();
        if s != e && !out.iter().any(|(x, _)| *x == s) {
            out.push((s, v));
        }
    }
    Ok(out)
}

/// The edge of face `g`'s outer loop that meets its side `side` at vertex `at` (the pin's
/// `continuing`).
fn continuing(body: &Brep, g: FaceId, side: EdgeId, at: VertexId) -> Result<EdgeId, LocalError> {
    let (uses, i) = in_outer_loop(body, g, side)?;
    let n = uses.len();
    let this = uses.get(i).ok_or(LocalDefect::Boundary)?;
    let k = if this.start().id() == at {
        (i + n - 1) % n
    } else if this.end().id() == at {
        (i + 1) % n
    } else {
        return Err(LocalDefect::Boundary.into());
    };
    match uses.get(k) {
        Some(u) if u.edge().id() != side => Ok(u.edge().id()),
        _ => Err(MeetUnsupported::OnlySide(side).into()),
    }
}

/// The pin's `ends_run_free`: refuses face `f` continued past its edge `e` where a side at
/// either end can't run on free there.
fn ends_run_free(body: &Brep, e: EdgeId, f: FaceId, cx: &mut Cx<'_>) -> Result<(), LocalError> {
    let mut budget = cx.budget();
    for (side, at) in next_to(body, f, e)? {
        let edge = body.edge(side).ok_or(LocalRefusal::NoEdge(side))?;
        if let Some(g) = edge.fins().map(|x| x.face).find(|g| *g != f) {
            let goes_on = continuing(body, g, side, at)?;
            let c = body.edge(goes_on).ok_or(LocalRefusal::NoEdge(goes_on))?;
            let uses: Vec<scx_brep::Use<'_>> = c.uses().collect();
            if let [only] = uses.as_slice()
                && only.lp().index() == 0
            {
                return Err(MeetUnsupported::GrowsWith {
                    edge: e,
                    side,
                    goes_on,
                }
                .into());
            }
            match tangent_all_along(body, side, STRAIGHT, &mut budget, cx.stop) {
                Ok(Tangency::Tangent { .. }) => {
                    return Err(MeetUnsupported::Tangent { edge: e, side }.into());
                }
                Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
                // Refuted, undecided, or not read: not taken as smooth, as the pin's.
                Ok(_) | Err(_) => {}
            }
        }
        match past_corner(body, side, f, at, STRAIGHT).map_err(LocalDefect::Corner)? {
            PastCorner::Leaves => {}
            PastCorner::Enters => return Err(MeetRefusal::ReEntrant { edge: e, side }.into()),
            PastCorner::Along => return Err(MeetUnsupported::Along { edge: e, side }.into()),
        }
    }
    Ok(())
}

/// The boundary edges of `long` with neither end on `original`: an end on it is a vertex
/// `original` has at the same point (the extension moves only the vertices it carries off).
fn far_edges(long: &Brep, original: &Brep) -> Vec<EdgeId> {
    let on = |v: VertexId| {
        let (Some(a), Some(b)) = (long.vertex(v), original.vertex(v)) else {
            return false;
        };
        a.point() == b.point()
    };
    long.edges()
        .filter(|e| e.fins().len() == 1 && matches!(e.shape(), EdgeShape::Curve { .. }))
        .filter(|e| !e.ends().into_iter().any(on))
        .map(scx_brep::Edge::id)
        .collect()
}

/// The meeting edges of `a` and `b` (scx's intersection), less those that are an edge of both
/// (where they are sewn already) or lie on a line edge of each (the pin's imprint each way
/// makes no new edge in either there): what the pin's imprint each way finds anew in either. The
/// intersection has what `budget` has left, and its work is taken off it.
fn meeting_edges(
    a: &Brep,
    b: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<(Curve, [f64; 2])>, LocalError> {
    let tol = cx.doc.resolution().zone().mm();
    let done = met_within(a, b, budget, cx)?;
    let (on_a, on_b) = (
        line_edges(a, a.edges().map(scx_brep::Edge::id)),
        line_edges(b, b.edges().map(scx_brep::Edge::id)),
    );
    let mut out = Vec::new();
    for e in done.body.edges() {
        let origins: Vec<Origin> = done
            .changes
            .edges
            .origins(e.id())
            .map_or_else(Vec::new, |o| o.iter().copied().collect());
        let of_a = origins.iter().any(|o| matches!(o, Origin::Edge(_)));
        let of_b = origins
            .iter()
            .any(|o| matches!(o, Origin::Operand(_, Entity::Edge(_))));
        if of_a && of_b {
            continue;
        }
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            if let Curve::Line(l) = curve {
                let ends = (l.point(interval.min()), l.point(interval.max()));
                if lies_on(ends, &on_a, tol) && lies_on(ends, &on_b, tol) {
                    continue;
                }
            }
            out.push((curve.clone(), [interval.min(), interval.max()]));
        }
    }
    Ok(out)
}

/// The intersection of `a` and `b` on what `budget` has left, its work taken off it.
fn met_within(
    a: &Brep,
    b: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, LocalError> {
    let done = cx
        .metered(budget, |cx| scx_boolean::intersect(a, b, cx))
        .map_err(boolean)?;
    budget
        .charge(done.report.work)
        .map_err(CurveError::Exhausted)?;
    Ok(done)
}

/// Whether `a` and `b` meet anywhere they are not sewn already ([`meeting_edges`]).
fn meeting(a: &Brep, b: &Brep, budget: &mut Budget, cx: &mut Cx<'_>) -> Result<bool, LocalError> {
    Ok(!meeting_edges(a, b, budget, cx)?.is_empty())
}

/// The pin's `meets_off_shared`: whether `piece` meets `other` (a face it is sewn to along
/// `sheet`'s edges `shared`) anywhere but along those edges. A meeting line segment with both
/// ends on one shared line edge lies on it (a segment is the hull of its ends); one on a curved
/// shared edge is proved to ([`along_one_of`]); any other meeting edge is a crossing. The pin
/// takes every curved one for a crossing, so it has no answer where two faces share a curved edge.
fn meets_off_shared(
    sheet: &Brep,
    piece: &Brep,
    other: &Brep,
    shared: &[EdgeId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let edges = meeting_edges(piece, other, budget, cx)?;
    any_off_shared(edges, sheet, shared, budget, cx)
}

/// Whether a face of `sheet` and its face `h`, given alone as `piece` and `other`, touch anywhere but
/// along their `shared` edges and at the corners both have, `corners` those of the first: a meeting
/// along an edge of each that is not one of those, or at a single point, counts, as one through
/// either does.
fn touches_off_shared(
    sheet: &Brep,
    (piece, other): (&Brep, &Brep),
    (corners, h): (&BTreeSet<VertexId>, FaceId),
    shared: &[EdgeId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let tol = cx.doc.resolution().zone().mm();
    let met = met_within(piece, other, budget, cx)?.body;
    let mut common: Vec<Point3> = Vec::new();
    for u in sheet.face(h).ok_or(LocalDefect::Boundary)?.uses() {
        pay(budget, cx.stop, 1)?;
        if corners.contains(&u.start().id()) {
            common.push(u.start().point());
        }
    }
    for v in met.shells().flat_map(scx_brep::Shell::lone_vertices) {
        pay(budget, cx.stop, 1 + common.len())?;
        if !common.iter().any(|q| q.distance(v.point()) <= tol) {
            return Ok(true);
        }
    }
    pay(budget, cx.stop, met.edges().len())?;
    let edges = met.edges().filter_map(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            Some((curve.clone(), [interval.min(), interval.max()]))
        }
        EdgeShape::Collapsed => None,
    });
    any_off_shared(edges.collect(), sheet, shared, budget, cx)
}

/// Whether one of the meeting `edges` does not lie along one of `sheet`'s edges `shared`.
fn any_off_shared(
    edges: Vec<(Curve, [f64; 2])>,
    sheet: &Brep,
    shared: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let tol = cx.doc.resolution().zone().mm();
    pay(budget, cx.stop, shared.len())?;
    let segments = line_edges(sheet, shared.iter().copied());
    for (curve, [t0, t1]) in edges {
        pay(budget, cx.stop, 1 + shared.len())?;
        if let Curve::Line(l) = &curve
            && lies_on((l.point(t0), l.point(t1)), &segments, tol)
        {
            continue;
        }
        if !along_one_of((&curve, [t0, t1]), sheet, shared, tol, budget, cx.stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `curve` over `[t0, t1]` is proved to lie within `tol` of one of `sheet`'s curved edges
/// `shared`, all along and within that edge's ends ([`curve_curve_gap`]), the searches charged to
/// `budget`. Undecided is no: the meeting is then a crossing.
fn along_one_of(
    (curve, [t0, t1]): (&Curve, [f64; 2]),
    sheet: &Brep,
    shared: &[EdgeId],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let Some(over) = Extent1d::new(t0, t1) else {
        return Ok(false);
    };
    for &e in shared {
        let edge = sheet.edge(e).ok_or(LocalDefect::Boundary)?;
        let EdgeShape::Curve {
            curve: along,
            interval,
        } = edge.shape()
        else {
            continue;
        };
        if matches!((curve, along), (Curve::Line(_), Curve::Line(_))) {
            continue;
        }
        let aim = Aim::Against(tol);
        match curve_curve_gap(curve, &over, along, interval, aim, budget, stop) {
            Ok(gap) if gap.upper() <= tol => return Ok(true),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(LocalError::Stopped),
            Err(GapError::Undecided {
                why: Short::Exhausted(x),
                ..
            }) => return Err(CurveError::Exhausted(x).into()),
            Ok(_) | Err(_) => {}
        }
    }
    Ok(false)
}

/// The line edges among `edges` of `body`, as their end points.
fn line_edges(body: &Brep, edges: impl Iterator<Item = EdgeId>) -> Vec<(Point3, Point3)> {
    edges
        .filter_map(|e| match body.edge(e)?.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(l),
                interval,
            } => Some((l.point(interval.min()), l.point(interval.max()))),
            _ => None,
        })
        .collect()
}

/// Whether the segment `p`-`q` lies on one of `segments`: both its ends within `tol` of it (a
/// segment is the hull of its ends).
fn lies_on((p, q): (Point3, Point3), segments: &[(Point3, Point3)], tol: f64) -> bool {
    segments
        .iter()
        .any(|(a, b)| to_segment(p, *a, *b) <= tol && to_segment(q, *a, *b) <= tol)
}

/// The distance from `p` to the segment `a`-`b`.
fn to_segment(p: Point3, a: Point3, b: Point3) -> f64 {
    p.distance(scx_num::line::nearest_on_segment(p, a, b).0)
}

/// The pin's `closes_corner`: refuses `out` (with `changes` over `sheet`) unless it closes the
/// corner.
fn closes_corner(
    sheet: &Brep,
    out: &Brep,
    changes: &Changes,
    faces: [FaceId; 2],
    corner: VertexId,
    cx: &Cx<'_>,
) -> Result<(), LocalError> {
    let mut now: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for g in out.faces() {
        let id = g.id();
        match changes.faces.origins(id).map(Origins::as_slice) {
            Some([Origin::Face(f)]) => {
                now.insert(*f, id);
            }
            None if sheet.face(id).is_some() => {
                now.insert(id, id);
            }
            Some(_) | None => {}
        }
    }
    if out.faces().len() != sheet.faces().len() || now.len() != sheet.faces().len() {
        return Err(MeetRefusal::MoreFaces.into());
    }
    let pair = |e: &scx_brep::Edge<'_>| -> Option<[FaceId; 2]> {
        let fs: Vec<FaceId> = e.fins().map(|x| x.face).collect();
        match fs.as_slice() {
            [a, b] => Some([*a, *b]),
            _ => None,
        }
    };
    for e in sheet.edges() {
        let Some([a, b]) = pair(&e) else { continue };
        let (Some(&a), Some(&b)) = (now.get(&a), now.get(&b)) else {
            continue;
        };
        if a != b && !out.share_an_edge(a, b) {
            return Err(MeetRefusal::Parts.into());
        }
    }
    let [f1, f2] = faces;
    let (Some(&a), Some(&b)) = (now.get(&f1), now.get(&f2)) else {
        return Err(MeetRefusal::MoreFaces.into());
    };
    let was: BTreeMap<FaceId, FaceId> = now.iter().map(|(f, i)| (*i, *f)).collect();
    for e in out.edges() {
        let Some([x, y]) = pair(&e) else { continue };
        let (Some(&fx), Some(&fy)) = (was.get(&x), was.get(&y)) else {
            continue;
        };
        let touches = faces.contains(&fx) || faces.contains(&fy);
        let the_two = [fx, fy].contains(&f1) && [fx, fy].contains(&f2);
        if fx != fy && touches && !the_two && !sheet.share_an_edge(fx, fy) {
            let other = if faces.contains(&fx) { fy } else { fx };
            return Err(MeetRefusal::SewnTo(other).into());
        }
    }
    let before = sheet.shared_edges(f1, f2).len();
    let v = sheet.vertex(corner).ok_or(LocalDefect::Boundary)?;
    let zone = cx.doc.resolution().zone().mm();
    let reach =
        |r: Option<&scx_num::cert::Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
    let at_corner = |e: &scx_brep::Edge<'_>| {
        e.ends()
            .into_iter()
            .filter_map(|w| out.vertex(w))
            .any(|w| w.point().distance(v.point()) <= reach(v.accuracy()).max(reach(w.accuracy())))
    };
    let joints: Vec<scx_brep::Edge<'_>> = out
        .shared_edges(a, b)
        .into_iter()
        .filter_map(|e| out.edge(e))
        .collect();
    let from_corner = joints.iter().filter(|e| at_corner(e)).count();
    if joints.len() != before + 1 || from_corner != 1 {
        return Err(MeetRefusal::NotClosed {
            new: joints.len().saturating_sub(before),
            from_corner,
        }
        .into());
    }
    Ok(())
}

impl scx_brep::Located for MeetRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotOnFace { edge, face } => [edge.loci(), face.loci()].concat(),
            Self::OneFace(c0)
            | Self::Behind(c0)
            | Self::InPart(c0)
            | Self::Crosses(c0)
            | Self::SewnTo(c0) => c0.loci(),
            Self::AlreadyMeet(c0) => c0.loci(),
            Self::ReEntrant { edge, side } => [edge.loci(), side.loci()].concat(),
            Self::Farther { farther, .. } => farther.loci(),
            Self::TwoEdges
            | Self::NoCorner
            | Self::Apart { .. }
            | Self::MoreFaces
            | Self::Parts
            | Self::NotClosed { .. }
            | Self::TooLarge { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for MeetUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::GrowsWith {
                edge,
                side,
                goes_on,
            } => [edge.loci(), side.loci(), goes_on.loci()].concat(),
            Self::Tangent { edge, side } | Self::Along { edge, side } => {
                [edge.loci(), side.loci()].concat()
            }
            Self::OnlySide(c0) => c0.loci(),
            Self::NoRest => Vec::new(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_curve::{Circle, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_planar::{Region, Segment};

    use super::*;

    /// The flat sheet of `outlines`, a face each.
    fn flats(outlines: &[Vec<[f64; 2]>]) -> Brep {
        let doc = scx_brep::Document::default();
        let p = |q: &[f64; 2]| Point2::new(q[0], q[1]);
        let regions: Vec<Region> = outlines
            .iter()
            .map(|o| {
                let n = o.len();
                let side = |i: usize| Segment::line(p(&o[i]), p(&o[(i + 1) % n]));
                Region::new((0..n).map(side).collect(), vec![], doc.resolution()).unwrap()
            })
            .collect();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        scx_make::sheet(&regions, &frame, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn square(x: f64, y: f64) -> Vec<[f64; 2]> {
        vec![[x, y], [x + 1.0, y], [x + 1.0, y + 1.0], [x, y + 1.0]]
    }

    /// A comb of `n` gaps 3 wide with a square in each, 1 clear of the comb: the squares' boxes meet
    /// the comb's, and no edge is shared.
    fn comb(n: usize) -> Brep {
        let mut outline = vec![[0.0, 0.0], [4.0 * n as f64 + 1.0, 0.0]];
        for x in (0..n).rev().map(|i| 4.0 * i as f64) {
            outline.extend([
                [x + 5.0, 9.0],
                [x + 4.0, 9.0],
                [x + 4.0, 1.0],
                [x + 1.0, 1.0],
            ]);
        }
        outline.extend([[1.0, 9.0], [0.0, 9.0]]);
        let squares = (0..n).map(|i| square(4.0 * i as f64 + 2.0, 4.0));
        flats(&core::iter::once(outline).chain(squares).collect::<Vec<_>>())
    }

    /// The search of the first face of `body`, of `uses` boundary edges, against the others costs
    /// `want`, and what its intersections with those `near` cost by themselves: with that grant it finds no crossing, with one less it runs out, and a stop at any of its
    /// payments ends it there.
    fn costs(body: &Brep, uses: usize, near: usize, want: usize) {
        let doc = scx_brep::Document::default();
        let first = body.faces().max_by_key(|f| f.uses().count()).unwrap();
        assert_eq!(first.uses().count(), uses);
        let cut = BTreeSet::from([first.id()]);
        let all = Beside::of(body, first.id(), &mut |_| Ok(())).unwrap();
        assert_eq!(all.near.len(), near);
        assert!(all.near.iter().all(|(_, shared)| shared.is_empty()));
        let alone = |f: FaceId| {
            let others: Vec<FaceId> = body
                .faces()
                .map(scx_brep::Face::id)
                .filter(|&g| g != f)
                .collect();
            let taken = remove_faces(body, &others, &mut PlainCx::new().cx(&doc));
            taken.unwrap().done.body
        };
        let piece = alone(first.id());
        let met = |h: FaceId| {
            let done = scx_boolean::intersect(&piece, &alone(h), &mut PlainCx::new().cx(&doc));
            usize::try_from(done.unwrap().report.work).unwrap()
        };
        let want = want + all.near.iter().map(|&(h, _)| met(h)).sum::<usize>();
        let run = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let settings = scx_brep::op::Settings::new();
            let mut scratch = scx_brep::op::Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &scx_brep::op::NoTrace);
            let got = crosses_nothing_now(body, &BTreeSet::new(), &cut, &mut budget, &mut cx);
            (got, budget.used())
        };
        let (got, used) = run(u64::MAX, &Stop::new());
        assert_eq!((got, used), (Ok(()), want as u64));
        assert_eq!(run(want as u64, &Stop::new()).0, Ok(()));
        for grant in [0, uses as u64, want as u64 / 2, want as u64 - 1] {
            let got = run(grant, &Stop::new()).0.unwrap_err();
            assert_eq!(got.kind(), ErrorKind::Exhausted, "{grant}: {got:?}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(run(u64::MAX, &stop), (Err(LocalError::Stopped), 0));

        // the search alone, stopped at its payment number `at`: it pays no more
        let steps = uses + body.faces().len();
        for at in [1, uses / 2, uses, uses + 1, steps - 1, steps] {
            let (stop, mut paid) = (Stop::new(), 0);
            let got = Beside::of(body, first.id(), &mut |_| {
                paid += 1;
                if paid == at {
                    stop.set();
                }
                stop.check().map_err(|_| LocalError::Stopped)
            });
            assert!(matches!(got, Err(LocalError::Stopped)), "{at}");
            assert_eq!(paid, at);
        }
    }

    /// Many faces far off: one copy of the sheet, one walk of the L's six edges and a look at each face.
    #[test]
    fn faces_far_off_cost_a_look_each() {
        for n in [16, 64] {
            let el = vec![
                [0.0, 0.0],
                [12.0, 0.0],
                [12.0, 5.0],
                [4.0, 5.0],
                [4.0, 12.0],
                [0.0, 12.0],
            ];
            let far = (0..n).map(|i| square(20.0 + 2.0 * i as f64, 0.0));
            let body = flats(&core::iter::once(el).chain(far).collect::<Vec<_>>());
            let whole = (1 + n) + 2 * (6 + 4 * n);
            costs(&body, 6, 0, whole + 2 * 6 + (1 + n));
        }
    }

    /// Many faces near a long boundary, none sharing an edge with it: the boundary is walked once, and
    /// each of them costs its copy of the sheet and its own four corners.
    #[test]
    fn faces_near_a_long_boundary_do_not_walk_it_again() {
        for n in [4, 16] {
            let uses = 4 * n + 4;
            let whole = (1 + n) + 2 * (uses + 4 * n);
            costs(
                &comb(n),
                uses,
                n,
                whole + 2 * uses + (1 + n) + n * (whole + 4),
            );
        }
    }

    /// A half disc of radius 10 in the world's x, y plane, y at least 0, and its arc.
    fn half_disc() -> (Brep, EdgeId) {
        let p = Point2::new;
        let doc = scx_brep::Document::default();
        let outline = vec![
            Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(-10.0, 0.0), Sense::Forward),
            Segment::line(p(-10.0, 0.0), p(10.0, 0.0)),
        ];
        let r = Region::new(outline, vec![], doc.resolution()).unwrap();
        let b = scx_make::sheet(&[r], &Frame::WORLD, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let arc = b
            .edges()
            .find(|e| {
                !matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            })
            .unwrap()
            .id();
        (b, arc)
    }

    /// Row `PF6811`, review 1222qS: a meeting curve is taken for a shared curved edge only where the
    /// whole of it lies within the zone of that one edge.
    #[test]
    fn a_meeting_curve_is_a_shared_edge_only_all_along() {
        let (b, arc) = half_disc();
        let all: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
        let stop = Stop::new();
        let along = |c: &Curve, over: [f64; 2], shared: &[EdgeId]| {
            let mut budget = Budget::new(1_000_000);
            along_one_of((c, over), &b, shared, 1e-5, &mut budget, &stop).unwrap()
        };
        let mm = Length::from_mm;
        let on: Curve = Circle::new(Frame::WORLD, mm(10.0), Sense::Forward)
            .unwrap()
            .into();
        assert!(along(&on, [0.5, 1.0], &[arc]), "a piece of the arc");
        assert!(
            along(&on, [0.5, 1.0], &all),
            "whichever of the shared it is"
        );
        assert!(!along(&on, [2.0, 4.0], &[arc]), "past the edge's end");
        // the chord between two of the arc's points, and a bow 1e-3 out between the same two
        let (p, q) = (on.point(0.5), on.point(1.0));
        let chord: Curve = Line::new(p, q - p).unwrap().into();
        assert!(!along(&chord, [0.0, 1.0], &[arc]), "its ends alone");
        let bow = |out: f64| -> Curve {
            let w = scx_num::fmath::cos(0.25);
            let m = on.point(0.75) - Point3::ORIGIN;
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let mid = Point3::ORIGIN + m * (1.0 / w + out);
            let pts = vec![p.to_array(), mid.to_array(), q.to_array()];
            NurbsCurve::new(knots, pts, Some(vec![1.0, w, 1.0]))
                .unwrap()
                .into()
        };
        assert!(
            along(&bow(0.0), [0.0, 1.0], &[arc]),
            "the arc as a NURBS curve"
        );
        assert!(
            !along(&bow(1e-3), [0.0, 1.0], &[arc]),
            "its interior outside"
        );
    }

    /// Row `PF6811`, review 1222qS: the searches of one check draw on one allowance. What one takes
    /// is enough for it, and is not enough for two.
    #[test]
    fn meeting_curves_searched_draw_on_one_allowance() {
        let (b, arc) = half_disc();
        let stop = Stop::new();
        // the arc as a NURBS curve, searched rather than known to be the same circle
        let on: Curve = Circle::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward)
            .unwrap()
            .into();
        let w = scx_num::fmath::cos(0.25);
        let mid = Point3::ORIGIN + (on.point(0.75) - Point3::ORIGIN) * (1.0 / w);
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = [on.point(0.5), mid, on.point(1.0)].map(Point3::to_array);
        let c: Curve = NurbsCurve::new(knots, points.to_vec(), Some(vec![1.0, w, 1.0]))
            .unwrap()
            .into();
        let ask =
            |budget: &mut Budget| along_one_of((&c, [0.0, 1.0]), &b, &[arc], 1e-5, budget, &stop);
        let mut free = Budget::unlimited();
        assert!(ask(&mut free).unwrap());
        let one = free.used();
        assert!(one > 0);
        let mut budget = Budget::new(2 * one - 1);
        assert!(ask(&mut budget).unwrap());
        assert!(
            matches!(
                ask(&mut budget),
                Err(LocalError::Defect(LocalDefect::Curve(
                    CurveError::Exhausted(_)
                )))
            ),
            "the second finds the allowance spent"
        );
    }
}
