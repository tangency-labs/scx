// Written for solidcorex. Apache-2.0.
//! The editable body (01 §2.3): every write goes through a [`Draft`], and
//! [`Draft::finish`] checks it and gives back an immutable [`Brep`].
//!
//! A draft made by [`Brep::edit`] shares every table with its body until it writes one;
//! [`Brep::into_draft`] writes in place where the body held the only reference.
//!
//! The cell rules (01 §3.2, research 63 §6.9) live here: the mutable accessors are the only
//! way to write a record, and each resets what the write could make stale. A record's cells
//! read that record alone, so [`Draft::face_mut`] and [`Draft::edge_mut`] reset the cells
//! of the record they hand out and nothing else, `add_face` and `add_edge` reset the
//! incoming record's, and an adjacency or vertex write resets none. A draft has no body
//! cells; `finish` starts the body's empty, seeded with the boxes of the body it was made
//! from where the edit left them standing.
//!
//! A draft made from a finished body also notes, at each first write to a record that body
//! had, which check instances read it, so `finish` checks only those and the records the
//! draft made (research 63 §6.14).

mod curve_join;
mod heal;
mod lumps;
mod open;
mod radial;
mod reverse;
mod rounding;
mod split;
mod transform;
mod unsplit;

pub(crate) use heal::{joined_bound, joined_geom, larger};

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_surface::Surface;

use crate::body::{BodyCells, Seed};
use crate::brep::Brep;
use crate::cells::FaceCells;
use crate::changes::{Changes, LineageError, Log, Operand, Origin, Tracked, heard};
use crate::check;
use crate::document::Document;
use crate::error::{Absent, TableFull};
use crate::finish::{FinishCause, Unfinished};
use crate::id::{EdgeId, Entity, EntityKind, FaceId, RegionId, ShellId, VertexId};
use crate::line_piece::LinePiece;
use crate::op::Removed;
use crate::paying::{Purse, READ_PER_UNIT, net};
use crate::record::{
    CrossingRuns, EdgeAdj, EdgeGeom, EdgeShape, FaceRecord, Fin, MadeOver, RegionRecord,
    ShellRecord, UseGeom, VertexRecord,
};
use crate::tables::{Along, Tables, surfaces_at};
use crate::touched::Touched;
use crate::view::{At, Drafting, Edge, Face, Region, Shell, Vertex};

pub use heal::{EdgeJoin, FaceMerge, Healed, Left, Refusal, Why};
pub use open::{JoinedRegions, OpenError, Voids};
pub(crate) use radial::TIED;
pub use radial::{Coincident, FinOrderError, RadialOrder};
pub use reverse::ReverseError;
pub use split::SplitError;
pub use transform::TransformError;

/// A body being edited.
#[derive(Debug, Clone)]
pub struct Draft {
    t: Tables,
    /// Edges whose curve is not yet attached (63 A10): their stored shape is a placeholder
    /// no view shows.
    pending: BTreeSet<EdgeId>,
    /// What the edit has done, for [`Changes`].
    log: Log,
    /// What the draft touched of the body it was made from, for `finish`.
    touched: Touched,
}

/// Notes the proof `owed` by a check that passed ([`Tables::note`]).
fn note_owed(t: &mut Tables, owed: Option<Owed>) {
    if let Some(owed) = owed {
        t.note(Basis::Sampled { owed });
    }
}

/// How a finish settles the sides of the closed shells.
#[derive(Debug, Clone, Copy)]
enum Sides {
    /// By the orientation check.
    Checked,
    /// Taken from the bodies the draft was made of, unchecked; `held` where every one of
    /// them had its sides hold.
    Carried { held: bool },
}

impl Sides {
    /// Whether the finished body's sides hold, for its next edit.
    const fn hold(self) -> bool {
        match self {
            Self::Checked => true,
            Self::Carried { held } => held,
        }
    }
}

impl Default for Draft {
    fn default() -> Self {
        Self::new()
    }
}

/// What a finish reads once the checks have passed, before it writes any of it: a draft whose budget
/// or stop ends here is still whole.
struct After {
    /// Whether the edit left a feature's bound behind ([`outgrown`]).
    outgrown: bool,
    changes: Changes,
    /// The boxes the written faces and their pieces keep ([`made::kept`]).
    made: BTreeMap<FaceId, Arc<MadeOver>>,
    /// The contacts as [`settled`] found them, where there are any.
    along: Option<Vec<Along>>,
}

/// The passes the history makes over the tables and its own entries for the three kinds together: each
/// kind's origins, new entities, merges and pieces, and the touches of the kept ones.
const HISTORY_PASSES: usize = 8;

/// The points a compare of an edge's shape with another reads, at least one.
fn poles(edge: &EdgeGeom) -> usize {
    match &edge.shape {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => 1 + n.points().len(),
        _ => 1,
    }
}

/// The points and knots a compare of a use's image with another reads, at least one.
fn drawn(u: &UseGeom) -> usize {
    match u {
        UseGeom::Pcurve { curve, .. } => 1 + crate::boundary::poles(curve),
        UseGeom::Point(_) => 1,
    }
}

/// What the faces an edit wrote held before it, all together: what a compare with them reads.
#[derive(Default)]
struct Were {
    nets: usize,
    /// The points of the uses' images.
    points: usize,
}

impl Were {
    /// Counted only where `purse` is somebody's, which pays for each step of the count.
    fn read(log: &Log, purse: &mut Purse<'_>) -> Result<Self, FinishCause> {
        let mut all = Self::default();
        if purse.both().is_none() {
            return Ok(all);
        }
        for (_, was) in log.faces_were() {
            purse.count::<FinishCause>(|| was.loops.len())?;
            let uses = check::uses_in(was);
            purse.count::<FinishCause>(|| uses)?;
            let images = was.loops.iter().flat_map(|l| &l.uses);
            all.nets += net(&was.surface);
            all.points += images.map(|u| drawn(&u.geom)).sum::<usize>();
        }
        Ok(all)
    }
}

impl After {
    /// `reach` is the resolution's zone. `purse` pays for each step before it is taken.
    fn read(t: &Tables, log: &Log, reach: f64, purse: &mut Purse<'_>) -> Result<Self, FinishCause> {
        purse.count::<FinishCause>(|| log.records())?;
        let were = Were::read(log, purse)?;
        let mut left = false;
        for x in t.along() {
            if outgrown(x, t, log, reach, purse)? {
                left = true;
                break;
            }
        }
        check::pay_to_count(t, purse)?;
        purse.pass::<FinishCause>(|| {
            let edges = log.edges_were().iter().map(|(_, was)| poles(was));
            let passes = HISTORY_PASSES * (check::stored(t) + log.entries());
            passes + were.nets + were.points + edges.sum::<usize>()
        })?;
        // The entries read one by one, a unit for each [`READ_PER_UNIT`].
        let mut entries = 0;
        let changes = log.changes(t, &mut |read| {
            entries += read;
            let units = entries / READ_PER_UNIT;
            entries %= READ_PER_UNIT;
            purse.units::<FinishCause>(|| units)
        })?;
        Ok(Self {
            outgrown: left,
            made: crate::made::kept(t, log.faces_were(), &changes, purse)?,
            along: settled(t, &changes, reach, purse)?,
            changes,
        })
    }
}

/// The contacts the features left out were collapsed into, read on the finished body's edges
/// ([`Brep::removed_along`]): an edge still there is itself, one merged is its survivor, one
/// cut or built anew is its pieces, and of these the edges that share a part of the contact
/// within `reach`, both its walls still at them, are its. `carried` are operands' edges
/// ([`Draft::carry_operand`]). A contact whose walls the edit took apart, or gave another
/// surface, is dropped: its feature stays, of no known place.
///
/// perf: `None` for a body no feature of which names a contact; else, for each edge named, a
/// pass over the edges' changes, which `purse` pays for before it is made.
///
/// # Errors
///
/// Of the budget and the stop of `purse`.
fn settled(
    t: &Tables,
    changes: &Changes,
    reach: f64,
    purse: &mut Purse<'_>,
) -> Result<Option<Vec<Along>>, FinishCause> {
    let Some(left) = &t.left_out else {
        return Ok(None);
    };
    if left.along().is_empty() && left.carried.is_empty() {
        return Ok(None);
    }
    let (edges, faces, adjacency) = (&t.edges, &t.faces, &t.adjacency);
    let on = |x: &Along, e: EdgeId| match edges.get(e).map(|g| &g.shape) {
        Some(EdgeShape::Curve { curve, interval }) => {
            x.piece.shared(curve, *interval, reach).is_some()
                && x.supported(&surfaces_at(&[e], adjacency, faces))
        }
        _ => false,
    };
    // The points of the nets that surfaces at the edge are compared by, each with every other.
    let compared = |e: EdgeId| {
        let fins = adjacency.get(e).map_or(&[][..], |a| &a.fins);
        let points = |f: &Fin| faces.get(f.face).map_or(1, |r| net(&r.surface));
        (fins.len() + 2) * fins.iter().map(points).sum::<usize>()
    };
    let searched = changes.edges.searched();
    let mut read = |x: &Along, now: &dyn Fn(EdgeId) -> Vec<EdgeId>| {
        let mut all = Vec::new();
        for &e in &x.edges {
            purse.record::<FinishCause>(|| searched)?;
            for e in now(e) {
                purse.record::<FinishCause>(|| compared(e))?;
                if on(x, e) {
                    all.push(e);
                }
            }
        }
        Ok::<_, FinishCause>(Along {
            feature: x.feature,
            piece: x.piece,
            edges: all,
            walls: x.walls.clone(),
            stood: None,
        })
    };
    let mut all = Vec::new();
    for x in left.along() {
        all.push(read(x, &|e| {
            let own = Origin::Edge(e);
            let made = changes.edges.created.iter();
            let made = made.filter(|(_, o)| o.contains(own));
            let merged = changes.edges.merged.iter();
            let merged = merged.filter(|m| m.taken.contains(&own) || m.absorbed.contains(&e));
            let became = made.map(|x| x.0).chain(merged.map(|m| m.survivor));
            core::iter::once(e).chain(became).collect()
        })?);
    }
    for (k, x) in &left.carried {
        all.push(read(x, &|e| {
            let onto = changes.edges.coincident.iter();
            let onto = onto.filter(|c| c.operand == *k && c.entity == e);
            let now = changes.edges.from_operand(*k, e);
            onto.map(|c| c.onto).chain(now).collect()
        })?);
    }
    Ok(Some(all))
}

/// Whether the edit left the bound of the feature at contact `x` behind: a bound is of the walls it
/// was read on, and the edit gave one of them another surface in its place, or made an edge along
/// the contact longer (a merge takes in an edge of its own, and makes none) by more than `reach`,
/// what a vertex may be off. The edges and faces are read against what the draft started with, or,
/// where the contact was moved whole since, against that as it was moved ([`Stood`]).
///
/// Each edge named and each face is paid for by `purse` before it is read.
///
/// perf: for each edge named a pass over the edges written and the merges, and one pass over the uses of
/// the faces written, each looked for among the edges named.
///
/// # Errors
///
/// Of the budget and the stop of `purse`.
fn outgrown(
    x: &Along,
    t: &Tables,
    log: &Log,
    reach: f64,
    purse: &mut Purse<'_>,
) -> Result<bool, FinishCause> {
    let differs = |f: FaceId, was: &Surface| t.faces.get(f).is_some_and(|now| now.surface != *was);
    let longer = |e: EdgeId| {
        let grown = length_was(x, e, log)
            .zip(t.edges.get(e).and_then(length))
            .is_some_and(|(was, now)| now > was + reach);
        grown && !log.took_in(e.into())
    };
    let lengths = match &x.stood {
        Some(stood) => stood.lengths.len(),
        None => log.edges_were().len(),
    };
    for &e in &x.edges {
        purse.record::<FinishCause>(|| lengths + log.merges())?;
        if longer(e) {
            return Ok(true);
        }
    }
    if let Some(stood) = &x.stood {
        for (f, was) in &stood.faces {
            purse.record::<FinishCause>(|| net(was))?;
            if differs(*f, was) {
                return Ok(true);
            }
        }
        return Ok(false);
    }
    purse.pass::<FinishCause>(|| x.edges.len())?;
    let mut named = x.edges.clone();
    named.sort_unstable();
    for (f, was) in log.faces_were() {
        purse.record::<FinishCause>(|| net(&was.surface))?;
        if !differs(*f, &was.surface) {
            continue;
        }
        purse.record::<FinishCause>(|| was.loops.len())?;
        purse.record::<FinishCause>(|| check::uses_in(was))?;
        let mut uses = was.loops.iter().flat_map(|l| &l.uses);
        if uses.any(|u| named.binary_search(&u.edge).is_ok()) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How long contact `x`'s edge `e` was when its feature's bound was last known to hold: as the
/// draft started with it, or as that was moved since. `None` for one not written since, one made
/// since, and one that is no straight piece.
fn length_was(x: &Along, e: EdgeId, log: &Log) -> Option<f64> {
    match &x.stood {
        Some(stood) => stood.lengths.iter().find(|l| l.0 == e).map(|l| l.1),
        None => log.edge_was(e).and_then(length),
    }
}

/// The length of a straight edge.
fn length(g: &EdgeGeom) -> Option<f64> {
    match &g.shape {
        EdgeShape::Curve { curve, interval } => LinePiece::of(curve, *interval).map(|p| p.length()),
        EdgeShape::Collapsed => None,
    }
}

/// What a body owes whose edit left a feature's bound behind ([`outgrown`]).
const LENS_OWED: Basis = Basis::Sampled {
    owed: Owed::LensBound,
};

impl Draft {
    /// An empty draft: the outside region alone.
    #[must_use]
    pub fn new() -> Self {
        let t = Tables::empty();
        Self {
            log: Log::new(&t),
            t,
            pending: BTreeSet::new(),
            touched: Touched::whole(),
        }
    }

    /// A complete replacement. Keep the same log as removing every live
    /// face, edge and vertex in turn, including across holes in the tables.
    pub(crate) fn replacing(t: &Tables) -> Self {
        let mut log = Log::new(t);
        for (f, _) in t.faces.iter() {
            log.removed(f.into());
        }
        for (e, _) in t.edges.iter() {
            log.removed(e.into());
        }
        for (v, _) in t.vertices.iter() {
            log.removed(v.into());
        }
        let mut regions = t.regions.clone();
        for (id, _) in t.regions.iter().skip(1) {
            regions.remove(id);
        }
        // perf: the old geometry and adjacency would be copied on first
        // write, only to be discarded. No old fin or shell survives.
        Self {
            t: Tables {
                regions,
                shells: t.shells.vacated(),
                faces: t.faces.vacated(),
                edges: t.edges.vacated(),
                adjacency: t.adjacency.vacated(),
                vertices: t.vertices.vacated(),
                left_out: t.left_out.clone(),
                noted: t.noted.clone(),
            },
            log,
            pending: BTreeSet::new(),
            touched: Touched::whole(),
        }
    }

    /// A draft of the finished body `t`, stamped `resolution`, with its body cells.
    ///
    /// A body whose sides do not hold ([`Draft::finish_unoriented`], or
    /// [`Draft::finish_sides_carried`] from such a body) is drafted as a whole: the next
    /// `finish` has nothing proved to build on.
    pub(crate) fn from_body(
        t: Tables,
        resolution: Resolution,
        cells: Arc<BodyCells>,
        oriented: bool,
    ) -> Self {
        Self {
            log: Log::new(&t),
            touched: if oriented {
                Touched::of(&t, resolution, cells)
            } else {
                Touched::whole()
            },
            t,
            pending: BTreeSet::new(),
        }
    }

    fn at(&self) -> At<'_, Drafting<'_>> {
        At::drafting(&self.t, &self.pending)
    }

    /// Checks the draft and stamps it with `doc`'s resolution, and says what the edit
    /// changed since the draft was made.
    ///
    /// A draft made by [`Brep::edit`] or [`Brep::into_draft`] and finished under that
    /// body's resolution checks only the records it wrote or made and those whose rules read
    /// them, and refuses exactly when checking the whole body would, with the same cause.
    ///
    /// A closed shell must enclose the side of its region it is the boundary of: a body
    /// inside out is refused with [`FinishCause::Orientation`](crate::FinishCause::Orientation),
    /// and so is one whose side the volume cannot decide ([`Draft::finish_unoriented`] skips
    /// the check).
    ///
    /// A shell that holds nothing to the arithmetic's precision (two coincident passes) has no
    /// side, and is let through either way round. So is one with less than `1e-12` of the cube
    /// of its length inside if no flat face of it has all of it on one side and its volume does
    /// not stand clear of rounding. [`Draft::shells_enclose`] says `None` of both.
    ///
    /// # Errors
    ///
    /// [`Unfinished`], holding the draft unchanged and the [`FinishCause`](crate::FinishCause).
    pub fn finish(self, doc: &Document) -> Result<(Brep, Changes), Box<Unfinished>> {
        self.finish_active(doc.resolution(), Sides::Checked, None, &mut Purse::free())
    }

    /// [`finish`](Self::finish) within `budget`, until `stop` is set: the same checks in the same order,
    /// with the same first failure where neither ends them. Each step is paid for before it is taken:
    ///
    /// - the structure checks: a unit for each record they read, and one for each 16 of its uses, fins,
    ///   wires and lone vertices, or of the entries of a pass over them all, where an id of a removed
    ///   record counts as one that is there;
    /// - the geometry checks: a unit for each point evaluated of a curve or a surface with stored poles, and
    ///   one for a row of an edge's or a use's samples on any other; one for each enclosure of a curve's
    ///   span, and for one of a surface at least one and one for each 16 control points or other numbers it
    ///   is read from; and one for each 16 of the samples, sides or stored poles a pass goes over;
    /// - the radial order: a unit for each face read at a sample of an edge with more than two fins, and before
    ///   that the edges and the uses of their fins' faces, as the records above;
    /// - the side of each closed shell: one for each 16 faces, uses, knots and poles a pass goes over and for
    ///   each 4 points in closed form, what the extent and the box of a face take to find, once a face, and
    ///   for a volume no closed form gives, one for each point of a curve with stored poles, for each 8
    ///   points of a net, and for each point of a surface that is found from its definition;
    /// - what follows the checks, the same way: the history of the edit, the boxes its faces keep, and the
    ///   contacts of the features left out. All of it is read before the body is written, so that the
    ///   draft stays whole.
    ///
    /// Three things are asked first, for nothing, in this order: whether `stop` is set, whether an edge is
    /// still without its curve, and whether the outside region is there and void. So a stop that was set
    /// before the call is told of every draft, and those two causes are told with a budget of nothing too.
    ///
    /// # Errors
    ///
    /// As [`finish`](Self::finish), and [`FinishCause::Exhausted`](crate::FinishCause::Exhausted) where
    /// the budget runs out, [`FinishCause::Stopped`](crate::FinishCause::Stopped) where `stop` is set.
    /// Neither says anything of the draft, which is unchanged and can be finished again.
    pub fn finish_within(
        self,
        doc: &Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        let purse = &mut Purse::new(budget, stop);
        self.finish_active(doc.resolution(), Sides::Checked, None, purse)
    }

    /// [`finish`](Self::finish) for an operation whose closed shells take their sides from
    /// the bodies `from` it was made of, as a Boolean's do (each kept face keeps its
    /// operand's side; the pin's Boolean measures no volume after it builds): every check
    /// but the orientation's, which is the caller's (ops don't self-check, Brett 12-08;
    /// `scx_check::contract` proves it). The body's sides hold, for the next edit's
    /// [`finish`](Self::finish), where every body of `from` has them held; otherwise it is
    /// as one from [`finish_unoriented`](Self::finish_unoriented), and its next edit is
    /// checked whole. `from` must hold the body the draft was made from.
    ///
    /// # Errors
    ///
    /// As [`finish`](Self::finish), but never an orientation cause.
    pub fn finish_sides_carried(
        self,
        doc: &Document,
        from: &[&Brep],
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        let held = from.iter().all(|b| b.sides_hold());
        self.finish_active(
            doc.resolution(),
            Sides::Carried { held },
            None,
            &mut Purse::free(),
        )
    }

    /// Check a touched edit with independent geometry groups. The caller
    /// provides a scoped dispatcher. Dropped work is completed on return.
    ///
    /// # Errors
    ///
    /// As in [`Self::finish`], in the same order.
    pub fn finish_scheduled(
        self,
        doc: &Document,
        schedule: &check::Schedule<'_>,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        self.finish_active(
            doc.resolution(),
            Sides::Checked,
            Some(schedule),
            &mut Purse::free(),
        )
    }

    fn finish_active(
        self,
        res: Resolution,
        sides: Sides,
        schedule: Option<&check::Schedule<'_>>,
        purse: &mut Purse<'_>,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        if !self.touched.applies(res) {
            return self.finish_whole(res, sides, purse);
        }
        let check = matches!(sides, Sides::Checked);
        let (t, pending, touched) = (&self.t, &self.pending, &self.touched);
        match check::run_touched(t, pending, res, touched, check, schedule, purse) {
            Ok((dirty, owed)) => {
                let seed = self.touched.seed(dirty);
                self.concluded(res, sides, owed, seed, purse)
            }
            Err(cause) => Err(Box::new(Unfinished { draft: self, cause })),
        }
    }

    /// The body of a draft whose checks have passed, with the proof `owed` and the boxes to start from.
    fn concluded(
        self,
        res: Resolution,
        sides: Sides,
        owed: Option<Owed>,
        seed: Option<Seed>,
        purse: &mut Purse<'_>,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        let after = match After::read(&self.t, &self.log, res.zone().mm(), purse) {
            Ok(after) => after,
            Err(cause) => return Err(Box::new(Unfinished { draft: self, cause })),
        };
        let mut t = self.t;
        if after.outgrown {
            t.note(LENS_OWED);
        }
        note_owed(&mut t, owed);
        crate::made::carry(&mut t, after.made);
        if let (Some(left), Some(along)) = (&mut t.left_out, after.along) {
            left.carried = Vec::new();
            left.set_along(along);
        }
        let body = Brep::from_tables_seeded(t, res, seed, sides.hold());
        Ok((body, after.changes))
    }

    /// [`finish`](Self::finish) checking the whole body, however the draft was made: what
    /// `finish` must agree with, for tests.
    ///
    /// # Errors
    ///
    /// As [`finish`](Self::finish).
    #[doc(hidden)]
    pub fn finish_checking_all(self, doc: &Document) -> Result<(Brep, Changes), Box<Unfinished>> {
        self.finish_whole(doc.resolution(), Sides::Checked, &mut Purse::free())
    }

    /// [`finish`](Self::finish) without the orientation check of closed shells
    /// ([`FinishCause::Orientation`](crate::FinishCause::Orientation)): a closed shell may
    /// enclose the wrong side of its region.
    ///
    /// For a builder that labels a trial body and decides its orientation afterwards by a
    /// certified volume sign, and for tests of what reads a body inside out. The body
    /// remembers it: a draft of it is finished whole, so an edit cannot launder it.
    ///
    /// # Errors
    ///
    /// As [`finish`](Self::finish), but never an orientation cause.
    pub fn finish_unoriented(self, doc: &Document) -> Result<(Brep, Changes), Box<Unfinished>> {
        self.finish_whole(
            doc.resolution(),
            Sides::Carried { held: false },
            &mut Purse::free(),
        )
    }

    /// [`finish_unoriented`](Self::finish_unoriented) within `budget`, until `stop` is set, paid for as
    /// [`finish_within`](Self::finish_within) says.
    ///
    /// # Errors
    ///
    /// As [`finish_within`](Self::finish_within), but never an orientation cause.
    pub fn finish_unoriented_within(
        self,
        doc: &Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        let purse = &mut Purse::new(budget, stop);
        self.finish_whole(doc.resolution(), Sides::Carried { held: false }, purse)
    }

    fn finish_whole(
        self,
        res: Resolution,
        sides: Sides,
        purse: &mut Purse<'_>,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        let check = matches!(sides, Sides::Checked);
        match check::run(&self.t, &self.pending, res, check, purse) {
            Ok(owed) => self.concluded(res, sides, owed, None, purse),
            Err(cause) => Err(Box::new(Unfinished { draft: self, cause })),
        }
    }

    /// [`finish`](Self::finish) paid for by `purse`, for the tests of where a stop is heard.
    #[cfg(test)]
    pub(crate) fn finish_paid(
        self,
        doc: Document,
        purse: &mut Purse<'_>,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        self.finish_active(doc.resolution(), Sides::Checked, None, purse)
    }

    /// [`finish`](Self::finish) checking only the references (BR1's check), for the tests of
    /// `Changes`, whose edits are bookkeeping and need not leave a valid body.
    #[cfg(test)]
    pub(crate) fn finish_references_only(
        self,
        doc: Document,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        let checked = match self.pending.first() {
            Some(&edge) => Err(FinishCause::MissingCurve { edge }),
            None => check::references(&self.t, &mut Purse::free()),
        };
        match checked {
            Ok(()) => self.concluded(
                doc.resolution(),
                Sides::Checked,
                None,
                None,
                &mut Purse::free(),
            ),
            Err(cause) => Err(Box::new(Unfinished { draft: self, cause })),
        }
    }

    // Adding.

    /// Adds a region, solid or void.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the region ids have run out.
    pub fn add_region(&mut self, solid: bool) -> Result<RegionId, TableFull> {
        self.t.regions.push(RegionRecord::new(solid))
    }

    /// Adds a shell.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the shell ids have run out.
    pub fn add_shell(&mut self, shell: ShellRecord) -> Result<ShellId, TableFull> {
        self.t.shells.push(shell)
    }

    /// Leaves the next `count` ids of `kind` unused, as if each had been added and removed:
    /// the next add of that kind gets the id after them. A reader that keeps a body's ids
    /// (01 §2.2) spells its deleted slots this way; no entity is created or removed, so the
    /// edit's [`Changes`] do not name them.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the ids would run past `u32`; nothing is skipped then.
    pub fn skip(&mut self, kind: EntityKind, count: u32) -> Result<(), TableFull> {
        match kind {
            EntityKind::Region => self.t.regions.skip(count),
            EntityKind::Shell => self.t.shells.skip(count),
            EntityKind::Face => self.t.faces.skip(count),
            EntityKind::Edge => {
                self.t.edges.skip(count)?;
                self.t.adjacency.skip(count)
            }
            EntityKind::Vertex => self.t.vertices.skip(count),
        }
    }

    /// Adds a vertex.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the vertex ids have run out.
    pub fn add_vertex(&mut self, vertex: VertexRecord) -> Result<VertexId, TableFull> {
        self.t.vertices.push(vertex)
    }

    /// Adds an edge with no fins; [`Draft::add_face`] adds them.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the edge ids have run out.
    pub fn add_edge(&mut self, mut edge: EdgeGeom) -> Result<EdgeId, TableFull> {
        edge.cells.reset();
        let id = self.t.edges.push(edge)?;
        // The two parts are in step, so this takes the same slot.
        self.t.adjacency.push(EdgeAdj::default())?;
        Ok(id)
    }

    /// Adds an edge from `ends[0]` to `ends[1]` whose curve comes later, from
    /// [`Draft::attach_curve`]. Until then its view's shape is `None`, and `finish` refuses
    /// the draft with [`FinishCause::MissingCurve`](crate::FinishCause::MissingCurve).
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the edge ids have run out.
    pub fn add_edge_pending(&mut self, ends: [VertexId; 2]) -> Result<EdgeId, TableFull> {
        let id = self.add_edge(EdgeGeom::new(EdgeShape::Collapsed, ends))?;
        self.pending.insert(id);
        Ok(id)
    }

    /// Gives `edge` its curve over `interval`, whether or not it had one.
    ///
    /// # Errors
    ///
    /// [`Absent`] when the draft holds no such edge.
    pub fn attach_curve(
        &mut self,
        edge: EdgeId,
        curve: Curve,
        interval: Extent1d,
    ) -> Result<(), Absent> {
        let geom = self.edge_mut(edge).ok_or_else(|| Absent {
            entity: edge.into(),
        })?;
        geom.shape = EdgeShape::Curve { curve, interval };
        self.pending.remove(&edge);
        Ok(())
    }

    /// Adds a face, and appends a fin for each of its uses to its edge's radial order, loop
    /// by loop. Where an edge has more than two fins, the caller puts them in radial order
    /// with [`Draft::adjacency_mut`].
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the face ids have run out.
    pub fn add_face(&mut self, mut face: FaceRecord) -> Result<FaceId, TableFull> {
        face.cells.reset();
        let fins: Vec<_> = face
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| (u.edge, u.sense))
            .collect();
        let id = self.t.faces.push(Arc::new(face))?;
        for (edge, sense) in fins {
            self.touched.fins(&self.t, edge);
            if let Some(adj) = self.t.adjacency.get_mut(edge) {
                adj.fins.push(Fin::new(id, sense));
            }
        }
        Ok(id)
    }

    /// For each shell of `ids`, whether it is closed and encloses a positive volume on its
    /// region's side (a solid's material shell), decided as `finish`'s orientation check
    /// decides it: `Some(false)` for a negative one (a piece laid out as a solid that is
    /// really a cavity's lining), `None` when it is not closed, has no volume to the
    /// arithmetic's precision, or the rules cannot decide it. For a builder that lays out
    /// pieces before it knows which enclose which (the pin's flux sign in its sew's
    /// `assemble`).
    #[must_use]
    pub fn shells_enclose(&self, ids: &[ShellId]) -> Vec<Option<bool>> {
        check::shells_enclose(&self.t, ids)
    }

    // Writing.

    /// The region's record, to write.
    pub fn region_mut(&mut self, id: RegionId) -> Option<&mut RegionRecord> {
        self.t.regions.get_mut(id)
    }

    /// The shell's record, to write.
    pub fn shell_mut(&mut self, id: ShellId) -> Option<&mut ShellRecord> {
        self.touched.shell(&self.t, id);
        self.t.shells.get_mut(id)
    }

    /// The face's record, to write. Resets its cells, and
    /// copies the record first if it is shared.
    ///
    /// The fins do not follow a loop edit: a caller that adds, removes or re-senses a use
    /// writes its edges' fins with [`Draft::adjacency_mut`] to match.
    ///
    /// The first write to a face the draft started with keeps its record as it was, for
    /// [`Changes`]: after [`Brep::into_draft`] that write copies the record once.
    pub fn face_mut(&mut self, id: FaceId) -> Option<&mut FaceRecord> {
        self.take_face_cells(id).map(|(face, _)| face)
    }

    /// The one write path. Leave empty cells on the record. A split can
    /// take the old cells with it to keep just the loops it did not touch.
    fn take_face_cells(&mut self, id: FaceId) -> Option<(&mut FaceRecord, FaceCells)> {
        self.touched.face(&self.t, id);
        let face = self.t.faces.get_mut(id)?;
        self.log.face_written(id, face);
        let face = Arc::make_mut(face);
        let cells = core::mem::take(&mut face.cells);
        Some((face, cells))
    }

    /// Edits the face's record with `edit`, as [`Draft::face_mut`], and then keeps its
    /// edges' fins in step with its uses: a use removed takes one fin of its sense off its
    /// edge, and a use added appends one. Where an edge has more than two fins, the caller
    /// puts them in radial order with [`Draft::adjacency_mut`]. A face whose cells were
    /// filled has them filled again for the edited record, each loop the edit kept taking
    /// its old boxes rather than enclosing its pcurves again. `None` when the draft holds no
    /// such face.
    pub fn edit_face<R>(
        &mut self,
        id: FaceId,
        edit: impl FnOnce(&mut FaceRecord) -> R,
    ) -> Option<R> {
        let before = self.t.faces.get(id)?;
        let mut was = fin_keys(before);
        // The record as it was, to seed the edited one with what its cells hold of the loops
        // the edit keeps.
        let old = before.cells.can_seed().then(|| Arc::clone(before));
        let face = self.face_mut(id)?;
        let out = edit(face);
        if let Some(old) = old {
            face.cells = FaceCells::seeded(&old, face);
        }
        let mut now = fin_keys(face);
        // The uses both lists share at their starts and ends are fins kept as they are:
        // dropping them from both leaves the same uses removed and added, in the same
        // order, and an edit of a few uses of a face of many sorts only those.
        let head = was.iter().zip(&now).take_while(|(a, b)| a == b).count();
        let tail = was
            .iter()
            .skip(head)
            .rev()
            .zip(now.iter().skip(head).rev())
            .take_while(|(a, b)| a == b)
            .count();
        was.truncate(was.len().saturating_sub(tail));
        now.truncate(now.len().saturating_sub(tail));
        let (mut was, mut now) = (was.split_off(head), now.split_off(head));
        was.sort_unstable();
        now.sort_unstable();
        let (mut i, mut j) = (0, 0);
        loop {
            match (was.get(i), now.get(j)) {
                (Some(a), Some(b)) if a == b => {
                    i += 1;
                    j += 1;
                }
                (Some(&(edge, forward)), b) if b.is_none_or(|b| (edge, forward) < *b) => {
                    let fin = Fin::new(id, sense(forward));
                    self.touched.fins(&self.t, edge);
                    if let Some(adj) = self.t.adjacency.get_mut(edge)
                        && let Some(at) = adj.fins.iter().position(|f| *f == fin)
                    {
                        adj.fins.remove(at);
                    }
                    i += 1;
                }
                (_, Some(&(edge, forward))) => {
                    self.touched.fins(&self.t, edge);
                    if let Some(adj) = self.t.adjacency.get_mut(edge) {
                        adj.fins.push(Fin::new(id, sense(forward)));
                    }
                    j += 1;
                }
                (_, None) => break,
            }
        }
        Some(out)
    }

    /// The edge's geometry part, to write. Resets its cells; no face's cell reads it.
    pub fn edge_mut(&mut self, id: EdgeId) -> Option<&mut EdgeGeom> {
        self.touched.geom(&self.t, id);
        let geom = self.t.edges.get_mut(id)?;
        self.log.edge_written(id, geom);
        geom.cells.reset();
        Some(geom)
    }

    /// The edge's adjacency part, to write: its radial order. Resets no cell.
    pub fn adjacency_mut(&mut self, id: EdgeId) -> Option<&mut EdgeAdj> {
        self.touched.fins(&self.t, id);
        self.t.adjacency.get_mut(id)
    }

    /// The vertex's record, to write. Resets no cell: no record's cell reads a vertex.
    pub fn vertex_mut(&mut self, id: VertexId) -> Option<&mut VertexRecord> {
        self.log.vertex_written(id, self.t.vertices.get(id)?);
        self.touched.vertex(id);
        self.t.vertices.get_mut(id)
    }

    /// The first end of `edge` whose curve point stands off its vertex past the edge's
    /// reach and the vertex's under `doc`, as [`Draft::finish`] refuses it
    /// ([`GeometryCause::EdgeEndOffVertex`](crate::GeometryCause::EdgeEndOffVertex), the same
    /// rule): for a caller that decides such an end before it writes the pcurves that meet
    /// there (an import's heal raises the vertex, `scx-import-sc`). `None` where both ends are
    /// within, the edge has no curve or its curve is pending, or the draft does not hold it.
    #[must_use]
    pub fn edge_end_off(&self, edge: EdgeId, doc: &Document) -> Option<crate::GeometryCause> {
        if self.pending.contains(&edge) {
            return None;
        }
        let geom = self.t.edges.get(edge)?;
        check::ends_on_vertices(&self.t, doc.resolution(), edge, geom).err()
    }

    /// The length of `edge` where [`Draft::finish`] refuses it as too short under `doc`
    /// ([`GeometryCause::EdgeTooShort`](crate::GeometryCause::EdgeTooShort), the same rule): for a caller that
    /// takes such an edge out first. `None` where it is long enough, has no curve or a pending one, or the
    /// draft does not hold it. `at` is [`Self::farthest_vertex`]'s.
    #[must_use]
    pub fn edge_short(
        &self,
        edge: EdgeId,
        doc: &Document,
        at: [f64; 3],
    ) -> Option<scx_num::units::Length> {
        if self.pending.contains(&edge) {
            return None;
        }
        check::edge_short(&self.t, self.t.edges.get(edge)?, doc.resolution(), at)
    }

    /// The largest coordinate of the draft's vertices on each axis, for [`Self::edge_short`]. `pay` is told
    /// of every slot of a vertex, a freed one too, before they are read.
    ///
    /// # Errors
    ///
    /// The one `pay` gives.
    pub fn farthest_vertex<E>(
        &self,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<[f64; 3], E> {
        crate::content::in_blocks(self.t.vertices.slots(), &mut pay)?;
        Ok(check::farthest_vertex(&self.t))
    }

    // Removing.

    /// Removes the region. The outside region cannot be removed: `None`.
    pub fn remove_region(&mut self, id: RegionId) -> Option<RegionRecord> {
        if id == RegionId::OUTSIDE {
            return None;
        }
        let region = self.t.regions.remove(id)?;
        self.touched.region_removed(id);
        Some(region)
    }

    /// Removes the shell.
    pub fn remove_shell(&mut self, id: ShellId) -> Option<ShellRecord> {
        let shell = self.t.shells.remove(id)?;
        self.touched.shell_removed(id);
        Some(shell)
    }

    /// Removes the face, and its fins from its edges.
    pub fn remove_face(&mut self, id: FaceId) -> Option<FaceRecord> {
        let face = self.drop_face(id)?;
        self.log.removed(id.into());
        Some(face)
    }

    /// Removes the face and its fins, recording nothing.
    fn drop_face(&mut self, id: FaceId) -> Option<FaceRecord> {
        self.touched.face(&self.t, id);
        let face = self.t.faces.remove(id)?;
        let mut edges: Vec<EdgeId> = face
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| u.edge)
            .collect();
        edges.sort_unstable();
        edges.dedup();
        for e in edges {
            self.touched.fins(&self.t, e);
            if let Some(adj) = self.t.adjacency.get_mut(e) {
                adj.fins.retain(|f| f.face != id);
            }
        }
        Some(Arc::unwrap_or_clone(face))
    }

    /// Removes the edge, both parts.
    pub fn remove_edge(&mut self, id: EdgeId) -> Option<(EdgeGeom, EdgeAdj)> {
        let removed = self.drop_edge(id)?;
        self.log.removed(id.into());
        Some(removed)
    }

    fn drop_edge(&mut self, id: EdgeId) -> Option<(EdgeGeom, EdgeAdj)> {
        self.touched.edge_removed(&self.t, id);
        let geom = self.t.edges.remove(id)?;
        let adj = self.t.adjacency.remove(id).unwrap_or_default();
        self.pending.remove(&id);
        Some((geom, adj))
    }

    /// Removes the vertex.
    pub fn remove_vertex(&mut self, id: VertexId) -> Option<VertexRecord> {
        let vertex = self.t.vertices.remove(id)?;
        self.touched.vertex_removed(id);
        self.log.removed(id.into());
        Some(vertex)
    }

    // Lineage (01 §2.6): what the operation declares for `Changes`.

    /// Records that the new entity `new` came from `origin`; an entity may have several.
    /// An origin naming another new entity stands for that entity's origins as declared so
    /// far. A new entity with none declared is [`Origin::Free`].
    ///
    /// # Errors
    ///
    /// [`LineageError::NotCreated`] when `new` is not live or the draft started with it;
    /// [`LineageError::UnknownOrigin`] when `origin` names this body's entity that the draft
    /// neither started with nor holds, or a region or shell of it.
    pub fn derive<I: Tracked>(&mut self, new: I, origin: Origin) -> Result<(), LineageError> {
        let entity: Entity = new.into();
        if self.log.started_with(entity) || !self.holds(entity) {
            return Err(LineageError::NotCreated { entity });
        }
        let own = match origin {
            Origin::Offset(e) => Some(e),
            o => o.part_of(),
        };
        if let Some(e) = own
            && (Origin::of(e).is_none() || !(self.log.started_with(e) || self.holds(e)))
        {
            return Err(LineageError::UnknownOrigin { origin });
        }
        let origins = self.log.resolve(origin);
        self.log.derive(entity, origins);
        Ok(())
    }

    /// Records that the new entities `made` are parts taken off `from`, which may have taken others in by
    /// merges: each of its origins, its own id among them where the draft started with it, goes to those
    /// of the parts that `holds` it. What it took in stays with it where `holds` says so of it too, or of
    /// none of them: no origin is lost, and none is added that `from` did not have.
    /// [`Draft::derive`] would name every one of them on each part, and leave them all on `from`.
    ///
    /// `charge` comes before the work, for the caller to pay for it and poll its stop: a unit for each
    /// part, for each origin asked of each of them and of `from`, and for each merge that is followed. It
    /// is asked for 0 units after each 64 looks that are paid for, and before anything is recorded, so that
    /// a stop is heard there too.
    ///
    /// The inner result is [`LineageError::NotCreated`] when one of `made` is not live or the draft started
    /// with it, and [`LineageError::UnknownOrigin`] when the draft does not hold `from`. Nothing is recorded
    /// then.
    ///
    /// # Errors
    ///
    /// What `charge` answers; nothing is recorded then.
    pub fn derive_parts<I: Tracked, E>(
        &mut self,
        from: I,
        made: &[I],
        mut holds: impl FnMut(Origin, I) -> bool,
        mut charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Result<(), LineageError>, E> {
        if !self.holds(from.into()) {
            let origin = from.origin();
            return Ok(Err(LineageError::UnknownOrigin { origin }));
        }
        charge(u64::try_from(made.len()).unwrap_or(u64::MAX))?;
        let parts: Vec<Entity> = made.iter().map(|&i| i.into()).collect();
        let mut looks = 0;
        for &entity in &parts {
            heard(&mut looks, &mut charge)?;
            if self.log.started_with(entity) || !self.holds(entity) {
                return Ok(Err(LineageError::NotCreated { entity }));
            }
        }
        let holds = |o: Origin, e: Entity| I::of(e).is_some_and(|i| holds(o, i));
        self.log.parted(from.into(), &parts, holds, charge)?;
        Ok(Ok(()))
    }

    /// Records that `operand`'s `entity` lies on `onto`, which takes its place.
    ///
    /// # Errors
    ///
    /// [`Absent`] when the draft holds no `onto`.
    pub fn coincident<I: Tracked>(
        &mut self,
        operand: Operand,
        entity: I,
        onto: I,
    ) -> Result<(), Absent> {
        let onto: Entity = onto.into();
        if !self.holds(onto) {
            return Err(Absent { entity: onto });
        }
        self.log.coincident(operand, entity.into(), onto);
        Ok(())
    }

    /// Merges the face `absorbed` into `survivor`: removes it, and its fins, and gives it
    /// back. The caller makes `survivor`'s loops whole (with [`Draft::edit_face`]). `None`
    /// when either is not live, or they are one face.
    pub fn merge_face(&mut self, absorbed: FaceId, survivor: FaceId) -> Option<FaceRecord> {
        self.t.faces.get(survivor)?;
        if absorbed == survivor {
            return None;
        }
        let face = self.drop_face(absorbed)?;
        self.log.absorbed(absorbed.into(), survivor.into());
        Some(face)
    }

    /// Merges the edge `absorbed` into `survivor`: removes it, both parts, and gives it
    /// back, a mark its record carries (Sampled, Deferred or Decided) joined into the
    /// survivor's ([`scx_num::cert::Basis::join`], row PF3475). `None` when either is not
    /// live, or they are one edge.
    pub fn merge_edge(
        &mut self,
        absorbed: EdgeId,
        survivor: EdgeId,
    ) -> Option<(EdgeGeom, EdgeAdj)> {
        self.t.edges.get(survivor)?;
        if absorbed == survivor {
            return None;
        }
        let edge = self.drop_edge(absorbed)?;
        // the absorbed edge's mark goes on with it (row PF3475): a merge never erases one
        if let Some(r) = edge
            .0
            .accuracy
            .as_deref()
            .filter(|r| r.basis.owes().is_some())
            && let Some(s) = self.edge_mut(survivor)
        {
            s.accuracy = Some(crate::op::owing(r.basis, s.accuracy.as_deref()));
        }
        self.log.absorbed(absorbed.into(), survivor.into());
        Some(edge)
    }

    /// Merges the vertex `absorbed` into `survivor`: removes it and gives it back, a mark its
    /// record carries (Sampled, Deferred or Decided) joined into the survivor's
    /// ([`scx_num::cert::Basis::join`], row PF3475), and the runs of crossings it has at the
    /// survivor's point beside the survivor's (#652). `None` when either is not live, or they
    /// are one vertex.
    ///
    /// An operation with a budget that merges several into one takes [`Draft::merge_vertices`].
    pub fn merge_vertex(&mut self, absorbed: VertexId, survivor: VertexId) -> Option<VertexRecord> {
        let mut free = || Ok::<(), std::convert::Infallible>(());
        match self.merge_vertices(&[absorbed], survivor, &mut free) {
            Ok(records) => records?.pop(),
            Err(never) => match never {},
        }
    }

    /// Merges each vertex of `absorbed` into `survivor`, in order, as [`Draft::merge_vertex`] does
    /// one, and gives their records back. `None`, and nothing merged, when one of them is not live,
    /// is named twice or is the survivor.
    ///
    /// `look` comes before each vertex and each run read, for the caller to pay for it and poll its
    /// stop. The survivor's own runs are read once, however many vertices bring one, and not at all
    /// where none does.
    ///
    /// # Errors
    ///
    /// What `look` answers; nothing is merged then.
    pub fn merge_vertices<E>(
        &mut self,
        absorbed: &[VertexId],
        survivor: VertexId,
        look: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Option<Vec<VertexRecord>>, E> {
        if self.t.vertices.get(survivor).is_none() {
            return Ok(None);
        }
        self.absorb(absorbed.iter().map(|&v| (v, survivor)), look)
    }

    /// Merges each pair's first vertex into its second, in order, as [`Draft::merge_vertex`] does
    /// one: for an operation whose merges have several survivors. `None`, and nothing merged, when
    /// a vertex of a pair is not live by its turn, or a pair names one vertex twice. A survivor may
    /// itself be absorbed by a later pair.
    ///
    /// `look` is asked as in [`Draft::merge_vertices`]. Each survivor's own runs are read once,
    /// however many pairs name it and in whatever order, and not at all where none brings it one.
    ///
    /// # Errors
    ///
    /// What `look` answers; nothing is merged then.
    pub fn merge_vertex_pairs<E>(
        &mut self,
        pairs: &[(VertexId, VertexId)],
        look: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Option<()>, E> {
        Ok(self.absorb(pairs.iter().copied(), look)?.map(|_| ()))
    }

    /// The merges of [`Draft::merge_vertices`] and [`Draft::merge_vertex_pairs`]: all is read
    /// before anything is changed.
    fn absorb<E>(
        &mut self,
        pairs: impl Iterator<Item = (VertexId, VertexId)> + Clone,
        look: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Option<Vec<VertexRecord>>, E> {
        use std::collections::btree_map::Entry;
        let mut gone = BTreeSet::new();
        // the lists that grow, each of a survivor
        let mut lists: BTreeMap<VertexId, CrossingRuns> = BTreeMap::new();
        for (v, survivor) in pairs.clone() {
            look()?;
            let (Some(rec), Some(kept)) = (self.t.vertices.get(v), self.t.vertices.get(survivor))
            else {
                return Ok(None);
            };
            if v == survivor || gone.contains(&survivor) || !gone.insert(v) {
                return Ok(None);
            }
            // a survivor absorbed in its turn brings what the pairs before gave it
            let grown = lists.remove(&v);
            let brought = match &grown {
                Some(runs) => runs.as_slice(),
                None => rec.crossing_runs(),
            };
            // a crossing's run is of its point and walls, whichever vertex stands there (#652)
            for &run in brought {
                look()?;
                if run.at() != kept.point {
                    continue;
                }
                let list = match lists.entry(survivor) {
                    Entry::Occupied(e) => e.into_mut(),
                    Entry::Vacant(e) => {
                        let mut own = CrossingRuns::default();
                        for &had in kept.crossing_runs() {
                            look()?;
                            own.note(had);
                        }
                        e.insert(own)
                    }
                };
                list.note(run);
            }
        }
        let records = pairs
            .filter_map(|(v, survivor)| self.absorb_vertex(v, survivor))
            .collect();
        for (survivor, runs) in lists {
            if let Some(s) = self.vertex_mut(survivor) {
                s.set_crossing_runs(runs);
            }
        }
        Ok(Some(records))
    }

    /// [`Draft::merge_vertex`] of two live vertices, but for the runs.
    fn absorb_vertex(&mut self, absorbed: VertexId, survivor: VertexId) -> Option<VertexRecord> {
        let vertex = self.t.vertices.remove(absorbed)?;
        // the absorbed vertex's mark goes on with it (row PF3475): a merge never erases one
        if let Some(r) = vertex
            .accuracy
            .as_deref()
            .filter(|r| r.basis.owes().is_some())
            && let Some(s) = self.vertex_mut(survivor)
        {
            s.accuracy = Some(crate::op::owing(r.basis, s.accuracy.as_deref()));
        }
        self.touched.vertex_removed(absorbed);
        self.log.absorbed(absorbed.into(), survivor.into());
        Some(vertex)
    }

    /// Whether the draft holds `entity`.
    fn holds(&self, entity: Entity) -> bool {
        match entity {
            Entity::Region(r) => self.t.regions.get(r).is_some(),
            Entity::Shell(s) => self.t.shells.get(s).is_some(),
            Entity::Face(f) => self.t.faces.get(f).is_some(),
            Entity::Edge(e) => self.t.edges.get(e).is_some(),
            Entity::Vertex(v) => self.t.vertices.get(v).is_some(),
        }
    }

    /// The features left out so far, those of the body the draft was made from first
    /// ([`Brep::removed`]).
    #[must_use]
    pub fn removed(&self) -> &[Removed] {
        self.t.removed()
    }

    /// Records that the operation building this draft left `r` out: the finished body carries
    /// it ([`Brep::removed`]). An operation that reads a second body (a Boolean's tool) adds
    /// that body's list too, so its result answers for both.
    pub fn note_removed(&mut self, r: Removed) {
        self.t.leaving_out().removed.push(r);
    }

    /// [`Draft::note_removed`] of a feature collapsed into the contact `piece`
    /// ([`Brep::removed_on`]), which the draft's `edges` lie along ([`Brep::removed_along`]).
    /// The faces at the edges are its two walls, on two surfaces between them: the contact stays an
    /// edge's while both are at it. With no edge, or on more surfaces (which two are the walls is
    /// not known), the feature is noted alone.
    pub fn note_removed_along(
        &mut self,
        r: Removed,
        piece: LinePiece,
        edges: impl IntoIterator<Item = EdgeId>,
    ) {
        let edges: Vec<EdgeId> = edges.into_iter().collect();
        let walls = surfaces_at(&edges, &self.t.adjacency, &self.t.faces);
        let left = self.t.leaving_out();
        let feature = left.removed.len();
        left.removed.push(r);
        // Which two are the walls is not known, and no later edit tells: one that takes the others
        // away leaves two surfaces the figure was not read between.
        if !walls.is_empty() && walls.len() != 2 {
            return;
        }
        left.push_along(Along {
            feature,
            piece,
            edges,
            walls,
            stood: None,
        });
    }

    /// Forgets the features left out so far but those `keep` holds of, by their index in
    /// [`Draft::removed`]: the draft is one part of a body taken apart, and another part, or a
    /// later step, answers for the rest, so a result made from all the parts lists each once.
    pub fn retain_removed(&mut self, keep: impl Fn(usize) -> bool) {
        let Some(left) = &mut self.t.left_out else {
            return;
        };
        let mut to = Vec::with_capacity(left.removed.len());
        let mut kept = Vec::new();
        for (i, &r) in left.removed.iter().enumerate() {
            to.push(keep(i).then_some(kept.len()));
            if keep(i) {
                kept.push(r);
            }
        }
        let at = |x: &Along| {
            Some(Along {
                feature: to.get(x.feature).copied().flatten()?,
                ..x.clone()
            })
        };
        left.removed = kept;
        let along = left.along().iter().filter_map(at).collect();
        left.set_along(along);
        left.carried = (left.carried.iter())
            .filter_map(|(k, x)| Some((*k, at(x)?)))
            .collect();
    }

    /// Records every feature `body` left out ([`Brep::removed`]), in its order, after those
    /// noted so far, and every sampled decision and retry it notes ([`Brep::noted`]) the draft
    /// does not hold yet: an operation whose result is not a draft of `body` (built afresh, or a
    /// draft of another operand) reads `body`, so its result answers for them too (PF2821,
    /// PF3476).
    pub fn carry(&mut self, body: &Brep) {
        if !body.removed().is_empty() {
            let left = self.t.leaving_out();
            left.removed.extend_from_slice(body.removed());
        }
        for &n in body.noted() {
            self.t.note(n);
        }
    }

    /// [`Draft::carry`] of operand `k`, whose edges the draft's log names as that operand's:
    /// a feature collapsed into one of them ([`Brep::removed_along`]) is, in the finished
    /// body, collapsed into what that edge became.
    pub fn carry_operand(&mut self, body: &Brep, k: Operand) {
        let first = self.t.removed().len();
        self.carry(body);
        let along = body.tables().along();
        if !along.is_empty() {
            let along = along.iter().map(|x| {
                let feature = first + x.feature;
                (
                    k,
                    Along {
                        feature,
                        ..x.clone()
                    },
                )
            });
            self.t.leaving_out().carried.extend(along);
        }
    }

    /// The sampled decisions and retries noted so far, those of the body the draft was made
    /// from first ([`Brep::noted`]).
    #[must_use]
    pub fn noted(&self) -> &[Basis] {
        self.t.noted()
    }

    /// Records that the operation building this draft took a sampled decision or a retry, a
    /// [`Basis::Decided`] or [`Basis::Sampled`] `note`, at body level: the finished body carries
    /// it ([`Brep::noted`]) once. Any other basis is no such note and is not recorded. An
    /// operation records its notes through its settle ([`crate::op::settle`]); this is for a
    /// reader that rebuilds a body whose list was saved.
    pub fn note(&mut self, note: Basis) {
        self.t.note(note);
    }

    // Reading: the same views as a `Brep`'s, at the draft stage.

    /// The region `id`.
    #[must_use]
    pub fn region(&self, id: RegionId) -> Option<Region<'_, Drafting<'_>>> {
        self.at().region(id)
    }

    /// The shell `id`.
    #[must_use]
    pub fn shell(&self, id: ShellId) -> Option<Shell<'_, Drafting<'_>>> {
        self.at().shell(id)
    }

    /// The face `id`.
    #[must_use]
    pub fn face(&self, id: FaceId) -> Option<Face<'_, Drafting<'_>>> {
        self.at().face(id)
    }

    /// The edge `id`.
    #[must_use]
    pub fn edge(&self, id: EdgeId) -> Option<Edge<'_, Drafting<'_>>> {
        self.at().edge(id)
    }

    /// The vertex `id`.
    #[must_use]
    pub fn vertex(&self, id: VertexId) -> Option<Vertex<'_, Drafting<'_>>> {
        self.at().vertex(id)
    }

    /// The live regions in id order.
    pub fn regions(
        &self,
    ) -> impl ExactSizeIterator<Item = Region<'_, Drafting<'_>>> + DoubleEndedIterator + Clone {
        self.at().regions()
    }

    /// The live shells in id order.
    pub fn shells(
        &self,
    ) -> impl ExactSizeIterator<Item = Shell<'_, Drafting<'_>>> + DoubleEndedIterator + Clone {
        self.at().shells()
    }

    /// The live faces in id order.
    pub fn faces(
        &self,
    ) -> impl ExactSizeIterator<Item = Face<'_, Drafting<'_>>> + DoubleEndedIterator + Clone {
        self.at().faces()
    }

    /// The faces the draft wrote or added so far, without a look at any other: a walk over these
    /// costs what was edited, not what the body has. One removed since may still be named.
    pub fn faces_written(&self) -> impl Iterator<Item = FaceId> + '_ {
        self.log.faces_written(self.t.faces.slots())
    }

    /// The live edges in id order.
    pub fn edges(
        &self,
    ) -> impl ExactSizeIterator<Item = Edge<'_, Drafting<'_>>> + DoubleEndedIterator + Clone {
        self.at().edges()
    }

    /// One past the highest edge id ever given: what a pass over the edges walks, the deleted
    /// ones' slots included.
    #[must_use]
    pub fn edge_slots(&self) -> usize {
        self.t.edges.slots()
    }

    /// The slots of the draft's faces, edges and vertices, the deleted ones' included: what a copy of
    /// its tables goes over.
    pub(crate) fn slots(&self) -> usize {
        self.t.faces.slots() + self.t.edges.slots() + self.t.vertices.slots()
    }

    /// The live vertices in id order.
    pub fn vertices(
        &self,
    ) -> impl ExactSizeIterator<Item = Vertex<'_, Drafting<'_>>> + DoubleEndedIterator + Clone {
        self.at().vertices()
    }

    pub(crate) const fn tables(&self) -> &Tables {
        &self.t
    }
}

/// The `(edge, sense)` of each of `face`'s uses: the fins it needs.
/// The sense as `Forward`, to sort by (`Sense` has no order).
fn fin_keys(face: &FaceRecord) -> Vec<(EdgeId, bool)> {
    face.loops
        .iter()
        .flat_map(|l| &l.uses)
        .map(|u| (u.edge, u.sense == Sense::Forward))
        .collect()
}

const fn sense(forward: bool) -> Sense {
    if forward {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}
