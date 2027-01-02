// Written for solidcorex. Apache-2.0.
//! The offset of a body of planes whose topology changes (research 80 `OF3b`): the raw
//! offset's faces are resolved by winding number.
//!
//! **The raw offset.** Each face moves to its offset plane and each loop corner goes to the
//! meet of the moved face with the two planes across its edges: the neighbour's moved plane,
//! or, where the neighbour lies on the same plane (a face split in two, a step whose
//! distances differ), the *step plane* through the edge square to the face. Each such edge
//! whose two sides move apart gets a step face in its step plane, from one side's corners to
//! the other's. Every corner is the meet of three planes named by key, solved once, so two
//! faces sharing a corner share its bits. The polygons close up edge for edge (checked), but
//! they may pass through each other, turn inside out or overlap: the raw offset is a closed,
//! self-crossing surface.
//!
//! **The result** is where that surface winds at least once (the positive fill rule):
//! outside it the winding is zero, and a part turned inside out winds below one. Each face
//! of the result lies on a plane of the raw offset, so each such plane is solved in its own
//! coordinates: the winding just above it is that of the cut of the raw polygons' parts above it
//! ([`cells`]), and just below it that plus the winding of the polygons lying in it.
//! The segments where any polygon meets the plane are cut where they cross, and part it into
//! cells; a piece where "solid below and not above" (or the reverse) changes from the cell on
//! one side to that on the other is an edge of a result face. The pieces chain into loops, outer loops and holes
//! by signed area, and the faces of all planes join at shared vertices into shells, a solid
//! region for each shell of positive volume.
//!
//! **One distance joins.** Offset planes and computed corners are one within the zone, the
//! distance within which two places are one (row `PF744`). The raw offset's corners are
//! meets of three planes, good to rounding, so they need no more; two planes further apart
//! than the zone are two faces, and joining them would make the wall over one of them
//! thinner by the distance between them. Two planes joined that the inputs tell apart (their
//! gap past the rounding of the raw offset's copies) moved the body: the join is named by a
//! `FeatureRemoved` warning on the faces it joined and noted as a [`Removed`] record bounding
//! the volume moved (row `PF3513`: a step left one zone tall, `k = -1` of the step tests, was
//! joined silently, the volume off by its area times the zone). The gap is read where the
//! faces are, over the joined plane's polygons, not from the planes' constants alone: two
//! planes joined may also differ in direction, and a tilt far under the zone still moves a
//! far corner past the rounding (row `PF3478`).
//!
//! **Past an end.** Where a moved face passes the floor of a hole in it or the top of a boss on
//! it, the floor or the top is asked to go along ([`ends`]).
//!
//! **Each solid counts for itself.** A place is stock where the raw offset of some solid of the input
//! winds there at least once. A hole moved out of its solid winds minus one, and takes nothing from a
//! solid beside it. The walls of a void count with the solid the void is in (row `PF9262`).
//!
//! **What closes on the way.** Part of the raw offset turned inside out twice winds as if it had
//! never turned. A move of every face on whose way that can matter is made in stages
//! ([`Planar::Closes`], [`stages`]).
//!
//! **One way.** Moved in alone, faces only take from the body, and moved out they only add to it: what is
//! left lies in the body as given, or holds it. A part of the raw offset that closed between a face kept
//! and one moved past it stands on the kept face's far side, turned round twice, and winds as
//! stock. So where an edge comes out the other way round the raw offset is read together with the body as
//! given ([`Given`], row `PF10982`). What is left bounds the body with the faces it had, each looking the
//! way it did: where the body as given cuts the raw offset, or adds to it, and one looks the other way, a
//! corner ran past its neighbours, and the move is refused. (Where it does neither, a face may run on past
//! its old end and be closed there by the back of the one it passed. At an edge between two faces kept that
//! turned at such a wall, that is held to one end: where the backs of both share a stretch of the edge, one does
//! not start at the edge's end that stayed, or one is used up there and its back goes on beyond the next face,
//! the wall ran on past a second boundary, and the move is refused ([`behind`]).)
//!
//! **Sources.** The fill rule for raw offsets: Chen and `McMains`, *Polygon Offsetting by
//! Computing Winding Numbers* (ASME IDETC 2005); the same reading for solids: Zhou,
//! Grinspun, Zorin and Jacobson, *Mesh Arrangements for Solid Geometry* (SIGGRAPH 2016),
//! and Campen and Kobbelt, *Exact and Robust (Self-)Intersections for Polygonal Meshes*
//! (Eurographics 2010). The point-in-polygon winding is Sunday's crossing rule
//! (*Inclusion of a Point in a Polygon*, 2001). The pin builds each face as a sheet,
//! resolves crossing loops face by face by signed area and merges the sheets; it served as
//! the record of cases, not as the method (research 80, "`OF3b` as built").
//!
//! **Bounds of this build.** Planes only; each face with solid on one side, each edge a line
//! between two faces; a vertex where a face's two neighbours are parallel has three edges, or five where a
//! fold runs straight through it ([`fold_through`]).
//! Anything else is `None` (not this path's input) or a typed refusal.

mod again;
mod cells;
mod ends;
mod fold_through;
pub(crate) mod folds;
mod idle;
mod shown;
mod stages;

use cells::Cells;
pub(crate) use stages::BETWEEN;

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::op::{Cx, Removal, Removed, Warning, WarningKind};
use scx_brep::{
    Brep, Changes, Edge, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord,
    FaceSide, LoopRecord, Origin, RegionId, ShellId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_local::{LocalError, MoveRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::predicates::orient2d;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_surface::{Plane, Surface};

pub(crate) use ends::{At, across, at, outer, past_ends, stock_behind};

use crate::between::read;
use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported};
use again::Reading;

/// What the winding path built.
#[derive(Debug)]
pub(crate) enum Planar {
    /// The offset body and its lineage, and a `FeatureRemoved` warning on each face (or step
    /// edge) whose plane was joined to another a told-apart distance away (each such join
    /// is noted on the body as a [`Removed`] record).
    Solid(Box<Made>),
    /// The raw offset winds nowhere: no solid is left.
    Empty,
    /// Something closes on the way and the raw offset would still count it ([`stages`]): the
    /// move is to be made as far as the part `at` of it first.
    Closes {
        /// The part of the move to make first.
        at: f64,
    },
    /// Two corners that a step before made one part on the way ([`Soup::parts`]): the move is to be made as far
    /// as the part `at` of it first, where they stand apart and nothing has closed yet.
    Parts {
        /// The part of the move to make first.
        at: f64,
    },
}

/// A body made by winding number.
#[derive(Debug)]
pub(crate) struct Made {
    pub(crate) body: Brep,
    pub(crate) changes: Changes,
    pub(crate) warnings: Vec<Warning>,
    /// The edges that name the roofs corners left under walls they passed ([`Roof`]). Only an inward move of an upright
    /// body, made in stages, leaves any.
    pub(crate) roofs: BTreeSet<EdgeId>,
}

/// Where a raw polygon came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Src {
    /// The moved face.
    Face(FaceId),
    /// The step face along the edge.
    Step(EdgeId),
}

/// A plane `n . x = c`, `n` unit.
#[derive(Debug, Clone, Copy)]
struct Pl {
    n: Vec3,
    c: f64,
}

/// A raw polygon: its corners (indices into the points) and source.
#[derive(Debug, Clone)]
struct Poly {
    pts: Vec<usize>,
    src: Src,
    /// The solid of the input it bounds. A void's walls bound the solid the void is in.
    of: RegionId,
}

/// A face of the input: outward normal, plane constant, distance.
#[derive(Debug, Clone, Copy)]
struct In {
    id: FaceId,
    of: RegionId,
    n: Vec3,
    h: f64,
    d: f64,
}

impl In {
    /// Its plane after the move.
    fn after(self) -> Pl {
        Pl {
            n: self.n,
            c: self.h + self.d,
        }
    }
}

impl Pl {
    /// How far `p` is off it, to either side.
    fn off(&self, p: Vec3) -> f64 {
        self.over(p).abs()
    }

    /// How far `p` lies out from it.
    fn over(&self, p: Vec3) -> f64 {
        self.n.dot(p) - self.c
    }
}

/// A face of the result: outward plane, loops (outer first) and sources.
#[derive(Debug, Clone)]
struct Out {
    n: Vec3,
    c: f64,
    loops: Vec<Vec<Vec3>>,
    srcs: Vec<Src>,
    /// A point inside the face.
    inside: Vec3,
    /// Whether it looks the other way than what it came of, and the body as given cut it out of the raw
    /// offset. One that nothing was cut at runs on past its old end.
    strays: bool,
    /// Whether it is the back of a face: it looks the other way than what it came of.
    back: bool,
    /// Of such a one, the faces and steps it is the back of: those whose outline runs round it the other way
    /// round. `srcs` does not name one that also has a piece here the right way round.
    behind: Vec<Src>,
}

impl Out {
    /// Whether it lies on the plane with the outward normal `n`, and looks that way.
    fn lies_on(&self, n: Vec3, c: f64, tol: f64) -> bool {
        (self.n - n).length() < SAME_DIR.sqrt() && (self.c - c).abs() <= tol
    }

    /// The stretches of `edge` that its sides have.
    fn shares(
        &self,
        edge: [Vec3; 2],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[Vec3; 2]>, OffsetError> {
        let mut shared = Vec::new();
        for l in &self.loops {
            stretches(l, |p| *p, edge, tol, &mut shared, budget, stop)?;
        }
        Ok(shared)
    }
}

const ZERO: Vec3 = Vec3::new(0.0, 0.0, 0.0);
/// Two unit normals within this of each other (componentwise) are one direction.
const SAME_DIR: f64 = 1e-12;
/// A normal this far from square to a plane is taken as square to it (its polygon adds
/// nothing to a winding seen along the plane's normal).
pub(crate) const SQUARE: f64 = 1e-9;

fn get<T: Copy>(v: &[T], i: usize, or: T) -> T {
    v.get(i).copied().unwrap_or(or)
}

fn topology(asks: &[(FaceId, Length)]) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces: asks.iter().map(|a| a.0).collect(),
        cause: None,
    })
}

fn exhausted<E>(_: E) -> OffsetError {
    OffsetError::Exhausted
}

/// The offset of `asks` on `body` by the winding rule, or `None` when `body` is not this
/// path's input (module docs). With `between`, for a move of every face of the body the caller
/// has, what closes on the way is looked for first ([`Planar::Closes`], [`BETWEEN`]).
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] where the raw offset cannot be built or its
/// result is not a manifold body; [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
pub(crate) fn planar_offset(
    body: &Brep,
    asks: &[(FaceId, Length)],
    between: Option<f64>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Planar>, OffsetError> {
    let mut reading = Reading::Stands(BTreeSet::new());
    let made = by_winding(body, asks, between, &mut reading, budget, cx);
    let (Err(refused), Some(mut along)) = (&made, reading.again()) else {
        return made;
    };
    if !is_refusal(refused) {
        return made;
    }
    // perf: the raw offset is made a second time, paid from the same budget, only where the first one was refused for
    // an edge that turned. Nothing was built of it.
    match by_winding(body, asks, between, &mut along, budget, cx) {
        Ok(Some(Planar::Solid(made))) => Ok(Some(Planar::Solid(made))),
        // A defect is no refusal, nor is a budget that ran out or a stop.
        Err(e) if !is_refusal(&e) => Err(e),
        _ => Err(refused.clone()),
    }
}

fn is_refusal(e: &OffsetError) -> bool {
    matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported)
}

/// [`planar_offset`] with the raw offset read one way. Tells `reading` for which edges that turned the body is
/// refused as it stands.
fn by_winding(
    body: &Brep,
    asks: &[(FaceId, Length)],
    between: Option<f64>,
    reading: &mut Reading,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Planar>, OffsetError> {
    let tol = body.resolution().zone().mm();
    let Some(ins) = inputs(body, asks) else {
        return Ok(None);
    };
    let told = told(body, &ins);
    if between.is_some() {
        spend(budget, cx.stop, 4 * ins.len())?;
    }
    let upright = between.is_some() && all_in(&ins) && upright(&ins.iter().map(|i| i.n));
    let Some(mut soup) = Soup::raw(
        body,
        &ins,
        tol,
        told,
        asks,
        between.is_some(),
        upright,
        reading,
        budget,
        cx.stop,
    )?
    else {
        return Ok(None);
    };
    if let Some(at) = soup.parts {
        return Ok(Some(Planar::Parts { at }));
    }
    if let Some(between) = between {
        match stages::split(&soup.swept, between, upright, tol, budget, cx.stop)? {
            stages::Split::Whole => {}
            stages::Split::At(at) => return Ok(Some(Planar::Closes { at })),
            stages::Split::Unordered => return Err(topology(asks)),
        }
        // Beside a face that stands, one that moves may be turned over with nothing closed: a slot's floor,
        // where the corner of a deeper slot comes out past the shallower one's side, is the roof there.
        if !(all_grow(&ins, tol) || upright && all_in(&ins)) {
            soup.swept.clear();
        }
    }
    let mut outs = Vec::new();
    let mut joins = Vec::new();
    // the points joined past `told` (PF3879), named and recorded as one join
    let mut points: Vec<Join> = soup.welded.iter().cloned().collect();
    let mut close: Vec<Vec3> = Vec::new();
    for g in soup.groups(tol, budget, cx.stop)? {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        let Level {
            faces: made,
            moved,
            shut,
            unsure,
        } = soup.faces_on(&g, tol, asks, budget, cx.stop)?;
        read(budget, unsure.len(), cx.stop)?;
        close.extend(unsure);
        if shut && made.is_empty() {
            joins.extend(soup.joined(&g, told));
        }
        if !made.is_empty() {
            joins.extend(soup.joined(&g, told));
            points.extend(soup.moved_on(&g, &moved, told));
        }
        outs.extend(made);
    }
    if outs.is_empty() {
        return Ok(Some(Planar::Empty));
    }
    // Taken along past the edges that closed, no face round one of them looks the other way: one that does has a corner
    // that ran on past where it closes, and bounds what is not there. A riser elsewhere may.
    if !soup.fronts.is_empty() {
        read(budget, outs.len(), cx.stop)?;
        let mut backs = outs.iter().filter(|o| o.back).flat_map(|o| &o.srcs);
        if backs.any(|s| soup.fronts.contains(s)) {
            return Err(topology(asks));
        }
    }
    let backs = soup.turned_over(&ins, &outs, &mut close, tol, reading, budget, cx.stop)?;
    let mut refused = None;
    for left in &soup.over {
        read(budget, outs.len(), cx.stop)?;
        // On the face's plane, from whatever source: the face of a piece may name none.
        let on = left.line.point(left.at);
        let there =
            |o: &&Out| (o.n.dot(on) - o.c).abs() <= tol && 1.0 - o.n.dot(left.out).abs() < SAME_DIR;
        for o in outs.iter().filter(there) {
            let mut turns = 0;
            for lp in &o.loops {
                read(budget, lp.len(), cx.stop)?;
                let at: Vec<Point2> = lp.iter().map(|&p| left.line.at(p)).collect();
                turns += wind(&at, left.at);
            }
            if turns != 0 {
                reading.wrong(left.edge);
                refused.get_or_insert_with(|| {
                    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                        faces: asks.iter().map(|a| a.0).chain([left.across]).collect(),
                        cause: None,
                    })
                });
            }
        }
    }
    if let Some(refused) = refused {
        return Err(refused);
    }
    let mut behind =
        |trimmed: &[shown::Trimmed]| behind(body, &ins, &outs, trimmed, asks, tol, budget, cx.stop);
    if let Err(refused) = behind(&soup.trimmed) {
        if is_refusal(&refused) && matches!(reading, Reading::Stands(_)) {
            // For which of them.
            for one in &soup.trimmed {
                match behind(std::slice::from_ref(one)) {
                    Ok(()) => {}
                    Err(e) if !is_refusal(&e) => return Err(e),
                    Err(_) => reading.wrong(one.at),
                }
            }
        }
        return Err(refused);
    }
    if let Some((at, back)) = soup.gave_way(body, (&ins, &outs), asks, tol, budget, cx.stop)? {
        reading.wrong(at);
        return Err(topology_at(asks, back));
    }
    let mut slabs = Slabs::of(body, &ins, &soup.ways, asks, budget, cx.stop)?;
    if let Some(slabs) = &mut slabs {
        slabs.since.clone_from(&soup.since);
        slabs.roofs.clone_from(&soup.roofs);
        slabs.staged = upright;
        slabs.gone.clone_from(&soup.gone);
    }
    let joined = !joins.is_empty() || !points.is_empty();
    let (mut built, settled) = assemble(
        body,
        &outs,
        [tol, told],
        joined,
        asks,
        slabs.as_ref(),
        budget,
        cx,
    )?;
    if let Some(slabs) = &slabs
        && slabs.lost_unsaid(body, &outs, asks, budget, cx.stop)?
    {
        return Err(topology(asks));
    }
    if let Planar::Solid(made) = &mut built {
        if still_there(&made.body, &backs, tol, budget, cx.stop)? {
            return Err(topology(asks));
        }
        made.roofs = soup
            .roofs
            .iter()
            .filter_map(|s| match s {
                Src::Step(e) => Some(*e),
                Src::Face(_) => None,
            })
            .collect();
    }
    // After all that says more: a lump there may look the way its faces do, so nothing in the body tells it.
    if let Some(face) = soup.unread {
        return Err(topology_at(asks, Src::Face(face)));
    }
    points.extend(settled);
    joins.extend(one_join(&points));
    noted(built, &joins, cx).map(Some)
}

/// The refusal of `asks` that names the face `at` with them.
fn topology_at(asks: &[(FaceId, Length)], at: Src) -> OffsetError {
    let at = match at {
        Src::Face(f) if asks.iter().all(|a| a.0 != f) => Some(f),
        _ => None,
    };
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces: asks.iter().map(|a| a.0).chain(at).collect(),
        cause: None,
    })
}

/// Refuses a move whose wall ran on behind the faces it passed, at an edge of two that stay which turned where
/// the wall trims them ([`shown::Turned::trimmed`]). The back of the face passed closes a wall that runs on past
/// one end. Past a second one it bounds what must not be there. Read from the turned edge on, where it lies in
/// the raw offset, not by planes: another face on the same plane tells nothing.
/// - The backs of both its faces have one stretch of it in common.
/// - The back of one has a stretch of it, but not its end that stayed: the wall left the body there and came
///   out again farther off.
/// - The back of one starts at that end, and goes on beyond a further face that stays, where nothing of the
///   face itself is left ([`beyond`]).
///
/// # Errors
///
/// `TopologyChanges` for the first two, naming one of the edge's faces; [`MoveRefusal::PassesEnd`] for the
/// third, naming the two passed; the budget's exhaustion and the stop.
fn behind(
    body: &Brep,
    ins: &[In],
    outs: &[Out],
    trimmed: &[shown::Trimmed],
    asks: &[(FaceId, Length)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    if trimmed.is_empty() {
        return Ok(());
    }
    let names = |of: FaceId| {
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            faces: asks.iter().map(|a| a.0).chain([of]).collect(),
            cause: None,
        })
    };
    read(budget, outs.len(), stop)?;
    let backs: Vec<&Out> = outs.iter().filter(|o| o.back).collect();
    for &shown::Trimmed {
        pair, edge, foot, ..
    } in trimmed
    {
        if backs.is_empty() {
            break;
        }
        read(budget, ins.len(), stop)?;
        let [Some(f), Some(g)] = pair.map(|id| ins.iter().find(|i| i.id == id)) else {
            continue;
        };
        // The backs of each that have a stretch of the edge, with the stretches.
        let mut at = [Vec::new(), Vec::new()];
        for (at, i) in at.iter_mut().zip([f, g]) {
            read(budget, backs.len(), stop)?;
            for &o in backs.iter().filter(|o| o.lies_on(-i.n, -i.h, tol)) {
                let shared = o.shares(edge, tol, budget, stop)?;
                if !shared.is_empty() {
                    at.push((o, shared));
                }
            }
        }
        let [of_f, of_g] = &at;
        for (_, a) in of_f {
            for (_, b) in of_g {
                for &a in a {
                    read(budget, b.len(), stop)?;
                    if b.iter().any(|&b| common(a, b, tol).is_some()) {
                        return Err(names(g.id));
                    }
                }
            }
        }
        let Some(foot) = foot else {
            continue;
        };
        for (i, at) in [(f, of_f), (g, of_g)] {
            for &(back, _) in at {
                let mut starts = false;
                for some in back.loops.iter().flat_map(|l| l.chunks(CORNERS)) {
                    read(budget, some.len(), stop)?;
                    starts |= some.iter().any(|&p| (p - foot).length() <= tol);
                }
                if !starts {
                    return Err(names(i.id));
                }
                if let Some(e) = beyond(body, back, i, edge, foot, ins, outs, tol, budget, stop)? {
                    let faces = asks.iter().map(|a| a.0).chain([i.id, e]).collect();
                    return Err(OffsetError::Local(MoveRefusal::PassesEnd { faces }.into()));
                }
            }
        }
    }
    Ok(())
}

/// The last face that stays beyond which `back`, a back of `own`, goes on from a side they share, or `None`
/// where something of `own` is left. Read along the outline of `back` as far as it is that of `own` in `body`:
/// from `foot`, the end of the turned `edge` that stayed, away from that edge. What is left of `own` has a
/// corner on that way. What the back meets farther off, a cavity or a bay with a side on the same plane, is not
/// come to.
#[allow(clippy::too_many_arguments)]
fn beyond(
    body: &Brep,
    back: &Out,
    own: &In,
    edge: [Vec3; 2],
    foot: Vec3,
    ins: &[In],
    outs: &[Out],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, OffsetError> {
    let near = |p: Vec3, q: Vec3| (p - q).length() <= tol;
    // The outline from the foot on, the way that does not go along the edge.
    let mut way = Vec::new();
    for l in &back.loops {
        read(budget, l.len(), stop)?;
        let Some(at) = l.iter().position(|&p| near(p, foot)) else {
            continue;
        };
        way.extend(l.iter().cycle().skip(at).take(l.len() + 1).copied());
        if let [p, q, ..] = *way
            && common(edge, [p, q], tol).is_some()
        {
            way.reverse();
        }
        break;
    }
    read(budget, outs.len(), stop)?;
    let left: Vec<&Out> = (outs.iter())
        .filter(|o| !o.back && o.lies_on(own.n, own.h, tol))
        .collect();
    let mut had = Vec::new();
    for l in body
        .face(own.id)
        .into_iter()
        .flat_map(scx_brep::Face::loops)
    {
        for u in l.uses() {
            read(budget, 1, stop)?;
            had.push([u.start(), u.end()].map(|v| v.point().to_vec()));
        }
    }
    let mut last = None;
    for (&p, &q) in way.iter().zip(way.iter().skip(1)) {
        read(budget, 1 + had.len(), stop)?;
        if common(edge, [p, q], tol).is_some()
            || !had.iter().any(|&s| common(s, [p, q], tol).is_some())
        {
            break;
        }
        for some in (left.iter().flat_map(|o| &o.loops)).flat_map(|l| l.chunks(CORNERS)) {
            read(budget, 2 * some.len(), stop)?;
            if some.iter().any(|&c| near(c, p) || near(c, q)) {
                return Ok(None);
            }
        }
        read(budget, outs.len(), stop)?;
        let on = |n: Vec3, c: f64| [p, q].iter().all(|&p| (n.dot(p) - c).abs() <= tol);
        for o in outs.iter().filter(|o| !o.back && on(o.n, o.c)) {
            read(budget, ins.len(), stop)?;
            let stays = |e: &&In| e.d == 0.0 && o.lies_on(e.n, e.h, tol);
            let Some(e) = ins.iter().find(stays) else {
                continue;
            };
            let mut past = false;
            for some in back.loops.iter().flat_map(|l| l.chunks(CORNERS)) {
                read(budget, some.len(), stop)?;
                past |= some.iter().any(|&p| o.n.dot(p) - o.c > tol);
            }
            if past && !o.shares([p, q], tol, budget, stop)?.is_empty() {
                last = Some(e.id);
            }
        }
    }
    Ok(last)
}

/// Adds to `found` the stretches of `edge` that the sides of the loop have whose corners `at` reads off `l`,
/// each side charged before it is read and [`CORNERS`] at most at a time.
fn stretches<T>(
    l: &[T],
    at: impl Fn(&T) -> Vec3,
    edge: [Vec3; 2],
    tol: f64,
    found: &mut Vec<[Vec3; 2]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    let mut last = None;
    for some in l.chunks(CORNERS) {
        read(budget, some.len(), stop)?;
        let Some(mut from) = last.or_else(|| l.last().map(&at)) else {
            break;
        };
        for p in some {
            let to = at(p);
            found.extend(common(edge, [from, to], tol));
            from = to;
        }
        last = Some(from);
    }
    Ok(())
}

/// The stretch that two sides on one line have in common, where it is longer than `tol`.
fn common(a: [Vec3; 2], b: [Vec3; 2], tol: f64) -> Option<[Vec3; 2]> {
    let long = |s: [Vec3; 2]| (s[1] - s[0]).length();
    // The line of the longer one tells where the other lies.
    let ([p, q], b) = if long(a) < long(b) { (b, a) } else { (a, b) };
    let long = (q - p).length();
    if long <= tol {
        return None;
    }
    let way = (q - p) * (1.0 / long);
    let [s, t] = b.map(|x| way.dot(x - p));
    if (b.iter().zip([s, t])).any(|(&x, s)| (x - p - way * s).length() > tol) {
        return None;
    }
    let (from, to) = (s.min(t).max(0.0), s.max(t).min(long));
    (to - from > tol).then(|| [p + way * from, p + way * to])
}

/// `built` with each join recorded on its body and named in its warnings.
fn noted(built: Planar, joins: &[Join], cx: &mut Cx<'_>) -> Result<Planar, OffsetError> {
    let Planar::Solid(solid) = built else {
        return Ok(built);
    };
    if joins.is_empty() {
        return Ok(Planar::Solid(solid));
    }
    // perf: only where planes the inputs tell apart were joined: one edit that touches no
    // entity (the records noted, the body finished again), PF3513.
    let Made {
        body: brep,
        changes,
        mut warnings,
        roofs,
    } = *solid;
    let mut draft = brep.edit();
    for j in joins {
        draft.note_removed(j.removed);
        warnings.extend(j.on.iter().map(|&entity| Warning {
            entity,
            kind: WarningKind::FeatureRemoved { how: j.removed.how },
        }));
    }
    warnings.sort();
    warnings.dedup();
    // Only the records change: no entity is touched, so the changes stand as they are.
    let brep = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?
        .0;
    Ok(Planar::Solid(Box::new(Made {
        body: brep,
        changes,
        warnings,
        roofs,
    })))
}

/// How far a distance read off the raw offset's rounded copies may stand from the true one:
/// the rounding of copies of the largest coordinate the raw offset can reach (the body's,
/// moved by at most the largest distance asked). A join within it moves nothing the inputs
/// tell apart.
fn told(body: &Brep, ins: &[In]) -> f64 {
    let far = body
        .vertices()
        .map(|v| {
            let p = v.point();
            p.x.abs().max(p.y.abs()).max(p.z.abs())
        })
        .fold(0.0, f64::max);
    let d = ins.iter().map(|i| i.d.abs()).fold(0.0, f64::max);
    rounding_of_copies(far + d).mm()
}

/// A join of planes a told-apart distance apart, under the zone ([`Soup::joined`]), or of
/// points ([`Soup::weld`], [`Soup::moved_on`], PF3879): the faces and step edges whose
/// polygons lie on it, and the record bounding it.
#[derive(Debug, Clone)]
struct Join {
    on: Vec<Entity>,
    removed: Removed,
}

/// `joins` as one join, if any: their faces and step edges, and their areas and bounds
/// summed, rounded up.
fn one_join(joins: &[Join]) -> Option<Join> {
    let first = joins.first()?;
    let mut on: Vec<Entity> = joins.iter().flat_map(|j| j.on.iter().copied()).collect();
    on.sort_unstable();
    on.dedup();
    let up = 1.0 + gamma(joins.len());
    Some(Join {
        on,
        removed: Removed {
            how: first.removed.how,
            area: joins.iter().map(|j| j.removed.area).sum::<f64>() * up,
            bound: joins.iter().map(|j| j.removed.bound).sum::<f64>() * up,
            owed: None,
        },
    })
}

/// How far a wall goes, in zones, for the strips that close on its way to be read ([`strips_close`]): 0.04 mm. On a
/// shorter way one strip follows another within a few zones too often, and the stages cannot tell which is first.
const FOIL: f64 = 4096.0;

/// How far a point stands from a slab's bounds, in zones, to count as inside it. It must
/// exceed how far a plane of the result may stand from the bound it is meant to lie on: one
/// zone where [`Soup::groups`] joined its plane to another's, one where [`Builder::plane`]
/// did, one where a body's neighbouring faces were read as one plane, and rounding. Ten is
/// three times that.
const SLAB_PAD: f64 = 10.0;

/// How far into a result face's material its slabs are asked, in zones. A face on a slab's
/// far bound must be told by its side of it: the point must clear [`SLAB_PAD`] and the three
/// zones that pad allows for, so more than 13. At 100 a slab is read from 110 zones deep; a
/// thinner wall has no slab that holds a point, so no shell is dropped for it.
const SLAB_PROBE: f64 = 100.0;

/// The inward faces' removal slabs, for an offset with no outward distance: the points a face
/// passes over on its way, its corners going where its neighbours' planes, moved or kept, lead
/// them. No point of the offset lies in one, so a shell of the winding's result inside one is a
/// cell turned inside out twice (winding one again), not solid. Beside a kept wall that leans, the
/// points square under the face are not those: the wall runs on through them, with the body
/// behind it (row `PF10121`).
struct Slabs {
    faces: Vec<Slab>,
    /// The solid each face of the body bounds.
    of_face: BTreeMap<FaceId, RegionId>,
    tol: f64,
    /// Whether the move is made in stages between upright walls, and what is left of the stock may be [`thin`].
    staged: bool,
    /// Where the raw offset was taken along ([`again`]), the part of the move at which the first edge of a face
    /// closed. Up to there its slab is as wide as the face on its way. From there on the corners go on as if that
    /// edge had not closed, past one another, and what they go round is no part of what the face went through.
    since: BTreeMap<FaceId, f64>,
    /// The roofs corners left under walls they passed ([`Roof`]). Each goes along with its floor, so what was under it
    /// on the way is stock again above it.
    roofs: BTreeSet<Src>,
    /// The faces used up on the way ([`Soup::gone`]): their corners as they go here say nothing of what is left.
    gone: BTreeSet<FaceId>,
}

/// A face's plane (outward `n . x = h`), depth, frame and loops in its frame, each corner with how
/// far it goes in the frame by the whole depth.
///
/// A corner's place at a depth is read by the share of the whole depth, which is right for the meet of
/// three planes until their order round it changes. The corners are those of the raw offset, so one
/// that parts into an edge goes as its two ends do (row `PF10982`); one of more than three edges that
/// stands off its planes ([`ON`]) is held square under itself.
struct Slab {
    face: FaceId,
    /// The solid it takes from.
    of: RegionId,
    n: Vec3,
    h: f64,
    depth: f64,
    o: Vec3,
    x: Vec3,
    y: Vec3,
    loops: Vec<Vec<(Point2, Vec2)>>,
}

impl Slab {
    /// Whether the face, one loop, still winds the way it did at the end of its way, by more than its
    /// corners are held to.
    fn left(&self, tol: f64) -> bool {
        let [ring] = self.loops.as_slice() else {
            return false;
        };
        let around = |part: f64| {
            let at: Vec<Point2> = ring.iter().map(|&(p, by)| p + by * part).collect();
            let from = at.first().copied().unwrap_or(Point2::ORIGIN);
            let sides = at.iter().zip(at.iter().cycle().skip(1));
            sides.fold((0.0, 0.0), |(area, long), (&p, &q)| {
                let (a, b) = (p - from, q - from);
                (
                    area + 0.5 * (a.x * b.y - a.y * b.x),
                    long + (q - p).length(),
                )
            })
        };
        let ((was, _), (area, long)) = (around(0.0), around(1.0));
        area * was.signum() > long * tol * 1e-3
    }

    /// Whether two of the face's neighbours that share no edge in `body` meet, along the
    /// plane it goes to, in the faces `made` of each.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]: every pair of sides on the plane is charged;
    /// [`OffsetError::Stopped`].
    fn closed_over(
        &self,
        body: &Brep,
        made: &BTreeMap<FaceId, Vec<&Out>>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let round = |f: FaceId, budget: &mut Budget| {
            let mut at: BTreeSet<FaceId> = BTreeSet::new();
            for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                read(budget, 1, stop)?;
                at.extend(u.edge().fins().map(|x| x.face).filter(|&g| g != f));
            }
            Ok::<_, OffsetError>(at)
        };
        let on = |v: Vec3| (self.h - self.n.dot(v) - self.depth).abs() <= tol;
        // The sides each neighbour has on the plane, and the neighbours of each that has one.
        let mut sides: Vec<Side> = Vec::new();
        let mut beside: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
        for f in round(self.face, budget)? {
            let before = sides.len();
            for l in made.get(&f).into_iter().flatten().flat_map(|o| &o.loops) {
                read(budget, l.len(), stop)?;
                let ends = l.iter().zip(l.iter().cycle().skip(1));
                let ends = ends.filter(|e| on(*e.0) && on(*e.1));
                sides.extend(ends.map(|(&a, &b)| (f, a, b)));
            }
            if sides.len() > before {
                beside.insert(f, round(f, budget)?);
            }
        }
        shared_by_strangers(&sides, &beside, tol, budget, stop)
    }
}

/// A side of a face of the result: the face of the body it is made of, and its ends.
type Side = (FaceId, Vec3, Vec3);

/// How many pairs of sides are compared between two polls of the stop.
const PAIRS: usize = 1024;

/// Whether two of `sides` are one, of two faces that are not `beside` each other. Every pair is
/// charged before it is read, [`PAIRS`] at most at a time.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn shared_by_strangers(
    sides: &[Side],
    beside: &BTreeMap<FaceId, BTreeSet<FaceId>>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let same = |a: Vec3, b: Vec3| (a - b).length() <= tol;
    let mut rest = sides;
    while let Some((&(p, a, b), others)) = rest.split_first() {
        rest = others;
        let near = beside.get(&p);
        for some in others.chunks(PAIRS) {
            read(budget, some.len(), stop)?;
            if same(a, b) {
                continue;
            }
            let shared = some.iter().any(|&(q, c, d)| {
                p != q
                    && (same(a, d) && same(b, c) || same(a, c) && same(b, d))
                    && !near.is_some_and(|n| n.contains(&q))
            });
            if shared {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

impl Slabs {
    /// `None` when some distance is outward or none inward. `ways` are the faces' loops as the raw
    /// offset takes them; each face is charged its corners.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn of(
        body: &Brep,
        ins: &[In],
        ways: &[(FaceId, Way)],
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, OffsetError> {
        if asks.iter().any(|a| a.1.mm() > 0.0) || asks.iter().all(|a| a.1.mm() == 0.0) {
            return Ok(None);
        }
        let planes: BTreeMap<FaceId, &In> = ins.iter().map(|i| (i.id, i)).collect();
        let mut loops_of: BTreeMap<FaceId, Vec<&Way>> = BTreeMap::new();
        for (f, way) in ways {
            loops_of.entry(*f).or_default().push(way);
        }
        let mut faces = Vec::new();
        for face in body.faces() {
            let Some(me) = planes.get(&face.id()) else {
                continue;
            };
            if me.d >= 0.0 {
                continue;
            }
            read(budget, face.uses().count(), stop)?;
            let o = me.n * me.h;
            let hint = if me.n.x.abs() < 0.6 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let Some(frame) = Frame::new(o.to_point(), me.n, hint) else {
                return Ok(None);
            };
            let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
            let flat = |v: Vec3| Vec2::new(v.dot(x), v.dot(y));
            let loops = loops_of
                .get(&face.id())
                .into_iter()
                .flatten()
                .map(|way| {
                    way.iter()
                        .map(|&(p, to)| (Point2::ORIGIN + flat(p - o), flat(to - p)))
                        .collect()
                })
                .collect();
            faces.push(Slab {
                face: face.id(),
                of: me.of,
                n: me.n,
                h: me.h,
                depth: -me.d,
                o,
                x,
                y,
                loops,
            });
        }
        Ok(Some(Self {
            faces,
            of_face: ins.iter().map(|i| (i.id, i.of)).collect(),
            tol: body.resolution().zone().mm(),
            staged: false,
            since: BTreeMap::new(),
            roofs: BTreeSet::new(),
            gone: BTreeSet::new(),
        }))
    }

    /// Whether a face that has something left at the plane it was asked to go to is in none of
    /// `outs`, its neighbours closed over it there: a strip thinner than the resolution, which
    /// nothing names, as the face does not close by the end of the move
    /// ([`crate::used_up::End::closing`]). Read off its corners, so that it does not count where a loop
    /// starts.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn lost_unsaid(
        &self,
        body: &Brep,
        outs: &[Out],
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let mut end = crate::used_up::End::of(body, asks);
        let mut made: BTreeMap<FaceId, Vec<&Out>> = BTreeMap::new();
        for o in outs {
            read(budget, o.srcs.len(), stop)?;
            for s in &o.srcs {
                if let Src::Face(f) = s {
                    made.entry(*f).or_default().push(o);
                }
            }
        }
        for f in &self.faces {
            let corners = f.loops.iter().map(Vec::len).sum::<usize>();
            read(budget, corners, stop)?;
            if made.contains_key(&f.face)
                || self.gone.contains(&f.face)
                || !f.left(self.tol)
                || !f.closed_over(body, &made, self.tol, budget, stop)?
            {
                continue;
            }
            // The closing looks each neighbour up among the asks.
            read(budget, corners.saturating_mul(asks.len()), stop)?;
            if let Some(face) = body.face(f.face)
                && end.closing(face, false, budget, stop)?.is_none()
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether `q` lies inside some face's removal slab, clear of its bounds: of a face of one of the
    /// solids `of`, as a solid beside it loses nothing there (row PF9262), or of any where `of` has none.
    /// Under a `roof` ([`Self::roofs`]) it is not told.
    /// In one read past the part at which an edge of the face closed ([`Self::since`]) alone, it is not told.
    /// A slab is charged a unit, and its corners where `q` is within its depth.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn holds(
        &self,
        q: Vec3,
        of: &BTreeSet<RegionId>,
        roof: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Inside, OffsetError> {
        let pad = SLAB_PAD * self.tol;
        let near = |f: &&Slab| of.is_empty() || of.contains(&f.of);
        read(budget, self.faces.len(), stop)?;
        let mut inside = Inside::No;
        for f in self.faces.iter().filter(near) {
            let depth = f.h - f.n.dot(q);
            if depth <= pad || depth >= f.depth - pad {
                continue;
            }
            let p = q - f.o;
            let at = Point2::new(p.dot(f.x), p.dot(f.y));
            let part = depth / f.depth;
            let mut round = 0;
            for l in &f.loops {
                round += wind_paid(l, |&(p, by)| p + by * part, at, budget, stop)?;
            }
            if round != 0 {
                if !roof && self.since.get(&f.face).is_none_or(|&at| part < at) {
                    return Ok(Inside::Yes);
                }
                inside = Inside::Untold;
            }
        }
        Ok(inside)
    }
}

/// Whether a place lies in a removal slab ([`Slabs::holds`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Inside {
    Yes,
    No,
    Untold,
}

/// Whether `body` and `asks` are this path's input: every face a plane with solid on one side,
/// every edge a line between two faces ([`inputs`]).
pub(crate) fn takes(body: &Brep, asks: &[(FaceId, Length)]) -> bool {
    takes_counted(body, asks, &mut || Some(()))
}

/// The same eligibility check inside a metered probe. Stop before
/// reading the next face or edge if the caller runs out of work.
pub(crate) fn takes_counted(
    body: &Brep,
    asks: &[(FaceId, Length)],
    tick: &mut dyn FnMut() -> Option<()>,
) -> bool {
    let far = |f| asks.iter().find(|a| a.0 == f).map_or(0.0, |a| a.1.mm());
    visit_inputs(body, far, tick, |_| {}).is_some()
}

/// Whether every face of `body` is a plane with solid on one side and every edge a line between two
/// faces, as for [`takes`], each paid for before it is read.
pub(crate) fn all_flat(body: &Brep, meter: &mut scx_local::Meter<'_>) -> Result<bool, LocalError> {
    for face in body.faces() {
        meter.spend(1)?;
        let solid = |side| face.shell(side).region().is_solid();
        if !matches!(face.surface(), Surface::Plane(_))
            || solid(FaceSide::Front) == solid(FaceSide::Back)
        {
            return Ok(false);
        }
    }
    for edge in body.edges() {
        meter.spend(1)?;
        let mut fins = edge.fins().map(|f| f.face);
        let two =
            matches!((fins.next(), fins.next(), fins.next()), (Some(a), Some(b), None) if a != b);
        if !two || !is_line(edge) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// What closes on the way as every face of `body` but the open ones goes by `asks`, where a strip of its walls
/// does ([`stages::strips_close`]): the faces do not keep their loops then, though each can be drawn with
/// them. `None` where no strip closes, where the stages cannot tell what comes first ([`stages::Split::Unordered`]),
/// so that such a move is made as any other, where it is no longer than [`FOIL`], where a face goes out (a wall put
/// round a body, a lump that grows: those go the way they did before), or where `body` is not this path's input.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`]; a defect. A raw offset that is refused closes
/// nothing here: the routes that ask go on as for any other body, to their own refusals.
///
/// perf: the raw offset is made here to be asked and once more by the route it is chosen for.
pub(crate) fn strips_close(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<stages::Closing>, OffsetError> {
    let Some(ins) = inputs_paid(body, asks, budget, stop)? else {
        return Ok(None);
    };
    spend(budget, stop, 4 * ins.len())?;
    if !all_in(&ins) || !upright(&ins.iter().map(|i| i.n)) {
        return Ok(None);
    }
    let tol = body.resolution().zone().mm();
    let far = ins.iter().map(|i| i.d.abs()).fold(0.0, f64::max);
    if far <= FOIL * tol {
        return Ok(None);
    }
    let reading = &mut Reading::Stands(BTreeSet::new());
    let told = told(body, &ins);
    match Soup::raw(
        body, &ins, tol, told, asks, true, true, reading, budget, stop,
    ) {
        Ok(Some(soup)) => {
            let closing = stages::strips_close(&soup.swept, tol, budget, stop)?;
            if closing.is_some()
                && let stages::Split::Unordered =
                    stages::split(&soup.swept, 0.5, true, tol, budget, stop)?
            {
                return Ok(None);
            }
            Ok(closing)
        }
        Ok(None) => Ok(None),
        Err(e) if e.declines() => Ok(None),
        Err(e) => Err(e),
    }
}

/// Each face's outward plane and distance, or `None` when a face is not a plane with solid
/// on one side, or an edge is not a line between two faces.
fn inputs(body: &Brep, asks: &[(FaceId, Length)]) -> Option<Vec<In>> {
    inputs_ticked(body, asks, || Some(()))
}

/// [`inputs`], with each asked distance, each face and each edge paid for before it is looked at.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`]: neither says anything of the body.
fn inputs_paid(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<In>>, OffsetError> {
    let mut ended = Ok(());
    let ins = inputs_ticked(body, asks, || {
        ended = read(budget, 1, stop);
        ended.is_ok().then_some(())
    });
    ended.map(|()| ins)
}

/// [`inputs`], ended where `tick`, asked before each thing read, gives `None`.
fn inputs_ticked(
    body: &Brep,
    asks: &[(FaceId, Length)],
    mut tick: impl FnMut() -> Option<()>,
) -> Option<Vec<In>> {
    let mut far = BTreeMap::new();
    for (f, d) in asks {
        tick()?;
        far.entry(*f).or_insert_with(|| d.mm());
    }
    let mut ins = Vec::new();
    let far = |f| far.get(&f).copied().unwrap_or(0.0);
    visit_inputs(body, far, tick, |item| ins.push(item))?;
    Some(ins)
}

// A probe needs only the verdict. Share the walk with the constructor
// without collecting planes or allocating a list of fins for each edge.
fn visit_inputs(
    body: &Brep,
    far: impl Fn(FaceId) -> f64,
    mut tick: impl FnMut() -> Option<()>,
    mut emit: impl FnMut(In),
) -> Option<()> {
    for face in body.faces() {
        tick()?;
        let Surface::Plane(pl) = face.surface() else {
            return None;
        };
        let solid = |side| face.shell(side).region().is_solid();
        let z = pl.frame().z().as_vec();
        let (n, side) = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => (z, FaceSide::Back),
            (true, false) => (-z, FaceSide::Front),
            _ => return None,
        };
        let d = far(face.id());
        emit(In {
            id: face.id(),
            of: face.shell(side).region().id(),
            n,
            h: n.dot(pl.frame().origin().to_vec()),
            d,
        });
    }
    for edge in body.edges() {
        tick()?;
        let mut fins = edge.fins();
        if !is_line(edge) || fins.len() != 2 || fins.next()?.face == fins.next()?.face {
            return None;
        }
    }
    Some(())
}

fn is_line(edge: Edge<'_>) -> bool {
    matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}

/// Whether `asks` grow the whole body of planes, or shrink it, at one speed for each direction: every
/// face moves, all out or all in, and faces that look the same way go equally far. Only then, and where
/// [`in_stages`] says so, is a move made in stages ([`stages`], row PF8509).
///
/// A face that is gone on the way is then gone for good, since nothing that looks its way goes further
/// and could bring its place back, so a body cleaned on the way goes on as the whole does. The
/// distances need not be the widths of one convex shape. 1 along x and y with 4 along the line
/// between them is let in, though no such shape has it, and so is a bevel that a corner overtakes: what
/// counts is which faces are left, not a shape that sweeps.
///
/// Where faces that look the same way go by distances of their own, each is to end at its place in
/// one go. A body cleaned on the way would give a face that is only passed, a void's floor under a
/// floor pushed down, a place of its own to go on from, and the result would hold it. The step
/// between the two is silent: a hole closes where every distance is alike within the zone, and is
/// left open, turned inside out, where one is a little more than the zone off (row PF9262).
pub(crate) fn grows(body: &Brep, asks: &[(FaceId, Length)]) -> bool {
    inputs(body, asks).is_some_and(|ins| all_grow(&ins, body.resolution().zone().mm()))
}

/// [`grows`] of the faces as read.
fn all_grow(ins: &[In], tol: f64) -> bool {
    let one_way = ins.iter().all(|i| i.d > tol) || ins.iter().all(|i| i.d < -tol);
    let far = |f: fn(f64, f64) -> f64, from: f64| ins.iter().map(|i| i.d).fold(from, f);
    if !one_way || far(f64::max, f64::NEG_INFINITY) - far(f64::min, f64::INFINITY) <= tol {
        return one_way;
    }
    let mut ways = Ways::default();
    ins.iter()
        .all(|i| (ways.first(i.n, i.d) - i.d).abs() <= tol)
}

/// Whether every one of the planes `normals` stands along or across one of three axes, to [`SQUARE`]: the first normal,
/// the first one after it that is not parallel to it, and the direction square to both. So it is for the walls of a
/// block with upright slots or bars, in any place. Where one leans, two walls that close on the way may do so from one
/// end on, and what a strip leaves ([`stages`]) is not read there: such a body goes the way it did before (#2899).
///
/// Of two planes that are not parallel one lies across the direction sought, or both along it, so it is one of their
/// normals or square to both. The axes are taken from those two as they are, not fitted to all: of normals that stray by
/// about [`SQUARE`], the order can decide.
pub(crate) fn upright(normals: &(impl Iterator<Item = Vec3> + Clone)) -> bool {
    let mut left = normals.clone();
    let Some(a) = left.next() else {
        return false;
    };
    let Some(b) = left.find(|n| a.cross(*n).length() > SQUARE) else {
        return true;
    };
    let Some(both) = a.cross(b).normalized() else {
        return false;
    };
    [a, b, both.as_vec()].into_iter().any(|d| {
        let mut all = normals.clone();
        all.all(|n| n.dot(d).abs() <= SQUARE || n.cross(d).length() <= SQUARE)
    })
}

/// Whether no face goes out: a wall inward, with the open faces standing.
fn all_in(ins: &[In]) -> bool {
    ins.iter().all(|i| i.d <= 0.0)
}

/// Directions, each kept once with the value it first came with, by the cell of a grid [`SAME_DIR`] wide.
/// Two in one cell are the same, so a cell holds one, and one direction is looked for in 27 cells.
#[derive(Default)]
struct Ways(BTreeMap<[i64; 3], (usize, Vec3, f64)>);

impl Ways {
    /// The value of the first direction that is the same as `n`; `d`, kept with `n`, where it is new.
    fn first(&mut self, n: Vec3, d: f64) -> f64 {
        #[expect(clippy::cast_possible_truncation, reason = "a unit vector's parts")]
        let at = [n.x, n.y, n.z].map(|x| (x / SAME_DIR).floor() as i64);
        let [x, y, z] = at.map(|c| [c - 1, c, c + 1]);
        let cells = (x.into_iter()).flat_map(|x| y.map(|y| z.map(|z| [x, y, z])));
        let same = (cells.flatten())
            .filter_map(|c| self.0.get(&c))
            .filter(|w| (w.1 - n).max_dimension() <= SAME_DIR)
            .min_by_key(|w| w.0);
        if let Some(w) = same {
            return w.2;
        }
        let next = self.0.len();
        self.0.insert(at, (next, n, d));
        d
    }
}

/// A loop's corners before the move, each with where the raw offset takes it.
type Way = Vec<(Vec3, Vec3)>;

/// A loop of the body as given: its corners, numbered, round the face's outward normal.
struct Ring {
    ids: Vec<usize>,
    pts: Vec<Vec3>,
    src: Src,
    of: RegionId,
    n: Vec3,
}

/// The body as given, for a move all one way ([the module](self)): what is left of it moved in
/// lies in it, and moved out holds it.
struct Given {
    /// Whether the faces go out.
    out: bool,
    rings: Vec<Ring>,
}

/// What the result has on one plane.
struct Level {
    faces: Vec<Out>,
    moved: Moved,
    /// Whether two faces come to lie on each other here with stock on both sides, or none: nothing
    /// is left of either, nor of what was between them.
    shut: bool,
    /// The corners round what is too narrow to be read together with the body as given, and would have been changed.
    unsure: Vec<Vec3>,
}

/// How much of the resolution a corner may be off its planes and still count as on them: far over the
/// rounding, 1e-11 mm at 1e5 mm from the origin.
const ON: f64 = 1.0 / 64.0;

/// How many zones apart planes are told from each other where the body as given is read together with
/// the raw offset: each of the two joins what is a zone apart, and so does the arrangement.
const APART: f64 = 4.0;

impl Given {
    /// `None` where some go in and some out, and where a corner is not where its planes meet ([`placed`]), as one that
    /// a step before joined may be: laid over the raw offset, which stands on the planes, that would cut slivers off
    /// it.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each face charged its corners, and each corner once its edges and what planes of it
    /// may meet; [`OffsetError::Stopped`].
    fn of(
        body: &Brep,
        ins: &[In],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, OffsetError> {
        read(budget, ins.len(), stop)?;
        let out = ins.iter().all(|i| i.d >= 0.0);
        if !out && ins.iter().any(|i| i.d > 0.0) {
            return Ok(None);
        }
        let mut ids: BTreeMap<VertexId, usize> = BTreeMap::new();
        let planes: BTreeMap<FaceId, &In> = ins.iter().map(|i| (i.id, i)).collect();
        let mut rings = Vec::new();
        for face in body.faces() {
            read(budget, face.uses().count(), stop)?;
            let (Some(me), Surface::Plane(pl)) = (planes.get(&face.id()), face.surface()) else {
                return Ok(None);
            };
            let turned = pl.frame().z().as_vec().dot(me.n) < 0.0;
            for l in face.loops() {
                let mut round: Vec<(usize, Vec3)> = Vec::new();
                for u in l.uses() {
                    let v = u.start();
                    let next = ids.len();
                    let id = *ids.entry(v.id()).or_insert(next);
                    if id == next && !placed(v, &planes, tol, budget, stop)? {
                        return Ok(None);
                    }
                    let p = v.point().to_vec();
                    round.push((id, p));
                }
                if turned {
                    round.reverse();
                }
                let (ids, pts) = round.into_iter().unzip();
                rings.push(Ring {
                    ids,
                    pts,
                    src: Src::Face(face.id()),
                    of: me.of,
                    n: me.n,
                });
            }
        }
        Ok(Some(Self { out, rings }))
    }

    /// What stands there of what the raw offset winds as stock, `was` stock before.
    const fn keeps(&self, now: bool, was: bool) -> bool {
        if self.out { now || was } else { now && was }
    }
}

/// Whether the corner `v` is on its planes, by [`ON`] of `tol`. Or four of them pass it so near that a step before made
/// one corner of the two they have, and any three of them meet less than `tol` from it: then whatever is cut off the
/// raw offset along it is no corner of its own.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn placed(
    v: scx_brep::Vertex<'_>,
    planes: &BTreeMap<FaceId, &In>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    read(budget, v.edges().count(), stop)?;
    let p = v.point().to_vec();
    let mut round: BTreeMap<FaceId, (Vec3, f64)> = BTreeMap::new();
    for f in v.edges().flat_map(|e| e.fins().map(|x| x.face)) {
        let Some(i) = planes.get(&f) else {
            return Ok(false);
        };
        round.insert(f, (i.n, i.h));
    }
    if round.values().all(|i| (i.0.dot(p) - i.1).abs() <= tol * ON) {
        return Ok(true);
    }
    let round: Vec<(Vec3, f64)> = round.into_values().collect();
    let &[a, b, c, d] = round.as_slice() else {
        return Ok(false);
    };
    read(budget, 4, stop)?;
    let near =
        |x: (Vec3, f64), y, z| meet3(x, y, z).is_some_and(|m| (m - p).length() < tol * (1.0 - ON));
    Ok(near(a, b, c) && near(a, b, d) && near(a, c, d) && near(b, c, d))
}

/// Whether what closes on the way is looked for in the move `asks` of `body` ([`stages`]): where [`grows`] says
/// so, and with `out` also where the faces that move all go out equally far and the others stand.
///
/// Such a body only grows (row `PF11527`: a shell walled outward with a face open, a pocket's filling with
/// its cap standing). What has closed is stock for good, and a face that stands and is covered on the
/// way, by a wall that ran over it, stays covered. So the move is made in stages as [`grows`] has it.
/// Not for the faces of an Offset Face: there each ends at its own place (`crate::gone`).
///
/// The faces, edges and asks are read once, and paid for before.
///
/// # Errors
///
/// A stop or an exhausted budget.
pub(crate) fn in_stages(
    body: &Brep,
    asks: &[(FaceId, Length)],
    out: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let all = body.faces().len() + body.edges().len() + asks.len();
    let work = &mut crate::caps::Work { budget, stop };
    crate::features::pay(work, u64::try_from(all).unwrap_or(u64::MAX))?;
    let tol = body.resolution().zone().mm();
    let Some(ins) = inputs(body, asks) else {
        return Ok(false);
    };
    let Some(first) = asks.first().map(|a| a.1.mm()) else {
        return Ok(false);
    };
    let beside = out && first > tol && asks.iter().all(|a| (a.1.mm() - first).abs() <= tol);
    Ok(beside || all_grow(&ins, tol))
}

/// A plane's key: a moved face's plane or an edge's step plane, deduplicated by geometry.
type Key = usize;

/// The raw offset: planes by key, corners by the keys they meet at, polygons.
struct Soup {
    planes: Vec<Pl>,
    points: Vec<Vec3>,
    /// How far off each point may be by rounding.
    offs: Vec<f64>,
    polys: Vec<Poly>,
    /// The key of each polygon's plane.
    on: Vec<Key>,
    /// The keys whose plane another plane a told-apart distance away was joined to
    /// ([`Builder::plane`]), with the largest such distance over the key's polygons
    /// ([`Soup::gaps`]).
    joined: BTreeMap<Key, f64>,
    /// The corners [`Soup::weld`] moved past `told`, as one join (PF3879).
    welded: Option<Join>,
    /// Each polygon on its way, as solved, before the weld, where every face moves.
    swept: Vec<stages::Swept>,
    /// Each face's loops on their way, as solved, before the weld.
    ways: Vec<(FaceId, Way)>,
    /// Where a face stands: the part of the move by which two corners that were one, off the planes there, stand
    /// apart and no edge has closed. An edge closes later on.
    parts: Option<f64>,
    /// Whether such corners part and no stage can end between that and the first closing.
    unparted: bool,
    /// The body as given, where the move goes one way and turns an edge round.
    given: Option<Given>,
    /// Where it was taken along ([`again`]), the part of the move at which the first edge of a face closed.
    since: BTreeMap<FaceId, f64>,
    /// What a moved wall may leave of the faces it went past, to be looked for in the result.
    over: Vec<shown::LeftOver>,
    /// Two faces that stay, at an edge that turned where a moved wall trims them, and where it lies then.
    trimmed: Vec<shown::Trimmed>,
    /// The way each face and step looks out, where a face of the result is held to it: where every face
    /// moves, and where there is a body as given (its faces alone).
    looks: BTreeMap<Src, Vec3>,
    /// Where it was taken along, the faces round the edges that had to give way or are told ([`again::Went::told`]):
    /// none has its back in the result.
    fronts: BTreeSet<Src>,
    /// A face that stays, at an edge that turned and could not be taken along ([`again::Followed::unread`]), but for a
    /// riser's: what is made of the raw offset there may be counted wrong.
    unread: Option<FaceId>,
    /// The faces that come onto one plane from two places ([`Builder::moved`]).
    level: BTreeSet<Src>,
    /// The faces of which nothing was left at the end when the raw offset was taken along.
    gone: BTreeSet<FaceId>,
    /// The ends of the edges that came out the other way round, by x.
    past: Vec<Past>,
    /// The edges that came out the other way round where a move that goes one way is read without the body as given,
    /// whatever that was left out for ([`Self::raw`], [`Given::of`]): nothing else tells then what they leave.
    alone: Vec<again::Pair>,
    /// Where an edge turned and the raw offset is read as it stands, what tells the edges that gave way
    /// ([`Self::gave_way`]).
    stood: Option<again::Went>,
    /// The roofs of corners that passed a wall ([`Roof`]).
    roofs: BTreeSet<Src>,
}

/// A copy of the raw offset as solved, before the weld, to be taken along beside the one that stands.
struct Trial {
    polys: Vec<Poly>,
    on: Vec<Key>,
    planes: Builder,
}

impl Trial {
    /// The copy, paid for before it is made: one for each polygon, corner, plane, point and key in it.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn of(
        polys: &[Poly],
        on: &[Key],
        planes: &Builder,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, OffsetError> {
        #[cfg(test)]
        let before = budget.used();
        let flat = planes.planes.len() + planes.points.len() + planes.corners.len();
        read(
            budget,
            polys.len() + on.len() + flat + planes.joined.len(),
            stop,
        )?;
        let nested = polys.iter().map(|p| p.pts.len()).sum::<usize>()
            + planes.joined.values().map(Vec::len).sum::<usize>();
        read(budget, nested, stop)?;
        let trial = Self {
            polys: polys.to_vec(),
            on: on.to_vec(),
            planes: planes.clone(),
        };
        #[cfg(test)]
        tests::copied(&trial, before, budget.used(), stop);
        Ok(trial)
    }

    /// Takes it along ([`taken_along`]) from the start, with no edge known to be wrong.
    ///
    /// # Errors
    ///
    /// As [`again::Net::follow`]'s.
    fn walk(
        &mut self,
        ins: &[In],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<again::Went, OffsetError> {
        let none = BTreeSet::new();
        taken_along(
            &mut self.polys,
            &self.on,
            &mut self.planes,
            ins,
            &none,
            budget,
            stop,
        )
    }
}

/// An edge that comes out the other way round: the corner it started at, and where its corners from there on are.
struct Ran {
    start: VertexId,
    pair: again::Pair,
    to: [Vec3; 2],
}

/// Where an edge that comes out the other way round ends.
struct Past {
    pair: again::Pair,
    to: Vec3,
}

/// Whether the body `made` has a face on the plane of one of `backs`, looking the same way, with a corner of it
/// ([`Soup::turned_over`]).
///
/// # Errors
///
/// [`OffsetError::Exhausted`], each face charged the backs, and each corner on such a plane what is looked at beside
/// it; [`OffsetError::Stopped`].
fn still_there(
    made: &Brep,
    backs: &[(Pl, Vec<Vec3>)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    if backs.is_empty() {
        return Ok(false);
    }
    for f in made.faces() {
        read(budget, backs.len(), stop)?;
        let Some((at, n)) = f.outward_flat() else {
            continue;
        };
        let on =
            |b: &&(Pl, _)| (b.0.n - n).length() < SAME_DIR.sqrt() && b.0.off(at.to_vec()) <= tol;
        for (_, corners) in backs.iter().filter(on) {
            for u in f.uses() {
                read(budget, 1, stop)?;
                let q = u.start().point().to_vec();
                let from = corners.partition_point(|p| p.x < q.x - tol);
                for p in corners.iter().skip(from).take_while(|p| p.x <= q.x + tol) {
                    read(budget, 1, stop)?;
                    if (*p - q).length() <= tol {
                        return Ok(true);
                    }
                }
            }
        }
    }
    Ok(false)
}

/// Takes the raw offset `polys` of `ins`, each on its key in `on`, along past the edges that close ([`again`]).
///
/// # Errors
///
/// As [`again::Net::follow`]'s.
fn taken_along(
    polys: &mut [Poly],
    on: &[Key],
    planes: &mut Builder,
    ins: &[In],
    wrong: &BTreeSet<again::Pair>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<again::Went, OffsetError> {
    read(
        budget,
        2 * polys.len() + planes.corners.len() + ins.len(),
        stop,
    )?;
    let faces: BTreeMap<FaceId, &In> = ins.iter().map(|i| (i.id, i)).collect();
    let mut out = Vec::with_capacity(polys.len());
    for poly in polys.iter() {
        let face = match poly.src {
            Src::Face(f) => faces.get(&f),
            Src::Step(_) => None,
        };
        out.push(face.map(|i| i.n));
    }
    let corners = planes.corners.iter();
    let corners = corners.filter_map(|(k, p)| p.map(|p| (p, *k))).collect();
    let tol = planes.tol;
    let net = again::Net {
        polys,
        on,
        out: &out,
        planes,
        wrong,
        corners,
        tol,
    };
    net.follow(budget, stop)
}

/// The faces that come onto one plane from two places ([`Builder::moved`]).
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn ends_level(
    polys: &[Poly],
    on: &[Key],
    planes: &Builder,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<Src>, OffsetError> {
    read(budget, 2 * on.len(), stop)?;
    let mut from: BTreeMap<Key, BTreeSet<Key>> = BTreeMap::new();
    for &k in on {
        from.entry(planes.all(k)).or_default().insert(k);
    }
    let several = |k: Key| from.get(&planes.all(k)).is_some_and(|x| x.len() > 1);
    let level = polys.iter().zip(on).filter(|x| several(*x.1));
    Ok(level.map(|x| x.0.src).collect())
}

/// A face at one of the edges `turned`, between faces that stay, that stands turned round after all was taken along.
/// One between two levels is a riser's, and that comes back turned over as they pass one another. One that ends where
/// a wall is cut in its own plane (`cuts`) has no fourth plane there, and so no piece to be counted wrong.
fn left_turned(
    turned: &BTreeMap<EdgeId, Round>,
    after: &again::Followed,
    planes: &Builder,
    cuts: &BTreeSet<Key>,
) -> Option<FaceId> {
    let riser = |x: &Round| {
        let ends = x.ends[0].zip(x.ends[1]);
        ends.is_some_and(|((p, _), (q, _))| p != q && planes.parallel(p, q))
    };
    let is_cut = |x: &Round| {
        let own = x.sides.map(|k| planes.all(k));
        let cut = |k: Key| cuts.contains(&k) || own.contains(&planes.all(k));
        x.ends.iter().flatten().any(|e| cut(e.0))
    };
    let mut turned = turned.values().filter(|x| !riser(x) && !is_cut(x));
    let stands = turned.find(|x| after.unread.contains(&x.at))?;
    Some(stands.faces.into_iter().flatten().next()?.id)
}

impl Soup {
    /// The backs of faces that moved, with their corners by x, where nothing but the raw offset tells what is stock:
    /// all over where the body as given was left out ([`Self::alone`]), else at a corner of what was too narrow to
    /// be read together with it (`close`). No such back is right: a face that moves in has stock behind it alone, and
    /// one that moves out has none before it. What it bounds may be too thin for a volume or a full check to tell. The
    /// back of a face that stands may be meant (a lip, Brett's D188). One too narrow for a face goes as the body is
    /// made: whether it is there is asked of that ([`still_there`]).
    ///
    /// Tells `reading` the edges that turned there.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each corner of such a back charged with what is looked at beside it;
    /// [`OffsetError::Stopped`].
    #[expect(clippy::too_many_arguments, reason = "the state of one reading")]
    fn turned_over(
        &self,
        ins: &[In],
        outs: &[Out],
        close: &mut [Vec3],
        tol: f64,
        reading: &mut Reading,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(Pl, Vec<Vec3>)>, OffsetError> {
        if self.alone.is_empty() && close.is_empty() {
            return Ok(Vec::new());
        }
        read(budget, ins.len() + outs.len() + close.len(), stop)?;
        let moved: Vec<&In> = ins.iter().filter(|i| i.d != 0.0).collect();
        close.sort_by(|a, b| a.x.total_cmp(&b.x));
        let mut found = Vec::new();
        for o in outs.iter().filter(|o| o.back) {
            read(budget, moved.len(), stop)?;
            // By its plane: a piece turned over beside one that is not has no name.
            if !(moved.iter()).any(|i| o.lies_on(-i.n, -(i.h + i.d), tol)) {
                continue;
            }
            let alone = !self.alone.is_empty();
            read(budget, self.alone.len(), stop)?;
            self.alone.iter().for_each(|&at| reading.wrong(at));
            let mut told = alone;
            let mut corners = Vec::new();
            for q in o.loops.iter().flatten() {
                read(budget, 1, stop)?;
                corners.push(*q);
                if alone {
                    continue;
                }
                let from = close.partition_point(|p| p.x < q.x - tol);
                let mut near = false;
                for p in close.iter().skip(from).take_while(|p| p.x <= q.x + tol) {
                    read(budget, 1, stop)?;
                    near |= (*p - *q).length() <= tol;
                }
                told |= near;
                let from = self.past.partition_point(|p| p.to.x < q.x - tol);
                let beside = self.past.iter().skip(from);
                for p in beside.take_while(|p| near && p.to.x <= q.x + tol) {
                    read(budget, 1, stop)?;
                    if (p.to - *q).length() <= tol {
                        reading.wrong(p.pair);
                    }
                }
            }
            if told {
                corners.sort_by(|a, b| a.x.total_cmp(&b.x));
                found.push((Pl { n: o.n, c: o.c }, corners));
            }
        }
        Ok(found)
    }

    /// An edge that gave way on the way as faces that moved ran on ([`again::Went::told`]), and a face at it that has its
    /// back in the result all the same: what that bounds is counted wrong. Where the walk is not told to its end, only
    /// a face that closed whole counts. Either way this refuses or has the move read again, and lets nothing pass.
    ///
    /// So it is where a face that was used up has a piece in the result, whichever way that looks ([`outlived`]).
    ///
    /// Refused at once where a face that stays closed whole beside two that end level, and shows its back.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn gave_way(
        &mut self,
        body: &Brep,
        (ins, outs): (&[In], &[Out]),
        asks: &[(FaceId, Length)],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(again::Pair, Src)>, OffsetError> {
        if self.stood.is_none() {
            return Ok(None);
        }
        read(budget, outs.len(), stop)?;
        let backs = outs.iter().filter(|o| o.back).flat_map(|o| &o.srcs);
        let backs: BTreeSet<Src> = backs.copied().collect();
        // Of a face that has a piece here the right way round too. Where one face alone moved past one that stays, such a
        // back bounds the lip that is meant to stand there.
        read(budget, ins.len(), stop)?;
        let moved = ins.iter().filter(|i| i.d != 0.0).map(|i| Src::Face(i.id));
        let moved: BTreeSet<Src> = moved.collect();
        let mut behind: BTreeSet<Src> = BTreeSet::new();
        if moved.len() > 1 || self.unparted {
            for o in outs {
                read(budget, o.behind.len(), stop)?;
                behind.extend(&o.behind);
            }
        }
        let any = !backs.is_empty() || !behind.is_empty();
        let Some(went) = self.stood.take().filter(|_| any) else {
            return Ok(None);
        };
        // Past a face that stays and closed whole it is for the reading of the finished body to say where the move ends
        // (`scx_local::say_runs_on`), by the faces next to that one. Of two that end on one plane it finds one.
        if !self.level.is_empty() {
            let roots = went.groups(budget, stop)?;
            let mut level = BTreeSet::new();
            for (g, &root) in went.gave.iter().zip(&roots) {
                read(budget, g.faces.len(), stop)?;
                if g.faces.iter().any(|f| self.level.contains(f)) {
                    level.insert(root);
                }
            }
            for (g, root) in went.gave.iter().zip(&roots) {
                let own = g.own().iter().find(|&s| backs.contains(s));
                if g.whole
                    && g.ran == again::Ran::Stays
                    && level.contains(root)
                    && let Some(&own) = own
                {
                    return Err(topology_at(asks, own));
                }
            }
        }
        let told = went.told(None, budget, stop)?;
        let unparted = self.unparted && self.all_beside(&went.gave, outs, tol, budget, stop)?;
        read(budget, went.gave.len(), stop)?;
        // The faces round all edges that gave way with a face: one that moved may have let go of it before another came.
        let mut beside: BTreeMap<Src, Vec<Src>> = BTreeMap::new();
        for g in &went.gave {
            read(budget, g.own().len() * g.faces.len(), stop)?;
            for own in g.own() {
                beside.entry(*own).or_default().extend(&g.faces);
            }
        }
        // A riser that a tread has gone past is meant to come back turned over, whatever else moves: it lies between two
        // that run level, whether it closed with the edges there or not. Where no edge of one of the two gave way, the body
        // as given tells.
        read(budget, ins.len() + beside.len(), stop)?;
        let planes: BTreeMap<Src, &In> = ins.iter().map(|i| (Src::Face(i.id), i)).collect();
        let mut risers: BTreeSet<Src> = BTreeSet::new();
        for (own, on) in beside
            .iter()
            .filter(|b| backs.contains(b.0) || behind.contains(b.0))
        {
            read(budget, on.len(), stop)?;
            let on: BTreeSet<Src> = on.iter().filter(|f| *f != own).copied().collect();
            let mut on: Vec<&In> = on.iter().filter_map(|f| planes.get(f).copied()).collect();
            while let Some(a) = on.pop() {
                read(budget, on.len(), stop)?;
                let level =
                    |b: &&In| (a.n - b.n).max_dimension() <= SAME_DIR && (a.h - b.h).abs() > tol;
                if on.iter().any(level) {
                    risers.insert(*own);
                }
            }
            if let Src::Face(f) = *own
                && !risers.contains(own)
                && passed_over(body, (&planes, outs), f, tol, budget, stop)?
            {
                risers.insert(*own);
            }
        }
        let turned = went.gave.iter().zip(told).find_map(|(g, told)| {
            let two = two_of(&g.faces, &moved);
            // Of one that moved only where one of the two that meet past it stays: where both go, as in a shell, two walls
            // may well meet past one between them that has closed.
            let is_back = |s: &&Src| {
                let part = (unparted || two) && (g.end_stays || !moved.contains(s));
                backs.contains(s) || part && behind.contains(s)
            };
            let wrong = |back: &&Src| {
                let stays = !moved.contains(back);
                let ran = two && stays && !risers.contains(back);
                let ran = g.ran == again::Ran::Moved && (g.whole || ran);
                let among = beside.get(back).is_some_and(|on| two_of(on, &moved));
                let lip = among && stays && g.runs_together;
                told || ran || lip || unparted
            };
            let back = g.own().iter().filter(is_back).find(wrong)?;
            Some((g.pair, *back))
        });
        if turned.is_some() {
            return Ok(turned);
        }
        outlived(&went, &moved, outs, budget, stop)
    }

    /// Whether each back in the result has a corner where an edge that gave way ends, turned round as it is here: taken
    /// along past those edges none of them is left. One elsewhere would stay, and what it bounds would only be less.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each corner of a back charged the edges; [`OffsetError::Stopped`].
    fn all_beside(
        &self,
        gave: &[again::Gave],
        outs: &[Out],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        read(budget, gave.len() + outs.len(), stop)?;
        // One that came on the way has corners that the raw offset as it stands does not.
        let ends = gave.iter().flat_map(|g| [g.pair.0, g.pair.1]);
        let ends: Vec<Vec3> = ends.filter_map(|i| self.points.get(i).copied()).collect();
        for o in outs.iter().filter(|o| o.back) {
            let mut beside = false;
            for q in o.loops.iter().flatten() {
                read(budget, ends.len(), stop)?;
                beside |= ends.iter().any(|p| (*p - *q).length() <= tol);
            }
            if !beside {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The raw offset of `ins` on `body`, `None` when a vertex is outside this build.
    fn raw(
        body: &Brep,
        ins: &[In],
        tol: f64,
        told: f64,
        asks: &[(FaceId, Length)],
        every: bool,
        upright: bool,
        reading: &mut Reading,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, OffsetError> {
        let mut b = Builder::new(tol);
        let planes: BTreeMap<FaceId, In> = ins.iter().map(|i| (i.id, *i)).collect();
        let face_in = |f: FaceId| planes.get(&f).copied();
        let coplanar =
            |a: &In, g: &In| (a.n - g.n).max_dimension() <= SAME_DIR && (a.h - g.h).abs() <= tol;
        let mut polys = Vec::new();
        let mut on = Vec::new();
        let mut swept = Vec::new();
        let mut ways = Vec::new();
        // Whether a corner of more than three edges is off its planes, as one that a step before joined
        // may be: where the raw offset parts it, it was not in one place.
        let mut loose: BTreeMap<VertexId, bool> = BTreeMap::new();
        // Whether the corner `v` is within so many zones of the planes of the corner `w`.
        let beside = |v: scx_brep::Vertex<'_>, w: scx_brep::Vertex<'_>, zones: f64| {
            let p = v.point().to_vec();
            let mut round = w.edges().flat_map(|e| e.fins().map(|x| x.face));
            round.all(|f| face_in(f).is_none_or(|i| (i.n.dot(p) - i.h).abs() <= zones * tol))
        };
        // The edges that come out the other way round, by more than a move that ends at a closing leaves:
        // without one nothing has closed.
        let mut turns: BTreeSet<EdgeId> = BTreeSet::new();
        // Those of them between faces that stay ([`shown`]).
        let mut backs: BTreeMap<EdgeId, Round> = BTreeMap::new();
        // All that come out the other way round by more than a zone, for the look at the backs ([`Self::turned_over`]).
        let mut ran: BTreeMap<EdgeId, Ran> = BTreeMap::new();
        // The part of the move at which the first of them closes, and how long an edge that turns was at the least.
        let (mut closes, mut least) = (1.0_f64, f64::INFINITY);
        // Where the corners of more than three edges go.
        let mut parted: BTreeMap<VertexId, Vec<Vec3>> = BTreeMap::new();
        // Each use's corners at its start and end, by (edge, face).
        let mut ends: BTreeMap<(EdgeId, FaceId), (usize, usize)> = BTreeMap::new();
        // Whether a slope cut a rim at some corner: what stands beyond is on the wall's own plane.
        let mut cut_rim = false;
        // The planes across the edges that cut a wall in its own plane.
        let mut cuts: BTreeSet<Key> = BTreeSet::new();
        // Each corner of four faces read once, so every face round it takes one split.
        let mut splits: BTreeMap<VertexId, Split> = BTreeMap::new();
        let mut tips: BTreeMap<VertexId, Option<OnRim>> = BTreeMap::new();
        // Each corner of five faces that a fold runs straight through ([`fold_through`]), read once as well.
        let mut folds: BTreeMap<VertexId, fold_through::Corner> = BTreeMap::new();
        for face in body.faces() {
            let Some(me) = face_in(face.id()) else {
                return Ok(None);
            };
            let fk = b.moved(&me);
            let Surface::Plane(pl) = face.surface() else {
                return Ok(None);
            };
            // Loops run round the surface's normal: a face whose material is on the
            // normal's side runs the other way round its outward normal.
            let turned = pl.frame().z().as_vec().dot(me.n) < 0.0;
            for lp in face.loops() {
                let uses: Vec<_> = lp.uses().collect();
                let k = uses.len();
                // The plane across each use.
                let mut across = Vec::with_capacity(k);
                // Whether the face across moves; the plane that stands across a bend between two faces
                // of one plane does not.
                let mut goes = Vec::with_capacity(k);
                let mut beyond = Vec::with_capacity(k);
                for u in &uses {
                    let e = u.edge();
                    let Some(other) = e
                        .fins()
                        .map(|f| f.face)
                        .find(|&f| f != face.id())
                        .and_then(face_in)
                    else {
                        return Ok(None);
                    };
                    if (me.n + other.n).max_dimension() <= SAME_DIR && (me.h + other.h).abs() <= tol
                    {
                        return Ok(None);
                    }
                    let key = if coplanar(&me, &other) {
                        let Some(s) = b.step(&e, me.n) else {
                            return Ok(None);
                        };
                        cuts.insert(s);
                        s
                    } else {
                        b.moved(&other)
                    };
                    across.push(key);
                    goes.push(other.d != 0.0 && !coplanar(&me, &other));
                    beyond.push(other);
                }
                // Corners at each use's start: one, or two where the neighbours are parallel.
                let mut at_start: Vec<(usize, usize)> = Vec::with_capacity(k);
                // A third one between them, by the use: where another corner cuts into the face, or a fold runs through.
                let mut mids: BTreeMap<usize, usize> = BTreeMap::new();
                for (i, u) in uses.iter().enumerate() {
                    budget.charge(1).map_err(exhausted)?;
                    let a = get(&across, (i + k - 1) % k, 0);
                    let bk = get(&across, i, 0);
                    let rim = tips.entry(u.start().id()).or_insert_with(|| {
                        upright
                            .then(|| tip_on_rim(u.start(), &planes, tol))
                            .flatten()
                    });
                    if let Some(rim) = rim {
                        let mut at = |p: [(Pl, f64); 3]| {
                            let [p, q, r] = p.map(|(p, from)| b.plane(p, from));
                            b.corner(p, q, r).ok_or_else(|| topology(asks))
                        };
                        let mut end = |e: Option<EdgeId>| {
                            let to = rim.ends.iter().find(|a| Some(a.edge) == e);
                            at(to.ok_or_else(|| topology(asks))?.planes)
                        };
                        let prev = uses.get((i + k - 1) % k).map(|p| p.edge().id());
                        let pair = (end(prev)?, end(Some(u.edge().id()))?);
                        if let Some((under, tip)) = rim.cuts
                            && under == face.id()
                        {
                            mids.insert(i, at(tip)?);
                        }
                        at_start.push(pair);
                        continue;
                    }
                    let five = !every && u.start().edges().nth(4).is_some();
                    if five && !folds.contains_key(&u.start().id()) {
                        let is = fold_through::read(body, u.start(), &planes, tol, budget, stop)?;
                        folds.insert(u.start().id(), is);
                    }
                    let fold = folds.get(&u.start().id());
                    if let Some(fold_through::Corner::Untold) = fold {
                        return Err(topology(asks));
                    }
                    if let Some(fold_through::Corner::Parts(fold)) = fold {
                        let prev = uses.get((i + k - 1) % k).map(|p| p.edge().id());
                        let mut meet = |to: Option<[(Pl, f64); 3]>| {
                            let [p, q, r] = to?.map(|(p, from)| b.plane(p, from));
                            b.corner(p, q, r)
                        };
                        let first = meet(prev.and_then(|e| fold.end(e)));
                        let second = meet(fold.end(u.edge().id()));
                        let pair = first.zip(second).ok_or_else(|| topology(asks))?;
                        if let Some((_, to)) = fold.far.filter(|far| far.0 == face.id()) {
                            mids.insert(i, meet(Some(to)).ok_or_else(|| topology(asks))?);
                        }
                        at_start.push(pair);
                        continue;
                    }
                    let through = ((every && b.parallel(a, bk)) || b.one(a, bk))
                        .then(|| over(u.start(), face.id()).and_then(face_in))
                        .flatten();
                    let pair = if let Some(g) = through {
                        // Four faces, this one's neighbours on level planes: a floor and the
                        // underside beside it that touch at the corner alone. As they part, this
                        // face and the one across run on between them along an edge of their own.
                        // Where the two go on as one plane it has no length. So it is where a slope
                        // cut the end's rim on one side: the wall and the back of the part beyond it
                        // stand on one plane, and the corner runs along the slope.
                        cut_rim |= b.one(a, bk);
                        let gk = b.moved(&g);
                        let first = b.corner(fk, a, gk).ok_or_else(|| topology(asks))?;
                        let second = b.corner(fk, gk, bk).ok_or_else(|| topology(asks))?;
                        (first, second)
                    } else if b.parallel(a, bk) {
                        let prev = uses.get((i + k - 1) % k).map(|p| p.edge().id());
                        let v = u.start();
                        let third: Vec<_> = v
                            .edges()
                            .filter(|e| Some(e.id()) != prev && e.id() != u.edge().id())
                            .collect();
                        let [e3] = third.as_slice() else {
                            return Err(topology(asks));
                        };
                        let fins: Vec<In> = e3.fins().filter_map(|f| face_in(f.face)).collect();
                        let [g, h] = fins.as_slice() else {
                            return Ok(None);
                        };
                        let Some(s) = b.step(e3, g.n) else {
                            return Ok(None);
                        };
                        if !coplanar(g, h) {
                            return Err(topology(asks));
                        }
                        let first = b.corner(fk, a, s).ok_or_else(|| topology(asks))?;
                        let second = b.corner(fk, s, bk).ok_or_else(|| topology(asks))?;
                        (first, second)
                    } else if let Some(o) =
                        match splits.entry(u.start().id()).or_insert_with(|| {
                            let v = u.start();
                            let own = every.then(|| {
                                let closed =
                                    || runs_on(v, &planes).or_else(|| wedges(v, &planes, tol));
                                slides(v, &planes, tol).or_else(|| upright.then(closed).flatten())
                            });
                            own.flatten().unwrap_or_else(|| split(v, &planes, tol))
                        }) {
                            Split::Kept => None,
                            Split::Joins(x, y) => joined_to((*x, *y), face.id()),
                            Split::Slides(at) => {
                                let prev = uses.get((i + k - 1) % k).map(|p| p.edge().id());
                                let mut end = |e: Option<EdgeId>| {
                                    let to = at.iter().find(|a| Some(a.edge) == e)?;
                                    let [p, q, r] = to.planes.map(|(p, from)| b.plane(p, from));
                                    b.corner(p, q, r)
                                };
                                let pair = end(prev).zip(end(Some(u.edge().id())));
                                at_start.push(pair.ok_or_else(|| topology(asks))?);
                                continue;
                            }
                        }
                    {
                        // A corner of four faces that parts into an edge, this face one of
                        // the two it joins (`split`): two corners, through the joined face.
                        let Some(g) = face_in(o) else {
                            return Ok(None);
                        };
                        let ok = b.moved(&g);
                        let first = b.corner(fk, a, ok).ok_or_else(|| topology(asks))?;
                        let second = b.corner(fk, ok, bk).ok_or_else(|| topology(asks))?;
                        (first, second)
                    } else {
                        let c = b.corner(fk, a, bk).ok_or_else(|| topology(asks))?;
                        (c, c)
                    };
                    at_start.push(pair);
                }
                let mut pts = Vec::with_capacity(2 * k);
                let mut from = Vec::with_capacity(2 * k);
                let mut stands = Vec::with_capacity(2 * k);
                let mut steps = Vec::with_capacity(2 * k);
                for (i, u) in uses.iter().enumerate() {
                    let (first, second) = get(&at_start, i, (0, 0));
                    let third = mids.get(&i).copied();
                    let corners = 2 + usize::from(third.is_some());
                    pts.push(first);
                    pts.extend(third);
                    pts.push(second);
                    let v = u.start().point().to_vec();
                    from.extend(std::iter::repeat_n(v, corners));
                    let off = *loose.entry(u.start().id()).or_insert_with(|| {
                        let mut round = u.start().edges().flat_map(|e| e.fins().map(|x| x.face));
                        let off = |i: In| (i.n.dot(v) - i.h).abs() > tol * ON;
                        u.start().edges().nth(3).is_some()
                            && round.any(|f| face_in(f).is_some_and(off))
                    });
                    stands.extend(std::iter::repeat_n(off, corners));
                    if !every && u.start().edges().nth(3).is_some() {
                        let to = parted.entry(u.start().id()).or_default();
                        let places = [Some(first), third, Some(second)];
                        to.extend(
                            places
                                .into_iter()
                                .flatten()
                                .map(|p| get(&b.points, p, ZERO)),
                        );
                    }
                    let end = get(&at_start, (i + 1) % k, (0, 0)).0;
                    let run = if turned { (end, second) } else { (second, end) };
                    ends.insert((u.edge().id(), face.id()), run);
                    let along = u.end().point() - u.start().point();
                    // Where a neighbour turns back past the edge the face has a corner that stands in there.
                    // One at one end alone makes the edge a step.
                    let (i0, i1) = ((i + k - 1) % k, (i + 1) % k);
                    let way = |j: usize| {
                        let by = |u: &scx_brep::Use<'_>| u.end().point() - u.start().point();
                        uses.get(j).map_or(ZERO, by)
                    };
                    let into = me.n.cross(along) * if turned { -1.0 } else { 1.0 };
                    let is_raised = |j: usize, along: Vec3| {
                        let into = me.n.cross(along) * if turned { -1.0 } else { 1.0 };
                        get(&beyond, j, me).n.dot(into) < 0.0
                    };
                    let raised = is_raised(i, along);
                    let leads = [i0, i1].map(|j| way(j).dot(into));
                    // Beside an edge of the other kind the wall there may go the other way from this face: the side of
                    // a block goes down from the floor of a slot that runs out of it, and the slot's end goes up. Over
                    // the floor that side leads back the way its edge came.
                    let over = [(i0, leads[0]), (i1, leads[1])].map(|(j, by)| {
                        if is_raised(j, way(j)) == raised {
                            by
                        } else {
                            -by
                        }
                    });
                    let outlined = leads[0] * leads[1] > 0.0;
                    let both = get(&goes, i0, false) && get(&goes, i1, false);
                    let [across_it, before, after] = [i, i0, i1].map(|j| get(&beyond, j, me));
                    let joins = |first: f64| {
                        let (x, y) = if first > 0.0 {
                            (before, after)
                        } else {
                            (after, before)
                        };
                        ends_join([&me, &across_it], [&x, &y], raised, tol)
                    };
                    let step = if !(upright && both) {
                        stages::Step::No
                    } else if outlined {
                        stages::Step::Outline {
                            joins: joins(leads[0]),
                        }
                    } else if over[0] * over[1] > 0.0 {
                        stages::Step::Over {
                            joins: joins(over[0]),
                        }
                    } else {
                        stages::Step::No
                    };
                    steps.extend(third.map(|_| stages::Step::No));
                    steps.extend([stages::Step::No, step]);
                    let to = get(&b.points, end, ZERO) - get(&b.points, second, ZERO);
                    if to.dot(along) < -tol * along.length() {
                        ran.entry(u.edge().id()).or_insert_with(|| Ran {
                            start: u.start().id(),
                            pair: again::key(second, end),
                            to: [second, end].map(|p| get(&b.points, p, ZERO)),
                        });
                    }
                    if to.dot(along) < -APART * tol * along.length() {
                        turns.insert(u.edge().id());
                        let was = along.length();
                        closes = closes.min(was * was / (was * was - to.dot(along)));
                        least = least.min(was);
                        let still = |j: usize| !get(&goes, j, true);
                        let planes = &b;
                        // What ends it here, where this face has one corner there. Where a corner of four
                        // parts, one of the edge's two faces has two and the other one tells.
                        let ended = |corner: usize, j: usize| {
                            let (a, b) = get(&at_start, corner, (0, 1));
                            (a == b).then(|| (planes.all(get(&across, j, 0)), still(j)))
                        };
                        let [a, z] = [ended(i, i0), ended(i1, i1)];
                        let it = backs.entry(u.edge().id()).or_insert_with(|| Round {
                            start: u.start().id(),
                            faces: [
                                Some(me),
                                u.edge()
                                    .fins()
                                    .map(|f| f.face)
                                    .find(|&f| f != face.id())
                                    .and_then(face_in),
                            ],
                            sides: [fk, get(&across, i, 0)].map(|k| b.all(k)),
                            moves: [me.d != 0.0, !still(i)],
                            ends: [None; 2],
                            at: again::key(second, end),
                            to: [second, end].map(|p| get(&b.points, p, ZERO)),
                            back: turned,
                        });
                        let mine = if it.start == u.start().id() {
                            [a, z]
                        } else {
                            [z, a]
                        };
                        for (end, mine) in it.ends.iter_mut().zip(mine) {
                            *end = end.or(mine);
                        }
                    }
                }
                let way = from.iter().zip(&pts).zip(&stands).map(|((&v, &p), &off)| {
                    let to = if off { v } else { get(&b.points, p, ZERO) };
                    (v, to)
                });
                ways.push((face.id(), way.collect()));
                if turned {
                    pts.reverse();
                    from.reverse();
                    // an edge goes with the corner it now starts at
                    steps.reverse();
                    steps.rotate_left(1);
                }
                if every {
                    swept.push(stages::Swept {
                        src: Src::Face(face.id()),
                        n: me.n,
                        h: me.h,
                        d: me.d,
                        from,
                        to: pts.iter().map(|&p| get(&b.points, p, ZERO)).collect(),
                        steps,
                    });
                }
                polys.push(Poly {
                    pts,
                    src: Src::Face(face.id()),
                    of: me.of,
                });
                on.push(fk);
            }
        }
        let mut roofs = BTreeMap::new();
        for (v, rim) in &tips {
            budget.charge(1).map_err(exhausted)?;
            let Some(roof) = rim.as_ref().and_then(|r| r.roof.as_ref()) else {
                continue;
            };
            // The level the corner stood in alone has closed between two others: what is left of it is no roof's.
            if ran.contains_key(&roof.edge) {
                return Err(topology(asks));
            }
            let Some(from) = body.vertex(*v).map(|v| v.point().to_vec()) else {
                continue;
            };
            let mut pts = Vec::with_capacity(3);
            for at in roof.corners {
                let [p, q, r] = at.map(|(p, from)| b.plane(p, from));
                pts.push(b.corner(p, q, r).ok_or_else(|| topology(asks))?);
            }
            let to = |pts: &[usize]| pts.iter().map(|&p| get(&b.points, p, ZERO)).collect();
            let at: Vec<Vec3> = to(&pts);
            let [x, y, z] = [0, 1, 2].map(|i| get(&at, i, ZERO));
            // Seen from below, it goes round the other way than the floor.
            if (y - x).cross(z - x).dot(roof.of.n) > 0.0 {
                pts.reverse();
            }
            let src = Src::Step(roof.edge);
            roofs.insert(src, -roof.of.n);
            if every {
                swept.push(stages::Swept {
                    src,
                    n: -roof.of.n,
                    h: -roof.of.h,
                    d: -roof.of.d,
                    from: vec![from; 3],
                    to: to(&pts),
                    steps: vec![stages::Step::No; 3],
                });
            }
            polys.push(Poly {
                pts,
                src,
                of: roof.of.of,
            });
            on.push(b.moved(&roof.of));
        }
        // The corner runs along the slope only while everything beside it stays. Where an edge has
        // turned round, the end has gone past a part that stood beyond a wall, there or at another
        // wall, and with it what the wall is to be drawn from: wound on, that part turns inside out
        // and leaves a hollow under the slope. A move that is eligible for
        // stages is excepted: a second contact of the wall is `stages`' to find, in one step or in several, and an
        // edge that turned elsewhere takes nothing from the wall.
        if cut_rim && !every && !turns.is_empty() {
            return Err(topology(asks));
        }
        // Step faces where two coplanar sides move apart.
        for edge in body.edges() {
            let mut fins = edge.fins();
            let (Some(fa), Some(fb)) = (fins.next(), fins.next()) else {
                continue;
            };
            let (Some(a), Some(g)) = (face_in(fa.face), face_in(fb.face)) else {
                continue;
            };
            if !coplanar(&a, &g) || (a.d - g.d).abs() <= tol {
                continue;
            }
            let (Some(&(a_s, a_e)), Some(&(b_s, b_e)), Some(s)) = (
                ends.get(&(edge.id(), a.id)),
                ends.get(&(edge.id(), g.id)),
                b.step(&edge, a.n),
            ) else {
                return Ok(None);
            };
            // a runs v_s to v_e, g runs v_e to v_s: g's start is at v_e, its end at v_s.
            let pts = vec![a_e, a_s, b_e, b_s];
            if every {
                // Both sides start on the edge.
                let (v_s, v_e) = (edge.start().point().to_vec(), edge.end().point().to_vec());
                let pl = get(&b.planes, s, Pl { n: a.n, c: a.h });
                swept.push(stages::Swept {
                    src: Src::Step(edge.id()),
                    n: pl.n,
                    h: pl.c,
                    d: 0.0,
                    from: vec![v_e, v_s, v_s, v_e],
                    to: pts.iter().map(|&p| get(&b.points, p, ZERO)).collect(),
                    steps: vec![stages::Step::No; 4],
                });
            }
            polys.push(Poly {
                pts,
                src: Src::Step(edge.id()),
                of: a.of,
            });
            on.push(s);
        }
        // perf: only where an edge turned: the loops of the body as given are cut by every plane as the raw
        // offset's are, so at most twice the segments there, and read on planes of their own only where they
        // may change something ([`idle`]); without it the body is wrong.
        // Where both ends of one that turns are beside each other, and beside each other's planes after the move too, the
        // two lie too close to be read together. Farther on it is an edge like any other, but where the body bends one
        // way at both ends: there nothing has to be cut off, however long the edge is. So the body as given is left out
        // where one is as short as that, and no other has need of it.
        let mut close = !turns.is_empty();
        let mut narrow = false;
        // Within one zone of each other's planes its ends are one corner to the planes that come there.
        let mut joined = false;
        let mut past = Vec::new();
        let turned = &ran;
        for (&id, ran) in turned {
            let Some(e) = body.edge(id) else {
                continue;
            };
            let (v, w) = (e.start(), e.end());
            read(budget, v.edges().count() + w.edges().count(), stop)?;
            let ends = if ran.start == v.id() { [w, v] } else { [v, w] };
            let short = beside(v, w, APART) && beside(w, v, APART);
            // How far each end stands past the planes at the other.
            let mut far = 0.0_f64;
            for (to, other) in ran.to.into_iter().zip(ends) {
                past.push(Past { pair: ran.pair, to });
                let round = other.edges().flat_map(|e| e.fins().map(|x| x.face));
                let after = round.filter_map(face_in).map(In::after);
                far = after.map(|p| p.off(to)).fold(far, f64::max);
            }
            if turns.contains(&id) {
                joined |= beside(v, w, 1.0) && beside(w, v, 1.0);
                // Every plane at a corner with every edge there.
                let at = |v: scx_brep::Vertex<'_>| v.edges().count().saturating_pow(2);
                read(budget, 4 * (at(v) + at(w)), stop)?;
                narrow |= short;
                close &= short && far <= APART * tol || {
                    let bends =
                        |v| one_way(v, &planes, tol).or_else(|| left(v, &planes, turned, tol));
                    let bend = bends(v);
                    bend.is_some() && bend == bends(w)
                };
            }
        }
        close &= narrow;
        past.sort_by(|a, b| a.to.x.total_cmp(&b.to.x));
        let given = if !turns.is_empty() && !close {
            Given::of(body, ins, tol, budget, stop)?
        } else {
            None
        };
        // Some faces go in and some out: there is no body as given to hold the raw offset to, and a piece counted wrong
        // may look the right way. So it is taken along from the start where all is told of an edge that gave way.
        let both_ways = ins.iter().any(|i| i.d > 0.0) && ins.iter().any(|i| i.d < 0.0);
        // Where it is left out for a move that goes one way, whatever for: too close, or a corner off its planes.
        let few = turns.is_empty();
        let left_out = given.is_none() && !both_ways;
        let alone = (ran.iter()).filter(|r| few || (close || left_out) && turns.contains(r.0));
        let alone: Vec<again::Pair> = alone.map(|r| r.1.pair).collect();
        // A corner of more than three edges parts into two or more. Once they stand apart, and before anything closes,
        // the rest of the move is one as on any other body. Not where the raw offset is taken along past its closings.
        let (mut parts, mut unparted) = (None, false);
        let first = matches!(reading, Reading::Stands(_));
        if !every && !turns.is_empty() && ins.iter().any(|i| i.d == 0.0) {
            let at = closes * BETWEEN;
            read(
                budget,
                ins.len() + parted.values().map(Vec::len).sum::<usize>(),
                stop,
            )?;
            let far = parted.values().map(|to| {
                let from = to.first().copied().unwrap_or(ZERO);
                to.iter().map(|p| (*p - from).length()).fold(0.0, f64::max)
            });
            let far = far.fold(0.0, f64::max);
            // Neither stage may be too short to tell its planes from those it starts at.
            let short = |d: f64| d.abs() * at.min(1.0 - at) <= APART * tol;
            let goes = ins.iter().all(|i| i.d == 0.0 || !short(i.d));
            let stands = least * (1.0 - BETWEEN) > APART * tol;
            let stage = first && far * at > 2.0 * APART * tol && goes && stands;
            parts = stage.then_some(at);
            unparted = parts.is_none() && far > tol;
        }
        // Beside a face that stands ([`in_stages`]) the way each looks is held to as where nothing is swept.
        let round = !swept.is_empty() && (all_grow(ins, tol) || upright && all_in(ins));
        let mut looks: BTreeMap<Src, Vec3> = if round {
            swept.iter().map(|l| (l.src, l.n)).collect()
        } else {
            BTreeMap::new()
        };
        if given.is_some() || !ran.is_empty() && !round {
            looks.extend(ins.iter().map(|i| (Src::Face(i.id), i.n)));
        }
        let roofed = roofs.keys().copied().collect();
        if !looks.is_empty() {
            looks.extend(roofs);
        }
        let mut followed = None;
        let mut fronts = BTreeSet::new();
        let mut unread = None;
        // Where some faces go in and some out, or two end level, a piece counted wrong may look the right way, and then
        // nothing in the body tells it. So where an edge turned, the raw offset is taken along before anything is built,
        // and read so from the start where that is told: but not where a corner stands for two, off its planes.
        // perf: one copy of the raw offset, and every corner of it once for each edge that closes, where one turned.
        let look = matches!(reading, Reading::Stands(_)) && !turns.is_empty();
        let trial = look.then(|| Trial::of(&polys, &on, &b, budget, stop));
        let mut stood = None;
        let level = if turns.is_empty() {
            BTreeSet::new()
        } else {
            ends_level(&polys, &on, &b, budget, stop)?
        };
        // Else the back of a face tells of a lump at an edge that could not be taken along.
        let asked = both_ways || !level.is_empty();
        if let Some(mut trial) = trial.transpose()? {
            let went = trial.walk(ins, budget, stop)?;
            if !joined {
                let ways = both_ways.then(|| ins.iter().map(|i| (Src::Face(i.id), i.d)).collect());
                let told = went.told(ways.as_ref(), budget, stop)?;
                let told = || went.gave.iter().zip(&told).filter(|g| *g.1);
                read(budget, ins.len(), stop)?;
                let moved = ins.iter().filter(|i| i.d != 0.0).map(|i| Src::Face(i.id));
                let moved: BTreeSet<Src> = moved.collect();
                // Where a face ends level or has no width left at the end, a piece counted wrong may look the right way.
                // So it may where two that moved meet beside one that stays, as a wall and a run of the roof do. Where the
                // ends both go, as in a shell, two walls may well meet past one between them. Elsewhere it has its back in
                // the result, which is asked there ([`Self::gave_way`]): one face alone that moved past one that stays
                // leaves a lip that is meant. A piece thinner than the resolution is no part of the body.
                let hidden = |g: &again::Gave| match g.left {
                    again::Left::Thin => false,
                    again::Left::Spent => true,
                    again::Left::Wide => {
                        let two = g.end_stays && two_of(&g.faces, &moved);
                        two || g.faces.iter().any(|f| level.contains(f))
                    }
                };
                if both_ways || told().any(|g| hidden(g.0)) {
                    told().for_each(|g| fronts.extend(&g.0.faces));
                }
            }
            if let Some(at) = went.at.as_ref().filter(|_| !joined && asked) {
                read(budget, backs.len(), stop)?;
                unread = left_turned(&backs, at, &b, &cuts);
            }
            // Nor is a lip meant where two that moved are at it, whether or not that is told.
            let whole = !joined && went.reads_whole(ins, budget, stop)?;
            if fronts.is_empty() && !whole || went.at.is_none() {
                stood = Some(went);
            } else {
                (polys, b, followed) = (trial.polys, trial.planes, went.at);
                *reading = Reading::Along(BTreeSet::new());
            }
        }
        if let (Reading::Along(wrong), None) = (&*reading, &followed) {
            // perf: only where it is known to be wrong as it stands: every corner of the raw offset once for each
            // edge that closes.
            if joined {
                return Err(topology(asks));
            }
            let went = taken_along(&mut polys, &on, &mut b, ins, wrong, budget, stop)?;
            let told = went.told(None, budget, stop)?;
            for (gave, told) in went.gave.iter().zip(told) {
                if told || wrong.contains(&gave.pair) {
                    fronts.extend(&gave.faces);
                }
            }
            let at = went.at.ok_or_else(|| topology(asks))?;
            if asked {
                read(budget, backs.len(), stop)?;
                unread = left_turned(&backs, &at, &b, &cuts);
            }
            followed = Some(at);
        }
        let mut since: BTreeMap<FaceId, f64> = BTreeMap::new();
        for (&i, &at) in followed.iter().flat_map(|f| &f.since) {
            if let Some(Src::Face(f)) = polys.get(i).map(|p| p.src) {
                since.entry(f).and_modify(|x| *x = x.min(at)).or_insert(at);
            }
        }
        let mut soup = Self {
            level,
            since,
            planes: b.planes,
            points: b.points,
            offs: b.offs,
            polys,
            on: on
                .iter()
                .map(|&k| b.came.get(k).map_or(k, |c| c.1))
                .collect(),
            joined: BTreeMap::new(),
            welded: None,
            swept,
            ways,
            parts,
            unparted,
            given,
            looks,
            past,
            alone,
            over: Vec::new(),
            trimmed: Vec::new(),
            fronts,
            unread,
            gone: BTreeSet::new(),
            stood,
            roofs: roofed,
        };
        soup.welded = soup.weld(tol, told);
        if followed.is_some() {
            read(budget, ins.len() + soup.polys.len(), stop)?;
            soup.gone.extend(ins.iter().map(|i| i.id));
            for poly in &soup.polys {
                if let Src::Face(f) = poly.src {
                    soup.gone.remove(&f);
                }
            }
        }
        if !soup.closed() {
            return Err(topology(asks));
        }
        let mut passed = Vec::new();
        if !backs.is_empty() {
            read(budget, soup.polys.len(), stop)?;
            let on: BTreeMap<Src, Key> = (soup.polys.iter().zip(&soup.on))
                .map(|(p, &on)| (p.src, on))
                .collect();
            let walls: BTreeMap<Key, In> = ins
                .iter()
                .filter(|i| i.d != 0.0)
                .filter_map(|i| Some((*on.get(&Src::Face(i.id))?, *i)))
                .collect();
            passed.extend(
                backs
                    .values()
                    // Those that gave way are no more.
                    .filter(|x| followed.as_ref().is_none_or(|f| f.edges.contains(&x.at)))
                    .filter_map(|x| x.passed(&soup.planes, &walls)),
            );
        }
        let Some(over) = soup.shows(body, &passed, tol, reading, budget, stop)? else {
            return Err(topology(asks));
        };
        soup.over = over;
        soup.trimmed = passed.iter().filter_map(shown::Turned::trimmed).collect();
        soup.joined = soup.gaps(&b.joined, told);
        Ok(Some(soup))
    }

    /// The largest distance, over the key's polygons, between each key's plane and the
    /// planes [`Builder::plane`] joined to it, kept where it is past `told` (PF3478). Two
    /// planes joined may differ in direction as well as in constant (by up to [`SAME_DIR`]),
    /// so their constants alone do not say how far apart they stand where the faces are.
    fn gaps(&self, joined: &BTreeMap<Key, Vec<Pl>>, told: f64) -> BTreeMap<Key, f64> {
        let mut gaps = BTreeMap::new();
        for (poly, &key) in self.polys.iter().zip(&self.on) {
            let Some(others) = joined.get(&key) else {
                continue;
            };
            let base = get(&self.planes, key, Pl { n: ZERO, c: 0.0 });
            for &other in others {
                let gap = self.apart(poly, base, other);
                if gap > told {
                    let at = gaps.entry(key).or_insert(0.0);
                    *at = f64::max(*at, gap);
                }
            }
        }
        gaps
    }

    /// How far the plane `other` stands from `base` over `poly`'s corners, the most. The
    /// two differ by an affine function, so the most over the polygon is at a corner; the
    /// corners lie on `base` (to rounding), and the difference is read as one, its own
    /// rounding far under a polygon's (the two planes agree to [`SAME_DIR`] and the zone).
    fn apart(&self, poly: &Poly, base: Pl, other: Pl) -> f64 {
        let (dn, dc) = (other.n - base.n, other.c - base.c);
        poly.pts
            .iter()
            .map(|&i| (dn.dot(self.point(i)) - dc).abs())
            .fold(0.0, f64::max)
    }

    /// Joins corners within `tol` (the first stands for the rest) and drops repeated
    /// corners and polygons left with no area. A corner joined moves to the first's place,
    /// by the distance between them; the polygons holding a corner moved past `told` are
    /// named and recorded as one join (PF3879): the record's area theirs before the weld,
    /// its bound the volume their move can sweep ([`Soup::swept`], at the farthest corner
    /// moved read up by `told`). Which corners join is unchanged.
    fn weld(&mut self, tol: f64, told: f64) -> Option<Join> {
        let mut rep: Vec<usize> = Vec::with_capacity(self.points.len());
        // how far each corner moves to its representative
        let mut moved: Vec<f64> = Vec::with_capacity(self.points.len());
        for (i, &p) in self.points.iter().enumerate() {
            let r = (0..i)
                .find(|&j| get(&rep, j, j) == j && (get(&self.points, j, ZERO) - p).length() <= tol)
                .unwrap_or(i);
            moved.push((get(&self.points, r, ZERO) - p).length());
            rep.push(r);
        }
        let mut keep_polys = Vec::new();
        let mut keep_on = Vec::new();
        let (mut on, mut far, mut held) = (Vec::new(), 0.0_f64, Vec::new());
        for (poly, &key) in self.polys.iter().zip(&self.on) {
            let by = poly
                .pts
                .iter()
                .map(|&p| get(&moved, p, 0.0))
                .fold(0.0, f64::max);
            if by > told {
                let e = match poly.src {
                    Src::Face(f) => Entity::Face(f),
                    Src::Step(e) => Entity::Edge(e),
                };
                if !on.contains(&e) {
                    on.push(e);
                }
                far = far.max(by);
                held.push(poly.clone());
            }
            let mut pts: Vec<usize> = Vec::with_capacity(poly.pts.len());
            for &p in &poly.pts {
                let r = get(&rep, p, p);
                if pts.last() != Some(&r) {
                    pts.push(r);
                }
            }
            while pts.len() > 1 && pts.first() == pts.last() {
                pts.pop();
            }
            if pts.len() >= 3 {
                keep_polys.push(Poly {
                    pts,
                    src: poly.src,
                    of: poly.of,
                });
                keep_on.push(key);
            }
        }
        self.polys = keep_polys;
        self.on = keep_on;
        if held.is_empty() {
            return None;
        }
        on.sort_unstable();
        // the corners as they stood before the weld (it only renumbers them)
        let area: f64 = held.iter().map(|poly| self.fan_area(poly)).sum();
        // each polygon's area is an upper bound, their sum good to `gamma(k)` of itself
        let area = area * (1.0 + gamma(held.len() + 2));
        Some(Join {
            on,
            removed: Removed {
                how: Removal::Collapsed,
                area,
                bound: self.swept(&held, far + told),
                owed: None,
            },
        })
    }

    /// An upper bound on the volume `polys` sweep while each of their corners moves by at
    /// most `r` (PF3879), rounding included. A point of a fan triangle moves by at most
    /// the most its corners move, so the volume it sweeps is at most `r` times the most
    /// area it takes on the way; with sides `u` and `w` from its first corner each changing
    /// by at most `2 r`, that area is at most its own plus `r (|u| + |w|) + 2 r^2`. The
    /// winding of the polygons changes only where they sweep.
    fn swept(&self, polys: &[Poly], r: f64) -> f64 {
        let pts = |poly: &Poly| poly.pts.iter().map(|&p| self.point(p)).collect();
        sweep(&polys.iter().map(pts).collect::<Vec<Vec<Vec3>>>(), r)
    }

    /// An upper bound on the polygon's area ([`fan`]).
    fn fan_area(&self, poly: &Poly) -> f64 {
        fan(&poly.pts.iter().map(|&p| self.point(p)).collect::<Vec<_>>())
    }

    /// Whether a piece that the raw offset counts wrong beside one of `passed` shows in what would be built,
    /// at any of the places it is read at ([`shown`]).
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each place charged the corners of the raw offset and of the body as given;
    /// [`OffsetError::Stopped`].
    fn shows(
        &self,
        body: &Brep,
        passed: &[shown::Turned],
        tol: f64,
        reading: &mut Reading,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<shown::LeftOver>>, OffsetError> {
        let mut of: BTreeMap<Src, Vec<&Poly>> = BTreeMap::new();
        if !passed.is_empty() {
            read(budget, self.polys.len(), stop)?;
            for poly in &self.polys {
                of.entry(poly.src).or_default().push(poly);
            }
        }
        let mut over = Vec::new();
        let mut refused = false;
        'edges: for it in passed {
            let asked = it.asked.iter().flatten();
            if asked.clone().next().is_some() {
                let mut pieces = 0;
                for face in asked {
                    let mine = of.get(&Src::Face(face.id)).map_or(&[][..], Vec::as_slice);
                    let (piece, left) = self.left_past(body, it, face, mine, tol, budget, stop)?;
                    pieces += usize::from(piece);
                    if pieces == 2 || piece && it.moves {
                        reading.wrong(it.pair);
                        refused = true;
                        continue 'edges;
                    }
                    over.extend(left);
                }
                continue;
            }
            let Some(piece) = it.piece(tol) else {
                continue;
            };
            for q in piece.places() {
                let raw = self.polys.iter().map(|p| {
                    let at = |&i: &usize| get(&self.points, i, ZERO);
                    (p.pts.len(), p.pts.iter().map(at))
                });
                if !piece.shows(turns_round(raw, q, budget, stop)?) {
                    continue;
                }
                // Moved in, nothing is built outside the body as given; moved out, all inside it stays.
                let Some(given) = &self.given else {
                    reading.wrong(it.pair);
                    refused = true;
                    continue 'edges;
                };
                let rings = given.rings.iter();
                let was = rings.map(|r| (r.pts.len(), r.pts.iter().copied()));
                let was = turns_round(was, q, budget, stop)? > 0.5;
                if given.keeps(true, was) != given.keeps(false, was) {
                    reading.wrong(it.pair);
                    refused = true;
                    continue 'edges;
                }
            }
        }
        Ok((!refused).then_some(over))
    }

    /// Whether `face` at the edge `it` is left with a piece of itself along that edge ([`shown`]).
    fn left_past(
        &self,
        body: &Brep,
        it: &shown::Turned,
        face: &shown::Asked,
        mine: &[&Poly],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(bool, Vec<shown::LeftOver>), OffsetError> {
        let Some(line) = shown::Line::new(it.to, face.out) else {
            return Ok((false, Vec::new()));
        };
        let (mut sides, mut cuts) = (Vec::new(), line.ends());
        for poly in mine {
            read(budget, poly.pts.len(), stop)?;
            let pts: Vec<Point2> = poly.pts.iter().map(|&i| line.at(self.point(i))).collect();
            line.sides(&pts, &mut sides, &mut cuts);
        }
        // The face as given, where it stays and a wall moves past it.
        let mut had = Vec::new();
        let moved = || it.walls.iter().flatten();
        if moved().next().is_some() {
            for lp in body
                .face(face.id)
                .into_iter()
                .flat_map(scx_brep::Face::loops)
            {
                let mut pts = Vec::new();
                for u in lp.uses() {
                    read(budget, 1, stop)?;
                    pts.push(line.at(u.start().point().to_vec()));
                }
                line.sides(&pts, &mut had, &mut cuts);
            }
        }
        // The sort.
        read(budget, cuts.len() * (cuts.len().ilog2() as usize + 1), stop)?;
        cuts.sort_by(f64::total_cmp);
        // What lies within the resolution from the moved wall lies between two planes closer than that.
        let at_wall = |x: f64, y: f64| {
            moved().any(|wall| {
                let p = line.point(Point2::new(x, y));
                let off = (wall.n.dot(p) - wall.c).abs();
                off + 8.0 * f64::EPSILON * (p.length() + wall.c.abs()) < tol
            })
        };
        let (mut runs, mut over) = (shown::Runs::default(), shown::Runs::default());
        let (mut any, mut left) = (false, Vec::new());
        for (&from, &to) in cuts.iter().zip(cuts.iter().skip(1)) {
            if to <= from {
                continue;
            }
            read(budget, sides.len() + 2 * had.len(), stop)?;
            let beside = shown::round_beside(&sides, [from, to], tol);
            let piece = beside.map(|high| {
                high.is_some_and(|[a, b]| {
                    let corners = [(from, 0.0), (to, 0.0), (from, a), (to, b)];
                    !corners.into_iter().all(|(x, y)| at_wall(x, y))
                })
            });
            any |= runs.reach([from, to], piece, tol);
            // The face goes on through where it lies on both sides of the edge, and may keep what no wall
            // went past. Its loops may run either way round.
            let mid = line.point(Point2::new(0.5 * (from + to), 0.0));
            let went = moved().any(|wall| wall.trims(face.roof) && wall.passed(mid));
            let back: Vec<_> = had.iter().map(|&[a, b]| [b, a]).collect();
            let [[a, b], [c, d]] =
                [&had, &back].map(|had| shown::round_beside(had, [from, to], tol));
            let [here, there] = piece;
            let was = [a.or(c), b.or(d)].map(|w| w.is_some());
            let old = [
                here && !there && went && was[0],
                there && !here && went && was[1],
            ];
            if over.reach([from, to], old, tol) {
                let [first, second] = beside;
                let [a, b] = if old[0] { first } else { second }.unwrap_or_default();
                left.push(shown::LeftOver {
                    edge: it.pair,
                    out: face.out,
                    across: face.across,
                    line,
                    at: Point2::new(0.5 * (from + to), 0.25 * (a + b)),
                });
            }
        }
        Ok((any, left))
    }

    /// Every edge of the polygons is matched by one running the other way.
    fn closed(&self) -> bool {
        let mut count: BTreeMap<(usize, usize), i64> = BTreeMap::new();
        for poly in &self.polys {
            let k = poly.pts.len();
            for i in 0..k {
                let (a, b) = (get(&poly.pts, i, 0), get(&poly.pts, (i + 1) % k, 0));
                if a < b {
                    *count.entry((a, b)).or_insert(0) += 1;
                } else {
                    *count.entry((b, a)).or_insert(0) -= 1;
                }
            }
        }
        count.values().all(|&c| c == 0)
    }

    fn point(&self, i: usize) -> Vec3 {
        get(&self.points, i, ZERO)
    }

    /// The polygon's area vector (twice its area along its normal).
    fn area(&self, poly: &Poly) -> Vec3 {
        let k = poly.pts.len();
        let mut s = ZERO;
        let o = self.point(get(&poly.pts, 0, 0));
        for i in 1..k.saturating_sub(1) {
            let (a, b) = (
                self.point(get(&poly.pts, i, 0)),
                self.point(get(&poly.pts, i + 1, 0)),
            );
            s += (a - o).cross(b - o);
        }
        s
    }

    /// The distinct planes the polygons lie on, each with its polygons, in key order, then those of the
    /// body as given that none lies on and that a loop of it may change something on ([`idle`]). Each of
    /// its loops is charged the planes it is looked for among.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn groups(
        &self,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Group>, OffsetError> {
        let mut groups: Vec<Group> = Vec::new();
        for (p, &key) in self.on.iter().enumerate() {
            let pl = get(&self.planes, key, Pl { n: ZERO, c: 0.0 });
            let (m, c) = canonical(pl);
            let joined = self.joined.get(&key).copied().unwrap_or(0.0);
            if let Some(g) = groups
                .iter_mut()
                .find(|g| (g.m - m).max_dimension() <= SAME_DIR && (g.c - c).abs() <= tol)
            {
                g.polys.push(p);
                // how far the polygon's plane stands from the group's where it lies, its
                // tilt included (PF3478)
                let poly = self.polys.get(p);
                let apart = poly.map_or(0.0, |poly| {
                    self.apart(poly, Pl { n: g.m, c: g.c }, Pl { n: m, c })
                });
                g.gap = g.gap.max(apart).max(joined);
            } else {
                groups.push(Group {
                    m,
                    c,
                    polys: vec![p],
                    gap: joined,
                });
            }
        }
        // A piece that the body as given cuts off may end on a plane no face is on any more: there it
        // closes, and the slabs then take it out whole.
        let Some(given) = &self.given else {
            return Ok(groups);
        };
        let mut alone: Vec<&Ring> = Vec::new();
        for ring in &given.rings {
            read(budget, groups.len() + 1, stop)?;
            let c = get(&ring.pts, 0, ZERO).dot(ring.n);
            let (m, c) = canonical(Pl { n: ring.n, c });
            let same = |g: &Group| (g.m - m).max_dimension() <= SAME_DIR && (g.c - c).abs() <= tol;
            if !groups.iter().any(same) {
                alone.push(ring);
            }
        }
        // Most of them change nothing there, and their planes are not read.
        let needed = self.needed(given, &alone, tol, budget, stop)?;
        groups.extend(needed.into_iter().map(|pl| Group {
            m: pl.n,
            c: pl.c,
            polys: Vec::new(),
            gap: 0.0,
        }));
        Ok(groups)
    }

    /// The join `g` stands for, where it joined planes the inputs tell apart (`gap` past
    /// `told`, under the zone): the faces and step edges on it, and a record whose area
    /// bounds the result's faces on it (each lies inside the group's polygons, as the
    /// winding below the plane less that above is theirs: the sum of their fan triangles'
    /// areas, rounded up) and whose bound is that area times the gap read up by `told`.
    fn joined(&self, g: &Group, told: f64) -> Option<Join> {
        if g.gap <= told {
            return None;
        }
        let (on, area) = self.on_and_area(&g.polys);
        Some(Join {
            on,
            removed: Removed {
                how: Removal::Collapsed,
                area,
                bound: area * (g.gap + told) * (1.0 + gamma(1)),
                owed: None,
            },
        })
    }

    /// The join [`Soup::faces_on`] made on the plane of `g` where it moved points past
    /// `told` (PF3879): the faces and step edges on the plane, the area of its polygons
    /// (as [`Soup::joined`]), and as bound the volume the polygons holding the moved points
    /// may sweep ([`Soup::swept`]). Moved along the plane, its own polygons sweep none, but
    /// a face beside it follows the outline when the body is put together, and a corner
    /// taken onto the plane moves its polygon across it.
    fn moved_on(&self, g: &Group, moved: &Moved, told: f64) -> Option<Join> {
        if moved.by <= told {
            return None;
        }
        // Two places no further apart than their rounding are one: a corner of planes that meet at a slant is off by
        // more than a copy of its coordinates is.
        let polys = g.polys.iter().chain(&moved.beside);
        let corners = polys
            .filter_map(|&i| self.polys.get(i))
            .flat_map(|p| &p.pts);
        let off = corners
            .map(|&i| get(&self.offs, i, 0.0))
            .fold(0.0, f64::max);
        if moved.by <= told + 2.0 * off {
            return None;
        }
        let (on, area) = self.on_and_area(&g.polys);
        let holding: Vec<Poly> = g
            .polys
            .iter()
            .chain(&moved.beside)
            .filter_map(|&i| self.polys.get(i).cloned())
            .collect();
        Some(Join {
            on,
            removed: Removed {
                how: Removal::Collapsed,
                area,
                bound: self.swept(&holding, moved.by + told),
                owed: None,
            },
        })
    }

    /// The faces and step edges the polygons `polys` lie on, and an upper bound on their
    /// area: the sum of their fan triangles' areas, rounded up.
    fn on_and_area(&self, polys: &[usize]) -> (Vec<Entity>, f64) {
        let mut on = Vec::new();
        let mut area = 0.0;
        for &i in polys {
            let Some(poly) = self.polys.get(i) else {
                continue;
            };
            let e = match poly.src {
                Src::Face(f) => Entity::Face(f),
                Src::Step(e) => Entity::Edge(e),
            };
            if !on.contains(&e) {
                on.push(e);
            }
            area += self.fan_area(poly);
        }
        on.sort_unstable();
        // each polygon's area is an upper bound, their sum good to `gamma(k)` of itself
        (on, area * (1.0 + gamma(polys.len() + 2)))
    }

    /// What the result has on the plane of `g`.
    fn faces_on(
        &self,
        g: &Group,
        tol: f64,
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Level, OffsetError> {
        let o = g.m * g.c;
        let hint = if g.m.x.abs() < 0.6 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let Some(frame) = Frame::new(o.to_point(), g.m, hint) else {
            return Err(topology(asks));
        };
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        let flat = |p: Vec3| Point2::new((p - o).dot(x), (p - o).dot(y));
        let lift = |q: Point2| o + x * q.x + y * q.y;
        // What lies on the plane, of the raw offset and of the body as given, and its cut with what is
        // above it, each segment with what it winds about.
        let mut cop = Flats::default();
        let mut cop_was = Flats::default();
        let mut segs: Vec<[Point2; 2]> = Vec::new();
        let mut of: Vec<Option<(RegionId, usize)>> = Vec::new();
        let mut moved = Moved {
            by: 0.0,
            beside: Vec::new(),
        };
        // The corners of the polygons on the plane are on it for those beside them too: one a rounding over
        // `tol` off it would leave the cut open there.
        let mut corners: BTreeSet<usize> = BTreeSet::new();
        for poly in g.polys.iter().filter_map(|&i| self.polys.get(i)) {
            read(budget, poly.pts.len(), stop)?;
            corners.extend(&poly.pts);
        }
        for (i, poly) in self.polys.iter().enumerate() {
            budget.charge(poly.pts.len() as u64).map_err(exhausted)?;
            let pts: Vec<Vec3> = poly.pts.iter().map(|&p| self.point(p)).collect();
            if g.polys.contains(&i) {
                let flat_pts: Vec<Point2> = pts.iter().map(|&p| flat(p)).collect();
                let k = flat_pts.len();
                for j in 0..k {
                    segs.push([
                        get(&flat_pts, j, Point2::new(0.0, 0.0)),
                        get(&flat_pts, (j + 1) % k, Point2::new(0.0, 0.0)),
                    ]);
                    of.push(Some((poly.of, ON_IT)));
                }
                let up = self.area(poly).dot(g.m) > 0.0;
                cop.add(poly.src, up, flat_pts);
                continue;
            }
            let side: Vec<f64> = pts
                .iter()
                .zip(&poly.pts)
                .map(|(&p, id)| {
                    let s = g.m.dot(p) - g.c;
                    if s.abs() <= tol || corners.contains(id) {
                        0.0
                    } else {
                        s
                    }
                })
                .collect();
            if side.iter().all(|&s| s < 0.0) {
                continue;
            }
            for keep_above in [true, false] {
                let (_, on_plane) = clip(&poly.pts, &pts, &side, keep_above);
                if !on_plane.is_empty() && !moved.beside.contains(&i) {
                    moved.beside.push(i);
                }
                for [a, b] in on_plane {
                    // a corner within `tol` of the plane is taken onto it (PF3879)
                    for p in [a, b] {
                        moved.by = moved.by.max((g.m.dot(p) - g.c).abs());
                    }
                    segs.push([flat(a), flat(b)]);
                    of.push(keep_above.then_some((poly.of, ABOVE)));
                }
            }
        }
        for ring in self.given.iter().flat_map(|w| &w.rings) {
            read(budget, ring.pts.len(), stop)?;
            let height = |&p: &Vec3| {
                let s = g.m.dot(p) - g.c;
                if s.abs() <= tol { 0.0 } else { s }
            };
            let side: Vec<f64> = ring.pts.iter().map(height).collect();
            if side.iter().all(|&s| s < 0.0) {
                continue;
            }
            if side.iter().all(|&s| s == 0.0) {
                let round: Vec<Point2> = ring.pts.iter().map(|&p| flat(p)).collect();
                let next = round.iter().cycle().skip(1);
                segs.extend(round.iter().zip(next).map(|(&a, &b)| [a, b]));
                of.resize(segs.len(), Some((ring.of, WAS + ON_IT)));
                cop_was.add(ring.src, ring.n.dot(g.m) > 0.0, round);
                continue;
            }
            for keep_above in [true, false] {
                let (_, on_plane) = clip(&ring.ids, &ring.pts, &side, keep_above);
                segs.extend(on_plane.iter().map(|&[a, b]| [flat(a), flat(b)]));
                of.resize(segs.len(), keep_above.then_some((ring.of, WAS + ABOVE)));
            }
        }
        let mut arranged = arrange(&segs, tol, budget, stop)?;
        // Where the pieces cross for good, what is where is not known.
        let cells = arranged
            .cells(tol, budget, stop)?
            .ok_or_else(|| topology(asks))?;
        let Arranged {
            pieces,
            runs,
            moved: joined,
            ..
        } = arranged;
        moved.by = moved.by.max(joined);
        // Each solid of the input is counted by its own faces alone, and what any of them fills is
        // stock: a hole that has left its solid takes nothing from another one (row PF9262).
        read(budget, segs.len() + runs.len(), stop)?;
        let solids: BTreeSet<RegionId> = of.iter().flatten().map(|o| o.0).collect();
        let place: BTreeMap<RegionId, usize> = solids.into_iter().zip(0..).collect();
        let mut steps: Vec<Vec<(usize, i32)>> = vec![Vec::new(); pieces.len()];
        for run in &runs {
            let kind =
                get(&of, run.seg, None).and_then(|(of, kind)| Some(KINDS * place.get(&of)? + kind));
            if let (Some(kind), Some(on)) = (kind, steps.get_mut(run.piece)) {
                let way = if run.back { -1 } else { 1 };
                match on.iter_mut().find(|s| s.0 == kind) {
                    Some(s) => s.1 += way,
                    None => on.push((kind, way)),
                }
            }
        }
        // Nor where a solid does not close.
        let round = cells
            .wound(&steps, KINDS * place.len(), budget, stop)?
            .ok_or_else(|| topology(asks))?;
        // The cells that an edge of the raw offset bounds, and those that one of the body as given does.
        // Between the two a cell narrower than [`APART`] zones, by its mean width, is taken as too narrow to tell
        // one from the other: one rule for all of a cell, not a bound on how near its points are to either.
        // One that only one of them bounds is as wide as it is.
        let mut bounds = vec![[false; 2]; round.len()];
        for (k, on) in steps.iter().enumerate() {
            for &(kind, n) in on {
                for c in cells.beside(k) {
                    if let Some(b) = bounds
                        .get_mut(c)
                        .and_then(|b| b.get_mut(kind % KINDS / WAS))
                    {
                        *b |= n != 0;
                    }
                }
            }
        }
        // Whether there is stock just above the plane in each cell, and just below it, and whether the
        // body as given made it so.
        read(budget, round.len() * (place.len() + 1), stop)?;
        let mut stock: Vec<((bool, bool), bool)> = Vec::with_capacity(round.len());
        // The cells too narrow to tell in which the body as given would have made a difference.
        let mut narrow = vec![false; round.len()];
        for (((round, bounds), &width), narrow) in
            (round.iter().zip(&bounds).zip(&cells.width)).zip(&mut narrow)
        {
            let told = width > APART * tol || *bounds != [true; 2];
            let (mut up, mut down, mut cut) = (false, false, false);
            for s in round.chunks(KINDS) {
                let stands = |was: usize| {
                    let plus = get(s, was + ABOVE, 0);
                    (plus >= 1, plus + get(s, was + ON_IT, 0) >= 1)
                };
                let raw = stands(0);
                let (mut here, mut under) = raw;
                if let Some(given) = &self.given {
                    let was = stands(WAS);
                    let kept = (given.keeps(here, was.0), given.keeps(under, was.1));
                    if told {
                        (here, under) = kept;
                        cut |= raw != kept;
                    } else {
                        *narrow |= raw != kept;
                    }
                }
                up |= here;
                down |= under;
            }
            stock.push(((up, down), cut));
        }
        let mut stands: Vec<[(bool, bool); 2]> = Vec::with_capacity(pieces.len());
        // Where a piece has another stock on one side than on the other, or two planes were joined, a point
        // to either side of it, to name what is there.
        let mut sides: Vec<Option<(Point2, Point2)>> = Vec::with_capacity(pieces.len());
        // The ends of the pieces beside which the body as given made a difference.
        let mut cuts: Vec<Point2> = Vec::new();
        let mut unsure: Vec<Vec3> = Vec::new();
        for (k, &[a, b]) in pieces.iter().enumerate() {
            if cells.beside(k).iter().any(|&c| get(&narrow, c, false)) {
                unsure.extend([lift(a), lift(b)]);
            }
            let [left, right] = cells.beside(k).map(|c| get(&stock, c, Default::default()));
            if left.1 || right.1 {
                cuts.extend([a, b]);
            }
            sides.push(if left.0 != right.0 || g.gap > 0.0 {
                Some(sampled(&pieces, k, [a, b], budget, stop)?)
            } else {
                None
            });
            stands.push([left.0, right.0]);
        }
        let mut faces = Vec::new();
        // The faces that look up have stock below them alone, and those that look down above.
        for (up, sel) in [(true, (false, true)), (false, (true, false))] {
            // Directed pieces with the selection on their left, and an inside sample.
            let mut kept: Vec<(Point2, Point2, Point2)> = Vec::new();
            for ((&[a, b], side), at) in pieces.iter().zip(&sides).zip(&stands) {
                let &Some((l, r)) = side else { continue };
                match (at[0] == sel, at[1] == sel) {
                    (true, false) => kept.push((a, b, l)),
                    (false, true) => kept.push((b, a, r)),
                    _ => {}
                }
            }
            for (outer, holes, inside) in
                chain(&kept, tol, budget, stop)?.ok_or_else(|| topology(asks))?
            {
                let mut loops = vec![outer];
                loops.extend(holes);
                let mut srcs: BTreeSet<Src> = BTreeSet::new();
                for &q in &inside {
                    srcs.extend(cop.named(up, q, budget, stop)?);
                }
                let loops3: Vec<Vec<Vec3>> = loops
                    .into_iter()
                    .map(|l| {
                        let mut l: Vec<Vec3> = l.into_iter().map(lift).collect();
                        if !up {
                            l.reverse();
                        }
                        l
                    })
                    .collect();
                faces.push(Out {
                    n: if up { g.m } else { -g.m },
                    c: if up { g.c } else { -g.c },
                    loops: loops3,
                    srcs: srcs.into_iter().collect(),
                    inside: lift(get(&inside, 0, Point2::new(0.0, 0.0))),
                    strays: false,
                    back: false,
                    behind: Vec::new(),
                });
            }
        }
        // A body that grows or shrinks all round ([`grows`]) has no face that looks the other way from the one that moved
        // there. Such a one bounds a hole or a piece that had closed, and `stages` did not see it.
        if !self.looks.is_empty() {
            for face in &mut faces {
                let (up, q) = (face.n.dot(g.m) > 0.0, flat(face.inside));
                let mut stands = false;
                let mut behind = Vec::new();
                // By name: the weld may have taken polygons out.
                for (src, round) in cop.around(q, budget, stop)? {
                    // A step's own face is of no face given.
                    let out = self.looks.get(&src).map_or_else(
                        || self.swept.is_empty() && cop.looks_up(src),
                        |n| n.dot(g.m) > 0.0,
                    );
                    if (round > 0) == up {
                        stands |= out == up;
                        behind.push(src);
                    }
                }
                if stands || !cop_was.named(up, q, budget, stop)?.is_empty() {
                    continue;
                }
                if !self.swept.is_empty() {
                    return Err(topology(asks));
                }
                face.back = true;
                face.behind = behind;
                // The pieces' ends are the corners of the loops.
                for l in &face.loops {
                    read(budget, l.len() * cuts.len(), stop)?;
                    face.strays |= l
                        .iter()
                        .any(|&p| cuts.iter().any(|&c| (lift(c) - p).length() <= tol));
                }
            }
        }
        // Of a polygon more inside out than not, the area says it looks the other way. Where that
        // names nothing here, what is left the right way round is named by how the outline winds
        // round it (PF8509). A face with a piece here that looks the other way keeps that one alone.
        let named: BTreeSet<Src> = faces.iter().flat_map(|f: &Out| f.srcs.clone()).collect();
        for face in faces.iter_mut().filter(|f| f.srcs.is_empty()) {
            let up = face.n.dot(g.m) > 0.0;
            let q = flat(face.inside);
            face.srcs = cop
                .around(q, budget, stop)?
                .into_iter()
                .filter(|(src, round)| {
                    !named.contains(src) && if up { *round > 0 } else { *round < 0 }
                })
                .map(|r| r.0)
                .collect();
            // What the raw offset has nothing of here, and the body as given has.
            if face.srcs.is_empty() {
                face.srcs = cop_was.named(up, q, budget, stop)?.into_iter().collect();
            }
        }
        // Planes joined over a gap close it, and the gap is of no face of the result.
        let mut shut = false;
        if g.gap > 0.0 {
            let there = sides.iter().zip(&stands);
            let samples = there.filter_map(|(s, at)| s.map(|s| [(s.0, at[0]), (s.1, at[1])]));
            for (q, (up, down)) in samples.flatten() {
                shut = up == down
                    && !cop.named(true, q, budget, stop)?.is_empty()
                    && !cop.named(false, q, budget, stop)?.is_empty();
                if shut {
                    break;
                }
            }
        }
        Ok(Level {
            faces,
            moved,
            shut,
            unsure,
        })
    }
}

/// How far [`Soup::faces_on`] moved points on a plane (PF3879): the farthest it took a
/// corner of a polygon crossing the plane onto it or [`arrange`] joined two points, and the
/// polygons crossing the plane that gave it segments.
struct Moved {
    by: f64,
    beside: Vec<usize>,
}

/// A plane of the raw offset and the polygons on it.
struct Group {
    m: Vec3,
    c: f64,
    polys: Vec<usize>,
    /// The largest distance between two planes joined into this one, 0 for none.
    gap: f64,
}

/// The loops on one plane, by the face or step they are of. A face winds round a point by all its loops
/// together: in a hole of it, where two of them do, it is not.
#[derive(Default)]
struct Flats {
    of: BTreeMap<Src, Vec<Flat>>,
}

/// A loop on the plane, and whether it looks up by itself. A hole looks the other way than its face.
struct Flat {
    up: bool,
    at: Cover,
}

impl Flats {
    fn add(&mut self, src: Src, up: bool, pts: Vec<Point2>) {
        let at = Cover::new(pts);
        self.of.entry(src).or_default().push(Flat { up, at });
    }

    fn looks_up(&self, src: Src) -> bool {
        self.of
            .get(&src)
            .and_then(|l| l.first())
            .is_some_and(|l| l.up)
    }

    /// Those that wind round `q`, and how often.
    ///
    /// # Errors
    ///
    /// As [`around`].
    fn around(
        &self,
        q: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(Src, i32)>, OffsetError> {
        let mut found = Vec::new();
        for (&src, loops) in &self.of {
            let round = around(loops.iter().map(|l| &l.at), q, budget, stop)?;
            if round != 0 {
                found.push((src, round));
            }
        }
        Ok(found)
    }

    /// Those that wind round `q` with a loop round it that looks `up`, or down.
    ///
    /// # Errors
    ///
    /// As [`around`].
    fn named(
        &self,
        up: bool,
        q: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeSet<Src>, OffsetError> {
        let mut found = BTreeSet::new();
        for (src, _) in self.around(q, budget, stop)? {
            for l in self.of.get(&src).into_iter().flatten() {
                if l.up == up && around([&l.at], q, budget, stop)? != 0 {
                    found.insert(src);
                    break;
                }
            }
        }
        Ok(found)
    }
}

/// What a segment on a plane may wind about, of one solid: the raw offset's parts above the plane, its
/// polygons on it, and the same of the body as given, [`WAS`] after them.
const KINDS: usize = 4;
const ABOVE: usize = 0;
const ON_IT: usize = 1;
const WAS: usize = 2;

/// How often `loops` wind round `q` together. Each is charged a unit, and where `q` is within its box, its
/// corners ([`wind_paid`]).
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn around<'a>(
    loops: impl IntoIterator<Item = &'a Cover>,
    q: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<i32, OffsetError> {
    let mut round = 0;
    for l in loops {
        let near = l.gap_sq(q) <= 0.0;
        read(budget, 1, stop)?;
        if near {
            round += wind_paid(&l.pts, |p| *p, q, budget, stop)?;
        }
    }
    Ok(round)
}

/// Whether `riser` is the riser of a step that the move turns over: it lies between two faces of `body` that run level, up
/// from the one in a hollow edge and up to the other in an outer one, and the one that lay lower comes to lie higher. A wall
/// along the step has an outer edge with both and is none. Of several such pairs each has to change places. And what stands
/// of its back in `outs` lies between the two where they come to lie: a back that goes on past one of them bounds what is
/// not there. Two that run level agree in direction to [`SAME_DIR`] alone, which far out is more than `tol`: each is
/// measured by its own plane, at the place in question.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], a unit for each edge of it, each pair of level faces and each face made, and for each corner
/// of a back of it the pairs; [`OffsetError::Stopped`].
fn passed_over(
    body: &Brep,
    (planes, outs): (&BTreeMap<Src, &In>, &[Out]),
    riser: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let Some(face) = body.face(riser) else {
        return Ok(false);
    };
    let Surface::Plane(on) = face.surface() else {
        return Ok(false);
    };
    // each with a point of its edge
    let mut lower: Vec<(&In, Vec3)> = Vec::new();
    let mut upper: Vec<(&In, Vec3)> = Vec::new();
    for u in face.uses() {
        read(budget, 1, stop)?;
        let edge = u.edge();
        let way = edge.end().point() - edge.start().point();
        let way = if u.sense() == Sense::Forward {
            way
        } else {
            -way
        };
        let into = on.frame().z().as_vec().cross(way);
        // (two faces to an edge here, as `inputs` has asked)
        for n in edge.fins().filter(|n| n.face != riser) {
            let Some(&beside) = planes.get(&Src::Face(n.face)) else {
                continue;
            };
            let at = edge.start().point().to_vec();
            if beside.n.dot(into) > 0.0 {
                lower.push((beside, at));
            } else {
                upper.push((beside, at));
            }
        }
    }
    // The one now below and the one now above.
    let mut passed: Vec<[Pl; 2]> = Vec::new();
    for (a, at) in lower {
        read(budget, upper.len(), stop)?;
        for (b, to) in &upper {
            if (a.n - b.n).max_dimension() > SAME_DIR || b.h - b.n.dot(at) <= tol {
                continue;
            }
            let [low, high] = [b.after(), a.after()];
            if [at, *to]
                .iter()
                .any(|p| high.over(*p) + tol >= low.over(*p))
            {
                return Ok(false);
            }
            passed.push([low, high]);
        }
    }
    if passed.is_empty() {
        return Ok(false);
    }
    let riser = Src::Face(riser);
    read(budget, outs.len(), stop)?;
    for o in outs.iter().filter(|o| o.back) {
        read(budget, o.srcs.len() + o.behind.len(), stop)?;
        if !o.srcs.contains(&riser) && !o.behind.contains(&riser) {
            continue;
        }
        let corners = o.loops.iter().map(Vec::len).sum::<usize>();
        read(budget, corners * passed.len(), stop)?;
        let between = |[low, high]: &[Pl; 2]| {
            let on = |p: &Vec3| low.over(*p) >= -tol && high.over(*p) <= tol;
            o.loops.iter().flatten().all(on)
        };
        if !passed.iter().any(between) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `faces` names two different ones of `moved`. One face with several loops may be named once for each.
fn two_of(faces: &[Src], moved: &BTreeSet<Src>) -> bool {
    let mut on = faces.iter().filter(|f| moved.contains(f));
    let first = on.next();
    on.any(|f| Some(f) != first)
}

/// A face that was used up on the way between those round it ([`again::Ran::Nobody`]), and has a piece in the result all
/// the same, with the edge it closed at: nothing is left of it, so what the piece bounds is counted wrong. Asked where
/// two faces that moved are at the edges that gave way there ([`again::Went::groups`]), and one of the two that meet
/// past it stays. One face alone that moved on past one that stays closes so too, and stands out over that one as it is
/// meant to; and where both go, as in a shell, two walls may well meet past one between them.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn outlived(
    went: &again::Went,
    moved: &BTreeSet<Src>,
    outs: &[Out],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(again::Pair, Src)>, OffsetError> {
    let used_up = |g: &again::Gave| g.whole && g.end_stays && g.ran == again::Ran::Nobody;
    read(budget, went.gave.len(), stop)?;
    if !went.gave.iter().any(used_up) {
        return Ok(None);
    }
    let roots = went.groups(budget, stop)?;
    let mut at: BTreeMap<usize, BTreeSet<Src>> = BTreeMap::new();
    for (g, &root) in went.gave.iter().zip(&roots) {
        read(budget, g.faces.len(), stop)?;
        let on = g.faces.iter().filter(|f| moved.contains(f));
        at.entry(root).or_default().extend(on);
    }
    read(budget, went.gave.len(), stop)?;
    let mut closed: BTreeMap<Src, again::Pair> = BTreeMap::new();
    for (g, root) in went.gave.iter().zip(&roots).filter(|g| used_up(g.0)) {
        if at.get(root).is_some_and(|moved| moved.len() > 1)
            && let Some(&own) = g.faces.first()
        {
            closed.insert(own, g.pair);
        }
    }
    for o in outs {
        read(budget, 1 + o.srcs.len(), stop)?;
        if let Some(first) = o.srcs.first()
            && o.srcs.iter().all(|s| closed.contains_key(s))
            && let Some(&pair) = closed.get(first)
        {
            return Ok(Some((pair, *first)));
        }
    }
    Ok(None)
}

/// The plane with its normal turned so its largest component is positive (ties to the
/// first axis).
fn canonical(pl: Pl) -> (Vec3, f64) {
    let a = [pl.n.x, pl.n.y, pl.n.z];
    let mut big = 0.0_f64;
    let mut sign = 1.0;
    for v in a {
        if v.abs() > big + 1e-12 {
            big = v.abs();
            sign = v.signum();
        }
    }
    (pl.n * sign, pl.c * sign)
}

/// An edge that comes out the other way round, as its two faces tell of it.
struct Round {
    /// Where the use it was first read from starts.
    start: VertexId,
    /// Its two faces, that use's first, their planes, and whether each moves.
    faces: [Option<In>; 2],
    sides: [Key; 2],
    moves: [bool; 2],
    /// The plane that ends it at either end, and whether that one stays.
    ends: [Option<(Key, bool)>; 2],
    /// Its corners in the raw offset.
    at: again::Pair,
    /// Where its ends come to.
    to: [Vec3; 2],
    /// Whether that use runs the other way round its face's outward normal.
    back: bool,
}

impl Round {
    /// Read for the piece beside it ([`shown`]): an edge of a moved face between two that stay, and one of two
    /// faces that stay where a face at its end moves past it.
    fn passed(&self, planes: &[Pl], walls: &BTreeMap<Key, In>) -> Option<shown::Turned> {
        let ends = self.ends.map(|end| end.map(|(_, stays)| stays));
        let plane = |key| get(planes, key, Pl { n: ZERO, c: 0.0 });
        let ask = |i: usize| {
            let [this, that] = if i == 0 { [0, 1] } else { [1, 0] };
            let (this, that) = get(&self.faces, this, None).zip(get(&self.faces, that, None))?;
            Some(shown::Asked {
                id: this.id,
                across: that.id,
                out: this.n,
                roof: that.n,
            })
        };
        let [start, end] = self.ends;
        let mut moved = [None; 2];
        let asked = match self.moves {
            [false, false] if ends.contains(&Some(false)) => {
                moved = [(start, end), (end, start)].map(|(end, next)| {
                    let (key, _) = end.filter(|&(_, stays)| !stays)?;
                    let of = walls.get(&key)?;
                    Some(shown::Wall {
                        n: of.n,
                        h: of.h,
                        c: of.h + of.d,
                        next: plane(next?.0).n,
                    })
                });
                [ask(0), ask(1)]
            }
            _ if ends != [Some(true); 2] => return None,
            [false, false] => return None,
            [true, false] => [ask(0), None],
            [false, true] => [None, ask(1)],
            [true, true] => [None; 2],
        };
        Some(shown::Turned {
            pair: self.at,
            sides: self.sides.map(plane),
            ends: self.ends.map(|end| end.map(|(key, _)| plane(key))),
            to: self.to,
            back: self.back,
            asked,
            moves: self.moves != [false; 2],
            walls: moved,
        })
    }
}

/// How a corner of the body parts in the raw offset.
#[derive(Debug, Clone)]
enum Split {
    /// The default corners: three faces, faces on parallel planes, or four round a corner
    /// whose edges mix in any other way than one unlike three (whose corners close up only
    /// where the moved planes still meet in one point; else the raw offset is not closed
    /// and the change of topology is refused).
    Kept,
    /// Four faces round a convex or concave corner, or round one whose four edges are one
    /// unlike three: the two named, opposite at the corner, become neighbours along a new
    /// edge.
    Joins(FaceId, FaceId),
    /// Two planes cross here, each in two faces that part along an edge of their own: where
    /// each of the four edges ends ([`slides`]).
    Slides(Box<[Slide; 4]>),
}

/// Where an edge at a corner ends in the raw offset: at the meet of these planes.
#[derive(Debug, Clone, Copy)]
struct Slide {
    edge: EdgeId,
    /// Each with its constant before the move.
    planes: [(Pl, f64); 3],
}

/// The corner `v` where two planes cross that are each split there into two faces, every pair
/// moving as one (row PF8509): a wall and the end over it, both cut on along one plane that leans to
/// the wall. Each pair parts along its edge's step plane, and moved these two planes cut the line
/// the pairs meet along at two points. The corner is an edge between them. Of the two edges that
/// run along that line one ends at the one and one at the other, and every edge ends at one point
/// in both its faces, so the raw offset closes. `None` for any other corner.
fn slides(v: scx_brep::Vertex<'_>, planes: &BTreeMap<FaceId, In>, tol: f64) -> Option<Split> {
    if v.edges().nth(4).is_some() {
        return None;
    }
    let face_in = |f: FaceId| planes.get(&f).copied();
    let mut beside = Vec::with_capacity(4);
    for e in v.edges() {
        let mut fins = e.fins().map(|f| face_in(f.face));
        let (Some(Some(a)), Some(Some(b)), None) = (fins.next(), fins.next(), fins.next()) else {
            return None;
        };
        beside.push((e, a, b));
    }
    let one = |a: &In, b: &In| {
        (a.n - b.n).max_dimension() <= SAME_DIR
            && (a.h - b.h).abs() <= tol
            && (a.d - b.d).abs() <= tol
    };
    let (mut parts, mut runs) = (Vec::with_capacity(2), Vec::with_capacity(2));
    for x in &beside {
        let to = if one(&x.1, &x.2) {
            &mut parts
        } else {
            &mut runs
        };
        to.push(x);
    }
    let ([p, q], [_, _], 4) = (parts.as_slice(), runs.as_slice(), beside.len()) else {
        return None;
    };
    if one(&p.1, &q.1) || p.1.n.cross(q.1.n).max_dimension() <= SAME_DIR {
        return None;
    }
    let moved = |i: &In| {
        let c = i.h + i.d;
        (Pl { n: i.n, c }, i.h)
    };
    let to = |(e, a, _): &(Edge<'_>, In, In)| {
        let (from, along) = (e.start().point(), e.end().point() - e.start().point());
        let n = a.n.cross(along).normalized()?.as_vec();
        let c = n.dot(from.to_vec());
        Some([moved(&p.1), moved(&q.1), (Pl { n, c }, c)])
    };
    let (at_p, at_q) = (to(p)?, to(q)?);
    let [r0, r1] = [runs.first()?, runs.get(1)?];
    let slide = |e: &Edge<'_>, planes| Slide {
        edge: e.id(),
        planes,
    };
    Some(Split::Slides(Box::new([
        slide(&p.0, at_p),
        slide(&q.0, at_q),
        slide(&r0.0, at_p),
        slide(&r1.0, at_q),
    ])))
}

/// Whether the walls `x` and `y` at the two ends of an edge between `a` and `b` join where the edge has no
/// length left, the edge a step in both its faces: `a` has a corner that stands in at `x`, `b` at `y`, and
/// `raised` says of the edge that the stock is inside it. The corner of the four faces is then hollow and raised
/// in turn, and what [`wedges`] says of it says this: the edge of the one wedge ends at the plane of the
/// other it comes to last, and where that is `y`'s the two walls join, else `a` and `b` meet on beyond them. `false`
/// where the faces go in and out, or the corner is not of two such wedges.
fn ends_join([a, b]: [&In; 2], [x, y]: [&In; 2], raised: bool, tol: f64) -> bool {
    let four = [a, b, x, y];
    // Moved out the stock is two wedges, along the raised edges, and moved in the open is.
    let out = four.iter().all(|i| i.d >= 0.0);
    if !out && four.iter().any(|i| i.d > 0.0) {
        return false;
    }
    // At `x` the edge of `a` is of the edge's own kind, and at `y` that of `b`.
    let ([p, q], other) = if raised == out {
        ([a, x], b)
    } else {
        ([b, x], a)
    };
    let side = if out { -1.0 } else { 1.0 };
    let along = p.n.cross(q.n);
    let Some(along) = along.normalized().map(scx_num::math::UnitVec3::as_vec) else {
        return false;
    };
    let along = along
        * if side * y.n.dot(along) < 0.0 {
            -1.0
        } else {
            1.0
        };
    let Some(at) = meet3((p.n, p.d), (q.n, q.d), (along, 0.0)) else {
        return false;
    };
    let past = |i: &In| {
        let rate = side * i.n.dot(along);
        (rate > SQUARE).then(|| side * (i.d - i.n.dot(at)) / rate)
    };
    match (past(y), past(other)) {
        (Some(y), Some(other)) => y - other > tol,
        _ => false,
    }
}

/// The corner `v` of four faces where the two edges of one of them run on in one line: a bar's edge that comes
/// down on a cap that stands, and the edge of the bar under it that goes on from there, once the strip between them has
/// closed. That face and its two neighbours meet in no point, moved or not, so the corner can part one way
/// only: the face joins the one across. `None` for any other corner, one with an edge between two faces on one plane too.
fn runs_on(v: scx_brep::Vertex<'_>, planes: &BTreeMap<FaceId, In>) -> Option<Split> {
    let mut round: Vec<[FaceId; 2]> = Vec::with_capacity(4);
    for e in v.edges().take(5) {
        let mut fins = e.fins().map(|f| f.face);
        let (Some(x), Some(y), None) = (fins.next(), fins.next(), fins.next()) else {
            return None;
        };
        // A bend between two faces on one plane is no edge of the shape, and the corner no such one.
        if planes.get(&x)?.n.cross(planes.get(&y)?.n).max_dimension() <= SAME_DIR {
            return None;
        }
        round.push([x, y]);
    }
    if round.len() != 4 {
        return None;
    }
    let to = |f: FaceId| planes.get(&f).map(|i| (i.n, i.h + i.d));
    for (i, e) in round.iter().enumerate() {
        for w in round.iter().skip(i + 1) {
            let (&me, &a) = match e {
                [x, y] if w.contains(x) => (x, y),
                [x, y] if w.contains(y) => (y, x),
                _ => continue,
            };
            let b = w.iter().copied().find(|f| *f != me)?;
            let (me_at, a_at, b_at) = (to(me)?, to(a)?, to(b)?);
            // Neighbours on level planes are read where the face's corners are.
            if a_at.0.cross(b_at.0).max_dimension() > SQUARE && meet3(me_at, a_at, b_at).is_none() {
                return Some(Split::Joins(me, over(v, me)?));
            }
        }
    }
    None
}

/// The corner `v` of four faces whose edges are hollow and raised in turn, as a strip of a wall between
/// two others leaves it where it closes over a floor (#2899): a slot's end wall down to the floor of the
/// slot that crosses it. Moved in, what is not stock there are two wedges, one along each hollow edge,
/// and each stays the wedge of its two moved planes. The edge of the one goes on until it is in the other,
/// past both of its planes, and ends at the one it comes to last: that face joins the farther of the
/// edge's two. Moved out the same holds of the stock and the raised edges. `None` for any other corner,
/// where some faces go in and some out, and where the moved planes still meet in one point.
fn wedges(v: scx_brep::Vertex<'_>, planes: &BTreeMap<FaceId, In>, tol: f64) -> Option<Split> {
    // Each edge's faces, the way it comes to the corner, and whether it is hollow.
    let mut round: Vec<([In; 2], Vec3, bool)> = Vec::with_capacity(4);
    for e in v.edges().take(5) {
        let mut uses = e.uses();
        let (Some(u), Some(w), None) = (uses.next(), uses.next(), uses.next()) else {
            return None;
        };
        let (x, y) = (*planes.get(&u.face().id())?, *planes.get(&w.face().id())?);
        let along = (u.end().point() - u.start().point()).normalized()?.as_vec();
        let Surface::Plane(on) = u.face().surface() else {
            return None;
        };
        let rises = on.frame().z().as_vec().cross(along).dot(y.n);
        if rises.abs() <= SQUARE {
            return None;
        }
        let comes = if u.end().id() == v.id() {
            along
        } else {
            -along
        };
        round.push(([x, y], comes, rises > 0.0));
    }
    let goes = |f: fn(f64) -> bool| round.iter().all(|r| r.0.iter().all(|i| f(i.d)));
    let hollow = if goes(|d| d <= 0.0) {
        true
    } else if goes(|d| d >= 0.0) {
        false
    } else {
        return None;
    };
    let own: Vec<_> = round.iter().filter(|r| r.2 == hollow).collect();
    let others: Vec<_> = round.iter().filter(|r| r.2 != hollow).collect();
    let ([one, other], [_, _]) = (own.as_slice(), others.as_slice()) else {
        return None;
    };
    let ([p, q], [r, s]) = (one.0, other.0);
    if [r.id, s.id].iter().any(|f| [p.id, q.id].contains(f)) {
        return None;
    }
    let moved = |i: &In| (i.n, i.h + i.d);
    let at = meet3(moved(&p), moved(&q), (one.1, one.1.dot(v.point().to_vec())))?;
    // Where the edge comes past the plane of `i`, along its way: before all of it for one beside it.
    let past = |i: &In| {
        let (n, c) = moved(i);
        let side = if hollow { 1.0 } else { -1.0 };
        let (rate, left) = (side * n.dot(one.1), side * (c - n.dot(at)));
        if rate.abs() <= SQUARE {
            return (left < -tol).then_some(f64::NEG_INFINITY);
        }
        (rate > 0.0).then(|| left / rate)
    };
    let (to_r, to_s) = (past(&r)?, past(&s)?);
    let apart = (to_r - to_s).abs();
    if apart.is_nan() || apart <= tol {
        return None;
    }
    let last = if to_r > to_s { r.id } else { s.id };
    let beside = |f: FaceId| {
        others
            .iter()
            .any(|e| e.0.iter().all(|i| i.id == f || i.id == last))
    };
    let far = [p.id, q.id].into_iter().find(|&f| !beside(f))?;
    Some(Split::Joins(last, far))
}

/// A corner that stands on the rim of a face ([`tip_on_rim`]): the rim's two edges there, and where they and
/// the corner go, each the meet of three planes.
struct OnRim {
    /// Where each of the five edges ends.
    ends: [Slide; 5],
    /// Where the corner goes out over the rim into the wall under it: that wall, and the corner that stands on it.
    cuts: Option<(FaceId, [(Pl, f64); 3])>,
    /// Where it goes out over the rim under a wall that is parallel to the corner's own edge: the end's plane goes on
    /// there as the roof of what the corner cuts, between its two walls and that one.
    roof: Option<Roof>,
}

/// What a corner cuts under the wall it passes: a triangle on the plane of a floor, seen from below.
struct Roof {
    /// The floor.
    of: In,
    /// The corner's edge, which names it.
    edge: EdgeId,
    /// Each with the constant before the move, as in [`Slide`].
    corners: [[(Pl, f64); 3]; 3],
}

/// The corner `v` of five edges where the corner of a taller bar stands on the rim of a lower one's end, or the
/// corner of a deeper slot on the rim of a shallower one's floor: what a strip between them leaves there once it
/// has closed. The end is there twice, on either side of the corner, as one face or as two on one plane that go
/// as far. As the walls go on the corner leaves the rim for the end's inside, and nothing holds the two
/// together: the rim runs on straight, and the corner is one of three faces. Where it leaves the other way, out over
/// the rim, its two walls cut the wall under it: the rim ends at either of them, and the corner is in that wall. So a
/// slot's floor corner goes on that has come to the side wall of a slot it crosses, between the two of them a strip of
/// the end wall that has closed there. `None` for any other corner.
fn tip_on_rim(v: scx_brep::Vertex<'_>, planes: &BTreeMap<FaceId, In>, tol: f64) -> Option<OnRim> {
    if v.edges().take(6).count() != 5 {
        return None;
    }
    let mut round: Vec<(EdgeId, [In; 2], Vec3)> = Vec::with_capacity(5);
    for e in v.edges() {
        let mut fins = e.fins().map(|f| planes.get(&f.face).copied());
        let (Some(Some(x)), Some(Some(y)), None) = (fins.next(), fins.next(), fins.next()) else {
            return None;
        };
        let far = if e.start().id() == v.id() {
            e.end()
        } else {
            e.start()
        };
        round.push((e.id(), [x, y], far.point() - v.point()));
    }
    let one = |a: &In, b: &In| {
        (a.n - b.n).max_dimension() <= SAME_DIR && (a.h - b.h).abs() <= tol && a.d == b.d
    };
    let of = |p: &[In; 2], i: &In| p.iter().any(|j| one(i, j));
    // The two edges between one pair of planes are the rim.
    let pairs = (0..5).flat_map(|i| (i + 1..5).map(move |j| (i, j)));
    let mut rims = pairs.filter_map(|(i, j)| Some((round.get(i)?, round.get(j)?)));
    let (first, second) = rims.find(|(a, b)| a.1.iter().all(|i| of(&b.1, i)))?;
    let others: Vec<_> = (round.iter())
        .filter(|e| e.0 != first.0 && e.0 != second.0)
        .collect();
    // The end meets both walls of the corner, and the wall under the rim neither.
    let on = |i: &In| others.iter().filter(|e| of(&e.1, i)).count();
    let [x, y] = first.1;
    let (end, under) = match (on(&x), on(&y)) {
        (2, 0) => (x, y),
        (0, 2) => (y, x),
        _ => return None,
    };
    let up = others.iter().find(|e| !of(&e.1, &end))?;
    let feet: Vec<_> = others.iter().filter(|e| of(&e.1, &end)).collect();
    let ([p, q], [f, g]) = (up.1, feet.as_slice()) else {
        return None;
    };
    if !(of(&f.1, &p) && of(&g.1, &q) || of(&f.1, &q) && of(&g.1, &p)) {
        return None;
    }
    let moved = |i: &In| {
        let c = i.h + i.d;
        (Pl { n: i.n, c }, i.h)
    };
    let to = |i: &In| (i.n, i.h + i.d);
    let tip = meet3(to(&end), to(&p), to(&q))?;
    // Which way the end lies from the rim, by both feet of the corner's walls on it.
    let [f, g] = [f, g].map(|e| under.n.dot(e.2));
    let out = under.n.dot(tip) - (under.h + under.d);
    if f * g <= 0.0 || out.abs() <= tol {
        return None;
    }
    let slide = |e: &(EdgeId, [In; 2], Vec3), planes| Slide { edge: e.0, planes };
    let [foot, other] = feet.as_slice() else {
        return None;
    };
    if out * f > 0.0 {
        let along = first.2.normalized()?.as_vec();
        let c = along.dot(v.point().to_vec());
        let square = (Pl { n: along, c }, c);
        let on = [moved(&end), moved(&under), square];
        let tip = [moved(&end), moved(&p), moved(&q)];
        return Some(OnRim {
            ends: [
                slide(first, on),
                slide(second, on),
                slide(up, tip),
                slide(foot, tip),
                slide(other, tip),
            ],
            cuts: None,
            roof: None,
        });
    }
    // Each half of the rim ends at the wall whose foot is the nearer to it.
    let lean = |e: &(EdgeId, [In; 2], Vec3)| Some(e.2.normalized()?.as_vec().dot(first.2));
    let (a, b) = (lean(foot)?, lean(other)?);
    let [near, far] = if a > b { [foot, other] } else { [other, foot] };
    let wall = |e: &(EdgeId, [In; 2], Vec3)| if of(&e.1, &p) { p } else { q };
    let at = |e| [moved(&end), moved(&under), moved(&wall(e))];
    // An upright corner beside an upright wall never comes to stand on it: it stays on the floor's plane, under the wall.
    let level = p.n.cross(q.n).dot(under.n).abs() <= SQUARE;
    let tip = [
        moved(if level { &end } else { &under }),
        moved(&p),
        moved(&q),
    ];
    if !level {
        meet3(to(&under), to(&p), to(&q))?;
    }
    Some(OnRim {
        ends: [
            slide(first, at(near)),
            slide(near, at(near)),
            slide(up, tip),
            slide(far, at(far)),
            slide(second, at(far)),
        ],
        cuts: (!level).then_some((under.id, tip)),
        roof: level.then(|| Roof {
            of: end,
            edge: up.0,
            corners: [at(near), at(far), tip],
        }),
    })
}

/// The face opposite `me` at the corner `v` of four faces and four edges, the one that shares no
/// edge with it there.
fn over(v: scx_brep::Vertex<'_>, me: FaceId) -> Option<FaceId> {
    let pairs: Vec<Vec<FaceId>> = v
        .edges()
        .map(|e| e.fins().map(|f| f.face).collect())
        .collect();
    let (mine, others): (Vec<_>, Vec<_>) = pairs.iter().partition(|p| p.contains(&me));
    let ([_, _], [p, q]) = (mine.as_slice(), others.as_slice()) else {
        return None;
    };
    let mut both = p.iter().filter(|f| q.contains(f));
    both.next().copied().filter(|_| both.next().is_none())
}

/// The face `me` joins at a split corner, if it is one of the pair.
fn joined_to(pair: (FaceId, FaceId), me: FaceId) -> Option<FaceId> {
    match pair {
        (x, y) if x == me => Some(y),
        (x, y) if y == me => Some(x),
        _ => None,
    }
}

/// The way the body bends at every edge of the corner `v`: out (`true`) or in. `None` where it bends both ways.
/// An edge between two such corners that turns round leaves nothing to be cut off: what the raw offset has there is
/// wound the other way than stock, or than what is left of it.
fn one_way(v: scx_brep::Vertex<'_>, planes: &BTreeMap<FaceId, In>, tol: f64) -> Option<bool> {
    bends(v, planes, tol, |_| true)
}

/// The way of a move that takes a face off the corner `v` whole, each edge it has there turned round (`ran`): out
/// (`true`) where it goes out and the body bends out at all of them, in where it goes in and the body bends in. The
/// faces that stay there may bend either way (the walls at an L's inside corner). They are cut by what comes over the
/// corner, from both sides of it, and where the two lie over each other stock lies over stock, or a gap over a gap.
fn left(
    v: scx_brep::Vertex<'_>,
    planes: &BTreeMap<FaceId, In>,
    ran: &BTreeMap<EdgeId, Ran>,
    tol: f64,
) -> Option<bool> {
    let goes = |f: &FaceId| planes.get(f).map_or(0.0, |p| p.d);
    let mut way = None;
    for e in v.edges() {
        for f in e.fins().map(|x| x.face).filter(|f| goes(f) != 0.0) {
            let out = goes(&f) > 0.0;
            if !ran.contains_key(&e.id()) || way.is_some_and(|w| w != out) {
                return None;
            }
            way = Some(out);
        }
    }
    way.filter(|_| bends(v, planes, tol, |f| goes(&f) != 0.0) == way)
}

/// The way the body bends at the edges of the corner `v` from those faces there that are `asked` for: out (`true`)
/// where all of them end behind the plane of each. `None` where it bends both ways.
fn bends(
    v: scx_brep::Vertex<'_>,
    planes: &BTreeMap<FaceId, In>,
    tol: f64,
    asked: impl Fn(FaceId) -> bool,
) -> Option<bool> {
    let far = v.edges().map(|e| {
        let far = if e.start().id() == v.id() {
            e.end()
        } else {
            e.start()
        };
        far.point().to_vec()
    });
    let far: Vec<Vec3> = far.collect();
    let (mut out, mut into) = (true, true);
    for f in v.edges().flat_map(|e| e.fins().map(|x| x.face)) {
        if !asked(f) {
            continue;
        }
        let p = planes.get(&f)?;
        for q in &far {
            let h = p.n.dot(*q) - p.h;
            out &= h <= tol;
            into &= h >= -tol;
        }
    }
    (out != into).then_some(out)
}

/// How the corner `v` parts (research 80 `OF13 as built`). Four plane faces round a
/// corner move to planes that in general no longer meet in one point, and each face's
/// default corner (its plane with its two neighbours') leaves a gap: the corner becomes an
/// edge between two opposite faces (the pin's wr657 lesson, "the corner becomes the edge the
/// offset needs"). Near a convex corner the body is the intersection of the four faces'
/// half-spaces, so the moved corner is their intersection's: faces `b` and `d` join when the
/// meet of `a`, `b` and `d` lies inside `c`'s moved half-space, else `a` and `c` join. Near a
/// concave corner the body is the union, and the test turns round. Faces on one plane,
/// three faces, or moved planes that still meet in one point keep the default corners.
fn split(v: scx_brep::Vertex<'_>, planes: &BTreeMap<FaceId, In>, tol: f64) -> Split {
    let edges: Vec<_> = v.edges().take(5).collect();
    if edges.len() != 4 {
        return Split::Kept;
    }
    let face_in = |f: FaceId| planes.get(&f).copied();
    let mut faces: Vec<FaceId> = Vec::with_capacity(4);
    let mut pairs: Vec<(FaceId, FaceId)> = Vec::with_capacity(4);
    for e in &edges {
        let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let [x, y] = fins.as_slice() else {
            return Split::Kept;
        };
        if x == y {
            return Split::Kept;
        }
        pairs.push((*x.min(y), *x.max(y)));
        for f in [*x, *y] {
            if !faces.contains(&f) {
                faces.push(f);
            }
        }
    }
    faces.sort_unstable();
    let Ok(four) = <[FaceId; 4]>::try_from(faces) else {
        return Split::Kept;
    };
    let Some(planes) = four
        .iter()
        .map(|&f| face_in(f))
        .collect::<Option<Vec<In>>>()
    else {
        return Split::Kept;
    };
    for (i, p) in planes.iter().enumerate() {
        for q in planes.iter().skip(i + 1) {
            if p.n.cross(q.n).max_dimension() <= 1e-9 {
                return Split::Kept;
            }
        }
    }
    // Convex: every far end of the corner's edges behind every face's own plane; concave:
    // in front of every one it does not lie on.
    let ends: Vec<Vec3> = edges
        .iter()
        .map(|e| {
            let far = if e.start().id() == v.id() {
                e.end()
            } else {
                e.start()
            };
            far.point().to_vec()
        })
        .collect();
    let side = |s: f64| s.abs() <= tol;
    let convex = planes
        .iter()
        .all(|p| ends.iter().all(|q| p.n.dot(*q) - p.h <= tol));
    let concave = planes
        .iter()
        .all(|p| ends.iter().all(|q| p.n.dot(*q) - p.h >= -tol))
        && !planes
            .iter()
            .all(|p| ends.iter().all(|q| side(p.n.dot(*q) - p.h)));
    if !convex && !concave {
        return mixed(v, &edges, &pairs, &planes, tol);
    }
    // The faces opposite each other share no edge at the corner: (a, c) and (b, d).
    let meets = |x: FaceId, y: FaceId| pairs.contains(&(x.min(y), x.max(y)));
    let [f0, f1, f2, f3] = four;
    let (a, b, c, d) = if !meets(f0, f1) {
        (f0, f2, f1, f3)
    } else if !meets(f0, f2) {
        (f0, f1, f2, f3)
    } else {
        (f0, f1, f3, f2)
    };
    if meets(a, c) || meets(b, d) {
        return Split::Kept;
    }
    let moved = |f: FaceId| planes.iter().find(|p| p.id == f).map(|p| (p.n, p.h + p.d));
    let (Some(ma), Some(mb), Some(mc), Some(md)) = (moved(a), moved(b), moved(c), moved(d)) else {
        return Split::Kept;
    };
    let Some(at) = meet3(ma, mb, md) else {
        return Split::Joins(a, c);
    };
    let (nc, cc) = mc;
    // The moved planes still meet in one point: the default corners close up.
    if (nc.dot(at) - cc).abs() <= tol {
        return Split::Kept;
    }
    let inside = nc.dot(at) <= cc;
    if inside == convex {
        Split::Joins(b, d)
    } else {
        Split::Joins(a, c)
    }
}

/// The two of `four` faces, each with its outward normal, its height along it and how far it goes,
/// that come to share an edge where the corner `v` they meet at parts ([`split`]); `None` where none do.
pub(crate) fn parts(
    v: scx_brep::Vertex<'_>,
    four: &[(FaceId, Vec3, f64, f64); 4],
    tol: f64,
) -> Option<[FaceId; 2]> {
    let planes = four.map(|(id, n, h, d)| {
        let of = RegionId::OUTSIDE;
        (id, In { id, of, n, h, d })
    });
    match split(v, &BTreeMap::from(planes), tol) {
        Split::Joins(a, b) => Some([a, b]),
        Split::Kept | Split::Slides(_) => None,
    }
}

/// How a corner of four plane faces parts when one of its edges is unlike the other three
/// (the pin's #28040, a loft continued flush by an extrusion: three edges convex and one
/// concave, or the reverse). Let `p` and `q` be the faces at the odd edge, `s` the other
/// face beside `q` and `r` the one beside `p`. Where the three are convex the body near the
/// corner is `r ∩ s ∩ (p ∪ q)`, and so is the moved body in the moved half-spaces; where they
/// are concave, its complement is. Along the odd edge's moved line the body ends at `r`'s or
/// at `s`'s moved plane, whichever it meets first: if the meet of `p`, `q` and `s` lies
/// inside `r`'s moved half-space (outside it, for concave), the line ends on `s`, a corner of
/// `p`, `q` and `s`, and `p` joins `s`; else `q` joins `r`. Each edge is read by its far
/// neighbour: the other edge of one face at the corner ends behind the other face's plane
/// (convex) or in front of it (concave); an edge where that end lies on the plane keeps the
/// default corners.
fn mixed(
    v: scx_brep::Vertex<'_>,
    edges: &[Edge<'_>],
    pairs: &[(FaceId, FaceId)],
    planes: &[In],
    tol: f64,
) -> Split {
    let plane = |f: FaceId| planes.iter().find(|p| p.id == f).copied();
    let far = |e: &Edge<'_>| {
        let end = if e.start().id() == v.id() {
            e.end()
        } else {
            e.start()
        };
        end.point().to_vec()
    };
    // Each edge's kind: `Some(true)` convex, `Some(false)` concave.
    let mut kinds = Vec::with_capacity(4);
    for (i, &(x, y)) in pairs.iter().enumerate() {
        let next = pairs
            .iter()
            .enumerate()
            .find(|&(j, &(a, b))| j != i && (a == y || b == y));
        let (Some((j, _)), Some(px)) = (next, plane(x)) else {
            return Split::Kept;
        };
        let Some(e) = edges.get(j) else {
            return Split::Kept;
        };
        let s = px.n.dot(far(e)) - px.h;
        if s.abs() <= tol {
            return Split::Kept;
        }
        kinds.push(s < 0.0);
    }
    let Some(odd) = kinds.try_into().ok().and_then(scx_bodyq::odd_edge) else {
        return Split::Kept;
    };
    let Some(&(p, q)) = pairs.get(odd.at) else {
        return Split::Kept;
    };
    let meets = |x: FaceId, y: FaceId| pairs.contains(&(x.min(y), x.max(y)));
    let others: Vec<FaceId> = planes
        .iter()
        .map(|i| i.id)
        .filter(|&f| f != p && f != q)
        .collect();
    let [o0, o1] = others.as_slice() else {
        return Split::Kept;
    };
    let (s, r) = if meets(q, *o0) {
        (*o0, *o1)
    } else {
        (*o1, *o0)
    };
    if !(meets(q, s) && meets(p, r) && meets(r, s)) {
        return Split::Kept;
    }
    let moved = |f: FaceId| plane(f).map(|i| (i.n, i.h + i.d));
    let (Some(mp), Some(mq), Some(ms), Some((nr, cr))) = (moved(p), moved(q), moved(s), moved(r))
    else {
        return Split::Kept;
    };
    let Some(at) = meet3(mp, mq, ms) else {
        return Split::Kept;
    };
    // The moved planes still meet in one point: the default corners close up.
    if (nr.dot(at) - cr).abs() <= tol {
        return Split::Kept;
    }
    // `r` is not at the odd edge
    if (nr.dot(at) <= cr) == odd.corner_within(false) {
        Split::Joins(p, s)
    } else {
        Split::Joins(q, r)
    }
}

/// The point on three planes `n . x = c`, `None` when they do not meet in one.
fn meet3(p1: (Vec3, f64), p2: (Vec3, f64), p3: (Vec3, f64)) -> Option<Vec3> {
    let (c23, c31, c12) = (p2.0.cross(p3.0), p3.0.cross(p1.0), p1.0.cross(p2.0));
    let det = p1.0.dot(c23);
    if det.abs() < 1e-9 {
        return None;
    }
    Some((c23 * p1.1 + c31 * p2.1 + c12 * p3.1) / det)
}

/// How far off [`meet3`] may be for three planes whose constants are no greater than `far`, that meet `at` a place with
/// the determinant `det` ([`again`]).
fn rounding(far: f64, at: Vec3, det: f64) -> f64 {
    32.0 * f64::EPSILON * (far + at.length()) / det
}

/// Planes and corners by key, for the raw offset.
#[derive(Clone)]
struct Builder {
    /// The plane of each key. Faces that come to one plane from two have a key each, so that a corner's way tells
    /// whose it is ([`again`]); from [`Soup::on`] on the first one stands for all.
    planes: Vec<Pl>,
    /// Of each key the constant of its plane before the move, and the first key of the plane it ends on.
    came: Vec<(f64, Key)>,
    points: Vec<Vec3>,
    /// How far off each of them may be by [`rounding`].
    offs: Vec<f64>,
    corners: BTreeMap<[Key; 3], Option<usize>>,
    tol: f64,
    /// Each key's joined planes that differ from its own (direction or constant), for
    /// [`Soup::gaps`] to read over the key's polygons.
    joined: BTreeMap<Key, Vec<Pl>>,
}

impl Builder {
    const fn new(tol: f64) -> Self {
        Self {
            planes: Vec::new(),
            came: Vec::new(),
            points: Vec::new(),
            offs: Vec::new(),
            corners: BTreeMap::new(),
            tol,
            joined: BTreeMap::new(),
        }
    }

    /// The key of the plane a face goes to, from where it lay.
    fn moved(&mut self, face: &In) -> Key {
        let (n, c) = (face.n, face.h + face.d);
        self.plane(Pl { n, c }, face.h)
    }

    /// The key of `pl`, whose constant was `from` before the move: the same for one plane however it was reached
    /// (either sense), and another one where it came there from elsewhere.
    fn plane(&mut self, pl: Pl, from: f64) -> Key {
        let (m, c) = canonical(pl);
        let from = canonical(Pl { n: pl.n, c: from }).1;
        let Some(k) = self.planes.iter().position(|q| {
            let (qm, qc) = canonical(*q);
            (qm - m).max_dimension() <= SAME_DIR && (qc - c).abs() <= self.tol
        }) else {
            return self.add(Pl { n: m, c }, from, self.planes.len());
        };
        let base = get(&self.planes, k, pl);
        let (km, kc) = canonical(base);
        if km != m || kc != c {
            let at = self.joined.entry(k).or_default();
            if !at.iter().any(|q| q.n == m && q.c == c) {
                at.push(Pl { n: m, c });
            }
        }
        let same = |&(was, first): &(f64, Key)| first == k && (was - from).abs() <= self.tol;
        match self.came.iter().position(same) {
            Some(key) => key,
            None => self.add(base, from, k),
        }
    }

    fn add(&mut self, pl: Pl, from: f64, first: Key) -> Key {
        self.planes.push(pl);
        self.came.push((from, first));
        self.planes.len() - 1
    }

    /// The key that stands for all of the plane of `k`, from wherever faces came to it.
    fn all(&self, k: Key) -> Key {
        self.came.get(k).map_or(k, |c| c.1)
    }

    /// Whether two keys are of one plane at the end of the move.
    fn one(&self, a: Key, b: Key) -> bool {
        self.all(a) == self.all(b)
    }

    /// The step plane of a line edge on faces of normal `n`: through it, square to them.
    fn step(&mut self, e: &Edge<'_>, n: Vec3) -> Option<Key> {
        let (a, b) = (e.start().point(), e.end().point());
        let s = n.cross(b - a).normalized()?.as_vec();
        let c = s.dot(a.to_vec());
        Some(self.plane(Pl { n: s, c }, c))
    }

    fn parallel(&self, a: Key, b: Key) -> bool {
        let (pa, pb) = (
            get(&self.planes, a, Pl { n: ZERO, c: 0.0 }),
            get(&self.planes, b, Pl { n: ZERO, c: 0.0 }),
        );
        pa.n.cross(pb.n).max_dimension() <= 1e-9
    }

    /// The meet of three planes, solved once per set of keys; `None` when they do not meet
    /// in a point. Where faces came to one of them from two places, each has a corner of its own on it, all in one
    /// place now: [`Soup::weld`] joins them.
    fn corner(&mut self, a: Key, b: Key, c: Key) -> Option<usize> {
        let mut keys = [a, b, c];
        keys.sort_unstable();
        if let Some(&p) = self.corners.get(&keys) {
            return p;
        }
        let all = keys.map(|k| self.all(k));
        if all != keys {
            let [a, b, c] = all;
            let at = self.corner(a, b, c).map(|p| {
                self.points.push(get(&self.points, p, ZERO));
                self.offs.push(get(&self.offs, p, 0.0));
                self.points.len() - 1
            });
            self.corners.insert(keys, at);
            return at;
        }
        let [p1, p2, p3] = keys.map(|k| get(&self.planes, k, Pl { n: ZERO, c: 0.0 }));
        let (c23, c31, c12) = (p2.n.cross(p3.n), p3.n.cross(p1.n), p1.n.cross(p2.n));
        let det = p1.n.dot(c23);
        let at = if det.abs() < 1e-9 {
            None
        } else {
            let p = (c23 * p1.c + c31 * p2.c + c12 * p3.c) / det;
            let far = p1.c.abs().max(p2.c.abs()).max(p3.c.abs());
            self.points.push(p);
            self.offs.push(rounding(far, p, det.abs()));
            Some(self.points.len() - 1)
        };
        self.corners.insert(keys, at);
        at
    }
}

/// The part of a polygon (`ids`, `pts`, `side`: signed distances, zero on the plane) on one
/// side of the plane, and its edges lying in the plane (Sutherland and Hodgman). A crossing
/// is computed from its edge's ends in id order, so two polygons sharing the edge share it.
fn clip(
    ids: &[usize],
    pts: &[Vec3],
    side: &[f64],
    keep_above: bool,
) -> (Vec<Vec3>, Vec<[Vec3; 2]>) {
    let k = pts.len();
    let keep = |s: f64| if keep_above { s >= 0.0 } else { s <= 0.0 };
    let mut out: Vec<(Vec3, bool)> = Vec::with_capacity(k + 2);
    for i in 0..k {
        let j = (i + 1) % k;
        let (a, b) = (get(pts, i, ZERO), get(pts, j, ZERO));
        let (sa, sb) = (get(side, i, 0.0), get(side, j, 0.0));
        if keep(sa) {
            out.push((a, sa == 0.0));
        }
        if (sa > 0.0 && sb < 0.0) || (sa < 0.0 && sb > 0.0) {
            let (p, q, sp, sq) = if get(ids, i, 0) < get(ids, j, 0) {
                (a, b, sa, sb)
            } else {
                (b, a, sb, sa)
            };
            out.push((p + (q - p) * (sp / (sp - sq)), true));
        }
    }
    let n = out.len();
    let mut on = Vec::new();
    for i in 0..n {
        let (a, b) = (
            out.get(i).copied().unwrap_or((ZERO, false)),
            out.get((i + 1) % n).copied().unwrap_or((ZERO, false)),
        );
        if a.1 && b.1 && n >= 2 {
            on.push([a.0, b.0]);
        }
    }
    (out.into_iter().map(|p| p.0).collect(), on)
}

fn cross2(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// The first vertex within `tol`, or a new one, and how far the point moved.
/// A component alone can rule out a match. Keep the rounded length for
/// the decision at the boundary and the distance recorded by the join.
fn vertex(verts: &mut Vec<Point2>, p: Point2, tol: f64) -> (usize, f64) {
    for (i, &q) in verts.iter().enumerate() {
        let d = q - p;
        if d.x.abs() <= tol && d.y.abs() <= tol {
            let by = d.length();
            if by <= tol {
                return (i, by);
            }
        }
    }
    verts.push(p);
    (verts.len() - 1, 0.0)
}

/// [`vertex`], charged the places it looks among before it does.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn place(
    verts: &mut Vec<Point2>,
    p: Point2,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(usize, f64), OffsetError> {
    spend(budget, stop, verts.len())?;
    Ok(vertex(verts, p, tol))
}

/// The places of an arrangement, by the squares [`SQUARES`] zones wide they lie in: [`vertex`] of the few in reach alone, and
/// the same one.
struct Places {
    verts: Vec<Point2>,
    by: BTreeMap<[i64; 2], Vec<usize>>,
    tol: f64,
}

/// How many zones wide the squares are that [`Places`] are sorted into.
// perf: wide enough that one is mostly all there is in reach, and no wider, as places a zone apart may fill it.
const SQUARES: f64 = 16.0;

impl Places {
    const fn new(tol: f64) -> Self {
        Self {
            verts: Vec::new(),
            by: BTreeMap::new(),
            tol,
        }
    }

    /// The square of `p`. Round sizes are well inside theirs and not where four meet. Far out, where these are too many to number, they are as wide as rounding.
    fn square(&self, p: Point2) -> [i64; 2] {
        [p.x, p.y].map(|v| (v / (SQUARES * self.tol) + 0.37).floor() as i64)
    }

    /// The first place within the zone of `p`, or a new one, and how far the point moved. It is charged each
    /// square in reach, mostly one and four at most but for rounding, and the places in it, before those are read.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn place(
        &mut self,
        p: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(usize, f64), OffsetError> {
        // A hair more than the zone, as the distance is rounded.
        let far = Vec2::new(1.01 * self.tol, 1.01 * self.tol);
        let ([x, y], [x2, y2]) = (self.square(p - far), self.square(p + far));
        let mut first: Option<(usize, f64)> = None;
        for x in x..=x2 {
            for y in y..=y2 {
                let there = self.by.get(&[x, y]).map_or(&[][..], |t| t);
                spend(budget, stop, there.len() + 1)?;
                for &i in there {
                    let d = get(&self.verts, i, p) - p;
                    if d.x.abs() <= self.tol
                        && d.y.abs() <= self.tol
                        && first.is_none_or(|f| i < f.0)
                    {
                        let by = d.length();
                        if by <= self.tol {
                            first = Some((i, by));
                        }
                    }
                }
            }
        }
        Ok(first.unwrap_or_else(|| {
            let new = self.verts.len();
            self.verts.push(p);
            self.by.entry(self.square(p)).or_default().push(new);
            (new, 0.0)
        }))
    }
}

/// The pieces of an arrangement and the farthest a point of it moved in the joining.
struct Arranged {
    pieces: Vec<[Point2; 2]>,
    /// The places each piece runs between, by number.
    ends: Vec<[usize; 2]>,
    /// The places, none within `tol` of another.
    verts: Vec<Point2>,
    /// The pieces each segment runs along, from the place of its first end to that of its last without a gap.
    runs: Vec<Run>,
    /// The farthest a segment's end or cut moved to join another place within `tol`: a
    /// short segment (its length), an end taken as the first within `tol` (their
    /// distance), a cut within `tol` of the last taken as it, a short piece dropped (its
    /// length). Read by the caller; which points join does not depend on it (PF3879).
    moved: f64,
}

/// Segment `seg` runs along `piece`, or `back` along it.
struct Run {
    seg: usize,
    piece: usize,
    back: bool,
}

/// A segment to be cut: its number, its ends, its direction and its length, read once for all the
/// segments it is set against.
struct Cutter {
    seg: usize,
    ends: [Point2; 2],
    way: Vec2,
    len: f64,
}

/// Where the others of `lines` cut `line`, or end along it.
fn cuts<'a>(line: &Cutter, lines: impl Iterator<Item = &'a Cutter>, tol: f64) -> Vec<f64> {
    let (i, [a, b], r, rl) = (line.seg, line.ends, line.way, line.len);
    let mut ts = Vec::new();
    for other in lines {
        let (j, [c, d], s, sl) = (other.seg, other.ends, other.way, other.len);
        if i == j {
            continue;
        }
        // Two segments lie along one line where each one's ends are within `tol` of the
        // other's line (row PF4079). Read by distances, not by the angle between them:
        // a segment a few zones long has its direction only to the rounding of its ends
        // over its length, far coarser than its neighbours', so an angle test called a
        // short riser edge and a long side edge along it crossing, and their crossing,
        // read off two nearly parallel lines, fell anywhere along the edge (only in a
        // turned frame: in the world's axes the two are exactly parallel).
        let off_i = |p: Point2| (cross2(r, p - a) / rl).abs();
        let off_j = |p: Point2| (cross2(s, p - c) / sl).abs();
        if off_i(c) <= tol && off_i(d) <= tol && off_j(a) <= tol && off_j(b) <= tol {
            for p in [c, d] {
                let t = (p - a).dot(r) / (rl * rl);
                if t > 0.0 && t < 1.0 {
                    ts.push(t);
                }
            }
            continue;
        }
        let den = cross2(r, s);
        if den != 0.0 {
            let t = cross2(c - a, s) / den;
            let u = cross2(c - a, r) / den;
            let (et, eu) = (tol / rl, tol / sl);
            if t > -et && t < 1.0 + et && u > -eu && u < 1.0 + eu {
                ts.push(t.clamp(0.0, 1.0));
            }
        }
    }
    ts
}

/// The segments cut where they cross or overlap, joined at ends within `tol`, each piece
/// once. Those of `tol` or less come last, and are laid between the places their ends and cuts are at by then:
/// a loop of them alone stays one (row `PF11837`). Each segment charges `budget` the segments it is cut
/// against, before the cuts, and polls `stop` (PF1443); each place looked up is charged those near it, and
/// each cut by a short one the cuts it is set against.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`].
fn arrange(
    segs: &[[Point2; 2]],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Arranged, OffsetError> {
    let line = |(seg, &[c, d]): (usize, &[Point2; 2])| Cutter {
        seg,
        ends: [c, d],
        way: d - c,
        len: (d - c).length(),
    };
    let (long, short): (Vec<Cutter>, Vec<Cutter>) =
        segs.iter().enumerate().map(line).partition(|l| l.len > tol);
    // a short segment moves its ends together by its length
    let mut moved = short.iter().map(|l| l.len).fold(0.0_f64, f64::max);
    let short: Vec<Cutter> = short.into_iter().filter(|l| l.len > 0.0).collect();
    let mut places = Places::new(tol);
    // The places each segment runs between, one after the other.
    let mut laid: Vec<(usize, usize, usize)> = Vec::new();
    // What is left of a long segment where a piece of it is too short to be cut.
    let mut rests: Vec<(usize, Vec<Point2>)> = Vec::new();
    for l in &long {
        spend(budget, stop, segs.len())?;
        let (a, r, rl) = (l.ends[0], l.way, l.len);
        let mut ts = vec![0.0, 1.0];
        ts.extend(cuts(l, long.iter(), tol));
        // A short one cuts it where nothing else does.
        for t in cuts(l, short.iter(), tol) {
            spend(budget, stop, ts.len())?;
            if ts.iter().all(|&o: &f64| (o - t).abs() * rl > tol) {
                ts.push(t);
            }
        }
        ts.sort_by(f64::total_cmp);
        let mut last = 0.0;
        for &t in ts.iter().skip(1) {
            if (t - last) * rl > tol || t == 1.0 {
                let (p, q) = (a + r * last, a + r * t);
                if (q - p).length() > tol {
                    let (vp, bp) = places.place(p, budget, stop)?;
                    let (vq, bq) = places.place(q, budget, stop)?;
                    moved = moved.max(bp).max(bq);
                    laid.push((l.seg, vp, vq));
                } else {
                    moved = moved.max((q - p).length());
                    rests.push((l.seg, vec![p, q]));
                }
                last = t;
            } else {
                moved = moved.max((t - last) * rl);
            }
        }
        // Its last end as cut is that to rounding, and a place a zone away may be told from only one of the two.
        let end = a + r;
        if end != l.ends[1] {
            rests.push((l.seg, vec![end, l.ends[1]]));
        }
    }
    for l in &short {
        spend(budget, stop, segs.len())?;
        let mut ts = vec![0.0, 1.0];
        ts.extend(cuts(l, long.iter().chain(&short), tol));
        ts.sort_by(f64::total_cmp);
        let at = |t: &f64| {
            if *t < 1.0 {
                l.ends[0] + l.way * *t
            } else {
                l.ends[1]
            }
        };
        rests.push((l.seg, ts.iter().map(at).collect()));
    }
    for (seg, pts) in rests {
        spend(budget, stop, pts.len())?;
        let mut last = None;
        for p in pts {
            let (v, by) = places.place(p, budget, stop)?;
            moved = moved.max(by);
            if let Some(last) = last {
                laid.push((seg, last, v));
            }
            last = Some(v);
        }
    }
    spend(budget, stop, laid.len())?;
    Ok(Arranged::of(places.verts, laid, moved))
}

impl Arranged {
    /// Of segments `laid` between places of `verts`, each by its number and the two it runs between.
    fn of(verts: Vec<Point2>, mut laid: Vec<(usize, usize, usize)>, moved: f64) -> Self {
        laid.retain(|&(_, p, q)| p != q);
        let mut pairs: Vec<(usize, usize)> =
            laid.iter().map(|&(_, p, q)| (p.min(q), p.max(q))).collect();
        pairs.sort_unstable();
        pairs.dedup();
        let runs = laid
            .iter()
            .filter_map(|&(seg, p, q)| {
                let piece = pairs.binary_search(&(p.min(q), p.max(q))).ok()?;
                Some(Run {
                    seg,
                    piece,
                    back: p > q,
                })
            })
            .collect();
        let place = |v: usize| get(&verts, v, Point2::new(0.0, 0.0));
        Self {
            pieces: pairs.iter().map(|&(p, q)| [place(p), place(q)]).collect(),
            ends: pairs.iter().map(|&(p, q)| [p, q]).collect(),
            runs,
            moved,
            verts,
        }
    }

    /// The cells of the pieces. Two lines a hair within the zone of each other may be joined at one end and
    /// not at the other, and then their pieces cross: those are cut there, at a place of their own or one within
    /// the zone, until none does. The cells are read only once no two cross, as they tell nothing of pieces that
    /// do ([`Cells::of`]). `None` where that does not end in [`UNCROSSED`] turns, or the segments do not close.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn cells(
        &mut self,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Cells>, OffsetError> {
        for _ in 0..UNCROSSED {
            if !self.uncross(tol, budget, stop)? {
                return Cells::of(&self.pieces, &self.ends, tol, budget, stop);
            }
        }
        Ok(None)
    }

    /// The pieces cut where two of them meet but at an end of both, by the exact signs: where they cross, and
    /// where one runs over the end of another, so along it too. Whether any did. They are swept in x: each is charged
    /// those that reach it there, before they are read.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn uncross(&mut self, tol: f64, budget: &mut Budget, stop: &Stop) -> Result<bool, OffsetError> {
        read(budget, 2 * self.pieces.len(), stop)?;
        let boxed = |&[a, b]: &[Point2; 2]| {
            [
                Point2::new(a.x.min(b.x), a.y.min(b.y)),
                Point2::new(a.x.max(b.x), a.y.max(b.y)),
            ]
        };
        let mut swept: Vec<(usize, [Point2; 2])> =
            self.pieces.iter().map(boxed).enumerate().collect();
        swept.sort_by(|a, b| a.1[0].x.total_cmp(&b.1[0].x));
        let mut through: Vec<Vec<(f64, usize)>> = vec![Vec::new(); self.pieces.len()];
        let mut most = 0.0_f64;
        let mut open: Vec<(usize, [Point2; 2])> = Vec::new();
        let mut any = false;
        for (i, [lo, hi]) in swept {
            read(budget, open.len() + 1, stop)?;
            open.retain(|o| o.1[1].x >= lo.x);
            for &(j, [low, high]) in &open {
                if low.y > hi.y || high.y < lo.y {
                    continue;
                }
                let two = [i, j].map(|k| {
                    let ends = get(&self.ends, k, [0; 2]);
                    (get(&self.pieces, k, [Point2::new(0.0, 0.0); 2]), ends)
                });
                let mut cut = |k: usize, t: f64, v: usize| {
                    if let Some(on) = through.get_mut(k) {
                        on.push((t, v));
                    }
                };
                match meet(two) {
                    Meet::Apart => continue,
                    Meet::Ends(ends) => {
                        for (first, t, v) in ends.into_iter().flatten() {
                            cut(if first { i } else { j }, t, v);
                        }
                    }
                    Meet::Crossing(p, ts) => {
                        let (v, by) = place(&mut self.verts, p, tol, budget, stop)?;
                        most = most.max(by);
                        for ((k, t), (_, ends)) in [i, j].into_iter().zip(ts).zip(two) {
                            if !ends.contains(&v) {
                                cut(k, t, v);
                            }
                        }
                    }
                }
                any = true;
            }
            open.push((i, [lo, hi]));
        }
        if !any {
            return Ok(false);
        }
        for on in &mut through {
            on.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        let mut laid = Vec::new();
        for run in &self.runs {
            let on = through.get(run.piece).map_or(&[][..], |t| t);
            read(budget, on.len() + 1, stop)?;
            let [first, end] = get(&self.ends, run.piece, [0; 2]);
            let mut last = first;
            for v in on.iter().map(|t| t.1).chain([end]) {
                laid.push(if run.back {
                    (run.seg, v, last)
                } else {
                    (run.seg, last, v)
                });
                last = v;
            }
        }
        *self = Self::of(std::mem::take(&mut self.verts), laid, self.moved + most);
        Ok(true)
    }
}

/// How two pieces lie to each other.
#[derive(Debug, PartialEq)]
enum Meet {
    /// Not at all, or at an end of both alone.
    Apart,
    /// Ends of one within the other: whether it is the first that is cut, how far along it, and at which place.
    Ends([Option<(bool, f64, usize)>; 4]),
    /// Within both, here, and how far along each.
    Crossing(Point2, [f64; 2]),
}

/// How two pieces lie to each other, each with the numbers of its ends, by exact signs. The places alone are
/// rounded.
fn meet([first, second]: [([Point2; 2], [usize; 2]); 2]) -> Meet {
    let ([a, b], at) = first;
    let ([c, d], to) = second;
    // An end of both is on both lines, and needs no sign.
    let side = |[p, q]: [Point2; 2], ends: [usize; 2], v: usize, x: Point2| {
        if ends.contains(&v) {
            Ordering::Equal
        } else {
            orient2d(p, q, x)
        }
    };
    let (sc, sd) = (side([a, b], at, to[0], c), side([a, b], at, to[1], d));
    if sc == sd && sc.is_ne() {
        return Meet::Apart;
    }
    let (sa, sb) = (side([c, d], to, at[0], a), side([c, d], to, at[1], b));
    if sa == sb && sa.is_ne() {
        return Meet::Apart;
    }
    if sc.is_ne() && sd.is_ne() && sa.is_ne() && sb.is_ne() {
        let (r, s) = (b - a, d - c);
        // They cross where both are: of two that are parallel to rounding the quotient may be any number,
        // or none.
        let [tc, td] = [c, d].map(|p| (p - a).dot(r) / r.dot(r));
        let from = tc.min(td).clamp(0.0, 1.0);
        let to = tc.max(td).clamp(from, 1.0);
        let t = cross2(c - a, s) / cross2(r, s);
        let p = a + r * if t.is_nan() { from } else { t.clamp(from, to) };
        let t = (p - a).dot(r) / r.dot(r);
        return Meet::Crossing(p, [t, (p - c).dot(s) / s.dot(s)]);
    }
    // Of points on one line, one is between two others if it is so by their coordinates.
    let before = |p: Point2, q: Point2| p.x < q.x || (p.x <= q.x && p.y < q.y);
    let within = |first: bool, [p, q]: [Point2; 2], on: Ordering, x: Point2, v: usize| {
        let there = (before(p, x) && before(x, q)) || (before(q, x) && before(x, p));
        let way = q - p;
        (on.is_eq() && there).then(|| (first, (x - p).dot(way) / way.dot(way), v))
    };
    let ends = [
        within(true, [a, b], sc, c, to[0]),
        within(true, [a, b], sd, d, to[1]),
        within(false, [c, d], sa, a, at[0]),
        within(false, [c, d], sb, b, at[1]),
    ];
    if ends.iter().all(Option::is_none) {
        Meet::Apart
    } else {
        Meet::Ends(ends)
    }
}

/// How often the pieces of an arrangement are cut where they cross, before it is declined.
const UNCROSSED: usize = 8;

/// `work` units of `budget` charged and `stop` polled: one turn of a loop that scans `work`
/// items.
pub(crate) fn spend(budget: &mut Budget, stop: &Stop, work: usize) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    budget.charge(work as u64).map_err(exhausted)
}

/// The two points piece `k` (`a b`) of `pieces` is named at, one on each side: a step to its
/// left and right from its middle, a quarter of the way to the nearest other piece, so no other piece lies
/// between the piece and either point. It is charged the pieces.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn sampled(
    pieces: &[[Point2; 2]],
    k: usize,
    [a, b]: [Point2; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point2, Point2), OffsetError> {
    let len = (b - a).length();
    let left = Vec2::new(-(b.y - a.y), b.x - a.x) * (1.0 / len);
    read(budget, pieces.len(), stop)?;
    let at = a + (b - a) * 0.5;
    let near = pieces
        .iter()
        .enumerate()
        .filter(|&(j, _)| j != k)
        .fold(len, |best, (_, s)| {
            let d = from_segment(at, s[0], s[1]);
            // A correctly rounded hypot is at least either component.
            if d.x.abs() >= best || d.y.abs() >= best {
                best
            } else {
                best.min(d.length())
            }
        });
    let delta = 0.25 * near;
    Ok((at + left * delta, at - left * delta))
}

/// A polygon on the plane, with its bounding box.
struct Cover {
    pts: Vec<Point2>,
    lo: Point2,
    hi: Point2,
}

impl Cover {
    fn new(pts: Vec<Point2>) -> Self {
        let fold = |f: fn(f64, f64) -> f64, init: f64, g: fn(&Point2) -> f64| {
            pts.iter().map(g).fold(init, f)
        };
        let lo = Point2::new(
            fold(f64::min, f64::INFINITY, |p| p.x),
            fold(f64::min, f64::INFINITY, |p| p.y),
        );
        let hi = Point2::new(
            fold(f64::max, f64::NEG_INFINITY, |p| p.x),
            fold(f64::max, f64::NEG_INFINITY, |p| p.y),
        );
        Self { pts, lo, hi }
    }

    /// The squared distance from `q` to the box, no more than that to any edge.
    fn gap_sq(&self, q: Point2) -> f64 {
        let dx = (self.lo.x - q.x).max(q.x - self.hi.x).max(0.0);
        let dy = (self.lo.y - q.y).max(q.y - self.hi.y).max(0.0);
        dx * dx + dy * dy
    }
}

/// The vector from the nearest point of segment `a b` to `q`.
fn from_segment(q: Point2, a: Point2, b: Point2) -> Vec2 {
    q - scx_num::line::nearest_on_segment_2d(q, a, b).0
}

/// The winding number of the polygon about `q` (Sunday's crossing rule; edges half-open).
fn wind(poly: &[Point2], q: Point2) -> i32 {
    let k = poly.len();
    (0..k)
        .map(|i| {
            let a = get(poly, i, Point2::new(0.0, 0.0));
            crossing(a, get(poly, (i + 1) % k, Point2::new(0.0, 0.0)), q)
        })
        .sum()
}

/// What the side `a b` of a loop adds to its winding number about `q` ([`wind`]). The side `q` is on is
/// exact, so what one loop counts there another with the side `b a` takes back, however near it is.
fn crossing(a: Point2, b: Point2, q: Point2) -> i32 {
    if a.y <= q.y {
        i32::from(b.y > q.y && orient2d(a, b, q).is_gt())
    } else {
        -i32::from(b.y <= q.y && orient2d(a, b, q).is_lt())
    }
}

/// How many corners of a loop are walked between two polls of the stop.
const CORNERS: usize = 1024;

/// [`wind`] of the loop whose corners `at` reads off `poly`, each charged before it is walked and
/// [`CORNERS`] at most at a time.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn wind_paid<T>(
    poly: &[T],
    at: impl Fn(&T) -> Point2,
    q: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<i32, OffsetError> {
    let mut round = 0;
    let mut last = None;
    for some in poly.chunks(CORNERS) {
        read(budget, some.len(), stop)?;
        let Some(mut from) = last.or_else(|| poly.last().map(&at)) else {
            break;
        };
        for p in some {
            let to = at(p);
            round += crossing(from, to, q);
            from = to;
        }
        last = Some(from);
    }
    Ok(round)
}

fn signed_area(l: &[Point2]) -> f64 {
    // At a distant origin the two products in a shoelace term can each
    // be larger than the entire loop area by more than a mantissa.
    // Fan from a loop vertex so only differences enter the products.
    let Some((&p, rest)) = l.split_first() else {
        return 0.0;
    };
    rest.iter()
        .zip(rest.iter().skip(1))
        .map(|(&a, &b)| cross2(a - p, b - p))
        .sum::<f64>()
        * 0.5
}

/// A face's loops in the plane: the outer, its holes, and inside samples.
type Loops2 = (Vec<Point2>, Vec<Vec<Point2>>, Vec<Point2>);

/// The directed pieces (selection on the left, with an inside sample) chained into loops,
/// turning at each vertex to the first piece clockwise from the way back; outer loops
/// (positive area) with the holes each lies in. `None` when the pieces do not close or a
/// hole lies in no outer loop. Each piece charges `budget` the pieces it is matched
/// against and each step of a walk one unit, and polls `stop` (PF1443).
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`].
fn chain(
    kept: &[(Point2, Point2, Point2)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Loops2>>, OffsetError> {
    spend(budget, stop, kept.len() * kept.len())?;
    let mut verts: Vec<Point2> = Vec::new();
    let mut vid = |p| vertex(&mut verts, p, tol).0;
    let edges: Vec<(usize, usize, Point2)> =
        kept.iter().map(|&(a, b, s)| (vid(a), vid(b), s)).collect();
    let v = |i: usize| get(&verts, i, Point2::new(0.0, 0.0));
    let mut from: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, e) in edges.iter().enumerate() {
        from.entry(e.0).or_default().push(i);
    }
    let mut used = vec![false; edges.len()];
    let mut loops: Vec<(Vec<Point2>, Vec<Point2>)> = Vec::new();
    for e0 in 0..edges.len() {
        if get(&used, e0, true) {
            continue;
        }
        let (start, _, s0) = get(&edges, e0, (0, 0, Point2::new(0.0, 0.0)));
        if let Some(u) = used.get_mut(e0) {
            *u = true;
        }
        let mut pts = vec![v(start)];
        let mut samples = vec![s0];
        let mut cur = e0;
        for _ in 0..=edges.len() {
            spend(budget, stop, 1)?;
            let (a, t, _) = get(&edges, cur, (0, 0, Point2::new(0.0, 0.0)));
            let r = v(a) - v(t);
            let Some(leaving) = from.get(&t) else {
                return Ok(None);
            };
            let next = leaving
                .iter()
                .copied()
                .filter(|&c| !get(&used, c, true) || (c == e0 && t == start))
                .map(|c| {
                    let e = v(get(&edges, c, (0, 0, Point2::new(0.0, 0.0))).1) - v(t);
                    let mut ccw = scx_num::fmath::atan2(cross2(r, e), r.dot(e));
                    if ccw < 0.0 {
                        ccw += std::f64::consts::TAU;
                    }
                    (ccw, c)
                })
                .max_by(|x, y| x.0.total_cmp(&y.0));
            let Some((_, next)) = next else {
                return Ok(None);
            };
            if next == e0 {
                break;
            }
            if let Some(u) = used.get_mut(next) {
                *u = true;
            }
            pts.push(v(t));
            samples.push(get(&edges, next, (0, 0, Point2::new(0.0, 0.0))).2);
            cur = next;
        }
        if signed_area(&pts).abs() > tol * tol {
            loops.push((pts, samples));
        }
    }
    let (outers, holes): (Vec<_>, Vec<_>) =
        loops.into_iter().partition(|l| signed_area(&l.0) > 0.0);
    let mut faces: Vec<Loops2> = outers
        .into_iter()
        .map(|(pts, samples)| (pts, Vec::new(), samples))
        .collect();
    for (hole, samples) in holes {
        let q = Point2::new(
            (get(&hole, 0, Point2::new(0.0, 0.0)).x + get(&hole, 1, Point2::new(0.0, 0.0)).x) * 0.5,
            (get(&hole, 0, Point2::new(0.0, 0.0)).y + get(&hole, 1, Point2::new(0.0, 0.0)).y) * 0.5,
        );
        let Some(best) = faces
            .iter_mut()
            .filter(|f| wind(&f.0, q) != 0)
            .min_by(|a, b| signed_area(&a.0).total_cmp(&signed_area(&b.0)))
        else {
            return Ok(None);
        };
        best.1.push(hole);
        best.2.extend(samples);
    }
    Ok(Some(faces))
}

/// How often `loops`, each with how many corners it has, wind round `q`, up to rounding.
fn turns_round<P: Iterator<Item = Vec3>>(
    loops: impl Iterator<Item = (usize, P)>,
    q: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, OffsetError> {
    let mut sum = 0.0;
    for (n, pts) in loops {
        spend(budget, stop, n)?;
        let mut pts = pts.map(|p| p - q);
        let (Some(o), Some(mut a)) = (pts.next(), pts.next()) else {
            continue;
        };
        for b in pts {
            sum += solid_angle(o, a, b);
            a = b;
        }
    }
    Ok(sum / (4.0 * core::f64::consts::PI))
}

/// The solid angle of triangle `a b c` seen from the origin (Van Oosterom and Strackee).
fn solid_angle(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let (la, lb, lc) = (a.length(), b.length(), c.length());
    let num = a.dot(b.cross(c));
    let den = la * lb * lc + a.dot(b) * lc + a.dot(c) * lb + b.dot(c) * la;
    2.0 * scx_num::fmath::atan2(num, den)
}

/// Take each corner that a face on it misses by more than `told` to where all its faces meet. A
/// join within the zone keeps one of the points it joined, and that may be a corner of a face that
/// is gone: up to the zone off the faces left there. A corner stays where its faces do not meet in
/// one point, where that lies past the zone, or within the zone of another corner. The volume the
/// faces sweep is bounded in the join returned, as in [`Soup::moved_on`].
fn settle(
    outs: &[Out],
    faces: &[Vec<Vec<usize>>],
    verts: &mut [Vec3],
    [tol, told]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Join>, OffsetError> {
    let mut on: BTreeMap<usize, Vec<(Vec3, f64)>> = BTreeMap::new();
    for (loops, out) in faces.iter().zip(outs) {
        for l in loops {
            spend(budget, stop, l.len())?;
            for &v in l {
                on.entry(v).or_default().push((out.n, out.c));
            }
        }
    }
    let was = verts.to_vec();
    let mut by = BTreeMap::new();
    for (&v, planes) in &on {
        let at = get(verts, v, ZERO);
        let misses = |p: Vec3| planes.iter().any(|(n, c)| (n.dot(p) - c).abs() > told);
        spend(budget, stop, planes.len())?;
        if !misses(at) {
            continue;
        }
        // the two planes nearest to square, and the one nearest to square to their line
        let mut square: Option<(f64, [(Vec3, f64); 2])> = None;
        for (i, &a) in planes.iter().enumerate() {
            spend(budget, stop, planes.len() - i)?;
            for &b in planes.iter().skip(i + 1) {
                let wide = a.0.cross(b.0).length();
                if square.is_none_or(|(w, ..)| wide.total_cmp(&w).is_ge()) {
                    square = Some((wide, [a, b]));
                }
            }
        }
        let Some((_, [a, b])) = square else {
            continue;
        };
        spend(budget, stop, planes.len() + verts.len())?;
        let line = a.0.cross(b.0);
        let Some(&c) = planes
            .iter()
            .max_by(|x, y| x.0.dot(line).abs().total_cmp(&y.0.dot(line).abs()))
        else {
            continue;
        };
        let Some(to) = meet3(a, b, c) else {
            continue;
        };
        let far = (to - at).length();
        let crowded = on
            .keys()
            .any(|&w| w != v && (get(verts, w, ZERO) - to).length() <= tol);
        if far > tol + told || misses(to) || crowded {
            continue;
        }
        by.insert(v, far);
        if let Some(p) = verts.get_mut(v) {
            *p = to;
        }
    }
    let Some(far) = by.values().copied().reduce(f64::max) else {
        return Ok(None);
    };
    let mut named = Vec::new();
    let mut held = Vec::new();
    for (loops, out) in faces.iter().zip(outs) {
        if !loops.iter().flatten().any(|v| by.contains_key(v)) {
            continue;
        }
        named.extend(out.srcs.iter().map(|src| match *src {
            Src::Face(f) => Entity::Face(f),
            Src::Step(e) => Entity::Edge(e),
        }));
        held.extend(
            loops
                .iter()
                .map(|l| l.iter().map(|&v| get(&was, v, ZERO)).collect::<Vec<_>>()),
        );
    }
    named.sort_unstable();
    named.dedup();
    let area: f64 = held.iter().map(|l| fan(l)).sum();
    Ok(Some(Join {
        on: named,
        removed: Removed {
            how: Removal::Collapsed,
            // each loop's area is an upper bound, their sum good to `gamma(k)` of itself
            area: area * (1.0 + gamma(held.len() + 2)),
            bound: sweep(&held, far + told),
            owed: None,
        },
    }))
}

/// [`Soup::swept`] for polygons given by their points.
fn sweep(polys: &[Vec<Vec3>], r: f64) -> f64 {
    let mut grown = 0.0;
    let mut tris = 0;
    for l in polys {
        let o = get(l, 0, ZERO);
        for j in 1..l.len().saturating_sub(1) {
            let (u, w) = (get(l, j, ZERO) - o, get(l, j + 1, ZERO) - o);
            grown += triangle(o, get(l, j, ZERO), get(l, j + 1, ZERO))
                + r * (u.length() + w.length())
                + 2.0 * r * r;
            tris += 1;
        }
    }
    // each triangle's term good to a few roundings, their sum to `gamma(k)` of itself
    grown * r * (1.0 + gamma(16 + tris))
}

/// An upper bound on the area of the triangle `o a b`: its sides' differences and their cross
/// product enclosed, so also where they nearly cancel.
fn triangle(o: Vec3, a: Vec3, b: Vec3) -> f64 {
    let from =
        |p: Vec3| [(p.x, o.x), (p.y, o.y), (p.z, o.z)].map(|(p, o)| Ivl::from(p) - Ivl::from(o));
    let ([x, y, z], [u, v, w]) = (from(a), from(b));
    let cross = [y * w - z * v, z * u - x * w, x * v - y * u];
    0.5 * norm3_upper(cross.map(Ivl::mag))
}

/// An upper bound on the area of the fan triangles of the polygon `l`, summed: every one's
/// ([`triangle`]), and the rounding of their sum.
fn fan(l: &[Vec3]) -> f64 {
    let o = get(l, 0, ZERO);
    let count = l.len().saturating_sub(1);
    let sum: f64 = (1..count)
        .map(|j| triangle(o, get(l, j, ZERO), get(l, j + 1, ZERO)))
        .sum();
    // one rounding for each term of the sum and one for this product
    sum * (1.0 + gamma(count + 2))
}

/// Whether each face of the shell `outs` whose slabs were asked at a point `deep` under it, and told `Yes` by `inner`, has
/// another face of the shell before that point: what is left there is thinner than the slabs can be asked, and the point
/// lies in the hollow beyond it. A corner of stock between two slots is so before it closes.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn thin(
    outs: &[&Out],
    inner: &[Inside],
    deep: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    for (o, _) in outs.iter().zip(inner).filter(|x| *x.1 == Inside::Yes) {
        let mut beyond = false;
        for f in outs {
            read(budget, 1, stop)?;
            // Going in from the face, out through one that looks the other way.
            let down = -o.n.dot(f.n);
            if down <= SQUARE {
                continue;
            }
            let far = (f.c - f.n.dot(o.inside)) / down;
            if !(0.0..deep).contains(&far) {
                continue;
            }
            let q = o.inside - o.n * far;
            let Some(frame) = Frame::new(
                q.to_point(),
                f.n,
                if f.n.x.abs() < 0.6 {
                    Vec3::new(1.0, 0.0, 0.0)
                } else {
                    Vec3::new(0.0, 1.0, 0.0)
                },
            ) else {
                continue;
            };
            let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
            let mut round = 0;
            for l in &f.loops {
                round += wind_paid(
                    l,
                    |&p| Point2::new((p - q).dot(x), (p - q).dot(y)),
                    Point2::ORIGIN,
                    budget,
                    stop,
                )?;
            }
            if round != 0 {
                beyond = true;
                break;
            }
        }
        if !beyond {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The result's faces joined at shared vertices into a body. With `joined`, points the inputs tell
/// apart were joined on the way: its corners are settled ([`settle`]).
fn assemble(
    body: &Brep,
    outs: &[Out],
    [tol, told]: [f64; 2],
    joined: bool,
    asks: &[(FaceId, Length)],
    slabs: Option<&Slabs>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Planar, Option<Join>), OffsetError> {
    let refuse = || topology(asks);
    let stop = cx.stop;
    // Vertices within `tol` are one.
    let mut verts: Vec<Vec3> = Vec::new();
    let mut faces: Vec<Vec<Vec<usize>>> = Vec::with_capacity(outs.len());
    for out in outs {
        let mut loops = Vec::with_capacity(out.loops.len());
        for l in &out.loops {
            let mut ids: Vec<usize> = Vec::with_capacity(l.len());
            for &p in l {
                // each point scans the vertices so far: charged with the scan (PF1443)
                spend(budget, stop, verts.len() + 1)?;
                let i = if let Some(i) = verts.iter().position(|&q| (q - p).length() <= tol) {
                    i
                } else {
                    verts.push(p);
                    verts.len() - 1
                };
                if ids.last() != Some(&i) {
                    ids.push(i);
                }
            }
            while ids.len() > 1 && ids.first() == ids.last() {
                ids.pop();
            }
            loops.push(ids);
        }
        faces.push(loops);
    }
    let vp = |i: usize| get(&verts, i, ZERO);
    let off_line = |w: Vec3, a: Vec3, b: Vec3| {
        let r = b - a;
        let l2 = r.dot(r);
        let t = (w - a).dot(r) / l2;
        (t, (w - (a + r * t)).length())
    };
    // A vertex inside another face's edge splits it.
    for loops in &mut faces {
        for l in loops.iter_mut() {
            let k = l.len();
            let mut split = Vec::with_capacity(k);
            for i in 0..k {
                spend(budget, stop, verts.len())?;
                let (a, b) = (get(l, i, 0), get(l, (i + 1) % k, 0));
                split.push(a);
                let len = (vp(b) - vp(a)).length();
                let mut inner: Vec<(f64, usize)> = (0..verts.len())
                    .filter(|&w| w != a && w != b)
                    .filter_map(|w| {
                        let (t, dist) = off_line(vp(w), vp(a), vp(b));
                        (t * len > tol && (1.0 - t) * len > tol && dist <= tol).then_some((t, w))
                    })
                    .collect();
                inner.sort_by(|x, y| x.0.total_cmp(&y.0));
                split.extend(inner.into_iter().map(|x| x.1));
            }
            *l = split;
        }
    }
    // A vertex with two neighbours in line is no vertex.
    loop {
        spend(budget, stop, verts.len())?;
        let mut near: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for l in faces.iter().flatten() {
            let k = l.len();
            for i in 0..k {
                let (a, b) = (get(l, i, 0), get(l, (i + 1) % k, 0));
                near.entry(a).or_default().push(b);
                near.entry(b).or_default().push(a);
            }
        }
        let gone = near.iter_mut().find_map(|(&w, ns)| {
            ns.sort_unstable();
            ns.dedup();
            match ns.as_slice() {
                [p, q] => (off_line(vp(w), vp(*p), vp(*q)).1 <= tol).then_some(w),
                _ => None,
            }
        });
        let Some(w) = gone else { break };
        for l in faces.iter_mut().flatten() {
            l.retain(|&x| x != w);
        }
    }
    let settled = if joined {
        settle(outs, &faces, &mut verts, [tol, told], budget, stop)?
    } else {
        None
    };
    let vp = |i: usize| get(&verts, i, ZERO);
    // Each edge is used once each way.
    let mut uses: BTreeMap<(usize, usize), (u32, u32, Vec<usize>)> = BTreeMap::new();
    for (f, loops) in faces.iter().enumerate() {
        for l in loops {
            if l.len() < 3 {
                return Err(refuse());
            }
            let k = l.len();
            for i in 0..k {
                let (a, b) = (get(l, i, 0), get(l, (i + 1) % k, 0));
                let e = uses
                    .entry((a.min(b), a.max(b)))
                    .or_insert((0, 0, Vec::new()));
                if a < b {
                    e.0 += 1;
                } else {
                    e.1 += 1;
                }
                e.2.push(f);
            }
        }
    }
    let named = |two: &[Option<EdgeId>; 2]| two.iter().flatten().count();
    let mut met: Option<([Option<EdgeId>; 2], Vec<FaceId>)> = None;
    for (&(a, b), e) in uses.iter().filter(|(_, e)| e.0 != 1 || e.1 != 1) {
        if e.0 != e.1 {
            return Err(refuse());
        }
        // One line, used as often each way: edges that came to it (PF9027). The first with the most of
        // them the input's own is named.
        let round: Vec<FaceId> =
            e.2.iter()
                .filter_map(|&f| outs.get(f))
                .flat_map(|o| &o.srcs)
                .filter_map(|s| match s {
                    Src::Face(f) => Some(*f),
                    Src::Step(_) => None,
                })
                .collect();
        // it reads every edge of the body
        spend(budget, stop, body.edges().len())?;
        let edges = crate::edges_meet::of_faces(body, &round, [a, b].map(|v| vp(v).to_point()));
        if met.as_ref().is_none_or(|m| named(&edges) > named(&m.0)) {
            met = Some((edges, round));
        }
    }
    if let Some((edges, round)) = met {
        return Err(crate::edges_meet::meet(body, edges, round));
    }
    // Shells: faces joined by edges.
    let mut root: Vec<usize> = (0..faces.len()).collect();
    for e in uses.values() {
        if let [a, b] = e.2.as_slice() {
            union_find::join(&mut root, *a, *b);
        }
    }
    let comp: Vec<usize> = (0..faces.len())
        .map(|f| union_find::root(&mut root, f))
        .collect();
    let mut shells: Vec<usize> = comp.clone();
    shells.sort_unstable();
    shells.dedup();
    let volume = |s: usize| -> f64 {
        faces
            .iter()
            .zip(&comp)
            .filter(|&(_, &c)| c == s)
            .flat_map(|(loops, _)| loops)
            .map(|l| {
                let o = vp(get(l, 0, 0));
                (1..l.len().saturating_sub(1))
                    .map(|i| o.dot(vp(get(l, i, 0)).cross(vp(get(l, i + 1, 0)))))
                    .sum::<f64>()
            })
            .sum::<f64>()
            / 6.0
    };
    // A shell whose faces' inner sides all lie in removal slabs is a cell turned inside out
    // twice: dropped. One with some faces so and some not is refused.
    if let Some(slabs) = slabs {
        let eps = SLAB_PROBE * tol;
        let mut drop = vec![false; outs.len()];
        let solid = |f: FaceId| slabs.of_face.get(&f).copied();
        for &s in &shells {
            // The solids of the input the shell is made of.
            let of: BTreeSet<RegionId> = outs
                .iter()
                .zip(&comp)
                .filter(|&(_, &c)| c == s)
                .flat_map(|(o, _)| &o.srcs)
                .filter_map(|src| match src {
                    Src::Face(f) => solid(*f),
                    Src::Step(e) => {
                        let fin = body.edge(*e).and_then(|e| e.fins().next());
                        fin.and_then(|x| solid(x.face))
                    }
                })
                .collect();
            let mut inner: Vec<Inside> = Vec::new();
            for (o, _) in outs.iter().zip(&comp).filter(|&(_, &c)| c == s) {
                read(budget, o.srcs.len(), cx.stop)?;
                let roof = o.srcs.iter().any(|s| slabs.roofs.contains(s));
                inner.push(slabs.holds(o.inside - o.n * eps, &of, roof, budget, cx.stop)?);
            }
            let any = |what| inner.contains(&what);
            if !any(Inside::No) && !any(Inside::Untold) {
                for (d, &c) in drop.iter_mut().zip(&comp) {
                    *d |= c == s;
                }
                continue;
            }
            let mut over = any(Inside::Yes);
            if over && slabs.staged {
                read(budget, outs.len(), cx.stop)?;
                let own = outs.iter().zip(&comp).filter(|x| *x.1 == s);
                let own: Vec<&Out> = own.map(|x| x.0).collect();
                over = !thin(&own, &inner, eps, budget, cx.stop)?;
            }
            // One with some faces outside, and the others inside only where a slab goes on too wide, stays.
            if over || any(Inside::Untold) && !any(Inside::No) {
                return Err(refuse());
            }
        }
        if drop.iter().any(|&d| d) {
            let kept: Vec<Out> = outs
                .iter()
                .zip(&drop)
                .filter(|&(_, &d)| !d)
                .map(|(o, _)| o.clone())
                .collect();
            if kept.is_empty() {
                return Ok((Planar::Empty, None));
            }
            return assemble(body, &kept, [tol, told], joined, asks, None, budget, cx);
        }
    }
    // A piece turned round as a whole is out by now. Of what stays, a corner ran past its neighbours.
    if outs.iter().any(|o| o.strays) {
        return Err(refuse());
    }
    let vols: Vec<f64> = shells.iter().map(|&s| volume(s)).collect();
    let winding = |s: usize, q: Vec3| -> f64 {
        faces
            .iter()
            .zip(&comp)
            .filter(|&(_, &c)| c == s)
            .flat_map(|(loops, _)| loops)
            .map(|l| {
                let o = vp(get(l, 0, 0)) - q;
                (1..l.len().saturating_sub(1))
                    .map(|i| solid_angle(o, vp(get(l, i, 0)) - q, vp(get(l, i + 1, 0)) - q))
                    .sum::<f64>()
            })
            .sum::<f64>()
            / (4.0 * std::f64::consts::PI)
    };
    // Each void shell lies in the smallest solid shell around it.
    let mut parent: Vec<Option<usize>> = vec![None; shells.len()];
    for (i, &s) in shells.iter().enumerate() {
        if get(&vols, i, 0.0) >= 0.0 {
            continue;
        }
        let Some(q) = faces
            .iter()
            .zip(&comp)
            .find(|&(_, &c)| c == s)
            .and_then(|(l, _)| l.first())
            .and_then(|l| l.first())
            .map(|&w| vp(w))
        else {
            return Err(refuse());
        };
        let around = shells
            .iter()
            .enumerate()
            .filter(|&(j, &t)| get(&vols, j, 0.0) > 0.0 && winding(t, q).abs() > 0.5)
            .min_by(|a, b| get(&vols, a.0, 0.0).total_cmp(&get(&vols, b.0, 0.0)))
            .map(|(j, _)| j);
        if around.is_none() {
            return Err(refuse());
        }
        if let Some(p) = parent.get_mut(i) {
            *p = around;
        }
    }
    // The body: every old entity goes, the result's come in.
    let mut draft = body.edit_empty();
    let full = |_| refuse();
    let mut regions: Vec<RegionId> = Vec::with_capacity(shells.len());
    for &v in &vols {
        regions.push(draft.add_region(v > 0.0).map_err(full)?);
    }
    let mut sides: Vec<[ShellId; 2]> = Vec::with_capacity(shells.len());
    for (i, &v) in vols.iter().enumerate() {
        let own = get(&regions, i, RegionId::OUTSIDE);
        let around = get(&parent, i, None)
            .map_or(RegionId::OUTSIDE, |p| get(&regions, p, RegionId::OUTSIDE));
        let (front, back) = if v > 0.0 {
            (around, own)
        } else {
            (own, around)
        };
        let front = draft.add_shell(ShellRecord::new(front)).map_err(full)?;
        let back = draft.add_shell(ShellRecord::new(back)).map_err(full)?;
        sides.push([front, back]);
    }
    let mut vids: BTreeMap<usize, VertexId> = BTreeMap::new();
    let mut eids: BTreeMap<(usize, usize), EdgeId> = BTreeMap::new();
    let interval = Extent1d::new(0.0, 1.0).ok_or_else(refuse)?;
    for (f, (loops, out)) in faces.iter().zip(outs).enumerate() {
        let Some(frame) = Frame::new(
            (out.n * out.c).to_point(),
            out.n,
            if out.n.x.abs() < 0.6 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            },
        ) else {
            return Err(refuse());
        };
        let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
        let uv = |p: Vec3| Point2::new((p.to_point() - o).dot(x), (p.to_point() - o).dot(y));
        let mut records = Vec::with_capacity(loops.len());
        for l in loops {
            let k = l.len();
            let mut us = Vec::with_capacity(k);
            for i in 0..k {
                let (a, b) = (get(l, i, 0), get(l, (i + 1) % k, 0));
                let (lo, hi) = (a.min(b), a.max(b));
                for w in [lo, hi] {
                    if let std::collections::btree_map::Entry::Vacant(slot) = vids.entry(w) {
                        slot.insert(
                            draft
                                .add_vertex(VertexRecord::new(vp(w).to_point()))
                                .map_err(full)?,
                        );
                    }
                }
                let (vl, vh) = (
                    vids.get(&lo).copied().ok_or_else(refuse)?,
                    vids.get(&hi).copied().ok_or_else(refuse)?,
                );
                let (pl, ph) = (vp(lo).to_point(), vp(hi).to_point());
                let edge = if let Some(&e) = eids.get(&(lo, hi)) {
                    e
                } else {
                    let line = Line::new(pl, ph - pl).map_err(|_| refuse())?;
                    let geom = EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: Curve::Line(line),
                            interval,
                        },
                        [vl, vh],
                    );
                    let e = draft.add_edge(geom).map_err(full)?;
                    eids.insert((lo, hi), e);
                    e
                };
                let (ul, uh) = (uv(vp(lo)), uv(vp(hi)));
                let line = Line2::new(ul, uh - ul).map_err(|_| refuse())?;
                us.push(EdgeUse::new(
                    edge,
                    if a == lo {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                    UseGeom::Pcurve {
                        curve: Curve2::Line(line),
                        interval,
                    },
                ));
            }
            records.push(LoopRecord::new(us));
        }
        let s = get(&comp, f, 0);
        let side = shells
            .iter()
            .position(|&t| t == s)
            .and_then(|i| sides.get(i).copied())
            .ok_or_else(refuse)?;
        let id = draft
            .add_face(FaceRecord::new(
                Surface::Plane(Plane::new(frame)),
                side,
                records,
            ))
            .map_err(full)?;
        for &src in &out.srcs {
            let origin = match src {
                Src::Face(g) => Origin::Face(g),
                Src::Step(e) => Origin::Edge(e),
            };
            draft.derive(id, origin).map_err(|_| refuse())?;
        }
    }
    match draft.finish(cx.doc) {
        Ok((brep, changes)) => Ok((
            Planar::Solid(Box::new(Made {
                body: brep,
                changes,
                warnings: Vec::new(),
                roofs: BTreeSet::new(),
            })),
            settled,
        )),
        Err(_) => Err(refuse()),
    }
}

#[cfg(test)]
mod tests {
    use core::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::{Mutex, PoisonError};

    use super::*;

    /// The copies of a raw offset made, by the address of the stop they were made under, which only one test has at a
    /// time: the numbers in each, and the work before and after it was paid.
    static COPIES: Mutex<Vec<(usize, Copied)>> = Mutex::new(Vec::new());
    type Copied = (usize, u64, u64);

    pub(super) fn copied(trial: &Trial, before: u64, after: u64, stop: &Stop) {
        let planes = &trial.planes;
        let lists = trial.polys.iter().map(|p| 1 + p.pts.len()).sum::<usize>()
            + planes.joined.values().map(|j| 1 + j.len()).sum::<usize>();
        let flat = planes.planes.len() + planes.points.len() + planes.corners.len();
        let held = lists + flat + trial.on.len();
        let at = core::ptr::from_ref(stop).addr();
        COPIES
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .push((at, (held, before, after)));
    }

    /// The copies made under `stop` since this was last asked.
    fn copies(stop: &Stop) -> Vec<Copied> {
        let at = core::ptr::from_ref(stop).addr();
        let mut all = COPIES.lock().unwrap_or_else(PoisonError::into_inner);
        let mine = all.iter().filter(|c| c.0 == at).map(|c| c.1).collect();
        all.retain(|c| c.0 != at);
        mine
    }

    /// The planes of a block with a slot at an angle stand upright, in any frame, order and sense; with one side leaning
    /// by more than [`SQUARE`] they don't, and by less they do.
    #[test]
    fn a_body_is_upright_until_a_side_leans() {
        let slot = |lean: f64| {
            let (s, c) = scx_num::fmath::sin_cos(0.7);
            let (sl, cl) = scx_num::fmath::sin_cos(lean);
            vec![
                Vec3::X,
                Vec3::Y,
                Vec3::Z,
                Vec3::new(c, s, 0.0),
                Vec3::new(-s * cl, c * cl, sl),
            ]
        };
        let turn = |v: Vec3| {
            let (a, b) = (
                Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0),
                Vec3::new(2.0, 1.0, -2.0) * (1.0 / 3.0),
            );
            a * v.x + b * v.y + a.cross(b) * v.z
        };
        for (lean, is) in [(0.0, true), (0.5e-9, true), (2.0e-9, false), (1e-3, false)] {
            let mut n = slot(lean);
            for k in 0..n.len() {
                n.rotate_left(1);
                let mut m: Vec<Vec3> = n.iter().map(|&v| turn(v)).collect();
                assert_eq!(upright(&n.iter().copied()), is, "{lean} {k}");
                assert_eq!(upright(&m.iter().copied()), is, "{lean} {k} turned");
                m.reverse();
                m.iter_mut().step_by(2).for_each(|v| *v = -*v);
                assert_eq!(upright(&m.iter().copied()), is, "{lean} {k} reversed");
            }
        }
    }

    /// The copy of the raw offset is paid before it is made: with one unit less there is none. One is made and no more,
    /// also where some faces go in and some out, which has the copy taken along at once.
    #[test]
    fn a_raw_offset_is_paid_for_before_it_is_copied() {
        let doc = scx_brep::Document::default();
        let settings = scx_brep::op::Settings::new();
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let (body, [wall]) = bar(0.0, &mut cx);
        let back = body.faces().find(|f| {
            let flat = f.outward_flat();
            flat.is_some_and(|(_, n)| (n + Vec3::Y).length() < 1e-9)
        });
        let back = (back.unwrap().id(), Length::from_mm(1.0));
        for asks in [&[wall][..], &[wall, back]] {
            let mut ask = |grant: Option<u64>| {
                copies(&stop);
                let budget = &mut grant.map_or_else(Budget::unlimited, Budget::new);
                let first = &mut Reading::Stands(BTreeSet::new());
                let made = by_winding(&body, asks, None, first, budget, &mut cx);
                let spent = matches!(made, Err(OffsetError::Exhausted));
                (spent, copies(&stop))
            };
            let (spent, made) = ask(None);
            let [(held, before, after)] = made[..] else {
                panic!("{asks:?}: {made:?}");
            };
            assert!(!spent && held > 50, "{asks:?}: {held}");
            assert_eq!(after - before, u64::try_from(held).unwrap(), "{asks:?}");
            for grant in [before, before + 1, after - 1] {
                assert_eq!(ask(Some(grant)), (true, vec![]), "{asks:?}: {grant}");
            }
            assert_eq!(ask(Some(after)), (true, made), "{asks:?}");
        }
        stop.set();
        let first = &mut Reading::Stands(BTreeSet::new());
        let made = by_winding(
            &body,
            &[wall],
            None,
            first,
            &mut Budget::unlimited(),
            &mut cx,
        );
        assert!(matches!(made, Err(OffsetError::Stopped)));
        assert!(copies(&stop).is_empty());
    }

    /// A bar whose roof falls from `x` on and rises again from 2 on, and its wall y = 8, to go in by 6.5.
    fn bar(x: f64, cx: &mut Cx<'_>) -> (Brep, [(FaceId, Length); 1]) {
        let low = 10.0 - 0.2 * (2.0 - x);
        let plan: &[[f64; 2]] = &[[-15., 0.], [10., 0.], [10., 6.8], [0., 8.], [-15., 8.]];
        let side: &[[f64; 2]] = &[
            [-20., 0.],
            [12., 0.],
            [12., low + 3.0],
            [2., low],
            [x, 10.],
            [-20., 10.],
        ];
        let [a, b] = [(plan, Vec3::Z, [-5., 60.]), (side, -Vec3::Y, [-60., 20.])].map(
            |(pts, up, [from, to])| {
                let next = pts.iter().cycle().skip(1);
                let at = |p: &[f64; 2]| Point2::new(p[0], p[1]);
                let sides = pts.iter().zip(next);
                let sides = sides.map(|(p, q)| scx_planar::Segment::line(at(p), at(q)));
                let region = scx_planar::Region::new(sides.collect(), vec![], cx.doc.resolution());
                let frame = Frame::new(ZERO.to_point(), up, Vec3::X).unwrap();
                let [from, to] = [from, to].map(Length::from_mm);
                let span = scx_make::Span::new(from, to);
                let made = scx_make::extrude(&region.unwrap(), &frame, span, cx);
                made.unwrap().body
            },
        );
        let body = scx_boolean::boolean(&a, &b, scx_boolean::BooleanOp::Intersect, cx);
        let body = body.unwrap().body;
        let wall = body.faces().find(|f| {
            let flat = f.outward_flat();
            flat.is_some_and(|(p, n)| (n - Vec3::Y).length() < 1e-9 && (p.y - 8.0).abs() < 1e-9)
        });
        let wall = wall.unwrap().id();
        (body, [(wall, Length::from_mm(-6.5))])
    }

    /// The first fold two zones from the corner of the walls: an edge there is too short to give way. The move is
    /// refused as it was at first, for the same faces.
    #[test]
    fn an_edge_that_does_not_give_way_keeps_the_first_refusal() {
        let doc = scx_brep::Document::default();
        let settings = scx_brep::op::Settings::new();
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let (body, asks) = bar(2e-5, &mut cx);
        let all = &mut Budget::unlimited();
        let mut first = Reading::Stands(BTreeSet::new());
        let once = by_winding(&body, &asks, None, &mut first, all, &mut cx).unwrap_err();
        let mut along = first.again().unwrap();
        assert!(by_winding(&body, &asks, None, &mut along, all, &mut cx).is_err());
        let made = planar_offset(&body, &asks, None, all, &mut cx).unwrap_err();
        assert_eq!(format!("{made:?}"), format!("{once:?}"));
    }

    /// The wall y = 8 of a bar goes in past a fold in its roof, by the second reading of the raw offset. On less
    /// than that costs the move is refused as one that ran out, and never made otherwise.
    #[test]
    fn a_second_reading_is_paid_and_heard() {
        let doc = scx_brep::Document::default();
        let settings = scx_brep::op::Settings::new();
        let mut scratch = scx_brep::op::Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let (body, asks) = bar(-1.0, &mut cx);
        let mut first = Reading::Stands(BTreeSet::new());
        let mut once = Budget::unlimited();
        assert!(by_winding(&body, &asks, None, &mut first, &mut once, &mut cx).is_err());
        assert!(first.again().is_some());
        let mut all = Budget::unlimited();
        let made = planar_offset(&body, &asks, None, &mut all, &mut cx);
        assert!(matches!(made, Ok(Some(Planar::Solid(_)))));
        assert!(all.used() > once.used());
        for k in 0..32 {
            let grant = once.used() + (all.used() - once.used()) * k / 32;
            let made = planar_offset(&body, &asks, None, &mut Budget::new(grant), &mut cx);
            assert!(matches!(made, Err(OffsetError::Exhausted)), "{k}: {grant}");
        }
        stop.set();
        let made = planar_offset(&body, &asks, None, &mut Budget::unlimited(), &mut cx);
        assert!(matches!(made, Err(OffsetError::Stopped)));
        // Heard within the second reading too: it is the first thing that one asks.
        let mut along = Reading::Along(BTreeSet::new());
        let made = by_winding(
            &body,
            &asks,
            None,
            &mut along,
            &mut Budget::unlimited(),
            &mut cx,
        );
        assert!(matches!(made, Err(OffsetError::Stopped)));
    }

    /// The roof folds where the two walls meet, a corner of four faces. The wall going in comes to the next fold after
    /// 0.24 of its 6.5: the first stage ends short of that. Asked for on the exact work, heard, and not where the raw
    /// offset is taken along. With the fold 1 before the corner there is no such corner and no stage.
    #[test]
    fn a_corner_of_four_faces_parts_in_a_stage_of_its_own() {
        let doc = scx_brep::Document::default();
        let settings = scx_brep::op::Settings::new();
        let mut scratch = scx_brep::op::Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let (body, asks) = bar(0.0, &mut cx);
        let part = |body: &Brep, asks: &[_], mut how, budget: &mut Budget, cx: &mut Cx<'_>| {
            let made = by_winding(body, asks, None, &mut how, budget, cx);
            made.map(|m| match m {
                Some(Planar::Parts { at }) => Some(at),
                _ => None,
            })
        };
        let first = || Reading::Stands(BTreeSet::new());
        let mut all = Budget::unlimited();
        let at = part(&body, &asks, first(), &mut all, &mut cx).unwrap();
        assert!((at.unwrap() - BETWEEN * 0.24 / 6.5).abs() < 1e-9, "{at:?}");
        let exact = part(&body, &asks, first(), &mut Budget::new(all.used()), &mut cx);
        assert_eq!(exact.unwrap(), at);
        let mut short = Budget::new(all.used() - 1);
        let short = part(&body, &asks, first(), &mut short, &mut cx);
        assert!(matches!(short, Err(OffsetError::Exhausted)));
        let free = &mut Budget::unlimited();
        let along = Reading::Along(BTreeSet::new());
        assert!(!matches!(
            part(&body, &asks, along, free, &mut cx),
            Ok(Some(_))
        ));
        let (plain, plain_asks) = bar(-1.0, &mut cx);
        assert!(!matches!(
            part(&plain, &plain_asks, first(), free, &mut cx),
            Ok(Some(_))
        ));
        stop.set();
        let halted = part(&body, &asks, first(), free, &mut cx);
        assert!(matches!(halted, Err(OffsetError::Stopped)));
    }

    /// The winding number of one long outline is charged and polled as it is walked, not once before it.
    #[test]
    fn a_long_outline_is_paid_and_heard_on_the_way() {
        let n = 20_000_u32;
        let ring: Vec<Point2> = (0..n)
            .map(|k| scx_num::fmath::sin_cos(core::f64::consts::TAU * f64::from(k) / f64::from(n)))
            .map(|(s, c)| Point2::new(c, s))
            .collect();
        let (q, stop) = (Point2::new(0.1, 0.2), Stop::new());
        let mut all = Budget::unlimited();
        assert_eq!(
            wind_paid(&ring, |p| *p, q, &mut all, &stop),
            Ok(wind(&ring, q))
        );
        assert_eq!((wind(&ring, q), all.used()), (1, u64::from(n)));
        let mut short = Budget::new(5000);
        let spent = wind_paid(&ring, |p| *p, q, &mut short, &stop);
        assert_eq!(spent, Err(OffsetError::Exhausted));
        assert!(short.used() <= 5000 + CORNERS as u64);
        let read = AtomicUsize::new(0);
        let at = |p: &Point2| {
            let nth = read.fetch_add(1, Ordering::Relaxed) + 1;
            if nth == 5000 {
                stop.set();
            }
            *p
        };
        let stopped = wind_paid(&ring, at, q, &mut Budget::unlimited(), &stop);
        assert_eq!(stopped, Err(OffsetError::Stopped));
        assert!(read.into_inner() <= 5000 + CORNERS);
    }

    /// Whether a move goes in stages is told from one reading of the body, paid for before: a row of forty
    /// blocks grown with one face standing, which only a walled body may, or with one face going further.
    #[test]
    fn a_move_with_a_face_standing_is_read_once() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let mut body: Option<Brep> = None;
        for i in 0..40 {
            let at = scx_num::vector3d::Point3::new(3.0 * f64::from(i), 0.0, 0.0);
            let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let one = scx_make::block(&at, [mm(1.0); 3], cx).unwrap().body;
            body = Some(match body {
                None => one,
                Some(b) => {
                    let two = scx_boolean::boolean(&b, &one, scx_boolean::BooleanOp::Union, cx);
                    two.unwrap().body
                }
            });
        }
        let body = body.unwrap();
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        assert_eq!(faces.len(), 240);
        let every: Vec<_> = faces.iter().map(|&f| (f, mm(0.5))).collect();
        let standing = &every[..239];
        let mut further = standing.to_vec();
        further[0].1 = mm(0.6);
        let ask = |asks: &[(FaceId, Length)], out: bool, limit: u64, stop: &Stop| {
            let budget = &mut Budget::new(limit);
            (in_stages(&body, asks, out, budget, stop), budget.used())
        };
        let go = Stop::new();
        for (asks, out, want) in [
            (every.as_slice(), false, true),
            (standing, true, true),
            (standing, false, false),
            (&further, true, false),
        ] {
            let all = (faces.len() + body.edges().len() + asks.len()) as u64;
            assert_eq!(ask(asks, out, all, &go), (Ok(want), all));
            assert_eq!(ask(asks, out, all - 1, &go).0, Err(OffsetError::Exhausted));
        }
        go.set();
        let stopped = ask(standing, true, u64::MAX, &go).0;
        assert_eq!(stopped, Err(OffsetError::Stopped));
    }

    /// A direction is found again in the grid as in a search of the whole list, on either side of a cell's
    /// border too, and only the one that came first counts.
    #[test]
    fn a_direction_is_found_as_in_the_whole_list() {
        let mut all = Vec::new();
        for i in 0..300 {
            let (sin, cos) = scx_num::fmath::sincosd(f64::from(i) * 1.2);
            let n = Vec3::new(cos, sin, 0.0);
            for off in [0.0, 0.6, -0.7, 1.4, 5.0] {
                all.push(n + Vec3::new(off * SAME_DIR, 0.0, -off * SAME_DIR));
            }
        }
        let (mut ways, mut list) = (Ways::default(), Vec::<(Vec3, f64)>::new());
        for (i, &n) in all.iter().chain(&all).enumerate() {
            let d = f64::from(u32::try_from(i).unwrap());
            let same = |w: &&(Vec3, f64)| (w.0 - n).max_dimension() <= SAME_DIR;
            let want = if let Some(w) = list.iter().find(same) {
                w.1
            } else {
                list.push((n, d));
                d
            };
            assert_eq!(ways.first(n, d), want, "{i}");
        }
        assert!(list.len() > 300 && list.len() < all.len());
    }

    /// The sides of a long loop are charged and polled as they are read, though none lies on the edge asked for.
    #[test]
    fn a_long_loop_beside_an_edge_is_paid_and_heard_on_the_way() {
        let ring: Vec<Vec3> = (0..20_000)
            .map(|k| Vec3::new(f64::from(k), f64::from(k % 2), 5.0))
            .collect();
        let edge = [ZERO, Vec3::new(9.0, 0.0, 0.0)];
        let (stop, read, mut found) = (Stop::new(), AtomicUsize::new(0), Vec::new());
        let mut all = Budget::unlimited();
        let whole = stretches(&ring, |p| *p, edge, 1e-5, &mut found, &mut all, &stop);
        assert_eq!((whole, all.used(), found.len()), (Ok(()), 20_000, 0));
        let mut short = Budget::new(5000);
        let spent = stretches(&ring, |p| *p, edge, 1e-5, &mut found, &mut short, &stop);
        assert_eq!(spent, Err(OffsetError::Exhausted));
        let at = |p: &Vec3| {
            if read.fetch_add(1, Ordering::Relaxed) + 1 == 5000 {
                stop.set();
            }
            *p
        };
        let grant = &mut Budget::unlimited();
        let stopped = stretches(&ring, at, edge, 1e-5, &mut found, grant, &stop);
        assert_eq!(stopped, Err(OffsetError::Stopped));
        assert!(read.into_inner() <= 5000 + CORNERS);
    }

    /// Backs, on the planes of the two faces at an edge that turned: they count where both have one stretch of
    /// it, not where they lie on its line beside each other. What is read to say no is paid for all the same.
    #[test]
    fn two_backs_meet_only_on_a_stretch_of_the_edge_they_share() {
        let id = |k| FaceId::from_raw(k);
        let face = |k, n, d| In {
            id: id(k),
            of: RegionId::from_raw(0),
            n,
            h: 0.0,
            d,
        };
        // The edge along x, between the faces up and left; the backs look down and right.
        let ins = [
            face(1, Vec3::Z, 0.0),
            face(2, Vec3::Y, 0.0),
            face(3, Vec3::X, 1.0),
        ];
        let back = |n: Vec3, from: f64, to: f64| {
            let up = if n.z == 0.0 { Vec3::Z } else { Vec3::Y };
            let [p, q] = [from, to].map(|x| Vec3::new(x, 0.0, 0.0));
            Out {
                n: -n,
                c: 0.0,
                loops: vec![vec![p, q, q + up, p + up]],
                srcs: Vec::new(),
                inside: (p + q + up) * 0.5,
                strays: false,
                back: true,
                behind: Vec::new(),
            }
        };
        let edge = [ZERO, Vec3::new(10.0, 0.0, 0.0)];
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let size = [Length::from_mm(1.0); 3];
        let cube = scx_make::block(&Frame::WORLD, size, &mut plain.cx(&doc)).unwrap();
        let body = cube.body;
        let trimmed = [shown::Trimmed {
            at: (0, 1),
            pair: [id(1), id(2)],
            edge,
            foot: None,
        }];
        let asks = [(id(3), Length::from_mm(1.0))];
        let ask = |outs: &[Out], budget: &mut Budget, stop: &Stop| {
            behind(&body, &ins, outs, &trimmed, &asks, 1e-5, budget, stop)
        };
        let go = Stop::new();
        let refused = |a, b| {
            let outs = [back(Vec3::Z, 1.0, 4.0), back(Vec3::Y, a, b)];
            ask(&outs, &mut Budget::unlimited(), &go).is_err()
        };
        assert!(refused(3.0, 6.0) && refused(4.0, 1.0));
        assert!(!refused(4.0, 6.0) && !refused(5.0, 9.0) && !refused(-9.0, -1.0));
        // Many on the plane, and none at the edge: each is read.
        let mut outs = vec![back(Vec3::Z, 1.0, 4.0)];
        outs.extend((0..1000).map(|k| back(Vec3::Y, f64::from(20 + k), f64::from(21 + k))));
        let mut all = Budget::unlimited();
        assert_eq!(ask(&outs, &mut all, &go), Ok(()));
        assert!(all.used() >= 4 * 1001);
        let mut same = Budget::new(all.used());
        assert_eq!(ask(&outs, &mut same, &go), Ok(()));
        let mut short = Budget::new(all.used() - 1);
        assert_eq!(ask(&outs, &mut short, &go), Err(OffsetError::Exhausted));
        go.set();
        assert_eq!(ask(&outs, &mut same, &go), Err(OffsetError::Stopped));
    }

    /// The area recorded for what was joined is an upper bound also where a long fan's small
    /// triangles vanish in the running sum, and where a thin triangle's products cancel.
    #[test]
    fn a_fan_s_area_is_an_upper_bound() {
        let (wide, tall) = (scx_num::fmath::powi(2.0, 21), scx_num::fmath::powi(2.0, 20));
        let mut l = vec![
            ZERO,
            Vec3::new(wide, 0.0, 0.0),
            Vec3::new(wide, tall, 0.0),
            Vec3::new(1.0, tall, 0.0),
        ];
        l.extend((1..=256).map(|i| Vec3::new(1.0, tall + f64::from(i) / 8192.0, 0.0)));
        l.push(Vec3::new(0.0, tall + 1.0, 0.0));
        // 2^41 - 2^19 of the first two triangles, 2^-14 of each of the 256, 2^19 + 1/2 of the last.
        let want = scx_num::fmath::powi(2.0, 41) + 0.515625;
        let got = fan(&l);
        assert!(got >= want && got < want * (1.0 + 1e-12), "{got}");

        // Sides (2^28 + 1, 2^28 - 1) and (2^28, 2^28 - 2): twice the area is 2, less than the last
        // digit of either product.
        let big = scx_num::fmath::powi(2.0, 28);
        let thin = [
            ZERO,
            Vec3::new(big + 1.0, big - 1.0, 0.0),
            Vec3::new(big, big - 2.0, 0.0),
        ];
        assert!(fan(&thin) >= 1.0 && fan(&thin) < 100.0);
    }

    /// The apex of a pyramid of many sides, half a zone off its planes, goes to where they meet. The
    /// search for the two sides nearest to square is counted and heard side by side.
    #[test]
    fn a_corner_of_many_faces_is_settled_side_by_side() {
        let n = 240;
        let apex = Vec3::new(0.0, 0.0, 10.0);
        let ring: Vec<Vec3> = (0..n)
            .map(|i| {
                let a = std::f64::consts::TAU * f64::from(i) / f64::from(n);
                Vec3::new(
                    10.0 * scx_num::fmath::cos(a),
                    10.0 * scx_num::fmath::sin(a),
                    0.0,
                )
            })
            .collect();
        let k = ring.len();
        let mut verts = vec![apex + Vec3::new(3e-6, 0.0, 4e-6)];
        verts.extend(&ring);
        let faces: Vec<Vec<Vec<usize>>> = (0..k)
            .map(|i| vec![vec![0, i + 1, (i + 1) % k + 1]])
            .collect();
        let outs: Vec<Out> = (0..k)
            .map(|i| {
                let (a, b) = (ring[i], ring[(i + 1) % k]);
                let across = (a - apex).cross(b - apex);
                let normal = across * (1.0 / across.length());
                Out {
                    n: normal,
                    c: normal.dot(apex),
                    loops: Vec::new(),
                    srcs: vec![Src::Face(FaceId::from_raw(u32::try_from(i).unwrap()))],
                    inside: a,
                    strays: false,
                    back: false,
                    behind: Vec::new(),
                }
            })
            .collect();
        let settled = |verts: &mut Vec<Vec3>, budget: &mut Budget, stop: &Stop| {
            settle(&outs, &faces, verts, [1e-5, 1e-9], budget, stop)
        };
        let (go, mut budget, mut there) = (Stop::new(), Budget::unlimited(), verts.clone());
        let join = settled(&mut there, &mut budget, &go).unwrap().unwrap();
        assert!((there[0] - apex).length() < 1e-9 && there[1..] == verts[1..]);
        assert_eq!(join.on.len(), k);
        let used = budget.used();
        let pairs = (k * (k + 1) / 2) as u64;
        assert!(used > pairs && used < 2 * pairs, "{used} of {pairs}");
        // Each grant short of it ends the search where it runs out, not a whole search later.
        for limit in (0..used).step_by(97) {
            let mut short = Budget::new(limit);
            let got = settled(&mut verts.clone(), &mut short, &go);
            assert!(matches!(got, Err(OffsetError::Exhausted)), "{limit}");
            assert!(short.used() <= limit + (k + verts.len()) as u64);
        }
        // A stop set by another thread while the search is made again and again: whenever that thread
        // gets its turn, it falls inside the pairs nearly always.
        let before = 4 * k as u64;
        let inside = (0..20_000_u32).any(|i| {
            let stop = Stop::new();
            let (got, spent) = std::thread::scope(|s| {
                // told once of a whole answer (a stop set at once would only be heard at the start), and let go
                // where there is none
                let (tell, told) = std::sync::mpsc::channel();
                let halt = &stop;
                s.spawn(move || {
                    if told.recv().is_ok() {
                        (0..i).for_each(|_| core::hint::spin_loop());
                        halt.set();
                    }
                });
                let mut tell = Some(tell);
                loop {
                    let late = stop.is_set();
                    let (mut budget, mut at) = (Budget::unlimited(), verts.clone());
                    let got = settled(&mut at, &mut budget, &stop);
                    if got.is_err() {
                        assert!(tell.is_none(), "failed with no stop set");
                        break (got, budget.used());
                    }
                    assert!(!late, "a stop set before the search was not heard");
                    if let Some(tell) = tell.take() {
                        tell.send(()).unwrap();
                    }
                }
            });
            matches!(got, Err(OffsetError::Stopped)) && spent > before && spent < before + pairs
        });
        assert!(inside, "no stop was heard inside the pairs");
    }

    /// A small triangular patch of wall left by an offset still closes
    /// far from the origin. All coordinates and the area are dyadic.
    #[test]
    fn a_small_loop_keeps_its_area_and_winding_after_translation() {
        let w = 1.0 / 1024.0;
        let h = 1.0 / 4096.0;
        let area = w * h * 0.5;
        for t in [0.0, 524_288.0, -524_288.0] {
            let a = Point2::new(t, t);
            let b = Point2::new(t + w, t);
            let c = Point2::new(t, t + h);
            assert!((signed_area(&[a, b, c]) - area).abs() < area * f64::EPSILON);
            assert!((signed_area(&[a, c, b]) + area).abs() < area * f64::EPSILON);
            let inside = Point2::new(t + w * 0.25, t + h * 0.25);
            let kept = [(a, b, inside), (b, c, inside), (c, a, inside)];
            let faces = chain(&kept, 1e-9, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .unwrap();
            assert_eq!(faces.len(), 1);
        }
    }

    /// A grid of `n` horizontal and `n` vertical unit-spaced segments across `[0, n]^2`.
    fn grid(n: usize) -> Vec<[Point2; 2]> {
        let m = n as f64;
        (0..n)
            .flat_map(|i| {
                let c = i as f64 + 0.5;
                [
                    [Point2::new(0.0, c), Point2::new(m, c)],
                    [Point2::new(c, 0.0), Point2::new(c, m)],
                ]
            })
            .collect()
    }

    /// A block 20 x 10 x 10 whose top is two faces meeting at `x = 0`, the right one tilted
    /// up by `t` over its 10 mm (its normal `t / 10` off the left one's, under [`SAME_DIR`]),
    /// every face offset out by 1. The two tops' moved planes have the same constant (they
    /// meet over the origin), so the constants alone read them as one; over the faces they
    /// stand up to `1.1 t` apart, far past the rounding. Joined, they are named on both faces
    /// and recorded, the record's bound holding the wedge the join took (half the far side's
    /// 12 mm by 11 mm by `1.1 t`); `t = 0` joins nothing and says nothing (PF3478).
    #[test]
    fn a_tilt_under_same_dir_joined_is_named_where_the_faces_are() {
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_make::{Span, extrude};
        use scx_num::vector3d::Point3;
        use scx_planar::{Region, Segment};

        for t in [5e-12, 0.0] {
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let pts = [
                [-10.0, 0.0],
                [10.0, 0.0],
                [10.0, 10.0 + t],
                [0.0, 10.0],
                [-10.0, 10.0],
            ];
            let outer: Vec<Segment> = (0..pts.len())
                .map(|i| {
                    let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
                })
                .collect();
            let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
            let frame = Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let body = extrude(
                &region,
                &frame,
                Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
                &mut cx,
            )
            .unwrap()
            .body;
            let asks: Vec<(FaceId, Length)> = body
                .faces()
                .map(|f| (f.id(), Length::from_mm(1.0)))
                .collect();
            let tops: Vec<Entity> = body
                .faces()
                .filter(|f| {
                    let Surface::Plane(pl) = f.surface() else {
                        return false;
                    };
                    pl.frame().z().as_vec().y.abs() > 0.5
                        && f.uses().all(|u| u.edge().start().point().y > 5.0)
                })
                .map(|f| Entity::Face(f.id()))
                .collect();
            assert_eq!(tops.len(), 2, "t {t}");
            let made = planar_offset(&body, &asks, None, &mut Budget::unlimited(), &mut cx)
                .unwrap()
                .unwrap();
            let Planar::Solid(solid) = made else {
                panic!("t {t}: empty");
            };
            let (brep, warnings) = (solid.body, solid.warnings);
            if t == 0.0 {
                assert!(warnings.is_empty(), "{warnings:?}");
                assert!(brep.removed().is_empty());
                continue;
            }
            let mut named: Vec<Entity> = warnings
                .iter()
                .filter(|w| {
                    w.kind
                        == WarningKind::FeatureRemoved {
                            how: Removal::Collapsed,
                        }
                })
                .map(|w| w.entity)
                .collect();
            named.sort();
            let mut want = tops.clone();
            want.sort();
            assert_eq!(named, want, "t {t}: {warnings:?}");
            let [r] = brep.removed() else {
                panic!("t {t}: {:?}", brep.removed());
            };
            assert_eq!(r.how, Removal::Collapsed);
            assert!(r.area >= 22.0 * 12.0, "{r:?}");
            assert!(r.bound >= 0.5 * 12.0 * 11.0 * 1.1 * t, "{r:?}");
            assert!(r.bound <= r.area * 2.0 * t, "{r:?}");
        }
    }

    /// A block 20 x 10 x 10 whose top right corner is cut by a chamfer of legs 1, its face
    /// asked out by `1 / sqrt 2 - a`, which leaves `2 a` of the chamfer's width (it narrows
    /// by two for each unit it moves out). At `a` a third of the zone the chamfer is left
    /// under the zone: the raw offset's corners at its two sides are one place within the
    /// zone, and [`Soup::weld`] joins them, moving each by the sliver's width. That is named
    /// on the faces holding the corners (the chamfer, the top, the side and both ends) and
    /// recorded, the bound holding the volume the join took (the sliver's `a^2` section over
    /// the 10 mm). At `a = 0` the chamfer reaches its apex exactly: the corners meet to
    /// rounding, under `told`, and nothing is said (PF3879).
    #[test]
    fn a_weld_moving_a_corner_past_told_is_named_and_recorded() {
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_make::{Span, extrude};
        use scx_num::vector3d::Point3;
        use scx_planar::{Region, Segment};

        let doc = Document::default();
        let zone = doc.resolution().zone().mm();
        let leg = 1.0_f64;
        for a in [zone / 3.0, 0.0] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let pts = [
                [0.0, 0.0],
                [20.0, 0.0],
                [20.0, 10.0 - leg],
                [20.0 - leg, 10.0],
                [0.0, 10.0],
            ];
            let outer: Vec<Segment> = (0..pts.len())
                .map(|i| {
                    let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
                    Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
                })
                .collect();
            let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
            let frame = Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let body = extrude(
                &region,
                &frame,
                Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
                &mut cx,
            )
            .unwrap()
            .body;
            let chamfer = body
                .faces()
                .find(|f| {
                    let Surface::Plane(pl) = f.surface() else {
                        return false;
                    };
                    let z = pl.frame().z().as_vec();
                    z.x.abs() > 0.5 && z.y.abs() > 0.5
                })
                .unwrap();
            let asks = [(chamfer.id(), Length::from_mm(leg / 2.0_f64.sqrt() - a))];
            let made = planar_offset(&body, &asks, None, &mut Budget::unlimited(), &mut cx)
                .unwrap()
                .unwrap();
            let Planar::Solid(solid) = made else {
                panic!("a {a}: empty");
            };
            let (brep, warnings) = (solid.body, solid.warnings);
            if a == 0.0 {
                assert!(warnings.is_empty(), "{warnings:?}");
                assert!(brep.removed().is_empty());
                continue;
            }
            let named: Vec<Entity> = warnings
                .iter()
                .filter(|w| {
                    w.kind
                        == WarningKind::FeatureRemoved {
                            how: Removal::Collapsed,
                        }
                })
                .map(|w| w.entity)
                .collect();
            assert!(named.contains(&Entity::Face(chamfer.id())), "{warnings:?}");
            let [r] = brep.removed() else {
                panic!("a {a}: {:?}", brep.removed());
            };
            assert_eq!(r.how, Removal::Collapsed);
            // the sliver is `a^2` over 10 mm; the corners moved `2 a` (the sliver's width)
            assert!(r.bound >= a * a * 10.0, "{r:?}");
            assert!(r.bound <= r.area * 2.0 * 2.0 * a * 1.01, "{r:?}");
        }
    }

    /// A raw offset with nothing in it.
    fn bare() -> Soup {
        Soup {
            planes: Vec::new(),
            points: Vec::new(),
            polys: Vec::new(),
            on: Vec::new(),
            joined: BTreeMap::new(),
            welded: None,
            swept: Vec::new(),
            ways: Vec::new(),
            parts: None,
            unparted: false,
            given: None,
            past: Vec::new(),
            alone: Vec::new(),
            over: Vec::new(),
            since: BTreeMap::new(),
            roofs: BTreeSet::new(),
            fronts: BTreeSet::new(),
            unread: None,
            level: BTreeSet::new(),
            gone: BTreeSet::new(),
            offs: Vec::new(),
            stood: None,
            trimmed: Vec::new(),
            looks: BTreeMap::new(),
        }
    }

    /// A back found in the raw offset counts where the body made has a face there that looks the same way, with a
    /// corner of it.
    #[test]
    fn a_back_counts_where_the_body_made_has_it() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cube = scx_make::block(
            &Frame::WORLD,
            [Length::from_mm(1.0); 3],
            &mut plain.cx(&doc),
        );
        let cube = cube.unwrap().body;
        let top = |n: Vec3, x: f64| {
            let c = n.z;
            vec![(Pl { n, c }, vec![Vec3::new(x, 1.0, 1.0)])]
        };
        let ask = |backs: &[(Pl, Vec<Vec3>)], limit, stop: &Stop| {
            let budget = &mut Budget::new(limit);
            (still_there(&cube, backs, 1e-5, budget, stop), budget.used())
        };
        let go = Stop::new();
        assert_eq!(ask(&[], 0, &go), (Ok(false), 0));
        assert_eq!(ask(&top(Vec3::Z, 0.5), u64::MAX, &go).0, Ok(false));
        assert_eq!(ask(&top(-Vec3::Z, 1.0), u64::MAX, &go).0, Ok(false));
        let (told, cost) = ask(&top(Vec3::Z, 1.0), u64::MAX, &go);
        assert_eq!(told, Ok(true));
        assert_eq!(ask(&top(Vec3::Z, 1.0), cost, &go).0, Ok(true));
        let short = ask(&top(Vec3::Z, 1.0), cost - 1, &go).0;
        assert_eq!(short, Err(OffsetError::Exhausted));
        go.set();
        assert_eq!(
            ask(&top(Vec3::Z, 1.0), u64::MAX, &go).0,
            Err(OffsetError::Stopped)
        );
    }

    /// A back counts as told where a corner of it is an end of an edge that gave way, in any order, and one that has none
    /// takes the rest with it. Each corner is paid for with the ends it is held against, and a stop comes out as one.
    #[test]
    fn every_back_has_a_corner_at_an_edge_that_gave_way() {
        let at = |i: usize| Vec3::new(f64::from(u32::try_from(i).unwrap()), 0.0, 9.0);
        let mut soup = bare();
        soup.points = (0..8).map(at).collect();
        let gave = |pair| again::Gave {
            pair,
            whole: false,
            runs_together: false,
            end_stays: true,
            faces: Vec::new(),
            corners: BTreeSet::new(),
            ran: again::Ran::Stays,
            left: again::Left::Wide,
        };
        let out = |from: usize, n: usize, back| Out {
            n: -Vec3::Z,
            c: -9.0,
            loops: vec![(from..from + n).map(at).collect()],
            srcs: Vec::new(),
            inside: ZERO,
            strays: false,
            back,
            behind: Vec::new(),
        };
        let go = Stop::new();
        // The last edge came on the way: its corners are none of the raw offset as it stands.
        let gave = [gave((2, 3)), gave((5, 6)), gave((90, 91))];
        let ask = |outs: &[Out], limit, stop: &Stop| {
            let budget = &mut Budget::new(limit);
            let told = soup.all_beside(&gave, outs, 1e-5, budget, stop);
            (told, budget.used())
        };
        let mut outs = [out(3, 1, true), out(6, 2, true), out(20, 3, false)];
        for _ in 0..2 {
            assert_eq!(ask(&outs, u64::MAX, &go).0, Ok(true));
            outs.reverse();
        }
        outs[1] = out(20, 3, true);
        for _ in 0..2 {
            assert_eq!(ask(&outs, u64::MAX, &go).0, Ok(false));
            outs.reverse();
        }
        let costs = [100, 400].map(|n| {
            let outs = [out(3, n, true)];
            let (told, cost) = ask(&outs, u64::MAX, &go);
            assert_eq!(told, Ok(true));
            assert_eq!(ask(&outs, cost, &go).0, Ok(true));
            assert_eq!(ask(&outs, cost - 1, &go).0, Err(OffsetError::Exhausted));
            cost
        });
        assert!(costs[1] > 3 * costs[0] && costs[1] <= 4 * costs[0]);
        go.set();
        assert_eq!(ask(&outs, u64::MAX, &go).0, Err(OffsetError::Stopped));
    }

    /// A bar with a step, its foot at `from` along x: low flat y = 2, high flat y = 5, the riser between (5, 2) and (4, 5).
    fn stepped(from: f64) -> Brep {
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_make::{Span, extrude};
        use scx_num::vector2d::Point2;
        use scx_num::vector3d::Point3;
        use scx_planar::{Region, Segment};
        let at = [[0., 0.], [9., 0.], [9., 2.], [5., 2.], [4., 5.], [0., 5.]];
        let at = at.map(|[x, y]| Point2::new(x, y));
        let sides = (0..at.len()).map(|i| Segment::line(at[i], at[(i + 1) % at.len()]));
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, go) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &go, &NoTrace);
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let on = Frame::new(Point3::new(from, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(3.0));
        extrude(&region, &on, span, cx).unwrap().body
    }

    /// The back of `riser` with its corners at these y, at x.
    fn back_of(riser: FaceId, x: f64, y: [f64; 2]) -> Out {
        Out {
            n: ZERO,
            c: 0.0,
            loops: vec![y.map(|y| Vec3::new(x, y, 0.0)).to_vec()],
            srcs: Vec::new(),
            inside: ZERO,
            strays: false,
            back: true,
            behind: vec![Src::Face(riser)],
        }
    }

    /// Two flats can run level and differ by 9e-13 in direction, which is 8.1e-6 in height at x = 9e6. Each level is
    /// measured by its own plane there, so a back 1.5e-5 past one is past it, whichever of the two leans.
    #[test]
    fn levels_far_out_are_measured_by_their_own_planes() {
        let far = 9.0e6;
        let body = stepped(far);
        let ins = inputs(&body, &[]).unwrap();
        let find = |n: Vec3, h: f64| {
            let p = Vec3::new(far, h, 0.0);
            let it = |i: &&In| (i.n - n).length() < 1e-9 && (i.n.dot(p) - i.h).abs() < 1e-6;
            ins.iter().find(it).unwrap().id
        };
        let (low, high) = (find(Vec3::Y, 2.0), find(Vec3::Y, 5.0));
        let on_riser = Vec3::new(far + 5.0, 2.0, 0.0);
        let leans = Vec3::new(3.0, 1.0, 0.0) / 10.0_f64.sqrt();
        let is_riser =
            |i: &&In| (i.n - leans).length() < 1e-6 && (i.n.dot(on_riser) - i.h).abs() < 1e-6;
        let riser = ins.iter().find(is_riser).unwrap().id;
        // the low flat goes up by 4, to y = 6
        let told = |leaning: FaceId, by: f64, y: [f64; 2]| {
            let mut ins = ins.clone();
            for i in &mut ins {
                i.d = if i.id == low { 4.0 } else { 0.0 };
                if i.id == leaning {
                    i.n = Vec3::new(by, 1.0, 0.0);
                    let level = if i.id == low { 2.0 } else { 5.0 };
                    i.h = i.n.dot(Vec3::new(far, level, 0.0));
                }
            }
            let planes = ins.iter().map(|i| (Src::Face(i.id), i)).collect();
            let outs = [back_of(riser, far, y)];
            let budget = &mut Budget::unlimited();
            passed_over(&body, (&planes, &outs), riser, 1e-5, budget, &Stop::new()).unwrap()
        };
        for leaning in [low, high] {
            for by in [-9e-13, 9e-13] {
                assert!(told(leaning, by, [5.0, 6.0]));
                assert!(told(leaning, by, [4.999_995, 6.000_005]));
                assert!(!told(leaning, by, [4.999_985, 6.0]), "{by}");
                assert!(!told(leaning, by, [5.0, 6.000_015]), "{by}");
            }
        }
    }

    /// The riser of a step is passed over where the two levels change places, and its back lies between them; not where they
    /// come level or stay in order, where the back goes on past one of them, or for a wall along the step. What is read is
    /// paid for, and a stop comes out as one.
    #[test]
    fn a_riser_is_passed_over_by_the_level_below_it() {
        let go = Stop::new();
        let body = stepped(0.0);
        let ins = inputs(&body, &[]).unwrap();
        let find = |n: Vec3, h: f64| {
            let it = |i: &&In| i.n.dot(n) > 0.999 * n.length() && (i.h - h).abs() < 1e-9;
            ins.iter().find(it).unwrap().id
        };
        let (low, high) = (find(Vec3::Y, 2.0), find(Vec3::Y, 5.0));
        let riser = find(Vec3::new(3., 1., 0.), 17.0 / 10.0_f64.sqrt());
        let wall = find(Vec3::Z, 3.0);
        let ask = |f, [up, down]: [f64; 2], y, limit, stop: &Stop| {
            let mut ins = ins.clone();
            for i in &mut ins {
                i.d = if i.id == low {
                    up
                } else if i.id == high {
                    down
                } else {
                    0.0
                };
            }
            let planes = ins.iter().map(|i| (Src::Face(i.id), i)).collect();
            let budget = &mut Budget::new(limit);
            let told = passed_over(
                &body,
                (&planes, &[back_of(riser, 4.0, y)]),
                f,
                1e-5,
                budget,
                stop,
            );
            (told, budget.used())
        };
        let told = |f, by, y| ask(f, by, y, u64::MAX, &go).0.unwrap();
        assert!(told(riser, [4.0, 0.0], [5.0, 6.0]));
        assert!(told(riser, [0.0, -4.0], [1.0, 2.0]));
        assert!(told(riser, [2.0, -2.0], [3.0, 4.0]));
        assert!(!told(riser, [4.0, 0.0], [5.0, 6.1]));
        assert!(!told(riser, [4.0, 0.0], [4.9, 6.0]));
        assert!(!told(riser, [3.0, 0.0], [5.0, 5.0]));
        assert!(!told(riser, [1.0, 0.0], [3.0, 5.0]));
        assert!(!told(wall, [4.0, 0.0], [5.0, 6.0]));
        let ask = |limit, stop| ask(riser, [4.0, 0.0], [5.0, 6.0], limit, stop);
        let cost = ask(u64::MAX, &go).1;
        assert_eq!(ask(cost, &go).0, Ok(true));
        for limit in 0..cost {
            assert_eq!(ask(limit, &go).0, Err(OffsetError::Exhausted));
        }
        let halt = Stop::new();
        halt.set();
        assert_eq!(ask(u64::MAX, &halt).0, Err(OffsetError::Stopped));
    }

    /// A face named twice, once for each of its loops, is one face that moved.
    #[test]
    fn two_loops_of_a_face_are_not_two_faces_that_moved() {
        let f = |k| Src::Face(FaceId::from_raw(k));
        let moved = BTreeSet::from([f(1), f(2)]);
        assert!(!two_of(&[f(1), f(3), f(1)], &moved));
        assert!(two_of(&[f(1), f(3), f(1), f(2)], &moved));
        assert!(!two_of(&[], &moved));
    }

    /// A corner of three planes counts where it is on them, and not half a resolution off. What is asked is paid for
    /// before, and a stop comes out as one. Those of four planes are in `fold_beside_an_inside_corner.rs`.
    #[test]
    fn a_corner_off_one_of_its_three_planes_is_not_placed() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cube = scx_make::block(
            &Frame::WORLD,
            [Length::from_mm(1.0); 3],
            &mut plain.cx(&doc),
        );
        let cube = cube.unwrap().body;
        let ask = |off: f64, limit, stop: &Stop| {
            let ins: Vec<In> = (cube.faces())
                .map(|f| {
                    let (p, n) = f.outward_flat().unwrap();
                    let h = n.dot(p.to_vec()) + off;
                    let (id, of) = (f.id(), RegionId::OUTSIDE);
                    In {
                        id,
                        of,
                        n,
                        h,
                        d: 0.0,
                    }
                })
                .collect();
            let planes = ins.iter().map(|i| (i.id, i)).collect();
            let budget = &mut Budget::new(limit);
            let v = cube.vertices().next().unwrap();
            (placed(v, &planes, 1e-5, budget, stop), budget.used())
        };
        let go = Stop::new();
        let (told, cost) = ask(0.0, u64::MAX, &go);
        assert_eq!(told, Ok(true));
        assert_eq!(ask(0.0, cost, &go).0, Ok(true));
        assert_eq!(ask(0.0, cost - 1, &go).0, Err(OffsetError::Exhausted));
        assert_eq!(ask(5e-6, u64::MAX, &go).0, Ok(false));
        go.set();
        assert_eq!(ask(0.0, u64::MAX, &go).0, Err(OffsetError::Stopped));
    }

    /// The back of a face that moved is told by its plane, with no name to it: all over where the body as given was
    /// left out, else at a corner of what was too narrow. That of a face that stands is let be. Each corner is paid
    /// for before it is looked at: four times the corners cost four times as much, one unit less is too little, and a
    /// stop comes out as one.
    #[test]
    fn the_back_of_a_face_that_moved_is_told_by_its_plane() {
        let level = |by| In {
            id: FaceId::from_raw(0),
            of: RegionId::OUTSIDE,
            n: Vec3::Z,
            h: 10.0,
            d: by,
        };
        let at = |i: usize| Vec3::new(f64::from(u32::try_from(i).unwrap()), 0.0, 9.0);
        let back = |k: usize| Out {
            n: -Vec3::Z,
            c: -9.0,
            loops: vec![(0..k).map(at).collect()],
            srcs: Vec::new(),
            inside: Vec3::ZERO,
            strays: false,
            back: true,
            behind: Vec::new(),
        };
        let ask = |soup: &Soup, by, outs: &[Out], close: &[Vec3], limit, stop: &Stop| {
            let mut reading = Reading::Stands(BTreeSet::new());
            let budget = &mut Budget::new(limit);
            let mut close = close.to_vec();
            let told = soup.turned_over(
                &[level(by)],
                outs,
                &mut close,
                1e-5,
                &mut reading,
                budget,
                stop,
            );
            (told.map(|b| !b.is_empty()), reading, budget.used())
        };
        let (go, none) = (Stop::new(), Reading::Stands(BTreeSet::new()));
        let marked = Reading::Stands(BTreeSet::from([(3, 4)]));
        let mut soup = bare();
        soup.past.push(Past {
            pair: (3, 4),
            to: at(2),
        });
        let mut costs = Vec::new();
        for k in [100, 400] {
            let outs = [back(k)];
            let near: Vec<Vec3> = (0..k).map(at).collect();
            let (told, reading, cost) = ask(&soup, -1.0, &outs, &near, u64::MAX, &go);
            assert_eq!((told, &reading), (Ok(true), &marked));
            assert_eq!(ask(&soup, -1.0, &outs, &near, cost, &go).0, Ok(true));
            let short = ask(&soup, -1.0, &outs, &near, cost - 1, &go).0;
            assert_eq!(short, Err(OffsetError::Exhausted));
            costs.push(cost);
        }
        assert!(
            costs[1] > 3 * costs[0] && costs[1] <= 4 * costs[0],
            "{costs:?}"
        );
        let outs = [back(5)];
        // Away from it, and off its plane.
        for (by, near) in [(-1.0, at(2) + Vec3::X * 0.5), (-2.0, at(2))] {
            let (told, reading, _) = ask(&soup, by, &outs, &[near], u64::MAX, &go);
            assert_eq!((told, reading), (Ok(false), none.clone()));
        }
        let mut front = back(5);
        front.back = false;
        assert_eq!(
            ask(&soup, -1.0, &[front], &[at(2)], u64::MAX, &go).0,
            Ok(false)
        );
        let mut stands = back(5);
        stands.c = -10.0;
        assert_eq!(
            ask(&soup, 0.0, &[stands], &[at(2)], u64::MAX, &go).0,
            Ok(false)
        );
        soup.alone.push((3, 4));
        let (told, reading, _) = ask(&soup, -1.0, &outs, &[], u64::MAX, &go);
        assert_eq!((told, reading), (Ok(true), marked));
        go.set();
        let stopped = ask(&soup, -1.0, &outs, &[], u64::MAX, &go).0;
        assert_eq!(stopped, Err(OffsetError::Stopped));
    }

    /// A square of side 1 whose corners move by at most `r` sweeps at most `r` times the most
    /// area it can take on the way: its two fan triangles' halves plus `r (|u| + |w|) + 2 r^2`
    /// each. Moving one corner by `r` straight out of the square's plane sweeps a pyramid of
    /// a third of the square's half times `r`, under the bound; nothing moves, nothing sweeps
    /// (PF3879).
    #[test]
    fn a_polygons_sweep_is_bounded_by_its_grown_area() {
        let mut soup = bare();
        soup.points = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(1.0, 1.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ];
        let square = [Poly {
            pts: vec![0, 1, 2, 3],
            src: Src::Face(FaceId::from_raw(0)),
            of: RegionId::OUTSIDE,
        }];
        assert_eq!(soup.swept(&square, 0.0), 0.0);
        let r = 1e-3;
        let s2 = 2.0_f64.sqrt();
        let grown = 2.0 * (0.5 + r * (1.0 + s2) + 2.0 * r * r);
        let bound = soup.swept(&square, r);
        assert!(bound >= grown * r, "{bound}");
        assert!(bound <= grown * r * (1.0 + 1e-12), "{bound}");
        // a corner lifted by `r` sweeps the tetrahedron over its triangle (corners 0, 2, 3)
        assert!(bound >= 0.5 * r / 3.0);
    }

    /// The box alone would take the first point. The next is exactly
    /// on the circle and takes precedence over a closer, later point.
    #[test]
    fn joining_takes_the_first_vertex_within_the_circle() {
        let p = Point2::new;
        let mut verts = vec![p(4.0, 4.0), p(3.0, 4.0), p(0.0, 1.0)];
        let (id, by) = vertex(&mut verts, p(0.0, 0.0), 5.0);
        assert_eq!(id, 1);
        assert_eq!(by.to_bits(), 5.0_f64.to_bits());
        let (id, by) = vertex(&mut verts, p(9.0, 4.0), 5.0);
        assert_eq!(id, 0);
        assert_eq!(by.to_bits(), 5.0_f64.to_bits());
        assert_eq!(verts.len(), 3);
    }

    /// By squares the same place is found as by looking at all of them, on the circle and across the squares' sides
    /// too, near and so far out that a zone is a few roundings.
    #[test]
    fn places_by_squares_are_those_of_a_plain_search() {
        let mut draw = scx_base::hash::Rng::new(1396);
        let mut some = move || draw.next_f64();
        for far in [0.0, 1e3, 1e7, 1e10, 1e20] {
            let (tol, mut plain) = (1e-5, Vec::new());
            let mut places = Places::new(tol);
            let mut joined = 0;
            for i in 0..2_000 {
                let mut at = || {
                    let v = 80.0 * some() - 40.0;
                    far + tol * if i % 2 == 0 { v } else { v.round() }
                };
                let p = Point2::new(at(), at());
                let made = places.place(p, &mut Budget::unlimited(), &Stop::new());
                let want = vertex(&mut plain, p, tol);
                assert_eq!(made, Ok(want), "{far} {i}");
                joined += usize::from(want.1 > 0.0);
            }
            assert_eq!(places.verts, plain);
            assert!(joined > 100 || far > 1e9, "{far} {joined}");
        }
    }

    /// The arrangement reports the farthest it moved a point joining ends within `tol`: ends
    /// `0.4 tol` apart move `0.4 tol`; ends that are one point move nothing (PF3879).
    #[test]
    fn the_arrangement_reads_how_far_it_joined_points() {
        let tol = 1e-3;
        let stop = Stop::new();
        for gap in [0.4 * tol, 0.0] {
            let segs = [
                [Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)],
                [Point2::new(1.0 + gap, 0.0), Point2::new(1.0, 1.0)],
                [Point2::new(1.0, 1.0), Point2::new(0.0, 0.0)],
            ];
            let made = arrange(&segs, tol, &mut Budget::unlimited(), &stop).unwrap();
            assert_eq!(made.pieces.len(), 3, "gap {gap}");
            assert!(
                (made.moved - gap).abs() <= 1e-15,
                "gap {gap}: {}",
                made.moved
            );
        }
    }

    /// A strip 10 long and 1.5 zones wide with a long segment running on along one of its
    /// short ends (a riser's edge and the side face's edge past it, PF4079), turned about
    /// `(3, -2)`: no piece is cut short and no point moves past the rounding, at every turn.
    /// Read by the angle between them, the short end and the long segment were taken as
    /// crossing at 0.3 radians, and their crossing, read off two lines a rounding apart in
    /// direction, cut the short end 8.3e-6 from its corner.
    #[test]
    fn segments_along_one_line_are_read_by_distance_in_any_frame() {
        let tol = 1e-5;
        let h = 1.5 * tol;
        let stop = Stop::new();
        for turn in [0.0, 0.123, 0.3, 0.456, 0.7, 1.1, 2.0, 2.9] {
            let (c, s) = (scx_num::fmath::cos(turn), scx_num::fmath::sin(turn));
            let at = |x: f64, y: f64| Point2::new(3.0 + c * x - s * y, -2.0 + s * x + c * y);
            let corners = [at(0.0, 0.0), at(10.0, 0.0), at(10.0, h), at(0.0, h)];
            let mut segs: Vec<[Point2; 2]> =
                (0..4).map(|i| [corners[i], corners[(i + 1) % 4]]).collect();
            segs.push([at(10.0, -10.0), at(10.0, h)]);
            let made = arrange(&segs, tol, &mut Budget::unlimited(), &stop).unwrap();
            assert!(made.moved <= 1e-14, "turn {turn}: {}", made.moved);
            // the strip's four sides, and the long segment cut at the strip's corner
            assert_eq!(made.pieces.len(), 5, "turn {turn}: {:?}", made.pieces);
        }
    }

    /// The arrangement charges each segment the segments it is cut against, before the
    /// cuts, and polls the stop (PF1443): a grid of 2n segments costs (2n)^2 units, and for each end of a piece the
    /// square it is in and the place there, and the pieces. One unit less ends it `Exhausted`, a set stop `Stopped`.
    #[test]
    fn the_arrangement_charges_before_its_work_and_stops() {
        let segs = grid(8);
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let made = arrange(&segs, 1e-9, &mut all, &stop).unwrap();
        // each line is cut at the 8 crossing lines into 9 pieces
        assert_eq!(made.pieces.len(), 16 * 9);
        // An end is looked for in one square, and set against the place there unless it is the first at it.
        let paid = all.used() - 16 * 16 - 16 * 9;
        let there = made.verts.len() as u64;
        assert_eq!(paid, 2 * (2 * 16 * 9) - there);
        let mut short = Budget::new(all.used() - 1);
        assert!(matches!(
            arrange(&segs, 1e-9, &mut short, &stop),
            Err(OffsetError::Exhausted)
        ));
        stop.set();
        assert!(matches!(
            arrange(&segs, 1e-9, &mut Budget::unlimited(), &stop),
            Err(OffsetError::Stopped)
        ));
    }

    /// A square with a square hole, and in the hole a smaller square of a face of its own: in the material
    /// the first is there, in the hole beside the second none, and on the second that one alone. Each
    /// loop is charged, and the corners of those near before they are walked.
    #[test]
    fn a_face_with_a_hole_is_not_in_its_hole() {
        let square = |lo: f64, hi: f64, back: bool| {
            let mut l = [(lo, lo), (hi, lo), (hi, hi), (lo, hi)].map(|(x, y)| Point2::new(x, y));
            if back {
                l.reverse();
            }
            l.to_vec()
        };
        let [frame, island] = [1, 2].map(|i| Src::Face(FaceId::from_raw(i)));
        let mut flats = Flats::default();
        flats.add(frame, true, square(0.0, 10.0, false));
        flats.add(frame, false, square(2.0, 8.0, true));
        flats.add(island, true, square(4.0, 6.0, false));
        let stop = Stop::new();
        let named = |at: f64, up: bool, budget: &mut Budget, stop: &Stop| {
            let made = flats.named(up, Point2::new(at, at), budget, stop);
            made.map(|n| n.into_iter().collect::<Vec<_>>())
        };
        for (at, want, work) in [
            (1.0, vec![frame], 12),
            (3.0, vec![], 11),
            (5.0, vec![island], 20),
        ] {
            let mut all = Budget::unlimited();
            assert_eq!(named(at, true, &mut all, &stop), Ok(want), "{at}");
            assert_eq!(all.used(), work, "{at}");
            assert_eq!(
                named(at, false, &mut Budget::unlimited(), &stop),
                Ok(vec![])
            );
            for limit in 0..work {
                let short = named(at, true, &mut Budget::new(limit), &stop);
                assert_eq!(short, Err(OffsetError::Exhausted), "{limit} at {at}");
            }
        }
        stop.set();
        let late = named(1.0, true, &mut Budget::unlimited(), &stop);
        assert_eq!(late, Err(OffsetError::Stopped));
    }

    /// Chaining the pieces of a square charges a unit a step of its walk and polls the stop
    /// (PF1443).
    #[test]
    fn the_chain_charges_and_stops() {
        let q = |x: f64, y: f64| Point2::new(x, y);
        let inside = q(0.5, 0.5);
        let kept = [
            (q(0.0, 0.0), q(1.0, 0.0), inside),
            (q(1.0, 0.0), q(1.0, 1.0), inside),
            (q(1.0, 1.0), q(0.0, 1.0), inside),
            (q(0.0, 1.0), q(0.0, 0.0), inside),
        ];
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let faces = chain(&kept, 1e-9, &mut all, &stop).unwrap().unwrap();
        assert_eq!(faces.len(), 1);
        assert!(all.used() > 16, "{}", all.used());
        let mut short = Budget::new(16);
        assert!(matches!(
            chain(&kept, 1e-9, &mut short, &stop),
            Err(OffsetError::Exhausted)
        ));
        stop.set();
        assert!(matches!(
            chain(&kept, 1e-9, &mut Budget::unlimited(), &stop),
            Err(OffsetError::Stopped)
        ));
    }

    /// The sides on a plane are compared pair by pair, each pair charged and the stop polled between
    /// batches: `n` of them cost `n (n - 1) / 2`, and one that two faces share is found unless they
    /// lie beside each other.
    #[test]
    fn sides_are_compared_on_the_budget_and_stop() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let size = [1.0; 3].map(Length::from_mm);
        let cube = scx_make::block(&Frame::WORLD, size, &mut plain.cx(&doc)).unwrap();
        let mut ids = cube.body.faces().map(scx_brep::Face::id);
        let (f, g) = (ids.next().unwrap(), ids.next().unwrap());
        let n = 3 * PAIRS;
        let at = |i: usize| Vec3::new(i as f64, 0.0, 0.0);
        let mut sides: Vec<Side> = (0..n)
            .map(|i| (if i % 2 == 0 { f } else { g }, at(2 * i), at(2 * i + 1)))
            .collect();
        let apart = BTreeMap::new();
        let run = |sides: &[Side], beside: &_, limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let found = shared_by_strangers(sides, beside, 1e-6, &mut budget, stop);
            (found, budget.used())
        };
        let (go, all) = (Stop::new(), (n * (n - 1) / 2) as u64);
        assert!(matches!(run(&sides, &apart, all, &go), (Ok(false), used) if used == all));
        let (short, used) = run(&sides, &apart, all - 1, &go);
        assert!(matches!(short, Err(OffsetError::Exhausted)) && used == all);
        // A small limit ends it within one batch, not after the whole count.
        assert!(run(&sides, &apart, 10, &go).1 <= 10 + PAIRS as u64);
        let stopped = Stop::new();
        stopped.set();
        let (ended, used) = run(&sides, &apart, all, &stopped);
        assert!(matches!(ended, Err(OffsetError::Stopped)) && used == 0);
        // The last side is the first one's, seen from the other face.
        *sides.last_mut().unwrap() = (g, at(1), at(0));
        assert!(matches!(run(&sides, &apart, all, &go).0, Ok(true)));
        let beside = BTreeMap::from([(f, BTreeSet::from([g])), (g, BTreeSet::from([f]))]);
        assert!(matches!(run(&sides, &beside, all, &go).0, Ok(false)));
    }
}
