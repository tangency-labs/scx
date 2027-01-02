// Written for solidcorex. Apache-2.0.
//! Stage 6, second half: select and build (BO4, 72 §5.4 steps 6 and 7, §14.29).
//!
//! - **Select.** Each piece is kept or dropped by its class and the [`Rule`] (BO25: the
//!   cells' membership; [`cells::pick`]); a piece kept with its material on the wrong
//!   side is turned over (its sides swapped), and a wall or lamina the rule's faces keep
//!   has one kind on both sides.
//! - **Merge.** Two kept faces meeting at an edge only they bound are one face where they
//!   are pieces of one operand face (a cut the selection left with one face each side, or
//!   a seam the trace crossed), or lie on one surface with their material on one side
//!   (coplanar faces of the two operands, a flat NURBS face beside a plane it is proved to
//!   lie in among them, the plane staying). The edges inside a merged face go: its loops
//!   are walked across them. A merged face of one operand face keeps its pcurves; one of
//!   two surfaces has its loops written exact on the survivor's.
//! - **Vertices.** An edge no kept face bounds goes, and a vertex no edge ends at; a
//!   vertex left between two edges on one curve, bounding the same faces, goes too: the
//!   edges are one, whichever way each is stored (lines and circles; PF904). Two circles that
//!   are one circle in two frames are one curve.
//! - **Shells.** Each set of kept faces connected across edges two faces bound bounds one
//!   solid region, with a shell on each side: the shells of its lowest face of `a` where it
//!   has one, else new ones; the void one starts in the outside, whatever it bounded in `a`.
//!   An edge more than two bound (the result touching itself or
//!   another lump along a line) has its fins put in radial order, and the shells meeting
//!   across each of its sectors are one ([`pinch`]). With more than one set, each shell
//!   then goes to its region by its volume's sign and the shells holding it: a cavity's
//!   wall to the lump round it, a lump inside a cavity to that cavity's void. A result
//!   with walls or laminas has its shells from [`cells::shells`] instead.
//! - **Touches.** Where the operands touch at a point inside a face of each and both faces
//!   keep a piece there, each such piece gets a point loop at the touch's vertex
//!   ([`cells::touches`]).

use core::f64::consts::TAU;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;
use std::sync::Arc;

use scx_brep::op::{
    MergeFaces, Mm, Raise, Removal, Removed, Trace, Warning, WarningKind, carry_debts,
};
use scx_brep::pcurve::{moved_by_periods, pole_segment};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord,
    FaceSide, Fin, FitCause, KeptUses, LinePiece, LoopRecord, Origin, PcurveWriteError, RegionId,
    ShellId, ShellRecord, UseGeom, UvSide, VertexId, turns_past_check,
};
use scx_curve::circle_gap::{arc_gap, same_circle};
use scx_curve::{Curve, CurveError};
use scx_mass::Sign;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, ParamAxis};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{
    Aim, Closed, GapError, Growth, Short, Surface, SurfaceError, curve_surface_gap, extend,
};

use self::closed_gap::{Parted, Share, Shares};
use crate::cells::{self, Labels, Membership, Partner, Rule, pick};
use crate::classify::{Class, Classes, Joins, material_back, step};
use crate::contact::size_of;
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{FaceFace, flat_within, one_run, poles};
use crate::footprint::lump_volume;
use crate::geom::{Operands, Side, passes_within, recorded};
use crate::imprint::{Imprint, loops_error, on_loop, pole_use};
use crate::own_crossing::OwnCrossings;
use crate::pinch;
use crate::standing;
use crate::visits::Visits;

mod bystander;
mod caps;
mod closed_gap;
mod crumb;
mod cusp;
mod frame;
mod handles;
mod kept_planes;
mod lens;
mod partition;
mod run_on;
mod seam_off;
mod slit_order;
mod wafer;
mod wedge;
mod whole;

/// Two uses' middles closer than this in uv are one place: a cut, not a seam.
pub(crate) const SAME_UV: f64 = 1e-7;

/// Faces whose normals at a shared edge are further apart than 60 degrees (or nearer than
/// 120) are not on one surface, which the merge then need not test.
const PARALLEL: f64 = 0.5;

/// A kept face: its operand face, whether its material is behind it, and, for a wall or a
/// lamina, the one kind both its sides are (solid for a wall, void for a lamina). A wall
/// or lamina is kept facing as its operand face did: `back` is that face's material side.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Kept {
    side: Side,
    of: FaceId,
    back: bool,
    both: Option<bool>,
    /// The cells on its (front, back) sides.
    cells: [Membership; 2],
}

impl Kept {
    /// Whether its (front, back) sides are solid.
    const fn solid(self) -> [bool; 2] {
        match self.both {
            Some(s) => [s, s],
            None => [!self.back, self.back],
        }
    }
}

/// A built result, with the cell each region is when asked for.
pub(crate) struct Built {
    pub(crate) body: Brep,
    pub(crate) changes: Changes,
    pub(crate) cells: Option<BTreeMap<RegionId, Membership>>,
    /// What the build says besides: each lens it collapsed (PF2204), each face of a film it
    /// left out (PF2783).
    pub(crate) warnings: Vec<Warning>,
    /// The edges whose accuracy a collapsed lens raised.
    pub(crate) raised: Vec<Raise>,
    /// Each face of `body` that is a piece of one operand face alone, with that face: every
    /// kept face but a merge's survivor (research 101).
    pub(crate) origins: BTreeMap<FaceId, (Side, FaceId)>,
    /// The faces of `body` of the solids that took no part ([`bystander`], row `PF9998`), where
    /// another did.
    pub(crate) bystanders: BTreeSet<FaceId>,
}

/// The kept piece of `side`'s face `of` that loses the tangent contact `e`, if one does:
/// no kept piece of `of` is cut by `e`, yet one runs across `e`'s midpoint (inside it, or
/// too near its boundary to tell). Where the pieces of `of` round `e` are all dropped (a
/// cell's wall, or a face coincident with a kept face of the other side, in a walls
/// build), the result has no face of `of` there to lose the contact in.
pub(crate) fn loses(
    m: &Imprint,
    e: EdgeId,
    side: Side,
    of: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, BooleanError> {
    let pieces: Vec<_> = m
        .pieces
        .get(&(side, of))
        .into_iter()
        .flatten()
        .filter_map(|&p| m.draft.face(p))
        .collect();
    if pieces
        .iter()
        .any(|f| f.uses().any(|u| u.record().edge == e))
    {
        return Ok(None);
    }
    let Some(EdgeShape::Curve { curve, interval }) =
        m.draft.edge(e).and_then(scx_brep::Edge::shape)
    else {
        return Err(defect());
    };
    let at = curve.point(0.5 * (interval.min() + interval.max()));
    for view in pieces {
        let domain = view.uv_box();
        let uv = view
            .surface()
            .invert(at, None, domain.as_ref(), budget, stop)
            .map_err(|_| unanswered(budget, stop))?
            .foot()
            .at;
        if !matches!(view.contains_uv(uv), Some(UvSide::Outside)) {
            return Ok(Some(view.id()));
        }
    }
    Ok(None)
}

/// Keeps the tangent contact `e` that piece `p` would lose (research 75, `BO31b`) as a slit in `p`: `e`
/// used both ways, either as a loop of its own (both ends inside `p`) or spliced into the
/// loop that passes its one end on `p`'s boundary. `e` then bounds `p` twice beside the
/// other side's two faces, the edge of four fins in radial order that D5 builds and the
/// seam case already gives (75 BO31 as built): where the line lies no longer decides the
/// outcome. A boundary that passes the end more than once (a seam crossed there, or another
/// slit's end) takes it at the one corner it leaves into ([`corner_takes`], row PF7624: a
/// ring's touch crossed by the ring's own seam). `false` where the slit has no such place (both
/// ends on `p`'s boundary, no one corner, a closed `e`) or no exact pcurve on `p`: the contact is
/// then refused.
#[allow(clippy::too_many_arguments)]
fn slit(
    m: &mut Imprint,
    ops: Operands<'_>,
    (side, of): (Side, FaceId),
    e: EdgeId,
    p: FaceId,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(edge) = m.draft.edge(e) else {
        return Err(defect());
    };
    let ends = edge.geometry().ends;
    let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
        return Err(defect());
    };
    if ends[0] == ends[1] {
        return Ok(false);
    }
    let mid = curve.point(0.5 * (interval.min() + interval.max()));
    let face = m.draft.face(p).ok_or_else(defect)?;
    let surface = face.surface().clone();
    let domain = face.uv_box();
    let periods = {
        let d = surface.domain();
        [d.u.period(), d.v.period()]
    };
    // The loops' uses passing each end: (loop, the use that arrives there).
    let mut arrive: [Vec<(usize, usize)>; 2] = [Vec::new(), Vec::new()];
    for (l, lp) in face.record().loops.iter().enumerate() {
        for (i, u) in lp.uses.iter().enumerate() {
            let g = m.draft.edge(u.edge).ok_or_else(defect)?.geometry();
            let to = g.end(u.sense);
            for (k, v) in ends.iter().enumerate() {
                if to == *v {
                    arrive.get_mut(k).ok_or_else(defect)?.push((l, i));
                }
            }
        }
    }
    let [a0, a1] = &arrive;
    // Out from the boundary end and back, or both ways from the start for a loop alone.
    let (seq, passes) = match (a0.is_empty(), a1.is_empty()) {
        (_, true) => ([(e, Sense::Forward), (e, Sense::Reversed)], a0),
        (true, false) => ([(e, Sense::Reversed), (e, Sense::Forward)], a1),
        (false, false) => return Ok(false),
    };
    // A contact off the face within the coincidence (a cylinder sunk 1e-5 into a flat face:
    // its tangent line stands the tolerance off the face, no exact pcurve) is fitted as the
    // loops writer fits any edge with none (`write_loops`, BO24), and kept only where every
    // span is proved within the edge's reach plus the zone, as [`crate::imprint::certified`]
    // accepts a fit.
    let loops = [seq.to_vec()];
    // A contact the writer finds off the face past its reach, within the coincidence of the
    // two (the line's distance from the face, the tolerance, and the rounding of a copy far
    // from the origin: 1.0000016e-5 off a cylinder side by side with another, turned and
    // moved 1e5 away), records its certified distance from the face as the loops writer
    // records any such edge ([`crate::imprint::record_off`], PF606), and is written again,
    // once: the fit below then takes it within that reach, as it takes the copy at the origin.
    let mut recorded = false;
    let first = loop {
        match m.draft.exact_loops(&surface, &loops, &doc) {
            Err(PcurveWriteError::OffSurface { edge, miss, .. }) if edge == e && !recorded => {
                let zone = doc.resolution().zone().mm();
                let on = (side.operand(), of);
                if !crate::imprint::record_off(
                    ops,
                    &mut m.draft,
                    (e, miss),
                    &surface,
                    on,
                    zone,
                    budget,
                    stop,
                )? {
                    return Ok(false);
                }
                recorded = true;
            }
            got => break got,
        }
    };
    let mut fits = Vec::new();
    let mut written = match first {
        Ok(w) => w,
        Err(PcurveWriteError::NeedsFit { .. }) => {
            match m
                .draft
                .fitted_loops(&surface, &loops, &[], &doc, m.proofs, budget, stop)
            {
                Ok((w, fit)) if fit.iter().all(|u| u.proved && u.raise.is_none()) => {
                    fits = fit;
                    w
                }
                // A fit's budget running out is the Boolean's, and a stop its cancel.
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Exhausted(x),
                    ..
                }) => return Err(BooleanError::of_budget(x)),
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Stopped,
                    ..
                }) => return Err(BooleanError::Cancelled),
                Ok(_) | Err(_) => return Ok(false),
            }
        }
        Err(_) => return Ok(false),
    };
    let Some(mut lr) = written.pop() else {
        return Err(defect());
    };
    let at = match passes.as_slice() {
        [] => None,
        [at] => Some(*at),
        many => {
            let rec = m.draft.face(p).ok_or_else(defect)?.record();
            let first = lr.uses.first().ok_or_else(defect)?;
            let mut takes = many.iter().filter(|at| corner_takes(rec, **at, first));
            let (Some(at), None) = (takes.next(), takes.next()) else {
                return Ok(false);
            };
            Some(*at)
        }
    };
    // Where the slit's uv must start: the arriving use's end, or for a loop alone the
    // face's own uv of the contact's middle.
    let (want, got) = if let Some((l, i)) = at {
        let u = m
            .draft
            .face(p)
            .ok_or_else(defect)?
            .record()
            .loops
            .get(l)
            .and_then(|lp| lp.uses.get(i))
            .ok_or_else(defect)?;
        (use_end(u, true), lr.uses.first().map(|u| use_end(u, false)))
    } else {
        let uv = surface
            .invert(mid, None, domain.as_ref(), budget, stop)
            .map_err(|_| unanswered(budget, stop))?
            .foot()
            .at;
        let half = lr.uses.first().and_then(|u| match &u.geom {
            UseGeom::Pcurve { curve, interval } => {
                Some(curve.point(0.5 * (interval.min() + interval.max())))
            }
            UseGeom::Point(_) => None,
        });
        (uv, half)
    };
    let got = got.ok_or_else(defect)?;
    let shift = [
        periods[0].map_or(0.0, |t| ((want.x - got.x) / t).round()),
        periods[1].map_or(0.0, |t| ((want.y - got.y) / t).round()),
    ];
    if shift != [0.0, 0.0] {
        for u in &mut lr.uses {
            let Some(g) = moved_by_periods(&surface, &u.geom, shift) else {
                return Ok(false);
            };
            u.geom = g;
        }
    }
    let zone = doc.resolution().zone().mm();
    crate::imprint::record_left_off(&mut m.draft, &lr.uses, &fits, &surface, zone, budget, stop)?;
    budget.charge(1)?;
    m.draft
        .edit_face(p, |r| match at {
            None => r.loops.push(lr),
            Some((l, i)) => {
                if let Some(lp) = r.loops.get_mut(l) {
                    let tail = lp.uses.split_off(i + 1);
                    lp.uses.append(&mut lr.uses);
                    lp.uses.extend(tail);
                }
            }
        })
        .ok_or_else(defect)?;
    Ok(true)
}

/// Selects, merges and finishes `m`'s draft for `rule`, `a`'s regions the cells `labels`
/// says; with the cell of each of the result's regions where `cells` (a selection whose
/// regions are each one cell: the merge's walls). A defect after a point was placed on a
/// curved NURBS edge through its foot is refused at that edge ([`FaceFace::after_feet`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn build(
    ops: Operands<'_>,
    m: Imprint,
    ff: &FaceFace,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    cells: bool,
    across: MergeFaces,
    promotes: bool,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
    trace: &dyn Trace,
) -> Result<Built, BooleanError> {
    let settled = kept_apart(ops, cls, rule, labels)?;
    let cls = settled.as_ref().unwrap_or(cls);
    selected(
        ops, m, ff, cls, rule, labels, cells, across, promotes, doc, budget, stop, trace,
    )
    .map_err(|e| ff.after_feet(e))
}

/// PF5222: `cls` with each same-side plane strip pair whose pieces the selection would both
/// keep ([`Classes::apart`]) read as one place, a strip ([`Classes::strips`], each piece
/// [`Class::On`] the other with the materials on one side); `None` where there is none.
///
/// Each strip has the class of its side of the other ([`crate::plane_strip`]), so a Boolean keeps
/// both only where one piece is out of the other operand and the other in it, and the operation
/// keeps the first's outside and the second's inside (`a - b` where `a`'s strip stands over
/// `b`'s): then the two bound, between them, a lump of the first operand that their edges close,
/// as thick as [`Classes::strip_gaps`] says at most. That is the coincidence the strip was read
/// in, past the zone where a face's own accuracy widens it. Kept, the pieces meet their neighbours
/// four to an edge; as a strip it is gone with its record ([`crate::removed::strip_copies`]).
pub(crate) fn kept_apart(
    ops: Operands<'_>,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
) -> Result<Option<Classes>, BooleanError> {
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let mut out: Option<Classes> = None;
    for apart in &cls.apart {
        let [pa, pb] = apart.pieces;
        let mut read = 0;
        for p in [pa, pb] {
            let &(side, of) = cls.owner.get(&p).ok_or_else(defect)?;
            let c = cls.class.get(&p).copied().ok_or_else(defect)?;
            let back = material_back(ops.of(side), of)?;
            let picked = labels
                .sides(ops, side, of, c, back)?
                .and_then(|sides| pick(rule, sides, back));
            read += usize::from(picked.is_some());
        }
        if read < 2 {
            continue;
        }
        let settled = out.get_or_insert_with(|| cls.clone());
        // (a pair is read once, as one place or as two, so it is not in the list)
        settled.strips.push([pa, pb]);
        settled.strip_edges.extend(&apart.lying);
        // one place loses the lump on either side of the crossing
        if apart.contrary.is_some() {
            settled.crossed.insert([pa, pb]);
        }
        for [p, q] in [[pa, pb], [pb, pa]] {
            settled.class.insert(p, Class::On { same: true });
            let &(_, g) = cls.owner.get(&q).ok_or_else(defect)?;
            settled.hosts.insert(p, g);
        }
    }
    Ok(out)
}

/// A strip of two planes ([`Classes::strips`], [`Classes::apart`]) whose far edge lies on a third
/// face as well, one of the operand whose wall the strip runs along: that operand is there not
/// established to be thicker than the coincidence past the edge (PF11324). The edge was read as on
/// both walls, and the
/// operand's thin end between them is gone from the draft.
pub(crate) struct ThirdWall {
    /// The strip's faces, `a`'s then `b`'s, named in the refusal.
    faces: [FaceId; 2],
    /// The strip's two pieces.
    strip: [FaceId; 2],
    /// The pieces at the edge, one reading for all the third faces there.
    at: Rc<AtEdge>,
    /// The third face's piece there.
    piece: FaceId,
    /// Whether the strip's piece is proved under the resolution off the strip's wall, and the two walls
    /// are the resolution or more apart at the edge.
    narrowed: bool,
}

/// Every piece at an edge, once and in order, with the normal of one that is a plane's.
type AtEdge = BTreeMap<FaceId, Option<Vec3>>;

impl ThirdWall {
    /// `n` of this one at an edge of the pieces `at`.
    #[cfg(test)]
    pub(crate) fn fan(&self, n: usize, at: &[FaceId]) -> Vec<Self> {
        let at: Rc<AtEdge> = Rc::new(at.iter().map(|&f| (f, None)).collect());
        let one = || Self {
            faces: self.faces,
            strip: self.strip,
            at: Rc::clone(&at),
            piece: self.piece,
            narrowed: self.narrowed,
        };
        (0..n).map(|_| one()).collect()
    }

    /// Whether the pieces `kept`, those of them `at` the edge, would show the operand's end thinner than
    /// it may be: two planes alone that leave the edge one way, with no order between them
    /// ([`pinch::TIED`]); or, where the end is cut away with both pieces of the strip, the solids either side nearer than the
    /// resolution where the gap it leaves is not.
    fn pinches(&self, at: &[FaceId], kept: &BTreeMap<FaceId, Kept>) -> bool {
        // The way out of the material, of a plane that bounds it on one side.
        let out = |f: &FaceId| {
            let k = kept.get(f).filter(|k| k.both.is_none())?;
            let n = (*self.at.get(f)?)?;
            Some(if k.back { n } else { -n })
        };
        if let [f, g] = at
            && let (Some(f), Some(g)) = (out(f), out(g))
            && f.dot(g) < 0.0
            && f.cross(g).length() <= pinch::TIED
        {
            return true;
        }
        self.narrowed
            && kept.contains_key(&self.piece)
            && !self.strip.iter().any(|f| kept.contains_key(f))
    }
}

/// The first of `walls` that the pieces `kept` would pinch ([`ThirdWall::pinches`]): the pieces at an
/// edge are read once for all the third faces there, which stand next to each other in the list.
pub(crate) fn pinched<'w>(
    walls: &'w [ThirdWall],
    kept: &BTreeMap<FaceId, Kept>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<&'w ThirdWall>, BooleanError> {
    let mut read: Option<&Rc<AtEdge>> = None;
    let mut at = Vec::with_capacity(3);
    for wall in walls {
        step(budget, stop)?;
        if !read.is_some_and(|r| Rc::ptr_eq(r, &wall.at)) {
            read = Some(&wall.at);
            at.clear();
            for f in wall.at.keys() {
                step(budget, stop)?;
                if kept.contains_key(f) {
                    at.push(*f);
                    // three say as much as more
                    if at.len() == 3 {
                        break;
                    }
                }
            }
        }
        if wall.pinches(&at, kept) {
            return Ok(Some(wall));
        }
    }
    Ok(None)
}

/// Each [`ThirdWall`] of the strips of two planes, read before the selection removes a piece.
///
/// perf: per strip, its outline twice (its height off the wall where a third face is found) and its
/// edges' faces; a foot at each end of an edge a third face is at. Each is paid for before it is read.
pub(crate) fn third_walls(
    ops: Operands<'_>,
    m: &Imprint,
    cls: &Classes,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<ThirdWall>, BooleanError> {
    let zone = ops.a.resolution().zone().mm();
    let mut out = Vec::new();
    // A pair of two places whose pieces a cut keeps as one is in both lists.
    let mut pairs = BTreeSet::new();
    for strip in (cls.strips.iter().copied()).chain(cls.apart.iter().map(|a| a.pieces)) {
        step(budget, stop)?;
        pairs.insert(strip);
    }
    for strip in pairs {
        let [Some(&(_, ga)), Some(&(_, gb))] = strip.map(|p| cls.owner.get(&p)) else {
            return Err(BooleanError::Defect(BooleanDefect::Build));
        };
        for (p, side, g) in [(strip[0], Side::B, gb), (strip[1], Side::A, ga)] {
            let (Some(piece), Some(wall)) = (m.draft.face(p), ops.of(side).face(g)) else {
                return Err(BooleanError::Defect(BooleanDefect::Build));
            };
            let (Surface::Plane(_), Surface::Plane(w)) = (piece.surface(), wall.surface()) else {
                continue;
            };
            let mut under = None;
            for u in piece.uses() {
                step(budget, stop)?;
                let (Some(e), Some(s), Some(z)) = (u.edge(), u.start(), u.end()) else {
                    continue;
                };
                let mut at = AtEdge::new();
                for x in e.fins() {
                    step(budget, stop)?;
                    at.entry(x.face).or_insert_with(|| {
                        match m.draft.face(x.face).map(scx_brep::Face::surface) {
                            Some(Surface::Plane(t)) => Some(t.frame().z().as_vec()),
                            _ => None,
                        }
                    });
                }
                let at = Rc::new(at);
                for &f in at.keys() {
                    step(budget, stop)?;
                    let Some(&(on, h)) = cls.owner.get(&f) else {
                        continue;
                    };
                    if on != side || h == g || strip.contains(&f) {
                        continue;
                    }
                    let Some(third) = ops.of(side).face(h) else {
                        continue;
                    };
                    let under = if let Some(known) = under {
                        known
                    } else {
                        for _ in piece.uses() {
                            step(budget, stop)?;
                        }
                        let read = crate::guard::piece_within_plane(wall.surface(), piece, zone);
                        *under.insert(read.is_some())
                    };
                    let mut apart = 0.0_f64;
                    for x in [s.point(), z.point()] {
                        let (_, _, off) = crate::geom::surface_foot(third, side, x, budget, stop)?;
                        let height = (x - w.frame().origin()).dot(w.frame().z().as_vec()).abs();
                        apart = apart.max(height + off);
                    }
                    out.push(ThirdWall {
                        faces: [ga, gb],
                        strip,
                        at: Rc::clone(&at),
                        piece: f,
                        narrowed: under && apart >= zone,
                    });
                }
            }
        }
    }
    Ok(out)
}

/// The partner of `side`'s lone piece `f` (a piece of its face `of`) found on the other
/// operand's face `g` ([`Labels::kept_patch`], [`Labels::kept_patch_of_a`]): the one piece
/// of `g` across an edge of `f` that is no coincident piece itself (one that is stands for
/// another place). `None` (the piece keeps its rule from before) where there is no such piece
/// or more than one, and where the two faces' surfaces are not of other analytic kinds
/// ([`other_kinds`]): the pin takes only such a pair for a tangent patch.
fn partner(
    ops: Operands<'_>,
    m: &Imprint,
    cls: &Classes,
    side: Side,
    (f, of): (FaceId, FaceId),
    g: FaceId,
) -> Result<Option<FaceId>, BooleanError> {
    let (Some(mine), Some(theirs)) = (ops.of(side).face(of), ops.of(side.other()).face(g)) else {
        return Err(defect());
    };
    if !other_kinds(mine.surface(), theirs.surface()) {
        return Ok(None);
    }
    let face = m.draft.face(f).ok_or_else(defect)?;
    let mut partners = BTreeSet::new();
    for u in face.uses() {
        let edge = m.draft.edge(u.record().edge).ok_or_else(defect)?;
        for fin in edge.fins() {
            let p = fin.face;
            if cls.owner.get(&p) == Some(&(side.other(), g))
                && !matches!(cls.class.get(&p), Some(Class::On { .. }))
            {
                partners.insert(p);
            }
        }
    }
    Ok(match partners.into_iter().collect::<Vec<_>>()[..] {
        [p] => Some(p),
        _ => None,
    })
}

/// Whether two surfaces are of other analytic kinds, which coincide only over a patch where
/// they stay within coincidence: plane, cylinder or cone, sphere or torus (the two a torus with
/// no hole joins), each its own; a NURBS or procedural surface is of no kind. The pin's
/// `Surface::is_other_analytic_kind`.
pub(crate) fn other_kinds(s: &Surface, t: &Surface) -> bool {
    let rank = |s: &Surface| match s {
        Surface::Plane(_) => Some(0_u8),
        Surface::Cylinder(_) | Surface::Cone(_) => Some(1),
        Surface::Sphere(_) | Surface::Torus(_) => Some(2),
        _ => None,
    };
    rank(s).zip(rank(t)).is_some_and(|(a, b)| a != b)
}

/// A piece of a closed crevice's roof: its opened pair, itself, its side and an upper bound on
/// its area.
type RoofPiece = ([FaceId; 2], FaceId, Side, f64);

/// The pieces of a union's closed crevice roof (PF2995's tilt band, the 12-12 ruling: the
/// roof goes with the closed crevice), each with its opened pair, its side and an upper bound
/// on its area ([`crate::removed::area_over`] its uv box), removed from `m`'s draft. Decided from topology,
/// never a width (an edge of one operand is matched with its twin by proof, [`one_place`]): for each pair stage 4 opened, its walls between the mouth's lines are the
/// pair's pieces the selection dropped as lying on each other ([`Class::On`]); the crevice's
/// vertices are theirs. A kept face every edge of which runs between crevice vertices where
/// the operands meet (pieces of both bound it), and is an edge of a wall or of another such
/// face, lies inside the closed crevice: a
/// face of a third operand face across it (a block's bottom between two tilted pins, from a
/// mouth's foot to the touch), or a sliver of a wall between a section and the other wall's
/// rim, which together bound nothing but the void the closing fills. Any edge elsewhere keeps
/// the piece, and with it every piece it alone joins to the walls.
// perf: one pass over the kept faces per opened pair, only in a union that opened one.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn crevice_roof(
    ops: Operands<'_>,
    m: &mut Imprint,
    cls: &Classes,
    kept: &BTreeMap<FaceId, Kept>,
    ff: &FaceFace,
    face_edges: &BTreeMap<FaceId, Vec<EdgeId>>,
    edge_faces: &BTreeMap<EdgeId, Vec<(Side, FaceId)>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RoofPiece>, BooleanError> {
    // An edge where the operands meet: pieces of both bound it.
    let met = |e: EdgeId| {
        edge_faces
            .get(&e)
            .is_some_and(|fs| Side::BOTH.iter().all(|&s| fs.iter().any(|x| x.0 == s)))
    };
    let mut out = Vec::new();
    for &pair in &ff.opened {
        let on_pair = |side: Side, of: FaceId| match side {
            Side::A => of == pair[0],
            Side::B => of == pair[1],
        };
        // The walls: the pair's pieces dropped as one place.
        let walls: Vec<FaceId> = cls
            .owner
            .iter()
            .filter(|&(f, &(side, of))| {
                on_pair(side, of)
                    && !kept.contains_key(f)
                    && matches!(cls.class.get(f), Some(Class::On { .. }))
            })
            .map(|(&f, _)| f)
            .collect();
        let wall_edges: BTreeSet<EdgeId> = walls
            .iter()
            .flat_map(|f| face_edges.get(f).into_iter().flatten().copied())
            .collect();
        if wall_edges.is_empty() {
            continue;
        }
        let ends = |e: EdgeId| m.draft.edge(e).map(|v| v.geometry().ends);
        let crevice: BTreeSet<VertexId> = wall_edges
            .iter()
            .filter_map(|&e| ends(e))
            .flatten()
            .collect();
        // Both ends at crevice vertices.
        let inside = |e: EdgeId| ends(e).is_some_and(|v| v.iter().all(|x| crevice.contains(x)));
        // A mouth's closing arc is one place with its lying twin (the stage dropped the arc's
        // piece on the other face for it, `faceface::closing_twins`): an edge between the same
        // two crevice vertices as an edge where the operands meet, and proved one place with
        // it both ways, is met through that twin. The ends alone do not say it: the rest
        // of the arc's own rim runs between the same two vertices, round a bore the crevice
        // only touches.
        let sorted = |e: EdgeId| ends(e).map(|[a, b]| if a <= b { [a, b] } else { [b, a] });
        let mut meeting: BTreeMap<[VertexId; 2], Vec<EdgeId>> = BTreeMap::new();
        for &t in edge_faces.keys().filter(|&&t| met(t) && inside(t)) {
            if let Some(v) = sorted(t) {
                meeting.entry(v).or_default().push(t);
            }
        }
        let mut twinned: BTreeSet<EdgeId> = BTreeSet::new();
        // perf: two curve proofs per edge of one operand beside a meeting edge on its ends.
        for &e in edge_faces.keys().filter(|&&e| !met(e) && inside(e)) {
            for &t in sorted(e)
                .and_then(|v| meeting.get(&v))
                .into_iter()
                .flatten()
            {
                if one_place(ops, &m.draft, e, t, budget, stop)? {
                    twinned.insert(e);
                    break;
                }
            }
        }
        let met_through = |e: EdgeId| met(e) || twinned.contains(&e);
        let mut roof: BTreeSet<FaceId> = kept
            .keys()
            .copied()
            .filter(|f| {
                face_edges.get(f).is_some_and(|es| {
                    !es.is_empty() && es.iter().all(|&e| met_through(e) && inside(e))
                })
            })
            .collect();
        // Each face keeps its place only while every edge of it is a wall's or another's.
        loop {
            let held = |f: &FaceId, roof: &BTreeSet<FaceId>| {
                face_edges.get(f).is_some_and(|es| {
                    es.iter().all(|e| {
                        wall_edges.contains(e)
                            || roof
                                .iter()
                                .any(|g| g != f && face_edges.get(g).is_some_and(|x| x.contains(e)))
                    })
                })
            };
            let next: BTreeSet<FaceId> = roof.iter().copied().filter(|f| held(f, &roof)).collect();
            if next.len() == roof.len() {
                break;
            }
            roof = next;
        }
        for f in roof {
            let Some(&(side, _)) = cls.owner.get(&f) else {
                continue;
            };
            let area = m.draft.face(f).map_or(f64::INFINITY, |face| {
                face.uv_cover().map_or(f64::INFINITY, |b| {
                    crate::removed::area_over(face.surface(), b)
                })
            });
            m.draft.remove_face(f);
            out.push((pair, f, side, area));
        }
    }
    Ok(out)
}

/// Whether the draft edges `e` and `t`, which have the same two end vertices, are proved one
/// place, each near the other ([`one_run`]).
fn one_place(
    ops: Operands<'_>,
    draft: &Draft,
    e: EdgeId,
    t: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(e_view), Some(t_view)) = (draft.edge(e), draft.edge(t)) else {
        return Ok(false);
    };
    let (ge, gt) = (e_view.geometry(), t_view.geometry());
    let (
        EdgeShape::Curve { curve, interval },
        EdgeShape::Curve {
            curve: other,
            interval: over,
        },
    ) = (&ge.shape, &gt.shape)
    else {
        return Ok(false);
    };
    let ends: Vec<(Point3, f64)> = ge
        .ends
        .iter()
        .filter_map(|&v| draft.vertex(v))
        .map(|v| {
            let held = recorded(v.accuracy()).map_or(0.0, |a| a.length().mm());
            (v.point(), held)
        })
        .collect();
    one_run(
        ops,
        [
            (curve, interval, recorded(ge.accuracy.as_deref())),
            (other, over, recorded(gt.accuracy.as_deref())),
        ],
        &ends,
        budget,
        stop,
    )
    .map_err(|err| crate::faceface::curve_failed(err, e, Side::A))
}

/// Where a recorded removal lies, for a shortened edge's piece to be held by it (PF3794): a
/// ball (a point and a radius), or the pieces the record names, each by its box.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Place {
    /// Every place within the radius of the point.
    Ball(Point3, f64),
    /// Every place in the boxes of these pieces (read in [`shortened_piece_boxes`]).
    Pieces(Vec<FaceId>),
}

impl Place {
    /// Whether the place stands within `reach` of `at`; a piece with no box read is never.
    pub(crate) fn within(
        &self,
        at: Point3,
        reach: f64,
        boxes: &BTreeMap<FaceId, Extent3d>,
    ) -> bool {
        match self {
            Self::Ball(p, r) => p.distance(at) <= r + reach,
            Self::Pieces(pieces) => Extent3d::from_point(at).is_some_and(|at| {
                pieces
                    .iter()
                    .filter_map(|p| boxes.get(p))
                    .any(|b| b.min_distance(&at) <= reach)
            }),
        }
    }
}

/// What the records and warnings above a strip's lump say already, each read once (PF9846): the
/// pieces a record names, with its pair of faces, and the removals said of each entity.
///
/// A record covers what goes with the dropped copy of a strip where it is on the strip's pair and
/// names that piece, and so is of all it held. One at one place of the pair ([`Place::Ball`]: a
/// weld's, a dip's) or on other pieces of it is of another lump.
///
/// Each entry and each question is charged, and the stop asked, before it is read.
#[derive(Debug, Default)]
pub(crate) struct Told {
    pieces: BTreeSet<([FaceId; 2], FaceId)>,
    removals: BTreeSet<(Entity, Removal)>,
}

impl Told {
    pub(crate) fn read(
        recorded: &[([FaceId; 2], Place)],
        warnings: &[Warning],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let mut told = Self::default();
        for (pair, place) in recorded {
            step(budget, stop)?;
            let Place::Pieces(named) = place else {
                continue;
            };
            for &p in named {
                step(budget, stop)?;
                told.pieces.insert((*pair, p));
            }
        }
        for w in warnings {
            step(budget, stop)?;
            if let WarningKind::FeatureRemoved { how } = w.kind {
                told.removals.insert((w.entity, how));
            }
        }
        Ok(told)
    }

    /// Whether a record on the pair `faces` names the dropped piece `goes`.
    pub(crate) fn covers(
        &self,
        faces: [FaceId; 2],
        goes: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        step(budget, stop)?;
        Ok(self.pieces.contains(&(faces, goes)))
    }

    /// Says after `warnings` that `piece` went, `how`, unless that is said already.
    pub(crate) fn say(
        &mut self,
        warnings: &mut Vec<Warning>,
        piece: FaceId,
        how: Removal,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        step(budget, stop)?;
        let entity = Entity::Face(piece);
        if self.removals.insert((entity, how)) {
            warnings.push(Warning {
                entity,
                kind: WarningKind::FeatureRemoved { how },
            });
        }
        Ok(())
    }
}

/// Whether a record above already holds the piece `short` removed (PF3679, PF3794): a
/// touch's sliver along the same edge, or a removal recorded on a pair of one of the edge's
/// `faces` and a face the crossings lie on, either standing within the piece's reach of
/// [`crate::points::Shortened::at`]. A record on the same pair elsewhere is another removal,
/// whose bound does not cover this piece: the piece is recorded too (a second record of one
/// removal only widens the bound, the safe side).
pub(crate) fn shortened_held(
    short: &crate::points::Shortened,
    faces: &[FaceId],
    touched: &[((Side, EdgeId), Place)],
    recorded: &[([FaceId; 2], Place)],
    boxes: &BTreeMap<FaceId, Extent3d>,
) -> bool {
    let ours = usize::from(short.side == Side::B);
    let near = |place: &Place| place.within(short.at, short.reach, boxes);
    touched
        .iter()
        .any(|(key, place)| *key == (short.side, short.edge) && near(place))
        || recorded.iter().any(|(pair, place)| {
            pair.get(ours).is_some_and(|f| faces.contains(f))
                && pair
                    .get(1 - ours)
                    .is_some_and(|f| short.crossed.contains(f))
                && near(place)
        })
}

/// The box of each piece of a face a shortened edge's record may be held on (PF3794): the
/// edge's faces and the faces its crossings lie on, on their own sides, read before the
/// selection removes any. Empty where nothing was shortened.
// perf: one surface box over each such piece's uv box, only where stage 3 shortened an edge
// (with the reach and kind reads of PF3793, +0.13e6 instructions, +3.4%, on PF3679's repro).
fn shortened_piece_boxes(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &Imprint,
) -> BTreeMap<FaceId, Extent3d> {
    let mut faces: BTreeSet<(Side, FaceId)> = BTreeSet::new();
    for short in &ff.shortened {
        if let Some(e) = ops.of(short.side).edge(short.edge) {
            faces.extend(e.fins().map(|f| (short.side, f.face)));
        }
        faces.extend(short.crossed.iter().map(|&f| (short.side.other(), f)));
    }
    let mut out = BTreeMap::new();
    for key in faces {
        for &p in m.pieces.get(&key).into_iter().flatten() {
            let b = m
                .draft
                .face(p)
                .and_then(|f| f.surface().box_over(f.uv_box()?));
            if let Some(b) = b {
                out.insert(p, b);
            }
        }
    }
    out
}

/// [`build`], a defect as it is.
#[allow(clippy::too_many_arguments)]
#[expect(
    clippy::too_many_lines,
    reason = "one result built: what is removed is read first, then the kept pieces are joined"
)]
fn selected(
    ops: Operands<'_>,
    mut m: Imprint,
    ff: &FaceFace,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    cells: bool,
    across: MergeFaces,
    promotes: bool,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
    trace: &dyn Trace,
) -> Result<Built, BooleanError> {
    let mut kept: BTreeMap<FaceId, Kept> = BTreeMap::new();
    // A lone piece on a face of the other operand goes by its partner's selection, so after
    // it (partners are never lone). Where the other operand has a lone piece of that face
    // lying on the piece's own face, the two are copies of each other, a coincident pair:
    // `a`'s copy goes by the pair's rule ([`Labels::sides`]) and `b`'s goes, as for any
    // coincident pair (PF1156: the screw's inner wall and the block's face
    // touching it each leave a sliver on the other).
    let copied = |f: &FaceId, g: FaceId| {
        cls.owner.get(f).is_some_and(|&(side, of)| {
            cls.lying
                .iter()
                .any(|(h, &k)| k == of && cls.owner.get(h) == Some(&(side.other(), g)))
        })
    };
    let lone = |f: &FaceId| cls.lying.get(f).is_some_and(|&g| !copied(f, g));
    // Each one's partner, read before the selection removes the pieces it drops.
    let mut partners: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for (&f, &g) in &cls.lying {
        let Some(&(side, of)) = cls.owner.get(&f) else {
            continue;
        };
        if lone(&f)
            && let Some(p) = partner(ops, &m, cls, side, (f, of), g)?
        {
            partners.insert(f, p);
        }
    }
    // PF4210: an operand's corner wedge under the resolution lying on the other's face is
    // gone from it ([`wedge`]): its walls and lenses leave, the other's pieces in its place
    // are out of it.
    let wedges = wedge::find(ops, &m, cls, ops.a.resolution().zone().mm());
    // A spur folded at a wedge's end is that wedge's, recorded with it.
    m.spurs.retain(|(ends, _, _)| !wedges.ends.contains(ends));
    // PF6815: the films between matched pieces of two nets read as one place, proved piece
    // against piece before the selection removes any.
    let nets = crate::film::net_films(ops, ff, &m, cls, rule, labels, budget, stop)?;
    // PF2783: each lone piece lying on a face of the other side, and each strip, read before
    // the selection removes it: where it is a side of a film, its vertices and its area.
    // A strip's pair of pieces ([`Classes::strips`]) is asked the same way, at `a`'s piece.
    let strips = cls.strips.iter().filter_map(|&[pa, pb]| {
        let &(_, g) = cls.owner.get(&pb)?;
        Some((pa, g))
    });
    let mut lone_pieces = Vec::new();
    for (f, g) in cls.lying.iter().map(|(&f, &g)| (f, g)).chain(strips) {
        // A wedge's wall is no film's side: the wedge is recorded on its own.
        if wedges.gone.contains(&f) || wedges.out.contains_key(&f) {
            continue;
        }
        let (Some(&(side, of)), Some(face)) = (cls.owner.get(&f), m.draft.face(f)) else {
            continue;
        };
        let at = face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .filter_map(scx_brep::Use::start)
            .map(scx_brep::Vertex::point)
            .collect();
        let area = face.uv_cover().map_or(f64::INFINITY, |b| {
            crate::removed::area_over(face.surface(), b)
        });
        let faces = match side {
            Side::A => [of, g],
            Side::B => [g, of],
        };
        lone_pieces.push(crate::removed::Lone {
            faces,
            of_a: side == Side::A,
            at,
            area,
        });
    }
    // PF2819: each lens at a touch or tangent line the selection leaves out, with the pieces
    // of its two faces whose uv boxes hold the contact (every piece of a face where none
    // does), read before the selection removes them.
    let mut lenses: Vec<(crate::removed::Lens, Vec<FaceId>)> = Vec::new();
    for lens in crate::removed::lenses(ops, ff, rule, labels, budget, stop)? {
        let mut named = Vec::new();
        for ((side, of), uv) in [Side::A, Side::B].into_iter().zip(lens.faces).zip(lens.uv) {
            named.extend(m.holding(side, of, &[uv]));
        }
        lenses.push((lens, named));
    }
    // PF3279: each crossing stage 2 read as an end vertex's touch, with the pieces of its
    // edge's faces whose uv boxes hold it (every piece of those faces where none does), read
    // before the selection removes them, and a proved bound on the sliver's area: it lies on
    // those faces, so their areas over their uv boxes bound it (rod-review-4 item 2, the
    // coordinator's 12-12 "PF3279 sliver record" ruling), each box cut into cells
    // ([`crate::removed::area_over_cells`], PF3409: a thread's wall bounded near its own
    // area, not its largest area element times its box).
    // The faces of the edge are tangent to the other face at the corner, so no certified
    // least angle bounds the strip's width there. A face whose area cannot be enclosed claims
    // no record: refused [`BooleanUnsupported::Unbounded`].
    let mut corner_slivers: Vec<(f64, Vec<FaceId>)> = Vec::new();
    // PF3444: a reading whose piece stands within the operands' own accuracies removes
    // nothing, so it is neither recorded nor warned.
    // PF3679: the piece between two crossings of one edge stage 3 made one point
    // ([`crate::points::Shortened`]) is named and recorded the same way (Brett's 12-12
    // sub-resolution ruling: gone, never silently): the strip it bounded lies on the edge's
    // faces. Its pieces are read here, before the selection removes any; it is recorded
    // below, after the others, and only where no other record already holds its place
    // (`shortened_at`).
    // PF6816: crossings read as one end's touch are one removal, naming the pieces that hold
    // any of them ([`crate::points::end_cuts`]).
    // PF8416: but for one a weld or a held neck holds whole ([`crate::loss`]).
    let cuts = crate::loss::unheld_cuts(
        ops,
        crate::points::end_cuts(&ff.vertex_touches),
        [&ff.welds, &ff.held],
    )?;
    let touches = cuts.iter().map(|c| (c.side, c.edge, c.at.as_slice(), None));
    let shortened = ff
        .shortened
        .iter()
        .map(|t| (t.side, t.edge, core::slice::from_ref(&t.at), Some(t)));
    // The edges a touch above records the sliver along, each with the place of every crossing
    // the record covers (the edge from the crossing to the vertex), and the face pairs whose
    // removal is recorded below (each side's operand face) with its place: what a shortened
    // edge's piece may already be recorded by (PF3794: only where that place is within the
    // piece's reach).
    let touched: Vec<((Side, EdgeId), Place)> = cuts
        .iter()
        .flat_map(|c| {
            let v = ops.of(c.side).vertex(c.vertex);
            c.at.iter().map(move |&at| {
                let v = v.map_or(at, scx_brep::Vertex::point);
                let mid = at + (v - at) * 0.5;
                ((c.side, c.edge), Place::Ball(mid, 0.5 * at.distance(v)))
            })
        })
        .collect();
    // PF4210: a wedge's record holds its pairs of faces (`wedge`).
    let mut recorded: Vec<([FaceId; 2], Place)> = wedges
        .pairs
        .iter()
        .map(|(pair, walls)| (*pair, Place::Pieces(walls.clone())))
        .collect();
    // Each piece's box, read before the selection removes any, where a shortened edge's
    // record may be held by a record naming it (PF3794): the pieces of the edge's faces and
    // of the faces its crossings lie on.
    let piece_boxes = shortened_piece_boxes(ops, ff, &m);
    // Each face's bound, read once however many records lie on it.
    let mut face_area: BTreeMap<(Side, FaceId), f64> = BTreeMap::new();
    let mut area_of = |side: Side, of: FaceId, face: &scx_brep::Face| {
        *face_area.entry((side, of)).or_insert_with(|| {
            face.uv_cover().map_or(f64::INFINITY, |b| {
                crate::removed::area_over_cells(face.surface(), b)
            })
        })
    };
    // Each shortened edge, its faces and the pieces named for it.
    let mut shortened_at: Vec<(&crate::points::Shortened, Vec<FaceId>, Vec<FaceId>)> = Vec::new();
    for (side, edge, at, short) in touches.chain(shortened) {
        let mut faces: Vec<FaceId> = ops
            .of(side)
            .edge(edge)
            .map_or_default(|e| e.fins().map(|f| f.face).collect());
        faces.sort_unstable();
        faces.dedup();
        let mut named = Vec::new();
        let mut area = 0.0;
        for &of in &faces {
            let Some(face) = ops.of(side).face(of) else {
                continue;
            };
            if short.is_none() {
                area += area_of(side, of, &face);
            }
            let mut uvs = Vec::with_capacity(at.len());
            for &p in at {
                uvs.push(crate::geom::surface_foot(face, side, p, budget, stop)?.0);
            }
            named.extend(m.holding(side, of, &uvs));
        }
        if let Some(short) = short {
            shortened_at.push((short, faces, named));
            continue;
        }
        if !area.is_finite() {
            return Err(BooleanError::Unsupported(BooleanUnsupported::Unbounded));
        }
        corner_slivers.push((area, named));
    }
    // PF3435: each lens under the resolution a tangent point stood for in stage 4, read as
    // that point: named and recorded as a corner's sliver is, the pieces of the pair's two
    // faces whose uv boxes hold the point (every piece of a face where none does). The vertex made there holds the lens within the
    // point's gap, so its area is at most the disc of that radius.
    // PF3421: a union's touch whose weld's band the faces cannot hold is kept, the neck
    // under the resolution removed ([`crate::weld::Welded::Held`]): named the same way, its
    // band recorded ([`crate::weld::Weld::area`], the bound the weld itself records).
    // PF8416: one neck is one record: a side parted by a seam holds it once for each piece, and
    // the seam's own dip into the other solid there is the same neck ([`crate::loss`]).
    let necks = crate::loss::necks(ops, &ff.held)?;
    let mut dips: Vec<(Vec<[FaceId; 2]>, Point3, f64, f64)> = Vec::new();
    for d in &ff.dips {
        if !crate::loss::dip_held(ops, &necks, d)? {
            let area = core::f64::consts::PI * d.gap * d.gap;
            dips.push((vec![d.faces], d.at, d.gap, area));
        }
    }
    dips.extend(necks.into_iter().map(|n| (n.pairs, n.at, n.radius, n.area)));
    for (pairs, at, gap, area) in dips {
        let mut named = Vec::new();
        let on: BTreeSet<(Side, FaceId)> = pairs
            .iter()
            .flat_map(|&[a, b]| [(Side::A, a), (Side::B, b)])
            .collect();
        for (side, of) in on {
            let Some(face) = ops.of(side).face(of) else {
                continue;
            };
            let (uv, _, _) = crate::geom::surface_foot(face, side, at, budget, stop)?;
            named.extend(m.holding(side, of, &[uv]));
        }
        recorded.extend(pairs.into_iter().map(|p| (p, Place::Ball(at, gap))));
        corner_slivers.push((area, named));
    }
    let order = cls.owner.iter().filter(|(f, _)| !lone(f));
    let lone_last = cls.owner.iter().filter(|(f, _)| lone(f));
    // PF11324: each flat strip's film, for either of its pieces with the face across: both lie on
    // the film's two sides, so where either is within a bound of the other's plane the whole film
    // is between two planes that far apart. A wedge 1e-5 across at its open end stands so far off
    // the wall and less off its own leaning side, and is thinner than the resolution.
    // perf: two corner reads per strip of two planes.
    let mut flat_films: BTreeMap<FaceId, (FaceId, f64)> = BTreeMap::new();
    for &[pa, pb] in &cls.strips {
        let [Some(&(_, ga)), Some(&(_, gb))] = [pa, pb].map(|p| cls.owner.get(&p)) else {
            return Err(defect());
        };
        let (Some(sa), Some(sb)) = (ops.a.face(ga), ops.b.face(gb)) else {
            return Err(defect());
        };
        let zone = ops.a.resolution().zone().mm();
        let bound = [(pa, sb.surface()), (pb, sa.surface())]
            .into_iter()
            .filter_map(|(p, to)| {
                let piece = m.draft.face(p)?;
                matches!(piece.surface(), Surface::Plane(_))
                    .then(|| crate::guard::piece_within_plane(to, piece, zone))?
            })
            .reduce(f64::min);
        if let (Some(bound), Surface::Plane(_), Surface::Plane(_)) =
            (bound, sa.surface(), sb.surface())
        {
            flat_films.insert(pa, (gb, bound));
            flat_films.insert(pb, (ga, bound));
        }
    }
    // PF2784: each piece on a face of the other side (a coincident pair's) the selection
    // drops, read before it goes.
    let mut dropped: Vec<crate::guard::Dropped> = Vec::new();
    // PF2786: each piece left out of a wall opened at a pinch, read before it goes. A
    // union's mouth closes a crevice between two solids instead (PF2957).
    let unites = crate::mouth::Pinch::of(rule).is_some_and(crate::mouth::Pinch::unites);
    let mut mouth_pieces: Vec<([FaceId; 2], Side, FaceId, f64)> = Vec::new();
    // Each draft edge's faces, by operand face: a piece on the other side's face shares its
    // edges with that face's pieces (its partner among the pair it is a copy of).
    let mut edge_faces: BTreeMap<EdgeId, Vec<(Side, FaceId)>> = BTreeMap::new();
    for fc in m.draft.faces() {
        if let Some(&owner) = cls.owner.get(&fc.id()) {
            for u in fc.uses() {
                edge_faces.entry(u.record().edge).or_default().push(owner);
            }
        }
    }
    let third_walls = third_walls(ops, &m, cls, budget, stop)?;
    // Each draft face's edges, read before the selection removes any (the crevice roof
    // below reads the walls it dropped).
    let face_edges: BTreeMap<FaceId, Vec<EdgeId>> = if unites && !ff.opened.is_empty() {
        m.draft
            .faces()
            .map(|fc| (fc.id(), fc.uses().map(|u| u.record().edge).collect()))
            .collect()
    } else {
        BTreeMap::new()
    };
    let crevice_ends = crate::mouth::crevice_ends(ff, &m, cls, &face_edges, budget, stop)?;
    // PF3843: an opposite coincident pair whose outlines part across a cap ([`caps`]) is
    // read by its walls' exact sides; where the rule keeps the common part only, the film
    // between them is gone and its caps with it.
    let common_only = !(rule.solid)(Membership::A) && !(rule.solid)(Membership::B);
    let mut exact: BTreeMap<FaceId, Class> = BTreeMap::new();
    let mut gone_caps: BTreeSet<FaceId> = BTreeSet::new();
    for capped in caps::capped(&m, cls, ff) {
        if common_only {
            gone_caps.extend(capped.caps);
            continue;
        }
        for (side, (piece, of), (_, g)) in [
            (Side::A, capped.walls[0], capped.walls[1]),
            (Side::B, capped.walls[1], capped.walls[0]),
        ] {
            let q = crate::classify::inside(ops, &m, side, piece)?;
            if let Some(c) = crate::classify::exact_side(ops, side, q, of, g, budget, stop)? {
                exact.insert(piece, c);
            }
        }
    }
    // PF3843: a coincident pair of one piece a side whose outlines part past the zone (a
    // cone and one a hair taller to its apex): the copy the selection drops takes its reach
    // past the other with it, recorded below.
    let parted = caps::parted_copies(&m, cls, ff, ops.a.resolution().zone().mm());
    // PF3958: the copy of each strip that stands for it, where the cells beside it differ in
    // kind: the one whose face goes on past the strip, of either operand
    // ([`crate::removed::strip_copies`]).
    let strip_copies =
        crate::removed::strip_copies(ops, &m.draft, cls, &m.pieces, rule, labels, budget, stop)?;
    let contrary = crate::removed::contrary_parts(ops, &m.draft, cls, rule, labels, budget, stop)?;
    // `b`'s pieces standing for a strip, each with `a`'s piece and whether `b`'s normal is with
    // `a`'s; `a`'s pieces they stand for go as `b`'s copy of a coincident pair does.
    // PF5236: likewise `b`'s copy of a parted pair where it, not `a`'s, bounds the exact
    // result ([`caps::Copies::b_stands`]); both copies face the same way.
    let solid_alone = [Membership::A, Membership::B].map(|x| (rule.solid)(x));
    let mut parted_b: Vec<(FaceId, FaceId, FaceId)> = parted
        .iter()
        .filter_map(|c| c.b_stands(solid_alone))
        .collect();
    // PF8764: and `b`'s copy of a shared wall whose corner with the wall beside it is `b`'s.
    if common_only {
        for one in caps::corner_copies(&m, ff) {
            if parted_b.iter().all(|p| p.0 != one.0) {
                parted_b.push(one);
            }
        }
    }
    let b_stands: BTreeMap<FaceId, (FaceId, bool)> = strip_copies
        .iter()
        .filter(|c| c.b_stands)
        .map(|c| (c.pieces[1], (c.pieces[0], c.with)))
        .chain(parted_b.iter().map(|&(pb, pa, _)| (pb, (pa, true))))
        .collect();
    let a_gives: BTreeSet<FaceId> = b_stands.values().map(|&(pa, _)| pa).collect();
    // PF6526: the pieces at the operands' own walls, between two solid regions of one.
    let partitions = partition::walls(ops, cls, rule, labels, lone)?;
    for (&f, &(side, of)) in order.chain(lone_last) {
        if wedges.gone.contains(&f) {
            m.draft.remove_face(f);
            continue;
        }
        let out_of_wedge = wedges.out.get(&f).copied();
        let c = match (out_of_wedge, exact.get(&f)) {
            (Some(c), _) | (None, Some(&c)) => c,
            (None, None) => cls.class.get(&f).copied().ok_or_else(defect)?,
        };
        // A sheet's piece (PF2252): no material side to add the tool on; kept by the cell
        // it lies in.
        if let Some((cell, own)) = labels.sheet_cell(ops, side, of, c)? {
            match cells::keeps_sheet(rule, cell, own) {
                Some(p) => {
                    kept.insert(
                        f,
                        Kept {
                            side,
                            of,
                            back: p.back,
                            both: p.both,
                            cells: [cell, cell],
                        },
                    );
                }
                None => {
                    m.draft.remove_face(f);
                }
            }
            continue;
        }
        let place = partitions.get(&f).copied();
        match place {
            Some(partition::Place::Stays(cell)) => {
                kept.insert(
                    f,
                    Kept {
                        side,
                        of,
                        back: false,
                        both: Some((rule.solid)(cell)),
                        cells: [cell, cell],
                    },
                );
                continue;
            }
            Some(partition::Place::Goes) => {
                m.draft.remove_face(f);
                continue;
            }
            Some(partition::Place::Between(_)) | None => {}
        }
        let back = material_back(ops.of(side), of)?;
        let sides = match (cls.lying.get(&f).filter(|_| out_of_wedge.is_none()), c) {
            (Some(&g), Class::On { same }) if side == Side::B => match partners.get(&f) {
                Some(p) => {
                    let partner = Partner {
                        cells: labels.face_cells(ops.a, g)?,
                        back: material_back(ops.a, g)?,
                        kept: kept.contains_key(p),
                    };
                    labels.kept_patch(rule, partner, same, back)
                }
                None => None,
            },
            (Some(_), Class::On { same }) => match partners.get(&f) {
                Some(p) => labels.kept_patch_of_a(
                    rule,
                    labels.face_cells(ops.a, of)?,
                    kept.contains_key(p),
                    same,
                    back,
                ),
                None => labels.sides(ops, side, of, c, back)?,
            },
            _ => labels.sides(ops, side, of, c, back)?,
        };
        let sides = match place {
            Some(partition::Place::Between(cells)) => Some(cells),
            _ => sides,
        };
        // PF3958: a strip's copy of `b` standing for it takes `a`'s piece's cells.
        let sides = if a_gives.contains(&f) {
            None
        } else if let Some(&(pa, with)) = b_stands.get(&f) {
            let &(_, fa) = cls.owner.get(&pa).ok_or_else(defect)?;
            let ca = cls.class.get(&pa).copied().ok_or_else(defect)?;
            labels
                .sides(ops, Side::A, fa, ca, material_back(ops.a, fa)?)?
                .map(|[front, back]| if with { [front, back] } else { [back, front] })
        } else {
            sides
        };
        let picked = sides
            .filter(|_| !gone_caps.contains(&f))
            .and_then(|sides| Some((sides, pick(rule, sides, back)?)));
        if let Some((sides, p)) = picked {
            kept.insert(
                f,
                Kept {
                    side,
                    of,
                    back: p.back,
                    both: p.both,
                    cells: sides,
                },
            );
        } else {
            // PF3189: a piece of a wall opened at a pinch is dropped as a coincident pair's
            // is, whether stage 5 read it as lying on the other face or not: a hole tilted a
            // hair into a wall's side passes the plane, so the piece between its mouth's
            // lines is not `On`, and the split the opening made went unseen.
            let mouth = crate::mouth::opened_piece(ops, ff, &m, side, of, f);
            let solid = match (c, sides) {
                (Class::On { .. }, Some(sides)) => Some((rule.solid)(sides[0])),
                _ => mouth.filter(|_| !unites).map(|_| false),
            };
            if let Some(solid) = solid {
                let edges: Vec<EdgeId> = m
                    .draft
                    .face(f)
                    .map_or_default(|fc| fc.uses().map(|u| u.record().edge).collect());
                let across: BTreeSet<FaceId> = edges
                    .iter()
                    .flat_map(|e| edge_faces.get(e).into_iter().flatten())
                    .filter(|&&(s, _)| s != side)
                    .map(|&(_, g)| g)
                    .collect();
                // perf: one corner read per face across a dropped piece (its edges' ends;
                // thin-review-2: a lump or body removed whole needs its offset proved).
                let zone = ops.a.resolution().zone().mm();
                let mut off: BTreeMap<FaceId, f64> = BTreeMap::new();
                if let Some(piece) = m.draft.face(f) {
                    for &g in &across {
                        let Some(face) = ops.of(side.other()).face(g) else {
                            continue;
                        };
                        if let Some(bound) =
                            crate::guard::piece_within_plane(face.surface(), piece, zone)
                        {
                            off.insert(g, bound);
                            continue;
                        }
                        if let Some(&(_, bound)) = (flat_films.get(&f)).filter(|b| b.0 == g) {
                            off.insert(g, bound);
                            continue;
                        }
                        // perf: one more corner read, for a flat piece across a cylinder.
                        if let Some(bound) =
                            crate::guard::flat_within_wall(face.surface(), piece, zone)
                        {
                            off.insert(g, bound);
                            continue;
                        }
                        if let Some(bound) = nets.of_piece(side, f, g).filter(|&b| b < zone) {
                            off.insert(g, bound);
                            continue;
                        }
                        // PF6749: a bent piece's strip with a plane, or the plane's with it, by the
                        // bound the pair was read as one place by, which holds from either
                        // ([`crate::classify::Classes::strip_gaps`]): a net dipping 5e-6
                        // into a block's top, intersected, is gone as the cylinder is.
                        let bent = |s: &Surface| {
                            !matches!(
                                s,
                                Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
                            )
                        };
                        if (bent(face.surface()) || bent(piece.surface()))
                            && let Some((_, &gap)) = cls.strip_gaps.iter().find(|(pair, _)| {
                                pair.contains(&f)
                                    && pair
                                        .iter()
                                        .any(|q| cls.owner.get(q) == Some(&(side.other(), g)))
                            })
                            && gap < zone
                        {
                            off.insert(g, gap);
                            continue;
                        }
                        // PF3987: a procedural piece or face across, by the certified sheet
                        // bound: the lens strips of a thread turned 1e-9 into a rod, dropped
                        // as a pair, within 2.8e-6 of the other's face.
                        // perf: one foot and a jet read per dropped piece with a procedural
                        // face or piece across that the planes' bound does not prove.
                        let far = crate::classify::sheet_far(
                            piece,
                            face,
                            side.other(),
                            zone,
                            budget,
                            stop,
                        )?;
                        if let Some(bound) = far.filter(|&b| b < zone) {
                            off.insert(g, bound);
                        }
                    }
                }
                // perf: one more boundary walk per planar face across a dropped piece, for
                // its heights on one side (read only where a sheet is not proved otherwise).
                let heights = m.draft.face(f).map_or_default(|piece| {
                    across
                        .iter()
                        .filter_map(|&g| {
                            let face = ops.of(side.other()).face(g)?;
                            Some((g, crate::guard::piece_heights(face.surface(), piece)?))
                        })
                        .collect()
                });
                dropped.push(crate::guard::Dropped {
                    side,
                    of,
                    across,
                    solid,
                    edges,
                    off,
                    film: nets.own(side, f),
                    heights,
                });
            }
            if let Some((pair, area)) = mouth {
                mouth_pieces.push((pair, side, f, area));
            }
            m.draft.remove_face(f);
        }
    }
    if let Some(wall) = pinched(&third_walls, &kept, budget, stop)? {
        return Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution { faces: wall.faces },
        ));
    }
    if unites {
        for (pair, f, side, area) in crevice_roof(
            ops,
            &mut m,
            cls,
            &kept,
            ff,
            &face_edges,
            &edge_faces,
            budget,
            stop,
        )? {
            kept.remove(&f);
            mouth_pieces.push((pair, side, f, area));
        }
    }
    // PF2783: a coincident pair's film that the selection leaves out (a wall between two
    // voids opened, a gap between two solids closed), where no piece of the pair on either
    // face is kept: each piece left out is named, and the result records the film's area
    // and its bound on the volume.
    let mut warnings: Vec<Warning> = wedges.warnings;
    for r in wedges.removed {
        m.draft.note_removed(r);
    }
    for copies in &parted {
        if let Some((piece, how, areas)) = copies.removed(|p| kept.contains_key(&p), solid_alone) {
            warnings.push(Warning {
                entity: Entity::Face(piece),
                kind: WarningKind::FeatureRemoved { how },
            });
            lump_volume(ops, copies.faces(), areas, ops.a.resolution().zone().mm()).note(
                &mut m.draft,
                how,
                areas.iter().sum(),
            );
        }
    }
    let zone = ops.a.resolution().zone().mm();
    let (left_out, dents) =
        crate::removed::films(ops, ff, &lone_pieces, rule, labels, budget, stop)?;
    // The pairs whose film is recorded here: a wall opened at a pinch of the same pair is
    // that film (below).
    let mut filmed: BTreeSet<[FaceId; 2]> = BTreeSet::new();
    // PF6749: how far the strips of each pair of faces stand apart at most: a strip is one place
    // within the coincidence, past the zone where a face's own accuracy widens that.
    let mut strip_depth: BTreeMap<[FaceId; 2], f64> = BTreeMap::new();
    for pieces in &cls.strips {
        let [Some(&(_, fa)), Some(&(_, fb))] = pieces.map(|p| cls.owner.get(&p)) else {
            return Err(defect());
        };
        let gap = *cls.strip_gaps.get(pieces).ok_or_else(defect)?;
        let most = strip_depth.entry([fa, fb]).or_insert(gap);
        *most = most.max(gap);
    }
    for film in &left_out {
        let on: Vec<FaceId> = [(Side::A, film.faces[0]), (Side::B, film.faces[1])]
            .iter()
            .flat_map(|key| m.pieces.get(key).into_iter().flatten().copied())
            .filter(|p| matches!(cls.class.get(p), Some(Class::On { .. })))
            .collect();
        if on.is_empty() || on.iter().any(|p| kept.contains_key(p)) {
            continue;
        }
        recorded.push((film.faces, Place::Pieces(on.clone())));
        warnings.extend(on.into_iter().map(|p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved { how: film.how },
        }));
        // The strips' own gap where a face's accuracy widens it past what the film is read to
        // (PF6749).
        let gap = strip_depth.get(&film.faces).copied().unwrap_or(0.0);
        film.volume
            .at_least(film.area * gap)
            .note(&mut m.draft, film.how, film.area);
        filmed.insert(film.faces);
    }
    // PF3875 (the 12-12 sub-resolution rule: a dent thinner than the resolution is gone, named
    // and recorded): a pair whose surfaces cross under its patch, read as one place, with the
    // result's face on one operand's and the exact solid bounded by the other's where the
    // cells beside the lump differ in kind (a cap dipping a hair under a face, subtracted
    // from it or from a pin). The operand's pieces on the pair the build drops are named and
    // the result records them, as a film's (closed: the void the lump would make is filled);
    // an operand with a piece kept bounds the result there, so nothing is left out.
    for dent in &dents {
        for (i, side) in dent.owner.iter().enumerate() {
            let Some(side) = *side else {
                continue;
            };
            let face = match side {
                Side::A => dent.faces[0],
                Side::B => dent.faces[1],
            };
            let on: Vec<FaceId> = m
                .pieces
                .get(&(side, face))
                .into_iter()
                .flatten()
                .copied()
                .filter(|p| matches!(cls.class.get(p), Some(Class::On { .. })))
                .collect();
            if on.is_empty() || on.iter().any(|p| kept.contains_key(p)) {
                continue;
            }
            // The lump on this side of the crossing is no thicker than the resolution (else
            // it is no film of the pair). Two round walls are one place over all they share, and
            // what goes between them is said however far their faces were read as one.
            let toward = dent.normal.map(|n| if i == 0 { n } else { -n });
            let other = match side {
                Side::A => dent.faces[1],
                Side::B => dent.faces[0],
            };
            let by_piece = on
                .iter()
                .all(|&p| nets.of_piece(side, p, other).is_some_and(|b| b < zone));
            if !dent.rods && !by_piece && crate::guard::pair_depth(ops, dent.faces, toward) >= zone
            {
                continue;
            }
            let named = |p: &FaceId| warnings.iter().any(|w| w.entity == Entity::Face(*p));
            let fresh: Vec<FaceId> = on.iter().copied().filter(|p| !named(p)).collect();
            if fresh.is_empty() {
                continue;
            }
            recorded.push((dent.faces, Place::Pieces(on)));
            warnings.extend(fresh.into_iter().map(|p| Warning {
                entity: Entity::Face(p),
                kind: WarningKind::FeatureRemoved {
                    how: Removal::Closed,
                },
            }));
            dent.volume.note(&mut m.draft, Removal::Closed, dent.area);
        }
    }
    // PF2786: each wall opened at a pinch ([`crate::mouth`]): the plane's pieces between its
    // mouth's edges the selection leaves out are named, and the result records their area
    // and its bound on the volume, as a film's. A union's mouth closes a crevice between two
    // solids instead (PF2957), recorded as closed.
    let how = if unites {
        Removal::Closed
    } else {
        Removal::Opened
    };
    // The most a pair's faces part where they are read as one place: what a mouth or a traced
    // strip between them is thick.
    let reach = |[fa, fb]: [FaceId; 2]| {
        let pair = ops.a.face(fa).zip(ops.b.face(fb));
        pair.map_or(f64::INFINITY, |(a, b)| crate::footprint::reach(ops, [a, b]))
    };
    for pair in &ff.opened {
        let pieces: Vec<&([FaceId; 2], Side, FaceId, f64)> =
            mouth_pieces.iter().filter(|x| x.0 == *pair).collect();
        // A pair whose film is recorded is recorded once. A film names every piece of its
        // faces that lies on the other side, so a face in two opened pairs (a middle pin's
        // wall closing the crevices to the pins either side in one step) has the second
        // crevice's pieces named by the first's film, though that film's area is its own
        // pair's: the second pair still records its pieces (crevice-review-3 FIX 2).
        if pieces.is_empty() || filmed.contains(pair) {
            continue;
        }
        let named = |p: FaceId| warnings.iter().any(|w| w.entity == Entity::Face(p));
        let fresh: Vec<FaceId> = pieces.iter().map(|x| x.2).filter(|&p| !named(p)).collect();
        // Each piece's area is of its own side's face.
        let on = |side| pieces.iter().filter(|x| x.1 == side).map(|x| x.3).sum();
        let areas: [f64; 2] = [on(Side::A), on(Side::B)];
        warnings.extend(fresh.into_iter().map(|p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved { how },
        }));
        // The walls its lines end at may lean (PF7598).
        lump_volume(ops, *pair, areas, reach(*pair)).note(&mut m.draft, how, areas.iter().sum());
        recorded.push((*pair, Place::Pieces(pieces.iter().map(|x| x.2).collect())));
    }
    // PF3631: a union whose crossing line, read whole across a lying hole's crossings, had a
    // piece across them dropped ([`FaceFace::dropped_across`]) is right only where the pair's
    // film is closed over the dropped stretch and recorded (a cap tilted 1.42e-4 over a hole
    // under its middle: the gap closed, 3.0e-8 within its bound 3.3e-7). With no film of the
    // pair recorded, the stretch on both faces went with the hole's and the lump below the
    // crossing was counted inverted (1e-12 to 3e-8 off, nothing recorded): refused.
    if unites
        && let Some(pair) = ff
            .dropped_across
            .iter()
            .find(|p| !filmed.contains(*p) && !ff.opened.contains(*p))
    {
        return Err(BooleanError::Unsupported(BooleanUnsupported::NonManifold {
            at: Entity::Face(pair[0]),
        }));
    }
    // A solid kept elsewhere is bounded by a kept face that lies within coincidence of no
    // face of the other side: a face of a coincident pair may itself bound only the sliver
    // (`PF1647`; blocks a hair apart, whose difference is slabs alone).
    let near = crate::guard::near_faces(ff);
    let solid_cell = |m: Membership| {
        kept.values()
            .filter(|k| !near.contains(&(k.side, k.of)))
            .any(|k| {
                let [front, back] = k.solid();
                (front && k.cells[0] == m) || (back && k.cells[1] == m)
            })
    };
    let mut thin = crate::guard::thin_at_contacts(
        ops,
        ff,
        rule,
        labels,
        &solid_cell,
        &cls.strip_edges,
        &nets,
        budget,
        stop,
    )?;
    // What the build drops between coincident pairs, with the kept faces along each sheet's
    // outline, held to the result's connectivity once it is built (PF2784): the films read
    // above, and the walls opened and gaps closed PF2783 read on coincident pairs and on
    // strips (PF2751's pairs of pieces read as one place; `PF2748`: a slot under a top
    // tilted a hair under the plate's, read as a strip, split the plate). A lone piece's film
    // is held only against a lump or shell removed whole (`PF2867`: holding it against a
    // split refuses the pin's grooved-target wedge cuts, whose kept groove sliver lies on the
    // wedge's plane).
    let mut held: BTreeSet<[FaceId; 2]> = ff.coincident.iter().map(|c| c.faces).collect();
    held.extend(
        cls.strips
            .iter()
            .filter_map(|&[pa, pb]| Some([cls.owner.get(&pa)?.1, cls.owner.get(&pb)?.1])),
    );
    // PF3189: a wall opened at a pinch is held to the result's connectivity as a coincident
    // pair's is, never as a lone piece's: its mouth was cut because the wall lies within the
    // zone, and an opening that leaves two solids sharing nothing is a body split (Brett's
    // sub-resolution ruling (c)), as the untilted touch's is. A hole tilted a hair away from
    // a wall's side lies on it as a lone piece would, and was held only against a lump
    // removed whole. (A union's mouth closes a crevice, held as before.)
    if !unites {
        held.extend(ff.opened.iter().copied());
        thin.walls.extend(ff.opened.iter().copied());
    }
    // PF2867: a lone piece's film is held too, but only against a lump or shell it removes
    // whole ([`crate::guard::Sheet::lone`]).
    for film in &left_out {
        if !held.contains(&film.faces) {
            thin.lone.insert(film.faces);
        }
        let wall = match film.how {
            Removal::Opened => true,
            Removal::Closed => false,
            _ => continue,
        };
        if wall {
            thin.walls.insert(film.faces);
        } else {
            thin.gaps.insert(film.faces);
        }
        // The side its film lies on, where on one only (PF3261, PF3262).
        if let Some(t) = film.toward {
            thin.toward.insert((film.faces, wall), t);
        }
    }
    // PF2785: each weld's kept pieces, held to one solid once built.
    let welds: Vec<(Vec<FaceId>, [FaceId; 2])> = ff
        .welds
        .iter()
        .map(|w| {
            let pieces = kept
                .iter()
                .filter(|(_, k)| {
                    w.pairs().any(|p| {
                        (k.side, k.of) == (Side::A, p[0]) || (k.side, k.of) == (Side::B, p[1])
                    })
                })
                .map(|(&p, _)| p)
                .collect();
            (pieces, w.faces)
        })
        .collect();
    // PF2785 with PF2819 plan A (the 12-10 sub-resolution ruling (d)): each weld closes the
    // crevice round its neck, a void between the two solids under the resolution. Its kept
    // pieces are named and the result records the band's area with the bound area x zone,
    // as a lens left out at a touch. A weld that does not hold refuses below.
    for (w, (pieces, _)) in ff.welds.iter().zip(&welds) {
        warnings.extend(pieces.iter().map(|&p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Closed,
            },
        }));
        m.draft.note_removed(Removed {
            how: Removal::Closed,
            area: w.area(),
            bound: w.area() * ops.a.resolution().zone().mm(),
            owed: None,
        });
        // On both pairs of a weld over an edge: an edge shortened there lies on either (PF8416).
        recorded.extend(
            w.pairs()
                .map(|p| (p, Place::Ball(w.at, w.radius + w.rounding))),
        );
    }
    let sheets = crate::guard::sheets(
        ops,
        &dropped,
        &thin,
        m.draft
            .faces()
            .map(|fc| (fc.id(), fc.uses().map(|u| u.record().edge).collect())),
    );
    let films = thin.films;
    // PF5039: whatever the operation keeps, it rests on a thin lens read whole by five places of it.
    if !ff.ring_rod.is_empty() {
        m.draft.note(Basis::Sampled {
            owed: Owed::RingRodSide,
        });
    }
    if ff.ring_rod_net {
        m.draft.note(Basis::Sampled {
            owed: Owed::RingRodNet,
        });
    }
    // PF2819: the guard passed, so each lens found above is left out of the result.
    let mut necks: Vec<(Removed, LinePiece, [FaceId; 2])> = Vec::new();
    let walls_recorded: Vec<bool> = thin
        .pinched
        .iter()
        .map(|(faces, seats)| crate::removed::walls_recorded(&lenses, *faces, seats))
        .collect();
    for (lens, named) in lenses {
        // PF6251: a lens with no proved figure is named, and the result owes the figure.
        if lens.bound.is_none() {
            m.draft.note(Basis::Sampled {
                owed: Owed::LensBound,
            });
        }
        recorded.push((lens.faces, Place::Pieces(named.clone())));
        warnings.extend(named.into_iter().map(|p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved { how: lens.how },
        }));
        if let Some((area, depth)) = lens.bound {
            let r = Removed {
                how: lens.how,
                area,
                bound: area * depth.max(ops.a.resolution().zone().mm()),
                owed: None,
            };
            // PF6251: a neck is noted with the edges it is collapsed into, once they are the
            // result's (below).
            match lens.line {
                Some(line) => necks.push((r, line, lens.faces)),
                None => m.draft.note_removed(r),
            }
        }
    }
    // PF3173 (Brett 12-12, sub-resolution geometry is gone): each pair at which the guard
    // read a solid lost, thinner than the resolution with no kept face of its kind, is left
    // out of the result. Its pieces no film or lens above named already are named
    // (Removal::Opened: a solid between two voids), and the result records it: the solid
    // lies between the pair's two faces, so its area is at most the smaller face's (each
    // bounded over its uv box in cells, [`crate::removed::area_over_cells`]) and its volume
    // that times the zone (the ruling's (d)). A pair all of whose pieces a film or lens above
    // named is recorded there already; one with a piece not yet named (a face in two pairs,
    // one a film's) is recorded here, its unnamed pieces named.
    // PF3319 (Brett 12-12, ruling (b)): each pair whose wall the guard proved under the
    // resolution along a tangent section is built pinched to an edge of four fins (D5); the
    // pair's kept pieces beside the pinch are named and the result records it as the lost
    // pairs are, area at most the smaller face's, bound that times the zone.
    let zone = ops.a.resolution().zone().mm();
    // The pairs with a removal recorded over all they share: a film's record is of one region the
    // faces share, a lost pair's or a pinch's (below) of the smaller whole face.
    let mut said: BTreeSet<[FaceId; 2]> = (filmed.iter().copied())
        .filter(|f| ff.coincident.iter().filter(|c| c.faces == *f).count() == 1)
        .collect();
    let lost = thin.lost.iter().map(|f| (f, false, false));
    let pinched = (thin.pinched.iter())
        .zip(&walls_recorded)
        .map(|((f, _), &r)| (f, true, r));
    for (faces, pinch, wall_recorded) in lost.chain(pinched) {
        let named = |p: &FaceId| warnings.iter().any(|w| w.entity == Entity::Face(*p));
        let pieces: Vec<FaceId> = [Side::A, Side::B]
            .into_iter()
            .zip(*faces)
            .flat_map(|key| m.pieces.get(&key).into_iter().flatten().copied())
            .filter(|p| kept.contains_key(p) == pinch)
            .collect();
        if !pieces.is_empty() && pieces.iter().all(named) {
            continue;
        }
        // PF6507: no kept piece is pinched there, and the lens the wall was is recorded above
        // with its own bound (a ring sunk a hair into a plate, a lump of it kept elsewhere).
        // Only where each contact the wall was read at is such a lens's, with a proved figure:
        // another is a wall of its own ([`crate::removed::walls_recorded`]).
        if pieces.is_empty() && wall_recorded {
            continue;
        }
        // PF4210: the solid read lost between a wedge's faces is the wedge, recorded.
        if wedges.pairs.iter().any(|(pair, _)| pair == faces) {
            continue;
        }
        recorded.push((*faces, Place::Pieces(pieces.clone())));
        let pieces: Vec<FaceId> = pieces.into_iter().filter(|p| !named(p)).collect();
        // PF5817: each box cut into cells ([`crate::removed::area_over_cells`], PF3409), as the
        // slivers' records above: one enclosure over a whole torus's box bounded two stacked
        // rings' pinch by 24585 mm^2, 25 times the tube's 987.
        // perf: CELLS^2 normal enclosures per curved face of a record made here (PF3409's
        // cost, about 3.6M instructions a face), only where a wall is lost or pinched.
        let whole = [ops.a.face(faces[0]), ops.b.face(faces[1])];
        let areas = crate::footprint::smaller(whole.map(|f| {
            f.and_then(|f| f.uv_cover().map(|b| (f, b)))
                .map_or(f64::INFINITY, |(f, b)| {
                    crate::removed::area_over_cells(f.surface(), b)
                })
        }));
        warnings.extend(pieces.into_iter().map(|p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Opened,
            },
        }));
        // PF4881: a pair proved one place within its reach, not under the zone, holds a
        // solid up to its proved depth thick.
        let depth = thin.at_reach.get(faces).map_or(zone, |&d| d.max(zone));
        lump_volume(ops, *faces, areas, depth).note(
            &mut m.draft,
            Removal::Opened,
            areas.iter().sum(),
        );
        said.insert(*faces);
    }
    // PF8353: two nets proved one place from above only, with no removal recorded over all they
    // share: what went between them is owed, an empty result's too and whatever is kept elsewhere.
    if !nets.open().all(|f| said.contains(&f)) {
        m.draft.note(Basis::Sampled {
            owed: Owed::FilmReadApart,
        });
    }

    // PF3006: each sliver a traced section along a face's side stands in for (the side taken
    // as the curve, the surfaces' crossing a hair beside it), left out of the result as
    // thinner than the resolution: the kept pieces of its two faces beside it are named
    // (every kept piece of them where no uv box holds it), and the result records its area
    // with the bound area x zone. Opened or closed as a mouth's is (a union closes it). A pair
    // with no kept piece of either face leaves nothing out along it.
    for (faces, strip) in &ff.strips {
        let of_pair: Vec<(FaceId, usize)> = kept
            .iter()
            .filter_map(|(&p, k)| {
                [(Side::A, faces[0]), (Side::B, faces[1])]
                    .iter()
                    .position(|&key| (k.side, k.of) == key)
                    .map(|i| (p, i))
            })
            .collect();
        if of_pair.is_empty() {
            continue;
        }
        let holding: Vec<FaceId> = of_pair
            .iter()
            .filter(|&&(p, i)| {
                let uv = strip.uv.get(i).copied();
                m.draft
                    .face(p)
                    .and_then(scx_brep::Face::uv_box)
                    .zip(uv)
                    .is_some_and(|(b, uv)| b.contains_point(uv, 0.0))
            })
            .map(|&(p, _)| p)
            .collect();
        let named: Vec<FaceId> = if holding.is_empty() {
            of_pair.iter().map(|&(p, _)| p).collect()
        } else {
            holding
        };
        recorded.push((*faces, Place::Pieces(named.clone())));
        warnings.extend(named.into_iter().map(|p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved { how },
        }));
        m.draft.note_removed(Removed {
            how,
            area: strip.area,
            // Sampled as the area is (`Owed::RimStripWidth`), what a wall beside it that leans
            // adds with it (PF7598).
            bound: strip.area * reach(*faces),
            owed: Some(Owed::RimStripWidth),
        });
    }
    // PF3279 (route (A) of the coordinator's 12-12 ruling): the sliver between an edge and
    // the section, cut where the edge crosses the other side's face within that face's
    // coincidence of its end vertex all the way, is gone with the crossing, read as the
    // vertex. Its pieces are named and the result records the sliver with the proved bound
    // read above (the area of the faces it lies on), the bound area x zone (Brett's 12-12
    // sub-resolution ruling). Only the named pieces the selection removed are named
    // (PF3456: a piece the result keeps is not what was removed); where it removed none,
    // the pieces the sliver lay on stand for it, as a lens's face holding its touch does.
    // PF3679: each edge piece stage 3 shortened away, recorded as a corner's sliver is,
    // unless a record above already holds it: a touch's sliver along the same edge, or a
    // removal recorded on a pair of one of the edge's faces and a face the crossings lie
    // on (a film, mouth, weld, lens, lost pair, wedge or dip of that pair) standing within
    // the piece's reach of its place (PF3794: a record elsewhere on the pair is another
    // removal). The piece lies between those two faces, in what that record left out: the
    // same removal, recorded
    // once (`rod_into_thread`: a rod's seam line crossing the thread's wall and the rim
    // `1.7e-6` apart, the depth of the PF3006 wedge recorded closed or opened there).
    let mut shortened_slivers: Vec<(f64, Vec<FaceId>)> = Vec::new();
    for (short, faces, named) in shortened_at {
        let side = short.side;
        if shortened_held(short, &faces, &touched, &recorded, &piece_boxes) {
            continue;
        }
        let area: f64 = faces
            .iter()
            .filter_map(|&of| Some((of, ops.of(side).face(of)?)))
            .map(|(of, face)| area_of(side, of, &face))
            .sum();
        if !area.is_finite() {
            return Err(BooleanError::Unsupported(BooleanUnsupported::Unbounded));
        }
        shortened_slivers.push((area, named));
    }
    for (area, named) in corner_slivers.into_iter().chain(shortened_slivers) {
        let gone: Vec<FaceId> = named
            .iter()
            .copied()
            .filter(|p| !kept.contains_key(p))
            .collect();
        let named = if gone.is_empty() { named } else { gone };
        warnings.extend(named.into_iter().map(|p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        }));
        m.draft.note_removed(Removed {
            how: Removal::Collapsed,
            area,
            bound: area * ops.a.resolution().zone().mm(),
            owed: None,
        });
    }
    // PF3958: a strip's copy of `b` standing for it stands for `a`'s face there too, in the
    // result's lineage, as `a`'s copy of a coincident pair stands for `b`'s (a sweep's wall
    // whose stretch is one strip with the next bend's wall is that wall's face).
    // PF5236: so does a parted pair's copy of `b` standing for it.
    let standing = strip_copies
        .iter()
        .filter(|c| c.b_stands)
        .map(|c| (c.pieces[1], c.pieces[0], c.faces[0]))
        .chain(parted_b.iter().copied());
    for (pb, pa, fa) in standing {
        if kept.contains_key(&pb) && !kept.contains_key(&pa) {
            m.draft.derive(pb, Origin::Face(fa)).map_err(|_| defect())?;
        }
    }
    // PF3958 (the 12-12 sub-resolution rule): each strip's lump goes, a solid one left out
    // and a void one filled ([`crate::removed::strip_copies`]). But for a lump a record above
    // covers ([`Told`]: a film's, a dent's, PF3875), the dropped copies are named and the
    // result records the lumps of each pair of faces once, their areas summed, the volume
    // bounded as a film's (PF7598), as thick as the strips' own gap where that is past the zone
    // (PF6749). A removal named on another piece of either face (a corner's sliver, PF3279), or
    // in one place of the pair, does not stand for the lump.
    let mut lumps: BTreeMap<([FaceId; 2], Removal), Lumps> = BTreeMap::new();
    // So does the part of a strip of two places that stands the other way round (PF11324).
    let mut told = if strip_copies.is_empty() && contrary.is_empty() {
        Told::default()
    } else {
        Told::read(&recorded, &warnings, budget, stop)?
    };
    for copy in &strip_copies {
        let [pa, pb] = copy.pieces;
        let (stands, goes) = if copy.b_stands { (pb, pa) } else { (pa, pb) };
        if !kept.contains_key(&stands) || kept.contains_key(&goes) {
            continue;
        }
        // Read before any lump is noted: a pair may lose one lump and have another filled, where
        // its planes cross inside a strip (PF9846), and each has a record.
        if said.contains(&copy.faces) || told.covers(copy.faces, goes, budget, stop)? {
            continue;
        }
        for how in copy.how.into_iter().flatten() {
            let lump = lumps
                .entry((copy.faces, how))
                .or_insert(([0.0; 2], zone, Vec::new()));
            for (sum, area) in lump.0.iter_mut().zip(copy.areas) {
                *sum += area;
            }
            lump.1 = lump.1.max(copy.gap);
            lump.2.push(goes);
        }
    }
    for part in &contrary {
        step(budget, stop)?;
        let Some((goes, how)) = part.lost(|p| kept.contains_key(&p)) else {
            continue;
        };
        if said.contains(&part.faces) || told.covers(part.faces, goes, budget, stop)? {
            continue;
        }
        let lump = (lumps.entry((part.faces, how))).or_insert(([0.0; 2], zone, Vec::new()));
        for (sum, area) in lump.0.iter_mut().zip(part.areas) {
            *sum += area;
        }
        lump.2.push(goes);
    }
    for ((faces, how), (areas, depth, goes)) in lumps {
        for &p in &goes {
            told.say(&mut warnings, p, how, budget, stop)?;
        }
        recorded.push((faces, Place::Pieces(goes)));
        lump_volume(ops, faces, areas, depth).note(&mut m.draft, how, areas.iter().sum());
    }
    let keeps = |faces: [FaceId; 2]| {
        [Side::A, Side::B]
            .into_iter()
            .zip(faces)
            .all(|(side, of)| kept.values().any(|k| (k.side, k.of) == (side, of)))
    };
    // A tangent line or circle that ends inside a face (BO22): a section, or an edge of
    // one side lying inside the other's face. That face's trace drops it as a cut that
    // dangles, so where both sides of it are kept the result would lose the contact: the
    // piece across it is slit along it (BO31b), and refused where it cannot be.
    let lost = |at: FaceId| {
        Err(BooleanError::Unsupported(BooleanUnsupported::NonManifold {
            at: Entity::Face(at),
        }))
    };
    let mut slits: Vec<slit_order::Lost> = Vec::new();
    for (i, s) in ff.sections.iter().enumerate() {
        let e = *m.sections.get(i).ok_or_else(defect)?;
        if s.contact != analytic::Contact::Tangent || !keeps(s.faces) {
            continue;
        }
        // Each face's piece the line ends inside, read on both sides before either is slit:
        // where the line ends inside both faces (two cylinders side by side, offset along
        // their axes: PF3056), neither piece holds it yet.
        let [fa, fb] = s.faces;
        let (lose_a, lose_b) = (
            loses(&m, e, Side::A, fa, budget, stop)?,
            loses(&m, e, Side::B, fb, budget, stop)?,
        );
        // The contact is in the result only where a kept piece of a face runs along the
        // line, holding it as an edge or across it: where every piece beside it was dropped
        // (the line lies under the other solid), the other face passes over it and nothing
        // is lost.
        let along = |lose: Option<FaceId>, side: Side, of: FaceId| {
            lose.is_some_and(|p| kept.contains_key(&p))
                || kept.iter().any(|(f, kp)| {
                    (kp.side, kp.of) == (side, of)
                        && m.draft
                            .face(*f)
                            .is_some_and(|fc| fc.uses().any(|u| u.record().edge == e))
                })
        };
        let (along_a, along_b) = (along(lose_a, Side::A, fa), along(lose_b, Side::B, fb));
        for (lose, side, of, other_along) in [
            (lose_a, Side::A, fa, along_b),
            (lose_b, Side::B, fb, along_a),
        ] {
            let (Some(p), true) = (lose, other_along) else {
                continue;
            };
            slits.push(slit_order::Lost {
                edge: e,
                piece: p,
                of,
                side,
                pairs: vec![s.faces],
            });
        }
    }
    for (i, l) in ff.lying.iter().enumerate() {
        let Some(e) = m.lying.get(i).copied().flatten() else {
            continue;
        };
        // A piece a crossing section was folded into stands for that crossing, not a
        // contact along the face (`PF2794`).
        if m.folded.binary_search(&e).is_ok() {
            continue;
        }
        let other = l.side.other();
        let edge_kept = ops.of(l.side).edge(l.edge).is_some_and(|x| {
            x.fins()
                .any(|f| kept.values().any(|k| (k.side, k.of) == (l.side, f.face)))
        });
        let face_kept = kept.values().any(|k| (k.side, k.of) == (other, l.face));
        if !(edge_kept && face_kept) {
            continue;
        }
        // The edge is a contact in the result only where a kept piece of its own operand
        // runs along it; where the pieces beside it were all dropped, the other face
        // passes over it and nothing is lost.
        let along = kept.iter().any(|(f, kp)| {
            kp.side == l.side
                && m.draft
                    .face(*f)
                    .is_some_and(|fc| fc.uses().any(|u| u.record().edge == e))
        });
        if !along {
            continue;
        }
        if let Some(p) = loses(&m, e, other, l.face, budget, stop)? {
            let pairs = ops.of(l.side).edge(l.edge).into_iter().flat_map(|x| {
                x.fins().map(|f| match l.side {
                    Side::A => [f.face, l.face],
                    Side::B => [l.face, f.face],
                })
            });
            slits.push(slit_order::Lost {
                edge: e,
                piece: p,
                of: l.face,
                side: other,
                pairs: pairs.collect(),
            });
        }
    }
    let slits = slit_order::ordered(ops, &m, slits, budget, stop)?;
    for &slit_order::Lost {
        edge: e,
        piece: p,
        of,
        side,
        ..
    } in &slits
    {
        if !slit(&mut m, ops, (side, of), e, p, doc, budget, stop)? {
            return lost(of);
        }
    }
    // A slit is a contact only beside two faces of the other side: else the line bounds
    // nothing kept there, and it stays refused as before. Where the other side already
    // meets itself along the line (its own edge of four or more fins there, PF1672: a
    // plane tangent to two cylinders), the slit joins that edge: every fin beside the
    // slit's two is a kept face of the other side, an even count. Their radial order is
    // then the Boolean's certified one ([`pinch::order_fins`] in [`edges`]), which refuses
    // faces it cannot tell apart; any other count stays refused.
    for &slit_order::Lost {
        edge: e,
        piece: p,
        of,
        side,
        ..
    } in &slits
    {
        let fins: Vec<_> = m.draft.edge(e).ok_or_else(defect)?.fins().collect();
        let twice = fins.iter().filter(|f| f.face == p).count() == 2;
        let joins = fins.len() > 4
            && fins.len() % 2 == 0
            && fins
                .iter()
                .filter(|f| f.face != p)
                .all(|f| kept.get(&f.face).is_some_and(|k| k.side != side));
        if !twice || (fins.len() != 4 && !joins) {
            return lost(of);
        }
    }
    stop.check()?;
    // A wall or a lamina: the result is not one manifold solid, and its shells are found
    // over cells.
    let cellular = kept.values().any(|k| k.both.is_some());
    // The ends of the edges between two faces before the merge: those the merge takes out
    // are where a vertex may have been left between two edges of one curve (`PF1686`).
    let between: Vec<(EdgeId, [VertexId; 2])> = m
        .draft
        .edges()
        .filter(|e| e.fins().count() == 2)
        .map(|e| (e.id(), e.ends()))
        .collect();
    // Asked to merge across an operand's own edges too, those at a gap's end stay.
    let gap_ends = if across == MergeFaces::AcrossOperandEdges {
        closed_gap::ends(&m.draft, ops.a.resolution().zone(), budget, stop)?
    } else {
        BTreeSet::new()
    };
    let (mut absorbed, joined, shares) = merge(
        ops,
        &mut m,
        &mut kept,
        &ff.crossings,
        [&crevice_ends, &gap_ends],
        across,
        promotes,
        doc,
        budget,
        stop,
    )?;
    drop_lenses(&mut m, &mut kept, doc, &mut warnings, budget, stop)?;
    let slit_ends = edges(&mut m, cellular, ops.a.resolution().zone().mm())?;
    // Before edges are joined, which reads their lines and their ends.
    kept_planes::settle(
        ops,
        &mut m,
        &kept,
        &absorbed,
        &ff.coincident,
        doc,
        budget,
        stop,
    )?;
    let mut joinable: BTreeSet<VertexId> = m.points.iter().copied().collect();
    joinable.extend(slit_ends);
    for (e, ends) in between {
        if m.draft.edge(e).is_none() {
            joinable.extend(ends);
        }
    }
    // A touch inside a face (stage 4 records no other) where both faces keep a piece: the
    // result meets itself at that point, a lone vertex in the face. Written before edges
    // are joined, so a vertex an edge was cut at for the touch stays.
    // PF3336: so is an edge or vertex of one side touching the inside of a face of the
    // other at a merged point alone (`FaceFace::edge_touches`).
    if !ff.touches.is_empty() || !ff.edge_touches.is_empty() {
        let live: Vec<(FaceId, Side, FaceId)> = kept
            .iter()
            .filter(|(f, _)| m.draft.face(**f).is_some())
            .map(|(&f, k)| (f, k.side, k.of))
            .collect();
        // A wall that runs on in the other operand's is one face named after one of the two; the
        // step reads it for the other too, where the touch is proved on it.
        let merged: Vec<(FaceId, Side, FaceId)> = absorbed
            .values()
            .copied()
            .filter(|(f, ..)| kept.contains_key(f) && m.draft.face(*f).is_some())
            .collect();
        let live = cells::Pieces { live, merged };
        cells::touches(ops, &mut m, &ff.touches, &live, budget, stop)?;
        cells::touches(ops, &mut m, &ff.edge_touches, &live, budget, stop)?;
    }
    join_edges(ops, &mut m, &joinable, doc, budget, stop)?;
    vertices(&mut m);
    stop.check()?;
    made_where_b_was(ops, &mut m, &kept, budget, stop)?;
    // Before the shells, whose nesting reads a finished copy of the draft: a face's loops
    // passing one vertex are one loop there already.
    one_loop(&mut m, &mut kept, ops.a.resolution().zone(), budget, stop)?;
    // #3608: a face over both sides of a gap that a union closed is one on each side.
    // `mixed` are the parts of one that a merge made: each may hold more than one operand face.
    let mut mixed: BTreeSet<FaceId> = BTreeSet::new();
    if !cellular {
        let zone = ops.a.resolution().zone();
        for p in closed_gap::part(&mut m.draft, &shares, zone, budget, stop)? {
            let of = (p.faces.first()).and_then(|f| shares.get(f));
            let shares = of.map_or(&[][..], Vec::as_slice);
            if !shares.is_empty() {
                mixed.extend(&p.faces);
            }
            name_parts(
                &mut m.draft,
                &mut kept,
                &mut absorbed,
                shares,
                &p,
                |units| crate::geom::pay(units, budget, stop),
            )?;
        }
    }
    drop(shares);
    // PF3434: a wafer under the resolution is closed with its lid's neighbour's plane
    // continued ([`wafer`]); a cellular build keeps its walls.
    if !cellular {
        // the owners as kept now: `one_loop` may have split a face (t2 1218zzHN)
        let owner: wafer::Owners = kept.iter().map(|(&f, k)| (f, (k.side, k.of))).collect();
        let (named, gone) = wafer::close(ops, &mut m, &owner, doc, budget, stop)?;
        for f in gone {
            kept.remove(&f);
        }
        warnings.extend(named);
    }
    // PF2204: a lens under the coincidence is one edge; a cellular build keeps its walls.
    let (mut raised, collapsed) = if cellular {
        (Vec::new(), BTreeMap::new())
    } else {
        let done = lens::lenses(&mut m, &ff.crossings, doc, budget, stop)?;
        for x in &done.warnings {
            if let Entity::Face(f) = x.entity {
                kept.remove(&f);
            }
        }
        warnings.extend(done.warnings);
        // PF10170: a crumb of a face, with an edge too short for a body to hold, goes to a
        // corner ([`crumb`]).
        let crumbs = crumb::close(&mut m.draft, doc, &done.raised, &mut warnings, budget, stop)?;
        kept.retain(|f, _| !crumbs.contains_key(f));
        let mut across = done.across;
        across.extend(crumbs);
        (done.raised, across)
    };
    // PF7300: a contact found along a wall's ruling that the result does not join is said, on a
    // face of it.
    for t in &ff.near {
        let pieces = kept
            .iter()
            .filter_map(|(&f, k)| Some((m.draft.face(f)?, k.side, k.of)));
        if let Some(entity) = t.named(pieces, budget, stop)? {
            warnings.push(Warning {
                entity,
                kind: WarningKind::TouchNotJoined {
                    at: [t.at.x, t.at.y, t.at.z].map(Mm::new),
                    gap: Mm::new(t.gap),
                    bound: t.bound.map(Mm::new),
                    within: Mm::new(t.reach),
                    proved: t.proved,
                },
            });
        }
    }
    // The tool's features left out on its way, and its sampled decisions and retries, are
    // the result's too (`a`'s come with its draft).
    m.draft.carry_operand(ops.b, Side::B.operand());
    if cellular {
        let solid: BTreeMap<FaceId, [bool; 2]> = kept
            .iter()
            .filter(|(f, _)| m.draft.face(**f).is_some())
            .map(|(&f, k)| (f, k.solid()))
            .collect();
        cells::shells(&mut m, &solid, doc, budget, stop)?;
    } else {
        shells(ops, &mut m, &kept, &absorbed, doc, budget, stop)?;
    }
    // The result's faces from an operand face with no contact stage 4 found (CO8's guard
    // passes a region with one); the draft's face ids are the body's.
    let far: BTreeSet<FaceId> = kept
        .iter()
        .filter(|(_, k)| !near.contains(&(k.side, k.of)))
        .map(|(&f, _)| f)
        .collect();
    // PF9998: an operand's solid that the Boolean left as it was and did not touch keeps its
    // records.
    let bystanders = bystander::faces(ops, &m, (ff, cls), &kept, &absorbed);
    // PF4669: each kept NURBS face that is a plane, cone or sphere is written as it, as the
    // pin's merge copies every face through `CopyAndAddAnalytics` ([`crate::analytics`]).
    // Geometry promotion (PF6194): not where the caller disabled it; each face keeps its net.
    if promotes {
        let takes_part = |f| !bystanders.contains(&f);
        crate::analytics::add(&mut m.draft, doc, m.proofs, takes_part, budget, stop)?;
    }
    // PF801: every stage has decided on the loops as written; the result's uses meeting at
    // a vertex that records an accuracy now end at one uv, as the pin trims each pcurve
    // to the vertex.
    let faces: Vec<FaceId> = (m.draft.faces().map(scx_brep::Face::id))
        .filter(|f| !bystanders.contains(f))
        .collect();
    for f in faces {
        m.draft.end_at_one_uv(f, &doc).map_err(|_| defect())?;
    }
    for film in &films {
        record_film(&mut m, &kept, film, &mut warnings, &mut raised)?;
    }
    record_bridged(
        &mut m,
        &joined,
        doc,
        &mut warnings,
        &mut raised,
        budget,
        stop,
    )?;
    m.record_reached(doc, &mut warnings);
    record_mouth_corners(ops, ff, &mut m, doc, budget, stop)?;
    // A debt is kept off a solid that takes no part, for one that does. Where none does, the
    // result is what an operand was, and it is recorded there as ever.
    let bystanders = if bystanders.len() == m.draft.faces().len() {
        BTreeSet::new()
    } else {
        bystanders
    };
    let apart: BTreeSet<EdgeId> = (bystanders.iter().filter_map(|&f| m.draft.face(f)))
        .flat_map(|f| f.record().loops.iter().flat_map(|l| &l.uses))
        .map(|u| u.edge)
        .collect();
    m.record_sampled(&apart);
    // PF3270: a lump the build kept as faces of its own, proved thinner than the resolution,
    // is removed whole, named and recorded ([`crate::lump`]); a cellular build keeps its
    // regions.
    if !cellular {
        crate::lump::remove_thin(&mut m.draft, ops.a.resolution().zone().mm(), &mut warnings);
        // PF5460: a cylinder's seam ending on a smooth section the cut left is taken off it,
        // the section one edge ([`seam_off`]); last, once no stage reads the draft's ids.
        seam_off::turn_off_curves(&mut m, doc, &warnings, &raised, budget, stop, trace)?;
    }
    // PF6251: each neck a union collapsed is recorded with the contact it was read at and the
    // edges of four fins that share a part of it, on a piece of each of the contact's two faces
    // ([`crate::rejoin`] reads some again). With no such edge it is recorded alone.
    // perf: a pass over the kept faces and the edges for each neck.
    let reach = ops.a.resolution().zone().mm();
    let pieces = |side: Side, of: FaceId| -> BTreeSet<FaceId> {
        let own = kept.iter().filter(|(_, k)| (k.side, k.of) == (side, of));
        let taken = absorbed.iter().filter(|(_, x)| (x.1, x.2) == (side, of));
        (own.map(|(&f, _)| f))
            .chain(taken.map(|(_, x)| x.0))
            .map(|mut f| {
                while let Some(&g) = collapsed.get(&f) {
                    f = g;
                }
                f
            })
            .collect()
    };
    for (r, line, [fa, fb]) in necks {
        let sides = [pieces(Side::A, fa), pieces(Side::B, fb)];
        let along: Vec<EdgeId> = m
            .draft
            .edges()
            .filter(|e| e.fins().len() >= 4)
            .filter(|e| match e.shape() {
                Some(EdgeShape::Curve { curve, interval }) => {
                    line.shared(curve, *interval, reach).is_some()
                }
                _ => false,
            })
            .filter(|e| (sides.iter()).all(|on| e.fins().any(|f| on.contains(&f.face))))
            .map(scx_brep::Edge::id)
            .collect();
        m.draft.note_removed_along(r, line, along);
    }
    // PF8475: two thin ends of the material left meeting at one point are each taken back to a
    // vertex of their own. All face and edge joins are final here.
    if !cellular && crate::mouth::Pinch::of(rule).is_some_and(|p| !p.unites()) {
        let mouths: Vec<_> = (ff.opened.iter())
            .map(|&[a, b]| [pieces(Side::A, a), pieces(Side::B, b)])
            .collect();
        cusp::open(
            &mut m.draft,
            &kept,
            &mouths,
            &m.ends_raised,
            reach,
            &mut warnings,
            budget,
            stop,
        )?;
    }
    // PF1574: a result edge shorter than the resolution (a slab whose thickness is the
    // resolution within rounding, its edges across it measured a hair under) is a body this
    // document cannot hold, as a sliver thinner than it is: refused, not a defect. A piece
    // of an operand edge between crossings within the reach is gone before this, at stage 3
    // (PF3679, `points::shortened_in`); what reaches here is a body the draft holds whole,
    // where no edge can be taken out without rebuilding its faces.
    // PF4800: the shells' sides are the operands' (each kept face keeps its operand's side,
    // turned where the rule keeps its back; [`shells`] groups them), as in the pin's
    // Boolean, which measures no volume after it builds: finish takes them as carried and
    // does not integrate the result's volume (24.5 s of the 150-cut aircraft chain's
    // 129 s). The orientation check is the caller's (`scx_check::contract`), as for every
    // op (ops don't self-check).
    let finished = m
        .draft
        .finish_sides_carried(&doc, &[ops.a, ops.b])
        .map_err(|e| match e.cause {
            scx_brep::FinishCause::Geometry(scx_brep::GeometryCause::EdgeTooShort { .. }) => {
                BooleanError::Refused(BooleanRefusal::ShorterThanResolution)
            }
            _ => defect(),
        })?;
    let (body, changes) = crate::pieces::measured_again(finished, doc, budget, stop)?;
    // A result that cannot be enclosed (a face or an edge with no box) is one its own
    // queries (classification, mass, the contract) cannot answer for: not a result.
    if body.bounding_box().is_none() && body.faces().next().is_some() {
        return Err(defect());
    }
    crate::guard::encloses_volume(&body, |f| !far.contains(&f), budget, stop)?;
    let cells = cells
        .then(|| region_cells(&body, &kept, rule))
        .transpose()?;
    // A kept face as it is in the body: merged into its survivor, then each lens or strip
    // collapse onto the face across (one of its own shell: the same regions, PF2857).
    let live = |f: FaceId| {
        let mut f = absorbed.get(&f).map_or(f, |&(s, _, _)| s);
        while let Some(&g) = collapsed.get(&f) {
            f = g;
        }
        f
    };
    crate::guard::sheets_held(&body, live, &sheets)?;
    crate::guard::welds_held(&body, live, &welds)?;
    for &(survivor, _, _) in absorbed.values() {
        kept.remove(&survivor);
    }
    kept.retain(|f, _| !mixed.contains(f));
    let origins = kept
        .into_iter()
        .filter(|(f, _)| body.face(*f).is_some())
        .map(|(f, k)| (f, (k.side, k.of)))
        .collect();
    Ok(Built {
        body,
        changes,
        cells,
        warnings,
        raised,
        origins,
        bystanders,
    })
}

/// The strips' lumps of one pair of faces: their area, in mm², the most their sides stand apart, in
/// mm, and the dropped copies.
type Lumps = ([f64; 2], f64, Vec<FaceId>);

/// What dropping `film` moved the result by (PF2684): each edge of a kept piece of either
/// face of the pair stands off the exact result's by up to the film's `bound`, its recorded
/// accuracy raised to that where it was less ([`scx_brep::op::Report::raised`], with an
/// [`WarningKind::AccuracyRaised`] warning).
fn record_film(
    m: &mut Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    film: &crate::guard::Film,
    warnings: &mut Vec<Warning>,
    raised: &mut Vec<Raise>,
) -> Result<(), BooleanError> {
    let after = Accuracy::new(Length::from_mm(film.bound)).ok_or_else(defect)?;
    let pieces: Vec<FaceId> = kept
        .iter()
        .filter(|(f, k)| {
            [(Side::A, film.faces[0]), (Side::B, film.faces[1])].contains(&(k.side, k.of))
                && m.draft.face(**f).is_some()
        })
        .map(|(&f, _)| f)
        .collect();
    let mut edges = BTreeSet::new();
    for f in pieces {
        let face = m.draft.face(f).ok_or_else(defect)?;
        edges.extend(face.uses().map(|u| u.record().edge));
    }
    for e in edges {
        let g = m.draft.edge_mut(e).ok_or_else(defect)?;
        let before = g.accuracy.as_ref().map_or(Accuracy::ZERO, |r| r.acc);
        if after <= before {
            continue;
        }
        scx_brep::op::rewrite(
            &mut g.accuracy,
            Some(Arc::new(Recorded {
                acc: after,
                basis: Basis::Measured,
            })),
        );
        raised.push(Raise {
            entity: Entity::Edge(e),
            before,
            after,
        });
        warnings.push(Warning {
            entity: Entity::Edge(e),
            kind: WarningKind::AccuracyRaised,
        });
    }
    Ok(())
}

/// What bridging a stage-2 span over a gap moved the result by (PF3002, 12-10 sub-resolution
/// ruling (d)): the result stands off the exact one by up to the gap where the gap was
/// closed, as sampled at the gap's quarter points, so recorded [`Basis::Sampled`] owing
/// [`Owed::BridgeGap`] (neither the bridge choice nor the gap is proved). The draft pieces of
/// the edge over the span record it; where the build left none of them (the edge ran where
/// the closed strip was, as a bore's end circle across a pocket whose top a hair under the
/// end face is opened), the draft edges whose curve passes within the resolution of the
/// edge's point at the gap, where the result now meets the closed place (a pocket's wall
/// moved into the bore by `dl` meets the bore `sqrt(2 r dl)` from that point, but its top
/// edge passes `dl` from it). A bridged span with no such edge is a defect: the dropped
/// strip is never left unrecorded. Each such edge's recorded accuracy is raised to the gap
/// where it was less ([`scx_brep::op::Report::raised`], with an
/// [`WarningKind::AccuracyRaised`] warning).
///
/// Where the edge's pieces were edges between faces a merge made one face (`joined`, PF3680:
/// a counterbore's floor a hair under a stepped pilot hole's step, the bore's bottom rim
/// bridged along the step's rim, the floor and the step one face), the gap is closed inside
/// that face: the edges the merge moved onto its surface record it, or, where it moved none,
/// the merged face's edges.
fn record_bridged(
    m: &mut Imprint,
    joined: &[Joined],
    doc: Document,
    warnings: &mut Vec<Warning>,
    raised: &mut Vec<Raise>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    // An empty result stands nowhere: a bridge moved none of it, and no strip of it was
    // dropped (PF3379: an Intersect of a probe whose top stands 6e-6 under a bore's end
    // ledge, the bore's end circle bridged across the probe's top face's box; the exact
    // intersection is empty, the probe parted from the hub by less than the resolution).
    if m.draft.faces().next().is_none() {
        return Ok(());
    }
    let zone = doc.resolution().zone().mm();
    let mut at: BTreeMap<EdgeId, f64> = BTreeMap::new();
    for (pieces, gap, point) in &m.bridged {
        let mut edges: Vec<EdgeId> = pieces
            .iter()
            .copied()
            .filter(|&e| m.draft.edge(e).is_some())
            .collect();
        if edges.is_empty() {
            // perf: one foot of the gap's point on each draft edge (a NURBS edge's skipped by
            // its hull), only for a bridged span whose own edge the build left nowhere.
            for e in m.draft.edges() {
                let near = match e.shape() {
                    Some(EdgeShape::Curve { curve, interval }) => {
                        passes_within(curve, *interval, *point, zone, budget, stop)?
                    }
                    Some(EdgeShape::Collapsed) => e
                        .start()
                        .is_some_and(|v| v.point().distance(*point) <= zone),
                    None => false,
                };
                if near {
                    edges.push(e.id());
                }
            }
        }
        if edges.is_empty()
            && let Some(j) = joined
                .iter()
                .find(|j| pieces.iter().any(|e| j.inner.contains(e)))
        {
            edges = j
                .moved
                .iter()
                .copied()
                .filter(|&e| m.draft.edge(e).is_some())
                .collect();
            if edges.is_empty() {
                edges = edges_of(m, j.survivor);
            }
        }
        // A closed gap the result holds nowhere would leave its strip dropped unrecorded
        // (ruling (d)): never silent.
        if edges.is_empty() {
            return Err(defect());
        }
        for e in edges {
            let g = at.entry(e).or_insert(*gap);
            *g = g.max(*gap);
        }
    }
    for (e, gap) in at {
        let after = Accuracy::new(Length::from_mm(gap)).ok_or_else(defect)?;
        let g = m.draft.edge_mut(e).ok_or_else(defect)?;
        let before = g.accuracy.as_ref().map_or(Accuracy::ZERO, |r| r.acc);
        if after <= before {
            continue;
        }
        scx_brep::op::rewrite(
            &mut g.accuracy,
            Some(Arc::new(Recorded {
                acc: after,
                basis: Basis::Sampled {
                    owed: Owed::BridgeGap,
                },
            })),
        );
        raised.push(Raise {
            entity: Entity::Edge(e),
            before,
            after,
        });
        warnings.push(Warning {
            entity: Entity::Edge(e),
            kind: WarningKind::AccuracyRaised,
        });
    }
    Ok(())
}

/// The certified record of each piece of an operand edge lying on a face of the other side
/// that stage 4 answered by its opened mouth (row `PF3159`, after `PF2887`): the stretch of a
/// boundary edge between the mouth's lines (a rod's end rim lying in a block's top, between
/// the lines where the rod's wall stands the zone under it) lies within the zone of the other
/// face, and exactly the zone off it at the mouth's corners, by the mouth's construction. Its
/// record states that: [`Claim::CurveOnSurfaces`], the largest certified gap of the piece
/// from each of its faces' surfaces (the operand edge's own, and the face it lies on), each
/// the upper end of a bracket [`Aim::finest`] wide at the piece's scale, so the record is the
/// gap to the search's own resolution and past the zone by at most that width at the
/// corners (6.4e-11 for a piece within 15 mm of the origin). The edge's reach is raised to
/// the record (Full was left undecided at the corners, `AtAllowance`, the zone being the
/// distance only to rounding). With a seam on the ruling or a quarter turn off it, the
/// check's own search ends under that reach; with one 37 degrees off, it ends straddling
/// it, at most NEAR of it wide, and scx-check's `gaps::at_own_record` decides it from this
/// record, as it decides a ball's mouth circle from its construction record. As the
/// line-join-4 ruling records a mouth line's own distance, and PF3009 a kept edge's: a bound
/// proved, no margin. A piece whose record is Sampled or Decided keeps it; one recorded wider keeps
/// its record; a gap proved past the zone (no corner of a mouth) leaves the record as it was.
// perf: one certified curve-surface gap per face of each lying piece of an opened pair, only
// where stage 4 opened a mouth (88, PF3159).
fn record_mouth_corners(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &mut Imprint,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    if ff.opened.is_empty() {
        return Ok(());
    }
    let zone = doc.resolution().zone().mm();
    for (l, e) in ff.lying.iter().zip(m.lying.clone()) {
        let Some(e) = e else {
            continue;
        };
        let (Some(own), Some(other)) = (
            ops.of(l.side).edge(l.edge),
            ops.of(l.side.other()).face(l.face),
        ) else {
            continue;
        };
        let opened = own.fins().any(|f| {
            ff.opened.contains(&match l.side {
                Side::A => [f.face, l.face],
                Side::B => [l.face, f.face],
            })
        });
        if !opened {
            continue;
        }
        let Some(g) = m.draft.edge(e) else {
            continue;
        };
        let Some(EdgeShape::Curve { curve, interval }) = g.shape() else {
            continue;
        };
        let had = g.accuracy().copied();
        // a Sampled debt or a sampled decision's mark (row PF3475) is never replaced by the
        // corner's certificate; a Deferred estimate is, the proof having run
        if had
            .as_ref()
            .is_some_and(|r| r.basis.owed().is_some() || r.basis.decided().is_some())
        {
            continue;
        }
        let mut surfaces: Vec<&Surface> = vec![other.surface()];
        for f in own.fins() {
            if let Some(face) = ops.of(l.side).face(f.face) {
                surfaces.push(face.surface());
            }
        }
        // The record is the bracket's upper end, so past the gap by at most the aim's width;
        // the gap is the zone to rounding at the corners, so a width as a share of the zone
        // (`Aim::near`'s NEAR, or PF3009's zone / 64) would record the zone raised by that
        // share (up to 9.8e-4 of it at a seam 37 degrees off the ruling). Asked instead to
        // the search's own resolution at the piece's scale (its ends' largest coordinate).
        let scale = [interval.min(), interval.max()]
            .map(|t| curve.point(t))
            .iter()
            .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
            .fold(0.0, f64::max);
        let aim = Aim::finest(scale);
        let mut most = 0.0_f64;
        let mut proved = true;
        for s in surfaces {
            match curve_surface_gap(curve, interval, s, aim, budget, stop) {
                Ok(gap) if gap.exceeds(zone) != Some(true) => most = most.max(gap.upper()),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(BooleanError::Cancelled),
                _ => {
                    proved = false;
                    break;
                }
            }
        }
        if !proved || had.as_ref().is_some_and(|r| r.acc.length().mm() >= most) {
            continue;
        }
        let bound = Length::from_mm(most);
        let Some(acc) = Accuracy::new(bound) else {
            continue;
        };
        let g = m.draft.edge_mut(e).ok_or_else(defect)?;
        g.accuracy = Some(Arc::new(Recorded {
            acc,
            basis: Basis::Certified(Cert {
                claim: Claim::CurveOnSurfaces,
                bound,
                method: Method::Interval,
                reads: Reads::NONE,
            }),
        }));
    }
    Ok(())
}

/// The cell of each of `body`'s regions, read from the kept faces bounding it: every face
/// of a solid region must say one cell. A void region is labelled no operand's cell: its
/// faces may face different void cells (outside both operands, or in an operand `rule`
/// leaves void), but each must be one `rule` leaves void.
fn region_cells(
    body: &Brep,
    kept: &BTreeMap<FaceId, Kept>,
    rule: &Rule<'_>,
) -> Result<BTreeMap<RegionId, Membership>, BooleanError> {
    let mut cells = BTreeMap::from([(body.outside().id(), Membership::NONE)]);
    for face in body.faces() {
        let k = kept.get(&face.id()).ok_or_else(defect)?;
        for (fs, m) in [FaceSide::Front, FaceSide::Back].into_iter().zip(k.cells) {
            let region = face.shell(fs).region();
            let solid = region.is_solid();
            if (rule.solid)(m) != solid {
                return Err(defect());
            }
            let label = if solid { m } else { Membership::NONE };
            if *cells.entry(region.id()).or_insert(label) != label {
                return Err(defect());
            }
        }
    }
    Ok(cells)
}

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// Why a search of the build gave no answer: the stop if it is set, else the budget if it is spent,
/// else a defect of the build.
fn unanswered(budget: &mut Budget, stop: &Stop) -> BooleanError {
    match (stop.check(), budget.charge(0)) {
        (Err(e), _) => e.into(),
        (_, Err(e)) => e.into(),
        _ => defect(),
    }
}

/// Each face a merge absorbed, to its survivor and the operand face it was a piece of.
type Absorbed = BTreeMap<FaceId, (FaceId, Side, FaceId)>;

/// A group of kept faces the merge made one face, read only where a stage-2 span was bridged
/// (PF3680, for [`record_bridged`]): the edges between two of its faces before the merge
/// (`inner`, which the merged face no longer has as edges between faces), and the other
/// edges of the faces it absorbed into `survivor` (`moved`: what now lies on the survivor's
/// surface, moved onto it within the coincidence the merge read).
#[derive(Debug, Clone, PartialEq, Eq)]
struct Joined {
    inner: BTreeSet<EdgeId>,
    moved: Vec<EdgeId>,
    survivor: FaceId,
}

/// Merges the kept faces that are one face, returning the faces absorbed, and each group
/// merged where a stage-2 span was bridged ([`Joined`]), and what each flat face it made is made of.
///
/// With [`MergeFaces::KeepOperandEdges`] two pieces of different faces of one operand stay
/// apart across the edge between them (`PF1686`): two faces of one operand meet only along
/// that operand's own edges, so the edge is one the operand had (a split drawn on purpose, an
/// imported edge). The pin likewise tests only edges with a mate in the other operand
/// (`boolean_post_process`, `check_all_edges` false). Such an edge inside a group the
/// operation's own merges join (both its faces merged with one flush face of the other
/// operand) is a slit of the merged face and goes with the group's other inner edges, as the
/// pin's slit pass (WR-304) takes it.
///
/// `ends` are the edges at the ends of the crevices the union closed: two operands' faces are
/// not joined across one. `own_ends` are those of gaps closed before, for two faces of one operand.
#[allow(clippy::too_many_arguments)]
fn merge(
    ops: Operands<'_>,
    m: &mut Imprint,
    kept: &mut BTreeMap<FaceId, Kept>,
    crossings: &OwnCrossings,
    [ends, own_ends]: [&BTreeSet<EdgeId>; 2],
    across: MergeFaces,
    promotes: bool,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Absorbed, Vec<Joined>, Shares), BooleanError> {
    let mut set = Joins::new(kept.keys().copied());
    let facing = facing_partings(ops, m, kept, crossings, budget, stop)?;
    let mut same_surface: BTreeMap<(Side, FaceId, Side, FaceId, bool), bool> = BTreeMap::new();
    let mut touching = Touching::default();
    // Pairs of flat nets that meet, and the surface each group they joined goes on.
    let mut nets: Vec<[FaceId; 2]> = Vec::new();
    let mut grown: BTreeMap<FaceId, Surface> = BTreeMap::new();
    let zone = ops.a.resolution().zone().mm();
    let edges: Vec<EdgeId> = m.draft.edges().map(scx_brep::Edge::id).collect();
    for e in edges {
        let Some(view) = m.draft.edge(e) else {
            continue;
        };
        // A collapsed edge (a pole) is one point: faces meeting there alone stay apart.
        if matches!(view.shape(), Some(EdgeShape::Collapsed)) {
            continue;
        }
        let fins: Vec<_> = view.fins().collect();
        let (Some(f0), Some(f1), 2) = (fins.first(), fins.get(1), fins.len()) else {
            continue;
        };
        if f0.face == f1.face {
            continue;
        }
        let (Some(&k0), Some(&k1)) = (kept.get(&f0.face), kept.get(&f1.face)) else {
            continue;
        };
        if k0.both != k1.both {
            continue;
        }
        // Faces turned against each other (one material behind, the other's in front)
        // run their loops opposite ways about one normal, so they use the edge in one
        // sense; faces turned alike use it in opposite senses.
        let turned = k0.back != k1.back;
        if (f0.sense == f1.sense) != turned {
            continue;
        }
        let (Some(v0), Some(v1)) = (m.draft.face(f0.face), m.draft.face(f1.face)) else {
            continue;
        };
        let (s0, s1) = (v0.surface(), v1.surface());
        // Faces that meet only across their surface's seam are apart in uv: one face of them
        // would be two regions. Where they meet along other edges too, those join them.
        let seam = || {
            let place = |f: scx_brep::Face<'_, _>| {
                let u = f.uses().find(|u| u.record().edge == e)?;
                use_mid(u.geom())
            };
            place(v0)
                .zip(place(v1))
                .is_some_and(|(p, q)| on_seam(s0, p, q))
        };
        if (k0.side, k0.of) == (k1.side, k1.of) {
            if !seam() {
                set.join(f0.face, f1.face);
            }
            continue;
        }
        // Across the end of a crevice the union closed the two sides meet by the touch's point
        // alone: their faces in one plane stay two (#3608, [`crate::mouth::crevice_ends`]).
        let of_gap = if k0.side == k1.side { own_ends } else { ends };
        if of_gap.contains(&e) {
            continue;
        }
        // Two faces of one operand stay apart across its own edge unless asked (`PF1686`).
        // Two walls' partings within the resolution of each other go too ([`facing_partings`]).
        // One side of a fold's step may hold several operands' walls: faces of different
        // operands there bound different cells, and merge as two operands' faces do.
        if k0.side == k1.side
            && k0.cells == k1.cells
            && across == MergeFaces::KeepOperandEdges
            && !facing.contains(&e)
        {
            continue;
        }
        // On one surface, the material lies on one side where the natural normals agree and
        // the faces are turned alike, or they are opposite and the faces turned against each
        // other (a subtraction's turned piece beside a face of `a`, §14.35).
        let one_side = || {
            let normal = |f: scx_brep::Face<'_, _>| {
                let u = f.uses().find(|u| u.record().edge == e)?;
                let uv = use_mid(u.geom())?;
                f.surface().normal(uv, [Approach::Above, Approach::Above])
            };
            let (Some(n0), Some(n1)) = (normal(v0), normal(v1)) else {
                return false;
            };
            let dot = n0.as_vec().dot(n1.as_vec());
            dot.abs() >= PARALLEL && (dot < 0.0) == turned
        };
        let one = match (s0, s1) {
            // One surface, so one natural normal: turned faces have material either side.
            // Faces of two operand faces on one procedural surface (a screw wall's pieces)
            // stay as the operand had them: their joined loops would need pcurves no
            // closed form writes and the fitter has no chart for (BO32).
            _ if s0 == s1 => !turned && !matches!(s0, Surface::Procedural(_)) && !seam(),
            // A flat NURBS face beside a plane of the other operand it lies in (PF687). An
            // operand's own such edge stays, as the pin keeps every edge with no mate in the
            // other operand. The net's test comes first: it ends at the first control point
            // off the plane, so it costs a pair at an angle a few products. Reading the net
            // as the plane is geometry promotion (PF6194): with it disabled the edge stays.
            (Surface::Plane(plane), Surface::Nurbs(net))
            | (Surface::Nurbs(net), Surface::Plane(plane))
                if k0.side != k1.side && promotes =>
            {
                let (flat, on) = if matches!(s0, Surface::Plane(_)) {
                    (v1, s0)
                } else {
                    (v0, s1)
                };
                let zone = ops.a.resolution().zone();
                // as far as the face runs, past the net's knots too: there it may leave the plane
                let lies = || (flat.net_reach()).is_some_and(|r| plane.holds_over(net, &r, zone));
                plane.holds(net, zone) && one_side() && lies() && {
                    stop.check()?;
                    budget.charge(1)?;
                    takes_boundary(m, flat, on, doc)
                }
            }
            // Two different nets, one in each operand, both flat: asked once every other pair
            // is joined, as the merged face's net has to run on over the whole group
            // ([`net_over`], PF7546). Curved nets stay apart, as in the pin (`is_topological`
            // takes a surface that is no analytic one only where it is planar). perf: the
            // control points of both nets, for a pair in line at the edge.
            (Surface::Nurbs(n0), Surface::Nurbs(n1)) => {
                if k0.side != k1.side && one_side() {
                    let flat = |n: &NurbsSurface<3>, f: scx_brep::Face<'_, _>| {
                        let u = f.uses().find(|u| u.record().edge == e);
                        u.and_then(|u| use_mid(u.geom()))
                            .and_then(|uv| f.surface().normal(uv, [Approach::Above; 2]))
                            .is_some_and(|m| flat_within(n, *m, zone))
                    };
                    if flat(n0, v0) && flat(n1, v1) {
                        nets.push([f0.face, f1.face]);
                    }
                }
                false
            }
            // Coincident surfaces have parallel normals where they meet, so the normals, read
            // first, also spare the surface test for faces at an angle. Two procedural
            // records on one surface (twin walls on collinear pieces of a line, PF1560) stay
            // apart for the reason equal ones do above (BO32).
            _ if core::mem::discriminant(s0) == core::mem::discriminant(s1)
                && !matches!(s0, Surface::Procedural(_)) =>
            {
                one_side() && {
                    let rail = matches!(view.shape(), Some(EdgeShape::Curve { curve, .. })
                        if curve.as_line().is_some());
                    let key = (k0.side, k0.of, k1.side, k1.of, rail);
                    if let Some(&on) = same_surface.get(&key) {
                        on
                    } else {
                        stop.check()?;
                        budget.charge(1)?;
                        let on =
                            coincide(ops, k0, k1, rail.then_some(&mut touching), budget, stop)?;
                        same_surface.insert(key, on);
                        on
                    }
                }
            }
            _ => false,
        };
        if one {
            set.join(f0.face, f1.face);
        }
    }
    for [f, g] in nets {
        stop.check()?;
        let roots = [set.root(f), set.root(g)];
        if roots[0] == roots[1] {
            continue;
        }
        let group: Vec<FaceId> = kept
            .keys()
            .copied()
            .filter(|&x| roots.contains(&set.root(x)))
            .collect();
        let survivor = survivor_of(m, kept, &group).ok_or_else(defect)?;
        if let Some(on) = net_over(ops, m, kept, &group, survivor, zone, doc, budget, stop)? {
            set.join(f, g);
            grown.insert(survivor, on);
        }
    }
    let mut absorbed = Absorbed::new();
    let mut joined = Vec::new();
    let mut shares = Shares::new();
    for faces in set.groups().into_iter().filter(|g| g.len() > 1) {
        stop.check()?;
        let survivor = survivor_of(m, kept, &faces).ok_or_else(defect)?;
        if let Some(on) = grown.remove(&survivor) {
            m.draft
                .edit_face(survivor, |r| r.surface = on)
                .ok_or_else(defect)?;
        }
        if !m.bridged.is_empty() {
            joined.push(joined_of(m, &faces, survivor));
        }
        // An edge of a face absorbed goes onto the survivor's surface, up to the coincidence from its
        // own: what it states holds there too before its use is written (PF8592).
        let on = m.draft.face(survivor).ok_or_else(defect)?.surface().clone();
        // Read once: which faces lie on it, for every step below.
        let frame = frame::Frame::read(m, &faces, survivor, kept, budget, stop)?;
        let mut moved: BTreeSet<EdgeId> = BTreeSet::new();
        for &f in &faces {
            if !frame.holds(f) {
                moved.extend(edges_of(m, f));
            }
        }
        for e in moved {
            standing::restate(&mut m.draft, e, &on, zone, budget, stop)?;
        }
        let loops = splice(
            ops, m, &faces, survivor, kept, &frame, doc, zone, budget, stop,
        )?;
        let mut made_of = Vec::with_capacity(faces.len());
        for &f in &faces {
            if f != survivor {
                let rec = m.draft.merge_face(f, survivor).ok_or_else(defect)?;
                let k = kept.remove(&f).ok_or_else(defect)?;
                absorbed.insert(f, (survivor, k.side, k.of));
                made_of.push(Share {
                    id: f,
                    of: (k.side, k.of),
                    rec,
                });
            }
        }
        let (was, sides) = (m.draft)
            .edit_face(survivor, |r| {
                (core::mem::replace(&mut r.loops, loops), r.sides)
            })
            .ok_or_else(defect)?;
        // read where the face is parted again, which a flat one alone is ([`closed_gap`])
        if matches!(on, Surface::Plane(_)) {
            let k = kept.get(&survivor).ok_or_else(defect)?;
            made_of.push(Share {
                id: survivor,
                of: (k.side, k.of),
                rec: FaceRecord::new(on, sides, was),
            });
            shares.insert(survivor, made_of);
        }
    }
    Ok((absorbed, joined, shares))
}

/// The face of the group `faces`, in order of id, whose surface the merged face goes on: a plane
/// before a NURBS face lying in it, then a face of `a`, then the first.
fn survivor_of(m: &Imprint, kept: &BTreeMap<FaceId, Kept>, faces: &[FaceId]) -> Option<FaceId> {
    faces.iter().copied().min_by_key(|f| {
        let plane = m
            .draft
            .face(*f)
            .is_some_and(|v| matches!(v.surface(), Surface::Plane(_)));
        let of_a = kept.get(f).is_some_and(|k| k.side == Side::A);
        (!plane, !of_a)
    })
}

/// A surface run on over a group of faces, and how far at most each face that was not on it is
/// from it ([`net_over`]).
type RunOn = (Surface, Vec<(FaceId, f64)>);

/// The surface of `survivor` run on over every face of `faces` (PF7546), as the pin extends the
/// covering surface (`cover_other_coincident_face`): each face's own surface, over the whole of
/// its uv box, is proved to lie within `tol` of it (the zone, as a net beside a plane is held to
/// it, PF687) with its material on the same side
/// ([`Surface::continued_along`]), and its loops can be written on it. `None` where one is not,
/// and the faces then stay as the operands had them.
///
/// The surfaces are compared as they are: no plane is read off a net, so the answer is the same
/// with geometry promotion off (PF6194). A plane is the survivor only where the group already
/// had one, which it has beside a net under promotion alone.
// perf: one proof (a box per pair of spans), two where a bilinear net grew, and one writing of the
// loops per face of a group that two flat nets join; no other merge pays for it.
#[allow(clippy::too_many_arguments)]
fn net_over(
    ops: Operands<'_>,
    m: &Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    faces: &[FaceId],
    survivor: FaceId,
    tol: f64,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, BooleanError> {
    let own = m.draft.face(survivor).ok_or_else(defect)?.surface();
    let back = |f: FaceId| kept.get(&f).map(|k| k.back);
    let mut run_on = |from: &Surface| -> Result<Option<RunOn>, BooleanError> {
        let mut on = from.clone();
        let mut moved = Vec::new();
        for &f in faces {
            let v = m.draft.face(f).ok_or_else(defect)?;
            if v.surface() == from && back(f) == back(survivor) {
                continue;
            }
            let Some(region) = v.uv_box() else {
                return Ok(None);
            };
            let facing = if back(f) == back(survivor) {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            on = match on.continued_facing(v.surface(), &region, facing, tol, budget, stop) {
                Ok(Some(c)) => {
                    moved.push((f, c.apart));
                    c.surface
                }
                Err(SurfaceError::Exhausted(e)) => return Err(e.into()),
                Err(SurfaceError::Stopped) => return Err(BooleanError::Cancelled),
                // not proved
                Ok(None) | Err(_) => return Ok(None),
            };
        }
        Ok(Some((on, moved)))
    };
    let Some((mut on, mut moved)) = run_on(own)? else {
        return Ok(None);
    };
    // A net of one bilinear span is written as one again, as it was given: the spans the growth
    // added say nothing, and the reading of the result's nets as planes ([`crate::analytics`])
    // takes a net of one span alone. It is a net of its own, so every face is proved on it.
    if let Some(one) = one_span(own, &on) {
        let Some(whole) = run_on(&one)? else {
            return Ok(None);
        };
        (on, moved) = whole;
    }
    // A hundred or two ulps of the farthest coordinate, the records' own rounding, as the blend's
    // merge onto a net allows (`made_merge::net_cover`), and never more than a thousandth of the
    // zone: far from the origin that rounding passes the zone, and such a shift is a real one.
    let rounding = (192.0 * f64::EPSILON * ops.size()).min(1e-3 * tol);
    let mut group: Option<BTreeSet<FaceId>> = None;
    for &(f, by) in &moved {
        let sizes = [rounding, tol];
        let group = group.get_or_insert_with(|| faces.iter().copied().collect());
        // beside a shallow wall, or at a shallow line of two, even a rounding goes far
        if by > 0.0
            && !(net_edges_stay(m, group, f, &on, by, sizes, budget, stop)?
                && net_corners_stay(m, (faces, group), f, &on, by, sizes, budget)?)
        {
            return Ok(None);
        }
    }
    for &f in faces {
        budget.charge(1)?;
        let v = m.draft.face(f).ok_or_else(defect)?;
        // a side of one net that is a point is none of the net it would go on
        let pole =
            matches!(on, Surface::Nurbs(_)) && v.uses().any(|u| is_collapsed(m, u.record().edge));
        if pole || !takes_boundary(m, v, &on, doc) {
            return Ok(None);
        }
    }
    Ok(Some(on))
}

/// Whether no edge of the face `f` moves past `tol` where `f` goes onto the flat net `on`, at most
/// `by` away: [`edge_stays`] at every face beside `f` but those of the `group`, which go onto
/// `on` too.
#[allow(clippy::too_many_arguments)]
fn net_edges_stay(
    m: &Imprint,
    group: &BTreeSet<FaceId>,
    f: FaceId,
    on: &Surface,
    by: f64,
    [rounding, tol]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let face = m.draft.face(f).ok_or_else(defect)?;
    for u in face.uses() {
        let edge = m.draft.edge(u.record().edge).ok_or_else(defect)?;
        for (x, fin) in edge.uses().zip(edge.fins()) {
            if group.contains(&fin.face) {
                continue;
            }
            let x = x.ok_or_else(defect)?;
            let beside = m.draft.face(fin.face).ok_or_else(defect)?;
            let along = ((beside.surface(), beside.uv_box()), &x.record().geom);
            if !edge_stays(on, along, by, [rounding, tol], budget, stop)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether no corner of the face `f` moves past `tol` where `f` goes onto the flat net `on`, at most
/// `by` away ([`corner_stays`]): at each vertex of `f`, for every two uses there of faces outside
/// the group `faces`. Each wall alone may stand steep on `on` and the line the two meet in lie
/// almost along it, and the corner goes along that line ([`net_edges_stay`] does not see it).
///
/// The walls at the two ends of one sector of the group's faces make the corner of the merged face
/// there, so they place it together. Two others do that only by the edges between them, each asked
/// with the two walls it parts.
// perf: one scan of the draft's edges, then one box for each use at a vertex.
fn net_corners_stay(
    m: &Imprint,
    (faces, group): (&[FaceId], &BTreeSet<FaceId>),
    f: FaceId,
    on: &Surface,
    by: f64,
    [rounding, tol]: [f64; 2],
    budget: &mut Budget,
) -> Result<bool, BooleanError> {
    let Some(n) = flat_normal(on, rounding) else {
        return Ok(false);
    };
    let face = m.draft.face(f).ok_or_else(defect)?;
    let mut walls: BTreeMap<VertexId, Vec<Beside<'_>>> = BTreeMap::new();
    for u in face.uses() {
        walls.entry(u.start().ok_or_else(defect)?.id()).or_default();
    }
    let mut sectors: BTreeMap<VertexId, Vec<BTreeSet<EdgeId>>> = BTreeMap::new();
    for &g in faces {
        for lp in m.draft.face(g).ok_or_else(defect)?.loops() {
            let uses: Vec<_> = lp.uses().collect();
            for (into, out) in uses.iter().cycle().skip(uses.len().max(1) - 1).zip(&uses) {
                budget.charge(1)?;
                let v = out.start().ok_or_else(defect)?.id();
                if walls.contains_key(&v) {
                    let mut sector = BTreeSet::from([into.record().edge, out.record().edge]);
                    let of_v = sectors.entry(v).or_default();
                    of_v.retain(|s| {
                        let apart = s.is_disjoint(&sector);
                        if !apart {
                            sector.extend(s);
                        }
                        apart
                    });
                    of_v.push(sector);
                }
            }
        }
    }
    for edge in m.draft.edges() {
        budget.charge(1)?;
        let ends = [edge.start(), edge.end()].map(|v| v.map(scx_brep::Vertex::id));
        for (last, v) in ends.into_iter().enumerate() {
            let Some(at) = walls.get_mut(&v.ok_or_else(defect)?) else {
                continue;
            };
            for (x, fin) in edge.uses().zip(edge.fins()) {
                if group.contains(&fin.face) {
                    continue;
                }
                let x = x.ok_or_else(defect)?;
                let beside = m.draft.face(fin.face).ok_or_else(defect)?;
                let UseGeom::Pcurve { curve, interval } = &x.record().geom else {
                    return Ok(false);
                };
                let t = if last == 1 {
                    interval.max()
                } else {
                    interval.min()
                };
                let along = match edge.shape().ok_or_else(defect)? {
                    EdgeShape::Curve { curve, .. } => Some((curve, t, last == 1)),
                    EdgeShape::Collapsed => None,
                };
                at.push(Beside {
                    wall: ((beside.surface(), beside.uv_box()), curve.point(t)),
                    face: fin.face,
                    edge: edge.id(),
                    along,
                    of_group: edge.fins().any(|x| group.contains(&x.face)),
                });
            }
        }
    }
    let high = [by, rounding];
    for (v, at) in &walls {
        let about: Vec<_> = at
            .iter()
            .map(|w| wall_normal(&w.wall, [rounding, tol]))
            .collect();
        let sectors = sectors.get(v).map_or(&[][..], Vec::as_slice);
        for (i, (a, p)) in at.iter().zip(&about).enumerate() {
            for (b, q) in at.iter().zip(&about).skip(i + 1) {
                budget.charge(1)?;
                let (Some(p), Some(q)) = (p, q) else {
                    return Ok(false);
                };
                // two edges of one face that end at one place of its surface: one wall, no line
                let holds = |n: &Normals, w: &Beside<'_>| n.over.contains_point(w.wall.1, 0.0);
                if a.face == b.face && holds(p, b) && holds(q, a) {
                    continue;
                }
                if !corner_stays(n, [p, q], a.meets(b, at, sectors), high, tol) {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// A use of a face outside the group at a vertex of it.
struct Beside<'a> {
    /// The face, and the vertex's image on it.
    wall: (On<'a>, Point2),
    face: FaceId,
    edge: EdgeId,
    /// The edge's end there; `None` for a collapsed edge.
    along: Option<End<'a>>,
    /// Whether the edge bounds a face of the group too.
    of_group: bool,
}

/// An edge's end: its curve, the parameter there and whether the edge ends there.
type End<'a> = (&'a Curve, f64, bool);

/// What two walls at a vertex have to do with each other, where no line of theirs is steep.
#[derive(Clone, Copy)]
enum Meet<'a> {
    /// They share an edge that starts or ends at the vertex and bounds no face of the group.
    Edge(End<'a>),
    /// They place no corner of the merged face as a pair: two uses of one face, or two walls with
    /// others between them, or with an edge between them that is asked by itself.
    Apart,
    /// They bound the merged face on the two sides of the vertex, and nothing else says where
    /// they meet.
    Corner,
}

impl<'a> Beside<'a> {
    /// How this use meets `other` among the uses `at` their vertex, round which the group's faces
    /// fill `sectors`, each by its edges.
    fn meets(&self, other: &Self, at: &[Self], sectors: &[BTreeSet<EdgeId>]) -> Meet<'a> {
        let shared = |a: &Self, b: &Self| a.edge == b.edge && !a.of_group;
        if shared(self, other) {
            return self.along.map_or(Meet::Corner, Meet::Edge);
        }
        let by_an_edge = || {
            let of = |f: FaceId| at.iter().filter(move |w| w.face == f);
            of(self.face).any(|a| of(other.face).any(|b| shared(a, b)))
        };
        let one_sector = || {
            sectors
                .iter()
                .any(|s| s.contains(&self.edge) && s.contains(&other.edge))
        };
        if self.face == other.face || !one_sector() || by_an_edge() {
            Meet::Apart
        } else {
            Meet::Corner
        }
    }
}

/// A face's surface and the box of the face on it.
type On<'a> = (&'a Surface, Option<Extent2d>);

/// The normals of a wall over every way of twice `tol` from its point ([`normal_about`]).
fn wall_normal((on, uv): &(On<'_>, Point2), [rounding, tol]: [f64; 2]) -> Option<Normals> {
    normal_about(
        on.0,
        &read_inside(*on, *uv, rounding)?,
        exactly2(*uv),
        [2.0 * tol, rounding],
    )
}

/// Whether the corner of two walls, each by its [`wall_normal`], with a flat of normal `n` stays
/// within `tol` where the flat goes `by` away, itself flat to `rounding`.
///
/// The corner goes along the line the walls, run on, meet in: the height falls along it by the
/// projection of `n` on its unit direction, which is bounded over boxes of both walls that hold
/// every way of twice `tol` from the corner. What is left out of the walls ([`read_inside`]) moves
/// the corner by its own length over the sine of the angle between them, which has to be within
/// `rounding`.
///
/// Two walls that run on in each other (the two sides of a wall's seam, a round and what it is
/// tangent to), so that over that way they part by less than a thousandth of `tol`, meet in no such
/// line. The edge they share is then the line, run on. Two that share none place the corner
/// together or not ([`Meet`]), and where they do it is not proved.
///
/// A wall that runs on in the flat itself smoothly has no steep line here, and is a no: a sine of
/// 5e-10 is no sign of a tangent join, as a plane at that angle crosses the flat, and there a shift
/// of 1e-13 moves the corner by 2e-4.
fn corner_stays(
    n: Vec3,
    [p, q]: [&Normals; 2],
    meet: Meet<'_>,
    [by, rounding]: [f64; 2],
    tol: f64,
) -> bool {
    let way = 2.0 * tol;
    let n = exactly(n);
    // twice for the flat's own thickness, once for what of the walls is left out
    let high = Ivl::from(by) + Ivl::from(3.0 * rounding);
    let falls =
        |d: Vec3<Ivl>| (Ivl::from(tol) * Ivl::from(n.dot(d).mig())).lo >= (high * d.norm()).hi;
    let d = p.normal.cross(q.normal);
    let both = p.normal.norm() * q.normal.norm();
    let left_out = (Ivl::from(p.left_out) + Ivl::from(q.left_out)) * both;
    if falls(d) && left_out.hi <= (Ivl::from(rounding) * d.norm()).lo {
        return true;
    }
    if (Ivl::from(way) * d.norm()).hi > (Ivl::from(1e-3 * tol) * both).lo {
        return false;
    }
    let (curve, t, ends) = match meet {
        Meet::Edge(end) => end,
        Meet::Apart => return true,
        Meet::Corner => return false,
    };
    let side = if ends {
        Approach::Below
    } else {
        Approach::Above
    };
    let Some(speed) = curve.jet::<1>(t, side).d.first().map(|d| d.length()) else {
        return false;
    };
    let Some((e, step)) = widened(Ivl::from(t), 2.0 * way / speed) else {
        return false;
    };
    let (before, after) = (Ivl::new(e.min(), t), Ivl::new(t, e.max()));
    let (inside, past) = if ends {
        (before, after)
    } else {
        (after, before)
    };
    [
        curve.enclose_derivs_over::<1>(inside),
        curve.enclose_derivs_continued::<1>(past),
    ]
    .iter()
    .all(|j| {
        let [c] = j.d;
        (Ivl::from(step) * c.norm()).lo >= way && falls(c)
    })
}

/// The normal of `on` where it is flat to `rounding`.
fn flat_normal(on: &Surface, rounding: f64) -> Option<Vec3> {
    match on {
        Surface::Plane(p) => Some(*p.frame().z()),
        Surface::Nurbs(net) => on
            .normal(net.domain().evaluate(0.5, 0.5), [Approach::Above; 2])
            .map(|n| *n)
            .filter(|n| flat_within(net, *n, rounding)),
        _ => None,
    }
}

fn exactly(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

fn exactly2(p: Point2) -> Point2<Ivl> {
    Point2::new(Ivl::from(p.x), Ivl::from(p.y))
}

/// How a face is read at a point of its boundary: from its own side.
struct ReadInside {
    /// The box of the face on its surface.
    whole: Option<Extent2d>,
    /// The same without what looks like a sliver at its ends; [`left_out`] proves that it is one.
    own: Option<Extent2d>,
    /// The point, in `own`.
    at: Point2,
    /// The side of `at` the face lies on, in each direction.
    from: [Approach; 2],
}

/// The reading of `face`, a box on `s`, at its boundary point `at`.
///
/// A face that ends at a crease of its net ends within the rounding of the knot, not on it: the
/// last few ulps of its box can lie on the next span, which is another wall, and no span to run on
/// (its polynomial, run on over a billion times its length, encloses nothing). So a stretch of the
/// box past its last knot that by the partials here is shorter than `rounding` is left out. That is
/// a guess, as the partials of a span can change along it: whoever reads the wall without the
/// stretch asks [`left_out`] for its length.
///
/// `None` where the surface has no partials there, or the box of a face on a closed net passes the
/// net's cut at all: only one side of the cut would be read.
fn read_inside((s, face): On<'_>, at: Point2, rounding: f64) -> Option<ReadInside> {
    let Some(net) = s.exact_net() else {
        let Some(own) = face else {
            return Some(ReadInside {
                whole: None,
                own: None,
                at,
                from: [Approach::Above; 2],
            });
        };
        return Some(ReadInside::of(own, own, at));
    };
    // the longer of its two sides' partials, along each direction
    let (below, above) = (
        s.jet::<1>(at, [Approach::Below; 2]),
        s.jet::<1>(at, [Approach::Above; 2]),
    );
    let speed = |i, j| Some(below.get(i, j)?.length().max(above.get(i, j)?.length()));
    let d = net.domain();
    let face = face.unwrap_or(d);
    let own = |axis, f: Extent1d, d: Extent1d, speed: f64| {
        let sliver = |a: f64, b: f64| (b - a) * speed <= rounding;
        let (lo, hi) = (f.min().max(d.min()), f.max().min(d.max()));
        if net.period(axis).is_some() && (f.min() < lo || hi < f.max()) {
            return None;
        }
        let knots = net.knot_vector(axis).knots();
        let last = knots.iter().rev().filter(|&&k| k < hi);
        let first = knots.iter().filter(|&&k| k > lo);
        let to = last.take_while(|&&k| sliver(k, hi)).last().unwrap_or(&hi);
        let from = first.take_while(|&&k| sliver(lo, k)).last().unwrap_or(&lo);
        Some((Extent1d::new(lo, hi)?, Extent1d::new(*from, *to)?))
    };
    let u = own(
        ParamAxis::U,
        face.x_interval(),
        d.x_interval(),
        speed(1, 0)?,
    )?;
    let v = own(
        ParamAxis::V,
        face.y_interval(),
        d.y_interval(),
        speed(0, 1)?,
    )?;
    let whole = Extent2d::from_intervals(u.0, v.0);
    Some(ReadInside::of(
        whole,
        Extent2d::from_intervals(u.1, v.1),
        at,
    ))
}

impl ReadInside {
    fn of(whole: Extent2d, own: Extent2d, at: Point2) -> Self {
        let side = |e: Extent1d, t: f64| {
            let t = t.clamp(e.min(), e.max());
            let below = t - e.min() > e.max() - t;
            (
                t,
                if below {
                    Approach::Below
                } else {
                    Approach::Above
                },
            )
        };
        let ((x, u), (y, v)) = (side(own.x_interval(), at.x), side(own.y_interval(), at.y));
        Self {
            whole: Some(whole),
            own: Some(own),
            at: Point2::new(x, y),
            from: [u, v],
        }
    }
}

/// `s` over the parameters `over` and maybe more, run on where they pass the end of `own`, the box
/// of the face on it ([`read_inside`]). Of a net only the face's own piece about them (`room` more
/// each way) is run on, by its own polynomial: past a crease of the net another wall stands. The
/// caller's bound over `over` is what shows that the piece does not fold there, where
/// [`Surface::grown_over`] would prove it of the whole net, however long. `None` where it has no
/// such continuation.
fn run_on_about(s: &Surface, own: Option<Extent2d>, over: Extent2d, room: Vec2) -> Option<Surface> {
    if let (Some(net), Some(own)) = (s.exact_net(), own) {
        if over.is_contained_by(&own, 0.0) {
            return Some(s.clone());
        }
        let near = over.expanded_vec(room)?;
        let (u, v) = (
            near.x_interval().intersect(own.x_interval())?,
            near.y_interval().intersect(own.y_interval())?,
        );
        let piece = net.restrict(&Extent2d::from_intervals(u, v)).ok()?;
        let to = piece.domain().union(over);
        return Some(extend(&Surface::Nurbs(Arc::new(piece)), to).ok()?.surface);
    }
    if let Ok(Growth::Over { surface, .. }) = s.grown_over(over) {
        Some(surface)
    } else {
        None
    }
}

/// A box of a wall's normals `S_u x S_v`, and how long what [`read_inside`] left out of the wall is
/// at most.
struct Normals {
    /// The parameters they are over.
    over: Extent2d,
    normal: Vec3<Ivl>,
    left_out: f64,
}

/// A bound on how far apart, over the parameters `over`, the wall `s` of `read` and the one its
/// part `read.own` runs on as can lie: over each stretch left out that `over` meets, as wide as
/// `over` across it, the longest way over the stretch on the wall and the longest on the one run on
/// (`run_on`, its partials over `over`), for both directions together. 0 where `over` meets none;
/// `None` where the wall has no enclosure there.
// perf: nothing but for a net's face that ends in a sliver at the point asked about.
fn left_out(
    s: &Surface,
    read: &ReadInside,
    over: Extent2d,
    room: Vec2,
    run_on: (Vec3<Ivl>, Vec3<Ivl>),
) -> Option<f64> {
    let (Some(whole), Some(own), Some(net)) = (read.whole, read.own, s.exact_net()) else {
        return Some(0.0);
    };
    let domain = net.domain();
    let mut sum = Ivl::from(0.0);
    for axis in [ParamAxis::U, ParamAxis::V] {
        let on_u = axis == ParamAxis::U;
        let along = |e: Extent2d| if on_u { e.x_interval() } else { e.y_interval() };
        let with = |strip: Extent1d, e: Extent2d| {
            if on_u {
                Extent2d::from_intervals(strip, e.y_interval())
            } else {
                Extent2d::from_intervals(e.x_interval(), strip)
            }
        };
        let (w, o, asked) = (along(whole), along(own), along(over));
        for (a, b) in [(w.min(), o.min()), (o.max(), w.max())] {
            if a >= b || asked.max() < a || b < asked.min() {
                continue;
            }
            let strip = Extent1d::new(a, b)?;
            let across = with(strip, over);
            // the strip on its own span, run on across it alone: a piece cut as narrow as the strip
            // has no partials left but rounding
            let spans = with(along(domain), whole);
            let (su, sv) = run_on_about(s, Some(spans), across, room)?.partials_over(across)?;
            let (d, e) = if on_u { (su, run_on.0) } else { (sv, run_on.1) };
            sum = sum + (Ivl::from(b) - Ivl::from(a)) * (d.norm() + e.norm());
        }
    }
    Some(sum.hi)
}

/// `p` with `room` more at each end, both ends rounded outward, and the room there really is from
/// the nearer end of `p`, rounded down. Far from the origin of the parameters `room` can be less
/// than half the step between two numbers, and an end moved by it in plain rounding stays where it
/// was: nothing about `p` would be read, and all of `room` be trusted (review 1299S).
fn widened(p: Ivl, room: f64) -> Option<(Extent1d, f64)> {
    let e = Extent1d::new((p.lo - room).next_down(), (p.hi + room).next_up())?;
    let below = Ivl::from(p.lo) - Ivl::from(e.min());
    let above = Ivl::from(e.max()) - Ivl::from(p.hi);
    Some((e, below.lo.min(above.lo)))
}

/// The normal `S_u x S_v` of `s` over a box of its parameters that holds `p` and every way on `s`
/// of length `way` from there, on `s` run on where the box passes the face's end
/// ([`run_on_about`]); `read` is a point in `p`. `None` where that is not proved, or what was left
/// out of the face there ([`left_out`]) is not proved to be within `rounding`.
fn normal_about(
    s: &Surface,
    read: &ReadInside,
    p: Point2<Ivl>,
    [way, rounding]: [f64; 2],
) -> Option<Normals> {
    let jet = s.jet::<1>(read.at, read.from);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    // `w = su du + sv dv` gives `|du| <= |w| |sv| / |su x sv|`: the room for the way by the
    // partials at `at`, doubled, and held to the box's own below
    let room = Vec2::new(sv.length(), su.length()) * (2.0 * way / su.cross(sv).length());
    let ((u, u_room), (v, v_room)) = (widened(p.x, room.x)?, widened(p.y, room.y)?);
    let box_ = Extent2d::from_intervals(u, v);
    let (su, sv) = run_on_about(s, read.own, box_, room)?.partials_over(box_)?;
    let normal = su.cross(sv);
    let holds = |room: f64, other: Vec3<Ivl>| {
        (Ivl::from(room) * normal.norm()).lo >= (Ivl::from(way) * other.norm()).hi
    };
    if !(holds(u_room, sv) && holds(v_room, su)) {
        return None;
    }
    let left_out = left_out(s, read, box_, room, (su, sv))?;
    (left_out <= rounding).then_some(Normals {
        over: box_,
        normal,
        left_out,
    })
}

/// Pieces of one edge [`edge_stays`] reads before it gives up. An edge a face leaves at one angle
/// takes one, or one for each stretch over which a curved wall turns; running out is a no.
const EDGE_PIECES: u64 = 256;

/// Whether the whole of an edge, `image` on the surface `beside`, stays within `tol` where the face
/// it bounds goes onto the flat `on`, at most `by` away.
///
/// The edge goes to where `beside` meets `on`. From a point of it, on the way straight up `beside`
/// towards `on`, the height off `on` falls by the sine of the angle between the two for each unit
/// of the way: where that sine is nowhere under `by / tol` as far as the way can go, it is no
/// longer than `tol`. One angle does not speak for an edge (a twisted wall square enough at its
/// middle can lie almost along `on` at an end), so the sine is bounded over boxes of `beside`'s
/// parameters that hold the whole edge, its ends too, and every way of twice `tol` from it (the
/// image itself lies within the zone of the edge). A box past the end of `beside` is read on
/// `beside` run on ([`run_on_about`]), as it is where the two then meet.
///
/// No, where that is not proved: beside a face that runs on in `on` smoothly, one whose partials
/// have no enclosure, and at a pole.
fn edge_stays(
    on: &Surface,
    (beside, image): (On<'_>, &UseGeom),
    by: f64,
    [rounding, tol]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(n), UseGeom::Pcurve { curve, interval }) = (flat_normal(on, rounding), image) else {
        return Ok(false);
    };
    let n = exactly(n);
    // `on` is within `rounding` of one plane, on either side of it, and as much of `beside` may be
    // left out ([`read_inside`])
    let high = Ivl::from(by) + Ivl::from(3.0 * rounding);
    let steep = |normal: Vec3<Ivl>| {
        (Ivl::from(tol) * n.cross(normal).norm()).lo >= (high * normal.norm()).hi
    };
    let mut own = Budget::new(EDGE_PIECES);
    let mut left = vec![(interval.min(), interval.max())];
    while let Some((a, b)) = left.pop() {
        stop.check().map_err(|_| BooleanError::Cancelled)?;
        budget.charge(1)?;
        if own.charge(1).is_err() {
            return Ok(false);
        }
        let mid = 0.5 * (a + b);
        let Some(read) = read_inside(beside, curve.point(mid), rounding) else {
            return Ok(false);
        };
        let jet = beside.0.jet::<1>(read.at, read.from);
        let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) else {
            return Ok(false);
        };
        let at = su.cross(sv);
        // no shorter piece says more of this point
        if !steep(exactly(at)) {
            return Ok(false);
        }
        let p = curve.enclose_over(a, b);
        let about = normal_about(beside.0, &read, p, [2.0 * tol, rounding]);
        if about.is_some_and(|a| steep(a.normal)) {
            continue;
        }
        if !(a < mid && mid < b) {
            return Ok(false);
        }
        left.extend([(a, mid), (mid, b)]);
    }
    Ok(true)
}

/// How far past the domain it needs [`one_span`]'s net goes, as a share of its length: past the
/// rounding of a face's image on it, so that a face that ends at the net's own side is inside and
/// the net does not grow again. It places a side of a net no face reaches, and decides nothing.
const PAST_FACES: f64 = 1e-6;

/// The bilinear net of one span over the domain of `grown` and a hair past it ([`PAST_FACES`]),
/// where `grown` continues the net `own` and that is of this form itself; `None` for any other, and
/// where nothing grew.
pub(crate) fn one_span(own: &Surface, grown: &Surface) -> Option<Surface> {
    let (Surface::Nurbs(own), Surface::Nurbs(net)) = (own, grown) else {
        return None;
    };
    let single = |n: &NurbsSurface<3>| (n.points().nrows(), n.points().ncols()) == (2, 2);
    if own.is_rational() || !single(own) || single(net) {
        return None;
    }
    let d = net.domain();
    let (u, v) = (
        d.x_interval().expanded_relative(PAST_FACES)?,
        d.y_interval().expanded_relative(PAST_FACES)?,
    );
    let knots = |i: Extent1d| KnotVector::new(1, vec![i.min(), i.min(), i.max(), i.max()]).ok();
    let corners = [
        (u.min(), v.min()),
        (u.min(), v.max()),
        (u.max(), v.min()),
        (u.max(), v.max()),
    ]
    .map(|(u, v)| grown.point(Point2::new(u, v)))
    .map(|p| [p.x, p.y, p.z]);
    let points = Net::new(2, 2, corners.to_vec()).ok()?;
    let one = NurbsSurface::new(knots(u)?, knots(v)?, points, None).ok()?;
    Some(Surface::Nurbs(Arc::new(one)))
}

/// The lines that part two crossing walls at one place of the document (PF6253): each parts a
/// wall of one operand into two of its faces, the walls are decided to cross in two lines
/// ([`OwnCrossings`]), and a line that parts the other wall in the result, or is its seam
/// there, comes within the reach of it.
///
/// What two rods sunk 1e-5 share is a lens as thin as that. Its walls both parted there, the
/// partings' ends are two vertices nearer each other than the resolution, on two edges. One
/// vertex, or one line, cannot stand for both: it would pinch the lens. A parting is no place of
/// the shape (its wall is one cylinder across it), so one that runs beside the other wall goes,
/// and no point of the result moves: both in what the rods share, whichever is first; in one
/// rod less a shorter one, the shorter's, inside the notch, where the longer's runs on past it
/// and stays. A parting that comes near none of the other's stays, as the operand had it.
///
/// Only an edge that runs beside the other wall over its whole length goes ([`Parting::beside`]).
/// Inside the lens the shorter wall's ends cut the longer one's parting; just outside it, where
/// the walls still stand within the reach, nothing does, and the longer one's is one edge that runs
/// on past them: it stays whole.
// perf: one pass over the draft's edges where some pair of walls crosses in two lines, and the
// distance of each two partings of one pair; charged by the edge, the pair and the two.
fn facing_partings(
    ops: Operands<'_>,
    m: &Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    crossings: &OwnCrossings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, BooleanError> {
    let mut out = BTreeSet::new();
    if crossings.is_empty() {
        return Ok(out);
    }
    let mut partings: BTreeMap<usize, [Vec<Parting>; 2]> = BTreeMap::new();
    for e in m.draft.edges() {
        budget.charge(1)?;
        let Some(EdgeShape::Curve { curve, interval }) = e.shape() else {
            continue;
        };
        if curve.as_line().is_none() {
            continue;
        }
        let mut fins = e.fins().map(|f| f.face);
        let (Some(f0), Some(f1), None) = (fins.next(), fins.next(), fins.next()) else {
            continue;
        };
        let (Some(k0), Some(k1)) = (kept.get(&f0), kept.get(&f1)) else {
            continue;
        };
        // two pieces of one operand face are one face of the result, and the line between them goes
        if k0.side != k1.side || (k0.of == k1.of && f0 != f1) {
            continue;
        }
        for i in crossings.parting(k0.side, [k0.of, k1.of]) {
            budget.charge(1)?;
            let [a, b] = partings.entry(i).or_default();
            let of = match k0.side {
                Side::A => a,
                Side::B => b,
            };
            let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
            of.push(Parting {
                edge: e.id(),
                ends,
                beside: crossings.beside(i, ends),
                accuracy: e.accuracy().map(|r| r.acc),
            });
        }
    }
    for [a, b] in partings.values() {
        for p in a {
            for q in b {
                stop.check()?;
                budget.charge(1)?;
                if p.gap(q) <= ops.coincidence(p.accuracy, q.accuracy) {
                    out.extend([p, q].iter().filter(|x| x.beside).map(|x| x.edge));
                }
            }
        }
    }
    Ok(out)
}

/// A straight edge that parts a wall ([`facing_partings`]).
struct Parting {
    edge: EdgeId,
    ends: [Point3; 2],
    /// Whether the whole of it runs at the heights both walls share.
    beside: bool,
    accuracy: Option<Accuracy>,
}

impl Parting {
    /// How near this parting and `o`, parallel to rounding, come: the least distance of an end of
    /// one from the other.
    fn gap(&self, o: &Self) -> f64 {
        let from = |p: Point3, [a, b]: [Point3; 2]| scx_num::line::distance_to_segment(p, a, b);
        let ours = self.ends.map(|p| from(p, o.ends));
        let theirs = o.ends.map(|p| from(p, self.ends));
        ours.into_iter().chain(theirs).fold(f64::INFINITY, f64::min)
    }
}

/// The edges `f`'s loops use in the draft, an edge once per use.
fn edges_of(m: &Imprint, f: FaceId) -> Vec<EdgeId> {
    m.draft
        .face(f)
        .map_or_default(|v| v.uses().map(|u| u.record().edge).collect())
}

/// The [`Joined`] of the group `faces` the merge is about to make one face, `survivor`.
fn joined_of(m: &Imprint, faces: &[FaceId], survivor: FaceId) -> Joined {
    let members: BTreeSet<FaceId> = faces.iter().copied().collect();
    let inner: BTreeSet<EdgeId> = faces
        .iter()
        .flat_map(|&f| edges_of(m, f))
        .filter(|&e| {
            m.draft
                .edge(e)
                .is_some_and(|v| v.fins().all(|fin| members.contains(&fin.face)))
        })
        .collect();
    let mut moved: Vec<EdgeId> = faces
        .iter()
        .filter(|&&f| f != survivor)
        .flat_map(|&f| edges_of(m, f))
        .filter(|e| !inner.contains(e))
        .collect();
    moved.sort_unstable();
    moved.dedup();
    Joined {
        inner,
        moved,
        survivor,
    }
}

/// Whether the surfaces of two kept faces' operand faces coincide over their uv boxes.
///
/// The merge does not depend on which face is met first. For two planes each face's box is
/// tested on the other's plane: two planes a hair apart in
/// angle are one over a short face's box and apart over a long one's (PF2592, a sweep's run
/// carried 0.008 mm past a corner of 2.3e-5 rad beside the next run's 30 mm wall, 6.9e-4 mm
/// off at its far end), and one merged face would be written on the survivor's plane and
/// miss the other's far edge. Two cylinders that meet along a line (`rail`) must keep their
/// plane tangencies (#1983). Where they meet across the axis they run on from each other over
/// one turn, and one face stands for both as for any two copies a hair apart.
/// Every kind but planes is asked both ways round and both must answer
/// coincident (PF2605 made the cone pair's one-cone test independent of the order), so for
/// them the second ask only confirms.
///
/// # Errors
///
/// [`Operands::closed_form`]'s: a coincidence reach that is no accuracy (PF1657).
fn coincide(
    ops: Operands<'_>,
    k0: Kept,
    k1: Kept,
    rail: Option<&mut Touching>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(f0), Some(f1)) = (ops.of(k0.side).face(k0.of), ops.of(k1.side).face(k1.of)) else {
        return Ok(false);
    };
    let (Some(u0), Some(u1)) = (f0.uv_box(), f1.uv_box()) else {
        return Ok(false);
    };
    let (s0, s1, a0, a1) = (f0.surface(), f1.surface(), f0.accuracy(), f1.accuracy());
    // Two planes: a merge writes both faces on one plane, so it needs each box on the other
    // plane (PF2592: a 0.008 mm lead wall 2.3e-5 rad off a 30 mm wall, 6.9e-4 mm apart at its
    // far edge, stays two faces). The closed form is not asked: it finds two planes one place
    // only where the faces overlap (PF3191), and two that a closed gap brought together end
    // short of each other by the width of its rim (PF8382). They share an edge of the result,
    // which is what makes them neighbours. perf: eight corner heights per pair of plane faces.
    if let (Surface::Plane(p0), Surface::Plane(p1)) = (s0, s1) {
        // Nor may a corner move: an edge of the absorbed face goes where its other face meets the
        // survivor's plane, its height off that plane over the sine of the angle between the two,
        // past the tolerance beside a face at a shallow angle (PF7886: 3.5e-6 at 9 degrees is
        // 2.2e-5). perf: the edges of both faces, only for two planes that are not one record.
        let tol = ops.closed_form_tol(a0, a1)?;
        return Ok(box_on(p0, &u0, p1, tol)
            && box_on(p1, &u1, p0, tol)
            && corners_stay(ops.of(k0.side), f0, p1, tol)
            && corners_stay(ops.of(k1.side), f1, p0, tol));
    }
    let coincident = |x| matches!(x, Closed::Solved(Intersection::Coincident(_)));
    if !coincident(ops.closed_form(
        [s0, s1],
        [&u0, &u1],
        a0,
        a1,
        crate::geom::rims([f0, f1], ops.a.resolution()),
    )?) {
        return Ok(false);
    }
    // A strip between two rounds can go, leaving them one rail, without putting both on
    // one cylinder. Moving either axis onto the other would break the tangency at its far
    // rail. At exactly the full round the axes agree and the two faces still merge (PF4667).
    if let Some(touching) = rail
        && let (Surface::Cylinder(c), Surface::Cylinder(d)) = (s0, s1)
        && (c.radius().mm() - d.radius().mm()).abs()
            <= rounding_of_copies(c.radius().mm().max(d.radius().mm())).mm()
        && c.frame().z().cross(*d.frame().z()).length() <= FRAMES_ROUNDING
        && (touching.moved(ops, (k0.side, f0), [c, d], budget, stop)?
            || touching.moved(ops, (k1.side, f1), [d, c], budget, stop)?)
    {
        return Ok(false);
    }
    // Other kinds both ways round, so the answer does not hang on which face is met first.
    // perf: a second closed form per pair of faces met across an edge, asked only when the
    // first finds them coincident (cached per operand-face pair).
    Ok(coincident(ops.closed_form(
        [s1, s0],
        [&u1, &u0],
        a1,
        a0,
        crate::geom::rims([f1, f0], ops.a.resolution()),
    )?))
}

/// The planes that touch a cylindrical face where they meet it, each once: parallel to the axis
/// and one radius from it. Read once for each face, however many others it is asked with, and
/// each step paid for.
#[derive(Default)]
struct Touching(BTreeMap<(Side, FaceId), Vec<(Point3, Vec3)>>);

impl Touching {
    /// Would moving the face `f` of a cylinder to a parallel one of the same radius lose a plane
    /// that touches it? Read both distances to the rounding of copies: the contact tolerance
    /// that joined the rails allows a shift of the whole quarter cylinder (#1983).
    // perf: the edges of a cylinder only for a coincident pair with distinct axes.
    fn moved(
        &mut self,
        ops: Operands<'_>,
        (side, f): (Side, scx_brep::Face<'_>),
        [c, d]: [&scx_surface::Cylinder; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let (a, b) = (c.frame().origin(), d.frame().origin());
        let z = c.frame().z().as_vec();
        let size = size_of(&[a, b]).max(c.radius().mm());
        if (b - a).cross(z).length() <= rounding_of_copies(size).mm() {
            return Ok(false);
        }
        budget.charge(1)?;
        let planes = match self.0.entry((side, f.id())) {
            Entry::Occupied(e) => e.into_mut(),
            Entry::Vacant(e) => e.insert(touching(ops.of(side), f, c, budget, stop)?),
        };
        for (i, &(o, n)) in planes.iter().enumerate() {
            if i.is_multiple_of(128) {
                stop.check()?;
            }
            budget.charge(1)?;
            let round = rounding_of_copies(size.max(size_of(&[o]))).mm();
            if (n.dot(b - o).abs() - d.radius().mm()).abs() > round {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The planes [`Touching`] holds for the face `f` of the cylinder `c`.
fn touching(
    body: &Brep,
    f: scx_brep::Face<'_>,
    c: &scx_surface::Cylinder,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Point3, Vec3)>, BooleanError> {
    let (a, z, r) = (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
    let mut beside = BTreeSet::new();
    let mut planes = Vec::new();
    for (i, edge) in f.uses().map(scx_brep::Use::edge).enumerate() {
        if i.is_multiple_of(128) {
            stop.check()?;
        }
        for fin in edge.fins() {
            budget.charge(1)?;
            if !beside.insert(fin.face) {
                continue;
            }
            let Some(Surface::Plane(p)) = body.face(fin.face).map(scx_brep::Face::surface) else {
                continue;
            };
            let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
            let round = rounding_of_copies(size_of(&[a, o]).max(r)).mm();
            if n.dot(z).abs() <= FRAMES_ROUNDING && (n.dot(a - o).abs() - r).abs() <= round {
                planes.push((o, n));
            }
        }
    }
    Ok(planes)
}

/// Whether each corner of the plane face `f` stays within `tol` where `f` is moved onto the plane
/// `other`, which it lies along: at an edge with another plane face the corner goes along that
/// face, its height off `other` over the sine of the angle of that face to it.
///
/// A plane face across an edge that lies on `other` too, the whole of it by its box ([`box_on`]),
/// makes no corner there: the edge stays within `tol` of both, whether the merge takes that face
/// along (a piece of one mitre plane) or not. As it may, its own corners are held to the same.
/// The heights of its vertices alone do not show it: a half disc that leans away from its
/// diameter has both of them on it.
///
/// Scope: plane faces across an edge only. A corner beside a curved face is not looked at.
// perf: the edges of `f` and of the faces that run on from it in its plane, each face once.
fn corners_stay(body: &Brep, f: scx_brep::Face<'_>, other: &scx_surface::Plane, tol: f64) -> bool {
    let (n, o) = (*other.frame().z(), other.frame().origin());
    let height = |v: scx_brep::Vertex<'_>| n.dot(v.point() - o).abs();
    let mut moving = vec![f.id()];
    let mut next = 0;
    while let Some(&id) = moving.get(next) {
        next += 1;
        let Some(face) = body.face(id) else {
            return false;
        };
        for e in face.uses().map(scx_brep::Use::edge) {
            let high = height(e.start()).max(height(e.end()));
            for x in e.fins() {
                if moving.contains(&x.face) {
                    continue;
                }
                let Some(beside) = body.face(x.face) else {
                    return false;
                };
                let Surface::Plane(p) = beside.surface() else {
                    continue;
                };
                if high <= tol * n.cross(*p.frame().z()).length() {
                    continue;
                }
                if !beside.uv_box().is_some_and(|u| box_on(p, &u, other, tol)) {
                    return false;
                }
                moving.push(x.face);
            }
        }
    }
    true
}

/// Whether the plane face over `ke` on `k` lies within `tol` of `other` (strictly, as the
/// closed form reads it, Brett's 12-10 ruling clause (e)): its box's corners bound its
/// height off `other`, which is affine.
fn box_on(k: &scx_surface::Plane, ke: &Extent2d, other: &scx_surface::Plane, tol: f64) -> bool {
    let (n, o) = (*other.frame().z(), other.frame().origin());
    [
        (ke.x_min(), ke.y_min()),
        (ke.x_max(), ke.y_min()),
        (ke.x_min(), ke.y_max()),
        (ke.x_max(), ke.y_max()),
    ]
    .iter()
    .all(|&(u, v)| n.dot(k.point(Point2::new(u, v)) - o).abs() < tol)
}

/// Whether the loops of the flat face `f` can be written on `on`, a plane or a flat net, without
/// the collapsed edges it has no pole for ([`spliced`] drops them too). An edge may stand
/// off the patch by its own accuracy, so past the surface's reach though the patch is not: the
/// faces then stay apart, as a face with a seam does (an edge used both ways, which would be
/// a slit in the plane).
fn takes_boundary(
    m: &Imprint,
    f: scx_brep::Face<'_, scx_brep::Drafting<'_>>,
    on: &Surface,
    doc: Document,
) -> bool {
    let loops: Vec<Vec<(EdgeId, Sense)>> = f
        .record()
        .loops
        .iter()
        .map(|l| {
            l.uses
                .iter()
                .filter(|u| !is_collapsed(m, u.edge))
                .map(|u| (u.edge, u.sense))
                .collect()
        })
        .collect();
    let mut seen = BTreeSet::new();
    loops.iter().flatten().all(|&(e, _)| seen.insert(e))
        && m.draft.exact_loops(on, &loops, &doc).is_ok()
}

/// The middle of a use's pcurve.
fn use_mid(g: &UseGeom) -> Option<Point2> {
    match g {
        UseGeom::Pcurve { curve, interval } => Some(curve.point(interval.mid())),
        UseGeom::Point(_) => None,
    }
}

/// Whether an edge whose two uses on `s` are at `p` and `q` at one parameter is a seam no period
/// takes away: the surface comes back to the edge's line from its other side, at another place
/// in a direction in which it records no period (a closed net, `BO23c`, `PF872b`). An analytic
/// surface comes back to a line only by a period.
fn on_seam(s: &Surface, p: Point2, q: Point2) -> bool {
    if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return false;
    }
    let d = s.domain();
    let apart = |x: &ParamDomain, a: f64, b: f64| x.period().is_none() && (a - b).abs() > SAME_UV;
    apart(&d.u, p.x, q.x) || apart(&d.v, p.y, q.y)
}

/// Whether `p` lies on `s`'s seam in a periodic direction: a period's start, to [`SAME_UV`].
fn at_period_seam(s: &Surface, p: Point2) -> bool {
    period_seams(s, p).contains(&true)
}

/// Whether `p` lies on the seam of `s` in `u`, and in `v`: a period's start, to [`SAME_UV`].
fn period_seams(s: &Surface, p: Point2) -> [bool; 2] {
    let d = s.domain();
    let on = |x: &ParamDomain, a: f64| match *x {
        ParamDomain::Periodic { period, base, .. } => {
            let off = (a - base).rem_euclid(period);
            off.min(period - off) <= SAME_UV
        }
        _ => false,
    };
    [on(&d.u, p.x), on(&d.v, p.y)]
}

/// Whether `s` is closed as a ball is, its seam running from one pole to the other: a sphere, or
/// a net that records its period along one parameter and is one point at both ends of the other.
/// A net that records no period keeps its seam by [`on_seam`].
fn pole_to_pole(s: &Surface) -> bool {
    let d = s.domain();
    match s {
        Surface::Sphere(_) => true,
        Surface::Nurbs(_) => [
            (d.u, [Boundary::VMin, Boundary::VMax]),
            (d.v, [Boundary::UMin, Boundary::UMax]),
        ]
        .into_iter()
        .any(|(round, ends)| {
            round.period().is_some() && ends.into_iter().all(|side| s.collapsed_side(side))
        }),
        _ => false,
    }
}

/// A use, by (face, loop, position).
type At = (FaceId, usize, usize);

/// The loops of the face the group `faces` makes, walked across the edges inside it.
///
/// Pieces of one operand face meeting a period apart meet across its seam, and the seam
/// goes with the other edges inside, unless that leaves a loop winding round the surface
/// (BO22: a ruling cut through a periodic face rim to rim, the pieces joined again): then
/// the seam stays and the pieces' own pcurves are kept.
///
/// Where the group's one seam ends inside it (a disc standing on a bar's round end, `PF1167`),
/// it is run on to the group's boundary first, as the pin completes a merged face's seam
/// ([`run_on`]); slits are tried only where that shape is not met.
///
/// Where the edges inside close round the surface (two bands of a cylinder meeting along a
/// whole circle, their seams at different places), removing them all leaves each
/// band's loop winding alone. Edges inside then stay as slits, each used both ways, so the
/// bands' seams join through them into one: one edge, else two, the first set in edge
/// order whose loops close (at most [`SLIT_PAIRS`] edges inside are tried in pairs). The
/// face covers the same points, and every loop is still written and checked by the exact
/// writer, so slits that do not close them are refused like any other.
///
/// A group of two operands' pieces on one surface whose pieces meet a period apart only
/// within one operand face's pieces is decided up front: it keeps the seam as that face's
/// pieces do ([`on_one_net`], PF970).
#[allow(clippy::too_many_arguments)]
fn splice(
    ops: Operands<'_>,
    m: &mut Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    kept: &BTreeMap<FaceId, Kept>,
    frame: &frame::Frame,
    doc: Document,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<LoopRecord>, BooleanError> {
    let side = kept.get(&survivor).map_or(Side::A, |k| k.side);
    let refused = |e: PcurveWriteError| loops_error(&e, side.operand(), survivor);
    // A group with a handle is cut along its slits from the start, decided from its
    // topology ([`handles`]): walked across every edge inside, it would leave no outer loop.
    if let Some(slits) = handles::slits(m, faces) {
        budget.charge(1)?;
        return spliced(
            ops,
            m,
            faces,
            survivor,
            kept,
            frame,
            doc,
            Seams::Kept,
            &slits,
            None,
            budget,
            stop,
        )?
        .map_err(refused);
    }
    // Read and paid once: every step below looks its edges up here.
    let group = whole::Group::read(m, faces, budget, stop)?;
    // A group in which every edge is inside covers its whole surface: walked across them all it
    // would have no loop left. Its seam is kept as a period-apart twin wherever one lies
    // (`Seams::KeptOnNet`), decided from its topology up front (PF3109: a ball inscribed in a
    // torus's tube, its face cut along the contact circle into two halves meeting a period apart
    // off the ball's own seam), as the pin completes a merged face's seam
    // (`complete_merged_face_seam`).
    //
    // Pieces in frames of their own share no uv to read a period in: the seam of a face that comes
    // to both poles of its surface is made of their edges ([`whole::Group::seam`], PF11801,
    // PF11845). So is that of a face on a ball whose pieces lie in one frame: walked across, or
    // with the edges on the seam line alone kept, a pole inside it may close a loop of its own.
    let one = frame.one();
    let on_net = one && on_one_net(m, faces, survivor, kept, budget, stop)?;
    let seam = if one && (on_net || group.closes()) {
        None
    } else {
        group.seam(m, faces, survivor, frame, zone, budget, stop)?
    };
    // Where the pieces' one seam runs on along its own line, that is the seam, as the pin's is
    // ([`run_on`]); along other edges only where it does not.
    if !group.closes()
        && seam.is_some()
        && let run_on::Route::Cut(cut) =
            run_on::plan(m, faces, survivor, group.inside(), zone, doc)?
    {
        budget.charge(1)?;
        let cut = cut.map_err(refused)?;
        let slits = cut.edges.iter().copied().collect();
        return spliced(
            ops,
            m,
            faces,
            survivor,
            kept,
            frame,
            doc,
            Seams::Kept,
            &slits,
            Some(&cut),
            budget,
            stop,
        )?
        .map_err(refused);
    }
    let chosen = match seam {
        Some(run) => Some((Seams::Cut, run)),
        None if group.closes() || on_net => Some((Seams::KeptOnNet, BTreeSet::new())),
        None => None,
    };
    if let Some((seams, slits)) = chosen {
        budget.charge(1)?;
        return spliced(
            ops, m, faces, survivor, kept, frame, doc, seams, &slits, None, budget, stop,
        )?
        .map_err(refused);
    }
    let first = spliced(
        ops,
        m,
        faces,
        survivor,
        kept,
        frame,
        doc,
        Seams::Joined,
        &BTreeSet::new(),
        None,
        budget,
        stop,
    )?;
    let Err(PcurveWriteError::Winds { .. }) = first else {
        return first.map_err(refused);
    };
    // Owed::ScxRetry (PF1251): every step below runs only after the walk above was refused
    // `Winds` (scx's own chain; the pin completes a merged face's seam up front). A face
    // written by one of them is recorded owing it ([`late`]).
    let r = spliced(
        ops,
        m,
        faces,
        survivor,
        kept,
        frame,
        doc,
        Seams::Kept,
        &BTreeSet::new(),
        None,
        budget,
        stop,
    )?;
    let Err(PcurveWriteError::Winds { .. }) = r else {
        return late(m, r).map_err(refused);
    };
    // The pin's route where it applies (`complete_merged_face_seam`): the seam run on to the
    // group's boundary, decided before any slit is tried.
    match run_on::plan(m, faces, survivor, group.inside(), zone, doc)? {
        run_on::Route::NotShape => {}
        run_on::Route::Unproved => return r.map_err(refused),
        run_on::Route::Cut(cut) => {
            budget.charge(1)?;
            let cut = cut.map_err(refused)?;
            let slits = cut.edges.iter().copied().collect();
            let got = spliced(
                ops,
                m,
                faces,
                survivor,
                kept,
                frame,
                doc,
                Seams::Kept,
                &slits,
                Some(&cut),
                budget,
                stop,
            )?;
            return late(m, got).map_err(refused);
        }
    }
    let edges: Vec<EdgeId> = group.inside().iter().copied().collect();
    let singles = edges.iter().map(|&e| BTreeSet::from([e]));
    let pairs = edges
        .iter()
        .enumerate()
        .filter(|_| edges.len() <= SLIT_PAIRS)
        .flat_map(|(i, &e)| {
            edges
                .iter()
                .skip(i + 1)
                .map(move |&d| BTreeSet::from([e, d]))
        });
    for slits in singles.chain(pairs) {
        budget.charge(1)?;
        match spliced(
            ops,
            m,
            faces,
            survivor,
            kept,
            frame,
            doc,
            Seams::Kept,
            &slits,
            None,
            budget,
            stop,
        )? {
            Err(PcurveWriteError::Winds { .. }) => {}
            got => return late(m, got).map_err(refused),
        }
    }
    r.map_err(refused)
}

/// Whether the group `faces`, on one surface and turned alike (one uv: [`frame::Frame::one`], asked
/// first), is two operands' pieces, whose pieces meet a period apart only within one operand face's pieces, at one edge at
/// least: the seam is that face's, split among its pieces, and the other operand's pieces
/// join them at their own places (PF970: a thread's crest, winding round the shank's
/// cylinder in one face, merged with the cylinder's pieces cut along its seam). Decided from
/// the pieces' uses before any walk; the merge keeps that seam ([`Seams::KeptOnNet`]).
///
/// Only where the group goes round the surface ([`goes_round`]): elsewhere a period between two
/// pieces is only how they are written, and the edge there is a cut like any other (PF11590: two
/// sectors of a disc with a ball groove, the one's side cutting the other's piece of the ball).
fn on_one_net(
    m: &Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    kept: &BTreeMap<FaceId, Kept>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if one_operand_face(faces, kept) {
        return Ok(false);
    }
    let owner = |f: FaceId| kept.get(&f).map(|k| (k.side, k.of));
    let mut uses: BTreeMap<EdgeId, Vec<(FaceId, Option<Point2>)>> = BTreeMap::new();
    for &f in faces {
        let Some(v) = m.draft.face(f) else {
            return Ok(false);
        };
        // Pieces pass a pole each at its own place along the pole's line: that edge says nothing
        // of where one lies from the other.
        for u in v.uses().filter(|u| !is_collapsed(m, u.record().edge)) {
            uses.entry(u.record().edge)
                .or_default()
                .push((f, use_mid(u.geom())));
        }
    }
    let mut seam_owner = None;
    for at in uses.values() {
        let (Some(&(f, Some(p))), Some(&(g, Some(q))), 2) = (at.first(), at.get(1), at.len())
        else {
            continue;
        };
        if f == g || p.distance(q) <= SAME_UV {
            continue;
        }
        let (Some(of), true) = (owner(f), owner(f) == owner(g)) else {
            return Ok(false);
        };
        if seam_owner.is_some_and(|o| o != of) {
            return Ok(false);
        }
        seam_owner = Some(of);
    }
    let Some(on) = m.draft.face(survivor).filter(|_| seam_owner.is_some()) else {
        return Ok(false);
    };
    let domain = on.surface().domain();
    let mut poll = || stop.check().map_err(BooleanError::from);
    goes_round([domain.u, domain.v], &uses, budget, &mut poll)
}

/// The most periods between two pieces that are read ([`whole_turns`]): any sum over fewer than
/// `2^33` of them, a face each, is exact in an `i64`.
const MOST_TURNS: f64 = (1_u64 << 30) as f64;

/// The steps of a walk between two polls of the caller's stop.
const POLL: usize = 1024;

/// The whole periods of `d` from `a` to `b`, `None` where they are no whole number of periods
/// apart to [`SAME_UV`] or so far out that this cannot be told.
///
/// What rounding may hide, in the two places, their difference and the periods taken off it, is
/// under `2^-51` of `|a| + |b|` and a period, and is counted against the places.
fn whole_turns(d: &ParamDomain, a: f64, b: f64) -> Option<i64> {
    let period = d.period().unwrap_or(0.0);
    let turns = match d.period() {
        // a period this short would hold any two places together
        Some(w) if w <= 4.0 * SAME_UV => return None,
        Some(w) => ((b - a) / w).round(),
        None => 0.0,
    };
    let hidden = 4.0 * f64::EPSILON * (a.abs() + b.abs() + period);
    let met = (b - a - turns * period).abs() + hidden <= SAME_UV;
    #[expect(
        clippy::cast_possible_truncation,
        reason = "a whole number, at most `MOST_TURNS`"
    )]
    (met && turns.abs() <= MOST_TURNS).then_some(turns as i64)
}

/// Whether the pieces of one surface with the edges `uses` (each with the faces using it and the
/// middle of each use in uv) go round the surface: moved by whole periods, no places for the
/// pieces bring the two uses of every edge between them together. Some ring of pieces then comes
/// back to its start a period on, and the face they make needs a seam. Where such places exist
/// the face lies in one unrolled copy of the surface, across the seam line or not, and needs none.
///
/// The periods are whole numbers and their sums exact, so the answer rests on no order of the
/// pieces or edges: such places exist or they do not. Where the surface closes both ways (a torus)
/// the periods along `u` and `v` are counted apart.
///
/// A piece that keeps a seam of its own goes round by itself. Two uses apart by no whole period (a
/// net that closes without recording one, [`on_seam`]), or too far out to tell ([`whole_turns`]),
/// are taken for a seam: on doubt it is kept.
///
/// Charges a unit for each edge before the walk's first step, whatever it answers, and asks `poll`
/// then and every [`POLL`] steps, within one piece's edges too.
fn goes_round(
    domain: [ParamDomain; 2],
    uses: &BTreeMap<EdgeId, Vec<(FaceId, Option<Point2>)>>,
    budget: &mut Budget,
    poll: &mut dyn FnMut() -> Result<(), BooleanError>,
) -> Result<bool, BooleanError> {
    poll()?;
    budget.charge(uses.len() as u64)?;
    let mut steps = 0_usize;
    let mut step = || {
        steps += 1;
        if steps.is_multiple_of(POLL) {
            poll()
        } else {
            Ok(())
        }
    };
    let [du, dv] = &domain;
    let mut beside: BTreeMap<FaceId, Vec<(FaceId, [i64; 2])>> = BTreeMap::new();
    for at in uses.values() {
        step()?;
        let &[(f, Some(p)), (g, Some(q))] = at.as_slice() else {
            continue;
        };
        let (Some(u), Some(v)) = (whole_turns(du, p.x, q.x), whole_turns(dv, p.y, q.y)) else {
            return Ok(true);
        };
        beside.entry(f).or_default().push((g, [u, v]));
        beside.entry(g).or_default().push((f, [-u, -v]));
    }
    // Each piece's place, in whole periods from the first piece of its connected set.
    let mut place: BTreeMap<FaceId, [i64; 2]> = BTreeMap::new();
    for &first in beside.keys() {
        step()?;
        if place.contains_key(&first) {
            continue;
        }
        place.insert(first, [0; 2]);
        let mut next = vec![(first, [0; 2])];
        while let Some((f, [u, v])) = next.pop() {
            for &(g, [du, dv]) in beside.get(&f).into_iter().flatten() {
                step()?;
                let to = [u + du, v + dv];
                match place.entry(g) {
                    Entry::Vacant(e) => {
                        e.insert(to);
                        next.push((g, to));
                    }
                    Entry::Occupied(e) if *e.get() != to => return Ok(true),
                    Entry::Occupied(_) => {}
                }
            }
        }
    }
    Ok(false)
}

/// How [`spliced`] treats edges inside a merged group whose two uses lie a period apart.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Seams {
    /// Joined with the other edges inside (the first walk).
    Joined,
    /// Kept as the face's seam where the group is one operand face's pieces.
    Kept,
    /// Kept also where the group is two operands' pieces on one surface ([`on_one_net`]),
    /// and wherever the group covers its whole surface ([`whole::Group::closes`]): any twin a period
    /// apart is then a seam.
    KeptOnNet,
    /// The slits alone: a seam one of the faces has is an edge inside like any other where it is
    /// none of them ([`whole::Group::seam`]).
    Cut,
}

/// A merged face's loops written by a step of [`splice`]'s chain after its first walk was
/// refused: where written, their edges are kept to record the face owing
/// [`Owed::ScxRetry`](scx_num::cert::Owed::ScxRetry) (PF1251) on one of them
/// ([`Imprint::record_sampled`]), so the fallback shows in the result.
fn late(
    m: &mut Imprint,
    got: Result<Vec<LoopRecord>, PcurveWriteError>,
) -> Result<Vec<LoopRecord>, PcurveWriteError> {
    if let Ok(loops) = &got {
        let edges: Vec<EdgeId> = loops.iter().flat_map(|l| &l.uses).map(|u| u.edge).collect();
        m.spliced_late.push(edges);
    }
    got
}

/// Whether the group `faces` is all pieces of one operand face.
fn one_operand_face(faces: &[FaceId], kept: &BTreeMap<FaceId, Kept>) -> bool {
    let mut owners = faces
        .iter()
        .filter_map(|f| kept.get(f).map(|k| (k.side, k.of)));
    let first = owners.next();
    owners.all(|o| Some(o) == first)
}

/// The most edges inside a merged group whose pairs [`splice`] tries as slits.
const SLIT_PAIRS: usize = 16;

/// [`splice`], keeping the seam where `seams` and the edges `slits` as slits; the exact writer's refusal is returned for
/// [`splice`] to read.
/// A refused try may leave pole edges ([`pole_use`]) no face bounds; [`edges`] sweeps them.
#[allow(clippy::too_many_arguments)]
fn spliced(
    ops: Operands<'_>,
    m: &mut Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    kept: &BTreeMap<FaceId, Kept>,
    frame: &frame::Frame,
    doc: Document,
    seams: Seams,
    slits: &BTreeSet<EdgeId>,
    cut: Option<&run_on::Cut>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<LoopRecord>, PcurveWriteError>, BooleanError> {
    let members: BTreeSet<FaceId> = faces.iter().copied().collect();
    let one_face = one_operand_face(faces, kept);
    // A face's loops: as the draft holds them, or as the seam's run-on cuts them.
    let loops_of = |f: FaceId| -> Option<&[LoopRecord]> {
        match cut.and_then(|c| c.faces.get(&f)) {
            Some(loops) => Some(loops.as_slice()),
            None => m.draft.face(f).map(|v| v.record().loops.as_slice()),
        }
    };
    let mut lens: BTreeMap<(FaceId, usize), usize> = BTreeMap::new();
    let mut by_edge: BTreeMap<EdgeId, Vec<At>> = BTreeMap::new();
    for &f in faces {
        for (l, lp) in loops_of(f).ok_or_else(defect)?.iter().enumerate() {
            lens.insert((f, l), lp.uses.len());
            for (p, u) in lp.uses.iter().enumerate() {
                by_edge.entry(u.edge).or_default().push((f, l, p));
            }
        }
    }
    let record = |at: At| loops_of(at.0).and_then(|ls| ls.get(at.1)?.uses.get(at.2).cloned());
    let surface = m.draft.face(survivor).ok_or_else(defect)?.surface().clone();
    // Faces of one surface, turned alike, share their uv: a kept seam's two uses stay at their
    // places, which no writer could tell apart from the edge alone.
    // On the last step that holds for two operands' pieces on any surface ([`Seams::KeptOnNet`]).
    let one_net = one_face
        || (seams == Seams::KeptOnNet || matches!(surface, Surface::Nurbs(_))) && frame.one();
    let net = seams == Seams::KeptOnNet;
    let cuts = seams == Seams::Cut;
    let seams = seams != Seams::Joined;
    let mut seam_kept = false;
    // On a ball only ([`pole_to_pole`]): a cylinder's or cone's seam runs on along its ruling
    // ([`run_on`]), and elsewhere the pieces between group faces go as before.
    let through = if cut.is_none() && !cuts && pole_to_pole(&surface) {
        seam_through(m, &by_edge, &members, slits, &record)
    } else {
        BTreeSet::new()
    };
    // The edges inside: both uses in the group, on two faces, at one place.
    let mut twin: BTreeMap<At, At> = BTreeMap::new();
    // A twin a period apart: the pieces meet across the face's seam, so the
    // records cannot be kept and the loops are made again from the edges.
    let mut shifted = false;
    // The uses of collapsed edges among the twins.
    let mut poles: BTreeSet<At> = BTreeSet::new();
    for (&e, at) in &by_edge {
        let (Some(&p), Some(&q), 2) = (at.first(), at.get(1), at.len()) else {
            continue;
        };
        // A kept seam piece its two faces place at one side of the seam (PF8328): one of them is
        // charted a period on, so the loops are made again from the edges.
        if through.contains(&e)
            && let (Some(a), Some(b)) = (record(p), record(q))
            && let (Some(a), Some(b)) = (use_mid(&a.geom), use_mid(&b.geom))
        {
            shifted |= a.distance(b) <= SAME_UV;
        }
        // Uses on two faces of the group are twins; a collapsed edge's are the pole's
        // (below).
        if p.0 == q.0 && !cuts || slits.contains(&e) || through.contains(&e) {
            continue;
        }
        let fins_inside = m
            .draft
            .edge(e)
            .is_some_and(|v| v.fins().all(|f| members.contains(&f.face)));
        if !fins_inside {
            continue;
        }
        // A collapsed edge (a sphere's pole) inside: the two pieces' uses are parts of
        // the pole's line in uv, which the merged face keeps as one use, so its loops are
        // made again with the edge once where the walk crosses it.
        // Where the group's seams are kept, each piece passes the pole by itself, and the passes in a
        // row are made one below: pieces with a seam or another piece between them there do not run
        // on into each other. Beside a cut the pieces about the pole are passed in their order: from
        // one use to the other the walk would leave out those between.
        if is_collapsed(m, e) {
            shifted = true;
            if !net && !cuts {
                poles.extend([p, q]);
                twin.insert(p, q);
                twin.insert(q, p);
            }
            continue;
        }
        if one_net {
            let (Some(rp), Some(rq)) = (record(p), record(q)) else {
                return Err(defect());
            };
            let (Some(mp), Some(mq)) = (use_mid(&rp.geom), use_mid(&rq.geom)) else {
                continue;
            };
            if mp.distance(mq) > SAME_UV {
                if on_seam(&surface, mp, mq) {
                    seam_kept = true;
                    continue;
                }
                // Pieces of one operand face a period apart meet across its seam only where
                // the edge lies on the seam: one written a period on from the other off it is
                // an edge inside like any other (PF2614 case 3, a thread's crest edges over a
                // hole wall, each piece's helix charted in its own period). perf: SD306: such a
                // group's walk then winds and goes on to the slit search (Owed::ScxRetry,
                // PF1251), about 117 single-slit walks on the capture: 59,575M to 61,454M
                // instructions for the op (+3.2%; pin not measured).
                if seams && !cuts && (net || one_face && at_period_seam(&surface, mp)) {
                    continue;
                }
                shifted = true;
            }
        }
        twin.insert(p, q);
        twin.insert(q, p);
    }
    // A face turned against the survivor (§14.35) runs its loops the other way about the
    // survivor's normal: it is walked backwards, each use against its own sense.
    let back = |f: FaceId| kept.get(&f).map(|k| k.back);
    let turned: BTreeSet<FaceId> = faces
        .iter()
        .copied()
        .filter(|&f| back(f) != back(survivor))
        .collect();
    let next = |at: At| -> At {
        let n = lens.get(&(at.0, at.1)).copied().unwrap_or(1);
        let step = if turned.contains(&at.0) { n - 1 } else { 1 };
        (at.0, at.1, (at.2 + step) % n)
    };
    let total: usize = lens.values().sum();
    let mut seen: BTreeSet<At> = BTreeSet::new();
    let mut cycles: Vec<Vec<At>> = Vec::new();
    for (&(f, l), &n) in &lens {
        for p in 0..n {
            let start = (f, l, p);
            if twin.contains_key(&start) || seen.contains(&start) {
                continue;
            }
            let mut cycle = Vec::new();
            let mut cur = start;
            loop {
                if !seen.insert(cur) {
                    return Err(defect());
                }
                cycle.push(cur);
                let mut nx = next(cur);
                let mut steps = 0;
                while let Some(&t) = twin.get(&nx) {
                    if poles.contains(&nx) {
                        cycle.push(nx);
                    }
                    nx = next(t);
                    steps += 1;
                    if steps > total {
                        return Err(defect());
                    }
                }
                if nx == start {
                    break;
                }
                cur = nx;
            }
            cycles.push(cycle);
        }
    }
    // Two passes of one pole in a row (each piece's own collapsed edge, the pieces met at
    // the pole): the merged face's loop runs on along the pole's line in uv, one pass over
    // both on the first's edge, as a loop of one face passes a pole once there; the loops
    // are made again from the edges (the other edge, bounding no face, goes).
    let pole_at = |at: At| {
        record(at)
            .filter(|u| is_collapsed(m, u.edge))
            .and_then(|u| Some(m.draft.edge(u.edge)?.geometry().ends[0]))
    };
    for c in &mut cycles {
        let at: Vec<Option<VertexId>> = c.iter().map(|&a| pole_at(a)).collect();
        let n = at.len();
        let again = |i: usize| {
            let prev = at.get((i + n - 1) % n).copied().flatten();
            at.get(i)
                .copied()
                .flatten()
                .is_some_and(|v| Some(v) == prev)
        };
        if n < 2 || !(0..n).any(again) || (0..n).all(again) {
            continue;
        }
        let mut i = 0;
        c.retain(|_| {
            i += 1;
            !again(i - 1)
        });
        shifted = true;
    }
    if (one_face || seam_kept) && !shifted && slits.is_empty() && !cuts {
        let mut loops = cycles
            .into_iter()
            .map(|c| {
                c.into_iter()
                    .map(|at| record(at).ok_or_else(defect))
                    .collect::<Result<Vec<_>, _>>()
                    .map(LoopRecord::new)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut seen = BTreeSet::new();
        for u in loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            if is_collapsed(m, u.edge) {
                u.edge = pole_use(&mut m.draft, &mut seen, u.edge, u.sense)?;
            }
        }
        // The outer loop first: a loop proved counter-clockwise in uv before the others,
        // which keep the walk's order (EC2: a sampled polygon's area turns on a thin loop).
        let mut keyed: Vec<(bool, LoopRecord)> = loops
            .into_iter()
            .map(|lp| (lp.is_outer(&surface) == Some(true), lp))
            .collect();
        keyed.sort_by_key(|(outer, _)| !outer);
        return Ok(Ok(keyed.into_iter().map(|(_, lp)| lp).collect()));
    }
    // A cycle of pole passes alone, each piece's own collapsed edge at one pole (the pieces
    // met there across edges inside), beside other loops: the merged face covers the pole,
    // and the pole's line run a whole turn winds round the surface; the face needs its seam,
    // as the outer loop's own winding says. Read from the walk, wherever it lists that cycle
    // (row PF4827: two quarter balls joined across the meridian through their pole, whose
    // loops started elsewhere and put it first, where the writer met it as a loop with no
    // curve use and the seam routes below were never tried).
    let pole_turn = |c: &Vec<At>| {
        let mut at = c.iter().map(|&a| pole_at(a));
        let first = at.next().flatten();
        c.len() > 1 && first.is_some() && at.all(|p| p == first)
    };
    if cycles.len() > 1
        && let Some(lp) = cycles.iter().position(pole_turn)
    {
        return Ok(Err(PcurveWriteError::Winds { lp }));
    }
    // What the members' uses owe the merged face's owe, their pcurves written again (row PF8524).
    let mut was: Vec<(EdgeId, Sense, Arc<Recorded>)> = Vec::new();
    let mut seqs: Vec<Vec<(EdgeId, Sense)>> = cycles
        .into_iter()
        .map(|c| {
            c.into_iter()
                .map(|at| {
                    let u = record(at).ok_or_else(defect)?;
                    let sense = if turned.contains(&at.0) {
                        u.sense.reversed()
                    } else {
                        u.sense
                    };
                    was.extend(u.bound.map(|b| (u.edge, sense, b)));
                    Ok::<_, BooleanError>((u.edge, sense))
                })
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<_, _>>()?;
    // A plane has no pole: a collapsed edge a NURBS face merged into it brought (a side of its
    // net that is one point) goes. A lone vertex's loop is its one collapsed use, and stays.
    if matches!(surface, Surface::Plane(_)) {
        for seq in seqs.iter_mut().filter(|s| s.len() > 1) {
            seq.retain(|&(e, _)| !is_collapsed(m, e));
        }
    }
    let mut seen = BTreeSet::new();
    for (edge, sense) in seqs.iter_mut().flatten() {
        if is_collapsed(m, *edge) {
            *edge = pole_use(&mut m.draft, &mut seen, *edge, *sense)?;
        }
    }
    // An edge either writer finds off the survivor within the coincidence of the two is recorded
    // with its proved distance and the loops are written again, as imprint's writer records it
    // ([`crate::imprint::record_off`]): a joined top whose edges lie a tie off the joined plane
    // (PF605/PF1179), or the far rim of a wall joined to one `1e-5` narrower, whose distance reads
    // the last digit past the resolution unless its seam lies along the axes (PF10284). Each edge
    // is recorded once; past that the writer's refusal stands.
    // perf: one proved distance, only for an edge the writer refused.
    let operand = kept.get(&survivor).map_or(Side::A, |k| k.side).operand();
    let of = kept.get(&survivor).map_or(survivor, |k| k.of);
    // An edge with no exact pcurve on the survivor's surface (a section of two curved
    // surfaces, or an edge recorded off it with its gap) where faces of the two operands are
    // joined: fitted, each span accepted by its certified gap as imprint's are (BO24); the pin
    // fits it as it fits any loop's edge. Pieces of one operand face joined across its seam (a
    // cut the other solid only touches) keep the pcurves imprint wrote and certified for them,
    // as given, moved by whole periods (PF46: two cylinders overlapping by the tolerance), on
    // an analytic surface, whose seam and periods are exact, and on a spline surface that
    // records a period, which takes a place a period away to itself by definition (PF717),
    // or a procedural surface that records one (a closed conic profile swept, its whole turn
    // the period: PF2678, a twisted sweep's tube cut across its seam by a hub). Pieces of one
    // spline or procedural face with no period stay refused (the coil's common part,
    // `scx-make`'s `screw_boolean`). What the fit does not prove is refused as before.
    let fits = !one_face
        || match surface {
            Surface::Nurbs(_) | Surface::Procedural(_) => {
                let d = surface.domain();
                d.u.period().is_some() || d.v.period().is_some()
            }
            _ => true,
        };
    let mut recorded: Vec<EdgeId> = Vec::new();
    let (written, fitted) = loop {
        // Under the caller's proofs, as the pin raises every trim it sets (row PF4837: two
        // balls a hair apart, their crossing circle's chart pcurves beside the poles).
        let mut got = m.draft.exact_loops_under(&surface, &seqs, &doc, m.proofs);
        let fitted = fits && matches!(got, Err(PcurveWriteError::NeedsFit { .. }));
        if fitted {
            let mut given: Vec<scx_brep::Given> = Vec::new();
            // A pole's pcurve on a piece runs its line from where the piece's loop came to it
            // to where it left. The joined loop comes and leaves elsewhere, so the writer
            // places the pole from the uses either side, as it does an elementary surface's
            // whatever is given (row PF6060: a spindle's net, its two wedges at the tip
            // joined across the other copy's seam). That takes a period along the pole's own
            // line: a pole with none there, a period across it or not, has no turn to choose,
            // and keeps what was written (the writer's own way for one that is not given is
            // `open_pole`'s straight step along the side, where the net is proved collapsed).
            let domain = surface.domain();
            let placed = |e, line: Vec2| {
                let along = if line.x.abs() >= line.y.abs() {
                    domain.u
                } else {
                    domain.v
                };
                line != Vec2::ZERO && along.period().is_some() && is_collapsed(m, e)
            };
            for &f in faces.iter().filter(|&&f| one_face || f == survivor) {
                let view = m.draft.face(f).ok_or_else(defect)?;
                for u in view.record().loops.iter().flat_map(|l| &l.uses) {
                    if let UseGeom::Pcurve { curve, interval } = &u.geom
                        && !placed(
                            u.edge,
                            curve.point(interval.max()) - curve.point(interval.min()),
                        )
                    {
                        given.push(scx_brep::Given {
                            edge: u.edge,
                            sense: u.sense,
                            pcurve: curve.clone(),
                            interval: *interval,
                            bound: u.bound.clone(),
                        });
                    }
                }
            }
            // Each loop fitted alone, then the outer loop put first and the others placed
            // from it, as the exact writer below orders them (PF3609: a fitted face whose
            // walk met its hole first was written hole first, the draft did not close).
            got = match m
                .draft
                .fitted_loops_alone(&surface, &seqs, &given, &doc, m.proofs, budget, stop)
            {
                Ok((mut alone, fit)) => {
                    crate::imprint::certified(&fit, operand, survivor)?;
                    if let Some(k) = outer_to_front(&alone, |lp| lp.record().is_outer(&surface))
                        && let Some(head) = alone.get_mut(..=k)
                    {
                        head.rotate_right(1);
                    }
                    let placed = scx_brep::pcurve::placed(&surface, alone);
                    // only once the loops are placed: a refused placement leaves the draft as it was
                    if let Ok(loops) = &placed {
                        crate::imprint::record_left_off(
                            &mut m.draft,
                            loops.iter().flat_map(|l| &l.uses),
                            &fit,
                            &surface,
                            doc.resolution().zone().mm(),
                            budget,
                            stop,
                        )?;
                    }
                    placed
                }
                Err(e) => Err(e),
            };
        }
        let Some((edge, miss)) = got.as_ref().err().and_then(crate::imprint::found_off) else {
            break (got, fitted);
        };
        let zone = doc.resolution().zone().mm();
        if recorded.contains(&edge)
            || !crate::imprint::record_off(
                ops,
                &mut m.draft,
                (edge, miss),
                &surface,
                (operand, of),
                zone,
                budget,
                stop,
            )?
        {
            break (got, fitted);
        }
        recorded.push(edge);
    };
    let mut loops = match written {
        Ok(loops) => loops,
        Err(e) => return Ok(Err(e)),
    };
    carry_debts(&was, &mut loops);
    if fitted {
        return Ok(Ok(loops));
    }
    // The walk finds the loops in the order of the uses it starts from, so where the
    // pieces close round a hole (faces of the two operands joined along two separate
    // edges, a ring closed by a union) the hole's loop may come first. The outer loop
    // runs counter-clockwise in uv and goes first: where the first loop is proved a hole,
    // the first loop proved counter-clockwise (EC2: not by a sampled polygon's area),
    // written again with the others after it so their periods are placed from it.
    let Some(k) = outer_to_front(&loops, |lp| lp.is_outer(&surface)) else {
        return Ok(Ok(loops));
    };
    let Some(head) = seqs.get_mut(..=k) else {
        return Ok(Ok(loops));
    };
    head.rotate_right(1);
    let mut written = m.draft.exact_loops_under(&surface, &seqs, &doc, m.proofs);
    if let Ok(loops) = &mut written {
        carry_debts(&was, loops);
    }
    Ok(written)
}

/// Where the first of a face's `loops` is proved a hole (`outer` gives its turn in uv:
/// `Some(true)` counter-clockwise, from its certified signed area, never a sampled
/// polygon's, EC2), the first loop after it proved counter-clockwise: the one to move to
/// the front, the others keeping their order. `None` where the order stands.
fn outer_to_front<T>(loops: &[T], outer: impl Fn(&T) -> Option<bool>) -> Option<usize> {
    if loops.len() < 2 || loops.first().is_none_or(|lp| outer(lp) != Some(false)) {
        return None;
    }
    (1..loops.len()).find(|&k| loops.get(k).is_some_and(|lp| outer(lp) == Some(true)))
}

/// The seam pieces of a merged group that its faces' kept seam runs on through (PF763).
///
/// A seam piece between two faces of the group (its two uses a period apart) would go with
/// the other edges inside. But where the group keeps a seam edge (one face uses it at both
/// places: the face crosses its surface's seam) ending at one of its vertices, removing it
/// leaves that seam ending inside the merged face, a spur no loop of the face can hold (a
/// ball's cap below a floor joined to the ball outside a hole the cap fills: the cap's own
/// seam runs on through the filled hole's pieces to the floor). Those pieces stay, used
/// at both places, so the merged face's seam runs whole from its boundary or pole to its
/// boundary, as the pin completes a merged face's seam (`complete_merged_face_seam`).
/// A piece continues a seam of its own period only (its uses apart along the same
/// parameter). Asked for a ball's group only ([`pole_to_pole`]): on cylinders and tori it kept pieces the
/// pin's merged faces do not have (coaxial sweeps refused non-manifold, the peg's blends).
/// Decided from the group's uses before its walk; a pole ends a seam and joins none.
fn seam_through(
    m: &Imprint,
    by_edge: &BTreeMap<EdgeId, Vec<At>>,
    members: &BTreeSet<FaceId>,
    slits: &BTreeSet<EdgeId>,
    record: &dyn Fn(At) -> Option<EdgeUse>,
) -> BTreeSet<EdgeId> {
    // The parameter two uses lie apart along (`true` for u), `None` at one place.
    let apart = |p: At, q: At| {
        let mid = |a: At| record(a).and_then(|u| use_mid(&u.geom));
        mid(p)
            .zip(mid(q))
            .filter(|(a, b)| a.distance(*b) > SAME_UV)
            .map(|(a, b)| (b.x - a.x).abs() >= (b.y - a.y).abs())
    };
    // Whether the use at `p` keeps one place in the parameter `along` names (`true` for u),
    // read at its pcurve's ends and middle.
    let iso = |p: At, along: bool| {
        let Some(EdgeUse {
            geom: UseGeom::Pcurve { curve, interval },
            ..
        }) = record(p)
        else {
            return false;
        };
        let at = |t: f64| {
            let q = curve.point(t);
            if along { q.x } else { q.y }
        };
        let (a, b, c) = (at(interval.min()), at(interval.mid()), at(interval.max()));
        (a - b).abs() <= SAME_UV && (a - c).abs() <= SAME_UV
    };
    // The parameter of whose seam line the use at `p` lies on (`true` for u): a period's start.
    let on_line = |p: At| {
        let mid = record(p).and_then(|u| use_mid(&u.geom))?;
        let surface = m.draft.face(p.0)?.surface();
        period_seams(surface, mid)
            .into_iter()
            .zip([true, false])
            .find_map(|(on, along)| on.then_some(along))
    };
    let ends = |e: EdgeId| m.draft.edge(e).map(|v| v.geometry().ends);
    let poles: BTreeSet<VertexId> = by_edge
        .keys()
        .filter(|&&e| is_collapsed(m, e))
        .filter_map(|&e| ends(e))
        .flatten()
        .collect();
    // The two uses of each edge of the group used twice, but a pole's or a slit's.
    let twice = by_edge.iter().filter_map(|(&e, at)| match at.as_slice() {
        &[p, q] if !is_collapsed(m, e) && !slits.contains(&e) => Some((e, p, q)),
        _ => None,
    });
    // The kept seams first (one face using the edge at both places): most groups keep none,
    // and then no use's place is read.
    let mut seam_at: BTreeSet<(VertexId, bool)> = BTreeSet::new();
    for (e, p, q) in twice.clone().filter(|(_, p, q)| p.0 == q.0) {
        if let (Some(along), Some(vs)) = (apart(p, q), ends(e)) {
            seam_at.extend(
                vs.into_iter()
                    .filter(|v| !poles.contains(v))
                    .map(|v| (v, along)),
            );
        }
    }
    if seam_at.is_empty() {
        return BTreeSet::new();
    }
    // The ends of the edges that bound the group: a kept seam that ends at one of them runs to the
    // merged face's boundary already.
    let bounded: BTreeSet<VertexId> = by_edge
        .iter()
        .filter(|&(&e, at)| {
            !is_collapsed(m, e)
                && (at.len() == 1
                    || m.draft
                        .edge(e)
                        .is_some_and(|v| v.fins().any(|f| !members.contains(&f.face))))
        })
        .filter_map(|(&e, _)| ends(e))
        .flatten()
        .collect();
    // The pieces between two faces of the group, each read for its period only once an end
    // of it is on a kept seam.
    let mut across: Vec<(EdgeId, [VertexId; 2], At, At)> = Vec::new();
    for (e, p, q) in twice.filter(|(_, p, q)| p.0 != q.0) {
        let inside = m
            .draft
            .edge(e)
            .is_some_and(|v| v.fins().all(|f| members.contains(&f.face)));
        if let (true, Some(vs)) = (inside, ends(e)) {
            across.push((e, vs, p, q));
        }
    }
    // The parameter the piece `e` runs along the seam at: where the two faces place it at one side
    // of the seam, a period of one face's chart from the other's (PF8328), its uses are not apart,
    // and it lies on the surface's own seam line all the same. A seam piece runs at one place in the
    // parameter its uses lie apart along; a piece across it (a band's parallel through the kept
    // seam's end, its uses a period apart only as the two faces place it) is an edge inside.
    let seam_of = |p: At, q: At| {
        apart(p, q)
            .or_else(|| on_line(p))
            .filter(|&along| iso(p, along))
    };
    let own = seam_at.clone();
    // Whether the seam run on from the vertex `v` by the piece `e` comes to the group's boundary,
    // through however many pieces it is cut in: a cut inside it is the same seam.
    let to_boundary = |e: EdgeId, v: VertexId, along: bool| {
        let (mut e, mut v, mut gone) = (e, v, BTreeSet::from([e]));
        loop {
            let Some((_, vs, _, _)) = across.iter().find(|(x, ..)| *x == e) else {
                return false;
            };
            let Some(&far) = vs.iter().find(|&&w| w != v) else {
                return false;
            };
            if bounded.contains(&far) {
                return true;
            }
            // a pole ends a seam, and one of the group's kept seams goes on from its own end
            if poles.contains(&far) || own.contains(&(far, along)) {
                return false;
            }
            let on = across.iter().find(|(x, ws, p, q)| {
                !gone.contains(x) && ws.contains(&far) && seam_of(*p, *q) == Some(along)
            });
            let Some(&(next, ..)) = on else {
                return false;
            };
            gone.insert(next);
            (e, v) = (next, far);
        }
    };
    let mut through = BTreeSet::new();
    let mut read: BTreeMap<EdgeId, Option<bool>> = BTreeMap::new();
    loop {
        let before = through.len();
        for &(e, vs, p, q) in &across {
            if through.contains(&e)
                || !vs
                    .iter()
                    .any(|&v| seam_at.range((v, false)..=(v, true)).next().is_some())
            {
                continue;
            }
            let Some(along) = *read.entry(e).or_insert_with(|| seam_of(p, q)) else {
                continue;
            };
            // Kept only where the seam would end inside the merged face without it: run on from
            // the boundary to the boundary it would be a slit there, however the two faces' charts
            // place it and however many pieces it is in.
            let beside = apart(p, q).is_none();
            let slit = |v| bounded.contains(&v) && (beside || to_boundary(e, v, along));
            if vs
                .iter()
                .any(|&v| seam_at.contains(&(v, along)) && !slit(v))
            {
                through.insert(e);
                seam_at.extend(
                    vs.into_iter()
                        .filter(|v| !poles.contains(v))
                        .map(|v| (v, along)),
                );
            }
        }
        if through.len() == before {
            return through;
        }
    }
}

/// [`BooleanUnsupported::LoopSense`] for a face of the draft kept as `k`: its operand and the
/// operand's face it is a piece of.
const fn loop_sense(k: Kept) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::LoopSense {
        operand: k.side.operand(),
        face: k.of,
    })
}

/// Gives each kept piece of a face of `b` that was cut and keeps no box of its own the region of that
/// face, as where it was made (row PF12617). The draft's finish does so for `a`'s
/// ([`scx_brep::FaceRecord::made_box`]): it starts with them.
// perf: a search along the traced edges of each such face, paid for, once a face; a piece the
// selection dropped, a face not cut and one that keeps its box cost nothing.
fn made_where_b_was(
    ops: Operands<'_>,
    m: &mut Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut read: BTreeMap<FaceId, Option<Extent2d>> = BTreeMap::new();
    for (&f, k) in kept {
        if k.side != Side::B || !m.cut_b.contains(&k.of) {
            continue;
        }
        let (Some(face), Some(was)) = (m.draft.face(f), ops.b.face(k.of)) else {
            continue;
        };
        if face.record().made_box().is_some() || face.surface() != was.surface() {
            continue;
        }
        if let Entry::Vacant(first) = read.entry(k.of) {
            first.insert(match was.record().made_for_pieces_within(budget, stop) {
                Ok(made) => made,
                Err(CurveError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
                Err(CurveError::Stopped) => return Err(BooleanError::Cancelled),
                Err(_) => None,
            });
        }
        let made = read.get(&k.of).copied().flatten();
        if made.is_some() {
            m.draft.edit_face(f, |r| *r = r.clone().made_on(made));
        }
    }
    Ok(())
}

/// Joins a face's loops that pass one vertex into one loop: the face's boundary there
/// touches itself, so it is one walk passing the vertex twice (the loop that runs to the
/// vertex, round the other loop from it, and on). The first loop stays first; a lone
/// vertex's loop (one collapsed use) is left as it is. Two loops that meet at the vertex
/// only in space, a gap in uv that whole periods do not close, are two faces: the other
/// loop, with the holes inside it, goes to a new face on the surface, kept as `f` was.
/// Each look at a face's loops charges `budget` a unit and polls `stop` (row `PF1443`).
///
/// Two loops of one piece of a periodic face cut by its seam share the seam's pieces, each
/// used once by each loop a period apart. Moved by whole periods to run on from the vertex,
/// the other loop can bring such a piece's two uses to one place, where the face lies on
/// both sides of it (a band round a torus's tube crossing its `u` seam, the band's cut
/// along its `v` seam, row `PF3805`): that piece bounds nothing and is taken out as a slit
/// is, after the join, so the face keeps one cut across its seam.
///
/// Two loops that both pass a pole along its line, one pass running back within the other,
/// are one loop through that pass ([`pole_splice`], `PF4613`).
fn one_loop(
    m: &mut Imprint,
    kept: &mut BTreeMap<FaceId, Kept>,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let faces: Vec<FaceId> = m.draft.faces().map(scx_brep::Face::id).collect();
    let mut freed = false;
    for f in faces {
        loop {
            budget.charge(1)?;
            stop.check()?;
            let view = m.draft.face(f).ok_or_else(defect)?;
            let mut on: Vec<(VertexId, usize, usize)> = Vec::new();
            for (l, lp) in view.loops().enumerate() {
                if lp.uses().len() == 1 && lp.uses().all(|u| is_collapsed(m, u.record().edge)) {
                    continue;
                }
                for (p, u) in lp.uses().enumerate() {
                    if let Some(v) = u.start() {
                        on.push((v.id(), l, p));
                    }
                }
            }
            on.sort_unstable();
            let Some((v, (l, p), (k, q))) = on.windows(2).find_map(|w| match *w {
                [(a, l, p), (b, k, q)] if a == b && l != k => Some((a, (l, p), (k, q))),
                _ => None,
            }) else {
                break;
            };
            // PF4613: a loop whose pass along a pole's line runs back within the other's
            // pass there hangs from that line inside the face: it is spliced into the
            // other's pass ([`pole_splice`]), not moved to a face of its own below.
            if let Some(s) = pole_splice(m, &view, v, [l, k]) {
                let surface = view.surface().clone();
                m.draft
                    .edit_face(f, |r| pole_spliced(r, &s, &surface))
                    .flatten()
                    .ok_or_else(defect)??;
                continue;
            }
            // The edges both loops use: where whole periods bring the two uses of one to
            // one place, the face runs on across it (below).
            let shared: Vec<EdgeId> = {
                let edges_of = |i: usize| -> BTreeSet<EdgeId> {
                    view.loops()
                        .nth(i)
                        .into_iter()
                        .flat_map(|lp| lp.uses().map(|u| u.record().edge))
                        .collect()
                };
                edges_of(l).intersection(&edges_of(k)).copied().collect()
            };
            let surface = view.surface().clone();
            let made = view.record().made_box();
            let domain = surface.domain();
            let periods = [domain.u.period(), domain.v.period()];
            let (p, q) = along_shared(&view, l, k, periods).unwrap_or((p, q));
            // the face's operand and the operand's face it is a piece of, from one record:
            // `f` is a draft id, not the operand's (t2 1218zzHN)
            let source = kept.get(&f).copied();
            let split = m
                .draft
                .edit_face(f, |r| {
                    let mut other = r.loops.remove(k);
                    let lp = r.loops.get_mut(l)?;
                    lp.uses.rotate_left(p);
                    other.uses.rotate_left(q);
                    // The other loop's images moved by the whole periods between them at
                    // the vertex, so the joined loop runs on in uv (a loop placed a turn
                    // round a torus from the first).
                    let gap = use_end(lp.uses.last()?, true) - use_end(other.uses.first()?, false);
                    let [pu, pv] = periods;
                    let whole = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round());
                    let m = [whole(gap.x, pu), whole(gap.y, pv)];
                    // Where whole periods do not close the gap, the loops only meet at the
                    // vertex in space: on a closed surface with a bounded parameter (a
                    // sphere's or a pipe's spline twin) a piece crossed by its seam is two
                    // loops at its two ends in uv, each closed there. Joined they would jump
                    // the whole range, so the other loop bounds a face of its own.
                    let left = |g: f64, n: f64, p: Option<f64>| (g - n * p.unwrap_or(0.0)).abs();
                    let [mu, mv] = m;
                    if left(gap.x, mu, pu) > SAME_UV || left(gap.y, mv, pv) > SAME_UV {
                        // The loop alone bounds its inside (a counter-clockwise loop) or
                        // all but it (a clockwise one), its turn proved by the certified
                        // area (EC2: a sampled polygon's area turns on a thin loop).
                        let refuse = || source.map_or_else(defect, loop_sense);
                        let alone = FaceRecord::new(surface.clone(), r.sides, vec![other]);
                        let Some(turn) = alone.is_bounded_region() else {
                            return Some(Err(refuse()));
                        };
                        let within = if turn {
                            UvSide::Inside
                        } else {
                            UvSide::Outside
                        };
                        // The holes inside the loop go with it: a hole, turned the other
                        // way, is placed by points on its own exact pcurves, tested exactly
                        // against the loop.
                        let mut held = Vec::new();
                        let mut kk = 0;
                        while let Some(h) = r.loops.get(kk) {
                            let Some(h_turn) = h.is_outer(&surface) else {
                                return Some(Err(refuse()));
                            };
                            let mut inside = false;
                            if h_turn != turn {
                                let side = on_loop(h).into_iter().find_map(|q| {
                                    match alone.contains_uv(q) {
                                        Some(s @ (UvSide::Inside | UvSide::Outside)) => Some(s),
                                        _ => None,
                                    }
                                });
                                let Some(side) = side else {
                                    return Some(Err(refuse()));
                                };
                                inside = side == within;
                            }
                            if inside {
                                held.push(r.loops.remove(kk));
                            } else {
                                kk += 1;
                            }
                        }
                        let mut moved = alone.loops;
                        moved.extend(held);
                        return Some(Ok(Some((r.sides, moved))));
                    }
                    if m != [0.0, 0.0] {
                        for u in &mut other.uses {
                            u.geom = moved_by_periods(&surface, &u.geom, m)?;
                        }
                    }
                    lp.uses.append(&mut other.uses);
                    Some(Ok(None))
                })
                .flatten()
                .ok_or_else(defect)??;
            if let Some((sides, loops)) = split {
                let new = m
                    .draft
                    .add_face(FaceRecord::new(surface, sides, loops).made_on(made))
                    .map_err(|_| defect())?;
                piece_of(m, kept, f, new)?;
            } else if !shared.is_empty() {
                // PF3805: an edge the two loops shared, used once by each a period apart (a
                // seam piece between the two pieces of the face in uv), lies at one place
                // once the other loop is moved by whole periods: the joined face lies on both
                // sides of it, and it bounds nothing. It is taken out as any slit is
                // ([`Draft::take_out_slits`]); an end it leaves alone goes with the others.
                if !m.draft.take_out_slits(shared, zone).is_empty() {
                    freed = true;
                }
            }
        }
    }
    if freed {
        vertices(m);
    }
    Ok(())
}

/// How many looks of a share at a part are paid for at once, the stop asked with them.
const LOOKS: usize = 64;

/// What [`sharing`] finds: for each part the share it is as, and for each share the parts it lies in,
/// ascending.
type Sharing = (Vec<Option<usize>>, Vec<Vec<usize>>);

/// Shares `parts` parts out among `shares` shares, where `held(i, j)` tells whether some of share `i`
/// lies in part `j`. A part is as the share `own` where some of that lies in it, else as the first share
/// that does. Each share is looked at with each part once, and `charge` comes before each block of looks.
fn sharing<E>(
    [shares, parts]: [usize; 2],
    own: Option<usize>,
    held: impl Fn(usize, usize) -> bool,
    mut charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<Sharing, E> {
    let mut as_share = vec![None; parts];
    let mut lies_in = Vec::with_capacity(shares);
    for i in 0..shares {
        let mut on = Vec::new();
        for (j, first) in as_share.iter_mut().enumerate() {
            if j % LOOKS == 0 {
                charge(u64::try_from(LOOKS.min(parts - j)).unwrap_or(u64::MAX))?;
            }
            if held(i, j) {
                on.push(j);
                if first.is_none() || own == Some(i) {
                    *first = Some(i);
                }
            }
        }
        lies_in.push(on);
    }
    Ok((as_share, lies_in))
}

/// The faces each operand face is named on, from the `shares`: of each the operand face it is a piece of
/// and the faces it lies on. `charge` is asked for nothing before each block of them, for the stop.
fn named_on<E, On: Iterator<Item = FaceId>>(
    shares: impl Iterator<Item = ((Side, FaceId), On)>,
    mut charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<BTreeMap<Origin, BTreeSet<FaceId>>, E> {
    let mut named: BTreeMap<Origin, BTreeSet<FaceId>> = BTreeMap::new();
    let mut looks = 0_usize;
    let mut heard = || {
        let due = looks.is_multiple_of(LOOKS);
        looks += 1;
        if due { charge(0) } else { Ok(()) }
    };
    for ((side, of), mut on) in shares {
        let origin = match side {
            Side::A => Origin::Face(of),
            Side::B => Origin::Operand(side.operand(), Entity::Face(of)),
        };
        let faces = named.entry(origin).or_default();
        // one more than the faces, so that a share on none counts too
        loop {
            heard()?;
            let Some(g) = on.next() else { break };
            faces.insert(g);
        }
    }
    Ok(named)
}

/// Names and keeps the new faces of `p`, parted off its first. Where a merge had made that one face of
/// the `shares`, each part has the lineage of those that lie in it alone, and so has the first, and a
/// share absorbed is absorbed by the first part it lies in. Nothing is written where `charge` refuses.
fn name_parts(
    draft: &mut Draft,
    kept: &mut BTreeMap<FaceId, Kept>,
    absorbed: &mut Absorbed,
    shares: &[Share],
    p: &Parted,
    mut charge: impl FnMut(u64) -> Result<(), BooleanError>,
) -> Result<(), BooleanError> {
    let (&f, made) = p.faces.split_first().ok_or_else(defect)?;
    let k = *kept.get(&f).ok_or_else(defect)?;
    let own = shares.iter().position(|s| s.id == f);
    let held = |i: usize, j: usize| p.held.get(i).and_then(|on| on.get(j)) == Some(&true);
    let (as_share, lies_in) = sharing([shares.len(), p.faces.len()], own, held, &mut charge)?;
    let first_of = |on: &[usize]| on.first().and_then(|&j| p.faces.get(j).copied());
    let of_each = shares.iter().zip(&lies_in).map(|(s, on)| {
        let on = on.iter().filter_map(|&j| p.faces.get(j).copied());
        (s.of, on)
    });
    let named = named_on(of_each, &mut charge)?;
    // an origin of no share is one of the whole face's
    let holds = |o: Origin, g: FaceId| named.get(&o).is_none_or(|on| on.contains(&g));
    (draft.derive_parts(f, made, holds, charge)?).map_err(|_| defect())?;
    for (&g, i) in made.iter().zip(as_share.iter().skip(1)) {
        let share = i.and_then(|i| shares.get(i));
        let (side, of) = share.map_or((k.side, k.of), |s| s.of);
        kept.insert(g, Kept { side, of, ..k });
    }
    for (s, on) in shares.iter().zip(&lies_in) {
        if let (Some(g), Some(x)) = (first_of(on), absorbed.get_mut(&s.id)) {
            x.0 = g;
        }
    }
    Ok(())
}

/// Names the new face `made`, a piece of the kept face `f`, and keeps it as `f` is.
fn piece_of(
    m: &mut Imprint,
    kept: &mut BTreeMap<FaceId, Kept>,
    f: FaceId,
    made: FaceId,
) -> Result<(), BooleanError> {
    let k = *kept.get(&f).ok_or_else(defect)?;
    // A piece of `b`'s takes the lineage of the piece it is split from, which is
    // `b`'s face and, where it stands for a strip, `a`'s face too (PF3958).
    let from = match k.side {
        Side::A => Origin::Operand(k.side.operand(), Entity::Face(k.of)),
        Side::B => Origin::Face(f),
    };
    m.draft.derive(made, from).map_err(|_| defect())?;
    kept.insert(made, k);
    Ok(())
}

/// Where [`one_loop`] splices a loop into another's pass along a pole's line (`PF4613`).
#[derive(Debug, Clone)]
struct PoleSplice {
    /// The loop whose pass along the pole's line holds the other's, and that pass's position.
    host: usize,
    at: usize,
    /// The loop spliced in, and its pass's position.
    inner: usize,
    from: usize,
    /// The whole periods the spliced loop moves by, so its pass lies within the host's.
    shift: [f64; 2],
}

/// [`one_loop`]'s splice at a pole (`PF4613`): loops `l` and `k` of face `view` both pass
/// vertex `v` along a pole's line (each a collapsed use there: a cone's apex, a ball's pole,
/// as its pole segment in uv), the two passes running opposite ways along the line, one
/// within the other (a lune cut from a cone's side up to its apex by a tool whose own face
/// there is the cone's: the hole's pass runs back along a part of the outer loop's). In uv the
/// inner loop hangs from the pole's line within the host's pass, so the two are one loop: the
/// face's boundary runs along the line to where the inner loop leaves it, round the inner
/// loop and on along the line from where it comes back, its own pass (the part both passes
/// cover, both ways) gone. Two passes the same way (two sectors of a cone sharing only its
/// apex, each bounding a face of its own) or apart along the line give `None`.
///
/// The pin's boolean reaches the same loop when it inserts the hole's edges into the face:
/// an edge from a vertex goes into the sector its direction runs into
/// (`topology/face/p4.rs` `find_vertex_sector`, a cone's apex sectors told apart by the
/// generatrix's turn), here the outer loop's pass at the apex, and the loop then passes the
/// pole twice, each junction a free turn (`eval/pcurve.rs` `close`).
fn pole_splice(
    m: &Imprint,
    view: &scx_brep::Face<'_, scx_brep::Drafting<'_>>,
    v: VertexId,
    [l, k]: [usize; 2],
) -> Option<PoleSplice> {
    // The loop's one pass along the pole at `v`: its position and ends.
    let pass = |i: usize| -> Option<(usize, Point2, Point2)> {
        let lp = view.loops().nth(i)?;
        let mut at = lp.uses().enumerate().filter(|(_, u)| {
            u.start().map(scx_brep::Vertex::id) == Some(v) && is_collapsed(m, u.record().edge)
        });
        let (Some((p, u)), None) = (at.next(), at.next()) else {
            return None;
        };
        Some((p, use_end(u.record(), false), use_end(u.record(), true)))
    };
    let (a, b) = (pass(l)?, pass(k)?);
    let coord = |p: Point2, d: usize| if d == 0 { p.x } else { p.y };
    // The parameter the passes run in: the pole's line.
    let along = usize::from((a.2.y - a.1.y).abs() > (a.2.x - a.1.x).abs());
    let across = 1 - along;
    let length = |x: &(usize, Point2, Point2)| coord(x.2, along) - coord(x.1, along);
    let (la, lb) = (length(&a), length(&b));
    if la.abs() <= SAME_UV || lb.abs() <= SAME_UV || la.signum() == lb.signum() {
        return None;
    }
    if [a.1, a.2, b.1, b.2]
        .iter()
        .any(|&p| (coord(p, across) - coord(a.1, across)).abs() > SAME_UV)
    {
        return None;
    }
    let ((host, h), (inner, i)) = if la.abs() >= lb.abs() {
        ((l, a), (k, b))
    } else {
        ((k, b), (l, a))
    };
    let domain = view.surface().domain();
    let period = [domain.u.period(), domain.v.period()]
        .get(along)
        .copied()
        .flatten()?;
    // Places along the host's pass, 0 at its start and `span` at its end; the inner pass runs
    // back from `t(i.1)` to `t(i.2)`.
    let dir = length(&h).signum();
    let span = length(&h).abs();
    let t = |p: Point2| (coord(p, along) - coord(h.1, along)) * dir;
    let (back, out) = (t(i.2), t(i.1));
    let lo = ((-SAME_UV - back) / period).ceil();
    let hi = ((span + SAME_UV - out) / period).floor();
    if lo > hi {
        return None;
    }
    let whole = lo * dir;
    Some(PoleSplice {
        host,
        at: h.0,
        inner,
        from: i.0,
        shift: if along == 0 {
            [whole, 0.0]
        } else {
            [0.0, whole]
        },
    })
}

/// Face record `r` with loop `s.inner` spliced into loop `s.host`'s pass along the pole
/// ([`pole_splice`]): the host's pass on to where the inner loop's pass ends, the inner
/// loop's other uses (moved by `s.shift`), and the inner loop's pass from where it started on
/// to where the host's ended. `None` where a record is not as read.
fn pole_spliced(
    r: &mut FaceRecord,
    s: &PoleSplice,
    surface: &Surface,
) -> Option<Result<(), BooleanError>> {
    let mut inner = r.loops.get(s.inner)?.uses.clone();
    if s.shift != [0.0, 0.0] {
        for u in &mut inner {
            u.geom = moved_by_periods(surface, &u.geom, s.shift)?;
        }
    }
    inner.rotate_left(s.from);
    let its = inner.remove(0);
    let hosts = r.loops.get(s.host)?.uses.get(s.at)?.clone();
    let pass = |u: &EdgeUse, a: Point2, b: Point2| -> Result<EdgeUse, BooleanError> {
        let geom = if a == b {
            UseGeom::Point(a)
        } else {
            pole_segment(a, b, u.sense, u.edge).map_err(|_| defect())?
        };
        Ok(EdgeUse::new(u.edge, u.sense, geom))
    };
    let to = pass(&hosts, use_end(&hosts, false), use_end(&its, true));
    let on = pass(&its, use_end(&its, false), use_end(&hosts, true));
    let (to, on) = match (to, on) {
        (Ok(to), Ok(on)) => (to, on),
        (Err(e), _) | (_, Err(e)) => return Some(Err(e)),
    };
    let host = r.loops.get_mut(s.host)?;
    host.uses
        .splice(s.at..=s.at, core::iter::once(to).chain(inner).chain([on]));
    r.loops.remove(s.inner);
    Some(Ok(()))
}

/// Where [`one_loop`] joins loops `l` and `k` of face `view`: the positions `(p, q)` its
/// rotations start at, so that `l`'s last use and `k`'s first are one edge both loops use,
/// in opposite senses, their images whole `periods` apart. Moved by those periods the two
/// uses lie at one place, side by side, and the edge is taken out; the loops are joined
/// along it. `None` where no shared edge is so (the join stays at the shared vertex).
///
/// PF3838: two loops sharing two edges at their two ends (a torus's quarter and the rest,
/// each spanning the `v` seam, sharing the tube's circles at `u = 0` and `u = pi/2`) share
/// each end vertex at two places a `v` period apart. Joined at a corner of one and the
/// diagonal corner of the other, the loop ran out to the other piece through that one
/// point (`VertexNotManifold`), no edge brought to one place.
fn along_shared(
    view: &scx_brep::Face<'_, scx_brep::Drafting<'_>>,
    l: usize,
    k: usize,
    periods: [Option<f64>; 2],
) -> Option<(usize, usize)> {
    let uses = |i: usize| -> Vec<&EdgeUse> {
        view.loops()
            .nth(i)
            .into_iter()
            .flat_map(|lp| lp.uses().map(scx_brep::Use::record))
            .collect()
    };
    let (a, b) = (uses(l), uses(k));
    let whole = |g: f64, p: Option<f64>| match p {
        Some(p) => (g - (g / p).round() * p).abs() <= SAME_UV,
        None => g.abs() <= SAME_UV,
    };
    a.iter().enumerate().find_map(|(i, x)| {
        b.iter().enumerate().find_map(|(j, y)| {
            if x.edge != y.edge || x.sense == y.sense {
                return None;
            }
            let gap = use_end(x, true) - use_end(y, false);
            let [pu, pv] = periods;
            (whole(gap.x, pu) && whole(gap.y, pv)).then_some(((i + 1) % a.len(), j))
        })
    })
}

/// Two edges of one straight shape between the same two vertices, one face bounding each and
/// using them in opposite senses, are one edge of the two faces (`PF2237`). An operand's edge
/// four faces bound (a hole's end disc meeting a pocket's corner along its diameter, the
/// disc's halves and the pocket's walls) leaves one edge per side where the other operand
/// takes the walls away; each then bounds one face, and the two lie on one segment between
/// one pair of vertices. The pin reaches the same edge through its self-touch glue
/// (`glue_self_touching_edges`, #16392).
pub(crate) fn glue_twins(draft: &mut Draft) -> Result<(), BooleanError> {
    let mut lone: BTreeMap<[VertexId; 2], Vec<(EdgeId, Fin)>> = BTreeMap::new();
    for e in draft.edges() {
        let ends = e.ends();
        let mut fins = e.fins();
        if let (
            Some(f),
            None,
            Some(EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }),
        ) = (fins.next(), fins.next(), e.shape())
            && ends[0] != ends[1]
        {
            lone.entry(ends).or_default().push((e.id(), f));
        }
    }
    for twins in lone.into_values() {
        let [(keep, kept), (gone, fin)] = twins[..] else {
            continue;
        };
        let shape = |e: EdgeId| draft.edge(e).and_then(|v| v.shape().cloned());
        if kept.sense == fin.sense || shape(keep) != shape(gone) {
            continue;
        }
        draft.merge_edge(gone, keep).ok_or_else(defect)?;
        draft
            .edit_face(fin.face, |r| {
                for u in r.loops.iter_mut().flat_map(|lp| lp.uses.iter_mut()) {
                    if u.edge == gone {
                        u.edge = keep;
                    }
                }
            })
            .ok_or_else(defect)?;
    }
    Ok(())
}

/// Takes out each kept face that is a lens of two straight edges between one pair of
/// vertices standing within the resolution of each other (`PF4177`): a corner sliver one of
/// the operands' own edges bounds. A triangle 800 wide and 1.5 high, its base corner 0.0037
/// rad sharp, on another prism's base, where a vertex of that prism stands on the base
/// 1.3e-3 from the corner and 4.7e-6 under the triangle's side: the vertex holds the side
/// there, so the triangle's floor and roof each keep the corner between its side and its
/// base as a face of their own. Two straight edges meet only at their ends, the vertices
/// standing within the resolution of each line, so the lens is no wider than the most both
/// lines stand off its vertices: under the resolution it is gone (Brett 12-12), the face
/// taken out and recorded removed with a warning, and its two edges are one edge of the
/// faces beside it, as they would be with no sliver.
// perf: one look at each kept face's loops; line readings only for a two-use face.
fn drop_lenses(
    m: &mut Imprint,
    kept: &mut BTreeMap<FaceId, Kept>,
    doc: Document,
    warnings: &mut Vec<Warning>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let zone = doc.resolution().zone().mm();
    let lens = |m: &Imprint, f: FaceId| {
        wedge::lens_of(m, f, zone).map(|(e, length, width)| (e, length * width, width))
    };
    let found: Vec<(FaceId, [EdgeId; 2], f64, f64)> = kept
        .keys()
        .filter_map(|&f| lens(m, f).map(|(e, area, width)| (f, e, area, width)))
        .collect();
    for (f, pair, area, width) in found {
        if m.draft.remove_face(f).is_none() {
            continue;
        }
        kept.remove(&f);
        // The lens's two edges, one curve within the resolution, are one edge of the faces
        // beside it: the one more faces bound stays.
        let fins = |m: &Imprint, e: EdgeId| m.draft.edge(e).map_or(0, |v| v.fins().count());
        let [keep, gone] = if fins(m, pair[0]) >= fins(m, pair[1]) {
            pair
        } else {
            [pair[1], pair[0]]
        };
        let beside: Vec<FaceId> = m
            .draft
            .edge(gone)
            .map_or_else(Vec::new, |v| v.fins().map(|x| x.face).collect());
        m.draft.merge_edge(gone, keep).ok_or_else(defect)?;
        for g in beside {
            // The edge kept stands up to the lens's width off the faces the other bounded (PF8592).
            let on = m.draft.face(g).ok_or_else(defect)?.surface().clone();
            standing::restate(&mut m.draft, keep, &on, zone, budget, stop)?;
            m.draft
                .edit_face(g, |r| {
                    for u in r.loops.iter_mut().flat_map(|lp| lp.uses.iter_mut()) {
                        if u.edge == gone {
                            u.edge = keep;
                        }
                    }
                })
                .ok_or_else(defect)?;
            // the kept edge's curve stands within the lens's width of the face
            let projected = m
                .draft
                .write_pcurves_projecting(g, &doc, Length::from_mm(zone), budget, stop)
                .map_err(|_| unanswered(budget, stop))?;
            // a gap not at or below the zone (NaN included) is off
            let off = |g: f64| {
                !matches!(
                    g.partial_cmp(&zone),
                    Some(core::cmp::Ordering::Less | core::cmp::Ordering::Equal)
                )
            };
            // one the budget left wider than that is not measured to its end
            if projected.iter().any(|p| off(p.gap.upper())) {
                return Err(unanswered(budget, stop));
            }
        }
        warnings.push(Warning {
            entity: Entity::Face(f),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        });
        m.draft.note_removed(Removed {
            how: Removal::Collapsed,
            area,
            bound: area * width,
            owed: None,
        });
    }
    Ok(())
}

/// Where a use's image in uv ends (`end`) or starts, in the use's own sense.
fn use_end(u: &EdgeUse, end: bool) -> Point2 {
    match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            let last = end == (u.sense == Sense::Forward);
            curve.point(if last { interval.max() } else { interval.min() })
        }
        UseGeom::Point(p) => *p,
    }
}

/// The direction of travel of `u`'s image in uv where it starts, or where it ends (`end`).
/// `None` for a point use.
fn use_dir(u: &EdgeUse, end: bool) -> Option<Vec2> {
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    let forward = u.sense == Sense::Forward;
    let d = if end == forward {
        curve.tangent_dir(interval.max(), Approach::Below)
    } else {
        curve.tangent_dir(interval.min(), Approach::Above)
    }?
    .as_vec();
    Some(if forward { d } else { -d })
}

/// Whether `cut`, a use leaving the vertex the use `(l, i)` of `rec` arrives at, leaves it into
/// the face there: between that use's way back and the next use of its loop, counter-clockwise
/// in uv from the next one (a face lies left of its uses). Not within [`pinch::TIED`] of either,
/// where a rounding would say which side it is on. Two sides within it of each other are a
/// spur's tip, the face all round it, only where they are one edge there and back on one image;
/// otherwise a wedge too narrow to tell from a slit, which takes nothing.
fn corner_takes(rec: &FaceRecord, (l, i): (usize, usize), cut: &EdgeUse) -> bool {
    let Some(uses) = rec.loops.get(l).map(|lp| &lp.uses) else {
        return false;
    };
    let (Some(here), Some(next)) = (uses.get(i), uses.get(i + 1).or_else(|| uses.first())) else {
        return false;
    };
    let (Some(back), Some(out), Some(x)) = (
        use_dir(here, true),
        use_dir(next, false),
        use_dir(cut, false),
    ) else {
        return false;
    };
    let turn = |d: Vec2| {
        let a = fmath::atan2(out.cross(d), out.dot(d));
        if a < 0.0 { a + TAU } else { a }
    };
    let spur = here.edge == next.edge && here.sense != next.sense && here.geom == next.geom;
    let corner = match turn(-back) {
        _ if spur => TAU,
        a if a <= pinch::TIED || a >= TAU - pinch::TIED => return false,
        a => a,
    };
    let at = turn(x);
    at > pinch::TIED && at < corner - pinch::TIED
}

/// Whether draft edge `e` is collapsed (a pole, or a lone vertex's).
fn is_collapsed(m: &Imprint, e: EdgeId) -> bool {
    m.draft
        .edge(e)
        .is_some_and(|v| matches!(v.shape(), Some(EdgeShape::Collapsed)))
}

/// Removes the edges no face bounds and refuses an edge one face bounds, unless `free`
/// (a lamina's or a sheet's edge); puts the fins of an edge more than two bound in radial
/// order ([`pinch::order_fins`]), `zone` the body's resolution. Twin straight edges are one
/// edge first ([`glue_twins`]).
///
/// An edge one face alone bounds twice as a slit, its pcurves at one place (`PF3771`: an
/// operand's floor a wall stood on along a line, the wall's faces there dropped inside the
/// other operand), bounds nothing: the face runs on across it, and it is taken out
/// ([`Draft::take_out_slits`](scx_brep::Draft::take_out_slits)). Returns the ends of the
/// edges so taken out, which may now lie between two edges of one curve.
fn edges(m: &mut Imprint, free: bool, zone: f64) -> Result<Vec<VertexId>, BooleanError> {
    glue_twins(&mut m.draft)?;
    let mut gone = Vec::new();
    let mut pinched = Vec::new();
    let mut twice = Vec::new();
    for e in m.draft.edges() {
        let fins: Vec<_> = e.fins().collect();
        let collapsed = matches!(e.shape(), Some(EdgeShape::Collapsed));
        match fins.as_slice() {
            [] => gone.push(e.id()),
            [_] if collapsed => {}
            [a, b] if a.face == b.face && !collapsed => twice.push((e.id(), e.ends())),
            [_, _] => {}
            [_] if free => {}
            [_] => return Err(defect()),
            _ => pinched.push(e.id()),
        }
    }
    for e in gone {
        m.draft.remove_edge(e);
    }
    for e in pinched {
        pinch::order_fins(&mut m.draft, e, free, zone)?;
    }
    let mut ends = Vec::new();
    if !twice.is_empty() {
        let out = m
            .draft
            .take_out_slits(twice.iter().map(|&(e, _)| e), Length::from_mm(zone));
        for (e, v) in twice {
            if out.binary_search(&e).is_ok() {
                ends.extend(v);
            }
        }
    }
    Ok(ends)
}

/// Removes the vertices no edge ends at, and no shell holds.
fn vertices(m: &mut Imprint) {
    let mut used: BTreeSet<VertexId> = BTreeSet::new();
    for e in m.draft.edges() {
        used.extend(e.ends());
    }
    for s in m.draft.shells() {
        used.extend(s.record().lone_vertices.iter().copied());
    }
    let gone: Vec<VertexId> = m
        .draft
        .vertices()
        .map(scx_brep::Vertex::id)
        .filter(|v| !used.contains(v))
        .collect();
    for v in gone {
        m.draft.remove_vertex(v);
    }
}

/// Joins two edges that meet at a vertex no other edge ends at, run on along one curve and
/// bound the same faces the same way, whichever way each line is stored: the vertex goes.
///
/// Each join rewrites its faces' loops, resolving only the joined edge's uses: the others
/// keep the pcurves and bounds the face holds ([`KeptUses`]). A face of `n` joins so writes
/// each use about once rather than `n` times (PF34: a helix wall's joins made the union
/// quadratic in the turns), and a joined top, with edges up to a zone off it and so without
/// an exact pcurve, still loses the vertices on its straight runs (PF605).
///
/// Only the vertices in `joinable` go (`PF1686`, the pin's `boolean_post_process` vertex
/// list): where the operands meet (the merged points) and the ends of the edges the merge
/// took out. An operand's own vertex between two of its edges stays, as the operand had it.
///
/// The vertex order stays the same after a join. Only the joined vertex
/// goes. At the far end of the removed edge, the kept edge takes its
/// place. One unit of `budget` and a poll of `stop` per pass (PF1443).
fn join_edges(
    ops: Operands<'_>,
    m: &mut Imprint,
    joinable: &BTreeSet<VertexId>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    budget.charge(1)?;
    stop.check()?;
    if joinable.is_empty() {
        return Ok(());
    }
    let mut ends: BTreeMap<VertexId, Vec<EdgeId>> =
        joinable.iter().map(|&v| (v, Vec::new())).collect();
    // how many pieces of a seam and how many other edges come to a vertex
    let mut come: BTreeMap<VertexId, [usize; 2]> = BTreeMap::new();
    for e in m.draft.edges() {
        let kind = usize::from(crate::rim_touch::seam_of(e).is_none());
        for v in e.ends() {
            if let Some(es) = ends.get_mut(&v) {
                es.push(e.id());
                if let Some(n) = come.entry(v).or_default().get_mut(kind) {
                    *n += 1;
                }
            }
        }
    }
    let zone = ops.a.resolution().zone().mm();
    let mut passed = BTreeSet::new();
    let mut visits = Visits::default();
    for (v, _) in come.into_iter().filter(|(_, n)| n.iter().all(|&n| n > 1)) {
        let Some(es) = ends.get_mut(&v) else {
            continue;
        };
        if let Some(seam) = passing_seam(&m.draft, zone, es, &mut visits, budget, stop)? {
            *es = seam.to_vec();
            passed.insert(v);
        }
    }
    let mut uses = BTreeMap::new();
    loop {
        let mut joined = None;
        for (&v, es) in &mut ends {
            let &[e0, e1] = es.as_slice() else {
                continue;
            };
            if e0 == e1 {
                continue;
            }
            if let Some(plan) = join_plan(ops, m, v, e0, e1) {
                if apply_join(m, (v, passed.contains(&v)), &plan, doc, &mut uses)? {
                    joined = Some((v, plan));
                    break;
                }
                // A vertex whose join a face refused stays even after other joins.
                es.clear();
            }
        }
        let Some((v, plan)) = joined else {
            return Ok(());
        };
        budget.charge(1)?;
        stop.check()?;
        ends.remove(&v);
        for end in plan.ends {
            if let Some(es) = ends.get_mut(&end) {
                for e in es.iter_mut().filter(|e| **e == plan.gone) {
                    *e = plan.keep;
                }
            }
        }
    }
}

/// Of the edges `es` at a vertex, the two pieces of a face's own seam that only passes there (#4242): no other
/// edge at the vertex bounds that face, one of them runs from it to a corner of the face, proved within the
/// resolution of the face's surface all the way, and another is proved farther from it somewhere. An edge told neither
/// way is no evidence, and the seam stays held. That edge and the face open a flat wedge from
/// the corner. The vertex stands in the wedge, over the face, and no nearer to it than the edge is before and
/// after; where the seam passes says nothing about the solid. Held to the vertex, the seam joined the faces
/// on both sides of the wedge at that one point.
///
/// A corner that touches the face there alone keeps its vertex: no edge of it runs along the face to a corner. Nor is
/// the point where two seams of a closed face cross a corner of it. And where every edge there runs on to a corner, the film between
/// the two is closed all round, and the vertex is where they touch (a ring on a plate split beside the circle they meet
/// along).
///
/// # Errors
///
/// The budget's exhaustion and a stop.
// perf: only at a vertex two pieces of a seam and two other edges come to, a unit for 16 of its edges, their
// fins and the face's loops and uses together ([`Visits`]); one curve-surface gap search per edge from there to a
// corner, and per other edge only where one of those runs along the face, until one leaves.
fn passing_seam(
    draft: &Draft,
    zone: f64,
    es: &[EdgeId],
    visits: &mut Visits,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[EdgeId; 2]>, BooleanError> {
    visits.pay(es.len(), budget, stop)?;
    let seam_of = |e: EdgeId| crate::rim_touch::seam_of(draft.edge(e)?);
    let Some((e0, f)) = es.iter().find_map(|&e| Some((e, seam_of(e)?))) else {
        return Ok(None);
    };
    let mut own = Vec::new();
    for &e in es {
        let Some(edge) = draft.edge(e) else {
            continue;
        };
        visits.pay(edge.fins().len(), budget, stop)?;
        if edge.fins().any(|x| x.face == f) {
            own.push(e);
        }
    }
    let &[a, b] = own.as_slice() else {
        return Ok(None);
    };
    let other = if a == e0 { b } else { a };
    if a == b || seam_of(other) != Some(f) {
        return Ok(None);
    }
    let Some(face) = draft.face(f) else {
        return Ok(None);
    };
    let loops = &face.record().loops;
    visits.pay(loops.len(), budget, stop)?;
    // where a seam alone ends the face goes on
    let mut corners = BTreeSet::new();
    for l in loops {
        visits.pay(l.uses.len(), budget, stop)?;
        let edges = l.uses.iter().filter_map(|u| draft.edge(u.edge));
        corners.extend(
            edges
                .filter(|e| crate::rim_touch::seam_of(*e).is_none())
                .flat_map(scx_brep::Edge::ends),
        );
    }
    let others = es.iter().filter(|e| !own.contains(e));
    let (to_corner, rest): (Vec<_>, Vec<_>) = (others.filter_map(|&e| draft.edge(e)))
        .partition(|e| e.ends().iter().any(|v| corners.contains(v)));
    // `None` on doubt: the seam stays held
    let mut stands =
        |e: &scx_brep::Edge<'_, scx_brep::Drafting<'_>>| -> Result<Option<bool>, BooleanError> {
            let Some(EdgeShape::Curve { curve, interval }) = e.shape() else {
                return Ok(None);
            };
            let (wall, ends) = (face.surface(), [0.0; 2]);
            crate::faceface::window_stands(curve, *interval, ends, wall, zone, budget, stop)
                .or_else(|e| crate::returning::unproved(&e).map(|()| None))
        };
    let (mut runs, mut leaves) = (false, false);
    for e in &to_corner {
        match stands(e)? {
            Some(true) => runs = true,
            Some(false) => leaves = true,
            None => {}
        }
        if runs && leaves {
            return Ok(Some([a, b]));
        }
    }
    if !runs {
        return Ok(None);
    }
    // an edge that ends elsewhere counts only where one runs to a corner
    for e in &rest {
        if stands(e)? == Some(false) {
            return Ok(Some([a, b]));
        }
    }
    Ok(None)
}

/// A closed curve's period.
const fn period(c: &Curve) -> Option<f64> {
    match c {
        Curve::Circle(_) | Curve::Ellipse(_) => Some(TAU),
        _ => None,
    }
}

/// The interval of `curve` from `i0`'s start running on through `i1`, when `i1` starts where
/// `i0` ends, up to a whole period and `slack` (radians or the curve's parameter) besides
/// rounding; `None` if it does not, or if the two pass more than a period. The run ends at
/// most at the end of a curve that has one (PF1769): `i1` shifted by `shift`, a rounding of
/// the join's own tolerance, would otherwise end a rounding past a NURBS curve's knot range.
pub(crate) fn run_on(curve: &Curve, i0: Extent1d, i1: Extent1d, slack: f64) -> Option<Extent1d> {
    let shift = runs_into(curve, i0, i1, slack)?;
    let period = period(curve);
    let end = i1.max() + shift;
    if period.is_some_and(|p| end - i0.min() > p * (1.0 + 1e-12)) {
        return None;
    }
    let end = match curve.domain() {
        ParamDomain::Bounded(d) => end.min(d.max()),
        _ => end,
    };
    Extent1d::new(i0.min(), end)
}

/// What to add to `i1` for it to start where `i0` ends, whole periods and `slack` as in
/// [`run_on`]; `None` where it starts elsewhere.
fn runs_into(curve: &Curve, i0: Extent1d, i1: Extent1d, slack: f64) -> Option<f64> {
    let shift = i0.max() - i1.min();
    let fits = shift.abs() <= 1e-12 * (1.0 + i0.max().abs()) + slack
        || period(curve).is_some_and(|p| {
            let k = (shift / p).round();
            k != 0.0 && (shift - k * p).abs() <= 1e-12 * (1.0 + p) + slack
        });
    fits.then_some(shift)
}

/// Whether `b` is the circle `a` written in another frame, each within `reach` of the
/// other: `Some(at)`, `b`'s parameter `t` being `a`'s `t + at`. Their frames' normals must lie
/// on one side (as the bound this test replaced read them; PF3005 open: whether the senses
/// should sign them), and the circles be one within `reach` ([`same_circle`], the kernel's
/// one closed-form test).
fn one_circle(a: &scx_curve::Circle, b: &scx_curve::Circle, reach: f64) -> Option<f64> {
    let (fa, fb) = (a.frame(), b.frame());
    let sa = a.sense().sign();
    let ra = a.radius().mm();
    let one_side = fa.z().as_vec().dot(fb.z().as_vec()) > 0.0;
    if !(one_side && ra > reach && same_circle(a, b, reach)) {
        return None;
    }
    // `b`'s start on `a`: its x axis in `a`'s (x, sense y).
    let x = fb.x().as_vec();
    let at = fmath::atan2(x.dot(fa.y().as_vec()) * sa, x.dot(fa.x().as_vec()));
    Some(at)
}

/// How two edges become one: `keep` absorbs `gone`, over `interval` from `ends[0]` to
/// `ends[1]`.
struct Join {
    keep: EdgeId,
    gone: EdgeId,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
    faces: Vec<FaceId>,
    /// The joined edge's accuracy ([`joined_accuracy`]), true of both pieces
    /// ([`Draft::joined_record`](scx_brep::Draft::joined_record)).
    accuracy: Option<Arc<Recorded>>,
    /// Whether `gone` was read [`backwards`]: its uses' pcurves run the other way.
    turned: bool,
    /// Whether both edges are pieces of the one curve, in one parameter, and the joined edge's
    /// record is true of both ([`Recorded::larger_covers`]): what each states of its curve it
    /// states of the joined one.
    one_curve: bool,
}

/// The one line two pieces of line lie on, `a` running into their vertex and `b` out of it,
/// and its interval from `a`'s start to `b`'s end: `a`'s line if `keep_a`, else `b`'s. Both
/// must run the same way, and every end of both lie within `reach` of that line.
pub(crate) fn lines_run_on(
    (l0, i0): (&scx_curve::Line, Extent1d),
    (l1, i1): (&scx_curve::Line, Extent1d),
    keep_a: bool,
    reach: f64,
) -> Option<(scx_curve::Line, Extent1d)> {
    if l0.direction().dot(l1.direction()) <= 0.0 {
        return None;
    }
    let line = if keep_a { l0 } else { l1 };
    let ends = [
        l0.point(i0.min()),
        l0.point(i0.max()),
        l1.point(i1.min()),
        l1.point(i1.max()),
    ];
    let off = |p: Point3| {
        (p - line.origin()).cross(line.direction()).length() / line.direction().length()
    };
    if ends.into_iter().any(|p| off(p) > reach) {
        return None;
    }
    // On the kept line: its parameter at the far end of the other.
    let t =
        |p: Point3| (p - line.origin()).dot(line.direction()) / line.direction().length_squared();
    // Keep the surviving trim exactly. Projecting its own rounded
    // point back onto a distant line can change the parameter at a
    // cut shared with the next piece, so those pieces no longer run on.
    let (s, e) = if keep_a {
        (i0.min(), t(ends[3]))
    } else {
        (t(ends[0]), i1.max())
    };
    Some((*line, Extent1d::new(s, e)?))
}

/// The line two pieces join on, its interval, and whether it is the first piece's. `pieces` are the
/// one running into their vertex and the one out of it, `outer` the vertices at their other ends.
///
/// Where the faces are two planes that cross (`planes`), it is the line that stands nearer to both
/// over the joined length, the kept edge's own (the first's if `first_kept`) at a tie; else the
/// kept edge's own. The heights compared are rounded: they rank the two and bound nothing.
///
/// A line whose interval can't hold the other piece's end is no candidate ([`holds_end`]), however
/// near the planes it runs: a line written from an origin `2^40` mm away has no parameter for an
/// end between its roundings, and [`line_gap`] says nothing of a length lost along the line.
pub(crate) fn joined_line(
    pieces: [(&scx_curve::Line, Extent1d); 2],
    outer: [Point3; 2],
    first_kept: bool,
    planes: Option<[(Point3, Vec3); 2]>,
    reach: f64,
) -> Option<(scx_curve::Line, Extent1d, bool)> {
    let [a, b] = pieces;
    let on = |first: bool| {
        let (line, i) = lines_run_on(a, b, first, reach)?;
        // The end projected is the other piece's outer one.
        let holds = if first {
            holds_end((&line, i.max()), (b.0, b.1.max()), outer[1], reach)
        } else {
            holds_end((&line, i.min()), (a.0, a.1.min()), outer[0], reach)
        };
        holds.then_some((line, i, first))
    };
    let own = on(first_kept);
    let Some(planes) = planes else {
        return own;
    };
    let off = |(line, i, _): &(scx_curve::Line, Extent1d, bool)| {
        let ends = [line.point(i.min()), line.point(i.max())];
        let heights = planes
            .iter()
            .flat_map(|&(o, n)| ends.map(|p| (p - o).dot(n).abs()));
        heights.fold(0.0, f64::max)
    };
    match (own, on(!first_kept)) {
        (Some(a), Some(b)) if off(&b) < off(&a) => Some(b),
        (a, b) => a.or(b),
    }
}

/// Whether `line` at the parameter stored for an end is no farther from its vertex, `outer`, than
/// `reach`, or than the piece the end is of, `own`, was there.
///
/// Asked twice, of the point as it is evaluated and of the exact one, each against the same reading
/// of `own`: far from a line's origin the two part, and neither's old miss is leave for the other
/// to grow. The exact misses are compared as sums of squares, without rounding.
fn holds_end(
    (line, t): (&scx_curve::Line, f64),
    own: (&scx_curve::Line, f64),
    outer: Point3,
    reach: f64,
) -> bool {
    let evaluated = |(l, t): (&scx_curve::Line, f64)| l.point(t).distance(outer);
    let miss = evaluated((line, t));
    if !(miss <= reach || miss <= evaluated(own)) {
        return false;
    }
    let exact = |(l, t): (&scx_curve::Line, f64)| {
        let (o, d, t) = (l.origin(), l.direction(), Expansion::of(t));
        let off = |o, d, p| Expansion::difference(o, p).add(&Expansion::of(d).mul(&t));
        [
            off(o.x, d.x, outer.x),
            off(o.y, d.y, outer.y),
            off(o.z, d.z, outer.z),
        ]
    };
    let off = exact((line, t));
    let [x, y, z] = off.each_ref().map(Expansion::enclosure);
    if Vec3::new(x, y, z).norm().hi <= reach {
        return true;
    }
    let square = |[x, y, z]: &[Expansion; 3]| x.mul(x).add(&y.mul(y)).add(&z.mul(z));
    square(&off).sub(&square(&exact(own))).sign() <= 0
}

/// How far any point of `a` over `t` is from the line `b`, at most: farthest at an end. Zero where
/// `a` runs along `b` to the bit, which is read exactly, so an edge cut in two and joined again
/// states what it did.
pub(crate) fn line_gap(a: &scx_curve::Line, t: Extent1d, b: &scx_curve::Line) -> f64 {
    let of = Expansion::of;
    let d = b.direction();
    let off = |t: f64| {
        // a point of `a` from `b`'s origin, exactly
        let along = |o: f64, d: f64, p: f64| Expansion::difference(o, p).add(&of(d).mul(&of(t)));
        let (o, e, p) = (a.origin(), a.direction(), b.origin());
        let [x, y, z] = [
            along(o.x, e.x, p.x),
            along(o.y, e.y, p.y),
            along(o.z, e.z, p.z),
        ];
        let [u, v, w] = [d.x, d.y, d.z].map(of);
        let cross = [
            y.mul(&w).sub(&z.mul(&v)),
            z.mul(&u).sub(&x.mul(&w)),
            x.mul(&v).sub(&y.mul(&u)),
        ];
        if cross.iter().all(|c| c.sign() == 0) {
            return Ivl::from(0.0);
        }
        let [x, y, z] = cross.map(|c| c.enclosure());
        Vec3::new(x, y, z).norm() / d.map(Ivl::from).norm()
    };
    off(t.min()).hi.max(off(t.max()).hi)
}

/// The edge run the other way, `C'(t) = C(-t)`, its interval negated: exact for a line and a
/// circle (the same points to the bit). `None` for every other curve.
pub(crate) fn backwards(curve: &Curve, i: Extent1d) -> Option<(Curve, Extent1d)> {
    let back = match curve {
        Curve::Line(l) => Curve::Line(l.reversed()),
        Curve::Circle(c) => Curve::Circle(c.reversed()),
        _ => return None,
    };
    Some((back, Extent1d::new(-i.max(), -i.min())?))
}

/// What the rounding of [`turn_between`] can add to a turn: each sine and cosine within an ulp of
/// one, and the products and their sum.
const TURN_ROUNDING: f64 = 4.0 * f64::EPSILON;

/// What a turn between two frames ([`turn_to`]) can be off by, their axes counted: 8 roundings
/// for the directions, 4 for the frames' turn as [`one_circle`] reads it, and 12 for each frame,
/// whose axes may be off unit length and square by [`AXIS_TOLERANCE`](scx_num::frame::AXIS_TOLERANCE).
const FRAMES_ROUNDING: f64 = 36.0 * f64::EPSILON;

/// The turn from the direction at angle `a` to that at `b`, to `(-pi, pi]`, within
/// [`TURN_ROUNDING`]. It is read off the two directions: `b - a` less a multiple of the stored
/// `TAU`, which is 2.4e-16 short of a whole turn, is off by that much for every turn.
fn turn_between(a: f64, b: f64) -> f64 {
    turn_to([a, 0.0], [b, 0.0])
}

/// [`turn_between`] two directions, each given by an angle and the turn of the frame it is read
/// in. The two are never added: beside an angle many turns on, a frame's turn is lost in the sum.
fn turn_to(a: [f64; 2], b: [f64; 2]) -> f64 {
    let [(sa, ca), (sb, cb)] = [a, b].map(|[t, at]| {
        let ((s, c), (sf, cf)) = (fmath::sin_cos(t), fmath::sin_cos(at));
        if at == 0.0 {
            (s, c)
        } else {
            (s * cf + c * sf, c * cf - s * sf)
        }
    });
    fmath::atan2(ca * sb - sa * cb, ca * cb + sa * sb)
}

/// The angle `t` read `turns` whole turns on: the same direction, within [`TURN_ROUNDING`] and an
/// ulp of the angle read.
fn turned_on(t: f64, turns: f64) -> f64 {
    if turns == 0.0 {
        return t;
    }
    let to = t + turns * TAU;
    let off = turn_between(t, to);
    if off.abs() <= TURN_ROUNDING {
        to
    } else {
        to - off
    }
}

/// A circle's run whose two ends are one vertex, as one whole turn.
///
/// Each piece's angles were read off its own copies of the places, so the pieces round a rim add
/// up to a turn but for a rounding, over it or under. The two outer ends are one place, as the
/// inner ones are where the pieces join, so they are held to the same limit: the turn between
/// them, along the arc, is within `reach`, and shorter than either piece (`least`). The run then
/// ends where it starts. No join moves an outer end to meet the next piece ([`trims_run_on`],
/// [`circles_run_on`]), so what is read here is this vertex's gap alone, and no sum of others'.
///
/// A run that is one turn as [`run_on`] reads it stays as it is, and so does one short of a turn
/// by more than `reach`. `None` for one past a turn by more.
fn closed_run(c: &scx_curve::Circle, run: Extent1d, least: f64, reach: f64) -> Option<Extent1d> {
    let off = run.length() - TAU;
    if off.abs() <= TAU * 1e-12 {
        return Some(run);
    }
    let gap = turn_between(run.min(), run.max()).abs() + TURN_ROUNDING;
    if off.abs() < least && gap < least && gap * c.radius().mm() <= reach {
        return Extent1d::new(run.min(), turned_on(run.min(), 1.0));
    }
    (off < 0.0).then_some(run)
}

/// A run of two pieces of a circle: [`closed_run`] where its ends are one vertex, and else as it
/// is, if it is no longer than a turn.
fn within_a_turn(
    c: &scx_curve::Circle,
    run: Extent1d,
    closed: bool,
    least: f64,
    reach: f64,
) -> Option<Extent1d> {
    if closed {
        return closed_run(c, run, least, reach);
    }
    (run.length() <= TAU * (1.0 + 1e-12)).then_some(run)
}

/// Two trims of one circle, `a` running into their vertex at `at` and `b` out of it to the vertex
/// at `outer`, as one.
///
/// Each trim's angle at the vertex was read off its own copy of the place, so far from the
/// origin the two differ by more than [`run_on`] allows an angle, though the vertex is one. The
/// trims run on where the turn between their ends' directions ([`turn_between`]), along the arc
/// and its rounding included, is within the rounding of copies there ([`rounding_of_copies`], of
/// the vertex and the circle's centre) and within the `zone`. The rule reads a distance, so it is
/// the same at every place, seam and frame. The circle is wider than the zone, so the gap is a
/// small angle, and each trim is longer than the gap.
///
/// `a`'s outer end stays, and so does `b`'s but where whole turns are added to it. That moves it
/// by a rounding, and a chain of joins can add those up, so the end returned is held to its own
/// vertex, which no join moves: within the rounding of copies there and the zone, or the two
/// trims stay apart. Where the outer ends are one vertex (`closed`) the run is one whole turn
/// ([`closed_run`], row PF9750), within the same limit read there. The limits are this rule's alone: where [`run_on`] takes the two, it is not
/// asked.
fn trims_run_on(
    c: &scx_curve::Circle,
    a: Extent1d,
    b: Extent1d,
    [at, outer]: [Point3; 2],
    closed: bool,
    zone: Length,
) -> Option<Extent1d> {
    let reach = |p: Point3| {
        rounding_of_copies(size_of(&[p, c.frame().origin()]))
            .mm()
            .min(zone.mm())
    };
    let r = c.radius();
    let gap = turn_between(a.max(), b.min()).abs() + TURN_ROUNDING;
    if r <= zone || gap * r.mm() > reach(at) || gap >= a.length() || gap >= b.length() {
        return None;
    }
    let turns = ((a.max() - b.min()) / TAU).round();
    let run = Extent1d::new(a.min(), turned_on(b.max(), turns))?;
    let run = within_a_turn(c, run, closed, a.length().min(b.length()), reach(outer))?;
    let kept = run.max() == b.max() || c.point(run.max()).distance(outer) <= reach(outer);
    kept.then_some(run)
}

/// The faces that the edge with the fins `keep` bounds, each with whether it runs forward there,
/// where the edge with the fins `gone` bounds the same ones the same way, read [`backwards`] if
/// `turned`.
pub(crate) fn same_sides(
    keep: impl Iterator<Item = Fin>,
    gone: impl Iterator<Item = Fin>,
    turned: bool,
) -> Option<Vec<(FaceId, bool)>> {
    let mut kept: Vec<_> = keep.map(|f| (f.face, f.sense == Sense::Forward)).collect();
    let mut other: Vec<_> = gone
        .map(|f| (f.face, (f.sense == Sense::Forward) != turned))
        .collect();
    kept.sort();
    other.sort();
    (!kept.is_empty() && kept == other).then_some(kept)
}

/// The faces of `sides` where they are two planes that cross, and so have one line in common: a
/// point and the normal of each.
fn planes_cross(m: &Imprint, sides: &[(FaceId, bool)]) -> Option<[(Point3, Vec3); 2]> {
    let &[(a, _), (b, _)] = sides else {
        return None;
    };
    let plane = |f| match m.draft.face(f)?.surface() {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec())),
        _ => None,
    };
    let [p, q] = [plane(a)?, plane(b)?];
    p.1.cross(q.1).normalized()?;
    Some([p, q])
}

/// How `e0` and `e1` become one at `v`, if they run on there.
///
/// Which way an edge is stored says nothing about the solid: a section line runs along the
/// cross product of its planes' normals, which a mirror turns over against the operands' own
/// edges. So where both run into `v`, or both out of it, the edge that goes is read
/// [`backwards`] (PF904), its ends swapped and its fins' senses turned, and then tested as
/// any other; the edge kept is never turned, so its uses' senses stand. Two pieces that fold
/// back on each other have opposite directions once one is turned, and stay apart.
fn join_plan(ops: Operands<'_>, m: &Imprint, v: VertexId, e0: EdgeId, e1: EdgeId) -> Option<Join> {
    let (keep, gone) = (m.draft.edge(e0.min(e1))?, m.draft.edge(e0.max(e1))?);
    let closed = |e: [VertexId; 2]| e[0] == e[1];
    if closed(keep.ends()) || closed(gone.ends()) {
        return None;
    }
    let runs_in = keep.ends()[1] == v;
    let turned = runs_in == (gone.ends()[1] == v);
    let (
        Some(EdgeShape::Curve {
            curve: ck,
            interval: ik,
        }),
        Some(EdgeShape::Curve {
            curve: cg,
            interval: ig,
        }),
    ) = (keep.shape(), gone.shape())
    else {
        return None;
    };
    let (back, gone_ends);
    let (cg, ig) = if turned {
        back = backwards(cg, *ig)?;
        gone_ends = [gone.ends()[1], gone.ends()[0]];
        (&back.0, &back.1)
    } else {
        gone_ends = gone.ends();
        (cg, ig)
    };
    let fa = same_sides(keep.fins(), gone.fins(), turned)?;
    // `first` runs into `v`, `second` out of it.
    let (first, second) = if runs_in { (keep, gone) } else { (gone, keep) };
    let ((c0, i0), (c1, i1), ends) = if runs_in {
        ((ck, ik), (cg, ig), [keep.ends()[0], gone_ends[1]])
    } else {
        ((cg, ig), (ck, ik), [gone_ends[0], keep.ends()[1]])
    };
    // A vertex in a pole zone of a face the edges bound stays (BO33b): it is the end a use
    // passing that near the pole needs, the joined edge would pass the pole without one.
    let at = m.draft.vertex(v)?.point();
    let zone = ops.a.resolution().zone().mm()
        + ops.coincidence(recorded(first.accuracy()), recorded(second.accuracy()));
    let beside = fa.iter().any(|&(f, _)| {
        m.draft
            .face(f)
            .is_some_and(|g| poles(g.surface()).iter().any(|p| p.distance(at) <= zone))
    });
    if beside {
        return None;
    }
    // The larger of what the pieces claim ([`joined_accuracy`]), and how far the joined curve may
    // lie from the piece it was not taken from: a bound, zero only where the two are one curve to
    // the bit. No allowance for rounding is taken off it: a short piece's line carried on is off by
    // its slope times the whole joined length (row PF8466).
    let accuracy;
    let mut by = 0.0;
    let one_curve = !turned
        && c0 == c1
        && Recorded::larger_covers(
            first.accuracy(),
            second.accuracy(),
            ops.a.resolution().zone(),
        );
    let (curve, interval) = if c0 == c1 {
        accuracy = joined_accuracy(first.accuracy(), second.accuracy());
        (
            c0.clone(),
            run_on(c0, *i0, *i1, 0.0).or_else(|| match c0 {
                Curve::Circle(c) => {
                    let outer = m.draft.vertex(ends[1])?.point();
                    let zone = ops.a.resolution().zone();
                    trims_run_on(c, *i0, *i1, [at, outer], ends[0] == ends[1], zone)
                }
                _ => None,
            })?,
        )
    } else if let (Curve::Circle(k0), Curve::Circle(k1)) = (c0, c1) {
        // One circle written in two frames (a profile's two arcs, each turned or cut with
        // its own start; MR1r): the second's interval read in the first's frame runs on.
        let reach = ops.coincidence(recorded(first.accuracy()), recorded(second.accuracy()));
        let i;
        (i, accuracy) = circles_run_on(
            (k0, *i0, first.accuracy()),
            (k1, *i1, second.accuracy()),
            (m.draft.vertex(ends[1])?.point(), ends[0] == ends[1]),
            reach,
            rounding_of_copies(ops.size()).mm(),
        )?;
        by = arc_gap(k1, *i1, k0);
        (c0.clone(), i)
    } else if let (Curve::Line(l0), Curve::Line(l1)) = (c0, c1) {
        // One line within the edges' coincidence: every end of both pieces lies that near
        // the kept line, so the absorbed piece runs along it nowhere farther (a near-coplanar
        // front merged across its jog, §14.42). The joined edge claims the larger of the two
        // pieces' accuracies ([`joined_accuracy`]; PF1179: a joined top's run, one piece on the
        // plane, the other recorded its gap off it) and the distance between the lines, which
        // is in neither (row PF8402).
        let reach = ops.coincidence(recorded(first.accuracy()), recorded(second.accuracy()));
        // Which edge keeps its name says nothing about which line is the better one: a short
        // piece's carried on over the whole joined length is off by its slope times that length.
        // Where the faces are two planes that cross, they have one line in common and both pieces
        // are of it, so the line that stands nearer to both planes over the joined length is
        // taken, whichever edge is kept (row PF11094); the kept edge's own at a tie, and wherever
        // a face is curved ([`joined_line`]).
        //
        // perf: PF11094: a second reading of four points, two ends and four heights over a plane a
        // join.
        let outer = [
            m.draft.vertex(ends[0])?.point(),
            m.draft.vertex(ends[1])?.point(),
        ];
        let (line, i, first_kept) = joined_line(
            [(l0, *i0), (l1, *i1)],
            outer,
            runs_in,
            planes_cross(m, &fa),
            reach,
        )?;
        accuracy = joined_accuracy(first.accuracy(), second.accuracy());
        let (gone, over) = if first_kept { (l1, i1) } else { (l0, i0) };
        by = line_gap(gone, *over, &line);
        (Curve::Line(line), i)
    } else {
        return None;
    };
    let mut faces: Vec<FaceId> = fa.into_iter().map(|f| f.0).collect();
    faces.dedup();
    // A length stated is one of both pieces. A pair that states none lies within the resolution,
    // and its joined curve is held to that where it is not the curve of both.
    let zone = ops.a.resolution().zone();
    let moved = Length::from_mm(by);
    let accuracy = match accuracy {
        Some(r) if r.stated().is_some() => Some(m.draft.joined_record(
            r,
            [keep.id(), gone.id()],
            &faces,
            moved,
            (zone, m.proofs),
        )?),
        r if by == 0.0 => r,
        r => m
            .draft
            .joined_unstated(r, (&curve, &interval), &faces, moved, zone)?,
    };
    Some(Join {
        keep: keep.id(),
        gone: gone.id(),
        curve,
        interval,
        ends,
        faces,
        accuracy,
        turned,
        one_curve,
    })
}

/// The two pieces of circle `a` (running into their vertex) and `b` (out of it) as one piece of
/// `a`'s circle, where they are one circle within `reach` ([`one_circle`]) and the gap between their
/// ends at that vertex, along the arc, is within `reach` too, its rounding ([`FRAMES_ROUNDING`])
/// included: its interval, and what the joined edge claims.
///
/// Each outer end stays where its own piece has it, and the end returned is held to its vertex,
/// `outer`; where it can't be stored that near, the pieces stay apart. The gap at the shared vertex, up to `reach`
/// along the arc, is not added to the far end, where the gaps of a chain would add up. Where the
/// outer ends are one vertex (`closed`) the run is one whole turn ([`closed_run`], row PF9750).
///
/// Pieces of one record join with it. Pieces of two records join only where the joined edge can
/// claim both (PF6511: a foot round's rail kept a vertex under Sample wherever its pieces owed
/// different proofs):
/// - the two circles are the same but for `rounding`, so the second piece's length, stated about
///   its own circle, holds about the first's but for that rounding, which [`join_plan`] adds;
/// - the joined record owes a proof ([`Basis::owes`]), so it claims no bound: the larger length
///   and one of the proofs owed ([`joined_accuracy`]), the same whichever piece comes first. Two
///   records that owe none, a certificate beside a measured length or another certificate, stay
///   two edges: a certificate is of its own piece, and says nothing of the other.
fn circles_run_on(
    (a, ia, ra): (&scx_curve::Circle, Extent1d, Option<&Recorded>),
    (b, ib, rb): (&scx_curve::Circle, Extent1d, Option<&Recorded>),
    (outer, closed): (Point3, bool),
    reach: f64,
    rounding: f64,
) -> Option<(Extent1d, Option<Arc<Recorded>>)> {
    let at = one_circle(a, b, reach)?;
    let accuracy = joined_accuracy(ra, rb);
    if ra != rb {
        let owes = accuracy.as_ref().is_some_and(|r| r.basis.owes().is_some());
        if !owes || arc_gap(b, ib, a) > rounding {
            return None;
        }
    }
    // Both ends of `b` are read on `a` as directions, from `b`'s own angles. The gap at the shared
    // vertex is a length along the arc, with what its reading can be off by: an angle allowed at
    // every radius joined ends 1.8e-5 apart on a circle 2 km in radius.
    let gap = turn_to([ia.max(), 0.0], [ib.min(), at]);
    if (gap.abs() + FRAMES_ROUNDING) * a.radius().mm() > reach {
        return None;
    }
    let near = ia.max() + (gap + ib.length());
    let off = turn_to([near, 0.0], [ib.max(), at]);
    let end = if off.abs() <= 2.0 * TURN_ROUNDING {
        near
    } else {
        near + off
    };
    let run = Extent1d::new(ia.min(), end)?;
    let run = within_a_turn(a, run, closed, ia.length().min(ib.length()), reach)?;
    // The end as it is stored, rounded and closed: no farther from its vertex than the reach, or
    // than `b`'s own end was.
    let own = b.point(ib.max()).distance(outer);
    if a.point(run.max()).distance(outer) > reach.max(own) {
        return None;
    }
    Some((run, accuracy))
}

/// The larger of the accuracies two pieces of one curve claim, Sampled where either is
/// ([`Basis::join`]); `None` only where neither has a record. Beside a piece that states none it
/// is a claim of the other alone: [`join_plan`] raises it to what is true of both
/// ([`Draft::joined_record`](scx_brep::Draft::joined_record)).
fn joined_accuracy(a: Option<&Recorded>, b: Option<&Recorded>) -> Option<Arc<Recorded>> {
    match (a, b) {
        (None, None) => None,
        (Some(r), None) | (None, Some(r)) => Some(Arc::new(*r)),
        (Some(p), Some(q)) => {
            let (wide, narrow) = if p.acc.length().mm() >= q.acc.length().mm() {
                (p, q)
            } else {
                (q, p)
            };
            Some(Arc::new(Recorded {
                acc: wide.acc,
                basis: wide.basis.join(narrow.basis),
            }))
        }
    }
}

/// Joins `j` at `v`, which `stays` where other edges end there ([`passing_seam`]), or leaves both edges
/// (`false`) when a face has no exact pcurve for
/// the joined curve (BO24: two pieces of a traced section, each with its own pcurve, can
/// join into a curve neither the closed forms nor the fitter take). It leaves them too, before
/// touching either, when the joined curve turns round a face's surface further than a
/// body's edge may ([`turns_past_check`]: a thread's crest, cut by the rod's seam once a
/// turn, would run on across it). The pieces keep their pcurves then.
fn apply_join(
    m: &mut Imprint,
    (v, stays): (VertexId, bool),
    j: &Join,
    doc: Document,
    uses: &mut BTreeMap<FaceId, KeptUses>,
) -> Result<bool, BooleanError> {
    let faces = j.faces.clone();
    for &f in &faces {
        let view = m.draft.face(f).ok_or_else(defect)?;
        if turns_past_check(view.surface(), &j.curve, j.interval, doc.resolution()) {
            return Ok(false);
        }
    }
    // Seeded from the faces as they stand, before the kept edge takes the joined curve.
    for &f in &faces {
        if let Entry::Vacant(e) = uses.entry(f) {
            let kept = m.draft.kept_uses_under(f, &doc, m.proofs);
            let kept = kept.ok_or_else(defect)?;
            e.insert(kept);
        }
    }
    let (shape, ends, accuracy) = {
        let g = m.draft.edge_mut(j.keep).ok_or_else(defect)?;
        let old = (g.shape.clone(), g.ends, g.accuracy.clone());
        g.shape = EdgeShape::Curve {
            curve: j.curve.clone(),
            interval: j.interval,
        };
        g.ends = j.ends;
        g.accuracy.clone_from(&j.accuracy);
        old
    };
    let mut written = Vec::with_capacity(faces.len());
    let mut taken = Vec::with_capacity(faces.len());
    for &f in &faces {
        let view = m.draft.face(f).ok_or_else(defect)?;
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .filter(|u| u.edge != j.gone)
                    .map(|u| (u.edge, u.sense))
                    .collect()
            })
            .collect();
        let kept = uses.get_mut(&f).ok_or_else(defect)?;
        let pieces = kept.take(j.keep);
        // A face whose pcurves the exact writer does not have for every use (a NURBS dome an
        // affine map made of a sphere: its seam an ellipse, its pcurves the map's angle lines)
        // keeps the two pieces' pcurves run on, where they are one pcurve (PF4492): decided
        // from the face's uses, before the face is written.
        if !j.turned {
            m.draft.kept_run_on(
                view.surface(),
                kept,
                &pieces,
                j.keep,
                j.gone,
                j.one_curve,
                (&doc, m.proofs),
            );
        }
        taken.push((f, pieces));
        match m.draft.exact_loops_kept(view.surface(), &loops, &doc, kept) {
            Ok(w) => written.push(w),
            Err(e) if e.kind() == ErrorKind::Unsupported => {
                let g = m.draft.edge_mut(j.keep).ok_or_else(defect)?;
                g.shape = shape;
                g.ends = ends;
                g.accuracy = accuracy;
                // The edge's uses are the piece's again: a joined top's may have no exact
                // pcurve to resolve them from.
                for (f, was) in taken {
                    if let Some(k) = uses.get_mut(&f) {
                        k.put_back(was);
                    }
                }
                return Ok(false);
            }
            Err(e) => return Err(loops_error(&e, Side::A.operand(), f)),
        }
    }
    for (&f, w) in faces.iter().zip(&mut written) {
        // the joined edge's uses owe what those of both its pieces did (row PF8524)
        let was = m.draft.face(f).ok_or_else(defect)?.record();
        let uses = was.loops.iter().flat_map(|l| &l.uses);
        let was: Vec<_> = uses
            .filter_map(|u| {
                let (edge, sense) = match (u.edge == j.gone, j.turned) {
                    (true, true) => (j.keep, u.sense.reversed()),
                    (true, false) => (j.keep, u.sense),
                    (false, _) => (u.edge, u.sense),
                };
                Some((edge, sense, u.bound.clone()?))
            })
            .collect();
        carry_debts(&was, w);
    }
    m.draft.merge_edge(j.gone, j.keep).ok_or_else(defect)?;
    for (f, w) in faces.into_iter().zip(written) {
        m.draft
            .edit_face(f, |r| {
                for (lp, w) in r.loops.iter_mut().zip(w) {
                    lp.uses.retain(|u| u.edge != j.gone);
                    for (u, w) in lp.uses.iter_mut().zip(w.uses) {
                        u.geom = w.geom;
                        u.bound = w.bound;
                    }
                }
            })
            .ok_or_else(defect)?;
    }
    if !stays {
        m.draft.remove_vertex(v);
    }
    Ok(true)
}

/// Gives each connected set of kept faces its region and shells. Faces are connected across an edge
/// of two fins only: parts of the result that share no more than a line or a point are solids of
/// their own, whichever operand's line it is (a trough that touches the floor, row `PF10000`).
fn shells(
    ops: Operands<'_>,
    m: &mut Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    absorbed: &Absorbed,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let live: Vec<FaceId> = kept
        .keys()
        .copied()
        .filter(|f| m.draft.face(*f).is_some())
        .collect();
    let mut set = Joins::new(live.iter().copied());
    for e in m.draft.edges() {
        let fins: Vec<_> = e.fins().collect();
        if let [f, g] = fins.as_slice() {
            set.join(f.face, g.face);
        }
    }
    let comps = set.groups();
    let mut claimed: BTreeSet<ShellId> = BTreeSet::new();
    // Each set's material shell and void shell.
    let mut pairs: Vec<(ShellId, ShellId)> = Vec::new();
    for faces in &comps {
        let reuse = faces
            .iter()
            .find(|f| kept.get(f).is_some_and(|k| k.side == Side::A))
            .and_then(|&f| {
                let k = kept.get(&f)?;
                let sides = m.draft.face(f)?.record().sides;
                let (mat, void) = if k.back {
                    (sides[1], sides[0])
                } else {
                    (sides[0], sides[1])
                };
                let solid = |s: ShellId| {
                    m.draft
                        .shell(s)
                        .and_then(scx_brep::Shell::region)
                        .map(scx_brep::Region::is_solid)
                };
                let ok = mat != void
                    && !claimed.contains(&mat)
                    && !claimed.contains(&void)
                    && solid(mat) == Some(true)
                    && solid(void) == Some(false);
                ok.then_some((mat, void))
            });
        let (mat, void) = if let Some(p) = reuse {
            p
        } else {
            let r = m.draft.add_region(true).map_err(|_| defect())?;
            let mat = m
                .draft
                .add_shell(ShellRecord::new(r))
                .map_err(|_| defect())?;
            let void = m
                .draft
                .add_shell(ShellRecord::new(RegionId::OUTSIDE))
                .map_err(|_| defect())?;
            (mat, void)
        };
        claimed.insert(mat);
        claimed.insert(void);
        pairs.push((mat, void));
        for &f in faces {
            let back = kept.get(&f).is_some_and(|k| k.back);
            let want = if back { [void, mat] } else { [mat, void] };
            if m.draft.face(f).is_some_and(|v| v.record().sides != want) {
                m.draft.face_mut(f).ok_or_else(defect)?.sides = want;
            }
        }
    }
    // Every void starts in the outside, and [`pinch::nest`] finds which of several is a cavity's.
    // A shell reused from `a` may have been a cavity's while the set it now bounds is a lump's: a
    // piece cut out of `a` beside its cavity keeps faces of the cavity and none of `a`'s outside
    // (PF940).
    for &(_, void) in &pairs {
        let record = m.draft.shell(void).ok_or_else(defect)?.record();
        if record.region != RegionId::OUTSIDE {
            m.draft.shell_mut(void).ok_or_else(defect)?.region = RegionId::OUTSIDE;
        }
    }
    let moved = pinch::link(&mut m.draft, &mut claimed)?;
    unused(m, &claimed);
    if pairs.len() > 1 {
        let to = |s: ShellId| moved.get(&s).copied().unwrap_or(s);
        let mirrored: Vec<(ShellId, ShellId)> = pairs
            .iter()
            .copied()
            .filter(|(mat, void)| !moved.contains_key(mat) && !moved.contains_key(void))
            .filter(|(mat, void)| !moved.values().any(|r| r == mat || r == void))
            .collect();
        let mut all: Vec<ShellId> = pairs.iter().flat_map(|&(a, b)| [to(a), to(b)]).collect();
        all.sort_unstable();
        all.dedup();
        // `pairs` is in `comps`' order: each set beside its shells.
        let whole: Vec<Option<Sign>> = pairs
            .iter()
            .zip(&comps)
            .map(|(_, faces)| whole_shell(ops, m, kept, absorbed, faces))
            .collect();
        let mut known: BTreeMap<ShellId, Sign> = BTreeMap::new();
        // A shell is made of the sets of the pairs it holds (one when no link joined it).
        // Signed volume adds over closed sets, so where every set is an operand shell whole
        // and all are of one sign, the shell has it (a void shell the opposite). Anything
        // else is measured.
        let mut joined: BTreeMap<ShellId, Vec<Option<Sign>>> = BTreeMap::new();
        let mut voids: BTreeMap<ShellId, Vec<Option<Sign>>> = BTreeMap::new();
        for (&(mat, void), &s) in pairs.iter().zip(&whole) {
            joined.entry(to(mat)).or_default().push(s);
            voids.entry(to(void)).or_default().push(s);
        }
        let all_of = |v: &[Option<Sign>]| match v.first().copied().flatten() {
            Some(first) if v.iter().all(|&s| s == Some(first)) => Some(first),
            _ => None,
        };
        for (root, v) in &joined {
            if let Some(s) = all_of(v) {
                known.insert(*root, s);
            }
        }
        for (root, v) in &voids {
            if let Some(s) = all_of(v) {
                known.insert(*root, flip(s));
            }
        }
        let under = (doc, m.proofs);
        pinch::nest(&mut m.draft, &all, &mirrored, &known, under, budget, stop)?;
        unused(m, &claimed);
    }
    Ok(())
}

/// The sign of the volume a set of kept faces bounds from its material side, where the set
/// is one operand shell whole: each face with all the pieces of its operand face (a piece
/// merged away is in its survivor, which took nothing of another face), all of one operand,
/// all the shell's faces, each once (no sheet), its material on one side of that
/// shell. Its surface is the operand shell's, so its sign is the operand's: a shell of
/// the outside is negative, the one shell of a region positive (a valid operand's, as
/// classification already trusts). `None` where that does not settle it (a region with a
/// cavity), and nesting measures the sign (§14.42).
fn whole_shell(
    ops: Operands<'_>,
    m: &Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    absorbed: &Absorbed,
    faces: &[FaceId],
) -> Option<Sign> {
    let first = kept.get(faces.first()?)?;
    let body = ops.of(first.side);
    // The operand side the draft's material is on: the back where the face is kept with
    // its material behind it.
    let at = |k: &Kept| {
        if k.back {
            FaceSide::Back
        } else {
            FaceSide::Front
        }
    };
    let shell = body.face(first.of)?.shell(at(first));
    let set: BTreeSet<FaceId> = faces.iter().copied().collect();
    // A piece merged away is covered by its survivor.
    let live = |p: FaceId| absorbed.get(&p).map_or(p, |&(s, _, _)| s);
    let mut ofs = BTreeSet::new();
    let mut covered = BTreeSet::new();
    for f in faces {
        let k = kept.get(f)?;
        // Every piece of its operand face is in the set (a face cut by a contact edge still
        // covers its surface).
        let all = m.pieces.get(&(k.side, k.of))?;
        if k.side != first.side
            || !all.iter().all(|&p| set.contains(&live(p)))
            || body.face(k.of)?.shell(at(k)).id() != shell.id()
        {
            return None;
        }
        if ofs.insert(k.of) {
            covered.extend(all.iter().map(|&p| live(p)));
        }
    }
    // Nothing of another operand face was merged into the set.
    if absorbed
        .values()
        .any(|&(s, side, of)| set.contains(&s) && (side != first.side || !ofs.contains(&of)))
    {
        return None;
    }
    let mut sides = 0;
    for (f, _) in shell.faces() {
        sides += 1;
        if !ofs.contains(&f.id()) {
            return None;
        }
    }
    if sides != ofs.len() || covered.len() != faces.len() {
        return None;
    }
    let region = shell.region();
    if region.is_outside() {
        Some(Sign::Negative)
    } else if region.shells().count() == 1 {
        Some(Sign::Positive)
    } else {
        None
    }
}

/// The opposite sign.
const fn flip(s: Sign) -> Sign {
    match s {
        Sign::Positive => Sign::Negative,
        Sign::Negative => Sign::Positive,
        Sign::Zero => Sign::Zero,
    }
}

/// Removes the shells no face bounds, and the regions no shell bounds.
pub(crate) fn unused(m: &mut Imprint, claimed: &BTreeSet<ShellId>) {
    let gone: Vec<ShellId> = m
        .draft
        .shells()
        .filter(|s| {
            !claimed.contains(&s.id())
                && s.record().wires.is_empty()
                && s.record().lone_vertices.is_empty()
        })
        .map(scx_brep::Shell::id)
        .collect();
    for s in gone {
        m.draft.remove_shell(s);
    }
    let used: BTreeSet<RegionId> = m.draft.shells().map(|s| s.record().region).collect();
    let gone: Vec<RegionId> = m
        .draft
        .regions()
        .map(scx_brep::Region::id)
        .filter(|r| *r != RegionId::OUTSIDE && !used.contains(r))
        .collect();
    for r in gone {
        m.draft.remove_region(r);
    }
}

#[cfg(test)]
#[path = "passing_seam_tests.rs"]
mod passing_seam_tests;

#[cfg(test)]
mod unanswered_tests {
    use super::{Budget, Stop, defect, unanswered};
    use crate::error::BooleanError;

    /// The stop comes first, then the spent budget, and only a search neither ended is a defect.
    #[test]
    fn a_search_without_an_answer_is_a_defect_only_past_the_stop_and_the_budget() {
        let (clear, set) = (Stop::new(), Stop::new());
        set.set();
        let mut spent = Budget::new(3);
        assert!(spent.charge(4).is_err());
        let mut whole = Budget::new(3);
        assert!(whole.charge(3).is_ok());
        assert_eq!(unanswered(&mut whole, &clear), defect());
        assert_eq!(
            unanswered(&mut spent, &clear),
            BooleanError::Exhausted { limit: 3 }
        );
        assert_eq!(unanswered(&mut spent, &set), BooleanError::Cancelled);
        assert_eq!(unanswered(&mut whole, &set), BooleanError::Cancelled);
    }
}

#[cfg(test)]
mod goes_round_tests {
    use super::{BTreeMap, BTreeSet, POLL, goes_round};
    use crate::error::BooleanError;
    use scx_brep::{EdgeId, FaceId};
    use scx_num::budget::Budget;
    use scx_num::domain::ParamDomain;
    use scx_num::extent1d::Extent1d;
    use scx_num::vector2d::Point2;

    /// An edge between two pieces, by number, and how many periods along `u` and `v` its use on
    /// the second lies from its use on the first.
    type Between = (u32, u32, [f64; 2]);

    /// The caller's poll: heard `left` times, then a stop.
    fn stop_after(left: &mut usize) -> impl FnMut() -> Result<(), BooleanError> + '_ {
        move || {
            *left = left.checked_sub(1).ok_or(BooleanError::Cancelled)?;
            Ok(())
        }
    }

    fn asked(
        edges: &[Between],
        budget: &mut Budget,
        polls: &mut usize,
    ) -> Result<bool, BooleanError> {
        let round = |period| ParamDomain::periodic(period, 0.0).unwrap();
        let uses: BTreeMap<_, _> = (0..)
            .zip(edges)
            .map(|(e, &(f, g, [u, v]))| {
                let (p, q) = (Point2::new(0.25, 0.5), Point2::new(0.25 + u, 0.5 + 2.0 * v));
                let at = vec![
                    (FaceId::from_raw(f), Some(p)),
                    (FaceId::from_raw(g), Some(q)),
                ];
                (EdgeId::from_raw(e), at)
            })
            .collect();
        goes_round(
            [round(1.0), round(2.0)],
            &uses,
            budget,
            &mut stop_after(polls),
        )
    }

    /// Both directions of the surface, the pieces numbered in every order (up to four of them), the
    /// edges as given and reversed, each as given and turned about: one answer.
    fn answer(edges: &[Between]) -> bool {
        let mut got = BTreeSet::new();
        for n in 0..256_u32 {
            let name = [n & 3, (n >> 2) & 3, (n >> 4) & 3, n >> 6];
            if BTreeSet::from(name).len() < 4 {
                continue;
            }
            for way in 0..8 {
                let mut e: Vec<Between> = edges
                    .iter()
                    .map(|&(f, g, [u, v])| {
                        let (f, g) = (name[f as usize], name[g as usize]);
                        let [u, v] = if way & 1 == 0 { [u, v] } else { [v, u] };
                        if way & 2 == 0 {
                            (f, g, [u, v])
                        } else {
                            (g, f, [-u, -v])
                        }
                    })
                    .collect();
                if way & 4 != 0 {
                    e.reverse();
                }
                got.insert(asked(&e, &mut Budget::unlimited(), &mut 9).unwrap());
            }
        }
        assert_eq!(got.len(), 1, "{edges:?}: both answers");
        got.contains(&true)
    }

    #[test]
    fn pieces_in_a_row_do_not_go_round_however_they_are_written() {
        assert!(!answer(&[(0, 1, [0.0, 0.0]), (1, 2, [0.0, 0.0])]));
        assert!(!answer(&[(0, 1, [-1.0, 0.0]), (1, 2, [0.0, 0.0])]));
        assert!(!answer(&[(0, 1, [-1.0, 2.0]), (1, 2, [3.0, -1.0])]));
    }

    #[test]
    fn a_ring_goes_round_where_a_period_is_left_over() {
        // four pieces about one point, one of them written a period on
        let hole = [
            (0, 1, [1.0, 0.0]),
            (1, 2, [-1.0, 0.0]),
            (2, 3, [0.0; 2]),
            (3, 0, [0.0; 2]),
        ];
        assert!(!answer(&hole));
        assert!(answer(&[
            (0, 1, [0.0; 2]),
            (1, 2, [0.0; 2]),
            (2, 0, [1.0, 0.0])
        ]));
        // two halves of a band, and one piece with a seam of its own
        assert!(answer(&[(0, 1, [0.0; 2]), (0, 1, [1.0, 0.0])]));
        assert!(answer(&[(0, 0, [1.0, 0.0]), (0, 1, [0.0; 2])]));
    }

    #[test]
    fn a_torus_is_asked_along_both_its_parameters() {
        assert!(answer(&[(0, 1, [0.0; 2]), (0, 1, [0.0, 1.0])]));
        assert!(answer(&[(0, 1, [1.0, 0.0]), (0, 1, [0.0, 1.0])]));
        assert!(!answer(&[(0, 1, [1.0; 2]), (0, 1, [1.0; 2])]));
    }

    /// Pieces written many periods off: exact while a place can be told from its neighbour a period
    /// on, and past that a seam on doubt, whichever piece the walk starts from. In floating point the
    /// ring by `2^54` came out closed from one piece and a period on from another.
    #[test]
    fn a_far_ring_is_told_whichever_piece_is_first() {
        let two_to = |n: i32| (0..n).fold(1.0, |x: f64, _| 2.0 * x);
        for far in [3.0, 1e3, f64::from(1 << 20)] {
            assert!(answer(&[
                (0, 1, [far, 0.0]),
                (1, 2, [1.0, 0.0]),
                (2, 0, [-far, 0.0])
            ]));
            assert!(!answer(&[
                (0, 1, [far, 0.0]),
                (1, 2, [1.0, 0.0]),
                (2, 0, [-far - 1.0, 0.0])
            ]));
            assert!(!answer(&[
                (0, 1, [far, -far]),
                (1, 2, [1.0, 2.0]),
                (2, 0, [-far - 1.0, far - 2.0])
            ]));
        }
        for far in [two_to(40), two_to(50), two_to(54), 1e300, f64::INFINITY] {
            assert!(answer(&[
                (0, 1, [far, 0.0]),
                (1, 2, [1.0, 0.0]),
                (2, 0, [-far, 0.0])
            ]));
            // half a period lost in the difference is no whole number of periods
            assert!(answer(&[(0, 1, [far + 0.5, 0.0])]));
        }
    }

    #[test]
    fn a_step_that_is_no_whole_period_is_a_seam_no_move_takes_away() {
        assert!(answer(&[(0, 1, [0.5, 0.0])]));
        let ends = ParamDomain::Bounded(Extent1d::new(0.0, 1.0).unwrap());
        let tiny = ParamDomain::periodic(1e-8, 0.0).unwrap();
        let at = |f, u| (FaceId::from_raw(f), Some(Point2::new(u, 0.5)));
        let uses = BTreeMap::from([(EdgeId::from_raw(0), vec![at(0, 0.0), at(1, 1.0)])]);
        for domain in [[ends, ends], [tiny, ends]] {
            assert!(goes_round(domain, &uses, &mut Budget::new(1), &mut || Ok(())).unwrap());
        }
    }

    /// A unit an edge, the same for either answer; one short is refused, and a stop is heard first.
    #[test]
    fn the_walk_is_paid_and_polled_before_it_starts() {
        for edges in [
            [(0, 1, [0.0; 2]), (0, 1, [1.0, 0.0])],
            [(0, 1, [1.0, 0.0]), (1, 2, [0.0; 2])],
        ] {
            let mut budget = Budget::new(2);
            asked(&edges, &mut budget, &mut 1).unwrap();
            assert_eq!(budget.used(), 2);
            let short = asked(&edges, &mut Budget::new(1), &mut 1);
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{short:?}"
            );
            let stopped = asked(&edges, &mut Budget::new(1), &mut 0);
            assert!(
                matches!(stopped, Err(BooleanError::Cancelled)),
                "{stopped:?}"
            );
        }
    }

    /// Many pieces in a row, and many about one: the places agree, one link more leaves a period
    /// over, and a stop is heard however late it comes, within the one piece's edges too.
    #[test]
    fn a_large_group_is_told_and_stopped_on_the_way() {
        let n = 5 * POLL as u32;
        let place = |f: u32| f64::from(f * 7 % 11) - 5.0;
        let link = |f: u32, g: u32| (f, g, [place(g) - place(f), place(f) - place(g)]);
        let row: Vec<Between> = (0..n).map(|f| link(f, f + 1)).collect();
        let star: Vec<Between> = (1..=n).map(|g| link(0, g)).collect();
        for edges in [row, star] {
            let mut left = usize::MAX;
            let units = u64::from(n);
            assert!(!asked(&edges, &mut Budget::new(units), &mut left).unwrap());
            let polls = usize::MAX - left;
            // the first, and one in each block of the edges, the pieces and each edge from both sides
            assert_eq!(polls, 1 + (4 * n as usize + 1) / POLL);
            for heard in 0..polls {
                let stopped = asked(&edges, &mut Budget::new(units), &mut { heard });
                assert!(
                    matches!(stopped, Err(BooleanError::Cancelled)),
                    "{heard}: {stopped:?}"
                );
            }
            let short = asked(&edges, &mut Budget::new(units - 1), &mut { polls });
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{short:?}"
            );
            let mut ring = edges;
            let (f, g, [u, v]) = link(n, 1);
            ring.push((f, g, [u + 1.0, v]));
            assert!(asked(&ring, &mut Budget::unlimited(), &mut { usize::MAX }).unwrap());
        }
    }
}

#[cfg(test)]
mod loop_sense_tests {
    use super::{Kept, loop_sense};
    use crate::cells::Membership;
    use crate::geom::Side;
    use scx_brep::{Entity, FaceId, Operand};

    /// A face of the draft refused for its loop's sense is named by the operand face it is a
    /// piece of: draft face 2, a piece of `b`'s face 7, names `b`'s face 7, not `b`'s live
    /// face 2 (t2 1218zzHN).
    #[test]
    fn a_draft_face_is_named_by_its_operand_face() {
        let k = Kept {
            side: Side::B,
            of: FaceId::from_raw(7),
            back: false,
            both: None,
            cells: [Membership::NONE, Membership::B],
        };
        let e = loop_sense(k);
        assert_eq!(
            e.operand_entities(),
            vec![(Operand::from_raw(1), Entity::Face(FaceId::from_raw(7)))]
        );
    }
}

#[cfg(test)]
mod circle_join_tests {
    use super::{circles_run_on, trims_run_on};
    use scx_curve::Circle;
    use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::tol::rounding_of_copies;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::{Point3, Vec3};

    /// The pieces stay two edges.
    #[derive(Debug, PartialEq)]
    struct Apart;

    const REACH: f64 = 1e-5;
    const ROUNDING: f64 = 1e-13;

    /// Two trims of the circle of radius `r` about `centre` that meet at its angle 0: one from
    /// `start` to 0, the other from `gap` (a length along the arc) to `end`, `turns` whole turns on.
    fn met(
        centre: Point3,
        r: f64,
        [start, end]: [f64; 2],
        gap: f64,
        turns: f64,
    ) -> Option<Extent1d> {
        let frame = Frame::new(centre, Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        let turns = turns * core::f64::consts::TAU;
        trims_run_on(
            &c,
            Extent1d::new(start, 0.0).unwrap(),
            Extent1d::new(gap / r + turns, end + turns).unwrap(),
            [c.point(0.0), c.point(end + turns)],
            false,
            ZONE,
        )
    }

    const ZONE: Length = Length::from_mm(1e-5);
    /// Both a power of two, so the rounding of copies there is exact.
    const FAR: Point3 = Point3::new(1048576.0, -1048576.0, 524288.0);

    /// Row PF9599: the trims of a far circle run on up to the rounding of copies between them,
    /// along the arc, and no farther, whichever way they miss, at any radius and any whole turn.
    /// Their outer ends stay.
    #[test]
    fn far_trims_run_on_within_the_rounding_of_copies() {
        for r in [0.05, 1.0, 50.0] {
            let copies = rounding_of_copies(1048576.0 + r).mm();
            for way in [-1.0, 1.0] {
                for turns in [-1.0, 0.0, 1.0] {
                    let run = |k: f64| met(FAR, r, [-1.0, 1.0], way * k * copies, turns);
                    let i = run(0.9).unwrap();
                    assert_eq!(i.min(), -1.0);
                    assert!((i.max() - 1.0).abs() <= 4e-15, "{r} {way} {turns}: {i:?}");
                    assert_eq!(run(1.1), None, "{r} {way} {turns}");
                }
            }
        }
        // Near the origin the same gap is no rounding.
        let copies = rounding_of_copies(1048577.0).mm();
        let near = Point3::new(1000.0, -1000.0, 500.0);
        assert_eq!(met(near, 1.0, [-1.0, 1.0], 0.9 * copies, 0.0), None);
    }

    /// So far out that the rounding passes the zone, the zone is the limit; a circle no wider
    /// than it has no arc to tell the ends apart by.
    #[test]
    fn far_trims_run_on_only_within_the_zone() {
        let out = Point3::new(1e10, 0.0, 0.0);
        assert!(rounding_of_copies(1e10).mm() > 3.0 * ZONE.mm());
        assert!(met(out, 1.0, [-1.0, 1.0], 0.9e-5, 0.0).is_some());
        assert_eq!(met(out, 1.0, [-1.0, 1.0], 1.1e-5, 0.0), None);
        assert!(met(out, 1.1e-5, [-1.0, 2.0], 0.5e-5, 0.0).is_some());
        assert_eq!(met(out, 0.9e-5, [-1.0, 2.0], 0.5e-5, 0.0), None);
    }

    /// A trim no longer than the gap would go or turn round, so the vertex stays; so it does
    /// where the two together pass a whole turn.
    #[test]
    fn far_trims_shorter_than_their_gap_or_past_a_turn_stay() {
        let gap = 0.5 * rounding_of_copies(1048577.0).mm();
        for way in [-1.0, 1.0] {
            let run = |start, end| met(FAR, 1.0, [start, end], way * gap, 0.0);
            assert!(run(-2.0 * gap, 1.0).is_some());
            assert_eq!(run(-0.9 * gap, 1.0), None);
            assert!(run(-1.0, 2.5 * gap).is_some());
            assert_eq!(run(-1.0, (way + 0.9) * gap), None);
        }
        assert!(met(FAR, 1.0, [-1.0, 5.2], gap, 0.0).is_some());
        assert_eq!(met(FAR, 1.0, [-1.0, 5.5], gap, 0.0), None);
    }

    /// t2's case (review 1317C): 2^34 whole turns apart, so far out that the zone is the limit. The
    /// two inner ends are 1.17e-5 apart, past the zone, and the angles less that many times the
    /// stored `TAU` read 0.92e-5. The trims stay apart. Half as far apart they join, and the outer
    /// end keeps its direction, where that multiple would turn it by 4.2e-6.
    #[test]
    fn far_trims_many_turns_apart_are_read_by_their_directions() {
        use core::f64::consts::TAU;
        let frame = Frame::new(Point3::new(0.0, 0.0, 1e10), Vec3::Z, Vec3::X).unwrap();
        let turns = 17_179_869_184.0 * TAU;
        let run = |r: f64| {
            let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
            let b = Extent1d::new(turns.next_down(), turns + 1.0).unwrap();
            let apart = c.point(0.0).distance(c.point(b.min()));
            let ends = [c.point(0.0), c.point(b.max())];
            let run = trims_run_on(&c, Extent1d::new(-1.0, 0.0).unwrap(), b, ends, false, ZONE);
            (apart, run, c, b)
        };
        let (apart, joined, ..) = run(0.6);
        assert!(apart > 1.16e-5 && apart < 1.17e-5, "{apart:e}");
        assert_eq!(joined, None);
        let (_, joined, c, b) = run(0.3);
        let i = joined.unwrap();
        assert_eq!(i.min(), -1.0);
        assert!(c.point(i.max()).distance(c.point(b.max())) <= 1e-15);
        assert!((i.max() - 1.0).abs() > 4e-6);
    }

    /// Three trims in a chain over the angle's cut, joined from either end: the outer ends keep
    /// their directions, and neither order passes a limit the other keeps.
    #[test]
    fn a_chain_of_far_trims_joins_the_same_from_either_end() {
        use core::f64::consts::TAU;
        let frame = Frame::new(FAR, Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        let copies = rounding_of_copies(1048577.0).mm();
        let of = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        for k in [-0.9, -0.4, 0.4, 0.9, 1.1] {
            let gap = k * copies;
            // The second is read a turn on, the third two turns back.
            let trims = [
                of(4.0, 6.0),
                of(6.0 + gap - TAU, 1.0),
                of(1.0 + gap + TAU, 3.0 + TAU),
            ];
            let join = |a: Extent1d, b: Extent1d| {
                trims_run_on(&c, a, b, [c.point(a.max()), c.point(b.max())], false, ZONE)
            };
            let [p, q, s] = trims;
            let first = join(p, q).and_then(|pq| join(pq, s));
            let last = join(q, s).and_then(|qs| join(p, qs));
            for i in [first, last] {
                assert_eq!(i.is_some(), k.abs() < 1.0, "{k}");
                if let Some(i) = i {
                    assert_eq!(i.min(), 4.0);
                    assert!((i.max() - (3.0 + TAU)).abs() <= 4e-15, "{k}: {i:?}");
                }
            }
        }
    }

    /// The end a join turns on is held to its own vertex: where that stands off by more than the
    /// rounding of copies the trims stay apart. An end that is not turned is not moved.
    #[test]
    fn a_far_trims_end_turned_on_stays_at_its_vertex() {
        use core::f64::consts::TAU;
        let frame = Frame::new(FAR, Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        let copies = rounding_of_copies(1048577.0).mm();
        for (turns, off, joins) in [(TAU, 0.8, true), (TAU, 1.2, false), (0.0, 1.2, true)] {
            let outer = c.point(1.0) + Vec3::Z * (off * copies);
            let a = Extent1d::new(-1.0, 0.0).unwrap();
            let b = Extent1d::new(turns + 0.5 * copies, turns + 1.0).unwrap();
            let run = trims_run_on(&c, a, b, [c.point(0.0), outer], false, ZONE);
            assert_eq!(run.is_some(), joins, "{turns} {off}");
        }
    }

    /// Row PF9750: the last two trims of a far rim, whose outer ends are one vertex, close it: one
    /// whole turn, whether their angles pass it by the rounding of copies or fall short of it.
    /// Past the turn by more they stay apart, as they do where the ends are two vertices.
    #[test]
    fn the_last_two_trims_of_a_far_rim_are_one_turn() {
        use core::f64::consts::TAU;
        let frame = Frame::new(FAR, Vec3::Z, Vec3::X).unwrap();
        for r in [0.05, 1.0, 50.0] {
            let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
            let copies = rounding_of_copies(1048576.0 + r).mm() / r;
            let run = |over: f64, closed: bool| {
                let a = Extent1d::new(0.5, 2.0).unwrap();
                let b = Extent1d::new(2.0 + 0.5 * copies, 0.5 + TAU + over * copies).unwrap();
                let ends = [c.point(2.0), c.point(0.5)];
                trims_run_on(&c, a, b, ends, closed, ZONE)
            };
            for over in [-0.9, 0.9] {
                let i = run(over, true).unwrap();
                assert_eq!((i.min(), i.length()), (0.5, TAU), "{r} {over}");
            }
            assert_eq!(run(1.1, true), None, "{r}");
            assert_eq!(run(0.9, false), None, "{r}");
        }
    }

    /// Row PF9750, one circle written in two frames: the last two pieces close the rim within the
    /// pair's own `reach`. In a chain no piece's end moves to meet the next, so gaps just under
    /// the reach at every vertex are read each at its own, and never add up.
    #[test]
    fn pieces_of_two_frames_close_a_rim_and_keep_their_ends() {
        use core::f64::consts::{FRAC_PI_2, TAU};
        let (c, d) = (circle(0.0, false), circle(0.0, true));
        let of = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        // On `d`, a quarter turn on, the angles are a quarter less.
        let join = |a: Extent1d, b: Extent1d, closed: bool| {
            circles_run_on(
                (&c, a, None),
                (&d, of(b.min() - FRAC_PI_2, b.max() - FRAC_PI_2), None),
                (d.point(b.max() - FRAC_PI_2), closed),
                REACH,
                ROUNDING,
            )
            .map(|(i, _)| i)
        };
        // `REACH` along an arc of radius 10.
        let g = 0.9 * REACH / 10.0;
        for way in [-1.0, 1.0] {
            let gap = way * g;
            // Every piece starts `gap` past the end of the one before.
            let i = join(of(0.0, 1.0), of(1.0 + gap, 2.0), false).unwrap();
            assert!((i.max() - 2.0).abs() <= 1e-14, "{i:?}");
            let i = join(i, of(2.0 + gap, 3.0), false).unwrap();
            assert!((i.max() - 3.0).abs() <= 1e-14, "{i:?}");
            let i = join(i, of(3.0 + gap, TAU + gap), true).unwrap();
            assert_eq!((i.min(), i.max()), (0.0, TAU));
        }
        let over = of(2.0, TAU + 1.2 * REACH / 10.0);
        assert_eq!(join(of(0.0, 2.0), over, true), None);
    }

    /// t2's case (review 1318Y): the second piece is written 2^34 turns on, in a frame turned by
    /// 4.2e-6 against that, which is lost beside its angles. Its end is read where it is, and the
    /// two join either way round. With the frame turned the other way they are 8.4e-5 apart, and
    /// where the end can't be stored within the reach of its vertex they stay two.
    #[test]
    fn pieces_many_turns_apart_in_two_frames_are_read_by_their_directions() {
        use core::f64::consts::TAU;
        let turns = 17_179_869_184.0 * TAU;
        let phase = scx_num::fmath::atan2(scx_num::fmath::sin(turns), scx_num::fmath::cos(turns));
        let turned = |by: f64| {
            let x = Vec3::X * scx_num::fmath::cos(by) + Vec3::Y * scx_num::fmath::sin(by);
            let f = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
            Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap()
        };
        let of = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let join = |(a, ia): (&Circle, Extent1d), (b, ib): (&Circle, Extent1d)| {
            let outer = (b.point(ib.max()), false);
            circles_run_on((a, ia, None), (b, ib, None), outer, REACH, ROUNDING).map(|(i, _)| i)
        };
        let (c, d) = (turned(0.0), turned(-phase));
        let i = join((&c, of(-1.0, 0.0)), (&d, of(turns, turns + 1.0))).unwrap();
        assert!(i.min() == -1.0 && (i.max() - 1.0).abs() <= 1e-14, "{i:?}");
        let i = join((&d, of(turns, turns + 1.0)), (&c, of(1.0, 2.0))).unwrap();
        assert!(d.point(i.max()).distance(c.point(2.0)) <= 1e-13, "{i:?}");
        let far = turned(phase);
        assert_eq!(
            join((&c, of(-1.0, 0.0)), (&far, of(turns, turns + 1.0))),
            None
        );
        let between = of(1.0, 2.000_005);
        assert_eq!(join((&d, of(turns, turns + 1.0)), (&c, between)), None);
    }

    /// t2's case (review 1320M): the limit is a length, whatever the radius. On circles 2 and 10 km
    /// in radius, in two frames a quarter turn apart, ends a little under the reach apart join, by a
    /// gap or a lap, and ends a little over it, or 1.8e-5 apart, stay two, whichever piece runs in.
    #[test]
    fn pieces_of_a_wide_circle_join_by_a_length_not_an_angle() {
        use core::f64::consts::FRAC_PI_2;
        let of = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        for r in [10.0, 2e6, 1e7] {
            let wide = |x: Vec3| {
                let f = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
                Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap()
            };
            let (c, d) = (wide(Vec3::X), wide(Vec3::Y));
            for (gap, joins) in [
                (0.0, true),
                (0.98 * REACH, true),
                (1.02 * REACH, false),
                (1.8 * REACH, false),
            ] {
                for by in [gap, -gap] {
                    // `d`'s angles are a quarter less than `c`'s.
                    for (a, b, at) in [(&c, &d, -FRAC_PI_2), (&d, &c, FRAC_PI_2)] {
                        let ib = of(at + by / r, at + 1.0);
                        let outer = b.point(ib.max());
                        let run = circles_run_on(
                            (a, of(-1.0, 0.0), None),
                            (b, ib, None),
                            (outer, false),
                            REACH,
                            ROUNDING,
                        );
                        assert_eq!(run.is_some(), joins, "{r} {by:e}");
                        if let Some((i, _)) = run {
                            assert_eq!(i.min(), -1.0);
                            assert!(a.point(i.max()).distance(outer) <= 3e-15 * r + 1e-14);
                        }
                    }
                }
            }
        }
    }

    fn sampled(mm: f64, owed: Owed) -> Recorded {
        record(mm, Basis::Sampled { owed })
    }

    fn record(mm: f64, basis: Basis) -> Recorded {
        Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis,
        }
    }

    fn certified(mm: f64, read: u64) -> Recorded {
        record(
            mm,
            Basis::Certified(Cert {
                claim: Claim::CurveOnSurfaces,
                bound: Length::from_mm(mm),
                method: Method::Interval,
                reads: Reads::new(&[read]).unwrap(),
            }),
        )
    }

    /// The circle of radius 10 about z, centred `off` along x, its frame turned by a quarter.
    fn circle(off: f64, turned: bool) -> Circle {
        let x = if turned { Vec3::Y } else { Vec3::X };
        let f = Frame::new(Point3::new(off, 0.0, 0.0), Vec3::Z, x).unwrap();
        Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap()
    }

    /// The quarter from 0 on one circle, recorded `a`, run on through the next quarter, written
    /// in a frame turned to its own start on a circle `off` away, recorded `b`: what the joined
    /// edge records, or `Err` where they stay two edges.
    fn joined(
        a: Option<&Recorded>,
        b: Option<&Recorded>,
        off: f64,
    ) -> Result<Option<Recorded>, Apart> {
        let quarter = Extent1d::new(0.0, core::f64::consts::FRAC_PI_2).unwrap();
        let (i, r) = circles_run_on(
            (&circle(0.0, false), quarter, a),
            (&circle(off, true), quarter, b),
            (circle(off, true).point(quarter.max()), false),
            REACH,
            ROUNDING,
        )
        .ok_or(Apart)?;
        assert!(i.min() == 0.0 && (i.max() - core::f64::consts::PI).abs() <= 1e-6);
        Ok(r.map(|r| *r))
    }

    /// Two pieces sampled at different sites are one edge that owes both proofs (row PF7569) and
    /// states the larger length, the same in either order; so is a sampled piece beside an
    /// exact, a measured or a certified one. None of them claims a bound.
    #[test]
    fn pieces_that_owe_proofs_join_the_same_in_either_order() {
        let (p, q) = (
            sampled(2e-6, Owed::TraceMargin),
            sampled(3e-6, Owed::MarchCert),
        );
        for (a, b) in [(p, q), (q, p)] {
            let got = joined(Some(&a), Some(&b), 0.0).unwrap().unwrap();
            assert_eq!(got.acc, q.acc);
            let mut owed: Vec<_> = got.basis.debts().sampled().collect();
            owed.sort_unstable();
            let mut want = [Owed::TraceMargin, Owed::MarchCert];
            want.sort_unstable();
            assert_eq!(owed, want);
        }
        for other in [
            None,
            Some(record(1e-6, Basis::Measured)),
            Some(certified(1e-6, 1)),
        ] {
            let want = Ok(Some(p));
            assert_eq!(joined(Some(&p), other.as_ref(), 0.0), want, "{other:?}");
            assert_eq!(joined(other.as_ref(), Some(&p), 0.0), want, "{other:?}");
        }
    }

    /// A certificate is of its own piece: beside a measured piece of the same length, or one with
    /// a certificate of its own, the pieces stay two edges in either order. Two pieces of one
    /// record join with it.
    #[test]
    fn a_certificate_is_not_spread_over_another_piece() {
        let (c, m) = (certified(1e-6, 1), record(1e-6, Basis::Measured));
        for (a, b) in [
            (c, m),
            (m, c),
            (c, certified(1e-6, 2)),
            (certified(1e-6, 2), c),
        ] {
            assert_eq!(joined(Some(&a), Some(&b), 0.0), Err(Apart), "{a:?} {b:?}");
        }
        for r in [c, m] {
            assert_eq!(joined(Some(&r), Some(&r), 0.0), Ok(Some(r)));
        }
    }

    /// Two circles 4e-6 apart, within the coincidence of the pieces' records: the second piece
    /// is its own length off its own circle, so up to 4e-6 more off the first, which neither
    /// record states. Pieces of unequal records stay two edges in either order.
    #[test]
    fn a_displaced_circle_s_piece_is_not_joined_on_the_larger_length() {
        let (p, q) = (
            sampled(5e-6, Owed::TraceMargin),
            sampled(1e-6, Owed::MarchCert),
        );
        for (a, b) in [(p, q), (q, p)] {
            assert_eq!(joined(Some(&a), Some(&b), 4e-6), Err(Apart));
            assert!(joined(Some(&a), Some(&b), 0.0).is_ok());
        }
    }
}

#[cfg(test)]
mod corner_tests {
    use super::{Kept, Membership, Operands, Side, coincide, corners_stay};
    use crate::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, Face, FaceId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};
    use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

    const TOL: f64 = 1e-5;

    fn solid(sides: Vec<Segment>, on: &Frame, z0: f64, z1: f64) -> Brep {
        let doc = Document::default();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(z0), Length::from_mm(z1));
        extrude(&region, on, span, &doc).unwrap().body
    }

    fn lines(p: &[[f64; 2]]) -> Vec<Segment> {
        let at = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
        (0..p.len())
            .map(|i| Segment::line(at(i), at(i + 1)))
            .collect()
    }

    /// The face whose outward normal is `n` to 1e-6 and which holds `at` in its box.
    fn facing(b: &Brep, n: Vec3, at: Point3) -> Face<'_> {
        b.faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let u = f.uv_box().unwrap();
                let q = p.frame().to_local(at);
                (*p.frame().z()).cross(n).length() < 1e-6
                    && q.z.abs() < TOL
                    && (u.x_min()..=u.x_max()).contains(&q.x)
                    && (u.y_min()..=u.y_max()).contains(&q.y)
            })
            .unwrap()
    }

    /// A slab under the square `[0, 1] x [-1, 0]` and the half disc on its side `y = 0`, up to
    /// `high`: the top over the disc leans up from the diameter by `lean`, its arc in one piece
    /// or in two parted at the crown.
    fn arched(high: f64, lean: f64, parted: bool) -> Brep {
        let at = Point2::new;
        let (centre, start, end) = (at(0.5, 0.0), at(1.0, 0.0), at(0.0, 0.0));
        let mut sides = lines(&[[0.0, 0.0], [0.0, -1.0], [1.0, -1.0], [1.0, 0.0]]);
        sides.pop();
        if parted {
            let crown = at(0.5, 0.5);
            sides.push(Segment::arc(centre, start, crown, Sense::Forward));
            sides.push(Segment::arc(centre, crown, end, Sense::Forward));
        } else {
            sides.push(Segment::arc(centre, start, end, Sense::Forward));
        }
        let post = solid(sides, &Frame::WORLD, -2.0, 2.0);
        let across = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let bent = lines(&[
            [-1.5, -1.0],
            [2.0, -1.0],
            [2.0, high + 2.0 * lean],
            [0.0, high],
            [-1.5, high],
        ]);
        let bent = solid(bent, &across, -1.0, 2.0);
        let doc = Document::default();
        boolean(
            &post,
            &bent,
            BooleanOp::Intersect,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    }

    /// The answers of [`coincide`] for the square's top at `high` and the top at 0 of the block
    /// beside it, the square's body first and second.
    fn as_one(high: f64, lean: f64, parted: bool) -> [bool; 2] {
        let a = arched(high, lean, parted);
        let block = lines(&[[1.0, -1.0], [2.0, -1.0], [2.0, 0.0], [1.0, 0.0]]);
        let b = solid(block, &Frame::WORLD, -1.0, 0.0);
        let f = facing(&a, Vec3::Z, Point3::new(0.5, -0.5, high)).id();
        let g = facing(&b, Vec3::Z, Point3::new(1.5, -0.5, 0.0)).id();
        let kept = |side, of| Kept {
            side,
            of,
            back: true,
            both: None,
            cells: [Membership::default(); 2],
        };
        let ask = |a, b, of: [FaceId; 2]| {
            let ops = Operands { a, b };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let pair = [kept(Side::A, of[0]), kept(Side::B, of[1])];
            coincide(ops, pair[0], pair[1], None, &mut budget, &stop).unwrap()
        };
        [ask(&a, &b, [f, g]), ask(&b, &a, [g, f])]
    }

    /// The half disc leans up from the square's side, so where the square's top goes onto the
    /// block's, half the tolerance lower, their line goes 50 tolerances: the two tops stay two.
    /// Both vertices of the disc stand on the block's plane to half the tolerance; parting the
    /// arc at its crown, or the order, changes nothing.
    #[test]
    fn a_face_whose_vertices_alone_lie_on_the_plane_does_not_move_with_it() {
        for parted in [false, true] {
            assert_eq!(as_one(TOL / 2.0, 0.01, parted), [false; 2], "{parted}");
        }
    }

    /// The same bodies with the disc level: the whole of it lies on the block's plane.
    #[test]
    fn a_face_that_lies_on_the_plane_whole_does_not_hold_the_merge() {
        for parted in [false, true] {
            assert_eq!(as_one(TOL / 2.0, 0.0, parted), [true; 2], "{parted}");
        }
    }

    /// A wall in two pieces of one plane: the merge may take both, so the corner at the far end
    /// of the second counts for the first.
    #[test]
    fn a_corner_of_the_next_piece_of_the_wall_counts() {
        let wall = |end: &[[f64; 2]]| {
            let mut p = vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]];
            p.extend_from_slice(end);
            solid(lines(&p), &Frame::WORLD, 0.0, 1.0)
        };
        let to = Frame::new(Point3::new(0.0, -3.5e-6, 0.0), -Vec3::Y, Vec3::X).unwrap();
        let stays = |b: &Brep| {
            let f = facing(b, -Vec3::Y, Point3::new(0.5, 0.0, 0.5));
            assert!(f.uv_box().unwrap().x_max() - f.uv_box().unwrap().x_min() < 1.5);
            corners_stay(b, f, &Plane::new(to), TOL)
        };
        assert!(stays(&wall(&[[2.0, 3.0], [0.0, 3.0]])));
        // 8.5 degrees: the corner would go 2.4e-5
        assert!(!stays(&wall(&[[4.0, 0.3], [4.0, 3.0], [0.0, 3.0]])));
    }
}

/// [`edge_stays`]: the angle is held along the whole edge, both ends too (PF7546, t2 1280G).
#[cfg(test)]
mod edge_tests {
    use super::{Budget, Meet, Stop, corner_stays, edge_stays, wall_normal};
    use scx_brep::UseGeom;
    use scx_curve::{Curve, Curve2, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    use std::sync::Arc;

    const TOL: f64 = 1e-5;
    const ROUNDING: f64 = 1e-12;
    const SHIFT: f64 = 4e-6;

    fn bilinear(at: [[f64; 3]; 4]) -> Surface {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(k(), k(), Net::new(2, 2, at.to_vec()).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// `(10 s, t, (c0 + (c1 - c0) s) t)`, by `s` then `t`, or the other way round, which turns its
    /// normal round.
    fn wall([c0, c1]: [f64; 2], turned: bool) -> Surface {
        let [a, b, c, d] = [
            [0.0, 0.0, 0.0],
            [0.0, 1.0, c0],
            [10.0, 0.0, 0.0],
            [10.0, 1.0, c1],
        ];
        bilinear(if turned { [a, c, b, d] } else { [a, b, c, d] })
    }

    /// The net `z = 4e-6` the face at `z = 0` goes onto, either side up.
    fn on(turned: bool) -> Surface {
        let at = |x: f64, y: f64| [x, y, SHIFT];
        let [a, b, c, d] = [at(0.0, -5.0), at(0.0, 5.0), at(10.0, -5.0), at(10.0, 5.0)];
        bilinear(if turned { [a, c, b, d] } else { [a, b, c, d] })
    }

    /// Whether the edge at `t = 0` of `wall`, `s` its `v` where `turned`, stays on `on(net)`.
    fn stays(net: bool, wall: &Surface, turned: bool) -> bool {
        let along = if turned {
            Vec2::new(0.0, 1.0)
        } else {
            Vec2::new(1.0, 0.0)
        };
        let image = UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(Point2::new(0.0, 0.0), along).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let mut budget = Budget::new(10_000);
        let sizes = [ROUNDING, TOL];
        edge_stays(
            &on(net),
            ((wall, None), &image),
            SHIFT,
            sizes,
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
    }

    #[test]
    fn a_wall_whose_slope_changes_along_the_edge_does_not_take_a_shift() {
        // where the twisted wall meets the net at s = 0: 4e-5 from the old edge
        let met = wall([0.1, 0.9], false).point(Point2::new(0.0, 4e-5));
        assert!(met.distance(Point3::new(0.0, 4e-5, SHIFT)) < 1e-15);
        for net in [false, true] {
            for turned in [false, true] {
                let stays = |c: [f64; 2]| stays(net, &wall(c, turned), turned);
                let what = format!("{net} {turned}");
                // its slope at the middle, all along: the edge goes 8.9e-6
                assert!(stays([0.5, 0.5]), "{what}");
                assert!(!stays([0.1, 0.9]), "{what}");
                assert!(!stays([0.9, 0.1]), "{what}");
                // twisted, and steep enough at its worst end: 8.9e-6 there
                assert!(stays([0.5, 0.9]), "{what}");
                // the slope it has at an end, all along: 4e-5
                assert!(!stays([0.1, 0.1]), "{what}");
                // one that runs on in the net
                assert!(!stays([0.0, 0.0]), "{what}");
            }
        }
    }

    /// `(10 s, t, z(s, t))` of degree 2 in both, `z` by its control heights, `s` then `t`.
    fn bent(z: [[f64; 3]; 3], turned: bool) -> Surface {
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let at = |s: usize, t: usize| [5.0 * s as f64, 0.5 * t as f64, z[s][t]];
        let points = (0..9)
            .map(|i| (i / 3, i % 3))
            .map(|(i, j)| if turned { at(j, i) } else { at(i, j) })
            .collect();
        let net = NurbsSurface::new(k(), k(), Net::new(3, 3, points).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    #[test]
    fn a_curved_wall_takes_a_shift_where_it_is_steep_along_the_whole_edge() {
        for net in [false, true] {
            for turned in [false, true] {
                let what = format!("{net} {turned}");
                // slope 0.5 at the edge, more above it
                let row = [0.0, 0.25, 1.0];
                assert!(stays(net, &bent([row; 3], turned), turned), "{what}");
                // slopes 1, 0.02, 1 at s = 0, 0.5, 1: steep at both ends, not between
                let end = [0.0, 0.5, 1.0];
                let dips = bent([end, [0.0, -0.48, 1.0], end], turned);
                assert!(!stays(net, &dips, turned), "{what}");
            }
        }
    }

    /// Whether the corner of two walls at their points `at` stays; `None` where one has no normals.
    fn corner_of(on: Vec3, walls: [super::On<'_>; 2], at: [Point2; 2], by: f64) -> Option<bool> {
        let [p, q] = [0, 1].map(|i| wall_normal(&(walls[i], at[i]), [ROUNDING, TOL]));
        let (p, q) = (p?, q?);
        let stays = corner_stays(on, [&p, &q], Meet::Corner, [by, ROUNDING], TOL);
        let turned = corner_stays(on, [&q, &p], Meet::Corner, [by, ROUNDING], TOL);
        assert_eq!(stays, turned);
        Some(stays)
    }

    /// The corner at the origin of two walls through it with normals `a` and `b`, as nets.
    fn corner(on: Vec3, a: [f64; 3], b: [f64; 3], by: f64) -> bool {
        let wall = |n: [f64; 3]| {
            let n = Vec3::new(n[0], n[1], n[2]);
            let u = n.cross(Vec3::new(0.0, 0.0, 1.0));
            let v = n.cross(u);
            let at = |s: f64, t: f64| u * s + v * t;
            let c = [at(0.0, 0.0), at(0.0, 5.0), at(5.0, 0.0), at(5.0, 5.0)];
            bilinear(c.map(|p| [p.x, p.y, p.z]))
        };
        let (a, b) = (wall(a), wall(b));
        corner_of(on, [(&a, None), (&b, None)], [Point2::new(0.0, 0.0); 2], by).unwrap()
    }

    #[test]
    fn a_corner_on_a_shallow_line_of_two_steep_walls_does_not_take_a_shift() {
        for up in [1.0, -1.0] {
            let on = Vec3::new(0.0, 0.0, up);
            // z = c x + y and z = c x - y meet in (1, 0, c)
            let two = |c: f64, by: f64| {
                let (a, b) = ([c, 1.0, -1.0], [c, -1.0, -1.0]);
                let stays = corner(on, a, b, by);
                assert_eq!(stays, corner(on, b, a, by));
                stays
            };
            // 4e-5 and 8.9e-6
            assert!(!two(0.1, SHIFT));
            assert!(two(0.5, SHIFT));
            // a shift within the rounding: 1e-4 and 1e-10
            assert!(!two(1e-9, 1e-13));
            assert!(two(1e-3, 1e-13));
        }
    }

    /// A face that ends at a crease of its net, its box a few ulps past the knot, is read on its own
    /// side of the crease: run on by its own plane there, whichever end the crease is at.
    #[test]
    fn a_wall_that_ends_at_a_crease_is_read_on_its_own_side() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let past = |t: f64| 4.0 * f64::EPSILON * t;
        for c in [0.1, 0.5] {
            for low in [false, true] {
                let n = Vec3::new(c, 1.0, -1.0);
                let u = n.cross(up);
                let v = n.cross(u) * 5.0;
                // the wall, the crease through the origin, and past it a wall square to the first
                let mut rows = [u * -5.0, Vec3::ZERO, n * 5.0];
                let mut box_ = [0.0, 0.5 + past(0.5)];
                if low {
                    rows.reverse();
                    box_ = [0.5 - past(0.5), 1.0];
                }
                let points = rows
                    .iter()
                    .flat_map(|&p| [p, p + v])
                    .map(|p| [p.x, p.y, p.z])
                    .collect();
                let bent = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
                let flat = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let net = Net::new(3, 2, points).unwrap();
                let a = NurbsSurface::new(bent, flat, net, None).unwrap();
                let a = Surface::Nurbs(Arc::new(a));
                let face = Extent2d::from_bounds(box_[0], 0.0, box_[1], 1.0);
                // the other wall of `a_corner_on_a_shallow_line_of_two_steep_walls...`
                let (x, y) = (Vec3::new(1.0, 0.0, c), Vec3::new(0.0, 1.0, -1.0));
                let at = |s: f64, t: f64| {
                    let p = x * s + y * t;
                    [p.x, p.y, p.z]
                };
                let b = bilinear([at(0.0, 0.0), at(0.0, 5.0), at(5.0, 0.0), at(5.0, 5.0)]);
                let at = [Point2::new(0.5, 0.0), Point2::new(0.0, 0.0)];
                let stays = corner_of(up, [(&a, face), (&b, None)], at, SHIFT);
                assert_eq!(stays, Some(c > 0.2), "{c} {low}");
            }
        }
    }

    /// A wall whose last span is a millionth of its parameters and a micron long, and slows to
    /// 1e-9 at its end: its speed there times its width is 2e-15, and it is still the wall. It
    /// leaves the flat at a slope of 0.1 where the span before it leaves at 1, and the edge goes
    /// 4.02e-5.
    #[test]
    fn a_short_last_span_that_slows_at_its_end_is_not_left_out() {
        let h = 1.0 + 1e-6;
        let rows = [
            (-1.0, 1.0001),
            (-0.5, 0.5001),
            (0.0, 0.0001),
            (0.001 - 1e-15, 1e-16),
            (0.001, 0.0),
        ];
        for turned in [false, true] {
            let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, h, h, h]).unwrap();
            let l = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |i: usize, j: usize| [rows[i].0, j as f64, rows[i].1];
            let net = if turned {
                let p = (0..10).map(|n| at(n % 5, n / 5)).collect();
                NurbsSurface::new(l, k, Net::new(2, 5, p).unwrap(), None)
            } else {
                let p = (0..10).map(|n| at(n / 2, n % 2)).collect();
                NurbsSurface::new(k, l, Net::new(5, 2, p).unwrap(), None)
            };
            let wall = Surface::Nurbs(Arc::new(net.unwrap()));
            let uv = |u: f64, v: f64| {
                if turned {
                    Point2::new(v, u)
                } else {
                    Point2::new(u, v)
                }
            };
            // where the wall meets the net: the last span, 4.02e-5 from its end
            let end = wall.point(uv(h, 0.0));
            let (mut lo, mut hi) = (1.0, h);
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if wall.point(uv(mid, 0.0)).z > SHIFT {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let moved = wall.point(uv(lo, 0.0)).distance(end);
            assert!((4.0e-5..4.1e-5).contains(&moved), "{moved}");
            let across = if turned {
                Vec2::new(1.0, 0.0)
            } else {
                Vec2::new(0.0, 1.0)
            };
            let image = UseGeom::Pcurve {
                curve: Curve2::Line(Line2::new(uv(h, 0.0), across).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let square = bilinear([
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
                [1.0, 0.0, 1.0],
            ]);
            for net in [false, true] {
                let (mut budget, stop) = (Budget::new(10_000), Stop::new());
                let sizes = [ROUNDING, TOL];
                let along = ((&wall, None), &image);
                let stays = edge_stays(&on(net), along, SHIFT, sizes, &mut budget, &stop);
                assert!(!stays.unwrap(), "{turned} {net}");
            }
            let at = [uv(h, 0.0), Point2::new(0.001, 0.0)];
            let up = Vec3::new(0.0, 0.0, 1.0);
            let stays = corner_of(up, [(&wall, None), (&square, None)], at, SHIFT);
            assert_ne!(stays, Some(true), "{turned}");
        }
    }

    /// `(x, x - 262144 x^2)` for `x = u - h` in `[-1/8, 1/8]`: it leaves the origin at a slope of 1
    /// and turns back under 1e-6, so a flat 4e-6 up never meets it.
    const TURNS_BACK: [(f64, f64); 3] = [(-0.125, -4096.125), (0.0, 4096.0), (0.125, -4095.875)];

    /// 0, 2^40 and 2^44: at the last two, numbers stand 2.4e-4 and 3.9e-3 apart.
    const FAR: [f64; 3] = [0.0, 1_099_511_627_776.0, 17_592_186_044_416.0];

    fn far_knots(h: f64) -> KnotVector {
        let (lo, hi) = (h - 0.125, h + 0.125);
        KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap()
    }

    /// However far from the origin the parameters stand, what is proved of a wall is of the whole
    /// way about its corner, though the way is less than half the step between two numbers there.
    #[test]
    fn a_wall_at_a_far_parameter_is_read_over_the_whole_way() {
        for h in FAR {
            for turned in [false, true] {
                let l = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let at = |i: usize, j: usize| [TURNS_BACK[i].0, j as f64, TURNS_BACK[i].1];
                let net = if turned {
                    let p = (0..6).map(|n| at(n % 3, n / 3)).collect();
                    NurbsSurface::new(l, far_knots(h), Net::new(2, 3, p).unwrap(), None)
                } else {
                    let p = (0..6).map(|n| at(n / 2, n % 2)).collect();
                    NurbsSurface::new(far_knots(h), l, Net::new(3, 2, p).unwrap(), None)
                };
                let wall = Surface::Nurbs(Arc::new(net.unwrap()));
                let o = if turned {
                    Point2::new(0.5, h)
                } else {
                    Point2::new(h, 0.5)
                };
                assert!(wall.point(o).distance(Point3::new(0.0, 0.5, 0.0)) < 1e-9);
                let square = bilinear([
                    [-1.0, 0.5, -1.0],
                    [-1.0, 0.5, 1.0],
                    [1.0, 0.5, -1.0],
                    [1.0, 0.5, 1.0],
                ]);
                let up = Vec3::new(0.0, 0.0, 1.0);
                let at = [o, Point2::new(0.5, 0.5)];
                // both orders in `corner_of`
                let stays = corner_of(up, [(&wall, None), (&square, None)], at, SHIFT);
                assert_ne!(stays, Some(true), "{h} {turned}");
            }
        }
    }

    /// The same of the edge two walls share, where they run on in each other.
    #[test]
    fn a_shared_edge_at_a_far_parameter_is_read_over_the_whole_way() {
        let plane = bilinear([
            [-1.0, 0.0, -1.0],
            [-1.0, 0.0, 1.0],
            [1.0, 0.0, -1.0],
            [1.0, 0.0, 1.0],
        ]);
        let wall = ((&plane, None), Point2::new(0.5, 0.5));
        let n = wall_normal(&wall, [ROUNDING, TOL]).unwrap();
        let up = Vec3::new(0.0, 0.0, 1.0);
        for h in FAR {
            for ends in [false, true] {
                let stays = |rows: [(f64, f64); 3]| {
                    let p = rows.iter().map(|&(x, z)| [x, 0.0, z]).collect();
                    let c = NurbsCurve::new(far_knots(h), p, None).unwrap();
                    let c = Curve::Nurbs(Arc::new(c));
                    let meet = Meet::Edge((&c, h, ends));
                    corner_stays(up, [&n, &n], meet, [SHIFT, ROUNDING], TOL)
                };
                assert!(!stays(TURNS_BACK), "{h} {ends}");
                let straight = [(-0.125, -0.125), (0.0, 0.0), (0.125, 0.125)];
                assert!(stays(straight), "{h} {ends}");
            }
        }
    }

    /// A wall that leaves the flat by 5e-10 crosses it: a shift of 1e-13 moves the corner, and the
    /// edge, by 2e-4, however near to a tangent join the sine looks.
    #[test]
    fn a_wall_almost_in_the_flat_does_not_take_a_rounding() {
        let square = [0.0, 1.0, 0.0];
        for up in [1.0, -1.0] {
            let n = Vec3::new(0.0, 0.0, up);
            assert!(!corner(n, [5e-10, 0.0, -1.0], square, 1e-13));
            assert!(!corner(n, square, [5e-10, 0.0, -1.0], 1e-13));
            assert!(corner(n, [1e-3, 0.0, -1.0], square, 1e-13));
        }
        for turned in [false, true] {
            let stays = |c: f64| {
                let along = if turned {
                    Vec2::new(0.0, 1.0)
                } else {
                    Vec2::new(1.0, 0.0)
                };
                let image = UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::new(Point2::new(0.0, 0.0), along).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let wall = wall([c, c], turned);
                let (mut budget, stop) = (Budget::new(10_000), Stop::new());
                let sizes = [ROUNDING, TOL];
                edge_stays(
                    &on(false),
                    ((&wall, None), &image),
                    1e-13,
                    sizes,
                    &mut budget,
                    &stop,
                )
                .unwrap()
            };
            assert!(!stays(5e-10) && stays(1e-3), "{turned}");
        }
    }
}

/// [`Touching`]: the planes beside a cylinder's face are read once and paid for.
#[cfg(test)]
mod touching_tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use crate::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

    /// The cylinder of 10 about z with `n` slots cut into its upper end, side by side: its wall
    /// meets the three planes of each, and none of them touches it.
    fn comb(n: u32) -> Brep {
        let doc = Document::default();
        let at = Point2::new;
        let solid = |sides, z0, z1| {
            let region = Region::new(sides, vec![], doc.resolution()).unwrap();
            let span = Span::new(Length::from_mm(z0), Length::from_mm(z1));
            extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
        };
        let mm = Length::from_mm;
        let mut b = cylinder(&Frame::WORLD, mm(10.0), mm(5.0), &doc)
            .unwrap()
            .body;
        for i in 0..n {
            let y = 0.25 * f64::from(i) - 5.0;
            let p = [
                at(-20.0, y),
                at(20.0, y),
                at(20.0, y + 0.125),
                at(-20.0, y + 0.125),
            ];
            let sides = (0..4)
                .map(|k| Segment::line(p[k], p[(k + 1) % 4]))
                .collect();
            let slot = solid(sides, 4.0, 6.0);
            let mut plain = PlainCx::new();
            b = boolean(&b, &slot, BooleanOp::Subtract, &mut plain.cx(&doc))
                .unwrap()
                .body;
        }
        b
    }

    fn wall(b: &Brep) -> (scx_brep::Face<'_>, &scx_surface::Cylinder) {
        b.faces()
            .find_map(|f| match f.surface() {
                Surface::Cylinder(c) => Some((f, c)),
                _ => None,
            })
            .unwrap()
    }

    fn moved(c: &scx_surface::Cylinder, by: Vec3) -> scx_surface::Cylinder {
        let f = c.frame();
        let f = Frame::new(f.origin() + by, Vec3::from(f.z()), Vec3::from(f.x())).unwrap();
        scx_surface::Cylinder::new(f, c.radius(), c.sense()).unwrap()
    }

    /// A late miss costs what is beside the face, once: the next neighbour asks for one unit.
    #[test]
    fn a_long_miss_is_paid_and_read_once() {
        let cost = |n: u32| {
            let b = comb(n);
            let ops = Operands { a: &b, b: &b };
            let (f, c) = wall(&b);
            let (mut held, stop) = (Touching::default(), Stop::new());
            let mut ask = |by: f64, grant: u64| {
                let mut budget = Budget::new(grant);
                let d = moved(c, Vec3::X * by);
                let got = held.moved(ops, (Side::A, f), [c, &d], &mut budget, &stop);
                (got, budget.used())
            };
            let (got, first) = ask(1e-6, u64::MAX);
            assert!(!got.unwrap());
            for k in 2..5 {
                let (got, next) = ask(1e-6 * f64::from(k), u64::MAX);
                assert!(!got.unwrap());
                assert_eq!(next, 1);
            }
            let mut fresh = Touching::default();
            let d = moved(c, Vec3::X * 1e-6);
            for grant in 0..first {
                fresh.0.clear();
                let mut budget = Budget::new(grant);
                let got = fresh.moved(ops, (Side::A, f), [c, &d], &mut budget, &stop);
                assert!(
                    matches!(got, Err(BooleanError::Exhausted { .. })),
                    "{grant}"
                );
            }
            stop.set();
            fresh.0.clear();
            let got = fresh.moved(ops, (Side::A, f), [c, &d], &mut Budget::unlimited(), &stop);
            assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
            first
        };
        let [a, b, c] = [5, 10, 20].map(cost);
        assert!(a > 5 * 3 && c - b == 2 * (b - a), "{a} {b} {c}");
    }

    /// The top and the side of a bar touch its round: moved off either it loses one.
    #[test]
    fn a_round_moved_off_a_wall_it_touches_is_told() {
        let doc = Document::default();
        let at = Point2::new;
        let line = Segment::line;
        let sides = vec![
            Segment::arc(at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0), Sense::Forward),
            line(at(0.0, 1.0), at(-2.0, 1.0)),
            line(at(-2.0, 1.0), at(-2.0, -2.0)),
            line(at(-2.0, -2.0), at(1.0, -2.0)),
            line(at(1.0, -2.0), at(1.0, 0.0)),
        ];
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let b = extrude(&region, &Frame::WORLD, span, &doc).unwrap().body;
        let ops = Operands { a: &b, b: &b };
        let (f, c) = wall(&b);
        let (mut held, mut budget, stop) = (Touching::default(), Budget::unlimited(), Stop::new());
        for (by, lost) in [
            (Vec3::Y * 1e-6, true),
            (Vec3::X * 1e-6, true),
            (Vec3::Z, false),
            (Vec3::ZERO, false),
        ] {
            let d = moved(c, by);
            let got = held.moved(ops, (Side::A, f), [c, &d], &mut budget, &stop);
            assert_eq!(got.unwrap(), lost, "{by:?}");
        }
    }
}
