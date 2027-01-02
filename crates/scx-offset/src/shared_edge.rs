// Written for solidcorex. Apache-2.0.
//! The thicken of a sheet with an edge of three or more faces (row `PF7243`, ruling D194: one
//! piece): a floor with a rib stitched on it, ribs that cross, webs above and below a floor.
//!
//! **Parts.** At such an edge the faces that run on smoothly into each other
//! ([`scx_bodyq::partners`], the rule the stitch faces sheets by) go through as one: the two halves
//! of the floor. Faces joined so, or across an edge of two faces, are one part. Every other face at
//! the edge begins a part of its own that stands on the edge: the rib.
//!
//! **The body.** Each part is taken out of the sheet with the sheet's ids, thickened as it would be
//! alone ([`crate::thicken`]), and joined to those before it by one union. So no material is
//! counted twice and no face is left inside.
//!
//! **Why nothing is left open** where the wall reaches the same distance `h` to both sides. The end
//! wall of a part at the edge is swept by the part's normals there, so each point of it is within
//! `h` of the edge itself. The edge lies on the part that goes through, so the nearest point `q` of
//! that part is within `h` too. Where `q` is inside a smooth stretch of that part, the line to it is
//! square to the part there: the point is in its wall. At a sharp crease or a vertex there is no one
//! normal, and this says nothing of a point whose nearest is there; nor of one whose nearest is on
//! the open rim. That uses the distance to the edge, not the tangent plane
//! there, so it holds at any lean, for a curved floor on its hollow side as on the other, and
//! for a rib that bends beside the edge. Nearer to the floor's rim than `h` the rib may stand out
//! over it, as the same parts thickened by hand and joined do.
//!
//! **The order.** The body meant is the union of the parts' solids, and each of those is fixed by the
//! sheet alone: nothing of one part is read to make another, and that union has no order. The unions
//! made are one after another, each to the tolerances of a Boolean, so two orders of the parts may
//! differ by as much as those allow. So where two pairs
//! run on through one edge, two ribs that cross, straight or at a slant, it need not be said which
//! goes through.
//!
//! **Bends** (row `PF12774`): an even number of faces at the edge of which no two run on. Neighbours
//! round the edge make bends, each one part, thickened with its mitre as two walls alone are. A ring
//! has two such pairings, and the one with the smaller sum of angles is taken ([`paired`]). The angles
//! are those between the faces' tangents at the edge, read where it starts, at its middle and where it
//! ends: that is the rule, not a sample of it, and where the three do not agree it is not clear which
//! pair. Faces that are one part already, joined past the end of the edge, are a pair
//! whatever their angle, for no other pairing gives parts that do not stand on themselves. Of two sums
//! alike within [`SMOOTH_ANGLE`] neither is taken.
//!
//! - **Heights.** Walls of different heights cut the line into several edges. Two bends each of one
//!   height are built. A bend of two unlike walls is taken apart again (`crate::uneven_bend`).
//! - **The side.** A sheet stitched from walls has faces that look every way, by the order they were
//!   given in, so a one-sided wall does not go by them. [`Thicken::Out`] is the side inside the bends,
//!   where the faces' angle is less than a half turn, and [`Thicken::In`] the other. A part whose
//!   bends open to different sides has no such side. Faces of a bend that look apart are turned over in
//!   the copy that is thickened.
//! - **What they share.** Inside, two bends only touch, along the edge: the body has an edge of four
//!   faces there. Outside and to both sides they overlap, and the union counts that once.
//!
//! **An odd number** of faces at the edge of which no two run on (row `PF7243`): three walls that
//! meet like a Y. Each stands on the edge as a rib does, a part of its own with a square end
//! ([`Ring::fan`]). Between two neighbours less than a half turn apart nothing is left open: a point
//! there within `h` of the edge lies ahead of the end of one of them, so the nearest point of that
//! wall is not on the edge and the line to it is square to the wall: the point is within `h` over it,
//! of a curved wall as of a flat one, where it does not bend tighter than `h`. Two that are
//! more than a half turn apart, and there is one such pair at most, would leave a notch between their
//! ends, so they are a bend, whose mitre fills it. Which of the two a pair is is proved over the
//! whole edge ([`scx_bodyq::opens_under_half_turn`]): a pair that passes the half turn on the way, or is
//! not proved, is not clear. So are neighbours that are one part already, as
//! where two of the walls go on higher than the third.
//!
//! **Not joined** ([`SheetWhy::Shared`], naming the edge): two pairings alike; it is not clear which
//! run on; a part comes back to an edge it goes through or begins at; a wall not the same on both
//! sides where a face runs on through or the number is odd, for the side of the rib is then the
//! caller's to say, and a natural normal is not something they see.
//!
//! The pin has no such sheet to thicken: its stitch joins two of the faces and leaves the third
//! beside them (docs/12 `three-sheets-on-one-edge-joins-two`).

use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_bodyq::{AtEdge, BodyqError, Partner, opens_under_half_turn, partners};
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Became, Cx, Done, Mm, Raise, Report, Warning, WarningKind};
use scx_brep::{
    Brep, Changes, Draft, Edge, EdgeId, EdgeShape, Entity, EntityChanges, EntityKind, Face, FaceId,
    Operand, Origin, RegionId, ShellRecord, UseGeom, Voids,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_nurbs::Approach;
use scx_surface::sweep_along::SMOOTH_ANGLE;

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported, SharedWhy, SheetWhy};
use crate::join::{Join, counted};
use crate::thicken::{Thicken, Thickened, UnevenBends, thicken_part};

/// The union's second operand.
const NEXT: Operand = Operand::from_raw(1);

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

fn sheet(why: SheetWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Sheet(why))
}

/// Polls the stop, then charges `n` units for what is walked or copied next.
pub(crate) fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    let n = u64::try_from(n).unwrap_or(u64::MAX);
    budget.charge(n).map_err(|_| OffsetError::Exhausted)
}

/// [`pay`] for a face's outline, loop by loop before the loop is read.
fn pay_face(f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    pay(1, budget, stop)?;
    for l in f.loops() {
        pay(1 + l.uses().len(), budget, stop)?;
    }
    Ok(())
}

/// `f` on what is left of `budget`, which is charged all it took, what only its report says too
/// ([`counted`]); `nested` gains that, as the scratch has it then, however `f` ends.
pub(crate) fn nested_in<K, E>(
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<Done<K>, E>,
) -> Result<Result<Done<K>, E>, OffsetError> {
    let before = budget.used();
    let made = counted(budget, cx, f, |done| Some(&done.report));
    *nested += budget.used().saturating_sub(before);
    made
}

/// Whether three or more face uses meet in the edge: not one collapsed to a point.
pub(crate) fn shared(e: &Edge<'_>) -> bool {
    e.fins().len() > 2 && matches!(e.shape(), EdgeShape::Curve { .. })
}

/// The thicken of a sheet with an edge of three or more faces (module docs), its arguments
/// passed, on the operation's `budget`; `nested` gains the work of the thickens and unions metered
/// on it, which noted their own.
pub(crate) fn thickened(
    body: &Brep,
    (how, join, uneven): (Thicken, Join, UnevenBends),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let split = parts(body, budget, cx.stop)?;
    let unsaid = match how {
        Thicken::Both { out, inside } if out == inside => None,
        // a place is on one side of one wall
        Thicken::Toward { .. } => Some(body.edges().find(shared).ok_or_else(defect)?.id()),
        _ => split.iter().find_map(|p| p.unsaid),
    };
    if let Some(edge) = unsaid {
        let why = SharedWhy::SideNotSaid;
        return Err(sheet(SheetWhy::Shared { edge, why }));
    }
    let [out, inside] = how.parts();
    let reach = out.max(inside);
    let mark = cx.scratch.owed_mark();
    let mut made: Option<Done<Thickened>> = None;
    for part in &split {
        made = Some(match made {
            None => {
                let (alone, taken) = without_others(body, part, budget, cx)?;
                let mut first = nested_in(budget, nested, cx, |cx| {
                    thicken_part(&alone, how, join, uneven, cx)
                })??;
                pay(entries(&taken) + entries(&first.changes), budget, cx.stop)?;
                first.changes = taken.then(first.changes, &first.body, |o| o);
                first
            }
            Some(so_far) => {
                // its history starts from the sheet: every id in it is the sheet's
                let alone = copied(body, part, budget, cx)?;
                let next = nested_in(budget, nested, cx, |cx| {
                    thicken_part(&alone, how, join, uneven, cx)
                })??;
                joined(so_far, next, budget, nested, cx)?
            }
        });
    }
    let mut made = made.ok_or_else(defect)?;
    say_inside(body, &split, reach, &mut made, budget, cx.stop)?;
    made.settle(cx.scratch, mark);
    Ok(made)
}

/// Warns of each of `parts` that has no face left on the body `made`: it lies inside the others' wall.
pub(crate) fn say_inside(
    body: &Brep,
    parts: &[Part],
    reach: f64,
    made: &mut Done<Thickened>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    let left = Left::of(&made.changes, budget, stop)?;
    pay(body.face_slots(), budget, stop)?;
    for part in parts {
        if part.faces.iter().all(|&f| !left.has(f))
            && let Some(&face) = part.faces.first()
        {
            made.report.warnings.push(Warning {
                entity: Entity::Face(face),
                kind: WarningKind::PartInsideWall {
                    reach: Mm::new(reach),
                },
            });
        }
    }
    Ok(())
}

/// The ids ever given of the kinds a part is taken out by.
pub(crate) fn slots(body: &Brep) -> usize {
    body.face_slots() + body.edge_slots() + body.vertex_slots()
}

/// Turns over the faces of `part` that look the other way, on the draft it is taken out in.
fn turned(draft: &mut Draft, part: &Part, cx: &Cx<'_>) -> Result<(), OffsetError> {
    if part.turned.is_empty() {
        return Ok(());
    }
    // what cannot be turned stays a bend whose faces look apart
    let apart = || {
        part.bend
            .map_or_else(defect, |faces| sheet(SheetWhy::FacingApart { faces }))
    };
    // its warning is for a caller who asked for the turn; here it only makes the part's faces agree
    draft
        .turn_over(cx.doc, &part.turned)
        .map(|_| ())
        .map_err(|_| apart())
}

/// The first part: the sheet itself without its other faces, with that edit.
pub(crate) fn without_others(
    body: &Brep,
    part: &Part,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Brep, Changes), OffsetError> {
    pay(slots(body), budget, cx.stop)?;
    let mut others = BTreeSet::new();
    for f in body.faces() {
        pay_face(f, budget, cx.stop)?;
        if !part.faces.contains(&f.id()) {
            others.insert(f.id());
        }
    }
    let mut draft = body.edit();
    draft
        .remove_faces(&others, &BTreeSet::new(), &BTreeSet::new(), Voids::Joined)
        .map_err(|_| defect())?;
    turned(&mut draft, part, cx)?;
    draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// Another part: its faces with their edges and vertices and nothing else of the sheet, each at
/// the sheet's id, so that a refusal names what the caller gave. The ids the sheet gave to others
/// stay unused, those past the part's last too. What the sheet's record says of the whole, the
/// features left out of it and its notes, is with the first part.
pub(crate) fn copied(
    body: &Brep,
    part: &Part,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Brep, OffsetError> {
    /// Leaves the ids of `kind` from `next` up to `to` unused.
    fn up_to(d: &mut Draft, kind: EntityKind, next: usize, to: usize) -> Result<(), OffsetError> {
        let count = u32::try_from(to.saturating_sub(next)).map_err(|_| defect())?;
        d.skip(kind, count).map_err(|_| defect())
    }
    pay(slots(body), budget, cx.stop)?;
    let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
    for &f in &part.faces {
        let f = body.face(f).ok_or_else(defect)?;
        pay_face(f, budget, cx.stop)?;
        edges.extend(f.uses().map(|u| u.edge().id()));
    }
    let mut draft = Draft::new();
    for &e in &edges {
        pay(1, budget, cx.stop)?;
        vertices.extend(body.edge(e).ok_or_else(defect)?.ends());
    }
    let mut next = 0;
    for &v in &vertices {
        pay(1, budget, cx.stop)?;
        let rec = body.vertex(v).ok_or_else(defect)?.record().clone();
        up_to(&mut draft, EntityKind::Vertex, next, v.index())?;
        draft.add_vertex(rec).map_err(|_| defect())?;
        next = v.index() + 1;
    }
    up_to(&mut draft, EntityKind::Vertex, next, body.vertex_slots())?;
    next = 0;
    for &e in &edges {
        pay(1, budget, cx.stop)?;
        let rec = body.edge(e).ok_or_else(defect)?.geometry().clone();
        up_to(&mut draft, EntityKind::Edge, next, e.index())?;
        draft.add_edge(rec).map_err(|_| defect())?;
        next = e.index() + 1;
    }
    up_to(&mut draft, EntityKind::Edge, next, body.edge_slots())?;
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(|_| defect())?;
    next = 0;
    for &f in &part.faces {
        let face = body.face(f).ok_or_else(defect)?;
        pay_face(face, budget, cx.stop)?;
        let mut rec = face.record().clone();
        rec.sides = [shell; 2];
        up_to(&mut draft, EntityKind::Face, next, f.index())?;
        draft.add_face(rec).map_err(|_| defect())?;
        next = f.index() + 1;
    }
    up_to(&mut draft, EntityKind::Face, next, body.face_slots())?;
    turned(&mut draft, part, cx)?;
    let (alone, _) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    Ok(alone)
}

/// A part of the sheet (module docs).
#[derive(Debug, Default)]
pub(crate) struct Part {
    pub(crate) faces: BTreeSet<FaceId>,
    /// Those that look the other way than the part does: into its bends, where it has any.
    turned: Vec<FaceId>,
    /// The first bend's two faces, the lower id first.
    bend: Option<[FaceId; 2]>,
    /// An edge at which no side of the part is said, for a wall not the same on both sides.
    unsaid: Option<EdgeId>,
}

/// A face's use of a shared edge.
#[derive(Debug, Clone, Copy)]
struct Wall {
    face: FaceId,
    sense: Sense,
}

/// An edge where no face runs on, with its walls in order round it, and the angle from each to the next
/// where the edge starts, at its middle and where it ends.
struct Ring {
    edge: EdgeId,
    walls: Vec<Wall>,
    gaps: [Vec<f64>; 3],
    /// Where the number of walls is odd, whether each is less than a half turn from the next, proved all
    /// along the edge.
    under: Vec<bool>,
}

impl Ring {
    fn new(e: &Edge<'_>, walls: Vec<Wall>) -> Option<Self> {
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            return None;
        };
        let gaps = [
            gaps(e, interval.min(), Approach::Above)?,
            gaps(e, interval.mid(), Approach::Above)?,
            gaps(e, interval.max(), Approach::Below)?,
        ];
        Some(Self {
            edge: e.id(),
            walls,
            gaps,
            under: Vec::new(),
        })
    }

    /// Proves `under` along the whole edge, on its curve, for its walls' uses `on`.
    fn read_under(
        &mut self,
        (curve, interval): (&Curve, Extent1d),
        on: &[AtEdge<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), OffsetError> {
        for (a, b) in on.iter().zip(on.iter().cycle().skip(1)) {
            match opens_under_half_turn(curve, interval, [a, b], budget, stop) {
                Ok(Some(under)) => self.under.push(under),
                Ok(None) | Err(BodyqError::Unsupported(_)) => {
                    let (edge, why) = (self.edge, SharedWhy::Unclear);
                    return Err(sheet(SheetWhy::Shared { edge, why }));
                }
                Err(e) => return Err(unread(e)),
            }
        }
        Ok(())
    }

    /// The bends round the edge ([`paired`]), the same at each of the three places.
    fn bends(&self, one: impl Fn(usize, usize) -> bool) -> Result<Vec<Bend>, SharedWhy> {
        let [start, middle, end] = &self.gaps;
        let first = paired(middle, &one)?;
        if paired(start, &one)? != first || paired(end, &one)? != first {
            return Err(SharedWhy::Unclear);
        }
        let next = self.walls.iter().cycle().skip(1);
        let pairs = self.walls.iter().zip(next);
        let gaps = start.iter().zip(middle).zip(end);
        (pairs.zip(gaps).skip(first).step_by(2))
            .map(|((&a, &b), ((s, m), e))| {
                // Which side is inside turns where the walls open past a half turn on the way.
                let less = *m < PI;
                if (*s < PI) != less || (*e < PI) != less {
                    return Err(SharedWhy::Unclear);
                }
                Ok(Bend::new(self.edge, [a, b], less))
            })
            .collect()
    }

    /// The bends round the edge where the number of walls is odd, every other wall a part by itself:
    /// neighbours more than a half turn apart, and those `one` says are one part already.
    fn fan(&self, one: impl Fn(usize, usize) -> bool) -> Result<Vec<Bend>, SharedWhy> {
        let n = self.walls.len();
        let next = self.walls.iter().cycle().skip(1);
        let pairs = self.walls.iter().zip(next).zip(&self.under);
        let mut bends = Vec::new();
        let mut taken = BTreeSet::new();
        for (i, ((&a, &b), &less)) in pairs.enumerate() {
            let j = (i + 1) % n;
            if less && !one(i, j) {
                continue;
            }
            // a wall in two bends would make one part of three walls at the edge
            if !taken.insert(i) || !taken.insert(j) {
                return Err(SharedWhy::OnItself);
            }
            bends.push(Bend::new(self.edge, [a, b], less));
        }
        Ok(bends)
    }
}

/// Two walls at an edge that are one part.
#[derive(Debug, Clone, Copy)]
struct Bend {
    edge: EdgeId,
    faces: [FaceId; 2],
    /// Whether each face's natural normal points inside the bend.
    inward: [bool; 2],
}

/// The angle from each face at the parameter `at` of `e` to the next one round it, counter-clockwise as
/// the fins run ([`Edge::uses`], an order the body is checked for), read from the edge's side `from`.
/// `None` where a face has no normal there, the edge no direction, or the angles are not one turn.
fn gaps(e: &Edge<'_>, at: f64, from: Approach) -> Option<Vec<f64>> {
    let EdgeShape::Curve { curve, .. } = e.shape() else {
        return None;
    };
    let along = curve.tangent_dir(at, from)?.as_vec();
    let mut leaves = Vec::with_capacity(e.fins().len());
    for u in e.uses() {
        let UseGeom::Pcurve { curve, .. } = u.geom() else {
            return None;
        };
        let n = u
            .face()
            .surface()
            .normal(curve.point(at), [Approach::Above; 2])?;
        leaves.push(n.as_vec().cross(along) * u.sense().sign());
    }
    let next = leaves.iter().cycle().skip(1);
    let gaps = leaves.iter().zip(next).map(|(a, b)| {
        let turn = fmath::atan2(a.cross(*b).dot(along), a.dot(*b));
        // Two that leave alike may read a hair out of their order: no turn, not a whole one.
        if turn < -SMOOTH_ANGLE {
            turn + TAU
        } else {
            turn
        }
    });
    let gaps: Vec<f64> = gaps.collect();
    ((gaps.iter().sum::<f64>() - TAU).abs() < SMOOTH_ANGLE).then_some(gaps)
}

/// Which of the two pairings of a ring of walls into neighbours is taken, `gaps` the angle from each
/// to the next and `one(i, j)` whether two are one part already: the place its first bend begins at, 0
/// or 1.
fn paired(gaps: &[f64], one: impl Fn(usize, usize) -> bool) -> Result<usize, SharedWhy> {
    let n = gaps.len();
    let mut fits = [true; 2];
    let mut joined = false;
    for i in 0..n {
        for j in i + 1..n {
            if one(i, j) {
                joined = true;
                for (first, fits) in fits.iter_mut().enumerate() {
                    *fits &= (i % 2 == first && j == i + 1) || (first == 1 && i == 0 && j == n - 1);
                }
            }
        }
    }
    match fits {
        [true, false] => return Ok(0),
        [false, true] => return Ok(1),
        _ if joined => return Err(SharedWhy::OnItself),
        _ => {}
    }
    let sum = |first: usize| gaps.iter().skip(first).step_by(2).sum::<f64>();
    let (a, b) = (sum(0), sum(1));
    if (a - b).abs() <= SMOOTH_ANGLE {
        return Err(SharedWhy::PairsAlike);
    }
    Ok(usize::from(b < a))
}

impl Bend {
    /// The bend at `edge` from the wall `a` to the next one round it, `b`, `less`
    /// than a half turn from it or more.
    fn new(edge: EdgeId, [a, b]: [Wall; 2], less: bool) -> Self {
        // Counter-clockwise from a face is the side of its use's sense times its normal. Where the
        // walls are more than a half turn apart that side is outside the bend.
        let inward = [
            (a.sense == Sense::Forward) == less,
            (b.sense == Sense::Reversed) == less,
        ];
        Self {
            edge,
            faces: [a.face, b.face],
            inward,
        }
    }
}

/// The uses of `e`, in order round it.
fn uses_at<'a>(e: &'a Edge<'_>) -> Vec<AtEdge<'a>> {
    e.uses()
        .map(|u| AtEdge {
            face: u.face().id(),
            surface: u.face().surface(),
            image: match u.geom() {
                UseGeom::Pcurve { curve, .. } => Some((curve, u.sense())),
                UseGeom::Point(_) => None,
            },
            sense: u.sense(),
        })
        .collect()
}

/// The refusal for faces at an edge that were not read.
fn unread(e: BodyqError) -> OffsetError {
    match e {
        BodyqError::Cancelled => OffsetError::Stopped,
        BodyqError::Exhausted { .. } => OffsetError::Exhausted,
        _ => defect(),
    }
}

/// The sheet's parts (module docs), each by its faces, in the order of their lowest face.
fn parts(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Vec<Part>, OffsetError> {
    pay(body.face_slots() + body.edge_slots(), budget, stop)?;
    let mut many: Vec<Edge<'_>> = Vec::new();
    // Part sets, and the sheet's pieces, which every edge joins.
    let mut of: Vec<usize> = (0..body.face_slots()).collect();
    let mut whole = of.clone();
    for e in body.edges() {
        pay(e.fins().len(), budget, stop)?;
        if shared(&e) {
            many.push(e);
        }
        let fins: Vec<usize> = e.fins().map(|f| f.face.index()).collect();
        for pair in fins.windows(2) {
            if let &[a, b] = pair {
                union_find::join(&mut whole, a, b);
                if fins.len() == 2 {
                    union_find::join(&mut of, a, b);
                }
            }
        }
    }
    let count = body
        .faces()
        .map(|f| union_find::root(&mut whole, f.id().index()))
        .collect::<BTreeSet<_>>()
        .len();
    if count != 1 {
        return Err(sheet(SheetWhy::Pieces { count }));
    }
    // One more than the edges: a part of the budget is kept for what follows.
    let each = budget.remaining() / (many.len() as u64 + 1);
    // At each edge, a face of every part that is there, once for each time it is.
    let mut there = Vec::with_capacity(many.len());
    let mut through_at = None;
    let mut rings = Vec::new();
    for e in &many {
        let refused = |why| sheet(SheetWhy::Shared { edge: e.id(), why });
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Err(defect());
        };
        pay(e.fins().len(), budget, stop)?;
        let on = uses_at(e);
        let read = partners(curve, *interval, &on, each, budget, stop);
        let read = read.map_err(unread)?;
        if read.contains(&Partner::Unclear) {
            return Err(refused(SharedWhy::Unclear));
        }
        let mut begins = Vec::new();
        let mut through = false;
        for (i, (partner, u)) in read.iter().zip(&on).enumerate() {
            if let &Partner::One(j) = partner {
                through = true;
                let other = on.get(j).ok_or_else(defect)?.face;
                union_find::join(&mut of, u.face.index(), other.index());
                if j < i {
                    continue;
                }
            }
            begins.push(u.face);
        }
        if !through {
            let walls = on.iter().map(|u| Wall {
                face: u.face,
                sense: u.sense,
            });
            // no normal there: which are neighbours is not read
            let ring = Ring::new(e, walls.collect());
            let mut ring = ring.ok_or_else(|| refused(SharedWhy::Unclear))?;
            if !on.len().is_multiple_of(2) {
                ring.read_under((curve, *interval), &on, budget, stop)?;
            }
            rings.push(ring);
            continue;
        }
        through_at = through_at.or_else(|| Some(e.id()));
        there.push((e.id(), begins));
    }
    // The faces that keep their sides to each other: those joined before any bend is.
    let mut fixed = of.clone();
    let mut bends = Vec::new();
    for ring in &rings {
        let Ring { edge, walls, .. } = ring;
        if !walls.len().is_multiple_of(2) {
            continue;
        }
        pay(3 * walls.len() * walls.len(), budget, stop)?;
        let roots: Vec<usize> = (walls.iter())
            .map(|w| union_find::root(&mut fixed, w.face.index()))
            .collect();
        let made = ring
            .bends(|i, j| roots.get(i) == roots.get(j))
            .map_err(|why| sheet(SheetWhy::Shared { edge: *edge, why }))?;
        for b in &made {
            let [i, j] = b.faces.map(FaceId::index);
            union_find::join(&mut of, i, j);
        }
        there.push((*edge, made.iter().map(|b| b.faces[0]).collect()));
        bends.extend(made);
    }
    // After those, whose bends may go on past an edge with one wall less. A bend at one odd edge may
    // join two walls of another, so they are read again until none does: each round but the last
    // makes one part of two.
    let odd: Vec<&Ring> = (rings.iter())
        .filter(|r| !r.walls.len().is_multiple_of(2))
        .collect();
    let fans = loop {
        let mut more = false;
        let mut fans = Vec::with_capacity(odd.len());
        for &ring in &odd {
            let Ring { edge, walls, .. } = ring;
            pay(3 * walls.len(), budget, stop)?;
            let roots: Vec<usize> = (walls.iter())
                .map(|w| union_find::root(&mut of, w.face.index()))
                .collect();
            let made = ring
                .fan(|i, j| roots.get(i) == roots.get(j))
                .map_err(|why| sheet(SheetWhy::Shared { edge: *edge, why }))?;
            for b in &made {
                let [i, j] = b.faces.map(FaceId::index);
                more |= union_find::root(&mut of, i) != union_find::root(&mut of, j);
                union_find::join(&mut of, i, j);
            }
            fans.push((ring, made));
        }
        if !more {
            break fans;
        }
    };
    for (ring, made) in fans {
        pay(ring.walls.len() * (1 + made.len()), budget, stop)?;
        let mut begins: Vec<FaceId> = ring.walls.iter().map(|w| w.face).collect();
        // one of a bend's two: a face both of whose sides are here is there twice
        for b in &made {
            if let Some(at) = begins.iter().position(|f| *f == b.faces[1]) {
                begins.remove(at);
            }
        }
        through_at = through_at.or(Some(ring.edge));
        there.push((ring.edge, begins));
        bends.extend(made);
    }
    // Asked once every edge is read: a pair at one edge may bring a part back to another.
    for (edge, begins) in there {
        let mut seen = BTreeSet::new();
        for f in begins {
            if !seen.insert(union_find::root(&mut of, f.index())) {
                let why = SharedWhy::OnItself;
                return Err(sheet(SheetWhy::Shared { edge, why }));
            }
        }
    }
    let looks = one_way(&bends, &mut fixed, budget, stop)?;
    let mut sets: BTreeMap<usize, Part> = BTreeMap::new();
    for f in body.faces() {
        let root = union_find::root(&mut of, f.id().index());
        sets.entry(root).or_default().faces.insert(f.id());
    }
    // A part looks into its bends, where they open to one side of it.
    let mut into: BTreeMap<usize, bool> = BTreeMap::new();
    for b in &bends {
        let [face, other] = b.faces;
        let root = union_find::root(&mut of, face.index());
        let part = sets.get_mut(&root).ok_or_else(defect)?;
        part.bend
            .get_or_insert_with(|| [face.min(other), face.max(other)]);
        let turned = looks.get(&union_find::root(&mut fixed, face.index()));
        let inward = b.inward[0] ^ turned.copied().unwrap_or(false);
        if *into.entry(root).or_insert(inward) != inward {
            part.unsaid.get_or_insert(b.edge);
        }
    }
    for (root, part) in &mut sets {
        // a face that runs on through an edge has a rib on it, or is one; so is one of an odd number
        part.unsaid = through_at.or(part.unsaid);
        let outward = into.get(root).is_some_and(|&i| !i);
        for f in &part.faces {
            let turned = looks.get(&union_find::root(&mut fixed, f.index()));
            if turned.copied().unwrap_or(false) ^ outward {
                part.turned.push(*f);
            }
        }
    }
    let mut sets: Vec<Part> = sets.into_values().collect();
    sets.sort_unstable_by_key(|s| s.faces.first().copied());
    Ok(sets)
}

/// For each set of faces in `fixed` that a bend is at, by its root, whether it turns over so that the
/// two faces of every bend look to one side of it. The set with the lowest root of those linked by
/// bends stays.
fn one_way(
    bends: &[Bend],
    fixed: &mut [usize],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<usize, bool>, OffsetError> {
    let mut links: BTreeMap<usize, Vec<(usize, bool, EdgeId)>> = BTreeMap::new();
    for b in bends {
        pay(1, budget, stop)?;
        let [i, j] = b.faces.map(|f| union_find::root(fixed, f.index()));
        let apart = b.inward[0] != b.inward[1];
        links.entry(i).or_default().push((j, apart, b.edge));
        links.entry(j).or_default().push((i, apart, b.edge));
    }
    let mut turned: BTreeMap<usize, bool> = BTreeMap::new();
    for &seed in links.keys() {
        if turned.contains_key(&seed) {
            continue;
        }
        turned.insert(seed, false);
        let mut left = vec![(seed, false)];
        while let Some((i, mine)) = left.pop() {
            for &(j, apart, edge) in links.get(&i).into_iter().flatten() {
                pay(1, budget, stop)?;
                match turned.get(&j) {
                    Some(&has) if has != mine ^ apart => {
                        return Err(sheet(SheetWhy::NotOrientable { edge }));
                    }
                    Some(_) => {}
                    None => {
                        turned.insert(j, mine ^ apart);
                        left.push((j, mine ^ apart));
                    }
                }
            }
        }
    }
    Ok(turned)
}

/// The union of `a` and `b`, two parts' solids, as one edit of the sheet both came from. Their
/// reports and the union's are composed, every warning and raise of either on what its entity became
/// (one whose entity is not on the body goes with it), and both bodies' notes stay.
pub(crate) fn joined(
    a: Done<Thickened>,
    b: Done<Thickened>,
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let union = |cx: &mut Cx<'_>| boolean(&a.body, &b.body, BooleanOp::Union, cx);
    let both = nested_in(budget, nested, cx, union)?.map_err(|e: BooleanError| match e.kind() {
        ErrorKind::Cancelled => OffsetError::Stopped,
        ErrorKind::Exhausted => OffsetError::Exhausted,
        _ => OffsetError::Boolean(e),
    })?;
    let read = entries(&a.changes) + entries(&b.changes) + entries(&both.changes);
    pay(read, budget, cx.stop)?;
    let mut on_body = |of: Report<Thickened>, from| {
        if of.warnings.is_empty() && of.raised.is_empty() {
            return Ok(of);
        }
        // the union's history is read once, however many the warnings are
        let mut ask = |n| pay(n, budget, cx.stop);
        let to = Became::read(from, &both.changes, &both.body, &mut ask)?;
        let mut warnings = Vec::new();
        for w in &of.warnings {
            let now = to.of(w.entity, &mut ask)?;
            warnings.extend(now.into_iter().map(|entity| Warning { entity, ..*w }));
        }
        let mut raised = Vec::new();
        for r in &of.raised {
            // a raise goes where its entity went, as a warning on it does
            let now = to.of(r.entity, &mut ask)?;
            raised.extend(now.into_iter().map(|entity| Raise { entity, ..*r }));
        }
        Ok::<_, OffsetError>(Report {
            warnings,
            raised,
            ..of
        })
    };
    let report = on_body(a.report, None)?
        .then(on_body(b.report, Some(NEXT))?)
        .then(both.report.kind());
    let changes = a.changes.reunite(&b.changes, both.changes, &both.body);
    let mut done = Done::new(both.body, changes, report);
    done.note_all(&a.body);
    done.note_all(&b.body);
    Ok(done)
}

/// How many entries `changes` lists: what composing it with another reads.
pub(crate) fn entries(changes: &Changes) -> usize {
    fn of<I>(k: &EntityChanges<I>) -> usize {
        let listed = k.replaced.len() + k.created.len() + k.merged.len();
        listed + k.coincident.len() + k.removed.len() + k.split.len()
    }
    of(&changes.faces) + of(&changes.edges) + of(&changes.vertices)
}

/// The sheet's faces that still have a face on the body, on either side of the sheet: read off the
/// history once for every part.
struct Left {
    /// Gone from their own ids.
    removed: BTreeSet<FaceId>,
    /// Named as where a face of the body came from, or taken into one.
    named: BTreeSet<FaceId>,
}

impl Left {
    fn of(changes: &Changes, budget: &mut Budget, stop: &Stop) -> Result<Self, OffsetError> {
        let faces = &changes.faces;
        let mut named = BTreeSet::new();
        let mut name = |list: &[Origin]| {
            pay(1 + list.len(), budget, stop)?;
            named.extend(list.iter().filter_map(|o| match *o {
                Origin::Face(f) | Origin::Offset(Entity::Face(f)) => Some(f),
                _ => None,
            }));
            Ok::<_, OffsetError>(())
        };
        for (_, from) in &faces.created {
            name(from.as_slice())?;
        }
        for m in &faces.merged {
            name(&m.taken)?;
        }
        for m in &faces.merged {
            pay(m.absorbed.len(), budget, stop)?;
            named.extend(m.absorbed.iter().copied());
        }
        pay(faces.split.len() + faces.removed.len(), budget, stop)?;
        named.extend(faces.split.iter().map(|s| s.from));
        let removed = faces.removed.iter().copied().collect();
        Ok(Self { removed, named })
    }

    fn has(&self, f: FaceId) -> bool {
        !self.removed.contains(&f) || self.named.contains(&f)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// Two halves of a floor and a rib on their joint, as one sheet.
    fn tee(doc: scx_brep::Document) -> Brep {
        let square = |z: Vec3, x: Vec3| {
            let at =
                [(0.0, 0.0), (9.0, 0.0), (9.0, 9.0), (0.0, 9.0)].map(|(x, y)| Point2::new(x, y));
            let next = at.iter().cycle().skip(1);
            let sides = at.iter().zip(next);
            let sides = sides.map(|(a, b)| scx_planar::Segment::line(*a, *b));
            let region = scx_planar::Region::new(sides.collect(), vec![], doc.resolution());
            let on = Frame::new(Point3::ORIGIN, z, x).unwrap();
            let mut cx = PlainCx::new();
            (scx_make::sheet(&[region.unwrap()], &on, &mut cx.cx(&doc)).unwrap()).body
        };
        // each has a side on the y axis from 0 to 9
        let halves = [
            square(Vec3::Z, Vec3::X),
            square(Vec3::Z, Vec3::Y),
            square(Vec3::X, Vec3::Y),
        ];
        let halves: Vec<&Brep> = halves.iter().collect();
        let mut cx = PlainCx::new();
        let made = scx_stitch::stitch(&halves, scx_stitch::Want::Sheets, &mut cx.cx(&doc));
        made.unwrap().done.body
    }

    /// Every step asks for the stop, and for its units before it copies: a stop set or a grant
    /// spent after the steps before it ends the operation there.
    #[test]
    fn every_step_asks_for_its_units_and_the_stop() {
        let doc = scx_brep::Document::default();
        let sheet = tee(doc);
        let mut plain = PlainCx::new();
        let mut run = plain.cx(&doc);
        let mut free = Budget::unlimited();
        let split = parts(&sheet, &mut free, run.stop).unwrap();
        let [floor, rib] = split.as_slice() else {
            panic!("{split:?}")
        };
        let (alone, taken) = without_others(&sheet, floor, &mut free, &run).unwrap();
        assert_eq!(alone.faces().len(), 2);
        assert_eq!(taken.faces.removed.len(), 1);
        // the rib alone, every id the sheet's
        let before = free.used();
        let stands = copied(&sheet, rib, &mut free, &run).unwrap();
        let ids = |b: &Brep| b.edges().map(|e| (e.id(), e.ends())).collect::<Vec<_>>();
        assert!(stands.faces().map(Face::id).eq(rib.faces.iter().copied()));
        assert!(ids(&stands).iter().all(|e| ids(&sheet).contains(e)));
        assert_eq!((ids(&stands).len(), slots(&stands)), (4, slots(&sheet)));
        for grant in [0, 1, free.used() - before - 1] {
            let mut short = Budget::new(grant);
            let e = copied(&sheet, rib, &mut short, &run).unwrap_err();
            assert_eq!(e, OffsetError::Exhausted, "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        run.stop = &stop;
        let ends = [
            parts(&sheet, &mut free, &stop).err(),
            without_others(&sheet, floor, &mut free, &run).err(),
            copied(&sheet, rib, &mut free, &run).err(),
            Left::of(&taken, &mut free, &stop).err(),
        ];
        // told before a grant that is spent too
        let spent = parts(&sheet, &mut Budget::new(0), &stop).err();
        assert!(
            ends.iter().all(|e| *e == Some(OffsetError::Stopped)),
            "{ends:?}"
        );
        assert_eq!(spent, Some(OffsetError::Stopped));
    }

    /// A wall that closes on itself at the line, with three more on it: both its sides are there, and one
    /// of them is in the bend. The other still begins a part, the same one, so the wall is on itself.
    #[test]
    fn a_wall_whose_two_sides_are_at_the_line_is_told_as_on_itself() {
        let doc = scx_brep::Document::default();
        let mut plain = PlainCx::new();
        let round = [[0.0, 0.0], [8.0, 0.0], [8.0, 8.0], [0.0, 8.0], [0.0, 0.0]];
        let net = round.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 20.0]]);
        let square = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, net.collect()).unwrap(),
            None,
        );
        let square = scx_make::nurbs_sheet(square.unwrap(), None, &mut plain.cx(&doc));
        let mut walls = vec![square.unwrap().body];
        for deg in [135.0_f64, 45.0, 110.0] {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            let on = Frame::new(Point3::ORIGIN, Vec3::new(s, -c, 0.0), Vec3::new(c, s, 0.0));
            let at = [(0.0, 0.0), (6.0, 0.0), (6.0, 20.0), (0.0, 20.0)];
            let at = at.map(|(x, y)| Point2::new(x, y));
            let sides = at.iter().zip(at.iter().cycle().skip(1));
            let sides = sides.map(|(a, b)| scx_planar::Segment::line(*a, *b));
            let region = scx_planar::Region::new(sides.collect(), vec![], doc.resolution());
            let made = scx_make::sheet(&[region.unwrap()], &on.unwrap(), &mut plain.cx(&doc));
            walls.push(made.unwrap().body);
        }
        let walls: Vec<&Brep> = walls.iter().collect();
        let whole = scx_stitch::stitch(&walls, scx_stitch::Want::Sheets, &mut plain.cx(&doc));
        let whole = whole.unwrap().done.body;
        let (mut free, stop) = (Budget::unlimited(), Stop::new());

        let many: Vec<Edge<'_>> = whole.edges().filter(shared).collect();
        let [e] = many.as_slice() else {
            panic!("{} edges", many.len())
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("no curve")
        };
        let on = uses_at(e);
        let ids: Vec<usize> = on.iter().map(|u| u.face.index()).collect();
        assert_eq!(ids, [0, 2, 0, 3, 1]);
        let walls = on.iter().map(|u| Wall {
            face: u.face,
            sense: u.sense,
        });
        let mut ring = Ring::new(e, walls.collect()).unwrap();
        ring.read_under((curve, *interval), &on, &mut free, &stop)
            .unwrap();
        let bends = ring.fan(|_, _| false).unwrap();
        let bends: Vec<_> = bends.iter().map(|b| b.faces.map(FaceId::index)).collect();
        assert_eq!(bends, [[1, 0]]);

        // were both of its sides dropped with the bend, the parts would come out as three
        let why = SharedWhy::OnItself;
        let refused = sheet(SheetWhy::Shared { edge: e.id(), why });
        assert_eq!(parts(&whole, &mut free, &stop).unwrap_err(), refused);
    }
}
