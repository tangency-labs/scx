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
//! **Not joined** ([`SheetWhy::Shared`], naming the edge): no two faces run on; it is not clear
//! which do; a part comes back to an edge it goes through or begins at; a wall not the same on both
//! sides, for the side of the rib is then the caller's to say, and a natural normal is not
//! something they see.
//!
//! The pin has no such sheet to thicken: its stitch joins two of the faces and leaves the third
//! beside them (docs/12 `three-sheets-on-one-edge-joins-two`).

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_bodyq::{AtEdge, BodyqError, Partner, partners};
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Became, Cx, Done, Mm, Raise, Report, Warning, WarningKind};
use scx_brep::{
    Brep, Changes, Draft, Edge, EdgeShape, Entity, EntityChanges, EntityKind, Face, FaceId,
    Operand, Origin, RegionId, ShellRecord, UseGeom, Voids,
};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported, SharedWhy, SheetWhy};
use crate::join::Join;
use crate::thicken::{Thicken, Thickened, thicken};

/// The union's second operand.
const NEXT: Operand = Operand::from_raw(1);

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

fn sheet(why: SheetWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Sheet(why))
}

/// Polls the stop, then charges `n` units for what is walked or copied next.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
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

/// `f` on what is left of `budget`; `nested` gains what it noted on the scratch itself, however it
/// ends.
fn nested_in<R>(
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> R,
) -> R {
    let before = budget.used();
    let made = cx.metered(budget, f);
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
    how: Thicken,
    join: Join,
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let split = parts(body, budget, cx.stop)?;
    let reach = match how {
        Thicken::Both { out, inside } if out == inside => out.mm(),
        _ => {
            let edge = body.edges().find(shared).ok_or_else(defect)?.id();
            let why = SharedWhy::SideNotSaid;
            return Err(sheet(SheetWhy::Shared { edge, why }));
        }
    };
    let mark = cx.scratch.owed_mark();
    let mut made: Option<Done<Thickened>> = None;
    for part in &split {
        made = Some(match made {
            None => {
                let (alone, taken) = without_others(body, part, budget, cx)?;
                let mut first = nested_in(budget, nested, cx, |cx| thicken(&alone, how, join, cx))?;
                pay(entries(&taken) + entries(&first.changes), budget, cx.stop)?;
                first.changes = taken.then(first.changes, &first.body, |o| o);
                first
            }
            Some(so_far) => {
                // its history starts from the sheet: every id in it is the sheet's
                let alone = copied(body, part, budget, cx)?;
                let next = nested_in(budget, nested, cx, |cx| thicken(&alone, how, join, cx))?;
                joined(so_far, next, budget, nested, cx)?
            }
        });
    }
    let mut made = made.ok_or_else(defect)?;
    let left = Left::of(&made.changes, budget, cx.stop)?;
    pay(body.face_slots(), budget, cx.stop)?;
    for part in &split {
        if part.iter().all(|&f| !left.has(f))
            && let Some(&face) = part.first()
        {
            made.report.warnings.push(Warning {
                entity: Entity::Face(face),
                kind: WarningKind::PartInsideWall {
                    reach: Mm::new(reach),
                },
            });
        }
    }
    made.report = made.report.plus_work(budget.used().saturating_sub(*nested));
    made.settle(cx.scratch, mark);
    Ok(made)
}

/// The ids ever given of the kinds a part is taken out by.
fn slots(body: &Brep) -> usize {
    body.face_slots() + body.edge_slots() + body.vertex_slots()
}

/// The first part: the sheet itself without its other faces, with that edit.
fn without_others(
    body: &Brep,
    part: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Brep, Changes), OffsetError> {
    pay(slots(body), budget, cx.stop)?;
    let mut others = BTreeSet::new();
    for f in body.faces() {
        pay_face(f, budget, cx.stop)?;
        if !part.contains(&f.id()) {
            others.insert(f.id());
        }
    }
    let mut draft = body.edit();
    draft
        .remove_faces(&others, &BTreeSet::new(), &BTreeSet::new(), Voids::Joined)
        .map_err(|_| defect())?;
    draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// Another part: its faces with their edges and vertices and nothing else of the sheet, each at
/// the sheet's id, so that a refusal names what the caller gave. The ids the sheet gave to others
/// stay unused, those past the part's last too. What the sheet's record says of the whole, the
/// features left out of it and its notes, is with the first part.
fn copied(
    body: &Brep,
    part: &BTreeSet<FaceId>,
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
    for &f in part {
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
    for &f in part {
        let face = body.face(f).ok_or_else(defect)?;
        pay_face(face, budget, cx.stop)?;
        let mut rec = face.record().clone();
        rec.sides = [shell; 2];
        up_to(&mut draft, EntityKind::Face, next, f.index())?;
        draft.add_face(rec).map_err(|_| defect())?;
        next = f.index() + 1;
    }
    up_to(&mut draft, EntityKind::Face, next, body.face_slots())?;
    let (alone, _) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    Ok(alone)
}

/// The sheet's parts (module docs), each by its faces, in the order of their lowest face.
fn parts(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<BTreeSet<FaceId>>, OffsetError> {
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
    for e in &many {
        let refused = |why| sheet(SheetWhy::Shared { edge: e.id(), why });
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Err(defect());
        };
        pay(e.fins().len(), budget, stop)?;
        let on: Vec<AtEdge<'_>> = e
            .uses()
            .map(|u| AtEdge {
                face: u.face().id(),
                surface: u.face().surface(),
                image: match u.geom() {
                    UseGeom::Pcurve { curve, .. } => Some((curve, u.sense())),
                    UseGeom::Point(_) => None,
                },
                sense: u.sense(),
            })
            .collect();
        let read = partners(curve, *interval, &on, each, budget, stop);
        let read = read.map_err(|e| match e {
            BodyqError::Cancelled => OffsetError::Stopped,
            BodyqError::Exhausted { .. } => OffsetError::Exhausted,
            _ => defect(),
        })?;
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
            return Err(refused(SharedWhy::NoneRunsOn));
        }
        there.push((e.id(), begins));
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
    let mut sets: BTreeMap<usize, BTreeSet<FaceId>> = BTreeMap::new();
    for f in body.faces() {
        let root = union_find::root(&mut of, f.id().index());
        sets.entry(root).or_default().insert(f.id());
    }
    let mut sets: Vec<BTreeSet<FaceId>> = sets.into_values().collect();
    sets.sort_unstable_by_key(|s| s.first().copied());
    Ok(sets)
}

/// The union of `a` and `b`, two parts' solids, as one edit of the sheet both came from. Their
/// reports and the union's are composed, every warning and raise of either on what its entity became
/// (one whose entity is not on the body goes with it), and both bodies' notes stay.
fn joined(
    a: Done<Thickened>,
    b: Done<Thickened>,
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let union = |cx: &mut Cx<'_>| boolean(&a.body, &b.body, BooleanOp::Union, cx);
    let both = nested_in(budget, nested, cx, union).map_err(|e: BooleanError| match e.kind() {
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
fn entries(changes: &Changes) -> usize {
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
        assert!(stands.faces().map(Face::id).eq(rib.iter().copied()));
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
}
