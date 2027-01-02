// Written for solidcorex. Apache-2.0.
//! The boss split (issue 2622): an outward offset whose bosses grow past the face they stand on. It is
//! the feature split (`crate::features`) turned the other way.
//!
//! The faces' offset keeps the topology, so the foot of a boss stays an edge between the boss and its
//! face. The boss grows by the wall on every side, and its face need not: a disc's side between two
//! rounded rims stays as high as it is, and a pipe on it grows out over the rounds. The foot then crosses
//! the face's other edges and the join is refused.
//!
//! **Why it should hold.** Let the body be `A` and `B` together: `A` is the body with the boss deleted, `B` what
//! that took away, both by the Boolean, which also shows that `A` has nothing the body has not. A point
//! lies within the wall of the body exactly when it lies within the wall of `A` or of `B`, so the grown
//! body is `grow(A) ∪ grow(B)`. The joins match the offset's. The edges `A` and `B` meet in, the foot, are
//! concave along their whole length, and there the union lets the moved walls run into each other as the
//! offset does, on whatever face of `A` the boss's wall comes to. Every other edge is an edge of `A` or of
//! `B` with its two faces, and is joined there.
//!
//! That is an argument, not a proof. That the walls are the same by distance says nothing by itself of
//! [`Join::Extend`]'s mitres at sharp edges, nor of openings; what carries it is that the walls go on at
//! the concave foot and that every other join is kept. Where bosses meet each other once grown, or a wall
//! meets one it was not beside, the volumes were compared with the same part modelled grown.
//!
//! **The cap.** `B` ends on `A` in a cap, a piece of the face the boss stands on, which is no face of the
//! body. It stays where it is while the walls of `B` grow and run on along its surface. The union is taken
//! only where nothing of the cap is left in it. The cap then lies inside `grow(A)`, and so does what the
//! walls and the cap make with each other at its rim; and what of `B`'s growth lies behind the cap is
//! within the wall of the cap, so of `A`.
//!
//! **A deeper cap.** The grown walls need not meet the cap's surface all round: a pipe beside the axis of
//! a disc grows out past the cylinder its cap lies on. Then, and where some of the cap is left, the cap
//! goes on a plane square to the direction the walls run in, further into `A` than the cap is anywhere by
//! the wall, as a face of `B` moves that is no cap. The boss so made is `B` and a piece of `A` behind it,
//! which the Boolean shows, by its having nothing the body has not. The body is `A` and that boss
//! together as well, and all that is said above holds of the two. Where some of this cap is left too, as
//! where the boss has grown past an open rim of its face, the split declines.
//!
//! **What the union may not do.** The walls of `B` run on inside `A`, where the body has no walls. Under an
//! open face, which stays where it is, or by an edge between two of them, they may come out of `grow(A)`
//! again there, as a ridge in a pocket. And `A` may grow over an open face of `B`. So the split declines
//! where an open face is gone or has a neighbour it had not in the body, and where a face of the boss is
//! there in two pieces.
//!
//! **The bosses.** A boss on a face `F` is the faces reached from one another without crossing `F`, every
//! edge they share with `F` concave along its whole length. It is found by the edges, not by the loops of
//! `F`: a seam of `F` that runs into the foot joins it to the outline, and changes nothing here.
//!
//! **Where.** Only where the outward offset refuses with `TopologyChanges` naming `F`, which moves. The
//! bosses on it are split off, and `A` and `B` are grown in the same way each. Every split leaves fewer
//! faces to move on either side, so this ends. A step that refuses is the split's decline, and the
//! offset's refusal stands: so it is for a boss whose deletion refuses, as with another boss on it that
//! reaches over the rest of the body.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{ConvexAlong, convex_along};
use scx_boolean::{BooleanOp, NoItems};
use scx_brep::op::{Cx, Done, Event, Report};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, FaceId, Origin, Use};
use scx_local::Replaced;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Surface};

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported};
use crate::features::{came_of, kept, parted};
use crate::join::{Join, Offset, counted, offset_faces_opened};
use crate::shell::{offset_origins, operands_as, solid_boolean};
use crate::terms::pay;

/// The steps told to the trace: before the rest is grown, before each boss is, and before the union's
/// openings are read.
const REST: &str = "boss split: rest";
const BOSS: &str = "boss split: boss";
const READ: &str = "boss split: openings";

/// `body` grown by `asks`, its faces' own distances, all outwards and joined by [`Join::Extend`], open
/// through `opened`, where the offset was refused with `refused`: the bosses on the faces that names are
/// grown apart and united with the rest (module docs). `None` where there is no such boss or a step
/// refuses.
///
/// The searches and every step are on `budget`, a step having what is left of it. The report of what is
/// made says all that was done here, the attempts that came to nothing too; where nothing is made it is
/// noted in the scratch, as no report carries it.
///
/// # Errors
///
/// [`OffsetError::Stopped`], an exhausted budget and a defect from any step.
// perf: only on an offset already refused: the faces are walked once for each face named, and where a
// boss stands there, a deletion, two Booleans and an offset for the rest, and for each boss an offset and
// a Boolean.
pub(crate) fn grown(
    body: &Brep,
    asks: &[(FaceId, Length)],
    opened: &BTreeSet<FaceId>,
    refused: &OffsetError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let before = budget.used();
    let made = split_off(body, asks, opened, refused, budget, cx);
    let work = budget.used().saturating_sub(before);
    match made {
        Ok(Some(mut made)) => {
            made.report = Report {
                work,
                ..made.report
            };
            Ok(Some(made))
        }
        declined => {
            cx.scratch.note_unreported(work);
            declined
        }
    }
}

/// [`grown`], its work left on `budget` alone.
fn split_off(
    body: &Brep,
    asks: &[(FaceId, Length)],
    opened: &BTreeSet<FaceId>,
    refused: &OffsetError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, .. }) = refused else {
        return Ok(None);
    };
    pay(budget, cx.stop, asks.len())?;
    let by: BTreeMap<FaceId, Length> = asks.iter().copied().collect();
    let mut tried = BTreeSet::new();
    for &on in faces {
        if !tried.insert(on) || by.get(&on).is_none_or(|by| by.mm() <= 0.0) {
            continue;
        }
        let bosses = on_face(body, on, budget, cx.stop)?;
        if bosses.is_empty() {
            continue;
        }
        let made = taken(apart(body, &by, opened, &bosses, budget, cx))?;
        if made.is_some() {
            return Ok(made);
        }
    }
    Ok(None)
}

/// What a split made: `None` too where a step declined ([`OffsetError::declines`]), by a refusal or by faces
/// it left undecided. The offset's own refusal stands then, and the ways past it are tried.
///
/// # Errors
///
/// A stop, a spent budget and a defect.
fn taken<T>(made: Result<Option<T>, OffsetError>) -> Result<Option<T>, OffsetError> {
    match made {
        Err(e) if e.declines() => Ok(None),
        Err(e) => kept(e),
        made => made,
    }
}

/// The faces across the edges of `f`, itself across a seam, each with the edge. Every use and every face
/// at it takes a unit.
fn across(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(EdgeId, FaceId)>, OffsetError> {
    let mut found = Vec::new();
    for u in body.face(f).into_iter().flat_map(Face::uses) {
        let fins = u.edge().fins();
        pay(budget, stop, 1)?;
        for x in fins {
            pay(budget, stop, 1)?;
            found.push((u.edge().id(), x.face));
        }
    }
    Ok(found)
}

/// The faces of every boss of `body` on its face `on` (module docs, **The bosses**).
pub(crate) fn on_face(
    body: &Brep,
    on: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut found = BTreeSet::new();
    let mut seen = BTreeSet::from([on]);
    for (_, start) in across(body, on, budget, stop)? {
        if !seen.insert(start) {
            continue;
        }
        let mut piece = BTreeSet::from([start]);
        let mut stack = vec![start];
        let mut foot = BTreeSet::new();
        while let Some(f) = stack.pop() {
            for (e, next) in across(body, f, budget, stop)? {
                if next == on {
                    foot.insert(e);
                } else if seen.insert(next) {
                    piece.insert(next);
                    stack.push(next);
                }
            }
        }
        if concave_all_along(body, &foot, budget, stop)? {
            found.extend(piece);
        }
    }
    Ok(found)
}

/// Whether every edge of `foot` is proved concave along its whole length. One not read is not.
pub(crate) fn concave_all_along(
    body: &Brep,
    foot: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    for &e in foot {
        pay(budget, stop, 1)?;
        match convex_along(body, e, EFF_ZERO_RAD, budget, stop) {
            Ok(ConvexAlong::Concave) => {}
            Ok(_) => return Ok(false),
            Err(e) => match e.kind() {
                ErrorKind::Refused | ErrorKind::Unsupported => return Ok(false),
                ErrorKind::Exhausted => return Err(OffsetError::Exhausted),
                ErrorKind::Cancelled => return Err(OffsetError::Stopped),
                ErrorKind::Defect => return Err(OffsetError::Defect(OffsetDefect::Query(e))),
            },
        }
    }
    Ok(true)
}

/// `body` grown by `asks`, open through `opened`: without the faces `bosses`, and what those took away,
/// each grown alone and all united. `None` where the two parts are not the body, where one has a face of
/// neither, or where a boss's cap is not inside the rest once grown.
///
/// # Errors
///
/// Those of the steps.
fn apart(
    body: &Brep,
    asks: &BTreeMap<FaceId, Length>,
    opened: &BTreeSet<FaceId>,
    bosses: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let faces: Vec<FaceId> = bosses.iter().copied().collect();
    let rest = |cx: &mut Cx<'_>| scx_local::delete_picks_alone(body, &faces, cx);
    let rest = counted(budget, cx, rest, |d| Some(&d.report))?.map_err(OffsetError::Local)?;
    let mut read = Report::empty(0);
    if !within(&rest.body, body, &mut read, budget, cx)? {
        return Ok(None);
    }
    let took = joined(body, &rest.body, BooleanOp::Subtract, budget, cx)?;
    cx.trace.event(Event::Phase(REST));
    let none = BTreeSet::new();
    let Some(asked) = moved(&rest.body, asks, opened, &none, budget, cx.stop)? else {
        return Ok(None);
    };
    let grown = outward(&rest.body, &asked, budget, cx)?;
    let mut made = rest.kind().then(grown);
    made.report.extend(took.report.kind());
    let lumps: Vec<_> = took.body.lumps().collect();
    for lump in lumps {
        cx.trace.event(Event::Phase(BOSS));
        // (the lumps are copied out of one body, all of it read for each)
        pay(budget, cx.stop, took.body.faces().len())?;
        let (boss, _) = took.body.part(&[lump], cx.doc).map_err(parted)?;
        // What came of the rest's faces: the boss itself keeps the body's.
        let caps: BTreeSet<FaceId> = (boss.faces().map(Face::id))
            .filter(|&f| came_of(&took.changes, f).any(|o| matches!(o, Origin::Operand(..))))
            .collect();
        let Some(asked) = moved(&boss, asks, opened, &caps, budget, cx.stop)? else {
            return Ok(None);
        };
        // perf: a second growth of the boss, and two steps before it, where the first is not taken.
        let both = match united(&made.body, &boss, &asked, &caps, budget, cx) {
            Ok(Some(both)) => both,
            Err(e) if !e.declines() => return Err(e),
            Ok(None) | Err(_) => {
                let Some(deep) = deepened(&boss, &caps, &asked, budget, cx)? else {
                    return Ok(None);
                };
                if !within(&deep.body, body, &mut read, budget, cx)? {
                    return Ok(None);
                }
                read.extend(deep.report.kind());
                let both = united(&made.body, &deep.body, &asked, &caps, budget, cx)?;
                let Some(both) = both else {
                    return Ok(None);
                };
                both
            }
        };
        made = made.then(both);
    }
    cx.trace.event(Event::Phase(READ));
    let came = faces_of(&made, budget, cx.stop)?;
    if !in_one_piece(bosses, &came)
        || !openings_stay(body, opened, &made.body, &came, budget, cx.stop)?
    {
        return Ok(None);
    }
    made.report.extend(read);
    Ok(Some(made))
}

/// Each face of a body made, with the faces of the body it was made of that it came of; `None` where it
/// came of something else as well.
type Came = BTreeMap<FaceId, Option<BTreeSet<FaceId>>>;

/// [`Came`] of `made`. Every face and every origin takes a unit.
fn faces_of(made: &Done<Offset>, budget: &mut Budget, stop: &Stop) -> Result<Came, OffsetError> {
    let mut came = Came::new();
    for f in made.body.faces().map(Face::id) {
        pay(budget, stop, 1)?;
        let mut of = Some(BTreeSet::new());
        for o in came_of(&made.changes, f) {
            pay(budget, stop, 1)?;
            match (o, &mut of) {
                (Origin::Face(x) | Origin::Offset(Entity::Face(x)), Some(of)) => {
                    of.insert(x);
                }
                _ => of = None,
            }
        }
        came.insert(f, of);
    }
    Ok(came)
}

/// Whether each face of `body` that is `opened` is there in `made`, whose faces `came` of the body's,
/// with no neighbour it had not before (module docs, **What the union may not do**).
fn openings_stay(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    made: &Brep,
    came: &Came,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    if opened.is_empty() {
        return Ok(true);
    }
    let mut left: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for (&f, of) in came {
        let Some(of) = of else { return Ok(false) };
        pay(budget, stop, 1 + of.len())?;
        let open: Vec<FaceId> = of.intersection(opened).copied().collect();
        if !open.is_empty() && open.len() < of.len() {
            return Ok(false);
        }
        for o in open {
            left.entry(o).or_default().push(f);
        }
    }
    for &open in opened {
        let Some(left) = left.get(&open) else {
            return Ok(false);
        };
        let before: BTreeSet<FaceId> = across(body, open, budget, stop)?
            .into_iter()
            .map(|(_, n)| n)
            .collect();
        for &f in left {
            for (_, n) in across(made, f, budget, stop)? {
                let of = came.get(&n).and_then(Option::as_ref);
                pay(budget, stop, of.map_or(1, BTreeSet::len))?;
                if n != f && !of.is_some_and(|of| of.is_subset(&before)) {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// Whether no face of the `bosses` is in more than one of the faces that `came` (module docs, **What the
/// union may not do**).
fn in_one_piece(bosses: &BTreeSet<FaceId>, came: &Came) -> bool {
    let mut seen = BTreeSet::new();
    (came.values().flatten().flatten())
        .filter(|f| bosses.contains(f))
        .all(|f| seen.insert(f))
}

/// The Boolean `a op b` ([`solid_boolean`]) on `budget`.
pub(crate) fn joined(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, OffsetError> {
    let made = |cx: &mut Cx<'_>| solid_boolean(a, b, op, cx);
    counted(budget, cx, made, |d| Some(&d.report))?.map_err(OffsetError::Boolean)
}

/// Whether nothing of `part` lies outside `body`; the Boolean's report goes to `read`.
pub(crate) fn within(
    part: &Brep,
    body: &Brep,
    read: &mut Report<Offset>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let past = joined(part, body, BooleanOp::Subtract, budget, cx)?;
    read.extend(past.report.kind());
    Ok(past.body.lumps().next().is_none())
}

/// `rest` with `boss` grown as `asked`, the faces `caps` of the boss where they are; `None` where some of
/// a cap is left (module docs, **The cap**).
///
/// # Errors
///
/// Those of the steps.
fn united(
    rest: &Brep,
    boss: &Brep,
    asked: &Asked,
    caps: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let grown = outward(boss, asked, budget, cx)?;
    let mut both = joined(rest, &grown.body, BooleanOp::Union, budget, cx)?;
    let of = |x: Entity| offset_origins(&grown.changes, x);
    let capped = |x: Entity| {
        of(x)
            .iter()
            .any(|o| matches!(o, Origin::Offset(Entity::Face(c)) if caps.contains(c)))
    };
    for f in both.body.faces() {
        pay(budget, cx.stop, 1)?;
        for o in came_of(&both.changes, f.id()) {
            pay(budget, cx.stop, 1)?;
            if matches!(o, Origin::Operand(_, x) if capped(x)) {
                return Ok(None);
            }
        }
    }
    // Each face the boss brought is the offset of the body's face it was.
    both.changes = operands_as(both.changes, of);
    let mut both = both.kind();
    both.report.extend(grown.report);
    Ok(Some(both))
}

/// `boss` with each of `caps` on a plane square to the walls that end on it, further in than the cap
/// reaches anywhere by the most any face is `asked` to move. `None` where the walls do not all run along
/// one direction.
///
/// # Errors
///
/// The replacement's.
fn deepened(
    boss: &Brep,
    caps: &BTreeSet<FaceId>,
    asked: &Asked,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Replaced>>, OffsetError> {
    pay(budget, cx.stop, asked.faces.len())?;
    let by = asked.faces.iter().map(|a| a.1.mm()).fold(0.0, f64::max);
    let mut with = Vec::new();
    for cap in caps.iter().filter_map(|&f| boss.face(f)) {
        // (read here once, and once more for its neighbours and its deepest point)
        across(boss, cap.id(), budget, cx.stop)?;
        let Some(plane) = square_to_walls(boss, cap, caps, by) else {
            return Ok(None);
        };
        with.push((cap.id(), plane));
    }
    let made = |cx: &mut Cx<'_>| scx_local::replace_faces(boss, &with, cx);
    let made = counted(budget, cx, made, |d| Some(&d.report))?;
    Ok(Some(made.map_err(OffsetError::Local)?))
}

/// The plane [`deepened`] puts the face `cap` of `boss` on, `by` further in than the cap's deepest point,
/// which is one of its rim's: a plane, a cylinder and a cone run straight on from any point of theirs that
/// is deepest among those near it. `None` for a cap on another surface.
fn square_to_walls(
    boss: &Brep,
    cap: Face<'_>,
    caps: &BTreeSet<FaceId>,
    by: f64,
) -> Option<Surface> {
    if !matches!(
        cap.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
    ) {
        return None;
    }
    let walls: BTreeSet<FaceId> = (cap.uses().flat_map(|u| u.edge().fins()))
        .map(|x| x.face)
        .filter(|f| !caps.contains(f))
        .collect();
    // Of each wall its axis, or a flat one's normal.
    let walls: Vec<(bool, Vec3)> = (walls.iter())
        .map(|&f| match boss.face(f)?.surface() {
            Surface::Cylinder(c) => Some((true, c.frame().z().as_vec())),
            Surface::Cone(c) => Some((true, c.frame().z().as_vec())),
            Surface::Plane(p) => Some((false, p.frame().z().as_vec())),
            _ => None,
        })
        .collect::<Option<_>>()?;
    let axis = walls.iter().find(|w| w.0).map(|w| w.1);
    let run = axis.or_else(|| {
        let &(_, first) = walls.first()?;
        let turned = |n: Vec3| !n.is_parallel_to(first, EFF_ZERO_RAD);
        let &(_, other) = walls.iter().find(|w| turned(w.1))?;
        first.cross(other).normalized().map(UnitVec3::as_vec)
    })?;
    let along = |&(axis, d): &(bool, Vec3)| {
        if axis {
            d.is_parallel_to(run, EFF_ZERO_RAD)
        } else {
            d.is_perpendicular_to(run, EFF_ZERO_RAD)
        }
    };
    if !walls.iter().all(along) {
        return None;
    }
    // Into the rest is out of the boss at its cap.
    let normal = (cap.surface()).normal(cap.inner_uv()?, [Approach::Above; 2])?;
    let out = crate::caps::outward(cap)?;
    let into = if run.dot(normal.as_vec()) * out < 0.0 {
        -run
    } else {
        run
    };
    let mut deepest: Option<Point3> = None;
    for e in cap.uses().map(Use::edge) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let [_, far] = curve.ends_along(interval.min(), interval.max(), into)?;
        if deepest.is_none_or(|d| (far - d).dot(into) > 0.0) {
            deepest = Some(far);
        }
    }
    let at = deepest? + into * by;
    Some(Surface::Plane(Plane::new(Frame::new(
        at,
        into * out,
        into.any_perp().as_vec(),
    )?)))
}

/// What a boss or the rest of the body is asked to do: its faces that move, each with its distance, and
/// those that are open.
struct Asked {
    faces: Vec<(FaceId, Length)>,
    open: BTreeSet<FaceId>,
}

/// What of `asks` and of `opened` is on `part`, whose faces are the body's but for `caps`; `None` where
/// another face is in neither.
fn moved(
    part: &Brep,
    asks: &BTreeMap<FaceId, Length>,
    opened: &BTreeSet<FaceId>,
    caps: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Asked>, OffsetError> {
    let mut asked = Asked {
        faces: Vec::new(),
        open: BTreeSet::new(),
    };
    for f in part.faces().map(Face::id) {
        pay(budget, stop, 1)?;
        if caps.contains(&f) {
            continue;
        }
        if opened.contains(&f) {
            asked.open.insert(f);
        } else if let Some(&by) = asks.get(&f) {
            asked.faces.push((f, by));
        } else {
            return Ok(None);
        }
    }
    Ok(Some(asked))
}

/// `part` grown as `asked`: by its faces' offset, or by the split of its own bosses where that is refused.
///
/// # Errors
///
/// The offset's refusal; [`grown`]'s errors.
fn outward(
    part: &Brep,
    asked: &Asked,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let Asked { faces, open } = asked;
    let made = |cx: &mut Cx<'_>| {
        let made = offset_faces_opened(part, faces, open, Join::Extend, cx)?;
        crate::apex::capped(part, faces, Join::Extend, made.done, cx)
    };
    match counted(budget, cx, made, |d| Some(&d.report))? {
        Ok(made) => Ok(made),
        Err(e) => split_off(part, faces, open, &e, budget, cx)?.ok_or(e),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;

    use super::*;

    /// A plate with `n` pins on its top, or with `n` holes through it, and its top.
    fn plate(n: u32, holes: bool) -> (Brep, FaceId) {
        let mm = Length::from_mm;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let size = [10.0 * f64::from(n), 10.0, 5.0].map(mm);
        let mut b = scx_make::block(&Frame::WORLD, size, cx).unwrap().body;
        for i in 0..n {
            let at = Point3::new(
                5.0 + 10.0 * f64::from(i),
                5.0,
                if holes { -1.0 } else { 3.0 },
            );
            let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let tool = scx_make::cylinder(&at, mm(2.0), mm(7.0), cx).unwrap().body;
            let op = if holes {
                BooleanOp::Subtract
            } else {
                BooleanOp::Union
            };
            b = scx_boolean::boolean(&b, &tool, op, cx).unwrap().body;
        }
        let top = b.faces().find(|f| {
            (f.outward_flat()).is_some_and(|(o, n)| (4.0..6.0).contains(&o.z) && n.z > 0.5)
        });
        let top = top.unwrap().id();
        (b, top)
    }

    /// The search for bosses, that of a face with none too, takes work in step with the faces walked,
    /// ends as exhausted on one unit less than it takes, and hears a stop.
    #[test]
    fn the_search_for_bosses_is_paid_found_or_not() {
        for holes in [false, true] {
            let [few, more, most] = [4, 16, 28].map(|n| {
                let (b, top) = plate(n, holes);
                let mut budget = Budget::unlimited();
                let found = on_face(&b, top, &mut budget, &Stop::new()).unwrap();
                // a pin's side and its end
                let bosses = if holes { 0 } else { 2 * n as usize };
                assert_eq!(found.len(), bosses, "{n} pins, holes {holes}");
                let used = budget.used();
                assert!(on_face(&b, top, &mut Budget::new(used), &Stop::new()).is_ok());
                let short = on_face(&b, top, &mut Budget::new(used - 1), &Stop::new());
                assert!(matches!(short, Err(OffsetError::Exhausted)), "{short:?}");
                let stop = Stop::new();
                stop.set();
                let stopped = on_face(&b, top, &mut Budget::unlimited(), &stop);
                assert!(matches!(stopped, Err(OffsetError::Stopped)), "{stopped:?}");
                used
            });
            // each pin or hole costs what the one before it did
            assert_eq!(most - more, more - few, "{few}, {more}, {most}");
            assert!(more > few);
        }
    }

    /// Faces a step left undecided decline the split, as a refusal does. A stop, a spent budget and a defect
    /// are the answer.
    #[test]
    fn faces_left_undecided_decline_the_split() {
        let of = |e: OffsetError| taken::<()>(Err(e));
        let undecided = OffsetError::FacesUndecided {
            a: FaceId::from_raw(1),
            b: FaceId::from_raw(2),
            why: scx_check::Why::Exhausted,
        };
        assert_eq!(of(undecided), Ok(None));
        assert_eq!(of(OffsetError::AllOpen), Ok(None));
        assert_eq!(of(OffsetError::Stopped), Err(OffsetError::Stopped));
        assert_eq!(of(OffsetError::Exhausted), Err(OffsetError::Exhausted));
        assert_eq!(taken(Ok(Some(3))), Ok(Some(3)));
    }
}
