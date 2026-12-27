// Written for solidcorex. Apache-2.0.
//! A pocket or cavity grown until it breaks out through a wall it shares no edge with (the
//! pin's `offset_executive/breakthrough.rs`, #32905, row PF4854): the wall opens, as the
//! Boolean cut by the grown hole does, never left closed with the moved face standing out of
//! the solid.
//!
//! **The pin's route.** A local operation is stitched unmerged. Where a moved face crosses
//! the inside of a face that is not its edge neighbour (`moved_breaks_through_non_neighbour`,
//! read on the built offset), the pin merges the offset's faces into one arrangement and keeps
//! the regions whose winding number is positive (`material_regions_by_winding`).
//!
//! **Here.** The same reading ([`read`]) decides the route, in the pin's order: on the
//! stitched body, before its gate, each moved face against each face that shared no edge with
//! it. The input alone does not decide it: whether two such faces cross depends on where the
//! moved face's neighbours trim both, which is the stitched body. A crossing takes the winding
//! route ([`opened`]); everything else goes to the gate, whose refusal is final and starts no
//! other construction. It is asked of a move of every asked face into the material by one
//! distance (a hole grown, a chamfer offset into a recess behind it, row PF6377).
//!
//! scx has no merge of one self-crossing body; the winding number is written as a Boolean
//! instead. The offset `S` keeps the body's faces with the asked ones
//! moved and their neighbours run to them, so as chains `S = ∂F − ∂V'`, where `F` is the
//! body with the hole filled (its neighbours closed over it) and `V'` the hole's own solid
//! with the same faces moved (its lids on the neighbours run to them, as in `S`). So
//! `W(S) = [F] − [V']`, and the regions of positive winding are `F − V'`:
//! - a cavity (the asked faces are one void's whole shell): `F` is the solid without that
//!   cavity and `V` the cavity turned solid ([`crate::by_shell`]'s pieces);
//! - a pocket open through its neighbours, or a chamfer (the corner it cut off is the hole):
//!   `F` is the body with the asked faces deleted, the
//!   neighbours closing the gap (`scx_local::delete_faces`), and `V = F − body`.
//!
//! `V` is offset by the opposite distance (it grows) and `F − V'` is the result. A hole that
//! cannot be filled (the deletion refuses) refuses the move, naming the two faces that cross.
//!
//! perf: the reading costs the crossing search of the pairs it asks, which the gate then does
//! not ask again. A move that breaks through also pays the stitched body, set aside once
//! read, then a deletion, two Booleans and the hole's own offset.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, Entity, FaceId, Origin, ShellId};
use scx_check::Placed;
use scx_num::error::ErrorKind;
use scx_num::units::Length;

use crate::by_shell::{cavities, cavity_solid, outer};
use crate::error::{OffsetError, OffsetUnsupported};
use crate::join::{Join, Offset, offset_faces_by};
use crate::shell::{offset_origins, operands_as, solid_boolean};

/// The faces that share an edge with `face` in `body`, `face` among them (the pin's
/// `moved_adjacent`).
fn beside(body: &Brep, face: FaceId) -> BTreeSet<FaceId> {
    let mut near = BTreeSet::from([face]);
    if let Some(f) = body.face(face) {
        for u in f.record().loops.iter().flat_map(|l| &l.uses) {
            if let Some(e) = body.edge(u.edge) {
                near.extend(e.fins().map(|fin| fin.face));
            }
        }
    }
    near
}

/// The one distance of `asks` when every face is moved into the material by it.
pub(crate) fn one_inward(asks: &[(FaceId, Length)]) -> Option<f64> {
    let d = asks.first()?.1.mm();
    (d.is_finite() && d < 0.0 && asks.iter().all(|&(_, x)| x.mm().to_bits() == d.to_bits()))
        .then_some(d)
}

/// What the stitched body of a move shows of its moved faces ([`read`]).
pub(crate) enum Read {
    /// The hole has grown past something it shared no edge with: these two faces pass through
    /// each other, one of them moved; or this face's loops lie one within the other or outside
    /// its outline; or this face is of a closed cavity, wholly passed.
    Through(Vec<FaceId>),
    /// None do. The pairs proved clear of each other, the lower id first, are left out of the
    /// gate's search; it asks the pairs this one could not settle again.
    Clear(BTreeSet<(FaceId, FaceId)>),
}

/// The faces of the body before the move that face `f` of the stitched body stands for.
fn sources(changes: &Changes, f: FaceId) -> Vec<FaceId> {
    offset_origins(changes, Entity::Face(f))
        .into_iter()
        .filter_map(|o| match o {
            Origin::Offset(Entity::Face(f)) => Some(f),
            _ => None,
        })
        .collect()
}

/// Whether a moved face of `done`, the stitched body of the move `asks` of `body`, passes
/// through a face that shared no edge with it (the pin's `detect_breakthrough`, its boxes and
/// sampled crossings replaced by the gate's own search of those pairs). `since`: the pairs
/// the move could have changed ([`scx_check::pairs_since`]), which the caller's gate reads too.
///
/// # Errors
///
/// Cancellation, or the search's budget spent.
pub(crate) fn read<K>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    done: &Done<K>,
    since: &[(FaceId, FaceId)],
    cx: &mut Cx<'_>,
) -> Result<Read, OffsetError> {
    let clear = Read::Clear(BTreeSet::new());
    if one_inward(asks).is_none() {
        return Ok(clear);
    }
    let near: BTreeMap<FaceId, BTreeSet<FaceId>> =
        asks.iter().map(|&(f, _)| (f, beside(body, f))).collect();
    let of: BTreeMap<FaceId, Vec<FaceId>> = done
        .body
        .faces()
        .map(|f| (f.id(), sources(&done.changes, f.id())))
        .collect();
    let moved = |f: &FaceId| {
        of.get(f)
            .is_some_and(|o| o.iter().any(|o| near.contains_key(o)))
    };
    // `a` is `b` or shared an edge with it, one of them moved.
    let met = |a: &FaceId, b: &FaceId| match (of.get(a), of.get(b)) {
        (Some(a), Some(b)) => a
            .iter()
            .filter_map(|a| near.get(a))
            .any(|near| b.iter().any(|b| near.contains(b))),
        _ => false,
    };
    let pairs: BTreeSet<(FaceId, FaceId)> = since
        .iter()
        .copied()
        .filter(|(a, b)| (moved(a) || moved(b)) && !met(a, b) && !met(b, a))
        .collect();
    let read = if pairs.is_empty() {
        clear
    } else {
        crate::join::pairs_cross(body, &done.body, pairs, cx)?
    };
    if matches!(read, Read::Through(_)) {
        return Ok(read);
    }
    // Wholly past another hole no two faces cross any more: the hole's loop lies inside the
    // grown one's on the face both open through (row PF8428).
    let passed = scx_check::faces_since(&done.body, body)
        .into_iter()
        .find(|&f| done.body.face(f).is_some_and(scx_check::loops_unnested));
    let passed = match passed {
        // One not settled is left to the gate, which refuses it.
        None => match cavities_stand(&done.body, cx)? {
            Placed::Wrong(s) => face_of(&done.body, s),
            Placed::Well | Placed::Open(_) => None,
        },
        passed => passed,
    };
    Ok(passed.map_or(read, |f| Read::Through(vec![f])))
}

/// How the closed cavities of `made` stand ([`scx_check::shells_placed`]). One that a move went
/// wholly past stands in the space the move cut, or outside the body: it shares no face with the
/// moved ones and crosses none.
///
/// perf: rays from a point of each shell against the others' faces, where a region has two
/// shells or more, and a shell's volume where none of them borders the outside.
///
/// # Errors
///
/// Cancellation, or the budget spent.
pub(crate) fn cavities_stand(made: &Brep, cx: &mut Cx<'_>) -> Result<Placed, OffsetError> {
    let mut budget = cx.budget();
    let placed = scx_check::shells_placed(made, &mut budget, cx);
    cx.scratch.note_charged(budget.used());
    placed.map_err(|e| match e.kind() {
        ErrorKind::Cancelled => OffsetError::Stopped,
        _ => OffsetError::Exhausted,
    })
}

/// A face of shell `s` of `body`.
pub(crate) fn face_of(body: &Brep, s: ShellId) -> Option<FaceId> {
    body.shell(s)?.faces().next().map(|(f, _)| f.id())
}

/// The move `asks` of `body` whose stitched body passes through itself at the faces `through`
/// ([`read`]), by winding number (module docs).
///
/// # Errors
///
/// A hole that cannot be filled, and the refusals of its offset and of the Booleans.
pub(crate) fn opened(
    body: &Brep,
    asks: &[(FaceId, Length)],
    through: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let refused = || {
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            faces: through.to_vec(),
            cause: None,
        })
    };
    let d = one_inward(asks).ok_or_else(refused)?;
    let asked: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    wound(body, &asked, Length::from_mm(-d), cx)?.ok_or_else(refused)
}

/// The body with the hole of `asked` grown by `out`, by winding number (module docs); `None`
/// where the hole cannot be filled.
fn wound(
    body: &Brep,
    asked: &BTreeSet<FaceId>,
    out: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    if let Some(c) = cavities(body).into_iter().find(|c| c.faces == *asked) {
        let (filled, cut) = outer(body, core::slice::from_ref(&c), cx)?;
        let room = cavity_solid(body, &c, cx)?;
        let every: Vec<(FaceId, Length)> = room.faces().map(|f| (f.id(), out)).collect();
        let grown = offset_faces_by(&room, &every, Join::Extend, cx)?;
        let report: Report<Offset> = grown.report.kind();
        let made = grown.changes;
        return less(
            &filled,
            cut,
            &grown.body,
            report,
            |x| offset_origins(&made, x),
            cx,
        )
        .map(Some);
    }
    let picks: Vec<FaceId> = asked.iter().copied().collect();
    // A pocket its neighbours cannot close over has no filled body to cut.
    // A deletion the budget or the stop ended says nothing of the pocket.
    let filled = match scx_local::delete_picks_alone(body, &picks, cx) {
        Ok(filled) => filled,
        Err(e) => {
            return match e.kind() {
                ErrorKind::Exhausted => Err(OffsetError::Exhausted),
                ErrorKind::Cancelled => Err(OffsetError::Stopped),
                _ => Ok(None),
            };
        }
    };
    let hole =
        solid_boolean(&filled.body, body, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
    let moved: Vec<(FaceId, Length)> = hole
        .body
        .faces()
        .filter(|f| {
            of_body(&hole.changes, Entity::Face(f.id()))
                .is_some_and(|e| matches!(e, Entity::Face(a) if asked.contains(&a)))
        })
        .map(|f| (f.id(), out))
        .collect();
    if moved.is_empty() {
        return Ok(None);
    }
    let grown = offset_faces_by(&hole.body, &moved, Join::Extend, cx)?;
    let report: Report<Offset> = filled
        .report
        .kind()
        .then(hole.report.kind())
        .then(grown.report.kind());
    let (made, cut) = (grown.changes, hole.changes);
    less(
        &filled.body,
        filled.changes,
        &grown.body,
        report,
        |x| {
            offset_origins(&made, x)
                .into_iter()
                .map(|o| match o {
                    Origin::Offset(v) => of_body(&cut, v).map_or(Origin::Free, Origin::Offset),
                    _ => Origin::Free,
                })
                .collect()
        },
        cx,
    )
    .map(Some)
}

/// The body's entity the hole's entity `v` came from (operand 1 of `F − body`).
fn of_body(hole: &Changes, v: Entity) -> Option<Entity> {
    let origins = match v {
        Entity::Face(f) => hole.faces.origins(f),
        Entity::Edge(e) => hole.edges.origins(e),
        Entity::Vertex(p) => hole.vertices.origins(p),
        Entity::Region(_) | Entity::Shell(_) => None,
    }?;
    origins.iter().find_map(|&o| match o {
        Origin::Operand(op, e) if op.raw() == 1 => Some(e),
        _ => None,
    })
}

/// `filled − grown`, its changes against the body (`cut`: the body to `filled`), the grown
/// hole's entities named by `as_own`.
fn less(
    filled: &Brep,
    cut: Changes,
    grown: &Brep,
    report: Report<Offset>,
    as_own: impl Fn(Entity) -> Vec<Origin>,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let done =
        solid_boolean(filled, grown, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
    if done.body.faces().len() == 0 {
        return Err(OffsetError::NoSolid);
    }
    let report = report.then(done.report.kind());
    let changes = cut.then(operands_as(done.changes, as_own), &done.body, |o| o);
    Ok(Done::new(done.body, changes, report))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};

    /// A ball cut out of the middle of a cube, and the three sides at one corner moved in past
    /// it, stitched and not gated. What is left of the cube keeps one corner in the ball's box,
    /// off the ball: a ray from there meets the ball from the solid's side, and the ball is
    /// still not the skin. The cube is made from each of its corners, so each is its first.
    #[test]
    fn a_void_left_outside_the_skin_is_not_taken_for_it() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        for corner in 0..8 {
            let s = [0, 1, 2].map(|i| if corner >> i & 1 == 0 { 1. } else { -1. });
            let (x, y, z) = (Vec3::X * s[0], Vec3::Y * s[1], Vec3::Z * s[2]);
            let from = Point3::new(-5. * s[0], -5. * s[1], -5. * s[2]);
            // The axis that leaves the frame right-handed.
            let along = if s[0] * s[1] * s[2] > 0. { x } else { y };
            let frame = Frame::new(from, z, along).unwrap();
            let cube = scx_make::block(&frame, [Length::from_mm(10.); 3], cx).unwrap();
            let ball = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let ball = scx_make::sphere(&ball, Length::from_mm(1.), cx).unwrap();
            let b = scx_boolean::boolean(&cube.body, &ball.body, BooleanOp::Subtract, cx).unwrap();
            assert_eq!(cavities_stand(&b.body, cx).unwrap(), Placed::Well);
            let at = |p: Point3, i: usize| match i {
                0 => p.x + 5.,
                1 => p.y - 5.,
                _ => p.z - 5.,
            };
            let asks: Vec<(FaceId, Length)> = (0..3)
                .map(|i| {
                    let f = b
                        .body
                        .faces()
                        .find(|f| f.uses().all(|u| at(u.start().point(), i).abs() < 1e-9))
                        .unwrap();
                    (f.id(), Length::from_mm(-5.7))
                })
                .collect();
            let mut made = crate::join::extend(&b.body, &asks, cx).unwrap();
            let placed = cavities_stand(&made.body, cx).unwrap();
            assert!(matches!(placed, Placed::Wrong(_)), "{corner}: {placed:?}");
            assert!(
                crate::join::gate_moved(&mut made.body, cx).is_err(),
                "{corner}"
            );
        }
    }
}
