// Written for solidcorex. Apache-2.0.
//! A face beside a moved plane that the move closes to nothing on the way, taken out before
//! the move (row `PF875`, research 88 "offset port slice 5 as built"): a port of the pin's
//! `first_closing` and `closes_at` (`offset_faces.rs`). Read here, below the offset, so a
//! move and an offset of the same faces read the same events (row PF3485); `scx-offset`'s
//! `passes` maps the outcome to its own errors.
//!
//! The pin moves the planes in passes: where a face beside them closes short of the distance
//! (a chamfer between a pocket's floor and its wall once the floor rises by the chamfer's
//! height), it moves them that far, the local operation squeezes the face out, and the rest of
//! the move is made on the body without it. Moved in one step, the face beside would be
//! carried past its own far edges and turned inside out. scx decides the same events up
//! front and makes one move: a face closing at height `h` closes to the edge where the moved
//! plane at `h` meets the face across its far edges, which is where that face and the plane
//! meet once the closing face is deleted and its neighbours extended to close the gap
//! ([`crate::delete_faces`]). So the body less the closing faces, moved by the whole
//! distance, is the pin's last pass. Heights are read on the body as given: deleting a face
//! moves no plane, so a later event's height from the unmoved plane is the pin's height on
//! the moved body plus the distance already moved.
//!
//! The events are read wherever the asked faces that are levels (planes, and cylinders read
//! by their radius) move by one distance (the pin's #24440); an asked face that is no level (a
//! ball) moves on after, on the body the events leave, where no face the events delete is it
//! or beside it (row PF3839): the offset's winding route (`scx-offset` `planar`) resolves the move
//! made in one step, where a chamfer beside a pocket's floor raised past it is extended
//! with the floor instead of consumed, and a block's top lowered past its chamfers leaves
//! them standing; so the closing faces are taken out first, and the winding route sees only
//! the body the last pass moves. A closing at the distance itself (within the tolerances)
//! counts, where the pin's one pass squeezes the face out of the same body; past the distance,
//! only one that would be left thinner than the resolution across (a sloped face's width is
//! its height over the sine of its angle to the plane, an arc's the chord left, row PF3485;
//! a riser left the zone tall stays, and a sloped face or arc not proved past the zone goes),
//! and where the inputs tell its height left apart from none, it is named by a
//! [`WarningKind::FeatureRemoved`] warning and recorded as a landing's step is (below; row
//! PF3486). Every face that closes at the first height goes in one deletion, as the pin's
//! pass squeezes them together.
//!
//! A move that ends with a moved plane meeting a face that stays (a floor raised to the top
//! of its step, the wall between closing to nothing) is the pin's last pass followed by its
//! join across the closed walls (`join_across_closed_walls`, the faces on the new surfaces
//! found by `on_target`): one face on the plane where there were two. scx makes it as the
//! deletion of the moved planes that land with the faces that close there, the face that
//! stays extended over their place ([`landing`]); the moved planes that do not land move on,
//! on that body, as they do in the pin's one local operation.
//!
//! A plane that lands short of the face it meets, or past it, by more than the inputs can
//! tell apart (the heights' rounding and the vertices' recorded accuracies) but within the
//! tolerance, strictly under it (a step riser left thinner than the resolution; one of the
//! zone itself stands), is joined all the same: the step between the two planes is gone.
//! That is geometry removed for being under the resolution (12-12 sub-resolution rule, row
//! `PF3448`): every face that closes there left that far is named by a
//! [`WarningKind::FeatureRemoved`] warning, and the result records a bound on the area the
//! landing replaced (what the faces that stay gained at the landing height, a sloped
//! neighbour's run-on and a second closing face's place included, not the moved face's own
//! area) and on the volume the join moved (that area times the gap, read to what the inputs
//! tell apart).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Closure, Cx, Done, Mm, Removal, Removed, UsedUp, Warning, WarningKind};
use scx_brep::{Brep, EdgeShape, Entity, EntityChanges, FaceId, Merge, VertexId};
use scx_curve::{Curve, PointQuery, Zero};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::fmath;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::tol::{coincidence_reach_3d, rounding_of_copies};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::LocalError;
use crate::motion::TANGENT_ANGLE;

/// A moved plane: its point and outward unit normal.
#[derive(Clone, Copy)]
struct Plane {
    origin: Point3,
    normal: Vec3,
}

/// What [`squeezed`] made of the move: the body less the faces that close on the way and the
/// planes that land, still to be moved, or the body the whole move makes, where every moved
/// plane lands on a face that stays ([`landing`]).
pub enum Squeezed<K> {
    /// The body less the closing faces and the landed planes; the move of the asked faces
    /// left in it is still to be made on it.
    Closed(Done<K>),
    /// The moved faces landed and joined with the faces they meet: the move is made.
    Landed(Done<K>),
}

/// Why [`squeezed`] made no body.
#[derive(Debug, Clone, PartialEq)]
pub enum PassError {
    /// A deletion's gap does not close: the faces it deleted, then the moved faces.
    DoesNotClose {
        /// The faces named, in that order.
        faces: Vec<FaceId>,
        /// The face that closes: the first deleted.
        closes: FaceId,
    },
    /// A record noted on the body did not finish it.
    Finish(scx_brep::FinishCause),
    /// The deletion's own error (a defect, a stop).
    Local(LocalError),
    /// The stop was asked for between passes.
    Stopped,
}

/// `body` less the faces that the move of `asks` closes on the way (module docs), or `None`
/// where no face closes or the events are not read. Where the move ends with every moved
/// plane meeting a face that stays ([`landing`]), the whole move is made here.
///
/// # Errors
///
/// [`PassError::DoesNotClose`] naming the closing face and the moved faces where its gap does
/// not close; the deletion's defect or stop as [`PassError::Local`].
pub fn squeezed<K>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Squeezed<K>>, PassError> {
    let Some(Split {
        distance,
        levels,
        others,
    }) = split(body, asks)
    else {
        return Ok(None);
    };
    let moved = Moving::new(levels.iter().map(|&(f, _)| f).collect());
    let other_faces: Vec<FaceId> = others.iter().map(|&(f, _)| f).collect();
    let tol = body.resolution().zone().mm();
    let mut done: Option<Done<K>> = None;
    // Every pass deletes a face that is not moved, so there are fewer than the body's faces.
    for _ in 0..body.faces().len() {
        cx.stop.check().map_err(|_| PassError::Stopped)?;
        let cur = done.as_ref().map_or(body, |x| &x.body);
        let Closings {
            faces: closing,
            steps,
            after,
        } = first_closing(cur, &moved, distance, tol, cx.stop);
        if closing.is_empty() {
            break;
        }
        if beside_others(cur, &closing, &other_faces) {
            return Ok(None);
        }
        let cut = deleted(cur, &closing, &moved.asked, cx)?;
        // A face that closes past the distance, under the tolerance, is gone with a warning
        // and a record (row PF3486): the moved plane, at its own height here, gains its place.
        let Some(records) = step_records(cur, &cut.body, &steps, tol) else {
            break;
        };
        let mut cut = stepped(cut, &records, cx)?;
        cut.report.closed = closures(cur, &closing, &steps, &moved, after);
        done = Some(then(done, cut));
    }
    let cur = done.as_ref().map_or(body, |x| &x.body);
    if let Some(Landing {
        all,
        gone,
        steps,
        joins,
    }) = landing(cur, &moved, distance, tol)
    {
        if beside_others(cur, &gone, &other_faces) {
            return Ok(None);
        }
        let mut cut = deleted(cur, &gone, &moved.asked, cx)?;
        joined(&mut cut.changes.faces, &joins);
        // A join across a step under the resolution leaves the landed faces up to a zone off
        // the asked move (module docs): an asked face that is no level, moved after on that
        // body, may then come within the touch allowance of them where the asked moves made
        // together leave it apart (row PF3839 fix rounds). Read only where none reaches them
        // as the deletion leaves them.
        // perf: the deletion runs before this decline, so a declined landing pays for it:
        // the refused tread-and-ball cases cost 2.1-2.2M instructions against main's 1.2M
        // (+76-81%), PF3839 fix round 2.
        if !steps.is_empty() && reaches_changed(cur, &cut.body, &gone, &others) {
            return Ok(None);
        }
        // A record must bound what it removes: where the area replaced has no bound, the
        // landing is not taken and the move goes on as if it did not land.
        let Some(records) = step_records(cur, &cut.body, &steps, tol) else {
            return Ok(done.map(Squeezed::Closed));
        };
        let mut cut = stepped(cut, &records, cx)?;
        cut.report.closed = closures(cur, &gone, &steps, &moved, distance.abs());
        let cut = then(done, cut);
        return Ok(Some(if all && others.is_empty() {
            Squeezed::Landed(cut)
        } else {
            Squeezed::Closed(cut)
        }));
    }
    Ok(done.map(Squeezed::Closed))
}

/// The faces `gone` from `body` at one event, `after` along the move, as the report states it
/// ([`Closure`]): one for each set of them that touch, at an edge or a vertex. Neither a landed
/// plane (one of `moved`), which goes on in the face it joins, nor a face left under the
/// resolution, which its step names ([`stepped`]), is used up.
fn closures(
    body: &Brep,
    gone: &[FaceId],
    steps: &[Step],
    moved: &Moving,
    after: f64,
) -> Vec<Closure> {
    let used = gone
        .iter()
        .filter(|&&f| !moved.contains(f) && !steps.iter().any(|s| s.warned.contains(&f)))
        .filter_map(|&f| Some((used_up(body, body.face(f)?, moved)?, after)))
        .collect();
    Closure::events(body, used, body.resolution().zone().mm())
}

/// Where the closing face `face` closes beside the moved planes: at the longest of its edges
/// that touch none of theirs, which the event leaves where it is, between a moved face and the
/// face across it, or at a vertex away from them where it has no such edge.
fn used_up(body: &Brep, face: scx_brep::Face<'_>, moved: &Moving) -> Option<UsedUp> {
    if let Some((_, at, met)) = sliding_strip(body, face, moved, body.resolution().zone().mm()) {
        return Some(UsedUp {
            face: face.id(),
            at: [Mm::new(at.x), Mm::new(at.y), Mm::new(at.z)],
            met: met.to_vec(),
            asked: None,
        });
    }
    let by = |e: scx_brep::Edge<'_>| e.fins().map(|x| x.face).find(|&f| moved.contains(f));
    let mover = face.uses().find_map(|u| by(u.edge()))?;
    let near: BTreeSet<VertexId> = face
        .uses()
        .filter(|u| by(u.edge()).is_some())
        .flat_map(|u| [u.edge().start().id(), u.edge().end().id()])
        .collect();
    let mm = |p: Point3| [Mm::new(p.x), Mm::new(p.y), Mm::new(p.z)];
    let far = face
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| !near.contains(&e.start().id()) && !near.contains(&e.end().id()))
        .map(|e| ((e.end().point() - e.start().point()).length(), e))
        .reduce(|a, b| if b.0 > a.0 { b } else { a });
    if let Some((_, e)) = far {
        let across = e.fins().map(|x| x.face).find(|&f| f != face.id());
        return Some(UsedUp {
            face: face.id(),
            at: mm(e.middle()?),
            met: across.map_or_else(Vec::new, |g| vec![mover, g]),
            asked: None,
        });
    }
    let v = face
        .uses()
        .flat_map(|u| [u.edge().start(), u.edge().end()])
        .find(|v| !near.contains(&v.id()))?;
    Some(UsedUp {
        face: face.id(),
        at: mm(v.point()),
        met: Vec::new(),
        asked: None,
    })
}

/// The moved levels in request order for visiting and naming faces.
/// Look up membership in id order for every fin beside a level.
struct Moving {
    asked: Vec<FaceId>,
    sorted: Option<Vec<FaceId>>,
}

impl Moving {
    fn new(asked: Vec<FaceId>) -> Self {
        let sorted = (!asked.is_sorted()).then(|| {
            let mut ids = asked.clone();
            ids.sort_unstable();
            ids
        });
        Self { asked, sorted }
    }

    fn contains(&self, face: FaceId) -> bool {
        self.sorted
            .as_deref()
            .unwrap_or(&self.asked)
            .binary_search(&face)
            .is_ok()
    }
}

/// The asks as [`squeezed`] reads them: the asked faces that are levels, moved by their one
/// `distance`, and the others (a ball, a revolution), which move on after, on the body the
/// levels' events leave (row PF3839).
struct Split {
    distance: f64,
    levels: Vec<(FaceId, Level)>,
    others: Vec<(FaceId, Length)>,
}

/// `asks` split into levels and others ([`Split`]), `None` where no asked face is a level or
/// the levels are asked different distances.
fn split(body: &Brep, asks: &[(FaceId, Length)]) -> Option<Split> {
    let mut levels = Vec::with_capacity(asks.len());
    let mut others = Vec::new();
    for &(f, x) in asks {
        match outward_level(body, f) {
            Some(l) => levels.push((f, l, x.mm())),
            None => others.push((f, x)),
        }
    }
    let distance = levels.first()?.2;
    if levels.iter().any(|&(_, _, x)| x != distance) {
        return None;
    }
    Some(Split {
        distance,
        levels: levels.into_iter().map(|(f, l, _)| (f, l)).collect(),
        others,
    })
}

/// Whether a face of `faces`, which the levels' events delete, shares an edge with an asked
/// face that is no level (`others`). The events read the faces beside the moved levels as
/// staying, and the deletion extends a deleted face's neighbours over its place: an asked
/// face that is no level must be neither, so its move after is the one asked of it on the
/// body the events leave. Where one is, the events are not read and the asks are joined
/// as one move (the join's own route).
fn beside_others(body: &Brep, faces: &[FaceId], others: &[FaceId]) -> bool {
    !others.is_empty()
        && faces.iter().any(|&f| {
            others.contains(&f)
                || body.face(f).is_some_and(|face| {
                    face.uses()
                        .any(|u| u.edge().fins().any(|x| others.contains(&x.face)))
                })
        })
}

/// Whether an asked face that is no level (`others`) may reach the faces a landing changes,
/// as they stand on `after`, `before` less the faces `gone` (the landed planes and the faces
/// closing with them): the neighbours of `gone` on `before`, the face that stays among them,
/// which the deletion extends over their place (a sloped neighbour's run-on past its own
/// box included). An asked face reaches where its box on `after`, grown by its asked
/// distance and the touch allowance the full check reads between two faces
/// ([`coincidence_reach_3d`] at their accuracies and the largest coordinate either box
/// reaches), does not miss the box of those faces. A face with no box, or not on `after`,
/// reaches. Boxes only: a miss proves the others' moves after cannot come within the touch
/// allowance of the landing; a hit declines it.
///
/// Faces in the second ring (beside a neighbour of `gone`, beside no face of `gone`) are not
/// read: where one meets an extended neighbour at a small angle, its edge there may slide by
/// up to the landing's step over the sine of that angle, and an asked face that is no level
/// beside such an edge is not seen. Contrived (a lump on a second-ring face, near that edge);
/// noted, not guarded.
fn reaches_changed(
    before: &Brep,
    after: &Brep,
    gone: &[FaceId],
    others: &[(FaceId, Length)],
) -> bool {
    if others.is_empty() {
        return false;
    }
    let mut hull = Hull3d::EMPTY;
    let mut acc = Accuracy::ZERO;
    for &f in gone {
        let Some(face) = before.face(f) else {
            return true;
        };
        for g in face.uses().flat_map(|u| u.edge().fins().map(|x| x.face)) {
            if gone.contains(&g) {
                continue;
            }
            let Some(near) = after.face(g) else {
                return true;
            };
            let Some(b) = near.bounding_box() else {
                return true;
            };
            hull.add_extent(b);
            if let Some(a) = near.accuracy().filter(|&a| a > acc) {
                acc = a;
            }
        }
    }
    let Some(changed) = hull.finish() else {
        return true;
    };
    let res = after.resolution();
    others.iter().any(|&(f, d)| {
        let Some(face) = after.face(f) else {
            return true;
        };
        let Some(b) = face.bounding_box() else {
            return true;
        };
        let size = largest_coordinate(&b).max(largest_coordinate(&changed));
        let a = face.accuracy().unwrap_or(Accuracy::ZERO);
        let reach = coincidence_reach_3d(res, a, acc, size).mm();
        b.expanded(d.mm().abs() + reach)
            .is_none_or(|b| b.min_distance_squared(&changed) <= 0.0)
    })
}

/// The largest coordinate, in absolute value, that `e` reaches.
fn largest_coordinate(e: &Extent3d) -> f64 {
    [e.min(), e.max()]
        .iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0, |m: f64, x| m.max(x.abs()))
}

/// Whether `c` is a face that the move of `asks` closes on the way, as [`squeezed`] reads
/// the events: the asked faces that are levels moved by one distance ([`split`]), `c` not
/// asked, beside no asked face that is no level ([`beside_others`], where `squeezed` does
/// not read the events), and closing ([`closes_at`]) beside one of the levels on the move's
/// side (row PF3848).
pub fn closes(body: &Brep, asks: &[(FaceId, Length)], c: FaceId, stop: &Stop) -> bool {
    if asks.iter().any(|&(f, _)| f == c) {
        return false;
    }
    let Some(Split {
        distance,
        levels,
        others,
    }) = split(body, asks)
    else {
        return false;
    };
    let others: Vec<FaceId> = others.iter().map(|&(f, _)| f).collect();
    if beside_others(body, &[c], &others) {
        return false;
    }
    let moved = Moving::new(levels.iter().map(|&(f, _)| f).collect());
    let tol = body.resolution().zone().mm();
    let Some(face) = body.face(c) else {
        return false;
    };
    levels.iter().any(|&(f, l)| {
        face.uses().any(|u| u.edge().fins().any(|x| x.face == f))
            && closes_at_any(body, c, l, &moved, tol, stop).is_some_and(|k| {
                !k.meets_staying()
                    && k.height * distance > 0.0
                    // An arc between two moved planes closes only where the move reaches
                    // its closing, as `squeezed` takes it (`told` 0, [`Across::Between`]).
                    && (!matches!(k.across, Across::Between)
                        || k.height.abs() - distance.abs() <= k.told)
            })
    })
}

/// `faces` deleted from `body`, the neighbours extended to close the gap; a gap that does not
/// close is [`PassError::DoesNotClose`] naming `faces` and the `moved` faces.
///
/// # Errors
///
/// [`PassError::DoesNotClose`]; the deletion's defect or stop as [`PassError::Local`].
pub fn deleted<K>(
    body: &Brep,
    faces: &[FaceId],
    moved: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<K>, PassError> {
    crate::delete::delete_once(body, faces, cx)
        .map(Done::kind)
        .map_err(|e| match e {
            e @ (LocalError::Refused(_) | LocalError::Unsupported(_)) => {
                let Some(&closes) = faces.first() else {
                    return PassError::Local(e);
                };
                let mut named = faces.to_vec();
                named.extend(moved.iter().filter(|f| !faces.contains(f)));
                PassError::DoesNotClose {
                    faces: named,
                    closes,
                }
            }
            e => PassError::Local(e),
        })
}

/// `cut` with the sub-resolution steps its landing joined across recorded on its body and
/// named in its report (module docs).
fn stepped<K>(
    mut cut: Done<K>,
    steps: &[(Vec<FaceId>, Removed)],
    cx: &mut Cx<'_>,
) -> Result<Done<K>, PassError> {
    if steps.is_empty() {
        return Ok(cut);
    }
    // perf: only where a landing joined across a step under the resolution: one edit that
    // touches no entity (a record noted, the body finished again), after two sums of face
    // areas over the faces at the landing height (`step_records`): +0.2-0.8% of the op on
    // the step cases, PF3448.
    let mut draft = cut.body.edit();
    for (faces, removed) in steps {
        draft.note_removed(*removed);
        for &face in faces {
            cut.report.warnings.push(Warning {
                entity: Entity::Face(face),
                kind: WarningKind::FeatureRemoved { how: removed.how },
            });
        }
    }
    // Only the records change: no entity is touched, so the changes stand as they are.
    cut.body = draft
        .finish(cx.doc)
        .map_err(|un| PassError::Finish(un.cause))?
        .0;
    cut.report.warnings.sort();
    cut.report.warnings.dedup();
    Ok(cut)
}

/// The landing's lineage (row `PF3484`): each landed moved face is joined with the face that
/// stays on its plane, one face (the pin's `join_across_closed_walls` merges the two), so
/// the face that stays takes it in, as a merge, where the deletion that makes the landing
/// listed it removed. A consumer that follows the moved face (a blend on its edge put back
/// on the moved body, an application's data on it) then finds it in the face that stays.
/// A moved face joining several faces that stay, or a face that stays the deletion did not
/// keep, is left removed: its place is not one face's.
fn joined(faces: &mut EntityChanges<FaceId>, joins: &[(FaceId, Vec<FaceId>)]) {
    for (f, into) in joins {
        let [g] = into.as_slice() else { continue };
        let Ok(at) = faces.removed.binary_search(f) else {
            continue;
        };
        if faces.removed.binary_search(g).is_ok()
            || faces.merged.iter().any(|m| m.absorbed.contains(g))
            || faces.origins(*g).is_some()
        {
            continue;
        }
        faces.removed.remove(at);
        match faces.merged.binary_search_by(|m| m.survivor.cmp(g)) {
            Ok(i) => {
                if let Some(m) = faces.merged.get_mut(i)
                    && let Err(j) = m.absorbed.binary_search(f)
                {
                    m.absorbed.insert(j, *f);
                }
            }
            Err(i) => faces.merged.insert(
                i,
                Merge {
                    survivor: *g,
                    absorbed: vec![*f],
                    taken: Vec::new(),
                },
            ),
        }
    }
}

/// `cut` made after `prev`, their changes and reports composed.
fn then<K>(prev: Option<Done<K>>, cut: Done<K>) -> Done<K> {
    match prev {
        None => cut,
        Some(prev) => prev.then(cut),
    }
}

/// The moved planes that land and the faces to delete with them, where the move of the planes
/// `moved` by `distance` ends on faces that stay (the pin's `join_across_closed_walls`, with
/// `on_target` finding the faces on the new planes): a moved plane lands where a face beside
/// it closes at the distance itself, within the tolerances, against a face that stays in the
/// moved plane there ([`closes_at`], `meets_staying`), a pocket's floor raised to the top.
/// The local operation moves the plane there, squeezes out the faces that close and joins the
/// moved face with the face it meets, one face on one plane. That is the face that stays,
/// extended over the moved face's place to its neighbours extended to meet it, which is `body`
/// with the landing planes and the faces that close beside them at the distance deleted
/// ([`crate::delete_faces`]). The planes that do not land move on, on that body, and meet
/// the face that stays as the pin's do. `None` where no moved plane lands.
fn landing(body: &Brep, moved: &Moving, distance: f64, tol: f64) -> Option<Landing> {
    let mut landed = Vec::new();
    let mut gone = Vec::new();
    let mut misses = Misses::default();
    let mut steps = Vec::new();
    let mut joins = Vec::new();
    for &f in &moved.asked {
        let p = outward_plane(body, f)?;
        let mut meets = false;
        let mut closing_here = Vec::new();
        let (mut stays, mut left, mut warned) = (None, 0.0_f64, Vec::new());
        // the faces that stay that the moved plane joins
        let mut into: Vec<FaceId> = Vec::new();
        for u in body.face(f)?.uses() {
            for c in u.edge().fins().map(|x| x.face) {
                if moved.contains(c) {
                    continue;
                }
                let Some(closing) = misses.read(body, c, Level::Plane(p), || {
                    closes_at(body, c, p, moved, tol)
                }) else {
                    continue;
                };
                let gap = (closing.height.abs() - distance.abs()).abs();
                // Strictly under the tolerance across the face, to what the inputs tell apart:
                // a step of the zone itself stands (12-12 sub-resolution rule, at the zone it
                // stays; [`Closing::under`]).
                let at = closing.height * distance > 0.0 && closing.under(gap);
                if at {
                    // A face that stays facing the moved plane (a block's top lowered onto
                    // its bottom) is no landing: the solid between closes, the winding
                    // route's collapse.
                    if closing.meets_staying() && !closing.merges {
                        return None;
                    }
                    if closing.meets_staying() {
                        meets = true;
                        stays = Some(closing.height);
                        for &g in &closing.staying {
                            if !into.contains(&g) {
                                into.push(g);
                            }
                        }
                    }
                    if !closing_here.contains(&c) {
                        closing_here.push(c);
                        // A face left a height the inputs tell apart from none, under the
                        // tolerance: gone, each one named.
                        if gap > closing.told {
                            warned.push(c);
                        }
                        // the gap, read off rounded copies, is good to `told`
                        left = left.max(gap + closing.told);
                    }
                }
            }
        }
        if meets {
            landed.push(f);
            joins.push((f, into));
            gone.push(f);
            for c in closing_here {
                if !gone.contains(&c) {
                    gone.push(c);
                }
            }
            if let (false, Some(height)) = (warned.is_empty(), stays) {
                steps.push(Step {
                    plane: p,
                    height,
                    left,
                    warned,
                });
            }
        }
    }
    if landed.is_empty() {
        return None;
    }
    Some(Landing {
        all: landed.len() == moved.asked.len(),
        gone,
        steps,
        joins,
    })
}

/// What [`landing`] found: the faces to delete, whether every moved plane lands, each
/// moved plane's landing that joins across a step under the resolution, and each landed
/// moved plane with the faces that stay that it joins (one face on one plane: the moved
/// face is taken into the face that stays, [`joined`]).
struct Landing {
    all: bool,
    gone: Vec<FaceId>,
    steps: Vec<Step>,
    joins: Vec<(FaceId, Vec<FaceId>)>,
}

/// A moved plane `plane` landing on the faces that stay at `height` above it, where some
/// face it deletes (`warned`) is left a height the inputs tell apart from none: `left`
/// bounds every such height, read to what the inputs tell apart. A face closing past the
/// distance ([`first_closing`]) is a step at the moved plane's own height (`height` 0): the
/// plane gains its place.
struct Step {
    plane: Plane,
    height: f64,
    left: f64,
    warned: Vec<FaceId>,
}

/// Each step's warned faces and its record: the area replaced is the area the faces in the
/// landing plane gained from `before` to `after` (the face that stays extended over the
/// moved face's place and over the place of every face its neighbours ran on over, a sloped
/// neighbour's included, [`replaced_area`]), and the volume moved that area times `left`.
/// `None` where an area has no bound.
fn step_records(
    before: &Brep,
    after: &Brep,
    steps: &[Step],
    tol: f64,
) -> Option<Vec<(Vec<FaceId>, Removed)>> {
    steps
        .iter()
        .map(|s| {
            let area = replaced_area(before, after, s.plane, s.height, tol)?;
            Some((
                s.warned.clone(),
                Removed {
                    how: Removal::Collapsed,
                    area,
                    bound: area * s.left * (1.0 + gamma(1)),
                    owed: None,
                },
            ))
        })
        .collect()
}

/// An upper bound on the area the plane faces of `after` facing `p`'s way at `height` above
/// it cover beyond those of `before` (every such face of `before` stays, extended, in
/// `after`): the upper bound of `after`'s sum less the lower bound of `before`'s
/// ([`plane_face_area`]). `None` where a face's area has no bound.
fn replaced_area(before: &Brep, after: &Brep, p: Plane, height: f64, tol: f64) -> Option<f64> {
    let sum = |b: &Brep, upper: bool| -> Option<f64> {
        let mut s = 0.0;
        for face in b.faces().filter(|&g| in_landing_plane(g, p, height, tol)) {
            let (lo, hi) = plane_face_area(face)?;
            s += if upper { hi } else { lo };
        }
        Some(s)
    };
    let (gained, kept) = (sum(after, true)?, sum(before, false)?);
    // Each sum rounds once per term: at most gamma(n) of it, n the faces (a few).
    let n = after.faces().len() + before.faces().len();
    Some(((gained - kept) + gamma(n) * (gained + kept)).max(0.0))
}

/// Whether `g` is a plane face facing the way `p` does with every vertex at `height` above
/// `p`, each to its tolerance and its height's rounding ([`height`]).
fn in_landing_plane(g: scx_brep::Face<'_>, p: Plane, height_at: f64, tol: f64) -> bool {
    if !matches!(g.surface(), Surface::Plane(_)) {
        return false;
    }
    if outward_plane_of(g).is_none_or(|n| n.dot(p.normal) <= 0.0) {
        return false;
    }
    g.uses().all(|u| {
        let v = u.start();
        let acc = tol.max(v.accuracy().map_or(0.0, |r| r.acc.length().mm()));
        let (h, slack) = height(p, v.point(), acc);
        (h - height_at).abs() <= slack + tol
    })
}

/// Face `g`'s outward normal, where it is a plane with solid on one side.
fn outward_plane_of(g: scx_brep::Face<'_>) -> Option<Vec3> {
    let Surface::Plane(pl) = g.surface() else {
        return None;
    };
    let solid = |side| g.shell(side).region().is_solid();
    let z = pl.frame().z().as_vec();
    match (
        solid(scx_brep::FaceSide::Front),
        solid(scx_brep::FaceSide::Back),
    ) {
        (false, true) => Some(z),
        (true, false) => Some(-z),
        _ => None,
    }
}

/// Bounds `(lo, hi)` on the area of plane face `g`. Bounded by lines alone: the shoelace sum
/// of its loops (each use from its start vertex to its end, about the face's first vertex,
/// along the plane's normal), give or take its rounding and each vertex's recorded accuracy
/// times the lengths of its two edges. Any other edge: `(0, its uv box's area)` (a plane's uv
/// is its frame's, lengths kept). `None` where the box cannot be enclosed.
fn plane_face_area(g: scx_brep::Face<'_>) -> Option<(f64, f64)> {
    let Surface::Plane(pl) = g.surface() else {
        return None;
    };
    let lines = g.uses().all(|u| {
        matches!(
            u.edge().shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) && u.start().id() != u.end().id()
    });
    if !lines {
        let b = g.uv_box()?;
        let hi = b.x_interval().length() * b.y_interval().length() * (1.0 + gamma(4));
        return hi.is_finite().then_some((0.0, hi));
    }
    let z = pl.frame().z().as_vec();
    let o = g.uses().next()?.start().point();
    let (mut sum, mut mag, mut moved) = (0.0_f64, 0.0_f64, 0.0_f64);
    for u in g.uses() {
        let (s, e) = (u.start(), u.end());
        let (a, b) = (s.point() - o, e.point() - o);
        let c = a.cross(b);
        sum += c.dot(z);
        mag += (a.y * b.z).abs()
            + (a.z * b.y).abs()
            + (a.z * b.x).abs()
            + (a.x * b.z).abs()
            + (a.x * b.y).abs()
            + (a.y * b.x).abs();
        let acc = |v: scx_brep::Vertex<'_>| v.accuracy().map_or(0.0, |r| r.acc.length().mm());
        moved += (e.point() - s.point()).length() * (acc(s) + acc(e));
    }
    // Each term rounds its differences, products and sums (gamma(6) of its magnitudes,
    // with z's own rounding), and the sum once per term.
    let n = g.uses().count();
    let err = 0.5 * (gamma(8 + n) * mag) + moved;
    let area = 0.5 * sum.abs();
    Some(((area - err).max(0.0), area + err))
}

/// The faces that the move of the planes (or cylinders, [`Level`]) `moved` by `distance` closes first, at or short of
/// the distance by the tolerances ([`closes_at`]): every face whose closing height is the
/// first one, within the two faces' slacks, as the pin's pass to that height squeezes out
/// every face that closes there (four chamfers mitred round a floor close together, and one
/// deleted alone leaves its mitres against faces that are still there). Empty when none
/// closes on the way, when a moved face is neither a plane nor a cylinder, or when a moved plane meets a face
/// that stays before it, within the same tolerances: moved there, the moved face would merge
/// with the face that stays and the pin's next pass would carry both on.
///
/// A face that closes past the distance is one of them only where it would be left thinner
/// than the resolution, to what the inputs tell apart ([`Closing::under`], its width across;
/// one left the zone wide stays, as a landing's riser does, row PF3486). Where it is left
/// a height the inputs tell apart from none, it is gone with a warning and a record: each
/// such face is in `steps`, by the moved plane beside it, at that plane's own height (the
/// plane gains its place in the deletion, [`step_records`]). A cylinder's closing tells
/// nothing finer than its tolerance (`closes_at_level`): within it, it closes at the
/// distance.
fn first_closing(body: &Brep, moved: &Moving, distance: f64, tol: f64, stop: &Stop) -> Closings {
    let none = || Closings {
        faces: Vec::new(),
        steps: Vec::new(),
        after: 0.0,
    };
    let mut planes = Vec::with_capacity(moved.asked.len());
    for &f in &moved.asked {
        let Some(l) = outward_level(body, f) else {
            return none();
        };
        planes.push((f, l));
    }
    // Each closing face beside the moved planes: its height and slack, and where it closes
    // past the distance by more than the inputs tell apart, the moved plane and the height
    // it is left.
    let mut misses = Misses::default();
    let mut closing: Vec<Closer> = Vec::new();
    let mut stays: Option<f64> = None;
    for &(f, p) in &planes {
        let Some(face) = body.face(f) else {
            return none();
        };
        for u in face.uses() {
            for c in u.edge().fins().map(|x| x.face) {
                if moved.contains(c) {
                    continue;
                }
                let Some(k) =
                    misses.read(body, c, p, || closes_at_any(body, c, p, moved, tol, stop))
                else {
                    continue;
                };
                let (height, tolerance) = (k.height, k.tolerance);
                if height * distance <= 0.0 {
                    continue;
                }
                if k.meets_staying() {
                    let near = height.abs() - tolerance;
                    if stays.is_none_or(|x| near < x) {
                        stays = Some(near);
                    }
                    continue;
                }
                if closing.iter().any(|x| x.face == c) {
                    continue;
                }
                // the height left past the distance, good to `told`
                let gap = height.abs() - distance.abs();
                let warn = if gap <= k.told {
                    None
                } else if k.under(gap) {
                    match p {
                        Level::Plane(p) => Some((f, p, gap + k.told)),
                        Level::Cylinder { .. } => None,
                    }
                } else {
                    continue;
                };
                closing.push(Closer {
                    height: height.abs(),
                    tolerance,
                    face: c,
                    warn,
                });
            }
        }
    }
    let Some((first, slack)) = closing
        .iter()
        .min_by(|a, b| a.height.total_cmp(&b.height))
        .map(|x| (x.height, x.tolerance))
    else {
        return none();
    };
    if stays.is_some_and(|s| first >= s) {
        return none();
    }
    let mut out = none();
    out.after = first.min(distance.abs());
    // the steps, by the moved face beside them
    let mut by: Vec<FaceId> = Vec::new();
    for x in &closing {
        if x.height - first > slack + x.tolerance {
            continue;
        }
        let c = x.face;
        out.faces.push(c);
        let Some((f, plane, left)) = x.warn else {
            continue;
        };
        if let Some(i) = by.iter().position(|&g| g == f)
            && let Some(s) = out.steps.get_mut(i)
        {
            s.left = s.left.max(left);
            s.warned.push(c);
        } else {
            by.push(f);
            out.steps.push(Step {
                plane,
                height: 0.0,
                left,
                warned: vec![c],
            });
        }
    }
    out
}

/// A face closing beside a moved plane, as [`first_closing`] reads it: its height and slack,
/// and where it closes past the distance by more than the inputs tell apart, the moved face
/// beside it, its plane and the height it is left.
struct Closer {
    height: f64,
    tolerance: f64,
    face: FaceId,
    warn: Option<(FaceId, Plane, f64)>,
}

/// What [`first_closing`] found: the faces to delete, and the steps among them left past the
/// distance under the tolerance, each by the moved plane it is beside, at that plane's own
/// height.
struct Closings {
    faces: Vec<FaceId>,
    steps: Vec<Step>,
    /// How far along the move they close, no more than the distance.
    after: f64,
}

/// Face `f`'s plane with its normal turned out of the solid, `None` for a face that is not a
/// plane or has solid on both sides or neither.
fn outward_plane(body: &Brep, f: FaceId) -> Option<Plane> {
    let face = body.face(f)?;
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    Some(Plane {
        origin: pl.frame().origin(),
        normal: outward_plane_of(face)?,
    })
}

/// A face beside a moved plane that closes to nothing as the plane moves ([`closes_at`]):
/// the height along the plane's normal where it closes, the largest of its vertices' slacks,
/// the largest its height may be off by what the inputs cannot tell apart (a far vertex's
/// recorded accuracy and its height's rounding, with no floor at the zone), the faces that
/// stay that the moved plane meets there (`staying`, none where it meets none), and whether
/// every such face faces the way the moved plane does (the two merge; one facing it closes
/// the solid between), and the sine of the face's angle to the moved plane (1 for a riser
/// square to it), which turns a height left into the face's width across.
struct Closing {
    height: f64,
    tolerance: f64,
    told: f64,
    staying: Vec<FaceId>,
    merges: bool,
    across: Across,
}

/// How a closing face's height left past the distance turns into its width across
/// ([`Closing::under`]).
#[derive(Clone, Copy)]
enum Across {
    /// A plane face at the sine of its angle to the moved plane (1 for a riser square to it).
    Slope(f64),
    /// A cylinder face whose axis lies along the moved plane, its arc running from the moved
    /// plane to its far ruling without turning back: the circle's radius and the far ruling's
    /// height above the axis, along the move.
    Arc { radius: f64, far: f64 },
    /// A cylinder between moving planes ([`arc_between`]) or a flat
    /// strip ([`sliding_strip`]). Read only when the rails meet.
    Between,
}

impl Closing {
    /// Whether the face, closing `gap` past (or short of) the distance, read to `told`, would
    /// be left thinner than the resolution: its width across, the gap over the sine of its
    /// angle to the moved plane, strictly under the tolerance (12-12 sub-resolution rule: only
    /// a face that would leave an edge or face under the zone goes; one the zone wide stays).
    /// A riser square to the plane is as wide as it is tall; a 45 degree chamfer 1.41 times.
    /// The sine's own rounding (a cross product of unit normals) is taken off the far side, so
    /// a face at the zone stays.
    ///
    /// An arc's width is the chord from where the moved plane cuts it to its far ruling.
    /// Nothing after the passes reads an arc's span exactly (the replacement reads a line's,
    /// PF3449), so an arc is left only where its chord is proved past the tolerance: one not
    /// told apart from it is gone with the warning, never left for the check to refuse.
    fn under(&self, gap: f64) -> bool {
        match self.across {
            // A riser's height left is read exactly after the passes (its edges' spans,
            // PF3449): one the zone tall to the last bit stays. A sloped face's edge across is
            // where two rounded planes meet, which nothing reads exactly, so one not proved
            // past the zone goes, as an arc does.
            Across::Slope(sine) if sine < 1.0 => {
                gap - self.told < self.tolerance * sine * (1.0 + gamma(8))
            }
            Across::Slope(sine) => gap + self.told < self.tolerance * sine * (1.0 - gamma(8)),
            Across::Arc { radius, far } => {
                arc_chord(radius, far, gap, self.told).is_none_or(|(w, e)| w - e < self.tolerance)
            }
            // A short arc left between the two planes is the replacement's to read (row
            // PF4078): it builds it, or refuses where its ends pass.
            Across::Between => false,
        }
    }

    /// Whether the moved plane meets a face that stays where this face closes.
    fn meets_staying(&self) -> bool {
        !self.staying.is_empty()
    }
}

/// Vertex point `x`'s height above `p` along its normal, and how far it may be from a plane
/// at that height: its tolerance `acc` and a bound on the height's rounding (each difference
/// of coordinates rounded once, then three products and their sum, so at most gamma(5) of the
/// sum of the products' magnitudes).
fn height(p: Plane, x: Point3, acc: f64) -> (f64, f64) {
    let (n, d) = (p.normal, x - p.origin);
    let magnitude = n.x.abs() * d.x.abs() + n.y.abs() * d.y.abs() + n.z.abs() * d.z.abs();
    (n.dot(d), acc + gamma(5) * magnitude)
}

/// Within one walk of one body and set of moved faces, remember a planar neighbour
/// that did not close. A long side can border every tooth of a comb.
#[derive(Default)]
struct Misses(BTreeMap<FaceId, Plane>);

impl Misses {
    fn read(
        &mut self,
        body: &Brep,
        c: FaceId,
        level: Level,
        close: impl FnOnce() -> Option<Closing>,
    ) -> Option<Closing> {
        let Level::Plane(p) = level else {
            return close();
        };
        if self.0.get(&c).is_some_and(|&q| same_heights(p, q)) {
            return None;
        }
        let result = close();
        // A closing's rounding bound (`told`) uses the full origin, even along
        // the plane. Only the decision that a plane does not close can be reused.
        if result.is_none() && matches!(body.face(c)?.surface(), Surface::Plane(_)) {
            self.0.insert(c, p);
        }
        result
    }
}

/// Identical heights and slacks in [`height`]. An origin coordinate can differ
/// only where its product is zero and subtracting it from any finite coordinate
/// cannot overflow. The sign of a zero height does not affect the on-plane test.
fn same_heights(p: Plane, q: Plane) -> bool {
    let same = |a: f64, b: f64, n: f64| {
        a == b || (n == 0.0 && (f64::MAX + a.abs()).is_finite() && (f64::MAX + b.abs()).is_finite())
    };
    p.normal == q.normal
        && same(p.origin.x, q.origin.x, p.normal.x)
        && same(p.origin.y, q.origin.y, p.normal.y)
        && same(p.origin.z, q.origin.z, p.normal.z)
}

/// The height along `p`'s normal at which face `c`, beside a moved face on the plane `p`,
/// closes to nothing as that plane moves along its normal (the pin's `closes_at`). `c` is a
/// plane bounded by lines, each of its vertices on `p` or on the parallel plane at that
/// height (each to its own tolerance and the rounding of its height, [`height`]), with at
/// least one vertex on each. Every edge of it on `p` is an edge of a moved face, and no other
/// edge of it is. Then the face lies between the two planes, its far edges stay where they
/// are, and the moved plane at that height holds them: it closes to an edge where the moved
/// plane meets the face across. `None` for any other face. Where a face across a far edge is
/// a plane lying in the moved plane at that height (a pocket's top beside its wall, the floor
/// raised to the top), the move meets a face that stays there and the faces would merge:
/// the closing is marked `meets_staying`, no event, and a bound for the events beyond it.
fn closes_at(body: &Brep, c: FaceId, p: Plane, moved: &Moving, tol: f64) -> Option<Closing> {
    let face = body.face(c)?;
    let arc = match face.surface() {
        Surface::Plane(_) => false,
        Surface::Cylinder(cy) => {
            if let Some(k) = arc_between(body, face, cy, p, moved, tol) {
                return Some(k);
            }
            true
        }
        _ => return None,
    };
    let recorded = |v: scx_brep::Vertex<'_>| v.accuracy().map_or(0.0, |r| r.acc.length().mm());
    let acc = |v: scx_brep::Vertex<'_>| tol.max(recorded(v));
    let mut far: Vec<(f64, f64)> = Vec::new();
    let mut told = 0.0_f64;
    let mut far_edges = Vec::new();
    let mut tolerance = 0.0_f64;
    let mut on_p = false;
    for u in face.uses() {
        let e = u.edge();
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => {}
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            } if arc => {}
            _ => return None,
        }
        let mut ends_far = 0;
        for v in [e.start(), e.end()] {
            let (h, slack) = height(p, v.point(), acc(v));
            tolerance = tolerance.max(acc(v));
            if h.abs() > slack {
                ends_far += 1;
                far.push((h, slack));
                // The vertex and the plane are rounded copies of their places: two
                // constructions of one height differ by that much too.
                let size = [v.point(), p.origin]
                    .iter()
                    .map(|q| q.x.abs().max(q.y.abs()).max(q.z.abs()))
                    .fold(0.0, f64::max);
                told =
                    told.max(height(p, v.point(), recorded(v)).1 + rounding_of_copies(size).mm());
            } else {
                on_p = true;
            }
        }
        let beside_moved = e.fins().any(|x| moved.contains(x.face));
        if beside_moved != (ends_far == 0) {
            if !arc && beside_moved {
                return sliding_strip(body, face, moved, tol).map(|s| s.0);
            }
            return None;
        }
        if ends_far == 2 {
            far_edges.push(e.id());
        }
    }
    let &(top, top_slack) = far.iter().max_by(|x, y| x.0.abs().total_cmp(&y.0.abs()))?;
    let at_top = |(h, slack): (f64, f64)| (h - top).abs() <= slack + top_slack;
    if !on_p || !far.iter().all(|&x| at_top(x)) {
        return None;
    }
    let mut staying = Vec::new();
    let mut merges = true;
    for e in far_edges {
        for g in body.edge(e)?.fins().map(|x| x.face) {
            let Some(gf) = body.face(g) else { continue };
            if g == c || !matches!(gf.surface(), Surface::Plane(_)) {
                continue;
            }
            let in_moved_plane = gf.uses().all(|x| {
                let e = x.edge();
                [e.start(), e.end()]
                    .into_iter()
                    .all(|v| at_top(height(p, v.point(), acc(v))))
            });
            if in_moved_plane {
                if !staying.contains(&g) {
                    staying.push(g);
                }
                merges &= outward_plane(body, g).is_some_and(|q| q.normal.dot(p.normal) > 0.0);
            }
        }
    }
    let across = match face.surface() {
        Surface::Plane(cp) => {
            Across::Slope(cp.frame().z().as_vec().cross(p.normal).length().min(1.0))
        }
        Surface::Cylinder(cy) => arc_across(face, cy, p, top, tol)?,
        _ => return None,
    };
    Some(Closing {
        height: top,
        tolerance,
        told,
        staying,
        merges,
        across,
    })
}

/// Cross product of stored normals with each operation rounded out.
fn strip_cross(a: Vec3, b: Vec3) -> [Ivl; 3] {
    let [x, y, z] = [a.x, a.y, a.z].map(Ivl::from);
    let [u, v, w] = [b.x, b.y, b.z].map(Ivl::from);
    [y * w - z * v, z * u - x * w, x * v - y * u]
}

/// Enclose the height on the stored plane even at a distant origin.
fn strip_level(p: Plane, q: Point3) -> Ivl {
    use scx_num::expansion::Expansion;
    let term = |a, b, n| Expansion::difference(a, b).mul(&Expansion::of(n));
    term(q.x, p.origin.x, p.normal.x)
        .add(&term(q.y, p.origin.y, p.normal.y))
        .add(&term(q.z, p.origin.z, p.normal.z))
        .enclosure()
}

/// Follow a tip on the moving rail. Its displacement solves
/// n.delta=0, p.delta=h, c.delta=d, less each initial residual.
/// A small residual on the end plane does not bound the shift along
/// a nearly parallel rail. Enclose the intersection, including the
/// division by c.(n cross p), around the nominal translated point.
fn strip_tip(
    (v, acc): (Point3, f64),
    [n, p, c]: [Plane; 3],
    rail: [Ivl; 3],
    h: Ivl,
    moving: bool,
    tol: f64,
) -> Option<(Point3, f64)> {
    let [a, b, d] = rail;
    let rate = a * Ivl::from(c.normal.x) + b * Ivl::from(c.normal.y) + d * Ivl::from(c.normal.z);
    let [i, j, k] = strip_cross(c.normal, n.normal);
    let [r, s, t] = strip_cross(p.normal, c.normal);
    let [rn, rp, rc] = [n, p, c].map(|plane| strip_level(plane, v) + Ivl::new(-acc, acc));
    let at = |x: f64, off: Ivl, across: Ivl, along: Ivl| {
        let travel = if moving { across + along } else { across };
        let q = Ivl::from(x) + h * travel / rate;
        let error = (rn * off + rp * across + rc * along) / rate;
        (q.mid(), q.hull(q - error))
    };
    let point = [at(v.x, r, i, a), at(v.y, s, j, b), at(v.z, t, k, d)];
    if !point.iter().all(|(x, q)| x.is_finite() && q.is_finite()) {
        return None;
    }
    let error = norm3_upper(point.map(|(x, q)| (q - Ivl::from(x)).mag()));
    (error <= tol).then(|| (Point3::from_array(point.map(|(x, _)| x)), error))
}

/// A flat strip whose side or end planes move together. In its own plane
/// the two rails are parallel lines. A moving end slides their tips along
/// the lines, without changing their separation. If both sides move, add
/// the two speeds across the strip (each is the reciprocal of the sine
/// of the angle to its support). The ends must still bound a segment
/// when the rails meet. Return its middle for the closure record.
fn sliding_strip(
    body: &Brep,
    face: scx_brep::Face<'_>,
    moved: &Moving,
    tol: f64,
) -> Option<(Closing, Point3, [FaceId; 2])> {
    if moved.asked.len() < 2 || face.loops().len() != 1 || face.uses().take(5).count() != 4 {
        return None;
    }
    let strip = outward_plane(body, face.id())?;
    let n = strip.normal;
    let mut sides = Vec::with_capacity(4);
    for u in face.uses() {
        let edge = u.edge();
        if !matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) || edge.fins().len() != 2
            || u.start().edges().take(4).count() != 3
        {
            return None;
        }
        let id = edge.fins().find(|f| f.face != face.id())?.face;
        sides.push((id, u.start(), outward_plane(body, id)?));
    }
    if sides.iter().filter(|s| moved.contains(s.0)).count() < 2 {
        return None;
    }
    for _ in 0..4 {
        sides.rotate_left(1);
        let [(a, lo, p), (end, hi, r), (b, top, q), (start, base, s)] = sides[..] else {
            return None;
        };
        if !moved.contains(a)
            || a == b
            || start == end
            || p.normal.dot(n) <= TANGENT_ANGLE
            || q.normal.dot(n) <= TANGENT_ANGLE
        {
            continue;
        }
        let Some(axis) = n.cross(p.normal).normalized() else {
            continue;
        };
        let axis = *axis;
        let x = axis.cross(n);
        let sa = p.normal.dot(x);
        let sb = -q.normal.dot(x);
        if sa <= TANGENT_ANGLE
            || sb <= TANGENT_ANGLE
            || q.normal.dot(axis).abs() > gamma(16)
            || r.normal.dot(axis) * s.normal.dot(axis) >= 0.
        {
            continue;
        }
        let share = if moved.contains(b) {
            sb / (sa + sb)
        } else {
            1.
        };
        let measure = |v: scx_brep::Vertex<'_>| {
            let point = v.point();
            let size = [point, p.origin]
                .into_iter()
                .flat_map(|u| [u.x.abs(), u.y.abs(), u.z.abs()])
                .fold(0., f64::max);
            let (h, error) = height(
                p,
                point,
                v.accuracy().map_or(0., |acc| acc.acc.length().mm()),
            );
            (h, error + rounding_of_copies(size).mm())
        };
        let (h0, e0) = measure(base);
        let (h1, e1) = measure(top);
        if (h0 - h1).abs() > e0 + e1 || h0.abs() <= tol || h1.abs() <= tol || h0 * h1 <= 0. {
            continue;
        }
        let width = if h0.abs() > h1.abs() { h0 } else { h1 };
        let travel = share * width;
        // The common normalisation of the two speeds cancels.
        let rail = strip_cross(n, p.normal);
        let fraction = if moved.contains(b) {
            let [a, b, c] = rail;
            let [i, j, k] = strip_cross(q.normal, n);
            let across = a * i + b * j + c * k;
            across / (a.square() + b.square() + c.square() + across)
        } else {
            Ivl::from(1.)
        };
        // A far origin along the rail can cancel most of the height.
        // Enclose both levels using exact dot products on stored data,
        // including the actual rounded travel used by the event.
        let dh = strip_level(p, base.point()).hull(strip_level(p, top.point()));
        let height_range = (fraction * dh).hull(Ivl::from(travel));
        // The allowance for two rounded copies includes coordinates
        // along the rail. At a far origin it may exceed the zone. In
        // that case do not use it to identify contact. Instead enclose
        // the travel from both stored levels and their recorded errors.
        // Leave room for both the travel error and the largest shortfall
        // that would be accepted as contact.
        let mut told = share * e0.max(e1);
        if told > tol {
            let acc = |v: scx_brep::Vertex<'_>| v.accuracy().map_or(0., |r| r.acc.length().mm());
            let slack = acc(base).max(acc(top));
            let exact = fraction * (dh + Ivl::new(-slack, slack));
            let error = exact - Ivl::from(travel);
            if !error.is_finite() || 2. * error.mag() > tol {
                continue;
            }
            told = error.mag();
        }
        let tip = |v: scx_brep::Vertex<'_>, id, cap: Plane| {
            if cap.normal.dot(axis).abs() <= TANGENT_ANGLE {
                return None;
            }
            strip_tip(
                (v.point(), v.accuracy().map_or(0., |r| r.acc.length().mm())),
                [strip, p, cap],
                rail,
                height_range,
                moved.contains(id),
                tol,
            )
        };
        let Some((u, ue)) = tip(lo, start, s) else {
            continue;
        };
        let Some((v, ve)) = tip(hi, end, r) else {
            continue;
        };
        let span = (v - u).dot(axis);
        let far = if moved.contains(b) { travel } else { 0. };
        if !span.is_finite()
            || span.abs() <= tol + ue + ve
            || span * (hi.point() - lo.point()).dot(axis) <= 0.
            || span * (top.point() - base.point()).dot(axis) <= 0.
            || [u, v]
                .iter()
                .any(|&point| (height(q, point, 0.).0 - far).abs() > tol)
        {
            continue;
        }
        let closing = Closing {
            height: travel,
            tolerance: tol,
            told,
            staying: Vec::new(),
            merges: false,
            across: Across::Between,
        };
        return Some((closing, u + (v - u) * 0.5, [a, b]));
    }
    None
}

/// A cylinder face `face` closing at `top` above the moved plane `p` ([`closes_at`]), read
/// as an arc ([`Across::Arc`]): its axis along the plane (square to its normal, to the
/// rounding of two unit vectors), and the arc running from the plane to its far ruling on one
/// side of the axis, its height rising all the way (the face's vertices and the midpoint of
/// each of its circles strictly on one side of the axis, across the move, and each midpoint
/// between the plane and `top`: three points of a circle on one half of it, the middle one
/// between the others in height, have the arc through them on that half). `None` for any
/// other cylinder face.
fn arc_across(
    face: scx_brep::Face<'_>,
    cy: &scx_surface::Cylinder,
    p: Plane,
    top: f64,
    tol: f64,
) -> Option<Across> {
    let axis = cy.frame().z().as_vec();
    if axis.dot(p.normal).abs() > gamma(4) {
        return None;
    }
    let origin = cy.frame().origin();
    let side = axis.cross(p.normal);
    // along the move: heights above `p` times the move's sign
    let sign = top.signum();
    let (centre, centre_slack) = height(p, origin, 0.0);
    let lateral = |x: Point3| side.dot(x - origin);
    let mut sides = 0.0_f64;
    for u in face.uses() {
        let e = u.edge();
        let mut points = vec![e.start().point(), e.end().point()];
        if let EdgeShape::Curve {
            curve: curve @ Curve::Circle(_),
            interval,
        } = e.shape()
        {
            let mid = curve.point(interval.mid());
            let (h, slack) = height(p, mid, tol);
            if !(sign * h > slack && sign * (top - h) > slack) {
                return None;
            }
            points.push(mid);
        }
        for x in points {
            let t = lateral(x);
            if t.abs() <= tol + gamma(8) * (x - origin).length() || t * sides < 0.0 {
                return None;
            }
            sides = t;
        }
    }
    let far = sign * (top - centre);
    let radius = cy.radius().mm();
    (far.abs() + centre_slack < radius).then_some(Across::Arc { radius, far })
}

/// A cylinder face `face` between two moved planes, one of them `p` ([`closes_at`]), read as
/// the arc the two planes close together (row PF4078): its axis along both planes, each of
/// its lines an edge of one of the two moved faces (one each), each of its circles beside
/// faces that stay, and the corner where the two planes meet outside the circle on the arc's
/// side, both planes' solid sides holding the arc's middles. Both planes move by the one
/// distance, so the corner where they meet runs along a line square to the axis; the arc
/// closes where that corner reaches the circle, the nearer of the two places it crosses it
/// (both lie the same way along the move, the corner starting outside). Deleted there, the
/// two planes extended meet at the corner, which the whole move carries inside the circle:
/// the arc closed on the way. The height is the distance the corner reaches the circle at,
/// along each plane's normal alike. `None` for any other face, and for an arc tangent to
/// either plane along its line ([`tangent_along`]: a fillet between two flats, or a rounded
/// profile's corner): the planes moved in cut that round rather than close an arc, and the
/// move refuses it as a blend's (`TouchesBlend`, ruling F) where the offset reblends it, as
/// before this reading (row PF4078 review). A move short of the closing
/// leaves the arc for the replacement ([`Across::Between`]); the closing is taken only at or
/// short of the distance (`told` 0), so the decision is the solve's own reading at its
/// rounding, either side of which the corner lies within it of the circle.
fn arc_between(
    body: &Brep,
    face: scx_brep::Face<'_>,
    cy: &scx_surface::Cylinder,
    p: Plane,
    moved: &Moving,
    tol: f64,
) -> Option<Closing> {
    let recorded = |v: scx_brep::Vertex<'_>| v.accuracy().map_or(0.0, |r| r.acc.length().mm());
    let (axis, o, radius) = (
        cy.frame().z().as_vec(),
        cy.frame().origin(),
        cy.radius().mm(),
    );
    let mut planes: Vec<(FaceId, Plane)> = Vec::with_capacity(2);
    let mut mids = Vec::new();
    let mut tolerance = 0.0_f64;
    for u in face.uses() {
        let e = u.edge();
        for v in [e.start(), e.end()] {
            tolerance = tolerance.max(tol.max(recorded(v)));
        }
        let beside: Vec<FaceId> = e
            .fins()
            .map(|x| x.face)
            .filter(|&g| g != face.id() && moved.contains(g))
            .collect();
        match e.shape() {
            EdgeShape::Curve {
                curve: line @ Curve::Line(_),
                interval,
            } => {
                let [g] = beside[..] else { return None };
                if planes.iter().any(|&(h, _)| h == g) {
                    return None;
                }
                let plane = outward_plane(body, g)?;
                // A plane tangent to the cylinder along the line (a blend's rail, or a
                // rounded profile's tangent edge) does not cut it: moved in, it cuts the
                // round, which is the round's, not a closing arc's (the move's blend check,
                // the offset's reblend).
                if tangent_along(o, axis, line.point(interval.min()), plane.normal) {
                    return None;
                }
                planes.push((g, plane));
            }
            EdgeShape::Curve {
                curve: curve @ Curve::Circle(_),
                interval,
            } if beside.is_empty() => mids.push(curve.point(interval.mid())),
            _ => return None,
        }
    }
    let [(_, p1), (_, p2)] = planes[..] else {
        return None;
    };
    let same = |q: Plane| (q.normal - p.normal).length() <= gamma(4);
    if mids.is_empty() || !(same(p1) || same(p2)) {
        return None;
    }
    let (n1, n2) = (p1.normal, p2.normal);
    if n1.dot(axis).abs() > gamma(4) || n2.dot(axis).abs() > gamma(4) {
        return None;
    }
    // In the plane square to the axis, from the axis: `s` along `n1`, `t` along `e2`.
    let e2 = axis.cross(n1);
    let (c, sn) = (n2.dot(n1), n2.dot(e2));
    if sn.abs() <= gamma(8) {
        return None;
    }
    let (h1, h2) = (n1.dot(p1.origin - o), n2.dot(p2.origin - o));
    // the corner at move `d`: s = h1 + d, t = t0 + d (1 - c) / sn
    let t0 = (h2 - c * h1) / sn;
    let w = (1.0 - c) / sn;
    // |corner|^2 - r^2 = a d^2 + b d + k
    let a = 1.0 + w * w;
    let b = 2.0 * (h1 + t0 * w);
    let k = h1 * h1 + t0 * t0 - radius * radius;
    if k <= 0.0 {
        return None;
    }
    // the arc's middles on the corner's side of the axis, inside both planes
    for m in &mids {
        let q = *m - o;
        if n1.dot(q) * h1 + e2.dot(q) * t0 <= 0.0
            || n1.dot(*m - p1.origin) >= 0.0
            || n2.dot(*m - p2.origin) >= 0.0
        {
            return None;
        }
    }
    let disc = b * b - 4.0 * a * k;
    if disc < 0.0 {
        return None;
    }
    // the two roots without cancelling; both lie the same way (their product k / a > 0)
    let q = -0.5 * (b + b.signum() * disc.sqrt());
    let (r1, r2) = (q / a, k / q);
    let height = if r1.abs() <= r2.abs() { r1 } else { r2 };
    height.is_finite().then_some(Closing {
        height,
        tolerance,
        told: 0.0,
        staying: Vec::new(),
        merges: true,
        across: Across::Between,
    })
}

/// Whether a plane of unit normal `n` along the axis `axis` through `o` is tangent to the
/// cylinder about it at its ruling through `x`: the normal along the radius there, within
/// [`TANGENT_ANGLE`] (the angle the move reads a blend's tangent edge at,
/// [`crate::move_faces`]) and the rounding of the radius's direction. The plane and the
/// cylinder are along one ruling, so the angle is the same all along it.
fn tangent_along(o: Point3, axis: Vec3, x: Point3, n: Vec3) -> bool {
    let d = x - o;
    let radial = d - axis * axis.dot(d);
    let (rho, err) = axis_distance(o, axis, x);
    if rho <= err {
        return false;
    }
    radial.cross(n).length() <= rho * (TANGENT_ANGLE + gamma(8)) + err
}

/// The chord of a circle of `radius` from the point at `far` above its centre (along the
/// move) to the point on the same side `gap` lower, and a bound on its error where the
/// heights are read to `told`; `None` where the lower point is off the circle.
fn arc_chord(radius: f64, far: f64, gap: f64, told: f64) -> Option<(f64, f64)> {
    let cut = far - gap;
    let r2 = radius * radius;
    let (lf, lc) = (r2 - far * far, r2 - cut * cut);
    if lf <= 0.0 || lc <= 0.0 {
        return None;
    }
    let (lf, lc) = (lf.sqrt(), lc.sqrt());
    // the lateral step, the difference of the two square roots taken without cancelling
    let step = gap * (far + cut) / (lf + lc);
    let chord = fmath::hypot(gap, step);
    // the heights' error carried through the slope of the circle there, the squares'
    // rounding through the roots, and the chord's own few roundings
    let low = lf.min(lc);
    let err =
        told * (1.0 + far.abs().max(cut.abs()) / low) + gamma(4) * r2 / low + gamma(12) * chord;
    Some((chord, err))
}

/// A moved face's surface as a family of levels, each the surface moved by a distance along
/// the face's outward normal (the pin's `Level`, #26099): a plane, or a cylinder about the
/// axis through `origin` along the unit `axis`, of radius `radius`, whose outward normal
/// points away from the axis (`sign` 1) or toward it (-1). A cylinder moved by `e` and then
/// by `d - e` is the cylinder of radius `r ± d`, as a plane moved twice is the plane moved by
/// the sum, so a closing on the way only splits the move in two.
#[derive(Clone, Copy)]
enum Level {
    /// A moved plane.
    Plane(Plane),
    /// A moved cylinder.
    Cylinder {
        origin: Point3,
        axis: Vec3,
        radius: f64,
        sign: f64,
    },
}

/// Face `f`'s levels ([`Level`]): its plane ([`outward_plane`]) or its cylinder with the
/// side its solid lies on; `None` for any other face, or one with solid on both sides or
/// neither.
fn outward_level(body: &Brep, f: FaceId) -> Option<Level> {
    if let Some(p) = outward_plane(body, f) {
        return Some(Level::Plane(p));
    }
    let face = body.face(f)?;
    let Surface::Cylinder(c) = face.surface() else {
        return None;
    };
    let solid = |side| face.shell(side).region().is_solid();
    // the surface's own normal points away from the axis for a forward cylinder
    let own = c.sense().sign();
    let sign = match (
        solid(scx_brep::FaceSide::Front),
        solid(scx_brep::FaceSide::Back),
    ) {
        (false, true) => own,
        (true, false) => -own,
        _ => return None,
    };
    Some(Level::Cylinder {
        origin: c.frame().origin(),
        axis: c.frame().z().as_vec(),
        radius: c.radius().mm(),
        sign,
    })
}

/// The distance from the axis of a cylinder's levels to `x`, and a bound on its rounding (the
/// difference, its part along the axis taken off, the length: each a few roundings of
/// magnitudes at most `|x - origin|`).
fn axis_distance(origin: Point3, axis: Vec3, x: Point3) -> (f64, f64) {
    let d = x - origin;
    let perp = d - axis * axis.dot(d);
    let mag = d.x.abs() + d.y.abs() + d.z.abs();
    (perp.length(), gamma(12) * mag)
}

/// Vertex point `x`'s level (the distance the surface moves along its outward normal to reach
/// it) and how far it may be from it: its tolerance `acc` and the level's rounding.
fn level_height(l: Level, x: Point3, acc: f64) -> (f64, f64) {
    match l {
        Level::Plane(p) => height(p, x, acc),
        Level::Cylinder {
            origin,
            axis,
            radius,
            sign,
        } => {
            let (rho, err) = axis_distance(origin, axis, x);
            (sign * (rho - radius), acc + err + gamma(1) * radius)
        }
    }
}

/// [`closes_at`] on the levels `l` of the moved face it is beside.
fn closes_at_any(
    body: &Brep,
    c: FaceId,
    l: Level,
    moved: &Moving,
    tol: f64,
    stop: &Stop,
) -> Option<Closing> {
    match l {
        Level::Plane(p) => closes_at(body, c, p, moved, tol),
        Level::Cylinder { .. } => closes_at_level(body, c, l, moved, tol, stop),
    }
}

/// The lowest and the highest level ([`level_height`]) along edge `e`'s curve over its
/// interval, each with its slack, for a cylinder's levels ([`curve_level_range`]). `None` for
/// a collapsed edge or another level.
fn edge_level_range(
    e: scx_brep::Edge<'_>,
    l: Level,
    acc: f64,
    stop: &Stop,
) -> Option<[(f64, f64); 2]> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    curve_level_range(curve, *interval, l, acc, stop)
}

/// The lowest and the highest level ([`level_height`]) along `curve` over `interval`, each
/// with its slack, for a cylinder's levels (the pin's `edge_level_range`): a level is the
/// distance from the axis less the radius, so its extremes along the curve are the
/// distance's, at the ends or where the distance seen along the axis is stationary. In closed
/// form for a line (its nearest approach to the axis) and a circle about a line along the
/// axis (the two points in line with the axis and its centre); for any other curve by the
/// certified search for the nearest and farthest points seen along the axis
/// ([`Curve::point_solve`], [`PointQuery::Projected`], the pin's `ProjectedMinimize` and
/// `ProjectedMaximize`). `None` for another level, or where the search fails or is stopped
/// (the event declined, as the pin declines it where its solve fails; a stop is then caught
/// by the pass's own check).
fn curve_level_range(
    curve: &Curve,
    interval: scx_num::extent1d::Extent1d,
    l: Level,
    acc: f64,
    stop: &Stop,
) -> Option<[(f64, f64); 2]> {
    let Level::Cylinder { origin, axis, .. } = l else {
        return None;
    };
    let interval = &interval;
    let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
    let mut at: Vec<Point3> = vec![a, b];
    match curve {
        Curve::Line(_) => {
            let v = b - a;
            let vp = v - axis * axis.dot(v);
            let ap = (a - origin) - axis * axis.dot(a - origin);
            let vv = vp.dot(vp);
            if vv > 0.0 {
                let s = -ap.dot(vp) / vv;
                if s > 0.0 && s < 1.0 {
                    at.push(a + v * s);
                }
            }
        }
        Curve::Circle(k) => {
            let z = k.frame().z().as_vec();
            // its plane square to the axis, within rounding: two unit vectors (each within a
            // rounding or two of length one) and their dot product's own three roundings
            if (z.dot(axis).abs() - 1.0).abs() > gamma(6) {
                solved(curve, *interval, origin, axis, acc, stop, &mut at)?;
                return Some(extremes(at, l, origin, acc));
            }
            let o = k.frame().origin();
            let cp = (o - origin) - axis * axis.dot(o - origin);
            let (x, y) = (k.frame().x().as_vec(), k.frame().y().as_vec());
            // the angle's sense on the circle's own frame
            let turn = (k.point(core::f64::consts::FRAC_PI_2) - o).dot(y).signum();
            let (lo, hi) = (interval.min(), interval.max());
            for s in [1.0, -1.0] {
                // the point of the circle along `±cp` from its centre (any point when the
                // centre is on the axis: every distance is the radius)
                let t0 = fmath::atan2(turn * s * cp.dot(y), s * cp.dot(x));
                let tau = core::f64::consts::TAU;
                let mut t = t0 + tau * ((lo - t0) / tau).floor();
                while t < lo {
                    t += tau;
                }
                if t < hi {
                    at.push(k.point(t));
                }
            }
        }
        _ => solved(curve, *interval, origin, axis, acc, stop, &mut at)?,
    }
    Some(extremes(at, l, origin, acc))
}

/// The least and greatest level ([`level_height`]) over the points `at`, each with its slack.
fn extremes(at: Vec<Point3>, l: Level, origin: Point3, acc: f64) -> [(f64, f64); 2] {
    let mut lo = (f64::INFINITY, 0.0);
    let mut hi = (f64::NEG_INFINITY, 0.0);
    for x in at {
        let (h, slack) = level_height(l, x, acc);
        // the closed form's own rounding: the edge's points within their accuracy
        let slack = slack + gamma(16) * (x - origin).length();
        if h < lo.0 {
            lo = (h, slack);
        }
        if h > hi.0 {
            hi = (h, slack);
        }
    }
    [lo, hi]
}

/// The points of `curve` over `interval` nearest to and farthest from the axis through
/// `origin` along `axis`, seen along it, pushed to `at` ([`curve_level_range`]); `None` where
/// the search fails or is stopped.
fn solved(
    curve: &Curve,
    interval: scx_num::extent1d::Extent1d,
    origin: Point3,
    axis: Vec3,
    acc: f64,
    stop: &Stop,
    at: &mut Vec<Point3>,
) -> Option<()> {
    let view = axis.normalized()?;
    for farthest in [false, true] {
        let query = PointQuery::Projected {
            at: origin,
            view,
            farthest,
        };
        // O(the curve's pieces): one certified zero search, as the pin's solve.
        let found = curve
            .point_solve(interval, query, acc, &mut Budget::unlimited(), stop)
            .ok()?;
        for a in found {
            match a.at {
                Zero::At(t) | Zero::Near(t) => at.push(curve.point(t)),
                Zero::Along(run) => at.extend([run.min(), run.max()].map(|t| curve.point(t))),
            }
        }
    }
    Some(())
}

/// [`closes_at`] for a moved face on a cylinder ([`Level`], the pin's `closes_at_level`,
/// #26099). Face `c` beside it, on any surface, closes to nothing at the level `top` when
/// each of its edges either has both ends on the moved surface and is an edge of a moved
/// face, or is no edge of one; its vertices off the moved surface all lie on the level
/// `top`; every edge with both ends there lies on that level along its length; and every
/// edge lies between the moved surface and that level along its length (its extreme levels
/// in closed form, [`edge_level_range`]). A notch's ceiling beside the moved wall, whose one
/// corner off the wall is where the notch's two walls cross, closes to that corner; the
/// notch's wall beside it closes to the line where the two walls cross. Where a face across
/// an edge on the level `top` has every vertex on that level, the closing is marked
/// `meets_staying`. `None` for any other face.
///
/// The face's interior is not solved: a face whose edges all lie in the band but which bulges
/// past the level `top` between them is taken as closing there. As in the pin that costs at
/// most a refusal, never a wrong body: the deletion that takes it out
/// ([`crate::delete_faces`]) and the move after are each checked.
fn closes_at_level(
    body: &Brep,
    c: FaceId,
    l: Level,
    moved: &Moving,
    tol: f64,
    stop: &Stop,
) -> Option<Closing> {
    let face = body.face(c)?;
    let acc = |v: scx_brep::Vertex<'_>| tol.max(v.accuracy().map_or(0.0, |r| r.acc.length().mm()));
    let mut far: Vec<(f64, f64)> = Vec::new();
    let mut tolerance = 0.0_f64;
    let mut on = false;
    let mut edges = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        let mut ends_far = 0;
        let mut e_acc = 0.0_f64;
        for v in [e.start(), e.end()] {
            let (h, slack) = level_height(l, v.point(), acc(v));
            tolerance = tolerance.max(acc(v));
            e_acc = e_acc.max(acc(v));
            if h.abs() > slack {
                ends_far += 1;
                far.push((h, slack));
            } else {
                on = true;
            }
        }
        let beside_moved = e.fins().any(|x| moved.contains(x.face));
        if beside_moved && ends_far != 0 {
            return None;
        }
        edges.push((e, ends_far, e_acc));
    }
    let &(top, top_slack) = far.iter().max_by(|x, y| x.0.abs().total_cmp(&y.0.abs()))?;
    let at_top = |(h, slack): (f64, f64)| (h - top).abs() <= slack + top_slack;
    if !on || !far.iter().all(|&x| at_top(x)) {
        return None;
    }
    let (band_lo, band_hi) = if top > 0.0 { (0.0, top) } else { (top, 0.0) };
    let mut top_edges = Vec::new();
    for (e, ends_far, e_acc) in edges {
        if e.fins().any(|x| moved.contains(x.face)) {
            continue;
        }
        let [lo, hi] = edge_level_range(e, l, e_acc, stop)?;
        if lo.0 < band_lo - lo.1 - top_slack || hi.0 > band_hi + hi.1 + top_slack {
            return None;
        }
        if ends_far == 2 {
            if !(at_top(lo) && at_top(hi)) {
                return None;
            }
            top_edges.push(e.id());
        }
    }
    let mut staying = Vec::new();
    let mut merges = true;
    for e in top_edges {
        for g in body.edge(e)?.fins().map(|x| x.face) {
            if g == c {
                continue;
            }
            let Some(gf) = body.face(g) else { continue };
            let on_top = gf.uses().all(|x| {
                let e = x.edge();
                [e.start(), e.end()]
                    .into_iter()
                    .all(|v| at_top(level_height(l, v.point(), acc(v))))
            });
            if on_top {
                if !staying.contains(&g) {
                    staying.push(g);
                }
                merges = false;
            }
        }
    }
    Some(Closing {
        height: top,
        tolerance,
        // Read by `landing` alone, which takes planes: a level's closing tells nothing finer.
        told: tolerance,
        staying,
        merges,
        across: Across::Slope(1.0),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_curve::Circle;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};

    /// Membership is independent of request order. Keep duplicates and
    /// sparse ids in that order for visiting and naming faces.
    #[test]
    fn moved_levels_keep_their_order() {
        let f = FaceId::from_raw;
        let mut asked = vec![f(9), f(0), f(u32::MAX), f(9), f(2)];
        for _ in 0..2 {
            let moved = Moving::new(asked.clone());
            assert_eq!(moved.asked, asked);
            for id in [0, 1, 2, 8, 9, 10, u32::MAX - 1, u32::MAX] {
                assert_eq!(moved.contains(f(id)), asked.contains(&f(id)));
            }
            asked.sort_unstable();
        }
    }

    /// A circle leaning off a cylinder's axis (no closed form here): its lowest and highest
    /// levels are found by the search (the pin's `ProjectedMinimize` and `ProjectedMaximize`),
    /// within their slack of the levels sampled along it and holding every one of them.
    #[test]
    fn a_leaning_circles_level_range_is_searched() {
        let f = Frame::new(
            Point3::new(14.0, 3.0, 5.0),
            Vec3::new(0.2, 0.7, 1.0),
            Vec3::new(1.0, 0.0, -0.2),
        )
        .unwrap();
        let curve = Curve::Circle(Circle::new(f, Length::from_mm(4.0), Sense::Forward).unwrap());
        let l = Level::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::Z,
            radius: 10.0,
            sign: 1.0,
        };
        for (a, b) in [(0.0, core::f64::consts::TAU), (0.4, 2.9), (3.5, 5.0)] {
            let ivl = Extent1d::new(a, b).unwrap();
            let [lo, hi] = curve_level_range(&curve, ivl, l, 1e-9, &Stop::new()).unwrap();
            let (mut slo, mut shi) = (f64::INFINITY, f64::NEG_INFINITY);
            for i in 0..=20_000 {
                let t = a + (b - a) * f64::from(i) / 20_000.0;
                let (h, _) = level_height(l, curve.point(t), 0.0);
                slo = slo.min(h);
                shi = shi.max(h);
            }
            assert!(
                lo.0 <= slo + lo.1 && slo - lo.0 <= 1e-6,
                "{a}..{b}: {lo:?} vs {slo}"
            );
            assert!(
                hi.0 >= shi - hi.1 && hi.0 - shi <= 1e-6,
                "{a}..{b}: {hi:?} vs {shi}"
            );
        }
    }
    #[test]
    fn a_sliding_strip_cannot_close_a_gap_larger_than_the_zone() {
        use scx_brep::{Document, op::PlainCx};
        use scx_num::math::Affine;

        // A 0.25 bevel on the inside of an L. Move the side x=10 and
        // the bottom. A translation along the rail changes no height.
        let outline = [
            (0., 0.),
            (20., 0.),
            (20., 10.),
            (10.25, 10.),
            (10., 10.25),
            (10., 20.),
            (0., 20.),
        ];
        let n = outline.len();
        let points: Vec<_> = [0., 20.]
            .into_iter()
            .flat_map(|z| outline.map(|(x, y)| Point3::new(x, y, z)))
            .collect();
        let mut faces = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
        for i in 0..n {
            let j = (i + 1) % n;
            faces.push(vec![i, j, j + n, i + n]);
        }
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let b = scx_make::polyhedron(&points, &faces, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let at = |i| b.faces().nth(i).unwrap().id();
        let ask = |body: &Brep, d: f64| {
            let picks = [at(6), at(0)].map(|id| (id, Length::from_mm(d)));
            closes(body, &picks, at(5), &Stop::new())
        };
        let short = 0.25 - 1.25e-5;
        assert!(ask(&b, 0.25));
        assert!(!ask(&b, short));
        let mut draft = b.edit();
        draft
            .transform(&Affine::translation(Vec3::Z * 4e9), &doc)
            .unwrap();
        let far = draft.finish(&doc).unwrap().0;
        assert!(!ask(&far, short));
        assert!(ask(&far, 0.25));
    }

    #[test]
    fn a_small_initial_gap_can_exhaust_a_long_rail() {
        let n = Vec3::Z;
        let p = Vec3::X;
        let c = *Vec3::new(1., 1e-4, 0.).normalized().unwrap();
        let rail = strip_cross(n, p);
        let go = |gap, acc| {
            let strip = Plane {
                origin: Point3::ORIGIN,
                normal: n,
            };
            let side = Plane {
                origin: Point3::ORIGIN,
                normal: p,
            };
            let cap = Plane {
                origin: Point3::new(gap, 0., 0.),
                normal: c,
            };
            strip_tip(
                (Point3::ORIGIN, acc),
                [strip, side, cap],
                rail,
                Ivl::from(0.25),
                true,
                1e-5,
            )
        };
        // At this angle a 2e-9 end residual means 2e-5 along the rail.
        assert!(go(2e-9, 0.).is_none());
        assert!(go(0., 2e-9).is_none());
        assert!(go(2e-10, 0.).unwrap().1 >= 2e-6);
    }

    #[test]
    fn a_sliding_tip_needs_a_bound_along_the_rail() {
        let axis = *Vec3::new(1., 2., 3.).normalized().unwrap();
        let x = *Vec3::new(2., -1., 0.).normalized().unwrap();
        let n = x.cross(axis);
        let p = *(n + x).normalized().unwrap();
        let rail = strip_cross(n, p);
        let go = |slope: f64| {
            let end = *(axis * slope - x).normalized().unwrap();
            assert!(end.dot(axis) > TANGENT_ANGLE);
            let planes = [n, p, end].map(|normal| Plane {
                origin: Point3::ORIGIN,
                normal,
            });
            strip_tip(
                (Point3::ORIGIN, 0.),
                planes,
                rail,
                Ivl::from(0.25),
                true,
                1e-5,
            )
        };
        // At this angle the axial uncertainty exceeds the zone even
        // though the end plane residual alone can be tiny.
        assert!(go(1.1e-8).is_none());
        // A well resolved long displacement still goes through.
        let (tip, err) = go(1e-4).unwrap();
        let delta = tip - Point3::ORIGIN;
        assert!(delta.dot(axis) > 6000. && err < 1e-5);
        assert!(delta.dot(n).abs() < 1e-9);
        assert!((delta.dot(p) - 0.25).abs() < 1e-9);
        let cap = *(axis * 1e-4 - x).normalized().unwrap();
        assert!((delta.dot(cap) - 0.25).abs() < 1e-9);
    }
}
