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

use scx_bodyq::Convexity;
use scx_brep::op::{Closure, Cx, Done, Mm, Removal, Removed, UsedUp, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, Merge, VertexId};
use scx_curve::{Curve, CurveError, PointQuery, PropertyError, Zero};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::tol::{coincidence_reach_3d, rounding_of_copies};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::LocalError;
use crate::delete::Flats;
use crate::motion::TANGENT_ANGLE;
use crate::nets_back::NetsRead;
use crate::runs_on::Meter;
use crate::swept::{in_one_plane, looks, outward};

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
/// The events are heights over planes. Where an asked face or one beside it is a net, they are read
/// on `body` with every net proved to be a plane read as one ([`NetsRead`]), and a
/// body made here is made of that reading: the plain move would carry a facet beside the closing
/// wall over the new strip (row PF11257).
///
/// # Errors
///
/// [`PassError::DoesNotClose`] naming the closing face and the moved faces where its gap does
/// not close; the deletion's defect or stop as [`PassError::Local`], and so
/// [`MoveRefusal::PassesAsNet`](crate::MoveRefusal::PassesAsNet) where such a reading has a face
/// close and geometry promotion is off.
///
/// perf: that reading, only where an asked face or one beside it is a net.
pub fn squeezed<K>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Squeezed<K>>, PassError> {
    // One grant for all that is read here.
    let mut walls = cx.budget();
    let made = squeezed_on(body, asks, &mut walls, cx);
    cx.scratch.note_unreported(walls.used());
    made
}

/// [`squeezed`], its reading paid for from `walls`.
pub(crate) fn squeezed_on<K>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    walls: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Squeezed<K>>, PassError> {
    // Nothing closes where nothing moves, or where all of the body does: nothing is read. Beside a moved face of
    // another kind than these a face may be read as one that stays.
    let all = asks.len() >= body.faces().len();
    let level =
        |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_));
    let whole = || {
        let asked: BTreeSet<FaceId> = asks.iter().map(|a| a.0).collect();
        body.faces().all(|f| level(f) && asked.contains(&f.id()))
    };
    if asks.iter().all(|a| a.1.mm() == 0.0) || all && whole() {
        return Ok(None);
    }
    if all || !nets_near(body, asks, &mut Meter::new(walls, cx.stop)).map_err(halted)? {
        return squeezed_as_read(body, asks, walls, cx);
    }
    let Some(nets) = NetsRead::of(body, walls, cx).map_err(halted)? else {
        return squeezed_as_read(body, asks, walls, cx);
    };
    let read = &nets.body;
    let made = squeezed_as_read(read, asks, walls, cx)?;
    if made.is_none() {
        let mut with = Vec::with_capacity(asks.len());
        for &(f, by) in asks {
            let face = read.face(f);
            let Some((face, out)) = face.and_then(|g| Some((g, outward_plane_of(g)?))) else {
                continue;
            };
            let by = scx_num::math::Affine::translation(out * by.mm());
            let to = face.surface().transformed(&by);
            with.push((f, to.map_err(|e| PassError::Local(e.into()))?.0));
        }
        crate::swept::none_left_behind(read, &with, &mut Meter::new(walls, cx.stop))
            .map_err(halted)?;
    }
    let mut back = |done| nets.back(done, walls, cx).map_err(halted);
    let made = match made {
        None => return Ok(None),
        Some(Squeezed::Closed(done)) => back(done)?.map(Squeezed::Closed),
        Some(Squeezed::Landed(done)) => back(done)?.map(Squeezed::Landed),
    };
    made.map(Some).ok_or_else(|| {
        let faces = asks.iter().map(|a| a.0).collect();
        PassError::Local(crate::MoveRefusal::PassesAsNet { faces }.into())
    })
}

/// Whether an asked face, or one beside it, is a net.
fn nets_near(
    body: &Brep,
    asks: &[(FaceId, Length)],
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let net = |f| {
        body.face(f)
            .is_some_and(|g| matches!(g.surface(), Surface::Nurbs(_)))
    };
    for &(f, _) in asks {
        if net(f) {
            return Ok(true);
        }
        for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            meter.spend(looks(u.edge()))?;
            if u.edge().fins().any(|x| net(x.face)) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

fn halted(e: LocalError) -> PassError {
    match e {
        LocalError::Stopped => PassError::Stopped,
        e => PassError::Local(e),
    }
}

/// [`squeezed`] on `body` as it stands.
fn squeezed_as_read<K>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    walls: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Squeezed<K>>, PassError> {
    let Some(Split {
        distance,
        levels,
        others,
    }) = split(body, asks, &mut Meter::new(walls, cx.stop)).map_err(halted)?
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
            ..
        } = first_closing(cur, &moved, distance, tol, &mut Meter::new(walls, cx.stop))
            .map_err(halted)?;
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
    }) = landing(cur, &moved, distance, tol, &mut Meter::new(walls, cx.stop)).map_err(halted)?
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
        .filter_map(|&f| Some((used_up(body.face(f)?, moved)?, after)))
        .collect();
    Closure::events(body, used, body.resolution().zone().mm())
}

/// Where the closing face `face` closes beside the moved planes: at the longest of its edges
/// that touch none of theirs, which the event leaves where it is, between a moved face and the
/// face across it, or at a vertex away from them where it has no such edge.
fn used_up(face: scx_brep::Face<'_>, moved: &Moving) -> Option<UsedUp> {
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
///
/// # Errors
///
/// As [`Meter::spend`]: a unit for each ask, and one for its place among the moved ([`Moving`]).
fn split(
    body: &Brep,
    asks: &[(FaceId, Length)],
    meter: &mut Meter<'_>,
) -> Result<Option<Split>, LocalError> {
    let mut levels = Vec::with_capacity(asks.len());
    let mut others = Vec::new();
    for &(f, x) in asks {
        meter.spend(2)?;
        match outward_level(body, f) {
            Some(l) => levels.push((f, l, x.mm())),
            None => others.push((f, x)),
        }
    }
    let Some(distance) = levels.first().map(|l| l.2) else {
        return Ok(None);
    };
    if levels.iter().any(|&(_, _, x)| x != distance) {
        return Ok(None);
    }
    Ok(Some(Split {
        distance,
        levels: levels.into_iter().map(|(f, l, _)| (f, l)).collect(),
        others,
    }))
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

/// The first wall that the move of `asks` closes to a corner on a slope on its way, and that [`squeezed`] leaves
/// standing ([`ends_on_a_slope`]): the moved face still ends on its plane, for a route that keeps no wall it
/// has passed. Every wall beside the asked faces is read as [`squeezed`] reads it on a body as it stands: an asked
/// face stored as a net is no level, and nothing is said of it.
///
/// # Errors
///
/// As [`Meter::spend`]: the asks, and every edge read from there on, before it is read.
pub fn kept_on_a_slope(
    body: &Brep,
    asks: &[(FaceId, Length)],
    meter: &mut Meter<'_>,
) -> Result<Option<FaceId>, LocalError> {
    let Some(split) = split(body, asks, meter)? else {
        return Ok(None);
    };
    let moved = Moving::new(split.levels.iter().map(|&(f, _)| f).collect());
    let tol = body.resolution().zone().mm();
    Ok(first_closing(body, &moved, split.distance, tol, meter)?.kept)
}

/// Whether `c` is a face that the move of `asks` closes on the way, as [`squeezed`] reads
/// the events: the asked faces that are levels moved by one distance ([`split`]), `c` not
/// asked, beside no asked face that is no level ([`beside_others`], where `squeezed` does
/// not read the events), and closing ([`closes_at`]) beside one of the levels on the move's
/// side (row PF3848). A wall left standing on a slope ([`kept_on_a_slope`]) counts too: it is no face to take out
/// alone.
pub fn closes(body: &Brep, asks: &[(FaceId, Length)], c: FaceId, stop: &Stop) -> bool {
    if asks.iter().any(|&(f, _)| f == c) {
        return false;
    }
    // It has no budget to pay from: its caller's edge is one of a walk it pays for.
    let mut unpaid = Budget::unlimited();
    let meter = &mut Meter::new(&mut unpaid, stop);
    let Ok(Some(Split {
        distance,
        levels,
        others,
    })) = split(body, asks, meter)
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
            && matches!(closes_at_any(body, c, l, &moved, tol, meter), Ok(Some(k)) if {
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
    deleted_as(body, faces, moved, Flats::Read, cx)
}

/// [`deleted`] for an edit that goes on with the body and whose own result has every face's loops read
/// ([`crate::delete_before_gate`]).
///
/// # Errors
///
/// Those of [`deleted`].
pub fn deleted_before_gate<K>(
    body: &Brep,
    faces: &[FaceId],
    moved: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<K>, PassError> {
    deleted_as(body, faces, moved, Flats::Left, cx)
}

fn deleted_as<K>(
    body: &Brep,
    faces: &[FaceId],
    moved: &[FaceId],
    flats: Flats,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, PassError> {
    crate::delete::delete_once_as(body, faces, flats, cx)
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
///
/// One beside which a wall closes in part ([`closes_in_part`]) does not land here: no deletion takes that part
/// off, and the space the plane sweeps does ([`crate::swept`]). Told from the body, before anything is deleted,
/// so a deletion that fails is always the answer.
fn landing(
    body: &Brep,
    moved: &Moving,
    distance: f64,
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Landing>, LocalError> {
    let mut landed = Vec::new();
    let mut gone = Vec::new();
    let mut misses = Misses::default();
    let mut steps = Vec::new();
    let mut joins = Vec::new();
    for &f in &moved.asked {
        let (Some(p), Some(face)) = (outward_plane(body, f), body.face(f)) else {
            return Ok(None);
        };
        let mut meets = false;
        // Where the walls beside it that it has come to the end of by then lead to faces that stay: the heights,
        // least and most. Faces at two heights are no one plane to land on, and what the deletion ran over the
        // moved face's place would meet only one of them: the space swept makes that move.
        let mut ends: Option<(f64, f64)> = None;
        let mut closing_here = Vec::new();
        let (mut stays, mut left, mut warned) = (None, 0.0_f64, Vec::new());
        // the faces that stay that the moved plane joins
        let mut into: Vec<FaceId> = Vec::new();
        for u in face.uses() {
            for c in u.edge().fins().map(|x| x.face) {
                if moved.contains(c) {
                    continue;
                }
                let Some(closing) = misses.read(body, c, Level::Plane(p), || {
                    closes_at(body, c, p, moved, tol, meter)
                })?
                else {
                    continue;
                };
                let gap = (closing.height.abs() - distance.abs()).abs();
                // Strictly under the tolerance across the face, to what the inputs tell apart:
                // a step of the zone itself stands (12-12 sub-resolution rule, at the zone it
                // stays; [`Closing::under`]).
                let ahead = closing.height * distance > 0.0;
                let at = ahead && closing.under(gap);
                if closing.meets_staying() && (at || ahead && closing.height.abs() < distance.abs())
                {
                    let (h, told) = (closing.height.abs(), closing.told);
                    let (least, most) = ends.unwrap_or((f64::INFINITY, f64::NEG_INFINITY));
                    ends = Some((least.min(h + told), most.max(h - told)));
                }
                if at {
                    // A face that stays facing the moved plane (a block's top lowered onto
                    // its bottom) is no landing: the solid between closes, the winding
                    // route's collapse.
                    if closing.meets_staying() && !closing.merges {
                        return Ok(None);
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
        let parted = ends.is_some_and(|(least, most)| most > least);
        if meets && !parted && !closes_in_part(body, f, &into, &closing_here, meter)? {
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
        return Ok(None);
    }
    Ok(Some(Landing {
        all: landed.len() == moved.asked.len(),
        gone,
        steps,
        joins,
    }))
}

/// Whether a flat face beside the moved plane `f` that is none of the faces `closing` with it closes in part
/// where `f` lands on the faces `into`: it lies on one side of `f` and, at another edge, on the other side of
/// a face of `into`, which faces as `f` does. What of it is between the two heights there goes, and the rest
/// stays: the front of a block over whose edge a rib's level underside stands out.
fn closes_in_part(
    body: &Brep,
    f: FaceId,
    into: &[FaceId],
    closing: &[FaceId],
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let Some(face) = body.face(f) else {
        return Ok(false);
    };
    // An edge that is not told counts for neither: the deletion then says.
    let convex = |e: EdgeId| match scx_bodyq::convex_mid(body, e, EFF_ZERO_RAD) {
        Ok(Convexity::Convex) => Some(true),
        Ok(Convexity::Concave) => Some(false),
        _ => None,
    };
    let mut set = |faces: &[FaceId]| {
        let mut held = BTreeSet::new();
        for &f in faces {
            meter.spend(1)?;
            held.insert(f);
        }
        Ok::<_, LocalError>(held)
    };
    let (into, closing) = (set(into)?, set(closing)?);
    let mut read = BTreeSet::new();
    for u in face.uses() {
        let e = u.edge();
        for side in e.fins().map(|x| x.face) {
            meter.spend(1)?;
            let flat = |g: &scx_brep::Face<'_>| matches!(g.surface(), Surface::Plane(_));
            let Some(g) = body.face(side).filter(flat) else {
                continue;
            };
            if side == f || closing.contains(&side) || into.contains(&side) || !read.insert(side) {
                continue;
            }
            let Some(under) = convex(e.id()) else {
                continue;
            };
            for w in g.uses() {
                let w = w.edge();
                meter.spend(looks(w))?;
                if w.fins().any(|x| into.contains(&x.face)) && convex(w.id()) == Some(!under) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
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
///
/// # Errors
///
/// As [`Meter::spend`]: the edges of the moved faces, those of each face beside them, read once for each moved
/// face it is beside, and what [`ends_on_a_slope`] spends.
fn first_closing(
    body: &Brep,
    moved: &Moving,
    distance: f64,
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<Closings, LocalError> {
    let none = || Closings {
        faces: Vec::new(),
        steps: Vec::new(),
        after: 0.0,
        kept: None,
    };
    let mut planes = Vec::with_capacity(moved.asked.len());
    for &f in &moved.asked {
        meter.spend(1)?;
        let Some(l) = outward_level(body, f) else {
            return Ok(none());
        };
        planes.push((f, l));
    }
    // Each closing face beside the moved planes: its height and slack, and where it closes
    // past the distance by more than the inputs tell apart, the moved plane and the height
    // it is left.
    let mut misses = Misses::default();
    let mut closing: Vec<Closer> = Vec::new();
    // The faces that close already, by any moved face.
    let mut taken = BTreeSet::new();
    let mut kept = None;
    let mut corners = MovedAt::default();
    let mut stays: Option<f64> = None;
    for &(f, p) in &planes {
        let Some(face) = body.face(f) else {
            return Ok(none());
        };
        // The faces read beside this one: a face along many of its edges says the same at each.
        let mut seen = BTreeSet::new();
        for u in face.uses() {
            meter.spend(looks(u.edge()))?;
            for c in u.edge().fins().map(|x| x.face) {
                if moved.contains(c) || !seen.insert(c) {
                    continue;
                }
                let Some(k) =
                    misses.read(body, c, p, || closes_at_any(body, c, p, moved, tol, meter))?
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
                if taken.contains(&c) {
                    continue;
                }
                // the height left past the distance, good to `told`
                let gap = height.abs() - distance.abs();
                // Within the resolution of its closing the move ends there: it goes along no slope.
                if let (true, Level::Plane(p)) = (k.at_corner && gap < -tol, p)
                    && ends_on_a_slope(body, c, (p.normal, distance), moved, &mut corners, meter)?
                {
                    kept.get_or_insert(c);
                    continue;
                }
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
                taken.insert(c);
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
        return Ok(Closings { kept, ..none() });
    };
    if stays.is_some_and(|s| first >= s) {
        return Ok(Closings { kept, ..none() });
    }
    let mut out = Closings { kept, ..none() };
    out.after = first.min(distance.abs());
    // the steps, by the moved face beside them
    let mut by: BTreeMap<FaceId, usize> = BTreeMap::new();
    for x in &closing {
        if x.height - first > slack + x.tolerance {
            continue;
        }
        let c = x.face;
        out.faces.push(c);
        let Some((f, plane, left)) = x.warn else {
            continue;
        };
        if let Some(&i) = by.get(&f)
            && let Some(s) = out.steps.get_mut(i)
        {
            s.left = s.left.max(left);
            s.warned.push(c);
        } else {
            by.insert(f, out.steps.len());
            out.steps.push(Step {
                plane,
                height: 0.0,
                left,
                warned: vec![c],
            });
        }
    }
    Ok(out)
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
    /// The first wall that closes to a corner on a slope ([`ends_on_a_slope`]) and is none of `faces`.
    kept: Option<FaceId>,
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
    /// It closes to a corner: the moved plane comes to its far edges at one end first, and to the other last.
    at_corner: bool,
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
    /// A cylinder face between two moved planes ([`arc_between`]): it closes where the two
    /// planes meet on the circle, and one left short of that is not read here.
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
        close: impl FnOnce() -> Result<Option<Closing>, LocalError>,
    ) -> Result<Option<Closing>, LocalError> {
        let Level::Plane(p) = level else {
            return close();
        };
        if self.0.get(&c).is_some_and(|&q| same_heights(p, q)) {
            return Ok(None);
        }
        let result = close()?;
        // A closing's rounding bound (`told`) uses the full origin, even along
        // the plane. Only the decision that a plane does not close can be reused.
        let flat = |g: scx_brep::Face<'_>| matches!(g.surface(), Surface::Plane(_));
        if result.is_none() && body.face(c).is_some_and(flat) {
            self.0.insert(c, p);
        }
        Ok(result)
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
/// plane bounded by lines or arcs, each of its vertices on `p` or on the parallel plane at that
/// height (each to its own tolerance and the rounding of its height, [`height`]), with at
/// least one vertex on each. Where a side is an arc, the far end is one corner and each arc stays
/// between the planes (the piece of a top between two bores and a bevel, row PF9669). Every edge of it on `p` is an edge of a moved face, and no other
/// edge of it is. Then the face lies between the two planes, its far edges stay where they
/// are, and the moved plane at that height holds them: it closes to an edge where the moved
/// plane meets the face across. `None` for any other face. Where a face across a far edge is
/// a plane lying in the moved plane at that height (a pocket's top beside its wall, the floor
/// raised to the top), the move meets a face that stays there and the faces would merge:
/// the closing is marked `meets_staying`, no event, and a bound for the events beyond it.
///
/// A straight side is read as one line through all its divisions ([`sides`]), so where an edge of `c` is divided
/// tells nothing.
///
/// # Errors
///
/// As [`Meter::spend`]: each edge of `c` once for its walks here, and each edge of a face across a far edge.
fn closes_at(
    body: &Brep,
    c: FaceId,
    p: Plane,
    moved: &Moving,
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Closing>, LocalError> {
    let Some(face) = body.face(c) else {
        return Ok(None);
    };
    if !matches!(face.surface(), Surface::Plane(_) | Surface::Cylinder(_)) {
        return Ok(None);
    }
    for u in face.uses() {
        meter.spend(looks(u.edge()))?;
    }
    let arc = match face.surface() {
        Surface::Cylinder(cy) => {
            if let Some(k) = arc_between(body, face, cy, p, moved, tol) {
                return Ok(Some(k));
            }
            true
        }
        _ => false,
    };
    let recorded = |v: scx_brep::Vertex<'_>| v.accuracy().map_or(0.0, |r| r.acc.length().mm());
    let acc = |v: scx_brep::Vertex<'_>| tol.max(recorded(v));
    let mut far: Vec<(f64, f64)> = Vec::new();
    let mut told = 0.0_f64;
    let mut far_edges = Vec::new();
    let mut rounded = Vec::new();
    let mut far_corners = BTreeSet::new();
    let mut tolerance = 0.0_f64;
    let mut on_p = false;
    for side in sides(body, face, moved, tol, meter)? {
        for e in &side.edges {
            match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => {}
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                } if arc => {}
                EdgeShape::Curve { curve, interval } if !arc => {
                    let (o, n) = (p.origin, p.normal);
                    let Some(r) = scx_curve::circle_gap::conic_range(curve, *interval, o, n) else {
                        return Ok(None);
                    };
                    rounded.push((r.holds.lo, r.holds.hi));
                }
                _ => return Ok(None),
            }
        }
        let mut ends_far = 0;
        for v in side.ends {
            let (h, slack) = height(p, v.point(), acc(v));
            tolerance = tolerance.max(acc(v));
            if h.abs() > slack {
                ends_far += 1;
                far_corners.insert(v.id());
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
        if side.beside_moved != (ends_far == 0) {
            return Ok(None);
        }
        if ends_far == 2 {
            far_edges.extend(side.edges);
        }
    }
    let Some(&(top, top_slack)) = far.iter().max_by(|x, y| x.0.abs().total_cmp(&y.0.abs())) else {
        return Ok(None);
    };
    let at_top = |(h, slack): (f64, f64)| (h - top).abs() <= slack + top_slack;
    if !on_p || !far.iter().all(|&x| at_top(x)) {
        return Ok(None);
    }
    // A bent side runs from the moved plane to the far corner and no farther. No face between the
    // planes should have two far corners there, each alone; the count guards the claim of one.
    let (low, high) = (top.min(0.0) - top_slack, top.max(0.0) + top_slack);
    let at_corner = far_edges.is_empty() && far_corners.len() == 1;
    if !rounded.is_empty() && !at_corner || !rounded.iter().all(|r| low <= r.0 && r.1 <= high) {
        return Ok(None);
    }
    let mut staying = Vec::new();
    let mut merges = true;
    let mut read = BTreeSet::from([c]);
    for e in far_edges {
        for g in e.fins().map(|x| x.face) {
            let Some(gf) = body.face(g).filter(|_| read.insert(g)) else {
                continue;
            };
            if !matches!(gf.surface(), Surface::Plane(_)) {
                continue;
            }
            let mut in_moved_plane = true;
            for e in gf.uses().map(scx_brep::Use::edge) {
                meter.spend(looks(e))?;
                let ends = [e.start(), e.end()];
                in_moved_plane = ends
                    .into_iter()
                    .all(|v| at_top(height(p, v.point(), acc(v))));
                if !in_moved_plane {
                    break;
                }
            }
            if in_moved_plane {
                staying.push(g);
                merges &= outward_plane(body, g).is_some_and(|q| q.normal.dot(p.normal) > 0.0);
            }
        }
    }
    let across = match face.surface() {
        Surface::Plane(cp) => {
            Across::Slope(cp.frame().z().as_vec().cross(p.normal).length().min(1.0))
        }
        Surface::Cylinder(cy) => match arc_across(face, cy, p, top, tol) {
            Some(across) => across,
            None => return Ok(None),
        },
        _ => return Ok(None),
    };
    Ok(Some(Closing {
        height: top,
        tolerance,
        told,
        staying,
        merges,
        across,
        at_corner,
    }))
}

/// A side of a face's outline: an edge, or straight edges that divide one line, with the corners at its two ends.
struct Side<'a> {
    ends: [scx_brep::Vertex<'a>; 2],
    edges: Vec<scx_brep::Edge<'a>>,
    beside_moved: bool,
}

/// The sides of the face `c`, outline by outline, as [`closes_at`] reads them. Straight edges in a row, all beside a
/// moved face or none, are one side where every corner between them only divides the line from the one end of the row
/// to the other ([`divides`]): a round drawn in short edges is none. The same whichever way round, and from wherever,
/// an outline starts.
///
/// # Errors
///
/// As [`divides`]. The edges themselves are the caller's to pay for.
fn sides<'a>(
    body: &Brep,
    c: scx_brep::Face<'a>,
    moved: &Moving,
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<Vec<Side<'a>>, LocalError> {
    let mut all = Vec::new();
    for lp in c.loops() {
        let mut goes_on = |a: &Side<'a>, b: &Side<'a>| {
            let ends = [a.ends[0], b.ends[1]];
            Ok::<_, LocalError>(
                a.beside_moved == b.beside_moved
                    && divides(body, c.id(), [a, b], ends, tol, meter)?,
            )
        };
        let mut rows: Vec<Vec<Side<'a>>> = Vec::new();
        for u in lp.uses() {
            let side = Side {
                ends: [u.start(), u.end()],
                edges: vec![u.edge()],
                beside_moved: u.edge().fins().any(|x| moved.contains(x.face)),
            };
            match rows.last_mut() {
                Some(row)
                    if match row.last() {
                        Some(last) => goes_on(last, &side)?,
                        None => false,
                    } =>
                {
                    row.push(side);
                }
                _ => rows.push(vec![side]),
            }
        }
        // The outline may start within a row.
        let around = match (
            rows.last().and_then(|r| r.last()),
            rows.first().and_then(|r| r.first()),
        ) {
            (Some(last), Some(first)) if rows.len() > 1 => goes_on(last, first)?,
            _ => false,
        };
        if around && let Some(mut row) = rows.pop() {
            row.append(&mut rows.remove(0));
            rows.push(row);
        }
        for row in rows {
            let (Some(first), Some(last)) = (row.first(), row.last()) else {
                continue;
            };
            let (ends, beside_moved) = ([first.ends[0], last.ends[1]], first.beside_moved);
            let mut whole = row.len() > 1;
            for two in row.windows(2) {
                let [a, b] = two else { continue };
                whole = whole && divides(body, c.id(), [a, b], ends, tol, meter)?;
            }
            if whole {
                all.push(Side {
                    ends,
                    edges: row.into_iter().flat_map(|s| s.edges).collect(),
                    beside_moved,
                });
            } else {
                all.extend(row);
            }
        }
    }
    Ok(all)
}

/// How far a corner stands off the line between two others ([`off_the_line`]).
#[derive(Debug, PartialEq)]
enum Off {
    /// Surely by less than the resolution, and by no more than the corners' stored bounds as far as is known.
    No,
    /// Surely by less than the resolution.
    Less,
    /// Not surely by less than the resolution; or it does not surely stand between the two.
    Yes,
}

/// How far `m` stands off the line between `a` and `b`, `stored` being what the three may be off their places. The same
/// whichever of the two is named first.
///
/// It is enclosed from the exact differences of the coordinates, once from each end, and the closer bounds count: from
/// the far end of a long line what is taken off is as long as the line, and so is its rounding. Half a last digit of
/// each coordinate, in its own direction, is added as a guard, so that a corner drawn as high as the resolution and
/// stored a little lower stays; it does not bound all that went into the three points. What is `stored` never brings a
/// corner under `tol`: it tells why one stands off a line, not that the line is there.
fn off_the_line([a, m, b]: [Point3; 3], stored: f64, tol: f64) -> Off {
    let sum = |[x, y, z]: [Ivl; 3]| x + y + z;
    let long = |v: [Ivl; 3]| sum(v.map(Ivl::square)).sqrt();
    // At least and at most, read from the end `a`; `None` where `m` does not surely lie ahead of it.
    let from = |a: Point3, b: Point3| {
        // On each axis: from `a` to `b`, from `a` to `m`, and half the last digit of the three.
        let axes = [(a.x, m.x, b.x), (a.y, m.y, b.y), (a.z, m.z, b.z)].map(|(a, m, b)| {
            let digit = 0.5 * f64::EPSILON * ((a.abs() + b.abs()) + m.abs());
            (Ivl::difference(b, a), Ivl::difference(m, a), digit)
        });
        let ahead = sum(axes.map(|(way, to, _)| way * to));
        if !ahead.is_positive() {
            return None;
        }
        let along = ahead / sum(axes.map(|(way, ..)| way.square()));
        let off = axes.map(|(way, to, digit)| (to - way * along, digit));
        let least = long(off.map(|(d, digit)| Ivl::from((d.mig() - digit).max(0.0)))).lo;
        let most = long(off.map(|(d, digit)| Ivl::from(d.mag()) + Ivl::from(digit))).hi;
        Some((least, most))
    };
    let (Some((least, most)), Some((low, high))) = (from(a, b), from(b, a)) else {
        return Off::Yes;
    };
    let surely_less = most.min(high) < tol;
    if !surely_less {
        Off::Yes
    } else if least.max(low) <= stored {
        Off::No
    } else {
        Off::Less
    }
}

/// Whether the corner between the two sides `at` of the face `c`, the second after the first, only divides the
/// straight line between `ends`: both are straight, and it stands between the two, surely less than `tol` off their
/// line. And it is off it by no more than the three corners' stored bounds; or the same faces lie across both, or two
/// flat ones that are parts of one plane ([`in_one_plane`]). Any other corner is one of the body's own, whatever is
/// stored (D190: what is as high as the resolution stays), and so is one that cannot be told.
///
/// # Errors
///
/// What [`in_one_plane`] and the faces' normals spend, asked of a corner within `tol` alone.
fn divides(
    body: &Brep,
    c: FaceId,
    at: [&Side<'_>; 2],
    ends: [scx_brep::Vertex<'_>; 2],
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let straight = |e: &scx_brep::Edge<'_>| {
        matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    };
    let [Some(&x), Some(&y)] = [at[0].edges.last(), at[1].edges.first()] else {
        return Ok(false);
    };
    if !straight(&x) || !straight(&y) {
        return Ok(false);
    }
    let corners = [ends[0], at[1].ends[0], ends[1]];
    let stored = |v: &scx_brep::Vertex<'_>| v.accuracy().map_or(0.0, |r| r.acc.length().mm());
    let [from, mid, to] = corners.each_ref().map(stored);
    // The two ends first: the same sum the other way round.
    let stored = (from + to) + mid;
    match off_the_line(corners.map(scx_brep::Vertex::point), stored, tol) {
        Off::No => return Ok(true),
        Off::Less => {}
        Off::Yes => return Ok(false),
    }
    let across = |e: scx_brep::Edge<'_>| -> BTreeSet<FaceId> {
        e.fins().map(|x| x.face).filter(|&f| f != c).collect()
    };
    let (over, next) = (across(x), across(y));
    if over == next {
        return Ok(true);
    }
    let one = |s: &BTreeSet<FaceId>| s.first().copied().filter(|_| s.len() == 1);
    let (Some(f), Some(g)) = (one(&over), one(&next)) else {
        return Ok(false);
    };
    let (Some(n), Some(o)) = (outward(body, f)?, outward(body, g)?) else {
        return Ok(false);
    };
    in_one_plane(body, [(f, n), (g, o)], [x, y], tol, meter)
}

/// The edges of the moved faces at each corner, found from those faces' own outlines when first asked for: the body's
/// table of the edges at a vertex ([`scx_brep::Vertex::edges`]) is built from every slot it has.
#[derive(Default)]
struct MovedAt(Option<BTreeMap<VertexId, BTreeSet<EdgeId>>>);

impl MovedAt {
    /// Those at `v`.
    ///
    /// # Errors
    ///
    /// As [`Meter::spend`]: each edge of the moved faces, once.
    fn of<'s>(
        &'s mut self,
        body: &Brep,
        moved: &Moving,
        v: VertexId,
        meter: &mut Meter<'_>,
    ) -> Result<Option<&'s BTreeSet<EdgeId>>, LocalError> {
        if self.0.is_none() {
            let mut at: BTreeMap<VertexId, BTreeSet<EdgeId>> = BTreeMap::new();
            for u in (moved.asked.iter())
                .filter_map(|&f| body.face(f))
                .flat_map(scx_brep::Face::uses)
            {
                let e = u.edge();
                meter.spend(looks(e))?;
                for v in e.ends() {
                    at.entry(v).or_default().insert(e.id());
                }
            }
            self.0 = Some(at);
        }
        Ok(self.0.as_ref().and_then(|at| at.get(&v)))
    }
}

/// Whether the flat wall `c` beside a face moved `by` along its normal `out` is upright and ends on a face that slopes along it, as
/// what is left of a side between a floor and a leaning bar: square to the moved plane, and its edge with the
/// moved face and the one with what it ends on bent opposite ways, sharp and hollow where the move goes into the
/// material (a step on sloping ground), hollow and sharp where it goes out (a riser up to a sloping top). The
/// moved plane is past the near end of such a wall long before it comes to the other, and there the face still ends
/// on the wall's plane. So a wall like this that closes to a corner ([`Closing::at_corner`]) before the move ends, by
/// more than the resolution, is no event: taken out, the face would run on along the slope (row PF12118). A move that
/// ends nearer than that takes the wall out and does run on along it, reported as `FaceUsedUp`; what it leaves past
/// the wall's plane goes with the square of the wall's height at its far end, and need not be small.
///
/// What it ends on is the face across an edge that leaves the moved plane where that face and the moved one share
/// no edge: the walls at its two ends share one there. A straight edge they share that stays nearer to the wall's plane
/// than the resolution is not counted where the slope would draw it back from that plane: the moved face still ends
/// on the plane there, and the wall, tapered to nothing before its end, was lost beside it. Where the slope carries
/// the edge on past the plane, the face stands on the slope already and is trimmed by it.
///
/// # Errors
///
/// As [`Meter::spend`]: a unit for each edge of the wall, and for each it is read with ([`MovedAt`]).
fn ends_on_a_slope(
    body: &Brep,
    c: FaceId,
    (out, by): (Vec3, f64),
    moved: &Moving,
    corners: &mut MovedAt,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let Some(wall) = body.face(c) else {
        return Ok(false);
    };
    let Surface::Plane(p) = wall.surface() else {
        return Ok(false);
    };
    if p.frame().z().as_vec().dot(out).abs() > EFF_ZERO_RAD {
        return Ok(false);
    }
    let (near, far) = if by < 0.0 {
        (Convexity::Convex, Convexity::Concave)
    } else {
        (Convexity::Concave, Convexity::Convex)
    };
    let bends = |e: scx_brep::Edge<'_>| scx_bodyq::convex_mid(body, e.id(), EFF_ZERO_RAD).ok();
    let is_moved = |e: scx_brep::Edge<'_>| e.fins().any(|x| moved.contains(x.face));
    let tol = body.resolution().zone().mm();
    // Whether the moved face's straight side that `x` is on, whole, is nowhere further off the wall's plane than that.
    let in_line = |x: scx_brep::Edge<'_>, meter: &mut Meter<'_>| {
        let near = |v: scx_brep::Vertex<'_>| {
            let off = v
                .point()
                .distance_along(p.frame().origin(), p.frame().z().as_vec());
            off.abs() < tol
        };
        let line = matches!(
            x.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        if !line {
            return Ok(false);
        }
        let on = x.fins().map(|y| y.face).find(|&g| moved.contains(g));
        let Some(face) = on.and_then(|g| body.face(g)) else {
            return Ok(false);
        };
        for u in face.uses() {
            meter.spend(looks(u.edge()))?;
        }
        let side = sides(body, face, moved, tol, meter)?
            .into_iter()
            .find(|s| s.edges.iter().any(|e| e.id() == x.id()));
        Ok::<_, LocalError>(side.is_some_and(|s| s.ends.into_iter().all(near)))
    };
    let mut ends = false;
    for u in wall.uses() {
        let e = u.edge();
        meter.spend(looks(e))?;
        if is_moved(e) {
            if bends(e) != Some(near) {
                return Ok(false);
            }
            continue;
        }
        let Some(slope) = e.fins().map(|x| x.face).find(|&g| g != c) else {
            continue;
        };
        if ends || bends(e) != Some(far) {
            continue;
        }
        let draws_back = match (outward(body, c)?, outward(body, slope)?) {
            (Some(off), Some(n)) => n.dot(out) * n.dot(off) < 0.0,
            _ => false,
        };
        let mut leaves = false;
        let mut beside = false;
        for v in e.ends() {
            for x in corners.of(body, moved, v, meter)?.into_iter().flatten() {
                let Some(x) = body.edge(*x) else { continue };
                meter.spend(looks(x))?;
                leaves = true;
                if x.fins().any(|y| y.face == slope) {
                    beside |= !(draws_back && in_line(x, meter)?);
                }
            }
        }
        ends = leaves && !beside;
    }
    Ok(ends)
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
        at_corner: false,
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
    meter: &mut Meter<'_>,
) -> Result<Option<Closing>, LocalError> {
    match l {
        Level::Plane(p) => closes_at(body, c, p, moved, tol, meter),
        Level::Cylinder { .. } => closes_at_level(body, c, l, moved, tol, meter),
    }
}

/// The lowest and the highest level ([`level_height`]) along edge `e`'s curve over its
/// interval, each with its slack, for a cylinder's levels ([`curve_level_range`]). `None` for
/// a collapsed edge or another level.
fn edge_level_range(
    e: scx_brep::Edge<'_>,
    l: Level,
    acc: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<[(f64, f64); 2]>, LocalError> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    curve_level_range(curve, *interval, l, acc, meter)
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
    meter: &mut Meter<'_>,
) -> Result<Option<[(f64, f64); 2]>, LocalError> {
    let Level::Cylinder { origin, axis, .. } = l else {
        return Ok(None);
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
                let found = solved(curve, *interval, origin, axis, acc, meter, &mut at)?;
                return Ok(found.map(|()| extremes(at, l, origin, acc)));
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
        _ => {
            if let Some(round) = round_the_axis(curve, *interval, l, origin, acc, meter)? {
                return Ok(Some(round));
            }
            if solved(curve, *interval, origin, axis, acc, meter, &mut at)?.is_none() {
                return Ok(None);
            }
        }
    }
    Ok(Some(extremes(at, l, origin, acc)))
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

/// The extreme levels along a spline `curve` that runs round the axis of `l`, as the rails of a spline round of a
/// turned body do. The squared distance from the axis over each of its pieces is the quotient of two Bernstein forms and lies
/// between the least and the greatest quotient of their coefficients ([`scx_nurbs::radial`]): that bounds the nearest distance from below and
/// the farthest from above, and the curve's own points at the pieces' ends bound them from the other side. Each level is the middle
/// of its two bounds, with half of what is between them on its slack. `None` for any other curve, and where a level is not
/// known to half of `acc` that way.
///
/// Every point of such a curve is as good as nearest, so the search for the nearest and the farthest
/// ([`solved`]) has nothing to find, and splits the curve down to its smallest pieces (issue #2875).
///
/// perf: one evaluation for a curve whose start does not run round the axis, else one reading of each of its
/// pieces, paid one by one; a curve whose pieces are too long for it is searched after.
fn round_the_axis(
    curve: &Curve,
    interval: scx_num::extent1d::Extent1d,
    l: Level,
    origin: Point3,
    acc: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<[(f64, f64); 2]>, LocalError> {
    /// The sine of the angle to the circle from which a start does not run round the axis.
    const ASIDE: f64 = 1.0e-3;
    let (Level::Cylinder { axis, .. }, Curve::Nurbs(net)) = (l, curve) else {
        return Ok(None);
    };
    let (first, last) = net.knot_vector().ends();
    if !(first <= interval.min() && interval.max() <= last) {
        return Ok(None);
    }
    meter.spend(1)?;
    let jet = curve.jet::<1>(interval.min(), scx_nurbs::Approach::Above);
    let (start, along) = (curve.point(interval.min()), jet.d[0]);
    let out = start - (origin + axis * axis.dot(start - origin));
    let round = axis.cross(out);
    let run = along.dot(round);
    if !(run.abs() >= (1.0 - ASIDE) * along.length() * round.length() && run != 0.0) {
        return Ok(None);
    }
    // the distances bounded from outside, and those of points of the curve
    let (mut bound, mut met) = ([f64::INFINITY, 0.0_f64], [f64::INFINITY, 0.0_f64]);
    let mut from = interval.min();
    let inside = net.knot_vector().breakpoints_from(from).map(|(t, _)| t);
    let inside = inside
        .skip_while(|&t| t <= interval.min())
        .take_while(|&t| t < interval.max());
    for to in inside.chain([interval.max()]) {
        meter.spend(1)?;
        let Some(square) = net.axis_sq_range(from, to, origin, axis) else {
            return Ok(None);
        };
        let over = square.sqrt();
        bound = [bound[0].min(over.lo), bound[1].max(over.hi)];
        let rho = axis_distance(origin, axis, curve.point(from)).0;
        met = [met[0].min(rho), met[1].max(rho)];
        from = to;
    }
    let rho = axis_distance(origin, axis, curve.point(from)).0;
    met = [met[0].min(rho), met[1].max(rho)];
    if !(met[0] - bound[0] <= acc && bound[1] - met[1] <= acc) {
        return Ok(None);
    }
    let centre = origin + axis * axis.dot(start - origin);
    let level = |bound: f64, met: f64| {
        let (middle, half) = (0.5 * (bound + met), 0.5 * (bound - met).abs());
        let (h, slack) = level_height(l, centre + out * (middle / out.length()), acc);
        // the rounding of the points met, as in `extremes`
        (h, slack + half + gamma(16) * (start - origin).length())
    };
    // the levels of a wall with its solid outside fall with the distance
    let (near, far) = (level(bound[0], met[0]), level(bound[1], met[1]));
    Ok(Some(if near.0 <= far.0 {
        [near, far]
    } else {
        [far, near]
    }))
}

/// The points of `curve` over `interval` nearest to and farthest from the axis through
/// `origin` along `axis`, seen along it, pushed to `at` ([`curve_level_range`]); `None` where
/// the search fails. Its work and its stop are the meter's.
fn solved(
    curve: &Curve,
    interval: scx_num::extent1d::Extent1d,
    origin: Point3,
    axis: Vec3,
    acc: f64,
    meter: &mut Meter<'_>,
    at: &mut Vec<Point3>,
) -> Result<Option<()>, LocalError> {
    let Some(view) = axis.normalized() else {
        return Ok(None);
    };
    for farthest in [false, true] {
        let query = PointQuery::Projected {
            at: origin,
            view,
            farthest,
        };
        // O(the curve's pieces): one certified zero search, as the pin's solve.
        let found = meter.walk(|budget, stop| {
            match curve.point_solve(interval, query, acc, budget, stop) {
                Ok(found) => Ok(Some(found)),
                Err(PropertyError::Exhausted(e)) => Err(CurveError::Exhausted(e)),
                Err(PropertyError::Stopped) => Err(CurveError::Stopped),
                Err(_) => Ok(None),
            }
        })?;
        let Some(found) = found else {
            return Ok(None);
        };
        for a in found {
            match a.at {
                Zero::At(t) | Zero::Near(t) => at.push(curve.point(t)),
                Zero::Along(run) => at.extend([run.min(), run.max()].map(|t| curve.point(t))),
            }
        }
    }
    Ok(Some(()))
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
    meter: &mut Meter<'_>,
) -> Result<Option<Closing>, LocalError> {
    let Some(face) = body.face(c) else {
        return Ok(None);
    };
    let acc = |v: scx_brep::Vertex<'_>| tol.max(v.accuracy().map_or(0.0, |r| r.acc.length().mm()));
    let mut far: Vec<(f64, f64)> = Vec::new();
    let mut tolerance = 0.0_f64;
    let mut on = false;
    let mut edges = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        meter.spend(looks(e))?;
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
            return Ok(None);
        }
        edges.push((e, ends_far, e_acc));
    }
    let Some(&(top, top_slack)) = far.iter().max_by(|x, y| x.0.abs().total_cmp(&y.0.abs())) else {
        return Ok(None);
    };
    let at_top = |(h, slack): (f64, f64)| (h - top).abs() <= slack + top_slack;
    if !on || !far.iter().all(|&x| at_top(x)) {
        return Ok(None);
    }
    let (band_lo, band_hi) = if top > 0.0 { (0.0, top) } else { (top, 0.0) };
    let mut top_edges = Vec::new();
    for (e, ends_far, e_acc) in edges {
        if e.fins().any(|x| moved.contains(x.face)) {
            continue;
        }
        let Some([lo, hi]) = edge_level_range(e, l, e_acc, meter)? else {
            return Ok(None);
        };
        if lo.0 < band_lo - lo.1 - top_slack || hi.0 > band_hi + hi.1 + top_slack {
            return Ok(None);
        }
        if ends_far == 2 {
            if !(at_top(lo) && at_top(hi)) {
                return Ok(None);
            }
            top_edges.push(e);
        }
    }
    let mut staying = Vec::new();
    let mut merges = true;
    let mut read = BTreeSet::from([c]);
    for e in top_edges {
        for g in e.fins().map(|x| x.face) {
            let Some(gf) = body.face(g).filter(|_| read.insert(g)) else {
                continue;
            };
            let mut on_top = true;
            for e in gf.uses().map(scx_brep::Use::edge) {
                meter.spend(looks(e))?;
                let ends = [e.start(), e.end()];
                on_top = ends
                    .into_iter()
                    .all(|v| at_top(level_height(l, v.point(), acc(v))));
                if !on_top {
                    break;
                }
            }
            if on_top {
                staying.push(g);
                merges = false;
            }
        }
    }
    Ok(Some(Closing {
        height: top,
        tolerance,
        // Read by `landing` alone, which takes planes: a level's closing tells nothing finer.
        told: tolerance,
        staying,
        merges,
        across: Across::Slope(1.0),
        at_corner: false,
    }))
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
            let (mut free, stop) = (Budget::unlimited(), Stop::new());
            let meter = &mut Meter::new(&mut free, &stop);
            let [lo, hi] = curve_level_range(&curve, ivl, l, 1e-9, meter)
                .unwrap()
                .unwrap();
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

    /// A cubic in 64 pieces that waves `a` to either side of a circle of radius 6 about z, five times in a turn.
    fn wavy(a: f64, back: bool) -> Curve {
        const PIECES: u32 = 64;
        let step = core::f64::consts::TAU / f64::from(PIECES);
        let at = |k: u32| {
            let k = if back { PIECES - k } else { k };
            let t = f64::from(k) * step;
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            let (r, dr) = (
                6.0 + a * fmath::cos(5.0 * t),
                -5.0 * a * fmath::sin(5.0 * t),
            );
            let way = if back { -1.0 } else { 1.0 };
            let p = Point3::new(r * c, r * s, 4.0);
            let d = Vec3::new(dr * c - r * s, dr * s + r * c, 0.0);
            (p, d * (way * step / 3.0))
        };
        let mut poles = vec![at(0).0.to_array()];
        let mut knots = vec![0.0; 4];
        for k in 0..PIECES {
            let ((p, d), (q, e)) = (at(k), at(k + 1));
            poles.extend([p + d, q - e, q].map(Point3::to_array));
            knots.extend([f64::from(k + 1); 3]);
        }
        knots.push(f64::from(PIECES));
        let knots = scx_nurbs::KnotVector::new(3, knots).unwrap();
        let net = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
        Curve::Nurbs(std::sync::Arc::new(net))
    }

    /// A spline rail round the axis is read a piece at a time, whichever way it runs and whichever side the solid is on: its
    /// levels hold every one sampled, each within its slack of one. A grant one short and a stop come out as themselves.
    #[test]
    fn a_wavy_rails_level_range_is_read_by_its_pieces() {
        let acc = 1e-5;
        let ivl = Extent1d::new(0.0, 64.0).unwrap();
        for (a, sign, back) in [
            (0.0, 1.0, false),
            (4e-6, 1.0, false),
            (4e-6, -1.0, true),
            (9e-6, 1.0, true),
            (1e-4, -1.0, false),
        ] {
            let curve = wavy(a, back);
            let l = Level::Cylinder {
                origin: Point3::new(0.0, 0.0, 1.0),
                axis: Vec3::Z,
                radius: 5.0,
                sign,
            };
            let (mut free, stop) = (Budget::unlimited(), Stop::new());
            let meter = &mut Meter::new(&mut free, &stop);
            let [lo, hi] = curve_level_range(&curve, ivl, l, acc, meter)
                .unwrap()
                .unwrap();
            let work = free.used();
            assert_eq!(work, 65, "{a}");
            let (mut slo, mut shi) = (f64::INFINITY, f64::NEG_INFINITY);
            for i in 0..=20_000 {
                let (h, _) = level_height(l, curve.point(64.0 * f64::from(i) / 20_000.0), 0.0);
                (slo, shi) = (slo.min(h), shi.max(h));
            }
            for ((h, slack), seen) in [(lo, slo), (hi, shi)] {
                assert!(slack <= 1.6 * acc, "{a}: {slack}");
                assert!((h - seen).abs() <= slack - acc + 1e-9, "{a}: {h} {seen}");
            }
            let mut short = Budget::new(work - 1);
            let got = curve_level_range(&curve, ivl, l, acc, &mut Meter::new(&mut short, &stop));
            let kind = scx_num::error::ErrorKind::Exhausted;
            assert!(got.is_err_and(|e| e.kind() == kind), "{a}");
            stop.set();
            let mut free = Budget::unlimited();
            let got = curve_level_range(&curve, ivl, l, acc, &mut Meter::new(&mut free, &stop));
            assert!(matches!(got, Err(LocalError::Stopped)), "{a}");
        }
    }

    /// Whether a side of a post closes in part where its top lands: each face the landing joins or closes is
    /// paid for once, not once for each side, and a grant that ends on the way is spent. No side does.
    #[test]
    fn the_faces_of_a_landing_are_listed_once() {
        let doc = scx_brep::Document::default();
        let mut own = scx_brep::op::PlainCx::new();
        let n = 24_u32;
        let ring = |z: f64| {
            (0..n).map(move |i| {
                let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
                Point3::new(20.0 * fmath::cos(a), 20.0 * fmath::sin(a), z)
            })
        };
        let corners: Vec<Point3> = ring(0.0).chain(ring(10.0)).collect();
        let k = n as usize;
        let mut rings: Vec<Vec<usize>> = vec![(0..k).rev().collect(), (k..2 * k).collect()];
        rings.extend((0..k).map(|i| vec![i, (i + 1) % k, k + (i + 1) % k, k + i]));
        let post = scx_make::polyhedron(&corners, &rings, &mut own.cx(&doc))
            .unwrap()
            .body;
        let top = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 5.0);
        let top = post.faces().find(top).unwrap().id();
        let stop = Stop::new();
        let read = |others: u32, grant: u64| {
            let others: Vec<FaceId> = (0..others).map(|i| FaceId::from_raw(1000 + i)).collect();
            let mut budget = Budget::new(grant);
            let meter = &mut Meter::new(&mut budget, &stop);
            let made = closes_in_part(&post, top, &others, &others, meter);
            (budget.used(), made)
        };
        let (bare, made) = read(0, u64::MAX);
        assert!(!made.unwrap());
        let (all, made) = read(300, u64::MAX);
        assert!(!made.unwrap());
        assert_eq!(all, bare + 600);
        for grant in 0..all {
            let (_, made) = read(300, grant);
            let spent = |e: &LocalError| e.kind() == scx_num::error::ErrorKind::Exhausted;
            assert!(made.as_ref().is_err_and(spent), "{grant}: {made:?}");
        }
        stop.set();
        assert!(matches!(read(300, u64::MAX), (0, Err(LocalError::Stopped))));
    }

    /// The flat top of a post of `n` sides is lowered: each wall beside it is read, and paid for, before any is said
    /// to close. Its foot is level, or aslant so that no wall closes and each is a miss. A grant of nothing reads
    /// nothing, one short of the whole ends the read, and so does a stop at any place on the way.
    #[test]
    fn what_a_move_closes_is_paid_for_from_the_picks_on() {
        let doc = scx_brep::Document::default();
        let post = |n: u32, lean: f64| {
            let k = n as usize;
            let at = |up: bool| {
                (0..n).map(move |i| {
                    let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
                    let (x, y) = (20.0 * fmath::cos(a), 20.0 * fmath::sin(a));
                    Point3::new(x, y, if up { 10.0 } else { lean * x })
                })
            };
            let corners: Vec<Point3> = at(false).chain(at(true)).collect();
            let mut rings: Vec<Vec<usize>> = vec![(0..k).rev().collect(), (k..2 * k).collect()];
            rings.extend((0..k).map(|i| vec![i, (i + 1) % k, k + (i + 1) % k, k + i]));
            let mut own = scx_brep::op::PlainCx::new();
            let made = scx_make::polyhedron(&corners, &rings, &mut own.cx(&doc));
            made.unwrap().body
        };
        let read = |body: &Brep, grant: u64, stop_after: Option<u64>| {
            let top = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 9.0);
            let top = body.faces().find(top).unwrap().id();
            let stop = Stop::new();
            let mut budget = Budget::new(grant);
            let asks = [(top, Length::from_mm(-1.0))];
            let mut meter = Meter::new(&mut budget, &stop);
            meter.stop_after = stop_after;
            let made = kept_on_a_slope(body, &asks, &mut meter);
            (budget.used(), made)
        };
        for lean in [0.0, 0.1] {
            for n in [6_u32, 12] {
                let body = post(n, lean);
                let (all, made) = read(&body, u64::MAX, None);
                assert_eq!(made.unwrap(), None);
                // The ask twice and its level, the outline, and four edges a wall; a level foot is read from each.
                let foot = if lean == 0.0 { n * n } else { 0 };
                assert_eq!(all, u64::from(3 + 5 * n + foot), "{n} {lean}");
                for grant in 0..all {
                    let (used, made) = read(&body, grant, None);
                    let spent = |e: &LocalError| e.kind() == scx_num::error::ErrorKind::Exhausted;
                    assert!(made.as_ref().is_err_and(spent), "{grant}: {made:?}");
                    // Nothing past the grant but the look that did not fit.
                    assert!(used <= grant + 2, "{grant}: {used}");
                    let (used, made) = read(&body, u64::MAX, Some(grant));
                    assert!(used <= grant + 2, "{grant}: {used}");
                    assert!(matches!(made, Err(LocalError::Stopped)) || grant + 2 > all);
                }
                assert_eq!(read(&body, all, None).1.unwrap(), None);
            }
        }
    }

    /// A corner of the body's own, as high as the resolution or higher, divides no line, whatever is stored; one surely
    /// lower may, and one within the stored bounds does. Beside the origin and far from it.
    #[test]
    fn a_corner_as_high_as_the_resolution_divides_no_line() {
        let zone = 1e-5;
        for far in [0.0, 1000.0] {
            let at = |x: f64, y: f64| Point3::new(far + x, far + y, 0.0);
            let off = |h: f64, stored| {
                off_the_line([at(0.0, 0.0), at(4.0, h), at(8.0, 0.0)], stored, zone)
            };
            assert_eq!(off(0.0, 0.0), Off::No);
            assert_eq!(off(4e-6, 0.0), Off::Less);
            assert_eq!(off(4e-6, 5e-6), Off::No);
            assert_eq!(off(zone - 1e-9, 0.0), Off::Less);
            assert_eq!(off(zone, 0.0), Off::Yes);
            assert_eq!(off(zone + 1e-9, 0.0), Off::Yes);
            // The stored bounds do not make a line of it.
            assert_eq!(off(zone, zone), Off::Yes);
            assert_eq!(off(zone - 1e-9, zone), Off::No);
            assert_eq!(off(-zone, 0.0), Off::Yes);
        }
        let [a, b] = [Point3::ORIGIN, Point3::new(8.0, 0.0, 0.0)];
        for x in [-1.0, 0.0, 8.0, 9.0] {
            let m = Point3::new(x, 0.0, 0.0);
            assert_eq!(off_the_line([a, m, b], 0.0, zone), Off::Yes, "{x}");
        }
    }

    /// The same corner, moved far along each axis: one as high as the resolution stays wherever it is, and with bounds
    /// stored too, and one on the line divides it.
    #[test]
    fn where_a_corner_stands_does_not_say_whether_it_divides_a_line() {
        let zone = 1e-5;
        for far in [
            0.0,
            1e8,
            f64::from(1 << 30),
            -f64::from(1 << 30),
            2.0 * f64::from(1 << 30),
        ] {
            for to in [Vec3::X, Vec3::Y, Vec3::Z] {
                let at = |x: f64, y: f64| Point3::new(x, y, 0.0) + to * far;
                for stored in [0.0, zone, 1.0] {
                    let off = |h: f64| {
                        off_the_line([at(0.0, 0.0), at(4.0, h), at(8.0, 0.0)], stored, zone)
                    };
                    assert_eq!(off(0.0), Off::No, "{far} {to:?} {stored}");
                    for h in [zone, 1.1e-5, 2e-5] {
                        assert_eq!(off(h), Off::Yes, "{far} {to:?} {stored} {h}");
                        assert_eq!(off(-h), Off::Yes, "{far} {to:?} {stored} -{h}");
                    }
                }
            }
            // Square to the height the place counts for nothing below the resolution either.
            let at = |x: f64, y: f64| Point3::new(x, y, far);
            let low = [at(0.0, 0.0), at(4.0, 8e-6), at(8.0, 0.0)];
            assert_eq!(off_the_line(low, 0.0, zone), Off::Less, "{far}");
        }
        // So far off that the last digit is as large as the resolution, nothing can be told.
        let far = 1e12;
        let on = [0.0, 4.0, 8.0].map(|x| Point3::new(x, far, 0.0));
        assert_eq!(off_the_line(on, zone, zone), Off::Yes);
    }

    /// A corner close to one end of a long line is read the same from either end: from the far one alone the rounding of
    /// the long way hides it.
    #[test]
    fn a_corner_is_read_the_same_from_both_ends_of_the_line() {
        let zone = 1e-5;
        for (long, h, stands) in [
            (100.0, 0.0, Off::No),
            (1e5, 0.000_009_999_999_999_9, Off::Less),
            (5e9, 0.0, Off::No),
            (1e10, 0.0, Off::No),
            (5e9, zone, Off::Yes),
        ] {
            let (a, b) = (Point3::ORIGIN, Point3::new(long, 0.0, 0.0));
            let m = Point3::new(0.000_015, h, 0.0);
            assert_eq!(off_the_line([a, m, b], 0.0, zone), stands, "{long} {h}");
            assert_eq!(
                off_the_line([b, m, a], 0.0, zone),
                stands,
                "{long} {h} back"
            );
        }
        // Off every axis and off the origin, at either end and between.
        for long in [1.0, 1e3, 1e6, 1e9] {
            let way = Vec3::new(0.6, 0.48, 0.64);
            let up = Vec3::new(-0.8, 0.36, 0.48);
            let a = Point3::new(3.0, -7.0, 11.0);
            let b = a + way * long;
            for along in [1.5e-5, 0.3 * long, 0.5 * long, long - 1.5e-5] {
                for h in [0.0, 2e-6, 9.99e-6, zone, 2e-5] {
                    for stored in [0.0, 3e-6] {
                        let m = a + way * along + up * h;
                        let [there, back] =
                            [[a, m, b], [b, m, a]].map(|p| off_the_line(p, stored, zone));
                        assert_eq!(there, back, "{long} {along} {h} {stored}");
                        assert!(h < zone || there == Off::Yes, "{long} {along} {h}");
                    }
                }
            }
        }
    }

    /// A step 12 x 12 on ground that climbs from its foot and rises along y, up to the top's far corner: the top is
    /// lowered past the side between, which is kept. What that costs does not change with the slots the body has free,
    /// nor with whether the edges at its corners are found already, and does not find them. A grant one short of it at
    /// any place ends the reading, and so does a stop.
    #[test]
    fn a_wall_kept_on_a_slope_is_read_from_the_moved_faces_alone() {
        let doc = scx_brep::Document::default();
        let mut own = scx_brep::op::PlainCx::new();
        let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let corners = [
            at(0.0, 0.0, -5.0),
            at(20.0, 0.0, -5.0),
            at(20.0, 12.0, -5.0),
            at(0.0, 12.0, -5.0),
            at(0.0, 0.0, 1.5),
            at(12.0, 0.0, 1.5),
            at(12.0, 12.0, 1.5),
            at(0.0, 12.0, 1.5),
            at(12.0, 0.0, 0.0),
            at(20.0, 0.0, 4.0),
            at(20.0, 12.0, 5.5),
        ];
        let rings: [&[usize]; 8] = [
            &[0, 3, 2, 1],
            &[0, 1, 9, 8, 5, 4],
            &[1, 2, 10, 9],
            &[2, 3, 7, 6, 10],
            &[3, 0, 4, 7],
            &[4, 5, 6, 7],
            &[8, 6, 5],
            &[8, 9, 10, 6],
        ];
        let rings = rings.map(<[usize]>::to_vec);
        let step = scx_make::polyhedron(&corners, &rings, &mut own.cx(&doc));
        let step = step.unwrap().body;
        let level = |n: usize, z: f64| {
            let on = |f: &scx_brep::Face<'_>| {
                f.uses().count() == n && f.uses().all(|u| u.start().point().z >= z)
            };
            step.faces().find(on).unwrap().id()
        };
        let (top, side) = (level(4, 1.5), level(3, 0.0));
        let read = |body: &Brep, grant: u64, stop_after: Option<u64>| {
            let stop = Stop::new();
            let mut budget = Budget::new(grant);
            let mut meter = Meter::new(&mut budget, &stop);
            meter.stop_after = stop_after;
            let made = kept_on_a_slope(body, &[(top, Length::from_mm(-2.5))], &mut meter);
            (budget.used(), made)
        };
        let found = |body: &Brep| format!("{body:?}").contains("adjacency: true");
        let free = |n: u32| {
            let mut draft = step.edit();
            draft.skip(scx_brep::EntityKind::Edge, n).unwrap();
            draft.skip(scx_brep::EntityKind::Vertex, n).unwrap();
            draft.finish(&doc).unwrap().0
        };
        let (all, made) = read(&free(0), u64::MAX, None);
        assert_eq!(made.unwrap(), Some(side));
        for n in [0, 8_192, 65_536] {
            let body = free(n);
            assert!(!found(&body));
            for warm in [false, true] {
                if warm {
                    body.read_stars_by(|_| Ok::<_, LocalError>(())).unwrap();
                    assert!(found(&body));
                }
                let (used, made) = read(&body, u64::MAX, None);
                assert_eq!((used, made.unwrap()), (all, Some(side)), "{n} {warm}");
                for grant in 0..all {
                    let (used, made) = read(&body, grant, None);
                    assert!(made.is_err_and(|e| e.spent()) && used <= grant + 2);
                    let (used, made) = read(&body, u64::MAX, Some(grant));
                    let stopped = matches!(made, Err(LocalError::Stopped));
                    assert!(stopped || grant + 2 > all, "{n} {grant}: {made:?}");
                    assert!(used <= grant + 2, "{grant}: {used}");
                }
                assert_eq!(found(&body), warm);
            }
        }
    }

    /// Whether two faces lie in one plane is read from the boxes of both, and they from their trims: every use is paid
    /// for, the same the first time and after, and a grant that ends on the way is spent.
    #[test]
    fn the_boxes_of_two_faces_in_one_plane_are_paid_for_by_their_uses() {
        let doc = scx_brep::Document::default();
        for n in [6_u32, 48] {
            let k = n as usize;
            let ring = |z: f64| {
                (0..n).map(move |i| {
                    let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
                    Point3::new(20.0 * fmath::cos(a), 20.0 * fmath::sin(a), z)
                })
            };
            let corners: Vec<Point3> = ring(0.0).chain(ring(10.0)).collect();
            let mut rings: Vec<Vec<usize>> = vec![(0..k).rev().collect(), (k..2 * k).collect()];
            rings.extend((0..k).map(|i| vec![i, (i + 1) % k, k + (i + 1) % k, k + i]));
            let mut own = scx_brep::op::PlainCx::new();
            let post = scx_make::polyhedron(&corners, &rings, &mut own.cx(&doc));
            let post = post.unwrap().body;
            let top = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 5.0);
            let top = post.faces().find(top).unwrap();
            let e = top.uses().next().unwrap().edge();
            let read = |grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let meter = &mut Meter::new(&mut budget, stop);
                let made = in_one_plane(&post, [(top.id(), Vec3::Z); 2], [e, e], 1e-5, meter);
                (budget.used(), made)
            };
            let go = Stop::new();
            let points: u64 = top.uses().map(|u| 1 + u.geom().stored_points()).sum();
            for grant in 0..2 + 2 * points {
                let (_, made) = read(grant, &go);
                assert!(made.is_err_and(|e| e.spent()), "{n} {grant}");
            }
            let (first, made) = read(u64::MAX, &go);
            assert!(made.unwrap() && first >= 2 + 2 * points);
            assert_eq!(read(u64::MAX, &go).0, first);
            go.set();
            assert!(matches!(read(u64::MAX, &go), (0, Err(LocalError::Stopped))));
        }
    }
}
