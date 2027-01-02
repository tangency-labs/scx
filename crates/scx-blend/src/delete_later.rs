// Written for solidcorex. Apache-2.0.
//! Delete Face of a round that ends in a later round's corner patch (row `PF4855`, pin #30837;
//! SolidCraft's `kernel-solidcore/src/delete_face/later_round.rs`, `corner_patch`,
//! `later_round` and `heal_through_later_round`, and `delete_face.rs`
//! `heal_selection_joining`): [`delete_faces_past_later_round`].
//!
//! An upright round whose foot a later round runs round (from a side across a bottom round
//! and on over the upright's end) ends in that round's free-form corner patch. The patch was
//! made for the round's own surface: no extension of the neighbours closes the gap
//! ([`scx_local::delete_faces`] refuses). So the later round comes off first, the patch with
//! it, then the selection, and the later round goes back on the edges it ran along that are
//! still there, at its radius: its corner is made anew against the sharp edge, as if the
//! selected round had never been there.
//!
//! **The later round** (the pin's `later_round`): the patch's ends are sections of the round,
//! arcs of its radius, where it meets the round's next face; the round runs on across every
//! such arc into faces of that radius (a cylinder, sphere or torus of it, or another free-form
//! face), never into a selected face or a plane. Its radius is the least radius of the patch's
//! arcs (its rails may be arcs of larger radii along a support). A free-form face beside a
//! selected face is a later round's patch (the pin's `corner_patch`) where that round has more
//! than one face and its radius is not the selected face's own (a round of the same radius
//! running on from it is the next round of its own chain). So is a piece of a ring whose tube is the
//! round: the later round rolled round the selected round's end, as round a pocket's floor or a boss's
//! top; only beside a selected face that is a round itself, smooth into two faces and into the ring. (A ring's radius
//! is its tube's: its rail round a thin post's foot is a smaller circle.) This is a rule about the shape, not about who made it: a face drawn with that
//! tube and those joins counts as a later round's too. Where the selection
//! ends in several later rounds of one radius (on both sides of a wall), they come off and go back
//! together; rounds of two radii are refused by name. Where a free-form patch is among them it decides
//! the radius.
//!
//! **Putting it back**: each of the later round's faces not beside the selection is marked by a
//! point inside it (its middle; else the middle of one of its rails). Each mark's edge on the
//! sharp body is the crease nearest it between two faces the round ran along (its rails' faces,
//! traced through the two deletions), within twice the radius; else the nearest crease (the
//! pin's `nearest(true)` then `nearest(false)`). An edge whose tangency is undecided is taken
//! only between two rails' faces. Those edges are rounded at the radius, mitred (SolidCraft's
//! `fillet`). The result is taken only where, at each mark, the nearest face lies within the
//! zone and on the same surface as the later round's face there
//! ([`scx_surface::same_surface`]): a later round with other options than this rebuild (its own
//! radius per edge, a law) differs there and is refused rather than changed. Each such face is
//! named for the face it replaces ([`Origin::Face`]).
//!
//! **Not ported here** (row `PF4891`, after `PF4890`): the pin's undo of a later feature by the
//! body the timeline had before it (`with_earlier`, `undo_near`, `past_later_neighbour`, the
//! bounded-cut guard). It needs the application's timeline; scx's blend refuses the pin's own
//! cases for it today (`PF4890`). Where the later round does not come off by its neighbours,
//! or the selection does not come off once it is gone, this refuses. A later round chain
//! ending in its corner patch comes off at the pin's shorter extension distance (rows `PF4899`,
//! `PF4971`: the rings grow from where their faces were made, as the pin's from its surfaces'
//! domains), as in the pin's block and pocket cases.
//!
//! **Differences from the pin**: the pin's result check (`passes`, a full validity check) is
//! not run: an operation does not check itself, its caller does (ruling 12-08). Free-form faces
//! of the later round are compared by their records only, not by the pin's blend definitions
//! (`same_round`); such a later round is refused.

use core::convert::Infallible;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_bodyq::{BodyqError, Tangency, closest_to_point, tangent_all_along};
use scx_brep::op::{Cx, Done, NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Origin, Origins};
use scx_curve::{Curve, CurveError};
use scx_local::{
    DeleteRefusal, DeleteUnsupported, Deleted, LocalCause, LocalDefect, LocalError, delete_as_step,
    delete_cut_flat, delete_faces, delete_picks_alone,
};
use scx_num::budget::{Budget, Exhausted};
use scx_num::cert::Owed;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_surface::{SpindleView, Surface, SurfaceError};

use crate::{
    BlendAsk, BlendEnd, BlendOptions, EdgeExtension, EdgeOverflow, EndAt, EndStyle, EndsNow,
    InsertError, Size, SurfaceExtension, TurnChoice, blend_ends, blend_step, ends_by_choice,
    ends_shown, ends_stay, ends_that_follow, flat_ends, name_ends_left, say_ends_gone, square_ends,
    with_flat_ends_covered,
};

/// `body` less `faces`, the gap closed ([`scx_local::delete_faces`]), and where that is refused
/// because a deleted round ends in a later round's corner patch, the later round taken off,
/// the faces deleted and the later round put back on the sharp edges (module docs).
///
/// Where no later round is there, a dome or a tip that stands on one flat rim is cut off at it
/// ([`delete_cut_flat`]), the last of the pin's order (row `PF14092`).
///
/// The second route runs only on the first's refusal: the pin's own order
/// (`heal_selection_joining`: `delete_rounds`, then `heal_through_later_round`), recorded owing
/// [`Owed::PinRetry`] where it builds (row `RD98`).
///
/// # Errors
///
/// [`scx_local::delete_faces`]'s refusal where no later round's corner patch lies beside the
/// faces, or a piece of a ring does and that later round cannot be taken off and put back;
/// [`DeleteRefusal::LaterRoundCorner`] where a free-form patch does and it cannot, or where pieces of
/// rings of two radii do; [`LocalError::Stopped`] when the stop flag was set; a spent budget or a
/// fault met while the later round's ends were read.
pub fn delete_faces_past_later_round(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    // both attempts are on one grant
    let since = (cx.scratch.charged(), cx.scratch.unreported());
    // a round's flat end goes with it (row PF9454)
    let picked = faces;
    let (faces, left) = &with_flat_ends_covered(body, faces, cx)?;
    // The last way: cut off flat at the rim. Its refusal is the one it was given.
    let cut_flat = |refused: LocalError, cx: &mut Cx<'_>| match delete_cut_flat(
        body, faces, refused, since, cx,
    ) {
        Ok(done) => Ok(say_ends_gone(done, body, picked, faces)),
        Err(e) => Err(name_ends_left(body, picked, faces, e, cx)),
    };
    let refused = match delete_faces(body, faces, cx) {
        Ok(done) => {
            return match ends_stay(left) {
                Some(stays) => Err(stays),
                None => Ok(say_ends_gone(done, body, picked, faces)),
            };
        }
        // a stop or a spent budget has refused nothing that a later round could stand behind
        Err(e) if e.spent() => return Err(e),
        Err(e) => e,
    };
    let del: BTreeSet<FaceId> = faces.iter().copied().collect();
    let tol = cx.doc.resolution().zone().mm();
    let LaterRounds { patches, rounds } =
        read(cx, |budget, cx| corner_patches(body, &del, tol, budget, cx))?;
    // A free-form patch decides first.
    let Some(&Patch {
        face: patch,
        by,
        radius,
        ring,
    }) = patches.iter().find(|p| !p.ring).or_else(|| patches.first())
    else {
        // an end that is not shown to close stays
        if !left.is_empty() {
            return Err(name_ends_left(body, picked, faces, refused, cx));
        }
        return cut_flat(refused, cx);
    };
    // The rounds of the one radius go off and back on as one.
    let later = rounds
        .into_iter()
        .filter(|(_, r)| (r - radius).abs() <= tol)
        .flat_map(|(faces, _)| faces)
        .collect();
    // an end that is not shown to close stays, and no other route may take it
    if !left.is_empty()
        || matches!(
            &refused,
            LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::BevelEndStays { .. }))
        )
    {
        return Err(name_ends_left(body, picked, faces, refused, cx));
    }
    // Of two radii neither comes off without the other.
    let other = patches.iter().find(|p| (p.radius - radius).abs() > tol);
    if let Some(&Patch { face, by, .. }) = other.filter(|_| ring) {
        return Err(DeleteRefusal::LaterRoundCorner { face, by }.into());
    }
    let mark = cx.scratch.owed_mark();
    match through_later_round(body, &del, (later, radius), tol, cx)? {
        Some(mut done) => {
            // retry: the pin's fallback after its round removal refused (RD98)
            cx.scratch.owe(Owed::PinRetry, None);
            done.settle(cx.scratch, mark);
            Ok(say_ends_gone(done, body, picked, faces))
        }
        // a ring stands beside a wall as well, whose own refusal says more
        None if ring => cut_flat(refused, cx),
        None => cut_flat(
            DeleteRefusal::LaterRoundCorner { face: patch, by }.into(),
            cx,
        ),
    }
}

/// The edges of face `f` with the face across each, sorted (a seam's own face left out).
fn across(body: &Brep, f: FaceId) -> Vec<(EdgeId, FaceId)> {
    match across_read(body, f, || Ok::<(), Infallible>(())) {
        Ok(out) => out,
        Err(never) => match never {},
    }
}

/// [`across`], `step` asked before each use of the face's loops is read, whose error ends the reading.
fn across_read<E>(
    body: &Brep,
    f: FaceId,
    mut step: impl FnMut() -> Result<(), E>,
) -> Result<Vec<(EdgeId, FaceId)>, E> {
    let mut out = Vec::new();
    for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
        step()?;
        let e = u.record().edge;
        let Some(edge) = body.edge(e) else { continue };
        out.extend(
            edge.fins()
                .map(|fin| fin.face)
                .filter(|&g| g != f)
                .map(|g| (e, g)),
        );
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

/// The radius of edge `e` where it is a circle (a round's section where it is the round's).
fn section(body: &Brep, e: EdgeId) -> Option<f64> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => Some(c.radius().mm()),
        _ => None,
    }
}

/// The one radius of a round's surface: a cylinder's, a sphere's, a torus's tube.
fn round_radius(s: &Surface) -> Option<f64> {
    match s {
        Surface::Cylinder(c) => Some(c.radius().mm()),
        Surface::Sphere(s) => Some(s.radius().mm()),
        Surface::Torus(t) => Some(t.minor().mm()),
        _ => None,
    }
}

/// Whether `s` is free-form: no analytic kind (the pin's `surf_of` is `None`).
const fn free_form(s: &Surface) -> bool {
    matches!(s, Surface::Nurbs(_) | Surface::Procedural(_))
}

fn surface(body: &Brep, f: FaceId) -> Option<&Surface> {
    body.face(f).map(scx_brep::Face::surface)
}

/// [`across`], each use paid for and the stop asked before it is read.
fn across_paid(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(EdgeId, FaceId)>, LocalError> {
    pay(budget, cx)?;
    across_read(body, f, || pay(budget, cx))
}

/// One step of a walk: the stop asked, then the step paid for.
fn pay(budget: &mut Budget, cx: &Cx<'_>) -> Result<(), LocalError> {
    if cx.stop.is_set() {
        return Err(LocalError::Stopped);
    }
    budget.charge(1).map_err(CurveError::Exhausted)?;
    Ok(())
}

/// The radius of the ball that made the ring `s`: a torus's tube, also where the ball circles the axis
/// nearer than its own radius. A ring's rails may be smaller circles than that, as round the foot of a post
/// thinner than its foot round, so they don't tell it.
fn ring_tube(s: &Surface) -> Option<f64> {
    match s {
        Surface::Torus(t) => Some(t.minor().mm()),
        _ => SpindleView::of(s).map(|k| k.minor().mm()),
    }
}

/// The radius of the round whose free-form corner patch lies `beside` these edges: its least arc's.
fn patch_radius(beside: &[(EdgeId, FaceId)], body: &Brep) -> Option<f64> {
    (beside.iter())
        .filter_map(|&(e, _)| section(body, e))
        .reduce(f64::min)
}

/// The faces of the later round of `radius` whose corner patch is `patch` (module docs, the pin's
/// `later_round`), `patch` alone where the round runs into no face.
fn later_round(
    body: &Brep,
    del: &BTreeSet<FaceId>,
    (patch, radius): (FaceId, f64),
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let carries = |g: FaceId| {
        !del.contains(&g) && surface(body, g).is_some_and(|s| !matches!(s, Surface::Plane(_)))
    };
    let fits = |g: FaceId| {
        surface(body, g).is_some_and(|s| match round_radius(s) {
            Some(r) => (r - radius).abs() <= tol,
            None => free_form(s),
        })
    };
    let mut faces = BTreeSet::from([patch]);
    let mut queue = VecDeque::from([patch]);
    while let Some(f) = queue.pop_front() {
        for (e, g) in across_paid(body, f, budget, cx)? {
            if faces.contains(&g) || !carries(g) || !fits(g) {
                continue;
            }
            if section(body, e).is_some_and(|r| (r - radius).abs() <= tol) {
                faces.insert(g);
                queue.push_back(g);
            }
        }
    }
    Ok(faces)
}

/// The free-form faces and ring pieces beside a deleted face `by`, not deleted, that are the corner patches
/// of later rounds of another radius than `by`'s (the pin's `corner_patch`), with their rounds. A ring
/// piece is one where the round rolled round an upright round's foot or top: the ring's tube is the round, and
/// the upright runs on into it smoothly. Each round is walked once and each face beside a
/// deleted one read once, however many of its patches lie there; the reading, the joins and the walks share
/// one budget.
fn corner_patches(
    body: &Brep,
    del: &BTreeSet<FaceId>,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<LaterRounds, LocalError> {
    // each face beside a deleted one, with the edges between them
    let mut found: BTreeMap<(FaceId, FaceId), Vec<EdgeId>> = BTreeMap::new();
    let mut around: BTreeMap<FaceId, Vec<(EdgeId, FaceId)>> = BTreeMap::new();
    for &by in del {
        let beside = across_paid(body, by, budget, cx)?;
        for &(e, f) in &beside {
            if !del.contains(&f) {
                found.entry((f, by)).or_default().push(e);
            }
        }
        around.insert(by, beside);
    }
    let mut out = LaterRounds::default();
    // what each deleted face runs on into, and each free-form face's radius, once read
    let mut supports: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    let mut least: BTreeMap<FaceId, Option<f64>> = BTreeMap::new();
    // the faces whose round runs into no other
    let mut alone: BTreeSet<FaceId> = BTreeSet::new();
    let mut walked: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for ((face, by), between) in found {
        let Some(shape) = surface(body, face) else {
            continue;
        };
        let tube = ring_tube(shape);
        if (tube.is_none() && !free_form(shape)) || alone.contains(&face) {
            continue;
        }
        let radius = match (tube, least.get(&face)) {
            (Some(tube), _) => Some(tube),
            (None, Some(&read)) => read,
            (None, None) => {
                let read = patch_radius(&across_paid(body, face, budget, cx)?, body);
                least.insert(face, read);
                read
            }
        };
        let Some(radius) = radius else {
            continue;
        };
        let other = |r: f64| (r - radius).abs() > tol;
        let own = surface(body, by).and_then(round_radius);
        if !own.is_none_or(other) {
            continue;
        }
        let ring = tube.is_some();
        if ring {
            if own.is_none() || !all_smooth(body, &between, budget, cx)? {
                continue;
            }
            let into = match supports.entry(by) {
                Entry::Occupied(read) => read.into_mut(),
                Entry::Vacant(slot) => {
                    let beside = around.get(&by).map_or(&[][..], Vec::as_slice);
                    slot.insert(smooth_into(body, beside, budget, cx)?)
                }
            };
            // a round runs on into its two supports besides
            if into.iter().filter(|&&g| g != face).count() < 2 {
                continue;
            }
        }
        let known = (walked.get(&face).into_iter().flatten())
            .find(|&&i| out.rounds.get(i).is_some_and(|(_, r)| !other(*r)));
        if known.is_none() {
            let faces = later_round(body, del, (face, radius), tol, budget, cx)?;
            if faces.len() < 2 {
                alone.insert(face);
                continue;
            }
            for &f in &faces {
                walked.entry(f).or_default().push(out.rounds.len());
            }
            out.rounds.push((faces, radius));
        }
        out.patches.push(Patch {
            face,
            by,
            radius,
            ring,
        });
    }
    Ok(out)
}

/// Whether the faces beside each edge of `edges` are shown to meet smoothly there.
fn all_smooth(
    body: &Brep,
    edges: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    for &e in edges {
        if join_paid(body, e, budget, cx)? != Some(true) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The faces among `beside`, a face's edges with the face across each, that it runs on into smoothly: the
/// first three, of which two are left whichever one is asked about.
fn smooth_into(
    body: &Brep,
    beside: &[(EdgeId, FaceId)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut into = BTreeSet::new();
    for &(e, g) in beside {
        if into.len() > 2 {
            break;
        }
        if !into.contains(&g) && join_paid(body, e, budget, cx)? == Some(true) {
            into.insert(g);
        }
    }
    Ok(into)
}

/// The later rounds that end beside the deleted faces.
#[derive(Default)]
struct LaterRounds {
    patches: Vec<Patch>,
    /// The faces of each round, and its radius.
    rounds: Vec<(BTreeSet<FaceId>, f64)>,
}

/// A later round's corner patch.
struct Patch {
    face: FaceId,
    /// The deleted face it lies beside.
    by: FaceId,
    /// The later round's radius.
    radius: f64,
    /// Whether it is a piece of a ring and no free-form patch.
    ring: bool,
}

/// A point of the later round's face `f` to find it again by: its middle, else the middle of
/// one of its rails (an edge to a face not of the round). The pin's `mark`.
fn mark(body: &Brep, later: &BTreeSet<FaceId>, f: FaceId) -> Option<Point3> {
    if let Some(p) = body.face(f).and_then(scx_brep::Face::inner_point) {
        return Some(p);
    }
    across(body, f)
        .into_iter()
        .filter(|(_, g)| !later.contains(g))
        .find_map(|(e, _)| edge_middle(body, e))
}

fn edge_middle(body: &Brep, e: EdgeId) -> Option<Point3> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
        EdgeShape::Collapsed => None,
    }
}

/// How the faces across edge `e` meet ([`tangent_all_along`] within the parallel angle, the
/// pin's `blend::joins` at its `TANGENT`): `Some(true)` smooth, `Some(false)` a crease, `None`
/// undecided. A stop or a spent budget is an error, no undecided join: which edges are smooth
/// decides the round's rails and its nearest edge.
fn join(body: &Brep, e: EdgeId, cx: &mut Cx<'_>) -> Result<Option<bool>, LocalError> {
    read(cx, |budget, cx| join_paid(body, e, budget, cx))
}

/// [`join`] on what is left of `budget`.
fn join_paid(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, LocalError> {
    pay(budget, cx)?;
    let read = tangent_all_along(body, e, PARALLEL_ANGLE_RAD, budget, cx.stop);
    Ok(match answered(read.map(Some), cx)? {
        Some(Tangency::Tangent { .. }) => Some(true),
        Some(Tangency::NotTangent { .. }) => Some(false),
        _ => None,
    })
}

/// Face `g` of the body after `done` followed back to the faces of the body before it it came
/// from: itself while it kept its id (with any faces merged into it), else its face origins.
/// `None` where it came from no face (a round's face, made along an edge).
fn back(done: &Done<Deleted>, g: FaceId) -> Option<BTreeSet<FaceId>> {
    let ch = &done.changes.faces;
    if let Some(origins) = ch.origins(g) {
        let faces: BTreeSet<FaceId> = origins
            .iter()
            .filter_map(|o| match *o {
                Origin::Face(f) => Some(f),
                _ => None,
            })
            .collect();
        return (!faces.is_empty()).then_some(faces);
    }
    let mut faces = BTreeSet::from([g]);
    for m in ch.merged.iter().filter(|m| m.survivor == g) {
        faces.extend(m.absorbed.iter().copied());
    }
    Some(faces)
}

/// Runs `f`, a read on a budget of its own, and notes its work in the scratch: no report carries it,
/// and a step asked after a refusal goes on with the balance ([`Cx::left_since`]).
fn read<R>(cx: &mut Cx<'_>, f: impl FnOnce(&mut Budget, &Cx<'_>) -> R) -> R {
    let mut budget = cx.budget();
    let read = f(&mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    read
}

/// The distance from `p` to edge `e` of `body`; `None` where it is not read. A stop or a spent
/// budget is an error: an edge not read out is not passed over for one farther off.
fn distance_to_edge(
    body: &Brep,
    e: EdgeId,
    p: Point3,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, LocalError> {
    let near = read(cx, |b, cx| closest_to_point(body, &[], &[e], p, b, cx.stop));
    Ok(answered(near, cx)?.map(|n| n.distance.mm()))
}

/// A query's answer, `None` where it has none; one that was stopped or ran out
/// has not answered, and is the operation's error.
fn answered<T>(read: Result<Option<T>, BodyqError>, cx: &Cx<'_>) -> Result<Option<T>, LocalError> {
    match read {
        Ok(read) => Ok(read),
        Err(e) => match e.kind() {
            ErrorKind::Cancelled => Err(LocalError::Stopped),
            ErrorKind::Exhausted => Err(CurveError::Exhausted(Exhausted {
                limit: cx.budget().limit(),
            })
            .into()),
            _ => Ok(None),
        },
    }
}

/// What a failure to read the choice of the later round's ends, or to put the round back, is to
/// the deletion: a stop, a spent
/// budget and a fault are passed up as what they are; a refusal leaves the later round where it is
/// (`None`).
fn passed_up<T>(e: &InsertError, cx: &Cx<'_>) -> Result<Option<T>, LocalError> {
    let why = match e.kind() {
        ErrorKind::Cancelled => return Err(LocalError::Stopped),
        ErrorKind::Exhausted => LocalDefect::Surface(SurfaceError::Exhausted(Exhausted {
            limit: cx.settings.budget,
        })),
        ErrorKind::Defect => LocalDefect::LaterRound(e.name()),
        ErrorKind::Refused | ErrorKind::Unsupported => return Ok(None),
    };
    Err(why.into())
}

/// The rule the round `ask` goes back on `sharp` by, and the ends of it run on, as it ended on `before`,
/// the body without it, with square ends at `caps`: the rule before D166 where that gives every end
/// ([`crate::BlendEnd::as_before`]), else each end by the style it shows.
///
/// # Errors
///
/// As [`crate::blend_ends`]; not a spent budget where the round had no square end, which goes back as it
/// always did.
fn ends_kept(
    (before, sharp): (&Brep, &Brep),
    ask: &BlendAsk,
    caps: &[Point3],
    cx: &mut Cx<'_>,
) -> Result<(EndStyle, Vec<EndAt>), InsertError> {
    let as_before = (EndStyle::AsBefore, Vec::new());
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let was = BlendAsk {
        edges: (ask.edges.iter().copied())
            .filter(|&e| before.edge(e).is_some())
            .collect(),
        ..ask.clone()
    };
    if was.edges.is_empty() {
        return Ok(as_before);
    }
    let ends = match blend_ends(before, &[was], &opts, cx) {
        Ok(ends) => ends,
        Err(e) if caps.is_empty() && e.kind() == ErrorKind::Exhausted => return Ok(as_before),
        Err(e) => return Err(e),
    };
    let near = before.resolution().zone().mm();
    let capped = |end: &BlendEnd| caps.iter().any(|&at| (at - end.point).length() <= near);
    if ends.iter().all(|end| end.as_before(capped(end))) {
        return Ok(as_before);
    }
    let still = blend_ends(sharp, core::slice::from_ref(ask), &opts, cx)?;
    let ran = |x: &&BlendEnd| {
        x.default == EndsNow::Square
            && ends.iter().any(|end| {
                (end.edge, end.vertex) == (x.edge, x.vertex)
                    && end.default == EndsNow::Square
                    && !capped(end)
            })
    };
    let run_on = still.iter().filter(ran).map(|x| EndAt {
        edge: x.edge,
        vertex: x.vertex,
        style: EndStyle::RunOn,
    });
    // beside a top that rises the round goes back by the rule before, which such an end is not told to
    // have left (row PF12983); at the bend of a wall that leans out that rule may go up, and beside an end that
    // stops square the round put back stops there too, as before (#3610)
    let rises = still.iter().filter(|x| x.rises).map(|x| EndAt {
        edge: x.edge,
        vertex: x.vertex,
        style: if x.capped == crate::ends::Capped::No {
            EndStyle::AsBefore
        } else {
            EndStyle::Square
        },
    });
    Ok((EndStyle::Square, run_on.chain(rises).collect()))
}

/// The later rounds `later` of one radius off, the faces `del` off, the later rounds back on (module docs; the pin's
/// `heal_through_later_round` without its timeline undo). `None` where a step does not go or
/// the round put back is not the later round.
fn through_later_round(
    body: &Brep,
    del: &BTreeSet<FaceId>,
    (later, radius): (BTreeSet<FaceId>, f64),
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Deleted>>, LocalError> {
    let borders_selection = |f: FaceId| across(body, f).iter().any(|(_, g)| del.contains(g));
    let Some(marks) = later
        .iter()
        .filter(|&&f| !borders_selection(f))
        .map(|&f| mark(body, &later, f).map(|p| (f, p)))
        .collect::<Option<Vec<(FaceId, Point3)>>>()
    else {
        return Ok(None);
    };
    if marks.is_empty() {
        return Ok(None);
    }
    // the faces each marked face ran along: across the edges it meets tangentially
    let mut rails: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for &(f, _) in &marks {
        let mut on = BTreeSet::new();
        for (e, g) in across(body, f) {
            if !later.contains(&g) && join(body, e, cx)? == Some(true) {
                on.insert(g);
            }
        }
        rails.insert(f, on);
    }

    // 1. The later round off.
    let mut whole: Vec<FaceId> = later.iter().copied().collect();
    // its flat ends with it, and it goes back with the choice they show (row PF9454)
    let mut flats: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    // where it stopped square
    let mut caps: Vec<Point3> = Vec::new();
    for (&f, on) in &rails {
        let mut each = on.iter().copied();
        let (Some(a), Some(b), None) = (each.next(), each.next(), each.next()) else {
            continue;
        };
        match read(cx, |budget, cx| flat_ends(body, f, [a, b], budget, cx.stop)) {
            Ok(ends) => {
                for end in ends {
                    flats.entry(f).or_default().push(end.face);
                    if !whole.contains(&end.face) {
                        whole.push(end.face);
                    }
                }
            }
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(e @ BodyqError::Exhausted { .. }) => return Err(LocalDefect::Query(e).into()),
            Err(_) => return Ok(None),
        }
        // and the flat it stopped square in (row PF9234)
        match read(cx, |budget, cx| {
            square_ends(body, f, [a, b], budget, cx.stop)
        }) {
            Ok(ends) => {
                caps.extend(ends.iter().map(|end| end.at));
                for face in ends.iter().flat_map(crate::SquareEnd::faces) {
                    if !whole.contains(&face) {
                        whole.push(face);
                    }
                }
            }
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(e @ BodyqError::Exhausted { .. }) => return Err(LocalDefect::Query(e).into()),
            Err(_) => return Ok(None),
        }
    }
    // (what this leaves past a flat's outline the round put back may cut: read at the end, PF13934)
    let (unrounded, left) = match delete_as_step(body, &whole, cx) {
        Ok(d) => d,
        Err(e) if e.spent() => return Err(e),
        // (the pin then undoes the round by the body before it: PF4891)
        Err(_) => return Ok(None),
    };
    // 2. The selection off.
    let mut picked: Vec<FaceId> = Vec::new();
    for &d in del {
        for g in unrounded.changes.faces.kept(d) {
            if !picked.contains(&g) {
                picked.push(g);
            }
        }
    }
    if picked.len() != del.len() {
        return Ok(None);
    }
    let sharp = match delete_picks_alone(&unrounded.body, &picked, cx) {
        Ok(d) => d,
        Err(e) if e.spent() => return Err(e),
        // (the pin then undoes a later neighbouring feature: PF4891)
        Err(_) => return Ok(None),
    };
    // each face of the sharp body followed back to the input's
    let to_input = |g: FaceId| -> Option<BTreeSet<FaceId>> {
        let mut out = BTreeSet::new();
        for h in back(&sharp, g)? {
            out.extend(back(&unrounded, h)?);
        }
        Some(out)
    };
    let traced: BTreeMap<FaceId, BTreeSet<FaceId>> = sharp
        .body
        .faces()
        .filter_map(|f| to_input(f.id()).map(|o| (f.id(), o)))
        .collect();
    let left = left.through(&sharp.changes, cx)?;
    let before = unrounded.body.clone();
    let sharp_done = unrounded.then(sharp);
    let sb = &sharp_done.body;
    // 3. The later round's edges on the sharp body.
    let mut joins: BTreeMap<EdgeId, Option<bool>> = BTreeMap::new();
    for e in sb.edges().map(scx_brep::Edge::id) {
        joins.insert(e, join(sb, e, cx)?);
    }
    let mut edges: Vec<EdgeId> = Vec::new();
    // each edge with the later round's face it was found for
    let mut of: Vec<(EdgeId, FaceId)> = Vec::new();
    for &(f, p) in &marks {
        let on = rails.get(&f).cloned().unwrap_or_default();
        let between_rails = |e: EdgeId| -> bool {
            let Some(edge) = sb.edge(e) else { return false };
            let mut sides: Vec<FaceId> = edge.fins().map(|fin| fin.face).collect();
            sides.sort_unstable();
            sides.dedup();
            let froms: Vec<BTreeSet<FaceId>> = sides
                .iter()
                .filter_map(|g| traced.get(g).cloned())
                .collect();
            sides.len() == 2
                && froms.len() == 2
                && froms.iter().all(|o| o.iter().any(|g| on.contains(g)))
                && froms.first() != froms.get(1)
        };
        let mut nearest = |only_rails: bool| -> Result<Option<(EdgeId, f64)>, LocalError> {
            let mut best: Option<(EdgeId, f64)> = None;
            for (&e, &j) in &joins {
                let crease = match j {
                    Some(true) => continue,
                    Some(false) => true,
                    None => false,
                };
                if (only_rails && !between_rails(e)) || (!only_rails && !crease) {
                    continue;
                }
                if let Some(d) = distance_to_edge(sb, e, p, cx)?
                    && best.is_none_or(|(_, b)| d < b)
                {
                    best = Some((e, d));
                }
            }
            Ok(best)
        };
        let railed = nearest(true)?.filter(|&(_, d)| d <= 2.0 * radius);
        let found = match railed {
            Some(found) => Some(found),
            None => nearest(false)?,
        };
        let Some((e, d)) = found else {
            return Ok(None);
        };
        // A round's middle lies within its radius of its sharp edge unless the faces meet at
        // less than 60 degrees; well past that, the edge is not this round's (the pin's bound).
        if d > 2.0 * radius {
            return Ok(None);
        }
        if !edges.contains(&e) {
            edges.push(e);
            of.push((e, f));
        }
    }
    // 4. The later round back on, mitred as SolidCraft's `fillet`.
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(radius)),
        section: Section::Circle,
    };
    // each of its faces with the choice its own ends show (row PF9455)
    let mut listed: Vec<EdgeExtension> = Vec::new();
    let mut parted: Vec<(EdgeId, NotHonoured)> = Vec::new();
    let mut shown: BTreeSet<EdgeId> = BTreeSet::new();
    for &(e, f) in of.iter().filter(|(e, _)| before.edge(*e).is_some()) {
        let one = BlendAsk {
            edges: vec![e],
            ..ask.clone()
        };
        let own = flats.get(&f).map_or(&[][..], Vec::as_slice);
        let ends = match ends_shown((body, f, own), &[], (&before, &one), cx) {
            Ok(ends) => ends,
            Err(e) => return passed_up(&e, cx),
        };
        if let Some(ends) = ends {
            let kept = match ends.on(sb, &one, cx) {
                Ok(kept) => kept,
                Err(e) => return passed_up(&e, cx),
            };
            shown.insert(e);
            listed.extend(kept.listed);
            let why = |vertex| NotHonoured::EndChoiceNotTold { vertex };
            parted.extend(kept.untold.into_iter().map(|(e, v)| (e, why(v))));
        }
    }
    let kept = match ends_kept((&before, sb), &ask, &caps, cx) {
        Ok(kept) => kept,
        Err(e) => return passed_up(&e, cx),
    };
    let opts = BlendOptions {
        ends: kept.0,
        end_at: kept.1,
        turn: TurnChoice::Mitre,
        voids: crate::Voids::Keep,
        surface_extension: SurfaceExtension::Follow,
        edge_extensions: listed,
        ..BlendOptions::default()
    };
    // Ends the choice decides that the later round did not show: not there until the selection
    // went, or made by the one choice where the other end shows the other. They follow the face as
    // before, and the result says so on the round.
    let mut untold: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in ask.edges.iter().filter(|e| !shown.contains(e)) {
        match read(cx, |budget, cx| ends_by_choice(sb, e, budget, cx.stop)) {
            Ok(false) => {}
            Ok(true) => {
                untold.insert(e);
            }
            Err(e) => return passed_up(&e, cx),
        }
    }
    let rounded = match blend_step(sb, &[ask], &opts, cx) {
        Ok(b) => {
            let said = match read(cx, |w, cx| ends_that_follow(sb, &b, &untold, w, cx.stop)) {
                Ok(said) => said,
                Err(e) => return passed_up(&e, cx),
            };
            let mut done = b.done;
            done.report
                .warnings
                .extend(said.into_iter().chain(parted).filter_map(|(e, why)| {
                    let (_, f) = of.iter().find(|(x, _)| *x == e)?;
                    Some(Warning {
                        entity: Entity::Face(*f),
                        kind: WarningKind::PickNotHonoured { why },
                    })
                }));
            done.kind::<Deleted>()
        }
        Err(e) => return passed_up(&e, cx),
    };
    match left.hold(&rounded.body, &rounded.changes, cx) {
        Ok(()) => {}
        Err(e) if e.spent() => return Err(e),
        Err(_) => return Ok(None),
    }
    let mut done = sharp_done.then(rounded);
    // 5. The round put back is the later round done again: at each mark, the nearest face lies
    // on the later round's face's surface (the pin's `same_surface` / `same_round`).
    let res = cx.doc.resolution();
    let all: Vec<FaceId> = done.body.faces().map(scx_brep::Face::id).collect();
    let mut remade: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for &(f, p) in &marks {
        let near = read(cx, |b, cx| {
            closest_to_point(&done.body, &all, &[], p, b, cx.stop)
        });
        let Some(near) = answered(near, cx)? else {
            return Ok(None);
        };
        let Entity::Face(g) = near.member else {
            return Ok(None);
        };
        let (Some(now), Some(was)) = (done.body.face(g), body.face(f)) else {
            return Ok(None);
        };
        let Some(over) = was.bounding_box() else {
            return Ok(None);
        };
        if near.distance.mm() > tol || !same_round(now.surface(), was.surface(), &over, res) {
            return Ok(None);
        }
        remade.entry(g).or_insert(f);
    }
    // the faces put back are named for the later round's faces they replace
    for (g, origins) in &mut done.changes.faces.created {
        if let Some(&f) = remade.get(g) {
            *origins = Origins::new(vec![Origin::Face(f)]);
        }
    }
    Ok(Some(done))
}

/// Whether the round's face `now` lies on the surface of `was` over `over`
/// ([`scx_surface::same_surface`]). A ring whose ball circles its axis nearer than the ball's radius keeps
/// its blend's record, which says what it was rolled between and how far, and differs where the round goes
/// back on other edges: two such are one where they are bands of one torus on one side of its axis.
fn same_round(now: &Surface, was: &Surface, over: &Extent3d, res: Resolution) -> bool {
    if scx_surface::same_surface(now, was, over, res) {
        return true;
    }
    let tol = res.zone().mm();
    let (Some(a), Some(b)) = (SpindleView::of(now), SpindleView::of(was)) else {
        return false;
    };
    let (at, to) = (a.frame(), b.frame());
    let one = |x: Length, y: Length| (x.mm() - y.mm()).abs() <= tol;
    a.generator_part() == b.generator_part()
        && one(a.major(), b.major())
        && one(a.minor(), b.minor())
        && (at.origin() - to.origin()).length() <= tol
        && at.z().cross(*to.z()).length() * over.max_distance_to_point(at.origin()) <= tol
}

#[cfg(test)]
mod tests {
    use std::f64::consts::FRAC_PI_2;

    use scx_boolean::{Cut, imprint_curves};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_curve::Circle;
    use scx_num::budget::Stop;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::Vec3;

    use super::*;
    use crate::{PlanError, TraceError, Unread};

    /// [`corner_patches`] on the context's own budget, as the deletion asks it.
    fn patches(
        body: &Brep,
        picks: &BTreeSet<FaceId>,
        tol: f64,
        cx: &mut Cx<'_>,
    ) -> Result<LaterRounds, LocalError> {
        read(cx, |budget, cx| {
            corner_patches(body, picks, tol, budget, cx)
        })
    }

    /// What stops a read of the later round's ends reaches the caller as what it is.
    #[test]
    fn a_stop_a_spent_budget_and_a_fault_are_told_apart() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let kind = |e: InsertError| passed_up::<()>(&e, &cx).map_err(|e| e.kind());
        assert_eq!(kind(InsertError::Stopped), Err(ErrorKind::Cancelled));
        let spent = InsertError::Exhausted(Exhausted { limit: 1 });
        assert_eq!(kind(spent), Err(ErrorKind::Exhausted));
        let fault = InsertError::Plan(PlanError::Read {
            edge: EdgeId::from_raw(0),
            cause: TraceError::Foot(Unread::Surface(SurfaceError::Defect { reason: "test" })),
        });
        assert_eq!(kind(fault), Err(ErrorKind::Defect));
        assert_eq!(kind(InsertError::OtherDocument), Ok(None));
    }

    /// The distance to an edge that the budget or a stop left unread is an error, so a farther
    /// edge is not taken as the round's.
    #[test]
    fn an_edge_not_read_out_is_not_passed_over() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let side = Length::from_mm(10.0);
        let body = scx_make::block(&Frame::WORLD, [side; 3], &mut plain.cx(&doc))
            .unwrap()
            .body;
        let edge = body.edges().next().unwrap().id();
        let p = Point3::new(1.0, 2.0, 30.0);
        assert!(matches!(
            distance_to_edge(&body, edge, p, &mut plain.cx(&doc)),
            Ok(Some(_))
        ));
        let mut none = PlainCx::with_budget(0);
        let e = distance_to_edge(&body, edge, p, &mut none.cx(&doc)).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
        let cx = &plain.cx(&doc);
        let stopped = answered::<()>(Err(BodyqError::Cancelled), cx);
        assert_eq!(stopped, Err(LocalError::Stopped));
    }

    /// A block 40 x 20 x 30 with its four uprights rounded by 3, then its top by 1 all round, and the
    /// uprights.
    fn under_a_rim() -> (Brep, BTreeSet<FaceId>) {
        let doc = Document::default();
        let size = [40.0, 20.0, 30.0].map(Length::from_mm);
        let mut body = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let cylinders = |b: &Brep| -> BTreeSet<FaceId> {
            b.faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .map(scx_brep::Face::id)
                .collect()
        };
        let mut uprights = BTreeSet::new();
        for (r, rim) in [(3.0, false), (1.0, true)] {
            let (lo, hi) = (body.edges().filter_map(|e| edge_middle(&body, e.id())))
                .fold((f64::MAX, f64::MIN), |(lo, hi), m| {
                    (lo.min(m.z), hi.max(m.z))
                });
            let middle = f64::midpoint(lo, hi);
            let edges = (body.edges().map(scx_brep::Edge::id))
                .filter(|&e| {
                    edge_middle(&body, e).is_some_and(|m| {
                        let at = if rim { hi } else { middle };
                        (m.z - at).abs() < 1e-9
                    })
                })
                .collect();
            let ask = BlendAsk {
                edges,
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            let opts = BlendOptions::default();
            body = crate::blend_with(&body, &[ask], &opts, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .done
                .body;
            if !rim {
                uprights = cylinders(&body);
            }
        }
        assert_eq!(uprights.len(), 4);
        (body, uprights)
    }

    /// Four picks end in four pieces of one later round, which is found once. The walk is paid for before
    /// it is done: one unit less than it needs is a spent budget, and a stop is a stop.
    #[test]
    fn a_later_round_is_walked_once_and_paid_for() {
        let (body, picks) = under_a_rim();
        let doc = Document::default();
        let tol = doc.resolution().zone().mm();
        let read = |limit: u64| {
            patches(
                &body,
                &picks,
                tol,
                &mut PlainCx::with_budget(limit).cx(&doc),
            )
        };
        let all = read(1 << 40).unwrap();
        assert_eq!((all.patches.len(), all.rounds.len()), (4, 1));
        assert!(all.patches.iter().all(|p| p.ring));
        assert_eq!(all.rounds.first().map(|(f, _)| f.len()), Some(8));

        let (mut short, mut enough) = (0, 1_u64 << 40);
        while enough - short > 1 {
            let mid = short.midpoint(enough);
            if read(mid).is_ok() {
                enough = mid;
            } else {
                short = mid;
            }
        }
        for limit in [0, short / 2, short] {
            let e = read(limit).map(|_| ()).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {enough}: {e:?}");
        }

        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        stop.set();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let stopped = patches(&body, &picks, tol, &mut cx).map(|_| ());
        assert_eq!(stopped, Err(LocalError::Stopped));
    }

    /// [`under_a_rim`] with the ring over one upright cut into `n` pieces by its own sections, and that
    /// upright.
    fn under_a_cut_ring(n: u32) -> (Brep, FaceId) {
        let (body, uprights) = under_a_rim();
        let middle = body.bounding_box().unwrap().mid();
        let (by, ring, torus) = (uprights.iter())
            .find_map(|&by| {
                across(&body, by)
                    .into_iter()
                    .find_map(|(_, f)| match surface(&body, f)? {
                        Surface::Torus(t) => Some((by, f, *t)),
                        _ => None,
                    })
            })
            .unwrap();
        let at = torus.frame().origin();
        let up = Vec3::new(0.0, 0.0, 1.0);
        // the quarter about the ring's axis that looks away from the block's middle
        let x = Vec3::new((at.x - middle.x).signum(), 0.0, 0.0);
        let y = Vec3::new(0.0, (at.y - middle.y).signum(), 0.0);
        let cuts: Vec<Cut> = (1..n)
            .map(|k| {
                let out = *(x * f64::from(n - k) + y * f64::from(k))
                    .normalized()
                    .unwrap();
                let frame = Frame::new(at + out * torus.major().mm(), out.cross(up), out).unwrap();
                let arc = Circle::new(frame, torus.minor(), Sense::Forward).unwrap();
                Cut::over(Curve::Circle(arc), Extent1d::new(0.0, FRAC_PI_2).unwrap())
            })
            .collect();
        let doc = Document::default();
        let cut = imprint_curves(&body, ring, &cuts, &mut PlainCx::new().cx(&doc)).unwrap();
        (cut.done.body, by)
    }

    /// A later round cut into `n` pieces along one pick: the pick's edges are read once, so the work grows
    /// as `n` and not as its square, and reading, joins and walk share one grant.
    #[test]
    fn a_ring_in_many_pieces_is_read_once() {
        let doc = Document::default();
        let tol = doc.resolution().zone().mm();
        let needs = |n: u32| {
            let (body, by) = under_a_cut_ring(n);
            let picks = BTreeSet::from([by]);
            assert!(across(&body, by).len() >= n as usize + 3);
            let read = |limit: u64| {
                patches(
                    &body,
                    &picks,
                    tol,
                    &mut PlainCx::with_budget(limit).cx(&doc),
                )
            };
            let all = read(1 << 40).unwrap();
            assert_eq!((all.patches.len(), all.rounds.len()), (n as usize, 1));
            let faces = all.rounds.first().map(|(f, _)| f.len());
            assert_eq!(faces, Some(7 + n as usize));
            let (mut short, mut enough) = (0, 1_u64 << 40);
            while enough - short > 1 {
                let mid = short.midpoint(enough);
                if read(mid).is_ok() {
                    enough = mid;
                } else {
                    short = mid;
                }
            }
            let e = read(short).map(|_| ()).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{short} of {enough}: {e:?}");
            enough
        };
        let (few, many) = (needs(4), needs(16));
        assert!(many <= 4 * few, "4 pieces {few}, 16 pieces {many}");
    }

    /// The reading of one pick's edges ends at the use where the grant is spent or the stop is set, not at
    /// the face's end.
    #[test]
    fn a_picks_edges_are_paid_for_one_by_one() {
        let (body, by) = under_a_cut_ring(16);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::new(5);
        let spent = across_paid(&body, by, &mut budget, &cx).unwrap_err();
        assert_eq!((spent.kind(), budget.charged()), (ErrorKind::Exhausted, 6));

        let mut budget = cx.budget();
        let mut reads = 0;
        let stopped = across_read(&body, by, || {
            reads += 1;
            if reads == 4 {
                stop.set();
            }
            pay(&mut budget, &cx)
        });
        assert_eq!((stopped, reads), (Err(LocalError::Stopped), 4));
        assert_eq!(budget.charged(), 3);
    }
}
