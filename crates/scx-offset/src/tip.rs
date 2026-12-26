// Written for solidcorex. Apache-2.0.
//! The tip of a tapered boss or pocket with another part of the body in its way (row `PF7500`).
//!
//! A flat face pushed out between walls that lean to each other sweeps what its neighbours' planes
//! leave over it. Short of where they close it, that is joined to whatever it runs into: a boss
//! goes into the arm over it, and a pocket into the hollow under it. To the closing and past it the
//! sweep is the whole tip, so the answer is the body with the tip, or less it for a pocket:
//!
//! ```text
//! T = { x : n . x >= n . f,  m_i . x <= c_i for every neighbour i },   body + T  or  body - T
//! ```
//!
//! with `n` out of the solid, or into it for a pocket. It goes on through an arm thinner than
//! itself, as a straight boss does.
//!
//! **When.** Only the face itself moves, its neighbours are flat and close it by the end of the
//! move, its edges all bend one way, and some other face is not shown clear of the tip
//! ([`crate::lens::clear_of`]). All of that is read from the planes before anything is built. A tip that
//! stands alone is made by deleting the face (`crate::lens`), which needs no Boolean and gives the
//! same body. Not taken: other faces moved with it, whose own way may cross the tip's; the deletion
//! then refuses by name.
//!
//! **Some edges convex, some concave** (row `PF9725`): the end of a notch, or of a rib. Its
//! neighbours close it as they do a boss's, where a wall of the notch meets the side the end runs out
//! at; past that the walls leave nothing between them, and the end moved on comes back turned over,
//! with a wedge outside the block that every winding rule counts as material. The tip is the same,
//! each neighbour's half-space the one the face stands in:
//!
//! ```text
//! T = { x : +-n . x >= +-n . f,  s_i (m_i . x - c_i) <= 0 },   s_i = 1 at a convex edge, -1 at a concave
//! ```
//!
//! cut from the body where the face goes in, joined to it where it goes out. One rule for every such
//! face, the tip alone or not. Half of its neighbours stand along the tip already (those convex to a
//! face going in): they must reach over all of it, or the face meets what stands past their end
//! first and is not used up. That is read from their edges, holes and all ([`Way::covered`]).
//!
//! **Stopped on the way** (row `PF9727`). The same end moved out past the block's corner meets the
//! block's side: the wall it ran out at stops at the corner, as it does all the way up, and past it
//! stands the other side. So the space is cut off at the faces behind the end's corners too
//! ([`scx_local::posts`]) and at the face's own moved plane, on which the end then stands
//! ([`way_of`]). It is made this way only where such a face is met, a side of the end closes, or the
//! end leaves a corner of four faces. Over a dip in the roof beyond such a corner the body goes on
//! higher than the roof's plane, so no space is made ([`Tip::passes_dip`]). An end that passes such a face whole goes on past it
//! as a boss does, which the replacement makes; what it refuses there is refused by name, as is an
//! end beside a round wall that meets the edge behind its corner. A face level with the end is none of these: past a
//! step's top the step stands the other way about.
//!
//! **One construction.** Which of these it is ([`road_of`]) is read from the body before anything is
//! built of it. The direct move asks first, a face offset where the replacement refused the shape and
//! before the winding rule, which would keep the wedge. A space
//! chosen is the answer: where its Boolean refuses, the budget is spent or the body made is not the
//! one chosen, that is the move's error, and nothing else is tried. An end met or used up that no
//! space is made for ([`Road::Barred`]) is not wound round either.
//!
//! **Moved with other faces** ([`end_among`]): they go first, and the end alone after them. The
//! direct move takes this way only for faces beside the end ([`end_beside`]): the bevels of a rim
//! close beside each other, and its other routes follow them.
//!
//! **What is said.** The face closed where its walls' planes meet, though that point may be inside the
//! arm, or in the hollow. A pocket that comes out through the far side of the body short of the
//! point ends in nothing, and nothing is said, as short of the closing: no face of the body that
//! reaches deeper than the point has it within its bounds seen along the way. So a foot beside the
//! opening does not count, and one all round it does, though the way through it is free. A point that just reaches
//! another part shares one vertex with it, as the Boolean joins every exact touch, and it is not said.
//!
//! **The tip.** Two planes bound it together along the part of their line that the others leave; its
//! corners are the ends of those edges, one where they are within the resolution, and each plane's
//! ring is its corners in order round their middle. No corner may stand past the face's moved plane
//! by more than the resolution, or the move is refused by the face's name: walls that lean as good as
//! evenly close at one end of a long ridge and not yet at the other.

use std::collections::BTreeSet;

use scx_bodyq::ConvexAlong;
use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done, Mm, StepBudget};
use scx_brep::{Brep, Entity, Face, FaceId, Origin};
use scx_local::{LocalError, Meter, Sides, side_of};
use scx_num::error::ErrorKind;
use scx_num::fmath::atan2;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::consumed::extent;
use crate::error::OffsetError;
use crate::join::Offset;
use crate::lens::{apart, bends, clear_of, dot, enclosed, length, refused, shut};
use crate::shell::{operands_as, solid_boolean};
use crate::used_up::shut_among_planes;

/// `body` with the tip over the one face `asks` moves joined to it, or cut from it, where that face
/// closes by the end of the move and the tip does not stand alone (module docs); `None` elsewhere.
///
/// # Errors
///
/// [`crate::OffsetUnsupported::TopologyChanges`] naming the face where the Boolean refuses;
/// [`OffsetError::Boolean`] for its defect; [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
// perf: one closing test for each move of a single face (its own neighbours' planes), and the
// tip's corners where it closes: the square of the neighbours times their number.
pub(crate) fn joined(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some((face, d)) = one_moved(body, asks) else {
        return Ok(None);
    };
    let id = face.id();
    let tol = body.resolution().xsect().mm();
    let Some(shape) = shut_among_planes(body, face, asks, tol) else {
        return Ok(None);
    };
    let side = shape.side;
    let over = searched(cx, |meter| {
        Tip::over(body, face, side, |_, _| Ok(Some(side)), (&[], None), meter)
    });
    let Some(tip) = over.1? else {
        return Ok(None);
    };
    let (way, op) = if side > 0.0 {
        (ConvexAlong::Convex, BooleanOp::Union)
    } else {
        (ConvexAlong::Concave, BooleanOp::Subtract)
    };
    let beside: BTreeSet<FaceId> = tip.walls.iter().copied().collect();
    let foot = (tip.on, shape.n);
    if clear_of(body, id, foot, &beside, &tip.planes, &tip.corners, side)
        || crate::passes::closes(body, asks, id, cx.stop)
        || !bends(body, face, way, cx)?
    {
        return Ok(None);
    }
    // The closing is read within a rounding of each plane's slope, which over a long ridge is a
    // height. So no corner of the tip itself may stand past the moved plane.
    if !tip.within(d * side, tol) {
        return Err(refused(id));
    }
    let (mut done, _) = tip.with(body, id, op, cx).map_err(|e| match e {
        OffsetError::Boolean(BooleanError::Refused(_) | BooleanError::Unsupported(_)) => {
            refused(id)
        }
        e => e,
    })?;
    done.report.closed = shut(body, face, asks).into_iter().collect();
    // Walls that met in a point no longer do where it is inside the arm, or out in the open.
    let level = |at: Point3| shape.n.dot(at.to_vec()) + tol;
    let mut left = false;
    for used in done.report.closed.iter_mut().flat_map(|c| &mut c.faces) {
        let [x, y, z] = used.at.map(Mm::mm);
        let at = Point3::new(x, y, z);
        let stands = |v: scx_brep::Vertex<'_>| (v.point() - at).length() <= tol;
        if used.met.len() > 2 && !done.body.vertices().any(stands) {
            used.met.clear();
        }
        // A pocket that comes out through the far side of the body ends in nothing: no part of the
        // body goes on under where its walls would meet.
        let (u, v) = across(shape.n);
        let holds = |f: Face<'_>, w: Vec3| {
            let on = w.dot(at.to_vec());
            extent(f, w).is_none_or(|(lo, hi)| lo <= on + tol && on - tol <= hi)
        };
        let behind = |f: Face<'_>| {
            extent(f, shape.n).is_none_or(|(_, hi)| hi > level(at)) && holds(f, u) && holds(f, v)
        };
        left |= side < 0.0 && used.met.is_empty() && !body.faces().any(behind);
    }
    if left {
        done.report.closed.clear();
    }
    Ok(Some(done))
}

/// The one face `asks` moves, and how far; `None` where they move none or several.
fn one_moved<'a>(body: &'a Brep, asks: &[(FaceId, Length)]) -> Option<(Face<'a>, f64)> {
    let mut moved = asks.iter().filter(|a| a.1.mm() != 0.0);
    let (Some(&(id, d)), None) = (moved.next(), moved.next()) else {
        return None;
    };
    Some((body.face(id)?, d.mm()))
}

/// Runs the search `f` on a budget of its own, given back with the answer: what is left of it is
/// for the construction the search chose. Its work is noted for the caller's meter.
fn searched<T>(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Meter<'_>) -> Result<T, LocalError>,
) -> (StepBudget, Result<T, OffsetError>) {
    let mut budget = cx.budget();
    let made = f(&mut Meter::new(&mut budget, cx.stop));
    cx.scratch.note_charged(budget.used());
    // A meter fails in two ways only.
    let made = made.map_err(|e| match e {
        LocalError::Stopped => OffsetError::Stopped,
        _ => OffsetError::Exhausted,
    });
    (budget, made)
}

/// [`joined`] for a face with convex edges and concave ones alone, the end of a notch or a rib. Once
/// its space is chosen ([`road_of`]), the body made of it or the error met on the way is the answer.
/// `None` where no space is made for it: other routes keep the faces round it, or refuse.
///
/// # Errors
///
/// [`crate::OffsetUnsupported::TopologyChanges`] naming the face where the body made is not the one
/// chosen; the Boolean's own refusal ([`OffsetError::Boolean`]); [`OffsetError::Stopped`];
/// [`OffsetError::Exhausted`]; [`OffsetError::Defect`].
// perf: for each move of a single face, its neighbours' planes against its corners.
pub(crate) fn end_ahead(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some((face, d)) = one_moved(body, asks) else {
        return Ok(None);
    };
    let (mut budget, road) = searched(cx, |meter| road_of(body, face, d, meter));
    match road? {
        Road::Space(way) => cx
            .metered(&mut budget, |cx| used_up(body, (face, d), &way, asks, cx))
            .map(Some),
        Road::Barred | Road::Plain => Ok(None),
    }
}

/// Whether the one face moved is an end that is used up or stopped on its way and no space is made
/// for it ([`Road::Barred`]): a body wound round it would be turned over there.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
pub(crate) fn barred(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let Some((face, d)) = one_moved(body, asks) else {
        return Ok(false);
    };
    let road = searched(cx, |meter| road_of(body, face, d, meter)).1?;
    Ok(matches!(road, Road::Barred))
}

/// Whether the flat face of `sides` stands under some of its flat neighbours and over others, as the
/// end of a notch or of a rib does.
fn both_ways(
    body: &Brep,
    face: Face<'_>,
    sides: &mut Sides<'_>,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let mut seen = [false; 2];
    for f in face.uses().flat_map(|u| u.edge().fins()).map(|x| x.face) {
        if f == face.id() || body.face(f).and_then(Face::outward_flat).is_none() {
            continue;
        }
        let Some(way) = sides.hint(f, meter)? else {
            continue;
        };
        let [under, over] = &mut seen;
        let seen = if way > 0.0 { under } else { over };
        if !*seen {
            *seen = sides.of(f, meter)?.is_some();
        }
    }
    Ok(seen == [true; 2])
}

/// How an end goes on its way, read from the body before anything is built.
enum Road {
    /// Nothing is used up and nothing met, or another face stands where a neighbour that is there
    /// already ends: the routes that keep the faces round the end make it.
    Plain,
    /// It goes through this space.
    Space(Way),
    /// It is used up or stopped, and no space is made for it.
    Barred,
}

/// The road of the face `face` moved `d` ([`way_of`]), its space held against the moved plane and
/// against the faces that are to bound it already ([`Way::covered`]). Plain for a face that is no end.
fn road_of(body: &Brep, face: Face<'_>, d: f64, meter: &mut Meter<'_>) -> Result<Road, LocalError> {
    let mut sides = Sides::new(body, face);
    if !both_ways(body, face, &mut sides, meter)? {
        return Ok(Road::Plain);
    }
    let road = way_of(body, face, d, &mut sides, meter)?;
    let Road::Space(way) = road else {
        return Ok(road);
    };
    // The closing is read within a rounding of each plane's slope, as in [`joined`].
    if !way.tip.within(d.abs(), body.resolution().xsect().mm()) {
        return Ok(Road::Barred);
    }
    Ok(if way.covered(body, face, d, &mut sides, meter)? {
        Road::Space(way)
    } else if way.stops.is_empty() {
        Road::Plain
    } else {
        Road::Barred
    })
}

/// What the flat end `face`, some of whose edges are convex and some concave, goes through on its
/// way `d` (module docs, rows `PF9725` and `PF9727`), and the faces behind its corners that it stops
/// on: where its neighbours close it by the end, it meets such a face, one of its sides
/// closes, or it leaves a corner of four faces. Plain where none of it happens.
fn way_of(
    body: &Brep,
    face: Face<'_>,
    d: f64,
    sides: &mut Sides<'_>,
    meter: &mut Meter<'_>,
) -> Result<Road, LocalError> {
    let tol = body.resolution().xsect().mm();
    let asks = [(face.id(), Length::from_mm(d))];
    let n = face.uses().count();
    meter.spend(n.saturating_mul(n))?;
    let closes = crate::used_up::closing(body, face, &asks, d.abs(), false).is_some();
    let Some((plane, n)) = face.outward_flat().map(|(q, n)| (q, n * d.signum())) else {
        return Ok(Road::Plain);
    };
    let cap = (!closes).then_some(d.abs());
    let posts = scx_local::posts(body, face, (d.signum(), true), sides, meter)?;
    let passed = |p: Point3| n.dot(p - plane) <= d.abs() + tol;
    // By less than the resolution the end does not pass a corner.
    let meets = |p: &scx_local::Post| n.dot(p.at - plane) < d.abs() - tol;
    // The space its own neighbours leave, and the posts that stand in it.
    let flat = |f| body.face(f).is_some_and(|f| f.outward_flat().is_some());
    let mut side = |f, meter: &mut Meter<'_>| {
        if flat(f) {
            sides.of(f, meter)
        } else {
            Ok(None)
        }
    };
    let Some(free) = Tip::over(body, face, d.signum(), &mut side, (&[], cap), meter)? else {
        // Beside a round wall the space is not made. Where the end meets the edge behind its
        // corner, the wall would run on past the corner.
        return Ok(if posts.iter().any(|p| meets(p) && !passed(p.far)) {
            Road::Barred
        } else {
            Road::Plain
        });
    };
    let (mut stops, mut whole) = (BTreeSet::new(), BTreeSet::new());
    let mut turned = false;
    let edges: usize = free.rings.iter().map(Vec::len).sum();
    for p in posts {
        let Some((q, m)) = body.face(p.post).and_then(Face::outward_flat) else {
            // A round post: the wall stops on it, where the corner is passed.
            if meets(&p) && !passed(p.far) {
                return Ok(Road::Barred);
            }
            continue;
        };
        // A face level with the end is passed at once: a step's top, past which it stands the other
        // way about, as the other routes make it.
        if m.cross(n).length() <= EFF_ZERO_RAD {
            continue;
        }
        let way = side(p.post, meter)?;
        // Past its edge with the post the wall is not there. Where that edge bends against the way (a dip
        // in the roof of an end going out), the body goes on along the post, past the wall's plane, and
        // no space between planes is right; but for a post that the whole end stands before, on which it
        // stops.
        meter.spend(edges)?;
        if !p.both_held
            && meets(&p)
            && way != Some(-d.signum())
            && free.passes_dip(body, &p, (q, m), d.signum(), tol)
        {
            return Ok(Road::Plain);
        }
        let Some(way) = way else {
            continue;
        };
        meter.spend(edges)?;
        if !free.goes_past((q, m * way), n, tol) {
            continue;
        }
        if !passed(p.far) {
            stops.insert(p.post);
        } else if p.both_held {
            // Between two faces the end draws back along no wall runs on.
            turned = true;
        } else {
            whole.insert(p.post);
        }
    }
    // Past a whole post the walls run on beside a step, as ever, and the replacement makes that.
    if !whole.is_empty() && (!closes || !stops.is_empty() || whole.len() > 1) {
        return Ok(Road::Barred);
    }
    let stops: Vec<FaceId> = stops.into_iter().collect();
    if stops.is_empty() {
        // An end that loses one of its sides on the way is made so too: nothing of its moved plane
        // is left along that neighbour. So is one that leaves a corner of four faces, among planes:
        // on nets the plain routes part that corner.
        let ends = closes || turned;
        let made = ends || free.lost_a_side(face.id()) || parts(body, face, &free, meter)?;
        return Ok(if made {
            Road::Space(Way {
                tip: free,
                stops,
                ends,
            })
        } else {
            Road::Plain
        });
    }
    let tip = Tip::over(body, face, d.signum(), side, (&stops, cap), meter)?;
    Ok(tip.map_or(Road::Barred, |tip| {
        Road::Space(Way {
            tip,
            stops,
            ends: true,
        })
    }))
}

/// Whether the end `face` leaves a corner where two more edges than its own meet, among true planes.
/// Not where the body touches itself along an edge there: the touch goes on along the space, which no
/// Boolean makes, and the plain routes keep it.
fn parts(
    body: &Brep,
    face: Face<'_>,
    free: &Tip,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let plane = |f: Face<'_>| matches!(f.surface(), scx_surface::Surface::Plane(_));
    if !free.walls.iter().filter_map(|&f| body.face(f)).all(plane) {
        return Ok(false);
    }
    let mut parts = false;
    for u in face.uses() {
        let v = u.start();
        meter.spend(v.edges().count())?;
        if v.edges().any(|e| e.fins().count() > 2) {
            return Ok(false);
        }
        let own = |e: scx_brep::Edge<'_>| e.fins().any(|x| x.face == face.id());
        parts |= v.edges().filter(|&e| !own(e)).count() > 1;
    }
    Ok(parts)
}

/// The end of a notch or a rib among several moved faces that is used up on its way or stops on a
/// face behind its corner, alone or with the others, and how far it goes. The others are moved first
/// then, and it alone after them: each stands at its target either way. Not a face that the others
/// close without it, the floor of a slot whose walls meet.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
pub(crate) fn end_among(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<(FaceId, Length)>, OffsetError> {
    let moves = |a: &&(FaceId, Length)| a.1.mm() != 0.0;
    if asks.iter().filter(moves).count() < 2 {
        return Ok(None);
    }
    searched(cx, |meter| {
        let far = crate::used_up::farthest(asks);
        for &(id, d) in asks.iter().filter(moves) {
            let Some(face) = body.face(id) else {
                continue;
            };
            let mut sides = Sides::new(body, face);
            if !both_ways(body, face, &mut sides, meter)? {
                continue;
            }
            // Each neighbour's ask is looked up in the list.
            let n = face.uses().count();
            meter.spend(
                n.saturating_mul(n.saturating_add(asks.len()))
                    .saturating_mul(2),
            )?;
            let closes = |asks: &[(FaceId, Length)]| {
                crate::used_up::closing(body, face, asks, far, false).is_some()
            };
            let still = Length::from_mm(0.0);
            let rest: Vec<_> = asks
                .iter()
                .map(|&(f, d)| (f, if f == id { still } else { d }))
                .collect();
            if closes(&rest) {
                continue;
            }
            let alone = |road| matches!(road, Road::Space(way) if way.ends);
            if closes(asks) || alone(way_of(body, face, d.mm(), &mut sides, meter)?) {
                return Ok(Some((id, d)));
            }
        }
        Ok(None)
    })
    .1
}

/// [`end_among`] for the direct move: only where all the others meet the end in a concave edge, as
/// the floor and the walls of its own notch do. The bevels of a rim meet in convex ones.
///
/// # Errors
///
/// As [`end_among`].
pub(crate) fn end_beside(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<(FaceId, Length)>, OffsetError> {
    let Some(end) = end_among(body, asks, cx)? else {
        return Ok(None);
    };
    let Some(face) = body.face(end.0) else {
        return Ok(None);
    };
    let beside: BTreeSet<FaceId> = face
        .uses()
        .flat_map(|u| u.edge().fins())
        .map(|x| x.face)
        .collect();
    let own = searched(cx, |meter| {
        let mut sides = Sides::new(body, face);
        for &(f, d) in asks.iter().filter(|a| a.0 != end.0) {
            let flat = body.face(f).is_some_and(|f| f.outward_flat().is_some());
            if d.mm() != 0.0 && !(flat && beside.contains(&f) && sides.of(f, meter)? == Some(-1.0))
            {
                return Ok(false);
            }
        }
        Ok(true)
    });
    Ok(own.1?.then_some(end))
}

/// `body` with the one moved face `face` stopped or used up on its way `d`: the space it goes
/// through, cut from the body where it goes in and joined to it where it goes out.
///
/// # Errors
///
/// As [`end_ahead`].
fn used_up(
    body: &Brep,
    (face, d): (Face<'_>, f64),
    Way { tip, stops, .. }: &Way,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let tol = body.resolution().xsect().mm();
    let op = if d > 0.0 {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let (mut done, new) = tip.with(body, face.id(), op, cx)?;
    // [`Way::covered`] held against the body made: no neighbour that is there already got a new
    // face. Where one did, the face ran on past its end into what stands there.
    let held =
        |&f: &FaceId| f != face.id() && side_of(body, face, f).is_some_and(|way| way * d < 0.0);
    if new.iter().any(|f| !stops.contains(f) && held(f)) {
        return Err(refused(face.id()));
    }
    if new.contains(&face.id()) {
        return Ok(done);
    }
    done.report.closed = shut(body, face, asks).into_iter().collect();
    for used in done.report.closed.iter_mut().flat_map(|c| &mut c.faces) {
        let [x, y, z] = used.at.map(Mm::mm);
        let at = Point3::new(x, y, z);
        let stands = |v: scx_brep::Vertex<'_>| (v.point() - at).length() <= tol;
        if used.met.len() > 2 && !done.body.vertices().any(stands) {
            used.met.clear();
        }
    }
    Ok(done)
}

/// Two directions square to `n` and to each other.
fn across(n: Vec3) -> (Vec3, Vec3) {
    let hint = if n.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
    let u = n.cross(hint);
    (u, n.cross(u))
}

/// What an end goes through ([`way_of`]).
struct Way {
    tip: Tip,
    /// The faces behind its corners that it stops on.
    stops: Vec<FaceId>,
    /// Whether the end is used up or stopped on its way, not only another shape.
    ends: bool,
}

impl Way {
    /// Whether every neighbour that the end draws back along is there already, over all of the
    /// space's side on its plane, its trims and holes counted. It ends there only at edges bent as its
    /// edge with the end is: past one of those the space runs through what the end does not touch
    /// (the open, past a convex edge). At one bent the other way another face stands in the way.
    fn covered(
        &self,
        body: &Brep,
        face: Face<'_>,
        d: f64,
        sides: &mut Sides<'_>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let tol = body.resolution().xsect().mm();
        let rings = self.tip.rings.iter().skip(1);
        for ((&f, ring), &(_, m)) in self.tip.walls.iter().zip(rings).zip(&self.tip.planes) {
            if f == face.id() || self.stops.contains(&f) {
                continue;
            }
            let bend = sides.of(f, meter)?.unwrap_or(0.0);
            let Some(wall) = body.face(f).filter(|_| bend * d < 0.0) else {
                continue;
            };
            let at: Vec<Point3> = ring
                .iter()
                .filter_map(|&k| self.tip.corners.get(k).copied())
                .collect();
            for u in wall.uses() {
                let e = u.edge();
                meter.spend(at.len())?;
                if crosses(e, &at, m, tol) && !bent_as(body, e, f, face.id(), bend) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

/// Whether `e`, an edge of the flat face `wall`, is one with the face `end`, or bends as `bend` (1
/// convex, -1 concave), or `wall` goes on in its own plane across it.
fn bent_as(body: &Brep, e: scx_brep::Edge<'_>, wall: FaceId, end: FaceId, bend: f64) -> bool {
    if e.fins().any(|x| x.face == end) {
        return true;
    }
    match scx_bodyq::convex_mid(body, e.id(), EFF_ZERO_RAD) {
        Ok(scx_bodyq::Convexity::Convex) => bend > 0.0,
        Ok(scx_bodyq::Convexity::Concave) => bend < 0.0,
        _ => {
            let normal = |f: FaceId| Some(body.face(f)?.outward_flat()?.1);
            let own = normal(wall);
            let level = |f: FaceId| {
                normal(f)
                    .zip(own)
                    .is_some_and(|(a, b)| a.cross(b).length() <= EFF_ZERO_RAD && a.dot(b) > 0.0)
            };
            e.fins().all(|x| level(x.face))
        }
    }
}

/// Whether the edge `e` in the plane of the convex ring `at` (in order, counter-clockwise seen
/// against `m`) runs through its inside by more than `tol`. One that is no line counts where its hull
/// is not clear of the ring.
fn crosses(e: scx_brep::Edge<'_>, at: &[Point3], m: Vec3, tol: f64) -> bool {
    let sides = at
        .iter()
        .zip(at.iter().cycle().skip(1))
        .filter_map(|(&a, &b)| Some((a, m.cross((b - a).normalized()?.as_vec()))));
    let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
        return false;
    };
    if curve.as_line().is_none() {
        let Some((hull, off)) = curve.hull_points(interval.min(), interval.max()) else {
            return true;
        };
        let off = tol - off * 3.0_f64.sqrt();
        return !sides
            .into_iter()
            .any(|(a, inward)| hull.iter().all(|&p| inward.dot(p - a) <= off));
    }
    let (p, q) = (e.start().point(), e.end().point());
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for (a, inward) in sides {
        let (i, j) = (inward.dot(p - a) - tol, inward.dot(q - a) - tol);
        if i <= 0.0 && j <= 0.0 {
            return false;
        }
        if i < 0.0 {
            lo = lo.max(i / (i - j));
        } else if j < 0.0 {
            hi = hi.min(i / (i - j));
        }
    }
    (hi - lo) * (q - p).length() > tol
}

/// The tip over a flat face, as a polyhedron: the face's own ring first, turned to look down,
/// then one for each of `walls`.
struct Tip {
    /// A point of the face.
    on: Point3,
    /// The face's plane, its unit normal toward the tip.
    plane: (Point3, Vec3),
    /// The faces round it, one for each of its edges, and their planes, normals to `side`.
    walls: Vec<FaceId>,
    planes: Vec<(Point3, Vec3)>,
    corners: Vec<Point3>,
    rings: Vec<Vec<usize>>,
}

impl Tip {
    /// Whether the space goes on past the plane `post`, its normal out of the space, by more than
    /// `tol`: that far off it, and that deep along `n` from where it leaves the plane.
    fn goes_past(&self, (q, m): (Point3, Vec3), n: Vec3, tol: f64) -> bool {
        let off = |p: Point3| m.dot(p - q);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut far = f64::NEG_INFINITY;
        for ring in &self.rings {
            let next = ring.iter().cycle().skip(1);
            for (a, b) in ring.iter().zip(next) {
                let (Some(&a), Some(&b)) = (self.corners.get(*a), self.corners.get(*b)) else {
                    continue;
                };
                let (i, j) = (off(a), off(b));
                far = far.max(i);
                if i > 0.0 {
                    let up = n.dot(a - q);
                    (lo, hi) = (lo.min(up), hi.max(up));
                }
                if (i > 0.0) != (j > 0.0) {
                    let up = n.dot(a + (b - a) * (i / (i - j)) - q);
                    (lo, hi) = (lo.min(up), hi.max(up));
                }
            }
        }
        far > tol && hi - lo > tol
    }

    /// The tip that the neighbours of `face` bound over it (`side` 1, out of the solid) or under it
    /// (-1), each on the side of it that `way` gives: 1 behind its outward normal, -1 before it.
    /// Edges in line on one neighbour are one. The faces `stops` bound it too, and the face's own
    /// plane moved by `cap` where one is given. `None` where a neighbour is not flat or bounds the
    /// face twice, or no solid is found.
    fn over(
        body: &Brep,
        face: Face<'_>,
        side: f64,
        mut way: impl FnMut(FaceId, &mut Meter<'_>) -> Result<Option<f64>, LocalError>,
        (stops, cap): (&[FaceId], Option<f64>),
        meter: &mut Meter<'_>,
    ) -> Result<Option<Self>, LocalError> {
        let tol = body.resolution().xsect().mm();
        let Some((plane, n)) = face.outward_flat().map(|(q, n)| (q, n * side)) else {
            return Ok(None);
        };
        let mut corners = Vec::new();
        let mut walls = Vec::new();
        for u in face.uses() {
            let Some(wall) = u.edge().fins().map(|x| x.face).find(|&f| f != face.id()) else {
                return Ok(None);
            };
            if walls.last() == Some(&wall) {
                continue;
            }
            corners.push(u.start().point());
            walls.push(wall);
        }
        // the loop may start within a neighbour's run of edges
        if walls.len() > 1 && walls.first() == walls.last() {
            walls.pop();
            if let (Some(start), Some(first)) = (corners.pop(), corners.first_mut()) {
                *first = start;
            }
        }
        if walls.iter().collect::<BTreeSet<_>>().len() != walls.len() {
            return Ok(None);
        }
        let Some(&on) = corners.first() else {
            return Ok(None);
        };
        let foot = corners.len();
        walls.extend(stops);
        let mut planes = Vec::with_capacity(walls.len() + 1);
        for &f in &walls {
            let flat = body.face(f).and_then(Face::outward_flat);
            let (Some((q, m)), Some(way)) = (flat, way(f, meter)?) else {
                return Ok(None);
            };
            planes.push((q, m * way));
        }
        // each wall's corners, its two on the face first
        let mut rings: Vec<Vec<usize>> = (0..foot).map(|k| vec![k, (k + 1) % foot]).collect();
        if let Some(by) = cap {
            walls.push(face.id());
            planes.push((plane + n * by, n));
        }
        rings.resize(walls.len(), Vec::new());
        for (i, a) in planes.iter().enumerate() {
            for (j, b) in planes.iter().enumerate().skip(i + 1) {
                meter.spend(planes.len())?;
                let others = planes
                    .iter()
                    .enumerate()
                    .filter(|(k, _)| *k != i && *k != j)
                    .map(|(_, p)| *p)
                    .chain([(on, -n)]);
                let Some(ends) = shared(*a, *b, others, tol) else {
                    continue;
                };
                for end in ends {
                    meter.spend(corners.len())?;
                    let at = |p: &Point3| (*p - end).length() <= tol;
                    let k = corners.iter().position(at).unwrap_or_else(|| {
                        corners.push(end);
                        corners.len() - 1
                    });
                    for ring in [i, j] {
                        if let Some(ring) = rings.get_mut(ring)
                            && !ring.contains(&k)
                        {
                            ring.push(k);
                        }
                    }
                }
            }
        }
        // The moved plane or a stop may not reach it, and a neighbour only at the foot where a stop
        // stands at the same corner.
        let bare = |k: usize| {
            (k >= foot || !stops.is_empty()) && rings.get(k).is_some_and(|r| r.len() < 3)
        };
        let bare: Vec<bool> = (0..walls.len()).map(bare).collect();
        let mut kept = bare.iter().map(|b| !b);
        walls.retain(|_| kept.next().unwrap_or(true));
        let mut kept = bare.iter().map(|b| !b);
        planes.retain(|_| kept.next().unwrap_or(true));
        let mut kept = bare.iter().map(|b| !b);
        rings.retain(|_| kept.next().unwrap_or(true));
        for (ring, (_, m)) in rings.iter_mut().zip(&planes) {
            if round(ring, &corners, *m).is_none() {
                return Ok(None);
            }
        }
        let mut all = vec![(0..foot).collect::<Vec<_>>()];
        if all
            .first_mut()
            .and_then(|r| round(r, &corners, -n))
            .is_none()
        {
            return Ok(None);
        }
        all.append(&mut rings);
        Ok(Some(Self {
            on,
            plane: (plane, n),
            walls,
            planes,
            corners,
            rings: all,
        }))
    }

    /// Whether the edge of the wall and the post of `p` bends against the way (`way` 1 out, -1 in) and
    /// the wall's side of the space goes past it.
    fn passes_dip(
        &self,
        body: &Brep,
        p: &scx_local::Post,
        (q, m): (Point3, Vec3),
        way: f64,
        tol: f64,
    ) -> bool {
        let against = match scx_bodyq::convex_mid(body, p.next, EFF_ZERO_RAD) {
            Ok(scx_bodyq::Convexity::Convex) => way < 0.0,
            Ok(scx_bodyq::Convexity::Concave) => way > 0.0,
            _ => false,
        };
        // The wall lies over the post's plane at a concave edge, under it at a convex one.
        against
            && self
                .walls
                .iter()
                .position(|&f| f == p.wall)
                .and_then(|k| self.rings.get(k + 1))
                .into_iter()
                .flatten()
                .filter_map(|&k| self.corners.get(k))
                .any(|&c| -way * m.dot(c - q) > tol)
    }

    /// Whether the moved plane, the last of the walls where `face` closes no sooner, has no edge on
    /// one of the others.
    fn lost_a_side(&self, face: FaceId) -> bool {
        let Some(cap) = self.walls.iter().position(|&f| f == face) else {
            return false;
        };
        let at = |k: usize| self.rings.get(k + 1).map_or(&[][..], Vec::as_slice);
        let shared = |k: usize| at(k).iter().filter(|c| at(cap).contains(c)).count();
        (0..self.walls.len()).any(|k| k != cap && shared(k) < 2)
    }

    /// `body` with this tip over its face `id` joined to it or cut from it, and the walls whose planes have a new face
    /// there, one made of the tip's own side.
    fn with(
        &self,
        body: &Brep,
        id: FaceId,
        op: BooleanOp,
        cx: &mut Cx<'_>,
    ) -> Result<(Done<Offset>, BTreeSet<FaceId>), OffsetError> {
        let made = scx_make::polyhedron(&self.corners, &self.rings, cx).map_err(|e| {
            match e.kind() {
                ErrorKind::Cancelled => OffsetError::Stopped,
                ErrorKind::Exhausted => OffsetError::Exhausted,
                ErrorKind::Defect => crate::direct::construction(&e),
                // a space too thin for a body of its own
                ErrorKind::Refused | ErrorKind::Unsupported => refused(id),
            }
        })?;
        let joined = solid_boolean(body, &made.body, op, cx);
        #[cfg(test)]
        let joined = forced::or(joined, cx.stop);
        let done = joined.map_err(|e| match e {
            BooleanError::Cancelled => OffsetError::Stopped,
            BooleanError::Exhausted { .. } => OffsetError::Exhausted,
            e => OffsetError::Boolean(e),
        })?;
        let mut done: Done<Offset> = done.kind();
        let wall = |x: Entity| {
            let Entity::Face(f) = x else {
                return None;
            };
            let ring = made.faces.faces.iter().position(|&g| g == f)?;
            self.walls.get(ring.checked_sub(1)?).copied()
        };
        let mut new = BTreeSet::new();
        for (_, from) in &done.changes.faces.created {
            for o in from {
                if let Origin::Operand(_, x) = *o {
                    new.extend(wall(x));
                }
            }
        }
        // A piece of the tip's side is one of the wall it runs on from.
        done.changes = operands_as(done.changes, |x| {
            vec![wall(x).map_or(Origin::Free, Origin::Face)]
        });
        Ok((done, new))
    }

    /// Whether every corner is shown no more than `tol` past the face's plane moved `by` toward the
    /// tip, the rounding of the reading counted.
    fn within(&self, by: f64, tol: f64) -> bool {
        let n = enclosed(self.plane.1);
        let end = length(n) * Ivl::from(by);
        let past = |c: &Point3| (dot(apart(*c, self.plane.0), n) - end).hi;
        self.corners.iter().all(|c| past(c) <= tol)
    }
}

/// The ends of the part of the line of the planes `a` and `b` that the half-spaces under `others`
/// leave; `None` where the two are parallel, or it is no longer than `tol`.
fn shared(
    a: (Point3, Vec3),
    b: (Point3, Vec3),
    others: impl Iterator<Item = (Point3, Vec3)>,
    tol: f64,
) -> Option<[Point3; 2]> {
    let u = a.1.cross(b.1);
    let square = u.dot(u);
    if square <= EFF_ZERO_RAD * EFF_ZERO_RAD {
        return None;
    }
    // from `a`'s own point, so that where the part lies in space does not count
    let level = b.1.dot(b.0 - a.0);
    let from = a.0 + u.cross(a.1) * (level / square);
    let along = u * (1.0 / square.sqrt());
    let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
    for (q, m) in others {
        let (left, rate) = (m.dot(q - from), m.dot(along));
        if rate.abs() <= EFF_ZERO_RAD {
            if left < -tol {
                return None;
            }
        } else if rate > 0.0 {
            hi = hi.min(left / rate);
        } else {
            lo = lo.max(left / rate);
        }
    }
    let length = hi - lo;
    (length.is_finite() && length > tol).then(|| [from + along * lo, from + along * hi])
}

/// Puts `ring`, corners of a convex face with the outward normal `m`, in order round it,
/// counter-clockwise seen from outside. `None` for fewer than three.
fn round(ring: &mut [usize], corners: &[Point3], m: Vec3) -> Option<()> {
    let first = *corners.get(*ring.first()?)?;
    if ring.len() < 3 {
        return None;
    }
    let mut middle = Vec3::ZERO;
    for &k in ring.iter() {
        middle += *corners.get(k)? - first;
    }
    #[allow(clippy::cast_precision_loss)]
    let middle = first + middle * (1.0 / ring.len() as f64);
    let x = first - middle;
    let y = m.cross(x);
    let angle = |k: &usize| {
        let d = corners.get(*k).map_or(Vec3::ZERO, |p| *p - middle);
        atan2(d.dot(y), d.dot(x))
    };
    ring.sort_by(|a, b| angle(a).total_cmp(&angle(b)));
    Some(())
}

#[cfg(test)]
mod forced;
