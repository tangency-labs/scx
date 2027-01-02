// Written for solidcorex. Apache-2.0.
//! A flat face that two others, at least one of them moved with it, close over on the way of a
//! move (row `PF10121`).
//!
//! The tread and the riser of a step moved out together, the riser's other end on a slant: the
//! tread climbs the riser faster than the slant runs away from it, and at some part of the move
//! the riser has no width left. Moved past there in one go, its two rails have changed sides, and
//! the riser stands turned round, a notch under the tread that nothing of the body asks for. The
//! outline crosses itself nowhere, so neither the gate nor the winding rule sees anything wrong.
//!
//! `crate::passes` takes a face that closes beside one moved plane out of the body as given. Where
//! its neighbours move too, or stop short, that place is none of the body as given: the tread run
//! on at its old height may miss the slant.
//!
//! **The event.** Every corner of three planes goes evenly on a straight line, so the length of an
//! edge between two of them is linear in the part of the move made. The face closes where every
//! edge of its loop but two that share no corner has come to nothing at one place, to the zone:
//! those two are the rails, and there the faces across them meet. The reading picks the way the move
//! is made and no more: the deletion and the offsets of the steps are built and gated as any other.
//!
//! A corner of four planes parts into an edge as one of them moves, and each edge there goes on to its own
//! end of that ([`Goes::past`], row `PF10982`). A face that gets the new edge does not close: it widens.
//!
//! What closes at one place is decided once. A step rounds the corners it moves, so a closing one
//! zone from the end of the move, read again on the body the step leaves, could come out on the
//! other side of the zone; what was read to close stays so ([`first_held`], row `PF10972`).
//!
//! **The move** is one walk from closing to closing, in order of distance, with the next closing read
//! anew on the body each step leaves:
//! - nearly as far as the closing by the offset's own routes, then the face taken out there, where
//!   the faces across its rails have only a sliver to run on ([`scx_local::delete_faces`]);
//! - or, where a wall runs into another face of the body before the closing ([`parted`], [`clear`]),
//!   past the closing in one step by the winding route of a body of planes, which leaves out what
//!   the wall cut off;
//! - so too where the body handed over has the face within a zone of nothing already;
//! - a piece that has run down to an edge, or a hole that has, taken out whole ([`emptied`]);
//! - and the rest of the way from the last one.
//!
//! Faces that close at one distance go together. A moved face with nothing left of it goes as any
//! other does, and the rest of the move is that of the faces left. Which way is taken is read off
//! the corners and planes before the step is built: no step is made, looked at and made again.
//!
//! What cannot be taken out is refused by the name the caller has for the face. So, once
//! another closing has brought the move here, is a moved face that closes between two planes facing one
//! way ([`Closings::turns`]): neither runs on over it. Alone it brings nothing here, and the routes for the
//! body as given answer: the offset builds the body and says what was left standing, the direct move refuses.
//!
//! All of it, the reading, each step and each deletion, is on one budget, which the report says.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Closure, Cx, Done, Mm, Report, UsedUp};
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, KeptIndex, Origin,
    RegionId, Vertex, VertexId,
};
use scx_curve::Curve;
use scx_local::{GapCause, LocalDefect, LocalError, LocalRefusal, MoveRefusal, Offsetting};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::expansion::{Expansion, difference3, dot3, vec3};
use scx_num::tol::least_apart_along;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{OffsetError, OffsetUnsupported, TopologyCause};
use crate::join::{Offset, counted, resolve, settled};
use crate::read_nets::OwnSurfaces;
use crate::used_up::{End, Left, farthest, farthest_out, one_distance, spread};

/// How near a face closes, in zones, on a body handed over, for the faces beside it to cut it off as they
/// pass rather than be taken out first. Over the tables of the rows `PF10982` and `PF10972` (12-28, 8,183 such
/// steps) the taking out fails up to 2.0 zones from the closing, never from there on, and the cutting off from
/// 12.5 on, never before.
const TIGHT: f64 = 4.0;

/// The part of the way to the closing that is left when the face is taken out: little, so that
/// the faces across its rails run on by little, and enough to stand clear of the resolution.
const LEFT: f64 = 1.0 / 64.0;
/// And no less than this many zones, which `planar::stages` leaves on either side of a split.
const APART: f64 = 16.0;

/// How much of a zone more than one a closing already read as on the way may be from the end: far over
/// the rounding of a step's corners, 1e-11 mm at 1e5 mm from the origin, and too little to take in
/// one that was not read so.
const HELD: f64 = 1.0 / 64.0;

/// A face that closes, and the part of the move at which it does.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Shut {
    face: FaceId,
    at: f64,
    rails: [EdgeId; 2],
    /// The faces across the rails, which meet over it.
    met: [FaceId; 2],
}

/// The faces across the edges of `f`, one for each edge.
fn across(f: Face<'_>) -> impl Iterator<Item = FaceId> + '_ {
    let id = f.id();
    f.uses()
        .filter_map(move |u| u.edge().fins().map(|x| x.face).find(|&g| g != id))
}

/// The faces round a corner.
#[derive(Clone, Debug)]
struct Round {
    /// In order, where they are no more than four, and else none.
    faces: Vec<FaceId>,
    /// Whether any of them moves.
    moves: bool,
}

/// A [`Round`] as it is read, edge by edge: five faces are as good as all.
#[derive(Default)]
struct Rounding {
    faces: BTreeSet<FaceId>,
    moves: bool,
}

impl Rounding {
    fn add(&mut self, e: Edge<'_>, asks: &BTreeMap<FaceId, f64>) {
        for f in e.fins().map(|x| x.face) {
            self.moves |= asks.contains_key(&f);
            if self.faces.len() < 5 {
                self.faces.insert(f);
            }
        }
    }

    fn done(self) -> Round {
        Round {
            moves: self.moves,
            faces: if self.faces.len() < 5 {
                self.faces.into_iter().collect()
            } else {
                Vec::new()
            },
        }
    }
}

/// What the move of a body closes first.
#[derive(Debug, Default)]
pub(crate) struct Closings {
    /// The faces two others are left to meet over, all at one place within the zone.
    pub(crate) shut: Vec<Shut>,
    /// The faces that close with every side of their piece, or of their hole, no later than that.
    whole: Vec<Shut>,
    /// A face, moved itself, that closes on the way between two facing one way: past there it would
    /// stand turned round between them.
    turns: Option<FaceId>,
    /// All that close on the way, in no order.
    all: Vec<Shut>,
    /// Whether some of `whole` are the sides of a slit ([`slits`]).
    slit: bool,
    /// Those that would close within the zone past the end, and of which something is left there.
    pub(crate) hairs: Vec<FaceId>,
    /// The opposite flanks of each strip which closes just past the end of the move, each pair once, the lower id first.
    ridges: BTreeSet<[FaceId; 2]>,
}

impl Closings {
    /// Whether all that closes is slits.
    pub(crate) const fn slit_alone(&self) -> bool {
        self.slit && self.shut.is_empty()
    }

    /// Whether the move of `asks` on `body` is one for the walk: something closes, and not all of it
    /// is made on the body as given. Two kinds are. A face beside a moved plane, its other neighbours
    /// staying, is taken out of that body (`crate::passes`) where those two meet over it there
    /// ([`meets_there`]), if the move ends where it closes or the body has curved faces. And one
    /// between two that already meet where it closes, a side of a throat or of a post, leaves
    /// nothing to run on, so that the winding route takes it.
    ///
    /// A slit that closes with nothing else is made by the winding route too, which joins its walls
    /// ([`Self::slit_alone`]).
    pub(crate) fn walked(
        &self,
        body: &Brep,
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<bool, OffsetError> {
        if self.shut.is_empty() {
            return Ok(false);
        }
        read(budget, body.faces().len(), cx.stop)?;
        let by: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
        let mut goes = Goes::new(body, &by);
        let (far, zone) = (farthest(asks), body.resolution().zone().mm());
        // Before the end of a move the walk goes on from each closing where the body is all flat. The
        // routes for the body as given follow what a curved face leaves there, and the walk does not.
        let mut flat = true;
        for f in body.faces() {
            goes.read_plane(f, budget, cx.stop)?;
            flat = goes.plane(f.id()).is_some();
            if !flat {
                break;
            }
        }
        let last = |s: &Shut| !flat || (1.0 - s.at) * far <= zone;
        for s in &self.all {
            let sides = body.face(s.met[0]).map_or(0, |f| f.uses().count());
            read(budget, asks.len() + sides, cx.stop)?;
            let rail = body.edge(s.rails[0]);
            // The planes there, paid before they are read.
            for e in rail.into_iter().chain(shared(body, s.met)) {
                goes.read_planes(e.start(), budget, cx.stop)?;
                goes.read_planes(e.end(), budget, cx.stop)?;
            }
            let given = rail.is_some_and(|rail| goes.pinched(s.met, rail, s.at))
                || last(s)
                    && crate::passes::closes(body, asks, s.face, cx.stop)
                    && meets_there(body, s, &by, budget, cx)?;
            if !given {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The faces that the move of `asks` closes first ([the module](self)); none where nothing closes
/// so.
///
/// perf: every move of flat faces reads the corners of the moved faces and of those beside them,
/// up to 3% of moving one side of a part of 304 faces, and 16% of moving its end, beside 302 of them,
/// by `direct::move_faces` (2% by the offset). Each face is charged its corners before each reading, and
/// each corner the edges round it once, whether or not something closes.
pub(crate) fn first(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Closings, OffsetError> {
    first_held(body, asks, None, budget, stop)
}

/// [`first`], where the faces `due` were read to close by the end of the move on the body before the
/// step that made this one, and no others. That is decided once: read again off corners the step
/// rounded, a closing one zone from the end may come out on the other side of it, so what is together
/// or gone is so to [`HELD`] more for these, and gone to as much less for others.
fn first_held(
    body: &Brep,
    asks: &[(FaceId, Length)],
    due: Option<&BTreeSet<FaceId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Closings, OffsetError> {
    let moved: BTreeMap<FaceId, f64> = asks
        .iter()
        .map(|&(f, d)| (f, d.mm()))
        .filter(|a| a.1 != 0.0)
        .collect();
    let far = farthest(asks);
    let slow = moved.values().fold(far, |s, d| s.min(d.abs()));
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    for &f in moved.keys() {
        let Some(face) = body.face(f) else {
            return Ok(Closings::default());
        };
        read(budget, face.uses().count(), stop)?;
        near.insert(f);
        near.extend(across(face));
    }
    let mut goes = Goes::new(body, &moved);
    let zone = body.resolution().zone().mm();
    let together = |f: FaceId, a: f64, b: f64| {
        let within = if due.is_some_and(|due| due.contains(&f)) {
            zone * (1.0 + HELD)
        } else {
            zone
        };
        (a - b).abs() * far <= within
    };
    // What is left of a face at the end of the move stays unless it is thinner than the resolution (D190).
    // That is decided once as well, whichever way it went.
    let mut end = End::of(body, asks);
    let held = |f: FaceId| match due {
        Some(due) if due.contains(&f) => 1.0 + HELD,
        Some(_) => 1.0 - HELD,
        None => 1.0,
    };
    let (mut shut, mut hairs, mut turns) = (Vec::new(), Vec::new(), None);
    let mut ridges = BTreeSet::new();
    for f in near.into_iter().filter_map(|f| body.face(f)) {
        read(budget, 1, stop)?;
        goes.read_plane(f, budget, stop)?;
        if f.loops().len() != 1 || goes.plane(f.id()).is_none() {
            continue;
        }
        let corners = f.uses().count();
        read(budget, corners, stop)?;
        for u in f.uses() {
            goes.read_round(u.start(), budget, stop)?;
        }
        let edges: BTreeMap<EdgeId, Option<f64>> = f
            .uses()
            .map(|u| (u.edge().id(), goes.gone(u.edge())))
            .collect();
        let Some(at) = edges.values().flatten().copied().min_by(f64::total_cmp) else {
            continue;
        };
        let over = (at - 1.0) * far;
        // Two flanks may come within the zone of each other while another face still goes far.
        let past = over > zone * (1.0 + HELD);
        if past && (at - 1.0) * slow > zone * (1.0 + HELD) {
            continue;
        }
        let left = edges
            .iter()
            .filter(|e| !e.1.is_some_and(|t| together(f.id(), t, at)))
            .filter_map(|e| body.edge(*e.0));
        let left: Vec<_> = left.collect();
        let [a, b] = left[..] else { continue };
        let ends = |e: Edge<'_>| [e.start().id(), e.end().id()];
        if ends(a).iter().any(|v| ends(b).contains(v)) {
            continue;
        }
        // Where the move parts a corner into an edge of this face, that edge grows between its
        // neighbours, and it does not close.
        read(budget, corners, stop)?;
        if goes.widens(f) {
            continue;
        }
        // Two that face one way or against each other do not meet over it: one lands on the other,
        // or a wall between them has gone. The offset's own routes make those.
        let across = |e: Edge<'_>| e.fins().map(|x| x.face).find(|&g| g != f.id());
        let (Some(p), Some(q)) = (across(a), across(b)) else {
            continue;
        };
        let (Some(n), Some(m)) = (goes.plane(p), goes.plane(q)) else {
            continue;
        };
        if n.cross(m).length() <= scx_local::TANGENT_ANGLE {
            // The rails of a strip which the move of one or both flanks leaves
            // just short of closing. Read its width before rounding the two planes.
            let goes_in = [p, q].map(|g| moved.get(&g).copied().unwrap_or(0.0));
            if n.dot(m) < 0.0
                && over > 0.0
                && goes_in.iter().all(|&d| d <= 0.0)
                && goes_in != [0.0; 2]
            {
                ridges.insert([p.min(q), p.max(q)]);
            }
            let short = at < 1.0 && !together(f.id(), at, 1.0);
            if n.dot(m) > 0.0 && moved.contains_key(&f.id()) && short {
                turns = turns.or_else(|| Some(f.id()));
            }
            continue;
        }
        if past {
            continue;
        }
        if over > 0.0 {
            let thin = end.thin(budget, stop)? * held(f.id());
            let own = goes.plane(f.id());
            let left = goes.apart(a, b).map(|[wide, most]| Left {
                wide,
                high: own
                    .and_then(|o| spread(o, n, m))
                    .map_or(f64::INFINITY, |s| most / s),
                way: over,
            });
            // Not told is not gone.
            if left.is_none_or(|left| left.stays(thin)) {
                hairs.push(f.id());
                continue;
            }
        }
        shut.push(Shut {
            face: f.id(),
            at,
            rails: [a.id(), b.id()],
            met: [p, q],
        });
    }
    // The earliest that something is left of to meet over.
    let all = shut.clone();
    let mut whole = Vec::new();
    let mut slit = false;
    // In the order of their places, those at one place in the order read.
    let mut placed: Vec<(usize, Shut)> = shut.into_iter().enumerate().collect();
    placed.sort_by(|a, b| a.1.at.total_cmp(&b.1.at));
    let mut left = placed.as_slice();
    while let Some(&(_, Shut { at, .. })) = left.first() {
        let now = left.iter().take_while(|s| together(s.1.face, s.1.at, at));
        let here = now.count().max(1);
        let (now, later) = left.split_at(here);
        let mut now = now.to_vec();
        now.sort_by_key(|s| s.0);
        let now: Vec<Shut> = now.into_iter().map(|s| s.1).collect();
        let slits = slits(&now, &mut goes, budget, stop)?;
        let sides: BTreeSet<FaceId> = slits.iter().map(|s| s.face).collect();
        let now: Vec<Shut> = now
            .into_iter()
            .filter(|s| !sides.contains(&s.face))
            .collect();
        slit |= !slits.is_empty();
        whole.extend(slits);
        let (now, gone) = outlived(&now, &mut goes, budget, stop)?;
        whole.extend(gone);
        if !now.is_empty() {
            return Ok(Closings {
                shut: now,
                whole,
                turns,
                all,
                hairs,
                slit,
                ridges,
            });
        }
        left = later;
    }
    Ok(Closings {
        shut: Vec::new(),
        whole,
        turns,
        all,
        hairs,
        slit,
        ridges,
    })
}

/// [`scx_local::flat_face`], what a net takes charged before it is read: each use as the walk over the loops comes
/// to it, with the stored points of its pcurve; the box of the trim, part by part ([`Face::uv_box_by`]), which the
/// test then finds read; and the net's own points. A plane's own is there.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
pub(crate) fn flat_face(
    f: Face<'_>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3)>, OffsetError> {
    let count = |n: u64| usize::try_from(n).unwrap_or(usize::MAX);
    if let Surface::Nurbs(net) = f.surface() {
        for u in f.uses() {
            read(budget, count(1 + u.geom().stored_points()), stop)?;
        }
        f.uv_box_by(|n| read(budget, count(n), stop))?;
        read(budget, net.points().points().len(), stop)?;
    }
    Ok(scx_local::flat_face(f, zone))
}

/// [`Face::outward_flat`], each part of what a net takes charged before it is read ([`Face::outward_flat_by`]).
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`]: neither says anything of the face.
pub(crate) fn outward_flat(
    f: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3)>, OffsetError> {
    let charge = |n| read(budget, usize::try_from(n).unwrap_or(usize::MAX), stop);
    Ok(f.outward_flat_by(charge)?.map(|(p, n, _)| (p, n)))
}

/// `n` more things read of the body: charged before they are read, and the stop polled. Where the budget does
/// not cover all of them none is read, and one unit past what is left is charged, however many they are.
pub(crate) fn read(budget: &mut Budget, n: usize, stop: &Stop) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    let most = budget.remaining().saturating_add(1);
    let work = most.min(n as u64);
    budget.charge(work).map_err(|_| OffsetError::Exhausted)
}

/// Those of `now`, which close at one place, that two faces are left to meet over, then the others:
/// where all the sides of a piece close together (a wedge cut off on the way, run down to its edge)
/// the piece is gone, and no neighbours meet ([`emptied`]). In neither where all that is left is
/// planes facing one way or against each other: two walls that land on each other, and what stood
/// between them with them. The offset's own routes make those.
///
/// Those that meet one another over their rails are one group with one answer, read once.
fn outlived(
    now: &[Shut],
    goes: &mut Goes<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Shut>, Vec<Shut>), OffsetError> {
    let closing: BTreeSet<FaceId> = now.iter().map(|s| s.face).collect();
    let mut beside: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for s in now {
        for g in s.met {
            beside.entry(s.face).or_default().push(g);
            if closing.contains(&g) {
                beside.entry(g).or_default().push(s.face);
            }
        }
    }
    // Whether each has gone whole, `None` where it is in neither.
    let mut fate: BTreeMap<FaceId, Option<bool>> = BTreeMap::new();
    for s in now {
        if fate.contains_key(&s.face) {
            continue;
        }
        let mut group = BTreeSet::from([s.face]);
        let mut next = vec![s.face];
        let mut left: BTreeSet<FaceId> = BTreeSet::new();
        while let Some(f) = next.pop() {
            let near = beside.get(&f).map_or(&[][..], Vec::as_slice);
            read(budget, 1 + near.len(), stop)?;
            for &g in near {
                if !closing.contains(&g) {
                    left.insert(g);
                } else if group.insert(g) {
                    next.push(g);
                }
            }
        }
        let mut on = left.iter().filter_map(|&f| goes.plane(f));
        let first = on.next();
        let is = if left.len() < 2 {
            Some(true)
        } else {
            on.any(|n| first.is_some_and(|m| n.cross(m).length() > scx_local::TANGENT_ANGLE))
                .then_some(false)
        };
        fate.extend(group.into_iter().map(|f| (f, is)));
    }
    let of = |whole| {
        let is = |s: &&Shut| fate.get(&s.face) == Some(&Some(whole));
        now.iter().filter(is).copied().collect()
    };
    Ok((of(false), of(true)))
}

/// The sides of the slits among `now`: two faces that look at each other and close at one place
/// between the same two others, which run from the one to the other. Once the second closes all four
/// are gone, and no two of them are left to meet.
fn slits(
    now: &[Shut],
    goes: &mut Goes<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Shut>, OffsetError> {
    read(budget, now.len(), stop)?;
    let mut beside: BTreeMap<[FaceId; 2], Vec<Shut>> = BTreeMap::new();
    for s in now {
        let [p, q] = s.met;
        let mut two = [p, q];
        two.sort_unstable();
        beside.entry(two).or_default().push(*s);
    }
    let mut sides = Vec::new();
    for (walls, two) in beside {
        let &[a, b] = two.as_slice() else { continue };
        let (Some(n), Some(m)) = (goes.plane(a.face), goes.plane(b.face)) else {
            continue;
        };
        if n.cross(m).length() > scx_local::TANGENT_ANGLE || n.dot(m) > 0.0 {
            continue;
        }
        let mut both = Vec::with_capacity(2);
        for wall in walls {
            let Some(f) = goes.body.face(wall) else {
                continue;
            };
            read(budget, 1, stop)?;
            if f.loops().len() != 1 || f.uses().take(5).count() != 4 {
                continue;
            }
            let edges = || f.uses().map(scx_brep::Use::edge);
            let on = |e: &Edge<'_>, g: FaceId| e.fins().any(|x| x.face == g);
            let of = |g: FaceId| edges().find(|e| on(e, g));
            let (Some(x), Some(y)) = (of(a.face), of(b.face)) else {
                continue;
            };
            let ends = |e: &Edge<'_>| [e.start().id(), e.end().id()];
            // Four sides: the two rails, and one from each end of the one to the other.
            let across = |e: &Edge<'_>| {
                let to = |r: &Edge<'_>| ends(e).iter().any(|v| ends(r).contains(v));
                e.id() == x.id() || e.id() == y.id() || to(&x) && to(&y)
            };
            if edges().all(|e| across(&e)) {
                both.push(Shut {
                    face: wall,
                    at: a.at.max(b.at),
                    rails: [x.id(), y.id()],
                    met: [a.face, b.face],
                });
            }
        }
        if both.len() == 2 {
            sides.extend([a, b]);
            sides.extend(both);
        }
    }
    Ok(sides)
}

/// The edges the faces `met` share.
fn shared(body: &Brep, [p, q]: [FaceId; 2]) -> impl Iterator<Item = Edge<'_>> {
    let uses = body.face(p).into_iter().flat_map(Face::uses);
    let edges = uses.map(scx_brep::Use::edge);
    edges.filter(move |e| e.fins().any(|x| x.face == q))
}

/// How the corners of a body of flat faces go with a move, each read once.
struct Goes<'a> {
    body: &'a Brep,
    asks: &'a BTreeMap<FaceId, f64>,
    /// The planes of the faces ([`scx_local::flat_face`]), `None` for one that lies on none.
    planes: BTreeMap<FaceId, Option<(Point3, Vec3)>>,
    corners: BTreeMap<(EdgeId, VertexId), Option<Vec3>>,
    rounds: BTreeMap<VertexId, Round>,
    /// The two faces that come to share an edge where a corner of four parts.
    joins: BTreeMap<VertexId, Option<[FaceId; 2]>>,
}

impl<'a> Goes<'a> {
    const fn new(body: &'a Brep, asks: &'a BTreeMap<FaceId, f64>) -> Self {
        Self {
            body,
            asks,
            planes: BTreeMap::new(),
            corners: BTreeMap::new(),
            rounds: BTreeMap::new(),
            joins: BTreeMap::new(),
        }
    }

    /// The outward normal of a face on a plane, or on a net within the zone of one.
    fn plane(&mut self, f: FaceId) -> Option<Vec3> {
        self.flat(f).map(|(_, n)| n)
    }

    /// A point of the plane a face lies on, and its outward normal, read once.
    fn flat(&mut self, f: FaceId) -> Option<(Point3, Vec3)> {
        let zone = self.body.resolution().zone().mm();
        let read = || scx_local::flat_face(self.body.face(f)?, zone);
        *self.planes.entry(f).or_insert_with(read)
    }

    /// [`Self::flat`], read now, a net's paid for ([`flat_face`]).
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn read_plane(
        &mut self,
        f: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), OffsetError> {
        if !self.planes.contains_key(&f.id()) {
            let zone = self.body.resolution().zone().mm();
            let flat = flat_face(f, zone, budget, stop)?;
            self.planes.insert(f.id(), flat);
        }
        Ok(())
    }

    /// The planes of the faces round `v`, read now ([`Self::read_plane`]).
    fn read_planes(
        &mut self,
        v: Vertex<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), OffsetError> {
        let round = self.round(v);
        for f in round.faces.iter().filter_map(|&f| self.body.face(f)) {
            self.read_plane(f, budget, stop)?;
        }
        Ok(())
    }

    /// How wide what is left between the edges `a` and `b` of a face is at the end of the move: at each line, how
    /// far the ends of the other edge are off it at most; the lesser is the width, and the greater the most
    /// the two are apart anywhere along the face.
    fn apart(&mut self, a: Edge<'_>, b: Edge<'_>) -> Option<[f64; 2]> {
        let mut ends = |e: Edge<'_>| {
            let mut to = |v: Vertex<'_>| Some(v.point().to_vec() + self.corner(e, v)?);
            Some([to(e.start())?, to(e.end())?])
        };
        let (a, b) = (ends(a)?, ends(b)?);
        let off = |[p, q]: [Vec3; 2], of: [Vec3; 2]| {
            let along = (of[1] - of[0]).normalized()?.as_vec();
            let off = |x: Vec3| (x - of[0]).cross(along).length();
            Some(off(p).max(off(q)))
        };
        let (x, y) = (off(a, b)?, off(b, a)?);
        Some([x.min(y), x.max(y)])
    }

    /// How far the end `v` of the edge `e` goes by the whole move, the meet of its two planes and the
    /// one it runs into there ([`Goes::past`]); `None` for a corner of any others that moves. The
    /// planes all pass through it, so no origin is needed.
    fn corner(&mut self, e: Edge<'_>, v: Vertex<'_>) -> Option<Vec3> {
        let key = (e.id(), v.id());
        if let Some(&by) = self.corners.get(&key) {
            return by;
        }
        let by = self.solve(e, v);
        self.corners.insert(key, by);
        by
    }

    fn solve(&mut self, e: Edge<'_>, v: Vertex<'_>) -> Option<Vec3> {
        let Round { faces: met, moves } = self.round(v);
        if !moves {
            return Some(Vec3::ZERO);
        }
        let sides: Vec<FaceId> = e.fins().map(|x| x.face).collect();
        let &[p, q] = sides.as_slice() else {
            return None;
        };
        if let Some(past) = self.past(e, v) {
            return self.meet([p, q, past]);
        }
        // Four planes that go on through one point: whichever is taken.
        let mut others = met.iter().copied().filter(|f| !sides.contains(f));
        let (Some(a), Some(b), None) = (others.next(), others.next(), others.next()) else {
            return None;
        };
        let (at, too) = (self.meet([p, q, a])?, self.meet([p, q, b])?);
        ((at - too).length() <= self.body.resolution().zone().mm()).then_some(at)
    }

    /// The faces round `v`, read once.
    fn round(&mut self, v: Vertex<'_>) -> Round {
        let asks = self.asks;
        let read = || {
            let mut round = Rounding::default();
            v.edges().for_each(|e| round.add(e, asks));
            round.done()
        };
        self.rounds.entry(v.id()).or_insert_with(read).clone()
    }

    /// [`Self::round`] and the planes there, read now, each edge charged before.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn read_round(
        &mut self,
        v: Vertex<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), OffsetError> {
        if self.rounds.contains_key(&v.id()) {
            return Ok(());
        }
        let mut round = Rounding::default();
        for e in v.edges() {
            read(budget, 1, stop)?;
            round.add(e, self.asks);
        }
        self.rounds.insert(v.id(), round.done());
        self.read_planes(v, budget, stop)
    }

    /// How far the meet of three planes through one point goes by the whole move.
    fn meet(&mut self, of: [FaceId; 3]) -> Option<Vec3> {
        let mut planes = Vec::with_capacity(3);
        for f in of {
            planes.push((self.plane(f)?, self.asks.get(&f).copied().unwrap_or(0.0)));
        }
        let [(a, x), (b, y), (c, z)] = planes[..] else {
            return None;
        };
        let by = (b.cross(c) * x + c.cross(a) * y + a.cross(b) * z) / a.dot(b.cross(c));
        by.is_finite().then_some(by)
    }

    /// The face the edge `e` runs into at its end `v` as the move goes on: the third one there, or
    /// at a corner of four that parts, the one of the two that join there which is not beside `e`.
    /// `None` where a corner of four stays one, and at any other.
    fn past(&mut self, e: Edge<'_>, v: Vertex<'_>) -> Option<FaceId> {
        let beside = |f: &FaceId| e.fins().any(|x| x.face == *f);
        let met = self.round(v).faces;
        let mut others = met.iter().copied().filter(|f| !beside(f));
        match met.len() {
            3 => others.next().filter(|_| others.next().is_none()),
            4 => self.joined(v)?.into_iter().find(|f| !beside(f)),
            _ => None,
        }
    }

    /// The two faces that come to share an edge where the corner `v` of four flat faces parts, as the
    /// winding route reads it (`crate::planar::parts`); `None` where none do.
    fn joined(&mut self, v: Vertex<'_>) -> Option<[FaceId; 2]> {
        if let Some(&two) = self.joins.get(&v.id()) {
            return two;
        }
        let zone = self.body.resolution().zone().mm();
        let mut four = Vec::with_capacity(4);
        for f in self.round(v).faces {
            let flat = self.flat(f);
            let by = self.asks.get(&f).copied().unwrap_or(0.0);
            four.extend(flat.map(|(o, n)| (f, n, o.to_vec().dot(n), by)));
        }
        let two = <[_; 4]>::try_from(four)
            .ok()
            .and_then(|four| crate::planar::parts(v, &four, zone));
        self.joins.insert(v.id(), two);
        two
    }

    /// Whether the move parts a corner of `f` into an edge of it.
    fn widens(&mut self, f: Face<'_>) -> bool {
        f.uses().any(|u| {
            let v = u.start();
            self.round(v).faces.len() == 4
                && self.joined(v).is_some_and(|two| two.contains(&f.id()))
        })
    }

    /// Whether the faces `met` share an edge that the `rail` between them runs into with the part
    /// `at` of the move made.
    fn pinched(&mut self, met: [FaceId; 2], rail: Edge<'_>, at: f64) -> bool {
        let body = self.body;
        let zone = body.resolution().zone().mm();
        let mut there =
            |e: Edge<'_>, v: Vertex<'_>| Some(v.point().to_vec() + self.corner(e, v)? * at);
        let (Some(a), Some(b)) = (there(rail, rail.start()), there(rail, rail.end())) else {
            return false;
        };
        shared(body, met).any(|e| {
            let (Some(c), Some(d)) = (there(e, e.start()), there(e, e.end())) else {
                return false;
            };
            let (long, along) = ((d - c).length(), d - c);
            let on = |x: Vec3| {
                let t = (x - c).dot(along) / (long * long);
                (x - c - along * t).length() <= zone
                    && t * long >= -zone
                    && (t - 1.0) * long <= zone
            };
            on(a) && on(b)
        })
    }

    /// The part of the move, or of more than it, at which the straight edge `e` has no length.
    fn gone(&mut self, e: Edge<'_>) -> Option<f64> {
        let straight = matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        if !straight
            && !matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        {
            return None;
        }
        let along = e.end().point() - e.start().point();
        let by = self.corner(e, e.end())? - self.corner(e, e.start())?;
        let at = -along.dot(along) / along.dot(by);
        (at.is_finite() && at > 0.0).then_some(at)
    }
}

/// The refusal of a move of `asks` that `face` closes on the way of and cannot be taken out, or of
/// what is left of it past the closings.
pub(crate) fn closes(face: Option<FaceId>, asks: &[(FaceId, Length)]) -> OffsetError {
    let mut faces: Vec<FaceId> = face.into_iter().collect();
    faces.extend(asks.iter().map(|a| a.0).filter(|&f| Some(f) != face));
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces,
        cause: face.map(|face| TopologyCause::Gap(GapCause::FaceCloses { face })),
    })
}

/// Where the faces across the rails of `shut` meet when it closes, midway along the edge they meet
/// at.
fn place(body: &Brep, shut: &Shut, asks: &BTreeMap<FaceId, f64>) -> Option<Vec3> {
    let mut goes = Goes::new(body, asks);
    let e = body.edge(shut.rails[0])?;
    let mut at = |v: Vertex<'_>| Some(v.point().to_vec() + goes.corner(e, v)? * shut.at);
    Some((at(e.start())? + at(e.end())?) * 0.5)
}

/// Where the faces across the rails of `shut` meet with the part `t` of the move of `asks` made,
/// midway between the ends, and whether each runs on over its rail to there, or back over itself.
fn meeting(
    body: &Brep,
    shut: &Shut,
    asks: &BTreeMap<FaceId, f64>,
    t: f64,
) -> Option<(Vec3, [bool; 2])> {
    let zone = body.resolution().zone().mm();
    let plane = |f: FaceId| {
        let (o, n) = scx_local::flat_face(body.face(f)?, zone)?;
        let by = asks.get(&f).copied().unwrap_or(0.0);
        Some((n, o.to_vec().dot(n) + by * t))
    };
    let [(n, a), (m, b)] = [plane(shut.met[0])?, plane(shut.met[1])?];
    let rail = body.edge(shut.rails[0])?;
    let mut goes = Goes::new(body, asks);
    let mut at = |v: Vertex<'_>| {
        let past = goes.past(rail, v).or_else(|| {
            let mut faces = v.edges().flat_map(|e| e.fins().map(|x| x.face));
            faces.find(|f| *f != shut.face && !shut.met.contains(f))
        });
        let end = past.filter(|f| *f != shut.face && !shut.met.contains(f))?;
        let (k, c) = plane(end)?;
        let x = (m.cross(k) * a + k.cross(n) * b + n.cross(m) * c) / n.dot(m.cross(k));
        x.is_finite().then_some(x)
    };
    let meet = (at(rail.start())? + at(rail.end())?) * 0.5;
    let mut over = |met: FaceId, rail: EdgeId| {
        let face = body.face(met)?;
        let u = face.uses().find(|u| u.edge().id() == rail)?;
        let (s, e) = (u.start(), u.end());
        // The face lies left of its loop, seen against its surface's normal.
        let (_, out) = scx_local::flat_face(face, zone)?;
        let front = face.shell(FaceSide::Front).region().is_solid();
        let normal = if front { -out } else { out };
        let into = normal.cross(e.point() - s.point());
        let gone = if t == 0.0 {
            Vec3::ZERO
        } else {
            goes.corner(u.edge(), s)? * t
        };
        let from = s.point().to_vec() + gone;
        Some((meet - from).dot(into) < 0.0)
    };
    let ([p, q], [a, b]) = (shut.met, shut.rails);
    Some((meet, [over(p, a)?, over(q, b)?]))
}

/// Whether neither face across the rails of `shut` runs on to where they meet, just short of the
/// closing: they run together at their other end, past which one has cut the other off, so that the
/// face goes with a piece that is parted from the body before.
fn parted(body: &Brep, shut: &Shut, asks: &BTreeMap<FaceId, f64>, t: f64) -> bool {
    meeting(body, shut, asks, t).is_some_and(|(_, over)| over == [false, false])
}

/// What of `body` is at `p`, asked for the closing `shut`.
fn at_place(
    body: &Brep,
    shut: &Shut,
    p: Vec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<scx_bodyq::PointClass, OffsetError> {
    let at = scx_bodyq::classify_point_under(
        body,
        Point3::ORIGIN + p,
        cx.settings.proofs,
        budget,
        cx.stop,
    );
    at.map_err(|e| unread(&e, shut))
}

/// What a question about `shut` that `scx_bodyq` did not answer ends the move with: the refusal
/// naming the face for one it does not take, and a stop, a spent budget or a defect as it is.
fn unread(e: &scx_bodyq::BodyqError, shut: &Shut) -> OffsetError {
    match e {
        scx_bodyq::BodyqError::Exhausted { .. } => OffsetError::Exhausted,
        scx_bodyq::BodyqError::Cancelled => OffsetError::Stopped,
        scx_bodyq::BodyqError::Defect(_) => {
            OffsetError::Local(LocalError::Defect(LocalDefect::Query(*e)))
        }
        _ => closes(Some(shut.face), &[]),
    }
}

/// Whether the faces across the rails of `shut` can run on to where they meet: that place is in the
/// material where they run into it, in the open where they build it on, or on
/// one of them. Where it is not, a wall has another face of the body to run into before the closing.
fn clear(
    body: &Brep,
    shut: &Shut,
    asks: &BTreeMap<FaceId, f64>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let zone = body.resolution().zone().mm();
    let flat = body
        .face(shut.face)
        .and_then(|f| scx_local::flat_face(f, zone));
    let still = meeting(body, shut, asks, 0.0);
    let (Some((p, _)), Some((o, n))) = (still, flat) else {
        return Ok(true);
    };
    let into = (p - o.to_vec()).dot(n) < 0.0;
    Ok(match at_place(body, shut, p, budget, cx)? {
        scx_bodyq::PointClass::In(r) => {
            body.region(r).is_some_and(scx_brep::Region::is_solid) == into
        }
        // One of the two may run back over itself, the other on to it.
        scx_bodyq::PointClass::On(Entity::Face(f)) => shut.met.contains(&f),
        _ => false,
    })
}

/// Whether the faces across the rails of `shut` meet over it on the body as given: each that runs on
/// to there has no other face of the body in its way, and one that runs back over itself reaches
/// as far.
///
/// Read along the line midway between the ends, which by itself says nothing of the rest of the
/// strip. [`Closings::walked`] asks it only of a closing that `crate::passes` makes on that body, at
/// the end of the move or on a body with curved faces, and that route checks its own result.
fn meets_there(
    body: &Brep,
    shut: &Shut,
    asks: &BTreeMap<FaceId, f64>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let Some((p, over)) = meeting(body, shut, asks, 0.0) else {
        return Ok(false);
    };
    if over == [false, false] || !clear(body, shut, asks, budget, cx)? {
        return Ok(false);
    }
    let zone = body.resolution().zone().mm();
    let on = match at_place(body, shut, p, budget, cx)? {
        scx_bodyq::PointClass::On(Entity::Face(f)) => Some(f),
        _ => None,
    };
    for ((met, rail), over) in shut.met.into_iter().zip(shut.rails).zip(over) {
        if !over {
            if on != Some(met) {
                return Ok(false);
            }
            continue;
        }
        let Some(e) = body.edge(rail) else {
            return Ok(false);
        };
        let from = (e.start().point().to_vec() + e.end().point().to_vec()) * 0.5;
        let way = p - from;
        let long = way.length();
        if long <= zone {
            continue;
        }
        for f in body.faces().map(Face::id) {
            if f == shut.face || shut.met.contains(&f) {
                continue;
            }
            read(budget, 1, cx.stop)?;
            let from = Point3::ORIGIN + from;
            let hits = scx_bodyq::face_line_hits(body, f, from, way, budget, cx.stop);
            let hits = hits.map_err(|e| unread(&e, shut))?;
            if hits.iter().any(|h| h.t > zone && h.t < long - zone) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// `body` without the pieces and holes whose sides `whole` are, which have no width left before the
/// move ends: the pieces go with their ends, in one edit, and the holes are filled. The report says
/// all that it cost, and where it fails that is noted as unreported.
///
/// # Errors
///
/// [`OffsetError::NoSolid`] where nothing is left; the refusal naming the face where its piece does
/// not go with it, or its hole cannot be filled; [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn emptied(
    by: &Makes<'_>,
    body: &Brep,
    whole: &[Shut],
    moved: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    cx.own_budget(|budget, cx| {
        let done = emptied_on(by, body, whole, moved, budget, cx)?;
        settled(done, budget)
    })
}

/// [`emptied`], its work on `budget`.
fn emptied_on(
    by: &Makes<'_>,
    body: &Brep,
    whole: &[Shut],
    moved: &[FaceId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    read(budget, whole.len(), cx.stop)?;
    let sides: BTreeSet<FaceId> = whole.iter().map(|s| s.face).collect();
    let refuse = || {
        whole
            .first()
            .map_or(OffsetError::NoSolid, |s| closes(Some(s.face), &[]))
    };
    // The faces of each solid that one of the sides bounds, and whether it goes whole: its other
    // faces are ends then, each bounded by sides that close alone.
    let mut pieces: BTreeMap<RegionId, (BTreeSet<FaceId>, bool)> =
        crate::direct::shoulder::lumps(body, &sides)
            .into_iter()
            .map(|lump| (lump, (BTreeSet::new(), true)))
            .collect();
    for f in body.faces() {
        read(budget, 1 + f.uses().count(), cx.stop)?;
        let piece = crate::direct::shoulder::lump(f).and_then(|lump| pieces.get_mut(&lump));
        let Some((own, all)) = piece else { continue };
        own.insert(f.id());
        *all &= sides.contains(&f.id()) || across(f).all(|g| sides.contains(&g));
    }
    let gone: BTreeMap<RegionId, BTreeSet<FaceId>> = pieces
        .into_iter()
        .filter_map(|(lump, (own, all))| all.then_some((lump, own)))
        .collect();
    let mut holes = sides;
    for f in gone.values().flatten() {
        holes.remove(f);
    }
    let mut done: Option<Done<Offset>> = None;
    if !gone.is_empty() {
        if body.lumps().count() == gone.len() {
            return Err(OffsetError::NoSolid);
        }
        let (made, changes) = (by.without)(body, &gone, budget, cx)?.ok_or_else(refuse)?;
        done = Some(Done::new(made, changes, Report::empty(0)));
    }
    if !holes.is_empty() {
        let cur = done.as_ref().map_or(body, |d| &d.body);
        let holes: Vec<FaceId> = holes.into_iter().collect();
        let filled = |cx: &mut Cx<'_>| (by.deleted)(cur, &holes, moved, cx);
        let made = counted(budget, cx, filled, |d| Some(&d.report))??;
        done = Some(match done {
            Some(before) => before.then(made),
            None => made,
        });
    }
    done.ok_or_else(refuse)
}

/// `shut` as the report states it: where its rails meet, and which faces do there.
fn used(body: &Brep, shut: &Shut, asks: &BTreeMap<FaceId, f64>, asked: Option<f64>) -> UsedUp {
    let fallback = || {
        body.edge(shut.rails[0])
            .map_or(Point3::ORIGIN, |e| e.start().point())
            .to_vec()
    };
    let at = place(body, shut, asks).unwrap_or_else(fallback);
    UsedUp {
        face: shut.face,
        at: [at.x, at.y, at.z].map(Mm::new),
        met: shut.met.to_vec(),
        asked: asked.map(Mm::new),
    }
}

/// Whether `e` says that the geometry does not take a step: a refusal or a case not made, of its
/// own or of the local operation in it. A stop, a spent budget and a defect say nothing of the face
/// that closes, however deep they are wrapped.
fn refuses(e: &OffsetError) -> bool {
    match e {
        // A limit of the search's own is an answer; a share of the caller's budget is none.
        OffsetError::FacesUndecided { why, .. } => *why != scx_check::Why::Exhausted,
        OffsetError::Local(e) => matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
        e => e.changes_topology(),
    }
}

/// What the walk makes a body with: `crate::passes::deleted`, and on the budget given
/// `crate::by_shell::without_lumps` and [`step`].
struct Makes<'a> {
    without: &'a Removes<'a>,
    deleted: &'a Deletes<'a>,
    step: &'a Steps<'a>,
}

type Removes<'a> = dyn Fn(
        &Brep,
        &BTreeMap<RegionId, BTreeSet<FaceId>>,
        &mut Budget,
        &Cx<'_>,
    ) -> Result<Option<(Brep, Changes)>, OffsetError>
    + 'a;
type Deletes<'a> =
    dyn Fn(&Brep, &[FaceId], &[FaceId], &mut Cx<'_>) -> Result<Done<Offset>, OffsetError> + 'a;
type Steps<'a> = dyn Fn(
        &Brep,
        &OwnSurfaces,
        &[(FaceId, Length)],
        &mut Budget,
        &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError>
    + 'a;

/// The move of `asks` in steps, each face that closes between moved ones taken out where it does
/// ([the module](self)); `None` where none closes so. `own` is what the faces read as nets lay on. `hairs` takes
/// the faces the move leaves a hair wide, for [`hairs_held`] on what is made in the end.
///
/// # Errors
///
/// [`crate::OffsetUnsupported::TopologyChanges`] naming the face that closes where it cannot be
/// taken out; [`MoveRefusal::Separates`] where one of the faces leaves the body in pieces by its own move
/// ([`left_on_nothing`]); the refusals of a step's own offset; [`OffsetError::Exhausted`] where all of it, the
/// reading too, passes `budget`, on which the work of what is made stands.
// perf: two offsets and a deletion for each closing, where a move in one go would be wrong.
pub(crate) fn staged(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    hairs: &mut Vec<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let by = Makes {
        without: &crate::by_shell::without_lumps,
        deleted: &crate::passes::deleted,
        step: &step,
    };
    let made = staged_by(&by, body, own, asks, hairs, budget, cx)?;
    if let Some(done) = &made {
        let faces = left_on_nothing(body, own, asks, done, budget, cx)?;
        if !faces.is_empty() {
            let parts = LocalRefusal::Move(MoveRefusal::Separates { faces });
            return Err(OffsetError::Local(parts.into()));
        }
    }
    Ok(made)
}

/// The faces of `made` that are left of the `hairs` ([`Closings::hairs`]) of the move of `asks`, each with its
/// hair, if each corner of them stands on its planes. The join draws an edge no longer than the resolution into
/// one corner. Where that is off one of the walls by more than the resolution, no record says so (row PF11477).
///
/// # Errors
///
/// [`crate::OffsetUnsupported::TopologyChanges`] naming the hair with a corner more than the resolution, and
/// more than its record, off a plane; [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
// perf: only where a face is left a hair wide: the history of the move once, each plane beside once, and the
// hairs' corners.
pub(crate) fn hairs_held<C>(
    hairs: &[FaceId],
    asks: &[(FaceId, Length)],
    made: &Done<C>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, FaceId>, OffsetError> {
    let mut of = BTreeMap::new();
    if hairs.is_empty() {
        return Ok(of);
    }
    let kept = made.changes.faces.kept_index(|n| read(budget, n, stop))?;
    let mut planes: BTreeMap<FaceId, Option<(Point3, Vec3)>> = BTreeMap::new();
    let zone = made.body.resolution().zone().mm();
    for &hair in hairs {
        read(budget, 1, stop)?;
        of.extend(kept.of(hair).map(|f| (f, hair)));
    }
    for (&f, &hair) in &of {
        for u in made.body.face(f).into_iter().flat_map(Face::uses) {
            for v in [u.edge().start(), u.edge().end()] {
                let held = v.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
                for fin in v.edges().flat_map(Edge::fins) {
                    read(budget, 1, stop)?;
                    let flat = if let Some(flat) = planes.get(&fin.face) {
                        *flat
                    } else {
                        let flat = match made.body.face(fin.face) {
                            Some(face) => outward_flat(face, budget, stop)?,
                            None => None,
                        };
                        planes.insert(fin.face, flat);
                        flat
                    };
                    let off = flat.map(|(p, n)| crate::used_up::height(p, n, v.point()));
                    if off.is_some_and(|h| h.lo > held || h.hi < -held) {
                        return Err(closes(Some(hair), asks));
                    }
                }
            }
        }
    }
    Ok(of)
}

/// The faces of `asks` that leave the body in pieces by their own move, as the direct edits refuse it: an end
/// that closes under what stands on its neighbour leaves that on nothing. Two faces may part a body together, as the
/// sides of a neck that come to each other: one that something closes between it and another that goes as well
/// ([`closes_together`]) is not among them, nor is one whose move alone leaves the body whole.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
// perf: the history and the faces of both bodies once. Where the body came apart, the closings of the move once more
// and a walk for each face moved that is gone from it.
fn left_on_nothing(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    done: &Done<Offset>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let stop = cx.stop;
    read(budget, asks.len(), stop)?;
    let moved = asks.iter().copied().filter(|a| a.1.mm() != 0.0);
    let mut moved: Vec<(FaceId, Length)> = moved.collect();
    let one = moved.len() == 1;
    let kept = done.changes.faces.kept_index(|n| read(budget, n, stop))?;
    if !one {
        moved.retain(|a| kept.of(a.0).next().is_none());
    }
    let mut apart = came_apart(body, &moved, (done, &kept), budget, stop)?;
    if apart.is_empty() {
        return Ok(Vec::new());
    }
    let parts = |asks: &[_], budget: &mut Budget, cx: &mut Cx<'_>| {
        cx.metered(budget, |cx| crate::direct::pull::parting(body, asks, cx))
    };
    if one {
        return parts(&apart, budget, cx);
    }
    let closings = first(body, asks, budget, stop)?.all;
    let gone: BTreeMap<FaceId, Length> = moved.into_iter().collect();
    read(budget, closings.len(), stop)?;
    let together = closes_together(&closings, &gone);
    apart.retain(|a| !together.contains(&a.0));
    let mut alone = Vec::new();
    for face in parts(&apart, budget, cx)? {
        let Some(&by) = gone.get(&face) else {
            continue;
        };
        match staged(body, own, &[(face, by)], &mut Vec::new(), budget, cx) {
            Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                MoveRefusal::Separates { .. },
            )))) => alone.push(face),
            Err(e @ (OffsetError::Exhausted | OffsetError::Stopped)) => return Err(e),
            // What it does alone is not told.
            _ => {}
        }
    }
    Ok(alone)
}

/// Those of `asks` whose lump of `body` is in more than one piece in `done`, whose history `kept` reads.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
fn came_apart<C>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    (done, kept): (&Done<C>, &KeptIndex<FaceId>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(FaceId, Length)>, OffsetError> {
    let lump = |b: &Brep, f| b.face(f).and_then(crate::direct::shoulder::lump);
    read(budget, asks.len(), stop)?;
    let of: Vec<_> = asks.iter().map(|&a| (a, lump(body, a.0))).collect();
    // Of each lump asked for, the first piece found and whether there is another.
    let mut pieces: BTreeMap<RegionId, (Option<RegionId>, bool)> = of
        .iter()
        .filter_map(|(_, l)| Some((((*l)?), (None, false))))
        .collect();
    if pieces.is_empty() {
        return Ok(Vec::new());
    }
    for f in body.faces() {
        read(budget, 1, stop)?;
        let Some((piece, more)) = lump(body, f.id()).and_then(|l| pieces.get_mut(&l)) else {
            continue;
        };
        for g in kept.of(f.id()) {
            read(budget, 1, stop)?;
            if let Some(l) = lump(&done.body, g) {
                *more |= *piece.get_or_insert(l) != l;
            }
        }
    }
    let apart = |l: Option<RegionId>| l.and_then(|l| pieces.get(&l)).is_some_and(|p| p.1);
    Ok(of.into_iter().filter(|a| apart(a.1)).map(|a| a.0).collect())
}

/// The faces of `gone`, each with its travel, that close something between them: a face of the `closings` ends where
/// two of them come together over it, each by its own travel to that side, as the sides of a neck do over the
/// two others. That is where the body gives way by both, and it is told by the place: another face that moves
/// somewhere else has no part in it.
fn closes_together(closings: &[Shut], gone: &BTreeMap<FaceId, Length>) -> BTreeSet<FaceId> {
    let pair = |s: &Shut| {
        let [p, q] = s.met.map(|f| gone.get(&f).map(|d| d.mm()));
        // Over a side of the stock both go in, over one of a hole both out.
        (p? * q? > 0.0).then_some(s.met)
    };
    closings.iter().filter_map(pair).flatten().collect()
}

/// How a planar ridge left a resolution wide or less ends (#2683).
enum Ridge {
    /// The winding join records the lost strip on both flanks.
    Thin,
    /// The fraction of the travel that stores the flanks at the wide end of the
    /// rounding interval for a width of exactly the resolution.
    At(f64),
}

/// The strip between the two rails of [`Closings::ridges`], `go` the distance of every face asked for. The outward
/// normals have opposite senses: a positive signed width is stock, a negative one a slot.
/// Read the difference and both travels together, even for plane origins far
/// apart along the planes. Rounding each moved plane first can lose the strip.
///
/// Only the travel of the two flanks counts, whatever else moves. Flanks drawn from corners of their own have opposite
/// normals within a rounding only. They are read as opposite where that turns neither off the other, over the
/// boxes of their edges and between the planes' origins, by more than the rounding of their places. The width is
/// allowed the same rounding, so at the limit of both this is a reading, not a proof.
///
/// `out` is [`farthest_out`] of the body, once read for one of the pairs.
fn ridge(
    body: &Brep,
    sides: [FaceId; 2],
    go: &BTreeMap<FaceId, f64>,
    out: &mut Option<[f64; 3]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ridge>, OffsetError> {
    read(budget, 2, stop)?;
    let [a, b] = sides.map(|id| body.face(id).and_then(crate::thin::outward_plane));
    let (Some((p, n)), Some((q, m))) = (a, b) else {
        return Ok(None);
    };
    let res = body.resolution();
    let zone = res.zone().mm();
    let own = sides.iter().filter_map(|f| go.get(f));
    let travel = own.fold(Expansion::default(), |sum, &d| sum.sub(&Expansion::of(d)));
    let width = dot3(&difference3(p, q), &vec3(n)).sub(&travel);
    if width.sign() <= 0 || width.enclosure().lo > zone * (1.0 + HELD) {
        return Ok(None);
    }
    // At least one flank runs into a tread. A whole block is not a ridge.
    let mut step = false;
    for wall in sides.into_iter().filter_map(|id| body.face(id)) {
        for u in wall.uses() {
            read(budget, 1, stop)?;
            step |= matches!(
                scx_bodyq::convex_mid(body, u.edge().id(), scx_local::TANGENT_ANGLE),
                Ok(scx_bodyq::Convexity::Concave)
            );
        }
    }
    if !step {
        return Ok(None);
    }
    let at = if let Some(at) = *out {
        at
    } else {
        // The places left empty are gone over too.
        let holes = body.vertex_slots().saturating_sub(body.vertices().len());
        read(budget, holes, stop)?;
        *out.insert(farthest_out(body, budget, stop)?)
    };
    let Some(least) = least_apart_along(res, n, at) else {
        return Ok(None);
    };
    if n != -m {
        let Some(reach) = reach_of(body, sides, p, budget, stop)? else {
            return Ok(None);
        };
        if (n + m).length() * reach.max((q - p).length()) > zone - least.mm() {
            return Ok(None);
        }
    }
    if width.sub(&Expansion::of(least.mm())).sign() < 0 {
        // The winding join takes flat faces alone; the routes for any other body drop the strip themselves.
        let mut meter = scx_local::Meter::new(budget, stop);
        let flat = crate::planar::all_flat(body, &mut meter).map_err(OffsetError::of_read)?;
        return Ok(flat.then_some(Ridge::Thin));
    }
    // D190 counts a rounding of both places under the resolution as equality.
    // Store equality on the other side of that same interval: the join reads
    // the stored planes and merges them through the resolution. Use one fraction
    // for both moves, so neither changes direction and their order cannot matter. No other
    // face's move is touched.
    let high = zone + (zone - least.mm());
    let short = Expansion::of(high).sub(&width);
    if short.sign() <= 0 || short.sub(&travel).sign() >= 0 {
        return Ok(None);
    }
    Ok(Some(Ridge::At(1.0 - short.quotient(&travel))))
}

/// The farthest that the edges of the two `faces` can stand from `p`, by their boxes, and so the flat faces in them.
/// `None` where an edge has no box.
fn reach_of(
    body: &Brep,
    faces: [FaceId; 2],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, OffsetError> {
    let mut reach = 0.0_f64;
    for u in faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::uses)
    {
        let edge = u.edge();
        // A spline's box is made from its knots and poles.
        let knots = match edge.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(c),
                ..
            } => c.knots().len(),
            _ => 0,
        };
        read(budget, 1 + knots, stop)?;
        let Some(held) = edge.bounding_box() else {
            return Ok(None);
        };
        reach = reach.max(held.max_distance_to_point(p));
    }
    Ok(Some(reach))
}

/// What the strips of [`Closings::ridges`] ask of the move.
#[derive(Debug, Default)]
struct Ridges {
    /// Whether the call is one strip's flanks alone, and that strip goes.
    thin: bool,
    /// The fraction of its distance that a flank goes, where that is not all of it.
    ///
    /// A flank of two strips takes the smaller fraction, so neither is thinner than it is to be. Either may then be
    /// wider: a flank holds back at most what its strip lacked that asked for the most, so a strip is widened by at most
    /// twice the largest correction of the call. A correction is at most twice what [`least_apart_along`] leaves off the
    /// resolution, a rounding.
    parts: BTreeMap<FaceId, f64>,
}

/// Reads all of `pairs` ([`ridge`]). The asks and the body's extent are read once.
fn ridges(
    body: &Brep,
    pairs: &BTreeSet<[FaceId; 2]>,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Ridges, OffsetError> {
    let mut found = Ridges::default();
    if pairs.is_empty() {
        return Ok(found);
    }
    read(budget, asks.len(), stop)?;
    let go: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let mut out = None;
    for &sides in pairs {
        match ridge(body, sides, &go, &mut out, budget, stop)? {
            None => {}
            // Beside other moves the routes for the body as given decide.
            Some(Ridge::Thin) => {
                found.thin |= go.len() == sides.iter().filter(|f| go.contains_key(f)).count();
            }
            Some(Ridge::At(k)) => {
                for f in sides {
                    let part = found.parts.entry(f).or_insert(k);
                    *part = part.min(k);
                }
            }
        }
    }
    Ok(found)
}

/// [`staged`], each body made by `by`.
fn staged_by(
    by: &Makes<'_>,
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    hairs: &mut Vec<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let mut next = first(body, asks, budget, cx.stop)?;
    hairs.append(&mut next.hairs);
    if !next.walked(body, asks, budget, cx)? {
        let Ridges { thin, parts } = ridges(body, &next.ridges, asks, budget, cx.stop)?;
        if thin && parts.is_empty() {
            let wound = |cx: &mut Cx<'_>| crate::join::wound(body, asks, cx);
            return counted(budget, cx, wound, |d| Some(&d.report))?.map(Some);
        }
        if parts.is_empty() {
            return Ok(None);
        }
        read(budget, asks.len(), cx.stop)?;
        let part = |&(f, d): &(FaceId, Length)| {
            let k = parts.get(&f).copied().unwrap_or(1.0);
            (f, Length::from_mm(d.mm() * k))
        };
        let asks: Vec<_> = asks.iter().map(part).collect();
        return (by.step)(body, own, &asks, budget, cx).map(Some);
    }
    // An end alone that its walls close goes through its own space in one cut (`crate::tip::end`), where all
    // of them are planes. The cut along nets may be refused, and the steps below read those as planes.
    if ends_on_planes(body, asks, budget, cx.stop)? {
        let ended = cx.metered(budget, |cx| crate::tip::end::closed(body, asks, cx))?;
        if ended.is_some() {
            return Ok(ended);
        }
    }
    // Nets that lie on planes are read as those, where they may be: the steps cut walls that run into
    // each other on planes only.
    let read = |cx: &mut Cx<'_>| crate::direct::pull::read(body, asks, cx);
    let analytic = counted(budget, cx, read, |_| None::<&Report<Offset>>)??;
    let body = analytic.as_ref().unwrap_or(body);
    let far = farthest(asks);
    let (zone, stop) = (body.resolution().zone().mm(), cx.stop);
    let way = Way::of(body, asks, budget, stop)?;
    // A step names faces the caller does not have: the refusal names the one that closes, and the
    // faces asked, as the body given has them.
    let given = |done: &Option<Done<Offset>>, faces: &[FaceId], budget: &mut Budget| match done {
        Some(d) => first_given(body, d, faces, budget, stop),
        None => Ok(faces.first().copied()),
    };
    let refuse = |done: &Option<Done<Offset>>, face: Option<FaceId>, budget: &mut Budget| {
        given(done, face.as_slice(), budget).map_or_else(|e| e, |face| closes(face, asks))
    };
    let named = |done: &Option<Done<Offset>>, face, e: OffsetError, budget: &mut Budget| {
        if refuses(&e) {
            refuse(done, face, budget)
        } else {
            e
        }
    };
    let mut done: Option<Done<Offset>> = None;
    // The face the body given has that closed last.
    let mut last: Option<FaceId> = None;
    let mut left = asks.to_vec();
    // The part of the whole move still to be made.
    let mut rest = 1.0_f64;
    // Whether the body stands just short of the next closing.
    let mut near = false;
    // The faces read to close by the end of the move, of the body as it stands.
    let faces = |next: &Closings| next.all.iter().map(|s| s.face).collect::<BTreeSet<_>>();
    let mut due = faces(&next);
    // Every round takes a face out, or goes most of the way to the next.
    for _ in 0..4 * body.faces().len() {
        if let Some(face) = next.turns {
            return Err(refuse(&done, Some(face), budget));
        }
        let cur = done.as_ref().map_or(body, |d| &d.body);
        let moved: Vec<FaceId> = left.iter().map(|a| a.0).collect();
        let (mut cut, shut) = if !next.whole.is_empty() {
            let whole = core::mem::take(&mut next.whole);
            let face = whole.first().map(|s| s.face);
            let made = counted(
                budget,
                cx,
                |cx| emptied(by, cur, &whole, &moved, cx),
                |d| Some(&d.report),
            )?
            .map_err(|e| named(&done, face, e, budget))?;
            (made, whole)
        } else if let Some(&Shut { face, at, .. }) = next.shut.first() {
            // Nearly to the closing.
            let least = APART * zone / (far * rest);
            let short = (at * LEFT).max(least);
            let paces: BTreeMap<FaceId, f64> = left.iter().map(|&(f, d)| (f, d.mm())).collect();
            // A body handed over with the face closing within `TIGHT` zones has no room for a step that stops
            // short of it, and the face may be too thin to take out. Where the faces across it both run
            // on over it, they cut it off themselves as they pass.
            let cut_off = |s: &Shut| {
                meeting(cur, s, &paces, 0.0).is_some_and(|(_, over)| over == [true, true])
            };
            let passes = |s: &[Shut]| s.iter().all(cut_off) && crate::planar::takes(cur, &left);
            let mut open = near || at * far * rest > TIGHT * zone || !passes(&next.shut);
            for s in next.shut.iter().filter(|_| near) {
                open = open
                    && !parted(cur, s, &paces, (at - short).max(0.0))
                    && clear(cur, s, &paces, budget, cx)
                        .map_err(|e| named(&done, Some(face), e, budget))?;
            }
            if at - short > 0.0 && !near || !open {
                // Where a wall runs into another face first, what it cuts off is gone past the
                // closing, and the winding route makes that step as a whole.
                let part = if open {
                    at - short
                } else {
                    (at + short).min(1.0)
                };
                let now = share(&left, part);
                let mut made = if open || !crate::planar::takes(cur, &now) {
                    (by.step)(cur, own, &now, budget, cx)
                } else {
                    let refused = closes(Some(face), &left);
                    let wound = |cx: &mut Cx<'_>| {
                        cx.own_budget(|budget, cx| resolve(cur, &now, refused, false, budget, cx))
                    };
                    counted(budget, cx, wound, |d| Some(&d.report))?
                }
                .map_err(|e| named(&done, Some(face), e, budget))?;
                way.later(&mut made, rest);
                if !open {
                    let gone: Vec<FaceId> = next.shut.iter().map(|s| s.face).collect();
                    last = given(&done, &gone, budget)?.or(last);
                    // Told once: the route may have named them itself.
                    for c in &mut made.report.closed {
                        c.faces.retain(|f| !gone.contains(&f.face));
                    }
                    made.report.closed.retain(|c| !c.faces.is_empty());
                    let events = way.events(cur, &next.shut, &left, rest);
                    made.report.closed.extend(events);
                }
                let kept = made
                    .changes
                    .faces
                    .kept_index(|n| self::read(budget, n, stop))?;
                let pieces: Vec<FaceId> = kept.of(face).collect();
                let go = still(cur, &made, &kept, &left, part, budget, stop)?
                    .ok_or_else(|| refuse(&done, Some(face), budget))?;
                done = Some(match done {
                    Some(before) => before.then(made),
                    None => made,
                });
                left = if part < 1.0 { go } else { Vec::new() };
                rest *= 1.0 - part;
                let cur = done.as_ref().map_or(body, |d| &d.body);
                due = carried(&due, &kept, budget, stop)?;
                next = first_held(cur, &left, Some(&due), budget, stop)?;
                due.extend(faces(&next));
                // Where walls that ran into each other took it, or cut it off with a piece that
                // goes whole, it is no more there to meet over.
                let here = |s: &[Shut]| s.iter().any(|s| pieces.contains(&s.face));
                if !pieces.is_empty() && (!open || !here(&next.shut) && !here(&next.whole)) {
                    return Err(refuse(&done, Some(face), budget));
                }
                near = open && here(&next.shut);
                continue;
            }
            let faces: Vec<FaceId> = next.shut.iter().map(|s| s.face).collect();
            let deleted = |cx: &mut Cx<'_>| (by.deleted)(cur, &faces, &moved, cx);
            let cut = counted(budget, cx, deleted, |d| Some(&d.report))?
                .map_err(|e| named(&done, Some(face), e, budget))?;
            near = false;
            (cut, core::mem::take(&mut next.shut))
        } else {
            break;
        };
        cut.report.closed = way.events(cur, &shut, &left, rest);
        let gone: Vec<FaceId> = shut.iter().map(|s| s.face).collect();
        last = given(&done, &gone, budget)?.or(last);
        let kept = cut
            .changes
            .faces
            .kept_index(|n| self::read(budget, n, stop))?;
        left = match (
            still(cur, &cut, &kept, &left, 0.0, budget, stop)?,
            shut.first(),
        ) {
            (Some(go), _) => go,
            (None, Some(s)) => return Err(refuse(&done, Some(s.face), budget)),
            (None, None) => break,
        };
        done = Some(match done {
            Some(before) => before.then(cut),
            None => cut,
        });
        let cur = done.as_ref().map_or(body, |d| &d.body);
        due = carried(&due, &kept, budget, stop)?;
        next = first_held(cur, &left, Some(&due), budget, stop)?;
        due.extend(faces(&next));
    }
    if let Some(face) = next.turns.or_else(|| next.shut.first().map(|s| s.face)) {
        return Err(refuse(&done, Some(face), budget));
    }
    let Some(done) = done else { return Ok(None) };
    if left.is_empty() {
        return Ok(Some(done));
    }
    let mut made = match (by.step)(&done.body, own, &left, budget, cx) {
        Ok(made) => made,
        // What closes on the way has gone, and the move past it is not made: the last says where.
        Err(e) => {
            return Err(match named(&None, None, e, budget) {
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. }) => {
                    closes(last, asks)
                }
                other => other,
            });
        }
    };
    way.later(&mut made, rest);
    Ok(Some(done.then(made)))
}

/// Whether `asks` moves one face alone, a plane among planes.
fn ends_on_planes(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let mut moved = asks.iter().filter(|a| a.1.mm() != 0.0);
    let (Some(&(id, _)), None) = (moved.next(), moved.next()) else {
        return Ok(false);
    };
    let plane = |f: Face<'_>| matches!(f.surface(), Surface::Plane(_));
    let Some(face) = body.face(id).filter(|&f| plane(f)) else {
        return Ok(false);
    };
    for u in face.uses() {
        read(budget, 1, stop)?;
        let mut beside = u.edge().fins().filter_map(|x| body.face(x.face));
        if !beside.all(plane) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// One step of the move, by the offset's own routes: `asks` closes nothing on the way that is read
/// here. Its work is on `budget`.
fn step(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let moved = |cx: &mut Cx<'_>| crate::blends::extended(body, own, asks, Offsetting::Faces, cx);
    let mut made = counted(budget, cx, moved, |g| Some(&g.done.report))??.done;
    // Counted: what follows says its own work alone, and all else this step says.
    made.report = Report {
        work: 0,
        ..made.report
    };
    // As the whole offset ends: a boss whose foot comes past its face's edge stays whole.
    let picked: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
    let whole = |cx: &mut Cx<'_>| scx_local::without_cut_open(body, &picked, made, cx);
    counted(budget, cx, whole, |d| Some(&d.report))?.map_err(OffsetError::of_move)
}

/// The part `k` of each distance of `asks`.
pub(crate) fn share(asks: &[(FaceId, Length)], k: f64) -> Vec<(FaceId, Length)> {
    let part = |&(f, d): &(FaceId, Length)| (f, Length::from_mm(d.mm() * k));
    asks.iter().map(part).collect()
}

/// The whole way the faces go: the farthest any does, and whether all of them go as far, so that
/// how far the move had gone is one length.
#[derive(Clone, Copy)]
struct Way {
    far: f64,
    one: bool,
}

impl Way {
    /// The way of `asks` as far as the flat faces of `body` go: what closes here stands between
    /// those, whatever a ball elsewhere is asked.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn of(
        body: &Brep,
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, OffsetError> {
        let zone = body.resolution().zone().mm();
        let mut flat = Vec::with_capacity(asks.len());
        for &ask in asks {
            if let Some(f) = body.face(ask.0)
                && flat_face(f, zone, budget, stop)?.is_some()
            {
                flat.push(ask);
            }
        }
        let far = farthest(&flat);
        Ok(Self {
            far,
            one: one_distance(&flat, far),
        })
    }

    /// `made`, a step that starts with the part `rest` of the way to go: how far the move had gone
    /// at each closing, counted from its start.
    fn later(self, made: &mut Done<Offset>, rest: f64) {
        let gone = (1.0 - rest) * self.far;
        for c in &mut made.report.closed {
            c.after = c.after.filter(|_| self.one).map(|a| Mm::new(a.mm() + gone));
        }
    }

    /// The closings `shut` of the move of `left` on `body`, with the part `rest` of the way to go,
    /// as the report states them.
    fn events(
        self,
        body: &Brep,
        shut: &[Shut],
        left: &[(FaceId, Length)],
        rest: f64,
    ) -> Vec<Closure> {
        let by: BTreeMap<FaceId, f64> = left.iter().map(|&(f, d)| (f, d.mm())).collect();
        let gone = shut.iter().map(|s| {
            let after = (1.0 - rest + rest * s.at.min(1.0)) * self.far;
            let asked = by.get(&s.face).map(|d| d / rest);
            (used(body, s, &by, asked), after)
        });
        let mut closed = Closure::events(body, gone.collect(), body.resolution().zone().mm());
        if !self.one {
            for c in &mut closed {
                c.after = None;
            }
        }
        closed
    }
}

/// The first of `faces`, of the body `done` made, that comes of one of `body`'s: the first in its
/// order. The changes and the body are read once for all of them, each entry and face charged.
fn first_given(
    body: &Brep,
    done: &Done<Offset>,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, OffsetError> {
    let kept = done.changes.faces.kept_index(|n| read(budget, n, stop))?;
    let mut from: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for f in body.faces().map(Face::id) {
        read(budget, 1, stop)?;
        for g in kept.of(f) {
            read(budget, 1, stop)?;
            from.entry(g).or_insert(f);
        }
    }
    read(budget, faces.len(), stop)?;
    Ok(faces.iter().find_map(|f| from.get(f).copied()))
}

/// What came of the faces `of`, by the index `kept` of a step's changes; each is charged.
fn carried(
    of: &BTreeSet<FaceId>,
    kept: &KeptIndex<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut on = BTreeSet::new();
    for &f in of {
        read(budget, 1, stop)?;
        on.extend(kept.of(f));
    }
    Ok(on)
}

/// Where the faces of `left` are in `made`, a step that moved them by the part `went` of that from
/// `body`, and how far each still has to go: `None` where one is joined with a face that goes on
/// otherwise, as the rest of the move cannot part them, or where a face stands on its plane that
/// the step does not name as made of it. `kept` is the index of its changes; each face is charged,
/// with all that came of it and all that it is made of.
pub(crate) fn still(
    body: &Brep,
    made: &Done<Offset>,
    kept: &KeptIndex<FaceId>,
    left: &[(FaceId, Length)],
    went: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(FaceId, Length)>>, OffsetError> {
    let faces = &made.changes.faces;
    let zone = body.resolution().zone().mm();
    let mut lost = Vec::new();
    for &(f, d) in left {
        read(budget, 1, stop)?;
        if kept.of(f).next().is_none()
            && let Some(face) = body.face(f)
            && let Some((o, n)) = flat_face(face, zone, budget, stop)?
        {
            lost.push((n, o.to_vec().dot(n) + d.mm() * went));
        }
    }
    if !lost.is_empty() && stands_unnamed(body, made, kept, &lost, budget, stop)? {
        return Ok(None);
    }
    let left = share(left, 1.0 - went);
    let by: BTreeMap<FaceId, Length> = left.iter().copied().collect();
    let mut on: BTreeMap<FaceId, Length> = BTreeMap::new();
    for (f, d) in left {
        read(budget, 1, stop)?;
        for g in kept.of(f) {
            read(budget, 1, stop)?;
            if on.insert(g, d).is_some_and(|e| e != d) {
                return Ok(None);
            }
        }
    }
    // A face joined of others goes on only where all of those do.
    for m in &faces.merged {
        read(budget, 1 + m.absorbed.len(), stop)?;
        let mut of = m.absorbed.iter().chain([&m.survivor]);
        if on.contains_key(&m.survivor) && !of.all(|f| by.contains_key(f)) {
            return Ok(None);
        }
    }
    for g in on.keys() {
        let origins = faces.origins(*g).map_or(&[][..], |o| o.as_slice());
        read(budget, 1 + origins.len(), stop)?;
        let goes = |o: &Origin| !matches!(o, Origin::Face(f) if !by.contains_key(f));
        if !origins.iter().all(goes) {
            return Ok(None);
        }
    }
    Ok(Some(on.into_iter().collect()))
}

/// Whether a face of `made` that is none of the faces of `body` lies on one of `planes`, each its
/// outward normal and height along it.
fn stands_unnamed(
    body: &Brep,
    made: &Done<Offset>,
    kept: &KeptIndex<FaceId>,
    planes: &[(Vec3, f64)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let zone = body.resolution().zone().mm();
    let mut named: BTreeSet<FaceId> = BTreeSet::new();
    for f in body.faces() {
        read(budget, 1, stop)?;
        for g in kept.of(f.id()) {
            read(budget, 1, stop)?;
            named.insert(g);
        }
    }
    for f in made.body.faces().filter(|f| !named.contains(&f.id())) {
        read(budget, 1 + planes.len(), stop)?;
        let Some((o, m)) = flat_face(f, zone, budget, stop)? else {
            continue;
        };
        let on = |&(n, h): &(Vec3, f64)| {
            n.dot(m) > 0.0
                && n.cross(m).length() <= scx_local::TANGENT_ANGLE
                && (o.to_vec().dot(n) - h).abs() <= zone
        };
        if planes.iter().any(on) {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
pub(crate) mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use core::f64::consts::TAU;
    use core::sync::atomic::{AtomicU32, AtomicU64, Ordering};

    use scx_bodyq::{BodyqDefect, BodyqError, BodyqRefusal};
    use scx_boolean::BooleanError;
    use scx_brep::op::{NoTrace, PlainCx, Proofs, Scratch, Settings};
    use scx_brep::{Document, UseGeom};
    use scx_curve::Curve2;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::ParamAxis;
    use scx_planar::{Region, Segment};

    use super::*;

    /// The section `pts` extruded 11 along z.
    fn prism(pts: &[Point2]) -> Brep {
        let next = pts.iter().cycle().skip(1);
        let sides = pts.iter().zip(next).map(|(&a, &b)| Segment::line(a, b));
        let doc = Document::default();
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(11.0));
        let mut cx = PlainCx::new();
        let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc));
        made.unwrap().body
    }

    /// The step whose riser two moved planes close (`tests/closes_between_moved.rs`), its tread and
    /// its riser.
    fn step_part() -> (Brep, FaceId, FaceId) {
        let pts = [
            (0.0, 0.0),
            (21.0, 0.0),
            (21.0, 5.0),
            (15.0, 5.0),
            (15.0, 8.0),
            (13.0, 9.0),
            (0.0, 9.0),
        ];
        let b = prism(&pts.map(|(x, y)| Point2::new(x, y)));
        let on = |n: Vec3, h: f64| {
            let is = |f: &Face<'_>| {
                let (o, m) = scx_local::flat_face(*f, 1e-6).unwrap();
                (m - n).length() < 1e-9 && (o.to_vec().dot(n) - h).abs() < 1e-9
            };
            b.faces().find(is).unwrap().id()
        };
        let (tread, riser) = (on(Vec3::Y, 5.0), on(Vec3::X, 15.0));
        (b, tread, riser)
    }

    /// Every side of a regular prism moved in to its axis closes with every other at one place: one
    /// group, read once, so that the reading grows as the sides do.
    #[test]
    fn a_prism_closing_on_its_axis_is_read_in_proportion_to_its_sides() {
        let stop = Stop::new();
        let work = [16_u32, 64].map(|n| {
            let at = |k: u32| TAU * f64::from(k) / f64::from(n);
            let ring = (0..n).map(|k| {
                let (s, c) = scx_num::fmath::sin_cos(at(k));
                Point2::new(10.0 * c, 10.0 * s)
            });
            let b = prism(&ring.collect::<Vec<_>>());
            let to_axis = Length::from_mm(-10.0 * scx_num::fmath::cos(0.5 * at(1)));
            let side = |f: &Face<'_>| scx_local::flat_face(*f, 1e-6).unwrap().1.z.abs() < 0.5;
            let asks: Vec<_> = b.faces().filter(side).map(|f| (f.id(), to_axis)).collect();
            let mut budget = Budget::unlimited();
            let made = first(&b, &asks, &mut budget, &stop).unwrap();
            assert_eq!((made.shut.len(), made.whole.len()), (0, asks.len()));
            let short = first(&b, &asks, &mut Budget::new(budget.used() - 1), &stop);
            assert_eq!(short.unwrap_err(), OffsetError::Exhausted);
            budget.used()
        });
        // Four edges a side to find what is near, four to read it and four for its corners; at the
        // ends one each. Each face itself, and at two corners a side three edges each. Then a side
        // itself for the slits, and in the group itself and two neighbours, each told from both.
        // They may close a rounding past the end: two corners a side, once, for what is left there.
        assert_eq!(work, [16 * 29 + 2, 64 * 29 + 2]);
        stop.set();
        let (b, tread, riser) = step_part();
        let asks = [tread, riser].map(|f| (f, Length::from_mm(2.4)));
        let stopped = first(&b, &asks, &mut Budget::unlimited(), &stop);
        assert_eq!(stopped.unwrap_err(), OffsetError::Stopped);
    }

    /// The first closings of a move, as [`ends_when_asked`] reads them.
    fn paid_and_heard(b: &Brep, asks: &[(FaceId, Length)], most: usize) -> (Closings, u64) {
        ends_when_asked(|budget, stop| first(b, asks, budget, stop), most)
    }

    /// `n` ribs left exactly the resolution wide by one call: the asks and the corners are read once, and each
    /// rib by itself, all of it charged before it is read and heard by a stop.
    #[test]
    fn many_ridges_are_read_in_proportion_to_their_number() {
        let read_all = |n: u32| {
            let mut pts = vec![(0.0, 0.0), (4.0 * f64::from(n), 0.0)];
            for x in (0..n).rev().map(|i| 4.0 * f64::from(i)) {
                pts.extend([
                    (x + 2.0, 5.0),
                    (x + 2.0, 6.0),
                    (x + 1.0, 6.0),
                    (x + 1.0, 5.0),
                ]);
            }
            pts.insert(2, (4.0 * f64::from(n), 5.0));
            pts.push((0.0, 5.0));
            let pts: Vec<_> = pts.into_iter().map(|(x, y)| Point2::new(x, y)).collect();
            let b = prism(&pts);
            let zone = b.resolution().zone().mm();
            let flank = |f: &Face<'_>| {
                let (o, m) = scx_local::flat_face(*f, 1e-6).unwrap();
                let inside = o.x > 0.5 && o.x < 4.0 * f64::from(n) - 0.5;
                (m.x.abs() > 0.5 && inside).then(|| (f.id(), Length::from_mm(-0.5 * (1.0 - zone))))
            };
            let asks: Vec<_> = b.faces().filter_map(|f| flank(&f)).collect();
            assert_eq!(asks.len(), 2 * n as usize);
            let pairs = first(&b, &asks, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .ridges;
            assert_eq!(pairs.len(), n as usize);
            let of = |budget: &mut Budget, stop: &Stop| ridges(&b, &pairs, &asks, budget, stop);
            let (found, work) = ends_when_asked(of, b.vertices().len());
            assert!(!found.thin && found.parts.len() == asks.len());
            work
        };
        // A rib: two asks, two planes, four edges on each of two flanks and eight corners. The bar: eight corners.
        assert_eq!([4, 32].map(read_all), [4 * 20 + 8, 32 * 20 + 8]);
    }

    /// The rim of a disc has one corner: what lies across from it is read from the edge's box.
    #[test]
    fn how_far_a_flat_face_reaches_is_read_from_its_edges() {
        let doc = Document::default();
        let [r, h] = [3.0, 1.0].map(Length::from_mm);
        let made = scx_make::cylinder(&Frame::WORLD, r, h, &mut PlainCx::new().cx(&doc));
        let b = made.unwrap().body;
        let caps = b
            .faces()
            .filter(|f| scx_local::flat_face(*f, 1e-6).is_some());
        let caps: Vec<_> = caps.map(Face::id).collect();
        let &[low, high] = caps.as_slice() else {
            panic!("{caps:?}")
        };
        let corner = b.face(low).unwrap().uses().next().unwrap().start().point();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let reach = reach_of(&b, [low, high], corner, &mut budget, &stop).unwrap();
        assert!(reach.unwrap() >= 6.0, "{reach:?}");
    }

    /// What `f` gives and its work: at every grant short of that a spent budget, no more than one charge,
    /// `most`, over it; and a stop set later and later is heard while it runs.
    fn ends_when_asked<T: core::fmt::Debug>(
        f: impl Fn(&mut Budget, &Stop) -> Result<T, OffsetError> + Sync,
        most: usize,
    ) -> (T, u64) {
        let mut all = Budget::unlimited();
        let made = f(&mut all, &Stop::new()).unwrap();
        let work = all.used();
        for limit in 0..work {
            let mut short = Budget::new(limit);
            let e = f(&mut short, &Stop::new());
            assert_eq!(e.unwrap_err(), OffsetError::Exhausted, "{limit} of {work}");
            assert!(short.used() <= limit + most as u64, "{limit} of {work}");
        }
        // set by another thread while it is asked again and again: whenever that thread gets its turn,
        // it falls inside one nearly always
        let heard = (0..20_000_u32).any(|i| {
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
                    let mut budget = Budget::unlimited();
                    let got = f(&mut budget, &stop);
                    if got.is_err() {
                        assert!(tell.is_none(), "failed with no stop set");
                        break (got, budget.used());
                    }
                    assert!(!late, "a stop set before the answer was not heard");
                    if let Some(tell) = tell.take() {
                        tell.send(()).unwrap();
                    }
                }
            });
            matches!(got, Err(OffsetError::Stopped)) && spent > work / 8 && spent < work
        });
        assert!(heard, "no stop was heard while {work} were read");
        (made, work)
    }

    /// A bar with `teeth` slots across it, each with a bevel 0.25 wide in one corner, and `more` corners along
    /// its under side; and the walls beside the bevels, moved out until `left` of a bevel's leg is left.
    fn slotted(teeth: u32, more: u32, left: f64) -> (Brep, Vec<(FaceId, Length)>) {
        let long = 10.0 * f64::from(teeth);
        let slot = |k: u32| {
            let x = 10.0 * f64::from(k);
            [
                (x, 5.0),
                (x, 0.25),
                (x + 0.25, 0.0),
                (x + 5.0, 0.0),
                (x + 5.0, 5.0),
            ]
        };
        let under = (0..=more + 1).map(|i| {
            let t = f64::from(i) / f64::from(more + 1);
            (long + 1.0 - (long + 2.0) * t, -5.0 - 20.0 * t * (1.0 - t))
        });
        let ends = [(long + 1.0, 5.0)]
            .into_iter()
            .chain(under)
            .chain([(-1.0, 5.0)]);
        // Against the clock from the under side's left.
        let mut pts: Vec<Point2> = (0..teeth)
            .flat_map(slot)
            .chain(ends)
            .map(|(x, y)| Point2::new(x, y))
            .collect();
        pts.reverse();
        let b = prism(&pts);
        let wall = |f: &Face<'_>| {
            let (o, m) = scx_local::flat_face(*f, 1e-6).unwrap();
            m.x > 0.9 && o.x < long + 0.5
        };
        let by = Length::from_mm(0.25 - left);
        let asks = b.faces().filter(wall).map(|f| (f.id(), by)).collect();
        (b, asks)
    }

    /// Many bevels closing within a rounding of the end, or left a little wider than the resolution there:
    /// how far the body reaches is read once for all of them, charged and polled, and beside it each bevel costs the
    /// same whatever else the body has.
    #[test]
    fn what_is_left_of_many_faces_is_told_by_one_reading_of_the_corners() {
        let work = |teeth: u32, more: u32, left: f64| {
            let (b, asks) = slotted(teeth, more, left);
            assert_eq!(asks.len(), teeth as usize);
            let mut budget = Budget::unlimited();
            let made = first(&b, &asks, &mut budget, &Stop::new()).unwrap();
            // Legs of 5e-6 leave a bevel 7e-6 wide; at 1e-5 of way, and 1.4e-5 of width, it stays.
            let closed = if left < 7e-6 { asks.len() } else { 0 };
            assert_eq!(made.shut.len(), closed, "{teeth} {more} {left}");
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            assert!(crate::lens::empty(&b, &asks, &mut cx).unwrap().is_none());
            (budget.used(), cx.scratch.unreported(), b.vertices().len())
        };
        for left in [5e-6, 1e-5] {
            let more = [4, 32].map(|teeth| {
                let (few, many) = (work(teeth, 1, left), work(teeth, 401, left));
                let each = [few.1 - few.2 as u64, many.1 - many.2 as u64];
                assert_eq!(each[0], each[1]);
                (many.0 - few.0, each[0] / u64::from(teeth))
            });
            assert_eq!(more[0], more[1]);
            assert!(more[0].1 < 100, "{more:?}");
        }
        let (b, asks) = slotted(6, 200, 5e-6);
        let corners = b.vertices().len();
        paid_and_heard(&b, &asks, corners);
    }

    /// The bar of [`slotted`] with its walls moved out by the direct edit until each bevel is left exactly at the
    /// resolution: the move, the bevels, and what is made.
    fn asked(
        teeth: u32,
        more: u32,
    ) -> (Vec<(FaceId, Length)>, Vec<FaceId>, Done<scx_local::Moved>) {
        let (b, asks) = slotted(teeth, more, 1e-5);
        let hairs = first(&b, &asks, &mut Budget::unlimited(), &Stop::new());
        let hairs = hairs.unwrap().hairs;
        assert_eq!(hairs.len(), teeth as usize);
        let walls: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
        let by = scx_local::Motion::Offset(asks[0].1);
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let made = crate::direct::move_faces(&b, &walls, by, &mut plain.cx(&doc)).unwrap();
        assert!(hairs.iter().all(|&f| made.changes.faces.kept(f).len() == 1));
        (asks, hairs, made)
    }

    /// Many bevels left exactly at the resolution by the way they still had to go, by the direct edit: the pairs
    /// round all of them are found and asked once. For each bevel and each unrelated face the work grows by the same,
    /// it ends at each grant short of it, and hears a stop.
    #[test]
    fn many_faces_left_a_hair_wide_are_checked_together() {
        let stand =
            |(asks, hairs, made): &(Vec<_>, Vec<_>, _), budget: &mut Budget, stop: &Stop| {
                let (doc, mut scratch) = (Document::default(), Scratch::new());
                let settings = Settings::new();
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                crate::direct::hairs_stand(hairs, asks, made, budget, cx)
            };
        let work = |teeth, more| {
            let mut budget = Budget::unlimited();
            stand(&asked(teeth, more), &mut budget, &Stop::new()).unwrap();
            budget.used()
        };
        // With the faces beside each the same, an unrelated face adds its box once and one look for each bevel.
        let grows = [4, 8].map(|teeth| work(teeth, 201) - work(teeth, 101));
        assert!(grows[1] < 2 * grows[0], "{grows:?}");
        let some = asked(4, 20);
        ends_when_asked(|budget, stop| stand(&some, budget, stop), 1 << 12);
        // An end of what is made on a dense net, which every bevel's corners lie on, is read once.
        let (asks, hairs, mut made) = some;
        let held = |made: &Done<_>, budget: &mut Budget, stop: &Stop| {
            hairs_held(&hairs, &asks, made, budget, stop).map(|of| of.len())
        };
        let mut plain = Budget::unlimited();
        assert_eq!(held(&made, &mut plain, &Stop::new()), Ok(4));
        let (on_net, end) = dense_end(&made.body);
        made.body = on_net;
        let once = Told::of(made.body.face(end).unwrap()).hair();
        let most = once as usize;
        let (left, work) = ends_when_asked(|budget, stop| held(&made, budget, stop), most);
        assert_eq!((left, work), (4, plain.used() + once));
    }

    /// Many faces gone from one body that stays whole: its faces are gone over once for all of them, paid and heard.
    #[test]
    fn a_body_left_whole_is_gone_over_once_for_all_that_closed() {
        let made = |teeth: u32| {
            let (b, walls) = slotted(teeth, 1, 5e-6);
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let join = crate::Join::Extend;
            // (the bevels are closed in their planes)
            let way = scx_local::MovedChamfers::KeepPlane;
            let cx = &mut plain.cx(&doc);
            let done = crate::offset_faces_with(&b, &walls, join, way, cx).unwrap();
            let gone = |f: &FaceId| done.changes.faces.kept(*f).is_empty();
            let gone: Vec<FaceId> = b.faces().map(Face::id).filter(gone).collect();
            assert_eq!(gone.len(), teeth as usize);
            let asks: Vec<_> = gone
                .into_iter()
                .map(|f| (f, Length::from_mm(-1.0)))
                .collect();
            (b, asks, done)
        };
        let apart =
            |(b, asks, done): &(Brep, Vec<_>, Done<_>), budget: &mut Budget, stop: &Stop| {
                let kept = done.changes.faces.kept_index(|n| read(budget, n, stop))?;
                came_apart(b, asks, (done, &kept), budget, stop).map(|a| a.len())
            };
        let work = [8, 16, 32].map(|teeth| {
            let mut budget = Budget::unlimited();
            assert_eq!(apart(&made(teeth), &mut budget, &Stop::new()), Ok(0));
            budget.used()
        });
        assert_eq!(work[2] - work[1], 2 * (work[1] - work[0]), "{work:?}");
        let some = made(32);
        ends_when_asked(|budget, stop| apart(&some, budget, stop), 32);
    }

    /// `b` with the end that has the most sides on a dense flat net, and that end.
    fn dense_end(b: &Brep) -> (Brep, FaceId) {
        let end = b.faces().max_by_key(|f| f.uses().count()).unwrap();
        let mut net = end.surface().to_nurbs(&end.uv_box().unwrap()).unwrap();
        let (us, vs) = (net.domain().x_interval(), net.domain().y_interval());
        for (axis, span) in [(ParamAxis::U, us), (ParamAxis::V, vs)] {
            for i in 1..40 {
                let at = span.min() + span.length() * f64::from(i) / 40.0;
                net = net.insert_knot(axis, at, 1).unwrap();
            }
        }
        let (points, doc) = (net.points().points().len(), Document::default());
        assert!(points > 1600);
        let mut d = b.edit();
        d.face_mut(end.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
        let (mut free, stop) = (Budget::unlimited(), Stop::new());
        d.write_pcurves_fitting(end.id(), &doc, Proofs::Prove, &mut free, &stop)
            .unwrap();
        let on_net = d.finish(&doc).unwrap().0;
        (on_net, end.id())
    }

    /// What reading the plane of a face on a net takes, each part counted by itself.
    #[derive(Debug, Clone, Copy)]
    pub(crate) struct Told {
        /// Its sides and the stored points of their pcurves.
        pub(crate) outline: u64,
        /// The enclosures that find the box of its trim.
        pub(crate) parts: u64,
        /// What tells whether it runs on past the net.
        pub(crate) reach: u64,
        poles: u64,
    }

    impl Told {
        pub(crate) fn of(f: Face<'_>) -> Self {
            let Surface::Nurbs(net) = f.surface() else {
                panic!("no net")
            };
            let (mut parts, mut reach) = (0, 0);
            let Ok(_) = f.uv_box_by(|n| {
                parts += n;
                Ok::<_, core::convert::Infallible>(())
            });
            let Ok(_) = f.uv_reach_by(|n| {
                reach += n;
                Ok::<_, core::convert::Infallible>(())
            });
            Self {
                outline: f.uses().map(|u| 1 + u.geom().stored_points()).sum(),
                parts,
                reach,
                poles: net.points().points().len() as u64,
            }
        }

        /// By [`flat_face`].
        fn walk(&self) -> u64 {
            self.outline + self.parts + self.poles
        }

        /// By [`outward_flat`].
        pub(crate) fn hair(&self) -> u64 {
            self.walk() + self.reach
        }
    }

    /// `b`, every face on a net, with the pcurve of the first of the four sides of its wall `id` a spline of `n` points
    /// on the same line; the net is 2 by 2. No plane is left, whose check would read the boxes.
    pub(crate) fn long_trim(b: &Brep, id: FaceId, n: u32) -> Brep {
        let wall = b.face(id).unwrap();
        let Surface::Nurbs(net) = wall.surface() else {
            panic!("no net")
        };
        assert_eq!((wall.uses().count(), net.points().points().len()), (4, 4));
        let doc = Document::default();
        let mut d = b.edit();
        let geom = &mut d.face_mut(id).unwrap().loops[0].uses[0].geom;
        let UseGeom::Pcurve { curve, interval } = geom else {
            panic!("a side is no point")
        };
        let (from, to) = (interval.min(), interval.max());
        let at = |k: u32| {
            if k + 1 == n {
                to
            } else {
                from + (to - from) * f64::from(k) / f64::from(n - 1)
            }
        };
        let stops: Vec<f64> = (0..n).map(at).collect();
        let points = stops.iter().map(|&t| curve.point(t)).map(|p| [p.x, p.y]);
        let points = points.collect();
        let knots = [&[from], &stops[..], &[to]].concat();
        let knots = KnotVector::new(1, knots).unwrap();
        let spline = NurbsCurve::new(knots, points, None).unwrap();
        *curve = Curve2::Nurbs(std::sync::Arc::new(spline));
        d.finish(&doc).unwrap().0
    }

    /// `f` on the body `on` makes, whose face `id` has a long trim: every grant that ends before the box of the trim is
    /// found is a spent budget and leaves it unread, and so does a stop set. All of it costs `whole`, on a box that
    /// is read already too.
    fn long_trim_is_paid<T>(
        on: impl Fn() -> (Brep, FaceId),
        mut f: impl FnMut(&Brep, &mut Budget, &Stop) -> Result<T, OffsetError>,
        whole: u64,
    ) {
        let set = Stop::new();
        set.set();
        let free = Stop::new();
        let (b, id) = on();
        let told = Told::of(b.face(id).unwrap());
        let found = told.outline + told.parts;
        let short = (0..12).map(|k| told.outline * k / 12);
        let within = (0..24).map(|k| told.outline + told.parts * k / 24);
        let ends = short.chain(within).chain([found - 1]);
        let ends = ends.map(|grant| (grant, &free, OffsetError::Exhausted));
        for (grant, stop, ends) in ends.chain([(whole, &set, OffsetError::Stopped)]) {
            let (b, id) = on();
            let read = || b.face(id).unwrap().uv_box_is_read();
            assert!(!read(), "read before it is asked for");
            let mut budget = Budget::new(grant);
            let e = f(&b, &mut budget, stop).map(|_| ()).unwrap_err();
            assert_eq!(e, ends, "{grant} of {whole}");
            assert!(!read() && budget.used() <= grant + 1, "{grant} of {whole}");
        }
        let (b, id) = on();
        for warm in [false, true] {
            assert_eq!(b.face(id).unwrap().uv_box_is_read(), warm);
            let mut budget = Budget::new(whole);
            assert!(f(&b, &mut budget, &free).is_ok(), "{warm}");
            assert_eq!(budget.used(), whole, "{warm}");
            assert!(f(&b, &mut Budget::new(whole - 1), &free).is_err());
        }
    }

    /// The wall beside a bevel on a net of 2 by 2 whose trim has 4,000 points, which no count of the net's own shows: by
    /// the walk that looks for what closes, and by the look at the corners of a bevel left a hair wide. Several
    /// corners lie on it, and it is paid once: its points, and beside them what finding its box takes.
    #[test]
    fn a_long_trim_is_paid_before_it_is_read() {
        let nets = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        let told = |b: &Brep, f: FaceId| Told::of(b.face(f).unwrap());
        let (b, asks) = slotted(2, 1, 5e-6);
        let (b, wall) = (nets(&b), asks[0].0);
        let walk = |b: &Brep, budget: &mut Budget, stop: &Stop| first(b, &asks, budget, stop);
        let mut plain = Budget::unlimited();
        walk(&b, &mut plain, &Stop::new()).unwrap();
        let on = || (long_trim(&b, wall, 4000), wall);
        let (few, many) = (told(&b, wall), told(&on().0, wall));
        assert!(many.outline - few.outline >= 3998, "{few:?} {many:?}");
        assert!(many.parts > few.parts + 100, "{few:?} {many:?}");
        long_trim_is_paid(on, walk, plain.used() - few.walk() + many.walk());

        let (asks, hairs, mut made) = asked(2, 1);
        assert_eq!(made.changes.faces.kept(asks[0].0), [wall]);
        let b = nets(&made.body);
        let on = || (long_trim(&b, wall, 4000), wall);
        let (few, many) = (told(&b, wall), told(&on().0, wall));
        let mut held = |b: &Brep, budget: &mut Budget, stop: &Stop| {
            made.body = b.clone();
            hairs_held(&hairs, &asks, &made, budget, stop)
        };
        let mut plain = Budget::unlimited();
        held(&b, &mut plain, &Stop::new()).unwrap();
        long_trim_is_paid(on, held, plain.used() - few.hair() + many.hair());
    }

    /// A post, every face on a net, its top on one of 2 by 2 that reaches as far again past it all round. Its rim is
    /// four sides, quarter circles where it is `round` and straight where not.
    fn post(round: bool) -> (Brep, FaceId) {
        let at = |k: usize| {
            let (x, y) = [(3.0, 0.0), (0.0, 3.0), (-3.0, 0.0), (0.0, -3.0)][k % 4];
            Point2::new(x, y)
        };
        let side = |k| {
            if round {
                let sense = scx_num::frame::Sense::Forward;
                Segment::arc(Point2::new(0.0, 0.0), at(k), at(k + 1), sense)
            } else {
                Segment::line(at(k), at(k + 1))
            }
        };
        let doc = Document::default();
        let region = Region::new((0..4).map(side).collect(), vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let mut cx = PlainCx::new();
        let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc)).unwrap();
        let b = scx_bodyq::nurbs_twin(&made.body, &[]).unwrap().body;
        let top = |f: &Face<'_>| f.uses().all(|u| u.start().point().z > 0.9);
        let top = b.faces().find(top).unwrap().id();
        let Surface::Nurbs(net) = b.face(top).unwrap().surface() else {
            panic!("no net")
        };
        assert_eq!(net.points().points().len(), 4);
        let pole = |i, j| Vec3::from_array(*net.points().get(i, j).unwrap());
        let (o, u, v) = (pole(0, 0), pole(1, 0) - pole(0, 0), pole(0, 1) - pole(0, 0));
        let far = [(-1.0, -1.0), (-1.0, 2.0), (2.0, -1.0), (2.0, 2.0)];
        let poles = far.map(|(s, t)| o + u * s + v * t).map(|p| [p.x, p.y, p.z]);
        let knots = |d: scx_num::extent1d::Extent1d| {
            let (a, b) = (d.min() - d.length(), d.max() + d.length());
            KnotVector::new(1, vec![a, a, b, b]).unwrap()
        };
        let (us, vs) = (net.domain().x_interval(), net.domain().y_interval());
        let poles = scx_nurbs_surface::Net::new(2, 2, poles.to_vec()).unwrap();
        let wide = scx_nurbs_surface::NurbsSurface::new(knots(us), knots(vs), poles, None).unwrap();
        let mut d = b.into_draft();
        d.face_mut(top).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(wide));
        (d.finish(&doc).unwrap().0, top)
    }

    /// Four quarter circles well inside a net of four points store next to nothing, and finding their box takes 16
    /// enclosures before its area is looked at; four straight sides take none. Both ways of reading the plane end
    /// at the first part that is not paid, within the area's refinement and at the last unit, with nothing kept
    /// of the box or of the plane, and cost the same whether the box was read before or not.
    #[test]
    fn the_box_of_a_round_trim_is_paid_part_by_part() {
        type Reads<'a> =
            &'a dyn Fn(&Brep, FaceId, &mut Budget, &Stop) -> Result<Option<Vec3>, OffsetError>;
        let walk = |b: &Brep, id: FaceId, budget: &mut Budget, stop: &Stop| {
            let asks = BTreeMap::new();
            let mut goes = Goes::new(b, &asks);
            let got = goes.read_plane(b.face(id).unwrap(), budget, stop);
            assert_eq!(goes.planes.is_empty(), got.is_err());
            got.map(|()| goes.plane(id))
        };
        let hair = |b: &Brep, id: FaceId, budget: &mut Budget, stop: &Stop| {
            Ok(outward_flat(b.face(id).unwrap(), budget, stop)?.map(|p| p.1))
        };
        let reads: [Reads<'_>; 2] = [&walk, &hair];
        let (free, set) = (Stop::new(), Stop::new());
        set.set();
        for round in [true, false] {
            let (b, id) = post(round);
            let told = Told::of(b.face(id).unwrap());
            assert_eq!((told.reach, told.poles), (0, 4), "{told:?}");
            assert_eq!(told.parts > 17, round, "{told:?}");
            assert_eq!(told.parts == 0, !round, "{told:?}");
            let whole = told.outline + told.parts + told.poles;
            for read in reads {
                let past = [0, 16, (16 + told.parts) / 2, told.parts.max(1) - 1];
                for grant in past.into_iter().filter(|_| round) {
                    let (b, id) = post(round);
                    let mut budget = Budget::new(told.outline + grant);
                    let got = read(&b, id, &mut budget, &free);
                    assert_eq!(got, Err(OffsetError::Exhausted), "{grant} of {told:?}");
                    assert_eq!(budget.used(), told.outline + grant + 1);
                    assert!(!b.face(id).unwrap().uv_box_is_read(), "{grant}");
                }
                let (b, id) = post(round);
                let got = read(&b, id, &mut Budget::unlimited(), &set);
                assert_eq!(got, Err(OffsetError::Stopped));
                for warm in [false, true] {
                    assert_eq!(b.face(id).unwrap().uv_box_is_read(), warm);
                    let mut budget = Budget::new(whole);
                    let n = read(&b, id, &mut budget, &free).unwrap().unwrap();
                    assert!((n - Vec3::Z).length() < 1e-9, "{n:?}");
                    assert_eq!(budget.used(), whole, "{round} {warm} {told:?}");
                    let short = read(&b, id, &mut Budget::new(whole - 1), &free);
                    assert_eq!(short, Err(OffsetError::Exhausted));
                }
            }
        }
    }

    /// The end of such a bar on a dense flat net, which every corner of the moved walls and the bevels lies on:
    /// it is read once, its points and its trims charged.
    #[test]
    fn a_net_at_many_corners_is_read_once_and_charged() {
        let (b, asks) = slotted(6, 1, 5e-6);
        let mut plain = Budget::unlimited();
        let made = first(&b, &asks, &mut plain, &Stop::new()).unwrap();
        let (on_net, end) = dense_end(&b);
        let once = Told::of(on_net.face(end).unwrap()).walk() as usize;
        let (found, work) = paid_and_heard(&on_net, &asks, once);
        assert_eq!(found.shut.len(), made.shut.len());
        assert_eq!(work, plain.used() + once as u64);
    }

    /// The corner bevel of a block, `zones` from closing, both walls moved in past that: how many faces the
    /// walk takes out for it, and what is left.
    fn passed(zones: f64) -> (u32, Brep) {
        let leg = 2e-5 * zones;
        let pts = [
            (0.0, 0.0),
            (20.0, 0.0),
            (20.0, 20.0 - leg),
            (20.0 - leg, 20.0),
            (0.0, 20.0),
        ];
        let b = prism(&pts.map(|(x, y)| Point2::new(x, y)));
        let wall = |f: &Face<'_>| {
            let (_, m) = scx_local::flat_face(*f, 1e-6).unwrap();
            m.x > 0.9 || m.y > 0.9
        };
        let asks = b
            .faces()
            .filter(wall)
            .map(|f| (f.id(), Length::from_mm(-0.5)));
        let asks: Vec<_> = asks.collect();
        let taken = AtomicU32::new(0);
        let by = Makes {
            without: &crate::by_shell::without_lumps,
            deleted: &|b: &Brep, faces: &[FaceId], moved: &[FaceId], cx: &mut Cx<'_>| {
                taken.fetch_add(1, Ordering::Relaxed);
                crate::passes::deleted(b, faces, moved, cx)
            },
            step: &step,
        };
        let (doc, mut plain) = (Document::default(), PlainCx::new());
        let mut budget = Budget::unlimited();
        let own = OwnSurfaces::default();
        let made = staged_by(
            &by,
            &b,
            &own,
            &asks,
            &mut Vec::new(),
            &mut budget,
            &mut plain.cx(&doc),
        );
        let body = made.unwrap().unwrap().body;
        (taken.into_inner(), body)
    }

    /// Which way the walk makes a closing near by is told from how near it is before anything is made: up to
    /// 4 zones on the walls cut the bevel off, and past that it is taken out first.
    #[test]
    fn how_near_a_closing_is_tells_how_it_is_made() {
        for (zones, taken) in [
            (1.0, 0),
            (2.0, 0),
            (3.9, 0),
            (4.1, 1),
            (12.5, 1),
            (100.0, 1),
        ] {
            let (n, body) = passed(zones);
            assert_eq!((n, body.faces().len()), (taken, 6), "{zones}");
        }
    }

    /// The end of a prism of many sides moved out: beside it is every side, and none closes. All that is
    /// read to find that out is charged before it is read.
    #[test]
    fn a_walk_that_finds_nothing_is_charged_and_polled() {
        let n = 200_u32;
        let ring = (0..n).map(|k| {
            let (s, c) = scx_num::fmath::sin_cos(TAU * f64::from(k) / f64::from(n));
            Point2::new(10.0 * c, 10.0 * s)
        });
        let b = prism(&ring.collect::<Vec<_>>());
        let end = |f: &Face<'_>| f.uses().count() == n as usize;
        let ask = (b.faces().find(end).unwrap().id(), Length::from_mm(1.0));
        let (made, work) = paid_and_heard(&b, &[ask], n as usize);
        assert!(made.shut.is_empty() && made.whole.is_empty() && made.turns.is_none());
        // The end's edges, twice, its corners' three, and each side with its four and two corners more.
        assert!(work > u64::from(13 * n), "{work}");
    }

    /// Many slots through a plate, 2 wide and at the one end a hair more, one long wall of each moved over to
    /// the other: the two ends of a slot close at one place, the walls lie a hair off parallel, and
    /// all four are a slit.
    #[test]
    fn many_slits_are_charged_and_polled_and_read_once_each() {
        let work = [8_u32, 32].map(|n| {
            let doc = Document::default();
            let ring = |at: [(f64, f64); 4]| {
                let at = at.map(|(x, y)| Point2::new(x, y));
                let next = at.iter().cycle().skip(1);
                let sides = at.iter().zip(next).map(|(&a, &b)| Segment::line(a, b));
                sides.collect::<Vec<_>>()
            };
            let hair = 4e-6;
            let holes = (0..n).map(|k| {
                let x = 1.0 + 4.0 * f64::from(k);
                ring([(x, 1.0), (x, 9.0), (x + 2.0 + hair, 9.0), (x + 2.0, 1.0)])
            });
            let long = 4.0 * f64::from(n);
            let plate = ring([(0.0, 0.0), (long, 0.0), (long, 10.0), (0.0, 10.0)]);
            let region = Region::new(plate, holes.collect(), doc.resolution()).unwrap();
            let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(3.0));
            let made =
                scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc));
            let b = made.unwrap().body;
            let left = |f: &Face<'_>| {
                let (o, m) = scx_local::flat_face(*f, 1e-6).unwrap();
                m.x > 0.5 && o.x < long - 0.5
            };
            let asks: Vec<_> = (b.faces().filter(left))
                .map(|f| (f.id(), Length::from_mm(2.0 + hair)))
                .collect();
            assert_eq!(asks.len(), n as usize);
            // The largest charge: every corner once, for what may be left at the end.
            let most = b.vertices().len() + asks.len();
            let (made, work) = paid_and_heard(&b, &asks, most);
            assert!(made.slit_alone(), "{made:?}");
            assert_eq!(made.whole.len(), 4 * n as usize);
            work
        });
        assert!(work[1] <= 4 * work[0], "{work:?}");
    }

    /// Errors that say nothing of the geometry, wrapped as the steps' own operations wrap them.
    fn no_refusals(f: FaceId) -> [OffsetError; 9] {
        let query = |e| OffsetError::Local(LocalError::Defect(LocalDefect::Query(e)));
        [
            OffsetError::Stopped,
            OffsetError::Exhausted,
            OffsetError::Local(LocalError::Stopped),
            OffsetError::Local(LocalError::Boolean(BooleanError::Cancelled)),
            OffsetError::Local(LocalError::Boolean(BooleanError::Exhausted { limit: 7 })),
            OffsetError::Local(LocalError::RailProjectionExhausted(f)),
            OffsetError::Local(LocalError::Defect(LocalDefect::NoBox)),
            query(BodyqError::Cancelled),
            query(BodyqError::Defect(BodyqDefect::Ray)),
        ]
    }

    /// The walk with `fault` in place of the face's deletion, or of the step number `at`.
    fn with_fault(fault: &OffsetError, at: Option<u32>) -> Result<(), OffsetError> {
        let (b, tread, riser) = step_part();
        let asks = [tread, riser].map(|f| (f, Length::from_mm(2.4)));
        let steps = AtomicU32::new(0);
        let by = Makes {
            without: &crate::by_shell::without_lumps,
            deleted: &|b, faces, moved, cx| match at {
                None => Err(fault.clone()),
                Some(_) => crate::passes::deleted(b, faces, moved, cx),
            },
            step: &|b, own, asks, budget, cx| {
                let now = steps.fetch_add(1, Ordering::Relaxed) + 1;
                if at == Some(now) {
                    return Err(fault.clone());
                }
                step(b, own, asks, budget, cx)
            },
        };
        let (doc, mut plain) = (Document::default(), PlainCx::new());
        let mut cx = plain.cx(&doc);
        let mut budget = cx.budget();
        let own = OwnSurfaces::new();
        staged_by(&by, &b, &own, &asks, &mut Vec::new(), &mut budget, &mut cx)
            .map(|made| assert!(made.is_some()))
    }

    /// A stop, a spent budget and a defect in the deletion, in the step before it and in the one
    /// after it end the move as they are; a refusal there names the riser that closes.
    #[test]
    fn only_a_refusal_of_the_geometry_is_named_by_the_face_that_closes() {
        let (_, tread, riser) = step_part();
        let sites = [None, Some(1), Some(2)];
        for at in sites {
            for fault in no_refusals(tread) {
                assert_eq!(with_fault(&fault, at), Err(fault), "{at:?}");
            }
            let refused = OffsetError::Local(LocalError::Refused(LocalRefusal::EveryFace));
            let e = with_fault(&refused, at).unwrap_err();
            let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { cause, .. }) = e
            else {
                panic!("{at:?}: {e:?}")
            };
            let named = GapCause::FaceCloses { face: riser };
            assert_eq!(cause, Some(TopologyCause::Gap(named)), "{at:?}");
        }
        // No third step: the sites above are all there are.
        assert_eq!(with_fault(&OffsetError::Stopped, Some(3)), Ok(()));
    }

    #[test]
    fn a_question_not_answered_keeps_its_stop_budget_and_defect() {
        let (b, tread, riser) = step_part();
        let asks = [tread, riser].map(|f| (f, Length::from_mm(2.4)));
        let mut budget = Budget::unlimited();
        let shut = first(&b, &asks, &mut budget, &Stop::new()).unwrap().shut;
        let shut = shut.first().unwrap();
        let kind = |e| unread(&e, shut).kind();
        assert_eq!(kind(BodyqError::Cancelled), ErrorKind::Cancelled);
        assert_eq!(
            kind(BodyqError::Exhausted { limit: 7 }),
            ErrorKind::Exhausted
        );
        assert_eq!(
            kind(BodyqError::Defect(BodyqDefect::Ray)),
            ErrorKind::Defect
        );
        let refused = unread(&BodyqError::Refused(BodyqRefusal::NotFinite), shut);
        assert_eq!(refused, closes(Some(riser), &[]));
    }

    /// The step, and beside it `n` separate prisms on triangles, their sides moved in by
    /// twice the way to the axis; the step's riser closes later on the same move.
    fn step_and_prisms(n: u32) -> (Brep, Vec<(FaceId, Length)>) {
        let (doc, mut plain) = (Document::default(), PlainCx::new());
        let (mut b, ..) = step_part();
        for k in 0..n {
            // Each side 2 from the axis.
            let at = |i: u32| {
                let (s, c) = scx_num::fmath::sin_cos(TAU * f64::from(i) / 3.0 + 0.1);
                Point2::new(40.0 + 12.0 * f64::from(k) + 4.0 * c, 4.0 * s)
            };
            let one = prism(&[at(0), at(1), at(2)]);
            let both = scx_boolean::BooleanOp::Union;
            b = scx_boolean::boolean(&b, &one, both, &mut plain.cx(&doc))
                .unwrap()
                .body;
        }
        let mut asks = Vec::new();
        for f in b.faces() {
            let (o, m) = scx_local::flat_face(f, 1e-6).unwrap();
            let h = o.to_vec().dot(m);
            let is = |n: Vec3, at: f64| (m - n).length() < 1e-9 && (h - at).abs() < 1e-9;
            let far = f.uses().all(|u| u.start().point().x > 30.0);
            if is(Vec3::Y, 5.0) || is(Vec3::X, 15.0) {
                asks.push((f.id(), Length::from_mm(2.4)));
            } else if far && m.z.abs() < 0.5 {
                asks.push((f.id(), Length::from_mm(-4.0)));
            }
        }
        (b, asks)
    }

    /// Prisms that run down to their axes together, before the riser of a step beside them closes,
    /// go in one edit, and the step comes out as it does alone.
    #[test]
    fn pieces_that_close_together_go_in_one_edit() {
        let made = |n: u32| {
            let (b, asks) = step_and_prisms(n);
            assert_eq!(b.lumps().count(), 1 + n as usize);
            let edits = AtomicU32::new(0);
            let by = Makes {
                without: &|b, gone, budget, cx| {
                    edits.fetch_add(1, Ordering::Relaxed);
                    assert_eq!(gone.len(), n as usize);
                    crate::by_shell::without_lumps(b, gone, budget, cx)
                },
                deleted: &crate::passes::deleted,
                step: &step,
            };
            let (doc, mut plain) = (Document::default(), PlainCx::new());
            let mut cx = plain.cx(&doc);
            let mut budget = cx.budget();
            let own = OwnSurfaces::new();
            let done =
                staged_by(&by, &b, &own, &asks, &mut Vec::new(), &mut budget, &mut cx).unwrap();
            let body = done.unwrap().body;
            let rel = scx_mass::RelAccuracy::new(1e-12).unwrap();
            let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
            let volume = scx_mass::volume(&body, rel, &mut s, &mut n, &Stop::new()).unwrap();
            (edits.into_inner(), body.faces().len(), volume.value)
        };
        let (alone, one, five) = (made(0), made(1), made(5));
        assert_eq!((alone.0, one.0, five.0), (0, 1, 1));
        for m in [one, five] {
            assert_eq!(m.1, alone.1);
            assert!((m.2 - alone.2).abs() < 1e-9 * alone.2);
        }
    }

    /// Taking them out says what it cost: at every smaller limit it is a spent budget, and a stop set
    /// once the edit has begun ends it.
    #[test]
    fn pieces_that_go_are_charged_and_polled() {
        let (b, asks) = step_and_prisms(4);
        let moved: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
        let shut = first(&b, &asks, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!((shut.shut.len(), shut.whole.len()), (1, 12));
        let doc = Document::default();
        let made = |limit: Option<u64>, stops: bool| {
            let settings = limit.map_or_else(Settings::new, |n| Settings::new().with_budget(n));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let by = Makes {
                without: &|b, gone, budget, cx| {
                    if stops {
                        cx.stop.set();
                    }
                    crate::by_shell::without_lumps(b, gone, budget, cx)
                },
                deleted: &crate::passes::deleted,
                step: &step,
            };
            let made = emptied(&by, &b, &shut.whole, &moved, &mut cx).map(|d| {
                let report = &d.report;
                report.work
            });
            (made, scratch.unreported())
        };
        let work = made(None, false).0.unwrap();
        // Each face is read three times, once with its edges, and each edge and vertex once.
        let size = b.faces().len() + b.edges().len() + b.vertices().len();
        assert!(work > size as u64, "{work} for {size}");
        assert_eq!(made(Some(work), false), (Ok(work), 0));
        for limit in 0..work {
            let (e, spent) = made(Some(limit), false);
            assert_eq!(e, Err(OffsetError::Exhausted), "{limit} of {work}");
            assert!(spent > limit, "{spent} noted at {limit}");
        }
        assert_eq!(made(None, true).0, Err(OffsetError::Stopped));
    }

    /// Past the prisms the walk reads what their going changed once, on its budget and stop: its work
    /// up to the step after grows no faster than their number, every smaller limit is spent before that
    /// step, and a stop set as they go ends the walk there.
    #[test]
    fn what_goes_on_past_the_pieces_is_read_once_on_the_budget_and_stop() {
        // Its work when the first step after the prisms starts, at which it is stopped, if it does.
        let walk = |(b, asks): &(Brep, Vec<(FaceId, Length)>), limit: u64, stops: bool| {
            let (doc, settings) = (Document::default(), Settings::new());
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let (gone, reached) = (AtomicU32::new(0), AtomicU64::new(0));
            let by = Makes {
                without: &|b, pieces, budget, cx| {
                    let made = crate::by_shell::without_lumps(b, pieces, budget, cx);
                    gone.store(1, Ordering::Relaxed);
                    if stops {
                        cx.stop.set();
                    }
                    made
                },
                deleted: &crate::passes::deleted,
                step: &|_, _, _, budget, _| {
                    assert_eq!(gone.load(Ordering::Relaxed), 1);
                    reached.store(budget.used(), Ordering::Relaxed);
                    Err(OffsetError::Stopped)
                },
            };
            let mut budget = Budget::new(limit);
            let own = OwnSurfaces::new();
            let e =
                staged_by(&by, b, &own, asks, &mut Vec::new(), &mut budget, &mut cx).unwrap_err();
            (e, reached.into_inner(), gone.into_inner() == 1)
        };
        let parts = [1, 4, 16].map(step_and_prisms);
        let to_step = [0, 1, 2].map(|i| walk(&parts[i], u64::MAX, false).1);
        let [one, four, many] = to_step;
        assert!(
            one > 0 && four <= 4 * one && many <= 4 * four,
            "{to_step:?}"
        );
        // From the prisms' going to the step, and before.
        let mut after = 0;
        for limit in 0..four {
            let (e, reached, gone) = walk(&parts[1], limit, false);
            assert_eq!(
                (e, reached),
                (OffsetError::Exhausted, 0),
                "{limit} of {four}"
            );
            after += u32::from(gone);
        }
        // Each of the twenty faces that went is an entry of the changes, read again for the face
        // given, and twelve of them are sides that moved.
        assert!(after >= 20 + 20 + 12, "{after}");
        assert_eq!(
            walk(&parts[1], u64::MAX, true),
            (OffsetError::Stopped, 0, true)
        );
    }
}
