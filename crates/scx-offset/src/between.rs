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
//! **The move** is made in three steps: nearly as far as the first closing, by the offset's own
//! routes; the face taken out there, where the faces across its rails have only a sliver to run
//! on ([`scx_local::delete_faces`]); and the rest from there, where the next closing is read anew.
//! What cannot be taken out is refused by the face's name.

use std::collections::{BTreeMap, BTreeSet};
#[allow(missing_docs)]
pub mod spy { thread_local! { pub static LOG: std::cell::RefCell<String> = const { std::cell::RefCell::new(String::new()) }; }
pub fn say(s: String) { LOG.with(|l| l.borrow_mut().push_str(&s)); }
pub fn take() -> String { LOG.with(|l| std::mem::take(&mut *l.borrow_mut())) } }

use scx_brep::op::{Closure, Cx, Done, Mm, UsedUp};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Origin, Vertex, VertexId};
use scx_curve::Curve;
use scx_local::{GapCause, Offsetting};
use scx_num::budget::Stop;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{OffsetError, OffsetUnsupported, TopologyCause};
use crate::join::{Offset, extend_resolved};
use crate::used_up::{farthest, one_distance};

/// The part of the way to the closing that is left when the face is taken out: little, so that
/// the faces across its rails run on by little, and enough to stand clear of the resolution.
const LEFT: f64 = 1.0 / 64.0;
/// And no less than this many zones, which `planar::stages` leaves on either side of a split.
const APART: f64 = 16.0;

/// A face that closes, and the part of the move at which it does.
#[derive(Clone, Copy)]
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

/// What the move of a body closes first.
#[derive(Debug, Default)]
pub(crate) struct Closings {
    /// The faces two others are left to meet over, all at one place within the zone.
    pub(crate) shut: Vec<Shut>,
    /// The faces of pieces that go whole no later than that.
    whole: BTreeSet<FaceId>,
    /// A face, moved itself, that closes on the way between two facing one way: past there it would
    /// stand turned round between them.
    turns: Option<FaceId>,
}

/// The faces that the move of `asks` closes first ([the module](self)); none where nothing closes
/// so.
///
/// perf: every move of flat faces reads the corners of the moved faces and of those beside them.
pub(crate) fn first(
    body: &Brep,
    asks: &[(FaceId, Length)],
    stop: &Stop,
) -> Result<Closings, OffsetError> {
    let moved: BTreeMap<FaceId, f64> = asks
        .iter()
        .map(|&(f, d)| (f, d.mm()))
        .filter(|a| a.1 != 0.0)
        .collect();
    let far = farthest(asks);
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    for &f in moved.keys() {
        let Some(face) = body.face(f) else {
            return Ok(Closings::default());
        };
        near.insert(f);
        near.extend(across(face));
    }
    let mut goes = Goes {
        body,
        asks: &moved,
        planes: BTreeMap::new(),
        corners: BTreeMap::new(),
    };
    let zone = body.resolution().zone().mm();
    let together = |a: f64, b: f64| (a - b).abs() * far <= zone;
    let (mut shut, mut turns) = (Vec::new(), None);
    for f in near.into_iter().filter_map(|f| body.face(f)) {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        if f.loops().len() != 1 || goes.plane(f.id()).is_none() {
            continue;
        }
        let edges: BTreeMap<EdgeId, Option<f64>> = f
            .uses()
            .map(|u| (u.edge().id(), goes.gone(u.edge())))
            .collect();
        let Some(at) = edges.values().flatten().copied().min_by(f64::total_cmp) else {
            continue;
        };
        if at > 1.0 && !together(at, 1.0) {
            continue;
        }
        let left = edges
            .iter()
            .filter(|e| !e.1.is_some_and(|t| together(t, at)))
            .filter_map(|e| body.edge(*e.0));
        let left: Vec<_> = left.collect();
        let [a, b] = left[..] else { continue };
        let ends = |e: Edge<'_>| [e.start().id(), e.end().id()];
        if ends(a).iter().any(|v| ends(b).contains(v)) {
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
            if n.dot(m) > 0.0 && moved.contains_key(&f.id()) && at < 1.0 && !together(at, 1.0) {
                turns = turns.or(Some(f.id()));
            }
            continue;
        }
        shut.push(Shut {
            face: f.id(),
            at,
            rails: [a.id(), b.id()],
            met: [p, q],
        });
    }
    // The earliest that something is left of to meet over.
    let mut whole = BTreeSet::new();
    while let Some(at) = shut.iter().map(|s| s.at).min_by(f64::total_cmp) {
        let (now, later): (Vec<Shut>, Vec<Shut>) =
            shut.into_iter().partition(|s| together(s.at, at));
        let (now, gone): (Vec<Shut>, Vec<Shut>) = outlived(now);
        whole.extend(gone.iter().map(|s| s.face));
        if !now.is_empty() {
            return Ok(Closings {
                shut: now,
                whole,
                turns,
            });
        }
        shut = later;
    }
    Ok(Closings { shut, whole, turns })
}

/// Those of `now`, which close at one place, that two faces are left to meet over, then the others:
/// where all the
/// sides of a piece close together (a wedge cut off on the way, run down to its edge) the piece is
/// gone, and no neighbours meet: the offset's winding route leaves it out.
fn outlived(now: Vec<Shut>) -> (Vec<Shut>, Vec<Shut>) {
    let met: BTreeMap<FaceId, [FaceId; 2]> = now.iter().map(|s| (s.face, s.met)).collect();
    let stays = |s: &Shut| {
        let mut seen = BTreeSet::from([s.face]);
        let mut next = vec![s.face];
        let mut left: BTreeSet<FaceId> = BTreeSet::new();
        while let Some(f) = next.pop() {
            for &g in met.get(&f).into_iter().flatten() {
                if !met.contains_key(&g) {
                    left.insert(g);
                } else if seen.insert(g) {
                    next.push(g);
                }
            }
        }
        left.len() > 1
    };
    let (stay, go) = now.iter().copied().partition(stays);
    (stay, go)
}

/// How the corners of a body of flat faces go with a move, each read once.
struct Goes<'a> {
    body: &'a Brep,
    asks: &'a BTreeMap<FaceId, f64>,
    planes: BTreeMap<FaceId, Option<Vec3>>,
    corners: BTreeMap<VertexId, Option<Vec3>>,
}

impl Goes<'_> {
    /// The outward normal of a face on a plane, or on a net within the zone of one.
    fn plane(&mut self, f: FaceId) -> Option<Vec3> {
        let zone = self.body.resolution().zone().mm();
        let read = || Some(scx_local::flat_face(self.body.face(f)?, zone)?.1);
        *self.planes.entry(f).or_insert_with(read)
    }

    /// How far the corner `v` goes by the whole move, the meet of its three planes; `None` for a
    /// corner of any others that moves. The planes all pass through it, so no origin is needed.
    fn corner(&mut self, v: Vertex<'_>) -> Option<Vec3> {
        if let Some(&by) = self.corners.get(&v.id()) {
            return by;
        }
        let by = self.solve(v);
        self.corners.insert(v.id(), by);
        by
    }

    fn solve(&mut self, v: Vertex<'_>) -> Option<Vec3> {
        let met: BTreeSet<FaceId> = v.edges().flat_map(|e| e.fins().map(|x| x.face)).collect();
        if met.iter().all(|f| !self.asks.contains_key(f)) {
            return Some(Vec3::ZERO);
        }
        let mut planes = Vec::with_capacity(3);
        for f in met {
            planes.push((self.plane(f)?, self.asks.get(&f).copied().unwrap_or(0.0)));
        }
        let [(a, x), (b, y), (c, z)] = planes[..] else {
            return None;
        };
        let by = (b.cross(c) * x + c.cross(a) * y + a.cross(b) * z) / a.dot(b.cross(c));
        by.is_finite().then_some(by)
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
        let by = self.corner(e.end())? - self.corner(e.start())?;
        let at = -along.dot(along) / along.dot(by);
        (at.is_finite() && at > 0.0).then_some(at)
    }
}

/// The refusal of a move of `asks` that `face` closes on the way of and cannot be taken out.
fn closes(face: FaceId, asks: &[(FaceId, Length)]) -> OffsetError {
    let mut faces = vec![face];
    faces.extend(asks.iter().map(|a| a.0).filter(|&f| f != face));
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces,
        cause: Some(TopologyCause::Gap(GapCause::FaceCloses { face })),
    })
}

/// `shut` as the report states it: where its rails meet, and which faces do there.
fn used(body: &Brep, shut: &Shut, asks: &BTreeMap<FaceId, f64>, asked: Option<f64>) -> UsedUp {
    let mut goes = Goes {
        body,
        asks,
        planes: BTreeMap::new(),
        corners: BTreeMap::new(),
    };
    let mut at = |v: Vertex<'_>| Some(v.point().to_vec() + goes.corner(v)? * shut.at);
    let mut place = || {
        let e = body.edge(shut.rails[0])?;
        Some((at(e.start())? + at(e.end())?) * 0.5)
    };
    let fallback = || {
        body.edge(shut.rails[0])
            .map_or(Point3::ORIGIN, |e| e.start().point())
            .to_vec()
    };
    let at = place().unwrap_or_else(fallback);
    UsedUp {
        face: shut.face,
        at: [at.x, at.y, at.z].map(Mm::new),
        met: shut.met.to_vec(),
        asked: asked.map(Mm::new),
    }
}

/// The move of `asks` in steps, each face that closes between moved ones taken out where it does
/// ([the module](self)); `None` where none closes so.
///
/// # Errors
///
/// [`crate::OffsetUnsupported::TopologyChanges`] naming the face that closes where it cannot be
/// taken out; the refusals of a step's own offset.
// perf: two offsets and a deletion for each closing, where a move in one go would be wrong.
pub(crate) fn staged(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let mut next = first(body, asks, cx.stop)?;
    if next.shut.is_empty() {
        return Ok(None);
    }
    // Nets that lie on planes are read as those, where they may be: the steps cut walls that run into
    // each other on planes only.
    let analytic = crate::direct::pull::read(body, asks, cx)?;
    let body = analytic.as_ref().unwrap_or(body);
    spy::say(format!(" ||first {:?}", next));
    let far = farthest(asks);
    let one = one_distance(asks, far);
    let zone = body.resolution().zone().mm();
    let mut done: Option<Done<Offset>> = None;
    let mut left = asks.to_vec();
    // The part of the whole move still to be made.
    let mut rest = 1.0_f64;
    // Every round takes a face out.
    for _ in 0..body.faces().len() {
        if let Some(face) = next.turns {
            return Err(closes(face, &left));
        }
        let Some(&Shut { face, at, .. }) = next.shut.first() else {
            break;
        };
        let refuse = || closes(face, &left);
        // Nearly to the closing.
        let part = at - (at * LEFT).max(APART * zone / (far * rest));
        if part > 0.0 {
            let cur = done.as_ref().map_or(body, |d| &d.body);
            let now = share(&left, part);
            let mut made = step(cur, &now, cx).inspect_err(|e| spy::say(format!(" stage {part} {:.150}", format!("{e:?}"))))?;
            later(&mut made, one, (1.0 - rest) * far);
            let pieces = made.changes.faces.kept(face);
            let go = still(&made, &share(&left, 1.0 - part)).ok_or_else(|| { spy::say(" lost".into()); refuse() })?;
            done = Some(match done {
                Some(before) => before.then(made),
                None => made,
            });
            left = go;
            rest *= 1.0 - part;
            let cur = done.as_ref().map_or(body, |d| &d.body);
            next = first(cur, &left, cx.stop)?;
            spy::say(format!(" near {pieces:?} {:?}", next));
            if !next.shut.iter().any(|s| pieces.contains(&s.face)) {
                // Where walls that ran into each other took it, or cut it off with a piece that
                // goes whole, it is no more there to meet over.
                if pieces.iter().all(|f| next.whole.contains(f)) {
                    continue;
                }
                return Err(closes(face, &left));
            }
        }
        let shut = core::mem::take(&mut next.shut);
        let cur = done.as_ref().map_or(body, |d| &d.body);
        let faces: Vec<FaceId> = shut.iter().map(|s| s.face).collect();
        let moved: Vec<FaceId> = left.iter().map(|a| a.0).collect();
        let mut cut: Done<Offset> = { let x = crate::passes::deleted(cur, &faces, &moved, cx); if x.is_err() { let e = scx_local::delete_faces(cur, &faces, cx).err(); spy::say(format!(" delete {:.400}", format!("{e:?}"))); } x? };
        let step_by: BTreeMap<FaceId, f64> = left.iter().map(|&(f, d)| (f, d.mm())).collect();
        let gone = shut
            .iter()
            .map(|s| {
                let after = (1.0 - rest + rest * s.at.min(1.0)) * far;
                (
                    used(cur, s, &step_by, step_by.get(&s.face).map(|d| d / rest)),
                    after,
                )
            })
            .collect();
        cut.report.closed = Closure::events(cur, gone, zone);
        if !one {
            for c in &mut cut.report.closed {
                c.after = None;
            }
        }
        left = still(&cut, &left).ok_or_else(|| closes(face, &left))?;
        done = Some(match done {
            Some(before) => before.then(cut),
            None => cut,
        });
        let cur = done.as_ref().map_or(body, |d| &d.body);
        next = first(cur, &left, cx.stop)?;
        spy::say(format!(" then {:?}", next));
    }
    if let Some(face) = next.turns {
        return Err(closes(face, &left));
    }
    let Some(done) = done else { return Ok(None) };
    if left.is_empty() {
        return Ok(Some(done));
    }
    let mut made = step(&done.body, &left, cx).inspect_err(|e| spy::say(format!(" last {:.150}", format!("{e:?}"))))?;
    later(&mut made, one, (1.0 - rest) * far);
    Ok(Some(done.then(made)))
}

/// One step of the move, by the offset's own routes: `asks` closes nothing on the way that is read
/// here.
fn step(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let made = match crate::blends::with_blends(body, asks, Offsetting::Faces, cx)? {
        Some(made) => made,
        None => extend_resolved(body, asks, &[], Offsetting::Faces, cx)?,
    };
    Ok(made.done)
}

/// The part `k` of each distance of `asks`.
fn share(asks: &[(FaceId, Length)], k: f64) -> Vec<(FaceId, Length)> {
    let part = |&(f, d): &(FaceId, Length)| (f, Length::from_mm(d.mm() * k));
    asks.iter().map(part).collect()
}

/// `made` as a step that starts when the move has gone `gone`: how far it had gone at each
/// closing, counted from the start of the whole move, where the faces go by one distance.
fn later(made: &mut Done<Offset>, one: bool, gone: f64) {
    for c in &mut made.report.closed {
        c.after = c.after.filter(|_| one).map(|a| Mm::new(a.mm() + gone));
    }
}

/// Where the faces of `left` are in `made` and how far each still has to go: `None` where one is
/// joined with a face that goes on otherwise, as the rest of the move cannot part them.
fn still(made: &Done<Offset>, left: &[(FaceId, Length)]) -> Option<Vec<(FaceId, Length)>> {
    let by: BTreeMap<FaceId, Length> = left.iter().copied().collect();
    let faces = &made.changes.faces;
    let mut on: BTreeMap<FaceId, Length> = BTreeMap::new();
    for &(f, d) in left {
        for g in faces.kept(f) {
            if on.insert(g, d).is_some_and(|e| e != d) {
                return None;
            }
        }
    }
    let alone = |g: &FaceId| {
        let merged = faces.merged.iter().filter(|m| m.survivor == *g);
        let taken = merged.flat_map(|m| m.absorbed.iter().chain([&m.survivor]));
        let origins = faces.origins(*g).into_iter().flat_map(|o| o.iter());
        let named = origins.filter_map(|o| match o {
            Origin::Face(f) => Some(f),
            _ => None,
        });
        taken.chain(named).all(|f| by.contains_key(f))
    };
    on.keys().all(alone).then(|| on.into_iter().collect())
}

impl std::fmt::Debug for Shut { fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result { write!(f, "({:?}, {})", self.face, self.at) } }
