// Written for solidcorex. Apache-2.0.
//! What stands on the flat a round runs into (the pin's #25136 and #25360, rows `PF111` and
//! `PF116`): a boss on the top of a part whose top edge is rounded, the sides drafted.
//!
//! **Why it comes off.** The round is the round of the side and the top, and follows the side
//! alone ([`crate::blends`]). A boss that reaches over it has its underside on the top's plane
//! past the round's contact, so the round is no longer read as one, and a draft that extends
//! it as an ordinary face leaves the old round beside the new side: a closed solid that is not
//! the part. A boss clear of the round has its foot on the top where the round's deletion
//! extends the top, and the deletion refuses it. Either way the part is the one drafted
//! without its boss, the boss then put back where it stood: it stands on the top, which a
//! draft of the sides leaves in its plane.
//!
//! **What stands.** On a plane face `P` that is not asked, beside a curved face beside an asked
//! one: the faces reached from an edge on `P`'s plane without crossing such an edge. They
//! stand when none is asked or a face of the plane's curved neighbours, and no edge of theirs
//! goes below the plane (a pocket's walls do). All that stand on `P` come off together.
//!
//! **Off and back.** The body less a block over them, on the plane, and the body within it:
//! two Booleans, the first's faces kept by id, so the drafted faces are the asked ones. The
//! pieces are taken only when the block held those faces and nothing else. The union with the
//! drafted body must be manifold. It is in two pieces where the sides lean in so far that the
//! top ends short of the boss, which stays where it stood (as the pin builds it). Nothing is
//! sampled.
//!
//! **On a moved plane** (the pin's #22810): a boss or pad on a plane face that is moved, past
//! the contact line of a round between it and a side, comes off the same way
//! ([`over_moved_round`]). The plane moves with its round following, and the feature goes
//! back with its underside moved by the plane's distance: the part as modelled with the top
//! moved first, the feature's top where it was.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Tangency, outward_plane, tangent_all_along};
use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeId, Entity, EntityChanges, Face, FaceId, FaceSide, Origin};
use scx_local::TANGENT_ANGLE;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::bend_holes::Look;
use crate::error::{BlendWhy, OffsetError, OffsetUnsupported};
use crate::join::Join;
use crate::shell::solid_boolean;

/// The faces standing on a plane, and the plane with its normal out of the body.
pub(crate) struct Standing {
    origin: Point3,
    up: Vec3,
    faces: BTreeSet<FaceId>,
}

impl Standing {
    /// Whether a drafted cylinder under the plane closes to its apex at or below it, so that
    /// nothing is left of the plane and the draft is refused without what stands there too.
    /// Read only for a cylinder along `pull`, the neutral plane across it, holding its
    /// material; `false` says nothing.
    pub(crate) fn closed_below(
        &self,
        body: &Brep,
        asked: &BTreeSet<FaceId>,
        (neutral, pull, angle): (&Plane, Vec3, f64),
    ) -> bool {
        let along = |v: Vec3| v.cross(pull).length() <= 1e-9;
        let rise = (self.origin - neutral.frame().origin()).dot(pull);
        if !(along(neutral.frame().z().as_vec()) && along(self.up)) {
            return false;
        }
        asked.iter().filter_map(|&f| body.face(f)).any(|f| {
            let Surface::Cylinder(c) = f.surface() else {
                return false;
            };
            let natural_out = f.shell(FaceSide::Back).region().is_solid();
            let holds = natural_out == (c.sense().sign() > 0.0);
            let closes = rise * fmath::tan(angle) >= c.radius().mm();
            holds
                && closes
                && along(c.frame().z().as_vec())
                && beside(f)
                    .iter()
                    .filter_map(|&(_, r)| body.face(r))
                    .any(|r| {
                        !is_plane(body, r.id())
                            && beside(r).iter().any(|&(_, g)| {
                                outward_plane(body, g).is_ok_and(|q| {
                                    q.outward.cross(self.up).length() <= 1e-9
                                        && (q.point - self.origin).dot(self.up).abs()
                                            <= body.resolution().xsect().mm()
                                })
                            })
                    })
        })
    }
}

/// The faces on a plane face's plane: the ones facing as it does and its opposites.
struct OnPlane {
    origin: Point3,
    up: Vec3,
    alike: BTreeSet<FaceId>,
    under: BTreeSet<FaceId>,
}

impl OnPlane {
    /// The faces of `body` on the plane of its plane face `stand`, or `None` where that has
    /// no side of material.
    fn of(body: &Brep, stand: FaceId, among: impl Iterator<Item = FaceId>) -> Option<Self> {
        let p = outward_plane(body, stand).ok()?;
        let (origin, up) = (p.point, p.outward);
        let res = body.resolution().xsect().mm();
        let mut on = Self {
            origin,
            up,
            alike: BTreeSet::from([stand]),
            under: BTreeSet::new(),
        };
        for f in among {
            let Ok(q) = outward_plane(body, f) else {
                continue;
            };
            let level = body
                .face(f)
                .is_some_and(|f| f.uses().all(|u| on.height(u.start().point()).abs() <= res));
            if level && q.outward.cross(up).length() <= 1e-9 {
                if q.outward.dot(up) > 0.0 {
                    on.alike.insert(f);
                } else {
                    on.under.insert(f);
                }
            }
        }
        Some(on)
    }

    fn height(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.up)
    }

    fn has(&self, f: FaceId) -> bool {
        self.alike.contains(&f) || self.under.contains(&f)
    }
}

/// The faces beside `face` and the edges they share, each edge once.
pub(crate) fn beside(face: Face<'_>) -> BTreeSet<(EdgeId, FaceId)> {
    let id = face.id();
    face.uses()
        .flat_map(|u| {
            let e = u.edge();
            let at = e.id();
            e.fins()
                .filter(move |n| n.face != id)
                .map(move |n| (at, n.face))
        })
        .collect()
}

fn is_plane(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
}

/// The curved faces not asked beside an asked one, in id order.
fn rounds(body: &Brep, asked: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    asked
        .iter()
        .filter_map(|&a| body.face(a))
        .flat_map(beside)
        .map(|(_, f)| f)
        .filter(|f| !asked.contains(f) && !is_plane(body, *f))
        .collect()
}

/// Whether the faces across `edge` are tangent all along it (an undecided edge is not), on `budget`.
///
/// # Errors
///
/// Stopped or exhausted.
pub(crate) fn tangent_within(
    body: &Brep,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    match tangent_all_along(body, edge, TANGENT_ANGLE, budget, stop) {
        Ok(t) => Ok(matches!(t, Tangency::Tangent { .. })),
        Err(BodyqError::Cancelled) => Err(OffsetError::Stopped),
        Err(BodyqError::Exhausted { .. }) => Err(OffsetError::Exhausted),
        Err(_) => Ok(false),
    }
}

/// A round of an asked face and a plane face that what stands on the plane reaches over, with
/// what stands there (`None` where it cannot be told from the rest of the body). Only a body
/// with a face on the plane facing the other way beside the round pays for more than a walk
/// over the rounds' edges: on `budget`, the proofs of tangency along them, each once.
///
/// # Errors
///
/// Stopped or exhausted.
pub(crate) fn over_round(
    look: &mut Look<'_>,
    asked: &BTreeSet<FaceId>,
    budget: &mut Budget,
) -> Result<Option<(FaceId, Option<Standing>)>, OffsetError> {
    let body = look.body;
    let rounds = rounds(body, asked);
    for &r in &rounds {
        let Some(round) = body.face(r) else { continue };
        let near = beside(round);
        let flats: BTreeSet<FaceId> = near
            .iter()
            .map(|&(_, f)| f)
            .filter(|&f| !asked.contains(&f) && is_plane(body, f))
            .collect();
        if flats.len() < 2 {
            continue;
        }
        for &(edge, stand) in near.iter().filter(|(_, f)| flats.contains(f)) {
            let Some(on) = OnPlane::of(body, stand, flats.iter().copied()) else {
                continue;
            };
            if on.under.is_empty() || !look.tangent(edge, budget)? {
                continue;
            }
            let mut rolls = false;
            for &(e, _) in near.iter().filter(|(_, f)| asked.contains(f)) {
                rolls = rolls || look.tangent(e, budget)?;
            }
            if rolls {
                return Ok(Some((r, standing_on(body, stand, asked, &rounds))));
            }
        }
    }
    Ok(None)
}

/// A round beside an asked plane face, tangent to it, with a face on the plane facing the
/// other way beside it: a feature standing on the moved plane that overhangs the round past
/// its contact line (the pin's #22810). Returned with what stands on that plane
/// ([`standing_on`]; `None` where it cannot be told from the rest of the body) and the
/// plane's distance. The first asked plane in order that has one.
///
/// **Cost.** On `budget`, the proofs of tangency along the edges of the asked planes that a curved face is
/// beside, each once.
///
/// # Errors
///
/// Stopped or exhausted.
pub(crate) fn over_moved_round(
    look: &mut Look<'_>,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
) -> Result<Option<(FaceId, Option<Standing>, Length)>, OffsetError> {
    let body = look.body;
    let asked: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    for &(p, d) in asks {
        let Some(face) = body.face(p).filter(|_| is_plane(body, p)) else {
            continue;
        };
        // The rounds of the plane: the curved faces beside it across a tangent edge (a
        // feature's curved wall meets it at an angle, and stands).
        let mut rounds = BTreeSet::new();
        for (edge, r) in beside(face) {
            if !asked.contains(&r) && !is_plane(body, r) && look.tangent(edge, budget)? {
                rounds.insert(r);
            }
        }
        for &r in &rounds {
            let Some(round) = body.face(r) else { continue };
            let near = beside(round).into_iter().map(|(_, f)| f);
            let Some(on) = OnPlane::of(body, p, near) else {
                continue;
            };
            if !on.under.is_empty() {
                return Ok(Some((r, standing_on(body, p, &asked, &rounds), d)));
            }
        }
    }
    Ok(None)
}

/// Everything that stands on the plane of `stand` (module docs), or `None` for nothing.
fn standing_on(
    body: &Brep,
    stand: FaceId,
    asked: &BTreeSet<FaceId>,
    rounds: &BTreeSet<FaceId>,
) -> Option<Standing> {
    let on = OnPlane::of(body, stand, body.faces().map(Face::id))?;
    let res = body.resolution().xsect().mm();
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    let seeds: BTreeSet<FaceId> = on
        .alike
        .iter()
        .chain(&on.under)
        .filter_map(|&f| body.face(f))
        .flat_map(beside)
        .map(|(_, f)| f)
        .filter(|&f| !on.has(f))
        .collect();
    for seed in seeds {
        if seen.contains(&seed) {
            continue;
        }
        let mut part = BTreeSet::from([seed]);
        let mut todo = vec![seed];
        let mut stands = true;
        while let Some(f) = todo.pop() {
            let Some(face) = body.face(f) else { continue };
            stands &= !asked.contains(&f) && !rounds.contains(&f);
            for u in face.uses() {
                let e = u.edge();
                stands &= on.height(u.start().point()) >= -res;
                if e.fins().any(|n| on.has(n.face)) {
                    continue;
                }
                for n in e.fins() {
                    if part.insert(n.face) {
                        todo.push(n.face);
                    }
                }
            }
        }
        seen.extend(&part);
        if stands {
            faces.extend(part);
        }
    }
    (!faces.is_empty()).then_some(Standing {
        origin: on.origin,
        up: on.up,
        faces,
    })
}

/// The most pieces [`round_reaches`] cuts a foot edge into before taking it as reached (the
/// pin's `REACH_PIECES`, `offset_faces.rs`).
const REACH_PIECES: usize = 512;

/// What stands on a plane that stays beside a round following an asked face, where the round,
/// made again beside that face's new surface, will reach it (the pin's `reached_features`,
/// #25310: the side drafted so that the round moves in under a boss on the top). `blends`
/// are the blends that follow ([`crate::blends::turned_rounds`]: face, supports and a
/// constant round's radius) and `onto` each asked face's new surface. A plane beside a blend
/// whose reach is not bounded (not a constant round, or a new surface other than a plane,
/// cylinder or cone) is taken as reached, as the pin takes it. The first plane in the
/// blends' order with something reached; `None` for none.
///
/// The pin takes off each reached feature with the plane's standing ones (#24990); scx's
/// [`standing_on`] takes all that stand on the plane together, the reached ones among them.
pub(crate) fn reached(
    body: &Brep,
    asked: &BTreeSet<FaceId>,
    blends: &[crate::blends::TurnedRound],
    onto: &[(FaceId, Surface)],
) -> Option<Standing> {
    let tol = body.resolution().xsect().mm();
    let rounds = rounds(body, asked);
    // each plane that stays beside a followed blend, with how far the blend reaches over it
    let mut beside: Vec<(FaceId, Option<(f64, &Surface)>)> = Vec::new();
    for &(_, supports, radius) in blends {
        for (k, &moved) in supports.iter().enumerate() {
            let Some(&stand) = supports.get(1 - k) else {
                continue;
            };
            if !asked.contains(&moved) || asked.contains(&stand) || !is_plane(body, stand) {
                continue;
            }
            let new = onto.iter().find(|(f, _)| *f == moved).map(|(_, s)| s);
            let reach = match (radius, new) {
                (
                    Some(r),
                    Some(s @ (Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_))),
                ) if r > 0.0 => Some((r, s)),
                _ => None,
            };
            beside.push((stand, reach));
        }
    }
    let mut stands: Vec<FaceId> = beside.iter().map(|&(s, _)| s).collect();
    stands.dedup();
    for stand in stands {
        let Some(on) = standing_on(body, stand, asked, &rounds) else {
            continue;
        };
        // the feet: the standing faces' edges on the plane
        let feet: Vec<EdgeId> = on
            .faces
            .iter()
            .filter_map(|&f| body.face(f))
            .flat_map(|f| f.uses().map(scx_brep::Use::edge).collect::<Vec<_>>())
            .filter(|e| {
                e.fins().any(|n| !on.faces.contains(&n.face))
                    && [e.start(), e.end()]
                        .iter()
                        .all(|v| (v.point() - on.origin).dot(on.up).abs() <= tol)
            })
            .map(scx_brep::Edge::id)
            .collect();
        let hit = beside
            .iter()
            .filter(|(s, _)| *s == stand)
            .any(|&(_, reach)| match reach {
                None => true,
                Some((r, s)) => feet
                    .iter()
                    .any(|&e| round_reaches(body, e, on.up, s, r, tol)),
            });
        if hit {
            return Some(on);
        }
    }
    None
}

/// Whether a round of radius `r` onto `onto` reaches over the plane (its outward normal `up`)
/// at edge `e` of a foot on it (the pin's `round_reaches`, #25310): some point of the edge
/// whose ball of radius `r`, touching the plane there from inside, comes within `r` (and
/// `tol`) of `onto`, taken unbounded ([`unbounded_distance`]). The ball's centre moves no
/// farther than the point does, and a point of a piece of the edge is no farther from the
/// piece's middle than the piece's length (its certified upper bound): a piece whose middle
/// is reached decides it, one whose middle stays farther than that is clear, others are
/// halved; an edge still undecided after [`REACH_PIECES`] pieces, or one whose curve or
/// length cannot be read, is taken as reached (the pin's NaN rule).
fn round_reaches(body: &Brep, e: EdgeId, up: Vec3, onto: &Surface, r: f64, tol: f64) -> bool {
    let Some(edge) = body.edge(e) else {
        return true;
    };
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        return true;
    };
    let reach = r + tol;
    let mut pieces = vec![(interval.min(), interval.max())];
    let mut split = 1usize;
    while let Some((lo, hi)) = pieces.pop() {
        let mid = 0.5 * (lo + hi);
        let away = unbounded_distance(onto, curve.point(mid) - up * r);
        if !away.is_some_and(|a| a >= reach) {
            return true;
        }
        let away = away.unwrap_or(0.0);
        let Some(half) = [(lo, mid), (mid, hi)]
            .iter()
            .try_fold(0.0_f64, |m, &(a, b)| {
                let span = scx_num::extent1d::Extent1d::new(a, b)?;
                curve.length_bracket(span, tol).ok().map(|l| m.max(l.upper))
            })
        else {
            return true;
        };
        if away - half >= reach {
            continue;
        }
        if split >= REACH_PIECES {
            return true;
        }
        split += 1;
        pieces.push((lo, mid));
        pieces.push((mid, hi));
    }
    false
}

/// The distance from `p` to the whole of `s`, a plane, cylinder or cone taken unbounded (a
/// cone as the pin's implicit takes it, `|rho - (R + k h)| / sqrt(1 + k^2)`, `h` the height
/// along its axis); `None` for another surface or a value not finite.
fn unbounded_distance(s: &Surface, p: Point3) -> Option<f64> {
    let d = match s {
        Surface::Plane(q) => (p - q.frame().origin()).dot(q.frame().z().as_vec()).abs(),
        Surface::Cylinder(c) => {
            let f = c.frame();
            let q = p - f.origin();
            let rho = q.cross(f.z().as_vec()).length();
            (rho - c.radius().mm()).abs()
        }
        Surface::Cone(c) => {
            let f = c.frame();
            let z = f.z().as_vec() * c.sense().sign();
            let q = p - f.origin();
            let rho = q.cross(z).length();
            let k = c.slope();
            (rho - (c.radius().mm() + k * q.dot(z))).abs() / (1.0 + k * k).sqrt()
        }
        _ => return None,
    };
    d.is_finite().then_some(d)
}

/// The refusal of a draft or move under what stands over the round `face`.
pub(crate) fn refused(face: FaceId) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Blend {
        face,
        why: BlendWhy::Standing,
    })
}

/// A step's result, `None` for its refusal; a stop and a spent budget are passed on.
fn settled<T>(r: Result<T, BooleanError>) -> Result<Option<T>, OffsetError> {
    r.map_or_else(
        |e| OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
        |t| Ok(Some(t)),
    )
}

/// `body` with `standing` taken off, `act` done to the rest and `standing` put back where it
/// was, its underside first moved `lift` along the plane's outward normal with the plane it
/// stands on when that plane moves (module docs); `None` where it does not come off, its
/// underside does not move or it does not go back whole. The errors are `act`'s, and a stop or a
/// spent budget in any step.
pub(crate) fn without<K>(
    body: &Brep,
    standing: &Standing,
    lift: Length,
    cx: &mut Cx<'_>,
    act: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<K>, OffsetError>,
) -> Result<Option<Done<K>>, OffsetError> {
    let Some(block) = block_over(body, standing, cx)? else {
        return Ok(None);
    };
    let Some(mut rest) = settled(solid_boolean(body, &block, BooleanOp::Subtract, cx))? else {
        return Ok(None);
    };
    if standing.faces.iter().any(|&f| rest.body.face(f).is_some()) {
        return Ok(None);
    }
    let Some(part) = settled(solid_boolean(body, &block, BooleanOp::Intersect, cx))? else {
        return Ok(None);
    };
    if !holds_only(&part.body, &part.changes, standing) {
        return Ok(None);
    }
    let part = if lift == Length::ZERO {
        part
    } else {
        // The underside faces down, so it moves by the opposite distance.
        let under: Vec<(FaceId, Length)> = part
            .body
            .faces()
            .filter(|f| on_plane_under(&part.body, f.id(), standing))
            .map(|f| (f.id(), Length::from_mm(-lift.mm())))
            .collect();
        let lifted = match crate::join::offset_faces_by(&part.body, &under, Join::Extend, cx) {
            Ok(l) => l,
            // A pair of faces the budget left open is no answer either.
            Err(e) if e.spent() || open(&e) => {
                return Err(OffsetError::of_spent(e.kind()).unwrap_or(e));
            }
            Err(_) => return Ok(None),
        };
        part.then(lifted.kind())
    };
    renamed(&mut rest.changes, &owned);
    let moved = act(&rest.body, cx)?;
    let Some(whole) = settled(solid_boolean(&moved.body, &part.body, BooleanOp::Union, cx))? else {
        return Ok(None);
    };
    let changes = rest.changes.then(moved.changes, &moved.body, |o| o).then(
        put_back(whole.changes, &part.changes, body),
        &whole.body,
        |o| o,
    );
    // Every step's report stands in the result's (row `PF3482`): the cut, the part (lifted),
    // the move and the union.
    let report = rest
        .report
        .kind()
        .then(part.report.kind())
        .then(moved.report)
        .then(whole.report.kind());
    Ok(Some(Done::new(whole.body, changes, report)))
}

/// Whether `e` is of two faces that the caller's budget, not the search's own limit, left undecided.
const fn open(e: &OffsetError) -> bool {
    let OffsetError::FacesUndecided { why, .. } = e else {
        return false;
    };
    matches!(why, scx_check::Why::Exhausted)
}

/// A block on the plane over all of `standing`, with room around and above it.
fn block_over(
    body: &Brep,
    standing: &Standing,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let Some((frame, size)) = room_over(body, standing) else {
        return Ok(None);
    };
    match scx_make::block(&frame, size, cx) {
        Ok(made) => Ok(Some(made.body)),
        Err(e) => OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
    }
}

/// The frame and size of [`block_over`]'s block.
fn room_over(body: &Brep, standing: &Standing) -> Option<(Frame, [Length; 3])> {
    let across = if standing.up.x.abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let frame = Frame::new(standing.origin, standing.up, across)?;
    let axes = [frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec()];
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for &f in &standing.faces {
        let b = body.face(f)?.bounding_box()?;
        for ((l, h), a) in lo.iter_mut().zip(&mut hi).zip(axes) {
            let [s, e] = b.span_along(standing.origin, a);
            *l = l.min(s);
            *h = h.max(e);
        }
    }
    let [x0, y0, _] = lo;
    let [x1, y1, z1] = hi;
    let room = 0.1 * (x1 - x0).max(y1 - y0).max(z1);
    let at = standing.origin + frame.x().as_vec() * (x0 - room) + frame.y().as_vec() * (y0 - room);
    let frame = Frame::new(at, standing.up, across)?;
    let size = [x1 - x0 + 2.0 * room, y1 - y0 + 2.0 * room, z1 + room].map(Length::from_mm);
    Some((frame, size))
}

/// Whether the body within the block is the standing faces, closed on the plane alone.
fn holds_only(part: &Brep, changes: &Changes, standing: &Standing) -> bool {
    part.faces().all(|f| {
        standing.faces.contains(&f.id())
            || changes.faces.origins(f.id()).is_some_and(|o| {
                o.iter()
                    .any(|o| matches!(o, Origin::Face(g) if standing.faces.contains(g)))
            })
            || on_plane_under(part, f.id(), standing)
    })
}

/// Whether face `f` of `part` is a plane on the standing plane facing down into it.
fn on_plane_under(part: &Brep, f: FaceId, standing: &Standing) -> bool {
    outward_plane(part, f).is_ok_and(|p| {
        p.outward.dot(standing.up) < 0.0
            && p.outward.cross(standing.up).length() <= 1e-9
            && (p.point - standing.origin).dot(standing.up).abs() <= part.resolution().xsect().mm()
    })
}

/// The union's changes with the part it took as its operand named as what it is, pieces of
/// `body` itself (`cut`: how the part came from `body`).
fn put_back(mut joined: Changes, cut: &Changes, body: &Brep) -> Changes {
    fn own<I: Copy + Ord + Into<Entity>>(cut: &EntityChanges<I>) -> BTreeMap<Entity, Vec<Origin>> {
        cut.created
            .iter()
            .map(|(id, o)| ((*id).into(), o.as_slice().to_vec()))
            .collect()
    }
    let mut made = own(&cut.faces);
    made.extend(own(&cut.edges));
    made.extend(own(&cut.vertices));
    let live = |e: Entity| match e {
        Entity::Face(f) => body.face(f).is_some(),
        Entity::Edge(e) => body.edge(e).is_some(),
        Entity::Vertex(v) => body.vertex(v).is_some(),
        Entity::Region(_) | Entity::Shell(_) => false,
    };
    let name = |o: Origin| -> Vec<Origin> {
        let Origin::Operand(_, e) = o else {
            return vec![o];
        };
        match made.get(&e) {
            // The block's own faces are nothing of the body's.
            Some(from) => from.iter().copied().flat_map(owned).collect(),
            None if live(e) => Origin::of(e).into_iter().collect(),
            None => Vec::new(),
        }
    };
    renamed(&mut joined, &name);
    joined
}

/// `changes` with every origin replaced by what `name` says it is.
pub(crate) fn renamed(changes: &mut Changes, name: &impl Fn(Origin) -> Vec<Origin>) {
    changes.map_origins(name);
}

/// `o` where it is the body's own; the block's faces are nothing of the body's.
fn owned(o: Origin) -> Vec<Origin> {
    match o {
        Origin::Operand(..) => Vec::new(),
        o => vec![o],
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::op::{PlainCx, Removal, Report, Warning, WarningKind};
    use scx_brep::{Document, Entity};

    use super::*;
    use crate::join::Offset;

    /// A box of `size` at `corner`.
    fn block(corner: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let [x, y, z] = corner;
        let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&f, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    }

    /// Row PF3482: what the move of the rest says reaches the result of the feature taken
    /// off and put back. A boss standing on a plate is taken off, the rest "moved" by a
    /// step that names a feature it removed, and put back: the warning stands.
    #[test]
    fn the_moves_warning_survives_the_feature_put_back() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let plate = block([0.0, 0.0, 0.0], [10.0, 10.0, 2.0], cx);
        let boss = block([4.0, 4.0, 2.0], [2.0, 2.0, 2.0], cx);
        let body = solid_boolean(&plate, &boss, BooleanOp::Union, cx)
            .unwrap()
            .body;
        let faces: BTreeSet<FaceId> = body
            .faces()
            .filter(|f| {
                f.bounding_box()
                    .is_some_and(|b| b.min().z > 1.0 && b.max().z > 2.5)
            })
            .map(Face::id)
            .collect();
        assert_eq!(faces.len(), 5);
        let standing = Standing {
            origin: Point3::new(0.0, 0.0, 2.0),
            up: Vec3::Z,
            faces,
        };
        let named = Warning {
            entity: Entity::Face(FaceId::from_raw(1)),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        };
        let done = without(&body, &standing, Length::ZERO, cx, |b, cx| {
            let (body, changes) = b.edit().finish(cx.doc).unwrap();
            let mut report = Report::<Offset>::empty(0);
            report.warnings.push(named);
            Ok(Done::new(body, changes, report))
        })
        .unwrap()
        .unwrap();
        assert!(done.report.warnings.contains(&named), "{:?}", done.report);
    }

    /// A block whose top edge at the front is rounded, with a boss on the top out over the round. The boss is
    /// found as the front drafts and as the top moves, on the budget: no edge is asked twice, each limit
    /// short of it is spent and doesn't say that nothing stands there, and a stop is a stop.
    #[test]
    fn what_stands_over_a_round_is_looked_for_on_the_budget() {
        type Ask<'a> = &'a dyn Fn(&mut Look<'_>, &mut Budget) -> Result<Option<usize>, OffsetError>;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let plate = block([0.0; 3], [30.0, 20.0, 10.0], cx);
        let edge = plate.edges().find(|e| {
            let on = |p: Point3| p.y == 0.0 && p.z == 10.0;
            on(e.start().point()) && on(e.end().point())
        });
        let ask = scx_blend::BlendAsk {
            edges: vec![edge.unwrap().id()],
            size: scx_blend::Size::Radius(Length::from_mm(2.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let round = scx_blend::blend(&plate, &[ask], cx).unwrap().done.body;
        let boss = block([10.0, 1.0, 10.0], [5.0, 8.0, 4.0], cx);
        let body = solid_boolean(&round, &boss, BooleanOp::Union, cx)
            .unwrap()
            .body;
        let facing = |n: Vec3, at: f64| {
            let mut on = body.faces().filter(|f| {
                outward_plane(&body, f.id()).is_ok_and(|p| {
                    (p.outward - n).length() < 1e-9
                        && ((p.point - Point3::ORIGIN).dot(n) - at).abs() < 1e-9
                })
            });
            on.next().unwrap().id()
        };
        let (front, top) = (facing(-Vec3::Y, 0.0), facing(Vec3::Z, 10.0));
        let asks = [(top, Length::from_mm(1.0))];
        let drafts = |look: &mut Look<'_>, budget: &mut Budget| {
            let over = over_round(look, &BTreeSet::from([front]), budget)?;
            Ok(over.map(|(_, on)| on.unwrap().faces.len()))
        };
        let moves = |look: &mut Look<'_>, budget: &mut Budget| {
            let over = over_moved_round(look, &asks, budget)?;
            Ok(over.map(|(_, on, _)| on.unwrap().faces.len()))
        };
        let (stop, stopped) = (Stop::new(), Stop::new());
        stopped.set();
        for (ask, name) in [(&drafts as Ask<'_>, "draft"), (&moves, "move")] {
            let run = |look: &mut Look<'_>, grant: u64| {
                let mut budget = Budget::new(grant);
                (ask(look, &mut budget), budget.used())
            };
            let mut look = Look::of_nets(&body, &stop);
            let (found, whole) = run(&mut look, u64::MAX);
            assert_eq!(found, Ok(Some(5)), "{name}");
            assert!(whole > 0, "{name}");
            assert_eq!(run(&mut look, 0), (Ok(Some(5)), 0), "{name}");
            for grant in 0..whole {
                let (short, _) = run(&mut Look::of_nets(&body, &stop), grant);
                assert_eq!(short, Err(OffsetError::Exhausted), "{name}: {grant}");
            }
            let enough = run(&mut Look::of_nets(&body, &stop), whole);
            assert_eq!(enough, (Ok(Some(5)), whole), "{name}");
            let halted = run(&mut Look::of_nets(&body, &stopped), u64::MAX);
            assert_eq!(halted.0, Err(OffsetError::Stopped), "{name}");
        }
    }

    /// Short of budget at any step, the part comes off and goes back or the budget is what ends it:
    /// never an answer that the part does not come off.
    #[test]
    fn a_spent_budget_is_not_a_part_that_stays() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let plate = block([0.0, 0.0, 0.0], [10.0, 10.0, 2.0], cx);
        let boss = block([4.0, 4.0, 2.0], [2.0, 2.0, 2.0], cx);
        let body = solid_boolean(&plate, &boss, BooleanOp::Union, cx)
            .unwrap()
            .body;
        let faces: BTreeSet<FaceId> = body
            .faces()
            .filter(|f| f.bounding_box().is_some_and(|b| b.max().z > 2.5))
            .map(Face::id)
            .collect();
        let standing = Standing {
            origin: Point3::new(0.0, 0.0, 2.0),
            up: Vec3::Z,
            faces,
        };
        let taken = |limit: u64, lift: Length| {
            without(
                &body,
                &standing,
                lift,
                &mut PlainCx::with_budget(limit).cx(&doc),
                |b, cx| {
                    let (body, changes) = b.edit().finish(cx.doc).unwrap();
                    Ok(Done::new(body, changes, Report::<Offset>::empty(0)))
                },
            )
        };
        for lift in [0.0, 0.5].map(Length::from_mm) {
            let (mut spent, mut done) = (0, 0);
            // Every limit until it is enough, and on: a step that ends undecided does so for a few
            // alone.
            for limit in 0.. {
                match taken(limit, lift) {
                    Ok(Some(_)) => done += 1,
                    Err(OffsetError::Exhausted) => spent += 1,
                    other => panic!("{lift:?} at {limit}: {:?}", other.map(|d| d.is_some())),
                }
                if done == 64 {
                    break;
                }
            }
            assert!(spent > 0 && done > 0, "{spent} {done}");
        }
    }

    /// A stop before the first step or while the rest is worked on ends in [`OffsetError::Stopped`]:
    /// never an answer that the part does not come off.
    #[test]
    fn a_stop_is_not_a_part_that_stays() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let plate = block([0.0, 0.0, 0.0], [10.0, 10.0, 2.0], cx);
        let boss = block([4.0, 4.0, 2.0], [2.0, 2.0, 2.0], cx);
        let body = solid_boolean(&plate, &boss, BooleanOp::Union, cx)
            .unwrap()
            .body;
        let standing = Standing {
            origin: Point3::new(0.0, 0.0, 2.0),
            up: Vec3::Z,
            faces: body
                .faces()
                .filter(|f| f.bounding_box().is_some_and(|b| b.max().z > 2.5))
                .map(Face::id)
                .collect(),
        };
        for before in [true, false] {
            let stop = Stop::new();
            if before {
                stop.set();
            }
            let taken = without(
                &body,
                &standing,
                Length::ZERO,
                &mut PlainCx::new().cx_stopping(&doc, &stop),
                |b, cx| {
                    assert!(!before);
                    stop.set();
                    let (body, changes) = b.edit().finish(cx.doc).unwrap();
                    Ok(Done::new(body, changes, Report::<Offset>::empty(0)))
                },
            );
            assert!(matches!(taken, Err(OffsetError::Stopped)), "{before}");
        }
    }
}
