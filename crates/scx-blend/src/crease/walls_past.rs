// Written for solidcorex. Apache-2.0.
//! A curved end face carried on past the first piece of its chain (#3241).
//!
//! Each round of a chain has a region of its own, from one vertex to the next, and the curved end
//! face at the chain's end ends the region of the round it stands at ([`super::end_walls`]). That
//! face turns away from the edge as it is carried on over the blend. Over a wide blend, or a short
//! first piece, it passes the joint, and stands in the next round's region too. Left whole, that
//! region took what lies behind the end face as well: a step at the joint, and a body that checks.
//!
//! So each such face is followed from its round over the joints, and ends every region it comes to
//! through the section two rounds share.
//!
//! A turn can take a short piece before it away: from some distance off the edge on, the section at
//! the turn lies before the joint the piece starts at, and the rounds on either side of the piece
//! meet there. So a joint the wall does not come to is not the end of the way. The later rounds are
//! asked too, each by the section it shares with the last round the wall ended ([`met`]), as far as
//! that lies before the joints passed over.
//!
//! Past a turn it can come close to the edge again without
//! passing the joint. Nothing of the part ends there, so it cuts nothing.
//!
//! **A flat end** is carried on alike, whatever blend ends on it: a round on the tangent plane it asked for
//! ([`crate::SurfaceExtension::Tangent`], #3729), and a chamfer, or a round that is flat on a level face alone, at
//! a level nose (#4247). The plane ends
//! every region it comes to over a joint, as it would end the edge in one piece. Past a turn it may no
//! longer lead away from the edge ([`leads_away`]). Then it would take a whole strip of the next region as soon
//! as it touches the joint, a jump over the size, and may leave part of a picked edge sharp. So that
//! is refused by name ([`InsertError::EndPlaneStays`]), from the same depth on from which the plane cuts at all:
//! the resolution, less what rounding leaves open ([`reaches`]). Where the next piece turns, no separation along
//! it is computed, so it cannot be established that the plane leads away, and it is refused alike.
//! A blend by the rule before D166 ([`crate::EndStyle::AsBefore`]) keeps the body it had, the plane ending the
//! first piece only, and says so ([`Dropped`]).

use scx_brep::op::{Cx, Event};
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::tol::rounding_along;
use scx_num::vector3d::{Point3, Vec3};

use super::{
    Check, CreaseError, Cut, Round, at_end, end_hull, ended_on, half_of, in_one_piece, on_round,
    paid, unit,
};
use crate::EndStyle;
use crate::InsertError;
use crate::crease_end::EndWall;
use crate::overflow::RollWhy;
use crate::plan::Plan;

/// The steps of a search along one line: the last is `0.618^40`, under `1e-8`, of its length.
/// It is a search by numbers: where the depth is just the resolution it encloses nothing.
const STEPS: usize = 40;
/// The points such a search reads.
const READS: usize = STEPS + 4;

/// What ends a round at an open end and is carried on past the joints.
#[derive(Clone, Copy)]
#[expect(
    clippy::large_enum_variant,
    reason = "one for each open end of a chain, never many"
)]
pub(super) enum Carried {
    /// A curved end face.
    Wall(EndWall),
    /// The plane of a flat end ([`Cut::ledge`]), its unit normal into the blend's region.
    Flat(Plane),
}

impl Carried {
    /// What `cut`, a blend's at an open end, carries on: the curved end face, or the plane of a flat end.
    /// Any other cut is the end face's own plane or a joint's, and is not carried.
    fn of(cut: &Cut) -> Option<Self> {
        if let Some(wall) = cut.end_wall {
            return wall.foot().is_none().then_some(Self::Wall(wall));
        }
        if !cut.ledge {
            return None;
        }
        Some(Self::Flat((cut.at, unit(cut.normal)?)))
    }

    fn same(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Wall(a), Self::Wall(b)) => a.solid == b.solid && a.inside == b.inside,
            (Self::Flat(a), Self::Flat(b)) => a == b,
            _ => false,
        }
    }

    /// Whether it takes something of the section with these corners, `tol` deep or more. The section lies in
    /// the plane of `joint`, where lines along `d` are cut.
    fn stands_in(
        &self,
        section: &[Point3],
        (joint, d): (Plane, Vec3),
        tol: f64,
        pay: &mut impl FnMut(usize) -> Result<(), InsertError>,
    ) -> Result<bool, InsertError> {
        match self {
            Self::Wall(w) => stands_in(w, section, tol, pay),
            Self::Flat(p) => Ok(section.len() > 2 && reaches(*p, section, (joint, d), tol)),
        }
    }
}

/// How deep behind the plane the farthest point of `section` lies: under 0 where all lie before it.
fn depth((at, n): Plane, section: &[Point3]) -> f64 {
    section
        .iter()
        .map(|p| -(*p - at).dot(n))
        .fold(f64::NEG_INFINITY, f64::max)
}

/// Whether `section` reaches `tol` or more behind the plane. What rounding leaves open counts as reached: the
/// plane, the joint and the section are read off the body, and come out some roundings apart with the place of a
/// seam or the order of the picks. Read sharply, a depth of just the resolution was reached in one and not
/// in the other.
///
/// The rounding is that of two places parted along the plane's normal ([`rounding_along`], twice, as
/// [`scx_num::tol::least_apart_along`] has it), and that of the joint. A corner is where a line along `d` meets the
/// plane of `joint`. What the line and that plane are off by along the joint's normal moves the corner along `d`, by
/// as much over the cosine between the two, and so deeper by the share of `d` along `n`. That part counts the
/// places along the joint's normal: a plate far out along it is read as coarsely there, however near
/// the origin it lies along `n`.
fn reaches((at, n): Plane, section: &[Point3], (joint, d): (Plane, Vec3), tol: f64) -> bool {
    let mut most = [0.0_f64; 3];
    for p in section.iter().chain([&at, &joint.0]) {
        for (m, c) in most.iter_mut().zip(p.to_array()) {
            *m = m.max(c.abs());
        }
    }
    let off = |n: Vec3| 2.0 * rounding_along(n, most).mm();
    let doubt = (off(n) + off(joint.1) * d.dot(n).abs()) / d.dot(joint.1).abs();
    depth((at, n), section) >= tol - doubt
}

/// Whether the plane a blend ends on leads away from the next edge, which runs in the unit direction
/// `d` from the joint: it leaves every line of that edge's region for good. Running alike is no
/// leading away, to the rounding of the two directions.
fn leads_away((_, n): Plane, d: Vec3) -> bool {
    const ROUNDING: f64 = 1e-12;
    d.dot(n) > ROUNDING
}

/// A plane that ends a round at `end` and would go on past `joint`, where the rule before D166 drops it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Dropped {
    /// The edge past which it is dropped.
    pub(super) edge: EdgeId,
    /// Where the round ends on it.
    pub(super) end: VertexId,
    /// The far end of `edge`.
    pub(super) joint: VertexId,
    /// How deep it stands in the section there.
    pub(super) by: f64,
}

/// What [`passed`] finds.
pub(super) struct Passed {
    /// What ends the regions of rounds past its own, by round.
    pub(super) ends: Vec<Vec<Carried>>,
    /// The planes left off at a joint.
    pub(super) dropped: Vec<Dropped>,
}

/// The end walls that stand in the regions of rounds past their own, by round.
///
/// What a wall takes less deep than `tol`, the resolution, is nothing: the region stays whole, as it
/// does for a blend just too small to reach the wall.
///
/// Refused as [`RollWhy::Crowded`] where such a wall does not end that region alone: it stands on
/// the round's edge too, or the round turns. A plane past a turn it does not lead away from the next edge at,
/// or before a round that turns: [`InsertError::EndPlaneStays`].
// perf: a unit for each round, and as many again for each wall; then one search by arithmetic over a section
// for each joint a wall comes to and the next one, and a clip of four points for each after that; a chain of
// one round, or without a curved end face, pays the first only
pub(super) fn passed(
    (body, plan): (&Brep, &Plan),
    rounds: &[Round],
    ends_of: &[[Option<Cut>; 2]],
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Check<Passed>, InsertError> {
    let mut pay = |units: usize| -> Result<(), InsertError> {
        stop.check()?;
        Ok(budget.charge(units as u64)?)
    };
    pay(rounds.len())?;
    let mut out = vec![Vec::new(); rounds.len()];
    let mut dropped = Vec::new();
    for (i, (r, cuts)) in rounds.iter().zip(ends_of).enumerate() {
        // (a turned round's wall is carried on by [`super::carry_wall_on`])
        if r.turned.is_some() {
            continue;
        }
        for ((k, cut), &start) in cuts.iter().enumerate().zip(&r.ends) {
            let Some(wall) = cut.and_then(|c| Carried::of(&c)) else {
                continue;
            };
            // the wall stands where the rounds end
            pay(rounds.len())?;
            if beyond(rounds, (i, k)).is_some() {
                continue;
            }
            let mut at = (i, 1 - k);
            // the last round the wall ends, with its end the wall comes from
            let mut from = (r, start);
            // the joints on the way that the wall does not come to
            let mut clear: Vec<Plane> = Vec::new();
            for _ in 1..rounds.len() {
                pay(rounds.len() + clear.len())?;
                let Some(next) = beyond(rounds, at) else {
                    break;
                };
                let (Some(o), Some(&v)) = (rounds.get(next.0), r_end(rounds, next)) else {
                    break;
                };
                let Some(ours) = ends_of.get(next.0) else {
                    break;
                };
                // the same face stands at the chain's other end, and ends that region there
                let same = |w: &Carried| w.same(&wall);
                if (ours.iter())
                    .filter_map(|c| Carried::of(c.as_ref()?))
                    .any(|w| same(&w))
                {
                    break;
                }
                let Some(part) = Part::of(o, v, ours, next.1) else {
                    // a round that turns: only the section it starts at is known
                    let near = rounds
                        .get(at.0)
                        .zip(r_end(rounds, at))
                        .zip(ends_of.get(at.0))
                        .and_then(|((a, &v), cuts)| Part::of(a, v, cuts, at.1));
                    let Some(near) = near else {
                        break;
                    };
                    let section = before(&near.near, &clear);
                    if wall.stands_in(&section, (near.joint, near.d), tol, &mut pay)? {
                        let Carried::Flat(p) = wall else {
                            return Ok(Err(RollWhy::Crowded { vertex: v }));
                        };
                        if !by_the_old_rule(plan, (r.edge, start)) {
                            return Err(InsertError::EndPlaneStays {
                                edge: o.edge,
                                joint: v,
                                end: start,
                                most: None,
                            });
                        }
                        dropped.push(Dropped {
                            edge: from.0.edge,
                            end: start,
                            joint: v,
                            by: depth(p, &section),
                        });
                    }
                    break;
                };
                at = (next.0, 1 - next.1);
                // past a round it does not come to, where the ended one and this one meet
                let shared = if clear.is_empty() {
                    None
                } else {
                    met(from, (o, v), tol)
                };
                let own = shared.is_none();
                let (near, joint, along) = shared.unwrap_or((part.near, part.joint, part.d));
                let section = before(&near, &clear);
                if !wall.stands_in(&section, (joint, along), tol, &mut pay)? {
                    clear.push(joint);
                    continue;
                }
                match &wall {
                    Carried::Wall(w) => {
                        pay(READS)?;
                        if !part.ended_by(w, body, o, tol) {
                            return Ok(Err(RollWhy::Crowded { vertex: v }));
                        }
                    }
                    Carried::Flat(p) if by_the_old_rule(plan, (r.edge, start)) => {
                        dropped.push(Dropped {
                            edge: from.0.edge,
                            end: start,
                            joint: v,
                            by: depth(*p, &section),
                        });
                        break;
                    }
                    Carried::Flat(p) => {
                        // how far the joint itself is before the plane
                        let clear_by = body.vertex(v).map(|x| (x.point() - p.0).dot(p.1));
                        if !(leads_away(*p, part.d) && clear_by.is_some_and(|c| c > 0.0)) {
                            // the section grows from the joint with the size
                            let most = (clear_by.filter(|&c| own && clear.is_empty() && c > 0.0))
                                .zip(one_size(o))
                                .map(|(c, size)| size * c / (c + depth(*p, &section)));
                            return Err(InsertError::EndPlaneStays {
                                edge: o.edge,
                                joint: v,
                                end: start,
                                most,
                            });
                        }
                    }
                }
                clear.clear();
                from = (o, v);
                if let Some(slot) = out.get_mut(next.0)
                    && !slot.iter().any(same)
                {
                    slot.push(wall);
                }
            }
        }
    }
    Ok(Ok(Passed { ends: out, dropped }))
}

/// The one size `r` has all along, a round's radius or an equal chamfer's distance. `None` for a law's
/// round, and for a chamfer of two sizes.
fn one_size(r: &Round) -> Option<f64> {
    if r.taper.is_some() {
        return None;
    }
    r.circle.map(|(_, radius)| radius).or(r.equal_chamfer)
}

/// Whether the end of the blend of an edge at a vertex keeps the rule before D166.
fn by_the_old_rule(plan: &Plan, at: (EdgeId, VertexId)) -> bool {
    plan.style_at(at) == EndStyle::AsBefore
}

/// `made`, the region of `r` and the face of it on the round, ended on `walls` too.
pub(super) fn end(
    made: (Brep, FaceId),
    walls: &[Carried],
    (r, body): (&Round, &Brep),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    let (mut w, mut round) = made;
    let tol = cx.doc.resolution().approx().mm();
    let short = RollWhy::Short { edge: r.edge };
    for e in walls {
        w = match e {
            Carried::Wall(e) => match ended_on(&w, e, body, budget, cx)? {
                Ok(w) => w,
                Err(why) => return Ok(Err(why)),
            },
            Carried::Flat(p) => match before_plane(&w, *p, budget, cx)? {
                Some(w) => w,
                None => return Ok(Err(short)),
            },
        };
        if !in_one_piece(&w, budget, cx.stop)? {
            return Ok(Err(short));
        }
        let left = w.faces().find(|f| on_round(r, f.surface(), tol));
        let Some(left) = left else {
            return Ok(Err(short));
        };
        round = left.id();
    }
    Ok(Ok((w, round)))
}

/// `w` on the side of the plane its normal points to. `None` for a region without a box.
///
/// # Errors
///
/// The Boolean's; a spent budget and a stop as themselves, whichever step met them.
// perf: a unit for each corner and face of the half-space and for each face and edge of the region, whose box is
// read, then one Boolean, for each piece a plane ends past a joint
fn before_plane(
    w: &Brep,
    (at, n): Plane,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, CreaseError> {
    /// The corners and the faces of the half-space's box.
    const BOX: usize = 8 + 6;
    cx.trace.event(Event::Phase(FLAT_END));
    cx.stop.check().map_err(|_| CreaseError::Stopped)?;
    let read = BOX + w.faces().len() + w.edges().len();
    budget.charge(read as u64).map_err(CreaseError::Exhausted)?;
    let far = |b: scx_num::extent3d::Extent3d| {
        (b.corners().iter().map(|q| (*q - at).length())).fold(0.0, f64::max)
    };
    // any direction in the plane does
    let side = if n.z.abs() < 0.5 { Vec3::Z } else { Vec3::X };
    let Some((far, along)) = w.bounding_box().map(far).zip(unit(n.cross(side))) else {
        return Ok(None);
    };
    let cut = |cx: &mut Cx<'_>| half_of(w, at, n, along, 1.0 + 2.0 * far, cx);
    let made = paid(budget, cx, cut).map_err(|e| match e.kind() {
        ErrorKind::Cancelled => CreaseError::Stopped,
        ErrorKind::Exhausted => CreaseError::Exhausted(Exhausted {
            limit: budget.limit(),
        }),
        _ => e,
    })?;
    cx.trace.event(Event::Phase("crease.flat_end.cut"));
    Ok(Some(made))
}

/// The phase a region's cut at a blend's flat end begins with.
const FLAT_END: &str = "crease.flat_end";

/// An end of a round: the round's index, and which of its ends.
type End = (usize, usize);

fn r_end(rounds: &[Round], (i, k): End) -> Option<&VertexId> {
    rounds.get(i)?.ends.get(k)
}

/// The one other round's end at the vertex of `at`, of its chain or past a turn, whose two sides are
/// chains of their own. `None` at an open end, and at a corner of more rounds.
fn beyond(rounds: &[Round], at: End) -> Option<End> {
    let v = r_end(rounds, at)?;
    let mut met = rounds.iter().enumerate().flat_map(|(j, o)| {
        (0..2)
            .filter(move |&m| j != at.0 && o.ends.get(m) == Some(v))
            .map(move |m| (j, m))
    });
    let next = met.next()?;
    met.next().is_none().then_some(next)
}

/// A plane by a point of it and its normal.
type Plane = (Point3, Vec3);

/// The part of the convex `section` before every plane of `joints`.
fn before(section: &[Point3; 4], joints: &[Plane]) -> Vec<Point3> {
    let whole = section.to_vec();
    joints.iter().fold(whole, |s, &(at, n)| clip(&s, at, -n))
}

/// Where the straight rounds `a` and `b` would meet if every round between them were gone: the corners
/// of the section they share, its plane, the normal into `b`, and the direction of `a`, along which the corners
/// were cut. Each comes with its end nearer to where the chain starts.
///
/// The plane is that of a mitre, through the point the two edges' lines have in common. `None` where
/// the edges run alike or miss each other, and where the two sections do not agree in that plane, as
/// those of two sizes.
fn met(
    (a, from_a): (&Round, VertexId),
    (b, from_b): (&Round, VertexId),
    tol: f64,
) -> Option<([Point3; 4], Plane, Vec3)> {
    let ((da, ha), (db, hb)) = (end_hull(a, from_a)?, end_hull(b, from_b)?);
    let across = da.cross(db);
    let square = across.dot(across);
    let along = unit(across)?;
    let gap = b.start - a.start;
    // the lines run through each other
    if gap.dot(along).abs() > tol {
        return None;
    }
    let at = a.start + da * (gap.cross(db).dot(across) / square);
    let n = unit(da + db)?;
    let cut = |start: Point3, d: Vec3, hull: [Vec3; 4]| {
        hull.map(|q| start + meets((start, d), q, (at, n)))
    };
    let (ours, theirs) = (cut(a.start, da, ha), cut(b.start, db, hb));
    let agree = |p: &Point3| theirs.iter().any(|q| (*p - *q).length() <= tol);
    ours.iter().all(agree).then_some((ours, (at, n), da))
}

/// Where the line along `d` through the point `q` off `start` meets the plane, as an offset from `start`: the
/// places are subtracted first, so nothing is rounded at the size of how far out they lie but those two.
fn meets((start, d): (Point3, Vec3), q: Vec3, (at, n): Plane) -> Vec3 {
    q + d * (((at - start) - q).dot(n) / d.dot(n))
}

/// The region of a straight round, between the planes it is cut at.
struct Part {
    /// The direction along the edge from the end the wall comes from.
    d: Vec3,
    /// The corners of the hull of its sections: at that end, and at the other.
    near: [Point3; 4],
    far: [Point3; 4],
    /// The plane of the section at that end, its normal into the region.
    joint: Plane,
}

impl Part {
    /// The region of `r` cut by `cuts`, from its end `v`, the `k`th. `None` for a round that turns.
    fn of(r: &Round, v: VertexId, cuts: &[Option<Cut>; 2], k: usize) -> Option<Self> {
        if r.turned.is_some() {
            return None;
        }
        let (d, hull) = end_hull(r, v).unwrap_or_else(|| {
            let (d, [a, b], _) = at_end(r, v);
            (d, [Vec3::new(0.0, 0.0, 0.0), a, b, b])
        });
        let start = r.start;
        let on = |k: usize| -> Option<[Point3; 4]> {
            let c = cuts.get(k)?.as_ref()?;
            let cut = |q| start + meets((start, d), q, (c.at, c.normal));
            (d.dot(c.normal) != 0.0).then(|| hull.map(cut))
        };
        let c = cuts.get(k)?.as_ref()?;
        let into = if d.dot(c.normal) < 0.0 {
            -c.normal
        } else {
            c.normal
        };
        Some(Self {
            d,
            near: on(k)?,
            far: on(1 - k)?,
            joint: (c.at, into),
        })
    }

    /// Whether `wall` ends the region at its near end alone: the edge runs clear of it, and no line
    /// of the region meets it again on the way to the far end.
    fn ended_by(&self, wall: &EndWall, body: &Brep, r: &Round, tol: f64) -> bool {
        if !wall.is_capped() {
            let all: Vec<Point3> = self.near.iter().chain(&self.far).copied().collect();
            if !wall.solid.within(&all) {
                return false;
            }
        }
        let [Some(p), Some(q)] = r.ends.map(|v| body.vertex(v).map(scx_brep::Vertex::point)) else {
            return false;
        };
        if wall.inside {
            return [p, q].iter().all(|&p| out_of(wall, p) <= tol)
                && self
                    .far
                    .iter()
                    .all(|&p| wall.solid.chord(p, self.d).is_some_and(|[_, hi]| hi > 0.0));
        }
        least(0.0, 1.0, |x| out_of(wall, p + (q - p) * x)) >= -tol
    }
}

/// How far `p` stands out of the solid behind `wall` ([`crate::crease_end::EndSolid::off_along`]).
fn out_of(wall: &EndWall, p: Point3) -> f64 {
    let (_, d, _) = wall.lines();
    wall.solid.off_along(p, d).unwrap_or(f64::INFINITY)
}

/// Whether `wall` takes something of the section with these corners, `tol` deep or more: as
/// [`ended_on`] ends a region, the solid on this side of a crease, the plane beyond it.
fn stands_in(
    wall: &EndWall,
    section: &[Point3],
    tol: f64,
    pay: &mut impl FnMut(usize) -> Result<(), InsertError>,
) -> Result<bool, InsertError> {
    let below = |poly: &[Point3], at: Point3, up: Vec3| {
        poly.len() > 2 && poly.iter().any(|p| (*p - at).dot(up) <= -tol)
    };
    let Some(c) = wall.crease() else {
        return solid_in(wall, section, tol, pay);
    };
    let past = clip(section, c.at, c.beyond);
    Ok(solid_in(wall, &clip(section, c.at, -c.beyond), tol, pay)?
        || (c.both && solid_in(wall, &past, tol, pay)?)
        || match c.then {
            Some((at, up)) => {
                below(&clip(&past, at, -c.beyond), c.at, c.up)
                    || below(&clip(&past, at, c.beyond), at, up)
            }
            None => below(&past, c.at, c.up),
        })
}

/// Whether the solid behind `wall` takes something of the convex polygon `poly`.
///
/// How far a point is out of a convex solid is a convex function of the point. So where the region
/// is kept inside, the polygon's corners decide; where it is kept outside, the least over the
/// polygon does, found by one search within another, as the least along each line across a triangle
/// is convex in turn. That search is paid for as it is asked: a unit for each point it reads.
fn solid_in(
    wall: &EndWall,
    poly: &[Point3],
    tol: f64,
    pay: &mut impl FnMut(usize) -> Result<(), InsertError>,
) -> Result<bool, InsertError> {
    let [first, rest @ ..] = poly else {
        return Ok(false);
    };
    if poly.len() < 3 {
        return Ok(false);
    }
    let mut corners = poly.iter().map(|&p| out_of(wall, p));
    if wall.inside {
        return Ok(corners.any(|o| o >= tol));
    }
    // a band's depth is not known everywhere: the Boolean finds what it takes
    if corners.any(|o| o <= -tol || o.is_infinite()) {
        return Ok(true);
    }
    for (a, b) in rest.iter().zip(rest.iter().skip(1)) {
        pay(READS * READS)?;
        if deepest(|s, t| out_of(wall, on_triangle([*first, *a, *b], s, t))) <= -tol {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The convex polygon `poly` on the side of the plane through `at` that `n` points to.
fn clip(poly: &[Point3], at: Point3, n: Vec3) -> Vec<Point3> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (p, q) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        let (a, b) = ((*p - at).dot(n), (*q - at).dot(n));
        if a >= 0.0 {
            out.push(*p);
        }
        if (a > 0.0 && b < 0.0) || (a < 0.0 && b > 0.0) {
            out.push(*p + (*q - *p) * (a / (a - b)));
        }
    }
    out
}

/// The point `s` along the first side of a triangle and `t` along the second, from its first corner.
fn on_triangle([p, a, b]: [Point3; 3], s: f64, t: f64) -> Point3 {
    p + (a - p) * s + (b - p) * t
}

/// The least of the convex `f(s, t)` over the triangle `s >= 0`, `t >= 0`, `s + t <= 1`.
fn deepest(f: impl Fn(f64, f64) -> f64) -> f64 {
    least(0.0, 1.0, |s| least(0.0, 1.0 - s, |t| f(s, t)))
}

/// The least of the convex `f` over `[lo, hi]`, by golden sections.
fn least(mut lo: f64, mut hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    const R: f64 = 0.618_033_988_749_894_9;
    let mut best = f(lo).min(f(hi));
    let (mut a, mut b) = (hi - R * (hi - lo), lo + R * (hi - lo));
    let (mut fa, mut fb) = (f(a), f(b));
    for _ in 0..STEPS {
        best = best.min(fa).min(fb);
        if fa <= fb {
            (hi, b, fb) = (b, a, fa);
            a = hi - R * (hi - lo);
            fa = f(a);
        } else {
            (lo, a, fa) = (a, b, fb);
            b = lo + R * (hi - lo);
            fb = f(b);
        }
    }
    best.min(fa).min(fb)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The least of a cone over a triangle, inside it, on a side and at a corner.
    #[test]
    fn the_deepest_point_of_a_triangle_is_found() {
        let at = |x: f64, y: f64| deepest(|s, t| (s - x).abs().max((t - y).abs()));
        assert!(at(0.3, 0.2) < 1e-7);
        assert!(at(0.0, 0.7) < 1e-7);
        assert!((at(1.0, 1.0) - 0.5).abs() < 1e-7);
        assert!((at(-1.0, 0.5) - 1.0).abs() < 1e-7);
    }

    #[test]
    fn a_polygon_is_clipped_to_a_side() {
        let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let square = [p(0.0, 0.0), p(2.0, 0.0), p(2.0, 2.0), p(0.0, 2.0)];
        let x = Vec3::new(1.0, 0.0, 0.0);
        let half = clip(&square, p(0.5, 0.0), x);
        assert_eq!(half, [p(0.5, 0.0), p(2.0, 0.0), p(2.0, 2.0), p(0.5, 2.0)]);
        assert_eq!(clip(&square, p(0.0, 0.0), x).len(), 4);
        assert!(clip(&square, p(3.0, 0.0), x).is_empty());
    }

    /// Sets the stop where a phase begins.
    struct StopAt<'a>(&'a Stop, &'static str);

    impl scx_brep::op::Trace for StopAt<'_> {
        fn event(&self, event: Event) {
            if event == Event::Phase(self.1) {
                self.0.set();
            }
        }
    }

    /// The cut at a flat end is paid whole, on what the budget has left: with one unit less than it takes, or
    /// any less, it ends as a spent budget, and two of them one after the other are held to one balance. A stop
    /// before it, or as it begins, comes out as a stop.
    #[test]
    fn the_cut_at_a_flat_end_is_paid() {
        let doc = scx_brep::Document::default();
        let settings = scx_brep::op::Settings::new();
        let size = [scx_num::units::Length::from_mm(10.0); 3];
        let cube = scx_testkit::bodies::made::block(&scx_num::frame::Frame::WORLD, size, &doc);
        let cube = cube.unwrap().body;
        let n = unit(Vec3::new(1.0, 0.5, 0.0)).unwrap();
        let ends = cube.bounding_box().unwrap().corners();
        let middle = ends[0] + (ends[7] - ends[0]) * 0.5;
        let run = |planes: &[Plane], grant: u64, stop: &Stop, trace: &dyn scx_brep::op::Trace| {
            let mut scratch = scx_brep::op::Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, trace);
            let mut budget = Budget::new(grant);
            let mut cut = |w: Brep, p: &Plane| before_plane(&w, *p, &mut budget, &mut cx);
            let made = (planes.iter()).try_fold(cube.clone(), |w, p| cut(w, p).map(Option::unwrap));
            (made, budget.used())
        };
        let none = &scx_brep::op::NoTrace;
        let planes = [(middle, n), (middle + n * 2.0, n)];
        let (made, one) = run(&planes[..1], u64::MAX, &Stop::new(), none);
        assert_eq!(made.unwrap().faces().len(), 6);
        let (made, both) = run(&planes, u64::MAX, &Stop::new(), none);
        made.unwrap();
        // the half-space's box, the six faces and twelve edges of the cube, and a Boolean on top
        assert!(one > 14 + 18 && both > one + 14 + 18, "{one}, {both}");
        for (planes, whole) in [(&planes[..1], one), (&planes[..], both)] {
            assert!(run(planes, whole, &Stop::new(), none).0.is_ok());
            for grant in 0..whole {
                let (made, used) = run(planes, grant, &Stop::new(), none);
                let limit = match made {
                    Err(CreaseError::Exhausted(e)) => e.limit,
                    made => panic!("{grant} of {whole}: {:?}", made.map(|_| ())),
                };
                assert!(limit == grant && used > grant, "{used} of {grant}");
            }
        }
        let set = Stop::new();
        set.set();
        let (made, used) = run(&planes, u64::MAX, &set, none);
        assert!(matches!(made, Err(CreaseError::Stopped)) && used == 0);
        let stop = Stop::new();
        let (made, _) = run(&planes, u64::MAX, &stop, &StopAt(&stop, FLAT_END));
        assert!(matches!(made, Err(CreaseError::Stopped)));
    }

    /// A round between two others is used up: the section the two share comes with the direction of the first, along
    /// which its corners were cut, whichever of them comes first. The first runs along x to (2, 0), the second
    /// from (2.1, 0.02) at a slope of a half, so their lines meet at (2.06, 0).
    #[test]
    fn a_shared_section_comes_with_the_first_rounds_direction() {
        let doc = scx_brep::Document::default();
        let size = [scx_num::units::Length::from_mm(10.0); 3];
        let cube = scx_testkit::bodies::made::block(&scx_num::frame::Frame::WORLD, size, &doc);
        let cube = cube.unwrap().body;
        let edge = cube.edges().next().unwrap();
        let ends = edge.ends();
        let faces = [cube.faces().next().unwrap().id(); 2];
        let slope = unit(Vec3::new(2.0, 1.0, 0.0)).unwrap();
        let round = |start: Point3, dir: Vec3, r: f64| Round {
            chain: 0,
            edge: edge.id(),
            ask: 0,
            start,
            dir,
            feet: [Vec3::Z.cross(dir) * r, Vec3::Z * r],
            circle: None,
            equal_chamfer: None,
            ends,
            faces,
            blend: None,
            turned: None,
            walls: [None, None],
            taper: None,
            off: [false; 2],
            floors: [None; 2],
            note: None,
            arcs: Vec::new(),
            across: Vec::new(),
            beside: Vec::new(),
            landed: Default::default(),
        };
        for r in [0.5, 0.7, 0.76] {
            let first = round(Point3::new(0.0, 0.0, 0.0), Vec3::X, r);
            let last = round(Point3::new(2.1, 0.02, 0.0), slope, r);
            // each from the end the wall comes from; back again both run the other way
            let there = met((&first, ends[0]), (&last, ends[0]), 1e-5).unwrap();
            let back = met((&last, ends[1]), (&first, ends[1]), 1e-5).unwrap();
            for ((corners, (at, n), along), a, sign) in [(there, &first, 1.0), (back, &last, -1.0)]
            {
                assert_eq!(along, a.dir * sign, "{r}");
                assert!(
                    (at - Point3::new(2.06, 0.0, 0.0)).length() < 1e-12,
                    "{at:?}"
                );
                let hull = end_hull(a, ends[0]).unwrap().1;
                for (p, q) in corners.iter().zip(hull) {
                    assert!((*p - at).dot(n).abs() < 1e-12, "{r}: {p:?}");
                    assert!(
                        (*p - a.start - q).cross(along).length() < 1e-12,
                        "{r}: {p:?}"
                    );
                }
            }
        }
    }

    /// The corners of a section cut along `d` slide with the rounding of the joint's plane, which lies far out along
    /// its own normal here and not along the end plane's: just the resolution deep is reached at every
    /// distance, and a depth clear of the rounding is read as it is, either way.
    #[test]
    fn a_joint_far_out_along_its_normal_is_in_doubt() {
        const TOL: f64 = 1e-5;
        let (n, d) = (Vec3::X, Vec3::new(-0.6, 0.8, 0.0));
        for far in [
            0.0,
            1000.0,
            4096.0,
            8192.0,
            20_000.0,
            100_000.0,
            1_048_576.0,
        ] {
            for sign in [1.0, -1.0] {
                let start = Point3::new(1.25, sign * far, 0.0);
                let joint = (start, Vec3::Y);
                let end = (Point3::new(0.0, sign * far, 0.0), n);
                // the corner off `start` by `r (-0.8, -0.6)` comes to lie `1.25 (r - 1)` behind the end
                let reached = |by: f64| {
                    let r = 1.0 + by / 1.25;
                    let (q, up) = (Vec3::new(-0.8, -0.6, 0.0) * r, Vec3::Z * r);
                    let hull = [Vec3::new(0.0, 0.0, 0.0), q, up, q + up];
                    let section = hull.map(|q| start + meets((start, d), q, joint));
                    reaches(end, &section, (joint, d), TOL)
                };
                assert!(reached(TOL), "{far}");
                assert!(reached(TOL * (1.0 + 2e-8)), "{far}");
                assert!(reached(TOL * 1.01), "{far}");
                assert!(!reached(TOL * 0.99), "{far}");
            }
        }
    }

    /// A section just the resolution deep behind a plane is reached, wherever rounding puts it, near the origin
    /// and far from it; a millionth of the resolution less is not.
    #[test]
    fn a_depth_in_doubt_is_reached() {
        const TOL: f64 = 1e-5;
        for far in [0.0, 1000.0] {
            for turn in 0..360 {
                let (s, c) = scx_num::fmath::sin_cos(f64::from(turn).to_radians());
                let n = Vec3::new(c, s, 0.0);
                let across = Vec3::new(-s, c, 0.0);
                let at = Point3::new(far, -far, 3.0);
                let deep = |by: f64| {
                    let p = at - n * by;
                    [p, p + across + n * 2.0, p + Vec3::Z + n]
                };
                let reached = |by: f64| reaches((at, n), &deep(by), ((at, across), across), TOL);
                assert!(reached(TOL), "{far}, {turn}");
                assert!(reached(TOL * 1.000_01), "{far}, {turn}");
                assert!(!reached(TOL * 0.999_99), "{far}, {turn}");
                assert!(!reached(-1.0), "{far}, {turn}");
            }
        }
    }
}
