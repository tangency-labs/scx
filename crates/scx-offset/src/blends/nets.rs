// Written for solidcorex. Apache-2.0.
//! Rounds stored as NURBS nets and asked themselves (row `PF9872`), read as the pin's
//! `OffsetFacesExecutive::picked_rounds` and `with_rounds_at_their_ends` read them: its
//! `identify_fillet` takes a net's round as it takes a cylinder's.
//!
//! The offset surface of a round keeps the round's axis, so moved without both the faces it rolls
//! on it stops short of one and passes through the other. As a cylinder is ([`super::picked`]),
//! such a net is taken off and made again on the moved edge at the radius it is dragged to. The
//! rounds that end on it, and those that end on them, come off with it whatever their sizes, and
//! go back mitred: an asked one at its own new radius, the others at theirs.
//!
//! Whether a face is a round is told by the body, before anything moves
//! ([`scx_local::blend::identify`]): tangent to its two supports along its rails, its ribs arcs of
//! one radius. The reading is at samples, so the result owes [`Owed::FilletRibs`].
//!
//! [`Owed::FilletRibs`]: scx_num::cert::Owed::FilletRibs

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, Face, FaceId};
use scx_local::blend::Recognised;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::corner_turns::pay;
use super::cuts::Meet;
use super::{
    AskSize, BlendWhy, Carried, OffsetError, Route, at_an_angle, cuts, flat_opening, identified,
    normal_at_middle, parted, rail_middle, rail_normal, unsupported,
};
use crate::margin::outward_sign;
use crate::round_left::Left;

/// A net read as a round between two faces that meet at an angle.
#[derive(Debug, Clone, Copy)]
struct Round {
    supports: [FaceId; 2],
    radius: f64,
    /// One of a chain of net rounds of its radius.
    chained: bool,
    /// Beside a face in pieces ([`parted`]): each support is one of its pieces.
    split: bool,
}

/// Over the 5 degrees within which `identify` proves a rail tangent all along, with room for the
/// zone at a corner.
const RAIL_DEG: f64 = 6.0;

/// The nets read so far; `None` for one that is no such round.
type Read = BTreeMap<FaceId, Option<Round>>;

/// The net rounds among `asked` that are picks, each with the rounds that end on it, to come off
/// and go back in one blend; and the net rounds that end on each other where one of them rolls on
/// an asked face, which follow it at their own radii (moved as faces the rounds stood still and
/// the asked face stepped). Empty where there is neither.
///
/// A net asked with both the faces it rolls on by its own distance is none: the three offsets are
/// tangent again, so it moves as a face, unless it ends on a pick and comes off with it.
///
/// Nor is a round the join keeps on a flat end that stays ([`crate::round_end::fixed_caps`], row
/// `PF4279`): the round at the end of a thread whose flanks move with it. They run out through
/// it, so it can't come off alone, and its offset slid along its axis is tangent to both faces.
/// The pin tries that route first too (`try_prepared_screw_offset`, before `picked_rounds`).
///
/// **Cost.** `identify`'s sampled test on each asked net and each net beside an asked face, and on
/// each net across the ends of those that come off, but on none that [`may_roll`] rules out. perf:
/// a net round alone beside a moved face is identified here and again by [`super::sampled`]. A body
/// with no such net costs a look at each edge of the asked faces.
///
/// # Errors
///
/// - [`BlendWhy::Distance`]: a face the round rolls on is asked by another distance.
/// - [`BlendWhy::Chain`]: a round that is no net ends on a pick, or is met by one.
/// - [`BlendWhy::Supports`]: a round on more than two faces, not the pieces of two supports, where it
///   and they do not all move alike; or one beside a face in pieces that would come off with others.
/// - Those of [`scx_local::blend::identify`].
pub(super) fn picked(
    body: &Brep,
    asked: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Carried>, OffsetError> {
    let mut read: Read = BTreeMap::new();
    let mut taken: BTreeSet<FaceId> = BTreeSet::new();
    let mut out: Vec<Carried> = Vec::new();
    // read once there is a round to ask about
    let mut kept: Option<BTreeSet<FaceId>> = None;
    // the asked nets, then those beside an asked face
    let beside: BTreeSet<FaceId> = asked
        .keys()
        .filter_map(|&f| body.face(f))
        .flat_map(|x| x.uses().flat_map(|u| u.edge().fins()))
        .map(|n| n.face)
        .filter(|n| !asked.contains_key(n))
        .collect();
    for f in asked.keys().copied().chain(beside) {
        if taken.contains(&f) {
            continue;
        }
        let Some(first) = round(body, f, asked, &mut read, cx)? else {
            continue;
        };
        let on_cap = kept.get_or_insert_with(|| {
            let by = asked.iter().map(|(&g, d)| (g, d.mm())).collect();
            crate::round_end::fixed_caps(body, &by)
                .into_keys()
                .collect()
        });
        if on_cap.contains(&f) {
            continue;
        }
        let follows = match asked.get(&f) {
            Some(&d) => {
                if d.mm() == 0.0 || both_asked(first, d, asked) {
                    continue;
                }
                false
            }
            // one that only ends on an asked face stays
            None if first.supports.iter().any(|s| asked.contains_key(s)) => true,
            None => continue,
        };
        let mut group = vec![(f, first)];
        taken.insert(f);
        let mut next = 0;
        while let Some(&(g, r)) = group.get(next) {
            next += 1;
            for n in at_its_ends(body, g, r) {
                if taken.contains(&n) || on_cap.contains(&n) {
                    continue;
                }
                let Some(face) = body.face(n) else { continue };
                if matches!(face.surface(), Surface::Nurbs(_)) {
                    // a round with this end no rail of its own
                    if let Some(other) = round(body, n, asked, &mut read, cx)?
                        && !other.supports.contains(&g)
                        && !(other.split && goes_whole(other, n, asked))
                    {
                        taken.insert(n);
                        group.push((n, other));
                    }
                } else if !matches!(face.surface(), Surface::Plane(_))
                    && let Recognised::Found(chain) = identified(body, n, cx)?
                    && !chain
                        .faces()
                        .iter()
                        .zip(chain.supports())
                        .any(|(&c, on)| c == n && on.contains(&g))
                {
                    return Err(unsupported(n, BlendWhy::Chain));
                }
            }
        }
        let linked = group.len() > 1;
        // a round that comes off with others would take the split with it
        if let Some((g, _)) = group.iter().find(|(_, r)| linked && r.split) {
            return Err(unsupported(*g, BlendWhy::Supports));
        }
        // A round alone beside a moved face is followed by [`super::sampled`]. So is one that ends
        // on rounds of other sizes, where none of them rolls on a moved face: they stay, and it
        // goes back up to them.
        let rolls = |r: &Round| r.supports.iter().any(|s| asked.contains_key(s));
        if follows
            && !first.split
            && group.iter().all(|(_, r)| !r.chained)
            && group.iter().filter(|(_, r)| rolls(r)).count() == 1
        {
            continue;
        }
        for (g, r) in group {
            out.push(carried(body, g, r, (asked, linked), cx)?);
        }
    }
    Ok(out)
}

/// The normals of faces at the middles of their edges, a face read once.
#[derive(Default)]
struct Middles(BTreeMap<FaceId, BTreeMap<EdgeId, Option<Vec3>>>);

impl Middles {
    /// For each face across an edge of `f`, whether the two are smooth with each other in the middle of
    /// every edge they share, within the pin's tangency. A middle that is not read is not smooth.
    ///
    /// # Errors
    ///
    /// A stop or a spent budget: a unit for each use read and each fin.
    fn smooth(
        &mut self,
        body: &Brep,
        f: FaceId,
        balance: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<BTreeMap<FaceId, bool>, OffsetError> {
        let mut out = BTreeMap::new();
        for u in body.face(f).into_iter().flat_map(Face::uses) {
            for g in u.edge().fins().map(|n| n.face) {
                pay(balance, cx)?;
                if g == f {
                    continue;
                }
                let e = u.edge().id();
                let (m, n) = (
                    self.at(body, f, e, balance, cx)?,
                    self.at(body, g, e, balance, cx)?,
                );
                let along = m.zip(n).is_some_and(|(m, n)| !at_an_angle([m, n]));
                *out.entry(g).or_insert(true) &= along;
            }
        }
        Ok(out)
    }

    fn at(
        &mut self,
        body: &Brep,
        f: FaceId,
        e: EdgeId,
        balance: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Vec3>, OffsetError> {
        if let Some(of) = self.0.get(&f) {
            return Ok(of.get(&e).copied().flatten());
        }
        let mut of = BTreeMap::new();
        if let Some(face) = body.face(f) {
            for u in face.uses() {
                pay(balance, cx)?;
                of.insert(u.edge().id(), normal_at_middle(face, u));
            }
        }
        let found = of.get(&e).copied().flatten();
        self.0.insert(f, of);
        Ok(found)
    }
}

/// The net rounds of a body offset whole that meet in mitres, two of them on a curved wall both roll
/// on, as [`super::mitred`] takes such rings where they are tori (rounds between a ball and the walls of
/// a duct, all on spline copies, issue 2830): moved in place two of them only touch where they end on
/// that wall. Each goes back at its own radius once offset. A group is left where it is when a face
/// beside its ends is smooth with one of it, or is a round that is no net or is not read, or where one of it, or a
/// face it rolls on, is not asked at the distance of the others.
///
/// **Cost.** perf: two normals for each edge of an asked net, and `identify`'s sampled test on those nets
/// alone that meet another at an angle beside a curved wall both are smooth with.
///
/// # Errors
///
/// A stop or a spent budget.
pub(super) fn rings(
    body: &Brep,
    asked: &BTreeMap<FaceId, Length>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeMap<FaceId, Carried>, OffsetError> {
    let mut out = BTreeMap::new();
    let (mut read, mut middles) = (Read::new(), Middles::default());
    let mut flat: BTreeMap<FaceId, bool> = BTreeMap::new();
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    for (&f, &d) in asked {
        pay(balance, cx)?;
        if d.mm() == 0.0 || !is_net(body, f) || seen.contains(&f) {
            continue;
        }
        let of = middles.smooth(body, f, balance, cx)?;
        let mut starts = false;
        for (&g, &along) in &of {
            pay(balance, cx)?;
            starts |= !along
                && is_net(body, g)
                && asked.get(&g) == Some(&d)
                && curved_between(body, &of, g, (&mut middles, &mut flat), balance, cx)?;
        }
        if !starts {
            continue;
        }
        // all that meet it, and those that meet them
        let mut group: Vec<(FaceId, Round)> = Vec::new();
        let (mut whole, mut rings) = (true, false);
        let mut todo = vec![f];
        let mut member = BTreeSet::from([f]);
        while let Some(x) = todo.pop() {
            pay(balance, cx)?;
            let Some(r) = rolled(body, x, (asked, d), &mut read, balance, cx)? else {
                whole = false;
                break;
            };
            group.push((x, r));
            let of = middles.smooth(body, x, balance, cx)?;
            for (&n, &along) in &of {
                pay(balance, cx)?;
                if r.supports.contains(&n) {
                    continue;
                }
                let other = rolled(body, n, (asked, d), &mut read, balance, cx)?;
                let Some(other) = other else {
                    // a wall it ends against, or what it runs on into, or a round that is not read: a net
                    // smooth with a face this one rolls on
                    whole &= !along && !super::mitred::roundish(body, n);
                    if whole && is_net(body, n) {
                        let beside = middles.smooth(body, n, balance, cx)?;
                        whole = !r.supports.iter().any(|s| beside.get(s) == Some(&true));
                    }
                    continue;
                };
                if other.supports.contains(&x) {
                    continue;
                }
                let shared: Vec<FaceId> = r
                    .supports
                    .into_iter()
                    .filter(|s| other.supports.contains(s))
                    .collect();
                let &[on] = &shared[..] else {
                    whole = false;
                    continue;
                };
                whole &= !along;
                rings |= !flat_opening(body, on, &mut flat, balance, cx)?;
                if member.insert(n) {
                    todo.push(n);
                }
            }
        }
        seen.extend(member);
        if !(whole && rings) {
            continue;
        }
        // all of them or none
        let mut made = Some(BTreeMap::new());
        for (x, r) in group {
            pay(balance, cx)?;
            let back = halted(cx.metered(balance, |cx| carried(body, x, r, (asked, true), cx)))?;
            made = made.zip(back).map(|(mut made, c)| {
                made.insert(x, Carried { picked: false, ..c });
                made
            });
        }
        out.extend(made.into_iter().flatten());
    }
    Ok(out)
}

/// What was read, or `None` for a refusal, which is no answer about the group: the other routes judge it.
///
/// # Errors
///
/// A stop or a spent budget.
fn halted<T>(read: Result<T, OffsetError>) -> Result<Option<T>, OffsetError> {
    match read {
        Ok(read) => Ok(Some(read)),
        Err(e) if matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) => Err(e),
        Err(_) => Ok(None),
    }
}

/// [`round`] of a net asked at `d` with both the faces it rolls on, and on one face a side.
fn rolled(
    body: &Brep,
    f: FaceId,
    (asked, d): (&BTreeMap<FaceId, Length>, Length),
    read: &mut Read,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Round>, OffsetError> {
    let found = halted(cx.metered(balance, |cx| round(body, f, asked, read, cx)))?.flatten();
    Ok(found.filter(|r| !r.split && asked.get(&f) == Some(&d) && both_asked(*r, d, asked)))
}

/// Whether a curved face is smooth with both a net, whose neighbours are `of`, and with `g`.
fn curved_between(
    body: &Brep,
    of: &BTreeMap<FaceId, bool>,
    g: FaceId,
    (middles, flat): (&mut Middles, &mut BTreeMap<FaceId, bool>),
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    for (on, along) in middles.smooth(body, g, balance, cx)? {
        pay(balance, cx)?;
        if along && of.get(&on) == Some(&true) && !flat_opening(body, on, flat, balance, cx)? {
            return Ok(true);
        }
    }
    Ok(false)
}

fn is_net(body: &Brep, f: FaceId) -> bool {
    matches!(body.face(f).map(Face::surface), Some(Surface::Nurbs(_)))
}

/// Whether both the faces `r` rolls on are asked by `d`.
fn both_asked(r: Round, d: Length, asked: &BTreeMap<FaceId, Length>) -> bool {
    r.supports
        .iter()
        .all(|s| asked.get(s).is_some_and(|e| e.mm() == d.mm()))
}

/// The faces across the edges of `f` that are none of its rails.
fn at_its_ends(body: &Brep, f: FaceId, r: Round) -> BTreeSet<FaceId> {
    body.face(f)
        .into_iter()
        .flat_map(|x| x.uses().flat_map(|u| u.edge().fins()))
        .map(|n| n.face)
        .filter(|n| *n != f && !r.supports.contains(n))
        .collect()
}

/// `f` as a round of its group: made again at its own radius, or where it is asked at the one it
/// is dragged to.
fn carried(
    body: &Brep,
    f: FaceId,
    r: Round,
    (asked, linked): (&BTreeMap<FaceId, Length>, bool),
    cx: &mut Cx<'_>,
) -> Result<Carried, OffsetError> {
    let (route, picked) = match asked.get(&f) {
        Some(&d) if d.mm() != 0.0 => {
            let other = |s: &FaceId| asked.get(s).is_some_and(|e| e.mm() != d.mm());
            if r.supports.iter().any(other) {
                return Err(unsupported(f, BlendWhy::Distance));
            }
            // Its outward normals point away from its section's centre on a convex edge. Moved
            // with both its faces it goes out about its own axis; else it goes the way it is
            // dragged between them (the pin's `picked_rounds`).
            if r.split {
                parted::scan(body, f, &mut cx.budget(), cx)?;
            }
            let away = away_from_centre(body, f, r.supports[0], cx)?;
            let less = if both_asked(r, d, asked) { -away } else { away };
            let left = Left::plain(r.radius, less * d.mm())
                .radius(body.resolution().zone().mm())
                .ok_or_else(|| unsupported(f, BlendWhy::NotExact))?;
            let new = (left > 0.0).then(|| Length::from_mm(left));
            (Route::Exact(new), true)
        }
        _ => (Route::Reblend, false),
    };
    let route = match route {
        Route::Exact(to) if r.split => parted::route(f, r.supports, to, asked)?,
        Route::Reblend if r.split => Route::Stays(Length::from_mm(r.radius)),
        route => route,
    };
    Ok(Carried {
        face: f,
        supports: r.supports,
        size: AskSize::Radius(Length::from_mm(r.radius)),
        section: Section::Circle,
        route,
        linked,
        picked,
        stretches: None,
    })
}

/// Whether the round `f` and what it rolls on move alike, or not at all. Beside a face in pieces it
/// then moves as a face, and a round that ends on it goes back up to it.
fn goes_whole(r: Round, f: FaceId, asked: &BTreeMap<FaceId, Length>) -> bool {
    let d = parted::by(asked, f);
    r.supports.iter().all(|&s| parted::by(asked, s) == d)
}

/// Whether the round `f` and the faces `on` its sides are not all asked alike.
fn comes_apart(on: &BTreeSet<FaceId>, f: FaceId, asked: &BTreeMap<FaceId, Length>) -> bool {
    let d = parted::by(asked, f);
    on.iter().any(|&s| parted::by(asked, s) != d)
}

/// The net `f` read as a round, and with it every net of its chain.
fn round(
    body: &Brep,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    read: &mut Read,
    cx: &mut Cx<'_>,
) -> Result<Option<Round>, OffsetError> {
    let net = |g: FaceId| {
        body.face(g)
            .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
    };
    if !net(f) {
        return Ok(None);
    }
    if let Some(&known) = read.get(&f) {
        return Ok(known);
    }
    if !may_roll(body, f, cx) {
        read.insert(f, None);
        return Ok(None);
    }
    let chain = match identified(body, f, cx)? {
        Recognised::Found(chain) => chain,
        Recognised::NotRecognised { .. } => {
            read.insert(f, None);
            return Ok(None);
        }
    };
    // all that is read of the chain is on one balance
    let mut balance = cx.budget();
    let kinds = chain.faces().iter().zip(chain.circles());
    for ((&g, &radius), on) in kinds.zip(chain.supports()) {
        if !net(g) || read.contains_key(&g) {
            continue;
        }
        let split = on.len() > 2;
        let sides = if split && radius.is_some() {
            cx.metered(&mut balance, |cx| parted::supports(body, on, asked, cx))?
        } else {
            let mut on = on.iter().copied();
            on.next().zip(on.next()).map(|(a, b)| [a, b])
        };
        let found = match (radius, sides) {
            (Some(radius), Some([a, b])) => {
                // two faces smooth with each other have no edge to blend: the net and one of them
                // are pieces of one wall
                let one_wall = cx
                    .metered(&mut balance, |cx| {
                        scx_local::blend::smooth_between(body, a, b, cx)
                    })
                    .map_err(OffsetError::Local)?;
                let angle = !one_wall
                    && if split {
                        match cx.metered(&mut balance, |cx| cuts::meet(body, g, on, cx))? {
                            Meet::AtAnAngle => true,
                            Meet::Parallel => false,
                            Meet::Unread => return Err(unsupported(g, BlendWhy::NoSection)),
                        }
                    } else {
                        at_an_angle([rail_normal(body, g, a, cx)?, rail_normal(body, g, b, cx)?])
                    };
                angle.then_some(Round {
                    supports: [a, b],
                    radius,
                    chained: chain.faces().len() > 1,
                    split,
                })
            }
            // a round it is, on more than two faces: never moved, or left behind, as a mere net
            (Some(_), None)
                if split
                    && comes_apart(on, g, asked)
                    && cx.metered(&mut balance, |cx| cuts::meet(body, g, on, cx))?
                        != Meet::Parallel =>
            {
                return Err(unsupported(g, BlendWhy::Supports));
            }
            _ => None,
        };
        read.insert(g, found);
    }
    Ok(read.get(&f).copied().flatten())
}

/// Whether the net `f` may be smooth with two faces, as a round is with those it rolls on: `false`
/// only where the ends of its edges show that it is not. An edge where the two faces' normals at
/// one end are further apart than `identify` allows a rail anywhere ([`RAIL_DEG`]) is no rail.
/// An end where either normal is not read ([`normal_at_end`]) shows nothing: `identify` is asked.
///
/// It keeps `identify`'s projections, and what they take of the budget, off a wall with sharp
/// edges. What it takes itself is charged.
fn may_roll(body: &Brep, f: FaceId, cx: &mut Cx<'_>) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    let zone = body.resolution().zone().mm();
    let mut budget = cx.budget();
    let mut smooth: BTreeSet<FaceId> = BTreeSet::new();
    for e in face.uses().map(scx_brep::Use::edge) {
        let Some(other) = e.fins().map(|n| n.face).find(|&g| g != f) else {
            continue;
        };
        let across = body.face(other).map(Face::surface);
        let sharp = [e.start(), e.end()].into_iter().any(|v| {
            let mut read = |s: &Surface| normal_at_end(s, v.point(), zone, &mut budget, cx.stop);
            match (read(face.surface()), across.and_then(&mut read)) {
                (Some(m), Some(n)) => m.dot(n).abs() < fmath::cos(RAIL_DEG.to_radians()),
                _ => false,
            }
        });
        if !sharp {
            smooth.insert(other);
        }
    }
    cx.scratch.note_charged(budget.used());
    smooth.len() > 1
}

/// The normal of `s` at the end `p` of an edge, where it has one there beyond doubt: of a net at
/// its corner, if `p` is one; of a plane, cylinder, cone, sphere or torus at its foot. `None` at
/// a pole or an apex, where the parameter lines do not cross, and where corners of a net that meet
/// at `p` do not agree within half a degree.
fn normal_at_end(
    s: &Surface,
    p: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Vec3> {
    // (the parameters, and how far a step along each reaches)
    let (at, span) = match s {
        Surface::Nurbs(n) => {
            let [u, v] = [ParamAxis::U, ParamAxis::V].map(|a| n.knot_vector(a).ends());
            let corners = [(u.0, v.0), (u.1, v.0), (u.0, v.1), (u.1, v.1)]
                .map(|(u, v)| Point2::new(u, v))
                .into_iter()
                .filter(|&uv| (s.point(uv) - p).length() <= zone)
                .collect();
            (corners, [u.1 - u.0, v.1 - v.0])
        }
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => {
            let foot = s.invert(p, None, None, budget, stop).ok()?;
            (vec![foot.foot().at], [1.0; 2])
        }
        _ => return None,
    };
    let mut found: Option<Vec3> = None;
    for uv in at {
        let side = [Approach::Above; 2];
        let jet = s.jet::<1>(uv, side);
        let (du, dv) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let crossed = du.cross(dv).length() > 1e-3 * du.length() * dv.length();
        if !(crossed && du.length() * span[0] > zone && dv.length() * span[1] > zone) {
            return None;
        }
        let n = s.normal(uv, side)?.as_vec();
        if found.is_some_and(|m| m.dot(n) < fmath::cos(0.5_f64.to_radians())) {
            return None;
        }
        found = Some(n);
    }
    found
}

/// `1` where the outward normals of the round `f` point away from its section's centre (a round on
/// a convex edge), `-1` where they point at it: the way it bends across its rail on `support`, at
/// the middle of that rail.
///
/// # Errors
///
/// Those of [`rail_middle`]; [`BlendWhy::NoSection`] where the net has no bend across it there.
pub(super) fn away_from_centre(
    body: &Brep,
    f: FaceId,
    support: FaceId,
    cx: &Cx<'_>,
) -> Result<f64, OffsetError> {
    let (at, along) = rail_middle(body, f, support, cx)?;
    let read = || {
        let (face, side) = (body.face(f)?, [Approach::Above; 2]);
        let surface = face.surface();
        let normal = surface.normal(at, side)?.as_vec();
        // positive where it bends toward the surface's normal, the centre's side
        let bend = surface
            .normal_curvature(at, side, normal.cross(along))?
            .along;
        (bend != 0.0).then(|| -bend.signum() * outward_sign(face))
    };
    read().ok_or_else(|| unsupported(f, BlendWhy::NoSection))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
    use std::sync::Arc;

    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Document, EdgeShape};
    use scx_num::frame::Frame;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::super::fold_of_the_rest;
    use super::*;
    use crate::error::OffsetFacesError;

    fn with_cx<R>(allowance: Option<u64>, stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
        let (doc, mut scratch) = (Document::default(), Scratch::new());
        let mut settings = Settings::new();
        if let Some(limit) = allowance {
            settings = settings.with_budget(limit);
        }
        f(&mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace))
    }

    /// A block with a round of 3 along x on its top's front edge, on a net; the round, the front
    /// and the top.
    fn round_on_a_net() -> (Brep, [FaceId; 3]) {
        with_cx(None, &Stop::new(), |cx| {
            let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let size = [40.0, 30.0, 20.0].map(Length::from_mm);
            let b = scx_make::block(&at, size, cx).unwrap().body;
            let mid = Point3::new(20.0, 0.0, 20.0);
            let edges = b.edges().filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - mid).length() < 1e-9
                }
                EdgeShape::Collapsed => false,
            });
            let ask = scx_blend::BlendAsk {
                edges: edges.map(scx_brep::Edge::id).collect(),
                size: AskSize::Radius(Length::from_mm(3.0)),
                section: Section::Circle,
            };
            let b = scx_blend::blend(&b, &[ask], cx).unwrap().done.body;
            let round = b
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap()
                .id();
            let flat = |on: &dyn Fn(Point3) -> bool| {
                b.faces()
                    .find(|f| f.uses().all(|u| on(u.start().point())))
                    .unwrap()
                    .id()
            };
            let front = flat(&|p| p.y.abs() < 1e-9);
            let top = flat(&|p| (p.z - 20.0).abs() < 1e-9);
            let net = scx_bodyq::nurbs_twin_of(&b, &[round]).unwrap().body;
            (net, [round, front, top])
        })
    }

    /// A heal refused after net rounds came off is refused as the fold of a net that stays, and keeps its own
    /// name where that net came off too or takes the wall. What the heal spent counts: with less than the
    /// check takes past it, or the stop set, that is the answer.
    #[test]
    fn a_refused_heal_is_named_for_a_net_that_folds() {
        let (b, [round, ..]) = round_on_a_net();
        let heal = || OffsetError::Local(scx_local::EdgeEditRefusal::NoEdge.into());
        let run = |wall: f64, off: &[FaceId], (limit, spent): (u64, u64), stop: &Stop| {
            let asks: Vec<_> = b
                .faces()
                .map(|f| (f.id(), Length::from_mm(-wall)))
                .collect();
            let off = off.iter().copied().collect();
            with_cx(Some(limit), stop, |cx| {
                let e = fold_of_the_rest(&b, &asks, &off, heal(), spent, cx);
                (e, cx.scratch.charged())
            })
        };
        let (go, all) = (Stop::new(), 1 << 40);
        let (fold, used) = run(4.0, &[], (all, 0), &go);
        let OffsetError::Faces(OffsetFacesError::Face { face, .. }) = &fold else {
            panic!("{fold:?}")
        };
        assert!(*face == round && crate::shell::collapses(&fold), "{fold:?}");
        assert_eq!(run(4.0, &[round], (all, 0), &go).0, heal());
        assert_eq!(run(1.0, &[], (all, 0), &go).0, heal());
        assert_eq!(run(4.0, &[], (used + 7, 7), &go).0, fold);
        for (limit, spent) in [(0, 0), (3, 0), (5, 6), (used + 6, 7)] {
            let e = run(4.0, &[], (limit, spent), &go).0;
            assert_eq!(e, OffsetError::Exhausted, "{limit} {spent}");
        }
        let stopped = Stop::new();
        stopped.set();
        assert_eq!(run(4.0, &[], (all, 0), &stopped).0, OffsetError::Stopped);
    }

    #[test]
    fn a_set_stop_ends_both_reads_and_the_move() {
        let (b, [round, front, _]) = round_on_a_net();
        let stop = Stop::new();
        stop.set();
        with_cx(None, &stop, |cx| {
            let normal = rail_normal(&b, round, front, cx);
            assert_eq!(normal.err(), Some(OffsetError::Stopped));
            let away = away_from_centre(&b, round, front, cx);
            assert_eq!(away.err(), Some(OffsetError::Stopped));
            let asked = BTreeMap::from([(round, Length::from_mm(1.0))]);
            let kind = picked(&b, &asked, cx).err().map(|e| e.kind());
            assert_eq!(kind, Some(ErrorKind::Cancelled));
        });
    }

    /// The net is put on its cylinder, then moved, on one allowance. Where the second replacement runs
    /// out, is stopped or is refused, that is the answer: what the first made is given to no one, and
    /// the work of both is noted.
    #[test]
    fn a_failure_after_the_net_is_on_its_cylinder_is_the_answer() {
        let (b, [round, front, top]) = round_on_a_net();
        let mm = Length::from_mm;
        let stays = |to: f64| {
            [parted::Stays {
                face: round,
                on: [front, top],
                from: mm(3.0),
                to: mm(to),
            }]
        };
        let asks = [(round, mm(1.0))];
        let stop = Stop::new();
        let first = with_cx(None, &stop, |cx| {
            let mut budget = cx.budget();
            let still = parted::as_cylinders(&b, &stays(2.0), &mut budget, cx);
            let still = still.unwrap().unwrap().body;
            let is = matches!(still.face(round).unwrap().surface(), Surface::Cylinder(_));
            assert!(is && b.face(round).is_some());
            stop.set();
            let next = parted::put_on(&still, &stays(2.0), &asks, &mut cx.budget(), cx);
            assert_eq!(next.err(), Some(OffsetError::Stopped));
            budget.used()
        });
        let put = |limit: Option<u64>, to: f64| {
            with_cx(limit, &Stop::new(), |cx| {
                let made = parted::put(&b, &stays(to), &asks, cx);
                let (report, why) = match made {
                    Ok((done, _)) => (Some(done.report), None),
                    Err(e) => (None, Some(e.kind())),
                };
                (report.map(|r| r.work), why, cx.scratch.unreported())
            })
        };
        let (Some(all), None, _) = put(None, 2.0) else {
            panic!("the move is made");
        };
        assert!(first > 0 && first < all, "{first} of {all}");
        // The least grant of each, over its work: a replacement takes steps its report leaves out.
        let first_alone = |limit: u64| {
            with_cx(Some(limit), &Stop::new(), |cx| {
                parted::as_cylinders(&b, &stays(2.0), &mut cx.budget(), cx).is_ok()
            })
        };
        let between = (first..10 * all).find(|&l| first_alone(l)).unwrap();
        let least = (all..10 * all).find(|&l| put(Some(l), 2.0).1.is_none());
        let least = least.unwrap();
        assert!(between < least, "{between} of {least}");
        assert_eq!(put(Some(least), 2.0).0, Some(all));
        for limit in between..least {
            let (made, why, spent) = put(Some(limit), 2.0);
            assert_eq!((made, why), (None, Some(ErrorKind::Exhausted)), "{limit}");
            assert!(spent >= first, "{limit}: {spent} of {first}");
        }
        // no round of nothing: the second is refused, on the first's result
        let (made, why, spent) = put(None, 0.0);
        assert_eq!((made, why), (None, Some(ErrorKind::Unsupported)));
        assert!(spent >= first, "{spent} of {first}");
    }

    /// Neither read spends an allowance; the round's own reading does, and says that it ran out:
    /// the net is never taken for a plain face.
    #[test]
    fn a_spent_allowance_is_no_answer() {
        let (b, [round, front, top]) = round_on_a_net();
        let mut short = 0;
        for limit in (0..12).map(|i| 1_u64 << i).chain([0]) {
            with_cx(Some(limit), &Stop::new(), |cx| {
                for (support, out) in [(front, Vec3::new(0.0, -1.0, 0.0)), (top, Vec3::Z)] {
                    let n = rail_normal(&b, round, support, cx).unwrap();
                    assert!((n.dot(out).abs() - 1.0).abs() < 1e-9, "{n:?}");
                    assert_eq!(away_from_centre(&b, round, support, cx), Ok(1.0));
                }
                let asks = [(round, Length::from_mm(1.0))];
                let open = BTreeSet::new();
                let read = super::super::found(
                    &b,
                    &crate::read_nets::OwnSurfaces::new(),
                    &asks,
                    super::super::Moves::Offset,
                    (super::super::Picks::Read, &open),
                    cx,
                );
                match read {
                    Ok(out) => assert_eq!(out.len(), 1, "limit {limit}: {out:?}"),
                    Err(e) => {
                        assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
                        short += 1;
                    }
                }
            });
        }
        assert!(short > 0);
    }

    /// The round's net runs on past its rail on the front and turns back through the middle of its
    /// rail on the top, bent the other way: that rail has two feet on the net, equally near.
    /// The face's own use of it says which one the face is on.
    #[test]
    fn a_net_that_folds_back_through_its_rail_is_read_on_the_faces_part() {
        let (b, [round, front, top]) = round_on_a_net();
        let Surface::Nurbs(net) = b.face(round).unwrap().surface() else {
            panic!("a net");
        };
        // the direction across the round, of three rows
        let [across, along] = if net.knot_vector(ParamAxis::U).degree() == 2 {
            [ParamAxis::U, ParamAxis::V]
        } else {
            [ParamAxis::V, ParamAxis::U]
        };
        let (points, weights) = (net.points(), net.weights().unwrap());
        let at = |i: usize, j: usize| {
            if across == ParamAxis::U {
                (i, j)
            } else {
                (j, i)
            }
        };
        let n = if across == ParamAxis::U {
            points.ncols()
        } else {
            points.nrows()
        };
        let read = |i: usize, j: usize| {
            let (r, c) = at(i, j);
            let p = points.get(r, c).unwrap();
            (Point3::new(p[0], p[1], p[2]), *weights.get(r, c).unwrap())
        };
        let (lo, hi) = net.knot_vector(across).ends();
        let mut rows: Vec<Vec<([f64; 3], f64)>> = vec![Vec::new(); 5];
        for j in 0..n {
            // the arc is written from the top to the front
            let own = [0, 1, 2].map(|i| read(i, j));
            let (a, z) = (own[0].0, own[2].0);
            assert!((a.z - 20.0).abs() < 1e-9 && z.y.abs() < 1e-9, "{a:?} {z:?}");
            // the second piece: from the front's rail through the top's at its middle
            let end = a + Vec3::new(0.0, 5.0, 1.0);
            let mid = Point3::ORIGIN
                + ((a - Point3::ORIGIN) * 4.0 - (z - Point3::ORIGIN) - (end - Point3::ORIGIN))
                    * 0.5;
            let w = own[2].1;
            let new = own.into_iter().chain([(mid, w), (end, w)]);
            for (row, (p, w)) in rows.iter_mut().zip(new) {
                row.push(([p.x, p.y, p.z], w));
            }
        }
        let more = hi + (hi - lo);
        let folded = KnotVector::new(2, vec![lo, lo, lo, hi, hi, more, more, more]).unwrap();
        let kept = net.knot_vector(along).clone();
        let shape = at(5, n);
        let flat: Vec<([f64; 3], f64)> = (0..shape.0)
            .flat_map(|r| (0..shape.1).map(move |c| at(r, c)))
            .map(|(i, j)| rows[i][j])
            .collect();
        let points = Net::new(shape.0, shape.1, flat.iter().map(|x| x.0).collect()).unwrap();
        let weights = Net::new(shape.0, shape.1, flat.iter().map(|x| x.1).collect()).unwrap();
        let (u, v) = if across == ParamAxis::U {
            (folded, kept)
        } else {
            (kept, folded)
        };
        let folded = Surface::Nurbs(Arc::new(
            NurbsSurface::new(u, v, points, Some(weights)).unwrap(),
        ));
        // the top's rail is met again on the second piece, and there the net bends otherwise
        let middle = 0.5 * (hi + more);
        let again = |a: f64, c: f64| match across {
            ParamAxis::U => Point2::new(a, c),
            ParamAxis::V => Point2::new(c, a),
        };
        let (s0, s1) = net.knot_vector(along).ends();
        let c = 0.5 * (s0 + s1);
        let (here, there) = (again(lo, c), again(middle, c));
        let (p, q) = (folded.point(here), folded.point(there));
        assert!((p - q).length() < 1e-9, "{p:?} {q:?}");
        let bend = |at: Point2| {
            let side = [Approach::Above; 2];
            let n = folded.normal(at, side).unwrap().as_vec();
            let bend = folded.normal_curvature(at, side, n.cross(Vec3::X));
            bend.unwrap().along
        };
        assert!(bend(here) * bend(there) < 0.0);
        let mut draft = b.edit();
        draft.face_mut(round).unwrap().surface = folded;
        let (b, _) = draft.finish(&Document::default()).unwrap();
        with_cx(None, &Stop::new(), |cx| {
            for (support, out) in [(front, Vec3::new(0.0, -1.0, 0.0)), (top, Vec3::Z)] {
                let n = rail_normal(&b, round, support, cx).unwrap();
                assert!((n.dot(out).abs() - 1.0).abs() < 1e-9, "{n:?}");
                assert_eq!(away_from_centre(&b, round, support, cx), Ok(1.0));
            }
        });
    }

    /// A spline copy of a block with a ball of 13 hollowed out and a square duct 9 by 9 from it to the top,
    /// the four edges between the two rounded 1: its rounds, each on the ball and on a wall of the duct,
    /// meet in mitres on the ball.
    fn rings_on_a_ball() -> Brep {
        use scx_boolean::{BooleanOp, boolean};
        with_cx(None, &Stop::new(), |cx| {
            let cuboid = |w: f64, z: [f64; 2], cx: &mut Cx<'_>| {
                let at = Frame::new(Point3::new(-w, -w, z[0]), Vec3::Z, Vec3::X).unwrap();
                let size = [2.0 * w, 2.0 * w, z[1] - z[0]].map(Length::from_mm);
                scx_make::block(&at, size, cx).unwrap().body
            };
            let (block, duct) = (
                cuboid(25.0, [-20.0, 20.0], cx),
                cuboid(4.5, [2.0, 32.0], cx),
            );
            // (its seam at 45 degrees, where two rounds meet: a round the seam cuts has a net that runs on
            // past its face, which is not read)
            let seam = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(1.0, 1.0, 0.0)).unwrap();
            let ball = scx_make::sphere(&seam, Length::from_mm(13.0), cx).unwrap();
            let hollow = boolean(&block, &ball.body, BooleanOp::Subtract, cx).unwrap();
            let sharp = boolean(&hollow.body, &duct, BooleanOp::Subtract, cx).unwrap();
            let sharp = sharp.body;
            let ball =
                |f: FaceId| matches!(sharp.face(f).map(Face::surface), Some(Surface::Sphere(_)));
            let edges = sharp.edges().filter(|e| {
                // (not the ball's seam, nor its collapsed edge)
                let on: Vec<FaceId> = e.fins().map(|n| n.face).collect();
                on.len() == 2 && on.iter().filter(|f| ball(**f)).count() == 1
            });
            let ask = scx_blend::BlendAsk {
                edges: edges.map(scx_brep::Edge::id).collect(),
                size: AskSize::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            };
            let round = scx_blend::blend(&sharp, &[ask], cx).unwrap().done.body;
            scx_bodyq::nurbs_twin(&round, &[]).unwrap().body
        })
    }

    /// The four rounds are taken together, each at its own radius less the wall, and not where one face
    /// they roll on is asked at another distance. The read is paid: with one unit less than it takes, or
    /// with the stop set, it ends in that error.
    #[test]
    fn net_rings_that_meet_on_a_ball_are_one_group_and_paid_for() {
        let body = rings_on_a_ball();
        let all = |d: f64| -> BTreeMap<FaceId, Length> {
            body.faces().map(|f| (f.id(), Length::from_mm(d))).collect()
        };
        let run = |asked: &BTreeMap<FaceId, Length>, limit: u64, stop: &Stop| {
            let mut balance = Budget::new(limit);
            let got = with_cx(None, stop, |cx| rings(&body, asked, &mut balance, cx));
            (got, balance.used())
        };
        let go = Stop::new();
        let (got, used) = run(&all(-0.5), u64::MAX, &go);
        let got = got.unwrap();
        assert_eq!(got.len(), 4);
        for c in got.values() {
            let Route::Exact(Some(r)) = c.route else {
                panic!("{:?}", c.route);
            };
            assert!(
                (r.mm() - 0.5).abs() < 1e-9 && c.linked && !c.picked,
                "{c:?}"
            );
        }
        assert_eq!(run(&all(-0.5), used, &go).0.unwrap().len(), 4);
        for limit in [0, 1, used / 2, used - 1] {
            let e = run(&all(-0.5), limit, &go).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
        }
        let stopped = Stop::new();
        stopped.set();
        let (e, spent) = run(&all(-0.5), u64::MAX, &stopped);
        assert!(matches!(e, Err(OffsetError::Stopped)), "{e:?}");
        assert_eq!(spent, 0);
        for on in got.values().next().unwrap().supports {
            let mut asked = all(-0.5);
            asked.insert(on, Length::from_mm(-0.4));
            assert!(run(&asked, u64::MAX, &go).0.unwrap().is_empty());
        }
    }
}
