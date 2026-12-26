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
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_local::blend::Recognised;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{
    AskSize, BlendWhy, Carried, OffsetError, Route, at_an_angle, rail_normal, unsupported,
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
        let Some(first) = round(body, f, &mut read, cx)? else {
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
                    if let Some(other) = round(body, n, &mut read, cx)?
                        && !other.supports.contains(&g)
                    {
                        taken.insert(n);
                        group.push((n, other));
                    }
                } else if !matches!(face.surface(), Surface::Plane(_))
                    && let Recognised::Found(chain) =
                        scx_local::blend::identify(body, n, cx).map_err(OffsetError::Local)?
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
        // A round alone beside a moved face is followed by [`super::sampled`]. So is one that ends
        // on rounds of other sizes, where none of them rolls on a moved face: they stay, and it
        // goes back up to them.
        let rolls = |r: &Round| r.supports.iter().any(|s| asked.contains_key(s));
        if follows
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
    cx: &Cx<'_>,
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

/// The net `f` read as a round, and with it every net of its chain.
fn round(
    body: &Brep,
    f: FaceId,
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
    let chain = match scx_local::blend::identify(body, f, cx).map_err(OffsetError::Local)? {
        Recognised::Found(chain) => chain,
        Recognised::NotRecognised { .. } => {
            read.insert(f, None);
            return Ok(None);
        }
    };
    let kinds = chain.faces().iter().zip(chain.circles());
    for ((&g, &radius), on) in kinds.zip(chain.supports()) {
        if !net(g) || read.contains_key(&g) {
            continue;
        }
        let mut on = on.iter().copied();
        let found = match (radius, on.next(), on.next(), on.next()) {
            (Some(radius), Some(a), Some(b), None) => {
                // two faces smooth with each other have no edge to blend: the net and one of them
                // are pieces of one wall
                let one_wall =
                    scx_local::blend::smooth_between(body, a, b, cx).map_err(OffsetError::Local)?;
                let angle = !one_wall
                    && at_an_angle([rail_normal(body, g, a, cx)?, rail_normal(body, g, b, cx)?]);
                angle.then_some(Round {
                    supports: [a, b],
                    radius,
                    chained: chain.faces().len() > 1,
                })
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
        let across = body.face(other).map(scx_brep::Face::surface);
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
/// [`BlendWhy::NoSection`] where that is not read.
fn away_from_centre(
    body: &Brep,
    f: FaceId,
    support: FaceId,
    cx: &Cx<'_>,
) -> Result<f64, OffsetError> {
    let read = || {
        let face = body.face(f)?;
        let edge = face
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| e.fins().any(|n| n.face == support))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let t = interval.mid();
        let along = curve.tangent_dir(t, Approach::Above)?.as_vec();
        let surface = face.surface();
        let foot = surface
            .invert(curve.point(t), None, None, &mut cx.budget(), cx.stop)
            .ok()?;
        let (at, side) = (foot.foot().at, [Approach::Above; 2]);
        let normal = surface.normal(at, side)?.as_vec();
        // positive where it bends toward the surface's normal, the centre's side
        let bend = surface
            .normal_curvature(at, side, normal.cross(along))?
            .along;
        (bend != 0.0).then(|| -bend.signum() * outward_sign(face))
    };
    read().ok_or_else(|| unsupported(f, BlendWhy::NoSection))
}
