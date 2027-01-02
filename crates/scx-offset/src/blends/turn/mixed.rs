// Written for solidcorex. Apache-2.0.
//! A corner where two rounds turn in opposite directions. Removing
//! either round alone asks for the intersection of its support
//! with the spline at a pole. Peel the shared end first, then the
//! other round. Verify the original corner before editing it.
use super::{
    BlendWhy, Brep, Carried, Cx, Done, EdgeShape, FaceId, Length, Moves, OffsetError, Picks,
    Surface, Turn, apply_turn, found, unsupported,
};
use crate::direct::stage;
use crate::read_nets::OwnSurfaces;
use scx_blend::MixedPatch;
use scx_brep::op::Event;
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::interval::Ivl;
use scx_nurbs_surface::ParamAxis;

#[derive(Clone, Copy, Debug)]
pub(super) struct Corner {
    pub(super) patch: FaceId,
    wall: FaceId,
    first: FaceId,
    last: FaceId,
}

fn rails(b: &Brep, id: FaceId) -> Option<[FaceId; 2]> {
    let f = b.face(id)?;
    let Surface::Cylinder(_) = f.surface() else {
        return None;
    };
    let mut along = f
        .uses()
        .filter(|u| super::super::rules(f.surface(), u.edge().shape()))
        .flat_map(|u| u.edge().fins())
        .map(|g| g.face)
        .filter(|&g| g != id);
    let pair = [along.next()?, along.next()?];
    (pair[0] != pair[1]
        && along.next().is_none()
        && pair.iter().all(|&g| {
            b.face(g)
                .is_some_and(|p| matches!(p.surface(), Surface::Plane(_)))
        }))
    .then_some(pair)
}

/// The two faces a torus round rolls on: those across the circles its section's ends run on.
fn contacts(b: &Brep, id: FaceId) -> Option<[FaceId; 2]> {
    let f = b.face(id)?;
    let along: std::collections::BTreeSet<_> = f
        .uses()
        .filter(|u| super::super::rules(f.surface(), u.edge().shape()))
        .flat_map(|u| u.edge().fins())
        .map(|g| g.face)
        .filter(|&g| g != id)
        .collect();
    let mut along = along.into_iter();
    let pair = [along.next()?, along.next()?];
    along.next().is_none().then_some(pair)
}

/// A round on a curved wall: a torus where the wall stands square, else a rolling blend.
fn bent(b: &Brep, id: FaceId) -> bool {
    b.face(id)
        .is_some_and(|f| matches!(f.surface(), Surface::Procedural(_) | Surface::Torus(_)))
}

fn round(b: &Brep, id: FaceId) -> Option<([FaceId; 2], Length)> {
    use super::super::{AskSize, Definition, Section, stored};
    match b.face(id)?.surface() {
        Surface::Cylinder(c) => Some((rails(b, id)?, c.radius())),
        Surface::Torus(t) => Some((contacts(b, id)?, t.minor())),
        Surface::Procedural(p) => {
            let Definition::Blend(net) = p.definition() else {
                return None;
            };
            let (pair, AskSize::Radius(r), Section::Circle) =
                stored(b, &OwnSurfaces::new(), id, net).ok()??
            else {
                return None;
            };
            Some((pair, r))
        }
        _ => None,
    }
}

fn read(b: &Brep, patch: FaceId) -> Option<Corner> {
    let f = b.face(patch)?;
    if !matches!(f.surface(), Surface::Nurbs(_)) || f.loops().count() != 1 || f.uses().count() != 4
    {
        return None;
    }
    let mut pole = false;
    let mut beside = Vec::new();
    for u in f.uses() {
        if matches!(u.edge().shape(), EdgeShape::Collapsed) {
            if pole {
                return None;
            }
            pole = true;
            continue;
        }
        beside.push(u.edge().fins().find(|g| g.face != patch)?.face);
    }
    if !pole {
        return None;
    }
    // The wall is a plane, or the post a bent round runs about (PF8238).
    let plane = |id: FaceId| {
        b.face(id)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    let wall = match beside.iter().find(|&&id| plane(id)) {
        Some(&wall) => wall,
        None => *beside.iter().find(|&&id| round(b, id).is_none())?,
    };
    beside.retain(|&id| id != wall);
    let &[a, d] = beside.as_slice() else {
        return None;
    };
    let ((ra, r), (rb, t)) = (round(b, a)?, round(b, d)?);
    if r != t || a == d {
        return None;
    }
    let (first, last) = match (ra.contains(&wall), rb.contains(&wall)) {
        (true, false) => (a, d),
        (false, true) => (d, a),
        _ => return None,
    };
    // Only one of the two may roll on a curved support, and a plane wall's own round may not.
    if bent(b, first) && (plane(wall) || bent(b, last)) {
        return None;
    }
    ra.iter().any(|id| rb.contains(id)).then_some(Corner {
        patch,
        wall,
        first,
        last,
    })
}

/// The faces of the round `last`, itself first. A bent round is cut in two where its round
/// wall is: at the wall's own seam, or where the wall is several faces of one surface. The
/// pieces come off and go back together (PF8238).
fn pieces(b: &Brep, last: FaceId) -> Vec<FaceId> {
    let mut run = vec![last];
    if !bent(b, last) {
        return run;
    }
    let mut next = 0;
    while let Some(&id) = run.get(next) {
        next += 1;
        let (Some(f), Some((pair, r))) = (b.face(id), round(b, id)) else {
            continue;
        };
        for g in f.uses().flat_map(|u| u.edge().fins()).map(|g| g.face) {
            if !run.contains(&g)
                && bent(b, g)
                && round(b, g).is_some_and(|(other, t)| t == r && same_walls(b, pair, other))
            {
                run.push(g);
            }
        }
    }
    run
}

/// Whether two blends roll on the same two walls, each wall one face or two of one surface.
fn same_walls(b: &Brep, [p, q]: [FaceId; 2], [s, t]: [FaceId; 2]) -> bool {
    let same = |f: FaceId, g: FaceId| {
        f == g
            || match (b.face(f), b.face(g)) {
                (Some(f), Some(g)) => f.bounding_box().is_some_and(|over| {
                    scx_surface::same_surface(f.surface(), g.surface(), &over, b.resolution())
                }),
                _ => false,
            }
    };
    (same(p, s) && same(q, t)) || (same(p, t) && same(q, s))
}

// Do not try to certify a known pole as a continuation of its cylinder.
// This choice is only available to a caller that reconstructs the
// complete corner and checks its old shape before applying the edit.
pub(super) fn candidate(b: &Brep, selected: &[FaceId]) -> Picks {
    let mut corner = None;
    // Only a straight contact with a plane can be a rail of this
    // cylinder. Do not walk the walls of every hole in a picked cap.
    for &id in selected {
        let Some(face) = b.face(id) else { continue };
        if !matches!(face.surface(), Surface::Plane(_)) {
            continue;
        }
        for u in face.uses() {
            let Some(peer) = u.edge().fins().find(|f| f.face != id) else {
                continue;
            };
            let Some(round) = b.face(peer.face) else {
                continue;
            };
            if !matches!(round.surface(), Surface::Cylinder(_))
                || !super::super::rules(round.surface(), u.edge().shape())
                || selected.contains(&round.id())
            {
                continue;
            }
            for c in round
                .uses()
                .flat_map(|u| u.edge().fins())
                .filter_map(|g| read(b, g.face))
            {
                if c.first != round.id()
                    || !c.rolling(b)
                    || selected.contains(&c.patch)
                    || selected.contains(&c.last)
                {
                    continue;
                }
                let pick = Picks::Corner {
                    round: c.first,
                    patch: c.patch,
                };
                if corner.is_some_and(|prior| prior != pick) {
                    return Picks::Not;
                }
                corner = Some(pick);
            }
        }
    }
    corner.unwrap_or(Picks::Not)
}

/// A selected part of a mixed corner constrains the reconstruction.
/// Find its contacts from the plane picks before testing any cylinder
/// for continuation through the singular patch.
pub(crate) fn named_corner(b: &Brep, faces: &[FaceId]) -> Option<(Vec<FaceId>, Vec<FaceId>)> {
    if faces.len() < 2
        || !faces.iter().any(|&id| {
            b.face(id).is_some_and(|f| {
                matches!(
                    f.surface(),
                    Surface::Nurbs(_) | Surface::Cylinder(_) | Surface::Procedural(_)
                )
            })
        })
    {
        return None;
    }
    let planes: Vec<_> = faces
        .iter()
        .copied()
        .filter(|&id| {
            b.face(id)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        })
        .collect();
    let Picks::Corner { patch, .. } = candidate(b, &planes) else {
        return None;
    };
    let c = read(b, patch)?;
    let chosen: Vec<_> = [c.patch]
        .into_iter()
        .chain(pieces(b, c.first))
        .chain(pieces(b, c.last))
        .filter(|id| faces.contains(id))
        .collect();
    if chosen.is_empty() {
        return None;
    }
    let rest = faces
        .iter()
        .copied()
        .filter(|id| !chosen.contains(id))
        .collect();
    Some((chosen, rest))
}

// A corner must still reach the closing plane. The patch can
// touch the plane even when individual rows miss it, so only reject
// a separated convex hull. A changing wall needs the full rebuild.
pub(crate) fn require_reach(
    b: &Brep,
    patch: FaceId,
    faces: &[FaceId],
    target: &Surface,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(), OffsetError> {
    let Some(c) = read(b, patch) else {
        return Ok(());
    };
    if faces.contains(&c.wall) {
        return Ok(());
    }
    let Some(Surface::Plane(p)) = b.face(c.wall).map(scx_brep::Face::surface) else {
        return Ok(());
    };
    let Surface::Nurbs(net) = target else {
        return Ok(());
    };
    let n = p.frame().z().as_vec();
    let o = p.frame().origin();
    // Allow a zone at both the edge and its surface, and another
    // for the displacement allowed when matching a reconstructed net.
    let tol = 4. * b.resolution().zone().mm();
    let mut above = true;
    let mut below = true;
    let controls = net.weighted_points().unwrap_or_else(|| net.points());
    for (i, row) in controls.rows().enumerate() {
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        let cost = row.len() as u64;
        if cost > budget.remaining() {
            return Err(OffsetError::Exhausted);
        }
        budget.charge(cost).map_err(|_| OffsetError::Exhausted)?;
        cx.scratch.note_charged(cost);
        if net
            .weights()
            .is_some_and(|w| w.row(i).is_none_or(|r| r.iter().any(|&v| v != 1.)))
        {
            return Ok(());
        }
        for &[x, y, z] in row {
            let d = (Ivl::from(x) - Ivl::from(o.x)) * Ivl::from(n.x)
                + (Ivl::from(y) - Ivl::from(o.y)) * Ivl::from(n.y)
                + (Ivl::from(z) - Ivl::from(o.z)) * Ivl::from(n.z);
            above &= d.lo > tol;
            below &= d.hi < -tol;
            if !above && !below {
                return Ok(());
            }
        }
    }
    Err(unsupported(patch, BlendWhy::Supports))
}

// A junction with a pole is reconstructed separately. Prove tangency on
// both straight rails and check that the opposite end is not a continuation.
// Testing the pole itself as a two-rail round can spend the whole search
// on a singular normal field.
pub(in crate::blends) fn cylinder(
    b: &Brep,
    id: FaceId,
    patch: FaceId,
    r: Length,
    cx: &mut Cx<'_>,
) -> Result<super::super::Read, OffsetError> {
    use super::super::{AskSize, Section};
    use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
    let Some(f) = b.face(id) else { return Ok(None) };
    let Some(pair) = rails(b, id) else {
        return Ok(None);
    };
    // As in ordinary round recognition, the angle between the two
    // rails must be less than a half turn. Cylinder u is arc length.
    let Some(uv) = f.uv_extent() else {
        return Ok(None);
    };
    let width = uv.x_interval().length();
    let zone = b.resolution().zone().mm();
    if width <= zone || width + zone >= core::f64::consts::PI * r.mm() {
        return Ok(None);
    }
    let mut budget = cx.budget();
    for u in f.uses() {
        if u.edge().fins().any(|g| g.face == patch) {
            continue;
        }
        let rail = super::super::rules(f.surface(), u.edge().shape());
        let before = budget.used();
        let kind = tangent_all_along(
            b,
            u.record().edge,
            scx_local::TANGENT_ANGLE,
            &mut budget,
            cx.stop,
        );
        cx.scratch.note_charged(budget.used() - before);
        match kind {
            Ok(Tangency::Tangent { .. }) if rail => {}
            Ok(Tangency::NotTangent { .. }) if !rail => {}
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            _ => return Ok(None),
        }
    }
    Ok(Some((pair, AskSize::Radius(r), Section::Circle)))
}

impl Corner {
    fn rolling(self, b: &Brep) -> bool {
        b.face(self.last)
            .is_some_and(|f| matches!(f.surface(), Surface::Procedural(_)))
    }

    fn picks(self, b: &Brep) -> Picks {
        if self.rolling(b) {
            Picks::Corner {
                round: self.first,
                patch: self.patch,
            }
        } else {
            Picks::Not
        }
    }

    pub(super) fn restore<K>(self, out: &mut Done<K>) -> Option<FaceId> {
        let kept = |f| out.changes.faces.kept(f);
        let mut candidates = out
            .changes
            .faces
            .created
            .iter()
            .filter_map(|(id, _)| read(&out.body, *id))
            .filter(|other| {
                kept(self.first).contains(&other.first)
                    && kept(self.last).contains(&other.last)
                    && kept(self.wall).contains(&other.wall)
            });
        let patch = candidates.next()?.patch;
        if candidates.next().is_some() {
            return None;
        }
        let (_, origins) = out
            .changes
            .faces
            .created
            .iter_mut()
            .find(|(f, _)| *f == patch)?;
        *origins = scx_brep::Origins::new(vec![scx_brep::Origin::Face(self.patch)]);
        Some(patch)
    }
}

// Match spans by a piecewise linear change of parameter. At corresponding
// parameters each de Boor factor (t-l)/(r-l) changes by at most 2*delta/h:
// t moves by at most delta, and so does the same convex combination of
// the two knots. The new denominator is at least the shortest positive
// new span h. Each layer adds this fraction of the control hull width.
fn knot_drift(a: &[f64], b: &[f64], degree: usize) -> Option<f64> {
    if a.len() != b.len() {
        return None;
    }
    if a == b {
        return Some(0.);
    }
    let mut delta = 0_f64;
    let mut h = f64::INFINITY;
    for (&x, &y) in a.iter().zip(b) {
        let d = Ivl::from(x) - Ivl::from(y);
        if !d.is_finite() {
            return None;
        }
        delta = delta.max(d.hi).max(-d.lo);
    }
    for (x, y) in a.windows(2).zip(b.windows(2)) {
        let ([x0, x1], [y0, y1]) = (x, y) else {
            return None;
        };
        if (x0 == x1) != (y0 == y1) {
            return None;
        }
        if y1 > y0 {
            h = h.min((Ivl::from(*y1) - Ivl::from(*y0)).lo);
        }
    }
    if !h.is_finite() || h <= 0. {
        return None;
    }
    let drift = Ivl::from(2.) * Ivl::from(degree as f64) * Ivl::from(delta) / Ivl::from(h);
    drift.is_finite().then_some(drift.hi)
}

// Compare each coordinate against half the spatial tolerance. Convex
// interpolation preserves the largest control point displacement.
pub(crate) fn same_patch(
    old: &Surface,
    new: &Surface,
    tol: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let (Surface::Nurbs(a), Surface::Nurbs(b)) = (old, new) else {
        return Ok(false);
    };
    if a.points().nrows() != b.points().nrows() || a.points().ncols() != b.points().ncols() {
        return Ok(false);
    }
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    let steps = a.points().points().len() as u64;
    if steps > budget.remaining() {
        return Err(OffsetError::Exhausted);
    }
    cx.scratch.note_charged(steps);
    budget.charge(steps).map_err(|_| OffsetError::Exhausted)?;
    let mut drift = Ivl::from(0.);
    for axis in [ParamAxis::U, ParamAxis::V] {
        if a.period(axis).is_some() || b.period(axis).is_some() || a.degree(axis) != b.degree(axis)
        {
            return Ok(false);
        }
        let Some(d) = knot_drift(a.knots(axis), b.knots(axis), a.degree(axis)) else {
            return Ok(false);
        };
        drift = drift + Ivl::from(d);
    }
    if a.weights() != b.weights()
        || a.weights()
            .is_some_and(|w| w.points().iter().any(|&v| v != 1.))
    {
        return Ok(false);
    }
    let net_a = a.weighted_points().unwrap_or_else(|| a.points());
    let net_b = b.weighted_points().unwrap_or_else(|| b.points());
    let mut width = 0_f64;
    let mut displacement = 0_f64;
    let Some(anchor) = net_b.points().first() else {
        return Ok(false);
    };
    for (row, brow) in net_a.rows().zip(net_b.rows()) {
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        for (p, q) in row.iter().zip(brow) {
            for ((x, y), z) in p.iter().zip(q).zip(anchor) {
                let d = Ivl::from(*x) - Ivl::from(*y);
                let r = Ivl::from(*y) - Ivl::from(*z);
                if !d.is_finite() || !r.is_finite() {
                    return Ok(false);
                }
                displacement = displacement.max(d.hi).max(-d.lo);
                width = width.max(r.hi).max(-r.lo);
            }
        }
    }
    let bound = Ivl::from(displacement) + drift * Ivl::from(2.) * Ivl::from(width);
    Ok(bound.is_finite() && bound.hi <= tol * 0.5)
}

/// Whether the two constructions of the patch differ on these rounds: on a cylinder and a
/// torus they lay the same rib ([`MixedPatch`]).
fn two_laws(body: &Brep, run: &[FaceId]) -> bool {
    run.iter().any(|&id| {
        body.face(id)
            .is_some_and(|f| matches!(f.surface(), Surface::Procedural(_)))
    })
}

/// The phase named on the trace before a corner is laid by the older construction (`PF8439`).
const OLDER_CORNER: &str = "older corner";

/// What a failure `e` of the older construction says of the recorded patch: it lays none here,
/// so the patch is not its. A cancel, a limit run out and a defect say nothing of the patch and
/// go on as they are, whatever step wrapped them.
fn not_laid(e: OffsetError) -> Result<bool, OffsetError> {
    match e.kind() {
        ErrorKind::Refused | ErrorKind::Unsupported => Ok(false),
        ErrorKind::Cancelled | ErrorKind::Exhausted | ErrorKind::Defect => Err(e),
    }
}

/// Whether the corner's patch, made again on the original supports by the construction `by`,
/// is the recorded one.
fn recreated(
    body: &Brep,
    c: &Corner,
    carried: &[Carried],
    sharp: &Done<scx_local::Deleted>,
    by: MixedPatch,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let mut proof = cx.metered(budget, |cx| {
        apply_turn(
            body,
            carried,
            sharp.clone(),
            (&[c.patch], by),
            cx,
            |_, _| Ok(None),
        )
    })?;
    let lost = || unsupported(c.patch, BlendWhy::Chain);
    let patch = c.restore(&mut proof).ok_or_else(lost)?;
    let (Some(old), Some(new)) = (body.face(c.patch), proof.body.face(patch)) else {
        return Err(lost());
    };
    let tol = body.resolution().zone().mm();
    same_patch(old.surface(), new.surface(), tol, cx, budget)
}

pub(super) fn prepare(
    body: &Brep,
    selected: &[FaceId],
    rounds: &[Carried],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Turn>, OffsetError> {
    if rounds.iter().any(|r| {
        !bent(body, r.face)
            && !body
                .face(r.face)
                .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)))
    }) {
        return Ok(None);
    }
    // The corner may be at the far end of a rolling blend in several pieces.
    let near: std::collections::BTreeSet<_> =
        rounds.iter().flat_map(|r| pieces(body, r.face)).collect();
    let mut ends = near
        .into_iter()
        .filter_map(|id| body.face(id))
        .flat_map(scx_brep::Face::uses)
        .flat_map(|u| u.edge().fins())
        .filter_map(|g| read(body, g.face));
    let Some(c) = ends.next() else {
        return Ok(None);
    };
    if ends.any(|other| other.patch != c.patch) {
        return Ok(None);
    }
    let [first, last] = [c.first, c.last].map(|id| pieces(body, id));
    let run: Vec<_> = first.iter().chain(&last).copied().collect();
    if selected.contains(&c.patch)
        || run.iter().any(|id| selected.contains(id))
        || rounds.iter().any(|x| !run.contains(&x.face))
    {
        return Ok(None);
    }
    let (Some((a, _)), Some((d, _))) = (round(body, c.first), round(body, c.last)) else {
        return Ok(None);
    };
    let Some(shared) = a.into_iter().find(|id| d.contains(id)) else {
        return Ok(None);
    };
    // A pick of the common support already proved both rails.
    let mut carried = if rounds.len() == run.len() {
        rounds.to_vec()
    } else {
        cx.metered(budget, |cx| {
            found(
                body,
                &OwnSurfaces::new(),
                &[(shared, Length::ZERO)],
                Moves::Turned,
                (c.picks(body), &std::collections::BTreeSet::new()),
                cx,
            )
        })?
    };
    carried.retain(|r| run.contains(&r.face));
    if carried.len() != run.len() {
        return Ok(None);
    }
    // The pieces are asked again as one, under the name of the first: the one at the corner.
    carried.sort_by_key(|r| r.face != c.first && r.face != c.last);
    for r in &mut carried {
        r.linked = true;
    }
    // Once the two rails are identified this is the only construction.
    // Never fall back to dropping the spline or a single round.
    let lost = || unsupported(c.patch, BlendWhy::Chain);
    // Remove the bent round and its pole together. Removing the
    // cylinder first would intersect its supports with the spline at
    // the pole. With two cylinders start on the closing plane.
    let (mut peel, left) = if bent(body, c.last) {
        (last, c.first)
    } else {
        (first, c.last)
    };
    peel.push(c.patch);
    let a = stage(
        cx,
        budget,
        |cx| scx_local::delete_picks_alone(body, &peel, cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    let other = a.changes.faces.kept(left);
    let [id] = other.as_slice() else {
        return Err(lost());
    };
    let d = stage(
        cx,
        budget,
        |cx| scx_local::delete_picks_alone(&a.body, &[*id], cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    let mut sharp = a.then(d);
    let before = budget.used();
    // A sculpted saddle may have the same topology. Recreate it on
    // the original supports before allowing any edit: as today's
    // construction lays it, else as the one before did (PF8439), so
    // that a body recorded then moves too. The edit lays it as today's.
    // perf: PF8439: a patch that is not today's costs a second round of
    // the sharp body before it is moved or refused; today's costs none.
    let mut known = recreated(body, &c, &carried, &sharp, MixedPatch::Current, cx, budget)?;
    if !known && two_laws(body, &run) {
        cx.trace.event(Event::Phase(OLDER_CORNER));
        let older = MixedPatch::PlaneRib;
        known = recreated(body, &c, &carried, &sharp, older, cx, budget).or_else(not_laid)?;
    }
    if !known {
        return Err(unsupported(c.patch, BlendWhy::OtherPatch));
    }
    sharp.report = sharp.report.plus_work(budget.used() - before);
    Ok(Some(Turn {
        over: None,
        carried,
        sharp,
        corner: Some(c),
    }))
}

// Re-trimming a rolling fillet can change its parameter range, knots
// and weights, or reverse its UV axes. For a plane transverse to
// a cylinder, the signed offsets
// intersect in a single ellipse. Identical oriented supports and sides
// therefore fix the rolling circle, including beyond the original trim.
pub(crate) fn same_roll(a: &Surface, b: &Surface, tol: f64) -> bool {
    use scx_num::{math::Affine, vector3d::Vec3};
    use scx_surface::{
        Definition,
        blend::{Section, Size},
    };
    let (Surface::Procedural(x), Surface::Procedural(y)) = (a, b) else {
        return false;
    };
    let (Definition::Blend(x), Definition::Blend(y)) = (x.definition(), y.definition()) else {
        return false;
    };
    if !(x.bound() <= tol * 0.5 && y.bound() <= tol * 0.5) {
        return false;
    }
    let old = x.base().blend();
    let new = y.base().blend();
    let Size::Constant(radius) = old.size() else {
        return false;
    };
    if old.size() != new.size()
        || old.section() != Section::Circle
        || new.section() != Section::Circle
    {
        return false;
    }
    let mut plane = None;
    let mut cylinder = None;
    for (p, q) in old.supports().iter().zip(new.supports()) {
        if p.side() != q.side() || p.lead().is_some() || q.lead().is_some() {
            return false;
        }
        let place = |s: &Surface, t: &Affine| {
            if !matches!(s, Surface::Plane(_) | Surface::Cylinder(_)) {
                return None;
            }
            // A proper rigid placement carries both the radius and
            // the signed sides. Compare the supports in world space.
            if !t.keeps_sizes()
                || t.apply_vec(Vec3::X)
                    .cross(t.apply_vec(Vec3::Y))
                    .dot(t.apply_vec(Vec3::Z))
                    <= 0.
            {
                return None;
            }
            s.transformed(t).ok().map(|(surface, _)| surface)
        };
        let (Some(s), Some(t)) = (place(p.surface(), x.place()), place(q.surface(), y.place()))
        else {
            return false;
        };
        match (s, t) {
            (Surface::Plane(p), Surface::Plane(q)) => plane = Some((p, q)),
            (Surface::Cylinder(c), Surface::Cylinder(d))
                if c == d && c.radius().mm() > radius.mm() =>
            {
                cylinder = Some(c);
            }
            _ => return false,
        }
    }
    let (Some((p, q)), Some(c)) = (plane, cylinder) else {
        return false;
    };
    let z = c.frame().z().as_vec();
    let dot = |n: Vec3| {
        Ivl::from(n.x) * Ivl::from(z.x)
            + Ivl::from(n.y) * Ivl::from(z.y)
            + Ivl::from(n.z) * Ivl::from(z.z)
    };
    let n = p.frame().z().as_vec();
    let m = q.frame().z().as_vec();
    let slope = dot(n).hull(dot(m)).mig();
    if slope <= 0. {
        return false;
    }
    if p == q {
        return true;
    }

    // Re-reading a stored frame can change the last bits of its normal.
    // Bound the displacement over the entire ellipse, not just the trim.
    // At fixed cylinder azimuth the centre moves only along z. Its axial
    // height relative to the cylinder origin is at most (span + r)/slope.
    let component = |d: f64| Ivl::outward_ulp(0., d.abs());
    let norm = |d: Vec3| component(d.x) + component(d.y) + component(d.z);
    let r = Ivl::from(radius.mm());
    let slope = Ivl::from(slope);
    let span = norm(p.frame().origin() - c.frame().origin()) + Ivl::from(c.radius().mm()) + r;
    let reach = span + (span + r) / slope;
    let tilt = norm(n - m);
    let centre = (norm(p.frame().origin() - q.frame().origin()) + reach * tilt) / slope;
    // Each section sweeps from the same signed radial direction to
    // the signed plane normal. Their linear interpolation has length
    // at least slope/2. Normalizing it costs at most 4/slope in drift.
    let arc = Ivl::from(4.) * r * tilt / slope;
    (Ivl::from(x.bound()) + Ivl::from(y.bound()) + centre + arc).hi <= tol
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::{
        BlendWhy, Budget, ErrorKind, OffsetError, Surface, not_laid, same_patch, unsupported,
    };
    use scx_brep::{Document, op::PlainCx};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use std::sync::Arc;

    // Equal control points do not guarantee the same surface when
    // the knot intervals change. Include both roundoff and a real edit.
    #[test]
    fn corner_comparison_bounds_motion_of_the_knots() {
        let surface = |k| {
            let v = KnotVector::new(2, vec![0., 0., 0., k, 1., 1., 1.]).unwrap();
            let u = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
            let pts = [0., 1.]
                .into_iter()
                .flat_map(|x| [[x, 0., 0.], [x, 1., 1.], [x, 2., -1.], [x, 3., 0.]])
                .collect();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(u, v, Net::new(2, 4, pts).unwrap(), None).unwrap(),
            ))
        };
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mut budget = Budget::unlimited();
        let old = surface(0.5);
        let tol = doc.resolution().zone().mm();
        assert!(same_patch(&old, &surface(0.5_f64.next_up()), tol, cx, &mut budget).unwrap());
        assert!(!same_patch(&old, &surface(0.49), tol, cx, &mut budget).unwrap());
        assert!(matches!(
            same_patch(&old, &old, tol, cx, &mut Budget::new(7)),
            Err(OffsetError::Exhausted)
        ));
    }

    // PF8439: only a refusal of the geometry says that the patch is not the older one's.
    #[test]
    fn a_failure_that_is_no_refusal_says_nothing_of_the_patch() {
        let face = scx_brep::FaceId::from_raw(0);
        assert!(!not_laid(unsupported(face, BlendWhy::Chain)).unwrap());
        assert!(!not_laid(OffsetError::NotSolid).unwrap());
        for (e, kind) in [
            (OffsetError::Stopped, ErrorKind::Cancelled),
            (OffsetError::Exhausted, ErrorKind::Exhausted),
            (
                OffsetError::Defect(crate::OffsetDefect::Geometry),
                ErrorKind::Defect,
            ),
        ] {
            assert_eq!(not_laid(e).unwrap_err().kind(), kind);
        }
    }
}
