// Written for solidcorex. Apache-2.0.
//! Advance a planar support through a step. At contact the adjacent
//! treads become one face.
//!
//! A support that grows the solid sweeps its own footprint the whole
//! way: past the contact the tread it met, which nobody picked, stays
//! where it is (row PF7508; what ruling D108 says of growing a sheet,
//! read for direct moves of a solid). The body is united with that
//! prism once.
//!
//! A support pulled back into the stock recedes with the *whole* joined
//! area. Between successive levels the side surfaces are invariant. Use
//! the current footprint only as far as the next change of section.
use super::{BTreeSet, Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use crate::thin::outward_plane;
use scx_brep::{Face, Origin};
use scx_num::{budget::Budget, units::Length};
use scx_num::{math::Affine, vector3d::Vec3};

mod passage;

pub(super) fn resume(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Request::Motion(Motion::Offset(d)) = request else {
        return Ok(None);
    };
    let travel = -d.mm();
    if !travel.is_finite() || travel <= b.resolution().zone().mm() {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let Some((made, distance)) = passage::step(b, ids, travel, cx, &mut budget)? else {
        return Ok(None);
    };
    finish(ids, made, d.mm(), distance, true, cx, &mut budget).map(Some)
}

fn neighbours(face: Face<'_>) -> BTreeSet<FaceId> {
    face.uses()
        .flat_map(|u| u.edge().fins())
        .map(|f| f.face)
        .filter(|&id| id != face.id())
        .collect()
}

/// The parallel ends across the walls beside a support, ahead of it.
struct Levels {
    /// Positive distance to the next one, on either side of the material.
    /// A side can disappear as well as join another tread.
    next: f64,
    /// The distances to those that face as the support does.
    treads: Vec<f64>,
}

fn level(end: Face<'_>, b: &Brep, direction: f64) -> Option<Levels> {
    let (p, out) = outward_plane(end)?;
    let eps = 64. * f64::EPSILON;
    let mut next = f64::INFINITY;
    let mut treads = Vec::new();
    for w in neighbours(end) {
        let wall = b.face(w)?;
        if !passage::parallel_rail(wall, out) {
            return None;
        }
        for g in neighbours(wall) {
            if g == end.id() {
                continue;
            }
            let Some((q, n)) = outward_plane(b.face(g)?) else {
                continue;
            };
            let z = (q - p).dot(out) * direction;
            if n.cross(out).length() <= eps && z > b.resolution().zone().mm() {
                next = next.min(z);
                if n.dot(out) > 0. {
                    treads.push(z);
                }
            }
        }
    }
    // On a fresh gesture a side may vanish before the next tread.
    Some(Levels { next, treads })
}

/// A round opening can intercept the wall before the next parallel
/// plane. A box overlap only routes the edit to the solid operation,
/// which decides the actual intersection.
fn meets_rim(
    side: scx_brep::Use<'_>,
    shift: Vec3,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let swept = side.edge().bounding_box().and_then(|edge| {
        let moved =
            scx_num::extent3d::Extent3d::from_corners(edge.min() + shift, edge.max() + shift)?;
        Some(edge.union(moved))
    });
    // A bounded planar face has the outside loop first.
    for ring in side.face().loops().skip(1) {
        if ring.index() == side.lp().index() {
            continue;
        }
        for other in ring.uses() {
            super::tick(cx, budget)?;
            if let (Some(a), Some(b)) = (swept, other.edge().bounding_box())
                && a.intersect(b).is_none()
                && !other
                    .edge()
                    .uses_on(|f| matches!(f.surface(), Surface::Sphere(_)))
                    .any(|u| {
                        u.face()
                            .bounding_box()
                            .is_none_or(|bounds| a.intersect(bounds).is_some())
                    })
            {
                continue;
            }
            return Ok(true);
        }
    }
    Ok(false)
}

/// An inside loop can meet the outside loop of the same planar face.
/// The local move would keep both loops and reject their crossing.
/// Before a parallel level, only consider contact with another opening.
fn on_opening(
    end: Face<'_>,
    short: Option<Vec3>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let minimum = if short.is_some() { 3 } else { 2 };
    for u in end.uses() {
        super::tick(cx, budget)?;
        for side in u.edge().uses_on(|f| {
            f.id() != end.id()
                && matches!(f.surface(), Surface::Plane(_))
                && f.loops().len() >= minimum
        }) {
            let ring = side.lp();
            if ring.index() == 0 {
                continue;
            }
            for _ in ring.uses() {
                super::tick(cx, budget)?;
            }
            if ring.record().is_outer(side.face().surface()) != Some(false) {
                continue;
            }
            if let Some(shift) = short
                && !meets_rim(side, shift, cx, budget)?
            {
                continue;
            }
            return Ok(true);
        }
    }
    Ok(false)
}

fn prism(
    b: &Brep,
    face: Face<'_>,
    a: f64,
    z: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, OffsetError> {
    let invalid = || super::topology(&[face.id()]);
    let Surface::Plane(s) = face.surface() else {
        return Err(invalid());
    };
    let frame = s.frame();
    let span = scx_make::Span::new(Length::from_mm(a.min(z)), Length::from_mm(a.max(z)));
    let pieces: Vec<_> = face
        .uses()
        .filter_map(|u| match u.edge().shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
            scx_brep::EdgeShape::Collapsed => None,
        })
        .collect();
    let before = budget.used();
    let regions = scx_planar::regions_in_frame(&pieces, frame, b.resolution(), budget, cx.stop)
        .map_err(|_| {
            if cx.stop.is_set() {
                OffsetError::Stopped
            } else if budget.remaining() == 0 {
                OffsetError::Exhausted
            } else {
                invalid()
            }
        })?;
    cx.scratch.note_charged(budget.used() - before);
    let [profile] = regions.as_slice() else {
        return Err(invalid());
    };
    let tool = cx
        .metered(budget, |cx| {
            scx_make::extrude_joined(&profile.region, &profile.joins, frame, span, cx)
        })
        .map_err(|e| super::feature::construction(&e))?;
    Ok(tool.body)
}

#[derive(Clone, Copy)]
struct Stroke<'a> {
    ids: &'a [FaceId],
    profile: FaceId,
    distance: f64,
    opening: bool,
}

fn advance(
    b: &Brep,
    id: FaceId,
    distance: f64,
    opening: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    sweep(
        b,
        Stroke {
            ids: &[id],
            profile: id,
            distance,
            opening,
        },
        cx,
        budget,
    )
}

fn sweep(
    b: &Brep,
    stroke: Stroke<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let Stroke {
        ids,
        profile,
        distance,
        opening,
    } = stroke;
    let invalid = || super::topology(ids);
    let face = b
        .face(*ids.first().ok_or_else(invalid)?)
        .ok_or_else(invalid)?;
    let section = b.face(profile).ok_or_else(invalid)?;
    let Surface::Plane(s) = section.surface() else {
        return Err(invalid());
    };
    let (p, out) = outward_plane(face).ok_or_else(invalid)?;
    let n = s.frame().z().as_vec();
    // Project the complete section to the picked plane. The tool
    // never reaches behind that plane, even for a resumed stroke.
    let start = (p - s.frame().origin()).dot(n);
    let tool = prism(b, section, start, start + distance * n.dot(out), cx, budget)?;
    let plane = face
        .surface()
        .transformed(&Affine::translation(out * distance))
        .map_err(|_| invalid())?
        .0;
    let op = if distance > 0. {
        scx_boolean::BooleanOp::Union
    } else {
        scx_boolean::BooleanOp::Subtract
    };
    let mut made: Done<Moved> = super::stage(
        cx,
        budget,
        |cx| crate::shell::solid_boolean(b, &tool, op, cx).map_err(OffsetError::Boolean),
        |d| Some(&d.report),
    )?
    .kind();
    if made.body.lumps().next().is_none() {
        return Err(OffsetError::NoSolid);
    }
    let bounds = b.bounding_box().ok_or_else(invalid)?;
    if opening {
        // A cut tangent to a rim can otherwise give two fans at one vertex.
        for _ in made.body.edges() {
            super::tick(cx, budget)?;
        }
        if let Some(bad) = scx_check::pinched(&made.body).first() {
            return Err(OffsetError::Boolean(
                scx_boolean::BooleanError::Unsupported(
                    scx_boolean::BooleanUnsupported::NonManifold {
                        at: scx_brep::Entity::Vertex(bad.vertex),
                    },
                ),
            ));
        }
        // Do not advance a neighbouring fragment that was not picked.
        for f in b.faces() {
            super::tick(cx, budget)?;
            if !ids.contains(&f.id())
                && made.body.face(f.id()).is_none()
                && scx_surface::same_surface(f.surface(), face.surface(), &bounds, b.resolution())
            {
                return Err(invalid());
            }
        }
    }
    let same =
        |f: Face<'_>| scx_surface::same_surface(f.surface(), &plane, &bounds, b.resolution());
    let faces = &mut made.changes.faces;
    for (g, src) in &mut faces.created {
        if src.iter().any(|o| matches!(o, Origin::Operand(..)))
            && made.body.face(*g).is_some_and(same)
        {
            *src = scx_brep::Origins::new(ids.iter().copied().map(Origin::Face).collect());
        }
    }
    for m in &mut faces.merged {
        if made.body.face(m.survivor).is_some_and(same)
            && m.taken.iter().any(|o| matches!(o, Origin::Operand(..)))
        {
            m.taken.retain(|o| !matches!(o, Origin::Operand(..)));
            faces.removed.retain(|g| !ids.contains(g));
            m.absorbed.extend_from_slice(ids);
            m.absorbed.sort_unstable();
        }
    }
    // Opposite normals consume the web. There is no new cap at
    // a complete breakthrough, and no face to select past it.
    if ids.iter().any(|&id| {
        made.body.face(id).is_some()
            || (faces.kept(id).is_empty() && !(opening && faces.removed.contains(&id)))
    }) {
        return Err(invalid());
    }
    Ok(super::own(made))
}

/// A cap cut at an intermediate level has a new id. If the next
/// level absorbs it into an existing floor, composition forwards its
/// origins as material from the new face. Transfer the original caps
/// themselves when they travelled as a whole, so selection follows
/// the floor both at contact and on the next step.
fn join_steps(first: Done<Moved>, cap: FaceId, step: Done<Moved>) -> Done<Moved> {
    let before = &first.changes.faces;
    let transfer = step
        .changes
        .faces
        .merged
        .iter()
        .find(|m| m.absorbed.contains(&cap))
        .and_then(|m| Some((m.survivor, before.origins(cap)?)))
        .map(|(survivor, origins)| {
            let sources: BTreeSet<_> = origins
                .iter()
                .filter_map(|&o| match o {
                    Origin::Face(f) if before.kept(f) == [cap] => Some(f),
                    _ => None,
                })
                .collect();
            (survivor, sources)
        });
    let mut result = first.then(step);
    let faces = &mut result.changes.faces;
    if let Some((id, sources)) = transfer
        && let Some(m) = faces.merged.iter_mut().find(|m| m.survivor == id)
    {
        m.taken
            .retain(|o| !matches!(o,Origin::Face(f) if sources.contains(f)));
        faces.removed.retain(|f| !sources.contains(f));
        m.absorbed.extend(sources);
        m.absorbed.sort_unstable();
        m.absorbed.dedup();
    }
    result
}

pub(super) fn move_end(
    b: &Brep,
    id: FaceId,
    request: Request<'_>,
    target: Option<&Surface>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let invalid = || super::topology(&[id]);
    let end = b.face(id).ok_or_else(invalid)?;
    let Some((p, out)) = outward_plane(end) else {
        return Ok(None);
    };
    let signed = match (request, target) {
        (Request::Motion(Motion::Offset(d)), _) => d.mm(),
        (_, Some(Surface::Plane(t)))
            if t.frame().z().as_vec().cross(out).length() <= 64. * f64::EPSILON =>
        {
            (t.frame().origin() - p).dot(out)
        }
        _ => return Ok(None),
    };
    let zone = b.resolution().zone().mm();
    let travel = signed.abs();
    let direction = signed.signum();
    if !travel.is_finite() || travel <= zone {
        return Ok(None);
    }

    let mut budget = cx.budget();
    if let Some(made) = cx.metered(&mut budget, |cx| resume(b, &[id], request, cx))? {
        return Ok(Some(made));
    }
    let Some(Levels {
        next: first,
        treads,
    }) = level(end, b, direction)
    else {
        return Ok(None);
    };
    let short = travel + zone < first;
    let opening = direction < 0.
        && matches!(request, Request::Motion(Motion::Offset(_)))
        && on_opening(end, short.then_some(out * signed), cx, &mut budget)?;
    if !opening && (short || treads.is_empty()) {
        return Ok(None);
    }

    if direction > 0. {
        // A tread within the zone of the end of the travel is landed on.
        let rise = treads
            .into_iter()
            .filter(|z| (z - travel).abs() <= zone)
            .min_by(|a, b| (a - travel).abs().total_cmp(&(b - travel).abs()))
            .unwrap_or(travel);
        let made = advance(b, id, rise, false, cx, &mut budget)?;
        cx.metered(&mut budget, |cx| crate::join::gate(&made.body, cx))?;
        return Ok(Some(made));
    }
    let first = if short { travel } else { first };
    let first = if opening {
        passage::station(end, end, first, zone, cx, &mut budget)?
    } else {
        first
    };
    let made = advance(b, id, first * direction, opening, cx, &mut budget)?;
    finish(&[id], made, signed, first, opening, cx, &mut budget).map(Some)
}

fn finish(
    ids: &[FaceId],
    mut made: Done<Moved>,
    signed: f64,
    first: f64,
    opening: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let invalid = || super::topology(ids);
    let zone = made.body.resolution().zone().mm();
    let direction = signed.signum();
    let mut travel = signed.abs();
    // Compare before subtraction. (step + zone) - step can round
    // above the zone and spuriously request a zero-thickness tool.
    let remaining = |total: f64, step: f64| {
        if total <= step + zone {
            0.
        } else {
            total - step
        }
    };
    travel = remaining(travel, first);
    let limit = made.body.faces().len();
    for _ in 0..=limit {
        let kept: Vec<_> = ids
            .iter()
            .flat_map(|&f| made.changes.faces.kept(f))
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        if travel <= zone || (opening && kept.is_empty()) {
            cx.metered(budget, |cx| crate::join::gate(&made.body, cx))?;
            return Ok(made);
        }
        if opening
            && let Some((step, distance)) = passage::step(&made.body, &kept, travel, cx, budget)?
        {
            made = join_steps(made, *kept.first().ok_or_else(invalid)?, step);
            travel = remaining(travel, distance);
            continue;
        }
        if !opening && kept.len() != 1 {
            return Err(invalid());
        }
        // A narrower opening can leave several parts of the same
        // moving wall. Take all of them to the earliest event before
        // reading their descendants again. A joined wall travels once.
        let mut until = f64::INFINITY;
        for &piece in &kept {
            let levels = level(
                made.body.face(piece).ok_or_else(invalid)?,
                &made.body,
                direction,
            )
            .ok_or_else(invalid)?;
            until = until.min(levels.next);
        }
        let contact = travel + zone >= until;
        let mut distance = if contact { until } else { travel };
        if opening && let [one] = kept.as_slice() {
            let front = made.body.face(*one).ok_or_else(invalid)?;
            distance = passage::station(front, front, distance, zone, cx, budget)?;
        }
        for piece in kept {
            let step = advance(&made.body, piece, distance * direction, opening, cx, budget)?;
            made = join_steps(made, piece, step);
        }
        travel = remaining(travel, distance);
    }
    Err(invalid())
}
