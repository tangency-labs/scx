// Written for solidcorex. Apache-2.0.
//! A bevel on a circular edge can end on a clipping plane. Once
//! that plane misses the smaller parallel, the old triple point
//! is gone. Cut the same cone on the moved stock, then put back
//! the round on the other side of the cap.
use super::super::{BlendWhy, Route, unsupported};
use super::{AskSize, Brep, Carried, Cx, Done, FaceId, Length, OffsetError, Section, Surface};
use crate::thin::outward_plane;
use scx_brep::{EdgeShape, Face};
use scx_curve::Curve;
use scx_local::{LocalError, LocalRefusal, Moved, ReplaceRefusal};

const EPS: f64 = 128. * f64::EPSILON;
struct Land {
    face: FaceId,
    cap: FaceId,
    wall: FaceId,
    tips: Vec<FaceId>,
    contact: Option<[FaceId; 2]>,
}

fn across<'a>(body: &'a Brep, edge: scx_brep::Edge<'a>, id: FaceId) -> Option<Face<'a>> {
    if edge.fins().len() != 2 {
        return None;
    }
    body.face(edge.fins().find(|f| f.face != id)?.face)
}

fn triangle(face: Face<'_>) -> bool {
    face.loops().len() == 1
        && face.loops().next().is_some_and(|l| l.len() == 3)
        && face.uses().all(|u| {
            matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
}

// An end stop is radial and square to the clipping plane. Never
// absorb a triangle just because it has an edge on the cone.
fn stop(body: &Brep, face: Face<'_>, tip: Face<'_>, cap: FaceId) -> Option<FaceId> {
    if !triangle(tip) {
        return None;
    }
    let Surface::Cone(cone) = face.surface() else {
        return None;
    };
    let (p, v) = outward_plane(tip)?;
    // Test the plane on the finite triangle. A normal computed
    // from the difference of two close world points is a poor
    // angular witness for a small stop far from the origin.
    let zone = body.resolution().zone().mm();
    let axis = cone.frame().z().as_vec();
    let origin = cone.frame().origin();
    if (origin - p).dot(v).abs() > zone {
        return None;
    }
    let mut side = None;
    let mut foot = false;
    for u in tip.uses() {
        let next = across(body, u.edge(), tip.id())?;
        if next.id() == face.id() {
            continue;
        }
        if next.id() == cap {
            foot = true;
            continue;
        }
        let (_, n) = outward_plane(next)?;
        let radial = axis.cross(n).normalized()?.as_vec();
        if tip
            .uses()
            .any(|e| (e.start().point() - origin).dot(radial).abs() > zone)
            || side.replace(next.id()).is_some()
        {
            return None;
        }
    }
    foot.then_some(side?)
}

fn adjacent<'a>(body: &'a Brep, gap: &[FaceId]) -> Option<Face<'a>> {
    let mut cone = None;
    for id in gap {
        let face = body.face(*id)?;
        if matches!(face.surface(), Surface::Cone(_)) {
            return Some(face);
        }
        if triangle(face) {
            for u in face.uses() {
                let other = across(body, u.edge(), *id)?;
                if matches!(other.surface(), Surface::Cone(_)) {
                    if cone.is_some_and(|c: Face<'_>| c.id() != other.id()) {
                        return None;
                    }
                    cone = Some(other);
                }
            }
        }
    }
    cone
}

fn read(body: &Brep, err: &OffsetError) -> Option<Land> {
    let OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(why))) = err else {
        return None;
    };
    let (face, gap) = match why {
        ReplaceRefusal::GapDoesNotClose { faces, .. } if (2..=3).contains(&faces.len()) => {
            (adjacent(body, faces)?, faces.as_slice())
        }
        // At tangency a vertex can still be placed. The old trim can
        // then double back on itself. Require a contact on the new
        // stock before trying a fresh trim of this very cone.
        ReplaceRefusal::LoopCrossesItself { face } | ReplaceRefusal::LoopsUnchecked { face } => {
            (body.face(*face)?, &[][..])
        }
        _ => return None,
    };
    let Surface::Cone(cone) = face.surface() else {
        return None;
    };
    if (cone.slope().abs() - 1.).abs() > EPS
        || face.loops().len() != 1
        || !(4..=6).contains(&face.loops().next()?.len())
    {
        return None;
    }
    let mut cap = None;
    let mut wall = None;
    let mut ends = Vec::new();
    for u in face.uses() {
        let edge = u.edge();
        let other = across(body, edge, face.id())?;
        if let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = edge.shape()
        {
            if edge.start().id() == edge.end().id()
                || c.frame()
                    .z()
                    .as_vec()
                    .cross(cone.frame().z().as_vec())
                    .length()
                    > EPS
            {
                return None;
            }
            match other.surface() {
                Surface::Plane(_) if cap.is_none() => cap = Some((other, c)),
                Surface::Cylinder(_) if wall.is_none() => wall = Some((other, c)),
                _ => return None,
            }
        } else {
            outward_plane(other)?;
            ends.push((
                other,
                matches!(
                    edge.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                ),
            ));
        }
    }
    let (cap, near) = cap?;
    let (wall, far) = wall?;
    let mut tips = Vec::new();
    let mut sides = Vec::new();
    for (other, line) in ends {
        if line {
            tips.push((other.id(), stop(body, face, other, cap.id())?));
        } else {
            sides.push(other.id());
        }
    }
    let [first, second] = sides.as_slice() else {
        return None;
    };
    if first == second || tips.len() > 2 || tips.iter().any(|(_, s)| !sides.contains(s)) {
        return None;
    }
    let touches = if gap.is_empty() {
        tips.is_empty()
    } else if gap.len() == 2 {
        tips.iter()
            .any(|(tip, side)| gap.contains(tip) && (gap.contains(side) || gap.contains(&cap.id())))
    } else if !gap.contains(&face.id()) {
        tips.len() == 2 && gap.contains(&cap.id()) && tips.iter().all(|(tip, _)| gap.contains(tip))
    } else {
        gap.contains(&cap.id()) && sides.iter().any(|id| gap.contains(id))
    };
    let (_, n) = outward_plane(cap)?;
    let width = (near.frame().origin() - far.frame().origin()).dot(n);
    let zone = body.resolution().zone().mm();
    if !touches
        || cone.radius().mm() <= zone
        || n.cross(cone.frame().z().as_vec()).length() > EPS
        || width <= zone
        || (far.radius().mm() - near.radius().mm() - width).abs() > zone
    {
        return None;
    }
    Some(Land {
        contact: gap.is_empty().then_some([*first, *second]),
        face: face.id(),
        cap: cap.id(),
        wall: wall.id(),
        tips: tips.into_iter().map(|(id, _)| id).collect(),
    })
}

pub(super) fn retry(
    body: &Brep,
    carried: &[Carried],
    error: OffsetError,
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<Moved>, OffsetError>,
) -> Result<Done<Moved>, OffsetError> {
    let Some(land) = read(body, &error) else {
        return Err(error);
    };
    let mut budget = cx.budget();
    // A side moving along the round may not have had to carry it.
    // Read the cap on the original body before stripping both together.
    let following = if carried.is_empty() {
        cx.metered(&mut budget, |cx| {
            super::prepare_turn(body, &[land.cap], &[], cx)
        })?
    } else {
        None
    };
    let carried = if let Some(extra) = &following {
        if extra.corner.is_some() {
            return Err(error);
        }
        extra.carried.as_slice()
    } else {
        carried
    };
    if let [round] = carried {
        if round.section != Section::Circle
            || !matches!(round.size, AskSize::Radius(_))
            || !round.supports.contains(&land.cap)
            || round.supports.contains(&land.wall)
        {
            return Err(error);
        }
    } else if !carried.is_empty() {
        return Err(error);
    }
    let bad = || unsupported(land.face, BlendWhy::Supports);
    // Removing these in sequence can require proving clearance from a
    // wall which is itself part of the repair. Heal them in one call.
    let mut gone = land.tips;
    gone.push(land.face);
    gone.extend(carried.iter().map(|r| r.face));
    let mut removed = crate::direct::stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_picks_alone(body, &gone, cx).map_err(OffsetError::Local),
        |out| Some(&out.report),
    )?;
    for id in carried
        .iter()
        .flat_map(|r| r.supports)
        .chain([land.wall, land.cap])
    {
        if removed.changes.faces.kept(id) != [id]
            || removed.body.face(id).map(Face::surface) != body.face(id).map(Face::surface)
        {
            return Err(bad());
        }
    }
    cx.metered(&mut budget, |cx| crate::join::gate(&mut removed.body, cx))?;
    let moved = cx.metered(&mut budget, |cx| step(&removed.body, cx))?;
    let (p, n) = outward_plane(moved.body.face(land.cap).ok_or_else(bad)?).ok_or_else(bad)?;
    let (_, before) = outward_plane(body.face(land.cap).ok_or_else(bad)?).ok_or_else(bad)?;
    if n.cross(before).length() > EPS
        || n.dot(before) <= 0.
        || moved.body.face(land.wall).map(Face::surface) != body.face(land.wall).map(Face::surface)
    {
        return Err(bad());
    }
    // A split or a second rim between these supports would make the
    // edge to chamfer ambiguous. The wall also has to be unchanged.
    {
        let cap = moved.body.face(land.cap).ok_or_else(bad)?;
        let mut rails = cap
            .uses()
            .filter(|u| u.edge().fins().any(|f| f.face == land.wall));
        if !rails.next().is_some_and(|u| {
            matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        }) || rails.next().is_some()
        {
            return Err(bad());
        }
    }
    let old = body.face(land.face).ok_or_else(bad)?;
    let far = old
        .uses()
        .find(|u| u.edge().fins().any(|f| f.face == land.wall))
        .ok_or_else(bad)?;
    // The old outer rail fixes the cone in space. Copying the
    // original setback would move the cone along with the cap.
    let width = (p - far.start().point()).dot(n);
    if width <= body.resolution().zone().mm() {
        return Err(bad());
    }
    if let Some(sides) = land.contact {
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = far.edge().shape()
        else {
            return Err(error);
        };
        // Distance in the cap plane from the new circle centre to
        // the line where a clipping plane cuts the cap. A parallel
        // plane cannot supply such a line.
        let center = c.frame().origin() + n * width;
        let radius = c.radius().mm() - width;
        let zone = body.resolution().zone().mm();
        if radius <= zone
            || !sides.into_iter().any(|side| {
                moved
                    .body
                    .face(side)
                    .and_then(outward_plane)
                    .is_some_and(|(point, normal)| {
                        let sine = normal.cross(n).length();
                        sine > EPS
                            && ((point - center).dot(normal).abs() / sine - radius).abs() <= zone
                    })
            })
        {
            return Err(error);
        }
    }
    let carry = Carried {
        face: land.face,
        supports: [land.wall, land.cap],
        size: AskSize::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(width))),
        section: Section::Chord,
        route: Route::Reblend,
        linked: false,
        picked: false,
        stretches: None,
    };
    let stock = removed.kind().then(moved);
    let cut = cx.metered(&mut budget, |cx| {
        super::rebuild(
            body,
            &super::OwnSurfaces::new(),
            &[carry],
            stock,
            (&[], super::Offsetting::Faces, super::MixedPatch::Current),
            cx,
            |_, _| Ok(None),
        )
    })?;
    let out = if carried.is_empty() {
        cut
    } else {
        cx.metered(&mut budget, |cx| {
            super::apply_turn(
                body,
                carried,
                cut,
                (&[], super::MixedPatch::Current),
                cx,
                |_, _| Ok(None),
            )
        })?
    };
    let fresh = out.changes.faces.kept(land.face);
    let [new] = fresh.as_slice() else {
        return Err(bad());
    };
    let now = out.body.face(*new).ok_or_else(bad)?.surface();
    let extent = out.body.bounding_box().ok_or_else(bad)?;
    if !matches!(now, Surface::Cone(_))
        || !scx_surface::same_surface(old.surface(), now, &extent, body.resolution())
        || !scx_surface::same_surface(now, old.surface(), &extent, body.resolution())
    {
        return Err(bad());
    }
    Ok(out)
}
