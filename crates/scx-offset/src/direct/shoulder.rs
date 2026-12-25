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
//! A support pulled back into the stock keeps its own footprint too
//! ([`super::pull`]).
use super::{BTreeSet, Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use crate::thin::outward_plane;
use scx_brep::op::{Closure, Mm, UsedUp};
use scx_brep::{EdgeShape, Entity, Face, FaceSide, Merge, Origin, RegionId, Use};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::{budget::Budget, extent3d::Extent3d, units::Length, vector3d::Point3};
use scx_planar::{CurveRegion, Region};

pub(super) fn neighbours(face: Face<'_>) -> BTreeSet<FaceId> {
    face.uses()
        .flat_map(|u| u.edge().fins())
        .map(|f| f.face)
        .filter(|&id| id != face.id())
        .collect()
}

/// A curve and the stretch of it used.
pub(super) type Piece = (Curve, Extent1d);

/// The parallel ends across the walls beside a support, ahead of it.
pub(super) struct Levels {
    /// Positive distance to the next one, on either side of the material.
    /// A side can disappear as well as join another tread.
    pub(super) next: f64,
    /// The distances to those that face as the support does.
    pub(super) treads: Vec<f64>,
}

pub(super) fn level(end: Face<'_>, b: &Brep, direction: f64) -> Option<Levels> {
    let (p, out) = outward_plane(end)?;
    let eps = 64. * f64::EPSILON;
    let mut next = f64::INFINITY;
    let mut treads = Vec::new();
    for w in neighbours(end) {
        let wall = b.face(w)?;
        match wall.surface() {
            Surface::Plane(t) if t.frame().z().as_vec().dot(out).abs() <= eps => {}
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(out).length() <= eps => {}
            _ => return None,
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

/// The faces of `b` that `made`, the whole edit, has nothing left of, as they closed: each of
/// `ends` passed them on its way of so much along its outward normal (row `PF7500`). They are
/// read on the body the edit was given, so a wall cut up on the way is one face here. The ends
/// themselves are not among them.
///
/// A face closes at its point farthest along the way. What shows it closed is that `made` has
/// nothing of it; its highest vertex within the way is only necessary, as a curved rim can stand
/// higher between its vertices. For such a rim how far that was is not told, nor where several
/// ends come near the face and do not reach that point after the same distance.
pub(super) fn passed(b: &Brep, ends: &[(FaceId, f64)], made: &Done<Moved>) -> Vec<Closure> {
    let zone = b.resolution().zone().mm();
    // An end, its plane, the way it goes, how far, and the box it goes through.
    let ways: Vec<_> = ends
        .iter()
        .filter_map(|&(id, d)| {
            let end = b.face(id)?;
            let (p, out) = outward_plane(end)?;
            let from = end.bounding_box()?;
            let to = Affine::translation(out * d).transformed_box(from)?;
            Some((id, p, out * d.signum(), d.abs(), Extent3d::union(from, to)))
        })
        .collect();
    let (mut level, mut other) = (Vec::new(), Vec::new());
    for &w in &made.changes.faces.removed {
        if ends.iter().any(|&(id, _)| id == w) || !made.changes.faces.kept(w).is_empty() {
            continue;
        }
        let Some(wall) = b.face(w) else { continue };
        // Those that come near it, or the one there is, each with the wall's height over it.
        let near = wall.bounding_box();
        let near: Vec<_> = ways
            .iter()
            .filter(|(.., over)| {
                ways.len() == 1 || near.is_none_or(|n| !n.are_disjoint(over, zone))
            })
            .map(|&(id, p, up, way, _)| {
                let height = move |q: Point3| (q - p).dot(up);
                let far = wall
                    .uses()
                    .map(|u| height(u.start().point()))
                    .fold(0., f64::max);
                (id, up, way, height, far)
            })
            .collect();
        let Some((id, up, _, height, far)) = near
            .iter()
            .find(|(_, _, way, _, far)| *far > zone && *far <= way + zone)
        else {
            continue;
        };
        let on_rim = |e: &scx_brep::Edge<'_>| {
            [e.start(), e.end()]
                .iter()
                .all(|v| far - height(v.point()) <= zone)
        };
        // A line is no higher than its ends, nor is an arc in a level plane.
        let straight = wall.uses().all(|u| match u.edge().shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => true,
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => c.frame().z().as_vec().cross(*up).length() <= 64. * f64::EPSILON,
            _ => false,
        });
        let told = straight && near.iter().all(|(.., f)| (f - far).abs() <= zone);
        let rim = wall.uses().map(Use::edge).find(on_rim);
        let top = wall
            .uses()
            .map(|u| u.start().point())
            .find(|&q| far - height(q) <= zone);
        let Some(at) = rim.and_then(scx_brep::Edge::middle).or(top) else {
            continue;
        };
        let across = rim.and_then(|e| e.fins().map(|x| x.face).find(|&f| f != w));
        let used = UsedUp {
            face: w,
            at: [at.x, at.y, at.z].map(Mm::new),
            met: across.map_or_else(Vec::new, |f| vec![*id, f]),
            asked: None,
        };
        if told { &mut level } else { &mut other }.push((used, *far));
    }
    let mut out = Closure::events(b, level, zone);
    out.extend(
        Closure::events(b, other, zone)
            .into_iter()
            .map(|c| Closure { after: None, ..c }),
    );
    out
}

pub(super) fn advance(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    distance: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let outline = b.face(id).map_or_default(|f| pieces(f.uses()));
    advance_over(b, (id, own), &outline, distance, cx, budget)
}

/// The curves along `uses`.
pub(super) fn pieces<'b>(uses: impl Iterator<Item = Use<'b>>) -> Vec<Piece> {
    uses.filter_map(|u| match u.edge().shape() {
        EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
        EdgeShape::Collapsed => None,
    })
    .collect()
}

/// The one region `outline` bounds in `frame`'s plane. `id` is the face
/// a refusal names.
fn profile(
    b: &Brep,
    id: FaceId,
    outline: &[Piece],
    frame: &Frame,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<CurveRegion, OffsetError> {
    let before = budget.used();
    let regions = scx_planar::regions_in_frame(outline, frame, b.resolution(), budget, cx.stop)
        .map_err(|_| {
            if cx.stop.is_set() {
                OffsetError::Stopped
            } else if budget.remaining() == 0 {
                OffsetError::Exhausted
            } else {
                super::topology(&[id])
            }
        })?;
    cx.scratch.note_charged(budget.used() - before);
    let mut regions = regions.into_iter();
    match (regions.next(), regions.next()) {
        (Some(one), None) => Ok(one),
        _ => Err(super::topology(&[id])),
    }
}

/// The prism a footprint sweeps.
pub(super) struct Prism {
    body: Brep,
    /// Its caps at the start and the end of the span.
    caps: [FaceId; 2],
    /// The sides in the holes of its region, by hole.
    gaps: Vec<Vec<FaceId>>,
    region: Region,
}

/// The prism over the one region `outline` bounds in `frame`'s plane.
/// `id` is the face a refusal names.
pub(super) fn prism(
    b: &Brep,
    id: FaceId,
    outline: &[Piece],
    frame: &Frame,
    span: scx_make::Span,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Prism, OffsetError> {
    let CurveRegion { region, joins } = profile(b, id, outline, frame, cx, budget)?;
    let made = cx
        .metered(budget, |cx| {
            scx_make::extrude_joined(&region, &joins, frame, span, cx)
        })
        .map_err(|e| super::feature::construction(&e))?;
    Ok(Prism {
        caps: [made.faces.start, made.faces.end],
        gaps: made.faces.walls.into_iter().skip(1).collect(),
        body: made.body,
        region,
    })
}

/// The lump whose stock lies behind `face`.
fn lump(face: Face<'_>) -> Option<RegionId> {
    [FaceSide::Front, FaceSide::Back]
        .map(|side| face.shell(side).region())
        .into_iter()
        .find(|r| r.is_solid() && !r.is_outside())
        .map(scx_brep::Region::id)
}

/// The lumps that hold any face of `own`.
pub(super) fn lumps(b: &Brep, own: &BTreeSet<FaceId>) -> BTreeSet<RegionId> {
    own.iter()
        .filter_map(|&f| b.face(f).and_then(lump))
        .collect()
}

/// The faces of the lump `end` bounds. A pull cuts that lump alone: what
/// else the footprint would sweep is stock nobody picked.
pub(super) fn own_faces(b: &Brep, end: Face<'_>) -> BTreeSet<FaceId> {
    let own = lump(end);
    b.faces()
        .filter(|&f| own.is_some() && lump(f) == own)
        .map(Face::id)
        .collect()
}

/// `b` less the part of `tool` in the lumps `own` bound, faces of what
/// is left of the end's lump, and each set of `tool`'s faces `named` as the
/// operand's that was taken off. `id` is the face a refusal names.
///
/// # Errors
///
/// The Booleans', and [`OffsetError::NoSolid`] where nothing is left.
pub(super) fn cut<const N: usize>(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    tool: &Prism,
    named: [&[FaceId]; N],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Done<Moved>, [BTreeSet<FaceId>; N]), OffsetError> {
    let invalid = || super::topology(&[id]);
    let lumps = lumps(b, own);
    let zone = b.resolution().zone().mm();
    let reach = tool.body.bounding_box().ok_or_else(invalid)?;
    // The prism holds stock of the end's lump, so it meets another only
    // across that one's faces.
    let meets = b.faces().any(|f| {
        lump(f).is_some_and(|l| !lumps.contains(&l))
            && f.bounding_box()
                .is_none_or(|e| !e.are_disjoint(&reach, zone))
    });
    // perf: one more Boolean where the prism comes near another lump.
    let inside = if meets {
        let lumps: Vec<RegionId> = lumps.into_iter().collect();
        let (alone, _) = b.part(&lumps, cx.doc).map_err(|_| invalid())?;
        Some(super::stage(
            cx,
            budget,
            |cx| {
                scx_boolean::boolean(&tool.body, &alone, scx_boolean::BooleanOp::Intersect, cx)
                    .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?)
    } else {
        None
    };
    let named = named.map(|faces| match &inside {
        Some(part) => faces
            .iter()
            .flat_map(|&c| part.changes.faces.kept(c))
            .collect(),
        None => faces.iter().copied().collect(),
    });
    let off = inside.as_ref().map_or(&tool.body, |part| &part.body);
    let made = super::stage(
        cx,
        budget,
        |cx| {
            crate::shell::solid_boolean(b, off, scx_boolean::BooleanOp::Subtract, cx)
                .map_err(OffsetError::Boolean)
        },
        |d| Some(&d.report),
    )?;
    let made: Done<Moved> = made.kind();
    if made.body.lumps().next().is_none() {
        return Err(OffsetError::NoSolid);
    }
    Ok((made, named))
}

/// The face of the end's own lump that the sweep of `region` stops on,
/// having come to it through a space: one in `plane` that faces as the
/// end does and shares area with the region.
fn stops_on(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    (region, frame): (&Region, &Frame),
    on: impl Fn(Face<'_>) -> bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<FaceId>, OffsetError> {
    let lumps = lumps(b, own);
    let holds = |f: Face<'_>| lump(f).is_some_and(|l| lumps.contains(&l));
    for face in b.faces().filter(|&f| f.id() != id && holds(f) && on(f)) {
        let f = face.id();
        let there = profile(b, f, &pieces(face.uses()), frame, cx, budget)?;
        let before = budget.used();
        let shared = scx_planar::boolean(
            &[region],
            &[&there.region],
            scx_planar::RegionOp::Intersect,
            b.resolution(),
            budget,
            cx.stop,
        )
        .map_err(|e| match e {
            scx_planar::RegionBooleanError::Stopped => OffsetError::Stopped,
            scx_planar::RegionBooleanError::Exhausted(_) => OffsetError::Exhausted,
            _ => super::topology(&[id, f]),
        })?;
        cx.scratch.note_charged(budget.used() - before);
        if !shared.is_empty() {
            return Ok(Some(f));
        }
    }
    Ok(None)
}

/// The sides of `tool` in the holes of the end `id`, but where what the hole shows is the stock the
/// post stands on ([`crate::planar::stock_behind`]).
fn open_gaps(b: &Brep, id: FaceId, tool: &Prism) -> Vec<FaceId> {
    if tool.gaps.is_empty() {
        return Vec::new();
    }
    let zone = b.resolution().zone().mm();
    let kept: Vec<Point3> = crate::planar::stock_behind(b, id)
        .into_iter()
        .flat_map(|l| l.uses().map(|u| u.start().point()))
        .collect();
    let on_kept = |f: FaceId| {
        tool.body.face(f).is_some_and(|f| {
            f.uses().any(|u| {
                kept.iter()
                    .any(|&p| (u.start().point() - p).length() <= zone)
            })
        })
    };
    tool.gaps
        .iter()
        .filter(|hole| !hole.iter().any(|&f| on_kept(f)))
        .flatten()
        .copied()
        .collect()
}

/// [`advance`] over `outline`, in the support's plane, for the support's
/// own.
pub(super) fn advance_over(
    b: &Brep,
    (id, own): (FaceId, &BTreeSet<FaceId>),
    outline: &[Piece],
    distance: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let invalid = || super::topology(&[id]);
    let face = b.face(id).ok_or_else(invalid)?;
    let Surface::Plane(s) = face.surface() else {
        return Err(invalid());
    };
    let frame = s.frame();
    let (_, out) = outward_plane(face).ok_or_else(invalid)?;
    let rise = distance * frame.z().as_vec().dot(out);
    let span = scx_make::Span::new(Length::from_mm(rise.min(0.)), Length::from_mm(rise.max(0.)));
    let plane = face
        .surface()
        .transformed(&Affine::translation(out * distance))
        .map_err(|_| invalid())?
        .0;
    let tool = prism(b, id, outline, frame, span, cx, budget)?;
    // The cap the end becomes, by its place in the span.
    let [start, stop] = tool.caps;
    let ahead = if rise > 0. { stop } else { start };
    let (mut made, caps) = if distance > 0. {
        let made = super::stage(
            cx,
            budget,
            |cx| {
                crate::shell::solid_boolean(b, &tool.body, scx_boolean::BooleanOp::Union, cx)
                    .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?;
        (made.kind(), BTreeSet::from([ahead]))
    } else {
        let gaps = open_gaps(b, id, &tool);
        let (made, [caps, gaps]) = cut(b, (id, own), &tool, [&[ahead], &gaps], cx, budget)?;
        // A side of the tool in a hole of the end bounds stock only past the hole's own end.
        let stands =
            |o: &Origin| matches!(o, Origin::Operand(_, Entity::Face(f)) if gaps.contains(f));
        let faces = &made.changes.faces;
        let created = faces.created.iter().any(|c| c.1.iter().any(stands));
        if created || faces.merged.iter().any(|m| m.taken.iter().any(stands)) {
            let refused = scx_local::MoveRefusal::PassesEnd { faces: vec![id] };
            return Err(OffsetError::Local(
                scx_local::LocalRefusal::Move(refused).into(),
            ));
        }
        (made, caps)
    };
    // The end is what the cap left, by its lineage: another face of the
    // body may lie in the same plane.
    let of_cap = |o: &Origin| matches!(o, Origin::Operand(_, Entity::Face(f)) if caps.contains(f));
    let faces = &mut made.changes.faces;
    for (_, src) in &mut faces.created {
        if src.iter().any(of_cap) {
            *src = scx_brep::Origins::new(vec![Origin::Face(id)]);
        }
    }
    for m in &mut faces.merged {
        if m.taken.iter().any(of_cap) {
            m.taken.retain(|o| !matches!(o, Origin::Operand(..)));
            faces.removed.retain(|&g| g != id);
            m.absorbed.push(id);
            m.absorbed.sort_unstable();
        }
    }
    if faces.kept(id).is_empty() {
        // The cap bounds no stock. It lies on a face the pull came to
        // through a space, which takes the end in, or the end is gone.
        let bounds = b.bounding_box().ok_or_else(invalid)?;
        let slide = Affine::translation(out * distance);
        let (there, _) = frame.transformed(&slide).ok_or_else(invalid)?;
        let on = |f: Face<'_>| {
            scx_surface::same_surface(f.surface(), &plane, &bounds, b.resolution())
                && outward_plane(f).is_some_and(|(_, n)| n.dot(out) > 0.)
        };
        let met = stops_on(b, (id, own), (&tool.region, &there), on, cx, budget)?;
        if let Some(onto) = met.and_then(|f| faces.kept(f).first().copied()) {
            faces.removed.retain(|&g| g != id);
            if let Some(m) = faces.merged.iter_mut().find(|m| m.survivor == onto) {
                m.absorbed.push(id);
                m.absorbed.sort_unstable();
            } else {
                faces.merged.push(Merge {
                    survivor: onto,
                    absorbed: vec![id],
                    taken: Vec::new(),
                });
                faces.merged.sort_unstable();
            }
        } else if distance > 0. {
            return Err(invalid());
        }
    }
    if made.body.face(id).is_some() {
        return Err(invalid());
    }
    Ok(super::own(made))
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
    let travel = signed;
    if !travel.is_finite() || travel <= zone {
        return Ok(None);
    }
    let Some(Levels {
        next: first,
        treads,
    }) = level(end, b, 1.)
    else {
        return Ok(None);
    };
    if treads.is_empty() || travel + zone < first {
        return Ok(None);
    }
    let mut budget = cx.budget();
    // A tread within the zone of the end of the travel is landed on.
    let rise = treads
        .into_iter()
        .filter(|z| (z - travel).abs() <= zone)
        .min_by(|a, b| (a - travel).abs().total_cmp(&(b - travel).abs()))
        .unwrap_or(travel);
    let mut made = advance(b, (id, &own_faces(b, end)), rise, cx, &mut budget)?;
    made.report.closed = passed(b, &[(id, rise)], &made);
    cx.metered(&mut budget, |cx| crate::join::gate_moved(&made.body, cx))?;
    Ok(Some(made))
}
