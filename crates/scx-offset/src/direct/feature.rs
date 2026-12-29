// Written for solidcorex. Apache-2.0.
//! Move the material of a closed pocket or projection in its support.
//! A tool is bounded by the actual gap closures, not an arbitrary depth.
use super::{Affine, BTreeSet, Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, Vec3};
use crate::OffsetDefect;
use scx_boolean::BooleanOp;
use scx_brep::{FaceSide, Origin, Origins, op::Report};
use scx_num::extent3d::Extent3d;
use scx_num::{expansion::Expansion, frame::Frame, interval::Ivl, units::Length, vector3d::Point3};

/// Subtraction of the two rounded cylinder origins can leave a
/// small axial component in a replacement's recovered displacement.
fn axial_slack(body: &Brep, selected: &[FaceId], v: Vec3) -> f64 {
    let origin = selected
        .iter()
        .filter_map(|&id| bore(body, id))
        .map(|(_, c)| c.frame().origin().max_dimension())
        .fold(0., f64::max);
    (64. * f64::EPSILON * (origin + v.length())).min(body.resolution().zone().mm())
}

/// The rims at which the selected faces leave the rest of the body must
/// be complete inner loops on supports invariant under this motion.
/// A blind feature's planar floor can run with its walls.
fn bounded(b: &Brep, selected: &[FaceId], v: Vec3) -> Option<(Vec<FaceId>, BTreeSet<FaceId>)> {
    let slack = axial_slack(b, selected, v);
    let mut picked: BTreeSet<_> = selected.iter().copied().collect();
    let mut supports = BTreeSet::new();
    for f in b.faces() {
        if picked.contains(&f.id()) {
            continue;
        }
        for lp in f.loops() {
            let meets = |e: scx_brep::Edge<'_>| e.fins().any(|fin| picked.contains(&fin.face));
            if !lp.uses().any(|u| meets(u.edge())) {
                continue;
            }
            let Surface::Plane(p) = f.surface() else {
                return None;
            };
            if p.frame().z().as_vec().dot(v).abs() > slack || !lp.uses().all(|u| meets(u.edge())) {
                return None;
            }
            if lp.record().is_outer(f.surface()) == Some(false) {
                supports.insert(f.id());
            } else if f.loops().count() == 1 {
                picked.insert(f.id());
            } else {
                return None;
            }
        }
    }
    (!supports.is_empty()).then(|| (picked.into_iter().collect(), supports))
}

/// Whether a selected cylinder, moved by `delta`, comes to touch a flat
/// of `stock` along a line. A tool `carried` as it stands keeps its
/// heights, and a flat wholly above or below it, such as the wall of a
/// cavity under a post, is not met. One cut anew through the stock can
/// be longer than it was.
fn internal_contact(
    b: &Brep,
    stock: &Brep,
    picked: &[FaceId],
    delta: Vec3,
    carried: bool,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let mut budget = cx.budget();
    let zone = b.resolution().zone().mm();
    for wall in picked.iter().filter_map(|&id| b.face(id)) {
        let Surface::Cylinder(c) = wall.surface() else {
            continue;
        };
        let axis = c.frame().z().as_vec();
        let centre = c.frame().origin() + delta;
        let r = c.radius().mm();
        let own = if carried {
            span(wall, centre, axis, cx, &mut budget)?.map(|s| s.heights)
        } else {
            None
        };
        for f in stock.faces() {
            super::tick(cx, &mut budget)?;
            let Surface::Plane(p) = f.surface() else {
                continue;
            };
            let sign = if f.shell(FaceSide::Front).region().is_solid() {
                -1.
            } else {
                1.
            };
            let n = p.frame().z().as_vec() * sign;
            if n.dot(axis).abs() > 64. * f64::EPSILON
                || ((p.frame().origin() - centre).dot(n) - r).abs() > zone
            {
                continue;
            }
            if let Some(a) = own
                && let Some(Span { heights: b, .. }) = span(f, centre, axis, cx, &mut budget)?
                && (a[0] - b[1]).max(b[0] - a[1]) > zone
            {
                continue;
            }
            // The plane alone is not enough. Project the finite rim
            // across the tangent ruling. At a gap of r - zone a disk
            // grown to r + zone cuts a half-chord of 2 sqrt(r zone).
            let across = axis.cross(n);
            let strip = 2. * (r * zone).sqrt();
            let mut met = true;
            for side in [across, -across] {
                let clear = |p: Point3| (p - centre).dot(side) > strip;
                let mut apart = true;
                for u in f.uses() {
                    let edge = u.edge();
                    pay_edge(edge, cx, &mut budget)?;
                    apart = if straight(edge) {
                        clear(edge.start().point()) && clear(edge.end().point())
                    } else {
                        edge.bounding_box()
                            .is_some_and(|b| b.corners().into_iter().all(clear))
                    };
                    if !apart {
                        break;
                    }
                }
                if apart {
                    met = false;
                    break;
                }
            }
            if met {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// A bounded planar or cylindrical face lies in the convex hull of
/// its rim. To clear a plane over the whole translation, clear it at
/// both ends of every line and over each circular edge's entire disk.
fn clears_plane(face: scx_brep::Face<'_>, v: Vec3, plane: &Frame, inward: Vec3, gap: f64) -> bool {
    use scx_curve::Curve;
    if !matches!(face.surface(), Surface::Plane(_) | Surface::Cylinder(_))
        || face.bounding_box().is_none()
    {
        return false;
    }
    let reach = gap + face.rim_accuracy().map_or(0., |a| a.length().mm()) - v.dot(inward).min(0.);
    let height = |p: Point3| (p - plane.origin()).dot(inward);
    face.uses().all(|u| {
        let e = u.edge();
        let scx_brep::EdgeShape::Curve { curve, .. } = e.shape() else {
            return false;
        };
        match curve {
            Curve::Line(_) => height(e.start().point()) > reach && height(e.end().point()) > reach,
            Curve::Circle(c) => {
                height(c.frame().origin())
                    > reach + c.radius().mm() * inward.cross(c.frame().z().as_vec()).length()
            }
            _ => false,
        }
    })
}

/// The rims slide in the planes found by `bounded`. Every stationary
/// edge of those planes must also bound a face the moving feature clears.
/// Thus no rim can leave its support or reach a stationary opening.
fn clear(body: &Brep, picked: &[FaceId], supports: &BTreeSet<FaceId>, v: Vec3) -> bool {
    let clearance = body.resolution().zone().mm() + axial_slack(body, picked, v);
    for f in body
        .faces()
        .filter(|f| picked.binary_search(&f.id()).is_err() && !supports.contains(&f.id()))
    {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let n = p.frame().z().as_vec();
        let inward = if f.shell(FaceSide::Front).region().is_solid() {
            n
        } else {
            -n
        };
        let gap = clearance + f.rim_accuracy().map_or(0., |a| a.length().mm());
        if !picked.iter().all(|&id| {
            body.face(id)
                .is_some_and(|g| clears_plane(g, v, p.frame(), inward, gap))
        }) {
            return false;
        }
    }
    supports.iter().all(|&id| {
        body.face(id).is_some_and(|f| {
            f.uses()
                .all(|u| u.edge().fins().any(|a| !supports.contains(&a.face)))
        })
    })
}

fn bore(body: &Brep, id: FaceId) -> Option<(scx_brep::Face<'_>, &scx_surface::Cylinder)> {
    let wall = body.face(id)?;
    let Surface::Cylinder(c) = wall.surface() else {
        return None;
    };
    (wall.shell(FaceSide::Front).region().is_solid() == (c.sense().sign() > 0.))
        .then_some((wall, c))
}

/// A caller may omit the two sides of a slot that slide in their own
/// planes. Add a missing side only on the same closed inner rim as all
/// picks, and only if the given translation preserves its plane exactly.
fn rim_walls(body: &Brep, ids: &[FaceId], v: Vec3) -> Option<Vec<FaceId>> {
    use scx_num::expansion::{dot3, vec3};
    if ids.len() < 2 || !v.is_finite() {
        return None;
    }
    let selected: BTreeSet<_> = ids.iter().copied().collect();
    if selected.len() != ids.len() {
        return None;
    }
    let motion = vec3(v);
    let first = body.face(*selected.first()?)?;
    for (id, _) in side_rims(first) {
        let cap = body.face(id)?;
        if !matches!(cap.surface(), Surface::Plane(_)) {
            continue;
        }
        for lp in cap.loops() {
            if lp.record().is_outer(cap.surface()) != Some(false) {
                continue;
            }
            let walls: BTreeSet<_> = lp
                .uses()
                .flat_map(|u| u.edge().fins().map(|fin| fin.face))
                .filter(|&f| f != id)
                .collect();
            if walls.len() > selected.len()
                && walls.is_superset(&selected)
                && walls.difference(&selected).all(|&f| {
                    body.face(f).is_some_and(|wall| match wall.surface() {
                        Surface::Plane(p) => {
                            dot3(&motion, &vec3(p.frame().z().as_vec())).sign() == 0
                        }
                        _ => false,
                    })
                })
            {
                return Some(walls.into_iter().collect());
            }
        }
    }
    None
}

pub(super) mod polygon;

/// A single, straight cut can be carried through a plate. Both ends of
/// *every* wall must be on the same pair of caps. This rules out a blind
/// floor, a taper, a shelf, a second storey and a second piece of stock.
struct Slab {
    cap: FaceId,
    frame: Frame,
    outline: Vec<super::shoulder::Piece>,
    round_only: bool,
}

fn slab(
    body: &Brep,
    ids: &[FaceId],
    map: &Affine,
    ruling: Option<Vec3>,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Slab>, OffsetError> {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    if ids.len() == 1 && ids.first().and_then(|&id| bore(body, id)).is_none() {
        return Ok(None);
    }
    let Some((picked, supports)) = bounded(body, ids, Vec3::ZERO) else {
        return Ok(None);
    };
    if picked.len() != ids.len() || supports.len() != 2 || body.lumps().count() != 1 {
        return Ok(None);
    }
    let Some(face) = supports.first().and_then(|&id| body.face(id)) else {
        return Ok(None);
    };
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    let axis = plane.frame().z().as_vec();
    let mut rims = face.loops().filter(|l| {
        l.uses().any(|u| {
            u.edge()
                .fins()
                .any(|fin| picked.binary_search(&fin.face).is_ok())
        })
    });
    let Some(lp) = rims.next() else {
        return Ok(None);
    };
    if rims.next().is_some() || lp.uses().count() != picked.len() {
        return Ok(None);
    }
    // Keep the existing section route for moving circles among circles.
    let line = |edge: scx_brep::Edge<'_>| {
        matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    };
    let round_only = !face.loops().any(|l| {
        l.record().is_outer(face.surface()) == Some(false) && l.uses().any(|u| line(u.edge()))
    });
    // A roundoff-level direction difference must also be negligible
    // over the entire construction, including its extension beyond the box.
    let Some(bounds) = body.bounding_box() else {
        return Ok(None);
    };
    let reach = 4. * bounds.max_length()
        + bounds.max_dimension()
        + map.apply(plane.frame().origin()).max_dimension();
    let eps = 64. * f64::EPSILON;
    if !reach.is_finite() || eps * reach > body.resolution().zone().mm() {
        return Ok(None);
    }
    for f in body.faces() {
        super::tick(cx, budget)?;
        if f.shell(FaceSide::Front).region().is_solid()
            == f.shell(FaceSide::Back).region().is_solid()
        {
            return Ok(None);
        }
        if supports.contains(&f.id()) {
            let Surface::Plane(p) = f.surface() else {
                return Ok(None);
            };
            if p.frame().z().as_vec().cross(axis).length() > eps {
                return Ok(None);
            }
            continue;
        }
        // An existing polygonal bore may already be oblique. Its
        // direction is certified independently of the slab's ruling.
        let axis = ruling
            .filter(|_| picked.binary_search(&f.id()).is_ok())
            .unwrap_or(axis);
        let circular = match f.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().dot(axis).abs() <= eps => false,
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(axis).length() <= eps => true,
            _ => return Ok(None),
        };
        if f.loops().count() != 1 || f.uses().count() != 4 {
            return Ok(None);
        }
        let mut ends = BTreeSet::new();
        for u in f.uses() {
            let e = u.edge();
            if e.fins().len() != 2 {
                return Ok(None);
            }
            if let Some(cap) = e.fins().find(|fin| supports.contains(&fin.face)) {
                if !ends.insert(cap.face)
                    || if circular {
                        !matches!(
                            e.shape(),
                            EdgeShape::Curve {
                                curve: Curve::Circle(_),
                                ..
                            }
                        )
                    } else {
                        !line(e)
                    }
                {
                    return Ok(None);
                }
            } else if !line(e)
                || (e.end().point() - e.start().point()).cross(axis).length()
                    > body.resolution().zone().mm()
            {
                return Ok(None);
            }
        }
        if ends != supports {
            return Ok(None);
        }
    }
    Ok(Some(Slab {
        cap: face.id(),
        frame: *plane.frame(),
        outline: super::shoulder::pieces(lp.uses()),
        round_only,
    }))
}

/// Carry the original section through the healed slab. The selected
/// supports continue along the transformed ruling, so an axial component
/// of a free drag cannot truncate the cut. For a tilt, bound both ends
/// in the new frame, not at the two original mouth heights.
pub(super) fn through_prism(
    body: &Brep,
    ids: &[FaceId],
    by: scx_local::Motion,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some(mut map) = by.rigid() else {
        return Ok(None);
    };
    // Rotating a bore about itself leaves both its axis and support
    // fixed. Preserve the local no-op path, including its face ids.
    if let [id] = ids
        && let Some((_, c)) = bore(body, *id)
        && map.apply_vec(c.frame().z().as_vec()) == c.frame().z().as_vec()
        && map.apply(c.frame().origin()) == c.frame().origin()
    {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let more = match by {
        scx_local::Motion::Translate(v) => rim_walls(body, ids, v),
        _ => None,
    };
    let ids = more.as_deref().unwrap_or(ids);
    let Some(slab) = slab(body, ids, &map, None, cx, &mut budget)? else {
        return reopened::turn(body, ids, &map, cx, &mut budget);
    };
    let axis = slab.frame.z().as_vec();
    if let scx_local::Motion::Translate(v) = by {
        let delta = v - axis * (v.dot(axis) / axis.dot(axis));
        if !delta.is_finite() || delta.length() == 0. {
            return Ok(None);
        }
        if slab.round_only && v.dot(axis) == 0. {
            return Ok(None);
        }
        if slab.round_only {
            return cx.metered(&mut budget, |cx| translate(body, ids, delta, cx));
        }
        map = Affine::translation(delta);
    }
    cut_prism(body, ids, &slab, map, cx, &mut budget)
}

fn cut_prism(
    body: &Brep,
    ids: &[FaceId],
    slab: &Slab,
    map: Affine,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let axis = slab.frame.z().as_vec();
    let (frame, _) = slab
        .frame
        .transformed(&map)
        .ok_or_else(|| super::topology(ids))?;
    let section = super::shoulder::profile(body, slab.cap, &slab.outline, &slab.frame, cx, budget)?;
    let base = super::stage(
        cx,
        budget,
        |cx| scx_local::delete_picks_alone(body, ids, cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    if let [id] = ids
        && let Some((_, c)) = bore(body, *id)
        && frame.z().as_vec().cross(axis).length() <= 64. * f64::EPSILON
    {
        let o = c.frame().origin();
        if cx.metered(budget, |cx| {
            internal_contact(body, &base.body, ids, map.apply(o) - o, false, cx)
        })? {
            return Err(super::topology(ids));
        }
    }
    let mut base: Done<Moved> = base.kind();
    let zone = body.resolution().zone().mm();
    if base.body.edges().any(|e| {
        e.accuracy().is_some_and(|r| {
            matches!(r.basis, scx_num::Basis::Measured) && r.acc.length().mm() > zone
        })
    }) && let Some(measured) = measured::lines(&base.body, cx, budget)?
    {
        base = base.then(measured);
    }
    let cut = subtract_section(&base.body, ids, &section, &frame, cx, budget)?;
    cx.metered(budget, |cx| finish(body, ids, &map, base.then(cut), cx))
}

fn subtract_section(
    stock: &Brep,
    ids: &[FaceId],
    section: &scx_planar::CurveRegion,
    frame: &Frame,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Done<Moved>, OffsetError> {
    let bounds = stock.bounding_box().ok_or(OffsetError::NoSolid)?;
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for p in bounds.corners() {
        let z = (p - frame.origin()).dot(frame.z().as_vec());
        lo = lo.min(z);
        hi = hi.max(z);
    }
    let reach = bounds.max_length();
    let span = scx_make::Span::new(Length::from_mm(lo - reach), Length::from_mm(hi + reach));
    let tool = cx
        .metered(budget, |cx| {
            scx_make::extrude_joined(&section.region, &section.joins, frame, span, cx)
        })
        .map_err(|e| construction(&e))?;
    let cut = super::stage(
        cx,
        budget,
        |cx| {
            scx_boolean::boolean(stock, &tool.body, BooleanOp::Subtract, cx)
                .map_err(OffsetError::Boolean)
        },
        |d| Some(&d.report),
    )?;
    cx.metered(budget, |cx| {
        contact::accept(stock, &cut.body, &cut.changes, ids, cx)
    })?;

    Ok(cut.kind())
}

pub(super) fn translate(
    body: &Brep,
    ids: &[FaceId],
    v: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some((picked, supports)) = bounded(body, ids, v) else {
        let mut budget = cx.budget();
        if let Some(over) = overhang(body, ids, v, cx, &mut budget)?
            && !over.stays(body, v, cx, &mut budget)?
            && over.full(body, cx, &mut budget)?
            && let Some(post) = over.take_away(body, ids, cx, &mut budget)?
        {
            if cx.metered(&mut budget, |cx| {
                internal_contact(body, &post.base.body, &post.picked, v, true, cx)
            })? {
                return Err(super::topology(ids));
            }
            return carry(
                body,
                &post.picked,
                post.base,
                (post.piece, BooleanOp::Union),
                v,
                cx,
                &mut budget,
            );
        }
        return match section::restore(body, ids, v) {
            Some(section::Plan::Contact) => Err(super::topology(ids)),
            Some(section::Plan::Cut(plan)) => plan.cut(body, ids, cx).map(Some),
            _ if corner_round(body, ids, v)? => Ok(None),
            _ => through(body, ids, v, cx),
        };
    };
    let mut budget = cx.budget();
    // A translated inner wall wholly clear of the stock needs
    // only the heal. Use its conservative, tolerance-grown face box.
    // Never use this for a boss: it would lose detached material.
    if picked.len() == ids.len()
        && ids.iter().all(|&id| bore(body, id).is_some())
        && let Some(b) = body.bounding_box()
        && ids.iter().all(|&id| {
            body.face(id)
                .and_then(scx_brep::Face::bounding_box)
                .and_then(|a| Extent3d::from_corners(a.min() + v, a.max() + v))
                .is_some_and(|moved| moved.min_distance(&b) > body.resolution().zone().mm())
        })
    {
        return heal(body, &picked, cx);
    }
    if clear(body, &picked, &supports, v) {
        if picked.len() == ids.len() {
            return Ok(None);
        }
        // Include the planar closure inferred by bounded.
        let local = super::stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::move_faces_unread(body, &picked, scx_local::Motion::Translate(v), cx)
                    .map_err(OffsetError::of_move)
            },
            |d| Some(&d.report),
        )?;
        return Ok(Some(local));
    }
    if picked.len() == ids.len()
        && let Some(plan) = section::read(body, &picked, &supports, v)
    {
        return match plan {
            section::Plan::Contact => Err(super::topology(ids)),
            section::Plan::Inside => Ok(None),
            section::Plan::Outside => heal(body, &picked, cx),
            section::Plan::Cut(section) => section.cut(body, &picked, cx).map(Some),
        };
    }
    // A bore landing entirely on a tread now has one intact mouth
    // and a complete floor. Keep the same section construction on the
    // next gesture, including a move clear of the whole stock.
    if ids.len() == 1
        && matches!((picked.len(), supports.len()), (1, 2) | (2, 1))
        && let Some(made) = through(body, ids, v, cx)?
    {
        return Ok(Some(made));
    }
    let sep = super::stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::separate(body, &scx_local::Feature::extended(picked.clone()), cx)
                .map_err(OffsetError::Local)
        },
        |s| Some(&s.base.report),
    )?;
    if cx.metered(&mut budget, |cx| {
        internal_contact(body, &sep.base.body, &picked, v, true, cx)
    })? {
        return Err(super::topology(ids));
    }
    let counts = (sep.filled.faces().len(), sep.stood.faces().len());
    let (piece, op) = match counts {
        (0, 0) => return Err(super::topology(ids)),
        (_, 0) => (sep.filled, BooleanOp::Subtract),
        (0, _) => (sep.stood, BooleanOp::Union),
        _ => return Err(super::topology(ids)),
    };
    carry(body, &picked, sep.base, (piece, op), v, cx, &mut budget)
}

/// In resolutions, at most how near to touching the rim from outside a
/// post stood, or from inside it comes, for the move to be left to the
/// local edit. It only chooses the route. Neither edit is certain to
/// build on either side of it: at 2 the Boolean ends in a defect on some
/// (`Build`, `LooseSpan`), at 10 none was seen to.
const BARELY: f64 = 4.;

/// A round post across the rim of the stock face it stands on.
struct Overhang {
    wall: FaceId,
    cylinder: scx_surface::Cylinder,
    cap: FaceId,
    bottom: FaceId,
    /// The stock face, if more of it than a point is left beside the post.
    landing: Option<FaceId>,
    top: Point3,
    foot: Point3,
    /// Away from the stock, along the axis.
    out: Vec3,
}

struct Post {
    picked: [FaceId; 3],
    base: Done<scx_local::Deleted>,
    piece: Brep,
}

/// A post that has crossed the stock rim no longer has a complete
/// inner loop. One end is still a disk. At the other, the exposed
/// underside of the post and the stock face look opposite ways on
/// the same plane. Only the underside goes with the wall.
fn overhang(
    body: &Brep,
    ids: &[FaceId],
    v: Vec3,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Overhang>, OffsetError> {
    use crate::thin::outward_plane;

    let [id] = ids else { return Ok(None) };
    let wall = body.face(*id).ok_or_else(|| super::topology(ids))?;
    let Surface::Cylinder(c) = wall.surface() else {
        return Ok(None);
    };
    let axis = c.frame().z().as_vec();
    let eps = 64. * f64::EPSILON;
    if wall.shell(FaceSide::Front).region().is_solid() == (c.sense().sign() > 0.)
        || wall.shell(FaceSide::Back).region().is_solid() != (c.sense().sign() > 0.)
        || wall.loops().nth(1).is_some()
        || axis.dot(v).abs() > eps * v.length()
    {
        return Ok(None);
    }
    let mut rims = BTreeSet::new();
    for u in wall.uses() {
        super::tick(cx, budget)?;
        let edge = u.edge();
        if edge.fins().len() != 2 {
            return Ok(None);
        }
        // Two fins at most, here and wherever [`borders`] is asked.
        rims.extend(edge.fins().map(|f| f.face).filter(|f| f != id));
        if rims.len() > 3 {
            return Ok(None);
        }
    }
    if rims.len() < 2 {
        return Ok(None);
    }
    let mut disk = None;
    let mut feet = Vec::new();
    for i in rims {
        let f = body.face(i).ok_or_else(|| super::topology(ids))?;
        let Some((p, n)) = outward_plane(f) else {
            return Ok(None);
        };
        if n.cross(axis).length() > eps {
            return Ok(None);
        }
        let mut closed = true;
        for u in f.uses() {
            super::tick(cx, budget)?;
            if !borders(u.edge(), *id) {
                closed = false;
                break;
            }
        }
        if closed {
            disk = Some((i, p, n));
        } else {
            feet.push((f, p, n));
        }
    }
    let Some((cap, top, out)) = disk else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    // At internal tangency the stationary landing is just a point.
    // The annular underside then has a single pinched loop.
    let (bottom, foot, landing) = match feet.as_slice() {
        [(f, p, n)] if n.dot(out) < 0. => (*f, *p, None),
        [a, b] if a.2.dot(b.2) < 0. && (a.1 - b.1).dot(axis).abs() <= zone => {
            if a.2.dot(out) < 0. {
                (a.0, a.1, Some(b.0.id()))
            } else {
                (b.0, b.1, Some(a.0.id()))
            }
        }
        _ => return Ok(None),
    };
    if bottom.loops().nth(1).is_some() || (top - foot).dot(out) <= zone {
        return Ok(None);
    }
    if landing.is_none() {
        let mut seen = BTreeSet::new();
        let mut pinched = false;
        for u in bottom.uses() {
            super::tick(cx, budget)?;
            if !seen.insert(u.start().id()) {
                pinched = true;
                break;
            }
        }
        if !pinched {
            return Ok(None);
        }
    }
    Ok(Some(Overhang {
        wall: *id,
        cylinder: *c,
        cap,
        bottom: bottom.id(),
        landing,
        top,
        foot,
        out,
    }))
}

impl Overhang {
    fn picked(&self) -> [FaceId; 3] {
        let mut picked = [self.wall, self.cap, self.bottom];
        picked.sort_unstable();
        picked
    }

    /// Whether the moved post crosses the same edge of the stock as
    /// before, the same way, and comes to no other face. No face comes
    /// or goes then, and the local move is asked. The rim is read where
    /// it is one straight edge, or one whole circle, before the post.
    /// Everything else is `false`. This chooses a route and proves no
    /// body: the local move can lose the turn of an end of the rim that
    /// goes far round the post, and on a circle it does not find every
    /// place. There it is asked only within [`BARELY`] of a tangency.
    fn stays(
        &self,
        body: &Brep,
        v: Vec3,
        cx: &mut Cx<'_>,
        budget: &mut scx_num::budget::Budget,
    ) -> Result<bool, OffsetError> {
        use scx_brep::EdgeShape;
        use scx_curve::Curve;
        let Some(landing) = self.landing.and_then(|id| body.face(id)) else {
            return Ok(false);
        };
        let Some(bottom) = body.face(self.bottom) else {
            return Ok(false);
        };
        let r = self.cylinder.radius().mm();
        let axis = self.out;
        let zone = body.resolution().zone().mm();
        let origin = self.cylinder.frame().origin();
        let centre = origin + axis * (self.foot - origin).dot(axis) + v;
        // A post exactly the resolution past a tangency is not kept here:
        // the local move leaves an unsound body on some of them.
        let gap = zone + 64. * f64::EPSILON * (centre.max_dimension() + v.length() + r);
        let on_wall = |e: scx_brep::Edge<'_>| borders(e, self.wall);
        // The rim under the post, its two ends, and an exposed arc.
        let mut arc = None;
        let mut chord = Vec::new();
        let mut tips = BTreeSet::new();
        let mut inner = Vec::new();
        for u in bottom.uses() {
            super::tick(cx, budget)?;
            let e = u.edge();
            if on_wall(e) {
                arc = arc.or(Some(e));
                continue;
            }
            if e.fins().len() != 2 {
                return Ok(false);
            }
            chord.push(e);
            for p in [e.start(), e.end()] {
                if !tips.insert(p.id()) {
                    tips.remove(&p.id());
                    inner.push(p.point());
                }
            }
        }
        if tips.len() != 2 || inner.iter().any(|p| (*p - centre).length() >= r - gap) {
            return Ok(false);
        }
        // What goes on from the tips, and the ends it has away from them.
        let mut on = Vec::new();
        let mut sides = BTreeSet::new();
        sides.extend(chord.iter().flat_map(|e| e.fins().map(|f| f.face)));
        for u in landing.uses() {
            super::tick(cx, budget)?;
            let e = u.edge();
            if on_wall(e) {
                continue;
            }
            if [e.start().id(), e.end().id()]
                .iter()
                .any(|t| tips.contains(t))
            {
                if e.fins().len() != 2 {
                    return Ok(false);
                }
                on.push(e);
                sides.extend(e.fins().map(|f| f.face));
            } else if !beyond(e, centre, r + gap, cx, budget)? {
                return Ok(false);
            }
        }
        let ends: Vec<_> = on
            .iter()
            .flat_map(|e| [e.start(), e.end()])
            .filter(|p| !tips.contains(&p.id()))
            .collect();
        // How far the post stood from touching the rim from outside, and
        // comes to from inside.
        let barely = |outside: f64, inside: f64| outside.min(inside) <= BARELY * zone;
        let Some(first) = chord.first() else {
            return Ok(false);
        };
        let crosses = match first.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => {
                // The ends are far apart, the tips can be close.
                let [p, q] = ends.as_slice() else {
                    return Ok(false);
                };
                let (a, z) = (p.point(), q.point());
                let Some(d) = (z - a).normalized() else {
                    return Ok(false);
                };
                let d = d.as_vec();
                let off = |p: Point3| (p - a).cross(d).length();
                on.len() == 2
                    && on.iter().all(|e| straight(*e))
                    && chord.iter().all(|e| {
                        straight(*e) && off(e.start().point()).max(off(e.end().point())) <= zone
                    })
                    && off(centre) < r - gap
                    && {
                        // How far the axis stands past the rim. The
                        // middle of an exposed arc is past it.
                        let Some(m) = arc.and_then(scx_brep::Edge::middle) else {
                            return Ok(false);
                        };
                        let m = (m - a) - d * (m - a).dot(d);
                        let past = |p: Point3| (p - a).dot(m) / m.length();
                        let (old, new) = (past(centre - v), past(centre));
                        // By how much an end of the rim turns about the axis.
                        let at = |x: f64| scx_num::fmath::acos((x / r).clamp(-1., 1.));
                        (at(new) - at(old)).abs() < 0.5 * std::f64::consts::PI
                            || barely(r - old, r + new)
                    }
                    && [a, z].iter().all(|p| (*p - centre).length() > r + gap)
                    && (a - centre).dot(d) * (z - centre).dot(d) < 0.
            }
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => {
                let (q, big) = (c.frame().origin(), c.radius().mm());
                let d = (centre - q).length();
                let same = |e: &scx_brep::Edge<'_>| {
                    matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(o), .. }
                        if (o.frame().origin() - q).length() <= zone
                            && (o.radius().mm() - big).abs() <= zone)
                };
                let whole = match ends.as_slice() {
                    [] => on.len() == 1,
                    [a, b] => on.len() == 2 && a.id() == b.id(),
                    _ => false,
                };
                whole
                    && on.iter().chain(&chord).all(same)
                    && ends.iter().all(|p| (p.point() - centre).length() > r + gap)
                    && d > (big - r).abs() + gap
                    && d < big + r - gap
                    && barely(big + r - (centre - v - q).length(), d - (big - r).abs())
            }
            _ => false,
        };
        if !crosses {
            return Ok(false);
        }
        let picked = self.picked();
        for f in body.faces() {
            super::tick(cx, budget)?;
            if picked.contains(&f.id()) || Some(f.id()) == self.landing {
                continue;
            }
            // A side of the rim ends at the foot, on the rim read above.
            // Another face that ends there is met only at an edge that
            // comes up to it, and one that goes on above it by its box.
            let Some(Span {
                heights: [_, high],
                around,
            }) = span(f, self.foot, axis, cx, budget)?
            else {
                return Ok(false);
            };
            if high < -gap || (high <= gap && sides.contains(&f.id())) {
                continue;
            }
            if high <= gap {
                for u in f.uses() {
                    if !beyond(u.edge(), centre, r + gap, cx, budget)? {
                        return Ok(false);
                    }
                }
                continue;
            }
            let around = match around {
                None => around_face(f, cx, budget)?,
                known => known,
            };
            let Some((b, acc)) = around else {
                return Ok(false);
            };
            let half = b.size() * 0.5;
            let mid = b.min() + half - centre;
            if (mid - axis * mid.dot(axis)).length() - half.length() <= r + gap + acc {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether the post is shown to be solid all through, so that a
    /// cylinder of its size is the post. No face but the cap and the two
    /// at the foot borders the wall, and none but the wall borders the
    /// cap. So a hollow comes in through the foot or is closed, and a
    /// connected piece of boundary above the foot is inside the wall or
    /// outside it as a whole. An opening that bites the rim adds no
    /// inner loop to any face: only what it has above the foot tells.
    /// A bite is passed over only if it is seen to be thinner than the
    /// resolution, with every doubt about its height added to it. Doubt
    /// about a distance from the axis counts against the clearance.
    /// `false` where a face is not read.
    fn full(
        &self,
        body: &Brep,
        cx: &mut Cx<'_>,
        budget: &mut scx_num::budget::Budget,
    ) -> Result<bool, OffsetError> {
        let r = self.cylinder.radius().mm();
        let far = self.foot - self.cylinder.frame().origin();
        let zone = body.resolution().zone().mm();
        let gap = zone + 64. * f64::EPSILON * (self.foot.max_dimension() + far.length() + r);
        let frame = self.cylinder.frame();
        let across = [frame.x().as_vec(), frame.y().as_vec()];
        let outside = |v: scx_brep::Vertex<'_>| {
            let [x, y] = across.map(|d| (v.point() - frame.origin()).dot(d));
            scx_num::fmath::hypot(x, y) > r + gap + recorded(v.accuracy())
        };
        let clear = |(b, acc): (Extent3d, f64)| {
            let [x, y] = across.map(|d| {
                let [low, high] = b.span_along(frame.origin(), d);
                low.max(-high).max(0.)
            });
            scx_num::fmath::hypot(x, y) > r + gap + acc
        };
        for f in body.faces() {
            super::tick(cx, budget)?;
            if self.picked().contains(&f.id()) || Some(f.id()) == self.landing {
                continue;
            }
            let Some(Span {
                heights: [low, high],
                around,
            }) = span(f, self.foot, self.out, cx, budget)?
            else {
                return Ok(false);
            };
            if high < zone {
                continue;
            }
            let around = match around {
                None => around_face(f, cx, budget)?,
                known => known,
            };
            if around.is_some_and(clear) {
                continue;
            }
            // Wholly above the foot, one point tells of the whole face.
            if low > zone {
                if f.uses().next().is_some_and(|u| outside(u.start())) {
                    continue;
                }
                return Ok(false);
            }
            // Each point of a plane or a cylinder has a line in it that
            // goes on above the foot until an edge. A cone's can end at
            // its tip, and other surfaces close by themselves.
            if !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)) {
                return Ok(false);
            }
            for u in f.uses() {
                let e = u.edge();
                let Some([low, high]) = heights(e, self.foot, self.out, cx, budget)? else {
                    return Ok(false);
                };
                if high < zone {
                    continue;
                }
                let (a, b) = (e.start(), e.end());
                let out = if straight(e) {
                    outside(if (b.point() - a.point()).dot(self.out) > 0. {
                        b
                    } else {
                        a
                    })
                } else if low > zone {
                    outside(a)
                } else {
                    around_edge(e, cx, budget)?.is_some_and(clear)
                };
                if !out {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The stock without the post, and the post, for one that is
    /// [`Overhang::full`]. `None` where another face goes with it, as
    /// the roof of a cavity that reaches just up to the foot.
    fn take_away(
        &self,
        body: &Brep,
        ids: &[FaceId],
        cx: &mut Cx<'_>,
        budget: &mut scx_num::budget::Budget,
    ) -> Result<Option<Post>, OffsetError> {
        let picked = self.picked();
        let c = &self.cylinder;
        let axis = c.frame().z().as_vec();
        // Both rims are planes normal to the axis. Recover their exact
        // span, keeping the wall's chart, including the seam direction.
        let origin = c.frame().origin();
        let t = (self.top - origin).dot(axis);
        let b = (self.foot - origin).dot(axis);
        let frame = Frame::new(origin + axis * t.min(b), axis, c.frame().x().as_vec())
            .ok_or_else(|| super::topology(ids))?;
        let post = cx
            .metered(budget, |cx| {
                scx_make::cylinder(&frame, c.radius(), Length::from_mm((t - b).abs()), cx)
                    .map_err(|e| construction(&e))
            })?
            .body;
        let prior = budget.used();
        let mut stock = super::stage(
            cx,
            budget,
            |cx| {
                crate::shell::solid_boolean(body, &post, BooleanOp::Subtract, cx)
                    .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?;
        let faces = &stock.changes.faces;
        let kept = faces.kept_index(|_| super::tick(cx, budget))?;
        for _ in stock.body.lumps().chain(body.lumps()) {
            super::tick(cx, budget)?;
        }
        if stock.body.lumps().count() != body.lumps().count()
            || self.landing.is_some_and(|f| kept.of(f).count() != 1)
            || picked.iter().any(|&id| kept.of(id).next().is_some())
        {
            return Err(super::topology(ids));
        }
        for id in &faces.removed {
            super::tick(cx, budget)?;
            if !picked.contains(id) {
                return Ok(None);
            }
        }
        stock.report = stock.report.plus_work(prior);
        stock.changes = crate::shell::one_operand(stock.changes);
        Ok(Some(Post {
            picked,
            base: stock.kind(),
            piece: post,
        }))
    }
}

/// A box, and how far what is in it may stand off it by the records.
type Around = (Extent3d, f64);

/// What [`span`] reads of a face.
struct Span {
    /// The least and the greatest height, every doubt taken outward.
    heights: [f64; 2],
    /// The face's box, where the heights are from it.
    around: Option<Around>,
}

fn recorded(r: Option<&scx_num::cert::Recorded>) -> f64 {
    r.map_or(0., |r| r.acc.length().mm())
}

/// `n` units of work, asked for before they are done.
fn pay(n: usize, cx: &mut Cx<'_>, budget: &mut scx_num::budget::Budget) -> Result<(), OffsetError> {
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    let n = n as u64;
    cx.scratch.note_charged(n);
    budget.charge(n).map_err(|_| OffsetError::Exhausted)
}

fn knots(c: &scx_curve::Curve) -> usize {
    match c {
        scx_curve::Curve::Nurbs(n) => n.knots().len(),
        _ => 0,
    }
}

/// For an edge's box, which can be made on this first read.
fn pay_edge(
    e: scx_brep::Edge<'_>,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<(), OffsetError> {
    let held = match e.shape() {
        scx_brep::EdgeShape::Curve { curve, .. } => knots(curve),
        scx_brep::EdgeShape::Collapsed => 0,
    };
    pay(1 + held, cx, budget)
}

fn around_edge(
    e: scx_brep::Edge<'_>,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Around>, OffsetError> {
    pay_edge(e, cx, budget)?;
    let acc = [e.start(), e.end()]
        .iter()
        .fold(recorded(e.accuracy()), |a, v| a.max(recorded(v.accuracy())));
    let b = match e.shape() {
        scx_brep::EdgeShape::Curve { .. } => e.curve_box(),
        scx_brep::EdgeShape::Collapsed => Extent3d::from_point(e.start().point()),
    };
    Ok(b.map(|b| (b, acc)))
}

/// A face's box and the largest record of its rim. The uses, the knots
/// of the trims and what the surface holds are paid before each is read,
/// as `scx_local`'s `room::Faces::of` pays them.
///
/// The box a net keeps is that of its trims cut to the net's domain. On
/// a closed net whose knots are far from zero the cut takes off a strip
/// that the face has. So a net is read over the whole of its trims, past
/// its cut and its ends, wherever they are not proved to stay on them.
fn around_face(
    f: scx_brep::Face<'_>,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Around>, OffsetError> {
    use scx_brep::UseGeom;
    use scx_curve::Curve2;
    let mut read = 0;
    for u in f.uses() {
        // Once for the box, twice for the records.
        let held = match u.geom() {
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(n),
                ..
            } => n.knots().len(),
            UseGeom::Pcurve {
                curve: Curve2::OnChart(c),
                ..
            } => knots(c.curve()),
            _ => 0,
        };
        pay(3 + held, cx, budget)?;
        read += 1 + held;
    }
    let s = f.surface();
    let mut over = f.uv_box();
    if matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        // At most twice for each of the four sides, and for two enclosures.
        pay(10 * read, cx, budget)?;
        over = f.uv_whole();
    }
    let Some(over) = over else {
        return Ok(None);
    };
    pay(1 + s.box_work(over), cx, budget)?;
    let acc = f.rim_accuracy().map_or(0., |a| a.length().mm());
    let b = if f.uv_box() == Some(over) {
        f.surface_box()
    } else {
        s.box_over(over)
    };
    Ok(b.map(|b| (b, acc)))
}

/// The least and the greatest of `ends`, taken outward by `acc` and by
/// the rounding of heights over a point at most `reach` away.
fn outward([a, b]: [f64; 2], acc: f64, reach: f64) -> [f64; 2] {
    let doubt = acc + 64. * f64::EPSILON * reach;
    [a.min(b) - doubt, a.max(b) + doubt]
}

fn box_heights((b, acc): Around, o: Point3, axis: Vec3) -> [f64; 2] {
    let reach = (b.min() - o).length().max((b.max() - o).length());
    outward(b.span_along(o, axis), acc, reach)
}

/// The heights of `f` over `o` along `axis`. A plane face, and a
/// cylinder's between its rims, lie between their edges. Any other is
/// read by its box.
fn span(
    f: scx_brep::Face<'_>,
    o: Point3,
    axis: Vec3,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Span>, OffsetError> {
    if !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)) {
        return Ok(around_face(f, cx, budget)?.map(|b| Span {
            heights: box_heights(b, o, axis),
            around: Some(b),
        }));
    }
    let [mut low, mut high] = [f64::INFINITY, f64::NEG_INFINITY];
    for u in f.uses() {
        let Some([a, b]) = heights(u.edge(), o, axis, cx, budget)? else {
            return Ok(None);
        };
        (low, high) = (low.min(a), high.max(b));
    }
    Ok(Some(Span {
        heights: [low, high],
        around: None,
    }))
}

/// The same for an edge: a line's by its ends, a circle's by the whole
/// of it, any other's by its box.
fn heights(
    e: scx_brep::Edge<'_>,
    o: Point3,
    axis: Vec3,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<[f64; 2]>, OffsetError> {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    let (ends, reach) = match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } => {
            let [a, b] = [e.start(), e.end()].map(|v| v.point() - o);
            ([a.dot(axis), b.dot(axis)], a.length().max(b.length()))
        }
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => {
            let q = c.frame().origin() - o;
            let h = q.dot(axis);
            let r = c.radius().mm();
            let tilt = r * c.frame().z().as_vec().cross(axis).length();
            ([h - tilt, h + tilt], q.length() + r)
        }
        _ => {
            return Ok(around_edge(e, cx, budget)?.map(|b| box_heights(b, o, axis)));
        }
    };
    super::tick(cx, budget)?;
    let acc = [e.start(), e.end()]
        .iter()
        .fold(recorded(e.accuracy()), |a, v| a.max(recorded(v.accuracy())));
    Ok(Some(outward(ends, acc, reach)))
}

/// Whether the edge has just two fins, one of them on `id`.
fn borders(e: scx_brep::Edge<'_>, id: FaceId) -> bool {
    e.fins().len() == 2 && e.fins().any(|f| f.face == id)
}

fn straight(e: scx_brep::Edge<'_>) -> bool {
    matches!(
        e.shape(),
        scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Line(_),
            ..
        }
    )
}

/// Whether every point of `e` is farther than `reach` from `p`: a line
/// by its nearest point, any other by its box.
fn beyond(
    e: scx_brep::Edge<'_>,
    p: Point3,
    reach: f64,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<bool, OffsetError> {
    pay_edge(e, cx, budget)?;
    if straight(e) {
        let (a, b) = (e.start().point(), e.end().point());
        let ab = b - a;
        let t = ((p - a).dot(ab) / ab.dot(ab)).clamp(0., 1.);
        return Ok((a + ab * t - p).length() > reach);
    }
    Ok(e.bounding_box()
        .is_some_and(|b| b.min_distance_to_point(p) > reach))
}

fn carry(
    body: &Brep,
    picked: &[FaceId],
    base: Done<scx_local::Deleted>,
    (piece, op): (Brep, BooleanOp),
    v: Vec3,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let map = Affine::translation(v);
    let mut draft = piece.edit();
    draft
        .transform(&map, cx.doc)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Transform(e)))?;
    let (tool, _) = draft
        .finish(cx.doc)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Finish(e.cause)))?;
    let cut = super::stage(
        cx,
        budget,
        |cx| scx_boolean::boolean(&base.body, &tool, op, cx).map_err(OffsetError::Boolean),
        |d| Some(&d.report),
    )?;
    cx.metered(budget, |cx| {
        contact::accept(&base.body, &cut.body, &cut.changes, picked, cx)?;
        finish(body, picked, &map, base.kind().then(cut.kind()), cx)
    })
}

/// The stock `heal` gives, if the bore moved by `v` does not come to touch
/// a flat of it. Both are paid from one grant.
fn untouched<K>(
    body: &Brep,
    ids: &[FaceId],
    v: Vec3,
    cx: &mut Cx<'_>,
    heal: impl FnOnce(&mut Cx<'_>) -> Result<Done<K>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let mut budget = cx.budget();
    let base = super::stage(cx, &mut budget, heal, |d| Some(&d.report))?;
    if cx.metered(&mut budget, |cx| {
        internal_contact(body, &base.body, ids, v, false, cx)
    })? {
        return Err(super::topology(ids));
    }
    Ok(base)
}

/// Through a curved wall the original piece is too short on one side
/// and too long on the other. Extend the *surface* across the healed
/// stock. Certify the wall spans the stock: a second wall behind a
/// blind hole must not be cut.
fn through(
    body: &Brep,
    ids: &[FaceId],
    v: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let [id] = ids else { return Ok(None) };
    let Some(wall) = body.face(*id) else {
        return Ok(None);
    };
    let Surface::Cylinder(c) = wall.surface() else {
        return Ok(None);
    };
    let inward = |f: scx_brep::Face<'_>, sign: f64| {
        f.shell(FaceSide::Front).region().is_solid() == (sign > 0.)
    };
    if !inward(wall, c.sense().sign()) || body.lumps().count() != 1 || wall.loops().count() != 1 {
        return Ok(None);
    }
    let rims = side_rims(wall);
    let zone = body.resolution().zone().mm();
    let Some(runs) = runs(body, c, &rims) else {
        return Ok(None);
    };
    let sides = sides(c, &runs, zone);
    if !runs.is_empty() && !runs.iter().any(|&run| bites(c, run, zone)) {
        match sides {
            Sides::Bore => {}
            Sides::Open => return Err(undecided(*id)),
            // No side runs on into the circle: a round, or the end of a slot as wide as it. The
            // local edit moves it. Not two walls that run on towards each other but whose stored
            // planes meet behind a ruling. The sign only sorts by direction: the sides of a slot
            // run on at an acute angle, but an acute angle does not prove a slot.
            Sides::Apart if matches!(runs.as_slice(), [a, b] if a.on.dot(b.on) <= 0.) => {}
            Sides::Round(_) | Sides::Apart => return Ok(None),
        }
    }
    let mut depth = (None, None);
    let mut budget = cx.budget();
    let base = super::stage(
        cx,
        &mut budget,
        |cx| {
            if open_bore(body, &rims, c.frame().z().as_vec()) {
                // Material behind a side, or sides that never meet: the notch can't be closed and
                // cut again, and the local edit takes the crossing of a side with the circle
                // nearest its old one, which need not be the bore's.
                match sides {
                    Sides::Bore => {}
                    Sides::Open => return Err(undecided(*id)),
                    Sides::Round(_) | Sides::Apart => return Err(super::topology(ids)),
                }
                // The old notch interrupts the very side that can
                // become tangent on the way back. Test the healed side.
                let base = untouched(body, ids, v, cx, |cx| {
                    scx_local::delete_picks_alone(body, ids, cx).map_err(OffsetError::Local)
                })?;
                return Ok(Some(base.kind()));
            }
            if let Some(plug) = stepped::read(body, c, &rims) {
                if plug.closing_overlap(v, body.resolution().zone().mm()) {
                    // Keep the existing two intersection lines. A new
                    // Boolean would merge them into a four-fin tangent.
                    return Ok(None);
                }
                // Translating the cylindrical support along its own
                // axis leaves it unchanged. Keep both depths in the
                // original axial frame even during a free drag.
                let dz = c.frame().z().as_vec().dot(v);
                depth = (plug.floor.map(|h| h - dz), plug.roof.map(|h| h - dz));
                let base = untouched(body, ids, v, cx, |cx| plug.fill(body, cx))?;
                return Ok(Some(base));
            }
            closed_bore(body, ids, &rims, cx)
        },
        |base| base.as_ref().map(|d| &d.report),
    )?;
    let Some(base) = base else { return Ok(None) };
    let cut = drill(
        &base.body,
        ids,
        c,
        &Affine::translation(v),
        depth,
        cx,
        &mut budget,
    )?;
    cx.metered(&mut budget, |cx| {
        finish(body, ids, &Affine::translation(v), base.then(cut), cx)
    })
}

/// Extend the unbounded ends of a cylindrical cutter past all the stock.
fn drill(
    stock: &Brep,
    ids: &[FaceId],
    c: &scx_surface::Cylinder,
    map: &Affine,
    depth: (Option<f64>, Option<f64>),
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Done<Moved>, OffsetError> {
    let bounds = stock.bounding_box().ok_or(OffsetError::NoSolid)?;
    let (support, _) = c
        .frame()
        .transformed(map)
        .ok_or_else(|| super::topology(ids))?;
    let o = support.origin();
    let radius = c.radius();
    let axis = support.z().as_vec();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in bounds.corners() {
        let z = (p - o).dot(axis);
        lo = lo.min(z);
        hi = hi.max(z);
    }
    lo = depth.0.unwrap_or_else(|| lo - radius.mm());
    hi = depth.1.unwrap_or_else(|| hi + radius.mm());
    let frame = Frame::new(o + axis * lo, axis, support.x().as_vec())
        .ok_or_else(|| super::topology(ids))?;
    let tool = cx
        .metered(budget, |cx| {
            scx_make::cylinder(&frame, radius, Length::from_mm(hi - lo), cx)
        })
        .map_err(|e| construction(&e))?;
    let cut = super::stage(
        cx,
        budget,
        |cx| {
            scx_boolean::boolean(stock, &tool.body, BooleanOp::Subtract, cx)
                .map_err(OffsetError::Boolean)
        },
        |d| Some(&d.report),
    )?;
    cx.metered(budget, |cx| {
        contact::accept(stock, &cut.body, &cut.changes, ids, cx)
    })?;
    Ok(cut.kind())
}

/// The other face at each edge of `wall`, and the edge.
fn side_rims(wall: scx_brep::Face<'_>) -> Vec<(FaceId, scx_brep::Edge<'_>)> {
    wall.uses()
        .flat_map(|u| {
            let edge = u.edge();
            edge.fins()
                .filter(|n| n.face != wall.id())
                .map(move |n| (n.face, edge))
        })
        .collect()
}

/// A side of the stock at the ruling where the bore ends.
#[derive(Clone, Copy)]
struct Run<'a> {
    /// The ends of the ruling.
    ends: [Point3; 2],
    /// The way the side runs on past the ruling, square to the axis.
    on: Vec3,
    side: &'a Surface,
}

/// How the sides run on past the rulings where the cylinder `c` ends. A rim that is no ruling is
/// left out: it lies in a cap, or in a wall the bore was drilled through.
fn runs<'a>(
    body: &'a Brep,
    c: &scx_surface::Cylinder,
    rims: &[(FaceId, scx_brep::Edge<'_>)],
) -> Option<Vec<Run<'a>>> {
    let axis = c.frame().z().as_vec();
    let zone = body.resolution().zone().mm();
    let mut out = Vec::new();
    for (id, edge) in rims {
        let side = body.face(*id)?;
        // The face lies on the left of its use, seen from the front.
        let used = side.uses().find(|u| u.edge().id() == edge.id())?;
        let ends = [used.start().point(), used.end().point()];
        let [p, q] = ends;
        let along = q - p;
        if along.length() <= zone || along.cross(axis).length() > zone {
            continue;
        }
        let front = match side.surface() {
            Surface::Plane(s) => s.frame().z().as_vec(),
            Surface::Cylinder(s) => {
                let from = p - s.frame().origin();
                let z = s.frame().z().as_vec();
                *(from - z * from.dot(z)).normalized()? * s.sense().sign()
            }
            _ => continue,
        };
        out.push(Run {
            ends,
            // from the axis, not from the ruling, which may lean by the zone over its length
            on: *(if along.dot(axis) < 0. { -axis } else { axis })
                .cross(front)
                .normalized()?,
            side: side.surface(),
        });
    }
    Some(out)
}

/// A flat side as [`sides`] reads it, from the origin of the cylinder's frame.
struct Wall {
    /// The ends of the ruling.
    ends: [Vec3<Ivl>; 2],
    /// [`Run::on`], of length one and square to the axis.
    on: Vec3<Ivl>,
}

impl Wall {
    /// The side `plane` at `run`, beside a cylinder about the line through `o` along `axis`.
    fn new(run: Run<'_>, plane: &scx_surface::Plane, o: Point3, axis: Vec3) -> Self {
        // enclosed from the plane: `run.on` is rounded
        let normal = plane.frame().z().as_vec().map(Ivl::from);
        let way = normal.cross(axis.map(Ivl::from));
        let long = way.norm();
        let way = way.map(|x| x / long);
        let ahead = way.dot(run.on.map(Ivl::from)).lo > 0.;
        Self {
            ends: run.ends.map(|end| {
                Vec3::new(
                    Ivl::difference(end.x, o.x),
                    Ivl::difference(end.y, o.y),
                    Ivl::difference(end.z, o.z),
                )
            }),
            on: if ahead { way } else { -way },
        }
    }

    /// How far the axis' foot on the side lies ahead of the ruling.
    fn foot(&self) -> Ivl {
        let [p, q] = self.ends.map(|end| -end.dot(self.on));
        p.hull(q)
    }

    /// How far the corner between `ends` lies ahead of the axis' foot on the side.
    fn left(&self, ends: [Vec3<Ivl>; 2]) -> Ivl {
        let [p, q] = ends.map(|end| end.dot(self.on));
        p.hull(q)
    }

    /// How far the corner between `ends` lies ahead of the ruling.
    fn ahead(&self, ends: [Vec3<Ivl>; 2]) -> Ivl {
        self.ends
            .map(|end| ends.map(|p| (p - end).dot(self.on)))
            .into_iter()
            .flatten()
            .reduce(Ivl::hull)
            .unwrap_or_else(Ivl::whole)
    }

    /// Whether the side runs on towards the ruling of `other`.
    fn towards(&self, other: &Self) -> bool {
        self.ends
            .iter()
            .all(|&e| other.ends.iter().all(|&f| (f - e).dot(self.on).lo > 0.))
    }
}

/// Whether the side of `run` goes on into the circle of `c` by more than `zone` in depth. It does
/// at a bore opened through that side, and closing the bore puts the side back where the circle
/// took it. A side that touches the circle, or runs on behind it, holds material the circle never
/// cut.
fn bites(c: &scx_surface::Cylinder, run: Run<'_>, zone: f64) -> bool {
    // half the chord of a cut `zone` deep
    let least = (zone * (2. * c.radius().mm() - zone)).max(0.).sqrt();
    // `on` is square to the axis
    (c.frame().origin() - run.ends[0]).dot(run.on) > least
}

/// Whether the one face of `ids` is a round in the corner of two flat sides (row PF9505): neither
/// runs on into the circle, and they meet past it ([`Sides::Round`]). The material, or the void of
/// an outside corner, lies between the arc and that corner. Closing the face loses it, and no cut
/// with the circle brings it back. Such a round is moved by the local edit, as the pin moves every
/// face.
///
/// # Errors
/// The refusal of a pick that can't move so, where the moved axis is no longer before the corner
/// along both sides: the arc joins them no more, and the local edit would run the sides on past
/// their corner to the far side of the circle. Also of one that can't be told from a bore.
fn corner_round(body: &Brep, ids: &[FaceId], v: Vec3) -> Result<bool, OffsetError> {
    let zone = body.resolution().zone().mm();
    let read = || {
        let [id] = ids else { return None };
        let wall = body.face(*id)?;
        let Surface::Cylinder(c) = wall.surface() else {
            return None;
        };
        let rims = side_rims(wall);
        let flat = |id: FaceId| {
            body.face(id)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        };
        if !rims.iter().all(|r| flat(r.0)) {
            return None;
        }
        let runs = runs(body, c, &rims)?;
        let &[a, b] = runs.as_slice() else {
            return None;
        };
        (!bites(c, a, zone) && !bites(c, b, zone))
            .then(|| (*id, sides(c, &runs, zone), [a.on, b.on]))
    };
    let Some((id, sides, on)) = read() else {
        return Ok(false);
    };
    match sides {
        Sides::Round(corner) => {
            // from the corner to the moved axis, at each end
            let before = |on: Vec3| {
                corner
                    .into_iter()
                    .all(|p| (v.map(Ivl::from) - p).dot(on.map(Ivl::from)).hi < -zone)
            };
            if on.into_iter().all(before) {
                Ok(true)
            } else {
                Err(super::topology(ids))
            }
        }
        Sides::Open => Err(undecided(id)),
        Sides::Bore | Sides::Apart => Ok(false),
    }
}

/// The refusal where a round can't be told from a bore.
fn undecided(face: FaceId) -> OffsetError {
    OffsetError::Unsupported(crate::OffsetUnsupported::TopologyChanges {
        faces: vec![face],
        cause: Some(crate::TopologyCause::CornerUndecided { face }),
    })
}

/// What the two sides beside a cylinder show it to be.
#[derive(Clone, Copy, Debug)]
enum Sides {
    /// A bore: its sides are one plane, or run on into its circle and meet no further than the
    /// zone past it. All the closed stock gains then lies in the circle, but for a piece thinner
    /// than the zone, and cutting the circle again gives the notch back.
    Bore,
    /// A round: its sides only touch the circle, and meet past it, at these two ends of their
    /// corner line from the origin of its frame. Never one box about both: across a leaning axis
    /// it would be as wide as the round is long.
    Round([Vec3<Ivl>; 2]),
    /// Sides that never meet ahead, or meet past a bore: closed and cut again it would lose the
    /// piece before their corner.
    Apart,
    /// The enclosure of the corner decides neither way.
    Open,
}

/// Reads the sides `runs` beside `c`.
///
/// One side cut deeper than the zone shows a bore. Where both cuts are shallower, a round its
/// sides touch looks the same beside the arc: it is one where the corner is proved past the
/// circle, and a bore where it is proved within the zone of it. One side that dips into the circle
/// shows a bore too, where the other ends at the corner or runs on past it into the circle.
fn sides(c: &scx_surface::Cylinder, runs: &[Run<'_>], zone: f64) -> Sides {
    let &[a, b] = runs else {
        return Sides::Apart;
    };
    let deep = [a, b].map(|run| bites(c, run, zone));
    let axis = c.frame().z().as_vec();
    let gap = b.ends[0] - a.ends[0];
    let gap = gap - axis * gap.dot(axis);
    let level = [a, b].iter().all(|run| run.on.cross(gap).length() <= zone);
    if level && (deep == [true; 2] || a.on.cross(b.on).length() <= 64. * f64::EPSILON) {
        return if a.on.dot(gap) > 0. && b.on.dot(gap) < 0. {
            Sides::Bore
        } else {
            Sides::Apart
        };
    }
    let (Surface::Plane(m), Surface::Plane(n)) = (a.side, b.side) else {
        return Sides::Apart;
    };
    let Some([p, q]) = corner(c, [m, n], [a.ends, b.ends]) else {
        return Sides::Apart;
    };
    let o = c.frame().origin();
    let r = Ivl::from(c.radius().mm());
    let walls = [(a, m), (b, n)].map(|(run, plane)| Wall::new(run, plane, o, axis));
    let axis = axis.map(Ivl::from);
    let past = |p: Vec3<Ivl>| p.cross(axis).norm() / axis.norm() - r;
    // The sides' corner line lies between its ends, so its distance from the axis cannot exceed the
    // larger end distance (it can dip below both).
    let excess = [p, q].map(past);
    let within = excess.iter().all(|d| d.hi <= zone);
    // Whether a wall goes into the circle and out of it again before the corner: the foot lies
    // inside the circle, and more than the zone from the ruling and the corner.
    let dips = |w: &Wall| {
        let clear = |p: Vec3<Ivl>| {
            let off = Ivl::from(p.cross(w.on).dot(axis).mag()) / axis.norm();
            off.hi < r.lo
        };
        w.foot().lo > zone && w.left([p, q]).lo > zone && [p, q].into_iter().all(clear)
    };
    // Whether a wall runs on towards the ruling of `other`, its foot more than the zone ahead of
    // both its ruling and the corner. So the corner lies on the stretch the circle takes, or behind
    // the ruling. Closing then adds or trims only what lies between the rulings and the corner, in
    // the circle to the zone as all of these are. A round's sides have their feet at the rulings.
    let crosses = |w: &Wall, other: &Wall| {
        w.foot().lo > zone && w.left([p, q]).hi < -zone && w.towards(other)
    };
    let [s, t] = &walls;
    if within
        && ((dips(s) && crosses(t, s)) || (dips(t) && crosses(s, t)))
        && [s, t]
            .into_iter()
            .flat_map(|w| w.ends)
            .all(|end| past(end).hi <= zone)
    {
        return Sides::Bore;
    }
    // How far ahead of each ruling the sides meet. A side may end at the corner itself, where the
    // circle runs through it.
    let ahead = walls.each_ref().map(|w| w.ahead([p, q]));
    if ahead.iter().any(|s| s.hi <= -zone) {
        return Sides::Apart;
    }
    if !ahead.iter().all(|s| s.lo > -zone) {
        return Sides::Open;
    }
    let round = !deep.contains(&true);
    // A circle put through the corner itself cuts one side too shallow for `bites`, and rounding
    // may leave the corner past it. A round's sides have their feet at the rulings.
    let short = ahead.map(|x| x.hi <= zone);
    if within && ((short[1] && dips(s)) || (short[0] && dips(t))) {
        Sides::Bore
    } else if round && excess.iter().any(|d| d.lo > 0.) {
        Sides::Round([p, q])
    } else if within {
        Sides::Bore
    } else if excess.iter().any(|d| d.lo > zone) {
        Sides::Apart
    } else {
        Sides::Open
    }
}

/// The line two planes share, enclosed at the lowest and the highest of `ends` along the axis of
/// `c`, from the origin of its frame. `None` where the planes are parallel to the rounding of
/// their normals.
///
/// The planes' constants are exact sums rounded once: far from the origin their products are
/// large and cancel, and the answer may not depend on where the body stands.
fn corner(
    c: &scx_surface::Cylinder,
    planes: [&scx_surface::Plane; 2],
    ends: [[Point3; 2]; 2],
) -> Option<[Vec3<Ivl>; 2]> {
    let o = c.frame().origin();
    let along = |w: Vec3, p: Point3| {
        [(w.x, p.x, o.x), (w.y, p.y, o.y), (w.z, p.z, o.z)]
            .into_iter()
            .map(|(w, p, o)| Expansion::of(w).mul(&Expansion::difference(p, o)))
            .fold(Expansion::of(0.), |sum, term| sum.add(&term))
            .enclosure()
    };
    let axis = c.frame().z().as_vec();
    let [d, e] = planes.map(|s| along(s.frame().z().as_vec(), s.frame().origin()));
    let [m, n] = planes.map(|s| s.frame().z().as_vec().map(Ivl::from));
    let heights = ends.map(|ends| ends.map(|p| along(axis, p)));
    let height = heights.as_flattened().iter().copied().reduce(Ivl::hull)?;
    let axis = axis.map(Ivl::from);
    let line = m.cross(n);
    let turn = line.dot(axis);
    if !(turn.lo > 0. || turn.hi < 0.) {
        return None;
    }
    let foot = n.cross(axis) * d + axis.cross(m) * e;
    let at = |h: f64| (foot + line * Ivl::from(h)).map(|x| x / turn);
    Some([at(height.lo), at(height.hi)])
}

/// A new gesture may start on a bore already opened into a notch.
/// Its remaining cylindrical arc alone does not describe the material
/// that must be cut if the bore is dragged back into the stock.
fn open_bore(body: &Brep, rims: &[(FaceId, scx_brep::Edge<'_>)], axis: Vec3) -> bool {
    let eps = 64. * f64::EPSILON;
    let mut ends = BTreeSet::new();
    for f in body.faces() {
        match f.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().cross(axis).length() <= eps => {
                ends.insert(f.id());
            }
            Surface::Plane(p) if p.frame().z().as_vec().dot(axis).abs() <= eps => {}
            Surface::Cylinder(q) if q.frame().z().as_vec().cross(axis).length() <= eps => {}
            _ => return false,
        }
    }
    ends.len() == 2
        && ends.iter().all(|id| rims.iter().any(|(n, _)| n == id))
        && rims.iter().filter(|(id, _)| !ends.contains(id)).count() == 2
        && rims.iter().all(|(id, _)| {
            body.face(*id)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        })
}

fn closed_bore(
    body: &Brep,
    ids: &[FaceId],
    rims: &[(FaceId, scx_brep::Edge<'_>)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let [id] = ids else { return Ok(None) };
    let inward = |f: scx_brep::Face<'_>, sign: f64| {
        f.shell(FaceSide::Front).region().is_solid() == (sign > 0.)
    };
    let [(a, first), (b, last)] = rims else {
        return Ok(None);
    };
    if a != b
        || first.id() == last.id()
        || first.start().id() != first.end().id()
        || last.start().id() != last.end().id()
    {
        return Ok(None);
    }
    let Some(host) = body.face(*a) else {
        return Ok(None);
    };
    let base: Done<Moved> = match host.surface() {
        Surface::Sphere(ball) if body.faces().len() == 2 && !inward(host, ball.sense().sign()) => {
            // The common support runs through both poles. There is
            // no inner loop to drop on this chart. Complete that support.
            let solid = scx_make::sphere(ball.frame(), ball.radius(), cx)
                .map_err(|e| construction(&e))?
                .body;
            let origins: Vec<_> = solid
                .faces()
                .map(|g| (g.id(), vec![Origin::Face(*a)]))
                .collect();
            let (shape, changes) = crate::regions::transplant(body, &solid, &origins, cx)
                .map_err(OffsetError::Defect)?;
            Done::new(shape, changes, Report::empty(0))
        }
        surface => {
            let sense = match surface {
                Surface::Cylinder(q) => q.sense(),
                Surface::Cone(q) => q.sense(),
                _ => return Ok(None),
            };
            if inward(host, sense.sign())
                || body.faces().any(|g| {
                    g.id() != *id && g.id() != *a && !matches!(g.surface(), Surface::Plane(_))
                })
                || body.faces().len() > 4
            {
                return Ok(None);
            }
            scx_local::delete_picks_alone(body, ids, cx)
                .map_err(OffsetError::Local)?
                .kind()
        }
    };

    Ok(Some(base))
}

pub(crate) fn construction(e: &scx_make::MakeError) -> OffsetError {
    match e {
        scx_make::MakeError::Full(t) => OffsetError::Defect(OffsetDefect::Table(*t)),
        e => OffsetError::of_spent(e.kind()).unwrap_or(OffsetError::Defect(OffsetDefect::Geometry)),
    }
}

fn finish(
    body: &Brep,
    picked: &[FaceId],
    map: &Affine,
    made: Done<Moved>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let moved: Vec<_> = picked
        .iter()
        .filter_map(|&id| {
            let (surface, _) = body.face(id)?.surface().transformed(map).ok()?;
            Some((id, surface))
        })
        .collect();
    finish_on(&moved, made, cx)
}

fn finish_on(
    moved: &[(FaceId, Surface)],
    mut made: Done<Moved>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    if made.body.lumps().next().is_none() {
        return Err(OffsetError::NoSolid);
    }
    crate::join::gate_moved(&mut made.body, cx)?;
    // Replace tool-local origins by the original moving faces. A wall
    // that left the stock has no descendant.
    let bounds = made.body.bounding_box().ok_or(OffsetError::NoSolid)?;
    for (id, source) in &mut made.changes.faces.created {
        let Some(face) = made.body.face(*id) else {
            continue;
        };
        if !source
            .as_slice()
            .iter()
            .any(|o| matches!(o, Origin::Operand(..)))
        {
            continue;
        }
        let mut old: Vec<_> = source
            .iter()
            .copied()
            .filter(|o| !matches!(o, Origin::Operand(..)))
            .collect();
        for (g, surface) in moved {
            if scx_surface::same_surface(surface, face.surface(), &bounds, cx.doc.resolution()) {
                old.push(Origin::Face(*g));
            }
        }
        *source = Origins::new(old);
    }
    Ok(Some(made))
}

mod contact;
mod equivalent;
mod measured;
pub(super) mod reopened;
pub(super) mod ridge;
mod section;
mod stepped;
#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests;
fn heal(
    body: &Brep,
    picked: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let mut healed = super::stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_picks_alone(body, picked, cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    cx.metered(&mut budget, |cx| {
        crate::join::gate_moved(&mut healed.body, cx)
    })?;
    Ok(Some(healed.kind()))
}

#[cfg(test)]
#[path = "../../tests/direct/corner_sides.rs"]
mod corner_sides;
