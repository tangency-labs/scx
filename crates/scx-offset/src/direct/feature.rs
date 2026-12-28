// Written for solidcorex. Apache-2.0.
//! Move the material of a closed pocket or projection in its support.
//! A tool is bounded by the actual gap closures, not an arbitrary depth.
use super::{Affine, BTreeSet, Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, Vec3};
use crate::OffsetDefect;
use scx_boolean::BooleanOp;
use scx_brep::{FaceSide, Origin, Origins, op::Report};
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

fn internal_contact(b: &Brep, stock: &Brep, picked: &[FaceId], delta: Vec3) -> bool {
    let zone = b.resolution().zone().mm();
    picked.iter().filter_map(|&id| b.face(id)).any(|wall| {
        let Surface::Cylinder(c) = wall.surface() else {
            return false;
        };
        let axis = c.frame().z().as_vec();
        let centre = c.frame().origin() + delta;
        stock.faces().any(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let sign = if f.shell(FaceSide::Front).region().is_solid() {
                -1.
            } else {
                1.
            };
            let n = p.frame().z().as_vec() * sign;
            let r = c.radius().mm();
            if n.dot(axis).abs() > 64. * f64::EPSILON
                || ((p.frame().origin() - centre).dot(n) - r).abs() > zone
            {
                return false;
            }
            // The plane alone is not enough. Project the finite rim
            // across the tangent ruling. At a gap of r - zone a disk
            // grown to r + zone cuts a half-chord of 2 sqrt(r zone).
            let across = axis.cross(n);
            let strip = 2. * (r * zone).sqrt();
            ![across, -across].into_iter().any(|side| {
                let clear = |p: Point3| (p - centre).dot(side) > strip;
                f.uses().all(|u| {
                    let edge = u.edge();
                    if matches!(
                        edge.shape(),
                        scx_brep::EdgeShape::Curve {
                            curve: scx_curve::Curve::Line(_),
                            ..
                        }
                    ) {
                        clear(edge.start().point()) && clear(edge.end().point())
                    } else {
                        edge.bounding_box()
                            .is_some_and(|b| b.corners().into_iter().all(clear))
                    }
                })
            })
        })
    })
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

pub(super) fn translate(
    body: &Brep,
    ids: &[FaceId],
    v: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some((picked, supports)) = bounded(body, ids, v) else {
        let mut budget = cx.budget();
        if let Some(post) = overhang(body, ids, v, cx, &mut budget)? {
            if internal_contact(body, &post.base.body, &post.picked, v) {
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
                .and_then(|a| scx_num::extent3d::Extent3d::from_corners(a.min() + v, a.max() + v))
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
    if internal_contact(body, &sep.base.body, &picked, v) {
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
) -> Result<Option<Post>, OffsetError> {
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
            if !u.edge().fins().any(|fin| fin.face == *id) {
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
    let mut picked = [*id, cap, bottom.id()];
    picked.sort_unstable();
    // Both rims are planes normal to the axis. Recover their exact
    // span, keeping the wall's chart, including the seam direction.
    let origin = c.frame().origin();
    let t = (top - origin).dot(axis);
    let b = (foot - origin).dot(axis);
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
    // A blind void or another detail inside the post is not part
    // of this selection. The stock must lose just the three faces.
    if stock.body.lumps().count() != body.lumps().count()
        || landing.is_some_and(|face| stock.changes.faces.kept(face).len() != 1)
        || stock
            .changes
            .faces
            .removed
            .iter()
            .any(|id| !picked.contains(id))
        || picked
            .iter()
            .any(|&id| !stock.changes.faces.kept(id).is_empty())
    {
        return Err(super::topology(ids));
    }
    stock.report = stock.report.plus_work(prior);
    stock.changes = crate::shell::one_operand(stock.changes);
    Ok(Some(Post {
        picked,
        base: stock.kind(),
        piece: post,
    }))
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
                let base =
                    scx_local::delete_picks_alone(body, ids, cx).map_err(OffsetError::Local)?;
                if internal_contact(body, &base.body, ids, v) {
                    return Err(super::topology(ids));
                }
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
                let base = plug.fill(body, cx)?;
                if internal_contact(body, &base.body, ids, v) {
                    return Err(super::topology(ids));
                }
                return Ok(Some(base));
            }
            closed_bore(body, ids, &rims, cx)
        },
        |base| base.as_ref().map(|d| &d.report),
    )?;
    let Some(base) = base else { return Ok(None) };
    let bounds = base.body.bounding_box().ok_or(OffsetError::NoSolid)?;
    let o = c.frame().origin() + v;
    let axis = c.frame().z().as_vec();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in bounds.corners() {
        let z = (p - o).dot(axis);
        lo = lo.min(z);
        hi = hi.max(z);
    }
    lo = depth.0.unwrap_or_else(|| lo - c.radius().mm());
    hi = depth.1.unwrap_or_else(|| hi + c.radius().mm());
    let frame = Frame::new(o + axis * lo, axis, c.frame().x().as_vec())
        .ok_or_else(|| super::topology(ids))?;
    let tool = cx
        .metered(&mut budget, |cx| {
            scx_make::cylinder(&frame, c.radius(), Length::from_mm(hi - lo), cx)
        })
        .map_err(|e| construction(&e))?;
    let cut = super::stage(
        cx,
        &mut budget,
        |cx| {
            scx_boolean::boolean(&base.body, &tool.body, BooleanOp::Subtract, cx)
                .map_err(OffsetError::Boolean)
        },
        |d| Some(&d.report),
    )?;
    cx.metered(&mut budget, |cx| {
        contact::accept(&base.body, &cut.body, &cut.changes, ids, cx)?;
        finish(
            body,
            ids,
            &Affine::translation(v),
            base.then(cut.kind()),
            cx,
        )
    })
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

pub(super) fn construction(e: &scx_make::MakeError) -> OffsetError {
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
pub(super) mod ridge;
mod section;
mod stepped;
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
