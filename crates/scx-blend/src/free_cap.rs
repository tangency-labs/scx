// Written for solidcorex. Apache-2.0.
//! A free cap where a round ends at a crowded vertex (row `BL14i`, research 80's
//! "`BL14i` as built").
//!
//! At an [`EndKind::OnEndFace`](crate::EndKind::OnEndFace) end whose vertex holds more edges
//! than the one end face (two others) or the two end faces of row `BL14h` (three) take, the
//! sides of the end need not lie on one face the rib could be put in. Where both supports
//! are bounded at the vertex by a line that runs through their rail's foot (a "split" spoke
//! of row `BL10`), the end is the pin's free cap ("an End whose sides do not lie on the same
//! extended face builds a free cap bounded by its end rib and side edges"): the plane
//! through the vertex square to the edge, bounded by the rib at the vertex's station and the
//! two side lines from the feet to the vertex. It is [`corner::cap`]'s cap, built by the
//! same step.
//!
//! **Why the cap is the body's boundary.** The round's section at the vertex's station is
//! the region `C` between the rib and the two spokes, inside the triangle `T` of the vertex
//! and the two feet (the rib bows toward the vertex). Where no face of the body meets the
//! open triangle `T`, the body's indicator is the same on both sides of every point of open
//! `C`: the region the round takes (material for a convex round, void for a concave one)
//! continues past the vertex's station, so `C` is the boundary between what the round
//! changes and what it leaves. A face meeting open `T` (a lip across the end, a face of the
//! corner reaching over the section) makes the cap wrong, and the end stays refused as
//! [`SetbackWhy::Crowded`](crate::SetbackWhy::Crowded).
//!
//! **The proof.** Every face whose box meets `T`'s box ([`Brep::faces_meeting`]: every
//! face with a point within the resolution of it) is shown clear of open `T`, in closed
//! form against the cap plane `P`: a plane meets `P` in a line (or not at all, parallel; a
//! plane on `P` is refused); a cylinder whose axis lies along `P` in at most two lines of
//! its axis direction; a sphere in at most a point where it touches `P`; a NURBS surface
//! whose control net lies on one closed side of `P` (positive weights, the face within the
//! net's domain) in the hull of its control points on `P`, which must lie across a line
//! from `T`. Each line or point must miss open `T` by more than the resolution's
//! approximation tolerance. Any other face (a cone, a torus, a procedural face, a cylinder
//! tilted to `P`, a sphere or net through `P`, or a face whose surface crosses `T` past its
//! edges) is decided over cells of its uv box (row `PF1291`, [`Triangle::clear_over_cells`]):
//! each cell the face is proved off, or whose certified surface box lies on one side of `P`
//! or casts on `P` a shadow apart from `T`, holds none of it; a cell proved wholly in the face
//! whose shadow lies inside `T` and whose surface is on both sides of `P` is a witness that
//! the face crosses `T`. The pin proves nothing here (it builds the cap and checks the body);
//! a face neither proved clear nor crossing within the cells is not proved and refused.
//!
//! **On an end face's plane** (row `PF922`). Where two plane end faces meet at the end and
//! neither side edge lies along the other's end face, the cap is on the squarer end face's
//! plane instead of the plane square to the edge ([`end_plane`]): each rail runs to that
//! plane, and the same proof holds of the triangle there, for any section. Where a step face
//! lies in that plane beneath a wall that crosses the triangle (row `PF3985`, [`step`]), the
//! triangle is proved in its two parts either side of the wall, the step face covering the
//! part on its side: the section cuts the step face back there.
//!
//! **Cost.** Only an end that was refused before reaches it: the vertex's edge count first,
//! then row `BL14h`'s test, the cap, one box query and one closed-form test per face found.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::{Extent2d, Hull2d};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{OnSurface, Surface, curve_on_surface};

use crate::corner::{self, Cap, EndPlane, Spoke, SpokeKind};
use crate::runout::{leaving, outward};
use crate::{Bend, CornerKind, EndKind, Plan};

/// The cosine under which two directions are square (a cylinder's axis along the plane).
const ALONG: f64 = 1e-9;

/// The free cap where the round of `e` ends at `v`, `None` where the end is no crowded
/// [`EndKind::OnEndFace`] end of a plane round, its supports' edges at `v` are no lines
/// through the feet, or a face of the body is not proved clear of the cap's triangle.
///
/// Two plane end faces are row `BL14h`'s cut, but for the ends of [`end_plane`], whose cap is
/// on one end face's plane.
///
/// # Errors
///
/// That end face, where its plane closes the end and no cap on it is proved: the round's
/// rails do not both reach it on their faces, or a face of the body is in its way.
pub(crate) fn free_cap(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
) -> Result<Option<Cap>, FaceId> {
    let Some(c) = plan.corner(v) else {
        return Ok(None);
    };
    if c.kind() != CornerKind::End(EndKind::OnEndFace) || c.blended() != [e] {
        return Ok(None);
    }
    // a plain end: the end face read first, so the route is chosen by its geometry. A plane
    // whose section crosses a step's wall above a short side edge (row PF4356); a curved one
    // tangent along a support's side edge to the plane square to the edge, the round's
    // ledge on that plane (row PF6133); else the cut by the end face
    if c.others().len() <= 2 {
        let curved = plain_end(body, e, c.others())
            .and_then(|(end, _)| body.face(end))
            .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_)));
        return if curved {
            on_tangent_plane(body, plan, v, e)
        } else {
            Ok(on_step(body, plan, v, e, c.others()))
        };
    }
    let supports: Vec<FaceId> = body
        .edge(e)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect());
    let Ok(supports) = <[FaceId; 2]>::try_from(supports) else {
        return Ok(None);
    };
    // two plane end faces are row BL14h's cut; the free cap takes a two-end-face end only
    // where an end face is curved (row BL38a), or on one end face's plane (rows PF922, PF963,
    // PF976); and not where both side edges bend as the round's or meet their end faces
    // smoothly (the plan's [`crate::Corner::both_sides_same`]): the pin cuts that round by
    // both end faces, running it on past the vertex (row PF982)
    if c.both_sides_same() {
        return Ok(None);
    }
    // both side edges cliffs between two end faces, a curved one of which holds the other side
    // edge: the pin closes the round on that face's surface (`finish_nx1_end`, its
    // `face_holds_edge` pick), which is the cut by both end faces, not a free cap (row FC10-1)
    if supports.iter().all(|&s| c.same_side(s) == Some(false))
        && holding_end_face(body, c.others(), supports).is_some()
    {
        return Ok(None);
    }
    match walls(body, plan, (v, e), c.others(), supports) {
        Some(Walls::Plane(on)) => {
            return corner::cap_by(body, plan, v, e, corner::Next::One, corner::CapOn::End(on))
                .filter(|cap| proved(body, e, cap))
                .map(Some)
                .ok_or(on.face);
        }
        Some(Walls::Cut) => return Ok(None),
        None => {}
    }
    if !corner::plane_round(body, e) {
        return Ok(None);
    }
    Ok(corner::cap(body, plan, v, e).filter(|cap| proved(body, e, cap)))
}

/// The free cap of a plain end, at a vertex of three edges, whose section crosses a step's
/// wall (row `PF4356`): the end face `F` between the two side edges is a plane, one side edge
/// is a short line ending below the rail's foot on its support, at a vertex where a line edge
/// of the support runs on along it through the foot, between the support and a face `G`
/// coplanar with `F` (the end face beyond the step), and the round's section on `F`'s plane
/// crosses `F`'s wall at that vertex ([`step`]). The cap is on that plane, built into `G`, the
/// step face `F` cut back by the section beneath the wall, as at a crowded end's step ([`step`],
/// row `PF3985`); `None` for any other end.
///
/// That is the pin's step split (`split_smooth_end_at_step_face`, with `find_step_wall_crossing`
/// finding the wall) carried to a wall at the short side edge's far vertex: the pin finds the
/// wall at the vertex only, and builds this end by its crease trim instead (`trim_at_creases`,
/// row `PF4376`), the same body.
fn on_step(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId, others: &[EdgeId]) -> Option<Cap> {
    let tol = body.resolution().approx().mm();
    let faces_of = |y: EdgeId| -> Option<[FaceId; 2]> {
        let f: Vec<FaceId> = body.edge(y)?.fins().map(|f| f.face).collect();
        f.try_into().ok()
    };
    let &[a, b] = others else {
        return None;
    };
    let supports = faces_of(e)?;
    let [fa, fb] = [faces_of(a)?, faces_of(b)?];
    let end = fa
        .into_iter()
        .find(|f| fb.contains(f) && !supports.contains(f))?;
    let Surface::Plane(p) = body.face(end)?.surface() else {
        return None;
    };
    let n = Vec3::from(p.frame().z());
    let origin = p.frame().origin();
    // topology first: a side edge that is a line whose far vertex has a line edge on along it,
    // of a face coplanar with the end face
    let coplanar = |g: FaceId| {
        g != end
            && corner::flush_with(body, g, n)
            && body.face(g).is_some_and(|f| match f.surface() {
                Surface::Plane(q) => (q.frame().origin() - origin).dot(n).abs() <= tol,
                _ => false,
            })
    };
    let runs_on = |y: EdgeId| {
        body.edge(y).is_some_and(|g| {
            let far = if g.start().id() == v {
                g.end()
            } else {
                g.start()
            };
            is_line(g, tol)
                && far
                    .edges()
                    .any(|h| h.id() != y && is_line(h, tol) && h.fins().any(|f| coplanar(f.face)))
        })
    };
    // At a concave ledge a wall edge can end at the vertex, pointing
    // away from the rail. The other spoke splits its edge and the
    // missing span extends the wall on its own plane.
    let extended = !others.iter().any(|&y| runs_on(y));
    // Only extend the free end of a straight landing rail. At
    // the opposite end the selected upright must turn the bend
    // from concave to convex. A tangent chain continuing up a
    // rounded step keeps its existing end treatment (PF4890).
    let meets_upright = || {
        let Some(rail) = body.edge(e) else {
            return false;
        };
        let other = if rail.start().id() == v {
            rail.end()
        } else {
            rail.start()
        };
        plan.corner(other.id()).is_some_and(|c| {
            matches!(
                c.kind(),
                CornerKind::Mixed | CornerKind::Meet { bend: None }
            ) && c.blended().iter().any(|&edge| {
                corner::plane_round(body, edge) && plan_bend(plan, edge) == Some(Bend::Convex)
            })
        })
    };
    if extended
        && (plan_bend(plan, e) != Some(Bend::Concave)
            || !meets_upright()
            || !corner::plane_round(body, e)
            || !others
                .iter()
                .all(|&id| body.edge(id).is_some_and(|g| is_line(g, tol))))
    {
        return None;
    }
    let along = -leaving(body, e, v)?;
    let out = if n.dot(along) < 0.0 { -n } else { n };
    let mut cap = corner::cap_by(
        body,
        plan,
        v,
        e,
        if extended {
            corner::Next::Landing
        } else {
            corner::Next::Chained
        },
        corner::CapOn::End(EndPlane { face: end, out }),
    )?;
    if extended {
        let span = cap.spokes.iter().any(|s| s.kind == SpokeKind::Lean);
        let split = cap.spokes.iter().any(|s| s.kind == SpokeKind::Split);
        return (span && split && proved(body, e, &cap)).then_some(cap);
    }
    let mut chained = cap.spokes.iter().filter_map(|s| match s.kind {
        SpokeKind::Chain { on, .. } => Some((s.face, on)),
        _ => None,
    });
    let (Some((face, on)), None) = (chained.next(), chained.next()) else {
        return None;
    };
    let into = body.edge(on)?.fins().map(|f| f.face).find(|&f| f != face)?;
    if !coplanar(into) || !cap.spokes.iter().any(|s| s.kind == SpokeKind::Split) {
        return None;
    }
    cap.on = Some(into);
    proved(body, e, &cap).then_some(cap)
}

/// The end face of a plain end at a vertex of three edges, the round's `e` and the two side
/// edges `others`: the face both side edges bound other than the round's supports, with the
/// supports. `None` for any other end.
fn plain_end(body: &Brep, e: EdgeId, others: &[EdgeId]) -> Option<(FaceId, [FaceId; 2])> {
    let faces_of = |y: EdgeId| -> Option<[FaceId; 2]> {
        let f: Vec<FaceId> = body.edge(y)?.fins().map(|f| f.face).collect();
        f.try_into().ok()
    };
    let &[a, b] = others else {
        return None;
    };
    let supports = faces_of(e)?;
    let [fa, fb] = [faces_of(a)?, faces_of(b)?];
    let end = fa
        .into_iter()
        .find(|f| fb.contains(f) && !supports.contains(f))?;
    Some((end, supports))
}

/// The ledge where a plain end's end face `F` is a cylinder tangent to the cap's plane `P`
/// (through the vertex, square to the edge) all along a support's side edge, and lying on
/// `P`'s far side from the round (row `PF6133`, t2 1220zzLT): the free cap on `P`, its spoke
/// on that support the side edge's piece to the foot, the other a new line across its support.
///
/// **Why the end is `P` and not `F` run on.** The side edge is a line of `F`'s axis direction
/// in `P` (a generator), so `F`'s tangent plane is `P` along the whole of it, and `F` lies on
/// the closed side of `P` away from the round: `F` meets `P` in that line only, on the cap's
/// side between the vertex and the foot. Every face is then proved clear of the cap's open
/// triangle ([`proved`]), as for any free cap: the body's material is the same on both sides
/// of the open section there, so the section is the boundary between what the round takes and
/// what it leaves, and nothing of the body lies beneath it that `F` run on could end the round
/// on. `F` run on past its side edge into the round's footprint (what both kernels built
/// before, the cylinder "out of nowhere") cuts away stock below the selected edge that no face
/// of the body bounds, changes by a jump as the last strip of a flat face beside `F` goes
/// (a lip rounded by `h/2 - ε` keeps a strip of its top on `P`, and its end there is this
/// ledge, the cut by that strip's plane), and limits the round to `F`'s radius. A cylinder
/// that touches `P` at one point only, or along a line that is not this side edge, is no such
/// end: the cut by `F` holds there. The same reading for a nose of one face or of two.
///
/// Read the same at an end the plan finds a rail runs out at ([`crate::EndKind::RunsOut`]):
/// that is a fact of the trace past the vertex, and the ledge ends the round at the vertex
/// ([`corner::runout_cap`]), so the end is one law whatever the round's size.
///
/// # Errors
///
/// The end face, where the end is of this class (`F` a cylinder tangent to `P` along the side
/// edge, past `P`) but the cap is not built or not proved clear: refused, never the cut by
/// `F` instead.
pub(crate) fn on_tangent_plane(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
) -> Result<Option<Cap>, FaceId> {
    let Some(c) = plan.corner(v) else {
        return Ok(None);
    };
    if c.blended() != [e] {
        return Ok(None);
    }
    let Some(end) = plain_end(body, e, c.others()).map(|(end, _)| end) else {
        return Ok(None);
    };
    match tangent_class(body, v, e, c.others()) {
        Some(junction) => {
            let cap = corner::cap(body, plan, v, e).ok_or(end)?;
            let along = cap.spokes.iter().any(|s| {
                s.next == junction && matches!(s.kind, SpokeKind::Split | SpokeKind::Whole)
            });
            if along && proved(body, e, &cap) {
                Ok(Some(cap))
            } else {
                Err(end)
            }
        }
        None => Ok(None),
    }
}

/// The ledge's plane where the round of `e` ends at `v` on it ([`on_tangent_plane`]): through
/// the vertex, square to the edge, given as its point and normal.
pub(crate) fn ledge_plane(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
) -> Option<(Point3, Vec3)> {
    let c = plan.corner(v)?;
    if c.blended() != [e] {
        return None;
    }
    tangent_class(body, v, e, c.others())?;
    Some((body.vertex(v)?.point(), leaving(body, e, v)?))
}

/// The side edge along which a plain end's end face is a cylinder tangent to the plane through
/// `v` square to `e`, lying past that plane from the round ([`on_tangent_plane`]'s class);
/// `None` where the end is not of that class.
fn tangent_class(body: &Brep, v: VertexId, e: EdgeId, others: &[EdgeId]) -> Option<EdgeId> {
    let tol = body.resolution().approx().mm();
    let (end, supports) = plain_end(body, e, others)?;
    let Surface::Cylinder(cyl) = body.face(end)?.surface() else {
        return None;
    };
    let out = -leaving(body, e, v)?;
    let point = body.vertex(v)?.point();
    let axis = Vec3::from(cyl.frame().z());
    // the cylinder's normal at the vertex, unsigned: its radial direction there
    let from = point - cyl.frame().origin();
    let radial = from - axis * from.dot(axis);
    let unit = radial.normalized()?;
    // tangent to P at the vertex, and lying past P away from the round (its axis there).
    // This is the tangent-plane cap's zero-tilt case only: t2 zzLY B rules the end law is the
    // cap on F's tangent plane along the junction at any tilt, with no FLUSH or angle
    // selection between laws; row PF6136 replaces this comparison and the square cap of
    // [`on_tangent_plane`] with that cap on an explicit frame (never `Cap.on` = F)
    if unit.as_vec().cross(out).length() > corner::FLUSH || radial.dot(out) >= 0.0 {
        return None;
    }
    // the side edge on a support that is a line along the axis: F's generator through the
    // vertex, so F's tangent plane is P all along it; and a sharp edge there, the support's
    // normal at the vertex off P's (a support F runs on from smoothly, an earlier round's
    // tangent face, is no such end: the round ends on F as before)
    let wall_of = |y: EdgeId| -> Option<FaceId> {
        let g = body.edge(y)?;
        if !is_line(g, tol) || leaving(body, y, v)?.cross(axis).length() > corner::FLUSH {
            return None;
        }
        g.fins()
            .map(|f| f.face)
            .find(|&f| supports.contains(&f) && sharp_to(body, f, point, out))
    };
    let (junction, wall) = others.iter().find_map(|&y| wall_of(y).map(|w| (y, w)))?;
    // and F leaves the other support `S` on the wall's open side: the trace of F on `S` at the
    // vertex, F's other edge there, runs away from the round's side of the wall. Where it runs
    // into that side, F is a wall standing across `S`'s strip the round runs on (a boss over a
    // top face, an arc cut into a plate), and the round runs on to it as before
    let other = supports.into_iter().find(|&f| f != wall)?;
    let trace = others.iter().copied().find(|&y| {
        y != junction
            && body
                .edge(y)
                .is_some_and(|g| g.fins().any(|f| f.face == other))
    })?;
    let open = crate::cliff::outward_at(body, wall, point)?;
    (leaving(body, trace, v)?.dot(open) > 0.0).then_some(junction)
}

/// Whether face `f`'s normal at `q` (on it) is proved off the line of `n`: `f` a plane, or a
/// cylinder; any other surface is not read, and answers no.
fn sharp_to(body: &Brep, f: FaceId, q: Point3, n: Vec3) -> bool {
    let normal = body.face(f).and_then(|face| match face.surface() {
        Surface::Plane(p) => Some(Vec3::from(p.frame().z())),
        Surface::Cylinder(c) => {
            let a = Vec3::from(c.frame().z());
            let w = q - c.frame().origin();
            (w - a * w.dot(a))
                .normalized()
                .map(scx_num::math::UnitVec3::as_vec)
        }
        _ => None,
    });
    normal.is_some_and(|m| m.cross(n).length() > corner::FLUSH)
}

/// Whether the round of `e` ends at `v` on one end face's plane ([`end_plane`]): the free cap's
/// end there, built or refused by that face, whatever the round's section.
pub(crate) fn on_end_plane(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> bool {
    let Some(c) = plan.corner(v) else {
        return false;
    };
    let supports: Vec<FaceId> = body
        .edge(e)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect());
    c.kind() == CornerKind::End(EndKind::OnEndFace)
        && c.blended() == [e]
        && <[FaceId; 2]>::try_from(supports).is_ok_and(|s| {
            matches!(
                walls(body, plan, (v, e), c.others(), s),
                Some(Walls::Plane(_))
            )
        })
}

/// Of the two end faces at an end, one edge between them, a curved one whose surface holds the
/// whole side edge on the other (the pin's `face_holds_edge`: its coincidence check of that edge
/// on the face's surface continued past the face). `None` where both are planes or neither
/// curved one holds it.
///
/// The check is [`curve_on_surface`] over the face's uv box grown to the feet of the edge's
/// ends, so it reaches the surface past the face: an exact answer (proved, or every event
/// isolated near), not a sampled one. A check that fails (its budget, or a defect in the
/// isolation) answers no hold: the free cap's end, as before.
fn holding_end_face(body: &Brep, others: &[EdgeId], supports: [FaceId; 2]) -> Option<FaceId> {
    let (middle, ends) = corner::two_end_faces(body, others, supports)?;
    let side_on = |g: FaceId| {
        others.iter().copied().find(|&y| {
            y != middle
                && body
                    .edge(y)
                    .is_some_and(|y| y.fins().any(|fin| fin.face == g))
        })
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let res = body.resolution();
    [(ends[0], ends[1]), (ends[1], ends[0])]
        .into_iter()
        .find(|&(f, g)| {
            let (Some(face), Some(side)) = (body.face(f), side_on(g).and_then(|y| body.edge(y)))
            else {
                return false;
            };
            let s = face.surface();
            let EdgeShape::Curve { curve, interval } = side.shape() else {
                return false;
            };
            if matches!(s, Surface::Plane(_)) {
                return false;
            }
            let Some(uv_box) = face.uv_box() else {
                return false;
            };
            let mut hull = Hull2d::EMPTY;
            hull.add_extent(uv_box);
            for p in [side.start().point(), side.end().point()] {
                match s.invert(p, None, Some(&uv_box), &mut budget, &stop) {
                    Ok(foot) => hull.add(foot.into_foot().at),
                    Err(_) => return false,
                }
            }
            let Some(over) = hull.finish() else {
                return false;
            };
            matches!(
                curve_on_surface(curve, interval, s, &over, res, &mut budget, &stop),
                Ok(OnSurface::Proved(_) | OnSurface::Isolated(_))
            )
        })
        .map(|(f, _)| f)
}

/// How a round ends at two plane end faces.
enum Walls {
    /// On one end face's plane ([`end_plane`]).
    Plane(EndPlane),
    /// One edge joins the end faces, and the end is row `BL14h`'s cut by both.
    Cut,
}

/// How the round of `e` ends at `v` between two plane end faces; `None` for any other end.
fn walls(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<Walls> {
    // three other edges are the common end, and the cheaper ask (row PF976)
    let two = corner::two_end_faces(body, others, supports);
    let more = match two {
        None if others.len() > 3 => corner::end_faces(body, others, supports),
        _ => None,
    };
    let (middle, ends) = two
        .as_ref()
        .map(|(x, ends)| (std::slice::from_ref(x), *ends))
        .or_else(|| more.as_ref().map(|(m, ends)| (m.as_slice(), *ends)))?;
    let planar = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    let tol = body.resolution().approx().mm();
    let straight =
        supports.iter().all(|&f| planar(f)) && body.edge(e).is_some_and(|g| is_line(g, tol));
    let flat = ends.map(planar);
    match flat {
        [true, true] => {}
        // one end face curved (row LB54): its tangent plane at `v` stands in for its plane
        // in [`end_plane`]'s choice, and the end is capped there only on the planar one;
        // any other end is the free cap's, as before
        [true, false] | [false, true] => {
            let curved = if flat[0] { ends[1] } else { ends[0] };
            let normals = ends.map(|f| {
                if f == curved {
                    tangent_outward(body, f, v, side_on(body, others, supports, f))
                } else {
                    outward(body, f)
                }
            });
            let on = straight
                .then(|| end_plane(body, plan, (v, e), middle, supports, ends, normals))
                .flatten()?;
            return (on.face != curved).then_some(Walls::Plane(on));
        }
        [false, false] => return None,
    }
    let normals = ends.map(|f| outward(body, f));
    match straight
        .then(|| end_plane(body, plan, (v, e), middle, supports, ends, normals))
        .flatten()
    {
        Some(on) => Some(Walls::Plane(on)),
        None => (middle.len() == 1).then_some(Walls::Cut),
    }
}

/// The edge of `others` between the end face `f` and a support: its side edge.
fn side_on(body: &Brep, others: &[EdgeId], supports: [FaceId; 2], f: FaceId) -> Option<EdgeId> {
    others.iter().copied().find(|&y| {
        body.edge(y).is_some_and(|y| {
            y.fins().any(|fin| fin.face == f) && y.fins().any(|fin| supports.contains(&fin.face))
        })
    })
}

/// The unit outward normal of the curved face `f` at its vertex `v` (away from the solid): its
/// surface's normal at the vertex's foot on it. `None` where the foot is not found.
///
/// **At a cone's apex** (row PF3160: an earlier chamfer's cone ending at the vertex) the
/// surface has no normal, and the normal is the one the face has as it reaches the vertex
/// along its side edge `side`: every curve on a cone that reaches the apex does so along a
/// ruling, and the cone's normal is the same at every point of a ruling past the apex, so the
/// ruling the side edge leaves along gives it, read at a point of that ruling one edge chord
/// from the apex. `None` with no side edge.
fn tangent_outward(body: &Brep, f: FaceId, v: VertexId, side: Option<EdgeId>) -> Option<Vec3> {
    let face = body.face(f)?;
    let at = body.vertex(v)?.point();
    let s = face.surface();
    let tol = body.resolution().approx().mm();
    // perf: one inversion, only at a crowded end beside a curved end face (row LB54)
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let near = match s {
        Surface::Cone(c) if (c.pole().point - at).length() <= tol => {
            let g = body.edge(side?)?;
            let chord = (g.end().point() - g.start().point()).length();
            at + leaving(body, g.id(), v)? * chord
        }
        _ => at,
    };
    let foot = s
        .invert(near, None, None, &mut budget, &stop)
        .ok()?
        .into_foot();
    if (s.point(foot.at) - near).length() > tol {
        return None;
    }
    let n = s.normal(foot.at, [Approach::Above; 2])?.as_vec();
    Some(if face.shell(FaceSide::Front).region().is_solid() {
        -n
    } else {
        n
    })
}

/// The end face whose plane closes the round of `e` at its end `v`, where two plane end faces
/// `ends` meet there along the edge `middle`, or with faces between them along the edges
/// `middle` (row `PF976`), and neither side edge lies along the other's end face (row
/// `PF922`); `None` where the end is row `BL14h`'s cut by both.
///
/// **Where.** `e` meets at `v` a side edge where each support ends on its end face, and the
/// edges `middle` running from one end face to the other. Both side edges are cliffs (they bend against `e`, by more than the pin's
/// tangency) or one is and the other bends against `e` by less (row `PF963`), and neither
/// leaves `v` within the pin's tangency of the plane of the other's end face. There the pin (`finish_nx1_end`) closes the round on one end face and runs the
/// other support's rail on to that face's plane (`rail_ends_on_end_face`); at every other
/// such end it ends that rail on its own side edge.
///
/// **One cliff.** The cliff's end face. A side that runs on into its end face within the
/// pin's tangency is smooth to it, and bends as the round does (WR-600): the round is closed
/// on the end face at the cliff's edge (`make_nx1_corner_topology`), in whatever order the
/// vertex's edges come. Both sides smooth keep the cut by both.
///
/// **Two cliffs.** The face squarer to the round: the larger cosine between `e`'s direction and a
/// face's normal. That is the measure of the pin's own `squarest_end_face` (the blended
/// tangent against the normal of the side and middle edges' tangents, which lie in the end
/// face), though not the pin's choice here: the pin never asks it at such an end and takes
/// the first of the two in the order of the vertex's edges, so its body depends on that
/// order (`docs/12-solidcore-bugs.md`). The measure does not: a body and its mirror image
/// get the same solid.
///
/// **A cliff and a side of the round's convexity** (row PF3985). Where faces stand between the
/// two end faces, one side a cliff and the other sharp and bending as the round does: the
/// cliff's end face ([`cliff_and_same`], the pin's choice), however the side edges leave.
///
/// **A tie** has no squarer face, and is row `BL14h`'s cut by both, which treats the two
/// alike. Two measures tie where they differ by no more than their rounding. The directions
/// are differences of points of coordinates up to `c` over edges of length `l` or more, each
/// point off by half a unit of rounding in each coordinate, so a direction is off by up to
/// `2 eps c / l`, and by `4 eps` more from its scaling to a unit vector; a normal is off as
/// the edges it spans are. One measure is a product of two such, off by twice that and
/// `2 eps` of its sum; the two measures together by less than `32 eps (1 + c / l)`.
pub(crate) fn end_plane(
    body: &Brep,
    plan: &Plan,
    (v, e): (VertexId, EdgeId),
    middle: &[EdgeId],
    supports: [FaceId; 2],
    ends: [FaceId; 2],
    normals: [Option<Vec3>; 2],
) -> Option<EndPlane> {
    let bend = corner::bend_of(plan, e)?;
    let [s0, s1] = supports;
    let [f0, f1] = ends;
    let others = plan.corner(v)?.others();
    let side = |s: FaceId| {
        others.iter().copied().find(|&y| {
            !middle.contains(&y)
                && body
                    .edge(y)
                    .is_some_and(|y| y.fins().any(|fin| fin.face == s))
        })
    };
    let sides = [side(s0)?, side(s1)?];
    let normals = [normals[0]?, normals[1]?];
    let mut sharp = [false; 2];
    let mut same = [false; 2];
    for ((((s, side), n), sharp), same) in supports
        .into_iter()
        .zip(sides)
        .zip(normals)
        .zip(&mut sharp)
        .zip(&mut same)
    {
        let on = outward(body, s)?;
        *sharp = on.cross(n).length() > corner::PIN_TANGENCY_SIN;
        // a side within the pin's tangency bends as the round does (the doc's "one cliff"),
        // whatever the sign of its near-zero bend: a tangent side reads zero, its sign the
        // rounding's (row PF3160)
        let across = corner::into_face(body, s, side, v).ok()?.dot(n);
        let cliff = !*sharp
            || match bend {
                Bend::Convex => across > 0.0,
                Bend::Concave => across < 0.0,
            };
        // a sharp side that bends as the round does (the pin's `same`): the doc's "a cliff
        // and a side of the round's convexity", read below
        *same = *sharp && !cliff;
        if !*same && !(cliff && (*sharp || on.dot(n) > 0.0)) {
            return None;
        }
    }
    let out = -leaving(body, e, v)?;
    let taus = [leaving(body, sides[0], v)?, leaving(body, sides[1], v)?];
    // At a flush overhang the underside continues the landing's
    // plane with the opposite normal. Cutting on both planes would
    // run the section along the shared seam. Close on the transverse
    // wall instead, extending its boundary up to the round.
    if middle.len() == 1 && bend == Bend::Concave && sharp == [true, true] {
        let first = (f0, normals[0], taus[0], outward(body, s0)?);
        let second = (f1, normals[1], taus[1], outward(body, s1)?);
        for ((face, n, tau, landing), (under, back, along, wall)) in
            [(first, second), (second, first)]
        {
            if (n - out).length() < 64. * f64::EPSILON
                && (along - out).length() < 64. * f64::EPSILON
                && (back + landing).length() < 64. * f64::EPSILON
                && (tau - wall).length() < 64. * f64::EPSILON
                && matches!(body.face(under)?.surface(), Surface::Plane(_))
                && matches!(body.face(face)?.surface(), Surface::Plane(_))
            {
                return Some(EndPlane { face, out });
            }
        }
    }
    if same != [false, false] {
        return cliff_and_same((middle, ends, normals), (same, sharp), out, taus);
    }
    let leaves = |n: Vec3, tau: Vec3| !(n.dot(tau).abs() > corner::PIN_TANGENCY_SIN);
    if leaves(normals[0], taus[1]) || leaves(normals[1], taus[0]) {
        return None;
    }
    let [a, b] = normals.map(|n| n.dot(out));
    let on_first = match sharp {
        [true, false] => true,
        [false, true] => false,
        [true, true] => squarer(
            body,
            &[&[e, sides[0], sides[1]], middle].concat(),
            [a.abs(), b.abs()],
        )?,
        [false, false] => return None,
    };
    let (face, n, along) = if on_first {
        (f0, normals[0], a)
    } else {
        (f1, normals[1], b)
    };
    Some(EndPlane {
        face,
        out: if along < 0.0 { -n } else { n },
    })
}

/// The end plane where one side edge is a cliff and the other a sharp edge of the round's own
/// convexity (row PF3985; the doc's "a cliff and a side of the round's convexity" of
/// [`end_plane`]), with faces standing between the two end faces (`middle` of two edges or
/// more): the cliff's end face, its plane closing the round. That is the pin's
/// `finish_nx1_end` where the side edges share no face at a vertex of more than three edges and
/// one side is of the round's convexity (`same`): it ends the round on the cliff's end face,
/// and the rail on the other support runs to that face's plane (its cap edge along the support
/// and the plane, `OnExtendEdge`). The pin first refuses a side that leaves the vertex along
/// the round's edge within its tangency (`cusp_side_edge`: the face between them comes to a
/// point, so there is no cap), and so does this. `None` there, where both sides are of the
/// round's convexity, and where one middle edge joins the end faces, which stays row
/// `BL14h`'s cut by both.
///
/// `out` is the round's edge's direction out through the vertex, `taus` the side edges'
/// tangents leaving it, `sharp` whether each side edge is sharp (not tangent to its end face).
fn cliff_and_same(
    (middle, ends, normals): (&[EdgeId], [FaceId; 2], [Vec3; 2]),
    (same, sharp): ([bool; 2], [bool; 2]),
    out: Vec3,
    taus: [Vec3; 2],
) -> Option<EndPlane> {
    if middle.len() < 2 {
        return None;
    }
    let cliff = match same {
        [false, true] => 0,
        [true, false] => 1,
        _ => return None,
    };
    // `out` points away from the edge, the side tangents away from the vertex along their
    // edges: a cusp side runs back along the edge, against `out`; a side smooth to its end
    // face is no cusp (the pin passes over a tangential side edge use)
    if taus
        .iter()
        .zip(sharp)
        .any(|(tau, sharp)| sharp && -tau.dot(out) >= corner::PIN_TANGENCY_COS)
    {
        return None;
    }
    let (face, n) = (*ends.get(cliff)?, *normals.get(cliff)?);
    Some(EndPlane {
        face,
        out: if n.dot(out) < 0.0 { -n } else { n },
    })
}

/// Whether the first of two end faces is the squarer by its measure, of `[a, b]`; `None` at a
/// tie ([`end_plane`]). `edges` are the vertex's.
fn squarer(body: &Brep, edges: &[EdgeId], [a, b]: [f64; 2]) -> Option<bool> {
    let mut reach = 0.0_f64;
    let mut short = f64::INFINITY;
    for &id in edges {
        let g = body.edge(id)?;
        let [p, q] = [g.start().point(), g.end().point()];
        short = short.min((q - p).length());
        for c in [p, q] {
            reach = reach.max(c.x.abs()).max(c.y.abs()).max(c.z.abs());
        }
    }
    let tie = 32.0 * f64::EPSILON * (1.0 + reach / short);
    ((a - b).abs() > tie).then_some(a > b)
}

/// Whether `cap`, the end of the round of `e`, is the body's boundary: every spoke that is no
/// edge clear of its support's other edges, and every face near the cap's triangle proved
/// clear of it (the module docs).
///
/// A cap on an end face's plane across which a step face's wall runs ([`step`], row
/// `PF3985`) is proved by its two parts instead: every face clear of each, but the step face,
/// which covers the part on its side.
///
/// Where the wall is an arc ([`ArcWall`], row `PF4315`), the step face and the wall's other
/// face are proved by their edges instead of by the part on the cliff's side, whose chord
/// the arc bulges past: each meets the triangle by no edge but the wall (the step face
/// keeps its spoke's edge on the triangle's side), so within the triangle the step face lies
/// on its side of the arc, which covers the part on the step's side and the arc's lens, and
/// the wall's other face, a cylinder about the arc's axis, meets the cap's plane in the arc
/// only.
fn proved(body: &Brep, e: EdgeId, cap: &Cap) -> bool {
    let chained = cap
        .spokes
        .iter()
        .any(|s| matches!(s.kind, SpokeKind::Chain { .. }));
    triangle(body, e, cap).is_some_and(|tri| match step(body, cap, &tri) {
        Some((host, parts, arc)) => {
            let Some((cliff, under)) = parts.split_first() else {
                return false;
            };
            Extent3d::hull([tri.o, tri.feet[0], tri.feet[1]]).is_some_and(|bx| {
                body.faces_meeting(bx).all(|f| {
                    let id = f.id();
                    match arc {
                        Some(w) if id == host => {
                            let skip = |g: scx_brep::Edge<'_>| w.holds(g, tri.tol);
                            tri.edges_off_but(f, bx, &skip)
                                && under.iter().all(|b| b.covered_by_but(f, bx, &skip))
                        }
                        Some(w) if id == w.face => {
                            tri.edges_off_but(f, bx, &|g: scx_brep::Edge<'_>| w.holds(g, tri.tol))
                        }
                        // another face with an edge on the wall's circle (the cap's end face
                        // beyond the vertex): that edge is off both parts
                        Some(w) => {
                            let skip = |g: scx_brep::Edge<'_>| w.holds(g, tri.tol);
                            parts.iter().all(|t| {
                                clear_one(f, t, true, bx) || t.clear_of_face_but(f, bx, &skip)
                            })
                        }
                        None => {
                            clear_one(f, cliff, true, bx)
                                && under.iter().all(|b| {
                                    (id == host && b.covered_by(f, bx)) || clear_one(f, b, true, bx)
                                })
                        }
                    }
                })
            })
        }
        // a chained spoke's cap is built only across a step's wall (row PF4356)
        None => !chained && clear(body, &tri, cap.on.is_some()),
    })
}

/// Where the cap on an end face's plane `cap` has a split spoke whose next edge's other face
/// is a step face, a plane face flush with the cap, whose other edge at the vertex (its wall)
/// is a line in the cap's plane across the open triangle `tri` and on past the side between
/// the feet (row `PF3985`), or an arc so placed ([`arc_wall`], row `PF4315`): the step face,
/// the triangle's parts either side of the wall (the part on the other spoke's side first,
/// cut at the wall's crossing of the side between the feet, then the step's), and the wall
/// where it is an arc. `None` for any other cap.
///
/// Where the other spoke is chained ([`SpokeKind::Chain`], row `PF4356`, [`on_step`]), the
/// wall is the step face's arc at the short edge's far vertex, which starts on that spoke:
/// the cliff's part is the triangle from there to the crossing and the other foot, the
/// step's the two triangles from the vertex below the wall's chord.
///
/// That is the pin's `finish_nx1_end` for a cliff and a side of the round's convexity
/// ([`cliff_and_same`]): the cap is the cliff's end face extended, and the rail on the other
/// support runs on to that plane (`OnExtendEdge`), where the end face on that side, the step
/// face, lies in the same plane beneath the wall. The round's section then crosses the wall:
/// the cap is the part between the wall and the cliff, built into the end face, and the step
/// face is cut back by the section (the insertion's `step_wall`, the pin's
/// `split_smooth_end_at_step_face`). The two parts are proved as one cap each is: no face
/// meets the open part on the cliff's side, and none but the step face, which covers it,
/// meets the open part on the step's side, so the section bounds what the round takes there.
fn step(
    body: &Brep,
    cap: &Cap,
    tri: &Triangle,
) -> Option<(FaceId, Vec<Triangle>, Option<ArcWall>)> {
    cap.on?;
    let tol = tri.tol;
    let v = cap.vertex;
    // the other spoke's short edge and its far vertex, where it is chained (row PF4356): the
    // step face's wall is at that vertex, its start on the spoke
    let chain = cap.spokes.iter().find_map(|s| match s.kind {
        SpokeKind::Chain { far, .. } => Some((s.next, far)),
        _ => None,
    });
    let [f0, f1] = [tri.flat(tri.feet[0]), tri.flat(tri.feet[1])];
    let mut found = None;
    for (k, s) in cap.spokes.iter().enumerate() {
        if s.kind != SpokeKind::Split {
            continue;
        }
        let Some(host) = body
            .edge(s.next)
            .and_then(|g| g.fins().map(|f| f.face).find(|&f| f != s.face))
        else {
            continue;
        };
        if Some(host) == cap.on || !corner::flush_with(body, host, tri.n) {
            continue;
        }
        let face = body.face(host)?;
        let at = chain.map_or(v, |(_, far)| far);
        let mut walls = face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(scx_brep::Use::edge)
            .filter(|g| g.id() != s.next && g.id() != cap.edge)
            .filter(|g| chain.is_none_or(|(short, _)| g.id() != short))
            .filter(|g| g.start().id() == at || g.end().id() == at);
        let (Some(wall), None) = (walls.next(), walls.next()) else {
            return None;
        };
        let from = body.vertex(at)?.point();
        let part = |o: Point3, feet| Triangle { o, feet, ..*tri };
        let [a, b] = tri.feet;
        let (mine, other) = if k == 0 { (a, b) } else { (b, a) };
        // the parts either side of the wall from `from` to its crossing `x`: the cliff's,
        // then the step's (two where the wall starts on the other spoke, row PF4356)
        let parts = |x: Point3| {
            if chain.is_some() {
                vec![
                    part(from, [other, x]),
                    part(tri.o, [x, mine]),
                    part(tri.o, [from, x]),
                ]
            } else {
                vec![part(tri.o, [other, x]), part(tri.o, [x, mine])]
            }
        };
        // an arc for a wall (row PF4315): the pin's `find_step_wall_crossing` takes the
        // wall's curve whatever its kind
        if !is_line(wall, tol) {
            let (x, arc) = arc_wall(body, tri, (at, from), wall, host, k)?;
            if found.is_some() {
                return None;
            }
            let x = tri.o + tri.u * x[0] + tri.w * x[1];
            found = Some((host, parts(x), Some(arc)));
            continue;
        }
        // a line wall from the vertex only
        if chain.is_some() {
            return None;
        }
        let far = if wall.start().id() == v {
            wall.end().point()
        } else {
            wall.start().point()
        };
        if (far - tri.o).dot(tri.n).abs() > tol {
            return None;
        }
        // the wall's line `t d` meets the side between the feet at `f0 + s (f1 - f0)`,
        // strictly between them, and the wall reaches it
        let d = tri.flat(far);
        let g = [f1[0] - f0[0], f1[1] - f0[1]];
        let det = d[0] * -g[1] + g[0] * d[1];
        if !(det.abs() > 0.0) {
            return None;
        }
        let t = (f0[0] * -g[1] + g[0] * f0[1]) / det;
        let at = (d[0] * f0[1] - d[1] * f0[0]) / det;
        let x = [d[0] * t, d[1] * t];
        let side = fmath::hypot(g[0], g[1]);
        if !(t > 0.0
            && at * side > tol
            && (1.0 - at) * side > tol
            && t <= 1.0 + tol / fmath::hypot(x[0], x[1]))
        {
            return None;
        }
        if found.is_some() {
            return None;
        }
        let x = tri.o + tri.u * x[0] + tri.w * x[1];
        found = Some((host, parts(x), None));
    }
    found
}

/// A step face's wall that is an arc ([`arc_wall`], row `PF4315`): the edge, its other face,
/// and its circle's centre, axis and radius.
#[derive(Debug, Clone, Copy)]
struct ArcWall {
    wall: EdgeId,
    face: FaceId,
    centre: Point3,
    axis: Vec3,
    radius: f64,
}

impl ArcWall {
    /// Whether edge `g` is the wall or an arc of the wall's circle: [`arc_wall`] proved that
    /// circle meets the triangle in the wall's piece from the vertex to the crossing only.
    fn holds(&self, g: scx_brep::Edge<'_>, tol: f64) -> bool {
        g.id() == self.wall
            || matches!(
                g.shape(),
                EdgeShape::Curve { curve: scx_curve::Curve::Circle(c), .. }
                    if Vec3::from(c.frame().z()).cross(self.axis).length() <= ALONG
                        && (c.frame().origin() - self.centre).length() <= tol
                        && (c.radius().mm() - self.radius).abs() <= tol
            )
    }
}

/// Where the wall of step face `host` at `end` (the vertex, or a chained spoke's far vertex,
/// at `from`, row `PF4356`) is an arc in the triangle's plane whose other face is a cylinder about
/// the arc's axis, of its radius (so that face meets the plane in the arc's circle only), and
/// the circle crosses the triangle's side between the feet once, strictly between them, and
/// its other sides only at `from`: the crossing in the plane's axes, and the wall (row
/// `PF4315`). The arc's piece from `from` to the crossing is under a quarter turn and bulges
/// toward the other spoke's foot (spoke `k` is the step's), so it lies in the part on the
/// cliff's side, the lens between it and its chord the step face's. `None` otherwise.
fn arc_wall(
    body: &Brep,
    tri: &Triangle,
    (end, from): (VertexId, Point3),
    wall: scx_brep::Edge<'_>,
    host: FaceId,
    k: usize,
) -> Option<([f64; 2], ArcWall)> {
    let tol = tri.tol;
    let EdgeShape::Curve {
        curve: scx_curve::Curve::Circle(c),
        interval,
    } = wall.shape()
    else {
        return None;
    };
    let fr = c.frame();
    let z = Vec3::from(fr.z());
    if tri.n.cross(z).length() > ALONG || (fr.origin() - tri.o).dot(tri.n).abs() > tol {
        return None;
    }
    let face = wall.fins().map(|f| f.face).find(|&f| f != host)?;
    let Surface::Cylinder(cy) = body.face(face)?.surface() else {
        return None;
    };
    let axis = Vec3::from(cy.frame().z());
    let r = c.radius().mm();
    if axis.cross(z).length() > ALONG
        || (fr.origin() - cy.frame().origin()).cross(axis).length() > tol
        || (cy.radius().mm() - r).abs() > tol
    {
        return None;
    }
    let cc = tri.flat(fr.origin());
    // the circle's crossings of the segment from `p` to `q`, as fractions along it
    let roots = |p: [f64; 2], q: [f64; 2]| -> Option<Vec<f64>> {
        let g = [q[0] - p[0], q[1] - p[1]];
        let h = [p[0] - cc[0], p[1] - cc[1]];
        let a = g[0] * g[0] + g[1] * g[1];
        let b = 2.0 * (h[0] * g[0] + h[1] * g[1]);
        let c0 = h[0] * h[0] + h[1] * h[1] - r * r;
        let disc = b * b - 4.0 * a * c0;
        if !(a > 0.0) || disc.is_nan() {
            return None;
        }
        if disc < 0.0 {
            return Some(Vec::new());
        }
        let sq = disc.sqrt();
        let len = a.sqrt();
        Some(
            [(-b - sq) / (2.0 * a), (-b + sq) / (2.0 * a)]
                .into_iter()
                .filter(|s| *s * len >= -tol && (*s - 1.0) * len <= tol)
                .collect(),
        )
    };
    let o = [0.0, 0.0];
    let start = tri.flat(from);
    let [f0, f1] = [tri.flat(tri.feet[0]), tri.flat(tri.feet[1])];
    // the sides from the vertex: the circle passes through them at the wall's start only
    for f in [f0, f1] {
        let near = |s: &f64| fmath::hypot(s * f[0] - start[0], s * f[1] - start[1]) <= tol;
        if !roots(o, f)?.iter().all(near) {
            return None;
        }
    }
    let side = fmath::hypot(f1[0] - f0[0], f1[1] - f0[1]);
    let [at] = roots(f0, f1)?[..] else {
        return None;
    };
    if !(at * side > tol && (1.0 - at) * side > tol) {
        return None;
    }
    let x = [f0[0] + at * (f1[0] - f0[0]), f0[1] + at * (f1[1] - f0[1])];
    let x3 = tri.o + tri.u * x[0] + tri.w * x[1];
    let scx_num::invert::Inversion::Inside(foot) = c.invert(x3, Some(interval)) else {
        return None;
    };
    if !(foot.distance <= tol) {
        return None;
    }
    let t_v = if wall.start().id() == end {
        interval.min()
    } else {
        interval.max()
    };
    if !((foot.at - t_v).abs() < core::f64::consts::FRAC_PI_2) {
        return None;
    }
    let mid = tri.flat(c.point(0.5 * (foot.at + t_v)));
    let other = if k == 0 { f1 } else { f0 };
    let (bulge, toward) = (side_of(start, x, mid), side_of(start, x, other));
    if !(bulge * toward > 0.0) {
        return None;
    }
    Some((
        x,
        ArcWall {
            wall: wall.id(),
            face,
            centre: fr.origin(),
            axis: z,
            radius: r,
        },
    ))
}

/// Whether face `f`, whose box meets `bx`, is proved clear of `tri` ([`clear`]'s test).
fn clear_one(f: scx_brep::Face<'_>, tri: &Triangle, bounded: bool, bx: Extent3d) -> bool {
    tri.clear_of(f.surface(), f.uv_box())
        || (bounded && tri.clear_of_face(f, bx))
        || tri.clear_over_cells(f)
}

/// Whether every face whose box meets `tri`'s box is proved clear of it: its surface, or
/// where `bounded` (a cap on an end face's plane, row `PF922`) the face within its edges too,
/// or else the face over cells of its uv box ([`Triangle::clear_over_cells`], row `PF1291`).
/// The end face not taken stands across the cap there, beyond the vertex, so its plane
/// crosses the triangle while the face does not.
fn clear(body: &Brep, tri: &Triangle, bounded: bool) -> bool {
    Extent3d::hull([tri.o, tri.feet[0], tri.feet[1]]).is_some_and(|bx| {
        body.faces_meeting(bx)
            .all(|f| clear_one(f, tri, bounded, bx))
    })
}

/// The cap's triangle, once each spoke that is no edge is clear of its support's other
/// edges.
fn triangle(body: &Brep, e: EdgeId, cap: &Cap) -> Option<Triangle> {
    let tol = body.resolution().approx().mm();
    // a spoke that is no edge runs across its support from the vertex to the foot: no other
    // edge of that face may come near it (row BL38a)
    for s in cap.spokes.iter().filter(|s| s.kind == SpokeKind::Lean) {
        let seg = Extent3d::hull([cap.point, s.foot])?.expanded(tol)?;
        let face = body.face(s.face)?;
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            let g = u.edge();
            if g.id() == e || g.id() == s.next {
                continue;
            }
            if g.bounding_box().is_none_or(|b| b.intersect(seg).is_some())
                && !(cap.on.is_some() && beside(face.surface(), [cap.point, s.foot], g, tol))
            {
                return None;
            }
        }
    }
    let Surface::Plane(p) = &cap.plane else {
        return None;
    };
    let frame = p.frame();
    Some(Triangle {
        o: cap.point,
        n: Vec3::from(frame.z()),
        u: Vec3::from(frame.x()),
        w: Vec3::from(frame.y()),
        feet: cap.spokes.map(|s| s.foot),
        tol,
    })
}

/// Whether line edge `g` of the plane `s` stays farther than `tol` from the segment `seg` in
/// it: one of the two lies wholly on one side of the other's line.
fn beside(s: &Surface, seg: [Point3; 2], g: scx_brep::Edge<'_>, tol: f64) -> bool {
    let (Surface::Plane(p), true) = (s, is_line(g, tol)) else {
        return false;
    };
    let n = Vec3::from(p.frame().z());
    let other = [g.start().point(), g.end().point()];
    let off = |[a, b]: [Point3; 2], q: [Point3; 2]| {
        n.cross(b - a).normalized().is_some_and(|m| {
            let d = q.map(|x| (x - a).dot(m.as_vec()));
            d.iter().all(|&x| x > tol) || d.iter().all(|&x| x < -tol)
        })
    };
    off(seg, other) || off(other, seg)
}

/// Whether `g` is a line edge, or a NURBS one proved within `tol` of a line
/// ([`crate::flat::line_of`]).
fn is_line(g: scx_brep::Edge<'_>, tol: f64) -> bool {
    matches!(
        g.shape(),
        EdgeShape::Curve { curve, interval }
            if crate::flat::line_of(curve, *interval, tol).is_some()
    )
}

/// The two free caps where the two rounds of a crowded turn at `v` end apart (row `BL38b`,
/// research 80 "`BL38b` as built"), in the corner's blended order; `None` where the corner
/// is no such turn.
///
/// The pin's separate ends: two concave rounds meet at a vertex where an opening in their
/// shared floor starts, so neither runs on into the other. Each round ends on its own free
/// cap, the plane square to its edge through the vertex, and the two caps meet on the one
/// edge both rounds' other supports share at the vertex (the post's upright), split at the
/// feet both rails put there. It holds where:
///
/// - each round's cap has its spokes along edges ([`SpokeKind::Split`], or
///   [`SpokeKind::Whole`] where the foot is the edge's far vertex, row `BL38c`), found
///   beside the round's edge in each support's loop ([`corner::Next::InLoop`]): the floor
///   passes through the vertex twice, once per round;
/// - the two caps share exactly one spoke edge, at one foot;
/// - each cap is the body's boundary, proved as a single free cap is ([`proved`]);
/// - each cap's open triangle lies strictly beyond the other cap's plane, on the side away
///   from the other round. A round's region is the sweep of its section along its line edge
///   up to its cap, so it lies on its own side of its cap's plane; the two caps' triangles
///   and the two rounds' regions are then apart, meeting on the shared spoke only.
///
/// Each round's sweep must be proved clear of every other face ([`Sweep::Clear`], the
/// pin's corridor): the caps alone do not see a face the round passes wholly over. A sweep
/// a face reaches, or one not proved either way, refuses it, as the pin's unproven
/// corridor is not a separated end.
///
/// Each cap records the wall it is built into, where it has one ([`wall_across`], rows
/// `PF993` and `PF1018`).
pub(crate) fn two_caps(body: &Brep, plan: &Plan, v: VertexId) -> Option<[Cap; 2]> {
    let (edges, mut caps) = turn_caps(body, plan, v)?;
    if !(apart(body, plan, edges, &caps)
        && edges
            .iter()
            .zip(&caps)
            .all(|(&e, c)| sweep(body, e, c) == Sweep::Clear))
    {
        return None;
    }
    let later = usize::from(edges[1] > edges[0]);
    let walls = [0, 1].map(|i| wall_across(body, &caps, i, i == later));
    for (cap, wall) in caps.iter_mut().zip(walls) {
        cap.wall = wall;
    }
    Some(caps)
}

/// The free caps of the chamfers that end apart at `v` (rows `BL38b`, `PF5184`): the two of a
/// turn ([`two_caps`]), or at a meeting of three concave chords or chamfers at a saddle vertex
/// (three concave line edges between planes and three convex ones), each one's own, every two
/// apart as [`two_caps`]' are and each sweep clear; `None` otherwise. The three caps' corner is
/// then the mitre's ([`crate::saddle_mitre`]).
pub(crate) fn apart_caps(body: &Brep, plan: &Plan, v: VertexId) -> Option<Vec<Cap>> {
    let c = plan.corner(v)?;
    if c.kind() == CornerKind::Turn {
        return two_caps(body, plan, v).map(Vec::from);
    }
    let blended = c.blended();
    if !(matches!(
        c.kind(),
        CornerKind::Meet {
            bend: Some(Bend::Concave)
        }
    ) && blended.len() == 3
        && c.others().len() == 3
        && blended.iter().all(|&e| corner::plane_round(body, e)))
    {
        return None;
    }
    let caps: Vec<Cap> = blended
        .iter()
        .map(|&e| {
            corner::cap_by(
                body,
                plan,
                v,
                e,
                corner::Next::InLoop,
                corner::CapOn::Square,
            )
        })
        .collect::<Option<_>>()?;
    for (i, a) in caps.iter().enumerate() {
        for b in caps.iter().skip(i + 1) {
            if !apart(body, plan, [a.edge, b.edge], &[a.clone(), b.clone()]) {
                return None;
            }
        }
    }
    caps.iter()
        .all(|cap| sweep(body, cap.edge, cap) == Sweep::Clear)
        .then_some(caps)
}

/// The face the cap `caps[i]` of two rounds ending apart is built into (rows `PF993`,
/// `PF1018`): the face across its spoke the other cap does not share, where that spoke runs
/// along its edge and the face is a plane flush with the cap; for the earlier round's cap
/// (`later` false) only where that spoke is a split one. `None` otherwise: the cap stays a
/// face of its own.
///
/// The pin (`blend_corner::separate_ends`, `SeparateEndGroups::build`) blends the two edges
/// in two passes, the one earlier in the body's edge list first, each by the ordinary
/// single-edge end. The second round's end has one cliff, so its cap is closed on the
/// extended surface of the face across it (`finish_nx1_end`): its wall. Where the first
/// round's free spoke splits its edge, the pin builds that cap into its wall as well: the
/// triangular opening (`post_foot_blends_at_a_triangular_opening`) and the square one, each
/// read from its record, at every size short of the rim (2, 3, 4.2, 4.99): both caps in
/// their walls, the vertex between the walls gone. Where the spoke is the whole rim (5), the
/// first cap stays a face of its own (16/39/24). (The square opening as the pin's Booleans
/// leave it, not read back, keeps the first cap apart at 2 and 4.2 too: the same shape, the
/// other answer, research 88 "PF1018 as built".) scx builds both ends in one pass
/// ([`two_caps`]); the later round is the larger edge id, as the pin's edge list orders its
/// passes, whatever order the edges were asked in.
fn wall_across(body: &Brep, caps: &[Cap; 2], i: usize, later: bool) -> Option<FaceId> {
    let cap = caps.get(i)?;
    let other = caps.get(1 - i)?;
    let Surface::Plane(p) = &cap.plane else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let mut free = cap
        .spokes
        .iter()
        .filter(|s| !other.spokes.iter().any(|t| t.next == s.next));
    let s = free.next()?;
    if free.next().is_some() || !s.along() || !(later || s.kind == SpokeKind::Split) {
        return None;
    }
    let across = body
        .edge(s.next)?
        .fins()
        .map(|f| f.face)
        .find(|&f| f != s.face)?;
    corner::flush_with(body, across, n).then_some(across)
}

/// Where the two rounds of a crowded turn at `v` would end apart ([`two_caps`]) but for
/// their size (row `BL38c`): a spoke runs along its support's next edge toward its foot and
/// that edge ends short of it ([`SpokeKind::Short`]). The answer is the round whose spoke
/// limits and the largest scale `k < 1` of the asks that builds: at `k` every foot is drawn
/// toward the vertex by `k` (a plane-line round's rails lie at distances linear in its
/// radius, so its cap's triangle at scale `k` is the triangle scaled about the vertex), the
/// limiting spoke is the whole of its edge, and [`two_caps`]' proof holds of the scaled caps.
/// `None` where no spoke is short or the scaled caps are not proved apart.
pub(crate) fn two_caps_room(body: &Brep, plan: &Plan, v: VertexId) -> Option<(EdgeId, f64)> {
    let (edges, caps) = turn_caps(body, plan, v)?;
    let tol = body.resolution().approx().mm();
    let mut least: Option<(f64, EdgeId)> = None;
    for (e, cap) in edges.iter().zip(&caps) {
        for s in &cap.spokes {
            if let SpokeKind::Short { room } = s.kind {
                let k = room / (s.foot - cap.point).length();
                if !(k > 0.0 && k < 1.0) {
                    return None;
                }
                if least.is_none_or(|(x, _)| k < x) {
                    least = Some((k, *e));
                }
            }
        }
    }
    let (k, edge) = least?;
    // a spoke's edge that only splits a straight support (the line runs on past its far
    // vertex) is no bound on the room: the pin's `support_stops`
    for cap in &caps {
        for s in &cap.spokes {
            if matches!(s.kind, SpokeKind::Short { .. }) && runs_on(body, cap.vertex, s.next) {
                return None;
            }
        }
    }
    let scaled = |cap: &Cap| -> Cap {
        let mut c = cap.clone();
        for s in &mut c.spokes {
            let d = (s.foot - c.point).length();
            s.foot = c.point + (s.foot - c.point) * k;
            s.kind = match s.kind {
                SpokeKind::Short { room } if (room - k * d).abs() <= tol => SpokeKind::Whole,
                SpokeKind::Short { room } if room > k * d => SpokeKind::Split,
                SpokeKind::Whole => SpokeKind::Split,
                kind => kind,
            };
        }
        c
    };
    let caps = [scaled(&caps[0]), scaled(&caps[1])];
    (apart(body, plan, edges, &caps)
        && edges
            .iter()
            .zip(&caps)
            .all(|(&e, c)| sweep(body, e, c) == Sweep::Clear))
    .then_some((edge, k))
}

/// Whether the support edge `next` from `v` runs on past its far vertex, so that vertex
/// is no bound on the room (the pin's `support_stops`): another edge there is no line (the
/// pin proves only line continuations off), or is a line whose far end departs sideways
/// from `next`'s line by no more than twice the tolerance (the pin's zones at both ends).
/// `true` where `next` or its ends are missing.
fn runs_on(body: &Brep, v: VertexId, next: EdgeId) -> bool {
    let Some(g) = body.edge(next) else {
        return true;
    };
    let [s, t] = g.ends();
    let far = if s == v { t } else { s };
    let (Some(from), Some(at)) = (body.vertex(v), body.vertex(far)) else {
        return true;
    };
    let dir = at.point() - from.point();
    let tol = body.resolution().approx().mm();
    at.edges().filter(|o| o.id() != next).any(|o| {
        let line = matches!(
            o.shape(),
            EdgeShape::Curve {
                curve: scx_curve::Curve::Line(_),
                ..
            }
        );
        let [a, z] = o.ends();
        let q = if a == far { z } else { a };
        !line
            || body.vertex(q).is_none_or(|q| {
                (q.point() - at.point()).cross(dir).length() <= 2.0 * tol * dir.length()
            })
    })
}

/// What the box holding a round's sweep meets ([`sweep`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sweep {
    /// No face but the round's own reaches it: every other face is proved off it.
    Clear,
    /// A point of another face is proved inside it.
    Obstructed,
    /// Neither proved within the budget (a face touching its boundary, a region the
    /// enclosures cannot side), or the frame does not span.
    Unproven,
}

/// The uv cells one face is given in [`Frame::face`] before it is left unproven.
const CELLS: usize = 1024;

/// The affine frame of a round's sweep ([`sweep`]): the cap's vertex `o`, the edge `a` to
/// the far vertex and the cap's sides `u`, `w`, with the tolerance along each in frame
/// units.
struct Frame {
    o: Point3,
    a: Vec3,
    u: Vec3,
    w: Vec3,
    det: f64,
    eps: [f64; 3],
}

impl Frame {
    /// The coordinates of `q` in `(a, u, w)`, by Cramer's rule.
    fn coords(&self, q: Point3) -> [f64; 3] {
        let (a, u, w) = (self.a, self.u, self.w);
        let d = q - self.o;
        [
            d.dot(u.cross(w)) / self.det,
            a.dot(d.cross(w)) / self.det,
            a.dot(u.cross(d)) / self.det,
        ]
    }

    /// The extent in frame coordinates of the hull of `points`; `None` if not finite.
    fn extent(&self, points: impl IntoIterator<Item = Point3>) -> Option<[[f64; 2]; 3]> {
        let mut x = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
        for p in points {
            for (c, [l, h]) in self.coords(p).into_iter().zip(x.iter_mut()) {
                *l = l.min(c);
                *h = h.max(c);
            }
        }
        x.iter().flatten().all(|v| v.is_finite()).then_some(x)
    }

    /// Whether an extent may reach the box: open along the edge and closed across, or
    /// closed along and touching neither support plane only (the pin's span rules; a touch
    /// at `0` across is the support's own plane).
    fn crosses(&self, [[la, ha], [lu, hu], [lw, hw]]: [[f64; 2]; 3]) -> bool {
        let [ea, eu, ew] = self.eps;
        let closed = |l: f64, h: f64, e: f64| l <= 1.0 + e && h >= -e;
        let open = |l: f64, h: f64, e: f64| l < 1.0 - e && h > e;
        let from = |l: f64, h: f64, e: f64| l <= 1.0 + e && h > e;
        (open(la, ha, ea) && closed(lu, hu, eu) && closed(lw, hw, ew))
            || (closed(la, ha, ea) && from(lu, hu, eu) && from(lw, hw, ew))
    }

    /// Whether `q` lies inside the open box by more than the tolerance on every side.
    fn holds(&self, q: Point3) -> bool {
        self.coords(q)
            .into_iter()
            .zip(self.eps)
            .all(|(c, e)| c > e && c < 1.0 - e)
    }

    /// Whether face `f` reaches the box, decided over cells of its uv box: a cell the
    /// face's region is proved off ([`scx_brep::Face::side_of_cell`]), or whose certified
    /// surface box ([`Surface::box_over`], grown by `grow`) misses the box, holds none of
    /// it; a cell whose middle is proved inside the region and whose point lies inside the
    /// open box is a witness. Other cells are halved across their longer side, at most
    /// [`CELLS`] in all.
    fn face(&self, f: scx_brep::Face<'_>, grow: f64) -> Sweep {
        let Some(uv) = f.uv_box() else {
            return Sweep::Unproven;
        };
        let s = f.surface();
        let mut cells = vec![uv];
        let mut left = CELLS;
        while let Some(cell) = cells.pop() {
            if left == 0 {
                return Sweep::Unproven;
            }
            left -= 1;
            if f.side_of_cell(cell) == Some(scx_brep::UvSide::Outside) {
                continue;
            }
            let Some(over) = s.box_over(cell).and_then(|b| b.expanded(grow)) else {
                return Sweep::Unproven;
            };
            match self.extent(over.corners()) {
                Some(x) if !self.crosses(x) => continue,
                Some(_) => {}
                None => return Sweep::Unproven,
            }
            let m = cell.mid();
            if f.contains_uv(m) == Some(scx_brep::UvSide::Inside) && self.holds(s.point(m)) {
                return Sweep::Obstructed;
            }
            match halves(cell) {
                Some(two) => cells.extend(two),
                None => return Sweep::Unproven,
            }
        }
        Sweep::Clear
    }
}

/// `cell` halved across its longer side; `None` where the middle is not strictly inside
/// (the cell no wider than the rounding allows).
fn halves(cell: Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, hi) = (cell.min(), cell.max());
    let two = if hi.x - lo.x >= hi.y - lo.y {
        let c = lo.x.midpoint(hi.x);
        (lo.x < c && c < hi.x).then(|| {
            [
                Extent2d::from_bounds(lo.x, lo.y, c, hi.y),
                Extent2d::from_bounds(c, lo.y, hi.x, hi.y),
            ]
        })
    } else {
        let c = lo.y.midpoint(hi.y);
        (lo.y < c && c < hi.y).then(|| {
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, c),
                Extent2d::from_bounds(lo.x, c, hi.x, hi.y),
            ]
        })
    };
    match two {
        Some([Some(p), Some(q)]) => Some([p, q]),
        _ => None,
    }
}

/// What reaches the box that holds the round of `e` swept along its line edge to its far
/// vertex (rows `PT36`, `PT36b`, the pin's separate-ends corridor). In the affine frame of
/// the cap's triangle ([`Frame`]), `t` along the edge over `[0, 1]` and the triangle's two
/// sides over `[0, 1]` each, every other face must miss the open box, or touch it only on
/// the support planes (`0` across either side) or the two ends ([`Frame::crosses`]); a
/// face lying in an end's plane through that end's vertex is the face the round ends on
/// (the pin's far cap and near caps).
///
/// A face whose box, or (a planar polygon of lines) whose vertices' extent, misses it is
/// clear at once; any other face, plane or curved, is decided over uv cells
/// ([`Frame::face`]): proved off it, or proved inside by a witness point. The pin proves
/// a curved face only off it (its certified box disjoint from both arms) and leaves the
/// rest unproven; here a curved face across the sweep is [`Sweep::Obstructed`] as a planar
/// one is.
fn sweep(body: &Brep, e: EdgeId, cap: &Cap) -> Sweep {
    let Some(g) = body.edge(e) else {
        return Sweep::Unproven;
    };
    let [s, t] = g.ends();
    let far = if s == cap.vertex { t } else { s };
    let Some(far) = body.vertex(far).filter(|_| s != t) else {
        return Sweep::Unproven;
    };
    let o = cap.point;
    let a = far.point() - o;
    let [u, w] = cap.spokes.map(|s| s.foot - o);
    let det = a.dot(u.cross(w));
    if !(det.abs() > 0.0 && det.is_finite()) {
        return Sweep::Unproven;
    }
    let tol = body.resolution().approx().mm();
    let frame = Frame {
        o,
        a,
        u,
        w,
        det,
        eps: [a, u, w].map(|x| tol / x.length()),
    };
    let ea = frame.eps[0];
    let corners = [o, far.point()].into_iter().flat_map(|p| [p, p + u, p + w]);
    let Some(bx) = Extent3d::hull(corners) else {
        return Sweep::Unproven;
    };
    let supports: Vec<FaceId> = g.fins().map(|f| f.face).collect();
    let mut seen = Sweep::Clear;
    for f in body.faces_meeting(bx) {
        if supports.contains(&f.id()) {
            continue;
        }
        match f.bounding_box().and_then(|b| frame.extent(b.corners())) {
            Some(x) if !frame.crosses(x) => continue,
            Some(_) => {}
            None => {
                seen = Sweep::Unproven;
                continue;
            }
        }
        let lines = f.loops().flat_map(scx_brep::Loop::uses).all(|us| {
            matches!(
                us.edge().shape(),
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Line(_),
                    ..
                }
            )
        });
        if lines && matches!(f.surface(), Surface::Plane(_)) {
            let vertices = f
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(|us| us.start().point());
            let Some(x) = frame.extent(vertices) else {
                seen = Sweep::Unproven;
                continue;
            };
            if !frame.crosses(x) {
                continue;
            }
            let [la, ha] = x[0];
            // an end face of the sweep: at the far vertex or the cap's, in that end's plane
            let at_end = |end: f64, v: VertexId| {
                (la - end).abs() <= ea
                    && (ha - end).abs() <= ea
                    && f.loops()
                        .flat_map(scx_brep::Loop::uses)
                        .any(|us| us.start().id() == v)
            };
            if at_end(1.0, far.id()) || at_end(0.0, cap.vertex) {
                continue;
            }
        }
        let grow = tol + f.accuracy().map_or(0.0, |x| x.length().mm());
        match frame.face(f, grow) {
            Sweep::Clear => {}
            Sweep::Obstructed => return Sweep::Obstructed,
            Sweep::Unproven => seen = Sweep::Unproven,
        }
    }
    seen
}

/// The two rounds of a crowded turn at `v` of plane-line rounds and their caps, each
/// spoke beside the round's edge in its support's loop; `None` where the corner is no such
/// turn.
fn turn_caps(body: &Brep, plan: &Plan, v: VertexId) -> Option<([EdgeId; 2], [Cap; 2])> {
    let c = plan.corner(v)?;
    // a turn with one other edge closes on its mitre (row BL15)
    if c.kind() != CornerKind::Turn || c.others().len() < 2 {
        return None;
    }
    let &[a, b] = c.blended() else { return None };
    if !(corner::plane_round(body, a) && corner::plane_round(body, b)) {
        return None;
    }
    let caps = [a, b].map(|e| {
        corner::cap_by(
            body,
            plan,
            v,
            e,
            corner::Next::InLoop,
            corner::CapOn::Square,
        )
    });
    let [Some(ca), Some(cb)] = caps else {
        return None;
    };
    Some(([a, b], [ca, cb]))
}

/// Whether the caps of the rounds `edges` end them apart ([`two_caps`]' conditions): every
/// spoke along its edge, one shared spoke at one foot, each triangle beyond the other's
/// plane, and each proved clear of the body.
fn apart(body: &Brep, plan: &Plan, [a, b]: [EdgeId; 2], [ca, cb]: &[Cap; 2]) -> bool {
    let tol = body.resolution().approx().mm();
    if !ca.spokes.iter().chain(&cb.spokes).all(Spoke::along) {
        return false;
    }
    let shared: Vec<(&Spoke, &Spoke)> = ca
        .spokes
        .iter()
        .flat_map(|x| cb.spokes.iter().map(move |y| (x, y)))
        .filter(|(x, y)| x.next == y.next)
        .collect();
    let [(x, y)] = shared.as_slice() else {
        return false;
    };
    if (x.foot - y.foot).length() > tol {
        return false;
    }
    let tris = [(a, ca), (b, cb)].map(|(e, cap)| triangle(body, e, cap));
    let [Some(ta), Some(tb)] = tris else {
        return false;
    };
    // each triangle beyond the other cap's plane: the cap's normal points out of its round's
    // side for a concave round, into it for a convex one
    let away = |e: EdgeId| match plan_bend(plan, e) {
        Some(Bend::Concave) => Some(1.0),
        Some(Bend::Convex) => Some(-1.0),
        None => None,
    };
    let (Some(out_a), Some(out_b)) = (away(a), away(b)) else {
        return false;
    };
    if !(ta.beyond(&tb, out_b) && tb.beyond(&ta, out_a)) {
        return false;
    }
    clear(body, &ta, false) && clear(body, &tb, false)
}

/// The bend of `e`'s chain in `plan`.
fn plan_bend(plan: &Plan, e: EdgeId) -> Option<Bend> {
    plan.chains()
        .iter()
        .find(|c| c.chain().links().iter().any(|l| l.edge() == e))
        .map(crate::Planned::bend)
}

/// The cap's triangle: the vertex `o`, the plane's unit normal `n` and in-plane axes `u`,
/// `w`, the two feet, and the tolerance.
#[derive(Debug, Clone, Copy)]
struct Triangle {
    o: Point3,
    n: Vec3,
    u: Vec3,
    w: Vec3,
    feet: [Point3; 2],
    tol: f64,
}

impl Triangle {
    /// `q` in the plane's axes about the vertex.
    fn flat(&self, q: Point3) -> [f64; 2] {
        let d = q - self.o;
        [d.dot(self.u), d.dot(self.w)]
    }

    /// The triangle's corners in the plane's axes.
    fn corners(&self) -> [[f64; 2]; 3] {
        [[0.0, 0.0], self.flat(self.feet[0]), self.flat(self.feet[1])]
    }

    /// Whether the surface (over `uv`, the face's box in its parameters) misses the open
    /// triangle, as proved in closed form; `false` where it is not proved.
    fn clear_of(&self, s: &Surface, uv: Option<Extent2d>) -> bool {
        let tol = self.tol;
        match s {
            Surface::Plane(p) => {
                let m = Vec3::from(p.frame().z());
                let dir = self.n.cross(m);
                let len2 = dir.dot(dir);
                if len2 <= ALONG * ALONG {
                    // parallel: clear off the plane; on it, where the face's uv box lies
                    // across a line from the triangle (row BL38a)
                    if (p.frame().origin() - self.o).dot(self.n).abs() > tol {
                        return true;
                    }
                    let Some(b) = uv else { return false };
                    let corners = [
                        (b.x_min(), b.y_min()),
                        (b.x_max(), b.y_min()),
                        (b.x_max(), b.y_max()),
                        (b.x_min(), b.y_max()),
                    ]
                    .map(|(x, y)| self.flat(p.point(Point2::new(x, y))));
                    return self.apart(&corners);
                }
                // a point of both planes: `n.y = 0`, `m.y = b` about the vertex
                let b = (p.frame().origin() - self.o).dot(m);
                let x0 = dir.cross(self.n) * (b / len2);
                self.line_clear(self.flat(self.o + x0), [dir.dot(self.u), dir.dot(self.w)])
            }
            Surface::Cylinder(c) => {
                let a = Vec3::from(c.frame().z());
                if a.dot(self.n).abs() >= 1.0 - ALONG {
                    return self.arc_clear(c, uv);
                }
                if a.dot(self.n).abs() > ALONG {
                    return false;
                }
                let rho = c.radius().mm();
                let d = (c.frame().origin() - self.o).dot(self.n);
                if d.abs() > rho + tol {
                    return true;
                }
                let foot = c.frame().origin() - self.n * d;
                let h = (rho * rho - d * d).max(0.0).sqrt();
                let Some(side) = a.cross(self.n).normalized() else {
                    return false;
                };
                let side = Vec3::from(side);
                let dir = [a.dot(self.u), a.dot(self.w)];
                [h, -h]
                    .iter()
                    .all(|&k| self.line_clear(self.flat(foot + side * k), dir))
            }
            Surface::Sphere(sp) => {
                let rho = sp.radius().mm();
                let d = (sp.frame().origin() - self.o).dot(self.n);
                if d.abs() > rho + tol {
                    return true;
                }
                if d.abs() < rho - tol {
                    return false;
                }
                !self.holds(self.flat(sp.frame().origin() - self.n * d))
            }
            Surface::Nurbs(ns) => {
                let (Some(uv), dom) = (uv, ns.domain()) else {
                    return false;
                };
                let slack = 1e-9 * (1.0 + dom.x_max().abs().max(dom.y_max().abs()));
                let within = uv.x_min() >= dom.x_min() - slack
                    && uv.x_max() <= dom.x_max() + slack
                    && uv.y_min() >= dom.y_min() - slack
                    && uv.y_max() <= dom.y_max() + slack;
                let positive = ns
                    .weights()
                    .is_none_or(|w| w.points().iter().all(|&x| x > 0.0));
                if !(within && positive) {
                    return false;
                }
                let pts: Vec<Point3> = ns
                    .points()
                    .points()
                    .iter()
                    .map(|q| Point3::new(q[0], q[1], q[2]))
                    .collect();
                let side: Vec<f64> = pts.iter().map(|&q| (q - self.o).dot(self.n)).collect();
                let one_side = side.iter().all(|&x| x >= -tol) || side.iter().all(|&x| x <= tol);
                if !one_side {
                    return false;
                }
                let on: Vec<[f64; 2]> = pts
                    .iter()
                    .zip(&side)
                    .filter(|(_, x)| x.abs() <= tol)
                    .map(|(&q, _)| self.flat(q))
                    .collect();
                self.apart(&on)
            }
            Surface::Cone(k) => self.apex_clear(k, uv),
            _ => false,
        }
    }

    /// Whether a cone whose apex is the triangle's vertex misses the open triangle (row
    /// PF3160: an earlier chamfer's cone ending at the vertex). A plane through a cone's apex
    /// meets the cone in that point and in none, one or two of its rulings, each a half-line
    /// from the apex on the face's nappe, and such a half-line misses the open triangle where
    /// it leaves the vertex outside the triangle's corner ([`Self::apart`] of a segment of it
    /// reaching past the triangle). `false` for a cone whose apex is elsewhere.
    fn apex_clear(&self, k: &scx_surface::Cone, uv: Option<Extent2d>) -> bool {
        let apex = k.pole().point;
        let Some(uv) = uv else { return false };
        if (apex - self.o).length() > self.tol {
            return false;
        }
        // the nappe's axis, from the apex toward the face
        let z = Vec3::from(k.frame().z());
        let z = if (k.point(uv.mid()) - apex).dot(z) < 0.0 {
            -z
        } else {
            z
        };
        let Some(along) = (z - self.n * z.dot(self.n)).normalized() else {
            // the plane square to the axis meets the cone at the apex only
            return true;
        };
        let along = along.as_vec();
        let c = fmath::cos(k.half_angle().abs()) / (z - self.n * z.dot(self.n)).length();
        if c > 1.0 + ALONG {
            return true;
        }
        let across = self.n.cross(along) * (1.0 - c * c).max(0.0).sqrt();
        let reach = 2.0
            * self
                .feet
                .iter()
                .fold(0.0_f64, |m, &q| m.max((q - self.o).length()));
        [along * c + across, along * c - across]
            .iter()
            .all(|&d| self.apart(&[[0.0, 0.0], self.flat(self.o + d * reach)]))
    }

    /// Whether face `f` misses the open triangle, decided over cells of its uv box (row
    /// `PF1291`): a cell the face's region is proved off ([`scx_brep::Face::side_of_cell`]),
    /// or whose certified surface box ([`Surface::box_over`], grown by the face's recorded
    /// accuracy) lies wholly on one side of the plane or casts on it a shadow (the hull of
    /// its corners in the plane) [`Self::apart`] from the triangle, holds none of it. A cell
    /// proved wholly in the face, its shadow [`Self::holds`] inside the triangle, with surface
    /// points (its uv corners) farther than the tolerance on both sides of the plane, is a
    /// witness: the face is connected over it and crosses the plane inside, so it is not
    /// clear. Other cells are halved across their longer side, at most [`CELLS`] in all
    /// (the pin's adaptive subdivision by an enclosure, as [`Frame::face`]; no retry).
    ///
    /// A face touching the plane along a line near the triangle (a support's spoke) is left
    /// unproved by its cells: the closed forms of [`Self::clear_of`] take those.
    fn clear_over_cells(&self, f: scx_brep::Face<'_>) -> bool {
        let Some(uv) = f.uv_box() else {
            return false;
        };
        let s = f.surface();
        let grow = f.accuracy().map_or(0.0, |x| x.length().mm());
        let mut cells = vec![uv];
        let mut left = CELLS;
        while let Some(cell) = cells.pop() {
            if left == 0 {
                return false;
            }
            left -= 1;
            let side = f.side_of_cell(cell);
            if side == Some(scx_brep::UvSide::Outside) {
                continue;
            }
            let Some(over) = s.box_over(cell).and_then(|b| b.expanded(grow)) else {
                return false;
            };
            let corners = over.corners();
            let off = corners.map(|q| (q - self.o).dot(self.n));
            if off.iter().all(|&d| d > 0.0) || off.iter().all(|&d| d < 0.0) {
                continue;
            }
            let shadow = corners.map(|q| self.flat(q));
            if self.apart(&shadow) {
                continue;
            }
            if side == Some(scx_brep::UvSide::Inside) && shadow.iter().all(|&q| self.holds(q)) {
                let (lo, hi) = (cell.min(), cell.max());
                let at = [(lo.x, lo.y), (hi.x, lo.y), (hi.x, hi.y), (lo.x, hi.y)]
                    .map(|(x, y)| (s.point(Point2::new(x, y)) - self.o).dot(self.n));
                if at.iter().any(|&d| d > self.tol) && at.iter().any(|&d| d < -self.tol) {
                    return false;
                }
            }
            match halves(cell) {
                Some(two) => cells.extend(two),
                None => return false,
            }
        }
        true
    }

    /// Whether the plane face `f` misses the open triangle, in the box `bx`, by its edges
    /// (row `PF922`): none of them meets the open triangle, so the part of the face's plane
    /// in it lies wholly in the face or wholly off it, and a point of that part is off it.
    fn clear_of_face(&self, f: scx_brep::Face<'_>, bx: Extent3d) -> bool {
        self.clear_of_face_but(f, bx, &|_| false)
    }

    /// [`Self::clear_of_face`], the edges `skip` takes aside: an arc wall's circle, which
    /// meets the open triangle nowhere ([`arc_wall`], row `PF4315`).
    fn clear_of_face_but(
        &self,
        f: scx_brep::Face<'_>,
        bx: Extent3d,
        skip: &dyn Fn(scx_brep::Edge<'_>) -> bool,
    ) -> bool {
        if !self.edges_off_but(f, bx, skip) {
            return false;
        }
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let m = Vec3::from(p.frame().z());
        let dir = self.n.cross(m);
        let len2 = dir.dot(dir);
        let inside = if len2 <= ALONG * ALONG {
            Some(self.centre())
        } else {
            let b = (p.frame().origin() - self.o).dot(m);
            let x0 = dir.cross(self.n) * (b / len2);
            self.middle_of(self.flat(self.o + x0), [dir.dot(self.u), dir.dot(self.w)])
        };
        inside.is_some_and(|at| self.side_at(f, at) == Some(scx_brep::UvSide::Outside))
    }

    /// Whether the plane face `f`, flush with the triangle's plane, covers the whole open
    /// triangle (row `PF3985`, a step face [`step_split`] cuts back): none of its edges meets
    /// the open triangle, so the triangle lies wholly in the face or wholly off it, and its
    /// centre is in it.
    fn covered_by(&self, f: scx_brep::Face<'_>, bx: Extent3d) -> bool {
        self.covered_by_but(f, bx, &|_| false)
    }

    /// [`Self::covered_by`], the edges `skip` takes aside: an arc wall's circle, which meets
    /// the open triangle nowhere ([`arc_wall`], row `PF4315`).
    fn covered_by_but(
        &self,
        f: scx_brep::Face<'_>,
        bx: Extent3d,
        skip: &dyn Fn(scx_brep::Edge<'_>) -> bool,
    ) -> bool {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let m = Vec3::from(p.frame().z());
        self.n.cross(m).length() <= ALONG
            && (p.frame().origin() - self.o).dot(self.n).abs() <= self.tol
            && self.edges_off_but(f, bx, skip)
            && self.side_at(f, self.centre()) == Some(scx_brep::UvSide::Inside)
    }

    /// The triangle's centre, in the plane's axes.
    fn centre(&self) -> [f64; 2] {
        let [_, f0, f1] = self.corners();
        [(f0[0] + f1[0]) / 3.0, (f0[1] + f1[1]) / 3.0]
    }

    /// Where the point `at` of the triangle's plane (in its axes) lies against the plane face
    /// `f`; `None` where `f` is no plane or it is not decided.
    fn side_at(&self, f: scx_brep::Face<'_>, [x, y]: [f64; 2]) -> Option<scx_brep::UvSide> {
        let Surface::Plane(p) = f.surface() else {
            return None;
        };
        let q = self.o + self.u * x + self.w * y - p.frame().origin();
        let uv = Point2::new(
            q.dot(Vec3::from(p.frame().x())),
            q.dot(Vec3::from(p.frame().y())),
        );
        f.contains_uv(uv)
    }

    /// Whether no edge of `f` but those `skip` takes (an arc wall's circle, row `PF4315`)
    /// meets the open triangle: a curved one whose box misses `bx`, or a line whose part
    /// within the tolerance of the plane lies apart from it.
    fn edges_off_but(
        &self,
        f: scx_brep::Face<'_>,
        bx: Extent3d,
        skip: &dyn Fn(scx_brep::Edge<'_>) -> bool,
    ) -> bool {
        let tol = self.tol;
        f.loops().flat_map(scx_brep::Loop::uses).all(|u| {
            let g = u.edge();
            if skip(g) {
                return true;
            }
            if !is_line(g, tol) {
                return g.bounding_box().is_some_and(|b| b.intersect(bx).is_none());
            }
            // the edge's part within the tolerance of the cap's plane
            let [a, b] = [g.start().point(), g.end().point()];
            let [da, db] = [a, b].map(|q| (q - self.o).dot(self.n));
            if (da > tol && db > tol) || (da < -tol && db < -tol) {
                return true;
            }
            let at = |to: f64| (to - da) / (db - da);
            let [lo, hi] = if (db - da).abs() > 0.0 {
                let [i, j] = [at(-tol), at(tol)];
                [i.min(j).max(0.0), i.max(j).min(1.0)]
            } else {
                [0.0, 1.0]
            };
            self.apart(&[lo, hi].map(|k| self.flat(a + (b - a) * k)))
        })
    }

    /// The middle of the part in the triangle of the line through `p` along `d`.
    fn middle_of(&self, p: [f64; 2], d: [f64; 2]) -> Option<[f64; 2]> {
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for (a, b, c) in sides(self.corners()) {
            let inward = side_of(a, b, c).signum();
            // the signed distance inward of the side's line: `g0 + k g1` at `p + k d`
            let g0 = inward * side_of(a, b, p);
            let g1 = inward * side_of(a, b, [p[0] + d[0], p[1] + d[1]]) - g0;
            if g1 > 0.0 {
                lo = lo.max(-g0 / g1);
            } else if g1 < 0.0 {
                hi = hi.min(-g0 / g1);
            } else if !(g0 > 0.0) {
                return None;
            }
        }
        let k = 0.5 * (lo + hi);
        (lo < hi && k.is_finite()).then(|| [p[0] + d[0] * k, p[1] + d[1] * k])
    }

    /// Whether a cylinder face whose axis is square to the plane misses the open triangle
    /// (row `BL38a`): off the plane over its uv box's axial range, or its circle's arc over
    /// the box's angular range on the far closed side of one of [`Self::apart`]'s lines.
    /// The arc is read from three points (its ends and middle); the most a line's signed
    /// distance reaches on it is at an end, or at the circle's point farthest along the
    /// line's normal where that lies on the arc's side of its chord.
    fn arc_clear(&self, c: &scx_surface::Cylinder, uv: Option<Extent2d>) -> bool {
        let tol = self.tol;
        let Some(b) = uv else { return false };
        let along = |v: f64| (c.point(Point2::new(b.x_min(), v)) - self.o).dot(self.n);
        let (lo, hi) = (along(b.y_min()), along(b.y_max()));
        if (lo > tol && hi > tol) || (lo < -tol && hi < -tol) {
            return true;
        }
        let rho = c.radius().mm();
        let centre = self.flat(c.frame().origin());
        let at = |u: f64| self.flat(c.point(Point2::new(u, b.y_min())));
        let (u0, u1) = (b.x_min(), b.x_max());
        let whole = c.domain().u.period().is_some_and(|t| u1 - u0 >= t);
        let ends = [at(u0), at(0.5 * (u0 + u1)), at(u1)];
        let [p0, pm, p1] = ends;
        // the arc holds the circle's point `q` where `q` is on its middle's side of the chord
        let on_arc = |q: [f64; 2]| {
            whole || {
                let s = side_of(p0, p1, pm);
                s.abs() > tol && side_of(p0, p1, q) * s.signum() >= -tol
            }
        };
        // the most `g(p) = k.p + k0` reaches on the arc
        let most = |k: [f64; 2], k0: f64| {
            let g = |p: [f64; 2]| k[0] * p[0] + k[1] * p[1] + k0;
            let kl = fmath::hypot(k[0], k[1]);
            let far = [centre[0] + rho * k[0] / kl, centre[1] + rho * k[1] / kl];
            let mut m = g(p0).max(g(p1));
            if kl.is_nan() || kl <= 0.0 || on_arc(far) {
                m = m.max(g(far));
            }
            m
        };
        let [_, f0, f1] = self.corners();
        let by_side = sides(self.corners()).iter().any(|&(a, bb, cc)| {
            let inward = side_of(a, bb, cc).signum();
            let d = [bb[0] - a[0], bb[1] - a[1]];
            let l = fmath::hypot(d[0], d[1]);
            if inward == 0.0 || l.is_nan() || l <= 0.0 {
                return false;
            }
            // `inward * side_of(a, b, p)`, linear in `p`
            let k = [-d[1] * inward / l, d[0] * inward / l];
            let k0 = -(k[0] * a[0] + k[1] * a[1]);
            most(k, k0) <= tol
        });
        let unit = |p: [f64; 2]| {
            let l = fmath::hypot(p[0], p[1]);
            (l > 0.0).then(|| [p[0] / l, p[1] / l])
        };
        let by_corner = match (unit(f0), unit(f1)) {
            (Some(a), Some(bb)) => {
                unit([a[0] + bb[0], a[1] + bb[1]]).is_some_and(|m| most(m, 0.0) <= tol)
            }
            _ => false,
        };
        by_side || by_corner
    }

    /// Whether the line through `p` along `d` misses the open triangle.
    fn line_clear(&self, p: [f64; 2], d: [f64; 2]) -> bool {
        let len = fmath::hypot(d[0], d[1]);
        if len.is_nan() || len <= 0.0 {
            return false;
        }
        let s = self
            .corners()
            .map(|t| (d[0] * (t[1] - p[1]) - d[1] * (t[0] - p[0])) / len);
        let hi = s.iter().copied().fold(f64::MIN, f64::max);
        let lo = s.iter().copied().fold(f64::MAX, f64::min);
        !(hi > self.tol && lo < -self.tol)
    }

    /// Whether the triangle lies beyond `other`'s plane on the side `out` (`1` along its
    /// normal, `-1` against it): no corner nearer than the tolerance on the near side, and
    /// one corner farther than it on the far side (row `BL38b`).
    fn beyond(&self, other: &Self, out: f64) -> bool {
        let d = [self.o, self.feet[0], self.feet[1]].map(|q| out * (q - other.o).dot(other.n));
        d.iter().all(|&x| x >= -self.tol) && d.iter().any(|&x| x > self.tol)
    }

    /// Whether `q` lies in the open triangle farther than the tolerance from its sides.
    fn holds(&self, q: [f64; 2]) -> bool {
        sides(self.corners()).iter().all(|&(a, b, c)| {
            let inward = side_of(a, b, c).signum();
            inward != 0.0 && inward * side_of(a, b, q) > self.tol
        })
    }

    /// Whether the points' hull misses the open triangle: a side's line of the triangle, or
    /// the line through the vertex square to the bisector of its corner, has every point on
    /// its far closed side.
    fn apart(&self, q: &[[f64; 2]]) -> bool {
        if q.is_empty() {
            return true;
        }
        let [_, f0, f1] = self.corners();
        let by_side = sides(self.corners()).iter().any(|&(a, b, c)| {
            let inward = side_of(a, b, c).signum();
            inward != 0.0 && q.iter().all(|&p| inward * side_of(a, b, p) <= self.tol)
        });
        let unit = |p: [f64; 2]| {
            let l = fmath::hypot(p[0], p[1]);
            (l > 0.0).then(|| [p[0] / l, p[1] / l])
        };
        let by_corner = match (unit(f0), unit(f1)) {
            (Some(a), Some(b)) => unit([a[0] + b[0], a[1] + b[1]])
                .is_some_and(|m| q.iter().all(|p| p[0] * m[0] + p[1] * m[1] <= self.tol)),
            _ => false,
        };
        by_side || by_corner
    }
}

/// Each side of the triangle `t` with the corner across it.
fn sides(t: [[f64; 2]; 3]) -> [([f64; 2], [f64; 2], [f64; 2]); 3] {
    let [a, b, c] = t;
    [(a, b, c), (b, c, a), (c, a, b)]
}

/// The signed distance of `p` from the line through `a` and `b` (positive on its left).
fn side_of(a: [f64; 2], b: [f64; 2], p: [f64; 2]) -> f64 {
    let d = [b[0] - a[0], b[1] - a[1]];
    let len = fmath::hypot(d[0], d[1]);
    if len.is_nan() || len <= 0.0 {
        return 0.0;
    }
    (d[0] * (p[1] - a[1]) - d[1] * (p[0] - a[0])) / len
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The cap triangle of a 2 mm round on the corner `x, z >= 0` at the origin, its plane
    /// `y = 0`: the feet at `(2, 0, 0)` and `(0, 0, 2)`.
    fn tri() -> Triangle {
        Triangle {
            o: Point3::new(0.0, 0.0, 0.0),
            n: Vec3::new(0.0, 1.0, 0.0),
            u: Vec3::new(1.0, 0.0, 0.0),
            w: Vec3::new(0.0, 0.0, 1.0),
            feet: [Point3::new(2.0, 0.0, 0.0), Point3::new(0.0, 0.0, 2.0)],
            tol: 1e-6,
        }
    }

    /// The two caps of 2 mm rounds on the feet of a post at `x, y <= 0` on the floor `z = 0`
    /// (row `BL38b`): the round along `y` capped on `y = 0` over `x >= 0`, the round along `x`
    /// capped on `x = 0` over `y >= 0`, both normals pointing out of their rounds' sides.
    fn post_caps() -> [Triangle; 2] {
        let up = Point3::new(0.0, 0.0, 2.0);
        [
            Triangle {
                feet: [Point3::new(2.0, 0.0, 0.0), up],
                ..tri()
            },
            Triangle {
                o: Point3::new(0.0, 0.0, 0.0),
                n: Vec3::new(1.0, 0.0, 0.0),
                u: Vec3::new(0.0, 1.0, 0.0),
                w: Vec3::new(0.0, 0.0, 1.0),
                feet: [Point3::new(0.0, 2.0, 0.0), up],
                tol: 1e-6,
            },
        ]
    }

    #[test]
    fn two_caps_on_a_post_foot_are_each_beyond_the_other() {
        let [a, b] = post_caps();
        assert!(a.beyond(&b, 1.0) && b.beyond(&a, 1.0));
        // on the rounds' own sides, they would cross
        assert!(!a.beyond(&b, -1.0) && !b.beyond(&a, -1.0));
        // a cap folded back over the other round's side crosses its plane
        let folded = Triangle {
            feet: [Point3::new(-2.0, 0.0, 0.0), Point3::new(0.0, 0.0, 2.0)],
            ..tri()
        };
        assert!(!folded.beyond(&b, 1.0));
        // a cap that lies in the other's plane is not beyond it
        let flat = Triangle {
            feet: [Point3::new(0.0, 0.0, 2.0), Point3::new(0.0, 0.0, 1.0)],
            ..tri()
        };
        assert!(!flat.beyond(&b, 1.0));
    }

    #[test]
    fn a_line_on_a_side_or_beside_is_clear_and_one_across_is_not() {
        let t = tri();
        // a spoke's own line, and a line through the vertex outside the corner
        assert!(t.line_clear([0.0, 0.0], [1.0, 0.0]));
        assert!(t.line_clear([0.0, 0.0], [1.0, -1.0]));
        // the line through the triangle's middle
        assert!(!t.line_clear([0.5, 0.5], [1.0, -1.0]));
        // beyond the chord
        assert!(t.line_clear([2.0, 2.0], [1.0, -1.0]));
    }

    #[test]
    fn a_point_inside_is_held_and_one_on_a_side_is_not() {
        let t = tri();
        assert!(t.holds([0.5, 0.5]));
        assert!(!t.holds([1.0, 0.0]));
        assert!(!t.holds([-0.5, 0.5]));
    }

    #[test]
    fn points_behind_the_vertex_are_apart_and_one_inside_is_not() {
        let t = tri();
        // a sphere corner's tangent row, in the quarter opposite the triangle
        assert!(t.apart(&[[0.0, 0.0], [-1.0, 0.0], [0.0, -1.0], [-0.7, -0.7]]));
        assert!(t.apart(&[]));
        assert!(!t.apart(&[[0.0, 0.0], [0.5, 0.5]]));
    }

    #[test]
    fn a_cylinder_tangent_along_a_spoke_is_clear_and_one_through_the_cap_is_not() {
        let t = tri();
        let cyl = |origin: Point3, axis: Vec3| {
            let frame =
                scx_num::frame::Frame::new(origin, axis, Vec3::new(0.0, 0.0, 1.0)).expect("frame");
            Surface::Cylinder(
                scx_surface::Cylinder::new(
                    frame,
                    scx_num::units::Length::from_mm(5.0),
                    scx_num::frame::Sense::Forward,
                )
                .expect("cylinder"),
            )
        };
        // axis along x at y = 5: tangent to y = 0 along the x axis (spoke 0's line)
        assert!(t.clear_of(
            &cyl(Point3::new(0.0, 5.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            None
        ));
        // axis along x at y = 4: cuts y = 0 in the lines z = +-3, z = 3 misses the cap
        // but its twin z = -3 too, so it is clear
        assert!(t.clear_of(
            &cyl(Point3::new(0.0, 4.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            None
        ));
        // axis along x at y = 4, z = 4: the line z = 1 crosses the cap
        assert!(!t.clear_of(
            &cyl(Point3::new(0.0, 4.0, 4.0), Vec3::new(1.0, 0.0, 0.0)),
            None
        ));
        // tilted to the plane: not proved
        assert!(!t.clear_of(
            &cyl(Point3::new(0.0, 9.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
            None
        ));
    }

    #[test]
    fn a_cylinder_square_to_the_cap_is_clear_off_its_corner_and_not_around_it() {
        let t = tri();
        let cyl = |origin: Point3| {
            let frame = scx_num::frame::Frame::new(
                origin,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .expect("frame");
            scx_surface::Cylinder::new(
                frame,
                scx_num::units::Length::from_mm(5.0),
                scx_num::frame::Sense::Forward,
            )
            .expect("cylinder")
        };
        let whole = |c: &scx_surface::Cylinder, v0: f64, v1: f64| {
            let p = c.domain().u.period().expect("periodic");
            Extent2d::from_bounds(0.0, v0, p, v1)
        };
        // the whole circle behind the vertex: clear by the corner's line
        let behind = cyl(Point3::new(-6.0, -1.0, -6.0));
        assert!(t.arc_clear(&behind, whole(&behind, 0.0, 2.0)));
        // the whole circle about the cap: not proved
        let about = cyl(Point3::new(1.0, -1.0, 1.0));
        assert!(!t.arc_clear(&about, whole(&about, 0.0, 2.0)));
        // the same, its face wholly on one side of the cap's plane: clear
        assert!(t.arc_clear(&about, whole(&about, 2.0, 3.0)));
        // no box: not proved
        assert!(!t.arc_clear(&about, None));
    }

    #[test]
    fn a_coplanar_plane_is_clear_only_when_its_box_is_apart() {
        let t = tri();
        let frame = scx_num::frame::Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .expect("frame");
        let plane = Surface::Plane(scx_surface::Plane::new(frame));
        let bx = |a: f64, b: f64, c: f64, d: f64| Extent2d::from_bounds(a, b, c, d);
        // a box wholly behind the vertex
        let behind = bx(-5.0, -5.0, -1.0, -1.0);
        assert!(t.clear_of(&plane, behind));
        // a box over the cap
        assert!(!t.clear_of(&plane, bx(-1.0, -1.0, 1.0, 1.0)));
        assert!(!t.clear_of(&plane, None));
    }
    /// Face `f` of `body`.
    fn face_of(body: &Brep, f: FaceId) -> scx_brep::Face<'_> {
        body.face(f).expect("face")
    }

    /// Row `PF1291`: faces the closed forms do not take (a cone, a tilted cylinder, a torus),
    /// decided over their uv cells: clear where they pass beside the cap, not where they cross
    /// it (a witness cell), and a crossing surface whose face stops short of the cap is clear.
    #[test]
    fn cones_tilted_cylinders_and_tori_are_decided_over_cells() {
        use scx_brep::Document;
        use scx_num::frame::Frame as F;
        use scx_num::units::Length;
        use scx_testkit::bodies::made;
        let t = tri();
        let doc = Document::default();
        let mm = Length::from_mm;
        let y = Vec3::new(0.0, 1.0, 0.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        // a cone square to the cap's plane, through it in a circle of radius 1.5 about
        // (x, z) = (3, 3): 2.83 from the triangle's long side, clear
        let cone = |at: Point3, radii: [f64; 2]| {
            let frame = F::new(at, y, x).expect("frame");
            made::cone(&frame, radii.map(mm), mm(2.0), &doc).expect("cone")
        };
        let beside = cone(Point3::new(3.0, -1.0, 3.0), [2.0, 1.0]);
        assert!(!t.clear_of(face_of(&beside.body, beside.faces.wall).surface(), None));
        assert!(t.clear_over_cells(face_of(&beside.body, beside.faces.wall)));
        // the same about (0.6, 0.6): its circle crosses the triangle's inside
        let across = cone(Point3::new(0.6, -1.0, 0.6), [0.6, 0.2]);
        assert!(!t.clear_over_cells(face_of(&across.body, across.faces.wall)));
        // the same whose wall stops short of the plane (y from 0.5 to 2.5): clear
        let short = cone(Point3::new(0.6, 0.5, 0.6), [0.6, 0.2]);
        assert!(t.clear_over_cells(face_of(&short.body, short.faces.wall)));
        // a cylinder tilted to the plane (axis (1, 1, 0)), passing the triangle's corner
        // behind the vertex, clear; and the same through the triangle, not
        let tilted = |at: Point3| {
            let frame =
                F::new(at, Vec3::new(1.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).expect("frame");
            made::cylinder(&frame, mm(0.5), mm(4.0), &doc).expect("cylinder")
        };
        let behind = tilted(Point3::new(-3.0, -2.0, -1.0));
        let wall = face_of(&behind.body, behind.faces.wall);
        assert!(!t.clear_of(wall.surface(), None));
        assert!(t.clear_over_cells(wall));
        let through = tilted(Point3::new(-1.3, -2.0, 0.6));
        assert!(!t.clear_over_cells(face_of(&through.body, through.faces.wall)));
        // a torus whose axis is the plane's normal, its equator in the plane: it meets the
        // plane in two circles about its centre, radii 3.7 and 4.3 about the vertex, clear of
        // the triangle; about (x, z) = (1.4, 0.3), major 0.9, its inner circle of radius 0.6
        // crosses the triangle, not
        let torus = |at: Point3, major: f64| {
            let frame = F::new(at, y, x).expect("frame");
            made::torus(&frame, mm(major), mm(0.3), &doc).expect("torus")
        };
        let far = torus(Point3::new(0.0, 0.0, 0.0), 4.0);
        let ring = far.body.faces().next().expect("face");
        assert!(!t.clear_of(ring.surface(), None));
        assert!(t.clear_over_cells(ring));
        let near = torus(Point3::new(1.4, 0.0, 0.3), 0.9);
        assert!(!t.clear_over_cells(near.body.faces().next().expect("face")));
    }
}
