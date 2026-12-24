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
//! **Ended on the side edges** (row `PF6385`). Where the supports' other edges at the vertex
//! are lines leaning off that plane, each on the round's side, the rails run to those edges and
//! the cap is on the plane the two lines span ([`side_lines`]). A square cap there stops
//! short of an edge that leans out past the vertex and leaves a stub of the sharp corner beyond
//! it, and is crossed by the end face where the edge leans in. A rail that crosses its line past
//! the edge's end has no cap, and the end is refused as crowded.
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

use scx_brep::UseGeom;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::{Extent2d, Hull2d};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{OnSurface, Surface, SurfaceError, curve_on_surface};

use crate::corner::{self, Cap, EndPlane, Spoke, SpokeKind};
use crate::runout::{leaving, outward};
use crate::{Bend, Corner, CornerKind, EndKind, Plan, PlanError};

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
    // so too with faces between the two (row PF6777): the cut by that one face
    // or by nothing (row PF6777)
    if c.hold().is_some() {
        return Ok(None);
    }
    match walls(body, plan, (v, e), c.others(), supports) {
        Some(Walls::Plane(on)) => {
            // a net is not continued past its domain: the cap that closes the round on its
            // tangent plane is a face of its own beside it (row PF6955)
            let cap_on = if is_plane(body, on.face) {
                corner::CapOn::End(on)
            } else {
                corner::CapOn::Tangent(on.out)
            };
            return corner::cap_by(body, plan, v, e, corner::Next::One, cap_on)
                .filter(|cap| sections_straight(body, cap) && proved_by(body, e, cap, true))
                .map(Some)
                .ok_or(on.face);
        }
        Some(Walls::Cut) => return Ok(None),
        None => {}
    }
    let net = net_round(body, e, supports);
    if !(corner::plane_round(body, e) || net) {
        return Ok(None);
    }
    // where the side edges are lines leaning off the square plane, the cap is on the plane
    // through them (row PF6385), an end face's where one lies on it; square to the edge where
    // neither leaves that plane on the round's side; else no plane closes the end (row PF6777)
    let on = match side_lines(body, v, e, supports) {
        SideLines::Square => corner::CapOn::Square,
        SideLines::Leaning(n) => flush_end_face(body, v, supports, n)
            .map_or(corner::CapOn::Tangent(n), |face| {
                corner::CapOn::End(EndPlane { face, out: n })
            }),
        SideLines::Off { .. } => return Ok(None),
    };
    // between nets the square plane closes the end only where both side edges lie in it, and no
    // plane does where a curved net across one side edge may hold the other (the pin ends the
    // round on such a face: `face_holds_edge`): that end stays crowded
    if net
        && (corner::end_faces(body, c.others(), supports)
            .is_some_and(|(_, ends)| tangency_open(body, (v, e), supports, ends))
            || matches!(on, corner::CapOn::Square) && !sides_square(body, v, e, supports)
            || may_hold(body, v, e, supports))
    {
        return Ok(None);
    }
    Ok(
        corner::cap_by(body, plan, v, e, corner::Next::One, on).filter(|cap| {
            sections_straight(body, cap) && proved_by(body, e, cap, net || cap.on.is_some())
        }),
    )
}

fn is_plane(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
}

/// Whether `e` is a line and its supports are nets, or a net and a plane (row `PF6955`). Its
/// rounds' ends are read off the lines at the vertex and the nets' own normals there, as the
/// pin's `finish_nx1_end` asks each side face's surface whatever its form. No net is taken for
/// a plane by it, so geometry promotion (`PF6194`) has no part in it: the round, its rails and
/// its rib stay the nets'.
fn net_round(body: &Brep, e: EdgeId, supports: [FaceId; 2]) -> bool {
    let tol = body.resolution().approx().mm();
    let net = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
    };
    supports.iter().any(|&s| net(s))
        && supports.iter().all(|&s| net(s) || is_plane(body, s))
        && body.edge(e).is_some_and(|g| is_line(g, tol))
}

/// Whether `c` is the crowded end of one round between nets ([`net_round`]) that its two end
/// faces do not cut: one the free cap may close on the nets themselves. Where geometry promotion
/// proves those nets planes, the blend takes them so ([`crate::flat::corner_flats`]), its round
/// a cylinder as the pin's is; the cap on the nets is only for the rest (row `PF6955`).
pub(crate) fn crowded_nets(body: &Brep, c: &Corner) -> bool {
    let &[e] = c.blended() else {
        return false;
    };
    c.kind() == CornerKind::End(EndKind::OnEndFace)
        && c.others().len() > 2
        && c.hold().is_none()
        && body
            .edge(e)
            .and_then(|x| {
                <[FaceId; 2]>::try_from(x.fins().map(|f| f.face).collect::<Vec<_>>()).ok()
            })
            .is_some_and(|s| {
                net_round(body, e, s)
                    && corner::cut_by_two(body, c.others(), s, e, c.vertex()).is_none()
            })
}

/// Whether every net the round of `c` stands on is one of the faces of `with` put on their planes (it may
/// hold faces put on cylinders and spheres too).
pub(crate) fn on_planes(body: &Brep, c: &Corner, with: &[(FaceId, Surface)]) -> bool {
    c.blended()
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
        .all(|f| {
            is_plane(body, f)
                || with
                    .iter()
                    .any(|(g, s)| *g == f && matches!(s, Surface::Plane(_)))
        })
}

/// The natural unit normal at `v` of face `f`, a plane or a net ([`corner::net_normal_at`]);
/// `None` for any other surface, or a net with no one normal there.
fn normal_at(body: &Brep, f: FaceId, v: VertexId) -> Option<Vec3> {
    let f = body.face(f)?;
    match f.surface() {
        Surface::Plane(p) => Some(Vec3::from(p.normal(Point2::new(0.0, 0.0)))),
        s @ Surface::Nurbs(_) => corner::net_normal_at(f, s, v),
        _ => None,
    }
}

/// [`normal_at`], away from the solid.
fn outward_at(body: &Brep, f: FaceId, v: VertexId) -> Option<Vec3> {
    if is_plane(body, f) {
        return outward(body, f);
    }
    let n = normal_at(body, f, v)?;
    let solid = body.face(f)?.shell(FaceSide::Front).region().is_solid();
    Some(if solid { -n } else { n })
}

/// Each support's own other edge at `v` with its direction leaving `v`; `None` where a support
/// has none or several.
fn side_edges(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    supports: [FaceId; 2],
) -> Option<[(EdgeId, Vec3); 2]> {
    let side = |s: FaceId| {
        let mut on = body.vertex(v)?.edges().filter(|g| {
            g.id() != e
                && !matches!(g.shape(), EdgeShape::Collapsed)
                && g.fins().any(|f| f.face == s)
        });
        let (Some(g), None) = (on.next(), on.next()) else {
            return None;
        };
        Some((g.id(), leaving(body, g.id(), v)?))
    };
    Some([side(supports[0])?, side(supports[1])?])
}

/// Whether both supports' side edges at `v` leave it in the plane square to `e`.
fn sides_square(body: &Brep, v: VertexId, e: EdgeId, supports: [FaceId; 2]) -> bool {
    let (Some(out), Some(sides)) = (leaving(body, e, v), side_edges(body, v, e, supports)) else {
        return false;
    };
    sides
        .iter()
        .all(|(_, tau)| tau.dot(out).abs() <= corner::FLUSH)
}

/// The error allowed a net's evaluated normal, the agreement [`corner::net_normal_at`] asks of
/// its readings.
const NORMAL_ERROR: f64 = 1e-9;

/// Whether the pin's tangency at a round's end between nets, which chooses the end
/// ([`end_plane`]), is left open by the normals' error: the angle of a support to its end face,
/// or of a side edge to the other's end face, is the tangency itself to within it.
fn tangency_open(
    body: &Brep,
    (v, e): (VertexId, EdgeId),
    supports: [FaceId; 2],
    ends: [FaceId; 2],
) -> bool {
    let open = |x: f64| (x.abs() - corner::PIN_TANGENCY_SIN).abs() <= NORMAL_ERROR;
    let (Some([(_, a), (_, b)]), [Some(s0), Some(s1)], [Some(f0), Some(f1)]) = (
        side_edges(body, v, e, supports),
        supports.map(|f| normal_at(body, f, v)),
        ends.map(|f| normal_at(body, f, v)),
    ) else {
        return false;
    };
    open(s0.cross(f0).length()) || open(s1.cross(f1).length()) || open(f0.dot(b)) || open(f1.dot(a))
}

/// Whether a net across one side edge may hold the other: that edge leaves `v` in the net's
/// tangent plane there, and the net is not proved to run along that plane. A line that leaves the
/// tangent plane is not on the surface.
fn may_hold(body: &Brep, v: VertexId, e: EdgeId, supports: [FaceId; 2]) -> bool {
    let Some([a, b]) = side_edges(body, v, e, supports) else {
        return true;
    };
    let tol = body.resolution().approx().mm();
    [(a, b), (b, a)].into_iter().any(|((side, _), (_, other))| {
        body.edge(side).is_none_or(|g| {
            g.fins()
                .filter(|f| !supports.contains(&f.face) && !is_plane(body, f.face))
                .any(|f| {
                    normal_at(body, f.face, v).is_none_or(|n| {
                        n.dot(other).abs() <= corner::FLUSH
                            && body
                                .face(f.face)
                                .is_none_or(|x| near_plane(x, tol).is_none())
                    })
                })
        })
    })
}

/// Whether each support's section by the cap's plane runs along its spoke, a line: the round's
/// section, tangent to both at the feet, then lies in the triangle of the vertex and the feet. A
/// plane's does, and any support's where the spoke is its line edge. A net's across its inside
/// does to the tolerance, measured in the cap's plane, where the whole net lies so near a plane
/// (a bound on its control points; the net is kept).
fn sections_straight(body: &Brep, cap: &Cap) -> bool {
    let Surface::Plane(p) = &cap.plane else {
        return false;
    };
    let n = Vec3::from(p.frame().z());
    let tol = body.resolution().approx().mm();
    cap.spokes.iter().all(|s| {
        is_plane(body, s.face)
            || body.face(s.face).is_some_and(|f| {
                !matches!(f.surface(), Surface::Nurbs(_))
                    || matches!(s.kind, SpokeKind::Split | SpokeKind::Whole)
                    || near_plane(f, tol)
                        .is_some_and(|(_, m, off)| off <= tol * m.cross(n).length())
            })
    })
}

/// A point and unit normal of the tangent plane at the middle of net face `f`'s uv box, and how
/// far the net's control points, so the net, lie from it, where that is within `tol`. `None`
/// farther, for a face whose uv box leaves the net's domain, or for any other surface.
fn near_plane(f: scx_brep::Face<'_>, tol: f64) -> Option<(Point3, Vec3, f64)> {
    let s = f.surface();
    let hull = hull_of(s)?;
    let uv = f.uv_box()?;
    if !in_domain(s, uv) {
        return None;
    }
    let mid = uv.mid();
    let (at, m) = (s.point(mid), s.normal(mid, [Approach::Above; 2])?.as_vec());
    let off = hull
        .iter()
        .map(|&q| (q - at).dot(m).abs())
        .fold(0.0, f64::max);
    (off <= tol).then_some((at, m, off))
}

/// Whether the uv box `uv` lies in the domain of the net `s`, over which alone its control points'
/// hull holds it. No slack: a face's box is already cut to the domain where only its pcurves'
/// enclosures round past it.
fn in_domain(s: &Surface, uv: Extent2d) -> bool {
    let Surface::Nurbs(n) = s else { return false };
    let dom = n.domain();
    uv.x_min() >= dom.x_min()
        && uv.x_max() <= dom.x_max()
        && uv.y_min() >= dom.y_min()
        && uv.y_max() <= dom.y_max()
}

/// The control points of a net of positive weights, whose hull holds the surface over its
/// domain; `None` for any other surface.
fn hull_of(s: &Surface) -> Option<Vec<Point3>> {
    let Surface::Nurbs(ns) = s else { return None };
    ns.weights()
        .is_none_or(|w| w.points().iter().all(|&x| x > 0.0))
        .then(|| {
            ns.points()
                .points()
                .iter()
                .map(|q| Point3::new(q[0], q[1], q[2]))
                .collect()
        })
}

/// The plane face at `v` beside a support's side edge that lies on the plane through `v` of
/// unit normal `n`: a wing's own underside, where the other wing's edge runs in its plane.
fn flush_end_face(body: &Brep, v: VertexId, supports: [FaceId; 2], n: Vec3) -> Option<FaceId> {
    let mut beside = body
        .vertex(v)?
        .edges()
        .map(|g| g.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| f.iter().any(|x| supports.contains(x)))
        .flatten()
        .filter(|f| !supports.contains(f));
    beside.find(|&f| corner::flush_with(body, f, n))
}

/// Where the supports' own other edges at a round's end leave the plane square to the edge
/// ([`side_lines`]).
#[derive(Debug, Clone, Copy)]
enum SideLines {
    /// Nowhere the round reaches: the square plane closes the end.
    Square,
    /// Both are lines on the round's side, not both in that plane: they span the plane of this
    /// unit normal, out along the edge.
    Leaning(Vec3),
    /// One leaves it on the round's side and no plane holds both; `both` whether both edges are
    /// on that side.
    Off { both: bool },
}

/// How the supports' other edges at `v` leave it, beside the round of `e` (rows `PF6385`,
/// `PF6777`).
///
/// **Two lines** on the round's side: the plane through `v` and the two rails' crossings with
/// them (the pin's free cap, whose sides are its rib and the two side edges, each
/// rail ended on its side edge: `finish_nx1_end`, two cliffs neither end face holds). Each rail
/// is a line along the straight edge `e` in a plane support, so its foot at the vertex's
/// station is square to `e` in the support, and the line to the crossing and the side edge's
/// own line are the same: the side edges' directions give the plane whatever the round's size.
/// Side edges square to `e` give the plane square to it.
///
/// **An edge away from the round** (its support runs on past `v`, and the rail never reaches
/// the edge) bounds nothing: the square plane closes the end where the other edge lies in it.
///
/// **A curve** on the round's side leaves the square plane: that plane meets the plane support
/// in a line. The rail ends on the curve and no plane holds it and the other side, so a cap
/// square to the edge would leave a stub of the sharp corner beyond it, or hang below the
/// support's end. The pin builds no solid there; a curved end face that holds the other side
/// edge is asked before ([`holding_end_face`]).
///
/// A support with several other edges at `v` is not judged, nor a line across which the face is
/// curved (a cylinder can hold both side edges, and the pin ends the round on it:
/// `face_holds_edge`): the square plane, as before.
fn side_lines(body: &Brep, v: VertexId, e: EdgeId, supports: [FaceId; 2]) -> SideLines {
    let tol = body.resolution().approx().mm();
    let Some(out) = leaving(body, e, v).map(|d| -d) else {
        return SideLines::Square;
    };
    let net = net_round(body, e, supports);
    // a side edge's direction where it is on the round's side of the edge, with whether it is
    // a line; `Ok(None)` for one that goes away
    let side = |s: FaceId| -> Result<Option<(Vec3, bool)>, ()> {
        if !net && !is_plane(body, s) {
            return Err(());
        }
        let mut on = body.vertex(v).ok_or(())?.edges().filter(|g| {
            g.id() != e
                && !matches!(g.shape(), EdgeShape::Collapsed)
                && g.fins().any(|f| f.face == s)
        });
        let (Some(g), None) = (on.next(), on.next()) else {
            return Err(());
        };
        let line = is_line(g, tol);
        let flat = g.fins().all(|f| {
            is_plane(body, f.face)
                || (net
                    && body
                        .face(f.face)
                        .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_))))
        });
        if line && !flat {
            return Err(());
        }
        let d = leaving(body, g.id(), v).ok_or(())?;
        let into = into_support(body, s, e, v).ok_or(())?;
        Ok((d.dot(into) > ALONG).then_some((d, line)))
    };
    let (Ok(a), Ok(b)) = (side(supports[0]), side(supports[1])) else {
        return SideLines::Square;
    };
    let square = |(d, line): (Vec3, bool)| line && d.dot(out).abs() <= corner::FLUSH;
    match (a, b) {
        (None, None) => SideLines::Square,
        (Some(x), None) | (None, Some(x)) => {
            if square(x) {
                SideLines::Square
            } else {
                SideLines::Off { both: false }
            }
        }
        (Some((a, true)), Some((b, true))) => {
            let Some(n) = a.cross(b).normalized().map(scx_num::math::UnitVec3::as_vec) else {
                return SideLines::Square;
            };
            let n = if n.dot(out) < 0.0 { -n } else { n };
            if n.cross(out).length() <= corner::FLUSH {
                // square to the edge already, to rounding
                SideLines::Square
            } else if n.dot(out) > ALONG {
                SideLines::Leaning(n)
            } else {
                SideLines::Off { both: true }
            }
        }
        (Some(_), Some(_)) => SideLines::Off { both: true },
    }
}

/// The unit direction into the face `s` square to its line edge `e` at `v`:
/// [`corner::into_face`]'s, or at a round between nets ([`net_round`]) [`into_support`]'s, which
/// reads the loop by the net's normal at `v`.
fn into_side(body: &Brep, s: FaceId, e: EdgeId, v: VertexId, net: bool) -> Option<Vec3> {
    if net {
        into_support(body, s, e, v)
    } else {
        corner::into_face(body, s, e, v).ok()
    }
}

/// The unit direction into the plane or net support `s` from its line edge `e`, square to it: the
/// face's normal crossed with the way its loop runs along `e`, the face to the loop's left.
/// It asks nothing of the support's other edge at `v`, which may be a curve or run away from the
/// round ([`corner::into_face`] reads that edge's line). A net's normal is its own at `v`. `None`
/// for a support that is neither, or which `e` bounds twice.
pub(crate) fn into_support(body: &Brep, s: FaceId, e: EdgeId, v: VertexId) -> Option<Vec3> {
    let f = body.face(s)?;
    let n = normal_at(body, s, v)?;
    let mut on = f.uses().filter(|u| u.edge().id() == e);
    let (Some(u), None) = (on.next(), on.next()) else {
        return None;
    };
    let off = leaving(body, e, v)?;
    let way = if u.end().id() == v { -off } else { off };
    n.cross(way)
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
}

/// The curved end face that closes a round's end between two cliffs, its surface holding the
/// other side edge (the pin's `finish_nx1_end`, its `face_holds_edge` pick). Read once, as the
/// plan is made, and kept with the corner ([`crate::Corner::hold`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum EndHold {
    /// One edge parts the two end faces: the cut by both (row `FC10-1`).
    Two,
    /// Faces stand between them, and the round is cut by the one surface (row `PF6777`).
    Crowded(Held),
    /// Nothing closes it (row `PF6777`): no end face's surface holds the other's side edge and no
    /// plane holds both, at least one a leaning curve ([`SideLines::Off`]). The pin builds no
    /// solid there.
    Nothing,
}

/// [`EndHold`] at the end `v` of the round of `e` (of bend `mine`), `others` the vertex's
/// other edges; `cliffs` whether the plan reads both side edges as cliffs between two end faces
/// sharing an edge ([`crate::Corner::same_side`]).
///
/// With faces between, the sides are read here ([`crowded_sides`]), and the round is cut by one
/// surface alone, continued, from one rail's end to the other's, whichever pieces the end's
/// outline is split into:
/// - both side edges cliffs: the end face whose surface holds the other side edge;
/// - one a cliff, the other support running on past `v`: the cliff's end face, the other rail
///   run on to it.
///
/// `None` for any other end, or where the end face is a plane (the free cap's own, [`walls`]).
///
/// Work: per curved end face, the feet of the side edge's ends and the edge's coincidence with
/// the surface, charged to `budget`.
///
/// # Errors
///
/// [`PlanError::Exhausted`] and [`PlanError::Stopped`].
pub(crate) fn end_hold(
    body: &Brep,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
    mine: Bend,
    cliffs: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EndHold>, PlanError> {
    let Some(supports) = body
        .edge(e)
        .and_then(|x| <[FaceId; 2]>::try_from(x.fins().map(|f| f.face).collect::<Vec<_>>()).ok())
    else {
        return Ok(None);
    };
    if others.len() == 3 {
        return Ok(if cliffs {
            holding_end_face(body, others, supports, budget, stop)?.map(|_| EndHold::Two)
        } else {
            None
        });
    }
    let Some(Crowd {
        ends,
        sides,
        cliffs,
    }) = crowded_sides(body, (v, e), others, supports, mine)
    else {
        return Ok(None);
    };
    let first = match cliffs {
        [true, true] => match holding_end_face(body, others, supports, budget, stop)? {
            Some(face) => face == ends[0],
            None => return Ok(unheld(body, (v, e), others, supports)),
        },
        [one, other] if one != other => one,
        _ => return Ok(None),
    };
    let mut order = [
        (supports[0], ends[0], sides[0], cliffs[0]),
        (supports[1], ends[1], sides[1], cliffs[1]),
    ];
    if !first {
        order.reverse();
    }
    let [(_, face, side, _), (on, far, far_side, far_cliff)] = order;
    let curved = body
        .face(face)
        .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)));
    Ok(curved.then_some(EndHold::Crowded(Held {
        face,
        sides: [Some(side), far_cliff.then_some(far_side)],
        on,
        meets: if far_cliff { far } else { on },
    })))
}

/// [`EndHold::Nothing`] at an end with faces between two cliffs, one of them curved, neither of
/// whose surfaces holds the other's side edge, where no plane holds both side edges either.
///
/// Not where an edge between the end faces runs out on the round's side of both supports: there
/// the faces themselves cross the round's section and may close it.
/// That is read from the edge's direction at `v` alone: one that leaves along a support and
/// then curves under the round is not seen, so this says no surface was found, not that there
/// is none.
fn unheld(
    body: &Brep,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<EndHold> {
    let (middle, _) = corner::end_faces(body, others, supports)?;
    let [a, b] = supports.map(|s| into_support(body, s, e, v));
    let (a, b) = (a?, b?);
    let across = middle
        .iter()
        .any(|&x| leaving(body, x, v).is_none_or(|d| d.dot(a) > ALONG && d.dot(b) > ALONG));
    (!across
        && matches!(
            side_lines(body, v, e, supports),
            SideLines::Off { both: true }
        ))
    .then_some(EndHold::Nothing)
}

/// The sides of a round's end with faces between its two end faces, in the order of the
/// supports.
struct Crowd {
    /// The end face across each support's side edge.
    ends: [FaceId; 2],
    /// Each support's own other edge at the vertex.
    sides: [EdgeId; 2],
    /// Whether each is a cliff on the round's side of the edge (it bends against the round's
    /// edge); else its support runs on past the vertex.
    cliffs: [bool; 2],
}

/// [`Crowd`] at an end of a round between planes, one of its end faces curved. `None` for any
/// other end, or where a side is neither: a support runs on where its side edge bends as the
/// round's edge does on the far side of it, or is a flat seam to another piece of its own plane
/// clear of the round.
fn crowded_sides(
    body: &Brep,
    (v, e): (VertexId, EdgeId),
    others: &[EdgeId],
    supports: [FaceId; 2],
    mine: Bend,
) -> Option<Crowd> {
    if others.len() < 4 || !corner::plane_round(body, e) {
        return None;
    }
    let (middle, ends) = corner::end_faces(body, others, supports)?;
    let curved = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)))
    };
    if !ends.into_iter().any(curved) {
        return None;
    }
    let up = leaving(body, e, v)?;
    let side = |s: FaceId| {
        others.iter().copied().find(|&y| {
            !middle.contains(&y)
                && body
                    .edge(y)
                    .is_some_and(|y| y.fins().any(|fin| fin.face == s))
        })
    };
    let sides = [side(supports[0])?, side(supports[1])?];
    // whether the side edge between support `s` and end face `f` is a cliff
    let cliff = |s: FaceId, f: FaceId, side: EdgeId| -> Option<bool> {
        let tau = leaving(body, side, v)?;
        // into the plane support from its side edge: toward the round's edge, or away from it
        // where the support's angle between the two is past a half turn
        let into = up - tau * up.dot(tau);
        let round = tau.dot(into_support(body, s, e, v)?);
        let into = if round < 0.0 { -into } else { into };
        let n = if curved(f) {
            tangent_outward(body, f, v, Some(side))?
        } else {
            outward(body, f)?
        };
        let across = into.dot(n);
        if across.abs() <= corner::PIN_TANGENCY_SIN {
            // a flat seam: the support runs on over it, clear of the round's side
            return (outward(body, s)?.dot(n) > 0.0 && round <= ALONG).then_some(false);
        }
        let cliff = match mine {
            Bend::Convex => across > 0.0,
            Bend::Concave => across < 0.0,
        };
        // a support that runs on has its side edge on the other side of the round's edge
        (if cliff {
            round.abs() > ALONG
        } else {
            round < -ALONG
        })
        .then_some(cliff)
    };
    let cliffs = [
        cliff(supports[0], ends[0], sides[0])?,
        cliff(supports[1], ends[1], sides[1])?,
    ];
    Some(Crowd {
        ends,
        sides,
        cliffs,
    })
}

/// How a round ends on one curved end face with faces standing between the two end faces
/// ([`EndHold::Crowded`]). The vertex stays, the edges between the end faces ending at it, and a
/// new edge runs from it to the end of the rail on the other support.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Held {
    /// The end face whose surface closes the round.
    pub(crate) face: FaceId,
    /// The side edges a rail ends on, each re-ended there.
    pub(crate) sides: [Option<EdgeId>; 2],
    /// The other support, whose rail the new edge runs to.
    pub(crate) on: FaceId,
    /// The face the new edge divides from `face`: the other end face, along the piece of the
    /// other side edge that `face`'s surface holds; or `on` itself, where that support runs on
    /// past the vertex.
    pub(crate) meets: FaceId,
}

impl Held {
    /// Whether the rails leave onto the faces the end was read by, `onto` in the order of
    /// `supports`: the first support's onto [`Held::face`], and the other's onto [`Held::meets`],
    /// across the side edge the surface holds. A rail that ran on past a short side edge onto the
    /// face beyond it does not: the held edge says nothing of that face. A support that runs on
    /// past the vertex is not left at the end, so its rail's leave, further on, is not asked.
    pub(crate) fn takes(&self, supports: [FaceId; 2], onto: [FaceId; 2]) -> bool {
        supports.contains(&self.on)
            && supports.iter().zip(onto).all(|(&s, f)| {
                if s == self.on {
                    self.meets == self.on || f == self.meets
                } else {
                    f == self.face
                }
            })
    }
}

/// The rail of `run` at its end `end`, the vertex `v`, on the support that runs on past the
/// vertex, where one curved end face closes the round ([`EndHold::Crowded`] with
/// [`Held::meets`] that support): the rail ends where it crosses the end face's surface, not at
/// its leave further on (row `PF6777`). The hold, and the rail's index.
///
/// Read by the plan, which passes over that one leave, and by the construction, which clips the
/// rail: `None` where a rail has no leave there or leaves onto a face the end was not read by.
pub(crate) fn running_rail(
    plan: &Plan,
    run: &crate::trace::Run,
    leaves: &[crate::leave::Leave],
    (v, end): (VertexId, usize),
) -> Option<(Held, usize)> {
    let Some(EndHold::Crowded(h)) = plan.corner(v).and_then(Corner::hold) else {
        return None;
    };
    if h.meets != h.on {
        return None;
    }
    let onto = |rail: usize| {
        leaves
            .iter()
            .find(|l| l.rail() == rail && l.end() == end)
            .map(crate::leave::Leave::onto)
    };
    let supports = corner::split_faces(plan, run, end);
    if !h.takes(supports, [onto(0)?, onto(1)?]) {
        return None;
    }
    Some((h, supports.iter().position(|&f| f == h.on)?))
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
/// ledge, the cut by that strip's plane), and limits the round to `F`'s radius. `P` is read
/// square to the edge to [`corner::FLUSH`] only, and `F`'s own tangent plane leaves it by up to
/// that times the round's width: where a rail's foot on the square cap is farther than the
/// approximation tolerance off the tangent plane, the cap is on the tangent plane itself
/// ([`corner::CapOn::Tangent`], row `PF6378`), a straight edge's only. A cylinder
/// that touches `P` at one point only, or along a line that is not this side edge, is no such
/// end: the cut by `F` holds there. Nor is a concave edge's: its fill runs on past `P` up to
/// `F` (row `PF7308`). The same reading for a nose of one face or of two.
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
    match plan.ledge(v, e) {
        Ledge::Open(_) => Err(end),
        Ledge::On(junction, n) => {
            let square = corner::cap(body, plan, v, e).ok_or(end)?;
            let tol = body.resolution().approx().mm();
            // the feet and the vertex hold the cap's whole footprint (the section's arc bends
            // toward the vertex), so they bound how far the two planes part over it
            let cap = if within(
                n,
                square.spokes.each_ref().map(|s| s.foot - square.point),
                tol,
            ) {
                square
            } else {
                let on = corner::CapOn::Tangent(n);
                corner::cap_by(body, plan, v, e, corner::Next::One, on).ok_or(end)?
            };
            let along = cap.spokes.iter().any(|s| {
                s.next == junction && matches!(s.kind, SpokeKind::Split | SpokeKind::Whole)
            });
            if along && proved(body, e, &cap) {
                Ok(Some(cap))
            } else {
                Err(end)
            }
        }
        Ledge::Not => Ok(None),
    }
}

/// Whether the plane of unit normal `n` through a round's end vertex stays within `tol` of
/// the end's section, which its points `feet` off the vertex bound.
pub(crate) fn within(n: Vec3, feet: [Vec3; 2], tol: f64) -> bool {
    feet.iter().all(|f| n.dot(*f).abs() <= tol)
}

/// The ledge's plane where the round of `e` ends at `v` on it ([`on_tangent_plane`]): the end
/// face's tangent plane along the junction, given as the vertex and the plane's unit normal
/// into the round. It is square to the edge to [`corner::FLUSH`], not exactly: a caller that
/// cuts square instead bounds the difference over its section ([`within`]).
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
    let Ledge::On(_, n) = plan.ledge(v, e) else {
        return None;
    };
    Some((body.vertex(v)?.point(), -n))
}

/// A plain end's class for the ledge ([`on_tangent_plane`]), read once per end when the plan is
/// made ([`ledges`]) under the plan's budget and stop.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Ledge {
    /// The end face `F` is tangent along this side edge, over the cap's reach, to one plane `P`,
    /// square to the edge to [`corner::FLUSH`], and lies past it from the round there: the
    /// round ends on `P`, given by its unit normal out past the vertex.
    On(EdgeId, Vec3),
    /// No such end: the round ends as any other plain end.
    Not,
    /// The end's topology is of the class, but the reads of `F` neither prove nor rule out
    /// its geometry (an inversion not found, a cone not proved within the pieces' limit, or no
    /// box for the face's reach): refused by the end face, never taken as either law.
    Open(FaceId),
}

/// The ledge class of the plain end of `e` at each vertex of `plan` where one round ends
/// alone ([`tangent_class`]), each read once.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
pub(crate) fn ledges(
    body: &Brep,
    plan: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(VertexId, EdgeId, Ledge)>, SurfaceError> {
    let mut out = Vec::new();
    for c in plan.corners() {
        let &[e] = c.blended() else {
            continue;
        };
        let class = tangent_class(body, plan, c.vertex(), e, c.others(), budget, stop)?;
        if class != Ledge::Not {
            out.push((c.vertex(), e, class));
        }
    }
    Ok(out)
}

/// The side edge along which a plain end's end face `F` is tangent to the plane `P` through
/// `v` square to `e`, curving away past `P` from the round ([`on_tangent_plane`]'s class).
///
/// Read from `F`'s surface as it is stored, whatever its kind (row `PF6272`), so a cylinder and
/// its exact NURBS image answer alike; no surface is recognized as another kind. The topology
/// first: the side edge `L` a line of `F` in `P`, on a support `F` meets sharply at `v`, and
/// `F`'s trace on the other support leaving on the wall's open side. Then `F`'s geometry over
/// the cap's reach, the ball about `v` holding the cap's triangle (its farthest foot), or the
/// whole face where the plan has no cap at `v`:
///
/// - **tangent along `L`** ([`tangent_along`]): over pieces of `L`'s pcurve on `F`, `F`'s
///   normals proved within an angle of `P`'s whose tilt across the reach stays within the
///   resolution;
/// - **past `P`** ([`past_plane`]): over cells of `F` in the reach, no point proved back
///   through `P` toward the round by more than the resolution, and some point proved past it
///   by more (an exact plane's NURBS image, within the resolution of `P` everywhere, is no
///   such end: the cut by it is the cap's plane already).
///
/// Every bound is in the resolution, over the reach the cap needs: how long the side edge
/// runs on past the reach does not change the class (t2 1221zzSF). A read neither proves nor
/// rules out is [`Ledge::Open`].
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
fn tangent_class(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Ledge, SurfaceError> {
    // a concave edge's blend adds material, and `F` is what bounds it: past `P` there is open
    // space up to `F`, which the fill takes (row PF7308)
    if corner::planned_of(plan, e).map(crate::Planned::bend) == Some(Bend::Concave) {
        return Ok(Ledge::Not);
    }
    let tol = body.resolution().approx().mm();
    let Some((end, supports)) = plain_end(body, e, others) else {
        return Ok(Ledge::Not);
    };
    let (Some(face), Some(leave), Some(vertex)) =
        (body.face(end), leaving(body, e, v), body.vertex(v))
    else {
        return Ok(Ledge::Not);
    };
    // perf: an exact plane is within the resolution of P wherever it is tangent to it, so
    // `past_plane` would answer no ledge: not read (the same class, without the cap's build)
    if matches!(face.surface(), Surface::Plane(_)) {
        return Ok(Ledge::Not);
    }
    let out = -leave;
    let point = vertex.point();
    // the side edge: a line of F in P, on a support with a sharp edge there, the support's
    // normal at the vertex off P's (a support F runs on from smoothly, an earlier round's
    // tangent face, is no such end: the round ends on F as before)
    let in_plane = |y: EdgeId| {
        body.edge(y).is_some_and(|g| {
            is_line(g, tol)
                && g.fins().any(|f| f.face == end)
                && leaving(body, y, v).is_some_and(|d| d.dot(out).abs() <= corner::FLUSH)
        })
    };
    let Some(junction) = others.iter().copied().find(|&y| in_plane(y)) else {
        return Ok(Ledge::Not);
    };
    let mut wall = None;
    for f in body
        .edge(junction)
        .into_iter()
        .flat_map(|g| g.fins().map(|f| f.face))
    {
        if !supports.contains(&f) {
            continue;
        }
        match tangent_outward_by(body, f, v, None, budget, stop)? {
            Some(m) if m.cross(out).length() > corner::FLUSH => wall = Some(f),
            Some(_) => {}
            None => return Ok(Ledge::Open(end)),
        }
    }
    let Some(wall) = wall else {
        return Ok(Ledge::Not);
    };
    // and F leaves the other support `S` on the wall's open side: the trace of F on `S` at the
    // vertex, F's other edge there, runs away from the round's side of the wall. Where it runs
    // into that side, F is a wall standing across `S`'s strip the round runs on (a boss over a
    // top face, an arc cut into a plate), and the round runs on to it as before
    let Some(other) = supports.into_iter().find(|&f| f != wall) else {
        return Ok(Ledge::Not);
    };
    let Some(trace) = others.iter().copied().find(|&y| {
        y != junction
            && body
                .edge(y)
                .is_some_and(|g| g.fins().any(|f| f.face == other))
    }) else {
        return Ok(Ledge::Not);
    };
    let Some(open) = tangent_outward_by(body, wall, v, None, budget, stop)? else {
        return Ok(Ledge::Open(end));
    };
    if leaving(body, trace, v).is_none_or(|d| d.dot(open) <= 0.0) {
        return Ok(Ledge::Not);
    }
    // `P`: F's own tangent plane holding the side edge's line, square to `e` to FLUSH only (row
    // PF6378): F's normal at the vertex less its part along that line, out past the vertex.
    // This is the tangent-plane cap's zero-tilt case only: t2 zzLY B rules the end law is the
    // cap on that plane at any tilt, with no FLUSH or angle selection between laws; row PF6136
    // replaces this comparison
    let (Some(normal), Some(line)) = (
        tangent_outward_by(body, end, v, Some(junction), budget, stop)?,
        leaving(body, junction, v),
    ) else {
        return Ok(Ledge::Open(end));
    };
    let Some(n) = (normal - line * normal.dot(line)).normalized() else {
        return Ok(Ledge::Open(end));
    };
    let n = n.as_vec();
    if n.cross(out).length() > corner::FLUSH {
        return Ok(Ledge::Not);
    }
    let out = if n.dot(out) < 0.0 { -n } else { n };
    // the reach: the ball about the vertex holding the cap's triangle. Where the plan has no
    // cap there, the whole face: a face proved within the resolution of `P` over it (a plane's
    // exact NURBS image) is no ledge and ends as any plain end; one of the class is refused by
    // its end face ([`on_tangent_plane`], no cap to build), as is one the reads leave open
    let s = face.surface();
    let rho = if let Some(cap) = corner::cap(body, plan, v, e) {
        cap.spokes
            .iter()
            .map(|s| (s.foot - point).length())
            .fold(0.0, f64::max)
    } else {
        let Some(bx) = face.uv_box().and_then(|uv| s.box_over(uv)) else {
            return Ok(Ledge::Open(end));
        };
        let (lo, hi) = (bx.min(), bx.max());
        Vec3::new(
            (point.x - lo.x).abs().max((hi.x - point.x).abs()),
            (point.y - lo.y).abs().max((hi.y - point.y).abs()),
            (point.z - lo.z).abs().max((hi.z - point.z).abs()),
        )
        .length()
    };
    let reach = Reach {
        o: point,
        out,
        rho,
        tol,
    };
    let Some((pcurve, over)) = face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| u.edge().id() == junction)
        .find_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, interval } => Some((curve.clone(), *interval)),
            UseGeom::Point(_) => None,
        })
    else {
        return Ok(Ledge::Open(end));
    };
    let along = tangent_along(s, &pcurve, [over.min(), over.max()], reach, budget, stop)?;
    let past = match along {
        Reading::Holds => match face.uv_box() {
            Some(uv) => {
                let mut sides = face.cell_sides();
                past_plane(s, uv, &mut |c| sides.side_of(c), reach, budget, stop)?
            }
            None => Reading::Open,
        },
        other => other,
    };
    Ok(match past {
        Reading::Holds => Ledge::On(junction, out),
        Reading::Fails => Ledge::Not,
        Reading::Open => Ledge::Open(end),
    })
}

/// The frame a ledge's geometry is read in: the cap's plane `P` through `o`, `out` its unit
/// normal pointing past it away from the round, the cap's reach `rho` about `o` and the
/// resolution `tol`.
#[derive(Debug, Clone, Copy)]
struct Reach {
    o: Point3,
    out: Vec3,
    rho: f64,
    tol: f64,
}

impl Reach {
    /// The distances from `o` to the points of the box `b`, rounded outward.
    fn distance(&self, b: &Extent3d) -> Ivl {
        let (lo, hi) = (b.min(), b.max());
        let square = |lo: f64, hi: f64, o: f64| {
            let d = Ivl::new(lo, hi) - Ivl::from(o);
            let d = Ivl::new(d.mig(), d.mag());
            d * d
        };
        (square(lo.x, hi.x, self.o.x) + square(lo.y, hi.y, self.o.y) + square(lo.z, hi.z, self.o.z))
            .sqrt()
    }

    /// Whether the box `b` may come within the reach of `o`: `false` proves that no point of
    /// it does. `true` proves nothing: the box's nearest corner need not be a point of what it
    /// encloses ([`Self::holds`]).
    fn meets(&self, b: &Extent3d) -> bool {
        !(self.distance(b).lo > self.rho)
    }

    /// Whether every point of the box `b` is proved within the reach.
    fn holds(&self, b: &Extent3d) -> bool {
        self.distance(b).hi <= self.rho
    }

    /// The signed distances from `P` of the points of `s` over `cell`, rounded outward, and
    /// the most they vary over it along each of its sides.
    fn past(&self, s: &Surface, cell: Extent2d) -> Option<(Ivl, [f64; 2])> {
        let [x, y, z] = [
            (self.o.x, self.out.x),
            (self.o.y, self.out.y),
            (self.o.z, self.out.z),
        ]
        .map(|(o, n)| Ivl::from(o) * Ivl::from(n));
        let (a, w) = (s.along(self.out, cell)?, cell.size());
        let h = a.range - (x + y + z);
        h.is_finite()
            .then(|| (h, [a.du.mag() * w.x, a.dv.mag() * w.y]))
    }

    /// Whether some point of `s` is proved within the reach: all of a piece, by its image's
    /// box `image`, or one parameter pair of it, by the image of `at`, a box about that pair
    /// alone (its three coordinates then go together, as those of a larger box need not).
    fn shows(&self, s: &Surface, image: Option<&Extent3d>, at: Option<Extent2d>) -> bool {
        image.is_some_and(|b| self.holds(b))
            || at
                .and_then(|at| s.box_over(at))
                .is_some_and(|b| self.holds(&b))
    }
}

/// What a read of the ledge's geometry proved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reading {
    /// The condition holds over the reach.
    Holds,
    /// It is proved not to hold somewhere in the reach.
    Fails,
    /// Neither, within the pieces' limit.
    Open,
}

/// The most times a piece of the side edge, or a cell of the face no larger than the reach, is
/// halved.
const HALVINGS: usize = 24;

/// The most pieces, or cells, one read takes before it is left open. The halvings' limit
/// bounds a cell's depth, not its siblings, and a cell larger than the reach is halved
/// uncounted: where the enclosures do not shrink, or the region decides no cell, the cells
/// would run to `2^24` and past it, and a caller's budget may be unlimited.
const PIECES: usize = 1 << 16;

/// Whether `s` is tangent to the plane `P` of `r` along the side edge's pcurve `pcurve` over
/// `t` (where it lies in the reach), to the resolution over the reach.
///
/// Each piece's normals lie in a cone proved over the pcurve's uv enclosure
/// ([`Surface::normal_cone_over`]). A tangent plane tilted by `theta` off `P` along the edge
/// stands `sin theta` per unit off `P` across it, so over the reach `rho` the cap's plane and
/// `F`'s tangent plane part by at most `rho sin theta`: the piece holds where that is within
/// the resolution at the cone's widest, fails where it is past it at the cone's narrowest and
/// a point of the edge on it is proved within the reach ([`Reach::shows`]), and is halved
/// otherwise. Pieces whose image lies past the reach are not read. Past [`PIECES`] pieces the
/// read is left open.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` (one unit per piece) runs out,
/// [`SurfaceError::Stopped`] when `stop` is set.
fn tangent_along(
    s: &Surface,
    pcurve: &Curve2,
    [t0, t1]: [f64; 2],
    r: Reach,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reading, SurfaceError> {
    // the rounding of the angle read (its atan2 and the cone's own half angle are proved;
    // the products here are a few units of rounding each)
    let slack = 16.0 * f64::EPSILON;
    let mut stack = vec![(t0, t1, 0_usize)];
    let mut open = false;
    let mut read_so_far = 0_usize;
    while let Some((a, b, depth)) = stack.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        if read_so_far == PIECES {
            return Ok(Reading::Open);
        }
        read_so_far += 1;
        let m = 0.5 * (a + b);
        let splits = m > a && m < b;
        let p = pcurve.enclose_over(a, b);
        let read = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi).and_then(|uv| {
            let image = s.box_over(uv);
            if image.is_some_and(|bx| !r.meets(&bx)) {
                return Some(Reading::Holds);
            }
            let (axis, half) = s.normal_cone_over(uv)?;
            let n = axis.normalized()?.as_vec();
            // the cone's axis off the line of `out`, unsigned
            let theta = fmath::atan2(n.cross(r.out).length(), n.dot(r.out).abs());
            let wide = (theta + half).min(core::f64::consts::FRAC_PI_2) + slack;
            let narrow = theta - half - slack;
            // the edge's point at the piece's middle
            let middle = || {
                let q = pcurve.enclose_over(m, m.next_up());
                Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi).filter(|_| splits)
            };
            Some(if r.rho * fmath::sin(wide) <= r.tol {
                Reading::Holds
            } else if narrow > 0.0
                && r.rho * fmath::sin(narrow) > r.tol
                && r.shows(s, image.as_ref(), middle())
            {
                Reading::Fails
            } else {
                Reading::Open
            })
        });
        match read {
            Some(Reading::Holds) => {}
            Some(Reading::Fails) => return Ok(Reading::Fails),
            _ if depth < HALVINGS && splits => {
                stack.push((a, m, depth + 1));
                stack.push((m, b, depth + 1));
            }
            _ => open = true,
        }
    }
    Ok(if open { Reading::Open } else { Reading::Holds })
}

/// Whether `s` over the face's uv box `uv` lies past the plane `P` of `r` within its reach:
/// no point of the face proved back through `P` toward the round by more than the resolution,
/// and some point proved past it by more.
///
/// Each cell's signed distance from `P` is enclosed ([`Surface::range_along`], second order
/// in the cell's size where the face is seen along its normal, as beside a tangent edge).
/// `side` tells a cell's place in the face's region: a cell `Outside` holds no point of the
/// face and is not read; only a cell wholly `Inside` proves a point of the face back through
/// `P` or past it; one the region does not decide is halved. A cell whose image lies past the
/// reach is not read, but one kept may still hold no point in the reach (its image's box is
/// larger than its image): a cell wholly on one side of `P` decides only where the image of
/// all of it, or of its middle, is proved within the reach ([`Reach::shows`]), and is halved
/// otherwise.
///
/// The halvings are counted from the reach's size, not the face's: a cell whose image is
/// larger than the reach's ball is halved uncounted. Beside a tangent edge a cell `w` across
/// it is enclosed to about `3 w^2 / 8 R` back through `P` (`R` the face's radius there), so
/// it is decided once `w` is some `sqrt(8 R tol / 3)`; counted from the face's own box, a face
/// large beside the reach ran out of halvings short of that (a boss's whole turn, 0.018 a
/// cell for a radius of 12 and a round of 0.5) and was left open. Past [`PIECES`] cells the
/// read is left open.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` (one unit per cell) runs out,
/// [`SurfaceError::Stopped`] when `stop` is set.
fn past_plane(
    s: &Surface,
    uv: Extent2d,
    side: &mut dyn FnMut(Extent2d) -> Option<scx_brep::UvSide>,
    r: Reach,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reading, SurfaceError> {
    let size = uv.size();
    let mut stack = vec![(uv, 0_usize)];
    // a point of the face proved past `P` by more than the resolution, in the reach; a cell
    // left at the halvings' limit that may hold one; one there that may hold a point back
    // through `P`
    let (mut past, mut above, mut open) = (false, false, false);
    let mut read_so_far = 0_usize;
    while let Some((cell, depth)) = stack.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        if read_so_far == PIECES {
            return Ok(Reading::Open);
        }
        read_so_far += 1;
        let image = s.box_over(cell);
        if image.is_some_and(|bx| !r.meets(&bx)) {
            continue;
        }
        // a cell larger than the reach's ball does not count toward the limit; one with no
        // finite box does
        let larger = image.is_some_and(|bx| {
            let d = (bx.max() - bx.min()).length();
            d.is_finite() && d > 2.0 * r.rho
        });
        let deeper = if larger { depth } else { depth + 1 };
        let place = side(cell);
        if place == Some(scx_brep::UvSide::Outside) {
            continue;
        }
        // whether the cell holds a point of the face in the reach
        let shown = || {
            let m = cell.mid();
            place == Some(scx_brep::UvSide::Inside)
                && r.shows(s, image.as_ref(), Extent2d::from_bounds(m.x, m.y, m.x, m.y))
        };
        // whether the cell needs halving: `None` when it is decided, `Some(true)` when a
        // point of it may lie back through `P`, `Some(false)` when only the search for a
        // point past `P` would go on in it
        let read = r.past(s, cell);
        let halve = match read {
            Some((h, _)) if h.hi < -r.tol && shown() => return Ok(Reading::Fails),
            Some((h, _)) if h.lo < -r.tol => Some(true),
            Some((h, _)) if past || h.hi <= r.tol => None,
            Some((h, _)) if h.lo > r.tol && shown() => {
                past = true;
                None
            }
            Some(_) => Some(false),
            None => Some(true),
        };
        let Some(needed) = halve else {
            continue;
        };
        let w = cell.size();
        let (lo, hi) = (cell.min(), cell.max());
        // a cell across a level of the resolution, its distance from `P` varying by more than
        // that, is halved on the side it varies more along (beside a tangent edge the side
        // across it, however long the edge); any other, whose place in the reach or the region
        // is what is open, on the side longer against the box's own
        let across = match read {
            Some((h, [du, dv]))
                if du + dv > r.tol && !(h.lo > r.tol || h.hi < -r.tol) && du != dv =>
            {
                dv > du
            }
            _ => w.y * size.x > w.x * size.y,
        };
        let halves = if across {
            let m = 0.5 * (lo.y + hi.y);
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m),
                Extent2d::from_bounds(lo.x, m, hi.x, hi.y),
            ]
        } else {
            let m = 0.5 * (lo.x + hi.x);
            [
                Extent2d::from_bounds(lo.x, lo.y, m, hi.y),
                Extent2d::from_bounds(m, lo.y, hi.x, hi.y),
            ]
        };
        match halves {
            [Some(a), Some(b)] if depth < HALVINGS && a != cell && b != cell => {
                stack.push((a, deeper));
                stack.push((b, deeper));
            }
            _ if needed => open = true,
            _ => above = true,
        }
    }
    Ok(if open {
        Reading::Open
    } else if past {
        Reading::Holds
    } else if above {
        // perhaps past `P` somewhere, which no cell could prove
        Reading::Open
    } else {
        // within the resolution of `P` over the whole reach: `P` itself, no curved end
        Reading::Fails
    })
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

/// Of the two end faces at an end, one edge between them or faces (row `PF6777`), a curved
/// one whose surface holds the whole side edge on the other (the pin's `face_holds_edge`: its
/// coincidence check of that edge on the face's surface continued past the face). `None` where
/// both are planes or neither curved one holds it.
///
/// The check is [`curve_on_surface`] over the face's uv box grown to the feet of the edge's
/// ends, so it reaches the surface past the face: an exact answer (proved, or every event
/// isolated near), not a sampled one. A check that fails (a defect in the isolation) answers no
/// hold: the free cap's end, as before.
///
/// # Errors
///
/// [`PlanError::Exhausted`] and [`PlanError::Stopped`].
fn holding_end_face(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, PlanError> {
    let Some((middle, ends)) = corner::end_faces(body, others, supports) else {
        return Ok(None);
    };
    let side_on = |g: FaceId| {
        others.iter().copied().find(|&y| {
            !middle.contains(&y)
                && body
                    .edge(y)
                    .is_some_and(|y| y.fins().any(|fin| fin.face == g))
        })
    };
    let res = body.resolution();
    for (f, g) in [(ends[0], ends[1]), (ends[1], ends[0])] {
        let (Some(face), Some(side)) = (body.face(f), side_on(g).and_then(|y| body.edge(y))) else {
            continue;
        };
        let s = face.surface();
        let EdgeShape::Curve { curve, interval } = side.shape() else {
            continue;
        };
        if matches!(s, Surface::Plane(_)) {
            continue;
        }
        let Some(uv_box) = face.uv_box() else {
            continue;
        };
        let mut hull = Hull2d::EMPTY;
        hull.add_extent(uv_box);
        let mut reached = true;
        for p in [side.start().point(), side.end().point()] {
            match s.invert(p, None, Some(&uv_box), budget, stop) {
                Ok(foot) => hull.add(foot.into_foot().at),
                Err(SurfaceError::Exhausted(x)) => {
                    return Err(PlanError::Exhausted(x));
                }
                Err(SurfaceError::Stopped) => return Err(PlanError::Stopped),
                Err(_) => reached = false,
            }
        }
        let (true, Some(over)) = (reached, hull.finish()) else {
            continue;
        };
        match curve_on_surface(curve, interval, s, &over, res, budget, stop) {
            Ok(OnSurface::Proved(_) | OnSurface::Isolated(_)) => return Ok(Some(f)),
            Err(SurfaceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(PlanError::Stopped),
            Ok(_) | Err(_) => {}
        }
    }
    Ok(None)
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
    // at a round between nets (row PF6955) an end face's plane is its tangent plane at `v`, a
    // net's as a plane's own: the choice asks each face's normal there, as the pin's does
    let net = net_round(body, e, supports);
    let planar = |f: FaceId| is_plane(body, f) || (net && normal_at(body, f, v).is_some());
    if net && tangency_open(body, (v, e), supports, ends) {
        return None;
    }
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
                    outward_at(body, f, v)
                }
            });
            let on = straight
                .then(|| end_plane(body, plan, (v, e), middle, supports, ends, normals))
                .flatten()?;
            return (on.face != curved).then_some(Walls::Plane(on));
        }
        [false, false] => return None,
    }
    let normals = ends.map(|f| outward_at(body, f, v));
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
    // perf: one inversion, only at a crowded end beside a curved end face (row LB54)
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    tangent_outward_by(body, f, v, side, &mut budget, &stop)
        .ok()
        .flatten()
}

/// [`tangent_outward`] under the caller's `budget` and `stop` (row `PF6272`): `Ok(None)` where
/// the foot is not found or no normal is read there.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
fn tangent_outward_by(
    body: &Brep,
    f: FaceId,
    v: VertexId,
    side: Option<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, SurfaceError> {
    let (Some(face), Some(vertex)) = (body.face(f), body.vertex(v)) else {
        return Ok(None);
    };
    let at = vertex.point();
    let s = face.surface();
    let tol = body.resolution().approx().mm();
    let near = match s {
        Surface::Cone(c) if (c.pole().point - at).length() <= tol => {
            let Some(g) = side.and_then(|y| body.edge(y)) else {
                return Ok(None);
            };
            let chord = (g.end().point() - g.start().point()).length();
            let Some(d) = leaving(body, g.id(), v) else {
                return Ok(None);
            };
            at + d * chord
        }
        _ => at,
    };
    let foot = match s.invert(near, None, None, budget, stop) {
        Ok(found) => found.into_foot(),
        Err(SurfaceError::Exhausted(x)) => return Err(SurfaceError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(SurfaceError::Stopped),
        Err(_) => return Ok(None),
    };
    if (s.point(foot.at) - near).length() > tol {
        return Ok(None);
    }
    let Some(n) = s.normal(foot.at, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let n = n.as_vec();
    Ok(Some(if face.shell(FaceSide::Front).region().is_solid() {
        -n
    } else {
        n
    }))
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
/// **Reached on the face** (row PF7168). The face is taken only where the rail on the other
/// support reaches its plane on that support: where the other side edge ends beyond the plane.
/// Where it ends short of the plane (both end faces lean in over the round), the rail leaves its
/// support across that edge first and the plane closes nothing. Then no end face's plane closes
/// the end: with faces between the two the cap is on the plane through both side edges
/// ([`side_lines`]), as where a side edge leaves by less than the tangency.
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
    let net = net_round(body, e, supports);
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
        let on = outward_at(body, s, v)?;
        *sharp = on.cross(n).length() > corner::PIN_TANGENCY_SIN;
        // a side within the pin's tangency bends as the round does (the doc's "one cliff"),
        // whatever the sign of its near-zero bend: a tangent side reads zero, its sign the
        // rounding's (row PF3160)
        let across = into_side(body, s, side, v, net)?.dot(n);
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
        let first = (f0, normals[0], taus[0], outward_at(body, s0, v)?);
        let second = (f1, normals[1], taus[1], outward_at(body, s1, v)?);
        for ((face, n, tau, landing), (under, back, along, wall)) in
            [(first, second), (second, first)]
        {
            if (n - out).length() < 64. * f64::EPSILON
                && (along - out).length() < 64. * f64::EPSILON
                && (back + landing).length() < 64. * f64::EPSILON
                && (tau - wall).length() < 64. * f64::EPSILON
                && (net || (is_plane(body, under) && is_plane(body, face)))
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
    let (face, n, along, other) = if on_first {
        (f0, normals[0], a, taus[1])
    } else {
        (f1, normals[1], b, taus[0])
    };
    // the other side edge ends short of the plane: the rail leaves its support before it. The
    // sign is no rounding's, for the edge leaves the plane by more than the tangency (`leaves`)
    if (n.dot(other) > 0.0) != (along > 0.0) {
        return None;
    }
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
    proved_by(body, e, cap, cap.on.is_some())
}

/// [`proved`], `bounded` whether a face is proved clear within its edges too: a cap on an end
/// face's plane, which another end face's surface crosses past the face.
fn proved_by(body: &Brep, e: EdgeId, cap: &Cap, bounded: bool) -> bool {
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
        None => !chained && clear(body, &tri, bounded),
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
        || (bounded && (tri.clear_of_face(f, bx) || tri.clear_of_flat_net(f)))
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

/// The most cells [`cut_cells`] makes, so that most of [`CELLS`] is left to halve them with.
const CUT_CELLS: usize = CELLS / 4;

/// The box `uv` cut at each of `cuts` (the axis, 0 or 1, and the parameter there) strictly inside
/// it, by cells that together cover all of it. `None` where it has no area, or as soon as the cuts
/// read make more than [`CUT_CELLS`] cells: the box is then taken whole.
fn cut_cells(uv: Extent2d, cuts: impl IntoIterator<Item = (usize, f64)>) -> Option<Vec<Extent2d>> {
    let mut lines = [[uv.x_min(), uv.x_max()], [uv.y_min(), uv.y_max()]].map(Vec::from);
    if !lines.iter().all(|line| line.is_sorted_by(|a, b| a < b)) {
        return None;
    }
    for (k, at) in cuts {
        let line = lines.get_mut(k)?;
        // the end lines are never passed, and a NaN is before them all
        let i = line.partition_point(|&x| x < at);
        if i == 0 || line.get(i).is_none_or(|&x| x <= at) {
            continue;
        }
        line.insert(i, at);
        if lines.iter().map(|line| line.len() - 1).product::<usize>() > CUT_CELLS {
            return None;
        }
    }
    let [us, vs] = &lines;
    let mut cells = Vec::with_capacity(CUT_CELLS);
    for u in us.windows(2) {
        for v in vs.windows(2) {
            let (&[u0, u1], &[v0, v1]) = (u, v) else {
                return None;
            };
            cells.push(Extent2d::from_bounds(u0, v0, u1, v1)?);
        }
    }
    Some(cells)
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
        .find(|c| c.chain().links().iter().any(|l| l.covers(e)))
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
            Surface::Nurbs(_) => {
                let Some(uv) = uv else {
                    return false;
                };
                let (true, Some(pts)) = (in_domain(s, uv), hull_of(s)) else {
                    return false;
                };
                if s.normal(uv.mid(), [Approach::Above; 2])
                    .is_some_and(|m| self.parted(m.as_vec(), &pts))
                {
                    return true;
                }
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

    /// Whether a plane of unit normal `m` parts the triangle from the points `hull` of a net of
    /// positive weights (row `PF6955`): the net lies in its points' hull, so in the triangle's
    /// plane it stays across a line from the open triangle, but for the tolerance measured in
    /// that plane, as [`Self::line_clear`] measures a plane's line. `false` for `m` along the
    /// triangle's own normal, which parts nothing in its plane.
    fn parted(&self, m: Vec3, hull: &[Point3]) -> bool {
        let across = m.cross(self.n).length();
        if !(across > ALONG) {
            return false;
        }
        let span = |points: &[Point3]| {
            points
                .iter()
                .map(|&q| (q - self.o).dot(m))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
                    (a.min(x), b.max(x))
                })
        };
        let (lo, hi) = span(&[self.o, self.feet[0], self.feet[1]]);
        let (a, b) = span(hull);
        let slack = self.tol * across;
        b <= lo + slack || a >= hi - slack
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
    /// unproved by its halves, which straddle the line to the last: the closed forms of
    /// [`Self::clear_of`] take the analytic ones, and where the line is an edge of the face on an
    /// iso line of its surface (a cylinder's NURBS image beside the wall it is tangent to, row
    /// PF6773) the cells are cut beside it first ([`Self::beside_edges`]).
    fn clear_over_cells(&self, f: scx_brep::Face<'_>) -> bool {
        let Some(uv) = f.uv_box() else {
            return false;
        };
        let s = f.surface();
        let grow = f.accuracy().map_or(0.0, |x| x.length().mm());
        let mut cells = cut_cells(uv, self.beside_edges(f, uv)).unwrap_or_else(|| vec![uv]);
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

    /// Where to cut the uv box `uv` of face `f` (the axis, 0 or 1, and the parameter): either side
    /// of each iso line an edge of `f` near the triangle runs along, so that the strip holding the
    /// line casts a shadow narrower than the tolerance and the cells beside it lie on one side of
    /// the edge. Where a cut falls decides nothing by itself: every cell is proved as any other.
    fn beside_edges<'a>(
        &'a self,
        f: scx_brep::Face<'a>,
        uv: Extent2d,
    ) -> impl Iterator<Item = (usize, f64)> + 'a {
        let s = f.surface();
        let near = Extent3d::hull([self.o, self.feet[0], self.feet[1]]);
        let sides = [uv.size().x, uv.size().y];
        f.loops()
            .flat_map(scx_brep::Loop::uses)
            .filter(move |u| {
                near.zip(u.edge().bounding_box())
                    .is_none_or(|(a, b)| a.intersect(b).is_some())
            })
            .filter_map(|u| match u.geom() {
                UseGeom::Pcurve { curve, interval } => Some((curve, interval)),
                UseGeom::Point(_) => None,
            })
            .flat_map(move |(curve, interval)| {
                let on = curve.enclose_over(interval.min(), interval.max());
                let at = curve.point(interval.mid());
                let axes = [
                    (on.x, sides[0], Vec2::new(1.0, 0.0)),
                    (on.y, sides[1], Vec2::new(0.0, 1.0)),
                ];
                axes.into_iter()
                    .enumerate()
                    // an iso line, to the rounding of a pcurve
                    .filter(|(_, (x, side, _))| x.hi - x.lo <= 1e-9 * side)
                    .flat_map(move |(k, (x, side, along))| {
                        let h = 1e-6 * side;
                        let speed = s.point(at + along * h).distance(s.point(at)) / h;
                        let step = 0.25 * self.tol / speed;
                        [(k, x.lo - step), (k, x.hi + step)]
                    })
            })
    }

    /// Whether the net face `f`, lying along a plane ([`near_plane`]), misses the open triangle by
    /// its edges (row `PF6955`): no point of the face lies deeper in the triangle than the
    /// tolerance.
    ///
    /// Take the net's plane `P` with unit normal `m`, the net within `off` of it, and `K` the part
    /// within `off` of `P` of the triangle drawn in by the tolerance: convex, and holding every
    /// point the face can share with that triangle. Project both along `m` onto `P`.
    /// - The face's normals over its uv box all lean to one side of `P`
    ///   ([`Surface::normal_cone_over`]), so the projection keeps the face's inside open and its
    ///   sense everywhere: a point off the rim's image has as many points of the face over it as
    ///   the rim winds about it.
    /// - The rim is its uses' images on the net and, where one image ends off the next's start,
    ///   the net between. Each piece is proved apart from `K` by a line with its chord on the
    ///   same side, so that count is one over all of `K`, and is read at `K`'s middle by the
    ///   chords, which turn about it as the pieces do.
    /// - An image is held by its edge's curve grown by the use's record and the edge's together,
    ///   whichever of them states the bound, and by its own two ends, read on the net: so nothing
    ///   is asked of the vertices' points or records. The curve is its own chord within a small
    ///   part of the tolerance, or else its box.
    ///
    /// Count zero is clear. It asks no foot of a point on the net, and nothing of the angle the
    /// two planes make: a net all but along the triangle's plane is taken at its own crossing. One
    /// within the tolerance of the whole triangle stands on it, and `K` is then all of it. `false`
    /// where a step is not proved: the cells decide.
    fn clear_of_flat_net(&self, f: scx_brep::Face<'_>) -> bool {
        let (Some((at, m, off)), Some(uv)) = (near_plane(f, self.tol), f.uv_box()) else {
            return false;
        };
        let Some((axis, half)) = f.surface().normal_cone_over(uv) else {
            return false;
        };
        if !(axis.dot(m).abs() > axis.length() * (fmath::sin(half) + 1e-9)) {
            return false;
        }
        let mut k = self.corners().to_vec();
        for (a, b, c) in sides(self.corners()) {
            let inward = side_of(a, b, c).signum();
            if inward == 0.0 {
                return false;
            }
            k = clipped(&k, |p| inward * side_of(a, b, p) - self.tol);
        }
        let Some(hull) = hull_of(f.surface()) else {
            return false;
        };
        let size = [at, self.o, self.feet[0], self.feet[1]]
            .iter()
            .chain(&hull)
            .map(|q| q.to_vec().length())
            .fold(0.0, f64::max);
        let round = 64.0 * f64::EPSILON * size;
        let height = |[x, y]: [f64; 2]| (self.o + self.u * x + self.w * y - at).dot(m);
        if k.iter().any(|&p| height(p).abs() > off + self.tol) {
            let reach = off + self.tol * m.cross(self.n).length() + round;
            k = clipped(&k, |p| reach - height(p));
            k = clipped(&k, |p| reach + height(p));
        }
        if k.is_empty() {
            return true;
        }
        // the axes of `P`: the first across the triangle's normal where the planes differ
        let Some(u) = [m.cross(self.n), m.cross(self.u)]
            .into_iter()
            .find(|d| d.length() > 0.5)
            .and_then(Vec3::normalized)
            .map(Vec3::from)
        else {
            return false;
        };
        let w = m.cross(u);
        let onto = |q: Point3| [(q - self.o).dot(u), (q - self.o).dot(w)];
        let k: Vec<_> = k
            .iter()
            .map(|p| onto(self.o + self.u * p[0] + self.w * p[1]))
            .collect();
        let part = 1.0 / k.len() as f64;
        let mid = k
            .iter()
            .fold([0.0; 2], |s, p| [s[0] + p[0] * part, s[1] + p[1] * part]);
        let turn_of = |a: Point3, b: Point3| {
            let [a, b] = [a, b].map(|q| {
                let q = onto(q);
                [q[0] - mid[0], q[1] - mid[1]]
            });
            fmath::atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1])
        };
        let mut turn = 0.0;
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            let (Some([a, b]), Some([next, _])) = (image_ends(&u), image_ends(&u.next())) else {
                return false;
            };
            let [from, to] = [a, b].map(|p| f.surface().point(p));
            // how far the image may stray from what is read of its edge's curve
            let Some((held, stray)) = self.curve_held(u.edge()) else {
                return false;
            };
            let by = |r: Option<&scx_num::cert::Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
            let gap = stray + by(u.bound()) + by(u.edge().accuracy()) + round;
            let held: Vec<_> = held.into_iter().chain([from, to]).map(onto).collect();
            if !split_by_line(&k, &held, gap) {
                return false;
            }
            turn += turn_of(from, to);
            if b != next {
                let start = f.surface().point(next);
                let Some(over) = Extent2d::from_bounds(
                    b.x.min(next.x),
                    b.y.min(next.y),
                    b.x.max(next.x),
                    b.y.max(next.y),
                )
                .and_then(|x| f.surface().box_over(x)) else {
                    return false;
                };
                let over: Vec<_> = over
                    .corners()
                    .into_iter()
                    .chain([to, start])
                    .map(onto)
                    .collect();
                if !split_by_line(&k, &over, round) {
                    return false;
                }
                turn += turn_of(to, start);
            }
        }
        // a whole number of turns, a turn or more unless none
        turn.abs() < 1.0
    }

    /// Points whose hull holds the curve of edge `g` but for the distance returned with them: its
    /// two ends where it is all but straight, else its box's corners. `None` for an edge with no
    /// curve or no box.
    fn curve_held(&self, g: scx_brep::Edge<'_>) -> Option<(Vec<Point3>, f64)> {
        let EdgeShape::Curve { curve, interval } = g.shape() else {
            return None;
        };
        let bow = self.tol / 64.0;
        if is_line(g, bow) {
            // off the line by up to `bow`, and past an end by as much
            let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
            return Some((ends.to_vec(), 2.0 * bow));
        }
        Some((g.curve_box()?.corners().to_vec(), 0.0))
    }

    /// Whether the plane face `f` misses the open triangle, in the box `bx`, by its edges (row
    /// `PF922`): none of them meets the open triangle, so the part of the face's plane in it lies
    /// wholly in the face or wholly off it, and a point of that part is off it. `false` for a face
    /// on any other surface.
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
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        if !self.edges_off_but(f, bx, skip) {
            return false;
        }
        let (origin, m) = (p.frame().origin(), Vec3::from(p.frame().z()));
        let dir = self.n.cross(m);
        let len2 = dir.dot(dir);
        let inside = if len2 <= ALONG * ALONG {
            Some(self.centre())
        } else {
            let b = (origin - self.o).dot(m);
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

    /// Where the point `at` of the triangle's plane (in its axes) lies against the plane face `f`;
    /// `None` where `f` is none or it is not decided.
    fn side_at(&self, f: scx_brep::Face<'_>, [x, y]: [f64; 2]) -> Option<scx_brep::UvSide> {
        let Surface::Plane(p) = f.surface() else {
            return None;
        };
        let at = self.o + self.u * x + self.w * y;
        let q = at - p.frame().origin();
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

/// Where the image of use `u` starts and ends in its surface's parameters, the loop's way round;
/// `None` for one that is a point.
fn image_ends(u: &scx_brep::Use<'_>) -> Option<[Point2; 2]> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
    Some(match u.sense() {
        Sense::Forward => [a, b],
        Sense::Reversed => [b, a],
    })
}

/// The part of the convex polygon `q` where `inside`, a function linear in the point, is not
/// negative.
fn clipped(q: &[[f64; 2]], inside: impl Fn([f64; 2]) -> f64) -> Vec<[f64; 2]> {
    let mut kept = Vec::with_capacity(q.len() + 1);
    for (&a, &b) in q.iter().zip(q.iter().cycle().skip(1)) {
        let (da, db) = (inside(a), inside(b));
        if da >= 0.0 {
            kept.push(a);
        }
        if (da >= 0.0) != (db >= 0.0) {
            let t = da / (da - db);
            kept.push([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]);
        }
    }
    kept
}

/// Whether a line parts the hulls of `p` and `q` with more than `gap` between them. Of two convex
/// polygons apart, one has a side along such a line; the lines square to a side serve a segment,
/// which has no other side.
fn split_by_line(p: &[[f64; 2]], q: &[[f64; 2]], gap: f64) -> bool {
    let across = |s: &[[f64; 2]]| -> Vec<[f64; 2]> {
        s.iter()
            .enumerate()
            .flat_map(|(i, a)| {
                s.iter()
                    .skip(i + 1)
                    .map(move |b| [b[0] - a[0], b[1] - a[1]])
            })
            .filter_map(|d| {
                let l = fmath::hypot(d[0], d[1]);
                (l > 0.0).then(|| [d[0] / l, d[1] / l])
            })
            .flat_map(|d| [d, [-d[1], d[0]]])
            .collect()
    };
    let span = |s: &[[f64; 2]], d: [f64; 2]| {
        s.iter()
            .map(|x| x[0] * d[0] + x[1] * d[1])
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            })
    };
    [p, q].into_iter().flat_map(across).any(|d| {
        let ((a, b), (x, y)) = (span(p, d), span(q, d));
        x - b > gap || a - y > gap
    })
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

    /// The NURBS patch of degrees `du`, `dv` over the unit square with control points
    /// `points(i, j)` (Bezier: one span each way).
    fn patch(du: usize, dv: usize, points: impl Fn(usize, usize) -> [f64; 3]) -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let knots = |d: usize| {
            let mut k = vec![0.0; d + 1];
            k.extend(vec![1.0; d + 1]);
            KnotVector::new(d, k).unwrap()
        };
        let net: Vec<[f64; 3]> = (0..=du)
            .flat_map(|i| (0..=dv).map(move |j| (i, j)))
            .map(|(i, j)| points(i, j))
            .collect();
        let n = NurbsSurface::new(
            knots(du),
            knots(dv),
            Net::new(du + 1, dv + 1, net).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(std::sync::Arc::new(n))
    }

    /// The cap's plane `z = 0` through the origin, the round below it, a reach of `rho` and
    /// the resolution `1e-5`.
    fn reach(rho: f64) -> Reach {
        Reach {
            o: Point3::new(0.0, 0.0, 0.0),
            out: Vec3::new(0.0, 0.0, 1.0),
            rho,
            tol: 1e-5,
        }
    }

    /// The side edge `v = 0` of a patch, `u` over `[0, 1]`.
    fn side_edge() -> Curve2 {
        use scx_num::vector2d::Vec2;
        Curve2::Line(scx_curve::Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
    }

    fn unit() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }

    fn along(s: &Surface, rho: f64) -> Reading {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        tangent_along(s, &side_edge(), [0.0, 1.0], reach(rho), &mut budget, &stop).unwrap()
    }

    fn past(s: &Surface, uv: Extent2d, rho: f64) -> Reading {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        past_plane(
            s,
            uv,
            &mut |_| Some(scx_brep::UvSide::Inside),
            reach(rho),
            &mut budget,
            &stop,
        )
        .unwrap()
    }

    /// t2 1221zzSF's graph `S(u, v) = (u, v, v^2 + u (1 - u) v)`: its side edge `v = 0` is a
    /// straight line in `P` (`z = 0`), the normals at both ends are `P`'s and the curvature
    /// across it at the vertex is 2 toward `+z`, yet at `u = 1/2` the slope across is `1/4`:
    /// the tangent plane turns along the edge, so it is no ledge (the old endpoint reading
    /// admitted it). Its `z` in Bernstein form: `v^2` is `(0, 0, 1)` in `v`, `v` is
    /// `(0, 1/2, 1)`, and `u (1 - u)` is `(0, 1/2, 0)` in `u`.
    #[test]
    fn a_tangent_plane_turning_along_the_side_edge_is_no_ledge() {
        let (c, d, e) = ([0.0, 0.0, 1.0], [0.0, 0.5, 1.0], [0.0, 0.5, 0.0]);
        let s = patch(2, 2, |i, j| {
            [i as f64 / 2.0, j as f64 / 2.0, c[j] + d[j] * e[i]]
        });
        assert_eq!(along(&s, 1.0), Reading::Fails);
    }

    /// The graph `z = v^2 (1 - 2 v)`: tangent to `P` all along `v = 0` and bending past it,
    /// but back through it past `v = 1/2` (`z(3/4) = -9/32`), within a reach of 1 of the
    /// vertex: no ledge. Within a reach of 0.4 it never comes back, and is one. Its `z` in
    /// cubic Bernstein form in `v`: `(0, 0, 1/3, -1)`.
    #[test]
    fn a_face_coming_back_through_the_plane_within_the_reach_is_no_ledge() {
        let z = [0.0, 0.0, 1.0 / 3.0, -1.0];
        let s = patch(1, 3, |i, j| [i as f64, j as f64 / 3.0, z[j]]);
        assert_eq!(along(&s, 1.0), Reading::Holds);
        assert_eq!(past(&s, unit(), 1.0), Reading::Fails);
        assert_eq!(past(&s, unit(), 0.4), Reading::Holds);
    }

    /// A plane's NURBS image in `P`, 50 by 30, read over the whole face (no cap at the end,
    /// the reach its box): tangent along the side edge, and nowhere past `P`, so no ledge.
    #[test]
    fn a_flat_nurbs_face_read_whole_is_no_ledge() {
        let s = patch(2, 2, |i, j| [25.0 * i as f64, 15.0 * j as f64, 0.0]);
        assert_eq!(along(&s, 60.0), Reading::Holds);
        assert_eq!(past(&s, unit(), 60.0), Reading::Fails);
    }

    /// The control, `z = v^2` along a side edge 1 or 1000 long (`x = l u`): a ledge either
    /// way, the reach the same; the class is read over the cap's reach, not the face's size
    /// (t2 1221zzSF: the old bound, the curvature times the face box's half diagonal squared,
    /// changed with the length). A thin strip of it (`v` up to 0.01, `z` up to `1e-4`) is
    /// one too, and one up to 0.001 (`z` up to `1e-6`, within the resolution of `P`) is not:
    /// `P` itself to the resolution, whatever the length.
    #[test]
    fn a_long_or_thin_face_is_read_over_the_reach() {
        for l in [1.0, 1000.0] {
            let s = patch(1, 2, |i, j| {
                [l * i as f64, j as f64 / 2.0, if j == 2 { 1.0 } else { 0.0 }]
            });
            assert_eq!(along(&s, 1.0), Reading::Holds, "length {l}");
            assert_eq!(past(&s, unit(), 1.0), Reading::Holds, "length {l}");
            for (w, class) in [(0.01, Reading::Holds), (0.001, Reading::Fails)] {
                let strip = Extent2d::from_bounds(0.0, 0.0, 1.0, w).unwrap();
                assert_eq!(past(&s, strip, 1.0), class, "length {l} width {w}");
            }
        }
    }

    /// A cylinder of radius `r` and height 40 tangent to `P` along its ruling at `phase` of a
    /// turn, past it from the round, its whole turn the face (a boss joined at a box's side):
    /// past `P` within a reach of 0.5 whatever the radius and wherever its seam lies (the
    /// halvings counted from the turn, not the reach, left these open; solidcraft#556).
    #[test]
    fn a_whole_turn_of_a_large_cylinder_is_read_to_the_reach() {
        use core::f64::consts::TAU;
        for r in [12.0, 60.0, 2000.0] {
            for phase in [0.0, 0.25, 0.651_057] {
                let a = TAU * phase;
                let (sin, cos) = (fmath::sin(a), fmath::cos(a));
                // the ruling at the angle `a` from `x` is the one through the origin, along `y`
                let frame = scx_num::frame::Frame::new(
                    Point3::new(0.0, 0.0, r),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(sin, 0.0, -cos),
                )
                .unwrap();
                let (radius, sense) = (scx_num::units::Length::from_mm(r), Sense::Forward);
                let s =
                    Surface::Cylinder(scx_surface::Cylinder::new(frame, radius, sense).unwrap());
                let uv = Extent2d::from_bounds(0.0, -20.0, TAU * r, 20.0).unwrap();
                assert_eq!(past(&s, uv, 0.5), Reading::Holds, "r {r} phase {phase}");
            }
        }
    }

    /// t2 1221zzWU's patch `S(u, v) = (0.8 u + v, 0.8 u - v, k v^2)`, `k = 4.35e-5`: its squared
    /// distance from the origin is `2 (0.8 u)^2 + 2 v^2 + k^2 v^4`, so within a reach `rho` of
    /// 0.675 `z <= k rho^2 / 2 = 9.91e-6`, under the resolution: `P` itself there, no ledge. The
    /// box of `[1/8, 1/4] x [1/2, 5/8]`, wholly past `P` by more than the resolution, comes
    /// within 0.671 of the origin, though every point of the cell is at least 0.721 away: no
    /// witness. Within a reach of 0.7 `z` runs up to `1.066e-5`, past the resolution, and it is a
    /// ledge. The other sign the same: `z = u^2 / 1000 - k v^2` is past `P`, and back through it
    /// by more than the resolution only farther than 0.675, so it is a ledge there and none
    /// within 0.7. The cells touching the boundary are near it, as a face's are.
    #[test]
    fn a_box_near_the_vertex_is_no_witness_of_a_point_in_the_reach() {
        let near = |c: Extent2d| {
            let (lo, hi) = (c.min(), c.max());
            let inner = lo.x > 0.0 && lo.y > 0.0 && hi.x < 1.0 && hi.y < 1.0;
            Some(if inner {
                scx_brep::UvSide::Inside
            } else {
                scx_brep::UvSide::Near
            })
        };
        for (c, k, rho, class) in [
            (0.0, 4.35e-5, 0.675, Reading::Fails),
            (0.0, 4.35e-5, 0.7, Reading::Holds),
            (1e-3, -4.35e-5, 0.675, Reading::Holds),
            (1e-3, -4.35e-5, 0.7, Reading::Fails),
        ] {
            // moved off the origin, the read is the same: the bounds are outward
            for at in [[0.0; 3], [1000.0, -700.0, 300.0]] {
                let s = patch(2, 2, |i, j| {
                    let (u, v) = (0.4 * i as f64, j as f64 / 2.0);
                    let z = if i == 2 { c } else { 0.0 } + if j == 2 { k } else { 0.0 };
                    [at[0] + u + v, at[1] + u - v, at[2] + z]
                });
                let r = Reach {
                    o: Point3::new(at[0], at[1], at[2]),
                    ..reach(rho)
                };
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let read = past_plane(&s, unit(), &mut { near }, r, &mut budget, &stop).unwrap();
                assert_eq!(read, class, "c {c} k {k} reach {rho} at {at:?}");
            }
        }
    }

    /// The tilt's witness, by the same rule: the plane `(u - v, u + v, v / 10)`, tilted off `P`
    /// all along the edge `(t, t)`, from a point 0.7071 off that line. Its image's box over the
    /// whole edge holds that point, but no point of the edge is within 0.7 of it, so nothing
    /// there fails; within 0.71 some are, and it fails.
    #[test]
    fn a_tilt_past_the_reach_is_no_failure() {
        let s = patch(1, 1, |i, j| {
            let (u, v) = (i as f64, j as f64);
            [u - v, u + v, v / 10.0]
        });
        for (rho, class) in [(0.7, Reading::Holds), (0.71, Reading::Fails)] {
            let r = Reach {
                // the edge's middle is (0.5, 0.5, 0)
                o: Point3::new(1.0, 0.0, 0.0),
                ..reach(rho)
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let read = tangent_along(&s, &side_edge(), [0.0, 1.0], r, &mut budget, &stop).unwrap();
            assert_eq!(read, class, "reach {rho}");
        }
    }

    /// A read whose cells decide nothing (a region that places no cell, on `z = v^2` past `P`)
    /// ends open at the pieces' limit under an unlimited budget, not after `2^24` cells; one
    /// under a small budget is exhausted and one stopped is stopped, neither taken as open.
    /// A reach of nothing ends too.
    #[test]
    fn a_read_that_decides_nothing_ends_open() {
        let s = patch(1, 2, |i, j| {
            [i as f64, j as f64 / 2.0, if j == 2 { 1.0 } else { 0.0 }]
        });
        let read = |rho: f64, budget: &mut Budget, stop: &Stop| {
            let side = &mut |_| Some(scx_brep::UvSide::Near);
            past_plane(&s, unit(), side, reach(rho), budget, stop)
        };
        let mut budget = Budget::unlimited();
        assert_eq!(read(1.0, &mut budget, &Stop::new()).unwrap(), Reading::Open);
        assert_eq!(budget.used(), PIECES as u64 + 1);
        for rho in [0.0, 1e-300, 1e-12] {
            let mut budget = Budget::unlimited();
            assert_ne!(
                read(rho, &mut budget, &Stop::new()).unwrap(),
                Reading::Holds
            );
            assert!(budget.used() < 1000, "reach {rho}: {}", budget.used());
        }
        let stopped = Stop::new();
        stopped.set();
        assert!(matches!(
            read(1.0, &mut Budget::new(10), &Stop::new()),
            Err(SurfaceError::Exhausted(_))
        ));
        assert!(matches!(
            read(1.0, &mut Budget::unlimited(), &stopped),
            Err(SurfaceError::Stopped)
        ));
        let edge = |budget: &mut Budget, stop: &Stop| {
            tangent_along(&s, &side_edge(), [0.0, 1.0], reach(1.0), budget, stop)
        };
        assert!(matches!(
            edge(&mut Budget::new(0), &Stop::new()),
            Err(SurfaceError::Exhausted(_))
        ));
        assert!(matches!(
            edge(&mut Budget::unlimited(), &stopped),
            Err(SurfaceError::Stopped)
        ));
    }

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
                    Sense::Forward,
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
            scx_surface::Cylinder::new(frame, scx_num::units::Length::from_mm(5.0), Sense::Forward)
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

    /// Row `PF6773`: a box is cut only at lines strictly inside it, each once, into cells that
    /// cover it; a box with no area, or cut into too many, is left whole, and no more cuts are
    /// read than that takes (the supply here has no end).
    #[test]
    fn a_box_is_cut_into_cells_that_cover_it_or_left_whole() {
        let uv = Extent2d::from_bounds(0.0, 0.0, 4.0, 2.0).expect("box");
        let cuts = [
            (0, 3.0),
            (0, 1.0),
            (0, 3.0),
            (0, 0.0),
            (0, 4.0),
            (0, -1.0),
            (0, 5.0),
            (0, f64::NAN),
            (1, f64::INFINITY),
            (1, f64::NEG_INFINITY),
            (1, 0.5),
        ];
        let cells = cut_cells(uv, cuts).expect("cells");
        let mut want = Vec::new();
        for [u0, u1] in [[0.0, 1.0], [1.0, 3.0], [3.0, 4.0]] {
            for [v0, v1] in [[0.0, 0.5], [0.5, 2.0]] {
                want.push(Extent2d::from_bounds(u0, v0, u1, v1).expect("cell"));
            }
        }
        assert_eq!(cells, want);
        assert_eq!(cut_cells(uv, []), Some(vec![uv]));
        // cuts without an end on one axis, and on both
        let dense = (2..).map(|k| 1.0 / f64::from(k));
        assert_eq!(cut_cells(uv, dense.clone().map(|x| (0, x))), None);
        assert_eq!(cut_cells(uv, dense.flat_map(|x| [(0, x), (1, x)])), None);
        for [x, y] in [[0.0, 2.0], [4.0, 0.0], [0.0, 0.0]] {
            let flat = Extent2d::from_bounds(0.0, 0.0, x, y).expect("box");
            assert_eq!(cut_cells(flat, [(0, 0.0), (1, 1.0)]), None, "{x} {y}");
        }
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

    /// Row `PF6955`: a net through the triangle's side, slanted to its plane, is clear up to the
    /// tolerance measured in that plane and not past it.
    #[test]
    fn a_net_along_a_spoke_is_clear_to_the_tolerance() {
        let t = tri();
        // x = shift + 0.3 y over y in -1..1, z in 0..2: the plane `y = 0` cuts it at x = shift
        let net = |shift: f64| {
            patch(1, 1, |i, j| {
                let y = [-1.0, 1.0][i];
                [shift + 0.3 * y, y, [0.0, 2.0][j]]
            })
        };
        let whole = Some(unit());
        assert!(t.clear_of(&net(0.0), whole));
        assert!(t.clear_of(&net(0.8e-6), whole));
        assert!(!t.clear_of(&net(1.2e-6), whole));
        // a net in the triangle's own plane over it is parted by nothing
        let flush = patch(1, 1, |i, j| [2.0 * i as f64, 0.0, 2.0 * j as f64]);
        assert!(!t.clear_of(&flush, whole));
    }

    /// Row `PF6955`: a net whose control points alone reach into the triangle is left to the
    /// cells, which prove its face clear; one whose surface does is not clear.
    #[test]
    fn a_net_whose_points_alone_cross_is_decided_over_cells() {
        use scx_brep::Document;
        use scx_num::frame::Frame as F;
        use scx_num::units::Length;
        use scx_testkit::bodies::made;
        let t = tri();
        let bx = Extent3d::hull([t.o, t.feet[0], t.feet[1]]).expect("box");
        // a cylinder's image square to the triangle, radius 1.6 about (c, c) in (x, z): its arc
        // is `sqrt 2 (c - 1) - 1.6` off the long side, a control point 0.66 nearer
        let clear_at = |c: f64| {
            let frame = F::new(
                Point3::new(c, -1.0, c),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .expect("frame");
            let made = made::cylinder(
                &frame,
                Length::from_mm(1.6),
                Length::from_mm(2.0),
                &Document::default(),
            )
            .expect("cylinder");
            let twin = scx_bodyq::nurbs_twin(&made.body, &[]).expect("twin").body;
            let wall = face_of(&twin, made.faces.wall);
            let hull = hull_of(wall.surface()).expect("net");
            assert!(hull.iter().any(|q| q.x + q.z < 2.0));
            assert!(!t.clear_of(wall.surface(), wall.uv_box()));
            clear_one(wall, &t, false, bx)
        };
        assert!(clear_at(2.2));
        assert!(!clear_at(2.0));
    }

    /// The sheet of `net` inside the polygon `outer` of its parameters (counter-clockwise), the
    /// polygon `hole` (clockwise) taken out of it where it has corners.
    fn trimmed(net: &Surface, outer: &[[f64; 2]], hole: &[[f64; 2]]) -> Brep {
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        use scx_planar::{Region, Segment};
        let doc = Document::default();
        let sides = |at: &[[f64; 2]]| -> Vec<Segment> {
            at.iter()
                .zip(at.iter().cycle().skip(1))
                .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
                .collect()
        };
        let holes = if hole.is_empty() {
            vec![]
        } else {
            vec![sides(hole)]
        };
        let region = Region::new(sides(outer), holes, doc.resolution()).unwrap();
        let Surface::Nurbs(n) = net else {
            panic!("a net")
        };
        scx_make::nurbs_sheet(
            (**n).clone(),
            Some(&scx_make::Bound::Region(region)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    }

    /// Row `PF6955`: a flat net crossing a wide triangle is not clear however small the angle
    /// between them, and the same net trimmed along the triangle's long side, or round it by a
    /// hole, is. The net is `y = slope (x - 50000)` over `-20000..320000` each way, the triangle's
    /// feet 300000 along `x` and `z`: at the slope `8e-10` the net crosses it along `x = 50000`
    /// and is within `2e-4` of it all over, `4e-5` off at `(100000, 0, 100000)`. At slope 0 it lies on
    /// the triangle.
    #[test]
    fn a_flat_net_is_clear_by_its_edges_at_any_angle_and_never_where_it_crosses() {
        let t = Triangle {
            feet: [
                Point3::new(300_000.0, 0.0, 0.0),
                Point3::new(0.0, 0.0, 300_000.0),
            ],
            ..tri()
        };
        let bx = Extent3d::hull([t.o, t.feet[0], t.feet[1]]).expect("box");
        let (lo, hi) = (-20_000.0, 320_000.0);
        let whole = [[lo, lo], [hi, lo], [hi, hi], [lo, hi]];
        let past_long_side = [[hi, lo], [hi, hi], [lo, hi]];
        let round_it = [
            [-9_000.0, -9_000.0],
            [-9_000.0, 311_000.0],
            [311_000.0, 311_000.0],
            [311_000.0, -9_000.0],
        ];
        for slope in [0.0, 1e-13, 8e-10, -8e-10, 1.1e-9, 1e-6, 1e-3, 0.5] {
            let net = {
                use scx_nurbs::KnotVector;
                use scx_nurbs_surface::{Net, NurbsSurface};
                let k = || KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
                let at = |x: f64, z: f64| [x, slope * (x - 50_000.0), z];
                let net = vec![at(lo, lo), at(lo, hi), at(hi, lo), at(hi, hi)];
                Surface::from(
                    NurbsSurface::new(k(), k(), Net::new(2, 2, net).unwrap(), None).unwrap(),
                )
            };
            for (what, outer, hole, clear) in [
                ("whole", &whole[..], &[][..], false),
                ("past the long side", &past_long_side[..], &[][..], true),
                ("a hole round it", &whole[..], &round_it[..], true),
            ] {
                let body = trimmed(&net, outer, hole);
                let f = body.faces().next().expect("face");
                assert_eq!(clear_one(f, &t, true, bx), clear, "slope {slope}, {what}");
                assert_eq!(
                    t.clear_of_flat_net(f),
                    clear,
                    "slope {slope}, {what}: by its edges"
                );
            }
        }
    }

    /// Row `PF6955`: a net that folds over in its own plane reaches past its edges, onto the triangle
    /// here though every edge is off it and winds about it no time: not read by its edges.
    #[test]
    fn a_net_folded_in_its_own_plane_is_not_read_by_its_edges() {
        let t = tri();
        // the fourth corner drawn back inside the first three: the fold passes it by the diagonal
        let corners = [[[-2.4, -2.4], [-2.4, 7.6]], [[7.6, -2.4], [-0.4, -0.4]]];
        let net = patch(1, 1, |i, j| [corners[i][j][0], 0.0, corners[i][j][1]]);
        let on = net.point(Point2::new(0.6, 0.6));
        assert!(t.holds(t.flat(on)), "{on:?}");
        let body = trimmed(&net, &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], &[]);
        let f = body.faces().next().expect("face");
        assert!(near_plane(f, t.tol).is_some());
        assert!(!t.clear_of_flat_net(f));
        assert!(!t.clear_of(f.surface(), f.uv_box()));
    }

    /// Row `PF6955`: a net's edge is read where it runs, not along its chord: one whose chord lies
    /// 0.7 of the tolerance inside the triangle's long side is clear, and is not where it bows in
    /// by 0.45 more, though it is within the tolerance of a line.
    #[test]
    fn a_net_s_edge_bowed_past_the_tolerance_is_not_its_chord() {
        let t = tri();
        let clear = |bow: f64| {
            let net = patch(2, 1, |i, j| {
                let s = [-0.2, 0.5, 1.2][i];
                let inner = 0.7 * t.tol + if i == 1 { 2.0 * bow } else { 0.0 };
                let out = [-inner, 3.0][j] * 0.5_f64.sqrt();
                [2.0 * (1.0 - s) + out, 0.0, 2.0 * s + out]
            });
            let body = trimmed(&net, &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], &[]);
            let f = body.faces().next().expect("face");
            assert!(f.uses().all(|u| is_line(u.edge(), t.tol)), "{bow}");
            t.clear_of_flat_net(f)
        };
        assert!(clear(0.0));
        assert!(!clear(0.45 * t.tol));
    }

    /// The sheet on `net` inside the polygon `at` of its parameters (counter-clockwise), its edges
    /// straight. The image of the edge from corner `bowed.0` strays from its chord by `bowed.1` at
    /// the middle, and `bounds` are the records of that use and of that edge. The images are
    /// quadratics, or with no edge bowed lines; an edge's own in `given` is
    /// taken instead, a spline whose edge is then its control points taken to the sheet.
    fn straight_edged(
        net: Surface,
        at: &[Point2],
        bowed: Option<(usize, Vec2)>,
        bounds: [Option<f64>; 2],
        given: &[Option<&Curve2>],
    ) -> Brep {
        use scx_brep::{
            Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
            VertexRecord,
        };
        use scx_curve::{Curve, Line, Line2};
        use scx_num::cert::{Basis, Recorded};
        use scx_num::extent1d::Extent1d;
        use scx_num::units::{Accuracy, Length};
        use scx_nurbs::{KnotVector, NurbsCurve};
        use std::sync::Arc;
        let recorded = |mm: f64| {
            Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
                basis: Basis::Measured,
            })
        };
        let mut d = Draft::new();
        let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vs: Vec<_> = at
            .iter()
            .map(|&p| d.add_vertex(VertexRecord::new(net.point(p))).unwrap())
            .collect();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let mut uses = Vec::new();
        for (a, &p) in at.iter().enumerate() {
            let b = (a + 1) % at.len();
            let q = at[b];
            let (from, to) = (net.point(p), net.point(q));
            let own = given.get(a).copied().flatten();
            let straight = match own {
                Some(Curve2::Nurbs(n)) => {
                    let lift = |&[u, v]: &[f64; 2]| net.point(Point2::new(u, v)).to_array();
                    let points = n.points().iter().map(lift).collect();
                    let weights = n.weights().map(<[f64]>::to_vec);
                    let c = NurbsCurve::new(n.knot_vector().clone(), points, weights);
                    Curve::Nurbs(Arc::new(c.unwrap()))
                }
                _ => Curve::Line(Line::new(from, to - from).unwrap()),
            };
            let mut g = EdgeGeom::new(
                EdgeShape::Curve {
                    curve: straight,
                    interval: over,
                },
                [vs[a], vs[b]],
            );
            let mut of = [None; 2];
            let image = if let Some(c) = own {
                c.clone()
            } else if let Some((at, by)) = bowed {
                let mut mid = p + (q - p) * 0.5;
                if a == at {
                    mid += by * 2.0;
                    of = bounds;
                }
                let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                let points = vec![p.to_array(), mid.to_array(), q.to_array()];
                Curve2::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()))
            } else {
                Curve2::Line(Line2::through(p, q).unwrap())
            };
            let [of_use, of_edge] = of;
            g.accuracy = of_edge.map(recorded);
            let mut u = EdgeUse::new(
                d.add_edge(g).unwrap(),
                Sense::Forward,
                UseGeom::Pcurve {
                    curve: image,
                    interval: over,
                },
            );
            u.bound = of_use.map(recorded);
            uses.push(u);
        }
        d.add_face(FaceRecord::new(
            net,
            [outer, outer],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// The sheet on the net `x = 0.5` between `y = -0.5` and `y = top`, `z` from 0.25 to 1. Its
    /// edge at `top` is straight; that edge's image on the net bows from it by `bow` at the
    /// middle, up in `y`. `bounds` are the records of that use and of that edge.
    fn bowed_image(top: f64, bow: f64, bounds: [Option<f64>; 2]) -> Brep {
        let net = patch(1, 1, |i, j| [0.5, [-1.0, 1.0][i], [0.0, 2.0][j]]);
        let at = [(-0.5, 0.25), (top, 0.25), (top, 1.0), (-0.5, 1.0)]
            .map(|(y, z)| Point2::new(0.5 * (y + 1.0), 0.5 * z));
        straight_edged(net, &at, Some((1, Vec2::new(0.5 * bow, 0.0))), bounds, &[])
    }

    /// Row `PF6955`: a net's trim is its uses' images, not its edges' curves. The net `x = 0.5`
    /// crosses the triangle along `y = 0`; the face's straight edge runs 0.3 of the tolerance
    /// short of that and its image bows 0.15 past it. It is not clear, whichever record states
    /// the bow; it is where the edge is exact, or as far off as the records together ask.
    #[test]
    fn a_net_s_trim_is_read_where_its_images_run_whichever_record_holds_them() {
        let t = tri();
        let bx = Extent3d::hull([t.o, t.feet[0], t.feet[1]]).expect("box");
        let clear = |top: f64, bow: f64, bounds: [Option<f64>; 2]| {
            let body = bowed_image(
                top * t.tol,
                bow * t.tol,
                bounds.map(|b| b.map(|b| b * t.tol)),
            );
            let f = body.faces().next().expect("face");
            (t.clear_of_flat_net(f), clear_one(f, &t, true, bx))
        };
        assert_eq!(clear(-0.3, 0.0, [None; 2]), (true, true));
        for bounds in [
            [Some(0.45), Some(0.45)],
            [Some(0.45), Some(0.1)],
            [Some(0.45), None],
            [None, Some(0.45)],
            [Some(0.25), Some(0.2)],
            [Some(0.2), Some(0.25)],
        ] {
            assert_eq!(clear(-0.3, 0.45, bounds), (false, false), "{bounds:?}");
        }
        for bounds in [
            [Some(0.45), None],
            [None, Some(0.45)],
            [Some(0.25), Some(0.2)],
        ] {
            assert!(clear(-0.6, 0.45, bounds).0, "{bounds:?}");
        }
    }

    /// Row `PF6955`: how far a face's box may leave its net's domain is not a part of how far the
    /// domain lies from the parameters' origin.
    #[test]
    fn a_box_off_a_net_s_domain_is_off_it_wherever_the_domain_lies() {
        for a in [0.0, FAR] {
            let s = roof(a, &[0.5], 1.0);
            let over = |x0: f64, x1: f64| {
                in_domain(&s, Extent2d::from_bounds(a + x0, 0.0, a + x1, 1.0).unwrap())
            };
            assert!(over(0.0, 1.0) && over(0.25, 0.5), "{a}");
            assert!(
                !over(-0.5, 1.0) && !over(0.0, 1.5) && !over(1.25, 1.5),
                "{a}"
            );
        }
    }

    /// A parameter whose own spacing is `2^-22`.
    const FAR: f64 = 1_073_741_824.0;

    /// The net flat to `x = 0.5` and from there up by `rise` per unit of `x`, `x` from 0 to 1 at the
    /// parameters `a` to `a + 1`, with a knot at each of `knots` (from `a`).
    fn roof(a: f64, knots: &[f64], rise: f64) -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let xs: Vec<f64> = [0.0]
            .into_iter()
            .chain(knots.iter().copied())
            .chain([1.0])
            .collect();
        let us = [0.0]
            .into_iter()
            .chain(xs.iter().copied())
            .chain([1.0])
            .map(|x| a + x)
            .collect();
        let u = KnotVector::new(1, us).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let at = |x: f64, y: f64| [x, y, rise * (x - 0.5).max(0.0)];
        let net = xs.iter().flat_map(|&x| [at(x, 0.0), at(x, 1.0)]).collect();
        Surface::from(NurbsSurface::new(u, v, Net::new(xs.len(), 2, net).unwrap(), None).unwrap())
    }

    /// The normal of the net `s` at the first corner of the sheet inside `outer`, its trim drawn
    /// by lines or by quadratics.
    fn first_corner(s: &Surface, outer: &[Point2], lines: bool) -> Option<Vec3> {
        let bowed = (!lines).then_some((0, Vec2::new(0.0, 0.0)));
        corner_normal(
            s,
            outer[0],
            &straight_edged(s.clone(), outer, bowed, [None; 2], &[]),
        )
    }

    /// The normal of the net `s` of `body`'s one face at its corner at `at`.
    fn corner_normal(s: &Surface, at: Point2, body: &Brep) -> Option<Vec3> {
        let at = s.point(at);
        let v = body
            .vertices()
            .find(|v| v.point().distance(at) < 1e-9)
            .expect("the corner")
            .id();
        corner::net_normal_at(body.faces().next().expect("face"), s, v)
    }

    /// Row `PF6955`: a side that leaves the corner off the crease enters the quarter past it however
    /// small its angle in the parameters, which their scales make as small as they like: the roof
    /// 64 long, its other parameter 0 to `h`, and a face whose last side leaves the crease by
    /// `2^-21` over all of `h`, 3e-5 mm on the other side. Along the crease it stays on one side.
    #[test]
    fn a_side_off_a_crease_by_any_angle_enters_the_quarter_past_it() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        for a in [0.0, FAR] {
            for h in [1.0, 1024.0] {
                let u = KnotVector::new(1, vec![a, a, a + 0.5, a + 1.0, a + 1.0]).unwrap();
                let v = KnotVector::new(1, vec![0.0, 0.0, h, h]).unwrap();
                // `turned`: 1, or -1 for the roof and the face mirrored in the crease
                let read = |off: f64, turned: f64| {
                    let rise = |x: f64| 64.0 * (turned * (x - 0.5)).max(0.0);
                    let net = [0.0, 0.5, 1.0_f64]
                        .iter()
                        .flat_map(|&x| [0.0, 1.0].map(|y| [64.0 * x, y, rise(x)]))
                        .collect();
                    let net = Net::new(3, 2, net).unwrap();
                    let s =
                        Surface::from(NurbsSurface::new(u.clone(), v.clone(), net, None).unwrap());
                    let mut outer = vec![[0.0, 0.0], [0.5, 0.0], [0.0, 0.5], [-off, 1.0]];
                    if off == 0.0 {
                        outer.remove(2);
                    }
                    if turned < 0.0 {
                        outer[1..].reverse();
                    }
                    let outer: Vec<_> = outer
                        .iter()
                        .map(|[x, y]| Point2::new(a + 0.5 + turned * x, h * y))
                        .collect();
                    // a quadratic's own rounding out there is past what a sheet this long takes
                    let drawn: &[bool] = if a == 0.0 { &[true, false] } else { &[true] };
                    drawn
                        .iter()
                        .map(|&lines| first_corner(&s, &outer, lines))
                        .collect::<Vec<_>>()
                };
                let off = 1.0 / 2_097_152.0;
                for turned in [1.0, -1.0] {
                    let of = format!("{a}, {h}, {turned}");
                    assert!(read(off, turned).iter().all(Option::is_none), "{of}");
                    let one = Vec3::new(-turned, 0.0, 1.0) * 0.5_f64.sqrt();
                    // along the crease all the way
                    for n in read(0.0, turned) {
                        assert!(n.is_some_and(|n| (n - one).length() < 1e-12), "{of}: {n:?}");
                    }
                }
            }
        }
    }

    /// Row `PF6955` (t2 1227E): the roof level to `u = k` and up from there, and the face right of
    /// the crease whose last side is a rational trim of points all on it. With `k` the double 0.1
    /// the trim is stored short of the crease, on the level side: no one normal. With 0.125 it is
    /// on the crease, and the normal is the slope's.
    #[test]
    fn a_rational_side_stored_off_the_crease_its_points_are_on_gives_no_normal() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::{Net, NurbsSurface};
        let read = |k: f64| {
            let u = KnotVector::new(1, vec![0.0, 0.0, k, 0.6, 0.6]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |x: f64| [0.0, 1.0].map(|y| [x, y, (x - k).max(0.0)]);
            let net = Net::new(3, 2, [0.0, k, 0.6].into_iter().flat_map(at).collect()).unwrap();
            let s = Surface::from(NurbsSurface::new(u, v, net, None).unwrap());
            let outer = [[k, 0.0], [0.6, 0.0], [k, 1.0]].map(|[x, y]| Point2::new(x, y));
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[k, 1.0], [k, 0.2], [k, 0.0]];
            let side = NurbsCurve::new(knots, points, Some(vec![4.0, 2.5, 1.0])).unwrap();
            let side = Curve2::Nurbs(std::sync::Arc::new(side));
            let body = straight_edged(
                s.clone(),
                &outer,
                None,
                [None; 2],
                &[None, None, Some(&side)],
            );
            corner_normal(&s, outer[0], &body)
        };
        assert_eq!(read(0.1), None);
        let slope = Vec3::new(-1.0, 0.0, 1.0) * 0.5_f64.sqrt();
        assert!(read(0.125).is_some_and(|n| (n - slope).length() < 1e-12));
    }

    /// Row `PF6955` (t2 1228H): the same roof, and two sides that both leave the crease to the right
    /// at their corner, as rational trims whose ends there are computed on it: `2.5 k` over 2.5.
    /// With `k` the double 0.1 both are stored `2^-56` short of `2.5 k`, so they start on the level
    /// side and cross: no one normal, whichever of the two is so and whichever way the face is
    /// run. With 0.125 they start on the crease, and the normal is the slope's.
    #[test]
    fn a_corner_computed_on_a_crease_its_sides_start_short_of_has_no_one_normal() {
        use scx_curve::Line2;
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::{Net, NurbsSurface};
        let read = |k: f64, stored: [bool; 2], turned: bool| {
            let u = KnotVector::new(1, vec![0.0, 0.0, k, 0.6, 0.6]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |x: f64| [0.0, 1.0].map(|y| [x, y, (x - k).max(0.0)]);
            let net = Net::new(3, 2, [0.0, k, 0.6].into_iter().flat_map(at).collect()).unwrap();
            let s = Surface::from(NurbsSurface::new(u, v, net, None).unwrap());
            // the corner first; `turned`, the face mirrored in the other parameter
            let far = [[0.6, 0.0], [0.2, 1.0]];
            let [a, b] = if turned {
                [[0.15, 0.0], [0.2, 1.0]]
            } else {
                far
            };
            let corner = [k, f64::from(u8::from(turned))];
            let side = |points: [[f64; 2]; 2], w: [f64; 2], rational: bool| {
                let [from, to] = points.map(|[x, y]| Point2::new(x, y));
                if !rational {
                    return Curve2::Line(Line2::through(from, to).unwrap());
                }
                let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let c = NurbsCurve::new(knots, points.to_vec(), Some(w.to_vec())).unwrap();
                Curve2::Nurbs(std::sync::Arc::new(c))
            };
            let first = side([corner, a], [2.5, 1.0], stored[0]);
            let last = side([b, corner], [1.0, 2.5], stored[1]);
            assert_eq!(first.point(0.0).x, k);
            assert_eq!(last.point(1.0).x, k);
            let outer = [corner, a, b].map(|[x, y]| Point2::new(x, y));
            let given = [Some(&first), None, Some(&last)];
            let body = straight_edged(s.clone(), &outer, None, [None; 2], &given);
            corner_normal(&s, outer[0], &body)
        };
        assert_eq!(2.5 * 0.1, 0.25);
        let slope = Vec3::new(-1.0, 0.0, 1.0) * 0.5_f64.sqrt();
        for turned in [false, true] {
            for stored in [[true, true], [true, false], [false, true]] {
                assert_eq!(read(0.1, stored, turned), None, "{stored:?}, {turned}");
                let exact = read(0.125, stored, turned);
                assert!(
                    exact.is_some_and(|n| (n - slope).length() < 1e-12),
                    "{stored:?}, {turned}: {exact:?}"
                );
            }
        }
    }

    /// Row `PF6955`: a net's normal at a corner of a face on both sides of a crease of the net is
    /// none, however little of the face lies past it, and on one side it is that side's: wherever
    /// the parameters lie, and with another knot beside the crease.
    #[test]
    fn a_corner_across_a_crease_of_its_net_has_no_one_normal() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let slant = Vec3::new(-1.0, 0.0, 1.0) * 0.5_f64.sqrt();
        let near = |n: Option<Vec3>, m: Vec3| n.is_some_and(|n| (n - m).length() < 1e-12);
        let beside = 1.0 / 1024.0;
        for a in [0.0, FAR] {
            for knots in [
                &[0.5][..],
                &[0.5 - beside, 0.5],
                &[0.5, 0.5 + beside],
                &[0.5 - beside, 0.5, 0.5 + beside],
            ] {
                // the normal at the first corner of `outer`
                let read = |rise: f64, outer: &[[f64; 2]]| {
                    let s = roof(a, knots, rise);
                    let outer: Vec<_> = outer.iter().map(|p| Point2::new(a + p[0], p[1])).collect();
                    [true, false].map(|lines| first_corner(&s, &outer, lines))
                };
                let of = format!("{a}, {knots:?}");
                // the wedge mostly right of the crease, and mostly left of it; a corner where the far
                // side crosses the crease keeps every edge straight
                let right = [[0.5, 0.0], [1.0, 0.1], [0.5, 0.85], [0.4, 1.0]];
                let left = [[0.5, 0.0], [0.6, 1.0], [0.5, 0.85], [0.0, 0.1]];
                for across in [&right[..], &left[..]] {
                    assert_eq!(read(1.0, across), [None; 2], "{of}, {across:?}");
                    assert!(
                        read(0.0, across).iter().all(|&n| near(n, up)),
                        "{of}, {across:?}"
                    );
                }
                // all of it on one side, with a side along the crease and without, and with the
                // corner a hair off the crease
                let hair = 1.0 / 65_536.0;
                for (what, outer, n) in [
                    ("along", [[0.5, 0.0], [1.0, 0.0], [0.5, 1.0]], slant),
                    ("off", [[0.5, 0.0], [1.0, 0.1], [0.7, 1.0]], slant),
                    ("left", [[0.5, 0.0], [0.5, 1.0], [0.0, 0.0]], up),
                    ("past", [[0.5 + hair, 0.0], [1.0, 0.1], [0.7, 1.0]], slant),
                    ("short", [[0.5 - hair, 0.0], [0.3, 1.0], [0.0, 0.0]], up),
                ] {
                    assert!(
                        read(1.0, &outer).iter().all(|&m| near(m, n)),
                        "{of}, {what}"
                    );
                }
                // nearer than the parameter's rounding the side may not be known: never the other's
                let step = 1.0 / 2_097_152.0;
                for (outer, n) in [
                    ([[0.5 + step, 0.0], [1.0, 0.1], [0.7, 1.0]], slant),
                    ([[0.5 - step, 0.0], [0.3, 1.0], [0.0, 0.0]], up),
                ] {
                    for got in read(1.0, &outer) {
                        assert!(got.is_none() || near(got, n), "{of}, {outer:?}: {got:?}");
                    }
                }
            }
        }
    }
}
