// Written for solidcorex. Apache-2.0.
//! The ends of a blend asked to go straight on from a face
//! ([`SurfaceExtension::Tangent`](crate::SurfaceExtension::Tangent)) that follow that face
//! instead, each said on its round's edge (row `PF6136`, Brett D120; t2 1224F).
//!
//! Read off the result, not the plan: whichever route built the end, and whether or not the plan
//! read it as a ledge ([`crate::free_cap`]), it followed the face where the round meets that face
//! in a curve that lies on the face's surface outside the face as it was. An end on the tangent plane
//! meets the face nowhere, so a round that meets it is quiet only where the whole curve is proved
//! on the face as it was ([`rib_on`]). Where neither is shown, that is said too
//! ([`NotHonoured::EndNotVerified`]): the body is built, and the note never refuses it.
//!
//! **The ends read.** A convex round of an edge ending at `v`, where a curved face `F` that is
//! none of the edge's own meets one of them, the wall, sharply along an edge at `v`, and `F`'s
//! other edge at `v` leaves on the wall's open side: `F` stops at the wall. A face that is
//! on both sides of the edge's end (a log sticking out past the block) is there, and the
//! round ends on it as it is under either choice; so does a round whose rib lies on `F` as it
//! was. Neither is said.
// perf: every blend under `Tangent`: the faces at each asked edge's ends by kind; an inversion a
// face only at an end beside a curved one, and where the round meets that face, three points
// against its old region, then at most `PIECES` pieces of the curve. Counted in the report's work.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, Face, FaceId, FaceSide, UseGeom, UvSide, VertexId};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::blend::Section;
use scx_surface::{Surface, SurfaceError};

use crate::free_cap::tangent_outward_by;
use crate::runout::leaving;
use crate::{BlendAsk, Blended, InsertError, corner};

/// The cosine past which one direction is on another's side.
const ALONG: f64 = 1e-9;

/// The most pieces a curve is read in against a face ([`rib_on`]).
const PIECES: usize = 1024;

/// `made`, the blend of `body`, its report saying where a round's end followed a face (module
/// docs).
///
/// # Errors
///
/// [`InsertError::Stopped`] alone: a budget that runs out is an end not verified.
pub(crate) fn said(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &crate::BlendOptions,
    mut made: Blended,
    cx: &Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut budget = cx.budget();
    // an end asked to go straight on (row PF9455: each end by its own choice)
    let straight = |e: EdgeId, v: VertexId| {
        let own = corner::extension_at(opts.surface_extension, &opts.edge_extensions, e, v);
        own == Some(crate::SurfaceExtension::Tangent)
    };
    let edges: BTreeSet<EdgeId> = (made.made.iter())
        // the choice is a round's: a chamfer has nothing to say of it
        .filter(|m| (asks.get(m.ask)).is_none_or(|a| a.section != Section::Chord))
        .map(|m| m.edge)
        .filter(|&e| body.edge(e).is_some_and(|x| x.ends().into_iter().any(|v| straight(e, v))))
        .collect();
    let mut found = ends_that_follow(body, &made, &edges, &mut budget, cx.stop)?;
    found.retain(|(e, why)| match why {
        NotHonoured::EndFollowsFace { vertex } | NotHonoured::EndNotVerified { vertex } => {
            straight(*e, *vertex)
        }
        _ => true,
    });
    let report = &mut made.done.report;
    report.work += budget.used();
    report
        .warnings
        .extend(found.into_iter().map(|(e, why)| Warning {
            entity: Entity::Edge(e),
            kind: WarningKind::PickNotHonoured { why },
        }));
    report.warnings.sort();
    report.warnings.dedup();
    Ok(made)
}

/// The ends of the rounds `made` of `edges` of `body` that follow a face which stopped at their
/// wall (module docs): [`NotHonoured::EndFollowsFace`], or [`NotHonoured::EndNotVerified`] where
/// neither is shown. [`crate::BlendOptions::surface_extension`] asks for them or not; a caller
/// that puts back a round whose choice it does not know says so with these.
///
/// # Errors
///
/// [`InsertError::Stopped`] alone: a budget that runs out is an end not verified.
pub fn ends_that_follow(
    body: &Brep,
    made: &Blended,
    edges: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(EdgeId, NotHonoured)>, InsertError> {
    let mut found: BTreeMap<(EdgeId, VertexId), Rib> = BTreeMap::new();
    for &e in edges {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        for v in edge.ends() {
            let told = match told(body, made, (e, v), budget, stop) {
                Ok(told) => told,
                Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
                // out of budget, or a search that failed: not known, and said so
                Err(_) => Rib::Unknown,
            };
            if told != Rib::On {
                found.insert((e, v), told);
            }
        }
    }
    let why = |vertex, told| match told {
        Rib::Off => NotHonoured::EndFollowsFace { vertex },
        _ => NotHonoured::EndNotVerified { vertex },
    };
    Ok((found.into_iter().map(|((e, v), t)| (e, why(v, t)))).collect())
}

/// Whether a round of the edge `e` of `body` ends on a curved face that stops at its wall, at either
/// end: where [`crate::BlendOptions::surface_extension`] decides its shape. An end that is not read
/// counts as one.
///
/// # Errors
///
/// [`InsertError::Stopped`] alone.
pub fn ends_by_choice(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
        match stopped(body, e, v, budget, stop) {
            Ok(faces) if faces.is_empty() => {}
            Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
            Ok(_) | Err(_) => return Ok(true),
        }
    }
    Ok(false)
}

/// Where the curves a round meets a face in lie against that face as it was.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Rib {
    /// All on it (or there is no such curve): nothing to say.
    On,
    /// Not proved on it, and no part shown off it.
    Unknown,
    /// Some part is off it: the round follows the face.
    Off,
}

/// What the end of `e` at `v` did with the faces that stop there: the worst of them.
fn told(
    body: &Brep,
    made: &Blended,
    (e, v): (EdgeId, VertexId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rib, SurfaceError> {
    let mut out = Rib::On;
    for f in stopped(body, e, v, budget, stop)? {
        out = out.max(followed(body, made, (e, v), f, budget, stop)?);
    }
    Ok(out)
}

/// The curved faces that stop at a wall of the convex edge `e` at its end `v` (module docs), and
/// those a read here leaves open: whether the round meets one is asked of each.
pub(crate) fn stopped(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, SurfaceError> {
    let mut out = Vec::new();
    let (Some(edge), Some(vertex)) = (body.edge(e), body.vertex(v)) else {
        return Ok(out);
    };
    let supports: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let &[a, b] = supports.as_slice() else {
        return Ok(out);
    };
    let curved: BTreeSet<FaceId> = vertex
        .edges()
        .flat_map(|g| g.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| !supports.contains(f))
        .filter(|&f| {
            body.face(f)
                .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)))
        })
        .collect();
    if curved.is_empty() || a == b {
        return Ok(out);
    }
    let (Some(na), Some(nb)) = (
        tangent_outward_by(body, a, v, Some(e), budget, stop)?,
        tangent_outward_by(body, b, v, Some(e), budget, stop)?,
    ) else {
        return Ok(curved.into_iter().collect());
    };
    // convex: into one support is behind the other
    if into(body, a, na, e, v).is_some_and(|i| i.dot(nb) >= 0.0) {
        return Ok(out);
    }
    for f in curved {
        // the face's own outline at the vertex: an edge with the face on both its sides (its
        // seam, a line drawn on it) ends nothing
        let at: Vec<EdgeId> = vertex
            .edges()
            .filter(|g| g.fins().filter(|x| x.face == f).count() == 1)
            .map(scx_brep::Edge::id)
            .collect();
        for (wall, open) in [(a, na), (b, nb)] {
            for (&junction, &other) in at.iter().flat_map(|g| at.iter().map(move |h| (g, h))) {
                let on_wall = body
                    .edge(junction)
                    .is_some_and(|x| x.fins().any(|x| x.face == wall));
                if junction == other
                    || !on_wall
                    || leaving(body, other, v).is_some_and(|d| d.dot(open) <= ALONG)
                {
                    continue;
                }
                let sharp = tangent_outward_by(body, f, v, Some(junction), budget, stop)?
                    .is_none_or(|n| n.cross(open).length() > corner::PIN_TANGENCY_SIN);
                if sharp && !out.contains(&f) {
                    out.push(f);
                }
            }
        }
    }
    Ok(out)
}

/// The direction into the face `s`, its outward normal `out` at `v`, from its edge `e` there,
/// square to it: the face lies to the left of its loop about its surface's normal.
fn into(body: &Brep, s: FaceId, out: Vec3, e: EdgeId, v: VertexId) -> Option<Vec3> {
    let f = body.face(s)?;
    let n = if f.shell(FaceSide::Front).region().is_solid() {
        -out
    } else {
        out
    };
    let mut on = f.uses().filter(|u| u.edge().id() == e);
    let (Some(u), None) = (on.next(), on.next()) else {
        return None;
    };
    let off = leaving(body, e, v)?;
    Some(n.cross(if u.end().id() == v { -off } else { off }))
}

/// Where the curves a face the blend made for the edge `e` meets the face `f` of `body` in, as the
/// blend left it, lie against `f` as it was. A face carried on keeps its surface's parameters, a
/// net run on too, so the curves on it are read in `f`'s own chart; one stored in another chart
/// ([`same_chart`]) is not read.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] and [`SurfaceError::Stopped`].
fn followed(
    body: &Brep,
    made: &Blended,
    (e, v): (EdgeId, VertexId),
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rib, SurfaceError> {
    let out = &made.done.body;
    let Some(was) = body.face(f) else {
        return Ok(Rib::Unknown);
    };
    let ribs: BTreeSet<EdgeId> = made
        .made
        .iter()
        .filter(|m| m.edge == e)
        .filter_map(|m| out.face(m.face))
        .flat_map(Face::uses)
        .map(|u| u.edge().id())
        .collect();
    let mut told = Rib::On;
    for g in made.done.changes.faces.kept(f) {
        let Some(now) = out.face(g) else {
            continue;
        };
        if !now.uses().any(|u| ribs.contains(&u.edge().id()))
            || on_tangent(body, (f, v), now, budget, stop)?
        {
            continue;
        }
        let mut same = None;
        for u in now.uses().filter(|u| ribs.contains(&u.edge().id())) {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                continue;
            };
            let one = if *same
                .get_or_insert_with(|| same_chart(was.surface(), now.surface(), tolerance(body)))
            {
                let over = (interval.min(), interval.max());
                rib_on(was, curve, over, tolerance(body), budget, stop)?
            } else {
                Rib::Unknown
            };
            told = told.max(one);
        }
    }
    Ok(told)
}

/// Whether `now`, what a blend left of the face `f` of `body`, is that face's tangent plane at the
/// wall's end `v`, so that a round ends alike on either: a plane, or a net the whole of which, as it
/// was run on and as far as the face's trims pass its open ends, lies within the tolerance of the
/// tangent plane at `v`. The face's uv box does not tell how far: it is cut to the net's domain
/// (t2 1281P). The tangent elsewhere on the face does not do: a shallow net within the tolerance of
/// its middle's leaves the wall's by several (t2 1279Q).
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] and [`SurfaceError::Stopped`].
fn on_tangent(
    body: &Brep,
    (f, v): (FaceId, VertexId),
    now: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    match now.surface() {
        Surface::Plane(_) => return Ok(true),
        Surface::Nurbs(_) => {}
        _ => return Ok(false),
    }
    let (Some(at), Some(over)) = (body.vertex(v), trims(now)) else {
        return Ok(false);
    };
    let n = tangent_outward_by(body, f, v, None, budget, stop)?;
    Ok(n.is_some_and(|n| {
        scx_surface::net_on_plane(now.surface(), over, (at.point(), n), tolerance(body))
    }))
}

/// What the trims of `f` run over in its surface's parameters, enclosed and not cut to the
/// surface's domain; `None` for a face of no trims.
fn trims(f: Face<'_>) -> Option<[Ivl; 2]> {
    f.uses()
        .map(|u| match u.geom() {
            UseGeom::Point(p) => [p.x, p.y].map(Ivl::from),
            UseGeom::Pcurve { curve, interval } => {
                let p = curve.enclose_over(interval.min(), interval.max());
                [p.x, p.y]
            }
        })
        .reduce(|a, b| {
            let join = |a: Ivl, b: Ivl| Ivl::new(a.lo.min(b.lo), a.hi.max(b.hi));
            [join(a[0], b[0]), join(a[1], b[1])]
        })
}

fn tolerance(body: &Brep) -> f64 {
    body.resolution().approx().mm()
}

/// Whether `now`, what a blend left of the face `was`, has its surface's parameters: the same
/// surface, or a net run on or cut back from the same one, proved from the two nets. Each is
/// restricted to the domain they share: with one degree and one knot vector there each way, and
/// weights (but for one factor) and points that agree, the two are one combination of points that agree, so they part
/// by less than `tol` at every shared parameter, not at chosen ones. Any other pair is not known
/// to share them.
fn same_chart(was: &Surface, now: &Surface, tol: f64) -> bool {
    if was == now {
        return true;
    }
    let (Surface::Nurbs(a), Surface::Nurbs(b)) = (was, now) else {
        return false;
    };
    let Some(both) = a.domain().intersect(b.domain()) else {
        return false;
    };
    // each piece is within a quarter of `tol` of its net: an eighth for the products of its weights
    // and points formed again (a net run on keeps them as they were computed), one for the cut
    let part = |net: &NurbsSurface<3>| {
        let net = products_formed(net, 0.125 * tol)?;
        crate::insert::restricted_within(&net, &both, 0.125 * tol)
    };
    let (Some(a), Some(b)) = (part(a), part(b)) else {
        return false;
    };
    let axes = [ParamAxis::U, ParamAxis::V];
    if axes
        .iter()
        .any(|&x| a.degree(x) != b.degree(x) || a.knot_vector(x) != b.knot_vector(x))
    {
        return false;
    }
    let (pa, pb) = (a.points().points(), b.points().points());
    let wa = a.weights().map(Net::points);
    let wb = b.weights().map(Net::points);
    let weight = |w: Option<&[f64]>, i: usize| w.map_or(Some(1.0), |w| w.get(i).copied());
    let at = |x: &[f64; 3]| Point3::new(x[0], x[1], x[2]);
    let first = pa.first();
    // weights by one common factor are the same surface
    let (Some(ua), Some(ub)) = (weight(wa, 0), weight(wb, 0)) else {
        return false;
    };
    let (mut size, mut apart, mut lean) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (i, (p, q)) in pa.iter().zip(pb).enumerate() {
        let (Some(o), Some(u), Some(v)) = (first, weight(wa, i), weight(wb, i)) else {
            return false;
        };
        if !(u > 0.0 && v > 0.0) {
            return false;
        }
        let far = |x: &[f64; 3], y: &[f64; 3]| at(x).distance(at(y));
        size = size.max(far(p, o));
        apart = apart.max(far(p, q));
        lean = lean.max(((u / ua) / (v / ub) - 1.0).abs());
    }
    // the points of `b` moved to `a`'s: at most `apart`. The shares of `a`'s points with `b`'s
    // weights: each is off by a factor within `(1 + lean) / (1 - lean)` of one, over points
    // within `size` of the first
    pa.len() == pb.len() && lean < 0.5 && apart + 4.0 * lean * size <= 0.25 * tol
}

/// `net` with each weighted point the product of its weight and point, where that moves no point of
/// the surface by more than `allow`: the most a control point moves.
fn products_formed(net: &NurbsSurface<3>, allow: f64) -> Option<NurbsSurface<3>> {
    let (Some(w), Some(h)) = (net.weights(), net.weighted_points()) else {
        return Some(net.clone());
    };
    let near = w
        .points()
        .iter()
        .zip(h.points())
        .zip(net.points().points())
        .all(|((&w, h), p)| {
            let moved = Vec3::new(h[0] / w - p[0], h[1] / w - p[1], h[2] / w - p[2]);
            w > 0.0 && moved.length() <= allow
        });
    if !near {
        return None;
    }
    let [u, v] = [ParamAxis::U, ParamAxis::V].map(|x| net.knot_vector(x).clone());
    let sides = *net.side_origins();
    NurbsSurface::remade(u, v, net.points().clone(), Some(w.clone()), sides).ok()
}

/// Where the curve `rib` over `over`, in the parameters of the face `was`, lies against that face.
///
/// Three points first, each only able to show the curve off the face. Then the whole of it, halved
/// into pieces whose boxes lie in the face, off it, or about its outline:
///
/// - a piece off the face, and still off it grown by `tol` on the surface: [`Rib::Off`];
/// - pieces about the outline are halved until they are shorter than `tol`. A run of them no
///   longer than `tol` in all, next to a piece in the face, is on the face within `tol` (the
///   curve's end on the face's own edge); so with the rest in it, [`Rib::On`];
/// - anything else, or more than [`PIECES`] pieces: [`Rib::Unknown`].
///
/// Where a curve is divided into edges says nothing: each piece is read as in the whole.
fn rib_on(
    was: Face<'_>,
    rib: &Curve2,
    over: (f64, f64),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rib, SurfaceError> {
    let s = was.surface();
    let domain = s.domain();
    let turns = |p: Option<f64>| p.map_or_else(|| vec![0.0], |p| vec![0.0, p, -p]);
    let (us, vs) = (turns(domain.u.period()), turns(domain.v.period()));
    let side = |cell: Extent2d| {
        let (lo, hi) = (cell.min(), cell.max());
        let mut all_off = true;
        for (&u, &v) in us.iter().flat_map(|u| vs.iter().map(move |v| (u, v))) {
            let moved = Extent2d::from_bounds(lo.x + u, lo.y + v, hi.x + u, hi.y + v)?;
            match was.side_of_cell(moved)? {
                UvSide::Inside => return Some(UvSide::Inside),
                UvSide::Outside => {}
                UvSide::Near => all_off = false,
            }
        }
        Some(if all_off {
            UvSide::Outside
        } else {
            UvSide::Near
        })
    };
    // off the face by more than `tol` on the surface, to first order
    let off = |cell: Extent2d| {
        let (at, size) = (cell.mid(), cell.size());
        let step = |d: Vec2| {
            let h = 1e-6 * (1.0 + size.x.max(size.y));
            tol * h / s.point(at + d * h).distance(s.point(at)).max(tol * h)
        };
        let (du, dv) = (step(Vec2::new(1.0, 0.0)), step(Vec2::new(0.0, 1.0)));
        let (lo, hi) = (cell.min(), cell.max());
        Extent2d::from_bounds(lo.x - du, lo.y - dv, hi.x + du, hi.y + dv).and_then(side)
            == Some(UvSide::Outside)
    };
    let (a, b) = over;
    for t in [0.25, 0.5, 0.75] {
        let p = rib.point(a + (b - a) * t);
        if Extent2d::from_bounds(p.x, p.y, p.x, p.y).is_some_and(off) {
            return Ok(Rib::Off);
        }
    }
    // in order along the curve: `run`, the length of the pieces about the outline since the
    // last piece in the face; `led`, whether there was one before them
    let (mut run, mut led, mut unknown) = (0.0_f64, false, false);
    let mut left = vec![over];
    let mut read = 0_usize;
    while let Some((a, b)) = left.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        read += 1;
        if read > PIECES {
            return Ok(Rib::Unknown);
        }
        let p = rib.enclose_over(a, b);
        let cell = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi);
        let at = cell.and_then(side);
        if at == Some(UvSide::Inside) {
            unknown |= run > tol;
            (run, led) = (0.0, true);
            continue;
        }
        if at == Some(UvSide::Outside) && cell.is_some_and(off) {
            return Ok(Rib::Off);
        }
        let long = cell
            .and_then(|c| s.box_over(c))
            .map_or(f64::INFINITY, |bx| (bx.max() - bx.min()).length());
        let m = 0.5 * (a + b);
        if long <= 0.125 * tol {
            run += long;
        } else if a < m && m < b {
            left.extend([(m, b), (a, m)]);
        } else {
            unknown = true;
        }
    }
    // the pieces at the end are next to the one before them alone
    Ok(if unknown || run > tol || !led {
        Rib::Unknown
    } else {
        Rib::On
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_bodyq::nurbs_twin;
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_curve::Line2;
    use scx_make::{Span, cylinder, extrude};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use scx_planar::{Region, Segment};
    use scx_testkit::bodies::made;

    use super::*;

    /// `u` running 1 across a block's face from 0.5 before the middle of its box, and
    /// `v = (t - 0.9)^2 - under` over the box's lower side, the face's own edge, read over
    /// each piece of `cuts`.
    fn read(under: f64, cuts: &[f64]) -> Vec<Rib> {
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let b = made::block(&f, [Length::from_mm(10.0); 3], &Document::default())
            .unwrap()
            .body;
        let was = b.faces().next().unwrap();
        let uv = was.uv_box().unwrap();
        let (u, v) = (uv.mid().x - 0.5, uv.min().y);
        let at = |i: f64, w: f64| [u + i, v + w - under];
        let points = vec![at(0.0, 0.81), at(0.5, -0.09), at(1.0, 0.01)];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let rib = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        cuts.windows(2)
            .map(|w| {
                let mut budget = Budget::unlimited();
                rib_on(was, &rib, (w[0], w[1]), 1e-5, &mut budget, &Stop::new()).unwrap()
            })
            .collect()
    }

    /// A curve 0.0025 off the face between 0.85 and 0.95 alone, inside at its ends and at every
    /// point asked first: found, as one edge or as three.
    #[test]
    fn a_short_way_off_the_face_is_found_however_the_curve_is_split() {
        assert_eq!(read(0.0025, &[0.0, 1.0]), [Rib::Off]);
        let split = read(0.0025, &[0.0, 0.85, 0.95, 1.0]);
        assert_eq!(split, [Rib::On, Rib::Off, Rib::On]);
    }

    /// Clear of the edge it is on the face. Along the edge for longer than the tolerance, or off by
    /// less than it, it is neither proved on nor shown off.
    #[test]
    fn a_curve_by_the_edge_is_on_the_face_or_not_known() {
        assert_eq!(read(-1e-3, &[0.0, 1.0]), [Rib::On]);
        assert_ne!(read(0.0, &[0.0, 1.0]), [Rib::Off]);
        assert_eq!(read(5e-6, &[0.0, 1.0]), [Rib::Unknown]);
    }

    /// A net run on or cut back keeps its parameters. One that agrees with it at 25 points of its
    /// box, and one with its points at other parameters, do not (t2 1239C).
    #[test]
    fn a_net_has_the_parameters_of_another_only_as_the_same_net() {
        // degree 1 along v and along u, a knot at each eighth of u, `z(i)` and `x(i)` there
        let net = |x: &dyn Fn(f64) -> f64, z: &dyn Fn(usize) -> f64| {
            let mut us = vec![0.0];
            us.extend((0..=8).map(|i| f64::from(i) / 8.0));
            us.push(1.0);
            let points = (0..=8_u32)
                .flat_map(|i| [0.0, 1.0].map(|y| (i, y)))
                .map(|(i, y)| [x(f64::from(i) / 8.0), y, z(i as usize)])
                .collect();
            let us = KnotVector::new(1, us).unwrap();
            let vs = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            NurbsSurface::new(us, vs, Net::new(9, 2, points).unwrap(), None).unwrap()
        };
        let wave = |i: usize| [0.0, 0.3, 0.1][i % 3];
        let is = |a: &NurbsSurface<3>, b: &NurbsSurface<3>| {
            same_chart(&a.clone().into(), &b.clone().into(), 1e-5)
        };
        let was = net(&|x| x, &wave);
        assert!(is(&was, &was));
        let over = Extent2d::from_bounds(-0.5, 0.0, 1.25, 1.5).unwrap();
        let on = was.extended(over).unwrap();
        assert!(is(&was, &on) && is(&on, &was));
        let back = Extent2d::from_bounds(0.3, 0.0, 0.8, 1.0).unwrap();
        assert!(is(&was, &on.restrict_direct(&back).unwrap()));
        // the same with weights, whose products a net run on computes again
        let heavy = {
            let w = (0..18).map(|i| 1.0 + 0.1 * f64::from(i % 7)).collect();
            let [u, v] = [ParamAxis::U, ParamAxis::V].map(|x| was.knot_vector(x).clone());
            let w = Net::new(9, 2, w).unwrap();
            NurbsSurface::new(u, v, was.points().clone(), Some(w)).unwrap()
        };
        assert!(is(&heavy, &heavy.restrict_direct(&back).unwrap()) && !is(&heavy, &was));
        assert!(is(&heavy, &heavy.with_weights_scaled(-2).unwrap()));
        // a bump at `u = 1/8`, between the quarters where a grid of 5 reads
        let bump = net(&|x| x, &|i| wave(i) + if i == 1 { 1.0 } else { 0.0 });
        for k in 0..25_u32 {
            let p = Point2::new(f64::from(k % 5) / 4.0, f64::from(k / 5) / 4.0);
            let [a, b] = [&was, &bump].map(|s| Surface::from(s.clone()).point(p));
            assert!(a.distance(b) < 1e-15);
        }
        assert!(!is(&was, &bump));
        // the flat square, its points at the squares of the parameters
        let flat = net(&|x| x, &|_| 0.0);
        assert!(!is(&flat, &net(&|x| x * x, &|_| 0.0)));
    }

    /// A block 5 deep whose top is `0.9 k (1 - 2x)^2` from `x = a` to 1, `k` in tolerances, stored as
    /// nets, with that top.
    fn shallow(a: f64, k: f64) -> (Brep, FaceId) {
        let mm = Length::from_mm;
        let doc = Document::default();
        let set = Settings::new().with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
        let h = 0.9 * k * doc.resolution().approx().mm();
        // the parabola's control points over `a..1`, raised to a cubic
        let polar = |s: f64, t: f64| h * (1.0 - 2.0 * (s + t) + 4.0 * s * t);
        let q = [(1.0, 1.0), (1.0, a), (a, a)]
            .map(|(s, t)| Point2::new(f64::midpoint(s, t), polar(s, t)));
        let third =
            |p: Point2, m: Point2| Point2::new((p.x + 2.0 * m.x) / 3.0, (p.y + 2.0 * m.y) / 3.0);
        let low = |x: f64| Point2::new(x, -5.0);
        let sides = vec![
            Segment::line(low(a), low(1.0)),
            Segment::line(low(1.0), q[0]),
            Segment::cubic(q[0], third(q[0], q[1]), third(q[2], q[1]), q[2]),
            Segment::line(q[2], low(a)),
        ];
        let front = Vec3::new(0.0, -1.0, 0.0);
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), front, Vec3::X).unwrap();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let made = extrude(&region, &f, Span::new(mm(0.0), mm(5.0)), &mut cx).unwrap();
        let b = nurbs_twin(&made.body, &[]).unwrap().body;
        let top = b
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-3))
            .unwrap()
            .id();
        (b, top)
    }

    /// t2 1279Q: a top that stops at a wall at `x = 0.1` and is carried on to 0. All of it is within the
    /// tolerance of its middle's tangent plane, and 2.3 tolerances off the wall's at `x = 0.9`: it is not
    /// the tangent end. A flat one, or one a tenth as high, is.
    #[test]
    fn a_shallow_net_is_not_its_tangent_plane_at_the_wall() {
        for (k, flat) in [(1.0, false), (0.1, true), (0.0, true)] {
            let (was, f) = shallow(0.1, k);
            let (run_on, g) = shallow(0.0, k);
            let now = run_on.face(g).unwrap();
            assert!(matches!(now.surface(), Surface::Nurbs(_)));
            let tol = tolerance(&was);
            let (uv, s) = (now.uv_box().unwrap(), now.surface());
            let mid = s.normal(uv.mid(), [scx_nurbs::Approach::Above; 2]).unwrap();
            let middle = (s.point(uv.mid()), mid.as_vec());
            assert!(
                scx_surface::net_on_plane(s, trims(now).unwrap(), middle, tol),
                "{k}"
            );
            let ends = |x: f64| {
                let near = |v: &scx_brep::Vertex<'_>| {
                    let p = v.point();
                    (p.x - x).abs() < 1e-9 && p.z > -1.0
                };
                was.vertices().find(near).unwrap().id()
            };
            let mut budget = Budget::unlimited();
            let got = on_tangent(&was, (f, ends(0.1)), now, &mut budget, &Stop::new());
            assert_eq!(got.unwrap(), flat, "{k}");
        }
    }

    /// t2 1281P: a top whose net has its last knot at 0.9999 and rises from there to 0.98 tolerances
    /// at its open end, 1. Trimmed to 1.000004 the face goes on to 1.06, which its uv box, cut at
    /// the end, does not tell. Trimmed at the end, a tenth as high, or flat, it is the tangent end.
    #[test]
    fn a_net_is_read_as_far_as_its_trims_pass_its_open_end() {
        let doc = Document::default();
        let tol = doc.resolution().approx().mm();
        let block = made::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &doc);
        let b = nurbs_twin(&block.unwrap().body, &[]).unwrap().body;
        let high = b.vertices().map(|v| v.point().z).fold(f64::MIN, f64::max);
        let top = b
            .faces()
            .find(|f| f.uses().all(|u| (u.start().point().z - high).abs() < 1e-9))
            .unwrap()
            .id();
        let low = b.vertices().filter(|v| (v.point().z - high).abs() < 1e-9);
        let corner = low
            .min_by(|a, b| (a.point().x + a.point().y).total_cmp(&(b.point().x + b.point().y)))
            .unwrap();
        let (v, o) = (corner.id(), corner.point());
        // the top on the net, trimmed over `u` to `end`
        let on = |end: f64, k: f64| {
            let us = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.9999, 1.0, 1.0, 1.0]).unwrap();
            let vs = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = [
                (0.0, 0.0),
                (0.49995, 0.0),
                (0.99995, 0.0),
                (1.0, 0.98 * k * tol),
            ]
            .iter()
            .flat_map(|&(x, z)| [0.0, 1.0].map(|y| [o.x + x, o.y + y, o.z + z]))
            .collect();
            let net = NurbsSurface::new(us, vs, Net::new(4, 2, points).unwrap(), None).unwrap();
            let mut d = b.edit();
            let face = d.face_mut(top).unwrap();
            let was = std::mem::replace(&mut face.surface, net.into());
            for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
                let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                    panic!("a side of the face");
                };
                let [p, q] = [interval.min(), interval.max()].map(|t| {
                    let p = was.point(curve.point(t));
                    let far = |x: f64, to: f64| if x > 0.5 { to } else { 0.0 };
                    Point2::new(far(p.x - o.x, end), far(p.y - o.y, 1.0))
                });
                let by = interval.length();
                let along = Vec2::new((q.x - p.x) / by, (q.y - p.y) / by);
                *curve = Curve2::Line(Line2::new(p - along * interval.min(), along).unwrap());
            }
            d.finish(&doc).unwrap().0
        };
        let was = on(1.0, 1.0);
        for (end, k, flat) in [
            (1.000_004, 1.0, false),
            (1.0, 1.0, true),
            (1.000_004, 0.1, true),
            (1.000_004, 0.0, true),
        ] {
            let body = on(end, k);
            let now = body.face(top).unwrap();
            // the box hides the overrun
            assert!(now.uv_box().unwrap().x_max() <= 1.0, "{end}");
            let mut budget = Budget::unlimited();
            let got = on_tangent(&was, (top, v), now, &mut budget, &Stop::new()).unwrap();
            assert_eq!(got, flat, "to {end}, {k} high");
        }
    }

    /// A log along x under a block whose front wall slants across it, both stored as nets and joined,
    /// the log's seam at the foot of the wall's upright edge or away from it: the end there asks the
    /// log's face beside the wall either way.
    #[test]
    fn a_face_that_stops_at_the_wall_is_asked_where_a_seam_ends_there() {
        let mm = Length::from_mm;
        let doc = Document::default();
        let set = Settings::new().with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
        let plan = [[0.0, -5.0], [100.0, -10.0], [100.0, 10.0], [0.0, 10.0]];
        let sides = (0..4)
            .map(|i| {
                let [a, b] = [plan[i], plan[(i + 1) % 4]].map(|p| Point2::new(p[0], p[1]));
                Segment::line(a, b)
            })
            .collect();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let up = Frame::new(origin, Vec3::Z, Vec3::X).unwrap();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let block = extrude(&region, &up, Span::new(mm(0.0), mm(40.0)), &mut cx)
            .unwrap()
            .body;
        let z = 300.0_f64.sqrt();
        for (seam, at_foot) in [
            (Vec3::new(0.0, -10.0, z), true),
            (Vec3::new(0.0, 0.0, -1.0), false),
        ] {
            let along = Frame::new(origin, Vec3::X, seam).unwrap();
            let log = cylinder(&along, mm(20.0), mm(100.0), &mut cx).unwrap().body;
            // nets that do not say they repeat, so that the log keeps its seam in the joined part
            let [a, c] = [&block, &log].map(|b| {
                let twin = nurbs_twin(b, &[]).unwrap().body;
                let mut d = twin.edit();
                for f in twin.faces() {
                    let Surface::Nurbs(n) = f.surface() else {
                        panic!("a face of a twin is a net");
                    };
                    let [us, vs] = [ParamAxis::U, ParamAxis::V].map(|a| n.knot_vector(a).clone());
                    let open = NurbsSurface::new(us, vs, n.points().clone(), n.weights().cloned());
                    d.face_mut(f.id()).unwrap().surface = open.unwrap().into();
                }
                d.finish(&doc).unwrap().0
            });
            let b = boolean(&a, &c, BooleanOp::Union, &mut cx).unwrap().body;
            let near = |v: VertexId, q: [f64; 3]| {
                let q = Point3::new(q[0], q[1], q[2]);
                (b.vertex(v).unwrap().point() - q).length() < 1e-6
            };
            let foot = [100.0, -10.0, z];
            let v = b.vertices().find(|v| near(v.id(), foot)).unwrap();
            let to = |q: [f64; 3]| {
                v.edges()
                    .find(|e| e.ends().iter().any(|&w| w != v.id() && near(w, q)))
            };
            assert_eq!(to([0.0, -10.0, z]).is_some(), at_foot);
            let faces = |e: scx_brep::Edge<'_>| e.fins().map(|f| f.face).collect::<Vec<_>>();
            let edge = to([100.0, -10.0, 40.0]).unwrap();
            // the wall's foot, where it meets the log
            let line = faces(to([0.0, -5.0, 375.0_f64.sqrt()]).unwrap());
            let beside = line.iter().find(|f| !faces(edge).contains(f)).unwrap();
            let mut budget = Budget::unlimited();
            let asked = stopped(&b, edge.id(), v.id(), &mut budget, &stop).unwrap();
            assert!(
                asked.contains(beside),
                "seam at the foot {at_foot}: {asked:?}"
            );
        }
    }
}
