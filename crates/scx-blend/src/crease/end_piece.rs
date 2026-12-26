// Written for solidcorex. Apache-2.0.
//! A convex blend whose end cut runs past the end's own piece of its edge (row `PF8942`).
//!
//! A blend ends on the plane of the wall its edge ends on. Where that wall turns away from the edge,
//! a face beside the edge goes on past the vertex and the wall's plane is carried on into the
//! part, over the edge: the wider the blend, the more of its contact line on that face the plane
//! takes, in proportion to the size. An edge in several pieces (its faces divided by a Boolean's cut, or a
//! vertex on it) is cut at each end in the end's own piece only. Where a plane carried on runs past that
//! piece, the blend would stand uncut in the next: refused, naming the size that stays in the piece.
//!
//! On an edge in one piece nothing is refused here. Where the planes at its two ends meet before the contact line the
//! blend is what is left between them, at every size (row `PF9124`, which replaced row `PF8852`'s
//! refusal of it), and [`crate::turned_wall`] says so.
//!
//! Only a plane carried on refuses. Where the walls themselves stand at the contact line at both
//! ends, the face narrows to a point between them and the blend takes what is there.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::{Nets, Round, at_end, end_face, rail_on_plane, section, unit};
use crate::flat::{Flats, line_of};
use crate::insert::InsertError;
use crate::plan::FIT_MARGIN;
use crate::{Bend, BlendAsk, CornerKind, EndKind, GeomError, Plan, Planned, TraceError};

/// What the wall at one end takes of the contact lines on the two faces beside the edge.
struct Taken {
    /// The wall.
    wall: FaceId,
    /// Per face, how far along the edge from its end the wall's plane meets the line (negative
    /// where it meets it past the end), and whether the plane is carried on into the part there.
    of: [(f64, bool); 2],
}

/// The refusal of the first chain of `plan` in several links one of whose end cuts runs past the link
/// at its end (module docs), as the round that passes over its end face
/// ([`GeomError::PassesOverEndFace`]). `None` for every other chain: one that is concave, closed
/// or not on one line, one an end of which is no plane its blend stops on, one whose two sides
/// are not shown to go on as the same two all along ([`same_sides`]), and a changing size.
///
/// # Errors
///
/// A spent budget or a stop, or a reading of the edge that fails.
// perf: PF8942: on a convex chain of several links with two ends on walls only: the ends' edges walked,
// and where a face goes on past one of them, the section read on each edge of the chain and two
// lines cut by two planes
pub(crate) fn past_its_piece(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let mut flats = Flats::default();
    for (chain, planned) in plan.chains().iter().enumerate() {
        if planned.bend() != Bend::Convex || planned.chain().links().len() < 2 {
            continue;
        }
        let (Some(ends), Some(ask)) = (ends_of(plan, planned), asks.get(planned.ask())) else {
            continue;
        };
        // topology and tangents first: most blends go no further
        if !ends.iter().any(|&(e, v)| goes_on(body, e, v)) {
            continue;
        }
        if !on_one_line(body, planned, ends) {
            continue;
        }
        budget.charge(1)?;
        let Some(sections) = sections_of(body, (chain, planned), ask, &mut flats, budget, cx)?
        else {
            continue;
        };
        let read = |e: EdgeId| sections.iter().find(|(x, _)| *x == e).map(|(_, r)| r);
        let [(ea, va), (eb, vb)] = ends;
        let (Some(ra), Some(rb)) = (read(ea), read(eb)) else {
            continue;
        };
        let accuracy = sections
            .iter()
            .filter_map(|(e, _)| body.edge(*e))
            .map(|e| crate::chain::accuracy(body, e))
            .fold(0.0, f64::max);
        // the same two sides all along, or nothing is known of what is left between the ends
        let goes_on = |(_, r): &(EdgeId, Round)| same_sides(ra.feet, r.feet, accuracy).is_some();
        if !sections.iter().all(goes_on) {
            continue;
        }
        let (Some(a), Some(b)) = (
            taken(body, ra, (ea, va), &mut flats, budget, cx)?,
            taken(body, rb, (eb, vb), &mut flats, budget, cx)?,
        ) else {
            continue;
        };
        let size = ask.size.scale().mm();
        let mut least: Option<(f64, bool)> = None;
        // the end cut cuts the link at its end only: a plane carried on past it, into the next, would
        // leave the blend standing there (row PF8942)
        for (t, end, first) in [(&a, (ea, va), true), (&b, (eb, vb), false)] {
            let Some(own) = own_length(body, planned, end) else {
                continue;
            };
            for &(taken, carried) in &t.of {
                if carried && taken - own > accuracy {
                    let fits = (size * own / taken - FIT_MARGIN * accuracy).max(0.0);
                    if least.is_none_or(|(l, _)| fits < l) {
                        least = Some((fits, first));
                    }
                }
            }
        }
        if let Some((fits, first)) = least {
            let (edge, face) = if first { (ea, a.wall) } else { (eb, b.wall) };
            return Ok(Some(InsertError::Geom {
                chain,
                cause: GeomError::PassesOverEndFace { edge, face, fits },
            }));
        }
    }
    Ok(None)
}

/// The section of each edge of a chain; `None` where one is not read, or is not carried straight
/// along its edge.
fn sections_of(
    body: &Brep,
    (chain, planned): (usize, &Planned),
    ask: &BlendAsk,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<(EdgeId, Round)>>, InsertError> {
    let nets = Nets::default();
    let mut found = Vec::new();
    for e in planned
        .chain()
        .links()
        .iter()
        .flat_map(|l| l.pieces().iter())
    {
        let r = section(
            body,
            chain,
            planned.ask(),
            ask,
            e,
            false,
            &nets,
            flats,
            budget,
            cx,
        )?;
        match r {
            Ok(r)
                if r.turned.is_none()
                    && r.taper.is_none()
                    && r.walls.iter().all(Option::is_none) =>
            {
                found.push((e, r));
            }
            _ => return Ok(None),
        }
    }
    Ok(Some(found))
}

/// How far from its end `v` the chain's link over `e` there runs.
fn own_length(body: &Brep, planned: &Planned, (e, v): (EdgeId, VertexId)) -> Option<f64> {
    let from = body.vertex(v)?.point();
    planned
        .chain()
        .links()
        .iter()
        .filter(|l| !l.covers(e))
        .flat_map(|l| l.pieces().iter())
        .filter_map(|x| body.edge(x))
        .flat_map(|x| [x.start().point(), x.end().point()])
        .map(|p| (p - from).length())
        .min_by(f64::total_cmp)
}

/// For each side of `a`, which side of `b` it goes on as, both sections of one straight run: the two feet
/// lie at the same places from the line, within `tol`. A foot and the line span the side's plane,
/// so the same foot is the same plane and the same contact line, whatever faces the side is
/// divided into and in whichever order an edge holds them. `None` where the two sides do not both go on, or
/// could go on either way round.
fn same_sides(a: [Vec3; 2], b: [Vec3; 2], tol: f64) -> Option<[usize; 2]> {
    let goes_on = |sides: [usize; 2]| {
        a.iter()
            .zip(sides)
            .all(|(p, k)| b.get(k).is_some_and(|q| (*p - *q).length() <= tol))
    };
    match [[0, 1], [1, 0]].map(goes_on) {
        [true, false] => Some([0, 1]),
        [false, true] => Some([1, 0]),
        _ => None,
    }
}

/// The two free ends of an open chain: each its edge there and the vertex, the blend stopping on
/// the faces across it. `None` where either is another kind of end or a corner of blends.
fn ends_of(plan: &Plan, planned: &Planned) -> Option<[(EdgeId, VertexId); 2]> {
    if planned.chain().is_closed() {
        return None;
    }
    let mut ends = plan.corners().iter().filter_map(|c| {
        let &[e] = c.blended() else { return None };
        let stops = matches!(
            c.kind(),
            CornerKind::End(EndKind::OnEndFace | EndKind::RunsOut)
        );
        let ours = planned.chain().links().iter().any(|l| l.covers(e));
        (stops && ours).then(|| (e, c.vertex()))
    });
    match (ends.next(), ends.next(), ends.next()) {
        (Some(a), Some(b), None) => Some([a, b]),
        _ => None,
    }
}

/// The edges at `v`, each once.
fn at(body: &Brep, v: VertexId) -> Vec<EdgeId> {
    let mut es: Vec<EdgeId> = body
        .vertex(v)
        .into_iter()
        .flat_map(|x| x.edges().map(scx_brep::Edge::id).collect::<Vec<_>>())
        .collect();
    es.sort_unstable();
    es.dedup();
    es
}

/// Whether an edge other than `e` leaves `v` on the far side of the end of `e`: only there can
/// a face beside `e` go on past `v`.
fn goes_on(body: &Brep, e: EdgeId, v: VertexId) -> bool {
    let Some(d) = crate::runout::leaving(body, e, v) else {
        return false;
    };
    at(body, v)
        .into_iter()
        .filter(|x| *x != e)
        .any(|x| crate::runout::leaving(body, x, v).is_some_and(|w| w.dot(d) < 0.0))
}

/// Whether all of the chain lies on the line through its two ends.
fn on_one_line(body: &Brep, planned: &Planned, ends: [(EdgeId, VertexId); 2]) -> bool {
    straight_run(body, planned, ends).is_some()
}

/// [`on_one_line`], `None` where a part of it is not shown to.
fn straight_run(body: &Brep, planned: &Planned, ends: [(EdgeId, VertexId); 2]) -> Option<()> {
    let [a, b] = [
        body.vertex(ends[0].1)?.point(),
        body.vertex(ends[1].1)?.point(),
    ];
    let u = unit(b - a)?;
    let off = |p: Point3| {
        let w = p - a;
        (w - u * w.dot(u)).length()
    };
    for link in planned.chain().links() {
        for e in link.pieces().iter() {
            let edge = body.edge(e)?;
            let tol = crate::chain::accuracy(body, edge);
            let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            line_of(curve, *interval, tol)?;
            if off(edge.start().point()) > tol || off(edge.end().point()) > tol {
                return None;
            }
        }
    }
    Some(())
}

/// What the wall at the end `v` of edge `e` takes of the contact lines of `r`; `None` where the
/// end has no one planar wall; a piece of a curved wall so short that it reads flat is none
/// ([`curves_away`]). `r` is carried straight along the edge ([`sections_of`]).
fn taken(
    body: &Brep,
    r: &Round,
    (e, v): (EdgeId, VertexId),
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Taken>, InsertError> {
    let es = at(body, v);
    let Some((wall, pv)) = end_face(body, e, &es).zip(body.vertex(v).map(scx_brep::Vertex::point))
    else {
        return Ok(None);
    };
    let Some(n) = flats.outward(body, wall, budget, cx)? else {
        return Ok(None);
    };
    let (d, feet, _) = at_end(r, v);
    let mut of = [(0.0, false); 2];
    for ((slot, foot), face) in of.iter_mut().zip(feet).zip(r.faces) {
        let side = es.iter().copied().find(|x| {
            *x != e
                && body
                    .edge(*x)
                    .is_some_and(|x| x.fins().any(|f| f.face == face))
        });
        let (Some(w), Some(q)) = (
            side.and_then(|x| crate::runout::leaving(body, x, v)),
            rail_on_plane(r, d, pv, foot, n),
        ) else {
            return Ok(None);
        };
        // one piece of a curved wall, however flat it reads: the blend ends on its tangent plane
        // and takes the corner as far back as that leaves it (row PF6136, D120)
        if curves_away(body, wall, &es, (q - pv).length(), budget, cx)? {
            return Ok(None);
        }
        // the side edge leaves away from the foot: the face's angle at the vertex is more than
        // a half turn, and the plane meets the line within the face
        *slot = ((q - pv).dot(d), w.dot(foot) < 0.0);
    }
    Ok(Some(Taken { wall, of }))
}

/// Whether `wall`, read flat, is shown to be one piece of a curved wall, a spline nose's first
/// 0.02 mm: it runs on smoothly into another face over an edge not at the vertex (`es`, the edges
/// there), and turns by more than the resolution over the way `far` that its plane is carried, and
/// by more than its own rounding. Where one of the two is not shown the wall is the plane read for
/// it. A plane wall stored as a net ends at a crease, and its rounding carried far enough passes
/// any bound on the turn alone.
fn curves_away(
    body: &Brep,
    wall: FaceId,
    es: &[EdgeId],
    far: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some((turn, rounding)) = turn_of(body, wall) else {
        return Ok(false);
    };
    if turn <= rounding || turn * far <= body.resolution().zone().mm() {
        return Ok(false);
    }
    let sides: Vec<EdgeId> = body
        .face(wall)
        .into_iter()
        .flat_map(scx_brep::Face::loops)
        .flat_map(|l| l.uses().map(|u| u.edge().id()))
        .filter(|x| !es.contains(x))
        .collect();
    for x in sides {
        match crate::chain::smooth_seam(body, x, budget, cx.stop) {
            Ok(true) => return Ok(true),
            Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(TraceError::Stopped) => return Err(InsertError::Stopped),
            Ok(false) | Err(_) => {}
        }
    }
    Ok(false)
}

/// The most the unit normals of `wall` are seen to stand off the one at its middle, as a sine (read
/// at its corners and the middles of its sides), and how much of that may be rounding: the points'
/// own over the shorter way across the wall. Not held to the plane read for a net
/// ([`Nets`]), which may stand a little off it: that is no turn of the wall.
fn turn_of(body: &Brep, wall: FaceId) -> Option<(f64, f64)> {
    let f = body.face(wall)?;
    let over = crate::flat::patch(f)?;
    let at =
        |a: f64, b: f64| Point2::new(over.x_interval().evaluate(a), over.y_interval().evaluate(b));
    let normal = |uv: Point2| {
        let n = f.surface().normal(uv, [scx_nurbs::Approach::Above; 2])?;
        Some(Vec3::from(n))
    };
    let mid = normal(at(0.5, 0.5))?;
    let turn = [0.0, 0.5, 1.0]
        .into_iter()
        .flat_map(|a| [0.0, 0.5, 1.0].map(|b| at(a, b)))
        .filter_map(normal)
        .map(|m| m.cross(mid).length())
        .fold(0.0, f64::max);
    let point = |a: f64, b: f64| f.surface().point(at(a, b));
    let across = (point(1.0, 0.5) - point(0.0, 0.5))
        .length()
        .min((point(0.5, 1.0) - point(0.5, 0.0)).length());
    let size = point(0.5, 0.5).to_vec().length() + across;
    Some((turn, 64.0 * f64::EPSILON * size / across))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Both sides are matched together, in either order; one alone, or either way round, is none.
    #[test]
    fn a_side_goes_on_where_its_foot_does() {
        let (top, wall) = (Vec3::new(2.5, 0.0, 0.0), Vec3::new(0.0, 0.0, -2.5));
        let near = top + Vec3::new(0.0, 0.0, 1e-9);
        assert_eq!(same_sides([top, wall], [near, wall], 1e-6), Some([0, 1]));
        assert_eq!(same_sides([top, wall], [wall, near], 1e-6), Some([1, 0]));
        let other = Vec3::new(2.4, 0.0, 0.7);
        assert_eq!(same_sides([top, wall], [wall, other], 1e-6), None);
        assert_eq!(same_sides([top, wall], [wall, wall], 1e-6), None);
        assert_eq!(same_sides([top, top], [top, top], 1e-6), None);
    }
}
