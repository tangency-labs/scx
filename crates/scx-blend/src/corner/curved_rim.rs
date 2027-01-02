// Written for solidcorex. Apache-2.0.
//! A smaller round between two cylindrical walls that meet a rounded planar rim, in two passes
//! (row `PF6517`; the pin's #34094, `blend::blend_corner::mixed_saddle::curved_rim_plan` and
//! `wall_mitre`): the rim first, then the wall's round running on along the rim's mitre.
//!
//! On a plane square to the two walls the rim's rounds are tori (a straight part of the rim
//! gives a cylinder). At a wall edge their crossing, the rim's mitre, leaves along the walls'
//! common ruling and ends where the rim's rails cross on the plane. There the two rounds'
//! normals agree, so a smaller ball rolled along the crossing closes up at that point
//! ([`crate::TraceEnd::Vanishes`]): the corner needs no setback, which a neighbouring mitre of
//! the same rim can cut off (a scalloped knob: the side left between two scallops is shorter
//! than the two setbacks on it).
//!
//! The single pass builds such a corner with a setback fill, so the passes are taken up front
//! where the setbacks have no room there ([`cut_off`]). Where they have it and only the fill
//! itself is not certified, which building it tells, the passes run after that refusal
//! ([`uncertified`]), as the pin runs them: a selection that builds keeps its result.

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::saddle::{Along, Saddle, SaddleCorner};
use super::{CornerRoute, SetbackError, ball_round, bend_of, classify, closed_setbacks};
use crate::fill::FillError;
use crate::insert::{InsertError, MadeFace};
use crate::on_edge::{face_edges, faces_of};
use crate::plan::Plan;
use crate::planar_fill::PlanarFillRefusal;
use crate::{BlendAsk, BlendOptions, CornerChoice};

/// How square (a sine) the walls stand to the plane: the rounding a mitre's two evaluations
/// agree within (the pin's `section_mitre::AGREE`).
const SQUARE: f64 = 1e-12;

/// The passes of `asks` where they are the whole rim of a plane face at one radius `r` and
/// smaller rounds on edges between two cylinders square to that plane, at least one of them
/// ending on the rim (module docs): the rim's edges first, with each such end's join. All are
/// a ball's circular rounds, the three edges at each join are of one convexity and the only
/// ones there, and the wall edge is longer than `r` by the resolution. `None` where any of
/// this fails, or a corner style is picked at a join.
///
/// Work: one pass over the asks, the rim face's edges and each smaller edge's ends.
pub(crate) fn curved_rim(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
) -> Option<Saddle> {
    let mut picked: Vec<(EdgeId, f64)> = Vec::new();
    for &e in asks.iter().flat_map(|a| &a.edges) {
        if !ball_round(plan, asks, e) {
            return None;
        }
        // an edge's own ask, not its chain's first
        let own = asks.iter().find(|a| a.edges.contains(&e))?;
        picked.push((e, own.size.radius()?.mm()));
    }
    let r = picked.iter().map(|&(_, s)| s).fold(0.0, f64::max);
    let (rim, walls): (Vec<_>, Vec<_>) = picked.iter().partition(|&&(_, s)| s >= r);
    let rim: Vec<EdgeId> = rim.into_iter().map(|(e, _)| e).collect();
    if walls.is_empty() || rim.len() < 2 {
        return None;
    }
    // the whole rim together: an edge of it not asked still ends at a turn of the rim, which
    // decides where the rails beside it stop
    let (plane, normal) = faces_of(body, *rim.first()?).into_iter().find_map(|f| {
        let Surface::Plane(p) = body.face(f)?.surface() else {
            return None;
        };
        let all = face_edges(body, f);
        (all.len() == rim.len() && all.iter().all(|e| rim.contains(e)))
            .then(|| (f, Vec3::from(p.frame().z())))
    })?;
    let room = r + body.resolution().approx().mm();
    let mut corners = Vec::new();
    for (wall, radius) in walls {
        let edge = body.edge(wall)?;
        let ends = edge.ends();
        for v in ends {
            let star: Vec<EdgeId> = body.vertex(v)?.edges().map(scx_brep::Edge::id).collect();
            let on_rim: Vec<EdgeId> = star.iter().copied().filter(|e| rim.contains(e)).collect();
            if on_rim.is_empty() {
                continue;
            }
            let &[left, right] = on_rim.as_slice() else {
                return None;
            };
            if left == right || star.len() != 3 || opts.corner_style(v) != CornerChoice::Auto {
                return None;
            }
            // the walls' common ruling, so as long as its ends are apart
            let [a, b] = ends;
            let long = (body.vertex(a)?.point() - body.vertex(b)?.point()).length();
            let sides = faces_of(body, wall);
            let square = |f: &FaceId| {
                body.face(*f).is_some_and(|x| {
                    matches!(x.surface(), Surface::Cylinder(c)
                        if Vec3::from(c.frame().z()).cross(normal).length()
                            <= SQUARE * normal.length())
                })
            };
            if long <= room || sides.len() != 2 || !sides.iter().all(square) {
                return None;
            }
            let bend = bend_of(plan, wall)?;
            if [left, right]
                .iter()
                .any(|&e| bend_of(plan, e) != Some(bend))
            {
                return None;
            }
            corners.push(SaddleCorner {
                vertex: v,
                odd: left,
                pair: [wall, wall],
                runs: [vec![wall], Vec::new()],
                radius,
                along: Along::Mitre {
                    plane,
                    rim: [left, right],
                },
                nets: false,
                beside: false,
            });
        }
    }
    (!corners.is_empty()).then_some(Saddle {
        first: rim,
        corners,
        rolled: false,
        owed: Vec::new(),
        doubt: None,
        in_turn: false,
        used_up: Vec::new(),
        limits: Vec::new(),
    })
}

/// Whether `asks` can have [`curved_rim`]'s passes, read before anything is planned: rounds of
/// two sizes or more, one under the largest on an edge between two cylinders. Necessary only.
pub(crate) fn may_have(body: &Brep, asks: &[BlendAsk]) -> bool {
    let radius = |a: &BlendAsk| a.size.radius().map(scx_num::units::Length::mm);
    let largest = asks.iter().filter_map(radius).fold(0.0, f64::max);
    asks.iter()
        .filter(|a| radius(a).is_some_and(|r| r < largest))
        .flat_map(|a| &a.edges)
        .any(|&e| {
            let sides = faces_of(body, e);
            sides.len() == 2
                && sides.iter().all(|&f| {
                    body.face(f)
                        .is_some_and(|x| matches!(x.surface(), Surface::Cylinder(_)))
                })
        })
}

/// The first corner of `saddle` ([`curved_rim`]'s) the single pass would fill from default
/// setbacks that do not fit on an edge there. The hole reads the same setbacks before any fill
/// is tried and nothing after shortens them, so the single pass is sure to refuse it.
pub(crate) fn cut_off(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    saddle: &Saddle,
) -> Option<(VertexId, SetbackError)> {
    saddle.corners.iter().find_map(|c| {
        let corner = plan.corners().iter().find(|k| k.vertex() == c.vertex)?;
        if !matches!(
            classify(body, plan, asks, corner, opts),
            CornerRoute::ViaSetback { .. }
        ) {
            return None;
        }
        match closed_setbacks(body, plan, asks, corner, opts) {
            Err(why @ SetbackError::TooLong { .. }) => Some((c.vertex, why)),
            _ => None,
        }
    })
}

/// Whether `refused` is the single pass's fill at a corner of `saddle` not certified: the one
/// refusal the passes are tried after (RD109). Any other, or one at another vertex, stands.
pub(crate) fn uncertified(refused: &InsertError, saddle: &Saddle) -> bool {
    matches!(
        refused,
        InsertError::Fill {
            vertex,
            cause: FillError::Planar(PlanarFillRefusal::NotCertified),
        } if saddle.corners.iter().any(|c| c.vertex == *vertex)
    )
}

/// The rim's mitre over a wall edge after the first pass, on its body `at`: the one edge between
/// a face made for one of the edges `rim` and a face made for the other (`made`), from the wall's
/// end `top` to a vertex of one of `planes`, what the pass left of the rim's plane. `None` where
/// there is none (a turn swept or filled there) or more than one.
pub(crate) fn wall_mitre(
    at: &Brep,
    made: &[MadeFace],
    rim: [EdgeId; 2],
    top: VertexId,
    planes: &[FaceId],
) -> Option<EdgeId> {
    let of = |f: FaceId| made.iter().find(|m| m.face == f).map(|m| m.edge);
    let on_plane = |v: VertexId| {
        at.vertex(v).is_some_and(|x| {
            x.edges()
                .any(|e| e.fins().any(|f| planes.contains(&f.face)))
        })
    };
    let mut mitres = at.vertex(top)?.edges().filter(|e| {
        let [u, v] = e.ends();
        let bands = match faces_of(at, e.id()).as_slice() {
            &[f, g] => (of(f), of(g)),
            _ => return false,
        };
        (bands == (Some(rim[0]), Some(rim[1])) || bands == (Some(rim[1]), Some(rim[0])))
            && on_plane(if u == top { v } else { u })
    });
    match (mitres.next(), mitres.next()) {
        (Some(e), None) => Some(e.id()),
        _ => None,
    }
}

/// The end of `pieces`, what the first pass left on `at` of a wall edge, nearest its old end at
/// `corner`: a wall edge is a line, so its pieces lie along it on one side of that end.
pub(crate) fn wall_top(at: &Brep, pieces: &[EdgeId], corner: Point3) -> Option<VertexId> {
    pieces
        .iter()
        .filter_map(|&e| at.edge(e))
        .flat_map(scx_brep::Edge::ends)
        .filter_map(|v| Some((v, (at.vertex(v)?.point() - corner).length())))
        .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)))
        .map(|(v, _)| v)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use crate::setback::HoleError;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made;

    /// The passes follow the fill's failed certificate at a corner of the plan alone: not
    /// that refusal at another vertex, another cause there, a defect or a stop.
    #[test]
    fn the_passes_follow_only_the_corners_uncertified_fill() {
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let body = made::block(&frame, [1.0; 3].map(Length::from_mm), &Document::default())
            .unwrap()
            .body;
        let v: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
        let e = body.edges().next().unwrap().id();
        let f = body.faces().next().unwrap().id();
        let saddle = Saddle {
            first: vec![e],
            corners: vec![SaddleCorner {
                vertex: v[0],
                odd: e,
                pair: [e, e],
                runs: [vec![e], Vec::new()],
                radius: 1.0,
                along: Along::Mitre {
                    plane: f,
                    rim: [e, e],
                },
                nets: false,
                beside: false,
            }],
            rolled: false,
            owed: Vec::new(),
            doubt: None,
            in_turn: false,
            used_up: Vec::new(),
            limits: Vec::new(),
        };
        let fill = |vertex, cause| InsertError::Fill { vertex, cause };
        let uncertain = || FillError::Planar(PlanarFillRefusal::NotCertified);
        assert!(uncertified(&fill(v[0], uncertain()), &saddle));
        for other in [
            fill(v[1], uncertain()),
            fill(v[0], FillError::NotPlane { face: f }),
            fill(
                v[0],
                FillError::Hole(HoleError::Setback(SetbackError::NotLine { edge: e })),
            ),
            InsertError::Full,
            InsertError::Stopped,
        ] {
            assert!(!uncertified(&other, &saddle), "{other:?}");
        }
    }
}
