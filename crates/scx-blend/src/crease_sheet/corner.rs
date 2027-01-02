// Written for solidcorex. Apache-2.0.
//! An open round whose rail leaves across the next edge of its face (#2399). The
//! end plane and the wall beyond the corner cut the sheet together. Neither rail
//! need reach the last section that still has some of its arc in the body.

use scx_boolean::Cut;
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::{Section, Size};

use crate::trace::room::EndCut;
use crate::{Bend, InsertError, Leave, Overflow, Plan, Run, TraceError};

/// The two faces meeting at the corner the rail passed.
#[derive(Clone, Copy, Debug)]
pub(super) struct Across {
    pub(super) plane: FaceId,
    pub(super) wall: FaceId,
    /// The edge the rail crosses.
    rim: EdgeId,
    /// The cylinder bounding the opposite end of the round, if present.
    pub(super) opposite: Option<FaceId>,
}

impl Across {
    /// The split parts the two cuts at their crossing. Locate each remaining
    /// stretch by its middle, as for a rail. The imprint then checks the curve
    /// against that face and the stitch has to match its entire length.
    pub(super) fn holds(
        self,
        body: &Brep,
        g: FaceId,
        edge: Edge<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        if g != self.plane && g != self.wall && Some(g) != self.opposite {
            return Ok(false);
        }
        let Some(mid) = edge.middle() else {
            return Ok(false);
        };
        match scx_bodyq::point_on_face(body, g, mid, body.resolution().zone(), budget, stop) {
            Ok(foot) => Ok(foot.is_some()),
            Err(scx_bodyq::BodyqError::Exhausted { limit }) => Err(Exhausted { limit }.into()),
            Err(scx_bodyq::BodyqError::Cancelled) => Err(InsertError::Stopped),
            Err(_) => Ok(false),
        }
    }

    /// At first contact the cut across the groove can still coincide with
    /// its rim. The rail on the cone has now divided the rim. Use a piece
    /// only when both ends match and the whole cut is proved on that piece.
    /// The stitch checks both directed distances before joining the edges.
    pub(super) fn on_rim(
        self,
        body: &Brep,
        changes: &Changes,
        cut: &Cut,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<EdgeId>, InsertError> {
        let Some(over) = cut.interval() else {
            return Ok(None);
        };
        let zone = body.resolution().zone().mm();
        let [a, b] = [over.min(), over.max()].map(|t| cut.curve().point(t));
        let mut found = None;
        for id in changes.edges.kept(self.rim) {
            cx.stop.check()?;
            budget.charge(1)?;
            let Some(EdgeShape::Curve {
                curve: rim @ Curve::Circle(_),
                interval,
            }) = body.edge(id).map(Edge::shape)
            else {
                continue;
            };
            let [p, q] = [interval.min(), interval.max()].map(|t| rim.point(t));
            let same = |p, q| a.distance(p) <= zone && b.distance(q) <= zone;
            if (same(p, q) || same(q, p))
                && super::runs_along(
                    (cut.curve(), over),
                    &Cut::over(rim.clone(), *interval),
                    zone,
                    budget,
                    cx,
                )?
            {
                if found.is_some() {
                    return Ok(None);
                }
                found = Some(id);
            }
        }
        Ok(found)
    }

    /// Whether the arc about `centre` between its feet `p` and `q` is out of the body: each part
    /// of it past the end's plane, or in the bore the rail ran onto. Beside a bore the ball's foot
    /// on the cone comes near the cone's tip before the whole arc is past the plane, and no net
    /// is certified there. Read at points of the arc: this sizes the net only, and the split
    /// still has to cut away its end section.
    fn arc_out(
        self,
        body: &Brep,
        (cut, inner): (&EndCut, Option<Point3>),
        centre: Point3,
        [p, q]: [Point3; 2],
    ) -> bool {
        const PARTS: u32 = 16;
        if cut.arc_past(centre, [p, q]) {
            return true;
        }
        let Some(Surface::Cylinder(c)) = body.face(self.wall).map(scx_brep::Face::surface) else {
            return false;
        };
        let axis = c.frame().z().as_vec();
        let off = |x: Point3| (x - c.frame().origin()).project_to_plane(axis).length();
        // a bore: the picked edge's middle, on the body, is outside the cylinder
        let bore = inner.is_some_and(|m| off(m) > c.radius().mm());
        let (a, b) = (p - centre, q - centre);
        let r = 0.5 * (a.length() + b.length());
        let at = |i: u32| {
            let t = f64::from(i) / f64::from(2 * PARTS);
            let way = (a * (1.0 - t) + b * t).normalized()?;
            Some(centre + way.as_vec() * r)
        };
        // each half part is no longer than from its point to the next: a point that stands that
        // far out has its whole half out with it, the corner of the plane and the bore included
        bore && (0..=2 * PARTS).all(|i| {
            let next = if i == 0 { 1 } else { i - 1 };
            let (Some(x), Some(y)) = (at(i), at(next)) else {
                return false;
            };
            cut.past(x, y) || off(x) + 1.01 * x.distance(y) < c.radius().mm()
        })
    }

    /// Size the sheet at a cylindrical end by the tangent plane at its
    /// vertex. Beyond the supporting plane the entire section clears the
    /// cylinder. The cylinder itself still cuts the sheet.
    fn other_cut(self, body: &Brep, run: &Run, end: usize) -> Option<EndCut> {
        let edge = body.edge(run.lead())?;
        let at = body.vertex(*edge.ends().get(end)?)?.point();
        let Surface::Cylinder(c) = body.face(self.opposite?)?.surface() else {
            return None;
        };
        let axis = c.frame().z().as_vec();
        let radial = (at - c.frame().origin()).project_to_plane(axis);
        let plane = Frame::new(at, radial, axis)?;
        EndCut::new(&[plane], edge.middle()?)
    }
}

/// A rail of the plane/cone intersection crossed the next sharp edge bordering
/// the end plane. The straight generator of a cone has its own trim.
///
/// The edges and uses it walks are charged as they are read.
pub(super) fn across(
    body: &Brep,
    edge: EdgeId,
    leave: &Leave,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Across>, InsertError> {
    let Some((edge, faces)) = picked(body, edge, leave) else {
        return Ok(None);
    };
    let Some(&v) = edge.ends().get(leave.end()) else {
        return Ok(None);
    };
    let Some(plane) = end_at(body, v, faces, budget, stop)? else {
        return Ok(None);
    };
    let wall = leave.onto();
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    if !matches!(surface(plane), Some(Surface::Plane(_)))
        || !matches!(
            surface(wall),
            Some(Surface::Plane(_) | Surface::Cylinder(_))
        )
        || wall == plane
    {
        return Ok(None);
    }
    let Some(crossed) = body.edge(leave.edge()) else {
        return Ok(None);
    };
    if crossed.ends().contains(&v) {
        return Ok(None);
    }
    // The edge from the picked vertex to the corner is on the end plane and
    // on the support that lost the rail.
    let mut support = None;
    for fin in crossed.fins() {
        stop.check()?;
        budget.charge(1)?;
        if faces.contains(&fin.face) {
            support = Some(fin.face);
            break;
        }
    }
    let (Some(support), Some(at)) = (support, body.vertex(v)) else {
        return Ok(None);
    };
    let mut opposite = None;
    if let Some(w) = edge.ends().into_iter().find(|&w| w != v) {
        opposite = end_at(body, w, faces, budget, stop)?
            .filter(|&g| matches!(surface(g), Some(Surface::Cylinder(_))));
    }
    for e in at.edges() {
        stop.check()?;
        budget.charge(1)?;
        if !e.ends().iter().any(|w| crossed.ends().contains(w)) {
            continue;
        }
        let mut on = [false; 2];
        for fin in e.fins() {
            stop.check()?;
            budget.charge(1)?;
            on = [on[0] || fin.face == plane, on[1] || fin.face == support];
        }
        if on == [true; 2] {
            return Ok(Some(Across {
                plane,
                wall,
                rim: leave.edge(),
                opposite,
            }));
        }
    }
    Ok(None)
}

/// The one face at `v` that is not among `known`, each edge and use of it read charged; `None`
/// where there is none, or a second, at which the walk ends.
fn end_at(
    body: &Brep,
    v: VertexId,
    known: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, InsertError> {
    let Some(at) = body.vertex(v) else {
        return Ok(None);
    };
    let mut end = None;
    for e in at.edges() {
        stop.check()?;
        budget.charge(1)?;
        for fin in e.fins() {
            stop.check()?;
            budget.charge(1)?;
            if known.contains(&fin.face) || end == Some(fin.face) {
                continue;
            }
            if end.is_some() {
                return Ok(None);
            }
            end = Some(fin.face);
        }
    }
    Ok(end)
}

/// The picked edge where it is a sharp hyperbola between a plane and a cone, with the two faces.
fn picked<'a>(body: &'a Brep, edge: EdgeId, leave: &Leave) -> Option<(Edge<'a>, [FaceId; 2])> {
    let edge = body.edge(edge)?;
    if leave.smooth()
        || leave.contact().is_some()
        || !matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Hyperbola(_),
                ..
            }
        )
    {
        return None;
    }
    let mut fins = edge.fins();
    let faces = [fins.next()?.face, fins.next()?.face];
    let [a, b] = faces;
    if !matches!(
        (body.face(a)?.surface(), body.face(b)?.surface()),
        (Surface::Plane(_), Surface::Cone(_)) | (Surface::Cone(_), Surface::Plane(_))
    ) {
        return None;
    }
    Some((edge, faces))
}

/// The corners passed by one constant-radius round with its own supports throughout: each with
/// the end of the run it is at and the plane that bounds the run there. One leave, or one at each
/// end (a flat whose rail passes the side of the block at one end while the rail on the cone
/// passes the groove at the other). None where a leave is no such corner.
pub(super) fn at_ends(
    body: &Brep,
    plan: &Plan,
    run: &Run,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Across, usize, EndCut)>, InsertError> {
    let none = Vec::new();
    let [one] = plan.chains() else {
        return Ok(none);
    };
    let leaves = match plan.overflows() {
        [Overflow::Leaves { leave, .. }] => vec![leave],
        [
            Overflow::Leaves { leave: a, .. },
            Overflow::Leaves { leave: b, .. },
        ] if a.end() != b.end() => {
            vec![a, b]
        }
        _ => return Ok(none),
    };
    if one.bend() != Bend::Convex
        || one.chain().is_closed()
        || one.chain().links().len() != 1
        || run.blend().section() != Section::Circle
        || !matches!(run.blend().size(), Size::Constant(_))
    {
        return Ok(none);
    }
    let mut corners = Vec::new();
    for leave in leaves {
        let Some(across) = across(body, run.lead(), leave, budget, stop)? else {
            return Ok(none);
        };
        let cut = || {
            let Surface::Plane(p) = body.face(across.plane)?.surface() else {
                return None;
            };
            let middle = body.edge(run.lead())?.middle()?;
            EndCut::new(core::slice::from_ref(p.frame()), middle)
        };
        let Some(cut) = cut() else {
            return Ok(none);
        };
        corners.push((across, leave.end(), cut));
    }
    Ok(corners)
}

/// Carry the net on over the trace's own spans at each corner, marching on as for an open
/// end if necessary. Stop at the first span whose far arc clears the plane.
/// This sizes the net only. The split still has to cut away its end section.
pub(super) fn run_on(
    body: &Brep,
    run: &Run,
    corners: &[(Across, usize, EndCut)],
    piece: &mut super::Piece,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, InsertError> {
    let mut on: Option<Run> = None;
    for (across, end, cut) in corners {
        // At the other end the last rail can finish right on the cylinder.
        // Leave room to section it there too, clear of the net's last corner.
        let other = 1 - end;
        let there = across.other_cut(body, run, other);
        let there = there.as_ref().map(|cut| (other, cut, None));
        for at in [Some((*end, cut, Some(*across))), there]
            .into_iter()
            .flatten()
        {
            let runs = [on.as_ref().unwrap_or(run), run];
            on = past(body, runs, at, piece, tol, budget, stop)?.or(on);
        }
    }
    Ok(on)
}

fn past(
    body: &Brep,
    [run, traced]: [&Run; 2],
    (end, cut, beside): (usize, &EndCut, Option<Across>),
    piece: &mut super::Piece,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, InsertError> {
    let Some(to) = piece.over.get_mut(end) else {
        return Ok(None);
    };
    let inner = body.edge(run.lead()).and_then(Edge::middle);
    let mut reached = |r: &Run, budget: &mut Budget| -> Result<bool, InsertError> {
        let mut spans = r.spans().iter();
        let lower = end == 0;
        while let Some(span) = if lower {
            spans.next_back()
        } else {
            spans.next()
        } {
            stop.check()?;
            budget.charge(1)?;
            let [a, b] = span.t();
            let t = if lower { a } else { b };
            if (lower && t >= *to) || (!lower && t <= *to) {
                continue;
            }
            let seeds = r.blend().supports().each_ref().map(|s| s.rail().point(t));
            let Ok(st) = r.blend().station_from(t, seeds) else {
                continue;
            };
            *to = t;
            let out = match beside {
                Some(c) => c.arc_out(body, (cut, inner), st.centre(), st.feet()),
                None => cut.arc_past(st.centre(), st.feet()),
            };
            if out {
                return Ok(true);
            }
        }
        Ok(false)
    };
    if reached(run, budget)? {
        return Ok(None);
    }
    // no crossing of the end faces is known past the run's limit there
    let at = (end, 0.0);
    let on = match crate::trace::past_end(body, [run, traced], at, Some(cut), tol, budget, stop) {
        Ok(Some(on)) => on,
        Err(TraceError::Exhausted(x)) => return Err(x.into()),
        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
        Ok(None) | Err(_) => return Ok(None),
    };
    reached(&on, budget)?;
    piece.blend = on.blend().clone();
    Ok(Some(on))
}

#[cfg(test)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::units::Length;

    use super::*;

    /// The face at a block's corner beside the two given is found for a payment an edge and a use,
    /// and two such faces end the walk; a grant or a stop short of it ends it too.
    #[test]
    fn the_walk_round_a_corner_is_paid() {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let side = Length::from_mm(2.0);
        let body = scx_make::block(&Frame::WORLD, [side; 3], &mut cx)
            .unwrap()
            .body;
        let v = body.vertices().next().unwrap();
        let mut at: Vec<FaceId> = v.edges().flat_map(|e| e.fins().map(|f| f.face)).collect();
        at.sort_unstable();
        at.dedup();
        let [a, b, c] = *at.as_slice() else {
            panic!("{at:?}");
        };
        let walk = |known: [FaceId; 2], limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let end = end_at(&body, v.id(), known, &mut budget, stop);
            (end, budget.used())
        };
        // three edges of two uses each
        let (end, used) = walk([a, b], u64::MAX, &stop);
        assert_eq!((end.unwrap(), used), (Some(c), 9));
        let (two, used) = walk([a, a], u64::MAX, &stop);
        assert!(two.unwrap().is_none() && used <= 9);
        for limit in 0..9 {
            let (short, _) = walk([a, b], limit, &stop);
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{limit}");
        }
        stop.set();
        let (stopped, used) = walk([a, b], u64::MAX, &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)) && used == 0);
    }
}
