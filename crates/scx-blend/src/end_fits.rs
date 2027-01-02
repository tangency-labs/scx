// Written for solidcorex. Apache-2.0.
//! Whether each blend's end section lies on its end face (row `PF819`; the pin's
//! `end_sections_fit_their_faces`, WR-631): the rib a blend ends on, from one support's edge
//! of the end face to the other's, cuts the corner off the face. The face is one face still
//! only where its boundary elsewhere is clear of the rib and of the corner cut off. Where a
//! lip, a boss or a notch of the face is not, trimming the face on the rib leaves loops that
//! cross, so the end is an [`Overflow::End`] and the blend is made by the crease trim
//! ([`crate::crease`]), as the pin makes it by its cliff overflow.
//!
//! | pin (`fillet_solver/p5/end_sections_fit.rs`) | here |
//! |---|---|
//! | the section's curve classified on the end face | the face's edges met with the blend's surface ([`At::leaves`]) |
//! | `boundary_requires_cut`: a crossed edge concave, or sharp and convex under a removing blend | any contact: the crease trim's Boolean keeps or clips what stands there |
//! | judged only at a vertex of three edges (`vertex_edges.len() != 3`) | the same, by the corner's edges (row `PF1003`) |
//! | the section judged only where it runs off the face | a loop in the corner cut off and clear of the rib is found too ([`At::cut_off`]) |
//!
//! **Contact.** The rib is the end face's crossing with the blend's surface, so an edge of the
//! face meets the rib where it meets that surface: [`scx_surface::intersect_curve`] answers
//! it, certified, with no sampling. An edge that crosses the rib, touches it or has a vertex
//! on it is each a contact, where the trimmed face would lie on an edge it does not share. An
//! edge that runs along the rib is not: the section lies on the face's boundary there, which
//! the pin's classification of the section reads as on the face, not off it (row `PF5748`).
//! A contact within the reach of the rib's own ends is the end's, not one; so is one within
//! the reach of a turned-back end's `W` ([`crate::turned_back`]), which stays a vertex of the
//! end on its cap edge (row `PF1117`).
//!
//! **Not asked.** An edge of the end face that is a support's too: the blend meets a support
//! only along its rail, so such an edge meets the rib at its ends, and a rail that leaves its
//! support is a [`Overflow::Leaves`] already. An edge whose box is clear of the rib's (most).
//! A seam of the end face (the face on both its sides, row `PF2610`): the face goes on across
//! it, so the rib crossing it leaves one face that the plain trim cuts, as the pin's
//! `boundary_requires_cut` asks no cut there (a seam is neither concave nor sharp). A torus
//! groove's seam can pass beside a rim's end vertex, and asking it sent the chamfer to the
//! crease trim, which takes only a plane end face.
//!
//! **A loop with no contact** is wholly on one side of the rib. It is cut off where the segment
//! from the end face's vertex in the corner to a point of it starts between the supports and
//! reaches the point before the blend: the corner cut off is seen whole from there. That vertex
//! is the end's own, or on an end of several faces the far end of the support's edge that the
//! rail ran out along to reach the face ([`given_up`]): from a vertex off the face the segment
//! leaves the face and can pass the rib by. Where no edge at the end's vertex leads to the face,
//! the segment still starts at the end's vertex.
//!
//! **A hollow met** (a pocket's mouth, a step down: the edge met is convex) would be opened by
//! the blend. The insert asks the plain trim's room check ([`crate::room`]) first, which names
//! the largest size that fits, and the crease trim only where the check finds room. The chamfer at a
//! hole's mouth is no such hollow ([`crate::mouth_strip`], row PF14096). Any other
//! end the crease trim refuses is asked after it.
//!
//! **A net** (a law, a curvature section, row `PF822`) is met as its exact NURBS form
//! ([`crate::geom::exact_net`]): the same points at the same `uv`.
//!
//! **Not decided.** Where the search has no answer for a pair, undecided or not settled in the
//! [`WORK`] units a pair gets, the edge may cross the rib: the end is trimmed as before, and the
//! blend owes that answer (`CrossingUndecided`). A touch found on the rib stands where only its
//! crossings are not told apart, by the search or within those units: it is met, as every touch is,
//! and the end is not trimmed over it.

mod given_up;
mod used_up;

pub(crate) use used_up::used_up;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Vertex, VertexId};
use scx_curve::{Curve, CurveError, Inversion, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{CurveSurfaceHit, Surface, SurfaceError, intersect_curve};

use crate::apart::Open;
use crate::chain::read;
use crate::geom::{exact_net, padded, padded_in_period};
use crate::{
    Bend, BlendAsk, BlendFace, Chamfer, CornerKind, FaceEnd, GeomError, InsertError, Overflow,
    Plan, Rib, Size, TraceError,
};

/// The most work one edge's crossing with one blend is given: the closed forms take a few
/// units, a NURBS edge more. A circle that dips 0.002 mm into a round's net takes 27,000 to prove
/// (row PF14096, a chamfered hole's rim on a spline copy); spent short of that, the end was trimmed as
/// if the rim were clear.
pub(crate) const WORK: u64 = 65_536;

pub(crate) enum Fit {
    Clear(Vec<crate::insert::end_panel::Panel>),
    Overflows(Overflow),
}

/// The first end of `faces` (the blend faces of each chain of `plan`) whose section does not
/// lie on its end face, or the panels where all do, and whether a crossing asked on the way was left undecided.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn overflow(
    body: &Brep,
    plan: &Plan,
    rolls: &crate::overflow::OverflowPlan,
    faces: &[Vec<BlendFace>],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Fit, bool), InsertError> {
    let mut undecided = false;
    let mut panels = Vec::new();
    let consumed = rolls.consumed_sides(body, budget, stop)?;
    for (chain, (planned, faces)) in plan.chains().iter().zip(faces).enumerate() {
        for blend in faces {
            for (k, end) in blend.ends().iter().enumerate() {
                let (vertex, cuts, in_turn, shared) = match end {
                    FaceEnd::Cut { vertex, face, rib } => {
                        (*vertex, vec![(*face, rib)], &[][..], &[][..])
                    }
                    FaceEnd::Cuts {
                        vertex,
                        cuts,
                        edges,
                        faces,
                        spoke: None,
                    } => (
                        *vertex,
                        cuts.iter().map(|(f, r)| (*f, r)).collect(),
                        &faces[..],
                        &edges[..],
                    ),
                    _ => continue,
                };
                // an end at a vertex of three edges only, as the pin's (row `PF1003`): at
                // more, the end is cut by the faces round it in turn
                let Some(corner) = plan.corner(vertex).filter(|c| {
                    matches!(c.kind(), CornerKind::End(_))
                        && c.blended().len() + c.others().len() == 3
                }) else {
                    continue;
                };
                let turn = given_up::Turn {
                    others: corner.others(),
                    faces: in_turn,
                    shared,
                    supports: blend.rails().each_ref().map(crate::FaceRail::face),
                };
                for (nth, (id, rib)) in cuts.into_iter().enumerate() {
                    let (Some(face), Some(v)) = (body.face(id), body.vertex(vertex)) else {
                        continue;
                    };
                    // most end faces have no edge near the rib and one loop: nothing to ask
                    let Some((along, mut near)) = beside(face, blend, rib, reach) else {
                        continue;
                    };
                    // A rail rolled onto the next face can pass within the zone of the
                    // old strip's end. Like a support edge, the strip side this end
                    // gives up cannot cross the new loop: the trim takes it out.
                    let own = blend.at_vertex(body, vertex);
                    near.retain(|e| !consumed.contains(&(own, vertex, id, e.id())));
                    if near.is_empty() && face.loops().len() < 2 {
                        continue;
                    }
                    // a turned-back end (`crate::turned_back`) keeps its side edge's far vertex
                    // `W` on the cap edge, so an edge of the end face ending there meets the
                    // rib at the end's own vertex (row `PF1117`)
                    let w = blend
                        .turned
                        .get(k)
                        .copied()
                        .flatten()
                        .and_then(|tb| body.vertex(tb.far))
                        .map(Vertex::point);
                    let Some(mut at) = At::new(body, blend, rib, along, v.point(), reach, res)
                    else {
                        continue;
                    };
                    at.own = w;
                    if matches!(end, FaceEnd::Cut { .. })
                        && w.is_none()
                        && crate::insert::end_panel::is_strip(blend.surface())
                        && let [edge] = near.as_slice()
                        && edge.fins().any(|fin| {
                            fin.face != id
                                && body.face(fin.face).is_some_and(|f| {
                                    crate::insert::end_panel::is_strip(f.surface())
                                })
                        })
                        && let Some(panel) = crate::insert::end_panel::Panel::read(
                            body,
                            face,
                            vertex,
                            *edge,
                            rib,
                            [res.zone().mm(), reach],
                            budget,
                            stop,
                        )?
                    {
                        panels.push(panel);
                        continue;
                    }
                    let met = at.leaves(near, shared, budget, stop)?;
                    if met.is_some()
                        || (planned.bend() == Bend::Convex
                            && at.cut_off(face, nth == 0, vertex, turn, budget, stop)?)
                    {
                        let end = Overflow::End {
                            chain,
                            vertex,
                            face: id,
                            met,
                        };
                        return Ok((Fit::Overflows(end), undecided | at.undecided));
                    }
                    undecided |= at.undecided;
                }
            }
        }
    }
    Ok((Fit::Clear(panels), undecided))
}

/// The end of a round on a ledge ([`crate::free_cap::ledge_plane`]) that no free cap closes: the
/// first whose cap is not proved clear ([`crate::free_cap::on_tangent_plane`]: a slot across the
/// round's end, a face of the body through its section), or whose plane climbs out through the
/// edge's other end inside the section ([`climbs_out`]). The end is still the ledge's plane
/// (Brett, D120: built as it is drawn): the crease trim takes the corner's region down to that
/// plane from the body as it stands there ([`crate::crease`]), or refuses by name.
pub(crate) fn open_ledge(body: &Brep, plan: &Plan, asks: &[BlendAsk]) -> Option<Overflow> {
    for (chain, planned) in plan.chains().iter().enumerate() {
        for link in planned.chain().links() {
            // a pair a seam parts stands between two other edges of the blend: no end is free
            let Ok(e) = link.one() else { continue };
            let (Some(edge), Some(ask)) = (body.edge(e), asks.get(planned.ask())) else {
                continue;
            };
            let [a, b] = edge.ends();
            for (v, w) in [(a, b), (b, a)] {
                let Some(ledge) = crate::free_cap::ledge_plane(body, plan, v, e) else {
                    continue;
                };
                let Some(face) = crate::free_cap::ledge_end(body, plan, v, e) else {
                    continue;
                };
                if crate::free_cap::on_tangent_plane(plan, v, e).is_err()
                    || climbs_out(body, ask, edge, (v, ledge), w)
                {
                    return Some(Overflow::End {
                        chain,
                        vertex: v,
                        face,
                        met: None,
                    });
                }
            }
        }
    }
    None
}

/// The end of the convex blend that `refused` names as running past the far end of its side edge on a
/// cone or a cylinder (row `PF11201`, the pin's #42534): a notch less deep than the blend. The rail on
/// the wall passes under the notch's floor and meets the end face only where that is carried on past the
/// floor. The blend still ends on that surface, which the crease trim takes the region less
/// ([`crate::crease`]); an end flat across the edge would leave a step beside the notch.
///
/// Far from the origin the size that fits is not always read, and the same end is refused as a rail
/// that runs out ([`GeomError::RunOut`]). That says only that the rail's end was not found on the face,
/// nothing of a depth: the trim still has to build the end.
///
/// The same end is refused as a rib of no closed form ([`GeomError::RibNeedsGeneral`]) where the rail
/// stopped at the edge of its own face before it came to the end face's surface (row `PF14120`: a round
/// that ends on an upright round held on a groove's rim, its rail on the top stopped at the groove's
/// back wall). It is this end only where the trace says the rail stopped so, past the far end of its side
/// edge ([`crate::runout::overflows_real_edge`]).
///
/// The end is the one the rail's judgement names; the plan is not searched for it. `None` for any
/// other refusal, any other end face, and an edge whose other end touches the same face: a wall it
/// both leaves and meets is not carried on.
///
/// **Cost.** A unit an edge at the edge's other end, on such a wall only; where the rib had no closed
/// form, one more for each leave of its run, and for each edge at either end and at the far ends of those
/// on the end face.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`], never told as `None`.
pub(crate) fn past_side_edge(
    body: &Brep,
    plan: &Plan,
    refused: &InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Overflow>, InsertError> {
    let InsertError::Geom { chain, cause } = refused else {
        return Ok(None);
    };
    let (edge, face, end) = match *cause {
        GeomError::PastSideEdge {
            edge, face, end, ..
        }
        | GeomError::RunOut {
            edge,
            face,
            end: Some(end),
        } => (edge, face, Some(end)),
        GeomError::RibNeedsGeneral { edge, face } => (edge, face, None),
        _ => return Ok(None),
    };
    let curved = body
        .face(face)
        .is_some_and(|f| matches!(f.surface(), Surface::Cone(_) | Surface::Cylinder(_)));
    let convex = plan
        .chains()
        .get(*chain)
        .is_some_and(|c| c.bend() == Bend::Convex);
    if !curved || !convex {
        return Ok(None);
    }
    let end = match end {
        None => stopped_past_side(body, plan, (edge, face), budget, stop)?,
        end => end,
    };
    let Some(vertex) = end else {
        return Ok(None);
    };
    let other = match body.edge(edge).map(Edge::ends) {
        Some([a, b]) if a == vertex && b != vertex => b,
        Some([a, b]) if b == vertex && a != vertex => a,
        _ => return Ok(None),
    };
    for e in body.vertex(other).into_iter().flat_map(Vertex::edges) {
        stop.check()?;
        budget.charge(1)?;
        if e.fins().any(|n| n.face == face) {
            return Ok(None);
        }
    }
    Ok(Some(Overflow::End {
        chain: *chain,
        vertex,
        face,
        met: None,
    }))
}

/// The end of `edge` on the end face `face` where a rail stopped on a real edge of its own face, past
/// the far end of its side edge ([`crate::runout::overflows_real_edge`]).
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: a unit for each edge at either end, and at
/// the far ends of those on `face`, before they are looked over.
fn stopped_past_side(
    body: &Brep,
    plan: &Plan,
    (edge, face): (EdgeId, FaceId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<VertexId>, InsertError> {
    for v in body.edge(edge).into_iter().flat_map(Edge::ends) {
        pay_sides(body, plan, (v, edge, face), budget, stop)?;
        let off = |k| crate::runout::overflows_real_edge(body, plan, v, edge, k, face);
        if off(0) || off(1) {
            return Ok(Some(v));
        }
    }
    Ok(None)
}

/// Pays for what [`crate::runout::overflows_real_edge`] looks over at the end `v` of `edge` on the end face `face`:
/// a unit for each leave of its run, for each edge there, and for each at the far ends of those on `face`.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn pay_sides(
    body: &Brep,
    plan: &Plan,
    (v, edge, face): (VertexId, EdgeId, FaceId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let leaves = crate::runout::run_of(plan, edge).map_or(0, |(_, leaves)| leaves.len());
    crate::opposite::pay(budget, stop, leaves)?;
    for e in body.vertex(v).into_iter().flat_map(Vertex::edges) {
        crate::opposite::pay(budget, stop, 1)?;
        if !e.fins().any(|n| n.face == face) {
            continue;
        }
        for w in e.ends().into_iter().filter(|w| *w != v) {
            for _ in body.vertex(w).into_iter().flat_map(Vertex::edges) {
                crate::opposite::pay(budget, stop, 1)?;
            }
        }
    }
    Ok(())
}

/// Whether the ledge's plane at the end `v` of `edge` passes the plane face the edge ends on at
/// `w` within the section of `ask` (row `PF7246`): a nose still rising steeply at the wall, whose
/// tangent plane leaves through the block's top before the round's far rail. That rail then
/// has no length on its face, so no loop of rails and ribs closes the round's face; the region
/// is the corner between the two planes, cut where they cross.
///
/// Read in closed form, for a round or an equal chamfer along a straight edge between two
/// planes: over each support's foot, square to the edge, the height along the edge of the one
/// plane against the other's. `false` for any other end.
fn climbs_out(
    body: &Brep,
    ask: &BlendAsk,
    edge: Edge<'_>,
    (v, (at, n)): (VertexId, (Point3, Vec3)),
    w: VertexId,
) -> bool {
    let e = edge.id();
    let line = matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    );
    let (true, Some(far), Some(m)) = (
        line,
        body.vertex(w).map(Vertex::point),
        end_plane(body, e, w),
    ) else {
        return false;
    };
    let into: Vec<Vec3> = edge
        .fins()
        .filter_map(|f| crate::free_cap::into_support(body, f.face, e, v))
        .collect();
    let [a, b] = into.as_slice() else {
        return false;
    };
    let foot = match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => r.mm() * (1.0 + a.dot(*b)) / a.cross(*b).length(),
        (Size::Chamfer(Chamfer::Equal(c)), Section::Chord) => c.mm(),
        _ => return false,
    };
    let length = (far - at).length();
    let d = (far - at) * (1.0 / length);
    // how far along the edge from `v` a plane stands over a foot
    let over = |from: f64, n: Vec3, foot: Vec3| from - n.dot(foot) / n.dot(d);
    [a, b].into_iter().any(|&i| {
        let foot = i * foot;
        over(length, m, foot) - over(0.0, n, foot) <= body.resolution().approx().mm()
    })
}

/// The normal of the one plane face `e` ends on at `w`, a vertex of three edges.
fn end_plane(body: &Brep, e: EdgeId, w: VertexId) -> Option<Vec3> {
    let supports: Vec<_> = body.edge(e)?.fins().map(|f| f.face).collect();
    let mut on = body
        .vertex(w)?
        .edges()
        .flat_map(|g| g.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| !supports.contains(f));
    let first = on.next()?;
    let Surface::Plane(p) = body.face(first)?.surface() else {
        return None;
    };
    on.all(|f| f == first)
        .then(|| Vec3::from(p.normal(Point2::new(0.0, 0.0))))
}

/// A box that holds `rib` grown by `reach`, and the edges of the end face other than its
/// supports' whose boxes meet it; the box is the rib's own unless there is nothing to ask (no
/// such edge, one loop). `None` where the rib has no box.
fn beside<'a>(
    face: Face<'a>,
    blend: &BlendFace,
    rib: &Rib,
    reach: f64,
) -> Option<(Extent3d, Vec<Edge<'a>>)> {
    let supports = blend.rails().each_ref().map(crate::FaceRail::face);
    // an arc lies in its whole circle's box, which costs far less than its own and is clear of
    // most edges too
    let (first, arc) = match rib.curve() {
        Curve::Circle(c) => {
            let o = c.frame().origin();
            (
                Extent3d::from_point(o)?.expanded(c.radius().mm() + reach)?,
                true,
            )
        }
        _ => (around(rib, reach)?, false),
    };
    let mut edges: Vec<_> = face
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| {
            !e.fins().any(|f| supports.contains(&f.face))
                && !seam_of(*e, face.id())
                && meets_box(*e, &first)
        })
        .collect();
    if !arc || (edges.is_empty() && face.loops().len() < 2) {
        return Some((first, edges));
    }
    let along = around(rib, reach)?;
    edges.retain(|e| meets_box(*e, &along));
    Some((along, edges))
}

/// Whether `edge` is a seam of the end face `face` (module docs, **Not asked**).
fn seam_of(edge: Edge<'_>, face: FaceId) -> bool {
    edge.fins().len() == 2 && edge.fins().all(|f| f.face == face)
}

/// The box of `rib`, grown by `reach`.
fn around(rib: &Rib, reach: f64) -> Option<Extent3d> {
    let o = rib.over();
    let p = rib.curve().enclose_over(o.min(), o.max());
    Extent3d::from_corners(
        Point3::new(p.x.lo, p.y.lo, p.z.lo),
        Point3::new(p.x.hi, p.y.hi, p.z.hi),
    )?
    .expanded(reach)
}

/// Whether the box of `edge` meets `around`.
fn meets_box(edge: Edge<'_>, around: &Extent3d) -> bool {
    edge.bounding_box()
        .is_some_and(|b| !b.are_disjoint(around, 0.0))
}

/// One end section and what it is judged by.
struct At<'a> {
    body: &'a Brep,
    edge: EdgeId,
    /// The blend's surface as the intersectors read it: a net's exact NURBS form.
    surface: Surface,
    rib: &'a Rib,
    ends: [Point3; 2],
    /// A turned-back end's `W`, a vertex of the end too.
    own: Option<Point3>,
    /// The box of the rib, grown by the reach.
    along: Extent3d,
    /// The box of the rib's pcurve on the blend, padded.
    on_blend: Extent2d,
    /// The end's vertex, which the blend cuts off.
    vertex: Point3,
    /// Whether a crossing was left undecided.
    undecided: bool,
    reach: f64,
    res: Resolution,
}

impl<'a> At<'a> {
    fn new(
        body: &'a Brep,
        blend: &'a BlendFace,
        rib: &'a Rib,
        along: Extent3d,
        vertex: Point3,
        reach: f64,
        res: Resolution,
    ) -> Option<Self> {
        let o = rib.over();
        let q = rib.on_blend().enclose_over(o.min(), o.max());
        let enclosed = [q.x.lo, q.y.lo, q.x.hi, q.y.hi]
            .iter()
            .all(|x| x.is_finite())
            .then(|| Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi).and_then(|b| padded(&b)))
            .flatten();
        // a pcurve whose enclosure is unbounded (an ellipse on a cone's chart, a linear law's
        // round, row `PF822`): its ends' and middle's uv, padded within a period, as the
        // round's own box is read (`geom::round_box`)
        let on_blend = if let Some(b) = enclosed {
            b
        } else {
            let uv = [o.min(), o.mid(), o.max()].map(|t| rib.on_blend().point(t));
            padded_in_period(blend.surface(), &Extent2d::hull(uv)?)?
        };
        Some(Self {
            body,
            edge: blend.lead(),
            // a net is met as its exact NURBS form, the same points at the same `uv`, so the
            // rib's pcurve bounds it there (row `PF822`; the procedural form has no curve
            // intersector)
            surface: exact_net(blend.surface()).map_or_else(|| blend.surface().clone(), |(n, _)| n),
            rib,
            ends: [o.min(), o.max()].map(|t| rib.curve().point(t)),
            own: None,
            along,
            on_blend,
            vertex,
            undecided: false,
            reach,
            res,
        })
    }

    /// The first of `near` ([`beside`]) that meets the rib between its ends. An edge of
    /// `shared`, which the end's cuts meet on, is re-ended at its crossing nearest the rib's
    /// ends (the cuts' meeting, [`crate::geom`]'s crossing placed on the three faces' common
    /// point, #3062): that crossing is the end's own, wherever along the edge a grazing round
    /// reads it, and only its others are asked.
    fn leaves(
        &mut self,
        near: Vec<Edge<'_>>,
        shared: &[EdgeId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<EdgeId>, InsertError> {
        for edge in near {
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let own = shared.contains(&edge.id());
            if self.meets(curve, interval, own, budget, stop)? {
                return Ok(Some(edge.id()));
            }
        }
        Ok(None)
    }

    /// Whether a loop of the planar end face away from the cut lies in the corner the rib cuts
    /// off ([`given_up`]). [`At::leaves`] has checked crossings first. `first` for the end's cut
    /// at rail 0's end.
    fn cut_off(
        &mut self,
        face: Face<'_>,
        first: bool,
        vertex: VertexId,
        turn: given_up::Turn<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        if face.loops().len() < 2 || !matches!(face.surface(), Surface::Plane(_)) {
            return Ok(false);
        }
        let at = (face.id(), first);
        let from = given_up::seen_from(self.body, at, vertex, turn, budget, stop)?
            .and_then(|v| self.body.vertex(v))
            .map_or(self.vertex, Vertex::point);
        let Some(corner) = Extent3d::from_point(from).map(|b| b.union(self.along)) else {
            return Ok(false);
        };
        let points = given_up::loops_in(face, &corner, vertex, turn.shared, budget, stop)?;
        if points.is_empty() {
            return Ok(false);
        }
        let Some(inward) = self.inward(vertex, budget, stop)? else {
            return Ok(false);
        };
        for p in points {
            if inward.iter().any(|n| n.dot(p - self.vertex) <= 0.0) {
                continue;
            }
            let (Ok(line), Some(over)) = (Line::through(from, p), Extent1d::new(0.0, 1.0)) else {
                continue;
            };
            if !self.meets(&Curve::Line(line), &over, false, budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The inward normals of the supports at the vertex, the sides the corner lies between;
    /// `None` where the edge is not read there.
    fn inward(
        &self,
        vertex: VertexId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Vec3; 2]>, InsertError> {
        let Some(edge) = self.body.edge(self.edge) else {
            return Ok(None);
        };
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            return Ok(None);
        };
        let t = match edge.ends() {
            [a, _] if a == vertex => interval.min(),
            [_, b] if b == vertex => interval.max(),
            _ => return Ok(None),
        };
        match read(self.body, self.edge, t, budget, stop) {
            Ok(rd) => {
                let [n0, n1] = rd.n;
                let [into0, into1] = rd.into;
                Ok(Some([
                    n0 * n0.dot(into1).signum(),
                    n1 * n1.dot(into0).signum(),
                ]))
            }
            Err(TraceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(TraceError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(None),
        }
    }

    /// Whether `curve` over `interval`, on the end face's surface, meets the rib between its
    /// ends, its crossing nearest the rib's ends left out where `own` ([`At::leaves`]). A
    /// crossing not settled answers no, and is noted (module docs).
    fn meets(
        &mut self,
        curve: &Curve,
        interval: &Extent1d,
        own: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        self.meets_for(WORK, curve, interval, own, budget, stop)
    }

    /// [`Self::meets`] with a share of `most`.
    fn meets_for(
        &mut self,
        most: u64,
        curve: &Curve,
        interval: &Extent1d,
        own: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        // the pair's own units are the same whatever is left, so its answer is too (row PF13345)
        let mut share = budget.part(most);
        let met = self.meets_within(curve, interval, own, &mut share, stop);
        budget.charge(share.charged().min(most))?;
        match met {
            Ok(met) => Ok(met),
            Err(Unsettled::Stopped) => Err(InsertError::Stopped),
            // noted: met is the safe side for an end, but no proof
            Err(Unsettled::Touch) => {
                self.undecided = true;
                Ok(true)
            }
            Err(Unsettled::Spent | Unsettled::Crossing) => {
                self.undecided = true;
                Ok(false)
            }
        }
    }

    fn meets_within(
        &self,
        curve: &Curve,
        interval: &Extent1d,
        own: bool,
        share: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Unsettled> {
        let mut hits = intersect_curve(
            curve,
            interval,
            &self.surface,
            &self.on_blend,
            self.res,
            share,
            stop,
        )?;
        if own {
            let from_ends = |h: &CurveSurfaceHit| match h {
                CurveSurfaceHit::Point { point, .. } => self
                    .ends
                    .iter()
                    .map(|e| (*e - *point).length())
                    .fold(f64::INFINITY, f64::min),
                CurveSurfaceHit::Overlap { .. } => f64::INFINITY,
            };
            let nearest = hits
                .iter()
                .enumerate()
                .map(|(i, h)| (from_ends(h), i))
                .filter(|(d, _)| d.is_finite())
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .map(|(_, i)| i);
            if let Some(i) = nearest {
                hits.remove(i);
            }
        }
        for hit in hits {
            let met = match hit {
                CurveSurfaceHit::Point { point, t, .. } => {
                    self.inside(point, share, stop)?
                        && self.crosses_inside(curve, interval, t, share, stop)?
                }
                // the curve runs along the rib: the section lies on the face's boundary
                // there, not off the face, as the pin's classification of the section on
                // the end face reads it (`classify_free_curve`: on an edge, not `Unknown`).
                // An earlier pass's round ending tangent to this one at the vertex leaves
                // its end rib where this end's section lies (row PF5748, the Roll-over's
                // second pass on the stepped block): the two rounds meet along it
                CurveSurfaceHit::Overlap { .. } => false,
            };
            if met {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the contact at `t` is on the rib, clear of its ends, by the crossings it stands
    /// for where it stands for any ([`crate::apart`], row `PF947`): the edge two end faces
    /// share ends the rib, and its old vertex can be within the zone of the blend beside it.
    fn crosses_inside(
        &self,
        curve: &Curve,
        interval: &Extent1d,
        t: f64,
        share: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Unsettled> {
        let at = match crate::apart::crossings(
            curve,
            interval,
            &self.surface,
            &self.on_blend,
            t,
            self.res,
            share,
            stop,
        ) {
            Ok(at) => at,
            Err(Open::Undecided | Open::Exhausted(_)) => return Err(Unsettled::Touch),
            Err(Open::Stopped) => return Err(Unsettled::Stopped),
        };
        let none = at.is_empty();
        for (_, p) in at {
            if self.inside(p, share, stop)? {
                return Ok(true);
            }
        }
        Ok(none)
    }

    /// Whether `p` is on the rib, clear of its ends (and of a turned-back end's `W`).
    fn inside(&self, p: Point3, share: &mut Budget, stop: &Stop) -> Result<bool, Unsettled> {
        Ok(self
            .ends
            .iter()
            .chain(&self.own)
            .all(|e| (*e - p).length() > self.reach)
            && near(
                self.rib.curve(),
                &self.rib.over(),
                p,
                self.reach,
                share,
                stop,
            )?)
    }
}

/// Whether `p` is within `reach` of `curve` over `over`.
fn near(
    curve: &Curve,
    over: &Extent1d,
    p: Point3,
    reach: f64,
    share: &mut Budget,
    stop: &Stop,
) -> Result<bool, Unsettled> {
    Ok(matches!(
        curve.invert_within(p, Some(over), share, stop)?,
        Inversion::Inside(x) if x.distance <= reach
    ))
}

/// A crossing that gave no answer.
enum Unsettled {
    Crossing,
    /// A touch stands on the rib, and the crossings it is made of are not told apart: undecided, or
    /// the units given ran out on the way.
    Touch,
    /// The units given ran out.
    Spent,
    Stopped,
}

impl From<SurfaceError> for Unsettled {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Stopped => Self::Stopped,
            SurfaceError::Exhausted(_) => Self::Spent,
            _ => Self::Crossing,
        }
    }
}

impl From<CurveError> for Unsettled {
    fn from(e: CurveError) -> Self {
        match e {
            CurveError::Stopped => Self::Stopped,
            CurveError::Exhausted(_) => Self::Spent,
            _ => Self::Crossing,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_curve::{Curve2, Line2};
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    /// The caller's budget running out inside the fine search of a touch is the caller's to hear, and
    /// only the pair's own units are booked as undecided (t2's review 1320V, PF9162).
    #[test]
    fn only_the_pairs_own_units_are_booked() {
        let (line, over, [round, net], on) = crate::apart::tests::grazed();
        let doc = Document::default();
        let mm = Length::from_mm;
        let body = scx_make::block(
            &Frame::WORLD,
            [mm(1.0), mm(1.0), mm(1.0)],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let side = Line::new(Point3::new(3.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let rib = Rib {
            curve: side.into(),
            over: Extent1d::new(-0.5, 0.5).unwrap(),
            on_blend: Curve2::Line(
                Line2::through(Point2::new(0.0, 0.0), Point2::new(0.0, 1.0)).unwrap(),
            ),
            on_face: None,
            sampled: None,
            grown: None,
            stands: None,
            standoff: None,
            corner: None,
        };
        let ask_for = |most: u64, curve: &Curve, surface: &Surface, units: u64| {
            let mut at = At {
                body: &body,
                edge: body.edges().next().unwrap().id(),
                surface: surface.clone(),
                rib: &rib,
                ends: [-0.5, 0.5].map(|t| rib.curve().point(t)),
                own: None,
                along: Extent3d::hull([Point3::new(2.0, -1.0, -1.0), Point3::new(4.0, 1.0, 1.0)])
                    .unwrap(),
                on_blend: on,
                vertex: Point3::new(3.0, 0.0, 0.5),
                undecided: false,
                reach: 1e-3,
                res: Resolution::default(),
            };
            let mut budget = Budget::new(units);
            let got = at.meets_for(most, curve, &over, false, &mut budget, &Stop::new());
            (got, at.undecided, budget.used())
        };
        let ask =
            |curve: &Curve, surface: &Surface, units: u64| ask_for(WORK, curve, surface, units);
        let (met, undecided, units) = ask(&line, &round, 1 << 30);
        assert!(met.unwrap() && !undecided && units < WORK, "{units}");
        for short in 0..units {
            let (got, undecided, _) = ask(&line, &round, short);
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))) && !undecided,
                "{short} of {units}: {got:?}"
            );
        }
        // At each depth the line is in the round or its net, the net answers as the round does, within the
        // pair's share; a shorter budget is told.
        for d in [0.0, 1e-13, 1e-10, 1e-9, 1e-7, 1e-6, 5e-6, 1e-4] {
            let line: Curve = Line::new(Point3::new(3.0 - d, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0))
                .unwrap()
                .into();
            let (on_round, _, _) = ask(&line, &round, 1 << 30);
            let (met, undecided, units) = ask(&line, &net, 1 << 30);
            assert!(!undecided && units < WORK, "{d}: {units}");
            assert_eq!(met.unwrap(), on_round.unwrap(), "{d}");
            let (got, undecided, _) = ask(&line, &net, units - 1);
            assert!(matches!(got, Err(InsertError::Exhausted(_))) && !undecided);
        }
        // At a depth of exactly the resolution, 1e-5, they part: the round is not met, and the net reads one
        // touch, which is. Both are decided.
        let at_resolution: Curve =
            Line::new(Point3::new(3.0 - 1e-5, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0))
                .unwrap()
                .into();
        for (surface, want) in [(&round, false), (&net, true)] {
            let (met, undecided, units) = ask(&at_resolution, surface, 1 << 30);
            assert!(!undecided && units < WORK, "{units}");
            assert_eq!(met.unwrap(), want);
        }
        // A share spent before the search is done is no answer: noted, and no more than it is booked.
        let (got, undecided, units) = ask_for(64, &line, &net, 1 << 30);
        assert!(undecided && units == 64 && !got.unwrap(), "{units}");
        let (got, undecided, _) = ask_for(64, &line, &net, 63);
        assert!(matches!(got, Err(InsertError::Exhausted(_))) && !undecided);
    }
}

#[cfg(test)]
mod past_side_tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, FaceId};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::Section;

    fn upright(x: f64, y: f64, z: f64) -> Frame {
        Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
    }

    fn cut(a: &Brep, b: &Brep) -> Brep {
        let doc = Document::default();
        let op = scx_boolean::BooleanOp::Subtract;
        scx_boolean::boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
        let (doc, at) = (Document::default(), upright(at[0], at[1], at[2]));
        scx_make::block(&at, size.map(Length::from_mm), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn vertex(b: &Brep, p: Point3) -> VertexId {
        b.vertices()
            .find(|v| (v.point() - p).length() < 1e-6)
            .unwrap()
            .id()
    }

    fn between(b: &Brep, ends: [VertexId; 2]) -> EdgeId {
        b.edges()
            .find(|e| ends.iter().all(|v| e.ends().contains(v)))
            .unwrap()
            .id()
    }

    /// The plan of a round of 0.5 along each of `edges`, an ask each.
    fn planned(b: &Brep, edges: &[EdgeId]) -> Plan {
        let asks: Vec<BlendAsk> = edges
            .iter()
            .map(|&e| BlendAsk {
                edges: vec![e],
                size: Size::Radius(Length::from_mm(0.5)),
                section: Section::Circle,
            })
            .collect();
        let tol = Length::from_mm(b.resolution().approx().mm());
        crate::plan(b, &asks, tol, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// The refusal of ask `ask`'s rail at `end`, by a size or (`sized` false) as run out.
    fn refused(
        plan: &Plan,
        ask: usize,
        at: (EdgeId, FaceId, VertexId),
        sized: bool,
    ) -> InsertError {
        let (edge, face, end) = at;
        let chain = plan.chains().iter().position(|c| c.ask() == ask).unwrap();
        let cause = if sized {
            GeomError::PastSideEdge {
                edge,
                face,
                fits: 0.1,
                end,
            }
        } else {
            GeomError::RunOut {
                edge,
                face,
                end: Some(end),
            }
        };
        InsertError::Geom { chain, cause }
    }

    /// A bar whose top back edge `slots` slots part, with a conical notch in its top front edge at
    /// x 40; the back edge's pieces, and the front edge before the notch, its wall and its end there.
    fn bar(slots: u32) -> (Brep, Vec<EdgeId>, (EdgeId, FaceId, VertexId)) {
        let mut b = block([0.0; 3], [47.5, 17.5, 17.5]);
        for i in 0..slots {
            let x = 1.0 + 2.0 * f64::from(i);
            b = cut(&b, &block([x, 15.0, 15.0], [1.0, 5.0, 5.0]));
        }
        let doc = Document::default();
        let ends = [4.9, 5.1].map(Length::from_mm);
        let foot = upright(40.0, 0.0, 16.5);
        let tool = scx_make::cone(
            &foot,
            ends,
            Length::from_mm(2.0),
            &mut PlainCx::new().cx(&doc),
        );
        let b = cut(&b, &tool.unwrap().body);
        let end = vertex(&b, Point3::new(35.0, 0.0, 17.5));
        let edge = between(&b, [vertex(&b, Point3::new(0.0, 0.0, 17.5)), end]);
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap()
            .id();
        let back = |v: VertexId| {
            let p = b.vertex(v).unwrap().point();
            (p.y - 17.5).abs() < 1e-9 && (p.z - 17.5).abs() < 1e-9
        };
        let pieces = b
            .edges()
            .filter(|e| e.ends().into_iter().all(back))
            .map(Edge::id)
            .collect();
        (b, pieces, (edge, wall, end))
    }

    /// What the lookup answers and charges.
    fn asked(b: &Brep, plan: &Plan, e: &InsertError) -> (Option<Overflow>, u64) {
        let mut budget = Budget::unlimited();
        let got = past_side_edge(b, plan, e, &mut budget, &Stop::new()).unwrap();
        (got, budget.used())
    }

    /// The end is the one the refusal names, whatever else is blended: with the notch's edge asked
    /// after none and after 21 other edges, found or not, the work is the three edges at the edge's
    /// other end at the most.
    #[test]
    fn the_end_that_ran_past_is_not_searched_for() {
        for slots in [0, 20] {
            let (b, mut edges, at) = bar(slots);
            assert_eq!(edges.len(), slots as usize + 1);
            edges.push(at.0);
            let (plan, last) = (planned(&b, &edges), edges.len() - 1);
            for sized in [true, false] {
                let (got, work) = asked(&b, &plan, &refused(&plan, last, at, sized));
                assert!(
                    matches!(got, Some(Overflow::End { vertex, face, .. })
                        if (vertex, face) == (at.2, at.1)),
                    "{slots}: {got:?}"
                );
                assert_eq!(work, 3, "{slots}");
            }
            // the bar's other end named with the notch's wall: that wall stands at the other end
            let ends = b.edge(at.0).unwrap().ends();
            let start = ends.into_iter().find(|&v| v != at.2).unwrap();
            let miss = refused(&plan, last, (at.0, at.1, start), true);
            let (got, work) = asked(&b, &plan, &miss);
            assert!(got.is_none() && work <= 3, "{slots}: {got:?}, {work}");
            // a flat end face is not looked at
            let flat = b
                .faces()
                .find(|f| matches!(f.surface(), Surface::Plane(_)))
                .unwrap()
                .id();
            let (got, work) = asked(&b, &plan, &refused(&plan, last, (at.0, flat, at.2), true));
            assert!(got.is_none() && work == 0, "{slots}: {got:?}, {work}");
        }
    }

    /// A grant too short for the lookup and a stop are told as themselves, not as no end found.
    #[test]
    fn a_short_grant_and_a_stop_are_not_no_match() {
        let (b, _, at) = bar(0);
        let plan = planned(&b, &[at.0]);
        let e = refused(&plan, 0, at, true);
        for grant in 0..3 {
            let got = past_side_edge(&b, &plan, &e, &mut Budget::new(grant), &Stop::new());
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{grant}: {got:?}"
            );
        }
        let got = past_side_edge(&b, &plan, &e, &mut Budget::new(3), &Stop::new());
        assert!(matches!(got, Ok(Some(_))), "{got:?}");
        let stop = Stop::new();
        stop.set();
        let got = past_side_edge(&b, &plan, &e, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// The top edge of a half cylinder's flat side: both its ends stand on the one round wall, which
    /// is not carried on.
    #[test]
    fn an_edge_with_both_ends_on_one_wall_is_left_refused() {
        let doc = Document::default();
        let (r, h) = (Length::from_mm(10.0), Length::from_mm(8.0));
        let whole = scx_make::cylinder(&Frame::WORLD, r, h, &mut PlainCx::new().cx(&doc));
        let b = cut(
            &whole.unwrap().body,
            &block([-20.0, 0.0, -1.0], [40.0, 20.0, 10.0]),
        );
        let ends = [-10.0, 10.0].map(|x| vertex(&b, Point3::new(x, 0.0, 8.0)));
        let edge = b
            .edges()
            .find(|e| {
                ends.iter().all(|v| e.ends().contains(v))
                    && !e
                        .fins()
                        .any(|n| matches!(b.face(n.face).unwrap().surface(), Surface::Cylinder(_)))
            })
            .unwrap()
            .id();
        let walls: Vec<FaceId> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(Face::id)
            .collect();
        let &[wall] = walls.as_slice() else {
            panic!("{walls:?}")
        };
        let plan = planned(&b, &[edge]);
        for end in ends {
            let (got, work) = asked(&b, &plan, &refused(&plan, 0, (edge, wall, end), true));
            assert!(got.is_none() && work <= 3, "{got:?}, {work}");
        }
    }
}
