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
//! from the end's vertex to a point of it starts between the supports and reaches the point
//! before the blend: the corner cut off is seen whole from the vertex.
//!
//! **A hollow met** (a pocket's mouth, a step down: the edge met is convex) would be opened by
//! the blend. The insert asks the plain trim's room check ([`crate::room`]) first, which names
//! the largest size that fits, and the crease trim only where the check finds room. Any other
//! end the crease trim refuses is asked after it.
//!
//! **A net** (a law, a curvature section, row `PF822`) is met as its exact NURBS form
//! ([`crate::geom::exact_net`]): the same points at the same `uv`.
//!
//! **Not decided here.** A pair the crossing does not settle in [`WORK`] units: the end is
//! trimmed as before.

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, VertexId};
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

use crate::chain::read;
use crate::geom::{bounds, exact_net, padded, padded_in_period};
use crate::{
    Bend, BlendAsk, BlendFace, Chamfer, CornerKind, FaceEnd, InsertError, Overflow, Plan, Rib,
    Size, TraceError,
};

/// The most work one edge's crossing with one blend is given: the closed forms take a few
/// units, a NURBS edge more.
pub(crate) const WORK: u64 = 2048;

pub(crate) enum Fit {
    Clear(Vec<crate::insert::end_panel::Panel>),
    Overflows(Overflow),
}

/// The first end of `faces` (the blend faces of each chain of `plan`) whose section does not
/// lie on its end face.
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
) -> Result<Fit, InsertError> {
    let mut panels = Vec::new();
    for (chain, (planned, faces)) in plan.chains().iter().zip(faces).enumerate() {
        for blend in faces {
            for (k, end) in blend.ends().iter().enumerate() {
                let (vertex, cuts, shared) = match end {
                    FaceEnd::Cut { vertex, face, rib } => (*vertex, vec![(*face, rib)], &[][..]),
                    FaceEnd::Cuts {
                        vertex,
                        cuts,
                        edges,
                        spoke: None,
                        ..
                    } => (
                        *vertex,
                        cuts.iter().map(|(f, r)| (*f, r)).collect(),
                        &edges[..],
                    ),
                    _ => continue,
                };
                // an end at a vertex of three edges only, as the pin's (row `PF1003`): at
                // more, the end is cut by the faces round it in turn
                if !plan.corner(vertex).is_some_and(|c| {
                    matches!(c.kind(), CornerKind::End(_))
                        && c.blended().len() + c.others().len() == 3
                }) {
                    continue;
                }
                for (id, rib) in cuts {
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
                    near.retain(|e| {
                        !e.ends().contains(&vertex)
                            || !rolls.consumes_side(blend.at_vertex(body, vertex), id, e.id())
                    });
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
                        .map(scx_brep::Vertex::point);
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
                            && at.cut_off(face, vertex, shared, budget, stop)?)
                    {
                        return Ok(Fit::Overflows(Overflow::End {
                            chain,
                            vertex,
                            face: id,
                            met,
                        }));
                    }
                }
            }
        }
    }
    Ok(Fit::Clear(panels))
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
                if crate::free_cap::on_tangent_plane(body, plan, v, e).is_err()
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
        body.vertex(w).map(scx_brep::Vertex::point),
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
fn seam_of(edge: Edge<'_>, face: scx_brep::FaceId) -> bool {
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
            padded_in_period(blend.surface(), &bounds(&uv)?)?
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
        &self,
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

    /// Whether a loop of the planar end face away from the cut lies in the
    /// corner the rib cuts off. [`At::leaves`] has checked crossings first.
    fn cut_off(
        &self,
        face: Face<'_>,
        vertex: VertexId,
        shared: &[EdgeId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        if face.loops().len() < 2 || !matches!(face.surface(), Surface::Plane(_)) {
            return Ok(false);
        }
        let Some(corner) = Extent3d::from_point(self.vertex).map(|b| b.union(self.along)) else {
            return Ok(false);
        };
        let mut sides = None;
        for l in face.loops() {
            let mut points = l.uses().filter_map(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => Some(curve.point(interval.min())),
                EdgeShape::Collapsed => None,
            });
            let Some(p) = points.next() else { continue };
            // On a multi-face end the original vertex can be on a
            // different face. The edge re-ended where two ribs meet
            // also identifies a loop being trimmed. Its first point
            // need not be outside the corner.
            if !corner.contains_point(p, 0.0)
                || l.uses()
                    .any(|u| u.edge().ends().contains(&vertex) || shared.contains(&u.edge().id()))
            {
                continue;
            }
            if sides.is_none() {
                sides = self.inward(vertex, budget, stop)?;
            }
            let Some(inward) = sides else {
                return Ok(false);
            };
            if inward.iter().any(|n| n.dot(p - self.vertex) <= 0.0) {
                continue;
            }
            let (Ok(line), Some(over)) = (Line::through(self.vertex, p), Extent1d::new(0.0, 1.0))
            else {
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
    /// crossing not settled answers no (module docs).
    fn meets(
        &self,
        curve: &Curve,
        interval: &Extent1d,
        own: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let mut share = Budget::new(WORK.min(budget.remaining()));
        let met = self.meets_within(curve, interval, own, &mut share, stop);
        budget.charge(share.used())?;
        match met {
            Ok(met) => Ok(met),
            Err(Unsettled::Stopped) => Err(InsertError::Stopped),
            Err(Unsettled::Crossing) => Ok(false),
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
        let at = crate::apart::crossings(
            curve,
            interval,
            &self.surface,
            &self.on_blend,
            t,
            self.res,
            share,
            stop,
        )
        .map_err(|_| Unsettled::Stopped)?;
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
    Stopped,
}

impl From<SurfaceError> for Unsettled {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Stopped => Self::Stopped,
            _ => Self::Crossing,
        }
    }
}

impl From<CurveError> for Unsettled {
    fn from(e: CurveError) -> Self {
        match e {
            CurveError::Stopped => Self::Stopped,
            _ => Self::Crossing,
        }
    }
}
