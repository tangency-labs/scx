// Written for solidcorex. Apache-2.0.
//! An End whose cut reaches past another blend's End, built in two passes (row `PF2326`).
//!
//! Asked edge `E` ends at vertex `v`, asked edge `E'` at vertex `w`, and an edge `x` that
//! is not asked runs from `v` to `w` (TG89: the cove's edge ends at the step, the edge above
//! the slope at the slope edge's far vertex, and `x` is the slope edge). Where `E`'s round,
//! cut by the faces round `v`, crosses `x` past `w`, its cut walks round `w` as well (row
//! `PF1003`, `Ctx::round_far`). With `E'` asked too, the faces round `w` are not the body's:
//! `E'`'s blend ends there and its own end faces take `w`'s place. The cut of `E`'s round
//! then runs over the faces `E'`'s End made, which no per-vertex End of the joint build
//! has.
//!
//! **Passes.** A blend keeps the part's intersection with the material side of its round
//! near its edge, so two blends whose rounds lie on supports the other leaves as they were
//! build the same solid whichever is built first: `E'` first, then `E` on what it left,
//! whose End walks round `w` over `E'`'s End faces. That solid is the intersection of the
//! two blends built alone (TG89 chamfer 1: the meet of the two alone, 18 faces, 44 edges,
//! 28 vertices). The pin builds this joint and merges the round into the body
//! (`make_nx1_corner_topology`'s global merge), keeping a sliver of the part's three faces
//! round `w` that `E`'s round takes (docs/12 `tg89-sliver-at-far-vertex`).
//!
//! **Decided before the build.** By topology (the vertices, and `x` between two of `E`'s
//! end faces, neither a support of `E`), then by `E`'s face geometry alone: its End at `v`
//! cut by a face round `w` that does not hold `v`, the walk round `w`. Only bodies with such
//! a pair of Ends pay the geometry. Before it, a bound on `E`'s blend alone (row `SD248`,
//! [`out_of_reach`]): where every far vertex lies farther from a plane support of `E` than
//! the blend reaches from that plane, the cut crosses `x` short of the far vertex and the
//! geometry is not read.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::geom::FaceEnd;
use crate::plan::BlendAsk;
use crate::{BlendOptions, Chamfer, InsertError, PlanError, Size};

/// Asked edge `e` and its end `v` that no other asked edge meets, where one is.
fn lone_ends(body: &Brep, asked: &[EdgeId], e: EdgeId) -> Vec<VertexId> {
    let Some(edge) = body.edge(e) else {
        return Vec::new();
    };
    let [a, b] = edge.ends();
    if a == b {
        return Vec::new();
    }
    [a, b]
        .into_iter()
        .filter(|&v| {
            body.vertex(v)
                .is_some_and(|x| x.edges().all(|o| o.id() == e || !asked.contains(&o.id())))
        })
        .collect()
}

/// The faces round vertex `v`.
fn faces_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = body.vertex(v).map_or_default(|x| {
        x.edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect()
    });
    out.sort_unstable();
    out.dedup();
    out
}

/// Whether every vertex of `far` lies out of reach of edge `e`'s blend alone, as `ask` asks
/// it (row `SD248`): no cut of `e`'s End walks round one ([`walks_past`] is `false`), read
/// from the supports' surfaces alone. `false` where it is not shown.
///
/// A constant round of radius `s` (a circular section) or an equal chamfer of `s` (a chord)
/// on an edge with a plane support `P` (unit normal `n`) and other support `S`: the part the
/// blend takes lies between `P` and the blend's section, within `h` of `P`. The round's ball
/// touches `P` with its centre `s` inside, so its foot on `S`, `s n_S` from the centre, is
/// `s (1 - n_S . n)` from `P`, and the arc from the foot on `P` to it rises to that; the
/// chamfer's foot on `S` is `s` back from the edge (at most `s` from `P`), or where its chord
/// is the ball's, the round's. With `|n_S . n| <= c` over `S`, `h = s (1 + c)`: `c` is
/// `|n_S . n|` for a plane `S`, `|n x a|` for a cylinder about `a` (its normals are square to
/// `a`), else 1. A far vertex `w` more than `h` from `P`, past the zone, is outside the part
/// the blend takes, so `x`, from `v` on the edge to `w`, leaves it, crossing the section,
/// before `w`: the cut does not pass `w`. The bound holds for the section between its rails
/// (the cut's crossing there); a cut that finds no crossing and runs on past a rail
/// (`Ctx::round_cuts`' continuation) is not bounded, and is not reached where `x` leaves
/// the part the blend takes.
fn out_of_reach(body: &Brep, ask: &BlendAsk, e: EdgeId, far: &[VertexId]) -> bool {
    let s = match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) | (Size::Chamfer(Chamfer::Equal(r)), Section::Chord) => {
            r.mm()
        }
        _ => return false,
    };
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let surfaces: Vec<Surface> = edge
        .fins()
        .filter_map(|f| body.face(f.face).map(|x| x.surface().clone()))
        .collect();
    let [a, b] = surfaces.as_slice() else {
        return false;
    };
    let zone = body.resolution().approx().mm();
    let points: Vec<_> = far
        .iter()
        .filter_map(|&w| body.vertex(w).map(scx_brep::Vertex::point))
        .collect();
    if points.len() != far.len() {
        return false;
    }
    [(a, b), (b, a)].into_iter().any(|(p, other)| {
        let Surface::Plane(p) = p else {
            return false;
        };
        let n = p.frame().z();
        let c = match other {
            Surface::Plane(q) => n.as_vec().dot(q.frame().z().as_vec()).abs(),
            Surface::Cylinder(q) => n.as_vec().cross(q.frame().z().as_vec()).length(),
            _ => 1.0,
        };
        let h = s * (1.0 + c.min(1.0));
        points
            .iter()
            .all(|&w| (w - p.frame().origin()).dot(n.as_vec()).abs() > h + zone)
    })
}

/// Whether edge `e`'s End at `v`, asked alone as `ask` asks it, is cut by a face that holds
/// one of `far` and not `v`: its cut walks round that far vertex of an end face's edge.
fn walks_past(
    body: &Brep,
    ask: &BlendAsk,
    e: EdgeId,
    v: VertexId,
    far: &[VertexId],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let alone = [BlendAsk {
        edges: vec![e],
        size: ask.size.clone(),
        section: ask.section,
    }];
    let mut budget = cx.budget();
    let tolerance = cx.doc.resolution().approx();
    let plan = match crate::plan::plan_as(
        body,
        &alone,
        tolerance,
        &mut budget,
        cx.stop,
        opts.reads(cx.settings.proofs),
        cx.promotes(),
    ) {
        Ok(p) => p,
        Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => return Err(InsertError::Stopped),
        // a plan that does not read: the joint build answers as before
        Err(_) => return Ok(false),
    };
    if plan.chains().len() != 1 {
        return Ok(false);
    }
    let faces = crate::geom::faces(body, &plan, 0, tolerance, opts.fit, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.uncounted());
    let faces = match faces {
        Ok(f) => f,
        Err(crate::GeomError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(crate::GeomError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(false),
    };
    let round_v = faces_at(body, v);
    let round_far: Vec<FaceId> = far.iter().flat_map(|&w| faces_at(body, w)).collect();
    Ok(faces.iter().flat_map(|f| f.ends.iter()).any(|end| {
        matches!(end, FaceEnd::Cuts { vertex, faces, spoke: None, .. }
            if *vertex == v
                && faces.iter().any(|f| !round_v.contains(f) && round_far.contains(f)))
    }))
}

/// The two passes of `asks` where an End's cut reaches past another asked edge's End (the
/// module docs): every other asked edge first, then the edges whose Ends reach past; `None`
/// where no End does.
///
/// # Errors
///
/// A spent budget or a stop while `E`'s geometry is read.
pub(crate) fn passes(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<Vec<BlendAsk>>>, InsertError> {
    if !opts.setbacks.is_empty() {
        return Ok(None);
    }
    let asked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    if asked.len() < 2 {
        return Ok(None);
    }
    // the asked edges, each with its ask and its lone ends
    let ends: Vec<(EdgeId, usize, Vec<VertexId>)> = asks
        .iter()
        .enumerate()
        .flat_map(|(i, a)| a.edges.iter().map(move |&e| (e, i)))
        .map(|(e, i)| (e, i, lone_ends(body, &asked, e)))
        .collect();
    let mut later: Vec<EdgeId> = Vec::new();
    for (e, i, at) in &ends {
        // the asked edge's own faces, its round's supports
        let supports: Vec<FaceId> = body
            .edge(*e)
            .map_or_default(|x| x.fins().map(|f| f.face).collect());
        for &v in at {
            // the far ends of edges not asked from `v`, between two end faces (neither a
            // support), that are another asked edge's lone end
            let far: Vec<VertexId> = body.vertex(v).map_or_else(Vec::new, |x| {
                x.edges()
                    .filter(|o| {
                        !asked.contains(&o.id()) && o.fins().all(|f| !supports.contains(&f.face))
                    })
                    .map(|o| match o.ends() {
                        [a, b] if a == v => b,
                        [a, _] => a,
                    })
                    .filter(|&w| w != v && ends.iter().any(|(f, _, fw)| f != e && fw.contains(&w)))
                    .collect()
            });
            if far.is_empty() || later.contains(e) {
                continue;
            }
            let Some(ask) = asks.get(*i) else { continue };
            if !out_of_reach(body, ask, *e, &far) && walks_past(body, ask, *e, v, &far, opts, cx)? {
                later.push(*e);
            }
        }
    }
    if later.is_empty() {
        return Ok(None);
    }
    let split = |keep: &dyn Fn(EdgeId) -> bool| -> Vec<BlendAsk> {
        asks.iter()
            .filter_map(|a| {
                let edges: Vec<EdgeId> = a.edges.iter().copied().filter(|&e| keep(e)).collect();
                (!edges.is_empty()).then(|| BlendAsk {
                    edges,
                    size: a.size.clone(),
                    section: a.section,
                })
            })
            .collect()
    };
    let first = split(&|e| !later.contains(&e));
    let second = split(&|e| later.contains(&e));
    if first.is_empty() {
        return Ok(None);
    }
    Ok(Some(vec![first, second]))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::{Document, EdgeShape};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    /// The prism of `profile` (counter-clockwise in `xy`) from `z = 0` to `10`.
    fn prism(profile: &[[f64; 2]]) -> Brep {
        let doc = Document::default();
        let n = profile.len();
        let segs = (0..n)
            .map(|i| {
                let (a, b) = (profile[i], profile[(i + 1) % n]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// The edge up the prism at `(x, y)`.
    fn edge_up(body: &Brep, x: f64, y: f64) -> EdgeId {
        let q = Point3::new(x, y, 5.0);
        body.edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    }

    fn vertex_at(body: &Brep, p: Point3) -> VertexId {
        body.vertices()
            .find(|v| (v.point() - p).length() < 1e-9)
            .unwrap()
            .id()
    }

    fn ask(e: EdgeId, size: Size, section: Section) -> BlendAsk {
        BlendAsk {
            edges: vec![e],
            size,
            section,
        }
    }

    fn round(r: f64) -> (Size, Section) {
        (Size::Radius(Length::from_mm(r)), Section::Circle)
    }

    fn chamfer(d: f64) -> (Size, Section) {
        (
            Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            Section::Chord,
        )
    }

    /// Row `SD248`: a plate 2 thick, the edge up its corner at `(10, 2)` between the planes
    /// `y = 2` and `x = 10` (square: `c = 0`, `h` the size). The vertex `(10, 0, 0)` is 2 from
    /// `y = 2` and on `x = 10`: out of reach of a round or chamfer below 2, in reach above.
    #[test]
    fn a_far_vertex_past_the_size_from_a_square_plane_support_is_out_of_reach() {
        let body = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 2.0], [0.0, 2.0]]);
        let e = edge_up(&body, 10.0, 2.0);
        let w = vertex_at(&body, Point3::new(10.0, 0.0, 0.0));
        for (s, out) in [(1.9, true), (2.1, false)] {
            for (size, section) in [round(s), chamfer(s)] {
                let a = ask(e, size.clone(), section);
                assert_eq!(out_of_reach(&body, &a, e, &[w]), out, "{size:?}");
            }
        }
        // a round asked with a chord, and a chord width, are not bounded
        let a = ask(e, Size::Radius(Length::from_mm(1.0)), Section::Chord);
        assert!(!out_of_reach(&body, &a, e, &[w]));
        let a = ask(e, Size::ChordWidth(Length::from_mm(1.0)), Section::Circle);
        assert!(!out_of_reach(&body, &a, e, &[w]));
    }

    /// Row `SD248`: the plate's top slanted, from `(10, 2)` up to `(0, 4)`: its normal `n`
    /// makes `|n . x| = 2 / sqrt(104)` with the side's, so `h = s (1 + 2 / sqrt(104))`, and
    /// `(10, 0, 0)` is `20 / sqrt(104)` from the top: out of reach of 1.6 (`h` 1.914), in
    /// reach of 1.7 (`h` 2.033).
    #[test]
    fn the_reach_grows_with_the_supports_normals() {
        let body = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 2.0], [0.0, 4.0]]);
        let e = edge_up(&body, 10.0, 2.0);
        let w = vertex_at(&body, Point3::new(10.0, 0.0, 0.0));
        for (s, out) in [(1.6, true), (1.7, false)] {
            let (size, section) = round(s);
            assert_eq!(out_of_reach(&body, &ask(e, size, section), e, &[w]), out);
        }
    }
}
