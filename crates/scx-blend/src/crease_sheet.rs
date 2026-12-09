// Written for solidcorex. Apache-2.0.
//! The sheet a crease trim sections (row `PF101`, the pin's `trim_sheet_into`, step 1): the
//! round of a chain traced past its face, as one lamina of certified blend faces, one per pair
//! of supports its feet roll on.
//!
//! **The pin's sheet** (`fillet_executive::session::trim_at_creases`): the ball is rolled
//! along the chain on the supports continued past their faces, its supports swapped across
//! each smooth seam a foot crosses (`Recovery::split_rail`, the rail split there), and run on
//! past the chain's ends; the sheet is the lamina of those pieces, which the creases then
//! section (later steps).
//!
//! **Here.** Each run of the chain is marched as the crease trim marches it
//! ([`crate::trace::pieces`], over [`START`] intervals of its reach): every support swap
//! ([`Rolling::swap`](crate::trace)) hands back its seam section's parameter and the blend on
//! the supports past it. Each piece, from a seam section or the run's reach to the next, is
//! that blend's certified net ([`Blend::to_nurbs`], [`NetFit::Exact`]) over its run of spine
//! parameters, turned so its normal agrees with its first support's at the piece's middle
//! ([`crate::geom::facing`]). The pieces are written in chain order as one lamina
//! ([`open_sheet`]): each piece one face bounded by its two rails (the net's `v` sides) and
//! its two end sections (the net's `u` sides). Two neighbouring pieces share their section:
//! the earlier piece's (in chain order) is the edge, and the later piece uses it with the
//! line of its own end on its net as the pcurve, the gap between the two proved and
//! recorded on that use (below). The chain's two ends are the runs' reach: past the chain's
//! end faces, where the creases will cut the sheet.
//!
//! **Certified**: each face is its net, within the net's bound of its blend; each shared
//! section's edge is proved within the tolerance of the later piece's net at its pcurve
//! ([`crate::geom::on_surfaces`], [`scx_surface::pcurve_edge_gap`]), which it records on
//! that use. Nothing is sampled.
//!
//! **Inside** ([`CreaseSheet::inside`], step 2): the pin splits each sheet face by the
//! body's faces it crosses and keeps the pieces in material. Here that is one cellular
//! Boolean of the body and the sheet ([`combine`]) keeping no cell solid and only the
//! sheet's pieces with the body's material on both sides: the merge cuts each sheet face
//! where the body's faces cross it, certified as any Boolean's section is.
//!
//! **Refused** (`None`): more than one chain, no trace, a link with no run, a swap whose seam
//! section does not solve, a net not certified within the tolerance, a shared section not
//! proved within the tolerance of the later piece, and a sheet the draft does not finish.

use std::sync::Arc;

use scx_boolean::{BooleanError, Faces, Membership, Rule, combine};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::NetFit;

use crate::region_writer::{RegionEdge, RegionFace, RegionUse, open_sheet};
use crate::trace::Piece;
use crate::{Bend, BlendAsk, GeomError, InsertError, PlanError};

/// The intervals of each run's reach it is marched at to find its swaps (as the crease trim's
/// first stations).
const START: usize = 16;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// One face of a [`CreaseSheet`]: the piece of a run between support swaps it is made on.
#[derive(Debug, Clone)]
pub struct SheetFace {
    face: FaceId,
    edge: EdgeId,
    faces: [FaceId; 2],
    over: [f64; 2],
    bound: f64,
}

impl SheetFace {
    /// The face in the sheet.
    #[must_use]
    pub const fn face(&self) -> FaceId {
        self.face
    }

    /// The chain's edge whose run the piece is of.
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
    }

    /// The body's faces the piece's two supports are of.
    #[must_use]
    pub const fn supports(&self) -> [FaceId; 2] {
        self.faces
    }

    /// The piece's run of spine parameters.
    #[must_use]
    pub const fn over(&self) -> [f64; 2] {
        self.over
    }

    /// The certified bound of the face's net from its blend.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }
}

/// A chain's round as the lamina a crease trim sections (the module docs).
#[derive(Debug, Clone)]
pub struct CreaseSheet {
    body: Brep,
    faces: Vec<SheetFace>,
    /// The chain's bend: a convex round's sheet lies in the material it takes off.
    bend: Bend,
}

impl CreaseSheet {
    /// The lamina: every face's both sides outside.
    #[must_use]
    pub const fn body(&self) -> &Brep {
        &self.body
    }

    /// Its faces in chain order.
    #[must_use]
    pub fn faces(&self) -> &[SheetFace] {
        &self.faces
    }

    /// The sheet split by the faces of `body` it meets, the pieces inside `body` kept (the
    /// pin's `trim_sheet_into`, step 2; module docs): a lamina, or `None` where the
    /// Boolean is refused or keeps no piece, and for a concave chain's sheet.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub fn inside(&self, body: &Brep, cx: &mut Cx<'_>) -> Result<Option<Brep>, InsertError> {
        // a concave round's sheet lies in the void it fills (the pin keeps its pieces outside
        // the body); not taken here, as the crease trim takes no concave chain
        if self.bend != Bend::Convex {
            return Ok(None);
        }
        let never = |_: Membership| false;
        // a piece of the sheet with the body's material on both sides (whatever the merge
        // names the sheet's sides); no face of the body has it on both
        let within = |m: Membership, o: Membership| m.intersection(o).contains(0);
        let rule = Rule {
            solid: &never,
            faces: Faces::Where(&within),
        };
        match combine(body, &self.body, &rule, cx) {
            Ok(done) if done.body.faces().len() > 0 => Ok(Some(done.body)),
            Err(BooleanError::Exhausted { limit }) => Err(Exhausted { limit }.into()),
            Err(BooleanError::Cancelled) => Err(InsertError::Stopped),
            Ok(_) | Err(_) => Ok(None),
        }
    }
}

/// The sheet of `asks`' one chain on `body`, traced past its face
/// ([`crate::plan::plan_past`]) within `tolerance` (the module docs); `None` where the sheet
/// is refused.
///
/// # Errors
///
/// A spent budget or a stop.
pub fn crease_sheet(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    let plan = match crate::plan::plan_past(body, asks, tolerance, budget, cx.stop) {
        Ok(p) => p,
        Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
            return Err(InsertError::Plan(e));
        }
        Err(_) => return Ok(None),
    };
    sheet_of(body, &plan, budget, cx)
}

/// One piece placed: its net as a surface, the net's parameters at its ends, its record.
struct Placed {
    surface: Surface,
    /// The net's `u` at the piece's start and end in chain order.
    u: [f64; 2],
    /// The net's `v` sides.
    v: [f64; 2],
    edge: EdgeId,
    faces: [FaceId; 2],
    over: [f64; 2],
    bound: f64,
}

/// The sheet of `plan`'s one chain (the module docs).
pub(crate) fn sheet_of(
    body: &Brep,
    plan: &crate::Plan,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let [planned] = plan.chains() else {
        return Ok(None);
    };
    let Some(trace) = planned.trace() else {
        return Ok(None);
    };
    // each run's pieces, in chain order
    let mut placed: Vec<Placed> = Vec::new();
    for link in planned.chain().links() {
        let Some(run) = trace.runs().iter().find(|r| r.edge() == link.edge()) else {
            return Ok(None);
        };
        let [lo, hi] = crate::trace::station_span(run);
        #[allow(clippy::cast_precision_loss)]
        let ts: Vec<f64> = (0..=START)
            .map(|i| lo + (hi - lo) * (i as f64) / (START as f64))
            .collect();
        let pieces = match crate::trace::pieces(body, run, &ts, tol, budget, cx.stop) {
            Ok(Some(p)) => p,
            Err(crate::TraceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
            Ok(None) | Err(_) => return Ok(None),
        };
        let mut these = Vec::with_capacity(pieces.len());
        for p in pieces {
            let Some(one) = place(&p, run.edge(), link.is_forward(), tol, budget, cx)? else {
                return Ok(None);
            };
            these.push(one);
        }
        if !link.is_forward() {
            these.reverse();
        }
        placed.extend(these);
    }
    written(placed, planned.bend(), tol, budget, cx)
}

/// `piece`'s certified net, turned to agree with its first support, as a [`Placed`] taken
/// `forward` along the chain or against it; `None` where the net is not certified within
/// `tol` or has no normal at its middle.
fn place(
    piece: &Piece,
    edge: EdgeId,
    forward: bool,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Placed>, InsertError> {
    let [a, b] = piece.over;
    let Some(along) = Extent1d::new(a, b) else {
        return Ok(None);
    };
    cx.stop.check()?;
    let net = match piece
        .blend
        .to_nurbs(along, tol, NetFit::Exact, budget, cx.stop)
    {
        Ok(n) => n,
        Err(scx_surface::blend::NetError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    budget.charge(1)?;
    let Some(bound) = net.bound().filter(|b| *b <= tol) else {
        return Ok(None);
    };
    let leader = net.leader();
    let mid = along.mid();
    let [s0, _] = piece.blend.supports();
    let Ok(st) = piece.blend.station_from(mid, [s0.rail().point(mid); 2]) else {
        return Ok(None);
    };
    let [uv0, _] = st.uv();
    let Some(want) = s0.surface().normal(uv0, ABOVE) else {
        return Ok(None);
    };
    let Ok(p) = crate::geom::facing(net, leader.u(mid), want.into()) else {
        return Ok(None);
    };
    let d = p.net().domain();
    let v = [d.y_interval().min(), d.y_interval().max()];
    let u = if forward {
        [leader.u(a), leader.u(b)]
    } else {
        [leader.u(b), leader.u(a)]
    };
    Ok(Some(Placed {
        surface: Surface::Procedural(Arc::new(p)),
        u,
        v,
        edge,
        faces: piece.faces,
        over: piece.over,
        bound,
    }))
}

/// A line in a net's uv: `from` along `dir`.
fn line(from: Point2, dir: Vec2) -> Option<Curve2> {
    Line2::new(from, dir).ok().map(Curve2::Line)
}

/// The pieces `placed`, in chain order, written as one lamina of a chain of bend `bend`
/// (the module docs).
fn written(
    placed: Vec<Placed>,
    bend: Bend,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    let n = placed.len();
    if n == 0 {
        return Ok(None);
    }
    let mut vertices: Vec<Point3> = Vec::with_capacity(2 * (n + 1));
    let mut edges: Vec<RegionEdge> = Vec::with_capacity(3 * n + 1);
    // each section in chain order: its edge, and its two vertices by the `v` side of the
    // piece after it (the first piece's own at the start)
    let section = |p: &Placed, end: usize| -> Option<Curve> {
        let Surface::Procedural(s) = &p.surface else {
            return None;
        };
        let u = *p.u.get(end)?;
        s.net()
            .iso(ParamAxis::U, u)
            .ok()
            .map(|c| Curve::Nurbs(Arc::new(c)))
    };
    // section k (k in 0..=n): edge index, and vertex indices at each `v` side of piece
    // k's net (piece k - 1's for the last)
    let mut sections: Vec<(usize, [usize; 2])> = Vec::with_capacity(n + 1);
    let mut uses_of: Vec<Vec<RegionUse>> = vec![Vec::new(); n];
    for k in 0..=n {
        cx.stop.check()?;
        // the section's edge is the earlier piece's end, or the first piece's start
        let (owner, end) = if k == 0 { (0, 0) } else { (k - 1, 1) };
        let Some(p) = placed.get(owner) else {
            return Ok(None);
        };
        let Some(curve) = section(p, end) else {
            return Ok(None);
        };
        let Some(over) = Extent1d::new(p.v[0], p.v[1]) else {
            return Ok(None);
        };
        let ends = [curve.point(over.min()), curve.point(over.max())];
        let first = vertices.len();
        vertices.extend(ends);
        let e = edges.len();
        edges.push(RegionEdge {
            curve: curve.clone(),
            over,
            ends: [first, first + 1],
            accuracy: None,
        });
        sections.push((e, [first, first + 1]));
        let Some(u) = p.u.get(end).copied() else {
            return Ok(None);
        };
        if let Some(uses) = uses_of.get_mut(owner) {
            uses.push(RegionUse {
                edge: e,
                sense: Sense::Forward,
                pcurve: line(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)),
                bound: None,
            });
        }
        // the later piece uses it on its own net, its `v` matched by the section's ends
        if k > 0
            && k < n
            && let Some(q) = placed.get(k)
        {
            let Surface::Procedural(_) = &q.surface else {
                return Ok(None);
            };
            let uq = q.u[0];
            let at = |v: f64| q.surface.point(Point2::new(uq, v));
            let same = (at(q.v[0]) - ends[0]).length() + (at(q.v[1]) - ends[1]).length()
                <= (at(q.v[0]) - ends[1]).length() + (at(q.v[1]) - ends[0]).length();
            // the pcurve: v_q as an affine map of the edge's v_p
            let scale = (q.v[1] - q.v[0]) / (over.max() - over.min());
            let (from, dir) = if same {
                (q.v[0] - scale * over.min(), scale)
            } else {
                (q.v[1] + scale * over.min(), -scale)
            };
            let Some(pcurve) = line(Point2::new(uq, from), Vec2::new(0.0, dir)) else {
                return Ok(None);
            };
            // the edge proved within the tolerance of the later piece's net there
            let bound = match crate::geom::on_surfaces(
                &[(&q.surface, &pcurve)],
                &curve,
                over,
                tol,
                budget,
                cx.stop,
            ) {
                Ok(Some(b)) => Some(b),
                Err(GeomError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
                Err(GeomError::Stopped) => return Err(InsertError::Stopped),
                Ok(None) | Err(_) => return Ok(None),
            };
            let pcurve = Some(pcurve);
            if let Some(uses) = uses_of.get_mut(k) {
                uses.push(RegionUse {
                    edge: e,
                    sense: Sense::Forward,
                    pcurve,
                    bound,
                });
            }
        }
    }
    // each piece's rails, between its two sections' vertices on the same `v` side
    let mut faces = Vec::with_capacity(n);
    let mut sheets = Vec::with_capacity(n);
    for (k, p) in placed.into_iter().enumerate() {
        let (Some(&(_, s0)), Some(&(_, s1))) = (sections.get(k), sections.get(k + 1)) else {
            return Ok(None);
        };
        let Surface::Procedural(net) = &p.surface else {
            return Ok(None);
        };
        let Some(u_over) = Extent1d::new(p.u[0].min(p.u[1]), p.u[0].max(p.u[1])) else {
            return Ok(None);
        };
        let rising = p.u[0] <= p.u[1];
        let Some(uses) = uses_of.get_mut(k) else {
            return Ok(None);
        };
        let mut uses = core::mem::take(uses);
        for v in p.v {
            let Ok(row) = net.net().iso(ParamAxis::V, v) else {
                return Ok(None);
            };
            let curve = Curve::Nurbs(Arc::new(row));
            // the vertices nearest the rail's ends at this piece's start and end
            let nearest = |of: [usize; 2], q: Point3| {
                let d = |i: usize| vertices.get(i).map_or(f64::INFINITY, |x| (*x - q).length());
                if d(of[0]) <= d(of[1]) { of[0] } else { of[1] }
            };
            let start = p.surface.point(Point2::new(p.u[0], v));
            let end = p.surface.point(Point2::new(p.u[1], v));
            let (a, b) = (nearest(s0, start), nearest(s1, end));
            let e = edges.len();
            edges.push(RegionEdge {
                curve,
                over: u_over,
                ends: if rising { [a, b] } else { [b, a] },
                accuracy: None,
            });
            uses.push(RegionUse {
                edge: e,
                sense: Sense::Forward,
                pcurve: line(Point2::new(0.0, v), Vec2::new(1.0, 0.0)),
                bound: None,
            });
        }
        // the loop in turn: start section, one rail, end section, the other rail back
        let order = loop_order(&uses, &edges);
        let Some(uses) = order else {
            return Ok(None);
        };
        sheets.push((p.edge, p.faces, p.over, p.bound));
        faces.push(RegionFace {
            surface: p.surface,
            uses,
        });
    }
    let Ok((body, ids)) = open_sheet(&vertices, edges, faces, *cx.doc) else {
        return Ok(None);
    };
    let faces = sheets
        .into_iter()
        .zip(ids)
        .map(|((edge, faces, over, bound), face)| SheetFace {
            face,
            edge,
            faces,
            over,
            bound,
        })
        .collect();
    Ok(Some(CreaseSheet { body, faces, bend }))
}

/// `uses` (two sections and two rails, any order and sense) put head to tail as one loop,
/// each use's sense set so it runs from the vertex the last one ended at; `None` where they
/// do not close.
fn loop_order(uses: &[RegionUse], edges: &[RegionEdge]) -> Option<Vec<RegionUse>> {
    let ends = |u: &RegionUse| edges.get(u.edge).map(|e| e.ends);
    let mut left: Vec<RegionUse> = uses.to_vec();
    let first = left.remove(0);
    let [s, mut at] = ends(&first)?;
    let mut out = vec![RegionUse {
        sense: Sense::Forward,
        ..first
    }];
    while !left.is_empty() {
        let i = left
            .iter()
            .position(|u| ends(u).is_some_and(|[a, b]| a == at || b == at))?;
        let u = left.remove(i);
        let [a, b] = ends(&u)?;
        let (sense, next) = if a == at {
            (Sense::Forward, b)
        } else {
            (Sense::Reversed, a)
        };
        out.push(RegionUse { sense, ..u });
        at = next;
    }
    (at == s).then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector3d::Vec3;

    #[test]
    fn a_loop_of_four_uses_is_put_head_to_tail() {
        let edge = |ends: [usize; 2]| RegionEdge {
            curve: Curve::Line(
                scx_curve::Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0))
                    .unwrap_or_else(|_| unreachable!("a unit direction")),
            ),
            over: Extent1d::new(0.0, 1.0).unwrap_or_else(|| unreachable!("ordered")),
            ends,
            accuracy: None,
        };
        let edges = vec![edge([0, 1]), edge([2, 3]), edge([0, 2]), edge([1, 3])];
        let use_ = |edge: usize| RegionUse {
            edge,
            sense: Sense::Forward,
            pcurve: None,
            bound: None,
        };
        let uses = vec![use_(0), use_(1), use_(2), use_(3)];
        let out = loop_order(&uses, &edges).unwrap_or_else(|| unreachable!("closes"));
        let got: Vec<(usize, Sense)> = out.iter().map(|u| (u.edge, u.sense)).collect();
        assert_eq!(
            got,
            vec![
                (0, Sense::Forward),
                (3, Sense::Forward),
                (1, Sense::Reversed),
                (2, Sense::Reversed)
            ]
        );
        assert!(loop_order(&[use_(0), use_(1)], &edges).is_none());
    }
}
