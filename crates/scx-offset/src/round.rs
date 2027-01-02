// Written for solidcorex. Apache-2.0.
//! The rounded join (research 80 §6f, row `OF4`): [`Join::Round`](crate::Join::Round).
//!
//! Outward by `d`, a solid's rounded offset is the set of points within `d` of it: the body
//! with a slab on each face, a tube about each edge and a ball about each vertex. Inward by
//! `d`, it is the erosion: the points at least `d` inside, the body less those pieces.
//!
//! **Pieces only at gaps.** Across an edge, the two faces' offsets either overlap or part:
//!
//! - where they overlap (a concave edge outward, a convex edge inward), the result near the
//!   edge is the extended join: the offsets meet on a line or curve, the tube adds nothing
//!   (outward, a concave edge's tube lies within its two slabs) or removes nothing more
//!   (inward, a convex edge's).
//! - where they part (a convex edge outward, a concave edge inward), the gap is filled by the
//!   tube: the points at distance `d` from the edge, between the two offsets. A ball of
//!   radius `d` touching both offsets has its centre at distance 0 from both faces, so on
//!   the old edge, so this is exactly the rolling-ball round of radius `d` of the extended
//!   join's edge: a cylinder about a line, a torus about a circle. Outward it takes material
//!   away (the extended corner beyond the tube), inward it adds material back (the corner
//!   the extended join cut that is more than `d` from the old edge).
//! - where three rounded edges meet at a vertex, the ball about the vertex: the rolling
//!   ball's corner, a sphere centred on the old vertex.
//!
//! **Convexity** is proved along the whole edge ([`convex_along`], research 74 §87): an edge
//! convex (or concave) wherever its faces are not tangent parts (or not) by that side alone,
//! so a crease whose faces become tangent at its ends (two rim tubes crossing on a Steinmetz
//! ellipse) is read from its interior; an edge tangent everywhere never parts.
//!
//! **The tubes are regular.** A tube folds over itself past a radius of curvature of its
//! edge on the offset's side; each parting edge's is decided before the blend by
//! [`tube_regularity`] (certified, research 80 `OF14`, the pin's #13685), and one that folds
//! or is not proved not to is refused ([`OffsetError::TubeFolds`],
//! [`OffsetError::TubeNotCertified`]).
//!
//! So the join is built in three steps: [`extend`] (the extended join, ungated), the
//! rolling ball of `scx_blend` on the edges where the offsets part (radius `|d|`, the
//! circular section), and the executive's gate on the result (no two faces passing through
//! each other: tubes of edges far apart that collide are `TopologyChanges`).
//!
//! **A convex polyhedron grown** has every piece in closed form, and is written so
//! ([`crate::convex_round`]): the steps above need the moved faces of a corner to meet in one
//! point, which those of four or more in general do not.
//!
//! **A subset of faces** (§6f): only an edge between two asked faces can part; an edge
//! between an asked face and an unasked one is closed by extending the unasked face, which
//! the extended join already does, and a tube ends on the unasked face (the blend's end on
//! its end face). A ball comes only where three rounded edges meet, so only where every face
//! is asked.
//!
//! **A cone's apex** where the offsets part there (a convex tip grown) is rounded by a ball
//! about the apex, which no edge carries: [`OffsetUnsupported::Apex`], built for a solid of
//! revolution from its meridian section by the executive (research 74 §97, `CO18`).
//!
//! **Not built** (typed): faces moved by different distances across an edge whose offsets
//! part ([`JoinWhy::Unequal`]: no one ball rounds it); an edge whose convexity is not proved
//! or not the same along it ([`JoinWhy::Convexity`]); every shape the extended join refuses,
//! as it refuses it (a change of topology, a tangent meet); every corner or overflow the
//! blend refuses ([`OffsetError::Round`], naming the blend row that builds it).

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::{BlendAsk, BlendOptions, Breaker, InsertError, Size, TurnChoice};
use scx_bodyq::{BodyqError, ConvexAlong, TubeRegularity, convex_along, tube_regularity};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, FaceId, FaceSide};
use scx_local::Offsetting;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::tan;
use scx_num::units::Length;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::blends::charged;
use crate::error::{JoinWhy, OffsetError, OffsetUnsupported};
use crate::join::{Offset, extend, gate_told};
use crate::terms::pay;

/// The angle (radians) below which two faces across an edge are tangent and their offsets
/// do not part. A gap left unrounded below it is at most `d (1 / cos(a / 2) - 1)`, about
/// `1.3e-9 d`.
pub(crate) const SMOOTH: f64 = 1e-4;

/// `body` with `asks` offset and joined by [`Join::Round`](crate::Join::Round) (module docs).
/// The work is the extended join's, the reading of the edges that part and the blend's.
pub(crate) fn round(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    round_some(body, asks, None, offsetting, cx)
}

/// [`round`] with only the edges `only` rounded, where given: any other whose offsets part stays
/// sharp, as the extended join has it.
pub(crate) fn round_some(
    body: &Brep,
    asks: &[(FaceId, Length)],
    only: Option<&BTreeSet<EdgeId>>,
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    if let Some(face) = apex(body, asks) {
        return Err(OffsetError::Unsupported(OffsetUnsupported::Apex { face }));
    }
    // A convex polyhedron grown is written piece by piece, whatever its corners.
    let read = crate::convex_round::convex(body, asks, cx.stop)?;
    if let Some(plan) = read.plan {
        let mut made = crate::convex_round::grown(body, &plan, cx)?;
        made.report.extend(Report::empty(read.work));
        return Ok(made);
    }
    let mut ext = extend(body, asks, cx)?;
    ext.report.extend(Report::empty(read.work));
    // which edges part, and whether their tubes fold, is read on what the join left of the budget
    let Report { work: before, .. } = ext.report;
    let mut left = cx.budget();
    left.record(before);
    let tubes = charged(cx, &mut left, |budget, stop| {
        regular_gaps(body, asks, only, budget, stop)
    });
    let read = left.used() - before;
    let tubes = tubes.inspect_err(|_| cx.scratch.note_unreported(read))?;
    ext.report.extend(Report::empty(read));
    let tubes: Vec<(EdgeId, f64)> = tubes.iter().map(|&(e, r, _)| (e, r)).collect();
    if tubes.is_empty() {
        gate_told(&mut ext, offsetting, cx)?;
        return Ok(ext);
    }
    // The extended join keeps the faces' topology (a change of it is refused above), but it
    // may cut a parting edge where another face's offset now bounds it (a hole's floor
    // circle cut by a side's offset plane, PF1524): the old id names one piece, the split
    // the rest. Every piece of the edge is the same edge's tube, so all are rounded.
    let mut pieces: Vec<(EdgeId, f64)> = Vec::new();
    for &(e, r) in &tubes {
        let kept: Vec<EdgeId> = match ext.changes.edges.split_of(e) {
            Some(split) => split.pieces.clone(),
            None => vec![e],
        };
        let kept: Vec<EdgeId> = kept
            .into_iter()
            .filter(|&p| ext.body.edge(p).is_some())
            .collect();
        if kept.is_empty() {
            let faces = body
                .edge_face_pair(e)
                .map_or_else(Vec::new, |[a, b]| vec![a, b]);
            return Err(OffsetError::Unsupported(
                OffsetUnsupported::TopologyChanges { faces, cause: None },
            ));
        }
        pieces.extend(kept.into_iter().map(|p| (p, r)));
    }
    let tubes = pieces;
    // One ask per radius, in the order of the radii's bits (all are positive), edges in id
    // order.
    let mut by: BTreeMap<u64, Vec<EdgeId>> = BTreeMap::new();
    for &(e, r) in &tubes {
        by.entry(r.to_bits()).or_default().push(e);
    }
    for edges in by.values_mut() {
        edges.sort_unstable();
        edges.dedup();
    }
    let blend_asks: Vec<BlendAsk> = by
        .into_iter()
        .map(|(bits, edges)| BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(f64::from_bits(bits))),
            section: Section::Circle,
        })
        .collect();
    // A tube that runs through a face it does not meet (two tubes crossing where the walls
    // pinch, research 80 `BL40`) is the self-crossing body the gate below refuses: the same
    // refusal, so a shell takes its erosion route as before the blend refused it itself.
    let blended =
        scx_blend::blend_step(&ext.body, &blend_asks, &rolled(), cx).map_err(|e| match e {
            InsertError::BreaksThrough(b) => {
                let faces = match b.by() {
                    Breaker::Round { edge, .. } => {
                        body.edge_face_pair(edge).map_or_else(Vec::new, Vec::from)
                    }
                    Breaker::Fill { .. } => Vec::new(),
                };
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, cause: None })
            }
            e => OffsetError::Round(e),
        })?;
    let mut done = ext.then(blended.done.kind());
    gate_told(&mut done, offsetting, cx)?;
    Ok(done)
}

/// How the tubes are laid on the edges that part.
fn rolled() -> BlendOptions {
    BlendOptions {
        // The offset is the Minkowski sum: where two tubes meet across an edge of the other
        // convexity they cross in a crease (the mitre), never the ball's swept turn a fillet
        // takes by default (PF505).
        turn: TurnChoice::Mitre,
        // the tubes roll past a face's far edge, as the pin's session does (row PF3892)
        edge_overflow: scx_blend::EdgeOverflow::RollPast,
        // a tube that reaches a cavity is refused ([`round`]); only a blend asked for opens one
        voids: scx_blend::Voids::Keep,
        // a tube ends on the face that stays carried on, level where it meets the edge or not: the
        // points within `d` of the moved faces reach it (row PF9502), as the pin's
        surface_extension: scx_blend::SurfaceExtension::Follow,
        ..BlendOptions::default()
    }
}

/// The first asked cone face, in ask order, that reaches its apex where the offsets part
/// there: its radius grows with the offset (a convex tip grown, a concave tip shrunk), so
/// the rounded join is a ball about the apex (research 74 §97, `CO18`). The extended join
/// moves the apex along the axis to a sharp tip, and the ball would need an edge to roll
/// on, so the face is refused by name. A face whose radii are not known is taken to reach
/// the apex, as the offset itself takes it.
fn apex(body: &Brep, asks: &[(FaceId, Length)]) -> Option<FaceId> {
    let tol = body.resolution().zone().mm();
    asks.iter().find_map(|&(id, d)| {
        let face = body.face(id)?;
        let Surface::Cone(c) = face.surface() else {
            return None;
        };
        let along = if face.shell(FaceSide::Front).region().is_solid() {
            -d.mm()
        } else {
            d.mm()
        };
        if c.sense().sign() * along <= 0.0 {
            return None;
        }
        let (k, r) = (tan(c.half_angle()), c.radius().mm());
        let rho = |v: f64| (r + k * v).max(0.0);
        let least = face
            .uv_extent()
            .map_or(0.0, |b| rho(b.y_min()).min(rho(b.y_max())));
        (least <= tol).then_some(id)
    })
}

/// [`gaps`], of them `only` these where given, the tubes of which are proved not to fold ([`tubes_regular`]).
fn regular_gaps(
    body: &Brep,
    asks: &[(FaceId, Length)],
    only: Option<&BTreeSet<EdgeId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(EdgeId, f64, bool)>, OffsetError> {
    let mut tubes = gaps(body, asks, budget, stop)?;
    if let Some(only) = only {
        tubes.retain(|(e, ..)| only.contains(e));
    }
    tubes_regular(body, &tubes, budget, stop)?;
    Ok(tubes)
}

/// The edges of `body` whose offsets part, each with its tube's radius and whether it lies
/// out of the body (an outward offset), in id order. Their convexity is read on `budget`.
fn gaps(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(EdgeId, f64, bool)>, OffsetError> {
    let dist: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let join = |edge, why| {
        OffsetError::Unsupported(OffsetUnsupported::Join {
            edge: Some(edge),
            why,
        })
    };
    let mut out = Vec::new();
    for edge in body.edges() {
        pay(budget, stop, 1)?;
        let e = edge.id();
        let Some([fa, fb]) = body.edge_face_pair(e) else {
            continue;
        };
        // A seam: one face both sides, it continues itself.
        if fa == fb {
            continue;
        }
        let (Some(&da), Some(&db)) = (dist.get(&fa), dist.get(&fb)) else {
            continue;
        };
        if da == 0.0 && db == 0.0 {
            continue;
        }
        let bend = match convex_along(body, e, SMOOTH, budget, stop) {
            Ok(ConvexAlong::Convex) => Bend::Convex,
            Ok(ConvexAlong::Concave) => Bend::Concave,
            Ok(ConvexAlong::Tangent) => Bend::Tangent,
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Ok(_) | Err(_) => return Err(join(e, JoinWhy::Convexity)),
        };
        let parts = |d: f64| match bend {
            Bend::Tangent => false,
            Bend::Convex => d > 0.0,
            Bend::Concave => d < 0.0,
        };
        if !(parts(da) || parts(db)) {
            continue;
        }
        if da.to_bits() != db.to_bits() {
            return Err(join(e, JoinWhy::Unequal));
        }
        out.push((e, da.abs(), da > 0.0));
    }
    Ok(out)
}

/// Refuses a tube that folds over itself, or is not proved not to (research 80 `OF14`; the
/// pin's #13685 refusal): each parting edge's tube of its radius on its offset's side,
/// decided by [`tube_regularity`] on `budget` before the blend builds it.
pub(crate) fn tubes_regular(
    body: &Brep,
    tubes: &[(EdgeId, f64, bool)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    for &(edge, r, outward) in tubes {
        pay(budget, stop, 1)?;
        match tube_regularity(body, edge, r, outward, budget, stop) {
            Ok(TubeRegularity::Regular) => {}
            Ok(TubeRegularity::Folds { largest }) => {
                return Err(OffsetError::TubeFolds {
                    edge,
                    largest: largest.map(Length::from_mm),
                });
            }
            Ok(TubeRegularity::NotCertified) => {
                return Err(OffsetError::TubeNotCertified { edge });
            }
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(_) => return Err(OffsetError::TubeNotCertified { edge }),
        }
    }
    Ok(())
}

/// An edge's convexity, proved along all of it: convex (or tangent) everywhere, concave
/// (or tangent) everywhere, or tangent everywhere.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Bend {
    Convex,
    Concave,
    Tangent,
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;

    use super::*;

    /// Which edges part, and whether their tubes fold, is read on the budget that is given: what it
    /// takes is enough, on any less it is spent, and a stop is a stop. Neither says that none parts.
    #[test]
    fn the_edges_that_part_are_read_on_the_budget_given() {
        let doc = Document::default();
        let size = [30.0, 20.0, 10.0].map(Length::from_mm);
        let made = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc));
        let b = made.unwrap().body;
        let (go, halt) = (Stop::new(), Stop::new());
        halt.set();
        for (d, parting) in [(1.0, 12), (-1.0, 0)] {
            let asks: Vec<_> = b.faces().map(|f| (f.id(), Length::from_mm(d))).collect();
            let read = |grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let found = regular_gaps(&b, &asks, None, &mut budget, stop);
                (found.map(|g| g.len()), budget.used())
            };
            let (found, cost) = read(u64::MAX, &go);
            assert_eq!(found, Ok(parting));
            assert_eq!(read(cost, &go), (Ok(parting), cost));
            for grant in 0..cost {
                assert_eq!(read(grant, &go).0, Err(OffsetError::Exhausted), "{grant}");
            }
            assert_eq!(read(cost, &halt).0, Err(OffsetError::Stopped));
        }
    }

    /// A rounded offset tells each of its steps, the look at the tubes with them: a block on its bottom, every edge
    /// of its top and sides rounded.
    #[test]
    fn the_look_at_the_tubes_is_told() {
        let doc = Document::default();
        let own = || PlainCx::new();
        let size = [30.0, 20.0, 10.0].map(Length::from_mm);
        let made = scx_make::block(&Frame::WORLD, size, &mut own().cx(&doc)).unwrap();
        let (b, top) = (made.body, made.faces.top);
        let asks = made.faces.sides.into_iter().chain([top]);
        let asks: Vec<_> = asks.map(|f| (f, Length::from_mm(1.0))).collect();
        let (mut looked, go) = (Budget::unlimited(), Stop::new());
        let edges = gaps(&b, &asks, &mut looked, &go).unwrap();
        let before = looked.used();
        tubes_regular(&b, &edges, &mut looked, &go).unwrap();
        assert!(looked.used() > before && edges.len() == 8);
        let convex = crate::convex_round::convex(&b, &asks, &go).unwrap();
        assert!(convex.plan.is_none());
        let moved = extend(&b, &asks, &mut own().cx(&doc)).unwrap();
        let ask = BlendAsk {
            edges: edges.iter().map(|e| e.0).collect(),
            size: Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        };
        let laid = scx_blend::blend_step(&moved.body, &[ask], &rolled(), &mut own().cx(&doc));
        let mut laid = laid.unwrap().done;
        gate_told(&mut laid, Offsetting::Faces, &mut own().cx(&doc)).unwrap();
        let whole = round(&b, &asks, Offsetting::Faces, &mut own().cx(&doc)).unwrap();
        let (Report { work: moved, .. }, Report { work: laid, .. }) = (moved.report, laid.report);
        let Report { work, .. } = whole.report;
        assert_eq!(work, convex.work + moved + looked.used() + laid);
    }
}
