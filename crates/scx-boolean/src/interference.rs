// Written for solidcorex. Apache-2.0.
//! [`interference`] (`BO19`): whether two solids are apart, touching or overlapping, as a
//! decided answer with its measure, never a body (research 75 §2.6). The pin has no such
//! entry; an app that wanted it ran a Boolean and looked at the result.
//!
//! **The method.** One [`scx_bodyq::contact`] search (`BW3`'s bounds) brackets the gap
//! between the boundaries until it is above or within the coincidence, and says whether
//! the interiors overlap. Then:
//!
//! - **Apart**: the gap's lower end is above the coincidence and the interiors are
//!   disjoint. The answer is that bracket, so this path costs the bounds test and nothing
//!   more.
//! - **Touching**: the gap's upper end is within the coincidence and the interiors are
//!   disjoint. The contacts are [`scx_bodyq::flush_contact`]'s patches (`BW3c`), where faces
//!   lie on one another over an area; with no patch, the search's witness, the two
//!   nearest boundary points (a point or line contact).
//! - **Overlapping**: the interiors share a point. The depth is the shortest translation
//!   of `b` that leaves the interiors disjoint, bracketed:
//!   - *below* by the sum of a point's clearances from the two boundaries, the point
//!     inside both bodies (balls of those radii about it lie in `a` and in `b`, and two
//!     balls overlap until their centres are the sum of their radii apart). The
//!     point is the middle of the two boxes' overlap, then the points a quarter of the
//!     overlap from it along each axis, the first inside both; its clearance from each
//!     boundary is the least over that body's faces of the exact distance (a face whose
//!     foot is inside it, or a plane) or else the larger of the distances to the face's
//!     box and to its whole surface (an analytic kind's closed-form foot), and no more than
//!     the distance to an edge or a vertex stored off its faces less the accuracy it records.
//!     With no such point the lower end is 0.
//!   - *above* by the least push that separates the bodies' certified ranges along a
//!     direction (the axes, the line between the boxes' middles, and the normals of the
//!     planar faces near the overlap): pushing `b` by the gap between `a`'s top and `b`'s
//!     bottom along any direction leaves them apart. A face's range along a direction is
//!     its surface's certified range, met with its box's.
//!
//!   Both ends are within the coincidence of the depth for two spheres along an axis and
//!   for two boxes square to the axes: the lower end is rounded down by the coincidence,
//!   and the upper end is grown by the faces' boxes.
//!
//!   No plane parts a pin from the plate round its bore. There, with the bracket still wider than three
//!   coincidences, `b` is pushed across the bore's axis and the search run again on the moved body: a gap proved
//!   after the push bounds the depth above, and the clearances of a point just inside its body from each of the
//!   nearest points found, taken back by the push, bound it below (`interference/bored.rs`, issue 521).
//!
//! When the search proves neither (two boundaries that meet with no vertex or probe inside
//! both and no separating plane, as a frustum seated in a countersink), the regularised
//! intersection decides: stages 1 to 6 build it as [`boolean`](crate::boolean) does, and
//! the interiors overlap when it has material. Material proved thinner than the coincidence is
//! none there, as in every Boolean, so the answer agrees with the search's allowance; an overlap of
//! exactly the resolution between two flats is one ([`crate::at_zone`]). Where the build refuses, so
//! does this (PF6864).
//!
//! **Work.** The search's units (one per pair split, cell or piece, projection and range
//! read); `flush_contact`'s on the touching path; the Boolean's stages where the search
//! could not decide; on the overlapping path, the point classifications, a projection per
//! face for each clearance and a range read per face and direction, and the search again for
//! each push of a pin sunk in the wall of its bore, `2^16` units for all of them at most.

use std::collections::BTreeMap;

use scx_bodyq::{
    BodyqError, BodyqUnsupported, Contact as Met, ContactError, Flush, FlushDoubt, Interiors,
    PointClass, Witness, classify_point, closest_to_point, contact, edge_distance,
    face_range_along, flush_contact,
};
use scx_brep::op::{Cx, Proofs};
use scx_brep::{Brep, Document, Edge, EdgeId, Face, FaceId, Operand, Region, Use};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Bracket, Closest, Short, Surface};

mod bored;

use crate::boolean::{BooleanOp, meet, same_document};
use crate::build::build;
use crate::cells::{Labels, Rule};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::{Operands, Side};
use crate::given::Incidences;

/// How two solids meet.
#[derive(Debug, Clone)]
pub enum Interference {
    /// The boundaries are farther apart than the coincidence and neither body is inside
    /// the other.
    Apart {
        /// The least distance between the boundaries: its lower end is above the
        /// coincidence.
        gap: Bracket,
    },
    /// The boundaries come within the coincidence and the interiors do not overlap.
    Touch {
        /// Where: every flush patch, else the nearest points. Never empty.
        at: Vec<Contact>,
    },
    /// The interiors overlap.
    Overlap {
        /// The length of the shortest translation of `b` after which the interiors no
        /// longer overlap.
        depth: Bracket,
    },
}

/// One place two touching solids meet.
#[derive(Debug, Clone)]
pub enum Contact {
    /// A face of `a` and a face of `b` lie on one another over an area
    /// ([`flush_contact`]'s patch).
    Flush(Flush),
    /// No face lies on another: the boundaries' nearest points, within the coincidence (a
    /// point or line contact, named where it is nearest).
    Near(Witness),
}

/// Why an interference is refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum InterferenceRefusal {
    /// The operand has no solid region: a sheet, a wire or nothing has no interior to
    /// overlap, and a sheet through a solid would read as touching.
    NotSolid(Operand),
}

/// What an interference does not answer yet.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum InterferenceUnsupported {
    /// The gap is the coincidence to within a quarter of it, or to within what the bodies' own
    /// coordinates tell where that is more: proved neither above it (apart) nor within it
    /// (touching).
    AtCoincidence {
        /// The gap reached.
        gap: Bracket,
    },
    /// The bodies touch, and whether faces `a` and `b` lie flush is not settled, so the
    /// contacts cannot all be named.
    Unsettled {
        /// `a`'s face.
        a: FaceId,
        /// `b`'s face.
        b: FaceId,
        /// Why.
        why: FlushDoubt,
    },
    /// A body query this method reads does not answer for these bodies.
    Query(BodyqUnsupported),
}

/// How near the coincidence a gap is called equal to it, as a share of it: the search goes on while its
/// bracket holds the coincidence and is wider than this, so a gap under three quarters of the coincidence is
/// touching. Where the points themselves are read no finer (past some 1e8 mm at the default coincidence) the
/// search ends on [`Short::Precision`] before.
///
/// At a share of 1 a gap of a tenth of the coincidence was refused as equal to it wherever the lower bound was
/// good (two rings, a ball and a ring; row PF10096). Of 170 pairs at the coincidence none runs past 200,000 units
/// at a quarter; at a 16th three do, whose nearest points lie along a line, and no more are told apart.
const BESIDE: f64 = 0.25;

/// Whether solids `a` and `b` are apart, touching or overlapping, with the gap, the
/// contacts or the depth (see the module note for the method).
///
/// # Errors
///
/// - [`InterferenceRefusal`] (as [`BooleanRefusal::Interference`]): an operand with no
///   solid region; and [`BooleanRefusal::OtherDocument`].
/// - [`InterferenceUnsupported`] (as [`BooleanUnsupported::Interference`]): a gap at the
///   coincidence, interiors no test decides, a flush pair not settled, or a query that
///   does not answer.
/// - [`BooleanError::Exhausted`] or [`BooleanError::Cancelled`]; stage 2's own errors on the
///   undecided path, its refusals among them; [`BooleanDefect::Query`] for a query that failed on valid bodies.
pub fn interference(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Result<Interference, BooleanError> {
    for (side, body) in Side::BOTH.into_iter().zip([a, b]) {
        same_document(body, side.operand(), cx)?;
        if !body.regions().any(Region::is_solid) {
            return Err(refused(InterferenceRefusal::NotSolid(side.operand())));
        }
    }
    let mut budget = cx.budget();
    decide(
        Operands { a, b },
        *cx.doc,
        cx.promotes(),
        &mut budget,
        cx.stop,
    )
}

/// [`interference`] past its checks, charging `budget`; `promotes` is the caller's
/// [`Cx::promotes`], carried to the undecided path's build.
fn decide(
    ops: Operands<'_>,
    doc: Document,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    let Operands { a, b } = ops;
    let coin = ops.coincidence(None, None);
    let aim = Aim::Decide {
        allowance: coin,
        width: coin * BESIDE,
    };
    let met: Met = match contact(a, b, aim, budget, stop) {
        Ok(m) => m,
        Err(ContactError::Short { reached, why }) => {
            return Err(match why {
                Short::Exhausted(e) => BooleanError::of_budget(e),
                Short::Stopped => BooleanError::Cancelled,
                Short::Precision => {
                    unsupported(InterferenceUnsupported::AtCoincidence { gap: reached.gap })
                }
                _ => BooleanError::Defect(BooleanDefect::Interference),
            });
        }
        Err(ContactError::Query(e)) => return Err(query(e)),
    };
    let gap = met.closest.gap;
    let overlap = match met.interiors {
        Interiors::Overlap => true,
        Interiors::Disjoint => false,
        // The search could not say: the Boolean does.
        Interiors::Undecided => shared(ops, doc, promotes, budget, stop)?,
    };
    if overlap {
        return Ok(Interference::Overlap {
            depth: depth(ops, doc, coin, budget, stop)?,
        });
    }
    if gap.lower() > coin {
        return Ok(Interference::Apart { gap });
    }
    if gap.upper() > coin {
        return Err(unsupported(InterferenceUnsupported::AtCoincidence { gap }));
    }
    let found = flush_contact(a, b, budget, stop).map_err(query)?;
    if let Some(u) = found.unsettled.first() {
        return Err(unsupported(InterferenceUnsupported::Unsettled {
            a: u.a,
            b: u.b,
            why: u.why,
        }));
    }
    let mut at: Vec<Contact> = found
        .flush
        .into_iter()
        .filter(|f| !f.overlap.is_empty())
        .map(Contact::Flush)
        .collect();
    if at.is_empty() {
        let w = met
            .closest
            .witness
            .ok_or(BooleanError::Defect(BooleanDefect::Interference))?;
        at.push(Contact::Near(w));
    }
    Ok(Interference::Touch { at })
}

const fn refused(c: InterferenceRefusal) -> BooleanError {
    BooleanError::Refused(BooleanRefusal::Interference(c))
}

const fn unsupported(c: InterferenceUnsupported) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Interference(c))
}

/// A body query's error as the interference's.
pub(crate) const fn query(e: BodyqError) -> BooleanError {
    match e {
        BodyqError::Exhausted { limit } => BooleanError::Exhausted { limit },
        BodyqError::Cancelled => BooleanError::Cancelled,
        BodyqError::Unsupported(u) => unsupported(InterferenceUnsupported::Query(u)),
        _ => BooleanError::Defect(BooleanDefect::Query(e)),
    }
}

/// Whether the interiors share a point, for boundaries that meet where the search could
/// not say: the regularised intersection built by stages 1 to 6, as [`boolean`] builds it,
/// has material. Material thinner than the coincidence is none, as in every Boolean.
///
/// The build's every refusal is this one's too (PF6864). Material it proves thinner than the
/// resolution it builds without (PF3173: a chamfered pin a hair off its hole, PF2681), so
/// where it refuses [`ThinnerThanResolution`] it has proved nothing gone: the material may be
/// as deep as the resolution, or the piece it could not hold only a part of what is shared.
///
/// [`boolean`]: crate::boolean
/// [`ThinnerThanResolution`]: crate::BooleanRefusal::ThinnerThanResolution
fn shared(
    ops: Operands<'_>,
    doc: Document,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    // An overlap of the resolution is one ([`crate::at_zone`]).
    if let Some(finer) = crate::at_zone::Finer::of(ops) {
        match intersection_has_material(finer.ops(), finer.doc, promotes, budget, stop) {
            Ok(true) => return Ok(true),
            Err(e @ (BooleanError::Exhausted { .. } | BooleanError::Cancelled)) => return Err(e),
            Ok(false) | Err(_) => {}
        }
    }
    intersection_has_material(ops, doc, promotes, budget, stop)
}

/// Whether the regularised intersection built by stages 1 to 6 has a solid region.
/// `promotes` is the caller's setting: the build's analytic recognition (PF4669) can spend
/// the budget, fail or replace geometry, so a caller that disabled it does not get it here
/// (PF6194). The proof mode stays [`Proofs::Prove`] whatever the caller's.
fn intersection_has_material(
    ops: Operands<'_>,
    doc: Document,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let body = intersection(ops, doc, promotes, budget, stop)?;
    Ok(body.regions().any(Region::is_solid))
}

/// The regularised intersection [`intersection_has_material`] reads.
fn intersection(
    ops: Operands<'_>,
    doc: Document,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Brep, BooleanError> {
    let (met, _) = meet(
        ops,
        &Incidences::NONE,
        None,
        doc,
        Proofs::Prove,
        budget,
        stop,
    )?;
    let built = build(
        ops,
        met.imprinted,
        &met.ff,
        &met.classes,
        &Rule::of(BooleanOp::Intersect),
        Labels::PLAIN,
        false,
        scx_brep::op::MergeFaces::KeepOperandEdges,
        promotes,
        doc,
        budget,
        stop,
        // a decision: no result whose seams a caller would read
        &scx_brep::op::NoTrace,
    )?;
    Ok(built.body)
}

/// The width, in coincidences, past which a depth's bracket is narrowed by [`bored`].
const NARROW: f64 = 3.0;

/// The depth's bracket for operands whose interiors overlap (see the module note).
fn depth(
    ops: Operands<'_>,
    doc: Document,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, BooleanError> {
    let none = BooleanError::Defect(BooleanDefect::Interference);
    let (Some(ba), Some(bb)) = (ops.a.bounding_box(), ops.b.bounding_box()) else {
        return Err(none);
    };
    // Overlapping interiors have overlapping boxes.
    let ix = ba.intersect(bb).ok_or(none)?;
    let upper = least_push(ops, ba, bb, ix, budget, stop)?;
    let lower = (inscribed(ops, ix, budget, stop)? - 2.0 * coin).max(0.0);
    let found = Bracket::new(lower.min(upper), upper).ok_or(none)?;
    // perf: a bracket about as narrow as its lower end is rounded costs no more searches
    let width = NARROW * coin;
    if found.width() <= width {
        return Ok(found);
    }
    bored::narrowed(ops, doc, ix, found, [coin, width], budget, stop)
}

/// The sum of the clearances from the two boundaries of the first candidate point inside
/// both operands (0 for none): the middle of `ix`, then a quarter of `ix` from it along
/// each axis.
fn inscribed(
    ops: Operands<'_>,
    ix: Extent3d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    let m = ix.mid();
    let q = (ix.max() - ix.min()) * 0.25;
    let steps = [
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(q.x, 0.0, 0.0),
        Vec3::new(-q.x, 0.0, 0.0),
        Vec3::new(0.0, q.y, 0.0),
        Vec3::new(0.0, -q.y, 0.0),
        Vec3::new(0.0, 0.0, q.z),
        Vec3::new(0.0, 0.0, -q.z),
    ];
    for s in steps {
        if let Some(both) = clearances(ops, m + s, budget, stop)? {
            return Ok(both);
        }
    }
    Ok(0.0)
}

/// The sum of the clearances of `p` from the two boundaries, `None` where it is not inside both
/// operands. No push shorter than that parts them: the balls of those radii about `p` still meet.
fn clearances(
    ops: Operands<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    if !(solid_at(ops.a, p, budget, stop)? && solid_at(ops.b, p, budget, stop)?) {
        return Ok(None);
    }
    let ca = clearance(ops.a, p, budget, stop)?;
    let cb = clearance(ops.b, p, budget, stop)?;
    Ok(Some(ca + cb))
}

/// Whether `p` is in a solid region of `body` (not on its boundary).
fn solid_at(
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let class = classify_point(body, p, budget, stop).map_err(query)?;
    Ok(matches!(class, PointClass::In(r) if body.region(r).is_some_and(Region::is_solid)))
}

/// A lower bound on the distance from `p` to `body`'s boundary: per face, the exact
/// distance where [`closest_to_point`] gives one, else the larger of the distances to the
/// face's box and to its whole surface. The surface's foot is computed in floating point,
/// not certified; the caller rounds the clearance down by the coincidence.
///
/// Where an edge or a vertex is stored off the faces it bounds, their trims and what closes the
/// body between them lie no farther from it than it records, so `p` is no clearer than its
/// distance less that.
fn clearance(
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    let mut least = f64::INFINITY;
    for face in body.faces() {
        let d = match closest_to_point(body, &[face.id()], &[], p, budget, stop).map_err(query)? {
            Some(n) if n.exact => n.distance.mm(),
            _ => {
                let boxed = face
                    .bounding_box()
                    .map_or(0.0, |bx| bx.min_distance_to_point(p));
                surface_gap(face.surface(), p).map_or(boxed, |g| g.max(boxed))
            }
        };
        least = least.min(d);
    }
    let mut loose: BTreeMap<EdgeId, f64> = BTreeMap::new();
    for u in body.faces().flat_map(Face::uses) {
        let off = stand_off(u);
        if off > 0.0 {
            let most = loose.entry(u.edge().id()).or_insert(off);
            *most = most.max(off);
        }
    }
    for (id, off) in loose {
        let bx = body.edge(id).and_then(Edge::bounding_box);
        let boxed = bx.map_or(0.0, |bx| bx.min_distance_to_point(p));
        if boxed - off >= least {
            continue;
        }
        let d = match edge_distance(body, id, p, budget, stop) {
            Ok(d) => d.mm(),
            Err(BodyqError::Unsupported(_)) => boxed,
            Err(e) => return Err(query(e)),
        };
        least = least.min(d - off);
    }
    for v in body.vertices() {
        let off = recorded(v.accuracy());
        if off > 0.0 {
            least = least.min(v.point().distance(p) - off);
        }
    }
    Ok(least.max(0.0))
}

/// The most the edge of `u` is recorded to stand off the faces it bounds: 0 for one on them to
/// rounding, or within the resolution.
fn stand_off(u: Use<'_>) -> f64 {
    recorded(u.bound()).max(recorded(u.edge().accuracy()))
}

/// The accuracy `r` records, 0 for none.
fn recorded(r: Option<&Recorded>) -> f64 {
    r.map_or(0.0, |r| r.acc.length().mm())
}

/// The distance from `p` to the whole of an analytic surface, a lower bound on its
/// distance to any face on it; `None` for a NURBS or procedural surface.
fn surface_gap(s: &Surface, p: Point3) -> Option<f64> {
    let closest = match s {
        Surface::Plane(s) => s.closest(p),
        Surface::Cylinder(s) => s.closest(p),
        Surface::Cone(s) => s.closest(p),
        Surface::Sphere(s) => s.closest(p),
        Surface::Torus(s) => s.closest(p),
        _ => return None,
    };
    Some(match closest {
        Closest::One(f) => f.distance,
        Closest::AlongU { distance, .. }
        | Closest::AlongV { distance, .. }
        | Closest::Every { distance } => distance,
    })
}

/// The least push of `b` along a candidate direction that leaves the operands' certified
/// ranges apart: an upper bound on the depth.
fn least_push(
    ops: Operands<'_>,
    ba: Extent3d,
    bb: Extent3d,
    ix: Extent3d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    let mut dirs: Vec<Vec3> = vec![
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let mut add = |d: Vec3| {
        if let Some(u) = d.normalized() {
            let u = *u;
            if dirs.iter().all(|e| e.dot(u).abs() < 1.0 - 1e-12) {
                dirs.push(u);
            }
        }
    };
    add(bb.mid() - ba.mid());
    for body in [ops.a, ops.b] {
        for face in body.faces_meeting(ix) {
            if let Surface::Plane(p) = face.surface() {
                add(*p.frame().z());
            }
        }
    }
    let mut least = f64::INFINITY;
    for d in dirs {
        stop.check()?;
        let ra = range(ops.a, Side::A, d, budget)?;
        let rb = range(ops.b, Side::B, d, budget)?;
        // `b` pushed along `d` until its bottom meets `a`'s top, or against `d` until its
        // top meets `a`'s bottom.
        let up = (Ivl::from(ra.hi) - Ivl::from(rb.lo)).hi;
        let down = (Ivl::from(rb.hi) - Ivl::from(ra.lo)).hi;
        least = least.min(up).min(down);
    }
    Ok(least.max(0.0))
}

/// `body`'s certified range along `d`: the hull of its faces' ranges
/// ([`face_range_along`]), a unit per face.
fn range(body: &Brep, side: Side, d: Vec3, budget: &mut Budget) -> Result<Ivl, BooleanError> {
    let mut out: Option<Ivl> = None;
    for face in body.faces() {
        budget.charge(1)?;
        let r = face_range_along(face, d).map_err(|_| {
            BooleanError::Defect(BooleanDefect::NoFaceBox {
                operand: side.operand(),
                face: face.id(),
            })
        })?;
        out = Some(out.map_or(r, |o| Ivl::new(o.lo.min(r.lo), o.hi.max(r.hi))));
    }
    out.ok_or_else(|| refused(InterferenceRefusal::NotSolid(side.operand())))
}

impl scx_brep::Located for InterferenceUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Unsettled { a, b, .. } => [a.loci(), b.loci()].concat(),
            Self::Query(c0) => c0.loci(),
            Self::AtCoincidence { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An inner corner of an L whose edge is stored 0.001 off it, on the side away from the material: its faces end at
    /// the corner, so a point across it is nearer them than it is the edge.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn a_clearance_is_from_an_edge_less_what_it_stands_off() {
        use scx_brep::EdgeShape;
        use scx_curve::{Curve, Line};
        use scx_num::cert::{Basis, Cert, Claim, Method, Reads};
        use scx_num::frame::Frame;
        use scx_num::units::{Accuracy, Length};
        use scx_num::vector2d::Point2;
        use scx_testkit::bodies::made::{Region, Segment, Span, extrude};
        let (doc, off) = (Document::default(), 1e-3);
        let proved = |claim, off| {
            let bound = Length::from_mm(off + 1e-13);
            Some(std::sync::Arc::new(Recorded {
                acc: Accuracy::new(bound).unwrap(),
                basis: Basis::Certified(Cert {
                    claim,
                    bound,
                    method: Method::Interval,
                    reads: Reads::NONE,
                }),
            }))
        };
        // all of a square but its quarter above and right of the origin
        let corners = [
            [-9.0, -9.0],
            [9.0, -9.0],
            [9.0, 0.0],
            [0.0, 0.0],
            [0.0, 9.0],
            [-9.0, 9.0],
        ]
        .map(|[x, y]| Point2::new(x, y));
        let next = corners.into_iter().cycle().skip(1);
        let sides = corners.into_iter().zip(next);
        let sides = sides.map(|(a, b)| Segment::line(a, b)).collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
        let body = extrude(&region, &Frame::WORLD, span, &doc).unwrap().body;
        let of = |body: &Brep| {
            let p = Point3::new(-1.0, -1.0, 10.0);
            clearance(body, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        let across = 2.0_f64.sqrt();
        assert!((of(&body) - across).abs() < 1e-12);

        let corner = |p: Point3| p.x.abs() < 1e-9 && p.y.abs() < 1e-9;
        let edge = body
            .edges()
            .find(|e| corner(e.start().point()) && corner(e.end().point()));
        let (edge, ends) = edge
            .map(|e| (e.id(), [e.start().id(), e.end().id()]))
            .unwrap();
        let faces: Vec<FaceId> = body.faces().map(Face::id).collect();
        let mut d = body.edit();
        for v in ends {
            d.vertex_mut(v).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(off + 1e-13)).unwrap(),
                basis: Basis::Measured,
            }));
        }
        let e = d.edge_mut(edge).unwrap();
        e.accuracy = proved(Claim::CurveOnSurfaces, off);
        if let EdgeShape::Curve { curve, .. } = &mut e.shape {
            let Curve::Line(l) = &*curve else {
                panic!("a straight edge")
            };
            let o = l.origin() + Vec3::new(1.0, 1.0, 0.0) * (off / across);
            *curve = Curve::Line(Line::new(o, l.direction()).unwrap());
        }
        for f in faces {
            for l in &mut d.face_mut(f).unwrap().loops {
                for u in l.uses.iter_mut().filter(|u| u.edge == edge) {
                    u.bound = proved(Claim::PcurveOnSurface, off);
                }
            }
        }
        let (body, _) = d.finish(&doc).map_err(|u| u.cause).unwrap();
        let got = of(&body);
        assert!((got - across).abs() < 1e-12, "{got}");
    }

    /// The undecided path's build is the caller's: with promotion disabled it skips the
    /// analytic recognition pass (PF4669), by default it reaches it (PF6194). Two NURBS
    /// blocks overlapping, every face a flat net the pass would read as a plane.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn the_undecided_build_promotes_only_when_the_caller_does() {
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_testkit::bodies::made;
        let doc = Document::default();
        let nets = |lo: [f64; 3], size: f64| {
            let at = Frame::new(
                Point3::new(lo[0], lo[1], lo[2]),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let body = made::block(&at, [Length::from_mm(size); 3], &doc)
                .unwrap()
                .body;
            let swaps: Vec<(FaceId, Surface)> = body
                .faces()
                .map(|f| {
                    let over = f.uv_box().unwrap();
                    let image = f.surface().to_nurbs(&over).unwrap();
                    (f.id(), Surface::Nurbs(std::sync::Arc::new(image)))
                })
                .collect();
            let mut draft = body.into_draft();
            for (id, s) in swaps {
                draft.face_mut(id).unwrap().surface = s;
            }
            draft.finish(&doc).map_err(|u| u.cause).unwrap().0
        };
        let (a, b) = (nets([0.0; 3], 10.0), nets([5.0, 2.0, 2.0], 6.0));
        // the pass's mark: a face it read as a plane
        let planes = |promotes: bool| {
            let body = intersection(
                Operands { a: &a, b: &b },
                doc,
                promotes,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(body.regions().any(Region::is_solid), "the blocks overlap");
            body.faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(_)))
                .count()
        };
        assert_eq!(planes(false), 0, "disabled: the pass is skipped");
        assert!(planes(true) > 0, "by default the pass is reached");
    }
}
