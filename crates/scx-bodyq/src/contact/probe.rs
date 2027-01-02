// Written for solidcorex. Apache-2.0. Ported from solidcore's `query/api_queries.rs`
// (`closest_to_members` with a curve probe, through `TopologySolver::shape_curve_solve`);
// the method is the contact search's, on scx's certified boxes.
//! How near a curve comes to chosen faces and edges of a body: the contact search
//! ([`super::search`]) with a curve on one side.
//!
//! The pin's `closest_to_members` with `Probe::Curve` runs its topology solver's
//! `ShapeCurveSolve` for `Minimize`: the probe's curve tree against the selected shape's
//! vertices, edges and faces (the faces' own edges and vertices among them), a local solve
//! per pair of leaves, the best answer kept. Here the probe is a piece of the same search
//! the faces' contact runs: a stretch of the probe curve stands where a stretch of an edge
//! does, so it is bounded, split and projected onto as an edge's piece is, and the bracket
//! on the least distance is proved.
//!
//! | pin | here |
//! |---|---|
//! | `closest_to_members` with `Probe::Curve` | [`curve_contact`] |
//! | `ShapeCurveSolve`'s `CurveVertex`, `CurveEdge`, `CurveFace` local solves for `Minimize` | the search's pairs: probe pieces against face cells, edge pieces and (once a cell is set aside) the faces' edges, whose ends are their vertices |
//! | the probe's own handle (`BSPLINE_CURVE_TYPE`, key 0) | [`Of::Probe`](super::Of): a piece of no body |
//! | `MembersClosest { distance, on_probe, on_members }` | [`CurveGap`]: a proved bracket and the witness [`CurveWitness`], with the probe's parameter and the member it lies on |
//! | `QueryFailure::NoClosestPoint` | [`BodyqRefusal::EmptyBody`] for no members; a search always finds points otherwise |
//! | `QueryFailure::ClosestPointNotEvaluated` | [`BodyqRefusal::NotFinite`] for a probe whose box is not finite, up front |

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, Bracket};

use super::{
    ContactError, Foot, Found, Of, On, Part, Reached, Spot, boxed, check_aim, curve_rounding, cut,
    piece, rims, search, tops,
};
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::geom::curve_foot;

/// How near a curve comes to the members asked about: the least distance's bracket and the
/// points that witness its upper end (`None` while the upper end is infinite).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveGap {
    /// The least distance between a point of the curve over its range and a point of the
    /// members (faces as they are trimmed, their edges and vertices included; edges over
    /// their intervals, their vertices included), of the stored geometry.
    pub gap: Bracket,
    /// Two points as far apart as `gap.upper()` or less.
    pub witness: Option<CurveWitness>,
}

/// A point of the curve and a point of the members, no farther apart than the bracket's
/// upper end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveWitness {
    /// The curve's parameter at its point.
    pub at: f64,
    /// The curve's point.
    pub on_curve: Point3,
    /// The members' point and the face, edge or vertex it is on.
    pub on_body: Foot,
}

impl Reached for CurveGap {
    fn gap(&self) -> Bracket {
        self.gap
    }
}

impl Found {
    /// As a curve's gap: the first side is the probe's, the second the body's.
    fn probe(self) -> CurveGap {
        CurveGap {
            gap: self.gap,
            witness: self.witness.and_then(|[a, b]| match a.on {
                On::Probe(at) => Some(CurveWitness {
                    at,
                    on_curve: a.point,
                    on_body: b.foot()?,
                }),
                On::Body(_) => None,
            }),
        }
    }
}

/// How near `curve` over `over` comes to the faces `faces` of `body` (as they are trimmed,
/// their edges and vertices among them) and its edges `edges` (over their intervals, their
/// vertices among them): the least distance, bracketed until `aim` holds, with two points
/// that witness its upper end (the pin's `closest_to_members` with a curve probe; module
/// docs). A segment is a [`Curve::Line`] over its length. The least distance of an arc
/// lies inside it, or at an end where the curves come nearest past it.
///
/// # Errors
///
/// [`ContactError::Short`] with the bracket reached when the budget runs out, `stop` is
/// set, or the bracket cannot be cut finer before `aim` holds; [`ContactError::Query`] with
/// [`BodyqRefusal::Tolerance`] for an aim that is not finite and positive where it must be,
/// [`BodyqRefusal::EmptyBody`] for no faces and no edges, [`BodyqRefusal::NoEntity`] for a
/// face or edge the body does not have, [`BodyqRefusal::OutOfRange`] for a range that is not
/// a finite stretch of the curve's domain, [`BodyqRefusal::NotFinite`] for a curve or a listed
/// edge whose points over it are not finite, and the projections' own errors.
#[allow(clippy::too_many_arguments)]
pub fn curve_contact(
    curve: &Curve,
    over: Extent1d,
    body: &Brep,
    faces: &[FaceId],
    edges: &[EdgeId],
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CurveGap, ContactError<CurveGap>> {
    check_aim(aim)?;
    let (lo, hi) = (over.min(), over.max());
    if !(lo.is_finite() && hi.is_finite() && lo < hi && in_domain(curve.domain(), lo, hi)) {
        return Err(BodyqError::Refused(BodyqRefusal::OutOfRange).into());
    }
    if faces.is_empty() && edges.is_empty() {
        return Err(BodyqError::Refused(BodyqRefusal::EmptyBody).into());
    }
    let probe = whole(Of::Probe(curve, over), Some((curve, lo, hi)), budget, stop)?;
    let mut tops_b = if faces.is_empty() {
        Vec::new()
    } else {
        tops(body, Some(faces))?
    };
    let mut listed: Vec<EdgeId> = edges.to_vec();
    listed.sort_unstable();
    listed.dedup();
    for &id in &listed {
        let edge = body
            .edge(id)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Edge(id),
            }))?;
        let span = match edge.shape() {
            EdgeShape::Curve { curve, interval } => Some((curve, interval.min(), interval.max())),
            EdgeShape::Collapsed => None,
        };
        // (an edge left out would be one the answer says nothing of)
        tops_b.push(Part::Piece(whole(Of::Edge(edge), span, budget, stop)?));
    }
    // the faces' edges, less those asked for already
    let rims_b = || {
        let all = rims(body, Some(faces))?;
        let rest = all
            .into_iter()
            .filter(|p| match p {
                // (one with trims off it stays, for them)
                Part::Piece(super::Piece {
                    of: Of::Edge(e), ..
                }) => listed.binary_search(&e.id()).is_err(),
                _ => true,
            })
            .collect();
        Some(rest)
    };
    search(
        None,
        body,
        &[Part::Piece(probe)],
        &tops_b,
        &|| Some(Vec::new()),
        &rims_b,
        [
            super::Strays {
                body: None,
                faces: None,
            },
            super::Strays {
                body: (!faces.is_empty()).then_some(body),
                faces: Some(faces),
            },
        ],
        aim,
        budget,
        stop,
    )
    .map(Found::probe)
    .map_err(|e| e.map(Found::probe))
}

/// The piece of `of` over the whole of `span`: in the box of its interval form, else in that of its
/// control points. A rational curve's interval form has no box over a long range, where the
/// interval of its weights' sum reaches zero though no weight does (issue 4939). Every span of the
/// curve is charged to `budget`, and `stop` asked, before the control points are read.
///
/// # Errors
///
/// [`ContactError::Short`] with nothing reached when the budget runs out or `stop` is set;
/// [`BodyqRefusal::NotFinite`] where neither box is finite.
fn whole<'a>(
    of: Of<'a>,
    span: Option<(&'a Curve, f64, f64)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<super::Piece<'a>, ContactError<CurveGap>> {
    if let Some(p) = piece(of, span) {
        return Ok(p);
    }
    let none = BodyqError::Refused(BodyqRefusal::NotFinite);
    let (c, t0, t1) = span.ok_or(none)?;
    let paid = stop
        .check()
        .map_err(BodyqError::from)
        .and_then(|()| Ok(budget.charge(c.spans_over(t0, t1) as u64)?));
    if let Err(e) = paid {
        let gap =
            Bracket::new(0.0, f64::INFINITY).ok_or(BodyqError::Defect(BodyqDefect::NoBoundary))?;
        return Err(cut(e, CurveGap { gap, witness: None }));
    }
    Ok(boxed(of, span, c.enclose_over(t0, t1)).ok_or(none)?)
}

/// Whether `[lo, hi]` lies in `d`.
fn in_domain(d: ParamDomain, lo: f64, hi: f64) -> bool {
    match d {
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => true,
        ParamDomain::Bounded(e) => e.min() <= lo && hi <= e.max(),
        ParamDomain::AtLeast { from, .. } => from <= lo,
        ParamDomain::AtMost { to, .. } => hi <= to,
    }
}

/// The nearest point of `curve` over `over` to `p` this method finds: its foot inside the
/// range, else the nearer end.
pub(super) fn onto_probe(
    curve: &Curve,
    over: Extent1d,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Spot, BodyqError> {
    let unread = BodyqError::Unsupported(BodyqUnsupported::ProbeCurve);
    let start = (
        curve.point(over.min()).distance(p),
        over.min(),
        curve.point(over.min()),
    );
    let mut best = start;
    if let Some((t, q, d)) = curve_foot(curve, &over, p, unread, budget, stop)? {
        best = (d, t, q);
    }
    for t in [over.min(), over.max()] {
        let q = curve.point(t);
        let d = q.distance(p);
        if d < best.0 {
            best = (d, t, q);
        }
    }
    let (_, t, q) = best;
    Ok(Spot {
        on: On::Probe(t),
        point: q,
        off: curve_rounding(curve, t, q),
    })
}
