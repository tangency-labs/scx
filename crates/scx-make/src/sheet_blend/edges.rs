// Written for solidcorex. Apache-2.0.
//! [`blend_edges`]: the section blend between an edge of one sheet and an edge of another,
//! as a one-face NURBS sheet.

use scx_brep::op::Cx;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::certificate::{Node, SpanBound, line_bound};

use super::closed::{band, is_ring};
use super::definition::SectionBlendDefinition;
use super::error::{SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, refused};
use super::frames::{Outward, Walk, open_section_turns};
use super::nurbs_face::square_sheet;
use super::uses::{Uses, Work};
use crate::Made;
use crate::blend::EndOrder;

/// One side of an edge blend: the sheet, its edge, and the order the blend holds there.
#[derive(Debug, Clone, Copy)]
pub struct BlendSide<'a> {
    /// The sheet.
    pub body: &'a Brep,
    /// Its edge the blend starts or ends on.
    pub edge: EdgeId,
    /// The continuity the blend holds with the sheet's face across the edge.
    pub order: EndOrder,
}

/// How far a blend's boundary is from the sheet edge it meets.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SeamGap {
    /// A proved bound of the distance between the blend's boundary and the edge's curve
    /// (`scx_surface::certificate::line_bound` against the edge's exact NURBS form: of the
    /// boundary itself, not of the nearest point of the blend).
    Proved(Length),
    /// No bound is proved: the edge's curve has no exact NURBS form here (an ellipse,
    /// parabola or hyperbola), or the certificate found none.
    Unproved,
}

/// Where a blend meets one sheet.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Seam {
    /// The blend's edge along the sheet's.
    pub edge: EdgeId,
    /// How far it is from the sheet's edge.
    pub gap: SeamGap,
    /// The largest angle (radians) between the blend's and the sheet's tangent planes at the
    /// stations (the blend holds the sheet's tangent there exactly for G1 and above; between
    /// stations it is the skin's): measured, not proved. Of the face the blend leaves. NaN where
    /// its tangent plane is not determined (a crease on which the edge's way is not).
    pub angle_at_stations: f64,
}

/// An edge blend.
#[derive(Debug, Clone)]
pub struct EdgeBlend {
    /// The one-face sheet and its face.
    pub made: Made<FaceId>,
    /// What the blend's surface is rebuilt from.
    pub definition: SectionBlendDefinition,
    /// [`crate::Blended::through`]: a certified bound of the surface's miss of its sections.
    pub through: f64,
    /// Where it meets the first and the second sheet.
    pub seams: [Seam; 2],
}

/// The blend from `from`'s edge to `to`'s with `stations` stations along each and the crowns
/// `crown`: section 0 is `from`'s edge leaving its face outward towards `to`, section 1 is
/// `to`'s edge leaving its face outward back towards `from`, each holding its own order
/// ([`section_frames_outward`], [`section_blend`](crate::section_blend)). The second edge's
/// stations run end to nearer end with the first's ([`open_section_turns`]).
///
/// The result is a one-face sheet on the blend's NURBS surface over its whole domain; its
/// edges at `u = 0` and `u = 1` lie along `from`'s and `to`'s edges, each seam's gap proved
/// against the edge's own curve under `budget`.
///
/// **Closed edges.** Between two edges that each close on themselves the blend is one band all
/// the way round, without a crease at its seam. The second runs the way round that the band
/// carries over from the first, also round a bend back beside it, and from the point that puts its
/// stations nearest the first's, of those searched: each station, and the stretch about the best.
/// Which way the second edge was drawn does not decide
/// between the two ways round, nor where it starts, unless several starts on it are equally near:
/// then one of them is taken, and which can depend on where the edge starts. Of several faces beside
/// a closed edge the blend leaves the one that leads furthest towards the other edge all round;
/// where two lead as far, the one most square to the edge's own plane. A way round or a face that
/// this leaves open is refused: where one edge moved by the resolution, its directions as they
/// are, could change it, or the way round would be another by another of the faces that lead
/// alike.
///
/// # Errors
///
/// [`SheetBlendRefusal::OtherDocument`] for a sheet of another resolution; the frames'
/// refusals; [`SheetBlendError::Blend`] for the blend's;
/// [`SheetBlendUnsupported::ClosedSection`] for a closed edge with an open one, and
/// [`SheetBlendUnsupported::ClosedCorner`] for a closed one with a corner at its vertex;
/// [`SheetBlendRefusal::BothWays`] and [`SheetBlendRefusal::BothFaces`] for closed edges that leave
/// the way round, or the face, open;
/// [`SheetBlendError::Make`] when the sheet does not finish; [`SheetBlendError::Surface`] where the
/// budget runs out or the stop is asked, while the edges are measured and read or at the
/// certificate.
pub fn blend_edges(
    from: BlendSide<'_>,
    to: BlendSide<'_>,
    stations: usize,
    crown: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<EdgeBlend, SheetBlendError> {
    let mut budget = cx.budget();
    let made = blend_edges_within(from, to, stations, crown, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`blend_edges`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
pub(super) fn blend_edges_within(
    from: BlendSide<'_>,
    to: BlendSide<'_>,
    stations: usize,
    crown: [f64; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<EdgeBlend, SheetBlendError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let res = doc.resolution();
    for (operand, side) in [from, to].iter().enumerate() {
        if side.body.resolution() != res {
            return Err(refused(SheetBlendRefusal::OtherDocument { operand }));
        }
    }
    match [&from, &to].map(is_ring) {
        [true, true] => return band([from, to], stations, crown, cx, budget),
        [false, false] => {}
        [first, _] => {
            // a side that names no edge at all is refused as that
            let open = if first { &to } else { &from };
            Walk::paid(open.body, &[open.edge], &mut Work::new(budget, stop))?;
            return Err(SheetBlendError::Unsupported(
                SheetBlendUnsupported::ClosedSection {
                    section: usize::from(!first),
                },
            ));
        }
    }
    // each side is measured once, for its middle, its frames and the reading of its seam
    let mut walk = |s: &BlendSide<'_>| -> Result<_, SheetBlendError> {
        let work = &mut Work::new(budget, stop);
        Ok(Walk::paid(s.body, &[s.edge], work)?.holding(s.order))
    };
    let (walk_a, walk_b) = (walk(&from)?, walk(&to)?);
    let (ma, mb) = (walk_a.first_middle().p, walk_b.first_middle().p);
    let left_a = walk_a.outward(&mut Uses::new(from.body, budget, stop), mb - ma, stations)?;
    let left_b = walk_b.outward(&mut Uses::new(to.body, budget, stop), ma - mb, stations)?;
    let (fa, mut fb) = (left_a.frames.clone(), left_b.frames.clone());
    let ends = |f: &[crate::SectionFrame]| match (f.first(), f.last()) {
        (Some(a), Some(b)) => Ok([a.p, b.p]),
        _ => Err(refused(SheetBlendRefusal::Stations { count: 0 })),
    };
    let turns = open_section_turns(&[ends(&fa)?, ends(&fb)?], doc)?;
    let turned = turns.get(1).copied().unwrap_or(false);
    if turned {
        fb.reverse();
    }
    let (definition, blended) =
        SectionBlendDefinition::new(vec![fa, fb], [from.order, to.order], crown)?;
    let (body, square) = square_sheet(&blended.surface, *doc)?;
    let tol = Accuracy::new(res.zone()).ok_or(SheetBlendError::Defect {
        why: "the resolution as an accuracy",
    })?;
    let mut seam = |i: usize, side: &BlendSide<'_>, on: (Walk, &Outward<'_>), reversed, edge| {
        let gap = seam_gap(&blended.surface, side, i, reversed, tol, budget, stop)?;
        let work = &mut Work::new(budget, stop);
        let angle = angle_at_stations(&blended.surface, i, on, reversed, work)?;
        Ok::<_, SheetBlendError>(Seam {
            edge,
            gap,
            angle_at_stations: angle,
        })
    };
    let seams = [
        seam(0, &from, (walk_a, &left_a), false, square.u0)?,
        seam(1, &to, (walk_b, &left_b), turned, square.u1)?,
    ];
    Ok(EdgeBlend {
        made: Made {
            body,
            faces: square.face,
        },
        definition,
        through: blended.through,
        seams,
    })
}

/// The proved gap between the blend's section `i` boundary (`u = i`) and `side`'s edge.
fn seam_gap(
    surface: &NurbsSurface<3>,
    side: &BlendSide<'_>,
    i: usize,
    reversed: bool,
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SeamGap, SheetBlendError> {
    let edge = side
        .body
        .edge(side.edge)
        .ok_or_else(|| refused(SheetBlendRefusal::NotEdge(side.edge)))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(refused(SheetBlendRefusal::NotEdge(side.edge)));
    };
    #[allow(clippy::cast_precision_loss)] // 0 or 1
    let u = i as f64;
    let v = if reversed { [1.0, 0.0] } else { [0.0, 1.0] };
    piece_gap(surface, curve, *interval, u, v, tol, budget, stop)
}

/// The proved gap between `curve` over `over` and the surface's side `u`, whose `v` goes from
/// `va` to `vb` along it. Measured on that side alone ([`line_bound`]): where the side strays
/// from the edge along the blend, the edge is still near the blend's inside.
#[allow(clippy::too_many_arguments)]
pub(super) fn piece_gap(
    surface: &NurbsSurface<3>,
    curve: &Curve,
    over: Extent1d,
    u: f64,
    [va, vb]: [f64; 2],
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SeamGap, SheetBlendError> {
    let Some(rail) = rail(curve, over) else {
        return Ok(SeamGap::Unproved);
    };
    let a = Node {
        t: rail.domain().min(),
        uv: Point2::new(u, va),
    };
    let b = Node {
        t: rail.domain().max(),
        uv: Point2::new(u, vb),
    };
    Ok(match line_bound(surface, &rail, a, b, tol, budget, stop)? {
        SpanBound::Bounded(l) => SeamGap::Proved(l),
        SpanBound::Unbounded => SeamGap::Unproved,
    })
}

/// The largest angle between the blend's tangent plane at `u = i` and the sheet's at the
/// stations `left` was read at on `walk`, each paid for before it is read: not a number where one
/// of the two has no normal at a station. Work that runs out or is stopped is told as that.
fn angle_at_stations(
    surface: &NurbsSurface<3>,
    i: usize,
    (walk, left): (Walk, &Outward<'_>),
    reversed: bool,
    work: &mut Work<'_>,
) -> Result<f64, SheetBlendError> {
    let walk = walk.holding(EndOrder::G1);
    let Some(run) = walk.runs.first() else {
        return Ok(f64::NAN);
    };
    let blend = scx_surface::Surface::Nurbs(Arc::new(surface.clone()));
    #[allow(clippy::cast_precision_loss)] // 0 or 1, and a count of stations
    let (u, last) = (i as f64, (left.stations.len() - 1) as f64);
    let mut worst: f64 = 0.0;
    for (k, s) in left.stations.iter().enumerate() {
        work.charge(1)?;
        let Ok(on) = walk.on_use(run, left.face, left.used, s) else {
            return Ok(f64::NAN);
        };
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let v = if reversed {
            1.0 - k as f64 / last
        } else {
            k as f64 / last
        };
        let n1 = blend.normal(Point2::new(u, v), [Approach::Above; 2]);
        let n2 = on.normal();
        let (Some(n1), Some(n2)) = (n1, n2) else {
            return Ok(f64::NAN);
        };
        worst = worst.max(tilt(n1.into(), n2));
    }
    Ok(worst)
}

/// The angle between the planes of two unit normals.
pub(super) fn tilt(n1: Vec3, n2: Vec3) -> f64 {
    scx_num::vector3d::acos(n1.dot(n2).abs().min(1.0))
}

/// The exact NURBS form of `curve` over `interval`, on the curve's own parameter at the ends:
/// a line's degree-1 form, a circle's rational quadratic arcs (at most a quarter turn each),
/// a NURBS curve restricted. `None` for the other conics.
pub(super) fn rail(curve: &Curve, interval: Extent1d) -> Option<NurbsCurve<3>> {
    let (t0, t1) = (interval.min(), interval.max());
    match curve {
        Curve::Line(_) => {
            let (p, q) = (curve.point(t0), curve.point(t1));
            let k = KnotVector::new(1, vec![t0, t0, t1, t1]).ok()?;
            NurbsCurve::new(k, vec![p.to_array(), q.to_array()], None).ok()
        }
        Curve::Circle(_) => {
            let quarter = core::f64::consts::FRAC_PI_2;
            let span = t1 - t0;
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // a few pieces
            let pieces = ((span / quarter).ceil() as usize).max(1);
            #[allow(clippy::cast_precision_loss)] // a few pieces
            let at = |k: usize| t0 + span * (k as f64 / pieces as f64);
            #[allow(clippy::cast_precision_loss)] // a few pieces
            let w = scx_num::fmath::cos(0.5 * span / pieces as f64);
            let mut knots = vec![t0, t0, t0];
            let mut points = vec![curve.point(t0).to_array()];
            let mut weights = vec![1.0];
            for k in 0..pieces {
                let (a, b) = (at(k), at(k + 1));
                let (pa, pb) = (curve.point(a), curve.point(b));
                let ta = curve.jet::<1>(a, Approach::Above).d[0].normalized()?;
                let m = pa + Vec3::from(ta) * (pa.distance(pb) / (2.0 * w));
                points.push(m.to_array());
                weights.push(w);
                points.push(pb.to_array());
                weights.push(1.0);
                if k + 1 < pieces {
                    knots.extend([b, b]);
                }
            }
            knots.extend([t1, t1, t1]);
            let k = KnotVector::new(2, knots).ok()?;
            NurbsCurve::new(k, points, Some(weights)).ok()
        }
        Curve::Nurbs(_) => match curve.restrict(interval).ok()? {
            Curve::Nurbs(n) => Some(Arc::unwrap_or_clone(n)),
            _ => None,
        },
        _ => None,
    }
}
