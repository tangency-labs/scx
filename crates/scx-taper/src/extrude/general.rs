// Written for solidcorex. Apache-2.0.
//! The tapered extrusion of a region with ellipse arcs or cubics (research 78 `TA3b`).
//!
//! A line keeps its plane and an arc its cone, as in the line-and-arc build; an ellipse arc
//! or a cubic gets a [`DraftWall`] on it (`S(u, v) = G(u) + v (k + t n(u))`, `k` the span's
//! direction, `t` the slope, `n` the generator's left normal), its generator the segment
//! placed at the start (an ellipse arc as the ellipse over its angles, a cubic as its
//! Bézier). When the span descends the generator runs backward, so its left normal is still
//! the segment's and the wall's front faces out.
//!
//! Every joint is smooth or two lines meeting: a smooth joint moves along the common normal,
//! so its seam is the shared ruling from the corner to `corner + t h n`. A joint is smooth by
//! [`smooth_joint_moved`] at the top's offset: its tangents are one, or the two walls'
//! moved ends there are within the zone of each other, so a kink the resolution cannot tell
//! from none (PF19-a2) takes the seam along the bisector of its normals, each wall within
//! the resolution of it, and no corner rule builds anything in it. Two lines' joint
//! moves on the meet of their moved lines. Both are straight. A gap whose corner pieces
//! would be within the zone is closed by the one plane through the joint and the moved
//! ends (PF19-a2). A wider gap is closed by the walls' tangent planes or a round corner's
//! cone (PF1473, PF1692). Other corners are refused by name ([`TaperUnsupported::Seam`]),
//! but for the corner routes `plan_ring` names. A drafted wall's edges have explicit pcurves: its
//! rims are its net's rows at `v = 0` and `v = h` (pcurves `v` constant, the same `u`), its
//! seams the lines `u` constant.
//!
//! Nothing meets below the end: a line whose moved length reaches zero, or an arc whose
//! moved radius does, is refused at the height where it does
//! ([`TaperRefusal::WallsMeet`]); a drafted wall that folds by its fold check
//! ([`TaperRefusal::Folds`]); and the region's [`walls_apart`] certificate proves that no
//! two moved segments meet otherwise, or the build stops undecided
//! ([`TaperUnsupported::Undecided`]). There is no event search: an apex, a ridge or a
//! change of the section's shape is not built for these regions.

mod placed;
mod trimmed;

use core::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{EdgeId, EdgeUse, FaceId, LoopRecord, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, CurveError, Ellipse, Line, Line2, PairEquations, PropertyError};
use scx_make::Defect;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_planar::{
    Clearance, ConicPieces, Corner, CornerCut, EllipseRun, Joint, JointPlan, LoopId, MovedLine,
    PieceCarrier, PlanPiece, Region, Segment, SegmentRef, smooth_joint_moved, walls_apart_cut,
};
use scx_surface::{DraftWall, Fold, Plane, Procedural, ProceduralError, Surface, SurfaceError};

use super::{Build, TaperFaces};
use crate::error::{TaperDefect, TaperError, TaperRefusal, TaperUnsupported};
use trimmed::Section;

/// How far an ellipse arc's end angle may stand from a quarter turn and still be read as
/// on an axis: the rounding of the angle from its end point. On a large ellipse that is a
/// length, so the move is limited as one too ([`ellipse_ends`]).
const QUARTER_SLACK: f64 = 1e-12;

/// The fraction of the zone an ellipse arc's end may be moved by to stand on an axis: the
/// wall's certificate is to the generator it is given and does not hold the move.
const END_SHIFT: f64 = 0.001;

/// The fraction of the zone a drafted wall's net is fitted within: solidcore's bound for a
/// drafted extrusion's wall, a tenth of the zone (`offset/draft/definition.rs`,
/// `wall_target`). Fitted at the resolution's approximation tolerance (half the zone) a
/// wall's net stood half the full check's allowance from its definition, and nothing read on
/// it could settle a pair (row `PF2460`). solidcore's taper rules its walls to offsets fitted
/// within a thousandth of the zone (`primitive_creation/p2/taper.rs`, `taper`); the
/// certified fit at that aim costs about 7x the build (88 "check-walls-3 slice 1"), so a
/// conic's or a rational curve's wall stays at this aim; a polynomial generator's wall is
/// ruled between offset rows ([`OFFSET_FIT`]).
// perf: the walls' pairs, which the full check refused before asking anything, are now
// asked: scx-taper general's Full checks 0.38 -> 6.68 s, its builds 4.98 -> 8.12 s
// (docs/research/88 "check-walls-3 slice 1").
const WALL_FIT: f64 = 0.1;

/// The share of the zone a polynomial generator's offset rows are fitted within: the pin's
/// taper offsets its profile at `approx_tol = 0.001 * tolerance` and rules each wall between
/// the generator and that offset (`primitive_creation/p2/taper.rs`, `taper`), which
/// [`DraftWall::ruled_generator`] walls are (row `PF2469`): the rows are one-dimensional
/// fits, so the pin's aim costs less than the two-direction fit at [`WALL_FIT`].
const OFFSET_FIT: f64 = 0.001;

/// An edge and the sense a loop runs along it.
type Use = (EdgeId, Sense);

/// The run of an ellipse arc's wall along it; `None` for any other segment. `moved` is how far the wall's top stands from its foot in the plane.
///
/// Each end is read from the arc as given, so the wall next to it reads the shared end as the
/// same place. An end within [`QUARTER_SLACK`] of an axis is put on it where that moves the
/// wall's ruling by no more than `limit`: with `a` and `b` the longer and the shorter semi-axis,
/// a point `v` out along the normal moves by at most `a + |v| a / b` for each radian, the most at
/// the top. Else it stays. Only an arc that ends in its start point is a whole turn; where the
/// two moves would close another arc or leave nothing of it, both ends stay.
fn ellipse_ends(s: &Segment, moved: f64, limit: f64) -> Option<EllipseRun> {
    let Segment::Ellipse {
        major,
        ratio,
        start,
        end,
        ..
    } = *s
    else {
        return None;
    };
    let (phi0, sweep) = s.ellipse_angles()?;
    let sense = if sweep > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let semi = fmath::hypot(major.x, major.y);
    let (long, short) = (semi.max(semi * ratio), semi.min(semi * ratio));
    let per_radian = long + moved.abs() * long / short;
    let on_axis = |t: f64| {
        let q = (t / FRAC_PI_2).round() * FRAC_PI_2;
        let off = (t - q).abs();
        if off <= QUARTER_SLACK && off * per_radian <= limit {
            q
        } else {
            t
        }
    };
    let t0 = sense.sign() * phi0;
    let t1 = t0 + sweep.abs();
    let (a0, a1) = (on_axis(t0), on_axis(t1));
    let ends = if start == end {
        [a0, a0 + TAU]
    } else if a0 < a1 && a1 < a0 + TAU {
        [a0, a1]
    } else {
        [t0, t1]
    };
    Some(EllipseRun { sense, ends })
}

/// A loop's wall faces, one a segment, its rim uses at the start and at the top, and the
/// faces a gap's tangent planes add, each with the segment whose wall it continues.
type RingFaces = (Vec<FaceId>, Vec<Use>, Vec<Use>, Vec<(SegmentRef, FaceId)>);

/// One loop as the build reads it.
struct Ring {
    in_loop: LoopId,
    segs: Vec<Segment>,
    /// Where the wall of each segment ends at the top: its joint moved to the top.
    tops: Vec<Point2>,
    /// Where the wall of the next segment starts at the top: the same point, but at a gap
    /// (the moved end of the next segment).
    outs: Vec<Point2>,
    /// At a gap, the meet of the two moved end tangents, where the two tangent planes'
    /// faces meet at the top.
    meets: Vec<Option<Point2>>,
    /// At a gap, how it is closed; `meets` holds the tangents' meet for every one, for the
    /// certificate.
    fills: Vec<Option<Fill>>,
    /// Each general segment's wall, checked, with the range of its net's top row the wall
    /// is ruled to where a closing corner cuts it (`None`: the drafted wall itself).
    walls: Vec<Option<(Wall, Option<Extent1d>)>>,
    /// The corners for [`walls_apart_cut`].
    cuts: Vec<CornerCut>,
    /// At a closing corner whose curved wall keeps its drafted surface, the curve the two
    /// walls meet in ([`Build::sections`], row `PF8846`).
    sections: Vec<Option<Section>>,
}

/// A wall the build drafts or rules.
#[allow(
    clippy::large_enum_variant,
    reason = "one a segment, held in place while a loop is planned: no allocation needed"
)]
enum Wall {
    /// A general segment's drafted wall, checked.
    Drafted(Procedural),
    /// An arc's rows at a closing corner (PF1722): its rational quadratic pieces at the
    /// start and the moved arc's at the top over the same parameter ([`Build::arc_rows`]),
    /// which the wall is ruled between (its cone is never cut).
    Rows {
        bottom: NurbsCurve<3>,
        top: NurbsCurve<3>,
    },
}

impl Wall {
    /// The range of its rows' parameter.
    fn along(&self) -> Extent1d {
        match self {
            Self::Drafted(w) => w.net().domain().x_interval(),
            Self::Rows { bottom, .. } => bottom.domain(),
        }
    }

    /// Its rows at the start and at the top.
    fn rows(&self) -> Result<(NurbsCurve<3>, NurbsCurve<3>), TaperError> {
        match self {
            Self::Drafted(w) => {
                let net = w.net();
                let range = net.domain();
                let iso = |v: f64| net.iso(ParamAxis::V, v).map_err(SurfaceError::Nurbs);
                Ok((iso(range.min().y)?, iso(range.max().y)?))
            }
            Self::Rows { bottom, top } => Ok((bottom.clone(), top.clone())),
        }
    }
}

/// How a gap (the moved segments part at a joint) is closed.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Fill {
    /// The two walls' tangent planes at the joint, meeting along the line from the joint to
    /// the moved end tangents' meet ([`Corner::Tangent`]).
    Planes,
    /// The cone with its apex at the joint through the arc of radius `|d|` about it from
    /// one moved end to the other, tangent to both walls along their end rulings
    /// ([`Corner::Round`]).
    Round,
    /// The one plane through the joint and the two moved ends, where the tangent planes'
    /// edges would be within the zone (PF19-a2, `chord_gap`).
    Chord,
}

/// One side of a sharp corner as its crossing reads it: its moved curve at the top, the
/// range searched, and the parameter there at the joint.
struct Side {
    top: Curve,
    over: Extent1d,
    at_joint: f64,
}

/// The faces of `region`'s tapered extrusion with ellipse arcs or cubics, into `b`, by the
/// segments given ([`scx_planar::Loop::sources`]); a refusal names the region's own segments.
pub(super) fn solid(
    b: &mut Build<'_>,
    region: &Region,
    corner: Corner,
    cx: &mut Cx<'_>,
) -> Result<TaperFaces, TaperError> {
    let mut budget = cx.budget();
    let loops = core::iter::once((LoopId::Outer, region.outer()))
        .chain(
            region
                .holes()
                .iter()
                .enumerate()
                .map(|(i, l)| (LoopId::Hole(i), l)),
        )
        .map(|(id, l)| b.plan_ring(id, l.segments(), corner, (&mut budget, cx.stop)))
        .collect::<Result<Vec<Ring>, TaperError>>()?;
    // The farthest any point moves: the offset, or a corner's travel.
    let d = b.slope * b.h_top;
    let mut reach = d.abs();
    let mut cuts = Vec::new();
    let mut lines = Vec::new();
    let ids = core::iter::once(LoopId::Outer).chain((0..region.holes().len()).map(LoopId::Hole));
    for (in_loop, r) in ids.zip(&loops) {
        for (k, s) in r.segs.iter().enumerate() {
            let p = s.end();
            let moved = [
                r.tops.get(k),
                r.outs.get(k),
                r.meets.get(k).and_then(Option::as_ref),
            ];
            for q in moved.into_iter().flatten() {
                reach = reach.max(fmath::hypot(q.x - p.x, q.y - p.y));
            }
        }
        cuts.extend(r.cuts.iter().map(|c| r.trimmed_cut(c)));
        // each line's wall by the ends stored for it (PF8650)
        for (k, s) in r.segs.iter().enumerate() {
            let prev = (k + r.segs.len() - 1) % r.segs.len();
            if let (Segment::Line { .. }, Some(&q0), Some(&q1)) =
                (s, r.outs.get(prev), r.tops.get(k))
            {
                let at = SegmentRef {
                    in_loop,
                    segment: k,
                };
                lines.push(MovedLine { at, ends: [q0, q1] });
            }
        }
    }
    if let Clearance::Undecided { between } = walls_apart_cut(region, d, reach, &cuts, &lines) {
        return Err(TaperError::Unsupported(TaperUnsupported::Undecided {
            between,
        }));
    }
    let mut walls = Vec::with_capacity(loops.len());
    let mut bottoms = Vec::with_capacity(loops.len());
    let mut uppers = Vec::with_capacity(loops.len());
    let mut corners = Vec::new();
    for r in loops {
        let (faces, bottom, upper, gap_faces) = b.build_ring(r)?;
        // in the loop's order, to the order given
        let mut faces: Vec<Vec<FaceId>> = faces.into_iter().map(|f| vec![f]).collect();
        let sources = match walls.len() {
            0 => region.outer().sources(),
            k => region.holes().get(k - 1).ok_or_else(defect)?.sources(),
        };
        if sources.turned() {
            faces.reverse();
        }
        let faces = sources.by_given(faces).into_iter();
        walls.push(faces.map(|of| of.concat()).collect());
        bottoms.push(bottom);
        uppers.push(upper);
        for (at, f) in gap_faces {
            corners.push((region.given(at).ok_or_else(defect)?, f));
        }
    }
    let (start, end) = b.caps(Some(bottoms), uppers, false)?;
    Ok(TaperFaces {
        start: start.ok_or_else(defect)?,
        ends: end.into_iter().collect(),
        walls,
        corners,
        warnings: Vec::new(),
    })
}

/// The points a folded cubic's top row is interpolated through, less one, and the samples
/// of its curvature over the part kept (row `PF2845`).
const FOLD_SAMPLES: usize = 512;

/// Whether segment `s`'s offset by `d` to its left passes a radius of curvature at its own
/// parameter `at`: `1 - d kappa <= 0`, `kappa` its signed curvature there (the drafted
/// wall's fold, [`DraftWall`]'s fold check, read at one point).
fn folds(s: &Segment, at: f64, d: f64) -> bool {
    let Some([d1, d2]) = s
        .derivatives(at, 2)
        .as_deref()
        .and_then(|v| <[Vec2; 2]>::try_from(v).ok())
    else {
        return false;
    };
    let speed = fmath::hypot(d1.x, d1.y);
    if !(speed > 0.0 && speed.is_finite()) {
        return false;
    }
    let kappa = (d1.x * d2.y - d1.y * d2.x) / (speed * speed * speed);
    1.0 - d * kappa <= 0.0
}

/// The unit left normal of `v`.
fn left(v: Vec2) -> Option<Vec2> {
    let l = fmath::hypot(v.x, v.y);
    (l > 0.0 && l.is_finite()).then(|| Vec2::new(-v.y / l, v.x / l))
}

/// The meet of the lines through `p` along `ta` and `tc`, each moved `d` to its left. Solved for
/// its travel from `p`, so that no product of a coordinate far from the origin is divided by the
/// small determinant of a slight turn (PF8650: 7e-5 off at 1e6 for a turn of 5e-7).
fn meet(p: Point2, ta: Vec2, tc: Vec2, d: f64) -> Option<Point2> {
    let (na, nc) = (left(ta)?, left(tc)?);
    let det = na.x * nc.y - na.y * nc.x;
    if det.abs() <= 1e-12 {
        return None;
    }
    // the travel `v` has `v . na = v . nc = d`; the form whose divisor loses nothing
    let along = na.x * nc.x + na.y * nc.y;
    let v = if along > 0.0 {
        (na + nc) * (d / (1.0 + along))
    } else {
        Vec2::new(nc.y - na.y, na.x - nc.x) * (d / det)
    };
    Some(p + v)
}

fn defect() -> TaperError {
    TaperError::Defect(TaperDefect::Plan)
}

/// The use along an edge with a pcurve on the line `at + dir s` over `interval`.
fn on_line(
    e: EdgeId,
    sense: Sense,
    at: Point2,
    dir: Vec2,
    interval: Extent1d,
) -> Result<EdgeUse, TaperError> {
    let line = Line2::new(at, dir)?;
    Ok(EdgeUse::new(
        e,
        sense,
        UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval,
        },
    ))
}

impl Build<'_> {
    /// One loop's tops, refusals and walls, before anything is written.
    ///
    /// A sharp corner that is not two lines meeting (PF1473) is moved as the pin's offset
    /// method moves it (`CreateTaperExtrude`'s trimmed offsets, `ruled_surface_from_offset`)
    /// when the corner rule is not [`Corner::Extend`] (the pin's `CurveExtension` refuses a curve
    /// that is neither a line nor an arc, `sm_DraftInput`):
    /// - where the moved segments cross ([`Self::crossing`]), whatever the two segments are, each wall is ruled from its
    ///   segment to its moved curve cut at the crossing, so the two share the straight seam
    ///   from the joint to it (an arc's from its exact rows, [`Self::arc_rows`], PF1722);
    /// - where they part, each wall is its own and the gap is closed (whatever the two
    ///   segments are; an arc's wall is its cone, whose end ruling and tangent plane there
    ///   are as a drafted wall's, PF1692): under [`Corner::Tangent`] by the two walls'
    ///   tangent planes at the joint, meeting along the line from the joint to the meet of
    ///   the moved end tangents (the pin's `LinearExtension` pieces ruled to the corner,
    ///   `corner_offset`); under [`Corner::Round`] (two lines too) by the cone with its apex
    ///   at the joint through the arc of radius `|d|` about it, tangent to both walls along
    ///   their end rulings (the pin's arc about the corner ruled to the corner).
    ///
    /// A gap (the moved segments part) whose corner pieces would be within the zone
    /// (`chord_gap`: the tangent planes' top edges within the zone, PF19-a2)
    /// is closed, under [`Corner::Tangent`] or [`Corner::Round`] and whatever the two
    /// segments are (two lines under the round rule only: under the others they meet), by
    /// the one plane through the joint and the two moved ends, which holds
    /// both walls' end rulings (the pin's straight pieces between the moved ends where its
    /// corner curves are all shorter than its tolerance, `add_corner`, B632).
    ///
    /// Where a drafted wall's crossed corners all meet lines, and the curve each pair meets in
    /// is proved, the wall is not ruled: it keeps its drafted surface and is trimmed by that
    /// curve ([`Self::sections`], row `PF8846`).
    ///
    /// Any other sharp corner is refused by name ([`TaperUnsupported::Seam`]).
    fn plan_ring(
        &self,
        in_loop: LoopId,
        segs: &[Segment],
        corner: Corner,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Ring, TaperError> {
        let n = segs.len();
        let d = self.slope * self.h_top;
        let at = |segment: usize| SegmentRef { in_loop, segment };
        let mut walls = Vec::with_capacity(n);
        // (row `PF2845`) a cubic whose drafted wall folds: its fold check's refusal, kept
        // until both of its ends are cut ([`Self::folded_rows`])
        let mut folded: Vec<Option<TaperError>> = Vec::with_capacity(n);
        for (k, s) in segs.iter().enumerate() {
            let (wall, fold) = if s.is_general() {
                match self.draft_wall(s, at(k)) {
                    Ok(wall) => (
                        Some((
                            Wall::Drafted(Procedural::new(wall).map_err(SurfaceError::Procedural)?),
                            None,
                        )),
                        None,
                    ),
                    Err(e @ TaperError::Refused(TaperRefusal::Folds { .. }))
                        if corner != Corner::Extend && matches!(s, Segment::Cubic { .. }) =>
                    {
                        (Some((self.folded_rows(s)?, None)), Some(e))
                    }
                    Err(e) => return Err(e),
                }
            } else {
                (None, None)
            };
            walls.push(wall);
            folded.push(fold);
        }
        // whether segment `k`'s wall folds at its end `at` (0 or 1, its own parameter)
        let folds_at = |k: usize, s: &Segment, at: f64| {
            folded.get(k).is_some_and(Option::is_some) && folds(s, at, d)
        };
        let mut tops = Vec::with_capacity(n);
        let mut outs = Vec::with_capacity(n);
        let mut meets = vec![None; n];
        let mut fills = vec![None; n];
        let mut cuts = Vec::new();
        if let [whole @ Segment::Circle { .. }] = *segs {
            // its seam
            tops.push(whole.start());
            outs.push(whole.start());
        } else {
            for (j, (s, t)) in segs.iter().zip(segs.iter().cycle().skip(1)).enumerate() {
                let next = (j + 1) % n;
                let between = [at(j), at(next)];
                let p = s.end();
                let (ta, tc) = (s.derivative_at(1.0), t.derivative_at(0.0));
                // (row `PF2845`) a joint where a cubic's offset folds: the pin's trimmed offsets
                // cut it where the moved curves cross past the fold, the joint's swallowtail
                // dropped (`create_trimmed_offsets`), as at a closing corner
                let fold = folds_at(j, s, 1.0) || folds_at(next, t, 0.0);
                if !fold && smooth_joint_moved(s, t, d, self.res) {
                    let ua = left(ta).ok_or_else(defect)?;
                    let uc = left(tc).ok_or_else(defect)?;
                    // The unit sum of the two left normals: `left` of it turned right.
                    let nrm = left(Vec2::new(ua.y + uc.y, -(ua.x + uc.x))).ok_or_else(defect)?;
                    let top = Point2::new(p.x + d * nrm.x, p.y + d * nrm.y);
                    tops.push(top);
                    outs.push(top);
                    continue;
                }
                let seam = if fold {
                    let k = if folds_at(j, s, 1.0) { j } else { next };
                    folded.get(k).cloned().flatten().ok_or_else(defect)?
                } else {
                    TaperError::Unsupported(TaperUnsupported::Seam { between })
                };
                let cross = ta.x * tc.y - ta.y * tc.x;
                let lines = matches!((s, t), (Segment::Line { .. }, Segment::Line { .. }));
                let gap = cross * d < 0.0;
                // two lines meet exactly but under the round rule
                let chord = if !fold
                    && (!lines || corner == Corner::Round)
                    && corner != Corner::Extend
                    && gap
                {
                    self.chord_gap(p, ta, tc, d)?
                } else {
                    None
                };
                if let Some((top, out, m)) = chord {
                    // a gap whose tangent planes' edges would be within the zone (PF19-a2):
                    // closed by the plane through the joint and the two moved ends, the
                    // pin's straight pieces between the moved ends where its corner curves
                    // are all shorter than its tolerance (`add_corner`, B632)
                    tops.push(top);
                    outs.push(out);
                    if let Some(slot) = meets.get_mut(j) {
                        *slot = Some(m);
                    }
                    if let Some(slot) = fills.get_mut(j) {
                        *slot = Some(Fill::Chord);
                    }
                    // the tangent planes' gap holds the chord's: the certificate reads it
                    cuts.push(CornerCut::Gap { at: at(j), meet: m });
                } else if lines && !(corner == Corner::Round && gap) {
                    let top = meet(p, ta, tc, d).ok_or(seam)?;
                    tops.push(top);
                    outs.push(top);
                } else if corner == Corner::Extend {
                    return Err(seam);
                } else if gap && !fold {
                    // a gap: closed by the two walls' tangent planes, or by the round
                    // corner's cone (the pin's `LinearExtension` pieces or its arc about the
                    // corner, each ruled to the corner, `corner_offset`); an arc's wall is
                    // its cone, whose end ruling and tangent plane there are a line's
                    let ua = left(ta).ok_or_else(defect)?;
                    let uc = left(tc).ok_or_else(defect)?;
                    let m = meet(p, ta, tc, d).ok_or(seam)?;
                    tops.push(Point2::new(p.x + d * ua.x, p.y + d * ua.y));
                    outs.push(Point2::new(p.x + d * uc.x, p.y + d * uc.y));
                    if let Some(slot) = meets.get_mut(j) {
                        *slot = Some(m);
                    }
                    if let Some(slot) = fills.get_mut(j) {
                        *slot = Some(if corner == Corner::Round {
                            Fill::Round
                        } else {
                            Fill::Planes
                        });
                    }
                    // the round's arc lies in the tangent planes' gap: the certificate
                    // reads that
                    cuts.push(CornerCut::Gap { at: at(j), meet: m });
                } else {
                    // closing: the moved curves cross; an arc's wall is ruled from its rows
                    // (PF1722), as the pin rules every wall from its offset
                    for (k, x) in [(j, s), (next, t)] {
                        if let (Segment::Arc { .. }, Some(slot @ None)) = (x, walls.get_mut(k)) {
                            *slot = Some((self.arc_rows(x)?, None));
                        }
                    }
                    let (top, [ua, uc]) = self
                        .crossing([s, t], [j, next], &walls, fold, (budget, stop))?
                        .ok_or(seam)?;
                    let ascending = self.place.g > 0.0;
                    let mut end = ua;
                    let mut start = uc;
                    // the segment's own parameter in `[0, 1]` at a row's `u`
                    let own = |along: Extent1d, u: f64| {
                        let f = (u - along.min()) / along.length();
                        if ascending { f } else { 1.0 - f }
                    };
                    if let Some(Some((w, rule))) = walls.get_mut(j) {
                        let along = w.along();
                        let r = rule.get_or_insert(along);
                        *rule = if ascending {
                            Extent1d::new(r.min(), ua)
                        } else {
                            Extent1d::new(ua, r.max())
                        };
                        let _ = rule.ok_or(Defect::Interval)?;
                        end = own(along, ua);
                    }
                    if let Some(Some((w, rule))) = walls.get_mut(next) {
                        let along = w.along();
                        let r = rule.get_or_insert(along);
                        *rule = if ascending {
                            Extent1d::new(uc, r.max())
                        } else {
                            Extent1d::new(r.min(), uc)
                        };
                        let _ = rule.ok_or(Defect::Interval)?;
                        start = own(along, uc);
                    }
                    cuts.push(CornerCut::Closing {
                        at: at(j),
                        end,
                        start,
                        runs: [s, t].map(|x| self.ellipse_run(x)),
                    });
                    tops.push(top);
                    outs.push(top);
                }
            }
        }
        for (k, s) in segs.iter().enumerate() {
            let prev = (k + n - 1) % n;
            match *s {
                Segment::Line { start, end } => {
                    let (Some(&q0), Some(&q1)) = (outs.get(prev), tops.get(k)) else {
                        return Err(defect());
                    };
                    let (dx, dy) = (end.x - start.x, end.y - start.y);
                    let l0 = fmath::hypot(dx, dy);
                    let l1 = ((q1.x - q0.x) * dx + (q1.y - q0.y) * dy) / l0;
                    if l1 <= self.tol {
                        let f = l0 / (l0 - l1);
                        let h = self.h_top * f;
                        let mid = Point2::new(
                            0.5 * (start.x + end.x) + f * (0.5 * (q0.x + q1.x - start.x - end.x)),
                            0.5 * (start.y + end.y) + f * (0.5 * (q0.y + q1.y - start.y - end.y)),
                        );
                        return Err(TaperError::Unsupported(TaperUnsupported::WallsMeet {
                            at: Length::from_mm(h),
                            point: self.place.at(mid, h),
                            between: [at(prev), at((k + 1) % n)],
                        }));
                    }
                }
                Segment::Arc {
                    centre,
                    start,
                    end,
                    sense,
                } => {
                    let r = 0.5
                        * (fmath::hypot(start.x - centre.x, start.y - centre.y)
                            + fmath::hypot(end.x - centre.x, end.y - centre.y));
                    self.radius_stays(r, sense, centre, at(k))?;
                }
                Segment::Circle {
                    centre,
                    radius,
                    sense,
                    ..
                } => {
                    self.radius_stays(radius, sense, centre, at(k))?;
                }
                _ => {}
            }
        }
        // a folded wall is kept only where both its ends are cut past its folds: its offset
        // between the cuts no longer folds (row `PF2845`); else its fold check's refusal
        for (k, s) in segs.iter().enumerate() {
            let Some(Some(refusal)) = folded.get(k) else {
                continue;
            };
            let Some(Some((w, Some(rule)))) = walls.get(k) else {
                return Err(refusal.clone());
            };
            let along = w.along();
            let own = |u: f64| {
                let f = (u - along.min()) / along.length();
                if self.place.g > 0.0 { f } else { 1.0 - f }
            };
            let (a, b) = (own(rule.min()), own(rule.max()));
            let (lo, hi) = (a.min(b), a.max(b));
            #[allow(clippy::cast_precision_loss, reason = "a small count")]
            let clear = (0..=FOLD_SAMPLES)
                .map(|i| lo + (hi - lo) * i as f64 / FOLD_SAMPLES as f64)
                .all(|f| !folds(s, f, d));
            if !clear {
                return Err(refusal.clone());
            }
        }
        let mut ring = Ring {
            in_loop,
            segs: segs.to_vec(),
            tops,
            outs,
            meets,
            fills,
            walls,
            cuts,
            sections: vec![None; n],
        };
        ring.sections = self.sections(&ring, (budget, stop))?;
        Ok(ring)
    }

    /// At a gap (the moved segments part) at the joint `p`, the segments' tangents there
    /// `ta`, `tc` and the top's offset `d`: the two moved ends and the moved end tangents'
    /// meet, where the tangent planes' top edges (moved end to meet) would be no longer
    /// than the zone, the accuracy below which no edge is built; `None` otherwise. Read on
    /// the points as placed at the top, as the body's check reads the edges.
    fn chord_gap(
        &self,
        p: Point2,
        ta: Vec2,
        tc: Vec2,
        d: f64,
    ) -> Result<Option<(Point2, Point2, Point2)>, TaperError> {
        let ua = left(ta).ok_or_else(defect)?;
        let uc = left(tc).ok_or_else(defect)?;
        let Some(m) = meet(p, ta, tc, d) else {
            return Ok(None);
        };
        let top = Point2::new(p.x + d * ua.x, p.y + d * ua.y);
        let out = Point2::new(p.x + d * uc.x, p.y + d * uc.y);
        let h = self.h_top;
        let at_m = self.place.at(m, h);
        let short = |q: Point2| self.place.at(q, h).distance(at_m) <= self.res.zone().mm();
        Ok((short(top) || short(out)).then_some((top, out, m)))
    }

    /// The crossing nearest the joint of the moved curves of `s`, ending at the joint, and
    /// `t`, starting there (segments `[j, next]`): the point at the top in the plane, and the
    /// parameters of the walls' nets' top rows (a line's own, `[0, 1]`) at it. Each crossing
    /// of the two top curves is a zero of [`PairEquations::Crossing`] seen along the span,
    /// proved unique in its ranges by the Krawczyk test; the one nearest the joint along both
    /// is taken (the pin trims its offsets at their intersection, `create_trimmed_offsets`).
    /// `None` where none is proved: refused by the caller.
    fn crossing(
        &self,
        [s, t]: [&Segment; 2],
        [j, next]: [usize; 2],
        walls: &[Option<(Wall, Option<Extent1d>)>],
        fold: bool,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Option<(Point2, [f64; 2])>, TaperError> {
        let ascending = self.place.g > 0.0;
        let side = |seg: &Segment, k: usize, at_end: bool| -> Result<Side, TaperError> {
            if let Segment::Line { start, end } = *seg {
                let nrm = left(end - start).ok_or_else(defect)?;
                let d = self.slope * self.h_top;
                let a = Point2::new(start.x + d * nrm.x, start.y + d * nrm.y);
                let dir = end - start;
                let line = Line::new(self.place.at(a, self.h_top), self.place.dir(dir.x, dir.y))?;
                let over = Extent1d::new(0.0, 1.0).ok_or(Defect::Interval)?;
                return Ok(Side {
                    top: Curve::Line(line),
                    over,
                    at_joint: if at_end { 1.0 } else { 0.0 },
                });
            }
            let Some(Some((w, _))) = walls.get(k) else {
                return Err(defect());
            };
            let (_, row) = w.rows()?;
            let over = w.along();
            // `u` runs along the loop when the span ascends
            let at_joint = if at_end == ascending {
                over.max()
            } else {
                over.min()
            };
            Ok(Side {
                top: Curve::Nurbs(Arc::new(row)),
                over,
                at_joint,
            })
        };
        let (a, c) = (side(s, j, true)?, side(t, next, false)?);
        let zeros = match a.top.pair_zeros(
            a.over,
            &c.top,
            c.over,
            PairEquations::Crossing {
                view: self.place.up(),
            },
            self.tol,
            budget,
            stop,
        ) {
            Ok(z) => z,
            Err(PropertyError::Stopped) => {
                stop.check()?;
                return Ok(None);
            }
            Err(_) => return Ok(None),
        };
        // (row `PF2845`) at a fold, the crossing past it: where neither moved curve folds
        // (the joints swallowtail touches the neighbours moved curve at the joint, and its
        // interpolated row crosses it there within rounding)
        let d = self.slope * self.h_top;
        let past_fold = |seg: &Segment, x: &Side, u: f64| {
            let f = if matches!(seg, Segment::Line { .. }) {
                u
            } else {
                let f = (u - x.over.min()) / x.over.length();
                if ascending { f } else { 1.0 - f }
            };
            !folds(seg, f, d)
        };
        let far =
            |x: &Side, u: f64| (u - x.at_joint).abs() / x.over.length().max(f64::MIN_POSITIVE);
        let best = zeros
            .iter()
            .filter(|z| z.proved && z.to.is_none())
            .filter(|z| !fold || (past_fold(s, &a, z.at[0]) && past_fold(t, &c, z.at[1])))
            .min_by(|p, q| {
                let fp = far(&a, p.at[0]) + far(&c, p.at[1]);
                let fq = far(&a, q.at[0]) + far(&c, q.at[1]);
                fp.total_cmp(&fq)
            });
        let Some(z) = best else {
            return Ok(None);
        };
        let m = a.top.point(z.at[0]) - self.place.at(Point2::new(0.0, 0.0), self.h_top);
        let top = Point2::new(m.dot(self.place.x), m.dot(self.place.y));
        Ok(Some((top, z.at)))
    }

    /// A moved arc's radius stays above the resolution up to the end, or the walls meet
    /// where it closes.
    fn radius_stays(
        &self,
        r: f64,
        sense: Sense,
        centre: Point2,
        seg: SegmentRef,
    ) -> Result<(), TaperError> {
        let shrink = sense.sign() * self.slope;
        if r - shrink * self.h_top <= self.tol {
            let h = r / shrink;
            return Err(TaperError::Unsupported(TaperUnsupported::WallsMeet {
                at: Length::from_mm(h),
                point: self.place.at(centre, h),
                between: [seg, seg],
            }));
        }
        Ok(())
    }

    /// The drafted wall of a general segment, its fold check passed.
    fn draft_wall(&self, s: &Segment, seg: SegmentRef) -> Result<DraftWall, TaperError> {
        let (curve, range) = self.generator(s)?;
        let heights = Extent1d::new(0.0, self.h_top).ok_or(Defect::Interval)?;
        let wall = DraftWall::new(
            &curve,
            range,
            self.place.up(),
            self.slope,
            heights,
            self.res.zone()
                * if DraftWall::ruled_generator(&curve) {
                    OFFSET_FIT
                } else {
                    WALL_FIT
                },
        )
        .map_err(|e| match e {
            ProceduralError::SelfIntersecting { radius, .. } => {
                TaperError::Refused(TaperRefusal::Folds {
                    segment: seg,
                    at: Length::from_mm(radius / self.slope.abs()),
                    radius: Length::from_mm(radius),
                })
            }
            e => SurfaceError::Procedural(e).into(),
        })?;
        if let Fold::Undecided { .. } = wall.fold() {
            return Err(TaperError::Unsupported(TaperUnsupported::Undecided {
                between: [seg, seg],
            }));
        }
        Ok(wall)
    }

    /// The segment placed at the start as a curve, run backward when the span descends, and its
    /// parameter range: an ellipse arc, wherever it is cut, as the ellipse over its angles
    /// ([`Self::ellipse_arc`]: the wall's fit is many times cheaper on the conic than on its
    /// rational image, PF8349); a cubic, a hyperbola arc (its rational quadratic) or a Bézier
    /// as its Bézier over `[0, 1]`.
    fn generator(&self, s: &Segment) -> Result<(Curve, Extent1d), TaperError> {
        if let Segment::Ellipse { .. } = s {
            return self.ellipse_arc(s).ok_or_else(defect);
        }
        let g = if self.place.g > 0.0 { *s } else { s.reversed() };
        let lift = |p: Point2| self.place.at(p, 0.0).to_array();
        let (knots, pts, weights, top, degree) = match g {
            Segment::Cubic { start, c1, c2, end } => (
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                vec![lift(start), lift(c1), lift(c2), lift(end)],
                None,
                1.0,
                3,
            ),
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => (
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![lift(start), lift(apex), lift(end)],
                Some(vec![1.0, weight, 1.0]),
                1.0,
                2,
            ),
            Segment::Bezier(b) => {
                let n = b.degree();
                (
                    [vec![0.0; n + 1], vec![1.0; n + 1]].concat(),
                    b.controls().iter().map(|&p| lift(p)).collect(),
                    None,
                    1.0,
                    n,
                )
            }
            _ => return Err(defect()),
        };
        let k = KnotVector::new(degree, knots).map_err(CurveError::Nurbs)?;
        let c = NurbsCurve::new(k, pts, weights).map_err(CurveError::Nurbs)?;
        let range = Extent1d::new(0.0, top).ok_or(Defect::Interval)?;
        Ok((Curve::Nurbs(Arc::new(c)), range))
    }

    /// (row `PF2845`) A cubic's rows where its drafted wall folds, the pin's
    /// `ruled_surface_from_offset` inputs (`CreateTaperExtrude` offsets the profile and trims
    /// the offsets where they cross, `create_trimmed_offsets`, so a swallowtail at a joint is
    /// cut away): at the start, the generator ([`Self::generator`]); at the top, its offset
    /// by `t h` to the left, which passes a radius of curvature, interpolated through
    /// [`FOLD_SAMPLES`] points of its definition at the generator's parameter. The fold
    /// ends of that row are cut at the crossings with the neighbours' moved curves
    /// ([`Self::crossing`]); the wall is ruled from the generator to what is left of it.
    // sampled: the top row is interpolated, not fitted within a bound; the ruled wall is
    // `Owed::RuledCorner` as every ruled wall here ([`Self::draft_face`])
    fn folded_rows(&self, s: &Segment) -> Result<Wall, TaperError> {
        let ascending = self.place.g > 0.0;
        let (curve, range) = self.generator(s)?;
        let Curve::Nurbs(bottom) = curve else {
            return Err(defect());
        };
        let d = self.slope * self.h_top;
        let mut data = Vec::with_capacity(FOLD_SAMPLES + 1);
        let mut t = Vec::with_capacity(FOLD_SAMPLES + 1);
        for i in 0..=FOLD_SAMPLES {
            #[allow(clippy::cast_precision_loss, reason = "a small count")]
            let f = i as f64 / FOLD_SAMPLES as f64;
            let u = range.min() + f * range.length();
            // the segment's own parameter there
            let own = if ascending { f } else { 1.0 - f };
            let nrm = left(s.derivative_at(own)).ok_or_else(defect)?;
            let p = s.point_at(own);
            data.push(
                self.place
                    .at(Point2::new(p.x + d * nrm.x, p.y + d * nrm.y), self.h_top)
                    .to_array(),
            );
            t.push(u);
        }
        let top = interpolate(&data, &t, 3, &End::Point, &End::Point)
            .map_err(|_| defect())?
            .into_curve()
            .map_err(CurveError::Nurbs)?;
        Ok(Wall::Rows {
            bottom: (*bottom).clone(),
            top,
        })
    }

    /// An arc's rows at a closing corner (PF1722), the pin's `ruled_surface_from_offset`
    /// inputs for an arc (its generator and its offset, both exact): at the start, its
    /// rational quadratic pieces ([`Segment::conic_pieces`], run backward when the span
    /// descends, as [`Self::generator`] runs a drafted wall's); at the top, the same controls
    /// and weights scaled about the centre by the moved radius over the radius (the moved
    /// arc, `r - sense t h`, [`Self::radius_stays`]), the same parameter.
    fn arc_rows(&self, s: &Segment) -> Result<Wall, TaperError> {
        let Segment::Arc {
            centre,
            start,
            end,
            sense,
        } = *s
        else {
            return Err(defect());
        };
        let r = 0.5
            * (fmath::hypot(start.x - centre.x, start.y - centre.y)
                + fmath::hypot(end.x - centre.x, end.y - centre.y));
        let k = (r - sense.sign() * self.slope * self.h_top) / r;
        let g = if self.place.g > 0.0 { *s } else { s.reversed() };
        let c = g.conic_pieces().ok_or_else(defect)?;
        let (knots, weights) = conic_knots(&c);
        let row = |h: f64, scale: f64| -> Result<NurbsCurve<3>, TaperError> {
            let pts = c
                .controls
                .iter()
                .map(|&q| {
                    let m = Point2::new(
                        centre.x + scale * (q.x - centre.x),
                        centre.y + scale * (q.y - centre.y),
                    );
                    self.place.at(m, h).to_array()
                })
                .collect();
            let kv = KnotVector::new(2, knots.clone()).map_err(CurveError::Nurbs)?;
            Ok(NurbsCurve::new(kv, pts, Some(weights.clone())).map_err(CurveError::Nurbs)?)
        };
        Ok(Wall::Rows {
            bottom: row(0.0, 1.0)?,
            top: row(self.h_top, k)?,
        })
    }

    /// The run of an ellipse arc's wall along the segment as given ([`ellipse_ends`]), the one
    /// its drafted wall ([`Self::ellipse_arc`]) and its clearance ([`CornerCut::Closing`]) both
    /// have; `None` for any other segment.
    fn ellipse_run(&self, s: &Segment) -> Option<EllipseRun> {
        ellipse_ends(s, self.slope * self.h_top, END_SHIFT * self.res.zone().mm())
    }

    /// An ellipse arc as the placed ellipse over its run, backward when the span descends (the
    /// parameter runs clockwise for a clockwise arc); `None` for any other segment.
    fn ellipse_arc(&self, s: &Segment) -> Option<(Curve, Extent1d)> {
        let Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } = *s
        else {
            return None;
        };
        let run = self.ellipse_run(s)?;
        let run = if self.place.g > 0.0 {
            run
        } else {
            run.reversed()
        };
        let (sense, [t0, t1]) = (run.sense, run.ends);
        let semi = fmath::hypot(major.x, major.y);
        let frame = Frame::new(
            self.place.at(centre, 0.0),
            self.place.z,
            self.place.dir(major.x, major.y),
        )?;
        let e = Ellipse::new(
            frame,
            Length::from_mm(semi),
            Length::from_mm(semi * ratio),
            sense,
        )
        .ok()?;
        Some((Curve::Ellipse(e), Extent1d::new(t0, t1)?))
    }

    /// One loop's walls, written; returns each segment's wall and the rim uses at the start
    /// and at the top, along the loop.
    fn build_ring(&mut self, ring: Ring) -> Result<RingFaces, TaperError> {
        let h = self.h_top;
        let n = ring.segs.len();
        let at = |segment: usize| SegmentRef {
            in_loop: ring.in_loop,
            segment,
        };
        if let [
            s @ Segment::Circle {
                centre,
                radius,
                seam,
                sense,
            },
        ] = ring.segs.as_slice()
        {
            let p = PlanPiece {
                source: at(0),
                base: Some(*s),
                carrier: PieceCarrier::Circle {
                    centre: *centre,
                    radius: *radius,
                    sense: *sense,
                },
                end: None,
            };
            let rho = radius - sense.sign() * self.slope * h;
            // at the circle's own seam, as its base vertex and both rims
            let t = self.w.vertex(
                self.place
                    .at(scx_planar::circle_point(*centre, *seam, rho, 0.0), h),
            )?;
            let (f, (bottom, upper)) = self.whole_circle(&p, &[t], [None, None])?;
            return Ok((vec![f], bottom, upper, Vec::new()));
        }
        let mut base = Vec::with_capacity(n);
        let mut top = Vec::with_capacity(n);
        let mut out = Vec::with_capacity(n);
        let mut seams = Vec::with_capacity(n);
        let mut seams_out = Vec::with_capacity(n);
        let mut gaps = Vec::new();
        // gaps closed by one face: the joint and its top points, the base and the two top
        // vertices, and the fill
        let mut ones = Vec::new();
        for (k, s) in ring.segs.iter().enumerate() {
            let (Some(&q), Some(&o), Some(&m)) =
                (ring.tops.get(k), ring.outs.get(k), ring.meets.get(k))
            else {
                return Err(defect());
            };
            let b = self.w.vertex(self.place.at(s.end(), 0.0))?;
            let t = self.w.vertex(self.place.at(q, h))?;
            let seam = match ring.sections.get(k).and_then(Option::as_ref) {
                Some(section) => self.section_edge(section, b, t)?,
                None => self.w.line(b, t)?,
            };
            let fill = ring.fills.get(k).copied().flatten();
            let (t_out, seam_out) = if let Some(one @ (Fill::Chord | Fill::Round)) = fill {
                let to = self.w.vertex(self.place.at(o, h))?;
                ones.push((k, [s.end(), q, o], b, [t, to], one));
                (to, self.w.line(b, to)?)
            } else if let Some(m) = m {
                let to = self.w.vertex(self.place.at(o, h))?;
                let tm = self.w.vertex(self.place.at(m, h))?;
                gaps.push((k, b, [t, tm, to]));
                (to, self.w.line(b, to)?)
            } else {
                (t, seam)
            };
            base.push(b);
            top.push(t);
            out.push(t_out);
            seams.push(seam);
            seams_out.push(seam_out);
        }
        let mut faces = Vec::with_capacity(n);
        let mut bottom = Vec::with_capacity(n);
        let mut upper = Vec::with_capacity(n + 2 * gaps.len() + ones.len());
        let mut corners = Vec::with_capacity(2 * gaps.len() + ones.len());
        for (k, (s, wall)) in ring.segs.iter().zip(ring.walls).enumerate() {
            let prev = (k + n - 1) % n;
            let (Some(&b0), Some(&b1), Some(&t0), Some(&t1), Some(&q0), Some(&q1)) = (
                base.get(prev),
                base.get(k),
                out.get(prev),
                top.get(k),
                ring.outs.get(prev),
                ring.tops.get(k),
            ) else {
                return Err(defect());
            };
            let (Some(&s0), Some(&s1)) = (seams_out.get(prev), seams.get(k)) else {
                return Err(defect());
            };
            let (f, lo, hi) = if let Some((w, rule)) = wall {
                let sections = [prev, k].map(|j| ring.sections.get(j).and_then(Option::as_ref));
                self.draft_face(&w, rule, [b0, b1, t0, t1], [s0, s1], sections)?
            } else {
                let (surface, upper_seg) = match *s {
                    Segment::Line { .. } => (
                        Surface::Plane(self.place.line_plane(s, self.slope)?),
                        Segment::line(q0, q1),
                    ),
                    Segment::Arc {
                        centre,
                        start,
                        end,
                        sense,
                    } => {
                        let radius = 0.5
                            * (fmath::hypot(start.x - centre.x, start.y - centre.y)
                                + fmath::hypot(end.x - centre.x, end.y - centre.y));
                        let piece = PlanPiece {
                            source: at(k),
                            base: Some(*s),
                            carrier: PieceCarrier::Circle {
                                centre,
                                radius,
                                sense,
                            },
                            end: Some(JointPlan {
                                kind: Joint::Lines,
                                at: s.end(),
                            }),
                        };
                        let upper = Segment::arc(centre, q0, q1, sense);
                        (self.wall(&piece)?.surface(), upper)
                    }
                    _ => return Err(defect()),
                };
                let lo = self.rim(s, 0.0, [b0, b1], at(k))?;
                let hi = self.rim(&upper_seg, h, [t0, t1], at(k))?;
                let uses = vec![lo, s1, (hi.0, hi.1.reversed()), (s0.0, s0.1.reversed())];
                (self.face(surface, uses)?, lo, hi)
            };
            faces.push(f);
            bottom.push(lo);
            upper.push(hi);
            if let Some(&(_, b, [t, tm, to])) = gaps.iter().find(|g| g.0 == k) {
                // the gap after this segment: its wall's tangent plane, then the next one's
                let next = (k + 1) % n;
                let (Some(sa), Some(sc)) = (seams.get(k), seams_out.get(k)) else {
                    return Err(defect());
                };
                let (ta, tc) = (s.derivative_at(1.0), {
                    let t_seg = ring.segs.get(next).ok_or_else(defect)?;
                    t_seg.derivative_at(0.0)
                });
                let sm = self.w.line(b, tm)?;
                for (from, to_v, side_seam, end_seam, tangent, source) in
                    [(t, tm, *sa, sm, ta, at(k)), (tm, to, sm, *sc, tc, at(next))]
                {
                    let rim = self.w.line(from, to_v)?;
                    let plane = self.tangent_plane(b, tangent)?;
                    let uses = vec![
                        end_seam,
                        (rim.0, rim.1.reversed()),
                        (side_seam.0, side_seam.1.reversed()),
                    ];
                    let f = self.face(Surface::Plane(plane), uses)?;
                    corners.push((source, f));
                    upper.push(rim);
                }
            }
            if let Some(&(_, [p, q, o], b, [t, to], one)) = ones.iter().find(|c| c.0 == k) {
                let (Some(sa), Some(sc)) = (seams.get(k), seams_out.get(k)) else {
                    return Err(defect());
                };
                let (surface, rim) = if one == Fill::Round {
                    // the gap after this segment under the round rule: the cone with its
                    // apex at the joint through the arc about it between the moved ends,
                    // which holds both walls' end rulings and is tangent to both walls
                    // along them (the pin's arc about the corner ruled to the corner)
                    let (vq, vo) = (q - p, o - p);
                    let sense = if vq.x * vo.y - vq.y * vo.x > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    let piece = PlanPiece {
                        source: at(k),
                        base: None,
                        carrier: PieceCarrier::Circle {
                            centre: p,
                            radius: 0.0,
                            sense,
                        },
                        end: None,
                    };
                    let arc = Segment::arc(p, q, o, sense);
                    let rim = self.rim(&arc, h, [t, to], at(k))?;
                    (self.wall(&piece)?.surface(), rim)
                } else {
                    // the gap after this segment, within the zone: one plane through the
                    // joint and the two moved ends, holding both walls' end rulings
                    let plane = self.chord_plane(b, [t, to], s.derivative_at(1.0))?;
                    (Surface::Plane(plane), self.w.line(t, to)?)
                };
                let mut uses = vec![*sc, (rim.0, rim.1.reversed()), (sa.0, sa.1.reversed())];
                if one == Fill::Round {
                    // the cone's apex: a vertex with a collapsed edge
                    uses.insert(0, (self.w.collapsed(b)?, Sense::Forward));
                }
                let f = self.face(surface, uses)?;
                corners.push((at(k), f));
                upper.push(rim);
            }
        }
        Ok((faces, bottom, upper, corners))
    }

    /// The plane through the base vertex `b` and the two moved ends `t, to` at the top of a
    /// gap within the zone (PF19-a2): it holds the two walls' end rulings, `b` to `t` and `b`
    /// to `to`, both exact on it. Its front faces out as the wall's tangent plane's does
    /// ([`Self::tangent_plane`], `tangent` the segment's tangent at the joint).
    fn chord_plane(
        &self,
        b: VertexId,
        [t, to]: [VertexId; 2],
        tangent: Vec2,
    ) -> Result<Plane, TaperError> {
        let o = self.w.point(b)?;
        let (ra, rc) = (self.w.point(t)? - o, self.w.point(to)? - o);
        let out = self.tangent_plane(b, tangent)?.frame().z().as_vec();
        let n = ra.cross(rc);
        let normal = if n.dot(out) < 0.0 { -n } else { n };
        let frame = Frame::new(o, normal, rc - ra).ok_or(Defect::PlaneFrame)?;
        Ok(Plane::new(frame))
    }

    /// The plane through the base vertex `b` that a drafted wall whose segment runs along
    /// `tangent` there is tangent to: it holds the segment's tangent and the wall's ruling,
    /// its front facing out as a line's wall does ([`Self::wall`]).
    fn tangent_plane(&self, b: VertexId, tangent: Vec2) -> Result<Plane, TaperError> {
        let n = left(tangent).ok_or_else(defect)?;
        let pl = &self.place;
        let normal: Vec3 = pl.dir(-n.x, -n.y) + pl.up() * self.slope;
        let frame =
            Frame::new(self.w.point(b)?, normal, pl.dir(n.y, -n.x)).ok_or(Defect::PlaneFrame)?;
        Ok(Plane::new(frame))
    }

    /// A drafted wall's face between the joints' base vertices `b0, b1`, top vertices
    /// `t0, t1` and seams (the uses from base to top) at the segment's start and end; returns
    /// it and its rim uses at the start and the top, along the loop. Where a closing corner
    /// cuts its moved curve (`rule`, the range of its net's top row), the face is instead the
    /// surface ruled from the net's bottom row to that part of its top row, the two made
    /// compatible over the bottom row's parameter (the pin's `ruled_surface_from_offset`, its
    /// offset reparameterised onto its generator): its seams are its straight end rulings.
    fn draft_face(
        &mut self,
        wall: &Wall,
        rule: Option<Extent1d>,
        [b0, b1, t0, t1]: [VertexId; 4],
        [s0, s1]: [Use; 2],
        [c0, c1]: [Option<&Section>; 2],
    ) -> Result<(FaceId, Use, Use), TaperError> {
        let h = self.h_top;
        let along = wall.along();
        let (u0, u1) = (along.min(), along.max());
        let (bottom_row, top_row) = wall.rows()?;
        // a wall trimmed by its neighbours is its drafted self: only its top rim is cut
        let (rule, over) = if c0.is_some() || c1.is_some() {
            (None, rule.unwrap_or(along))
        } else {
            (rule, along)
        };
        // an arc's rows are always ruled (made only at a closing corner)
        let rule = match wall {
            Wall::Rows { .. } => Some(rule.unwrap_or(along)),
            Wall::Drafted(_) => rule,
        };
        let (face_surface, bottom_curve, top_curve) = match (wall, rule) {
            (Wall::Drafted(surface), None) => (
                Surface::Procedural(Arc::new(surface.clone())),
                bottom_row,
                top_row,
            ),
            (_, Some(r)) => {
                let cut = top_row.trimmed(r).map_err(CurveError::Nurbs)?;
                let (ruled, lo, hi) = ruled_rows(&bottom_row, &cut, h)?;
                (Surface::Nurbs(Arc::new(ruled)), lo, hi)
            }
            (Wall::Rows { .. }, None) => return Err(defect()),
        };
        // the rows' weights at each end: where a rational row is cut they differ, and the
        // ruled surface's rulings there run nonlinearly in `v` ([`on_ruling`])
        let end_weight = |c: &NurbsCurve<3>, last: bool| {
            c.weights()
                .and_then(|w| if last { w.last() } else { w.first() })
                .copied()
                .unwrap_or(1.0)
        };
        let ends = |last: bool| {
            [
                end_weight(&bottom_curve, last),
                end_weight(&top_curve, last),
            ]
        };
        let (w0, w1) = (ends(false), ends(true));
        let (bottom_curve, top_curve) = (
            Curve::Nurbs(Arc::new(bottom_curve)),
            Curve::Nurbs(Arc::new(top_curve)),
        );
        // `u` runs along the loop when the span ascends, against it when it descends.
        let ascending = self.place.g > 0.0;
        let ([bu0, bu1], [tu0, tu1], [left_seam, right_seam], [left_cut, right_cut]) = if ascending
        {
            ([b0, b1], [t0, t1], [s0, s1], [c0, c1])
        } else {
            ([b1, b0], [t1, t0], [s1, s0], [c1, c0])
        };
        let lo = self.w.edge(bottom_curve, along, [bu0, bu1])?;
        let hi = self.w.edge(top_curve, over, [tu0, tu1])?;
        let unit = Extent1d::new(0.0, 1.0).ok_or(Defect::Interval)?;
        // A seam's line runs from its lower vertex id to its higher: up when the use from
        // base to top is forward.
        let seam =
            |(e, up): (EdgeId, Sense), u: f64, sense: Sense, w: [f64; 2], cut: Option<&Section>| {
                if let Some(section) = cut {
                    Ok(section.on_wall(e, sense))
                } else if w[0] != w[1] {
                    on_ruling(e, sense, u, h, up == Sense::Forward, w)
                } else if up == Sense::Forward {
                    on_line(e, sense, Point2::new(u, 0.0), Vec2::new(0.0, h), unit)
                } else {
                    on_line(e, sense, Point2::new(u, h), Vec2::new(0.0, -h), unit)
                }
            };
        // A drafted wall's rims are its net's rows, which stand off its definition by up to
        // the net's bound (4.4e-6 mm at the top of four cubics drafted 5 degrees over 10,
        // PF2371), so its rim uses carry that bound (01 §2.1: `None` on a use is exact).
        // A ruled wall's rows are its own surface's, exact.
        let rim = match (wall, rule) {
            (Wall::Drafted(surface), None) => {
                Some(Arc::new(surface.row_record().ok_or(
                    SurfaceError::Procedural(ProceduralError::NotFinite),
                )?))
            }
            _ => None,
        };
        let mut uses = vec![
            on_line(
                lo,
                Sense::Forward,
                Point2::new(0.0, 0.0),
                Vec2::new(1.0, 0.0),
                along,
            )?,
            seam(right_seam, u1, right_seam.1, w1, right_cut)?,
            on_line(
                hi,
                Sense::Reversed,
                Point2::new(0.0, h),
                Vec2::new(1.0, 0.0),
                over,
            )?,
            seam(left_seam, u0, left_seam.1.reversed(), w0, left_cut)?,
        ];
        for k in [0, 2] {
            if let Some(u) = uses.get_mut(k) {
                u.bound.clone_from(&rim);
            }
        }
        let f = self
            .w
            .face_records(face_surface, vec![LoopRecord::new(uses)])?;
        if rule.is_some() {
            // The ruled wall departs from the drafted one (up to 1.43e-4 mm on the
            // closed-form test): owed until bounded within the zone (PF1473).
            self.owed.push((Owed::RuledCorner, f));
        }
        let along_loop = if ascending {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        Ok((f, (lo, along_loop), (hi, along_loop)))
    }
}

/// A straight seam's use on a ruled face whose rows' weights at its `u` are `[w_lo, w_hi]`
/// (unequal where a rational row is cut, PF1722): the ruling there is
/// `((1 - v') w_lo P_lo + v' w_hi P_hi) / ((1 - v') w_lo + v' w_hi)`, `v' = v / h`, so the
/// seam's line parameter `tau` (from its lower vertex, `up`: from the bottom) sits at
/// `v' = tau w_lo / (tau w_lo + (1 - tau) w_hi)`: the degree-1 rational pcurve from its
/// first end to its second, each control weighted by the other end's row weight (exact).
fn on_ruling(
    e: EdgeId,
    sense: Sense,
    u: f64,
    h: f64,
    up: bool,
    [w_lo, w_hi]: [f64; 2],
) -> Result<EdgeUse, TaperError> {
    let (a, b, wa, wb) = if up {
        (0.0, h, w_lo, w_hi)
    } else {
        (h, 0.0, w_hi, w_lo)
    };
    let nurbs = |e| TaperError::from(CurveError::Nurbs(e));
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(nurbs)?;
    let c = NurbsCurve::new(kv, vec![[u, a], [u, b]], Some(vec![wb, wa])).map_err(nurbs)?;
    Ok(EdgeUse::new(
        e,
        sense,
        UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(c)),
            interval: Extent1d::new(0.0, 1.0).ok_or(Defect::Interval)?,
        },
    ))
}

/// The knots and weights of [`ConicPieces`] as one rational quadratic over `[0, n]`, a
/// knot of multiplicity 2 at each joint.
fn conic_knots(c: &ConicPieces) -> (Vec<f64>, Vec<f64>) {
    let n = c.pieces();
    let mut knots = vec![0.0; 3];
    let mut weights = vec![1.0];
    for i in 0..n {
        weights.extend([c.weight, 1.0]);
        #[allow(clippy::cast_precision_loss, reason = "at most 4 pieces")]
        let k = (i + 1) as f64;
        knots.extend(if i + 1 == n {
            [k; 3].to_vec()
        } else {
            vec![k, k]
        });
    }
    (knots, weights)
}

/// The surface ruled from `bottom` to `top` (the rows of a drafted wall's net at the start
/// and at height `h`, `top` cut at a closing corner), linear in `v` over `[0, h]`, the rows
/// made compatible over `bottom`'s parameter ([`CompatibleCurves::from_curves`]: `top`'s
/// parameter mapped affinely onto it, both elevated and refined exactly); returns it and its
/// rows as made compatible, its edges.
fn ruled_rows(
    bottom: &NurbsCurve<3>,
    top: &NurbsCurve<3>,
    h: f64,
) -> Result<(NurbsSurface<3>, NurbsCurve<3>, NurbsCurve<3>), TaperError> {
    let nurbs = |e| TaperError::from(CurveError::Nurbs(e));
    let both = CompatibleCurves::from_curves(&[bottom.clone(), top.clone()]).map_err(nurbs)?;
    let (Some(lo), Some(hi)) = (both.curve(0), both.curve(1)) else {
        return Err(defect());
    };
    let mut points = Vec::with_capacity(2 * lo.points().len());
    for (p, q) in lo.points().iter().zip(hi.points()) {
        points.push(*p);
        points.push(*q);
    }
    let rows = lo.points().len();
    let net = Net::new(rows, 2, points).map_err(SurfaceError::Nurbs)?;
    let weights = match (lo.weights(), hi.weights()) {
        (Some(wa), Some(wb)) => {
            let w: Vec<f64> = wa.iter().zip(wb).flat_map(|(a, b)| [*a, *b]).collect();
            Some(Net::new(rows, 2, w).map_err(SurfaceError::Nurbs)?)
        }
        _ => None,
    };
    let v = KnotVector::new(1, vec![0.0, 0.0, h, h]).map_err(nurbs)?;
    let surface = NurbsSurface::new(lo.knot_vector().clone(), v, net, weights)
        .map_err(SurfaceError::Nurbs)?;
    Ok((surface, lo, hi))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]
mod tests {
    use core::f64::consts::PI;

    use super::*;

    /// The zone of the default resolution.
    const ZONE: f64 = 1e-5;

    fn arc(semi: [f64; 2], from: f64, to: f64) -> Segment {
        let [a, b] = semi;
        let at = |t: f64| Point2::new(a * fmath::cos(t), b * fmath::sin(t));
        let ends = [at(from), at(to)];
        Segment::ellipse(
            Point2::ORIGIN,
            Vec2::new(a, 0.0),
            b / a,
            ends,
            Sense::Forward,
        )
    }

    /// Two lines that turn by `2^-21` at a joint 1e6 from the origin (PF8650): the moved lines meet
    /// `d tan(turn / 2)` before the joint, and the stored point is there to its own rounding. It
    /// was 7e-5 off, seven zones. A square corner and one that nearly turns back beside it.
    #[test]
    fn two_lines_meet_where_they_do_far_from_the_origin() {
        let p = Point2::new(999_999.999_93, 1_000_000.0);
        let k = fmath::exp2(-21.0);
        // the half turn's tangent, by the turn: slight, square, and back but for 1e-3
        for (out, half) in [
            (Vec2::new(1.0, k), 0.5 * k),
            (Vec2::new(0.0, 1.0), 1.0),
            (
                Vec2::new(-fmath::cos(1e-3), fmath::sin(1e-3)),
                1.0 / fmath::tan(5e-4),
            ),
        ] {
            for d in [1.0, -1.0] {
                let q = meet(p, Vec2::new(1.0, 0.0), out, d).unwrap();
                let off = q - (p + Vec2::new(-d * half, d));
                assert!(off.length() < 1e-9, "{out:?} {d}: {off:?}");
            }
        }
    }

    /// The point of the wall's ruling at the parameter `t`, `v` out along the left normal.
    fn on_wall([a, b]: [f64; 2], sense: Sense, t: f64, v: f64) -> Point2 {
        let g = sense.sign();
        let (sn, cs) = (g * fmath::sin(t), fmath::cos(t));
        let d = left(Vec2::new(-g * a * sn, g * b * cs)).unwrap();
        Point2::new(a * cs + v * d.x, b * sn + v * d.y)
    }

    /// Row PF8349: neighbouring walls meet at their joint, at the foot and at the top, whichever
    /// way they run. On the great ellipse a cut 8e-13 of a radian off an axis stands 1.3e-5 mm
    /// from it, more than the zone: such an end stays, and the arc's other end, at 1.2, with it.
    #[test]
    fn walls_of_a_cut_ellipse_end_where_the_next_begins() {
        let great = [f64::from(1 << 25), f64::from(1 << 24)];
        for (semi, cuts) in [
            (great, [8e-13, 1.2, 4.0]),
            (great, [1.2, PI + 8e-13, 4.0]),
            ([4.0, 2.0], [8e-13, 1.2, 4.0]),
            ([4.0, 2.0], [0.3, FRAC_PI_2 - 8e-13, 4.0]),
        ] {
            for v in [0.0, 0.7] {
                let limit = END_SHIFT * ZONE;
                for turned in [false, true] {
                    let ends = [0, 1, 2].map(|k: usize| {
                        let s = arc(semi, cuts[k], cuts[(k + 1) % 3]);
                        let s = if turned { s.reversed() } else { s };
                        let run = ellipse_ends(&s, v, limit).unwrap();
                        let (sense, [t0, t1]) = (run.sense, run.ends);
                        assert!(t0 < t1 && t1 < t0 + TAU);
                        // the normal's side turns with the arc
                        let v = if turned { -v } else { v };
                        let at = [t0, t1].map(|t| on_wall(semi, sense, t, v));
                        if turned { [at[1], at[0]] } else { at }
                    });
                    for k in 0..3 {
                        let miss = ends[k][1].distance(ends[(k + 1) % 3][0]);
                        // the limit, and the rounding of coordinates of 3e7
                        assert!(
                            miss <= 0.01 * ZONE,
                            "{semi:?} {cuts:?} {v} {turned} {k}: {miss}"
                        );
                        // the sketch's own joint, on the normal there
                        let own = on_wall(semi, Sense::Forward, cuts[(k + 1) % 3], v);
                        let off = ends[k][1].distance(own);
                        assert!(
                            off <= 0.01 * ZONE,
                            "{semi:?} {cuts:?} {v} {turned} {k}: {off}"
                        );
                    }
                }
            }
        }
    }

    /// An end a rounding off an axis stands on it; an arc that lacks 1e-12 of a turn is not
    /// closed, nor one of 1e-12 emptied; an arc back to its start is a whole turn exactly.
    #[test]
    fn an_arc_is_whole_only_where_it_ends_in_its_start() {
        let semi = [4.0, 2.0];
        let ends = |s: &Segment| ellipse_ends(s, 0.7, END_SHIFT * ZONE).unwrap().ends;
        assert_eq!(ends(&arc(semi, 1e-15, FRAC_PI_2)), [0.0, FRAC_PI_2]);
        for s in [
            arc(semi, 5e-13, -5e-13),
            arc(semi, 5e-13, -5e-13).reversed(),
        ] {
            let [t0, t1] = ends(&s);
            assert!((TAU - (t1 - t0) - 1e-12).abs() <= 1e-14, "{t0} {t1}");
        }
        let [t0, t1] = ends(&arc(semi, -5e-13, 5e-13));
        assert!((t1 - t0 - 1e-12).abs() <= 1e-14, "{t0} {t1}");
        for from in [0.0, 0.3] {
            let [t0, t1] = ends(&arc(semi, from, from));
            assert_eq!(t1, t0 + TAU);
        }
    }
}
