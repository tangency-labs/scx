// Written for solidcorex. Apache-2.0.
//! The tapered extrusion of a region of lines and arcs (research 78 §5.6, task TA2).
//!
//! The region is in the frame's `x, y` plane at the span's start; a point `(x, y)` of it
//! at height `h` above the start is `origin + x X + y Y + (start + g h) Z`, `g` the span's
//! direction along `Z`. At height `h` every segment has moved to its left by
//! `d = h tan θ` (TA1): a line's wall is the plane through its moving line, its front
//! leaning out by `θ`; an arc's is the cone about the vertical through its centre whose
//! radius at `h` is the arc's moved radius, convex (`Forward`) for a counter-clockwise arc
//! and concave for a clockwise one. A corner rule's inserted pieces are walls too: a
//! tangent line's plane, a round corner's cone with its apex at the corner.
//!
//! Each joint of the moved loops runs up a seam from its corner. Where the joint moves on
//! a line (two lines, or two tangent pieces) the seam is that line; where a line meets a
//! circle, or two circles meet, the seam is the plane section of a cone, from the SSI's
//! analytic sections: the line's wall plane, or for two circles their radical plane
//! (`|x - c1|^2 - rho1^2 = |x - c2|^2 - rho2^2`, linear in `x` and `h` since both radii are
//! linear in `h` with slopes of one magnitude). Its pcurves on the cone are `OnChart`,
//! written by `exact_loops`.
//!
//! The top is the section at the span's end, or, where the first event (TA1) closes the
//! section to a point or a segment at or below the end, that closing: the joints merge at
//! the apex or along the ridge, a wall whose top shrank ends at a vertex (at a cone's apex
//! with a collapsed edge), and there is no end cap.
//!
//! Where walls meet below the end and the section goes on (a neck closing, a notch's tip
//! reaching the far side, a wall's length or an arc's radius reaching 0), the build goes
//! on in stages: the section just above the event ([`Offset::past`]) is the next stage's
//! profile, and each of its regions is drafted on from there. The whole route is planned
//! from the event heights before anything is written. A stage's top rims and the next
//! stage's bottom rims are the same edges, cut at every vertex of the event; the bands of
//! one wall across the stages (pieces the event joined included) are one face on the
//! wall's surface at the start, the rims between them gone, so coplanar walls join with
//! no edge. Two walls whose tops ran along each other share that edge, a ridge.

use core::f64::consts::TAU;
use scx_base::union_find;
use scx_brep::op::{Cx, Mm, Warning, WarningKind};
use scx_num::budget::{Budget, Stopped};
use scx_num::cert::Owed;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_brep::{Brep, EdgeId, Entity, FaceId, Fin, VertexId, pinched};
use scx_curve::{Circle, Curve, Parabola};
use scx_make::{Defect, Made, Span};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::key_bits;
use scx_num::math::EFF_ZERO;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{
    Corner, Draft, EventKind, Joint, LoopId, Offset, PastError, PieceCarrier, PlanPiece, PlanRef,
    PlanRing, Region, RegionBooleanError, Segment, SegmentRef, offset_charged,
};
use scx_ssi::analytic::{Intersection, section_by_plane};
use scx_surface::{Closed, Cone, Cylinder, Plane, Surface};

use crate::error::{TaperDefect, TaperError, TaperRefusal, TaperUnsupported};
use crate::writer::Writer;

mod ended;
mod general;
mod tips;

use tips::Tips;

/// The taper: the walls' angle from the frame's z axis, radians, positive leaning inward
/// (the region narrows toward the span's end) and negative outward, as the pin signs it;
/// and the rule that fills a corner the moved segments open.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Taper {
    /// The angle, radians: `|angle| < π/2`.
    pub angle: f64,
    /// The corner rule.
    pub corner: Corner,
}

impl Taper {
    /// `angle` radians with `corner`.
    #[must_use]
    pub const fn new(angle: f64, corner: Corner) -> Self {
        Self { angle, corner }
    }
}

/// The faces of a tapered extrusion, by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TaperFaces {
    /// The cap at the span's start, the region itself.
    pub start: FaceId,
    /// The caps at the span's end: one per region of the section there (several where
    /// an event below split the section), none when the walls close to an apex or a ridge
    /// at or below it.
    pub ends: Vec<FaceId>,
    /// The walls of each segment, `[loop][segment]`: loop 0 is the outer loop and loop
    /// `1 + k` hole `k`, each segment at its index as given to [`Region::new`]. One wall, but
    /// for a segment the region holds as several pieces ([`scx_planar::SourceMap`], an ellipse
    /// arc split to end at its joint): a sloped wall a piece, first to last as given.
    pub walls: Vec<Vec<Vec<FaceId>>>,
    /// Each wall a corner rule inserted, with the segment whose end it continues (or, for
    /// the tangent piece at an arc's start, the segment it starts); for a corner that
    /// opens above an event, the segment of the region below whose wall it continues.
    pub corners: Vec<(SegmentRef, FaceId)>,
    /// Each place where the extrusion, or an opening through it, ends short of the span's
    /// end because its walls meet ([`WarningKind::EndedShort`](scx_brep::op::WarningKind),
    /// row `PF7500`), or the one where they meet just at it and leave it no face
    /// ([`WarningKind::FaceUsedUp`](scx_brep::op::WarningKind)); and each vertex at which the body touches
    /// itself alone ([`WarningKind::Pinched`]), where loops of the region, or of the section on
    /// its way, touch. Empty where there is neither.
    pub warnings: Vec<Warning>,
}

/// The places it ends short or touches itself ([`scx_make::Record`]).
impl scx_make::Record for TaperFaces {
    fn warnings(&self) -> &[Warning] {
        &self.warnings
    }
}

/// How near to one the cosine between a drafted extrusion's direction and its profile's
/// normal must be ([`span_along`]): the pin's capi constant (`smlib_extrude`'s draft branch,
/// `along.abs() < 1.0 - 1e-9` refused).
pub const SQUARE_COS: f64 = 1.0 - 1e-9;

/// The span of a drafted extrusion `distance` long from the profile's plane, `frame`'s `x, y`
/// plane, in `direction`: `0` to `distance` along `frame`'s z axis where the direction goes
/// that way, `0` to `-distance` where it goes the other. The direction only picks the side;
/// it must be square to the plane (the pin's capi rule for a drafted `smlib_extrude`, whose
/// kernel extrusion runs along the profile's normal).
///
/// # Errors
///
/// [`TaperRefusal::Oblique`] for a direction whose cosine with the normal is below
/// [`SQUARE_COS`] in size, or that has no length or a coordinate not finite. The distance is
/// checked by [`extrude`] ([`TaperRefusal::Span`]).
pub fn span_along(frame: &Frame, direction: Vec3, distance: Length) -> Result<Span, TaperError> {
    let cos = direction
        .length_and_unit()
        .filter(|_| direction.is_finite())
        .map_or(f64::NAN, |(_, d)| d.as_vec().dot(frame.z().as_vec()));
    if cos.is_nan() || cos.abs() < SQUARE_COS {
        return Err(TaperError::Refused(TaperRefusal::Oblique { cos }));
    }
    let end = if cos > 0.0 {
        distance.mm()
    } else {
        -distance.mm()
    };
    Ok(Span::new(Length::ZERO, Length::from_mm(end)))
}

/// Extrudes `region`, placed in `frame`'s `x, y` plane at `span.start`, along `frame`'s z
/// axis to `span.end`, every wall leaning by `taper.angle`. At angle 0 exactly it is the
/// straight extrusion ([`scx_make::extrude`]), as the pin routes an undrafted profile.
///
/// # Errors
///
/// - At angle 0, [`TaperError::Straight`] with the straight extrusion's cause.
/// - Refused: [`TaperRefusal::AngleOutOfRange`] unless `|angle| < π/2`;
///   [`TaperRefusal::Resolution`] for a region built at another resolution than `doc`'s;
///   [`TaperRefusal::Span`] for heights not finite or not more than the resolution apart;
///   [`TaperRefusal::Folds`] where an ellipse arc's or a cubic's drafted wall folds below
///   the end; [`TaperRefusal::Rim`] where one ends so close to its fold that its rim is not
///   established to turn gently enough for an edge.
/// - Unsupported: [`TaperUnsupported::CornerParts`] where a corner [`Corner::Extend`]
///   continues parts below the end, or corners out of one point are neither one at the end
///   nor a resolution apart; [`TaperUnsupported::Past`] where walls meet and the
///   section at the event makes no regions (a meet the arrangement cannot settle);
///   [`TaperUnsupported::GeneralCurve`] for a segment the build cannot place;
///   [`TaperUnsupported::Seam`] where the SSI has no closed form for a seam, or, in a region
///   with ellipse arcs or cubics, at a joint neither smooth nor two lines;
///   [`TaperUnsupported::Undecided`] where such a region's walls are not proved apart.
/// - A [`TaperDefect`] when the body does not finish, or [`TaperError::Full`].
pub fn extrude(
    region: &Region,
    frame: &Frame,
    span: Span,
    taper: Taper,
    cx: &mut Cx<'_>,
) -> Result<Made<TaperFaces>, TaperError> {
    extrude_joined(region, &[], frame, span, taper, cx)
}

/// [`extrude`] with the region's segments known by the sides they were drawn as: `joins` as
/// [`scx_make::extrude_joined`] reads them (`joins[l][i]` where segment `i` of loop `l`, as
/// given, goes on segment `i - 1`; a missing entry `false`). Each joined run of lines that
/// carry on one another straight is drafted as the one line it is, one sloped wall
/// ([`scx_make::straight_runs`]), as the pin's taper merges them (`kernel-solidcore`
/// `smlib_tapered`, #1788); every other joint keeps its walls apart, as the pin's taper does.
/// [`TaperFaces::walls`] gives each segment its run's wall, and a corner at a run's end names
/// the run's last segment along the loop. At angle 0 it is [`scx_make::extrude_joined`].
///
/// # Errors
///
/// As [`extrude`]; and [`TaperRefusal::Runs`] where the merged profile is not a region.
pub fn extrude_joined(
    region: &Region,
    joins: &[Vec<bool>],
    frame: &Frame,
    span: Span,
    taper: Taper,
    cx: &mut Cx<'_>,
) -> Result<Made<TaperFaces>, TaperError> {
    if taper.angle == 0.0 || !joins.iter().flatten().any(|&j| j) {
        return drafted(region, joins, frame, span, taper, cx);
    }
    // By the region's pieces, which the merged region is rebuilt from; put back below.
    let piece = |at: SegmentRef| {
        let segment = region
            .in_loop(at.in_loop)
            .and_then(|l| l.sources().given_of_built(at.segment));
        segment.map(|segment| SegmentRef { segment, ..at })
    };
    let runs = scx_make::straight_runs(region, &scx_make::joins_of_region(region, joins)).map_err(
        |why| {
            let why = why.renamed(|at| piece(at).unwrap_or(at));
            TaperError::Refused(TaperRefusal::Runs { why })
        },
    )?;
    // the segment given whose end, or whose start, is that of the merged region's own
    let last = |at: SegmentRef| {
        let segment = runs.last_given(loop_index(at.in_loop), at.segment)?;
        piece(SegmentRef { segment, ..at })
    };
    let first = |at: SegmentRef| {
        let segment = runs.first_given(loop_index(at.in_loop), at.segment)?;
        piece(SegmentRef { segment, ..at })
    };
    let Made { body, faces } = drafted(&runs.region, &[], frame, span, taper, cx)
        .map_err(|e| e.renamed(|at| last(at).unwrap_or(at), |at| first(at).unwrap_or(at)))?;
    let walls = core::iter::once(region.outer())
        .chain(region.holes())
        .enumerate()
        .map(|(l, lp)| {
            let built = (0..lp.segments().len())
                .map(|i| {
                    runs.merged(l, i)
                        .and_then(|m| faces.walls.get(l).and_then(|w| w.get(m)))
                        .cloned()
                        .ok_or(TaperError::Defect(TaperDefect::Plan))
                })
                .collect::<Result<Vec<_>, _>>()?;
            let given = lp.sources().by_given(built).into_iter();
            Ok(given.map(|of| of.concat()).collect::<Vec<_>>())
        })
        .collect::<Result<Vec<_>, TaperError>>()?;
    let corners = faces
        .corners
        .iter()
        .map(|&(at, f)| {
            let at = last(at).ok_or(TaperError::Defect(TaperDefect::Plan))?;
            Ok((at, f))
        })
        .collect::<Result<Vec<_>, TaperError>>()?;
    Ok(Made {
        body,
        faces: TaperFaces {
            walls,
            corners,
            ..faces
        },
    })
}

/// [`extrude_joined`] once its straight runs are merged: `joins` reach only the straight
/// extrusion at angle 0.
fn drafted(
    region: &Region,
    joins: &[Vec<bool>],
    frame: &Frame,
    span: Span,
    taper: Taper,
    cx: &mut Cx<'_>,
) -> Result<Made<TaperFaces>, TaperError> {
    let doc = cx.doc;
    cx.stop.check()?;
    if region.resolution() != doc.resolution() {
        return Err(TaperError::Refused(TaperRefusal::Resolution {
            region: region.resolution(),
            document: doc.resolution(),
        }));
    }
    let floor = doc.resolution().zone();
    let (start, end) = (span.start.mm(), span.end.mm());
    let apart = (end - start).abs();
    if !(start.is_finite() && end.is_finite() && apart.is_finite() && apart > floor.mm()) {
        return Err(TaperError::Refused(TaperRefusal::Span {
            start,
            end,
            floor,
        }));
    }
    if taper.angle == 0.0 {
        return straight(region, joins, frame, span, cx);
    }
    let draft = Draft::new(taper.angle)
        .map_err(|_| TaperError::Refused(TaperRefusal::AngleOutOfRange { angle: taper.angle }))?;
    // A drafted profile reads a cubic within the zone of its chord as that line, as the pin's
    // taper does (`prism::read`, #23378, #23598).
    let read = region.lines_within(floor.mm());
    // Arcs within the resolution of one circle are drafted as arcs of it: one cone in pieces.
    let mut budget = cx.budget();
    let read = read.arcs_within(floor.mm(), &mut budget, cx.stop);
    let read = match read {
        Ok(read) => read,
        Err(RegionBooleanError::Stopped) => return Err(Stopped.into()),
        Err(why) => {
            cx.scratch.note_charged(budget.used());
            return Err(TaperError::Unsupported(TaperUnsupported::Past {
                at: Length::ZERO,
                point: frame.origin(),
                why: PastError::Arrangement(why),
            }));
        }
    };
    let region = &read;
    // PF10945: its walls in the planes of both ends, as the straight extrusion asks
    scx_make::stands_at(core::slice::from_ref(region), frame, [start, end], cx)
        .map_err(TaperError::Straight)?;
    let place = Place::of(frame, start, if end > start { 1.0 } else { -1.0 });
    let tol = floor.mm();
    if core::iter::once(region.outer())
        .chain(region.holes())
        .any(|l| l.segments().iter().any(Segment::is_general))
    {
        cx.scratch.note_charged(budget.used());
        let mark = cx.scratch.owed_mark();
        let mut b = Build::new(doc, place, draft.slope(), apart, tol)?;
        let faces =
            general::solid(&mut b, region, taper.corner, cx).map_err(|e| e.naming_given(region))?;
        for &(owed, f) in &b.owed {
            cx.scratch.owe(owed, Some(f.into()));
        }
        let mut body = b.w.finish()?;
        // A body with edges records every note; only an edgeless one returns warnings.
        let _ = scx_brep::op::record_owed(&mut body, cx.scratch, mark);
        return Ok(Made { body, faces });
    }
    let stages = plan(
        region,
        draft,
        taper.corner,
        apart,
        tol,
        &place,
        &mut budget,
        cx,
    );
    // No report carries it: a caller on one budget reads it from the scratch.
    cx.scratch.note_charged(budget.used());
    let stages = stages?;
    let mut b = Build::new(doc, place, draft.slope(), apart, tol)?;
    let mut faces = b.staged(frame, start, &stages)?;
    let body = b.w.finish()?;
    if stages.iter().any(|s| !s.region.pinches().is_empty()) {
        faces.warnings.extend(touches(&body));
        faces.warnings.sort();
    }
    Ok(Made { body, faces })
}

/// Each vertex at which `body` touches itself alone, as Booleans say it
/// ([`WarningKind::Pinched`]): two holes drawn touching that open into each other part the
/// start face's material there.
pub(crate) fn touches(body: &Brep) -> impl Iterator<Item = Warning> + '_ {
    pinched(body).into_iter().filter_map(|t| {
        let p = body.vertex(t.vertex)?.point();
        Some(Warning {
            entity: Entity::Vertex(t.vertex),
            kind: WarningKind::Pinched {
                at: [p.x, p.y, p.z].map(Mm::new),
            },
        })
    })
}

/// [`extrude`] at angle 0: the straight extrusion, [`scx_make::extrude_joined`] of the region as
/// given with its joins, as the pin's `extrude` routes an undrafted profile (`solidcore-sweep`
/// `sweep::extrude::extrude`: no draft, `create_linear_sweep`; the ops edge's `draft != 0.0`).
/// No corner rule applies and no cubic is read as its chord (that read is the drafted
/// profile's). The one end cap is [`TaperFaces::ends`]' only face; there are no corners.
fn straight(
    region: &Region,
    joins: &[Vec<bool>],
    frame: &Frame,
    span: Span,
    cx: &mut Cx<'_>,
) -> Result<Made<TaperFaces>, TaperError> {
    let made =
        scx_make::extrude_joined(region, joins, frame, span, cx).map_err(TaperError::Straight)?;
    let f = made.faces;
    Ok(Made {
        body: made.body,
        faces: TaperFaces {
            start: f.start,
            ends: vec![f.end],
            walls: one_each(f.walls),
            corners: Vec::new(),
            warnings: Vec::new(),
        },
    })
}

/// Each segment's one wall as its list of them.
fn one_each(walls: Vec<Vec<FaceId>>) -> Vec<Vec<Vec<FaceId>>> {
    let each = |l: Vec<FaceId>| l.into_iter().map(|f| vec![f]).collect();
    walls.into_iter().map(each).collect()
}

/// How a stage ends.
#[derive(Debug, Clone, Copy)]
enum Top {
    /// At the span's end, with a cap.
    Cap,
    /// At a closing at or below the end.
    Close(Closing),
    /// At an event where walls meet; the stages above go on from the section there.
    Event,
}

/// One stage of the route: a region drafted from `h0` (above the span's start) to
/// `h0 + h_top`.
struct Stage {
    region: Region,
    /// The offset and its plan; `None` for a stage at the span's end itself (an event
    /// within the resolution of the end), only a cap.
    off: Option<(Offset, Vec<PlanRing>)>,
    /// The joints of each ring of the plan at `h_top`.
    joints: Vec<Vec<Point2>>,
    /// Those of them that are one corner there, below a cap or an event.
    tips: Tips,
    h0: f64,
    h_top: f64,
    top: Top,
    /// The stage below and, for each loop and segment of `region`, its moved pieces there.
    parent: Option<(usize, Vec<Vec<Vec<PlanRef>>>)>,
    children: Vec<usize>,
}

/// The route, decided from the event heights before anything is written: the region's
/// stage, and above each event where walls meet a stage for each region of the section
/// there, in the order they are reached.
#[allow(clippy::too_many_arguments)]
fn plan(
    region: &Region,
    draft: Draft,
    corner: Corner,
    apart: f64,
    tol: f64,
    place: &Place,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Stage>, TaperError> {
    type Parent = Option<(usize, Vec<Vec<Vec<PlanRef>>>)>;
    let mut stages: Vec<Stage> = Vec::new();
    // each region with its start and the number of events below it
    let mut queue: VecDeque<(Region, f64, usize, Parent)> = VecDeque::new();
    queue.push_back((region.clone(), 0.0, 0, None));
    // Walls that touch at a joint out by nearly the resolution can meet anew just above every
    // event there, without end. A section's events come from its walls' ends and meets, a few to
    // a wall; more than this many one above the other are taken for such a touch.
    let walls: usize = core::iter::once(region.outer())
        .chain(region.holes())
        .map(|l| l.segments().len())
        .sum();
    let most = walls.saturating_mul(8);
    while let Some((r, h0, below, parent)) = queue.pop_front() {
        cx.stop.check()?;
        let me = stages.len();
        if let Some((p, _)) = &parent
            && let Some(ps) = stages.get_mut(*p)
        {
            ps.children.push(me);
        }
        let rest = apart - h0;
        if rest <= tol {
            stages.push(Stage {
                region: r,
                off: None,
                joints: Vec::new(),
                tips: Tips::default(),
                h0,
                h_top: 0.0,
                top: Top::Cap,
                parent,
                children: Vec::new(),
            });
            continue;
        }
        // Only events up to the span (and its resolution) matter: the search stops there.
        let off = offset_charged(&r, draft, corner, rest + tol, budget, cx.stop).map_err(
            |why| match why {
                PastError::Arrangement(RegionBooleanError::Stopped) => TaperError::from(Stopped),
                why => TaperError::Unsupported(TaperUnsupported::Past {
                    at: Length::from_mm(h0),
                    point: place.at(Point2::ORIGIN, h0),
                    why,
                }),
            },
        )?;
        let met = off.first_event().filter(|e| {
            rest >= e.height - tol && !ended::keeps_cap(&off, e, draft.slope() * rest, rest, tol)
        });
        let (h_top, top) = match met {
            Some(e) => match e.kind {
                EventKind::Apex { point } => (e.height, Top::Close(Closing::Apex(point))),
                EventKind::Ridge { from, to } => (e.height, Top::Close(Closing::Ridge(from, to))),
                EventKind::WallsMeet { at, .. } => {
                    let h = h0 + e.height;
                    let past = |why| {
                        TaperError::Unsupported(TaperUnsupported::Past {
                            at: Length::from_mm(h),
                            point: place.at(at, h),
                            why,
                        })
                    };
                    if below >= most {
                        return Err(past(PastError::Arrangement(RegionBooleanError::Undecided)));
                    }
                    let above = off.past(budget, cx.stop).map_err(past);
                    if let Err(TaperError::Unsupported(TaperUnsupported::Past {
                        why: PastError::Arrangement(RegionBooleanError::Stopped),
                        ..
                    })) = above
                    {
                        cx.stop.check()?;
                    }
                    for a in above? {
                        queue.push_back((a.region, h, below + 1, Some((me, a.sources))));
                    }
                    (e.height, Top::Event)
                }
                EventKind::Apart { at, between } => {
                    let between = between.map(|b| origin(&stages, parent.as_ref(), b));
                    return Err(TaperError::Unsupported(TaperUnsupported::CornerParts {
                        at: Length::from_mm(h0 + e.height),
                        point: place.at(at, h0 + e.height),
                        between,
                    }));
                }
                _ => return Err(TaperError::Defect(TaperDefect::Plan)),
            },
            _ => (rest, Top::Cap),
        };
        let pl = off.plan();
        let joints = off
            .joints_at(h_top)
            .map_err(|_| TaperError::Defect(TaperDefect::Plan))?;
        let tips = match top {
            Top::Close(_) => Tips::default(),
            Top::Cap | Top::Event => {
                let at = tips::Top {
                    region: &r,
                    rings: &pl,
                    joints: &joints,
                    slope: draft.slope(),
                    capped: matches!(top, Top::Cap),
                    h: h_top,
                    h0,
                    place,
                    res: r.resolution(),
                };
                Tips::of(&at, budget, cx.stop).map_err(|e| {
                    e.renamed(
                        |a| origin(&stages, parent.as_ref(), a),
                        |a| origin(&stages, parent.as_ref(), a),
                    )
                })?
            }
        };
        stages.push(Stage {
            region: r,
            off: Some((off, pl)),
            joints,
            tips,
            h0,
            h_top,
            top,
            parent,
            children: Vec::new(),
        });
    }
    Ok(stages)
}

/// The loop's index among a region's loops: 0 the outer, `1 + k` hole `k`.
const fn loop_index(l: LoopId) -> usize {
    match l {
        LoopId::Outer => 0,
        LoopId::Hole(i) => i + 1,
    }
}

/// The segment of the original region whose wall a stage's segment `at` continues,
/// following each stage's sources down (the least piece where an event joined several).
fn origin<'a>(
    stages: &'a [Stage],
    mut parent: Option<&'a (usize, Vec<Vec<Vec<PlanRef>>>)>,
    mut at: SegmentRef,
) -> SegmentRef {
    while let Some((p, sources)) = parent {
        let below = sources
            .get(loop_index(at.in_loop))
            .and_then(|l| l.get(at.segment))
            .and_then(|r| r.first());
        let st = stages.get(*p);
        let piece = below.and_then(|r| {
            st.and_then(|s| s.off.as_ref())
                .and_then(|(_, pl)| pl.get(r.ring))
                .and_then(|ring| ring.pieces.get(r.piece))
        });
        let Some(piece) = piece else { return at };
        at = piece.source;
        parent = st.and_then(|s| s.parent.as_ref());
    }
    at
}

/// The segment `k` of loop `li` (0 the outer, `1 + h` hole `h`) of a region.
const fn segment_ref(li: usize, k: usize) -> SegmentRef {
    SegmentRef {
        in_loop: match li.checked_sub(1) {
            None => LoopId::Outer,
            Some(h) => LoopId::Hole(h),
        },
        segment: k,
    }
}

/// A cap's loops from its region's, each segment's rims (`loops[l][k]`): loops that touch are
/// one, along the region's walks ([`Region::walks`]), since a face's loops share no vertex.
fn walked(
    region: &Region,
    loops: &[Vec<Vec<(EdgeId, Sense)>>],
) -> Result<Vec<Vec<(EdgeId, Sense)>>, TaperError> {
    let rims = |at: &SegmentRef| loops.get(loop_index(at.in_loop))?.get(at.segment);
    let along = |walk: Vec<SegmentRef>| walk.iter().map(rims).collect::<Option<Vec<_>>>();
    let walks = region.walks().into_iter().map(along);
    walks
        .map(|w| Some(w?.into_iter().flatten().copied().collect()))
        .collect::<Option<Vec<_>>>()
        .ok_or(TaperError::Defect(TaperDefect::Plan))
}

/// A stage's piece that is a whole circle given ([`Segment::Circle`]), alone in its ring.
fn whole_circle_piece(st: &Stage, at: PlanRef) -> Option<&PlanPiece> {
    let ring = st.off.as_ref()?.1.get(at.ring)?;
    match ring.pieces.as_slice() {
        [p] if at.piece == 0
            && p.end.is_none()
            && matches!(p.base, Some(Segment::Circle { .. })) =>
        {
            Some(p)
        }
        _ => None,
    }
}

/// Each whole circle's seam (PF5996), by stage and segment, decided from the route before
/// anything is written. A whole circle's bands, from the stage it first appears in through
/// each event it passes whole (another wall vanishing) to the one where it first meets the
/// walls round it and parts into arcs, join into one face; its seam must run from rim to rim
/// of that face, so all of them are seamed at the first vertex of that event on the
/// circle from its own seam in its sense, the vertex the arcs above start from. A seam
/// anywhere else would end inside the joined face and leave it a loop round the cone. A
/// circle that reaches another wall in one point is seamed there too (the stage above goes
/// round it from that point and back). A circle drawn touching another loop is seamed at the
/// touch, which is a vertex of both. A
/// circle never parted keeps its own seam, unless its chain ends in a stage at the span's
/// end (only a cap, its circle seamed afresh): then the chain takes the cap's seam, so the
/// last band's top rim is the cap's whole edge. Circles not given here keep their own.
fn whole_seams(stages: &[Stage], slope: f64, tol: f64) -> BTreeMap<(usize, SegmentRef), UnitVec2> {
    let mut out = BTreeMap::new();
    for (si, st) in stages.iter().enumerate() {
        let Some((_, plan)) = &st.off else { continue };
        // the loops that meet another at a pinch
        let touching: BTreeSet<LoopId> = (0..st.region.pinches().len())
            .flat_map(|k| st.region.pinch_rays(k))
            .map(|(s, _)| s.in_loop)
            .collect();
        for ring in 0..plan.len() {
            let Some(root) = whole_circle_piece(st, PlanRef { ring, piece: 0 }) else {
                continue;
            };
            if out.contains_key(&(si, root.source)) {
                continue;
            }
            let (Some(Segment::Circle { seam: own, .. }), PieceCarrier::Circle { sense, .. }) =
                (root.base, root.carrier)
            else {
                continue;
            };
            // drawn touching another loop: the touch is its vertex at every height
            let pinned = touching.contains(&root.source.in_loop);
            // the chain of stages the circle passes whole, up to the first that parts it
            let mut chain = vec![(si, root.source)];
            let mut cur = (si, PlanRef { ring, piece: 0 }, root);
            let mut parted = None;
            let mut capped = None;
            loop {
                let (s, at, piece) = cur;
                let Some(sc) = stages.get(s) else { break };
                if !matches!(sc.top, Top::Event) {
                    break;
                }
                let Ok((c, rho)) = moved_circle(piece, slope * sc.h_top) else {
                    break;
                };
                let on = |q: Point2| (fmath::hypot(q.x - c.x, q.y - c.y) - rho).abs() <= tol;
                let mut ends = Vec::new();
                let mut next = None;
                for &ci in &sc.children {
                    let Some(child) = stages.get(ci) else {
                        continue;
                    };
                    for (li, l) in core::iter::once(child.region.outer())
                        .chain(child.region.holes())
                        .enumerate()
                    {
                        for (k, seg) in l.segments().iter().enumerate() {
                            if matches!(seg, Segment::Circle { .. }) {
                                let from = child
                                    .parent
                                    .as_ref()
                                    .and_then(|(_, src)| src.get(li))
                                    .and_then(|l| l.get(k));
                                if from.is_some_and(|f| f.as_slice() == [at]) {
                                    next = Some((ci, segment_ref(li, k)));
                                }
                            } else if on(seg.start()) {
                                ends.push(seg.start());
                            }
                        }
                    }
                }
                if !ends.is_empty() {
                    parted = Some((c, ends));
                    break;
                }
                // passed whole: on to the child stage's piece on that circle
                let Some((ci, src)) = next else { break };
                let Some(child) = stages.get(ci) else { break };
                if pinned && child.off.is_none() {
                    chain.push((ci, src));
                    break;
                }
                // it goes on from one point round to it, where another wall has reached it
                let goes_round = child.off.as_ref().and_then(|(_, pl)| {
                    let of = |p: &&PlanPiece| p.source == src && p.end.is_some();
                    let piece = pl.iter().flat_map(|r| &r.pieces).find(of)?;
                    Some(piece.base?.start())
                });
                if let Some(from) = goes_round {
                    parted = Some((c, vec![from]));
                    break;
                }
                if child.off.is_none() {
                    // a stage at the span's end, only its cap: the cap's rim is the child's
                    // circle as given (seamed afresh), so the whole chain takes its seam
                    capped = core::iter::once(child.region.outer())
                        .chain(child.region.holes())
                        .nth(loop_index(src.in_loop))
                        .and_then(|l| l.segments().get(src.segment))
                        .and_then(|seg| match *seg {
                            Segment::Circle { seam, .. } => Some(seam),
                            _ => None,
                        });
                    break;
                }
                let Some(found) = child.off.as_ref().and_then(|(_, pl)| {
                    (0..pl.len()).find_map(|r| {
                        let at = PlanRef { ring: r, piece: 0 };
                        whole_circle_piece(child, at)
                            .filter(|p| p.source == src)
                            .map(|p| (at, p))
                    })
                }) else {
                    break;
                };
                chain.push((ci, src));
                cur = (ci, found.0, found.1);
            }
            let seam = parted
                .and_then(|(c, ends)| {
                    let a = fmath::atan2(own.y, own.x);
                    let turn = |q: &Point2| {
                        let b = fmath::atan2(q.y - c.y, q.x - c.x);
                        match sense {
                            Sense::Forward => b - a,
                            Sense::Reversed => a - b,
                        }
                        .rem_euclid(TAU)
                    };
                    let q = ends.iter().min_by(|x, y| turn(x).total_cmp(&turn(y)))?;
                    Vec2::new(q.x - c.x, q.y - c.y).normalized()
                })
                .or(capped)
                .filter(|_| !pinned)
                .unwrap_or(own);
            for k in chain {
                out.insert(k, seam);
            }
        }
    }
    out
}

#[derive(Debug, Clone, Copy)]
enum Closing {
    Apex(Point2),
    Ridge(Point2, Point2),
}

struct RingIn<'a> {
    pieces: &'a [PlanPiece],
    tops: &'a [Point2],
    /// Each joint's corner at the top, where it stands for several ([`Tips`]).
    corners: Vec<Option<usize>>,
}

impl RingIn<'_> {
    fn corner(&self, joint: usize) -> Option<usize> {
        self.corners.get(joint).copied().flatten()
    }
}

/// Where a point of the region at a height lands in space.
struct Place {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    start: f64,
    g: f64,
}

impl Place {
    fn of(frame: &Frame, start: f64, g: f64) -> Self {
        Self {
            origin: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
            z: *frame.z(),
            start,
            g,
        }
    }

    /// `(p, h)`: `h` above the start along the span.
    fn at(&self, p: Point2, h: f64) -> Point3 {
        self.origin + (self.x * p.x + self.y * p.y + self.z * (self.start + self.g * h))
    }

    fn dir(&self, x: f64, y: f64) -> Vec3 {
        self.x * x + self.y * y
    }

    /// The span's direction.
    fn up(&self) -> Vec3 {
        self.z * self.g
    }

    /// The wall leaning by `slope` over the line with left normal `n` at `c` along it, its
    /// origin the foot of `at` on the line, its front facing out.
    fn line_wall(&self, (n, c): (Vec2, f64), at: Point2, slope: f64) -> Result<Plane, Defect> {
        let off = n.x * at.x + n.y * at.y - c;
        let foot = Point2::new(at.x - n.x * off, at.y - n.y * off);
        let normal = self.dir(-n.x, -n.y) + self.up() * slope;
        let frame = Frame::new(self.at(foot, 0.0), normal, self.dir(n.y, -n.x))
            .ok_or(Defect::PlaneFrame)?;
        Ok(Plane::new(frame))
    }
}

struct Build<'d> {
    w: Writer<'d>,
    place: Place,
    slope: f64,
    /// The span's length.
    apart: f64,
    h_top: f64,
    tol: f64,
    res: Resolution,
    /// The vertices at each event (by the stage it tops): shared by every rim there.
    events: BTreeMap<usize, Vec<(Point2, VertexId)>>,
    /// The vertices strictly inside the ridge the stage closes to, where a ring's joints
    /// meet it: every wall's top rim along the ridge is cut at each (empty but at a ridge).
    ridge: Vec<(Point2, VertexId)>,
    /// The arc and circle rims made at events, by their ends counter-clockwise, with
    /// their centres: a stage's top rim is the next stage's bottom rim.
    arcs: BTreeMap<(VertexId, VertexId), Vec<(Point2, EdgeId)>>,
    /// Each face's surface and uses as written, for joining a wall's bands.
    made: BTreeMap<FaceId, (Surface, Vec<(EdgeId, Sense)>)>,
    /// The faces owing a proof, recorded on the result ([`Owed::RuledCorner`]).
    owed: Vec<(Owed, FaceId)>,
    /// The stage being built ([`Build::whole_seam`]).
    stage: usize,
    /// Each whole circle's seam, by stage and segment of its region, planned before
    /// anything is written ([`whole_seams`]).
    seams: BTreeMap<(usize, SegmentRef), UnitVec2>,
    /// The edge up to each corner that stands for several, by its stage, and the sense of a use
    /// up it ([`Tips`]).
    shared: BTreeMap<(usize, usize), (EdgeId, Sense)>,
}

/// A wall band: its stage, ring and piece; its face; whether a corner rule inserted the
/// piece; and the piece's source, a segment of the stage's region.
type Band = ((usize, usize, usize), FaceId, bool, SegmentRef);

/// One piece's surface, with what the seams need of it.
#[derive(Clone)]
enum Wall {
    Plane(Plane),
    Cone(Cone),
    Cylinder(Cylinder),
}

impl Wall {
    fn surface(&self) -> Surface {
        match self {
            Self::Plane(p) => Surface::Plane(*p),
            Self::Cone(c) => Surface::Cone(*c),
            Self::Cylinder(c) => Surface::Cylinder(*c),
        }
    }
}

impl<'d> Build<'d> {
    fn new(
        doc: &'d scx_brep::Document,
        place: Place,
        slope: f64,
        h_top: f64,
        tol: f64,
    ) -> Result<Self, TaperError> {
        Ok(Self {
            w: Writer::new(doc)?,
            place,
            slope,
            apart: h_top,
            h_top,
            tol,
            res: doc.resolution(),
            events: BTreeMap::new(),
            ridge: Vec::new(),
            arcs: BTreeMap::new(),
            made: BTreeMap::new(),
            owed: Vec::new(),
            stage: 0,
            seams: BTreeMap::new(),
            shared: BTreeMap::new(),
        })
    }
}

impl Build<'_> {
    /// Every stage's walls and caps, then each wall's bands joined into one face.
    fn staged(
        &mut self,
        frame: &Frame,
        start: f64,
        stages: &[Stage],
    ) -> Result<TaperFaces, TaperError> {
        let g = self.place.g;
        let mut bands: Vec<Band> = Vec::new();
        let mut start_face = None;
        let mut ends = Vec::new();
        let mut short = Vec::new();
        self.seams = whole_seams(stages, self.slope, self.tol);
        for (si, st) in stages.iter().enumerate() {
            self.place = Place::of(frame, start + g * st.h0, g);
            self.h_top = st.h_top;
            let below = st.parent.as_ref().map(|(p, _)| *p);
            let above = matches!(st.top, Top::Event).then_some(si);
            self.stage = si;
            if above.is_some() {
                // The ends of the regions above are vertices of this event; a whole
                // circle's, its seam as planned.
                for &c in &st.children {
                    let Some(child) = stages.get(c) else { continue };
                    for (li, l) in core::iter::once(child.region.outer())
                        .chain(child.region.holes())
                        .enumerate()
                    {
                        for (k, seg) in l.segments().iter().enumerate() {
                            let at = match *seg {
                                Segment::Circle {
                                    centre,
                                    radius,
                                    seam,
                                    ..
                                } => {
                                    let key = (c, segment_ref(li, k));
                                    let seam = self.seams.get(&key).copied().unwrap_or(seam);
                                    scx_planar::circle_point(centre, seam, radius, 0.0)
                                }
                                _ => seg.start(),
                            };
                            self.shared_vertex(si, at, st.h_top)?;
                        }
                    }
                }
            }
            let Some((_, plan)) = &st.off else {
                // A stage at the span's end itself: only its cap.
                let loops = core::iter::once(st.region.outer())
                    .chain(st.region.holes())
                    .enumerate()
                    .map(|(li, l)| self.loop_rims(li, l.segments(), below))
                    .collect::<Result<Vec<_>, _>>()?;
                let (_, end) = self.caps(None, walked(&st.region, &loops)?, false)?;
                ends.extend(end);
                continue;
            };
            let closing = match st.top {
                Top::Close(c) => Some(c),
                Top::Cap | Top::Event => None,
            };
            let rings: Vec<RingIn<'_>> = plan
                .iter()
                .zip(&st.joints)
                .enumerate()
                .map(|(ring, (r, t))| RingIn {
                    pieces: &r.pieces,
                    tops: t,
                    corners: (0..t.len().max(1))
                        .map(|j| st.tips.corner((ring, j)))
                        .collect(),
                })
                .collect();
            if rings.len() != plan.len()
                || rings
                    .iter()
                    .any(|r| r.tops.len() != r.pieces.iter().filter(|p| p.end.is_some()).count())
            {
                return Err(TaperError::Defect(TaperDefect::Plan));
            }
            let top_v = self.top_vertices(&rings, st.tips.places(), closing, above)?;
            let mut base_at: BTreeMap<(u64, u64), VertexId> = BTreeMap::new();
            let mut bottoms = Vec::with_capacity(rings.len());
            let mut top_loops = Vec::with_capacity(rings.len());
            for (ri, (ring, top)) in rings.iter().zip(&top_v).enumerate() {
                let mut record = |k: usize, f: FaceId, inserted: bool, src: SegmentRef| {
                    bands.push(((si, ri, k), f, inserted, src));
                };
                // above an event, a refusal names the segments below whose walls go on there
                let named = |at| origin(stages, st.parent.as_ref(), at);
                let (bottom, upper) = self
                    .ring(ring, top, &mut base_at, [below, above], &mut record)
                    .map_err(|e| e.renamed(named, named))?;
                bottoms.push(bottom);
                top_loops.push(upper);
            }
            // the rings of loops that touch and part as they rise are the loops' own
            if si == 0 && !st.region.pinches().is_empty() && self.slope < 0.0 {
                let each = |l: Vec<(EdgeId, Sense)>| l.into_iter().map(|u| vec![u]).collect();
                let loops: Vec<Vec<_>> = bottoms.into_iter().map(each).collect();
                bottoms = walked(&st.region, &loops)?;
            }
            short.extend(self.ended(stages, si, &st.joints, &top_v));
            if matches!(st.top, Top::Cap) && st.tips.joins_rings() {
                top_loops = self.go_on(&st.tips, &rings, &top_v, &top_loops)?;
            }
            let (sf, end) = self.caps(
                (si == 0).then_some(bottoms),
                top_loops,
                !matches!(st.top, Top::Cap),
            )?;
            if si == 0 {
                start_face = sf;
            }
            ends.extend(end);
        }
        let start = start_face.ok_or(TaperError::Defect(TaperDefect::Plan))?;
        let warnings = ended::said(short, !ends.is_empty(), self.slope, self.apart, self.tol);
        let joined = self.join_bands(stages, &bands)?;
        let face = |f: FaceId| joined.get(&f).copied().unwrap_or(f);
        self.order_shared(stages, &bands, face)?;
        let region = &stages
            .first()
            .ok_or(TaperError::Defect(TaperDefect::Plan))?
            .region;
        let mut walls: Vec<Vec<Option<FaceId>>> = core::iter::once(region.outer())
            .chain(region.holes())
            .map(|l| vec![None; l.segments().len()])
            .collect();
        let mut corners: Vec<(SegmentRef, FaceId)> = Vec::new();
        for &((si, _, _), f, inserted, src) in &bands {
            let f = face(f);
            if si == 0 && !inserted {
                if let Some(slot) = walls
                    .get_mut(loop_index(src.in_loop))
                    .and_then(|l| l.get_mut(src.segment))
                {
                    *slot = Some(f);
                }
            } else if !joined.contains_key(&f) && !walls.iter().flatten().any(|w| *w == Some(f)) {
                let parent = stages.get(si).and_then(|s| s.parent.as_ref());
                let at = origin(stages, parent, src);
                if !corners.contains(&(at, f)) && !corners.iter().any(|c| c.1 == f) {
                    corners.push((at, f));
                }
            }
        }
        // A later band's face joined to a root wall is that wall, not a corner.
        corners.retain(|c| !walls.iter().flatten().any(|w| *w == Some(c.1)));
        let walls = walls
            .into_iter()
            .map(|l| l.into_iter().collect::<Option<Vec<FaceId>>>())
            .collect::<Option<Vec<_>>>()
            .ok_or(TaperError::Defect(TaperDefect::Plan))?;
        Ok(TaperFaces {
            start,
            ends,
            walls: one_each(walls),
            corners,
            warnings,
        })
    }

    /// The vertex at `p` of the event the stage `ev` tops, at height `h` of the current
    /// stage: one within the resolution of `p` already there, or a new one.
    fn shared_vertex(&mut self, ev: usize, p: Point2, h: f64) -> Result<VertexId, TaperError> {
        let tol = self.tol;
        if let Some(&(_, v)) = self.events.get(&ev).and_then(|l| {
            l.iter()
                .find(|(q, _)| fmath::hypot(q.x - p.x, q.y - p.y) <= tol)
        }) {
            return Ok(v);
        }
        let v = self.w.vertex(self.place.at(p, h))?;
        self.events.entry(ev).or_default().push((p, v));
        Ok(v)
    }

    /// The rims of the loop `li` at height 0 of a stage at the span's end, on the vertices of
    /// the event `below`, along the loop: each segment's.
    fn loop_rims(
        &mut self,
        li: usize,
        segs: &[Segment],
        below: Option<usize>,
    ) -> Result<Vec<Vec<(EdgeId, Sense)>>, TaperError> {
        let ev = below.ok_or(TaperError::Defect(TaperDefect::Plan))?;
        let at = SegmentRef {
            in_loop: LoopId::Outer,
            segment: 0,
        };
        let mut out = Vec::with_capacity(segs.len());
        for (k, s) in segs.iter().enumerate() {
            let s = match (*s, self.seams.get(&(self.stage, segment_ref(li, k)))) {
                (
                    Segment::Circle {
                        centre,
                        radius,
                        sense,
                        ..
                    },
                    Some(&seam),
                ) => Segment::circle_from(centre, radius, seam, sense),
                (s, _) => s,
            };
            let a = self.shared_vertex(ev, s.start(), 0.0)?;
            let b = self.shared_vertex(ev, s.end(), 0.0)?;
            out.push(self.rims(&s, 0.0, [a, b], at, Some(ev))?);
        }
        Ok(out)
    }

    /// `s`'s rims at height `h` from `ends[0]` to `ends[1]`, cut at every vertex of the
    /// event `ev` on it, as uses along it.
    fn rims(
        &mut self,
        s: &Segment,
        h: f64,
        ends: [VertexId; 2],
        at: SegmentRef,
        ev: Option<usize>,
    ) -> Result<Vec<(EdgeId, Sense)>, TaperError> {
        let Some(list) = ev.and_then(|e| self.events.get(&e)) else {
            return Ok(vec![self.rim(s, h, ends, at)?]);
        };
        let list = list.clone();
        self.rims_cut(s, h, ends, at, &list)
    }

    /// `s`'s rims at height `h` from `ends[0]` to `ends[1]`, cut at every vertex of `list`
    /// on it, as uses along it.
    fn rims_cut(
        &mut self,
        s: &Segment,
        h: f64,
        ends: [VertexId; 2],
        at: SegmentRef,
        list: &[(Point2, VertexId)],
    ) -> Result<Vec<(EdgeId, Sense)>, TaperError> {
        let mut inner: Vec<(f64, Point2, VertexId)> = list
            .iter()
            .filter(|(_, v)| *v != ends[0] && *v != ends[1])
            .filter_map(|&(p, v)| along(s, p, self.tol).map(|t| (t, p, v)))
            .collect();
        if inner.is_empty() {
            return Ok(vec![self.rim(s, h, ends, at)?]);
        }
        inner.sort_by(|a, b| a.0.total_cmp(&b.0));
        inner.dedup_by_key(|e| e.2);
        let mut pts = vec![(s.start(), ends[0])];
        pts.extend(inner.iter().map(|e| (e.1, e.2)));
        pts.push((s.end(), ends[1]));
        let mut out = Vec::with_capacity(pts.len() - 1);
        for w in pts.windows(2) {
            let [(a, va), (b, vb)] = *w else { continue };
            let sub = match *s {
                Segment::Line { .. } => Segment::line(a, b),
                Segment::Arc { centre, sense, .. } => Segment::arc(centre, a, b, sense),
                _ => return Ok(vec![self.rim(s, h, ends, at)?]),
            };
            out.push(self.rim(&sub, h, [va, vb], at)?);
        }
        Ok(out)
    }

    /// Joins the bands of each wall across the stages into one face on the surface of its
    /// lowest band: the uses two bands make of one edge in opposite senses cancel, those
    /// edges go, and what is left is the face's loops. Returns each band face replaced.
    fn join_bands(
        &mut self,
        stages: &[Stage],
        bands: &[Band],
    ) -> Result<BTreeMap<FaceId, FaceId>, TaperError> {
        let mut out = BTreeMap::new();
        if stages.len() < 2 {
            return Ok(out);
        }
        let shared: BTreeSet<EdgeId> = self.shared.values().map(|e| e.0).collect();
        let index: BTreeMap<(usize, usize, usize), usize> =
            bands.iter().enumerate().map(|(i, b)| (b.0, i)).collect();
        let mut up: Vec<usize> = (0..bands.len()).collect();
        for (i, &((si, _, _), _, inserted, src)) in bands.iter().enumerate() {
            if inserted {
                continue;
            }
            let Some((p, sources)) = stages.get(si).and_then(|s| s.parent.as_ref()) else {
                continue;
            };
            let Some(refs) = sources
                .get(loop_index(src.in_loop))
                .and_then(|l| l.get(src.segment))
            else {
                continue;
            };
            for r in refs {
                if let Some(&j) = index.get(&(*p, r.ring, r.piece)) {
                    // The lower band's root stays the root: its surface is the wall's.
                    union_find::join(&mut up, i, j);
                }
            }
        }
        let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for i in 0..bands.len() {
            let r = union_find::root(&mut up, i);
            groups.entry(r).or_default().push(i);
        }
        for (root, members) in groups {
            if members.len() < 2 {
                continue;
            }
            let faces: Vec<FaceId> = members
                .iter()
                .filter_map(|&i| bands.get(i))
                .map(|b| b.1)
                .collect();
            let surface = bands
                .get(root)
                .and_then(|b| self.made.get(&b.1))
                .map(|m| m.0.clone())
                .ok_or(TaperError::Defect(TaperDefect::Plan))?;
            let mut uses: Vec<(EdgeId, Sense)> = Vec::new();
            // each edge's uses: forward, reversed, and the faces using it
            let mut count: BTreeMap<EdgeId, (usize, usize, BTreeSet<FaceId>)> = BTreeMap::new();
            for f in &faces {
                if let Some(m) = self.made.get(f) {
                    uses.extend(m.1.iter().copied());
                    for &(e, s) in &m.1 {
                        let c = count.entry(e).or_default();
                        if s == Sense::Forward {
                            c.0 += 1;
                        } else {
                            c.1 += 1;
                        }
                        c.2.insert(*f);
                    }
                }
            }
            // An edge between two bands goes, unless other walls stand on it too; a whole circle's seam, used both ways by its
            // one band, stays (PF3212: the outer cone across a hole's closing).
            let inside: BTreeSet<EdgeId> = count
                .iter()
                .filter(|(e, c)| c.0 == 1 && c.1 == 1 && c.2.len() == 2 && !shared.contains(e))
                .map(|(e, _)| *e)
                .collect();
            uses.retain(|u| !inside.contains(&u.0));
            for f in &faces {
                self.w.remove_face(*f);
                self.made.remove(f);
            }
            for e in &inside {
                self.w.remove_edge(*e);
            }
            let loops = self.w.chain(&uses, &shared)?;
            let joined = self.w.face(surface.clone(), &loops)?;
            self.made.insert(joined, (surface, uses));
            for f in faces {
                out.insert(f, joined);
            }
        }
        self.w.remove_loose_vertices();
        Ok(out)
    }

    /// Puts the walls on each edge up to a corner that stands for several in their order round
    /// it ([`Tips::round`]), each wall now the face `face` gives. A wall that comes to the
    /// corner goes up the edge, one that leaves it down, seen from the front as the span
    /// ascends; [`Build::face`] turns them where it descends.
    fn order_shared(
        &mut self,
        stages: &[Stage],
        bands: &[Band],
        face: impl Fn(FaceId) -> FaceId,
    ) -> Result<(), TaperError> {
        if self.shared.is_empty() {
            return Ok(());
        }
        let defect = || TaperError::Defect(TaperDefect::Plan);
        let walls: BTreeMap<_, _> = bands.iter().map(|b| (b.0, b.1)).collect();
        let ascends = self.place.g > 0.0;
        for (&(si, corner), &(edge, up)) in &self.shared {
            let st = stages.get(si).ok_or_else(defect)?;
            let round = st.tips.round().get(corner).ok_or_else(defect)?;
            if round.is_empty() {
                continue;
            }
            let mut fins = round
                .iter()
                .map(|w| {
                    let f = *walls.get(&(si, w.ring, w.piece)).ok_or_else(defect)?;
                    let sense = if w.leaves == ascends {
                        up.reversed()
                    } else {
                        up
                    };
                    Ok(Fin {
                        face: face(f),
                        sense,
                    })
                })
                .collect::<Result<Vec<_>, TaperError>>()?;
            // the order is about the plane's normal
            if (up == Sense::Forward) != ascends {
                fins.reverse();
            }
            self.w.set_fins(edge, fins)?;
        }
        Ok(())
    }

    /// The cap's loops where rings meet at a corner that stands for several joints: along
    /// each ring to such a corner, and there on along the ring the region's own boundary goes
    /// on along ([`Tips::onward`]), as a face's loops share no vertex.
    fn go_on(
        &self,
        tips: &Tips,
        rings: &[RingIn<'_>],
        top: &[Vec<VertexId>],
        loops: &[Vec<(EdgeId, Sense)>],
    ) -> Result<Vec<Vec<(EdgeId, Sense)>>, TaperError> {
        let defect = || TaperError::Defect(TaperDefect::Plan);
        // the corner at each such vertex
        let mut at: BTreeMap<VertexId, usize> = BTreeMap::new();
        for (r, ids) in rings.iter().zip(top) {
            for (j, &v) in ids.iter().enumerate() {
                at.extend(r.corner(j).map(|c| (v, c)));
            }
        }
        // where each ring leaves each corner
        let mut leaves: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        for (ring, l) in loops.iter().enumerate() {
            for (i, &u) in l.iter().enumerate() {
                let [from, _] = self.w.ends(u)?;
                leaves.extend(at.get(&from).map(|&c| ((c, ring), i)));
            }
        }
        let mut used: Vec<Vec<bool>> = loops.iter().map(|l| vec![false; l.len()]).collect();
        let mut out = Vec::new();
        for (ring, l) in loops.iter().enumerate() {
            for first in 0..l.len() {
                let mut cur = (ring, first);
                let mut lp = Vec::new();
                while let Some(slot) = used.get_mut(cur.0).and_then(|u| u.get_mut(cur.1)) {
                    if *slot {
                        break;
                    }
                    *slot = true;
                    let along = loops.get(cur.0).ok_or_else(defect)?;
                    let u = *along.get(cur.1).ok_or_else(defect)?;
                    lp.push(u);
                    let [_, to] = self.w.ends(u)?;
                    let over = at.get(&to).and_then(|&c| Some((c, tips.onward(c, cur.0)?)));
                    cur = match over {
                        Some((c, next)) => (next, *leaves.get(&(c, next)).ok_or_else(defect)?),
                        None => (cur.0, (cur.1 + 1) % along.len()),
                    };
                }
                if lp.is_empty() {
                    continue;
                }
                if cur != (ring, first) {
                    return Err(defect());
                }
                out.push(lp);
            }
        }
        Ok(out)
    }

    /// The start cap on the rims at the start, and the end cap on the rims at the top
    /// unless the walls `closed` below it, each rim use running along its ring.
    fn caps(
        &mut self,
        bottoms: Option<Vec<Vec<(EdgeId, Sense)>>>,
        top_loops: Vec<Vec<(EdgeId, Sense)>>,
        closed: bool,
    ) -> Result<(Option<FaceId>, Option<FaceId>), TaperError> {
        let flip = |l: &Vec<(EdgeId, Sense)>| -> Vec<(EdgeId, Sense)> {
            l.iter().rev().map(|&(e, s)| (e, s.reversed())).collect()
        };
        let ascending = self.place.g > 0.0;
        // The start cap faces away from the end; the end cap toward beyond it.
        let start = match bottoms {
            Some(bottoms) => {
                let start_loops: Vec<Vec<(EdgeId, Sense)>> = if ascending {
                    bottoms.iter().map(flip).collect()
                } else {
                    bottoms
                };
                Some(self.w.face(self.cap(0.0, -1.0)?, &start_loops)?)
            }
            None => None,
        };
        let end = if closed {
            None
        } else {
            let loops: Vec<Vec<(EdgeId, Sense)>> = if ascending {
                top_loops
            } else {
                top_loops.iter().map(flip).collect()
            };
            Some(self.w.face(self.cap(self.h_top, 1.0)?, &loops)?)
        };
        Ok((start, end))
    }

    /// The plane of a cap at height `h`, its normal along the span (`side` 1) or against.
    fn cap(&self, h: f64, side: f64) -> Result<Surface, TaperError> {
        let frame = Frame::new(
            self.place.at(Point2::new(0.0, 0.0), h),
            self.place.up() * side,
            self.place.x,
        )
        .ok_or(Defect::PlaneFrame)?;
        Ok(Surface::Plane(Plane::new(frame)))
    }

    /// Each ring's top vertex per joint (one for a whole circle's ring): one per joint
    /// below a closing; at a closing, the apex, or the ridge's ends and any joint between
    /// them, the joints within the resolution of one another merged.
    fn top_vertices(
        &mut self,
        rings: &[RingIn<'_>],
        corners: &[Point2],
        closing: Option<Closing>,
        event: Option<usize>,
    ) -> Result<Vec<Vec<VertexId>>, TaperError> {
        let h = self.h_top;
        let mut out = Vec::with_capacity(rings.len());
        self.ridge.clear();
        match closing {
            None => {
                // the vertex of each corner that stands for several joints
                let mut one: Vec<Option<VertexId>> = vec![None; corners.len()];
                let mut top_at = |b: &mut Self, own: Option<usize>, q: Point2| {
                    let Some((own, q)) =
                        own.and_then(|c| Some((one.get_mut(c)?, *corners.get(c)?)))
                    else {
                        return b.top_vertex(q, h, event);
                    };
                    if let Some(v) = *own {
                        return Ok(v);
                    }
                    let v = b.top_vertex(q, h, event)?;
                    *own = Some(v);
                    Ok(v)
                };
                for r in rings {
                    let mut ids = Vec::with_capacity(r.tops.len().max(1));
                    if let [p] = r.pieces
                        && p.end.is_none()
                    {
                        // at the circle's own seam, as its base vertex and both rims
                        let (c, rho) = moved_circle(p, self.slope * h)?;
                        let at = scx_planar::circle_point(c, self.whole_seam(p), rho, 0.0);
                        ids.push(top_at(self, r.corner(0), at)?);
                    }
                    for (j, &q) in r.tops.iter().enumerate() {
                        ids.push(top_at(self, r.corner(j), q)?);
                    }
                    out.push(ids);
                }
            }
            Some(Closing::Apex(a)) => {
                let v = self.w.vertex(self.place.at(a, h))?;
                for r in rings {
                    out.push(vec![v; r.tops.len().max(1)]);
                }
            }
            Some(Closing::Ridge(from, to)) => {
                let (dx, dy) = (to.x - from.x, to.y - from.y);
                let len = fmath::hypot(dx, dy);
                let (ux, uy) = (dx / len, dy / len);
                let vf = self.w.vertex(self.place.at(from, h))?;
                let vt = self.w.vertex(self.place.at(to, h))?;
                // Joints strictly inside the ridge, merged where within the resolution.
                let mut inner: Vec<(f64, usize, usize)> = Vec::new();
                for (i, r) in rings.iter().enumerate() {
                    for (j, q) in r.tops.iter().enumerate() {
                        let s = (q.x - from.x) * ux + (q.y - from.y) * uy;
                        if s > self.tol && s < len - self.tol {
                            inner.push((s, i, j));
                        }
                    }
                }
                inner.sort_by(|a, b| a.0.total_cmp(&b.0));
                let mut at: BTreeMap<(usize, usize), VertexId> = BTreeMap::new();
                let mut k = 0;
                while let Some(&(s0, ..)) = inner.get(k) {
                    let group: Vec<(f64, usize, usize)> = inner
                        .iter()
                        .skip(k)
                        .take_while(|e| e.0 - s0 <= self.tol)
                        .copied()
                        .collect();
                    let mean = group.iter().map(|e| e.0).sum::<f64>() / group.len() as f64;
                    let q = Point2::new(from.x + ux * mean, from.y + uy * mean);
                    let v = self.w.vertex(self.place.at(q, h))?;
                    self.ridge.push((q, v));
                    for e in &group {
                        at.insert((e.1, e.2), v);
                    }
                    k += group.len();
                }
                for (i, r) in rings.iter().enumerate() {
                    let ids = r
                        .tops
                        .iter()
                        .enumerate()
                        .map(|(j, q)| {
                            at.get(&(i, j)).copied().unwrap_or_else(|| {
                                let s = (q.x - from.x) * ux + (q.y - from.y) * uy;
                                if s <= 0.5 * len { vf } else { vt }
                            })
                        })
                        .collect();
                    out.push(ids);
                }
            }
        }
        Ok(out)
    }

    /// A top vertex at `q`: shared with the stages above at an event, else new.
    fn top_vertex(
        &mut self,
        q: Point2,
        h: f64,
        event: Option<usize>,
    ) -> Result<VertexId, TaperError> {
        match event {
            Some(ev) => self.shared_vertex(ev, q, h),
            None => self.w.vertex(self.place.at(q, h)),
        }
    }

    /// One ring's walls, each recorded with its piece's index; returns its rim uses at the
    /// start and at the top, along the ring. `[below, above]` are the events the stage
    /// starts and ends at, whose vertices its rims there are cut at.
    fn ring(
        &mut self,
        ring: &RingIn<'_>,
        top: &[VertexId],
        base_at: &mut BTreeMap<(u64, u64), VertexId>,
        [below, above]: [Option<usize>; 2],
        record: &mut dyn FnMut(usize, FaceId, bool, SegmentRef),
    ) -> Result<RimUses, TaperError> {
        if let [p] = ring.pieces
            && p.end.is_none()
        {
            let (f, uses) = self.whole_circle(p, (top, ring.corner(0)), base_at, [below, above])?;
            record(0, f, false, p.source);
            return Ok(uses);
        }
        let m = ring.pieces.len();
        // The base vertex of each joint: its corner, shared by joints that start there.
        let mut base = Vec::with_capacity(m);
        for p in ring.pieces {
            let at = p.end.ok_or(TaperError::Defect(TaperDefect::Plan))?.at;
            base.push(self.base_vertex(at, base_at, below)?);
        }
        let surfaces = ring
            .pieces
            .iter()
            .map(|p| self.wall(p))
            .collect::<Result<Vec<Wall>, TaperError>>()?;
        // The seam up each joint, as the use from its base to its top.
        let mut seams = Vec::with_capacity(m);
        for j in 0..m {
            let next = (j + 1) % m;
            let (Some(p), Some(q), Some(&b), Some(&t)) = (
                ring.pieces.get(j),
                ring.pieces.get(next),
                base.get(j),
                top.get(j),
            ) else {
                return Err(TaperError::Defect(TaperDefect::Plan));
            };
            let kind = p.end.map_or(Joint::Lines, |e| e.kind);
            let seam = if let Some(c) = ring.corner(j) {
                // the walls of all the joints that are one corner there share it
                let seam = self.w.line(b, t)?;
                self.shared.insert((self.stage, c), seam);
                seam
            } else if kind == Joint::Meet && self.slope != 0.0 {
                let (Some(sa), Some(sb)) = (surfaces.get(j), surfaces.get(next)) else {
                    return Err(TaperError::Defect(TaperDefect::Plan));
                };
                self.conic([p, q], [sa, sb], [b, t])?
            } else if kind == Joint::Smooth {
                let (Some(from), Some(&to)) = (p.end, ring.tops.get(j)) else {
                    return Err(TaperError::Defect(TaperDefect::Plan));
                };
                self.ruling([b, t], [from.at, to])?
            } else {
                self.w.line(b, t)?
            };
            seams.push(seam);
        }
        let mut bottom = Vec::new();
        let mut upper = Vec::new();
        for k in 0..m {
            let prev = (k + m - 1) % m;
            let (Some(p), Some(surface), Some(&b0), Some(&b1), Some(&t0), Some(&t1)) = (
                ring.pieces.get(k),
                surfaces.get(k),
                base.get(prev),
                base.get(k),
                top.get(prev),
                top.get(k),
            ) else {
                return Err(TaperError::Defect(TaperDefect::Plan));
            };
            let (Some(&(s0, u0)), Some(&(s1, u1))) = (seams.get(prev), seams.get(k)) else {
                return Err(TaperError::Defect(TaperDefect::Plan));
            };
            // a piece put in at a corner, whose ends are one corner at the top: no wall
            if p.base.is_none() && ring.corner(k).is_some() && ring.corner(k) == ring.corner(prev) {
                continue;
            }
            let mut uses = Vec::with_capacity(4);
            // Along the base.
            match p.base {
                Some(seg) => {
                    let es = self.rims(&seg, 0.0, [b0, b1], p.source, below)?;
                    bottom.extend(es.iter().copied());
                    uses.extend(es);
                }
                None => {
                    if matches!(p.carrier, PieceCarrier::Circle { .. }) {
                        uses.push((self.w.collapsed(b0)?, Sense::Forward));
                    }
                }
            }
            uses.push((s1, u1));
            // Back along the top.
            if let (Some(Segment::Circle { sense, .. }), true) = (p.base, t0 == t1) {
                // a circle drawn touching, whose ends come to one corner: all of it
                let (c, rho) = moved_circle(p, self.slope * self.h_top)?;
                let q = ring
                    .tops
                    .get(k)
                    .ok_or(TaperError::Defect(TaperDefect::Plan))?;
                let seam = Vec2::new(q.x - c.x, q.y - c.y).normalized();
                let seam = seam.ok_or(TaperError::Defect(TaperDefect::Plan))?;
                let es = self.top_circle(c, rho, sense, seam, t0, p.source, above)?;
                uses.extend(es.iter().rev().map(|e| (e.0, e.1.reversed())));
                upper.extend(es);
            } else if t0 == t1 {
                if let PieceCarrier::Circle { .. } = p.carrier {
                    let (_, rho) = moved_circle(p, self.slope * self.h_top)?;
                    if rho.abs() <= self.tol {
                        uses.push((self.w.collapsed(t0)?, Sense::Forward));
                    }
                }
            } else {
                let (Some(&q0), Some(&q1)) = (ring.tops.get(prev), ring.tops.get(k)) else {
                    return Err(TaperError::Defect(TaperDefect::Plan));
                };
                let seg = match p.carrier {
                    PieceCarrier::Circle { centre, sense, .. } => {
                        Segment::arc(centre, q0, q1, sense)
                    }
                    _ => Segment::line(q0, q1),
                };
                // At a ridge, a wall's top is cut at the vertices where other walls' joints
                // meet it, so the walls on its two sides share its edges.
                let es = if above.is_none() && !self.ridge.is_empty() {
                    let cuts = self.ridge.clone();
                    self.rims_cut(&seg, self.h_top, [t0, t1], p.source, &cuts)?
                } else {
                    self.rims(&seg, self.h_top, [t0, t1], p.source, above)?
                };
                upper.extend(es.iter().copied());
                uses.extend(es.iter().rev().map(|e| (e.0, e.1.reversed())));
            }
            uses.push((s0, u0.reversed()));
            let f = self.face(surface.surface(), uses)?;
            record(k, f, p.base.is_none(), p.source);
        }
        Ok((bottom, upper))
    }

    /// The seam up a joint of two walls that touch there, from `own[0]` at the start to `own[1]`
    /// at the top, where its ends are `ends`. It is a ruling of both walls, so where a vertex
    /// stands for another joint within the resolution too it runs by that vertex, not through
    /// it: between the vertices it would leave a cone.
    fn ruling(
        &mut self,
        ends: [VertexId; 2],
        own: [Point2; 2],
    ) -> Result<(EdgeId, Sense), TaperError> {
        let through = [
            self.place.at(own[0], 0.0),
            self.place.at(own[1], self.h_top),
        ];
        for (v, p) in ends.iter().zip(through) {
            if (self.w.point(*v)? - p).length() > self.tol {
                return self.w.line(ends[0], ends[1]);
            }
        }
        self.w.line_through(ends, through)
    }

    /// The vertex at height 0 of a joint at `at`: the event `below`'s, or the one of the
    /// joints that start there (`base_at`).
    fn base_vertex(
        &mut self,
        at: Point2,
        base_at: &mut BTreeMap<(u64, u64), VertexId>,
        below: Option<usize>,
    ) -> Result<VertexId, TaperError> {
        if let Some(ev) = below {
            return self.shared_vertex(ev, at, 0.0);
        }
        // the two zeros are one place
        let key = (key_bits(at.x), key_bits(at.y));
        if let Some(&v) = base_at.get(&key) {
            return Ok(v);
        }
        let v = self.w.vertex(self.place.at(at, 0.0))?;
        base_at.insert(key, v);
        Ok(v)
    }

    /// A ring that is one whole circle: its cone (or cylinder) from the base circle to the
    /// top circle or to the apex, with one seam up a ruling from the circle's seam point, which
    /// may share its top with other joints (`corner`, [`Tips`]).
    fn whole_circle(
        &mut self,
        p: &PlanPiece,
        (top, corner): (&[VertexId], Option<usize>),
        base_at: &mut BTreeMap<(u64, u64), VertexId>,
        [below, above]: [Option<usize>; 2],
    ) -> Result<(FaceId, RimUses), TaperError> {
        let Some(seg) = p.base else {
            return Err(TaperError::Defect(TaperDefect::Plan));
        };
        let &[t] = top else {
            return Err(TaperError::Defect(TaperDefect::Plan));
        };
        let seg = match seg {
            Segment::Circle {
                centre,
                radius,
                sense,
                ..
            } => Segment::circle_from(centre, radius, self.whole_seam(p), sense),
            other => other,
        };
        let b = self.base_vertex(seg.start(), base_at, below)?;
        let surface = self.wall(p)?;
        let base = self.rim(&seg, 0.0, [b, b], p.source)?;
        let (seam, up) = self.w.line(b, t)?;
        if let Some(c) = corner {
            self.shared.insert((self.stage, c), (seam, up));
        }
        let (c, rho) = moved_circle(p, self.slope * self.h_top)?;
        let mut uses = vec![base, (seam, up)];
        let mut upper = Vec::new();
        if rho.abs() <= self.tol {
            uses.push((self.w.collapsed(t)?, Sense::Forward));
        } else {
            let sense = match p.carrier {
                PieceCarrier::Circle { sense, .. } => sense,
                _ => Sense::Forward,
            };
            let es = self.top_circle(c, rho, sense, self.whole_seam(p), t, p.source, above)?;
            uses.extend(es.iter().rev().map(|e| (e.0, e.1.reversed())));
            upper.extend(es);
        }
        uses.push((seam, up.reversed()));
        let f = self.face(surface.surface(), uses)?;
        Ok((f, (vec![base], upper)))
    }

    /// A whole circle's top rim about `c` of radius `rho` from its seam vertex `t` round to
    /// it, as uses along the circle: one closed edge, or, at an event (`above`) whose
    /// vertices lie on it (a hole growing until it touches the walls round it, PF5996), the
    /// arcs between them in the circle's sense, the very edges the stages above start on.
    #[allow(clippy::too_many_arguments)]
    fn top_circle(
        &mut self,
        c: Point2,
        rho: f64,
        sense: Sense,
        seam: UnitVec2,
        t: VertexId,
        at: SegmentRef,
        above: Option<usize>,
    ) -> Result<Vec<(EdgeId, Sense)>, TaperError> {
        let whole = Segment::circle_from(c, rho, seam, sense);
        let start = whole.start();
        let turn = |q: Point2| {
            let a = fmath::atan2(start.y - c.y, start.x - c.x);
            let b = fmath::atan2(q.y - c.y, q.x - c.x);
            // the angle from the seam to `q` in the circle's sense, in [0, 2π)
            let d = match sense {
                Sense::Forward => b - a,
                Sense::Reversed => a - b,
            };
            d.rem_euclid(TAU)
        };
        let mut cuts: Vec<(f64, Point2, VertexId)> = above
            .and_then(|e| self.events.get(&e))
            .map_or_else(Vec::new, |l| {
                l.iter()
                    .filter(|(q, v)| {
                        *v != t && (fmath::hypot(q.x - c.x, q.y - c.y) - rho).abs() <= self.tol
                    })
                    .map(|&(q, v)| (turn(q), q, v))
                    .collect()
            });
        if cuts.is_empty() {
            return Ok(vec![self.rim(&whole, self.h_top, [t, t], at)?]);
        }
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        cuts.dedup_by_key(|e| e.2);
        let mut pts = vec![(start, t)];
        pts.extend(cuts.iter().map(|e| (e.1, e.2)));
        pts.push((start, t));
        let mut out = Vec::with_capacity(pts.len() - 1);
        for w in pts.windows(2) {
            let [(a, va), (b, vb)] = *w else { continue };
            out.push(self.rim(&Segment::arc(c, a, b, sense), self.h_top, [va, vb], at)?);
        }
        Ok(out)
    }

    /// Where a whole circle's wall is seamed in the stage being built: as planned for its
    /// whole-circle bands ([`whole_seams`]); any other piece's angle 0 (a round corner's
    /// cone, whose seam no face edge meets).
    fn whole_seam(&self, p: &PlanPiece) -> UnitVec2 {
        match p.base {
            Some(Segment::Circle { seam, .. }) => self
                .seams
                .get(&(self.stage, p.source))
                .copied()
                .unwrap_or(seam),
            _ => UnitVec2::X,
        }
    }

    /// The wall face: `uses` run along the base, up the end's seam, back along the top and
    /// down the start's seam, seen from the front when the span ascends; reversed when it
    /// descends, which mirrors them.
    fn face(
        &mut self,
        surface: Surface,
        mut uses: Vec<(EdgeId, Sense)>,
    ) -> Result<FaceId, TaperError> {
        if self.place.g < 0.0 {
            uses.reverse();
            for u in &mut uses {
                u.1 = u.1.reversed();
            }
        }
        let f = self.w.face(surface.clone(), core::slice::from_ref(&uses))?;
        self.made.insert(f, (surface, uses));
        Ok(f)
    }

    /// The wall of a piece: the plane through its moving line, or the cone through its
    /// moving circle (a cylinder at a zero angle), front away from the solid.
    fn wall(&self, p: &PlanPiece) -> Result<Wall, TaperError> {
        let t = self.slope;
        let pl = &self.place;
        match p.carrier {
            PieceCarrier::Line {
                normal: n,
                offset: c,
            } => {
                let at = p
                    .end
                    .map_or_else(|| Point2::new(n.x * c, n.y * c), |e| e.at);
                Ok(Wall::Plane(pl.line_wall((n, c), at, t)?))
            }
            PieceCarrier::Circle {
                centre,
                radius,
                sense,
            } => {
                let sigma = sense.sign();
                // a whole circle's wall is seamed where it is
                let x = scx_planar::seam_axis(pl.x, pl.y, self.whole_seam(p));
                if t == 0.0 {
                    let frame = Frame::new(pl.at(centre, 0.0), pl.up() * sigma, x)
                        .ok_or(Defect::PlaneFrame)?;
                    return Ok(Wall::Cylinder(Cylinder::new(
                        frame,
                        Length::from_mm(radius),
                        sense,
                    )?));
                }
                // A round corner's cone has its apex at the corner: its frame is at the top.
                let h0 = if radius > self.tol { 0.0 } else { self.h_top };
                let r0 = (radius - sigma * t * h0).max(0.0);
                let frame =
                    Frame::new(pl.at(centre, h0), pl.up() * sigma, x).ok_or(Defect::PlaneFrame)?;
                let half = fmath::atan(-sigma * t);
                Ok(Wall::Cone(Cone::new(
                    frame,
                    Length::from_mm(r0),
                    half,
                    sense,
                )?))
            }
            _ => Err(TaperError::Unsupported(TaperUnsupported::GeneralCurve {
                segment: p.source,
            })),
        }
    }

    /// The seam of a joint where a line meets a circle or two circles meet: the section
    /// of a cone by the line's wall, or by the circles' radical plane, through the
    /// joint's base and top. The circles are the ones the joint moves on
    /// ([`JointPlan::through`](scx_planar::JointPlan::through)), each within the resolution of
    /// its piece's.
    fn conic(
        &mut self,
        pieces: [&PlanPiece; 2],
        walls: [&Wall; 2],
        ends: [VertexId; 2],
    ) -> Result<(EdgeId, Sense), TaperError> {
        let between = [pieces[0].source, pieces[1].source];
        // the walls the joint moves on, each its piece's own within the resolution
        let joint = pieces[0].end.ok_or(TaperError::Defect(TaperDefect::Plan))?;
        let on = joint.through(pieces, self.res);
        let through = [
            PlanPiece {
                carrier: on[0],
                ..*pieces[0]
            },
            PlanPiece {
                carrier: on[1],
                ..*pieces[1]
            },
        ];
        let pieces = [&through[0], &through[1]];
        let pts = [self.w.point(ends[0])?, self.w.point(ends[1])?];
        let (cone, plane) = match walls {
            [Wall::Cone(_), Wall::Plane(_)] => {
                return self.line_circle_seam([pieces[1], pieces[0]], pts, ends, between);
            }
            [Wall::Plane(_), Wall::Cone(_)] => {
                return self.line_circle_seam(pieces, pts, ends, between);
            }
            [Wall::Cone(_), Wall::Cone(_)] => match self.wall(pieces[0])? {
                Wall::Cone(c) => (c, self.radical(pieces, pts[0])?),
                _ => return Err(TaperError::Defect(TaperDefect::SeamMissing { between })),
            },
            _ => return Err(TaperError::Defect(TaperDefect::SeamMissing { between })),
        };
        let ce = cone_extent(&cone, pts)?;
        let pe = plane_extent(&plane, pts)?;
        let curves = match section_by_plane(&Surface::Cone(cone), &ce, &plane, &pe, self.res) {
            Closed::Solved(Intersection::Pieces { curves, .. }) => curves,
            Closed::Solved(_) => {
                return Err(TaperError::Defect(TaperDefect::SeamMissing { between }));
            }
            // `General`, and any partial answer a later SSI adds.
            _ => {
                return Err(TaperError::Unsupported(TaperUnsupported::Seam { between }));
            }
        };
        for c in curves {
            let fb = c.curve.invert(pts[0], Some(&c.span))?.into_foot();
            let ft = c.curve.invert(pts[1], Some(&c.span))?.into_foot();
            if fb.distance <= self.tol && ft.distance <= self.tol && fb.at != ft.at {
                let (lo, hi) = (fb.at.min(ft.at), fb.at.max(ft.at));
                let interval = Extent1d::new(lo, hi).ok_or(Defect::Interval)?;
                return if fb.at < ft.at {
                    Ok((self.w.edge(c.curve, interval, ends)?, Sense::Forward))
                } else {
                    Ok((
                        self.w.edge(c.curve, interval, [ends[1], ends[0]])?,
                        Sense::Reversed,
                    ))
                };
            }
        }
        Err(TaperError::Defect(TaperDefect::SeamMissing { between }))
    }

    /// The seam of a joint where a line meets a circle (PF5937), from the joint's own motion.
    ///
    /// The line's wall leans by the draft as the cone's generators do, so the plane is
    /// parallel to a generator and cuts the cone in a parabola. With `n` the line's unit
    /// normal, `u` along it, `a(h) = a0 + t h` the moving line's distance from the centre
    /// along `n` (`n·p = c + t h`, [`Build::wall`]) and `rho(h) = R - sigma t h` the moving
    /// radius ([`moved_circle`]), the joint at height `h` is `centre + a n + s u` with
    /// `s^2 = rho^2 - a^2 = A + B h`, `A = (R - a0)(R + a0)`, `B = -2 t (sigma R + a0)`
    /// (`sigma^2 = 1` cancels the `h^2` term). In the wall's plane that is
    /// `O + s U + (s^2 - A) / B w`, `O` the foot of the centre on the base line, `U` along
    /// the line and `w = t n + up` the plane's rise: the parabola of focal `|B| / (4 |w|)`,
    /// its axis along `sign(B) w`, its parameter `s / (2 F)`, `s = sqrt(A + B h)` with the
    /// sign of the joint's side.
    ///
    /// The section of the two walls by the SSI gives the same curve where it is well apart
    /// from a tangent, but not for a line that leaves the circle near its tangent point (a
    /// corner of `offset / R` radians): the plane is then within the tolerance of the cone
    /// over a strip about the tangent generator, which the section takes for the touch, and
    /// the joint lies off that generator by the offset (PF5937, the tapered stadium). Each
    /// line-circle joint takes this route, whatever its angle.
    ///
    /// The representation is chosen up front, from the numbers, before anything is written:
    ///
    /// - the parabola, where its focal is above `EFF_ZERO` (`Parabola::new`'s floor) and it
    ///   is well conditioned: its stored frame sits at the vertex, `|V|` from the origin, and
    ///   evaluating `V + F t^2 x + 2 F t y` at the ends (and rounding `t`) is off by at most
    ///   `4 eps (|V| + 3 F t^2 + 4 F |t|)`, which with the ends' own rounding must be within
    ///   the zone. A vertex far out (a tiny draft puts it at `R / (2 tan)`, 3.82e12 mm at
    ///   1.5e-10 degrees on a radius of 20) loses the ends' heights to cancellation;
    /// - else the chord through the two joints, where the joint stays on one branch (`s0`
    ///   and `s1` of one sign, so the arc between them is one branch of the parabola) and
    ///   the chord's distance from that arc, square to it in the wall's plane,
    ///   `(s1 - s0)^2 / (4 hypot(s1 + s0, 4 F))`, plus the ends' rounding, is within the
    ///   zone: the same curve at the body's resolution, however far the vertex;
    /// - else [`TaperUnsupported::Seam`]: the seam's closed form is beyond the precision of
    ///   either form. Non-finite numbers are refused the same way, before the choice.
    ///
    /// The ends' rounding is taken as `16 eps` of the largest coordinate in play (the joints,
    /// the centre's foot). The bound only chooses the form: the parabola is written only when
    /// its stored numbers put each end within the zone of its vertex, enclosed in
    /// double-double ([`stored_reach`]). A stored end certainly further than the zone plus the
    /// bound is a construction inconsistency ([`TaperDefect::SeamMissing`]); one the
    /// enclosure cannot place within the zone, short of that, is the precision refusal.
    fn line_circle_seam(
        &mut self,
        [line, circle]: [&PlanPiece; 2],
        pts: [Point3; 2],
        ends: [VertexId; 2],
        between: [SegmentRef; 2],
    ) -> Result<(EdgeId, Sense), TaperError> {
        let missing = || TaperError::Defect(TaperDefect::SeamMissing { between });
        let (
            PieceCarrier::Line { normal, offset: c },
            PieceCarrier::Circle {
                centre,
                radius,
                sense,
            },
        ) = (line.carrier, circle.carrier)
        else {
            return Err(missing());
        };
        let t = self.slope;
        let pl = &self.place;
        let len = fmath::hypot(normal.x, normal.y);
        if len.is_nan() || len <= 0.0 {
            return Err(missing());
        }
        let (nx, ny) = (normal.x / len, normal.y / len);
        let c = c / len;
        let a0 = c - (nx * centre.x + ny * centre.y);
        let big_a = (radius - a0) * (radius + a0);
        let big_b = -2.0 * t * (sense.sign() * radius + a0);
        let o = pl.at(Point2::new(centre.x + a0 * nx, centre.y + a0 * ny), 0.0);
        let along = pl.dir(-ny, nx);
        let w = pl.dir(nx, ny) * t + pl.up();
        let s = [along.dot(pts[0] - o), along.dot(pts[1] - o)];
        let wl = w.length();
        let focal = big_b.abs() / (4.0 * wl);
        let precision = || TaperError::Unsupported(TaperUnsupported::Seam { between });
        let ([s0, s1], [p0, p1]) = (s, pts);
        let finite = |p: Point3| p.x.is_finite() && p.y.is_finite() && p.z.is_finite();
        if ![a0, big_a, big_b, s0, s1, wl, focal]
            .iter()
            .all(|v| v.is_finite())
            || !finite(o)
            || !finite(p0)
            || !finite(p1)
        {
            return Err(precision());
        }
        let mag = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
        let ends_err = 16.0 * f64::EPSILON * mag(o).max(mag(p0)).max(mag(p1));
        // the parabola, its stored vertex and each end's parameter (from its height, not its
        // `s`: along the needle `h` moves with `s^2 / B`)
        let vertex = o - w * (big_a / big_b);
        let param = |sk: f64, pk: Point3| {
            let hk = w.dot(pk - o) / (wl * wl);
            sk.signum() * (big_a + big_b * hk).max(0.0).sqrt() / (2.0 * focal)
        };
        let (tb, tt) = (param(s0, p0), param(s1, p1));
        let eval_err = |tk: f64| {
            4.0 * f64::EPSILON
                * (2.0 * mag(vertex) + 3.0 * focal * tk * tk + 4.0 * focal * tk.abs())
        };
        let parabola_err = eval_err(tb).max(eval_err(tt)) + ends_err;
        let conditioned = focal > EFF_ZERO && parabola_err.is_finite() && parabola_err <= self.tol;
        if !conditioned {
            let same_branch = s0 * s1 > 0.0;
            let sag = (s1 - s0) * (s1 - s0) / (4.0 * fmath::hypot(s1 + s0, 4.0 * focal));
            if same_branch && sag.is_finite() && sag + 2.0 * ends_err <= self.tol {
                return self.w.line(ends[0], ends[1]);
            }
            return Err(precision());
        }
        let axis = w * (big_b.signum() / wl);
        let frame = Frame::new(vertex, axis.cross(along), axis).ok_or_else(precision)?;
        let par = Parabola::new(frame, Length::from_mm(focal), Sense::Forward)
            .map_err(|_| precision())?;
        // each end's stored point against its vertex, enclosed (not `curve.point`, which
        // rounds as the estimate does): within the zone, or no edge
        let reach = [
            stored_reach(&par, tb, p0, self.tol, parabola_err),
            stored_reach(&par, tt, p1, self.tol, parabola_err),
        ];
        if reach.contains(&Reach::Misses) || tb == tt {
            return Err(missing());
        }
        if reach.contains(&Reach::Unresolved) {
            return Err(precision());
        }
        let curve = Curve::Parabola(par);
        let interval = Extent1d::new(tb.min(tt), tb.max(tt)).ok_or(Defect::Interval)?;
        if tb < tt {
            Ok((self.w.edge(curve, interval, ends)?, Sense::Forward))
        } else {
            Ok((
                self.w.edge(curve, interval, [ends[1], ends[0]])?,
                Sense::Reversed,
            ))
        }
    }

    /// The radical plane of two moving circles, through `at`: `2 (c2 - c1)·x + 2 t
    /// (s1 r1 - s2 r2) h + const = 0`.
    fn radical(&self, pieces: [&PlanPiece; 2], at: Point3) -> Result<Plane, TaperError> {
        let circ = |p: &PlanPiece| match p.carrier {
            PieceCarrier::Circle {
                centre,
                radius,
                sense,
            } => Some((centre, radius, sense.sign())),
            _ => None,
        };
        let (Some((c1, r1, s1)), Some((c2, r2, s2))) = (circ(pieces[0]), circ(pieces[1])) else {
            return Err(TaperError::Defect(TaperDefect::Plan));
        };
        let normal = self.place.dir(2.0 * (c2.x - c1.x), 2.0 * (c2.y - c1.y))
            + self.place.up() * (2.0 * self.slope * (s1 * r1 - s2 * r2));
        let hint = if normal.cross(self.place.z).length() > 1e-3 * normal.length() {
            normal.cross(self.place.z)
        } else {
            self.place.x
        };
        let frame = Frame::new(at, normal, hint).ok_or(Defect::PlaneFrame)?;
        Ok(Plane::new(frame))
    }

    /// The rim edge of `s` at height `h` between `ends` (its start's vertex and its
    /// end's), as the use that runs along the segment.
    fn rim(
        &mut self,
        s: &Segment,
        h: f64,
        [from, to]: [VertexId; 2],
        at: SegmentRef,
    ) -> Result<(EdgeId, Sense), TaperError> {
        match *s {
            Segment::Line { .. } => self.w.line(from, to),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (first, last) = match sense {
                    Sense::Forward => (start, end),
                    Sense::Reversed => (end, start),
                };
                let u = (first.x - centre.x, first.y - centre.y);
                let v = (last.x - centre.x, last.y - centre.y);
                let radius = 0.5 * (fmath::hypot(u.0, u.1) + fmath::hypot(v.0, v.1));
                let mut sweep = fmath::atan2(u.0 * v.1 - u.1 * v.0, u.0 * v.0 + u.1 * v.1);
                if sweep <= 0.0 {
                    sweep += TAU;
                }
                let frame = Frame::new(
                    self.place.at(centre, h),
                    self.place.z,
                    self.place.dir(u.0, u.1),
                )
                .ok_or(Defect::PlaneFrame)?;
                let ends = match sense {
                    Sense::Forward => [from, to],
                    Sense::Reversed => [to, from],
                };
                if let Some(e) = self.cached_arc(ends, centre) {
                    return Ok((e, sense));
                }
                let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
                let interval = Extent1d::new(0.0, sweep).ok_or(Defect::Interval)?;
                let e = self.w.edge(Curve::Circle(circle), interval, ends)?;
                self.arcs
                    .entry((ends[0], ends[1]))
                    .or_default()
                    .push((centre, e));
                Ok((e, sense))
            }
            Segment::Circle {
                centre,
                radius,
                seam,
                sense,
            } => {
                let x = scx_planar::seam_axis(self.place.x, self.place.y, seam);
                let frame = Frame::new(self.place.at(centre, h), self.place.z, x)
                    .ok_or(Defect::PlaneFrame)?;
                if let Some(e) = self.cached_arc([from, from], centre) {
                    return Ok((e, sense));
                }
                let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
                let turn = Extent1d::new(0.0, TAU).ok_or(Defect::Interval)?;
                let e = self.w.edge(Curve::Circle(circle), turn, [from, from])?;
                self.arcs.entry((from, from)).or_default().push((centre, e));
                Ok((e, sense))
            }
            _ => Err(TaperError::Unsupported(TaperUnsupported::GeneralCurve {
                segment: at,
            })),
        }
    }
}

impl Build<'_> {
    /// The arc or circle rim already made between `ends` (counter-clockwise) about `centre`.
    fn cached_arc(&self, ends: [VertexId; 2], centre: Point2) -> Option<EdgeId> {
        let tol = self.tol;
        self.arcs.get(&(ends[0], ends[1])).and_then(|l| {
            l.iter()
                .find(|(c, _)| fmath::hypot(c.x - centre.x, c.y - centre.y) <= tol)
                .map(|(_, e)| *e)
        })
    }
}

/// Where `p` lies along `s`, strictly between its ends (more than `tol` from both) and
/// within `tol` of it: the fraction of a line, the angle turned along an arc. `None` off
/// it, at an end, or on a whole circle (which has no inner vertex).
fn along(s: &Segment, p: Point2, tol: f64) -> Option<f64> {
    let d = |a: Point2, b: Point2| fmath::hypot(a.x - b.x, a.y - b.y);
    if d(p, s.start()) <= tol || d(p, s.end()) <= tol {
        return None;
    }
    match *s {
        Segment::Line { start, end } => {
            let (dx, dy) = (end.x - start.x, end.y - start.y);
            let len2 = dx * dx + dy * dy;
            let t = ((p.x - start.x) * dx + (p.y - start.y) * dy) / len2;
            let foot = Point2::new(start.x + t * dx, start.y + t * dy);
            (t > 0.0 && t < 1.0 && d(foot, p) <= tol).then_some(t)
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = 0.5 * (d(centre, start) + d(centre, end));
            if (d(centre, p) - r).abs() > tol {
                return None;
            }
            let ang = |q: Point2| fmath::atan2(q.y - centre.y, q.x - centre.x);
            let turn = |a: f64| (sense.sign() * (a - ang(start))).rem_euclid(TAU);
            let (t, sweep) = (turn(ang(p)), turn(ang(end)));
            (t > 0.0 && t < sweep).then_some(t)
        }
        _ => None,
    }
}

/// A ring's rim uses at the start and at the top.
type RimUses = (Vec<(EdgeId, Sense)>, Vec<(EdgeId, Sense)>);

/// A circle piece's centre and its radius moved by `d`.
fn moved_circle(p: &PlanPiece, d: f64) -> Result<(Point2, f64), TaperError> {
    match p.carrier {
        PieceCarrier::Circle {
            centre,
            radius,
            sense,
        } => Ok((centre, radius - sense.sign() * d)),
        _ => Err(TaperError::Defect(TaperDefect::Plan)),
    }
}

/// The cone's uv box round two points of a seam, with room for the conic between them:
/// a quarter of their `u` gap and a twentieth of a turn either side, a twentieth of their
/// `v` gap above and below, and never past the apex.
fn cone_extent(cone: &Cone, pts: [Point3; 2]) -> Result<Extent2d, TaperError> {
    let a = cone.invert(pts[0], None).into_foot().at;
    let b = cone.invert(pts[1], None).into_foot().at;
    let bu = b.x + (a.x - b.x).round();
    let (u0, u1) = (a.x.min(bu), a.x.max(bu));
    let (v0, v1) = (a.y.min(b.y), a.y.max(b.y));
    let pu = 0.05 + 0.25 * (u1 - u0);
    let pv = 0.05 * (v1 - v0);
    let apex = cone.pole().v;
    let (mut lo, mut hi) = (v0 - pv, v1 + pv);
    if cone.half_angle() > 0.0 {
        lo = lo.max(apex);
    } else {
        hi = hi.min(apex);
    }
    Extent2d::from_bounds(u0 - pu, lo, u1 + pu, hi).ok_or_else(|| Defect::Interval.into())
}

/// The plane's uv box round two points, grown by their distance apart.
fn plane_extent(plane: &Plane, pts: [Point3; 2]) -> Result<Extent2d, TaperError> {
    let a = plane.invert(pts[0], None).into_foot().at;
    let b = plane.invert(pts[1], None).into_foot().at;
    let grow = fmath::hypot(a.x - b.x, a.y - b.y).max(1.0);
    Extent2d::spanning(a, b)
        .and_then(|e| e.expanded(grow))
        .ok_or_else(|| Defect::Interval.into())
}

/// Where a stored parabola puts an end against its vertex ([`stored_reach`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reach {
    /// certainly within the zone
    Fits,
    /// not certainly within it, nor certainly beyond the zone and the rounding budget
    Unresolved,
    /// certainly beyond the zone and the budget: the curve is not the joint's
    Misses,
}

/// A double-double `a + b`. The renormalisation is a full [`two_sum`](scx_num::eft::two_sum),
/// not `fast_two_sum`: where the high terms cancel, the low sum may outweigh `s`, and no
/// ordering of the two is assumed.
fn dd_add(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let (s, e) = scx_num::eft::two_sum(a.0, b.0);
    scx_num::eft::two_sum(s, e + a.1 + b.1)
}

/// A double-double `a * b`, `b` a double, renormalised by `two_sum` as [`dd_add`].
fn dd_mul(a: (f64, f64), b: f64) -> (f64, f64) {
    let (p, e) = scx_num::eft::two_prod(a.0, b);
    scx_num::eft::two_sum(p, e + a.1 * b)
}

/// How far `par`'s stored point at `t` lies from `p`, enclosed: each coordinate of
/// `V + F t^2 x + 2 F t y - p` from the stored binary64 frame, focal, `t` and `p` in
/// double-double (each step off by at most `2^-104` of its magnitude; `16 * 2^-104`, with
/// `2^-104` as `EPSILON^2`, of the sum of the terms' magnitudes allowed per coordinate, plus
/// `EPSILON` of the residual for its final rounding to a double), then the distance bounded
/// both ways. [`Reach::Fits`] when the upper
/// bound is within `zone`, [`Reach::Misses`] when the lower is beyond `zone + budget`,
/// [`Reach::Unresolved`] between, or for any non-finite number.
fn stored_reach(par: &Parabola, t: f64, p: Point3, zone: f64, budget: f64) -> Reach {
    let fr = par.frame();
    let (v, x, y) = (fr.origin(), *fr.x(), *fr.y());
    let f = par.focal().mm();
    let sy = if par.sense() == Sense::Forward {
        1.0
    } else {
        -1.0
    };
    let ft = scx_num::eft::two_prod(f, t);
    let ft2 = dd_mul(ft, t);
    let ft1 = (2.0 * sy * ft.0, 2.0 * sy * ft.1);
    // 2^-104 (EPSILON^2), above a double-double step's relative error
    let unit = f64::EPSILON * f64::EPSILON;
    let mut hi = 0.0;
    let mut lo = 0.0;
    for (vi, xi, yi, pi) in [
        (v.x, x.x, y.x, p.x),
        (v.y, x.y, y.y, p.y),
        (v.z, x.z, y.z, p.z),
    ] {
        let acc = dd_add(dd_add((vi, 0.0), dd_mul(ft2, xi)), dd_mul(ft1, yi));
        let acc = dd_add(acc, (-pi, 0.0));
        let r = (acc.0 + acc.1).abs();
        let err = 16.0 * unit * (vi.abs() + (ft2.0 * xi).abs() + (ft1.0 * yi).abs() + pi.abs())
            + f64::EPSILON * r;
        hi += (r + err) * (r + err);
        lo += (r - err).max(0.0) * (r - err).max(0.0);
    }
    let (hi, lo) = (
        hi.sqrt() * (1.0 + 4.0 * f64::EPSILON),
        lo.sqrt() * (1.0 - 4.0 * f64::EPSILON),
    );
    if !(hi.is_finite() && lo.is_finite() && zone.is_finite() && budget.is_finite()) {
        Reach::Unresolved
    } else if hi <= zone {
        Reach::Fits
    } else if lo > zone + budget {
        Reach::Misses
    } else {
        Reach::Unresolved
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// PF5937 (t2, 1220zzLZ): the end check certifies, it does not estimate. A parabola of
    /// focal 1 at the origin, its point at `t = 3`, `(9, 6, 0)`, and a vertex off it along z
    /// by a known gap, the budget (the conditioning estimate) 0.8 of the zone: 0.6 zone fits,
    /// 1.4 zone (which `zone + budget` would have passed) is unresolved, 3 zones misses.
    /// t2's far frame (vertex 3.819718634e12 mm out, focal 2.618e-11) puts the end of
    /// parameter 381971863420.5488 at height -0.000236 while `Curve::point` says 0: never fits.
    #[test]
    fn a_stored_parabola_end_is_placed_within_the_zone_or_refused() {
        let zone = 1e-5;
        let fr = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let par = Parabola::new(fr, Length::from_mm(1.0), Sense::Forward).unwrap();
        let at = |gap: f64| Point3::new(9.0, 6.0, gap * zone);
        assert_eq!(
            stored_reach(&par, 3.0, at(0.0), zone, 0.8 * zone),
            Reach::Fits
        );
        assert_eq!(
            stored_reach(&par, 3.0, at(0.6), zone, 0.8 * zone),
            Reach::Fits
        );
        assert_eq!(
            stored_reach(&par, 3.0, at(1.4), zone, 0.8 * zone),
            Reach::Unresolved
        );
        assert_eq!(
            stored_reach(&par, 3.0, at(3.0), zone, 0.8 * zone),
            Reach::Misses
        );
        assert_eq!(
            stored_reach(&par, 3.0, at(f64::NAN), zone, 0.8 * zone),
            Reach::Unresolved
        );
        let far = Frame::new(
            Point3::new(0.0, 0.0, 3_819_718_634_205.488_3),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let par = Parabola::new(
            far,
            Length::from_mm(2.617_993_877_991_494_4e-11),
            Sense::Forward,
        )
        .unwrap();
        let t = 381_971_863_420.548_8;
        let end = Point3::new(-20.0, 0.0, 0.0);
        assert!((Curve::Parabola(par).point(t) - end).length() <= zone);
        assert_ne!(stored_reach(&par, t, end, zone, 0.0), Reach::Fits);
    }
}
