// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09:
// `solidcore-sweep/src/sweep/loft_rails/centerline.rs` (`centerline_crossings`, `frames`,
// `straightened`, `loft_centerline`; #24503).
// Upstream record (verbatim from there): Upstream: none (not in SMLib). A sweep as a skin
// through placed sections is Piegl and Tiller, *The NURBS Book*, 2nd ed., section 10.4; the
// frame is the path's rotation-minimizing frame of [`crate::sweep::stations`] (Wang, Juettler,
// Zheng and Liu, *Computation of rotation minimizing frames*, ACM TOG 27, 2008, 2), in closed
// form on lines and arcs.
// Changes: the sections are matched as the plain loft's ([`Plan`]) in their straightened pose,
// so sections of any segments pair, not only curves that pair as given; the plain loft between
// them is the plain loft's skin there, read in each station's frame; a section's middle is
// the centroid of the area its loop bounds (the plain loft's), not of its curves' length; a
// point is on a plane within the resolution's zone, the rule by which the centerline's pieces
// meet; stations are added wherever a step turns too far, not only where the pin's skin would wind
// the section after it the other way, a rule this skin does not have; the skin's parameters are the plain loft's chord lengths; the body is always a solid.
// Errors are typed.

//! [`loft_centerline`]: a loft that follows a centerline. Between its sections are stations,
//! each the plain loft there carried along the centerline by its rotation-minimising frame,
//! and the skin goes through sections and stations.
//!
//! **The construction.** The centerline is a [`Centerline`] of lines, arcs and NURBS curves meeting
//! tangent. Each section's plane meets it at a fraction `u_i` of its arc length:
//! where the plane meets it more than once (the two ends of a U bend lie in one plane), at
//! the crossing nearest the section's middle ([`centerline_crossings`]). The fractions run one
//! way from the first section to the last. At a fraction `u` the path has its point `C(u)` and
//! the rotation `R(u)` its rotation-minimising frame has turned through since the start. Section `i` is moved to its **straightened** pose `X -> P + T s_i + R(u_i)^T
//! (X - C(u_i))` ([`straightened`]), `P` and `T` the path's start and unit tangent there and
//! `s_i = u_i L` the arc length to its crossing: where it would lie were the centerline pulled
//! straight. There the sections stand one after another along `T`, as a plain loft's do, and
//! are matched and skinned as the plain loft ([`loft`](super::loft)) at the parameters
//! `(u_i - u_0) / (u_n - u_0)`, of degree `min(3, sections - 1)`. The station at `u` is that
//! skin's row there put back by `X -> C(u) + R(u) (X - P - T L u)`. So:
//! - at a section the station is the section itself: the sections and the caps stay as given;
//! - where the sections are square to the centerline every station is too; a section that
//!   leans keeps its lean in its own frame, and the lean goes over into the next one's;
//! - along a straight centerline `R` is the identity and `C` is linear: the plain loft.
//!
//! Each map is rigid, and a rigid move of a rational curve moves its control points and keeps
//! its weights, so every station is an exact curve.
//!
//! **Where the stations go.** Each span between two sections gets as many stations as the
//! sweep's convention puts on that stretch of the path ([`spaced`]: one per degree of the
//! tangent's turn, at least 16 on the whole path), at least one, evenly between the sections.
//! A bend much shorter than that even step gets stations of its own: a step along which the
//! tangent turns by more than ten degrees is halved until none is left, stations standing on the
//! joints of the centerline's pieces between those sections ([`stations_between`]). The
//! skin through sections on both sides of a hairpin and none inside would cut the bend off.
//! The skin is the cubic interpolation through sections and stations at their chord lengths;
//! its distance from the stations' law between them is not certified (as for a sweep's skin).
//!
//! **Refused**, naming why: fewer than two sections; a centerline with a corner
//! ([`LoftRefusal::CenterlineCorner`]) or a helix piece ([`FrameError::HelixCrossing`]); a
//! section's plane the centerline does not meet ([`LoftRefusal::CenterlineMissesPlane`]), or
//! meets at two crossings as near the section's middle as each other
//! ([`LoftRefusal::CenterlineTie`]); crossings that do not run one way
//! ([`LoftRefusal::CenterlineOrder`]); the plain loft's refusals for the straightened sections.
//!
//! [`FrameError::HelixCrossing`]: crate::FrameError::HelixCrossing

mod along;

use scx_brep::op::Cx;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::Segment;

use super::build::{Loft, LoftCertificate, LoftFaces, Plan};
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::grid::Flat;
use super::rules::LoftRules;
use super::section::{Section, middle};
use super::slab::skinned;
use crate::Made;
use crate::error::{Defect, MakeError};
use crate::frames::Station;
use crate::sweep::spaced;
use along::Reached;
pub use along::{Centerline, CenterlinePiece};

/// A section's plane and its middle, a point of the plane: where the plane meets the
/// centerline more than once, the section is at the crossing nearest its middle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CenterlinePlane {
    /// The plane and its coordinates.
    pub frame: Frame,
    /// The section's middle.
    pub middle: Point3,
}

/// The fraction of `centerline`'s arc length at which each of `planes` (in the sections'
/// order: a section's middle and its plane's normal) meets it; a plane met more than once at
/// the crossing nearest the middle.
///
/// The work is one search of the centerline per plane, and one station per crossing where a
/// plane is met more than once.
///
/// # Errors
///
/// [`MakeError::Loft`] refused for a centerline with a corner, a plane it does not meet or
/// meets at two crossings as near the middle as each other (within `res`'s zone), and
/// crossings that do not run one way; [`MakeError::Refused`] with the path's
/// [`FrameError`](crate::FrameError) for a helix piece or a piece in a plane; `budget`'s and
/// `stop`'s, which a spline's search is held to.
pub fn centerline_crossings(
    centerline: &Centerline,
    planes: &[(Point3, UnitVec3)],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, MakeError> {
    if let Some(&fraction) = centerline.corners().first() {
        return Err(refused(LoftRefusal::CenterlineCorner { fraction }));
    }
    let mut out = Vec::with_capacity(planes.len());
    for (section, &(middle, normal)) in planes.iter().enumerate() {
        let met = centerline.plane_crossings(middle, normal, res, budget, stop)?;
        if let [u] = *met.as_slice() {
            out.push(u);
            continue;
        }
        if met.is_empty() {
            return Err(refused(LoftRefusal::CenterlineMissesPlane { section }));
        }
        // the crossing nearest the section's middle, and the next nearest
        let mut by_distance: Vec<(f64, f64)> = at(centerline, &met)?
            .iter()
            .zip(&met)
            .map(|(s, &u)| (s.at.distance(middle), u))
            .collect();
        by_distance.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (Some(&(nearest, u)), Some(&(next, _))) = (by_distance.first(), by_distance.get(1))
        else {
            return Err(refused(LoftRefusal::CenterlineMissesPlane { section }));
        };
        if next - nearest <= res.zone().mm() {
            return Err(refused(LoftRefusal::CenterlineTie { section }));
        }
        out.push(u);
    }
    let rising = out.windows(2).all(|w| matches!(*w, [a, b] if a < b));
    let falling = out.windows(2).all(|w| matches!(*w, [a, b] if a > b));
    if !rising && !falling {
        return Err(refused(LoftRefusal::CenterlineOrder));
    }
    Ok(out)
}

/// The share of a rail's size within which [`rail_through_middles`] takes a crossing to be on a
/// section's plane, or a point on its outline: the pin's `Tolerance::Relative(1e-4)`.
const MIDDLES_SHARE: f64 = 1e-4;
/// The least such tolerance, mm: the pin's `RELATIVE_TOLERANCE_FLOOR`.
const MIDDLES_FLOOR: f64 = 1e-6;

/// Whether the polyline `rail` runs through the middle of every one of `sections` (in the
/// loft's order) rather than along their outlines (the pin's `rail_through_middles`, #28061):
/// from one of its ends it crosses each section's plane in turn, each after the last, at a point
/// inside the section's loop and more than a tolerance from it: [`MIDDLES_SHARE`] of the rail's
/// size (its box's diagonal), at least [`MIDDLES_FLOOR`]. Such a rail touches no section, so
/// it cannot guide a loft ([`loft_guided`](super::loft_guided)); it is the loft's centerline
/// ([`loft_centerline`]), a curve from the middle of the first section to the middle of the
/// last.
///
/// A crossing is where a piece of the rail changes side of the plane, or ends within the
/// tolerance of it; the rail's first point counts where it lies on the first plane. Inside is
/// the loop's winding number about the point, not 0 ([`scx_planar::loop_winding`]).
///
/// `false` for fewer than two sections or two points, a point not finite, a winding not
/// decided there, and a loop with a free-form segment (the pin's rule: its distance has no
/// closed form, so the rail is left a guide rail).
#[must_use]
pub fn rail_through_middles(sections: &[Section], rail: &[Point3]) -> bool {
    if sections.len() < 2 || rail.len() < 2 || !rail.iter().all(|p| p.is_finite()) {
        return false;
    }
    let Some(&start) = rail.first() else {
        return false;
    };
    let (lo, hi) = rail.iter().fold((start, start), |(lo, hi), p| {
        (
            Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
            Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
        )
    });
    let tol = ((hi - lo).length() * MIDDLES_SHARE).max(MIDDLES_FLOOR);
    if sections
        .iter()
        .any(|s| s.segments.iter().any(Segment::is_general))
    {
        return false;
    }
    let through = |points: &[Point3]| {
        // The crossing walked to so far: the rail's piece and the fraction along it.
        let mut cursor = (0usize, 0.0f64);
        sections.iter().all(|s| {
            let (origin, n) = (s.frame.origin(), Vec3::from(s.frame.z()));
            let side = |q: Point3| (q - origin).dot(n);
            let mut hit = None;
            for (i, w) in points.windows(2).enumerate().skip(cursor.0) {
                let &[a, b] = w else { continue };
                let (fa, fb) = (side(a), side(b));
                let from = if i == cursor.0 { cursor.1 } else { 0.0 };
                let t = if i == 0 && from == 0.0 && fa.abs() <= tol {
                    0.0
                } else if fb.abs() <= tol {
                    1.0
                } else if fa * fb < 0.0 {
                    fa / (fa - fb)
                } else {
                    continue;
                };
                if t > from || (i == 0 && t == 0.0 && cursor == (0, 0.0)) {
                    hit = Some((i, t, a + (b - a) * t));
                    break;
                }
            }
            let Some((i, t, at)) = hit else { return false };
            cursor = (i, t);
            let d = at - origin;
            let p = Point2::new(d.dot(s.frame.x().into()), d.dot(s.frame.y().into()));
            let near = s
                .segments
                .iter()
                .map(|g| g.distance_to(p))
                .try_fold(f64::INFINITY, |m, d| d.map(|d| m.min(d)));
            // (the winding is read only off the loop, as it is defined)
            near.is_some_and(|d| d > tol)
                && scx_planar::loop_winding(&s.segments, p).is_some_and(|w| w != 0)
        })
    };
    through(rail) || through(&rail.iter().rev().copied().collect::<Vec<_>>())
}

/// `planes` as they would lie were `centerline` pulled straight (the [module](self)'s map), each
/// with its middle moved with it.
///
/// # Errors
///
/// As [`centerline_crossings`].
pub fn straightened(
    centerline: &Centerline,
    planes: &[CenterlinePlane],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CenterlinePlane>, MakeError> {
    let given: Vec<(Point3, UnitVec3)> = planes.iter().map(|p| (p.middle, p.frame.z())).collect();
    let crossings = centerline_crossings(centerline, &given, res, budget, stop)?;
    let line = Line::of(centerline)?;
    let stations = at(centerline, &crossings)?;
    planes
        .iter()
        .zip(&crossings)
        .zip(&stations)
        .map(|((p, &u), s)| {
            let back = s.turn.inverse();
            let moved = |x: Point3| line.at(u) + back.apply(x - s.at);
            let origin = moved(p.frame.origin());
            let (x, z) = (back.apply(*p.frame.x()), back.apply(*p.frame.z()));
            // A sampled turn's axes are made unit and square; a path's are, and kept bit for bit.
            let frame = if centerline.is_sampled() {
                Frame::new(origin, z, x)
            } else {
                Frame::from_axes(origin, x, z).ok()
            }
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
            Ok(CenterlinePlane {
                frame,
                middle: moved(p.middle),
            })
        })
        .collect()
}

/// The solid lofted through `sections` (two or more, in order) that follows `centerline`, its
/// skin cubic through the sections and the stations between them (the [module](self)'s
/// construction). A [`Path`](crate::Path) is a centerline as it is.
///
/// The work is the plain loft's on the straightened sections, one station per degree the
/// centerline's tangent turns (at least one per span), and the skin through every wire.
///
/// # Errors
///
/// [`MakeError::Loft`] for the refusals the [module](self) names and the plain loft's own;
/// [`MakeError::Refused`] with the path's [`FrameError`](crate::FrameError) for a helix piece
/// or a piece lying in a section's plane.
pub fn loft_centerline(
    sections: &[Section],
    centerline: impl Into<Centerline>,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    loft_centerline_by(sections, centerline, LoftRules::as_saved(), cx)
}

/// [`loft_centerline`] by `rules`, whose [`LoftRules::weighted_spacing`] spaces its sections and
/// stations.
///
/// # Errors
///
/// As [`loft_centerline`].
pub fn loft_centerline_by(
    sections: &[Section],
    centerline: impl Into<Centerline>,
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    rules.check()?;
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = loft_centerline_within(sections, &centerline.into(), rules, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// The open sheet [`loft_centerline`] closes into its solid: the same walls through `sections`
/// along `centerline`, with no caps (the pin's `loft_centerline` without `cap`). The faces are
/// the walls; `start` and `end` are `None`.
///
/// # Errors
///
/// As [`loft_centerline`].
pub fn loft_centerline_sheet(
    sections: &[Section],
    centerline: impl Into<Centerline>,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    loft_centerline_sheet_by(sections, centerline, LoftRules::as_saved(), cx)
}

/// [`loft_centerline_sheet`] by `rules`, as [`loft_centerline_by`].
///
/// # Errors
///
/// As [`loft_centerline`].
pub fn loft_centerline_sheet_by(
    sections: &[Section],
    centerline: impl Into<Centerline>,
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    rules.check()?;
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = skin_along(sections, &centerline.into(), rules, cx, &mut budget).and_then(|s| {
        let (body, walls, cuts) = s.plan.sheet(cx, &s.surface)?;
        if let Some(owed) = cuts.owed {
            cx.scratch.owe(owed, None);
        }
        Ok(Made {
            body,
            faces: LoftFaces {
                start: None,
                end: None,
                walls,
                sources: cuts.sources(&s.plan.sources),
                // A sheet's walls never collapse (Flat::Skin).
                collapsed: Vec::new(),
                certificate: s.certificate,
                warnings: s.plan.warnings,
            },
        })
    });
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// [`loft_centerline`] under the caller's `budget`.
fn loft_centerline_within(
    sections: &[Section],
    centerline: &Centerline,
    rules: LoftRules,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let s = skin_along(sections, centerline, rules, cx, budget)?;
    let (body, faces) = s.plan.body(cx, &s.surface, Flat::Skin)?;
    if let Some(owed) = faces.cuts.owed {
        cx.scratch.owe(owed, None);
    }
    Ok(Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            sources: faces.sources(&s.plan.sources),
            walls: faces.walls,
            collapsed: faces.collapsed,
            certificate: s.certificate,
            warnings: s.plan.warnings,
        },
    })
}

/// The plan and skin of a loft through `sections` along `centerline` (the [module](self)'s
/// construction), its caps' planes back where the sections were given.
fn skin_along(
    sections: &[Section],
    centerline: &Centerline,
    rules: LoftRules,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Skin, MakeError> {
    let doc = *cx.doc;
    let stop = cx.stop;
    let res = doc.resolution();
    let zone = res.zone().mm();
    if sections.len() < 2 {
        return Err(refused(LoftRefusal::TooFewSections {
            count: sections.len(),
        }));
    }
    let planes: Vec<CenterlinePlane> = sections
        .iter()
        .enumerate()
        .map(|(k, s)| {
            Ok(CenterlinePlane {
                frame: s.frame,
                middle: middle(k, s, zone)?,
            })
        })
        .collect::<Result<_, LoftError>>()?;
    let moved = straightened(centerline, &planes, res, budget, stop)?;
    let given: Vec<(Point3, UnitVec3)> = planes.iter().map(|p| (p.middle, p.frame.z())).collect();
    let crossings = centerline_crossings(centerline, &given, res, budget, stop)?;
    let (Some(&first), Some(&last)) = (crossings.first(), crossings.last()) else {
        return Err(LoftError::Defect(LoftDefect::Matching).into());
    };
    let straight: Vec<Section> = sections
        .iter()
        .zip(&moved)
        .map(|(s, m)| Section {
            frame: m.frame,
            ..s.clone()
        })
        .collect();
    let mut plan = Plan::new(&straight, &Loft::new(rules), doc, budget, stop)?;
    plan.owe(cx);
    let along: Vec<f64> = crossings
        .iter()
        .map(|u| (u - first) / (last - first))
        .collect();
    let plain = plan.skin(&plan.curves, &along, &[])?;
    // the stations' fractions, span by span: as many as the sweep's convention puts there
    let dense = spaced(centerline.tangent_turn(), 0, centerline.joints());
    if centerline.is_sampled() {
        cx.scratch.owe(Owed::SpineFrame, None);
    }
    let mut retried = centerline.is_retried();
    let line = Line::of(centerline)?;
    let section_at = at(centerline, &crossings)?;
    // the wires in order: each section back where it was given, then its span's stations
    let mut wires: Vec<NurbsCurve<3>> = Vec::new();
    for (i, (&a, s)) in crossings.iter().zip(&section_at).enumerate() {
        stop.check()?;
        let section = plan
            .curves
            .curve(i)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        wires.push(placed(&section, |x| s.at + s.turn.apply(x - line.at(a)))?);
        let Some(&b) = crossings.get(i + 1) else {
            break;
        };
        let (lo, hi) = (a.min(b), a.max(b));
        let n = dense.iter().filter(|&&g| lo < g && g < hi).count().max(1);
        let (between, again) = stations_between(centerline, i, [a, b], n, stop)?;
        retried |= again;
        for (u, s) in between {
            let row = plain
                .surface
                .iso(ParamAxis::V, (u - first) / (last - first))
                .map_err(LoftError::from)?;
            wires.push(placed(&row, |x| s.at + s.turn.apply(x - line.at(u)))?);
        }
    }
    if retried {
        cx.scratch.owe(Owed::PinRetry, None);
    }
    // the caps' planes back where they were given
    for ((p, s), &u) in plan.placed.iter_mut().zip(&section_at).zip(&crossings) {
        p.origin = s.at + s.turn.apply(p.origin - line.at(u));
        p.a = s.turn.apply(p.a);
        p.s = s.turn.apply(p.s);
        p.n = s.turn.apply(p.n);
    }
    let compatible = CompatibleCurves::from_curves(&wires).map_err(LoftError::from)?;
    // Its sections are in no planes: nothing is placed by height, and nothing owed.
    let ((_, skin, _), _) = skinned(
        &compatible,
        None,
        true,
        rules,
        zone,
        |v| plan.skin(&compatible, v, &[]),
        None,
        budget,
        stop,
    )?;
    Ok(Skin {
        plan,
        surface: skin.surface,
        certificate: LoftCertificate {
            through: skin.through,
            wires: wires.len(),
            spans: Vec::new(),
            held: Vec::new(),
            limited: None,
        },
    })
}

/// The most the tangent turns from one station to the next: 10 degrees (the pin's `MOST_TURN`).
const MOST_TURN: f64 = core::f64::consts::PI / 18.0;

/// The most times an even step is halved for a bend: a millionth of the step is left (the pin's).
const MOST_HALVINGS: u32 = 20;

/// The most times a step is halved in all, so also for the step beside it alone: from two even steps
/// down to twice the shortest a joint and [`MOST_HALVINGS`] leave.
const MOST_SPLITS: u32 = 2 * MOST_HALVINGS + 2;

/// The longest a step may be against the one beside it: twice, and the rounding of a halving.
const MOST_RATIO: f64 = 2.0 + 1e-6;

/// The stations between sections `span` and `span + 1`, which are at the fractions `a` and `b`, each
/// with its fraction: `n`, evenly spaced; then each step along which the tangent turns by more than
/// [`MOST_TURN`] is halved until none is left, and so is a step more than twice as long as
/// one beside it, so the skin's parameters do not jump at the bend (the pin's
/// `stations_in_bends`). Before the halving, and only where a step turns too far, a station is moved
/// onto each joint of the centerline's pieces: a joint inside a step is where the skin strays most.
/// The turn is what the tangent goes through on the way, so a step that ends as it began, round a
/// small loop, is seen. The stations are distinct and in order between `a` and `b`; where no number is
/// left between two of them for a halving, or a step is to be halved more than [`MOST_SPLITS`] times,
/// the span is refused ([`LoftRefusal::CenterlineSpacing`]). Also whether the frame of one of them, or of either section, owes the pin's
/// retry.
fn stations_between(
    centerline: &Centerline,
    span: usize,
    [a, b]: [f64; 2],
    n: usize,
    stop: &Stop,
) -> Result<(Vec<(f64, Station)>, bool), MakeError> {
    // Each step: the fraction it ends at, the station there, how often it was halved.
    let mut steps: Vec<(f64, Reached, u32)> = Vec::with_capacity(n + 1);
    for j in 1..=n {
        let u = a + (b - a) * (j as f64 / (n + 1) as f64);
        steps.push((u, centerline.turned_at(u)?, 0));
    }
    steps.push((b, centerline.turned_at(b)?, 0));
    let at_start = centerline.turned_at(a)?;
    let start = (a, at_start.turned);
    let mut from = at_start.turned;
    let turns = steps.iter().any(|(_, s, _)| {
        let too_far = (s.turned - from).abs() > MOST_TURN;
        from = s.turned;
        too_far
    });
    if turns {
        // The curvature jumps at a joint: the nearest station that is not on one already moves there.
        let mut on: Vec<f64> = vec![a, b];
        let least = (b - a).abs() / (n + 1) as f64 / f64::from(1_u32 << MOST_HALVINGS);
        for u in centerline.joints() {
            let next = steps.partition_point(|s| (s.0 - u) * (b - a) < 0.0);
            let inside = (u - a) * (b - a) > 0.0 && next < steps.len();
            if !inside || on.iter().any(|at| (at - u).abs() <= least) {
                continue;
            }
            let here = (u, centerline.turned_at(u)?, 0);
            let free = [Some(next), next.checked_sub(1)].into_iter().flatten();
            let nearest = free
                .filter_map(|i| Some((i, steps.get(i)?.0)))
                .filter(|(_, at)| !on.contains(at))
                .min_by(|p, q| (p.1 - u).abs().total_cmp(&(q.1 - u).abs()));
            match nearest.and_then(|(i, _)| steps.get_mut(i)) {
                Some(step) => *step = here,
                None => steps.insert(next, here),
            }
            on.push(u);
        }
    }
    let no_room = || refused(LoftRefusal::CenterlineSpacing { span });
    let mut last = a;
    for &(u, ..) in &steps {
        if (u - last) * (b - a).signum() <= 0.0 {
            return Err(no_room());
        }
        last = u;
    }
    loop {
        stop.check()?;
        let mut from = start;
        let mut before = None;
        let mut next = Vec::with_capacity(steps.len());
        for (i, &(u, station, halved)) in steps.iter().enumerate() {
            let long = (u - from.0).abs();
            let after = steps.get(i + 1).map(|s| (s.0 - u).abs());
            let beside = [before, after]
                .into_iter()
                .flatten()
                .any(|other| long > MOST_RATIO * other);
            let turns = (station.turned - from.1).abs() > MOST_TURN;
            if turns && halved >= MOST_HALVINGS {
                return Err(refused(LoftRefusal::CenterlineBend { span }));
            }
            if turns || beside {
                let middle = halfway(from.0, u).filter(|_| halved < MOST_SPLITS);
                let middle = middle.ok_or_else(no_room)?;
                next.push((middle, centerline.turned_at(middle)?, halved + 1));
                next.push((u, station, halved + 1));
            } else {
                next.push((u, station, halved));
            }
            before = Some(long);
            from = (u, station.turned);
        }
        let done = next.len() == steps.len();
        steps = next;
        if done {
            break;
        }
    }
    let retried = at_start.retried || steps.iter().any(|(_, s, _)| s.retried);
    steps.pop();
    let between = steps.into_iter().map(|(u, s, _)| (u, s.station));
    Ok((between.collect(), retried))
}

/// The number halfway between `p` and `q`, where one is strictly between them.
fn halfway(p: f64, q: f64) -> Option<f64> {
    let middle = 0.5 * (p + q);
    (p.min(q) < middle && middle < p.max(q)).then_some(middle)
}

/// A centerline loft's plan with its caps' planes back where they were given, its skin and
/// what is proved of it.
struct Skin {
    plan: Plan,
    surface: NurbsSurface<3>,
    certificate: LoftCertificate,
}

/// The centerline pulled straight: its start `P` and unit tangent `T` there, and its length.
struct Line {
    start: Point3,
    tangent: Vec3,
    length: f64,
}

impl Line {
    fn of(path: &Centerline) -> Result<Self, MakeError> {
        let s = path.at(0.0)?;
        Ok(Self {
            start: s.at,
            tangent: s.tangent.as_vec(),
            length: path.length(),
        })
    }

    /// The point at the fraction `u` of the length.
    fn at(&self, u: f64) -> Point3 {
        self.start + self.tangent * (u * self.length)
    }
}

/// The centerline's stations at the fractions `us`.
fn at(path: &Centerline, us: &[f64]) -> Result<Vec<Station>, MakeError> {
    us.iter().map(|&u| path.at(u)).collect()
}

/// `c` with every control point moved by `to`, its weights kept.
fn placed(c: &NurbsCurve<3>, to: impl Fn(Point3) -> Point3) -> Result<NurbsCurve<3>, LoftError> {
    super::runs::moved(c, |k| {
        c.points()
            .get(k)
            .map(|&p| to(Point3::new(p[0], p[1], p[2])))
    })
}

fn refused(r: LoftRefusal) -> MakeError {
    LoftError::Refused(r).into()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// Two sections one number apart along a line leave no station between them, and two numbers
    /// apart just one, either way round: refused by the span or given, never split for ever.
    #[test]
    fn sections_with_no_number_between_them_are_refused() {
        let line = CenterlinePiece::Path(crate::Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(100.0, 0.0, 0.0),
        });
        let res = scx_brep::Document::default().resolution();
        let stop = Stop::new();
        let line = Centerline::new(&[line], res, &mut Budget::unlimited(), &stop).unwrap();
        let (a, next) = (0.5_f64, 0.5_f64.next_up());
        for ends in [[a, next], [next, a]] {
            for n in [1, 2, 16] {
                let got = stations_between(&line, 3, ends, n, &stop);
                assert!(
                    matches!(
                        got,
                        Err(MakeError::Loft(LoftError::Refused(
                            LoftRefusal::CenterlineSpacing { span: 3 }
                        )))
                    ),
                    "{n} from {ends:?}"
                );
            }
        }
        let after = next.next_up();
        assert_eq!(
            [halfway(a, next), halfway(next, a), halfway(a, a)],
            [None; 3]
        );
        assert_eq!([halfway(a, after), halfway(after, a)], [Some(next); 2]);
        for ends in [[a, after], [after, a]] {
            let (got, _) = stations_between(&line, 3, ends, 1, &stop).unwrap();
            let at: Vec<f64> = got.iter().map(|s| s.0).collect();
            assert_eq!(at, [next], "{ends:?}");
            assert!(stations_between(&line, 3, ends, 2, &stop).is_err());
        }
    }
}
