// Written for solidcorex. Apache-2.0.
//! A plain sweep through a corner next to an arc piece (SolidCraft's `smlib_sweeps::cornered`,
//! with `corner_mitre_lead` and `mitre_cutter`; kernel-crate audit KC-3).
//!
//! At a corner between two lines the walls meet on the mitre in closed form ([`walls`]). Next
//! to an arc piece the mitre plane cuts the arc's walls (a cone, sphere or torus) in curves
//! that are not conics, so the walls cannot be built to meet there. Such a path is decided up
//! front ([`takes`]) and swept as SolidCraft sweeps every cornered path:
//!
//! - **Runs.** The path is cut at each corner next to an arc piece (a closed path also at its
//!   closing corner when an arc piece meets it there). Corners between lines stay inside a run
//!   and keep their closed-form mitres. A closed path not cut where it closes runs its last
//!   run on through its start into its first. A closed path whose profile reaches past a
//!   bend's axis is cut at every corner, as SolidCraft's `sweep_from_start` cuts it into its
//!   smooth runs, and each run reaching past a bend is swept apart there (module `bent`,
//!   SolidCraft's `swept_run`, PF3072): round the path the by-sides route alone would leave the
//!   corners at its start unmitred ([`bent_runs`]).
//! - **Leads.** Each run is swept on straight past each of its cut corners, along its tangent
//!   there, far enough that every point of the section reaches the corner's mitre plane (the
//!   plane through the joint halving the corner): a section point standing `a` on the far
//!   side of the plane needs `a / cos(angle / 2)` ([`lead`]).
//! - **Cuts.** Each run is trimmed at each of its cut corners by the mitre (PF3469, Brett
//!   12-13: sweeps build the mitre-trimmed body at sharp path corners, as the pin and
//!   SolidCraft do): everything past the mitre plane in SolidCraft's box, fitted in the
//!   corner's frame round the section swept over the lead and back across to the plane
//!   ([`Section::cutter`], `mitre_cutter`, #13543 and #23185), its face on the plane
//!   extruded along the corner's axis ([`Section::lead_cutter`] taking it whole). That
//!   takes the run's own piece's sweep past the plane on the corner's inner side too: next
//!   to an arc the body is the mitre's, not the swept points' union (SolidCraft's
//!   `non_coplanar_arc_corner_trims_cleanly_along_corner_axis`). Past a half turn an arc
//!   comes back round into its lead's strip, and the cutter is kept short of the arc's far
//!   end where the arc sweeps every point the lead holds beyond it
//!   ([`Section::short_of_far_end`], PF3571), and every mitre's cut next to an
//!   arc turning in the corner's own plane is kept to the joint's half of that arc
//!   ([`Section::joint_half`]), so there a mitre takes nothing of the run's far side. A run going on through a corner past the one it is cut at keeps each mitre's
//!   cut to its own piece's side of the plane halving that joint (`kept_to`, sweep-review-1
//!   FIX 1): the box's face on one mitre plane reaches across the next mitre into the other
//!   piece's sweep (the sector's arc ends' mitres past its apex); a piece split by where a
//!   closed path starts (two lines, or two arcs of one circle, `one_piece`) is one piece
//!   here. Where a corner's mitre line misses the circle the section's nearest point sweeps
//!   about an arc of more than a half turn, the section reaches that arc's axis, or a mitre
//!   cut would reach a third piece's sweep where that piece keeps it (on its side of its own
//!   ends' planes, by more than a touch), the mitre does not say how far it cuts. The cutter
//!   only rules such a piece out: whether it is reached is the section's own answer against
//!   the mitre plane ([`super::touch`], PF6845: a disc on a line and a bend, mitred at the
//!   bend's far end about an axis along the line, reaches the line from a diameter of
//!   `sqrt 2` bend radii, not from where the box's padding does), and a piece past the cut
//!   corner at the run's other end is asked too, where the cutter cannot be kept to that
//!   corner's plane (PF6806: a kink of 2.3e-5 rad between the line and the bend). Then that
//!   corner keeps its leads' parts past the plane, the swept points and its outer wedge,
//!   decided before any sweep and named by a `CornerNotMitred` warning
//!   ([`Section::mitre_misses_inner_circle`], PF3722). The route is decided before any run
//!   is swept from the lead's part past the plane alone (past the plane square to it at the
//!   joint and within the section's reach across it): where that meets the run's own other
//!   pieces' sweep (a line's band on its own side of its two ends' planes, or an arc's
//!   annulus sectors), every run of the sweep but
//!   one swept by sides is cut by the plain boxes (main's answer, as it was, with no mitre
//!   cut and so no warning), or refused `TightArc` where the hit is a turning arc's own. But
//!   where a run's two leads lie side by side past corners whose mitre is undefined, each
//!   lead is swept alone, a part of its own cut by its cutter alone, and the run ends square
//!   at both corners (PF3440, PF3954: the arc's two leads of the 295 degree sector cross in
//!   its gap, so swept with the arc they make one body overlapping itself). Where those
//!   leads cross past defined mitres, they are swept alone too, each cut by its cutter, and
//!   the run by each mitre's cut, where some run's boxes would take a lead's part up to
//!   its mitre (PF4040: the sector past 285 degrees under a bar mitred at its arc's
//!   corners; the boxes took each corner's wedge from the other). A run
//!   swept by sides (module `bent`) is cut by the mitre where its cut is defined, as the
//!   pin's `cornered` cuts every run by its `mitre_cutter` box (PF4369), its arc's sweep past
//!   the axis held half a turn on in the hulls that decide it; elsewhere by its leads' parts
//!   alone, the swept points' union at its corners, with no warning; where one lead's part
//!   would reach the other
//!   lead's kept corner or the run's own other line pieces (a bar wider than the piece
//!   between the run's corners), each of its leads is swept alone and cut by its own part
//!   alone, the run ending square at both corners (PF3414). All of a run's other cutters
//!   are subtracted in one Boolean.
//! - **Union.** The cut runs are united neighbours first, in a balanced tree (SolidCraft's
//!   `joined_runs`), each meeting the next across its mitre plane.
//!
//! The walls are named through the cuts and the union ([`SweepFaces::walls`], by given
//! piece); a lead's walls are not a piece's: what is left of them is named by corner
//! ([`SweepFaces::corners`], PF1706), as are an open chain's gap fills. A wall the cuts or
//! the union leave no face of is [`Unsupported::CornerWallLost`], but where the geometry says
//! up front it lies inside the body, and then it is [`Wall::Buried`]: on a line whose mitres
//! meet inside the section, where it lies past both mitre planes, inside the neighbouring
//! runs; on a piece of a Region's run cut by a mitre where the wall's swept strip, clipped to
//! the piece's own side of its two ends' mitre or joint planes, is empty (`behind_walls`: a
//! line's parallelogram, an arc's sweep through its own half of each end); on a piece of a run
//! a corner's mitre leaves to its union, inside the swept points the neighbour holds. A wall
//! lost elsewhere keeps the refusal (sweep-review-1 FIX 1: burying every lost wall built a
//! short body without one).
//!
//! **Mitres that meet** (PF3073). The walls build a corner between two lines in closed form
//! but refuse a line too short for its two mitres ([`Refusal::MitresMeet`]: the mitre planes
//! meet inside the section). SolidCraft's `cornered` sweeps such a path as any other: each
//! run on past its corners, cut back and united, so round a closed path whose sides meet the
//! union fills what they meet round. Such a path is decided up front from the section's reach
//! ([`walls::mitres_meet`], the walls' own test) and the corners of each such line are cut
//! ([`takes_region`]).
//!
//! **On an axis.** On the routes above (lines whose mitres meet, a path swept in its smooth
//! runs) a section reaching to within the corner band of an arc piece's axis (neither short
//! of it nor past it by more than the band) is refused [`Refusal::TightArc`] before any run
//! is built ([`bent::on_axis`]): the walls turn a vertex or edge there about the axis in
//! place, these cut runs do not (sweep-review-5 FIX 1). A path cut only at its corners next
//! to an arc piece is not refused there (PF3537 open).
//!
//! **Sheets** (an open chain's walls, [`sweep_open`](crate::sweep_open), KC-18; SolidCraft's
//! `sweep_sheet` through its `cornered`). The runs, leads and cutter boxes are the solid's.
//! Each run's sheet is trimmed by each box's face on its mitre plane
//! ([`scx_boolean::trim`]), keeping what a point of the run's own walls picks (the chain's
//! first segment's middle halfway along the run, where that is clear of the mitres), and the cut
//! runs are stitched
//! ([`scx_stitch::stitch`]). Two runs meet on one curve of the plane only where every point
//! of the section at the corner reaches the plane along a line or a lead on both sides: a
//! point short of the plane does (both runs' leads), one past it reaches it on each run's
//! piece at the corner, so next to an arc piece it lands elsewhere on each side (by about the
//! square of its reach past the plane over the arc's radius). That is decided up front from
//! the section's reach across the plane ([`meets`]); where the runs part, the gap between
//! their cuts is filled with faces of the mitre plane copying their cut edges ([`gap`],
//! PF1536, the 12-06 ruling: never sewn over a gap), as the solid's union does. SolidCraft
//! cuts with whole planes and sews at ten times the record's tolerance, joining edges that
//! lie apart (docs/12 `sheet-arc-corner-sewn-over`). An edge the stitch leaves open on a
//! mitre is [`Unsupported::CornerSeamOpen`]. A chain tilted from the path at its start
//! (kc-make7, [`walls::tilted`]) is carried rigidly: each run swept tilted from its carried
//! section, its sections at the joint on the two sides turned through the corner, so each
//! side's reach across the plane is its own section's ([`meets`]) and the gap is taken on the
//! arc's side ([`gap`]). A tilted solid's region is still refused [`Refusal::Placement`].
//!
//! The mitre between an arc's run and the next is the Booleans' plane-surface curve, not a
//! closed form: exactly as exact as the Boolean's intersection curve. What is not checked:
//! two mitre planes of one run meeting inside its section (a run shorter than its mitres),
//! which SolidCraft does not check either.

use std::collections::BTreeMap;

use scx_boolean::{
    BooleanError, BooleanOp, Fact, Incidences, boolean_all, boolean_given_with, trim,
};
use scx_brep::op::MergeFaces;
use scx_brep::op::{Cx, Warning, WarningKind};
use scx_brep::{Absent, Brep, Changes, Entity, FaceId, Operand, Origin, VertexId};
use scx_num::budget::{Budget, Stopped};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Region, RegionOp, Segment};
use scx_stitch::{StitchError, Want, stitch};
use scx_surface::Surface;

use super::bent;
use super::ends::{kept, taken};
use super::gap;
use super::started;
use super::touch::Route;
use super::walls::crossing::{Asked, Asks, Met, Swept};
use super::walls::{self, CornerFaces, Profile, SweepFaces, crossing, reach, renamed};
use crate::Made;
use crate::block::block;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::frames::{G1_TANGENTS, Path, Piece, Rotation, Station, Stop, corner_turn, frames};
use crate::revolve::Wall;
use crate::sheet::sheet;

/// A cut corner: the joint, the arriving and the leaving unit tangents.
#[derive(Debug, Clone, Copy)]
struct Mitre {
    at: Point3,
    from: UnitVec3,
    to: UnitVec3,
    /// The corner's number ([`Stop::Corner`]); a closed path's closing corner is the one
    /// after its last.
    corner: usize,
}

impl Mitre {
    /// SolidCraft's `mitre_of`: the unit normal of the plane halving the corner (along the
    /// leaving run), the corner's unit axis `from x to`, the binormal `normal x axis` and
    /// `cos(angle / 2)`.
    fn frame(&self) -> Result<(Vec3, Vec3, Vec3, f64), MakeError> {
        let (t1, t2) = (self.from.as_vec(), self.to.as_vec());
        let normal = (t1 + t2)
            .normalized()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            .as_vec();
        let axis = t1
            .cross(t2)
            .normalized()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            .as_vec();
        // SolidCraft's floor on the half turn's cosine
        Ok((normal, axis, normal.cross(axis), t1.dot(normal).max(1e-6)))
    }
}

/// Where `path` is cut: by piece, the corner before it when that corner is cut; and the
/// closing corner of a closed path when it is cut.
struct Cuts {
    before: Vec<Option<Mitre>>,
    closing: Option<Mitre>,
    closed: bool,
}

/// Whether pieces `a` and `b`, one after the other, are one piece split (a path started
/// inside it): two lines, or two arcs of one circle, joined within the frames' G1 rule.
fn one_piece(a: &Piece, b: &Piece, zone: f64) -> bool {
    let one = match (*a, *b) {
        (Piece::Line { .. }, Piece::Line { .. }) => true,
        (
            Piece::Arc {
                centre: ca,
                axis: xa,
                ..
            },
            Piece::Arc {
                centre: cb,
                axis: xb,
                ..
            },
        ) => (ca - cb).length() <= zone && (xa.as_vec() - xb.as_vec()).length() <= G1_TANGENTS,
        _ => false,
    };
    one && match (a.tangents(), b.tangents()) {
        (Some((_, ta)), Some((tb, _))) => (ta.as_vec() - tb.as_vec()).length() <= G1_TANGENTS,
        _ => false,
    }
}

/// The joint where the run's piece `k` of `given` meets the one before it (`start`) or after
/// it, and the unit normal of the plane halving that joint (its mitre plane, or the plane
/// square to the path at a smooth joint), pointing to piece `k`'s side. `None` where there is
/// no such piece.
fn joint_bound(given: &[Piece], k: usize, start: bool) -> Option<(Point3, Vec3)> {
    let (a, b) = if start {
        (given.get(k.checked_sub(1)?)?, given.get(k)?)
    } else {
        (given.get(k)?, given.get(k + 1)?)
    };
    let n = (a.tangents()?.1.as_vec() + b.tangents()?.0.as_vec())
        .normalized()?
        .as_vec();
    Some((ends(a).1, if start { n } else { -n }))
}

/// The mitre's cut `cut` (in the frame of the lead's cutter `c` at the mitre `m`) kept to the
/// side `keep` of the plane through `at` (its own piece's side of the joint where the run goes
/// on, [`joint_bound`]). Where that plane leans along the corner's axis by more than the zone
/// over the cutter's height (a path out of one plane), the cut is kept whole if it lies wholly
/// on that side, else `None`: a prism's face cannot follow the plane.
///
/// # Errors
///
/// A [`Defect`] for a mitre without a frame.
fn kept_to(
    cut: &[Point2],
    c: &LeadCut,
    m: &Mitre,
    exit: bool,
    (at, keep): (Point3, Vec3),
    zone: f64,
) -> Result<Option<Vec<Point2>>, MakeError> {
    let (normal, u, _, _) = m.frame()?;
    let n = if exit { normal } else { -normal };
    let v = n.cross(u);
    let u0 = (c.frame.origin() - m.at).dot(u);
    let lean = keep.dot(u).abs() * u0.abs().max((u0 + c.height).abs());
    if lean <= zone {
        return Ok(Some(clipped(
            cut,
            v.dot(keep),
            n.dot(keep),
            (m.at - at).dot(keep),
        )));
    }
    let (corners, _) = prism(&c.frame, cut, c.height);
    Ok(corners
        .iter()
        .all(|p| (*p - at).dot(keep) >= -zone)
        .then(|| cut.to_vec()))
}

/// The planes bounding the run's piece `k` of `given` (the run cut at `entry` and `exit`):
/// a joint inside the run ([`joint_bound`]), or the run's cut corner's mitre plane, each with
/// its unit normal pointing to the piece's side.
fn piece_bounds(
    given: &[Piece],
    k: usize,
    entry: Option<Mitre>,
    exit: Option<Mitre>,
) -> [Option<(Point3, Vec3)>; 2] {
    let mitre = |end: Option<Mitre>, exit: bool| {
        end.and_then(|e| {
            let n = e.frame().ok()?.0;
            Some((e.at, if exit { -n } else { n }))
        })
    };
    let before = if k == 0 {
        mitre(entry, false)
    } else {
        joint_bound(given, k, true)
    };
    let after = if k + 1 == given.len() {
        mitre(exit, true)
    } else {
        joint_bound(given, k, false)
    };
    [before, after]
}

/// The cutter's face `cut` (of the lead's cutter `c` at the mitre `m`) kept to the piece's own
/// side of each of its bounding planes `bounds` ([`piece_bounds`], through [`kept_to`]); `None`
/// where what is left is thinner than the zone (it meets nothing).
fn within_piece(
    cut: &[Point2],
    c: &LeadCut,
    (m, exit): (&Mitre, bool),
    bounds: [Option<(Point3, Vec3)>; 2],
    zone: f64,
) -> Result<Option<Vec<Point2>>, MakeError> {
    let mut part = cut.to_vec();
    for plane in bounds.into_iter().flatten() {
        // a plane the cutter's face cannot follow bounds nothing
        if let Some(kept) = kept_to(&part, c, m, exit, plane, zone)? {
            part = kept;
        }
    }
    let (mut area, mut round) = (0.0, 0.0);
    for (j, a) in part.iter().enumerate() {
        let b = part.get((j + 1) % part.len()).copied().unwrap_or(*a);
        area += a.x * b.y - a.y * b.x;
        round += (b - *a).length();
    }
    Ok((part.len() >= 3 && area.abs() / 2.0 > zone * round).then_some(part))
}

/// How a piece of a run cut by its mitres ends on one side ([`behind_walls`]).
#[derive(Clone, Copy)]
enum End {
    /// At a corner where the run is cut by the mitre.
    Mitre(Mitre),
    /// At a joint inside the run: the piece keeps `(p - at) . keep >= 0` ([`joint_bound`]).
    Joint { at: Point3, keep: Vec3 },
}

/// A piece's two ends ([`End`]); `None` where it is not bounded there (an open path's end, or a
/// corner whose run keeps its lead's cutter).
struct Ends {
    entry: Option<End>,
    exit: Option<End>,
}

/// The convex outline `poly` (points of one plane) where `(p - at) . keep >= zone`.
fn clipped3(poly: &[Point3], at: Point3, keep: Vec3, zone: f64) -> Vec<Point3> {
    let f = |p: &Point3| (*p - at).dot(keep) - zone;
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (k, p) in poly.iter().enumerate() {
        let q = poly.get((k + 1) % poly.len()).copied().unwrap_or(*p);
        let (fp, fq) = (f(p), f(&q));
        if fp >= 0.0 {
            out.push(*p);
        }
        if (fp >= 0.0) != (fq >= 0.0) {
            out.push(*p + (q - *p) * (fp / (fp - fq)));
        }
    }
    out
}

/// The greatest of `a cos(t) + b sin(t)` over `lo <= t <= hi`: at an end, or at its peak
/// `hypot(a, b)` where that lies between them.
fn sine_max(a: f64, b: f64, lo: f64, hi: f64) -> f64 {
    let f = |t: f64| {
        let (sin, cos) = fmath::sin_cos(t);
        a * cos + b * sin
    };
    let peak = lo + (fmath::atan2(b, a) - lo).rem_euclid(core::f64::consts::TAU);
    if peak <= hi {
        fmath::hypot(a, b)
    } else {
        f(lo).max(f(hi))
    }
}

/// By loop and segment of the section `sec` (placed at the start of `piece`, a piece of a run
/// cut by its mitres, ending as `ends` says), whether the mitre-trimmed body keeps none of the
/// wall the segment sweeps along `piece` (PF3469): decided up front, from the geometry, as
/// the only walls the cut runs and their union may leave no face of ([`Wall::Buried`]).
///
/// - A line's wall (a section line swept straight) is the parallelogram of the line at the
///   piece's two ends: kept none of where no part of it stands more than the zone on the
///   piece's side of both its ends' planes (the mitre plane at a cut corner, the plane
///   halving a joint inside the run).
/// - An arc's wall (a section line turned about the arc's axis, the arc in the corner's plane
///   at both its ends, each a cut corner) holds the points at signed distance `r` from the
///   axis along the start's radius turned by `t` over the arc's angle: the mitre at each end
///   cuts the joint's half ([`Section::joint_half`]), which takes the points out from the
///   axis over the half next to that end and those across it over the other half. So it is
///   kept none of where, at the two ends of the line's reach out (and in) from the axis, no
///   point of each half stands more than the zone on the kept side of its mitre plane: the
///   depth is linear in `r` and a sinusoid in `t` ([`sine_max`]).
///
/// Every other wall, a section arc's included, is not (its loss stays `CornerWallLost`).
///
/// # Errors
///
/// A [`Defect`] for a mitre without a frame.
fn behind_walls(
    sec: &Section<'_>,
    loops: &[(&[Segment], bool, scx_planar::LoopId)],
    piece: &Piece,
    ends: &Ends,
) -> Result<Vec<Vec<bool>>, MakeError> {
    let place = |q: Point2| sec.origin + sec.x * q.x + sec.y * q.y;
    let zone = sec.zone;
    let none = || -> Vec<Vec<bool>> {
        loops
            .iter()
            .map(|(segs, ..)| vec![false; segs.len()])
            .collect()
    };
    let lines = |f: &dyn Fn(Point3, Point3) -> bool| -> Vec<Vec<bool>> {
        loops
            .iter()
            .map(|(segs, ..)| {
                segs.iter()
                    .map(|g| {
                        matches!(g, Segment::Line { .. }) && f(place(g.start()), place(g.end()))
                    })
                    .collect()
            })
            .collect()
    };
    match *piece {
        Piece::Line { from, to } => {
            let mut bounds = Vec::with_capacity(2);
            for (end, exit) in [(ends.entry, false), (ends.exit, true)] {
                match end {
                    Some(End::Mitre(m)) => {
                        let (normal, ..) = m.frame()?;
                        bounds.push((m.at, if exit { -normal } else { normal }));
                    }
                    Some(End::Joint { at, keep }) => bounds.push((at, keep)),
                    None => {}
                }
            }
            if bounds.is_empty() {
                return Ok(none());
            }
            let d = to - from;
            Ok(lines(&|a, b| {
                let mut wall = vec![a, b, b + d, a + d];
                for &(at, keep) in &bounds {
                    wall = clipped3(&wall, at, keep, zone);
                }
                wall.is_empty()
            }))
        }
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            let (Some(End::Mitre(m0)), Some(End::Mitre(m1))) = (ends.entry, ends.exit) else {
                return Ok(none());
            };
            if angle.abs() >= core::f64::consts::TAU
                || sec.joint_half(&m0, false, piece).is_none()
                || sec.joint_half(&m1, true, piece).is_none()
            {
                return Ok(none());
            }
            let k = axis.as_vec();
            let off = start - centre;
            let Some(e) = (off - k * off.dot(k)).normalized() else {
                return Ok(none());
            };
            let e = e.as_vec();
            let e2 = k.cross(e);
            let (n0, n1) = (m0.frame()?.0, m1.frame()?.0);
            let half = angle / 2.0;
            let first = (half.min(0.0), half.max(0.0));
            let second = (half.min(angle), half.max(angle));
            // the farthest a point `r` out from the axis, turned over `(lo, hi)`, stands on
            // the side `keep` of the plane through `at`
            let deepest = |at: Point3, keep: Vec3, r: f64, (lo, hi): (f64, f64)| {
                (centre - at).dot(keep) + sine_max(r * e.dot(keep), r * e2.dot(keep), lo, hi)
            };
            Ok(lines(&|a, b| {
                let (da, db) = (a - centre, b - centre);
                // the section square to the arc at its start: no reach along the tangent
                if da.dot(e2).abs() > zone || db.dot(e2).abs() > zone {
                    return false;
                }
                let (lo, hi) = (da.dot(e).min(db.dot(e)), da.dot(e).max(db.dot(e)));
                let mut gone = true;
                if hi > 0.0 {
                    for r in [lo.max(0.0), hi] {
                        gone &= deepest(m0.at, n0, r, first) <= zone
                            && deepest(m1.at, -n1, r, second) <= zone;
                    }
                }
                if lo < 0.0 {
                    for r in [lo, hi.min(0.0)] {
                        gone &= deepest(m0.at, n0, r, second) <= zone
                            && deepest(m1.at, -n1, r, first) <= zone;
                    }
                }
                gone
            }))
        }
        Piece::Helix { .. } => Ok(none()),
    }
}

/// A piece's start and end.
fn ends(p: &Piece) -> (Point3, Point3) {
    match *p {
        Piece::Line { from, to } => (from, to),
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        }
        | Piece::Helix {
            centre,
            axis,
            start,
            angle,
            ..
        } => {
            let rise = match *p {
                Piece::Helix { rise, .. } => axis.as_vec() * (rise * angle),
                _ => Vec3::ZERO,
            };
            let end = centre + Rotation::about(axis, angle).apply(start - centre) + rise;
            (start, end)
        }
    }
}

/// `meet`: by piece, a line whose two mitres meet inside the section
/// ([`walls::mitres_meet`]); its corners are cut too (PF3073). Empty for none. `every`: every
/// corner is cut, the path swept in its smooth runs ([`bent_runs`], PF3072).
fn cuts(path: &Path, res: Resolution, meet: &[bool], every: bool) -> Option<Cuts> {
    let joints: Vec<(Piece, Option<crate::frames::Corner>)> =
        path.joints().map(|(p, _, c)| (*p, c.copied())).collect();
    if joints.iter().any(|(p, _)| matches!(p, Piece::Helix { .. })) {
        // the walls refuse a helix piece first (`Unsupported::HelixPiece`)
        return None;
    }
    let is_arc = |i: usize| matches!(joints.get(i), Some((Piece::Arc { .. }, _)));
    let meets = |i: usize| meet.get(i).copied().unwrap_or(false);
    let cut = |i: usize| every || is_arc(i) || meets(i);
    let mut corners = 0;
    let before: Vec<Option<Mitre>> = joints
        .iter()
        .enumerate()
        .map(|(i, (_, c))| {
            let corner = corners;
            corners += usize::from(c.is_some());
            c.filter(|_| i > 0 && (cut(i - 1) || cut(i)))
                .map(|c| Mitre {
                    at: c.at,
                    from: c.from,
                    to: c.to,
                    corner,
                })
        })
        .collect();
    let closed = path.is_closed(res);
    let n = joints.len();
    // the closing corner as the walls read it: the tangents at the end and the start apart
    // by more than the G1 rule
    let closing = match (joints.first(), joints.last()) {
        (Some((first, _)), Some((last, _))) if closed && (cut(0) || cut(n - 1)) => {
            let (t_start, t_end) = (first.tangents()?.0, last.tangents()?.1);
            ((t_end.as_vec() - t_start.as_vec()).length() > G1_TANGENTS).then(|| Mitre {
                at: ends(first).0,
                from: t_end,
                to: t_start,
                corner: corners,
            })
        }
        _ => None,
    };
    (before.iter().any(Option::is_some) || closing.is_some()).then_some(Cuts {
        before,
        closing,
        closed,
    })
}

/// Whether the plain sweep along `path` goes this way: a corner next to an arc piece, decided
/// from the path alone.
pub(super) fn takes(path: &Path, res: Resolution) -> bool {
    cuts(path, res, &[], false).is_some()
}

/// Whether closed `path` is swept in its smooth runs, the runs that reach past a bend's axis
/// swept by module `bent` (PF3072; SolidCraft's `sweep_from_start`, whose `cornered` cuts a
/// path at every corner and sweeps each run by `swept_run`): the profile placed in `plane`
/// reaches past an arc piece's axis ([`bent::reaches_a_bend`]; a bend next to a corner too,
/// smooth to its lead there, PF3357) and the path has more than one corner, its closing joint
/// counted ([`bent::closing_smooth`]). Such a run is cut by the mitre where its cut is
/// defined (PF4369), else by its leads' parts past the mitres alone
/// ([`Section::lead_cutter`]). Round a closed path without a corner the bends are
/// module `bent`'s alone. A path with one corner only would be one run meeting itself at that
/// corner: left to the walls, which refuse the bend ([`Refusal::TightArc`]). Only a section
/// mirrored about the path with no hole ([`bent::mirror_symmetric`], sweep-review-4 FIX 1-2),
/// or, round a path turning one way, one reaching the path at each of its heights on the
/// bends' inner side ([`bent::reaches_in`], PF4274); any other is refused as before.
/// `mirror`: whether the section is so, decided once by the caller.
///
/// Any other section, holed too, is taken as the pin's `cornered` takes every section
/// (PF4361), but only on the condition that every run is then cut by the mitre at each of
/// its cut corners ([`Taken::IfMitred`]): now that a run swept by sides is cut by the mitre
/// (PF4369) the body is the mitre-trimmed one there; where a corner's cut is undefined the
/// runs would keep the swept points' union, off the mitre, and the sweep goes to the walls,
/// refused as before (decided from the plan, before any sweep).
fn bent_runs(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    res: Resolution,
    mirror: bool,
) -> Result<Taken, MakeError> {
    if !path.is_closed(res) {
        return Ok(Taken::No);
    }
    let corners = path.corners().count() + usize::from(!bent::closing_smooth(path));
    if corners <= 1 || !bent::reaches_a_bend(profile, plane, path, res.zone().mm())? {
        return Ok(Taken::No);
    }
    // a section not mirrored about the path: round a closed path turning one way, reaching
    // the path at each of its heights on the inner side ([`bent::reaches_in`], PF4274)
    Ok(
        if mirror
            || turns_one_way(path)
                .is_some_and(|turn| bent::reaches_in(profile, plane, path, turn, res.zone().mm()))
        {
            Taken::Sure
        } else {
            Taken::IfMitred
        },
    )
}

/// Whether a route ([`bent_runs`], [`meets_cut`]) is taken: not, surely, or only where every
/// run is then cut by the mitre at each of its cut corners (PF4361).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Taken {
    No,
    Sure,
    IfMitred,
}

/// The way closed `path` turns where it turns one way all round, the first turn's vector:
/// every corner (the closing one too, unless smooth) and every arc piece turning about the
/// same side (PF4274). `None` otherwise, or for a path with no turn.
fn turns_one_way(path: &Path) -> Option<Vec3> {
    let mut turns: Vec<Vec3> = Vec::new();
    for (p, _, c) in path.joints() {
        if let Some(c) = c {
            turns.push(c.from.as_vec().cross(c.to.as_vec()));
        }
        if let Piece::Arc { axis, angle, .. } = *p {
            turns.push(axis.as_vec() * angle);
        }
    }
    if !bent::closing_smooth(path) {
        let pieces: Vec<Piece> = path.joints().map(|(p, _, _)| *p).collect();
        match (
            pieces.last().and_then(Piece::tangents),
            pieces.first().and_then(Piece::tangents),
        ) {
            (Some((_, t1)), Some((t0, _))) => turns.push(t1.as_vec().cross(t0.as_vec())),
            _ => return None,
        }
    }
    let first = *turns.first()?;
    turns.iter().all(|t| t.dot(first) > 0.0).then_some(first)
}

/// Whether the plain sweep of `profile` placed in `plane` along `path` goes this way: a
/// corner next to an arc piece, or a corner of a line piece whose mitres meet inside the
/// section (the walls' [`Refusal::MitresMeet`], SolidCraft's `cornered` mitres and unites
/// such runs, the sides of a closed path filling what they meet round: PF3073), for a
/// section mirrored about the path with no hole ([`bent::mirror_symmetric`]), or any section
/// with no hole round a closed convex path of lines every one of whose lines' mitres meet
/// (PF3982, [`meets_cut`]), or any other section where every run is then cut by the mitre at
/// each of its cut corners (PF4361, [`Taken::IfMitred`], checked once the runs are routed,
/// the walls' route otherwise); any other is refused [`Refusal::MitresMeet`] as before
/// (sweep-review-4 FIX 2). Decided up front from the path and the section's reach.
///
/// # Errors
///
/// A [`Defect`] when a station does not place.
pub(super) fn takes_region(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    res: Resolution,
) -> Result<bool, MakeError> {
    // neither route without a corner on an open path: no section test there
    let arcs = takes(path, res);
    if arcs || (path.corners().next().is_none() && !path.is_closed(res)) {
        return Ok(arcs);
    }
    let mirror = bent::mirror_symmetric(profile, plane, path, res.zone().mm());
    if bent_runs(profile, plane, path, res, mirror)? != Taken::No {
        return Ok(true);
    }
    if path.corners().next().is_none() {
        return Ok(false);
    }
    let (meet, _) = meets_cut(profile, plane, path, res, mirror)?;
    Ok(cuts(path, res, &meet, false).is_some())
}

/// The line pieces of `path` cut at their corners because their two mitres meet inside the
/// section ([`walls::mitres_meet`], PF3073): for a section mirrored about the path
/// ([`bent::mirror_symmetric`], no hole), each such line; for any other section with no hole,
/// every line, only where every corner is cut, each next to a line whose mitres meet (each
/// line its own run, as SolidCraft's `cornered`: PF3982, the 40 mm square under a bar
/// reaching 25 mm in from one side; PF4041, a line between two such lines whose own mitres
/// keep apart), on a closed path of lines turning one way at every corner ([`Taken::Sure`]).
/// Any other section, holed too: each line whose mitres meet and which the corners already
/// cut leave inside a run, as the pin's `cornered` cuts every corner (PF4361), taken only where
/// every run is then cut by the mitre at each of its cut corners ([`Taken::IfMitred`]; before,
/// refused [`Refusal::MitresMeet`]: sweep-review-4 FIX 2, a section to one side with only some
/// lines cut came out off the swept set where its runs kept their leads' union; PF3982: round
/// an arc, or a dart). The walls' [`Refusal::MitresMeet`] otherwise.
///
/// Round a closed path of lines whose sweep passes through itself ([`lines_cross`], PF4042)
/// every corner is cut, whatever the section; a holed section to one side is refused
/// [`Refusal::MeetsItself`] there.
///
/// # Errors
///
/// A [`Defect`] when a station does not place.
fn meets_cut(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    res: Resolution,
    mirror: bool,
) -> Result<(Vec<bool>, Taken), MakeError> {
    // a closed path of lines whose sweep passes through itself (PF4042): every corner cut,
    // each line its own run, the runs united, so the body is the swept set mitred at every
    // corner; a holed section to one side is refused, as such a section is on this route
    // the stations at the joints, made once for both tests that read them
    let mut stations: Option<Vec<Station>> = None;
    if let Some((first, second)) = lines_cross(profile, plane, path, res, &mut stations)? {
        if !mirror && !profile.holes().is_empty() {
            return Err(MakeError::Refused(Refusal::MeetsItself { first, second }));
        }
        return Ok((vec![true; path.joints().count()], Taken::Sure));
    }
    let holed = !mirror && !profile.holes().is_empty();
    let stations = match stations {
        Some(s) => s,
        None => walls::joint_stations(path)?,
    };
    let meet = walls::mitres_meet_at(profile, plane, path, res.zone().mm(), &stations)?;
    if mirror {
        return Ok((meet, Taken::Sure));
    }
    // each joint's corner (the closing one too, unless smooth) and its turn
    let joints: Vec<(Piece, Option<Vec3>)> = path
        .joints()
        .map(|(p, _, c)| (*p, c.map(|c| c.from.as_vec().cross(c.to.as_vec()))))
        .collect();
    let closing = match (joints.last(), joints.first()) {
        (Some((last, _)), Some((first, _))) if !bent::closing_smooth(path) => {
            match (last.tangents(), first.tangents()) {
                (Some((_, t1)), Some((t0, _))) => Some(t1.as_vec().cross(t0.as_vec())),
                _ => return Ok((Vec::new(), Taken::No)),
            }
        }
        _ => None,
    };
    let turn = |k: usize| match k {
        0 => closing,
        _ => joints.get(k).and_then(|j| j.1),
    };
    let turns: Vec<Vec3> = (0..joints.len()).filter_map(turn).collect();
    let lines = joints.iter().all(|(p, _)| matches!(p, Piece::Line { .. }));
    let convex = turns
        .first()
        .is_some_and(|&first| turns.iter().all(|t| t.dot(first) > 0.0));
    // every corner cut: a line whose mitres meet on one side of it or the other (a line
    // split without a corner is one line, its halves alike in `meet`); a line between two
    // cut corners whose own mitres do not meet is its own run (PF4041)
    let n = joints.len();
    let meets = |k: usize| meet.get(k % n).copied().unwrap_or(false);
    let every = (0..n).all(|k| turn(k).is_none() || meets(k) || meets(k + n - 1));
    if !holed && path.is_closed(res) && lines && convex && every {
        return Ok((meet, Taken::Sure));
    }
    // any other section, holed too, as the pin's `cornered` cuts every corner (PF4361):
    // each line the walls would refuse (its mitres meet, and a corner of it, or its smooth
    // joint, lies inside a run the arcs' corners leave whole), taken only where every run is
    // then cut by the mitre at each of its cut corners ([`Taken::IfMitred`]); a line whose
    // two ends are both cut corners (or the path's ends) is swept as its own run already
    let base = cuts(path, res, &[], false);
    let cut_before = |i: usize| match &base {
        Some(c) if i == 0 => c.closing.is_some() || !c.closed,
        Some(c) if i == n => c.closing.is_some() || !c.closed,
        Some(c) => c.before.get(i).is_some_and(Option::is_some),
        None => (i == 0 || i == n) && !path.is_closed(res),
    };
    let lifted: Vec<bool> = (0..n)
        .map(|i| meets(i) && !(cut_before(i) && cut_before(i + 1)))
        .collect();
    Ok(if lifted.contains(&true) {
        (lifted, Taken::IfMitred)
    } else {
        (Vec::new(), Taken::No)
    })
}

/// The first two lines of closed `path`, all of whose pieces are lines, that are not
/// neighbours and whose mitred bands share volume (PF4042): each whole line (lines joined
/// with no corner are one) swept as the box of the section of `profile` (its reach across
/// and along the section's `y`, placed by `plane` as the plain sweep carries it), cut by its
/// two corners' mitre planes, apart from every other line's but its two neighbours' by more
/// than the zone ([`prisms_apart`], separating axes). Where two are not, the path's sweep
/// passes through itself (a pentagram), which the walls build as one body crossing itself.
/// `None` where every such pair is apart, the path is not closed or not all lines, it has
/// fewer than four corners, or a line's mitres meet inside the section (the walls'
/// [`Refusal::MitresMeet`], decided by [`walls::mitres_meet`]). The pair is given by the
/// fractions of the path where the two lines start.
///
/// # Errors
///
/// A [`Defect`] when a station does not place or a corner has no bisector.
fn lines_cross(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    res: Resolution,
    stations: &mut Option<Vec<Station>>,
) -> Result<Option<(f64, f64)>, MakeError> {
    let zone = res.zone().mm();
    let joints: Vec<(Piece, f64, bool)> = path
        .joints()
        .map(|(p, f, c)| (*p, f, c.is_some()))
        .collect();
    let n = joints.len();
    if !path.is_closed(res) || joints.iter().any(|j| !matches!(j.0, Piece::Line { .. })) {
        return Ok(None);
    }
    // the joints at a corner: piece `k`'s start (the closing joint where its tangents differ)
    let corner = |k: usize| {
        k > 0 && joints.get(k).is_some_and(|j| j.2) || k == 0 && !bent::closing_smooth(path)
    };
    let starts: Vec<usize> = (0..n).filter(|&k| corner(k)).collect();
    let m = starts.len();
    if m < 4 {
        return Ok(None);
    }
    let tangent = |k: usize| -> Result<Vec3, MakeError> {
        Ok(joints
            .get(k % n)
            .and_then(|j| j.0.tangents())
            .ok_or(MakeError::Defect(Defect::Interval))?
            .0
            .as_vec())
    };
    // a convex polygon in a plane, once round: its mitred bands tile the band about it
    // without crossing (below)
    let at: Vec<Point3> = starts
        .iter()
        .filter_map(|&k| joints.get(k).map(|j| ends(&j.0).0))
        .collect();
    let turns = starts
        .iter()
        .map(|&k| Ok((tangent(k + n - 1)?, tangent(k)?)))
        .collect::<Result<Vec<_>, MakeError>>()?;
    if convex_once(&at, &turns, zone) {
        return Ok(None);
    }
    if stations.is_none() {
        *stations = Some(walls::joint_stations(path)?);
    }
    let stations = stations.as_deref().unwrap_or_default();
    let outer = profile.outer().segments();
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    // the frames carry the section rigidly, so its reach along its own axes is the same at
    // every line: across the line (`w`, its `x` axis or the opposite) and along its `y`
    let along = |d: (f64, f64)| reach(outer, d, zone);
    let (east, west, north, south) = (
        along((1.0, 0.0)),
        along((-1.0, 0.0)),
        along((0.0, 1.0)),
        along((0.0, -1.0)),
    );
    let bisector = |a: Vec3, b: Vec3| {
        (a + b)
            .normalized()
            .map(UnitVec3::as_vec)
            .ok_or(MakeError::Defect(Defect::PlaneFrame))
    };
    let mut hulls: Vec<(Box8, f64)> = Vec::with_capacity(m);
    for (j, &k) in starts.iter().enumerate() {
        let next = starts
            .get(j + 1)
            .copied()
            .unwrap_or_else(|| n + starts.first().copied().unwrap_or(0));
        let (Some(from), Some(to)) = (
            joints.get(k).map(|p| ends(&p.0).0),
            joints.get((next + n - 1) % n).map(|p| ends(&p.0).1),
        ) else {
            return Ok(None);
        };
        let t = tangent(k)?;
        let n0 = bisector(tangent(k + n - 1)?, t)?;
        let n1 = bisector(t, tangent(next)?)?;
        let st = stations.get(k).ok_or(MakeError::Defect(Defect::Interval))?;
        let (sx, u) = (st.turn.apply(x), st.turn.apply(y));
        let Some(w) = t.cross(u).normalized().map(UnitVec3::as_vec) else {
            return Ok(None);
        };
        // the section's reach from `from` along `w`, `-w`, `u` and `-u`
        let lift = st.at - from;
        let (ahead, behind) = if sx.dot(w) < 0.0 {
            (west, east)
        } else {
            (east, west)
        };
        let length = (to - from).dot(t);
        let mut corners = [Point3::ORIGIN; 8];
        let mut slots = corners.iter_mut();
        for p in [-(behind - lift.dot(w)), ahead + lift.dot(w)] {
            for q in [-(south - lift.dot(u)), north + lift.dot(u)] {
                let off = w * p + u * q;
                let s0 = -off.dot(n0) / t.dot(n0);
                let s1 = length - off.dot(n1) / t.dot(n1);
                if s1 <= s0 {
                    // the mitres meet inside the section: the walls' own refusal
                    return Ok(None);
                }
                for s in [s0, s1] {
                    if let Some(c) = slots.next() {
                        *c = from + off + t * s;
                    }
                }
            }
        }
        let axes = [
            t,
            w,
            u,
            n0,
            n1,
            n0.cross(u),
            n0.cross(w),
            n1.cross(u),
            n1.cross(w),
        ];
        hulls.push(((corners, axes), joints.get(k).map_or(0.0, |j| j.1)));
    }
    // the pairs that are not neighbours whose boxes are not apart (sweep and prune along the
    // axis the boxes spread most on), each pair tested in order, so the first pair is the
    // first in path order as every pair tested in turn would give: a box's span apart on an
    // axis is that axis apart, so a pair pruned is one `prisms_apart` passes
    let boxes: Vec<[[f64; 2]; 3]> = hulls.iter().map(|((c, _), _)| bounds(c)).collect();
    // a box's span on axis `d` (all of the line past the three axes: never apart)
    let on = |b: &[[f64; 2]; 3], d: usize| {
        b.get(d)
            .copied()
            .unwrap_or([f64::NEG_INFINITY, f64::INFINITY])
    };
    let spread = |d: usize| {
        let lo = boxes
            .iter()
            .map(|b| on(b, d)[0])
            .fold(f64::INFINITY, f64::min);
        let hi = boxes
            .iter()
            .map(|b| on(b, d)[1])
            .fold(f64::NEG_INFINITY, f64::max);
        hi - lo
    };
    let along = (0..3)
        .max_by(|&a, &b| spread(a).total_cmp(&spread(b)))
        .unwrap_or(0);
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| {
        let lo = |i: usize| boxes.get(i).map_or(0.0, |b| on(b, along)[0]);
        lo(a).total_cmp(&lo(b)).then(a.cmp(&b))
    });
    let overlap = |a: &[[f64; 2]; 3], b: &[[f64; 2]; 3], d: usize| {
        // apart as `prisms_apart` counts it: an overlap within the zone is apart
        let (a, b) = (on(a, d), on(b, d));
        !(a[1] < b[0] + zone || b[1] < a[0] + zone)
    };
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for (i, &a) in order.iter().enumerate() {
        let Some(ba) = boxes.get(a) else { continue };
        for &b in order.iter().skip(i + 1) {
            let Some(bb) = boxes.get(b) else { continue };
            if on(ba, along)[1] < on(bb, along)[0] + zone {
                break;
            }
            let (lo, hi) = (a.min(b), a.max(b));
            if hi - lo < 2 || (lo == 0 && hi == m - 1) {
                continue;
            }
            if (0..3).all(|d| overlap(ba, bb, d)) {
                pairs.push((lo, hi));
            }
        }
    }
    pairs.sort_unstable();
    for (a, b) in pairs {
        let (Some((ha, fa)), Some((hb, fb))) = (hulls.get(a), hulls.get(b)) else {
            continue;
        };
        // first the two prisms' own face and edge directions, which `prisms_apart` tries
        // among its axes too (a pair apart on one is apart there), then all its axes
        let whole = |h: &Box8| -> Hull { (h.0.to_vec(), h.1.to_vec()) };
        if !apart_on_own_axes(ha, hb, zone) && !prisms_apart(whole(ha), whole(hb), -zone) {
            return Ok(Some((*fa, *fb)));
        }
    }
    Ok(None)
}

/// A line's mitred box in `lines_cross`: its 8 corners (each of the section box's 4
/// corners at the two mitres) and its 9 face and edge directions, as
/// [`prisms_apart`] takes them ([`Hull`]).
type Box8 = ([Point3; 8], [Vec3; 9]);

/// Whether hulls `a` and `b` are apart by more than `-zone` (an overlap within the zone
/// counted apart, as [`prisms_apart`] counts it with `-zone`) on one of their own axes.
fn apart_on_own_axes(a: &Box8, b: &Box8, zone: f64) -> bool {
    let span = |cs: &[Point3], k: Vec3| {
        cs.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                let d = (*p - Point3::ORIGIN).dot(k);
                (lo.min(d), hi.max(d))
            })
    };
    a.1.iter()
        .chain(&b.1)
        .filter_map(|k| k.normalized())
        .any(|k| {
            let k = k.as_vec();
            let ((alo, ahi), (blo, bhi)) = (span(&a.0, k), span(&b.0, k));
            ahi < blo + zone || bhi < alo + zone
        })
}

/// The box of `points`: its span on `x`, `y` and `z`.
fn bounds(points: &[Point3]) -> [[f64; 2]; 3] {
    let mut b = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for p in points {
        for (span, v) in b.iter_mut().zip([p.x, p.y, p.z]) {
            span[0] = span[0].min(v);
            span[1] = span[1].max(v);
        }
    }
    b
}

/// Whether the closed path of lines with corners at `at`, arriving and leaving each on the
/// unit tangents `turns`, is a convex polygon in a plane gone round once: every corner within
/// the zone of the plane of the first corner that turns, every corner turning the same way
/// about that plane's normal, and the corners' turns summing to less than three half turns
/// (once round sums to a whole turn, twice round, a pentagram, to two).
///
/// Swept, its lines' bands, each cut by its two corners' mitre planes, do not cross: the
/// mitre planes hold the plane's normal, and the frames carry the section about that normal
/// only, so each band is the same section's span across the line between the two mitre
/// lines; outside the polygon these part, and inside, short of a line whose mitres meet (where
/// `lines_cross` gives none too), they tile the band between the polygon and its offset, as
/// the offset of a convex polygon keeps its sides until the first side's mitres meet.
fn convex_once(at: &[Point3], turns: &[(Vec3, Vec3)], zone: f64) -> bool {
    let axes: Vec<Vec3> = turns.iter().map(|(a, b)| a.cross(*b)).collect();
    let (Some(o), Some(normal)) = (
        at.first(),
        axes.iter()
            .find_map(|a| a.normalized())
            .map(UnitVec3::as_vec),
    ) else {
        return false;
    };
    let turned: f64 = turns
        .iter()
        .map(|(a, b)| fmath::atan2(a.cross(*b).length(), a.dot(*b)))
        .sum();
    at.iter().all(|p| (*p - *o).dot(normal).abs() <= zone)
        && axes.iter().all(|a| a.dot(normal) > 0.0)
        && turned < 3.0 * core::f64::consts::PI
}

/// The section: the profile's outer loop placed at `origin` with axes `x`, `y`.
#[derive(Clone, Copy)]
struct Section<'a> {
    outer: &'a [Segment],
    origin: Point3,
    x: Vec3,
    y: Vec3,
    zone: f64,
}

impl Section<'_> {
    /// How far the section reaches from `from` along `d` (SolidCraft's `reach_along`):
    /// exactly for lines, arcs and circles ([`reach`]).
    fn reach(&self, from: Point3, d: Vec3) -> f64 {
        (self.origin - from).dot(d) + reach(self.outer, (self.x.dot(d), self.y.dot(d)), self.zone)
    }

    /// How far the section, placed at the start of `piece`, stands off square to it along its
    /// tangent, before or behind: its hulls ([`Section::band`], [`Section::arc_hulls`]) end
    /// square to a line, and to an arc where this is within the zone, so its sweep may stand
    /// out of them by as much. Without bound for a piece of no direction.
    fn lean(&self, piece: &Piece) -> f64 {
        let (at, along) = match *piece {
            Piece::Line { from, to } => (from, to - from),
            Piece::Arc {
                centre,
                axis,
                start,
                ..
            } => (start, axis.as_vec().cross(start - centre)),
            Piece::Helix { .. } => return f64::INFINITY,
        };
        along.normalized().map_or(f64::INFINITY, |t| {
            let t = t.as_vec();
            self.reach(at, t).max(self.reach(at, -t)).max(0.0)
        })
    }

    /// How far a run goes on straight past the cut corner `m` (SolidCraft's
    /// `corner_mitre_lead`): `behind / cos(angle / 2)` takes the section's point farthest
    /// short of the mitre plane to it, with SolidCraft's margin, a tenth more and a
    /// thousandth of the section's span in the corner's frame, and the zone (SolidCraft's
    /// 1e-6 mm) so the run's cap lies clear past the plane.
    fn lead(&self, m: &Mitre, exit: bool) -> Result<f64, MakeError> {
        let (normal, axis, binormal, cos_half) = m.frame()?;
        let cut = if exit { normal } else { -normal };
        let behind = self.reach(m.at, -cut).max(0.0);
        let ahead = self.reach(m.at, cut).max(0.0);
        let u_span = (self.reach(m.at, axis) + self.reach(m.at, -axis)).max(0.0);
        let v_span = (self.reach(m.at, binormal) + self.reach(m.at, -binormal)).max(0.0);
        let span = (ahead + behind).max(u_span).max(v_span);
        Ok((behind / cos_half) * 1.1 + span * 1e-3 + self.zone)
    }

    /// What the mitre at `m` cuts from a run (SolidCraft's `mitre_cutter`): a box on the
    /// `cut` side of the mitre plane (`cut` the plane's normal for the arriving run, its
    /// opposite for the leaving one), fitted in the frame `(cut, axis, cut x axis)` round
    /// the section swept along `dir` over the `lead` and back across to the plane. Next to
    /// an arc piece (`arc`: its centre, axis and angle) the box is padded by how far turning
    /// the section about the arc's axis over the stretch back to the plane moves it along
    /// each of the box's axes (#23185: an arc bending along the corner's axis). The pads
    /// are SolidCraft's: a twentieth of each span, the stretch's tenth more turn, and
    /// 1e-3 mm. The box's frame (its corner on the mitre plane, `z` the cut side, `x` the
    /// corner's axis) and its size: its face on the plane is the `x, y` rectangle of the size's
    /// first two.
    #[allow(clippy::many_single_char_names)]
    fn cutter(
        &self,
        m: &Mitre,
        exit: bool,
        dir: Vec3,
        lead: f64,
        arc: Option<(Point3, UnitVec3, f64)>,
    ) -> Result<(Frame, [Length; 3]), MakeError> {
        let (normal, axis, _, _) = m.frame()?;
        let at = m.at;
        let n = if exit { normal } else { -normal };
        let u = axis;
        let v = n.cross(u);
        let cos_half = dir.dot(n).max(1e-6);
        let ahead = self.reach(at, n).max(0.0);
        let back = ahead / cos_half;
        let u_min = -self.reach(at, -u);
        let u_max = self.reach(at, u);
        let dv = dir.dot(v);
        let s_v_min = (-back * dv).min(lead * dv);
        let s_v_max = (-back * dv).max(lead * dv);
        let v_min = -self.reach(at, -v) + s_v_min;
        let v_max = self.reach(at, v) + s_v_max;
        let n_max = ahead + lead * cos_half;
        let (pad_u, pad_v, pad_n) = match arc {
            Some((centre, k, angle)) if back > 0.0 => {
                let radius = at.distance(centre);
                let k = k.as_vec();
                if radius > 0.0 {
                    let theta = ((back / radius) * 1.1).min(angle.abs());
                    let one_minus_cos = if theta >= core::f64::consts::PI {
                        2.0
                    } else {
                        1.0 - fmath::cos(theta)
                    };
                    let sin_bound = if theta >= core::f64::consts::FRAC_PI_2 {
                        1.0
                    } else {
                        fmath::sin(theta)
                    };
                    let tiny = |w: Vec3| w.length() <= 1e-12;
                    let disp = |w: Vec3| {
                        let w_perp = w - k * w.dot(k);
                        let w_cross = w.cross(k);
                        let r_w = if tiny(w_perp) {
                            0.0
                        } else {
                            self.reach(centre, w_perp)
                                .abs()
                                .max(self.reach(centre, -w_perp).abs())
                        };
                        let c_w = if tiny(w_cross) {
                            0.0
                        } else {
                            self.reach(at, w_cross)
                                .abs()
                                .max(self.reach(at, -w_cross).abs())
                        };
                        one_minus_cos * r_w + sin_bound * c_w
                    };
                    (disp(u), disp(v), disp(n))
                } else {
                    (0.0, 0.0, 0.0)
                }
            }
            _ => (0.0, 0.0, 0.0),
        };
        let pad_u = 0.05 * (u_max - u_min).max(0.0) + pad_u + 1e-3;
        let pad_v = 0.05 * (v_max - v_min).max(0.0) + 0.05 * (lead + back) + pad_v + 1e-3;
        let pad_n = 0.05 * n_max.max(0.0) + pad_n + 1e-3;
        let (u0, u1) = (u_min - pad_u, u_max + pad_u);
        let (v0, v1) = (v_min - pad_v, v_max + pad_v);
        let depth = n_max + pad_n;
        let frame =
            Frame::new(at + u * u0 + v * v0, n, u).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let size = [
            Length::from_mm(u1 - u0),
            Length::from_mm(v1 - v0),
            Length::from_mm(depth),
        ];
        Ok((frame, size))
    }

    /// The convex prism the section sweeps along the line from `from` to `to` (placed as this
    /// section is at `from`), its height along the unit `u` square to the line: its corners and
    /// its face normals ([`prisms_apart`]). `None` for a line of no direction.
    fn band(&self, from: Point3, to: Point3, u: Vec3) -> Option<(Vec<Point3>, Vec<Vec3>)> {
        let t = to - from;
        let w = t.cross(u).normalized()?.as_vec();
        let (w_lo, w_hi) = (-self.reach(from, -w), self.reach(from, w));
        let (u_lo, u_hi) = (-self.reach(from, -u), self.reach(from, u));
        let mut corners = Vec::with_capacity(8);
        for a in [from, to] {
            for p in [w_lo, w_hi] {
                for q in [u_lo, u_hi] {
                    corners.push(a + w * p + u * q);
                }
            }
        }
        Some((corners, vec![t, w, u]))
    }

    /// Convex prisms (corners and the directions of their faces and edges, as
    /// [`prisms_apart`] takes them) holding the section's sweep, placed at `start`, about
    /// `axis` through `centre` by `angle`: its points keep their distance from the axis and
    /// their height along it, so the annulus sector between the least and the greatest
    /// distance (the section's reach in from and out along the radius at `start`, its reach
    /// along the tangent widening the greatest and the angle) over the heights it reaches,
    /// cut in sectors of at most a sixteenth of a turn, each held by the quadrilateral of
    /// its inner chord and the outer radius over the cosine of half its angle. Empty for a
    /// degenerate arc.
    ///
    /// With `through`, a section reaching past the axis by more than the zone is held whole:
    /// its points beyond the axis stand on the far side of it, half a turn round from the
    /// radius at `start`, so their sweep is held by the sectors half a turn on, out to how far
    /// they reach past the axis (a run swept by sides, module `bent`; the sectors alone hold
    /// only the points short of the axis).
    fn arc_hulls(
        &self,
        centre: Point3,
        axis: UnitVec3,
        start: Point3,
        angle: f64,
        through: bool,
    ) -> Vec<(Vec<Point3>, Vec<Vec3>)> {
        let a = axis.as_vec();
        let off = start - centre;
        let h0 = off.dot(a);
        let radial = off - a * h0;
        let (Some(e1), true) = (radial.normalized(), angle.is_finite()) else {
            return Vec::new();
        };
        let e1 = e1.as_vec();
        let e2 = a.cross(e1);
        let radius = radial.dot(e1);
        let tangential = self.reach(start, e2).max(self.reach(start, -e2)).max(0.0);
        let inner = (radius - self.reach(start, -e1)).max(0.0);
        let outer = (radius + self.reach(start, e1)).max(0.0);
        let outer = fmath::hypot(outer, tangential);
        // how far the section reaches past the axis, held half a turn on (`through`)
        let beyond = self.reach(start, -e1) - radius;
        let beyond = (through && beyond > self.zone).then(|| fmath::hypot(beyond, tangential));
        let (h_lo, h_hi) = (h0 - self.reach(start, -a), h0 + self.reach(start, a));
        // a point off the normal plane sits up to this much further round
        let pad = if tangential > self.zone {
            fmath::atan2(tangential, inner).min(core::f64::consts::PI)
        } else {
            0.0
        };
        let (lo, hi) = if angle >= 0.0 {
            (-pad, angle + pad)
        } else {
            (angle - pad, pad)
        };
        let step = core::f64::consts::PI / 8.0;
        let count = ((hi - lo) / step).ceil().clamp(1.0, 64.0);
        let delta = (hi - lo) / count;
        let at = |phi: f64, r: f64| {
            let (sin, cos) = fmath::sin_cos(phi);
            centre + (e1 * cos + e2 * sin) * r
        };
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = count as usize;
        let sectors = |turn: f64, inner: f64, outer: f64| {
            let far = outer / fmath::cos(delta / 2.0);
            (0..count).map(move |j| {
                #[allow(clippy::cast_precision_loss)]
                let (p0, p1) = (
                    turn + lo + delta * j as f64,
                    turn + lo + delta * (j + 1) as f64,
                );
                let outline = [at(p0, inner), at(p1, inner), at(p1, far), at(p0, far)];
                let mut corners = Vec::with_capacity(8);
                let mut dirs = vec![a];
                for (k, q) in outline.iter().enumerate() {
                    let r = outline.get((k + 1) % 4).copied().unwrap_or(*q);
                    dirs.push(r - *q);
                    dirs.push((r - *q).cross(a));
                    corners.extend([*q + a * h_lo, *q + a * h_hi]);
                }
                (corners, dirs)
            })
        };
        sectors(0.0, inner, outer)
            .chain(
                beyond
                    .into_iter()
                    .flat_map(|b| sectors(core::f64::consts::PI, 0.0, b)),
            )
            .collect()
    }

    /// The part of the cutter box `boxed` ([`Section::cutter`], at the mitre `m` of a run leaving
    /// along `dir` past it) that the run's lead can reach: what lies past the plane through the
    /// joint square to `dir` (the lead starts there) and within the section's reach across `dir`
    /// in the corner's plane, padded as the box is (a twentieth of the span and 1e-3 mm). Its
    /// frame (`z` the corner's axis, `x` the box's `cut x axis`), its outline in that frame's
    /// `x, y` plane and its height along `z`. With `mitre`, the box's whole face on the
    /// mitre plane instead: the mitre's cut of the run (PF3469), its own piece's sweep past
    /// the plane included.
    ///
    /// The lead's part decides a run's route, and cuts a run swept by sides: past a bend's
    /// axis such a run sweeps back round near its own corners, where a box at one corner takes
    /// what it sweeps (sweep-review-2 F3: the semicircle on legs closed by a base whose mitres
    /// meet, each box taking the foot of the other leg).
    fn lead_cutter(
        &self,
        m: &Mitre,
        exit: bool,
        dir: Vec3,
        lead: f64,
        boxed: &(Frame, [Length; 3]),
        mitre: bool,
    ) -> Result<LeadCut, MakeError> {
        let (normal, axis, _, _) = m.frame()?;
        let n = if exit { normal } else { -normal };
        let u = axis;
        let v = n.cross(u);
        let (frame, size) = boxed;
        let rel = frame.origin() - m.at;
        let (u0, v0) = (rel.dot(u), rel.dot(v));
        let [du, dv, dn] = size.map(Length::mm);
        let w = dir
            .cross(u)
            .normalized()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            .as_vec();
        let a_lo = -self.reach(m.at, -w);
        let a_hi = self.reach(m.at, w);
        let pad = 0.05 * (a_hi - a_lo).max(0.0) + 1e-3;
        let along = |e: Vec3| (v.dot(e), n.dot(e));
        let (tv, tn) = along(dir);
        let (wv, wn) = along(w);
        let strip = [(wv, wn, -(a_lo - pad)), (-wv, -wn, a_hi + pad)];
        // the box's face in (v, n), past the square plane and within the strip
        let mut cut = vec![
            Point2::new(v0, 0.0),
            Point2::new(v0 + dv, 0.0),
            Point2::new(v0 + dv, dn),
            Point2::new(v0, dn),
        ];
        if !mitre {
            for (a, b, c) in core::iter::once((tv, tn, 0.0)).chain(strip) {
                cut = clipped(&cut, a, b, c);
            }
        }
        // the lead's own bound, `0 <= t <= lead` across the strip, on the mitre's near side
        let at = |t: f64, a: f64| Point2::new(t * tv + a * wv, t * tn + a * wn);
        let (lo, hi) = (a_lo - pad, a_hi + pad);
        let mut kept = vec![
            at(0.0, lo),
            at(lead + pad, lo),
            at(lead + pad, hi),
            at(0.0, hi),
        ];
        kept = clipped(&kept, 0.0, -1.0, 0.0);
        // the lead's own part up to the mitre plane, the section's reach across (no pad): what
        // the mitre-trimmed body keeps of the lead past the run's end (PF4040)
        let wedge = clipped(
            &[at(0.0, a_lo), at(lead, a_lo), at(lead, a_hi), at(0.0, a_hi)],
            0.0,
            -1.0,
            0.0,
        );
        let frame = Frame::new(m.at + u * u0, u, v).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        Ok(LeadCut {
            frame,
            cut,
            kept,
            wedge,
            height: du,
            alone: false,
            crossing: false,
            run_cut: None,
        })
    }

    /// Whether an arc about `axis` through `centre` turns in the corner's plane at the mitre
    /// `m` (`u` the corner's axis): the two axes apart by no more than the zone over the
    /// farthest the section placed at the joint reaches from the arc's axis (the turn between
    /// them moves no point of the section's sweep near the joint by more than that).
    fn axis_along(&self, m: &Mitre, u: Vec3, centre: Point3, axis: UnitVec3) -> bool {
        let off = m.at - centre;
        let out = off.normalized().map_or(Vec3::ZERO, UnitVec3::as_vec);
        let reach = [out, -out, u, -u]
            .iter()
            .map(|&d| self.reach(m.at, d))
            .fold(0.0, f64::max);
        axis.as_vec().cross(u).length() * (off.length() + reach) <= self.zone
    }

    /// The mitre's cut of a run kept to the half of its own arc `arc` at the mitre `m`: the
    /// joint's side of the plane through the arc's axis and its middle, as `(a, b, lift)` for
    /// [`clipped`] in the cutter's `(v, n)` coordinates (PF3469). The mitre trims the arc's
    /// sweep at its own corner only; the box's face reaching on round the arc would take the
    /// sweep next to its other end (a wall the cuts take whole, `CornerWallLost`, or a short
    /// body). `None` for a line, an arc not turning in the corner's plane
    /// ([`Self::axis_along`]), or a joint within the zone of that plane (an arc of no turn or
    /// a whole one: no half to keep to).
    fn joint_half(&self, m: &Mitre, exit: bool, arc: &Piece) -> Option<(f64, f64, f64)> {
        let Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } = *arc
        else {
            return None;
        };
        let (normal, u, _, _) = m.frame().ok()?;
        if !self.axis_along(m, u, centre, axis) {
            return None;
        }
        let k = axis.as_vec();
        let d = start - centre;
        let (sin, cos) = (fmath::sin(angle / 2.0), fmath::cos(angle / 2.0));
        let mid = d * cos + k.cross(d) * sin + k * (k.dot(d) * (1.0 - cos));
        let side = u.cross(mid).normalized()?.as_vec();
        let off = m.at - centre;
        let side = if off.dot(side) < 0.0 { -side } else { side };
        let lift = off.dot(side);
        if lift <= self.zone {
            return None;
        }
        let n = if exit { normal } else { -normal };
        let v = n.cross(u);
        Some((v.dot(side), n.dot(side), lift))
    }

    /// Whether the mitre `m` leaves the cut of `arc`'s run undefined (PF3722): `arc` is about
    /// an axis along the corner's, and the mitre line, in the corner's plane, misses the
    /// circle the section's nearest point to the axis sweeps (of radius `R - w` for the bar
    /// `[-w, w]` on an arc of radius `R`), where `arc` turns more than a half turn or that
    /// circle is the axis itself (the section reaches it). The mitre then never meets the arc
    /// run's inner wall: how far it cuts that run, which sweeps back round its axis, is not
    /// said by the corner (the circular segment of 300 degrees at `w = 2.5`, of 240 at
    /// `w = 2`; the D on no legs under a section with an edge or a vertex on the axis).
    fn mitre_misses_inner_circle(&self, m: &Mitre, exit: bool, arc: &Piece) -> bool {
        let Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } = *arc
        else {
            return false;
        };
        let Ok((normal, u, _, _)) = m.frame() else {
            return false;
        };
        if !self.axis_along(m, u, centre, axis) {
            return false;
        }
        let n = if exit { normal } else { -normal };
        let v = n.cross(u);
        let off = m.at - centre;
        let Some(e) = off.normalized() else {
            return false;
        };
        let inner = (off.length() - self.reach(m.at, -e.as_vec())).max(0.0);
        if inner > self.zone && angle.abs() <= core::f64::consts::PI {
            return false;
        }
        (off - v * off.dot(v)).length() > inner + self.zone
    }

    /// The lead cutter `c` (at the mitre `m`, this section placed at the joint) cut back to
    /// the side of `arc`'s far end where the joint lies, `arc` being the piece the lead goes on
    /// from, turning more than half way (PF3571): such an arc's sweep comes back round its
    /// axis into the lead's strip, beyond the plane through the axis and its far end, and a
    /// cutter reaching there takes points of the sweep (the circular segment of 300 degrees,
    /// a section reaching to within a radius of the axis: built short, or refused
    /// `CornerWallLost`). Short of that plane the arc sweeps nothing (its points keep their
    /// angle about the axis between its ends), so the cut lead's part there is all the cutter
    /// owes. Beyond it the cutter is kept off only where the arc sweeps every point the lead
    /// holds there: a section of lines, standing clear of the axis, whose every slice along
    /// the axis is one interval (its outer loop monotone along the axis), each slice's far
    /// end at least the farthest such point's distance from the axis (a lead point is no
    /// nearer the axis than its own slice's, so it lies in the annulus the arc sweeps at its
    /// height). [`FarEnd::Whole`] (the cutter unchanged) where any of that is not so, or for a
    /// path not in the corner's plane.
    ///
    /// Where all of that holds but the lead itself reaches past the plane (its section's
    /// reach back across it more than the joint's distance from it, along `lead`: an arc
    /// coming back near its own joint, the circular segment of 330 degrees with a section
    /// reaching to half a unit of the axis), the run's sweep holds those points twice, its
    /// lead's and its arc's, one body overlapping itself, which no cut by a tool can be made
    /// on: [`FarEnd::Crosses`], the arc's radius at the joint and the section's reach towards
    /// its axis, for the caller's `TightArc` (decided here, before any sweep).
    fn short_of_far_end(
        &self,
        c: &mut LeadCut,
        m: &Mitre,
        (exit, dir, lead): (bool, Vec3, f64),
        arc: &Piece,
    ) -> FarEnd {
        let Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } = *arc
        else {
            return FarEnd::Whole;
        };
        if angle.abs() <= core::f64::consts::PI {
            return FarEnd::Whole;
        }
        let Ok((normal, u, _, _)) = m.frame() else {
            return FarEnd::Whole;
        };
        let (begin, end) = ends(arc);
        let far = if exit { begin } else { end };
        let n = if exit { normal } else { -normal };
        let v = n.cross(u);
        let off = m.at - centre;
        // the arc in the corner's plane: its axis along the corner's, within the zone over
        // the section's farthest point from the axis
        let span = off.length()
            + self
                .reach(m.at, off)
                .abs()
                .max(self.reach(m.at, -off).abs());
        if axis.as_vec().cross(u).length() * span > self.zone {
            return FarEnd::Whole;
        }
        let Some(side) = u.cross(far - centre).normalized() else {
            return FarEnd::Whole;
        };
        let side = side.as_vec();
        let side = if off.dot(side) < 0.0 { -side } else { side };
        let lift = off.dot(side);
        if lift <= self.zone {
            return FarEnd::Whole;
        }
        let (a, b) = (v.dot(side), n.dot(side));
        // the cutter's part beyond the plane, within the lead's length (`dir` from the joint)
        let beyond = clipped(
            &clipped(&c.cut, -a, -b, -lift),
            -dir.dot(v),
            -dir.dot(n),
            lead,
        );
        let radius = |q: &Point2| {
            let d = m.at + v * q.x + n * q.y - centre;
            (d - u * d.dot(u)).length()
        };
        let Some(e) = off.normalized() else {
            return FarEnd::Whole;
        };
        let e = e.as_vec();
        // the section's vertices: distance out from the axis and height along it
        let mut corners = Vec::with_capacity(self.outer.len());
        for g in self.outer {
            let Segment::Line { .. } = g else {
                return FarEnd::Whole;
            };
            let q = g.start();
            let p = self.origin + self.x * q.x + self.y * q.y - centre;
            corners.push((p.dot(e), p.dot(u)));
        }
        if corners.iter().any(|&(s, _)| s < -self.zone) {
            return FarEnd::Whole;
        }
        // monotone along the axis: its height turns at most twice round the loop
        let k = corners.len();
        let rises: Vec<f64> = (0..k)
            .filter_map(|i| {
                let (p, q) = (corners.get(i)?, corners.get((i + 1) % k)?);
                let dh = q.1 - p.1;
                (dh.abs() > self.zone).then_some(dh)
            })
            .collect();
        let turns = (0..rises.len())
            .filter(|&i| {
                let (p, q) = (rises.get(i), rises.get((i + 1) % rises.len()));
                matches!((p, q), (Some(p), Some(q)) if p.signum() != q.signum())
            })
            .count();
        if turns > 2 {
            return FarEnd::Whole;
        }
        // each slice's far end (one interval, the loop monotone), linear between the vertices'
        // heights: its least and greatest there
        let reach_at = |h: f64| {
            (0..k)
                .filter_map(|i| {
                    let (p, q) = (corners.get(i)?, corners.get((i + 1) % k)?);
                    let (lo, hi) = (p.1.min(q.1), p.1.max(q.1));
                    if h < lo || h > hi {
                        return None;
                    }
                    let dh = q.1 - p.1;
                    Some(if dh.abs() <= self.zone {
                        p.0.max(q.0)
                    } else {
                        p.0 + (q.0 - p.0) * (h - p.1) / dh
                    })
                })
                .fold(f64::NEG_INFINITY, f64::max)
        };
        let ends_at: Vec<f64> = corners.iter().map(|&(_, h)| reach_at(h)).collect();
        let least = ends_at.iter().copied().fold(f64::INFINITY, f64::min);
        let most = ends_at.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        // a lead point at a height whose slice ends at `end` stands no farther out along the
        // joint's radius than `end`; the beyond part's points that near the axis are no
        // farther from it than `end`, for every end the slices take: the excess (distance
        // less `end`) is convex in `end` along each edge's crossing and falls where a corner
        // enters, so it is greatest at the ends of the range or at a corner's distance out
        let out = |q: &Point2| (m.at + v * q.x + n * q.y - centre).dot(e);
        let excess = |end: f64| {
            let near = clipped(&beyond, -e.dot(v), -e.dot(n), end - off.dot(e));
            near.iter().map(radius).fold(f64::NEG_INFINITY, f64::max) - end
        };
        let at_corners = beyond.iter().map(out).filter(|&s| s > least && s < most);
        if core::iter::once(least)
            .chain(core::iter::once(most))
            .chain(at_corners)
            .any(|end| excess(end) > 0.0)
        {
            return FarEnd::Whole;
        }
        // the lead's own points beyond the plane: the section's reach back across it at the
        // joint, and at the lead's end where the lead runs towards it (the section moved by
        // `dir * lead` reaches from the joint as the joint section does from `at - dir * lead`)
        let back = self
            .reach(m.at, -side)
            .max(self.reach(m.at - dir * lead, -side));
        if back - lift > self.zone {
            let across = off - axis.as_vec() * off.dot(axis.as_vec());
            let radius = across.length();
            return FarEnd::Crosses {
                radius,
                reach: self.reach(m.at, -across / radius),
            };
        }
        let short = clipped(&c.cut, a, b, lift);
        if short.len() < 3 {
            return FarEnd::Whole;
        }
        c.cut = short;
        FarEnd::Short { a, b, lift }
    }
}

/// What [`Section::short_of_far_end`] makes of a lead's cutter next to an arc of more than a
/// half turn.
#[derive(Clone, Copy, PartialEq)]
enum FarEnd {
    /// The cutter is kept whole.
    Whole,
    /// The cutter is kept short of the arc's far end: on the joint's side of the plane
    /// `a v + b n <= lift` in the cutter's `(v, n)` coordinates.
    Short { a: f64, b: f64, lift: f64 },
    /// The lead itself reaches past the arc's far end into the arc's own sweep: the arc's
    /// `radius` at the joint and the section's `reach` towards its axis (`TightArc`).
    Crosses { radius: f64, reach: f64 },
}

/// A run's route, frame, way and cutters, decided before any run is swept.
struct Routed {
    route: Path,
    frame: Frame,
    /// Whether the run is swept by sides (module `bent`) and cut by its leads' cutters.
    by_sides: bool,
    boxes: Vec<(Frame, [Length; 3])>,
    leads_past: Vec<LeadCut>,
    /// Whether a lead's cutter is kept short of its arc's far end
    /// ([`Section::short_of_far_end`]).
    short: bool,
    /// By lead, the mitre's cut of the run (PF3469), put in place of the lead's cutter once
    /// every run is routed, but at a corner where the mitre leaves the cut undefined.
    mitre_cuts: Vec<MitreCut>,
    /// The corners whose mitre kept a lead's cutter off another line's sweep (PF4040): where
    /// a neighbouring run leaves one of them unmitred, the run is routed again.
    leans_on: Vec<usize>,
    /// For a run whose leads cross in the gap past defined mitres (PF4040), whether the boxes
    /// would take a lead's wedge ([`LeadCut::wedge`]); where no run's would, those runs keep
    /// main's boxes.
    takes_wedge: Option<bool>,
}

/// The mitre's cut of a run at a corner, in its lead cutter's frame (PF3469).
struct MitreCut {
    /// The corner's number ([`Mitre::corner`]).
    corner: usize,
    /// The box's face past the mitre plane, kept to the joint's half of the run's own arc.
    cut: Vec<Point2>,
    /// Whether the mitre leaves the cut undefined there
    /// ([`Section::mitre_misses_inner_circle`]).
    undefined: bool,
}

/// A lead's cutter ([`Section::lead_cutter`]): in `frame` (`z` the corner's axis), the outline
/// `cut` takes from the run, the outline `kept` bounding what the lead keeps and its unpadded
/// `wedge`, each extruded `height` along `z`.
struct LeadCut {
    frame: Frame,
    cut: Vec<Point2>,
    kept: Vec<Point2>,
    /// The lead's own part up to the mitre plane across the section's reach, unpadded: what
    /// the mitre-trimmed body keeps of the lead past the run's end (PF4040).
    wedge: Vec<Point2>,
    height: f64,
    /// Whether the lead is swept on its own and cut by this cutter alone, its corner's outer
    /// wedge a part of its own (PF3954): the run's two leads side by side past corners whose
    /// mitre is undefined (PF3440). The run's sweep is then never one body overlapping
    /// itself (the 295 degree sector's arc leads, crossing in the gap, gave the Boolean an
    /// operand crossing itself). Past defined mitres too, where the run's two leads cross in the
    /// gap (PF4040), the run then cut by each mitre ([`LeadCut::run_cut`])
    alone: bool,
    /// Whether the lead is swept alone because the run's two leads cross in the gap past
    /// defined mitres (PF4040); its run is then cut by the mitre ([`LeadCut::run_cut`]). A
    /// lead swept alone for any other reason is cut by the mitre's cut itself, as before
    crossing: bool,
    /// For a lead swept alone at a mitred corner, the mitre's cut of the run (PF3469: the box's
    /// face past the mitre plane, kept to the joint's half), which cuts the run ending square
    /// there (its own piece's sweep past the plane next to the corner), while [`LeadCut::cut`]
    /// stays the lead's part and cuts the lead (PF4040: the mitre's cut kept to the joint's
    /// half leaves the far end of a long lead)
    run_cut: Option<Vec<Point2>>,
}

/// The convex outline `poly` where `a x + b y + c >= 0` (one Sutherland-Hodgman pass).
fn clipped(poly: &[Point2], a: f64, b: f64, c: f64) -> Vec<Point2> {
    let f = |p: &Point2| a * p.x + b * p.y + c;
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (k, p) in poly.iter().enumerate() {
        let q = poly.get((k + 1) % poly.len()).copied().unwrap_or(*p);
        let (fp, fq) = (f(p), f(&q));
        if fp >= 0.0 {
            out.push(*p);
        }
        if (fp >= 0.0) != (fq >= 0.0) {
            let t = fp / (fp - fq);
            out.push(Point2::new(p.x + (q.x - p.x) * t, p.y + (q.y - p.y) * t));
        }
    }
    out
}

/// The corners of the prism `outline` (in `frame`'s `x, y` plane) extruded `height` along `z`,
/// with its face normals and edge directions.
fn prism(frame: &Frame, outline: &[Point2], height: f64) -> (Vec<Point3>, Vec<Vec3>) {
    let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
    let o = frame.origin();
    let mut corners = Vec::with_capacity(2 * outline.len());
    let mut dirs = vec![z];
    for (k, p) in outline.iter().enumerate() {
        let q = outline.get((k + 1) % outline.len()).copied().unwrap_or(*p);
        let e = x * (q.x - p.x) + y * (q.y - p.y);
        dirs.push(e);
        dirs.push(e.cross(z));
        let at = o + x * p.x + y * p.y;
        corners.extend([at, at + z * height]);
    }
    (corners, dirs)
}

/// A convex prism as [`prisms_apart`] takes it: its corners, and the directions of its faces
/// and edges.
type Hull = (Vec<Point3>, Vec<Vec3>);

/// Whether the two convex prisms share no volume: some axis (a face normal of either, or the
/// cross of an edge of each) on which their corners' spans are apart by more than `zone`
/// (separating axes; exact for convex bodies, a gap within the zone counted as shared; a
/// negative `zone` counts an overlap within it apart).
fn prisms_apart(a: (Vec<Point3>, Vec<Vec3>), b: (Vec<Point3>, Vec<Vec3>), zone: f64) -> bool {
    let (ca, da) = a;
    let (cb, db) = b;
    if ca.is_empty() || cb.is_empty() {
        return true;
    }
    let mut axes: Vec<Vec3> = da.iter().chain(&db).copied().collect();
    for e in &da {
        for f in &db {
            axes.push(e.cross(*f));
        }
    }
    let span = |cs: &[Point3], k: Vec3| {
        cs.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                let d = (*p - Point3::ORIGIN).dot(k);
                (lo.min(d), hi.max(d))
            })
    };
    axes.into_iter().filter_map(Vec3::normalized).any(|k| {
        let k = k.as_vec();
        let ((alo, ahi), (blo, bhi)) = (span(&ca, k), span(&cb, k));
        ahi < blo - zone || bhi < alo - zone
    })
}

/// Whether the hull `b` is apart from the cutter `a` by more than the rounding of the places
/// both are read in: so near a cutter's face, on its mitre plane, only the section tells
/// (`super::touch`, PF6845). A corner is a place and three products, a span three more, each
/// of some units in the last place of the greatest coordinate: 64 of them hold all. `lean` is
/// how far the sweep may stand out of its hull ([`Section::lean`]).
fn clear_of(a: &Hull, b: Hull, lean: f64) -> bool {
    let far = a.0.iter().chain(&b.0).fold(0.0_f64, |m, p| {
        m.max(p.x.abs()).max(p.y.abs()).max(p.z.abs())
    });
    prisms_apart(a.clone(), b, 64.0 * f64::EPSILON * far + lean)
}

/// What the frames of closed `path` turn by the way round, back at the start of its first piece:
/// its pieces and corners, the closing joint read by the path's own rule as [`Path::alike`]
/// reads it in a run that goes on through it.
///
/// # Errors
///
/// A [`Defect`] for a path whose stations do not place; [`Refusal::Path`] for one that doubles
/// back where it closes, as the walls refuse it.
fn turn_round(path: &Path) -> Result<Rotation, MakeError> {
    let end = frames(path, &[Stop::At(1.0)]).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let end = end.first().ok_or(MakeError::Defect(Defect::Interval))?;
    let (first, _, _) = path
        .joints()
        .next()
        .ok_or(MakeError::Defect(Defect::Interval))?;
    let start = first
        .tangents()
        .ok_or(MakeError::Defect(Defect::Interval))?
        .0;
    if (start.as_vec() - end.tangent.as_vec()).length() <= path.smooth() {
        return Ok(end.turn);
    }
    let (_, turn, _) = corner_turn(end.tangent, start, end.at, 0)?;
    Ok(turn.after(&end.turn))
}

/// One run: its given pieces in order, the corner it leaves and the one it arrives at.
struct Run {
    pieces: Vec<usize>,
    entry: Option<Mitre>,
    exit: Option<Mitre>,
}

/// A run's entry lead: the line `pre` long on its start's tangent `t0`, ending at its start
/// `a0`.
fn entry_lead(a0: Point3, t0: UnitVec3, pre: f64) -> Piece {
    Piece::Line {
        from: a0 - t0.as_vec() * pre,
        to: a0,
    }
}

/// A run's exit lead: the line `post` long on its end's tangent `t1`, from its end `b1`.
fn exit_lead(b1: Point3, t1: UnitVec3, post: f64) -> Piece {
    Piece::Line {
        from: b1,
        to: b1 + t1.as_vec() * post,
    }
}

/// Whether the two lead cutters share volume (their prisms not apart by the zone).
fn overlapping(p: &LeadCut, q: &LeadCut, zone: f64) -> bool {
    !prisms_apart(
        prism(&p.frame, &p.cut, p.height),
        prism(&q.frame, &q.cut, q.height),
        -zone,
    )
}

/// Two lead cutters of one run standing on one span (their frames' `z` along one axis, either
/// way, and their prisms' ends at one height each within `zone`): `p`'s frame and `outline`
/// (in `q`'s frame) in it. `None` where they do not.
fn common(p: &LeadCut, q: &LeadCut, outline: &[Point2], zone: f64) -> Option<(Frame, Vec<Point2>)> {
    let (o, x, y, z) = (
        p.frame.origin(),
        p.frame.x().as_vec(),
        p.frame.y().as_vec(),
        p.frame.z().as_vec(),
    );
    let (qo, qx, qy, qz) = (
        q.frame.origin(),
        q.frame.x().as_vec(),
        q.frame.y().as_vec(),
        q.frame.z().as_vec(),
    );
    let along = qz.dot(z);
    if (qz - z * along).length() > G1_TANGENTS {
        return None;
    }
    let base = (qo - o).dot(z);
    let (a, b) = (base, base + q.height * along);
    if (a.min(b)).abs() > zone || (a.max(b) - p.height).abs() > zone {
        return None;
    }
    let cut = outline
        .iter()
        .map(|c| {
            let w = qo + qx * c.x + qy * c.y - o;
            Point2::new(w.dot(x), w.dot(y))
        })
        .collect();
    Some((p.frame, cut))
}

fn runs(c: &Cuts) -> Vec<Run> {
    let n = c.before.len();
    let starts: Vec<usize> = (0..n)
        .filter(|&i| c.before.get(i).is_some_and(Option::is_some))
        .collect();
    let at = |i: usize| c.before.get(i).copied().flatten();
    let mut out = Vec::new();
    if c.closed && c.closing.is_none() {
        // runs from cut to cut, the last one on through the start
        for (k, &s) in starts.iter().enumerate() {
            let e = starts
                .get(k + 1)
                .copied()
                .unwrap_or_else(|| starts.first().copied().unwrap_or(0) + n);
            out.push(Run {
                pieces: (s..e).map(|i| i % n).collect(),
                entry: at(s),
                exit: at(e % n),
            });
        }
        return out;
    }
    let mut bounds = vec![0];
    bounds.extend(starts.iter().copied().filter(|&s| s > 0));
    bounds.push(n);
    for w in bounds.windows(2) {
        let &[s, e] = w else { continue };
        out.push(Run {
            pieces: (s..e).collect(),
            entry: if s == 0 { c.closing } else { at(s) },
            exit: if e == n { c.closing } else { at(e) },
        });
    }
    out
}

/// A cut run or a union of them: its body, its walls by given piece and its caps.
pub(super) struct Part {
    pub(super) body: Brep,
    pub(super) walls: Vec<PieceWalls>,
    /// Every face of the sweep's start cap the part holds ([`SweepFaces::start`]).
    pub(super) start: Vec<FaceId>,
    /// Every face of the sweep's end cap the part holds ([`SweepFaces::end`]).
    pub(super) end: Vec<FaceId>,
    /// Walls that may be buried in another part (a bend's side, module `bent`): `None`
    /// where the part has no face for the segment or a union buried it.
    pub(super) loose: Vec<LooseWalls>,
    /// The faces at the cut corners that are no piece's wall ([`SweepFaces::corners`]), each
    /// with every face a cut or a union made of it.
    pub(super) at_corners: Vec<AtCorner>,
    /// What the part's sweeps left out ([`SweepFaces::warnings`]), on the part's own faces
    /// and vertices: carried through each cut and union (PF3539), a warning whose entity a
    /// union buries going with it.
    pub(super) warnings: Vec<Warning>,
}

/// `warnings` with their faces taken by `face` and their vertices by `vertex`, each warning
/// once, on the first entity it maps to; a warning on an entity they lose, or on another
/// kind (a region's or an edge's: the cuts and unions do not track regions, and no sweep
/// warns on an edge), goes on `solid`, the new body's first solid region (PF3374: what a
/// sweep left out stays said through every join, one warning per record on the body).
pub(super) fn warned(
    warnings: Vec<Warning>,
    face: &dyn Fn(FaceId) -> Vec<FaceId>,
    vertex: &dyn Fn(VertexId) -> Option<VertexId>,
    solid: Option<Entity>,
) -> Vec<Warning> {
    warnings
        .into_iter()
        .filter_map(|w| {
            let to = match w.entity {
                Entity::Face(f) => face(f).first().copied().map(Entity::Face),
                Entity::Vertex(v) => vertex(v).map(Entity::Vertex),
                _ => None,
            };
            Some(Warning {
                entity: to.or(solid)?,
                ..w
            })
        })
        .collect()
}

/// The first solid region of `body`, where [`warned`] puts a warning whose entity a join
/// left nothing of.
pub(super) fn solid_of(body: &Brep) -> Option<Entity> {
    body.lumps().next().map(Entity::Region)
}

/// Where vertex `v` of the one body an edit changed went: the vertex it merged into, else
/// one made from it, else itself unless removed (the vertex analogue of `kept_in`).
fn vertex_kept_in(changes: &Changes, v: VertexId) -> Option<VertexId> {
    let vs = &changes.vertices;
    if let Some(m) = vs.merged.iter().find(|m| m.absorbed.contains(&v)) {
        return Some(m.survivor);
    }
    if let Some((id, _)) = vs
        .created
        .iter()
        .find(|(_, os)| os.contains(Origin::Vertex(v)))
    {
        return Some(*id);
    }
    (!vs.removed.contains(&v)).then_some(v)
}

/// Where vertex `v` of operand `k` of a Boolean or a stitch went: the vertex made from it,
/// else the one it merged into; operand 0's keeps its id where the result holds it.
pub(super) fn vertex_taken(
    body: &Brep,
    changes: &Changes,
    k: usize,
    v: VertexId,
) -> Option<VertexId> {
    let o = Origin::Operand(Operand::from_raw(u32::try_from(k).ok()?), Entity::Vertex(v));
    let vs = &changes.vertices;
    vs.created
        .iter()
        .find(|(_, os)| os.contains(o))
        .map(|(id, _)| *id)
        .or_else(|| {
            vs.merged
                .iter()
                .find(|m| m.taken.contains(&o))
                .map(|m| m.survivor)
        })
        .or_else(|| {
            (k == 0).then_some(())?;
            vs.merged
                .iter()
                .find(|m| m.absorbed.contains(&v))
                .map(|m| m.survivor)
                .or_else(|| body.vertex(v).map(|_| v))
        })
}

/// A face at a cut corner ([`SweepFaces::corners`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct AtCorner {
    /// The corner's number ([`Stop::Corner`]).
    corner: usize,
    /// A lead's wall, by `(loop, segment)`, or `None` for a face on the mitre plane.
    lead: Option<(usize, usize)>,
    /// Whether the mitre's own cut of a run left it there: every such face of one corner was made by one
    /// plane.
    cut: bool,
    face: FaceId,
}

/// `at` with each face taken by `map` to every face made of it.
fn descended(at: Vec<AtCorner>, map: &impl Fn(FaceId) -> Vec<FaceId>) -> Vec<AtCorner> {
    at.into_iter()
        .flat_map(|a| {
            map(a.face)
                .into_iter()
                .map(move |face| AtCorner { face, ..a })
        })
        .collect()
}

/// Every face of a Boolean's left operand's face `f` in its result, each once: `f` while it
/// is live (neither removed nor absorbed; a split keeps `f`'s id on one piece), the face it
/// merged into, and each piece made of it (`Changes::faces::split_of`, the new faces whose
/// origin it is, and the survivors that took such a piece in).
fn kept_all(changes: &Changes, f: FaceId) -> Vec<FaceId> {
    changes.faces.kept(f)
}

/// Every face of a Boolean's right operand's (operand 1) face `g` in its result: each piece
/// made of it and the face it merged into.
fn taken_all(changes: &Changes, g: FaceId) -> Vec<FaceId> {
    let o = Origin::Operand(Operand::from_raw(1), Entity::Face(g));
    changes
        .faces
        .created
        .iter()
        .filter(|(_, os)| os.contains(o))
        .map(|(id, _)| *id)
        .chain(
            changes
                .faces
                .merged
                .iter()
                .filter(|m| m.taken.contains(&o))
                .map(|m| m.survivor),
        )
        .collect()
}

/// A path piece's index and its walls that may be buried, `[loop][segment]`.
pub(super) type LooseWalls = (usize, Vec<Vec<Option<Wall>>>);

/// `walls` with their faces taken by `map`, a face it loses `None`.
fn loosely(walls: Vec<LooseWalls>, map: &impl Fn(FaceId) -> Option<FaceId>) -> Vec<LooseWalls> {
    walls
        .into_iter()
        .map(|(piece, loops)| {
            let loops = loops
                .into_iter()
                .map(|l| {
                    l.into_iter()
                        .map(|w| w.and_then(|w| moved(w, map)))
                        .collect()
                })
                .collect();
            (piece, loops)
        })
        .collect()
}

/// A path piece's index and its walls, `[loop][segment]`.
pub(super) type PieceWalls = (usize, Vec<Vec<Wall>>);

/// `w` with its faces taken by `map`; `None` where one has gone.
fn moved(w: Wall, map: &impl Fn(FaceId) -> Option<FaceId>) -> Option<Wall> {
    Some(match w {
        Wall::OnAxis => Wall::OnAxis,
        Wall::Buried => Wall::Buried,
        Wall::Face(f) => Wall::Face(map(f)?),
        Wall::Split { before, after } => Wall::Split {
            before: map(before)?,
            after: map(after)?,
        },
        Wall::Pieces(fs) => Wall::Pieces(fs.into_iter().map(map).collect::<Option<_>>()?),
    })
}

fn carried(
    walls: Vec<PieceWalls>,
    map: &impl Fn(FaceId) -> Option<FaceId>,
) -> Result<Vec<PieceWalls>, MakeError> {
    walls
        .into_iter()
        .map(|(piece, loops)| {
            let lost = || MakeError::Unsupported(Unsupported::CornerWallLost { piece });
            loops
                .into_iter()
                .map(|l| {
                    l.into_iter()
                        .map(|w| moved(w, map).ok_or_else(lost))
                        .collect::<Result<Vec<Wall>, MakeError>>()
                })
                .collect::<Result<Vec<_>, MakeError>>()
                .map(|l| (piece, l))
        })
        .collect()
}

/// The wall of these faces, each named once: one is [`Wall::Face`], two are [`Wall::Split`] and
/// more [`Wall::Pieces`]; none, [`Wall::Buried`].
pub(super) fn wall_of(faces: Vec<FaceId>) -> Wall {
    let mut once: Vec<FaceId> = Vec::with_capacity(faces.len());
    for f in faces {
        if !once.contains(&f) {
            once.push(f);
        }
    }
    match once[..] {
        [] => Wall::Buried,
        [f] => Wall::Face(f),
        [before, after] => Wall::Split { before, after },
        _ => Wall::Pieces(once),
    }
}

/// `w` carried through a union by `map`: every face the union makes of its faces (a leg another
/// one runs through is left in several, issue 638). A face it leaves none of lies inside the
/// other operand (or face to face with it) and is left out, and the wall is [`Wall::Buried`]
/// where none is left, as round a closed path whose sides meet the profile's inner walls are
/// (PF3072, PF3073; SolidCraft's history names only the faces left).
fn united(w: Wall, map: &dyn Fn(FaceId) -> Vec<FaceId>) -> Wall {
    if matches!(w, Wall::OnAxis | Wall::Buried) {
        return w;
    }
    wall_of(w.faces().into_iter().flat_map(map).collect())
}

/// `walls` carried: a wall `may` holds (by piece, loop and segment) by `all`, every face made of
/// a face, as [`united`]; any other by `one`, the one that stands for it, as [`carried`]
/// ([`Unsupported::CornerWallLost`] where `one` leaves it no face: what else a union made of such
/// a wall, a later one may take in with no part lost).
fn through(
    walls: Vec<PieceWalls>,
    one: &dyn Fn(FaceId) -> Option<FaceId>,
    all: &dyn Fn(FaceId) -> Vec<FaceId>,
    may: &dyn Fn(usize, usize, usize) -> bool,
) -> Result<Vec<PieceWalls>, MakeError> {
    walls
        .into_iter()
        .map(|(piece, loops)| {
            let lost = || MakeError::Unsupported(Unsupported::CornerWallLost { piece });
            loops
                .into_iter()
                .enumerate()
                .map(|(l, segs)| {
                    segs.into_iter()
                        .enumerate()
                        .map(|(g, w)| {
                            if may(piece, l, g) {
                                Ok(united(w, all))
                            } else {
                                moved(w, &one).ok_or_else(lost)
                            }
                        })
                        .collect::<Result<Vec<Wall>, MakeError>>()
                })
                .collect::<Result<Vec<_>, MakeError>>()
                .map(|l| (piece, l))
        })
        .collect()
}

/// `path` swept by the walls in one piece, a region's asked whether it runs into itself
/// ([`crossing`]).
fn whole_path(
    profile: Profile<'_>,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
) -> Result<Swept, MakeError> {
    let made = walls::built(profile, joins, plane, path, *cx.doc)?;
    match profile {
        Profile::Region(r) => crossing::clear(made, r, plane, path, asks, cx),
        Profile::Chain(_) => Ok(Swept::Made(made)),
    }
}

fn joined(e: BooleanError) -> MakeError {
    match e {
        BooleanError::Cancelled => MakeError::Stopped(Stopped),
        e => MakeError::Unsupported(Unsupported::CornerJoin(e)),
    }
}

/// The plain sweep of `profile`, placed in `plane`, along `path`, a path [`takes`] takes
/// (module docs), or two of its pieces found to meet ([`crossing`]), which `asks` pays for.
pub(super) fn plain(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
) -> Result<Swept, MakeError> {
    swept(
        Profile::Region(profile),
        joins,
        plane,
        path,
        false,
        asks,
        cx,
    )
}

/// The plain sweep of `profile`, placed in `plane`, along `path`, two pieces of which cross or
/// are not shown to keep clear (`met`): cut at every corner and the runs united, as round a
/// closed path of lines that crosses itself ([`lines_cross`], PF4042), so what two runs share is
/// one volume of the body (issue 638).
///
/// # Errors
///
/// `met`'s refusal where the runs are not united: a run crosses itself (a loop of lines and arcs with
/// no corner in it), the section has a hole and an arc of the path meets another piece, a corner
/// is not cut by its mitre on a path with an arc
/// ([`Taken::IfMitred`]), or a run or the union is refused or not supported. Two legs refused
/// where they touch ([`crossing::Back::touching`]), a [`Defect`], a spent budget and
/// [`MakeError::Stopped`] come back as they are.
pub(super) fn parted(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    met: Met,
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    if path.corners().next().is_none() {
        return Err(met.refusal());
    }
    // the Boolean leaves curves whose end poles coincide where a tube's arc runs through another
    // leg and its bore (the right volume, `CurveShape` in the full check)
    if !profile.holes().is_empty() {
        let res = cx.doc.resolution();
        let axes = (plane.x().as_vec(), plane.y().as_vec());
        let path = (path, path.is_closed(res));
        let outer = profile.outer().segments();
        if crossing::Back::of(outer, axes, path, [None; 2], res.zone().mm())?
            .arc_near(asks, cx.stop)?
        {
            return Err(met.refusal());
        }
    }
    match swept(Profile::Region(profile), joins, plane, path, true, asks, cx) {
        Ok(Swept::Made(made)) => Ok(made),
        // a run crosses itself: the pieces first proved to cross
        Ok(Swept::Meet(run)) => Err(if met.proved() { met } else { run }.refusal()),
        Err(e @ MakeError::Refused(Refusal::PiecesMeet { .. })) => Err(e),
        Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => {
            Err(met.refusal())
        }
        // a defect, a spent budget and a stop come back as they are
        Err(e) => Err(e),
    }
}

/// The open sweep's walls of the chain `profile`, placed in `plane`, along `path`, a path
/// [`takes`] takes (module docs, "Sheets"): each run's sheet cut back to its mitre planes and
/// the runs stitched, where every cut corner's runs meet on one curve
/// ([`meets`]); otherwise [`Unsupported::CornerOnArc`] for the first corner where they
/// do not.
pub(super) fn open(
    profile: &Polycurve,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    // a sheet's pieces are not asked
    let mut none = Budget::new(0);
    let mut asks = Asks::new(&mut none);
    match swept(
        Profile::Chain(profile),
        joins,
        plane,
        path,
        false,
        &mut asks,
        cx,
    )? {
        Swept::Made(made) => Ok(made),
        Swept::Meet(met) => Err(met.refusal()),
    }
}

/// One run as it is swept: its given pieces, the route with its leads, the frame it starts
/// in, its sections at its two ends and its leads' lengths.
struct Planned {
    /// The corners cut at its start and its end (a chain's section in the mitre plane is
    /// not cut).
    entry: Option<Mitre>,
    exit: Option<Mitre>,
    /// Whether the runs part at its exit corner, the gap to be filled.
    parted: bool,
    run: Run,
    given: Vec<Piece>,
    core: Path,
    start: (Point3, Vec3, Vec3),
    end: (Point3, Vec3, Vec3),
    pre: f64,
    post: f64,
    t0: UnitVec3,
    t1: UnitVec3,
    /// The run's free rims, at the open path's start and end ([`gap::Rim`]).
    rims: (Option<gap::Rim>, Option<gap::Rim>),
}

/// Whether the two runs at the cut corner `m` meet on one curve of its mitre plane: each
/// point of the section arriving there (`end`) reaches the plane along a line or a lead on
/// both sides, never along an arc's walls. The leaving run's section is the arriving one
/// turned through the corner, which takes a point's height over the plane to its opposite.
/// So a point short of the plane (behind, along its normal) before the joint reaches it on
/// both runs' leads, and they meet; one past it (ahead) reaches it on the arriving piece
/// before the joint and on the leaving piece after it. Next to an arc piece on either side
/// the runs meet only where the section lies wholly behind the plane, within the zone; where
/// an arc carries a point to the plane its two runs reach it in different places, and the
/// gap between them is filled (module `gap`, PF1536).
///
/// The arriving arc carries a point of the arriving section `end` past the plane, the leaving
/// arc one of the leaving section `start` short of it. A square section is one at the joint
/// on both sides as far as the plane goes (its heights agree); a tilted one (kc-make7) is
/// turned through the corner, so each side's heights are its own section's.
fn meets(
    m: &Mitre,
    end: &Section<'_>,
    start: &Section<'_>,
    arriving_arc: bool,
    leaving_arc: bool,
) -> Result<bool, MakeError> {
    let (normal, ..) = m.frame()?;
    Ok((!arriving_arc || end.reach(m.at, normal) <= end.zone)
        && (!leaving_arc || start.reach(m.at, -normal) <= start.zone))
}

/// Whether the section `at` lies in the mitre plane of `m` and square to the path's unit
/// tangent `t` there (along the corner's axis, so the turn through the corner keeps it),
/// within the zone.
fn in_plane(m: &Mitre, at: &Section<'_>, t: Vec3) -> Result<bool, MakeError> {
    let (normal, ..) = m.frame()?;
    Ok([normal, -normal, t, -t]
        .iter()
        .all(|&d| at.reach(m.at, d) <= at.zone))
}

/// Where face `g` of operand `k` of a stitch went.
pub(crate) fn stitched_face(changes: &Changes, k: usize, g: FaceId) -> Option<FaceId> {
    let o = Origin::Operand(Operand::from_raw(u32::try_from(k).ok()?), Entity::Face(g));
    changes
        .faces
        .created
        .iter()
        .find(|(_, os)| os.contains(o))
        .map(|(id, _)| *id)
        .or_else(|| {
            changes
                .faces
                .merged
                .iter()
                .find(|m| m.taken.contains(&o))
                .map(|m| m.survivor)
        })
}

/// The pieces, not yet cut at their corners (`meet`), of each run whose two leads are swept
/// alone (PF3954) and whose lines' mitres meet inside the section once the run ends square
/// at both its cut corners ([`walls::mitres_meet`] on the run's own pieces, placed as the run
/// carries the section): the walls would refuse such a run `MitresMeet`, so its lines are
/// cut at their corners too (PF3073's route, PF3982: the sector's radii past 295 degrees,
/// the mitre at the apex on the gap side reaching past their far ends).
///
/// # Errors
///
/// A [`Defect`] when a station does not place or a corner has no bisector.
fn square_meets(
    profile: &Region,
    planned: &[Planned],
    prepared: &[Routed],
    meet: &[bool],
    res: Resolution,
) -> Result<Vec<usize>, MakeError> {
    let mut out = Vec::new();
    for (p, r) in planned.iter().zip(prepared) {
        let alone = r.leads_past.len() == 2 && r.leads_past.iter().all(|c| c.alone);
        if !alone || p.given.len() < 2 {
            continue;
        }
        let (a0, px, _) = p.start;
        let frame =
            Frame::new(a0, p.t0.as_vec(), px).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let lines = walls::mitres_meet(profile, &frame, &p.core, res.zone().mm())?;
        for (k, &meets) in lines.iter().enumerate() {
            if let (true, Some(&i)) = (meets, p.run.pieces.get(k))
                && !meet.get(i).copied().unwrap_or(false)
            {
                out.push(i);
            }
        }
    }
    Ok(out)
}

/// [`plain`] or [`open`]; `part`: every corner is cut, whatever the section ([`parted`]).
#[allow(clippy::too_many_lines)]
fn swept(
    profile: Profile<'_>,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    part: bool,
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
) -> Result<Swept, MakeError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    // a closed path started inside a piece is swept as from its first corner, the piece
    // whole, so the result does not depend on where the path starts (PF4039, module `started`)
    if let Some(r) = started::restarted(path, plane, res)? {
        let made = swept(profile, joins, &r.plane, &r.path, part, asks, cx);
        return Ok(match made.map_err(|e| r.error(e))? {
            Swept::Made(made) => Swept::Made(Made {
                body: made.body,
                faces: r.named(made.faces),
            }),
            Swept::Meet(met) => Swept::Meet(met.renamed(|k| r.piece(k))),
        });
    }
    // the section mirrored about the path ([`bent::mirror_symmetric`]), decided once: only then a
    // line whose mitres meet is cut, or the path swept in its smooth runs (or for a section
    // [`bent::reaches_in`] takes, PF4274)
    let mirror = match profile {
        Profile::Region(r) => bent::mirror_symmetric(r, plane, path, zone),
        Profile::Chain(_) => false,
    };
    let (mut meet, meet_taken) = match profile {
        Profile::Region(_) if part => {
            // each line is its own run, so a path of lines has every corner cut by its mitre
            let lines = path
                .joints()
                .all(|(p, _, _)| matches!(p, Piece::Line { .. }));
            let taken = if mirror || lines {
                Taken::Sure
            } else {
                Taken::IfMitred
            };
            (vec![true; path.joints().count()], taken)
        }
        Profile::Region(r) if path.corners().next().is_some() => {
            meets_cut(r, plane, path, res, mirror)?
        }
        _ => (Vec::new(), Taken::No),
    };
    let bent_taken = match profile {
        Profile::Region(r) => bent_runs(r, plane, path, res, mirror)?,
        Profile::Chain(_) => Taken::No,
    };
    let every = bent_taken != Taken::No;
    // a route taken only where every run is cut by the mitre at each of its cut corners
    // (PF4361): checked once the runs are routed, before any sweep
    let if_mitred = bent_taken == Taken::IfMitred || (!every && meet_taken == Taken::IfMitred);
    // every corner cut already: the lifted lines add nothing
    if every && meet_taken == Taken::IfMitred {
        meet.clear();
    }
    let Some(mut c) = cuts(path, res, &meet, every) else {
        return whole_path(profile, joins, plane, path, asks, cx);
    };
    let pieces: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let n = pieces.len();
    // the stations at each piece's start (a corner's leaving side): the profile's place there
    let stops: Vec<Stop> = pieces.iter().map(|&(_, f)| Stop::At(f)).collect();
    let stations = frames(path, &stops).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let first = stations
        .first()
        .ok_or(MakeError::Defect(Defect::Interval))?;
    let offset = plane.origin().distance(first.at);
    let tilt = (plane.z().as_vec() - first.tangent.as_vec()).length();
    // a chain tilted from the path is carried rigidly round the corners (kc-make7): each run
    // swept tilted ([`walls::tilted`]), the gaps where its runs part filled on the arc's side
    let tilted = matches!(profile, Profile::Chain(_))
        && walls::tilted(plane.z().as_vec(), first.tangent.as_vec());
    if !(offset <= zone && (tilt <= G1_TANGENTS || tilted)) {
        return Err(MakeError::Refused(Refusal::Placement { offset, tilt }));
    }
    // on the routes of lines whose mitres meet or smooth runs, a section reaching to within
    // the corner band of an arc piece's axis: their runs do not turn its edge or vertex there
    // in place as the walls do (sweep-review-5 FIX 1), so it is refused before any run is
    // built ([`bent::on_axis`])
    if let Profile::Region(r) = profile
        && (every || meet.contains(&true))
        && let Some(e) = bent::on_axis(r, plane, (path, path.is_closed(res)), zone)?
    {
        // a route taken only where every run is mitred (PF4361) is the walls' as before
        if if_mitred {
            return whole_path(profile, joins, plane, path, asks, cx);
        }
        return Err(e);
    }
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let outer = match profile {
        Profile::Region(r) => r.outer().segments(),
        Profile::Chain(c) => c.segments(),
    };
    let section = |(origin, x, y): (Point3, Vec3, Vec3)| Section {
        outer,
        origin,
        x,
        y,
        zone,
    };
    let is_arc = |i: usize| matches!(pieces.get(i), Some((Piece::Arc { .. }, _)));

    // Every run planned before any is built, so a corner whose runs do not meet is refused
    // at the cost of the plan alone.
    let plan = |c: &Cuts| -> Result<Vec<Planned>, MakeError> {
        let mut planned = Vec::new();
        for run in runs(c) {
            let Some(&s) = run.pieces.first() else {
                continue;
            };
            let given: Vec<Piece> = run
                .pieces
                .iter()
                .filter_map(|&i| pieces.get(i).map(|p| p.0))
                .collect();
            let (Some(head), Some(tail)) = (given.first(), given.last()) else {
                continue;
            };
            let st = stations.get(s).ok_or(MakeError::Defect(Defect::Interval))?;
            let (px, py) = (st.turn.apply(x), st.turn.apply(y));
            let t0 = head
                .tangents()
                .ok_or(MakeError::Defect(Defect::Interval))?
                .0;
            let t1 = tail
                .tangents()
                .ok_or(MakeError::Defect(Defect::Interval))?
                .1;
            let (a0, b1) = (ends(head).0, ends(tail).1);
            let core = path.alike(&given, res)?;
            let end_turn = match run.exit {
                Some(_) => {
                    frames(&core, &[Stop::At(1.0)])
                        .map_err(|e| MakeError::Defect(Defect::Station(e)))?
                        .first()
                        .ok_or(MakeError::Defect(Defect::Interval))?
                        .turn
                }
                None => Rotation::IDENTITY,
            };
            let start = (a0, px, py);
            let end = (b1, end_turn.apply(px), end_turn.apply(py));
            // a chain's runs that part at the corner get the gap filled (module `gap`)
            let parted = match (profile, run.exit) {
                (Profile::Chain(_), Some(m)) => {
                    let last = run.pieces.last().copied().unwrap_or(s);
                    let next = (last + 1) % n;
                    let st = stations
                        .get(next)
                        .ok_or(MakeError::Defect(Defect::Interval))?;
                    let start = (st.at, st.turn.apply(x), st.turn.apply(y));
                    !meets(
                        &m,
                        &section(end),
                        &section(start),
                        is_arc(last),
                        is_arc(next),
                    )?
                }
                _ => false,
            };
            // A chain's section lying in a mitre plane (along the corner's axis) ends its run
            // there as it is: no lead and no cut, its edge the neighbour's (the turn through the
            // corner keeps the axis). A cut there would only touch the run along that edge.
            let cut = |m: Option<Mitre>,
                       at: (Point3, Vec3, Vec3),
                       t: UnitVec3|
             -> Result<Option<Mitre>, MakeError> {
                match (profile, m) {
                    (Profile::Chain(_), Some(m)) if in_plane(&m, &section(at), t.as_vec())? => {
                        Ok(None)
                    }
                    (_, m) => Ok(m),
                }
            };
            let entry = cut(run.entry, start, t0)?;
            let exit = cut(run.exit, end, t1)?;
            let pre = entry.map_or(Ok(0.0), |m| section(start).lead(&m, false))?;
            let post = exit.map_or(Ok(0.0), |m| section(end).lead(&m, true))?;
            // the free rims (an open path's ends): the section's plane there, facing the run
            let rim = |at: Point3, (x, y): (Vec3, Vec3), into: Vec3| {
                let n = x.cross(y);
                gap::Rim {
                    at,
                    x,
                    y,
                    inward: if n.dot(into) < 0.0 { -n } else { n },
                }
            };
            let open_end = !c.closed;
            let rims = (
                (open_end && run.entry.is_none()).then(|| rim(a0, (px, py), t0.as_vec())),
                match (open_end, run.exit) {
                    (true, None) => {
                        let turn = frames(&core, &[Stop::At(1.0)])
                            .map_err(|e| MakeError::Defect(Defect::Station(e)))?
                            .first()
                            .ok_or(MakeError::Defect(Defect::Interval))?
                            .turn;
                        Some(rim(b1, (turn.apply(px), turn.apply(py)), -t1.as_vec()))
                    }
                    _ => None,
                },
            );
            planned.push(Planned {
                entry,
                exit,
                parted,
                run,
                given,
                core,
                start,
                end,
                pre,
                post,
                t0,
                t1,
                rims,
            });
        }
        Ok(planned)
    };

    let arc = |p: &Piece| match *p {
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } => Some((centre, axis, angle)),
        Piece::Line { .. } | Piece::Helix { .. } => None,
    };
    // a given piece's sweep, the section `sec` at its start, held in convex prisms, as
    // [`prisms_apart`] takes them: a line's band across `u`, an arc's annulus sectors
    let sweep_hulls = |sec: &Section<'_>, piece: &Piece, u: Vec3, through: bool| -> Vec<Hull> {
        match *piece {
            Piece::Line { from, to } => sec.band(from, to, u).into_iter().collect(),
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => sec.arc_hulls(centre, axis, start, angle, through),
            Piece::Helix { .. } => Vec::new(),
        }
    };
    let round = path.is_closed(res);
    let before = |i: usize| i.checked_sub(1).or_else(|| round.then(|| n - 1));
    let after = |i: usize| (i + 1 < n).then_some(i + 1).or_else(|| round.then_some(0));
    let route_asked = Route::of(path, round, outer, (plane.origin(), x, y));
    // what a run on through the close of a closed path turns by the way round, back at the
    // start: such a run sweeps each piece past the close with the section turned so before the
    // piece's own station turns it
    let way_round = if round { Some(turn_round(path)?) } else { None };
    // each run's route (its leads and given pieces), frame, whether it sweeps by sides, and its
    // cutters, for every run before any is swept: a run refused for its cutters
    // ([`bent::tight`]) costs no sweep
    let routed = |p: &Planned, known: &[usize]| -> Result<Routed, MakeError> {
        let (a0, px, py) = p.start;
        let b1 = p.end.0;
        let (t0, t1, pre, post) = (p.t0, p.t1, p.pre, p.post);
        let s = p.run.pieces.first().copied().unwrap_or(0);
        let mut route = Vec::with_capacity(p.given.len() + 2);
        if p.entry.is_some() {
            route.push(entry_lead(a0, t0, pre));
        }
        route.extend_from_slice(&p.given);
        if p.exit.is_some() {
            route.push(exit_lead(b1, t1, post));
        }
        let route = path.alike(&route, res)?;
        let frame = if s == 0 && p.entry.is_none() {
            *plane
        } else {
            // a tilted run's frame is its carried section's (kc-make7)
            let z = if tilted { px.cross(py) } else { t0.as_vec() };
            Frame::new(a0 - t0.as_vec() * pre, z, px)
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?
        };
        // a smooth run reaching past a bend's axis is swept apart there (module `bent`, as
        // SolidCraft's `cornered` sweeps each run by `swept_run`); its leads are lines on
        // its tangents, so the bend is smooth to them
        let by_sides = match profile {
            Profile::Region(r) => every && bent::takes(r, &frame, &route, zone, false)?,
            Profile::Chain(_) => false,
        };
        let mut boxes = Vec::with_capacity(2);
        let mut leads_past: Vec<LeadCut> = Vec::with_capacity(2);
        // by lead, the mitre's cut of the run (PF3469): the box's whole face past the mitre
        // plane, kept short of an arc's far end as the lead's is
        let mut mitre_cuts: Vec<MitreCut> = Vec::with_capacity(2);
        // by lead, the given piece it goes on from
        let mut lead_of = Vec::with_capacity(2);
        // by lead, its mitre and whether it is the run's exit
        let mut lead_at: Vec<(Mitre, bool)> = Vec::with_capacity(2);
        if let (Some(head), Some(tail)) = (p.given.first(), p.given.last()) {
            for (m, exit, at, dir, lead, piece) in [
                (p.entry, false, p.start, -t0.as_vec(), pre, head),
                (p.exit, true, p.end, t1.as_vec(), post, tail),
            ] {
                let Some(m) = m else { continue };
                let boxed = section(at).cutter(&m, exit, dir, lead, arc(piece))?;
                // a solid's run is cut by the mitre (PF3469, Brett 12-13: the mitre-trimmed
                // body, as the pin and SolidCraft build it): the box's face past the mitre
                // plane, its own piece's sweep there included. The lead's part past the
                // plane alone decides the route below (what it meets of the run's other
                // pieces) and cuts a run swept by sides (module `bent`)
                if let Profile::Region(r) = profile {
                    let mut c = section(at).lead_cutter(&m, exit, dir, lead, &boxed, false)?;
                    // past a half turn the arc comes back round into its lead's strip: the
                    // cutter kept short of the arc's far end where that is the swept set
                    // (PF3571)
                    let k_own = if exit {
                        p.given.len().saturating_sub(1)
                    } else {
                        0
                    };
                    let far = if !by_sides && r.holes().is_empty() {
                        section(at).short_of_far_end(&mut c, &m, (exit, dir, lead), piece)
                    } else {
                        FarEnd::Whole
                    };
                    if let FarEnd::Crosses { radius, reach } = far {
                        return Err(MakeError::Refused(Refusal::TightArc {
                            piece: p.run.pieces.get(k_own).copied().unwrap_or(s),
                            radius,
                            reach,
                        }));
                    }
                    let mut whole = section(at)
                        .lead_cutter(&m, exit, dir, lead, &boxed, true)?
                        .cut;
                    if let FarEnd::Short { a, b, lift } = far {
                        whole = clipped(&whole, a, b, lift);
                    }
                    if let Some((a, b, lift)) = section(at).joint_half(&m, exit, piece) {
                        whole = clipped(&whole, a, b, lift);
                    }
                    let mut undefined = section(at).mitre_misses_inner_circle(&m, exit, piece);
                    // kept to its own piece's side of the joint where the run goes on: the
                    // mitre trims its own piece's sweep only (sweep-review-1: the 60 degree
                    // sector, the box's face at one end of the run of the two radii reaching
                    // across into the other radius's sweep past the apex's mitre). Its own
                    // piece runs on through a joint inside one line or one circle's arc (a
                    // path started inside a piece): the joint is the run's next one from the
                    // cut corner that is not
                    let smooth = |j: usize| match (p.given.get(j), p.given.get(j + 1)) {
                        (Some(a), Some(b)) => one_piece(a, b, zone),
                        _ => false,
                    };
                    let mut own = (k_own, k_own);
                    if exit {
                        while own.0 > 0 && smooth(own.0 - 1) {
                            own.0 -= 1;
                        }
                    } else {
                        while own.1 + 1 < p.given.len() && smooth(own.1) {
                            own.1 += 1;
                        }
                    }
                    let neighbour = if exit {
                        joint_bound(&p.given, own.0, true)
                    } else {
                        joint_bound(&p.given, own.1, false)
                    };
                    // whether the cut `part` takes any of the given piece `i`'s sweep: the
                    // cutter only rules a piece out, the section against the mitre plane
                    // itself decides (PF6845: the box's padding is no part of the shape)
                    let past = if exit { m.frame()?.0 } else { -m.frame()?.0 };
                    let joint = if exit {
                        p.run.pieces.last().copied().and_then(after)
                    } else {
                        p.run.pieces.first().copied()
                    };
                    let crosses = |i: usize| joint.is_none_or(|j| route_asked.reaches(i, j, exit));
                    let reached = |i: usize, part: &[Point2]| -> Result<bool, MakeError> {
                        let Some((q, _)) = pieces.get(i) else {
                            return Ok(false);
                        };
                        let cut = prism(&c.frame, part, c.height);
                        // a line's band is square to it: across the corner's axis, or, where the line
                        // runs along that axis, across the mitre plane
                        let axis = c.frame.z().as_vec();
                        let across = match *q {
                            Piece::Line { from, to } => {
                                let t = (to - from)
                                    .normalized()
                                    .map_or(Vec3::ZERO, UnitVec3::as_vec);
                                let square = |v: Vec3| v - t * t.dot(v);
                                let (u, n) = (square(axis), square(past));
                                let most = if u.length() >= n.length() { u } else { n };
                                most.normalized().map_or(axis, UnitVec3::as_vec)
                            }
                            _ => axis,
                        };
                        // a hull that may be into the cutter at all is not ruled out: the
                        // section says whether it only touches. The runs are not settled yet,
                        // so each way the piece may be swept is held: as the profile's plane is
                        // carried to it, and round the close of a closed path; the plane itself
                        // may stand `offset` off the path
                        let st = stations.get(i).ok_or(MakeError::Defect(Defect::Interval))?;
                        let near = |(x, y): (Vec3, Vec3)| {
                            let sec = section((st.at, st.turn.apply(x), st.turn.apply(y)));
                            let off = sec.lean(q) + offset;
                            sweep_hulls(&sec, q, across, by_sides)
                                .into_iter()
                                .any(|h| !clear_of(&cut, h, off))
                        };
                        let turned = way_round.map(|w| (w.apply(x), w.apply(y)));
                        Ok((near((x, y)) || turned.is_some_and(near)) && crosses(i))
                    };
                    // the piece the run's own piece meets at its other end, in this run or past
                    // the cut corner there (PF6806: a kink of 2.3e-5 rad where a line meets a
                    // bend cuts the path, and hides no piece from this mitre)
                    let (own_end, side) = if exit { (own.0, 0) } else { (own.1, 1) };
                    let [first, last] = piece_bounds(&p.given, own_end, p.entry, p.exit);
                    if let Some(plane) = if exit { first } else { last } {
                        match kept_to(&whole, &c, &m, exit, plane, zone)? {
                            // past a cut corner the run ends on that corner's mitre already
                            Some(kept) if neighbour.is_some() => whole = kept,
                            Some(_) => {}
                            // the cutter cannot follow that plane: whole, unless it takes some
                            // of what lies past it, a split piece counted whole
                            None => {
                                let step = |i: usize| if side == 0 { before(i) } else { after(i) };
                                let own_at = |k: usize| p.run.pieces.get(k).copied();
                                let mut at = own_at(own_end).and_then(step);
                                for _ in 0..n {
                                    let Some(i) = at else { break };
                                    if (own.0..=own.1).any(|k| own_at(k) == Some(i)) {
                                        break;
                                    }
                                    let helix =
                                        matches!(pieces.get(i), Some((Piece::Helix { .. }, _)));
                                    if helix || reached(i, &whole)? {
                                        undefined = true;
                                        break;
                                    }
                                    let on = step(i);
                                    let (a, b) = if side == 0 {
                                        (on, Some(i))
                                    } else {
                                        (Some(i), on)
                                    };
                                    let piece = |j: Option<usize>| pieces.get(j?).map(|q| q.0);
                                    at = match (piece(a), piece(b)) {
                                        (Some(a), Some(b)) if one_piece(&a, &b, zone) => on,
                                        _ => None,
                                    };
                                }
                            }
                        }
                    }
                    // and it may meet no other piece's sweep of the run where that piece
                    // keeps it, on its own side of its two ends' planes (its neighbour's lies
                    // on the far side of the joint's plane, but for an arc of more than a half
                    // turn coming back round): where it does, the mitre does not say what it
                    // cuts of the run, and the corner keeps its leads' cutters (PF3722)
                    // (a run swept by sides too, PF4369: its neighbouring arc's sweep reaches
                    // back across the joint's plane past the arc's axis, held by its hulls)
                    if !undefined {
                        for (k, other) in p.given.iter().enumerate() {
                            let next = k + 1 == own.0 || k == own.1 + 1;
                            let beyond_half = matches!(other, Piece::Arc { angle, .. }
                                if angle.abs() > core::f64::consts::PI);
                            if (own.0..=own.1).contains(&k)
                                || (next && neighbour.is_some() && !beyond_half && !by_sides)
                            {
                                continue;
                            }
                            // the piece's ends: a joint inside the run, or the run's cut corner;
                            // what is left thinner than the zone meets nothing
                            let bounds = piece_bounds(&p.given, k, p.entry, p.exit);
                            let Some(part) = within_piece(&whole, &c, (&m, exit), bounds, zone)?
                            else {
                                continue;
                            };
                            if reached(p.run.pieces.get(k).copied().unwrap_or(s), &part)? {
                                undefined = true;
                                break;
                            }
                        }
                    }
                    mitre_cuts.push(MitreCut {
                        corner: m.corner,
                        cut: whole,
                        undefined,
                    });
                    leads_past.push(c);
                    lead_of.push((k_own, matches!(far, FarEnd::Short { .. })));
                    lead_at.push((m, exit));
                }
                boxes.push(boxed);
            }
        }
        // A lead's cutter that takes a part of the sweep no other run holds sends a run swept
        // by sides to its leads swept alone (PF3414); any other run then keeps main's route,
        // cut by its boxes (decided here from the geometry, before any sweep): two leads of one run side
        // by side, a cutter reaching the other's kept outer corner (a section reaching across
        // more than the piece between them: sweep-review-2 F3, the D on legs with a bar wider
        // than its base), or a lead reaching across the run's own line pieces beyond the one
        // it goes on from (sweep-review-3 F1: the D on unequal legs, the short leg's lead
        // taking the long leg's foot); sharing less than the zone (a band ending on the lead's
        // square plane) is apart
        let mut takes_kept = false;
        let mut leans_on = Vec::new();
        // past defined mitres, where the run's leads cross in the gap (PF4040): whether the
        // boxes would take a lead's wedge
        let mut takes_wedge = None;
        if let [a, b] = &leads_past[..] {
            let shares = |c: &LeadCut, k: &LeadCut| {
                !prisms_apart(
                    prism(&c.frame, &c.cut, c.height),
                    prism(&k.frame, &k.kept, k.height),
                    zone,
                )
            };
            takes_kept = shares(a, b) || shares(b, a);
            // where the mitre is undefined at both corners the run is cut by its leads'
            // cutters alone (PF3722), and each lead keeps its corner's outer wedge (PF3440:
            // the 300 degree sector, its arc's leads side by side in the gap; taking the
            // boxes there dropped the corners' warnings): each lead is swept alone, cut by
            // its own cutter (PF3954: past 295 degrees the leads cross in the gap, and swept
            // with the arc they made one body overlapping itself, no Boolean's operand); a
            // corner left undefined by the neighbouring run's cut (`known`) is one too
            // (PF3982: past 301 degrees the radii's leads lie side by side in the gap)
            let undefined = mitre_cuts.len() == 2
                && mitre_cuts
                    .iter()
                    .all(|m| m.undefined || known.contains(&m.corner));
            if takes_kept && !by_sides && undefined {
                for c in &mut leads_past {
                    c.alone = true;
                }
                takes_kept = false;
            } else if takes_kept && !by_sides {
                // Past defined mitres the same leads, crossing in the gap, are swept alone
                // too, each cut by its mitre, and the run, ending square at both corners, by
                // both mitres (PF4040: a bar round the sector past 285 degrees; the boxes
                // took each corner's wedge from the other, short with no warning). The boxes
                // are wrong only where a lead's cutter takes the other lead's own part up to
                // its mitre (its `wedge`, unpadded); where no run's does, the runs keep
                // main's boxes, which take nothing of the body there (`takes_wedge`,
                // mitre-arc-fix-1: the padded `kept` reaches past the wedge, the sector at
                // 280 degrees, the wide bars). The outer loop alone decides, a hole's sweep
                // lying inside its own (PF4155)
                let takes = |c: &LeadCut, k: &LeadCut| {
                    !prisms_apart(
                        prism(&c.frame, &c.cut, c.height),
                        prism(&k.frame, &k.wedge, k.height),
                        zone,
                    )
                };
                takes_kept = false;
                takes_wedge = Some(takes(a, b) || takes(b, a));
            }
        }
        if takes_wedge.is_some() {
            for c in &mut leads_past {
                c.alone = true;
                c.crossing = true;
            }
            // past defined mitres the route leans on them: where the neighbouring run leaves
            // one undefined, the run is routed again (PF3982's route there)
            leans_on.extend(mitre_cuts.iter().map(|m| m.corner));
        }
        // a cutter that takes the sweep of its own arc of more than a half turn, not kept
        // short of the arc's far end, takes it on either route (the box holds the cutter):
        // refused `TightArc` only where that own-arc hit is the first the loop below meets;
        // a hit on another piece first sends the run to the boxes, main's answer, short there
        let mut tight = None;
        let mut alone = Vec::new();
        if !takes_kept {
            'leads: for (j, (c, &(k_own, short))) in leads_past.iter().zip(&lead_of).enumerate() {
                // a lead swept alone is cut alone (PF3954): its cutter takes nothing of the
                // run's sweep (PF3982: the sector's radii past 295 degrees, the cutter at one
                // radius's arc corner reaching the other radius's band)
                if c.alone {
                    continue;
                }
                let whole_cut = prism(&c.frame, &c.cut, c.height);
                for (k, piece) in p.given.iter().enumerate() {
                    let own = k == k_own;
                    // a cutter kept short of its own arc's far end takes none of its sweep
                    // ([`Section::short_of_far_end`])
                    if own && (short || matches!(piece, Piece::Line { .. })) {
                        continue;
                    }
                    // another line's sweep is what lies on its own side of its two ends'
                    // planes (a joint inside the run, or a cut corner the run is mitred at):
                    // the cutter's part beyond them takes none of it (PF4040: the sector's
                    // radii past 295 degrees, the cutter at one radius's arc corner reaching
                    // the other's band only past the apex's mitre)
                    let mitred = |e: &Mitre| {
                        !known.contains(&e.corner)
                            && !mitre_cuts
                                .iter()
                                .any(|u| u.undefined && u.corner == e.corner)
                    };
                    // Only at a corner the run mitres: at an unmitred one the lead is swept
                    // alone where its cutter reaches the line at all (PF3982). Where that
                    // keeps the cutter off the line, the run leans on those mitres, and is
                    // routed again where a neighbouring run leaves one unmitred
                    let (cut, leans) = match (piece, lead_at.get(j)) {
                        (Piece::Line { .. }, Some((m, exit))) if mitred(m) => {
                            let (entry, exit_m) = (p.entry.filter(mitred), p.exit.filter(mitred));
                            let bounds = piece_bounds(&p.given, k, entry, exit_m);
                            let corners = [Some(*m), entry, exit_m].map(|e| e.map(|e| e.corner));
                            match within_piece(&c.cut, c, (m, *exit), bounds, zone)? {
                                Some(part) => {
                                    (Some(prism(&c.frame, &part, c.height)), Some(corners))
                                }
                                None => (None, Some(corners)),
                            }
                        }
                        _ => (Some(whole_cut.clone()), None),
                    };
                    let i = p.run.pieces.get(k).copied().unwrap_or(s);
                    let st = stations.get(i).ok_or(MakeError::Defect(Defect::Interval))?;
                    let sec = section((st.at, st.turn.apply(x), st.turn.apply(y)));
                    // an arc's sweep, its own included: one turning back past the plane
                    // square to it at its joint (a sector of more than a half turn) comes
                    // back into its own lead's strip (sweep-seg-1: the 300 degree sector); a
                    // run swept by sides is cut along its bend's axis (module `bent`)
                    let hulls = if by_sides && matches!(piece, Piece::Arc { .. }) {
                        Vec::new()
                    } else {
                        sweep_hulls(&sec, piece, c.frame.z().as_vec(), false)
                    };
                    let meets = |cut: &(Vec<Point3>, Vec<Vec3>)| {
                        hulls
                            .iter()
                            .any(|h| !prisms_apart(cut.clone(), h.clone(), -zone))
                    };
                    let hit = cut.as_ref().is_some_and(meets);
                    if let Some(corners) = leans
                        && !hit
                        && meets(&whole_cut)
                    {
                        leans_on.extend(corners.into_iter().flatten());
                    }
                    if hit {
                        // at a corner whose mitre is undefined (PF3722; by this run's cut or
                        // the neighbouring run's, `known`) the run keeps the swept points: a
                        // lead whose cutter reaches another piece's sweep is swept alone, cut
                        // by its cutter alone (PF3954), rather than the run taking the boxes
                        // (PF3982: past 295 degrees each radius's band reaches the other's
                        // arc corner)
                        let unmitred = mitre_cuts
                            .get(j)
                            .is_some_and(|m| m.undefined || known.contains(&m.corner));
                        if !own && !by_sides && unmitred {
                            alone.push(j);
                            continue 'leads;
                        }
                        if let (
                            true,
                            &Piece::Arc {
                                centre,
                                axis,
                                start,
                                angle,
                            },
                        ) = (own, piece)
                            && angle > core::f64::consts::PI
                        {
                            let off = start - centre;
                            let out = off - axis.as_vec() * off.dot(axis.as_vec());
                            let radius = out.length();
                            let reach = sec.reach(start, -out / radius);
                            tight = Some(Refusal::TightArc {
                                piece: i,
                                radius,
                                reach,
                            });
                        }
                        takes_kept = true;
                        break 'leads;
                    }
                }
            }
        }
        if let (Some(r), false) = (tight, by_sides) {
            return Err(MakeError::Refused(r));
        }
        if !takes_kept {
            for j in alone {
                if let Some(c) = leads_past.get_mut(j) {
                    c.alone = true;
                }
            }
        }
        if takes_kept {
            match profile {
                // a run swept by sides keeps every point it sweeps (its leads' parts past the
                // mitres take none of it): each lead is swept alone and cut by its own cutter
                // alone, so no cutter reaches the other lead or the run, and the run ends
                // square at both corners (PF3414: the D on legs with a bar wider than its
                // base, the D on unequal legs)
                Profile::Region(_) if by_sides => {
                    for c in &mut leads_past {
                        c.alone = true;
                    }
                }
                _ => {
                    leads_past.clear();
                    mitre_cuts.clear();
                }
            }
        }
        let short = !leads_past.is_empty() && lead_of.iter().any(|&(_, s)| s);
        Ok(Routed {
            route,
            frame,
            by_sides,
            boxes,
            leads_past,
            short,
            mitre_cuts,
            leans_on,
            takes_wedge,
        })
    };
    // every run routed up front: a run whose leads' cutters would take a part of the sweep
    // (or whose own mitre would leave some out) keeps main's boxes, and
    // then so does every run of the sweep but one swept by sides, so the sweep is main's
    // answer there and not part one way, part the other.
    //
    // A run whose two leads are swept alone (PF3954) ends square at both its corners; where
    // its lines' mitres then meet inside the section (the walls' `MitresMeet` with square ends
    // at its cut corners: the sector's two radii past 295 degrees, their mitre at the apex
    // reaching past their far ends), those lines are cut at their corners too, as SolidCraft's
    // `cornered` cuts every corner, and the runs are planned again (PF3982, the PF3073 route).
    // Decided from the plan's geometry before any sweep: nothing is built twice.
    //
    // perf: PF3982 plans and routes the runs again (no sweep, no Boolean) only where a corner
    // a run leaves unmitred would otherwise send a run to the boxes, or where the radii's
    // square ends need their corners cut; at most once per corner, each pass decided from
    // the plan's geometry. Every other sweep plans once, as before.
    let mut known: Vec<usize> = Vec::new();
    let (planned, mut prepared) = loop {
        let planned = plan(&c)?;
        let mut prepared = planned
            .iter()
            .map(|p| routed(p, &known))
            .collect::<Result<Vec<Routed>, MakeError>>()?;
        // runs whose leads cross in the gap past defined mitres (PF4040) keep main's boxes
        // unless some run's boxes would take a lead's wedge: those boxes take nothing of the
        // body, and every run then keeps the boxes (below), main's answer and cost
        if !prepared.iter().any(|r| r.takes_wedge == Some(true)) {
            for r in prepared.iter_mut().filter(|r| r.takes_wedge.is_some()) {
                r.leads_past.clear();
                r.mitre_cuts.clear();
                r.leans_on.clear();
                r.short = false;
                r.takes_wedge = None;
            }
        }
        // the corners whose mitre a run's cut leaves undefined: each run at such a corner
        // keeps the swept points there (PF3722), its neighbour's included
        let found: Vec<usize> = prepared
            .iter()
            .filter(|r| !r.by_sides)
            .flat_map(|r| {
                r.mitre_cuts
                    .iter()
                    .filter(|m| m.undefined)
                    .map(|m| m.corner)
            })
            .filter(|k| !known.contains(k))
            .collect();
        // routed again only where a run would otherwise take the boxes, or where a run's
        // route leans on a mitre its neighbour leaves undefined (PF4040)
        if !found.is_empty()
            && prepared.iter().any(|r| {
                !r.by_sides
                    && (r.leads_past.is_empty() || r.leans_on.iter().any(|k| found.contains(k)))
            })
        {
            known.extend(found);
            continue;
        }
        let more = match profile {
            Profile::Region(r) => square_meets(r, &planned, &prepared, &meet, res)?,
            Profile::Chain(_) => Vec::new(),
        };
        if more.is_empty() {
            break (planned, prepared);
        }
        meet.resize(n, false);
        for i in more {
            if let Some(m) = meet.get_mut(i) {
                *m = true;
            }
        }
        // the lines' runs do not turn a section's edge on an arc's axis in place (as above)
        if let Profile::Region(r) = profile
            && let Some(e) = bent::on_axis(r, plane, (path, path.is_closed(res)), zone)?
        {
            return Err(e);
        }
        let Some(next) = cuts(path, res, &meet, every) else {
            break (planned, prepared);
        };
        c = next;
    };
    // each corner whose runs part (its mitre, arriving run and side), and each run's leaving
    // side by the corner it starts at
    let mut parted = Vec::new();
    let mut leaving = BTreeMap::new();
    for (k, p) in planned.iter().enumerate() {
        if let (true, Some(m)) = (p.parted, p.exit) {
            let side = gap::Side {
                x: p.end.1,
                y: p.end.2,
                tangent: p.t1.as_vec(),
                arc: p.given.last().and_then(arc),
                rim: p.rims.0,
            };
            parted.push((m, k, side));
        }
        if let Some(m) = p.entry {
            let side = gap::Side {
                x: p.start.1,
                y: p.start.2,
                tangent: p.t0.as_vec(),
                arc: p.given.first().and_then(arc),
                rim: p.rims.1,
            };
            leaving.insert(m.corner, (k, side));
        }
    }
    if matches!(profile, Profile::Region(_))
        && prepared
            .iter()
            .any(|r| !r.by_sides && r.leads_past.is_empty())
    {
        for r in prepared.iter_mut().filter(|r| !r.by_sides) {
            r.leads_past.clear();
            r.mitre_cuts.clear();
        }
    }
    // each run cut by its mitres (PF3469), but at a corner where the mitre leaves an arc
    // run's cut undefined: there both runs keep their leads' cutters, the swept points and
    // the corner's outer wedge (PF3722), decided here from the geometry, before any sweep,
    // and named by a warning
    let unmitred: Vec<usize> = prepared
        .iter()
        .filter(|r| !r.by_sides)
        .flat_map(|r| {
            r.mitre_cuts
                .iter()
                .filter(|c| c.undefined)
                .map(|c| c.corner)
        })
        .collect();
    // by run, the corners it is cut at by the mitre
    let mut mitred_at: Vec<Vec<usize>> = Vec::with_capacity(prepared.len());
    for r in &mut prepared {
        let mut at = Vec::new();
        let by_sides = r.by_sides;
        let cuts = core::mem::take(&mut r.mitre_cuts);
        for (c, m) in r.leads_past.iter_mut().zip(cuts) {
            // a run swept by sides is cut by the mitre too, as the pin's `cornered` cuts every
            // run by its `mitre_cutter` box (PF4369), where its cut is defined (kept to its own
            // piece and meeting no other piece's sweep of the run); elsewhere by its lead's
            // part alone, the swept points' union there, as before (the pin's box takes the
            // bend's sweep by the other corner: docs/12 `sweep-bend-at-corner-cut-short`)
            if unmitred.contains(&m.corner) || (by_sides && m.undefined) {
                continue;
            }
            // a lead swept alone by a run swept by sides (PF3414) is cut by its lead's part,
            // the run, ending square there, by the mitre, as a lead crossing past defined
            // mitres is (PF4040)
            if c.crossing || (by_sides && c.alone) {
                c.run_cut = Some(m.cut);
            } else {
                c.cut = m.cut;
            }
            at.push(m.corner);
        }
        mitred_at.push(at);
    }
    // a route taken only on that condition (PF4361, [`Taken::IfMitred`]): where a run keeps
    // a corner unmitred (its leads' parts, the boxes, or the union where the mitre's cut is
    // undefined), the sweep goes to the walls, which refuse it as before. Decided from the
    // routed plan, before any sweep: nothing is built twice
    if if_mitred
        && !planned.iter().zip(&mitred_at).all(|(p, at)| {
            [p.entry, p.exit]
                .iter()
                .flatten()
                .all(|m| at.contains(&m.corner))
        })
    {
        return whole_path(profile, joins, plane, path, asks, cx);
    }
    // by piece of a run cut by its mitres, by loop and segment: whether the mitre-trimmed body
    // keeps none of its wall (PF3469), decided from the geometry before any sweep
    // ([`behind_walls`]). Only such a wall may the body leave no face of ([`Wall::Buried`]);
    // any other wall lost is `CornerWallLost`, the sign of a part lost (sweep-review-1)
    let mut behind: BTreeMap<usize, Vec<Vec<bool>>> = BTreeMap::new();
    if let Profile::Region(_) = profile {
        let loops = profile.loops();
        for ((p, r), at) in planned.iter().zip(&prepared).zip(&mitred_at) {
            if r.by_sides || at.is_empty() {
                continue;
            }
            let entry = p.entry.filter(|m| at.contains(&m.corner));
            let exit = p.exit.filter(|m| at.contains(&m.corner));
            for (k, piece) in p.given.iter().enumerate() {
                let Some(&i) = p.run.pieces.get(k) else {
                    continue;
                };
                let st = stations.get(i).ok_or(MakeError::Defect(Defect::Interval))?;
                let sec = section((st.at, st.turn.apply(x), st.turn.apply(y)));
                // a line runs on through a joint inside it (a path started inside it): its
                // ends are the run's next joints either way that are not
                let (mut lo, mut hi) = (k, k);
                if let Piece::Line { .. } = piece {
                    let one = |j: usize| match (p.given.get(j), p.given.get(j + 1)) {
                        (Some(a), Some(b)) => one_piece(a, b, sec.zone),
                        _ => false,
                    };
                    while lo > 0 && one(lo - 1) {
                        lo -= 1;
                    }
                    while hi + 1 < p.given.len() && one(hi) {
                        hi += 1;
                    }
                }
                let joint = |start: bool| {
                    joint_bound(&p.given, if start { lo } else { hi }, start)
                        .map(|(at, keep)| End::Joint { at, keep })
                };
                let ends = Ends {
                    entry: if lo == 0 {
                        entry.map(End::Mitre)
                    } else {
                        joint(true)
                    },
                    exit: if hi + 1 == p.given.len() {
                        exit.map(End::Mitre)
                    } else {
                        joint(false)
                    },
                };
                behind.insert(i, behind_walls(&sec, &loops, piece, &ends)?);
            }
        }
    }
    // the pieces of runs cut at a corner by their leads' cutters alone where the mitre leaves
    // the cut undefined (PF3722): those cutters take no swept point (decided with the route,
    // before any sweep), so a wall of such a run the union leaves no face of lies inside
    // another run's swept points, and is buried by the union as the swept set buries it. So
    // too a run whose lead is swept alone past a defined mitre (PF4040): its walls meet the
    // alone lead's part, which the union may merge them into
    let united_pieces: Vec<usize> = planned
        .iter()
        .zip(&prepared)
        .filter(|(p, r)| {
            !r.by_sides
                && !r.leads_past.is_empty()
                && ([p.entry, p.exit]
                    .iter()
                    .flatten()
                    .any(|m| unmitred.contains(&m.corner))
                    || r.leads_past.iter().any(|c| c.alone && c.run_cut.is_some()))
        })
        .flat_map(|(p, _)| p.run.pieces.iter().copied())
        .collect();
    let behind_at = |piece: usize, l: usize, g: usize| {
        behind
            .get(&piece)
            .and_then(|w| w.get(l))
            .and_then(|w| w.get(g))
            .copied()
            .unwrap_or(false)
    };
    let mut parts = Vec::new();
    let mut basis = None;
    for (p, routed) in planned.into_iter().zip(prepared) {
        // the leads swept alone (PF3954), parts after their run's
        let mut alone_parts = Vec::new();
        let Planned {
            entry,
            exit,
            parted: _,
            run,
            given,
            core,
            start,
            end,
            pre,
            post,
            t0,
            t1,
            rims,
        } = p;
        let Some(&s) = run.pieces.first() else {
            continue;
        };
        let Routed {
            route,
            frame,
            by_sides,
            boxes,
            leads_past,
            short,
            mitre_cuts: _,
            leans_on: _,
            takes_wedge: _,
        } = routed;
        // a lead swept alone (PF3954) is no part of the run's route: the run then ends square
        // at that corner, the lead its own part, cut by its cutter alone
        let alone_in = entry.is_some() && leads_past.first().is_some_and(|c| c.alone);
        let alone_out = exit.is_some() && leads_past.last().is_some_and(|c| c.alone);
        let (route, frame) = if alone_in || alone_out {
            let mut pieces = Vec::with_capacity(given.len() + 1);
            if entry.is_some() && !alone_in {
                pieces.push(entry_lead(start.0, t0, pre));
            }
            pieces.extend_from_slice(&given);
            if exit.is_some() && !alone_out {
                pieces.push(exit_lead(end.0, t1, post));
            }
            let frame = if alone_in {
                Frame::new(start.0, t0.as_vec(), start.1)
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            } else {
                frame
            };
            (path.alike(&pieces, res)?, frame)
        } else {
            (route, frame)
        };
        let entry_led = entry.filter(|_| !alone_in);
        let exit_led = exit.filter(|_| !alone_out);
        let lead_in = usize::from(entry_led.is_some());
        let index = |k: usize| {
            k.checked_sub(lead_in)
                .and_then(|k| run.pieces.get(k).copied())
                .unwrap_or(s)
        };
        let made = match profile {
            Profile::Region(r) if by_sides => bent::plain(r, joins, &frame, &route, true, cx),
            _ => walls::built(profile, joins, &frame, &route, doc),
        }
        .map_err(|e| renamed(e, index))?;
        basis = basis.or(made.faces.basis);
        // the leads' walls, by the corner each runs past (module docs: a lead's walls are
        // not a piece's)
        let mut leads = Vec::new();
        for (m, k) in [(entry_led, 0), (exit_led, lead_in + given.len())] {
            let (Some(m), Some(loops)) = (m, made.faces.walls.get(k)) else {
                continue;
            };
            for (l, segs) in loops.iter().enumerate() {
                for (g, w) in segs.iter().enumerate() {
                    for face in w.faces() {
                        leads.push(AtCorner {
                            corner: m.corner,
                            lead: Some((l, g)),
                            cut: false,
                            face,
                        });
                    }
                }
            }
        }
        // a run whose lead is swept alone ends square at that corner: its end there is a face
        // at the cut corner (PF3954)
        for (alone, m, faces) in [
            (alone_in, entry, &made.faces.start),
            (alone_out, exit, &made.faces.end),
        ] {
            if let (true, Some(m)) = (alone, m) {
                leads.extend(faces.iter().map(|&face| AtCorner {
                    corner: m.corner,
                    lead: None,
                    cut: false,
                    face,
                }));
            }
        }
        let walls: Vec<PieceWalls> = made
            .faces
            .walls
            .into_iter()
            .enumerate()
            .filter_map(|(k, w)| {
                let k = k.checked_sub(lead_in)?;
                run.pieces.get(k).map(|&i| (i, w))
            })
            .collect();
        if given.is_empty() {
            continue;
        }
        // the run's own pieces that its path brings back to each other, by their place in the
        // run (issue 638): what two runs share is one volume of their union, what a run shares
        // with itself is not
        let back = match profile {
            Profile::Region(_) => {
                let at = |m: Option<Mitre>| -> Result<_, MakeError> {
                    m.map(|m| m.frame().map(|(n, ..)| (m.at, n))).transpose()
                };
                let cut = [at(entry)?, at(exit)?];
                Some(crossing::Back::of(
                    outer,
                    (start.1, start.2),
                    (&core, false),
                    cut,
                    zone,
                )?)
            }
            Profile::Chain(_) => None,
        };
        let mut clear = |body: &Brep,
                         walls: &[PieceWalls],
                         keeps: &dyn Fn(Point3) -> bool,
                         cx: &mut Cx<'_>|
         -> Result<Asked, MakeError> {
            let Some(back) = &back else {
                return Ok(Asked::Clear);
            };
            let of = |k: usize| {
                let piece = run.pieces.get(k);
                crossing::wall_faces(walls.iter().find(|(i, _)| Some(i) == piece).map(|(_, w)| w))
            };
            Ok(match back.crossed(body, of, keeps, asks, cx.stop)? {
                Asked::Meet(met) => {
                    Asked::Meet(met.renamed(|k| run.pieces.get(k).copied().unwrap_or(s)))
                }
                Asked::Clear => Asked::Clear,
            })
        };
        // whether a point stands on the kept side of the run's mitre planes
        let survives = |p: Point3| {
            let behind = |m: Option<Mitre>, way: f64| {
                m.is_none_or(|m| {
                    m.frame()
                        .is_ok_and(|(n, ..)| (p - m.at).dot(n) * way < -zone)
                })
            };
            behind(exit, 1.0) && behind(entry, -1.0)
        };
        // the walls of the run uncut were asked and are clear: so are their parts the cut leaves
        let mut uncut_clear = false;
        let cut_corners: Vec<Mitre> = entry.into_iter().chain(exit).collect();
        let mut mitres = Vec::new();
        // the cuts' own warnings (what a cut left out as thinner than the resolution, recorded
        // on its body), on the cut body's entities (PF3374)
        let (body, map_changes, cut_warnings) = match profile {
            Profile::Region(_) => {
                // each mitre's cut extruded along the corner's axis (a run swept by sides:
                // its lead's part past the plane); a run whose leads' parts would take a part
                // of the sweep keeps its boxes (as on main)
                // perf: a run swept by sides' union then meets more of each lead (PF3072's
                // rectangle +5.5-12%)
                let mut blocks = Vec::with_capacity(boxes.len());
                let outline_of = |outline: &[Point2]| {
                    let segs: Vec<Segment> = outline
                        .iter()
                        .zip(outline.iter().cycle().skip(1))
                        .map(|(&a, &b)| Segment::line(a, b))
                        .collect();
                    Region::new(segs, Vec::new(), res)
                };
                // two cutters kept short of their arc's far ends overlap round its axis, each
                // one's face on the plane of the other's joint: taken as one prism of their
                // outlines' union, so the Boolean meets no face of one tool lying on another's
                let one = match (short, &leads_past[..]) {
                    (true, [p, q]) if !p.alone && !q.alone && overlapping(p, q, zone) => {
                        common(p, q, &q.cut, zone).map(|(frame, q_cut)| (p, frame, q_cut))
                    }
                    _ => None,
                };
                match one {
                    Some((p, frame, q_cut)) => {
                        let mut budget = cx.budget();
                        let one = scx_planar::boolean(
                            &[&outline_of(&p.cut)?],
                            &[&outline_of(&q_cut)?],
                            RegionOp::Union,
                            res,
                            &mut budget,
                            cx.stop,
                        )
                        .map_err(|e| MakeError::Unsupported(Unsupported::RegionUnion(e)))?;
                        let span =
                            crate::extrude::Span::new(Length::ZERO, Length::from_mm(p.height));
                        for piece in one {
                            blocks.push(
                                crate::extrude::extrude(&piece.region, &frame, span, cx)?.body,
                            );
                        }
                    }
                    None => {
                        // a lead swept alone is cut by its cutter on its own (below), and
                        // where that is the mitre's cut the run is cut by it too (PF4040)
                        for c in &leads_past {
                            let face = match (c.alone, &c.run_cut) {
                                (false, _) => outline_of(&c.cut)?,
                                (true, Some(cut)) => outline_of(cut)?,
                                (true, None) => continue,
                            };
                            let span =
                                crate::extrude::Span::new(Length::ZERO, Length::from_mm(c.height));
                            blocks.push(crate::extrude::extrude(&face, &c.frame, span, cx)?.body);
                        }
                    }
                }
                if leads_past.is_empty() {
                    for (frame, size) in &boxes {
                        blocks.push(block(frame, *size, cx)?.body);
                    }
                }
                // the leads swept alone, each its own part: the lead cut by its cutter, its
                // corner's outer wedge (PF3954)
                for (alone, c, m, piece, x) in [
                    (
                        alone_in,
                        leads_past.first(),
                        entry,
                        entry_lead(start.0, t0, pre),
                        start.1,
                    ),
                    (
                        alone_out,
                        leads_past.last(),
                        exit,
                        exit_lead(end.0, t1, post),
                        end.1,
                    ),
                ] {
                    let (true, Some(c), Some(m), Piece::Line { from: origin, to }) =
                        (alone, c, m, piece)
                    else {
                        continue;
                    };
                    let dir = to - origin;
                    let lead_frame =
                        Frame::new(origin, dir, x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                    let lead = walls::built(
                        profile,
                        joins,
                        &lead_frame,
                        &path.alike(&[piece], res)?,
                        doc,
                    )
                    .map_err(|e| renamed(e, index))?;
                    let span = crate::extrude::Span::new(Length::ZERO, Length::from_mm(c.height));
                    let block = crate::extrude::extrude(&outline_of(&c.cut)?, &c.frame, span, cx)?;
                    let done = boolean_all(&lead.body, &[&block.body], BooleanOp::Subtract, cx)
                        .map_err(joined)?;
                    let ch = &done.changes;
                    let mut at_corners = Vec::new();
                    for (l, segs) in lead.faces.walls.first().into_iter().flatten().enumerate() {
                        for (g, w) in segs.iter().enumerate() {
                            for f in w.faces() {
                                at_corners.extend(kept_all(ch, f).into_iter().map(|face| {
                                    AtCorner {
                                        corner: m.corner,
                                        lead: Some((l, g)),
                                        cut: false,
                                        face,
                                    }
                                }));
                            }
                        }
                    }
                    // its ends and the cutter's faces: on the corner's planes
                    let ends = lead.faces.start.iter().chain(&lead.faces.end);
                    let made_faces = ch.faces.created.iter().filter_map(|(face, os)| {
                        os.iter()
                            .any(|o| matches!(o, Origin::Operand(..)))
                            .then_some(*face)
                    });
                    for face in ends.flat_map(|&f| kept_all(ch, f)).chain(made_faces) {
                        at_corners.push(AtCorner {
                            corner: m.corner,
                            lead: None,
                            cut: false,
                            face,
                        });
                    }
                    let vertex = |v: VertexId| {
                        vertex_kept_in(ch, v).filter(|&w| done.body.vertex(w).is_some())
                    };
                    let mut warnings = warned(
                        lead.faces.warnings,
                        &|f| kept_all(ch, f),
                        &vertex,
                        solid_of(&done.body),
                    );
                    warnings.extend(done.report.warnings.iter().copied());
                    alone_parts.push(Part {
                        body: done.body,
                        walls: Vec::new(),
                        start: Vec::new(),
                        end: Vec::new(),
                        loose: Vec::new(),
                        at_corners,
                        warnings,
                    });
                }
                let rest: Vec<&Brep> = blocks.iter().collect();
                if rest.is_empty() {
                    // both leads swept alone: the run is uncut
                    (made.body, Vec::new(), Vec::new())
                } else {
                    // a run that crosses itself in what the cut leaves is no operand: found
                    // before the cut. A crossing in what the cut takes away, or one not
                    // decided, is asked of the cut run.
                    match clear(&made.body, &walls, &survives, cx)? {
                        Asked::Meet(met) if met.proved() => return Ok(Swept::Meet(met)),
                        Asked::Meet(_) => {}
                        Asked::Clear => uncut_clear = true,
                    }
                    let done =
                        boolean_all(&made.body, &rest, BooleanOp::Subtract, cx).map_err(joined)?;
                    // what the boxes leave on the run: its faces on the mitre planes
                    for (face, os) in &done.changes.faces.created {
                        if os.iter().any(|o| matches!(o, Origin::Operand(..))) {
                            let corner = on_mitre(&done.body, *face, &cut_corners)?;
                            mitres.push(AtCorner {
                                corner,
                                lead: None,
                                cut: true,
                                face: *face,
                            });
                        }
                    }
                    (done.body, vec![done.changes], done.report.warnings.clone())
                }
            }
            Profile::Chain(chain) => {
                // the sheet trimmed by each box's face on its mitre plane, keeping what a point
                // of the run's own walls picks
                let cut_at = |m: Option<Mitre>, exit: bool| -> Result<_, MakeError> {
                    m.map(|m| m.frame().map(|(n, ..)| (m.at, if exit { n } else { -n })))
                        .transpose()
                };
                let cuts = [cut_at(entry, false)?, cut_at(exit, true)?];
                let mut keep = vec![core_point(&core, chain, start, cuts, zone)?];
                // and, at the run's free rim (an open path's end), each vertex of the chain
                // standing on the kept side of the mitre plane: where the plane cuts the
                // walls out to the rim and back (a stretch reaching the plane past the
                // path's end), what lies between the rim and the plane beyond is the run's
                // too, an island the first point does not reach (kc-make9)
                for (r, m) in [(rims.0, cuts[1]), (rims.1, cuts[0])] {
                    let (Some(r), Some((at, cut))) = (r, m) else {
                        continue;
                    };
                    for s in chain.segments() {
                        for q in [s.start(), s.end()] {
                            let p = r.at + r.x * q.x + r.y * q.y;
                            if (p - at).dot(cut) < -zone {
                                keep.push(p);
                            }
                        }
                    }
                }
                let mut body = made.body;
                let mut steps = Vec::with_capacity(boxes.len());
                let mut said: Vec<Warning> = Vec::new();
                for (frame, size) in &boxes {
                    let face = mitre_face(frame, size, res, cx)?;
                    let done = trim(&body, &face, &keep, cx).map_err(joined)?;
                    // an earlier trim's warnings carried through this one
                    let ch = &done.changes;
                    said = warned(
                        said,
                        &|f| kept_all(ch, f),
                        &|v| vertex_kept_in(ch, v).filter(|&w| done.body.vertex(w).is_some()),
                        solid_of(&done.body),
                    );
                    said.extend(done.report.warnings.iter().copied());
                    steps.push(done.changes);
                    body = done.body;
                }
                (body, steps, said)
            }
        };
        let map = |f: FaceId| {
            let mut at = Some(f);
            for (k, ch) in map_changes.iter().enumerate() {
                let b = if k + 1 == map_changes.len() {
                    Some(&body)
                } else {
                    None
                };
                at = at.and_then(|g| match b {
                    Some(b) => kept(b, ch, g),
                    None => kept_in(ch, g),
                });
            }
            at
        };
        let map_all = |f: FaceId| {
            let mut at = vec![f];
            for ch in &map_changes {
                at = at.into_iter().flat_map(|g| kept_all(ch, g)).collect();
            }
            at
        };
        let mut at_corners = descended(leads, &map_all);
        at_corners.extend(mitres);
        let vertex = |v: VertexId| {
            let mut at = Some(v);
            for ch in &map_changes {
                at = at.and_then(|w| vertex_kept_in(ch, w));
            }
            at.filter(|&w| body.vertex(w).is_some())
        };
        let mut warnings = warned(made.faces.warnings, &map_all, &vertex, solid_of(&body));
        warnings.extend(cut_warnings);
        // a line whose mitres meet inside the section may lose a wall to its cuts whole: it lies
        // past both mitre planes, inside the neighbouring runs (PF3073); so may any run its
        // mitres cut (PF3469): the mitre-trimmed body keeps none of a wall that lies wholly
        // behind its run's mitres (an arc's inner wall next to a chord within the section's
        // reach)
        let mut walls = through(walls, &map, &map_all, &|piece, l, g| {
            meet.get(piece).copied().unwrap_or(false) || behind_at(piece, l, g)
        })?;
        walls.sort_by_key(|(piece, _)| *piece);
        if !uncut_clear && let Asked::Meet(met) = clear(&body, &walls, &|_| true, cx)? {
            return Ok(Swept::Meet(met));
        }
        parts.push(Part {
            loose: Vec::new(),
            at_corners,
            warnings,
            walls,
            start: if run.entry.is_none() {
                made.faces.start.iter().filter_map(|&f| map(f)).collect()
            } else {
                Vec::new()
            },
            end: if run.exit.is_none() {
                made.faces.end.iter().filter_map(|&f| map(f)).collect()
            } else {
                Vec::new()
            },
            body,
        });
        parts.extend(alone_parts);
    }
    // the pieces whose walls a union may bury: every piece round a closed path swept in its
    // smooth runs (PF3072), a line whose mitres meet and the pieces either side of it, which
    // overlap past it (PF3073: the U whose legs overlap)
    let closed = path.is_closed(res);
    let meets = |i: usize| meet.get(i).copied().unwrap_or(false);
    let bury = |i: usize, l: usize, g: usize| {
        let before = if i > 0 {
            Some(i - 1)
        } else {
            closed.then(|| n - 1)
        };
        let after = if i + 1 < n {
            Some(i + 1)
        } else {
            closed.then_some(0)
        };
        every
            || behind_at(i, l, g)
            || united_pieces.contains(&i)
            || meets(i)
            || before.is_some_and(meets)
            || after.is_some_and(meets)
    };
    let whole = match profile {
        Profile::Region(_) => {
            // legs round a whole circle that touch along a line, each in a run of its own, are
            // refused before any union: the Boolean fails on such runs (`crossing::Back::touching`)
            if parts.len() > 1 {
                let run_of = |i: usize| {
                    let holds = |part: &Part| part.walls.iter().any(|(piece, _)| *piece == i);
                    parts.iter().position(holds)
                };
                crossing::Back::of(outer, (x, y), (path, closed), [None; 2], zone)?.touching(
                    |i, j| run_of(i) != run_of(j),
                    asks,
                    cx.stop,
                )?;
            }
            // neighbours first, in a balanced tree
            while parts.len() > 1 {
                let mut next = Vec::with_capacity(parts.len().div_ceil(2));
                let mut it = parts.into_iter();
                while let Some(a) = it.next() {
                    match it.next() {
                        Some(b) => next.push(unite(a, b, &bury, cx)?),
                        None => next.push(a),
                    }
                }
                parts = next;
            }
            parts.pop().ok_or(MakeError::Defect(Defect::Interval))?
        }
        Profile::Chain(_) => {
            let mut gaps = Vec::new();
            for &(m, k, arriving) in &parted {
                let (normal, ..) = m.frame()?;
                let found = leaving.get(&m.corner).and_then(|&(l, side)| {
                    Some((l, side, &parts.get(k)?.body, &parts.get(l)?.body))
                });
                let Some((l, leaving, a, b)) = found else {
                    return Err(MakeError::Defect(Defect::Interval));
                };
                let corner = gap::Corner {
                    number: m.corner,
                    at: m.at,
                    normal,
                    chain: outer,
                    arriving,
                    leaving,
                    tilted,
                    zone,
                };
                let filled = gap::filled(&corner, a, b, cx)?;
                // the runs with their cut edges split where a gap ends inside one
                for (i, body) in [(k, filled.arriving), (l, filled.leaving)] {
                    if let (Some(body), Some(part)) = (body, parts.get_mut(i)) {
                        part.body = body;
                    }
                }
                gaps.extend(filled.faces.into_iter().map(|g| (m.corner, g)));
            }
            // The runs' cut edges carry their exact curves where one is known (`gap::filled`:
            // the lead's image of the segment, an arc run's ruling, the arriving run's own cut
            // over a gap of no area), so the stitch joins one curve on both sides and does not
            // search two fits' gap to 1e-9 (SD60, SD77, SD87: the S cubic at a quarter then a
            // line 46.5G -> 573M instructions against the app's 670M; the bent chain tilted
            // facing back up then a quarter 24.3G -> 93M against 142M; the arched chain between
            // two arcs 218.5G -> 622M against 950M).
            parts.extend(gaps.into_iter().map(|(corner, body)| {
                Part {
                    at_corners: body
                        .faces()
                        .map(|f| AtCorner {
                            corner,
                            lead: None,
                            cut: false,
                            face: f.id(),
                        })
                        .collect(),
                    body,
                    walls: Vec::new(),
                    start: Vec::new(),
                    end: Vec::new(),
                    warnings: Vec::new(),
                    loose: Vec::new(),
                }
            }));
            sewn(parts, cx)?
        }
    };
    // the sweep of one region along one path is one solid: a union in more than one has lost
    // what a cut took from one run and no other run holds, round a line whose mitres meet
    // (sweep-review-3 F3: the 120 degree segment closed by its chord, its arc run cut by the
    // boxes, the chord's walls buried) as the walls lost whole are elsewhere
    if matches!(profile, Profile::Region(_)) && whole.body.lumps().nth(1).is_some() {
        return Err(MakeError::Unsupported(Unsupported::CornerWallLost {
            piece: meet.iter().position(|&m| m).unwrap_or(0),
        }));
    }
    let mut walls: Vec<Option<Vec<Vec<Wall>>>> = vec![None; n];
    for (i, w) in whole.walls {
        if let Some(slot) = walls.get_mut(i) {
            *slot = Some(w);
        }
    }
    let walls = walls
        .into_iter()
        .enumerate()
        .map(|(piece, w)| {
            w.ok_or(MakeError::Unsupported(Unsupported::CornerWallLost {
                piece,
            }))
        })
        .collect::<Result<Vec<_>, MakeError>>()?;
    // each cut corner by the piece leaving it
    let leaving_piece: BTreeMap<usize, usize> = runs(&c)
        .iter()
        .filter_map(|r| Some((r.entry?.corner, *r.pieces.first()?)))
        .collect();
    let caps: Vec<FaceId> = whole.start.iter().chain(&whole.end).copied().collect();
    let corners = corner_faces(
        &whole.body,
        &whole.at_corners,
        &caps,
        &walls,
        &leaving_piece,
    )?;
    let body_solid = whole.body.regions().nth(1).map(scx_brep::Region::id);
    Ok(Swept::Made(Made {
        body: whole.body,
        faces: SweepFaces {
            start: whole.start,
            end: whole.end,
            walls,
            corners,
            basis,
            // what the runs' sweeps left out, carried through the unions (PF3539), and each
            // corner built as its runs' union where the mitre leaves the cut undefined
            warnings: {
                let mut w = whole.warnings;
                let mut corners = unmitred;
                corners.sort_unstable();
                corners.dedup();
                if let Some(solid) = body_solid {
                    w.extend(corners.into_iter().map(|corner| Warning {
                        entity: Entity::Region(solid),
                        kind: WarningKind::CornerNotMitred { corner },
                    }));
                }
                w
            },
        },
    }))
}

/// The corner of `cuts` on whose mitre plane the face `face` of `body`, made of a cutter box,
/// lies: the one whose plane is nearest the face's plane when the run is cut at both ends (a
/// box leaves faces on its mitre plane only).
fn on_mitre(body: &Brep, face: FaceId, cuts: &[Mitre]) -> Result<usize, MakeError> {
    let absent = || {
        MakeError::Defect(Defect::Absent(Absent {
            entity: Entity::Face(face),
        }))
    };
    // a box's faces are planes, and a Boolean keeps a face's surface
    let origin = match body.face(face).ok_or_else(absent)?.surface() {
        Surface::Plane(p) => p.frame().origin(),
        _ => return Err(MakeError::Defect(Defect::PlaneFrame)),
    };
    let mut best: Option<(f64, usize)> = None;
    for m in cuts {
        let (n, ..) = m.frame()?;
        let d = (origin - m.at).dot(n).abs();
        if best.is_none_or(|(b, _)| d < b) {
            best = Some((d, m.corner));
        }
    }
    best.map(|(_, c)| c)
        .ok_or(MakeError::Defect(Defect::Interval))
}

/// [`SweepFaces::corners`] from the faces at the corners of the united or sewn `body`: each
/// face of it no piece's wall and no cap, by the piece leaving its corner; a face at a corner
/// no run leaves is [`Defect::CornerUnrun`] (every cut corner is some run's entry, so that is
/// our bug).
fn corner_faces(
    body: &Brep,
    at: &[AtCorner],
    caps: &[FaceId],
    walls: &[Vec<Vec<Wall>>],
    leaving_piece: &BTreeMap<usize, usize>,
) -> Result<Vec<CornerFaces>, MakeError> {
    let named: Vec<FaceId> = walls
        .iter()
        .flatten()
        .flatten()
        .flat_map(Wall::faces)
        .chain(caps.iter().copied())
        .collect();
    let mut by: BTreeMap<usize, CornerFaces> = BTreeMap::new();
    let mut seen: Vec<FaceId> = Vec::new();
    for a in at {
        if named.contains(&a.face) || seen.contains(&a.face) || body.face(a.face).is_none() {
            continue;
        }
        seen.push(a.face);
        let piece = *leaving_piece
            .get(&a.corner)
            .ok_or(MakeError::Defect(Defect::CornerUnrun { corner: a.corner }))?;
        let c = by.entry(piece).or_insert_with(|| CornerFaces {
            piece,
            leads: Vec::new(),
            mitre: Vec::new(),
        });
        match a.lead {
            Some((l, g)) => {
                if c.leads.len() <= l {
                    c.leads.resize(l + 1, Vec::new());
                }
                if let Some(segs) = c.leads.get_mut(l) {
                    if segs.len() <= g {
                        segs.resize(g + 1, Vec::new());
                    }
                    if let Some(faces) = segs.get_mut(g) {
                        faces.push(a.face);
                    }
                }
            }
            None => c.mitre.push(a.face),
        }
    }
    Ok(by.into_values().collect())
}

/// A point of a run's own walls, clear of its mitres (`cuts`: at its start and at its end, a point
/// of the mitre plane and its normal to the side cut away): the chain's first segment's middle
/// placed halfway along the run's given pieces, where that point of the chain has passed the first
/// plane by then and not yet reached the second. A chain that reaches farther to a corner's inner
/// side than half the run is long has not there, so then it is the middle of the longest stretch
/// between the planes that any of the chain's segment middles and ends has.
fn core_point(
    core: &Path,
    chain: &Polycurve,
    (_, px, py): (Point3, Vec3, Vec3),
    cuts: [Option<(Point3, Vec3)>; 2],
    zone: f64,
) -> Result<Point3, MakeError> {
    let pieces: Vec<(Piece, f64)> = core.joints().map(|(p, f, _)| (*p, f)).collect();
    let at =
        |stops: Vec<Stop>| frames(core, &stops).map_err(|e| MakeError::Defect(Defect::Station(e)));
    let placed =
        |st: &Station, q: Point2| st.at + st.turn.apply(px) * q.x + st.turn.apply(py) * q.y;
    let absent = MakeError::Defect(Defect::Interval);
    let starts = at(pieces.iter().map(|&(_, f)| Stop::At(f)).collect())?;
    let [half, end] = at(vec![Stop::At(0.5), Stop::At(1.0)])?[..] else {
        return Err(absent);
    };
    let height = |p: Point3, (at, cut): (Point3, Vec3)| (p - at).dot(cut);
    // where along the run, by its fraction, `q` meets a plane
    let meets = |q: Point2, plane: (Point3, Vec3)| {
        let ends = pieces.iter().skip(1).map(|&(_, f)| f).chain([1.0]);
        let runs = pieces.iter().zip(ends).zip(&starts);
        runs.flat_map(move |((&(piece, from), to), st)| {
            let on = crossings(&piece, placed(st, q), plane);
            on.into_iter().map(move |s| from + (to - from) * s)
        })
    };
    let stretch = |q: Point2| {
        let [entry, exit] = cuts;
        let from = match (entry, starts.first()) {
            (Some(m), Some(st)) if height(placed(st, q), m) > zone => {
                meets(q, m).min_by(f64::total_cmp)?
            }
            _ => 0.0,
        };
        let to = match exit {
            Some(m) if height(placed(&end, q), m) > zone => meets(q, m).max_by(f64::total_cmp)?,
            _ => 1.0,
        };
        (from < to).then_some((from, to))
    };
    let middles = chain.segments().iter().map(|s| s.point_at(0.5));
    let ends = chain.segments().iter().flat_map(|s| [s.start(), s.end()]);
    let q = middles.clone().next().ok_or(absent)?;
    let halfway = placed(&half, q);
    let clear = cuts
        .iter()
        .flatten()
        .all(|&m| height(halfway, m).abs() > zone);
    if clear && stretch(q).is_some_and(|(from, to)| from < 0.5 && 0.5 < to) {
        return Ok(halfway);
    }
    let longest = middles
        .chain(ends)
        .filter_map(|q| stretch(q).map(|(from, to)| (to - from, 0.5 * (from + to), q)))
        .max_by(|a, b| a.0.total_cmp(&b.0));
    // no point of the chain has one: nothing of the run is known to be left
    let Some((_, f, q)) = longest else {
        return Ok(halfway);
    };
    Ok(at(vec![Stop::At(f)])?
        .first()
        .map_or(halfway, |st| placed(st, q)))
}

/// Where a point carried along `piece` from `p` meets the plane through `at` square to `normal`, by
/// the fraction of the piece run, in no order.
fn crossings(piece: &Piece, p: Point3, (at, normal): (Point3, Vec3)) -> Vec<f64> {
    let mut on = match *piece {
        Piece::Line { from, to } => {
            let (h, way) = ((p - at).dot(normal), (to - from).dot(normal));
            if way == 0.0 {
                Vec::new()
            } else {
                vec![-h / way]
            }
        }
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } => {
            let (k, v) = (axis.as_vec(), p - centre);
            let up = k * k.dot(v);
            gap::conic_crossings(
                (centre + up - at).dot(normal),
                (v - up).dot(normal),
                k.cross(v).dot(normal),
                0.0,
                angle,
            )
        }
        // a path with one is not cut at its corners ([`cuts`])
        Piece::Helix { .. } => Vec::new(),
    };
    on.retain(|s| (0.0..=1.0).contains(s));
    on
}

/// The face of a cutter box (`frame`, `size`) on its mitre plane, as a sheet.
fn mitre_face(
    frame: &Frame,
    size: &[Length; 3],
    res: Resolution,
    cx: &mut Cx<'_>,
) -> Result<Brep, MakeError> {
    let (w, h) = (size[0].mm(), size[1].mm());
    let c = [
        Point2::new(0.0, 0.0),
        Point2::new(w, 0.0),
        Point2::new(w, h),
        Point2::new(0.0, h),
    ];
    let outer = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let rect = Region::new(outer, Vec::new(), res).map_err(MakeError::from)?;
    Ok(sheet(&[rect], frame, cx)?.body)
}

/// Where face `f` of a step's input went, when the step's result is not at hand: the face
/// it merged into, else the face made from it (as [`kept`] reads them); `f` itself when the
/// step names no change to it.
fn kept_in(changes: &Changes, f: FaceId) -> Option<FaceId> {
    if let Some(m) = changes
        .faces
        .merged
        .iter()
        .find(|m| m.absorbed.contains(&f))
    {
        return Some(m.survivor);
    }
    if let Some((id, _)) = changes
        .faces
        .created
        .iter()
        .find(|(_, os)| os.contains(Origin::Face(f)))
    {
        return Some(*id);
    }
    (!changes.faces.removed.contains(&f)).then_some(f)
}

/// The cut runs of an open sweep stitched into one sheet. Their cut edges meet on their
/// mitre planes (decided up front by [`meets`]); an edge the stitch leaves open there is a
/// defect, never a slit left in the sheet.
fn sewn(parts: Vec<Part>, cx: &mut Cx<'_>) -> Result<Part, MakeError> {
    if parts.len() == 1 {
        return parts
            .into_iter()
            .next()
            .ok_or(MakeError::Defect(Defect::Interval));
    }
    let sheets: Vec<&Brep> = parts.iter().map(|p| &p.body).collect();
    let done = stitch(&sheets, Want::Sheets, cx).map_err(|e| match e {
        StitchError::Cancelled => MakeError::Stopped(Stopped),
        e => MakeError::Unsupported(Unsupported::CornerSew {
            kind: e.kind(),
            name: e.name(),
        }),
    })?;
    if !done.report.left.is_empty() {
        return Err(MakeError::Unsupported(Unsupported::CornerSeamOpen {
            open: done.report.left.len(),
        }));
    }
    let changes = &done.done.changes;
    let body = &done.done.body;
    let mut walls = Vec::new();
    let mut at_corners = Vec::new();
    let mut warnings = Vec::new();
    for (k, p) in parts.into_iter().enumerate() {
        let map = |f: FaceId| {
            if k == 0 {
                kept(body, changes, f)
            } else {
                stitched_face(changes, k, f)
            }
        };
        walls.extend(carried(p.walls, &map)?);
        at_corners.extend(descended(p.at_corners, &|f| map(f).into_iter().collect()));
        warnings.extend(warned(
            p.warnings,
            &|f| map(f).into_iter().collect(),
            &|v| vertex_taken(body, changes, k, v),
            solid_of(body),
        ));
    }
    // the stitch's own (PF3374), already on its body's entities
    warnings.extend(done.done.report.warnings.iter().copied());
    Ok(Part {
        body: done.done.body,
        walls,
        start: Vec::new(),
        end: Vec::new(),
        loose: Vec::new(),
        at_corners,
        warnings,
    })
}

/// Every face a union of `a` and `b` made of the cap faces `a` (its left operand) and `b`
/// hold, each once, in order.
fn capped(a: &[FaceId], b: &[FaceId], changes: &Changes) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = Vec::new();
    let made = a
        .iter()
        .flat_map(|&f| kept_all(changes, f))
        .chain(b.iter().flat_map(|&g| taken_all(changes, g)));
    for f in made {
        if !out.contains(&f) {
            out.push(f);
        }
    }
    out
}

/// `a` and `b` united, their walls and caps carried. A wall of a piece `bury` holds that the
/// union leaves no face of is [`Wall::Buried`] ([`united`]: round a closed path whose sides
/// meet, PF3072, and a line whose mitres meet and its neighbours, PF3073); of any other piece it is
/// [`Unsupported::CornerWallLost`], as a cut that takes a wall whole is: no other route
/// buries a wall by design, so a wall lost there is the sign of a part lost.
///
/// # Errors
///
/// [`Unsupported::CornerWallLost`] as above; the union's own.
pub(super) fn unite(
    a: Part,
    b: Part,
    bury: &dyn Fn(usize, usize, usize) -> bool,
    cx: &mut Cx<'_>,
) -> Result<Part, MakeError> {
    // the faces the two hold of one mitre's cut: one plane made both, whatever their coordinates say
    let cut = |p: &Part| {
        let mut by_corner: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
        for c in p.at_corners.iter().filter(|c| c.cut) {
            let face = p.body.face(c.face);
            if face.is_some_and(|f| matches!(f.surface(), Surface::Plane(_))) {
                by_corner.entry(c.corner).or_default().push(c.face);
            }
        }
        by_corner
    };
    let (of_a, of_b) = (cut(&a), cut(&b));
    let mut facts = Vec::new();
    for (corner, faces) in &of_a {
        for &g in of_b.get(corner).into_iter().flatten() {
            facts.extend(faces.iter().map(|&f| Fact::OneCut { a: f, b: g }));
        }
    }
    let facts: Incidences = facts.into_iter().collect();
    // both pieces are the sweep's own: merge across their construction edges
    let done = boolean_given_with(
        &a.body,
        &b.body,
        BooleanOp::Union,
        MergeFaces::AcrossOperandEdges,
        &facts,
        cx,
    )
    .map_err(joined)?;
    let (body, changes): (&Brep, &Changes) = (&done.body, &done.changes);
    let left = |f: FaceId| kept(body, changes, f);
    let right = |g: FaceId| taken(changes, g);
    let left_all = |f: FaceId| kept_all(changes, f);
    let right_all = |g: FaceId| taken_all(changes, g);
    let mut walls = through(a.walls, &left, &left_all, bury)?;
    walls.extend(through(b.walls, &right, &right_all, bury)?);
    let mut loose = loosely(a.loose, &left);
    loose.extend(loosely(b.loose, &right));
    let mut at_corners = descended(a.at_corners, &left_all);
    at_corners.extend(descended(b.at_corners, &right_all));
    let solid = solid_of(body);
    let mut warnings = warned(
        a.warnings,
        &left_all,
        &|v| vertex_taken(body, changes, 0, v),
        solid,
    );
    warnings.extend(warned(
        b.warnings,
        &right_all,
        &|v| vertex_taken(body, changes, 1, v),
        solid,
    ));
    // the union's own warnings (geometry it left out as thinner than the resolution), already
    // on its body's entities (PF3659)
    warnings.extend(done.report.warnings.iter().copied());
    Ok(Part {
        walls,
        loose,
        at_corners,
        warnings,
        // every face of each cap either holds, once (a bend's two sides' caps may merge
        // into one face across the axis)
        start: capped(&a.start, &b.start, changes),
        end: capped(&a.end, &b.end, changes),
        body: done.body,
    })
}

#[cfg(test)]
mod tests {
    //! Where a union puts its left operand's faces ([`kept_all`], [`capped`]).

    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_boolean::boolean_with;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;

    /// The cutter's face lies on its mitre plane, so what is a hair past the plane is a hair
    /// into the cutter: 2.5e-10 of it is lost to the coordinates' rounding on these planes some
    /// ten million mm out, and there the cutter may not rule the piece out before the section is
    /// asked (PF6845). Each: the plane's normal in y and z, a point of it from the line's start
    /// in y and z (exact as stored), the line's start.
    #[test]
    fn a_piece_a_hair_into_a_cutter_far_out_is_not_ruled_out() {
        type Case = ([f64; 2], [f64; 2], [f64; 3]);
        let cases: [Case; 16] = [
            (
                [24.0, 32.0],
                [67.0, 64.0],
                [
                    -6_099_116.788_756_438,
                    5_930_503.392_025_411,
                    6_967_114.605_203_226,
                ],
            ),
            (
                [24.0, 9.0],
                [95.0, 20.0],
                [
                    416_072.280_905_552_2,
                    -3_513_405.543_431_682_5,
                    -2_787_679.819_590_348,
                ],
            ),
            (
                [6.0, 14.0],
                [13.0, 29.0],
                [
                    2_832_993.709_126_385,
                    -7_311_054.372_071_619,
                    -7_346_279.998_366_309,
                ],
            ),
            (
                [31.0, 19.0],
                [63.0, 39.0],
                [
                    3_365_303.673_861_019_3,
                    5_907_583.843_382_75,
                    7_478_690.894_035_157,
                ],
            ),
            (
                [12.0, 16.0],
                [47.0, 54.0],
                [
                    -634_488.892_873_071_1,
                    -7_994_819.013_307_881,
                    -7_857_552.004_165_087,
                ],
            ),
            (
                [6.0, 12.0],
                [30.0, 75.0],
                [
                    -3_284_510.787_220_423,
                    -8_101_005.904_267_48,
                    -7_598_309.343_364_393,
                ],
            ),
            (
                [36.0, 8.0],
                [97.0, 14.0],
                [
                    -6_024_888.314_158_699,
                    -8_337_775.602_613_149,
                    -5_353_622.212_061_362,
                ],
            ),
            (
                [11.0, 30.0],
                [73.0, 12.0],
                [
                    2_547_173.221_165_672,
                    2_575_686.448_041_016_2,
                    8_394_434.474_771_604,
                ],
            ),
            (
                [37.0, 26.0],
                [12.0, 73.0],
                [
                    -2_301_730.475_333_261_3,
                    8_500_787.264_177_71,
                    3_980_998.106_198_199,
                ],
            ),
            (
                [49.0, 48.0],
                [5.0, 29.0],
                [
                    253_300.668_450_986_97,
                    3_106_024.795_044_955,
                    4_262_957.769_600_857,
                ],
            ),
            (
                [21.0, 42.0],
                [96.0, 77.0],
                [
                    -553_580.463_801_277_8,
                    8_552_954.204_958_744,
                    7_334_319.116_477_825,
                ],
            ),
            (
                [37.0, 57.0],
                [86.0, 88.0],
                [
                    -6_132_011.531_142_054,
                    -5_334_645.853_812_892,
                    -8_580_154.584_744_442,
                ],
            ),
            (
                [48.0, 8.0],
                [82.0, 79.0],
                [
                    596_647.000_403_547_7,
                    -8_587_009.976_265_224,
                    -1_737_127.595_158_247_3,
                ],
            ),
            (
                [1.0, 41.0],
                [12.0, 7.0],
                [
                    4_429_624.069_647_063,
                    1_012_119.011_668_846,
                    -8_619_132.141_232_05,
                ],
            ),
            (
                [21.0, 53.0],
                [65.0, 74.0],
                [
                    -1_579_313.546_072_613_4,
                    -8_699_827.518_414_965,
                    -7_023_940.559_404_638,
                ],
            ),
            (
                [54.0, 60.0],
                [91.0, 83.0],
                [
                    321_346.839_270_344,
                    8_718_683.633_341_01,
                    7_263_406.877_171_915,
                ],
            ),
        ];
        let kept = cases.map(|([a, b], [y, z], [x0, y0, z0])| {
            let from = Point3::new(x0, y0, z0);
            let off = Vec3::new(0.0, y, z);
            let n = Vec3::new(0.0, a, b).normalized().unwrap().as_vec();
            let disc = [Segment::circle(
                Point2::new(0.0, 0.0),
                (a * y + b * z) / fmath::hypot(a, b) + 2.5e-10,
                scx_num::frame::Sense::Forward,
            )];
            let sec = Section {
                outer: &disc,
                origin: from,
                x: Vec3::Y,
                y: Vec3::Z,
                zone: 1e-5,
            };
            // the plane's normal is the box's width, the line its height
            let face = Frame::new(from + off, Vec3::X, n).unwrap();
            let past = [(0.0, -200.0), (90.0, -200.0), (90.0, 200.0), (0.0, 200.0)]
                .map(|(x, y)| Point2::new(x, y));
            let band = sec.band(from, from + Vec3::X * 100.0, n).unwrap();
            !clear_of(&prism(&face, &past, 100.0), band, 0.0)
        });
        assert_eq!(kept, [true; 16]);
    }

    /// A disc of 20 leaning 8e-9 at the free start of a line and of a bend stands 1.6e-7 out of
    /// hulls that end square to them: a cutter's face 8e-8 out is not ruled out by the hulls,
    /// one 2e-7 out is (the review's 1230P).
    #[test]
    fn a_leaning_section_past_its_hull_is_not_ruled_out() {
        let (sin, cos) = fmath::sin_cos(8e-9);
        let disc = [Segment::circle(
            Point2::new(0.0, 0.0),
            20.0,
            scx_num::frame::Sense::Forward,
        )];
        let sec = Section {
            outer: &disc,
            origin: Point3::ORIGIN,
            x: Vec3::new(-sin, cos, 0.0),
            y: Vec3::Z,
            zone: 1e-5,
        };
        let line = Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(100.0, 0.0, 0.0),
        };
        let (centre, axis) = (Point3::new(0.0, 100.0, 0.0), UnitVec3::Z);
        let bend = Piece::Arc {
            centre,
            axis,
            start: Point3::ORIGIN,
            angle: core::f64::consts::FRAC_PI_2,
        };
        let band = sec.band(Point3::ORIGIN, Point3::new(100.0, 0.0, 0.0), Vec3::Z);
        let sectors = sec.arc_hulls(
            centre,
            axis,
            Point3::ORIGIN,
            core::f64::consts::FRAC_PI_2,
            false,
        );
        // the cutter's face square to the path, `out` before its start, all else behind it
        let kept = |hulls: &[Hull], lean: f64, out: f64| {
            let face = Frame::new(Point3::new(-out, 0.0, -50.0), Vec3::Z, -Vec3::X).unwrap();
            let past = [(0.0, -200.0), (90.0, -200.0), (90.0, 200.0), (0.0, 200.0)]
                .map(|(x, y)| Point2::new(x, y));
            let cut = prism(&face, &past, 100.0);
            hulls.iter().any(|h| !clear_of(&cut, h.clone(), lean))
        };
        for (piece, hulls) in [
            (line, band.into_iter().collect::<Vec<_>>()),
            (bend, sectors),
        ] {
            let lean = sec.lean(&piece);
            assert!((lean - 1.6e-7).abs() < 1e-14, "{lean}");
            assert!(kept(&hulls, lean, 8e-8), "{piece:?}");
            assert!(!kept(&hulls, lean, 2e-7), "{piece:?}");
            // the hulls alone lose it
            assert!(!kept(&hulls, 0.0, 8e-8), "{piece:?}");
        }
    }

    fn boxed(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Made<crate::BlockFaces> {
        let frame = Frame::new(
            Point3::new(at[0], at[1], at[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        block(&frame, size.map(Length::from_mm), cx).unwrap()
    }

    /// PF3659: a corner union's own warnings reach the part it makes. A rod of radius 2,
    /// leaning up at slope 2e-6 from its end rim's lowest point, that point 1.6e-11 under a
    /// 20 x 20 x 10 block's top (scx-boolean's `point_touch` case, past the operands'
    /// accuracies): the lens between rim and top is thinner than the resolution, and the
    /// union of the two, as two runs are united, names it gone (`FeatureRemoved`).
    #[test]
    fn a_corner_union_passes_its_own_warnings_on() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let top = boxed([0.0; 3], [20.0, 20.0, 10.0], cx);
        let (lean, r, lift) = (2e-6, 2.0, 4e-12 - 2e-11);
        let n = fmath::hypot(lean, 1.0);
        let axis = Frame::new(
            Point3::new(5.0, 10.0, 10.0 + r / n + lift),
            Vec3::new(1.0, 0.0, lean),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let rod =
            crate::cylinder(&axis, Length::from_mm(r), Length::from_mm(10.0 * n), cx).unwrap();
        let part = |body: Brep| Part {
            body,
            walls: Vec::new(),
            start: Vec::new(),
            end: Vec::new(),
            loose: Vec::new(),
            at_corners: Vec::new(),
            warnings: Vec::new(),
        };
        let united = unite(part(top.body), part(rod.body), &|_, _, _| false, cx).unwrap();
        assert!(
            united
                .warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. })),
            "{:?}",
            united.warnings
        );
    }

    /// A 10 x 4 x 4 block united with a 2 x 6 x 2 bar through the middle of its bottom face
    /// (bend-review-1): the bottom is split in two, one piece keeping its id; both are the
    /// bottom's, and a cap held there names both.
    #[test]
    fn a_split_left_face_names_every_piece() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let a = boxed([0.0; 3], [10.0, 4.0, 4.0], cx);
        let b = boxed([4.0, -1.0, -1.0], [2.0, 6.0, 2.0], cx);
        let done = boolean_with(
            &a.body,
            &b.body,
            BooleanOp::Union,
            MergeFaces::AcrossOperandEdges,
            cx,
        )
        .unwrap();
        let bottom = a.faces.bottom;
        let split = done.changes.faces.split_of(bottom).unwrap();
        assert_eq!(split.pieces.len(), 2, "{split:?}");
        assert!(split.pieces.contains(&bottom));
        assert!(done.body.face(bottom).is_some());
        // the pieces in id order: the split lists them in the boolean's order
        let mut pieces = split.pieces.clone();
        pieces.sort();
        let mut got = kept_all(&done.changes, bottom);
        got.sort();
        assert_eq!(got, pieces);
        let mut caps = capped(&[bottom], &[], &done.changes);
        caps.sort();
        assert_eq!(caps, pieces);
        // a face the union leaves alone is itself
        assert_eq!(kept_all(&done.changes, a.faces.top), [a.faces.top]);
    }

    /// Row PF7052: a slot across a block's bottom parts it in two, `0..12` and `14..20`. A tool
    /// that takes the first in up to `x = 6` and fills the slot flush leaves one bottom,
    /// `6..20`: all that is left of either, and a cap held on the first is it.
    #[test]
    fn a_left_face_buried_at_one_end_and_joined_at_the_other_names_the_joined_face() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mut join = |a: &Brep, b: &Brep, op| {
            boolean_with(a, b, op, MergeFaces::AcrossOperandEdges, cx).unwrap()
        };
        // the same shape mirrored in x: whichever piece of the face keeps its id, one of the two
        // buries it
        for mirrored in [false, true] {
            let cuboid = |[x, y, z]: [f64; 3], size: [f64; 3]| {
                let x = if mirrored { 20.0 - x - size[0] } else { x };
                boxed([x, y, z], size, &mut PlainCx::new().cx(&doc)).body
            };
            let x = |x: f64| if mirrored { 20.0 - x } else { x };
            // the faces flat across `axis` at `at` that hold `x`
            let flat = |b: &Brep, axis: usize, at: f64, x: f64| -> FaceId {
                b.faces()
                    .find(|f| {
                        f.bounding_box().is_some_and(|e| {
                            let near = |p: Point3| (p.to_array()[axis] - at).abs() < 1e-2;
                            near(e.min())
                                && near(e.max())
                                && e.min().x < x + 0.1
                                && x - 0.1 < e.max().x
                        })
                    })
                    .unwrap()
                    .id()
            };
            let block = cuboid([0.0; 3], [20.0, 4.0, 4.0]);
            let slot = cuboid([12.0, -1.0, -1.0], [2.0, 6.0, 3.0]);
            let a = join(&block, &slot, BooleanOp::Subtract).body;
            let fill = cuboid([12.0, 0.0, 0.0], [2.0, 4.0, 2.0]);
            let link = cuboid([5.0, 1.0, 0.5], [8.0, 2.0, 1.0]);
            let end = cuboid([-1.0, -1.0, -1.0], [7.0, 6.0, 3.0]);
            let tool = join(&fill, &link, BooleanOp::Union).body;
            let tool = join(&tool, &end, BooleanOp::Union).body;
            let [first, second] = [3.0, 17.0].map(|at| flat(&a, 2, 0.0, x(at)));
            assert_ne!(first, second);
            let done = join(&a, &tool, BooleanOp::Union);
            let joined = flat(&done.body, 2, 0.0, x(17.0));
            assert_eq!(joined, flat(&done.body, 2, 0.0, x(9.0)));
            assert_eq!(kept_all(&done.changes, first), [joined], "{mirrored}");
            assert_eq!(kept_all(&done.changes, second), [joined], "{mirrored}");
            assert_eq!(capped(&[first], &[], &done.changes), [joined]);
        }
    }
}
