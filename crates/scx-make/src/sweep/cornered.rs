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
//! ([`takes_region`]). From where such a line has no length left the runs on either
//! side of it are cut on the plane halving the turn between the two of them (module `outrun`): on the
//! line's own planes the union would have a notch between opposite turns, and between turns to one
//! side a profile off the path, or one with a hole, would run on across its neighbour.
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

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{
    BooleanError, BooleanOp, Fact, Incidences, boolean_all, boolean_given_with, trim,
};
use scx_brep::op::MergeFaces;
use scx_brep::op::{Cx, Done, Report, Warning, WarningKind};
use scx_brep::{
    Absent, Brep, Changes, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, KeptIndex, Operand,
    Origin, Tracked, Use, VertexId,
};
use scx_curve::Curve;
use scx_num::budget::{Exhausted, Stop as Halt, Stopped};
use scx_num::cert::Recorded;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Region, RegionOp, Segment};
use scx_stitch::{StitchError, Want, merge_faces, stitch};
use scx_surface::{Surface, same_surface};

use super::bent;
use super::ends::kept;
use super::flat_loss::{self, Told};
use super::gap;
use super::locus;
use super::outrun::{self, Leg, Outruns};
use super::ring::Ring;
use super::started;
use super::touch::Route;
use super::walls::crossing::{Asked, Asks, Met, Swept};
use super::walls::{self, CornerFaces, Profile, SweepFaces, crossing, reach};
use super::within::{Within, led, part as part_of};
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

impl Cuts {
    /// The corner at the start of piece `i`.
    fn corner_at(&self, i: usize) -> Option<Mitre> {
        if i == 0 {
            self.closing
        } else {
            self.before.get(i).copied().flatten()
        }
    }

    /// The piece after `i` of `n`.
    fn next(&self, i: usize, n: usize) -> Option<usize> {
        (i + 1 < n)
            .then_some(i + 1)
            .or_else(|| self.closed.then_some(0))
    }

    /// The two smooth sides of the corner at the start of piece `i` of `n`, each from the corner
    /// away to the next corner or the path's end.
    fn beside(&self, i: usize, n: usize) -> Option<(Vec<usize>, Vec<usize>)> {
        let back = |i: usize| i.checked_sub(1).or_else(|| self.closed.then(|| n - 1));
        let last = back(i)?;
        let (mut before, mut after) = (vec![last], vec![i]);
        while let Some(&k) = before.last()
            && self.corner_at(k).is_none()
            && let Some(j) = back(k)
            && j != last
        {
            before.push(j);
        }
        while let Some(&k) = after.last()
            && let Some(j) = self.next(k, n)
            && self.corner_at(j).is_none()
            && j != i
        {
            after.push(j);
        }
        Some((before, after))
    }
}

/// Whether the pieces `k` and `k + 1` of `given` join smoothly.
fn joint_smooth(given: &[Piece], k: usize) -> bool {
    let way = |k: usize| given.get(k).and_then(Piece::tangents);
    matches!((way(k), way(k + 1)), (Some((_, a)), Some((b, _)))
        if (a.as_vec() - b.as_vec()).length() <= G1_TANGENTS)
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
pub(super) fn ends(p: &Piece) -> (Point3, Point3) {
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

/// The path's straight lines and its other pieces, one after the other, `all` its corners: lines
/// joined with no corner are one, through the start of a closed path too.
fn legs(pieces: &[(Piece, f64)], all: &Cuts) -> Vec<Leg> {
    let mut out: Vec<Leg> = Vec::with_capacity(pieces.len());
    let line = |p: &Piece| match *p {
        Piece::Line { from, to } => Some((from, to)),
        Piece::Arc { .. } | Piece::Helix { .. } => None,
    };
    let ways = |p: &Piece| p.tangents().map(|(a, b)| [a.as_vec(), b.as_vec()]);
    for (i, (piece, _)) in pieces.iter().enumerate() {
        let corner = all.corner_at(i).map(|m| m.corner);
        match (out.last_mut(), line(piece)) {
            (
                Some(Leg {
                    pieces,
                    ends: Some((_, end)),
                    ..
                }),
                Some((_, to)),
            ) if corner.is_none() => {
                pieces.push(i);
                *end = to;
            }
            (_, ends) => out.push(Leg {
                pieces: vec![i],
                ends,
                ways: ways(piece),
                corner,
            }),
        }
    }
    if all.closed
        && all.closing.is_none()
        && out.len() > 1
        && let (Some((_, to)), Some((from, _))) = (
            out.first().and_then(|l| l.ends),
            out.last().and_then(|l| l.ends),
        )
        && let Some(last) = out.pop()
        && let Some(first) = out.first_mut()
    {
        first.pieces.splice(0..0, last.pieces);
        first.ends = Some((from, to));
        first.corner = last.corner;
    }
    out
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
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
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
    let zone = res.zone().mm();
    let inside = |turn| bent::reaches_in(profile, plane, path, turn, zone);
    Ok(if mirror || turns_one_way(path, pay)?.is_some_and(inside) {
        Taken::Sure
    } else {
        Taken::IfMitred
    })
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
fn turns_one_way(
    path: &Path,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<Option<Vec3>, MakeError> {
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
            _ => return Ok(None),
        }
    }
    one_side(&turns, pay)
}

/// The first of `turns` where every two of them turn about the same side. Every two, not each
/// with the first: turns that do not lie in one plane can each agree with one of them while two
/// of the others do not, and the answer would hang on which comes first.
///
/// Two turns that each stand within half a right angle of the first agree with each other, so only
/// one farther from it is compared with all, its row paid for by `pay` before it is read: round a
/// path in one plane there is none.
fn one_side(
    turns: &[Vec3],
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<Option<Vec3>, MakeError> {
    let Some(&first) = turns.first() else {
        return Ok(None);
    };
    if !turns.iter().all(|t| t.dot(first) > 0.0) {
        return Ok(None);
    }
    // the cosine of half a right angle, squared, and room for rounding
    let near = 0.5 + 1e-9;
    for t in turns {
        let along = t.dot(first);
        if along * along > near * t.dot(*t) * first.dot(first) {
            continue;
        }
        pay(turns.len())?;
        if !turns.iter().all(|other| t.dot(*other) > 0.0) {
            return Ok(None);
        }
    }
    Ok(Some(first))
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
/// (sweep-review-4 FIX 2). Decided up front from the path and the section's reach. With it comes what
/// the path is to the section, where that was read, for [`plain`] and [`parted`] of the same sweep.
///
/// # Errors
///
/// A [`Defect`] when a station does not place, and those of `pay`.
pub(super) fn takes_region(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    res: Resolution,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<(bool, Option<Ring>), MakeError> {
    // neither route without a corner on an open path: no section test there
    let arcs = takes(path, res);
    if arcs || (path.corners().next().is_none() && !path.is_closed(res)) {
        return Ok((arcs, None));
    }
    let ring = Ring::round(profile, path, res, pay)?;
    let mirror = bent::mirror_symmetric(profile, plane, path, ring, res.zone().mm());
    if bent_runs(profile, plane, path, res, mirror, pay)? != Taken::No {
        return Ok((true, Some(ring)));
    }
    if path.corners().next().is_none() {
        return Ok((false, Some(ring)));
    }
    let (meet, _) = meets_cut(profile, plane, (path, ring), res, mirror, pay)?;
    Ok((cuts(path, res, &meet, false).is_some(), Some(ring)))
}

/// The line pieces of `path` cut at their corners because their two mitres meet inside the
/// section ([`walls::mitres_meet`], PF3073): for a section mirrored about the path
/// ([`bent::mirror_symmetric`], no hole), each such line; for any other section with no hole,
/// every line, only where every corner is cut, each next to a line whose mitres meet (each
/// line its own run, as SolidCraft's `cornered`: PF3982, the 40 mm square under a bar
/// reaching 25 mm in from one side; PF4041, a line between two such lines whose own mitres
/// keep apart), on a closed path of lines in one plane turning one way at every corner
/// ([`Taken::Sure`]).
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
    (path, ring): (&Path, Ring),
    res: Resolution,
    mirror: bool,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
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
    // turns to one side alone do not lay the lines in one plane: out of it the runs' cuts leave a
    // line more than its mitres do where those meet inside the section
    let convex = matches!(ring, Ring::Flat(_)) && one_side(&turns, pay)?.is_some();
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
    /// Looked at as the outline is read; once it is set what is read counts for nothing, which
    /// [`Section::halted`] says.
    stop: &'a Halt,
}

impl Section<'_> {
    /// How far the section reaches from `from` along `d` (SolidCraft's `reach_along`):
    /// exactly for lines, arcs and circles ([`reach`]).
    fn reach(&self, from: Point3, d: Vec3) -> f64 {
        let flat = (self.x.dot(d), self.y.dot(d));
        let most = self
            .outer
            .chunks(flat_loss::POLL)
            .take_while(|_| !self.stop.is_set())
            .map(|part| reach(part, flat, self.zone))
            .fold(f64::MIN, f64::max);
        (self.origin - from).dot(d) + most
    }

    /// An error once the caller has stopped: asked after the outline is read.
    fn halted(&self) -> Result<(), MakeError> {
        Ok(self.stop.check()?)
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
        self.halted()?;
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
        self.halted()?;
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
            locus: None,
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
    /// The corner's number ([`Mitre::corner`]) and the run's side of it.
    corner: usize,
    side: locus::Side,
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
    /// Where the run is cut on the locus of its corner instead ([`Located`]): the corner and
    /// the run's side of it.
    locus: Option<(usize, locus::Side)>,
}

/// A corner next to an arc whose two runs meet on the locus of the points equally far from
/// both (module `locus`, PF10913): what it takes from the run on each side.
struct Located {
    /// The axis the path turns about there.
    axis: Vec3,
    mitre: locus::Mitre,
    /// Whether the pieces either side are known to meet nowhere else ([`locus::Mitre::apart`],
    /// [`locus::Mitre::meets_once`]).
    apart: bool,
    /// The two pieces either side, and how far the runs are swept on past the corner and past the
    /// far ends of the two.
    beside: ([usize; 2], [f64; 3]),
    /// The frame of the outlines, `z` the corner's axis, and how high they stand along it.
    frame: Frame,
    height: f64,
    cuts: [Region; 2],
    /// How far the profile reaches to the outside of the corner, and to its inside.
    outer: f64,
    inner: f64,
}

impl Located {
    /// What the reading of the other corners knows of it, its number `corner`.
    fn known(&self, corner: usize) -> OnLocus {
        let (at, x, y) = (self.frame.origin(), self.frame.x(), self.frame.y());
        let polygon = |r: &Region| {
            let mut out = Vec::new();
            for s in r.outer().segments() {
                let points = s.polyline(STRAY)?;
                // (past its most pieces it may stray farther)
                if points.len() > scx_planar::MAX_POLYLINE_PIECES {
                    return None;
                }
                let on = points.iter().skip(1);
                out.extend(on.map(|p| at + x.as_vec() * p.x + y.as_vec() * p.y));
            }
            Some(out)
        };
        let [before, after] = &self.cuts;
        OnLocus {
            corner,
            off: self.mitre.off,
            outlines: polygon(before)
                .zip(polygon(after))
                .map(|(a, b)| ([a, b], self.axis)),
        }
    }

    /// The solid the corner takes from the run on `side`, one that ends `square` there or goes on.
    fn cutter(&self, side: locus::Side, square: bool, cx: &mut Cx<'_>) -> Result<Brep, MakeError> {
        let [before, after] = &self.cuts;
        let short;
        let outline = match side {
            _ if square => {
                let segs = self.mitre.outline(side, self.outer, None);
                let segs = segs.ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                short = Region::new(segs, Vec::new(), cx.doc.resolution())?;
                &short
            }
            locus::Side::Before => before,
            locus::Side::After => after,
        };
        let span = crate::extrude::Span::new(Length::ZERO, Length::from_mm(self.height));
        Ok(crate::extrude::extrude(outline, &self.frame, span, cx)?.body)
    }
}

/// The corners of a sweep along `pieces` that are cut on their locus, by number: each with an arc
/// on one of its smooth sides, whose locus is known (module `locus`), leaves the plane halving the corner, stays beside
/// the path's own pieces and leaves the profile. One that runs on past the end of a short side is
/// left to [`cut_flat_wrong`]. `sections` places the profile at each piece's start.
///
/// And those whose locus is proved within the resolution of the plane over all the profile reaches,
/// the runs meeting nowhere else: the plane is the mitre there (decided here, before any cut), and what
/// it takes is no loss to judge.
///
/// The path, the profile and the cuts' outlines are paid for from `asks` before each is read, and no
/// reach of a profile whose reading the caller ended is used: `sections` hold the caller's stop.
fn located(
    pieces: &[(Piece, f64)],
    all: &Cuts,
    sections: &[Section<'_>],
    res: Resolution,
    asks: &mut Asks<'_>,
    stop: &Halt,
) -> Result<(BTreeMap<usize, Located>, Vec<OnLocus>), MakeError> {
    let zone = res.zone().mm();
    let mut pay = |work: usize| crossing::charge(asks, work as u64, stop);
    // each smooth side is walked from the corners at its two ends, twice from each
    pay(pieces.len().saturating_mul(4))?;
    let edges = sections.first().map_or(0, |s| s.outer.len());
    // by piece, how far a run is swept on past the corner at its start, the same on both its
    // sides, once it is asked
    let mut leads: BTreeMap<usize, f64> = BTreeMap::new();
    let mut on_plane = Vec::new();
    let is_arc = |i: usize| matches!(pieces.get(i), Some((Piece::Arc { .. }, _)));
    let mut out = BTreeMap::new();
    for i in 0..pieces.len() {
        let (Some(m), Some(sec)) = (all.corner_at(i), sections.get(i)) else {
            continue;
        };
        let Some((before, after)) = all.beside(i, pieces.len()) else {
            continue;
        };
        if !before.iter().chain(&after).any(|&k| is_arc(k)) {
            continue;
        }
        let piece = |k: &usize| pieces.get(*k).map(|p| &p.0);
        let Some(corner) = locus::Corner::new(
            m.at,
            (m.from, m.to),
            before.iter().filter_map(piece),
            after.iter().filter_map(piece),
            zone,
        ) else {
            continue;
        };
        // how far the run is swept on past a side's far end: as far as the mitre there takes,
        // the same on both its sides
        let mut lead = |k: Option<usize>, pay: &mut dyn FnMut(usize) -> Result<(), MakeError>| {
            let Some((k, m, sec)) = k.and_then(|k| Some((k, all.corner_at(k)?, sections.get(k)?)))
            else {
                return Ok(None);
            };
            if let Some(&known) = leads.get(&k) {
                return Ok(Some(known));
            }
            // six reaches
            pay(edges.saturating_mul(6))?;
            let far = sec.lead(&m, false)?;
            leads.insert(k, far);
            Ok::<_, MakeError>(Some(far))
        };
        let past = [
            lead(before.last().copied(), &mut pay)?,
            lead(
                after
                    .last()
                    .copied()
                    .and_then(|k| all.next(k, pieces.len())),
                &mut pay,
            )?,
        ];
        let (inward, axis) = (corner.inward(m.to), corner.axis());
        // to the inside, to the outside, up and down
        pay(edges.saturating_mul(4))?;
        let [inner, outer, up, down] = [inward, -inward, axis, -axis].map(|d| sec.reach(m.at, d));
        sec.halted()?;
        let Some(mitre) = corner.mitre(inner, past, zone) else {
            continue;
        };
        if mitre.past_end {
            continue;
        }
        let outer = outer.max(0.0);
        let apart = mitre.apart(outer, inner, zone);
        if !mitre.curved {
            if apart && mitre.ends_inside.is_none() {
                on_plane.push(OnLocus {
                    corner: m.corner,
                    off: mitre.off,
                    outlines: None,
                });
            }
            continue;
        }
        let pad = 0.05 * (up + down).max(0.0) + 1e-3;
        let own = lead(Some(i), &mut pay)?;
        let mut outline = |side| -> Result<Region, MakeError> {
            let segs = mitre
                .outline(side, outer, own)
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
            // its segments are asked of each other
            pay(segs.len().saturating_mul(segs.len()))?;
            Ok(Region::new(segs, Vec::new(), res)?)
        };
        let cuts = [outline(locus::Side::Before)?, outline(locus::Side::After)?];
        let (at, x) = corner.place();
        out.insert(
            m.corner,
            Located {
                frame: Frame::new(at - axis * (down + pad), axis, x)
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?,
                height: up + down + 2.0 * pad,
                cuts,
                outer,
                inner,
                axis,
                apart,
                beside: (
                    [i.checked_sub(1).unwrap_or(pieces.len() - 1), i],
                    [own, past[0], past[1]].map(|l| l.unwrap_or(0.0)),
                ),
                mitre,
            },
        );
    }
    pay(out.len())?;
    // farther in than an end inside the profile the runs may come near each other again, but
    // where the cut of another corner ends at that same place: the two sides leave nothing
    // between them there, and the other cut takes them up from the far end
    let ends: Vec<(usize, Point3)> = out
        .iter()
        .filter_map(|(&k, l)| Some((k, l.mitre.ends_inside?)))
        .collect();
    pay(ends.len().saturating_mul(ends.len()))?;
    out.retain(|&k, l| {
        l.mitre
            .ends_inside
            .is_none_or(|e| ends.iter().any(|&(o, p)| o != k && p.distance(e) <= zone))
    });
    // the pieces a corner's plane alone does not part, asked in the plane of the path
    let by_pieces: BTreeMap<[usize; 2], usize> =
        out.iter().map(|(&k, l)| (l.beside.0, k)).collect();
    let mut once = Vec::new();
    for (&k, l) in out.iter().filter(|(_, l)| !l.apart) {
        let ([a, b], leads) = l.beside;
        let other = by_pieces.get(&[b, a]).filter(|&&o| o != k);
        let other = other.and_then(|o| out.get(o));
        let other = other.map(|o| (&o.mitre, (o.outer, o.inner)));
        let reach = (l.outer, l.inner);
        if l.mitre.meets_once(reach, leads, other, zone, &mut pay)? {
            once.push(k);
        }
    }
    for k in once {
        if let Some(l) = out.get_mut(&k) {
            l.apart = true;
        }
    }
    Ok((out, on_plane))
}

/// By loop and segment of the section `sec`, placed at the start of a piece of length `length`,
/// whether the cuts at the ends of its smooth side leave nothing of the wall the segment sweeps
/// along it: `ends` gives, for each end cut on its locus, the corner, the side the piece is on
/// and how much of that side lies between the two. The cut takes more the farther in a point runs,
/// so a segment keeps the most where it comes nearest the path.
fn behind_locus(
    sec: &Section<'_>,
    loops: &[(&[Segment], bool, scx_planar::LoopId)],
    ends: &[(&Located, locus::Side, f64)],
    (piece, length): (&Piece, f64),
) -> Vec<Vec<bool>> {
    let Some((t, _)) = piece.tangents() else {
        return loops.iter().map(|l| vec![false; l.0.len()]).collect();
    };
    let gone = |levels: &dyn Fn(Vec3) -> (f64, f64)| {
        let taken: f64 = ends
            .iter()
            .map(|(l, side, before)| {
                let (lo, hi) = levels(l.axis.cross(t.as_vec()));
                let foot = l.mitre.taken(*side, lo.max(hi.min(0.0))).unwrap_or(0.0);
                (foot - before).clamp(0.0, length)
            })
            .sum();
        length - taken <= sec.zone
    };
    loops
        .iter()
        .map(|(segs, ..)| {
            segs.iter()
                .map(|g| {
                    gone(&|d| {
                        let off = (sec.origin - ends_start(piece)).dot(d);
                        let (lo, hi) = walls::extent_along(
                            core::slice::from_ref(g),
                            Vec2::new(sec.x.dot(d), sec.y.dot(d)),
                        );
                        (off + lo, off + hi)
                    })
                })
                .collect()
        })
        .collect()
}

/// A piece's start.
fn ends_start(p: &Piece) -> Point3 {
    ends(p).0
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
/// one made from it, else itself unless removed (the vertex analogue of [`kept`]).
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
    /// The plane it lies on where the mitre's own cut of a run left it there: every such face of one
    /// number was made by one plane, and it is `None` where which one is not told. That is the corner's
    /// own number, but for a plane halving the turn past a lost piece ([`outrun::End::planes`]), which
    /// two corners share.
    cut: Option<usize>,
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

/// Every face a union made of each face of its two operands, its changes read once: what
/// [`kept_all`] finds of one by searching them all, and for the right operand (operand 1) each
/// piece made of a face and the face it merged into.
pub(super) struct Every {
    left: KeptIndex<FaceId>,
    right: BTreeMap<FaceId, Vec<FaceId>>,
}

impl Every {
    /// Each entry is paid for from `asks` before it is read.
    pub(super) fn of(
        changes: &EntityChanges<FaceId>,
        asks: &mut Asks<'_>,
        stop: &Halt,
    ) -> Result<Self, MakeError> {
        let left = changes.kept_index(|n| crossing::charge(asks, n as u64, stop))?;
        let mut right: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
        let created = changes.created.iter().map(|(id, os)| (*id, os.iter()));
        let merged = changes.merged.iter().map(|m| (m.survivor, m.taken.iter()));
        for (to, origins) in created.chain(merged) {
            for o in origins {
                crossing::charge(asks, 1, stop)?;
                if let Origin::Operand(k, Entity::Face(g)) = *o
                    && k == Operand::from_raw(1)
                {
                    right.entry(g).or_default().push(to);
                }
            }
        }
        Ok(Self { left, right })
    }

    pub(super) fn left(&self, f: FaceId) -> Vec<FaceId> {
        self.left.of(f).collect()
    }

    pub(super) fn right(&self, g: FaceId) -> Vec<FaceId> {
        self.right.get(&g).cloned().unwrap_or_default()
    }

    /// Every face the union made of the caps `a` (its left operand's) and `b` (its right's), each
    /// once, in order.
    pub(super) fn capped(&self, a: &[FaceId], b: &[FaceId]) -> Vec<FaceId> {
        let left = a.iter().flat_map(|&f| self.left(f));
        let made = left.chain(b.iter().flat_map(|&g| self.right(g)));
        let mut seen = BTreeSet::new();
        made.filter(|&f| seen.insert(f)).collect()
    }
}

/// A path piece's index and its walls that may be buried, `[loop][segment]`.
pub(super) type LooseWalls = (usize, Vec<Vec<Option<Wall>>>);

/// `walls` with their faces taken by `map` ([`left_of`]), a wall no face is left of `None`.
fn loosely(walls: Vec<LooseWalls>, map: &dyn Fn(FaceId) -> Vec<FaceId>) -> Vec<LooseWalls> {
    walls
        .into_iter()
        .map(|(piece, loops)| {
            let loops = loops
                .into_iter()
                .map(|l| {
                    l.into_iter()
                        .map(|w| w.and_then(|w| left_of(&w, map)))
                        .collect()
                })
                .collect();
            (piece, loops)
        })
        .collect()
}

/// A path piece's index and its walls, `[loop][segment]`.
pub(super) type PieceWalls = (usize, Vec<Vec<Wall>>);

/// The wall of these faces, each named once: one is [`Wall::Face`], two are [`Wall::Split`] and
/// more [`Wall::Pieces`]; none, [`Wall::Buried`].
pub(super) fn wall_of(faces: Vec<FaceId>) -> Wall {
    let mut seen = BTreeSet::new();
    let once: Vec<FaceId> = faces.into_iter().filter(|&f| seen.insert(f)).collect();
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

/// `w` carried by `map` as by [`united`]; `None` where that leaves no face of a wall that was not
/// buried before.
pub(super) fn left_of(w: &Wall, map: &dyn Fn(FaceId) -> Vec<FaceId>) -> Option<Wall> {
    let now = united(w.clone(), map);
    (now != Wall::Buried || *w == Wall::Buried).then_some(now)
}

/// `walls` carried by `map`, every face made of a face. A wall no face is left of is
/// [`Wall::Buried`] ([`united`]) where `may` holds it (by piece, loop and segment), and
/// [`Unsupported::CornerWallLost`] elsewhere. Each wall is paid for by `pay` as it is reached, before
/// a face of it is read: a unit for each face it names, and one for a wall of none.
fn through(
    walls: Vec<PieceWalls>,
    map: &dyn Fn(FaceId) -> Vec<FaceId>,
    may: &dyn Fn(usize, usize, usize) -> bool,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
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
                            pay(w.count().max(1))?;
                            if may(piece, l, g) {
                                Ok(united(w, map))
                            } else {
                                left_of(&w, map).ok_or_else(lost)
                            }
                        })
                        .collect::<Result<Vec<Wall>, MakeError>>()
                })
                .collect::<Result<Vec<_>, MakeError>>()
                .map(|l| (piece, l))
        })
        .collect()
}

/// A corner cut on its locus, as the reading of the others knows it.
#[derive(Clone, Debug)]
pub(super) struct OnLocus {
    pub(super) corner: usize,
    /// How far that cut comes off the plane halving the corner, along a run.
    off: f64,
    /// What it takes from the run into the corner and from the one out of it, as polygons in the
    /// path's space, square to `axis`; `None` where the box, that much wider, has to do.
    outlines: Option<([Vec<Point3>; 2], Vec3)>,
}

/// How far a polygon of [`OnLocus`] may stray from the outline it stands for (mm): under the
/// cells the reading comes down to.
const STRAY: f64 = 1e-4;

/// What a cutter takes: the points `p` of `d . (p - at) <= most` for each, `at` its corner.
type Box3 = [(Vec3, f64); 4];

/// Whether the cuts on the planes halving the corners of `path`, but for those `spared` (they keep
/// both runs to their ends) and those cut `on_locus` (each with how far that comes off the plane,
/// along a run: a box wider by as much holds what the cut there takes), leave the sweep's volume right (module
/// `flat_loss`), the profile `region` placed in the axes `(x, y)` at
/// the path's start. Read from the geometry alone, before any wall is built; `asks` pays for it.
///
/// The volume the loss is held against is no more than the sweep's: the profile's area, square to
/// the path, times the way its centroid takes along the pieces (Pappus), less all the corners'
/// cuts take, what the runs gain outside a corner left out. Where two legs away from a corner run
/// through each other what they share counts twice.
pub(super) fn cut_flat_wrong(
    path: &Path,
    region: &Region,
    (x, y): (Vec3, Vec3),
    (spared, on_locus): (&[usize], &[OnLocus]),
    res: Resolution,
    asks: &mut Asks<'_>,
    stop: &Halt,
) -> Result<Told, MakeError> {
    let Some(q) = curved(path, region, (x, y), (spared, on_locus), res, asks, stop)? else {
        return Ok(Told::Right);
    };
    let mut pay = |work: u64| crossing::charge(asks, work, stop);
    let told = flat_loss::told(&q.asked, q.whole, res.zone().mm(), stop, &mut pay)?;
    Ok(if told == Told::Right && !q.unread.is_empty() {
        Told::Unread(q.unread)
    } else {
        told
    })
}

/// What [`cut_flat_wrong`] asks of a path.
pub(super) struct Curved {
    pub(super) asked: Vec<flat_loss::Asked>,
    /// The corners not judged, in order.
    pub(super) unread: Vec<usize>,
    /// The sweep's volume but for its corners.
    pub(super) whole: f64,
}

/// The corners of `path` as [`cut_flat_wrong`] reads them; `None` where no cut on a plane is off
/// a curve.
pub(super) fn curved(
    path: &Path,
    region: &Region,
    (x, y): (Vec3, Vec3),
    (spared, on_locus): (&[usize], &[OnLocus]),
    res: Resolution,
    asks: &mut Asks<'_>,
    stop: &Halt,
) -> Result<Option<Curved>, MakeError> {
    let zone = res.zone().mm();
    let mut pay = |work: u64| crossing::charge(asks, work, stop);
    let mut pieces: Vec<(Piece, f64)> = Vec::new();
    for (p, f, _) in path.joints() {
        pay(1)?;
        pieces.push((*p, f));
    }
    if !pieces.iter().any(|(p, _)| matches!(p, Piece::Arc { .. })) {
        return Ok(None);
    }
    let Some(all) = cuts(path, res, &[], true) else {
        return Ok(None);
    };
    pay(u64::try_from(spared.len()).unwrap_or(u64::MAX))?;
    let spared: BTreeSet<usize> = spared.iter().copied().collect();
    pay(u64::try_from(on_locus.len()).unwrap_or(u64::MAX))?;
    let on_locus: BTreeMap<usize, &OnLocus> = on_locus.iter().map(|o| (o.corner, o)).collect();
    let off_plane = |m: &Mitre| on_locus.get(&m.corner).map(|o| o.off);
    let edges = core::iter::once(region.outer())
        .chain(region.holes())
        .map(|l| l.segments().len())
        .sum::<usize>();
    let edges = u64::try_from(edges).unwrap_or(u64::MAX);
    pay(edges)?;
    let n = pieces.len();
    let stops: Vec<Stop> = pieces.iter().map(|&(_, f)| Stop::At(f)).collect();
    let stations = frames(path, &stops).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let outer = region.outer().segments();
    let section = |i: usize| {
        stations.get(i).map(|st| Section {
            outer,
            origin: st.at,
            x: st.turn.apply(x),
            y: st.turn.apply(y),
            zone,
            stop,
        })
    };
    // the volume but for the corners: the profile's area times the way its centroid takes
    let centroid = region
        .centroid()
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let square = pieces
        .first()
        .and_then(|(p, _)| p.tangents())
        .map_or(1.0, |(t, _)| x.cross(y).dot(t.as_vec()).abs());
    let area = region.area() * square;
    let mut whole = 0.0;
    for (i, (p, _)) in pieces.iter().enumerate() {
        let way = match (p, section(i)) {
            (
                Piece::Arc {
                    centre,
                    axis,
                    angle,
                    ..
                },
                Some(s),
            ) => {
                let at = s.origin + s.x * centroid.x + s.y * centroid.y;
                (at - *centre).cross(axis.as_vec()).length() * angle.abs()
            }
            _ => p.length(),
        };
        whole += area * way;
    }
    let before_of = |i: usize| i.checked_sub(1).or_else(|| all.closed.then(|| n - 1));
    let after_of = |i: usize| {
        (i + 1 < n)
            .then_some(i + 1)
            .or_else(|| all.closed.then_some(0))
    };
    let corner_at = |i: usize| {
        if i == 0 {
            all.closing
        } else {
            all.before.get(i).copied().flatten()
        }
    };
    // how far a run is swept on past the corner at piece `k`'s start, the same on both its sides;
    // `None` where the path ends there, and at a corner that keeps both runs to their ends
    let lead = |k: Option<usize>| -> Result<Option<f64>, MakeError> {
        let cut = |m: &Mitre| !spared.contains(&m.corner);
        match k.and_then(|k| Some((corner_at(k).filter(cut)?, section(k)?))) {
            Some((m, sec)) => sec.lead(&m, false).map(Some),
            None => Ok(None),
        }
    };
    // by piece, what the runs into and out of the corner at its start are cut by there: the
    // points `p` of `d . (p - at) <= most` for each
    let mut boxes: Vec<Option<(Mitre, [Box3; 2])>> = Vec::with_capacity(n);
    // the same at the corners `spared`, whose runs keep their own pieces whole
    let mut kept: Vec<Option<(Mitre, [Box3; 2])>> = Vec::with_capacity(n);
    for i in 0..n {
        let (Some(m), Some(last), Some(sec)) = (corner_at(i), before_of(i), section(i)) else {
            boxes.push(None);
            kept.push(None);
            continue;
        };
        let spare = spared.contains(&m.corner);
        // two boxes, each asks for the profile's reach a score of times and three
        pay(edges.saturating_mul(46))?;
        // the profile as the run into the corner carries it
        let (into, out) = (m.from.as_vec(), m.to.as_vec());
        let axis = into
            .cross(out)
            .normalized()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            .as_vec();
        let back = |v: Vec3| {
            axis.cross(into) * v.dot(axis.cross(out)) + axis * v.dot(axis) + into * v.dot(out)
        };
        let arriving = Section {
            origin: m.at + back(sec.origin - m.at),
            x: back(sec.x),
            y: back(sec.y),
            ..sec
        };
        let cut = |k: usize, exit: bool| -> Result<Box3, MakeError> {
            let arc = pieces.get(k).and_then(|(p, _)| match *p {
                Piece::Arc {
                    centre,
                    axis,
                    angle,
                    ..
                } => Some((centre, axis, angle)),
                _ => None,
            });
            // the same box the run is cut by ([`swept`])
            let (sec, dir) = if exit { (arriving, into) } else { (sec, -out) };
            let (frame, size) = sec.cutter(&m, exit, dir, sec.lead(&m, exit)?, arc)?;
            let [_, dv, dn] = size.map(Length::mm);
            let from = frame.origin() - m.at;
            let (v, n) = (frame.y().as_vec(), frame.z().as_vec());
            let wider = off_plane(&m).unwrap_or(0.0);
            Ok([
                (v, from.dot(v) + dv + wider),
                (-v, wider - from.dot(v)),
                (n, from.dot(n) + dn + wider),
                (-n, wider - from.dot(n)),
            ])
        };
        let both = cut(last, true).and_then(|a| Ok((m, [a, cut(i, false)?])));
        if spare {
            boxes.push(None);
            kept.push(both.ok());
        } else {
            boxes.push(Some(both?));
            kept.push(None);
        }
    }
    // the runs between corners by their first and last pieces, a closed path's first from its
    // first corner on; of a path of many pieces none, each corner would be asked of all
    let mut spans: Vec<(usize, usize)> = Vec::new();
    if n <= flat_loss::PIECES {
        let starts: Vec<usize> = (0..n)
            .filter(|&i| corner_at(i).is_some() || (i == 0 && !all.closed))
            .collect();
        for (k, &s) in starts.iter().enumerate() {
            let next = starts
                .get(k + 1)
                .or_else(|| starts.first())
                .copied()
                .unwrap_or(0);
            spans.push((s, if next == 0 { n } else { next } - 1));
        }
    }
    let run_of = |i: usize| {
        spans
            .iter()
            .position(|&(a, b)| {
                if a <= b {
                    a <= i && i <= b
                } else {
                    i >= a || i <= b
                }
            })
            .unwrap_or(usize::MAX)
    };
    let mut asked = Vec::new();
    // the corners not judged
    let mut unread = Vec::new();
    for i in 0..n {
        let (Some(Some((m, cuts))), Some(last), Some(sec)) =
            (boxes.get(i), before_of(i), section(i))
        else {
            continue;
        };
        if off_plane(m).is_some() {
            continue;
        }
        // each side, from the corner away, to the next corner or the path's end
        let (mut before, mut after) = (vec![last], vec![i]);
        while let Some(&k) = before.last()
            && corner_at(k).is_none()
            && let Some(j) = before_of(k)
            && j != last
        {
            pay(1)?;
            before.push(j);
        }
        while let Some(&k) = after.last()
            && let Some(j) = after_of(k)
            && corner_at(j).is_none()
            && j != i
        {
            pay(1)?;
            after.push(j);
        }
        let piece = |k: &usize| pieces.get(*k).map(|p| &p.0);
        let Some(corner) = locus::Corner::new(
            m.at,
            (m.from, m.to),
            before.iter().filter_map(piece),
            after.iter().filter_map(piece),
            zone,
        ) else {
            unread.push(m.corner);
            continue;
        };
        // the pieces at whose starts the sides' far corners are
        let ends_at = [
            before.last().copied(),
            after.last().copied().and_then(after_of),
        ];
        // the profile's reach four times for the box here, and for how far a run goes on past a
        // corner six times: at both ends of both sides, and of every run; and the outline
        let runs = u64::try_from(spans.len()).unwrap_or(u64::MAX);
        pay(edges.saturating_mul(runs.saturating_mul(12).saturating_add(30)))?;
        let past = [lead(ends_at[0])?, lead(ends_at[1])?];
        // a box of a corner at `at` in this one's plane; `None` where it leans out of it
        let flat = |at: Point3, cut: &Box3| -> Option<locus::Cut> {
            let mut out = [(Vec2::new(0.0, 0.0), 0.0); 4];
            for (o, &(d, most)) in out.iter_mut().zip(cut) {
                if d.dot(corner.axis()).abs() > G1_TANGENTS {
                    return None;
                }
                *o = (corner.flat(d), most + d.dot(at - m.at));
            }
            Some(out)
        };
        // what the cut at the corner `f` takes of the run into it (0) or out of it (1), here
        let taken = |f: &Mitre, cuts: &[Box3; 2], side: usize| -> Option<flat_loss::Taken> {
            let outlines = on_locus.get(&f.corner).and_then(|o| o.outlines.as_ref());
            let Some((outlines, axis)) = outlines else {
                return Some(flat_loss::Taken::Box(flat(f.at, cuts.get(side)?)?));
            };
            if axis.cross(corner.axis()).length() > G1_TANGENTS {
                return None;
            }
            let points = outlines.get(side)?.iter();
            Some(flat_loss::Taken::Outline {
                points: points.map(|&p| corner.flat(p - m.at)).collect(),
                stray: STRAY,
            })
        };
        // a run as this corner's plane has it; at each end its cut and how far it is swept on
        let run = |&(a, b): &(usize, usize)| -> Option<flat_loss::Run> {
            let mut steps = Vec::new();
            let mut k = a;
            loop {
                steps.push(corner.step(piece(&k)?, 1.0, zone)?);
                if k == b {
                    break;
                }
                k = after_of(k)?;
            }
            let end = |j: Option<usize>, into: bool| -> Option<Option<flat_loss::RunEnd>> {
                let Some(j) = j.filter(|&j| corner_at(j).is_some()) else {
                    return Some(None);
                };
                let whole = kept.get(j).and_then(Option::as_ref);
                let found = boxes.get(j).and_then(Option::as_ref).or(whole);
                let known = found.and_then(|(f, cuts)| {
                    let cut = taken(f, cuts, usize::from(!into))?;
                    let lead = section(j)?.lead(f, false).ok()?;
                    Some(flat_loss::RunEnd {
                        cut,
                        lead,
                        kept: whole.is_some(),
                    })
                });
                // a run cut by a box not known here holds nothing for sure
                match known {
                    None if corner_at(j).is_some_and(|m| !spared.contains(&m.corner)) => None,
                    e => Some(e),
                }
            };
            Some(flat_loss::Run {
                steps,
                ends: [end(Some(a), false)?, end(after_of(b), true)?],
            })
        };
        let far = |side: usize| -> Result<Option<flat_loss::Far>, MakeError> {
            let Some(j) = ends_at.get(side).copied().flatten() else {
                return Ok(None);
            };
            let Some(Some((f, cuts))) = boxes.get(j) else {
                return Ok(None);
            };
            // the run beyond: before the far corner for the side into this one, else past it
            let (k, left, own, others) = if side == 0 {
                (before_of(j), -1.0, 1, 0)
            } else {
                (Some(j), 1.0, 0, 1)
            };
            let Some(k) = k else { return Ok(None) };
            // the corner at the far end of its first piece, if one is there
            let end = if side == 0 { Some(k) } else { after_of(k) };
            let (Some(next), Some(own), Some(others), Some(on)) = (
                piece(&k).and_then(|p| corner.step(p, left, zone)),
                taken(f, cuts, own),
                taken(f, cuts, others),
                past.get(side).copied().flatten(),
            ) else {
                return Ok(None);
            };
            let more = end.and_then(corner_at).and_then(|m| off_plane(&m));
            let to = match lead(end)? {
                None => next.length,
                Some(_) if next.round.is_some() => 0.5 * next.length,
                Some(cut) => next.length - cut,
            };
            let to = (to - more.unwrap_or(0.0)).max(0.0);
            Ok(Some(flat_loss::Far {
                cuts: [own, others],
                next,
                to,
                lead: on,
            }))
        };
        let inward = corner.inward(m.to);
        let reach = [-sec.reach(m.at, -inward), sec.reach(m.at, inward)];
        let up = m.to.as_vec().cross(inward);
        let height = sec.reach(m.at, up) + sec.reach(m.at, -up);
        sec.halted()?;
        let seen = |v: Vec3| Vec2::new(sec.x.dot(v), sec.y.dot(v));
        let level = (seen(inward), (sec.origin - m.at).dot(inward));
        let outline = flat_loss::Outline::new(region, level, seen(up), reach, height, stop)?;
        let [Some(into), Some(out)] = [flat(m.at, &cuts[0]), flat(m.at, &cuts[1])] else {
            unread.push(m.corner);
            continue;
        };
        let far = [far(0)?, far(1)?];
        let unboxed = |side: usize| {
            let there = ends_at.get(side).copied().flatten().and_then(corner_at);
            far.get(side).is_none_or(Option::is_none)
                && there.is_some_and(|m| off_plane(&m).is_some())
        };
        let far_on_locus = [unboxed(0), unboxed(1)];
        let tip = |side: usize| -> Option<flat_loss::Tip> {
            let m = ends_at.get(side).copied().flatten().and_then(corner_at)?;
            let s = corner.sides.get(side)?.last()?;
            let (from, to) = (corner.flat(m.from.as_vec()), corner.flat(m.to.as_vec()));
            let next = if side == 0 { from * -1.0 } else { to };
            Some(flat_loss::Tip::new(s.ways[1], s.normals()[1], next))
        };
        let tips = [tip(0), tip(1)];
        let runs = spans.iter().map(run).collect();
        asked.push(flat_loss::Asked {
            name: m.corner,
            outline,
            past,
            cuts: [into, out],
            far,
            far_on_locus,
            tips,
            runs,
            closed: all.closed,
            own: [run_of(last), run_of(i)],
            corner,
        });
    }
    // (a run whose far reach was read after a stop is not known: that is no answer)
    stop.check()?;
    unread.sort_unstable();
    Ok(Some(Curved {
        asked,
        unread,
        whole,
    }))
}

/// Refuses by the corner's name a sweep [`cut_flat_wrong`] does not tell to be right, but for
/// the corners it does not judge: those are the answer, for [`cut_flat`] to name on the body.
pub(super) fn flat_cuts_right(
    path: &Path,
    region: &Region,
    axes: (Vec3, Vec3),
    not_flat: (&[usize], &[OnLocus]),
    asks: &mut Asks<'_>,
    cx: &Cx<'_>,
) -> Result<Vec<usize>, MakeError> {
    let res = cx.doc.resolution();
    match cut_flat_wrong(path, region, axes, not_flat, res, asks, cx.stop)? {
        // a corner not judged is built on its plane as before, and named (decided on PF10913;
        // PF11451 is its right cut)
        Told::Right => Ok(Vec::new()),
        Told::Unread(corners) => Ok(corners),
        Told::Lost(corner) => Err(MakeError::Unsupported(Unsupported::CornerCurved { corner })),
    }
}

/// Names on `body` the `corners` cut on their planes, unjudged ([`flat_cuts_right`]).
pub(super) fn cut_flat(body: &Brep, corners: Vec<usize>, warnings: &mut Vec<Warning>) {
    if let Some(entity) = solid_of(body) {
        warnings.extend(corners.into_iter().map(|corner| Warning {
            entity,
            kind: WarningKind::CornerCutFlat { corner },
        }));
    }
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
    let mut flat = Vec::new();
    if let Profile::Region(r) = profile {
        let axes = (plane.x().as_vec(), plane.y().as_vec());
        flat = flat_cuts_right(path, r, axes, (&[], &[]), asks, cx)?;
    }
    let mut made = walls::built(profile, joins, plane, path, *cx.doc)?;
    cut_flat(&made.body, flat, &mut made.faces.warnings);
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
/// (module docs), or two of its pieces found to meet ([`crossing`]), which `asks` pays for. `path` with
/// what it is to the section, where [`takes_region`] read that.
pub(super) fn plain(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: (&Path, Option<Ring>),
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
    (path, ring): (&Path, Option<Ring>),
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
    let section = Profile::Region(profile);
    match swept(section, joins, plane, (path, ring), true, asks, cx) {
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
    // a sheet's pieces are not asked whether they meet: it pays for the points its runs are kept
    // by ([`core_point`]) and for reading where its faces went
    let mut budget = cx.budget();
    let mut asks = Asks::new(&mut budget);
    let chain = Profile::Chain(profile);
    let made = swept(chain, joins, plane, (path, None), false, &mut asks, cx);
    cx.scratch.note_charged(budget.used().min(budget.limit()));
    match made? {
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
    (path, ring): (&Path, Option<Ring>),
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
        let made = swept(profile, joins, &r.plane, (&r.path, None), part, asks, cx);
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
    let mut pay = |n: usize| crossing::charge(asks, n as u64, cx.stop);
    let ring = match (ring, profile) {
        (Some(ring), _) => ring,
        (None, Profile::Region(r)) => Ring::round(r, path, res, &mut pay)?,
        (None, Profile::Chain(_)) => Ring::No,
    };
    let mirror = match profile {
        Profile::Region(r) => bent::mirror_symmetric(r, plane, path, ring, zone),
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
            meets_cut(r, plane, (path, ring), res, mirror, &mut pay)?
        }
        _ => (Vec::new(), Taken::No),
    };
    let bent_taken = match profile {
        Profile::Region(r) => bent_runs(r, plane, path, res, mirror, &mut pay)?,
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
    if cuts(path, res, &meet, every).is_none() {
        return whole_path(profile, joins, plane, path, asks, cx);
    }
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
    // (these are read whole: what they are asked is not only what [`Section::halted`] ends)
    let going = Halt::new();
    let section = |(origin, x, y): (Point3, Vec3, Vec3)| Section {
        outer,
        origin,
        x,
        y,
        zone,
        stop: &going,
    };
    let is_arc = |i: usize| matches!(pieces.get(i), Some((Piece::Arc { .. }, _)));
    // where the profile outruns a line between two turns, how the runs end that are left to meet
    // there (module `outrun`): each line of such a stretch is a run of its own
    let outruns = match (profile, cuts(path, res, &vec![true; n], true)) {
        (Profile::Region(r), Some(all)) => {
            let legs = legs(&pieces, &all);
            let reach = |k: usize, d: Vec3| {
                let at = legs.get(k).and_then(|l| l.pieces.first());
                at.and_then(|&i| stations.get(i)).map_or(0.0, |st| {
                    section((st.at, st.turn.apply(x), st.turn.apply(y))).reach(st.at, d)
                })
            };
            let place = |k: usize| {
                let i = *legs.get(k)?.pieces.first()?;
                let st = stations.get(i)?;
                Some((st.turn.apply(x), st.turn.apply(y)))
            };
            let mut lines: Option<Vec<bool>> = None;
            let mut outrun = |piece: usize| {
                let lines = match &mut lines {
                    Some(l) => l,
                    none => none.insert(walls::mitres_meet(r, plane, path, zone)?),
                };
                Ok(lines.get(piece).copied().unwrap_or(false))
            };
            // each line asks a few times how far the profile reaches
            // (and whether a line is outrun is read by each piece of it for the whole of it)
            let read: usize = legs.iter().map(|l| l.pieces.len() * l.pieces.len()).sum();
            crossing::charge(asks, (legs.len() * outer.len() + read) as u64, cx.stop)?;
            let mut pay = |n: usize| crossing::charge(asks, n as u64, cx.stop);
            outrun::outruns(
                &legs,
                (all.closed, ring == Ring::Folded),
                r,
                &place,
                &reach,
                &mut outrun,
                zone,
                &mut pay,
            )?
        }
        _ => Outruns::default(),
    };
    if !outruns.pieces.is_empty() {
        meet.resize(n, false);
        for &i in &outruns.pieces {
            if let Some(m) = meet.get_mut(i) {
                *m = true;
            }
        }
    }

    let round = path.is_closed(res);
    // what a run on through the close of a closed path turns by the way round, back at the
    // start: such a run sweeps each piece past the close with the section turned so before the
    // piece's own station turns it
    let way_round = if round { Some(turn_round(path)?) } else { None };
    let turned_round = way_round.is_some_and(|w| {
        let s = section((plane.origin(), x, y));
        let far = [x, -x, y, -y].map(|d| s.reach(s.origin, d).abs());
        ((w.apply(x) - x).length() + (w.apply(y) - y).length())
            * far.into_iter().fold(0.0, f64::max)
            > zone
    });
    // the corners whose runs meet on a locus (PF10913): decided from the path and the section
    let (located, on_plane) = match (profile, cuts(path, res, &meet, true)) {
        (Profile::Region(_), Some(all)) if !turned_round => {
            crossing::charge(asks, stations.len() as u64, cx.stop)?;
            let sections: Vec<Section<'_>> = stations
                .iter()
                .map(|st| Section {
                    stop: cx.stop,
                    ..section((st.at, st.turn.apply(x), st.turn.apply(y)))
                })
                .collect();
            located(&pieces, &all, &sections, res, asks, cx.stop)?
        }
        _ => (BTreeMap::new(), Vec::new()),
    };
    let Some(mut c) = cuts(path, res, &meet, every) else {
        return whole_path(profile, joins, plane, path, asks, cx);
    };

    // a run that ends past its corner's plane is swept on as much farther, with the lead's margin
    let farther = |lead: f64, m: &Mitre, exit: bool| {
        outruns
            .end(m.corner, exit)
            .map_or(lead, |e| lead.max(e.lead() * 1.1 + zone))
    };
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
            let of = |q: usize| run.pieces.get(q).copied().unwrap_or(q);
            let core = part_of(path, &given, of, res)?;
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
            let pre = entry.map_or(Ok(0.0), |m| {
                Ok::<_, MakeError>(farther(section(start).lead(&m, false)?, &m, false))
            })?;
            let post = exit.map_or(Ok(0.0), |m| {
                Ok::<_, MakeError>(farther(section(end).lead(&m, true)?, &m, true))
            })?;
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
    let before = |i: usize| i.checked_sub(1).or_else(|| round.then(|| n - 1));
    let after = |i: usize| (i + 1 < n).then_some(i + 1).or_else(|| round.then_some(0));
    let route_asked = Route::of(path, round, outer, (plane.origin(), x, y));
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
        let of = led(p.run.pieces.clone(), [p.entry.is_some(), p.exit.is_some()]);
        let of = |q: usize| of.get(q).copied().unwrap_or(q);
        let route = part_of(path, &route, of, res)?;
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
            Profile::Region(r) if every => {
                let run = p.run.pieces.iter().copied();
                let leads = [p.entry.is_some(), p.exit.is_some()];
                bent::takes(r, &frame, &route, zone, false)
                    .map_err(|e| Within::new(path, &route, run).with_leads(leads).error(e))?
            }
            Profile::Region(_) | Profile::Chain(_) => false,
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
                    // a corner cut on its locus takes nothing of the run's far side
                    let on_locus = located.contains_key(&m.corner);
                    let far = if !on_locus && !by_sides && r.holes().is_empty() {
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
                    if let Some(end) = outruns.end(m.corner, exit) {
                        let axes = (c.frame.x().as_vec(), c.frame.y().as_vec());
                        whole = end.outline(lead, axes.0, axes.1);
                    }
                    mitre_cuts.push(MitreCut {
                        corner: m.corner,
                        side: if exit {
                            locus::Side::Before
                        } else {
                            locus::Side::After
                        },
                        cut: whole,
                        undefined: undefined && !on_locus,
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
        // a run with a corner cut on its locus never takes the boxes, which cut on the plane:
        // where a lead's cutter would take a part of the sweep, each lead is swept alone and
        // the run, ending square there, is cut by its corners' own cuts (PF10913)
        let on_locus = lead_at.iter().any(|(m, _)| located.contains_key(&m.corner));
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
            if takes_kept && on_locus {
                for c in &mut leads_past {
                    c.alone = true;
                    c.crossing = true;
                }
                takes_kept = false;
            } else if takes_kept && !by_sides && undefined {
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
        if takes_kept && on_locus {
            for c in &mut leads_past {
                c.alone = true;
                c.crossing = true;
            }
            takes_kept = false;
            tight = None;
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
        && located.is_empty()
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
            if located.contains_key(&m.corner) {
                c.locus = Some((m.corner, m.side));
            }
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
    // a corner cut on its plane where the runs' walls meet off it (PF10913): refused, before any
    // sweep. A corner that keeps the swept points instead is not cut there.
    let mut flat = Vec::new();
    if let Profile::Region(r) = profile {
        let spared: Vec<usize> = planned
            .iter()
            .zip(prepared.iter().zip(&mitred_at))
            .filter(|(_, (r, _))| !r.leads_past.is_empty())
            .flat_map(|(p, (_, at))| {
                [p.entry, p.exit]
                    .into_iter()
                    .flatten()
                    .map(|m| m.corner)
                    .filter(|k| !at.contains(k) && !located.contains_key(k))
            })
            .collect();
        let mut on_locus: Vec<OnLocus> = located.iter().map(|(&k, l)| l.known(k)).collect();
        on_locus.extend(on_plane.into_iter().filter(|o| !spared.contains(&o.corner)));
        flat = flat_cuts_right(path, r, (x, y), (&spared, &on_locus), asks, cx)?;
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
                // the ends of its smooth side cut on their locus, and its place from each
                let smooth = |j: usize| joint_smooth(&p.given, j);
                let (mut back, mut on) = (0, 0);
                while back < k && smooth(k - back - 1) {
                    back += 1;
                }
                while k + on + 1 < p.given.len() && smooth(k + on) {
                    on += 1;
                }
                let at_entry = entry.filter(|_| back == k);
                let at_exit = exit.filter(|_| k + on + 1 == p.given.len());
                let long = |from: usize, count: usize| -> f64 {
                    p.given
                        .iter()
                        .skip(from)
                        .take(count)
                        .map(Piece::length)
                        .sum()
                };
                let cut_at: Vec<(&Located, locus::Side, f64)> = [
                    (at_entry, locus::Side::After, long(k - back, back)),
                    (at_exit, locus::Side::Before, long(k + 1, on)),
                ]
                .into_iter()
                .filter_map(|(m, side, k)| Some((located.get(&m?.corner)?, side, k)))
                .collect();
                let gone = if cut_at.is_empty() {
                    behind_walls(&sec, &loops, piece, &ends)?
                } else {
                    behind_locus(&sec, &loops, &cut_at, (piece, piece.length()))
                };
                behind.insert(i, gone);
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
    let ran = planned.len();
    // by run, the corners at its ends that are cut on their locus
    let sewn_at: Vec<[Option<usize>; 2]> = planned
        .iter()
        .map(|p| {
            [p.entry, p.exit].map(|m| {
                m.map(|m| m.corner)
                    .filter(|k| !part && located.contains_key(k))
            })
        })
        .collect();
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
            let leads = [entry.is_some() && !alone_in, exit.is_some() && !alone_out];
            let of = led(run.pieces.clone(), leads);
            let of = |q: usize| of.get(q).copied().unwrap_or(q);
            (part_of(path, &pieces, of, res)?, frame)
        } else {
            (route, frame)
        };
        let entry_led = entry.filter(|_| !alone_in);
        let exit_led = exit.filter(|_| !alone_out);
        let lead_in = usize::from(entry_led.is_some());
        let leads = [entry_led.is_some(), exit_led.is_some()];
        let route_in = Within::new(path, &route, run.pieces.iter().copied()).with_leads(leads);
        let made = match profile {
            Profile::Region(r) if by_sides => bent::plain(r, joins, &frame, &route, true, cx),
            _ => walls::built(profile, joins, &frame, &route, doc),
        }
        .map_err(|e| route_in.error(e))?;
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
                            cut: None,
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
                    cut: None,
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
        // the path's own end faces on this run, asked with its walls as `crossing::clear` does
        let own = |m: Option<Mitre>, f: &[FaceId]| if m.is_none() { f.to_vec() } else { vec![] };
        let caps = [
            own(run.entry, &made.faces.start),
            own(run.exit, &made.faces.end),
        ];
        let clear = |body: &Brep,
                     walls: &[PieceWalls],
                     [start, end]: &[Vec<FaceId>; 2],
                     keeps: &dyn Fn(Point3) -> bool,
                     asks: &mut Asks<'_>,
                     cx: &mut Cx<'_>|
         -> Result<Asked, MakeError> {
            let Some(back) = &back else {
                return Ok(Asked::Clear);
            };
            let of = |k: usize| {
                let piece = run.pieces.get(k);
                let found = walls.iter().find(|(i, _)| Some(i) == piece);
                let mut of = crossing::wall_faces(found.map(|(_, w)| w));
                of.extend(start.iter().filter(|_| k == 0));
                of.extend(end.iter().filter(|_| k + 1 == run.pieces.len()));
                of
            };
            Ok(match back.crossed(body, of, keeps, asks, cx.stop)? {
                Asked::Meet(met) => {
                    Asked::Meet(met.renamed(|k| run.pieces.get(k).copied().unwrap_or(s)))
                }
                Asked::Clear => Asked::Clear,
            })
        };
        // whether a point stands on the kept side of the run's mitre planes
        // (a run cut on a locus is asked after the cut: the locus is no plane)
        let on_locus = [entry, exit]
            .iter()
            .flatten()
            .any(|m| located.contains_key(&m.corner));
        let survives = |p: Point3| {
            if on_locus {
                return false;
            }
            let behind = |m: Option<Mitre>, way: f64| {
                m.is_none_or(|m| {
                    m.frame()
                        .is_ok_and(|(n, ..)| (p - m.at).dot(n) * way < -zone)
                })
            };
            behind(exit, 1.0) && behind(entry, -1.0)
        };
        // the walls and end faces of the run uncut were asked and are clear: so are their parts the
        // cut leaves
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
                    (true, [p, q])
                        if p.locus.is_none()
                            && q.locus.is_none()
                            && !p.alone
                            && !q.alone
                            && overlapping(p, q, zone) =>
                    {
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
                            if let Some((corner, side)) = c.locus
                                && let Some(l) = located.get(&corner)
                            {
                                blocks.push(l.cutter(side, c.alone, cx)?);
                                continue;
                            }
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
                // (named by the piece it leads to, or from, and by where the two meet)
                let last = run.pieces.last().copied().unwrap_or(s);
                let starts = |i: usize| pieces.get(i).map_or(1.0, |p| p.1);
                for (alone, c, m, piece, x, (beside, meets)) in [
                    (
                        alone_in,
                        leads_past.first(),
                        entry,
                        entry_lead(start.0, t0, pre),
                        start.1,
                        (s, starts(s)),
                    ),
                    (
                        alone_out,
                        leads_past.last(),
                        exit,
                        exit_lead(end.0, t1, post),
                        end.1,
                        (last, starts(last + 1)),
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
                        &part_of(path, &[piece], |_| beside, res)?,
                        doc,
                    )
                    .map_err(|e| e.renumbered(|_| beside, |corner| corner, |_| meets))?;
                    let span = crate::extrude::Span::new(Length::ZERO, Length::from_mm(c.height));
                    let cutters =
                        [crate::extrude::extrude(&outline_of(&c.cut)?, &c.frame, span, cx)?.body];
                    let tools: Vec<&Brep> = cutters.iter().collect();
                    let done =
                        boolean_all(&lead.body, &tools, BooleanOp::Subtract, cx).map_err(joined)?;
                    let ch = &done.changes;
                    let mut at_corners = Vec::new();
                    for (l, segs) in lead.faces.walls.first().into_iter().flatten().enumerate() {
                        for (g, w) in segs.iter().enumerate() {
                            for f in w.faces() {
                                at_corners.extend(kept_all(ch, f).into_iter().map(|face| {
                                    AtCorner {
                                        corner: m.corner,
                                        lead: Some((l, g)),
                                        cut: None,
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
                            cut: None,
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
                    match clear(&made.body, &walls, &caps, &survives, asks, cx)? {
                        Asked::Meet(met) if met.proved() => return Ok(Swept::Meet(met)),
                        Asked::Meet(_) => {}
                        Asked::Clear => uncut_clear = true,
                    }
                    let done =
                        boolean_all(&made.body, &rest, BooleanOp::Subtract, cx).map_err(joined)?;
                    // what the boxes leave on the run: its faces on the mitre planes
                    let mut pay = |n: usize| crossing::charge(asks, n as u64, cx.stop);
                    for (face, os) in &done.changes.faces.created {
                        if os.iter().any(|o| matches!(o, Origin::Operand(..))) {
                            let (corner, plane) = on_mitre(
                                &done.body,
                                *face,
                                &cut_corners,
                                &outruns,
                                zone,
                                &mut pay,
                            )?;
                            mitres.push(AtCorner {
                                corner,
                                lead: None,
                                cut: plane,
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
                // (the boxes are the entry's and then the exit's)
                let mut cutters = boxes.iter().map(CutFace::of);
                let faces = [entry, exit].map(|m| m.and_then(|_| cutters.next()));
                let mut pay = |n: usize| crossing::charge(asks, n as u64, cx.stop);
                let kept = core_point(&core, chain, start, faces, zone, &mut pay)?;
                let Some(kept) = kept else {
                    let corner = exit.or(entry).map_or(0, |m| m.corner);
                    return Err(MakeError::Unsupported(Unsupported::CornerOnArc { corner }));
                };
                let mut keep = vec![kept];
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
        let mut pay = |n: usize| crossing::charge(asks, n as u64, cx.stop);
        let every = map_changes
            .iter()
            .map(|ch| ch.faces.kept_index(&mut pay))
            .collect::<Result<Vec<_>, MakeError>>()?;
        let map_all = |f: FaceId| {
            let mut at = vec![f];
            for went in &every {
                at = at.into_iter().flat_map(|g| went.of(g)).collect();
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
        let may = |piece: usize, l: usize, g: usize| {
            meet.get(piece).copied().unwrap_or(false) || behind_at(piece, l, g)
        };
        let mut walls = through(walls, &map_all, &may, &mut pay)?;
        walls.sort_by_key(|(piece, _)| *piece);
        // (a mitre near the path's own end may leave its end face in several pieces)
        let caps = caps.map(|fs| {
            let mut seen = BTreeSet::new();
            let left = fs.into_iter().flat_map(&map_all);
            left.filter(|&f| seen.insert(f)).collect::<Vec<_>>()
        });
        if !uncut_clear && let Asked::Meet(met) = clear(&body, &walls, &caps, &|_| true, asks, cx)?
        {
            return Ok(Swept::Meet(met));
        }
        let [start, end] = caps;
        parts.push(Part {
            loose: Vec::new(),
            at_corners,
            warnings,
            walls,
            start,
            end,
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
    let clear_whole = |whole: &Part, asks: &mut Asks<'_>, cx: &Cx<'_>| {
        let of = |piece: usize| {
            let walls = whole.walls.iter().find(|(i, _)| *i == piece);
            let mut of = crossing::wall_faces(walls.map(|w| &w.1));
            if piece == 0 {
                of.extend(&whole.start);
            }
            if piece + 1 == n {
                of.extend(&whole.end);
            }
            of
        };
        // (two walls that leave a corner almost along each other are told apart by no search: the
        // plane is asked first)
        let asked = |i: usize| {
            c.corner_at(i)
                .is_some_and(|m| located.get(&m.corner).is_none_or(|l| !l.apart))
        };
        // the pieces either side of each corner, which are not asked as pieces that come back, by
        // the outer loop's walls and the caps: a hole's sweep lies inside them
        let mut outside: Vec<Vec<FaceId>> = vec![Vec::new(); n];
        if (0..n).any(asked) {
            for (piece, w) in &whole.walls {
                let Some(only) = outside.get_mut(*piece) else {
                    continue;
                };
                let walls = w.first().map_or(0, Vec::len);
                crossing::charge(asks, 1 + walls as u64, cx.stop)?;
                only.extend(w.first().into_iter().flatten().flat_map(Wall::faces));
            }
            if let Some(first) = outside.first_mut() {
                first.extend(&whole.start);
            }
            if let Some(last) = outside.last_mut() {
                last.extend(&whole.end);
            }
        }
        let mut told = BTreeSet::new();
        let outside = |i: usize| outside.get(i).map_or(&[][..], Vec::as_slice);
        for i in (0..n).filter(|&i| asked(i)) {
            let last = i.checked_sub(1).unwrap_or(n - 1);
            // (round a closed path of two pieces both corners are between the same two)
            if !told.insert((last.min(i), last.max(i))) {
                continue;
            }
            let of = (outside(last), outside(i));
            let met = crossing::Back::neighbours(&whole.body, (last, i), of, asks, cx.stop)?;
            if let Asked::Meet(_) = met {
                return Ok(met);
            }
        }
        crossing::Back::of(outer, (x, y), (path, closed), [None; 2], zone)?.crossed(
            &whole.body,
            of,
            |_| true,
            asks,
            cx.stop,
        )
    };
    let mut whole = match profile {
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
            // Two runs cut on the locus of their corner are left there by one wall, the same on
            // both: they are joined along its rims, the wall itself in no body (PF11426), and
            // united with the others. What other runs of the sweep they meet is asked of the
            // joined walls where all are. A lead swept alone overlaps its run, and runs found to
            // meet share volume: those are united.
            if parts.len() == ran && sewn_at.iter().flatten().any(Option::is_some) {
                let mut chains: Vec<Vec<Part>> = Vec::new();
                let mut open = false;
                for (p, [entry, exit]) in parts.into_iter().zip(&sewn_at) {
                    match chains.last_mut() {
                        Some(last) if open && entry.is_some() => last.push(p),
                        _ => chains.push(vec![p]),
                    }
                    open = exit.is_some();
                }
                // a closed path's last run goes on in its first
                if open
                    && chains.len() > 1
                    && sewn_at.first().is_some_and(|s| s[0].is_some())
                    && let Some(last) = chains.pop()
                    && let Some(first) = chains.first_mut()
                {
                    first.splice(0..0, last);
                }
                // round a closed path the one corner left is where the chain comes home: between
                // two lines both runs are cut there by the plane they meet on, and its two faces
                // would lie on each other inside the solid
                let home = |k: usize| {
                    let line = |i: usize| matches!(pieces.get(i), Some((Piece::Line { .. }, _)));
                    let at = (0..n).find(|&i| c.corner_at(i).is_some_and(|m| m.corner == k));
                    at.is_some_and(|i| line(i) && line(i.checked_sub(1).unwrap_or(n - 1)))
                };
                let ring = closed && chains.len() == 1 && ran > 1;
                let mut joined = Vec::with_capacity(chains.len());
                for mut chain in chains {
                    let sews = chain.len() > 1
                        || sewn_at.first().is_some_and(|s| s[0].is_some() && ran == 1);
                    joined.push(match chain.pop() {
                        Some(lone) if !sews => lone,
                        Some(end) => {
                            chain.push(end);
                            let on = |k: usize| located.contains_key(&k) || (ring && home(k));
                            joined_on_locus(chain, &on, &bury, asks, cx)?
                        }
                        None => continue,
                    });
                }
                parts = joined;
                if let [whole] = &parts[..]
                    && let Asked::Meet(met) = clear_whole(whole, asks, cx)?
                {
                    return Ok(Swept::Meet(met));
                }
            }
            // neighbours first, in a balanced tree
            while parts.len() > 1 {
                let mut next = Vec::with_capacity(parts.len().div_ceil(2));
                let mut it = parts.into_iter();
                while let Some(a) = it.next() {
                    match it.next() {
                        Some(b) => next.push(unite(a, b, &bury, asks, cx)?),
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
                            cut: None,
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
            sewn(parts, asks, cx)?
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
    // legs of a path may meet in one point alone, where the profile's and the path's sizes match:
    // said once, under the vertex the finished body has there, whatever the steps said (PF8581)
    if !located.is_empty() {
        let report = Report {
            warnings: core::mem::take(&mut whole.warnings),
            ..Report::<()>::empty(0)
        };
        let done = Done::new(whole.body, Changes::default(), report).say_pinched(&[]);
        whole.body = done.body;
        whole.warnings = done.report.warnings;
        // each step's records of edges it left behind are the solid's: one of each kind says all
        // that a score of the same do (83 on a bar at one corner, 26 of them different)
        whole.warnings.sort_unstable();
        whole.warnings.dedup();
    }
    cut_flat(&whole.body, flat, &mut whole.warnings);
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
///
/// With it the plane's number ([`AtCorner::cut`]): the corner's, or where a piece is lost beside one of
/// `cuts` the one of the planes there that is the face's; `None` where that is not one alone.
fn on_mitre(
    body: &Brep,
    face: FaceId,
    cuts: &[Mitre],
    outruns: &Outruns,
    zone: f64,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<(usize, Option<usize>), MakeError> {
    let absent = || {
        MakeError::Defect(Defect::Absent(Absent {
            entity: Entity::Face(face),
        }))
    };
    // a box's faces are planes, and a Boolean keeps a face's surface
    let f = body.face(face).ok_or_else(absent)?;
    let mut best: Option<(f64, usize)> = None;
    let Surface::Plane(p) = f.surface() else {
        // a cut on a corner's locus ([`Located`]) leaves a face standing out from the corner:
        // the corner nearest one of its vertices
        for v in f.uses().map(Use::start) {
            for m in cuts {
                let d = v.point().distance(m.at);
                if best.is_none_or(|(b, _)| d < b) {
                    best = Some((d, m.corner));
                }
            }
        }
        return best.map(|b| (b.1, Some(b.1))).ok_or_else(absent);
    };
    if cuts.iter().any(|m| outruns.ends.contains_key(&m.corner)) {
        // the face's own plane, by three points of it about the corner: its corners alone may lie on
        // two (the chord of an arc, the one corner of a closed curve)
        let (o, u, v) = (p.frame().origin(), p.frame().x(), p.frame().y());
        let (u, v) = (u.as_vec(), v.as_vec());
        let mut fits: Vec<(f64, (usize, usize))> = Vec::new();
        for m in cuts {
            let q = o + u * (m.at - o).dot(u) + v * (m.at - o).dot(v);
            if let Some(ends) = outruns.ends.get(&m.corner) {
                // (the plane of a corner's two runs is one: either end says it)
                for e in ends {
                    pay(e.count())?;
                    let far = e.lead().max(1.0);
                    let on = [q, q + u * far, q + v * far];
                    let near = e.planes(m.at, &on);
                    fits.extend(near.map(|(d, own)| (d, (m.corner, own.unwrap_or(m.corner)))));
                }
            } else {
                let (n, ..) = m.frame()?;
                let off = [q, q + u, q + v].map(|p| (p - m.at).dot(n).abs());
                fits.push((off.into_iter().fold(0.0, f64::max), (m.corner, m.corner)));
            }
        }
        let near = fits.iter().min_by(|a, b| a.0.total_cmp(&b.0));
        let &(off, (corner, plane)) = near.ok_or_else(absent)?;
        // told of one plane only: where another fits as well, or none does, nothing is said of it
        let alone = fits.iter().all(|f| f.1.1 == plane || f.0 > zone);
        return Ok((corner, (alone && off <= zone).then_some(plane)));
    }
    let origin = p.frame().origin();
    for m in cuts {
        let (n, ..) = m.frame()?;
        let d = (origin - m.at).dot(n).abs();
        if best.is_none_or(|(b, _)| d < b) {
            best = Some((d, m.corner));
        }
    }
    best.map(|(_, c)| (c, Some(c)))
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

/// The face a cutter box cuts a sheet's run with ([`mitre_face`]): a rectangle of the mitre plane,
/// `out` to the side cut away.
#[derive(Clone, Copy)]
struct CutFace {
    at: Point3,
    x: Vec3,
    y: Vec3,
    out: Vec3,
    size: [f64; 2],
}

impl CutFace {
    fn of((frame, [w, h, _]): &(Frame, [Length; 3])) -> Self {
        Self {
            at: frame.origin(),
            x: frame.x().as_vec(),
            y: frame.y().as_vec(),
            out: frame.z().as_vec(),
            size: [w.mm(), h.mm()],
        }
    }

    fn height(&self, p: Point3) -> f64 {
        (p - self.at).dot(self.out)
    }

    /// Whether `p`, a point of the plane, lies on the rectangle or within `zone` of it.
    fn holds(&self, p: Point3, zone: f64) -> bool {
        let [w, h] = self.size;
        let on = |t: f64, len: f64| (-zone..=len + zone).contains(&t);
        on((p - self.at).dot(self.x), w) && on((p - self.at).dot(self.y), h)
    }

    /// Whether `p`, carried along `piece` from its fraction `first` to `last`, stays within `zone` of
    /// the plane and comes over the rectangle there; for an arc, whether its whole circle may.
    fn runs_along(&self, piece: &Piece, p: Point3, (first, last): (f64, f64), zone: f64) -> bool {
        let [w, h] = self.size;
        let sides = [(self.x, w), (self.y, h)];
        match *piece {
            Piece::Line { .. } => {
                let [a, b] = [first, last].map(|s| carried(piece, p, s));
                if self.height(a).abs() > zone || self.height(b).abs() > zone {
                    return false;
                }
                // the part of the line between the rectangle's sides
                let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
                for (axis, len) in sides {
                    let (from, way) = ((a - self.at).dot(axis), (b - a).dot(axis));
                    if way == 0.0 {
                        if from < -zone || from > len + zone {
                            return false;
                        }
                        continue;
                    }
                    let (s, t) = ((-zone - from) / way, (len + zone - from) / way);
                    lo = lo.max(s.min(t));
                    hi = hi.min(s.max(t));
                }
                lo <= hi
            }
            Piece::Arc { centre, axis, .. } => {
                let (k, v) = (axis.as_vec(), p - centre);
                let up = k * k.dot(v);
                let (middle, out) = (centre + up, v - up);
                let tilt = fmath::hypot(out.dot(self.out), k.cross(out).dot(self.out));
                self.height(middle).abs() + tilt <= zone
                    && sides.iter().all(|&(axis, len)| {
                        let (at, r) = ((middle - self.at).dot(axis), out.length() + zone);
                        at + r >= 0.0 && at - r <= len
                    })
            }
            // a path with one is not cut at its corners ([`cuts`])
            Piece::Helix { .. } => false,
        }
    }
}

/// A point of a run's own walls, clear of its mitres (`cuts`: the faces that cut it at its start and
/// at its end): the chain's first segment's middle placed halfway along the run's given pieces, where
/// that point of the chain has passed the first face by then and not yet reached the second. A chain
/// that reaches farther to a corner's inner side than half the run is long has not there, so then it
/// is the middle of the longest part of one piece that any of the chain's segment middles and ends
/// goes along a wall of on its stretch between the faces.
///
/// A stretch counts only where the point meets neither face inside it: a run that comes back through
/// one is in more parts than two cuts leave of it, and which of them its middle lies on is not known.
/// (Past a half turn an arc meets the plane of a face again on its far side, mostly outside the face,
/// which parts nothing there.) Nor where it goes along a face, in its plane, on the way: what the cut
/// leaves of the walls there is not known. The point taken is off both faces. `None` where no point of
/// the chain has one.
///
/// `pay` is asked for a unit a piece of the run, and one more for each point of the chain followed
/// along it, before that is done.
fn core_point(
    core: &Path,
    chain: &Polycurve,
    (_, px, py): (Point3, Vec3, Vec3),
    cuts: [Option<CutFace>; 2],
    zone: f64,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<Option<Point3>, MakeError> {
    let mut pieces: Vec<Along> = Vec::new();
    for (piece, from, corner) in core.joints() {
        pay(1)?;
        // (a run keeps a corner between two lines uncut: its walls turn on the plane halving it)
        let turn = corner.map(|c| (ends(piece).0, c.from.as_vec() + c.to.as_vec()));
        if let Some(last) = pieces.last_mut() {
            last.to = from;
            last.out_of = turn;
        }
        pieces.push(Along {
            piece: *piece,
            from,
            to: 1.0,
            into: turn,
            out_of: None,
        });
    }
    let at =
        |stops: Vec<Stop>| frames(core, &stops).map_err(|e| MakeError::Defect(Defect::Station(e)));
    let placed =
        |st: &Station, q: Point2| st.at + st.turn.apply(px) * q.x + st.turn.apply(py) * q.y;
    let absent = MakeError::Defect(Defect::Interval);
    let starts = at(pieces.iter().map(|a| Stop::At(a.from)).collect())?;
    let end = at(vec![Stop::At(1.0)])?;
    // nearer along the run than this two meetings are one, found at the end of one piece and at the
    // start of the next
    let same = zone / core.length().max(zone);
    // the stretch that `q` goes from the first face to the second, along the walls it carries: where
    // each piece's begins and ends, by the fractions of the piece, and how much lies before it
    let mut stretch = |q: Point2| -> Result<Option<Stretch>, MakeError> {
        let mut met: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
        let mut walls: Vec<AlongWall> = Vec::new();
        let mut on_face: Vec<(f64, f64)> = Vec::new();
        let mut run = 0.0;
        for (a, st) in pieces.iter().zip(&starts) {
            pay(1)?;
            let p = placed(st, q);
            let (first, last) = a.walls(p);
            if first > last {
                return Ok(None);
            }
            let before = run;
            let along = |s: f64| before + (s - first) * (a.to - a.from);
            for (cut, met) in cuts.iter().zip(&mut met) {
                let Some(cut) = cut else { continue };
                let on = crossings(&a.piece, p, (cut.at, cut.out), (first, last)).into_iter();
                let on = on.filter(|&s| cut.holds(carried(&a.piece, p, s), zone));
                met.extend(on.map(along));
                if cut.runs_along(&a.piece, p, (first, last), zone) {
                    on_face.push((before, along(last)));
                }
            }
            run = along(last);
            walls.push((p, first, last, before));
        }
        let past = |cut: &Option<CutFace>, st: Option<&Station>| {
            let (Some(cut), Some(st)) = (cut, st) else {
                return false;
            };
            cut.height(placed(st, q)) > zone
        };
        let ([entry, exit], [first, last]) = (&cuts, &met);
        let from = if past(entry, starts.first()) {
            first.iter().copied().min_by(f64::total_cmp)
        } else {
            Some(0.0)
        };
        let to = if past(exit, end.first()) {
            last.iter().copied().max_by(f64::total_cmp)
        } else {
            Some(run)
        };
        let whole = from.zip(to).filter(|&(from, to)| {
            let inside = |f: &f64| *f > from + same && *f < to - same;
            let shares = |&(a, b): &(f64, f64)| b.min(to) - a.max(from) > same;
            from < to && !met.iter().flatten().any(inside) && !on_face.iter().any(shares)
        });
        Ok(whole.map(|(from, to)| (from, to, walls)))
    };
    let middles = chain.segments().iter().map(|s| s.point_at(0.5));
    let tips = chain.segments().iter().flat_map(|s| [s.start(), s.end()]);
    let q = middles.clone().next().ok_or(absent)?;
    // the piece the run's middle is on, and where on it
    let k = pieces.partition_point(|a| a.from <= 0.5).saturating_sub(1);
    let half = pieces.get(k).zip(starts.get(k));
    let half = half.map(|(a, st)| (a, placed(st, q), (0.5 - a.from) / (a.to - a.from)));
    let clear = half.filter(|&(a, p, s)| {
        let there = carried(&a.piece, p, s);
        let mut on_cut = cuts.iter().flatten();
        on_cut.all(|m| m.height(there).abs() > zone)
    });
    if let Some((a, p, s)) = clear
        && let Some((from, to, walls)) = stretch(q)?
        && let Some(&(_, first, last, before)) = walls.get(k)
        && (first..=last).contains(&s)
    {
        let at = before + (s - first) * (a.to - a.from);
        if from < at && at < to {
            return Ok(Some(carried(&a.piece, p, s)));
        }
    }
    let mut longest: Option<(f64, Point3)> = None;
    for q in middles.chain(tips) {
        let Some((from, to, walls)) = stretch(q)? else {
            continue;
        };
        for (a, (p, first, last, before)) in pieces.iter().zip(walls) {
            // the part of the stretch on this piece
            let share = a.to - a.from;
            let on = |run: f64| (first + (run - before) / share).clamp(first, last);
            let (s0, s1) = (on(from), on(to));
            let long = (s1 - s0) * share;
            let middle = carried(&a.piece, p, 0.5 * (s0 + s1));
            let mut faces = cuts.iter().flatten();
            let clear = faces.all(|c| c.height(middle).abs() > zone || !c.holds(middle, zone));
            if clear && long > longest.map_or(same, |(most, _)| most) {
                longest = Some((long, middle));
            }
        }
    }
    Ok(longest.map(|(_, p)| p))
}

/// A piece of a run: the fractions of the run it goes from and to, and the plane its walls turn on at
/// a corner at its start and at its end, by a point and the normal on along the run.
struct Along {
    piece: Piece,
    from: f64,
    to: f64,
    into: Option<(Point3, Vec3)>,
    out_of: Option<(Point3, Vec3)>,
}

impl Along {
    /// Where the wall of `p`, a point of the section at the piece's start, begins and ends, by the
    /// fractions of the piece: at a corner on the plane that halves it, short of the line's end on the
    /// inner side and past it on the outer.
    fn walls(&self, p: Point3) -> (f64, f64) {
        let Piece::Line { from, to } = self.piece else {
            return (0.0, 1.0);
        };
        let turn = |plane: Option<(Point3, Vec3)>, end: f64| {
            plane.map_or(end, |(at, n)| -(p - at).dot(n) / (to - from).dot(n))
        };
        (turn(self.into, 0.0), turn(self.out_of, 1.0))
    }
}

/// The wall of a point of the section along one piece of a run: the point at the piece's start, the
/// fractions of the piece the wall begins and ends at, and how much of the point's walls lies before.
type AlongWall = (Point3, f64, f64, f64);

/// Where a point of the section is between a run's two cuts, by how far it has come along its walls,
/// and those walls.
type Stretch = (f64, f64, Vec<AlongWall>);

/// Where a point carried along `piece` from `p` is at the fraction `s` of the piece run.
fn carried(piece: &Piece, p: Point3, s: f64) -> Point3 {
    match *piece {
        Piece::Line { from, to } => p + (to - from) * s,
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } => centre + Rotation::about(axis, angle * s).apply(p - centre),
        // ([`crossings`] finds none on one)
        Piece::Helix { .. } => p,
    }
}

/// Where a point carried along `piece` from `p` meets the plane through `at` square to `normal`, by
/// the fraction of the piece run, in no order, from `first` to `last`.
fn crossings(
    piece: &Piece,
    p: Point3,
    (at, normal): (Point3, Vec3),
    (first, last): (f64, f64),
) -> Vec<f64> {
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
    // (as little as a rounding past an end is on it: the next piece may miss it as narrowly)
    on.retain(|s| (first - 1e-9..=last + 1e-9).contains(s));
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

/// The `sheets` of `parts` without the walls that cut them at the corners `on` holds, each rim such
/// a wall left on two runs on one curve: the first run's, written on the second's walls with each
/// bound certified ([`gap::written_on`]). The two are the same curve, where three walls meet, but
/// each run was cut on its own and has its own fit of it. The rims, every curve asked and each sheet
/// written again are paid for from `asks` before they are read.
// perf: the stitch then joins one curve and searches no gap between two fits (the drawn pipe of
// `mitre_reach` under Prove)
fn one_rim(
    parts: &[Part],
    mut sheets: Vec<Brep>,
    on: &dyn Fn(usize) -> bool,
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Brep>, MakeError> {
    let mm = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    // by corner and by run, the edges its cut left there
    let mut rims: BTreeMap<usize, BTreeMap<usize, Vec<EdgeId>>> = BTreeMap::new();
    for (k, p) in parts.iter().enumerate() {
        for c in p
            .at_corners
            .iter()
            .filter(|c| c.cut.is_some() && on(c.corner))
        {
            let rim = rims.entry(c.corner).or_default().entry(k).or_default();
            for l in p
                .body
                .face(c.face)
                .into_iter()
                .flat_map(scx_brep::Face::loops)
            {
                crossing::charge(asks, l.uses().len() as u64, cx.stop)?;
                rim.extend(l.uses().map(|u| u.edge().id()));
            }
        }
    }
    for rim in rims.into_values() {
        let mut leads: Vec<Curve> = Vec::new();
        for (k, edges) in rim {
            let Some(sheet) = sheets.get_mut(k) else {
                continue;
            };
            let mut found = Vec::new();
            for e in edges {
                crossing::charge(asks, 1, cx.stop)?;
                // (an edge between two faces of the cut went with them)
                let Some(edge) = sheet.edge(e) else { continue };
                let ends = mm(edge.start().accuracy()).max(mm(edge.end().accuracy()));
                let tol = cx.doc.resolution().zone().mm() + mm(edge.accuracy()) + ends;
                match gap::lies_on(sheet, e, tol, &leads, asks.balance(), cx.stop)? {
                    Some(on) => found.push(on),
                    None => {
                        if let EdgeShape::Curve { curve, .. } = edge.shape() {
                            leads.push(curve.clone());
                        }
                    }
                }
            }
            if !found.is_empty() {
                *sheet = gap::written_on(sheet, found, asks.balance(), cx)?;
            }
        }
    }
    Ok(sheets)
}

/// `f`, a step on faces that reports `work`, run on what the balance of `asks` has left and paid
/// from it, made or not: what its report carries and what the scratch holds of work no report does
/// ([`Scratch::unreported`](scx_brep::op::Scratch::unreported)). A balance spent and a stop are
/// told as themselves; any other end is [`Unsupported::CornerSew`].
fn on_balance<T>(
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<T, StitchError>,
    work: impl FnOnce(&T) -> u64,
) -> Result<T, MakeError> {
    let before = cx.scratch.unreported();
    let made = cx.metered(asks.balance(), f);
    let reported = made.as_ref().map_or(0, work);
    let unreported = cx.scratch.unreported().saturating_sub(before);
    asks.balance().record(reported.saturating_add(unreported));
    made.map_err(|e| match e {
        StitchError::Cancelled => MakeError::Stopped(Stopped),
        e if e.kind() == ErrorKind::Exhausted => {
            let limit = asks.balance().limit();
            MakeError::Unsupported(Unsupported::CrossingWork(Exhausted { limit }))
        }
        e => MakeError::Unsupported(Unsupported::CornerSew {
            kind: e.kind(),
            name: e.name(),
        }),
    })
}

/// Where the entities of one kind went in a step, read once: what [`kept`], [`stitched_face`],
/// [`vertex_taken`] and [`vertex_kept_in`] find by reading all of its [`Changes`] for each.
struct Went<I> {
    /// By an entity a kept one absorbed, the first that did.
    absorbed: BTreeMap<I, I>,
    /// By origin, the first new entity made of it, and the first that took such a one in.
    created: BTreeMap<Origin, I>,
    taken: BTreeMap<Origin, I>,
    removed: BTreeSet<I>,
}

impl<I: Tracked> Went<I> {
    /// Each entry is paid for from `asks` before it is read.
    fn of(changes: &EntityChanges<I>, asks: &mut Asks<'_>, stop: &Halt) -> Result<Self, MakeError> {
        let mut out = Self {
            absorbed: BTreeMap::new(),
            created: BTreeMap::new(),
            taken: BTreeMap::new(),
            removed: BTreeSet::new(),
        };
        for (id, origins) in &changes.created {
            for &o in origins {
                crossing::charge(asks, 1, stop)?;
                out.created.entry(o).or_insert(*id);
            }
        }
        for m in &changes.merged {
            for &id in &m.absorbed {
                crossing::charge(asks, 1, stop)?;
                out.absorbed.entry(id).or_insert(m.survivor);
            }
            for &o in &m.taken {
                crossing::charge(asks, 1, stop)?;
                out.taken.entry(o).or_insert(m.survivor);
            }
        }
        for &id in &changes.removed {
            crossing::charge(asks, 1, stop)?;
            out.removed.insert(id);
        }
        Ok(out)
    }

    /// Where `id` of the one body an edit changed went, itself where `live`: as [`kept`].
    fn kept(&self, id: I, live: bool) -> Option<I> {
        if live {
            return Some(id);
        }
        let to = self.absorbed.get(&id);
        to.or_else(|| self.created.get(&id.origin())).copied()
    }

    /// Where `id` of the one body an edit changed went, as [`vertex_kept_in`].
    fn kept_in(&self, id: I) -> Option<I> {
        self.kept(id, false)
            .or_else(|| (!self.removed.contains(&id)).then_some(id))
    }

    /// Where `id` of operand `k` of a stitch went, as [`stitched_face`].
    fn stitched(&self, k: usize, id: I) -> Option<I> {
        let k = Operand::from_raw(u32::try_from(k).ok()?);
        let from = Origin::Operand(k, id.into());
        let to = self.created.get(&from);
        to.or_else(|| self.taken.get(&from)).copied()
    }
}

/// Faces in groups, by the pairs of them found on one surface: a forest, each tree a group.
#[derive(Default)]
struct Groups {
    /// By face, one nearer its tree's root; a root names itself.
    up: BTreeMap<FaceId, FaceId>,
    /// By root, how many faces its tree holds and which pair was its last.
    trees: BTreeMap<FaceId, (usize, usize)>,
    pairs: usize,
}

impl Groups {
    /// The root of `f`'s tree, `f` its own where it has none yet, the way to it halved.
    fn root(&mut self, mut f: FaceId) -> FaceId {
        while let Some(&p) = self.up.get(&f).filter(|&&p| p != f) {
            let q = self.up.get(&p).copied().unwrap_or(p);
            self.up.insert(f, q);
            f = q;
        }
        if self.up.insert(f, f).is_none() {
            self.trees.insert(f, (1, 0));
        }
        f
    }

    /// Makes the groups of `f` and `g` one.
    fn join(&mut self, f: FaceId, g: FaceId) {
        self.pairs += 1;
        let (a, b) = (self.root(f), self.root(g));
        let of = |r: &FaceId| self.trees.get(r).map_or(1, |t| t.0);
        let (m, n) = (of(&a), of(&b));
        let (root, under) = if m >= n { (a, b) } else { (b, a) };
        let mut faces = m;
        if root != under {
            faces += n;
            self.up.insert(under, root);
            self.trees.remove(&under);
        }
        self.trees.insert(root, (faces, self.pairs));
    }

    /// The last pair that fell in `f`'s group. A tree joins one no greater to it, so its root is no
    /// more steps away than its size has halvings.
    fn last(&self, mut f: FaceId) -> usize {
        while let Some(&p) = self.up.get(&f).filter(|&&p| p != f) {
            f = p;
        }
        self.trees.get(&f).map_or(0, |t| t.1)
    }

    /// Each group's faces in order, the groups by the last pair that fell in each.
    fn listed(&self, asks: &mut Asks<'_>, stop: &Halt) -> Result<Vec<Vec<FaceId>>, MakeError> {
        self.listed_from(self.up.keys().copied(), asks, stop)
    }

    /// [`Groups::listed`] of `faces`, each paid for before it is taken.
    fn listed_from(
        &self,
        faces: impl ExactSizeIterator<Item = FaceId>,
        asks: &mut Asks<'_>,
        stop: &Halt,
    ) -> Result<Vec<Vec<FaceId>>, MakeError> {
        let mut by: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
        paid_each(faces, asks, stop, |f, _| {
            by.entry(self.last(f)).or_default().push(f);
            Ok(())
        })?;
        Ok(by.into_values().collect())
    }
}

/// Runs `f` on each of `items`, a unit paid from `asks` and `stop` read before each is taken.
fn paid_each<T>(
    mut items: impl ExactSizeIterator<Item = T>,
    asks: &mut Asks<'_>,
    stop: &Halt,
    mut f: impl FnMut(T, &mut Asks<'_>) -> Result<(), MakeError>,
) -> Result<(), MakeError> {
    for _ in 0..items.len() {
        crossing::charge(asks, 1, stop)?;
        if let Some(item) = items.next() {
            f(item, asks)?;
        }
    }
    Ok(())
}

/// The faces either side of a seam of `seams` that lie on one surface, by what they make together:
/// a profile's own split of a side lies beside no other. Each seam and its fins are paid for before
/// they are read, and a net by each 64 of its points as the two are compared.
fn on_one_surface(
    body: &Brep,
    seams: impl ExactSizeIterator<Item = EdgeId>,
    res: Resolution,
    asks: &mut Asks<'_>,
    stop: &Halt,
) -> Result<Vec<Vec<FaceId>>, MakeError> {
    let mut groups = Groups::default();
    crossing::charge(asks, body.faces().len() as u64, stop)?;
    let Some(over) = body.bounding_box() else {
        return Ok(Vec::new());
    };
    paid_each(seams, asks, stop, |e, asks| {
        let Some(e) = body.edge(e) else { return Ok(()) };
        crossing::charge(asks, e.fins().len() as u64, stop)?;
        let mut fins = e.fins().filter_map(|f| body.face(f.face));
        if let (Some(f), Some(g), None) = (fins.next(), fins.next(), fins.next())
            && f.id() != g.id()
        {
            if let Surface::Nurbs(net) = f.surface() {
                crossing::charge(asks, (net.points().points().len() / 64) as u64, stop)?;
            }
            if same_surface(f.surface(), g.surface(), &over, res) {
                groups.join(f.id(), g.id());
            }
        }
        Ok(())
    })?;
    groups.listed(asks, stop)
}

/// The cut runs of a sweep joined into one solid where one wall cut both ([`Located`]): each run
/// without that wall, stitched to the next along the rims it left, and the faces that go on
/// across them (the caps, a lead's wall and the line's it runs on along) made one again.
fn joined_on_locus(
    parts: Vec<Part>,
    on: &dyn Fn(usize) -> bool,
    bury: &dyn Fn(usize, usize, usize) -> bool,
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
) -> Result<Part, MakeError> {
    for p in &parts {
        let size = p.body.faces().len() + p.at_corners.len();
        crossing::charge(asks, size as u64, cx.stop)?;
    }
    let sheets = parts
        .iter()
        .map(|p| {
            let gone: Vec<FaceId> = p
                .at_corners
                .iter()
                .filter(|c| c.cut.is_some() && on(c.corner))
                .map(|c| c.face)
                .collect();
            p.body
                .without_faces(&gone, cx.doc)
                .map_err(|un| MakeError::Defect(Defect::Finish(un.cause)))
        })
        .collect::<Result<Vec<Brep>, MakeError>>()?;
    let sheets = one_rim(&parts, sheets, on, asks, cx)?;
    let done = on_balance(
        asks,
        cx,
        |cx| stitch(&sheets.iter().collect::<Vec<_>>(), Want::Solid, cx),
        |s| s.done.report.work,
    )?;
    let (mut body, changes) = (done.done.body, done.done.changes);
    let mut out = Part {
        body: body.clone(),
        walls: Vec::new(),
        start: Vec::new(),
        end: Vec::new(),
        loose: Vec::new(),
        at_corners: Vec::new(),
        warnings: Vec::new(),
    };
    let went = Went::of(&changes.faces, asks, cx.stop)?;
    let vertices = Went::of(&changes.vertices, asks, cx.stop)?;
    for (k, p) in parts.into_iter().enumerate() {
        let map = |f: FaceId| {
            if k == 0 {
                went.kept(f, body.face(f).is_some())
            } else {
                went.stitched(k, f)
            }
        };
        let all = |f: FaceId| map(f).into_iter().collect::<Vec<_>>();
        let rest = [
            p.start.len(),
            p.end.len(),
            p.at_corners.len(),
            p.warnings.len(),
        ];
        let mut pay = |n: usize| crossing::charge(asks, n as u64, cx.stop);
        let walls = through(p.walls, &all, bury, &mut pay)?;
        out.walls.extend(walls);
        crossing::charge(asks, rest.iter().sum::<usize>() as u64, cx.stop)?;
        out.start.extend(p.start.into_iter().filter_map(map));
        out.end.extend(p.end.into_iter().filter_map(map));
        let left = p
            .at_corners
            .into_iter()
            .filter(|c| !(c.cut.is_some() && on(c.corner)))
            .collect();
        out.at_corners.extend(descended(left, &all));
        out.warnings.extend(warned(
            p.warnings,
            &all,
            &|v| {
                // (as `vertex_taken`)
                let first = || (k == 0).then(|| vertices.absorbed.get(&v).copied());
                let own = || (k == 0 && body.vertex(v).is_some()).then_some(v);
                (vertices.stitched(k, v))
                    .or_else(|| first().flatten())
                    .or_else(own)
            },
            solid_of(&body),
        ));
    }
    // that the rims of one wall are one is how the runs were made, no finding of the stitch's
    let said = done.done.report.warnings.into_iter();
    out.warnings
        .extend(said.filter(|w| w.kind != WarningKind::Coincident));
    let seams = done.report.joined.iter().map(|j| j.edge);
    for faces in on_one_surface(&body, seams, cx.doc.resolution(), asks, cx.stop)? {
        let made = on_balance(
            asks,
            cx,
            |cx| merge_faces(&body, &faces, cx),
            |m| m.done.report.work,
        )?;
        let ch = &made.done.changes;
        let vertices = Went::of(&ch.vertices, asks, cx.stop)?;
        let mut pay = |n: usize| crossing::charge(asks, n as u64, cx.stop);
        let every = ch.faces.kept_index(&mut pay)?;
        let all = |f: FaceId| every.of(f).collect::<Vec<_>>();
        out.walls = through(out.walls, &all, &|_, _, _| false, &mut pay)?;
        let rest = [
            out.start.len(),
            out.end.len(),
            out.at_corners.len(),
            out.warnings.len(),
        ];
        crossing::charge(asks, rest.iter().sum::<usize>() as u64, cx.stop)?;
        for cap in [&mut out.start, &mut out.end] {
            let mut seen = BTreeSet::new();
            let now = cap.iter().flat_map(|&f| every.of(f));
            *cap = now.filter(|&f| seen.insert(f)).collect();
        }
        out.at_corners = descended(out.at_corners, &all);
        out.warnings = warned(
            out.warnings,
            &all,
            &|v| (vertices.kept_in(v)).filter(|&w| made.done.body.vertex(w).is_some()),
            solid_of(&made.done.body),
        );
        out.warnings
            .extend(made.done.report.warnings.iter().copied());
        body = made.done.body;
    }
    out.body = body;
    Ok(out)
}

/// The cut runs of an open sweep stitched into one sheet. Their cut edges meet on their
/// mitre planes (decided up front by [`meets`]); an edge the stitch leaves open there is a
/// defect, never a slit left in the sheet.
fn sewn(parts: Vec<Part>, asks: &mut Asks<'_>, cx: &mut Cx<'_>) -> Result<Part, MakeError> {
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
        let every = |f: FaceId| map(f).into_iter().collect::<Vec<_>>();
        let mut pay = |n: usize| crossing::charge(asks, n as u64, cx.stop);
        walls.extend(through(p.walls, &every, &|_, _, _| false, &mut pay)?);
        at_corners.extend(descended(p.at_corners, &every));
        warnings.extend(warned(
            p.warnings,
            &every,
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

/// `a` and `b` united, their walls and caps carried. A wall of a piece `bury` holds that the
/// union leaves no face of is [`Wall::Buried`] ([`united`]: round a closed path whose sides
/// meet, PF3072, and a line whose mitres meet and its neighbours, PF3073); of any other piece it is
/// [`Unsupported::CornerWallLost`], as a cut that takes a wall whole is: no other route
/// buries a wall by design, so a wall lost there is the sign of a part lost.
///
/// # Errors
///
/// [`Unsupported::CornerWallLost`] as above; the union's own; [`Unsupported::CrossingWork`] where
/// `asks`, which pays for reading where the faces went, is spent.
pub(super) fn unite(
    a: Part,
    b: Part,
    bury: &dyn Fn(usize, usize, usize) -> bool,
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
) -> Result<Part, MakeError> {
    // the faces the two hold of one mitre's cut: one plane made both, whatever their coordinates say
    let cut = |p: &Part| {
        let mut by_plane: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
        for c in &p.at_corners {
            let face = p.body.face(c.face);
            if let Some(plane) = c.cut
                && face.is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
            {
                by_plane.entry(plane).or_default().push(c.face);
            }
        }
        by_plane
    };
    let (of_a, of_b) = (cut(&a), cut(&b));
    let mut facts = Vec::new();
    for (plane, faces) in &of_a {
        for &g in of_b.get(plane).into_iter().flatten() {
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
    let every = Every::of(&changes.faces, asks, cx.stop)?;
    let left = |f: FaceId| every.left(f);
    let right = |g: FaceId| every.right(g);
    let rest = [&a, &b].map(|p| {
        let loose = p.loose.iter().flat_map(|(_, w)| w).map(Vec::len);
        loose.sum::<usize>() + p.start.len() + p.end.len() + p.at_corners.len() + p.warnings.len()
    });
    crossing::charge(asks, rest.iter().sum::<usize>() as u64, cx.stop)?;
    let mut pay = |n: usize| crossing::charge(asks, n as u64, cx.stop);
    let mut walls = through(a.walls, &left, bury, &mut pay)?;
    walls.extend(through(b.walls, &right, bury, &mut pay)?);
    let mut loose = loosely(a.loose, &left);
    loose.extend(loosely(b.loose, &right));
    let mut at_corners = descended(a.at_corners, &left);
    at_corners.extend(descended(b.at_corners, &right));
    let solid = solid_of(body);
    let mut warnings = warned(
        a.warnings,
        &left,
        &|v| vertex_taken(body, changes, 0, v),
        solid,
    );
    warnings.extend(warned(
        b.warnings,
        &right,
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
        start: every.capped(&a.start, &b.start),
        end: every.capped(&a.end, &b.end),
        body: done.body,
    })
}

#[cfg(test)]
mod tests {
    //! Where a union puts its left operand's faces ([`kept_all`], [`Every`]).

    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_boolean::boolean_with;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::Budget;

    /// A stop as a section of many pieces is read is the answer of what was to be read.
    #[test]
    fn a_stop_while_the_outline_is_read_is_no_answer() {
        let n = 2 * flat_loss::POLL;
        let at = |i: usize| {
            let turn = 2.0 * core::f64::consts::PI * (i % n) as f64 / n as f64;
            let (sin, cos) = fmath::sin_cos(turn);
            Point2::new(cos, sin)
        };
        let outer: Vec<Segment> = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
        let m = Mitre {
            at: Point3::ORIGIN,
            from: UnitVec3::X,
            to: UnitVec3::Y,
            corner: 0,
        };
        let stop = Halt::new();
        let sec = Section {
            outer: &outer,
            origin: Point3::ORIGIN,
            x: Vec3::Y,
            y: Vec3::Z,
            zone: 1e-5,
            stop: &stop,
        };
        assert!((sec.reach(Point3::ORIGIN, Vec3::Y) - 1.0).abs() < 1e-5);
        assert!(sec.lead(&m, true).is_ok() && sec.cutter(&m, true, Vec3::X, 1.0, None).is_ok());
        stop.set();
        for e in [
            sec.lead(&m, true).err(),
            sec.cutter(&m, true, Vec3::X, 1.0, None).err(),
        ] {
            assert!(matches!(e, Some(MakeError::Stopped(_))), "{e:?}");
        }
    }

    /// What [`located`] finds and pays for a disc of radius 1, `off` to the left of the path and drawn
    /// in `edges` lines, on `reps` times a line, a right angle, an arc and a turn back: with
    /// `limit` to pay from, `read` the stop its outline is read under and `stop` the one its
    /// payments ask.
    fn asked(
        (reps, edges): (usize, usize),
        off: f64,
        limit: u64,
        [read, stop]: [&Halt; 2],
    ) -> (Result<usize, MakeError>, u64) {
        let res = Resolution::DEFAULT;
        let (mut p, mut pieces) = (Point3::ORIGIN, Vec::new());
        for _ in 0..reps {
            let corner = p + Vec3::X * 20.0;
            pieces.push(Piece::Line {
                from: p,
                to: corner,
            });
            let centre = corner - Vec3::X * 30.0;
            pieces.push(Piece::Arc {
                centre,
                axis: UnitVec3::Z,
                start: corner,
                angle: 0.3,
            });
            let (sin, cos) = fmath::sin_cos(0.3);
            p = centre + Vec3::new(cos, sin, 0.0) * 30.0;
        }
        let path = Path::new(&pieces, res).unwrap();
        let pieces: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
        let at = |i: usize| {
            let turn = 2.0 * core::f64::consts::PI * (i % edges) as f64 / edges as f64;
            let (sin, cos) = fmath::sin_cos(turn);
            Point2::new(off + cos, sin)
        };
        let outer: Vec<Segment> = (0..edges)
            .map(|i| Segment::line(at(i), at(i + 1)))
            .collect();
        let sections: Vec<Section<'_>> = pieces
            .iter()
            .map(|(p, _)| {
                let (origin, _) = ends(p);
                let way = p.tangents().unwrap().0.as_vec();
                Section {
                    outer: &outer,
                    origin,
                    x: Vec3::Z.cross(way),
                    y: Vec3::Z,
                    zone: res.zone().mm(),
                    stop: read,
                }
            })
            .collect();
        let all = cuts(&path, res, &[], true).unwrap();
        let mut budget = Budget::new(limit);
        let mut asks = Asks::new(&mut budget);
        let found = located(&pieces, &all, &sections, res, &mut asks, stop);
        (found.map(|(found, _)| found.len()), budget.used())
    }

    /// The search for the corners cut on their locus is paid for before each reading of the outline,
    /// and grows as corners times edges do, whether a corner turns out to have a locus or not; a stop
    /// as the outline is read ends it, also where what was read says the corner has none.
    #[test]
    fn the_search_for_a_locus_is_paid_for_and_ends_on_a_stop() {
        let go = Halt::new();
        let set = Halt::new();
        set.set();
        let n = 2 * flat_loss::POLL;
        // on the path, and all to its outside at the first corner of each pair and to its inside at
        // the second
        for (off, on) in [(0.0, 1), (-5.0, 0)] {
            let (found, one) = asked((1, n), off, u64::MAX, [&go; 2]);
            assert_eq!(found.unwrap(), on, "{off}");
            assert!(one >= n as u64, "{off}: {one}");
            let (_, wide) = asked((1, 2 * n), off, u64::MAX, [&go; 2]);
            assert!(wide <= 2 * one, "{off}: {one}, {wide}");
            let (_, long) = asked((2, n), off, u64::MAX, [&go; 2]);
            let (_, longer) = asked((4, n), off, u64::MAX, [&go; 2]);
            assert!(longer <= 3 * long, "{off}: {long}, {longer}");
            for limit in [0, 8, n as u64, one - 1] {
                let (got, _) = asked((1, n), off, limit, [&go; 2]);
                let short = matches!(
                    got,
                    Err(MakeError::Unsupported(Unsupported::CrossingWork(_)))
                );
                assert!(short, "{off}, {limit}: {got:?}");
            }
            assert!(asked((1, n), off, one, [&go; 2]).0.is_ok(), "{off}");
            for stops in [[&set, &go], [&go, &set]] {
                let (got, _) = asked((1, n), off, u64::MAX, stops);
                assert!(matches!(got, Err(MakeError::Stopped(_))), "{off}: {got:?}");
            }
        }
    }

    /// An edge is looked for on each curve in turn, five feet at most a curve, each paid for before it
    /// is found or missed: `n` edges that lie on none of what came before them cost `n (n - 1) / 2`
    /// feet, a curve that leaves the edge near its end all five, and one unit short is no answer.
    #[test]
    fn an_edge_s_search_among_curves_is_paid_for_by_the_foot() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let made = boxed([0.0; 3], [10.0, 4.0, 4.0], cx);
        let body = &made.body;
        let stop = Halt::new();
        let e = body.edges().next().unwrap();
        let (a, b) = (e.start().point(), e.end().point());
        let away = |k: usize| {
            let by = Vec3::new(1.0, 1.0, 1.0) * (k + 1) as f64;
            Curve::Line(scx_curve::Line::new(a + by, b - a).unwrap())
        };
        let look = |curves: &[Curve], limit: u64, stop: &Halt| {
            let mut budget = Budget::new(limit);
            let on = gap::lies_on(body, e.id(), 1e-5, curves, &mut budget, stop);
            (on.map(|on| on.is_some()), budget.used())
        };
        let search = |n: usize, limit: u64| {
            let (mut leads, mut left) = (Vec::new(), limit);
            for k in 0..n {
                let (on, used) = look(&leads, left, &stop);
                assert!(!on?);
                left -= used;
                leads.push(away(k));
            }
            Ok::<u64, MakeError>(limit - left)
        };
        assert_eq!(search(8, 1000).unwrap(), 28);
        assert_eq!(search(16, 1000).unwrap(), 120);
        assert_eq!(search(8, 28).unwrap(), 28);
        for short in [0, 27] {
            let got = search(8, short);
            let none = matches!(
                got,
                Err(MakeError::Unsupported(Unsupported::CrossingWork(_)))
            );
            assert!(none, "{short}: {got:?}");
        }
        // found after a miss
        let own = Curve::Line(scx_curve::Line::new(a, b - a).unwrap());
        assert!(look(&[away(0), own], 1000, &stop).0.unwrap());
        // one that runs with it for three quarters and then turns aside is missed at the last foot:
        // five units as a polyline, whose feet are in closed form, more where each is searched for
        let [turn, off] = [a + (b - a) * 0.75, b + Vec3::new(1.0, 1.0, 1.0)];
        let aside = |degree: usize, knots: Vec<f64>, points: &[Point3]| {
            let knots = scx_nurbs::KnotVector::new(degree, knots).unwrap();
            let points = points.iter().map(|p| [p.x, p.y, p.z]).collect();
            let curve = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            [Curve::Nurbs(std::sync::Arc::new(curve))]
        };
        let polyline = aside(1, vec![0.0, 0.0, 0.75, 1.0, 1.0], &[a, turn, off]);
        let middles = [a + (turn - a) * 0.5, turn + (off - turn) * 0.5];
        let bent = aside(
            2,
            vec![0.0, 0.0, 0.0, 0.75, 0.75, 1.0, 1.0, 1.0],
            &[a, middles[0], turn, middles[1], off],
        );
        for (curve, searched) in [(polyline, false), (bent, true)] {
            let (on, late) = look(&curve, u64::MAX, &stop);
            assert!(!on.unwrap());
            assert!(if searched { late > 5 } else { late == 5 }, "{late}");
            let short = look(&curve, late - 1, &stop).0;
            assert!(short.is_err(), "{short:?}");
        }
        stop.set();
        let halted = look(&[away(0)], 1000, &stop);
        assert!(matches!(halted.0, Err(MakeError::Stopped(_))));
        assert_eq!(halted.1, 0);
    }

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
                stop: &Halt::new(),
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
            stop: &Halt::new(),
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

    /// Two blocks 10 x 4 x 4 end to end along x as the two runs of a sweep, each with its end at
    /// x = 10 as the wall that cut it.
    fn end_to_end(cx: &mut Cx<'_>) -> Vec<Part> {
        let run = |x: f64, cx: &mut Cx<'_>| {
            let body = boxed([x, 0.0, 0.0], [10.0, 4.0, 4.0], cx).body;
            let cut = |f: &scx_brep::Face<'_>| {
                let mut uses = f.loops().flat_map(scx_brep::Loop::uses);
                uses.all(|u| (u.edge().start().point().x - 10.0).abs() < 1e-9)
            };
            let face = body.faces().find(cut).unwrap().id();
            let others = body.faces().map(scx_brep::Face::id).filter(|&f| f != face);
            let walls = others.map(Wall::Face).collect();
            Part {
                walls: vec![(0, vec![walls])],
                start: Vec::new(),
                end: Vec::new(),
                loose: Vec::new(),
                at_corners: vec![AtCorner {
                    corner: 0,
                    lead: None,
                    cut: Some(0),
                    face,
                }],
                warnings: Vec::new(),
                body,
            }
        };
        vec![run(0.0, cx), run(10.0, cx)]
    }

    /// The joining of two cut runs is paid for from the sweep's balance to its end: one block of
    /// the two, its sides made one, at just what it takes. At any less the sweep's own balance is
    /// what ran out, not a stitch refused, and a stop is a stop.
    #[test]
    fn the_joining_of_two_runs_is_paid_from_one_balance() {
        let doc = Document::default();
        let look = |limit: u64, stop: &Halt| {
            let mut plain = PlainCx::new();
            let parts = end_to_end(&mut plain.cx(&doc));
            let cx = &mut plain.cx_stopping(&doc, stop);
            let mut budget = Budget::new(limit);
            let mut asks = Asks::new(&mut budget);
            let made = joined_on_locus(parts, &|_| true, &|_, _, _| false, &mut asks, cx);
            (made, budget.used())
        };
        let stop = Halt::new();
        let (made, whole) = look(u64::MAX, &stop);
        let made = made.unwrap();
        assert_eq!(made.body.faces().count(), 6);
        assert_eq!(made.walls.len(), 2);
        let (again, used) = look(whole, &stop);
        assert_eq!((again.unwrap().body.faces().count(), used), (6, whole));
        for limit in [
            0,
            1,
            whole / 8,
            whole / 4,
            whole / 2,
            whole - whole / 8,
            whole - 1,
        ] {
            let (short, used) = look(limit, &stop);
            let Err(MakeError::Unsupported(Unsupported::CrossingWork(e))) = short else {
                panic!("{limit} of {whole}: {:?}", short.map(|p| p.walls));
            };
            assert_eq!(e.limit, limit);
            assert!(used > limit, "{used} of {limit}");
        }
        stop.set();
        let (halted, used) = look(u64::MAX, &stop);
        assert!(matches!(halted, Err(MakeError::Stopped(_))));
        assert_eq!(used, 0);
    }

    /// A merge of faces that fails is paid for as one that is made: one unit short, and stopped
    /// after its first reads, the sweep's balance and the scratch both hold what it spent.
    #[test]
    fn a_merge_that_fails_is_paid_for() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let sheets: Vec<Brep> = end_to_end(cx)
            .iter()
            .map(|p| p.body.without_faces(&[p.at_corners[0].face], &doc).unwrap())
            .collect();
        let both = stitch(&sheets.iter().collect::<Vec<_>>(), Want::Solid, cx).unwrap();
        let body = both.done.body;
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let look = |limit: u64, stop: &Halt| {
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx_stopping(&doc, stop);
            let mut budget = Budget::new(limit);
            let mut asks = Asks::new(&mut budget);
            let made = on_balance(
                &mut asks,
                cx,
                |cx| merge_faces(&body, &faces, cx),
                |m| m.done.report.work,
            );
            let made = made.map(|m| (m.done.report.work, m.done.body.faces().count()));
            (made, cx.scratch.unreported(), budget.used())
        };
        let stop = Halt::new();
        let (made, unreported, used) = look(u64::MAX, &stop);
        let (work, faces_left) = made.unwrap();
        assert_eq!((faces_left, unreported, used), (6, 0, work));
        let (short, unreported, used) = look(work - 1, &stop);
        let none = matches!(
            short,
            Err(MakeError::Unsupported(Unsupported::CrossingWork(_)))
        );
        assert!(none, "{short:?}");
        assert!(used >= work && unreported == used, "{unreported} {used}");
        stop.set();
        let (halted, unreported, used) = look(u64::MAX, &stop);
        assert!(matches!(halted, Err(MakeError::Stopped(_))));
        // (it reads every edge before it first looks)
        assert!(used > body.edges().count() as u64);
        assert_eq!(unreported, used);
    }

    /// The rim of the second run is looked for on the first's as it is stored, a line of `n` spans:
    /// every foot pays for each 64 of them past the first, the ones that miss too. A balance that
    /// ends within one foot ends the search there.
    #[test]
    fn a_rim_of_many_spans_is_paid_for_by_its_spans() {
        let doc = Document::default();
        let look = |n: u32, limit: u64| {
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&doc);
            let mut parts = end_to_end(cx);
            let first = &parts[0];
            let cut = first.at_corners[0].face;
            let rim = first.body.face(cut).unwrap().loops();
            let rim: Vec<EdgeId> = rim
                .flat_map(scx_brep::Loop::uses)
                .map(|u| u.edge().id())
                .collect();
            let mut draft = first.body.edit();
            let mut faces = BTreeSet::new();
            for &e in &rim {
                let edge = first.body.edge(e).unwrap();
                faces.extend(edge.fins().map(|f| f.face));
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    panic!("a block's edge has a curve");
                };
                let (lo, hi) = (interval.min(), interval.max());
                let at = |k: u32| match k {
                    0 => lo,
                    k if k == n => hi,
                    k => lo + (hi - lo) * f64::from(k) / f64::from(n),
                };
                let ends = [vec![lo], (0..=n).map(at).collect(), vec![hi]];
                let points = (0..=n).map(|k| curve.point(at(k)));
                let points = points.map(|p| [p.x, p.y, p.z]).collect();
                let knots = scx_nurbs::KnotVector::new(1, ends.concat()).unwrap();
                let line = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
                let shape = EdgeShape::Curve {
                    curve: Curve::Nurbs(std::sync::Arc::new(line)),
                    interval: *interval,
                };
                draft.edge_mut(e).unwrap().shape = shape;
            }
            for f in faces {
                draft.write_pcurves(f, &doc).unwrap();
            }
            parts[0].body = draft.finish(&doc).unwrap().0;
            let sheets = parts.iter().map(|p| {
                let gone = [p.at_corners[0].face];
                p.body.without_faces(&gone, &doc).unwrap()
            });
            let sheets: Vec<Brep> = sheets.collect();
            let mut budget = Budget::new(limit);
            let mut asks = Asks::new(&mut budget);
            let made = one_rim(&parts, sheets, &|_| true, &mut asks, cx);
            // the second run's edges that are written on the first's
            let on = made.map(|sheets| {
                let shared = |e: &scx_brep::Edge<'_>| match e.shape() {
                    EdgeShape::Curve { curve, .. } => matches!(curve, Curve::Nurbs(_)),
                    EdgeShape::Collapsed => false,
                };
                sheets[1].edges().filter(shared).count()
            });
            (on, budget.used())
        };
        let (few, base) = look(2, u64::MAX);
        assert_eq!(few.unwrap(), 4);
        let [one, two] = [65 * 64, 129 * 64].map(|n| look(n, u64::MAX));
        assert_eq!((one.0.unwrap(), two.0.unwrap()), (4, 4));
        // 64 and 128 blocks past the first, over all the feet looked for: 20 at the least
        let feet = (two.1 - one.1) / 64;
        assert!(feet >= 20, "{feet}");
        assert_eq!((two.1 - one.1) % 64, 0);
        assert!(one.1 >= base + 64 * feet, "{base} {} {feet}", one.1);
        let (short, used) = look(129 * 64, base + 100);
        let none = matches!(
            short,
            Err(MakeError::Unsupported(Unsupported::CrossingWork(_)))
        );
        assert!(none, "{short:?}");
        assert_eq!(used, base + 101);
    }

    /// Where a stitch's entities went is read once: every one is found as by a search of all, the
    /// last and one it never held too, at a unit an entry.
    #[test]
    fn where_faces_went_is_read_once() {
        let of = |k: u32, f: u32| {
            Origin::Operand(Operand::from_raw(k), Entity::Face(FaceId::from_raw(f)))
        };
        let read = |n: u32, limit: u64, stop: &Halt| {
            let mut changes = Changes::default();
            for k in 0..n {
                let from = scx_brep::Origins::new(vec![of(1, k), of(2, k)]);
                let made = (FaceId::from_raw(n + k), from);
                changes.faces.created.push(made);
            }
            let mut budget = Budget::new(limit);
            let went = Went::of(&changes.faces, &mut Asks::new(&mut budget), stop);
            let went = went.map(|w| {
                (0..=n).all(|f| {
                    let f = FaceId::from_raw(f);
                    [1, 2, 3]
                        .iter()
                        .all(|&k| w.stitched(k, f) == stitched_face(&changes, k, f))
                })
            });
            (went, budget.used())
        };
        let stop = Halt::new();
        for n in [500, 1000] {
            let (same, used) = read(n, 2 * u64::from(n), &stop);
            assert!(same.unwrap());
            assert_eq!(used, 2 * u64::from(n));
            assert!(read(n, used - 1, &stop).0.is_err());
        }
        stop.set();
        assert!(matches!(
            read(500, 9, &stop),
            (Err(MakeError::Stopped(_)), 0)
        ));
    }

    /// Faces grouped by pairs: 1,024 groups that have nothing in common cost a unit a face, and any
    /// pairs give the groups, in the order, that joining every group a pair touches does.
    #[test]
    fn groups_that_have_nothing_in_common_are_not_compared() {
        let id = FaceId::from_raw;
        let list = |pairs: &[(u32, u32)], limit: u64, stop: &Halt| {
            let mut groups = Groups::default();
            for &(f, g) in pairs {
                groups.join(id(f), id(g));
            }
            let mut budget = Budget::new(limit);
            let listed = groups.listed(&mut Asks::new(&mut budget), stop);
            (listed, budget.used())
        };
        let stop = Halt::new();
        let apart: Vec<(u32, u32)> = (0..1024).map(|k| (2 * k, 2 * k + 1)).collect();
        let (listed, used) = list(&apart, 2048, &stop);
        assert_eq!((listed.unwrap().len(), used), (1024, 2048));
        assert!(list(&apart, 2047, &stop).0.is_err());
        // pairs drawn over 200 faces, few enough to leave some apart
        let mut x = 7_u32;
        let mut draw = || {
            x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (x >> 16) % 200
        };
        let drawn: Vec<(u32, u32)> = (0..90).map(|_| (draw(), draw())).collect();
        let drawn: Vec<(u32, u32)> = drawn.into_iter().filter(|(f, g)| f != g).collect();
        let mut plain: Vec<BTreeSet<FaceId>> = Vec::new();
        for &(f, g) in &drawn {
            let mut one = BTreeSet::from([id(f), id(g)]);
            plain.retain(|h| {
                let apart = h.is_disjoint(&one);
                if !apart {
                    one.extend(h);
                }
                apart
            });
            plain.push(one);
        }
        let plain: Vec<Vec<FaceId>> = plain.into_iter().map(|g| g.into_iter().collect()).collect();
        assert!(plain.len() > 10 && plain.iter().any(|g| g.len() > 3));
        assert_eq!(list(&drawn, u64::MAX, &stop).0.unwrap(), plain);
        stop.set();
        assert!(matches!(
            list(&apart, 2048, &stop),
            (Err(MakeError::Stopped(_)), 0)
        ));
    }

    /// No face of the groups, and no seam, is taken before it is paid for: a stop takes none, and
    /// what is left for 10 takes 10.
    #[test]
    fn no_face_and_no_seam_is_taken_before_it_is_paid_for() {
        let mut groups = Groups::default();
        for k in 0..1024 {
            groups.join(FaceId::from_raw(2 * k), FaceId::from_raw(2 * k + 1));
        }
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let body = boxed([0.0; 3], [10.0, 4.0, 4.0], &mut plain.cx(&doc)).body;
        let own: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
        // (an edge the body doesn't hold has no fins to pay for)
        let gone = EdgeId::from_raw(u32::MAX - 1);
        assert!(body.edge(gone).is_none());
        let seams = vec![gone; 4096];
        let taken = |limit: u64, stop: &Halt| {
            let (mut faces, mut edges) = (0, 0);
            let mut budget = Budget::new(limit);
            let keys = groups.up.keys().copied().inspect(|_| faces += 1);
            let listed = groups.listed_from(keys, &mut Asks::new(&mut budget), stop);
            assert!(listed.is_err());
            // the body's own faces are paid for before the first seam
            let mut budget = Budget::new(limit + body.faces().len() as u64);
            let each = seams.iter().copied().inspect(|_| edges += 1);
            let res = doc.resolution();
            let found = on_one_surface(&body, each, res, &mut Asks::new(&mut budget), stop);
            assert!(found.is_err());
            (faces, edges)
        };
        let stop = Halt::new();
        assert_eq!(taken(0, &stop), (0, 0));
        assert_eq!(taken(10, &stop), (10, 10));
        stop.set();
        assert_eq!(taken(u64::MAX / 2, &stop), (0, 0));
        // a block's sides lie on six surfaces
        let mut budget = Budget::new(1000);
        let mut asks = Asks::new(&mut budget);
        let found = on_one_surface(
            &body,
            own.into_iter(),
            doc.resolution(),
            &mut asks,
            &Halt::new(),
        );
        assert!(found.unwrap().is_empty());
    }

    /// Carrying walls through a step reads none that is not paid for: with a unit left one wall of
    /// one face passes and no second is read, and of a wall in 4,096 pieces no piece is.
    #[test]
    fn no_wall_is_read_before_it_is_paid_for() {
        let id = FaceId::from_raw;
        let faces = |n: u32| vec![(0, vec![(0..n).map(|k| Wall::Face(id(k))).collect()])];
        let pieces = || vec![(0, vec![vec![Wall::Pieces((0..4096).map(id).collect())]])];
        let read = |walls: Vec<PieceWalls>, limit: u64, bury: bool, stop: &Halt| {
            let read = std::sync::atomic::AtomicU32::new(0);
            let one = || read.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let mut budget = Budget::new(limit);
            let mut asks = Asks::new(&mut budget);
            let carried = through(
                walls,
                &|f| {
                    one();
                    vec![f]
                },
                &|_, _, _| bury,
                &mut |n| crossing::charge(&mut asks, n as u64, stop),
            );
            (carried, read.into_inner())
        };
        let stop = Halt::new();
        for bury in [false, true] {
            let (one, n) = read(faces(1), 1, bury, &stop);
            assert_eq!((one.unwrap(), n), (faces(1), 1));
            let (short, n) = read(faces(4096), 1, bury, &stop);
            assert!(short.is_err());
            assert_eq!(n, 1);
            let (short, n) = read(pieces(), 4095, bury, &stop);
            assert!(short.is_err());
            assert_eq!(n, 0);
            let (all, n) = read(pieces(), 4096, bury, &stop);
            assert_eq!((all.unwrap(), n), (pieces(), 4096));
        }
        let none = vec![(0, vec![vec![Wall::OnAxis, Wall::Buried]])];
        assert_eq!(read(none.clone(), 2, false, &stop).0.unwrap(), none);
        assert!(read(none, 1, false, &stop).0.is_err());
        stop.set();
        let (halted, n) = read(faces(4096), 9999, false, &stop);
        assert!(matches!(halted, Err(MakeError::Stopped(_))));
        assert_eq!(n, 0);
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
        let mut budget = Budget::unlimited();
        let mut asks = Asks::new(&mut budget);
        let bury = |_: usize, _: usize, _: usize| false;
        let united = unite(part(top.body), part(rod.body), &bury, &mut asks, cx).unwrap();
        assert!(
            united
                .warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. })),
            "{:?}",
            united.warnings
        );
    }

    /// What [`Every`] reads of `changes`.
    fn every(changes: &Changes) -> Every {
        let mut budget = Budget::unlimited();
        Every::of(&changes.faces, &mut Asks::new(&mut budget), &Halt::new()).unwrap()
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
        let mut caps = every(&done.changes).capped(&[bottom], &[]);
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
            assert_eq!(every(&done.changes).capped(&[first], &[]), [joined]);
        }
    }

    /// Reading where a union's faces went is paid for change by change.
    #[test]
    fn where_faces_went_is_paid_for_as_it_is_read() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let a = boxed([0.0; 3], [10.0, 4.0, 4.0], cx);
        let b = boxed([4.0, -1.0, -1.0], [2.0, 6.0, 2.0], cx);
        let merge = MergeFaces::AcrossOperandEdges;
        let done = boolean_with(&a.body, &b.body, BooleanOp::Union, merge, cx).unwrap();
        let read = |limit: u64| {
            let mut budget = Budget::new(limit);
            let went = Every::of(
                &done.changes.faces,
                &mut Asks::new(&mut budget),
                &Halt::new(),
            );
            (went.ok(), budget.used())
        };
        let (went, whole) = read(u64::MAX);
        let went = went.unwrap();
        for f in a.body.faces().map(scx_brep::Face::id) {
            assert_eq!(went.left(f), kept_all(&done.changes, f), "{f:?}");
        }
        // every face of the body comes of one of the two
        let left = a.body.faces().flat_map(|f| went.left(f.id()));
        let right = b.body.faces().flat_map(|f| went.right(f.id()));
        let named: BTreeSet<FaceId> = left.chain(right).collect();
        let held: BTreeSet<FaceId> = done.body.faces().map(scx_brep::Face::id).collect();
        assert_eq!(named, held);
        assert!(whole > 0);
        for limit in 0..whole {
            assert!(read(limit).0.is_none(), "{limit} of {whole}");
        }
    }

    /// The square of half width `half` about `at`, square to `out`, one side along `along`.
    fn cut_face(at: Point3, out: Vec3, along: Vec3, half: f64) -> CutFace {
        let [out, x] = [out, along].map(|v| v.normalized().unwrap().as_vec());
        let y = out.cross(x);
        CutFace {
            at: at - x * half - y * half,
            x,
            y,
            out,
            size: [2.0 * half; 2],
        }
    }

    /// An arc well past half a turn whose end is cut by a plane near its axis meets that plane once
    /// more, on its far side. A face that ends short of there cuts it once, and the kept point is on
    /// the run. One that reaches there leaves three parts, and none of them is picked.
    #[test]
    fn no_point_is_kept_of_a_run_that_comes_back_through_its_cut() {
        let res = Resolution::DEFAULT;
        let from = Point3::ORIGIN + Vec3::X * 5.0;
        for turn in [230.0_f64, 270.0, 350.0].map(f64::to_radians) {
            let arc = Piece::Arc {
                centre: Point3::ORIGIN,
                axis: Vec3::Y.normalized().unwrap(),
                start: from,
                angle: turn,
            };
            let core = Path::new(&[arc], res).unwrap();
            let way = Rotation::about(Vec3::Y.normalized().unwrap(), turn);
            let (end, out) = (
                Point3::ORIGIN + way.apply(Vec3::X * 5.0),
                way.apply(-Vec3::Z),
            );
            // the chain straddles the arc, and the plane leans so that its outer end is past it
            for lean in [0.0, 0.2, -0.2] {
                let lean = Rotation::about(Vec3::Y.normalized().unwrap(), lean).apply(out);
                for reversed in [false, true] {
                    let mut points = [-1.0, 1.0].map(|x| Point2::new(x, 0.0));
                    if reversed {
                        points.reverse();
                    }
                    let chain = Polycurve::new(vec![Segment::line(points[0], points[1])], res);
                    let kept = |half: f64| {
                        let start = (from, Vec3::X, Vec3::Y);
                        let face = Some(cut_face(end, lean, Vec3::Y, half));
                        let zone = res.zone().mm();
                        let chain = chain.as_ref().unwrap();
                        core_point(&core, chain, start, [None, face], zone, &mut |_| Ok(()))
                            .unwrap()
                    };
                    let p = kept(3.0).unwrap();
                    let off = (p - Point3::ORIGIN).length();
                    assert!(
                        (4.0 - 1e-9..=6.0 + 1e-9).contains(&off) && p.y == 0.0,
                        "{p:?}"
                    );
                    assert_eq!(kept(15.0), None, "{turn} {lean:?}");
                }
            }
        }
    }

    /// Up 4 and on 4 along `x` through a corner the run keeps, cut at its start by the plane
    /// `x + 1.5 z = 3.25`. The point at `x = 2.5` goes up to `z = 1.5` and on from there, and meets
    /// the face once, at `z = 0.5`. Carried along the whole second leg it would meet it again at
    /// `x = 1`, short of where that leg's wall begins: that parts nothing.
    #[test]
    fn a_runs_own_corner_is_no_way_back_through_its_cut() {
        let res = Resolution::DEFAULT;
        let up = Point3::new(0.0, 0.0, 4.0);
        let legs = [(Point3::ORIGIN, up), (up, Point3::new(4.0, 0.0, 4.0))];
        let legs = legs.map(|(from, to)| Piece::Line { from, to });
        let core = Path::new(&legs, res).unwrap();
        let ends = [[2.5, 0.0], [2.5, 1.0]].map(Point2::from);
        let chain = Polycurve::new(vec![Segment::line(ends[0], ends[1])], res).unwrap();
        let out = Vec3::new(-1.0, 0.0, -1.5);
        let cut = cut_face(Point3::new(1.0, 0.0, 1.5), out, Vec3::Y, 9.0);
        let start = (Point3::ORIGIN, Vec3::X, Vec3::Y);
        let zone = res.zone().mm();
        let kept = core_point(&core, &chain, start, [Some(cut), None], zone, &mut |_| {
            Ok(())
        });
        let p = kept.unwrap().unwrap();
        assert!(cut.height(p) < -zone, "{p:?}");
        let on_first = (p.x - 2.5).abs() < 1e-9 && p.z < 1.5 + 1e-9;
        let on_second = (p.z - 1.5).abs() < 1e-9 && p.x > 2.5 - 1e-9;
        assert!(on_first || on_second, "{p:?}");
    }

    /// Up 1 and on 1 leaning away from `x`, cut by a plane the point at `x = 2.75` meets before the
    /// second line begins: on the wall that goes on past the first line's end to the corner's plane.
    #[test]
    fn a_wall_goes_on_past_its_line_on_the_outer_side_of_a_corner() {
        let res = Resolution::DEFAULT;
        let up = Point3::new(0.0, 0.0, 1.0);
        let way = Vec3::new(-fmath::sin(0.5), 0.0, fmath::cos(0.5));
        let legs = [(Point3::ORIGIN, up), (up, up + way)];
        let legs = legs.map(|(from, to)| Piece::Line { from, to });
        let core = Path::new(&legs, res).unwrap();
        let ends = [[2.5, 0.0], [3.0, 0.0]].map(Point2::from);
        let chain = Polycurve::new(vec![Segment::line(ends[0], ends[1])], res).unwrap();
        // the plane that halves the turn back by 0.8 at the path's end
        let out = Vec3::new(-fmath::sin(0.1), 0.0, fmath::cos(0.1));
        let cut = cut_face(up + way, out, Vec3::Y, 9.0);
        let start = (Point3::ORIGIN, Vec3::X, Vec3::Y);
        let zone = res.zone().mm();
        let kept = core_point(&core, &chain, start, [None, Some(cut)], zone, &mut |_| {
            Ok(())
        });
        let p = kept.unwrap().unwrap();
        assert!(cut.height(p) < -zone && p.z > 0.0, "{p:?}");
    }

    /// A line up and one on, the turn between them such that the point at `x = 3` goes up in the
    /// cutting plane `x = 3` and leaves it to the far side: the run keeps nothing there, and no point on
    /// the cut is taken for one it does. Nearer it keeps walls, and a point of them well off the cut.
    #[test]
    fn no_point_is_kept_on_the_face_that_cuts() {
        let res = Resolution::DEFAULT;
        let zone = res.zone().mm();
        for high in [6.0, 10.0, 15.0] {
            let up = Point3::new(0.0, 0.0, high);
            let last = Point3::new(3.0, 4.0, high);
            let legs = [(Point3::ORIGIN, up), (up, last)];
            let legs = legs.map(|(from, to)| Piece::Line { from, to });
            let core = Path::new(&legs, res).unwrap();
            for (x, keeps) in [(2.99999, true), (3.0, false), (3.00001, false)] {
                let mut points = [[x, 0.0], [x, 1.0]].map(Point2::from);
                for order in ["there", "back"] {
                    let what = format!("{high} up, x {x}, {order}");
                    let line = Segment::line(points[0], points[1]);
                    let chain = Polycurve::new(vec![line], res).unwrap();
                    let cut = cut_face(last, Vec3::X, Vec3::Y, 20.0);
                    let start = (Point3::ORIGIN, Vec3::X, Vec3::Y);
                    let cuts = [None, Some(cut)];
                    let kept = core_point(&core, &chain, start, cuts, zone, &mut |_| Ok(()));
                    let p = kept.unwrap();
                    assert_eq!(p.is_some(), keeps, "{what}: {p:?}");
                    if let Some(p) = p {
                        assert!(cut.height(p) < -zone, "{what}: {p:?}");
                        assert!(p.z > 0.0 && p.z < high, "{what}: {p:?}");
                    }
                    points.reverse();
                }
            }
        }
    }

    /// What goes along a cutting face is what stays in its plane and comes over the rectangle: not
    /// what passes beside it or past its corner, nor what crosses the plane.
    #[test]
    fn a_wall_goes_along_a_face_only_over_its_rectangle() {
        let zone = Resolution::DEFAULT.zone().mm();
        let face = cut_face(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0);
        let along = |from: [f64; 3], to: [f64; 3]| {
            let (from, to) = (Point3::from(from), Point3::from(to));
            face.runs_along(&Piece::Line { from, to }, from, (0.0, 1.0), zone)
        };
        assert!(along([-3.0, 0.5, 0.0], [3.0, 0.5, 0.0]));
        assert!(along([-0.5, 0.5, 0.0], [0.5, 0.2, 0.0]));
        assert!(along([-3.0, 0.5, 5e-6], [3.0, 0.5, -5e-6]));
        assert!(!along([-3.0, 1.1, 0.0], [3.0, 1.1, 0.0]));
        assert!(!along([-3.0, 0.5, 0.0], [-1.1, 0.5, 0.0]));
        assert!(!along([0.0, 2.5, 0.0], [2.5, 0.0, 0.0]));
        assert!(!along([-3.0, 0.5, 2e-5], [3.0, 0.5, 2e-5]));
        assert!(!along([-3.0, 0.5, -1.0], [3.0, 0.5, 1.0]));
        let round = |centre: [f64; 3], axis: Vec3| {
            let centre = Point3::from(centre);
            let start = centre + axis.cross(Vec3::X + Vec3::Y * 0.5);
            let axis = axis.normalized().unwrap();
            let angle = 2.0;
            let arc = Piece::Arc {
                centre,
                axis,
                start,
                angle,
            };
            face.runs_along(&arc, start, (0.0, 1.0), zone)
        };
        assert!(round([0.0, 0.0, 0.0], Vec3::Z));
        assert!(!round([5.0, 0.0, 0.0], Vec3::Z));
        assert!(!round([0.0, 0.0, 1.0], Vec3::Z));
        assert!(!round([0.0, 0.0, 0.0], Vec3::Y));
    }

    /// The choice of route for a section round a closed path of lines is paid for: with nothing to
    /// spend there is none, twice the corners cost no more than twice as much, and a stop asked for
    /// on the way ends it there.
    #[test]
    fn the_route_round_a_ring_is_paid_for() {
        let res = Resolution::DEFAULT;
        let ring = |n: u32| {
            let at = |k: u32| {
                let turn = core::f64::consts::TAU * f64::from(k % n) / f64::from(n);
                let (y, x) = fmath::sin_cos(turn);
                Point3::new(50.0 * x, 50.0 * y, 0.0)
            };
            let lines = (0..n).map(|k| Piece::Line {
                from: at(k),
                to: at(k + 1),
            });
            let path = Path::new(&lines.collect::<Vec<_>>(), res).unwrap();
            let way = (at(1) - at(0)).normalized().unwrap().as_vec();
            (path, Frame::new(at(0), way, Vec3::Z).unwrap())
        };
        let c = [[-0.2, -0.1], [0.2, -0.1], [0.2, 0.1], [-0.2, 0.1]].map(Point2::from);
        let sides = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
        let bar = Region::new(sides.collect(), Vec::new(), res).unwrap();
        let mut before: Option<u64> = None;
        for n in [16, 64, 256] {
            let (path, plane) = ring(n);
            // with `limit` to spend, and the stop asked for at the `halt`th payment
            let asked = |limit: u64, halt: usize| {
                let mut budget = Budget::new(limit);
                let mut asks = Asks::new(&mut budget);
                let (stop, mut calls) = (Halt::new(), 0);
                let mut pay = |n: usize| {
                    calls += 1;
                    if calls == halt {
                        stop.set();
                    }
                    crossing::charge(&mut asks, n as u64, &stop)
                };
                let taken = takes_region(&bar, &plane, &path, res, &mut pay);
                (taken.map(|t| t.0), calls, budget.used())
            };
            let (taken, calls, whole) = asked(u64::MAX, usize::MAX);
            assert!(!taken.unwrap(), "{n}");
            assert!(whole >= u64::from(n), "{n}: {whole}");
            if let Some(quarter) = before {
                assert!(whole <= 4 * quarter + 32, "{n}: {whole} after {quarter}");
            }
            before = Some(whole);
            for limit in [0, 1, whole / 2, whole - 1] {
                let (taken, ..) = asked(limit, usize::MAX);
                assert!(
                    matches!(
                        taken,
                        Err(MakeError::Unsupported(Unsupported::CrossingWork(_)))
                    ),
                    "{n}, {limit} of {whole}: {taken:?}"
                );
            }
            for halt in [1, 2, calls / 2, calls] {
                let (taken, asked, _) = asked(u64::MAX, halt);
                assert!(
                    matches!(taken, Err(MakeError::Stopped(_))),
                    "{n}: {taken:?}"
                );
                assert_eq!(asked, halt, "{n}");
            }
        }
    }

    /// The point a sheet's run is kept by is paid for, a piece of the run for each point of the chain
    /// followed along it, before that is done: with less to pay from there is no point.
    #[test]
    fn a_kept_point_is_paid_for_as_it_is_sought() {
        let res = Resolution::DEFAULT;
        let at = |k: u32| Point3::ORIGIN + Vec3::Z * f64::from(k);
        let up: Vec<Piece> = (0..4)
            .map(|k| Piece::Line {
                from: at(k),
                to: at(k + 1),
            })
            .collect();
        let core = Path::new(&up, res).unwrap();
        // along `x` from 1, and a mitre plane `x + z = 4`: every point of it but the last few reaches
        // past the plane halfway up
        let points = [1.0, 2.5, 3.0, 3.5].map(|x| Point2::new(x, 0.0));
        let drawn = |order: [usize; 4]| {
            let lines = order
                .windows(2)
                .map(|w| Segment::line(points[w[0]], points[w[1]]));
            Polycurve::new(lines.collect(), res).unwrap()
        };
        let cuts = [
            None,
            Some(cut_face(at(4), Vec3::new(1.0, 0.0, 1.0), Vec3::Y, 10.0)),
        ];
        let asked = |chain: &Polycurve, limit: usize| {
            let mut paid = 0;
            let mut pay = |n: usize| {
                paid += n;
                if paid > limit {
                    return Err(MakeError::Defect(Defect::Interval));
                }
                Ok(())
            };
            let start = (Point3::ORIGIN, Vec3::X, Vec3::Y);
            let zone = res.zone().mm();
            let kept = core_point(&core, chain, start, cuts, zone, &mut pay);
            (kept.ok().map(Option::unwrap), paid)
        };
        // drawn from the plane's near side the first point does: read for the run and for it
        let (near, paid) = asked(&drawn([0, 1, 2, 3]), usize::MAX);
        assert_eq!(paid, 8);
        // from the far side each middle and end is followed
        let far = drawn([3, 2, 1, 0]);
        let (kept, whole) = asked(&far, usize::MAX);
        assert_eq!(whole, 4 * (2 + 3 + 6));
        for p in [near, kept] {
            let p = p.unwrap();
            assert!(p.z > 0.0 && p.x + p.z < 4.0, "{p:?}");
        }
        for limit in 0..whole {
            assert!(asked(&far, limit).0.is_none(), "{limit}");
        }
    }

    /// [`one_side`] answers as every two turns compared do, and is paid for a turn only where that
    /// one stands more than half a right angle from the first: for turns about one normal, however
    /// many, nothing.
    #[test]
    fn turns_are_compared_with_all_only_away_from_the_first() {
        let asked = |turns: &[Vec3]| {
            let mut paid = 0;
            let mut pay = |n: usize| {
                paid += n;
                Ok(())
            };
            (one_side(turns, &mut pay).unwrap().is_some(), paid)
        };
        let ring: Vec<Vec3> = (1..=5000).map(|k| Vec3::Z * f64::from(k)).collect();
        assert_eq!(asked(&ring), (true, 0));
        let mut dart = ring;
        dart[4000] = -Vec3::Z;
        assert_eq!(asked(&dart), (false, 0));
        // leaning `lean` from `z` all round it, `z` itself first: two of them opposite are
        // `2 lean` apart
        let cone = |lean: f64| {
            let (s, c) = fmath::sin_cos(lean);
            let round = (0..12).map(move |k| {
                let (y, x) = fmath::sin_cos(f64::from(k) * core::f64::consts::TAU / 12.0);
                Vec3::new(s * x, s * y, c)
            });
            core::iter::once(Vec3::Z).chain(round).collect::<Vec<_>>()
        };
        let half = core::f64::consts::FRAC_PI_4;
        for lean in [
            0.1,
            half - 1e-3,
            half - 1e-10,
            half + 1e-10,
            half + 1e-3,
            1.5,
        ] {
            let turns = cone(lean);
            let every = turns.iter().all(|a| turns.iter().all(|b| a.dot(*b) > 0.0));
            let (one_way, paid) = asked(&turns);
            assert_eq!(one_way, every, "{lean}");
            assert_eq!(paid == 0, lean < half - 1e-9, "{lean}: {paid}");
        }
        // unpaid, unread
        let refused = one_side(&cone(1.0), &mut |_| {
            Err(MakeError::Defect(Defect::Interval))
        });
        assert!(matches!(refused, Err(MakeError::Defect(Defect::Interval))));
    }

    /// Whether a closed path turns one way is the same from every corner it is started at. In one
    /// plane it can't differ. In space three corners' turns can each lie to one side of the
    /// fourth's while two of them, `(0, -9, 6)` and `(0, 9, 6)` here, point away from each other.
    #[test]
    fn a_path_turns_one_way_or_not_from_every_start() {
        let res = Document::default().resolution();
        let folded = [
            [-3.0, 0.0, 1.5],
            [0.0, -1.0, 0.0],
            [3.0, 0.0, 1.5],
            [0.0, 1.0, 0.0],
        ];
        let flat = folded.map(|[x, y, _]| [x, y, 0.0]);
        for (corners, one_way) in [(folded, false), (flat, true)] {
            for start in 0..4 {
                let at = |k: usize| {
                    let [x, y, z] = corners[(start + k) % 4];
                    Point3::new(x, y, z)
                };
                let sides = [0, 1, 2, 3].map(|k| Piece::Line {
                    from: at(k),
                    to: at(k + 1),
                });
                let path = Path::new(&sides, res).unwrap();
                let turn = turns_one_way(&path, &mut |_| Ok(())).unwrap();
                assert_eq!(turn.is_some(), one_way, "from corner {start}: {turn:?}");
            }
        }
    }
}
