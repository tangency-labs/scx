// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09: `solidcore-ops/src/sweep.rs` (`loft_sheet`,
// `skinned_sheet`), `solidcore-kernel/src/primitive/primitive_creation/p3/construct.rs` (the
// skin's `align_section_loop` and its section planes) and
// `solidcore-sweep/src/sweep/loft_sections/open.rs` (`match_open_loft_sections` without
// connectors: `halve_pieces`, `runs_against`).
// Upstream record (verbatim from the last): Upstream: none (not in SMLib). SolidCraft's open
// Surface Loft sections, moved into the kernel so no application builds it.
// Changes: the sheet is the solid loft's skin and is cut into faces by the solid loft's writer
// ([`Grid`]), which makes flat walls planes. Closed plane sections are skinned at the
// parameters the solid's are (`slab`; the pin's sheet is always at chord lengths), so the
// sheet's walls are the solid's. An open section's piece is halved by length, not by its parameter.
// Sections that meet inside the sheet, or whose flat walls cross themselves, are refused (the
// pin writes a sheet that touches itself). Errors are typed.

//! Sheets lofted through sections given curve by curve ([`loft_sheet`]), and through open
//! planar sections that need matching first ([`loft_open`]); task `PF123`.
//!
//! - **Columns.** Curve `k` of every section is over `[k, k + 1]`, so the sheet's column `k`
//!   joins the sections' curves `k`.
//! - **Closed sections** (each one's end at its start, within the resolution) give a sheet that
//!   runs round, with a seam where a section is one smooth curve. A plane section that faces
//!   back against the one before is turned round, and one turned round, not parallel to it, or
//!   one curve (whose seam is no joint, PF1705) is started at the joint (or the knot of a
//!   section that is one curve) where it lies nearest it, a full circle at its point that the least
//!   turn between the two planes takes that one's start to, about their middles (PF7234), except under leaves: there the leaves state how the sections match, and each keeps its
//!   start as given (the pin's `skinned_sheet` with `matched`; its end frames read that sheet).
//! - **Faces.** The skin is cut where its direction jumps, along the sections and across them:
//!   columns that run on into each other are one face. A face is traced to the curves of every
//!   section its column covers.
//! - **Across.** A last section that is the first again closes the sheet across them;
//!   [`loft_sheet_round`] (stations round a closed smooth path) closes it as smooth across that
//!   seam as across its other sections (PF3568).
//! - **Crossed.** Walls proved to cross between the sections are refused by name, and a sheet that
//!   comes down to one point between two sections turned half round to each other is cut there into
//!   two that share a vertex, with a warning, as [`loft`](super::loft)'s are (`super::crossing`,
//!   PF7906).
//! - **Ends.** A first or last section that is a point gives a sheet that closes on it, and so
//!   does an open sheet's side whose curves start, or end, at one point.

use scx_brep::op::{Cx, Warning, note_owed};
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::interval::round_up;

use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::fit::Edge;
use scx_nurbs_surface::skin::{Skin, Skinned, skin};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::build::LoftEnd;
use super::build::{
    LoftCertificate, MAX_DEGREE, Ring, corners_checked, frustum, lobes, pinched, refined_across,
    skin_between, skin_chord_ends, squares_checked,
};
use super::connect::{Connector, SectionPoint, along_open, one_or_two, pinned, spots};
use super::crossing::{Walls, crossing, crossing_alone, named, spend};
use super::draft::DraftEnd;
use super::error::{DraftMiss, End, LoftDefect, LoftError, LoftRefusal};
use super::grid::{
    Cap, Flat, Grid, Points, Tip, cap_face, finish_solid, mean, met_at, one_point, thin_point,
};
use super::leave::{Drift, Leave, Leaves, Left, Swell, leaves_of, left, plane_of};
use super::nurbs::{self, Ends};
use super::pair::Mark;
use super::rules::LoftRules;
use super::runs::{RunSection, end, moved, strip_runs, whole};
use super::section::{
    Kept, Piece, Placed, Section, carried, connectors_on, faces_back, nearest, pieces_in, stations,
};
use super::sides::{self, Column, Sides};
use super::slab::{FreeEnds, SectionPlane, even, skinned};
use super::stack::Doubt;
use super::two_rails::unit;
use super::warp::points_of;
use crate::assembly::Assembly;
use crate::error::MakeError;
use crate::nurbs_form::{
    FormFault, circle_form, circle_form_within, skin_form, turn_slack, whole_turns,
};
use crate::{Made, PatchSide};
use core::f64::consts::TAU;
use scx_curve::{Circle, Closest, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_planar::edge_segments;
use std::sync::Arc;

/// The most curves the sections of a lofted sheet may have in all.
pub const MAX_SECTION_CURVES: usize = 16_384;

/// How far (as a sine) two closed sections' normals may be apart for their planes to be parallel.
const PARALLEL: f64 = 1e-12;
/// Points read in each knot span of a closed section for its area and its middle.
const SPAN_SAMPLES: usize = 8;
/// How far (relative) two sections' weights may differ and be one: how they change round two
/// closed sections, and a last section's and the first's that it returns to.
const SAME_WEIGHTS: f64 = 1e-12;

/// The faces of a lofted sheet.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftSheet {
    /// Column after column along the sections, each from the first section to the last.
    pub faces: Vec<SheetFace>,
    /// What is proved of the skin.
    pub certificate: LoftCertificate,
    /// Each vertex at which the whole sheet comes down to one point between two sections turned half
    /// round to each other ([`WarningKind::Pinched`](scx_brep::op::WarningKind::Pinched)), and each
    /// end not held to its angle all along
    /// ([`WarningKind::LeaveAngleOff`](scx_brep::op::WarningKind::LeaveAngleOff)). Of a capped loft's
    /// hole also what samples show against its wall
    /// ([`WarningKind::LoftWallMayCross`](scx_brep::op::WarningKind::LoftWallMayCross)).
    pub warnings: Vec<Warning>,
}

impl crate::Record for LoftSheet {
    fn warnings(&self) -> &[Warning] {
        &self.warnings
    }
}

/// A face of a lofted sheet and where it comes from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SheetFace {
    /// The face.
    pub face: FaceId,
    /// The sections' curves its column covers, by section and then by curve.
    pub sources: Vec<SectionCurve>,
}

/// A curve of a section as it was given.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SectionCurve {
    /// Which section.
    pub section: usize,
    /// Which of its curves.
    pub curve: usize,
}

/// A section ready to skin: one curve with piece `j` over `[j, j + 1]`, and the given curves
/// each piece comes from: one, or those of its run.
pub(super) struct Row {
    pub(super) curve: NurbsCurve<3>,
    pub(super) sources: Vec<Vec<SectionCurve>>,
    /// A point of its plane and the plane's normal, for a closed plane section.
    pub(super) plane: Option<(Point3, Vec3)>,
    /// How far its end was moved onto its start: 0 but for a circle drawn past a turn
    /// ([`Chain::closed`]).
    pub(super) closed: f64,
}

/// The sheet through `sections`, in order, of degree `degree` across them (or one less than
/// their count, if that is lower).
///
/// Every section has as many curves as the first, each ending where the next starts within the
/// resolution, and the sections are all closed or all open ([module](self)). The sheet passes
/// through every section's curves; a column's faces are traced to them.
///
/// `leaves` turn and stretch the sheet where it leaves its first section and reaches its last
/// ([`Leave`], the pin's `loft_sheet_leaving`): with either not the default, both ends are
/// conditioned against the free sheet and the sheet is cubic across the sections; with both the
/// default it is the free sheet. For two full circles of different radii on one axis the free
/// sheet can be written as a cone with circular rims, as in [`loft_uncapped`](super::loft_uncapped).
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError::Refused`]: fewer than two sections, a degree that is
/// not 1, 2 or 3 ([`LoftRefusal::Degree`]), curves missing or too many
/// ([`LoftRefusal::Count`], [`LoftRefusal::TooManyCurves`]), a curve with no exact NURBS form,
/// an arc that runs on past its own start among them ([`LoftRefusal::Form`]), not finite or of no
/// length, a [`LoftRefusal::Gap`], open and closed
/// sections together ([`LoftRefusal::Mixed`]), neighbouring sections that are one
/// ([`LoftRefusal::SectionsTogether`]), sections that meet at a point which is neither a whole
/// end of the sheet nor a joint of their curves, where the sheet is split into faces meeting at
/// that vertex only, as the pin's ([`LoftRefusal::SectionsMeet`]), and a flat wall that crosses itself or has no
/// area ([`LoftRefusal::Folded`], or [`LoftRefusal::WallsCross`] where its width goes
/// through 0), walls that run through their own centre between the sections, or beside a straight
/// one that turns round ([`LoftRefusal::WallsCross`]), a sheet that comes down to one point between
/// them where it also closes across them or its sections meet ([`LoftRefusal::Pinched`]); for `leaves`, those of [`Leave`] (a strength or an angle out
/// of range, [`LoftRefusal::LeaveBesideSquare`] aside), an angle at a section that does not lie
/// in a plane ([`LoftRefusal::LeaveOffPlane`]) or that turns the sheet into it
/// ([`LoftRefusal::LeaveTurnedFlat`]), a sheet not proved free of folds
/// ([`LoftRefusal::LeaveFolds`]), and a degree below the cubic ([`LoftRefusal::LeaveDegree`]).
pub fn loft_sheet(
    sections: &[Vec<PatchSide>],
    degree: usize,
    leaves: impl Into<Leaves>,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    loft_sheet_by(sections, degree, leaves, LoftRules::as_saved(), cx)
}

/// [`loft_sheet`] by `rules`, whose [`LoftRules::weighted_spacing`] spaces its sections and whose
/// [`LoftRules::whole_curves`] is for those drawn in parts.
///
/// # Errors
///
/// As [`loft_sheet`].
pub fn loft_sheet_by(
    sections: &[Vec<PatchSide>],
    degree: usize,
    leaves: impl Into<Leaves>,
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    rules.check()?;
    let mut budget = cx.budget();
    let Leaves { ends, rule } = leaves.into();
    let (chains, leaves) = chains(sections, degree, ends, &mut budget, cx)?;
    let starts = if leaves.is_some() {
        Starts::Kept
    } else {
        Starts::Nearest
    };
    let zone = cx.doc.resolution().zone().mm();
    let (rows, round) = rows(chains, starts, rules, zone, &mut budget, cx.stop)?;
    let how = match (leaves, sections) {
        (Some(ends), _) => Some(Condition::Leaves(Leaves { ends, rule })),
        (None, [a, b]) if round && cx.promotes() => one_turn(a, zone)
            .zip(one_turn(b, zone))
            .map(|(a, b)| Condition::Circles([a, b])),
        _ => None,
    };
    sheet(&rows, round, degree, how, rules, &mut budget, cx)
}

/// A section that is one full turn of a circle as drawn.
#[derive(Clone, Copy)]
pub(super) struct OneTurn<'a> {
    pub(super) circle: &'a Circle,
    /// Where it starts.
    pub(super) start: Point3,
    /// How far its end stands from its start.
    pub(super) open: f64,
}

/// `sides` as one turn of a circle: one of [`whole_turns`], and its ends, as the circle puts them,
/// within a quarter of `zone`, the most the cone may move. The second is what holds a far start:
/// beside 1e14 a double's last place is a hundredth of a radian, and `start + TAU` rounds to an arc
/// visibly open. Two turns are not one, and an arc from 0 short by 1e-10 stays what it is, though
/// its form closes.
fn one_turn(sides: &[PatchSide], zone: f64) -> Option<OneTurn<'_>> {
    let [
        PatchSide {
            curve: Curve::Circle(circle),
            interval,
        },
    ] = sides
    else {
        return None;
    };
    let start = circle.point(interval.min());
    let open = round_up(start.distance(circle.point(interval.max())));
    let turn = whole_turns(*interval) == Some(1.0) && open <= zone / 4.0;
    turn.then_some(OneTurn {
        circle,
        start,
        open,
    })
}

/// Whether `interval` goes the whole way round a circle, so that every start on it is one of the
/// arc's own points and the circle can be started at any. One short of a turn by more than
/// [`turn_slack`] has a gap that would move with the start.
fn goes_round(interval: Extent1d) -> bool {
    interval.length() >= TAU - turn_slack()
}

/// [`loft_sheet`] with no leaves through the stations of a sweep round a closed smooth path,
/// its last section the first again: the skin closes across them as smooth as across its
/// other sections (`C^(degree - 1)` by exact seam conditions, `Skin::Closed`), as the pin's
/// sweep round a closed path meets itself there (`create_sweep_scale`, its ends' rates taken
/// across the closure, #18117), where [`loft_sheet`]'s open skin meets itself at an angle
/// (row `PF3568`). Sections whose last is not the first are skinned as [`loft_sheet`] skins
/// them.
///
/// # Errors
///
/// As [`loft_sheet`] with no leaves.
pub fn loft_sheet_round(
    sections: &[Vec<PatchSide>],
    degree: usize,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    let mut budget = cx.budget();
    let (chains, _) = chains(sections, degree, [Leave::default(); 2], &mut budget, cx)?;
    let zone = cx.doc.resolution().zone().mm();
    let rules = LoftRules::as_saved();
    let (rows, round) = rows(chains, Starts::Nearest, rules, zone, &mut budget, cx.stop)?;
    sheet(
        &rows,
        round,
        degree,
        Some(Condition::Round),
        rules,
        &mut budget,
        cx,
    )
}

/// [`loft_sheet`] through sections matched and started as given, leaving its first section and
/// arriving at its last by `ends` as [`loft`](super::loft) takes them (the pin's
/// `loft_sheet_with_ends`, #27665): the sheet of the solid loft's skin, uncapped, cubic across the
/// sections (quartic for a square end of order 3), with the faces traced as [`loft_sheet`]'s. A
/// square end is square to its section's plane: the plane its control points lie in (the
/// pin's `section_spans_plane`: a straight section spans none). With both ends free it is the
/// cubic [`loft_sheet`] of the sections as given (the pin refuses that call; it is the free
/// sheet, so it is built). A drafted end ([`LoftEnd::Drafted`]) leans off its section's
/// plane by the draft angle as the solid loft's does: the end row is read as proved lines
/// and arcs of that plane, each knot span of it riding the piece it lies on.
///
/// # Errors
///
/// As [`loft_sheet`] with no leaves; [`LoftRefusal::Weight`] and [`LoftRefusal::Order`] for a
/// square end's weight or order, [`LoftRefusal::LeaveNotPlain`] for a [`LoftEnd::Leave`] that
/// is not the default (leaves go through [`loft_sheet`]), [`LoftRefusal::SquareOffPlane`] for a
/// square end whose section lies in no plane, and [`LoftRefusal::NoSide`] for one whose
/// neighbour is not off that plane; [`LoftRefusal::DraftNotExact`] for a drafted end whose
/// section is open ([`DraftMiss::Open`]) or has a piece not proved a line or an arc.
pub fn loft_sheet_with_ends(
    sections: &[Vec<PatchSide>],
    ends: [LoftEnd; 2],
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    loft_sheet_with_ends_by(sections, ends, LoftRules::as_saved(), cx)
}

/// [`loft_sheet_with_ends`] by `rules`: [`LoftRules::weighted_spacing`] spaces its sections,
/// [`LoftRules::own_end_speeds`] is for its square ends and [`LoftRules::whole_curves`] for sections
/// drawn in parts.
///
/// # Errors
///
/// As [`loft_sheet_with_ends`].
pub fn loft_sheet_with_ends_by(
    sections: &[Vec<PatchSide>],
    ends: [LoftEnd; 2],
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    rules.check()?;
    let mut budget = cx.budget();
    squares_checked(ends)?;
    super::leave::plain_only(ends)?;
    let (chains, _) = chains(sections, MAX_DEGREE, [Leave::default(); 2], &mut budget, cx)?;
    let zone = cx.doc.resolution().zone().mm();
    let (rows, round) = rows(chains, Starts::Kept, rules, zone, &mut budget, cx.stop)?;
    let square = ends.iter().any(|e| e.conditioned().is_some());
    let how = if square {
        let normals = end_normals(&rows, ends)?;
        Some(Condition::Square(ends, normals))
    } else {
        None
    };
    let (body, mut walls, _) = written(
        &[(&rows, round)],
        MAX_DEGREE,
        how,
        None,
        None,
        &[],
        rules,
        &mut budget,
        cx,
    )?;
    let faces = walls.pop().ok_or(LoftError::Defect(LoftDefect::Matching))?;
    Ok(Made { body, faces })
}

/// [`loft_sheet`] of degree 3 with no leaves, its walls turning a corner at each of the
/// sections `corners` (indices in loft order) as [`Loft::with_corners`](super::Loft::with_corners)
/// turns a solid loft's: the skin is only continuous across such a section (a knot of full
/// multiplicity at its parameter), each piece between corners the cubic skin through its own
/// sections, and every column is cut into faces there. Sections whose skin has a corner (an
/// oblique profile swept along a path whose curvature jumps, PF2862) are lofted so without the
/// interpolant rounding the corner off. No corners is [`loft_sheet`] with no leaves.
///
/// # Errors
///
/// As [`loft_sheet`] with no leaves, and [`LoftRefusal::Corner`] for a corner that is not an
/// inner section, not after the one before, with fewer than four sections from the one before
/// (or the first) to it or from it to the next (or the last), or on a sheet whose last section
/// is its first (closing across them).
pub fn loft_sheet_with_corners(
    sections: &[Vec<PatchSide>],
    corners: &[usize],
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    let mut budget = cx.budget();
    corners_checked(corners, sections.len(), [LoftEnd::Free; 2])?;
    let (chains, _) = chains(sections, MAX_DEGREE, [Leave::default(); 2], &mut budget, cx)?;
    let zone = cx.doc.resolution().zone().mm();
    let rules = LoftRules::as_saved();
    let (rows, round) = rows(chains, Starts::Nearest, rules, zone, &mut budget, cx.stop)?;
    let (body, mut walls, _) = written(
        &[(&rows, round)],
        MAX_DEGREE,
        None,
        None,
        None,
        corners,
        rules,
        &mut budget,
        cx,
    )?;
    let faces = walls.pop().ok_or(LoftError::Defect(LoftDefect::Matching))?;
    Ok(Made { body, faces })
}

/// The unit normals of the planes of the end rows a square end of `ends` leaves: a closed plane
/// row's, else the plane its control points lie in; `None` at a free end.
fn end_normals(rows: &[Row], ends: [LoftEnd; 2]) -> Result<[Option<Vec3>; 2], LoftError> {
    let mut out = [None, None];
    for (slot, (end, (e, row))) in out.iter_mut().zip(
        [End::Start, End::End]
            .into_iter()
            .zip(ends.into_iter().zip([rows.first(), rows.last()])),
    ) {
        if e.conditioned().is_none() {
            continue;
        }
        let row = row.ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let normal = match row.plane {
            Some((_, n)) => Some(n),
            None => plane_of(
                &points_of(&row.curve)
                    .iter()
                    .map(|p| p.to_vec())
                    .collect::<Vec<_>>(),
            ),
        };
        *slot = Some(normal.ok_or(LoftError::Refused(LoftRefusal::SquareOffPlane { end }))?);
    }
    Ok(out)
}

/// What [`written`] knows about the ends of a sheet beyond its matched rows.
#[derive(Clone, Copy)]
pub(super) enum Condition<'a> {
    /// Free ends, each a full circle, matched by [`turn`].
    Circles([OneTurn<'a>; 2]),
    /// Leaves ([`left`]).
    Leaves(Leaves),
    /// The solid loft's ends ([`skin_between`]), with the end rows' plane normals.
    Square([LoftEnd; 2], [Option<Vec3>; 2]),
    /// A last row that is the first again closes the skin as smooth across them as across
    /// its other rows ([`loft_sheet_round`]).
    Round,
}

/// [`loft_sheet`]'s sections checked and read as chains, and its leaves.
fn chains<S: AsRef<[PatchSide]>>(
    sections: &[S],
    degree: usize,
    leaves: [Leave; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Vec<Chain>, Option<[Leave; 2]>), MakeError> {
    let refused = |r| MakeError::from(LoftError::Refused(r));
    if sections.len() < 2 {
        return Err(refused(LoftRefusal::TooFewSections {
            count: sections.len(),
        }));
    }
    if !(1..=MAX_DEGREE).contains(&degree) {
        return Err(refused(LoftRefusal::Degree { degree }));
    }
    let leaves = leaves_of(leaves.map(LoftEnd::Leave))?;
    // The conditioned sheet is cubic: the free one must be the cubic one too, or the default
    // leave would not be the free sheet.
    let across = sections.len() - 1;
    if leaves.is_some() && degree.min(across) != across.min(MAX_DEGREE) {
        return Err(refused(LoftRefusal::LeaveDegree {
            degree,
            sections: sections.len(),
        }));
    }
    let first = sections.first().map_or(0, |s| s.as_ref().len());
    for (section, s) in sections.iter().map(AsRef::as_ref).enumerate() {
        if s.is_empty() || s.len() != first {
            return Err(refused(LoftRefusal::Count {
                section,
                count: s.len(),
            }));
        }
    }
    few_enough(first.saturating_mul(sections.len()))?;
    let zone = cx.doc.resolution().zone().mm();
    let before = budget.used();
    let narrow = narrow(sections, first, zone, budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    let narrow = narrow?;
    let mut chains = Vec::with_capacity(sections.len());
    for (section, s) in sections.iter().map(AsRef::as_ref).enumerate() {
        cx.stop.check()?;
        chains.push(Chain::new(section, s, zone, &narrow)?);
    }
    Ok((chains, leaves))
}

/// Which of the `count` columns of `sections`, matched curve by curve, has no width: its curve is
/// one point, thinner than `zone`, in every section. Empty where none is so, or all.
///
/// A curve's two ends cost one unit, and its form one for each control point of the curve it is
/// written from.
// perf: a curve's ends are read first, and its form only where they are one place
fn narrow<S: AsRef<[PatchSide]>>(
    sections: &[S],
    count: usize,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<bool>, LoftError> {
    let mut narrow = vec![false; count];
    'columns: for j in 0..count {
        for s in sections {
            let Some(s) = s.as_ref().get(j) else {
                continue 'columns;
            };
            spend(budget, stop, 1)?;
            let [a, b] = [s.interval.min(), s.interval.max()].map(|t| s.curve.point(t));
            if !thin_point(&[a, b], zone) {
                continue 'columns;
            }
            let held = match &s.curve {
                Curve::Nurbs(c) => c.points().len() as u64,
                _ => 1,
            };
            spend(budget, stop, held)?;
            let form = skin_form(&s.curve, s.interval);
            if !form.is_ok_and(|f| thin_point(&points_of(&f), zone)) {
                continue 'columns;
            }
        }
        if let Some(n) = narrow.get_mut(j) {
            *n = true;
        }
    }
    if !narrow.contains(&true) || !narrow.contains(&false) {
        narrow.clear();
    }
    Ok(narrow)
}

/// Where a closed section after the first starts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Starts {
    /// Where it lies nearest the one before, if turned ([module](self)).
    Nearest,
    /// As given: the caller matched the sections (leaves).
    Kept,
}

/// The chains as the rows of a skin, closed ones started by `starts`, and whether they close
/// round.
fn rows(
    mut chains: Vec<Chain>,
    starts: Starts,
    rules: LoftRules,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Row>, bool), MakeError> {
    let refused = |r| MakeError::from(LoftError::Refused(r));
    // A section that is a point is closed or open as the others are.
    let mut round = None;
    for (section, c) in chains.iter().enumerate() {
        let closed = c.ends(End::Start).distance(c.ends(End::End)) <= zone;
        if c.point.is_none() && *round.get_or_insert(closed) != closed {
            return Err(refused(LoftRefusal::Mixed { section }));
        }
    }
    let round = round.unwrap_or(false);
    if rules.whole_curves {
        // each curve is read once for the ring it may be part of and once for its column
        let curves: usize = chains.iter().map(|c| c.pieces.len()).sum();
        spend(budget, stop, 2 * curves as u64)?;
    }
    let rings = if rules.whole_curves && round {
        rings(&chains, zone)?
    } else {
        None
    };
    let whole = rings.is_some();
    let given = match rings {
        Some(rings) => core::mem::replace(&mut chains, rings),
        None => Vec::new(),
    };
    if round {
        turn(&mut chains, starts, zone)?;
    }
    let count = chains.first().map_or(0, |c| c.pieces.len());
    // One closed curve is in its spans as given, wherever it was started since.
    let mut rows = if !rules.whole_curves || (round && count == 1) {
        let rows = chains.into_iter().map(|c| c.row(round, zone));
        rows.collect::<Result<Vec<_>, _>>()?
    } else {
        let sides: Vec<Sides> = chains.iter().map(Chain::as_run).collect();
        let columns = sides::columns(&sides, count, round, zone);
        let rows = chains.into_iter().enumerate();
        rows.map(|(k, c)| c.paired(k, &columns, round, zone))
            .collect::<Result<Vec<_>, _>>()?
    };
    if whole {
        for (row, from) in rows.iter_mut().zip(&given) {
            row.sources = vec![from.pieces.iter().map(|p| p.1).collect()];
        }
    }
    Ok((rows, round))
}

/// The closed sections `chains` each as the one circle or ellipse it is drawn in parts of
/// ([`sides::ring`]), or as the point it is; `None` where one is neither, and where every one is
/// given whole.
fn rings(chains: &[Chain], zone: f64) -> Result<Option<Vec<Chain>>, LoftError> {
    if chains.iter().all(|c| c.pieces.len() == 1) {
        return Ok(None);
    }
    let mut out = Vec::with_capacity(chains.len());
    for (section, c) in chains.iter().enumerate() {
        let side = match c.point {
            Some(_) => c.sides.first().cloned(),
            None => sides::ring(&c.as_run(), zone),
        };
        let Some(side) = side else {
            return Ok(None);
        };
        let mut ring = Chain::new(section, &[side], zone, &[])?;
        ring.point = c.point;
        if c.turned {
            ring.reverse();
        }
        out.push(ring);
    }
    Ok(Some(out))
}

/// The sheet through open sections in planes, in order, each a chain of segments in its
/// section's plane: of degree 3 across them, or one less than their count.
///
/// The sections need not have as many segments as each other or run the same way: the longest
/// piece of one that has fewer (the last of equal ones) is cut in half until it has the most
/// any has, and a section whose ends lie nearer those of the one before it the other way round
/// is turned. Segment `k` of a section is curve `k` of the faces' sources, halves and turned
/// sections alike. Where a section knows its curves ([`Section::with_joins`]), this is done by the
/// runs of them between corners, each one wall of the sheet
/// ([`section_runs`](super::section_runs)).
///
/// With `connectors`, each a point on every section in the order of the sections, the sheet has an
/// edge, or in a face an isoparametric line, through the points of each, and the sections are
/// brought to one count between each two of them. [`open_connectors`] tells those a sheet has.
///
/// # Errors
///
/// As [`loft_sheet`], and [`LoftRefusal::SectionClosed`] for a section whose end is at its
/// start, [`LoftRefusal::Degenerate`] for a segment of no length, and for a connector that is not
/// on a section ([`LoftRefusal::ConnectorOffSection`]), is at the end of some only
/// ([`LoftRefusal::ConnectorAtEnd`]), or meets another on some only or crosses it
/// ([`LoftRefusal::ConnectorsCoincide`], [`LoftRefusal::ConnectorsCross`]).
pub fn loft_open(
    sections: &[Section],
    connectors: &[Vec<SectionPoint>],
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    loft_open_by(sections, connectors, LoftRules::as_saved(), cx)
}

/// [`loft_open`] by `rules`. A new loft should ask for [`LoftRules::steady_halves`].
///
/// # Errors
///
/// As [`loft_open`].
pub fn loft_open_by(
    sections: &[Section],
    connectors: &[Vec<SectionPoint>],
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    rules.check()?;
    let mut budget = cx.budget();
    let read = open_rows(sections, connectors, rules, &mut budget, cx);
    cx.scratch.note_charged(budget.used());
    let (rows, _) = read?;
    sheet(&rows, false, MAX_DEGREE, None, rules, &mut budget, cx)
}

/// Where the sections of [`loft_open`]'s sheet pair, without making it: their starts, their ends
/// and between them each edge, or line in a face, through a connector or a joint of their runs.
///
/// # Errors
///
/// As [`loft_open`], for the sections and the connectors.
pub fn open_connectors(
    sections: &[Section],
    connectors: &[Vec<SectionPoint>],
    cx: &mut Cx<'_>,
) -> Result<Vec<Connector>, MakeError> {
    open_connectors_by(sections, connectors, LoftRules::as_saved(), cx)
}

/// [`open_connectors`] for the sheet [`loft_open_by`] makes by the same `rules`.
///
/// # Errors
///
/// As [`open_connectors`].
pub fn open_connectors_by(
    sections: &[Section],
    connectors: &[Vec<SectionPoint>],
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Vec<Connector>, MakeError> {
    rules.check()?;
    let mut budget = cx.budget();
    let read = open_rows(sections, connectors, rules, &mut budget, cx);
    cx.scratch.note_charged(budget.used());
    let (rows, given) = read?;
    let mut shown: Vec<Connector> = given
        .into_iter()
        .map(|given| Connector {
            given,
            points: Vec::with_capacity(sections.len()),
        })
        .collect();
    for (section, (s, row)) in sections.iter().zip(&rows).enumerate() {
        let (a, b) = (*s.frame.x(), *s.frame.y());
        let placed = Placed {
            origin: s.frame.origin(),
            a,
            s: b,
            n: *s.frame.z(),
            pieces: pieces_in(section, &s.frame, &s.segments, a, b)?,
        };
        for (j, c) in shown.iter_mut().enumerate() {
            let [at] = row
                .curve
                .derivs::<1>(j as f64, Approach::Above)
                .map_err(LoftError::from)?;
            let at = placed.local(Point3::from_array(at));
            let of = row.sources.get(j).or_else(|| row.sources.last());
            let near = of.into_iter().flatten().filter_map(|of| {
                let piece = *placed.pieces.get(of.curve)?;
                let along = nearest(&[piece], &[0.0], at, 0.0);
                let share = along / piece.length();
                let point = SectionPoint {
                    segment: of.curve,
                    fraction: piece.fraction_at(share),
                };
                Some((piece.point(share).distance(at), point))
            });
            let best = near.min_by(|a, b| a.0.total_cmp(&b.0));
            c.points
                .push(best.ok_or(LoftError::Defect(LoftDefect::Matching))?.1);
        }
    }
    Ok(shown)
}

/// An open section as it was drawn.
pub(super) struct Open {
    pub(super) placed: Placed,
    /// Its vertices, the last left out.
    pub(super) marks: Vec<Mark>,
    /// The segment each piece is of.
    pub(super) from: Vec<usize>,
    /// Whether the loft runs it the other way.
    pub(super) turned: bool,
}

impl Open {
    /// Its segments that are one point within `zone` left out ([`Section::without_points`]).
    pub(super) fn new(section: usize, kept: &Kept<'_>, zone: f64) -> Result<Self, LoftError> {
        let refused = |r| Err(LoftError::Refused(r));
        let s = kept.section.as_ref();
        let (frame, a, b) = (&s.frame, *s.frame.x(), *s.frame.y());
        let pieces = pieces_in(section, frame, &s.segments, a, b).map_err(|e| kept.named(e))?;
        let (Some(start), Some(end)) = (pieces.first(), pieces.last()) else {
            return refused(LoftRefusal::Count { section, count: 0 });
        };
        if start.start().distance(end.end()) <= zone {
            return refused(LoftRefusal::SectionClosed { section });
        }
        kept.some_length(section)?;
        for (curve, w) in pieces.windows(2).enumerate() {
            let [p, q] = w else { continue };
            if p.end().distance(q.start()) > zone {
                let curve = kept.given(curve);
                return refused(LoftRefusal::Gap { section, curve });
            }
        }
        let mark = |i| if s.joined(i) { Mark::Soft } else { Mark::Kept };
        Ok(Self {
            marks: (0..pieces.len()).map(mark).collect(),
            from: (0..pieces.len()).map(|i| kept.given(i)).collect(),
            turned: false,
            placed: Placed {
                origin: frame.origin(),
                a,
                s: b,
                n: *frame.z(),
                pieces,
            },
        })
    }

    /// Where it starts and ends as the loft runs it.
    pub(super) fn ends(&self) -> Option<[Point3; 2]> {
        let (s, e) = (self.placed.pieces.first()?, self.placed.pieces.last()?);
        let ends = [self.placed.world(s.start()), self.placed.world(e.end())];
        let [s, e] = ends;
        Some(if self.turned { [e, s] } else { ends })
    }

    /// The pieces a connector starts, in the order they were drawn, with each end of the section
    /// the start of a strip and the end of one.
    fn strips(&self) -> Vec<[usize; 2]> {
        let marks = self.marks.iter().enumerate().skip(1);
        let held = marks.filter(|(_, m)| matches!(m, Mark::Pinned(_)));
        let mut from = 0;
        held.map(|(i, _)| i)
            .chain([self.marks.len()])
            .map(|to| [core::mem::replace(&mut from, to), to])
            .collect()
    }
}

/// The curves of [`loft_open_by`]'s rows: section by section, its piece or run `j` on `[j, j + 1]`.
pub(super) fn open_curves(
    sections: &[Section],
    connectors: &[Vec<SectionPoint>],
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Vec<NurbsCurve<3>>, MakeError> {
    let mut budget = cx.budget();
    let read = open_rows(sections, connectors, rules, &mut budget, cx);
    cx.scratch.note_charged(budget.used());
    let (rows, _) = read?;
    Ok(rows.into_iter().map(|r| r.curve).collect())
}

/// The open `sections` as the rows of a skin, with as many columns as each other, and the connector
/// at the start of each column and at the end of the last.
fn open_rows(
    sections: &[Section],
    connectors: &[Vec<SectionPoint>],
    rules: LoftRules,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Vec<Row>, Vec<Option<usize>>), MakeError> {
    let refused = |r| LoftError::Refused(r);
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let count = sections.len();
    if count < 2 {
        return Err(refused(LoftRefusal::TooFewSections { count }).into());
    }
    let zone = cx.doc.resolution().zone().mm();
    let most = sections.iter().map(|s| s.segments.len()).max().unwrap_or(0);
    few_enough(most.saturating_mul(count))?;
    let mut open: Vec<Open> = Vec::with_capacity(count);
    let mut kept = Vec::with_capacity(count);
    for (section, s) in sections.iter().enumerate() {
        cx.stop.check()?;
        let read = s.without_points(zone, budget, cx.stop)?;
        let mut o = Open::new(section, &read, zone)?;
        kept.push(read);
        let before = open.last().and_then(Open::ends);
        o.turned = before
            .zip(o.ends())
            .is_some_and(|(b, o)| runs_against(b, o));
        open.push(o);
    }
    let connectors = connectors_on(connectors, sections, &kept, false);
    let [starts, inside, ends] = held(&mut open, &connectors)?;
    // How many columns each strip has where the sections are not in runs.
    let runs = sections.iter().any(|s| s.joins.is_some());
    let mut strips = vec![0; inside.len() + 1];
    for o in &open {
        let mut own = o.strips();
        if o.turned {
            own.reverse();
        }
        for (most, [from, to]) in strips.iter_mut().zip(own) {
            *most = to.saturating_sub(from).max(*most);
        }
    }
    few_enough(strips.iter().sum::<usize>().saturating_mul(count))?;
    let mut rows = Vec::with_capacity(count);
    let mut given: Vec<RunSection> = Vec::new();
    let mut held: Vec<Vec<usize>> = Vec::new();
    let mut sources: Vec<Vec<SectionCurve>> = Vec::new();
    for (section, o) in open.into_iter().enumerate() {
        cx.stop.check()?;
        let own = o.strips();
        let Open {
            mut placed,
            mut marks,
            from,
            turned,
        } = o;
        let mut pieces: Vec<(Piece, usize)> = placed.pieces.into_iter().zip(from).collect();
        if !runs {
            let mut all = Vec::with_capacity(strips.iter().sum());
            for (j, [from, to]) in own.into_iter().enumerate() {
                let j = if turned { inside.len() - j } else { j };
                let mut strip = pieces.get(from..to).ok_or_else(bad)?.to_vec();
                halve(&mut strip, *strips.get(j).ok_or_else(bad)?, rules);
                all.extend(strip);
            }
            pieces = all;
        }
        if turned {
            pieces = pieces
                .iter()
                .rev()
                .map(|(p, of)| (p.reversed(), *of))
                .collect();
            // Piece `j` now goes on from the one that went on from it, `n - j`.
            marks.reverse();
            marks.rotate_right(1);
        }
        placed.pieces = pieces.iter().map(|&(p, _)| p).collect();
        let of = pieces
            .iter()
            .map(|&(_, curve)| SectionCurve { section, curve });
        if runs {
            let pieces = nurbs::each(&placed, Ends::Apart)?;
            let joins = marks.iter().map(|m| !m.kept()).collect();
            given.push(RunSection { pieces, joins });
            sources.push(of.collect());
            let marks = marks.iter().enumerate().skip(1);
            let held_at = marks.filter(|(_, m)| matches!(m, Mark::Pinned(_)));
            held.push(held_at.map(|(i, _)| i).collect());
            continue;
        }
        rows.push(Row {
            curve: nurbs::open(&placed)?,
            sources: of.map(|s| vec![s]).collect(),
            plane: None,
            closed: 0.0,
        });
    }
    if runs {
        strips.clear();
        let made = strip_runs(&given, &held, false, zone, rules)?;
        if let (Some(runs), Some(held)) = (made.first(), held.first()) {
            let at = |i: &usize| runs.partition_point(|r| r.pieces.first() < Some(i));
            let mut from = 0;
            let to = held.iter().map(at).chain([runs.len()]);
            strips.extend(to.map(|to| to - core::mem::replace(&mut from, to)));
        }
        for (runs, of) in made.into_iter().zip(sources) {
            let sources = runs
                .iter()
                .map(|r| {
                    r.pieces
                        .iter()
                        .filter_map(|&i| of.get(i).copied())
                        .collect()
                })
                .collect();
            rows.push(Row {
                curve: whole(runs.into_iter().map(|r| r.curve), false, zone)?,
                sources,
                plane: None,
                closed: 0.0,
            });
        }
    }
    let mut named = vec![None; strips.iter().sum::<usize>() + 1];
    let mut joint = 0;
    let first = starts.first().copied();
    for (c, strip) in core::iter::once(first)
        .chain(inside.into_iter().map(Some))
        .zip(strips)
    {
        if let Some(x) = named.get_mut(joint) {
            *x = c;
        }
        joint += strip;
    }
    if let Some(x) = named.last_mut() {
        *x = ends.first().copied();
    }
    Ok((rows, named))
}

/// Cuts the `open` sections at the `connectors`, and gives those in the order the loft runs: at the
/// sections' starts, inside them and at their ends.
fn held(open: &mut [Open], connectors: &[Vec<SectionPoint>]) -> Result<[Vec<usize>; 3], LoftError> {
    if connectors.is_empty() {
        return Ok([const { Vec::new() }; 3]);
    }
    let drawn = open.iter().map(|o| (o.placed.pieces.as_slice(), false));
    let spots = spots(connectors, drawn)?;
    let total: Vec<f64> = open.iter().map(|o| stations(&o.placed.pieces).1).collect();
    let along: Vec<Vec<f64>> = (0..connectors.len())
        .map(|c| {
            let on = spots.iter().zip(open.iter().zip(&total));
            on.filter_map(|(s, (o, total))| {
                let along = s.get(c)?.along;
                Some(if o.turned { total - along } else { along })
            })
            .collect()
        })
        .collect();
    let same = one_or_two(&along, &vec![f64::INFINITY; open.len()])?;
    let order = along_open(&along, &total, &same)?;
    for (k, (o, on)) in open.iter_mut().zip(&spots).enumerate() {
        let cut = pinned(&o.placed.pieces, &o.marks, on, &same, false, k)?;
        let of = |&i: &usize| o.from.get(i).copied().unwrap_or(i);
        o.from = cut.from.iter().map(of).collect();
        (o.placed.pieces, o.marks) = (cut.pieces, cut.marks);
    }
    Ok(order)
}

pub(super) fn few_enough(count: usize) -> Result<(), LoftError> {
    if count > MAX_SECTION_CURVES {
        return Err(LoftError::Refused(LoftRefusal::TooManyCurves { count }));
    }
    Ok(())
}

/// Cuts the longest piece (the last of equal ones, by `rules`) in half until there are `most`.
pub(super) fn halve(pieces: &mut Vec<(Piece, usize)>, most: usize, rules: LoftRules) {
    while pieces.len() < most {
        let longest = rules.longest(pieces.iter().map(|(p, _)| p.length()));
        let Some((i, &(piece, from))) = longest.and_then(|i| Some((i, pieces.get(i)?))) else {
            return;
        };
        let (a, b) = piece.split(0.5);
        pieces.splice(i..=i, [(a, from), (b, from)]);
    }
}

/// Whether a section from `s` to `e` runs against the one before it: its ends lie nearer that
/// one's the other way round.
pub(super) fn runs_against([ps, pe]: [Point3; 2], [s, e]: [Point3; 2]) -> bool {
    s.distance(ps) + e.distance(pe) > s.distance(pe) + e.distance(ps)
}

/// A section's curves, each clamped and on `[0, 1]`, as they are turned round and restarted.
pub(super) struct Chain {
    pub(super) pieces: Vec<(NurbsCurve<3>, SectionCurve)>,
    /// The point the whole section is, if it is one.
    point: Option<Point3>,
    /// The middle of the area it encloses and the normal it goes round counter-clockwise, for
    /// a closed section in a plane.
    plane: Option<(Point3, Vec3)>,
    /// The full circle a section of one curve is, and whether it has been turned round since:
    /// it can be started anywhere exactly ([`Chain::restarted`]).
    circle: Option<(Circle, bool)>,
    /// The curves as given.
    sides: Arc<[PatchSide]>,
    /// Whether it has been turned round since.
    turned: bool,
    /// How far apart the ends of a circle drawn past a turn lie, which its form closes: at most a
    /// quarter of the resolution, and part of what the sheet states ([`LoftCertificate::through`]).
    /// Between the ends as evaluated, so to the rounding of their coordinates; far from the origin,
    /// where that is no longer small, the skin's own bound grows with it.
    closed: f64,
}

impl Chain {
    /// Section `section` of `sides`, given curve by curve as the caller matched them. The curves
    /// marked `narrow`, thinner than `zone` in every section, are left out ([`narrow`]); any other
    /// that is one, in a section that is not, is [`LoftRefusal::Degenerate`]: what the caller
    /// matched with it in another section has a length.
    fn new(
        section: usize,
        sides: &[PatchSide],
        zone: f64,
        narrow: &[bool],
    ) -> Result<Self, LoftError> {
        Self::read(section, sides, zone, Some(narrow))
    }

    /// Section `section` of `sides` for a loft that matches the sections itself
    /// ([`loft_open_space`](super::loft_open_space)): a curve that is one point within `zone`,
    /// in a section that is not, is no curve and is left out. Its ends are one place, so the
    /// section runs on from the curve before it to the one after, which meet within the
    /// resolution as any two curves end to end do; it has no column of the sheet and no face.
    /// The pin skins it as a strip of its own, narrower than the resolution (PF5494: a 3D
    /// sketch section's piece 1e-6 long); scx has no such face, two vertices within the
    /// resolution of each other being one.
    pub(super) fn matched_later(
        section: usize,
        sides: &[PatchSide],
        zone: f64,
    ) -> Result<Self, LoftError> {
        Self::read(section, sides, zone, None)
    }

    fn read(
        section: usize,
        sides: &[PatchSide],
        zone: f64,
        narrow: Option<&[bool]>,
    ) -> Result<Self, LoftError> {
        let refused = |r| LoftError::Refused(r);
        let circle = match sides {
            [
                PatchSide {
                    curve: Curve::Circle(c),
                    interval,
                },
            ] if goes_round(*interval) => Some((*c, false)),
            _ => None,
        };
        let mut closed = 0.0;
        let mut pieces = Vec::with_capacity(sides.len());
        for (curve, side) in sides.iter().enumerate() {
            // A full circle's knots stay at the exact quarters, as [`Chain::restarted`]'s do: carried
            // to an interval such as `[0.9, 0.9 + TAU]` and back they can miss them by a rounding,
            // and the wall to the next circle would be cut into slivers there.
            let form = match (&side.curve, circle) {
                (Curve::Circle(c), Some(_)) => {
                    let on = side.interval;
                    if on.length() > TAU {
                        closed = round_up(c.point(on.min()).distance(c.point(on.max())));
                    }
                    circle_form_within(c, on, zone / 4.0)
                }
                _ => skin_form(&side.curve, side.interval),
            }
            .map_err(|f| match f {
                FormFault::Nurbs(e) => LoftError::from(e),
                FormFault::Interval => refused(LoftRefusal::Form { section, curve }),
            })?;
            let finite = points_of(&form).iter().all(|p| p.is_finite())
                && form.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0));
            if !finite {
                return Err(refused(LoftRefusal::NotFinite { section }));
            }
            // Clamped, so that its first and last control points are its ends: they are compared
            // below, matched by and joined on.
            pieces.push((unit(&form.clamped()?)?, SectionCurve { section, curve }));
        }
        // Each curve ends where the next starts, within the resolution.
        let apart = |a: &NurbsCurve<3>, b: &NurbsCurve<3>| {
            end(a, End::End).distance(end(b, End::Start)) > zone
        };
        let gap = |pieces: &[(NurbsCurve<3>, SectionCurve)], round: bool| {
            let next = pieces
                .iter()
                .skip(1)
                .chain(pieces.first().filter(|_| round));
            let (_, at) =
                (pieces.iter().zip(next)).find_map(|(a, b)| apart(&a.0, &b.0).then_some(a))?;
            Some(refused(LoftRefusal::Gap {
                section,
                curve: at.curve,
            }))
        };
        if let Some(e) = gap(&pieces, false) {
            return Err(e);
        }
        let all: Vec<Point3> = pieces.iter().flat_map(|(c, _)| points_of(c)).collect();
        let point = one_point(&all, zone).then(|| mean(&all));
        // A closed section stays closed without the curves left out below, its last curve then
        // meeting its first within the resolution, or is refused.
        let round = point.is_none()
            && (pieces.first().zip(pieces.last())).is_some_and(|(a, b)| !apart(&b.0, &a.0));
        let short = |c: &NurbsCurve<3>| one_point(&points_of(c), zone);
        if let Some(narrow) = narrow.filter(|n| !n.is_empty()) {
            pieces.retain(|(_, of)| narrow.get(of.curve) != Some(&true));
            if let Some(e) = gap(&pieces, round) {
                return Err(e);
            }
        }
        if let (None, Some((_, at))) = (point, pieces.iter().find(|(c, _)| short(c))) {
            let segment = at.curve;
            if narrow.is_some() {
                return Err(refused(LoftRefusal::Degenerate { section, segment }));
            }
            // Left out ([`Chain::matched_later`]): the curves either side of each must then
            // meet within the resolution too, and one must be left.
            pieces.retain(|(c, _)| !short(c));
            if pieces.is_empty() {
                return Err(refused(LoftRefusal::Degenerate { section, segment }));
            }
            if let Some(e) = gap(&pieces, round) {
                return Err(e);
            }
        }
        Ok(Self {
            pieces,
            point,
            plane: None,
            circle,
            sides: sides.into(),
            turned: false,
            closed,
        })
    }

    /// The section that is one full circle started at its point nearest `at`, as exactly as
    /// it was given (its form begun there, PF1720); `None` for another section, or for `at`
    /// on the circle's axis (every point as near).
    fn restarted(
        &self,
        at: Point3,
    ) -> Result<Option<Vec<(NurbsCurve<3>, SectionCurve)>>, LoftError> {
        let (Some((c, turned)), [(_, source)]) = (self.circle, self.pieces.as_slice()) else {
            return Ok(None);
        };
        let from = match c.closest(at) {
            Closest::One(f) | Closest::Two([f, _]) => f.at,
            Closest::Every { .. } => return Ok(None),
        };
        let Some(turn) = Extent1d::new(from, from + TAU) else {
            return Ok(None);
        };
        let section = source.section;
        let form = circle_form(&c, turn).map_err(|f| match f {
            FormFault::Nurbs(e) => LoftError::from(e),
            FormFault::Interval => LoftError::Refused(LoftRefusal::Form {
                section,
                curve: source.curve,
            }),
        })?;
        // its knots fall at exact quarters, as every other full circle's (a form re-knotted
        // from the turned interval would miss them by a rounding, leaving sliver walls)
        let form = if turned {
            unit(&form.reversed())?
        } else {
            form
        };
        Ok(Some(vec![(form, *source)]))
    }

    /// The centre of the section that is one full circle, else its `middle`.
    fn centre(&self, middle: Point3) -> Point3 {
        self.circle.map_or(middle, |(c, _)| c.frame().origin())
    }

    /// The section's start or end.
    fn ends(&self, which: End) -> Point3 {
        let piece = match which {
            End::Start => self.pieces.first(),
            End::End => self.pieces.last(),
        };
        piece.map_or(Point3::ORIGIN, |(c, _)| end(c, which))
    }

    /// The plane of the closed section, if it lies in one within `zone`.
    fn area(&self, zone: f64) -> Result<Option<(Point3, Vec3)>, LoftError> {
        let (ring, middle, twice) = ring_area(self.pieces.iter().map(|(c, _)| c))?;
        let next = || ring.iter().zip(ring.iter().cycle().skip(1));
        let Some(n) = twice.normalized().map(Vec3::from) else {
            return Ok(None);
        };
        let flat = self.pieces.iter().all(|(c, _)| {
            points_of(c)
                .iter()
                .all(|&p| (p - middle).dot(n).abs() <= zone)
        });
        if !flat || twice.length() <= zone * zone {
            return Ok(None);
        }
        let shift = next().fold(Vec3::new(0.0, 0.0, 0.0), |s, (&p, &q)| {
            let (p, q) = (p - middle, q - middle);
            s + (p + q) * p.cross(q).dot(n)
        });
        Ok(Some((middle + shift / (3.0 * twice.length()), n)))
    }

    fn reverse(&mut self) {
        if let Some((_, turned)) = &mut self.circle {
            *turned = !*turned;
        }
        self.turned = !self.turned;
        self.pieces.reverse();
        for (c, _) in &mut self.pieces {
            *c = c.reversed();
        }
        if let Some((_, n)) = &mut self.plane {
            *n = -*n;
        }
    }

    /// How far the section lies from `before`: the sum of the distances at the start and the
    /// middle of each of its knot spans, each point against `before`'s curve at the same
    /// fraction of its domain (the pin's `align_section_loop`). A turned curve runs on its
    /// negated domain, so the parameters themselves are not comparable (PF1705).
    fn apart(&self, before: &Self) -> Result<f64, LoftError> {
        let mut sum = 0.0;
        for ((c, _), (b, _)) in self.pieces.iter().zip(&before.pieces) {
            let (dc, db) = (c.domain(), b.domain());
            let scale = (db.max() - db.min()) / (dc.max() - dc.min());
            for (p, q) in spans(c) {
                for t in [p, 0.5 * (p + q)] {
                    let here = Point3::from_array(c.point(t, Approach::Above)?);
                    let u = (db.min() + (t - dc.min()) * scale).clamp(db.min(), db.max());
                    sum += here.distance(Point3::from_array(b.point(u, Approach::Above)?));
                }
            }
        }
        Ok(sum)
    }

    /// The closed section at each other start it can have: the joints of its curves, or the
    /// knots inside the one curve it is.
    fn starts(&self, zone: f64) -> Result<Vec<Self>, LoftError> {
        let other = |pieces| Self {
            pieces,
            sides: Arc::clone(&self.sides),
            ..*self
        };
        if let [(c, source)] = self.pieces.as_slice() {
            let knots = spans(c).into_iter().skip(1);
            return knots
                .map(|(t, _)| {
                    let (head, tail) = c.split(t)?;
                    Ok(other(vec![(unit(&tail.joined(&head, zone)?)?, *source)]))
                })
                .collect();
        }
        Ok((1..self.pieces.len())
            .map(|start| {
                let mut pieces = self.pieces.clone();
                pieces.rotate_left(start);
                other(pieces)
            })
            .collect())
    }

    /// Its sides as its pieces run, none for a point.
    fn as_run(&self) -> Sides {
        let of = |&(_, s): &(_, SectionCurve)| self.sides.get(s.curve).cloned();
        let of: Option<Vec<PatchSide>> = self.pieces.iter().map(of).collect();
        Sides {
            of: of.filter(|_| self.point.is_none()).unwrap_or_default(),
            turned: self.turned,
        }
    }

    /// The section, `k` of those `columns` are of, as [`Chain::row`]: the pieces of one column
    /// together, and arcs in as many spans as the column has ([`super::sides`]).
    fn paired(
        self,
        k: usize,
        columns: &[Column],
        round: bool,
        zone: f64,
    ) -> Result<Row, LoftError> {
        let (mut curves, mut sources) = (Vec::new(), Vec::new());
        for column in columns {
            let own: Vec<_> = (column.pieces.iter())
                .filter_map(|&j| self.pieces.get(j))
                .collect();
            sources.push(own.iter().map(|p| p.1).collect());
            let (given, _) = own.first().ok_or(LoftError::Defect(LoftDefect::Matching))?;
            let on = column.on.get(k).and_then(Option::as_ref);
            curves.push(match on.map(|on| column.form(on)).transpose()?.flatten() {
                Some(form) if self.turned => unit(&form.reversed())?,
                Some(form) => form,
                None => given.clone(),
            });
        }
        self.joined(curves, sources, round, zone)
    }

    /// The section as one curve; a closed one ends at its start bit for bit.
    fn row(mut self, round: bool, zone: f64) -> Result<Row, LoftError> {
        let pieces = core::mem::take(&mut self.pieces).into_iter();
        let (curves, sources) = pieces.map(|(c, s)| (c, vec![s])).unzip();
        self.joined(curves, sources, round, zone)
    }

    /// The section of `curves`, each from its `sources`, as [`Chain::row`].
    fn joined(
        self,
        curves: Vec<NurbsCurve<3>>,
        sources: Vec<Vec<SectionCurve>>,
        round: bool,
        zone: f64,
    ) -> Result<Row, LoftError> {
        let mut curve = whole(curves, round && self.point.is_none(), zone)?;
        if let Some(p) = self.point {
            curve = moved(&curve, |_| Some(p))?;
        }
        Ok(Row {
            curve,
            sources,
            plane: self.plane,
            closed: self.closed,
        })
    }
}

/// The knot spans of `c`.
fn spans(c: &NurbsCurve<3>) -> Vec<(f64, f64)> {
    let at: Vec<f64> = c.knot_vector().breakpoints().map(|(t, _)| t).collect();
    at.iter().copied().zip(at.iter().copied().skip(1)).collect()
}

/// Turns each closed plane section to follow the one before it, and restarts it where `starts`
/// says ([module](self)).
///
/// A full circle has no joint, and starts where the way from the middle of the section before to
/// its start goes when that section's plane is turned onto the circle's by the least turn: of all
/// starts the one with the least sum of squared distances between two circles' points, their
/// centres one over the other. Its point nearest the start of the section before is another where the
/// circle is moved aside or tilted, and twists the wall, by half a turn for a circle far aside; the
/// loops of one section, of other radii, by other angles. The turn is the planes' alone, so
/// loops in one plane keep together.
///
/// Between two planes half a turn apart every line in them is the hinge of a least turn. The
/// circles then lie in one plane (else the second faces back and is turned round), and the hinge is
/// the line square to the way from one centre to the other: an arch stands on both without a
/// twist, and planes a little less than half a turn apart about that line have the same start.
fn turn(chains: &mut [Chain], starts: Starts, zone: f64) -> Result<(), LoftError> {
    for c in chains.iter_mut().filter(|c| c.point.is_none()) {
        c.plane = c.area(zone)?;
    }
    for k in 1..chains.len() {
        let (done, rest) = chains.split_at_mut(k);
        let (Some(before), Some(now)) = (done.last(), rest.first_mut()) else {
            continue;
        };
        let (Some((m0, n0)), Some((m, n))) = (before.plane, now.plane) else {
            continue;
        };
        let back = faces_back(n0, m0, n, m);
        if back {
            now.reverse();
        }
        // A section that is one closed curve has no joint to say where it starts: its seam is
        // where its curve was begun (a circle's frame), so it is started nearest the one
        // before on parallel sections too (PF1705; the pin turns a full circle after a full
        // circle the same way since #34340).
        let seam_only = now.pieces.len() == 1;
        if starts == Starts::Nearest && (back || seam_only || n0.cross(n).length() > PARALLEL) {
            // a full circle starts where the one before does about its own middle, exactly
            // (PF1720, PF7234); other sections at their joint or knot lying nearest
            let (c0, c) = (before.centre(m0), now.centre(m));
            let from = before.ends(End::Start) - c0;
            let to = now.plane.map_or(n, |(_, n)| n);
            let hinged = match (c - c0).normalized() {
                Some(way) if n0.dot(to) < 0.0 && n0.cross(to).length() <= PARALLEL => {
                    from - *way * (2.0 * way.dot(from))
                }
                _ => from,
            };
            let at = c + carried(hinged, n0, to);
            if let Some(pieces) = now.restarted(at)? {
                now.pieces = pieces;
                continue;
            }
            let mut best = now.apart(before)?;
            for other in now.starts(zone)? {
                let d = other.apart(before)?;
                if d < best {
                    best = d;
                    now.pieces = other.pieces;
                }
            }
        }
    }
    Ok(())
}

/// The sheet through the matched `rows`.
pub(super) fn sheet(
    rows: &[Row],
    round: bool,
    degree: usize,
    how: Option<Condition<'_>>,
    rules: LoftRules,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    let (body, mut walls, _) = written(
        &[(rows, round)],
        degree,
        how,
        None,
        None,
        &[],
        rules,
        budget,
        cx,
    )?;
    let faces = walls.pop().ok_or(LoftError::Defect(LoftDefect::Matching))?;
    Ok(Made { body, faces })
}

/// The solid swept through closed `sections` given curve by curve, of degree `degree` across
/// them, whose last section is its first started at one of its joints: the skin, open across
/// the sections as [`loft_sheet`]'s, closes on itself there, its last row's edges the first
/// row's (the pin's `sweep_stations` with `Ends::Joined`, whose open skin's end loops
/// `SmApiStitchIntoSolid` joins). The sections are turned and started as [`loft_sheet`]'s; the
/// last is then taken as the first started at that joint, exactly.
///
/// The work is [`loft_sheet`]'s, with one comparison of the last section's pieces with the
/// first's at each of its joints.
///
/// # Errors
///
/// As [`loft_sheet`] with no leaves, and [`LoftRefusal::NotJoined`] for fewer than three
/// sections, a section that is open or a point, a first section in no plane (its winding about
/// the way the sweep travels is read from its plane), or a last section that is not the first
/// started at one of its joints and running the same way within the resolution (decided before
/// the skin is made), or whose faces' cuts along the sections do not repeat at that joint.
pub(super) fn loft_joined(
    sections: &[Vec<PatchSide>],
    degree: usize,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    let mut budget = cx.budget();
    let not = || MakeError::from(LoftError::Refused(LoftRefusal::NotJoined));
    let (mut chains, _) = chains(sections, degree, [Leave::default(); 2], &mut budget, cx)?;
    let zone = cx.doc.resolution().zone().mm();
    let closed =
        |c: &Chain| c.point.is_none() && c.ends(End::Start).distance(c.ends(End::End)) <= zone;
    if chains.len() < 3 || !chains.iter().all(closed) {
        return Err(not());
    }
    // Wound as a capped loft's outer loop: the first section counter-clockwise about the way
    // the sweep travels from it, every section turned round together (`capped`'s rule), so
    // the closed skin faces out.
    let Some((_, n)) = chains.first().map(|c| c.area(zone)).transpose()?.flatten() else {
        return Err(not());
    };
    if let [a, b, ..] = &*chains
        && n.dot(middle_of(b) - middle_of(a)) < 0.0
    {
        for c in &mut chains {
            c.reverse();
        }
    }
    turn(&mut chains, Starts::Nearest, zone)?;
    let (Some(first), Some(last)) = (chains.first(), chains.last()) else {
        return Err(not());
    };
    let shift = restart(first, last, zone).ok_or_else(not)?;
    let mut pieces = first.pieces.clone();
    pieces.rotate_left(shift);
    // the last section's own curves stay its pieces' sources
    let sources: Vec<SectionCurve> = last.pieces.iter().map(|&(_, s)| s).collect();
    if let Some(last) = chains.last_mut() {
        last.pieces = pieces
            .into_iter()
            .zip(sources)
            .map(|((c, _), s)| (c, s))
            .collect();
    }
    let rows = chains
        .into_iter()
        .map(|c| c.row(true, zone))
        .collect::<Result<Vec<_>, _>>()?;
    let (body, mut walls, _) = written(
        &[(&rows, true)],
        degree,
        None,
        None,
        Some(shift),
        &[],
        LoftRules::as_saved(),
        &mut budget,
        cx,
    )?;
    let faces = walls.pop().ok_or(LoftError::Defect(LoftDefect::Matching))?;
    Ok(Made { body, faces })
}

/// The joint `s` of `first` at which `last` is `first` started: piece `k` of `last` is piece
/// `k + s` of `first` (round it), on the same knots, every control point within `zone` and
/// every weight within [`SAME_WEIGHTS`]. `None` where there is no such joint.
fn restart(first: &Chain, last: &Chain, zone: f64) -> Option<usize> {
    let m = first.pieces.len();
    if last.pieces.len() != m {
        return None;
    }
    let same = |a: &NurbsCurve<3>, b: &NurbsCurve<3>| {
        a.knot_vector() == b.knot_vector()
            && a.points().len() == b.points().len()
            && together(a.points(), b.points(), zone)
            && match (a.weights(), b.weights()) {
                (None, None) => true,
                (Some(p), Some(q)) => p
                    .iter()
                    .zip(q)
                    .all(|(x, y)| (x - y).abs() <= SAME_WEIGHTS * x),
                _ => false,
            }
    };
    (0..m).find(|&s| {
        last.pieces.iter().enumerate().all(|(k, (c, _))| {
            first
                .pieces
                .get((k + s) % m)
                .is_some_and(|(f, _)| same(c, f))
        })
    })
}

/// The columns of `us` (a closed skin's cuts along its sections, the domain's ends among
/// them) that `pieces` (a shift along the sections, in pieces of a joined loft's rows) moves
/// each on by: every cut moved on by `pieces`, round the domain, must be a cut, and every
/// column the width of the one it lands on.
///
/// # Errors
///
/// [`LoftRefusal::NotJoined`] where the cuts do not repeat so.
fn columns_on(us: &[f64], pieces: f64) -> Result<usize, MakeError> {
    let not = || MakeError::from(LoftError::Refused(LoftRefusal::NotJoined));
    let n = us.len().saturating_sub(1);
    let (Some(&lo), Some(&hi)) = (us.first(), us.last()) else {
        return Err(not());
    };
    let on = |u: f64| {
        let w = u + pieces;
        if w >= hi { w - (hi - lo) } else { w }
    };
    // exactly the same cut, a zero of either sign being the one zero
    let eq = |a: f64, b: f64| (a + 0.0).total_cmp(&(b + 0.0)).is_eq();
    let shift = us
        .iter()
        .take(n)
        .position(|&u| eq(u, on(lo)))
        .ok_or_else(not)?;
    for j in 0..n {
        let (Some(&u), Some(&to)) = (us.get(j), us.get((j + shift) % n)) else {
            return Err(not());
        };
        if !eq(on(u), to) {
            return Err(not());
        }
    }
    Ok(shift)
}

/// [`written`]'s body, each loop's walls, and the caps.
type Written = (Brep, Vec<LoftSheet>, [Option<FaceId>; 2]);

/// [`sheet`] through each loop's rows, written into one body; with `caps` a solid, the first
/// rows' and the last rows' plane caps (each a point of its plane and the cap's outward normal,
/// or none at a row that is a point), each one face bounded by every loop's row there, the
/// first loop's the outer one. With `joined`, the one loop's last row is its first started
/// that many pieces on ([`loft_joined`]): the skin closes across on it into a solid. With
/// `corners`, the skin is cut at those rows ([`loft_sheet_with_corners`]; free sheets only).
#[allow(clippy::too_many_arguments)] // (the writer's one entry for every sheet and solid)
fn written(
    loops: &[(&[Row], bool)],
    degree: usize,
    how: Option<Condition<'_>>,
    caps: Option<[Option<(Point3, Vec3)>; 2]>,
    joined: Option<usize>,
    corners: &[usize],
    rules: LoftRules,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Written, MakeError> {
    let mark = cx.scratch.owed_mark();
    let zone = cx.doc.resolution().zone().mm();
    // every loop's skin first: a refused one costs no assembly
    let mut skins = Vec::with_capacity(loops.len());
    for &(rows, round) in loops {
        let before = budget.used();
        let free = free_sheet(
            rows,
            round,
            degree,
            joined,
            squared_of(how),
            corners,
            matches!(how, Some(Condition::Round)),
            // A solid's free ends leave toward their neighbours where its chord-length net
            // goes behind an end plane (the pin's #29644; its sheets through closed plane sections take it too, PF6510).
            how.is_none() && caps.is_some(),
            rules,
            zone,
            budget,
            cx.stop,
        );
        cx.scratch.note_charged(budget.used() - before);
        let FreeSheet {
            wires,
            v,
            mut made,
            across,
            owed,
            doubt,
        } = free?;
        if let Some(owed) = owed {
            cx.scratch.owe(owed, None);
        }
        let mut off = Vec::new();
        match how {
            Some(Condition::Leaves(leaves)) => {
                cx.stop.check()?;
                let zone = cx.doc.resolution().zone().mm();
                let swell = Swell::AsAsked;
                // (a sheet's free wall is never made again)
                let turned = left(&wires, &v, &made, leaves, swell, false, zone, cx.stop)?;
                Left {
                    skin: made,
                    off,
                    ..
                } = turned;
            }
            // (skinned with its ends by `free_sheet`)
            Some(Condition::Square(..) | Condition::Round | Condition::Circles(_)) | None => {}
        }
        // Closing a circle drawn past its start moved its end. A skin knows the closed rows only, so
        // this is counted once the last one is made, whichever way that is.
        let closed = rows.iter().map(|r| r.closed).fold(0.0, f64::max);
        if closed > 0.0 {
            made.through = round_up(made.through + closed);
        }
        let mut points = points(&made.surface, [round, across], zone);
        let met = met_inside(&made.surface, rows, round, zone)?;
        let mut us = bounds(&made.surface, ParamAxis::U);
        // the sheet is cut at each joint where the sections meet, smooth there or not
        us.extend(met.iter().map(|&(u, _)| u));
        us.sort_by(f64::total_cmp);
        us.dedup_by(|a, b| a.total_cmp(b).is_eq());
        points.inner = met
            .iter()
            .filter_map(|&(u, p)| Some((us.iter().position(|x| x.total_cmp(&u).is_eq())?, p)))
            .collect();
        let mut vs = bounds(&made.surface, ParamAxis::V);
        // each corner's row, where the skin is cut whether or not its walls are seen to crease
        vs.extend(corners.iter().filter_map(|&k| v.get(k).copied()));
        vs.sort_by(f64::total_cmp);
        vs.dedup_by(|a, b| a.total_cmp(b).is_eq());
        let walls = Walls {
            skin: &made.surface,
            us: &us,
            stations: &v,
            points: points.rows.map(|p| p.is_some()),
        };
        let before = budget.used();
        let necks = if caps.is_some() {
            // A place inside one loop of an end is on its face only where no other loop is.
            let end = |r: Option<&Row>| r.and_then(|r| r.plane).map(|(_, n)| n);
            let faces = if loops.len() == 1 {
                [end(rows.first()), end(rows.last())]
            } else {
                [None, None]
            };
            let level = rows.iter().find_map(|r| end(Some(r)));
            crossing(&walls, &wires, faces, level, zone, budget, cx.stop)
        } else {
            crossing_alone(&walls, round, zone, budget, cx.stop)
        };
        cx.scratch.note_charged(budget.used() - before);
        let necks = necks?;
        if let Some(owed) = necks.owed {
            cx.scratch.owe(owed, None);
        }
        // One vertex is all that two lobes may share, and an end of each is a section.
        let held = !across && points.inner.is_empty() && points.columns == [None, None];
        if let (Some(&at), false) = (necks.at.first(), held) {
            return Err(LoftError::Refused(LoftRefusal::Pinched { at }).into());
        }
        // Only a single unbroken, ruled wall can be replaced. Keep the
        // skin's checks, sources and certificate whichever way it is written.
        if let Some(Condition::Circles(circles)) = how
            && rows.iter().all(|r| r.plane.is_some())
            && held
            && necks.at.is_empty()
            && us.len() == 2
            && vs.len() == 2
            && made.surface.degree(ParamAxis::V) == 1
        {
            let [first, last] = circles;
            let ([a, b], sense) = Ring::circles([first.circle, last.circle]);
            // The first circle starts where it was drawn, the last where it was matched to it. What
            // a turn leaves open its end moves by.
            let drawn = Some((first.start, first.open.max(last.open)));
            if let Some(side) = frustum((&a, &b), &made.surface, drawn, sense, zone, cx) {
                let (mut side, moved) = side?;
                let _ = note_owed(&mut side.body, cx.scratch, mark);
                let wall = LoftSheet {
                    faces: vec![SheetFace {
                        face: side.faces,
                        sources: sources(rows, made.surface.domain().x_min(), &us),
                    }],
                    certificate: LoftCertificate::plain(rows.len(), made.through, moved),
                    warnings: Vec::new(),
                };
                return Ok((side.body, vec![wall], [None, None]));
            }
        }
        skins.push(Cut {
            made,
            points,
            across,
            us,
            vs,
            necks: necks.at,
            off,
            doubt,
        });
    }
    let doc = *cx.doc;
    let mut asm = match (caps, joined) {
        (Some(_), _) | (None, Some(_)) => Assembly::new(&doc)?,
        (None, None) => Assembly::one_sheet(&doc)?,
    };
    let mut walls = Vec::with_capacity(loops.len());
    let mut edges = Vec::with_capacity(loops.len());
    for (&(rows, round), cut) in loops.iter().zip(skins) {
        let Cut {
            made,
            points,
            across,
            us,
            vs,
            necks,
            off,
            doubt,
        } = cut;
        let Skinned {
            surface, through, ..
        } = made;
        // A solid's walls whose nets turn back across the sections take the knots the plain
        // loft's do, which leave the surface as it is.
        // perf: a look at each wall's net, as the plain loft's (PF7906).
        let refined = match caps {
            Some(_) => refined_across(&surface, &us)?,
            None => None,
        };
        let surface = refined.unwrap_or(surface);
        let domain = surface.domain();
        let shift = match joined {
            Some(pieces) => columns_on(&us, pieces as f64)?,
            None => 0,
        };
        let mut pinches: Vec<(VertexId, Point3)> = Vec::new();
        let mut ends = [Vec::new(), Vec::new()];
        // Each lobe's faces, and how many of them a column has.
        let mut made: Vec<(usize, Vec<FaceId>)> = Vec::with_capacity(necks.len() + 1);
        let mut moved = 0.0_f64;
        for (k, lobe) in lobes(&surface, &necks)?.into_iter().enumerate() {
            moved = moved.max(lobe.moved);
            let on = lobe.skin.domain();
            let inside = |v: &f64| on.y_min() < *v && *v < on.y_max();
            let bands: Vec<f64> = core::iter::once(on.y_min())
                .chain(vs.iter().copied().filter(inside))
                .chain(core::iter::once(on.y_max()))
                .collect();
            let before = pinches.last().map(|&(v, _)| Tip::On(v));
            let cells = Grid {
                skin: &lobe.skin,
                us: &us,
                vs: &bands,
                round,
                across,
                shift,
                points: Points {
                    rows: [
                        before.or(points.rows[0]),
                        lobe.tip.map(Tip::At).or(points.rows[1]),
                    ],
                    columns: points.columns,
                    inner: points.inner.clone(),
                },
                flat: Flat::Sheet(zone),
                own_length: &[],
            }
            .write(&mut asm, cx)
            .map_err(|e| named(e, &surface, &us, zone))?;
            let [first, last] = cells.rows;
            if k == 0 {
                ends[0] = first;
            }
            ends[1] = last;
            if let Some(p) = lobe.tip {
                let v = cells.tips[1].ok_or(LoftError::Defect(LoftDefect::Matching))?;
                pinches.push((v, p));
            }
            made.push((bands.len() - 1, cells.faces));
        }
        let mut faces = Vec::new();
        for (j, u) in us.windows(2).enumerate() {
            let sources = sources(rows, domain.x_min(), u);
            let column = made
                .iter()
                .flat_map(|(n, faces)| faces.iter().skip(j * n).take(*n));
            faces.extend(column.map(|&face| SheetFace {
                face,
                sources: sources.clone(),
            }));
        }
        walls.push(LoftSheet {
            faces,
            certificate: LoftCertificate::plain(rows.len(), through, moved),
            warnings: pinches
                .iter()
                .map(pinched)
                .chain(off.iter().map(|d| d.warning(None)))
                .chain(doubt.as_ref().map(Doubt::warning))
                .collect(),
        });
        edges.push(ends);
    }
    let mut ends = [None, None];
    for (k, cap) in caps.into_iter().flatten().enumerate() {
        let row = loops.first().and_then(|(rows, _)| match k {
            0 => rows.first(),
            _ => rows.last(),
        });
        let (Some((origin, out)), Some(row)) = (cap, row) else {
            continue;
        };
        // The cap's x along the row's start, from the plane's point.
        let cap = Cap {
            origin,
            out,
            x: end(&row.curve, End::Start) - origin,
        };
        let rings: Vec<&[(EdgeId, Sense)]> = edges
            .iter()
            .filter_map(|e: &[Vec<(EdgeId, Sense)>; 2]| e.get(k).map(Vec::as_slice))
            .collect();
        if let Some(slot) = ends.get_mut(k) {
            *slot = Some(cap_face(&mut asm, cap, k != 0, &rings)?);
        }
    }
    let mut body = finish_solid(asm)?;
    // what its walls owe is the body's, whether or not the caller settles its scratch: its
    // warnings are read from the body
    let _ = note_owed(&mut body, cx.scratch, mark);
    Ok((body, walls, ends))
}

/// A loop's skin and where it is cut into faces.
struct Cut {
    made: Skinned<3>,
    points: Points,
    across: bool,
    us: Vec<f64>,
    vs: Vec<f64>,
    /// Where the whole wall is one point, and two lobes meet ([`crossing`]).
    necks: Vec<f64>,
    /// The ends it leaves off their angle.
    off: Vec<Drift>,
    /// What was seen against it.
    doubt: Option<Doubt>,
}

/// Where `surface` begins, is to be cut and ends along `axis`.
fn bounds(surface: &NurbsSurface<3>, axis: ParamAxis) -> Vec<f64> {
    let dom = surface.domain();
    let (a, b) = match axis {
        ParamAxis::U => (dom.x_min(), dom.x_max()),
        ParamAxis::V => (dom.y_min(), dom.y_max()),
    };
    core::iter::once(a)
        .chain(surface.cuts(axis))
        .chain(core::iter::once(b))
        .collect()
}

/// The faces of a capped loft through sections given curve by curve ([`loft_capped`],
/// [`loft_capped_loops`]).
#[derive(Debug, Clone, PartialEq)]
pub struct LoftCapped {
    /// The outer loop's walls, column after column, each traced to the sections' curves it
    /// covers.
    pub walls: Vec<SheetFace>,
    /// What is proved of the outer loop's skin.
    pub certificate: LoftCertificate,
    /// Each hole's walls and what is proved of its skin, in the sections' order of holes
    /// (their curves traced as the outer loop's, by section and curve within the hole).
    pub holes: Vec<LoftSheet>,
    /// The plane caps on the first and the last section; none at a section that is a point.
    pub caps: [Option<FaceId>; 2],
    /// As [`LoftSheet::warnings`], of every loop's walls; those of `holes` are here alone.
    pub warnings: Vec<Warning>,
}

impl crate::Record for LoftCapped {
    fn warnings(&self) -> &[Warning] {
        &self.warnings
    }
}

/// The solid lofted through closed `sections` given curve by curve, of degree `degree` across
/// them, capped by planes on the first and the last (the pin's skin primitive with `cap`, task
/// make-primitives slice 4): [`loft_capped_loops`] with no holes.
///
/// # Errors
///
/// As [`loft_capped_loops`].
pub fn loft_capped(
    sections: &[Vec<PatchSide>],
    degree: usize,
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftCapped>, MakeError> {
    rules.check()?;
    let loops: Vec<[&[PatchSide]; 1]> = sections.iter().map(|s| [s.as_slice()]).collect();
    loft_capped_loops(&loops, degree, rules, cx)
}

/// The solid lofted through `sections`, each its outer loop and then its holes given curve by
/// curve, of degree `degree` across them, capped by planes on the first and the last (the
/// pin's skin primitive through plane faces with holes, `create_skin_from_faces_traced`; task
/// make-primitives slices 4 and 6).
///
/// It is made by `rules`: [`LoftRules::for_new_loft`], or those stored with a loft made before.
/// [`LoftRules::weighted_spacing`] or [`LoftRules::curve_spacing`] spaces its sections,
/// [`LoftRules::cubic_ends`] is for its ends and [`LoftRules::whole_curves`] for sections drawn in
/// parts.
///
/// Each loop is lofted alone through its own curves in every section, as [`loft_sheet`] lofts
/// them with no leaves: an inside section need not lie in a plane (a closed wire in space).
/// Holes are paired by order: hole `k` of each section with hole `k` of the next. That is the
/// contract (the pin's): the caller orders them (the app pairs them by position before it
/// calls). The end sections must lie in planes, each loop of an end in the same one, and each
/// end is capped by one face of its plane bounded by all its loops; an end section that is a
/// point is not capped, the walls closing on it (no holes then). The outer loop is wound so
/// that its first section goes round counter-clockwise about the way the loft travels from
/// it, each hole the other way about its own; all of a loop's sections are turned round
/// together.
///
/// Each loop's walls are asked whether they cross as [`loft`](super::loft)'s are; where they come
/// down to one point between two sections turned half round to each other, the loft is two solids
/// that share a vertex there, warned of ([`LoftCapped::warnings`]).
///
/// Nothing proves that the walls of two loops stay apart between the sections: they are the
/// caller's to keep apart, as in the pin, and walls that meet leave no valid body.
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: each loop's [`loft_sheet`] refusals, and those of
/// [`loft`](super::loft) for walls that cross, shrink to a segment or turn over between the
/// sections or, with no holes, come back through an end; and, decided
/// before any skin is made, [`LoftRefusal::Loops`] for a section with no loops or not as many as
/// the first, [`LoftRefusal::CapOpen`] for a loop that is not closed, a last section that is
/// the first, or a section of a loop that is a point where there are holes,
/// [`LoftRefusal::CapOffPlane`] for an end section not in a plane or a hole not in its outer
/// loop's plane there, [`LoftRefusal::CapFlat`] for sections all in one plane (nothing to cap),
/// [`LoftRefusal::NoSide`] for an end whose neighbour is not off its plane, and
/// [`LoftRefusal::InsideOut`] for a last section that goes round the other way from the first
/// about the way the loft travels.
pub fn loft_capped_loops<L: AsRef<[S]>, S: AsRef<[PatchSide]>>(
    sections: &[L],
    degree: usize,
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftCapped>, MakeError> {
    rules.check()?;
    let mut budget = cx.budget();
    let refused = |r| MakeError::from(LoftError::Refused(r));
    let zone = cx.doc.resolution().zone().mm();
    let count = sections.first().map_or(0, |s| s.as_ref().len());
    for (section, s) in sections.iter().enumerate() {
        let n = s.as_ref().len();
        if n == 0 || n != count {
            return Err(refused(LoftRefusal::Loops { section, count: n }));
        }
    }
    let mut loops = Vec::with_capacity(count);
    for l in 0..count {
        let of: Vec<&[PatchSide]> = sections
            .iter()
            .filter_map(|s| s.as_ref().get(l).map(AsRef::as_ref))
            .collect();
        let (mut chains, _) = chains(&of, degree, [Leave::default(); 2], &mut budget, cx)?;
        if count > 1 && chains.iter().any(|c| c.point.is_some()) {
            return Err(refused(LoftRefusal::CapOpen));
        }
        capped(&mut chains, zone)?;
        if l > 0 {
            for c in &mut chains {
                c.reverse();
            }
        }
        loops.push(rows(
            chains,
            Starts::Nearest,
            rules,
            zone,
            &mut budget,
            cx.stop,
        )?);
    }
    let outer = loops.first().map_or(&[][..], |(r, _)| r.as_slice());
    let caps = cap_planes(outer)?;
    for (rows, _) in loops.iter().skip(1) {
        for (k, (cap, row)) in caps.iter().zip([rows.first(), rows.last()]).enumerate() {
            // every control point within the zone of the outer loop's cap plane: the hole's
            // curve, in their hull, too
            let on = match (cap, row) {
                (Some((m, n)), Some(row)) => points_of(&row.curve)
                    .iter()
                    .all(|&q| (q - *m).dot(*n).abs() <= zone),
                _ => false,
            };
            if !on {
                let end = if k == 0 { End::Start } else { End::End };
                return Err(refused(LoftRefusal::CapOffPlane { end }));
            }
        }
    }
    let of: Vec<(&[Row], bool)> = loops
        .iter()
        .map(|(r, round)| (r.as_slice(), *round))
        .collect();
    let (body, mut walls, caps) = written(
        &of,
        degree,
        None,
        Some(caps),
        None,
        &[],
        rules,
        &mut budget,
        cx,
    )?;
    let mut holes = walls.split_off(1.min(walls.len()));
    let outer = walls.pop().ok_or(LoftError::Defect(LoftDefect::Matching))?;
    let mut warnings = outer.warnings;
    for hole in &mut holes {
        warnings.append(&mut hole.warnings);
    }
    Ok(Made {
        body,
        faces: LoftCapped {
            walls: outer.faces,
            certificate: outer.certificate,
            holes,
            caps,
            warnings,
        },
    })
}

/// The middle of a chain's control points, or the point it is.
fn middle_of(c: &Chain) -> Point3 {
    c.point.unwrap_or_else(|| {
        let all: Vec<Point3> = c.pieces.iter().flat_map(|(c, _)| points_of(c)).collect();
        mean(&all)
    })
}

/// Points round the closed loop of `curves`, their mean, and twice the area of the polygon through
/// them, a vector along the axis it goes round counter-clockwise.
pub(super) fn ring_area<'a>(
    curves: impl Iterator<Item = &'a NurbsCurve<3>>,
) -> Result<(Vec<Point3>, Point3, Vec3), LoftError> {
    let mut ring = Vec::new();
    for c in curves {
        for (a, b) in spans(c) {
            for k in 0..SPAN_SAMPLES {
                let t = a + (b - a) * (k as f64 / SPAN_SAMPLES as f64);
                ring.push(Point3::from_array(c.point(t, Approach::Above)?));
            }
        }
    }
    let middle = mean(&ring);
    let twice = ring
        .iter()
        .zip(ring.iter().cycle().skip(1))
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, (&p, &q)| {
            s + (p - middle).cross(q - middle)
        });
    Ok((ring, middle, twice))
}

/// [`loft_capped`]'s refusals, decided on the sections before any skin, and the winding: every
/// chain turned round when the first goes round clockwise about the way the loft travels.
fn capped(chains: &mut [Chain], zone: f64) -> Result<(), LoftError> {
    let refused = |r| LoftError::Refused(r);
    for c in chains.iter() {
        if c.point.is_none() && c.ends(End::Start).distance(c.ends(End::End)) > zone {
            return Err(refused(LoftRefusal::CapOpen));
        }
    }
    let (Some(first), Some(last)) = (chains.first(), chains.last()) else {
        return Err(refused(LoftRefusal::TooFewSections { count: 0 }));
    };
    let same = first.pieces.len() == last.pieces.len()
        && first
            .pieces
            .iter()
            .zip(&last.pieces)
            .all(|((a, _), (b, _))| {
                let (p, q) = (points_of(a), points_of(b));
                p.len() == q.len() && p.iter().zip(&q).all(|(p, q)| p.distance(*q) <= zone)
            });
    if same && first.point.is_none() {
        return Err(refused(LoftRefusal::CapOpen));
    }
    let mut planes = Vec::with_capacity(chains.len());
    for (k, c) in chains.iter().enumerate() {
        let plane = match c.point {
            Some(_) => None,
            None => c.area(zone)?,
        };
        let end = if k == 0 {
            Some(End::Start)
        } else if k + 1 == chains.len() {
            Some(End::End)
        } else {
            None
        };
        if let (Some(end), None, None) = (end, c.point, plane) {
            return Err(refused(LoftRefusal::CapOffPlane { end }));
        }
        planes.push(plane);
    }
    // Every section, points too, in the first capped end's plane: nothing to cap.
    let base = planes.iter().flatten().next().copied();
    if let Some((m0, n0)) = base {
        let flat = chains.iter().zip(&planes).all(|(c, p)| {
            let along = p.is_none_or(|(_, n)| n0.cross(n).length() <= PARALLEL);
            let off = c
                .pieces
                .iter()
                .flat_map(|(c, _)| points_of(c))
                .chain(c.point)
                .all(|q| (q - m0).dot(n0).abs() <= zone);
            along && off
        });
        if flat {
            return Err(refused(LoftRefusal::CapFlat));
        }
    }
    if let ([a, b, ..], Some(Some((_, n)))) = (&*chains, planes.first()) {
        let travel = middle_of(b) - middle_of(a);
        if n.dot(travel) < 0.0 {
            for c in chains.iter_mut() {
                c.reverse();
            }
        }
    }
    Ok(())
}

/// The outward caps of the turned rows: the first's plane against the way the loft travels from
/// it, the last's along the way it arrives; none at a row that is a point.
fn cap_planes(rows: &[Row]) -> Result<[Option<(Point3, Vec3)>; 2], LoftError> {
    let middle = |r: &Row| mean(&points_of(&r.curve));
    let count = rows.len();
    let mut out = [None, None];
    for (k, (at, from, end)) in [
        (0, 1, End::Start),
        (count.saturating_sub(1), count.saturating_sub(2), End::End),
    ]
    .into_iter()
    .enumerate()
    {
        let (Some(row), Some(other)) = (rows.get(at), rows.get(from)) else {
            return Err(LoftError::Defect(LoftDefect::Matching));
        };
        let Some((m, n)) = row.plane else {
            continue;
        };
        let travel = if end == End::Start {
            middle(other) - m
        } else {
            m - middle(other)
        };
        let along = n.dot(travel);
        if along.is_nan() || along == 0.0 {
            return Err(LoftError::Refused(LoftRefusal::NoSide { end }));
        }
        if along < 0.0 {
            // the first is wound with the travel, so this one goes round the other way
            return Err(LoftError::Refused(LoftRefusal::InsideOut));
        }
        if let Some(slot) = out.get_mut(k) {
            *slot = Some((m, if end == End::Start { -n } else { n }));
        }
    }
    Ok(out)
}

/// The sheet through the matched `rows` with no end condition, as [`sheet`] conditions it.
pub(super) struct FreeSheet {
    /// The rows as compatible curves.
    pub(super) wires: CompatibleCurves<3>,
    /// Their parameters across the sheet.
    pub(super) v: Vec<f64>,
    /// The skin; its bound is from the rows, without what closing them moved ([`Row::closed`]).
    pub(super) made: Skinned<3>,
    /// Whether the last row is the first, the sheet closing across them.
    across: bool,
    /// What the choice of `v` owes.
    owed: Option<Owed>,
    /// What was seen against the skin.
    doubt: Option<Doubt>,
}

/// The free sheet [`loft_sheet`] through `sections` at `degree` conditions with leaves, and the
/// points `at` in space, each a section's index and a point of it (a curve and the fraction of
/// its parameter interval).
///
/// # Errors
///
/// As [`loft_sheet`] with no leaves; [`LoftRefusal::PointOffSection`] for a point whose curve is
/// not there or whose fraction is not in `[0, 1]`.
pub(super) fn free_sheet_of(
    sections: &[Vec<PatchSide>],
    degree: usize,
    at: [(usize, SectionPoint); 2],
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<(FreeSheet, [Point3; 2]), MakeError> {
    let mut budget = cx.budget();
    let (chains, _) = chains(sections, degree, [Leave::default(); 2], &mut budget, cx)?;
    let foot = |(section, p): (usize, SectionPoint)| -> Result<Point3, LoftError> {
        let off = || LoftError::Refused(LoftRefusal::PointOffSection { section });
        let given = sections.get(section).map_or(0, Vec::len);
        if p.segment >= given || !(0.0..=1.0).contains(&p.fraction) {
            return Err(off());
        }
        // A curve left out, one point, is where the one after it starts, or the last one ends.
        let pieces = chains.get(section).map_or(&[][..], |c| &c.pieces);
        let (curve, fraction) = match pieces.iter().find(|(_, of)| of.curve >= p.segment) {
            Some((c, of)) if of.curve == p.segment => (c, p.fraction),
            Some((c, _)) => (c, 0.0),
            None => (&pieces.last().ok_or_else(off)?.0, 1.0),
        };
        Ok(Point3::from_array(curve.point(fraction, Approach::Above)?))
    };
    let feet = [foot(at[0])?, foot(at[1])?];
    let zone = cx.doc.resolution().zone().mm();
    // The sheet the leaves condition: starts kept, as `loft_sheet` under leaves.
    let (rows, round) = rows(chains, Starts::Kept, rules, zone, &mut budget, cx.stop)?;
    Ok((
        free_sheet(
            &rows,
            round,
            degree,
            None,
            None,
            &[],
            false,
            false,
            rules,
            zone,
            &mut budget,
            cx.stop,
        )?,
        feet,
    ))
}

/// The square ends of a [`Condition`], if it is one.
fn squared_of(how: Option<Condition<'_>>) -> Option<([LoftEnd; 2], [Option<Vec3>; 2])> {
    match how {
        Some(Condition::Square(ends, normals)) => Some((ends, normals)),
        Some(Condition::Leaves(_) | Condition::Round | Condition::Circles(_)) | None => None,
    }
}

/// [`FreeSheet`] through `rows` of degree `degree` across them (or one less than their count);
/// with `square`, the skin leaves and reaches its end rows by those ends instead
/// ([`skin_between`], of its own degree), on the same parameters; with `corners` (free ends,
/// cubic), the skin of each piece between those rows on its own, the corner's parameter a knot
/// of full multiplicity ([`loft_sheet_with_corners`]). With `chord_ends` its free ends may leave toward their neighbours and the wall be made again
/// ([`FreeEnds`]).
#[allow(clippy::too_many_arguments)] // (each way a free sheet is conditioned, its own)
fn free_sheet(
    rows: &[Row],
    round: bool,
    degree: usize,
    joined: Option<usize>,
    square: Option<([LoftEnd; 2], [Option<Vec3>; 2])>,
    corners: &[usize],
    closing: bool,
    chord_ends: bool,
    rules: LoftRules,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FreeSheet, MakeError> {
    let refused = |r| MakeError::from(LoftError::Refused(r));
    let mut curves = wires(rows, zone)?;
    if round {
        same_seam(&curves)?;
    }
    let mut wires = CompatibleCurves::from_curves(&curves).map_err(LoftError::from)?;
    // A sheet whose last section is its first closes across them; a joined one's last row is
    // its first started at another joint, made so by `joined_rows`.
    let across = joined.is_some() || (rows.len() > 2 && returns(&wires, zone));
    if let (true, Some(&section)) = (across, corners.first()) {
        return Err(refused(LoftRefusal::Corner { section }));
    }
    if across && joined.is_none() {
        if let [first, .., last] = curves.as_mut_slice() {
            last.clone_from(first);
        }
        wires = CompatibleCurves::from_curves(&curves).map_err(LoftError::from)?;
    }
    let columns = wires.knot_vector().point_count();
    let net = Net::new(wires.count(), columns, wires.points().to_vec()).map_err(LoftError::from)?;
    for (section, (a, b)) in net.rows().zip(net.rows().skip(1)).enumerate() {
        if together(a, b, zone) {
            return Err(refused(LoftRefusal::SectionsTogether {
                section: section + 1,
            }));
        }
    }
    // A sweep's sheet closing across its rows (its last row the first, bit for bit) is
    // skinned round them, as smooth across that seam as across its other rows
    // (`Skin::Closed`; [`loft_sheet_round`], PF3568): an open skin through a ring meets itself
    // at an angle there, which a sweep round a smooth closed path does not.
    let free = if closing && across && joined.is_none() {
        Skin::Closed { coincidence: zone }
    } else {
        Skin::Open {
            start: Edge::Point,
            end: Edge::Point,
        }
    };
    stop.check()?;
    // (the walls made again are cubic: only for a caller that lets them be)
    let cubic = degree >= MAX_DEGREE;
    let degree = degree.min(rows.len() - 1);
    let planes = planes(rows, round);
    let drafts = match square {
        Some((ends, normals)) if !across => {
            drafted_ends(rows, &curves, ends, normals, round, zone)?
        }
        _ => [None, None],
    };
    let chord_ends = chord_ends && !across && square.is_none() && corners.is_empty();
    // A surface loft, and one with corners, keep the spacing by the control points.
    let rules = rules.with_curve_spacing(rules.curve_spacing && chord_ends);
    if let Some(even) = even(&wires, planes.as_deref(), round, rules)? {
        wires = even;
    }
    let mut leave = |v: &[f64], ends: [bool; 2], degree| skin_chord_ends(&wires, v, ends, degree);
    let ((v, made, owed), doubt) = skinned(
        &wires,
        planes.as_deref(),
        round,
        rules,
        zone,
        |v| match square {
            None if !corners.is_empty() => skin_between(
                [None, None],
                [LoftEnd::Free; 2],
                [None, None],
                &wires,
                v,
                corners,
                rules,
                zone,
            ),
            Some((ends, normals)) => skin_between(
                normals,
                ends,
                drafts.each_ref().map(Option::as_ref),
                &wires,
                v,
                &[],
                rules,
                zone,
            ),
            None => Ok(skin(&wires, v, degree, &free)?),
        },
        chord_ends.then_some(FreeEnds {
            leave: &mut leave,
            degree,
            look: true,
            cubic,
        }),
        budget,
        stop,
    )?;
    Ok(FreeSheet {
        wires,
        v,
        made,
        across,
        owed,
        doubt,
    })
}

/// The drafted ends of `ends` as their riders take them ([`DraftEnd`]): each end row's curve
/// (`curves`, the rows written on their own knots) and its pieces placed in the plane of its
/// unit normal `normals` ([`placed_row`]); `None` at an end that is not drafted.
///
/// # Errors
///
/// [`LoftRefusal::DraftNotExact`] for a drafted end on open sections ([`DraftMiss::Open`]: a
/// draft is outward from a loop's inside), and as [`placed_row`].
fn drafted_ends(
    rows: &[Row],
    curves: &[NurbsCurve<3>],
    ends: [LoftEnd; 2],
    normals: [Option<Vec3>; 2],
    round: bool,
    zone: f64,
) -> Result<[Option<DraftEnd>; 2], LoftError> {
    let last = rows.len().saturating_sub(1);
    let mut out = [None, None];
    for (i, ((slot, end), (e, normal))) in out
        .iter_mut()
        .zip([End::Start, End::End])
        .zip(ends.into_iter().zip(normals))
        .enumerate()
    {
        if e.draft().is_none() {
            continue;
        }
        if !round {
            return Err(LoftError::Refused(LoftRefusal::DraftNotExact {
                end,
                why: DraftMiss::Open,
            }));
        }
        let k = if i == 0 { 0 } else { last };
        let defect = || LoftError::Defect(LoftDefect::Matching);
        let (row, curve) = rows.get(k).zip(curves.get(k)).ok_or_else(defect)?;
        let normal = normal.ok_or_else(defect)?;
        *slot = Some(DraftEnd {
            placed: placed_row(end, k, row, normal, zone)?,
            curve: curve.clone(),
        });
    }
    Ok(out)
}

/// A closed end row's pieces in the plane through it square to `normal`, as a solid loft's
/// section is placed: piece `j` of the row (its curve over `[j, j + 1]`) read as the segments
/// it is ([`edge_segments`]: a line or a circle arc proved within `zone`, never fitted, else the
/// free-form segments of its spans), each from where the one before ended. The drafted end's
/// rider reads them by type, or as [`Segment::exact_form`] proves them
/// ([`draft`](super::draft)).
///
/// # Errors
///
/// [`LoftRefusal::DraftNotExact`] with [`DraftMiss::NotLineOrArc`] for a piece read as no
/// segment, and those of [`pieces_in`].
fn placed_row(
    end: End,
    section: usize,
    row: &Row,
    normal: Vec3,
    zone: f64,
) -> Result<Placed, LoftError> {
    let defect = || LoftError::Defect(LoftDefect::Matching);
    let origin = row
        .plane
        .map_or_else(|| super::runs::end(&row.curve, End::Start), |(m, _)| m);
    let frame =
        Frame::toward_first(origin, normal, &[Vec3::X, Vec3::Y, Vec3::Z]).ok_or_else(defect)?;
    let curve = Curve::Nurbs(Arc::new(row.curve.clone()));
    let local = |t: f64| {
        let d = curve.point(t) - frame.origin();
        Point2::new(d.dot(*frame.x()), d.dot(*frame.y()))
    };
    let count = row.sources.len();
    let mut segments = Vec::with_capacity(count);
    let mut from = local(0.0);
    for j in 0..count {
        let (a, b) = (j as f64, (j + 1) as f64);
        let extent = Extent1d::new(a, b).ok_or_else(defect)?;
        // the loop closes on its first point
        let to = if j + 1 == count { local(0.0) } else { local(b) };
        let read = edge_segments(&curve, extent, &frame, [from, to], zone).ok_or(
            LoftError::Refused(LoftRefusal::DraftNotExact {
                end,
                why: DraftMiss::NotLineOrArc,
            }),
        )?;
        segments.extend(read);
        from = to;
    }
    Ok(Placed {
        origin: frame.origin(),
        a: *frame.x(),
        s: *frame.y(),
        n: *frame.z(),
        pieces: pieces_in(section, &frame, &segments, *frame.x(), *frame.y())?,
    })
}

/// The rows' curves. A section that is a point is the curve of the section beside it with
/// every control point there (as the solid loft's apex), so that the sheet's lines across run
/// straight to it whatever that section's knots and weights.
fn wires(rows: &[Row], zone: f64) -> Result<Vec<NurbsCurve<3>>, LoftError> {
    let dot = |r: &Row| {
        let at = points_of(&r.curve);
        one_point(&at, zone).then(|| mean(&at))
    };
    let count = rows.len();
    let mut out = Vec::with_capacity(count);
    for (section, r) in rows.iter().enumerate() {
        let beside = match section {
            0 => rows.get(1),
            k => rows.get(k - 1),
        };
        out.push(match (dot(r), beside) {
            (Some(_), _) if section != 0 && section + 1 != count => {
                let segment = 0;
                return Err(LoftError::Refused(LoftRefusal::Degenerate {
                    section,
                    segment,
                }));
            }
            (Some(p), Some(b)) => moved(&b.curve, |_| Some(p))?,
            _ => r.curve.clone(),
        });
    }
    Ok(out)
}

/// The curves the column over `u` covers: piece `j` of a section is over `[lo + j, lo + j + 1]`,
/// `lo` the start of the skin's domain across the sections (as [`met_inside`] reads the
/// joints). A turned loop (a hole of [`loft_capped_loops`], a section facing back) runs on
/// its negated domain, its pieces from `-1` (PF1787).
fn sources(rows: &[Row], lo: f64, u: &[f64]) -> Vec<SectionCurve> {
    let &[a, b] = u else { return Vec::new() };
    let (a, b) = (a - lo, b - lo);
    let mut out: Vec<SectionCurve> = rows
        .iter()
        .flat_map(|r| r.sources.iter().enumerate())
        .filter(|&(j, _)| (j as f64) < b && a < (j + 1) as f64)
        .flat_map(|(_, s)| s)
        .copied()
        .collect();
    out.sort_unstable();
    // Both halves of a piece cut to match are one curve.
    out.dedup();
    out
}

/// The closed sections' planes for [`skinned`]; none unless every section is closed and in a
/// plane, or a point.
fn planes(rows: &[Row], round: bool) -> Option<Vec<SectionPlane>> {
    rows.iter()
        .map(|r| {
            if let Some((p, n)) = r.plane {
                return Some((p, Some(n)));
            }
            let at = points_of(&r.curve);
            let first = *at.first()?;
            (round && at.iter().all(|&p| p == first)).then_some((first, None))
        })
        .collect()
}

/// Refuses closed sections whose weights change round them by unlike factors: the skin's first
/// and last column are one curve at one parameter only when the factor is one number.
fn same_seam(wires: &[NurbsCurve<3>]) -> Result<(), LoftError> {
    let factor = |c: &NurbsCurve<3>| {
        c.weights()
            .and_then(|w| Some(w.last()? / w.first()?))
            .unwrap_or(1.0)
    };
    let first = wires.first().map_or(1.0, factor);
    let unlike = |c: &NurbsCurve<3>| (factor(c) - first).abs() > SAME_WEIGHTS * first;
    match wires.iter().position(unlike) {
        Some(section) => Err(LoftError::Refused(LoftRefusal::Seam { section })),
        None => Ok(()),
    }
}

/// Whether two rows of control points are one within `zone`.
fn together(a: &[[f64; 3]], b: &[[f64; 3]], zone: f64) -> bool {
    a.iter()
        .zip(b)
        .all(|(&p, &q)| Point3::from_array(p).distance(Point3::from_array(q)) <= zone)
}

/// Whether the last curve is the first: its control points and, up to rounding, its weights.
pub(super) fn returns(wires: &CompatibleCurves<3>, zone: f64) -> bool {
    let n = wires.knot_vector().point_count();
    let ends = |all: usize| (0..n).zip(all - n..all);
    let points = wires.points();
    let same = |(i, j): (usize, usize)| {
        let (p, q) = (points.get(i), points.get(j));
        p.zip(q).is_some_and(|(&p, &q)| together(&[p], &[q], zone))
    };
    ends(points.len()).all(same)
        && wires.weights().is_none_or(|w| {
            ends(w.len()).all(|(i, j)| {
                let pair = w.get(i).zip(w.get(j));
                pair.is_some_and(|(a, b)| (a - b).abs() <= SAME_WEIGHTS * a)
            })
        })
}

/// The sides of the skin that are points: none round it or across it where it closes.
pub(super) fn points(s: &NurbsSurface<3>, [round, across]: [bool; 2], zone: f64) -> Points {
    let net = s.points();
    let at = |side: Vec<Point3>| one_point(&side, zone).then(|| mean(&side));
    let row = |j: usize| {
        at(net
            .column(j)
            .into_iter()
            .flatten()
            .copied()
            .map(Point3::from_array)
            .collect())
    };
    let column = |i: usize| {
        at(net
            .row(i)
            .into_iter()
            .flatten()
            .copied()
            .map(Point3::from_array)
            .collect())
    };
    let open = |i: usize| if round { None } else { column(i) };
    let end = |j: usize| if across { None } else { row(j) };
    Points {
        rows: [end(0), end(net.ncols() - 1)].map(|p| p.map(Tip::At)),
        columns: [open(0), open(net.nrows() - 1)],
        inner: Vec::new(),
    }
}

/// The joints of the sections' curves where every section passes through one point, as `u`
/// with the point: the skin is collapsed on a point there, and the sheet is split there into
/// faces that meet at that vertex only, as the pin's skin splits it (PF946). A closed skin's
/// seam is a joint too; an open skin's ends are [`points`]'.
fn met_inside(
    s: &NurbsSurface<3>,
    rows: &[Row],
    round: bool,
    zone: f64,
) -> Result<Vec<(f64, Point3)>, LoftError> {
    let pieces = rows.first().map_or(0, |r| r.sources.len());
    let first = usize::from(!round);
    let mut met = Vec::new();
    for j in first..pieces {
        let u = s.domain().x_min() + j as f64;
        if let Some(p) = met_at(s, u, zone)? {
            met.push((u, p));
        }
    }
    Ok(met)
}
