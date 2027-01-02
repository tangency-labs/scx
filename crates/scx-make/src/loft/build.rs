// Derived from solidcore `solidcore/crates/solidcore-ops/src/sweep.rs` (the loft's
// `skin_ends`) at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Sweeps: planar faces, extrusion (straight or
// drafted), revolution, sweep along a path, loft through sections or to a point, the sweep
// of a profile placed at stations, the screw sweep of a thread or coil, and curves
// projected onto or sectioning a face (named by its record index through the body's
// [`Order`]). Profiles, paths and sections are lists of [`Curve`]s; each sweep returns a
// new body.
// Changes: the skin is CN4's `skin` with the square ends held as derivative polygons on the
// rows' weights (the pin's skin took them homogeneous); the body is written with its walls'
// pcurves known, one wall per matched segment, instead of read back from a skin face.
// Errors are typed.

//! [`loft`]: the solid through planar sections (research 75 §4, task MK10).
//!
//! The sections are matched one to one ([`section`](super::section)), written as curves of
//! one form ([`nurbs`](super::nurbs)) and skinned by CN4's
//! [`skin`](scx_nurbs_surface::skin::skin) at parameters across them (their chord
//! lengths, or their planes' heights where [`slab`](super::slab) takes those), of degree
//! `min(3, sections - 1 + square ends)` across them. Each matched segment `j` bounds the wall
//! that is the skin over `u` in `[j, j + 1]`; the first and last sections are closed by plane
//! caps.
//!
//! **Faces at the skin's creases (#24630).** A wall is cut into faces where the skin creases
//! inside it: at a knot of full multiplicity that is a joint of some section (a slot's half
//! circle is two conic spans) and where the sections' joints do not match, so the skin is not
//! G1 across it ([`creased_at`], test 4 of the surface check, the pin's
//! `create_faces_from_surface`, which splits its skin at the knots where it is at most G1). A
//! knot every section is smooth across in the same way (a circle's quarter joints, in every
//! circle loft) keeps its wall whole. Each face carries its wall's sources. A wall is cut too
//! where every section touches one point inside it ([`touches`](super::touches), PF3286).
//!
//! **A net that turns back across the sections (#23853, #24630).** Where a face's control
//! net turns back on itself along or across the sections though the skin runs on (sections
//! that widen by a jump; an interior row between crossing shapes, an upright ellipse, a flat
//! slot and another upright ellipse, made of the sections with weights of both signs), every
//! span across the sections is halved by knot insertion, at most [`REFINE_ACROSS`] times, while
//! one does ([`refined_across`], the pin's `refined_across_sections` and `net_turns_back`). Knot
//! insertion keeps the surface and brings the net to it; the surface check then reads the
//! refined net with no tolerance changed. Each face's net is read as the face is cut, so a
//! turn only where two faces meet is not refined.
//!
//! **Ends.** A [`LoftEnd::Square`] end leaves its section square to the section's plane, the
//! pin's `skin_ends`: each control point's boundary derivative is `weight L / dv` along the
//! plane's normal, `L` the mean of `|Q - P|` over the row's distinct points (one length for the
//! section, as a [`LoftEnd::Drafted`] end's, whatever its seam), `Q` the neighbouring section's
//! control point, `dv` the parameter step to it, turned toward the neighbour at the start and
//! away from the one before at the end. Each point's own `|Q - P|` would make the wall crease
//! across the section's knots. The skin holds them on the rows' weights ([`Edge::Held`]), so a
//! rational row's boundary derivative is that field exactly.
//!
//! **Which way round.** The loft is taken to run from its first section toward the second. Where
//! that step runs against the rest of it (a dish, its first section at the bottom of the hollow in
//! its end), the walls and caps come out inside out, which the body's orientation check finds.
//! [`loft`] then makes it once more the other way round ([`Way::Back`]). The sections and the skin
//! through them, its ends' leaves ([`Leave`]) included, are the same, so only a loft that had no
//! body costs more. The pin turns no loft round: it returns the ones that are inside out.
//!
//! **To a point.** [`loft_to_point`] runs on from the last section to an apex, taken as one
//! more section collapsed onto it (the pin's `loft_to_point_through`, task `CO32b`): its row
//! is the last section's curve with every control point on the apex, its weights kept. Each
//! wall closes there on a collapsed edge, and there is no end cap. From one section the skin
//! is of degree 1 across, so every wall is the exact cone or pyramid face on its segment.

use core::ops::Range;

use std::borrow::Cow;

use scx_brep::op::{Cx, Mm, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::eft::{two_prod, two_sum};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, norm3_upper, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::CompatibleCurves;
use scx_nurbs::fit::End as Held;
use scx_nurbs::fit::averaging_repeated;
use scx_nurbs_surface::fit::Edge;
use scx_nurbs_surface::fit::SurfaceFitError;
use scx_nurbs_surface::skin::{
    Across, Joint, Skin, SkinError, Skinned, skin, skin_cornered, skin_joined, skin_open_on,
};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::certificate::{Node, SpanBound};
use scx_surface::{creased_at, net_turns_back};

use super::apart;
use super::connect::SectionPoint;
use super::crossing::{Necks, Walls, crossing_alone, named};
use super::draft::DraftEnd;
use super::error::{End, LoftDefect, LoftError, LoftRefusal};
use super::grid::{
    Cap, Cells, Flat, Grid, Points, Tip, cap_face, finish_solid, left_out, mean, met_columns,
    snapped_met,
};
use super::held::HeldSections;
use super::leave::{self, Drift, Leave, LeaveRule, Leaves, Left, LimitedSwell, Swell};
use super::lies_back::lies_back;
use super::nurbs;
use super::parts::Joints;
use super::rail_turns::Rows;
use super::rails::Crossing;
use super::rolled::Rolled;
use super::rules::LoftRules;
use super::section::{Holds, Matched, Placed, Section, Way, matched};
use super::sheet::returns;
use super::slab::{At, FreeEnds, SectionPlane, by_curves, by_heights, even, skinned};
use super::slices::{self, rises, stored};
use super::stack::{A_POINT, Doubt, HeldEnd, Meter, tight};
use super::touches::touches;
use super::warp::{points_of, with_points};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};

/// The highest degree of a skin across its sections, but for a square end of order 3 (degree
/// `SQUARE_MOST_ORDER + 1`).
pub(super) const MAX_DEGREE: usize = 3;

/// The most derivatives across its section a [`LoftEnd::Square`] fixes: G3 (the pin's
/// `SQUARE_MOST_ORDER`).
pub const SQUARE_MOST_ORDER: usize = 3;

/// The largest draft a [`LoftEnd::Drafted`] takes either way: 85 degrees, in radians (the pin's
/// `DRAFT_MOST_ANGLE`).
pub const DRAFT_MOST_ANGLE: f64 = 85.0 * core::f64::consts::PI / 180.0;

/// How a loft leaves an end section.
///
/// Along one rail that turns a corner, or that runs straight and then round a bend, an end that is not free is
/// taken only where the rail runs straight and square from the section to the turn, and the section is to be
/// left square: the loft does that by itself, to any order. Else it is refused
/// ([`LoftRefusal::EndAtTurn`]).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum LoftEnd {
    /// As the skin through the sections takes it.
    #[default]
    Free,
    /// Square to the section's plane, with this weight on the boundary derivative (a finite
    /// number above 0; 1 is the pin's plain square end). `order` is how many derivatives across
    /// the section it fixes (#27501): 1 the direction alone, tangent (G1) to the section's prism
    /// square to its plane (an extrusion of it); 2 also no bend across the section, curvature
    /// continuous (G2) with that prism; 3 also no change of that bend (G3). Orders past 1 make
    /// the skin of degree 3 (order 2) or 4 (order 3) across the sections.
    Square {
        /// The weight.
        weight: f64,
        /// The derivatives across the section fixed, 1 to [`SQUARE_MOST_ORDER`].
        order: usize,
    },
    /// Along the section's drafted extrusion (#27691): as [`LoftEnd::Square`], each line of
    /// the section leaving along the plane through it that leans `angle` (radians) from square,
    /// outward from the section's inside (positive) or in over it (negative) on the way into
    /// the loft, each circle arc along the cone about its centre that leans so; with one length
    /// for the whole section, `weight` times the mean of its distinct control points' straight
    /// ways to the next section over the parameter step. It meets that drafted extrusion (a
    /// body's drafted walls, where the section is its face) with G1, G2 or G3 exactly. Only for
    /// sections of one closed loop of lines and circle arcs (by type, or proved one) whose
    /// corners join two lines or are smooth ([`LoftRefusal::DraftNotExact`]), within
    /// [`DRAFT_MOST_ANGLE`]; at angle 0 it is [`LoftEnd::Square`].
    Drafted {
        /// The draft, radians.
        angle: f64,
        /// The weight.
        weight: f64,
        /// The derivatives across the section fixed, 1 to [`SQUARE_MOST_ORDER`].
        order: usize,
    },
    /// The free loft's derivative across the section turned and scaled ([`Leave`]). With
    /// either end a leave that is not the default, both ends are conditioned (a free end as
    /// the default leave) and the skin is cubic across the sections; with every leave the
    /// default the loft is the free one. A plain loft ([`loft`]) takes it; the others refuse
    /// a leave that is not the default ([`LoftRefusal::LeaveNotPlain`]).
    Leave(Leave),
}

impl LoftEnd {
    /// Whether the end asks nothing of the skin: free, or a default [`Leave`].
    #[must_use]
    pub fn is_free(&self) -> bool {
        match self {
            Self::Free => true,
            Self::Leave(l) => l.is_default(),
            Self::Square { .. } | Self::Drafted { .. } => false,
        }
    }

    /// A square or drafted end's weight, order and draft (0 for a square end); `None` for any
    /// other.
    #[must_use]
    pub(super) const fn conditioned(&self) -> Option<(f64, usize, f64)> {
        match *self {
            Self::Square { weight, order } => Some((weight, order, 0.0)),
            Self::Drafted {
                angle,
                weight,
                order,
            } => Some((weight, order, angle)),
            Self::Free | Self::Leave(_) => None,
        }
    }

    /// A drafted end's draft, where it is not 0.
    #[must_use]
    pub(super) fn draft(&self) -> Option<f64> {
        self.conditioned().map(|(_, _, a)| a).filter(|a| *a != 0.0)
    }
}

/// How a loft is made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Loft {
    /// How it leaves the first section and the last.
    pub ends: [LoftEnd; 2],
    /// Whether its walls may swell as far as its leaves carry them (the default) or are kept
    /// near the free loft ([`Loft::with_limited_swell`]).
    pub swell: Swell,
    /// Where along each end the angle of its leave is held ([`Loft::with_leave_rule`]).
    pub leave_rule: LeaveRule,
    /// The points its walls must join ([`Loft::with_connectors`]).
    pub connectors: Vec<Vec<SectionPoint>>,
    /// The sections the walls turn a corner at ([`Loft::with_corners`]).
    pub corners: Vec<usize>,
    /// For each section, the later ones its walls may meet it at, folding
    /// ([`Loft::with_folds`]); empty, or no entry, for none.
    pub folds: Vec<Range<usize>>,
    /// How each section moves on through the loft ([`Loft::with_motions`]); empty for a loft
    /// that finds its own way.
    pub motions: Vec<Motion>,
    /// The rules it is made by ([`Loft::with_rules`]).
    pub rules: LoftRules,
}

/// How a section carried along a path moves there: at the loft's parameter `at`, its point `p`
/// at the rate `way + turn x (p - about)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Motion {
    /// The parameter, increasing from section to section.
    pub at: f64,
    /// The point the rates are given about.
    pub about: Point3,
    /// `(way, turn)` as the loft comes into the section and as it leaves it, per unit of `at`.
    pub sides: [(Vec3, Vec3); 2],
}

impl Motion {
    /// The rate of the point `p` on the side `side` (0 coming in, 1 leaving).
    fn rate(&self, side: usize, p: Point3) -> Option<Vec3> {
        let &(way, turn) = self.sides.get(side)?;
        Some(way + turn.cross(p - self.about))
    }

    /// The rates of the wire `row` of `wires` on the side `side`, in homogeneous space: the
    /// sections are one rigid shape, so its weights do not change along the loft.
    fn across(&self, wires: &CompatibleCurves<3>, row: usize, side: usize) -> Option<Across<3>> {
        let n = wires.knot_vector().point_count();
        let on = row.checked_mul(n)?..row.checked_add(1)?.checked_mul(n)?;
        if let (Some(points), Some(weights)) = (wires.weighted_points(), wires.weights()) {
            let (points, weights) = (points.get(on.clone())?, weights.get(on)?);
            let ways = points
                .iter()
                .zip(weights)
                .map(|(&[x, y, z], &w)| {
                    let v = self.rate(side, Point3::new(x / w, y / w, z / w))? * w;
                    Some([v.x, v.y, v.z])
                })
                .collect::<Option<Vec<_>>>()?;
            Some((ways, Some(vec![0.0; weights.len()])))
        } else {
            let ways = wires
                .points()
                .get(on)?
                .iter()
                .map(|&p| {
                    let v = self.rate(side, Point3::from_array(p))?;
                    Some([v.x, v.y, v.z])
                })
                .collect::<Option<Vec<_>>>()?;
            Some((ways, None))
        }
    }
}

/// The skin through `wires` held to its `motions` at three kinds of place and nowhere else: it starts
/// at the rates the first section leaves by, ends at those the last comes in by, and at an inner
/// section whose two sides differ, or that is one of `corners`, the piece before comes in and the
/// piece after leaves by its own side's. There a jump of the rate on one side of a section does not
/// bend the skin on the other. At every other section the skin only passes through the points and
/// finds its own rate.
///
/// Each section is paid for by its points, the stop looked at, before its rates are read.
fn skin_moving(
    wires: &CompatibleCurves<3>,
    motions: &[Motion],
    corners: &[usize],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<At, LoftError> {
    let bad = LoftError::Defect(LoftDefect::Matching);
    let last = wires.count().checked_sub(1).filter(|&k| k > 0).ok_or(bad)?;
    if motions.len() != last + 1 {
        return Err(bad);
    }
    let width = 1 + wires.knot_vector().point_count() as u64;
    let mut v: Vec<f64> = Vec::with_capacity(motions.len());
    let mut joints = Vec::new();
    let mut ends = [None, None];
    for (k, m) in motions.iter().enumerate() {
        stop.check().map_err(LoftError::Stopped)?;
        budget.charge(width).map_err(LoftError::Exhausted)?;
        if !m.at.is_finite() || v.last().is_some_and(|&before| before >= m.at) {
            return Err(bad);
        }
        v.push(m.at);
        let side = |side: usize| m.across(wires, k, side);
        let [into, on] = &m.sides;
        if k == 0 {
            ends[0] = side(1);
        } else if k == last {
            ends[1] = side(0);
        } else if into != on || corners.binary_search(&k).is_ok() {
            joints.push((k, Joint::Corner([side(0), side(1)])));
        }
    }
    let made = skin_joined(wires, &v, MAX_DEGREE, &joints, &ends)?;
    Ok((v, made, None))
}

impl Loft {
    /// Free at both ends, made by `rules`: [`LoftRules::for_new_loft`] for a loft that is made for the
    /// first time, those stored with it for one that is made again.
    #[must_use]
    pub const fn new(rules: LoftRules) -> Self {
        Self {
            ends: [LoftEnd::Free, LoftEnd::Free],
            swell: Swell::AsAsked,
            leave_rule: LeaveRule::AlongEnd,
            connectors: Vec::new(),
            corners: Vec::new(),
            folds: Vec::new(),
            motions: Vec::new(),
            rules,
        }
    }

    /// Whether it asks for nothing but the walls: then one between two circles is written as a cone.
    /// No rule says anything of two free circles, but the lofts made before the last four were there
    /// kept their skin where another was asked for, and are to come out so again ([`LoftRules`] says so).
    fn is_plain(&self) -> bool {
        let rules = self.rules;
        // (these three rules say nothing of it)
        let older = rules
            .with_mitre_chords(false)
            .with_curve_spacing_at_ends(false)
            .with_leave_from_free(false);
        (older == LoftRules::as_saved()
            || rules.curve_spacing
            || rules.cubic_ends
            || rules.whole_curves)
            && *self == Self::new(rules)
    }

    /// Made by `rules`.
    #[must_use]
    pub fn with_rules(self, rules: LoftRules) -> Self {
        Self { rules, ..self }
    }

    /// Leaving the first section by `start` and the last by `end`.
    #[must_use]
    pub fn with_ends(self, start: LoftEnd, end: LoftEnd) -> Self {
        Self {
            ends: [start, end],
            ..self
        }
    }

    /// With the walls' swell limited ([`Swell::Limited`]): for a loft whose [`Leave`]s throw a
    /// narrow corner of a section far out. A loft with no active leave (no [`Leave`], or only
    /// ones that ask what a free loft does, angle 0 and strength 1) has nothing to limit and is
    /// the same with it or without. What the limit was and whether it changed the walls is in
    /// the result ([`LoftCertificate::limited`]).
    #[must_use]
    pub fn with_limited_swell(self) -> Self {
        Self {
            swell: Swell::Limited,
            ..self
        }
    }

    /// `ends` held by its rule.
    pub(super) const fn leaves(&self, ends: [Leave; 2]) -> Leaves {
        Leaves {
            ends,
            rule: self.leave_rule,
        }
    }

    /// Holding the angle of its [`Leave`]s by `rule`: [`LeaveRule::AlongEnd`] unless this says
    /// otherwise, [`LeaveRule::ControlPoints`] or [`LeaveRule::ControlNormals`] for a loft that is
    /// to come out as it did before that rule; each says for which.
    #[must_use]
    pub fn with_leave_rule(self, rule: LeaveRule) -> Self {
        Self {
            leave_rule: rule,
            ..self
        }
    }

    /// With an edge through the points of each of `connectors`, one on every section in loft order:
    /// those points pair, and between them the sections are matched as without them.
    /// [`loft_connectors`](super::loft_connectors) tells the edges a loft has.
    ///
    /// Two connectors that meet on every section (within 1e-5 mm along it) are one. A loft is
    /// refused where a point is not on its section ([`LoftRefusal::ConnectorOffSection`]), where
    /// connectors meet on some sections only ([`LoftRefusal::ConnectorsCoincide`]), or come round
    /// one in another order than round the first ([`LoftRefusal::ConnectorsCross`]).
    #[must_use]
    pub fn with_connectors(self, connectors: Vec<Vec<SectionPoint>>) -> Self {
        Self { connectors, ..self }
    }

    /// With the walls turning a corner at each of the sections `corners` (indices in loft
    /// order): the skin is only continuous across such a section, a knot of full multiplicity at
    /// its parameter, so it is the skin through the sections up to it and the skin through the
    /// sections from it, each cubic across its own sections, and every wall is cut into faces
    /// there. Sections whose skin has a corner (a ball's rail across a seam where the curvature
    /// of its support jumps) are lofted so without the interpolant rounding the corner off.
    ///
    /// A plain loft ([`loft`]) only. Refused [`LoftRefusal::Corner`] for a corner that is not
    /// an inner section, not after the one before, with fewer than four sections from the one
    /// before (or the first) to it or from it to the next (or the last), with an end that is
    /// not free, or on any other loft.
    #[must_use]
    pub fn with_corners(self, corners: Vec<usize>) -> Self {
        Self { corners, ..self }
    }

    /// With walls that may fold through themselves or lie on a cap where `folds` says: section
    /// `i` may meet each section of `folds[i]`, all after it. For a sweep asked for with its
    /// folds, at the bends it has marked. Any other two sections of a solid loft that show such
    /// a wall refuse it ([`LoftRefusal::BackOnCap`], [`LoftRefusal::SectionsMeet`]).
    #[must_use]
    pub fn with_folds(self, folds: Vec<Range<usize>>) -> Self {
        Self { folds, ..self }
    }

    /// With sections that are one rigid shape carried along a path, each moving as `motions`
    /// says, one for each section. The skin has the motions' parameters for its own. Their rates hold
    /// it at its start, at its end, on each side of a section whose two sides differ (the path's
    /// curvature jumps there), and at a corner ([`Self::with_corners`]); at any other section it
    /// passes through the points at a rate of its own. Over a section whose sides differ it still runs
    /// on smoothly, every point moving the same way on both, and is not cut into faces. For a plain
    /// loft with free ends ([`loft`]); any other refuses it as a defect.
    #[must_use]
    pub fn with_motions(self, motions: Vec<Motion>) -> Self {
        Self { motions, ..self }
    }
}

/// Refuses corners on a loft that is not a plain loft through sections
/// ([`Loft::with_corners`]).
pub(super) fn no_corners(how: &Loft) -> Result<(), LoftError> {
    match how.corners.first() {
        Some(&section) => Err(LoftError::Refused(LoftRefusal::Corner { section })),
        None if !how.motions.is_empty() => Err(LoftError::Defect(LoftDefect::Matching)),
        None => Ok(()),
    }
}

/// The fewest sections of a piece of a skin between corners: a cubic's.
const CORNER_PIECE: usize = MAX_DEGREE + 1;

/// `corners` checked against `count` sections and `ends` ([`Loft::with_corners`]).
pub(super) fn corners_checked(
    corners: &[usize],
    count: usize,
    ends: [LoftEnd; 2],
) -> Result<(), LoftError> {
    let mut from = 0;
    for &k in corners {
        let short = k < from + CORNER_PIECE - 1 || k + CORNER_PIECE > count;
        if short || !ends.iter().all(LoftEnd::is_free) {
            return Err(LoftError::Refused(LoftRefusal::Corner { section: k }));
        }
        from = k;
    }
    Ok(())
}

/// The faces of a loft, and its certificate.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftFaces {
    /// The cap on the first section.
    pub start: Option<FaceId>,
    /// The cap on the last section; none for a [`loft_to_point`].
    pub end: Option<FaceId>,
    /// The walls' faces, in wall order: wall `j` lies between segment `j` of every matched
    /// section, or its run `j` ([`Section::with_joins`]). With corners ([`Loft::with_corners`])
    /// each wall is one face per piece between them, in loft order, wall after wall. A wall
    /// collapsed onto a side the sections share has no face and is left out ([`Self::collapsed`],
    /// PF3059), so the position in `walls` is not the wall's index once one has collapsed:
    /// [`Self::sources`] locates each face's segments.
    pub walls: Vec<FaceId>,
    /// For each section (in loft order) and each face of `walls`, the section's segments, as
    /// given, that the face runs over, increasing: `sources[k][f]` for face `walls[f]` on
    /// section `k`. A segment the match cut names every wall it runs under; a circle names its
    /// walls by its one segment.
    pub sources: Vec<Vec<Vec<usize>>>,
    /// The walls collapsed onto a side the sections share (PF3059), each as its wall index
    /// (the numbering of [`Self::walls`] before any is left out) with the edge the caps share in
    /// its place, so that a pick of that wall carries to the edge (selection intent). A wall the
    /// skin cuts at a crease names one edge per piece. Empty when no wall collapsed, and for
    /// walls alone ([`loft_uncapped`]), which keep no edge there.
    pub collapsed: Vec<(usize, EdgeId)>,
    /// How far the skin is from what it was made through.
    pub certificate: LoftCertificate,
    /// The sections that a loft along one rail runs through smooth where the rail may turn a corner (
    /// [`SectionMayStraddleCorner`](scx_brep::op::WarningKind::SectionMayStraddleCorner)), and those two of
    /// whose segments may cross (
    /// [`SectionMayCross`](scx_brep::op::WarningKind::SectionMayCross)) or were not told apart
    /// ([`SectionNotChecked`](scx_brep::op::WarningKind::SectionNotChecked)), one a section; and a
    /// wall between free ends on parallel planes whose samples show it running back or through itself (
    /// [`LoftWallMayCross`](scx_brep::op::WarningKind::LoftWallMayCross)).
    pub warnings: Vec<Warning>,
}

impl crate::Record for LoftFaces {
    fn warnings(&self) -> &[Warning] {
        &self.warnings
    }
}

/// How far a loft's skin is from its wires and rails.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftCertificate {
    /// A certified bound (mm) of the distance from each wire (section or station) to the
    /// skin's row at its parameter, over every point of the wire (CN4's
    /// [`Skinned::through`]), and for a loft through curves in space also of how far taking
    /// knots out moved its sections from the curves drawn, when they were brought to one knot
    /// vector. For a loft in lobes that share a vertex, also of how far drawing the skin together
    /// there moved it. For a wall written as a cone this includes the move to the
    /// cone and its two circular trims.
    pub through: f64,
    /// The wires skinned: the sections and the stations added between them; for a loft that is the one
    /// without its rails ([`LoftRules::own_walls`](super::LoftRules::own_walls)), the sections and the
    /// rows its rails are proved on it between.
    pub wires: usize,
    /// Each rail's proved bound on each span between neighbouring wires (a guided loft's);
    /// none for a plain one.
    pub spans: Vec<RailSpan>,
    /// Each rail held through a section's point farther than the resolution from where it
    /// meets the section (a guided loft's; none for a plain one): the move the loft made to
    /// the rail's crossing, within the loft's tolerance, reported as a repair is.
    pub held: Vec<RailHeld>,
    /// The limit its walls' swell was held to; only for a loft that asked for one and has an
    /// active leave ([`Loft::with_limited_swell`]).
    pub limited: Option<LimitedSwell>,
}

impl LoftCertificate {
    /// A skin without rails, including any movement from writing the wall and its rims.
    pub(super) fn plain(wires: usize, through: f64, moved: f64) -> Self {
        Self {
            through: if moved > 0.0 {
                round_up(through + moved)
            } else {
                through
            },
            wires,
            spans: Vec::new(),
            held: Vec::new(),
            limited: None,
        }
    }
}

/// A rail held through a section's point: where it met the section farther than the
/// document's resolution from it, but within the loft's tolerance. The loft goes through the
/// section's point and the rail's guided points take up the move between neighbouring wires.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailHeld {
    /// Which rail.
    pub rail: usize,
    /// Which section, in loft order; for a loft to a point, the sections' count is the apex,
    /// where a rail's end is held through it.
    pub section: usize,
    /// The distance (mm) from the rail's crossing of the section's plane (or, for a section
    /// in space, its nearest point) to the section's nearest point, through which it is held.
    pub moved: f64,
}

/// A rail's bound on one span of a guided loft's skin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailSpan {
    /// Which rail.
    pub rail: usize,
    /// The span's wires, in order across the skin.
    pub wires: [usize; 2],
    /// The nodes the bound was proved from: the rail's parameter and the skin's at each wire. Both at
    /// one `u` for a rail along an edge of the walls, measured against that edge
    /// ([`line_bound`](scx_surface::certificate::line_bound)); of several, the one it is farthest from.
    pub nodes: [Node; 2],
    /// What was proved: [`line_bound`](scx_surface::certificate::line_bound)'s for a rail along an
    /// edge, else [`span_bound`](scx_surface::certificate::span_bound)'s.
    pub bound: SpanBound,
}

/// The loft through `sections`, made `how`.
///
/// The work is MK9's pairing of each section with the one before, a banded solve per control
/// column for the skin and its certificate, and one restriction of the skin per wall. Two
/// sections of lines whose every wall is flat within the zone are made as the polyhedron
/// they are instead, with plane walls (`CO33`).
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: refused for fewer than two sections, a section
/// open, degenerate or not finite, a square end's weight not finite and above 0, so large
/// its derivative overflows, or with no side to leave to, or the second section's centre in the first's plane; the pairing's own
/// refusals (a section proved to cross itself, [`LoftRefusal::SectionCrosses`]; one that may is
/// built with a warning, [`LoftFaces::warnings`]); a body inside out both ways round
/// ([`LoftRefusal::InsideOut`]); [`LoftError::Exhausted`] or
/// [`LoftError::Stopped`] by `budget` or `stop`; and the constructor's defects.
pub fn loft(
    sections: &[Section],
    how: &Loft,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    how.rules.check()?;
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = loft_within(sections, how, false, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// The loft through `sections` piece by piece: solidcore's own skinning of matched pieces (the
/// pin's `smlib_sweeps::loft`, against its `loft_joined`), a construction of its own and not a
/// mode of [`loft`].
///
/// Correspondence: the sections are matched as for [`loft`] (re-split to one count of pieces,
/// piece `j` of each between the same walls), and then each piece is skinned **at its own
/// parameter**: wall `j` is the skin through piece `j` of every section, each piece's curve as
/// matched, its ends kept as the wall's boundaries. Nothing is reparameterized and no run of
/// pieces is joined, so where pieces meet tangent in every section the walls may still crease
/// (for two lines, points at equal fractions of each are joined). [`loft`] instead joins the
/// pieces of one drawn curve and makes walls tangent where the sections are
/// ([`Section::with_joins`]); on sections whose every joint is a corner both give one body.
///
/// Admissible input: closed planar sections ([`Section::new`]) with free ends and nothing else
/// asked of the skin but the `rules` it is made by. It takes no [`Loft`]: no connectors, shaped ends or corners (those are
/// [`loft`]'s). A section that says which of its segments are one curve is refused, not
/// ignored ([`LoftRefusal::JoinsOnPiecewise`]). Nothing reaches it from [`loft`], not even on a
/// refusal; it is for callers that ask for this correspondence by name (region lofts that
/// keep solidcore's skin, replays of solidcore's skin primitive).
///
/// # Errors
///
/// [`LoftRefusal::JoinsOnPiecewise`] for a section with joins; otherwise as [`loft`].
pub fn loft_piecewise(
    sections: &[Section],
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    rules.check()?;
    if let Some(section) = sections.iter().position(|s| s.joins.is_some()) {
        return Err(LoftError::Refused(LoftRefusal::JoinsOnPiecewise { section }).into());
    }
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = loft_within(sections, &Loft::new(rules), true, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// The walls of the loft through `sections` made `how`, with no caps: an open sheet, or one
/// closed on itself where the last section is the first again (a ring of sections; the skin's
/// last row is then its first, one row of edges). The pin's skin primitive without `cap`
/// (`solidcore-ops` `sweep.rs` `loft_sheet_leaving`, `loft_sheet_with_ends`) through the
/// sections matched as [`loft`] matches them. [`LoftFaces::start`] and [`LoftFaces::end`] are
/// `None`.
///
/// The skin is [`loft`]'s, so a surface lofted and a solid lofted through the same sections have
/// the same walls. A wall collapsed onto a curve the sections share (PF3059) is left out, of
/// [`LoftFaces::sources`] too, with no edge in its place, so [`LoftFaces::collapsed`] is empty.
/// With geometry promotion enabled, the default loft between two coaxial circles of
/// resolved, unequal radii writes the same wall as a cone with circular boundary edges.
/// The walls face as the skin runs from the first section
/// toward the second; a sheet has no inside, so nothing is made again the other way round.
///
/// # Errors
///
/// As [`loft`], but never [`LoftRefusal::InsideOut`]; [`LoftRefusal::WallsCross`] for a
/// straight wall that turns round so that those beside it cross, and for any flat wall whose width
/// goes through 0; [`LoftRefusal::Folded`] for another flat wall whose sides cross; and [`LoftRefusal::Corner`] for a corner
/// on sections that close on themselves.
pub fn loft_uncapped(
    sections: &[Section],
    how: &Loft,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    how.rules.check()?;
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = uncapped_within(sections, how, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// [`loft_uncapped`] under the caller's `budget`.
fn uncapped_within(
    sections: &[Section],
    how: &Loft,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let to = Holds {
        connectors: &how.connectors,
        corners: &how.corners,
        motions: &how.motions,
        uncapped: true,
        again: how.folds.iter().all(Range::is_empty),
        ..Holds::by(how.rules)
    };
    let mut plan = Plan::build(sections, how.ends, to, *cx.doc, budget, cx.stop)?;
    plan.owe(cx);
    if let Some(leaves) = leave::leaves_of(plan.ends)? {
        let zone = cx.doc.resolution().zone().mm();
        let owed = plan.turn(how.leaves(leaves), how.swell, zone, budget, cx.stop)?;
        if let Some(owed) = owed {
            cx.scratch.owe(owed, None);
        }
    }
    let zone = cx.doc.resolution().zone().mm();
    let mut us = Vec::new();
    let stop = cx.stop;
    let mut search = |plan: &Plan, budget: &mut Budget| {
        us = plan.rails(budget, stop)?;
        let found = crossing_alone(&plan.asked(&us), true, zone, budget, stop)?;
        plan.not_too_sharp(&us, budget, stop)?;
        Ok(found)
    };
    let found = plan.read(&mut search, cx, budget)?;
    let cuts = plan.cuts(&plan.plain.surface, budget, cx.stop)?;
    plan.neck(found, cx);
    let skin = &plan.plain.surface;
    if cx.promotes()
        && how.is_plain()
        && plan.necks.is_empty()
        && cuts.us.len() == 2
        && let ([first, last], [start, finish]) = (sections, plan.placed.as_slice())
        && let (Some(a), Some(b)) = (Ring::of(first, start), Ring::of(last, finish))
        && let Some(made) = frustum((&a, &b), skin, None, Sense::Forward, zone, cx)
    {
        let (side, moved) = made?;
        let written = Written {
            start: None,
            end: None,
            walls: vec![side.faces],
            cuts,
            collapsed: Vec::new(),
            necks: Vec::new(),
            moved,
            bands: 1,
        };
        return Ok(recorded(&plan, side.body, written, cx));
    }
    made(&plan, cx).map_err(|e| named(e, skin, &us, zone))
}

/// [`loft`] under the caller's `budget`, or [`loft_piecewise`] where `piecewise`.
#[allow(clippy::too_many_arguments)]
fn loft_within(
    sections: &[Section],
    how: &Loft,
    piecewise: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let stop = cx.stop;
    loft_searched(
        sections,
        how,
        piecewise,
        cx,
        budget,
        &mut |plan, zone, budget| plan.crossing(zone, budget, stop),
    )
}

/// What reads a plan's skin for walls that cross: [`Plan::crossing`], or a test's.
type Search<'a> = &'a mut dyn FnMut(&Plan, f64, &mut Budget) -> Result<Necks, LoftError>;

/// [`loft_within`], its crossing walls looked for by `search`.
#[allow(clippy::too_many_arguments)]
fn loft_searched(
    sections: &[Section],
    how: &Loft,
    piecewise: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    search: Search<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    // The plan with its first normal pointing `way`, its ends' leaves on its skin. A leave turns
    // toward the side the free loft leaves its section to, whichever way the normals point, so
    // both ways round have the one skin.
    let holds = |way: Way| Holds {
        connectors: &how.connectors,
        corners: &how.corners,
        motions: &how.motions,
        way,
        piecewise,
        // A loft asked for with its folds may cross itself where they are.
        again: how.folds.iter().all(Range::is_empty),
        ..Holds::by(how.rules)
    };
    let planned = |way: Way, cx: &mut Cx<'_>, budget: &mut Budget| -> Result<Plan, MakeError> {
        let mut plan = Plan::build(sections, how.ends, holds(way), *doc, budget, stop)?;
        plan.owe(cx);
        if let Some(leaves) = leave::leaves_of(plan.ends)? {
            let zone = doc.resolution().zone().mm();
            let owed = plan.turn(how.leaves(leaves), how.swell, zone, budget, stop)?;
            if let Some(owed) = owed {
                cx.scratch.owe(owed, None);
            }
        }
        Ok(plan)
    };
    let mut plan = planned(Way::Step, cx, budget)?;
    let zone = doc.resolution().zone().mm();
    lies_back(&plan, &how.folds, zone, budget, stop)?;
    // A loft asked for with its folds may cross itself where they are.
    let marked = how.folds.iter().any(|f| !f.is_empty());
    let mut crossed = |plan: &mut Plan, cx: &mut Cx<'_>, budget: &mut Budget| {
        if marked {
            Ok(Necks::default())
        } else {
            plan.read(&mut |plan, budget| search(plan, zone, budget), cx, budget)
        }
    };
    // A refusal of crossing walls suggests an angle. The free skin is planned
    // again for it, so only a refused loft pays.
    let named = |e: LoftError, way: Way, budget: &mut Budget| -> MakeError {
        apart::named(e, how, zone, budget, stop, |budget| {
            Plan::build(sections, how.ends, holds(way), *doc, budget, stop)
        })
        .into()
    };
    // Only an answer about the loft waits for its body: a spent budget or a set stop is the end.
    let mut first = match crossed(&mut plan, cx, budget) {
        Err(e) if apart::ends(e.kind()) => return Err(e.into()),
        first => first,
    };
    if let Ok(found) = &mut first {
        plan.neck(core::mem::take(found), cx);
    }
    if plan.necks.is_empty()
        && let Some(made) = super::flat::flat(&plan, cx)?
    {
        first.map_err(|e| named(e, Way::Step, budget))?;
        return Ok(made);
    }
    let inside_out = |e: &MakeError| {
        matches!(
            e,
            MakeError::Loft(LoftError::Refused(LoftRefusal::InsideOut))
        )
    };
    match made(&plan, cx) {
        // The first step runs against the rest of the loft (the module's rule).
        Err(e) if inside_out(&e) => {
            let mut plan = planned(Way::Back, cx, budget)?;
            // Matched anew, its sections may lie back where the first plan's did not.
            lies_back(&plan, &how.folds, zone, budget, stop)?;
            let found = crossed(&mut plan, cx, budget).map_err(|e| named(e, Way::Back, budget))?;
            plan.neck(found, cx);
            let back = made(&plan, cx)?;
            // Owed::ScxRetry (PF1227, G10): scx's own retry, which the pin does not have (it
            // returns the inside-out loft): the loft refused InsideOut and is made again the
            // other way round (Way::Back). Kept: the way is not decidable before the skin is
            // made.
            cx.scratch.owe(Owed::ScxRetry, None);
            Ok(back)
        }
        Err(e) if apart::ends(e.kind()) => Err(e),
        // Only now: a loft that is inside out may cross itself this way round and not the other.
        other => match first {
            Ok(_) => other,
            Err(e) => Err(named(e, Way::Step, budget)),
        },
    }
}

/// The loft through `sections` and on to the point `apex`, leaving the first section by
/// `start` (task `CO32b`): the apex is a section collapsed onto it (the [module](self)'s
/// rule), so the loft ends there with no cap. One section gives the pyramid or cone on it.
///
/// The work is [`loft`]'s, with one more row in the skin.
///
/// # Errors
///
/// As [`loft`], counting the apex as a section (so one section at least), and refused for
/// an apex not finite ([`LoftRefusal::NotFinite`] naming section `sections.len()`), within
/// the resolution of the first section's plane when it is the only one
/// ([`LoftRefusal::StepInPlane`]), or not past the last section's plane along the loft
/// ([`LoftRefusal::ApexNotAhead`]).
///
/// Sections of more than one piece are built, one wall a piece, as the pin builds them
/// (PF1047). With one section the walls meet only where they are built to: write
/// `Phi(q, t) = (1 - t) q + t apex` for a point `q` of the section's plane and `t` in `[0, 1)`.
/// Its height above the plane is `t h`, `h > 0`, so `p = Phi(q, t)` gives `t` and then
/// `q = (p - t apex) / (1 - t)`: `Phi` is one-to-one. Each wall is `Phi` of its piece's curve
/// times `[0, 1]` (the skin's last row is the curve collapsed onto the apex, linear across), and
/// the pieces of a simple closed loop meet only at their shared ends, so two walls meet only on
/// the rulings up from shared corners and at the apex (`t = 1`). The face-crossing check
/// (`scx_check::faces_cross`) leaves those pairs undecided at the apex, so this is not left to
/// it. Through stations the walls are a skin like [`loft`]'s, and as there (and in the pin) no
/// crossing check is made. A loop proved to cross itself is refused
/// ([`LoftRefusal::SectionCrosses`]).
pub fn loft_to_point(
    sections: &[Section],
    apex: Point3,
    start: LoftEnd,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    loft_to_point_by(sections, apex, start, LoftRules::as_saved(), cx)
}

/// [`loft_to_point`] by `rules`, of which [`LoftRules::whole_curves`] is for it and no other: a new
/// loft should ask for it.
///
/// # Errors
///
/// As [`loft_to_point`].
pub fn loft_to_point_by(
    sections: &[Section],
    apex: Point3,
    start: LoftEnd,
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    rules.check()?;
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = loft_to_point_within(sections, apex, start, rules, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// [`loft_to_point`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_to_point_within(
    sections: &[Section],
    apex: Point3,
    start: LoftEnd,
    rules: LoftRules,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    // Several walls are not refused: they meet only where they are built to (the doc above,
    // PF1047).
    let mut plan = Plan::to_apex(sections, apex, start, rules, *cx.doc, budget, cx.stop)?;
    plan.owe(cx);
    let found = plan.crossing(cx.doc.resolution().zone().mm(), budget, cx.stop)?;
    plan.neck(found, cx);
    made(&plan, cx)
}

impl Plan {
    /// Its walls, cut at the rails `us`.
    fn asked<'a>(&'a self, us: &'a [f64]) -> Walls<'a> {
        Walls {
            skin: &self.plain.surface,
            us,
            stations: &self.v,
            points: [false, self.apex.is_some()],
        }
    }

    /// [`crossing`](super::crossing::crossing) of its skin.
    pub(super) fn crossing(
        &self,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Necks, LoftError> {
        let us = self.rails(budget, stop)?;
        let level = self.placed.first().map(|on| on.n);
        let last = self.placed.last().filter(|_| self.apex.is_none());
        let caps = [level, last.map(|on| on.n)];
        let walls = self.asked(&us);
        let found =
            super::crossing::crossing(&walls, &self.curves, caps, level, zone, budget, stop)?;
        self.not_too_sharp(&us, budget, stop)?;
        Ok(found)
    }

    /// What `search` finds of its wall, or of the one made in its place.
    ///
    /// A wall with square or drafted ends (of order 1) that is spaced by its curves and runs through
    /// itself or back through an end section ([`runs_through`]) bounds no solid. Cubics from section
    /// to section at their planes' heights take its place, as they do between free ends
    /// ([`super::stack`]), its ends held as asked. Where that wall can't be had, or `search` refuses it
    /// too, the loft is refused for what its own wall was.
    fn read(
        &mut self,
        search: &mut dyn FnMut(&Self, &mut Budget) -> Result<Necks, LoftError>,
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Necks, LoftError> {
        let ends = |e: &LoftError| apart::ends(e.kind());
        let seen = match search(self, budget) {
            Err(e) if !ends(&e) => e,
            read => return read,
        };
        if let Some(first) = self.instead {
            return Err(first);
        }
        if !self.held_by_curves || !runs_through(&seen) {
            return Err(seen);
        }
        let planes = section_planes(&self.placed, self.apex);
        let Some((v, plain, owed)) = held_by_heights(
            &self.curves,
            &planes,
            &self.placed,
            self.ends,
            &self.drafts,
            self.rules,
            self.res,
            budget,
            cx.stop,
        )?
        else {
            return Err(seen);
        };
        let own = (
            core::mem::replace(&mut self.v, v),
            core::mem::replace(&mut self.plain, plain),
        );
        match search(self, budget) {
            Ok(found) => {
                self.instead = Some(seen);
                if let Some(owed) = owed {
                    cx.scratch.owe(owed, None);
                }
                Ok(found)
            }
            Err(e) if ends(&e) => Err(e),
            Err(_) => {
                (self.v, self.plain) = own;
                Err(seen)
            }
        }
    }

    /// Where its skin's walls end, those along whole curves: where a side was drawn in parts the
    /// skin has no rail for walls to cross along.
    fn rails(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<f64>, LoftError> {
        let (creases, _) = creases(&self.plain.surface, (0.0, self.walls() as f64));
        Ok(self.parts(&creases, None, budget, stop)?.0)
    }

    /// Refuses the wall of conditioned ends spaced by its curves whose edges, at `us`, are seen to turn
    /// too sharply ([`LoftRefusal::HeldTooSharp`]).
    fn not_too_sharp(&self, us: &[f64], budget: &mut Budget, stop: &Stop) -> Result<(), LoftError> {
        if !self.held_by_curves {
            return Ok(());
        }
        let mut meter = Meter::new(budget, stop);
        // (the sections are closed: the last edge is the first)
        let edges = us.split_last().map_or(us, |(_, before)| before);
        let found = tight(&self.plain.surface, edges, &mut meter)?;
        meter.settle()?;
        let Some((v, place)) = found else {
            return Ok(());
        };
        let (first, last) = (self.v.first(), self.v.last());
        let nearer = match (first, last) {
            (Some(a), Some(b)) if b - v < v - a => End::End,
            _ => End::Start,
        };
        let end = match self.ends.each_ref().map(LoftEnd::is_free) {
            [false, true] => End::Start,
            [true, false] => End::End,
            _ => nearer,
        };
        Err(LoftError::Refused(LoftRefusal::HeldTooSharp { end, place }))
    }

    /// Takes what [`crossing`](Self::crossing) read of the necks: the places to end a lobe at, and
    /// [`Owed::LoftNeck`] where it left one open.
    fn neck(&mut self, found: Necks, cx: &mut Cx<'_>) {
        self.necks = found.at;
        if let Some(owed) = found.owed {
            cx.scratch.owe(owed, None);
        }
    }
}

/// The plain loft's body of `plan`.
fn made(plan: &Plan, cx: &mut Cx<'_>) -> Result<Made<LoftFaces>, MakeError> {
    // The skin's flat walls are their planes (the pin's `flat_walls_as_planes`, WR-782).
    let zone = cx.doc.resolution().zone().mm();
    let flat = if plan.uncapped {
        Flat::Uncapped(zone)
    } else {
        Flat::Solid(zone)
    };
    let (body, faces) = plan.body(cx, &plan.plain.surface, flat)?;
    Ok(recorded(plan, body, faces, cx))
}

/// The size of each number of `v`.
const fn sizes(v: Vec3) -> Vec3 {
    Vec3::new(v.x.abs(), v.y.abs(), v.z.abs())
}

/// The exact product `a b` as its double and an enclosure of the rest, one ulp to each side: the
/// rest of a product near the smallest double is itself rounded.
fn product_and_rest(a: f64, b: f64) -> (f64, Ivl) {
    let (p, e) = two_prod(a, b);
    (p, Ivl::outward_ulp(e, e))
}

/// The most rounding took off `o + a b + c d` as the machine sums it, first `o + a b`.
fn lost_of_sum(o: f64, [a, b]: [f64; 2], [c, d]: [f64; 2]) -> f64 {
    let ((p, e), (q, f)) = (product_and_rest(a, b), product_and_rest(c, d));
    let (s, g) = two_sum(o, p);
    let (_, h) = two_sum(s, q);
    e.add_ulp(f)
        .add_ulp(Ivl::from(g))
        .add_ulp(Ivl::from(h))
        .mag()
}

/// The most `u . v`, read exactly, is from `whole`.
fn off_whole(u: Vec3, v: Vec3, whole: f64) -> f64 {
    let times = |a: f64, b: f64| Ivl::from(a).mul_ulp(Ivl::from(b));
    times(u.x, v.x)
        .add_ulp(times(u.y, v.y))
        .add_ulp(times(u.z, v.z))
        .sub_ulp(Ivl::from(whole))
        .mag()
}

/// How far, at most, the circle `(x, y)`, `radius` in the plane of `frame` stands, read exactly from
/// the numbers stored, from the one of that radius about the centre as summed, square to the
/// frame's normal. A plane drawn far from its circle rounds two products as long as the way between
/// them, and what they lose is seen in no number of the sum once they have cancelled. Infinite where
/// the numbers leave the range.
fn placing_lost(frame: &Frame, [x, y]: [f64; 2], radius: f64) -> f64 {
    let (a, b, n) = (*frame.x(), *frame.y(), *frame.z());
    let o = frame.origin();
    // The sum's three terms, in the order `Ring::of` takes them.
    let centre = norm3_upper([
        lost_of_sum(o.x, [a.x, x], [b.x, y]),
        lost_of_sum(o.y, [a.y, x], [b.y, y]),
        lost_of_sum(o.z, [a.z, x], [b.z, y]),
    ]);
    // The second axis is not stored but the product of the other two, rounded. The rests may be
    // far under the root of the smallest double and still count, times a large `y`.
    let turned = norm3_upper([
        lost_of_sum(0.0, [n.y, a.z], [-n.z, a.y]),
        lost_of_sum(0.0, [n.z, a.x], [-n.x, a.z]),
        lost_of_sum(0.0, [n.x, a.y], [-n.y, a.x]),
    ]);
    // The axes are square and of length one only within what a frame takes. The first is then off
    // its place in the plane by what it leans and is too long, the second by that and the normal's
    // length: under three times the sum.
    let askew = 3.0 * (off_whole(a, n, 0.0) + off_whole(a, a, 1.0) + off_whole(n, n, 1.0));
    let lost = Ivl::from(turned)
        .mul_ulp(Ivl::from(y.abs()).add_ulp(Ivl::from(radius)))
        .add_ulp(Ivl::from(askew).mul_ulp(Ivl::from(radius)))
        .add_ulp(Ivl::from(centre))
        .hi;
    // `askew` itself is summed with a few roundings of its own.
    round_up(lost * (1.0 + gamma(8)))
}

/// A circle of a section, placed: its centre, its radius, its plane's normal along the loft, `off`,
/// what the rounding of its numbers may move the centre by along each axis of space, and `lost`, how
/// far it stands from the circle drawn ([`placing_lost`]).
pub(super) struct Ring {
    centre: Point3,
    radius: f64,
    normal: Vec3,
    off: Vec3,
    lost: f64,
}

impl Ring {
    fn of(section: &Section, placed: &Placed) -> Option<Self> {
        let [scx_planar::Segment::Circle { centre, radius, .. }] = section.segments.as_slice()
        else {
            return None;
        };
        Some(Self::placed(
            &section.frame,
            [centre.x, centre.y],
            *radius,
            placed.n,
        ))
    }

    /// The two full circles of a free sheet. Both normals follow the loft, but the
    /// direction around the wall is the first circle's, even on a sheet facing in.
    pub(super) fn circles([first, last]: [&scx_curve::Circle; 2]) -> ([Self; 2], Sense) {
        let step = last.frame().origin() - first.frame().origin();
        let along = |c: &scx_curve::Circle| {
            let n = *c.frame().z();
            let normal = if n.dot(step) < 0.0 { -n } else { n };
            Self::placed(c.frame(), [0.0, 0.0], c.radius().mm(), normal)
        };
        let sense = if first.frame().z().dot(step) < 0.0 {
            first.sense().reversed()
        } else {
            first.sense()
        };
        ([along(first), along(last)], sense)
    }

    fn placed(frame: &Frame, centre: [f64; 2], radius: f64, normal: Vec3) -> Self {
        let o = frame.origin();
        let (x, y) = (*frame.x() * centre[0], *frame.y() * centre[1]);
        // Four roundings of each term: the stored number, the product, the two sums. A number that
        // is zero has none, so a plane's height takes no part in where its centre stands across
        // the axis.
        let off = (sizes(o.to_vec()) + sizes(x) + sizes(y)) * gamma(4);
        Self {
            centre: o + x + y,
            radius,
            normal,
            off,
            lost: placing_lost(frame, centre, radius),
        }
    }

    /// How far, at most, the points of this circle as drawn stand from those at the same angles on
    /// the circle of `radius` about `centre` square to `axis`: what placing it lost, the way between
    /// the centres, the way between the radii, and the radius carried by the least turn of the one
    /// normal onto the other.
    fn from(&self, centre: Point3, radius: f64, axis: Vec3) -> f64 {
        self.lost
            + norm3_upper((centre - self.centre).to_array())
            + (radius - self.radius).abs()
            + norm3_upper((axis - self.normal).to_array()) * self.radius
    }
}

/// Whether `b` stands on the axis of `a` and square to it, but for rounding. The two are asked
/// apart, and neither against the size of the coordinates along the axis.
fn on_one_axis(a: &Ring, b: &Ring, h: f64) -> bool {
    let n = a.normal;
    // An error along one axis of space counts by its part across the normal: none along a normal
    // that is that axis. The normal's own numbers are carried `h` along it.
    let across = Vec3::new(
        scx_num::fmath::hypot(n.y, n.z),
        scx_num::fmath::hypot(n.z, n.x),
        scx_num::fmath::hypot(n.x, n.y),
    );
    let slack = across.dot(a.off + b.off + sizes(n) * (gamma(4) * h));
    let step = b.centre - a.centre;
    let aside = (step - a.normal * a.normal.dot(step)).length();
    aside <= slack && (b.normal - a.normal).length() <= gamma(8)
}

/// Whether the walls square to the cone between `a` and `b` at its rims, which a thickening of the
/// sheet stands on, can be written where the pair is. Their slope is `h` over the way between the
/// radii, and carries the rounding of a height into their radius: of the two centres it is read
/// between and the two points compared. On a pair all but a cylinder, far out along its axis, that
/// is more than a fitted curve may be off.
fn holds_rim_walls(a: &Ring, b: &Ring, h: f64, zone: f64) -> bool {
    let height = |ring: &Ring| sizes(a.normal).dot(sizes(ring.centre.to_vec()));
    let slope = h / (a.radius - b.radius).abs();
    gamma(4) * height(a).max(height(b)) * slope <= zone / 2.0
}

/// The uncapped loft of two circles on one axis as the side of a cone, and how far its wall and
/// rims stand from the sections drawn; `None` for any other pair, which keeps the skin's net.
/// What the face's writer refuses is the loft's refusal.
///
/// Two free circles are matched at the same directions in their carried frames.
/// When their centres lie on the common normal, every ruling is therefore a
/// generator of one cone. Write its full turn and both circular trims together:
/// promoting only the surface later leaves rational edges whose parameter is
/// not the angle required by the analytic offset.
///
/// The distance is read off the cone as stored and the rims as written. At each end the points at
/// one angle stand apart by [`Ring::from`] at most, and between the ends no more than at the worse
/// one, both walls being ruled between them. The angles are counted from the seam. For circles that
/// are to keep where they start, `drawn` is the first's start and what a section's end stands off its
/// start: that is added, and what the seam and the rims' ends stand off the start and the skin's
/// corner matched to it.
pub(super) fn frustum(
    (a, b): (&Ring, &Ring),
    skin: &NurbsSurface<3>,
    drawn: Option<(Point3, f64)>,
    sense: Sense,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Option<Result<(Made<FaceId>, f64), MakeError>> {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    use scx_num::units::Length;
    use scx_surface::{Cone, Surface};

    let z = a.normal;
    let h = z.dot(b.centre - a.centre);
    // Cylinders and tapers the resolution does not tell from one keep their existing path.
    if a.radius.min(b.radius) <= zone || (a.radius - b.radius).abs() <= zone || h <= zone {
        return None;
    }
    if !on_one_axis(a, b, h) || !holds_rim_walls(a, b, h, zone) {
        return None;
    }
    let row = skin.points().rows().next()?;
    let seam = drawn.map_or(Point3::from_array(*row.first()?), |(start, _)| start);
    let frame = Frame::new(a.centre, z * sense.sign(), seam - a.centre)?;
    let angle = scx_num::fmath::atan((b.radius - a.radius) / h);
    let cone = Cone::new(frame, Length::from_mm(a.radius), angle, sense).ok()?;
    let axis = *frame.z() * sense.sign();
    let wall = |v: f64| (a.centre + axis * v, a.radius + cone.slope() * v, axis);
    let bounds = Extent2d::from_bounds(0.0, 0.0, 1.0, h)?;
    let surface = Surface::Cone(cone);
    // A rim the writer would close on the apex is lost: a ring is no disc.
    if !crate::face::keeps_both_rims(&surface, &bounds) {
        return None;
    }
    let side = match crate::face(&surface, &crate::Bound::Box(bounds), cx) {
        Ok(side) => side,
        Err(e) => return Some(Err(e)),
    };
    let rims: Vec<_> = side
        .body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => {
                let n = c.frame().z().as_vec();
                let n = if n.dot(z) < 0.0 { -n } else { n };
                Some((c.frame().origin(), c.radius().mm(), n))
            }
            _ => None,
        })
        .collect();
    let &[one, two] = rims.as_slice() else {
        return None;
    };
    let near = |c: Point3| z.dot(c - a.centre) < h / 2.0;
    // How far the seam and the rims' ends stand from the starts: a turn of the whole wall, which
    // no centre, radius or normal shows.
    let mut turned = 0.0_f64;
    if let Some((_, open)) = drawn {
        let last = Point3::from_array(*row.last()?);
        let corners =
            [(0.0, seam), (h, last)].map(|(v, start)| (cone.point(Point2::new(0.0, v)), start));
        let ends = side.body.vertices().map(|v| {
            let p = v.point();
            (p, if near(p) { seam } else { last })
        });
        for (p, start) in corners.into_iter().chain(ends) {
            turned = turned.max(p.distance(start));
        }
        turned += open;
    }
    let (low, high) = match (near(one.0), near(two.0)) {
        (true, false) => (one, two),
        (false, true) => (two, one),
        _ => return None,
    };
    let gap = |ring: &Ring, v: f64, rim: (Point3, f64, Vec3)| {
        let on = wall(v);
        ring.from(on.0, on.1, on.2)
            .max(ring.from(rim.0, rim.1, rim.2))
    };
    // The points themselves, the skin's and the cone's, are rounded where they stand.
    let far = a.centre.max_dimension().max(b.centre.max_dimension());
    let round = gamma(64) * a.radius.max(b.radius).max(h).max(far);
    let moved = round_up(gap(a, 0.0, low).max(gap(b, h, high)) + turned + round);
    (moved <= zone / 4.0).then_some(Ok((side, moved)))
}

/// Keep the same section provenance and error accounting for both wall representations.
fn recorded(plan: &Plan, body: Brep, faces: Written, cx: &mut Cx<'_>) -> Made<LoftFaces> {
    if let Some(owed) = faces.cuts.owed {
        cx.scratch.owe(owed, None);
    }
    Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            sources: faces.sources(&plan.sources),
            walls: faces.walls,
            collapsed: faces.collapsed,
            certificate: LoftCertificate {
                limited: plan.limited,
                ..LoftCertificate::plain(plan.v.len(), plan.plain.through, faces.moved)
            },
            warnings: plan
                .warnings
                .iter()
                .copied()
                .chain(faces.necks.iter().map(pinched))
                .chain(plan.off.iter().map(|d| {
                    d.warning(match d.end {
                        End::Start => faces.start,
                        End::End => faces.end,
                    })
                }))
                .collect(),
        },
    }
}

/// The warning of a vertex two lobes of a loft share alone, and where it is.
pub(super) fn pinched(&(v, at): &(VertexId, Point3)) -> Warning {
    Warning {
        entity: Entity::Vertex(v),
        kind: WarningKind::Pinched {
            at: at.to_array().map(Mm::new),
        },
    }
}

/// `sources` with each face's entry repeated for each of its `bands` (one face per band of a
/// wall cut at corners, [`Loft::with_corners`]).
fn banded(sources: Vec<Vec<Vec<usize>>>, bands: usize) -> Vec<Vec<Vec<usize>>> {
    if bands <= 1 {
        return sources;
    }
    sources
        .into_iter()
        .map(|faces| {
            faces
                .into_iter()
                .flat_map(|f| core::iter::repeat_n(f, bands))
                .collect()
        })
        .collect()
}

/// A loft's sections matched and written as curves, with their parameters across the skin.
#[allow(clippy::struct_excessive_bools)] // each a fact of its own
pub(super) struct Plan {
    pub(super) placed: Vec<Placed>,
    /// Whether the sections' pieces are in runs, so that piece `j` of one need not be wall `j`'s.
    pub(super) runs: bool,
    walls: usize,
    /// The sections as curves, wall `j`'s part of each over `[j, j + 1]`.
    pub(super) curves: CompatibleCurves<3>,
    /// The sections' parameters across the skin.
    pub(super) v: Vec<f64>,
    /// The skin through the sections at them.
    pub(super) plain: Skinned<3>,
    /// The limit `plain`'s swell was held to ([`LoftCertificate::limited`]).
    limited: Option<LimitedSwell>,
    /// The ends its skin leaves off their angle.
    off: Vec<Drift>,
    pub(super) ends: [LoftEnd; 2],
    /// Each drafted end's section as given, for its rider ([`DraftEnd`]).
    drafts: [Option<DraftEnd>; 2],
    /// The point the loft runs on to after the last section, its last row collapsed there.
    pub(super) apex: Option<Point3>,
    /// Where each rail the plan was given crosses each section's plane.
    pub(super) crossings: Vec<Vec<Crossing>>,
    /// Each section's given segments under each wall ([`LoftFaces::sources`]).
    pub(super) sources: Vec<Vec<Vec<usize>>>,
    /// Which walls run over several curves of a section.
    several: Vec<bool>,
    /// Where the sections were drawn in parts, for a face each.
    joints: Option<Joints>,
    /// What the match owes (`Matched::owed`); the caller with the operation's `Cx` owes each
    /// ([`Plan::owe`]).
    pub(super) owed: Vec<Owed>,
    /// The match's warnings (`Matched::warnings`), and what was seen of a wall kept all the same
    /// ([`Doubt`]), for the loft's faces ([`LoftFaces::warnings`]).
    pub(super) warnings: Vec<Warning>,
    /// The sections the walls turn a corner at ([`Loft::with_corners`]).
    pub(super) corners: Vec<usize>,
    /// The plain loft along rails across sections some of whose neighbours are equal
    /// ([`held`](super::held)).
    pub(super) held: Option<HeldSections>,
    /// The sections given and those laid in where the one rail turns between them
    /// ([`rail_turns`](super::rail_turns)); `None` where none are.
    pub(super) rows: Option<Rows>,
    /// The shares of the corners the plain loft turns ([`turned_sections`](super::guide::turned_sections)),
    /// where `rows` has them.
    pub(super) turned: Option<Vec<(usize, f64)>>,
    /// Where across the sections the whole wall comes down to one point, in order, once
    /// [`crossing`] has read the skin: the loft is a lobe on either side of each, and the two
    /// share a vertex there and nothing else (PF7206). They stay one lump of one shell, as
    /// faces joined at a vertex do everywhere.
    necks: Vec<f64>,
    /// The walls alone, no caps ([`loft_uncapped`]).
    uncapped: bool,
    /// Uncapped, and the last section is the first again: the walls close on themselves.
    across: bool,
    /// The rules the loft is made by.
    pub(super) rules: LoftRules,
    /// Whether an end is conditioned and the sections are spaced by their curves.
    held_by_curves: bool,
    /// What the wall spaced by its curves is refused for, where this one is made in its place
    /// ([`Plan::read`]).
    instead: Option<LoftError>,
    res: f64,
}

/// The faces of a body as written.
pub(super) struct Written {
    pub(super) start: Option<FaceId>,
    pub(super) end: Option<FaceId>,
    pub(super) walls: Vec<FaceId>,
    /// Where the walls are cut into faces ([`Plan::cuts`]).
    pub(super) cuts: Cuts,
    /// The faces each piece of `cuts` is written as, one after another in `walls`: one per band
    /// across the sections, on every lobe.
    pub(super) bands: usize,
    /// The walls collapsed onto an edge the caps share ([`LoftFaces::collapsed`]).
    pub(super) collapsed: Vec<(usize, EdgeId)>,
    /// The vertices two lobes of the loft share alone, and where they are ([`Plan::necks`]).
    pub(super) necks: Vec<(VertexId, Point3)>,
    /// How far (mm) the walls as written are from the skin given at most, at the same parameters:
    /// 0 for a loft that is not in lobes.
    pub(super) moved: f64,
}

impl Written {
    /// [`LoftFaces::sources`] of `walls`, from the plan's `sources` (one entry per wall for each
    /// section).
    pub(super) fn sources(&self, sources: &[Vec<Vec<usize>>]) -> Vec<Vec<Vec<usize>>> {
        banded(self.cuts.sources(sources), self.bands)
    }
}

/// Where a skin's walls are cut into faces: at every wall's ends and inside a wall where the
/// skin creases (the module doc, "Faces at the skin's creases") or a section was drawn in parts.
pub(super) struct Cuts {
    /// The faces' bounds in `u`, increasing, the skin's ends among them: face `i` is the skin
    /// over `[us[i], us[i + 1]]`.
    pub(super) us: Vec<f64>,
    /// What each face is part of.
    of: Vec<Part>,
    /// [`Owed::SurfaceHealth`] where a full knot inside a wall was read smooth by the sampled
    /// test and left uncut: the face may crease between the lines the test reads.
    pub(super) owed: Option<Owed>,
}

/// What a face of a loft is part of.
#[derive(Clone)]
struct Part {
    /// Its wall.
    wall: usize,
    /// The segments of each section it runs over, where they are not all the wall's: a section was
    /// drawn in parts ([`Joints`]).
    sources: Option<Vec<Vec<usize>>>,
}

impl Cuts {
    /// Cuts each face where every section touches one point inside it ([`touches`]), and says
    /// where that is.
    fn at_touches(
        &mut self,
        skin: &NurbsSurface<3>,
        last: (Point3, Vec3),
        zone: f64,
    ) -> Result<Vec<f64>, LoftError> {
        let faces = self.us.windows(2).zip(&self.of);
        let (mut us, mut of, mut at) = (Vec::new(), Vec::new(), Vec::new());
        for (on, part) in faces {
            let &[lo, hi] = on else { continue };
            us.push(lo);
            of.push(part.clone());
            for t in touches(skin, last, (lo, hi), zone)? {
                us.push(t);
                of.push(part.clone());
                at.push(t);
            }
        }
        us.extend(self.us.last());
        (self.us, self.of) = (us, of);
        Ok(at)
    }

    /// The wall that face `i` is part of.
    pub(super) fn wall(&self, i: usize) -> usize {
        self.of.get(i).map_or(i, |p| p.wall)
    }

    /// `sources` ([`LoftFaces::sources`], one entry per wall for each section) with one entry
    /// per piece the walls are cut into along the sections: each names its wall's.
    pub(super) fn sources(&self, sources: &[Vec<Vec<usize>>]) -> Vec<Vec<Vec<usize>>> {
        sources
            .iter()
            .enumerate()
            .map(|(k, walls)| {
                let of = |p: &Part| match &p.sources {
                    Some(own) => own.get(k).cloned(),
                    None => walls.get(p.wall).cloned(),
                };
                self.of.iter().filter_map(of).collect()
            })
            .collect()
    }
}

impl Plan {
    /// Owes what the match owes ([`Plan::owed`]) on the operation `cx` runs.
    pub(super) fn owe(&self, cx: &mut Cx<'_>) {
        for &owed in &self.owed {
            cx.scratch.owe(owed, None);
        }
    }

    /// Its skin turned at its ends as `leaves` say, its swell as `swell` does, and what it then owes.
    ///
    /// A free wall made again by the heights rises from the first section to the last. Turned it is
    /// taken only where it is proved to do so still ([`rises`]), as one with square ends is: where the free
    /// wall runs almost flat to a near section, an angle that stands it up can take it past that one and
    /// back. What isn't proved is refused, whether or not it does.
    pub(super) fn turn(
        &mut self,
        leaves: Leaves,
        swell: Swell,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Owed>, LoftError> {
        stop.check().map_err(LoftError::Stopped)?;
        let again = self.rules.leave_from_free && leave::of_cubics(&self.plain.surface);
        let Left { skin, limited, off } = leave::left(
            &self.curves,
            &self.v,
            &self.plain,
            leaves,
            swell,
            self.rules.leave_from_free,
            zone,
            stop,
        )?;
        let mut owed = None;
        if again {
            let up = match (self.placed.first(), self.placed.last()) {
                (Some(a), Some(b)) => a.n * (b.origin - a.origin).dot(a.n).signum(),
                _ => return Err(LoftError::Defect(LoftDefect::Matching)),
            };
            let meter = &mut Meter::new(budget, stop);
            let rises = rises(&skin.surface, up, meter)?;
            if rises {
                meter.step(A_POINT * skin.surface.points().points().len())?;
            }
            meter.settle()?;
            if !rises {
                let [first, last] = leaves.ends.map(|l| !l.is_default());
                return Err(LoftError::Refused(LoftRefusal::LeaveFolds { first, last }));
            }
            owed = (!slices::apart(&skin.surface, up)).then_some(Owed::HeightSlices);
        }
        (self.plain, self.limited, self.off) = (skin, limited, off);
        Ok(owed)
    }

    pub(super) fn new(
        sections: &[Section],
        how: &Loft,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        let to = Holds {
            connectors: &how.connectors,
            corners: &how.corners,
            motions: &how.motions,
            ..Holds::by(how.rules)
        };
        Self::build(sections, how.ends, to, doc, budget, stop)
    }

    /// The plan through `sections`, read by the
    /// [`LoftRules::whole_curves`] of `rules`, and on to `apex`, leaving the first by `start`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn to_apex(
        sections: &[Section],
        apex: Point3,
        start: LoftEnd,
        rules: LoftRules,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        leave::plain_only([start, LoftEnd::Free])?;
        Self::build(
            sections,
            [start, LoftEnd::Free],
            Holds {
                apex: Some(apex),
                ..Holds::by(LoftRules::as_saved().with_whole_curves(rules.whole_curves))
            },
            doc,
            budget,
            stop,
        )
    }

    /// The plan through `sections` left and reached by `ends` and held `to` what is given.
    pub(super) fn build(
        sections: &[Section],
        ends: [LoftEnd; 2],
        to: Holds<'_>,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        to.rules.check()?;
        squares_checked(ends)?;
        leave::leaves_of(ends)?;
        corners_checked(to.corners, sections.len(), ends)?;
        if to.apex.is_some()
            && let Some(&section) = to.corners.first()
        {
            return Err(LoftError::Refused(LoftRefusal::Corner { section }));
        }
        let res = doc.resolution().zone().mm();
        let apex = to.apex;
        if apex.is_some_and(|a| !a.is_finite()) {
            return Err(LoftError::Refused(LoftRefusal::NotFinite {
                section: sections.len(),
            }));
        }
        let Matched {
            placed,
            joins,
            crossings,
            mut owed,
            mut warnings,
            drawn,
            ..
        } = matched(sections, to, res, budget, stop)?;
        if let (Some(a), Some(last)) = (apex, placed.last()) {
            // Past the last plane along the loft, or the last wall folds back over it.
            let ahead = (a - last.origin).dot(last.n);
            if ahead.is_nan() || ahead <= res {
                return Err(LoftError::Refused(LoftRefusal::ApexNotAhead));
            }
        }
        let (mut written, walls) = nurbs::written(&placed, joins.as_deref(), apex, res)?;
        let mut curves = CompatibleCurves::from_curves(&written)?;
        // Walls alone whose last section is the first again close on it, taken as the first
        // exactly (`free_sheet`'s rule).
        let across = to.uncapped && written.len() > 2 && returns(&curves, res);
        if across {
            if let Some(&section) = to.corners.first() {
                return Err(LoftError::Refused(LoftRefusal::Corner { section }));
            }
            if let [first, .., last] = written.as_mut_slice() {
                last.clone_from(first);
            }
            curves = CompatibleCurves::from_curves(&written)?;
        }
        let draft_end = |e: LoftEnd, k: Option<usize>| -> Option<DraftEnd> {
            e.draft()?;
            Some(DraftEnd {
                placed: placed.get(k?)?.clone(),
                curve: written.get(k?)?.clone(),
            })
        };
        let drafts = [
            draft_end(ends[0], Some(0)),
            draft_end(ends[1], placed.len().checked_sub(1)),
        ];
        let joined = joins.as_deref();
        let sources = super::section::sources(sections, &placed, joined)?;
        // The walls of several curves, one curve drawn in parts being one.
        let walls_of = |s: &[Vec<Vec<usize>>]| -> Vec<bool> {
            let several = |j: usize| s.iter().any(|s| s.get(j).is_some_and(|w| w.len() > 1));
            (0..walls).map(several).collect()
        };
        let (several, joints) = match &drawn {
            Some(drawn) => {
                let whole: Vec<Section> = drawn.iter().map(|d| d.section.clone()).collect();
                let of = super::section::sources(&whole, &placed, joined)?;
                let as_drawn = (drawn.as_slice(), placed.as_slice());
                let joints = Joints::new(sections, as_drawn, &written, res, budget, stop)?;
                (walls_of(&of), joints)
            }
            None => (walls_of(&sources), None),
        };
        // A loft along rails, one that may cross itself, and one with corners, motions or an apex
        // keep the spacing by the control points, and so does one with conditioned ends unless its own
        // rule is asked for: 0.11.0 stored `curve_spacing` with such lofts and did not use it.
        let free = ends.iter().all(LoftEnd::is_free);
        // The ends the wall is made with. Leaves turn it afterwards ([`Plan::turn`]), by their rule the
        // free wall as it is built.
        let leaves = ends.iter().all(|e| e.conditioned().is_none());
        let from_free = !free && leaves && to.rules.leave_from_free;
        let own = if from_free { [LoftEnd::Free; 2] } else { ends };
        let curved = to.again
            && to.motions.is_empty()
            && to.corners.is_empty()
            && apex.is_none()
            && (free || from_free || to.rules.curve_spacing_at_ends);
        let spaced = to
            .rules
            .with_curve_spacing(to.rules.curve_spacing && curved);
        let planes = section_planes(&placed, apex);
        if let Some(even) = even(&curves, Some(&planes), true, spaced)? {
            curves = even;
        }
        let held_by_curves = !free && by_curves(&curves, Some(&planes), true, spaced);
        let mut instead = None;
        let ((v, plain, by_height), doubt) = if to.motions.is_empty() {
            let made = plain_loft(
                &curves, &placed, apex, own, &drafts, to.corners, across, to.again, spaced, res,
                budget, stop,
            );
            match made {
                Err(e) if held_by_curves && runs_through(&e) => {
                    let made = held_by_heights(
                        &curves, &planes, &placed, ends, &drafts, spaced, res, budget, stop,
                    )?;
                    instead = Some(e);
                    (made.ok_or(e)?, None)
                }
                made => made?,
            }
        } else if apex.is_none() && !across && ends.iter().all(LoftEnd::is_free) {
            let made = skin_moving(&curves, to.motions, to.corners, budget, stop)?;
            (made, None)
        } else {
            return Err(LoftError::Defect(LoftDefect::Matching));
        };
        // (what the free wall owes and what was seen of it is not said of the turned one, which is read
        // for itself)
        if !from_free || apex.is_some() {
            owed.extend(by_height);
            warnings.extend(doubt.as_ref().map(Doubt::warning));
        }
        Ok(Self {
            placed,
            runs: joins.is_some(),
            walls,
            curves,
            v,
            plain,
            limited: None,
            off: Vec::new(),
            ends,
            drafts,
            apex,
            crossings,
            sources,
            several,
            joints,
            owed,
            warnings,
            corners: to.corners.to_vec(),
            held: None,
            rows: None,
            turned: None,
            necks: Vec::new(),
            uncapped: to.uncapped,
            across,
            rules: to.rules,
            held_by_curves,
            instead,
            res,
        })
    }

    /// How many walls there are: one for each piece of a matched section, or for each of its runs.
    pub(super) const fn walls(&self) -> usize {
        self.walls
    }

    /// Where in `v` the skin's walls are cut into bands: at each corner's parameter ([`Loft::with_corners`]).
    fn bands(&self) -> Vec<f64> {
        let at = |&k: &usize| self.v.get(k).copied();
        self.corners.iter().filter_map(at).collect()
    }

    /// The skin through `wires` at the parameters `v`, with the plan's ends, turning a corner at
    /// each of the wires `corners` (free ends only).
    pub(super) fn skin(
        &self,
        wires: &CompatibleCurves<3>,
        v: &[f64],
        corners: &[usize],
    ) -> Result<Skinned<3>, LoftError> {
        skin_between(
            end_normals(&self.placed),
            self.ends,
            self.drafts.each_ref().map(Option::as_ref),
            wires,
            v,
            corners,
            self.rules,
            self.res,
        )
    }

    /// Lays the sections of `rows` in between those given: the plain loft is through them all.
    pub(super) fn lay_in(
        &mut self,
        rows: Rows,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        self.curves = rows.curves(&self.curves)?;
        for (k, laid) in rows.laid() {
            let curve = self.curves.curve(*k).ok_or(bad)?;
            let across = points_of(&curve)
                .into_iter()
                .find_map(|p| (p - laid.at).normalized())
                .ok_or(bad)?
                .as_vec();
            let a = (across - laid.normal * across.dot(laid.normal))
                .normalized()
                .ok_or(bad)?
                .as_vec();
            if *k > self.placed.len() {
                return Err(bad);
            }
            // (no pieces: a row laid in is met on its curve)
            self.placed.insert(
                *k,
                Placed {
                    origin: laid.at,
                    a,
                    s: laid.normal.cross(a),
                    n: laid.normal,
                    pieces: Vec::new(),
                },
            );
        }
        self.rows = Some(rows);
        self.relaid(budget, stop)
    }

    /// Makes the plain loft again, through the sections and with the ends there are now.
    pub(super) fn relaid(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), LoftError> {
        // a rail loft's: its wall is not made again (`Holds::again`)
        let ((v, plain, by_height), _) = plain_loft(
            &self.curves,
            &self.placed,
            self.apex,
            self.ends,
            &self.drafts,
            &[],
            self.across,
            false,
            self.rules.with_curve_spacing(false),
            self.res,
            budget,
            stop,
        )?;
        (self.v, self.plain) = (v, plain);
        self.owed.extend(by_height);
        Ok(())
    }

    /// The plain loft through the sections laid out as `curves` without the turns of `rolled`
    /// ([`Rolled::unrolled`]), with the plan's own ends.
    pub(super) fn unrolled(
        &self,
        curves: &CompatibleCurves<3>,
        rolled: &Rolled,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<At, LoftError> {
        let laid = |k: usize, p: &Placed| Placed {
            origin: rolled.point_back(k, p.origin),
            a: rolled.way_back(k, p.a),
            s: rolled.way_back(k, p.s),
            n: rolled.way_back(k, p.n),
            pieces: p.pieces.clone(),
        };
        let placed: Vec<Placed> = self
            .placed
            .iter()
            .enumerate()
            .map(|(k, p)| laid(k, p))
            .collect();
        let mut drafts = self.drafts.clone();
        let last = placed.len().saturating_sub(1);
        for (d, k) in drafts.iter_mut().zip([0, last]) {
            if let Some(d) = d {
                let points: Vec<Point3> = points_of(&d.curve)
                    .into_iter()
                    .map(|p| rolled.point_back(k, p))
                    .collect();
                d.curve = with_points(&d.curve, &points)?;
                d.placed = laid(k, &d.placed);
            }
        }
        let apex = self.apex.map(|a| rolled.point_back(placed.len(), a));
        let (made, _) = plain_loft(
            curves,
            &placed,
            apex,
            self.ends,
            &drafts,
            &[],
            false,
            false,
            self.rules.with_curve_spacing(false),
            self.res,
            budget,
            stop,
        )?;
        Ok(made)
    }

    /// The body bounded by `skin`'s walls and the plane caps of its first and last rows; with
    /// an apex, the walls close on it, each by a collapsed edge, and there is no last cap.
    /// `flat` says which walls are planes ([`Flat`]). An uncapped plan's is the walls alone, a
    /// sheet.
    pub(super) fn body(
        &self,
        cx: &mut Cx<'_>,
        skin: &NurbsSurface<3>,
        flat: Flat,
    ) -> Result<(Brep, Written), MakeError> {
        self.body_cut(cx, skin, flat, &self.bands())
    }

    /// [`Plan::body`] of a `skin` that turns a corner across the sections at each `v` of `bands`,
    /// its walls cut into faces there.
    pub(super) fn body_cut(
        &self,
        cx: &mut Cx<'_>,
        skin: &NurbsSurface<3>,
        flat: Flat,
        bands: &[f64],
    ) -> Result<(Brep, Written), MakeError> {
        let (Some(first), Some(last)) = (self.placed.first(), self.placed.last()) else {
            return Err(LoftError::Defect(LoftDefect::Matching).into());
        };
        // Each end's plane through a point of the skin on it: its frame's origin may be far off
        // along the plane, and a height over it as far off by rounding.
        let caps = {
            let row = skin.points().rows().next();
            let end = |p: Option<&[f64; 3]>, on: &Placed| {
                (p.map_or(on.origin, |&p| Point3::from_array(p)), on.n)
            };
            [
                end(row.and_then(<[_]>::first), first),
                end(row.and_then(<[_]>::last), last),
            ]
        };
        let mut cuts = self.cuts_for(skin, cx)?;
        // The walls pinched to a point where the sections touch (PF3286).
        let touched = match (flat, self.apex) {
            (Flat::Solid(zone) | Flat::Uncapped(zone), None) => {
                cuts.at_touches(skin, caps[1], zone)?
            }
            _ => Vec::new(),
        };
        let refined = refined_across(skin, &cuts.us)?;
        let skin = refined.as_ref().unwrap_or(skin);
        let knotted = knotted_along(skin, &touched)?;
        let skin = knotted.as_ref().unwrap_or(skin);
        let mut asm = if self.uncapped {
            Assembly::one_sheet(cx.doc)?
        } else {
            Assembly::new(cx.doc)?
        };
        // The corners and sides the sections share within the zone are shared exactly (PF3059).
        let snapped = match (flat, self.apex) {
            (Flat::Solid(zone) | Flat::Uncapped(zone), None) => snapped_met(skin, caps, zone)?,
            _ => None,
        };
        let skin = snapped.as_ref().unwrap_or(skin);
        // The corners the sections share (PF3059): a solid's walls meet there at one vertex.
        let inner = match (flat, self.apex) {
            (Flat::Solid(zone) | Flat::Uncapped(zone), None) => {
                met_columns(skin, &cuts.us, true, zone)?
            }
            _ => Vec::new(),
        };
        // The faces of walls joined from several given segments, whose rows are written over
        // their own length (PF3602, `grid`'s module doc).
        let own_length: Vec<bool> = cuts
            .of
            .iter()
            .map(|p| self.several.get(p.wall) == Some(&true))
            .collect();
        let pinched = |at| MakeError::from(LoftError::Refused(LoftRefusal::Pinched { at }));
        if let Some(&at) = self.necks.first()
            && !inner.is_empty()
        {
            // Two lobes that share a line of the sections too, not the point alone.
            return Err(pinched(at));
        }
        let lobes = lobes(skin, &self.necks)?;
        let moved = lobes.iter().fold(0.0_f64, |m, l| m.max(l.moved));
        let (mut start, mut end, mut necks) = (None, None, Vec::new());
        let (mut gone, mut omitted) = (Vec::new(), Vec::new());
        let mut faces: Vec<(usize, Vec<FaceId>)> = Vec::new();
        let count = lobes.len();
        for (k, lobe) in lobes.into_iter().enumerate() {
            let before = necks.last().copied().map(|(v, _)| Tip::On(v));
            let on = lobe.skin.domain();
            let inside = |v: &f64| on.y_min() < *v && *v < on.y_max();
            let vs: Vec<f64> = core::iter::once(on.y_min())
                .chain(bands.iter().copied().filter(inside))
                .chain(core::iter::once(on.y_max()))
                .collect();
            let made = Grid {
                skin: &lobe.skin,
                us: &cuts.us,
                vs: &vs,
                round: true,
                across: self.across,
                shift: 0,
                points: Points {
                    rows: [before, lobe.tip.or(self.apex).map(Tip::At)],
                    columns: [None, None],
                    inner: inner.clone(),
                },
                flat,
                own_length: &own_length,
            }
            .write(&mut asm, cx)?;
            if let Some(p) = lobe.tip {
                necks.push((
                    made.tips[1].ok_or(LoftError::Defect(LoftDefect::Matching))?,
                    p,
                ));
            }
            if count > 1
                && let (false, Some(&at)) = (made.omitted.is_empty(), self.necks.first())
            {
                return Err(pinched(at));
            }
            let cap = |p: &Placed, out: Vec3| Cap {
                origin: p.origin,
                out,
                x: p.a,
            };
            if k == 0 && !self.uncapped {
                let cap = cap(first, -first.n);
                start = Some(cap_face(&mut asm, cap, false, &[&made.rows[0]])?);
            }
            if k + 1 == count && self.apex.is_none() && !self.uncapped {
                end = Some(cap_face(
                    &mut asm,
                    cap(last, last.n),
                    true,
                    &[&made.rows[1]],
                )?);
            }
            faces.push((vs.len() - 1, made.faces));
            gone.extend(made.gone);
            omitted = made.omitted;
        }
        // Column after column, each from the first band to the last, across the lobes.
        let bands = faces.iter().map(|(n, _)| n).sum();
        let walls = match faces.as_mut_slice() {
            [(_, only)] => core::mem::take(only),
            lobes => (0..cuts.of.len())
                .flat_map(|j| {
                    lobes
                        .iter()
                        .flat_map(move |(n, faces)| faces.iter().skip(j * n).take(*n).copied())
                })
                .collect(),
        };
        // A collapsed wall has no face, and is left out of the sources too; its pick carries to
        // the edge in its place, where the caps leave one.
        let collapsed = gone
            .iter()
            .filter_map(|&(k, e)| Some((cuts.of.get(k)?.wall, e)))
            .collect();
        let mut k = 0;
        cuts.of.retain(|_| {
            k += 1;
            !omitted.contains(&(k - 1))
        });
        let body = if self.uncapped {
            asm.finish()?
        } else {
            finish_solid(asm)?
        };
        let written = Written {
            start,
            end,
            walls,
            cuts,
            bands,
            collapsed,
            necks,
            moved,
        };
        Ok((body, written))
    }
}

impl Plan {
    /// The open sheet of `skin`'s walls alone, with no caps: each wall's first and last rows
    /// are the sheet's boundary (the pin's skin primitive without `cap`).
    pub(super) fn sheet(
        &self,
        cx: &mut Cx<'_>,
        skin: &NurbsSurface<3>,
    ) -> Result<(Brep, Vec<FaceId>, Cuts), MakeError> {
        let dom = skin.domain();
        let cuts = self.cuts_for(skin, cx)?;
        let refined = refined_across(skin, &cuts.us)?;
        let skin = refined.as_ref().unwrap_or(skin);
        let mut asm = Assembly::one_sheet(cx.doc)?;
        let vs: Vec<f64> = core::iter::once(dom.y_min())
            .chain(self.bands())
            .chain(core::iter::once(dom.y_max()))
            .collect();
        let Cells { faces: walls, .. } = Grid {
            skin,
            us: &cuts.us,
            vs: &vs,
            round: true,
            across: false,
            shift: 0,
            points: Points {
                rows: [None, self.apex.map(Tip::At)],
                columns: [None, None],
                inner: Vec::new(),
            },
            flat: Flat::Skin,
            own_length: &[],
        }
        .write(&mut asm, cx)?;
        Ok((asm.finish()?, walls, cuts))
    }

    /// Where `skin`'s walls are cut into faces: wall `j`'s part of every section is over
    /// `[j, j + 1]`, and inside it the skin is cut at each knot of full multiplicity where it
    /// creases (the module doc, "Faces at the skin's creases"), and where a section's curve was
    /// drawn in parts ([`Joints`]).
    pub(super) fn cuts(
        &self,
        skin: &NurbsSurface<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Cuts, LoftError> {
        let (creases, owed) = creases(skin, (0.0, self.walls() as f64));
        let joints = self.joints.as_ref().map(|j| (j, Some(skin)));
        let (us, of) = self.parts(&creases, joints, budget, stop)?;
        Ok(Cuts { us, of, owed })
    }

    /// [`Plan::cuts`] on what `cx` allows.
    fn cuts_for(&self, skin: &NurbsSurface<3>, cx: &mut Cx<'_>) -> Result<Cuts, LoftError> {
        let mut budget = cx.budget();
        let cuts = self.cuts(skin, &mut budget, cx.stop);
        cx.scratch.note_charged(budget.used());
        cuts
    }

    /// The walls cut at the `creases` in them and at the `joints`, as [`Cuts::us`] and
    /// [`Cuts::of`]. A wall of the skin beside the joints that is left out of the body
    /// ([`left_out`]) is not cut at them: nothing would use the edge between its parts.
    fn parts(
        &self,
        creases: &[f64],
        joints: Option<(&Joints, Option<&NurbsSurface<3>>)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<f64>, Vec<Part>), LoftError> {
        let meter = &mut Meter::new(budget, stop);
        let mut us = vec![0.0];
        let mut of = Vec::new();
        for wall in 0..self.walls() {
            let (lo, hi) = (wall as f64, (wall + 1) as f64);
            for t in creases.iter().copied().chain([hi]) {
                let from = us.last().copied().unwrap_or(lo);
                if !(from < t && t <= hi) {
                    continue;
                }
                let Some((joints, skin)) = joints else {
                    us.push(t);
                    of.push(Part {
                        wall,
                        sources: None,
                    });
                    continue;
                };
                let own: Vec<Vec<usize>> = self
                    .sources
                    .iter()
                    .map(|s| s.get(wall).cloned().unwrap_or_default())
                    .collect();
                let mut inside = joints.inside((from, t), meter)?;
                if let (Some(skin), false) = (skin, inside.is_empty()) {
                    meter.step(skin.points().points().len())?;
                    if left_out(skin, (from, t), self.uncapped, self.res)? {
                        inside.clear();
                    }
                }
                let mut a = from;
                for b in inside.into_iter().chain([t]) {
                    us.push(b);
                    of.push(Part {
                        wall,
                        sources: Some(joints.sources(&own, (a, b), meter)?),
                    });
                    a = b;
                }
            }
        }
        meter.settle()?;
        Ok((us, of))
    }

    /// Where the walls of a loft that creases in none of them are cut into faces.
    pub(super) fn drawn_walls(&self, cx: &mut Cx<'_>) -> Result<Cuts, LoftError> {
        let mut budget = cx.budget();
        let made = self.parts(
            &[],
            self.joints.as_ref().map(|j| (j, None)),
            &mut budget,
            cx.stop,
        );
        cx.scratch.note_charged(budget.used());
        let (us, of) = made?;
        Ok(Cuts { us, of, owed: None })
    }
}

/// A loft's skin from one end or neck to the next.
pub(super) struct Lobe<'a> {
    pub(super) skin: Cow<'a, NurbsSurface<3>>,
    /// The point its last row is, where it ends in a neck.
    pub(super) tip: Option<Point3>,
    /// How far (mm) a point of it is from the point of the whole skin at the same parameters, at
    /// most.
    pub(super) moved: f64,
}

/// `skin` cut at each of `necks`, its rows there drawn together to the point they are but for what
/// its slices differ by from copies of one shape.
///
/// A row drawn together moves the skin all along the lobe, not in the row alone: at the sections
/// inside the lobe too. A point of the lobe is a mean of its control points by weights that are not
/// changed, so it moves no farther than the control point that moves most ([`Lobe::moved`]).
pub(super) fn lobes<'a>(
    skin: &'a NurbsSurface<3>,
    necks: &[f64],
) -> Result<Vec<Lobe<'a>>, MakeError> {
    if necks.is_empty() {
        return Ok(vec![Lobe {
            skin: Cow::Borrowed(skin),
            tip: None,
            moved: 0.0,
        }]);
    }
    let dom = skin.domain();
    let ends: Vec<f64> = core::iter::once(dom.y_min())
        .chain(necks.iter().copied())
        .chain(core::iter::once(dom.y_max()))
        .collect();
    let failed = |e| MakeError::from(LoftError::from(e));
    let cut = rounding_of_cuts(skin);
    let mut out: Vec<Lobe<'a>> = Vec::with_capacity(necks.len() + 1);
    for w in ends.windows(2) {
        let &[a, b] = w else { continue };
        let on = Extent2d::from_bounds(dom.x_min(), a, dom.x_max(), b)
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let piece = skin.restrict(&on).map_err(failed)?;
        let mut net = piece.points().clone();
        let last = net.ncols().saturating_sub(1);
        let row: Vec<Point3> = net
            .column(last)
            .into_iter()
            .flatten()
            .copied()
            .map(Point3::from_array)
            .collect();
        let tip = (b < dom.y_max()).then(|| mean(&row));
        let before = out.last().and_then(|l| l.tip);
        let mut drawn = 0.0_f64;
        let mut draw = |x: &mut [f64; 3], p: Point3| {
            let by = (Point3::from_array(*x) - p).to_array();
            // Each difference is rounded once.
            drawn = drawn.max(round_up(norm3_upper(by) * (1.0 + gamma(2))));
            *x = p.to_array();
        };
        for i in 0..net.nrows() {
            let Some(line) = net.row_mut(i) else { continue };
            if let (Some(p), Some(x)) = (before, line.first_mut()) {
                draw(x, p);
            }
            if let (Some(p), Some(x)) = (tip, line.last_mut()) {
                draw(x, p);
            }
        }
        out.push(Lobe {
            skin: Cow::Owned(piece.with_points(net).map_err(failed)?),
            tip,
            moved: round_up(drawn + cut),
        });
    }
    Ok(out)
}

/// How far (mm) the rounding of two cuts of `skin` across its sections moves a point of the piece
/// between them, at most. A cut puts a knot in at most as often as the degree, and each time a
/// control point is a mean of two neighbours, in at most 16 roundings of the largest; a weight is
/// one too, and divides the point.
fn rounding_of_cuts(skin: &NurbsSurface<3>) -> f64 {
    let (points, weights) = stored(skin);
    let reach = points
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let (low, high) = weights.map_or((1.0, 1.0), |w| {
        w.points()
            .iter()
            .fold((f64::INFINITY, 0.0_f64), |(a, b), &w| (a.min(w), b.max(w)))
    });
    // Three coordinates, the point's part and the weight's, two cuts.
    let steps = 3 * 2 * 2 * 16 * skin.degree(ParamAxis::V);
    let reach = if weights.is_some() {
        reach / low
    } else {
        reach
    };
    round_up(gamma(steps) * reach * (high / low))
}

/// Where `skin` creases strictly between `lo` and `hi` along its sections, at whole numbers (the
/// walls' joints of a [`Plan`]'s skin, cut whatever the skin does there) apart: each knot of full
/// multiplicity [`creased_at`] reads creased, increasing. [`Owed::SurfaceHealth`] where one was
/// read smooth by its samples and left out ([`Cuts::owed`]).
pub(super) fn creases(skin: &NurbsSurface<3>, (lo, hi): (f64, f64)) -> (Vec<f64>, Option<Owed>) {
    let p = skin.degree(ParamAxis::U);
    let mut owed = None;
    // perf: test 4 at each full knot inside a wall: +4.9% on a loft of three circles
    // (5.16M -> 5.42M instructions, their quarter knots read and left whole).
    let at = skin
        .knot_vector(ParamAxis::U)
        .breakpoints()
        .filter(|&(t, m)| m >= p && t > lo && t < hi && t != t.floor())
        .map(|(t, _)| t)
        .filter(|&t| {
            let creased = creased_at(skin, ParamAxis::U, t);
            if !creased {
                // Owed::SurfaceHealth: read smooth by test 4's samples, as the pin's
                // CalculateContinuities reads it, and left in one face.
                owed = Some(Owed::SurfaceHealth);
            }
            creased
        })
        .collect();
    (at, owed)
}

/// How many times [`refined_across`] halves every span across the sections at most: the pin's
/// `REFINE_ACROSS_SECTIONS` (three halvings bound the extra control points).
const REFINE_ACROSS: usize = 3;

/// `skin` (`u` along its sections, `v` across them) with a knot at the middle of every span
/// across the sections, up to [`REFINE_ACROSS`] times, while the net of one of its faces (the
/// skin over `[us[i], us[i + 1]]`) turns back along a row or a column
/// ([`net_turns_back`], each read as open); `None` where none does, or for a skin of degree 1
/// across, whose net is the skin (the module doc, "A net that turns back across the
/// sections"). The pin's `refined_across_sections` with its `net_turns_back`.
pub(super) fn refined_across(
    skin: &NurbsSurface<3>,
    us: &[f64],
) -> Result<Option<NurbsSurface<3>>, MakeError> {
    if skin.degree(ParamAxis::V) < 2 {
        return Ok(None);
    }
    let failed = |e| MakeError::from(LoftError::from(e));
    let turns_back = |s: &NurbsSurface<3>| -> Result<bool, MakeError> {
        let dom = s.domain();
        for w in us.windows(2) {
            let &[u0, u1] = w else { continue };
            let cell = Extent2d::from_bounds(u0, dom.y_min(), u1, dom.y_max())
                .ok_or(MakeError::Defect(Defect::Interval))?;
            if net_turns_back(&s.restrict(&cell).map_err(failed)?) {
                return Ok(true);
            }
        }
        Ok(false)
    };
    let mut refined: Option<NurbsSurface<3>> = None;
    for _ in 0..REFINE_ACROSS {
        let current = refined.as_ref().unwrap_or(skin);
        if !turns_back(current)? {
            break;
        }
        let knots: Vec<f64> = current
            .knot_vector(ParamAxis::V)
            .breakpoints()
            .map(|(t, _)| t)
            .collect();
        let mut next = current.clone();
        for w in knots.windows(2) {
            let &[a, b] = w else { continue };
            let mid = a + (b - a) * 0.5;
            if a < mid && mid < b {
                next = next.insert_knot(ParamAxis::V, mid, 1).map_err(failed)?;
            }
        }
        refined = Some(next);
    }
    Ok(refined)
}

/// `skin` with each of `at`, inside its domain along the sections, a knot as many times over as
/// the degree; `None` where each is one. The walls either side of a touch then start on rows of
/// this net, so what [`snapped_met`] makes one point is one point in both, bit for bit: a cut
/// made after it takes rows of its own, which lie on the touch only to a rounding (PF3286).
// perf: a knot insertion a touch, which the walls' cut there is then spared (PF3286).
fn knotted_along(skin: &NurbsSurface<3>, at: &[f64]) -> Result<Option<NurbsSurface<3>>, LoftError> {
    let p = skin.degree(ParamAxis::U);
    let mut knotted: Option<NurbsSurface<3>> = None;
    for &t in at {
        let current = knotted.as_ref().unwrap_or(skin);
        let missing = p.saturating_sub(current.knot_vector(ParamAxis::U).multiplicity(t));
        if missing > 0 {
            knotted = Some(current.insert_knot(ParamAxis::U, t, missing)?);
        }
    }
    Ok(knotted)
}

/// Refuses a square end whose weight is not a finite number above 0
/// ([`LoftRefusal::Weight`]) or whose order is outside 1 to [`SQUARE_MOST_ORDER`]
/// ([`LoftRefusal::Order`]), the start first.
pub(super) fn squares_checked(ends: [LoftEnd; 2]) -> Result<(), LoftError> {
    for (end, e) in [End::Start, End::End].into_iter().zip(ends) {
        if let Some((weight, order, angle)) = e.conditioned() {
            if !(weight.is_finite() && weight > 0.0) {
                return Err(LoftError::Refused(LoftRefusal::Weight {
                    end,
                    value: weight,
                }));
            }
            if !(1..=SQUARE_MOST_ORDER).contains(&order) {
                return Err(LoftError::Refused(LoftRefusal::Order { end, order }));
            }
            if angle.is_nan() || angle.abs() > DRAFT_MOST_ANGLE {
                return Err(LoftError::Refused(LoftRefusal::Draft { end, value: angle }));
            }
        }
    }
    Ok(())
}

/// The plain loft through `curves`, the `placed` sections and `apex`: its parameters, its skin,
/// what the choice of them owes, and what was seen against it. `again` is [`FreeEnds::look`].
#[allow(clippy::too_many_arguments)] // (the plan's parts, before there is a plan)
fn plain_loft(
    curves: &CompatibleCurves<3>,
    placed: &[Placed],
    apex: Option<Point3>,
    ends: [LoftEnd; 2],
    drafts: &[Option<DraftEnd>; 2],
    corners: &[usize],
    across: bool,
    again: bool,
    rules: LoftRules,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(At, Option<Doubt>), LoftError> {
    let planes = section_planes(placed, apex);
    // Free ends may leave toward their neighbours where the free skin goes behind an end plane (#29644).
    let free = free_ends(ends, corners, apex, across);
    let mut leave = |v: &[f64], ends: [bool; 2], degree| skin_chord_ends(curves, v, ends, degree);
    skinned(
        curves,
        Some(&planes),
        true,
        rules,
        res,
        |v| {
            skin_between(
                end_normals(placed),
                ends,
                drafts.each_ref().map(Option::as_ref),
                curves,
                v,
                corners,
                rules,
                res,
            )
        },
        free.then_some(FreeEnds {
            leave: &mut leave,
            degree: MAX_DEGREE,
            look: again,
            cubic: true,
        }),
        budget,
        stop,
    )
}

/// Whether `e` says that a wall runs through itself or comes back through an end section: no solid has
/// such a wall. One that only folds over, or turns too sharply, is another matter.
const fn runs_through(e: &LoftError) -> bool {
    matches!(
        e,
        LoftError::Refused(
            LoftRefusal::BackThroughEnd { .. }
                | LoftRefusal::WallsCross { .. }
                | LoftRefusal::PassesThrough { .. }
        )
    )
}

/// The wall of cubics at the heights of the sections' `planes` ([`by_heights`]) with its `ends` square
/// or drafted, of order 1; `None` where an end asks for anything else, or there is no such wall.
#[allow(clippy::too_many_arguments)] // (the plan's parts, before there is a plan)
fn held_by_heights(
    curves: &CompatibleCurves<3>,
    planes: &[SectionPlane],
    placed: &[Placed],
    ends: [LoftEnd; 2],
    drafts: &[Option<DraftEnd>; 2],
    rules: LoftRules,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<At>, LoftError> {
    let first_order = |e: &LoftEnd| e.is_free() || matches!(e.conditioned(), Some((_, 1, _)));
    if !ends.iter().all(first_order) {
        return Ok(None);
    }
    let last = curves.count().saturating_sub(1);
    let at = |heights: &[f64]| -> Result<[HeldEnd; 2], LoftError> {
        let one = |end: End, rows: [usize; 2]| -> Result<HeldEnd, LoftError> {
            let drafts = drafts.each_ref().map(Option::as_ref);
            let normals = end_normals(placed);
            let edge = held(
                end, normals, ends, drafts, curves, heights, rows, rules, res,
            )?;
            let Edge::Held(points) = edge else {
                return Ok(None);
            };
            let along = |h: &Held<3>| match h {
                Held::Tangent { d1 } => Some(Vec3::from_array(*d1)),
                _ => None,
            };
            let along: Option<Vec<Vec3>> = points.iter().map(along).collect();
            along
                .map(Some)
                .ok_or(LoftError::Defect(LoftDefect::Matching))
        };
        Ok([
            one(End::Start, [0, 1])?,
            one(End::End, [last, last.saturating_sub(1)])?,
        ])
    };
    by_heights(curves, planes, at, budget, stop)
}

/// The planes of the `placed` sections, and the `apex`, which has none.
fn section_planes(placed: &[Placed], apex: Option<Point3>) -> Vec<SectionPlane> {
    let planes = placed.iter().map(|p| (p.origin, Some(p.n)));
    planes.chain(apex.map(|a| (a, None))).collect()
}

/// Whether nothing holds the ends of a loft: no condition, corner or apex, and its walls do not close on
/// themselves.
fn free_ends(ends: [LoftEnd; 2], corners: &[usize], apex: Option<Point3>, across: bool) -> bool {
    !across && ends.iter().all(LoftEnd::is_free) && corners.is_empty() && apex.is_none()
}

/// The normals of the first and last of the `placed` sections' planes.
fn end_normals(placed: &[Placed]) -> [Option<Vec3>; 2] {
    [placed.first().map(|p| p.n), placed.last().map(|p| p.n)]
}

/// The skin through `wires` at the parameters `v` that leaves its first row and reaches its last
/// by `ends`, a square end square to the plane of normal `normals[0]` (the first row's) or
/// `normals[1]` (the last row's), either way round. The solid loft's and the sheet's
/// ([`loft_sheet_with_ends`](super::sheet::loft_sheet_with_ends)) one skin with ends.
pub(super) fn skin_between(
    normals: [Option<Vec3>; 2],
    ends: [LoftEnd; 2],
    drafts: [Option<&DraftEnd>; 2],
    wires: &CompatibleCurves<3>,
    v: &[f64],
    corners: &[usize],
    rules: LoftRules,
    res: f64,
) -> Result<Skinned<3>, LoftError> {
    let count = wires.count();
    let orders = ends.map(|e| e.conditioned().map_or(0, |(_, order, _)| order));
    let last = count.saturating_sub(1);
    let start = held(
        End::Start,
        normals,
        ends,
        drafts,
        wires,
        v,
        [0, 1],
        rules,
        res,
    )?;
    let end = held(
        End::End,
        normals,
        ends,
        drafts,
        wires,
        v,
        [last, last.saturating_sub(1)],
        rules,
        res,
    )?;
    // A tangent alone at each end is the skin as it always was; a higher order fixes the
    // derivatives past the first too, on the pin's knots with each end's parameter repeated
    // once per derivative, of degree `max(3, order + 1)` (`skin_through_hermite`).
    let [o0, o1] = orders;
    if !corners.is_empty() {
        // Free ends only (`corners_checked`, and the rail loft's own test): each piece between
        // corners on its own ([`Loft::with_corners`]).
        return Ok(skin_cornered(wires, v, MAX_DEGREE, corners)?);
    }
    if o0.max(o1) <= 1 {
        let squares = o0 + o1;
        let degree = (count + squares).saturating_sub(1).min(MAX_DEGREE);
        return Ok(skin(wires, v, degree, &Skin::Open { start, end })?);
    }
    let degree = (o0.max(o1) + 1).max(MAX_DEGREE);
    let knots = averaging_repeated(v, degree, o0, o1).map_err(|e| {
        SkinError::Fit(SurfaceFitError::Fit {
            axis: ParamAxis::V,
            cause: e,
        })
    })?;
    Ok(skin_open_on(wires, v, &knots, &start, &end)?)
}

/// The skin through `wires` at the parameters `v` whose first and last ends, as `leave` asks,
/// leave toward their neighbouring sections, the other ends free (the pin's chord end
/// condition, #29644 `skinned_surface_with_chord_ends`): at the first section each control
/// point's derivative across it is the step to the same control point of the second section over
/// their parameters' step, at the last the step from the one before. On rational rows the step
/// is the homogeneous one, `(w P)` and `w` alike, so the end leaves along the straight step
/// between the two sections' homogeneous nets. Of degree `degree` at most, one more column per
/// end held, as [`skin_between`] makes a tangent end.
///
/// The free skin's ends follow its interpolant, which on sections that step far sideways for a
/// small step along their normal can leave an end section backwards (#15863); here such an end
/// leaves along the straight step to its neighbour, which moves on from the end section's
/// plane wherever the neighbour lies beyond it ([`super::slab`] takes it where the free skin
/// goes behind an end plane).
///
/// # Errors
///
/// [`LoftRefusal::NoSide`] for an end whose parameter step to its neighbour is not a positive
/// finite number (the pin's `LoftChordEndNoStep`), [`LoftRefusal::NotFinite`] naming the
/// neighbouring section where a step over it overflows (the pin's `LoftChordEndNotFinite`), and
/// the skin's own errors.
pub(super) fn skin_chord_ends(
    wires: &CompatibleCurves<3>,
    v: &[f64],
    leave: [bool; 2],
    degree: usize,
) -> Result<Skinned<3>, LoftError> {
    let count = wires.count();
    let cp = wires.knot_vector().point_count();
    let bad = || LoftError::Defect(LoftDefect::Matching);
    // (the pin refuses fewer than two sections, `LoftChordEndSections`; the slab takes three)
    let last = count.checked_sub(1).filter(|&k| k >= 1).ok_or_else(bad)?;
    let edge = |end: End, rows: [usize; 2]| -> Result<Edge<3>, LoftError> {
        let [at, next] = rows;
        let (Some(&ta), Some(&tb)) = (v.get(at), v.get(next)) else {
            return Err(bad());
        };
        // The step from the end section to its neighbour, along the loft.
        let dt = match end {
            End::Start => tb - ta,
            End::End => ta - tb,
        };
        if !(dt > 0.0 && dt.is_finite()) {
            return Err(LoftError::Refused(LoftRefusal::NoSide { end }));
        }
        let not_finite = || LoftError::Refused(LoftRefusal::NotFinite { section: next });
        let step = |p: &[f64; 3], q: &[f64; 3]| -> Result<[f64; 3], LoftError> {
            let d = match end {
                End::Start => [q[0] - p[0], q[1] - p[1], q[2] - p[2]],
                End::End => [p[0] - q[0], p[1] - q[1], p[2] - q[2]],
            }
            .map(|x| x / dt);
            d.iter()
                .all(|x| x.is_finite())
                .then_some(d)
                .ok_or_else(not_finite)
        };
        let row = |k: usize| k.checked_mul(cp).and_then(|s| Some(s..s.checked_add(cp)?));
        let (ra, rb) = (row(at).ok_or_else(bad)?, row(next).ok_or_else(bad)?);
        if let (Some(wp), Some(w)) = (wires.weighted_points(), wires.weights()) {
            let (p, q) = (wp.get(ra.clone()).ok_or_else(bad)?, wp.get(rb.clone()));
            let (wa, wb) = (w.get(ra).ok_or_else(bad)?, w.get(rb).ok_or_else(bad)?);
            let points = p
                .iter()
                .zip(q.ok_or_else(bad)?)
                .map(|(p, q)| Ok(Held::Tangent { d1: step(p, q)? }))
                .collect::<Result<_, LoftError>>()?;
            let weights = wa
                .iter()
                .zip(wb)
                .map(|(&a, &b)| {
                    let [d, ..] = step(&[a, 0.0, 0.0], &[b, 0.0, 0.0])?;
                    Ok(Held::Tangent { d1: [d] })
                })
                .collect::<Result<_, LoftError>>()?;
            Ok(Edge::Homogeneous { points, weights })
        } else {
            let pts = wires.points();
            let (p, q) = (pts.get(ra).ok_or_else(bad)?, pts.get(rb).ok_or_else(bad)?);
            let held = p
                .iter()
                .zip(q)
                .map(|(p, q)| Ok(Held::Tangent { d1: step(p, q)? }))
                .collect::<Result<_, LoftError>>()?;
            Ok(Edge::Held(held))
        }
    };
    let start = if leave[0] {
        edge(End::Start, [0, 1])?
    } else {
        Edge::Point
    };
    let end = if leave[1] {
        edge(End::End, [last, last - 1])?
    } else {
        Edge::Point
    };
    let held = usize::from(leave[0]) + usize::from(leave[1]);
    let degree = degree.min((count + held).saturating_sub(1)).min(MAX_DEGREE);
    Ok(skin(wires, v, degree, &Skin::Open { start, end })?)
}

/// The mean of `|Q - P|` over the distinct control points of row `p` and its neighbour `q`: a
/// row that closes on itself (its last point its first, on both rows) counts that point once,
/// so the length does not depend on where the section's seam is. `0` for an empty row.
fn section_chord(p: &[[f64; 3]], q: &[[f64; 3]]) -> f64 {
    let closes = p.len() > 1 && p.first() == p.last() && q.first() == q.last();
    let count = p.len().saturating_sub(usize::from(closes));
    let sum: f64 = p
        .iter()
        .zip(q)
        .take(count)
        .map(|(p, q)| Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).length())
        .sum();
    if count == 0 { 0.0 } else { sum / count as f64 }
}

/// The condition at `end`, the wire `rows[0]` with its neighbour `rows[1]`.
#[allow(clippy::too_many_arguments)] // (the two ends' conditions, each its own)
fn held(
    end: End,
    normals: [Option<Vec3>; 2],
    ends: [LoftEnd; 2],
    drafts: [Option<&DraftEnd>; 2],
    wires: &CompatibleCurves<3>,
    v: &[f64],
    rows: [usize; 2],
    rules: LoftRules,
    res: f64,
) -> Result<Edge<3>, LoftError> {
    let i = match end {
        End::Start => 0,
        End::End => 1,
    };
    let Some((weight, order, angle)) = ends.get(i).and_then(LoftEnd::conditioned) else {
        return Ok(Edge::Point);
    };
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let normal = normals.get(i).copied().flatten().ok_or_else(bad)?;
    let cp = wires.knot_vector().point_count();
    let row = |k: usize| wires.points().get(k * cp..(k + 1) * cp).ok_or_else(bad);
    let (p, q) = (row(rows[0])?, row(rows[1])?);
    let dv = (v.get(rows[1]).ok_or_else(bad)? - v.get(rows[0]).ok_or_else(bad)?).abs();
    // The side the neighbour is on: toward it at the start, away from it at the end.
    let step: f64 = p
        .iter()
        .zip(q)
        .map(|(p, q)| Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).dot(normal))
        .sum::<f64>()
        / cp.max(1) as f64;
    if step.abs().partial_cmp(&res) != Some(core::cmp::Ordering::Greater) {
        return Err(LoftError::Refused(LoftRefusal::NoSide { end }));
    }
    let toward = if step > 0.0 { normal } else { -normal };
    let dir = if end == End::Start { toward } else { -toward };
    // A square end leaves along the normal; a drafted one, each point along its own drafted
    // direction.
    let units = if angle == 0.0 {
        None
    } else {
        let draft = drafts.get(i).copied().flatten().ok_or_else(bad)?;
        let row = wires.curve(rows[0]).ok_or_else(bad)?;
        let toward = if end == End::Start { 1.0 } else { -1.0 };
        Some(draft.field(end, &row, dir, angle * toward, res)?)
    };
    // A finite weight can still overflow the derivative it scales (`f64::MAX` times a
    // chord over the step), or pull the end so far (`weight` times the chord) that
    // rounding at that length is past the resolution, so no body made from it could
    // hold its own geometry: the caller's weight, refused by name (81 §39).
    let speed = |chord: f64| {
        let length = weight * chord / dv;
        if length.is_finite() && weight * chord * f64::EPSILON <= res {
            Ok(length)
        } else {
            Err(LoftError::Refused(LoftRefusal::Weight {
                end,
                value: weight,
            }))
        }
    };
    // By [`LoftRules::own_end_speeds`] a square end's points each leave at their own speed, each
    // tested by itself: the farthest goes past what their mean does.
    let own = rules.own_end_speeds && units.is_none();
    // Else one length for the whole section, the weight times the rows' mean speed (the pin's
    // drafted field): each point's own |Q - P| would leave the knot points and the points
    // between at different speeds, and the skin would crease across the section's knots.
    let mean = if own {
        0.0
    } else {
        speed(section_chord(p, q))?
    };
    let held = p
        .iter()
        .zip(q)
        .enumerate()
        .map(|(k, (p, q))| {
            let length = if own {
                speed(Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).length())?
            } else {
                mean
            };
            let along = match &units {
                Some(unit) => *unit.get(k).ok_or_else(bad)?,
                None => dir,
            };
            // Past the first, the derivatives across the end are 0: the row leaves on the
            // straight prism through the section to that order (G2, G3; the pin's
            // `skin_through_hermite`), or on its drafted extrusion.
            let d1 = [along.x * length, along.y * length, along.z * length];
            Ok(match order {
                1 => Held::Tangent { d1 },
                2 => Held::Curvature { d1, d2: [0.0; 3] },
                _ => Held::Hermite {
                    d1,
                    d2: [0.0; 3],
                    d3: [0.0; 3],
                },
            })
        })
        .collect::<Result<_, LoftError>>()?;
    Ok(Edge::Held(held))
}

/// A square end's speed is tested where it is used.
#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod end_speeds {
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// Two points, 1 and 9 from the next section. At the weight 8e9 their mean is still held to
    /// 8.88e-6, within the resolution 1e-5, and the farther point only to 1.60e-5: refused where it
    /// leaves by its own distance, and not at half the weight.
    #[test]
    fn the_farthest_point_is_held_to_the_resolution_too() {
        let row = |z: [f64; 2]| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            NurbsCurve::new(knots, vec![[0.0, 0.0, z[0]], [10.0, 0.0, z[1]]], None).unwrap()
        };
        let wires = CompatibleCurves::from_curves(&[row([0.0; 2]), row([1.0, 9.0])]).unwrap();
        let ask = |weight, own, dv| {
            let ends = [LoftEnd::Square { weight, order: 1 }, LoftEnd::Free];
            let rules = LoftRules::as_saved().with_own_end_speeds(own);
            let up = [Some(Vec3::Z), None];
            let v = [0.0, dv];
            held(
                End::Start,
                up,
                ends,
                [None; 2],
                &wires,
                &v,
                [0, 1],
                rules,
                1e-5,
            )
        };
        let refused = |asked: Result<Edge<3>, LoftError>| {
            matches!(asked, Err(LoftError::Refused(LoftRefusal::Weight { .. })))
        };
        assert!(ask(8e9, false, 1.0).is_ok());
        assert!(refused(ask(8e9, true, 1.0)));
        assert!(ask(4e9, true, 1.0).is_ok());
        // The same displacement, at a speed that is not finite.
        assert!(refused(ask(4e9, true, 1e-300)));
    }
}

/// A loft made the other way round only after an answer about it, never after the end of the work.
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod either_way {
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::{Exhausted, Stopped};
    use scx_num::error::ErrorKind;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_planar::Segment;

    use super::*;

    /// Circles whose first step goes down where the loft goes up: inside out the first way.
    fn dish() -> Vec<Section> {
        [(0.0, 0.0, 1.0), (-1.0, 0.3, 3.0), (1.0, 0.9, 7.0)]
            .map(|(z, x, r)| {
                let on = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
                let circle = Segment::circle(Point2::new(x, 0.0), r, Sense::Forward);
                Section::new(on, vec![circle])
            })
            .to_vec()
    }

    /// The loft through `sections` with `limit`, its walls looked for by `search`: what is said, and
    /// the work charged.
    fn asked(
        sections: &[Section],
        limit: u64,
        stop: &Stop,
        search: Search<'_>,
    ) -> (Result<(), MakeError>, u64) {
        let (doc, settings) = (Document::default(), Settings::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let mut budget = Budget::new(limit);
        let how = Loft::new(LoftRules::as_saved());
        let made = loft_searched(sections, &how, false, &mut cx, &mut budget, search);
        (made.map(drop), budget.used())
    }

    #[test]
    fn a_budget_that_ends_in_the_first_search_ends_the_loft() {
        let stop = Stop::new();
        // The work before and after each search.
        let run = |limit: u64| {
            let mut seen = Vec::new();
            let (made, used) = asked(&dish(), limit, &stop, &mut |plan, zone, budget| {
                let before = budget.used();
                let found = plan.crossing(zone, budget, &stop);
                seen.push([before, budget.used()]);
                found
            });
            (made, used, seen)
        };
        let (made, _, seen) = run(u64::MAX);
        assert_eq!((made, seen.len()), (Ok(()), 2));
        let [before, after] = seen[0];
        assert!(after > before + 10, "{before} {after}");
        for limit in before..after {
            let (made, used, seen) = run(limit);
            let spent = LoftError::Exhausted(Exhausted { limit });
            assert_eq!(made, Err(MakeError::Loft(spent)));
            // Nothing is charged past the search: no other plan is begun.
            assert_eq!(seen, [[before, used]], "{limit}");
        }
        // With enough for the first search the other way round is begun.
        let (made, used, _) = run(after);
        assert_eq!(made.unwrap_err().kind(), ErrorKind::Exhausted);
        assert!(used > after);
    }

    /// The search alone is stopped, so that what would follow could run.
    #[test]
    fn a_stop_in_the_first_search_ends_the_loft() {
        let (stop, set) = (Stop::new(), Stop::new());
        set.set();
        let mut seen = Vec::new();
        let (made, used) = asked(&dish(), u64::MAX, &stop, &mut |plan, zone, budget| {
            let found = plan.crossing(zone, budget, &set);
            seen.push(budget.used());
            found
        });
        assert_eq!(made, Err(MakeError::Loft(LoftError::Stopped(Stopped))));
        assert_eq!(seen, [used]);
    }

    /// A stop met while the body is made goes before what was found on the skin.
    #[test]
    fn a_stop_after_a_refusal_is_the_answer() {
        let mut sections = dish();
        sections.reverse();
        let refused = LoftError::Refused(LoftRefusal::TurnsOver { at: 0.5 });
        for stopped in [false, true] {
            let stop = Stop::new();
            let (made, _) = asked(&sections, u64::MAX, &stop, &mut |_, _, _| {
                if stopped {
                    stop.set();
                }
                Err(refused)
            });
            let e = made.unwrap_err();
            if stopped {
                assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
            } else {
                assert_eq!(e, MakeError::Loft(refused));
            }
        }
    }
}
