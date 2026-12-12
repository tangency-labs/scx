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
//! circle loft) keeps its wall whole. Each face carries its wall's sources.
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
//! pin's `skin_ends`: each control point's boundary derivative is `weight |Q - P| / dv` along
//! the plane's normal, `Q` the neighbouring section's control point, `dv` the parameter step
//! to it, turned toward the neighbour at the start and away from the one before at the end.
//! The skin holds them on the rows' weights ([`Edge::Held`]), so a rational row's boundary
//! derivative is that field exactly.
//!
//! **Which way round.** The loft is taken to run from its first section toward the second. Where
//! that step runs against the rest of it (a dish, its first section at the bottom of the hollow in
//! its end), the walls and caps come out inside out, which the body's orientation check finds.
//! [`loft`] then makes it once more the other way round ([`Way::Back`]). The sections and the skin
//! through them are the same, so only a loft that had no body costs more. The pin turns no loft
//! round: it returns the ones that are inside out.
//!
//! **To a point.** [`loft_to_point`] runs on from the last section to an apex, taken as one
//! more section collapsed onto it (the pin's `loft_to_point_through`, task `CO32b`): its row
//! is the last section's curve with every control point on the apex, its weights kept. Each
//! wall closes there on a collapsed edge, and there is no end cap. From one section the skin
//! is of degree 1 across, so every wall is the exact cone or pyramid face on its segment.

use scx_brep::op::Cx;
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::End as Held;
use scx_nurbs::fit::averaging_repeated;
use scx_nurbs::{CompatibleCurves, KnotVector};
use scx_nurbs_surface::fit::Edge;
use scx_nurbs_surface::fit::SurfaceFitError;
use scx_nurbs_surface::skin::{Skin, SkinError, Skinned, skin, skin_open_on};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::certificate::{Node, SpanBound};
use scx_surface::{creased_at, net_turns_back};

use super::connect::SectionPoint;
use super::draft::DraftEnd;
use super::error::{End, LoftDefect, LoftError, LoftRefusal};
use super::grid::{
    Cap, Cells, Flat, Grid, Points, cap_face, finish_solid, met_columns, snapped_met,
};
use super::leave::{self, Leave};
use super::nurbs;
use super::rails::Crossing;
use super::section::{Holds, Matched, Placed, Section, Way, matched};
use super::slab::{SectionPlane, skinned};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};
use crate::sweep::rail::Rail;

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
    /// for the whole section, `weight` times the mean of its control points' straight ways to
    /// the next section over the parameter step. It meets that drafted extrusion (a body's
    /// drafted walls, where the section is its face) with G1, G2 or G3 exactly. Only for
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
#[derive(Debug, Clone, PartialEq, Default)]
#[non_exhaustive]
pub struct Loft {
    /// How it leaves the first section and the last.
    pub ends: [LoftEnd; 2],
    /// The points its walls must join ([`Loft::with_connectors`]).
    pub connectors: Vec<Vec<SectionPoint>>,
    /// The sections the walls turn a corner at ([`Loft::with_corners`]).
    pub corners: Vec<usize>,
}

impl Loft {
    /// Free at both ends.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            ends: [LoftEnd::Free, LoftEnd::Free],
            connectors: Vec::new(),
            corners: Vec::new(),
        }
    }

    /// Leaving the first section by `start` and the last by `end`.
    #[must_use]
    pub fn with_ends(self, start: LoftEnd, end: LoftEnd) -> Self {
        Self {
            ends: [start, end],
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
}

/// Refuses corners on a loft that is not a plain loft through sections
/// ([`Loft::with_corners`]).
pub(super) fn no_corners(how: &Loft) -> Result<(), LoftError> {
    match how.corners.first() {
        Some(&section) => Err(LoftError::Refused(LoftRefusal::Corner { section })),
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
    /// skin cuts at a crease names one edge per piece. Empty when no wall collapsed.
    pub collapsed: Vec<(usize, EdgeId)>,
    /// How far the skin is from what it was made through.
    pub certificate: LoftCertificate,
}

/// How far a loft's skin is from its wires and rails.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftCertificate {
    /// A certified bound (mm) of the distance from each wire (section or station) to the
    /// skin's row at its parameter, over every point of the wire (CN4's
    /// [`Skinned::through`]).
    pub through: f64,
    /// The wires skinned: the sections and the stations added between them.
    pub wires: usize,
    /// Each rail's proved bound on each span between neighbouring wires (a guided loft's);
    /// none for a plain one.
    pub spans: Vec<RailSpan>,
    /// Each rail held through a section's point farther than the resolution from where it
    /// meets the section (a guided loft's; none for a plain one): the move the loft made to
    /// the rail's crossing, within the loft's tolerance, reported as a repair is.
    pub held: Vec<RailHeld>,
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
    /// The rail's nodes on them: its parameter and the skin's.
    pub nodes: [Node; 2],
    /// What [`span_bound`](scx_surface::certificate::span_bound) proved.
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
/// refusals (a section that crosses itself); a body inside out both ways round
/// ([`LoftRefusal::InsideOut`]); [`LoftError::Exhausted`] or
/// [`LoftError::Stopped`] by `budget` or `stop`; and the constructor's defects.
pub fn loft(
    sections: &[Section],
    how: &Loft,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mut budget = cx.budget();
    let made = loft_within(sections, how, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_within(
    sections: &[Section],
    how: &Loft,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let mut plan = Plan::new(sections, how, &[], *doc, budget, stop)?;
    plan.owe(cx);
    if let Some(leaves) = leave::leaves_of(plan.ends)? {
        stop.check()?;
        plan.plain = leave::left(&plan.curves, &plan.v, &plan.plain.surface, leaves)?;
    }
    if let Some(made) = super::flat::flat(&plan, cx)? {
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
            let to = Holds {
                connectors: &how.connectors,
                corners: &how.corners,
                way: Way::Back,
                ..Holds::default()
            };
            let plan = Plan::build(sections, how.ends, to, *doc, budget, stop)?;
            plan.owe(cx);
            let back = made(&plan, cx)?;
            // Owed::ScxRetry (PF1227, G10): scx's own retry, which the pin does not have (it
            // returns the inside-out loft): the loft refused InsideOut and is made again the
            // other way round (Way::Back). Kept: the way is not decidable before the skin is
            // made.
            cx.scratch.owe(Owed::ScxRetry, None);
            Ok(back)
        }
        other => other,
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
/// crossing check is made. A loop that crosses itself is not looked for, as in the pin.
pub fn loft_to_point(
    sections: &[Section],
    apex: Point3,
    start: LoftEnd,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mut budget = cx.budget();
    let made = loft_to_point_within(sections, apex, start, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_to_point`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_to_point_within(
    sections: &[Section],
    apex: Point3,
    start: LoftEnd,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    // Several walls are not refused: they meet only where they are built to (the doc above,
    // PF1047).
    let plan = Plan::to_apex(sections, apex, start, *cx.doc, budget, cx.stop)?;
    plan.owe(cx);
    made(&plan, cx)
}

/// The plain loft's body of `plan`.
fn made(plan: &Plan, cx: &mut Cx<'_>) -> Result<Made<LoftFaces>, MakeError> {
    // The skin's flat walls are their planes (the pin's `flat_walls_as_planes`, WR-782).
    let zone = cx.doc.resolution().zone().mm();
    let (body, faces) = plan.body(*cx.doc, &plan.plain.surface, Flat::Solid(zone))?;
    if let Some(owed) = faces.cuts.owed {
        cx.scratch.owe(owed, None);
    }
    Ok(Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            walls: faces.walls,
            sources: banded(faces.cuts.sources(&plan.sources), plan.corners.len() + 1),
            collapsed: faces.collapsed,
            certificate: LoftCertificate {
                through: plan.plain.through,
                wires: plan.v.len(),
                spans: Vec::new(),
                held: Vec::new(),
            },
        },
    })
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
    pub(super) ends: [LoftEnd; 2],
    /// Each drafted end's section as given, for its rider ([`DraftEnd`]).
    drafts: [Option<DraftEnd>; 2],
    /// The point the loft runs on to after the last section, its last row collapsed there.
    pub(super) apex: Option<Point3>,
    /// Where each rail the plan was given crosses each section's plane.
    pub(super) crossings: Vec<Vec<Crossing>>,
    /// Each section's given segments under each wall ([`LoftFaces::sources`]).
    pub(super) sources: Vec<Vec<Vec<usize>>>,
    /// What the match owes (`Matched::owed`); the caller with the operation's `Cx` owes each
    /// ([`Plan::owe`]).
    pub(super) owed: Vec<Owed>,
    /// The sections the walls turn a corner at ([`Loft::with_corners`]).
    corners: Vec<usize>,
    res: f64,
}

/// The faces of a body as written.
pub(super) struct Written {
    pub(super) start: Option<FaceId>,
    pub(super) end: Option<FaceId>,
    pub(super) walls: Vec<FaceId>,
    /// Where the walls are cut into faces ([`Plan::cuts`]).
    pub(super) cuts: Cuts,
    /// The walls collapsed onto an edge the caps share ([`LoftFaces::collapsed`]).
    pub(super) collapsed: Vec<(usize, EdgeId)>,
}

/// Where a skin's walls are cut into faces: at every wall's ends and inside a wall where the
/// skin creases (the module doc, "Faces at the skin's creases").
pub(super) struct Cuts {
    /// The faces' bounds in `u`, increasing, the skin's ends among them: face `i` is the skin
    /// over `[us[i], us[i + 1]]`.
    pub(super) us: Vec<f64>,
    /// The wall each face is part of.
    pub(super) of: Vec<usize>,
    /// [`Owed::SurfaceHealth`] where a full knot inside a wall was read smooth by the sampled
    /// test and left uncut: the face may crease between the lines the test reads.
    pub(super) owed: Option<Owed>,
}

impl Cuts {
    /// `sources` ([`LoftFaces::sources`], one entry per wall for each section) with one entry
    /// per face: each face names its wall's.
    pub(super) fn sources(&self, sources: &[Vec<Vec<usize>>]) -> Vec<Vec<Vec<usize>>> {
        sources
            .iter()
            .map(|walls| {
                self.of
                    .iter()
                    .filter_map(|&j| walls.get(j).cloned())
                    .collect()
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

    pub(super) fn new(
        sections: &[Section],
        how: &Loft,
        rails: &[Rail],
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        let to = Holds {
            apex: None,
            connectors: &how.connectors,
            corners: &how.corners,
            rails,
            way: Way::Step,
        };
        Self::build(sections, how.ends, to, doc, budget, stop)
    }

    /// The plan through `sections` and on to `apex`, leaving the first by `start`.
    pub(super) fn to_apex(
        sections: &[Section],
        apex: Point3,
        start: LoftEnd,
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
                ..Holds::default()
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
            owed,
            ..
        } = matched(sections, to, res, budget, stop)?;
        if let (Some(a), Some(last)) = (apex, placed.last()) {
            // Past the last plane along the loft, or the last wall folds back over it.
            let ahead = (a - last.origin).dot(last.n);
            if ahead.is_nan() || ahead <= res {
                return Err(LoftError::Refused(LoftRefusal::ApexNotAhead));
            }
        }
        let (written, walls) = nurbs::written(&placed, joins.as_deref(), apex, res)?;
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
        let curves = CompatibleCurves::from_curves(&written)?;
        let sources = super::section::sources(sections, &placed, joins.as_deref())?;
        let planes: Vec<SectionPlane> = placed
            .iter()
            .map(|p| (p.origin, Some(p.n)))
            .chain(apex.map(|a| (a, None)))
            .collect();
        let (v, plain) = skinned(&curves, Some(&planes), true, res, |v| {
            skin_between(
                end_normals(&placed),
                ends,
                drafts.each_ref().map(Option::as_ref),
                &curves,
                v,
                to.corners,
                res,
            )
        })?;
        Ok(Self {
            placed,
            runs: joins.is_some(),
            walls,
            curves,
            v,
            plain,
            ends,
            drafts,
            apex,
            crossings,
            sources,
            owed,
            corners: to.corners.to_vec(),
            res,
        })
    }

    /// How many walls there are: one for each piece of a matched section, or for each of its runs.
    pub(super) const fn walls(&self) -> usize {
        self.walls
    }

    /// The bounds in `v` of the skin's bands from `first` to `last`: cut at each corner's
    /// parameter ([`Loft::with_corners`]).
    fn bands(&self, first: f64, last: f64) -> Vec<f64> {
        core::iter::once(first)
            .chain(self.corners.iter().filter_map(|&k| self.v.get(k).copied()))
            .chain(core::iter::once(last))
            .collect()
    }

    /// The skin through `wires` at the parameters `v`, with the plan's ends.
    pub(super) fn skin(
        &self,
        wires: &CompatibleCurves<3>,
        v: &[f64],
    ) -> Result<Skinned<3>, LoftError> {
        skin_between(
            end_normals(&self.placed),
            self.ends,
            self.drafts.each_ref().map(Option::as_ref),
            wires,
            v,
            &[],
            self.res,
        )
    }

    /// The body bounded by `skin`'s walls and the plane caps of its first and last rows; with
    /// an apex, the walls close on it, each by a collapsed edge, and there is no last cap.
    /// `flat` says which walls are planes ([`Flat`]).
    pub(super) fn body(
        &self,
        doc: Document,
        skin: &NurbsSurface<3>,
        flat: Flat,
    ) -> Result<(Brep, Written), MakeError> {
        let (Some(first), Some(last)) = (self.placed.first(), self.placed.last()) else {
            return Err(LoftError::Defect(LoftDefect::Matching).into());
        };
        let dom = skin.domain();
        let mut cuts = self.cuts(skin);
        let refined = refined_across(skin, &cuts.us)?;
        let skin = refined.as_ref().unwrap_or(skin);
        let mut asm = Assembly::new(&doc)?;
        let vs = self.bands(dom.y_min(), dom.y_max());
        // The corners and sides the sections share within the zone are shared exactly (PF3059).
        let snapped = match (flat, self.apex) {
            (Flat::Solid(zone), None) => {
                snapped_met(skin, [(first.origin, first.n), (last.origin, last.n)], zone)?
            }
            _ => None,
        };
        let skin = snapped.as_ref().unwrap_or(skin);
        // The corners the sections share (PF3059): a solid's walls meet there at one vertex.
        let inner = match (flat, self.apex) {
            (Flat::Solid(zone), None) => met_columns(skin, &cuts.us, true, zone)?,
            _ => Vec::new(),
        };
        let Cells {
            faces: walls,
            rows,
            gone,
        } = Grid {
            skin,
            us: &cuts.us,
            vs: &vs,
            round: true,
            across: false,
            shift: 0,
            points: Points {
                rows: [None, self.apex],
                columns: [None, None],
                inner,
            },
            flat,
        }
        .write(&mut asm)?;
        // A collapsed wall has no face, and is left out of the sources too; its pick carries to
        // the edge in its place.
        let collapsed = gone
            .iter()
            .filter_map(|&(k, e)| Some((*cuts.of.get(k)?, e)))
            .collect();
        let mut k = 0;
        cuts.of.retain(|_| {
            k += 1;
            !gone.iter().any(|&(g, _)| g == k - 1)
        });
        let cap = |p: &Placed, out: Vec3| Cap {
            origin: p.origin,
            out,
            x: p.a,
        };
        let start = cap_face(&mut asm, cap(first, -first.n), false, &[&rows[0]])?;
        let end = match self.apex {
            Some(_) => None,
            None => Some(cap_face(&mut asm, cap(last, last.n), true, &[&rows[1]])?),
        };
        let body = finish_solid(asm)?;
        Ok((
            body,
            Written {
                start: Some(start),
                end,
                walls,
                cuts,
                collapsed,
            },
        ))
    }
}

impl Plan {
    /// The open sheet of `skin`'s walls alone, with no caps: each wall's first and last rows
    /// are the sheet's boundary (the pin's skin primitive without `cap`).
    pub(super) fn sheet(
        &self,
        doc: Document,
        skin: &NurbsSurface<3>,
    ) -> Result<(Brep, Vec<FaceId>, Cuts), MakeError> {
        let dom = skin.domain();
        let cuts = self.cuts(skin);
        let refined = refined_across(skin, &cuts.us)?;
        let skin = refined.as_ref().unwrap_or(skin);
        let mut asm = Assembly::one_sheet(&doc)?;
        let vs = self.bands(dom.y_min(), dom.y_max());
        let Cells { faces: walls, .. } = Grid {
            skin,
            us: &cuts.us,
            vs: &vs,
            round: true,
            across: false,
            shift: 0,
            points: Points {
                rows: [None, self.apex],
                columns: [None, None],
                inner: Vec::new(),
            },
            flat: Flat::Skin,
        }
        .write(&mut asm)?;
        Ok((asm.finish()?, walls, cuts))
    }

    /// Where `skin`'s walls are cut into faces: wall `j`'s part of every section is over
    /// `[j, j + 1]`, and inside it the skin is cut at each knot of full multiplicity where it
    /// creases (the module doc, "Faces at the skin's creases").
    pub(super) fn cuts(&self, skin: &NurbsSurface<3>) -> Cuts {
        let p = skin.degree(ParamAxis::U);
        let inner: Vec<f64> = skin
            .knot_vector(ParamAxis::U)
            .breakpoints()
            .filter(|&(t, m)| m >= p && t > 0.0 && t < self.walls() as f64 && t != t.floor())
            .map(|(t, _)| t)
            .collect();
        let mut owed = None;
        let mut us = vec![0.0];
        let mut of = Vec::new();
        for j in 0..self.walls() {
            let (lo, hi) = (j as f64, (j + 1) as f64);
            for &t in inner.iter().filter(|&&t| lo < t && t < hi) {
                // perf: test 4 at each full knot inside a wall: +4.9% on a loft of three circles
                // (5.16M -> 5.42M instructions, their quarter knots read and left whole).
                if creased_at(skin, ParamAxis::U, t) {
                    us.push(t);
                    of.push(j);
                } else {
                    // Owed::SurfaceHealth: read smooth by test 4's samples, as the pin's
                    // CalculateContinuities reads it, and left in one face.
                    owed = Some(Owed::SurfaceHealth);
                }
            }
            us.push(hi);
            of.push(j);
        }
        Cuts { us, of, owed }
    }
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
fn refined_across(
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
    res: f64,
) -> Result<Skinned<3>, LoftError> {
    let count = wires.count();
    let orders = ends.map(|e| e.conditioned().map_or(0, |(_, order, _)| order));
    let last = count.saturating_sub(1);
    let start = held(End::Start, normals, ends, drafts, wires, v, [0, 1], res)?;
    let end = held(
        End::End,
        normals,
        ends,
        drafts,
        wires,
        v,
        [last, last.saturating_sub(1)],
        res,
    )?;
    // A tangent alone at each end is the skin as it always was; a higher order fixes the
    // derivatives past the first too, on the pin's knots with each end's parameter repeated
    // once per derivative, of degree `max(3, order + 1)` (`skin_through_hermite`).
    let [o0, o1] = orders;
    if !corners.is_empty() {
        // Free ends only (`corners_checked`): the cubic skin of each piece between corners, on
        // its own averaged knots, the corner's parameter a knot of full multiplicity between
        // them ([`Loft::with_corners`]).
        let knots = cornered_knots(v, corners).map_err(|e| {
            SkinError::Fit(SurfaceFitError::Fit {
                axis: ParamAxis::V,
                cause: e,
            })
        })?;
        return Ok(skin_open_on(wires, v, &knots, &start, &end)?);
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

/// The cubic knots through the parameters `v` with a corner at each of `corners`: each piece
/// between corners on its own averaged knots ([`averaging_repeated`]), the corner's parameter
/// once more than the averaged knots of its pieces end on it, so of multiplicity 3 inside.
fn cornered_knots(v: &[f64], corners: &[usize]) -> Result<KnotVector, scx_nurbs::fit::FitError> {
    let mut knots: Vec<f64> = Vec::with_capacity(v.len() + MAX_DEGREE + 1);
    let mut from = 0;
    let last = v.len().saturating_sub(1);
    for &to in corners.iter().chain(core::iter::once(&last)) {
        let piece = averaging_repeated(v.get(from..=to).unwrap_or_default(), MAX_DEGREE, 0, 0)?;
        let k = piece.knots();
        // the first piece whole but its last knot; each later one past its first degree + 1
        let take = if from == 0 { 0 } else { MAX_DEGREE + 1 };
        let keep = if to == last { k.len() } else { k.len() - 1 };
        knots.extend(k.get(take..keep).unwrap_or_default());
        from = to;
    }
    Ok(KnotVector::new(MAX_DEGREE, knots)?)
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
    // A drafted end: each point along its own drafted direction, one length for the section
    // (the weight times the rows' mean speed; the pin's drafted field).
    let field = if angle == 0.0 {
        None
    } else {
        let draft = drafts.get(i).copied().flatten().ok_or_else(bad)?;
        let row = wires.curve(rows[0]).ok_or_else(bad)?;
        let toward = if end == End::Start { 1.0 } else { -1.0 };
        let unit = draft.field(end, &row, dir, angle * toward, res)?;
        let sum: f64 = p
            .iter()
            .zip(q)
            .map(|(p, q)| Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).length())
            .sum();
        let length = weight * sum / (dv * cp.max(1) as f64);
        Some((unit, length))
    };
    // A finite weight can still overflow the derivative it scales (`f64::MAX` times a
    // chord over the step), or pull the end so far (`weight` times the chord) that
    // rounding at that length is past the resolution, so no body made from it could
    // hold its own geometry: the caller's weight, refused by name (81 §39).
    let held = p
        .iter()
        .zip(q)
        .enumerate()
        .map(|(k, (p, q))| {
            let d = Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).length();
            let (along, s) = match &field {
                Some((unit, length)) => (*unit.get(k).ok_or_else(bad)?, *length),
                None => (dir, weight * d / dv),
            };
            if s.is_finite() && weight * d * f64::EPSILON <= res {
                // Past the first, the derivatives across the end are 0: the row leaves on the
                // straight prism through the section to that order (G2, G3; the pin's
                // `skin_through_hermite`), or on its drafted extrusion.
                let d1 = [along.x * s, along.y * s, along.z * s];
                Ok(match order {
                    1 => Held::Tangent { d1 },
                    2 => Held::Curvature { d1, d2: [0.0; 3] },
                    _ => Held::Hermite {
                        d1,
                        d2: [0.0; 3],
                        d3: [0.0; 3],
                    },
                })
            } else {
                Err(LoftError::Refused(LoftRefusal::Weight {
                    end,
                    value: weight,
                }))
            }
        })
        .collect::<Result<_, _>>()?;
    Ok(Edge::Held(held))
}
