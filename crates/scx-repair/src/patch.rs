// Written for solidcorex. Apache-2.0.
//! Hole patches (research 75 §6.5, RP6): each loop of a body's open edges filled by a face
//! joined in place, over [`scx_make`]'s patches.
//!
//! **The holes.** A hole is a loop of open edges (one fin each, [`scx_stitch::open_edges`]),
//! run against the senses the faces round it use them in, so the patch uses each edge the
//! other way, as a closed body does. Open edges that meet three or more at a vertex, or
//! that do not run on, are [`PatchCause::NotALoop`]: which loop is meant is not guessed.
//! Holes are items in the order of their lowest edge.
//!
//! **A plane fill.** A loop certified within the zone of one plane is filled by a plane face
//! ([`Fill::Plane`]): the plane of a circle or ellipse in the loop when there is one,
//! otherwise the loop's Newell plane through its middle; each edge is bounded from it in
//! closed form (a line by its ends, a conic by its centre and axes, a NURBS curve by its
//! control points), every rounding counted. The face uses the loop's own edges, each use's
//! pcurve exact where the writer has one and otherwise the projection with its certified
//! gap ([`scx_brep::Draft::write_pcurves_projecting`]). That is exact and G0, and nothing
//! else changes; the neighbours need not be planes (a cylinder's cap is a plane face on its
//! circle).
//!
//! **The height field and MK11's patch.** Any other loop is filled as follows: four sides by
//! [`scx_make::coons`] ([`Fill::Coons`]) when their corners are convex; any other loop that
//! stands as a height field over its plane by that field, the matched fill at G0
//! ([`Fill::Matched`], the pin's `fill::fill_loop`, which the pin's `patch_edges` takes for
//! every loop off a plane; row PF3248: the n-sided patch about its middles' mean folds over
//! a reflex corner); the rest, three to 64 sides, by [`scx_make::n_sided`] ([`Fill::NSided`],
//! where the pin's general fill takes them), decided from the loop before any fill. The
//! n-sided patch's refusals (one or two sides, a
//! parabola or a hyperbola) are [`PatchCause::Patch`]. Neighbours are not
//! extended, as in the pin. The patch is joined in place, not stitched: its corners are the
//! hole's vertices (each within the zone, the constructor's corner moves included); each
//! hole edge takes the patch's side curve, its iso-curve to one rounding, so the patch's
//! pcurves stay exact; an n-sided patch's halves replace the edge, its middle a new vertex;
//! and each neighbour's pcurves are written again on the new curves. A neighbour the writer
//! cannot put a NURBS curve on (a NURBS face, until BR9) is [`PatchCause::Pcurve`]. A patch
//! that runs the hole the wrong way is turned over first ([`scx_brep::Draft::reverse_sheet`]).
//!
//! **Closed.** A body every hole of which closes is oriented as a solid by the stitch
//! ([`scx_stitch::stitch`] of the one sheet, which joins nothing). The hole edges, faces
//! and vertices keep their ids; an n-sided patch's halves replace their edge; the patch's
//! entities are new.
//!
//! **G1.** MK11 makes the patch G0 to its curves; the tangent planes across each edge
//! between a patch and its neighbour are then measured and, where they are near, proved:
//! [`Join::tangency`] is [`Tangency::Within`] with a bound when the enclosures prove it
//! within [`G1_ANGLE`](scx_make::G1_ANGLE), otherwise [`Tangency::Unproven`] with the
//! largest angle sampled (R10). The patch is kept either way, as 01's hole fill does. A
//! plane fill records no joins.
//!
//! **One hole, G1 or G2** ([`patch_loop`], research 88 PT32). The holes above are each one
//! loop of every open edge; [`patch_loop`] patches the one loop of the open edges picked,
//! as the same placing, joining and closing (one path for both). Asked [`Continuity::G0`]
//! it is the hole above. Asked [`Continuity::G1`] on a loop that stands as a height field
//! over its plane ([`scx_make::stands_as_height_field`], decided before filling, row PF1792)
//! the loop takes the matched fill below with its tangent rows only (no curvature asked);
//! elsewhere the pin's general fill ([`scx_make::iso_fill`], [`Fill::Iso`], row PF1910: the
//! pin's `patch_edges_report` sends every spec but the plain G0 one to it) wherever it lays
//! the loop out; a loop it has no layout for (fewer than three corners, not four edges) is
//! filled by
//! [`scx_make::n_sided_tangent`] made tangent along each side to the face across it, a plane
//! or a cylinder ([`PatchCause::Neighbour`] otherwise), with no plane or Coons shortcut
//! ([`Fill::Tangent`]). Asked [`Continuity::G2`] the loop is filled by the pin's
//! curvature-matching fill ([`scx_make::fill_matched`], the pin's `corner_g2::corner_patch`
//! through `fill::matched_patch`, research 88 PF1704): one bicubic height field over the
//! loop's plane, least squares on position, tangent plane and normal curvature at stations
//! along each side, faded off near the loop's corners ([`Fill::Matched`]). Its tolerances
//! are the pin's: distance `face_tolerance` (1e-6 of the body's size, at least 1e-5 mm),
//! angle 0.05 degrees, curvature `5e-3` of the largest principal curvature beside the
//! loop. A grid of up to 128 spans each way that meets all three at its stations is
//! taken, and what it achieved is in [`Hole::matched`] (sampled, `Owed::MatchedFill`);
//! none meeting them refuses ([`scx_make::PatchUnsupported::MatchShort`]), so a G2 result
//! is never a kink. Its pcurves are the sides' projections onto the plane, exact at the
//! curves' own parameters, with their gaps on the fill certified: past the fill's
//! tolerance refuses ([`PatchCause::OffFill`]), past an edge's reach raises it,
//! `Measured`, in `report.raised`. Either way the joins are then measured and proved on
//! the result as above.
//!
//! **G3 and G4** (row PF3029): the matched height field holds no derivative past the
//! curvature, so the loop takes the pin's general fill ([`scx_make::iso_fill`]) whatever it
//! stands as, as the pin's `patch_edges_report` sends it to `general_fill`: each face across
//! read as its height jet to the order asked (`scx_forms::fill::linkage::surface_jet`, the
//! pin's `Beside::across`), the fill holding it by its linkage rows. A loop its layouts do not
//! take is refused ([`scx_make::PatchUnsupported::IsoLayout`]), and a fill that misses the
//! angle ([`scx_make::PatchUnsupported::IsoShort`]), as the pin refuses both. The orders
//! past the tangent planes are held best-effort, as tightly as the fill's finest space allows,
//! not refused on a miss (as the pin): what they reached is reported in [`Hole::iso`] (the
//! pin's `PatchReport`), sampled at the stations (`Owed::IsoOrderJump`). The same holds for
//! a G2 loop the general fill takes (a crown or points, rows PF1848, PF3322): its
//! `jumps[2]` is read at the stations and owed likewise. The matched G2 patch owes none.
//!
//! **Through points** ([`patch_loop`]'s `points`, row PF1797, the pin's general fill's
//! `PatchSpec::points`): with any point the loop is filled by the same matched fill at the
//! continuity asked, G0 holding position only, G1 the tangent planes too (no curvature
//! rows), G2 as above, and one more position row per point at its projection onto the
//! fill's plane ([`scx_make::fill_matched`]); the fill must pass within its tolerance of
//! every point, else a typed refusal. The pin fills such loops by its general fill
//! (`fill_iso`), a patch on a development; a height field takes the same loops when they
//! bound one over their plane. A loop that bounds none, of four sides meeting at corners,
//! takes the pin's general fill itself ([`scx_make::iso_fill`], rows PF1799, PF1848),
//! decided from the loop before any fill: at G0 or G1, and at G2 when points are
//! given, each face across giving its height jet (`scx_forms::fill::linkage::surface_jet`)
//! for the fill's linkage rows. Loops its layouts do not cover are refused
//! (`NotHeightField`, `StandsAlong`).
//!
//! **A crown** ([`patch_loop`]'s `crown`, row PF1848, the pin's `PatchSpec::crown`): at G1
//! or G2, with points or none, the loop takes the general fill whatever it stands as (the
//! pin sends every spec but the plain one there), crowned by the pin's `crowned`: its
//! control points clear of the rows the sides hold move out along its normals by `crown`
//! times the loop's size. A loop its layouts do not take is refused
//! (`scx_make::PatchUnsupported::IsoLayout`). At G0 with no points (the plain crown, the
//! pin's `patch_edges_crowned`) a loop certified on a plane is that plane whatever the
//! crown; any other takes the matched fill at G0 (the pin's plain height field,
//! `fill::fill_loop`) crowned by the pin's `crown_fill`: control points whose support keeps
//! clear of the loop move along the plane's normal by `crown` times the domain's diagonal
//! times the bubble, so the loop does not move ([`Fill::Matched`]); a loop that is no height
//! field is refused. At G0 through points a crown is refused as the pin refuses it
//! ([`PatchCause::CrownAtG0`]).
//!
//! **A rim** ([`patch_loop`] on edges not all open, row PF2701, the pin's `patch_edges`,
//! which fills any closed loop of a body's edges as a new one-face sheet). Picks that are one
//! loop of the body's edges, some of them between two faces (a solid's rim) or none, are no
//! hole: closing the body there would put a third face on an edge (and a fill over a
//! solid's face, as over the cut cylinder of SolidCraft's Patch dialog case, lies on it).
//! So the patch is made alone: a draft of the body with every face, shell and inner region
//! removed and every edge and vertex off the loop, its loop edges kept with no fins, takes
//! the patch as a hole's would be taken (a plane, Coons or n-sided patch at G0; through
//! points or crowned by the matched or general fill), its faces outside on both sides. The
//! loop runs from its lowest edge, the edge's own way (the pin runs from the last edge
//! picked). The result is the sheet; its changes remove the body's faces and its other
//! edges and vertices, keep or replace the loop's edges as a hole's, and make the patch's
//! faces. G1 and G2 read the one face beside each edge, which a rim edge has not: refused
//! ([`PatchCause::NotOpen`]), as the pin refuses them. [`patch_on_face`] closes a hole, so
//! its rim must be open.
//!
//! **A cap on a support** ([`patch_on_face`], the pin's `patch_edges_on_face` and
//! `supported_cap_chain`, SolidCraft's matched Forms cap, row KC-19). The one loop picked is
//! closed by a face on the surface of a face of another body, the support, kept as it is
//! ([`Fill::Support`]): no patch is made, so the cap is that surface exactly. The rim's
//! edges are the body's own. The cap's side is decided as the pin decides it: the first rim
//! edge's middle is found on the support face's outer loop, within the caller's allowance,
//! and where the rim runs as that loop runs there the support's surface is taken as it is,
//! where it runs the other way the surface reversed, so the rim is the cap's outer loop
//! counter-clockwise from its front. Each rim edge's use is written exactly where its curve
//! lies on the surface, else as its projection with the certified gap
//! ([`scx_brep::Draft::write_pcurves_projecting`]). A gap past the allowance refuses
//! ([`PatchCause::OffSupport`]); a gap past the edge's reach raises its accuracy to the gap,
//! `Measured`, in `report.raised`, as [`sew`](crate::sew) raises a sewn edge (the pin raises
//! the whole body's tolerance to the allowance). The loop placed, the cap closes the body as
//! any patch does. No joins are measured, as for a plane fill.

mod tangency;

use scx_algo::geom::ball::Ball;
use scx_brep::op::PlainCx;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, btree_map};

use scx_brep::op::{
    Cx, Done, Outcome, Raise, Report, Skipped, Warning, WarningKind, record_owed, sampled_warnings,
};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord, Given,
    LoopRecord, Origin, RegionId, ShellRecord, UseGeom, VertexId,
};
use scx_curve::{Chart, ChartKind, Curve, Curve2, OnChart};
use scx_forms::fill::linkage::surface_jet;
use scx_make::{
    CurvatureJump, InnerJoin, IsoAchieved, IsoLayout, IsoSpec, MatchedAcross, MatchedSpec,
    MatchedStation, Neighbour, PatchError, PatchSide, Tangency, coons, fill_matched, iso_fill,
    n_sided, n_sided_tangent, stands_as_height_field,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_stitch::{SignPending, StitchError, StitchUnsupported, Want, open_edges, stitch};
use scx_surface::{Aim, GapError, Short, pcurve_edge_gap};
use scx_surface::{Plane, Surface};

use crate::error::{PatchCause, RepairCause, RepairDefect, RepairError};
use crate::heal::OnItemFailure;

/// A patched body and what each hole became.
#[derive(Debug, Clone)]
pub struct Patched {
    /// The body, its changes and its report: the orienting stitch's warnings and raises,
    /// and the holes not patched in `report.skipped` under [`OnItemFailure::Skip`].
    pub done: Done<PatchCause>,
    /// Each hole patched, in item order.
    pub holes: Vec<Hole>,
}

impl Outcome for Patched {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// One hole, patched.
#[derive(Debug, Clone, PartialEq)]
pub struct Hole {
    /// Its item index.
    pub item: usize,
    /// Its edges, the input body's, in loop order from the lowest.
    pub edges: Vec<EdgeId>,
    /// What filled it.
    pub fill: Fill,
    /// The result's faces of the patch.
    pub faces: Vec<FaceId>,
    /// The result's edges between the patch and its neighbours, in id order, with their
    /// tangency; empty for [`Fill::Plane`] and [`Fill::Support`].
    pub joins: Vec<Join>,
    /// The result's edges inside an n-sided patch, in the constructor's order, with the
    /// tangency it proved.
    pub inner: Vec<Join>,
    /// The curvature jump to each side's neighbour, in loop order (`edges`), where a G2
    /// fill bounds it; empty otherwise (a [`Fill::Matched`] reports [`Hole::matched`]).
    pub jumps: Vec<CurvatureJump>,
    /// Filled by the matched fill ([`Fill::Matched`]: asked [`Continuity::G2`], G1 on a
    /// height field, or through points), what it achieved at its stations and points (sampled,
    /// [`Owed::MatchedFill`](scx_num::cert::Owed::MatchedFill)); `None` otherwise.
    pub matched: Option<Matched>,
    /// Filled by the isoparametric fill ([`Fill::Iso`]), what it reached at its stations: the
    /// pin's `PatchReport` for its general fill (`jumps`, `normal_excess_deg`). Measured, not
    /// proved: `jumps[k]` for k = 2 up to the order asked ([`Continuity::order`]; zero past
    /// it) and `normal_excess` are read at the fill's stations, and past G2 the fill does not
    /// refuse a miss, so the patch's faces owe their proof
    /// ([`Owed::IsoOrderJump`](scx_num::cert::Owed::IsoOrderJump), G2 to G4: at G2 `jumps[2]`
    /// is read the same way). An Ok on a G2 (iso), G3 or G4 request is not itself the claim:
    /// these figures are. `None` for other fills.
    pub iso: Option<IsoAchieved>,
}

/// What a [`Fill::Matched`] achieved at its stations, and what it was held to. Sampled: the
/// stations are read, nothing between them is proved (the joins' tangency is proved
/// separately in [`Hole::joins`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Matched {
    /// The largest normal angle (radians) to a neighbour, clear of clashing corners, and the
    /// tolerance it was held to.
    pub angle: f64,
    /// The angle tolerance (radians).
    pub angle_tol: f64,
    /// The largest normal-curvature miss (1/mm) across the loop at the stations clear of the
    /// corners' fades ([`scx_make::FADE_SHARE`] of each run), and the tolerance.
    pub curvature: f64,
    /// The curvature tolerance (1/mm); infinite where G2 was not asked, which asks no
    /// curvature.
    pub curvature_tol: f64,
    /// The largest curvature miss at any station, the fades included.
    pub curvature_all: f64,
    /// The largest distance from a station to the surface (mm), and the tolerance.
    pub deviation: f64,
    /// The largest distance from a point to pass through to the surface, along the fill's
    /// plane's normal (mm; 0 with none), held to `tol`.
    pub points: f64,
    /// The distance tolerance (mm).
    pub tol: f64,
    /// The height field's spans each way, and the stations read.
    pub spans: [usize; 2],
    /// The stations read.
    pub stations: usize,
}

/// How a patch meets the faces round its hole ([`patch_loop`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Continuity {
    /// Position only: the hole as [`patch_holes`] fills it.
    G0,
    /// Tangent planes: the patch made tangent to each neighbour.
    G1,
    /// The pin's matched fill: one height field G1 and G2 to each neighbour at its stations,
    /// clear of the loop's corners, within stated tolerances; else refused. Where the general
    /// fill takes the loop instead ([`Fill::Iso`]: a crown, or points it holds), `jumps[2]`
    /// is read at its stations and reported in [`Hole::iso`] (sampled, `Owed::IsoOrderJump`).
    G2,
    /// The curvature's rate of change too: the pin's general fill, each neighbour's height
    /// jet to order three held best-effort at its stations, as tightly as the finest space
    /// allows, and reported in [`Hole::iso`] (sampled, `Owed::IsoOrderJump`); only the
    /// tangent planes refuse a miss (row PF3029).
    G3,
    /// That rate's own rate too: the general fill to order four, held and reported as
    /// [`Continuity::G3`] (row PF3029).
    G4,
}

impl Continuity {
    /// The derivatives across the seam it holds: 0 (G0) up to 4 (G4), the pin's
    /// `continuity_order`, the one place it is read as a number.
    #[must_use]
    pub const fn order(self) -> usize {
        match self {
            Self::G0 => 0,
            Self::G1 => 1,
            Self::G2 => 2,
            Self::G3 => 3,
            Self::G4 => 4,
        }
    }
}

/// What filled a hole.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Fill {
    /// A plane face: the loop is certified on one plane.
    Plane,
    /// A Coons patch of four sides.
    Coons,
    /// An n-sided patch of three or five to 64.
    NSided,
    /// An n-sided patch of three to 64 made tangent to its neighbours ([`Continuity::G1`],
    /// [`Continuity::G2`]).
    Tangent,
    /// A face on a support face's surface, as it is or reversed ([`patch_on_face`]).
    Support,
    /// One height field meeting its neighbours G2 at its stations ([`Continuity::G2`],
    /// [`scx_make::fill_matched`]), G1 on a height field asked [`Continuity::G1`], or at any
    /// continuity through points ([`patch_loop`]); what it achieved is [`Hole::matched`].
    Matched,
    /// The pin's isoparametric fill of four sides ([`scx_make::iso_fill`]), through points
    /// at G0 or G1 on a loop no height field takes ([`patch_loop`], row PF1799).
    Iso,
}

/// An edge between two faces and their tangent planes across it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Join {
    /// The result's edge.
    pub edge: EdgeId,
    /// The faces: the patch's first.
    pub faces: [FaceId; 2],
    /// The tangent planes across it.
    pub tangency: Tangency,
}

/// `body`'s holes patched (see the [module](self)).
///
/// Items are the holes, in order of their lowest edge; `on_failure` says what a failing one
/// does (01 §5.2). Under [`OnItemFailure::Skip`] the others are patched, each failure in
/// `report.skipped` (round 1). A body with no open edge is returned as it is.
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] for a body finished under another resolution;
///   [`RepairCause::Stitch`] for what the orienting stitch refuses;
/// - by `on_failure`: [`RepairError::Cause`] with the lowest item's [`PatchCause`], or
///   [`RepairError::Items`] with every one;
/// - [`RepairError::Exhausted`] when the budget runs out, [`RepairError::Cancelled`] when
///   `cx.stop` is set; [`RepairError::Defect`] for the stitch's, the patch constructor's or
///   the draft's own failure.
pub fn patch_holes(
    body: &Brep,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Patched, RepairError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    let open = open_edges(body);
    if open.is_empty() {
        return Ok(Patched {
            done: Done::new(body.clone(), Changes::default(), Report::empty(0)),
            holes: Vec::new(),
        });
    }
    let loops = loops(body, &open)?;
    let asked = Asked {
        continuity: Continuity::G0,
        points: &[],
        crown: 0.0,
    };
    patch(
        body,
        &loops,
        Route::Fill(asked),
        Host::Holes,
        on_failure,
        cx,
    )
}

/// The one hole of `body` whose open edges are `edges` patched to meet the faces round it
/// with `continuity` and to pass through `points` (see the [module](self)): the same
/// placing, joining and closing as [`patch_holes`], on that loop only. The picks may come in
/// any order, once or more each. With no points the hole is filled by `continuity`'s fill;
/// with any, at any continuity, by the matched fill through them ([`Fill::Matched`], row
/// PF1797).
/// A `crown` other than 0, at G1 or G2, fills it by the pin's general fill crowned
/// ([`Fill::Iso`], row PF1848); at G0 with no points by a plane, or else the height field
/// crowned ([`Fill::Matched`]).
///
/// **A rim** (row PF2701, the pin's `patch_edges`, which fills any closed loop of a body's
/// edges): picks that are one loop of the body's edges but not all open (the rim of a
/// solid, or edges between two sheet faces) are not a hole of the body, so the body is not
/// closed in place: the result is the patch alone, a sheet whose edges are the loop's (kept
/// or replaced as a hole's are) and whose faces are new, the body's faces and its other
/// edges and vertices removed (see the [module](self)). The loop runs from its lowest edge
/// the edge's own way. Only G0 is filled there, with or without points or a crown, as the
/// pin fills it: G1 and G2 need the one face beside each edge, so a rim edge asked them is
/// [`PatchCause::NotOpen`] (the pin's "an edge of the loop lies between two faces").
///
/// # Errors
///
/// [`RepairError::Cause`] with [`RepairCause::Patch`]: [`PatchCause::NoEdges`],
/// [`PatchCause::NotOpen`] (an edge not the body's, or a rim edge at G1 or G2),
/// [`PatchCause::NotALoop`] and [`PatchCause::NotOneLoop`] for
/// picks that are not one loop, [`PatchCause::Neighbour`] for a tangent patch beside a face
/// that is neither plane nor cylinder, [`PatchCause::Patch`] with the matched fill's
/// refusals of the points ([`scx_make::PatchRefusal::MatchPoints`],
/// [`scx_make::PatchRefusal::PointOutside`], [`scx_make::PatchUnsupported::PointsOff`]),
/// [`PatchCause::Crown`] for a crown out of range, [`PatchCause::CrownAtG0`] for one at G0,
/// [`PatchCause::EnclosesNoVolume`] when the patched body closes on no volume (a patch that
/// is the face across its hole), and the placing's causes; otherwise as [`patch_holes`].
pub fn patch_loop(
    body: &Brep,
    edges: &[EdgeId],
    continuity: Continuity,
    points: &[Point3],
    crown: f64,
    cx: &mut Cx<'_>,
) -> Result<Patched, RepairError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    let refuse = |c| Err(RepairError::Cause(RepairCause::Patch(c)));
    // A range test also throws out NaN.
    if !(scx_make::MIN_CROWN..=scx_make::MAX_CROWN).contains(&crown) {
        return refuse(PatchCause::Crown { crown });
    }
    // The pin's general fill crowns only beside a G1 or higher side; at G0 with no points
    // the crown is its plain crowned height field (`patch_edges_crowned`).
    if crown != 0.0 && continuity == Continuity::G0 && !points.is_empty() {
        return refuse(PatchCause::CrownAtG0 {
            crown,
            points: points.len(),
        });
    }
    let (loops, host) = one_loop(body, edges, true)?;
    // G1 and up read the one face beside each edge, which a rim edge does not have.
    if let Host::Rim { not_open } = host
        && continuity != Continuity::G0
    {
        return refuse(PatchCause::NotOpen { edge: not_open });
    }
    let asked = Asked {
        continuity,
        points,
        crown,
    };
    patch(
        body,
        &loops,
        Route::Fill(asked),
        host,
        OnItemFailure::Stop,
        cx,
    )
}

/// The one hole of `body` whose open edges are `edges` closed by a cap on `support`'s face
/// `face` (see the [module](self)): the support's surface, as it is or reversed, bounded by
/// the hole's edges, which may stand off it by up to `within`. The picks may come in any
/// order, once or more each; `support` is read, never changed. The pin's
/// `patch_edges_on_face`, whose picks are points near the edges: here they are the edges.
///
/// # Errors
///
/// [`RepairError::Cause`] with [`RepairCause::Patch`]: as [`patch_loop`] for picks that are
/// not one hole; [`PatchCause::Within`] for an allowance that is not a finite length above
/// zero; [`PatchCause::SupportFace`] for a face that is not `support`'s or has no outer loop;
/// [`PatchCause::OffSupport`] for a rim not on the support within `within`;
/// [`PatchCause::Pcurve`] for a rim edge whose use the writer cannot give. Otherwise as
/// [`patch_holes`] ([`RepairCause::OtherDocument`] also for a support of another resolution).
pub fn patch_on_face(
    body: &Brep,
    edges: &[EdgeId],
    support: &Brep,
    face: FaceId,
    within: Length,
    cx: &mut Cx<'_>,
) -> Result<Patched, RepairError> {
    let res = cx.doc.resolution();
    if body.resolution() != res || support.resolution() != res {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    let w = within.mm();
    if !(w.is_finite() && w > 0.0) {
        return Err(RepairError::Cause(RepairCause::Patch(PatchCause::Within {
            within,
        })));
    }
    // The support cap closes the body's hole: its rim must be open (the pin's
    // `supported_cap_chain` takes free edges only).
    let (loops, host) = one_loop(body, edges, false)?;
    let on = On {
        body: support,
        face,
        // Never below the zone: what the body cannot tell apart is on it.
        within: Length::from_mm(w.max(res.zone().mm())),
    };
    patch(
        body,
        &loops,
        Route::Support(&on),
        host,
        OnItemFailure::Stop,
        cx,
    )
}

/// The loops of a body's holes, each a loop of runs or why it is not one.
type Loops = Vec<Result<Vec<Run>, PatchCause>>;

/// Where a patch goes: joined into the body at its hole, or alone on a rim (row PF2701).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Host {
    /// The body's holes, closed in place.
    Holes,
    /// A loop not all open: the patch alone on its edges; `not_open` is its lowest edge
    /// that is not open.
    Rim { not_open: EdgeId },
}

/// `edges` as the one loop they must be: [`patch_loop`]'s and [`patch_on_face`]'s picks.
/// All open, it is a hole of the body; otherwise, when `rim` allows it, a rim
/// ([`Host::Rim`]), else [`PatchCause::NotOpen`].
fn one_loop(body: &Brep, edges: &[EdgeId], rim: bool) -> Result<(Loops, Host), RepairError> {
    let refuse = |c| RepairError::Cause(RepairCause::Patch(c));
    let mut picked: Vec<EdgeId> = edges.to_vec();
    picked.sort_unstable();
    picked.dedup();
    if picked.is_empty() {
        return Err(refuse(PatchCause::NoEdges));
    }
    let mut not_open = None;
    for &edge in &picked {
        let Some(e) = body.edge(edge) else {
            return Err(refuse(PatchCause::NotOpen { edge }));
        };
        if not_open.is_none() && e.fins().count() != 1 {
            not_open = Some(edge);
        }
    }
    if let Some(edge) = not_open {
        if !rim {
            return Err(refuse(PatchCause::NotOpen { edge }));
        }
        let runs = rim_loop(body, &picked).map_err(refuse)?;
        return Ok((vec![Ok(runs)], Host::Rim { not_open: edge }));
    }
    let loops = loops(body, &picked)?;
    if loops.len() != 1 {
        return Err(refuse(PatchCause::NotOneLoop { edges: picked }));
    }
    Ok((loops, Host::Holes))
}

/// The rim `picked` (ascending, each once) as one loop of runs from its lowest edge, run the
/// edge's own way, then on round the loop (the pin's `picked_loop`, which starts from the
/// last edge picked): every vertex must end exactly two of the picks, else
/// [`PatchCause::NotALoop`] (an edge that closes on itself ends its vertex twice), and the
/// picks must be one loop, else [`PatchCause::NotOneLoop`].
fn rim_loop(body: &Brep, picked: &[EdgeId]) -> Result<Vec<Run>, PatchCause> {
    let mut ends = Vec::with_capacity(picked.len());
    let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (i, &id) in picked.iter().enumerate() {
        let Some(e) = body.edge(id) else {
            return Err(PatchCause::NotOpen { edge: id });
        };
        let [a, b] = e.ends();
        ends.push([a, b]);
        at.entry(a).or_default().push(i);
        at.entry(b).or_default().push(i);
    }
    if let Some((&vertex, _)) = at.iter().find(|(_, l)| l.len() != 2) {
        return Err(PatchCause::NotALoop {
            edges: picked.to_vec(),
            vertex,
        });
    }
    let mut used = vec![false; picked.len()];
    let mut runs: Vec<Run> = Vec::with_capacity(picked.len());
    let (mut i, mut from) = (0, ends.first().map_or(VertexId::from_raw(0), |e| e[0]));
    while let (Some(&edge), Some(&[a, b])) = (picked.get(i), ends.get(i)) {
        if let Some(u) = used.get_mut(i) {
            *u = true;
        }
        let (sense, start, end) = if a == from {
            (Sense::Forward, a, b)
        } else {
            (Sense::Reversed, b, a)
        };
        runs.push(Run {
            edge,
            sense,
            start,
            end,
        });
        from = end;
        let next = at.get(&end).and_then(|l| {
            l.iter()
                .copied()
                .find(|&j| !used.get(j).copied().unwrap_or(true))
        });
        match next {
            Some(j) if runs.first().is_none_or(|r| r.start != end) => i = j,
            _ => break,
        }
    }
    if runs.len() != picked.len() {
        return Err(PatchCause::NotOneLoop {
            edges: picked.to_vec(),
        });
    }
    Ok(runs)
}

/// A draft of `body` holding only the loop `runs` (row PF2701): every face, shell, solid or
/// void region, and every edge and vertex off the loop removed; the loop's edges kept with
/// no fins, for the patch to use. Returns the draft and the new outside shell the patch's
/// faces bound on both sides.
fn rim_draft(body: &Brep, runs: &[Run]) -> Result<(Draft, scx_brep::ShellId), RepairError> {
    let bug = || RepairError::Defect(RepairDefect::Draft);
    let keep_edges: BTreeSet<EdgeId> = runs.iter().map(|r| r.edge).collect();
    let keep_vertices: BTreeSet<VertexId> = runs.iter().flat_map(|r| [r.start, r.end]).collect();
    let mut t = body.edit();
    for f in body.faces() {
        t.remove_face(f.id()).ok_or_else(bug)?;
    }
    for e in body.edges().filter(|e| !keep_edges.contains(&e.id())) {
        t.remove_edge(e.id()).ok_or_else(bug)?;
    }
    for v in body.vertices().filter(|v| !keep_vertices.contains(&v.id())) {
        t.remove_vertex(v.id()).ok_or_else(bug)?;
    }
    for s in body.shells() {
        t.remove_shell(s.id()).ok_or_else(bug)?;
    }
    for r in body.regions().filter(|r| r.id() != RegionId::OUTSIDE) {
        t.remove_region(r.id()).ok_or_else(bug)?;
    }
    let shell = t
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(|_| bug())?;
    Ok((t, shell))
}

/// What fills a hole: a patch as asked, or a cap on a support.
#[derive(Clone, Copy)]
enum Route<'a> {
    Fill(Asked<'a>),
    Support(&'a On<'a>),
}

/// A patch asked of [`patch_loop`] (the pin's `PatchSpec`): its continuity, the points it
/// passes through and its crown (0 none; never asked at G0 here).
#[derive(Clone, Copy)]
struct Asked<'a> {
    continuity: Continuity,
    points: &'a [Point3],
    crown: f64,
}

/// A cap's support ([`patch_on_face`]).
struct On<'a> {
    body: &'a Brep,
    face: FaceId,
    /// The allowance, at least the zone.
    within: Length,
}

/// The holes `loops` filled by `route`: [`patch_holes`]'s, [`patch_loop`]'s and
/// [`patch_on_face`]'s one path.
fn patch(
    body: &Brep,
    loops: &[Result<Vec<Run>, PatchCause>],
    route: Route<'_>,
    host: Host,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Patched, RepairError> {
    let stop_at_first = matches!(on_failure, OnItemFailure::Stop);
    let mut budget = cx.budget();
    let mut failed: Vec<Skipped<PatchCause>> = Vec::new();
    let mut placed: Vec<(usize, Vec<EdgeId>, Placed)> = Vec::new();
    // A rim's patch is made alone: the draft holds the loop's edges only (row PF2701).
    let (mut dr, rim) = match host {
        Host::Holes => (body.edit(), None),
        Host::Rim { .. } => {
            let runs = loops
                .first()
                .and_then(|l| l.as_ref().ok())
                .ok_or(RepairError::Defect(RepairDefect::Draft))?;
            let (d, shell) = rim_draft(body, runs)?;
            (d, Some(shell))
        }
    };
    for (item, lp) in loops.iter().enumerate() {
        let at = budget.used();
        // Each hole is tried on its own copy, kept only when the whole of it is placed.
        let mut trial = dr.clone();
        let made = match lp {
            Ok(runs) => place(
                body,
                &mut trial,
                runs,
                route,
                rim,
                *cx.doc,
                &mut budget,
                cx.stop,
            ),
            Err(cause) => Err(Fail::Item(cause.clone())),
        };
        match made {
            Ok(p) => {
                dr = trial;
                let edges = lp
                    .as_ref()
                    .map_or_else(|_| Vec::new(), |r| r.iter().map(|r| r.edge).collect());
                placed.push((item, edges, p));
            }
            Err(Fail::Item(cause)) => {
                failed.push(Skipped {
                    item,
                    round: 1,
                    cause,
                });
                if stop_at_first {
                    break;
                }
            }
            Err(Fail::Error(e)) => return Err(at_item(e, item, at)),
        }
    }
    let skipped = match on_failure {
        OnItemFailure::Stop | OnItemFailure::Collect if !failed.is_empty() => {
            return Err(if stop_at_first {
                cause_of(failed)
            } else {
                RepairError::Items(
                    failed
                        .into_iter()
                        .map(|s| Skipped {
                            item: s.item,
                            round: s.round,
                            cause: RepairCause::Patch(s.cause),
                        })
                        .collect(),
                )
            });
        }
        _ => failed,
    };
    let Some(last) = placed.last().map(|p| p.0) else {
        // Every hole skipped: the body as it is.
        return Ok(Patched {
            done: Done::new(
                body.clone(),
                Changes::default(),
                Report::new(Vec::new(), skipped, Vec::new(), budget.used()),
            ),
            holes: Vec::new(),
        });
    };
    // The notes below are recorded on the result (`record_owed`), the pin's retry first so
    // that it takes a free edge before the sampled debts.
    let mark = cx.scratch.owed_mark();
    for (_, _, p) in &placed {
        for &o in &p.owed {
            for &f in &p.faces {
                cx.scratch.owe(o, Some(Entity::Face(f)));
            }
        }
    }
    // sampled: the matched fill's checks are read at its stations (Owed::MatchedFill)
    for (_, _, p) in &placed {
        if p.fill == Fill::Matched {
            for &f in &p.faces {
                cx.scratch.owe(Owed::MatchedFill, Some(Entity::Face(f)));
            }
        }
    }
    let mut own_raised: Vec<Raise> = Vec::new();
    for (_, _, p) in &mut placed {
        own_raised.append(&mut p.raised);
    }
    let (joined, changes) = dr
        .finish(cx.doc)
        .map_err(|u| RepairError::Defect(RepairDefect::Finish(Box::new(u.cause))))?;
    let (result, changes, warnings, raised, work) = if open_edges(&joined).is_empty() {
        // Closed: the one sheet oriented as a solid, its ids kept.
        let used = budget.used();
        let st = stitch(&[&joined], Want::Closed, cx).map_err(|e| {
            if no_volume(&e) {
                // The patches close on nothing (PF2313): every hole's edges. The area the
                // test reads is an estimate (`Owed::NoVolumeArea`).
                let edges = placed.iter().flat_map(|p| p.1.iter().copied()).collect();
                cx.scratch.owe(Owed::NoVolumeArea, None);
                RepairError::Cause(RepairCause::Patch(PatchCause::EnclosesNoVolume { edges }))
            } else {
                at_item(stitch_error(e), last, used)
            }
        })?;
        let changes = changes.then(st.done.changes, &st.done.body, |o| o);
        let report = st.done.report;
        (
            st.done.body,
            changes,
            report.warnings,
            report.raised,
            report.work,
        )
    } else {
        (joined, changes, Vec::new(), Vec::new(), 0)
    };
    // The caps' raises come first: they are made before the closing stitch's.
    let warnings: Vec<Warning> = own_raised
        .iter()
        .map(|r| Warning {
            entity: r.entity,
            kind: WarningKind::AccuracyRaised,
        })
        .chain(warnings)
        .collect();
    let raised: Vec<Raise> = own_raised.into_iter().chain(raised).collect();
    let mut result = result;
    let mut warnings = warnings;
    if let Some(w) = record_owed(&mut result, cx.scratch, mark) {
        warnings.extend(w);
        warnings.extend(sampled_warnings(&result));
        warnings.sort();
        warnings.dedup();
    }
    let mut holes = Vec::with_capacity(placed.len());
    for (item, edges, p) in placed {
        let at = budget.used();
        let joins = if matches!(p.fill, Fill::Plane | Fill::Support) {
            Vec::new()
        } else {
            neighbour_joins(&result, &p.faces, &mut budget, cx.stop)
                .map_err(|e| at_item(e, item, at))?
        };
        // An isoparametric fill's own joins, between its patches, proved on the result.
        let inner = if matches!(p.fill, Fill::Iso) && p.faces.len() > 1 {
            inner_joins(&result, &p.faces, &mut budget, cx.stop)
                .map_err(|e| at_item(e, item, at))?
        } else {
            p.inner
        };
        holes.push(Hole {
            item,
            edges,
            fill: p.fill,
            faces: p.faces,
            joins,
            inner,
            jumps: p.jumps,
            matched: p.matched,
            iso: p.iso,
        });
    }
    Ok(Patched {
        done: Done::new(
            result,
            changes,
            Report::new(
                warnings,
                skipped,
                raised,
                work.saturating_add(budget.used()),
            ),
        ),
        holes,
    })
}

/// The lowest failure as the call's error.
fn cause_of(failed: Vec<Skipped<PatchCause>>) -> RepairError {
    failed
        .into_iter()
        .min_by_key(|s| (s.item, s.round))
        .map_or(RepairError::Defect(RepairDefect::Draft), |s| {
            RepairError::Cause(RepairCause::Patch(s.cause))
        })
}

/// An exhaustion placed at `item`, after `work` units on the items below it.
fn at_item(e: RepairError, item: usize, work: u64) -> RepairError {
    match e {
        RepairError::Exhausted { .. } => RepairError::Exhausted { item, work },
        e => e,
    }
}

/// The closing stitch refused the sheet as enclosing no volume.
const fn no_volume(e: &StitchError) -> bool {
    matches!(
        e,
        StitchError::Unsupported(StitchUnsupported::Sign {
            why: SignPending::NoVolume,
            ..
        })
    )
}

/// The stitch's error as the repair's, as the sew maps it.
fn stitch_error(e: StitchError) -> RepairError {
    match e {
        StitchError::Exhausted { .. } => RepairError::Exhausted { item: 0, work: 0 },
        StitchError::Cancelled => RepairError::Cancelled,
        StitchError::Defect(_) => RepairError::Defect(RepairDefect::Stitch(Box::new(e))),
        e => RepairError::Cause(RepairCause::Stitch(e)),
    }
}

/// A hole placed in the draft.
struct Placed {
    fill: Fill,
    /// The patch's faces, the draft's ids (kept by the finish and the stitch).
    faces: Vec<FaceId>,
    /// An n-sided patch's inner joins, the draft's ids.
    inner: Vec<Join>,
    /// A G2 patch's jumps to its neighbours, in loop order.
    jumps: Vec<CurvatureJump>,
    /// A cap's rim edges raised to their gaps from the support, the draft's ids.
    raised: Vec<Raise>,
    /// A matched fill's figures.
    matched: Option<Matched>,
    /// An isoparametric fill's figures.
    iso: Option<IsoAchieved>,
    /// What the patch's faces owe beyond its fill's own: on a plain G0 loop off a plane (not
    /// Coons), [`Owed::HeightFieldRoute`] for the sampled route decision, and
    /// [`Owed::PinRetry`] where the n-sided patch was made after the height field refused
    /// (the pin's `patch_loop` fallback to its general fill, RD88); on an isoparametric fill
    /// asked G2, G3 or G4, [`Owed::IsoOrderJump`] for its seams' order-k jumps.
    owed: Vec<Owed>,
}

/// Why one hole was not placed.
enum Fail {
    /// The item's own failure.
    Item(PatchCause),
    /// The call's: the budget, the stop, a defect.
    Error(RepairError),
}

/// The draft's own refusal: a bug, not the hole's.
const fn defect() -> Fail {
    Fail::Error(RepairError::Defect(RepairDefect::Draft))
}

/// One edge of a hole as the patch runs it.
#[derive(Debug, Clone, Copy)]
struct Run {
    edge: EdgeId,
    /// The patch's sense: against the face round the hole.
    sense: Sense,
    start: VertexId,
    end: VertexId,
}

/// The holes: each connected set of open edges, a loop in the patch's senses from its
/// lowest edge, or why it is not one; in order of the lowest edge.
fn loops(body: &Brep, open: &[EdgeId]) -> Result<Vec<Result<Vec<Run>, PatchCause>>, RepairError> {
    let mut runs: Vec<Run> = Vec::with_capacity(open.len());
    for &id in open {
        let e = body
            .edge(id)
            .ok_or(RepairError::Defect(RepairDefect::Draft))?;
        let fin = e
            .fins()
            .next()
            .ok_or(RepairError::Defect(RepairDefect::Draft))?;
        let sense = fin.sense.reversed();
        let [a, b] = e.ends();
        let (start, end) = match sense {
            Sense::Forward => (a, b),
            Sense::Reversed => (b, a),
        };
        runs.push(Run {
            edge: id,
            sense,
            start,
            end,
        });
    }
    let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (i, r) in runs.iter().enumerate() {
        at.entry(r.start).or_default().push(i);
        if r.end != r.start {
            at.entry(r.end).or_default().push(i);
        }
    }
    let mut seen = vec![false; runs.len()];
    let mut out = Vec::new();
    // `open` is in id order, so each set is met at its lowest edge.
    for first in 0..runs.len() {
        if seen.get(first).copied().unwrap_or(true) {
            continue;
        }
        let mut set = Vec::new();
        let mut stack = vec![first];
        if let Some(s) = seen.get_mut(first) {
            *s = true;
        }
        while let Some(i) = stack.pop() {
            set.push(i);
            let Some(r) = runs.get(i) else { continue };
            for v in [r.start, r.end] {
                for &j in at.get(&v).map_or(&[][..], Vec::as_slice) {
                    if let Some(s) = seen.get_mut(j)
                        && !*s
                    {
                        *s = true;
                        stack.push(j);
                    }
                }
            }
        }
        set.sort_unstable();
        out.push(chain(&runs, &set));
    }
    Ok(out)
}

/// One connected set of runs as a loop from its lowest: every vertex must have one run
/// leaving and one arriving.
fn chain(runs: &[Run], set: &[usize]) -> Result<Vec<Run>, PatchCause> {
    let mut leaving: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    let mut arriving: BTreeMap<VertexId, usize> = BTreeMap::new();
    for &i in set {
        let Some(r) = runs.get(i) else { continue };
        leaving.entry(r.start).or_default().push(i);
        *arriving.entry(r.end).or_default() += 1;
        arriving.entry(r.start).or_default();
        leaving.entry(r.end).or_default();
    }
    let edges = || {
        set.iter()
            .filter_map(|&i| runs.get(i).map(|r| r.edge))
            .collect()
    };
    let bad = leaving
        .iter()
        .find(|(v, l)| l.len() != 1 || arriving.get(v).copied() != Some(1))
        .map(|(v, _)| *v);
    if let Some(vertex) = bad {
        return Err(PatchCause::NotALoop {
            edges: edges(),
            vertex,
        });
    }
    let mut out = Vec::with_capacity(set.len());
    let mut i = set.first().copied().unwrap_or(0);
    for _ in 0..set.len() {
        let Some(&r) = runs.get(i) else { break };
        out.push(r);
        match leaving.get(&r.end).and_then(|l| l.first()) {
            Some(&next) if next != set.first().copied().unwrap_or(0) => i = next,
            _ => break,
        }
    }
    if out.len() != set.len() {
        // Every vertex has one run each way, so the set is one loop: a miss is a bug.
        return Err(PatchCause::NotALoop {
            edges: edges(),
            vertex: out.last().map_or(VertexId::from_raw(0), |r| r.end),
        });
    }
    Ok(out)
}

/// A pcurve writer's failure on `edges`' hole: the stop's, or the hole's.
fn pcurve_fail(stop: &Stop, edges: &[EdgeId], cause: scx_brep::PcurveWriteError) -> Fail {
    if stop.is_set() {
        Fail::Error(RepairError::Cancelled)
    } else {
        Fail::Item(PatchCause::Pcurve {
            edges: edges.to_vec(),
            cause,
        })
    }
}

/// One hole filled in `t`: a cap on its support when `route` names one; else a plane face
/// when the loop is certified on a plane, otherwise MK11's patch joined in place. On failure
/// `t` is left part-edited, for the caller to drop. With `rim`, the loop is a rim's
/// (row PF2701): `t` holds its edges with no fins, and the patch's faces bound `rim` on both
/// sides.
#[allow(clippy::too_many_arguments)]
fn place(
    body: &Brep,
    t: &mut Draft,
    runs: &[Run],
    route: Route<'_>,
    rim: Option<scx_brep::ShellId>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Placed, Fail> {
    let asked = match route {
        Route::Fill(asked) => asked,
        Route::Support(on) => return place_on(body, t, runs, on, doc, budget, stop),
    };
    let Asked {
        continuity,
        points,
        crown,
    } = asked;
    let edges: Vec<EdgeId> = runs.iter().map(|r| r.edge).collect();
    let mut sides = Vec::with_capacity(runs.len());
    for r in runs {
        let EdgeShape::Curve { curve, interval } = body.edge(r.edge).ok_or_else(defect)?.shape()
        else {
            return Err(defect());
        };
        sides.push((curve, *interval, r.sense));
    }
    stop.check()
        .map_err(|_| Fail::Error(RepairError::Cancelled))?;
    budget
        .charge(1)
        .map_err(|_| Fail::Error(RepairError::Exhausted { item: 0, work: 0 }))?;
    // The patch's faces take the sides of the face round the hole; a rim's patch stands
    // alone, the outside on both sides.
    let face_sides = if let Some(shell) = rim {
        [shell; 2]
    } else {
        let first = runs.first().ok_or_else(defect)?;
        let round = body
            .edge(first.edge)
            .and_then(|e| e.fins().next())
            .ok_or_else(defect)?
            .face;
        body.face(round).ok_or_else(defect)?.record().sides
    };
    let zone = doc.resolution().zone();
    // G2, G1 on a loop standing as a height field over its plane (row PF1792), and any fill
    // through points (row PF1797) take the matched fill; G1 elsewhere the pin's general fill
    // where it lays the loop out (PF1910), else the tangent n-sided patch below. Decided
    // before any fill. Points on a loop the matched fill cannot take are the pin's general
    // fill where it lays the loop out (PF1799), else refused.
    // A crown (G1 or higher, `patch_loop`) takes the general fill wherever it lays the loop out.
    if continuity != Continuity::G0 || !points.is_empty() {
        if let Some(placed) = place_matched(
            body,
            t,
            runs,
            face_sides,
            rim.is_some(),
            asked,
            doc,
            budget,
            stop,
        )? {
            return Ok(placed);
        }
        if !points.is_empty() {
            return Err(Fail::Item(PatchCause::Patch {
                edges,
                cause: PatchError::Unsupported(scx_make::PatchUnsupported::NotHeightField),
            }));
        }
    }
    let plain = continuity == Continuity::G0;
    if let Some(frame) = plane_of(&sides, zone.mm()).filter(|_| plain) {
        let uses = runs
            .iter()
            // A placeholder the writer replaces.
            .map(|r| EdgeUse::new(r.edge, r.sense, UseGeom::Point(Point2::new(0.0, 0.0))))
            .collect();
        let face = t
            .add_face(FaceRecord::new(
                Surface::Plane(Plane::new(frame)),
                face_sides,
                vec![LoopRecord::new(uses)],
            ))
            .map_err(|_| defect())?;
        t.write_pcurves_projecting(face, &doc, zone, budget, stop)
            .map_err(|cause| pcurve_fail(stop, &edges, cause))?;
        return Ok(Placed {
            fill: Fill::Plane,
            faces: vec![face],
            inner: Vec::new(),
            jumps: Vec::new(),
            raised: Vec::new(),
            matched: None,
            iso: None,
            owed: Vec::new(),
        });
    }
    // The plain crown (G0, no points): the pin's crowned height field (`fill::fill_loop`'s
    // crown, `patch_edges_crowned`), the matched fill at G0 crowned; a loop that is no height
    // field over its plane is refused, as the pin refuses it (a plane is taken above,
    // whatever the crown).
    if crown != 0.0 {
        return match place_matched(
            body,
            t,
            runs,
            face_sides,
            rim.is_some(),
            asked,
            doc,
            budget,
            stop,
        )? {
            Some(placed) => Ok(placed),
            None => Err(Fail::Item(PatchCause::Patch {
                edges,
                cause: PatchError::Unsupported(scx_make::PatchUnsupported::NotHeightField),
            })),
        };
    }
    let patch: Vec<PatchSide> = sides
        .iter()
        .map(|(c, i, _)| PatchSide::new((*c).clone(), *i))
        .collect();
    let four = <&[PatchSide; 4]>::try_from(patch.as_slice())
        .ok()
        .filter(|_| plain && convex_corners(&sides));
    // Any other plain G0 loop (no points, no crown: both taken above) that stands as a height
    // field over its plane is that field, the pin's `fill::fill_loop` (row PF3248); the
    // n-sided patch below only where it does not, decided before any fill.
    // Owed::PinRetry, the pin's own retry (`kernel::fill::patch_loop`): a loop that passes the height-field
    // test but whose field misses the loop at every grid (MatchShort, a steep rim), or is
    // found no height field at a denser round (NotHeightField), takes the n-sided patch, the
    // stand-in for the pin's `general_fill` (`Err(SplineError::Unsupported(_)) if crown ==
    // 0.0`), owing Owed::PinRetry on its faces (RD88, removal PF3278). Nothing is drafted before the fill
    // refuses, so the patch starts from the same draft.
    // sampled: the route (height field or n-sided patch) is the height-field test's answer at
    // its stations (Owed::HeightFieldRoute), owed by either patch.
    let mut owed = Vec::new();
    if plain && four.is_none() {
        owed.push(Owed::HeightFieldRoute);
        match place_matched(
            body,
            t,
            runs,
            face_sides,
            rim.is_some(),
            asked,
            doc,
            budget,
            stop,
        ) {
            Ok(Some(mut placed)) => {
                placed.owed = owed;
                return Ok(placed);
            }
            Ok(None) => {}
            Err(Fail::Item(PatchCause::Patch {
                cause:
                    PatchError::Unsupported(
                        scx_make::PatchUnsupported::MatchShort { .. }
                        | scx_make::PatchUnsupported::NotHeightField,
                    ),
                ..
            })) => owed.insert(0, Owed::PinRetry),
            Err(e) => return Err(e),
        }
    }
    let made = if let Some(four) = four {
        PlainCx::metered(budget, &doc, stop, |cx| coons(four, cx))
            .map(|m| (m.body, Fill::Coons, Vec::new(), Vec::new()))
    } else {
        match continuity {
            Continuity::G0 => PlainCx::metered(budget, &doc, stop, |cx| n_sided(&patch, cx))
                .map(|m| (m.body, Fill::NSided, m.faces.joins, Vec::new())),
            Continuity::G1 => {
                let nb = neighbours(body, runs, &edges)?;
                PlainCx::metered(budget, &doc, stop, |cx| n_sided_tangent(&patch, &nb, cx))
                    .map(|m| (m.body, Fill::Tangent, m.faces.fill.joins, Vec::new()))
            }
            Continuity::G2 | Continuity::G3 | Continuity::G4 => return Err(defect()),
        }
    };
    let (sheet, fill, inner, jumps) = match made {
        Ok(m) => m,
        Err(PatchError::Exhausted(_)) => {
            return Err(Fail::Error(RepairError::Exhausted { item: 0, work: 0 }));
        }
        Err(PatchError::Stopped) => return Err(Fail::Error(RepairError::Cancelled)),
        Err(e @ (PatchError::Surface(_) | PatchError::Defect { .. })) => {
            return Err(Fail::Error(RepairError::Defect(RepairDefect::Patch(
                Box::new(e),
            ))));
        }
        Err(cause) => return Err(Fail::Item(PatchCause::Patch { edges, cause })),
    };
    let faces = join_in(
        body,
        t,
        &Sheet {
            runs,
            brep: sheet,
            inner: &inner,
            pieces: None,
            face_sides,
            alone: rim.is_some(),
        },
        doc,
        budget,
        stop,
    )?;
    Ok(Placed {
        fill,
        faces: faces.0,
        inner: faces.1,
        jumps,
        raised: Vec::new(),
        matched: None,
        iso: None,
        owed,
    })
}

/// How far (degrees) the loop may turn at a vertex for it not to be a corner of the loop
/// (the pin's `fill::CORNER_TURN_DEG`).
const CORNER_TURN_DEG: f64 = 1.0;
/// The pin's `corner_g2::CURVATURE_SHARE`: the curvature tolerance is this share of the
/// largest curvature beside the loop (of a round's `1 / r` at a G2 fillet corner).
const CURVATURE_SHARE: f64 = 5e-3;
/// The pin's `fill::PATCH_ANGLE_TOL_DEG`, the angle a G1/G2 fill's normal may miss its
/// neighbour's by at a station.
const PATCH_ANGLE_TOL_DEG: f64 = 0.05;

/// One side of a matched fill: a hole edge as the patch runs it, and the face across it.
struct MatchSide<'a> {
    curve: &'a Curve,
    interval: Extent1d,
    /// The patch's sense on the edge.
    sense: Sense,
    /// The face across, for G1 and G2 (`None` for G0): its surface, its use's pcurve and the
    /// sense of that use.
    across: Option<FaceAcross<'a>>,
}

/// The face across a matched fill's side.
struct FaceAcross<'a> {
    surface: &'a Surface,
    pcurve: &'a Curve2,
    fin: Sense,
    /// G2: the face's normal curvature is asked too.
    bend: bool,
    /// On the isoparametric fill from G2: the face's height jet to this order too
    /// (`scx_make::MatchedAcross::jet`).
    jet: Option<usize>,
}

impl<'a> MatchSide<'a> {
    /// The part of the side between fractions `lo` and `hi` of its run, run the same way.
    fn part(&self, lo: f64, hi: f64) -> Option<MatchSide<'a>> {
        // The run's own end exactly at its end.
        let at = |t: f64| match (t >= 1.0, self.sense) {
            (true, Sense::Forward) => self.interval.max(),
            (true, Sense::Reversed) => self.interval.min(),
            (false, _) => self.at(t),
        };
        let (a, b) = (at(lo), at(hi));
        Some(MatchSide {
            curve: self.curve,
            interval: Extent1d::new(a.min(b), a.max(b))?,
            sense: self.sense,
            across: self.across.as_ref().map(|f| FaceAcross {
                surface: f.surface,
                pcurve: f.pcurve,
                fin: f.fin,
                bend: f.bend,
                jet: f.jet,
            }),
        })
    }

    /// The edge's parameter at `t` of the patch's run (0 at its start).
    fn at(&self, t: f64) -> f64 {
        let (a, b) = (self.interval.min(), self.interval.max());
        match self.sense {
            Sense::Forward => a + (b - a) * t,
            Sense::Reversed => b - (b - a) * t,
        }
    }

    /// The span side a jet at `s` reads: below at the interval's end.
    fn side(&self, s: f64) -> Approach {
        if s >= self.interval.max() {
            Approach::Below
        } else {
            Approach::Above
        }
    }

    /// The unit tangent in the patch's sense at `t`.
    fn tangent(&self, t: f64) -> Option<Vec3> {
        let s = self.at(t);
        let d = self.curve.jet::<1>(s, self.side(s)).d[0] * self.sense.sign();
        d.normalized().map(UnitVec3::as_vec)
    }

    /// The station at `t`: the point and what the face across asks (G1, G2), and, for the
    /// largest curvature beside the loop, the face's largest principal curvature there (0
    /// where G2 is not asked).
    fn station(&self, t: f64, corner: bool) -> Option<(MatchedStation, f64)> {
        let s = self.at(t);
        let side = self.side(s);
        let point = self.curve.point(s);
        let Some(face) = &self.across else {
            let station = MatchedStation {
                point,
                across: None,
                corner,
                clash: false,
            };
            return Some((station, 0.0));
        };
        let uv = face.pcurve.point(s);
        let sides = [Approach::Above; 2];
        let normal = face.surface.normal(uv, sides)?.as_vec();
        // The face's boundary runs the edge by its use's sense, counter-clockwise about the
        // face's front: away from the face is the boundary's right, `boundary x normal`.
        let along = self.curve.jet::<1>(s, side).d[0] * face.fin.sign();
        let leave = along.cross(normal).normalized()?.as_vec();
        let (bend, largest) = if face.bend {
            let b = face.surface.normal_curvature(uv, sides, leave)?;
            (Some(b.along), b.largest)
        } else {
            (None, 0.0)
        };
        // The face as a height over its tangent plane to the order asked (the pin's
        // `Beside::across`, `surface_jet` for a G2 to G4 edge of its general fill).
        let jet = match face.jet {
            Some(order) => Some(surface_jet(face.surface, uv, sides, normal, leave, order)?),
            None => None,
        };
        Some((
            MatchedStation {
                point,
                across: Some(MatchedAcross {
                    leave,
                    normal,
                    bend,
                    jet,
                }),
                corner,
                clash: false,
            },
            largest,
        ))
    }
}

/// Whether the loop turns a corner where each side starts: the side arriving and the one
/// leaving go different ways, by more than [`CORNER_TURN_DEG`].
fn corners(sides: &[MatchSide<'_>]) -> Result<Vec<bool>, Fail> {
    let n = sides.len();
    let turn = scx_num::fmath::cos(CORNER_TURN_DEG.to_radians());
    let mut corner = vec![false; n];
    for (k, slot) in corner.iter_mut().enumerate() {
        let (Some(a), Some(b)) = (sides.get((k + n - 1) % n), sides.get(k)) else {
            return Err(defect());
        };
        if let (Some(arrive), Some(leave)) = (a.tangent(1.0), b.tangent(0.0)) {
            *slot = arrive.dot(leave) < turn;
        }
    }
    Ok(corner)
}

/// The hole filled by the pin's matched fill (`fill::matched_patch` over
/// `fill_matched::fill_matched`): one height field over the loop's plane, through `points`
/// (row PF1797), meeting the faces round it as `continuity` asks: G1 within
/// [`PATCH_ANGLE_TOL_DEG`], and for G2 also within [`CURVATURE_SHARE`] of the largest
/// curvature beside the loop, at every station clear of the corners; within the fill's
/// tolerance of the loop and of the points; each edge's use written by its certified
/// projection, which must stay within that tolerance ([`PatchCause::OffFill`]). Anything the
/// fill cannot meet is refused as [`PatchCause::Patch`]. On failure `t` is left part-edited.
///
/// Short of G2 (G1 asked, row PF1792, or G0 through points), only where the loop stands as a
/// height field over its plane ([`scx_make::stands_as_height_field`], decided before the
/// fill); where it does not, the pin's isoparametric fill ([`scx_make::iso_fill`], PF1799
/// through points, PF1910 at G1 without) on a loop it lays out (three or more corners, its
/// sides running corner to corner over one edge or several, or a loop of fewer than three
/// corners in four pieces), else `None`, for the caller's tangent n-sided patch or refusal. On a height field this fill meets the pin's angle (its
/// `a_five_sided_window_fills_g1` holds under 0.1 degree). `alone` for a rim's patch
/// (row PF2701, as [`place`]'s `rim`).
#[allow(clippy::too_many_arguments)]
fn place_matched(
    body: &Brep,
    t: &mut Draft,
    runs: &[Run],
    face_sides: [scx_brep::ShellId; 2],
    alone: bool,
    asked: Asked<'_>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, Fail> {
    let Asked {
        continuity,
        points,
        crown,
    } = asked;
    let g2 = continuity == Continuity::G2;
    // G3 and G4 hold derivatives the matched height field does not: only the general fill
    // takes them (row PF3029), as the pin's `patch_edges_report` sends them to `general_fill`.
    // perf: new work where G3 and G4 were refused before (PF3029), instructions per
    // patch_edges against the pin's patch_edges_report on the three-round corner: G3 12.64e9
    // against 5.78e9 (2.19x), G4 66.40e9 against 52.28e9 (1.27x); about 60% of G3 is the
    // joins' certified tangency, which the pin does not prove (research 88 PF3029).
    let past_g2 = continuity.order() > 2;
    // A crown beside a G1 or G2 side is the general fill's; at G0 the height field's.
    let crowned = crown != 0.0 && continuity != Continuity::G0;
    let edges: Vec<EdgeId> = runs.iter().map(|r| r.edge).collect();
    let zone = doc.resolution().zone();
    let mut sides = Vec::with_capacity(runs.len());
    // The fill's distance tolerance, the pin's `face_tolerance`: 1e-6 of the body's size, at
    // least 1e-5 mm (the pin's constants). The size is the pin's `placed_size`: the diameter
    // of the vertices' enclosing ball (PF2023), which a rigid motion leaves as it is. A body
    // with no vertices takes its box's diagonal, as the pin's does.
    let vertices: Vec<_> = body.vertices().map(scx_brep::Vertex::point).collect();
    let size = match Ball::enclosing(&vertices) {
        Some(ball) => ball.diameter(),
        None => body.bounding_box().map_or(0.0, |b| b.size().length()),
    };
    let tol = (size * 1e-6).max(1e-5);
    for r in runs {
        let edge = body.edge(r.edge).ok_or_else(defect)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Err(defect());
        };
        let across = if continuity == Continuity::G0 {
            None
        } else {
            let u = edge.uses().next().ok_or_else(defect)?;
            let face = u.face();
            let UseGeom::Pcurve { curve: pcurve, .. } = u.geom() else {
                if !g2 && !past_g2 && !crowned {
                    // no face across to read: not this route short of G2 (a crown has no
                    // other)
                    return Ok(None);
                }
                return Err(Fail::Item(PatchCause::Neighbour {
                    edges: edges.clone(),
                    face: face.id(),
                }));
            };
            Some(FaceAcross {
                surface: face.surface(),
                pcurve,
                fin: u.sense(),
                bend: g2,
                jet: None,
            })
        };
        sides.push(MatchSide {
            curve,
            interval: *interval,
            sense: r.sense,
            across,
        });
    }
    let n = sides.len();
    let corner = corners(&sides)?;
    let no_station = |k: usize| {
        Fail::Item(PatchCause::Patch {
            edges: edges.clone(),
            cause: PatchError::Refused(scx_make::PatchRefusal::Neighbour(k)),
        })
    };
    let mut stations = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
        let side = sides
            .get(k)
            .ok_or(PatchError::Refused(scx_make::PatchRefusal::Neighbour(k)))?;
        ts.iter()
            .map(|&t| {
                let at_corner = t == 0.0 && corner.get(k).copied().unwrap_or(false);
                side.station(t, at_corner)
                    .map(|s| s.0)
                    .ok_or(PatchError::Refused(scx_make::PatchRefusal::Neighbour(k)))
            })
            .collect()
    };
    let failed = |e: PatchError, edges: Vec<EdgeId>| match e {
        PatchError::Exhausted(_) => Fail::Error(RepairError::Exhausted { item: 0, work: 0 }),
        PatchError::Stopped => Fail::Error(RepairError::Cancelled),
        e @ (PatchError::Surface(_) | PatchError::Defect { .. }) => {
            Fail::Error(RepairError::Defect(RepairDefect::Patch(Box::new(e))))
        }
        cause => Fail::Item(PatchCause::Patch { edges, cause }),
    };
    // perf: short of G2, and at G2 through points (PF1848), a loop's first round of
    // stations is read once more for this decision (PF1792)
    // A crowned spec takes the general fill whatever the loop stands as (the pin's
    // `patch_edges_report` sends every spec but the plain one to `general_fill`, PF1848), so
    // the height-field test is not read for it.
    // perf: a crown is new work where it was refused before (PF1848, SD153): the box top G1
    // crowned 0.25 takes 1.69e8 instructions per patch_edges against the pin's 0.83e8
    // (2.03x), the cylinder end ring 4.74e9 against 1.46e9 (3.24x).
    // G0 through points (row PF1849): the pin's general fill wherever it lays the loop out,
    // a height field or not (`patch_edges_report` sends every spec but the plain one to
    // `general_fill`): the regular pentagon top through a point is its five patches about the
    // centre, the cylinder's end through the ring of guides its ring. A loop it lays out no
    // way (fewer than three corners on other than four pieces, which the pin refuses) keeps
    // the matched height field where it stands as one, decided from the corners before any
    // fill.
    // perf: new work where the matched field built before (PF1849), instructions per
    // patch_edges against the pin's patch_edges_report: see research 88 "ledger-fill-1
    // slice 1".
    let g0_points = continuity == Continuity::G0 && !points.is_empty();
    // The plain G0 fill (no points, no crown): the pin's `patch_edges` fills every loop off a
    // plane by its height field over the loop's plane (`fill::fill_loop`); the matched fill
    // at G0 is that field. Where the loop stands as one it is taken (row PF3248: an n-sided
    // patch about the middles' mean folds over a reflex corner, the dart's centre lying
    // outside the rim); where it does not, the caller's n-sided patch, decided from the loop
    // before any fill (the pin refuses such a loop).
    let plain = continuity == Continuity::G0 && points.is_empty() && crown == 0.0;
    if plain && !stands_as_height_field(n, &mut stations).map_err(|e| failed(e, edges.clone()))? {
        return Ok(None);
    }
    'general: {
        if plain
            || !(crowned
                || past_g2
                || g0_points
                || ((!g2 || !points.is_empty())
                    && !stands_as_height_field(n, &mut stations)
                        .map_err(|e| failed(e, edges.clone()))?))
        {
            break 'general;
        }
        // Through points, or at G1 (PF1910), on a loop no height field takes: the pin's
        // general fill (`fill_iso::iso_fill`, row PF1799), its layout decided here from the
        // loop before any fill; loops with no layout here are the caller's.
        // perf: new work where the loop was refused before; on the G1 box top the whole
        // patch_edges (fill, join, proofs) takes about 37 ms (the fill 25.5) against the
        // pin's 10.5 ms for its patch_edges_report (no stitch); on the G1 cylinder end
        // through 4 guides (ring) 1246 ms (the fill 610) against the pin's 518. At G2
        // (PF1848), counted in instructions per call against the pin's patch_edges_report:
        // the box top 5.23e9 against 3.72e9 (1.41x), the cylinder end ring 8.42e9 against
        // 2.33e9 (3.6x; about a third of it proving the joins, which the pin does not).
        // G1 with no points on a loop no height field takes goes here too (row PF1910): the
        // pin's `patch_edges_report` sends every spec but the plain G0 one to `general_fill`.
        // perf: new work where the tangent n-sided patch refused (PF1910), instructions per
        // patch_edges against the pin's patch_edges_report: box top 1.32e8 against 0.72e8
        // (1.83x), hexagon 4.72e8 against 2.05e8 (2.31x), cylinder end ring 4.26e9 against
        // 1.42e9 (2.99x).
        // The pin's pieces (`kernel::fill::loop_pieces`): a loop of one edge in four equal
        // pieces of its parameter, of two edges in two each.
        let per = match n {
            1 => 4,
            2 => 2,
            _ => 1,
        };
        let mut pieces = Vec::with_capacity(n * per);
        for side in &sides {
            for j in 0..per {
                let (lo, hi) = (j as f64 / per as f64, (j + 1) as f64 / per as f64);
                let mut piece = side.part(lo, hi).ok_or_else(defect)?;
                // From G2 the general fill reads each face's height jet to the order asked
                // (PF1848, PF3029).
                if let Some(face) = piece.across.as_mut() {
                    face.jet = (continuity.order() >= 2).then_some(continuity.order());
                }
                pieces.push(piece);
            }
        }
        let piece_corner = corners(&pieces)?;
        let Some(layout) = IsoLayout::of(&piece_corner) else {
            // A crown or points have no other fill: the general fill's refusal of the layout.
            // A plain G1 loop with no layout here (fewer than three corners, not four
            // edges) is the caller's tangent n-sided patch, chosen from the corners before
            // any fill (the pin refuses such a loop: `iso_fill`'s "fewer than three corners").
            if crowned || past_g2 {
                return Err(Fail::Item(PatchCause::Patch {
                    edges,
                    cause: PatchError::Unsupported(scx_make::PatchUnsupported::IsoLayout {
                        sides: piece_corner.len(),
                        corners: piece_corner.iter().filter(|c| **c).count(),
                    }),
                }));
            }
            // G0 through points with no layout: the matched height field where the loop
            // stands as one.
            if g0_points
                && stands_as_height_field(n, &mut stations).map_err(|e| failed(e, edges.clone()))?
            {
                break 'general;
            }
            return Ok(None);
        };
        let mut piece_stations =
            |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
                let side = pieces
                    .get(k)
                    .ok_or(PatchError::Refused(scx_make::PatchRefusal::Neighbour(k)))?;
                ts.iter()
                    .map(|&t| {
                        let at_corner = t == 0.0 && piece_corner.get(k).copied().unwrap_or(false);
                        side.station(t, at_corner)
                            .map(|s| s.0)
                            .ok_or(PatchError::Refused(scx_make::PatchRefusal::Neighbour(k)))
                    })
                    .collect()
            };
        let patch_sides: Vec<PatchSide> = pieces
            .iter()
            .map(|p| PatchSide::new(p.curve.clone(), p.interval))
            .collect();
        let spec = IsoSpec {
            tol,
            angle_tol: PATCH_ANGLE_TOL_DEG.to_radians(),
            corner_turn: CORNER_TURN_DEG.to_radians(),
            points,
            crown,
        };
        let made = PlainCx::metered(budget, &doc, stop, |cx| {
            iso_fill(&patch_sides, &mut piece_stations, &spec, cx)
        })
        .map_err(|e| failed(e, edges.clone()))?;
        // What the fill reached at its stations, the pin's `PatchReport` for this route
        // (`jumps`, `normal_excess_deg`). Past G2 nothing else bounds the orders asked: the
        // fill holds them as tightly as its finest space allows and does not refuse a miss
        // (the pin's `fill_iso.rs:1461`), so the faces owe the order-k jumps' proof.
        // sampled: G2 to G4's order-k seam jumps are read at the stations (Owed::IsoOrderJump)
        let achieved = made.faces.achieved;
        let owed = if continuity.order() >= 2 {
            vec![Owed::IsoOrderJump]
        } else {
            Vec::new()
        };
        // One patch is joined by its corners; the others by their pieces, each run's in its
        // order.
        let by_run = (layout != IsoLayout::One).then(|| {
            made.faces
                .borders
                .chunks(per)
                .map(|c| c.iter().flatten().copied().collect::<Vec<_>>())
                .collect::<Vec<_>>()
        });
        let faces = join_in(
            body,
            t,
            &Sheet {
                runs,
                brep: made.body,
                inner: &[],
                pieces: by_run,
                face_sides,
                alone,
            },
            doc,
            budget,
            stop,
        )?;
        return Ok(Some(Placed {
            fill: Fill::Iso,
            faces: faces.0,
            inner: faces.1,
            jumps: Vec::new(),
            raised: Vec::new(),
            matched: None,
            iso: Some(achieved),
            owed,
        }));
    }
    // The largest curvature beside the loop, at the first round's stations (G2 only).
    let mut largest = 0.0f64;
    for (k, side) in sides.iter().enumerate().filter(|_| g2) {
        for i in 0..16 {
            let (_, l) = side
                .station(f64::from(i) / 16.0, false)
                .ok_or_else(|| no_station(k))?;
            largest = largest.max(l);
        }
    }
    if g2 && !(largest > 0.0 && largest.is_finite()) {
        // Every face beside the loop is flat: nothing sets a curvature scale (the pin's
        // tolerance is a share of a round's).
        return Err(Fail::Item(PatchCause::Patch {
            edges,
            cause: PatchError::Refused(scx_make::PatchRefusal::MatchSpec),
        }));
    }
    let spec = MatchedSpec {
        tol,
        angle_tol: PATCH_ANGLE_TOL_DEG.to_radians(),
        // G1 asks no curvature: nothing to hold it to.
        curvature_tol: if g2 {
            CURVATURE_SHARE * largest
        } else {
            f64::INFINITY
        },
        points,
        crown,
    };
    let fill = fill_matched(n, &mut stations, &spec, budget, stop)
        .map_err(|e| failed(e, edges.clone()))?;
    // The loop runs counter-clockwise about the face's front where it runs so about the
    // plane's normal; otherwise the surface is turned over.
    let surface = Surface::Nurbs(std::sync::Arc::new(fill.surface.clone()));
    let surface = if fill.counter_clockwise {
        surface
    } else {
        surface.reversed(ParamAxis::U).0
    };
    // The fill's parameters are its plane's coordinates (`u` negated where the surface was
    // turned over), so each edge's pcurve is its curve's projection onto that plane, exact
    // at the curve's own parameter: the pin's pcurves. Its gap on the fill is certified and
    // recorded on the use; a gap past the fill's tolerance refuses, and one past the edge's
    // reach is a declared raise, as a cap's rim is.
    let (sx, sz) = if fill.counter_clockwise {
        (1.0, 1.0)
    } else {
        (-1.0, -1.0)
    };
    let chart = Frame::from_axes(fill.origin, fill.axes[0] * sx, fill.normal * sz)
        .ok()
        .and_then(|f| Chart::new(f, Sense::Forward, ChartKind::Plane).ok())
        .ok_or_else(defect)?;
    let mut given = Vec::with_capacity(runs.len());
    let mut raised = Vec::new();
    for r in runs {
        let edge = body.edge(r.edge).ok_or_else(defect)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Err(defect());
        };
        let reference = [interval.min(), interval.max()].map(|x| chart.inverse(curve.point(x)));
        let pcurve = OnChart::new(curve.clone(), chart, *interval, reference)
            .map(|c| Curve2::OnChart(std::sync::Arc::new(c)))
            .map_err(|_| defect())?;
        let width = zone.mm() / 64.0;
        let gap = match pcurve_edge_gap(
            &surface,
            &pcurve,
            curve,
            interval,
            Aim::Width(width),
            budget,
            stop,
        ) {
            Ok(g) => g,
            // A search the cap or precision ended still leaves a certified bracket.
            Err(GapError::Undecided {
                reached,
                why: Short::Exhausted(_) | Short::Precision,
            }) if reached.upper().is_finite() => reached,
            Err(_) if stop.is_set() => return Err(Fail::Error(RepairError::Cancelled)),
            Err(_) => return Err(defect()),
        };
        let need = gap.upper();
        if !at_most(need, tol) {
            return Err(Fail::Item(PatchCause::OffFill {
                edges,
                edge: r.edge,
                gap: need,
                within: tol,
            }));
        }
        let cert = Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(need),
            method: Method::Interval,
            reads: Reads::NONE,
        };
        let bound = Accuracy::new(cert.bound).map(|acc| {
            std::sync::Arc::new(Recorded {
                acc,
                basis: Basis::Certified(cert),
            })
        });
        given.push(Given {
            edge: r.edge,
            sense: r.sense,
            pcurve,
            interval: *interval,
            bound,
        });
        // A reach: the recorded accuracy, at least the zone (finish's rule).
        let before = edge
            .accuracy()
            .map(|x| x.acc)
            .filter(|a| a.length().mm() > zone.mm())
            .or_else(|| Accuracy::new(zone))
            .ok_or_else(defect)?;
        if need <= before.length().mm()
            || raised
                .iter()
                .any(|x: &Raise| x.entity == Entity::Edge(r.edge))
        {
            continue;
        }
        let rec = crate::hold::measured(need).ok_or_else(defect)?;
        raised.push(Raise {
            entity: Entity::Edge(r.edge),
            before,
            after: rec.acc,
        });
        t.edge_mut(r.edge).ok_or_else(defect)?.accuracy = Some(rec);
    }
    let seq = vec![runs.iter().map(|r| (r.edge, r.sense)).collect::<Vec<_>>()];
    let (loops, _) = t
        .fitted_loops(
            &surface,
            &seq,
            &given,
            &doc,
            scx_brep::op::Proofs::Prove,
            budget,
            stop,
        )
        .map_err(|cause| pcurve_fail(stop, &edges, cause))?;
    let face = t
        .add_face(FaceRecord::new(surface, face_sides, loops))
        .map_err(|_| defect())?;
    Ok(Some(Placed {
        fill: Fill::Matched,
        faces: vec![face],
        inner: Vec::new(),
        jumps: Vec::new(),
        raised,
        matched: Some(Matched {
            angle: fill.normal_deviation,
            angle_tol: spec.angle_tol,
            curvature: fill.curvature_mismatch,
            curvature_tol: spec.curvature_tol,
            curvature_all: fill.curvature_mismatch_all,
            deviation: fill.deviation,
            points: fill.point_deviation,
            tol,
            spans: fill.spans,
            stations: fill.stations,
        }),
        iso: None,
        owed: Vec::new(),
    }))
}

/// Whether `x` is at or below `limit`; never for a NaN.
fn at_most(x: f64, limit: f64) -> bool {
    matches!(
        x.partial_cmp(&limit),
        Some(core::cmp::Ordering::Less | core::cmp::Ordering::Equal)
    )
}

/// One hole closed in `t` by a cap on `on`'s face (see the [module](self)). On failure `t`
/// is left part-edited, for the caller to drop.
fn place_on(
    body: &Brep,
    t: &mut Draft,
    runs: &[Run],
    on: &On<'_>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Placed, Fail> {
    let edges: Vec<EdgeId> = runs.iter().map(|r| r.edge).collect();
    stop.check()
        .map_err(|_| Fail::Error(RepairError::Cancelled))?;
    budget
        .charge(1)
        .map_err(|_| Fail::Error(RepairError::Exhausted { item: 0, work: 0 }))?;
    let no_support = || Fail::Item(PatchCause::SupportFace { face: on.face });
    let support = on.body.face(on.face).ok_or_else(no_support)?;
    let outer = support.record().loops.first().ok_or_else(no_support)?;
    // The first rim edge's middle and its direction as the cap runs it.
    let first = runs.first().ok_or_else(defect)?;
    let EdgeShape::Curve { curve, interval } = body.edge(first.edge).ok_or_else(defect)?.shape()
    else {
        return Err(defect());
    };
    let mid = 0.5 * (interval.min() + interval.max());
    let point = curve.point(mid);
    let along = curve.jet::<1>(mid, Approach::Above).d[0] * first.sense.sign();
    // The support's outer loop nearest it, and how the loop runs there (the pin's
    // `component_along` of the boundary's direction on the rim's).
    let mut nearest: Option<(f64, f64)> = None;
    for u in &outer.uses {
        let EdgeShape::Curve { curve, interval } = on.body.edge(u.edge).ok_or_else(defect)?.shape()
        else {
            continue;
        };
        let inversion = curve
            .invert_within(point, Some(interval), budget, stop)
            .map_err(|e| match e {
                scx_curve::CurveError::Stopped => Fail::Error(RepairError::Cancelled),
                scx_curve::CurveError::Exhausted(_) => {
                    Fail::Error(RepairError::Exhausted { item: 0, work: 0 })
                }
                _ => defect(),
            })?;
        let foot = curve.foot_within(interval, point, inversion);
        let runs_as = curve.jet::<1>(foot.at, Approach::Above).d[0] * u.sense.sign();
        if nearest.is_none_or(|(d, _)| foot.distance < d) {
            nearest = Some((foot.distance, runs_as.dot(along)));
        }
    }
    let (gap, same) = nearest.ok_or_else(no_support)?;
    let off = |edge, gap| {
        Fail::Item(PatchCause::OffSupport {
            edges: edges.clone(),
            edge,
            gap,
            within: on.within,
        })
    };
    // The pin's own floor on the component (`patch_edges_on_face`): square is undecided.
    if !at_most(gap, on.within.mm()) || !same.is_finite() || same.abs() < 1e-20 {
        return Err(off(first.edge, gap));
    }
    let surface = if same > 0.0 {
        support.surface().clone()
    } else {
        support.surface().reversed(ParamAxis::U).0
    };
    // The cap takes the sides of the face round the hole.
    let round = body
        .edge(first.edge)
        .and_then(|e| e.fins().next())
        .ok_or_else(defect)?
        .face;
    let face_sides = body.face(round).ok_or_else(defect)?.record().sides;
    let uses = runs
        .iter()
        // A placeholder the writer replaces.
        .map(|r| EdgeUse::new(r.edge, r.sense, UseGeom::Point(Point2::new(0.0, 0.0))))
        .collect();
    let face = t
        .add_face(FaceRecord::new(
            surface,
            face_sides,
            vec![LoopRecord::new(uses)],
        ))
        .map_err(|_| defect())?;
    let projected = t
        .write_pcurves_projecting(face, &doc, on.within, budget, stop)
        .map_err(|cause| pcurve_fail(stop, &edges, cause))?;
    // A reach: the recorded accuracy, at least the zone (finish's rule).
    let zone = doc.resolution().zone();
    let mut raised = Vec::new();
    for p in projected {
        let need = p.gap.upper();
        if !at_most(need, on.within.mm()) {
            return Err(off(p.edge, need));
        }
        let before = body
            .edge(p.edge)
            .ok_or_else(defect)?
            .accuracy()
            .map(|r| r.acc)
            .filter(|a| a.length().mm() > zone.mm())
            .or_else(|| Accuracy::new(zone))
            .ok_or_else(defect)?;
        if need <= before.length().mm()
            || raised
                .iter()
                .any(|r: &Raise| r.entity == Entity::Edge(p.edge))
        {
            continue;
        }
        let rec = crate::hold::measured(need).ok_or_else(defect)?;
        raised.push(Raise {
            entity: Entity::Edge(p.edge),
            before,
            after: rec.acc,
        });
        t.edge_mut(p.edge).ok_or_else(defect)?.accuracy = Some(rec);
    }
    Ok(Placed {
        fill: Fill::Support,
        faces: vec![face],
        inner: Vec::new(),
        jumps: Vec::new(),
        raised,
        matched: None,
        iso: None,
        owed: Vec::new(),
    })
}

/// Each run's neighbour, the face across it, as the tangent patch takes it: a plane by its
/// normal, a cylinder by its axis.
fn neighbours(body: &Brep, runs: &[Run], edges: &[EdgeId]) -> Result<Vec<Neighbour>, Fail> {
    let mut out = Vec::with_capacity(runs.len());
    for r in runs {
        let face = body
            .edge(r.edge)
            .and_then(|e| e.fins().next())
            .ok_or_else(defect)?
            .face;
        let nb = match body.face(face).ok_or_else(defect)?.surface() {
            Surface::Plane(p) => Neighbour::Plane {
                normal: p.frame().z().into(),
            },
            Surface::Cylinder(c) => Neighbour::Cylinder {
                origin: c.frame().origin(),
                axis: c.frame().z().into(),
            },
            _ => {
                return Err(Fail::Item(PatchCause::Neighbour {
                    edges: edges.to_vec(),
                    face,
                }));
            }
        };
        out.push(nb);
    }
    Ok(out)
}

/// MK11's patch of one hole, before it is joined.
struct Sheet<'a> {
    runs: &'a [Run],
    brep: Brep,
    /// An n-sided patch's inner joins; empty for a Coons patch.
    inner: &'a [InnerJoin],
    /// For each run, the sheet's edges along it in its order, each run the run's way, where
    /// the sheet gives them (an isoparametric fill about a centre or in a ring); `None` where
    /// they are found from the hole's corners.
    pieces: Option<Vec<Vec<EdgeId>>>,
    face_sides: [scx_brep::ShellId; 2],
    /// A rim's patch, made alone (row PF2701): the draft's loop edges have no face round
    /// them to rejoin.
    alone: bool,
}

/// Each border edge of the patch sheet with the hole's run it lies on.
struct Border {
    /// The sheet's edge.
    edge: EdgeId,
    /// The run's index.
    run: usize,
    /// Whether the sheet's face runs it the hole's way.
    with: bool,
}

/// The sheet's vertices at the hole's corners (each within its reach of exactly one,
/// [`corner_vertices`]), its border edges with their runs, and its middles by side.
fn borders(
    body: &Brep,
    s: &Sheet<'_>,
    m: &Brep,
    res: Resolution,
) -> Result<(BTreeMap<VertexId, VertexId>, Vec<Border>), Fail> {
    let corner = corner_vertices(body, s, m, res)?;
    // An n-sided patch's middle of side `i`: its inner edge `i`'s end that is not the centre.
    let mut middle: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, j) in s.inner.iter().enumerate() {
        let ends = m.edge(j.edge).ok_or_else(defect)?.ends();
        let centre = s
            .inner
            .iter()
            .find(|k| k.edge != j.edge)
            .and_then(|k| m.edge(k.edge))
            .map(scx_brep::Edge::ends)
            .and_then(|k| ends.iter().copied().find(|v| k.contains(v)))
            .ok_or_else(defect)?;
        let mid = ends
            .iter()
            .copied()
            .find(|v| *v != centre)
            .ok_or_else(defect)?;
        middle.insert(mid, i);
    }
    let mut out = Vec::new();
    for e in m.edges() {
        let mut fins = e.fins();
        let (Some(fin), None) = (fins.next(), fins.next()) else {
            continue;
        };
        // A three-sided patch's pole (the general fill's collapsed edge) borders no run.
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let [p, q] = e.ends();
        let run = match (
            corner.get(&p),
            corner.get(&q),
            middle.get(&p),
            middle.get(&q),
        ) {
            (Some(a), Some(b), None, None) => s
                .runs
                .iter()
                .position(|r| (r.start, r.end) == (*a, *b) || (r.start, r.end) == (*b, *a)),
            (Some(c), None, None, Some(&i)) | (None, Some(c), Some(&i), None) => s
                .runs
                .get(i)
                .filter(|r| r.start == *c || r.end == *c)
                .map(|_| i),
            _ => None,
        }
        .ok_or_else(defect)?;
        let r = s.runs.get(run).ok_or_else(defect)?;
        let (from, to) = match fin.sense {
            Sense::Forward => (p, q),
            Sense::Reversed => (q, p),
        };
        let with = corner.get(&from) == Some(&r.start) || corner.get(&to) == Some(&r.end);
        out.push(Border {
            edge: e.id(),
            run,
            with,
        });
    }
    let per_run = if s.inner.is_empty() { 1 } else { 2 };
    if out.len() != s.runs.len() * per_run {
        return Err(defect());
    }
    Ok((corner, out))
}

/// The sheet's vertices at the hole's corners: each within the reach of exactly one run's
/// start. The sheet's corners are its sides' curve ends; a hole vertex stands within its
/// reach of those ends (its recorded accuracy, at least the zone: finish's rule, 09 §3), so
/// a vertex an imported file states to 1e-4 that sits 2e-5 off its curves is still that
/// corner (row PF3247), and a vertex recording nothing is matched within the zone as before.
fn corner_vertices(
    body: &Brep,
    s: &Sheet<'_>,
    m: &Brep,
    res: Resolution,
) -> Result<BTreeMap<VertexId, VertexId>, Fail> {
    let mut corner: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    for v in m.vertices() {
        let mut near = s.runs.iter().filter(|r| {
            body.vertex(r.start).is_some_and(|b| {
                (b.point() - v.point()).length() <= scx_brep::need::reach(b.accuracy(), res)
            })
        });
        if let Some(r) = near.next() {
            if near.next().is_some() {
                return Err(defect());
            }
            corner.insert(v.id(), r.start);
        }
    }
    Ok(corner)
}

/// The sheet `m`'s border edges by run, as [`Sheet::pieces`] gives them, each with whether
/// the sheet's face runs it the hole's way: each piece runs from the vertex it shares with
/// the piece before it round the loop, whatever its own curve's direction (a centred
/// sheet's halves run their curves opposite ways).
fn piece_borders(m: &Brep, pieces: &[Vec<EdgeId>]) -> Result<Vec<Border>, Fail> {
    let all: Vec<(usize, EdgeId)> = pieces
        .iter()
        .enumerate()
        .flat_map(|(run, edges)| edges.iter().map(move |&e| (run, e)))
        .collect();
    if all.len() < 3 {
        return Err(defect());
    }
    let ends = |e: EdgeId| m.edge(e).map(scx_brep::Edge::ends).ok_or_else(defect);
    let mut out = Vec::with_capacity(all.len());
    for (k, &(run, edge)) in all.iter().enumerate() {
        let before = all
            .get((k + all.len() - 1) % all.len())
            .ok_or_else(defect)?
            .1;
        let [p, q] = ends(edge)?;
        let shared = ends(before)?;
        let start = if shared.contains(&p) {
            p
        } else if shared.contains(&q) {
            q
        } else {
            return Err(defect());
        };
        let e = m.edge(edge).ok_or_else(defect)?;
        let mut fins = e.fins();
        let (Some(fin), None) = (fins.next(), fins.next()) else {
            return Err(defect());
        };
        let from = match fin.sense {
            Sense::Forward => p,
            Sense::Reversed => q,
        };
        out.push(Border {
            edge,
            run,
            with: from == start,
        });
    }
    Ok(out)
}

/// MK11's sheet joined into `t` at the hole (module docs): its faces and inner joins in the
/// draft's ids.
fn join_in(
    body: &Brep,
    t: &mut Draft,
    s: &Sheet<'_>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<FaceId>, Vec<Join>), Fail> {
    let res = doc.resolution();
    let edges: Vec<EdgeId> = s.runs.iter().map(|r| r.edge).collect();
    let (corner, mut border) = match &s.pieces {
        Some(p) => (
            corner_vertices(body, s, &s.brep, res)?,
            piece_borders(&s.brep, p)?,
        ),
        None => borders(body, s, &s.brep, res)?,
    };
    // A sheet that runs the hole the wrong way is turned over; its ids are kept.
    let turned;
    let m = if border.first().is_some_and(|b| !b.with) {
        let mut d = s.brep.edit();
        d.reverse_sheet(&doc).map_err(|_| defect())?;
        turned = d.finish(&doc).map_err(|_| defect())?.0;
        border = match &s.pieces {
            Some(p) => piece_borders(&turned, p)?,
            None => borders(body, s, &turned, res)?.1,
        };
        &turned
    } else {
        &s.brep
    };
    if border.iter().any(|b| !b.with) {
        return Err(defect());
    }
    // The sheet's vertices: the corners the hole's, the others new.
    let mut vs = corner;
    for v in m.vertices() {
        if let btree_map::Entry::Vacant(slot) = vs.entry(v.id()) {
            slot.insert(t.add_vertex(v.record().clone()).map_err(|_| defect())?);
        }
    }
    let map_ends = |ends: [VertexId; 2]| -> Result<[VertexId; 2], Fail> {
        Ok([
            *vs.get(&ends[0]).ok_or_else(defect)?,
            *vs.get(&ends[1]).ok_or_else(defect)?,
        ])
    };
    let mut es: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut touched: BTreeSet<FaceId> = BTreeSet::new();
    for (i, r) in s.runs.iter().enumerate() {
        // The face round the hole, whose loop takes the patch's edges; none round a rim.
        let round = if s.alone {
            None
        } else {
            let f = body
                .edge(r.edge)
                .and_then(|e| e.fins().next())
                .ok_or_else(defect)?
                .face;
            touched.insert(f);
            Some(f)
        };
        let mine: Vec<&Border> = border.iter().filter(|b| b.run == i).collect();
        let old = body.edge(r.edge).ok_or_else(defect)?.ends();
        let placeholder = UseGeom::Point(Point2::new(0.0, 0.0));
        if s.pieces.is_some() {
            // The pieces replace the hole's edge, round the face the other way: from the
            // run's end back to its start.
            let mut at = r.end;
            let mut uses = Vec::with_capacity(mine.len());
            for b in mine.iter().rev() {
                let mut g = m.edge(b.edge).ok_or_else(defect)?.geometry().clone();
                g.ends = map_ends(g.ends)?;
                let [p, q] = g.ends;
                let (sense, next) = if q == at {
                    (Sense::Reversed, p)
                } else if p == at {
                    (Sense::Forward, q)
                } else {
                    return Err(defect());
                };
                let x = t.add_edge(g).map_err(|_| defect())?;
                // Each piece lies on the hole's edge: a piece of it (PF2315).
                t.derive(x, Origin::Edge(r.edge)).map_err(|_| defect())?;
                es.insert(b.edge, x);
                uses.push(EdgeUse::new(x, sense, placeholder.clone()));
                at = next;
                // A vertex between two pieces is new, on the hole's edge.
                if at != r.start {
                    t.derive(at, Origin::Edge(r.edge)).map_err(|_| defect())?;
                }
            }
            if at != r.start {
                return Err(defect());
            }
            if let Some(round) = round {
                let found = t
                    .edit_face(round, |f| {
                        for l in &mut f.loops {
                            if let Some(at) = l.uses.iter().position(|u| u.edge == r.edge) {
                                l.uses.splice(at..=at, uses.iter().cloned());
                                return true;
                            }
                        }
                        false
                    })
                    .ok_or_else(defect)?;
                if !found {
                    return Err(defect());
                }
            }
            t.remove_edge(r.edge).ok_or_else(defect)?;
        } else if let [one] = mine.as_slice() {
            // The hole's edge takes the side's curve and direction.
            let g = m.edge(one.edge).ok_or_else(defect)?.geometry();
            let ends = map_ends(g.ends)?;
            let flip = ends != old;
            let h = t.edge_mut(r.edge).ok_or_else(defect)?;
            h.shape = g.shape.clone();
            h.ends = ends;
            h.accuracy.clone_from(&g.accuracy);
            if let Some(round) = round {
                t.edit_face(round, |f| {
                    for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
                        if u.edge == r.edge {
                            if flip {
                                u.sense = u.sense.reversed();
                            }
                            u.geom = placeholder.clone();
                        }
                    }
                })
                .ok_or_else(defect)?;
            }
            es.insert(one.edge, r.edge);
        } else if let [a, b] = mine.as_slice() {
            // The halves replace the hole's edge, round the face the other way: from the
            // run's end to the middle, then to its start.
            let mut halves = Vec::with_capacity(2);
            for b in [a, b] {
                let g = m.edge(b.edge).ok_or_else(defect)?.geometry();
                let mut g = g.clone();
                g.ends = map_ends(g.ends)?;
                let ends = g.ends;
                let x = t.add_edge(g).map_err(|_| defect())?;
                // Each half lies on the hole's edge: a piece of it (PF2315).
                t.derive(x, Origin::Edge(r.edge)).map_err(|_| defect())?;
                es.insert(b.edge, x);
                halves.push((x, ends));
            }
            halves.sort_by_key(|(_, ends)| !ends.contains(&r.end));
            // The middle, the halves' shared end, is new, on the hole's edge.
            let middle = halves.first().and_then(|(_, [p, q])| {
                [*p, *q].into_iter().find(|v| *v != r.end && *v != r.start)
            });
            if let Some(v) = middle {
                t.derive(v, Origin::Edge(r.edge)).map_err(|_| defect())?;
            }
            let uses: Vec<EdgeUse> = halves
                .iter()
                .enumerate()
                .map(|(k, (x, ends))| {
                    // The first leaves the run's end, the second arrives at its start.
                    let forward = if k == 0 {
                        ends[0] == r.end
                    } else {
                        ends[1] == r.start
                    };
                    let sense = if forward {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    EdgeUse::new(*x, sense, placeholder.clone())
                })
                .collect();
            if let Some(round) = round {
                let found = t
                    .edit_face(round, |f| {
                        for l in &mut f.loops {
                            if let Some(at) = l.uses.iter().position(|u| u.edge == r.edge) {
                                l.uses.splice(at..=at, uses.iter().cloned());
                                return true;
                            }
                        }
                        false
                    })
                    .ok_or_else(defect)?;
                if !found {
                    return Err(defect());
                }
            }
            t.remove_edge(r.edge).ok_or_else(defect)?;
        } else {
            return Err(defect());
        }
    }
    // The inner edges, new.
    for e in m.edges() {
        if let btree_map::Entry::Vacant(slot) = es.entry(e.id()) {
            let mut g = e.geometry().clone();
            g.ends = map_ends(g.ends)?;
            slot.insert(t.add_edge(g).map_err(|_| defect())?);
        }
    }
    // The neighbours' pcurves on the new curves.
    for f in touched {
        t.write_pcurves_projecting(f, &doc, doc.resolution().zone(), budget, stop)
            .map_err(|cause| pcurve_fail(stop, &edges, cause))?;
    }
    // The patch's faces, their pcurves exact.
    let mut fs: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    let mut faces = Vec::new();
    for f in m.faces() {
        let rec = f.record();
        let mut loops = Vec::with_capacity(rec.loops.len());
        for l in &rec.loops {
            let mut l = l.clone();
            for u in &mut l.uses {
                u.edge = *es.get(&u.edge).ok_or_else(defect)?;
            }
            loops.push(l);
        }
        let x = t
            .add_face(FaceRecord::new(rec.surface.clone(), s.face_sides, loops))
            .map_err(|_| defect())?;
        fs.insert(f.id(), x);
        faces.push(x);
    }
    let inner = s
        .inner
        .iter()
        .map(|j| {
            Some(Join {
                edge: *es.get(&j.edge)?,
                faces: [*fs.get(&j.faces[0])?, *fs.get(&j.faces[1])?],
                tangency: j.tangency,
            })
        })
        .collect::<Option<Vec<_>>>()
        .ok_or_else(defect)?;
    Ok((faces, inner))
}

/// Whether the loop's corners (each side's start, run in its sense) turn one way about their
/// Newell normal, each turn's sign proved in intervals: a convex polygon. A Coons patch
/// blends its corners bilinearly, and the bilinear map of a quadrilateral is one to one only
/// when it is convex; on a reflex corner it folds across the rim (81 §34c), so such a
/// four-sided loop takes the n-sided patch.
fn convex_corners(sides: &[(&Curve, Extent1d, Sense)]) -> bool {
    let corners: Vec<Point3> = sides
        .iter()
        .map(|(c, i, sense)| match sense {
            Sense::Forward => c.point(i.min()),
            Sense::Reversed => c.point(i.max()),
        })
        .collect();
    let n = corners.len();
    let at = |k: usize| corners.get(k % n).copied();
    let mut normal = Vec3::new(0.0, 0.0, 0.0);
    for k in 0..n {
        let (Some(a), Some(b)) = (at(k), at(k + 1)) else {
            return false;
        };
        normal += Vec3::from(a.to_array()).cross(Vec3::from(b.to_array()));
    }
    // Each turn's sign is proved in intervals (EC2b): a turn within rounding of straight is
    // not convex, and the four-sided loop takes the n-sided patch, which does not fold.
    let ivl = |p: Point3| [p.x, p.y, p.z].map(Ivl::from);
    let nn = [normal.x, normal.y, normal.z].map(Ivl::from);
    (0..n).all(|k| {
        let (Some(a), Some(b), Some(c)) = (at(k), at(k + 1), at(k + 2)) else {
            return false;
        };
        let (a, b, c) = (ivl(a), ivl(b), ivl(c));
        let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let e = [c[0] - b[0], c[1] - b[1], c[2] - b[2]];
        let x = [
            d[1] * e[2] - d[2] * e[1],
            d[2] * e[0] - d[0] * e[2],
            d[0] * e[1] - d[1] * e[0],
        ];
        (x[0] * nn[0] + x[1] * nn[1] + x[2] * nn[2]).is_positive()
    })
}

/// The plane the loop is certified within `zone` (mm) of, if there is one: a conic's in it,
/// otherwise its Newell plane through the middle of its points; its normal is the loop's
/// turning, so the loop runs counter-clockwise about it.
fn plane_of(sides: &[(&Curve, Extent1d, Sense)], zone: f64) -> Option<Frame> {
    // Points along the loop in the patch's order: each side at eight stations.
    const STATIONS: usize = 8;
    let mut pts: Vec<Point3> = Vec::with_capacity(sides.len() * STATIONS);
    for (c, i, s) in sides {
        for k in 0..STATIONS {
            #[allow(clippy::cast_precision_loss)]
            let f = k as f64 / STATIONS as f64;
            let f = match s {
                Sense::Forward => f,
                Sense::Reversed => 1.0 - f,
            };
            pts.push(c.point(i.min() + (i.max() - i.min()) * f));
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let n = pts.len().max(1) as f64;
    let mid = pts
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |a, p| a + p.to_vec() * (1.0 / n))
        .to_point();
    let mut newell = Vec3::new(0.0, 0.0, 0.0);
    for (k, p) in pts.iter().enumerate() {
        let q = pts.get((k + 1) % pts.len()).copied().unwrap_or(*p);
        newell += (*p - mid).cross(q - mid);
    }
    let conic = sides.iter().find_map(|(c, _, _)| match c {
        Curve::Circle(k) => Some(*k.frame()),
        Curve::Ellipse(k) => Some(*k.frame()),
        _ => None,
    });
    let frame = if let Some(f) = conic {
        let z: Vec3 = f.z().into();
        let z = if newell.dot(z) < 0.0 { z * -1.0 } else { z };
        Frame::new(f.origin(), z, f.x().into())?
    } else {
        let hint = pts
            .iter()
            .map(|p| *p - mid)
            .max_by(|a, b| a.length().total_cmp(&b.length()))?;
        Frame::new(mid, newell, hint)?
    };
    let o = frame.origin();
    let z: Vec3 = frame.z().into();
    for (c, i, _) in sides {
        if off_plane(c, *i, o, z)?.partial_cmp(&zone) == Some(core::cmp::Ordering::Greater) {
            return None;
        }
    }
    Some(frame)
}

/// The interval enclosure of a point.
fn point_ivl(p: Point3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z))
}

/// The interval enclosure of a vector.
fn vec_ivl(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// A certified upper bound (mm) of the distance from the plane through `o` with unit normal
/// `z` of every point of `curve` over `interval`; `None` for a kind not bounded here (a
/// parabola, a hyperbola, a NURBS curve whose interval leaves its domain or whose weights
/// are not all positive). The frame's normal is unit to a few roundings: each distance is
/// padded by `4 eps` times the point's distance from `o`.
fn off_plane(curve: &Curve, interval: Extent1d, o: Point3, z: Vec3) -> Option<f64> {
    let (oi, zi) = (point_ivl(o), vec_ivl(z));
    let pad = |p: Vec3<Ivl>| 4.0 * f64::EPSILON * (p - oi).norm().hi;
    let at = |p: Vec3<Ivl>| (p - oi).dot(zi).mag() + pad(p);
    let bound = match curve {
        Curve::Line(_) => {
            let [a, b] = [interval.min(), interval.max()].map(|t| {
                let p = curve.point_over(Ivl::new(t, t));
                Vec3::new(p.x, p.y, p.z)
            });
            at(a).max(at(b))
        }
        Curve::Circle(k) => {
            let f = k.frame();
            let c = point_ivl(f.origin());
            let r = Ivl::from(k.radius().mm());
            let (x, y) = (vec_ivl(f.x().into()), vec_ivl(f.y().into()));
            let (xn, yn) = (x.dot(zi) * r, y.dot(zi) * r);
            at(c) + (xn * xn + yn * yn).sqrt().hi + 4.0 * f64::EPSILON * r.hi
        }
        Curve::Ellipse(k) => {
            let f = k.frame();
            let c = point_ivl(f.origin());
            let (a, b) = (Ivl::from(k.semi_x().mm()), Ivl::from(k.semi_y().mm()));
            let (x, y) = (vec_ivl(f.x().into()), vec_ivl(f.y().into()));
            let (xn, yn) = (x.dot(zi) * a, y.dot(zi) * b);
            at(c) + (xn * xn + yn * yn).sqrt().hi + 4.0 * f64::EPSILON * a.hi.max(b.hi)
        }
        Curve::Nurbs(n) => {
            let d = n.domain();
            if interval.min() < d.min() || interval.max() > d.max() {
                return None;
            }
            if n.weights().is_some_and(|w| {
                w.iter()
                    .any(|&w| w.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater))
            }) {
                return None;
            }
            n.points()
                .iter()
                .map(|p| at(point_ivl(Point3::from_array(*p))))
                .fold(0.0, f64::max)
        }
        _ => return None,
    };
    bound.is_finite().then_some(bound)
}

/// The edges between two of the patch's faces, in id order, with their tangency.
fn inner_joins(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Join>, RepairError> {
    let mine: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut pairs: BTreeMap<EdgeId, [FaceId; 2]> = BTreeMap::new();
    for &f in faces {
        let Some(face) = body.face(f) else { continue };
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            let Some(e) = body.edge(u.edge) else { continue };
            if let Some(other) = e
                .fins()
                .map(|x| x.face)
                .find(|g| *g != f && mine.contains(g))
            {
                pairs.entry(u.edge).or_insert([f, other]);
            }
        }
    }
    let mut out = Vec::with_capacity(pairs.len());
    for (edge, faces) in pairs {
        if let Some(tangency) = tangency::across(body, edge, faces, budget, stop)? {
            out.push(Join {
                edge,
                faces,
                tangency,
            });
        }
    }
    Ok(out)
}

/// The edges between the patch's faces and others, in id order, with their tangency.
fn neighbour_joins(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Join>, RepairError> {
    let mine: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut pairs: BTreeMap<EdgeId, [FaceId; 2]> = BTreeMap::new();
    for &f in faces {
        let Some(face) = body.face(f) else { continue };
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            let Some(e) = body.edge(u.edge) else { continue };
            if let Some(other) = e.fins().map(|x| x.face).find(|g| !mine.contains(g)) {
                pairs.entry(u.edge).or_insert([f, other]);
            }
        }
    }
    let mut out = Vec::with_capacity(pairs.len());
    for (edge, faces) in pairs {
        if let Some(tangency) = tangency::across(body, edge, faces, budget, stop)? {
            out.push(Join {
                edge,
                faces,
                tangency,
            });
        }
    }
    Ok(out)
}
