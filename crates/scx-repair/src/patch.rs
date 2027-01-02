// Written for solidcorex. Apache-2.0.
//! Hole patches (research 75 §6.5, RP6): each loop of a body's open edges filled by a face
//! joined in place, over [`scx_make`]'s patches.
//!
//! **The holes.** A hole is a loop of open edges (one fin each, [`scx_stitch::open_edges`]),
//! run against the senses the faces round it use them in, so the patch uses each edge the
//! other way, as a closed body does. Open edges that meet three or more at a vertex, or
//! that do not run on, are [`PatchCause::NotALoop`]: which loop is meant is not guessed.
//! Holes are items in the order of their lowest edge, a flat face with holes in the order of the
//! lowest edge of any of its loops.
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
//! **A flat face with holes** ([`patch_holes`], solidcore #37306). A loop inside another in its
//! plane is a hole of the face that loop bounds, so the two (and any other loop straight inside)
//! are filled by one plane face, one [`Hole`] whose edges are the outline's and then the holes'.
//! A loop inside such a hole bounds a face of its own (the `holed` module). Such loops are read
//! together in the plane the face is made on; where they are not proved clear of each other and
//! nested one way there, the group fails as one item, [`PatchCause::Nesting`].
//!
//! **The height field and MK11's patch.** Any other loop is filled as follows: four sides by
//! [`scx_make::coons`] ([`Fill::Coons`]) when their corners are convex, each turned by the
//! sides' own tangents too, and each side is one piece (`takes_coons`), or one side does
//! something between the field's stations that they do not show (`stations_see`); any other loop that
//! stands as a height field over its plane by that field, the matched fill at G0
//! ([`Fill::Matched`], the pin's `fill::fill_loop`, which the pin's `patch_edges` takes for
//! every loop off a plane; row PF3248: the n-sided patch about its middles' mean folds over
//! a reflex corner); the rest, three to 64 sides, by [`scx_make::n_sided`] ([`Fill::NSided`],
//! where the pin's general fill takes them), decided from the loop before any fill. The
//! n-sided patch's refusals (one or two sides, a
//! parabola or a hyperbola) are [`PatchCause::Patch`]. Neighbours are not
//! extended, as in the pin. The patch is joined in place, not stitched: its corners are the
//! hole's vertices (each within the zone, the constructor's corner moves included); the
//! patch is bounded by the hole's own edges, as the pin's fill is (row PF6637): each keeps its
//! curve, its parameter and its id, cut where the sheet has a vertex inside it (an n-sided
//! patch's middle, the quarters of a loop of one edge), the cut's pieces on the same curve.
//! Nothing round the hole is written again. The patch's face is held to each edge by a pcurve
//! in the edge's parameter (the `rim` module), its distance from the edge certified and
//! recorded: past the fill's tolerance it refuses ([`PatchCause::OffFill`]), past the edge's
//! reach it raises the edge, `Measured`, in `report.raised`. A patch that runs the hole the
//! wrong way is turned over first ([`scx_brep::Draft::reverse_sheet`]).
//!
//! **Closed.** A body every hole of which closes is oriented as a solid by the stitch
//! ([`scx_stitch::stitch`] of the one sheet, which joins nothing). The hole edges, faces
//! and vertices keep their ids (a cut edge its first piece's); the patch's entities are new.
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
//! with the same placing, joining and closing. Without points, a patch
//! on the outline of a flat sheet takes the sheet's place on the same open edges
//! (`patch/flat_sheet.rs`). Other open loops are holes as above. Asked [`Continuity::G1`] on a
//! loop that stands as a height field over its plane ([`scx_make::stands_as_height_field`], row PF1792)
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
//! loop's plane (but a loop of fewer than three corners, a tube's or a cone's rim, or one
//! that stands as no height field takes the general fill at G1 and G2, row PF3321), least squares on position, tangent plane and normal curvature at stations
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
//! a G2 loop the general fill takes (a round rim, a crown or points, rows PF3321, PF1848, PF3322): its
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
//! edges and vertices, keep or cut the loop's edges as a hole's, and make the patch's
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

mod flat_sheet;
mod holed;
mod rim;
mod tangency;

use scx_algo::geom::ball::Ball;
use scx_brep::op::PlainCx;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, btree_map};

use scx_brep::op::{
    Cx, Done, Outcome, Rad, Raise, Report, Skipped, StepBudget, Warning, WarningKind, record_owed,
    sampled_warnings,
};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord, Given,
    LoopRecord, RegionId, ShellRecord, UseGeom, VertexId,
};
use scx_curve::{Chart, ChartKind, Curve, Curve2, OnChart};
use scx_forms::fill::linkage::surface_jet;
use scx_make::{
    ArcForm, CurvatureJump, FIRST_SIDE_STATIONS, G1_ANGLE, InnerJoin, IsoAchieved, IsoLayout,
    IsoSpec, MatchedAcross, MatchedSpec, MatchedStation, Neighbour, PatchError, PatchRefusal,
    PatchSide, RingBreak, RingEdge, Tangency, coons, dome_loop, fill_matched_held, iso_fill,
    n_sided, n_sided_tangent, ring_breaks, stands_as_height_field,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::line::distance_to_segment;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_stitch::{SignPending, StitchError, StitchUnsupported, Want, open_edges, stitch};
use scx_surface::certificate::SpanBound;
use scx_surface::{Aim, Bracket, GapError, Short, pcurve_edge_gap};
use scx_surface::{KeptSide, Plane, Surface};

use crate::error::{PatchCause, RepairCause, RepairDefect, RepairError};
use crate::heal::OnItemFailure;
use holed::Ring;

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

    fn warnings(&self) -> Cow<'_, [Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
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
    /// Its edges, the input body's, in loop order from the lowest; a flat face's holes' after
    /// its outline's, so the lowest of all may be a hole's.
    pub edges: Vec<EdgeId>,
    /// What filled it.
    pub fill: Fill,
    /// The result's faces of the patch.
    pub faces: Vec<FaceId>,
    /// The result's edges between the patch and its neighbours, in id order, with their
    /// tangency; empty for [`Fill::Plane`] and [`Fill::Support`].
    pub joins: Vec<Join>,
    /// The result's edges inside a patch of several faces, with the tangency proved: an n-sided
    /// patch's in the constructor's order, a [`Fill::Iso`]'s in id order. One read creased by more
    /// than [`scx_make::G1_ANGLE`] is a warning too
    /// ([`WarningKind::PatchCreased`]).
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
    /// The largest normal-curvature miss (1/mm) across the loop, read at the stations only. It
    /// leaves out the stretch beside each corner of the hole: [`scx_make::FADE_SHARE`], 15 per
    /// cent, of the run to the next corner. The fill leaves the curvature free there on
    /// purpose, since the faces that meet at the corner ask two. A corner is where the loop
    /// turns by more than a degree, so a run may be several edges.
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
    /// fill takes the loop instead ([`Fill::Iso`]: a round rim, walls square to the loop's
    /// plane, a crown, or points it holds), `jumps[2]` is read at its stations and reported in
    /// [`Hole::iso`] (sampled, `Owed::IsoOrderJump`).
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
    /// The dome over a flat sheet's own loop ([`crown_sheet`], [`scx_make::dome_loop`]); how
    /// near the loop it was read is [`Hole::matched`]'s `deviation`, its other figures not asked.
    Dome,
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
/// Items are the holes, in order of their lowest edge (a flat face with holes is one item, by the
/// lowest edge of any of its loops); `on_failure` says what a failing one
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
    let mut budget = cx.budget();
    let loops = holed::grouped(body, loops(body, &open)?, *cx.doc, &mut budget, cx.stop)?;
    let asked = Asked {
        continuity: Continuity::G0,
        points: &[],
        crown: 0.0,
        ring: false,
    };
    patch(
        body,
        &loops,
        Route::Fill(asked),
        Host::Holes,
        on_failure,
        budget,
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
/// Without points, the outline of a flat sheet bounds the sheet itself and no hole. The patch
/// takes the place of the sheet, all of its faces joined to that outline, on its plane and facing its
/// way, and keeps the outline's edges. It fills the whole outline: a hole in the sheet that was not
/// picked goes. The sheet is flat where every one of its faces is proved less than the resolution off one
/// plane. What else the body holds stays, and where some of it stands in the way of the patch, a sheet or
/// a solid in a hole that was open, it is [`PatchCause::Obstructed`]. A face that stood on the sheet
/// without being joined to it may go on standing there. It is refused where it also meets a hole, the rim
/// of the hole included, or has a vertex in common with the sheet that is not on the outline. A vertex
/// also on the picked outline stays on the patch and may still hold the old contact.
///
/// Through points, or crowned at G1 or G2, such a loop is still taken as a hole. So is one of several rims whose side is not proved, and the
/// patch can then cover the sheet a second time.
///
/// **A rim** (row PF2701, the pin's `patch_edges`, which fills any closed loop of a body's
/// edges): picks that are one loop of the body's edges but not all open (the rim of a
/// solid, or edges between two sheet faces) are not a hole of the body, so the body is not
/// closed in place: the result is the patch alone, a sheet whose edges are the loop's (kept
/// or cut as a hole's are) and whose faces are new, the body's faces and its other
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
/// is the face across its hole), [`PatchCause::Obstructed`] on the outline of a flat sheet, and the
/// placing's causes; otherwise as [`patch_holes`].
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
        ring: false,
    };
    let mut budget = cx.budget();
    // A plane goes on in the sheet's plane at any continuity; a crown at G1 or G2 asks for a dome.
    if matches!(host, Host::Holes)
        && points.is_empty()
        && (crown == 0.0 || continuity == Continuity::G0)
        && let [Ok(ring)] = loops.as_slice()
        && let Some(sheet) =
            flat_sheet::outlined(body, &ring.outline, *cx.doc, &mut budget, cx.stop)?
    {
        let loops = [Ok(Ring::alone(sheet.outline.clone()))];
        let (route, host) = (Route::FlatSheet(&sheet), Host::Flat(&sheet));
        return patch(body, &loops, route, host, OnItemFailure::Stop, budget, cx);
    }
    let route = Route::Fill(asked);
    patch(body, &loops, route, host, OnItemFailure::Stop, budget, cx)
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
        cx.budget(),
        cx,
    )
}

/// The one flat face of `sheet` raised to the dome over its loop ([`scx_make::dome_loop`]; the
/// pin's `crown_loop_sheet`, solidcore #34060, #37444). The sheet has to be flat: that is the
/// caller's to see to, only its one face and one loop are counted. The dome is fitted so that its
/// highest point comes to `crown` times the loop's size from the loop's plane, along the plane's
/// normal (its largest component positive; of those within a billionth of the largest, relative,
/// the first in the order x, y, z), and so that it keeps the loop's plane along the loop to
/// `contact` (to the third order at most); both are what the fit aims at, not bounds. Where no
/// dome is found the crowned height field is taken, which meets the loop in position only, unless
/// the loop has a corner that points inward: that one is refused
/// ([`InwardCorner`](scx_make::PatchUnsupported::InwardCorner)). The
/// face is new, on the sheet's own edges, and faces the way the flat one did. A crown of 0 gives
/// the sheet back as it is.
///
/// A side of the sheet collapsed to a point ([`EdgeShape::Collapsed`], the fourth side of a
/// network's face over three lines) is no side of the loop: the sides beside it meet in its
/// vertex, and the dome, whose face has no such side, leaves it out of the body. Its edge may
/// have several uses in the loop, either way.
///
/// # Errors
///
/// [`RepairError::Cause`] with [`RepairCause::Patch`]: [`PatchCause::Crown`] for a crown out of
/// range, [`PatchCause::NotOneLoop`] for a sheet of more than one face, with a hole or with an
/// edge its loop runs both ways (a seam; not a collapsed one),
/// [`PatchCause::Patch`] for a loop neither the dome nor the crowned height field stands on,
/// [`PatchCause::OffFill`] for one that misses an edge; the budget, the stop.
pub fn crown_sheet(
    sheet: &Brep,
    crown: f64,
    contact: Continuity,
    cx: &mut Cx<'_>,
) -> Result<Patched, RepairError> {
    let refuse = |c| RepairError::Cause(RepairCause::Patch(c));
    if sheet.resolution() != cx.doc.resolution() {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    // A range test also throws out NaN.
    if !(scx_make::MIN_CROWN..=scx_make::MAX_CROWN).contains(&crown) {
        return Err(refuse(PatchCause::Crown { crown }));
    }
    let mut faces = sheet.faces();
    let (Some(one), None) = (faces.next(), faces.next()) else {
        return Err(refuse(PatchCause::NotOneLoop { edges: Vec::new() }));
    };
    let [outline] = one.record().loops.as_slice() else {
        let edges = one.uses().map(|u| u.edge().id()).collect();
        return Err(refuse(PatchCause::NotOneLoop { edges }));
    };
    if crown == 0.0 {
        return Ok(Patched {
            done: Done::new(sheet.clone(), Changes::default(), Report::empty(0)),
            holes: Vec::new(),
        });
    }
    // The walks below over the loop's sides: one unit a side.
    let mut budget = cx.budget();
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    budget
        .charge(outline.uses.len() as u64)
        .map_err(|_| RepairError::Exhausted { item: 0, work: 0 })?;
    let mut runs = Vec::with_capacity(outline.uses.len());
    let mut collapsed = Vec::new();
    for u in &outline.uses {
        let e = sheet
            .edge(u.edge)
            .ok_or(RepairError::Defect(RepairDefect::Draft))?;
        if matches!(e.shape(), EdgeShape::Collapsed) {
            collapsed.push(u.edge);
            continue;
        }
        let [a, b] = e.ends();
        let (start, end) = match u.sense {
            Sense::Forward => (a, b),
            Sense::Reversed => (b, a),
        };
        runs.push(Run {
            edge: u.edge,
            sense: u.sense,
            start,
            end,
        });
    }
    // The point may be passed in several uses of its one edge, which goes once.
    collapsed.sort_unstable();
    collapsed.dedup();
    // A seam runs in from the rim and back out: the loop is not the sheet's outline alone.
    let mut edges: Vec<EdgeId> = runs.iter().map(|r| r.edge).collect();
    edges.sort_unstable();
    if edges.is_empty() || edges.windows(2).any(|w| w.first() == w.last()) {
        edges.dedup();
        return Err(refuse(PatchCause::NotOneLoop { edges }));
    }
    patch(
        sheet,
        &[Ok(Ring::alone(runs))],
        Route::Dome { crown, contact },
        Host::Sheet {
            face: one.id(),
            collapsed: &collapsed,
        },
        OnItemFailure::Stop,
        budget,
        cx,
    )
}

/// The loops of a body's holes, each a loop of runs or why it is not one.
type Loops = Vec<Result<Ring, PatchCause>>;

/// Where a patch goes: joined into the body at its hole, or alone on a rim (row PF2701).
#[derive(Clone, Copy)]
enum Host<'a> {
    /// The body's holes, closed in place.
    Holes,
    /// A loop not all open: the patch alone on its edges; `not_open` is its lowest edge
    /// that is not open.
    Rim { not_open: EdgeId },
    /// The one loop of the sheet's one face, which the patch replaces ([`crown_sheet`]).
    /// `collapsed` are the loop's edges collapsed to a point, each once: they go with the face,
    /// as the patch has none.
    Sheet {
        face: FaceId,
        collapsed: &'a [EdgeId],
    },
    /// The outline of a flat sheet, whose place the patch takes ([`patch_loop`]).
    Flat(&'a flat_sheet::Sheet),
}

/// `edges` as the one loop they must be: [`patch_loop`]'s and [`patch_on_face`]'s picks.
/// All open, it is a hole of the body; otherwise, when `rim` allows it, a rim
/// ([`Host::Rim`]), else [`PatchCause::NotOpen`].
fn one_loop(
    body: &Brep,
    edges: &[EdgeId],
    rim: bool,
) -> Result<(Loops, Host<'static>), RepairError> {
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
        return Ok((vec![Ok(Ring::alone(runs))], Host::Rim { not_open: edge }));
    }
    let loops = loops(body, &picked)?;
    if loops.len() != 1 {
        return Err(refuse(PatchCause::NotOneLoop { edges: picked }));
    }
    let loops = loops.into_iter().map(|l| l.map(Ring::alone)).collect();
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
    /// The plane of a flat sheet, inside its outline.
    FlatSheet(&'a flat_sheet::Sheet),
    Support(&'a On<'a>),
    /// A sheet's one face made a dome over its loop ([`crown_sheet`]).
    Dome {
        crown: f64,
        contact: Continuity,
    },
}

/// A patch asked of [`patch_loop`] (the pin's `PatchSpec`): its continuity, the points it
/// passes through and its crown (0 none; never asked at G0 here).
#[derive(Clone, Copy)]
struct Asked<'a> {
    continuity: Continuity,
    points: &'a [Point3],
    crown: f64,
    /// A plain G0 loop its height field missed, asked of the general fill's ring: only on a loop
    /// of fewer than three corners.
    ring: bool,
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
    loops: &[Result<Ring, PatchCause>],
    route: Route<'_>,
    host: Host<'_>,
    on_failure: OnItemFailure,
    mut budget: StepBudget,
    cx: &mut Cx<'_>,
) -> Result<Patched, RepairError> {
    let stop_at_first = matches!(on_failure, OnItemFailure::Stop);
    let mut failed: Vec<Skipped<PatchCause>> = Vec::new();
    let mut placed: Vec<(usize, Vec<EdgeId>, Placed)> = Vec::new();
    // A rim's patch is made alone: the draft holds the loop's edges only (row PF2701).
    let (mut dr, rim) = match host {
        Host::Holes => (body.edit(), None),
        Host::Sheet { face, collapsed } => {
            let mut d = body.edit();
            let old = d
                .remove_face(face)
                .ok_or(RepairError::Defect(RepairDefect::Draft))?;
            for &edge in collapsed {
                d.remove_edge(edge)
                    .ok_or(RepairError::Defect(RepairDefect::Draft))?;
            }
            (d, Some(old.sides))
        }
        Host::Flat(sheet) => (sheet.taken_off(body)?, Some(sheet.sides)),
        Host::Rim { .. } => {
            let runs = loops
                .first()
                .and_then(|l| l.as_ref().ok())
                .ok_or(RepairError::Defect(RepairDefect::Draft))?;
            let (d, shell) = rim_draft(body, &runs.outline)?;
            (d, Some([shell; 2]))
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
                    .map_or_else(|_| Vec::new(), |r| r.runs().map(|r| r.edge).collect());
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
        if matches!(p.fill, Fill::Matched | Fill::Dome) {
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
    if let Host::Flat(sheet) = host {
        let used = budget.used();
        for &fill in placed.iter().flat_map(|(_, _, p)| &p.faces) {
            sheet
                .clear(body, (&result, fill), *cx.doc, &mut budget, cx.stop)
                .map_err(|e| at_item(e, last, used))?;
        }
    }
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
        // What the patch promises of its own joins it says where one falls short.
        warnings.extend(inner.iter().filter_map(creased));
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
    /// What the patch's faces owe beyond its fill's own: on a plain G0 loop off a plane read
    /// for the height field (any but four convex sides [`takes_coons`] gives a Coons patch at
    /// once), [`Owed::HeightFieldRoute`] for the sampled route decision, whichever patch it
    /// led to, and [`Owed::PinRetry`] where the patch, Coons on four convex sides and n-sided
    /// on others, was made after the height field refused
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

/// A pcurve writer's failure on `edges`' hole: the stop's, the budget's, or the hole's.
fn pcurve_fail(stop: &Stop, edges: &[EdgeId], cause: scx_brep::PcurveWriteError) -> Fail {
    if stop.is_set() {
        Fail::Error(RepairError::Cancelled)
    } else if cause.kind() == ErrorKind::Exhausted {
        Fail::Error(RepairError::Exhausted { item: 0, work: 0 })
    } else {
        Fail::Item(PatchCause::Pcurve {
            edges: edges.to_vec(),
            cause,
        })
    }
}

/// The curves of `runs`, each with its interval and the patch's sense on it.
fn sides_of<'a>(body: &'a Brep, runs: &[Run]) -> Result<Vec<(&'a Curve, Extent1d, Sense)>, Fail> {
    let mut sides = Vec::with_capacity(runs.len());
    for r in runs {
        let EdgeShape::Curve { curve, interval } = body.edge(r.edge).ok_or_else(defect)?.shape()
        else {
            return Err(defect());
        };
        sides.push((curve, *interval, r.sense));
    }
    Ok(sides)
}

/// One hole filled in `t`: a cap on its support when `route` names one; else a plane face
/// when the loop is certified on a plane, otherwise MK11's patch joined in place. On failure
/// `t` is left part-edited, for the caller to drop. With `alone`, the loop is a rim's
/// (row PF2701) or a crowned sheet's: `t` holds its edges with no fins, and the patch's faces
/// bound the shells `alone`.
#[allow(clippy::too_many_arguments)]
fn place(
    body: &Brep,
    t: &mut Draft,
    ring: &Ring,
    route: Route<'_>,
    alone: Option<[scx_brep::ShellId; 2]>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Placed, Fail> {
    let runs = ring.outline.as_slice();
    let asked = match route {
        Route::Fill(asked) => asked,
        Route::FlatSheet(sheet) => return sheet.place(t, doc, budget, stop),
        Route::Support(on) => return place_on(body, t, runs, on, doc, budget, stop),
        Route::Dome { crown, contact } => {
            let sides = alone.ok_or_else(defect)?;
            return place_dome(body, t, runs, sides, crown, contact, doc, budget, stop);
        }
    };
    let Asked {
        continuity,
        points,
        crown,
        ..
    } = asked;
    let edges: Vec<EdgeId> = ring.runs().map(|r| r.edge).collect();
    let sides = sides_of(body, runs)?;
    stop.check()
        .map_err(|_| Fail::Error(RepairError::Cancelled))?;
    budget
        .charge(1)
        .map_err(|_| Fail::Error(RepairError::Exhausted { item: 0, work: 0 }))?;
    // The patch's faces take the sides of the face round the hole; a rim's patch stands
    // alone, the outside on both sides.
    let face_sides = if let Some(sides) = alone {
        sides
    } else {
        let first = runs.first().ok_or_else(defect)?;
        // As the draft has it: an earlier face with holes may have joined two shells.
        let round = t
            .edge(first.edge)
            .and_then(|e| e.fins().next())
            .ok_or_else(defect)?
            .face;
        t.face(round).ok_or_else(defect)?.record().sides
    };
    let zone = doc.resolution().zone();
    // G2, G1 on a loop standing as a height field over its plane (row PF1792), and any fill
    // through points (row PF1797) take the matched fill; G1 elsewhere the pin's general fill
    // where it lays the loop out (PF1910), else the tangent n-sided patch below. Decided
    // before any fill. Points on a loop the matched fill cannot take are the pin's general
    // fill where it lays the loop out (PF1799), else refused.
    // A crown (G1 or higher, `patch_loop`) takes the general fill wherever it lays the loop out.
    if continuity != Continuity::G0 || !points.is_empty() {
        if let Some(placed) = place_matched(body, t, runs, face_sides, asked, doc, budget, stop)? {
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
        // Loops grouped with this one are flat with it, so a face with holes is made here.
        holed::join_shells(t, &ring.holes, face_sides[0])?;
        let loops = core::iter::once(&ring.outline)
            .chain(&ring.holes)
            .map(|l| holed::uses(l))
            .collect();
        let face = t
            .add_face(FaceRecord::new(
                Surface::Plane(Plane::new(frame)),
                face_sides,
                loops,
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
        return match place_matched(body, t, runs, face_sides, asked, doc, budget, stop)? {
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
    // field over its plane is that field, the pin's `fill::fill_loop` (row PF3248), and so are
    // four convex sides a Coons patch does not suit ([`takes_coons`], row PF9354) and whose
    // course the field's stations show ([`stations_see`]). Below, only
    // where it does not (half a round post's side, whose Coons patch is the side itself), the
    // Coons patch on four convex sides and the n-sided patch on others, decided before any fill.
    // Owed::PinRetry, the pin's own retry (`kernel::fill::patch_loop`): a loop that passes the height-field
    // test but whose field misses the loop at every grid (MatchShort, a steep rim), or is
    // found no height field at a denser round (NotHeightField), takes the patch below, the
    // Coons patch or the stand-in for the pin's `general_fill` (`Err(SplineError::Unsupported(_)) if crown ==
    // 0.0`), owing Owed::PinRetry on its faces (RD88, removal PF3278). Nothing is drafted before the fill
    // refuses, so the patch starts from the same draft.
    // sampled: the route (height field, or the Coons or n-sided patch) is the height-field
    // test's answer at its stations (Owed::HeightFieldRoute), owed by whichever is made.
    let mut owed = Vec::new();
    let coons_at_once =
        four.is_some() && (takes_coons(&sides) || !stations_see(&sides, fill_tolerance(body)));
    if plain && !coons_at_once {
        stop.check()
            .map_err(|_| Fail::Error(RepairError::Cancelled))?;
        budget
            .charge(runs.len() as u64)
            .map_err(|_| Fail::Error(RepairError::Exhausted { item: 0, work: 0 }))?;
        let mut read = read_loop(body, runs, continuity, false)?.ok_or_else(defect)?;
        read.crease = creases(&read.sides);
        // A loop of fewer than three corners takes the pin's general fill, whose ring lays it out
        // (row PF12183): two arcs are too few for an n-sided patch, and at a vertex the loop runs
        // straight through neither that patch nor a Coons patch has a normal. At once where the
        // loop is creased out of its plane, which no smooth field holds: one that meets such a rim
        // within the tolerance waves by more than its rise, or folds over. What the ring refuses
        // is refused.
        let on_ring = Asked {
            ring: true,
            ..asked
        };
        let round = read.corners() < 3;
        if round
            && read.crease.iter().any(|c| *c)
            && let Some(placed) =
                place_read(body, t, &read, face_sides, on_ring, doc, budget, stop)?
        {
            return Ok(placed);
        }
        owed.push(Owed::HeightFieldRoute);
        match place_read(body, t, &read, face_sides, asked, doc, budget, stop) {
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
            // A field no grid of which holds the loop between its stations (OffFill) is refused:
            // the pin has no such refusal, so none of its retries follows one.
            Err(e) => return Err(e),
        }
        // perf: new work where the loop was refused before; the field's grids are walked first. The
        // loop is not read again: its sides, corners and tolerance are the field's.
        if round
            && let Some(mut placed) =
                place_read(body, t, &read, face_sides, on_ring, doc, budget, stop)?
        {
            owed.append(&mut placed.owed);
            placed.owed = owed;
            return Ok(placed);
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
    let joined = join_in(
        body,
        t,
        &Sheet {
            runs,
            brep: sheet,
            inner: &inner,
            pieces: None,
            off: Vec::new(),
            face_sides,
            within: zone.mm(),
        },
        doc,
        budget,
        stop,
    )?;
    Ok(Placed {
        fill,
        faces: joined.faces,
        inner: joined.inner,
        jumps,
        raised: joined.raised,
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
    /// The whole edge's interval: a side may be cut from a part of it.
    over: Extent1d,
    fin: Sense,
    /// G2: the face's normal curvature is asked too.
    bend: bool,
    /// On the isoparametric fill from G2: the face's height jet to this order too
    /// (`scx_make::MatchedAcross::jet`).
    jet: Option<usize>,
}

impl<'a> MatchSide<'a> {
    /// The side cut where the ring's `breaks` on it lie, in the run's order: each piece with
    /// the fraction of the run it starts at.
    ///
    /// The run's two ends stay the interval's own to the bit, and a break on one of the curve's
    /// knots is cut at that knot as the break carries it: a cut a rounding off it leaves the
    /// piece a span of that rounding, which no solve can take (row PF7479). No knot is looked
    /// for here, since on a chart far from zero the one next to a trim's end may be the trim's
    /// neighbour and not its end.
    fn cut(&self, breaks: &[RingBreak]) -> Option<Vec<(f64, MatchSide<'a>)>> {
        let (start, end) = match self.sense {
            Sense::Forward => (self.interval.min(), self.interval.max()),
            Sense::Reversed => (self.interval.max(), self.interval.min()),
        };
        let mut cuts = vec![(0.0, start)];
        cuts.extend(
            breaks
                .iter()
                .filter(|b| b.at > 0.0)
                .map(|b| (b.at, b.knot.unwrap_or_else(|| self.at(b.at)))),
        );
        cuts.sort_by(|p, q| p.0.total_cmp(&q.0));
        cuts.dedup();
        let ends = cuts.iter().skip(1).map(|c| c.1).chain([end]);
        cuts.iter()
            .zip(ends)
            .map(|(&(at, from), to)| Some((at, self.part(from, to)?)))
            .collect()
    }

    /// Adds to the ring's breaks `on` this side, edge `edge` of the loop, the joints of a rational
    /// spline's own pieces (its knots of full multiplicity, where a conic's spline has them): the
    /// fill then lays each piece on its breaks as it lays an edge's, and a conic's spline is
    /// filled as the conic is. Beside a break such a knot leaves a sliver of a span (row
    /// PF12183). A spline with no weights is fitted on even knots by the fill itself. `pay` is
    /// asked for the knots inside the side before they are read.
    fn add_joints(
        &self,
        edge: usize,
        on: &mut Vec<RingBreak>,
        pay: &mut dyn FnMut(usize) -> Result<(), PatchError>,
    ) -> Result<(), PatchError> {
        let Curve::Nurbs(c) = self.curve else {
            return Ok(());
        };
        if c.weights().is_none() {
            return Ok(());
        }
        let (a, b) = (self.interval.min(), self.interval.max());
        let knots = c.knots();
        let inside = knots
            .get(knots.partition_point(|k| *k <= a)..knots.partition_point(|k| *k < b))
            .unwrap_or_default();
        pay(inside.len())?;
        let taken: Vec<f64> = on.iter().filter_map(|x| x.knot).collect();
        on.extend(
            inside
                .chunk_by(|x, y| x == y)
                .filter(|same| same.len() >= c.degree())
                .filter_map(|same| same.first().copied())
                .filter(|x| !taken.contains(x))
                .map(|x| {
                    let f = (x - a) / (b - a);
                    RingBreak {
                        edge,
                        at: if self.sense == Sense::Forward {
                            f
                        } else {
                            1.0 - f
                        },
                        knot: Some(x),
                    }
                })
                .filter(|x| x.at > 0.0 && x.at < 1.0),
        );
        Ok(())
    }

    /// The part of the side from the curve's parameter `a` to `b`, run the same way.
    fn part(&self, a: f64, b: f64) -> Option<MatchSide<'a>> {
        Some(MatchSide {
            curve: self.curve,
            interval: Extent1d::new(a.min(b), a.max(b))?,
            sense: self.sense,
            across: self.across.as_ref().map(|f| FaceAcross {
                surface: f.surface,
                pcurve: f.pcurve,
                over: f.over,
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

    /// The station at `t` of side `k`: the point and what the face across asks (G1, G2), and,
    /// for the largest curvature beside the loop, the face's largest principal curvature there
    /// (0 where G2 is not asked).
    ///
    /// The face is read on its own side of the edge ([`KeptSide`]): where it ends at a knot of
    /// its surface, the piece past that is no part of it (issue #1479).
    fn station(
        &self,
        k: usize,
        t: f64,
        corner: bool,
    ) -> Result<(MatchedStation, f64), PatchRefusal> {
        let s = self.at(t);
        let point = self.curve.point(s);
        let mut station = MatchedStation {
            point,
            across: None,
            corner,
            clash: false,
        };
        let Some(face) = &self.across else {
            return Ok((station, 0.0));
        };
        let most = face.jet.unwrap_or(if face.bend { 2 } else { 1 });
        let (surface, uv) = (face.surface, face.pcurve.point(s));
        let own = KeptSide::at(surface, face.pcurve, face.over, face.fin, s, most)
            .map_err(|_| PatchRefusal::NoSide { curve: k })?;
        // The face's boundary runs the edge by its use's sense, counter-clockwise about the
        // face's front: away from the face is the boundary's right, `boundary x normal`.
        let along = self.curve.jet::<1>(s, self.side(s)).d[0] * face.fin.sign();
        let sides = own
            .sides_across(surface, uv, along)
            .map_err(|_| PatchRefusal::NoSide { curve: k })?;
        let read = || {
            let normal = surface.normal(uv, sides)?.as_vec();
            let leave = along.cross(normal).normalized()?.as_vec();
            let (bend, largest) = if face.bend {
                let b = surface.normal_curvature(uv, sides, leave)?;
                (Some(b.along), b.largest)
            } else {
                (None, 0.0)
            };
            // The face as a height over its tangent plane to the order asked (the pin's
            // `Beside::across`, `surface_jet` for a G2 to G4 edge of its general fill).
            let jet = match face.jet {
                Some(order) => Some(surface_jet(surface, uv, sides, normal, leave, order)?),
                None => None,
            };
            let across = MatchedAcross {
                leave,
                normal,
                bend,
                jet,
            };
            Some((across, largest))
        };
        let (across, largest) = read().ok_or(PatchRefusal::Neighbour(k))?;
        station.across = Some(across);
        Ok((station, largest))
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

/// How many times as steeply as the rim itself one smooth sheet would have to climb at a joint for
/// the loop to be creased there ([`creases`]). It picks a fill only.
const CREASE_CLIMB: f64 = 4.0;

/// The share of the rim's own rise out of its plane that a turn of the rim must lift it by, over
/// the rim's reach, to count however small it is ([`creases`]). It picks a fill only.
const CREASE_LIFT: f64 = 1.0 / 16.0;

/// The shortest side, as a share of the rim, with which a small turn counts ([`creases`]). Three
/// joints a 330th of a rim apart can leave the ring's equations singular, so a rim that has such a
/// side keeps the fill it is given at a small turn. It picks a fill only.
const CREASE_EDGE: f64 = 1.0 / 128.0;

/// How many roundings of the rim's points a turn must lift it by to be told from none: a tangent
/// is made from a few differences of points, each of them rounded.
const CREASE_ROUNDINGS: f64 = 64.0;

/// Whether the loop is creased out of its plane where each side starts: the tangents that meet
/// there part, and the plane they span, which one smooth sheet would have to touch, climbs from the loop's plane by more than 45
/// degrees and more than [`CREASE_CLIMB`] times as steeply as either tangent. Two arcs of a round
/// rim that run on in plan and turn up span an upright plane, however little they turn; two that
/// meet in a corner seen in plan do not, nor do a slot's level side and its end over a hollow top,
/// which lie in the top's own gentle slope. The loop's plane is square to the area vector of its
/// sides' starts and middles.
///
/// The tangents part where they do by more than a fill's normals may ([`PATCH_ANGLE_TOL_DEG`]). In
/// a loop creased at two joints, as two tilted halves are, they part however little they turn, if
/// the turn is what lifts the rim out of its plane ([`lift_of`]): a height field's waves over such
/// a rim are a few of its rises high at any turn. On a rim that rises for another reason, as round
/// a crossing tube, a small turn is as little to the sheet as it is to the rim.
fn creases(sides: &[MatchSide<'_>]) -> Vec<bool> {
    let rim: Vec<Point3> = sides
        .iter()
        .flat_map(|s| [0.0, 0.5].map(|t| s.curve.point(s.at(t))))
        .collect();
    let least = scx_num::fmath::sin(PATCH_ANGLE_TOL_DEG.to_radians());
    let up = corner_normal(&rim).normalized().map(UnitVec3::as_vec);
    let lifts = up.and_then(|up| lift_of(&rim, up));
    let before = sides.iter().cycle().skip(sides.len().saturating_sub(1));
    // The turn at each joint whose sheet climbs, nought at any other.
    let turns: Vec<f64> = sides
        .iter()
        .zip(before)
        .map(|(b, a)| {
            let (Some(up), Some(arrive), Some(leave)) = (up, a.tangent(1.0), b.tangent(0.0)) else {
                return 0.0;
            };
            // How far `d` leans out of a plane square to `n`, and in it.
            let split = |d: Vec3, n: Vec3| (d.dot(n).abs(), (d - n * d.dot(n)).length());
            let normal = arrive.cross(leave);
            let (along, across) = split(normal, up);
            // across / along is the sheet's climb, rise / run a tangent's.
            let climbs = across > along
                && [arrive, leave].iter().all(|d| {
                    let (rise, run) = split(*d, up);
                    across * run > CREASE_CLIMB * rise * along
                });
            if climbs { normal.length() } else { 0.0 }
        })
        .collect();
    let small =
        |turn: f64| turn > least || lifts.is_some_and(|(reach, least)| turn * reach > least);
    if turns.iter().filter(|t| small(**t)).count() == 2 {
        turns.into_iter().map(small).collect()
    } else {
        turns.into_iter().map(|t| t > least).collect()
    }
}

/// How far the rim's points `rim`, each side's start and middle in turn, lie from their middle, and
/// the least lift over that reach for which a small turn of the rim counts ([`creases`]), seen
/// along `up`: [`CREASE_LIFT`] of the rim's rise, and more than its points' rounding. `None` where
/// a side is shorter than [`CREASE_EDGE`] of the rim.
fn lift_of(rim: &[Point3], up: Vec3) -> Option<(f64, f64)> {
    let sum = rim.iter().fold(Vec3::ZERO, |sum, p| sum + p.to_vec());
    let middle = (sum * (1.0 / rim.len() as f64)).to_point();
    let (mut reach, mut low, mut high, mut far) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for p in rim {
        let z = (*p - middle).dot(up);
        (low, high) = (low.min(z), high.max(z));
        reach = reach.max(p.distance(middle));
        far = far.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
    }
    let ends = rim.iter().step_by(2).cycle().skip(1);
    let lengths = rim.chunks(2).zip(ends).map(|(side, end)| match side {
        [start, middle] => start.distance(*middle) + middle.distance(*end),
        _ => 0.0,
    });
    let (shortest, whole) = lengths.fold((f64::INFINITY, 0.0), |(short, all), x| {
        (x.min(short), all + x)
    });
    let rounding = CREASE_ROUNDINGS * f64::EPSILON * far;
    (shortest >= CREASE_EDGE * whole).then_some((reach, (CREASE_LIFT * (high - low)).max(rounding)))
}

/// What rounding may turn or lift a flat wall by, as a share of the loop's size.
const FLAT: f64 = 1e-9;

/// Whether the loop and the faces across it appear flat in one plane at the stations, eight a
/// side, to rounding ([`FLAT`]). It shows no planarity; it picks a route only, and what the fill
/// meets is measured on the fill. `pay` is asked before each side is read, and nothing past the
/// first normal that differs is read.
fn appears_flat(
    sides: usize,
    stations: &mut scx_make::MatchedStationsFn<'_>,
    pay: &mut dyn FnMut(usize) -> Result<(), PatchError>,
) -> Result<bool, PatchError> {
    let ts = [0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875];
    let mut first = None;
    let (mut size, mut height) = (0.0_f64, 0.0_f64);
    for k in 0..sides {
        pay(ts.len())?;
        for s in stations(k, &ts)? {
            let Some(across) = s.across else {
                return Ok(false);
            };
            let (from, up) = *first.get_or_insert((s.point, across.normal));
            let turned = across.normal.cross(up).length();
            if turned.is_nan() || turned > FLAT {
                return Ok(false);
            }
            size = size.max(s.point.distance(from));
            height = height.max((s.point - from).dot(up).abs());
        }
    }
    Ok(height <= FLAT * size)
}

/// Where the four sides of a ring fill start on the loop, for a loop of fewer than three
/// corners. One with more has no ring, and nothing of it is read. `pay` is asked once, for the
/// chords of every edge, before any is read.
fn ring_of(
    sides: &[MatchSide<'_>],
    corner: &[bool],
    pay: &mut dyn FnMut(usize) -> Result<(), PatchError>,
) -> Result<Option<[RingBreak; 4]>, PatchError> {
    if corner.iter().filter(|c| **c).count() >= 3 {
        return Ok(None);
    }
    pay(sides.len() * scx_make::RING_LENGTH_SAMPLES)?;
    let edges: Vec<RingEdge<'_>> = sides
        .iter()
        .map(|s| RingEdge {
            curve: s.curve,
            interval: s.interval,
            sense: s.sense,
        })
        .collect();
    Ok(ring_breaks(&edges, corner))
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
/// Only where the loop has three corners or more, or at G1 with no points or crown appears
/// flat in its walls' own plane (G1, G2; row PF3321), and stands as a height field over its
/// plane ([`scx_make::stands_as_height_field`], decided before the fill); where it does not, the pin's isoparametric fill ([`scx_make::iso_fill`], PF1799
/// through points, PF1910 at G1 without) on a loop it lays out (three or more corners, its
/// sides running corner to corner over one edge or several, or a loop of fewer than three
/// corners in four pieces), else `None`, for the caller's tangent n-sided patch or refusal.
/// On a height field this fill meets the pin's angle (its `a_five_sided_window_fills_g1`
/// holds under 0.1 degree).
#[allow(clippy::too_many_arguments)]
fn place_matched(
    body: &Brep,
    t: &mut Draft,
    runs: &[Run],
    face_sides: [scx_brep::ShellId; 2],
    asked: Asked<'_>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, Fail> {
    match read_loop(body, runs, asked.continuity, asked.crown != 0.0)? {
        Some(read) => place_read(body, t, &read, face_sides, asked, doc, budget, stop),
        None => Ok(None),
    }
}

/// A loop as [`place_matched`] reads it, once for every fill tried on it.
struct LoopRead<'a> {
    runs: &'a [Run],
    sides: Vec<MatchSide<'a>>,
    /// Whether the loop turns a corner where each side starts ([`corners`]).
    corner: Vec<bool>,
    /// Whether the loop is creased out of its plane there ([`creases`]), read for a plain G0 fill
    /// alone: no other is laid out by it.
    crease: Vec<bool>,
    /// The fill's distance tolerance ([`fill_tolerance`]).
    tol: f64,
}

impl LoopRead<'_> {
    /// How many corners the loop turns.
    fn corners(&self) -> usize {
        self.corner.iter().filter(|c| **c).count()
    }
}

/// The loop `runs` read for a fill of `continuity`; `None` where a side has no face across to
/// read and the caller has another fill.
fn read_loop<'a>(
    body: &'a Brep,
    runs: &'a [Run],
    continuity: Continuity,
    crown: bool,
) -> Result<Option<LoopRead<'a>>, Fail> {
    let g2 = continuity == Continuity::G2;
    // G3 and G4 hold derivatives the matched height field does not: only the general fill
    // takes them (row PF3029), as the pin's `patch_edges_report` sends them to `general_fill`.
    // perf: new work where G3 and G4 were refused before (PF3029), instructions per
    // patch_edges against the pin's patch_edges_report on the three-round corner: G3 12.64e9
    // against 5.78e9 (2.19x), G4 66.40e9 against 52.28e9 (1.27x); about 60% of G3 is the
    // joins' certified tangency, which the pin does not prove (research 88 PF3029).
    let past_g2 = continuity.order() > 2;
    // A crown beside a G1 or G2 side is the general fill's; at G0 the height field's.
    let crowned = crown && continuity != Continuity::G0;
    let edges: Vec<EdgeId> = runs.iter().map(|r| r.edge).collect();
    // G1 and G2 with no crown: as many sides as the matched fill reads, whichever fill is taken.
    let held = matches!(continuity, Continuity::G1 | Continuity::G2);
    if held && !crowned && runs.len() > scx_make::MAX_MATCHED_SIDES {
        return Err(Fail::Item(PatchCause::Patch {
            edges,
            cause: PatchError::Refused(PatchRefusal::Count { given: runs.len() }),
        }));
    }
    let mut sides = Vec::with_capacity(runs.len());
    // The fill's distance tolerance, the pin's `face_tolerance`: 1e-6 of the body's size, at
    // least 1e-5 mm (the pin's constants). The size is the pin's `placed_size`: the diameter
    // of the vertices' enclosing ball (PF2023), which a rigid motion leaves as it is. A body
    // with no vertices takes its box's diagonal, as the pin's does.
    let tol = fill_tolerance(body);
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
                over: *interval,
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
    let corner = corners(&sides)?;
    Ok(Some(LoopRead {
        runs,
        crease: vec![false; sides.len()],
        sides,
        corner,
        tol,
    }))
}

/// [`place_matched`] on the loop as read.
#[allow(clippy::too_many_arguments)]
fn place_read(
    body: &Brep,
    t: &mut Draft,
    read: &LoopRead<'_>,
    face_sides: [scx_brep::ShellId; 2],
    asked: Asked<'_>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, Fail> {
    let Asked {
        continuity,
        points,
        crown,
        ring: ring_asked,
    } = asked;
    let LoopRead {
        runs,
        sides,
        corner,
        crease,
        tol,
    } = read;
    let (runs, tol) = (*runs, *tol);
    let g2 = continuity == Continuity::G2;
    let past_g2 = continuity.order() > 2;
    // A crown beside a G1 or G2 side is the general fill's; at G0 the height field's.
    let crowned = crown != 0.0 && continuity != Continuity::G0;
    let held = matches!(continuity, Continuity::G1 | Continuity::G2);
    let edges: Vec<EdgeId> = runs.iter().map(|r| r.edge).collect();
    let zone = doc.resolution().zone();
    let n = sides.len();
    let no_station = |refusal: PatchRefusal| {
        Fail::Item(PatchCause::Patch {
            edges: edges.clone(),
            cause: PatchError::Refused(refusal),
        })
    };
    let mut stations = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
        let side = sides
            .get(k)
            .ok_or(PatchError::Refused(PatchRefusal::Neighbour(k)))?;
        ts.iter()
            .map(|&t| {
                let at_corner = t == 0.0 && corner.get(k).copied().unwrap_or(false);
                side.station(k, t, at_corner)
                    .map(|s| s.0)
                    .map_err(PatchError::Refused)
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
    let plain = continuity == Continuity::G0 && points.is_empty() && crown == 0.0 && !ring_asked;
    if plain && !stands_as_height_field(n, &mut stations).map_err(|e| failed(e, edges.clone()))? {
        return Ok(None);
    }
    let mut pay = |units: usize| {
        stop.check().map_err(|_| PatchError::Stopped)?;
        budget.charge(units as u64).map_err(PatchError::Exhausted)
    };
    // What the general fill takes whatever the loop is; the walls are not read for it.
    let decided = crowned || past_g2 || g0_points || ring_asked;
    // G1 and G2 on a loop of fewer than three corners (a tube's or a cone's rim): the ring,
    // whichever way its walls lean, as the pin's `patch_edges_report` (row PF3321). A height
    // field that leaves a steep wall along it overshoots: over a cone's rim of radius 10 whose
    // wall leans 1 in 10 it rose 50 mm and held 7,961 mm3, where the ring rises 5 and holds
    // 1,228. At G1 a rim that appears flat in its walls' plane (a disc missing from a plate) is
    // no cap: the height field over it is that plane, one face.
    // perf: up to eight stations a side at G1, paid (PF3321).
    let round = held && !decided && corner.iter().filter(|c| **c).count() < 3;
    let ring_at_once = round
        && (g2
            || !points.is_empty()
            || !appears_flat(n, &mut stations, &mut pay).map_err(|e| failed(e, edges.clone()))?);
    let general = !plain
        && (decided
            || ring_at_once
            || !if g2 {
                // perf: a round of stations read once more at G2, paid (PF3321)
                let mut paid = |k: usize, ts: &[f64]| {
                    pay(ts.len())?;
                    stations(k, ts)
                };
                stands_as_height_field(n, &mut paid)
            } else {
                stands_as_height_field(n, &mut stations)
            }
            .map_err(|e| failed(e, edges.clone()))?);
    'general: {
        if !general {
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
        // patch_edges against the pin's patch_edges_report: box top 1.25e8 against 0.72e8
        // (1.74x), cylinder end ring 1.64e9 against 1.42e9 (1.15x); hexagon, not measured
        // since the edges stay the body's own (PF6637), 4.72e8 against 2.05e8 (2.31x).
        // Fewer than three corners: the ring's four sides, stretches of the loop of about one
        // length (the pin's `ring_sides`, #27981). Each edge is cut where a side starts inside
        // it, on its own knots where they are near: a cut at a quarter of its parameter left a
        // sliver of a span beside a knot, and equations no solve could take (row PF7479).
        //
        // The rim's creases are breaks too, where there are no more of both than a ring's corners.
        let marked: Vec<bool> = corner.iter().zip(crease).map(|(a, b)| *a || *b).collect();
        let marks = if marked.iter().filter(|c| **c).count() < 3 {
            &marked
        } else {
            corner
        };
        let breaks = ring_of(sides, marks, &mut pay).map_err(|e| failed(e, edges.clone()))?;
        let mut pieces = Vec::with_capacity(n + 4);
        // The edge each piece is cut from, and the piece each of the ring's sides starts at.
        let mut per_edge = Vec::with_capacity(n);
        let mut ring = breaks.map(|_| [0usize; 4]);
        for (k, side) in sides.iter().enumerate() {
            let mut on: Vec<RingBreak> = breaks
                .iter()
                .flatten()
                .filter(|b| b.edge == k)
                .copied()
                .collect();
            if ring_asked && breaks.is_some() {
                side.add_joints(k, &mut on, &mut pay)
                    .map_err(|e| failed(e, edges.clone()))?;
            }
            let cut = side.cut(&on).ok_or_else(defect)?;
            per_edge.push(cut.len());
            for (at, mut piece) in cut {
                // From G2 the general fill reads each face's height jet to the order asked
                // (PF1848, PF3029).
                if let Some(face) = piece.across.as_mut() {
                    face.jet = (continuity.order() >= 2).then_some(continuity.order());
                }
                for (slot, _) in ring
                    .iter_mut()
                    .flatten()
                    .zip(breaks.iter().flatten())
                    .filter(|(_, b)| b.edge == k && b.at == at)
                {
                    *slot = pieces.len();
                }
                pieces.push(piece);
            }
        }
        pay(pieces.len()).map_err(|e| failed(e, edges.clone()))?;
        let piece_corner = corners(&pieces)?;
        let Some(layout) = IsoLayout::of(&piece_corner, ring) else {
            // A crown or points have no other fill: the general fill's refusal of the layout.
            // So has G2 on a loop no height field takes. A plain G1 loop with no layout here
            // (fewer than three corners, not four edges) is the caller's tangent n-sided patch,
            // chosen from the corners before any fill (the pin refuses such a loop:
            // `iso_fill`'s "fewer than three corners").
            if crowned || past_g2 || g2 {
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
                    .ok_or(PatchError::Refused(PatchRefusal::Neighbour(k)))?;
                ts.iter()
                    .map(|&t| {
                        let at_corner = t == 0.0 && piece_corner.get(k).copied().unwrap_or(false);
                        side.station(k, t, at_corner)
                            .map(|s| s.0)
                            .map_err(PatchError::Refused)
                    })
                    .collect()
            };
        let patch_sides: Vec<PatchSide> = pieces
            .iter()
            .map(|p| PatchSide::new(p.curve.clone(), p.interval))
            .collect();
        // Each piece's whole edge: a piece of an arc edge is cut from the edge's held form.
        let wholes: Vec<Extent1d> = sides
            .iter()
            .zip(&per_edge)
            .flat_map(|(s, count)| core::iter::repeat_n(s.interval, *count))
            .collect();
        let spec = IsoSpec {
            tol,
            angle_tol: PATCH_ANGLE_TOL_DEG.to_radians(),
            corner_turn: CORNER_TURN_DEG.to_radians(),
            points,
            crown,
            // Each side a whole edge: its held form, an arc's equal spans over the arc
            // (row PF2814). A piece of an edge (a loop of one or two edges): the edge's held
            // form cut to the piece, as the pin's `iso_edge` segments it (row PF4868).
            // perf: new work where two-arc rims refused (PF4868), instructions per call
            // against the pin's `patch_edges_with` through a point at G0: lens 1.17G (pin
            // 0.86G), snow 10.9G (pin 10.3G; main took 55.6G to refuse); a whole circle as
            // main (G1 4.10G against the pin's 1.19G, row PF4909).
            arcs: if pieces.len() == n {
                ArcForm::Held
            } else {
                ArcForm::Pieces(&wholes)
            },
            ring,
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
        let mut bounds = made.faces.sides.iter();
        let off = per_edge
            .iter()
            .map(|c| {
                let mine = bounds.by_ref().take(*c);
                mine.fold(0.0_f64, |m, b| match b {
                    SpanBound::Bounded(x) => m.max(x.mm()),
                    SpanBound::Unbounded => m,
                })
            })
            .collect();
        let by_run = (layout != IsoLayout::One).then(|| {
            let mut borders = made.faces.borders.iter();
            per_edge
                .iter()
                .map(|c| borders.by_ref().take(*c).flatten().copied().collect())
                .collect::<Vec<Vec<_>>>()
        });
        let joined = join_in(
            body,
            t,
            &Sheet {
                runs,
                brep: made.body,
                inner: &[],
                pieces: by_run,
                off,
                face_sides,
                within: tol.max(zone.mm()),
            },
            doc,
            budget,
            stop,
        )?;
        return Ok(Some(Placed {
            fill: Fill::Iso,
            faces: joined.faces,
            inner: joined.inner,
            jumps: Vec::new(),
            raised: joined.raised,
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
                .station(k, f64::from(i) / 16.0, false)
                .map_err(&no_station)?;
            largest = largest.max(l);
        }
    }
    if g2 && !(largest > 0.0 && largest.is_finite()) {
        // Every face beside the loop is flat: nothing sets a curvature scale (the pin's
        // tolerance is a share of a round's).
        return Err(Fail::Item(PatchCause::Patch {
            edges,
            cause: PatchError::Refused(PatchRefusal::MatchSpec),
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
    // A grid is taken where each edge's certified gap on it is within the tolerance: its
    // stations alone miss what the field does between them (a slot across a hollow top met
    // 1.09e-5 at each and stood 1.12e-5 off between two), and the next grid holds it.
    // perf: a fill is certified once per grid that meets its stations, one in most loops.
    let field_of = |fill: &scx_make::MatchedFill| Field {
        surface: fill.surface.clone(),
        origin: fill.origin,
        along: fill.axes[0],
        normal: fill.normal,
        counter_clockwise: fill.counter_clockwise,
    };
    let mut on: Option<Result<OnRuns, Fail>> = None;
    let mut held = |fill: &scx_make::MatchedFill, budget: &mut Budget, stop: &Stop| {
        let got = gaps_on(body, runs, field_of(fill), tol, doc, budget, stop);
        let off = matches!(got, Err(Fail::Item(PatchCause::OffFill { .. })));
        on = Some(got);
        Ok(!off)
    };
    let fill = fill_matched_held(n, &mut stations, &spec, &mut held, budget, stop);
    let (fill, on) = match (fill, on) {
        (Ok(fill), Some(Ok(on))) => (fill, on),
        // Its own failure, or the last grid's gap where every grid past it fell short too.
        (Ok(_) | Err(PatchError::Unsupported(_)), Some(Err(e))) => return Err(e),
        (Err(e), _) => return Err(failed(e, edges)),
        (Ok(_), None) => return Err(defect()),
    };
    let (face, raised) = held_to_runs(t, runs, on, face_sides, doc, budget, stop)?;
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

/// Whether the bracket `reached` by a gap search that ended early for `why` may stand for the
/// gap: ended by precision, any finite one; by the budget, one that tells which side of `limit`
/// the gap is on.
fn serves(reached: &Bracket, why: Short, limit: f64) -> bool {
    let (low, high) = (reached.lower(), reached.upper());
    high.is_finite()
        && match why {
            Short::Precision => true,
            Short::Exhausted(_) => at_most(high, limit) || !at_most(low, limit),
            _ => false,
        }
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
    let mut raised = Vec::new();
    for p in projected {
        let need = p.gap.upper();
        if !at_most(need, on.within.mm()) {
            if budget.used() > budget.limit() && at_most(p.gap.lower(), on.within.mm()) {
                // The work ran out with the gap on either side of the allowance.
                return Err(Fail::Error(RepairError::Exhausted { item: 0, work: 0 }));
            }
            return Err(off(p.edge, need));
        }
        raise_to(t, Entity::Edge(p.edge), need, doc.resolution(), &mut raised)?;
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

/// A sheet's face as the dome over its loop `runs` (the pin's `crown_loop_sheet`, #37444). Where
/// no dome is found (`None` of the pin's `dome_loop(..).ok()`), the pin fills the loop by its
/// height field's bump: its own retry, taken here owing [`Owed::PinRetry`]. A loop with a corner
/// that points inward is refused instead, as there.
#[allow(clippy::too_many_arguments)]
fn place_dome(
    body: &Brep,
    t: &mut Draft,
    runs: &[Run],
    face_sides: [scx_brep::ShellId; 2],
    crown: f64,
    contact: Continuity,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Placed, Fail> {
    let sides = sides_of(body, runs)?;
    let point = |k: usize, f: f64| {
        let (curve, over, sense) = sides.get(k)?;
        let f = match sense {
            Sense::Forward => f,
            Sense::Reversed => 1.0 - f,
        };
        Some(curve.point(over.min() + (over.max() - over.min()) * f))
    };
    let tol = fill_tolerance(body);
    let made = match dome_loop(
        runs.len(),
        &point,
        tol,
        crown,
        contact.order(),
        budget,
        stop,
    ) {
        Ok(made) => made,
        Err(PatchError::Exhausted(_)) => {
            return Err(Fail::Error(RepairError::Exhausted { item: 0, work: 0 }));
        }
        Err(PatchError::Stopped) => return Err(Fail::Error(RepairError::Cancelled)),
        // The bump moves only control points whose cells keep clear of the loop, so it rises from a
        // staircase of cells, which cuts the middle of a loop with an inward corner up.
        Err(cause @ PatchError::Unsupported(scx_make::PatchUnsupported::InwardCorner { .. })) => {
            let edges = runs.iter().map(|r| r.edge).collect();
            return Err(Fail::Item(PatchCause::Patch { edges, cause }));
        }
        Err(cause) => {
            // Owed::PinRetry: the pin's own (`fill_chain`: `dome_loop(..).ok()`, then
            // `fill::fill_loop` crowned).
            let asked = Asked {
                continuity: Continuity::G0,
                points: &[],
                crown,
                ring: false,
            };
            let bump = place_matched(body, t, runs, face_sides, asked, doc, budget, stop)?;
            let edges = runs.iter().map(|r| r.edge).collect();
            let mut placed = bump.ok_or(Fail::Item(PatchCause::Patch { edges, cause }))?;
            placed.owed.insert(0, Owed::PinRetry);
            return Ok(placed);
        }
    };
    let matched = Matched {
        angle: 0.0,
        angle_tol: f64::INFINITY,
        curvature: 0.0,
        curvature_tol: f64::INFINITY,
        curvature_all: 0.0,
        deviation: made.deviation,
        points: 0.0,
        tol,
        spans: made.spans,
        stations: made.stations,
    };
    let field = Field {
        surface: made.surface,
        origin: made.origin,
        along: made.axes[0],
        normal: made.normal,
        counter_clockwise: made.counter_clockwise,
    };
    let on = gaps_on(body, runs, field, tol, doc, budget, stop)?;
    let (face, raised) = held_to_runs(t, runs, on, face_sides, doc, budget, stop)?;
    Ok(Placed {
        fill: Fill::Dome,
        faces: vec![face],
        inner: Vec::new(),
        jumps: Vec::new(),
        raised,
        matched: Some(matched),
        iso: None,
        owed: Vec::new(),
    })
}

/// The pin's `face_tolerance`: 1e-6 of the body's size, at least 1e-5 mm (see
/// [`place_matched`]).
fn fill_tolerance(body: &Brep) -> f64 {
    let vertices: Vec<_> = body.vertices().map(scx_brep::Vertex::point).collect();
    let size = match Ball::enclosing(&vertices) {
        Some(ball) => ball.diameter(),
        None => body.bounding_box().map_or(0.0, |b| b.size().length()),
    };
    (size * 1e-6).max(1e-5)
}

/// A height field over a loop's plane, its parameters the plane's coordinates.
struct Field {
    surface: NurbsSurface<3>,
    origin: Point3,
    /// The way `u` runs in the plane.
    along: Vec3,
    normal: Vec3,
    /// Whether the loop runs counter-clockwise about the normal.
    counter_clockwise: bool,
}

/// A field's surface as the face of a loop has it, and each run's use of it ([`gaps_on`]).
struct OnRuns {
    surface: Surface,
    given: Vec<Given>,
    /// Each run's certified gap on the surface.
    gaps: Vec<f64>,
}

/// `field` against the edges of `runs`: each edge's pcurve is its projection onto the field's
/// plane, its gap on the field certified. A gap past `tol` is [`PatchCause::OffFill`].
fn gaps_on(
    body: &Brep,
    runs: &[Run],
    field: Field,
    tol: f64,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OnRuns, Fail> {
    let edges: Vec<EdgeId> = runs.iter().map(|r| r.edge).collect();
    let zone = doc.resolution().zone();
    // The loop runs counter-clockwise about the face's front where it runs so about the
    // plane's normal; otherwise the surface is turned over.
    let surface = Surface::Nurbs(std::sync::Arc::new(field.surface));
    let surface = if field.counter_clockwise {
        surface
    } else {
        surface.reversed(ParamAxis::U).0
    };
    // The fill's parameters are its plane's coordinates (`u` negated where the surface was
    // turned over), so each edge's pcurve is its curve's projection onto that plane, exact
    // at the curve's own parameter: the pin's pcurves. Its gap on the fill is certified and
    // recorded on the use; a gap past the fill's tolerance refuses, and one past the edge's
    // reach is a declared raise, as a cap's rim is.
    let (sx, sz) = if field.counter_clockwise {
        (1.0, 1.0)
    } else {
        (-1.0, -1.0)
    };
    let chart = Frame::from_axes(field.origin, field.along * sx, field.normal * sz)
        .ok()
        .and_then(|f| Chart::new(f, Sense::Forward, ChartKind::Plane).ok())
        .ok_or_else(defect)?;
    let mut given = Vec::with_capacity(runs.len());
    let mut gaps = Vec::with_capacity(runs.len());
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
            // A search the budget or precision ended still leaves a certified bracket, but one
            // the budget left on either side of the tolerance is no miss of the fill's.
            Err(GapError::Undecided { reached, why }) if serves(&reached, why, tol) => reached,
            Err(_) if stop.is_set() => return Err(Fail::Error(RepairError::Cancelled)),
            // Out of work before the gap was known: that, not a fault of the fill.
            Err(GapError::Undecided {
                why: Short::Exhausted(_),
                ..
            }) => {
                return Err(Fail::Error(RepairError::Exhausted { item: 0, work: 0 }));
            }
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
        given.push(Given {
            edge: r.edge,
            sense: r.sense,
            pcurve,
            interval: *interval,
            bound: certified_gap(need),
        });
        gaps.push(need);
    }
    Ok(OnRuns {
        surface,
        given,
        gaps,
    })
}

/// The surface of `on` as a face of `t` on the edges of `runs`, each edge raised to its gap
/// where that is past the edge's reach. Returns the face and the raises.
fn held_to_runs(
    t: &mut Draft,
    runs: &[Run],
    on: OnRuns,
    face_sides: [scx_brep::ShellId; 2],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceId, Vec<Raise>), Fail> {
    let edges: Vec<EdgeId> = runs.iter().map(|r| r.edge).collect();
    let OnRuns {
        surface,
        given,
        gaps,
    } = on;
    let mut raised = Vec::new();
    for (r, need) in runs.iter().zip(gaps) {
        raise_to(t, Entity::Edge(r.edge), need, doc.resolution(), &mut raised)?;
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
    Ok((face, raised))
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
    /// For each run, how far (millimetres) the maker proved its sides to stand off the edge at
    /// the edge's own parameter run evenly along them; none where it states nothing.
    off: Vec<f64>,
    face_sides: [scx_brep::ShellId; 2],
    /// How far (millimetres) the sheet may stand off the hole's edges: the fill's tolerance,
    /// at least the zone.
    within: f64,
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

/// The record of a pcurve's certified distance `mm` from its edge.
fn certified_gap(mm: f64) -> Option<std::sync::Arc<Recorded>> {
    let bound = Length::from_mm(mm);
    let cert = Cert {
        claim: Claim::PcurveOnSurface,
        bound,
        method: Method::Interval,
        reads: Reads::NONE,
    };
    Accuracy::new(bound).map(|acc| {
        std::sync::Arc::new(Recorded {
            acc,
            basis: Basis::Certified(cert),
        })
    })
}

/// Raises the draft's `entity` (an edge or a vertex) to `need`, `Measured`, where that is past
/// its reach: its recorded accuracy, at least the zone (finish's rule).
fn raise_to(
    t: &mut Draft,
    entity: Entity,
    need: f64,
    res: Resolution,
    raised: &mut Vec<Raise>,
) -> Result<(), Fail> {
    let slot = match entity {
        Entity::Edge(e) => &mut t.edge_mut(e).ok_or_else(defect)?.accuracy,
        Entity::Vertex(v) => &mut t.vertex_mut(v).ok_or_else(defect)?.accuracy,
        _ => return Err(defect()),
    };
    let zone = res.zone();
    let before = slot
        .as_ref()
        .map(|x| x.acc)
        .filter(|a| a.length().mm() > zone.mm())
        .or_else(|| Accuracy::new(zone))
        .ok_or_else(defect)?;
    if need <= before.length().mm() {
        return Ok(());
    }
    let rec = Recorded::measured(Length::from_mm(need))
        .map(std::sync::Arc::new)
        .ok_or_else(defect)?;
    raised.push(Raise {
        entity,
        before,
        after: rec.acc,
    });
    scx_brep::op::rewrite(slot, Some(rec));
    Ok(())
}

/// A sheet joined into the draft ([`join_in`]), in the draft's ids.
struct Joined {
    faces: Vec<FaceId>,
    /// The sheet's inner joins.
    inner: Vec<Join>,
    /// The hole's edges and cuts raised to their distances from the sheet.
    raised: Vec<Raise>,
}

/// MK11's sheet joined into `t` at the hole (module docs).
fn join_in(
    body: &Brep,
    t: &mut Draft,
    s: &Sheet<'_>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Joined, Fail> {
    let res = doc.resolution();
    let edges: Vec<EdgeId> = s.runs.iter().map(|r| r.edge).collect();
    // The pin's `refuse_flat_corners`: a patch with no normal at a corner fails the check, and
    // the closing stitch with it.
    if let Some(at) = s
        .brep
        .faces()
        .find_map(|f| scx_surface::flat_corners(f.surface()).first().copied())
    {
        return Err(Fail::Item(PatchCause::FlatCorner { edges, at }));
    }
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
        // (it has nothing to say here: the sheet is open along the hole)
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
    // The sheet's vertices: the corners the hole's.
    let mut vs = corner;
    let mut raised: Vec<Raise> = Vec::new();
    // Each border edge's use on the patch's face: the hole's own edge, or its piece.
    let mut on_hole: BTreeMap<EdgeId, EdgeUse> = BTreeMap::new();
    for (i, r) in s.runs.iter().enumerate() {
        let mut mine: Vec<EdgeId> = border
            .iter()
            .filter(|b| b.run == i)
            .map(|b| b.edge)
            .collect();
        let ends = |e: EdgeId| m.edge(e).map(scx_brep::Edge::ends).ok_or_else(defect);
        // An n-sided patch's halves come in the sheet's order: the run's way, the one at the
        // run's start first.
        if s.pieces.is_none()
            && let [a, b] = mine.as_slice()
            && !ends(*a)?.iter().any(|v| vs.get(v) == Some(&r.start))
        {
            mine = vec![*b, *a];
        }
        let edge = body.edge(r.edge).ok_or_else(defect)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Err(defect());
        };
        // The sheet's vertices between the pieces, and where the edge passes them.
        let mut cuts = Vec::with_capacity(mine.len());
        for w in mine.windows(2) {
            let [a, b] = w else { return Err(defect()) };
            let (a, b) = (ends(*a)?, ends(*b)?);
            let v = a.into_iter().find(|v| b.contains(v)).ok_or_else(defect)?;
            let p = m.vertex(v).ok_or_else(defect)?.point();
            let foot = curve
                .invert_within(p, Some(interval), budget, stop)
                .map(|i| curve.foot_within(interval, p, i))
                .map_err(|e| match e {
                    scx_curve::CurveError::Stopped => Fail::Error(RepairError::Cancelled),
                    scx_curve::CurveError::Exhausted(_) => {
                        Fail::Error(RepairError::Exhausted { item: 0, work: 0 })
                    }
                    _ => defect(),
                })?;
            cuts.push((v, foot));
        }
        // The hole's edge is cut there, its curve and the pcurves round the hole as they are:
        // it keeps its first piece, the others are new (PF2315).
        if r.sense == Sense::Reversed {
            cuts.reverse();
            mine.reverse();
        }
        let mut at = r.edge;
        let mut pieces = vec![at];
        for (v, foot) in cuts {
            let (cut, next) = t.split_edge(at, foot.at).map_err(|_| defect())?;
            vs.insert(v, cut);
            // The sheet's inner edges end where the sheet has the vertex.
            raise_to(t, Entity::Vertex(cut), foot.distance, res, &mut raised)?;
            pieces.push(next);
            at = next;
        }
        for (one, x) in mine.into_iter().zip(pieces) {
            let e = m.edge(one).ok_or_else(defect)?;
            let u = e.uses().next().ok_or_else(defect)?;
            let (EdgeShape::Curve { curve: c, interval }, UseGeom::Pcurve { curve: pc, .. }) =
                (e.shape(), u.geom())
            else {
                return Err(defect());
            };
            // The use runs as the hole does, so its ends are the piece's in the run's sense.
            let mut uv = [interval.min(), interval.max()].map(|x| pc.point(x));
            if u.sense() != r.sense {
                uv.reverse();
            }
            let Some(EdgeShape::Curve {
                curve,
                interval: on,
            }) = t.edge(x).and_then(|g| g.shape().cloned())
            else {
                return Err(defect());
            };
            let side = rim::SheetSide {
                surface: u.face().surface(),
                curve: c,
                interval: *interval,
                pcurve: pc,
                off: s.off.get(i).copied().unwrap_or(0.0),
            };
            let (pcurve, gap) =
                rim::pcurve_on((r.edge, &curve, on), &side, uv, s.within, res, budget, stop)
                    .map_err(|off| match off {
                        rim::Off::Stopped => Fail::Error(RepairError::Cancelled),
                        rim::Off::Exhausted => {
                            Fail::Error(RepairError::Exhausted { item: 0, work: 0 })
                        }
                        rim::Off::Pcurve(cause) => pcurve_fail(stop, &edges, cause),
                    })?;
            if !at_most(gap, s.within) {
                return Err(Fail::Item(PatchCause::OffFill {
                    edges,
                    edge: r.edge,
                    gap,
                    within: s.within,
                }));
            }
            raise_to(t, Entity::Edge(x), gap, res, &mut raised)?;
            let mut own = EdgeUse::new(
                x,
                r.sense,
                UseGeom::Pcurve {
                    curve: pcurve,
                    interval: on,
                },
            );
            own.bound = certified_gap(gap);
            on_hole.insert(one, own);
        }
    }
    // The others new.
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
    // The inner edges, new.
    for e in m.edges().filter(|e| !on_hole.contains_key(&e.id())) {
        let mut g = e.geometry().clone();
        g.ends = map_ends(g.ends)?;
        es.insert(e.id(), t.add_edge(g).map_err(|_| defect())?);
    }
    // The patch's faces: exact on their inner edges, on the hole's as proved above.
    let mut fs: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    let mut faces = Vec::new();
    for f in m.faces() {
        let rec = f.record();
        let mut loops = Vec::with_capacity(rec.loops.len());
        for l in &rec.loops {
            let mut l = l.clone();
            for u in &mut l.uses {
                if let Some(own) = on_hole.get(&u.edge) {
                    *u = own.clone();
                } else {
                    u.edge = *es.get(&u.edge).ok_or_else(defect)?;
                }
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
    Ok(Joined {
        faces,
        inner,
        raised,
    })
}

/// Whether a Coons patch suits the loop of four sides whose corners are convex
/// ([`convex_corners`]): it takes its shape from the sides' own derivatives, where the height
/// field reads their points alone. Where it does not, a loop that stands as a height field is
/// that field; one that does not, or whose stations every grid of the field misses, is a Coons
/// patch still.
///
/// - At a corner its two partials are the two sides' tangents. Where a side runs on into the
///   next (a slot's half circle into its straight side) they lie on one line, and the patch
///   has no normal there; where the loop turns back the other way (an end wider than the
///   slot) it folds across its rim. The points round such a corner still bound one height
///   field, so the loop needs no corner to be filled. Every corner must turn the loop's way,
///   seen on its plane, by more than [`CORNER_TURN_DEG`] and less than half a turn
///   ([`Turn::Convex`]). A cusp, where the loop turns straight back, stays a Coons corner,
///   refused by name ([`PatchCause::FlatCorner`]).
/// - Its net holds the knots of both sides of a pair. Two traced intersection curves facing
///   each other (the rims a slot's two ends cut in a hollow top) carry the same divisions a
///   rounding apart, so the net had spans `7e-16` wide, a crease to the check at each. The
///   field has no knot of theirs. Every side must be one piece ([`one_piece`]).
///
/// Elsewhere the loop is the pin's height field, as the pin fills every loop off a plane.
///
/// Both tests are choices of a fill, not of its shape: the two fills differ inside one rim, so
/// a loop resized until a corner passes a degree, or a side given a knot that leaves its curve
/// as it was, can change its fill and with it the patch's inside.
fn takes_coons(sides: &[(&Curve, Extent1d, Sense)]) -> bool {
    let run = |&(c, i, sense): &(&Curve, Extent1d, Sense), end: bool| {
        let (s, from) = if end == (sense == Sense::Forward) {
            (i.max(), Approach::Below)
        } else {
            (i.min(), Approach::Above)
        };
        (c.point(s), c.jet::<1>(s, from).d[0] * sense.sign())
    };
    let n = sides.len();
    let corners: Vec<Point3> = sides.iter().map(|s| run(s, false).0).collect();
    let Some(normal) = corner_normal(&corners).normalized().map(UnitVec3::as_vec) else {
        return false;
    };
    let turns = (0..n).all(|k| {
        let (Some(a), Some(b)) = (sides.get((k + n - 1) % n), sides.get(k)) else {
            return false;
        };
        let on = |d: Vec3| (d - normal * d.dot(normal)).normalized();
        let (Some(arrive), Some(leave)) = (on(run(a, true).1), on(run(b, false).1)) else {
            return false;
        };
        matches!(
            Turn::of(arrive.as_vec(), leave.as_vec(), normal),
            Turn::Convex | Turn::Cusp
        )
    });
    turns && sides.iter().all(|(c, i, _)| one_piece(c, *i))
}

/// The Newell normal of the polygon `corners`, not of unit length: the sum of the cross
/// products of its corners, each read from the first. Read from the origin, the products of a
/// loop far from it round the normal away (a 10 mm loop at `2^29` had its turned by 11
/// degrees), and the loop's reading would change where the body is moved.
fn corner_normal(corners: &[Point3]) -> Vec3 {
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let Some(&first) = corners.first() else {
        return zero;
    };
    let next = corners.iter().cycle().skip(1);
    corners
        .iter()
        .zip(next)
        .fold(zero, |sum, (&a, &b)| sum + (a - first).cross(b - first))
}

/// How a loop turns at a corner, seen on its plane ([`Turn::of`]).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Turn {
    /// The loop's way, by more than [`CORNER_TURN_DEG`] and less than half a turn.
    Convex,
    /// By at most [`CORNER_TURN_DEG`] either way: the sides run on into each other.
    On,
    /// The other way, by more than [`CORNER_TURN_DEG`] and less than half a turn.
    Reflex,
    /// Straight back, by half a turn to the rounding of the two tangents.
    Cusp,
}

impl Turn {
    /// The turn from the unit tangent `arrive` to the unit tangent `leave`, both on the plane
    /// of the unit `normal`, about which the loop runs counter-clockwise.
    fn of(arrive: Vec3, leave: Vec3, normal: Vec3) -> Self {
        // The sine of a turn within the rounding of two unit vectors, their cross product and
        // the normal: a turn this close to half a turn has no side to read.
        const ROUNDING: f64 = 64.0 * f64::EPSILON;
        let sine = arrive.cross(leave).dot(normal);
        let back = arrive.dot(leave) < 0.0;
        let least = if back {
            ROUNDING
        } else {
            scx_num::fmath::sin(CORNER_TURN_DEG.to_radians())
        };
        if sine > least {
            Self::Convex
        } else if sine < -least {
            Self::Reflex
        } else if back {
            Self::Cusp
        } else {
            Self::On
        }
    }
}

/// Whether the height field's first stations ([`FIRST_SIDE_STATIONS`]) show the course of every
/// side to `tol`: between two of them the side stays by its chord as the stations beside say
/// it does. The field knows a side by its stations alone. A bump narrower than their step is
/// nowhere on its first grids, which run straight under it, and is past the finest too, so
/// four convex sides with one are a Coons patch, which carries the sides' own curves, chosen
/// here before any grid is tried.
///
/// - What the stations say: how far each stands off the chord of its two neighbours. On a
///   side bending evenly that is four times its rise over the chord of one step, so a side
///   is let rise by the whole of it, the larger at a step's two ends. A side running on from
///   straight to round, or bending over, is well within.
/// - What the side does: an estimate from above, the largest distance of its control points over the step
///   from that chord (it lies in their hull; weights positive).
///
/// Lines and conics bend evenly and have nothing between stations. A piece that cannot be cut
/// out is left to the field, as a loop of any other shape is.
fn stations_see(sides: &[(&Curve, Extent1d, Sense)], tol: f64) -> bool {
    sides.iter().all(|(c, i, _)| match c {
        Curve::Nurbs(_) => rises_unseen(c, *i).is_none_or(|by| by <= tol),
        _ => true,
    })
}

/// An estimate, to select the fill by, of the most by which `curve` over a step between two of its
/// stations rises off the step's chord past what the stations beside say ([`stations_see`]), in
/// mm; `None` where a step cannot be cut out of it. In exact arithmetic the control points of a
/// piece of positive weights bound it from above; the cut and the distances here are rounded, so
/// this certifies nothing about `curve`.
fn rises_unseen(curve: &Curve, over: Extent1d) -> Option<f64> {
    let count = FIRST_SIDE_STATIONS;
    #[allow(clippy::cast_precision_loss)]
    let at = |k: usize| {
        if k == count {
            over.max()
        } else {
            over.min() + (over.max() - over.min()) * (k as f64 / count as f64)
        }
    };
    let stations: Vec<Point3> = (0..=count).map(|k| curve.point(at(k))).collect();
    // How far each station stands off its neighbours' chord; the side's two ends have one.
    let mut stands = vec![0.0f64];
    stands.extend(stations.windows(3).filter_map(|w| match w {
        [a, p, b] => Some(distance_to_segment(*p, *a, *b)),
        _ => None,
    }));
    stands.push(0.0);
    let mut most = 0.0f64;
    for (k, (ends, says)) in stations.windows(2).zip(stands.windows(2)).enumerate() {
        let (&[a, b], &[before, after]) = (ends, says) else {
            return None;
        };
        let Ok(Curve::Nurbs(step)) = curve.restrict(Extent1d::new(at(k), at(k + 1))?) else {
            return None;
        };
        if step.weights().is_some_and(|w| w.iter().any(|&w| w <= 0.0)) {
            return None;
        }
        let rise = step
            .points()
            .iter()
            .map(|p| distance_to_segment(Point3::from_array(*p), a, b))
            .fold(0.0, f64::max);
        most = most.max(rise - before.max(after));
    }
    Some(most)
}

/// Whether `curve` is one piece over `within`: a NURBS curve with no knot inside it, or any
/// other curve.
fn one_piece(curve: &Curve, within: Extent1d) -> bool {
    match curve {
        Curve::Nurbs(c) => !c
            .knots()
            .iter()
            .any(|&x| x > within.min() && x < within.max()),
        _ => true,
    }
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
    let normal = corner_normal(&corners);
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

/// The stations [`plane_of`] reads on each side.
const STATIONS: usize = 8;

/// The plane the loop is certified within `zone` (mm) of, if there is one: a conic's in it,
/// otherwise its Newell plane through the middle of its points; its normal is the loop's
/// turning, so the loop runs counter-clockwise about it.
fn plane_of(sides: &[(&Curve, Extent1d, Sense)], zone: f64) -> Option<Frame> {
    // Points along the loop in the patch's order.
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

/// The warning of a joint between two of a patch's faces read creased by more than [`G1_ANGLE`],
/// within which a joint is called tangent. One proved within it, or not proved and nowhere read
/// past it, is [`Hole::inner`]'s to tell: no warning is no assurance.
fn creased(j: &Join) -> Option<Warning> {
    let Tangency::Unproven { sampled } = j.tangency else {
        return None;
    };
    (sampled > G1_ANGLE).then_some(Warning {
        entity: Entity::Edge(j.edge),
        kind: WarningKind::PatchCreased {
            angle: Rad::new(sampled),
        },
    })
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use core::sync::atomic::{AtomicUsize, Ordering::Relaxed};

    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// A line of 10 mm on `[base, base + 1]`, with knots at `inner`.
    fn line(base: f64, inner: &[f64]) -> Curve {
        let mut knots = vec![base, base];
        knots.extend(inner);
        knots.extend([base + 1.0, base + 1.0]);
        let points = knots[1..knots.len() - 1]
            .iter()
            .map(|k| [10.0 * (k - base), 0.0, 0.0])
            .collect();
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
    }

    fn side(curve: &Curve, a: f64, b: f64, sense: Sense) -> MatchSide<'_> {
        MatchSide {
            curve,
            interval: Extent1d::new(a, b).unwrap(),
            sense,
            across: None,
        }
    }

    /// A cubic from `a` to `b` whose handles are `da` and `db`.
    fn cubic(a: Vec3, da: Vec3, db: Vec3, b: Vec3) -> Curve {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = [a, a + da, b - db, b].map(|p| [p.x, p.y, p.z]).to_vec();
        Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
    }

    /// Which joints of the loop `curves` are creased, the same with the loop run from any side and
    /// the other way round.
    fn creased(curves: &[Curve]) -> Vec<bool> {
        let n = curves.len();
        let run = |sense| -> Vec<MatchSide<'_>> {
            curves.iter().map(|c| side(c, 0.0, 1.0, sense)).collect()
        };
        let got = creases(&run(Sense::Forward));
        for from in 1..n {
            let mut turned = run(Sense::Forward);
            turned.rotate_left(from);
            let mut want = got.clone();
            want.rotate_left(from);
            assert_eq!(creases(&turned), want, "from side {from}");
        }
        let mut back = run(Sense::Reversed);
        back.reverse();
        // Side k run back starts where side k + 1 started.
        let want: Vec<bool> = (0..n).map(|i| got[(n - i) % n]).collect();
        assert_eq!(creases(&back), want, "run back");
        got
    }

    /// A slot in a hollow top of radius 20.5, 7 wide, its straight sides level along the hollow:
    /// where an end turns off a side the two tangents span the hollow's own gentle slope, which one
    /// smooth sheet touches, though the side itself doesn't climb at all. A round rim of two halves
    /// that turn up by as little stands upright at its joints.
    #[test]
    fn a_slot_in_a_hollow_top_is_not_creased_and_a_tilted_rim_is() {
        let (w, l, r) = (3.5, 3.8, 20.5_f64);
        let slope = w / (r * r - w * w).sqrt();
        for turn in [0.1_f64, 0.4, 2.0, 20.0] {
            let a = turn.to_radians();
            let (sin, cos) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
            // The end at y = l leaves (w, l) downhill, and comes up to (-w, l).
            let out = Vec3::new(-sin, cos, -slope * sin) * 4.0;
            let home = Vec3::new(-sin, -cos, slope * sin) * 4.0;
            let at = |x: f64, y: f64| Vec3::new(x, y, 0.0);
            let along = Vec3::new(0.0, 2.0 * l / 3.0, 0.0);
            let back = |d: Vec3| Vec3::new(-d.x, -d.y, d.z);
            let slot = [
                cubic(at(w, -l), along, along, at(w, l)),
                cubic(at(w, l), out, home, at(-w, l)),
                cubic(at(-w, l), -along, -along, at(-w, -l)),
                cubic(at(-w, -l), back(out), back(home), at(w, -l)),
            ];
            assert_eq!(creased(&slot), [false; 4], "turn {turn}");
        }
        for climb in [0.001, 0.01, 0.1, 0.5] {
            let (up, down) = (Vec3::new(0.0, 1.0, climb), Vec3::new(0.0, -1.0, -climb));
            let at = |x: f64| Vec3::new(x, 0.0, 0.0);
            let rim = [
                cubic(at(10.0), up * 13.0, down * 13.0, at(-10.0)),
                cubic(
                    at(-10.0),
                    Vec3::new(0.0, -13.0, 13.0 * climb),
                    Vec3::new(0.0, 13.0, -13.0 * climb),
                    at(10.0),
                ),
            ];
            assert_eq!(creased(&rim), [true; 2], "climb {climb}");
        }
    }

    /// Two halves that turn up count at any climb above their points' rounding, near the origin and
    /// far from it, and with a joint inside one. A small turn in a rim that waves by itself
    /// does not, which way ever it goes: the rim is no more creased than a smooth one.
    #[test]
    fn a_small_turn_counts_where_it_is_what_lifts_the_rim() {
        let halves = |climb: f64, off: Vec3| {
            let at = |x: f64| Vec3::new(x, 0.0, 0.0) + off;
            let (up, down) = (Vec3::new(0.0, 1.0, climb), Vec3::new(0.0, -1.0, -climb));
            let (on, home) = (Vec3::new(0.0, -1.0, climb), Vec3::new(0.0, 1.0, -climb));
            [
                cubic(at(10.0), up * 13.0, down * 13.0, at(-10.0)),
                cubic(at(-10.0), on * 13.0, home * 13.0, at(10.0)),
            ]
        };
        for climb in [1e-9, 1e-7, 1e-6, 1e-5, 4.363_3e-4, 4.363_4e-4, 1e-3] {
            assert_eq!(creased(&halves(climb, Vec3::ZERO)), [true; 2], "{climb}");
        }
        let far = Vec3::new(3e5, -2e5, 1e5);
        assert_eq!(creased(&halves(1e-6, far)), [true; 2]);
        assert_eq!(creased(&halves(1e-10, far)), [false; 2]);
        assert_eq!(creased(&halves(0.0, Vec3::ZERO)), [false; 2]);
        // A rim level at its four joints and lower by 1 at every other one, as round a crossing
        // tube. At the two high ones its next side leaves it up, out or both by `turn`.
        for turn in [0.0, 1e-9, 1e-6, 1e-4, 6e-4] {
            for to in [Vec3::Z, Vec3::new(1.0, 0.0, 1.0), Vec3::X] {
                let at = |k: usize| {
                    [
                        Vec3::new(10.0, 0.0, 0.0),
                        Vec3::new(0.0, 10.0, -1.0),
                        Vec3::new(-10.0, 0.0, 0.0),
                        Vec3::new(0.0, -10.0, -1.0),
                    ][k % 4]
                };
                let on = |k: usize| [Vec3::Y, -Vec3::X, -Vec3::Y, Vec3::X][k % 4] * 5.5;
                let rim: Vec<Curve> = (0..4)
                    .map(|k| {
                        let off = to * if k % 2 == 0 { 5.5 * turn } else { 0.0 };
                        cubic(at(k), on(k) + off, on(k + 1), at(k + 1))
                    })
                    .collect();
                assert_eq!(creased(&rim), [false; 4], "{turn} to {to:?}");
            }
        }
    }

    /// The pieces' ends in the run's order, each piece run `sense`'s way.
    fn ends(pieces: &[(f64, MatchSide<'_>)], sense: Sense) -> Vec<[f64; 2]> {
        pieces
            .iter()
            .map(|(_, p)| {
                assert_eq!(p.sense, sense);
                match sense {
                    Sense::Forward => [p.interval.min(), p.interval.max()],
                    Sense::Reversed => [p.interval.max(), p.interval.min()],
                }
            })
            .collect()
    }

    /// The chart's start far from zero, and its step there: 2^-18, 3.8e-5 mm on the line.
    const FAR: f64 = 17_179_869_184.0;
    const STEP: f64 = 1.0 / 262_144.0;

    /// A trim one step inside its curve's first and last knots keeps its own ends to the bit,
    /// whole and cut, on a chart from 0 and on one from 2^34, whichever way it runs. (Its ends
    /// were moved onto the knots beside them, 3.8e-5 mm away, on the far chart alone.)
    #[test]
    fn a_trim_beside_a_knot_keeps_its_own_ends() {
        for base in [0.0, FAR] {
            let c = line(base, &[]);
            let (a, b) = (base + STEP, base + 1.0 - STEP);
            for (sense, run) in [(Sense::Forward, [a, b]), (Sense::Reversed, [b, a])] {
                let s = side(&c, a, b, sense);
                assert_eq!(ends(&s.cut(&[]).unwrap(), sense), [run], "{base} {sense:?}");
                let half = RingBreak {
                    edge: 0,
                    at: 0.5,
                    knot: None,
                };
                let cut = s.cut(&[half]).unwrap();
                assert_eq!((cut[0].0, cut[1].0), (0.0, 0.5));
                let m = base + 0.5;
                let want = [[run[0], m], [m, run[1]]];
                assert_eq!(ends(&cut, sense), want, "{base} {sense:?}");
            }
        }
    }

    /// Of two knots one step apart, the one the break was put on is the one cut at.
    #[test]
    fn a_cut_at_one_of_two_close_knots_is_at_that_one() {
        for base in [0.0, FAR] {
            let pair = [base + 0.25, base + 0.25 + STEP];
            let c = line(base, &pair);
            let (a, b) = (base, base + 1.0);
            for (sense, run) in [(Sense::Forward, [a, b]), (Sense::Reversed, [b, a])] {
                for knot in pair {
                    let at = (knot - run[0]).abs();
                    let on = RingBreak {
                        edge: 0,
                        at,
                        knot: Some(knot),
                    };
                    let cut = side(&c, a, b, sense).cut(&[on]).unwrap();
                    let want = [[run[0], knot], [knot, run[1]]];
                    assert_eq!(ends(&cut, sense), want, "{base} {sense:?}");
                }
            }
        }
    }

    /// A straight side from `a` to `b`, one span on `[0, 1]`.
    fn straight(a: Point3, b: Point3) -> Curve {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![a.to_array(), b.to_array()];
        Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
    }

    /// The loop of `(0, 0, 0)`, `(10, 0, 0)`, `(10, 10, 2)`, `(0, 10, 2)`, moved by `by` along
    /// each axis: straight sides, but the second a cubic Bezier leaving its corner towards
    /// `leave` (its second control point).
    fn bent(leave: [f64; 3], by: f64) -> [Curve; 4] {
        let p = |[x, y, z]: [f64; 3]| Point3::new(x + by, y + by, z + by);
        let [a, b] = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]].map(p);
        let [c, d] = [[10.0, 10.0, 2.0], [0.0, 10.0, 2.0]].map(p);
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let net = [b, p(leave), p([10.0, 9.0, 2.0]), c].map(Point3::to_array);
        let cubic = NurbsCurve::new(knots, net.to_vec(), None).unwrap();
        [
            straight(a, b),
            Curve::Nurbs(cubic.into()),
            straight(c, d),
            straight(d, a),
        ]
    }

    /// Whether a loop takes a Coons patch, and whether its corners are convex.
    fn read(curves: &[Curve; 4]) -> (bool, bool) {
        let on = Extent1d::new(0.0, 1.0).unwrap();
        let sides: Vec<_> = curves.iter().map(|c| (c, on, Sense::Forward)).collect();
        (takes_coons(&sides), convex_corners(&sides))
    }

    /// How a loop is filled does not hang on where it lies: the corner turns by 2.8 degrees
    /// (sine 0.0490), and every coordinate moved by `2^29` leaves each difference exact.
    #[test]
    fn a_loop_far_from_the_origin_is_read_as_at_it() {
        for by in [0.0, FAR_AWAY, -FAR_AWAY] {
            assert_eq!(read(&bent([10.5, 0.0, 0.125], by)), (true, true), "{by}");
        }
    }

    const FAR_AWAY: f64 = 536_870_912.0;

    /// The bent side's corner turned by `degrees` on the loop's plane, whose normal is
    /// `(0, -1, 5)` to its length: the first side arrives along x, `(0, 5, 1)` is a quarter
    /// turn on.
    fn turned(degrees: f64) -> [f64; 3] {
        let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
        let across = s / 26.0f64.sqrt();
        [10.0 + c, 5.0 * across, across]
    }

    /// A corner is one from a turn of a degree on, either side of it told apart.
    #[test]
    fn a_corner_turns_by_more_than_a_degree() {
        for by in [0.0, FAR_AWAY] {
            for (degrees, coons) in [
                (0.0, false),
                (0.99, false),
                (1.01, true),
                (90.0, true),
                (-0.99, false),
                (-1.01, false),
                (-90.0, false),
            ] {
                let got = read(&bent(turned(degrees), by));
                assert_eq!(got, (coons, true), "{degrees} degrees, {by}");
            }
        }
    }

    /// Up to half a turn a corner turns the loop's way, past it the other way, however near:
    /// the sign is read, not a band about it. Straight back is neither, a cusp, which stays
    /// with the Coons patch that refuses it by name.
    #[test]
    fn a_corner_near_a_reversal_is_read_by_its_side() {
        // The bent side leaves below the first: a turn of -179.6 degrees (sine -0.00766).
        let past = [9.5, -1.0 / 256.0, 0.0];
        for by in [0.0, FAR_AWAY] {
            assert_eq!(read(&bent(past, by)), (false, true), "{by}");
        }
        for off in [1.0, 0.5, 1e-3, 1e-9] {
            assert!(read(&bent(turned(180.0 - off), 0.0)).0, "{off} short");
            assert!(!read(&bent(turned(-180.0 + off), 0.0)).0, "{off} past");
        }
        assert!(read(&bent([9.5, 0.0, 0.0], 0.0)).0, "a cusp");
        let (x, up) = (Vec3::X, Vec3::Z);
        assert_eq!(Turn::of(x, x * -1.0, up), Turn::Cusp);
        assert_eq!(Turn::of(x, x, up), Turn::On);
        for (sine, want) in [(1e-9, Turn::Convex), (-1e-9, Turn::Reflex)] {
            assert_eq!(Turn::of(x, Vec3::new(-1.0, sine, 0.0), up), want);
        }
    }

    /// Stations of a round of `n` sides on the unit circle, the walls flat but the last one, which
    /// leans by `lean`; `read` counts the stations given.
    fn circle(
        n: usize,
        lean: f64,
        read: &AtomicUsize,
    ) -> impl FnMut(usize, &[f64]) -> Result<Vec<MatchedStation>, PatchError> {
        move |k, ts| {
            read.fetch_add(ts.len(), Relaxed);
            let tilt = if k + 1 == n { lean } else { 0.0 };
            Ok(ts
                .iter()
                .map(|t| {
                    let a = core::f64::consts::TAU * (k as f64 + t) / n as f64;
                    let out = Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.0);
                    let (c, s) = (scx_num::fmath::cos(tilt), scx_num::fmath::sin(tilt));
                    MatchedStation {
                        point: Point3::new(out.x, out.y, 0.0),
                        across: Some(MatchedAcross {
                            leave: Vec3::new(-out.x * c, -out.y * c, s),
                            normal: Vec3::new(out.x * s, out.y * s, c),
                            bend: None,
                            jet: None,
                        }),
                        corner: false,
                        clash: false,
                    }
                })
                .collect())
        }
    }

    /// Every side of a finely divided rim is paid for before it is read, the last as the first:
    /// a wall that leans there alone is found, a short grant and a stop end it unread.
    #[test]
    fn a_rim_s_flatness_is_paid_for_side_by_side() {
        let (n, all) = (200, 200 * 8);
        for (lean, want) in [(0.0, true), (1e-3, false)] {
            let (read, mut paid) = (AtomicUsize::new(0), 0);
            let got = appears_flat(n, &mut circle(n, lean, &read), &mut |u| {
                assert_eq!(paid, read.load(Relaxed));
                paid += u;
                Ok(())
            });
            assert_eq!((got.unwrap(), read.load(Relaxed), paid), (want, all, all));
        }
        // one leaning wall all round tells on its first side
        let read = AtomicUsize::new(0);
        assert!(!appears_flat(1, &mut circle(1, 0.1, &read), &mut |_| Ok(())).unwrap());
        assert_eq!(read.load(Relaxed), 8);
        let short = PatchError::Exhausted(scx_num::budget::Exhausted { limit: 80 });
        for (why, sides) in [(short, 10), (PatchError::Stopped, 3)] {
            let read = AtomicUsize::new(0);
            let mut left = sides;
            let got = appears_flat(n, &mut circle(n, 0.0, &read), &mut |_| {
                if left == 0 {
                    return Err(why.clone());
                }
                left -= 1;
                Ok(())
            });
            assert_eq!((got, read.load(Relaxed)), (Err(why), sides * 8));
        }
    }

    /// The ring's chords are paid for before they are read, on an edge of many knots as on a
    /// plain one; a square's four corners make no ring, and nothing is asked for.
    #[test]
    fn a_ring_s_chords_are_paid_for_and_a_square_has_none() {
        // once round a circle of 10, near enough, in 4,000 knots
        let count = 4_000_u32;
        let mut knots = vec![0.0, 0.0];
        knots.extend((1..count).map(|i| f64::from(i) / f64::from(count)));
        knots.extend([1.0, 1.0]);
        let points = (0..=count)
            .map(|i| {
                let a = core::f64::consts::TAU * f64::from(i % count) / f64::from(count);
                [
                    10.0 * scx_num::fmath::cos(a),
                    10.0 * scx_num::fmath::sin(a),
                    0.0,
                ]
            })
            .collect();
        let net = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let dense = Curve::Nurbs(net.into());
        let side = |curve| MatchSide {
            curve,
            interval: Extent1d::new(0.0, 1.0).unwrap(),
            sense: Sense::Forward,
            across: None,
        };
        let one = [side(&dense)];
        let mut asked = Vec::new();
        let got = ring_of(&one, &[false], &mut |u| {
            asked.push(u);
            Ok(())
        });
        let quarters = [0.0, 0.25, 0.5, 0.75];
        assert_eq!(
            got.unwrap().unwrap().map(|b| (b.edge, b.at)),
            quarters.map(|f| (0, f))
        );
        assert_eq!(asked, [scx_make::RING_LENGTH_SAMPLES]);
        let short = PatchError::Exhausted(scx_num::budget::Exhausted { limit: 63 });
        for why in [short, PatchError::Stopped] {
            let got = ring_of(&one, &[false], &mut |_| Err(why.clone()));
            assert_eq!(got, Err(why));
        }
        let straight = line(0.0, &[]);
        let square = [&straight; 4].map(side);
        let got = ring_of(&square, &[true; 4], &mut |_| panic!("asked to pay"));
        assert_eq!(got, Ok(None));
    }
}
