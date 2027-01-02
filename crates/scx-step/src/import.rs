// Written for solidcorex (docs/research/74-step6-idiom-prep.md §6.3, §29).
//! What a build gives: the body with what the import did to the file's data, or why the
//! body is not built.

use core::fmt;
use scx_brep::op::{Outcome, Warning, WarningKind};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_boolean::BooleanError;
use scx_brep::{
    Brep, Changes, EdgeId, Entity, FaceId, FinishCause, FitCause, PcurveWriteError, TableFull,
    TransformError, VertexId,
};
use scx_check::{CheckError, Findings};
use scx_curve::CurveError;
use scx_make::MakeError;
use scx_mass::MassError;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_p21::P21Error;
use scx_p21::part42::geom::Solid;
use scx_planar::CurveRegionsError;
use scx_ssi::SsiError;
use scx_stitch::{StitchError, StitchReport};
use scx_surface::{Bracket, GapError, OffsetError, Short, Surface, SurfaceError};

use crate::places::{NOT_OF_0_8, OldFace, OldFaces, Unresolved};
use crate::{
    BodySource, CurveSet, FaceOrigin, GapKind, ImportWarning, Imported, ImportedBody, Numbering,
    Raise, SolidOrSheet,
};

/// What the analytic build leaves to a later task, by name (research 74 analytic first).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Waits {
    /// A `B_SPLINE_CURVE` edge (SP5).
    BSplineCurve,
    /// A `B_SPLINE_SURFACE` face (SP5).
    BSplineSurface,
    /// A `POLYLINE` edge (SP5, as a degree-1 spline).
    Polyline,
    /// An `OFFSET_CURVE_3D` edge (SP6).
    OffsetCurve,
    /// A curve kind not listed here.
    OtherCurve,
    /// A `SURFACE_OF_REVOLUTION` face on no quadric (SP6 makes those): the procedural
    /// surface, whose edges' gaps and pcurves are not built yet, or a generator it does not
    /// take (a parabola, a hyperbola).
    Revolution,
    /// A `SURFACE_OF_LINEAR_EXTRUSION` face on no plane or cylinder (SP6 makes those): the
    /// procedural surface, as for [`Waits::Revolution`].
    Extrusion,
    /// An `OFFSET_SURFACE` face (SP6).
    OffsetSurface,
    /// A surface kind not listed here.
    OtherSurface,
    /// A face with a loop that winds round its surface and no seam edge (the writer
    /// needs a seam; adding one is a change to the file's topology).
    Seamless,
    /// A face whose loops and another's contradict each other, beside it or further on, with no
    /// plane, cylinder or cone to settle which are written the wrong way round.
    Contradicted {
        /// A face that says otherwise of the first one's side: beside it, running an edge of theirs
        /// the same way, or further on across other faces. `None` where none was found to name.
        beside: Option<u64>,
    },
    /// A `VERTEX_LOOP` bound.
    VertexLoop,
    /// An edge with no closed-form pcurve on its face (BR9's fitter).
    PcurveFit,
    /// An edge used by more than two faces.
    NonManifold,
}

impl Waits {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::BSplineCurve => "step_waits_bspline_curve",
            Self::BSplineSurface => "step_waits_bspline_surface",
            Self::Polyline => "step_waits_polyline",
            Self::OffsetCurve => "step_waits_offset_curve",
            Self::OtherCurve => "step_waits_other_curve",
            Self::Revolution => "step_waits_revolution",
            Self::Extrusion => "step_waits_extrusion",
            Self::OffsetSurface => "step_waits_offset_surface",
            Self::OtherSurface => "step_waits_other_surface",
            Self::Seamless | Self::Contradicted { .. } => "step_waits_seamless",
            Self::VertexLoop => "step_waits_vertex_loop",
            Self::PcurveFit => "step_waits_pcurve_fit",
            Self::NonManifold => "step_waits_non_manifold",
        }
    }
}

/// Why a curve or surface entity's numbers do not make its kind.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum GeomCause {
    /// A placement with a direction of no length, or a reference direction along its axis.
    Placement,
    /// The curve constructor's refusal.
    Curve(CurveError),
    /// The surface constructor's refusal.
    Surface(SurfaceError),
    /// An `OFFSET_SURFACE`'s offset of its basis is refused (a collapse, a spindle torus).
    Offset(OffsetError),
    /// A `TRIMMED_CURVE` trims a circle or an ellipse at an angle too far from zero to say where
    /// on it that is.
    Trim,
    /// An end of a curve the file draws by itself is not on the curve it ends.
    OffCurve,
    /// A curve the file draws by itself, whole, that has no ends (a line, a parabola, a
    /// hyperbola), or two ends at one place of a curve that does not close.
    Unbounded,
}

/// Why a body whose edge is farther off its faces than a thousandth of the body's size is not built
/// all the same, the faces being on one surface (PF9173) or coming together there
/// ([`BuildError::GapPastBody`], #3236). Entities are the file's.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Blocked {
    /// The check finds the edge, that far off, in contact with another entity.
    RunsInto {
        /// The other entity.
        entity: u64,
        /// How far off that lies itself, in millimetres.
        gap: f64,
    },
    /// The check finds a fault in the body that is no contact of this edge.
    Fault {
        /// An entity it is at, this edge apart.
        at: Option<u64>,
    },
    /// The check finds no fault and leaves a question open, so the edge is not known to be clear of
    /// the rest of the body.
    Unsettled {
        /// An entity it is at, this edge apart.
        at: Option<u64>,
    },
}

impl fmt::Display for Blocked {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (what, at) = match self {
            Self::RunsInto { entity, gap } => {
                write!(f, "and that runs into #{entity}")?;
                return if *gap > 0.0 {
                    write!(f, ", itself up to {gap} mm off")
                } else {
                    Ok(())
                };
            }
            Self::Fault { at } => ("and apart from that the body's check finds a fault", at),
            Self::Unsettled { at } => ("and the body's check is left undecided", at),
        };
        f.write_str(what)?;
        at.map_or(Ok(()), |at| write!(f, " at #{at}"))
    }
}

/// Why a local basis cannot be converted to that of an ordinary spline on the same parameters.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum LocalSplineFault {
    /// A form that is not one of the schema's, a degree past that of an ordinary spline, functions of
    /// more than one degree along an axis, another entity in the same instance, or a patch that says it
    /// crosses itself.
    Unsupported,
    /// The grid or the work of expanding the terms exceeds the import limit. The spline itself may be
    /// valid: many functions of a high degree, each over much of the grid, are too much work also on a
    /// grid that is small enough.
    Size,
    /// The knot pointers, multiplicities, domain or lists disagree.
    Support,
    /// The scale factors do not form a partition of unity.
    Scaling,
    /// The denominator is not strictly positive.
    Weight,
    /// The exact arithmetic or the bound on conversion rounding did not succeed.
    Rounding,
}

impl fmt::Display for LocalSplineFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Unsupported => {
                "expected one of the kinds of local refinement, of one degree along each axis and not crossing itself"
            }
            Self::Size => "common knot grid or expansion too large",
            Self::Support => "inconsistent local supports, parameter domain or lists",
            Self::Scaling => "scaled local functions do not form a partition of unity",
            Self::Weight => "expected positive weights and denominator",
            Self::Rounding => "cannot bound the change of parameter map within the allowance",
        })
    }
}

/// Why a body is not built. Nothing of it is kept.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum BuildError {
    /// A locally refined patch that cannot safely be read as an ordinary spline.
    LocalSpline {
        /// The face using the patch.
        face: u64,
        /// The patch.
        surface: u64,
        /// The STEP entity type, including whether the patch is rational.
        entity_name: &'static str,
        /// The file's local spline type.
        form: String,
        /// Why the conversion stopped.
        cause: LocalSplineFault,
    },
    /// A locally refined curve that cannot safely be read as an ordinary spline.
    LocalCurve {
        /// The edge or the free curve that is on it, or the face whose surface is swept from it.
        user: u64,
        /// The curve.
        curve: u64,
        /// The STEP entity type, including whether the curve is rational.
        entity_name: &'static str,
        /// The file's local spline type.
        form: String,
        /// Why the conversion stopped.
        cause: LocalSplineFault,
    },
    /// The body uses a kind a later task reads.
    Pending {
        /// The entity that uses it (curve, surface, face or edge).
        entity: u64,
        /// What it waits on.
        waits: Waits,
    },
    /// An entity is not what its place needs.
    Malformed(Box<P21Error>),
    /// An `EDGE_CURVE` the file gives no curve (`$`) whose curve cannot be found where its two
    /// faces meet (the pin's `Builder::curve_from_faces`).
    Curveless {
        /// The `EDGE_CURVE`.
        edge: u64,
        /// Why.
        cause: Curveless,
    },
    /// A curve or surface whose numbers do not make its kind.
    Geometry {
        /// The curve or surface entity.
        entity: u64,
        /// Why.
        cause: GeomCause,
    },
    /// An edge whose vertices are the same point of a curve that does not close, or two
    /// vertices at the same parameter of one: an edge of no length. Also a `POLY_LOOP` of
    /// fewer than three points or with a side thinner than the document's resolution, and a
    /// `FACE` whose polygons have no area to give it a plane, or next to none.
    Degenerate {
        /// The `EDGE_CURVE` (or the `POLY_LOOP`, or the `FACE`).
        edge: u64,
    },
    /// A gap the search did not decide: the body is not built rather than built on a
    /// sampled guess (R2). Its kind is the search's ([`GapError::kind`]): a budget that ran
    /// out is the caller's limit, a stop the caller's, floating point that ends a search with
    /// no finite bound the method's (row PF2871).
    Undecided {
        /// The edge or vertex.
        entity: u64,
        /// Which gap.
        gap: GapKind,
        /// The bracket reached.
        reached: Bracket,
        /// Why the search ended.
        why: Short,
    },
    /// A gap that cannot be measured (its range is not finite, or its surface is procedural).
    Gap {
        /// The edge or vertex.
        entity: u64,
        /// Why.
        cause: GapError,
    },
    /// An edge farther off a face's surface than the body's size lets an accuracy cover:
    /// past its box diagonal over `MAX_ACCURACY_RATIO` (Test 82's ratio of an entity's
    /// accuracy to the body's, read against the body's size). Such a raise does not join
    /// the faces, it covers a band they leave open, and the body's volume would depend on
    /// how it is measured (PF1659: a can whose lid is 1.5 mm off its rim reads 250 pi or
    /// 287.5 pi). Vertices are not held to it: a vertex's raise opens no band. Nor is a gap
    /// within the file's stated uncertainty (PF2029): that is no raise, but the accuracy the
    /// file states for all its entities. Nor is the gap of an edge all of whose faces, two uses at
    /// least, are on one surface (PF9173: a patch of a ring and the rest round it): they meet on it
    /// wherever the edge lies. Such an edge is refused only where the gap is no less than its own box's
    /// longest side, or where the import's check of the body is then not clean ([`Blocked`]).
    /// Nor is an edge of a solid whose gap is at most a fiftieth of the body's size, where its
    /// faces come together and they and their edges are longer than the gap
    /// ([`Note::WideGap`]); that check must then be clean too.
    GapPastBody {
        /// The `EDGE_CURVE`.
        entity: u64,
        /// The certified gap's upper bound, in millimetres.
        gap: f64,
        /// The body's box diagonal, in millimetres.
        size: f64,
        /// Where the edge's faces are on one surface (PF9173) or the gap is at most a
        /// fiftieth of the size, what in the body's check refuses it.
        blocked: Option<Blocked>,
    },
    /// An edge of a spline face that runs past the patch's end farther than the patch is
    /// continued (10% of its end span, the pin's `MAX_EXTENSION`): the pin's record refuses
    /// its pcurve there, outside the surface's natural domain.
    PastPatch {
        /// The face.
        face: u64,
        /// The edge.
        edge: u64,
    },
    /// A face whose loops the exact pcurve writer cannot place.
    Pcurve {
        /// The face.
        face: u64,
        /// Why.
        cause: PcurveWriteError,
    },
    /// An edge whose pcurve on a face the fit's search could not bring within its aim.
    Unfitted {
        /// The face.
        face: u64,
        /// The edge.
        edge: u64,
        /// What ran out.
        cause: FitCause,
    },
    /// A shell whose faces cannot all point one way: its edges' uses give an odd cycle.
    NotOrientable {
        /// The shell.
        shell: u64,
    },
    /// A closed shell that bounds no volume (the certified sign is zero).
    Flat {
        /// The shell.
        shell: u64,
    },
    /// A solid's shell one of whose faces lies on either half of a whole revolved circle or
    /// ellipse meeting its axis (its boundary does not say which half, and the halves are
    /// different surfaces), where the shell bounds its region from outside as written on both
    /// halves or on neither: two different solids, or only a turned shell's mirror solid, and
    /// the file does not say which (row PF5745, t2 1218zzGS).
    EitherHalf {
        /// The shell.
        shell: u64,
        /// The face.
        face: u64,
    },
    /// Two faces on one closed surface lie on the same side of an edge they alone share: the
    /// shell is folded back on itself there, for one of them has its loops the wrong way round and
    /// nothing says which (rows PF8246, PF9043). Or the face between the two is thinner than the
    /// document's resolution and was left out, and the two lie back to back there: a plate, a fin or a
    /// slit that thin (#4952).
    Folded {
        /// The first face.
        face: u64,
        /// The other.
        beside: u64,
    },
    /// The records do not make a valid body.
    Unfinished {
        /// The face of the file the cause is at (the pin's `name_record_face`), where it names
        /// one: its own ids are the body's, which was not made.
        face: Option<u64>,
        /// The cause.
        cause: FinishCause,
    },
    /// Closing gaps (SP4): the stitch of the faces refused or could not finish, as for a
    /// gap past the allowance that leaves an edge open. Its operand and entity name the
    /// sheets of the faces, not the file's entities.
    Stitch(StitchError),
    /// A shell's volume sign could not be certified.
    Mass {
        /// The shell.
        shell: u64,
        /// Why.
        cause: MassError,
    },
    /// A solid the file gives by its construction (a `BLOCK`, ...) that its constructor does
    /// not make.
    Solid {
        /// The solid.
        entity: u64,
        /// Why.
        cause: Box<MakeError>,
    },
    /// The area a solid of the file is swept from (an `EXTRUDED_AREA_SOLID`, ...) is none.
    Area {
        /// The `CURVE_BOUNDED_SURFACE` or the face.
        entity: u64,
        /// Why.
        cause: AreaFault,
    },
    /// A ring (a `TORUS`, an area turned about an axis beside it) whose hole is no wider than what
    /// the document tells apart: its constructor would close the hole to a point, and the body
    /// touch itself there, which the file does not say. Also an area that comes as near its axis at
    /// a point and is not known to meet it there, as closely as the file's numbers are kept: what
    /// accuracy the file states does not make a hole a touch.
    RingCloses {
        /// The solid.
        entity: u64,
        /// The radius of the hole, mm; `None` where that is not known.
        hole: Option<f64>,
        /// The document's zone, mm: the hole is to be wider.
        zone: f64,
    },
    /// No disc is swept along the curve that a solid of the file (`SWEPT_DISK_SOLID`) names.
    Directrix {
        /// The curve, or the one of those it is made of that has the fault.
        entity: u64,
        /// Why.
        cause: DirectrixFault,
    },
    /// A node of the tree of a solid (`CSG_SOLID`) that no body is made of.
    Tree {
        /// The node: an operation, or a solid by faces it is done on.
        entity: u64,
        /// Why.
        cause: TreeFault,
    },
    /// The import check failed to run.
    Check(CheckError),
    /// The body has more entities than a table holds.
    TableFull(TableFull),
    /// The caller's stop was set during the build: it ends without a body, whatever its
    /// steps decided before they saw the stop (the pin's `STEP import cancelled`, #25377).
    Cancelled,
    /// The caller's budget ran out during the build's own counted work (the seam pass's
    /// count of a sphere face's slit uses and their removal, row PF5714; the read of a solid's tree
    /// for its build).
    Exhausted(scx_num::budget::Exhausted),
}

impl BuildError {
    /// [`Self::Tree`] at the node `#entity`.
    pub(crate) const fn tree(entity: u64, cause: TreeFault) -> Self {
        Self::Tree { entity, cause }
    }

    /// The class of the error (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::LocalSpline {
                cause: LocalSplineFault::Unsupported | LocalSplineFault::Size,
                ..
            }
            | Self::LocalCurve {
                cause: LocalSplineFault::Unsupported | LocalSplineFault::Size,
                ..
            }
            | Self::Pending { .. } => ErrorKind::Unsupported,
            Self::Malformed(e) => e.kind(),
            Self::Geometry { cause, .. } => match cause {
                GeomCause::Surface(e) => e.kind(),
                GeomCause::Offset(e) => e.kind(),
                GeomCause::Curve(e) => e.kind(),
                GeomCause::Placement
                | GeomCause::Trim
                | GeomCause::OffCurve
                | GeomCause::Unbounded => ErrorKind::Refused,
            },
            Self::LocalSpline { .. }
            | Self::LocalCurve { .. }
            | Self::Degenerate { .. }
            | Self::NotOrientable { .. }
            | Self::Flat { .. }
            | Self::EitherHalf { .. }
            | Self::Folded { .. }
            | Self::RingCloses { .. }
            | Self::Unfinished { .. }
            | Self::PastPatch { .. }
            | Self::GapPastBody { .. } => ErrorKind::Refused,
            Self::Curveless { cause, .. } => cause.kind(),
            Self::Undecided { reached, why, .. } => GapError::Undecided {
                reached: *reached,
                why: *why,
            }
            .kind(),
            Self::Gap { cause, .. } => cause.kind(),
            Self::Pcurve { cause, .. } => cause.kind(),
            Self::Unfitted { cause, .. } => cause.kind(),
            Self::Mass { cause, .. } => cause.kind(),
            Self::Solid { cause, .. } => cause.kind(),
            Self::Area { cause, .. } => cause.kind(),
            Self::Directrix { cause, .. } => cause.kind(),
            Self::Tree { cause, .. } => cause.kind(),
            Self::Check(e) => e.kind(),
            Self::TableFull(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Exhausted(e) => e.kind(),
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::LocalSpline { .. } | Self::LocalCurve { .. } => "step_local_spline",
            Self::Pending { waits, .. } => waits.name(),
            Self::Malformed(e) => e.name(),
            Self::Geometry { .. } => "step_bad_geometry",
            Self::Degenerate { .. } => "step_degenerate_edge",
            Self::Curveless { .. } => "step_curveless_edge",
            Self::Undecided { .. } => "step_gap_undecided",
            Self::PastPatch { .. } => "step_edge_past_patch",
            Self::GapPastBody { .. } => "step_gap_past_body",
            Self::Gap { cause, .. } => cause.name(),
            Self::Pcurve { cause, .. } => cause.name(),
            Self::Unfitted { cause, .. } => cause.name(),
            Self::NotOrientable { .. } => "step_not_orientable",
            Self::Flat { .. } => "step_flat_shell",
            Self::EitherHalf { .. } => "step_either_half",
            Self::Folded { .. } => "step_folded_faces",
            Self::Unfinished { cause, .. } => cause.name(),
            Self::Mass { cause, .. } => cause.name(),
            Self::Solid { cause, .. } => cause.name(),
            Self::Area { cause, .. } => cause.name(),
            Self::RingCloses { .. } => "step_ring_closes",
            Self::Directrix { cause, .. } => cause.name(),
            Self::Tree { cause, .. } => cause.name(),
            Self::Check(e) => e.name(),
            Self::TableFull(e) => e.name(),
            Self::Stitch(e) => e.name(),
            Self::Cancelled => "step_cancelled",
            Self::Exhausted(e) => e.name(),
        }
    }
}

impl fmt::Display for BuildError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Pending {
                entity,
                waits: waits @ Waits::Contradicted { beside },
            } => {
                write!(f, "the loops of face #{entity} contradict those of ")?;
                match beside {
                    Some(beside) => write!(f, "face #{beside}, beside it or further on")?,
                    None => f.write_str("the faces round it")?,
                }
                let name = waits.name();
                write!(
                    f,
                    ", and no flat, cylinder or cone settles which are wrong ({name})"
                )
            }
            Self::LocalSpline {
                face,
                surface,
                entity_name,
                form,
                cause,
            } => write!(
                f,
                "face #{face}, {entity_name} #{surface} ({form}): {cause}"
            ),
            Self::LocalCurve {
                user,
                curve,
                entity_name,
                form,
                cause,
            } => write!(f, "#{user}, {entity_name} #{curve} ({form}): {cause}"),
            Self::Pending { entity, waits } => {
                write!(f, "#{entity} needs {}, not built yet", waits.name())
            }
            Self::Malformed(e) => write!(f, "{e}"),
            Self::Geometry { entity, cause } => match cause {
                GeomCause::Placement => write!(f, "#{entity} has an unusable placement"),
                GeomCause::Trim => write!(f, "#{entity} is trimmed at an angle too far from zero"),
                GeomCause::OffCurve => write!(f, "#{entity} ends off its curve"),
                GeomCause::Unbounded => write!(f, "#{entity} is no piece of a curve with ends"),
                GeomCause::Curve(e) => write!(f, "curve #{entity}: {e}"),
                GeomCause::Surface(e) => write!(f, "surface #{entity}: {e}"),
                GeomCause::Offset(e) => write!(f, "offset surface #{entity}: {e}"),
            },
            Self::Degenerate { edge } => write!(f, "edge #{edge} has no length"),
            Self::Curveless { edge, cause } => write!(f, "edge #{edge}: {cause}"),
            Self::Undecided {
                entity,
                gap,
                reached,
                ..
            } => write!(
                f,
                "the {} gap of #{entity} is undecided in [{}, {}] mm",
                gap.name(),
                reached.lower(),
                reached.upper()
            ),
            Self::Gap { entity, cause } => write!(f, "the gap of #{entity}: {cause}"),
            Self::GapPastBody {
                entity,
                gap,
                size,
                blocked: Some(why),
            } => write!(
                f,
                "edge #{entity} lies up to {gap} mm off its faces, in a body {size} mm across, {why}"
            ),
            Self::GapPastBody {
                entity, gap, size, ..
            } => write!(
                f,
                "edge #{entity} lies up to {gap} mm off its face, past what a body {size} mm \
                 across carries as accuracy"
            ),
            Self::PastPatch { face, edge } => write!(
                f,
                "edge #{edge} runs past the spline patch of face #{face} farther than it is continued"
            ),
            Self::Pcurve { face, cause } => write!(f, "face #{face}: {cause}"),
            Self::Unfitted { face, edge, cause } => {
                write!(f, "edge #{edge} on face #{face}: no fitted pcurve: {cause}")
            }
            Self::NotOrientable { shell } => write!(f, "shell #{shell} is not orientable"),
            Self::Flat { shell } => write!(f, "shell #{shell} bounds no volume"),
            Self::EitherHalf { shell, face } => write!(
                f,
                "face #{face} lies on either half of its revolved profile, and shell #{shell} does not say which"
            ),
            Self::Folded { face, beside } => write!(
                f,
                "faces #{face} and #{beside} lie on each other, on one side of an edge they share"
            ),
            Self::Unfinished { face, cause } => {
                write!(f, "the body is not valid: ")?;
                if let Some(face) = face {
                    write!(f, "face #{face}: ")?;
                }
                write!(f, "{cause}")
            }
            Self::Mass { shell, cause } => write!(f, "shell #{shell}: {cause}"),
            Self::Solid { entity, cause } => write!(f, "solid #{entity}: {cause}"),
            Self::Area { entity, cause } => write!(f, "area #{entity}: {cause}"),
            Self::RingCloses {
                entity,
                hole: None,
                zone,
            } => write!(
                f,
                "solid #{entity} comes within the {zone:e} mm the document tells apart of its axis \
                 at a point, and is not known to meet it there"
            ),
            Self::RingCloses {
                entity,
                hole: Some(hole),
                zone,
            } => write!(
                f,
                "solid #{entity} is a ring round a hole of radius {hole:e} mm, not over the \
                 {zone:e} mm the document tells apart"
            ),
            Self::Directrix { entity, cause } => write!(f, "curve #{entity}: {cause}"),
            Self::Tree { entity, cause } => write!(f, "tree node #{entity}: {cause}"),
            Self::Check(e) => write!(f, "{e}"),
            Self::TableFull(e) => write!(f, "{e}"),
            Self::Cancelled => f.write_str("STEP import cancelled"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stitch(e) => write!(f, "closing gaps: {e}"),
        }
    }
}

impl std::error::Error for BuildError {}

impl From<TableFull> for BuildError {
    fn from(e: TableFull) -> Self {
        Self::TableFull(e)
    }
}

/// Why the curves round an area are the bounds of none ([`BuildError::Area`]).
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum AreaFault {
    /// They bound no region of its plane: the piece named is one of those the curves are made
    /// into, counted from 0 in the file's order.
    Curves(CurveRegionsError),
    /// They bound this many regions apart. An area is connected.
    Parts(usize),
}

impl AreaFault {
    /// The class of the error (01 §5).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Curves(e) => e.kind(),
            Self::Parts(_) => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Curves(e) => e.name(),
            Self::Parts(_) => "step_area_parts",
        }
    }
}

impl fmt::Display for AreaFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Curves(e) => write!(f, "{e}"),
            Self::Parts(n) => write!(f, "its boundaries bound {n} areas apart"),
        }
    }
}

impl std::error::Error for AreaFault {}

/// Why no disc is swept along a curve ([`BuildError::Directrix`]).
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum DirectrixFault {
    /// The path is not all of curves that a disc is swept along: lines, circular arcs, parts of an ellipse
    /// or of a parabola, and splines of degree 2 or 3.
    Kind,
    /// It has a corner where this curve of it starts: its direction turns there by this angle, in
    /// radians.
    Corner(f64),
    /// The disc reaches the minimum radius of curvature (mm) of a smooth path, or goes past
    /// the centre of an arc (up to it in half a turn or more).
    Tight(f64),
    /// The wall passed the distance bound, but freedom from folds was not proved.
    FoldUndecided {
        /// Smallest radius of curvature (mm) found at the stations of this run.
        bend: f64,
        /// Parameter of the run at that station.
        parameter: f64,
    },
    /// The swept wall could not be bounded within the allowed distance.
    Wall,
    /// The parameters that the disc is swept between are not all on it, or are more than a whole
    /// turn of a circle apart.
    Outside,
    /// The file's numbers do not tell, as near as the document does, where on this curve of it the
    /// disc starts or ends: they are too large beside what is to be told apart.
    Unsure,
}

impl DirectrixFault {
    /// The class of the error (01 §5).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Kind => ErrorKind::Unsupported,
            Self::Corner(_)
            | Self::Tight(_)
            | Self::FoldUndecided { .. }
            | Self::Wall
            | Self::Outside
            | Self::Unsure => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Kind => "step_directrix_kind",
            Self::Corner(_) => "step_directrix_corner",
            Self::Tight(_) => "step_directrix_tight",
            Self::FoldUndecided { .. } => "step_directrix_fold_undecided",
            Self::Wall => "step_directrix_wall",
            Self::Outside => "step_directrix_outside",
            Self::Unsure => "step_directrix_unsure",
        }
    }
}

impl fmt::Display for DirectrixFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Kind => f.write_str(
                "expected a path of lines, circular arcs, parts of an ellipse or of a parabola, and splines of degree 2 or 3",
            ),
            Self::Corner(angle) => write!(
                f,
                "a disc is not swept round a corner, and it turns by {angle} rad there"
            ),
            Self::Tight(radius) => {
                write!(
                    f,
                    "the disc reaches or exceeds the path’s radius of curvature of {radius} mm"
                )
            }
            Self::FoldUndecided { bend, parameter } => write!(
                f,
                "could not rule out a fold at the tightest sampled bend (radius {bend} mm at parameter {parameter})"
            ),
            Self::Wall => f.write_str(
                "the distance to the true swept wall could not be bounded within tolerance",
            ),
            Self::Outside => f.write_str("the disc is swept past its end"),
            Self::Unsure => f.write_str("its parameters do not tell where the disc starts or ends"),
        }
    }
}

impl std::error::Error for DirectrixFault {}

/// Why no body is made of a node of a tree ([`BuildError::Tree`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum TreeFault {
    /// The operation (`BOOLEAN_RESULT`), or the cut of a `BOXED_HALF_SPACE`, is refused or not
    /// done, or no work is left for a copy. What its cause names is of the bodies it is done on, not
    /// of the file.
    Boolean(Box<BooleanError>),
    /// This operation and those of the same kind before it, each done on what the one before gives,
    /// are done as one, and that is refused or not done. Which of them it is for is not known
    /// (row PF10454).
    Joined {
        /// How many operations, this one the last.
        operations: usize,
        /// Why. What it names is of the bodies they are done on, not of the file.
        cause: Box<BooleanError>,
    },
    /// The solid by faces is not built.
    Operand(Box<BuildError>),
    /// The solid by faces is built, with this many findings of the import check: no operation is
    /// done on a body that is not sound.
    Unsound(usize),
    /// The operation has a half space where that leaves what has no end: in a union, or without a
    /// solid that it is cut from.
    Unbounded,
    /// The copy (`SOLID_REPLICA`) cannot be moved to its place.
    Copy(TransformError),
    /// The copy is no valid body there.
    Unfinished(FinishCause),
    /// The whole tree leaves nothing: a solid less itself, or two apart from each other
    /// intersected.
    Empty,
}

impl TreeFault {
    /// The class of the error (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Boolean(e) | Self::Joined { cause: e, .. } => e.kind(),
            Self::Operand(e) => e.kind(),
            Self::Copy(e) => e.kind(),
            Self::Unfinished(_) | Self::Unsound(_) | Self::Unbounded | Self::Empty => {
                ErrorKind::Refused
            }
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Boolean(e) | Self::Joined { cause: e, .. } => e.name(),
            Self::Operand(e) => e.name(),
            Self::Copy(e) => e.name(),
            Self::Unfinished(e) => e.name(),
            Self::Unsound(_) => "step_tree_unsound",
            Self::Unbounded => "step_tree_unbounded",
            Self::Empty => "step_tree_empty",
        }
    }
}

impl fmt::Display for TreeFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Boolean(e) => write!(f, "{e}"),
            Self::Joined { operations, cause } => write!(
                f,
                "one of the {operations} operations done together up to this one: {cause}"
            ),
            Self::Operand(e) => write!(f, "{e}"),
            Self::Copy(e) => write!(f, "the copy cannot be moved: {e}"),
            Self::Unfinished(e) => write!(f, "the copy is not valid: {e}"),
            Self::Unsound(n) => write!(f, "the body of its faces has {n} findings"),
            Self::Unbounded => f.write_str("a half space leaves what has no end"),
            Self::Empty => f.write_str("nothing is left of the solid"),
        }
    }
}

impl std::error::Error for TreeFault {}

impl From<P21Error> for BuildError {
    fn from(e: P21Error) -> Self {
        Self::Malformed(Box::new(e))
    }
}

/// Why an `EDGE_CURVE` with no curve (`$`) is not rebuilt where its faces meet
/// ([`BuildError::Curveless`]).
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Curveless {
    /// It closes on one vertex, or on two at one point: there are no two points to find the
    /// curve between.
    ClosesOnOneVertex,
    /// Other than two faces of the body use it: this many.
    Faces(usize),
    /// Its two faces' surfaces do not meet along it.
    Apart {
        /// The two faces.
        faces: [u64; 2],
        /// Why.
        why: Apart,
    },
}

impl Curveless {
    /// The class of the cause (01 §5): the intersector's own where it refused, else a
    /// refusal.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Apart {
                why: Apart::Intersector(e),
                ..
            } => e.kind(),
            _ => ErrorKind::Refused,
        }
    }
}

impl fmt::Display for Curveless {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ClosesOnOneVertex => f.write_str("an edge with no curve that closes on one vertex"),
            Self::Faces(0) => f.write_str("an edge with no curve that no face uses"),
            Self::Faces(1) => f.write_str(
                "an edge with no curve that only one face uses, so no curve can be found from its faces",
            ),
            Self::Faces(n) => write!(f, "an edge with no curve that {n} faces use"),
            Self::Apart { faces: [a, b], why } => write!(
                f,
                "an edge with no curve whose faces do not meet along it (faces #{a} and #{b}: {why})"
            ),
        }
    }
}

/// Why two faces' surfaces do not meet along an edge with no curve ([`Curveless::Apart`]).
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Apart {
    /// A vertex lies farther than the body's allowance off a face's surface.
    VertexOff {
        /// The face.
        face: u64,
        /// The vertex's distance from the surface, in millimetres.
        distance: f64,
    },
    /// A face's surface has no parameter box round the two vertices (a speed of zero, a pole,
    /// with the range open).
    NoBox {
        /// The face.
        face: u64,
    },
    /// The intersector refused the pair.
    Intersector(SsiError),
    /// No piece of where the surfaces meet runs through both vertices.
    NoPiece,
    /// The piece through both vertices is a whole closed curve on which they stand so nearly
    /// opposite that, each known only to the allowance, they do not tell which arc the edge is.
    EitherWay,
    /// The traced curve is proved only farther than the body's allowance from the surfaces:
    /// this far, in millimetres.
    Off(f64),
}

impl fmt::Display for Apart {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::VertexOff { face, distance } => write!(
                f,
                "a vertex lies {distance:e} mm off the surface of face #{face}"
            ),
            Self::NoBox { face } => write!(
                f,
                "the surface of face #{face} has no parameter box round the vertices"
            ),
            Self::Intersector(e) => write!(f, "the intersection: {e}"),
            Self::NoPiece => f.write_str("no piece of the intersection runs through both vertices"),
            Self::EitherWay => f.write_str(
                "the vertices stand opposite on a closed intersection curve, so either arc is the edge",
            ),
            Self::Off(d) => write!(f, "the traced curve lies {d:e} mm off the surfaces"),
        }
    }
}

/// Why a closed shell of a surface model was not read as a hollow ([`Note::ClosedShellWithin`]), or
/// a solid's void not found to be one ([`Note::VoidNotInside`]), or two of them not to go together
/// ([`Note::VoidsNotApart`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum HollowDoubt {
    /// It lies in a solid and faces outward, as a solid does; of two voids, in the other, and faces
    /// the other way, or the file has one of them both ways round
    /// ([`Note::RepeatedVoidLeftOut`]): it may be meant as material.
    FacesOutward,
    /// It lies in a shell that faces inward itself: which of the two is material is not said.
    AroundFacesInward,
    /// It lies in a shell whose own place is not told ([`Note::ClosedShellWithin`] names that one
    /// too, and [`Note::VoidNotInside`] a void): what it would be rests on what that one is. Of two
    /// voids that face the same way, also where what the inner one is rests on a third that faces
    /// the other way and is round it, crosses it or was not told to be clear of it.
    AroundUntold,
    /// It meets the other shell: it touches the solid's faces from inside, or the two cross. Two
    /// voids cross, or have faces that lie on each other in part.
    Meets,
    /// Two voids lie beside each other and touch. Each takes its own space from the solid, so the
    /// volume is right, but the wall between them has no thickness there. The Full check finds
    /// the place, unless it is an edge both have, which is made one ([`Note::CopiesJoined`]).
    Touches,
    /// It lies round the other shell: a void that holds the solid's outer shell.
    Around,
    /// Whether it lies in the other shell, or crosses it, was not settled.
    Open,
}

/// What the build changed in the file's data, besides the raises.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Note {
    /// The parameter map was expanded onto a rectangular knot grid. The local basis
    /// and its editable degrees of freedom have been lost, even on a recognized plane.
    LocalRefinementLost {
        /// The face.
        face: u64,
        /// The locally refined surface in the file.
        surface: u64,
        /// The numbers of control points in u and v on the common grid.
        grid: [usize; 2],
        /// Bound in mm on the change due to conversion rounding, before recognition.
        moved: f64,
    },
    /// A curve was expanded onto an ordinary knot vector, as a surface is for
    /// [`Note::LocalRefinementLost`].
    CurveRefinementLost {
        /// The edge that is on the curve, or the face whose surface is swept from it.
        user: u64,
        /// The locally refined curve in the file.
        curve: u64,
        /// The number of its control points now.
        points: usize,
        /// Bound in mm on the change due to conversion rounding.
        moved: f64,
    },
    /// The face's `same_sense` disagreed with its loops (its outer loop runs clockwise about
    /// the normal it names): the loops are kept and the normal taken from them. Or its loop
    /// passes both poles of its surface, and the faces beside it show that its bound is written
    /// the wrong way round: the bound is turned (row PF6038).
    TurnedFace {
        /// The face.
        face: u64,
    },
    /// The face's loop passes both poles of its surface, so it is one of the two faces between
    /// its two meridians, and the faces beside it contradict it without showing which: either
    /// fits the file with one mistake in it. The narrower was taken, which is not certain to be
    /// what was meant (row PF6038; at half a turn neither is narrower, and the loop is
    /// followed). A face the file does settle is a [`Note::TurnedFace`].
    NarrowerLune {
        /// The face.
        face: u64,
        /// Whether that turned the face over; else it is the face as written.
        turned: bool,
    },
    /// The edge's `same_sense` disagreed with its vertices on a curve that does not close:
    /// the vertices are kept and the edge runs the way they say.
    TurnedEdge {
        /// The `EDGE_CURVE`.
        edge: u64,
    },
    /// The edge is on a `TRIMMED_CURVE` of a closed curve, and the arc between its vertices that
    /// `same_sense` and `sense_agreement` name is not on the piece the trims cut: one of them is
    /// written wrong (row PF9324).
    TrimsDisagree {
        /// The `EDGE_CURVE`.
        edge: u64,
        /// Whether the edge is the other arc, the one the trims cut; else it is the one the
        /// senses name.
        other: bool,
    },
    /// The edge is on a `TRIMMED_CURVE` that runs against its closed basis, and where its trims
    /// cut cannot be read (row PF9324): the edge is the arc between its vertices that
    /// `same_sense` and `sense_agreement` name, not held against the trims.
    TrimsUnread {
        /// The `EDGE_CURVE`.
        edge: u64,
    },
    /// A straight edge (a line, or a B-spline whose control points lie on one line within
    /// the allowance) whose vertices both lie far off it: read as the segment between its
    /// vertices (the pin's "edges whose vertices lie off their curve read as the segment
    /// between them", #26236). Or an edge from the end of a curve that closes only within the
    /// allowance to its start, over the gap the curve leaves.
    SegmentBetweenVertices {
        /// The `EDGE_CURVE`.
        edge: u64,
    },
    /// Every face of the shell pointed into the volume: the certified volume sign turned
    /// them.
    TurnedShell {
        /// The shell.
        shell: u64,
    },
    /// The closed shell of a surface model may be a hollow, and nothing the file says tells it is:
    /// it was read as a solid of its own, as every closed shell of such a model is unless it is
    /// told to be a hollow. Where it lies in another shell the body holds the space twice, and is
    /// possibly a wrong body.
    ClosedShellWithin {
        /// The shell.
        shell: u64,
        /// The shell it lies in (the innermost), or the one it meets; `None` where that is open.
        around: Option<u64>,
        /// Why it was not read as a hollow.
        why: HollowDoubt,
    },
    /// Open shells of a surface model were taken together, as they share edges or had their gaps closed
    /// ([`ReadOptions::closing_gaps`](crate::ReadOptions::closing_gaps)), and have `edges` open edges
    /// still: they stay a surface and hold no material. Given too for one shell whose gaps were closed
    /// in part. A caller who expects a solid finds what is missing at the open edges
    /// ([`scx_stitch::open_edges`] of [`Built::body`]). Where they only lie on each other,
    /// [`ReadOptions::closing_gaps`](crate::ReadOptions::closing_gaps) joins them; where it was asked
    /// for, a face is missing, or is farther off than the accuracy the file states. Where the budget
    /// ended the search for an edge's partner, [`StitchReport::left`](scx_stitch::StitchReport::left)
    /// in [`Built::stitch`] has that edge, with the share it had.
    ShellsStayOpen {
        /// The first of the shells.
        shell: u64,
        /// How many shells they are.
        shells: usize,
        /// How many edges are open: as the file writes them, or after the gaps were closed.
        edges: usize,
    },
    /// Two open edges of a surface model lie on each other within the file's accuracy, and the file
    /// writes them as two. The faces were not joined there, as the file doesn't say that they meet, and
    /// the body stays a surface. To join them, read the file with
    /// [`ReadOptions::closing_gaps`](crate::ReadOptions::closing_gaps): faces of several shells that
    /// close then are a solid. Names the first two found, and there may be more. Not given where the
    /// search for them ran out of budget, nor where one edge lies on several.
    OpenEdgesMeet {
        /// One `EDGE_CURVE`.
        edge: u64,
        /// The other.
        with: u64,
    },
    /// Faces of a surface model close once their gaps are closed, and bound no solid: they enclose no
    /// volume, cross each other or hold another sheet, three or more of them meet at an edge, or one set
    /// of them lies in another and touches its wall or doesn't face as its hollow would. The body is the sheet of all its faces, joined.
    /// Its area and its faces can be used, its volume can't: a caller who needs a solid has to take out
    /// or turn the faces round `face` in the program that wrote the file. Where faces close as the file
    /// writes them and are a solid, they stay one, and the body is what it is without its gaps closed.
    ClosedNotSolid {
        /// The body.
        body: u64,
        /// A face of it where that was found; `None` where none is named.
        face: Option<u64>,
    },
    /// The face, on a sphere or a torus, was turned over ([`Note::TurnedFace`]) and then its shell
    /// ([`Note::TurnedShell`], or the stitch of a body sewn from its faces, which notes none), and
    /// a face that was not turned lies against the sense the file gives it. The file contradicts
    /// itself, and the body may hold the wrong side of the face, the cap cut off a ball for the
    /// ball: closed and sound, so no check finds it.
    FaceAndShellTurned {
        /// The face.
        face: u64,
    },
    /// The face, on a spindle torus, is by its one loop and its `same_sense` all the rest of its
    /// surface. With its `same_sense` turned it would be the patch in the loop, and nothing in the
    /// shell was found to tell which: another face may reach out of the surface where it cannot be
    /// seen past. It is read as written, and that is possibly a wrong body: closed and sound, so no
    /// check finds it (row PF10023). A face the file does settle has no note, or is a
    /// [`Note::TurnedFace`].
    RestUnsettled {
        /// The face.
        face: u64,
    },
    /// The file gives conflicting indications of the side of this rim. The imported face may put
    /// material on the opposite side from the one intended.
    ///
    /// The face is on a ball or a torus, where a rim bounds a face on either side. The faces beside it
    /// or further on in its shell do not agree on which is meant, and one side was taken: by how many
    /// of them say so, by whether the body would cross itself, or as the file writes it. None of that
    /// is proof. The other side was not built or checked, and no check of this body tells which was
    /// meant. Where nothing settles it the file is refused ([`Waits::Contradicted`]).
    SideInDoubt {
        /// The face.
        face: u64,
        /// A flat, cylinder or cone the doubt comes from: one beside the face that others
        /// contradict, or one that supports the other side, anywhere in the face's shell.
        beside: u64,
    },
    /// Loops of the face that touch at one vertex, written as bounds of their own, are one
    /// loop through the vertex twice (ISO 10303-42's form of such a face, and the kernel's).
    LoopsJoined {
        /// The face.
        face: u64,
    },
    /// Two `EDGE_CURVE`s, each used by two faces, are copies of one line where the body
    /// touches itself (each side of the touch written with an edge of its own): they are one
    /// edge of four fins in radial order (row PF2257, [`scx_stitch::join_touching`]), listed
    /// in [`Built::edges`] for both.
    CopiesJoined {
        /// The `EDGE_CURVE` kept, then the copy joined into it.
        edges: [u64; 2],
    },
    /// An `EDGE_CURVE` of a sheet that more than two face uses share (sheets standing on one
    /// edge, a non-manifold edge of an open body): the first two uses keep it and each
    /// further use runs on a copy of its own, the same curve between the same vertices, a
    /// boundary edge of the sheet (row PF3094, the pin's `split_touching`). The copies are
    /// listed in [`Built::edges`] under the same entity.
    SheetEdgeCopied {
        /// The `EDGE_CURVE`.
        edge: u64,
        /// How many face uses it had.
        uses: usize,
    },
    /// An open shell (an `OPEN_SHELL` or a sheet's `CONNECTED_FACE_SET`) whose faces share no
    /// vertex with the rest fell into `pieces` sheet bodies, one per connected face set, as
    /// ISO 10303-42 asks a face set to be connected (row PF3207, PF3814). Nothing is refused
    /// and the body stays as built. `within_uncertainty`: the pieces' vertices lie within the
    /// file's stated uncertainty of one another, so they are likely one sheet written with
    /// gaps, and [`ReadOptions::close_gaps`](crate::ReadOptions::close_gaps) sews them.
    SheetSplit {
        /// The shell's entity.
        shell: u64,
        /// How many sheet bodies it fell into.
        pieces: usize,
        /// Whether the gaps between the pieces are within the file's stated uncertainty.
        within_uncertainty: bool,
    },
    /// A shell the file calls closed (a `CLOSED_SHELL`) whose faces do not close, in a body
    /// that lists no open shell: it is read as the sheet it is, its open edges left open
    /// (row PF3026, the pin's `OpenBody` issue, "imported as an open body (the shell is not
    /// closed)", kernel `step_in/mod.rs`). A body the file declares a surface (an
    /// `OPEN_SHELL`, or a surface model listing one) is open by definition and is not noted,
    /// nor is a body read as surfaces after a refusal ([`Note::ImportedAsSurfaces`])
    /// or kept as a sheet of exterior voids ([`Note::ExteriorVoidsKept`]).
    ClosedShellOpen {
        /// The shell.
        shell: u64,
    },
    /// The face's spline patch ended a little short of its edges: it is continued past its
    /// knot range by its end pieces' own polynomials (the same surface on the old range) to
    /// put them on it.
    PatchContinued {
        /// The face.
        face: u64,
    },
    /// Under [`ProvedTo::Source`](crate::ProvedTo) the body has a feature (an edge, or a
    /// strip between two circles) under twice its stated uncertainty, which that uncertainty
    /// cannot tell apart: its gaps are proved to a quarter of that feature instead (the pin's
    /// `feature_tolerance`, PF2387).
    ProvedFinerThanStated {
        /// The body's allowance (mm): its stated uncertainty, never below the zone.
        stated: f64,
        /// The smallest feature (mm).
        smallest: f64,
        /// What its gaps are proved to (mm).
        proved_to: f64,
    },
    /// The face's B-spline surface repeats `count` knots `degree + 1` times inside its domain
    /// (breaks, a Bézier chain written with full multiplicity): each is joined, the two control
    /// lines either side made their mean and one knot copy dropped, so the surface is C0 there.
    /// `moved` (mm) bounds the move: zero where the lines were one, else within the body's
    /// allowance and also in the face's deviation ([`Note::Recognized`]). A break whose lines
    /// lie farther apart is a real jump, refused (PF1637).
    KnotsJoined {
        /// The face.
        face: u64,
        /// The breaks joined.
        count: usize,
        /// The bound on the move, mm.
        moved: f64,
    },
    /// The face's surface was written as another kind and is built as the quadric it is
    /// within the resolution, whatever the file's accuracy ([`Built::recognized`] holds the surface).
    Recognized {
        /// The face.
        face: u64,
        /// The proved deviation, mm.
        deviation: f64,
    },
    /// The edge's curve lies off the face, within its reach and the zone, and its pcurve is
    /// the closed form of its nearest-point projection (a line or conic on an analytic
    /// surface: on a plane the exact projection, on a cylinder the nearest ruling to a line
    /// along it). No fit is made. The pcurve's image is within `bound` (mm, certified) of the
    /// edge's curve, the search's bracket up to [`scx_brep::PROJECTED_GAP_WIDTH`] of the zone
    /// wide. An opened mouth's edges stand the zone off the plane (PF2887).
    Projected {
        /// The face.
        face: u64,
        /// The `EDGE_CURVE`.
        edge: u64,
        /// The projection's certified gap, mm.
        bound: f64,
    },
    /// The edge has no exact pcurve on the face: the step-5 fitter fitted one, whose image
    /// is within `bound` (mm) of the edge's curve, certified where `proved`, else the
    /// largest certified span gap when the search's cap ended it (recorded `Unproven` on
    /// the use).
    Fitted {
        /// The face.
        face: u64,
        /// The `EDGE_CURVE`.
        edge: u64,
        /// The fit's gap, mm.
        bound: f64,
        /// Whether every span came within the aim.
        proved: bool,
    },
    /// The edge's pcurve on the face ran a hair past a closed direction's seam, beside uses
    /// that end on it: its control points past the seam were put on it (the pin's
    /// `onto_seam`), and its image is within `bound` (mm, certified; `None` within the zone)
    /// of the edge's curve.
    OntoSeam {
        /// The face.
        face: u64,
        /// The `EDGE_CURVE`.
        edge: u64,
        /// The moved pcurve's certified gap, mm.
        bound: Option<f64>,
    },
    /// A B-spline the body was read from lists control points nothing uses: its end knot is
    /// written degree + 2 times, one more than ISO 10303-42 allows, so the outermost point (a
    /// surface's outermost row) acts nowhere. The spline is the same one without them
    /// ([`Reader::unused_points`](scx_p21::part42::read::Reader::unused_points)).
    UnusedControlPoints {
        /// The B-spline curve or surface.
        entity: u64,
        /// How many control points were left out.
        count: usize,
    },
    /// A pcurve or a surface that an edge's curve lists as its associated geometry does not read:
    /// it is not in the file, or it or what it lies on is bad or of a kind not read here. Nothing
    /// of the body rests on it: the edge runs where its curve in space says, and the build makes
    /// its own pcurves. Each once, by its own number, also where the curve prefers it
    /// (`PCURVE_S1`, `PCURVE_S2`), and where it lies on the surface of a face left out
    /// ([`Built::surfaces`]). Not said of one on a locally refined surface
    /// ([`Reader::unread_associated`](scx_p21::part42::read::Reader::unread_associated)).
    AssociatedUnread {
        /// The `PCURVE` or surface.
        entity: u64,
    },
    /// The edge's two `VERTEX_POINT`s are written at one point (their coordinates equal): the
    /// edge is closed, and both are its one vertex, under the lower entity number (the pin's
    /// `at_one_point`, as when the file writes that vertex once). A full circle or a closed
    /// spline so written is the whole curve.
    EndsJoined {
        /// The `EDGE_CURVE`.
        edge: u64,
        /// Its two `VERTEX_POINT`s, as the file lists them.
        vertices: [u64; 2],
    },
    /// Where one use of a loop ends and the next starts, two `VERTEX_POINT`s are written at
    /// one point (their coordinates equal), and that point is a side of the face's B-spline
    /// surface whose control points the file writes as one point: the loop's side there has
    /// no length and is not written, so the two are one vertex, under the lower entity number,
    /// and the loop is closed across that side by the surface's record (PF3204, SolidCraft
    /// #14406). Two vertices at one point anywhere else stay two.
    JoinedAtPole {
        /// The face.
        face: u64,
        /// The two `VERTEX_POINT`s: the end of one use, the start of the next.
        vertices: [u64; 2],
    },
    /// The edge's certified length is below the body's shortest edge, the document's zone less the
    /// rounding of its ends' coordinates (one of exactly the zone stays): it is no edge at the
    /// document's resolution, its two `VERTEX_POINT`s are one vertex, under the lower entity number, and
    /// no loop uses it. A document whose resolution is as fine as the file's keeps it. Or the
    /// edge is on a `LINE` and both its ends are at one point (one `VERTEX_POINT`, or two with
    /// equal coordinates): it has no length in any document. Such an edge that goes with a face
    /// left out ([`Self::SliverDropped`]) is noted where another face's loop has it at another
    /// corner, or with an orientation that cannot be read: the file is wrong there.
    ///
    /// Also a side of a `POLY_LOOP` thinner than the document's resolution, whatever accuracy the
    /// file states: its two points are one corner, under the lower entity number, in every face.
    EdgeCollapsed {
        /// The `EDGE_CURVE`, or the first `POLY_LOOP` with the side.
        edge: u64,
        /// Its two `VERTEX_POINT`s, as the file lists them (the same twice where it lists one), or
        /// the side's two `CARTESIAN_POINT`s, the lower entity number first.
        vertices: [u64; 2],
    },
    /// With gaps closed: two vertices of a face within the allowance of each other cut a closed curve
    /// into two pieces, and which of them is no edge is not proved (one at most twice as long as the
    /// two are apart, and the other not). Made one, an edge between them would be the whole curve, so
    /// they stay two, and their edges stay as the file trims them.
    EndsKeptApart {
        /// The first `EDGE_CURVE` between them, by entity number.
        edge: u64,
        /// Its two `VERTEX_POINT`s, the lower entity number first.
        vertices: [u64; 2],
        /// How far apart they are (mm). The faces are sewn at no more than half of it, so a gap
        /// wider than that stays open.
        apart: f64,
    },
    /// The edge's certified length is no more than the accuracy its certified gap from its
    /// faces records (row PF2030): it is no edge at that accuracy (a body's finish refuses an
    /// edge no longer than its reach), so, as [`Note::EdgeCollapsed`] at the zone, its two
    /// `VERTEX_POINT`s are one vertex, under the lower entity number, and no loop uses it.
    /// The edges that ended at the other vertex end at that one, their accuracies measured
    /// there. The pin keeps such an edge at its tolerance, its check fails the part, and its
    /// heal squeezes the edge (`heal_tolerance_defects`: "edges shorter than their tolerance
    /// collapsed").
    CollapsedWithinAccuracy {
        /// The `EDGE_CURVE`.
        edge: u64,
        /// Its two `VERTEX_POINT`s, the one kept first.
        vertices: [u64; 2],
        /// The accuracy its gap recorded, mm.
        accuracy: f64,
    },
    /// The axis a solid of revolution (a `REVOLVED_AREA_SOLID`, ...) turns its area about is a
    /// little off the area's plane, as rounded coordinates put it: it was moved into the plane.
    /// Said where that can move a point of the solid by more than the document's zone.
    AxisIntoPlane {
        /// The solid.
        solid: u64,
        /// The most a point of the solid is moved by it, mm.
        by: f64,
    },
    /// The angle of a solid of revolution is a little off a whole turn, as a rounded degree puts
    /// it: the solid is the whole turn, with no slit. Said where the slit, or the overlap, would
    /// be wider than the document's zone.
    TurnClosed {
        /// The solid.
        solid: u64,
        /// The angle the file gives, in radians.
        written: f64,
        /// The widest that slit would be, mm.
        by: f64,
    },
    /// The area of a solid of revolution meets its axis at a point alone, as a triangle turned
    /// about its corner: two cones, or the two sides of a ring with no hole, meet there at one
    /// point. The solid is as the file says it and touches itself there, which its check finds
    /// too (`vertex_not_manifold`). One each point.
    PinchedOnAxis {
        /// The solid.
        solid: u64,
        /// Where, mm.
        at: Point3,
    },
    /// The import check left something of a solid by its faces undecided that an operation or a copy
    /// was done on: it is not known to be sound, nor is what was made of it. For a body of its own
    /// that is in [`Built::findings`].
    OperandUndecided {
        /// The solid by faces.
        solid: u64,
        /// How many checks were left so.
        checks: usize,
    },
    /// What a disc (`SWEPT_DISK_SOLID`) is swept along is a little off what it can be, as rounded
    /// numbers put it, and is moved there: a parameter to the end of the curve, or to where the
    /// circle is whole; and what follows a joint to go on where, and the way, what is before it ends.
    /// Said where that is farther than the document's zone. For a fitted wall this always
    /// includes the bound on the distance from the fitted wall to the true swept wall.
    DirectrixMoved {
        /// The solid.
        solid: u64,
        /// How far, mm: what each of those moves the farthest point of the solid, all together. No
        /// more than the larger of the uncertainty that the file states and the document's zone; 1e-3
        /// where it states none. A spline that is taken for an arc is asked at its ends and knots
        /// alone how it leans from that, and may stand off it by the zone between them, which is not
        /// in this.
        by: f64,
    },
    /// The face is narrower than the document's zone (a sliver, the pin's `slivers`): it is
    /// left out, its short edges' vertices made one and each pair of its long edges, certified
    /// within the zone of each other, made one edge, so the faces either side of it meet. Where
    /// one of its long edges runs along all the others, one after another, that edge is left out
    /// and they stand for it.
    SliverDropped {
        /// The face.
        face: u64,
        /// The pairs of long edges made one (none for a face of short edges alone), or the
        /// edges that stand for the one they run along.
        pairs: usize,
    },
    /// The face between these two was left out as narrower than the document's zone, and they meet
    /// there on one side of an edge. Whether they lie on each other, which would leave nothing
    /// between them ([`BuildError::Folded`]), was not settled: there is no proof either way
    /// within the work set aside for the question. Check the body.
    MayLieTogether {
        /// The one of the lower entity number.
        face: u64,
        /// The other.
        beside: u64,
    },
    /// The face is two edges between the same two vertices that run alongside each other
    /// within the file's allowance (a lens wider than the zone, which the body's check finds
    /// as two edges within their accuracies of each other): it is left out and the two made
    /// one, the edge kept the one nearer the face across the other (the pin's
    /// `collapse_coincident_pairs`, counted in its "faces between two edges that lie within
    /// ... of each other left out").
    LensDropped {
        /// The face.
        face: u64,
        /// The `EDGE_CURVE` kept.
        kept: u64,
        /// The `EDGE_CURVE` made one with it.
        gone: u64,
    },
    /// A slit (a loop out along edges and back, its edges this face's alone) on a face beside
    /// other loops was left out with the vertices only it used: it encloses nothing (the pin's
    /// `drop_inner_slits`, counted in its "slits of no area left out of the faces they lie in",
    /// a branched one since #37222). On a sphere it is not the sphere's seam, and it first said
    /// which side of the other loops the face is (`complete_sphere_round_slit`; row PF5714).
    SlitDropped {
        /// The face.
        face: u64,
        /// The number of edges left out.
        edges: usize,
    },
    /// A slit the file marks as a sphere face's outer bound, beside other loops, is no clear
    /// seam: not one half meridian between the sphere's poles, or one another loop of the
    /// face crosses. It encloses nothing, so it lost the mark and was read as an inner slit
    /// (the pin leaves such a mark; row PF5714).
    SeamMarkLeft {
        /// The face.
        face: u64,
    },
    /// The face is a wall no wider than the file's allowance (the pin's
    /// `drop_hairpin_faces`, solidcore#3292): one loop whose two open edges are one curve over
    /// one interval between the same two vertices, one of them at least used by another loop,
    /// its other edges closed and proved within the allowance of their vertex. It is left out, its closed edges left out of every other
    /// loop, and its two sides made one edge (counted in the pin's "walls no wider than ...
    /// left out").
    HairpinDropped {
        /// The face.
        face: u64,
        /// The `EDGE_CURVE` kept.
        kept: u64,
        /// The `EDGE_CURVE` made one with it.
        gone: u64,
    },
    /// The face is bounded by nothing but the closed ends of walls left out
    /// ([`Note::HairpinDropped`]): the cap inside an outline's excursion, no wider than the
    /// allowance either. It is left out.
    HairpinCapDropped {
        /// The face.
        face: u64,
    },
    /// The `EDGE_CURVE` names no curve (`$`, as some exporters write an edge between two
    /// faces): its curve is where its two faces' surfaces meet, found by the intersector (the
    /// pin's `Builder::curve_from_faces`, counted in its "edges with no curve rebuilt from
    /// their faces' intersection").
    CurveFromFaces {
        /// The `EDGE_CURVE`.
        edge: u64,
        /// The two faces.
        faces: [u64; 2],
    },
    /// The face's loops wind round its closed surface more than twice (both lands of a grooved
    /// shaft as one cylinder face with four rims): it is one face per band between a pair of
    /// rims (or cap round a pole), each with its windows and points, all under the face's key
    /// (the pin's `split_multi_band`, counted in its "faces on a periodic surface with several
    /// bands split").
    BandsSplit {
        /// The face.
        face: u64,
        /// The faces it is split into.
        bands: usize,
    },
    /// The face is a band whose two rims the file gave running the same way round its surface,
    /// apart from each other: the upper rim (or, for a band below both, the lower) is turned
    /// (the pin's `cone_band_rims` and `band_rims`, counted in its "inner loops turned").
    RimTurned {
        /// The face.
        face: u64,
    },
    /// An inner bound of the face, its outer bound marked, ran the way the outer one runs
    /// (its `FACE_BOUND` orientation wrong: alone it bounds a region in uv): it is run the
    /// other way, its uses and their curves the same (the pin's `face_pcurves`, its "inner
    /// loops written the way their outer loop runs turned round", row PF5811).
    InnerLoopTurned {
        /// The face.
        face: u64,
    },
    /// The face is a shallow step's floor whose walls the file leaves out, bounding it by the
    /// edges of the face above it, which lie past what any raise covers off it: each wall is
    /// built again along the floor's normal and the floor takes the edges moved onto it (the
    /// pin's `rebuild_missing_walls`, counted in its "walls of steps ... built again").
    WallsRebuilt {
        /// The floor.
        face: u64,
        /// The walls built.
        walls: usize,
        /// The highest wall, mm.
        highest: f64,
    },
    /// The void encloses no volume: its faces all lie on planes and its bounds within the
    /// body's allowance of one plane (a flat sheet written on both sides, as mesh converters
    /// write a cavity of no thickness). It bounds no material and is left out (the pin's
    /// `drop_flat_voids`, #15018).
    FlatVoidLeftOut {
        /// The void's shell.
        shell: u64,
    },
    /// The void lies wholly outside the solid it is listed for: neither shell is in the other, and
    /// they keep clear of each other. It bounds no hollow of it and is left out.
    OutsideVoidLeftOut {
        /// The void's shell.
        shell: u64,
    },
    /// The void is not one the solid can have, or was not told to be: it is kept as the file has it,
    /// and its volume taken from the solid's, so this is possibly a wrong body. A void whose place
    /// was not asked for want of budget is counted in [`Note::VoidsNotPlaced`] instead.
    VoidNotInside {
        /// The void's shell.
        shell: u64,
        /// The outer shell it was held against.
        outer: u64,
        /// What is wrong with it: [`HollowDoubt::Meets`], [`HollowDoubt::Around`] or
        /// [`HollowDoubt::Open`].
        why: HollowDoubt,
    },
    /// The void has the faces of one listed before it: the same void, listed again. It counts once,
    /// and this one is left out. Where the file has it both ways round, which way it faces is not
    /// said: no void is left out for lying in it, nor it for lying in another
    /// ([`HollowDoubt::FacesOutward`]).
    RepeatedVoidLeftOut {
        /// The void's shell.
        shell: u64,
        /// The shell of the first one, the same number where the file lists one shell twice. It
        /// stands for both: kept, unless a note of its own leaves it out.
        first: u64,
        /// Whether this one faces the other way than the first, or a face of it does.
        turned: bool,
    },
    /// The void lies wholly in the space of another void of the solid, facing the way that one does,
    /// and no void that faces the other way is round it or meets it: that space is empty already, and
    /// it is left out.
    VoidInVoidLeftOut {
        /// The void's shell.
        shell: u64,
        /// The shell of the void it lies in.
        around: u64,
    },
    /// Two voids of the solid are not apart from each other, or were not told to be. They are kept as
    /// the file has them, and a space that lies in both is taken from the solid's volume twice: but
    /// for [`HollowDoubt::Touches`], this is possibly a wrong body.
    VoidsNotApart {
        /// The one void's shell, the inner one where one lies in the other.
        shell: u64,
        /// The other's.
        other: u64,
        /// What is wrong with them: [`HollowDoubt::Touches`], [`HollowDoubt::Meets`],
        /// [`HollowDoubt::FacesOutward`], [`HollowDoubt::AroundUntold`] or [`HollowDoubt::Open`].
        why: HollowDoubt,
    },
    /// The part of the budget set aside for asking whether the solid's voids lie in it, and apart
    /// from each other, did not suffice to place all of them. The rest are kept as the file has
    /// them, and one that lies outside the solid takes its volume from the solid's, a space in two
    /// of them twice: possibly a wrong body. More budget can place more.
    VoidsNotPlaced {
        /// The solid's outer shell.
        outer: u64,
        /// How many of its voids were not placed, to the solid or to another of them.
        voids: usize,
    },
    /// The solid was closed by its gaps ([`build_closing_gaps`](crate::build_closing_gaps)), and
    /// whether its voids lie in it, and in no other void, was not asked: a solid sewn from its faces
    /// does not get that check, on any budget. A void in the solid and in no other is one all the
    /// same. One that lies outside the solid or in another void became a solid of its own, which
    /// adds its volume: the body then has more than one solid region, and is possibly wrong.
    VoidsNotHeld {
        /// The solid's outer shell.
        outer: u64,
        /// How many voids it has.
        voids: usize,
    },
    /// The solid's voids are triangles each written twice, and some reach outside its outer
    /// shell, so they bound no cavity: the body is a sheet of the outer shell's triangles and
    /// one copy of each of the outside voids' triangles, each a face on edges and vertices of
    /// its own (the file does not say how they join; the pin's `exterior_void_facets`).
    ExteriorVoidsKept {
        /// The body.
        body: u64,
        /// The faces kept.
        faces: usize,
    },
    /// The body's solid was refused and it is a sheet of the faces that build alone, sewn
    /// ([`build_as_surfaces`](crate::build_as_surfaces)); [`Built::surfaces`] holds the
    /// refusal and the faces left out.
    ImportedAsSurfaces {
        /// The body.
        body: u64,
        /// The faces refused alone and left out.
        left_out: usize,
    },
    /// The gaps of an open surface model could not be closed: it is the sheet as the file wrote it,
    /// its faces not joined. [`Built::unsewn`] holds why. A sewing that was stopped or whose budget
    /// ran out is never told so: the body is refused, as [`BuildError::Cancelled`] or
    /// [`BuildError::Exhausted`].
    NotSewn {
        /// The body.
        body: u64,
        /// The face the refusal is at; `None` where it names none.
        face: Option<u64>,
    },
    /// A raise past `MAX_ACCURACY_RATIO` of the resolution: made, but the entity is
    /// coarser than the kernel's accuracy policy keeps.
    PastRatio {
        /// The edge or vertex.
        entity: u64,
        /// The accuracy over the resolution's zone.
        ratio: f64,
    },
    /// An edge of a solid lies off its faces by more than a thousandth of the body's size, and at
    /// most a fiftieth: the solid is built, that gap the edge's accuracy
    /// ([`Built::raised`]). Its volume is known only to about the gap times the area of the faces
    /// off their edges. One each such edge, beside a [`Self::PastRatio`] where the gap is past that
    /// ratio too.
    WideGap {
        /// The `EDGE_CURVE`.
        edge: u64,
        /// The certified gap's upper bound, in millimetres.
        gap: f64,
        /// The body's box diagonal, in millimetres.
        size: f64,
    },
    /// A hollow of the solid touches the wall it lies in, over an area, in a line or in a point,
    /// within the contact tolerance, so a gap smaller than that counts too: it is open to the outside
    /// there and the wall has no thickness. The faces were sewn ([`Built::stitch`]) and the hollow
    /// kept as the file has it; the volume is right. A stitch or a Boolean of the caller's makes no
    /// such body. One each such hollow; the import's report says
    /// it too ([`ImportWarning::HollowOnWall`]), as do the body's
    /// [`warnings`](scx_brep::op::Outcome::warnings) where [`Built::faces`] has both faces: not of
    /// a body the file makes of others, which may have lost the hollow again.
    HollowOnWall {
        /// A face of the hollow that touches; `None` where no face of the file is known for it.
        face: Option<u64>,
        /// The wall's face it touches there, as above.
        wall: Option<u64>,
    },
    /// The import check found faults and the import-time heal ([`ReadOptions::heal`]) left
    /// fewer: the body is the healed one.
    ///
    /// [`ReadOptions::heal`]: crate::ReadOptions::heal
    Healed {
        /// The findings before.
        before: usize,
        /// The findings after.
        after: usize,
    },
    /// The import check found faults, and the curve-cusp heal (PF2083, run on the shape
    /// tests' findings of the faulty import, PF2127) left fewer shape failures on the edges it
    /// touched and no new finding: the body is the cusp-healed one.
    CuspsHealed {
        /// The shape failures on the touched edges before.
        before: usize,
        /// The shape failures on them after.
        after: usize,
    },
}

/// A face whose surface the build stated as another kind than the file wrote it (74 §38).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Recognition {
    /// The face entity.
    pub face: u64,
    /// The surface entity the file wrote.
    pub surface: u64,
    /// The surface the face is built on.
    pub built_on: Surface,
    /// A proved upper bound of the distance from every point of the file's surface over the
    /// face's extent (the surface's whole domain for a B-spline) to `built_on`. The edges'
    /// certified gaps are against `built_on`; this is the face's fidelity to the file.
    pub deviation: Length,
}

impl Recognition {
    /// The record of `face` built on `built_on` where the source wrote `surface`, within
    /// `deviation`: for another front end feeding [`crate::assemble`] its own recognitions.
    pub fn new(face: u64, surface: u64, built_on: Surface, deviation: Length) -> Self {
        Self {
            face,
            surface,
            built_on,
            deviation,
        }
    }
}

/// What [`build_bodies`](crate::build_bodies) makes of one body of the read.
#[derive(Debug)]
pub struct BuiltBodies<'a> {
    /// Each body, planned, and what was built of it: the body asked for, or one for each closed
    /// shell that touches the others, in the order of the model's list.
    pub bodies: Vec<(Cow<'a, ImportedBody>, Result<Built, BuildError>)>,
    /// Where there are several, [`ImportWarning::ClosedShellsApart`], as they may hold the same
    /// space twice, and a [`ImportWarning::ShellLeftOut`] for each shell that is in none.
    pub warnings: Vec<ImportWarning>,
}

impl<'a> BuiltBodies<'a> {
    pub(crate) fn one(body: &'a ImportedBody, made: Result<Built, BuildError>) -> Self {
        Self {
            bodies: vec![(Cow::Borrowed(body), made)],
            warnings: Vec::new(),
        }
    }
}

/// One body built.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Built {
    /// The body entity.
    pub entity: u64,
    /// Its number, that of the [`ImportedBody`](crate::ImportedBody) it is built from.
    pub number: usize,
    /// Its name.
    pub name: String,
    /// A solid or a sheet, as built: a surface model whose shells all close is a solid (rows
    /// PF3605 and PF3606; [`ImportedBody::kind`](crate::ImportedBody) is what the file states).
    pub kind: SolidOrSheet,
    /// The body.
    pub body: Brep,
    /// The primitive or sweep the file gives the body by, or the last operation or copy; `None` for
    /// one given by its faces, and for one the import-time
    /// heal changed ([`Note::Healed`], [`Note::CuspsHealed`]).
    ///
    /// The body is of these sizes, and in this place in its part, but for what
    /// [`notes`](Self::notes) say was moved. Where the part is in the world, and at what scale,
    /// [`ProductTree::placements_of`](crate::ProductTree::placements_of) says of
    /// [`entity`](Self::entity). It is what was read: a later edit of the body does not change it.
    pub source_solid: Option<Box<SourceSolid>>,
    /// The faces built on a quadric the file wrote as another kind, with the proved
    /// deviation, in the file's order.
    pub recognized: Vec<Recognition>,
    /// The accuracies raised to enclosed gaps, in entity order.
    pub raised: Vec<Raise>,
    /// What else the build changed in the file's data.
    pub notes: Vec<Note>,
    /// The import check's findings: a body with findings is still given.
    pub findings: Findings,
    /// Each face entity and its face, in the file's order.
    pub faces: Vec<(u64, FaceId)>,
    /// Each source edge copy considered for sewing, then changes to edges in accepted
    /// repairs, in step order. A split has one entry for each piece.
    pub edge_repairs: Vec<crate::EdgeRepair>,
    /// Each `EDGE_CURVE` and its edge, in the order first used.
    pub edges: Vec<(u64, EdgeId)>,
    /// Each `VERTEX_POINT` and its vertex, in the order first used.
    pub vertices: Vec<(u64, VertexId)>,
    /// What closing gaps joined, cut and left (SP4); `None` for a body built as the file
    /// wrote it. Whether the voids of a solid so closed are voids of it was not asked
    /// ([`Note::VoidsNotHeld`]). A stitched body's [`edges`](Built::edges) and [`vertices`](Built::vertices)
    /// list each file entity once for every entity of the body that stands for it: each
    /// face was built on its own, so an entity two faces share has one copy per face, and
    /// the stitch merged the copies (the survivor is listed for each file entity it took
    /// in) or cut one (every piece is listed).
    pub stitch: Option<StitchReport>,
    /// The body's solid was refused and it is a sheet of its faces instead
    /// ([`ReadOptions::surfaces_of_refused`](crate::ReadOptions::surfaces_of_refused),
    /// [`build_as_surfaces`](crate::build_as_surfaces)); `None` for a body built as the file
    /// wrote it.
    pub surfaces: Option<AsSurfaces>,
    /// Why the gaps of an open surface model could not be closed
    /// ([`ReadOptions::closing_gaps`](crate::ReadOptions::closing_gaps)): the body is the sheet as the
    /// file wrote it, with a [`Note::NotSewn`] that names the face. `None` where they were closed, and
    /// where that wasn't asked. Never a stop or a budget that ran out: those refuse the body.
    pub unsewn: Option<Box<BuildError>>,
    /// The face before each one whose number is unused ([`Self::face_numbers`]), `None` for the
    /// first of the body: in the order of the ids.
    pub(crate) unused_numbers: Vec<Option<FaceId>>,
    /// Whether a rule that came after 0.8.0 had a part in the body.
    pub(crate) read_since_0_8: bool,
    /// Whether a curve or surface asked for was nested past the reader's limit.
    pub(crate) met_nesting_limit: bool,
    /// Which faces 0.8.0 numbered ([`Self::face_of_0_8`]).
    pub(crate) old_faces: OldFaces,
    /// Where the body stands in the file's lists: its numbers, and the rule they are given by.
    pub source: Arc<BodySource>,
    /// The face the file lists that each face came of ([`Self::source_faces`]): one for each it has
    /// a share of.
    pub(crate) origins: Vec<FaceOrigin>,
    /// The places of the listed faces the import-time heal changed.
    pub(crate) healed: BTreeSet<usize>,
}

impl Built {
    /// The number of each face of [`body`](Self::body), in the order of [`Brep::faces`], by the
    /// rule of [`source`](Self::source): for a caller that keeps a face by its number.
    /// [`faces`](Self::faces) says which entity of the file each face is.
    ///
    /// Under [`Numbering::File`] it is the face's place in the lists of the file's solid or surface
    /// model, the shells in their order and the faces of each in its order. A face left out, or one
    /// that does not read, leaves its number unused, and a face listed again is counted again.
    /// Faces made one have the lowest of their numbers. The pieces of a split face, and walls added
    /// beside one, are numbered past all of these, so that no other face's number depends on them,
    /// nor that of a piece on how another face is split; the split face's own number is then
    /// unused. [`source_faces`](Self::source_faces) says what became of each face the file lists,
    /// and [`find_face`](Self::find_face) of a number saved. A solid the file gives by its
    /// construction has no lists: its faces are numbered as they come, and another version may
    /// number them otherwise.
    ///
    /// Under [`Numbering::V0_8`] it is its place in that order, counting also the faces that were
    /// left out as one edge and a chain of others along it ([`Note::SliverDropped`]) where 0.8.0 had
    /// them in the body, and those of a void outside its solid ([`Note::OutsideVoidLeftOut`]). Such a
    /// face leaves its number unused, so the faces after it have the numbers they had in 0.8.0. Not counted are the ones 0.8.0 did not have either: in a sewn body
    /// ([`stitch`](Self::stitch)), one with no area at all, and the faces left out by the other
    /// rules. Without an unused number these are 0, 1, 2 and so on. Nothing is said of the numbers
    /// of other versions.
    ///
    /// Some bodies that 0.8.0 refused, and could give as a sheet ([`surfaces`](Self::surfaces)) of
    /// those of their faces that it could build, are read whole now:
    ///
    /// * one with an edge a wide gap off its faces ([`Note::WideGap`]);
    /// * one with a cone placed from past its apex;
    /// * one with a `FACE` of polygons, which names no surface, beside other faces;
    /// * one with a face of no area between an edge and a chain;
    /// * one with an edge over the gap of a curve that closes only within the allowance;
    /// * one with a wall of no width along a spline that closes on itself; or
    /// * one with a face on a scaled `SURFACE_REPLICA`, whose parent is read within another
    ///   accuracy.
    ///
    /// Closed shells of one model that touch were one body, and are a body each.
    ///
    /// In all of these each face 0.8.0 gave has its number, and the others come after all of them. So
    /// it is with a body that is surfaces now. A number is unused where its face is not found again.
    /// Where it is not known which faces 0.8.0 gave, no face has a number below 1,073,741,824, so that
    /// a saved one names none.
    /// [`face_of_0_8`](Self::face_of_0_8) says which it is.
    #[must_use]
    pub fn face_numbers(&self) -> Vec<usize> {
        match self.source.numbering() {
            Numbering::File => self.numbers_by_file(),
            Numbering::V0_8 => self.numbers_of_0_8(),
        }
    }

    /// The face that 0.8.0 gave the number `number`, under [`Numbering::V0_8`]; `None` under
    /// [`Numbering::File`], where [`find_face`](Self::find_face) answers.
    ///
    /// `number` has to be one that 0.8.0 gave a face of this body, read from the same file with the
    /// same import settings ([`ReadOptions`](crate::ReadOptions), but for the numbering, and the
    /// document's and the operation's settings). Whether it was cannot be seen from it: a made-up
    /// number may name a face too. The numbers that [`face_numbers`](Self::face_numbers) gives to faces
    /// 0.8.0 did not have name none here.
    ///
    /// Only [`OldFace::Face`] is the face saved: for every other answer let the user pick again, and
    /// don't take the next face or ask under another rule.
    ///
    /// Where 0.8.0 did not build the body as this version does, its faces are those the reader's rules of
    /// 0.8.0 give. A change to the kernel below the reader is not seen.
    #[must_use]
    pub fn face_of_0_8(&self, number: usize) -> Option<OldFace> {
        if self.source.numbering() != Numbering::V0_8 {
            return None;
        }
        let left_out = OldFace::Unresolved(Unresolved::LeftOut);
        Some(match &self.old_faces {
            OldFaces::Counted if number < self.body.faces().len() + self.unused_numbers.len() => {
                let mut numbered = self.body.faces().zip(self.counted());
                let face = numbered.find(|(_, n)| *n == number);
                face.map_or(left_out, |(face, _)| OldFace::Face(face.id()))
            }
            OldFaces::Unknown(why) if number < NOT_OF_0_8 => OldFace::Unresolved(why.clone()),
            OldFaces::Given { count, faces } if number < *count => {
                faces.get(&number).cloned().unwrap_or(left_out)
            }
            _ => OldFace::None,
        })
    }

    /// [`face_numbers`](Self::face_numbers) under [`Numbering::V0_8`].
    fn numbers_of_0_8(&self) -> Vec<usize> {
        let (of, first) = match &self.old_faces {
            OldFaces::Counted => return self.counted(),
            OldFaces::Unknown(_) => (BTreeMap::new(), NOT_OF_0_8),
            OldFaces::Given { count, faces } => {
                let of = faces.iter().filter_map(|(&number, f)| match f {
                    OldFace::Face(face) => Some((*face, number)),
                    _ => None,
                });
                (of.collect(), *count)
            }
        };
        let mut others = first..;
        (self.body.faces())
            .filter_map(|f| of.get(&f.id()).copied().or_else(|| others.next()))
            .collect()
    }

    /// [`numbers_of_0_8`](Self::numbers_of_0_8) of a body 0.8.0 read with the same faces, but for
    /// those left out.
    fn counted(&self) -> Vec<usize> {
        let mut unused = self.unused_numbers.iter().peekable();
        let mut next = 0;
        let mut numbers = Vec::with_capacity(self.body.faces().len());
        for face in self.body.faces() {
            while unused
                .next_if(|before| before.is_none_or(|b| b < face.id()))
                .is_some()
            {
                next += 1;
            }
            numbers.push(next);
            next += 1;
        }
        numbers
    }
}

/// The construction a file gives a body by ([`Built::source_solid`]).
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct SourceSolid {
    /// The entity that gives it: the body's own, or the root of the tree of the body's
    /// `CSG_SOLID`. Several bodies may have one root.
    pub entity: u64,
    /// Its sizes and placement as the file has them, in millimetres and radians, in the frame of
    /// the part. A sweep names its area or face by entity id, a [`Solid::SweptDisk`] its directrix,
    /// whose place and sizes are not in this, a [`Solid::Boolean`] its operands and a
    /// [`Solid::Replica`] what it copies, in the
    /// [`Exchange`](scx_p21::Exchange) that was read: to follow such a reference a caller needs that
    /// same exchange and the units of the representation the body is in. The `span` of a swept disc is
    /// as the file writes it, neither millimetres nor radians: parameters of that directrix.
    pub solid: Solid,
}

/// Why a body is a sheet of its faces and not the body the file wrote: its build's refusal,
/// and the faces refused alone and left out (PF1642, the pin's "imported as surfaces").
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct AsSurfaces {
    /// Why the body as the file wrote it was refused.
    pub refused: BuildError,
    /// Each face left out of the sheet, with its cause: those refused alone in the file's
    /// order, then the face the body's refusal names, then each face a build of the others
    /// named (the pin's left-out rounds).
    pub left_out: Vec<Unbuilt>,
    /// The builds of the kept faces after the first, each without the face the one before
    /// named: the pin's own retry, noted [`Owed::PinRetry`](scx_num::cert::Owed) (RD66).
    pub retries: usize,
}

impl Outcome for Built {
    fn body(&self) -> &Brep {
        &self.body
    }

    /// Made from nothing: every entity new ([`Changes::made`]).
    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Owned(Changes::made(&self.body))
    }

    /// The hollows kept on the wall they lie in ([`Note::HollowOnWall`]), and, the body being made
    /// from nothing, its own Sampled and Decided records ([`marked`](scx_brep::op::marked)), read
    /// when asked. Of a face the build split, its first piece is named. A body the file makes of
    /// others (a `SOLID_REPLICA`, a `BOOLEAN_RESULT`) lists no faces of the file, so of a hollow in
    /// one of those the note and the import's report tell alone.
    fn warnings(&self) -> Cow<'_, [Warning]> {
        let on: Vec<[u64; 2]> = self
            .notes
            .iter()
            .filter_map(|n| match *n {
                Note::HollowOnWall { face, wall } => Some([face?, wall?]),
                _ => None,
            })
            .collect();
        let mut first: BTreeMap<u64, FaceId> = BTreeMap::new();
        if !on.is_empty() {
            for &(entity, f) in &self.faces {
                first.entry(entity).or_insert(f);
            }
        }
        let said = on.iter().filter_map(|[face, wall]| {
            Some(Warning {
                entity: Entity::Face(*first.get(face)?),
                kind: WarningKind::HollowOnWall {
                    wall: *first.get(wall)?,
                },
            })
        });
        Cow::Owned(scx_brep::op::marked(said.collect(), &self.body))
    }

    fn into_body(self) -> Brep {
        self.body
    }
}

/// A body read but not built.
#[derive(Clone, Debug, PartialEq)]
pub struct Unbuilt {
    /// The body entity.
    pub entity: u64,
    /// Why.
    pub why: BuildError,
}

/// A read and the build of each of its bodies.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Import {
    /// The read: plans, products, skips and the report, whose
    /// [`raised`](crate::ImportReport::raised) holds every built body's raises in entity
    /// order.
    pub read: Imported,
    /// The shared styles, layers and visibility, and the changes on each placement.
    /// The paths use occurrence ids from the product tree. [`crate::nets::read`] keeps
    /// placement records eligible for preservation, including those on meshes.
    /// For a body or face, convert the path to child indices for
    /// [`WriteOptions::occurrence_styles`](crate::write::WriteOptions::occurrence_styles).
    pub presentation: crate::presentation::Presentation,
    /// The bodies built, in the read's order. Each is built once; the product tree places
    /// it ([`ProductTree::placed`](crate::ProductTree::placed)).
    pub built: Vec<Built>,
    /// The bodies read but not built, in the read's order.
    pub unbuilt: Vec<Unbuilt>,
    /// The meshes, one for each of [`Imported::meshes`], in its order: a mesh that does not
    /// read says why ([`ImportedMesh::mesh`](crate::ImportedMesh::mesh)). The product tree
    /// places them ([`ProductTree::meshes`](crate::ProductTree::meshes)).
    pub meshes: Vec<crate::ImportedMesh>,
    /// The bodies of the layers of composite parts ([`Imported::layers`]) that were built, in
    /// the read's order. They are no bodies of a part.
    pub layers: Vec<Built>,
    /// Those that were not.
    pub layers_unbuilt: Vec<Unbuilt>,
    /// The bodies of the file's construction geometry ([`Imported::construction`]) that were
    /// built, in the read's order. They are no bodies of a part.
    pub construction: Vec<Built>,
    /// Those that were not.
    pub construction_unbuilt: Vec<Unbuilt>,
    /// The sets of curves and points ([`Imported::curves`]), in the read's order. Each is made
    /// once; the product tree places it ([`ProductTree::curves`](crate::ProductTree::curves)).
    pub curves: Vec<CurveSet>,
}

impl Import {
    /// Every body built, those of the layers and of the construction geometry in their places
    /// among the others: what [`Import::built`] was when these were bodies too, for a caller that
    /// kept places in it. PMI on a construction surface is carried onto it by giving
    /// [`on_bodies`](crate::pmi::on_bodies) these.
    #[must_use]
    pub fn all_built(&self) -> Vec<&Built> {
        let all = self.built.iter().chain(&self.layers);
        let mut all: Vec<&Built> = all.chain(&self.construction).collect();
        all.sort_by_key(|b| b.number);
        all
    }
}

impl scx_brep::Located for Apart {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Intersector(c0) => c0.at().loci(),
            Self::VertexOff { .. }
            | Self::NoBox { .. }
            | Self::NoPiece
            | Self::EitherWay
            | Self::Off(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for TreeFault {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Boolean(c0) | Self::Joined { cause: c0, .. } => c0.loci(),
            Self::Operand(c0) => c0.loci(),
            Self::Copy(c0) => c0.loci(),
            Self::Unfinished(c0) => c0.loci(),
            Self::Unsound(..) | Self::Unbounded | Self::Empty => Vec::new(),
        }
    }
}

impl scx_brep::Located for BuildError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Curveless { cause, .. } => cause.loci(),
            Self::Pcurve { cause, .. } => cause.loci(),
            Self::Unfinished { cause, .. } => cause.loci(),
            Self::Stitch(c0) => c0.loci(),
            Self::Mass { cause, .. } => cause.loci(),
            Self::Tree { cause, .. } => cause.loci(),
            Self::LocalSpline { .. }
            | Self::LocalCurve { .. }
            | Self::Pending { .. }
            | Self::Malformed(..)
            | Self::Geometry { .. }
            | Self::Degenerate { .. }
            | Self::Undecided { .. }
            | Self::Gap { .. }
            | Self::GapPastBody { .. }
            | Self::PastPatch { .. }
            | Self::Unfitted { .. }
            | Self::NotOrientable { .. }
            | Self::Flat { .. }
            | Self::EitherHalf { .. }
            | Self::Folded { .. }
            | Self::Solid { .. }
            | Self::Area { .. }
            | Self::RingCloses { .. }
            | Self::Directrix { .. }
            | Self::Check(..)
            | Self::TableFull(..)
            | Self::Exhausted(..)
            | Self::Cancelled => Vec::new(),
        }
    }
}

impl scx_brep::Located for Curveless {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Apart { why, .. } => why.loci(),
            Self::ClosesOnOneVertex | Self::Faces(..) => Vec::new(),
        }
    }
}
