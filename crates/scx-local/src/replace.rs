// Written for solidcorex. Apache-2.0.
//! Faces given new surfaces with the body closed around them (research 78 LO3, R11, R12):
//! [`replace_faces`] for analytic and NURBS faces among analytic and NURBS neighbours,
//! tangent meets included (`LO3n`).
//!
//! The faces, edges, vertices and loops stay (but for a vertex split or cap, below); only
//! geometry moves. With `G` the replaced
//! faces and `S'(f)` each face's surface after the replacement (the new one on `G`, the old
//! one elsewhere):
//!
//! 1. Each new surface is oriented by the old face. Replacing a cylinder, sphere or torus
//!    by the same kind preserves its sense. Otherwise compare normals at a point on the
//!    old face (see [`faces_alike`]).
//! 2. Every edge with a fin on `G` gets its curve from the closed-form intersection of its
//!    two faces' new surfaces over a work box (the body's box grown by its diagonal and by how
//!    far the faces move; an offset's faces each over their own box grown by their margin, as
//!    the pin meets them, row `PF4379`): closed form ([`scx_ssi::analytic::intersect`]) for two analytic
//!    surfaces where one holds, else traced ([`scx_ssi::general::intersect`]) and held to
//!    the boolean's bar, every branch certified within the resolution's approximation
//!    tolerance. A seam becomes the new surface's iso line at its `u` start (or where the old
//!    seam stood on the old surface, if that had the same axis and zero angle): a cylinder's
//!    or cone's ruling, a sphere's meridian, a ring torus's meridian or, for the seam that
//!    runs along `u`, its parallel. A pole (a collapsed edge) stays collapsed at its vertex.
//! 3. Every vertex of an edge so changed is put where one of its edges' curves meets a
//!    surface of one of its faces that the curve is not on ([`intersect_curve`]): an
//!    unchanged edge first, then a seam, then a new edge; the hit nearest the old point. It
//!    must then lie on every one of its faces' surfaces. A crossing hit beats a tangent one
//!    (a fillet's end meets its side tangentially along the old edge's curve, which crosses
//!    the other face cleanly); a NURBS-on-NURBS or undecided hit is passed over. A vertex whose every edge is a seam
//!    or pole of one replaced face is that face's own point: a sphere's pole on the old
//!    one's side, a cone's apex, the crossing of a ring torus's seams.
//!
//! **Rigid carry (LO3s).** [`move_faces`](crate::move_faces) passes its rigid map with the
//! faces it moves: an edge between two of them is the old edge under the map, and a vertex
//! all of whose faces it moves is the old point under the map, with no intersection. A body
//! moved whole is the moved body to the bit, and a blend moved with its tangent sides keeps
//! its tangent edges without meeting them again.
//!
//! **Given edges (row `PF81`).** [`replace_faces_given`] takes the new curves of some changed
//! edges from its caller, who has put each on both its faces' new surfaces (an offset's smooth
//! edge: the edge moved along the normal its two faces share, as the pin's tangent sectors
//! are extended, not met). Such an edge is not met again, and its curve is a vertex's
//! candidate as a carried one is. Two surfaces tangent along an edge have no transverse
//! section there, and a trace of them never closes.
//! 4. Every edge of a moved vertex gets its interval between its new ends, its curve turned
//!    to run as the old one did (where the turn is square to the old direction, as along a
//!    tangent meet, by the arc nearer the old edge's middle); a closed edge takes a full turn.
//! 5. The touched faces get pcurves: exact ones ([`Draft::write_pcurves`]) among analytic
//!    geometry, fitted ones ([`Draft::write_pcurves_fitting`]) on a NURBS face or along a
//!    traced edge. The edges touched are healed across ([`Draft::heal`], every other edge
//!    protected), and the draft finishes.
//!
//! **Vertex cap (row `PT16c`).** Where step 3 finds no point on every face of a vertex
//! (a cone on a ledge beside a plane tangent to a cylinder, offset), a work that takes
//! Sampled results caps the gap as the pin does: the vertex becomes the corners of a plane
//! face whose sides close each face's loop between its edges' new ends ([`cap`]). It and the
//! split below are the changes here that add faces, edges and vertices; its sides are
//! recorded Sampled.
//!
//! **Vertex split (row `LO15`).** Before the cap: where four plane faces met at the vertex
//! and their new planes do not, the vertex becomes two joined by a new edge on two opposite
//! faces' planes, the one pair whose corners bound the cone the old edges spanned, as the
//! pin's extended offset rebuilds a pyramid's apex ([`split`]). It is exact. A kept face on
//! a net that lies on a plane, with a pole at a vertex of a replaced face, moves as that
//! plane first ([`continued`], the pin's `continued_planes`): the net cannot be continued
//! across its pole to a split's new vertex.
//!
//! **Seam's end (row `PF9303`).** Where a corner of a rim passes the end of a seam on it, the
//! seam stays and its end goes on to the edge it now meets ([`seam_end`]).
//!
//! Analytic extension is the identity. A bounded NURBS surface on a replaced face or around
//! a touched edge is extended by its width on each side ([`scx_surface::extend`], the same
//! surface on its own domain) so that sections and hits may leave the old patch; a face
//! whose pcurves stay inside its own domain keeps its own surface. Procedural surfaces stay
//! refused ([`ReplaceUnsupported::Procedural`]). Each
//! stage checks its own result and says a [`LocalDefect`] when it fails; the result contract
//! is not run (research 78 R11). The input is read only, so a refusal leaves it as it was.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, NotHonoured, Report, Warning, WarningKind};
use scx_brep::seam::seam_frame;
use scx_brep::{
    Absent, Brep, EdgeGeom, EdgeId, EdgeShape, Entity, Face, FaceId, FinishCause, FirstUses,
    GeometryCause, PcurveWriteError, VertexId,
};
use scx_curve::{Circle, Curve, Curve2, CurveError, Line, Part};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, BoundSite, Cert, Claim, Mark, Method, Owed, Proofs, Reads, Recorded};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::tol::within_coincidence_tol;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{Boundary, NurbsSurfaceError, ParamAxis};
use scx_planar::{LoopId, PlanarError};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, GivenPcurve, Intersection, IntersectionCurve};
use scx_ssi::general::{self, End, Ends, NodeKind, OnSurface};
use scx_surface::{
    Aim, Check, Closed, CurveSurfaceHit, Definition, GapError, PcurveError, Procedural, Short,
    Surface, SurfaceError, curve_surface_gap, intersect_curve, pcurve_standing, standing_rounding,
};

use crate::crossing::Crossed;
use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};
use crate::s_joint::Opening;
use crate::seams::ball::{self, Balls, Unlaid};

mod across;
mod beside;
mod cap;
mod chart;
impl scx_brep::Located for ReplaceRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Repeated { face }
            | Self::ConePastApex { face }
            | Self::SeamOpens { face }
            | Self::LoopsCross { face }
            | Self::LoopCrossesItself { face }
            | Self::LoopsUnchecked { face }
            | Self::TurnedOver { face } => face.loci(),
            Self::ClosesBand { faces } => faces.loci(),
            Self::GapEndsPart { faces: [a, b] } => [a.loci(), b.loci()].concat(),
            Self::GapDoesNotClose { faces, cause } => [faces.loci(), cause.loci()].concat(),
            Self::SeamPassed { vertex } => vertex.loci(),
            Self::EndsPassed { edge } => edge.loci(),
        }
    }
}

impl scx_brep::Located for ReplaceUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Procedural { face } | Self::Seam { face } | Self::Orientation { face } => {
                face.loci()
            }
            Self::Section { edge, cause } => [edge.loci(), cause.at().loci()].concat(),
            Self::Undecided { vertex } | Self::NodeRunPastLimit { vertex } => vertex.loci(),
            Self::ClosedTraced { edge }
            | Self::KeptEdgeUnproved { edge }
            | Self::EdgeMoves { edge }
            | Self::Collapsed { edge }
            | Self::NonManifold { edge } => edge.loci(),
        }
    }
}

#[cfg(test)]
mod alike_tests;
#[cfg(test)]
mod circle_cut_tests;
#[cfg(test)]
mod closure_tests;
pub(crate) mod cone_pair;
mod continued;
mod crevice_end;
mod ear;
mod ends_short;
mod flip;
mod grown;
mod held_line;
mod in_turn;
mod joints;
mod kept;
pub(crate) mod left_corner;
mod moved_corner;
mod nodes;
mod odd_corner;
mod one_ball;
mod one_visit;
mod oval;
#[cfg(test)]
mod parted_whole_tests;
mod past_tangent;
mod piece_back;
mod reach;
#[cfg(test)]
pub(crate) mod retry_tests;
mod returned;
mod runs_on;
mod saddle_end;
pub(crate) mod same_sense;
mod seam_end;
mod seams_part;
mod shared_corner;
mod socket_corner;
mod split;
mod step;
mod touch;
mod touch_corner;
mod turned;
mod turned_arc;
mod turned_back;
#[cfg(test)]
mod turned_over_tests;
use ends_short::OnRun;
use joints::{Joints, joined, turn, whole};
pub(crate) use moved_corner::Moves;
use shared_corner::{Choice, CornerEdge};

use crate::feet::Feet;
use crate::least_gap::{LeastGap, largest_places};
use crate::loops::{
    BoxVerdict, Lobes, UvLoops, face_region, loops_apart, loops_apart_paid, plane_held_loops,
    plane_loops, uv_boxes, uv_boxes_apart, uv_loops,
};
use crate::places::Placed;
use crate::runs_on::Meter;
use crate::turns::past;

/// Nothing is skipped by a replacement: the type of the cause of its skipped items.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Replaced {}

impl scx_brep::op::NoSkips for Replaced {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// What does not follow the new surfaces where a gap does not close
/// ([`ReplaceRefusal::GapDoesNotClose`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum GapCause {
    /// An edge's new ends meet or pass each other: nothing of the edge is left between its
    /// neighbours (the pin's `EdgeVanishes`).
    EdgeVanishes {
        /// The edge.
        edge: EdgeId,
    },
    /// The face closes to nothing between the faces beside it on the way, and they do not
    /// close over it (the pin's `FaceCloses`).
    FaceCloses {
        /// The face.
        face: FaceId,
    },
    /// The new surfaces of the edge's two faces have no one curve through its new ends, or only
    /// one past the tangent line of a shell's open face, where that face is not continued.
    NoCurve {
        /// The edge.
        edge: EdgeId,
    },
    /// The new surfaces of the edge's faces cross where it could go, but only the other way
    /// round: it is another of their crossings, and the edge's own runs off the end of a net or
    /// has ended where the two touched.
    OtherCrossing {
        /// The edge.
        edge: EdgeId,
    },
    /// The edge no longer meets the face across its end near that end: its own meeting with the
    /// face has ended, and those left are past the place where the edge turns back.
    MeetingEnded {
        /// The edge.
        edge: EdgeId,
        /// The face across its end.
        face: FaceId,
    },
    /// The new surfaces round the vertex have no point in common for it.
    NoPoint {
        /// The vertex.
        vertex: VertexId,
    },
    /// The new surfaces round the vertex cross at places that lie apart, so near a touch that which
    /// of them is the vertex is not told.
    NearTouch {
        /// The vertex.
        vertex: VertexId,
    },
    /// The vertex's new place is off the new surface of one of its faces.
    OffSurface {
        /// The vertex.
        vertex: VertexId,
        /// The face it is off.
        face: FaceId,
    },
}

impl scx_brep::Located for GapCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::EdgeVanishes { edge } | Self::NoCurve { edge } | Self::OtherCrossing { edge } => {
                edge.loci()
            }
            Self::FaceCloses { face } => face.loci(),
            Self::NoPoint { vertex } | Self::NearTouch { vertex } => vertex.loci(),
            Self::OffSurface { vertex, face } => [vertex.loci(), face.loci()].concat(),
            Self::MeetingEnded { edge, face } => [edge.loci(), face.loci()].concat(),
        }
    }
}

/// Why a replacement is refused: the input asks for a body that cannot be closed.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ReplaceRefusal {
    /// A face is named twice.
    Repeated {
        /// The face.
        face: FaceId,
    },
    /// A vertex of the face would lie at or past its new cone's apex (the pin's #21188).
    ConePastApex {
        /// The face on the cone.
        face: FaceId,
    },
    /// The face has a seam and its new surface does not close around it.
    SeamOpens {
        /// The face.
        face: FaceId,
    },
    /// A closed edge between these faces would shrink to a point (the pin's #19904).
    ClosesBand {
        /// The edge's faces.
        faces: Vec<FaceId>,
    },
    /// The new surfaces do not meet these faces' neighbours where the edges and vertices
    /// can follow; `cause` says which of the ways it was.
    GapDoesNotClose {
        /// The faces around the gap.
        faces: Vec<FaceId>,
        /// What did not follow, and where.
        cause: GapCause,
    },
    /// Two loops of a face, each met again on its own, cross or touch in the result (in the
    /// plane's coordinates, or a curved face's uv): two holes widened until they overlap,
    /// say (tasks `CO29`, `CO29b`). The faces' walls would need trimming against each
    /// other, which a replacement does not do. Refused by [`replace_faces`], the face move
    /// and draft where the crossing is not rebuilt
    /// ([`resolve_crossing_loops`](crate::resolve_crossing_loops)); the offset's replacements
    /// leave such loops for their caller to judge.
    LoopsCross {
        /// The face.
        face: FaceId,
    },
    /// One loop of a face crosses or touches itself in the result: a slot's floor moved
    /// out through the far wall, say, so the cap's loop runs across itself (task `CO32d`).
    /// The body would need cutting in two, which a replacement does not do. Refused where
    /// [`LoopsCross`](Self::LoopsCross) is.
    LoopCrossesItself {
        /// The face.
        face: FaceId,
    },
    /// A plane face whose loops touch at a vertex could not be judged there, or a curved
    /// face's loops could not be told apart in its uv within the check's budget:
    /// the enclosures of its pcurves still meet after
    /// it has cut them into as many pieces as it holds, while no two pieces are yet as
    /// small as the zone (task `CO29d`). Refused where
    /// [`LoopsCross`](Self::LoopsCross) is, since an unchecked face may hide a crossing.
    LoopsUnchecked {
        /// The face.
        face: FaceId,
    },
    /// A plane face's loops wind the wrong way round in the result, none of them crossing: it
    /// has no outer loop and would be all of its plane but what they hold. So the top of a block
    /// whose four sides lean in until they meet, when the arc of its one round has gone to the
    /// far side of its circle (PF9850). The walls below it pass through each other. Refused
    /// where [`LoopsCross`](Self::LoopsCross) is.
    TurnedOver {
        /// The face.
        face: FaceId,
    },
    /// The end of a seam on a rim of several arcs was passed by the rim's next vertex: a
    /// notch beside the seam grew over it. The rim itself still stands (the two arcs that
    /// meet at the seam's end are together longer than what it lost), so the same
    /// replacement may close with the seam elsewhere on the rim
    /// ([`Region::Features`](scx_brep::seam::Region::Features)).
    SeamPassed {
        /// The seam's end.
        vertex: VertexId,
    },
    /// Two faces in one plane on either side of a gap that a union closed, the tops of two bosses that
    /// touch, would part: they share the short edge at the gap's end, and one alone would leave a step
    /// there, which a replacement does not build yet. Moved together they go.
    GapEndsPart {
        /// The two faces, the one asked first.
        faces: [FaceId; 2],
    },
    /// The new ends of an arc passed each other: the stretch of its rim between them is
    /// consumed, as where two notches grow into each other (PF1747, the pin's `Winds`). The
    /// rim would need cutting where they meet, a change of the body's topology, which a
    /// replacement does not make.
    EndsPassed {
        /// The arc.
        edge: EdgeId,
    },
}

/// What a replacement does not do yet.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum ReplaceUnsupported {
    /// A replaced face's new surface or a neighbour is procedural (a revolution or an
    /// extrusion): no surface intersection reads its net yet (research 75 §13.27).
    Procedural {
        /// The face.
        face: FaceId,
    },
    /// The general surface intersection of a pair with a NURBS side, or of an analytic
    /// pair with no closed form here, could not answer:
    /// its own cause, or `Uncertified` for a branch whose certificate is looser than half
    /// the zone.
    Section {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: SsiError,
    },
    /// No curve at the vertex was found to meet a surface there, and a curve-surface
    /// intersection that could have was not decided (a NURBS curve on a NURBS surface, or a
    /// root not certified at the resolution).
    Undecided {
        /// The vertex.
        vertex: VertexId,
    },
    /// A vertex at a crossing node of a traced section, where two surfaces are tangent, whose
    /// accuracy would have to cover the node run of the crossings there past
    /// [`MAX_ACCURACY_RATIO`](scx_num::consts::MAX_ACCURACY_RATIO) times the resolution's
    /// zone ([`NodeRun`], row PF2491).
    NodeRunPastLimit {
        /// The vertex.
        vertex: VertexId,
    },
    /// A closed edge whose new curve is a traced section with no period that does not close
    /// on the edge's vertex (a seam cut it short), or that is one loop with another edge's (the two
    /// edges became one).
    ClosedTraced {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge kept on its own curve (none of its faces replaced) with a recorded accuracy,
    /// whose new run is not proved within
    /// [`MAX_ACCURACY_RATIO`](scx_num::consts::MAX_ACCURACY_RATIO) times the resolution's zone
    /// of each of its faces' surfaces (row PF3009); or a touch's new line whose run is not proved
    /// within the approximation tolerance of them (row PF8722).
    KeptEdgeUnproved {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge that must stay where it is (a face written on another form of the same surface)
    /// would leave its curve past the tolerance on the new surface (row PF7233).
    EdgeMoves {
        /// The edge.
        edge: EdgeId,
    },
    /// A collapsed edge (a pole) at a vertex that must be met by a curve: one whose faces
    /// are not all the pole's own face, nor all carried by one map.
    Collapsed {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge with other than one or two fins.
    NonManifold {
        /// The edge.
        edge: EdgeId,
    },
    /// A seam or lone vertex on a new surface with no iso-line rule for it: a horn torus,
    /// or a kind other than the old one's.
    Seam {
        /// The face.
        face: FaceId,
    },
    /// The new surface stands square to the old one at the face's vertices, so neither
    /// sense follows the face.
    Orientation {
        /// The face.
        face: FaceId,
    },
}

/// `with` with each face's repeats left out (`None` where no face repeats): a face asked
/// again with the same surface is one pick (07 §12 rule 5, row `PF3132`).
///
/// # Errors
///
/// [`ReplaceRefusal::Repeated`] for a face asked with two surfaces.
pub(crate) fn once_each(
    with: &[(FaceId, Surface)],
) -> Result<Option<Vec<(FaceId, Surface)>>, LocalError> {
    let mut first: BTreeMap<FaceId, &Surface> = BTreeMap::new();
    let mut repeats = false;
    for (f, s) in with {
        match first.get(f) {
            None => {
                first.insert(*f, s);
            }
            Some(&t) if t == s => repeats = true,
            Some(_) => return Err(ReplaceRefusal::Repeated { face: *f }.into()),
        }
    }
    if !repeats {
        return Ok(None);
    }
    let mut seen = BTreeSet::new();
    Ok(Some(
        with.iter()
            .filter(|(f, _)| seen.insert(*f))
            .cloned()
            .collect(),
    ))
}

/// `body` with each `(face, surface)` of `with` on its new surface and the body closed
/// around them (module docs). A pair whose surface is the face's own is no change; with no
/// change the body comes back as it was. Each such pair's face is named by a
/// [`WarningKind::PickNotHonoured`] warning, [`NotHonoured::SurfaceUnchanged`] (07 §12 rule 4,
/// row `PF3129`).
///
/// The loops of every face met again are judged on the result, as the pin's local operation
/// does (`resolve_crossing_loops`, PF1981): a plane face whose loops cross is rebuilt from
/// the stretches that bound it where [`resolve_crossing_loops`](crate::resolve_crossing_loops)
/// builds it, and any face whose loops still cross, plane or curved (in its uv), is refused
/// ([`loops_hold`]): a boss whose wall's foot, carried up a tilted top, rises past its own
/// top rim would otherwise come back with that wall's loops crossing.
///
/// The work in the report is the surface intersections (closed-form or traced) plus the
/// curve-surface intersections made; fitted pcurves that raised a degree are reported.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`] for a body finished under another resolution than
/// `cx.doc`'s, [`LocalRefusal::NoFace`] for a face the body does not hold, and
/// [`LocalRefusal::Replace`] for an input that cannot be closed ([`ReplaceRefusal`]), a face
/// asked with two surfaces among them ([`ReplaceRefusal::Repeated`]; asked twice with one
/// surface it is one pick);
/// [`LocalCause::Replace`](crate::LocalCause::Replace) for surfaces, edges or contacts not
/// built yet ([`ReplaceUnsupported`]); a [`LocalDefect`] when a stage's own postcondition
/// failed; [`LocalError::Stopped`] when the stop flag was set.
pub fn replace_faces(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    replaced(body, with, Stage::Final, cx).map(|made| made.0)
}

/// [`replace_faces`] for a body on the way to another, as a space a moved face sweeps
/// ([`crate::swept`]): one that needs an edge beside a round exchanged with the arc past it is
/// refused ([`Stage::Step`]), and the caller makes its move without such a body. With it, the faces
/// whose loops hold only by the least gap that stays, as [`loops_hold_read`] found them.
pub(crate) fn replace_step(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    replaced(body, with, Stage::Step, cx)
}

/// [`replace_faces`] or [`replace_step`], as `stage` says.
fn replaced(
    body: &Brep,
    with: &[(FaceId, Surface)],
    stage: Stage,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    // a face asked twice with one surface is one pick (07 §12 rule 5, row `PF3132`); with two
    // surfaces it is refused
    let once = once_each(with)?;
    let with = once.as_deref().unwrap_or(with);
    let (done, mut met) = replace_judged(
        body,
        with,
        (BTreeMap::new(), BTreeMap::new()),
        (
            BTreeMap::new(),
            BTreeMap::new(),
            Vec::new(),
            Moves::default(),
        ),
        (Finish::Oriented, stage),
        (
            BTreeSet::new(),
            false,
            Pinches::Part,
            BTreeMap::new(),
            BTreeMap::new(),
        ),
        cx,
    )?;
    // The asked faces are the ones the pin's local operation moves.
    let moved: BTreeSet<FaceId> = with.iter().map(|(f, _)| *f).collect();
    let done = match crate::crossing::resolve_crossing_loops(&done.body, &met.faces, &moved, cx)? {
        Some(r) => {
            met.cut.clear();
            // the replacement's report stands with the resolution's (row `PF3482`)
            done.then(r.kind())
        }
        None => done,
    };
    // perf: a face found crossing itself pays the meetings of each pair of its edges and one
    // section; the uv loops read here are taken by loops_hold where nothing was rebuilt.
    let (mut done, found) = themselves_resolved(done, &mut met, cx)?;
    let least = loops_hold_read(body, &done.body, &met.faces, (&found.read, &met.cut), cx)?;
    // a face asked to take the surface it has changes nothing: named (07 §12 rule 4, row
    // `PF3129`), decided from the asks as the replacement reads them
    let unchanged = with
        .iter()
        .filter(|(f, s)| body.face(*f).is_some_and(|x| x.surface() == s));
    let named = unchanged.map(|(f, _)| Warning {
        entity: Entity::Face(*f),
        kind: WarningKind::PickNotHonoured {
            why: NotHonoured::SurfaceUnchanged,
        },
    });
    let warnings = &mut done.report.warnings;
    let before = warnings.len();
    warnings.extend(named);
    if warnings.len() > before {
        warnings.sort();
    }
    Ok((done, least))
}

/// `done` with a hole that breaks out at a plane face, through a wall it is open through already,
/// cut there ([`crate::crossing::broken_out`]): before any check of the faces' loops, each of
/// which crosses itself or another until all three edges at the two crossings are cut. A seam whose
/// ends passed each other there ([`Work::seam_passes`]) goes with its stretch of the wall; one that is
/// left is refused as vanished.
// perf: the uses of each plane face of two loops or more met again and of the faces round it are
// looked at, once more after each breakout built there. Only loops whose walls share an edge have their
// curves read and met.
fn broken_out(
    done: Done<Replaced>,
    met: &mut Met,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let done = match crate::crossing::broken_out(&done.body, &met.faces, cx)? {
        Some(r) => {
            met.cut.clear();
            // the replacement's report stands with the breakout's (row `PF3482`), and says all its work:
            // the check of the cut body takes less than the replacement did, so a grant of what is told
            // would not make it again
            let mut done = done.then(r.kind());
            done.report = done.report.plus_work(core::mem::take(&mut met.untold));
            done
        }
        None => done,
    };
    // A seam written the other way round lies in the stretch of its wall that a breakout takes.
    for &e in &met.passed {
        if let Some(edge) = done.body.edge(e) {
            let faces = edge.fins().map(|x| x.face).collect::<BTreeSet<_>>();
            let faces = faces.into_iter().collect();
            return Err(gap(faces, GapCause::EdgeVanishes { edge: e }).into());
        }
    }
    Ok(done)
}

/// `done` with each curved face of one loop among `touched` whose loop crosses itself (a
/// boss's wall whose foot rises past its own top rim, PF1998) rebuilt with the lens cut off by
/// its walls' meet ([`crate::crossing::resolve_loops_crossing_themselves`]), and the faces so
/// found but of a kind not rebuilt, left as they were. The pin's local operation resolves a
/// face of one loop crossing itself whatever moved its faces (a face replaced, drafted or
/// offset: `resolve_crossing_loops_of_face`'s one-loop arm).
pub(crate) fn themselves_resolved(
    done: Done<Replaced>,
    met: &mut Met,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, crate::crossing::Itself), LocalError> {
    let (made, found) = crate::crossing::resolve_loops_crossing_themselves(&done.body, met, cx)?;
    let done = match made {
        Some(r) => {
            // the replacement's report stands with the resolution's (row `PF3482`)
            done.then(r.kind())
        }
        None => done,
    };
    Ok((done, found))
}

/// [`replace_faces`] (with `given` edges, [`replace_faces_given`]) for an offset, whose result
/// may be the pin's offset temporary: a plane face whose loops cross leaves the body finished
/// without its orientation checked, and the caller resolves the crossing loops
/// ([`resolve_crossing_loops`](crate::resolve_crossing_loops)) or refuses them by its check
/// of the loops. Any other body is finished oriented, as by [`replace_faces`].
///
/// `images` are new points the offset gives for smooth vertices (row `PF6`, the pin's
/// `smooth_vertex`): each such vertex goes there, checked on every new surface around it,
/// instead of at a crossing of its edges' curves with its faces' surfaces, which meet there
/// at next to no angle.
///
/// # Errors
///
/// As [`replace_faces`].
pub fn replace_faces_crossing(
    body: &Brep,
    with: &[(FaceId, Surface)],
    given: BTreeMap<EdgeId, Curve>,
    images: BTreeMap<VertexId, Point3>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    replace_judged(
        body,
        with,
        (given, images),
        (
            BTreeMap::new(),
            BTreeMap::new(),
            Vec::new(),
            Moves::default(),
        ),
        (Finish::Crossing, Stage::Final),
        (
            BTreeSet::new(),
            false,
            Pinches::Part,
            BTreeMap::new(),
            BTreeMap::new(),
        ),
        cx,
    )
    .map(|(done, _)| done)
}

/// Which of the pin's offset operations an offset's replacement ([`replace_faces_opened`])
/// stands for. The pin splits a moved face's touches up front (`split_moved_face_pinches`,
/// solidcraft#18301) only in its local operation (`OffsetOperation::LocalOperation`, in
/// `do_extended_offset`); its shell and solid offset move every face and split none.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum Offsetting<'a> {
    /// Faces of a body offset, the rest kept (the pin's local operation): a moved face's
    /// touch whose walls part there is parted before the replacement.
    Faces,
    /// A body offset whole (the pin's shell or solid offset): a shell's cavity, whose faces
    /// not replaced are `open` (the shell's open faces), or every face of a body. No touch is
    /// parted up front.
    Body {
        /// The shell's open faces.
        open: &'a BTreeSet<FaceId>,
        /// Whether the faces move inward (the pin's `inset`): with faces open, an edge
        /// whose new ends come in the other order runs the other way ([`Work::inverts`]).
        inset: bool,
    },
}

/// A new surface's distance from the surface it stands in for (a fitted net's from the exact
/// offset), as an offset hands it to [`replace_faces_opened`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fit {
    /// Proved: the surface lies within the accuracy of what it stands in for.
    Proved(Accuracy),
    /// The construction's own estimate, its proof deferred as `basis` says (an offset net
    /// fitted by the pin's sampled rule, `Owed::OffsetFit`; a revolution's meridian fit,
    /// `Owed::FitWithin`). Read only where the proofs accept its bound site's deferred bound
    /// as stated ([`Proofs::accepts`]: under `Proofs::Defer` and `Proofs::Sample`, research 105
    /// §2.2), so a saddle end reads the deferred net's allowance there as the pin's shell ends
    /// its trace on the junction of its sampled sheets (`end_on_previous_tangent`, row
    /// `PF4296`); under `Proofs::Prove` it is not read (row `PF2873`).
    Deferred {
        /// The estimate.
        acc: Accuracy,
        /// Its basis, `Basis::Deferred` with the proof it owes.
        basis: Basis,
    },
}

impl Fit {
    /// The accuracies `proofs` may read of `fits`: every proved one, and each deferred one
    /// whose bound site's deferred bound `proofs` accepts as stated (an acceptance point of
    /// `BoundSite::OffsetFit` and `BoundSite::FitWithin`); a deferred estimate of any other
    /// kind is never read.
    pub(super) fn read(fits: BTreeMap<FaceId, Self>, proofs: Proofs) -> BTreeMap<FaceId, Accuracy> {
        fits.into_iter()
            .filter_map(|(face, fit)| match fit {
                Self::Proved(acc) => Some((face, acc)),
                Self::Deferred { acc, basis } => {
                    let read = match basis.deferred() {
                        Some(Owed::OffsetFit) => proofs.accepts(BoundSite::OffsetFit, &basis),
                        Some(Owed::FitWithin) => proofs.accepts(BoundSite::FitWithin, &basis),
                        _ => false,
                    };
                    read.then_some((face, acc))
                }
            })
            .collect()
    }
}

/// [`replace_faces_crossing`] for an offset (`offsetting`); for a shell's cavity, its faces
/// not replaced include `open`, the shell's open faces (the pin's shell faces). A wall
/// tangent to a flat open face and
/// apart from it once moved is stepped to it, whether its round grows or shrinks: the pin
/// bridges such an edge (`edgeuse_offset`'s `shell_tangent_gap`), as no wall's offset run
/// straight on meets a flat open face (`reach::opening_crossing`). A round or ball wall tangent
/// to a curved open face along a circle about both is stepped the same way (row PF6248).
///
/// `records` are the records of given edges whose curves the caller took by a sampled
/// method (an offset's tangent-ended crease met at stations, row `PF1511`): each such edge is
/// written with its record, and its pcurves are fitted within it.
///
/// `fits` are the fit accuracies of the new surfaces that are fitted nets (an offset's net,
/// within its bound of the exact offset): where a traced section misses a known vertex at a
/// saddle junction of two surfaces, at least one such, it may end there (`saddle_end`, row
/// `PF2256`). A [`Fit::Deferred`] estimate is read only where the caller's proofs accept its
/// bound site's deferred bound as stated ([`Proofs::accepts`], row `PF4296`).
///
/// `definitions` are the definitions some new surfaces of `with` are the nets of
/// ([`Procedural::shared_net`]: an offset thread flank's screw on its sweep's net). A section
/// of such a net with a cylinder is asked of the definition's closed form first, as the pin
/// asks a thread wall's kept sweep (`thread_cylinder_section`, row `PF4280`); where that has
/// no answer the net is traced as any other.
///
/// `reaches` are the faces' extension margins (an offset's, the pin's `record_extension_reach`):
/// the section of two faces' new surfaces at an edge of theirs is sought over each face's box
/// grown by its margin, as the pin meets each pair over its faces' surfaces extended by
/// theirs (`mate_edges` on `get_create_extended_surface`, row `PF4379`). A face with none is
/// sought over the work box.
///
/// `alongs` are the distances the faces move by, each along its old surface's natural normal: of
/// several crossings at a corner, the one the move takes the corner to is its new place
/// ([`moved_corner`], row `PF10145`).
///
/// # Errors
///
/// As [`replace_faces`].
pub fn replace_faces_opened(
    body: &Brep,
    with: &[(FaceId, Surface)],
    (given, records): (BTreeMap<EdgeId, Curve>, BTreeMap<EdgeId, Arc<Recorded>>),
    (fits, definitions, reaches, alongs): NewSurfaces,
    images: BTreeMap<VertexId, Point3>,
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let new = (fits, definitions, reaches, alongs);
    let how = (offsetting, BTreeMap::new());
    replace_faces_walled(body, with, (given, records), new, images, how, cx)
}

/// [`replace_faces_opened`], with a wall opened at each edge of `walls`: two faces smooth across it
/// that part along their common tangent plane, each keeping its tangency to the wall at the point of it
/// that is given. No section of the two tells where such a wall stands, so the caller says
/// ([`crate::s_joint`]). It is a face made along the edge ([`Origin::Edge`]), closed at its ends as a
/// step's is ([`step`]).
///
/// # Errors
///
/// As [`replace_faces`].
pub fn replace_faces_walled(
    body: &Brep,
    with: &[(FaceId, Surface)],
    (given, records): (BTreeMap<EdgeId, Curve>, BTreeMap<EdgeId, Arc<Recorded>>),
    (fits, definitions, reaches, alongs): NewSurfaces,
    images: BTreeMap<VertexId, Point3>,
    (offsetting, walls): (Offsetting<'_>, BTreeMap<EdgeId, Opening>),
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let fits = Fit::read(fits, cx.settings.proofs);
    let mut moves = Moves::new(alongs);
    moves.inset = matches!(offsetting, Offsetting::Body { inset: true, .. });
    let opening = match offsetting {
        Offsetting::Faces => (BTreeSet::new(), false, Pinches::Part, reaches, walls),
        Offsetting::Body { open, inset } => (
            open.clone(),
            inset && !open.is_empty(),
            Pinches::Kept,
            reaches,
            walls,
        ),
    };
    let (done, mut met) = replace_judged(
        body,
        with,
        (given, images),
        (records, fits, definitions, moves),
        (Finish::Crossing, Stage::Final),
        opening,
        cx,
    )?;
    if !matches!(offsetting, Offsetting::Faces) {
        return Ok(done);
    }
    // The pin's local operation: a curved face of one loop whose loop crosses itself at an
    // even number of crossings (let through by `replace_core`) is rebuilt as by `replace_faces`; one of a
    // kind not rebuilt is refused as before, now after the finish.
    // perf: the uv loops of each curved face of one loop met again are read (PF1998's read
    // on replace_faces' route), and a face found crossing itself pays the meetings of each
    // pair of its edges and one section.
    let (done, found) = themselves_resolved(done, &mut met, cx)?;
    match found.left.first() {
        Some(&face) => Err(ReplaceRefusal::LoopCrossesItself { face }.into()),
        None => Ok(done),
    }
}

/// A replacement's opening ([`replace_judged`]): the shell's open faces, whether an edge whose
/// new ends come in the other order runs the other way ([`Work::inverts`]), how touches are
/// parted, the faces' margins, and the walls that open.
type Opened = (
    BTreeSet<FaceId>,
    bool,
    Pinches,
    BTreeMap<FaceId, f64>,
    BTreeMap<EdgeId, Opening>,
);

/// The public replacements, with the faces whose loops were met again: no loop check here,
/// as a caller such as offset meets faces through crossing loops and judges the result
/// itself; [`replace_faces`] and the edit stages check ([`replace_carrying`], draft). A lone
/// sheet face is carried where no edge is given.
fn replace_judged(
    body: &Brep,
    with: &[(FaceId, Surface)],
    (given, images): (BTreeMap<EdgeId, Curve>, BTreeMap<VertexId, Point3>),
    (records, fits, definitions, moves): Carried,
    (finish, stage): (Finish, Stage),
    (open, inverts, pinches, reaches, walls): Opened,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, Met), LocalError> {
    let carry = if given.is_empty() {
        // Preserve the parameter interval of a moved seam. Rebuilding
        // a unit ruling would lose the ends of the old trimmed line.
        lone_sheet_carry(body, with).or_else(|| {
            if matches!(finish, Finish::Oriented) && images.is_empty() {
                translated_seam(body, with)
            } else {
                None
            }
        })
    } else {
        None
    };
    let mut known = Known {
        carry,
        given,
        records,
        fits,
        images,
        finish,
        open,
        inverts,
        passing: true,
        stage,
        reaches,
        walls,
        pinches,
        definitions,
        keep_pieces: false,
        moves,
        spent: 0,
        untold: 0,
        cut: SeamsCut::new(),
    };
    if pinches != Pinches::Part {
        return replace_open(body, with, known, cx);
    }
    known.moves.passed = Some(BTreeSet::new());
    let (done, mut met) = replace_open(body, with, known, cx)?;
    let done = broken_out(done, &mut met, cx)?;
    Ok((done, met))
}

/// A rigid image of a single cylindrical wall, including the two
/// uses of its seam. Leave a change of radius or chart to replacement.
fn translated_seam(body: &Brep, with: &[(FaceId, Surface)]) -> Option<Carry> {
    let [(id, Surface::Cylinder(new))] = with else {
        return None;
    };
    let f = body.face(*id)?;
    let Surface::Cylinder(old) = f.surface() else {
        return None;
    };
    let delta = new.frame().origin() - old.frame().origin();
    if old.radius() != new.radius()
        || old.sense() != new.sense()
        || old.frame().x() != new.frame().x()
        || old.frame().z() != new.frame().z()
        || delta.cross(old.frame().z().as_vec()).length() <= body.resolution().zone().mm()
        || !f
            .uses()
            .any(|u| u.edge().fins().filter(|v| v.face == *id).count() == 2)
    {
        return None;
    }
    Some(Carry {
        map: Affine::translation(delta),
        faces: BTreeSet::from([*id]),
        still: BTreeSet::new(),
        // no net
        promotes: false,
    })
}

/// The carry of a lone sheet face given a plane parallel to its own, the same way round:
/// the translation along the normal onto it (the pin's `a_lone_lamina_face` with
/// `moved_surface_on_own_frame` and `net_moved_translation`). Every edge of such a face is
/// its alone, so none is met again from a neighbour's surface; the face moves whole onto the
/// given plane (the pin's keeps its own parameterisation, plane or net, moved along the
/// normal). Parallel means within the resolution over the face's extent ([`lone_lift`]): a
/// plane tilted by rounding carries. `None` for anything else: one pair, a face on a plane
/// or a net, and a face no other face meets at an edge or a vertex.
fn lone_sheet_carry(body: &Brep, with: &[(FaceId, Surface)]) -> Option<Carry> {
    let [(g, Surface::Plane(new))] = with else {
        return None;
    };
    let face = body.face(*g)?;
    for u in face.uses() {
        let edge = u.edge();
        for v in edge.ends() {
            let vx = body.vertex(v)?;
            if !vx.edges().all(|e| e.fins().all(|f| f.face == *g)) {
                return None;
            }
        }
        if !edge.fins().all(|f| f.face == *g) {
            return None;
        }
    }
    let z = new.frame().z().as_vec();
    let t = lone_lift(face, z, new.frame().origin(), body.resolution().zone().mm())?;
    Some(Carry {
        map: Affine::translation(z * t),
        faces: BTreeSet::from([*g]),
        still: BTreeSet::new(),
        // no face beside it to continue it for
        promotes: false,
    })
}

/// How far along `z` a face on a plane or a net is carried onto the plane through `at`
/// normal to `z`: `t` such that every point of the face, moved by `t z`, is proved within
/// `zone` of that plane. Its points' heights along `z` are enclosed in rounded interval
/// arithmetic: a plane face's as its surface's axes' tilts over the face's uv box (the tilt
/// times the face's size), a net's as its control points' (the surface is a convex blend of
/// them). `None` where the enclosed spread with the carry's rounding is past `zone`, or the
/// face's normal (a plane's axis, a net's at the middle of its domain) is not proved within
/// a right angle of `z`.
fn lone_lift(face: Face<'_>, z: Vec3, at: Point3, zone: f64) -> Option<f64> {
    let iv = Ivl::from;
    let dot = |a: [Ivl; 3]| {
        a[0].mul_ulp(iv(z.x))
            .add_ulp(a[1].mul_ulp(iv(z.y)))
            .add_ulp(a[2].mul_ulp(iv(z.z)))
    };
    let exact = |v: Vec3| [iv(v.x), iv(v.y), iv(v.z)];
    let diff = |p: Point3, q: Point3| {
        [
            iv(p.x).sub_ulp(iv(q.x)),
            iv(p.y).sub_ulp(iv(q.y)),
            iv(p.z).sub_ulp(iv(q.z)),
        ]
    };
    // The heights over `from` of the face's points, along `z`.
    let (from, rise) = match face.surface() {
        Surface::Plane(old) => {
            let f = old.frame();
            if !dot(exact(f.z().as_vec())).is_positive() {
                return None;
            }
            let uv = face.uv_box()?;
            let u = Ivl::new(uv.x_min(), uv.x_max());
            let v = Ivl::new(uv.y_min(), uv.y_max());
            let rise = u
                .mul_ulp(dot(exact(f.x().as_vec())))
                .add_ulp(v.mul_ulp(dot(exact(f.y().as_vec()))));
            (f.origin(), rise)
        }
        s @ Surface::Nurbs(net) => {
            let up = s.normal(net.domain().mid(), [Approach::Above; 2])?;
            if !dot(exact(up.as_vec())).is_positive() {
                return None;
            }
            let mut points = net
                .points()
                .points()
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z));
            let first = points.next()?;
            let rise = points.fold(iv(0.0), |r, p| r.hull(dot(diff(p, first))));
            (first, rise)
        }
        _ => return None,
    };
    let gap = dot(diff(at, from));
    let zz = dot(exact(z));
    if !zz.is_positive() {
        return None;
    }
    let t = (gap.mid() - rise.mid()) / zz.mid();
    // Each carried point's height over the plane through `at`, along `z`: its distance
    // times |z|.
    let off = rise.add_ulp(iv(t).mul_ulp(zz)).sub_ulp(gap);
    (t.is_finite() && off.mag() <= zone * zz.sqrt().lo).then_some(t)
}

/// [`replace_faces`], with the new curve of each edge of `given` taken as it is instead of
/// met again (module docs, row `PF81`). Each curve must run as its old edge did and lie on
/// both its faces' new surfaces; an edge the replacement does not change ignores its entry. The
/// vertices of `body` between two edges stay, also where both pieces come to lie on one curve: the
/// faces are only read on other surfaces, and the caller's edges are still to be found.
///
/// # Errors
///
/// As [`replace_faces`].
pub fn replace_faces_given(
    body: &Brep,
    with: &[(FaceId, Surface)],
    given: BTreeMap<EdgeId, Curve>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let known = Known {
        given,
        passing: true,
        keep_pieces: true,
        ..Known::default()
    };
    replace_open(body, with, known, cx).map(|(done, _)| done)
}

/// What the caller knows of the new geometry: the rigid carry ([`Carry`]) and the given
/// edges ([`replace_faces_given`]).
#[derive(Default)]
pub(crate) struct Known {
    /// Whether a vertex of the body between two edges stays where their curves come out as one
    /// ([`replace_faces_given`]).
    pub(crate) keep_pieces: bool,
    pub(crate) carry: Option<Carry>,
    pub(crate) given: BTreeMap<EdgeId, Curve>,
    /// The records of given edges whose curves the caller took by a sampled method
    /// ([`replace_faces_opened`]): each such edge is written with its record, so its pcurves
    /// are fitted within it.
    pub(crate) records: BTreeMap<EdgeId, Arc<Recorded>>,
    /// The certified fit accuracies of new surfaces that are fitted nets
    /// ([`replace_faces_opened`]).
    pub(crate) fits: BTreeMap<FaceId, Accuracy>,
    /// Smooth vertices' images ([`replace_faces_crossing`]).
    pub(crate) images: BTreeMap<VertexId, Point3>,
    /// How the result is finished, as the caller decides.
    pub(crate) finish: Finish,
    /// A shell's open faces ([`replace_faces_opened`]).
    pub(crate) open: BTreeSet<FaceId>,
    /// Whether an edge whose new ends come in the other order runs the other way
    /// ([`Work::inverts`]).
    pub(crate) inverts: bool,
    /// Whether an edge the change leaves on its line may close or flip as well
    /// ([`Work::passing`]).
    pub(crate) passing: bool,
    /// Whether the body is the result or one on the way to it.
    pub(crate) stage: Stage,
    /// The margins the caller sizes its faces' sections by ([`replace_faces_opened`]).
    pub(crate) reaches: BTreeMap<FaceId, f64>,
    /// The walls the caller opens at edges whose faces part along them ([`replace_faces_walled`]).
    pub(crate) walls: BTreeMap<EdgeId, Opening>,
    /// Whether a replaced face's touches are parted up front ([`Offsetting`]).
    pub(crate) pinches: Pinches,
    /// The definitions some new surfaces' nets follow ([`replace_faces_opened`]).
    pub(crate) definitions: Vec<Arc<Procedural>>,
    /// How far each face moves ([`replace_faces_opened`]).
    pub(crate) moves: Moves,
    /// The work the replacement's tries did so far, whatever came of them.
    pub(crate) spent: u64,
    /// The work of the last try that made a body, less what its report says: a replacement reports the
    /// meetings it asked for and not what each took.
    pub(crate) untold: u64,
    /// The faces the last try cut the seam of.
    pub(crate) cut: SeamsCut,
}

/// The faces whose seam a replacement cut, every crossing of it decided ([`cut_seam`]), with the surface each had then: none of the face's other edges crosses a piece of its
/// seam that is left. Of a face on another surface since then nothing is known. Where the reading owes a
/// debt, which the result carries, only [`Proofs::Sample`] takes the decision ([`stands`]).
pub(crate) type SeamsCut = BTreeMap<FaceId, Surface>;

/// Whether a decision that owes `owed` is taken under `proofs`: none of a sample is, but under
/// [`Proofs::Sample`].
fn stands(owed: &[Owed], proofs: Proofs) -> bool {
    owed.is_empty() || proofs.samples()
}

/// What a replacement met again: for its caller's checks of the loops.
pub(crate) struct Met {
    /// The faces whose loops were met again.
    pub(crate) faces: BTreeSet<FaceId>,
    /// Those whose seam was cut, until a face is rebuilt.
    pub(crate) cut: SeamsCut,
    /// The seams written the other way round, their ends past each other ([`Work::seam_passes`]).
    passed: BTreeSet<EdgeId>,
    /// The work the replacement's report leaves out ([`Known::untold`]).
    untold: u64,
}

/// Whether a replacement parts a replaced face's touches before it moves anything
/// ([`touches_parting`]): the pin does in its local operation, not in a shell or solid offset
/// ([`Offsetting`]).
#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(crate) enum Pinches {
    /// Parted where their walls part (the pin's `split_moved_face_pinches`).
    #[default]
    Part,
    /// Kept: the replacement places each vertex as it is, and parts a touch only where it is
    /// refused at it ([`crate::part`]).
    Kept,
}

/// How a replacement's result is finished.
#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub(crate) enum Finish {
    /// Its closed shells' orientation checked ([`replace_faces`], the edit stages, draft).
    #[default]
    Oriented,
    /// The offset's ([`replace_faces_crossing`]): where a plane face's loops cross, the
    /// body is the pin's offset temporary, finished without the orientation check.
    Crossing,
}

/// What a replacement's body is for.
#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub(crate) enum Stage {
    /// The result.
    #[default]
    Final,
    /// A body on the way to another ([`replace_step`]). An edge that meets a round where its
    /// tangent line ends is not exchanged with the arc past it: the space a face sweeps would
    /// else be made where the faces beside it have yet to move, and leave a sliver on the round
    /// that they take away.
    Step,
}

/// Faces of a body that one rigid map moves together (research 78 LO3s): every edge between
/// two of them, and every vertex all of whose faces are among them, is carried by the map
/// instead of being met again. Built by [`move_faces`](crate::move_faces), which knows the
/// map; each face's new surface must be its old one's image under it (or the old one, where
/// the map leaves it in place).
pub(crate) struct Carry {
    /// The rigid map.
    pub(crate) map: Affine,
    /// The faces it moves.
    pub(crate) faces: BTreeSet<FaceId>,
    /// Faces beside those whose surfaces it leaves in place, none of them replaced: an edge between
    /// one and a face it moves is carried too, so a round slides along its other wall with no
    /// tangent meet (row PF11620). An edge or a vertex among these alone stays as it is.
    pub(crate) still: BTreeSet<FaceId>,
    /// Whether a net among them may be read as another surface to be continued as that
    /// ([`Cx::promotes`]).
    pub(crate) promotes: bool,
}

/// [`replace_faces`], with the faces of `carry` moved by its map, and each touched plane
/// face's loops checked ([`loops_hold`]): the face move's own replacement.
pub(crate) fn replace_carrying(
    body: &Brep,
    with: &[(FaceId, Surface)],
    carry: Option<Carry>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let mut known = Known {
        carry,
        passing: true,
        ..Known::default()
    };
    known.moves.passed = Some(BTreeSet::new());
    let (done, mut met) = replace_open(body, with, known, cx)?;
    // The pin's local operation resolves the crossing loops of the faces it met again
    // (`resolve_crossing_loops`, #32203: a bore's wall moved through a side), as
    // [`replace_faces`] does; the asked faces are the ones it moves.
    let moved: BTreeSet<FaceId> = with.iter().map(|(f, _)| *f).collect();
    let done = broken_out(done, &mut met, cx)?;
    let done = match crate::crossing::resolve_crossing_loops(&done.body, &met.faces, &moved, cx)? {
        Some(r) => {
            met.cut.clear();
            done.then(r.kind())
        }
        None => done,
    };
    let nothing = BTreeMap::new();
    loops_hold_read(body, &done.body, &met.faces, (&nothing, &met.cut), cx)?;
    Ok(done)
}

/// [`replace_carrying`] before the plane faces' loops are checked ([`loops_hold`]), with
/// the faces whose loops were met again: for a caller with its own, more precise check of
/// the same faces to run first. The wrapping neighbours of the replaced faces have their
/// seams turned clear of their loops first and turned back after (research 80 `SE1d`).
pub(crate) fn replace_open(
    body: &Brep,
    with: &[(FaceId, Surface)],
    mut known: Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, Met), LocalError> {
    let (done, faces) = replace_opening(body, with, &mut known, cx)?;
    let met = Met {
        faces,
        cut: known.cut,
        passed: known.moves.passed.unwrap_or_default(),
        untold: known.untold,
    };
    Ok((done, met))
}

/// [`replace_open`], what it learns left in `known`.
fn replace_opening(
    body: &Brep,
    with: &[(FaceId, Surface)],
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<Parted, LocalError> {
    let replaced: BTreeSet<FaceId> = with
        .iter()
        .filter(|(f, s)| body.face(*f).is_some_and(|g| g.surface() != s))
        .map(|(f, _)| *f)
        .collect();
    if replaced.is_empty() || body.resolution() != cx.doc.resolution() {
        return replace_core(body, with, known, cx);
    }
    // A union's closed crevice that the replacement parts is opened into its touch first
    // (PF3101, [`crate::crevice`]), decided from the geometry; the opening is kept.
    // perf: one look at each replaced cylinder face's line edges; an opened crevice is one
    // draft more.
    let mut budget = cx.budget();
    let opened = crate::crevice::reopen(body, with, &replaced, cx, &mut budget);
    if opened.is_err() {
        let spent = budget.used().min(budget.limit());
        cx.scratch.note_unreported(spent);
    }
    let Some(opened) = opened? else {
        return replace_placed(body, with, &replaced, known, cx);
    };
    let with = known.pieces(with, &opened.pieces);
    let mut replaced = replaced;
    for &(of, made) in &opened.pieces {
        if replaced.contains(&of) {
            replaced.insert(made);
        }
    }
    let (done, touched) = replace_placed(&opened.body, &with, &replaced, known, cx)?;
    let changes = opened.changes.then(done.changes, &done.body, |o| o);
    Ok((Done::new(done.body, changes, done.report), touched))
}

impl Known {
    /// `with`, and what is known of its faces, for a body in which each of `pieces` is a new face made
    /// of the one before it (row `PF12548`): the piece goes where that face was to go. Left where it was,
    /// the top of the second of two touching bosses runs a shell's cavity through that boss's lid.
    fn pieces(
        &mut self,
        with: &[(FaceId, Surface)],
        pieces: &[(FaceId, FaceId)],
    ) -> Vec<(FaceId, Surface)> {
        let mut to: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
        let mut with = with.to_vec();
        for &(of, made) in pieces {
            if let Some(&s) = to.get(&of) {
                to.insert(made, s);
                with.push((made, s.clone()));
            }
            if let Some(&fit) = self.fits.get(&of) {
                self.fits.insert(made, fit);
            }
            if let Some(&reach) = self.reaches.get(&of) {
                self.reaches.insert(made, reach);
            }
            if let Some(&along) = self.moves.along.get(&of) {
                self.moves.along.insert(made, along);
            }
            if self.open.contains(&of) {
                self.open.insert(made);
            }
        }
        with
    }
}

/// [`replace_open`] past its crevice step.
fn replace_placed(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    // A sphere cap whose pole a moved plane leaves is placed about its rim's axis first
    // (the pin's `clear_sphere_poles`); the placement is kept.
    let placed = crate::seams::poles::clear(body, with, replaced, cx);
    let body = placed.as_ref().map_or(body, |(b, _)| b);
    let first = match crate::seams::clear(body, with, replaced, cx)? {
        None => replace_parting(body, with, known, cx),
        Some(cleared) => replace_parting(&cleared.body, with, known, cx)
            .map(|(done, touched)| (crate::seams::back(cleared, done, cx), touched)),
    };
    let (done, touched) = match first {
        // A spent budget or a stop is the answer, never retried (row PF6291).
        Err(refused @ (LocalError::Refused(_) | LocalError::Unsupported(_)))
            if !refused.spent() =>
        {
            seams_turned_clear(body, with, replaced, known, cx)?.ok_or(refused)?
        }
        other => other?,
    };
    let Some((_, first)) = placed else {
        return Ok((done, touched));
    };
    let changes = first.then(done.changes, &done.body, |o| o);
    Ok((Done::new(done.body, changes, done.report), touched))
}

/// A replacement made and the faces whose loops were met again ([`replace_parting`]).
type Parted = (Done<Replaced>, BTreeSet<FaceId>);

/// The pin's own retry of a refused replacement (`local_operation_for_thread`, its
/// `Attempt::SeamsTurnedClear` after `Attempt::AsGiven`; row PF4886, retry RD99): the replaced
/// cylinders and cones turned clear of their loops' features, their new surfaces with them
/// ([`crate::seams::clear_moving`]), and the replacement run again on that body. A closed
/// section that a moved face's seam cuts in two (a pin whose seam a ball moves across) is then
/// found whole. `None` where no replaced face turns or the second try is refused too (the
/// first refusal stands); a result it builds owes [`Owed::PinRetry`]. A stop or a spent
/// budget ([`LocalError::spent`]) is passed on, never hidden behind the first refusal (row
/// PF6291).
/// The pin's torus arms (`clear_torus_gap_seams` round the axis, `clear_torus_rim_seams`) and
/// its open-band cone arm are not needed (PF4897): [`crate::seams::clear`] turns every wrapping
/// neighbour clear of its loops before the first try, and a section that closes on a point is
/// read across its closure, so each of the pin's cases builds on the first try.
/// perf: a refused replacement whose replaced cylinders or cones turn pays one more seam
/// placement per such face and a second replacement.
fn seams_turned_clear(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<Option<Parted>, LocalError> {
    let Some((cleared, aligned)) = crate::seams::clear_moving(body, with, replaced, cx)? else {
        return Ok(None);
    };
    let (done, touched) = match replace_parting(&cleared.body, &aligned, known, cx) {
        Ok(made) => made,
        // a defect of the rerun, a stop or a spent budget is not hidden by the first refusal
        // (PF9764)
        Err(e) if !e.refused() => return Err(e),
        Err(_) => return Ok(None),
    };
    cx.scratch.owe(Owed::PinRetry, None);
    let done = crate::seams::back(cleared, done, cx);
    // on what the two tries have left of the edit's budget, and told whatever comes of it
    let mut budget = cx.budget();
    budget.record(known.spent);
    let laid = moved_seams_back(done, with, &aligned, (&mut known.cut, &mut budget), cx);
    let spent = budget.used().saturating_sub(known.spent);
    known.spent = budget.used();
    match laid {
        Ok(mut done) => {
            done.report.work = done.report.work.saturating_add(spent);
            Ok(Some((done, touched)))
        }
        Err(e) => {
            cx.scratch.note_unreported(spent);
            Err(e)
        }
    }
}

/// `done`, the replacement made with moved walls' seams turned clear (`aligned`), with each such wall's
/// seam laid where the caller's own surface has it (`with`), cut across the holes it runs through
/// there (row `PF12950`, [`scx_brep::seam::turn_seam_onto`]). A wall whose seam cannot be laid there
/// keeps the turned one, as a kept neighbour does ([`crate::seams::back`]): it moves no point. `budget` pays
/// for each wall laid, for the finish by the body's slots, and for the changes put together.
///
/// # Errors
///
/// [`LocalError::Stopped`], or the spent budget's cause.
fn moved_seams_back(
    done: Done<Replaced>,
    with: &[(FaceId, Surface)],
    aligned: &[(FaceId, Surface)],
    (cut, budget): (&mut SeamsCut, &mut Budget),
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    use scx_brep::seam::SeamError;
    let mut draft = done.body.edit();
    let (mut laid, mut owes, mut decided) = (false, Vec::new(), Vec::new());
    for ((f, own), (_, turned)) in with.iter().zip(aligned) {
        crate::seams::turn(budget, cx.stop)?;
        if own == turned || done.body.face(*f).is_none_or(|g| g.surface() != turned) {
            continue;
        }
        // perf: a second writing of each wall a retry turned and of its rims' other faces
        match scx_brep::seam::turn_seam_onto(&mut draft, *f, own, cx.doc, budget, cx.stop) {
            Ok(scx_brep::seam::SeamCut { cut: holes, owed }) => {
                laid = true;
                if holes && stands(&owed, cx.settings.proofs) {
                    decided.push((*f, own.clone()));
                }
                owes.extend(owed);
            }
            Err(e) => match seam_refusal(&e, *f, budget) {
                spent if !spent.refused() => return Err(spent),
                // a seam kept for its rims or an undecided crossing owes nothing, a refused writing does
                _ if matches!(e, SeamError::SeamShape { .. } | SeamError::Undecided { .. }) => {}
                _ => cx.scratch.owe(Owed::ScxRetry, None),
            },
        }
    }
    if !laid {
        return Ok(done);
    }
    let stop = cx.stop;
    let mut pay = |n: usize| Meter::new(budget, stop).spend(n);
    let body = &done.body;
    pay(body.face_slots() + body.edge_slots() + body.vertex_slots())?;
    let Ok((body, more)) = draft.finish(cx.doc) else {
        cx.scratch.owe(Owed::ScxRetry, None);
        return Ok(done);
    };
    for owed in owes {
        cx.scratch.owe(owed, None);
    }
    let changes = done.changes.then_by(more, &body, |o| o, pay)?;
    cut.extend(decided);
    Ok(Done::new(body, changes, done.report))
}

/// [`replace_open`] past its seam step. A touch of a replaced face whose walls do not meet
/// again on its new surface ([`pinch_at`]) is parted before the replacement, as the pin's
/// `split_moved_face_pinches` splits it before it moves anything (#24992); where the
/// replacement is then refused at walls that touch along an edge, it runs again with the touch
/// parted ([`crate::part`]).
fn replace_parting(
    body: &Brep,
    with: &[(FaceId, Surface)],
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    let new: BTreeMap<FaceId, Surface> = with
        .iter()
        .filter(|(f, s)| body.face(*f).is_some_and(|g| g.surface() != s))
        .cloned()
        .collect();
    let parting = match known.pinches {
        Pinches::Part => touches_parting(body, &new, cx)?,
        Pinches::Kept => BTreeSet::new(),
    };
    if !parting.is_empty()
        && let Some(parted) = crate::part::part(body, &new, Some(&parting), cx)?
    {
        return replace_parted(body, parted, with, known, cx);
    }
    let refused = match replace_core(body, with, known, cx) {
        Err(
            e @ (LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::NonManifold {
                ..
            }))
            | LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
                ..
            }))),
        ) => e,
        other => return other,
    };
    // Owed::ScxRetry (PF1652): scx's own fallback, not the pin's. The replacement refused at
    // walls that touch along an edge (`NonManifold`, four fins at an edge) or a gap that does
    // not close runs again with every touch parted ([`crate::part`]); the pin decides its
    // parting up front (`split_moved_face_pinches` / `split_kept_face_pinches`, ported in
    // [`touches_parting`]). Owed where the parted rerun's result is taken; removing it means
    // deciding the edge touches up front too (PF1652).
    let Some(made) = parted_whole(body, with, new, known, cx)? else {
        return Err(refused);
    };
    match made {
        Err(e @ LocalError::Refused(_)) => Err(e),
        // a stop, a spent budget (PF6291) or a defect (PF9764) is the rerun's answer, never the
        // first refusal
        Err(e) if !e.refused() => Err(e),
        Err(_) => Err(refused),
        held => {
            cx.scratch.owe(Owed::ScxRetry, None);
            held
        }
    }
}

/// The replacement with every touch of `body` parted ([`crate::part`]), a face in lobes at one in
/// its pieces first ([`crate::crevice::lobes_at`]); `None` where no touch parts.
fn parted_whole(
    body: &Brep,
    with: &[(FaceId, Surface)],
    new: BTreeMap<FaceId, Surface>,
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<Option<Result<Parted, LocalError>>, LocalError> {
    let mut budget = cx.budget();
    let lobes = crate::crevice::lobes_at(body, &new, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    let Some(lobes) = lobes? else {
        let parted = crate::part::part(body, &new, None, cx)?;
        return Ok(parted.map(|parted| replace_parted(body, parted, with, known, cx)));
    };
    let mut new = new;
    for &(of, made) in &lobes.pieces {
        if let Some(s) = new.get(&of).cloned() {
            new.insert(made, s);
        }
    }
    let Some(parted) = crate::part::part(&lobes.body, &new, None, cx)? else {
        return Ok(None);
    };
    let with = known.pieces(with, &lobes.pieces);
    let made = replace_parted(&lobes.body, parted, &with, known, cx).map(|(done, touched)| {
        let changes = lobes.changes.then(done.changes, &done.body, |o| o);
        (Done::new(done.body, changes, done.report), touched)
    });
    Ok(Some(made))
}

/// The replacement on `parted`, every face that held a parted vertex proved to bound a region
/// and every touched plane face's loops checked ([`judge_loops`]). For the offset
/// ([`Finish::Crossing`]) a plane face whose loops cross one another is left to the caller,
/// which meets its faces through crossing loops (the pin's `resolve_crossing_loops`), as on a
/// body with no touch.
fn replace_parted(
    body: &Brep,
    parted: crate::part::Parted,
    with: &[(FaceId, Surface)],
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    // A curve given for a touch is none of its pieces'.
    known
        .given
        .retain(|&e, _| body.edge(e).is_some_and(|e| e.fins().len() <= 2));
    let crossings = if known.finish == Finish::Crossing {
        Crossings::Left
    } else {
        Crossings::Refused
    };
    let (done, touched) = replace_core(&parted.body, with, known, cx)?;
    judge_loops(
        (&parted.body, &done.body),
        &parted.shared,
        (Judge::Proved, crossings),
        &known.cut,
        cx,
    )?;
    judge_loops(
        (&parted.body, &done.body),
        &touched,
        (Judge::Seen, crossings),
        &known.cut,
        cx,
    )?;
    let changes = parted.changes.then(done.changes, &done.body, |o| o);
    Ok((Done::new(done.body, changes, done.report), touched))
}

/// The vertices where a face of `new` touches itself and whose walls do not meet again on
/// its new surface ([`Pinch::Parts`]): those the replacement parts first.
fn touches_parting(
    body: &Brep,
    new: &BTreeMap<FaceId, Surface>,
    cx: &Cx<'_>,
) -> Result<BTreeSet<VertexId>, LocalError> {
    let mut at: BTreeSet<VertexId> = BTreeSet::new();
    for &f in new.keys() {
        if let Some(face) = body.face(f) {
            at.extend(face.uses().map(|u| u.start().id()));
        }
    }
    let mut parting = BTreeSet::new();
    if at.is_empty() {
        return Ok(parting);
    }
    let mut budget = cx.budget();
    let surface = |f: FaceId| {
        new.get(&f)
            .or_else(|| body.face(f).map(Face::surface))
            .cloned()
    };
    let res = body.resolution();
    for v in at {
        if pinch_at(
            body,
            v,
            &|f| new.contains_key(&f),
            &surface,
            res,
            &mut budget,
            cx.stop,
        )? == Pinch::Parts
            || kept_touch_parts(body, v, new, res, &mut budget, cx.stop)?
        {
            parting.insert(v);
        }
    }
    Ok(parting)
}

/// Whether a face the replacement keeps touches itself at `v` (a loop passes `v` twice, not at
/// a seam's end, or two loops pass it: [`touch::touches`]) where the replacement moves one
/// side's corner off the vertex and leaves the other's on it: a replaced face across exactly one
/// side moves off `v` past the coincidence reach of the vertex's accuracy (the pin's
/// `split_kept_face_pinches` with its local operation's `parts`, the pin's
/// `moves(..) > tolerance` read as `within_coincidence_tol`, PF1179). A side of the touch runs
/// from one pass through `v` to the next; the faces across it are those across its first and
/// last use ([`touch::across`]). A vertex passed three times or more is read as the pin reads
/// it, by its first touches ([`touch`]). A boss's wall moved in beside a notch's corner (a plate's underside
/// whose outline touches itself there): the boss's corner leaves the notch's, and one vertex on
/// the notch's walls, which stay, cannot stand for both.
fn kept_touch_parts(
    body: &Brep,
    v: VertexId,
    new: &BTreeMap<FaceId, Surface>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let acc = vx.accuracy().map_or(Accuracy::ZERO, |r| r.acc);
    let old = vx.point();
    let size = old.x.abs().max(old.y.abs()).max(old.z.abs());
    // A face passing `v` twice uses its edges there four times (counting a closed edge's two
    // ends): only those faces' loops are walked.
    let mut fins_at: BTreeMap<FaceId, usize> = BTreeMap::new();
    for e in vx.edges() {
        // A closed edge at `v` is used leaving and arriving there.
        let ends = if e.ends() == [v, v] { 2 } else { 1 };
        for f in e.fins() {
            *fins_at.entry(f.face).or_default() += ends;
        }
    }
    for (&g, _) in fins_at
        .iter()
        .filter(|&(g, &n)| n >= 4 && !new.contains_key(g))
    {
        let Some(face) = body.face(g) else {
            continue;
        };
        // Each touch the pin reads at `v` ([`touch::touches`]): a loop through it twice (not at
        // a seam's end) gives its first two passes, two loops their first passes.
        for sides in touch::touches(face, v) {
            let mut moves = [false; 2];
            for (side, moving) in sides.iter().zip(&mut moves) {
                for h in touch::across(body, face, side)? {
                    let Some(s) = new.get(&h) else {
                        continue;
                    };
                    if *moving {
                        continue;
                    }
                    let d = s.invert(old, None, None, budget, stop)?.foot().distance;
                    *moving = !within_coincidence_tol(res, d, acc, Accuracy::ZERO, size);
                }
            }
            if moves[0] != moves[1] {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// How a replaced face's loops stand at a vertex ([`pinch_at`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Pinch {
    /// No replaced face's loops pass it more than once (a seam's end is passed twice by one
    /// loop round its seam, and is no touch).
    No,
    /// A touch whose walls all pass within the vertex's reach of the point of the face's new
    /// surface nearest it: that point, the touch kept whole (the pin's `walls_meet`).
    Kept(Point3),
    /// A touch whose sides' walls have, at the vertex, the same outward normals as each other
    /// (walls tangent through it, a boss inside a block's side): their offsets by the move do
    /// not part, so the pin keeps the vertex (`split_moved_face_pinches` where
    /// `sides_offset_apart` is false), and it is placed as any other, where the walls meet the
    /// new surface on their common tangent line, not at the foot (PF1978).
    Together,
    /// A touch some wall leaves and whose sides' offsets part: the walls part there (the pin's
    /// `split_moved_face_pinches`).
    Parts,
}

/// Where vertex `v` is a touch of a replaced face (its loops pass `v` more than once, as
/// below two pins whose sides touch), whether every other face there passes within the
/// vertex's reach of the point of that face's new surface nearest `v` (the pin's
/// `walls_meet` in `split_moved_face_pinches`, #24992): the coincidence reach of the vertex's
/// recorded accuracy (`within_coincidence_tol`, the pin's `within_contact_tol` at the vertex's
/// tolerance, PF1179). The walls touch at the vertex only within it, so the exact meet of all of them,
/// where a seam of the boolean that made the touch left them a lens apart, would part the
/// touch into two crossings of its loops; the foot stands where the touch stood, on the
/// face's new surface. A wall the replacement moves too is read on its new surface (the
/// pin's #25285 review). Each surface is read whole (an analytic one, or a NURBS one past
/// its face), as the pin extends each wall to reach the foot. A touch whose sides' offsets by
/// the move do not part ([`touch::sides_offset_apart`]) is neither kept at the foot nor parted:
/// its walls are tangent through the vertex, which is placed as any other
/// ([`Pinch::Together`]).
/// `replaced` names the replaced faces and `surface` gives each face's surface as the
/// replacement reads it.
fn pinch_at(
    body: &Brep,
    v: VertexId,
    replaced: &dyn Fn(FaceId) -> bool,
    surface: &dyn Fn(FaceId) -> Option<Surface>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Pinch, LocalError> {
    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for e in vx.edges() {
        if e.fins().len() == 0 {
            return Err(ReplaceUnsupported::NonManifold { edge: e.id() }.into());
        }
        faces.extend(e.fins().map(|f| f.face));
    }
    // A pass of the face's loops through `v`: a use that starts there.
    let touch = |x: Face<'_>| {
        let at: Vec<EdgeId> = x
            .uses()
            .filter(|u| u.start().id() == v || u.end().id() == v)
            .map(|u| u.record().edge)
            .collect();
        let seam = at
            .iter()
            .enumerate()
            .any(|(i, e)| at.iter().skip(i + 1).any(|g| g == e));
        !seam && x.uses().filter(|u| u.start().id() == v).count() > 1
    };
    let Some(f) = faces
        .iter()
        .copied()
        .find(|&f| replaced(f) && body.face(f).is_some_and(touch))
    else {
        return Ok(Pinch::No);
    };
    let acc = vx.accuracy().map_or(Accuracy::ZERO, |r| r.acc);
    let old = vx.point();
    let s = surface(f).ok_or_else(|| absent(f.into()))?;
    let foot = s.point(s.invert(old, None, None, budget, stop)?.foot().at);
    let size = foot.x.abs().max(foot.y.abs()).max(foot.z.abs());
    // The pin keeps a touch whose sides' offsets by the move do not part
    // (`sides_offset_apart`, the move the distance from the vertex to the new surface): the
    // walls are tangent through the vertex, which is placed as any other where they all meet
    // the new surface, not at the foot ([`Pinch::Together`]).
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let reach = (foot - old).length();
    let touches = touch::touches(face, v);
    let mut apart = touches.is_empty();
    for sides in &touches {
        if !apart {
            apart = touch::sides_offset_apart(body, face, v, sides, reach, budget, stop)?;
        }
    }
    if !apart {
        return Ok(Pinch::Together);
    }
    for &g in faces.iter().filter(|&&g| g != f) {
        let wall = surface(g).ok_or_else(|| absent(g.into()))?;
        let d = wall.invert(foot, None, None, budget, stop)?.foot().distance;
        if !within_coincidence_tol(res, d, acc, Accuracy::ZERO, size) {
            return Ok(Pinch::Parts);
        }
    }
    Ok(Pinch::Kept(foot))
}

/// A section of edge `edge`'s new surfaces the general method did not finish, as the
/// replacement's error: a stop is [`LocalError::Stopped`] and a budget that ran out (a short
/// charge in the trace or in its Sample refit) the operation's exhaustion
/// ([`CurveError::Exhausted`], kind [`ErrorKind::Exhausted`](scx_num::error::ErrorKind)),
/// never [`ReplaceUnsupported::Section`], which a refusal retry would take for a geometric
/// refusal and run again on a fresh budget (row PF6291, t2's review 1221zzRU).
pub(crate) fn section_error(edge: EdgeId, cause: SsiError) -> LocalError {
    match cause {
        SsiError::Stopped => LocalError::Stopped,
        SsiError::Budget(x) => CurveError::Exhausted(x).into(),
        cause => ReplaceUnsupported::Section { edge, cause }.into(),
    }
}

/// One run of [`replace_open`] on the body as it is. What it spent before it failed is noted, but
/// for a unit past its budget, which did not run.
fn replace_core(
    body: &Brep,
    with: &[(FaceId, Surface)],
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    let mut budget = cx.budget();
    let made = replace_once(body, with, known, &mut budget, cx);
    known.spent = known.spent.saturating_add(budget.used());
    if let Ok((done, _)) = &made {
        known.untold = budget.used().saturating_sub(done.report.work);
    } else {
        let spent = budget.used().min(budget.limit());
        cx.scratch.note_unreported(spent);
    }
    made
}

/// [`replace_core`] on `budget`.
#[expect(
    clippy::too_many_lines,
    reason = "one replacement: the new surfaces, the edges and corners on them, and the faces put back"
)]
fn replace_once(
    body: &Brep,
    with: &[(FaceId, Surface)],
    known: &mut Known,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(LocalRefusal::OtherDocument.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    // nothing of a try before this one holds of its faces
    known.cut.clear();
    if let Some(passed) = &mut known.moves.passed {
        passed.clear();
    }
    // a test's forced section error in this run ([`retry_tests`])
    #[cfg(test)]
    if let Some(e) = retry_tests::enter(body, budget, cx.stop) {
        return Err(e);
    }
    let mut work = Work {
        carry: known.carry.take(),
        given: std::mem::take(&mut known.given),
        images: std::mem::take(&mut known.images),
        moves: std::mem::take(&mut known.moves),
        // kept for another run (the seams' second try, `seams_turned_clear`)
        open: known.open.clone(),
        inverts: known.inverts,
        passing: known.passing,
        stage: known.stage,
        sampled: Some(Sampled::under(cx.settings.proofs)),
        fits: std::mem::take(&mut known.fits),
        definitions: std::mem::take(&mut known.definitions),
        reaches: known.reaches.clone(),
        walls: known.walls.clone(),
        ..Work::new(body, res, budget, cx.stop)
    };
    for (face, surface) in with {
        let old = body.face(*face).ok_or(LocalRefusal::NoFace(*face))?;
        if work.new.contains_key(face) {
            return Err(ReplaceRefusal::Repeated { face: *face }.into());
        }
        if surface != old.surface() {
            work.new.insert(*face, surface.clone());
        }
    }
    if work.new.is_empty() {
        let (same, changes) = body
            .edit()
            .finish(cx.doc)
            .map_err(|u| LocalDefect::Finish(u.cause))?;
        return Ok((Done::new(same, changes, Report::empty(0)), BTreeSet::new()));
    }
    if matches!(known.finish, Finish::Oriented)
        && work.given.is_empty()
        && work.images.is_empty()
        && known.open.is_empty()
    {
        crate::seams::align_rims(&mut work, with)?;
    }
    let planned = match work.plan() {
        // A continued surface far from its patch can be too loose to certify a trace there (a
        // fitted net's polynomial continuation, say): the sections are cut over the surfaces'
        // own domains instead, and a hit past them is the gap refusal.
        Err(LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::Section {
            cause: SsiError::Uncertified { .. },
            ..
        }))) if !work.wide.is_empty() => {
            work.wide.clear();
            work.owed.clear();
            work.traced.clear();
            work.no_wide = true;
            work.sampled = Some(Sampled::under(cx.settings.proofs));
            work.plan()
        }
        other => other,
    };
    // Given back for another run.
    known.carry = work.carry.take();
    known.given = std::mem::take(&mut work.given);
    known.images = std::mem::take(&mut work.images);
    known.moves = std::mem::take(&mut work.moves);
    known.fits = std::mem::take(&mut work.fits);
    known.definitions = std::mem::take(&mut work.definitions);
    let plan = planned?;
    let calls = work.calls;
    let new = std::mem::take(&mut work.new);
    let Sampled {
        edges: sampled,
        touches,
        caps,
        saddle,
        unbuilt,
        ..
    } = work.sampled.take().unwrap_or_default();
    for m in unbuilt {
        cx.settle_mark(m, None);
    }
    let balls = std::mem::take(&mut work.balls);
    let mut dropped_from: Vec<FaceId> = Vec::new();
    for &e in &plan.dropped {
        dropped_from.extend(
            body.edge(e)
                .ok_or_else(|| absent(e.into()))?
                .fins()
                .map(|f| f.face),
        );
    }
    let wide = std::mem::take(&mut work.wide);
    let mut owes = std::mem::take(&mut work.owed);
    let mut draft = body.edit();
    work.note_traces(&mut draft);
    for (face, surface) in new.iter().chain(&wide) {
        let rec = draft
            .face_mut(*face)
            .ok_or_else(|| absent((*face).into()))?;
        rec.surface = wide.get(face).unwrap_or(surface).clone();
    }
    for (v, p) in &plan.vertices {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        rec.point = *p;
        // A touch kept whole stands within its accuracy of every wall, as it stood. A vertex
        // placed on an unchanged edge's recorded run stands within that edge's record of each
        // face the edge bounds, and takes it (row PF6282).
        if !plan.kept.contains(v) {
            let held = work
                .riding
                .get(v)
                .and_then(|r| body.edge(r.edge)?.accuracy())
                .map(|r| Arc::new(*r));
            scx_brep::op::rewrite(&mut rec.accuracy, held);
        }
    }
    for &f in &dropped_from {
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        for lp in &mut rec.loops {
            lp.uses.retain(|u| !plan.dropped.contains(&u.edge));
        }
    }
    for e in plan.dropped.iter().filter(|e| !balls.has(**e)) {
        let e = *e;
        draft.remove_edge(e).ok_or_else(|| absent(e.into()))?;
    }
    for (e, (curve, interval)) in &plan.edges {
        let geom: &mut EdgeGeom = draft.edge_mut(*e).ok_or_else(|| absent((*e).into()))?;
        geom.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: *interval,
        };
        // a traced branch taken by its sampled test, or a given curve with its caller's record
        scx_brep::op::rewrite(
            &mut geom.accuracy,
            match sampled.get(e) {
                Some(&taken) => Some(taken.record()),
                None => known.records.get(e).cloned(),
            },
        );
    }
    // An edge ended on a vertex at a saddle junction: the miss is the vertex's, owed its
    // reach's proof, never the edge's (research 98: an end miss is no distance from the
    // surfaces, so it must not loosen the edge's pcurves or its faces).
    for (v, miss) in saddle.values() {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        let mut r = saddle_end::record(*miss);
        if let Some(old) = rec.accuracy.as_deref() {
            r.acc = if old.acc > r.acc { old.acc } else { r.acc };
            r.basis = r.basis.join(old.basis);
        }
        rec.accuracy = Some(Arc::new(r));
    }
    // A vertex inside the ball about a crossing node of a traced section: its accuracy
    // covers the node run there ([`NodeRun`], row PF2491).
    let limit = res.zone().mm() * MAX_ACCURACY_RATIO;
    for (v, p) in &plan.vertices {
        let Some(acc) = work
            .node_runs
            .iter()
            .filter_map(|n| n.reach(*p))
            .reduce(f64::max)
        else {
            continue;
        };
        if !acc.is_finite() {
            return Err(ReplaceUnsupported::NodeRunPastLimit { vertex: *v }.into());
        }
        // Owed::NodeRunSampled (row PF3905, ruled 12-15): the pin's sampled traces carry no
        // limit on a node run's reach, its trace ending on the junction and the vertex taking
        // the tolerance its edges need. So under Defer and Sample a vertex whose run reaches
        // past the ratio limit takes the measured gap of its edges' ends as its accuracy, the
        // bound deferred; under Prove it is refused (the proved arm is row PF4367).
        let (acc, basis) = if acc > limit {
            let est = cx
                .fork_bound(
                    BoundSite::NodeRunSampled,
                    (),
                    |_, ()| Ok::<_, core::convert::Infallible>(None),
                    |_, lic, ()| sampled::node_run_end_gap(lic, body, &plan, *v, *p),
                )
                .unwrap_or_else(|never| match never {});
            let (gap, stamp) = cx.settle_bound(est, Some((*v).into()));
            let Some(gap) = gap else {
                return Err(ReplaceUnsupported::NodeRunPastLimit { vertex: *v }.into());
            };
            (gap, stamp.join(Basis::Measured))
        } else {
            (acc, Basis::Measured)
        };
        let Some(acc) = Accuracy::new(Length::from_mm(acc)) else {
            return Err(ReplaceUnsupported::NodeRunPastLimit { vertex: *v }.into());
        };
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        let mut r = Recorded { acc, basis };
        if let Some(old) = rec.accuracy.as_deref() {
            r.acc = if old.acc > r.acc { old.acc } else { r.acc };
            r.basis = r.basis.join(old.basis);
        }
        rec.accuracy = Some(Arc::new(r));
    }
    // A recorded edge kept on its own curve over a new run, or carried by the rigid map: its
    // run proved off its walls afresh (PF3009; a union's closed crevice's mouth line moved
    // with both its faces, PF2995).
    // perf: one certified curve-surface gap per face of each such edge (a touch's line).
    let carried: Option<BTreeSet<FaceId>> = known
        .carry
        .as_ref()
        .map(|c| c.faces.union(&c.still).copied().collect());
    let carried = carried.as_ref();
    // The kept edges with no record before that are recorded now (PF3021): their faces'
    // pcurves are fitted, as a recorded edge's are.
    let mut fresh = BTreeSet::new();
    for (e, (curve, interval)) in &plan.edges {
        // So are those of a touch's line that stands off its walls ([`Sampled::touches`]): the
        // line as it is stored, over the run it keeps, the closed form's rounding included.
        if touches.contains(e) {
            let mut walls = Vec::with_capacity(2);
            for fin in body.edge(*e).ok_or_else(|| absent((*e).into()))?.fins() {
                let held = body.face(fin.face).map(Face::surface);
                let wall = wide.get(&fin.face).or_else(|| new.get(&fin.face)).or(held);
                walls.push(wall.ok_or_else(|| absent(fin.face.into()))?);
            }
            let off = line_off((curve, *interval), &walls, res, budget, cx.stop)?;
            let record = off.and_then(on_surfaces);
            let Some(record) = record else {
                return Err(ReplaceUnsupported::KeptEdgeUnproved { edge: *e }.into());
            };
            fresh.insert(*e);
            draft
                .edge_mut(*e)
                .ok_or_else(|| absent((*e).into()))?
                .accuracy = Some(record);
            continue;
        }
        if sampled.contains_key(e) || known.records.contains_key(e) {
            continue;
        }
        if let Some(r) = kept_record(
            body,
            *e,
            (&new, &wide, carried),
            (curve, *interval),
            limit,
            budget,
            cx.stop,
        )? {
            if body.edge(*e).is_some_and(|edge| edge.accuracy().is_none()) {
                fresh.insert(*e);
            }
            scx_brep::op::rewrite(
                &mut draft
                    .edge_mut(*e)
                    .ok_or_else(|| absent((*e).into()))?
                    .accuracy,
                Some(r),
            );
        }
    }
    let mut faces = plan.faces;
    // the balls with a rim through a pole, whose pcurves are fitted
    let mut through = BTreeSet::new();
    // the balls whose seam is laid, each meeting of it with the moved rims read from their circles
    let mut laid = BTreeSet::new();
    let mut loose = BTreeSet::new();
    for (&g, ball) in &balls.of {
        let mut meter = Meter::new(budget, cx.stop);
        let laying = match ball::read(&draft, &[g], &ball.own, res, &mut meter)? {
            Ok(laying) => laying,
            // A face with no seam and no pole keeps none where nothing shows that it needs one.
            Err(_) if ball.own.is_empty() => continue,
            Err(Unlaid::PoleOnRim(edge)) => {
                return Err(ReplaceUnsupported::Collapsed { edge }.into());
            }
            // the name a side too short to be an edge has where the walls alone leave one
            Err(Unlaid::Short(edge)) if let Some(e) = body.edge(edge) => {
                let faces = e.fins().map(|f| f.face).collect();
                return Err(gap(faces, GapCause::EdgeVanishes { edge }).into());
            }
            Err(Unlaid::Rims | Unlaid::Short(_)) => {
                return Err(ReplaceUnsupported::Seam { face: g }.into());
            }
        };
        let written = ball::write(&mut draft, g, &ball.own, laying, &mut meter)?;
        loose.extend(written.loose);
        if written.fits {
            through.insert(g);
        }
        laid.insert(g);
    }
    ball::drop_loose(&mut draft, loose, &mut Meter::new(budget, cx.stop))?;
    let mut capping = Vec::new();
    // The faces of a step and beside it, whose pcurves are fitted where they are not exact.
    let mut stepped = BTreeSet::new();
    for c in &caps {
        let f = cap::build(&mut draft, c)?;
        capping.push(f);
        if c.step {
            stepped.insert(f);
            stepped.extend(c.beside());
        }
    }
    // A circle through a ball's pole that is not about its centre is no exact image there.
    for s in &plan.steps {
        let ball = |f: &FaceId| {
            let on = body.face(*f).map(Face::surface);
            matches!(on, Some(Surface::Sphere(_)))
        };
        if s.faces.iter().all(ball) {
            stepped.extend(s.faces);
        }
    }
    for s in &plan.splits {
        split::build(&mut draft, s)?;
        if let Some(step) = &s.step {
            draft.note_removed(step.left);
        }
    }
    flip::build(&mut draft, &plan.reshape, budget, cx.stop)?;
    seam_end::build(&mut draft, &plan.seam_ends, budget, cx.stop)?;
    let pay = |n: usize| crate::merge::pay(budget, cx.stop, n);
    capping.extend(step::build(&mut draft, &plan.steps, pay)?);
    // A curved face whose one loop crosses itself (a band the move turns over, #25013)
    // bounds no region of its surface, whichever way the body is finished: the move changes
    // the topology there, which the offset's caller builds another way (a shell's regions,
    // `scx_offset::shell`). Decided here, on the draft's edge curves, before the finish reads
    // the loop's turning and before the face's pcurves are written (the pin's
    // `crossing_loops::loop_crosses_itself`, asked of the offset temporary's faces of one
    // loop): a loop that crosses itself has no pcurves on its surface (PF1907, a notch wall's
    // traced rim run on round its cylinder past the wall's moved floor, winds a whole turn).
    // perf: the meetings of each pair of edges of each replaced curved face of one loop, per
    // offset (PF1888).
    // The pin's local operation (an offset of faces, `Pinches::Part`) goes on with a loop
    // crossing itself at an even number of crossings, two a lens, the kind `crossing::itself`
    // rebuilds after the finish (`replace_faces_opened`), as `replace_faces` does.
    // perf: a loop crossing itself at four or more crossings that `crossing::itself` does not
    // rebuild is refused after the finish, no longer here (ledger-offset-43 slice 1).
    let mut crossed: BTreeSet<FaceId> = BTreeSet::new();
    if known.finish == Finish::Crossing {
        let local = known.pinches == Pinches::Part;
        for &f in faces.iter().chain(&capping) {
            let Some(face) = draft.face(f) else {
                continue;
            };
            if face.loops().len() != 1 {
                continue;
            }
            let crosses = if local {
                let n = crate::crossing::draft_loop_crossings(face, res, budget, cx.stop)?;
                if n > 0 {
                    crossed.insert(f);
                }
                n % 2 == 1
            } else {
                crate::crossing::draft_loop_crosses_itself(face, res, budget, cx.stop)?
            };
            if crosses {
                return Err(ReplaceRefusal::LoopCrossesItself { face: f }.into());
            }
        }
    }
    // So too a plane face at a corner closed beside a tangent edge ([`cap`]) or on an arc of a
    // closed section ([`split`]), whoever asks.
    // A flipped edge's faces are asked of the loops its new edge's ends stand on.
    // perf: the meetings of each pair of edges of each such loop, once, only at those corners.
    let beside = (plan.splits.iter().filter(|s| s.beside).map(|s| s.v))
        .chain(caps.iter().filter(|c| c.step).map(|c| c.v))
        .map(|v| (v, None));
    let flipped = plan.reshape.curved_ends();
    let flipped = flipped.flat_map(|ends| ends.map(|v| (v, Some(ends))));
    let mut asked = BTreeSet::new();
    for (v, flip) in beside.chain(flipped) {
        let at = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let fins = at.edges().flat_map(|e| e.fins().map(|u| u.face));
        for f in fins.collect::<BTreeSet<_>>() {
            let Some(face) = draft.face(f) else {
                continue;
            };
            if !matches!(face.surface(), Surface::Plane(_)) {
                continue;
            }
            let loops = flip.map_or_else(
                || vec![0],
                |ends| crate::crossing::draft_loops_at(face, ends),
            );
            for i in loops {
                if asked.insert((f, i))
                    && crate::crossing::draft_loop_crosses(face, i, res, budget, cx.stop)?
                {
                    return Err(ReplaceRefusal::LoopCrossesItself { face: f }.into());
                }
            }
        }
    }
    // So too, with its loops against one another, each face at a corner a fitted trim was not
    // followed to: moved on to where another wall opens it (a bore coming out of a side), its
    // edges cross there, and the judgement after the finish reads no plane loop with a spline in
    // it. Only crossings shown are refused: a face not refused here is not proved clear. Where the
    // edges cannot be read, a corner the trim alone would not have placed is refused too.
    // perf: the meetings of each pair of edges of each such face, once, only at those corners.
    for (&f, &fresh) in &plan.off_trims {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        let Some(face) = draft.face(f) else {
            continue;
        };
        match crate::crossing::draft_loops_cross(face, res, budget, cx.stop)? {
            Crossed::Shown(why) => return Err(why.into()),
            Crossed::Unread if fresh => {
                return Err(ReplaceRefusal::LoopsUnchecked { face: f }.into());
            }
            Crossed::Unread | Crossed::NotSeen => {}
        }
    }
    // A face on a NURBS surface, or with a traced edge, has pcurves with no closed form:
    // they are fitted (FT6). Every other face's are exact, as before.
    let mut raised = Vec::new();
    // A loop that winds round, where the ends of one of its own edges passed each other and the
    // flip was not proved, is that edge's refusal and no defect (row PF10226). On doubt which
    // edge it was, the defect stands.
    let unwound = |draft: &scx_brep::Draft, f: FaceId, cause: PcurveWriteError| -> LocalError {
        let passed = match &cause {
            &PcurveWriteError::Winds { lp } => {
                let face = draft.face(f);
                face.and_then(|face| plan.reshape.passed(face, lp))
            }
            // A rim as far from a pole as a curve may be that goes through it, to rounding: the seam was
            // laid there, and whether the rim goes through is not told. No other cause is taken so.
            PcurveWriteError::Pcurve {
                edge,
                cause:
                    PcurveError::Undecided {
                        check: Check::Axis, ..
                    },
            } if laid.contains(&f) => {
                let edge = body
                    .edge(*edge)
                    .map(|_| ReplaceUnsupported::Collapsed { edge: *edge });
                return edge.unwrap_or(ReplaceUnsupported::Seam { face: f }).into();
            }
            _ => None,
        };
        match passed {
            Some(edge) => balls
                .passed(body, ReplaceRefusal::EndsPassed { edge })
                .into(),
            None => LocalDefect::Pcurves(cause).into(),
        }
    };
    for f in faces.iter().chain(&capping) {
        let ridge = plan.splits.iter().filter(|s| s.fits());
        let ridge = ridge.flat_map(|s| &s.ridge).any(|(g, _, _)| g == f);
        let near = ridge || stepped.contains(f) || through.contains(f);
        if near || plan.reshape.bends(*f) || needs_fit(body, *f, (&plan.edges, &fresh), &wide) {
            // a face on a new surface has no place there yet: its old uv is the old surface's
            let starts = if wide.contains_key(f) && !new.contains_key(f) {
                crate::delete::known_starts(body, &draft, *f)
            } else {
                Vec::new()
            };
            let fitted = draft
                .write_pcurves_fitting_from(
                    *f,
                    (&[], &starts),
                    cx.doc,
                    cx.settings.proofs,
                    budget,
                    cx.stop,
                )
                .map_err(|e| match cx.stop.check() {
                    Err(_) => LocalError::Stopped,
                    Ok(()) => unwound(&draft, *f, e),
                })?;
            raised.extend(fitted.into_iter().filter_map(|u| u.raise));
        } else {
            draft
                .write_pcurves(*f, cx.doc)
                .map_err(|e| unwound(&draft, *f, e))?;
        }
    }
    let mut decided = Vec::new();
    // A ball's seam laid just now ends on its rims or is clear of them by more than half a resolution,
    // told from their circles: one that near beside it is not told in the chart.
    // perf: one read in the chart per edge of each other touched closed face of two loops or more
    for &f in faces.iter().filter(|f| !laid.contains(f)) {
        if draft.face(f).is_some_and(|g| g.loops().len() > 1) {
            let scx_brep::seam::SeamCut { cut, owed } =
                cut_seam(&mut draft, f, *cx.doc, budget, cx.stop)?;
            if cut && stands(&owed, cx.settings.proofs) {
                decided.push(f);
            }
            owes.extend(owed);
        }
    }
    faces.extend(capping);
    // A face whose uses stay on its own surface's domain keeps that surface: the wide one is
    // the same there, bit for bit, so the pcurves hold on it.
    for f in wide.keys() {
        let own = match new.get(f) {
            Some(s) => s.clone(),
            None => body
                .face(*f)
                .ok_or_else(|| absent((*f).into()))?
                .surface()
                .clone(),
        };
        let rec = draft.face_mut(*f).ok_or_else(|| absent((*f).into()))?;
        if uses_within(&rec.loops, &own) {
            rec.surface = own;
        }
    }
    // The body's own splits stay too (`PF1686`): two faces on one surface before the move are
    // two faces after it, as the pin keeps every edge but the joins it made
    // (`offset_faces`' `keep_edges`). Faces the move brings onto one surface still merge.
    let protected: BTreeSet<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !plan.edges.contains_key(e) && !plan.dropped.contains(e))
        .chain(
            body.splits()
                .into_iter()
                .filter(|e| draft.edge(*e).is_some()),
        )
        .collect();
    // An edge stored in two pieces stays in two where no face goes anywhere (row `PF9234`)
    let kept: BTreeSet<VertexId> = if known.keep_pieces {
        body.vertices()
            .filter(|v| v.edges().count() == 2)
            .map(scx_brep::Vertex::id)
            .collect()
    } else {
        BTreeSet::new()
    };
    draft
        .heal_but_at(&protected, &kept, cx.doc)
        .map_err(LocalDefect::Absent)?;
    // For an offset ([`replace_faces_crossing`]), a plane face whose loops cross (an inner
    // loop's wall moved past the outer loop's), or whose hole the outer loop has passed whole
    // (a ring's top whose two walls crossed, row PF6018), makes the body the pin's offset
    // temporary: it
    // passes through itself, so the side its shells enclose is not defined, and the caller
    // resolves its crossing loops (`crate::resolve_crossing_loops`, whose edit is finished
    // whole and oriented) or refuses them by its check of the loops. Its orientation is not
    // checked here (solidcraft#18278: three holes' offsets round an island, covering the
    // face's outer loop, wind the temporary's volume negative).
    let crossing = known.finish == Finish::Crossing
        && faces.iter().any(|&f| {
            draft
                .face(f)
                .is_some_and(|face| crate::crossing::draft_loops_bound_nothing(face, res))
        });
    let finished = if crossing {
        draft.finish_unoriented(cx.doc)
    } else {
        draft.finish(cx.doc)
    };
    // A loop let through above that crosses itself and runs over its own strip (a groove's floor
    // whose grown ends pass each other, row PF10145) covers part of the surface twice, which the
    // finish finds first: it is the crossing already found, and is refused as one.
    let (made, changes) = finished.map_err(|u| match u.cause {
        FinishCause::Geometry(GeometryCause::FaceWraps { face, .. }) if crossed.contains(&face) => {
            LocalError::from(ReplaceRefusal::LoopCrossesItself { face })
        }
        cause => LocalDefect::Finish(cause).into(),
    })?;
    let warnings = plan
        .opened_across
        .iter()
        .map(|&f| Warning {
            entity: Entity::Face(f),
            kind: WarningKind::RoundOpenedAcross,
        })
        // a step under the resolution left out, on the faces it stood between
        .chain(plan.splits.iter().flat_map(|s| {
            let step = s.step.iter();
            step.flat_map(|n| s.ridge.iter().map(|(f, _, _)| (n.left.how, *f)))
                .map(|(how, f)| Warning {
                    entity: Entity::Face(f),
                    kind: WarningKind::FeatureRemoved { how },
                })
        }))
        .collect();
    let mut done = Done::new(
        made,
        changes,
        Report::new(warnings, Vec::new(), raised, calls),
    );
    // on the result itself: no operation about this one need settle them
    let mark = cx.scratch.owed_mark();
    for owed in owes {
        cx.scratch.owe(owed, None);
    }
    done.settle(cx.scratch, mark);
    known.cut = (decided.into_iter())
        .filter_map(|f| Some((f, done.body.face(f)?.surface().clone())))
        .collect();
    Ok((done, faces))
}

/// The seam of closed face `f` cut where a hole of the face has come to lie over it (row `PF12950`):
/// a bore beside a shaft's seam grown until it reaches the seam. The seam stays where the new
/// surface has it; its stretch inside the hole goes, and the hole's loop is joined to the seam's
/// ([`scx_brep::seam::cut_across_holes_paid`]). A face nothing crosses the seam of is left as it is.
/// Whether it was cut is returned, with what the reading owes.
///
/// # Errors
///
/// [`ReplaceUnsupported::Seam`] where the crossing is not decided or the cut is not written: the body
/// would have a loop over its own seam. [`LocalError::Stopped`], or the spent budget's cause.
fn cut_seam(
    draft: &mut scx_brep::Draft,
    f: FaceId,
    doc: scx_brep::Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<scx_brep::seam::SeamCut, LocalError> {
    scx_brep::seam::cut_across_holes_paid(draft, f, &doc, budget, stop)
        .map_err(|e| seam_refusal(&e, f, budget))
}

/// Why face `f`'s seam was not laid or cut: the stop, the spent budget's cause, or
/// [`ReplaceUnsupported::Seam`].
fn seam_refusal(e: &scx_brep::seam::SeamError, f: FaceId, budget: &mut Budget) -> LocalError {
    use scx_brep::seam::SeamError;
    match e {
        SeamError::Unread { stopped: true, .. } => LocalError::Stopped,
        // the budget's own refusal
        SeamError::Unread { .. } => budget
            .charge(budget.remaining().saturating_add(1))
            .map_err(CurveError::from)
            .err()
            .map_or_else(
                || ReplaceUnsupported::Seam { face: f }.into(),
                LocalError::from,
            ),
        _ => ReplaceUnsupported::Seam { face: f }.into(),
    }
}

/// The signed new runs of a replacement's open arcs ([`Work::signed_runs`]).
#[derive(Default)]
struct SignedRuns {
    /// The arcs whose ends passed each other, in order.
    passed: Vec<EdgeId>,
    /// Each arc's signed run in its curve's parameter, and the curve's speed at its start.
    open: BTreeMap<EdgeId, (f64, f64)>,
    /// Each circle arc's signed length and its circle.
    circles: BTreeMap<EdgeId, (f64, Circle)>,
}

impl SignedRuns {
    /// Why the replacement is refused, where an arc's ends passed ([`Work::passed_ends`]).
    fn refusal(&self, body: &Brep, res: Resolution) -> Option<ReplaceRefusal> {
        let &edge = self.passed.first()?;
        let seam = passed_seam(body, &self.circles, res);
        Some(seam.unwrap_or(ReplaceRefusal::EndsPassed { edge }))
    }
}

/// [`ReplaceRefusal::SeamPassed`], where every arc whose ends passed each other (a negative
/// length in `lengths`, [`Work::passed_ends`]) ends at a seam's end and is outweighed by the
/// arc beyond it. An arc whose ends passed elsewhere, or a rim's whole stretch lost with the
/// seam on it, has no place in the result wherever the seam is: `None`.
fn passed_seam(
    body: &Brep,
    lengths: &BTreeMap<EdgeId, (f64, Circle)>,
    res: Resolution,
) -> Option<ReplaceRefusal> {
    let is_seam = |e: scx_brep::Edge<'_>| {
        let mut on = e.fins().map(|f| f.face);
        matches!((on.next(), on.next(), on.next()), (Some(f), Some(g), None) if f == g)
    };
    let mut passed = None;
    for (&e, (lost, c)) in lengths {
        if *lost >= 0.0 {
            continue;
        }
        let vertex = body.edge(e)?.ends().into_iter().find(|&v| {
            let round = || body.edges().filter(move |x| x.ends().contains(&v));
            round().any(is_seam)
                && round().any(|x| {
                    x.id() != e
                        && lengths.get(&x.id()).is_some_and(|(length, d)| {
                            (c.frame().origin() - d.frame().origin()).length() <= res.xsect().mm()
                                && length + lost > res.xsect().mm()
                        })
                })
        })?;
        passed = passed.or(Some(ReplaceRefusal::SeamPassed { vertex }));
    }
    passed
}

/// The resolutions by which [`loops_hold`] grows loop boxes before it lets them clear a face.
pub(crate) const LOOP_BOX_PAD: f64 = 8.0;

/// Each face among `faces` still bounds a region in `made`: no segment of its loops crosses
/// or touches another, in its own loop or another, and on a plane face no hole lies outside
/// the outer loop or inside another hole. A plane face is read in its plane's coordinates
/// ([`plane_loops`]), a curved one in its uv ([`uv_loops`], tasks `CO29b`). A curved face
/// [`uv_loops`] does not read (an exact pcurve through a chart, a dense traced one) has its
/// loops told apart by enclosures of their pcurves instead ([`uv_boxes_apart`], task
/// `CO29d`, `CO29e`): loops within the zone are refused as crossing, one loop coming back
/// within the zone of itself as crossing itself, and loops it cannot tell apart within its
/// budget are refused by name. Where no seam edge cuts a periodic direction, or a loop wraps
/// round it, loops are also told apart a whole period on. A plane face with an edge its
/// reader does not take, or one whose region the planar check leaves undecided, is not
/// checked here. Faces whose loops' boxes and joints stand apart
/// ([`loops_apart`]) are cleared without the exact check. A plane face whose loops pass a
/// vertex more than once is judged with those corners cut ([`touches_hold`]). After these checks
/// of its own loops, a plane face proved to have lost its outer one is refused ([`turned_over`]);
/// one whose loops' sign does not show is left as the checks found it.
pub(crate) fn loops_hold(
    body: &Brep,
    made: &Brep,
    faces: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    judged(
        (body, made),
        faces,
        (Judge::Seen, Crossings::Refused),
        (&BTreeMap::new(), &SeamsCut::new()),
        cx,
    )
    .map(drop)
}

/// [`loops_hold`], with the [`Verdict`]s already read off `made` ([`themselves_resolved`])
/// taken as they are instead of read again (SD192). The faces that hold only because something exactly the
/// resolution stays ([`LeastGap`], [`Verdict::Kept`]).
pub(crate) fn loops_hold_read(
    body: &Brep,
    made: &Brep,
    faces: &BTreeSet<FaceId>,
    read: (&BTreeMap<FaceId, Verdict>, &SeamsCut),
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    judged(
        (body, made),
        faces,
        (Judge::Seen, Crossings::Refused),
        read,
        cx,
    )
}

/// What [`judge_loops`] makes of a plane face whose loops cross one another.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Crossings {
    /// [`ReplaceRefusal::LoopsCross`].
    Refused,
    /// Left to the caller, which meets its faces through crossing loops ([`Finish::Crossing`]).
    Left,
}

/// What [`judge_loops`] takes for a region where it cannot tell.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Judge {
    /// A face not seen to fail: the replacement kept its loops' order, so they are apart
    /// unless something says otherwise.
    Seen,
    /// Only a face proved to be one, for loops that stood on each other before
    /// ([`crate::part`]); any other is [`ReplaceRefusal::LoopsUnchecked`].
    Proved,
}

/// [`loops_hold`] of the two bodies, with what is taken of a face it cannot read or decide.
pub(crate) fn judge_loops(
    (body, made): (&Brep, &Brep),
    faces: &BTreeSet<FaceId>,
    how: (Judge, Crossings),
    cut: &SeamsCut,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    judged((body, made), faces, how, (&BTreeMap::new(), cut), cx).map(drop)
}

/// [`judge_loops`], with a face of `read` taken by its [`Verdict`] there, read off `made`; and the plane
/// faces that hold only by the least gap ([`loops_hold_read`]).
fn judged(
    (body, made): (&Brep, &Brep),
    faces: &BTreeSet<FaceId>,
    how: (Judge, Crossings),
    read: (&BTreeMap<FaceId, Verdict>, &SeamsCut),
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let stop = cx.stop;
    let mut budget = cx.budget();
    let held = judged_on((body, made), faces, how, read, (&mut budget, stop));
    cx.scratch.note_charged(budget.used());
    held
}

/// [`judged`] on `budget`.
fn judged_on(
    (body, made): (&Brep, &Brep),
    faces: &BTreeSet<FaceId>,
    (bar, crossings): (Judge, Crossings),
    (read, cut): (&BTreeMap<FaceId, Verdict>, &SeamsCut),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut meter = Meter::new(budget, stop);
    let mut gaps = LeastGap::new(made);
    let mut least = BTreeSet::new();
    let unsure = |f: FaceId| match bar {
        Judge::Seen => Ok(()),
        Judge::Proved => Err(LocalError::from(ReplaceRefusal::LoopsUnchecked { face: f })),
    };
    let mut finite = None;
    for &f in faces {
        let Some(face) = made.face(f) else {
            continue;
        };
        if !matches!(face.surface(), Surface::Plane(_)) {
            let verdict = match read.get(&f) {
                Some(v) => v.clone(),
                None => curved_verdict(made, face, cut, meter.parts())?,
            };
            match verdict {
                Verdict::Holds => {}
                Verdict::Kept => {
                    least.insert(f);
                }
                Verdict::Unsure => unsure(f)?,
                Verdict::Refused(r) => return Err(r.into()),
            }
            continue;
        }
        let before = gaps.kept();
        if !plane_holds(&mut gaps, face, crossings, made.resolution(), &mut meter)? {
            unsure(f)?;
        }
        if gaps.kept() > before {
            least.insert(f);
        }
        if crossings == Crossings::Refused && turned_over(body, face, &mut finite, stop)? {
            return Err(ReplaceRefusal::TurnedOver { face: f }.into());
        }
    }
    Ok(least)
}

/// Whether plane face `face`'s loops are read and seen to bound a region, `false` where they are
/// not read or not decided. With [`Crossings::Left`] loops that cross one another count as seen.
///
/// # Errors
///
/// The refusal, where they are found to cross or touch.
fn plane_holds(
    gaps: &mut LeastGap<'_>,
    face: Face<'_>,
    crossings: Crossings,
    res: Resolution,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let f = face.id();
    let (Surface::Plane(_), Some(mut loops)) = (face.surface(), plane_held_loops(face)) else {
        return Ok(false);
    };
    let pad = LOOP_BOX_PAD * res.zone().mm();
    if loops.is_empty() || loops_apart_paid(&loops, pad, &mut |n| meter.spend(n))? {
        return Ok(true);
    }
    if let Some(lobes) = Lobes::of(face, &loops) {
        touches_hold(f, &lobes, res)?;
        return Ok(true);
    }
    let outer = loops.remove(0);
    let read = gaps.bounds(face, (outer, loops), meter)?;
    match read {
        Err(PlanarError::Crossing { a, b } | PlanarError::Touching { a, b })
            if a.in_loop == b.in_loop =>
        {
            Err(ReplaceRefusal::LoopCrossesItself { face: f }.into())
        }
        Err(PlanarError::Crossing { .. } | PlanarError::Touching { .. })
            if crossings == Crossings::Left =>
        {
            Ok(true)
        }
        Err(
            PlanarError::Crossing { .. }
            | PlanarError::Touching { .. }
            | PlanarError::HoleOutside { .. }
            | PlanarError::HoleInHole { .. },
        ) if crossings == Crossings::Refused => Err(ReplaceRefusal::LoopsCross { face: f }.into()),
        Ok(()) | Err(PlanarError::HoleOutside { .. } | PlanarError::HoleInHole { .. }) => Ok(true),
        Err(_) => Ok(false),
    }
}

/// Whether `made` is a plane face proved to have lost its outer loop: its loops wind the wrong
/// way round, so it would be all of its plane but what they hold. An arc whose ends each went half
/// its circle round turns a cap over so with no edge crossing another.
///
/// - A face of `body` must be proved finite there: one unbounded before, or whose loops' sign did
///   not show before or does not now, is not found turned over.
/// - A face not in `body` has no before to compare. It is found turned over only where every plane
///   face of `body` is proved finite, since a body of such faces gives no unbounded one. `finite`
///   holds that answer, read once and only when such a face asks.
///
/// perf: the face's own boundary cell, before and now, filled where nothing has read it yet.
///
/// # Errors
///
/// [`LocalError::Stopped`] once `stop` is set, asked before each face.
fn turned_over(
    body: &Brep,
    made: Face<'_>,
    finite: &mut Option<bool>,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let plane = |f: Face<'_>| matches!(f.surface(), Surface::Plane(_));
    let region = |f: Face<'_>| -> Result<Option<bool>, LocalError> {
        stop.check().map_err(|_| LocalError::Stopped)?;
        Ok(f.record().is_bounded_region())
    };
    if !plane(made) || made.loops().len() == 0 || region(made)? != Some(false) {
        return Ok(false);
    }
    if let Some(was) = body.face(made.id()) {
        return Ok(plane(was) && region(was)? == Some(true));
    }
    if let Some(known) = *finite {
        return Ok(known);
    }
    let mut all = true;
    for f in body.faces() {
        // asked of every face, and not of the plane ones alone
        stop.check().map_err(|_| LocalError::Stopped)?;
        if plane(f) && region(f)? != Some(true) {
            all = false;
            break;
        }
    }
    *finite = Some(all);
    Ok(all)
}

/// `why`, or [`ReplaceRefusal::TurnedOver`] where it is that a face of `made` has no box in uv
/// ([`LocalCause::NoUvBox`]) and that face is proved to have lost its outer loop
/// ([`turned_over`]). A face on another surface may have no box for its own reasons.
pub(crate) fn no_box(body: &Brep, made: &Brep, why: LocalError, stop: &Stop) -> LocalError {
    let LocalError::Unsupported(LocalCause::NoUvBox(f)) = why else {
        return why;
    };
    let Some(face) = made.face(f) else {
        return why;
    };
    match turned_over(body, face, &mut None, stop) {
        Ok(true) => ReplaceRefusal::TurnedOver { face: f }.into(),
        Ok(false) => why,
        Err(stopped) => stopped,
    }
}

/// [`judge_loops`]' finding on a face not on a plane, read from its uv loops alone (so the
/// same whatever [`Judge`] and [`Crossings`] it is judged with).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Verdict {
    /// Its loops are apart and none crosses itself.
    Holds,
    /// They hold only by the rounding of their coordinates: something in them is exactly the resolution.
    Kept,
    /// Read but not decided: taken as [`Judge`] says.
    Unsure,
    /// Found crossing: the refusal.
    Refused(ReplaceRefusal),
}

/// [`Verdict`] of `face`, not on a plane: its uv loops read, or where they cannot be, their
/// boxes ([`uv_boxes_apart`]). Which uv loop is outer is the record's order, not the
/// surface's, so only a crossing is judged.
///
/// A loop found crossing itself, or not told apart from itself, on a face whose seam's crossings are
/// decided (`cut`) is read again by that ([`touch_holds`]): a hole joined to the seam comes back to a vertex
/// of it, and may touch it there or leave it at a small angle.
///
/// # Errors
///
/// [`LocalError::Stopped`] once the stop is set, or the spent budget's cause.
pub(crate) fn curved_verdict(
    made: &Brep,
    face: Face<'_>,
    cut: &SeamsCut,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Verdict, LocalError> {
    let verdict = crossing_verdict(face, made.resolution(), stop)?;
    let near = matches!(
        verdict,
        Verdict::Refused(
            ReplaceRefusal::LoopCrossesItself { .. } | ReplaceRefusal::LoopsUnchecked { .. }
        )
    );
    if near && cut.get(&face.id()) == Some(face.surface()) && touch_holds(made, face, budget, stop)?
    {
        return Ok(Verdict::Holds);
    }
    Ok(verdict)
}

/// Whether `face`, none of whose other edges crosses its seam, is bounded by its loops: whether the loops
/// it is made of are apart, seam and other edges aside ([`uv_boxes`]). `false` where that is not shown, or
/// the face has no seam.
/// perf: only for a face found crossing itself or not told apart: its boxes again.
fn touch_holds(
    made: &Brep,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    crate::crossing::pay_uses(face, budget, stop)?;
    let mut once = BTreeSet::new();
    let edges = face.loops().flat_map(|l| l.uses().map(|u| u.record().edge));
    let seam: BTreeSet<EdgeId> = edges.filter(|&e| !once.insert(e)).collect();
    if seam.is_empty() {
        return Ok(false);
    }
    let zone = made.resolution().zone().mm();
    let read = uv_boxes(face, zone, Some(&seam), stop).map_err(|_| LocalError::Stopped)?;
    Ok(read == BoxVerdict::Apart)
}

/// [`curved_verdict`] of a loop as it stands, whatever vertex it comes back to.
fn crossing_verdict(face: Face<'_>, res: Resolution, stop: &Stop) -> Result<Verdict, LocalError> {
    let f = face.id();
    let zone = res.zone().mm();
    let Some(read) = uv_loops(face, zone) else {
        let read = uv_boxes_apart(face, zone, stop).map_err(|_| LocalError::Stopped)?;
        return Ok(match read {
            BoxVerdict::Apart => Verdict::Holds,
            BoxVerdict::Near => Verdict::Refused(ReplaceRefusal::LoopsCross { face: f }),
            BoxVerdict::NearItself => {
                Verdict::Refused(ReplaceRefusal::LoopCrossesItself { face: f })
            }
            BoxVerdict::Unchecked => Verdict::Refused(ReplaceRefusal::LoopsUnchecked { face: f }),
        });
    };
    Ok(uv_verdict(f, read, res))
}

/// [`crossing_verdict`] of face `f`, whose loops read as `read`.
pub(crate) fn uv_verdict(f: FaceId, read: UvLoops, res: Resolution) -> Verdict {
    let UvLoops {
        loops,
        lines,
        kept,
        far,
    } = read;
    if kept {
        return Verdict::Refused(ReplaceRefusal::LoopCrossesItself { face: f });
    }
    let pad = LOOP_BOX_PAD * res.zone().mm();
    if loops.is_empty() || (lines.is_empty() && loops_apart(&loops, pad)) {
        return Verdict::Holds;
    }
    let Some(region) = UvLoops::region(loops, far, res) else {
        return Verdict::Holds;
    };
    match region {
        // A line the loop runs down and back crosses another edge or leaves the face.
        Ok(region) if !region.holds_lines(&lines) => {
            Verdict::Refused(ReplaceRefusal::LoopCrossesItself { face: f })
        }
        Err(PlanarError::Crossing { a, b } | PlanarError::Touching { a, b })
            if a.in_loop == b.in_loop =>
        {
            Verdict::Refused(ReplaceRefusal::LoopCrossesItself { face: f })
        }
        Err(PlanarError::Crossing { .. } | PlanarError::Touching { .. }) => {
            Verdict::Refused(ReplaceRefusal::LoopsCross { face: f })
        }
        // No region to hold the lines against.
        Err(_) if !lines.is_empty() => Verdict::Refused(ReplaceRefusal::LoopsUnchecked { face: f }),
        Ok(region) if region.told_by_rounding() > 0 => Verdict::Kept,
        Ok(_) | Err(PlanarError::HoleOutside { .. } | PlanarError::HoleInHole { .. }) => {
            Verdict::Holds
        }
        Err(_) => Verdict::Unsure,
    }
}

/// [`curved_verdict`] of `f` where it is a face of one loop not on a plane, the faces
/// [`crate::crossing::itself`] reads for a loop crossing itself; `None` for any other face.
///
/// # Errors
///
/// As [`curved_verdict`].
pub(crate) fn one_loop_verdict(
    made: &Brep,
    f: FaceId,
    cut: &SeamsCut,
    paid: (&mut Budget, &Stop),
) -> Result<Option<Verdict>, LocalError> {
    let Some(face) = made.face(f) else {
        return Ok(None);
    };
    if matches!(face.surface(), Surface::Plane(_)) || face.loops().len() != 1 {
        return Ok(None);
    }
    curved_verdict(made, face, cut, paid).map(Some)
}

/// Whether plane face `f` still bounds a region where its loops pass a vertex more than once,
/// as where walls standing on it touch along an edge: no segment crosses another away from
/// those vertices, and no hole lies outside the outer loop or in another. `None` for a face
/// not on a plane, one with an edge other than a line, an arc or a circle, and one whose
/// loops pass every vertex once, which its region judges as it is.
#[must_use]
pub fn touching_loops_hold(body: &Brep, f: FaceId) -> Option<bool> {
    let face = body.face(f)?;
    let loops = plane_loops(face)?;
    let lobes = Lobes::of(face, &loops)?;
    Some(touches_hold(f, &lobes, body.resolution()).is_ok())
}

/// How far apart, in zones, the cut corners at a touch may come to stand before the touch is
/// taken for a crossing ([`touches_hold`]).
const TOUCH_SPREAD: f64 = 4.0;

/// Plane face `f`, whose loops pass a vertex more than once, still bounds a region: with each
/// corner there cut off by a short chord ([`Lobes::cut`]), no segment crosses or touches
/// another and no hole lies outside the outer loop or in another. The walls at such a vertex
/// meet within the tolerance of it, so their sections run within the zone of each other there
/// (an arc's length of it, for walls tangent along an edge) and may cross inside it. The cut
/// grows until they stand clear; corners still not clear where they are [`TOUCH_SPREAD`]
/// zones apart cross. A crossing the cut would hide, a lens past the zone a few zones deep,
/// is found first on the edges' own curves ([`Lobes::legs_cross`]).
pub(crate) fn touches_hold(f: FaceId, lobes: &Lobes, res: Resolution) -> Result<(), LocalError> {
    let zone = res.zone().mm();
    match lobes.legs_cross(zone, TOUCH_SPREAD * zone) {
        Some(true) => return Err(ReplaceRefusal::LoopCrossesItself { face: f }.into()),
        Some(false) => return Err(ReplaceRefusal::LoopsCross { face: f }.into()),
        None => {}
    }
    let mut s = LOOP_BOX_PAD * zone;
    let mut why = ReplaceRefusal::LoopsUnchecked { face: f };
    while let Some((mut segs, apart)) = lobes.cut(s) {
        let outer = segs.remove(0);
        let one_loop = |a: LoopId, b: LoopId| {
            let from = |l: LoopId| match l {
                LoopId::Outer => lobes.from.first(),
                LoopId::Hole(i) => lobes.from.get(i + 1),
            };
            from(a) == from(b)
        };
        why = match face_region(&lobes.frame, outer, segs, res) {
            Ok(_) => return Ok(()),
            Err(PlanarError::Crossing { a, b } | PlanarError::Touching { a, b })
                if one_loop(a.in_loop, b.in_loop) =>
            {
                ReplaceRefusal::LoopCrossesItself { face: f }
            }
            Err(
                PlanarError::Crossing { .. }
                | PlanarError::Touching { .. }
                | PlanarError::HoleOutside { .. }
                | PlanarError::HoleInHole { .. },
            ) => ReplaceRefusal::LoopsCross { face: f },
            Err(_) => ReplaceRefusal::LoopsUnchecked { face: f },
        };
        if apart > TOUCH_SPREAD * zone {
            break;
        }
        s *= 2.0;
    }
    Err(why.into())
}

/// The replaced faces' new surfaces, the widened ones, and the faces the rigid map carries
/// ([`kept_record`]).
type Walls<'a> = (
    &'a BTreeMap<FaceId, Surface>,
    &'a BTreeMap<FaceId, Surface>,
    Option<&'a BTreeSet<FaceId>>,
);

/// The record of edge `e` of `body` kept on its own curve, none of its faces replaced, where it
/// has one: a touch the boolean read within the coincidence reach stands off its walls by up
/// to it (PF1179; a pin the resolution off a rib's flat side leaves its four-fin line on the
/// pin and the resolution off the rib, row PF3009). The old record bounds the old run only,
/// and a moved end lengthens or shortens it, so the new run `interval` of `curve` is proved
/// afresh: [`Claim::CurveOnSurfaces`], the largest certified gap from each of its faces'
/// surfaces as the replacement reads them (`surfaces`: the replaced faces' new ones, then the
/// widened ones). The pcurve writer reads it as the edge's reach; without it the edge's
/// exact miss past the zone was a defect. The same for an edge whose faces the rigid map
/// moves together (`carried`, [`Carry`]): its curve is the old one's image, which stands off
/// the new walls as the old did up to the map's rounding, so it is proved afresh against the
/// new surfaces (a union's closed crevice's mouth line moved with both pins, PF2995). A touch's
/// line with no record is recorded so only where the exact pcurve writer would not lift it
/// onto an analytic wall (PF3021). `None` for an edge with no record that it lifts (or of two
/// fins, or on a spline), or one a replaced face holds where the map does not carry every
/// face of it (its curve is a section met anew, recorded by its own route).
///
/// # Errors
///
/// [`ReplaceUnsupported::KeptEdgeUnproved`] where a gap is not proved within `limit` (the
/// ratio limit of the zone); [`LocalError::Stopped`] when stopped; the budget running out.
fn kept_record(
    body: &Brep,
    e: EdgeId,
    (new, wide, carried): Walls<'_>,
    (curve, interval): (&Curve, Extent1d),
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Arc<Recorded>>, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    // A replaced face's edge is kept here only where the map carries every face of it (as
    // `carries_edge`): an edge between a carried face and an unmoved one is a section met
    // anew, recorded by its own route.
    let met = edge.fins().any(|f| new.contains_key(&f.face))
        && !edge
            .fins()
            .all(|f| carried.is_some_and(|c| c.contains(&f.face)));
    if met {
        return Ok(None);
    }
    let wall = |face: FaceId| -> Result<&Surface, LocalError> {
        match wide.get(&face).or_else(|| new.get(&face)) {
            Some(s) => Ok(s),
            None => Ok(body
                .face(face)
                .ok_or_else(|| absent(face.into()))?
                .surface()),
        }
    };
    // An edge with no record (PF3021): a touch the boolean read within the zone records
    // nothing, yet its line may stand off a wall by up to it (a pin half the resolution off a
    // rib's flat side), or, its run grown, past it (a cone's generator along a leaning rib).
    // The pin keeps such an edge at its source tolerance and grows it to cover the gap it
    // measures after the offset (`keep_source_tolerances`, then
    // `validate_and_update_tolerances`). Here each analytic wall is asked up front the exact
    // pcurve writer's own question ([`pcurve_standing`], its samples against the
    // approximation tolerance): where it lifts the line onto every wall the writer does as
    // before (no record); where it would not (a line standing the tolerance itself off,
    // where the samples' rounding decides, as the certified gap cannot), the edge is
    // recorded as a recorded one is, so its faces' pcurves go to the fitting writer
    // ([`needs_fit`]). A spline curve or wall is left to its own route, as before, and so is
    // an edge of two fins.
    if edge.accuracy().is_none() {
        // Only a touch's line (more than two fins) is asked: an edge of two faces with no
        // record is their section, which the writer lifts onto both (main's route, unasked).
        if matches!(curve, Curve::Nurbs(_)) || edge.fins().len() <= 2 {
            return Ok(None);
        }
        let mut lifts = true;
        for fin in edge.fins() {
            let s = wall(fin.face)?;
            if !s.is_analytic() {
                return Ok(None);
            }
            // perf: the exact writer's sampled lifting test, once more per wall of each kept
            // touch line with no record (a closed form and its samples; PF3021 cylinder cases
            // +1.6-2.2% of the op).
            match pcurve_standing(curve, s, interval, body.resolution()) {
                Ok(_) => {}
                Err(
                    PcurveError::NotOnSurface { .. }
                    | PcurveError::Inexact { .. }
                    | PcurveError::NoClosedForm { .. },
                ) => lifts = false,
                // Any other cause is the writer's to state, as before.
                Err(_) => return Ok(None),
            }
        }
        if lifts {
            return Ok(None);
        }
    }
    let mut most = 0.0_f64;
    for fin in edge.fins() {
        let s = wall(fin.face)?;
        let aim = record_aim(body.resolution().zone().mm());
        match curve_surface_gap(curve, &interval, s, aim, budget, stop) {
            // A record made here for an edge with none states the gap as the writers read it
            // at their samples: a line standing the zone itself off reads past its certified
            // bound by their rounding (PF3021, the cone one resolution off), and the fitting
            // writer reads such a use past its reach as off the surface.
            Ok(gap) if gap.exceeds(limit) == Some(false) => {
                let read = if edge.accuracy().is_none() {
                    standing_rounding(curve, s, interval)
                } else {
                    0.0
                };
                most = most.max(gap.upper() + read);
            }
            Err(GapError::Undecided {
                why: Short::Exhausted(x),
                ..
            }) => return Err(CurveError::Exhausted(x).into()),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(LocalError::Stopped),
            _ => return Err(ReplaceUnsupported::KeptEdgeUnproved { edge: e }.into()),
        }
    }
    match on_surfaces(most) {
        Some(record) => Ok(Some(record)),
        None => Err(ReplaceUnsupported::KeptEdgeUnproved { edge: e }.into()),
    }
}

/// The record of an edge whose curve is proved to stand within `bound` mm of its faces'
/// surfaces; `None` where that is no accuracy.
fn on_surfaces(bound: f64) -> Option<Arc<Recorded>> {
    let bound = Length::from_mm(bound);
    Some(Arc::new(Recorded {
        acc: Accuracy::new(bound)?,
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    }))
}

/// How far the line of a touch stands off the farthest of `walls` over `interval`, proved of
/// the line as it is stored and rounded up, with the rounding the pcurve writers read it by
/// ([`standing_rounding`]). `None` where that is not proved within the approximation tolerance.
fn line_off(
    (curve, interval): (&Curve, Extent1d),
    walls: &[&Surface],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, LocalError> {
    let mut most = 0.0_f64;
    for wall in walls {
        let gap = match curve_surface_gap(
            curve,
            &interval,
            wall,
            record_aim(res.zone().mm()),
            budget,
            stop,
        ) {
            Ok(gap) => gap,
            Err(GapError::Undecided {
                why: Short::Exhausted(x),
                ..
            }) => return Err(CurveError::Exhausted(x).into()),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(LocalError::Stopped),
            Err(_) => return Ok(None),
        };
        most = most.max((gap.upper() + standing_rounding(curve, wall, interval)).next_up());
    }
    Ok((most <= res.approx().mm()).then_some(most))
}

/// The aim a kept or run-on edge's record is proved to: a width of 1/64 of the zone `zone`
/// (as the boolean's lens records, scx-boolean `build::lens`), so the record states the
/// edge's own gap to within that, not the first bound under the refusal limit (zone times
/// [`MAX_ACCURACY_RATIO`]), which later ops would read as the edge's reach.
pub(crate) fn record_aim(zone: f64) -> Aim {
    Aim::Width(zone / 64.0)
}

/// Whether face `f`'s pcurves need the fitting writer: its surface is not analytic, or one
/// of its edges' curves (new or kept) is a traced NURBS curve.
fn needs_fit(
    body: &Brep,
    f: FaceId,
    (edges, fresh): (&BTreeMap<EdgeId, (Curve, Extent1d)>, &BTreeSet<EdgeId>),
    wide: &BTreeMap<FaceId, Surface>,
) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    if wide.contains_key(&f) || !face.surface().is_analytic() {
        return true;
    }
    face.uses().any(|u| {
        let e = u.record().edge;
        // An edge with a recorded accuracy stands off its faces by up to it (a touch read at
        // the coincidence reach, PF1179), carried or cut: it has no exact pcurve.
        // So too one recorded by the replacement ([`kept_record`], PF3021).
        if fresh.contains(&e) || body.edge(e).is_some_and(|edge| edge.accuracy().is_some()) {
            return true;
        }
        match edges.get(&e) {
            Some((c, _)) => matches!(c, Curve::Nurbs(_)),
            None => body.edge(e).is_some_and(|edge| {
                matches!(
                    &edge.geometry().shape,
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(_),
                        ..
                    }
                )
            }),
        }
    })
}

/// Whether every use of `loops` lies in `s`'s domain: each pcurve's enclosure over eighths of
/// its interval inside the domain grown by a billionth of its width (the rounding of a
/// pcurve that ends on the domain's side).
pub(crate) fn uses_within(loops: &[scx_brep::LoopRecord], s: &Surface) -> bool {
    let d = s.domain();
    let inside = |p: ParamDomain, lo: f64, hi: f64| match p {
        ParamDomain::Bounded(e) => {
            let slack = 1.0e-9 * e.length();
            lo >= e.min() - slack && hi <= e.max() + slack
        }
        _ => true,
    };
    loops.iter().flat_map(|l| &l.uses).all(|u| match &u.geom {
        scx_brep::UseGeom::Pcurve { curve, interval } => (0..8).all(|i| {
            let (a, b) = (
                interval.evaluate(f64::from(i) / 8.0),
                interval.evaluate(f64::from(i + 1) / 8.0),
            );
            let bx = curve.enclose_over(a, b);
            inside(d.u, bx.x.lo, bx.x.hi) && inside(d.v, bx.y.lo, bx.y.hi)
        }),
        scx_brep::UseGeom::Point(p) => inside(d.u, p.x, p.x) && inside(d.v, p.y, p.y),
    })
}

/// What the replacement reads while it plans.
pub(crate) struct Work<'a, 'b> {
    pub(crate) body: &'a Brep,
    /// The replaced faces' new surfaces, oriented once planned.
    pub(crate) new: BTreeMap<FaceId, Surface>,
    pub(crate) res: Resolution,
    /// How far a computed point may stand from each surface it lies on.
    pub(crate) tol: f64,
    pub(crate) budget: &'b mut Budget,
    pub(crate) stop: &'b Stop,
    /// The intersections made.
    pub(crate) calls: u64,
    /// The faces at each corner where a fitted trim met the moved face past its run, off the walls
    /// by more than [`PAST_RUN`] of the tolerance; `true` where by more than all of it, so the trim
    /// could not have placed the corner.
    pub(crate) off_trims: BTreeMap<FaceId, bool>,
    /// The kept balls whose seam is laid again on their moved rims ([`crate::seams::ball`]).
    pub(crate) balls: Balls,
    /// The largest coordinates of the body's vertices, once asked ([`Self::parts_from_line`]).
    pub(crate) largest: Option<[f64; 3]>,
    /// The faces moved by one rigid map, if any.
    pub(crate) carry: Option<Carry>,
    /// The new curves the caller gives ([`replace_faces_given`]).
    pub(crate) given: BTreeMap<EdgeId, Curve>,
    /// The new points of smooth vertices the caller gives ([`replace_faces_crossing`]).
    pub(crate) images: BTreeMap<VertexId, Point3>,
    /// The images of the vertices on the common edges of two faces, by the faces in order, once read
    /// ([`Self::smooth_ends`]).
    pub(crate) touching: BTreeMap<[FaceId; 2], Vec<Point3>>,
    /// How far each face moves, as the caller gives it, and the corners' places read from it.
    pub(crate) moves: Moves,
    /// The NURBS surfaces of the faces round the change continued past their domains
    /// (LO1's [`extend`]): the same surface on the old domain, so the new edges and vertices
    /// can lie past it.
    pub(crate) wide: BTreeMap<FaceId, Surface>,
    /// Set on the second plan: no surface is continued.
    pub(crate) no_wide: bool,
    /// What the continuations in [`Work::wide`] owe ([`Work::widen`]), for the operation to
    /// note.
    pub(crate) owed: Vec<Owed>,
    /// What the traces owe ([`general::Traced::debts`]): the body's, on no one edge.
    pub(crate) traced: Vec<Owed>,
    /// The feet found on NURBS curves so far ([`Feet`]).
    pub(crate) feet: Feet,
    /// Where the edges and corners asked so far lie on their faces of `body`
    /// ([`Self::uv_on_edge`], [`Self::uv_at_corner`]).
    pub(crate) first: FirstUses,
    /// Where a loose traced branch may be taken by the pin's sampled span test (the face
    /// replacement's own sections, `PT16b`), what was so taken; `None` refuses it
    /// `Uncertified` as before.
    pub(crate) sampled: Option<Sampled>,
    /// The sections joined through a crossing node ([`nodes::through`]).
    pub(crate) noded: Vec<Arc<NurbsCurve<3>>>,
    /// Why a curve at the corner being placed gives no place, though it meets the corner's other
    /// face ([`same_sense`]).
    pub(crate) unplaced: Option<GapCause>,
    /// How far the vertex being placed may go along its curved edges, and the edge whose meeting has
    /// ended where every place found lies farther ([`turned_back`]).
    pub(crate) legs: Vec<turned_back::Leg<'a>>,
    pub(crate) ended: Option<GapCause>,
    /// The edges at the corner being placed whose section was taken beside another without being
    /// told from it ([`same_sense`]).
    pub(crate) doubted: BTreeSet<EdgeId>,
    /// Where, at the vertex being placed, a curve that tells nothing may not have it ([`same_sense`]).
    pub(crate) barred: same_sense::Barred,
    /// The edges between a round and a wall turned against each other ([`turned`], row `PF9517`).
    pub(crate) turns: BTreeMap<EdgeId, turned::Turn>,
    /// The certified runs of traced crossings beside their crossing nodes ([`NodeRun`]).
    pub(crate) node_runs: Vec<NodeRun>,
    /// The cone bands told to turn with the one beside them, or not, in this plan.
    pub(crate) cone_pairs: cone_pair::ConePairs,
    /// The frame the heal's reach is held in ([`crate::delete::Held`], PF808).
    pub(crate) held: crate::delete::Held,
    /// A shell's open faces, which stay ([`replace_faces_opened`]).
    pub(crate) open: BTreeSet<FaceId>,
    /// An inward shell that opens faces ([`Offsetting::Body`] with `inset`): an edge, not
    /// closed on itself, between two plane faces, whose ends both stand where neighbours' new
    /// surfaces cut its section ([`Work::edge`]), the cut at its end vertex coming first along
    /// the old run, runs the other way, from its start vertex's place to its end vertex's
    /// (the pin's inverted edge, `TrimmedEdge::inverted`, solidcraft#16983): the faces' new
    /// surfaces beside it have crossed over it (a lip thinner than the wall), and the faces
    /// that turn inside out with it are rebuilt after
    /// (`crate::resolve_plane_loops_crossing_themselves`). Elsewhere such an edge does not
    /// close the gap, as before.
    pub(crate) inverts: bool,
    /// Whether an edge between two faces that stay is looked at too where one of its ends
    /// passes the other ([`flip`]). Not for a draft: it takes rounds off first and lays them
    /// on the drafted edges again, and those are then not the edges they were on.
    pub(crate) passing: bool,
    /// Whether the body is the result or one on the way to it ([`Work::reshape`]).
    pub(crate) stage: Stage,
    /// The vertices placed where neighbours' new surfaces cut an edge's section (the pin's
    /// trim points that are cuts), not carried, capped, split or kept ([`Work::inverts`]).
    pub(crate) cut: BTreeSet<VertexId>,
    /// The edges written the other way round for it ([`Work::inverted`]), read by
    /// [`Work::turned_with_the_rest`].
    pub(crate) inverted_edges: BTreeSet<EdgeId>,
    /// The extension distances a deletion's extended closure tries
    /// ([`crate::delete::Distances`]).
    pub(crate) distances: crate::delete::Distances,
    /// The certified fit accuracies of the new surfaces that are fitted nets ([`Known`]).
    pub(crate) fits: BTreeMap<FaceId, Accuracy>,
    /// The definitions some new surfaces' nets follow ([`Known`]), asked first for a
    /// section of their net ([`Self::defined_section`]).
    pub(crate) definitions: Vec<Arc<Procedural>>,
    /// The margins the caller sizes its faces' sections by ([`Known::reaches`]).
    pub(crate) reaches: BTreeMap<FaceId, f64>,
    /// The walls the caller opens at edges whose faces part along them ([`replace_faces_walled`]).
    pub(crate) walls: BTreeMap<EdgeId, Opening>,
    /// Where a deletion's collapse candidates would move the gap's junctions, each as found
    /// and before its spokes are checked ([`crate::emptied_rounds`], PF4915); `None` records
    /// nothing.
    pub(crate) proposed: Option<Vec<BTreeMap<VertexId, Point3>>>,
    /// The neighbours given a reach that a deletion's closures grow, for the built body to be held
    /// to ([`crate::delete`], PF6441); `None` where a closure's own measure over its new edges
    /// decides (a reach that is not strict).
    pub(crate) grown: Option<crate::delete::spread::Kept>,
    /// The vertices placed on an unchanged edge's recorded run ([`Work::vertex`]) that stand
    /// past the tolerance of a face the edge bounds, each with that edge, the face it crossed
    /// and those faces ([`Riding`]); the vertex keeps the edge's record (row PF6282).
    pub(crate) riding: BTreeMap<VertexId, Riding>,
    /// The shell's open net faces proved to be cylinders, or elliptic ones ([`across`],
    /// rows `PF7518` and `PF7671`).
    pub(crate) rounds: BTreeMap<FaceId, oval::OpenRound>,
}

/// A vertex placed where an unchanged edge's recorded run crosses a face, standing past the
/// tolerance of a face the edge bounds (row PF6282). Every point of the run lies within the
/// edge's recorded accuracy of each face it bounds, so the vertex does too; a section of the
/// crossed face with one of those faces may end on it at that reach, and no other section
/// (a small distance to each of two surfaces does not bound the distance to their meet at a
/// shallow angle: the reach is read on the section itself, [`Work::edge`]).
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Riding {
    /// The unchanged edge.
    pub(crate) edge: EdgeId,
    /// The face its run crossed.
    pub(crate) crossed: FaceId,
    /// The faces the edge bounds that the vertex stands past the tolerance of.
    pub(crate) off: Vec<FaceId>,
    /// The edge's recorded accuracy, in mm, at least the tolerance.
    pub(crate) reach: f64,
}

impl Riding {
    /// The reach an end of a section of `faces` is read at on a vertex riding `riding`: its
    /// reach where the section is the crossed face's with a face the vertex stands off, else
    /// the tolerance `tol`. An end placed apart from the vertex (a capped end) is read at
    /// `tol` too (`capped`).
    fn section_reach(riding: Option<&Self>, faces: &[FaceId], capped: bool, tol: f64) -> f64 {
        let Some(r) = riding.filter(|_| !capped) else {
            return tol;
        };
        match faces {
            &[a, b]
                if (a == r.crossed && r.off.contains(&b))
                    || (b == r.crossed && r.off.contains(&a)) =>
            {
                r.reach.max(tol)
            }
            _ => tol,
        }
    }
}

/// Of `pieces`, the first `fits` at the tolerance at both ends (`reach` `[tol, tol]`); failing
/// that, where `reach` is wider at an end, the one piece that fits there, refused with
/// `ambiguous` where more than one does: which branch the vertex rides is not told (row
/// PF6282).
fn first_then_sole<P>(
    pieces: &[P],
    reach: [f64; 2],
    tol: f64,
    mut fits: impl FnMut(&P, [f64; 2]) -> Result<bool, LocalError>,
    ambiguous: impl FnOnce() -> LocalError,
) -> Result<Option<&P>, LocalError> {
    for p in pieces {
        if fits(p, [tol, tol])? {
            return Ok(Some(p));
        }
    }
    if reach.iter().all(|&r| r <= tol) {
        return Ok(None);
    }
    let mut sole = None;
    for p in pieces {
        if fits(p, reach)? {
            if sole.is_some() {
                return Err(ambiguous());
            }
            sole = Some(p);
        }
    }
    Ok(sole)
}

/// Whether two cylinders of one radius, `was`, are replaced by two of one radius, `now`, each in
/// its own unchanged frame: walls offset alike, whose radius alone changes (row PF7485).
///
/// No tolerance is granted. An offset cylinder keeps its frame to the bit
/// ([`Cylinder::offset`](scx_surface::Cylinder::offset)), and equal radii moved alike stay equal.
/// Axes moved aside even by less than the tolerance do not serve: the point where two nearly
/// parallel ones meet moves by as much over the sine of their angle.
fn equal_rounds(was: [&scx_surface::Cylinder; 2], now: [&scx_surface::Cylinder; 2]) -> bool {
    let one_radius = |[a, b]: [&scx_surface::Cylinder; 2]| a.radius() == b.radius();
    let kept = was.iter().zip(&now).all(|(w, n)| w.frame() == n.frame());
    kept && one_radius(was) && one_radius(now)
}

/// Which of the two conics two walls that touch one ball meet in the old edge, `old` over `run`,
/// lies along, where both run through its ends (rows PF7485, PF12092); `foot(k, p)` is the distance
/// from the whole of conic `k` of the place the walls' scaling takes `p` to ([`one_ball`]), `None`
/// where it was not found. `None` where a foot is missing, or the two readings are within `tol` of
/// each other: neither is taken unread.
///
/// The conics after are those before, scaled about the ball's centre, and lie in two planes that
/// meet in the line through the two crossings. So a place of the old edge, scaled, is on its own
/// conic to rounding, and off the other one unless it is a crossing: any station tells the two apart
/// or says nothing, whatever its parameter. Several are read because one may be a crossing: the
/// middle, all the pin's `mate_edges` compares, is on a closed edge that starts at one.
///
/// The three stations are samples that select; they prove nothing of the result.
fn nearer_ellipse(
    (old, run): (&Curve, &Extent1d),
    tol: f64,
    mut foot: impl FnMut(usize, Point3) -> Result<Option<f64>, LocalError>,
) -> Result<Option<usize>, LocalError> {
    let mut off = [0.0; 2];
    for share in [0.25, 0.5, 0.75] {
        let p = old.point(run.min() + share * run.length());
        for (k, off) in off.iter_mut().enumerate() {
            let Some(d) = foot(k, p)? else {
                return Ok(None);
            };
            *off += d;
        }
    }
    let [a, b] = off;
    Ok(if a + tol < b {
        Some(0)
    } else if b + tol < a {
        Some(1)
    } else {
        None
    })
}

/// How much of the section tolerance a fitted curve may be off by past its own run and still be
/// preferred: with all of it the edge stood up to that far off each of its walls, and where they
/// cross at a small angle the faces ran through each other. Not a limit: a corner no other
/// candidate places stands on the curve within the whole tolerance ([`Work::vertex`]).
const PAST_RUN: f64 = 0.1;

/// Whether parameter `t` of curve `c` lies on `run` itself, no slack granted (row PF6282: a
/// crossing past an unchanged edge's end is not on its recorded run, though [`Work::on_run`]
/// reads it there). A `t` in the run is on it as it stands; another `t` of a periodic curve is
/// on it where some whole number of turns takes it there, each lift `t + k period` compared
/// with both ends exactly, never as a rounded sum. A `t` too many turns away for its lift to
/// be told is not on the run.
fn within_run(c: &Curve, run: &Extent1d, t: f64) -> bool {
    /// Below this many turns the rounded count of turns from `t` to the run's start is within
    /// one of the exact count (two roundings, each half a unit in the last place).
    const RESOLVED_TURNS: f64 = (1_u64 << 50) as f64;
    if t >= run.min() && t <= run.max() {
        return true;
    }
    let ParamDomain::Periodic { period, .. } = c.domain() else {
        return false;
    };
    let first = ((run.min() - t) / period).ceil();
    if first.is_nan() || first.abs() >= RESOLVED_TURNS {
        return false;
    }
    let period = Expansion::of(period);
    let (from_min, from_max) = (
        Expansion::difference(t, run.min()),
        Expansion::difference(t, run.max()),
    );
    [first - 1.0, first, first + 1.0].iter().any(|&turns| {
        let lift = Expansion::of(turns).mul(&period);
        from_min.add(&lift).sign() >= 0 && from_max.add(&lift).sign() <= 0
    })
}

/// The traced branches a replacement took by the pin's sampled span test
/// ([`general::refit`], `Owed::TracedSpan`), or traced under [`Proofs::Sample`] with the
/// march's spans taken by that test (`DecisionSite::MarchCert`, row PF3762), and the edges
/// built on them: each such edge is recorded with the branch's [`Taken`] record.
#[derive(Default)]
pub(crate) struct Sampled {
    /// The caller's proofs: under [`Proofs::Sample`] the sections are traced through the
    /// march's decision fork ([`general::intersect_crossing_under`]).
    proofs: Proofs,
    /// Whether a loose branch is refit by the pin's sampled span test (the face
    /// replacement's own sections); else only the march's fork decides ([`Sampled::marching`]).
    refit: bool,
    /// Each refit or decided branch and its record: an accuracy by construction (a branch
    /// whose deviation is NaN or infinite is refused, never recorded exact, PF1570).
    curves: Vec<(Arc<NurbsCurve<3>>, Taken)>,
    /// The edges whose new curve is one of `curves` (or joined from them), with its record.
    edges: BTreeMap<EdgeId, Taken>,
    /// The edges on the closed form's line of a touch, or circle of a crossing, that stands off its
    /// walls ([`IntersectionCurve::near`]): each records how far, read of its stored curve
    /// ([`line_off`]).
    touches: BTreeSet<EdgeId>,
    /// The marks of decided sections with no branch: what they decided (that the surfaces
    /// do not cross there) is on no edge, so the operation's result records it.
    unbuilt: Vec<Mark>,
    /// The vertices capped ([`cap`], row `PT16c`).
    caps: Vec<cap::Cap>,
    /// Where each edge at a capped vertex now ends there.
    ends: BTreeMap<(EdgeId, VertexId), Point3>,
    /// The edges ended on a vertex their section misses at a saddle junction of fitted
    /// surfaces ([`saddle_end`], row `PF2256`), with the vertex missed and the miss.
    saddle: BTreeMap<EdgeId, (VertexId, Accuracy)>,
    /// Each certified branch that proves the crossing (`CurveBound::ToIntersection`), with its
    /// certificate as a record: written only on an edge ended at a saddle junction, whose
    /// curve turns there as tightly as the hyperbola its fitted surfaces part the junction
    /// into, so the body check can read that turn as the crossing's own knee
    /// (`scx_check::knee`, row `PF4296`); a decided branch records its bound already.
    proved: Vec<(Arc<NurbsCurve<3>>, Taken)>,
}

/// The sampled arms of the replacement's bound sites (research 105, site lint L8).
mod sampled {
    use scx_brep::{Brep, EdgeShape, VertexId};
    use scx_num::cert::{Licence, Unproved};
    use scx_num::vector3d::Point3;

    /// The Sample arm of `NodeRunSampled`: the accuracy of vertex `v`, placed at `p`, whose
    /// node run's reach is past the ratio limit: the largest distance from `p` of an end at
    /// `v` of its edges' curves as the plan builds them (the pin's trace ends on the
    /// junction, and the vertex takes the tolerance its edges' ends need), rounded up. `None`
    /// (refused) where no curve ends there or a gap is not finite.
    // the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
    #[allow(clippy::unnecessary_wraps)]
    pub(super) fn node_run_end_gap(
        lic: &Licence<'_>,
        body: &Brep,
        plan: &super::Plan,
        v: VertexId,
        p: Point3,
    ) -> Result<Unproved<Option<f64>>, core::convert::Infallible> {
        let gap = (|| {
            let mut gap: Option<f64> = None;
            for e in body.vertex(v)?.edges() {
                if plan.dropped.contains(&e.id()) {
                    continue;
                }
                let (curve, interval) = match plan.edges.get(&e.id()) {
                    Some((c, i)) => (c, *i),
                    None => match e.shape() {
                        EdgeShape::Curve { curve, interval } => (curve, *interval),
                        EdgeShape::Collapsed => continue,
                    },
                };
                for (end, t) in e.ends().into_iter().zip([interval.min(), interval.max()]) {
                    if end == v {
                        let d = (curve.point(t) - p).length();
                        if !d.is_finite() {
                            return None;
                        }
                        gap = Some(gap.map_or(d, |g| g.max(d)));
                    }
                }
            }
            gap.map(|g| g * (1.0 + 4.0 * f64::EPSILON))
        })();
        Ok(lic.unproved(gap))
    }
}

/// A traced crossing's run beside a crossing node (row PF2491): where two surfaces are
/// tangent, the spans of a crossing touching its node are bounded only by their reach from
/// the node plus the node's error, so the crossing holds its tight bound only outside a
/// ball about the node ([`general::Away`]). A vertex the section's edge ends at inside that
/// ball records the run in its accuracy, as the pin grows a vertex's tolerance there: the
/// crossing's true points beside the node lie within the ball's radius of the node, plus the
/// branch's whole bound (that of its node-side spans), so within that plus the vertex's
/// distance from the node of the vertex.
#[derive(Clone, Copy, Debug)]
pub(crate) struct NodeRun {
    /// The node.
    at: Point3,
    /// The ball about it holding the crossing's node-side spans.
    radius: f64,
    /// The crossing's whole bound, its node-side spans' (`Certificate::curve`).
    bound: f64,
}

impl NodeRun {
    /// The accuracy a vertex at `p` takes from this run: `|p - node| + radius + bound`,
    /// rounded up; `None` where `p` lies outside the ball.
    fn reach(&self, p: Point3) -> Option<f64> {
        let d = (p - self.at).length();
        (d <= self.radius).then_some((d + self.radius + self.bound) * (1.0 + 4.0 * f64::EPSILON))
    }
}

impl Sampled {
    /// No branch taken yet, the sections traced under `proofs`.
    pub(crate) fn under(proofs: Proofs) -> Self {
        Self {
            proofs,
            refit: true,
            ..Self::default()
        }
    }

    /// No branch taken yet, the sections traced under `proofs` through the march's fork
    /// alone: a loose branch is refused as before, never refit (the face deletion's ring,
    /// row PF1146, whose Prove and Defer results stay as they were).
    pub(crate) fn marching(proofs: Proofs) -> Self {
        Self {
            proofs,
            refit: false,
            ..Self::default()
        }
    }

    /// The branches taken, each with its record, and the marks of the decided sections with
    /// no branch: what a caller that traced its own sections so (the face deletion's ring,
    /// row PF1146) records on the edges it builds from them, and on the body.
    pub(crate) fn into_taken(self) -> (Vec<(Arc<NurbsCurve<3>>, Taken)>, Vec<Mark>) {
        (self.curves, self.unbuilt)
    }
}

/// How a branch in [`Sampled::curves`] was taken, and so the record of an edge built on it:
/// refit by the pin's sampled span test (`Basis::Sampled` owing `Owed::TracedSpan`, with the
/// refit's sampled deviation), or traced with its spans decided by that test
/// (`Basis::Decided` owing `Owed::MarchCert`, with the bound its samples read).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Taken {
    acc: Accuracy,
    basis: Basis,
}

impl Taken {
    /// A branch refit by the sampled span test with deviation `dev`.
    const fn refit(dev: Accuracy) -> Self {
        Self {
            acc: dev,
            basis: Basis::Sampled {
                owed: Owed::TracedSpan,
            },
        }
    }

    /// The record of a curve joined from branches taken as `self` and `other`: the larger
    /// accuracy, the bases joined ([`Basis::join`]).
    pub(crate) fn join(self, other: Self) -> Self {
        Self {
            acc: if self.acc >= other.acc {
                self.acc
            } else {
                other.acc
            },
            basis: self.basis.join(other.basis),
        }
    }

    /// The record of an edge on such a branch.
    pub(crate) fn record(self) -> Arc<Recorded> {
        Arc::new(Recorded {
            acc: self.acc,
            basis: self.basis,
        })
    }
}

/// The geometry the draft is given.
struct Plan {
    vertices: BTreeMap<VertexId, Point3>,
    /// The touches kept whole ([`Work::kept_pinch`]): each keeps its recorded accuracy.
    kept: BTreeSet<VertexId>,
    edges: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// Every face with a fin on a changed edge, and the replaced faces.
    faces: BTreeSet<FaceId>,
    /// The collapsed edges (poles) the new surfaces leave off the body (research 80 `OF16`):
    /// removed with their uses.
    dropped: BTreeSet<EdgeId>,
    /// The vertices split ([`split`], row `LO15`).
    splits: Vec<split::Split>,
    /// The edges squeezed out or flipped ([`flip`]).
    reshape: flip::Reshape,
    /// The seams' ends that go on along their faces' outlines ([`seam_end`]).
    seam_ends: Vec<seam_end::SeamEnd>,
    /// The step walls ([`step`]).
    steps: Vec<step::Step>,
    /// The open rounds that go all the way across ([`across`]).
    opened_across: BTreeSet<FaceId>,
    /// [`Work::off_trims`].
    off_trims: BTreeMap<FaceId, bool>,
}

/// How a moved vertex is placed.
enum Placing {
    /// By the carry's map: every face round it moves with it.
    Carried,
    /// At a pole or seam crossing of its one face.
    Lone(FaceId),
    /// Where one of its edges' curves meets a surface of one of its faces.
    Hit,
    /// A pole of its face that the new surfaces leave off the body: on the section of its
    /// two faces nearest the new pole ([`Work::pole_leaves`]).
    Leaves(FaceId),
    /// A pole (the edge) in the opening between two walls, its face ended on both
    /// ([`socket_corner`]).
    Off(socket_corner::SocketCorner, EdgeId),
}

/// What a traced section does with a branch that is not certified to the bar and that the
/// sampled span test does not take ([`Work::trace_with`]).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Loose {
    /// The section is refused, [`SsiError::Uncertified`].
    Refuse,
    /// The branch is kept among the pieces, and the section is [`NewCurve::Kept`]: the
    /// caller picks its pieces itself, through [`kept::Picks`], which refuses a loose one.
    Keep,
}

/// A curve [`Work::vertex`] places a vertex on: its rank, the curve, the faces it lies on,
/// an unchanged edge, with its run beside a curved face that stays, an unchanged edge's record, and the edge.
type Candidate = (
    u8,
    Curve,
    Vec<FaceId>,
    Option<(EdgeId, Option<Extent1d>)>,
    Option<HeldEdge>,
    EdgeId,
);

/// The rank of a turned wall's ruling ([`turned`]), before every other: the round's end arc meets
/// the wall there no deeper than the resolution, which reads as one touch beside the ruling.
const RULING: u8 = 4;

/// An unchanged edge's run and its recorded accuracy, the reach within which every point of
/// that run lies of each face the edge bounds.
#[derive(Clone, Copy)]
struct HeldEdge {
    edge: EdgeId,
    interval: Extent1d,
    acc: f64,
}

/// A branch [`Loose::Keep`] kept, with the point its trace named.
type Held = (Arc<NurbsCurve<3>>, Point3);

/// What a caller carries into [`replace_judged`] from how it made the faces: the given edges'
/// records, the fitted faces' accuracies, and the procedural definitions their nets follow.
/// What an offset knows of its new surfaces ([`replace_faces_opened`]): the nets' fits, the
/// definitions some nets follow, the faces' margins, and how far each face moves along its
/// surface's natural normal.
type NewSurfaces = (
    BTreeMap<FaceId, Fit>,
    Vec<Arc<Procedural>>,
    BTreeMap<FaceId, f64>,
    BTreeMap<FaceId, f64>,
);

type Carried = (
    BTreeMap<EdgeId, Arc<Recorded>>,
    BTreeMap<FaceId, Accuracy>,
    Vec<Arc<Procedural>>,
    Moves,
);

/// A blend's surface as its placed net, which its points are exactly
/// ([`Procedural::exact_net`]); `None` for any other surface.
fn net_of_blend(s: &Surface) -> Option<Surface> {
    match s {
        Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_)) => {
            p.exact_net().map(|n| Surface::Nurbs(Arc::new(n.clone())))
        }
        _ => None,
    }
}

/// A certified traced section ([`Work::trace`]).
pub(crate) enum Trace {
    /// The surfaces are one where they meet, and no branch leaves the overlap.
    Coincident,
    /// The branches, each certified or recorded Sampled ([`Work::sampled`]), and the isolated
    /// points where the surfaces touch.
    Pieces {
        pieces: Vec<IntersectionCurve>,
        touches: Vec<Point3>,
    },
}

/// A curve's crossing with a surface: its parameter on the curve, its point, how they meet.
type Crossing = (f64, Point3, HitContact);

/// Where a hit is looked for ([`Work::hit_contact`]): the old place, the run of an unchanged edge,
/// and the vertex with the three faces that cross there.
type Sought<'r> = (Point3, Option<OnRun<'r>>, Option<same_sense::Corner>);

/// What tells hits apart ([`Work::hit_contact`]): the places preferred, the two faces that touch at
/// the vertex, and the ways into the faces of rounds that stay.
type Told<'r> = (&'r [Point3], &'r [FaceId], &'r [&'r beside::Side]);

/// A curve asked against a face at a vertex ([`Work::vertex`]), and how its hits are told apart.
#[derive(Clone, Copy)]
struct Hand<'r> {
    curve: &'r Curve,
    from: Sought<'r>,
    by: Told<'r>,
    /// The faces and the record of the curve's edge, where it is unchanged.
    held: Option<(&'r [FaceId], HeldEdge)>,
    crossed: FaceId,
}

impl<'r> Hand<'r> {
    /// For a crossing at `t` on an unchanged edge's recorded run: the faces it is read against at
    /// that edge's accuracy, the edge and the face crossed.
    fn rides(&self, t: f64) -> Option<(&'r [FaceId], HeldEdge, FaceId)> {
        self.held
            .filter(|(_, h)| within_run(self.curve, &h.interval, t))
            .map(|(fins, h)| (fins, h, self.crossed))
    }
}

/// A corner of four or more faces, as [`shared_corner::Choice`] asks of it.
struct AtCorner<'r, 'w, 'a, 'b> {
    work: &'w mut Work<'a, 'b>,
    faces: &'r BTreeSet<FaceId>,
    edges: (&'r [CornerEdge], &'r BTreeMap<EdgeId, NewCurve>),
}

impl<'r> shared_corner::Corner for AtCorner<'r, '_, '_, '_> {
    type Hand = Hand<'r>;

    /// As [`Work::placed_within`] takes `p`: a face beside an unchanged edge whose run `p` rides
    /// allows that edge's recorded accuracy.
    fn on_faces(&mut self, p: Point3, at: Option<(Hand<'r>, f64)>) -> Result<bool, LocalError> {
        let rides = at.and_then(|(hand, t)| hand.rides(t));
        let Work {
            wide,
            new,
            body,
            tol,
            budget,
            stop,
            ..
        } = &mut *self.work;
        let faces = self.faces.iter().map(|f| {
            let own = || new.get(f).or_else(|| body.face(*f).map(Face::surface));
            let s = wide
                .get(f)
                .or_else(own)
                .ok_or_else(|| absent((*f).into()))?;
            let held = rides.filter(|(fins, ..)| fins.contains(f));
            Ok((s, held.map_or(*tol, |(_, h, _)| h.acc.max(*tol))))
        });
        shared_corner::on_faces(faces, p, budget, stop)
    }

    fn on_edges(&mut self, p: Point3) -> Result<bool, LocalError> {
        let Work {
            feet,
            tol,
            budget,
            stop,
            ..
        } = &mut *self.work;
        shared_corner::on_edges(self.edges, (p, *tol), feet, budget, stop)
    }

    fn choose(
        &mut self,
        hand: Hand<'r>,
        hits: Vec<Crossing>,
    ) -> Result<Option<Crossing>, LocalError> {
        self.work.chosen(hand.curve, hits, hand.from, hand.by)
    }

    fn pay(&mut self) -> Result<(), LocalError> {
        shared_corner::pay(self.work.budget, self.work.stop)
    }
}

/// An edge's curve after the replacement, before its piece is chosen.
#[derive(Clone)]
pub(crate) enum NewCurve {
    /// The pieces of its faces' new surfaces' intersection, and whether it gave points only.
    Pieces(Vec<IntersectionCurve>, bool),
    /// The pieces of the replacement's own section of an edge's two new surfaces, some not
    /// certified to the bar ([`Work::edge_section`], row PF2487): reached only through
    /// [`Self::picks`].
    Kept(kept::Kept),
    /// A seam's new iso line: a cylinder's or cone's ruling, a sphere's meridian, a torus's
    /// meridian or parallel.
    Seam(Curve),
    /// The old curve under the carry's map, and its interval moved onto the image.
    Carried(Curve, Extent1d),
    /// The caller's curve ([`replace_faces_given`]), running as the old one did.
    Given(Curve),
    /// The surfaces are one.
    Coincident,
}

impl NewCurve {
    /// The pieces of a section, to pick an edge's or a vertex's curve from; `None` for any
    /// other curve. A pick of a loose branch is refused ([`kept::Picks::pick`]).
    pub(crate) fn picks(&self) -> Option<kept::Picks<'_>> {
        match self {
            Self::Pieces(ps, _) => Some(kept::Picks::sure(ps)),
            Self::Kept(k) => Some(k.picks()),
            _ => None,
        }
    }
}

const SIDES: [Approach; 2] = [Approach::Above, Approach::Above];

/// Maximum distance for Cartesian plane frames. Along the normal the farthest
/// point is at one end of the moved vertices' range. Off the normal the
/// projection can still leave a rounding residual. Use the ends only if those
/// residuals cannot change the maximum squared distance, in either sum order.
fn axial_far<'a>(new: impl Iterator<Item = &'a Surface>, points: Extent3d) -> Option<f64> {
    let axial = |a: Vec3| {
        let v = a.map(f64::abs);
        v == Vec3::X || v == Vec3::Y || v == Vec3::Z
    };
    let (lo, hi) = (points.min(), points.max());
    let mut scale = lo.max_dimension().max(hi.max_dimension()).max(1.0);
    let mut far = 0.0_f64;
    for s in new {
        let Surface::Plane(plane) = s else {
            return None;
        };
        let frame = plane.frame();
        let (x, y, o) = (*frame.x(), *frame.y(), frame.origin());
        if !axial(x) || !axial(y) {
            return None;
        }
        let (a, b, c) = if x.x == 0.0 && y.x == 0.0 {
            (lo.x, hi.x, o.x)
        } else if x.y == 0.0 && y.y == 0.0 {
            (lo.y, hi.y, o.y)
        } else {
            (lo.z, hi.z, o.z)
        };
        scale = scale.max(o.max_dimension());
        far = far.max((a - c).abs()).max((b - c).abs());
    }
    // Each tangential residual is p - (o + (p - o)). All three
    // operations are on magnitudes below 4 * scale. The floor of 1
    // covers subnormals. An overflowing square keeps the usual scan.
    let e = 16.0 * f64::EPSILON * scale;
    let d = far * far;
    (d.is_finite() && d + (e * e + e * e) == d).then(|| Vec3::new(far, 0.0, 0.0).length())
}

/// A cylinder's nearest point is on one turn, at the vertex's projected
/// height. Bound all these feet at once, including height rounding. A
/// cylinder or vertex can be skipped if even the farthest corner cannot
/// raise the maximum. Use the same coordinate differences, squares and
/// square root as in the actual distance.
fn cylinder_far<'a>(new: impl Iterator<Item = &'a Surface>, points: &[Point3]) -> Option<f64> {
    let b = Extent3d::hull(points.iter().copied())?;
    let mut far = 0.0_f64;
    for s in new {
        let Surface::Cylinder(c) = s else { return None };
        let h = c.foot_height_over(&b, 0.0);
        let uv = Extent2d::from_bounds(0.0, h.lo, c.arcs().length(), h.hi)?;
        let feet = s.box_over_whole_arcs(uv)?;
        let (a, z) = (b.max() - feet.min(), feet.max() - b.min());
        if Vec3::new(a.x.max(z.x), a.y.max(z.y), a.z.max(z.z)).length() <= far {
            continue;
        }
        for &p in points {
            if feet.max_distance_to_point(p) > far {
                far = far.max(c.invert(p, None).foot().distance);
            }
        }
    }
    Some(far)
}

impl<'a, 'b> Work<'a, 'b> {
    /// A fresh work state over `body` at `res`, with no replacement surfaces or cached readings.
    pub(crate) fn new(
        body: &'a Brep,
        res: Resolution,
        budget: &'b mut Budget,
        stop: &'b Stop,
    ) -> Self {
        Self {
            body,
            new: BTreeMap::new(),
            res,
            tol: res.xsect().mm(),
            budget,
            stop,
            calls: 0,
            off_trims: BTreeMap::new(),
            balls: Balls::default(),
            largest: None,
            carry: None,
            given: BTreeMap::new(),
            images: BTreeMap::new(),
            touching: BTreeMap::new(),
            moves: Moves::default(),
            wide: BTreeMap::new(),
            no_wide: false,
            owed: Vec::new(),
            traced: Vec::new(),
            feet: Feet::default(),
            first: FirstUses::default(),
            sampled: None,
            fits: BTreeMap::new(),
            definitions: Vec::new(),
            reaches: BTreeMap::new(),
            walls: BTreeMap::new(),
            proposed: None,
            grown: None,
            riding: BTreeMap::new(),
            rounds: BTreeMap::new(),
            noded: Vec::new(),
            unplaced: None,
            legs: Vec::new(),
            ended: None,
            doubted: BTreeSet::new(),
            barred: same_sense::Barred::default(),
            turns: BTreeMap::new(),
            node_runs: Vec::new(),
            cone_pairs: cone_pair::ConePairs::default(),
            held: crate::delete::Held::WORLD,
            open: BTreeSet::new(),
            inverts: false,
            passing: false,
            stage: Stage::Final,
            cut: BTreeSet::new(),
            inverted_edges: BTreeSet::new(),
            distances: crate::delete::Distances::Automatic,
        }
    }
}

impl Work<'_, '_> {
    /// Whether the carry moves face `f`.
    fn carries_face(&self, f: FaceId) -> bool {
        self.carry.as_ref().is_some_and(|c| c.faces.contains(&f))
    }

    /// Whether the carry moves one of `faces` and moves or leaves in place each other.
    fn carries_all(&self, faces: &[FaceId]) -> bool {
        self.carry.as_ref().is_some_and(|c| {
            faces.iter().any(|f| c.faces.contains(f))
                && faces
                    .iter()
                    .all(|f| c.faces.contains(f) || c.still.contains(f))
        })
    }

    /// Whether the carry moves edge `e`: every face of it, or one of them along the others.
    fn carries_edge(&self, e: EdgeId) -> Result<bool, LocalError> {
        if self.carry.is_none() {
            return Ok(false);
        }
        Ok(self.carries_all(&self.around(e)?))
    }

    /// Whether the carry moves every face round vertex `v`.
    fn carries_vertex(&self, v: VertexId) -> Result<bool, LocalError> {
        if self.carry.is_none() {
            return Ok(false);
        }
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut faces = Vec::new();
        for e in vx.edges() {
            faces.extend(self.around(e.id())?);
        }
        // a vertex of no edge has no face the map leaves behind
        Ok(faces.is_empty() || self.carries_all(&faces))
    }

    /// The old geometry of edge `e` under the carry's map.
    fn carried(&self, e: EdgeId) -> Result<Option<NewCurve>, LocalError> {
        let Some(carry) = &self.carry else {
            return Ok(None);
        };
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        let (image, shift) = curve.transformed(&carry.map)?;
        let ivl = shift
            .extent(*interval)
            .ok_or(LocalDefect::Curve(CurveError::NotFinite(Part::Map)))?;
        Ok(Some(NewCurve::Carried(image, ivl)))
    }

    /// The line a carried seam goes on along where its net goes on Ruled ([`Carry::promotes`]):
    /// the continued net's own, where the seam is known to be that line of it. The seam's own
    /// curve goes on otherwise (a ball's meridian goes round where its net goes straight), and is
    /// on the net only as far as the edge was: it is refused where its new end is off a face
    /// ([`GapCause::OffSurface`]). So is an edge between two faces, which are continued each on
    /// its own.
    ///
    /// Known is meant over the whole run, not at places on it ([`held_line::on`]), at both of the seam's
    /// sides, each within the tolerance of the one line that is taken. An edge the map carries
    /// whole keeps its image.
    fn carried_on(&self, e: EdgeId) -> Result<Option<NewCurve>, LocalError> {
        if self.carry.as_ref().is_none_or(|c| c.promotes) {
            return Ok(None);
        }
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return Ok(None);
        };
        let [a, b] = edge.ends();
        // a straight edge goes on as the net does
        if curve.as_line().is_some() || self.carries_vertex(a)? && self.carries_vertex(b)? {
            return Ok(None);
        }
        let faces = self.around(e)?;
        let Some(&f) = faces.first().filter(|f| faces.iter().all(|g| g == *f)) else {
            return Ok(None);
        };
        let Some(Surface::Nurbs(n)) = self.wide.get(&f) else {
            return Ok(None);
        };
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let mut line: Option<held_line::Held> = None;
        for u in face.uses().filter(|u| u.record().edge == e) {
            let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() else {
                return Ok(None);
            };
            let Some(at) = held_line::on(n, curve, interval, self.tol) else {
                return Ok(None);
            };
            match &line {
                None => line = Some(at),
                Some(one) if one.holds(&at, self.tol) => {}
                Some(_) => return Ok(None),
            }
        }
        Ok(line.map(|l| NewCurve::Seam(Curve::Nurbs(Arc::new(l.line)))))
    }

    /// The face's surface after the replacement.
    fn surface(&self, f: FaceId) -> Option<&Surface> {
        self.wide.get(&f).or_else(|| self.own(f))
    }

    /// The face's surface after the replacement, before any extension.
    fn own(&self, f: FaceId) -> Option<&Surface> {
        self.new
            .get(&f)
            .or_else(|| self.body.face(f).map(Face::surface))
    }

    pub(crate) fn surface_of(&self, f: FaceId) -> Result<&Surface, LocalError> {
        self.surface(f).ok_or_else(|| absent(f.into()))
    }

    pub(crate) fn foot(&mut self, s: &Surface, p: Point3) -> Result<(Point2, f64), LocalError> {
        let inv = s.invert(p, None, None, self.budget, self.stop)?;
        let f = inv.foot();
        Ok((f.at, f.distance))
    }

    /// The foot of `p` on the part of `s` that holds `uv` ([`Surface::foot_by`]), `None` where it
    /// is not proved on it.
    pub(crate) fn foot_by(
        &mut self,
        s: &Surface,
        p: Point3,
        uv: Point2,
    ) -> Result<Option<Point2>, LocalError> {
        let near = (uv, Length::from_mm(self.tol));
        Ok(s.foot_by(p, near, self.budget, self.stop)?)
    }

    /// [`Face::uv_on_edge`] of the body's face `f`, whose loops are walked once in a plan,
    /// charged a unit for each use.
    pub(crate) fn uv_on_edge(
        &mut self,
        f: FaceId,
        e: EdgeId,
        t: f64,
    ) -> Result<Option<Point2>, LocalError> {
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        self.walk(face)?;
        Ok(self.first.uv_on_edge(face, e, t))
    }

    /// [`Face::uv_at_corner`] of the body's face `f`, walked as in [`Self::uv_on_edge`].
    pub(crate) fn uv_at_corner(
        &mut self,
        f: FaceId,
        v: VertexId,
    ) -> Result<Option<Point2>, LocalError> {
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        self.walk(face)?;
        Ok(self.first.uv_at_corner(face, v))
    }

    fn walk(&mut self, face: Face<'_>) -> Result<(), LocalError> {
        let (budget, stop) = (&mut *self.budget, self.stop);
        self.first.read(face, || -> Result<(), CurveError> {
            stop.check()?;
            Ok(budget.charge(1)?)
        })?;
        Ok(())
    }

    /// Two full planar sections of a fixed cylinder run the same way
    /// round it if their oriented normals point the same way along its
    /// axis. A tilt can move the rim so far along that axis that the
    /// nearest point to the old start is across the cylinder. Comparing
    /// tangents there can reverse just one end of the wall.
    fn runs_round_cylinder(&self, faces: &[FaceId], old: &Curve, new: &Curve) -> Option<bool> {
        let &[a, b] = faces else { return None };
        let (cap, wall) = if self.new.contains_key(&a) {
            (a, b)
        } else {
            (b, a)
        };
        if self.new.contains_key(&wall)
            || !matches!(self.new.get(&cap)?, Surface::Plane(_))
            || !matches!(self.body.face(cap)?.surface(), Surface::Plane(_))
        {
            return None;
        }
        let Surface::Cylinder(cylinder) = self.body.face(wall)?.surface() else {
            return None;
        };
        let axis = cylinder.frame().z().as_vec();
        let winding = |c: &Curve| {
            let (frame, sense) = match c {
                Curve::Circle(c) => (c.frame(), c.sense()),
                Curve::Ellipse(e) => (e.frame(), e.sense()),
                _ => return None,
            };
            let slope = frame.z().as_vec().dot(axis) * sense.sign();
            (slope.abs() > SQUARE).then_some(slope > 0.0)
        };
        Some(winding(old)? == winding(new)?)
    }

    /// Whether the new curve and run `new` of edge `e` keep the side of their faces that the
    /// old ones had, where one of the faces is on a net (row PF9549).
    ///
    /// Two surfaces that cross twice (a ball and the cone of its mouth's bevel, continued down
    /// into the ball) cross the other way round the second time. A net has ends, and where the
    /// crossing the edge was on runs off them the other one may be all that is found: a sound
    /// body, but not this one. So a closed edge must run round `nA x nB` as it did, and a seam
    /// must end on each face across its end from the side it did. The new normals at the old
    /// place are asked too: a face given a surface of another shape may turn the angle over
    /// where the edge stands, and that is no other crossing. Where either reading is of faces
    /// that touch, nothing is said.
    ///
    /// A veto, not a proof that the edge kept its crossing: an open edge between two faces is not
    /// asked, and two crossings with a third between them can run the same way.
    ///
    /// perf: up to eight feet for a closed edge or a seam's end beside a net, none elsewhere.
    ///
    /// # Errors
    ///
    /// [`GapCause::OtherCrossing`] where both readings are turned over.
    fn on_own_branch(
        &mut self,
        e: EdgeId,
        (curve, ivl): &(Curve, Extent1d),
    ) -> Result<(), LocalError> {
        let faces = self.around(e)?;
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: old,
            interval: was,
        } = edge.shape()
        else {
            return Ok(());
        };
        let ends = edge.ends();
        // the point and the way into the edge at its start or its end
        let start =
            |c: &Curve, i: &Extent1d| (c.point(i.min()), c.jet::<1>(i.min(), Approach::Above).d[0]);
        let end = |c: &Curve, i: &Extent1d| {
            (c.point(i.max()), -c.jet::<1>(i.max(), Approach::Below).d[0])
        };
        let net = |w: &Self, f: FaceId| {
            w.body
                .face(f)
                .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
        };
        let mut asks = Vec::new();
        match faces.as_slice() {
            &[a, b] if a != b && ends[0] == ends[1] => {
                if net(self, a) || net(self, b) {
                    asks.push((vec![a, b], start(old, was), start(curve, ivl)));
                }
            }
            &[g] | &[g, _] if faces.iter().all(|f| *f == g) && net(self, g) => {
                for (v, o, n) in [
                    (ends[0], start(old, was), start(curve, ivl)),
                    (ends[1], end(old, was), end(curve, ivl)),
                ] {
                    let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
                    let across: BTreeSet<FaceId> = vx
                        .edges()
                        .flat_map(scx_brep::Edge::fins)
                        .map(|x| x.face)
                        .filter(|f| *f != g)
                        .collect();
                    asks.extend(across.into_iter().map(|f| (vec![f], o, n)));
                }
            }
            _ => {}
        }
        for (of, (op, od), (np, nd)) in asks {
            let mut before = Vec::new();
            let mut there = Vec::new();
            let mut after = Vec::new();
            for &f in &of {
                let own = self.body.face(f).ok_or_else(|| absent(f.into()))?;
                let (own, new) = (own.surface().clone(), self.surface_of(f)?.clone());
                for (s, p, to) in [
                    (&own, op, &mut before),
                    (&new, op, &mut there),
                    (&new, np, &mut after),
                ] {
                    let (uv, _) = self.foot(s, p)?;
                    to.extend(s.normal(uv, SIDES).map(scx_num::math::UnitVec3::as_vec));
                }
            }
            // the sine between the run and the crossed face, or the cosine to `nA x nB`
            let turn = |run: Vec3, n: &[Vec3]| {
                let n = match *n {
                    [x] if of.len() == 1 => x,
                    [x, y] => match x.cross(y) {
                        c if c.length() > SQUARE => c * (1.0 / c.length()),
                        _ => return 0.0,
                    },
                    _ => return 0.0,
                };
                run.dot(n) / run.length()
            };
            let (o, h, n) = (turn(od, &before), turn(od, &there), turn(nd, &after));
            let over = |a: f64| a.abs() > SQUARE && n.abs() > SQUARE && (a > 0.0) != (n > 0.0);
            if over(o) && over(h) {
                return Err(gap(faces, GapCause::OtherCrossing { edge: e }).into());
            }
        }
        Ok(())
    }

    /// The normal of `s` at `uv`, the place of `p` on it, as a body's edge that ends there sees it.
    /// Within the tolerance of a point the surface's rulings or meridians all run to, that is the
    /// limit there on a ball's net (a net has no normal of its own at such a point, or one of its
    /// points' roundings) and `None` at a tip, a cone's or its net's: each ruling brings its own
    /// normal, and a rounding past the tip they all point the other way.
    fn normal_or_limit(
        &mut self,
        s: &Surface,
        uv: Point2,
        p: Point3,
    ) -> Result<Option<Vec3>, LocalError> {
        if matches!(s, Surface::Cone(c) if c.pole().point.distance(p) <= self.tol) {
            return Ok(None);
        }
        // perf: a point of each side with an end, and the pole read only where `p` is on that side
        let d = s.domain();
        for side in Boundary::ALL {
            let end = |d: ParamDomain, last: bool| match d {
                ParamDomain::Bounded(e) => Some(if last { e.max() } else { e.min() }),
                _ => None,
            };
            let on = match side {
                Boundary::UMin | Boundary::UMax => {
                    end(d.u, side == Boundary::UMax).map(|u| Point2::new(u, uv.y))
                }
                Boundary::VMin | Boundary::VMax => {
                    end(d.v, side == Boundary::VMax).map(|v| Point2::new(uv.x, v))
                }
            };
            let Some(on) = on else { continue };
            if s.point(on).distance(p) > self.tol {
                continue;
            }
            // an offset's pole is read on its base's net
            let mut under = s;
            while let Surface::Procedural(q) = under
                && let Definition::Offset(o) = q.definition()
            {
                under = o.base();
            }
            let Some(net) = under.exact_net() else {
                continue;
            };
            // the sides' rows, and the net beside a pole
            let points = net.points().nrows() * net.points().ncols();
            self.spend(points as u64)?;
            let point = match s {
                Surface::Nurbs(_) => s.collapsed_side(side),
                _ => s.is_smooth_pole(side).unwrap_or(true),
            };
            if point {
                let limit = s.pole_normal(on).ok().flatten();
                return Ok(limit.map(scx_num::math::UnitVec3::as_vec));
            }
        }
        Ok(s.normal(uv, SIDES).map(scx_num::math::UnitVec3::as_vec))
    }

    /// Whether a new edge's run `new` at its start agrees with the run of the old edge `e` at its
    /// start (its parameter and direction there), read against the edge's two faces: each run's
    /// sign against the cross of the faces' normals there (the old surfaces at the old point, the
    /// new at the new; the new surfaces are oriented as the old, [`Self::orient`]). `None` where
    /// the faces are not two distinct ones, a normal is not read (as at a cone's tip,
    /// [`Self::normal_or_limit`]), the normals are within [`SQUARE`] of parallel (the faces touch
    /// there), or either run is within [`SQUARE`] of square to the cross: the runs are then compared
    /// alone.
    fn run_against_faces(
        &mut self,
        (e, faces): (EdgeId, &[FaceId]),
        (old_t, old_dir): (f64, Vec3),
        (new_p, new_dir): (Point3, Vec3),
    ) -> Result<Option<bool>, LocalError> {
        let &[a, b] = faces else {
            return Ok(None);
        };
        if a == b {
            return Ok(None);
        }
        // The old faces are read at the edge's own place on them.
        let (pa, pb) = (self.uv_on_edge(a, e, old_t)?, self.uv_on_edge(b, e, old_t)?);
        let (Some(pa), Some(pb)) = (pa, pb) else {
            return Ok(None);
        };
        let body = self.body;
        let mut old = |f: FaceId, at: Point2| {
            let s = body.face(f).ok_or_else(|| absent(f.into()))?.surface();
            self.normal_or_limit(s, at, s.point(at))
        };
        let (Some(oa), Some(ob)) = (old(a, pa)?, old(b, pb)?) else {
            return Ok(None);
        };
        // A face that stays keeps its uv: its new point is on the part its old one is on.
        let mut new = |f: FaceId, near: Point2| -> Result<Option<Vec3>, LocalError> {
            let s = self.surface_of(f)?.clone();
            let uv = if self.new.contains_key(&f) {
                Some(self.foot(&s, new_p)?.0)
            } else {
                self.foot_by(&s, new_p, near)?
            };
            let Some(uv) = uv else { return Ok(None) };
            self.normal_or_limit(&s, uv, new_p)
        };
        let (Some(na), Some(nb)) = (new(a, pa)?, new(b, pb)?) else {
            return Ok(None);
        };
        // The cross's own length is the sine between the (unit) normals: within `SQUARE` of
        // parallel the faces touch there and the cross gives no direction.
        let along = |run: Vec3, x: Vec3, y: Vec3| {
            let c = x.cross(y);
            if c.length() <= SQUARE * x.length() * y.length() {
                return 0.0;
            }
            run.dot(c) / (run.length() * c.length())
        };
        let (o, n) = (along(old_dir, oa, ob), along(new_dir, na, nb));
        if !(o.abs() > SQUARE && n.abs() > SQUARE) {
            return Ok(None);
        }
        Ok(Some((o > 0.0) == (n > 0.0)))
    }

    /// Whether `e` is a seam or pole edge laid again on its ball ([`Self::balls`]).
    pub(crate) fn lifts(&self, e: EdgeId) -> bool {
        self.balls.has(e)
    }

    /// Whether `v` is a corner of a ball's rim of several circles whose seam is laid again: the
    /// poles that stood there say nothing of its place.
    fn on_laid_rim(&self, v: VertexId) -> bool {
        self.body
            .vertex(v)
            .is_some_and(|vx| vx.edges().any(|e| self.balls.has_on_arcs(e.id())))
    }

    /// The edge's two faces, the same face twice for a seam.
    pub(crate) fn fins(&self, e: EdgeId) -> Result<[FaceId; 2], LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let mut fins = edge.fins().map(|f| f.face);
        match (fins.next(), fins.next(), fins.next()) {
            (Some(a), Some(b), None) => Ok([a, b]),
            _ => Err(ReplaceUnsupported::NonManifold { edge: e }.into()),
        }
    }

    /// The faces of the edge's fins: one for a collapsed edge (a pole), two, or four and more
    /// where walls touch along the edge.
    fn around(&self, e: EdgeId) -> Result<Vec<FaceId>, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        if fins.is_empty() {
            return Err(ReplaceUnsupported::NonManifold { edge: e }.into());
        }
        Ok(fins)
    }

    /// How the two walls of `faces` are scaled where they touch one ball before and after
    /// ([`one_ball`]).
    fn on_one_ball(&self, faces: &[FaceId]) -> Result<Option<one_ball::Scaled>, LocalError> {
        let &[a, b] = faces else { return Ok(None) };
        let was = |f: FaceId| self.body.face(f).ok_or_else(|| absent(f.into()));
        let was = [was(a)?.surface(), was(b)?.surface()];
        let now = [self.surface_of(a)?, self.surface_of(b)?];
        Ok(one_ball::Scaled::of(was, now, self.tol))
    }

    fn plan(&mut self) -> Result<Plan, LocalError> {
        let body = self.body;
        self.cone_pairs = cone_pair::ConePairs::default();
        // The replaced faces' edges, the neighbours and the supported kinds.
        let mut changed: BTreeSet<EdgeId> = BTreeSet::new();
        let mut seams: BTreeSet<EdgeId> = BTreeSet::new();
        // A kept net on a plane with a pole at a moved vertex moves as that plane.
        self.continue_planes()?;
        let replaced: Vec<FaceId> = self.new.keys().copied().collect();
        for &g in &replaced {
            let face = body.face(g).ok_or_else(|| absent(g.into()))?;
            if self.new.get(&g).is_some_and(is_procedural) {
                return Err(ReplaceUnsupported::Procedural { face: g }.into());
            }
            for u in face.uses() {
                changed.insert(u.record().edge);
            }
        }
        for &e in &changed {
            // A carried edge keeps its image here, and its faces need not be two (a sheet's
            // open edge, carried with its one face). Only one whose image stops short of a new
            // end is met again, once the vertices have their places (`Self::falls_short`).
            if is_collapsed(body, e)? || self.carries_edge(e)? {
                continue;
            }
            let [a, b] = self.fins(e)?;
            for f in [a, b] {
                if self.surface(f).is_none_or(is_procedural) {
                    return Err(ReplaceUnsupported::Procedural { face: f }.into());
                }
            }
            if a == b && !self.carries_face(a) {
                seams.insert(e);
                if !self.surface_of(a)?.is_analytic() {
                    // Refused here, before any section is made, where the net has none.
                    self.net_seam(a, e)?;
                    continue;
                }
                if self.surface_of(a)?.domain().u.period().is_none() {
                    return Err(ReplaceRefusal::SeamOpens { face: a }.into());
                }
            }
        }
        // A carried face keeps its side: the map is a proper rigid motion.
        for &g in &replaced {
            if !self.carries_face(g) {
                self.orient(g)?;
            }
        }
        // The vertices that move and every edge they end.
        let mut moved: BTreeSet<VertexId> = BTreeSet::new();
        for &e in &changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            moved.extend(edge.ends());
        }
        let mut touched: BTreeSet<EdgeId> = changed.clone();
        for &v in &moved {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            touched.extend(vx.edges().map(scx_brep::Edge::id));
        }
        // A ball whose rims move about another axis than its own, or round several, has its seam
        // laid again when they are placed: the seam it had places nothing.
        let mut meter = Meter::new(self.budget, self.stop);
        // each face once, one that keeps its seam too
        let mut asked: BTreeSet<FaceId> = BTreeSet::new();
        for f in touched
            .iter()
            .filter_map(|&e| body.edge(e))
            .flat_map(scx_brep::Edge::fins)
        {
            if asked.insert(f.face)
                && let Some(face) = body.face(f.face)
                && let Some(ball) =
                    ball::lifted(body, face, |g| self.new.get(&g), self.res, &mut meter)?
            {
                self.balls.insert(f.face, ball);
            }
        }
        touched.retain(|e| !self.lifts(*e));
        changed.retain(|e| !self.lifts(*e));
        seams.retain(|e| !self.lifts(*e));
        // Nor has a vertex only that seam and the poles ended at a place to go to.
        moved
            .retain(|&v| (body.vertex(v)).is_none_or(|vx| vx.edges().any(|e| !self.lifts(e.id()))));
        // The vertices inside an arc of a ball's rim go between the arc's corners once those have
        // their places, where one of them moves: the arc's edges are cut again there.
        let loose: Vec<ball::Loose> = (self.balls.of.values())
            .flat_map(|b| &b.loose)
            .filter(|l| l.ends.iter().any(|v| moved.contains(v)))
            .cloned()
            .collect();
        for &v in loose.iter().flat_map(|l| &l.at) {
            moved.insert(v);
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            let edges = vx.edges().map(scx_brep::Edge::id);
            touched.extend(edges.filter(|e| !self.lifts(*e)));
        }
        // The NURBS surfaces round the change, continued past their domains; a new one only
        // where it is a flat chart or a net the rigid map carries off its own end (`widen`), and
        // after the kept ones, whose continuations a chart is measured to: a wall that curves
        // away is met past its own end.
        let mut near: BTreeSet<FaceId> = BTreeSet::new();
        for &e in &touched {
            near.extend(self.around(e)?);
        }
        let (moving, kept): (Vec<_>, Vec<_>) =
            near.into_iter().partition(|f| self.new.contains_key(f));
        for f in kept.into_iter().chain(moving) {
            self.widen(f)?;
        }
        // How each moved vertex is placed: by the map, at a pole or seam crossing of its one
        // face, or by a curve meeting a surface.
        // Edges between faces of one plane moved apart along it: a wall each ([`step`]),
        // whose ends the step places.
        self.read_open_rounds(&changed)?;
        let steps = self.steps(&changed)?;
        self.passed_have_steps(&changed, &steps)?;
        let mut fixed: BTreeSet<VertexId> = steps.iter().flat_map(step::Step::vertices).collect();
        fixed.extend(loose.iter().flat_map(|l| l.at.iter().copied()));
        let mut placing: BTreeMap<VertexId, Placing> = BTreeMap::new();
        for &v in &moved {
            if fixed.contains(&v) {
                continue;
            }
            let how = if self.carries_vertex(v)? {
                Placing::Carried
            } else if self.on_laid_rim(v) {
                Placing::Hit
            } else if let Some(g) = self.lone_face(v)? {
                Placing::Lone(g)
            } else if let Some(g) = self.pole_on_faces(v, &touched)? {
                Placing::Lone(g)
            } else {
                Placing::Hit
            };
            placing.insert(v, how);
        }
        let mut collapsed: BTreeSet<EdgeId> = BTreeSet::new();
        let mut dropped: BTreeSet<EdgeId> = BTreeSet::new();
        for &e in &touched {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            if matches!(edge.geometry().shape, EdgeShape::Collapsed) {
                let at = edge.geometry().ends[0];
                // A pole a step's end places (a mitre of meridian steps) stays a pole there.
                if !fixed.contains(&at) && matches!(placing.get(&at), Some(Placing::Hit) | None) {
                    // A pole whose faces all take planes is no pole of theirs: its edge goes
                    // and the vertex is met as any other (PF2813).
                    if self.pole_flattens(e)?
                        || self
                            .no_pole(e, body.vertex(at).ok_or_else(|| absent(at.into()))?.point())?
                    {
                        dropped.insert(e);
                        collapsed.insert(e);
                        continue;
                    }
                    let how = if let Some(g) = self.pole_leaves(at, e)? {
                        Placing::Leaves(g)
                    } else if let Some(off) = self.socket_corner(at, Some(e))? {
                        Placing::Off(off, e)
                    } else {
                        return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
                    };
                    placing.insert(at, how);
                    dropped.insert(e);
                }
                collapsed.insert(e);
            }
        }
        // The new curves: carried by the map, a seam's iso line, or a section.
        let mut curves: BTreeMap<EdgeId, NewCurve> = BTreeMap::new();
        for &e in &touched {
            if collapsed.contains(&e) || !self.carries_edge(e)? {
                continue;
            }
            let on = match self.carried_on(e)? {
                Some(c) => Some(c),
                None => self.carried(e)?,
            };
            if let Some(c) = on {
                curves.insert(e, c);
            }
        }
        for &e in &changed {
            if let Some(c) = self.given.get(&e)
                && !curves.contains_key(&e)
                && !seams.contains(&e)
                && !collapsed.contains(&e)
            {
                curves.insert(e, NewCurve::Given(c.clone()));
            }
        }
        for s in &steps {
            curves.insert(s.edge, NewCurve::Given(s.curve()?));
        }
        // perf: a look at the surfaces of each touched edge's faces, and a section where both are one
        // plane beside a common wall.
        let mut crevice_ends: Vec<(EdgeId, crevice_end::CreviceEnd)> = Vec::new();
        for &e in &touched {
            if !curves.contains_key(&e) && !collapsed.contains(&e) {
                match self.crevice_end(e)? {
                    Some(end) if end.together => crevice_ends.push((e, end)),
                    Some(end) => {
                        let [a, b] = end.faces;
                        let asked = self.new.contains_key(&a);
                        let faces = if asked { [a, b] } else { [b, a] };
                        return Err(ReplaceRefusal::GapEndsPart { faces }.into());
                    }
                    None => {}
                }
            }
        }
        let needs_box = !crevice_ends.is_empty()
            || changed
                .iter()
                .any(|e| !curves.contains_key(e) && !seams.contains(e) && !collapsed.contains(e))
            || placing
                .values()
                .any(|p| matches!(p, Placing::Hit | Placing::Off(..)));
        let corners = if needs_box {
            Some(self.work_box(&moved)?)
        } else {
            None
        };
        let boxed = |c: &Option<[Point3; 8]>| c.ok_or(LocalError::from(LocalDefect::NoBox));
        // An edge at a closed crevice's end is the wall's section with the plane of its two faces.
        for (e, end) in crevice_ends {
            let c = self.edge_section(e, end.faces[0], end.wall, &boxed(&corners)?)?;
            curves.insert(e, c);
        }
        // The traced sections, by pair of faces.
        let mut traced: BTreeMap<[FaceId; 2], NewCurve> = BTreeMap::new();
        for &e in &changed {
            if curves.contains_key(&e) || collapsed.contains(&e) {
                continue;
            }
            let [a, b] = self.fins(e)?;
            let pair = [a.min(b), a.max(b)];
            let c = if seams.contains(&e) {
                NewCurve::Seam(if self.surface_of(a)?.is_analytic() {
                    self.seam(a, e)?
                } else {
                    self.net_seam(a, e)?
                })
            } else if let Some(c) = traced.get(&pair) {
                // The same two surfaces over the same box: one section, so the pair's edges
                // lie on one curve and may be joined.
                c.clone()
            } else {
                match self.edge_section(e, a, b, &boxed(&corners)?)? {
                    NewCurve::Coincident => self.ruling(e, a, b, &boxed(&corners)?)?,
                    c => c,
                }
            };
            let section = match &c {
                NewCurve::Pieces(_, false) => c.picks(),
                NewCurve::Kept(k) if !k.only_points() => c.picks(),
                _ => None,
            };
            if section.is_some_and(kept::Picks::any_nurbs) {
                traced.entry(pair).or_insert_with(|| c.clone());
            }
            curves.insert(e, c);
        }
        // The vertices.
        let mut vertices: BTreeMap<VertexId, Point3> = BTreeMap::new();
        let mut kept: BTreeSet<VertexId> = BTreeSet::new();
        let mut splits: Vec<split::Split> = Vec::new();
        // each ring a split cut in two, and the run its edge keeps
        let mut rings: BTreeMap<EdgeId, seams_part::Run> = BTreeMap::new();
        let mut at_apex: Vec<FaceId> = Vec::new();
        for (&v, how) in &placing {
            let p = match how {
                Placing::Carried => {
                    let old = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                    self.carry.as_ref().map_or(old, |c| c.map.apply(old))
                }
                Placing::Lone(g) => self.lone_point(v, *g)?,
                Placing::Leaves(g) => self.leaving_point(v, *g, &curves)?,
                Placing::Off(off, pole) => {
                    let two = self.split_socket(v, off, &curves, &boxed(&corners)?)?;
                    let Some((p, two)) = two.and_then(|s| Some((s.first()?.a, s))) else {
                        return Err(ReplaceUnsupported::Collapsed { edge: *pole }.into());
                    };
                    splits.extend(two);
                    p
                }
                Placing::Hit if let Some(p) = self.kept_pinch(v)? => {
                    kept.insert(v);
                    p
                }
                Placing::Hit
                    if let Some(c) = &corners
                        && let Some((s, ring)) = self.seams_part(v, &curves, c)? =>
                {
                    let p = s.a;
                    splits.push(s);
                    rings.extend([ring]);
                    p
                }
                Placing::Hit if let Some(p) = self.seam_on_given(v, &curves)? => {
                    self.cut.insert(v);
                    p
                }
                Placing::Hit => match self.net_corner(v, &curves)?.map_or_else(
                    || self.vertex(v, &changed, &curves, &boxed(&corners)?),
                    |p| Ok((p, Vec::new())),
                ) {
                    Ok((p, apex)) => {
                        at_apex.extend(apex);
                        self.cut.insert(v);
                        // On every face within the tolerance and off an edge, it is no corner of
                        // them all: it came apart (#2996, [`split`]).
                        if let Some(c) = &corners
                            && let Some(s) = self.came_apart(v, p, &curves, c)?
                        {
                            let p = s.a;
                            splits.push(s);
                            vertices.insert(v, p);
                            continue;
                        }
                        // A given edge whose curve misses the faces' meet is linked to it
                        // there (row `PF2667`, [`split`]).
                        if let Some(c) = &corners {
                            let own = match self.given_split(v, p, &curves, c)? {
                                None if self.sampled.is_some() => {
                                    self.touch_split(v, p, &curves, c)?
                                }
                                own => own,
                            };
                            splits.extend(own);
                        }
                        p
                    }
                    // Faces whose new surfaces leave a gap at the vertex: four planes split it
                    // (row `LO15`), else it is capped where the pin caps it (row `PT16c`).
                    Err(LocalError::Refused(LocalRefusal::Replace(
                        ReplaceRefusal::GapDoesNotClose { faces, cause },
                    ))) => {
                        let mut own: Vec<split::Split> = self
                            .split(v, &curves, &boxed(&corners)?)?
                            .into_iter()
                            .collect();
                        if own.is_empty()
                            && let Some(at) = self.socket_corner(v, None)?
                        {
                            let two = self.split_socket(v, &at, &curves, &boxed(&corners)?)?;
                            own.extend(two.into_iter().flatten());
                        }
                        if let Some(p) = own.first().map(|s| s.a) {
                            splits.extend(own);
                            p
                        } else {
                            match self.cap(v, &curves, &boxed(&corners)?)? {
                                Some(cap::Closed::Face(p)) => p,
                                Some(cap::Closed::Edge(s)) => {
                                    let p = s.a;
                                    splits.push(*s);
                                    p
                                }
                                None => return Err(gap(faces, cause).into()),
                            }
                        }
                    }
                    Err(e) => return Err(e),
                },
            };
            vertices.insert(v, p);
        }
        for l in &loose {
            let now = |v: VertexId| {
                let was = || body.vertex(v).map(scx_brep::Vertex::point);
                vertices.get(&v).copied().or_else(was)
            };
            let places = l.places(now);
            vertices.extend(places.ok_or(LocalError::Defect(LocalDefect::Boundary))?);
        }
        // Edges whose new ends meet or cross (the pin's #1126, [`flip`]).
        vertices.extend(steps.iter().flat_map(step::Step::places));
        // A vertex a split or a step places is decided there: no edge it ends is squeezed
        // or flipped.
        let mut decided = fixed.clone();
        decided.extend(splits.iter().map(|s| s.v));
        let found = (&curves, corners.as_ref());
        let reshape = self.reshape(&touched, &changed, &mut vertices, &decided, found)?;
        let gone: BTreeSet<EdgeId> = reshape.gone().collect();
        // A far end not originally moved can now be part of a
        // squeeze or a flip. Recut just its incident edges.
        for e in &gone {
            for v in body.edge(*e).ok_or_else(|| absent((*e).into()))?.ends() {
                if moved.insert(v) {
                    touched.extend(
                        body.vertex(v)
                            .ok_or_else(|| absent(v.into()))?
                            .edges()
                            .map(scx_brep::Edge::id),
                    );
                }
            }
        }
        // A bounded section can stop short of a new end (#31092). This can happen
        // both on two fixed faces and on two faces moving together when a third
        // face stays put. In the latter case measure against the *image* of the
        // curve. Keep the original run whenever it still reaches both ends. The pin
        // extends both faces and mates the edge on the section of the extended surfaces
        // (`mate_edges`).
        let mut corners = corners;
        for &e in &touched {
            if collapsed.contains(&e) || gone.contains(&e) {
                continue;
            }
            let image = match curves.get(&e) {
                Some(NewCurve::Carried(c, _)) => Some(c),
                None if !changed.contains(&e) => None,
                _ => continue,
            };
            if !self.falls_short(e, image, &vertices)? {
                continue;
            }
            // A line of the continued nets is that line, with no section to meet (row PF8816).
            if let Some((c, _)) = self.line_on(e)? {
                curves.insert(e, NewCurve::Seam(c));
                continue;
            }
            let [a, b] = self.fins(e)?;
            if a == b {
                continue;
            }
            if corners.is_none() {
                corners = Some(self.work_box(&moved)?);
            }
            // perf: one section of the pair for all its short edges; the test above is one foot
            // per end of a NURBS edge that its curve was not carried with, the one
            // `Self::edge` reads again (kept in `Feet`).
            let pair = [a.min(b), a.max(b)];
            if let Some(c) = traced.get(&pair) {
                curves.insert(e, c.clone());
                continue;
            }
            // Two faces on one surface (an imprint across a plane) have no section to meet
            // on: the edge keeps its run, as before.
            match self.edge_section(e, a, b, &boxed(&corners)?)? {
                NewCurve::Coincident => {}
                c => {
                    traced.insert(pair, c.clone());
                    curves.insert(e, c);
                }
            }
        }
        // A seam whose end at a corner the corner has left is met once its end is found.
        let left = self.left_corners(&touched, &curves, &decided, &vertices)?;
        // So is an arc between a seam's end and a corner that has just reached it.
        let met = self.met_arcs(&touched, &curves, &decided, &vertices)?;
        // The edges.
        let mut edges: BTreeMap<EdgeId, (Curve, Extent1d)> = BTreeMap::new();
        let mut faces: BTreeSet<FaceId> = self.new.keys().copied().collect();
        for &e in &touched {
            faces.extend(self.around(e)?);
            if collapsed.contains(&e) || gone.contains(&e) || left.holds(e) || met.contains(&e) {
                continue;
            }
            let old = body
                .edge(e)
                .ok_or_else(|| absent(e.into()))?
                .geometry()
                .ends;
            let now = reshape.ends(e, old);
            // An edge that now ends at a split's new vertex is met there.
            let moved_end: Vec<&split::Split> =
                splits.iter().filter(|s| s.far.contains(&e)).collect();
            // A step's second face's edge at an end ends at the new vertex there.
            let lowered: Vec<(VertexId, Point3)> =
                steps.iter().flat_map(|s| s.lowered(e)).collect();
            let new = if let Some(kept) = self.stays_whole(e, &steps)
                && now == old
            {
                kept
            } else if let Some(ring) = rings.get(&e) {
                ring.clone()
            } else if moved_end.is_empty() && lowered.is_empty() && now == old {
                self.edge(e, curves.get(&e), &vertices)?
            } else {
                // An edge rewired to another vertex is met at that vertex's place.
                let mut at = vertices.clone();
                for s in moved_end {
                    at.insert(s.v, s.b);
                }
                at.extend(lowered);
                for (o, n) in old.iter().zip(now) {
                    if *o != n
                        && let Some(&p) = vertices.get(&n)
                    {
                        at.insert(*o, p);
                    }
                }
                self.edge(e, curves.get(&e), &at)?
            };
            self.on_own_branch(e, &new)?;
            edges.insert(e, new);
        }
        self.turned_with_the_rest(&edges)?;
        self.turned_edges_stand(&edges)?;
        self.runs_past_tangent(&edges, &steps)?;
        dropped.extend(gone);
        dropped.extend(self.balls.of.values().flat_map(|b| &b.own));
        if let Some(&face) = at_apex.first() {
            return Err(ReplaceRefusal::ConePastApex { face }.into());
        }
        // An arc whose new ends passed each other (PF1747, the pin's `Winds`): decided here,
        // from the ends' places, before anything is built. A seam's end on it goes on to the
        // edge the seam now ends at ([`seam_end`]); any other is refused.
        let mut runs = self.signed_runs(&edges)?;
        let moved = seam_end::Moved {
            runs: &runs,
            curves: &curves,
            decided: &decided,
            corners: corners.as_ref(),
        };
        let seam_ends = self.seam_ends(left, &met, &moved, &mut vertices, &mut edges)?;
        for gone in seam_ends.iter().filter_map(seam_end::SeamEnd::gone) {
            runs.circles.remove(&gone);
            runs.open.remove(&gone);
            runs.passed.retain(|e| *e != gone);
            dropped.insert(gone);
        }
        if let Some(refusal) = runs.refusal(body, self.res) {
            return Err(self.balls.passed(body, refusal).into());
        }
        Ok(Plan {
            vertices,
            kept,
            edges,
            faces,
            dropped,
            splits,
            reshape,
            seam_ends,
            opened_across: self.opened_across(&steps),
            off_trims: std::mem::take(&mut self.off_trims),
            steps,
        })
    }

    /// Continues the kept NURBS surface of `f` past its face's box by its local extension
    /// margin (row `PT80c`, [`reach`]), into [`Work::wide`]. A new surface is taken over the
    /// domain it is given, where its caller states that it holds (an offset's net is certified
    /// only there, research 80 `OF3n`): a proof over that domain says nothing past it. Two are
    /// continued. A plane written as a net of four points ([`chart`]) is held to the accuracy over
    /// the box it is grown to (row `PF8857`: a plate's side, a net, moved out where a bore opens
    /// it, runs on past its own net's end to the bore). Any other net the rigid map carries is the
    /// old one moved: where its neighbours now cut it past its ends
    /// ([`Work::runs_off_its_net`]), the old one is widened as if it had stood still and the
    /// others had moved, and the map takes it along (row PF9549). An extension refused, a face
    /// with no neighbour, or one that nothing moved beside (no margin,
    /// [`reach::LocalReach::margin`]) leaves the surface as it is: the sections are then cut
    /// over its own domain.
    ///
    /// **Ruled, as the pin (row PF2416).** The pin's local operation runs through its offset
    /// executive, which continues every face's surface by one construction
    /// (`get_create_extended_surface` -> `reach::extended_by_margin`:
    /// `extended_sides_keeping_parameters(ALL, Continuity::Ruled, margin)`, asked again by
    /// `margin^2 / shortest`), so a kept net runs on along its rows' end tangents
    /// ([`scx_surface::extend_ruled_by_margin`]), not by its end span's own polynomial. A net
    /// [`scx_surface::recognize`] proves a plane, cylinder, cone, sphere or torus over its
    /// box continues as itself (row PF1512, the rule of [`scx_surface::continuation_for`], the pin's
    /// `analytic_extended_sides`), round its axis no farther than it leaves open
    /// ([`scx_surface::extend_short_of_itself`]), decided before anything is extended. So does an arc
    /// turned about an axis past its centre, a barrel's wall, which is none of those (row `PF12664`,
    /// [`scx_surface::extend_turned_arc`], the pin's `arc_carried_on`): straight on is never the
    /// arc, and the moved end's rim was then found off the wall. A carried net
    /// is not read with geometry promotion disabled ([`Carry::promotes`]): it goes on Ruled,
    /// whatever it is near. A kept one is read either way. What the Ruled growth
    /// owes (the closure test, `Owed::SurfaceClosure`) is noted on the operation
    /// ([`Work::owed`]). How it is continued that cannot be decided (the recognition's budget
    /// or stop) is the error.
    fn widen(&mut self, f: FaceId) -> Result<(), LocalError> {
        if self.no_wide {
            return Ok(());
        }
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        // a carried net is the old one, and is continued there
        let rides = self.rides(f);
        if rides && !self.runs_off_its_net(f)? {
            return Ok(());
        }
        let given = self.new.get(&f).filter(|_| !rides).cloned();
        let s = given.as_ref().unwrap_or_else(|| face.surface());
        let Surface::Nurbs(net) = s else {
            return Ok(());
        };
        // the face's pcurves are on its old surface: a new one is read over all it has
        let over = if given.is_some() {
            Some(net.domain())
        } else {
            face.uv_box()
        };
        let Some(fb) = over else {
            return Ok(());
        };
        let accuracy = self.res.zone_accuracy();
        // a net given anew only where it is a flat chart: any other is taken as given
        let flat = if given.is_some() {
            let Some(flat) = chart::Chart::of(net) else {
                return Ok(());
            };
            Some(flat)
        } else {
            None
        };
        let Some(found) = self.local_reach(f)? else {
            return Ok(());
        };
        let Some(margin) = found.margin(self.tol) else {
            return Ok(());
        };
        // perf: PF8857: a moved plane beside the change has its reach read, and longer sections
        if let Some(flat) = flat {
            let (x, to) = scx_surface::extend_by_margin(s, fb, margin);
            if to != fb && flat.holds(to, accuracy.length().mm()) {
                self.wide.insert(f, x);
            }
            return Ok(());
        }
        // a net that closes without saying so (a post's wall) has no side to grow there: grown past
        // its own cut it closes no more, and the face's loop stands open (row PF8697)
        // perf: the closure test of each kept net beside the change
        let s = &Surface::Nurbs(Arc::clone(net).with_smooth_periods());
        let carried = self.carry.as_ref().filter(|_| rides);
        let exact = if carried.is_some_and(|c| !c.promotes) {
            None
        } else {
            match scx_surface::recognize(s, &fb, accuracy, self.budget, self.stop)? {
                Some(known) => Some(scx_surface::extend_short_of_itself(
                    s,
                    fb,
                    margin,
                    &known.surface,
                    accuracy,
                )),
                // perf: PF12664: a kept net that is none of those is read as an arc turned
                None => {
                    scx_surface::extend_turned_arc(s, fb, margin, accuracy, self.budget, self.stop)?
                }
            }
        };
        let grown = if let Some((x, to)) = exact {
            grown::Grown::of(s, fb, (x, to, Vec::new()))
        } else {
            grown::ruled(
                s,
                fb,
                margin,
                carried.is_some(),
                (&mut *self.budget, self.stop),
            )
        };
        if let Some(grown::Grown { surface, owed }) = grown {
            self.owed.extend(owed);
            let x = match carried {
                Some(c) => surface.transformed(&c.map)?.0,
                None => surface,
            };
            self.wide.insert(f, x);
        }
        Ok(())
    }

    /// The one face round `v` when every edge there is a seam or a pole of it and it is
    /// replaced: a sphere's or cone's pole, or the crossing of a torus's two seams.
    fn lone_face(&self, v: VertexId) -> Result<Option<FaceId>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut one: Option<FaceId> = None;
        for e in vx.edges().filter(|e| !self.lifts(e.id())) {
            for f in self.around(e.id())? {
                match one {
                    None => one = Some(f),
                    Some(g) if g == f => {}
                    Some(_) => return Ok(None),
                }
            }
        }
        Ok(one.filter(|g| self.new.contains_key(g)))
    }

    /// The face whose pole `v` is, when `v` ends a collapsed edge of a replaced sphere, cone or
    /// NURBS face `g` (a pole on the face's boundary, as where a half ball's flat runs through
    /// both poles), and the new surface's pole lies on every other face's surface round `v`
    /// (within the resolution's approximation): the vertex is then placed there, as a lone
    /// pole is (research 80 `OF11`). Where several faces have their pole at `v` (the halves of a
    /// dome), `g` is the first and the others' new poles are at its own. `None` otherwise, and
    /// the vertex is placed by a hit.
    fn pole_on_faces(
        &mut self,
        v: VertexId,
        touched: &BTreeSet<EdgeId>,
    ) -> Result<Option<FaceId>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let at = vx.point();
        let edges: Vec<EdgeId> = (vx.edges().map(scx_brep::Edge::id))
            .filter(|e| !self.lifts(*e))
            .collect();
        let mut poles: BTreeSet<FaceId> = BTreeSet::new();
        let mut round: BTreeSet<FaceId> = BTreeSet::new();
        for e in edges {
            let faces = self.around(e)?;
            if touched.contains(&e) && is_collapsed(self.body, e)? {
                poles.extend(&faces);
            }
            round.extend(faces);
        }
        for &f in &poles {
            let old = self.body.face(f).map(Face::surface);
            let has_pole = match (old, self.new.get(&f)) {
                (Some(Surface::Sphere(_)), Some(Surface::Sphere(_)))
                | (Some(Surface::Cone(_)), Some(Surface::Cone(_))) => true,
                (Some(old), Some(new)) => net_pole(old, new, at, self.tol).is_some(),
                _ => false,
            };
            if !has_pole {
                return Ok(None);
            }
        }
        let Some(&g) = poles.first() else {
            return Ok(None);
        };
        let p = self.lone_point(v, g)?;
        let within = self.res.approx().mm();
        for f in round {
            if f == g {
                continue;
            }
            let off = if poles.contains(&f) {
                self.lone_point(v, f)?.distance(p)
            } else {
                let s = self.surface_of(f)?.clone();
                self.foot(&s, p)?.1
            };
            if off > within {
                return Ok(None);
            }
        }
        Ok(Some(g))
    }

    /// Whether every face of collapsed edge `pole` takes a plane among the new surfaces: a
    /// net's pole on a kept face that continues as its plane ([`continued`], the pin's
    /// `continued_planes`, whose nets record no pole edge), or a replaced face given a plane.
    /// A plane has no pole, so the edge goes with the net (PF2813: a net's pole is a
    /// collapsed edge in scx, as a loop is closed in uv).
    pub(super) fn pole_flattens(&mut self, pole: EdgeId) -> Result<bool, LocalError> {
        let faces = self.around(pole)?;
        Ok(!faces.is_empty()
            && faces
                .iter()
                .all(|f| matches!(self.new.get(f), Some(Surface::Plane(_)))))
    }

    /// Whether collapsed edge `e` at `p` is a pole of none of its faces' surfaces (row PF3905):
    /// a trim edge shorter than the resolution that the body records as collapsed, not an iso
    /// line its surface collapses (26766's cabin block: the R40 round's two trims reach its
    /// net's corner 1.7e-6 apart along a side that does not collapse, joined by such an edge).
    /// It is no pole, so it goes, and its vertex is met as any other. A face whose surface may
    /// have a pole there (a NURBS net with a collapsed side, a pole within the tolerance, a
    /// procedural surface whose poles are not listed) keeps the pole's handling.
    fn no_pole(&self, e: EdgeId, p: Point3) -> Result<bool, LocalError> {
        let faces = self.around(e)?;
        if faces.is_empty() {
            return Ok(false);
        }
        for f in faces {
            let s = self.body.face(f).ok_or_else(|| absent(f.into()))?.surface();
            let pole_lines = s.pole_lines();
            let maybe_pole = match s {
                Surface::Nurbs(n) => Boundary::ALL
                    .into_iter()
                    .any(|side| n.boundary_collapsed(side, self.tol).unwrap_or(true)),
                Surface::Procedural(_) if pole_lines.iter().all(Option::is_none) => true,
                _ => pole_lines
                    .iter()
                    .flatten()
                    .any(|pl| pl.point.distance(p) <= self.tol),
            };
            if maybe_pole {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The cone face whose pole `v` is (the end of collapsed edge `pole`), when the new
    /// surfaces leave that pole off the body (research 80 `OF16`): `v`'s other two edges both
    /// run between the cone and one plane face, and the new apex lies past that plane, on its
    /// air side, by more than the intersection tolerance. The pole is then no point of the
    /// body: its edge goes, and `v` stays on the section of the two faces, where the old
    /// edges become one curve. A half cone cut through its axis, shelled or with its cut moved
    /// in, is such a body. `None` otherwise (an apex on the plane is the lone pole's case, one
    /// on the material side would make the pole a point inside the face).
    fn pole_leaves(&mut self, v: VertexId, pole: EdgeId) -> Result<Option<FaceId>, LocalError> {
        let body = self.body;
        let [g] = self.around(pole)?[..] else {
            return Ok(None);
        };
        let kinds = (body.face(g).map(Face::surface), self.surface(g));
        if !matches!(kinds, (Some(Surface::Cone(_)), Some(Surface::Cone(_)))) {
            return Ok(None);
        }
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut plane: Option<FaceId> = None;
        let mut count = 0_usize;
        for e in vx.edges() {
            if e.id() == pole {
                continue;
            }
            if matches!(e.geometry().shape, EdgeShape::Collapsed) {
                return Ok(None);
            }
            let h = match self.fins(e.id())? {
                [a, b] if a == g && b != g => b,
                [a, b] if b == g && a != g => a,
                _ => return Ok(None),
            };
            if plane.is_some_and(|p| p != h) {
                return Ok(None);
            }
            plane = Some(h);
            count += 1;
        }
        let (Some(h), 2) = (plane, count) else {
            return Ok(None);
        };
        let Some(wall) = self.wall(h)? else {
            return Ok(None);
        };
        let off = wall.off(self.lone_point(v, g)?);
        Ok((off > self.tol).then_some(g))
    }

    /// Where vertex `v`, the pole of cone face `g` that leaves the body, goes: the foot of the
    /// new apex on the section its other edges lie on (one curve through the place, so any
    /// point of it between their far ends would do; the foot is the one fixed by the faces).
    fn leaving_point(
        &mut self,
        v: VertexId,
        g: FaceId,
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Point3, LocalError> {
        let apex = self.lone_point(v, g)?;
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let edges: Vec<EdgeId> = vx
            .edges()
            .filter(|e| !matches!(e.geometry().shape, EdgeShape::Collapsed))
            .map(scx_brep::Edge::id)
            .collect();
        let Some(&e) = edges.first() else {
            return Err(LocalDefect::Boundary.into());
        };
        let Some(ps) = curves.get(&e).and_then(NewCurve::picks) else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let Some(c) = ps
            .try_pick(e, |ps| {
                nearest_piece(ps, apex, &mut self.feet, self.budget, self.stop)
            })?
            .map(|pc| pc.curve.clone())
        else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let at = self
            .feet
            .invert(&c, apex, None, self.budget, self.stop)?
            .foot()
            .at;
        Ok(c.point(at))
    }

    /// Where the lone vertex `v` of face `g` goes on its new surface: the sphere's pole on
    /// the old one's side (south at `v = 0`, north at `v = 1`), the cone's apex, or the ring
    /// torus's point where [`Self::seam_start`] puts its seams.
    fn lone_point(&mut self, v: VertexId, g: FaceId) -> Result<Point3, LocalError> {
        let old_p = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let old = self
            .body
            .face(g)
            .ok_or_else(|| absent(g.into()))?
            .surface()
            .clone();
        let new = self.surface_of(g)?.clone();
        let p = match (&old, &new) {
            (Surface::Sphere(_), Surface::Sphere(s)) => {
                let (uv, _) = self.foot(&old, old_p)?;
                let [south, north] = s.poles();
                if uv.y < 0.5 { south.point } else { north.point }
            }
            (Surface::Cone(_), Surface::Cone(c)) => c.pole().point,
            (Surface::Nurbs(_), Surface::Nurbs(_)) => match net_pole(&old, &new, old_p, self.tol) {
                Some(p) => p,
                None => self.along_net_seam(v, g, old_p)?,
            },
            (Surface::Torus(_), Surface::Torus(t)) if t.pole().is_none() => {
                new.point(self.seam_start(g, old_p)?)
            }
            // Where a seam's ruling turns onto a parallel (row `PF2721`, [`Self::seam`]): on
            // the new ruling, at the old point's height along the axis, which the new
            // parallel keeps. A vertex of another seam has no rule.
            (Surface::Cylinder(_), Surface::Cylinder(c)) if self.lone_turns(v, g)? => {
                let z = c.frame().z().as_vec();
                let on = new.point(Point2::new(self.seam_start(g, old_p)?.x, 0.0));
                on + z * (old_p - on).dot(z)
            }
            _ => return Err(ReplaceUnsupported::Seam { face: g }.into()),
        };
        let (_, d) = self.foot(&new, p)?;
        if d > self.tol {
            let cause = GapCause::OffSurface { vertex: v, face: g };
            return Err(gap(vec![g], cause).into());
        }
        Ok(p)
    }

    /// Where a lone vertex `v` partway along the seam of face `g` on a net goes, its every edge
    /// a piece of that seam (a seam a feature stood across, once the feature is gone): the foot
    /// of its old point on the new seam ([`Self::net_seam`]), the same line for each piece.
    fn along_net_seam(
        &mut self,
        v: VertexId,
        g: FaceId,
        old: Point3,
    ) -> Result<Point3, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut line: Option<Curve> = None;
        for e in vx.edges() {
            let c = self.net_seam(g, e.id())?;
            line.get_or_insert(c);
        }
        let c = line.ok_or(ReplaceUnsupported::Seam { face: g })?;
        let at = self
            .feet
            .invert(&c, old, None, self.budget, self.stop)?
            .foot()
            .at;
        Ok(c.point(at))
    }

    /// Turns the new surface of `g` to face the way the old one does ([`faces_alike`]).
    fn orient(&mut self, g: FaceId) -> Result<(), LocalError> {
        let face = self.body.face(g).ok_or_else(|| absent(g.into()))?;
        let Some(new) = self.new.get(&g).cloned() else {
            return Ok(());
        };
        match faces_alike(
            face.surface(),
            &new,
            side_points(face),
            || inner_place(face),
            self.body.resolution().zone(),
            self.budget,
            self.stop,
        )? {
            Some(true) => Ok(()),
            Some(false) => {
                let (r, _) = new.reversed(ParamAxis::U);
                self.new.insert(g, r);
                Ok(())
            }
            None => Err(ReplaceUnsupported::Orientation { face: g }.into()),
        }
    }

    /// Farthest of the moving vertices from any new surface. Plane and
    /// cylinder inversions are closed forms, with no search budget.
    fn group_far(&self, moved: &BTreeSet<VertexId>) -> Option<f64> {
        if self.new.len() < 2 || moved.len() < 2 {
            return None;
        }
        let points = moved
            .iter()
            .map(|&v| self.body.vertex(v).map(scx_brep::Vertex::point));
        match self.new.values().next()? {
            Surface::Plane(_) => {
                let b = points
                    .collect::<Option<scx_num::extent3d::Hull3d>>()?
                    .finish()?;
                axial_far(self.new.values(), b)
            }
            // Amortize an interval evaluation of four arcs over many feet.
            Surface::Cylinder(_)
                if moved.len() >= 64
                    && self.new.values().all(|s| matches!(s, Surface::Cylinder(_))) =>
            {
                cylinder_far(self.new.values(), &points.collect::<Option<Vec<_>>>()?)
            }
            _ => None,
        }
    }

    /// The work box's extension beyond the body diagonal uses all
    /// pairs unless the same maximum follows from the group's bounds.
    fn farthest(&mut self, moved: &BTreeSet<VertexId>) -> Result<f64, LocalError> {
        if let Some(far) = self.group_far(moved) {
            return Ok(far);
        }
        let mut far = 0.0_f64;
        let news: Vec<(FaceId, Surface)> = self.new.iter().map(|(f, s)| (*f, s.clone())).collect();
        for &v in moved {
            let p = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            for (_, s) in &news {
                let (_, d) = self.foot(s, p)?;
                far = far.max(d);
            }
        }
        Ok(far)
    }

    /// Eight corners of the work box: the body's box grown by its diagonal and twice the
    /// farthest a moving vertex stands from a new surface of its faces. Where the body has
    /// no box (a face whose loop crosses itself, its pcurves not written, is not enclosed),
    /// its edges' boxes stand for it: the growth by the diagonal covers the faces between.
    pub(crate) fn work_box(
        &mut self,
        moved: &BTreeSet<VertexId>,
    ) -> Result<[Point3; 8], LocalError> {
        let b = if let Some(b) = self.body.bounding_box() {
            b
        } else {
            let mut cover: Option<Extent3d> = None;
            for e in self.body.edges() {
                let b = e.bounding_box().ok_or(LocalDefect::NoBox)?;
                cover = Some(cover.map_or(b, |c| c.union(b)));
            }
            cover.ok_or(LocalDefect::NoBox)?
        };
        let (lo, hi) = (b.min(), b.max());
        let far = self.farthest(moved)?;
        let m = lo.distance(hi) + 2.0 * far + 1.0;
        let (lo, hi) = (
            Point3::new(lo.x - m, lo.y - m, lo.z - m),
            Point3::new(hi.x + m, hi.y + m, hi.z + m),
        );
        let mut out = [lo; 8];
        for (i, c) in out.iter_mut().enumerate() {
            *c = Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            );
        }
        Ok(out)
    }

    /// The part of `s`'s uv over the work box: a closed direction's whole turn, a bounded
    /// direction's range, and otherwise the corners' feet grown by the box's size, clipped
    /// to the domain (a cone's to its nappe).
    pub(crate) fn extent(
        &mut self,
        s: &Surface,
        corners: &[Point3; 8],
    ) -> Result<Extent2d, LocalError> {
        self.extent_over(s, corners, corners[0].distance(corners[7]))
    }

    /// [`Self::extent`] over the box `corners`, an open direction's feet grown by `m`.
    fn extent_over(
        &mut self,
        s: &Surface,
        corners: &[Point3; 8],
        m: f64,
    ) -> Result<Extent2d, LocalError> {
        let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        let d = s.domain();
        let ends =
            |p: ParamDomain| matches!(p, ParamDomain::Bounded(_) | ParamDomain::Periodic { .. });
        // Both directions ended: the range ignores the feet, so none is taken (a NURBS
        // surface's inversion is a search).
        let feet = if ends(d.u) && ends(d.v) {
            &[][..]
        } else {
            &corners[..]
        };
        for &c in feet {
            let (uv, _) = self.foot(s, c)?;
            lo = Point2::new(lo.x.min(uv.x), lo.y.min(uv.y));
            hi = Point2::new(hi.x.max(uv.x), hi.y.max(uv.y));
        }
        let u = range(d.u, lo.x, hi.x, m);
        let v = range(d.v, lo.y, hi.y, m);
        match (u, v) {
            (Some(u), Some(v)) => Ok(Extent2d::from_intervals(u, v)),
            _ => Err(LocalDefect::NoBox.into()),
        }
    }

    /// Where a straight divider of `s` between two faces of it is pinned, at each of its ends:
    /// the crossing with `s` nearest the old vertex of an edge that stays there (a fixed
    /// ball's seam, or its edge between two of its faces). `None` at an end no edge stays at.
    /// The vertex is placed on that edge ([`Self::vertex`]), so the divider runs through it.
    fn pins(
        &mut self,
        e: EdgeId,
        s: &Surface,
        corners: &[Point3; 8],
    ) -> Result<[Option<Point3>; 2], LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let mut pins = [None; 2];
        for (pin, at) in pins.iter_mut().zip([edge.start(), edge.end()]) {
            for other in at.edges().filter(|other| other.id() != e) {
                let EdgeShape::Curve { curve, .. } = other.shape() else {
                    continue;
                };
                let mut stays = true;
                for f in self.around(other.id())? {
                    stays &= !self.new.contains_key(&f) && self.surface_of(f)? != s;
                }
                if stays && let Some(p) = self.hit(curve, s, at.point(), corners)? {
                    *pin = Some(p);
                    break;
                }
            }
        }
        Ok(pins)
    }

    /// The ruling of the cone or cylinder `s` through `p`, run as `along`;
    /// [`NewCurve::Coincident`] at a cone's apex.
    fn ruling_at(&mut self, s: &Surface, p: Point3, along: Vec3) -> Result<NewCurve, LocalError> {
        let (uv, _) = self.foot(s, p)?;
        if s.normal(uv, SIDES).is_none() {
            return Ok(NewCurve::Coincident);
        }
        let Some(dir) = s.jet::<1>(uv, SIDES).get(0, 1) else {
            return Ok(NewCurve::Coincident);
        };
        let dir = if along.dot(dir) < 0. { -dir } else { dir };
        Ok(NewCurve::Given(Line::new(s.point(uv), dir)?.into()))
    }

    /// The new curve of `e` between two faces of one surface that still are after the
    /// replacement (a wall in pieces, as between two others that touch it): a straight edge's
    /// line through the feet of its ends, where the old middle's foot is on it too, and on a
    /// cone or cylinder the ruling through what stays at its ends ([`Self::pins`]). Any other
    /// is [`NewCurve::Coincident`], which closes no gap.
    fn ruling(
        &mut self,
        e: EdgeId,
        a: FaceId,
        b: FaceId,
        corners: &[Point3; 8],
    ) -> Result<NewCurve, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            interval,
        } = &edge.geometry().shape
        else {
            return Ok(NewCurve::Coincident);
        };
        let s = self.surface_of(a)?.clone();
        if s != *self.surface_of(b)? || matches!(s, Surface::Plane(_)) || !s.is_analytic() {
            return Ok(NewCurve::Coincident);
        }
        let old = [interval.min(), interval.max()].map(|t| curve.point(t));
        let middle = curve.point(interval.mid());
        let along = old[1] - old[0];
        if !matches!(s, Surface::Cone(_) | Surface::Cylinder(_)) {
            let line = self.chord(&s, [old[0], middle, old[1]], self.tol)?;
            return Ok(line.map_or(NewCurve::Coincident, NewCurve::Given));
        }
        // The lines of a cone or cylinder are its rulings: here the one through the edge that
        // stays at the divider's end. Pinned at both ends it runs from pin to pin, if all of
        // that line is within the zone of the surface, the distance its pcurves are held to.
        match self.pins(e, &s, corners)? {
            [Some(p), Some(q)] => {
                return self.between_pins(&s, p, q);
            }
            [Some(p), None] | [None, Some(p)] => return self.ruling_at(&s, p, along),
            [None, None] => {}
        }
        // No edge says which ruling: the one through the place where the line through the old
        // ends' feet meets the face that stays at an end, so the end keeps its side of a
        // corner close beside it as the surface turns. Where that line misses that face, the
        // one through the old end's foot; with no such face, through the old middle's. Between
        // two such ends that line itself, where it lies on the surface.
        let mut stay = [None; 2];
        for (stay, at) in stay.iter_mut().zip([edge.start(), edge.end()]) {
            for other in at.edges() {
                let round = self.around(other.id())?;
                *stay = stay.or_else(|| round.into_iter().find(|f| !self.new.contains_key(f)));
            }
        }
        if stay.iter().all(Option::is_some)
            && let Some(line) = self.chord(&s, [old[0], middle, old[1]], self.tol)?
        {
            return Ok(NewCurve::Given(line));
        }
        let mut through = middle;
        if let Some((f, end)) = stay.into_iter().zip(old).find_map(|(f, p)| Some((f?, p))) {
            let [from, to] = [self.foot(&s, old[0])?.0, self.foot(&s, old[1])?.0];
            let kept = self.surface_of(f)?.clone();
            through = match Line::through(s.point(from), s.point(to)) {
                Ok(line) => self.hit(&line.into(), &kept, end, corners)?.unwrap_or(end),
                Err(_) => end,
            };
        }
        self.ruling_at(&s, through, along)
    }

    /// The line from pin `p` to pin `q` of the cone or cylinder `s`, where no point of it between
    /// them, its run `[0, 1]`, is further than the zone from `s` ([`chord_leaves`]); else [`NewCurve::Coincident`].
    fn between_pins(&mut self, s: &Surface, p: Point3, q: Point3) -> Result<NewCurve, LocalError> {
        let [p, q] = [s.point(self.foot(s, p)?.0), s.point(self.foot(s, q)?.0)];
        let zone = self.res.zone().mm();
        Ok(match Line::through(p, q) {
            Ok(line) if chord_leaves(s, &line).is_some_and(|off| off <= zone) => {
                NewCurve::Given(line.into())
            }
            _ => NewCurve::Coincident,
        })
    }

    /// The line through the feet on `s` of the first and last of `at`, where the foot of the
    /// middle one is within `near` of it.
    fn chord(
        &mut self,
        s: &Surface,
        at: [Point3; 3],
        near: f64,
    ) -> Result<Option<Curve>, LocalError> {
        let mut feet = [Point3::ORIGIN; 3];
        for (foot, p) in feet.iter_mut().zip(at) {
            *foot = s.point(self.foot(s, p)?.0);
        }
        let [from, mid, to] = feet;
        let Ok(line) = Line::through(from, to) else {
            return Ok(None);
        };
        let line = Curve::from(line);
        let off = self
            .feet
            .invert(&line, mid, None, self.budget, self.stop)?
            .foot()
            .distance;
        Ok((off <= near).then_some(line))
    }

    /// Where the new surfaces of `a` and `b` meet over the work box.
    pub(crate) fn section(
        &mut self,
        e: EdgeId,
        a: FaceId,
        b: FaceId,
        corners: &[Point3; 8],
    ) -> Result<NewCurve, LocalError> {
        let (sa, sb) = (self.surface_of(a)?.clone(), self.surface_of(b)?.clone());
        self.section_of(e, &sa, &sb, corners)
    }

    /// [`Self::section`] for the replacement's own edges, whose pieces it picks itself: a
    /// branch not certified to the bar is kept ([`NewCurve::Kept`]), and refused only where
    /// an edge or a vertex picks it (row PF2487). The other branches of the pair cross
    /// the work box away from the edge (a lens of the extended offsets beyond a tangent end).
    fn edge_section(
        &mut self,
        e: EdgeId,
        a: FaceId,
        b: FaceId,
        corners: &[Point3; 8],
    ) -> Result<NewCurve, LocalError> {
        let (sa, sb) = (self.surface_of(a)?.clone(), self.surface_of(b)?.clone());
        // Two moved faces only: a kept face's surface is not offset, and a moved face running
        // on tangent past its edge meets it beyond the margin (a capsule's cavity wall meets
        // its open dome 3 mm past the edge, its margin 1 mm: a tangent edge adds no reach).
        let (ea, eb) = if self.new.contains_key(&a) && self.new.contains_key(&b) {
            (
                self.face_extent(a, &sa, corners)?,
                self.face_extent(b, &sb, corners)?,
            )
        } else {
            (self.extent(&sa, corners)?, self.extent(&sb, corners)?)
        };
        let section = self.section_over(e, (&sa, &ea), (&sb, &eb), Loose::Keep, Some([a, b]))?;
        if let NewCurve::Pieces(pieces, false) = &section
            && let Some(rulings) = self.turned_touch(e, (a, b), pieces)
        {
            return Ok(NewCurve::Pieces(rulings, false));
        }
        Ok(section)
    }

    /// The nodes of the section of `faces`' new surfaces at the ends of their common edges (row
    /// `PF9740`). Where the two walls run on into each other at a smooth vertex though they meet at
    /// an angle along the edge, as where the edge turns from an outside corner to an inside one,
    /// their offsets touch at the vertex's image ([`Work::images`]) and their curves cross there:
    /// no trace finds its way through that is not told (the pin tells its own the same points,
    /// `contacts_at_ends`, solidcore#3776). That the surfaces touch at the image, crossing, is the
    /// intersector's to prove ([`general::RimCrossing::Touch`]); one it does not prove changes
    /// nothing, as where the two are tangent all along the edge, nor does one it has no need of.
    // perf: a pair's common edges looked for once a plan, over the face of fewer uses.
    fn smooth_ends(&mut self, [a, b]: [FaceId; 2]) -> Result<Vec<general::RimCrossing>, SsiError> {
        if self.images.is_empty() {
            return Ok(Vec::new());
        }
        let key = [a.min(b), a.max(b)];
        if !self.touching.contains_key(&key) {
            let few = key.into_iter().filter_map(|f| self.body.face(f));
            let few = few.min_by_key(|f| f.uses().count());
            let mut ends = BTreeSet::new();
            for u in few.into_iter().flat_map(Face::uses) {
                self.budget.charge(1)?;
                self.stop.check()?;
                let other = if u.face().id() == a { b } else { a };
                if u.edge().fins().any(|f| f.face == other) {
                    ends.extend([u.start().id(), u.end().id()]);
                }
            }
            let at = (ends.iter())
                .filter_map(|v| self.images.get(v).copied())
                .collect();
            self.touching.insert(key, at);
        }
        Ok((self.touching.get(&key).into_iter().flatten())
            .map(|&at| general::RimCrossing::Touch { at })
            .collect())
    }

    /// The part of `s`, face `f`'s new surface, that [`Self::edge_section`] seeks a section
    /// of two moved faces over: where the caller gives `f` a margin ([`Work::reaches`]), the feet of the face's
    /// box grown by it, as the pin meets two faces over their surfaces each extended by its
    /// margin past the face (`mate_edges` on `get_create_extended_surface`: a record's
    /// analytic surface is made over its face's box, `surface_from_parameters`, and continued
    /// Ruled by `record_extension_reach`'s margin, row `PF4379`); else, and where the face has
    /// no box or the feet no range, the work box's ([`Self::extent`]).
    fn face_extent(
        &mut self,
        f: FaceId,
        s: &Surface,
        corners: &[Point3; 8],
    ) -> Result<Extent2d, LocalError> {
        let grown = self.reaches.get(&f).and_then(|&m| {
            let b = self.body.face(f)?.bounding_box()?;
            let (lo, hi) = (b.min(), b.max());
            let (lo, hi) = (
                Point3::new(lo.x - m, lo.y - m, lo.z - m),
                Point3::new(hi.x + m, hi.y + m, hi.z + m),
            );
            Some(core::array::from_fn::<_, 8, _>(|i| {
                Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                )
            }))
        });
        match grown.map(|g| self.extent_over(s, &g, 0.0)) {
            Some(Ok(e)) => Ok(e),
            None | Some(Err(LocalError::Defect(LocalDefect::NoBox))) => self.extent(s, corners),
            Some(Err(e)) => Err(e),
        }
    }

    /// Where `sa` and `sb` meet over the work box: [`Self::section`] of two surfaces.
    pub(crate) fn section_of(
        &mut self,
        e: EdgeId,
        sa: &Surface,
        sb: &Surface,
        corners: &[Point3; 8],
    ) -> Result<NewCurve, LocalError> {
        self.section_with(e, sa, sb, corners, Loose::Refuse)
    }

    /// [`Self::section_of`], a loose traced branch taken as `loose` says.
    fn section_with(
        &mut self,
        e: EdgeId,
        sa: &Surface,
        sb: &Surface,
        corners: &[Point3; 8],
        loose: Loose,
    ) -> Result<NewCurve, LocalError> {
        let (ea, eb) = (self.extent(sa, corners)?, self.extent(sb, corners)?);
        self.section_over(e, (sa, &ea), (sb, &eb), loose, None)
    }

    /// [`Self::section_with`] over the extents `ea` and `eb`; `of` names the two faces where the
    /// surfaces are theirs, met along their own edges ([`Self::smooth_ends`]).
    fn section_over(
        &mut self,
        e: EdgeId,
        (sa, ea): (&Surface, &Extent2d),
        (sb, eb): (&Surface, &Extent2d),
        loose: Loose,
        of: Option<[FaceId; 2]>,
    ) -> Result<NewCurve, LocalError> {
        let (sa, sb, ea, eb) = (sa.clone(), sb.clone(), *ea, *eb);
        self.calls += 1;
        if !sa.is_analytic() || !sb.is_analytic() {
            if let Some(found) = self.defined_section((&sa, &ea), (&sb, &eb)) {
                return Ok(found);
            }
            return self.traced(e, (&sa, &ea), (&sb, &eb), loose, of);
        }
        // An analytic pair with no closed form here (a spiric section, say) is traced too
        // (research 80 OF3n), held to the same bar.
        // Two faces that touch along their edge are cut again along it, wherever the new
        // surfaces touch within the tolerance: the extents here are the work box's, or the
        // faces' grown boxes where both move, and say nothing of where a face ends, so the touch line is asked for wherever it runs, not
        // the crossing a hair beside it, which the edge's ends do not lie on (row PF9432).
        // perf: the old surfaces' section once more for each such edge of a curved face.
        let flat = matches!((&sa, &sb), (Surface::Plane(_), Surface::Plane(_)));
        let was_touch =
            matches!(loose, Loose::Keep) && !flat && self.one_touch(e, [(&sa, &ea), (&sb, &eb)]);
        let beyond = if was_touch {
            analytic::Beyond::untold()
        } else {
            analytic::Beyond::default()
        };
        let met = analytic::intersect_lens(
            &sa,
            &ea,
            &sb,
            &eb,
            [Accuracy::ZERO; 2],
            self.res,
            analytic::Rims::default(),
            analytic::ThinLens::Touch,
            analytic::Places::AsStored,
            beyond,
        );
        let touch = match &met {
            Closed::Solved(Intersection::Pieces { curves, .. })
                if matches!(loose, Loose::Keep)
                    && curves.iter().any(|c| c.near != Length::ZERO) =>
            {
                (was_touch || (flat && self.one_touch(e, [(&sa, &ea), (&sb, &eb)])))
                    && self.lines_hold(curves, [&sa, &sb])?
            }
            _ => false,
        };
        match met {
            // Partly one surface (an extrusion partly in a plane) is coincident here too.
            Closed::Solved(Intersection::Coincident(_) | Intersection::Mixed { .. }) => {
                Ok(NewCurve::Coincident)
            }
            // A touch read midway across walls that part or overlap (two rounds of one outline,
            // tangent to the rounding of their centres, row PF8722) stands off both by up to
            // its `near`: its edge records that, read of the line as stored ([`Sampled::touches`]). No trace is asked for it: one
            // finds the overlap's two lines a hair apart, or none. So only where the walls
            // already touch at the edge ([`Self::one_touch`]): walls that cross there and are
            // moved until they nearly part keep their two lines. Any other near curve, and one
            // farther off than a trace may be, is traced: a crossing's edges here record only
            // what is traced.
            Closed::Solved(Intersection::Pieces { curves, points })
                if touch || self.crossings_hold(&curves, [&sa, &sb])? =>
            {
                let only_points = curves.is_empty() && !points.is_empty();
                Ok(NewCurve::Pieces(curves, only_points))
            }
            Closed::Solved(Intersection::Empty) => Ok(NewCurve::Pieces(Vec::new(), false)),
            _ => self.traced(e, (&sa, &ea), (&sb, &eb), loose, of),
        }
    }

    /// Whether `curves` can be the section as they stand: each on both walls, or a circle that two
    /// walls of revolution on nearly one axis cross near and not in, its edge recording how far it
    /// stands off `walls` ([`Sampled::touches`]). One farther off than a fitted curve may stand is
    /// not: the crossing rises and falls round the axis, and is traced.
    // perf: one certified curve-surface gap per wall of each such circle, and again of the run its
    // edge keeps.
    fn crossings_hold(
        &mut self,
        curves: &[IntersectionCurve],
        walls: [&Surface; 2],
    ) -> Result<bool, LocalError> {
        for c in curves.iter().filter(|c| c.near != Length::ZERO) {
            let circle = c.contact == analytic::Contact::Transversal
                && matches!(c.curve, Curve::Circle(_))
                && c.on_surfaces == Some(c.near);
            if !circle
                || self.sampled.is_none()
                || c.near > self.res.approx()
                || line_off((&c.curve, c.span), &walls, self.res, self.budget, self.stop)?.is_none()
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether a closed form's curve is a touch read no farther off its walls than a fitted
    /// curve may stand.
    fn is_near_touch(&self, c: &IntersectionCurve) -> bool {
        c.contact == analytic::Contact::Tangent && c.near <= self.res.approx()
    }

    /// Whether every one of `curves` that is near only is a touch's line whose edge can record
    /// how far it stands off `walls`, proved over its whole span ([`line_off`]).
    // perf: one certified curve-surface gap per wall of each such line, and again of the run
    // its edge keeps.
    fn lines_hold(
        &mut self,
        curves: &[IntersectionCurve],
        walls: [&Surface; 2],
    ) -> Result<bool, LocalError> {
        if self.sampled.is_none() {
            return Ok(false);
        }
        for c in curves.iter().filter(|c| c.near != Length::ZERO) {
            let line = (&c.curve, c.span);
            if !self.is_near_touch(c)
                || line_off(line, &walls, self.res, self.budget, self.stop)?.is_none()
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether `now`, over their extents, are the new surfaces of the two faces of `e`, and
    /// those faces meet in the body in `e` alone, where their own surfaces touch.
    fn one_touch(&self, e: EdgeId, now: [(&Surface, &Extent2d); 2]) -> bool {
        let sides =
            |e: scx_brep::Edge<'_>| -> BTreeSet<FaceId> { e.fins().map(|n| n.face).collect() };
        let Some(both) = self.body.edge(e).map(sides) else {
            return false;
        };
        let mut faces = both.iter().copied();
        let (Some(f), Some(g), None) = (faces.next(), faces.next(), faces.next()) else {
            return false;
        };
        let is = |f: FaceId, s: &Surface| self.surface(f) == Some(s);
        let [a, b] = now;
        let (f, g) = if is(f, a.0) && is(g, b.0) {
            (f, g)
        } else if is(g, a.0) && is(f, b.0) {
            (g, f)
        } else {
            return false;
        };
        let (Some(old), Some(other)) = (self.body.face(f), self.body.face(g)) else {
            return false;
        };
        if old
            .uses()
            .any(|u| u.edge().id() != e && sides(u.edge()) == both)
        {
            return false;
        }
        let was = analytic::intersect(
            old.surface(),
            a.1,
            other.surface(),
            b.1,
            [Accuracy::ZERO; 2],
            self.res,
        );
        matches!(was, Closed::Solved(Intersection::Pieces { curves, .. })
            if !curves.is_empty() && curves.iter().all(|c| self.is_near_touch(c)))
    }

    /// Where a new net that follows a definition of [`Self::definitions`] meets a cylinder on
    /// the definition's screw axis, along the net's rows: the pin's `thread_cylinder_section`
    /// (row `PF4280`), which cuts an offset thread flank's net with a cylinder on its axis by
    /// the net's own rows (`offset_screw_cylinder_section`); here
    /// [`analytic::screw_cylinder_under`], whose sampled arm finds the profile's crossings of
    /// the radius under [`Proofs::Sample`] (`DecisionSite::ScrewCylinderSampled`): its curves
    /// are recorded as the decided branches of a trace are ([`Sampled::curves`], the bound the
    /// form checked them to, the trace's bar), and a pair it parts as a decided trace with no
    /// branch is ([`Sampled::unbuilt`]). The definition's parameters are its net's, so the
    /// rows' pcurves it gives are on the net, within the definition's bound of it. Chosen up
    /// front from the pair's kinds and the net's identity: `None` for any other pair, or where
    /// the form has no answer, and the net is traced as any other ([`Self::traced`]), as the
    /// pin's general intersection runs where its section gives `None`.
    fn defined_section(
        &mut self,
        (sa, ea): (&Surface, &Extent2d),
        (sb, eb): (&Surface, &Extent2d),
    ) -> Option<NewCurve> {
        let definition = |s: &Surface| match s {
            Surface::Nurbs(n) => self
                .definitions
                .iter()
                .find(|p| Arc::ptr_eq(p.shared_net(), n))
                .cloned(),
            _ => None,
        };
        let (wall, we, (c, ce), wall_first) = match (sa, sb) {
            (Surface::Nurbs(_), Surface::Cylinder(_)) => (definition(sa)?, ea, (sb, eb), true),
            (Surface::Cylinder(_), Surface::Nurbs(_)) => (definition(sb)?, eb, (sa, ea), false),
            _ => return None,
        };
        let proofs = self.sampled.as_ref().map_or(Proofs::Prove, |s| s.proofs);
        // The trace's bar ([`Self::trace_with`]).
        let within = self.res.approx();
        let mut mark = None;
        let found =
            analytic::screw_cylinder_under(proofs, (&wall, we), (c, ce), within, wall_first)
                .settle_with(|m| mark = Some(m));
        let curves = match found? {
            Intersection::Pieces { curves, points } if points.is_empty() => curves,
            Intersection::Empty => Vec::new(),
            _ => return None,
        };
        if let (Some(m), Some(sampled)) = (mark, self.sampled.as_mut()) {
            if curves.is_empty() {
                sampled.unbuilt.push(m);
            }
            let acc = Accuracy::new(within)?;
            for c in &curves {
                if let Curve::Nurbs(n) = &c.curve {
                    sampled.curves.push((
                        Arc::clone(n),
                        Taken {
                            acc,
                            basis: m.site().basis(),
                        },
                    ));
                }
            }
        }
        Some(NewCurve::Pieces(curves, false))
    }

    /// Where a pair with a NURBS side, or an analytic pair with no closed form, meets, by the
    /// general method (research 73 SM6, SM7):
    /// its branches as pieces, each certified within half the zone, as the boolean's are.
    fn traced(
        &mut self,
        e: EdgeId,
        a: (&Surface, &Extent2d),
        b: (&Surface, &Extent2d),
        loose: Loose,
        of: Option<[FaceId; 2]>,
    ) -> Result<NewCurve, LocalError> {
        let nodes = of.map_or(Ok(Vec::new()), |faces| self.smooth_ends(faces));
        match nodes.and_then(|nodes| self.trace_with(a, b, loose, &nodes)) {
            Ok((Trace::Coincident, _)) => Ok(NewCurve::Coincident),
            Ok((Trace::Pieces { pieces, touches }, kept)) => {
                let only_points = pieces.is_empty() && !touches.is_empty();
                let (sure, held): (Vec<_>, Vec<_>) = pieces
                    .into_iter()
                    .map(|pc| {
                        let at = match &pc.curve {
                            Curve::Nurbs(n) => kept
                                .iter()
                                .find(|(c, _)| Arc::ptr_eq(c, n))
                                .map(|&(_, at)| at),
                            _ => None,
                        };
                        (pc, at)
                    })
                    .partition(|(_, at)| at.is_none());
                let sure: Vec<_> = sure.into_iter().map(|(pc, _)| pc).collect();
                let held: Vec<_> = held
                    .into_iter()
                    .filter_map(|(pc, at)| Some((pc, at?)))
                    .collect();
                Ok(if held.is_empty() {
                    NewCurve::Pieces(sure, only_points)
                } else {
                    NewCurve::Kept(kept::Kept::new(sure, held, only_points))
                })
            }
            Err(cause) => Err(section_error(e, cause)),
        }
    }

    /// Notes on `draft`, the result, what the traces so far owe ([`Work::traced`], row PF8202). Which
    /// branches there are is no one edge's: it is kept at body level, where it takes no edge's place
    /// for a record and changes no later route on one.
    pub(crate) fn note_traces(&mut self, draft: &mut scx_brep::Draft) {
        for owed in std::mem::take(&mut self.traced) {
            draft.note(Basis::Sampled { owed });
        }
    }

    /// The general method's section of `sa` and `sb` over their extents, asked for
    /// [`TRACE_ASK`] of the approximation tolerance, every branch held to the whole of it (the
    /// boolean's bar): a looser branch is [`SsiError::Uncertified`], unless this work takes
    /// [`Sampled`] branches and no surface is continued: then it is refit and taken where the
    /// pin's sampled span test passes ([`general::refit`]), and recorded in [`Work::sampled`].
    pub(crate) fn trace(
        &mut self,
        a: (&Surface, &Extent2d),
        b: (&Surface, &Extent2d),
    ) -> Result<Trace, SsiError> {
        Ok(self.trace_with(a, b, Loose::Refuse, &[])?.0)
    }

    /// [`Self::trace`], a loose branch the sampled span test does not take refused
    /// ([`Loose::Refuse`]) or kept ([`Loose::Keep`]): returned beside the trace with the point
    /// it names.
    fn trace_with(
        &mut self,
        (sa, ea): (&Surface, &Extent2d),
        (sb, eb): (&Surface, &Extent2d),
        keep: Loose,
        nodes: &[general::RimCrossing],
    ) -> Result<(Trace, Vec<Held>), SsiError> {
        let within = self.res.approx();
        // The decision site MarchCert's fork (rows PF3302, PF3762): under `Proofs::Sample` the
        // march takes its spans by the pin's span test (`SurfaceIntersector::trace_curve`
        // proves no span), and every branch is recorded `Basis::Decided` owing
        // `Owed::MarchCert` on the edges built on it; under Prove and Defer the same answer as
        // `general::intersect`, bit for bit (no gaps, no rim crossings but the `nodes` stated, not
        // sampled). Only the
        // replacement's own sections, which record what they take (`Work::sampled`).
        let proofs = self.sampled.as_ref().map_or(Proofs::Prove, |s| s.proofs);
        // A blend's points are its placed net's exactly, on the same parameters
        // ([`Procedural::exact_net`]): the general method, which reads no procedural surface,
        // traces the net (a band's blend side grown to its cap, row PF2414).
        let (na, nb) = (net_of_blend(sa), net_of_blend(sb));
        let (sa, sb) = (na.as_ref().unwrap_or(sa), nb.as_ref().unwrap_or(sb));
        let mut mark = None;
        let (t, _) = general::intersect_crossing_under(
            sa,
            ea,
            sb,
            eb,
            [Accuracy::ZERO; 2],
            [Length::ZERO; 2],
            nodes,
            self.res,
            within * TRACE_ASK,
            false,
            proofs,
            general::SideReach::Half,
            self.budget,
            self.stop,
        )
        .map_err(|r| r.error)?
        .settle_with(|m| mark = Some(m));
        // What the tracing owes, a node's arm that was read among it (row PF8202).
        self.traced.extend(t.debts());
        let decided = mark.map(|m| m.site().basis());
        if let (Some(m), Some(sampled)) = (mark, self.sampled.as_mut())
            && t.branches.is_empty()
        {
            sampled.unbuilt.push(m);
        }
        if t.branches.is_empty() && !t.coincident.is_empty() {
            return Ok((Trace::Coincident, Vec::new()));
        }
        let mut pieces = Vec::with_capacity(t.branches.len());
        let mut kept = Vec::new();
        for b in t.branches {
            let contact = b.contact();
            let c = &b.certificate;
            if let Some(away) = c.away {
                let bound = c.curve.to_surfaces().mm();
                self.node_runs
                    .extend(away.balls.iter().flatten().map(|&(at, r)| NodeRun {
                        at,
                        radius: r.mm(),
                        bound,
                    }));
            }
            // Beside a crossing node the surfaces nearly touch, and the bound of the curve is
            // its distance to the node, far more than it is off either surface. What an edge
            // needs is proved by each side's residual.
            let noded = matches!(b.ends, Ends::Open { start, end } if [start, end].iter().any(
                |e| matches!(e, End::Node(n) if t.nodes.get(*n).is_some_and(|n| n.kind == NodeKind::Crossing)),
            ));
            let loose = (c.curve.to_surfaces() > within && !noded)
                || c.on_surface
                    .iter()
                    .any(|o| matches!(o, OnSurface::Within(w) if *w > within));
            let span = b.curve.domain();
            if loose {
                // The replacement's own section, with no surface continued: the pin takes
                // the branch by its sampled span test, as the Boolean does (`BO40`). A branch
                // where the surfaces touch (`Owed::TangentContact`, PT13f) stays refused here:
                // no replacement case meets one.
                if let Some(sampled) = self
                    .sampled
                    .as_mut()
                    .filter(|s| s.refit && self.wide.is_empty())
                    && let Some((fit, _, general::Taken { dev, .. })) = general::refit(
                        &b.curve,
                        &b.pcurves,
                        b.contact(),
                        [sa, sb],
                        within.mm(),
                        self.budget,
                        self.stop,
                    )?
                    .filter(|(_, _, t)| t.owed == Owed::TracedSpan)
                    // A deviation that is no accuracy (NaN, infinite) is a branch the
                    // samples did not pass: refused below, never recorded exact (PF1570).
                    && let Some(dev) = Accuracy::new(Length::from_mm(dev))
                {
                    let fit = Arc::new(fit);
                    sampled.curves.push((Arc::clone(&fit), Taken::refit(dev)));
                    let span = fit.domain();
                    let piece = IntersectionCurve::new(Curve::Nurbs(fit), span, contact);
                    pieces.push((piece, b.ends));
                    continue;
                }
                let at = b
                    .curve
                    .point(span.min(), Approach::Above)
                    .map_or(Point3::ORIGIN, |[x, y, z]| Point3::new(x, y, z));
                if keep == Loose::Refuse {
                    return Err(SsiError::Uncertified { at });
                }
                let curve = b.curve;
                kept.push((Arc::clone(&curve), at));
                let piece = IntersectionCurve::new(Curve::Nurbs(curve), span, contact);
                pieces.push((piece, b.ends));
                continue;
            }
            // A certified crossing's certificate, or a side's the two cross along, kept for a
            // saddle end (`Sampled::proved`).
            if decided.is_none()
                && (matches!(c.curve, general::CurveBound::ToIntersection(_))
                    || c.stretch.is_some())
                && let Some(sampled) = self.sampled.as_mut()
            {
                let cert = c.curve.cert(Reads::NONE);
                if let Some(acc) = Accuracy::new(cert.bound) {
                    sampled.proved.push((
                        Arc::clone(&b.curve),
                        Taken {
                            acc,
                            basis: Basis::Certified(cert),
                        },
                    ));
                }
            }
            // A decided branch: the edge built on it records the bound its samples read, the
            // larger of its distance from the intersection and from each surface.
            if let (Some(basis), Some(sampled)) = (decided, self.sampled.as_mut()) {
                let read = c
                    .on_surface
                    .iter()
                    .fold(c.curve.to_surfaces(), |m, o| match o {
                        OnSurface::Within(w) if *w > m => *w,
                        _ => m,
                    });
                if let Some(acc) = Accuracy::new(read) {
                    sampled
                        .curves
                        .push((Arc::clone(&b.curve), Taken { acc, basis }));
                }
            }
            let mut piece = IntersectionCurve::new(Curve::Nurbs(b.curve), span, contact);
            // The traced pcurves on the surfaces traced, each with its residual: a caller
            // writing an edge on this curve on those surfaces may take them as they are.
            for ((g, pc), on) in piece.pcurves.iter_mut().zip(b.pcurves).zip(&c.on_surface) {
                if let (Curve2::Nurbs(n), OnSurface::Within(w)) = (pc, on) {
                    *g = Some(GivenPcurve {
                        curve: Arc::unwrap_or_clone(n),
                        gap: *w,
                    });
                }
            }
            pieces.push((piece, b.ends));
        }
        let (pieces, joined) = nodes::through(pieces, &t.nodes, &mut kept);
        self.noded.extend(joined);
        let touches = t.touches.iter().map(|x| x.point).collect();
        Ok((Trace::Pieces { pieces, touches }, kept))
    }

    /// The parameters of face `f`'s new surface that its seams through the old point `p` take:
    /// the periods' starts, or `p`'s own on the old surface where `p` is not at a start of it
    /// and the frame stays or a pair of cones turns together. A blend's torus keeps the
    /// frame it was made in, and its seam stands where its rail's does: moved to the start, it
    /// would leave the seam of the face beyond the rim behind.
    fn seam_start(&mut self, f: FaceId, p: Point3) -> Result<Point2, LocalError> {
        let start = |d: ParamDomain| match d {
            ParamDomain::Periodic { base, .. } => base,
            _ => 0.0,
        };
        let new = self.surface_of(f)?.clone();
        let d = new.domain();
        let at = Point2::new(start(d.u), start(d.v));
        let old = self
            .body
            .face(f)
            .ok_or_else(|| absent(f.into()))?
            .surface()
            .clone();
        let same = std::mem::discriminant(&old) == std::mem::discriminant(&new)
            && match (seam_frame(&old, f), seam_frame(&new, f)) {
                (Ok(a), Ok(b)) => a.x() == b.x() && a.z() == b.z(),
                _ => false,
            };
        // Two cone bands that turn together keep the vertex their seams share ([`cone_pair`]).
        let pair = !same
            && matches!(new, Surface::Cone(_))
            && self.cone_pairs.turned(
                self.body,
                &self.new,
                f,
                self.tol,
                (&mut *self.budget, self.stop),
            )?;
        if !same && !pair {
            return Ok(at);
        }
        let (uv, _) = self.foot(&old, p)?;
        let off = |q: Point2| (old.point(q) - p).length() > self.tol;
        Ok(Point2::new(
            if off(Point2::new(at.x, uv.y)) {
                uv.x
            } else {
                at.x
            },
            if d.v.period().is_some() && off(Point2::new(uv.x, at.y)) {
                uv.y
            } else {
                at.y
            },
        ))
    }

    /// The new iso line of seam `e` of face `f`, where [`Self::seam_start`] puts it: a
    /// cylinder's or cone's ruling, a sphere's meridian, and a torus's meridian or parallel,
    /// as the old seam ran along `v` or `u`.
    fn seam(&mut self, f: FaceId, e: EdgeId) -> Result<Curve, LocalError> {
        let s = self.surface_of(f)?.clone();
        let d = s.domain();
        if d.u.period().is_none() {
            return Err(ReplaceRefusal::SeamOpens { face: f }.into());
        }
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let mid = curve.point(interval.mid());
        let Point2 { x: u0, y: v0 } = self.seam_start(f, mid)?;
        let circle = |origin: Point3, z: Vec3, x: Vec3, r: f64| -> Result<Curve, LocalError> {
            let frame = Frame::new(origin, z, x)
                .ok_or(LocalDefect::Curve(CurveError::NotFinite(Part::Origin)))?;
            Ok(Circle::new(frame, Length::from_mm(r), Sense::Forward)?.into())
        };
        match &s {
            Surface::Cylinder(_) if self.runs_along_v(e, f)? => Ok(Line::through(
                s.point(Point2::new(u0, 0.0)),
                s.point(Point2::new(u0, 1.0)),
            )?
            .into()),
            Surface::Cylinder(cy) => {
                // An old seam along `u`: a parallel, where a face merged from two coaxial
                // bores carries its seam up one ruling, round part of a parallel and up
                // another (row `PF2721`). The new parallel is the new cylinder's section by
                // the old one's plane, defined only where the axis keeps its direction.
                if !self.cylinder_parallel(f, e)? {
                    return Err(ReplaceUnsupported::Seam { face: f }.into());
                }
                let (o, z) = (cy.frame().origin(), cy.frame().z().as_vec());
                let h = (mid - o).dot(z);
                circle(o + z * h, z, cy.frame().x().as_vec(), cy.radius().mm())
            }
            Surface::Cone(c) => {
                let apex = c.pole();
                let along = match d.v {
                    ParamDomain::AtLeast { from, .. } => from + 1.0,
                    ParamDomain::AtMost { to, .. } => to - 1.0,
                    _ => apex.v + 1.0,
                };
                Ok(Line::through(apex.point, s.point(Point2::new(u0, along)))?.into())
            }
            Surface::Sphere(sp) => {
                let o = sp.frame().origin();
                let z = sp.frame().z().as_vec();
                let x = s.point(Point2::new(u0, 0.5)) - o;
                circle(o, x.cross(z), x, sp.radius().mm())
            }
            Surface::Torus(t) if t.pole().is_none() => {
                let o = t.frame().origin();
                let z = t.frame().z().as_vec();
                let (big, small) = (t.major().mm(), t.minor().mm());
                if self.runs_along_v(e, f)? {
                    // The meridian: the tube's circle about its centre at `u0`.
                    let out = s.point(Point2::new(u0, 0.0)) - o;
                    let radial = out - z * out.dot(z);
                    let c = o + radial * (big / radial.length());
                    circle(c, radial.cross(z), radial, small)
                } else {
                    // The parallel at `v0`, about the axis.
                    let at = s.point(Point2::new(u0, v0)) - o;
                    let h = at.dot(z);
                    let radial = at - z * h;
                    circle(o + z * h, z, radial, radial.length())
                }
            }
            _ => Err(ReplaceUnsupported::Seam { face: f }.into()),
        }
    }

    /// The new seam `e` of a face on a net `f`: the net's line at the start of the direction
    /// it repeats in or closes across (its end lines proved one curve,
    /// `NurbsSurface::with_period`, `NurbsSurface::closes`), `u` or `v`.
    /// A net that repeats in neither, one that repeats in both (its face has a second seam),
    /// and an old seam that does not run along the other direction have no rule.
    fn net_seam(&mut self, f: FaceId, e: EdgeId) -> Result<Curve, LocalError> {
        let refused = || LocalError::from(ReplaceUnsupported::Seam { face: f });
        let Surface::Nurbs(n) = self.surface_of(f)? else {
            return Err(refused());
        };
        // A net closed across its ends without a recorded period (a sweep's net read over its
        // face's box, a whole turn: `scx_offset`'s read nets) closes there as `with_period`
        // proves it (PF4402): its seam is its line at the start as well.
        let repeats = |axis| n.param_domain(axis).period().is_some() || n.closes(axis);
        let across = match (repeats(ParamAxis::U), repeats(ParamAxis::V)) {
            (true, false) => ParamAxis::U,
            (false, true) => ParamAxis::V,
            _ => return Err(refused()),
        };
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let along = face.uses().filter(|u| u.record().edge == e).all(|u| {
            let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() else {
                return false;
            };
            let [a, m, b] =
                [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
            // (the coordinate held, the coordinate run)
            let [a, m, b] = [a, m, b].map(|p| match across {
                ParamAxis::U => (p.x, p.y),
                ParamAxis::V => (p.y, p.x),
            });
            let slack = 1.0e-6 * (b.1 - a.1).abs();
            (a.0 - m.0).abs() <= slack && (b.0 - m.0).abs() <= slack
        });
        if !along {
            return Err(refused());
        }
        let start = match across {
            ParamAxis::U => n.domain().min().x,
            ParamAxis::V => n.domain().min().y,
        };
        let line = n.iso(across, start).map_err(|_| refused())?;
        Ok(Curve::Nurbs(Arc::new(line)))
    }

    /// Where the new seam of a face on a net ends on a given curve that bounds the same face
    /// ([`Work::given`]): the end of the seam's line, which is a corner of the net. A crossing
    /// of the line with the neighbour's surface can miss it, since the line stops there.
    /// `None` where `v` is no such corner, or the end is off a face round `v`.
    fn net_corner(
        &mut self,
        v: VertexId,
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Option<Point3>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let (mut seam, mut given) = (None, Vec::new());
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        for e in vx.edges() {
            let around = self.around(e.id())?;
            match curves.get(&e.id()) {
                Some(NewCurve::Seam(Curve::Nurbs(c))) => {
                    seam = around.first().map(|&f| (Arc::clone(c), f));
                }
                Some(NewCurve::Given(c)) => given.push((c.clone(), around.clone())),
                _ => {}
            }
            faces.extend(around);
        }
        let Some((line, f)) = seam else {
            return Ok(None);
        };
        given.retain(|(_, around)| around.contains(&f));
        if given.is_empty() {
            return Ok(None);
        }
        let line = Curve::Nurbs(line);
        let ParamDomain::Bounded(d) = line.domain() else {
            return Ok(None);
        };
        'ends: for t in [d.min(), d.max()] {
            let p = line.point(t);
            for (c, _) in &given {
                let inv = self.feet.invert(c, p, None, self.budget, self.stop)?;
                if inv.foot().distance > self.tol {
                    continue 'ends;
                }
            }
            for &g in &faces {
                let s = self.surface_of(g)?.clone();
                if self.foot(&s, p)?.1 > self.tol {
                    continue 'ends;
                }
            }
            return Ok(Some(p));
        }
        Ok(None)
    }

    /// Whether seam `e` of cylinder face `f` is a parallel the new cylinder has one for: the
    /// old surface is a cylinder whose axis has the new one's direction, and the edge's ends
    /// and middle stand at one height along it (within the resolution).
    fn cylinder_parallel(&mut self, f: FaceId, e: EdgeId) -> Result<bool, LocalError> {
        let (Surface::Cylinder(old), Surface::Cylinder(new)) = (
            self.body
                .face(f)
                .ok_or_else(|| absent(f.into()))?
                .surface()
                .clone(),
            self.surface_of(f)?.clone(),
        ) else {
            return Ok(false);
        };
        let z = old.frame().z();
        if z != new.frame().z() {
            return Ok(false);
        }
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(false);
        };
        let [a, m, b] = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        let z = z.as_vec();
        Ok([a, b].iter().all(|&p| (p - m).dot(z).abs() <= self.tol))
    }

    /// Whether lone vertex `v` of cylinder face `g` is where a seam's ruling turns onto a
    /// parallel: its edges are rulings ([`Self::runs_along_v`]) and parallels
    /// ([`Self::cylinder_parallel`]) of `g`, at least one of each.
    fn lone_turns(&mut self, v: VertexId, g: FaceId) -> Result<bool, LocalError> {
        let edges: Vec<EdgeId> = self
            .body
            .vertex(v)
            .ok_or_else(|| absent(v.into()))?
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        let (mut rulings, mut parallels) = (0_usize, 0_usize);
        for e in edges {
            if self.runs_along_v(e, g)? {
                rulings += 1;
            } else if self.cylinder_parallel(g, e)? {
                parallels += 1;
            } else {
                return Ok(false);
            }
        }
        Ok(rulings > 0 && parallels > 0)
    }

    /// Whether old edge `e` runs along `v` on face `f`'s old surface (its `u` the same at its
    /// start and middle, within a millionth of the period): a meridian of a torus, a
    /// ruling of a cylinder. On a net with no period it is read on `f`'s new surface.
    fn runs_along_v(&mut self, e: EdgeId, f: FaceId) -> Result<bool, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let (a, m) = (curve.point(interval.min()), curve.point(interval.mid()));
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let old = face.surface();
        // A net bounded in `u` has no turn of its own, though its face may close round one (a
        // revolution's net over a whole turn): the edge is read on the new surface, the old
        // one's offset, which turns about the same axis (row PF7833).
        let own = old.domain().u.period();
        let (period, ua, um) = if own.is_none() && matches!(old, Surface::Nurbs(_)) {
            let on = self.surface_of(f)?.clone();
            let Some(period) = on.domain().u.period() else {
                return Ok(false);
            };
            let ((ua, _), (um, _)) = (self.foot(&on, a)?, self.foot(&on, m)?);
            (period, ua, um)
        } else {
            let Some(period) = own else {
                return Ok(false);
            };
            let mut at = |t: f64| self.uv_on_edge(f, e, t)?.ok_or_else(|| absent(e.into()));
            (period, at(interval.min())?, at(interval.mid())?)
        };
        let du = (ua.x - um.x).rem_euclid(period);
        Ok(du.min(period - du) <= 1.0e-6 * period)
    }

    /// Whether `v` touches a line of its own wall and parts from it ([`touch_corner`]).
    fn parts_from_line(&mut self, v: scx_brep::Vertex<'_>) -> Result<bool, LocalError> {
        if self.touching_line(v).is_none() {
            return Ok(false);
        }
        let largest = if let Some(at) = self.largest {
            at
        } else {
            let mut meter = Meter::new(self.budget, self.stop);
            *self
                .largest
                .insert(largest_places(self.body, &mut |n| meter.pay(n))?)
        };
        let moving = self.touching_line(v);
        Ok(moving.is_some_and(|m| m.parts(self.res, largest)))
    }

    fn touching_line(&self, v: scx_brep::Vertex<'_>) -> Option<touch_corner::Moving<'_>> {
        let was = |f: FaceId| self.body.face(f).map(Face::surface);
        touch_corner::moving(v, was, |f| self.surface(f))
    }

    /// The new place of `v`, and the cone faces whose apex it lands on.
    fn vertex(
        &mut self,
        v: VertexId,
        changed: &BTreeSet<EdgeId>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<(Point3, Vec<FaceId>), LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        self.doubted.clear();
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        // a seam laid again on its ball places nothing
        // nor does the edge at a closed crevice's end, whose two faces are one plane
        let mut round: Vec<scx_brep::Edge<'_>> = Vec::new();
        let mut twins: Vec<FaceId> = Vec::new();
        for e in vx
            .edges()
            .filter(|e| !self.lifts(e.id()))
            .collect::<Vec<_>>()
        {
            faces.extend(self.around(e.id())?);
            match self.crevice_end(e.id())? {
                Some(end) => twins.push(end.faces[1]),
                None => round.push(e),
            }
        }
        for f in twins {
            faces.remove(&f);
        }
        // Two hits as far from the old point as each other (a line cutting a circle either
        // side of its old tangent point) go to the round's side: the one nearer the vertices
        // of the curved faces around the vertex. Those may lie evenly about the point (a half
        // cylinder's four corners, #25032): then the middles of their edges tell. So too two
        // sections of an edge as near the old point as each other (row PF4827: a wall moved
        // in across a half cylinder it was tangent to meets it in two rulings, one either side
        // of the old edge), whichever of the vertex's edges is read first.
        // A ball's rim whose seam is laid again goes to its face's own side first.
        let ball = (self.balls.of.values().flat_map(|b| &b.sides))
            .find(|(rim, _)| round.iter().any(|e| rim.contains(&e.id())))
            .map(|(_, p)| *p);
        let prefer: Vec<Point3> = ball
            .into_iter()
            .chain(
                [false, true]
                    .into_iter()
                    .filter_map(|m| self.centroid(&faces, m)),
            )
            .collect();
        if self.stays_on_given(&round, curves, &faces, old)? {
            let all: Vec<FaceId> = faces.iter().copied().collect();
            return self.placed(v, old, &all);
        }
        // Candidates in order: unchanged edges, carried or given edges, seams, new sections.
        // An unchanged edge with its run beside a curved face that stays, whose hits on it
        // come first, and its interval and recorded accuracy ([`HeldEdge`]).
        let into = self.round_sides(v)?;
        let mut cands: Vec<Candidate> = Vec::new();
        // The corner's edges, where four or more faces meet ([`shared_corner`]).
        // A corner of planes that parts from the line it touched is no longer one ([`touch_corner`]).
        let many = faces.len() > 3 && !self.parts_from_line(vx)?;
        let mut edges: Vec<CornerEdge> = Vec::new();
        for e in round {
            let id = e.id();
            let fins = self.around(id)?;
            if let Some(NewCurve::Carried(c, _) | NewCurve::Given(c)) = curves.get(&id) {
                cands.push((1, c.clone(), fins, None, None, id));
                if many {
                    edges.push(CornerEdge::Curve(c.clone(), None));
                }
                continue;
            }
            if !changed.contains(&id) {
                if let EdgeShape::Curve { curve, interval } = &e.geometry().shape {
                    // A line of the walls' nets runs on with them (row PF8816).
                    let on = self.line_on(id)?;
                    let (curve, interval) =
                        on.as_ref().map_or((curve, interval), |(c, run)| (c, run));
                    // The arc of a curved face that stays: a surface crossing it cuts the face
                    // back along it (PF1430).
                    let kept_curved = fins.iter().any(|f| {
                        !self.new.contains_key(f)
                            && body
                                .face(*f)
                                .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)))
                    });
                    let run = Some((id, kept_curved.then_some(*interval)));
                    // A straight edge stored as a NURBS line is its line (same parameter),
                    // which runs on past its knots to a face moved past its end (#14412's
                    // cone seam, a recorded body's).
                    let curve = curve.as_line().map_or_else(|| curve.clone(), Curve::Line);
                    let held = e.accuracy().map(|r| HeldEdge {
                        edge: id,
                        interval: *interval,
                        acc: r.acc.length().mm(),
                    });
                    if many && !matches!(fins.as_slice(), [a, b] if a == b) {
                        let held = held.map(|h| (h.interval, h.acc));
                        edges.push(CornerEdge::Curve(curve.clone(), held));
                    }
                    cands.push((0, curve, fins, run, held, id));
                }
                continue;
            }
            match curves.get(&id) {
                Some(NewCurve::Seam(c)) => cands.push((2, c.clone(), fins, None, None, id)),
                Some(c) => {
                    // A loose branch is refused where it is picked (row PF2487).
                    // Beside a round a tangent wall moves in from, the section on the round's
                    // side (row PF8594).
                    let way = into.iter().find(|i| i.edge == id).map(|i| &i.side);
                    // The piece the move takes the corner to, where the vertex's third face says
                    // which (row PF10145).
                    let mut rest = faces.iter().copied().filter(|f| !fins.contains(f));
                    let third = match (fins.as_slice(), rest.next(), rest.next()) {
                        (&[a, b], Some(t), None) if a != b && way.is_none() => Some([a, b, t]),
                        _ => None,
                    };
                    let picked = c.picks().map(|ps| {
                        ps.try_pick(id, |ps| {
                            let own = self.this_side(ps, &fins, old)?;
                            let ps = own.as_deref().unwrap_or(ps);
                            let alike = self.crossed_alike(ps, &fins, (id, v, old))?;
                            let ps = alike.as_deref().unwrap_or(ps);
                            let pick = |work: &mut Self, ps: &[IntersectionCurve]| {
                                let near = nearest_piece_toward(
                                    ps,
                                    old,
                                    (&prefer, way, work.tol),
                                    &mut work.feet,
                                    work.budget,
                                    work.stop,
                                )?;
                                let Some(near) = near else {
                                    return Ok(None);
                                };
                                Ok(Some(work.along(e, v, ps)?.unwrap_or(near)))
                            };
                            let near = pick(self, ps)?;
                            match self.pieces_at_corner(ps, near.as_ref(), (v, old), third)? {
                                Some(kept) => pick(self, &kept),
                                None => Ok(near),
                            }
                        })
                    });
                    if let Some(pc) = picked.transpose()?.flatten() {
                        let rank = if self.has_rulings(id) { RULING } else { 3 };
                        cands.push((rank, pc.curve.clone(), fins, None, None, id));
                        if many {
                            edges.push(CornerEdge::Section(id));
                        }
                    }
                }
                None => {}
            }
        }
        // (solidcore#3480) Beside a sphere on its axis line a kept cylinder runs on along its
        // rulings past its edge, as a plane does beside a curved face: its edge's run gives
        // no hit precedence, and the tie goes to the sphere's side ([`Work::centroid`]).
        if sphere_beside_cylinder(body, &faces, self.tol).is_some() {
            for (_, _, _, run, _, _) in &mut cands {
                *run = None;
            }
        }
        // A smooth vertex the caller gives the image of (an offset moving every face there by
        // one distance, the pin's `smooth_vertex`): every new surface passes through it, and
        // any crossing found there is a grazing one, only as near as the square root of the
        // zone along the curve.
        if let Some(&p) = self.images.get(&v) {
            let all: Vec<FaceId> = faces.iter().copied().collect();
            return self.placed(v, p, &all);
        }
        // A vertex inside one section (two edges between the same two faces, such as a seam's
        // end once the seam has left it) has no third face to place it: it goes to its foot on
        // the section (#24728; the pin takes a smooth vertex's image). So too inside one curve
        // the caller gives (two edges of one closed rim moved along a net's normal, an open
        // lens's column loop on a NURBS column, #24625).
        if let [(r, c, around, ..), (q, d, other, ..)] = cands.as_slice()
            && r == q
            && [1, 3, RULING].contains(r)
            && faces.len() == 2
            && [around, other].map(Vec::len) == [2, 2]
            && faces
                .iter()
                .all(|f| around.contains(f) && other.contains(f))
            && c == d
        {
            let inv = self.feet.invert(c, old, None, self.budget, self.stop)?;
            return Ok((c.point(inv.foot().at), Vec::new()));
        }
        // Of the sections, one through a crossing node first: the surfaces nearly touch there,
        // and any other section of one of them meets the other at next to no angle.
        cands.sort_by_key(|(rank, c, ..)| {
            let noded = self.noded.iter().any(|n| nodes::is(c, n));
            (*rank != RULING, *rank, !noded)
        });
        // Two moved faces tangent at the vertex (a touch end of their meet): hits there are
        // told apart first by how far each lies past the faces' own domains (row PF2571).
        let touching = self.touching_at(&faces, v)?;
        let ways: Vec<&beside::Side> = into.iter().map(|i| &i.side).collect();
        let mut targets: Vec<FaceId> = faces.iter().copied().collect();
        targets.sort_by_key(|f| !self.new.contains_key(f));
        self.unplaced = None;
        self.ended = None;
        self.legs = self.legs(v, &faces)?;
        self.barred = same_sense::Barred::default();
        // The first crossing places the vertex; a touch (a curve tangent to the surface, as a
        // tangent meet's are) only when no candidate crosses, since its root is as wide as
        // the square root of the zone along the curve.
        let mut found: Option<Point3> = None;
        let mut touch: Option<Point3> = None;
        // A crossing on a fitted trim past its run, off the walls by between [`PAST_RUN`] of the
        // tolerance and all of it.
        let mut past: Option<Point3> = None;
        let mut undecided = false;
        // A crossing on an unchanged edge's recorded run: the faces it is read against at that
        // edge's accuracy, the edge and the face crossed.
        let mut riding: Option<(&[FaceId], HeldEdge, FaceId)> = None;
        // Where four or more faces meet, what stands of the crossings ([`shared_corner`]).
        let mut choice = Choice::new();
        'cands: for (rank, c, fins, run, held, id) in &cands {
            for &t in &targets {
                if fins.contains(&t) {
                    continue;
                }
                let s = self.surface_of(t)?.clone();
                // a cut that crossed the circle here runs on along its own branch; a wall that
                // touched the round has none, and goes to the round's side
                let across = self.new.contains_key(&t)
                    && !into.iter().any(|i| i.wall == t)
                    && continues_circle_cut(
                        c,
                        matches!(fins.as_slice(), [a, b] if a == b),
                        body.face(t).map(Face::surface),
                        &s,
                        old,
                        self.tol,
                    );
                let run = match run.as_ref().filter(|_| !across) {
                    Some((e, Some(run))) if self.ends_short(*e, v, t, &s) => {
                        Some(OnRun::Never(run))
                    }
                    Some((e, run))
                        if matches!(c, Curve::Line(_))
                            && let Some(start) = self.chord_start(*e, v, t, &s) =>
                    {
                        let run = run.as_ref();
                        Some(OnRun::Chord { run, start })
                    }
                    Some((_, Some(run))) => Some(OnRun::First(run)),
                    Some((_, None)) | None => None,
                };
                let into = if across { &[] } else { ways.as_slice() };
                let corner = match fins.as_slice() {
                    &[a, b] => Some((v, [a, b, t], *id)),
                    _ => None,
                };
                let from = (old, run, corner);
                let by = (prefer.as_slice(), touching.as_slice(), into);
                let hand = Hand {
                    curve: c,
                    from,
                    by,
                    held: held.map(|h| (fins.as_slice(), h)),
                    crossed: t,
                };
                let hit = self.hit_contact(c, &s, from, by, (corners, many));
                let hit = hit.and_then(|hit| match hit {
                    // A seam bounds nothing: where three faces meet at the vertex, its
                    // crossing is the corner only while it lies on all of them
                    // ([`seam_end`]).
                    Some(((_, p, HitContact::Crossing), _))
                        if *rank == 2 && faces.len() > 2 && !self.on_all(&faces, p)? =>
                    {
                        Ok(None)
                    }
                    Some((first, hits)) if many => {
                        let mut corner = AtCorner {
                            work: self,
                            faces: &faces,
                            edges: (&edges, curves),
                        };
                        let place = choice.offer(hand, first, hits, &mut corner)?;
                        Ok(place.map(|place| (HitContact::Crossing, place)))
                    }
                    hit => Ok(hit.map(|((at, p, contact), _)| (contact, (p, Some((hand, at)))))),
                });
                match hit {
                    Ok(Some((HitContact::Crossing, (p, at)))) => {
                        // A fitted trim's accuracy ends with its recorded interval, and one
                        // that records nothing says no more of where it runs on. Beyond it
                        // the continuation is only a candidate, even when it crosses the
                        // moved wall exactly. One on all three faces within [`PAST_RUN`] of
                        // the tolerance places the corner. One farther off is passed over:
                        // the next candidate, a fresh section of the walls, is preferred.
                        // Within the ordinary tolerance it still places the corner where no
                        // other candidate crosses, also beside one left undecided, as it did
                        // before there was a preference; past that it never does.
                        if faces.len() == 3
                            && *rank == 0
                            && matches!(c, Curve::Nurbs(_))
                            && at.is_some_and(|(hand, t)| hand.rides(t).is_none())
                            && !self.on_all_within(&faces, p, PAST_RUN * self.tol)?
                        {
                            let within = self.on_all(&faces, p)?;
                            if within {
                                past.get_or_insert(p);
                            }
                            for &f in &faces {
                                *self.off_trims.entry(f).or_default() |= !within;
                            }
                            continue;
                        }
                        found = Some(p);
                        // The crossing's own parameter, on the run itself: no other occurrence
                        // of the point on the curve, and no slack past the run's ends.
                        riding = at.and_then(|(hand, t)| hand.rides(t));
                        break 'cands;
                    }
                    Ok(Some((HitContact::Tangent, (p, _)))) => {
                        touch.get_or_insert(p);
                    }
                    Ok(None) => {}
                    Err(LocalError::Defect(LocalDefect::Surface(
                        SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. },
                    ))) => undecided = true,
                    Err(e) => return Err(e),
                }
            }
        }
        if many && found.is_none() {
            let mut corner = AtCorner {
                work: self,
                faces: &faces,
                edges: (&edges, curves),
            };
            if let Some((p, at)) = choice.left(&mut corner)? {
                found = Some(p);
                riding = at.and_then(|(hand, t)| hand.rides(t));
            }
        }
        let all: Vec<FaceId> = faces.iter().copied().collect();
        // a touch places the vertex only where no candidate may cross: one undecided may
        self.legs.clear();
        let ended = self.ended.take();
        let p = match found.or(past).or_else(|| touch.filter(|_| !undecided)) {
            Some(p) => p,
            None if ended.is_some() => {
                let why = ended.unwrap_or(GapCause::NoPoint { vertex: v });
                return Err(gap(all, why).into());
            }
            None if undecided => return Err(ReplaceUnsupported::Undecided { vertex: v }.into()),
            // A vertex partway along one section, with no curve to cross it: its nearest
            // point there. The lone vertex of a closed edge, on a traced section that closes
            // on itself with no period, goes to where the section closes: the edge is the
            // whole section, end to end (the pin's `whole_standalone_closed_edge`,
            // solidcraft#32528: a closed edge whose one vertex meets no other edge has no
            // neighbour to pin its vertex, and keeps any closed candidate whole over its
            // natural interval; row PF4886, a section a surface's seam starts away from the
            // old vertex). So too on a curve carried by the faces' rigid map or given by the
            // caller (row PF8422: the rim of a ball leaning in a plate, given while the plate's
            // net goes on its plane; the ball's seam, laid again after, places nothing). Not where a
            // kept edge that ran into the face has no place told to be the corner ([`same_sense::Barred`]):
            // the nearest point is no answer to that.
            None => match (all.as_slice(), cands.first()) {
                ([_, _], Some((1 | 3, c, ..))) if !self.barred.all => {
                    if let Some(shut) = self.lone_closed_start(vx, c) {
                        return self.placed(v, shut, &all);
                    }
                    let t = self
                        .feet
                        .invert(c, old, None, self.budget, self.stop)?
                        .foot()
                        .at;
                    c.point(t)
                }
                _ => {
                    return Err(gap(
                        all,
                        self.unplaced.unwrap_or(GapCause::NoPoint { vertex: v }),
                    )
                    .into());
                }
            },
        };
        match riding {
            Some((fins, h, crossed)) => {
                let fins = fins.to_vec();
                let placed =
                    self.placed_within(v, p, &all, |f| fins.contains(&f).then_some(h.acc))?;
                // Only a vertex standing past the tolerance of one of those faces needs the
                // edge's record, and only the crossed face's sections with those faces its
                // reach; one within it is placed as any other.
                let mut off = Vec::new();
                for &f in &fins {
                    let s = self.surface_of(f)?.clone();
                    if self.foot(&s, p)?.1 > self.tol {
                        off.push(f);
                    }
                }
                if !off.is_empty() {
                    let reach = h.acc.max(self.tol);
                    self.riding.insert(
                        v,
                        Riding {
                            edge: h.edge,
                            crossed,
                            off,
                            reach,
                        },
                    );
                }
                Ok(placed)
            }
            None => self.placed(v, p, &all),
        }
    }

    /// Whether a vertex at `old`, of the edges `round`, stays there: a curve the caller gives one of them
    /// passes through it, and it is on the surface every face of `faces` has now, each within what a use
    /// with no record may stand off by.
    ///
    /// Row `PF8762`: a net put on its plane beside a round tangent to it, the line they share given. The
    /// round's arc touches that plane at the line's end, and solving the two for the vertex loses half
    /// the digits: 4096 out it came 2.5e-5 along the line's end face, off the line given.
    fn stays_on_given(
        &mut self,
        round: &[scx_brep::Edge<'_>],
        curves: &BTreeMap<EdgeId, NewCurve>,
        faces: &BTreeSet<FaceId>,
        old: Point3,
    ) -> Result<bool, LocalError> {
        let near = self.res.zone().mm() / 1024.0;
        let mut given = false;
        for e in round {
            if let Some(NewCurve::Given(c)) = curves.get(&e.id()) {
                let at = self.feet.invert(c, old, None, self.budget, self.stop)?;
                if at.foot().distance > near {
                    return Ok(false);
                }
                given = true;
            }
        }
        if !given {
            return Ok(false);
        }
        for &f in faces {
            let s = self.surface_of(f)?.clone();
            if self.foot(&s, old)?.1 > near {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether `p` lies on the new surface of each of `faces`, within the tolerance.
    fn on_all(&mut self, faces: &BTreeSet<FaceId>, p: Point3) -> Result<bool, LocalError> {
        self.on_all_within(faces, p, self.tol)
    }

    /// Whether `p` lies within `reach` of each of `faces`' surfaces.
    fn on_all_within(
        &mut self,
        faces: &BTreeSet<FaceId>,
        p: Point3,
        reach: f64,
    ) -> Result<bool, LocalError> {
        for &f in faces {
            let s = self.surface_of(f)?.clone();
            if self.foot(&s, p)?.1 > reach {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Where traced section `c` closes on itself, for vertex `vx` whose one edge is closed
    /// on it: the start of `c`'s domain, where `c` has no period and its two ends are one
    /// place within the tolerance ([`closure`]); `None` for any other vertex or curve. The
    /// pin's `whole_standalone_closed_edge` (`offset_geometry_creation.rs`, solidcraft#32528)
    /// also asks that the curve run round the same side of each face's uv as the edge did
    /// (`runs_round_same_side`, a rim moved past a pole; row PF4928): [`Self::edge`]'s pcurves are
    /// written on the faces' new surfaces after it, and the draft's check refuses a loop that
    /// does not close on its face.
    fn lone_closed_start(
        &self,
        vx: scx_brep::Vertex<'_, scx_brep::Finished>,
        c: &Curve,
    ) -> Option<Point3> {
        let mut edges = vx.edges();
        let (Some(e), None) = (edges.next(), edges.next()) else {
            return None;
        };
        let [v0, v1] = e.ends();
        if v0 != v1 || c.domain().period().is_some() {
            return None;
        }
        closure(c, self.tol).map(|d| c.point(d.min()))
    }

    /// The point a touch of a replaced face at vertex `v` is kept at, where its walls meet
    /// again on the face's new surface ([`pinch_at`]); `None` otherwise, where the vertex is
    /// placed as any other.
    fn kept_pinch(&mut self, v: VertexId) -> Result<Option<Point3>, LocalError> {
        let (body, new, wide) = (self.body, &self.new, &self.wide);
        let surface = |f: FaceId| {
            wide.get(&f)
                .or_else(|| new.get(&f))
                .or_else(|| body.face(f).map(Face::surface))
                .cloned()
        };
        Ok(
            match pinch_at(
                body,
                v,
                &|f| new.contains_key(&f),
                &surface,
                self.res,
                self.budget,
                self.stop,
            )? {
                Pinch::Kept(p) => Some(p),
                Pinch::No | Pinch::Together | Pinch::Parts => None,
            },
        )
    }

    /// `p` as a vertex's new place among the faces `all`, and the cone faces whose apex it
    /// lands on; refused where it is past a cone's apex or off one of the new surfaces.
    fn placed(
        &mut self,
        v: VertexId,
        p: Point3,
        all: &[FaceId],
    ) -> Result<(Point3, Vec<FaceId>), LocalError> {
        self.placed_within(v, p, all, |_| None)
    }

    /// [`Self::placed`], `p` read against a face `held` gives an accuracy for at the greater of
    /// that and the tolerance: a point on an unchanged edge's recorded run lies within that
    /// edge's recorded accuracy of each face it bounds (row PF6282: a legacy contact recorded
    /// at a coarser resolution, its edge between two walls `1e-4` apart, met by a moved face
    /// along the edge's run).
    fn placed_within(
        &mut self,
        v: VertexId,
        p: Point3,
        all: &[FaceId],
        held: impl Fn(FaceId) -> Option<f64>,
    ) -> Result<(Point3, Vec<FaceId>), LocalError> {
        let mut apex = Vec::new();
        // A cone's other nappe first: a point there is off the cone's surface, but the
        // cause is the apex.
        for &f in all {
            let s = self.surface_of(f)?.clone();
            if let Surface::Cone(c) = &s {
                // `v` is the height along the frame's z in the cone's sense: against it on a
                // mirrored cone (row PF8767)
                let up = c.frame().z().as_vec() * c.sense().sign();
                let h = (p - c.frame().origin()).dot(up);
                let past = match s.domain().v {
                    ParamDomain::AtLeast { from, .. } => from - h,
                    ParamDomain::AtMost { to, .. } => h - to,
                    _ => f64::NEG_INFINITY,
                };
                if past > self.tol {
                    return Err(ReplaceRefusal::ConePastApex { face: f }.into());
                }
                if past > -self.tol {
                    apex.push(f);
                }
            }
        }
        for &f in all {
            let s = self.surface_of(f)?.clone();
            let (_, d) = self.foot(&s, p)?;
            let allowed = held(f).map_or(self.tol, |acc| acc.max(self.tol));
            if d > allowed {
                let cause = GapCause::OffSurface { vertex: v, face: f };
                return Err(gap(all.to_vec(), cause).into());
            }
        }
        Ok((p, apex))
    }

    /// Of two or more sections `ps` of an edge at the vertex `v`, those through the place its
    /// faces' moves take it to ([`moved_corner`]); `None` where that is not told, and where the one
    /// nearest the old corner, `near`, is also the nearest to where the moves point.
    ///
    /// # Errors
    ///
    /// Those of the feet on the sections.
    fn pieces_at_corner(
        &mut self,
        ps: &[IntersectionCurve],
        near: Option<&Curve>,
        (v, old): (VertexId, Point3),
        faces: Option<[FaceId; 3]>,
    ) -> Result<Option<Vec<IntersectionCurve>>, LocalError> {
        let (true, Some(near), Some(faces)) = (ps.len() > 1, near, faces) else {
            return Ok(None);
        };
        let Some(toward) = self.pointed_corner(v, old, faces)? else {
            return Ok(None);
        };
        // perf: the path is proved only where it could change the choice.
        let to = self.far_from(ps, toward)?;
        let own = ps.iter().zip(&to).find(|(p, _)| p.curve == *near);
        let Some((_, &own)) = own else {
            return Ok(None);
        };
        if to.iter().all(|&d| d >= own) {
            return Ok(None);
        }
        let Some(place) = self.moved_corner(v, old, faces)? else {
            return Ok(None);
        };
        let far = self.far_from(ps, place.at)?;
        Ok(place.tells(&far).map(|kept| {
            let kept = ps.iter().zip(kept).filter(|(_, kept)| *kept);
            kept.map(|(p, _)| p.clone()).collect()
        }))
    }

    /// How far each of the sections `ps` passes from `p`.
    fn far_from(&mut self, ps: &[IntersectionCurve], p: Point3) -> Result<Vec<f64>, LocalError> {
        let mut far = Vec::with_capacity(ps.len());
        for piece in ps {
            let inv = self
                .feet
                .invert(&piece.curve, p, None, self.budget, self.stop)?;
            far.push(inv.foot().distance);
        }
        Ok(far)
    }

    /// Of two or more sections `ps` joined through a crossing node, which pass about as near the
    /// old vertex `v`, the one that runs along the old edge `e` there.
    ///
    /// # Errors
    ///
    /// Those of the feet on the sections.
    fn along(
        &mut self,
        e: scx_brep::Edge<'_>,
        v: VertexId,
        ps: &[IntersectionCurve],
    ) -> Result<Option<Curve>, LocalError> {
        let noded: Vec<&Curve> = ps
            .iter()
            .map(|p| &p.curve)
            .filter(|c| self.noded.iter().any(|n| nodes::is(c, n)))
            .collect();
        if noded.len() < 2 {
            return Ok(None);
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(None);
        };
        let t = if e.start().id() == v {
            interval.min()
        } else {
            interval.max()
        };
        let (p, way) = (curve.point(t), curve.jet::<1>(t, Approach::Above).d[0]);
        let mut best: Option<(f64, &Curve)> = None;
        for c in noded {
            let inv = self.feet.invert(c, p, None, self.budget, self.stop)?;
            let d = c.jet::<1>(inv.foot().at, Approach::Above).d[0];
            let same = d.dot(way).abs() / d.length();
            if best.is_none_or(|(b, _)| same.total_cmp(&b).is_ge()) {
                best = Some((same, c));
            }
        }
        Ok(best.map(|(_, c)| c.clone()))
    }

    /// Where a tie between hits is broken toward: the mean of the old corners of the curved
    /// analytic faces among `faces` that keep their surface, else of all the curved ones (a
    /// round's side of a tangent point), else of the replaced ones.
    /// With `middles`, the mean of the middles of those faces' edges instead.
    fn centroid(&self, faces: &BTreeSet<FaceId>, middles: bool) -> Option<Point3> {
        let mean = |keep: &dyn Fn(&FaceId) -> bool| -> Option<Point3> {
            let (mut sum, mut n) = (Vec3::ZERO, 0.0_f64);
            for f in faces.iter().filter(|f| keep(f)) {
                for u in self.body.face(*f)?.uses() {
                    let at = match u.edge().shape() {
                        EdgeShape::Curve { curve, interval } if middles => {
                            curve.point(interval.mid())
                        }
                        _ => u.start().point(),
                    };
                    sum += at.to_vec();
                    n += 1.0;
                }
            }
            (n > 0.0).then(|| (sum / n).to_point())
        };
        let curved = |f: &FaceId| {
            self.body.face(*f).is_some_and(|face| {
                face.surface().is_analytic() && !matches!(face.surface(), Surface::Plane(_))
            })
        };
        // (solidcore#3480) A sphere and a cylinder on one axis line meet on two circles, one
        // each side of their old tangent one: the cut is on the sphere's side, where the
        // cylinder runs on along its rulings past its edge as a plane does beside a curved
        // face, whichever of the two moved (the pin's `sphere_beside_cylinder`): a dome moved
        // out over a pin kept where it is meets the pin's side above their old edge.
        if let Some(sphere) = sphere_beside_cylinder(self.body, faces, self.tol) {
            return mean(&|f| *f == sphere);
        }
        // Curved faces that keep their surface first: the moved ones run on to meet them (a
        // cylinder moved in under a tangent dome left where it is meets the dome above their
        // old edge, not below it).
        mean(&|f| curved(f) && !self.new.contains_key(f))
            .or_else(|| mean(&curved))
            .or_else(|| mean(&|f| self.new.contains_key(f)))
    }

    /// Where `c` crosses `s` nearest `old`, over the work box.
    /// The foot of `p` on `c`: a NURBS curve's by its search (kept for the plan, [`Feet`]),
    /// any other's in closed form.
    pub(crate) fn foot_on(
        &mut self,
        c: &Curve,
        p: Point3,
    ) -> Result<scx_num::invert::Inversion, LocalError> {
        self.foot_within(c, p, None)
    }

    /// [`foot_on`](Self::foot_on), the foot kept within `ivl` when given.
    pub(crate) fn foot_within(
        &mut self,
        c: &Curve,
        p: Point3,
        ivl: Option<&Extent1d>,
    ) -> Result<scx_num::invert::Inversion, LocalError> {
        Ok(self.feet.invert(c, p, ivl, self.budget, self.stop)?)
    }

    pub(crate) fn hit(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Option<Point3>, LocalError> {
        self.hit_toward(c, s, old, None, corners)
    }

    /// [`hit`](Self::hit), with hits as near `old` as the nearest one (within the tolerance)
    /// told apart by their distance to `prefer`, when given.
    pub(crate) fn hit_toward(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        prefer: Option<Point3>,
        corners: &[Point3; 8],
    ) -> Result<Option<Point3>, LocalError> {
        Ok(self
            .hit_contact(
                c,
                s,
                (old, None, None),
                (prefer.as_slice(), &[], &[]),
                (corners, false),
            )?
            .map(|((_, p, _), _)| p))
    }

    /// [`hit_toward`](Self::hit_toward), with the hit's parameter on `c` and how the curve meets
    /// the surface there. Hits as
    /// near the first of `prefer` as each other too are told apart by the next. With `run`,
    /// the interval of an unchanged edge of a curved face that stays, hits on the run come
    /// first, or where a plane moved off the edge's end ([`Self::ends_short`]) not at all: a surface that crosses the face's arc cuts the face back there (a plane turned
    /// into a round it was tangent to cuts the round's arc, not the circle past it, PF1430).
    /// Of a line's two crossings of a moved cylinder the one the end had goes before all of these
    /// ([`Self::chord_start`]). With `touching`, two moved faces tangent at the vertex ([`Self::touching_at`]), a hit
    /// whose lead in nearness is less than how much farther it lies past those faces' own
    /// domains gives way first (row PF2571). Beside the ruling of a round that stays, `into` the
    /// way into its face there ([`Self::round_sides`]), a hit on the other side of it gives way
    /// to one on the face's. With `corner`, the vertex and the three faces that cross there, the
    /// hits where the faces' moves take it are the only ones left, where that is told
    /// ([`moved_corner`]).
    ///
    /// With `keep`, every hit that may be the corner ([`same_sense`]) is given beside the chosen one, for a corner of four or more faces
    /// ([`shared_corner`]).
    fn hit_contact(
        &mut self,
        c: &Curve,
        s: &Surface,
        from: Sought<'_>,
        by: Told<'_>,
        (corners, keep): (&[Point3; 8], bool),
    ) -> Result<Option<(Crossing, Vec<Crossing>)>, LocalError> {
        let Some(mut hits) = self.crossings(c, s, from.0, corners)? else {
            return Ok(None);
        };
        // Of a place past the end of an edge's way along the face none is the corner ([`turned_back`]).
        if from.2.is_some() {
            self.keep_before_the_end(&mut hits)?;
        }
        // Of the places the curve passes the surface at the way it did at the old corner: another is
        // where it comes out of the surface again ([`same_sense`]).
        let mut crossed = false;
        if let Some(corner) = from.2
            && let Some(alike) = self.passed_alike(c, &hits, from.0, corner)?
        {
            let met = !hits.is_empty();
            let mut keep = alike.keep.into_iter();
            hits.retain(|_| keep.next().unwrap_or(true));
            if met && hits.is_empty() {
                let edge = corner.2;
                self.unplaced
                    .get_or_insert(GapCause::OtherCrossing { edge });
            }
            crossed = alike.crossed;
        } else if from.2.is_some() {
            // a place that another curve passes the other way is none here either
            let (barred, tol) = (&self.barred, self.tol);
            hits.retain(|(_, p, _)| !barred.holds(*p, tol));
        }
        let all = if keep {
            shared_corner::copied(&hits, self.budget, self.stop)?
        } else {
            Vec::new()
        };
        // A touch is not the corner where a crossing is. A corner of many faces asks it after them.
        if crossed {
            hits.retain(|hit| hit.2 == HitContact::Crossing);
        }
        Ok(self.chosen(c, hits, from, by)?.map(|first| (first, all)))
    }

    /// Of the hits of `c` on a surface, the one [`Self::hit_contact`] goes to.
    fn chosen(
        &mut self,
        c: &Curve,
        mut hits: Vec<Crossing>,
        (old, run, corner): Sought<'_>,
        (prefer, touching, into): Told<'_>,
    ) -> Result<Option<Crossing>, LocalError> {
        let run = match run {
            Some(OnRun::Never(run)) => {
                hits.retain(|&(t, _, _)| !self.on_run(c, run, t));
                None
            }
            Some(OnRun::Chord { run, start }) => {
                if let [(u, _, HitContact::Crossing), (v, _, HitContact::Crossing)] =
                    hits.as_slice()
                    && u != v
                {
                    let pick = if (*u < *v) == start { *u } else { *v };
                    hits.retain(|(t, _, _)| *t == pick);
                }
                run
            }
            Some(OnRun::First(run)) => Some(run),
            None => None,
        };
        if !into.is_empty() {
            let ps: Vec<Point3> = hits.iter().map(|&(_, p, _)| p).collect();
            let mut on = beside::keep(&ps, into, self.tol, self.budget, self.stop)?.into_iter();
            hits.retain(|_| on.next().unwrap_or(true));
        }
        // Where two moved faces touch at the vertex their offsets' meet is near tangent, and
        // the faces' continuations past their sides can meet it again beside it (a second
        // strand joined to the meet's in a V at the continuations' joint, the slot loft's
        // corner rulings at the open bottom, PF2571): both strands cross the vertex's third
        // surface close together, and nearness to the old point cannot tell them apart. The
        // rule, in mm: a hit gives way to another that lies less far past the two faces' own
        // domains (the larger of the two faces' overruns, `Self::past_own`) by more than the
        // resolution, when its lead in nearness to the old point is less than that extra
        // overrun. A hit far nearer than it overruns stays (a vertex the move carries past
        // its faces' old domains, the tee's round, PF2571), and hits that overrun alike all
        // stay: the order below decides among the rest as before (on the run, nearest the
        // old point, `prefer`).
        if !touching.is_empty() && hits.len() > 1 {
            let mut past = Vec::with_capacity(hits.len());
            for (_, p, _) in &hits {
                let mut worst = 0.0_f64;
                for &f in touching {
                    worst = worst.max(self.past_own(f, *p)?);
                }
                past.push((worst, p.distance(old)));
            }
            let tol = self.tol;
            let gives_way = |&(over, near): &(f64, f64)| {
                past.iter()
                    .any(|&(o, n)| over - o > tol && n - near < over - o)
            };
            let mut keep = past
                .iter()
                .map(|x| !gives_way(x))
                .collect::<Vec<_>>()
                .into_iter();
            hits.retain(|_| keep.next().unwrap_or(true));
        }
        let mut on_run = Vec::new();
        let points: Vec<(f64, Point3, HitContact)> = hits
            .into_iter()
            .map(|(t, point, contact)| {
                on_run.push(run.is_some_and(|r| self.on_run(c, r, t)));
                (t, point, contact)
            })
            .collect();
        // The hits on the run, if any; of those the nearest `old`, then of those the nearest
        // to each of `prefer` in turn.
        let mut tied = if on_run.contains(&true) {
            points
                .into_iter()
                .zip(on_run)
                .filter_map(|(p, on)| on.then_some(p))
                .collect()
        } else {
            points
        };
        let nearest = |tied: &[(f64, Point3, HitContact)], q: Point3| {
            tied.iter()
                .min_by(|a, b| a.1.distance(q).total_cmp(&b.1.distance(q)))
                .copied()
        };
        let tol = self.tol;
        let choose = |mut tied: Vec<(f64, Point3, HitContact)>| {
            let mut best = nearest(&tied, old);
            let mut by = old;
            for &q in prefer {
                let Some((_, b, _)) = best else {
                    break;
                };
                let near = b.distance(by);
                tied.retain(|(_, p, _)| p.distance(by) <= near + tol);
                best = nearest(&tied, q);
                by = q;
            }
            best
        };
        // A crossing past the axis of a thread's screw is no corner of its groove.
        if tied.len() > 1
            && let Some((_, faces, _)) = corner
        {
            let mut own = Vec::with_capacity(tied.len());
            for (_, p, _) in &tied {
                own.push(!self.past_axis(&faces, old, *p)?);
            }
            if own.contains(&true) {
                let mut own = own.into_iter();
                tied.retain(|_| own.next().unwrap_or(true));
            }
        }
        // perf: the corner's path is proved only where a choice is to be made, and another crossing
        // than the one chosen without it is nearer to where the moves point.
        if tied.len() > 1
            && let Some((v, faces, _)) = corner
            && let Some((_, own, _)) = choose(tied.clone())
            && let Some(toward) = self.pointed_corner(v, old, faces)?
            && let near = own.distance(toward)
            && tied.iter().any(|(_, p, _)| p.distance(toward) < near)
            && let Some(place) = self.moved_corner(v, old, faces)?
        {
            let far: Vec<f64> = tied.iter().map(|(_, p, _)| p.distance(place.at)).collect();
            if let Some(kept) = place.tells(&far) {
                let mut kept = kept.into_iter();
                tied.retain(|_| kept.next().unwrap_or(true));
            }
        }
        Ok(choose(tied))
    }

    /// The two moved faces of `faces` (those given new surfaces) where they are exactly two
    /// and their old surfaces are tangent at their corner `v` (the sine between their
    /// normals within [`SQUARE`], as [`Self::run_against_faces`] reads a touch); else none.
    fn touching_at(
        &mut self,
        faces: &BTreeSet<FaceId>,
        v: VertexId,
    ) -> Result<Vec<FaceId>, LocalError> {
        let moved: Vec<FaceId> = faces
            .iter()
            .copied()
            .filter(|f| self.new.contains_key(f))
            .collect();
        let &[a, b] = moved.as_slice() else {
            return Ok(Vec::new());
        };
        let (pa, pb) = (self.uv_at_corner(a, v)?, self.uv_at_corner(b, v)?);
        let normal = |f: FaceId, at: Option<Point2>| {
            let n = self.body.face(f)?.surface().normal(at?, SIDES)?;
            Some(n.as_vec())
        };
        let (Some(na), Some(nb)) = (normal(a, pa), normal(b, pb)) else {
            return Ok(Vec::new());
        };
        Ok(if na.cross(nb).length() <= SQUARE {
            moved
        } else {
            Vec::new()
        })
    }

    /// How far `p` lies past face `f`'s own domain on its new surface, in mm: its foot's
    /// overrun of the face's uv box along each parameter, times the surface's speed there.
    fn past_own(&mut self, f: FaceId, p: Point3) -> Result<f64, LocalError> {
        let sides = self.past_sides(f, p)?;
        Ok(sides.map_or(0.0, |s| s.iter().map(|d| d.length()).sum()))
    }

    /// [`past_own`](Self::past_own) along `u` and along `v`, each with its direction.
    fn past_sides(&mut self, f: FaceId, p: Point3) -> Result<Option<[Vec3; 2]>, LocalError> {
        let Some(face) = self.body.face(f) else {
            return Ok(None);
        };
        let Some(bx) = face.uv_box() else {
            return Ok(None);
        };
        let s = self.surface_of(f)?.clone();
        let (uv, _) = self.foot(&s, p)?;
        let j = s.jet::<1>(uv, SIDES);
        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
            return Ok(None);
        };
        let d = s.domain();
        let turned = turn_ratio(face.surface(), &s);
        let (pu, pv) = (d.u.period(), d.v.period());
        let du = overrun(uv.x, (bx.x_min() * turned, bx.x_max() * turned), pu);
        let dv = overrun(uv.y, (bx.y_min(), bx.y_max()), pv);
        Ok(Some([su * du, sv * dv]))
    }

    /// Every point where `c` crosses `s` over the work box, nearest `old` first (overlaps
    /// left out); empty when they do not cross there.
    pub(crate) fn hits(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Vec<Point3>, LocalError> {
        let mut points: Vec<Point3> = self
            .crossings(c, s, old, corners)?
            .unwrap_or_default()
            .into_iter()
            .map(|(_, p, _)| p)
            .collect();
        points.sort_by(|a, b| a.distance(old).total_cmp(&b.distance(old)));
        Ok(points)
    }

    /// The points where `c` crosses `s` over the work box (a bounded curve's run about `old`
    /// as far as the box's diagonal), with their parameters on `c` and how they meet; `None`
    /// when the curve has no run there.
    fn crossings(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Option<Vec<Crossing>>, LocalError> {
        Ok(self.curve_hits(c, s, old, corners)?.map(|hits| {
            hits.iter()
                .filter_map(|h| match h {
                    CurveSurfaceHit::Point {
                        t, point, contact, ..
                    } => Some((*t, *point, *contact)),
                    CurveSurfaceHit::Overlap { .. } => None,
                })
                .collect()
        }))
    }

    /// Where `c` meets `s` as [`Work::crossings`] asks, with the stretches it lies on `s`.
    fn curve_hits(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Option<Vec<CurveSurfaceHit>>, LocalError> {
        let se = self.extent(s, corners)?;
        let Some(ce) = self.run_about(c, old, corners)? else {
            return Ok(None);
        };
        self.calls += 1;
        let hits = intersect_curve(c, &ce, s, &se, self.res, self.budget, self.stop)?;
        Ok(Some(hits))
    }

    /// Whether `c` is found to keep clear of `s` over `over`. Not where it runs along `s`, leaves
    /// the work box, over which `s` is read, or `over` reaches outside an open curve's domain.
    ///
    /// The search goes on past the end `to` by the tolerance at the curve's speed there, as far
    /// as the domain goes: an estimate, which past a kink is no length. Only `over` is answered for.
    pub(crate) fn clear_of(
        &mut self,
        c: &Curve,
        (over, to): (Extent1d, f64),
        s: &Surface,
        corners: &[Point3; 8],
    ) -> Result<bool, LocalError> {
        let speed = c.jet::<1>(to, Approach::Above).d[0].length();
        let more = self.tol / speed.max(f64::MIN_POSITIVE);
        let (mut lo, mut hi) = if to > over.min() {
            (over.min(), to + more)
        } else {
            (to - more, over.max())
        };
        if let ParamDomain::Bounded(d) = c.domain() {
            if over.min() < d.min() || d.max() < over.max() {
                return Ok(false);
            }
            (lo, hi) = (lo.max(d.min()), hi.min(d.max()));
        }
        let Some(run) = Extent1d::new(lo, hi) else {
            return Ok(false);
        };
        let [low, .., high] = *corners;
        let p = c.enclose_over(lo, hi);
        let inside = [
            (p.x, low.x, high.x),
            (p.y, low.y, high.y),
            (p.z, low.z, high.z),
        ]
        .iter()
        .all(|(p, lo, hi)| *lo <= p.lo && p.hi <= *hi);
        if !inside {
            return Ok(false);
        }
        let se = self.extent(s, corners)?;
        self.calls += 1;
        let met = intersect_curve(c, &run, s, &se, self.res, self.budget, self.stop)?;
        Ok(met.is_empty())
    }

    /// The run of `c` that [`Work::crossings`] asks about: a periodic curve's one turn, a
    /// bounded curve's run about `old` as far as the work box's diagonal (`corners`), clipped
    /// to its domain; `None` when the curve has no run there.
    pub(crate) fn run_about(
        &mut self,
        c: &Curve,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Option<Extent1d>, LocalError> {
        Ok(match c.domain() {
            ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
            d => {
                let t = self
                    .feet
                    .invert(c, old, None, self.budget, self.stop)?
                    .foot()
                    .at;
                let speed = c.jet::<1>(t, Approach::Above).d[0].length();
                let m = corners[0].distance(corners[7]) / speed.max(f64::MIN_POSITIVE);
                // A traced curve ends: its run, clipped.
                match d {
                    ParamDomain::Bounded(b) => {
                        Extent1d::new((t - m).max(b.min()), (t + m).min(b.max()))
                    }
                    _ => Extent1d::new(t - m, t + m),
                }
            }
        })
    }

    /// Whether `c`'s parameter `t` lies on `run` (a periodic curve's taken round its period),
    /// within the tolerance along the curve.
    pub(crate) fn on_run(&self, c: &Curve, run: &Extent1d, t: f64) -> bool {
        let speed = c.jet::<1>(t, Approach::Above).d[0].length();
        let slack = self.tol / speed.max(f64::MIN_POSITIVE);
        let on = |t: f64| t >= run.min() - slack && t <= run.max() + slack;
        match c.domain() {
            ParamDomain::Periodic { period, .. } if period > 0.0 => {
                let t = run.min() + (t - run.min()).rem_euclid(period);
                on(t) || on(t - period)
            }
            _ => on(t),
        }
    }

    /// A piece through one of `ends` within the tolerance that misses the other by `d`, taken
    /// as edge `e`'s curve ended on that vertex where the vertex is a saddle junction of the
    /// edge's two fitted surfaces and `d` is within the reach their fit accuracies give it
    /// ([`saddle_end::reach`], row `PF2256`, the pin's `end_on_previous_tangent`), with the
    /// miss and which of `ends` it misses (0 or 1). Only where the work records sampled
    /// edges. Retire after AR-1.
    fn saddle_ended<'p>(
        &mut self,
        e: EdgeId,
        pieces: &'p [IntersectionCurve],
        ends: [Point3; 2],
    ) -> Result<Option<(&'p IntersectionCurve, usize, Accuracy, Point3)>, LocalError> {
        if self.sampled.is_none() || self.fits.is_empty() {
            return Ok(None);
        }
        let faces = self.fins(e)?;
        if !faces.iter().any(|f| self.fits.contains_key(f)) {
            return Ok(None);
        }
        // The reach about each end, read once and only where a piece misses that end.
        let mut reach: BTreeMap<usize, Option<f64>> = BTreeMap::new();
        for pc in pieces {
            let mut d = [f64::INFINITY; 2];
            let mut on = [f64::NAN; 2];
            for ((dk, tk), &p) in d.iter_mut().zip(&mut on).zip(&ends) {
                // A piece with no foot misses the end.
                if let Some(f) = self.feet.nearest(&pc.curve, p, self.budget, self.stop)? {
                    (*dk, *tk) = (f.distance, f.at);
                }
            }
            let [d0, d1] = d;
            let [p0, p1] = ends;
            let [t0, t1] = on;
            for (k, held, miss, at, tip, from) in [(0, d1, d0, p0, t0, t1), (1, d0, d1, p1, t1, t0)]
            {
                if !(held <= self.tol && miss > self.tol) {
                    continue;
                }
                let r = if let Some(&r) = reach.get(&k) {
                    r
                } else {
                    let r = saddle_end::reach(self, faces, at)?;
                    reach.insert(k, r);
                    r
                };
                // The miss becomes the vertex's accuracy: never past the validity limit,
                // where the second-order reach no longer describes the surfaces (PF2726: a
                // near-flat saddle's reach of metres let a piece of another branch, 2.6 off
                // the vertex, end on it).
                // The end is taken where the section leaves its knee about the junction, as
                // the pin's last span runs straight onto it (`saddle_end::past_knee`); where
                // that end misses past the limits, at the tip, as before (its knee then read
                // by the edge's record, `Sampled::proved`).
                let Some(r) = r else {
                    continue;
                };
                let past = saddle_end::past_knee(&pc.curve, tip, from, at);
                for (end, miss) in past.into_iter().chain([(at, miss)]) {
                    if miss <= r
                        && miss <= self.res.zone().mm() * MAX_ACCURACY_RATIO
                        && let Some(acc) = Accuracy::new(Length::from_mm(miss))
                    {
                        return Ok(Some((pc, k, acc, end)));
                    }
                }
            }
        }
        Ok(None)
    }

    /// Traced pieces of a section joined end to end, in a run from the piece holding the
    /// edge's first end `ends[0]` to the one holding its second, where no one piece holds both:
    /// across the point the trace split a closed loop at (a cylinder and a cone with parallel
    /// axes, a lens of the cone cut off the cylinder's rim: the section is split at its lowest
    /// point, which the edge runs through), or across the seams of a periodic surface the
    /// section winds round more than once (a helix on a cylinder, a thread's flank moved
    /// against its root, row PF3146: one piece per turn, the edge running over several). Each
    /// joint is C0 at the shared point; the joined curve's deviation is the largest of its
    /// pieces' where they were sampled. `None` where no such run holds both ends. A stop or
    /// exhausted budget ends the whole search, in the walks and joins ([`Joints`]) as in the
    /// reading of a piece, and is an error, not a run that does not hold.
    fn across_joint(
        &mut self,
        pieces: &[IntersectionCurve],
        ends: [Point3; 2],
    ) -> Result<Option<(Curve, Option<Taken>)>, LocalError> {
        let tol = self.tol;
        let holds = |w: &mut Self, c: &Curve, p: Point3| -> Result<bool, LocalError> {
            // A piece with no foot misses the end.
            let foot = w.feet.nearest(c, p, w.budget, w.stop)?;
            Ok(foot.is_some_and(|f| f.distance <= tol))
        };
        // The whole pieces holding each end, each foot taken once.
        let mut at: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
        for (k, pc) in pieces.iter().enumerate() {
            if whole(pc).is_none() {
                continue;
            }
            for (end, held) in ends.iter().zip(&mut at) {
                if holds(self, &pc.curve, *end)? {
                    held.push(k);
                }
            }
        }
        let [at0, at1] = at;
        if at0.is_empty() || at1.is_empty() {
            return Ok(None);
        }
        let joints = Joints::new(pieces, tol, self.budget, self.stop)?;
        for &i in &at0 {
            for &j in &at1 {
                // Both ends on one piece whose run between them is the other arc (the pick
                // passed it over, row PF4887): the loop the trace split, joined whole and
                // closed on a point, which the edge's run then reads across its closure
                // (`restarted`, the pin's `restarted_curves`, #31092: the torus and the
                // notch's wall below a half torus's flat face moved out, a loop the torus's
                // seam splits in two, the edge running over the whole upper piece).
                let chain = if i == j {
                    joints.round(i, self.budget, self.stop)?
                } else {
                    // The run from a to b, or from b to a.
                    match joints.run(i, j, self.budget, self.stop)? {
                        None => joints.run(j, i, self.budget, self.stop)?,
                        run => run,
                    }
                };
                let Some(chain) = chain else {
                    continue;
                };
                // A seam can put an end on two pieces. The first run
                // between the ends may then give only the complementary
                // arc. On a simple cycle keep both arcs and let the face
                // normals choose the run, as for an unsplit section.
                // Keep the open run if the rest cannot be joined.
                let mut cycle = None;
                if i != j
                    && chain.len() < pieces.len()
                    && let Some(path) = joints.round(i, self.budget, self.stop)?
                    && path.len() > chain.len()
                    && path.contains(&j)
                    && joints.simple(&path, self.budget, self.stop)?
                {
                    cycle = Some(path);
                }
                for chain in cycle.iter().chain([&chain]) {
                    let nets: Vec<Arc<NurbsCurve<3>>> = chain
                        .iter()
                        .filter_map(|&k| pieces.get(k).and_then(whole))
                        .collect();
                    let Some(one) = joined(&nets, tol, self.budget, self.stop)? else {
                        continue;
                    };
                    let joint = Curve::Nurbs(Arc::new(one));
                    if !(holds(self, &joint, ends[0])? && holds(self, &joint, ends[1])?) {
                        continue;
                    }
                    let mut dev = None;
                    if let Some(s) = self.sampled.as_ref() {
                        for n in &nets {
                            turn(s.curves.len(), self.budget, self.stop)?;
                            let of = s.curves.iter().find(|(c, _)| Arc::ptr_eq(c, n));
                            dev = dev
                                .into_iter()
                                .chain(of.map(|&(_, d)| d))
                                .reduce(Taken::join);
                        }
                    }
                    return Ok(Some((joint, dev)));
                }
            }
        }
        Ok(None)
    }

    /// The run across the cuts of `pieces` ([`Self::across_joint`]) from `ends[0]` to
    /// `ends[1]`, where it and the open piece `through`, both through the ends, are the two
    /// arcs between them of one loop (the joint closes on a point) and its middle is nearer
    /// `mid`, the old edge's middle, than the middle of `through`'s run: the arc the edge
    /// takes, as the pin chooses between the two arcs of a closed section (`trim_extended_edge`,
    /// WR-463), whose section is one curve where scx's is cut at the surfaces' seams.
    fn other_arc_nearer(
        &mut self,
        pieces: &[IntersectionCurve],
        through: &Curve,
        ends: [Point3; 2],
        mid: Point3,
    ) -> Result<Option<(Curve, Option<Taken>)>, LocalError> {
        if !matches!(through, Curve::Nurbs(_)) || closure(through, self.tol).is_some() {
            return Ok(None);
        }
        let Some((joint, dev)) = self.across_joint(pieces, ends)? else {
            return Ok(None);
        };
        let Some(whole) = closure(&joint, self.tol) else {
            return Ok(None);
        };
        let at = |w: &mut Self, c: &Curve, p: Point3| -> Result<f64, LocalError> {
            Ok(w.feet.invert(c, p, None, w.budget, w.stop)?.foot().at)
        };
        let (a, b) = (at(self, through, ends[0])?, at(self, through, ends[1])?);
        let in_mid = through.point(0.5 * (a + b));
        // the ends and the through arc's middle on the loop; the other arc is the one of the
        // two between the ends that does not hold that middle
        let len = whole.length();
        let on = |t: f64| (t - whole.min()).rem_euclid(len);
        let (s0, s1, s) = (
            on(at(self, &joint, ends[0])?),
            on(at(self, &joint, ends[1])?),
            on(at(self, &joint, in_mid)?),
        );
        let (lo, hi) = (s0.min(s1), s0.max(s1));
        let out = if lo <= s && s <= hi {
            hi + 0.5 * (len - (hi - lo))
        } else {
            0.5 * (lo + hi)
        };
        let out_mid = joint.point(whole.min() + out.rem_euclid(len));
        let arc = ends.iter().all(|&p| out_mid.distance(p) > self.tol);
        Ok((arc && out_mid.distance(mid) < in_mid.distance(mid)).then_some((joint, dev)))
    }

    /// [`ReplaceRefusal::SeamPassed`] or [`ReplaceRefusal::EndsPassed`] where an arc of the
    /// new `edges` had its ends pass each other, else `None`.
    ///
    /// [`Self::edge`] runs a periodic curve on from the new start to the next turn of its
    /// end, so an arc whose ends passed is given the rest of the turn there. Each end's
    /// move is read here on the new curve, from the foot of its old place, as less than
    /// half a turn either way: the arc's signed new run is its old run plus the end's move
    /// less the start's, and an arc whose signed run is negative had its ends pass. A circle
    /// arc's signed length (its run times the radius) decides whether a passed seam explains
    /// it ([`passed_seam`]).
    pub(crate) fn passed_ends(
        &mut self,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<Option<ReplaceRefusal>, LocalError> {
        Ok(self.signed_runs(edges)?.refusal(self.body, self.res))
    }

    /// The signed new run of open edge `e` on its new `curve`, of period `per`, whose new ends
    /// are at the parameters `now` ([`Work::passed_ends`]), and whether the way of both ends is
    /// known, whole turns too ([`turned_arc`]).
    fn signed_run(
        &mut self,
        e: EdgeId,
        (curve, per): (&Curve, f64),
        now: [f64; 2],
    ) -> Result<(f64, bool), LocalError> {
        let half = |d: f64| {
            let d = d.rem_euclid(per);
            if d > 0.5 * per { d - per } else { d }
        };
        // The way each end went, where that is known, in whole turns too.
        if matches!(curve, Curve::Circle(_))
            && let Some([was, run]) = self.run_round(e, now.map(|t| curve.point(t)))?
            && was != 0.0
        {
            let run = run * was.signum();
            // the ends' places tell it but for whole turns
            let ends = (now[1] - now[0]).rem_euclid(per);
            return Ok((ends + ((run - ends) / per).round() * per, true));
        }
        let [v0, v1] = self.body.edge(e).ok_or_else(|| absent(e.into()))?.ends();
        let mut foot = |v: VertexId| -> Result<f64, LocalError> {
            let p = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            Ok(self
                .feet
                .invert(curve, p, None, self.budget, self.stop)?
                .foot()
                .at)
        };
        let s0 = foot(v0)?;
        let s1 = s0 + (foot(v1)? - s0).rem_euclid(per);
        let run = (s1 - s0) + half(now[1] - s1) - half(now[0] - s0);
        Ok((run, false))
    }

    /// The signed new run of each open arc of the new `edges` on a periodic curve, and the
    /// arcs whose ends passed each other ([`Work::passed_ends`]).
    // perf: two feet per open periodic edge of a replacement (closed form on a circle or
    // ellipse), on every replacement; PF1747.
    fn signed_runs(
        &mut self,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<SignedRuns, LocalError> {
        let body = self.body;
        let mut runs = SignedRuns::default();
        // the arcs whose ends' ways are known, with the period of each
        let mut told = BTreeMap::new();
        for (&e, (curve, ivl)) in edges {
            let Some(per) = curve.domain().period() else {
                continue;
            };
            let [v0, v1] = body.edge(e).ok_or_else(|| absent(e.into()))?.ends();
            if v0 == v1 {
                continue;
            }
            let (run, known) = self.signed_run(e, (curve, per), [ivl.min(), ivl.max()])?;
            if known {
                told.insert(e, (run, per));
            }
            let speed = curve.jet::<1>(ivl.min(), Approach::Above).d[0].length();
            runs.open.insert(e, (run, speed));
            if let Curve::Circle(c) = curve {
                runs.circles.insert(e, (run * c.radius().mm(), *c));
            }
        }
        for (e, run) in self.beside_seams(&told, &runs.circles)? {
            if let Some((r, _)) = runs.open.get_mut(&e) {
                *r = run;
            }
            if let Some((length, c)) = runs.circles.get_mut(&e) {
                *length = run * c.radius().mm();
            }
        }
        for (e, (run, _)) in &runs.open {
            // an arc known to go more than once round laps itself
            if *run < 0.0 || told.get(e).is_some_and(|(_, per)| run > per) {
                runs.passed.push(*e);
            }
        }
        Ok(runs)
    }

    /// Whether an edge of faces `faces` and ends `ends` may run the other way when its new
    /// ends come in the other order ([`Work::inverts`]): in an inward shell that opens faces,
    /// an edge between two plane faces, one of them beside an open face, not closed on
    /// itself, both of whose ends are cuts.
    /// Plane faces only: the faces turned inside out with it are rebuilt on planes alone
    /// (`crate::resolve_plane_loops_crossing_themselves`); on a curved face the gap is
    /// refused as before, for the routes after it.
    fn inverted(&self, faces: &[FaceId], [v0, v1]: [VertexId; 2]) -> bool {
        self.inverts
            && v0 != v1
            && matches!(faces, &[a, b] if a != b)
            && self.cut.contains(&v0)
            && self.cut.contains(&v1)
            && faces
                .iter()
                .all(|&f| matches!(self.surface(f), Some(Surface::Plane(_))))
            && faces.iter().any(|&f| self.bounds_open(f))
    }

    /// Whether edge `e` is a wall's seam from a flat face to an edge the wall shares with another
    /// wall on that face, for a caller that cuts breakouts ([`crate::crossing::broken_out`]). When
    /// its ends come in the other order the edge between the walls has gone past the flat face
    /// there: either it crosses that face, and the seam lies in the stretch of the wall that goes,
    /// or it lies past it whole, and the caller refuses the seam left over.
    fn seam_passes(&mut self, e: EdgeId) -> Result<bool, LocalError> {
        if self.moves.passed.is_none() {
            return Ok(false);
        }
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let mut sides = edge.fins().map(|x| x.face);
        let (Some(wall), Some(same), None) = (sides.next(), sides.next(), sides.next()) else {
            return Ok(false);
        };
        if wall != same {
            return Ok(false);
        }
        // The faces across the wall at each end.
        let mut across: [BTreeSet<FaceId>; 2] = Default::default();
        for (found, v) in across.iter_mut().zip([edge.start(), edge.end()]) {
            for x in v.edges() {
                Meter::new(self.budget, self.stop).spend(1)?;
                if x.fins().any(|fin| fin.face == wall) {
                    found.extend(x.fins().map(|fin| fin.face).filter(|&g| g != wall));
                }
            }
        }
        for [flat, other] in [[0, 1], [1, 0]] {
            let (Some(flats), Some(others)) = (across.get(flat), across.get(other)) else {
                continue;
            };
            for &p in flats {
                if !matches!(self.surface(p), Some(Surface::Plane(_))) {
                    continue;
                }
                for &o in others.iter().filter(|&&o| o != p) {
                    let Some(o) = self.body.face(o) else {
                        continue;
                    };
                    for u in o.uses() {
                        Meter::new(self.budget, self.stop).spend(1)?;
                        if u.edge().fins().any(|fin| fin.face == p) {
                            return Ok(true);
                        }
                    }
                }
            }
        }
        Ok(false)
    }

    /// Whether face `f` shares an edge with an open face of the shell: the faces turned
    /// inside out beside a turned edge are rebuilt only as the cavity's floor under an
    /// opening (`crate::resolve_plane_loops_crossing_themselves`, the pin's
    /// `under_an_opening`); a turned edge with no opening beside it (a plate thinner than two
    /// walls under a post) is refused as before, for the routes after its gap.
    fn bounds_open(&self, f: FaceId) -> bool {
        self.body.face(f).is_some_and(|face| {
            face.loops().any(|l| {
                l.uses().any(|u| {
                    u.edge()
                        .fins()
                        .any(|fin| fin.face != f && self.open.contains(&fin.face))
                })
            })
        })
    }

    /// Whether edge `e`'s curve, a NURBS curve over a bounded domain (a traced section),
    /// lies farther than the section tolerance from one of its ends' new places in `vertices`:
    /// the edge runs past where its curve stops. The curve is the edge's own, or its `image`
    /// where the carry moved both its faces; its own, past its run, may miss only by
    /// [`PAST_RUN`] of it. A line runs on as its line and an analytic curve
    /// on its closed form ([`Self::edge`]). An end not moved stays on it, and so does one
    /// carried by the same map as its edge.
    fn falls_short(
        &mut self,
        e: EdgeId,
        image: Option<&Curve>,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<bool, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let geom = edge.geometry();
        let EdgeShape::Curve { curve, interval } = &geom.shape else {
            return Ok(false);
        };
        let curve = image.unwrap_or(curve);
        if !matches!(curve, Curve::Nurbs(_)) || curve.as_line().is_some() {
            return Ok(false);
        }
        for v in geom.ends {
            let Some(&p) = vertices.get(&v) else {
                continue;
            };
            if image.is_some() && self.carries_vertex(v)? {
                continue;
            }
            let found = self.feet.invert(curve, p, None, self.budget, self.stop)?;
            let foot = found.foot();
            // An edge's own curve is fitted along its run alone ([`Self::vertex`]).
            let past = image.is_none() && !within_run(curve, interval, foot.at);
            let reach = if past { PAST_RUN * self.tol } else { self.tol };
            if foot.distance > reach {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether another edge between the two `faces` of the closed edge `e` ends on `whole`, a loop of
    /// their section, once its vertices are where `vertices` puts them: the two edges became one (a
    /// leaning plane moved up till it clears the low side of a ring it cut in two circles, the outer one
    /// in pieces where the ring's seam crosses it), and the loop is not `e`'s alone. A vertex of `e` is
    /// passed over. Both faces are walked side by side, as far as the one with fewer edges goes: a unit
    /// a step, and for each place one more and what its search on `whole` costs. No place is asked
    /// twice, so the searches are not kept ([`Feet`] would be read from its start for each). At a
    /// capped vertex each edge ends in a place of its own.
    fn also_on(
        &mut self,
        e: EdgeId,
        faces: &[FaceId],
        whole: &Curve,
        vertices: &dyn Placed,
    ) -> Result<bool, LocalError> {
        let &[a, b] = faces else {
            return Ok(false);
        };
        let body = self.body;
        let face = |f: FaceId| body.face(f).ok_or_else(|| absent(f.into()));
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let own = edge.ends();
        // the vertex, with the edge where it is capped
        let mut seen: BTreeSet<(VertexId, Option<EdgeId>)> = BTreeSet::new();
        for (u, w) in face(a)?.uses().zip(face(b)?.uses()) {
            shared_corner::pay(self.budget, self.stop)?;
            for (edge, across) in [(u.edge(), b), (w.edge(), a)] {
                if edge.id() == e || !edge.fins().any(|n| n.face == across) {
                    continue;
                }
                for v in edge.ends() {
                    let ends = self.sampled.as_ref().map(|s| &s.ends);
                    let capped = ends.and_then(|ends| ends.get(&(edge.id(), v)).copied());
                    if own.contains(&v) || !seen.insert((v, capped.map(|_| edge.id()))) {
                        continue;
                    }
                    let at = capped
                        .or_else(|| vertices.place(v))
                        .or_else(|| Some(body.vertex(v)?.point()))
                        .ok_or_else(|| absent(v.into()))?;
                    shared_corner::pay(self.budget, self.stop)?;
                    match whole.invert_within(at, None, self.budget, self.stop) {
                        Ok(i) if i.foot().distance <= self.tol => return Ok(true),
                        Err(e @ (CurveError::Stopped | CurveError::Exhausted(_))) => {
                            return Err(e.into());
                        }
                        Ok(_) | Err(_) => {}
                    }
                }
            }
        }
        Ok(false)
    }

    /// The new curve and interval of edge `e`.
    pub(crate) fn edge(
        &mut self,
        e: EdgeId,
        new: Option<&NewCurve>,
        vertices: &dyn Placed,
    ) -> Result<(Curve, Extent1d), LocalError> {
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let geom = edge.geometry();
        let EdgeShape::Curve {
            curve: old,
            interval: old_ivl,
        } = &geom.shape
        else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let [v0, v1] = geom.ends;
        let capped = self.sampled.as_ref().map(|s| &s.ends);
        let place = |v: VertexId| -> Result<Point3, LocalError> {
            if let Some(&p) = capped.and_then(|c| c.get(&(e, v))) {
                return Ok(p);
            }
            match vertices.place(v) {
                Some(p) => Ok(p),
                None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
            }
        };
        let (mut p0, mut p1) = (place(v0)?, place(v1)?);
        // A saddle-ended edge's end, where its section leaves the knee (`saddle_ended`).
        let mut cut = None;
        let faces = self.around(e)?;
        let closed = v0 == v1;
        let (mut curve, mut may_turn) = match new {
            // A NURBS line runs on as its line, by the same parameter (a face moved past its
            // end, as in [`Self::vertex`]).
            None => (
                old.as_line().map_or_else(|| old.clone(), Curve::Line),
                false,
            ),
            Some(NewCurve::Seam(c)) => (c.clone(), true),
            // Both ends where the map takes them: the image as it is. Otherwise its run is kept
            // (the map's shift is increasing) and its interval met at the new ends: also at the
            // end of a seam that goes on to another edge ([`seam_end`]), though the map moves
            // every face round its old one.
            Some(NewCurve::Carried(c, ivl)) => {
                let by_map = |w: &Self, v: VertexId| -> Result<bool, LocalError> {
                    let (Some(carry), Some(now)) = (&w.carry, vertices.place(v)) else {
                        return Ok(false);
                    };
                    let was = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                    Ok(carry.map.apply(was).distance(now) <= w.tol && w.carries_vertex(v)?)
                };
                if by_map(self, v0)? && by_map(self, v1)? {
                    return Ok((c.clone(), *ivl));
                }
                (c.clone(), false)
            }
            Some(NewCurve::Given(c)) => (c.clone(), false),
            Some(NewCurve::Coincident) => {
                return Err(gap(faces, GapCause::NoCurve { edge: e }).into());
            }
            Some(c @ (NewCurve::Pieces(..) | NewCurve::Kept(_))) => {
                let (ps, only_points) = match c {
                    NewCurve::Pieces(_, o) => (c.picks(), *o),
                    NewCurve::Kept(k) => (c.picks(), k.only_points()),
                    _ => (None, false),
                };
                let ps = ps.ok_or_else(|| {
                    LocalError::from(gap(faces.clone(), GapCause::NoCurve { edge: e }))
                })?;
                // The first piece through both ends, a certified one before a loose one; a
                // loose one is refused there, never passed over for another (row PF2487). A
                // joint or a saddle's end is made of certified pieces alone.
                // A piece through both ends that runs the other arc between them, and goes on
                // in other pieces at both its ends, is no candidate (row PF4887, the pin's
                // `goes_on_at_both_ends` and `runs_the_other_arc`, #33543): a closed section
                // cut by a surface's seam, whose edge's own arc crosses the seam and lies on
                // no one piece.
                // An end placed on an unchanged edge's recorded run lies within that edge's
                // accuracy of a section of the crossed face with a face the edge bounds
                // (row PF6282, [`Riding`]): such a section, where none passes within the
                // tolerance of both ends, is read at that reach, refused where two pieces fit.
                let reach = [v0, v1].map(|v| {
                    let own = capped.is_some_and(|c| c.contains_key(&(e, v)));
                    Riding::section_reach(self.riding.get(&v), &faces, own, self.tol)
                });
                let tol = self.tol;
                let one_ball = self.on_one_ball(&faces)?;
                let through = ps.try_pick(e, |all| {
                    let mut fits = |pc: &IntersectionCurve, r: [f64; 2]| {
                        let mut feet = [0.0; 2];
                        for ((p, r), at) in [p0, p1].into_iter().zip(r).zip(&mut feet) {
                            let foot = self.feet.nearest(&pc.curve, p, self.budget, self.stop)?;
                            let Some(f) = foot.filter(|f| f.distance <= r) else {
                                return Ok(false);
                            };
                            *at = f.at;
                        }
                        Ok(
                            !(goes_on_at_both_ends(all, &pc.curve, OTHER_PIECE_END * tol)
                                && runs_the_other_arc(&pc.curve, feet, old, old_ivl)),
                        )
                    };
                    let no_curve = || gap(faces.clone(), GapCause::NoCurve { edge: e });
                    let Some(first) =
                        first_then_sole(all, reach, tol, &mut fits, || no_curve().into())?
                    else {
                        return Ok(None);
                    };
                    let Some(scaled) = one_ball else {
                        return Ok(Some(first.curve.clone()));
                    };
                    // Two walls that touch one ball meet in two conics, which cross at a bend's
                    // seam (row PF7485) and where a round's radius changes its slope (row
                    // PF12092): where both run through the ends, the one the old edge lies
                    // along. The section comes cut at the crossings, so a conic has several
                    // pieces, which may run either way; it is told by its plane, which the
                    // other's cuts. It is read whole: its run is met at the ends below.
                    let mut two: Vec<(&Curve, Vec3)> = Vec::new();
                    for pc in ps.certified() {
                        let frame = match &pc.curve {
                            Curve::Circle(c) => c.frame(),
                            Curve::Ellipse(c) => c.frame(),
                            Curve::Parabola(c) => c.frame(),
                            Curve::Hyperbola(c) => c.frame(),
                            _ => continue,
                        };
                        let n = frame.z().as_vec();
                        let other = |m: Vec3| m.cross(n).length() > 64.0 * f64::EPSILON;
                        if two.iter().all(|&(_, m)| other(m)) && fits(pc, [tol, tol])? {
                            two.push((&pc.curve, n));
                        }
                    }
                    if two.len() != 2 {
                        return Ok(Some(first.curve.clone()));
                    }
                    let nearer = nearer_ellipse((old, old_ivl), tol, |k, p| {
                        let Some((c, _)) = two.get(k) else {
                            return Ok(None);
                        };
                        let at = scaled.place(p);
                        let foot = self.feet.nearest(c, at, self.budget, self.stop)?;
                        Ok(foot.map(|f| f.distance))
                    })?;
                    match nearer.and_then(|k| two.get(k)) {
                        Some(&(c, _)) => Ok(Some(c.clone())),
                        None => Err(no_curve().into()),
                    }
                })?;
                let sure = ps.certified();
                // A section the surfaces' seams cut into pieces that close into one loop (two
                // rings crossing in a plate, row PF4927): the piece through both ends is one
                // of the loop's two arcs between them, the run across the cuts the other.
                let other = match through {
                    Some(pc) if !closed && sure.len() > 1 => {
                        self.other_arc_nearer(sure, &pc.curve, [p0, p1], old.point(old_ivl.mid()))?
                    }
                    // A closed edge's section that a surface's seam cuts (a leaning plane's across a
                    // ring's outer equator, issue 2828) is the loop joined from its pieces. Where the
                    // section branches, the first piece that goes on is taken: nothing here tells the
                    // ways apart.
                    Some(pc) if closed && sure.len() > 1 && !shut(&pc.curve, self.tol) => self
                        .across_joint(sure, [p0, p1])?
                        .filter(|(joint, _)| shut(joint, self.tol)),
                    _ => None,
                };
                let found = if let Some((joint, dev)) = other {
                    if let (Some(sampled), Some(dev)) = (self.sampled.as_mut(), dev) {
                        sampled.edges.insert(e, dev);
                    }
                    Some(joint)
                } else if let Some(pc) = through {
                    if let (Some(sampled), Curve::Nurbs(n)) = (self.sampled.as_mut(), &pc.curve)
                        && let Some(&(_, dev)) =
                            sampled.curves.iter().find(|(c, _)| Arc::ptr_eq(c, n))
                    {
                        sampled.edges.insert(e, dev);
                    }
                    if let Some(sampled) = self.sampled.as_mut()
                        && pc.near != Length::ZERO
                    {
                        sampled.touches.insert(e);
                    }
                    Some(pc.curve.clone())
                } else if let Some((joint, dev)) = self.across_joint(sure, [p0, p1])? {
                    if let (Some(sampled), Some(dev)) = (self.sampled.as_mut(), dev) {
                        sampled.edges.insert(e, dev);
                    }
                    Some(joint)
                } else if let Some((pc, k, miss, end)) = self.saddle_ended(e, sure, [p0, p1])? {
                    cut = Some((k, end));
                    // The miss is the end's, recorded on the vertex it misses (the pin raises
                    // a vertex for a vertex-edge gap); the curve, a traced section on both
                    // surfaces, keeps its own trace's record (research 98, ruling (i)).
                    let v = if k == 0 { v0 } else { v1 };
                    if let Some(sampled) = self.sampled.as_mut() {
                        // its trace's record: the sampled or decided one, else the certified
                        // crossing's certificate (`Sampled::proved`, row PF4296)
                        if let Curve::Nurbs(n) = &pc.curve
                            && let Some(&(_, dev)) = sampled
                                .curves
                                .iter()
                                .chain(&sampled.proved)
                                .find(|(c, _)| Arc::ptr_eq(c, n))
                        {
                            sampled.edges.insert(e, dev);
                        }
                        sampled.saddle.insert(e, (v, miss));
                    }
                    Some(pc.curve.clone())
                } else {
                    None
                };
                let Some(curve) = found else {
                    if closed && only_points {
                        return Err(ReplaceRefusal::ClosesBand { faces }.into());
                    }
                    if let Some(refused) = ps.loose(e) {
                        return Err(refused);
                    }
                    return Err(gap(faces, GapCause::NoCurve { edge: e }).into());
                };
                if closed
                    && matches!(curve, Curve::Nurbs(_))
                    && shut(&curve, self.tol)
                    && self.also_on(e, &faces, &curve, vertices)?
                {
                    return Err(ReplaceUnsupported::ClosedTraced { edge: e }.into());
                }
                // A tangent meet's piece is its edge's curve as a crossing's is: its vertices
                // were placed by a crossing where one was found (`vertex`).
                (curve, true)
            }
        };
        match cut {
            Some((0, end)) => p0 = end,
            Some((_, end)) => p1 = end,
            None => {}
        }
        // Decide before inversion so a reversed section is inverted only once.
        if closed
            && may_turn
            && let Some(same) = self.runs_round_cylinder(&faces, old, &curve)
        {
            if !same {
                curve = curve.reversed();
            }
            may_turn = false;
        }
        let mut t0 = self
            .feet
            .invert(&curve, p0, None, self.budget, self.stop)?
            .foot()
            .at;
        if may_turn {
            let old_dir = old.jet::<1>(old_ivl.min(), Approach::Above).d[0];
            let mut dir = curve.jet::<1>(t0, Approach::Above).d[0];
            let mut cos = dir.dot(old_dir) / (dir.length() * old_dir.length());
            // A closed circle or ellipse runs the same way round as the old one where it turns
            // the same way about its centre, read at each one's own start: wherever its start
            // now lies round it, and however far it moved (#32203: a bore's wall moved past
            // its radius puts the old start's foot on the far side of the new rim, where its
            // run is the other way).
            let round = if closed {
                circulation(old, old_ivl.min(), &curve, t0)
            } else {
                None
            };
            // A closed edge of another curve may start at another place round its curve than
            // it did (its face's seam put back at the period's start): its runs are compared
            // where the old one started.
            if round.is_none() && closed && cos < STARTS_ALIKE {
                let t = self
                    .feet
                    .invert(
                        &curve,
                        old.point(old_ivl.min()),
                        None,
                        self.budget,
                        self.stop,
                    )?
                    .foot()
                    .at;
                dir = curve.jet::<1>(t, Approach::Above).d[0];
                cos = dir.dot(old_dir) / (dir.length() * old_dir.length());
            }
            // An open edge between two faces that cross there keeps its side of them: its run
            // against `nA × nB` (the faces' new normals, oriented as the old ones) is the old
            // run's against the old normals' cross. This holds however far the edge turns as
            // its faces move (a lens's edge near its event turns past square to its old start,
            // PF2011), where comparing the runs alone does not.
            let by_faces = if closed {
                None
            } else {
                let at = (old_ivl.min(), old_dir);
                let same = self.run_against_faces((e, &faces), at, (p0, dir))?;
                if same.is_none() && matches!(faces[..], [a, b] if a != b) {
                    // The faces touch at the start (a round's wall where a ball blend on the
                    // round's end leaves it), or it is a cone's tip (a half cone's ruling,
                    // issue 3982): the same is read at the edge's end. Comparing the runs alone
                    // took the crossing on the far side there (row PF8456).
                    // perf: such an edge's end is inverted twice.
                    let t = self
                        .feet
                        .invert(&curve, p1, None, self.budget, self.stop)?
                        .foot()
                        .at;
                    let ran = old.jet::<1>(old_ivl.max(), Approach::Below).d[0];
                    let runs = curve.jet::<1>(t, Approach::Below).d[0];
                    let at = (old_ivl.max(), ran);
                    self.run_against_faces((e, &faces), at, (p1, runs))?
                } else {
                    same
                }
            };
            // A tangent ruling becomes an ellipse when its wall leans. At
            // the old contact meridian the tangent can point back along the
            // ruling. Leave that meridian toward the other end,
            // not along the rest of the ellipse through the opposite side.
            let leaves_tip = || {
                let [a, b] = faces.as_slice() else {
                    return None;
                };
                if closed || old.as_line().is_none() || !matches!(&curve, Curve::Ellipse(_)) {
                    return None;
                }
                let (c, round, wall) = match (self.surface(*a)?, self.surface(*b)?) {
                    (Surface::Cylinder(c), Surface::Plane(_)) => (c, *a, *b),
                    (Surface::Plane(_), Surface::Cylinder(c)) => (c, *b, *a),
                    _ => return None,
                };
                let (Surface::Cylinder(_), Surface::Plane(p)) =
                    (body.face(round)?.surface(), body.face(wall)?.surface())
                else {
                    return None;
                };
                let axis = c.frame().z().as_vec();
                if axis
                    .cross(old.point(old_ivl.max()) - old.point(old_ivl.min()))
                    .length()
                    > self.tol
                {
                    return None;
                }
                let across = *axis.cross(p.frame().z().as_vec()).normalized()?;
                let [start, end] = [p0, p1].map(|p| (p - c.frame().origin()).dot(across));
                let run = dir.dot(across);
                (start.abs() <= self.tol
                    && end.abs() > self.tol
                    && run.abs() > SQUARE * dir.length())
                .then_some(run * end > 0.)
            };
            let turn = if let Some(same) = by_faces.or(round).or_else(leaves_tip) {
                !same
            } else if closed || cos.abs() > SQUARE || !cos.is_finite() {
                dir.dot(old_dir) < 0.0
            } else {
                // Square to the old run (a tangent meet's circle leaves its vertex across
                // where the old edge ran): the run that keeps the old edge's side.
                let mid = old.point(old_ivl.mid());
                let reversed = curve.reversed();
                match curve.domain().period() {
                    Some(per) => {
                        let fwd = arc_mid(
                            &curve,
                            (p0, p1),
                            per,
                            &mut self.feet,
                            self.budget,
                            self.stop,
                        )?;
                        let back = arc_mid(
                            &reversed,
                            (p0, p1),
                            per,
                            &mut self.feet,
                            self.budget,
                            self.stop,
                        )?;
                        back.distance(mid) < fwd.distance(mid)
                    }
                    None => {
                        self.feet
                            .invert(&curve, p1, None, self.budget, self.stop)?
                            .foot()
                            .at
                            < t0
                    }
                }
            };
            if turn {
                curve = curve.reversed();
                t0 = self
                    .feet
                    .invert(&curve, p0, None, self.budget, self.stop)?
                    .foot()
                    .at;
            }
        }
        let period = curve.domain().period();
        if closed && period.is_none() {
            // A traced section that closes on the vertex, both its ends there, is one turn
            // as it is: its whole interval. A section the surfaces' seams cut short is not
            // (the shell's seam step turns them clear first, research 80 `SE1b`).
            let closes_at_vertex = |c: &Curve| match c.domain() {
                ParamDomain::Bounded(d)
                    if [d.min(), d.max()]
                        .iter()
                        .all(|&t| c.point(t).distance(p0) <= self.tol) =>
                {
                    Some(d)
                }
                _ => None,
            };
            if let Some(whole) = closes_at_vertex(&curve) {
                return Ok((curve, whole));
            }
            // A complete traced loop may start away from the edge's vertex.
            // Keep the vertex and the seam it bounds. Start the same oriented
            // section there, only if it closes and both new ends fit the vertex.
            let zone = self.res.zone().mm().min(self.tol);
            if let Some(again) = restart_at_vertex(&curve, t0, p0, zone, self.budget, self.stop)?
                && let Some(whole) = closes_at_vertex(&again)
            {
                return Ok((again, whole));
            }
            return Err(ReplaceUnsupported::ClosedTraced { edge: e }.into());
        }
        let t1 = match period {
            Some(per) if closed => t0 + per,
            Some(per) => {
                let t1 = self
                    .feet
                    .invert(&curve, p1, None, self.budget, self.stop)?
                    .foot()
                    .at;
                past(t1, t0, per)
            }
            None => {
                let t1 = self
                    .feet
                    .invert(&curve, p1, None, self.budget, self.stop)?
                    .foot()
                    .at;
                // A curve closed on a point with no period (a spoke run on round a continued
                // neighbour, `delete::run_on`, which set its direction; a traced section, its
                // direction decided above): an end at the closure is read at either end of the
                // domain (PF1236; scx-offset `a_half_torus_keeps_a_periodic_seam...`).
                let (start, mut end) = across_closure(&curve, t0, t1, self.tol);
                t0 = start;
                // An edge whose faces' new surfaces crossed over it, its end vertex's cut
                // before its start vertex's along the run kept: it runs the other way
                // ([`Work::inverts`], the pin's `trim_points_inverted` and
                // `replace_edge_curves_oriented` with `inverted`). Read only where the gap
                // would not close otherwise.
                if end < t0
                    && may_turn
                    && closure(&curve, self.tol).is_none()
                    && (self.inverted(&faces, [v0, v1])
                        || self.stays_an_edge(e, &faces, [v0, v1])?)
                {
                    self.inverted_edges.insert(e);
                    curve = curve.reversed();
                    t0 = self
                        .feet
                        .invert(&curve, p0, None, self.budget, self.stop)?
                        .foot()
                        .at;
                    end = self
                        .feet
                        .invert(&curve, p1, None, self.budget, self.stop)?
                        .foot()
                        .at;
                }
                // So does a seam both of whose ends lie past the face a hole breaks out of, of a wall
                // that moves or of one that stays.
                if end < t0 && closure(&curve, self.tol).is_none() && self.seam_passes(e)? {
                    curve = curve.reversed();
                    let mut at = |p| -> Result<f64, LocalError> {
                        let feet = &mut self.feet;
                        let read = feet.invert(&curve, p, None, self.budget, self.stop)?;
                        Ok(read.foot().at)
                    };
                    (t0, end) = (at(p0)?, at(p1)?);
                    if let Some(passed) = &mut self.moves.passed {
                        passed.insert(e);
                    }
                }
                // An open edge whose run goes on round a traced section's closure point, its
                // own arc across where the section starts (a pin's side moved in across a
                // ball, the section of the two closing on itself, row PF4887): no interval
                // of this curve gives it, only of the curve started again inside the other
                // arc (the pin's `trim_extended_edge_ends` `across_seam` and
                // `restarted_curves`, #29694). Where it cannot be started again, the gap
                // stands as before.
                if end < t0
                    && !closed
                    && let Some(d) = closure(&curve, self.tol)
                    && let Some(again) = restarted(&curve, 0.5 * (end + t0), self.tol)
                {
                    curve = again;
                    end += d.length();
                }
                end
            }
        };
        // An edge whose ends meet or cross has flipped: the gap does not close. Its ends
        // meet where they are one place, within the zone (the distance within which two
        // places are one; the Full check's vertex coincidence, `VerticesWithinCoincidence`),
        // not the section tolerance: an edge from one to two zones long has two ends, and
        // refusing it dropped an open shell's cavity column that wide (row PF3361). A straight
        // edge's span is the distance of its ends, so it is compared exactly (row PF3449), by
        // the predicate scx-check's `DegenerateEdge` uses: an edge the zone long to the last bit
        // is built where the check finds it a real edge and refused where it finds it
        // degenerate. Another curve's ends are compared as places: an arc's span is not where
        // its ends meet (an arc of most of a turn has ends one place apart and a span of its
        // diameter, `t_offset_inputs::lenses_on_a_torus_rim_shell_as_the_pin`).
        let zone = self.res.zone().mm();
        let ivl = match Extent1d::new(t0, t1) {
            Some(ivl) if t1 > t0 => ivl,
            _ => return Err(gap(faces, GapCause::EdgeVanishes { edge: e }).into()),
        };
        let met = match curve.as_line().and_then(|_| curve.exact_span(&ivl)) {
            Some(span) => span.within(zone),
            None => p0.distance(p1) <= zone,
        };
        if !closed && met {
            return Err(gap(faces, GapCause::EdgeVanishes { edge: e }).into());
        }
        Ok((curve, ivl))
    }
}

/// A bound, rounded outward, on how far `line` leaves the cone or cylinder `s` over its run
/// `[0, 1]`: from its origin to its origin plus its direction as stored, not to the point it was
/// drawn to. `None` where nothing is proved: another surface, a line whose end is not proved off
/// the apex on `s`'s own nappe, or a number out of range.
///
/// At the fraction `t` let `R` be the line's distance from the axis, `L` the surface's radius at
/// that height by its stored radius and slope, and `C = (1 - t) a + t b` between the ends' own
/// distances `a` and `b`. `L` and `C` are linear, so `|L - C|` is at most the larger of the ends'
/// residuals `|L - a|` and `|L - b|`: an end stands off the surface by what its coordinates were
/// rounded to, micrometres' fractions far from the origin. With `d` the angle between the ends
/// about the axis, `C^2 - R^2 = 2 t (1 - t) a b (1 - cos d)`, where `t (1 - t) / C` is at most
/// `1 / (sqrt a + sqrt b)^2` (at `sqrt a / (sqrt a + sqrt b)`, halfway on a cylinder alone) and
/// `R >= C cos(d / 2)`, as `4 t (1 - t) a b <= C^2`: that is the sag `C - R`.
///
/// The two together bound `|L - R|`, radially. `L` is positive at both ends and so between them:
/// the foot of a point of the line on the generator beside it, at the radius
/// `R sin^2 h + L cos^2 h` for the half-angle `h`, is on the nappe, and the distance is the
/// radial one times `cos h`.
fn chord_leaves(s: &Surface, line: &Line) -> Option<f64> {
    let (frame, radius, slope) = match s {
        // The radius grows by the slope along the cone's own axis, the frame's z in its sense.
        Surface::Cone(c) => (c.frame(), c.radius().mm(), c.slope() * c.sense().sign()),
        Surface::Cylinder(c) => (c.frame(), c.radius().mm(), 0.0),
        _ => return None,
    };
    let iv = Ivl::from;
    let (from, at) = (line.origin(), frame.origin());
    let start = Vec3 {
        x: Ivl::difference(from.x, at.x),
        y: Ivl::difference(from.y, at.y),
        z: Ivl::difference(from.z, at.z),
    };
    let axes = [frame.x(), frame.y(), frame.z()].map(|v| v.as_vec().map(iv));
    // For each end its distance from the axis, its direction about it, how far it stands off the
    // surface radially, and its distance from the frame's origin.
    let end = |w: Vec3<Ivl>| {
        let [x, y, z] = axes.map(|axis| w.dot(axis));
        let r = (x.square() + y.square()).sqrt();
        let law = iv(radius) + iv(slope) * z;
        (r.is_positive() && law.is_positive()).then(|| {
            let reach = (w.x.square() + w.y.square() + w.z.square()).sqrt();
            (r, [x / r, y / r], (law - r).mag(), reach.hi)
        })
    };
    let (a, u, off_a, reach_a) = end(start)?;
    let (b, v, off_b, reach_b) = end(start + line.direction().map(iv))?;
    // 2 (1 - cos d), and the least cos(d / 2)
    let ([ux, uy], [vx, vy]) = (u, v);
    let apart = (ux - vx).square() + (uy - vy).square();
    let half = (iv(1.0) - iv(0.25) * apart).sqrt().lo.max(0.0);
    let sag = apart * a * b / ((a.sqrt() + b.sqrt()).square() * (iv(1.0) + iv(half)));
    // The frame's axes are square and of unit length to a few roundings.
    let axes_off = iv(16.0 * f64::EPSILON * (1.0 + slope.abs())) * iv(reach_a.max(reach_b));
    let radial = sag + iv(off_a.max(off_b)) + axes_off;
    let off = (radial / (iv(1.0) + iv(slope).square()).sqrt()).hi;
    off.is_finite().then_some(off)
}

/// The domain ends of `c` when they meet within `tol` and the domain is no period: a curve
/// closed on a point (a NURBS circle traced whole), where that point has two parameters.
pub(crate) fn closure(c: &Curve, tol: f64) -> Option<Extent1d> {
    match c.domain() {
        ParamDomain::Bounded(d) if c.point(d.min()).distance(c.point(d.max())) <= tol => Some(d),
        _ => None,
    }
}

/// Whether `c` comes back to where it starts, by its period or on a point.
fn shut(c: &Curve, tol: f64) -> bool {
    c.domain().period().is_some() || closure(c, tol).is_some()
}

/// How many section tolerances apart the end of one piece of a section and an end of another
/// may be and still be one place (the pin's `10.0 * this_approx_tol_3d` in
/// `goes_on_at_both_ends`).
const OTHER_PIECE_END: f64 = 10.0;

/// Whether each end of `curve`, one of the pieces `all` a section was found in, is an end of
/// another of them too, within `near` (the pin's `goes_on_at_both_ends`,
/// `offset_geometry_creation.rs`, #33543). A curve with no ends (a period) or a section of one
/// piece does not.
fn goes_on_at_both_ends(all: &[IntersectionCurve], curve: &Curve, near: f64) -> bool {
    let ends = |c: &Curve| match c.domain() {
        ParamDomain::Bounded(d) => Some([c.point(d.min()), c.point(d.max())]),
        _ => None,
    };
    let Some(mine) = ends(curve) else {
        return false;
    };
    all.len() >= 2
        && mine.iter().all(|&p| {
            all.iter()
                .filter(|pc| pc.curve != *curve)
                .filter_map(|pc| ends(&pc.curve))
                .any(|q| q.iter().any(|&q| q.distance(p) <= near))
        })
}

/// Whether the piece of `curve` between `feet`, the feet of an open edge's start and end
/// vertices, is the other of the two arcs they bound: going from the first to the second it
/// leaves the one and reaches the other against the old edge `old` over `old_ivl`, unless it
/// runs against the old edge in its middle too (trim points that passed one another, the
/// pin's `trim_points_inverted`, which is not meant here). The pin's `runs_the_other_arc`
/// (`offset_geometry_creation.rs`, #33543), on scx's edge, which runs along its own curve.
fn runs_the_other_arc(curve: &Curve, feet: [f64; 2], old: &Curve, old_ivl: &Extent1d) -> bool {
    let forward = feet[0] < feet[1];
    for (i, t) in feet.into_iter().enumerate() {
        let (at, side) = if i == 0 {
            (old_ivl.min(), Approach::Above)
        } else {
            (old_ivl.max(), Approach::Below)
        };
        let base = old.jet::<1>(at, side).d[0];
        let from_left = (i == 0) != forward;
        let tangent = curve
            .jet::<1>(
                t,
                if from_left {
                    Approach::Below
                } else {
                    Approach::Above
                },
            )
            .d[0];
        if (tangent.dot(base) >= 0.0) == forward {
            return false;
        }
    }
    // the pin's `trim_points_inverted`: the run against the old edge at their middles
    if feet[0] == feet[1] {
        return true;
    }
    let base = old.jet::<1>(old_ivl.mid(), Approach::Above).d[0];
    let mid = curve.jet::<1>(0.5 * (feet[0] + feet[1]), Approach::Above).d[0];
    (feet[1] - feet[0]) * mid.dot(base) >= 0.0
}

/// NURBS curve `c`, closed on a point ([`closure`] within `gap`), started again at `start`
/// inside its domain: its piece from `start` to the domain's end, then its piece from the
/// domain's start to `start`, joined where the curve closes, on the domain `[start, start +
/// L]` (`L` the domain's length), so a parameter after `start` stays and one before it is
/// `L` on. The pin's `restarted_curves` (`offset_geometry_creation.rs`, #29694), which
/// joins the trimmed pieces the same way and takes no curve whose joined interval is not
/// that one. `None` for another curve, a `start` not strictly inside the domain, or a
/// piece that does not trim or join.
pub(crate) fn restarted(c: &Curve, start: f64, gap: f64) -> Option<Curve> {
    let free = &mut |_| Ok::<(), core::convert::Infallible>(());
    restarted_paid(c, start, gap, free).unwrap_or_else(|e| match e {})
}

/// [`restarted`], each of its two trims and the join told to `pay` before it is made: the control
/// points once for every knot it may insert and once for the copy.
fn restarted_paid<E>(
    c: &Curve,
    start: f64,
    gap: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<Curve>, E> {
    let (Curve::Nurbs(n), ParamDomain::Bounded(d)) = (c, c.domain()) else {
        return Ok(None);
    };
    if !(d.min() < start && start < d.max()) {
        return Ok(None);
    }
    let units = (n.points().len() as u64).saturating_mul(n.degree() as u64 + 1);
    let mut piece = |from: f64, to: f64| {
        pay(units)?;
        Ok(Extent1d::new(from, to).and_then(|run| n.trimmed(run).ok()))
    };
    let Some(after) = piece(start, d.max())? else {
        return Ok(None);
    };
    let Some(before) = piece(d.min(), start)? else {
        return Ok(None);
    };
    pay(units)?;
    let Ok(joined) = after.joined(&before, gap) else {
        return Ok(None);
    };
    let got = joined.domain();
    // the pin's `EFF_ZERO * (1 + max_dimension)` of the curve's interval
    let same = scx_num::math::EFF_ZERO * (1.0 + d.max_dimension());
    let on = (got.min() - start).abs() <= same && (got.max() - (start + d.length())).abs() <= same;
    Ok(on.then(|| Curve::Nurbs(Arc::new(joined))))
}

/// Cutting a traced loop a rounding error off an existing knot can
/// leave indistinguishable end poles. Prefer an adjacent knot only
/// when the entire intervening arc is within the vertex zone. A
/// nearby point on another part of the loop is not such a knot.
///
/// A section that nearly touches itself passes the vertex twice, and which of the two places
/// the edge starts at would be a guess. So the loop must be proved to come within two zones of
/// the vertex on one run alone ([`one_visit`]), which `t`, proved within them, is then on.
fn restart_at_vertex(
    curve: &Curve,
    t: f64,
    vertex: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve>, LocalError> {
    let Curve::Nurbs(n) = curve else {
        return Ok(None);
    };
    let d = n.domain();
    if curve.point(d.min()) != curve.point(d.max()) || curve.point(t).distance(vertex) > zone {
        return Ok(None);
    }
    let within = |a: f64, b: f64, far: f64| {
        let r = curve.enclose_over(a, b) - vertex.map(Ivl::from);
        (r.x.square() + r.y.square() + r.z.square()).hi <= Ivl::from(far).square().lo
    };
    let near = 2.0 * zone;
    if !within(t, t, near) || !one_visit::comes_by_once(n, vertex, near, budget, stop)? {
        return Ok(None);
    }
    let knots = n.knots();
    let i = knots.partition_point(|&k| k < t);
    let start = [i.saturating_sub(1), i]
        .into_iter()
        .filter_map(|j| knots.get(j).copied())
        .filter(|&k| k == t || within(k.min(t), k.max(t), zone))
        .min_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()))
        .unwrap_or(t);
    Ok(restarted(curve, start, zone))
}

/// The run of `c` from `t0` on to `t1`, read across [`closure`]: where `t1` does not come after
/// `t0` and the curve closes on a point, a start at that point is taken at the domain's low end
/// and an end there at its high end, so a foot that landed on the other end does not turn the
/// run into the rest of the curve or into none. Otherwise the parameters as given.
pub(crate) fn across_closure(c: &Curve, t0: f64, t1: f64, tol: f64) -> (f64, f64) {
    let Some(d) = closure(c, tol).filter(|_| t1 <= t0) else {
        return (t0, t1);
    };
    let shut = c.point(d.min());
    let at = |t: f64| c.point(t).distance(shut) <= tol;
    (
        if at(t0) { d.min() } else { t0 },
        if at(t1) { d.max() } else { t1 },
    )
}

/// The run of `c` between `a` and `b`, the feet of a run's two ends, that holds `m`, the foot
/// of a point inside it, read across [`closure`]: where `m` is not between them and the curve
/// closes on a point, the end at that point is taken at the domain's other end; where the
/// curve is periodic (a circle, an ellipse), the run on from the higher to the lower a period
/// on, which holds `m` (a foot that lands at the period's start, 0 for 2 pi, otherwise turns
/// the run into the rest of the turn). Otherwise the run from the lower to the higher.
pub(crate) fn run_holding(c: &Curve, a: f64, b: f64, m: f64, tol: f64) -> (f64, f64) {
    let (lo, hi) = (a.min(b), a.max(b));
    if let Some(per) = c.domain().period()
        && (m < lo || m > hi)
    {
        return if m > hi {
            (hi, lo + per)
        } else {
            (hi - per, lo)
        };
    }
    let Some(d) = closure(c, tol).filter(|_| m < lo || m > hi) else {
        return (lo, hi);
    };
    let shut = c.point(d.min());
    let at = |t: f64| c.point(t).distance(shut) <= tol;
    if m > hi && at(lo) {
        (hi, d.max())
    } else if m < lo && at(hi) {
        (d.min(), lo)
    } else {
        (lo, hi)
    }
}

/// The share of the approximation tolerance a traced section is asked for. The field path
/// places its chords' sag within half of what it is asked, and its bound on the NURBS side
/// is a few times the sag (a Bezier top's came to 2x the ask): asked the whole tolerance it
/// certified 1e-5 against a bar of 5e-6, asked a quarter it is within the bar.
const TRACE_ASK: f64 = 0.25;

/// The points a face's side is read at ([`faces_alike`]): its vertices, then its edges'
/// middles. A vertex at a collapsed edge is a pole of the face's surface, and of the surface
/// that replaces it: a normal read there is `S_u x S_v` with one partial at rounding size, so
/// its direction is noise and may point either way (shell-review-1 F1: a revolved nose whose
/// offset pole stands a cut's gap off the axis). Such a vertex is skipped. A face whose every
/// vertex is a pole (one face revolved from the axis back to it, row PF3015) is decided at
/// its edges' middles. A middle is made only where no point before it decided.
pub(crate) fn side_points(face: Face<'_>) -> impl Iterator<Item = (Point3, Point2)> + '_ {
    let collapsed = |e: &EdgeShape| matches!(e, EdgeShape::Collapsed);
    let corners = face
        .uses()
        .filter(move |u| {
            !collapsed(&u.edge().geometry().shape) && !collapsed(&u.prev().edge().geometry().shape)
        })
        .map(|u| (u.start().point(), u.start_uv()));
    let middles = face
        .uses()
        .filter_map(|u| match &u.edge().geometry().shape {
            EdgeShape::Curve { curve, interval } => {
                let t = interval.mid();
                Some((curve.point(t), u.uv_at(t)))
            }
            EdgeShape::Collapsed => None,
        });
    corners.chain(middles)
}

/// The face's inner point ([`Face::inner_point`]) and its uv.
pub(crate) fn inner_place(face: Face<'_>) -> Option<(Point3, Point2)> {
    let uv = face.inner_uv()?;
    Some((face.surface().point(uv), uv))
}

/// Whether surface `new`, a face's new surface, faces the way its old surface `old` does:
/// `Some(true)` the same way, `Some(false)` against, `None` where neither sense follows the
/// face. On cylinders, spheres and tori the sense says whether
/// the normal points away from or toward the axis, centre or tube centre. Compare senses
/// directly: after a move an old vertex can project onto the opposite side of the new
/// surface, even on a fillet that stays tangent to both supports.
/// Any other pair is read at the first of the face's points `points` (its
/// vertices, then any others the caller adds, each with its uv on `old`) where both have a normal,
/// alike or against by more than [`SQUARE`]. A point where the new surface stands square to the old one says nothing: a
/// round's plane does along its rail on the wall, and not at its other edge (row PF11200). `None`
/// where no point tells. Within `zone`, the zone of the face's body, a point and its
/// foot are one place.
///
/// Two readings are not taken. Where a surface closes on itself at an angle (a drop's tip), a
/// point on the closing line has two normals, and it is passed over ([`creased`]). Where `new`
/// ends on the point, that end may belong to a margin folded back to it, as PF4403's do, and
/// any number of such points may agree and be wrong: they say nothing. Where they leave no other
/// point to decide, `inside` is read, a point known to lie inside the face
/// ([`Face::inner_point`]); where that is missing or has no foot along its normal either, the
/// answer is `None`. A foot at a pole of `new` says nothing either ([`at_pole`]).
/// The replacement turns the new surface by the answer
/// (`Work::orient`), and the seam step reads the new surface's material side by it
/// ([`crate::seams`]).
pub(crate) fn faces_alike(
    old: &Surface,
    new: &Surface,
    points: impl IntoIterator<Item = (Point3, Point2)>,
    inside: impl FnOnce() -> Option<(Point3, Point2)>,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, LocalError> {
    match (old, new) {
        (Surface::Cylinder(a), Surface::Cylinder(b)) => return Ok(Some(a.sense() == b.sense())),
        (Surface::Sphere(a), Surface::Sphere(b)) => return Ok(Some(a.sense() == b.sense())),
        (Surface::Torus(a), Surface::Torus(b)) => return Ok(Some(a.sense() == b.sense())),
        _ => {}
    }
    let mut ended = false;
    for p in points {
        match side_at(old, new, p, zone, budget, stop)? {
            Reading::Side(Some(alike)) => return Ok(Some(alike)),
            Reading::Ended => ended = true,
            Reading::Side(None) | Reading::Nothing => {}
        }
    }
    let Some(p) = ended.then(inside).flatten() else {
        return Ok(None);
    };
    Ok(match side_at(old, new, p, zone, budget, stop)? {
        Reading::Side(alike) => alike,
        Reading::Ended | Reading::Nothing => None,
    })
}

/// What one point tells of a new surface's side ([`faces_alike`]).
enum Reading {
    /// Both normals were read: alike, against, or `None`, square to each other.
    Side(Option<bool>),
    /// The new surface ends on the point, within the zone, or in a pole at its foot.
    Ended,
    Nothing,
}

/// The reading at `p`, a point of the face, `uo` its uv on `old`.
fn side_at(
    old: &Surface,
    new: &Surface,
    (p, uo): (Point3, Point2),
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reading, LocalError> {
    let (on_old, inew) = (old.point(uo), new.invert(p, None, None, budget, stop)?);
    let fn_ = inew.foot();
    let un = fn_.at;
    let (Some(no), Some(nn)) = (old.normal(uo, SIDES), new.normal(un, SIDES)) else {
        return Ok(Reading::Nothing);
    };
    // a foot on an end of a surface's domain that the point stands off, not along the
    // normal there, is no foot along its normal: the normal says nothing of the side `p`
    // stands on (row PF4403: SolidCraft's 4d2be973f976, a barrel shelled inward, its
    // offset's margins running on past the rims and turning back, nearer the old rim's
    // vertex than the offset itself). `p` is a point of the face: within the zone of its place
    // on `old` it is on `old`, whatever way the rounding points.
    let sideways =
        |s: &Surface, at: Point2, foot: Point3, n| on_end(s, at) && off_normal(p, foot, n);
    if (on_old.distance(p) > zone.mm() && sideways(old, uo, on_old, no))
        || creased(old, uo, no, zone)
        || creased(new, un, nn, zone)
    {
        return Ok(Reading::Nothing);
    }
    if at_pole(new, un, fn_.point, zone, budget, stop)?
        || (fn_.is_on(zone) && ends_at(new, un, p, zone))
    {
        return Ok(Reading::Ended);
    }
    if sideways(new, un, fn_.point, nn) {
        return Ok(Reading::Nothing);
    }
    let d = no.as_vec().dot(nn.as_vec());
    Ok(Reading::Side((d.abs() > SQUARE).then_some(d > 0.0)))
}

/// Below this cosine the old and new normals, or an edge's old and new runs, are taken as
/// square to each other.
pub(crate) const SQUARE: f64 = 1.0e-3;

/// Whether `p` stands off `foot` other than along the unit normal `n` there.
fn off_normal(p: Point3, foot: Point3, n: scx_num::math::UnitVec3) -> bool {
    let off = p - foot;
    let d = off.length();
    d > 0.0 && n.as_vec().dot(off).abs() < (1.0 - SQUARE) * d
}

/// Whether `uv` lies on an end of `s`'s domain, in either direction that has one.
fn on_end(s: &Surface, uv: Point2) -> bool {
    let d = s.domain();
    let at = |p: ParamDomain, x: f64| match p {
        ParamDomain::Bounded(e) => x <= e.min() || x >= e.max(),
        ParamDomain::AtLeast { from, .. } => x <= from,
        ParamDomain::AtMost { to, .. } => x >= to,
        _ => false,
    };
    at(d.u, uv.x) || at(d.v, uv.y)
}

/// Whether `s` ends within `zone` of `p`, along either parameter line through `uv`: `p`'s foot
/// may then be the end itself or stand just short of it.
fn ends_at(s: &Surface, uv: Point2, p: Point3, zone: Length) -> bool {
    let ends = |p: ParamDomain| match p {
        ParamDomain::Bounded(e) => [Some(e.min()), Some(e.max())],
        ParamDomain::AtLeast { from, .. } => [Some(from), None],
        ParamDomain::AtMost { to, .. } => [Some(to), None],
        _ => [None, None],
    };
    let d = s.domain();
    let lines = ends(d.u)
        .into_iter()
        .flatten()
        .map(|u| Point2::new(u, uv.y));
    lines
        .chain(
            ends(d.v)
                .into_iter()
                .flatten()
                .map(|v| Point2::new(uv.x, v)),
        )
        .any(|end| s.point(end).distance(p) <= zone.mm())
}

/// Whether the foot `at`, at `uv` on `s`, stands within `zone` of a side of the net `s` that is one
/// point within `zone`: a pole. One partial is the size of a rounding there and its direction is noise.
/// (Row PF12326: a barrel's side moved in past its axis and cut there ends in a pole, the nearest
/// place to the old rim's vertex. 1e5 from the origin the normal read there pointed the other way.)
///
/// A side that cannot be read, its rounding not bounded, says nothing either: the foot counts as at a
/// pole, and another point decides.
///
/// perf: four points of the net; an end row that near is read, a unit for each control point
fn at_pole(
    s: &Surface,
    uv: Point2,
    at: Point3,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let Surface::Nurbs(n) = s else {
        return Ok(false);
    };
    let d = n.domain();
    for (side, end) in [
        (Boundary::UMin, Point2::new(d.x_min(), uv.y)),
        (Boundary::UMax, Point2::new(d.x_max(), uv.y)),
        (Boundary::VMin, Point2::new(uv.x, d.y_min())),
        (Boundary::VMax, Point2::new(uv.x, d.y_max())),
    ] {
        if s.point(end).distance(at) > zone.mm() {
            continue;
        }
        match n.boundary_collapsed_within(side, zone.mm(), budget, stop) {
            Ok(false) => {}
            Err(NurbsSurfaceError::Stopped(_)) => return Err(LocalError::Stopped),
            Err(NurbsSurfaceError::Exhausted(x)) => return Err(CurveError::Exhausted(x).into()),
            Ok(true) | Err(_) => return Ok(true),
        }
    }
    Ok(false)
}

/// Whether `s` closes on itself at an angle at `uv`, on an end of its domain with normal `n`:
/// the other end of that direction is the same place within `zone`, and its normal there is
/// another ([`CREASE`]).
fn creased(s: &Surface, uv: Point2, n: scx_num::math::UnitVec3, zone: Length) -> bool {
    let across = |p: ParamDomain, x: f64| match p {
        ParamDomain::Bounded(e) if x <= e.min() => Some(e.max()),
        ParamDomain::Bounded(e) if x >= e.max() => Some(e.min()),
        _ => None,
    };
    let d = s.domain();
    let here = s.point(uv);
    [
        across(d.u, uv.x).map(|u| Point2::new(u, uv.y)),
        across(d.v, uv.y).map(|v| Point2::new(uv.x, v)),
    ]
    .into_iter()
    .flatten()
    .any(|to| {
        s.point(to).distance(here) <= zone.mm()
            && s.normal(to, SIDES)
                .is_none_or(|m| m.as_vec().dot(n.as_vec()) < CREASE)
    })
}

/// Two normals of one place under this cosine are an angle, not one direction read twice.
const CREASE: f64 = 1.0 - SQUARE;

/// Above this cosine a closed edge's old and new runs at their starts are the same way round.
const STARTS_ALIKE: f64 = 0.9;

/// Whether the closed circle or ellipse `new` turns about its centre the way `old` does,
/// each read at its parameter `at_old` / `at_new`: the cross of the radius and the run,
/// which every point of a circle or an ellipse gives alike. `None` for another curve, or
/// where either cross vanishes or the two are near square.
fn circulation(old: &Curve, at_old: f64, new: &Curve, at_new: f64) -> Option<bool> {
    let centre = |c: &Curve| match c {
        Curve::Circle(x) => Some(x.frame().origin()),
        Curve::Ellipse(x) => Some(x.frame().origin()),
        _ => None,
    };
    let turn =
        |c: &Curve, t: f64, o: Point3| (c.point(t) - o).cross(c.jet::<1>(t, Approach::Above).d[0]);
    let (a, b) = (
        turn(old, at_old, centre(old)?),
        turn(new, at_new, centre(new)?),
    );
    // Planes near square to each other say nothing of the way round.
    let cos = a.dot(b) / (a.length() * b.length());
    (cos.is_finite() && cos.abs() > SQUARE).then_some(cos > 0.0)
}

/// How a curve meets a surface at a hit.
type HitContact = scx_surface::Contact;

const fn is_procedural(s: &Surface) -> bool {
    matches!(s, Surface::Procedural(_))
}

/// The middle of the run of periodic `c` from `p0` on to `p1`, within one period.
fn arc_mid(
    c: &Curve,
    (p0, p1): (Point3, Point3),
    per: f64,
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point3, LocalError> {
    let t0 = feet.invert(c, p0, None, budget, stop)?.foot().at;
    let t1 = past(feet.invert(c, p1, None, budget, stop)?.foot().at, t0, per);
    Ok(c.point(0.5 * (t0 + t1)))
}

/// The pole of net `new` on the side that is the pole at `p` (within `tol`) of net `old`:
/// `None` where either side is no point, or where two sides of `old` are at `p`.
fn net_pole(old: &Surface, new: &Surface, p: Point3, tol: f64) -> Option<Point3> {
    let at = |s: &Surface, side: Boundary| {
        let Surface::Nurbs(n) = s else { return None };
        let d = n.domain();
        s.collapsed_side(side).then(|| {
            s.point(match side {
                Boundary::UMin | Boundary::VMin => d.min(),
                Boundary::UMax => Point2::new(d.x_max(), d.y_min()),
                Boundary::VMax => Point2::new(d.x_min(), d.y_max()),
            })
        })
    };
    let mut sides = Boundary::ALL
        .into_iter()
        .filter(|&side| at(old, side).is_some_and(|q| q.distance(p) <= tol));
    let side = sides.next()?;
    sides.next().is_none().then(|| at(new, side))?
}

pub(crate) fn absent(entity: Entity) -> LocalError {
    LocalDefect::Absent(Absent { entity }).into()
}

pub(crate) fn gap(faces: Vec<FaceId>, cause: GapCause) -> ReplaceRefusal {
    ReplaceRefusal::GapDoesNotClose { faces, cause }
}

/// The sine two unit normals may differ by and still be one plane's, moved parallel to itself.
const SAME_DIRECTION: f64 = 64. * f64::EPSILON;

/// Whether unit `a` and `b` are parallel to rounding.
fn same_direction(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= SAME_DIRECTION
}

/// Parallel plane cuts of a circle have two branches on opposite sides
/// of a fixed diameter. At a transverse junction the nearer hit continues
/// the old branch, even past the trim. Preferring a far hit on the old
/// arc can put opposite ends of one ruling on different lines. A tangent
/// start has no preferred branch and keeps the ordinary trim rule.
///
/// So too a tilted cut of a `seam` (a circle with one face on both its
/// sides), while the old end stays on its side of the diameter as it
/// turns. An end that does not, or stands too near the diameter to tell,
/// keeps the ordinary trim rule.
fn continues_circle_cut(
    c: &Curve,
    seam: bool,
    was: Option<&Surface>,
    now: &Surface,
    old: Point3,
    tol: f64,
) -> bool {
    let (Curve::Circle(circle), Some(Surface::Plane(from)), Surface::Plane(to)) = (c, was, now)
    else {
        return false;
    };
    let n = from.frame().z().as_vec();
    let side = n.cross(circle.frame().z().as_vec());
    let radial = old - circle.frame().origin();
    let branch = radial.dot(side);
    if side.length() <= SAME_DIRECTION || branch.abs() <= tol * side.length() {
        return false;
    }
    let m = to.frame().z().as_vec();
    if same_direction(n, m) {
        return true;
    }
    if !seam {
        return false;
    }
    let next = m.cross(circle.frame().z().as_vec());
    // A seam is a chart cut, not the physical limit of the face. The two hits
    // stand a half chord either side of the diameter square to the chord, so
    // the hit on the old end's side of it is the nearer one, and, as long as
    // the end keeps its side while the chord turns, the one this end moves to,
    // even when only the other hit lies inside the old trim. With `half` the
    // half chord and `off` the old end's distance from the diameter, the far
    // hit is farther by at least `half * off / r` (the squares differ by
    // `4 * half * off`, the distances add up to at most `4 r`): past the
    // tolerance, nearness alone tells the two apart ([`Work::hit_contact`]).
    let aligned = side.dot(next);
    if next.length() <= SAME_DIRECTION || aligned.abs() <= SAME_DIRECTION {
        return false;
    }
    let r = circle.radius().mm();
    let turned = radial.dot(next);
    // the products are rounded by a few `EPSILON * r`: a margin past that
    if branch.abs() <= SAME_DIRECTION * r || turned.abs() <= SAME_DIRECTION * r {
        return false;
    }
    let off = turned.abs() / next.length();
    let depth = (to.frame().origin() - circle.frame().origin()).dot(m) / next.length();
    let half = (r * r - depth * depth).max(0.).sqrt();
    (turned * aligned > 0.) == (branch > 0.) && half * off > tol * r
}

/// The sphere face among `faces` where they are one sphere and one cylinder whose axis line
/// holds the sphere's centre within `tol` (the pin's `sphere_beside_cylinder`, solidcore#3480,
/// which asks it exactly of the new supports; an offset keeps both the centre and the axis
/// line, so the old ones answer alike); `None` for any other set.
fn sphere_beside_cylinder(body: &Brep, faces: &BTreeSet<FaceId>, tol: f64) -> Option<FaceId> {
    let (mut sphere, mut axis, mut more) = (None, None, false);
    for &f in faces {
        match body.face(f)?.surface() {
            Surface::Sphere(s) => {
                more |= sphere.is_some();
                sphere = Some((f, s.frame().origin()));
            }
            Surface::Cylinder(c) => {
                more |= axis.is_some();
                axis = Some(*c.frame());
            }
            _ => {}
        }
    }
    let ((face, centre), axis) = (sphere?, axis?);
    let off = centre - axis.origin();
    (!more && off.cross(axis.z().as_vec()).length() <= tol).then_some(face)
}

/// The piece whose curve passes nearest `p`; `None` for no pieces.
///
/// # Errors
///
/// Those of a piece's foot: one left unread could be the nearest.
fn nearest_piece(
    ps: &[IntersectionCurve],
    p: Point3,
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve>, LocalError> {
    nearest_piece_toward(ps, p, (&[], None, 0.0), feet, budget, stop)
}

/// The piece whose curve passes nearest `p`; pieces as near `p` as each other (within `tol`)
/// told apart by their nearness to each of `prefer` in turn, as [`Work::hit_contact`] tells
/// hits apart (row PF4827), so the pick never rests on the pieces' order. With `into`, pieces
/// that pass `p` on that side of a round's axis, if any, come before all others, and it
/// is refused where that is not told.
fn nearest_piece_toward(
    ps: &[IntersectionCurve],
    p: Point3,
    (prefer, into, tol): (&[Point3], Option<&beside::Side>, f64),
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve>, LocalError> {
    fn nearest<'a>(tied: &[(f64, &'a Curve)]) -> Option<(f64, &'a Curve)> {
        tied.iter().copied().min_by(|a, b| a.0.total_cmp(&b.0))
    }
    let mut foot = |c: &Curve, q: Point3, budget: &mut Budget| -> Result<_, LocalError> {
        let inv = feet.invert(c, q, None, budget, stop)?;
        let f = inv.foot();
        Ok((f.distance, f.at))
    };
    let mut near: Vec<(f64, f64, &Curve)> = Vec::with_capacity(ps.len());
    for pc in ps {
        let (d, t) = foot(&pc.curve, p, budget)?;
        near.push((d, t, &pc.curve));
    }
    if let Some(side) = into {
        let at: Vec<Point3> = near.iter().map(|&(_, t, c)| c.point(t)).collect();
        let mut on = beside::keep(&at, &[side], tol, budget, stop)?.into_iter();
        near.retain(|_| on.next().unwrap_or(true));
    }
    let mut tied: Vec<(f64, &Curve)> = near.into_iter().map(|(d, _, c)| (d, c)).collect();
    let Some(mut best) = nearest(&tied) else {
        return Ok(None);
    };
    for &q in prefer {
        if tied.len() < 2 {
            break;
        }
        let near = best.0;
        tied.retain(|&(d, _)| d <= near + tol);
        tied = tied
            .into_iter()
            .map(|(_, c)| Ok((foot(c, q, budget)?.0, c)))
            .collect::<Result<_, LocalError>>()?;
        let Some(next) = nearest(&tied) else {
            return Ok(None);
        };
        best = next;
    }
    Ok(Some(best.1.clone()))
}

/// A direction's working range over feet from `lo` to `hi`, grown by `m`.
pub(crate) fn range(d: ParamDomain, lo: f64, hi: f64, m: f64) -> Option<Extent1d> {
    match d {
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        ParamDomain::Bounded(e) => Some(e),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(from, (hi + m).max(from + m)),
        ParamDomain::AtMost { to, .. } => Extent1d::new((lo - m).min(to - m), to),
        ParamDomain::Unbounded => Extent1d::new(lo - m, hi + m),
    }
}

/// What a `u` of the surface `was` is multiplied by to be read on `now`. A cylinder's `u` is its
/// arc's length, so its turn grows with its radius: a face's box is read in the moved round's
/// turn (row PF9004: a slot's round end moved out from r 1.5 to 2.6 stood 3.1 past its own box at
/// its own corner). Only where both count from the same side of the axis and the same way round
/// does the ratio carry one to the other; 1 for any other pair.
fn turn_ratio(was: &Surface, now: &Surface) -> f64 {
    match (was, now) {
        (Surface::Cylinder(was), Surface::Cylinder(now))
            if was.sense() == now.sense()
                && was.frame().x() == now.frame().x()
                && was.frame().z() == now.frame().z()
                && was.radius() != now.radius() =>
        {
            now.radius().mm() / was.radius().mm()
        }
        _ => 1.0,
    }
}

/// How far `t` lies outside `[lo, hi]`, taken round `period` where the parameter repeats (the
/// nearest turn of `t` to the interval).
fn overrun(t: f64, (lo, hi): (f64, f64), period: Option<f64>) -> f64 {
    let past = |t: f64| (lo - t).max(t - hi).max(0.0);
    match period {
        Some(p) if p > 0.0 => {
            let t = lo + (t - lo).rem_euclid(p);
            past(t).min(past(t - p))
        }
        _ => past(t),
    }
}

/// Whether edge `e` of `body` is collapsed to a point (a pole).
fn is_collapsed(body: &Brep, e: EdgeId) -> Result<bool, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    Ok(matches!(edge.geometry().shape, EdgeShape::Collapsed))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod turn_ratio_tests {
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    use super::*;

    /// A round grown from r 1.5 to 2.6 on its own axes keeps each direction at the same share of
    /// its turn. One that counts from another side, or the other way, has no such ratio.
    #[test]
    fn a_grown_rounds_parameter_is_scaled_only_on_the_same_axes() {
        let round = |r: f64, x: Vec3, z: Vec3, sense: Sense| {
            let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(r), sense).unwrap())
        };
        let was = round(1.5, Vec3::X, Vec3::Z, Sense::Forward);
        let ratio = |now: Surface| turn_ratio(&was, &now);
        let same = ratio(round(2.6, Vec3::X, Vec3::Z, Sense::Forward));
        assert!((same - 2.6 / 1.5).abs() < 1e-15, "{same}");
        for other in [
            round(2.6, Vec3::Y, Vec3::Z, Sense::Forward),
            round(2.6, Vec3::X, -Vec3::Z, Sense::Forward),
            round(2.6, Vec3::X, Vec3::Z, Sense::Reversed),
            round(1.5, Vec3::X, Vec3::Z, Sense::Forward),
        ] {
            assert_eq!(ratio(other).to_bits(), 1f64.to_bits());
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod piece_tie_tests {
    use super::*;

    fn ruling(x: f64) -> IntersectionCurve {
        let line = Line::new(Point3::new(x, 4.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        IntersectionCurve::new(
            Curve::Line(line),
            Extent1d::new(0.0, 10.0).unwrap(),
            analytic::Contact::Transversal,
        )
    }

    /// Of a line that takes no search and a net nearer the point, a stop or a spent budget on the
    /// net's foot is the answer in either order, never the line; no pieces give none.
    #[test]
    fn a_piece_left_unread_ends_the_choice_of_the_nearest() {
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let bow = vec![[0.0, 0.0, 0.0], [0.5, 1.0, 0.0], [1.0, 0.0, 0.0]];
        let bow = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, bow, None).unwrap()));
        let line = Curve::Line(Line::new(Point3::new(0.0, 2.0, 0.0), Vec3::X).unwrap());
        let of =
            |c: &Curve| IntersectionCurve::new(c.clone(), unit, analytic::Contact::Transversal);
        let ask = |ps: &[IntersectionCurve], limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let p = Point3::new(0.5, 0.4, 0.0);
            nearest_piece(ps, p, &mut Feet::default(), &mut budget, stop)
        };
        let (go, stopped) = (Stop::new(), Stop::new());
        stopped.set();
        for ps in [[of(&line), of(&bow)], [of(&bow), of(&line)]] {
            assert_eq!(ask(&ps, u64::MAX, &go).unwrap(), Some(bow.clone()));
            let e = ask(&ps, u64::MAX, &stopped).unwrap_err();
            assert!(matches!(e, LocalError::Stopped), "{e:?}");
            let e = ask(&ps, 0, &go).unwrap_err();
            assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{e:?}");
        }
        assert_eq!(ask(&[], 0, &stopped).unwrap(), None);
    }

    fn picked(ps: &[IntersectionCurve], prefer: &[Point3]) -> f64 {
        let got = nearest_piece_toward(
            ps,
            Point3::new(20.0, 5.0, 0.0),
            (prefer, None, 2.0e-5),
            &mut Feet::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .ok()
        .flatten()
        .unwrap();
        got.point(0.0).x
    }

    /// Row PF4827: the wall `y = 5` moved in to `y = 4` across the half cylinder r 5 about
    /// `x = 20` it was tangent to meets the cylinder in the rulings `x = 17` and `x = 23`, as
    /// near the old edge as each other; the piece on the round's side (`prefer`, the round's
    /// corners' mean) is picked, whichever order the pieces come in. With nothing to prefer
    /// the nearest is the first, as before.
    #[test]
    fn two_pieces_as_near_the_old_point_go_to_the_rounds_side_in_either_order() {
        let round = [Point3::new(22.5, 0.0, 5.0)];
        for ps in [[ruling(17.0), ruling(23.0)], [ruling(23.0), ruling(17.0)]] {
            assert_eq!(picked(&ps, &round), 23.0);
        }
        assert_eq!(picked(&[ruling(17.0), ruling(23.0)], &[]), 17.0);
        // a piece nearer the old point wins outright, wherever the round lies
        assert_eq!(picked(&[ruling(19.0), ruling(23.0)], &round), 19.0);
    }
}

#[cfg(test)]
mod node_run_tests {
    use super::*;

    /// Row PF2491: a vertex inside the ball about a crossing node takes its distance from the
    /// node plus the ball's radius and the crossing's whole bound; one outside takes nothing.
    #[test]
    fn a_vertex_inside_a_node_ball_covers_the_node_run() {
        let run = NodeRun {
            at: Point3::new(1.0, 2.0, 3.0),
            radius: 2.2e-5,
            bound: 3.2e-5,
        };
        let Some(r) = run.reach(Point3::new(1.0 + 4.5e-7, 2.0, 3.0)) else {
            panic!("inside the ball")
        };
        let want = 4.5e-7 + 2.2e-5 + 3.2e-5;
        assert!((r - want).abs() <= 1e-15, "{r:e}");
        assert_eq!(run.reach(Point3::new(1.0 + 3e-5, 2.0, 3.0)), None);
    }
}

#[cfg(test)]
mod ellipse_tests {
    //! Row PF7485's review (t2 1231O): of the two ellipses of two equal cylinders the edge takes
    //! the one it lay along, in either order they are listed, whichever arc it is and however it
    //! is parametrised, and none where a foot is missing.
    use super::*;
    use core::f64::consts::{PI, TAU};

    /// The two ellipses of the cylinders of radius `r` along z and along z turned by `turn`
    /// about y: in the planes through y at half the turn and square to it.
    fn ellipses(r: f64, turn: f64) -> [Curve; 2] {
        let (sin, cos) = (scx_num::fmath::sin, scx_num::fmath::cos);
        [turn / 2.0, turn / 2.0 + PI / 2.0].map(|t| {
            let long = Vec3::new(sin(t), 0.0, cos(t));
            let frame = Frame::new(Point3::ORIGIN, long.cross(Vec3::Y), Vec3::Y).unwrap();
            let half = Length::from_mm(r / sin(t).abs());
            let e = scx_curve::Ellipse::new(frame, Length::from_mm(r), half, Sense::Forward);
            Curve::Ellipse(e.unwrap())
        })
    }

    fn read(old: &Curve, run: [f64; 2], two: [&Curve; 2]) -> Option<usize> {
        let run = Extent1d::new(run[0], run[1]).unwrap();
        nearer_ellipse((old, &run), 1e-5, |k, p| {
            Ok(Some(two[k].invert(p, None).unwrap().foot().distance))
        })
        .unwrap()
    }

    /// Only the radius may change, by the bit. The first case is t2's control (1235P): each axis
    /// moved aside by 0.9 of the tolerance puts the centre 4.5 radii away, where the long
    /// ellipse is nearer the old short one than the new short one is.
    #[test]
    fn only_cylinders_that_keep_their_frames_and_one_radius_are_read() {
        let tol = 1e-5;
        let (r, a) = (1e4 * tol, 2e-5);
        let round = |lean: f64, aside: f64, r: f64| {
            let axis = Vec3::new(scx_num::fmath::cos(lean), scx_num::fmath::sin(lean), 0.0);
            let frame = Frame::new(Point3::new(0.0, aside, 0.0), axis, Vec3::Z).unwrap();
            scx_surface::Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let reads = |was: [scx_surface::Cylinder; 2], now: [scx_surface::Cylinder; 2]| {
            equal_rounds(was.each_ref(), now.each_ref())
        };
        let was = [round(a, 0.0, r), round(-a, 0.0, r)];
        let aside = [round(a, -0.9 * tol, r), round(-a, 0.9 * tol, r)];
        assert!(!reads(was, aside), "axes moved aside within the tolerance");
        assert!(!reads(was, [was[0], aside[1]]), "one axis moved aside");
        assert!(!reads(was, [round(2.0 * a, 0.0, r), was[1]]), "one turned");

        // offset alike, in and out: the frames are the old ones to the bit
        let by = |d: f64| was.map(|c| c.offset(Length::from_mm(d)).unwrap().0);
        assert!(reads(was, by(-0.3 * r)) && reads(was, by(0.7 * r)));
        // radii a bit apart, after or before
        let off = [was[0], round(-a, 0.0, r.next_up())];
        assert!(!reads(was, off) && !reads(off, was));
    }

    /// The ellipses cross on y, parameters 0 and pi. The whole edge from a crossing, either arc
    /// between the crossings and an uneven part of one, walls inward and outward.
    #[test]
    fn an_edge_keeps_to_its_ellipse_in_either_order() {
        for turn in [0.3, PI / 3.0, PI / 2.0, 2.5] {
            let old = ellipses(5.0, turn);
            for r in [0.1, 1.0, 4.0, 4.99, 5.01, 6.0, 20.0] {
                let new = ellipses(r, turn);
                for (k, old) in old.iter().enumerate() {
                    for run in [[0.0, TAU], [PI, 3.0 * PI], [0.0, PI], [PI, TAU], [0.0, 1.0]] {
                        let what = format!("turn {turn}, radius {r}, ellipse {k}, {run:?}");
                        assert_eq!(read(old, run, [&new[0], &new[1]]), Some(k), "{what}");
                        assert_eq!(read(old, run, [&new[1], &new[0]]), Some(1 - k), "{what}");
                    }
                }
            }
        }
    }

    /// One foot missing at one station: no reading to compare, so neither, in either order. So
    /// too where the readings are one: an edge no longer than the tolerance at a crossing.
    #[test]
    fn a_missing_foot_or_a_tie_takes_neither() {
        let (old, new) = (ellipses(5.0, PI / 2.0), ellipses(4.0, PI / 2.0));
        let run = Extent1d::new(0.0, TAU).unwrap();
        for order in [[0, 1], [1, 0]] {
            for lost in 0..6 {
                let mut asked = 0;
                let got = nearer_ellipse((&old[0], &run), 1e-5, |k, p| {
                    asked += 1;
                    let d = new[order[k]].invert(p, None).unwrap().foot().distance;
                    Ok((asked != lost + 1).then_some(d))
                });
                assert_eq!(got.unwrap(), None, "{order:?}, foot {lost}");
            }
            let two = order.map(|k| &new[k]);
            assert_eq!(read(&old[0], [0.0, 1e-7], two), None);
        }
        // a stopped search is passed on
        let stopped = nearer_ellipse((&old[0], &run), 1e-5, |_, _| {
            Err(LocalError::from(CurveError::Stopped))
        });
        assert!(stopped.is_err());
    }
}

#[cfg(test)]
mod riding_tests {
    //! Row PF6282's review (t2 1221zzSA): a vertex riding an unchanged edge's recorded run is
    //! read at the edge's record on the crossed face's sections with the faces it stands off,
    //! and nowhere else; the crossing is on the run by its own parameter, no slack granted.
    use super::*;
    use scx_num::frame::Frame;

    const TOL: f64 = 1e-5;
    const ACC: f64 = 1e-4;

    /// A vertex where faces A, B, C, D meet by edges AB, BC, CD and DA; AB recorded at `ACC`,
    /// crossed by C, the vertex standing past the tolerance of A.
    fn four() -> ([FaceId; 4], Riding) {
        let [a, b, c, d] = [0, 1, 2, 3].map(FaceId::from_raw);
        let riding = Riding {
            edge: EdgeId::from_raw(0),
            crossed: c,
            off: vec![a],
            reach: ACC,
        };
        ([a, b, c, d], riding)
    }

    /// The section CD shares no face with the record's pair beyond the crossed one: a CD
    /// piece `8e-5` off the vertex is no end of it, though a recorded AB vertex stands within
    /// `1e-4` of C and of A; nor are BC (the vertex within the tolerance of B) and DA (not the
    /// crossed face). Only CA, the crossed face's with the face it stands off, takes the reach,
    /// and not at an end placed apart (capped).
    #[test]
    fn the_four_face_vertex_reads_only_the_crossed_faces_section_with_the_face_it_is_off() {
        let ([a, b, c, d], r) = four();
        let reach = |faces: &[FaceId], capped| Riding::section_reach(Some(&r), faces, capped, TOL);
        assert_eq!(reach(&[c, d], false), TOL);
        assert_eq!(reach(&[d, c], false), TOL);
        assert_eq!(reach(&[b, c], false), TOL);
        assert_eq!(reach(&[d, a], false), TOL);
        assert_eq!(reach(&[a, b], false), TOL);
        assert_eq!(reach(&[c, a], false), ACC);
        assert_eq!(reach(&[a, c], false), ACC);
        assert_eq!(reach(&[c, a], true), TOL);
        assert_eq!(Riding::section_reach(None, &[c, a], false, TOL), TOL);
        // On CD, the piece 8e-5 away is passed over for the one through the vertex, listed
        // after it, and alone it is no end at all.
        let fits = |&d: &f64, r: [f64; 2]| Ok(d <= r[0]);
        let twice = || {
            LocalError::from(gap(
                vec![c, d],
                GapCause::NoCurve {
                    edge: EdgeId::from_raw(0),
                },
            ))
        };
        let cd = [reach(&[c, d], false), TOL];
        assert_eq!(
            first_then_sole(&[8e-5, 0.0], cd, TOL, fits, twice).unwrap(),
            Some(&0.0)
        );
        assert_eq!(
            first_then_sole(&[8e-5], cd, TOL, fits, twice).unwrap(),
            None
        );
    }

    /// On CA the reach admits a piece only where none passes within the tolerance, and
    /// refuses where two pieces fit it: which branch the vertex rides is not told.
    #[test]
    fn the_reach_takes_a_sole_piece_and_refuses_two() {
        let ([a, _, c, _], r) = four();
        let ca = [Riding::section_reach(Some(&r), &[c, a], false, TOL), TOL];
        let fits = |&d: &f64, r: [f64; 2]| Ok(d <= r[0]);
        let twice = || {
            LocalError::from(gap(
                vec![c, a],
                GapCause::NoCurve {
                    edge: EdgeId::from_raw(0),
                },
            ))
        };
        assert_eq!(
            first_then_sole(&[8e-5, 3e-6], ca, TOL, fits, twice).unwrap(),
            Some(&3e-6)
        );
        assert_eq!(
            first_then_sole(&[2e-4, 8e-5], ca, TOL, fits, twice).unwrap(),
            Some(&8e-5)
        );
        assert!(first_then_sole(&[5e-5, 8e-5], ca, TOL, fits, twice).is_err());
        // An error reading a piece (a cancelled or exhausted foot) is passed on, not a miss.
        let stopped = |_: &f64, _: [f64; 2]| Err(LocalError::from(CurveError::Stopped));
        assert!(first_then_sole(&[0.0], ca, TOL, stopped, twice).is_err());
    }

    /// A line's run `[0, 1]`: a crossing inside it rides it; one just past its end does not,
    /// though it is within the tolerance's slack the run test grants a hit.
    #[test]
    fn a_crossing_rides_the_run_inside_it_and_not_just_past_its_end() {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let run = Extent1d::new(0.0, 1.0).unwrap();
        assert!(within_run(&line, &run, 0.5));
        assert!(within_run(&line, &run, 1.0));
        assert!(!within_run(&line, &run, 1.0 + 1e-7));
        assert!(!within_run(&line, &run, -1e-7));
    }

    /// A circle's run past one period, `[5.5, 7.0]`: a crossing at `0.5` lies on it at
    /// `0.5 + 2 pi`; one at `1.0` (at `7.28`) and one at `5.0` do not.
    #[test]
    fn a_crossing_rides_a_shifted_periodic_run_at_its_lift() {
        let circle = unit_circle();
        let run = Extent1d::new(5.5, 7.0).unwrap();
        assert!(within_run(&circle, &run, 0.5));
        assert!(within_run(&circle, &run, 6.0));
        assert!(within_run(&circle, &run, 0.5 - std::f64::consts::TAU));
        assert!(!within_run(&circle, &run, 1.0));
        assert!(!within_run(&circle, &run, 5.0));
    }

    fn unit_circle() -> Curve {
        Curve::Circle(
            Circle::new(
                Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        )
    }

    /// A circle's run `[-3, 1]`: its ends and the doubles inside them ride it; the next double
    /// past either end does not, though `t - run.min()` rounds to the run's length at the upper.
    #[test]
    fn a_crossing_one_bit_past_a_periodic_runs_end_does_not_ride_it() {
        let circle = unit_circle();
        let run = Extent1d::new(-3.0, 1.0).unwrap();
        for on in [1.0_f64.next_down(), 1.0, -3.0, (-3.0_f64).next_up()] {
            assert!(within_run(&circle, &run, on), "{on}");
        }
        for off in [1.0_f64.next_up(), (-3.0_f64).next_down()] {
            assert!(!within_run(&circle, &run, off), "{off}");
        }
    }

    /// A circle's run `[5.5, 7]`, met one turn below: `7 - TAU` and `5.5 - TAU` are exact in
    /// doubles, so they lift onto the ends themselves; the next double inside each rides the
    /// run and the next outside does not, though its rounded lift is the end.
    #[test]
    fn a_lifted_crossing_is_read_against_a_periodic_runs_ends_exactly() {
        let circle = unit_circle();
        let run = Extent1d::new(5.5, 7.0).unwrap();
        let (low, high) = (5.5 - std::f64::consts::TAU, 7.0 - std::f64::consts::TAU);
        assert_eq!(high.next_up(), 0.716_814_692_820_413_9);
        for on in [low, low.next_up(), high.next_down(), high] {
            assert!(within_run(&circle, &run, on), "{on}");
        }
        for off in [low.next_down(), high.next_up()] {
            assert!(!within_run(&circle, &run, off), "{off}");
        }
    }

    /// Runs a million turns from the crossing's parameter, one unit long: the turn that takes
    /// a crossing just inside the run's start is not lost to rounding, nor one just before the
    /// start taken for it (exact rationals over these doubles: 1 000 699 turns reach the first
    /// run; 1 000 621 stop short of the second and one more passes its end). A run too far for
    /// its turns to be counted is not ridden.
    #[test]
    fn a_far_shifted_periodic_run_keeps_its_turn() {
        let circle = unit_circle();
        let far = |min: f64| Extent1d::new(min, min + 1.0).unwrap();
        let inside = 0.909_883_316_090_170_7;
        assert!(within_run(&circle, &far(6_287_578.163_592_621), inside));
        let outside = 0.060_214_164_227_552_88;
        assert!(!within_run(&circle, &far(6_287_087.225_469_509), outside));
        assert!(!within_run(&circle, &far(1e17), inside));
    }
}

#[cfg(test)]
pub(crate) mod reach_extent_tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::error::ErrorKind;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Vec2;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_planar::Region;

    /// Cartesian planes can face either way and their origins need not lie
    /// inside the point box. Compare to the individual feet bit for bit.
    #[test]
    fn the_cartesian_work_margin_keeps_the_farthest_foot() {
        let points = [
            Point3::new(-3.1, 0.1, 11.6),
            Point3::new(4.2, 12.9, -3.2),
            Point3::new(-0.2, 9.0, 0.25),
        ];
        let bounds = Extent3d::hull(points).unwrap();
        let plane = |z, x| {
            Surface::Plane(scx_surface::Plane::new(
                Frame::new(Point3::new(7.7, -1.6, 8.3), z, x).unwrap(),
            ))
        };
        let planes = [
            plane(Vec3::X, -Vec3::Z),
            plane(-Vec3::Y, Vec3::X),
            plane(Vec3::Z, Vec3::Y),
        ];
        let mut budget = Budget::new(0);
        let mut want = 0.0_f64;
        for (i, s) in planes.iter().enumerate() {
            for p in points {
                let inv = s.invert(p, None, None, &mut budget, &Stop::new()).unwrap();
                want = want.max(inv.foot().distance);
            }
            assert_eq!(axial_far(planes.iter().take(i + 1), bounds), Some(want));
        }
        let tilted = plane(Vec3::Z, Vec3::new(1.0, 1.0, 0.0));
        assert_eq!(axial_far([&tilted].into_iter(), bounds), None);
        // With the origin far away the in-plane residual can dominate.
        let far = Surface::Plane(scx_surface::Plane::new(
            Frame::new(Point3::new(1e17, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        ));
        assert_eq!(axial_far([&far].into_iter(), bounds), None);
    }

    /// A farthest foot on a group of cylinders, including points on the
    /// axes and a tilted cylinder. Reversing the visit order changes which
    /// bounds can prune a foot, never the answer.
    #[test]
    fn the_cylinders_keep_the_same_farthest_foot_in_either_order() {
        let mut points = Vec::new();
        let mut walls = Vec::new();
        for i in 0..50 {
            let at = Point3::new(f64::from(i % 10), f64::from(i / 10), -1.0);
            let z = if i == 17 {
                Vec3::new(0.2, 0.3, 1.0)
            } else {
                Vec3::Z
            };
            let f = Frame::new(at, z, Vec3::X).unwrap();
            let c = scx_surface::Cylinder::new(f, Length::from_mm(0.3), Sense::Reversed).unwrap();
            walls.push(Surface::Cylinder(c));
            points.extend([at, at + Vec3::new(-0.2, 0.1, 2.0)]);
        }
        let mut want = 0.0_f64;
        let mut budget = Budget::new(0);
        for &p in &points {
            for s in &walls {
                let f = s.invert(p, None, None, &mut budget, &Stop::new()).unwrap();
                want = want.max(f.foot().distance);
            }
        }
        assert_eq!(cylinder_far(walls.iter(), &points), Some(want));
        assert_eq!(cylinder_far(walls.iter().rev(), &points), Some(want));
    }

    /// A solid of revolution with a torus wall to move beside a face to open (row PF6248).
    struct Ringed {
        body: Brep,
        ring: EdgeId,
        open: FaceId,
        moved: (FaceId, Surface),
    }

    /// The solid of revolution of `profile`, its ring at `at` (r, z), its face of kind `open`,
    /// and its torus moved `t` into the material.
    fn ringed(
        profile: Vec<scx_planar::Segment>,
        at: [f64; 2],
        open: fn(&Surface) -> bool,
        t: f64,
    ) -> Ringed {
        let doc = Document::default();
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let region = Region::new(profile, vec![], doc.resolution()).unwrap();
        let mut plain = PlainCx::new();
        let body = scx_make::revolve(&region, &frame, scx_make::Turn::Full, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let rings: Vec<EdgeId> = body
            .edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => {
                    (c.radius().mm() - at[0]).abs() < 1e-9
                        && (c.frame().origin().to_vec().length() - at[1].abs()).abs() < 1e-9
                }
                _ => false,
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(rings.len(), 1, "one ring there");
        let face = |is: fn(&Surface) -> bool| {
            let mut f = body.faces().filter(|f| is(f.surface()));
            let one = f.next().unwrap();
            assert!(f.next().is_none(), "one face of the kind");
            (one.id(), one.surface().clone())
        };
        let (wall, tube) = face(|s| matches!(s, Surface::Torus(_)));
        let Surface::Torus(tube) = tube else {
            unreachable!()
        };
        let moved = scx_surface::Torus::new(
            *tube.frame(),
            tube.major(),
            Length::from_mm(tube.minor().mm() + t),
            tube.sense(),
        )
        .unwrap();
        let open = face(open).0;
        Ringed {
            ring: rings[0],
            open,
            moved: (wall, Surface::Torus(moved)),
            body,
        }
    }

    /// The work of moving the faces `new` of `body` beside a shell's open face `open`.
    pub(crate) fn beside_open<'a, 'b>(
        body: &'a Brep,
        new: BTreeMap<FaceId, Surface>,
        open: FaceId,
        budget: &'b mut Budget,
        stop: &'b Stop,
    ) -> Work<'a, 'b> {
        let res = Document::default().resolution();
        Work {
            new,
            open: BTreeSet::from([open]),
            ..Work::new(body, res, budget, stop)
        }
    }

    /// The steps at the ring of [`ringed`], its open face a shell's.
    fn ring_steps(
        profile: Vec<scx_planar::Segment>,
        at: [f64; 2],
        open: fn(&Surface) -> bool,
        t: f64,
    ) -> usize {
        let r = ringed(profile, at, open, t);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let new = BTreeMap::from([r.moved]);
        let mut work = beside_open(&r.body, new, r.open, &mut budget, &stop);
        work.steps(&BTreeSet::from([r.ring])).unwrap().len()
    }

    /// A 16 x 14 bar, 30 long, one corner rounded 5, and the same bar stretched to twice its length,
    /// its round a net.
    fn round_bars() -> [Brep; 2] {
        use scx_planar::Segment;
        let p = Point2::new;
        let doc = Document::default();
        let profile = vec![
            Segment::line(p(0.0, 0.0), p(16.0, 0.0)),
            Segment::line(p(16.0, 0.0), p(16.0, 9.0)),
            Segment::arc(p(11.0, 9.0), p(16.0, 9.0), p(11.0, 14.0), Sense::Forward),
            Segment::line(p(11.0, 14.0), p(0.0, 14.0)),
            Segment::line(p(0.0, 14.0), p(0.0, 0.0)),
        ];
        let region = Region::new(profile, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(30.0));
        let bar = scx_make::extrude(&region, &frame, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let mut long = bar.edit();
        let twice = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::Z * 2.0, Point3::ORIGIN);
        long.transform(&twice, &doc).unwrap();
        let long = long.finish(&doc).map_err(|u| u.cause).unwrap().0;
        [bar, long]
    }

    /// The round of one of [`round_bars`], the walls beside it moved in 2, and the edges between them.
    fn walls_in(body: &Brep, net: bool) -> (FaceId, BTreeMap<FaceId, Surface>, BTreeSet<EdgeId>) {
        let round = |s: &Surface| match s {
            Surface::Cylinder(_) => !net,
            Surface::Nurbs(_) => net,
            _ => false,
        };
        let open = body.faces().find(|f| round(f.surface())).unwrap().id();
        // the walls x = 16 and y = 14, moved in 2
        let new: BTreeMap<FaceId, Surface> = body
            .faces()
            .filter_map(|f| {
                let Surface::Plane(s) = f.surface() else {
                    return None;
                };
                let (o, n) = (s.frame().origin(), s.frame().z().as_vec());
                let by = if n.x.abs() > 0.5 && (o.x - 16.0).abs() < 1e-9 {
                    -Vec3::X
                } else if n.y.abs() > 0.5 && (o.y - 14.0).abs() < 1e-9 {
                    -Vec3::Y
                } else {
                    return None;
                };
                let moved = Frame::new(o + by * 2.0, n, s.frame().x().as_vec()).unwrap();
                Some((f.id(), Surface::Plane(scx_surface::Plane::new(moved))))
            })
            .collect();
        assert_eq!(new.len(), 2);
        let changed: BTreeSet<EdgeId> = body
            .edges()
            .filter(|e| {
                e.fins().any(|fin| fin.face == open)
                    && e.fins().any(|fin| new.contains_key(&fin.face))
            })
            .map(scx_brep::Edge::id)
            .collect();
        (open, new, changed)
    }

    /// How a kept post's wall, a net that states no period, is continued where the top beside it
    /// moves up: whether round the post too, past its own cut, and whether with a period. The post (radius 5, 10 high) stands
    /// `x` along the world's x axis, and `edit` moves the net's control points, by row and column of
    /// `[rows, 3]` (the wall's middle column is on no edge but the cut's).
    fn grown_round(x: f64, edit: impl Fn([usize; 2], usize, Point3) -> Point3) -> [bool; 2] {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let doc = Document::default();
        let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let [r, h] = [5.0, 10.0].map(Length::from_mm);
        let made = scx_make::cylinder(&frame, r, h, &mut PlainCx::new().cx(&doc)).unwrap();
        let (wall, top) = (made.faces.wall, made.faces.top);
        let face = made.body.face(wall).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        let net = net.elevate(ParamAxis::V, 1).unwrap();
        let (rows, cols) = (net.points().nrows(), net.points().ncols());
        let points = net
            .points()
            .rows()
            .enumerate()
            .flat_map(|(i, row)| row.iter().enumerate().map(move |(j, p)| ([i, j], *p)))
            .map(|(at, p)| edit(at, rows, Point3::from_array(p)).to_array())
            .collect();
        let net = NurbsSurface::new(
            net.knot_vector(ParamAxis::U).clone(),
            net.knot_vector(ParamAxis::V).clone(),
            Net::new(rows, cols, points).unwrap(),
            net.weights().cloned(),
        )
        .unwrap();
        assert_eq!(net.period(ParamAxis::U), None);
        let mut d = made.body.edit();
        d.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(net.clone()));
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let up = Frame::new(Point3::new(x, 0.0, 11.0), Vec3::Z, Vec3::X).unwrap();
        let new = BTreeMap::from([(top, Surface::Plane(scx_surface::Plane::new(up)))]);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = beside_open(&body, new, top, &mut budget, &stop);
        work.widen(wall).unwrap();
        let Some(Surface::Nurbs(wide)) = work.wide.get(&wall) else {
            panic!("the wall is continued up");
        };
        let [was, is] = [&net, &**wide].map(NurbsSurface::domain);
        assert!(is.y_max() > was.y_max(), "up to the moved top");
        let round = is.x_min() < was.x_min() || is.x_max() > was.x_max();
        [round, wide.period(ParamAxis::U).is_some()]
    }

    /// Row `PF8697`: a net that closes smoothly without saying so takes its period, and is not grown
    /// past its own cut. One that turns at the cut takes none, and the ruled continuation leaves its
    /// cut alone by a closure test of its own. One whose ends stand apart is open and is grown there:
    /// the closure is read to a scale that grows with the coordinates (1e-6 at 1000), and a gap of
    /// 3e-6 there is still a gap, where one of 1e-7 is not. That is a wall bulged at its back, on no
    /// known surface; one still on its cylinder is open too, and takes no period, but is not grown
    /// round over its own other end (row `PF8667`): it leaves 3e-6 open, less than its place is known to.
    #[test]
    fn only_a_net_that_closes_smoothly_is_kept_from_growing_past_its_cut() {
        let closed = |_: [usize; 2], _: usize, p: Point3| p;
        // the point after the cut moved out at half the height: the wall turns there
        let creased =
            |at: [usize; 2], _: usize, p: Point3| if at == [1, 1] { p + Vec3::X * 0.01 } else { p };
        let apart = |gap: f64| {
            move |[i, _]: [usize; 2], rows: usize, p: Point3| {
                if i + 1 == rows { p - Vec3::Y * gap } else { p }
            }
        };
        // apart, and moved out half way round at half the height
        let bulged = |at: [usize; 2], rows: usize, p: Point3| {
            let p = apart(3e-6)(at, rows, p);
            if at == [rows / 2, 1] {
                p - Vec3::X * 0.01
            } else {
                p
            }
        };
        let got = [0.0, 1000.0].map(|x| {
            [
                grown_round(x, closed),
                grown_round(x, creased),
                grown_round(x, apart(3e-6)),
                grown_round(x, bulged),
            ]
        });
        let want = [[false, true], [false, false], [false, false], [true, false]];
        assert_eq!(got, [want; 2]);
        assert_eq!(grown_round(1000.0, apart(1e-7)), [false, true]);
    }

    /// A 16 x 14 bar, 30 long, one corner rounded 5, a shell's open face: its two walls beside the
    /// round, moved in 2, pass each other and each end square. With either's step lost, the wall
    /// left without one is refused at its edge, not run on to the round; the bar stretched to
    /// twice its length, its round a net, as well (rows PF7356, PF7518).
    #[test]
    fn a_wall_passed_on_a_round_without_its_step_is_refused() {
        let [bar, long] = round_bars();
        for (body, net) in [(&bar, false), (&long, true)] {
            let (open, new, changed) = walls_in(body, net);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut work = beside_open(body, new, open, &mut budget, &stop);
            work.widen(open).unwrap();
            work.read_open_rounds(&changed).unwrap();
            assert_eq!(work.rounds.len(), usize::from(net));
            let mut steps = work.steps(&changed).unwrap();
            assert_eq!(steps.len(), 2, "net {net}");
            work.passed_have_steps(&changed, &steps).unwrap();
            for lost in 0..2 {
                let gone = steps.remove(lost);
                let edge = gone.edge;
                let refused = work.passed_have_steps(&changed, &steps);
                steps.insert(lost, gone);
                assert!(
                    matches!(
                        &refused,
                        Err(LocalError::Refused(LocalRefusal::Replace(
                            ReplaceRefusal::GapDoesNotClose {
                                cause: GapCause::EdgeVanishes { edge: e },
                                ..
                            }
                        ))) if *e == edge
                    ),
                    "net {net}, step {lost} lost: {refused:?}"
                );
            }
        }
    }

    /// A stop met while an open face's net is read as a round is the caller's, no defect of the
    /// surface.
    #[test]
    fn an_open_round_read_when_stopped_says_so() {
        let [_, long] = round_bars();
        let (open, new, changed) = walls_in(&long, true);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        stop.set();
        let mut work = beside_open(&long, new, open, &mut budget, &stop);
        assert_eq!(work.read_open_rounds(&changed), Err(LocalError::Stopped));
    }

    /// The net bar of [`round_bars`] with the trim of its round's rim at height 0 bowed up the net,
    /// `up` at its middle and nothing at its ends, its use stating `states`. The rim is a circle
    /// square to the axis.
    fn rim_bowed(long: &Brep, open: FaceId, up: f64, states: f64) -> Brep {
        let doc = Document::default();
        let face = long.face(open).unwrap();
        let surface = face.surface().clone();
        let mut draft = long.edit();
        let mut rims = Vec::new();
        for l in &mut draft.face_mut(open).unwrap().loops {
            for u in &mut l.uses {
                let scx_brep::UseGeom::Pcurve { curve, interval } = &u.geom else {
                    panic!("a use with no pcurve");
                };
                let [a, mid, b] =
                    [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
                if [a, b].iter().any(|&p| surface.point(p).z.abs() > 1e-9) {
                    continue;
                }
                // up the net, along whichever parameter that is
                let step = 1e-3;
                let (along, rise) = [Vec2::new(step, 0.0), Vec2::new(0.0, step)]
                    .into_iter()
                    .flat_map(|d| [d, d * -1.0])
                    .map(|d| (d, surface.point(mid + d).z / step))
                    .max_by(|x, y| x.1.total_cmp(&y.1))
                    .unwrap();
                let peak = along * (up / (step * rise));
                let (lo, hi) = (interval.min(), interval.max());
                // so many points that between them it keeps the circle's pace within 1e-6
                let count = 1024;
                let at: Vec<f64> = (0..=count)
                    .map(|k| lo + (hi - lo) * f64::from(k) / f64::from(count))
                    .collect();
                let poles = at
                    .iter()
                    .map(|&t| {
                        let s = (t - lo) / (hi - lo);
                        let p = curve.point(t) + peak * (4.0 * s * (1.0 - s));
                        [p.x, p.y]
                    })
                    .collect();
                let knots = [&[lo], &at[..], &[hi]].concat();
                let knots = KnotVector::new(1, knots).unwrap();
                u.geom = scx_brep::UseGeom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(
                        NurbsCurve::<2>::new(knots, poles, None).unwrap(),
                    )),
                    interval: *interval,
                };
                u.bound = Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(states)).unwrap(),
                    basis: Basis::Measured,
                }));
                rims.push(u.edge);
            }
        }
        let [rim] = rims[..] else {
            panic!("one rim at height 0: {rims:?}");
        };
        let rim = long.edge(rim).unwrap();
        let EdgeShape::Curve {
            curve: Curve::Circle(k),
            ..
        } = rim.shape()
        else {
            panic!("the rim is a circle: {:?}", rim.shape());
        };
        assert!(k.frame().z().cross(Vec3::Z).length() == 0.0 && k.frame().origin().z == 0.0);
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// What stands between two walls on an open net is the net's own trim, not the circle its edge
    /// is stored as: bowed up by twice the tolerance over a rim at height 0, within what the
    /// use states, it stands in the walls' way and neither ends square. With the trim on the
    /// circle the same loose statement is in nobody's way (row PF7518).
    #[test]
    fn a_trim_bowed_off_its_circle_stands_between_the_walls() {
        let [_, long] = round_bars();
        let (open, new, changed) = walls_in(&long, true);
        let tol = Document::default().resolution().xsect().mm();
        for (up, want) in [(0.0, 2), (2.0 * tol, 0)] {
            let body = rim_bowed(&long, open, up, 8.0 * tol);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut work = beside_open(&body, new.clone(), open, &mut budget, &stop);
            work.widen(open).unwrap();
            work.read_open_rounds(&changed).unwrap();
            assert_eq!(work.rounds.len(), 1);
            assert_eq!(work.steps(&changed).unwrap().len(), want, "bowed {up}");
        }
    }

    /// A closed section split into three pieces. The two ends lie inside
    /// different pieces. A short read of the joined curve must end the
    /// search, even though there is also an open chain between the ends.
    #[test]
    fn an_interrupted_joint_search_is_not_a_missing_section() {
        let (profile, at) = tiny_ring(0.0);
        let r = ringed(profile, at, is_bore, -0.005);
        let arc = |a, b, c| {
            let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
            let net = NurbsCurve::new(knots, vec![a, b, c], None).unwrap();
            IntersectionCurve::new(
                Curve::Nurbs(Arc::new(net)),
                Extent1d::new(0., 1.).unwrap(),
                analytic::Contact::Transversal,
            )
        };
        let (a, b, c) = ([0., 0., 0.], [2., 0., 0.], [1., 2., 0.]);
        let pieces = [
            arc(a, [1., -1., 0.], b),
            arc(b, [2., 1., 0.], c),
            arc(c, [0., 1., 0.], a),
        ];
        let ends = [pieces[0].curve.point(0.5), pieces[1].curve.point(0.5)];
        let ask = |budget: &mut Budget, stop: &Stop| {
            let mut work = beside_open(&r.body, BTreeMap::new(), r.open, budget, stop);
            work.across_joint(&pieces, ends)
        };
        let stop = Stop::new();
        let mut full = Budget::unlimited();
        let (joint, _) = ask(&mut full, &stop).unwrap().unwrap();
        assert!(closure(&joint, 1e-9).is_some());
        assert!(full.used() > 0);
        for limit in [0, full.used() - 1] {
            let err = ask(&mut Budget::new(limit), &stop).unwrap_err();
            assert_eq!(err.kind(), ErrorKind::Exhausted);
        }
        stop.set();
        let err = ask(&mut Budget::unlimited(), &stop).unwrap_err();
        assert!(matches!(err, LocalError::Stopped));
    }

    /// `n` parabolas round a circle of radius 10, each ending where the next starts.
    fn round_of(n: u32) -> Vec<IntersectionCurve> {
        let at = |k: u32, r: f64| {
            let (y, x) = scx_num::fmath::sincosd(180.0 * f64::from(k % (2 * n)) / f64::from(n));
            [r * x, r * y, 0.0]
        };
        (0..n)
            .map(|k| {
                let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
                let points = vec![at(2 * k, 10.0), at(2 * k + 1, 10.1), at(2 * k + 2, 10.0)];
                IntersectionCurve::new(
                    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
                    Extent1d::new(0., 1.).unwrap(),
                    analytic::Contact::Transversal,
                )
            })
            .collect()
    }

    /// A loop cut into 200 pieces, the ends on two that touch: the whole loop is the answer, and
    /// every allowance short of the work is a spent budget, wherever it ends the search.
    #[test]
    fn a_long_cycle_with_adjacent_ends_is_whole_or_out_of_budget() {
        let (profile, at) = tiny_ring(0.0);
        let r = ringed(profile, at, is_bore, -0.005);
        let pieces = round_of(200);
        let ends = [pieces[0].curve.point(0.5), pieces[1].curve.point(0.5)];
        let stop = Stop::new();
        let ask = |budget: &mut Budget| {
            let mut work = beside_open(&r.body, BTreeMap::new(), r.open, budget, &stop);
            work.across_joint(&pieces, ends)
        };
        let mut full = Budget::unlimited();
        let (joint, _) = ask(&mut full).unwrap().unwrap();
        assert!(closure(&joint, 1e-9).is_some());
        for k in 0..=20 {
            let limit = (full.used() - 1) * k / 20;
            let err = ask(&mut Budget::new(limit)).unwrap_err();
            assert_eq!(err.kind(), ErrorKind::Exhausted, "{limit}");
        }
        assert!(ask(&mut Budget::new(full.used())).unwrap().is_some());
    }

    /// The walk and the joins by themselves: a loop of 2,000 pieces costs one unit a piece and
    /// one for each 64 pairs, to find who follows whom, then one a step; a short allowance and
    /// a stop end each part.
    #[test]
    fn the_walk_round_a_long_cycle_is_charged_and_stopped() {
        let n = 2000_usize;
        let pieces = round_of(2000);
        let tol = 1e-7;
        let (stop, stopped) = (Stop::new(), Stop::new());
        stopped.set();
        let mut spent = Budget::unlimited();
        let joints = Joints::new(&pieces, tol, &mut spent, &stop).unwrap();
        assert_eq!(spent.used(), (n + n * n.div_ceil(64)) as u64);
        let mut steps = Budget::unlimited();
        let path = joints.round(0, &mut steps, &stop).unwrap().unwrap();
        assert_eq!(path, (0..n).collect::<Vec<_>>());
        assert_eq!(steps.used(), n as u64);
        assert!(joints.simple(&path, &mut steps, &stop).unwrap());
        assert_eq!(
            joints.run(1, 0, &mut steps, &stop).unwrap().unwrap().len(),
            n
        );
        let nets: Vec<_> = pieces.iter().filter_map(whole).collect();
        let mut copies = Budget::unlimited();
        let one = joined(&nets, tol, &mut copies, &stop).unwrap().unwrap();
        assert_eq!(one.points().len(), 2 * n + 1);
        let short = |b: &Budget| Budget::new(b.used() / 2);
        let spent = [
            Joints::new(&pieces, tol, &mut short(&spent), &stop).err(),
            joints.round(0, &mut Budget::new(n as u64 / 2), &stop).err(),
            joints.simple(&path, &mut Budget::new(1), &stop).err(),
            joined(&nets, tol, &mut short(&copies), &stop).err(),
        ];
        assert!(
            spent
                .iter()
                .all(|e| matches!(e, Some(CurveError::Exhausted(_))))
        );
        let mut free = Budget::unlimited();
        let ended = [
            Joints::new(&pieces, tol, &mut free, &stopped).err(),
            joints.round(0, &mut free, &stopped).err(),
            joints.simple(&path, &mut free, &stopped).err(),
            joined(&nets, tol, &mut free, &stopped).err(),
        ];
        assert!(ended.iter().all(|e| matches!(e, Some(CurveError::Stopped))));
    }

    /// Two pins on the cone `z = hypot(x, y)`, 0.0076 radian apart, one nine times as far out as
    /// the other: the line between them is within 1e-5 of the cone halfway and not at a quarter,
    /// so it is refused, whichever pin comes first. Both on one ruling it is taken.
    #[test]
    fn a_line_between_two_pins_is_held_to_the_cone_all_the_way() {
        let (profile, at) = tiny_ring(0.0);
        let r = ringed(profile, at, is_bore, -0.005);
        let frame = Frame::new(Point3::new(0., 0., 1.), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let cone =
            scx_surface::Cone::new(frame, mm(1.0), core::f64::consts::FRAC_PI_4, Sense::Forward)
                .unwrap();
        let rod = scx_surface::Cylinder::new(frame, mm(9.0), Sense::Forward).unwrap();
        let (cone, rod) = (Surface::Cone(cone), Surface::Cylinder(rod));
        let on = |r: f64, z: f64, a: f64| {
            let (y, x) = scx_num::fmath::sincosd(a.to_degrees());
            Point3::new(r * x, r * y, z)
        };
        // How far the line leaves the surface at `t` of the way.
        let off = |s: &Surface, p: Point3, q: Point3, t: f64| {
            let at = p + (q - p) * t;
            let r = Vec3::new(at.x, at.y, 0.).length();
            match s {
                Surface::Cone(_) => (at.z - r) * core::f64::consts::FRAC_1_SQRT_2,
                _ => 9.0 - r,
            }
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = beside_open(&r.body, BTreeMap::new(), r.open, &mut budget, &stop);
        for (s, a, taken) in [
            (&cone, 0.0, true),
            (&cone, 0.004, true),
            (&cone, 0.0076, false),
            (&rod, 0.0, true),
            (&rod, 0.002, true),
            (&rod, 0.0076, false),
        ] {
            let low = if matches!(s, Surface::Cone(_)) {
                1.0
            } else {
                9.0
            };
            let (p, q) = (on(low, 1.0, 0.0), on(9.0, 9.0, a));
            for (p, q) in [(p, q), (q, p)] {
                let most = (0..=1000)
                    .map(|k| off(s, p, q, f64::from(k) / 1000.))
                    .fold(0.0, f64::max);
                let bound = chord_leaves(s, &Line::through(p, q).unwrap()).unwrap();
                assert!(
                    bound >= most - 1e-14 && bound <= most * 1.0001 + 1e-13,
                    "{bound} {most}"
                );
                let new = work.between_pins(s, p, q).unwrap();
                assert_eq!(matches!(new, NewCurve::Given(_)), taken, "{a}");
                assert!(taken || matches!(new, NewCurve::Coincident));
            }
        }
        let (p, q) = (on(1.0, 1.0, 0.0), on(9.0, 9.0, 0.0076));
        assert!(off(&cone, p, q, 0.5) < 1e-5 && off(&cone, p, q, 0.25) > 1.14e-5);
    }

    /// A cylinder of radius 1 about an axis at `x = far`, two pins 0.00876 radian apart: the line
    /// sags 9.59e-6. At the origin that is within the zone; at `far = 2^34` the coordinates' own
    /// rounding stands both ends 1.85e-6 further inside, and it is refused, either way round.
    #[test]
    fn a_line_between_pins_far_out_counts_what_its_ends_are_off() {
        let (profile, at) = tiny_ring(0.0);
        let r = ringed(profile, at, is_bore, -0.005);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = beside_open(&r.body, BTreeMap::new(), r.open, &mut budget, &stop);
        let (y, x) = scx_num::fmath::sincosd(0.00438_f64.to_degrees());
        for (far, taken) in [(0.0, true), (f64::from(1 << 30) * 16.0, false)] {
            let frame = Frame::new(Point3::new(far, 0., 0.), Vec3::Z, Vec3::X).unwrap();
            let rod = scx_surface::Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward);
            let s = Surface::Cylinder(rod.unwrap());
            let pins = [-1.0, 1.0].map(|k| Point3::new(far + x, k * y, k));
            for [p, q] in [pins, [pins[1], pins[0]]] {
                let feet = [p, q].map(|p| s.point(work.foot(&s, p).unwrap().0));
                let middle = 1.0 - (feet[0].x - far);
                assert_eq!(middle < 1e-5, taken, "{middle}");
                let bound = chord_leaves(&s, &Line::through(feet[0], feet[1]).unwrap()).unwrap();
                assert!(
                    bound >= middle && (bound < 1e-5) == taken,
                    "{bound} {middle}"
                );
                let new = work.between_pins(&s, p, q).unwrap();
                assert_eq!(matches!(new, NewCurve::Given(_)), taken, "{far}");
                assert!(taken || matches!(new, NewCurve::Coincident));
            }
            // along one ruling, out there too
            let [p, q] = [-1.0, 1.0].map(|z| Point3::new(far + 1.0, 0., z));
            let new = work.between_pins(&s, p, q).unwrap();
            assert!(matches!(new, NewCurve::Given(_)), "{far}");
        }
    }

    /// A cone whose axis is its frame's z reversed narrows along that z. A ruling of it is taken;
    /// at `x = 2^32` a line whose ends are rounded inward sags to 1.0253e-5 halfway, past the zone,
    /// and is refused. Read along the frame's z, the first was 0.7 off and the second within.
    #[test]
    fn a_line_between_pins_on_a_reversed_cone_is_read_along_its_own_axis() {
        let (profile, at) = tiny_ring(0.0);
        let r = ringed(profile, at, is_bore, -0.005);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = beside_open(&r.body, BTreeMap::new(), r.open, &mut budget, &stop);
        let far = f64::from(1 << 30) * 4.0;
        let x = far + 1.0 - 15.0 / f64::from(1 << 20);
        let out = [-0.00531225, 0.00531225].map(|y| Point3::new(x, y, -5.85e-7));
        let ruling = [0.25, 0.5].map(|h| Point3::new(1.0 + h, 0., -h));
        for (o, pins, taken) in [(0.0, ruling, true), (far, out, false)] {
            let frame = Frame::new(Point3::new(o, 0., 0.), Vec3::Z, Vec3::X).unwrap();
            let half = core::f64::consts::FRAC_PI_4;
            let cone =
                scx_surface::Cone::new(frame, Length::from_mm(1.0), half, Sense::Reversed).unwrap();
            let s = Surface::Cone(cone);
            for [p, q] in [pins, [pins[1], pins[0]]] {
                let feet = [p, q].map(|p| s.point(work.foot(&s, p).unwrap().0));
                let line = Line::through(feet[0], feet[1]).unwrap();
                let m = line.point(0.5);
                let radius = Vec3::new(m.x - o, m.y, 0.).length();
                let k = cone.slope();
                let middle = (1.0 - k * m.z - radius).abs() / (1.0 + k * k).sqrt();
                let bound = chord_leaves(&s, &line).unwrap();
                assert!(bound >= middle - 1e-15, "{bound} {middle}");
                if taken {
                    assert!(bound < 1e-13, "{bound}");
                } else {
                    assert!((middle - 1.0253e-5).abs() < 1e-9, "{middle}");
                    assert!(bound < 1.0254e-5, "{bound}");
                }
                let new = work.between_pins(&s, p, q).unwrap();
                assert_eq!(matches!(new, NewCurve::Given(_)), taken, "{o}");
                assert!(taken || matches!(new, NewCurve::Coincident));
            }
        }
    }

    /// A line through a cone's apex, on to the other nappe or ending there, is not bounded: the
    /// surface is the one nappe, and nothing says which of its rulings runs from the apex.
    #[test]
    fn a_line_to_or_past_the_apex_is_not_bounded() {
        let frame = Frame::new(Point3::new(0., 0., 1.), Vec3::Z, Vec3::X).unwrap();
        // which way the radius grows: by the half-angle's sign, turned by the sense
        for (angle, sense, up) in [
            (1.0, Sense::Forward, 1.0),
            (-1.0, Sense::Forward, -1.0),
            (1.0, Sense::Reversed, -1.0),
            (-1.0, Sense::Reversed, 1.0),
        ] {
            let half = angle * core::f64::consts::FRAC_PI_4;
            let cone = scx_surface::Cone::new(frame, Length::from_mm(1.0), half, sense);
            let s = Surface::Cone(cone.unwrap());
            // at the radius `r` on the nappe, or past the apex for a negative one
            let on = |r: f64| Point3::new(r, 0., 1.0 + up * (r - 1.0));
            let leaves = |a: f64, b: f64| chord_leaves(&s, &Line::through(on(a), on(b)).unwrap());
            for (a, b) in [(9.0, 2.0), (9.0, 1e-3)] {
                assert!(leaves(a, b).unwrap() < 1e-13 && leaves(b, a).unwrap() < 1e-13);
            }
            for end in [0.0, -1.0, -9.0] {
                assert_eq!((leaves(9.0, end), leaves(end, 9.0)), (None, None), "{end}");
            }
        }
    }

    /// A bore of radius 1e-4 under a mouth rounded 0.02, `degrees` off tangent at their ring:
    /// the profile and the ring's (r, z).
    fn tiny_ring(degrees: f64) -> (Vec<scx_planar::Segment>, [f64; 2]) {
        use scx_planar::Segment;
        let (bore, round) = (1e-4, 0.02);
        let p = Point2::new;
        let (sin, cos) = scx_num::fmath::sincosd(degrees);
        let centre = p(bore + round * cos, round * sin);
        let top = centre.y + round;
        let profile = vec![
            Segment::line(p(bore, -1.0), p(1.0, -1.0)),
            Segment::line(p(1.0, -1.0), p(1.0, top)),
            Segment::line(p(1.0, top), p(centre.x, top)),
            Segment::arc(centre, p(centre.x, top), p(bore, 0.0), Sense::Forward),
            Segment::line(p(bore, 0.0), p(bore, -1.0)),
        ];
        (profile, [bore, 0.0])
    }

    /// The bore's wall: the plate's rim is a cylinder too, told apart by its radius.
    fn is_bore(s: &Surface) -> bool {
        matches!(s, Surface::Cylinder(c) if c.radius().mm() < 0.5)
    }

    /// Row PF6248: how small a ring is says nothing of the crease along it. A bore of radius
    /// 1e-4 opened under a mouth rounded 0.02: tangent, the round's wall is a step; 5 degrees
    /// off it, where the two normals part by only 9e-6 over the radius, it is none.
    #[test]
    fn a_crease_round_a_tiny_ring_is_no_step() {
        for (degrees, want) in [(0.0, 1), (5.0, 0)] {
            let (profile, at) = tiny_ring(degrees);
            assert_eq!(
                ring_steps(profile, at, is_bore, -0.005),
                want,
                "{degrees} degrees"
            );
        }
    }

    /// The tiny ring's budget spent in the tangency proof across it is the operation's
    /// ([`ErrorKind::Exhausted`]), not a defect a retry could stand in for (row PF6248).
    #[test]
    fn a_budget_spent_on_a_tiny_rings_tangency_is_exhausted() {
        for degrees in [0.0, 5.0] {
            let (profile, at) = tiny_ring(degrees);
            let r = ringed(profile, at, is_bore, -0.005);
            for limit in [0, 1, 2] {
                let doc = Document::default();
                let mut plain = PlainCx::with_budget(limit);
                let e = replace_faces_opened(
                    &r.body,
                    std::slice::from_ref(&r.moved),
                    (BTreeMap::new(), BTreeMap::new()),
                    (
                        BTreeMap::new(),
                        Vec::new(),
                        BTreeMap::new(),
                        BTreeMap::new(),
                    ),
                    BTreeMap::new(),
                    Offsetting::Body {
                        open: &BTreeSet::from([r.open]),
                        inset: true,
                    },
                    &mut plain.cx(&doc),
                )
                .unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{degrees}, {limit}: {e:?}");
                assert!(e.spent(), "{degrees}, {limit}: {e:?}");
            }
        }
    }

    /// Row PF6248: a ball of 10 and a tube of 2 inside it, tangent at 45 degrees and both
    /// trimmed back on one side of the ring: a cusp, not a round running on into the ball.
    #[test]
    fn a_ball_and_a_tube_leaving_a_ring_on_one_side_are_no_step() {
        use scx_planar::Segment;
        let p = Point2::new;
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let (k, tip) = (8.0 * h, p(10.0 * h, 10.0 * h));
        let profile = vec![
            Segment::arc(p(k, k), tip, p(k, k - 2.0), Sense::Reversed),
            Segment::line(p(k, k - 2.0), p(k, 0.0)),
            Segment::line(p(k, 0.0), p(10.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(10.0, 0.0), tip, Sense::Forward),
        ];
        let open = |s: &Surface| matches!(s, Surface::Sphere(_));
        assert_eq!(ring_steps(profile, [tip.x, tip.y], open, 0.5), 0);
    }

    /// Row PF4379: a face the caller gives a margin has its section sought over its box grown
    /// by that margin (the pin's surfaces meet over their faces' domains extended by their
    /// margins), not over the work box (the body's box grown by its diagonal, and grown again
    /// by the work box's diagonal); a face given none keeps the work box's.
    #[test]
    fn a_face_given_a_margin_is_met_over_its_box_grown_by_it() {
        let doc = Document::default();
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let side = Length::from_mm(10.0);
        let body = scx_make::block(&frame, [side; 3], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let res = doc.resolution();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (f, s) = body
            .faces()
            .find_map(|f| {
                matches!(f.surface(), Surface::Plane(_)).then(|| (f.id(), f.surface().clone()))
            })
            .unwrap();
        let m = 2.0;
        let mut work = Work {
            reaches: BTreeMap::from([(f, m)]),
            ..Work::new(&body, res, &mut budget, &stop)
        };
        let corners = work.work_box(&BTreeSet::new()).unwrap();
        let grown = work.face_extent(f, &s, &corners).unwrap();
        // the face's 10 mm sides, its box's resolution and the margin on each side
        for w in [grown.x_interval().length(), grown.y_interval().length()] {
            assert!(w >= 10.0 + 2.0 * m && w <= 10.0 + 2.0 * m + 1e-3, "{w}");
        }
        work.reaches.clear();
        let whole = work.face_extent(f, &s, &corners).unwrap();
        assert_eq!(whole, work.extent(&s, &corners).unwrap());
        assert!(whole.x_interval().length() > 50.0, "{whole:?}");
    }
}
